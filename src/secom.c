// Copyright (c) 2026 ecodive authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// SECOM (Lin, Eggesbo & Peddada 2022): sparse estimation of correlations
// among microbiomes, with the sample-specific biases removed first. A C
// port of .s_diff_est(), .abn_est(), .sparse_linear(), .sparse_dist(),
// secom_linear() and secom_dist() from the R package ANCOMBC 2.4.0
// (R/secom_prep.R, R/sparse_linear.R, R/sparse_dist.R, R/secom_linear.R,
// R/secom_dist.R; checked against the devel branch, 2.15.1). ANCOMBC's
// notice:
//
//   ANCOMBC: Copyright (c) Huang Lin.
//   Licensed under the Artistic License 2.0. The full text of the license
//   is in inst/COPYRIGHTS, and at
//   https://opensource.org/license/artistic-2-0.
//
//   This file is a modified version of that code (Artistic License 2.0,
//   section 4): a C port, restructured for ecodive (threaded C over the
//   rows of the packed triangle of feature pairs; PCG streams for the
//   cross-validation splits and the permutations in place of doRNG and
//   R's sample(); clean-room replacements, written from their definitions,
//   for the three GPL helpers ANCOMBC calls: Hmisc::rcorr(),
//   DescTools::Winsorize() and energy's dcor() and dcor.test()),
//   distributed as part of the package ecodive, which is not ANCOMBC and
//   doesn't prevent ANCOMBC from being installed. See plans/secom.md and
//   ?secom_pearson ("Differences from ANCOMBC") for the differences.
//
// Distance correlation follows its definition in Szekely, Rizzo & Bakirov
// (2007), Ann. Statist. 35:2769-2794; no code of the energy package was
// read.
//
// Steps, as R/secom.r calls them:
//
//   C_secom_prep():  the sample biases (from the bias table), the
//     bias-corrected log abundances y, their winsorised copy w, and each
//     feature's correlation with the biases (the false-positive filter).
//   C_secom_assoc(): every pair's correlation on w (Pearson, Spearman, or
//     distance correlation), its number of complete samples, and for
//     distance correlation the permutation counts.
//   C_secom_cv():    the cross-validation losses of hard thresholding over
//     a grid of thresholds, one row per random split.
//
// Results are identical for any number of threads: each pair is computed
// on its own, each pair's permutations come from its own PCG stream, each
// split from its own stream, and the per-feature sums of the CV losses are
// added in feature order.

#include "ecodive.h"

#define SC_PEARSON  0
#define SC_SPEARMAN 1
#define SC_DCOR     2


//======================================================
// The table of one call, by feature: the non-missing
// values of feature f are val[start[f] .. start[f+1]-1],
// at samples idx[...] (increasing).
//======================================================
static int     sc_n, sc_D, sc_kind, sc_perms, sc_T;
static int    *sc_start, *sc_idx;
static double *sc_val;
static uint64_t sc_seed;
static const double *sc_grid;   // T thresholds, increasing
static const int    *sc_mask;   // n: 1 = training sample (CV), or NULL

// Spearman: each feature's entries in each half (training, 1, then
// test, 0; all samples are in half 1 outside the CV), each half sorted by
// value (ties by sample), at sc_ord[sc_start[f] ...]; and how many each
// half has (D x 2: [f * 2 + half]).
static int *sc_ord;
static int *sc_cnt_h;

// Outputs.
static double *sc_r;            // packed correlations
static int    *sc_np;           // packed complete-sample counts
static int    *sc_hits;         // packed permutation counts (dCor)
static double *sc_acc;          // D x 2 x (T + 1): CV sums per feature


// Per-thread workspace.

typedef struct {
  double  *x, *y, *x2, *y2;     // n each
  double  *rx, *ry;             // n each: ranks
  double  *rx2, *ry2;           // n each: ranks of the second half
  int     *slot, *sid, *sid2;   // n each (Spearman): sample -> position
  double  *A, *B;               // n x n each (dCor only)
  double  *rm;                  // n: row means (dCor only)
  int     *perm;                // n (dCor only)
} sc_ws_t;

static sc_ws_t *sc_ws;


// Builds the by-feature lists from w (n x D, NaN = missing).
static void sc_lists (const double *w, int n, int D) {

  sc_start = (int *) R_alloc((size_t) D + 1, sizeof(int));
  size_t nnz = 0;
  sc_start[0] = 0;
  for (int f = 0; f < D; f++) {
    const double *col = w + (size_t) f * n;
    for (int s = 0; s < n; s++) if (!ISNAN(col[s])) nnz++;
    if (nnz > INT_MAX) error("The table has too many values."); // # nocov
    sc_start[f + 1] = (int) nnz;
  }

  sc_idx = (int *)    R_alloc(nnz > 0 ? nnz : 1, sizeof(int));
  sc_val = (double *) R_alloc(nnz > 0 ? nnz : 1, sizeof(double));
  for (int f = 0; f < D; f++) {
    const double *col = w + (size_t) f * n;
    int e = sc_start[f];
    for (int s = 0; s < n; s++)
      if (!ISNAN(col[s])) { sc_idx[e] = s; sc_val[e] = col[s]; e++; }
  }
}


// Workspaces for n_thr threads, from one safe_malloc().
static void sc_alloc_ws (int n_thr, int n, int dcor) {

  size_t nn  = (size_t) n;
  size_t per = 8 * nn * sizeof(double) + 3 * nn * sizeof(int);
  if (dcor) per += (2 * nn * nn + nn) * sizeof(double) + nn * sizeof(int);
  per = (per + 15) & ~(size_t) 15;

  char *mem = (char *) safe_malloc(per * (size_t) n_thr);
  sc_ws     = (sc_ws_t *) R_alloc((size_t) n_thr, sizeof(sc_ws_t));

  for (int t = 0; t < n_thr; t++) {
    char    *p  = mem + per * (size_t) t;
    sc_ws_t *ws = sc_ws + t;
    ws->x   = (double *) p;  p += nn * sizeof(double);
    ws->y   = (double *) p;  p += nn * sizeof(double);
    ws->x2  = (double *) p;  p += nn * sizeof(double);
    ws->y2  = (double *) p;  p += nn * sizeof(double);
    ws->rx  = (double *) p;  p += nn * sizeof(double);
    ws->ry  = (double *) p;  p += nn * sizeof(double);
    ws->rx2 = (double *) p;  p += nn * sizeof(double);
    ws->ry2 = (double *) p;  p += nn * sizeof(double);
    ws->A = ws->B = ws->rm = NULL;
    ws->perm = NULL;
    if (dcor) {                          // doubles first, then the ints
      ws->A    = (double *) p; p += nn * nn * sizeof(double);
      ws->B    = (double *) p; p += nn * nn * sizeof(double);
      ws->rm   = (double *) p; p += nn * sizeof(double);
      ws->perm = (int *) p;    p += nn * sizeof(int);
    }
    ws->slot = (int *) p;    p += nn * sizeof(int);
    ws->sid  = (int *) p;    p += nn * sizeof(int);
    ws->sid2 = (int *) p;
    for (size_t a = 0; a < nn; a++) ws->slot[a] = -1;
  }
}


//======================================================
// Pearson's r of x and y (m values), as stats::cor():
// means refined by a second pass, sums in long double,
// clamped to [-1, 1]. NaN with fewer than 2 values or
// no variance.
//======================================================
static double sc_pearson (const double *x, const double *y, int m) {

  if (m < 2) return R_NaN;

  // Two values: exactly -1 or 1 (or no variance), as stats::cor() gives.
  if (m == 2) {
    double dx = x[1] - x[0], dy = y[1] - y[0];
    if (dx == 0 || dy == 0) return R_NaN;
    return (dx > 0) == (dy > 0) ? 1 : -1;
  }

  long double sx = 0, sy = 0;
  for (int k = 0; k < m; k++) { sx += x[k]; sy += y[k]; }
  long double mx = sx / m, my = sy / m;
  long double tx = 0, ty = 0;
  for (int k = 0; k < m; k++) { tx += x[k] - mx; ty += y[k] - my; }
  mx += tx / m;
  my += ty / m;

  long double sxx = 0, syy = 0, sxy = 0;
  for (int k = 0; k < m; k++) {
    long double dx = x[k] - mx, dy = y[k] - my;
    sxx += dx * dx;
    syy += dy * dy;
    sxy += dx * dy;
  }
  if (!(sxx > 0) || !(syy > 0)) return R_NaN;

  double r = (double) (sxy / sqrtl(sxx * syy));
  if (r >  1) r =  1;
  if (r < -1) r = -1;
  return r;
}


//======================================================
// Distance correlation (Szekely, Rizzo & Bakirov 2007,
// Definition 1, the V-statistics): the double-centred
// distance matrices A and B of x and y (m x m, full),
// and dCor = sqrt(V2(x,y) / sqrt(V2(x) V2(y))), 0 when
// V2(x) V2(y) is 0. Sets *den to m^2 sqrt(V2(x) V2(y)).
//======================================================
static void sc_dcenter (const double *x, int m, double *A, double *rm) {

  long double tot = 0;
  for (int k = 0; k < m; k++) {
    long double s = 0;
    double *Ak = A + (size_t) k * m;
    for (int l = 0; l < m; l++) { Ak[l] = fabs(x[k] - x[l]); s += Ak[l]; }
    rm[k] = (double) (s / m);
    tot  += s;
  }
  double g = (double) (tot / ((long double) m * m));
  for (int k = 0; k < m; k++) {
    double *Ak = A + (size_t) k * m;
    for (int l = 0; l < m; l++) Ak[l] = Ak[l] - rm[k] - rm[l] + g;
  }
}

static double sc_dcor (const double *x, const double *y, int m, sc_ws_t *ws, double *den) {

  sc_dcenter(x, m, ws->A, ws->rm);
  sc_dcenter(y, m, ws->B, ws->rm);

  long double ab = 0, aa = 0, bb = 0;
  size_t mm = (size_t) m * m;
  for (size_t k = 0; k < mm; k++) {
    ab += (long double) ws->A[k] * ws->B[k];
    aa += (long double) ws->A[k] * ws->A[k];
    bb += (long double) ws->B[k] * ws->B[k];
  }
  // The 1 / m^2 factors cancel in the ratio.
  long double v = aa * bb;
  if (!(v > 0)) { *den = 0; return 0; }
  *den = (double) sqrtl(v);
  double r2 = (double) (ab / sqrtl(v));
  return r2 > 0 ? sqrt(r2) : 0;
}

// sum_kl A_kl B_{p_k p_l}, from the upper triangle.
static double sc_dcov_perm (const double *A, const double *B, const int *p, int m) {
  double diag = 0, off = 0;
  for (int k = 0; k < m; k++) {
    const double *Ak = A + (size_t) k * m;
    const double *Bk = B + (size_t) p[k] * m;
    diag += Ak[k] * Bk[p[k]];
    double s = 0;
    for (int l = k + 1; l < m; l++) s += Ak[l] * Bk[p[l]];
    off += s;
  }
  return diag + 2 * off;
}

// Permutation b (1, 2, ...) of pair `pair`'s m samples, from the
// pair's own PCG stream, b - 1 shuffles in: a Fisher-Yates shuffle of
// the identity.
static void sc_shuffle (pcg32_random_t *rng, int *p, int m) {
  for (int a = 0; a < m; a++) p[a] = a;
  for (int t = m - 1; t > 0; t--) {
    int u   = (int) pcg32_bounded(rng, (uint32_t) t + 1);
    int tmp = p[t]; p[t] = p[u]; p[u] = tmp;
  }
}


// The complete samples of features i and j: values into x, y, and their
// samples into sid.
static int sc_merge (int i, int j, sc_ws_t *ws) {
  int a = sc_start[i], ea = sc_start[i + 1];
  int b = sc_start[j], eb = sc_start[j + 1];
  int m = 0;
  while (a < ea && b < eb) {
    int u = sc_idx[a], v = sc_idx[b];
    if (u == v) { ws->x[m] = sc_val[a]; ws->y[m] = sc_val[b]; ws->sid[m] = u; m++; a++; b++; }
    else if (u < v) a++;
    else            b++;
  }
  return m;
}

// The same, split by sc_mask: training samples into x, y, sid (*m1), the
// others into x2, y2, sid2 (*m2).
static void sc_merge2 (int i, int j, sc_ws_t *ws, int *m1, int *m2) {
  int a = sc_start[i], ea = sc_start[i + 1];
  int b = sc_start[j], eb = sc_start[j + 1];
  int p = 0, q = 0;
  while (a < ea && b < eb) {
    int u = sc_idx[a], v = sc_idx[b];
    if (u == v) {
      if (sc_mask[u]) { ws->x[p]  = sc_val[a]; ws->y[p]  = sc_val[b]; ws->sid[p]  = u; p++; }
      else            { ws->x2[q] = sc_val[a]; ws->y2[q] = sc_val[b]; ws->sid2[q] = u; q++; }
      a++; b++;
    }
    else if (u < v) a++;
    else            b++;
  }
  *m1 = p;
  *m2 = q;
}

static int sc_cmp_entry (const void *a, const void *b) {
  int e = *(const int *) a, f = *(const int *) b;
  double u = sc_val[e], v = sc_val[f];
  if (u < v) return -1;
  if (u > v) return  1;
  return (e > f) - (e < f);              // entries are in sample order
}

// Spearman: sc_ord and sc_cnt_h for the current halves (sc_mask, or NULL
// for all samples in half 1).
static void sc_prerank (void) {
  for (int f = 0; f < sc_D; f++) {
    int *o = sc_ord + sc_start[f];
    int  c = 0;
    for (int h = 1; h >= 0; h--) {
      int c0 = c;
      for (int e = sc_start[f]; e < sc_start[f + 1]; e++)
        if ((sc_mask ? sc_mask[sc_idx[e]] : 1) == h) o[c++] = e;
      sc_cnt_h[f * 2 + h] = c - c0;
      qsort(o + c0, (size_t) (c - c0), sizeof(int), sc_cmp_entry);
    }
  }
}

// Spearman: the midranks, into r (by position in the pair's list), of
// feature f's values in half h at the samples with slot[] >= 0 (the
// pair's samples in that half): a walk through the feature's sorted
// values, so no sort per pair. They equal sc_rank()'s of those values.
static void sc_rank_sub (int f, int h, const int *slot, double *r) {
  const int *o   = sc_ord + sc_start[f] + (h == 1 ? 0 : sc_cnt_h[f * 2 + 1]);
  int        len = sc_cnt_h[f * 2 + h];
  int        k   = 0, t = 0;
  while (t < len) {
    double v = sc_val[o[t]];
    int    t2 = t, c = 0;
    while (t2 < len && sc_val[o[t2]] == v) { if (slot[sc_idx[o[t2]]] >= 0) c++; t2++; }
    if (c > 0) {
      double rk = (k + (k + c - 1)) / 2.0 + 1;
      for (int u = t; u < t2; u++) {
        int sl = slot[sc_idx[o[u]]];
        if (sl >= 0) r[sl] = rk;
      }
      k += c;
    }
    t = t2;
  }
}

// Spearman's rho of features i and j over the m samples sid (in half h),
// from the sorted values; x and y are the values, rx and ry receive the
// ranks.
static double sc_spearman_pair (
    int i, int j, int h, const int *sid, int m, double *rx, double *ry, sc_ws_t *ws ) {
  if (m < 2) return R_NaN;
  for (int k = 0; k < m; k++) ws->slot[sid[k]] = k;
  sc_rank_sub(i, h, ws->slot, rx);
  sc_rank_sub(j, h, ws->slot, ry);
  for (int k = 0; k < m; k++) ws->slot[sid[k]] = -1;
  return sc_pearson(rx, ry, m);
}


//======================================================
// Every pair (i, j > i) of row i: its correlation (0 for
// fewer than 2 complete samples, as ANCOMBC), its number
// of complete samples, and for distance correlation, how
// many of the sc_perms permutations reach it.
//======================================================
static void *sc_assoc_worker (void *arg) {

  worker_t *w   = (worker_t *) arg;
  sc_ws_t  *ws  = sc_ws + w->i;
  int       D   = sc_D;
  double    tol = sqrt(DBL_EPSILON);

  for (int i = w->i; i < D - 1; i += w->n) {
    size_t base = dist_col_start(i, D);
    for (int j = i + 1; j < D; j++) {

      size_t pi = base + (size_t) (j - i - 1);
      int    m  = sc_merge(i, j, ws);
      sc_np[pi] = m;

      if (m < 2) {
        sc_r[pi] = 0;
        if (sc_hits) sc_hits[pi] = sc_perms;
        continue;
      }

      if (sc_kind == SC_PEARSON)  { sc_r[pi] = sc_pearson(ws->x, ws->y, m); continue; }
      if (sc_kind == SC_SPEARMAN) {
        sc_r[pi] = sc_spearman_pair(i, j, 1, ws->sid, m, ws->rx, ws->ry, ws);
        continue;
      }

      double den, r = sc_dcor(ws->x, ws->y, m, ws, &den);
      sc_r[pi] = r;
      if (sc_perms == 0) continue;
      if (!(den > 0)) { sc_hits[pi] = sc_perms; continue; }

      pcg32_random_t rng;
      pcg32_srandom_r(&rng, sc_seed, (uint64_t) pi + 1);
      int hits = 0;
      for (int b = 0; b < sc_perms; b++) {
        sc_shuffle(&rng, ws->perm, m);
        double r2 = sc_dcov_perm(ws->A, ws->B, ws->perm, m) / den;
        double rb = r2 > 0 ? sqrt(r2) : 0;
        if (rb >= r - tol) hits++;
      }
      sc_hits[pi] = hits;
    }
  }
  return NULL;
}


//======================================================
// One CV split, row i: for every pair (i, j >= i) whose
// training and test correlations r1 and r2 both exist,
// bucket K = the number of thresholds below |r1| (it is
// kept, r1, at the first K thresholds, and 0 at the
// rest); sums r2^2 and (r1 - r2)^2 per bucket, twice for
// j > i (the matrix is symmetric). The diagonal is 1 in
// both halves when the feature varies in both.
//======================================================
static int sc_bucket (double v) {
  int lo = 0, hi = sc_T;               // the number of grid values < v
  while (lo < hi) {
    int mid = (lo + hi) / 2;
    if (sc_grid[mid] < v) lo = mid + 1; else hi = mid;
  }
  return lo;
}

// Whether feature i varies, with 2 or more samples, in half h.
static int sc_varies (int i, int h) {
  int    cnt = 0;
  double v0  = 0;
  int    var = 0;
  for (int e = sc_start[i]; e < sc_start[i + 1]; e++) {
    if (sc_mask[sc_idx[e]] != h) continue;
    if (cnt == 0) v0 = sc_val[e];
    else if (sc_val[e] != v0) var = 1;
    cnt++;
  }
  return cnt >= 2 && var;
}

static void *sc_cv_worker (void *arg) {

  worker_t *w  = (worker_t *) arg;
  sc_ws_t  *ws = sc_ws + w->i;
  int       D  = sc_D;
  size_t    T1 = (size_t) sc_T + 1;

  for (int i = w->i; i < D; i += w->n) {

    double *za = sc_acc + (size_t) i * 2 * T1;   // r2^2 (zeroed entries)
    double *ka = za + T1;                        // (r1 - r2)^2 (kept ones)
    for (size_t k = 0; k < 2 * T1; k++) za[k] = 0;

    if (sc_varies(i, 1) && sc_varies(i, 0)) {
      int K = sc_bucket(1);
      za[K] += 1;
    }

    for (int j = i + 1; j < D; j++) {
      int m1, m2;
      sc_merge2(i, j, ws, &m1, &m2);
      if (m1 < 2 || m2 < 2) continue;
      double r1, r2;
      if (sc_kind == SC_SPEARMAN) {
        r1 = sc_spearman_pair(i, j, 1, ws->sid, m1, ws->rx, ws->ry, ws);
        if (ISNAN(r1)) continue;
        r2 = sc_spearman_pair(i, j, 0, ws->sid2, m2, ws->rx2, ws->ry2, ws);
      }
      else {
        r1 = sc_pearson(ws->x, ws->y, m1);
        if (ISNAN(r1)) continue;
        r2 = sc_pearson(ws->x2, ws->y2, m2);
      }
      if (ISNAN(r2)) continue;
      int K = sc_bucket(fabs(r1));
      za[K] += 2 * r2 * r2;
      ka[K] += 2 * (r1 - r2) * (r1 - r2);
    }
  }
  return NULL;
}


//======================================================
// R interface.
//======================================================

// The table's values into o, a dense n x D matrix (column-major), as
// log(value + pc); missing entries (implicit zeros) are log(pc), and with
// pc = 0 every zero is NaN (missing).
static void sc_log_table (ecomatrix_t *em, double pc, double *o) {
  int n = em->n_samples, D = em->n_otus;
  double lz = pc > 0 ? log(pc) : R_NaN;
  for (size_t k = 0; k < (size_t) n * D; k++) o[k] = lz;
  for (int s = 0; s < n; s++)
    for (int e = em->pos_vec[s]; e < em->pos_vec[s + 1]; e++) {
      double v = em->val_vec[e] + pc;
      o[s + (size_t) em->otu_vec[e] * n] = v > 0 ? log(v) : R_NaN;
    }
}


// The mean of the non-NaN values of x (n), as rowMeans(na.rm = TRUE);
// NaN when there are none. Sets *cnt.
static double sc_mean (const double *x, int n, int *cnt) {
  long double s = 0;
  int c = 0;
  for (int k = 0; k < n; k++) if (!ISNAN(x[k])) { s += x[k]; c++; }
  *cnt = c;
  return c ? (double) (s / c) : R_NaN;
}

// The type-7 quantile of sorted x (m > 0) at probability p, as
// stats::quantile(type = 7).
static double sc_quantile7 (const double *x, int m, double p) {
  double index = 1 + (m - 1) * p;
  int    lo    = (int) floor(index);
  int    hi    = (int) ceil(index);
  double q     = x[lo - 1];
  double h     = index - lo;
  if (index > lo && x[hi - 1] != q) q = (1 - h) * q + h * x[hi - 1];
  return q;
}


//------------------------------------------------------
// sexp_counts, sexp_margin:  the table to correlate.
// sexp_pc:                   its pseudocount (0: zeros missing).
// sexp_bias, sexp_bmargin:   the table for the biases, or NULL
//                            (the same table); same samples.
// sexp_wins:                 c(lower, upper) probabilities.
//
// Returns list(bias (n), n_bias (features used), y (n x D),
// w (n x D), corr_s (D)).
//------------------------------------------------------
SEXP C_secom_prep(
    SEXP sexp_counts, SEXP sexp_margin, SEXP sexp_pc, SEXP sexp_bias,
    SEXP sexp_bmargin, SEXP sexp_wins ) {

  double pc = asReal(sexp_pc);
  double p1 = REAL(sexp_wins)[0], p2 = REAL(sexp_wins)[1];

  SEXP sexp_bt = isNull(sexp_bias) ? sexp_counts : sexp_bias;
  SEXP sexp_bm = isNull(sexp_bias) ? sexp_margin : sexp_bmargin;

  init_n_ptrs(20);
  ecomatrix_t *eb = new_ecomatrix(sexp_bt, sexp_bm);
  int n = eb->n_samples, Db = eb->n_otus;


  //--------------------------------------------------------
  // 1. The sample biases (.s_diff_est()): each feature's
  //    logs (zeros missing), centred; weights 1 / variance;
  //    each sample's weighted mean of its observed values.
  //--------------------------------------------------------
  double *o  = (double *) safe_malloc((size_t) n * Db * sizeof(double));
  sc_log_table(eb, 0, o);
  double *wt = (double *) R_alloc((size_t) Db, sizeof(double));
  int n_used = 0;

  for (int f = 0; f < Db; f++) {
    double *of = o + (size_t) f * n;
    int     c;
    double  mu = sc_mean(of, n, &c);
    for (int s = 0; s < n; s++) of[s] -= mu;            // NaN stays NaN
    double v = R_NaN;
    if (c >= 2) {
      double m2 = sc_mean(of, n, &c);
      long double ss = 0;
      for (int s = 0; s < n; s++) if (!ISNAN(of[s])) ss += (of[s] - m2) * (long double) (of[s] - m2);
      v = (double) (ss / (c - 1));
    }
    double wf = 1 / v;
    wt[f] = R_FINITE(wf) ? wf : R_NaN;
    if (R_FINITE(wf)) n_used++;
  }

  SEXP sexp_s = PROTECT(allocVector(REALSXP, n));
  double *sb = REAL(sexp_s);
  for (int s = 0; s < n; s++) {
    long double num = 0, den = 0;
    for (int f = 0; f < Db; f++) {
      if (ISNAN(wt[f])) continue;
      double x = o[s + (size_t) f * n];
      if (ISNAN(x)) continue;
      num += x * (long double) wt[f];
      den += wt[f];
    }
    sb[s] = (double) (num / den);                       // 0 / 0: NaN
  }
  free_all();


  //--------------------------------------------------------
  // 2. The bias-corrected abundances (.abn_est()):
  //    y = (o - feature mean) - bias.
  //--------------------------------------------------------
  init_n_ptrs(20);
  ecomatrix_t *em = new_ecomatrix(sexp_counts, sexp_margin);
  int D = em->n_otus;
  if (em->n_samples != n) { free_all(); error("The two tables have different samples."); } // # nocov

  SEXP sexp_y = PROTECT(allocMatrix(REALSXP, n, D));
  SEXP sexp_w = PROTECT(allocMatrix(REALSXP, n, D));
  SEXP sexp_c = PROTECT(allocVector(REALSXP, D));
  double *y  = REAL(sexp_y), *w = REAL(sexp_w), *cs = REAL(sexp_c);

  sc_log_table(em, pc, y);
  free_all();

  double *srt = (double *) R_alloc((size_t) n, sizeof(double));
  double *xs  = (double *) R_alloc((size_t) n, sizeof(double));
  double *ys  = (double *) R_alloc((size_t) n, sizeof(double));

  for (int f = 0; f < D; f++) {
    double *yf = y + (size_t) f * n;
    int     c;
    double  mu = sc_mean(yf, n, &c);
    for (int s = 0; s < n; s++) yf[s] = (yf[s] - mu) - sb[s];

    // 3. The correlation of the feature with the biases.
    int m = 0;
    for (int s = 0; s < n; s++)
      if (!ISNAN(yf[s]) && !ISNAN(sb[s])) { xs[m] = sb[s]; ys[m] = yf[s]; m++; }
    cs[f] = sc_pearson(xs, ys, m);
    if (ISNAN(cs[f])) cs[f] = NA_REAL;

    // 4. Winsorised: clamped to its type-7 quantiles.
    double *wf = w + (size_t) f * n;
    m = 0;
    for (int s = 0; s < n; s++) {
      wf[s] = ISNAN(yf[s]) ? NA_REAL : yf[s];
      if (!ISNAN(yf[s])) srt[m++] = yf[s];
      else yf[s] = NA_REAL;
    }
    if (m == 0) continue;
    R_rsort(srt, m);
    double lo = sc_quantile7(srt, m, p1), hi = sc_quantile7(srt, m, p2);
    for (int s = 0; s < n; s++) {
      if (ISNAN(wf[s])) continue;
      if (wf[s] < lo) wf[s] = lo;
      if (wf[s] > hi) wf[s] = hi;
    }
  }

  SEXP res = PROTECT(allocVector(VECSXP, 5));
  SEXP nms = PROTECT(allocVector(STRSXP, 5));
  SET_VECTOR_ELT(res, 0, sexp_s);                    SET_STRING_ELT(nms, 0, mkChar("bias"));
  SET_VECTOR_ELT(res, 1, ScalarInteger(n_used));     SET_STRING_ELT(nms, 1, mkChar("n_bias"));
  SET_VECTOR_ELT(res, 2, sexp_y);                    SET_STRING_ELT(nms, 2, mkChar("y"));
  SET_VECTOR_ELT(res, 3, sexp_w);                    SET_STRING_ELT(nms, 3, mkChar("w"));
  SET_VECTOR_ELT(res, 4, sexp_c);                    SET_STRING_ELT(nms, 4, mkChar("corr_s"));
  setAttrib(res, R_NamesSymbol, nms);

  UNPROTECT(6);
  return res;
}


//------------------------------------------------------
// sexp_w:     n x D winsorised values (NA = missing).
// sexp_kind:  0 Pearson, 1 Spearman, 2 distance correlation.
// sexp_perms: permutations (distance correlation).
//
// Returns list(r, n_pairs, hits), packed as a dist (hits
// NULL unless distance correlation with permutations).
//------------------------------------------------------
SEXP C_secom_assoc(
    SEXP sexp_w, SEXP sexp_kind, SEXP sexp_perms, SEXP sexp_seed,
    SEXP sexp_n_threads ) {

  int n     = nrows(sexp_w), D = ncols(sexp_w);
  int n_thr = asInteger(sexp_n_threads);
  if (n_thr < 1) n_thr = 1;

  sc_n     = n;
  sc_D     = D;
  sc_kind  = asInteger(sexp_kind);
  sc_perms = sc_kind == SC_DCOR ? asInteger(sexp_perms) : 0;
  sc_seed  = (uint64_t) asInteger(sexp_seed);

  size_t P = (size_t) D * (D - 1) / 2;
  SEXP sexp_r = PROTECT(allocVector(REALSXP, P));
  SEXP sexp_m = PROTECT(allocVector(INTSXP,  P));
  SEXP sexp_h = PROTECT(sc_perms > 0 ? allocVector(INTSXP, P) : R_NilValue);
  sc_r    = REAL(sexp_r);
  sc_np   = INTEGER(sexp_m);
  sc_hits = sc_perms > 0 ? INTEGER(sexp_h) : NULL;

  sc_lists(REAL(sexp_w), n, D);
  init_n_ptrs(4);
  sc_alloc_ws(n_thr, n, sc_kind == SC_DCOR);
  sc_mask = NULL;
  if (sc_kind == SC_SPEARMAN) {
    sc_ord   = (int *) R_alloc((size_t) sc_start[D] + 1, sizeof(int));
    sc_cnt_h = (int *) R_alloc((size_t) D * 2, sizeof(int));
    sc_prerank();
  }
  run_parallel(sc_assoc_worker, n_thr, (n_thr > 1 && D > 2) ? 100 : 1);
  free_all();

  SEXP res = PROTECT(allocVector(VECSXP, 3));
  SEXP nms = PROTECT(allocVector(STRSXP, 3));
  SET_VECTOR_ELT(res, 0, sexp_r); SET_STRING_ELT(nms, 0, mkChar("r"));
  SET_VECTOR_ELT(res, 1, sexp_m); SET_STRING_ELT(nms, 1, mkChar("n_pairs"));
  SET_VECTOR_ELT(res, 2, sexp_h); SET_STRING_ELT(nms, 2, mkChar("hits"));
  setAttrib(res, R_NamesSymbol, nms);

  UNPROTECT(5);
  return res;
}


//------------------------------------------------------
// sexp_w:      n x D winsorised values (NA = missing).
// sexp_kind:   0 Pearson, 1 Spearman.
// sexp_grid:   the thresholds, increasing.
// sexp_splits: NULL, or an n1 x n_splits integer matrix
//              of 1-based training samples.
// sexp_ns:     the number of splits; sexp_n1 the training
//              set's size.
//
// Returns list(loss (n_splits x T), splits (n1 x n_splits,
// 1-based)). Split s (1, 2, ...) takes the first n1 of a
// partial Fisher-Yates shuffle from PCG stream s of the
// seed (xor a constant, apart from other streams).
//------------------------------------------------------
SEXP C_secom_cv(
    SEXP sexp_w, SEXP sexp_kind, SEXP sexp_grid, SEXP sexp_splits,
    SEXP sexp_ns, SEXP sexp_n1, SEXP sexp_seed, SEXP sexp_n_threads ) {

  int n     = nrows(sexp_w), D = ncols(sexp_w);
  int ns    = asInteger(sexp_ns), n1 = asInteger(sexp_n1);
  int n_thr = asInteger(sexp_n_threads);
  if (n_thr < 1) n_thr = 1;

  sc_n    = n;
  sc_D    = D;
  sc_kind = asInteger(sexp_kind);
  sc_T    = length(sexp_grid);
  sc_grid = REAL(sexp_grid);
  uint64_t seed = (uint64_t) asInteger(sexp_seed) ^ 0x5EC05EC05EC05EC0ULL;

  SEXP sexp_loss = PROTECT(allocMatrix(REALSXP, ns, sc_T));
  SEXP sexp_spl  = PROTECT(allocMatrix(INTSXP, n1, ns));
  double *loss = REAL(sexp_loss);
  int    *spl  = INTEGER(sexp_spl);

  sc_lists(REAL(sexp_w), n, D);
  int *mask = (int *) R_alloc((size_t) n, sizeof(int));
  int *arr  = (int *) R_alloc((size_t) n, sizeof(int));
  sc_mask   = mask;
  size_t T1 = (size_t) sc_T + 1;
  double *za = (double *) R_alloc(2 * T1, sizeof(double));

  init_n_ptrs(4);
  sc_alloc_ws(n_thr, n, 0);
  sc_acc = (double *) safe_malloc((size_t) D * 2 * T1 * sizeof(double));
  if (sc_kind == SC_SPEARMAN) {
    sc_ord   = (int *) R_alloc((size_t) sc_start[D] + 1, sizeof(int));
    sc_cnt_h = (int *) R_alloc((size_t) D * 2, sizeof(int));
  }

  for (int s = 0; s < ns; s++) {

    int *sp = spl + (size_t) s * n1;
    if (!isNull(sexp_splits)) {
      memcpy(sp, INTEGER(sexp_splits) + (size_t) s * n1, (size_t) n1 * sizeof(int));
    }
    else {
      pcg32_random_t rng;
      pcg32_srandom_r(&rng, seed, (uint64_t) s + 1);
      for (int a = 0; a < n; a++) arr[a] = a;
      for (int t = 0; t < n1; t++) {
        int u   = t + (int) pcg32_bounded(&rng, (uint32_t) (n - t));
        int tmp = arr[t]; arr[t] = arr[u]; arr[u] = tmp;
        sp[t]   = arr[t] + 1;
      }
    }
    for (int a = 0; a < n; a++) mask[a] = 0;
    for (int t = 0; t < n1; t++) mask[sp[t] - 1] = 1;
    if (sc_kind == SC_SPEARMAN) sc_prerank();

    run_parallel(sc_cv_worker, n_thr, (n_thr > 1 && D > 1) ? 100 : 1);

    // Sums over features, in feature order; then the loss at threshold
    // k: the zeroed entries (buckets 0 .. k) and the kept ones (k + 1 ..).
    for (size_t k = 0; k < 2 * T1; k++) za[k] = 0;
    for (int i = 0; i < D; i++) {
      const double *ai = sc_acc + (size_t) i * 2 * T1;
      for (size_t k = 0; k < 2 * T1; k++) za[k] += ai[k];
    }
    double *ka = za + T1;
    for (int k = sc_T - 1; k >= 0; k--) ka[k] += ka[k + 1];   // suffix sums
    double zeroed = 0;
    for (int k = 0; k < sc_T; k++) {
      zeroed += za[k];
      loss[s + (size_t) k * ns] = sqrt(zeroed + ka[k + 1]);
    }
  }
  free_all();

  SEXP res = PROTECT(allocVector(VECSXP, 2));
  SEXP nms = PROTECT(allocVector(STRSXP, 2));
  SET_VECTOR_ELT(res, 0, sexp_loss); SET_STRING_ELT(nms, 0, mkChar("loss"));
  SET_VECTOR_ELT(res, 1, sexp_spl);  SET_STRING_ELT(nms, 1, mkChar("splits"));
  setAttrib(res, R_NamesSymbol, nms);

  UNPROTECT(4);
  return res;
}


//------------------------------------------------------
// The permutations C_secom_assoc() uses for pair `pair`
// (1-based packed index) with m complete samples: an
// m x n_perm matrix of 1-based indices, for the tests.
//------------------------------------------------------
SEXP C_secom_perms(SEXP sexp_m, SEXP sexp_n_perm, SEXP sexp_seed, SEXP sexp_pair) {

  int m = asInteger(sexp_m), np = asInteger(sexp_n_perm);
  SEXP res = PROTECT(allocMatrix(INTSXP, m, np));
  int *p   = INTEGER(res);

  pcg32_random_t rng;
  pcg32_srandom_r(&rng, (uint64_t) asInteger(sexp_seed), (uint64_t) asInteger(sexp_pair));
  for (int b = 0; b < np; b++) {
    int *col = p + (size_t) b * m;
    sc_shuffle(&rng, col, m);
    for (int a = 0; a < m; a++) col[a]++;
  }

  UNPROTECT(1);
  return res;
}
