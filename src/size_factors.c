// Copyright (c) 2026 ecodive authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// Library-size normalizations: one size factor d per sample, the
// normalized table being x / d. Used by size_factors() and by every
// function with a `norm` argument, through normalize() (src/normalize.c).
//
//   TMM            Robinson & Oshlack (2010), as edgeR's
//                  normLibSizes(method = "TMM") with its default trims;
//                  d = N f / 1e6, N the sample's total and f the TMM
//                  factor (product 1).
//   RLE            Anders & Huber (2010), DESeq2's median-of-ratios
//                  size factors (type = "ratio").
//   RLE_POSCOUNTS  DESeq2's type = "poscounts": geometric means over the
//                  positive counts, factors scaled to geometric mean 1.
//   GMPR           Chen et al. (2018), GUniFrac's GMPR() with min_ct = 2
//                  and intersect_no = 4.
//   CSS            Paulson et al. (2013), src/norm_css.c (a port of
//                  metagenomeSeq, Artistic-2.0); d = normFactor / 1000.
//
// TMM, RLE and GMPR are written clean room, from the papers, the
// reference manuals and the references' outputs (the details the papers
// leave open are settled in plans/normalization_factors.md, "Decisions
// made while implementing"). Every result is the same for any thread
// count: each sample's factor depends only on its own pass, and every
// sum runs in a fixed order.

#include "ecodive.h"
#include "norm_css.h"


//======================================================
// The table, restricted to the samples in use: sample k
// (0 .. n-1) has non-zero values val[beg[k]] .. val[end[k]
// - 1], with their features otu[], in feature order.
//======================================================
static int           sf_n;
static int           sf_D;
static const int    *sf_beg;
static const int    *sf_end;
static const int    *sf_otu;
static const double *sf_val;
static double       *sf_out;    // Per sample: the factor.
static double       *sf_buf;    // Per thread scratch.
static size_t        sf_bufsz;  // Doubles per thread.


typedef struct { double key; int pos; } sf_pair_t;

static int sf_pair_cmp(const void *a, const void *b) {
  double x = ((const sf_pair_t *) a)->key, y = ((const sf_pair_t *) b)->key;
  return (x > y) - (x < y);
}

static int sf_dbl_cmp(const void *a, const void *b) {
  double x = *(const double *) a, y = *(const double *) b;
  return (x > y) - (x < y);
}


// The median of v[0 .. m-1] (reordered), as R's median():
// for an even m, the mean of the two middle values.
static double sf_median(double *v, int m) {
  qsort(v, (size_t) m, sizeof(double), sf_dbl_cmp);
  if (m % 2) return v[m / 2];
  return (double) (((long double) v[m / 2 - 1] + v[m / 2]) / 2);
}



//======================================================
// TMM
//======================================================
static double *tmm_N;      // Library sizes (sample totals).
static double *tmm_uq;     // Upper quartiles of x / N.
static double *tmm_f;      // TMM factors, before scaling.
static int     tmm_Dp;     // Features present in some sample.
static int     tmm_ref;    // The reference sample.


// Each sample's total and the 0.75 quantile (type 7) of its
// count-per-total over the present features, zeros included.
static void *tmm_uq_worker(void *arg) {
  int i = ((worker_t *) arg)->i, nt = ((worker_t *) arg)->n;
  double *s = sf_buf + (size_t) i * sf_bufsz;
  for (int k = i; k < sf_n; k += nt) {
    int m = sf_end[k] - sf_beg[k];
    long double tot = 0;
    for (int e = sf_beg[k]; e < sf_end[k]; e++) tot += sf_val[e];
    double N = (double) tot;
    tmm_N[k] = N;

    memcpy(s, sf_val + sf_beg[k], (size_t) m * sizeof(double));
    qsort(s, (size_t) m, sizeof(double), sf_dbl_cmp);

    // Position t (0-based) of the Dp sorted values: z zeros, then s.
    int    z   = tmm_Dp - m;
    double idx = 1 + (tmm_Dp - 1) * 0.75;
    double j   = floor(idx);
    double g   = idx - j;
    int    lo  = (int) j - 1;
    double a   = (lo < z) ? 0 : s[lo - z] / N;
    double uq  = a;
    if (g > 0 && lo + 1 < tmm_Dp) {
      double b = (lo + 1 < z) ? 0 : s[lo + 1 - z] / N;
      if (b != a) uq = (1 - g) * a + g * b;
    }
    tmm_uq[k] = uq;
  }
  return NULL;
}


// Average ranks (ties share the mean of their positions) of
// the m keys of p (reordered), written to rank[pos].
static void tmm_ranks(sf_pair_t *p, int m, double *rank) {
  qsort(p, (size_t) m, sizeof(sf_pair_t), sf_pair_cmp);
  for (int a = 0; a < m; ) {
    int b = a + 1;
    while (b < m && p[b].key == p[a].key) b++;
    double r = (a + 1 + b) / 2.0;
    for (int t = a; t < b; t++) rank[p[t].pos] = r;
    a = b;
  }
}


// Sample k against the reference: the weighted mean of the
// log-ratios M of the features positive in both, after
// trimming 30% of M and 5% of A = mean log2 proportion from
// each tail; weights are the inverse delta-method variances.
static void *tmm_pair_worker(void *arg) {
  int i = ((worker_t *) arg)->i, nt = ((worker_t *) arg)->n;
  int D = sf_D;
  double    *M    = sf_buf + (size_t) i * sf_bufsz;
  double    *A    = M + D;
  double    *v    = A + D;
  double    *rM   = v + D;
  double    *rA   = rM + D;
  sf_pair_t *pr   = (sf_pair_t *) (rA + D);  // 2 D doubles' room

  int     r  = tmm_ref;
  double  Nr = tmm_N[r];

  for (int k = i; k < sf_n; k += nt) {

    if (k == r) { tmm_f[k] = 1; continue; }
    double Nk = tmm_N[k];

    // Features positive in both, in feature order.
    int m = 0;
    int ek = sf_beg[k], er = sf_beg[r];
    double maxM = 0;
    while (ek < sf_end[k] && er < sf_end[r]) {
      int ok = sf_otu[ek], or = sf_otu[er];
      if (ok < or) { ek++; continue; }
      if (or < ok) { er++; continue; }
      double xk = sf_val[ek++], xr = sf_val[er++];
      double pk = xk / Nk, pr_ = xr / Nr;
      M[m] = log2(pk / pr_);
      A[m] = (log2(pk) + log2(pr_)) / 2;
      v[m] = (Nk - xk) / Nk / xk + (Nr - xr) / Nr / xr;
      if (fabs(M[m]) > maxM) maxM = fabs(M[m]);
      m++;
    }

    // No shared feature, or the same proportions: f = 1.
    if (m == 0 || maxM < 1e-6) { tmm_f[k] = 1; continue; }

    for (int t = 0; t < m; t++) { pr[t].key = M[t]; pr[t].pos = t; }
    tmm_ranks(pr, m, rM);
    for (int t = 0; t < m; t++) { pr[t].key = A[t]; pr[t].pos = t; }
    tmm_ranks(pr, m, rA);

    double loL = floor(m * 0.3)  + 1, hiL = m + 1 - loL;
    double loS = floor(m * 0.05) + 1, hiS = m + 1 - loS;

    long double num = 0, den = 0;
    for (int t = 0; t < m; t++) {
      if (rM[t] < loL || rM[t] > hiL || rA[t] < loS || rA[t] > hiS) continue;
      num += M[t] / v[t];
      den += 1 / v[t];
    }
    double lf = (double) num / (double) den;
    if (ISNAN(lf)) lf = 0;  // Nothing left after trimming.
    tmm_f[k] = pow(2, lf);
  }
  return NULL;
}


// TMM factors f (product 1) into f, library sizes into N, the
// reference's index into *ref; size factors N f / 1e6 into
// sf_out.
static void sf_tmm(int n_threads, double *f, double *N, int *ref) {

  int n = sf_n, D = sf_D;

  // Features with a count in some sample.
  char *seen = (char *) R_alloc((size_t) D, 1);
  memset(seen, 0, (size_t) D);
  for (int k = 0; k < n; k++)
    for (int e = sf_beg[k]; e < sf_end[k]; e++) seen[sf_otu[e]] = 1;
  int Dp = 0;
  for (int o = 0; o < D; o++) Dp += seen[o];

  tmm_N  = N;
  tmm_f  = f;
  tmm_uq = (double *) R_alloc((size_t) n, sizeof(double));
  tmm_Dp = Dp;

  sf_bufsz = (size_t) 7 * D + 1;
  sf_buf   = (double *) R_alloc((size_t) n_threads * sf_bufsz, sizeof(double));

  run_parallel(tmm_uq_worker, n_threads, n);

  // The reference: upper quartile closest to their mean; or,
  // when the median upper quartile is below 1e-20 (most are 0,
  // in sparse tables), the largest sum of square-root counts.
  double *uq = (double *) R_alloc((size_t) n, sizeof(double));
  memcpy(uq, tmm_uq, (size_t) n * sizeof(double));
  int r = 0;
  if (sf_median(uq, n) < 1e-20) {
    double best = -1;
    for (int k = 0; k < n; k++) {
      long double rs = 0;
      for (int e = sf_beg[k]; e < sf_end[k]; e++) rs += sqrt(sf_val[e]);
      if ((double) rs > best) { best = (double) rs; r = k; }
    }
  }
  else {
    long double s = 0;
    for (int k = 0; k < n; k++) s += tmm_uq[k];
    double mean = (double) (s / n);
    for (int k = 1; k < n; k++)
      if (fabs(tmm_uq[k] - mean) < fabs(tmm_uq[r] - mean)) r = k;
  }
  tmm_ref = r;
  *ref    = r;

  run_parallel(tmm_pair_worker, n_threads, n);

  // Scale to a product of 1.
  long double lsum = 0;
  for (int k = 0; k < n; k++) lsum += log(f[k]);
  double gm = exp((double) (lsum / n));
  for (int k = 0; k < n; k++) {
    f[k] /= gm;
    sf_out[k] = N[k] * f[k] / 1e6;
  }
}



//======================================================
// TMM for other C code (maaslin2(norm = 'tmm')): n samples
// whose non-zero values (positive, finite, in feature order)
// are val[beg[k]] .. val[end[k] - 1], of features otu[]
// (0 .. D-1). Writes the TMM factors f (product 1), the
// library sizes N and the reference's index *ref. Returns
// -1, or the first empty sample (nothing written). Main
// thread only; memory from R_alloc().
//======================================================
int tmm_factors(
    int n, int D, const int *beg, const int *end, const int *otu,
    const double *val, int n_threads, double *f, double *N, int *ref ) {

  for (int k = 0; k < n; k++) if (end[k] == beg[k]) return k;

  sf_n   = n;
  sf_D   = D;
  sf_beg = beg;
  sf_end = end;
  sf_otu = otu;
  sf_val = val;
  sf_out = (double *) R_alloc((size_t) n + 1, sizeof(double));
  sf_tmm(n_threads, f, N, ref);
  return -1;
}



//======================================================
// RLE (median of ratios)
//======================================================
static double *rle_lv;     // log of every value (as sf_val).
static double *rle_lg;     // Per feature: log geometric mean.
static int    *rle_cnt;    // Per feature: samples with a count.
static int     rle_pos;    // 1: poscounts.

static void *rle_log_worker(void *arg) {
  int i = ((worker_t *) arg)->i, nt = ((worker_t *) arg)->n;
  for (int k = i; k < sf_n; k += nt)
    for (int e = sf_beg[k]; e < sf_end[k]; e++) rle_lv[e] = log(sf_val[e]);
  return NULL;
}

static void *rle_median_worker(void *arg) {
  int i = ((worker_t *) arg)->i, nt = ((worker_t *) arg)->n;
  double *buf = sf_buf + (size_t) i * sf_bufsz;
  for (int k = i; k < sf_n; k += nt) {
    int m = 0;
    for (int e = sf_beg[k]; e < sf_end[k]; e++) {
      int o = sf_otu[e];
      if (rle_pos || rle_cnt[o] == sf_n) buf[m++] = rle_lv[e] - rle_lg[o];
    }
    sf_out[k] = exp(sf_median(buf, m));
  }
  return NULL;
}

// Returns 0, or 1 when no feature is positive in every sample
// (type "ratio").
static int sf_rle(int n_threads, int poscounts) {

  int n = sf_n, D = sf_D;
  int nnz = sf_end[n - 1];   // sf_beg[0] is 0: see sf_compute().

  rle_lv  = (double *) R_alloc((size_t) nnz + 1, sizeof(double));
  rle_lg  = (double *) R_alloc((size_t) D, sizeof(double));
  rle_cnt = (int *)    R_alloc((size_t) D, sizeof(int));
  rle_pos = poscounts;

  run_parallel(rle_log_worker, n_threads, n);

  // Per feature, the sum of logs over the samples, in order.
  long double *G = (long double *) R_alloc((size_t) D, sizeof(long double));
  for (int o = 0; o < D; o++) { G[o] = 0; rle_cnt[o] = 0; }
  for (int k = 0; k < n; k++)
    for (int e = sf_beg[k]; e < sf_end[k]; e++) {
      G[sf_otu[e]] += rle_lv[e];
      rle_cnt[sf_otu[e]]++;
    }

  int usable = 0;
  for (int o = 0; o < D; o++) {
    rle_lg[o] = (double) (G[o] / n);
    if (rle_cnt[o] == n) usable = 1;
  }
  if (!poscounts && !usable) return 1;

  sf_bufsz = (size_t) D + 1;
  sf_buf   = (double *) R_alloc((size_t) n_threads * sf_bufsz, sizeof(double));
  run_parallel(rle_median_worker, n_threads, n);

  // poscounts: scale to a geometric mean of 1.
  if (poscounts) {
    long double ls = 0;
    for (int k = 0; k < n; k++) ls += log(sf_out[k]);
    double gm = exp((double) (ls / n));
    for (int k = 0; k < n; k++) sf_out[k] /= gm;
  }
  return 0;
}



//======================================================
// GMPR
//======================================================
#define GMPR_MIN_CT       2
#define GMPR_INTERSECT_NO 4

static int    *gm_off;     // Sample k's counts >= min_ct: gm_otu/gm_val + gm_off[k] ..
static int    *gm_otu;
static double *gm_val;

// For sample i: r_ij = median over the features both count at
// least min_ct of x_i / x_j, for every j sharing at least
// intersect_no; r_ji = 1 / r_ij is used for j < i (GMPR()
// takes each pair's ratio in one direction). The factor is
// the geometric mean of r_ii = 1 and the defined r_ij.
static void *gmpr_worker(void *arg) {
  int i = ((worker_t *) arg)->i, nt = ((worker_t *) arg)->n;
  double *buf = sf_buf + (size_t) i * sf_bufsz;
  for (int s = i; s < sf_n; s += nt) {
    long double lsum = 0;
    int n_pairs = 0;
    for (int j = 0; j < sf_n; j++) {
      if (j == s) continue;
      int a = (s < j) ? s : j, b = (s < j) ? j : s;  // ratio x_a / x_b
      int ea = gm_off[a], eb = gm_off[b], m = 0;
      while (ea < gm_off[a + 1] && eb < gm_off[b + 1]) {
        int oa = gm_otu[ea], ob = gm_otu[eb];
        if (oa < ob) { ea++; continue; }
        if (ob < oa) { eb++; continue; }
        buf[m++] = gm_val[ea++] / gm_val[eb++];
      }
      if (m < GMPR_INTERSECT_NO) continue;
      double r = sf_median(buf, m);
      lsum += (s < j) ? log(r) : log(1 / r);
      n_pairs++;
    }
    sf_out[s] = n_pairs ? exp((double) (lsum / (n_pairs + 1))) : NA_REAL;
  }
  return NULL;
}

// Returns -1, or the first sample with no qualifying pair.
static int sf_gmpr(int n_threads) {

  int n = sf_n;
  int nnz = sf_end[n - 1];

  gm_off = (int *)    R_alloc((size_t) n + 1, sizeof(int));
  gm_otu = (int *)    R_alloc((size_t) nnz + 1, sizeof(int));
  gm_val = (double *) R_alloc((size_t) nnz + 1, sizeof(double));
  int c = 0, longest = 0;
  for (int k = 0; k < n; k++) {
    gm_off[k] = c;
    for (int e = sf_beg[k]; e < sf_end[k]; e++)
      if (sf_val[e] >= GMPR_MIN_CT) { gm_otu[c] = sf_otu[e]; gm_val[c] = sf_val[e]; c++; }
    if (c - gm_off[k] > longest) longest = c - gm_off[k];
  }
  gm_off[n] = c;

  sf_bufsz = (size_t) longest + 1;
  sf_buf   = (double *) R_alloc((size_t) n_threads * sf_bufsz, sizeof(double));
  run_parallel(gmpr_worker, n_threads, n);

  for (int k = 0; k < n; k++) if (ISNAN(sf_out[k])) return k;
  return -1;
}



//======================================================
// The size factors of an ecomatrix's samples.
//
//   norm    NORM_PERCENT (the sample totals), NORM_NONE (1)
//           or one of the size-factor norms.
//   use     NULL (every sample), or per sample: 0 to leave
//           it out (its factor is then NA, and it takes no
//           part in the others').
//   sf      Out: one factor per sample.
//   info    NULL, or out: what size_factors() returns as
//           attributes (CSS: quantile and normFactors; TMM:
//           f, library sizes and the reference).
//
// Values of the samples in use must be finite and not
// negative, and no sample may be empty (other than for
// 'none' and 'percent'); otherwise, and when a factor is
// undefined, this frees the safe_malloc()'d memory and
// raises an R error naming the sample.
//======================================================
static const char *sf_label(int norm) {
  switch (norm) {
    case NORM_CSS:           return "CSS";
    case NORM_TMM:           return "TMM";
    case NORM_RLE:           return "RLE";
    case NORM_RLE_POSCOUNTS: return "RLE (poscounts)";
    case NORM_GMPR:          return "GMPR";
  }
  return "size-factor";                   // # nocov
}

static void sf_fail(ecomatrix_t *em, int s, const char *fmt, const char *what) {
  char name[128], msg[512];
  SEXP nm = em->sexp_sample_names;
  if (nm != R_NilValue && TYPEOF(nm) == STRSXP && s < XLENGTH(nm) &&
      STRING_ELT(nm, s) != NA_STRING)
    snprintf(name, sizeof(name), "'%s'", CHAR(STRING_ELT(nm, s)));
  else
    snprintf(name, sizeof(name), "%d", s + 1);
  snprintf(msg, sizeof(msg), fmt, name, what);
  free_all();
  error("%s", msg);
}


void sf_compute(
    ecomatrix_t *em, int norm, int n_threads, const int *use,
    double *sf, sf_info_t *info ) {

  int ns = em->n_samples;
  const int    *pos = em->pos_vec;
  const double *val = em->val_vec;

  if (norm == NORM_NONE) {
    for (int s = 0; s < ns; s++) sf[s] = (use && !use[s]) ? NA_REAL : 1;
    return;
  }
  if (norm == NORM_PERCENT) {
    // As norm_percent() sums them, so that x / sf is the same.
    for (int s = 0; s < ns; s++) {
      double depth = 0;
      for (int e = pos[s]; e < pos[s + 1]; e++) depth += val[e];
      sf[s] = (use && !use[s]) ? NA_REAL : depth;
    }
    return;
  }

  const char *what = sf_label(norm);

  // The samples in use, as a compact table.
  int *map = (int *) R_alloc((size_t) ns + 1, sizeof(int));
  int  n   = 0;
  for (int s = 0; s < ns; s++) if (!use || use[s]) map[n++] = s;

  int *beg = (int *) R_alloc((size_t) n + 1, sizeof(int));
  int *end = (int *) R_alloc((size_t) n + 1, sizeof(int));
  for (int k = 0; k < n; k++) {
    int s = map[k];
    beg[k] = pos[s];
    end[k] = pos[s + 1];
    for (int e = beg[k]; e < end[k]; e++) {
      if (!R_FINITE(val[e]))
        sf_fail(em, s, "Sample %s has NA, NaN, or infinite values; cannot perform %s normalization.", what);
      if (val[e] < 0)  // R refuses them first (validate_pseudocount()).
        sf_fail(em, s, "Sample %s has negative values; cannot perform %s normalization.", what); // # nocov
    }
    if (end[k] == beg[k])
      sf_fail(em, s,
        "Sample %s has no counts; cannot perform %s normalization. Remove it, or choose another `norm`.",
        what);
  }

  // Compact copies, so that sample k's entries are contiguous
  // from 0 (sf_rle() and sf_gmpr() size their arrays by nnz).
  int nnz = 0;
  for (int k = 0; k < n; k++) nnz += end[k] - beg[k];
  int    *otu = (int *)    R_alloc((size_t) nnz + 1, sizeof(int));
  double *cv  = (double *) R_alloc((size_t) nnz + 1, sizeof(double));
  for (int k = 0, c = 0; k < n; k++) {
    int b = beg[k], e = end[k];
    beg[k] = c;
    for (int t = b; t < e; t++, c++) { otu[c] = em->otu_vec[t]; cv[c] = val[t]; }
    end[k] = c;
  }

  sf_n   = n;
  sf_D   = em->n_otus;
  sf_beg = beg;
  sf_end = end;
  sf_otu = otu;
  sf_val = cv;
  sf_out = (double *) R_alloc((size_t) n + 1, sizeof(double));

  if (norm == NORM_CSS) {
    double  p;
    double *nf = (double *) R_alloc((size_t) n, sizeof(double));
    int     bad = 0;
    int     variant = info ? info->css_variant : CSS_FAST;
    int     rc = css_factors(n, sf_D, beg, end, cv, variant, n_threads, &p, nf, &bad);
    if (rc == CSS_ERR_ONE)
      sf_fail(em, map[bad],
        "Sample %s has only one non-zero value; cannot perform %s normalization. Choose another `norm`.",
        what);
    if (rc == CSS_ERR_FACTOR)
      sf_fail(em, map[bad],
        "Sample %s's values are too small for %s normalization (its factor is not positive). Scale them up, or choose another `norm`.",
        what);
    for (int k = 0; k < n; k++) sf_out[k] = nf[k] / 1000;
    if (info) {
      info->quantile = p;
      for (int k = 0; k < n; k++) info->norm_factors[map[k]] = nf[k];
    }
  }

  else if (norm == NORM_TMM) {
    double *f = (double *) R_alloc((size_t) n, sizeof(double));
    double *N = (double *) R_alloc((size_t) n, sizeof(double));
    int     r = 0;
    sf_tmm(n_threads, f, N, &r);
    if (info) {
      info->reference = map[r];
      for (int k = 0; k < n; k++) {
        info->norm_factors[map[k]] = f[k];
        info->lib_size[map[k]]     = N[k];
      }
    }
  }

  else if (norm == NORM_RLE || norm == NORM_RLE_POSCOUNTS) {
    if (sf_rle(n_threads, norm == NORM_RLE_POSCOUNTS)) {
      free_all();
      error("No feature is non-zero in every sample, so RLE normalization is undefined; "
            "use norm = 'rle_poscounts' or 'gmpr' instead.");
    }
  }

  else if (norm == NORM_GMPR) {
    int bad = sf_gmpr(n_threads);
    if (bad >= 0)
      sf_fail(em, map[bad],
        "Sample %s shares fewer than 4 features counting at least 2 with every other sample; "
        "cannot perform %s normalization. Choose another `norm`.", what);
  }

  for (int s = 0; s < ns; s++) sf[s] = NA_REAL;
  for (int k = 0; k < n; k++) sf[map[k]] = sf_out[k];
}



//======================================================
// R interface, for size_factors(): the factors, named by
// sample, with attributes "norm_factors" (CSS, TMM),
// "quantile" (CSS), "lib_size" and "reference" (TMM;
// 1-based). css_variant: CSS_FAST, or CSS_STAT for
// cumNormStat()'s rules (css_size_factors_stat()).
//======================================================
SEXP C_size_factors(
    SEXP sexp_counts, SEXP sexp_margin, SEXP sexp_norm, SEXP sexp_n_threads,
    SEXP sexp_css_variant ) {

  int norm  = asInteger(sexp_norm);
  int n_thr = asInteger(sexp_n_threads);

  init_n_ptrs(10);
  ecomatrix_t *em = new_ecomatrix(sexp_counts, sexp_margin);
  int ns = em->n_samples;

  SEXP sexp_sf = PROTECT(allocVector(REALSXP, ns));
  SEXP sexp_nf = PROTECT(allocVector(REALSXP, ns));
  SEXP sexp_ls = PROTECT(allocVector(REALSXP, ns));

  sf_info_t info;
  info.css_variant  = asInteger(sexp_css_variant);
  info.quantile     = NA_REAL;
  info.reference    = -1;
  info.norm_factors = REAL(sexp_nf);
  info.lib_size     = REAL(sexp_ls);

  sf_compute(em, norm, n_thr, NULL, REAL(sexp_sf), &info);

  SEXP names = em->sexp_sample_names;
  setAttrib(sexp_sf, R_NamesSymbol, names);

  if (norm == NORM_CSS || norm == NORM_TMM) {
    setAttrib(sexp_nf, R_NamesSymbol, names);
    setAttrib(sexp_sf, install("norm_factors"), sexp_nf);
  }
  if (norm == NORM_CSS) {
    SEXP q = PROTECT(ScalarReal(info.quantile));
    setAttrib(sexp_sf, install("quantile"), q);
    UNPROTECT(1);
  }
  if (norm == NORM_TMM) {
    setAttrib(sexp_ls, R_NamesSymbol, names);
    setAttrib(sexp_sf, install("lib_size"), sexp_ls);
    SEXP r = PROTECT(ScalarInteger(info.reference + 1));
    setAttrib(sexp_sf, install("reference"), r);
    UNPROTECT(1);
  }

  free_all();
  UNPROTECT(3);
  return sexp_sf;
}
