// Copyright (c) 2026 ecodive authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// Kernels of the alpha diversity tests (R/alpha_tests.r): alpha_kruskal(),
// alpha_wilcoxon()'s Hodges-Lehmann estimates, alpha_lm() and alpha_cor().
// Each takes an n x m matrix of values, samples in rows and one column per
// metric, in which NaN is missing: each metric uses its own finite values.
// One task per metric, whose results depend only on its own column, so
// results are identical for any number of threads. The p-values are
// computed in R, on the main thread.
//
//   C_alpha_ranks  Per metric: the average ranks (ties by exact equality)
//                  of the samples in groups 1..G, each group's rank sum and
//                  size, and the ties' sum of t^3 - t: Kruskal-Wallis's H
//                  (Kruskal & Wallis 1952) and Dunn's (1964) z come from
//                  these.
//   C_alpha_hl     Per metric: order statistics of the n1 n2 differences
//                  a_i - b_j between two sides (the Hodges-Lehmann estimate,
//                  their median, and the ends of its interval), selected
//                  without forming the differences: the sorted differences
//                  are a matrix with sorted rows and columns, and each pass
//                  splits the remaining candidates at the weighted median
//                  of the rows' middle candidates (as Johnson & Mizoguchi
//                  1978), counting the values below it in O(n1 + n2).
//   C_alpha_lm     Per metric: least squares (feature_lm.c's pivoted QR, of
//                  the rows the metric was observed in), with Q'y by design
//                  column (the sequential sums of squares) and the unscaled
//                  covariance (X'X)^-1 of the estimable coefficients.
//   C_alpha_lmm    Per metric: the random-intercept model of feature_lmm.c
//                  (REML), with what contrasts of its coefficients need for
//                  Satterthwaite's degrees of freedom.
//   C_alpha_cor    Per metric: Pearson's correlation of the values with y,
//                  or of their average ranks (Spearman's).

#include "ecodive.h"


typedef struct { double v; int i; } at_pair_t;

static int cmp_at_pair (const void *a, const void *b) {
  const at_pair_t *x = (const at_pair_t *) a, *y = (const at_pair_t *) b;
  if (x->v < y->v) return -1;
  if (x->v > y->v) return  1;
  return (x->i > y->i) - (x->i < y->i);
}

static int cmp_double (const void *a, const void *b) {
  double x = *(const double *) a, y = *(const double *) b;
  return (x > y) - (x < y);
}


// Average ranks (1-based) of pr[0..k-1], sorted in place, written to
// rank[pr[e].i]. Returns the ties' sum of t^3 - t.
static double average_ranks (at_pair_t *pr, int k, double *rank) {
  qsort(pr, (size_t) k, sizeof(at_pair_t), cmp_at_pair);
  double ties = 0;
  for (int i = 0; i < k; ) {
    int j = i + 1;
    while (j < k && pr[j].v == pr[i].v) j++;
    double r  = (i + 1 + j) / 2.0;
    double tt = j - i;
    if (tt > 1) ties += tt * tt * tt - tt;
    for (int e = i; e < j; e++) rank[pr[e].i] = r;
    i = j;
  }
  return ties;
}



//======================================================
// Ranks by group.
//======================================================
static const double *ar_x;
static const int    *ar_code;
static int           ar_n, ar_m, ar_G;
static double       *ar_cnt, *ar_sum, *ar_ties;
static at_pair_t    *ar_pairs;
static double       *ar_rank;

static void *ar_worker (void *arg) {

  int thread_i  = ((worker_t *) arg)->i;
  int n_threads = ((worker_t *) arg)->n;
  int n = ar_n, m = ar_m, G = ar_G;

  at_pair_t *pr   = ar_pairs + (size_t) thread_i * ((size_t) n + 1);
  double    *rank = ar_rank  + (size_t) thread_i * ((size_t) n + 1);

  for (int c = thread_i; c < m; c += n_threads) {

    const double *x = ar_x + (size_t) n * c;
    int k = 0;
    for (int s = 0; s < n; s++) {
      if (ar_code[s] < 1 || ISNAN(x[s])) continue;
      pr[k].v = x[s];
      pr[k++].i = s;
    }
    ar_ties[c] = average_ranks(pr, k, rank);

    for (int g = 0; g < G; g++) {
      ar_cnt[c + (size_t) m * g] = 0;
      ar_sum[c + (size_t) m * g] = 0;
    }
    // Rank sums in sample order, so that the sums' rounding doesn't depend
    // on the sort.
    for (int s = 0; s < n; s++) {
      if (ar_code[s] < 1 || ISNAN(x[s])) continue;
      size_t at = c + (size_t) m * (ar_code[s] - 1);
      ar_cnt[at] += 1;
      ar_sum[at] += rank[s];
    }
  }

  return NULL;
}


//======================================================
// R interface. x: n x m values (NaN missing). codes:
// each sample's group, 1..G (0 or NA: left out).
// Returns list(n (m x G), rank_sum (m x G), ties (m)).
//======================================================
SEXP C_alpha_ranks(SEXP sexp_x, SEXP sexp_codes, SEXP sexp_G, SEXP sexp_n_threads) {

  int n = nrows(sexp_x), m = ncols(sexp_x), G = asInteger(sexp_G);
  int n_thr = asInteger(sexp_n_threads);
  if (n_thr < 1) n_thr = 1;
  if (LENGTH(sexp_codes) != n) error("`codes` must have one value per sample.");  // # nocov

  int *code = (int *) R_alloc((size_t) n + 1, sizeof(int));
  for (int s = 0; s < n; s++) {
    int v = INTEGER(sexp_codes)[s];
    code[s] = (v == NA_INTEGER || v < 1 || v > G) ? 0 : v;
  }

  const char *nms[] = { "n", "rank_sum", "ties", "" };
  SEXP result = PROTECT(mkNamed(VECSXP, nms));
  SET_VECTOR_ELT(result, 0, allocMatrix(REALSXP, m, G));
  SET_VECTOR_ELT(result, 1, allocMatrix(REALSXP, m, G));
  SET_VECTOR_ELT(result, 2, allocVector(REALSXP, m));

  int nt = threads_for(n_thr, (double) m * n * 50, 1e6);

  ar_x     = REAL(sexp_x);
  ar_code  = code;
  ar_n     = n;
  ar_m     = m;
  ar_G     = G;
  ar_cnt   = REAL(VECTOR_ELT(result, 0));
  ar_sum   = REAL(VECTOR_ELT(result, 1));
  ar_ties  = REAL(VECTOR_ELT(result, 2));
  ar_pairs = (at_pair_t *) R_alloc((size_t) nt * ((size_t) n + 1), sizeof(at_pair_t));
  ar_rank  = (double *)    R_alloc((size_t) nt * ((size_t) n + 1), sizeof(double));

  run_parallel(ar_worker, nt, m < 100 ? 100 : m);

  UNPROTECT(1);
  return result;
}



//======================================================
// Order statistics of the differences a_i - b_j.
//
// With a and b sorted, value(i, j) = a[i] - b[nb - 1 - j]
// increases along each row (j) and each column (i), also
// as rounded to doubles (rounding is monotone). Row i's
// candidates are its columns [lo_i, hi_i).
//======================================================
typedef struct {
  double *a, *b;          // sorted sides
  int    *lo, *hi;        // na each: candidate columns
  int    *clt, *cle;      // na each: counts below / at most a pivot
  at_pair_t *mid;         // na: the rows' middle candidates (v, weight)
  double *buf;            // 4 * na + 64 gathered candidates
} hl_work_t;

static size_t hl_doubles (int n) {
  // a, b, buf (doubles); lo, hi, clt, cle (ints); mid (pairs): counted
  // generously in doubles.
  return (size_t) 2 * n + (4 * (size_t) n + 64) + 4 * (size_t) n + 2 * (size_t) n + 16;
}

static void hl_init (hl_work_t *w, double *mem, int n) {
  w->a   = mem;              mem += n;
  w->b   = mem;              mem += n;
  w->buf = mem;              mem += 4 * (size_t) n + 64;
  w->lo  = (int *) mem;      mem += n;
  w->hi  = (int *) mem;      mem += n;
  w->clt = (int *) mem;      mem += n;
  w->cle = (int *) mem;      mem += n;
  w->mid = (at_pair_t *) mem;
}


// Row counts of values < p (strict) or <= p, in clt (both by one pointer
// each, moving down as the rows rise).
static void hl_count (const double *a, int na, const double *b, int nb, double p, int strict, int *cnt) {
  int c = nb;
  for (int i = 0; i < na; i++) {
    // Columns j < c are b[nb - c .. nb - 1], the largest c values of b;
    // the largest of row i's included values uses b[nb - c].
    if (strict) while (c > 0 && a[i] - b[nb - c] >= p) c--;
    else        while (c > 0 && a[i] - b[nb - c] >  p) c--;
    cnt[i] = c;
  }
}


// The k-th smallest (1-based) of the na * nb differences.
static double hl_select (hl_work_t *w, int na, int nb, double k) {

  const double *a = w->a, *b = w->b;
  long long kk = (long long) k;
  for (int i = 0; i < na; i++) { w->lo[i] = 0; w->hi[i] = nb; }

  for (;;) {

    long long total = 0;
    for (int i = 0; i < na; i++) total += w->hi[i] - w->lo[i];

    if (total <= 4 * (long long) na + 64) {
      int g = 0;
      for (int i = 0; i < na; i++)
        for (int j = w->lo[i]; j < w->hi[i]; j++) w->buf[g++] = a[i] - b[nb - 1 - j];
      qsort(w->buf, (size_t) g, sizeof(double), cmp_double);
      return w->buf[kk - 1];
    }

    // The weighted median of the rows' middle candidates.
    int r = 0;
    for (int i = 0; i < na; i++) {
      int len = w->hi[i] - w->lo[i];
      if (len <= 0) continue;
      w->mid[r].v = a[i] - b[nb - 1 - (w->lo[i] + len / 2)];
      w->mid[r].i = len;
      r++;
    }
    // Ties broken by weight, then any order gives the same pivot value.
    qsort(w->mid, (size_t) r, sizeof(at_pair_t), cmp_at_pair);
    long long acc = 0;
    double p = w->mid[r - 1].v;
    for (int e = 0; e < r; e++) {
      acc += w->mid[e].i;
      if (2 * acc >= total) { p = w->mid[e].v; break; }
    }

    hl_count(a, na, b, nb, p, 1, w->clt);
    hl_count(a, na, b, nb, p, 0, w->cle);

    long long below = 0, atmost = 0;
    for (int i = 0; i < na; i++) {
      int lo = w->lo[i], hi = w->hi[i];
      int c1 = w->clt[i] < lo ? lo : (w->clt[i] > hi ? hi : w->clt[i]);
      int c2 = w->cle[i] < lo ? lo : (w->cle[i] > hi ? hi : w->cle[i]);
      w->clt[i] = c1;
      w->cle[i] = c2;
      below  += c1 - lo;
      atmost += c2 - lo;
    }

    if      (kk <= below)  { for (int i = 0; i < na; i++) w->hi[i] = w->clt[i]; }
    else if (kk <= atmost) { return p; }
    else {
      kk -= atmost;
      for (int i = 0; i < na; i++) w->lo[i] = w->cle[i];
    }
  }
}


static const double *hl_x;
static const int    *hl_side;
static const double *hl_k;      // m x 2: the interval's ranks (NaN: none)
static int           hl_n, hl_m;
static double       *hl_mem;
static double       *hl_out;    // m x 3: median, lower, upper

static void *hl_worker (void *arg) {

  int thread_i  = ((worker_t *) arg)->i;
  int n_threads = ((worker_t *) arg)->n;
  int n = hl_n, m = hl_m;

  hl_work_t w;
  hl_init(&w, hl_mem + (size_t) thread_i * hl_doubles(n), n);

  for (int c = thread_i; c < m; c += n_threads) {

    const double *x = hl_x + (size_t) n * c;
    int na = 0, nb = 0;
    for (int s = 0; s < n; s++) {
      if (ISNAN(x[s])) continue;
      if      (hl_side[s] == 1) w.a[na++] = x[s];
      else if (hl_side[s] == 2) w.b[nb++] = x[s];
    }

    double *out = hl_out + c;
    out[0] = out[(size_t) m] = out[2 * (size_t) m] = R_NaN;
    if (na == 0 || nb == 0) continue;

    qsort(w.a, (size_t) na, sizeof(double), cmp_double);
    qsort(w.b, (size_t) nb, sizeof(double), cmp_double);

    // The median, as R's median(): the mean of the two middle values
    // (long double, refined) when there are an even number.
    double N    = (double) na * nb;
    double half = floor((N + 1) / 2);
    double v1   = hl_select(&w, na, nb, half);
    if (fmod(N, 2) == 1) out[0] = v1;
    else {
      double v2 = hl_select(&w, na, nb, half + 1);
      long double s = ((long double) v1 + v2) / 2;
      if (R_FINITE((double) s)) s += ((v1 - s) + (v2 - s)) / 2;
      out[0] = (double) s;
    }

    for (int e = 0; e < 2; e++) {
      double k = hl_k[c + (size_t) m * e];
      if (ISNAN(k) || k < 1 || k > N) continue;
      out[(size_t) m * (e + 1)] = hl_select(&w, na, nb, k);
    }
  }

  return NULL;
}


//======================================================
// R interface. x: n x m values (NaN missing). side: each
// sample's side, 1, 2, or 0 (left out). k: m x 2 ranks
// (1-based) of the interval's ends among each metric's
// differences, or NaN. Returns an m x 3 matrix: the
// median difference, and the differences of ranks k.
//======================================================
SEXP C_alpha_hl(SEXP sexp_x, SEXP sexp_side, SEXP sexp_k, SEXP sexp_n_threads) {

  int n = nrows(sexp_x), m = ncols(sexp_x);
  int n_thr = asInteger(sexp_n_threads);
  if (n_thr < 1) n_thr = 1;
  if (LENGTH(sexp_side) != n) error("`side` must have one value per sample.");  // # nocov

  SEXP result = PROTECT(allocMatrix(REALSXP, m, 3));

  int nt = threads_for(n_thr, (double) m * n * 200, 1e6);

  hl_x    = REAL(sexp_x);
  hl_side = INTEGER(sexp_side);
  hl_k    = REAL(sexp_k);
  hl_n    = n;
  hl_m    = m;
  hl_out  = REAL(result);
  hl_mem  = (double *) R_alloc((size_t) nt * hl_doubles(n), sizeof(double));

  run_parallel(hl_worker, nt, m < 100 ? 100 : m);

  UNPROTECT(1);
  return result;
}



//======================================================
// Least squares per metric.
//======================================================
static const double *alm_X, *alm_Y;
static int           alm_n, alm_p, alm_m;
static double        alm_tol;
static double       *alm_mem;
static int          *alm_imem;
static double       *alm_coef, *alm_eff, *alm_vc, *alm_rss;
static int          *alm_rank, *alm_nobs;

static size_t alm_doubles (int n, int p) {
  return flm_doubles(n, p, 0) + 3 * (size_t) n + (size_t) p + 4;
}

static void *alm_worker (void *arg) {

  int thread_i  = ((worker_t *) arg)->i;
  int n_threads = ((worker_t *) arg)->n;
  int n = alm_n, p = alm_p, m = alm_m;

  double *mem  = alm_mem + (size_t) thread_i * alm_doubles(n, p);
  int    *imem = alm_imem + (size_t) thread_i * ((size_t) n + p + 2);
  int    *rows = imem + p + 1;
  double *yo   = mem + flm_doubles(n, p, 0);
  double *qty  = yo + n;
  double *coef = qty + n;

  flm_t q;
  flm_init(&q, mem, imem, n, p, 0);

  for (int c = thread_i; c < m; c += n_threads) {

    const double *y = alm_Y + (size_t) n * c;
    int n_obs = 0;
    for (int i = 0; i < n; i++) if (!ISNAN(y[i])) { rows[n_obs] = i; yo[n_obs++] = y[i]; }
    alm_nobs[c] = n_obs;

    for (int j = 0; j < p; j++) {
      alm_coef[c + (size_t) m * j] = R_NaN;
      alm_eff[c + (size_t) m * j]  = R_NaN;
      for (int l = 0; l < p; l++) alm_vc[c + (size_t) m * (j + (size_t) p * l)] = R_NaN;
    }
    alm_rss[c]  = R_NaN;
    alm_rank[c] = 0;
    if (n_obs == 0) continue;

    flm_decompose(&q, alm_X, n, rows, n_obs, p, alm_tol);
    double rss;
    flm_fit(&q, yo, qty, coef, &rss);

    int rank = q.rank;
    alm_rank[c] = rank;
    alm_rss[c]  = rss;
    for (int j = 0; j < p; j++) alm_coef[c + (size_t) m * j] = coef[j];
    for (int k = 0; k < rank; k++) alm_eff[c + (size_t) m * q.pivot[k]] = qty[k];

    // (X'X)^-1 = R^-1 R^-T, of the estimable columns.
    const double *ri = q.rinv;
    for (int a = 0; a < rank; a++) for (int b = 0; b < rank; b++) {
      long double s = 0;
      for (int k = (a > b ? a : b); k < rank; k++)
        s += (long double) ri[a + (size_t) p * k] * ri[b + (size_t) p * k];
      alm_vc[c + (size_t) m * (q.pivot[a] + (size_t) p * q.pivot[b])] = (double) s;
    }
  }

  return NULL;
}


//======================================================
// R interface. X: n x p design; Y: n x m (NaN missing).
// Returns list(coef (m x p), effects (m x p: Q'y of each
// estimable column, by design column), xtxi (m x p x p),
// rss, rank, n (m each)); NaN where aliased.
//======================================================
SEXP C_alpha_lm(SEXP sexp_X, SEXP sexp_Y, SEXP sexp_tol, SEXP sexp_n_threads) {

  int n = nrows(sexp_X), p = ncols(sexp_X), m = ncols(sexp_Y);
  int n_thr = asInteger(sexp_n_threads);
  if (n_thr < 1) n_thr = 1;
  if (nrows(sexp_Y) != n) error("`Y` must have a row per sample.");  // # nocov

  const char *nms[] = { "coef", "effects", "xtxi", "rss", "rank", "n", "" };
  SEXP result = PROTECT(mkNamed(VECSXP, nms));
  SET_VECTOR_ELT(result, 0, allocMatrix(REALSXP, m, p));
  SET_VECTOR_ELT(result, 1, allocMatrix(REALSXP, m, p));
  SEXP s_vc = allocVector(REALSXP, (R_xlen_t) m * p * p);
  SET_VECTOR_ELT(result, 2, s_vc);
  SEXP dim  = PROTECT(allocVector(INTSXP, 3));
  INTEGER(dim)[0] = m; INTEGER(dim)[1] = p; INTEGER(dim)[2] = p;
  setAttrib(s_vc, R_DimSymbol, dim);
  SET_VECTOR_ELT(result, 3, allocVector(REALSXP, m));
  SET_VECTOR_ELT(result, 4, allocVector(INTSXP, m));
  SET_VECTOR_ELT(result, 5, allocVector(INTSXP, m));

  int nt = threads_for(n_thr, (double) m * n * p * p * 4, 1e6);

  alm_X    = REAL(sexp_X);
  alm_Y    = REAL(sexp_Y);
  alm_n    = n;
  alm_p    = p;
  alm_m    = m;
  alm_tol  = asReal(sexp_tol);
  alm_coef = REAL(VECTOR_ELT(result, 0));
  alm_eff  = REAL(VECTOR_ELT(result, 1));
  alm_vc   = REAL(s_vc);
  alm_rss  = REAL(VECTOR_ELT(result, 3));
  alm_rank = INTEGER(VECTOR_ELT(result, 4));
  alm_nobs = INTEGER(VECTOR_ELT(result, 5));
  alm_mem  = (double *) R_alloc((size_t) nt * alm_doubles(n, p), sizeof(double));
  alm_imem = (int *)    R_alloc((size_t) nt * ((size_t) n + p + 2), sizeof(int));

  run_parallel(alm_worker, nt, m < 100 ? 100 : m);

  UNPROTECT(2);
  return result;
}



//======================================================
// Random-intercept models per metric.
//======================================================
static const double *amm_X, *amm_Y;
static const int    *amm_grp;    // n: 0-based groups
static int           amm_n, amm_p, amm_m, amm_J;
static double       *amm_mem;
static double       *amm_coef, *amm_df, *amm_vc, *amm_dv, *amm_A;
static double       *amm_theta, *amm_sigma;
static int          *amm_nobs, *amm_ngrp;

static size_t amm_doubles (int n, int p, int J) {
  return (size_t) n * p + (size_t) n + lmm_design_doubles(n, p, J) + lmm_doubles(n, p, J)
    + 2 * (size_t) p * p + 2 * (size_t) p + 8;
}

static long double *amm_ld;     // per thread: J + 1
static int         *amm_imem;   // per thread: n + J + 2

static void *amm_worker (void *arg) {

  int thread_i  = ((worker_t *) arg)->i;
  int n_threads = ((worker_t *) arg)->n;
  int n = amm_n, p = amm_p, m = amm_m, J = amm_J;
  size_t pp = (size_t) p * p;

  double *mem  = amm_mem + (size_t) thread_i * amm_doubles(n, p, J);
  double *Xo   = mem;  mem += (size_t) n * p;
  double *yo   = mem;  mem += n;
  double *dmem = mem;  mem += lmm_design_doubles(n, p, J);
  double *fmem = mem;  mem += lmm_doubles(n, p, J);
  double *vc   = mem;  mem += pp;
  double *dv   = mem;  mem += pp;
  double *coef = mem;  mem += p;
  double *df   = mem;  mem += p;
  double *amat = mem;

  long double *acc = amm_ld + (size_t) thread_i * ((size_t) J + 1);
  int *grp = amm_imem + (size_t) thread_i * ((size_t) n + J + 2);
  int *map = grp + n + 1;

  for (int c = thread_i; c < m; c += n_threads) {

    const double *y = amm_Y + (size_t) n * c;

    // The observed rows, and their groups renumbered in order.
    for (int j = 0; j < J; j++) map[j] = -1;
    int n_obs = 0;
    for (int i = 0; i < n; i++) if (!ISNAN(y[i])) map[amm_grp[i]] = 0;
    int Jo = 0;
    for (int j = 0; j < J; j++) if (map[j] == 0) map[j] = Jo++; else map[j] = -1;
    for (int i = 0; i < n; i++) {
      if (ISNAN(y[i])) continue;
      yo[n_obs]  = y[i];
      grp[n_obs] = map[amm_grp[i]];
      n_obs++;
    }
    for (int k = 0; k < p; k++) {
      int r = 0;
      for (int i = 0; i < n; i++) if (!ISNAN(y[i])) Xo[r++ + (size_t) n_obs * k] = amm_X[i + (size_t) n * k];
    }

    amm_nobs[c]  = n_obs;
    amm_ngrp[c]  = Jo;
    amm_theta[c] = amm_sigma[c] = R_NaN;
    for (int k = 0; k < p; k++) {
      amm_coef[c + (size_t) m * k] = amm_df[c + (size_t) m * k] = R_NaN;
      for (int l = 0; l < p; l++) {
        amm_vc[c + (size_t) m * (k + (size_t) p * l)] = R_NaN;
        amm_dv[c + (size_t) m * (k + (size_t) p * l)] = R_NaN;
      }
    }
    for (int e = 0; e < 3; e++) amm_A[c + (size_t) m * e] = R_NaN;
    if (n_obs - p < 1 || Jo < 2) continue;

    lmm_design_t d;
    lmm_design_init_mem(&d, Xo, grp, n_obs, p, Jo, dmem, acc);
    double sigma, dev;
    double t = lmm_fit_ext(&d, yo, -1, fmem, coef, vc, df, &sigma, &dev, dv, amat);

    amm_theta[c] = t;
    amm_sigma[c] = sigma;
    for (int k = 0; k < p; k++) {
      amm_coef[c + (size_t) m * k] = coef[k];
      amm_df[c + (size_t) m * k]   = df[k];
      for (int l = 0; l < p; l++) {
        amm_vc[c + (size_t) m * (k + (size_t) p * l)] = vc[k + (size_t) p * l];
        amm_dv[c + (size_t) m * (k + (size_t) p * l)] = dv[k + (size_t) p * l];
      }
    }
    for (int e = 0; e < 3; e++) amm_A[c + (size_t) m * e] = amat[e];
  }

  return NULL;
}


// An m x p x p array, as list element `i` of `result`.
static double *amm_array (SEXP result, int i, int m, int p) {
  SEXP a   = PROTECT(allocVector(REALSXP, (R_xlen_t) m * p * p));
  SEXP dim = PROTECT(allocVector(INTSXP, 3));
  INTEGER(dim)[0] = m; INTEGER(dim)[1] = p; INTEGER(dim)[2] = p;
  setAttrib(a, R_DimSymbol, dim);
  SET_VECTOR_ELT(result, i, a);
  UNPROTECT(2);
  return REAL(a);
}


//======================================================
// R interface. X: n x p design (full rank); Y: n x m
// (NaN missing); groups: each sample's random-intercept
// group, 1..J. Each metric is fitted to its observed
// rows (and their groups). Returns list(coef, df (m x p:
// Satterthwaite's, per coefficient), vcov, dvdt (m x p x
// p: Var(b) and its derivative in theta), amat (m x 3:
// 2 Hess^-1 in (theta, sigma), as tt, ts, ss), theta,
// sigma, n, n_groups (m each)).
//======================================================
SEXP C_alpha_lmm(SEXP sexp_X, SEXP sexp_Y, SEXP sexp_groups, SEXP sexp_n_threads) {

  int n = nrows(sexp_X), p = ncols(sexp_X), m = ncols(sexp_Y);
  int n_thr = asInteger(sexp_n_threads);
  if (n_thr < 1) n_thr = 1;
  if (nrows(sexp_Y) != n || LENGTH(sexp_groups) != n) error("Dimensions don't match.");  // # nocov

  int *grp = (int *) R_alloc((size_t) n + 1, sizeof(int));
  int J = 0;
  for (int i = 0; i < n; i++) {
    grp[i] = INTEGER(sexp_groups)[i] - 1;
    if (grp[i] < 0) error("`groups` must be positive codes.");  // # nocov
    if (grp[i] + 1 > J) J = grp[i] + 1;
  }

  const char *nms[] = { "coef", "df", "vcov", "dvdt", "amat", "theta", "sigma", "n", "n_groups", "" };
  SEXP result = PROTECT(mkNamed(VECSXP, nms));
  SET_VECTOR_ELT(result, 0, allocMatrix(REALSXP, m, p));
  SET_VECTOR_ELT(result, 1, allocMatrix(REALSXP, m, p));
  amm_vc = amm_array(result, 2, m, p);
  amm_dv = amm_array(result, 3, m, p);
  SET_VECTOR_ELT(result, 4, allocMatrix(REALSXP, m, 3));
  SET_VECTOR_ELT(result, 5, allocVector(REALSXP, m));
  SET_VECTOR_ELT(result, 6, allocVector(REALSXP, m));
  SET_VECTOR_ELT(result, 7, allocVector(INTSXP, m));
  SET_VECTOR_ELT(result, 8, allocVector(INTSXP, m));

  int nt = threads_for(n_thr, (double) m * n * p * p * 200, 1e6);

  amm_X     = REAL(sexp_X);
  amm_Y     = REAL(sexp_Y);
  amm_grp   = grp;
  amm_n     = n;
  amm_p     = p;
  amm_m     = m;
  amm_J     = J;
  amm_coef  = REAL(VECTOR_ELT(result, 0));
  amm_df    = REAL(VECTOR_ELT(result, 1));
  amm_A     = REAL(VECTOR_ELT(result, 4));
  amm_theta = REAL(VECTOR_ELT(result, 5));
  amm_sigma = REAL(VECTOR_ELT(result, 6));
  amm_nobs  = INTEGER(VECTOR_ELT(result, 7));
  amm_ngrp  = INTEGER(VECTOR_ELT(result, 8));
  amm_mem   = (double *)      R_alloc((size_t) nt * amm_doubles(n, p, J), sizeof(double));
  amm_ld    = (long double *) R_alloc((size_t) nt * ((size_t) J + 1), sizeof(long double));
  amm_imem  = (int *)         R_alloc((size_t) nt * ((size_t) n + J + 2), sizeof(int));

  run_parallel(amm_worker, nt, m < 100 ? 100 : m);

  UNPROTECT(1);
  return result;
}



//======================================================
// Correlations per metric.
//======================================================
static const double *ac_x, *ac_y;
static int           ac_n, ac_m, ac_rank;
static double       *ac_r, *ac_mem;
static at_pair_t    *ac_pairs;
static int          *ac_nobs;

// Pearson's r of u and v (k values): centred sums, long double.
static double pearson (const double *u, const double *v, int k) {
  if (k < 2) return R_NaN;
  long double su = 0, sv = 0;
  for (int i = 0; i < k; i++) { su += u[i]; sv += v[i]; }
  long double mu = su / k, mv = sv / k;
  long double suu = 0, svv = 0, suv = 0;
  for (int i = 0; i < k; i++) {
    long double a = u[i] - mu, b = v[i] - mv;
    suu += a * a; svv += b * b; suv += a * b;
  }
  if (!(suu > 0) || !(svv > 0)) return R_NaN;
  double r = (double) (suv / sqrtl(suu * svv));
  if (r > 1) r = 1;
  if (r < -1) r = -1;
  return r;
}

static void *ac_worker (void *arg) {

  int thread_i  = ((worker_t *) arg)->i;
  int n_threads = ((worker_t *) arg)->n;
  int n = ac_n, m = ac_m;

  double    *u  = ac_mem + (size_t) thread_i * (4 * (size_t) n + 4);
  double    *v  = u + n + 1;
  double    *ru = v + n + 1;
  double    *rv = ru + n + 1;
  at_pair_t *pr = ac_pairs + (size_t) thread_i * ((size_t) n + 1);

  for (int c = thread_i; c < m; c += n_threads) {

    const double *x = ac_x + (size_t) n * c;
    int k = 0;
    for (int s = 0; s < n; s++) {
      if (ISNAN(x[s]) || ISNAN(ac_y[s])) continue;
      u[k] = x[s];
      v[k] = ac_y[s];
      k++;
    }
    ac_nobs[c] = k;

    if (ac_rank) {
      for (int i = 0; i < k; i++) { pr[i].v = u[i]; pr[i].i = i; }
      average_ranks(pr, k, ru);
      for (int i = 0; i < k; i++) { pr[i].v = v[i]; pr[i].i = i; }
      average_ranks(pr, k, rv);
      ac_r[c] = pearson(ru, rv, k);
    }
    else {
      ac_r[c] = pearson(u, v, k);
    }
  }

  return NULL;
}


//======================================================
// R interface. x: n x m (NaN missing); y: n (NaN
// missing); spearman: TRUE to correlate average ranks.
// Returns list(n, r) (m each).
//======================================================
SEXP C_alpha_cor(SEXP sexp_x, SEXP sexp_y, SEXP sexp_spearman, SEXP sexp_n_threads) {

  int n = nrows(sexp_x), m = ncols(sexp_x);
  int n_thr = asInteger(sexp_n_threads);
  if (n_thr < 1) n_thr = 1;
  if (LENGTH(sexp_y) != n) error("`y` must have one value per sample.");  // # nocov

  const char *nms[] = { "n", "r", "" };
  SEXP result = PROTECT(mkNamed(VECSXP, nms));
  SET_VECTOR_ELT(result, 0, allocVector(INTSXP, m));
  SET_VECTOR_ELT(result, 1, allocVector(REALSXP, m));

  int nt = threads_for(n_thr, (double) m * n * 50, 1e6);

  ac_x     = REAL(sexp_x);
  ac_y     = REAL(sexp_y);
  ac_n     = n;
  ac_m     = m;
  ac_rank  = asLogical(sexp_spearman) == TRUE;
  ac_nobs  = INTEGER(VECTOR_ELT(result, 0));
  ac_r     = REAL(VECTOR_ELT(result, 1));
  ac_mem   = (double *)    R_alloc((size_t) nt * (4 * (size_t) n + 4), sizeof(double));
  ac_pairs = (at_pair_t *) R_alloc((size_t) nt * ((size_t) n + 1), sizeof(at_pair_t));

  run_parallel(ac_worker, nt, m < 100 ? 100 : m);

  UNPROTECT(1);
  return result;
}
