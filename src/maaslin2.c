// Copyright (c) 2026 ecodive authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// maaslin2() is a C port of the per-feature steps of MaAsLin 2 (Maaslin2
// 1.28.0, Bioconductor: R/Maaslin2.R Maaslin2()'s abundance, prevalence
// and variance filters; R/utility_scripts.R TSSnorm(), CLRnorm(), LOG(),
// LOGIT(), AST(); R/fit.R fit.data()'s LM fits), restructured for ecodive
// (see plans/maaslin2.md), under this license:
//
//   Copyright (c) 2018 Harvard School of Public Health
//
//   Permission is hereby granted, free of charge, to any person obtaining a
//   copy of this software and associated documentation files (the
//   "Software"), to deal in the Software without restriction, including
//   without limitation the rights to use, copy, modify, merge, publish,
//   distribute, sublicense, and/or sell copies of the Software, and to
//   permit persons to whom the Software is furnished to do so, subject to
//   the following conditions:
//
//   The above copyright notice and this permission notice shall be included
//   in all copies or substantial portions of the Software.
//
//   THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS
//   OR IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF
//   MERCHANTABILITY, FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT.
//   IN NO EVENT SHALL THE AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY
//   CLAIM, DAMAGES OR OTHER LIABILITY, WHETHER IN AN ACTION OF CONTRACT,
//   TORT OR OTHERWISE, ARISING FROM, OUT OF OR IN CONNECTION WITH THE
//   SOFTWARE OR THE USE OR OTHER DEALINGS IN THE SOFTWARE.
//
// The rest of this file is Copyright 2026 ecodive authors, under the MIT
// license above. MaAsLin 2 fits one R model per feature (glm(family =
// gaussian), lmerTest::lmer(); GPL, their code was not read), normalizing
// with vegan's decostand() and chemometrics' clr() (GPL, not read either:
// the formulas are MaAsLin 2's own and their documented ones). Here:
//
//   * The filters, on the input values: a feature is kept when more than
//     min_samples samples have a value above min_abundance, and its
//     variance over the samples (n - 1) is above min_variance.
//   * The normalizations, over the kept features only: percent (TSS),
//     each sample's values divided by its total (at least DBL_EPSILON,
//     summed in feature order in long double); clr (MaAsLin 2's CLR),
//     log(x + 1) minus its mean over the sample's kept features; css
//     (CSSnorm(): metagenomeSeq's cumNorm(p = cumNormStat()) and
//     MRcounts(norm = TRUE)), each value divided by the sample's
//     normFactor / 1000, from src/norm_css.c's port of metagenomeSeq
//     (Artistic-2.0, see that file) with cumNormStat()'s rules
//     (CSS_STAT); tmm (TMMnorm(): edgeR's TMM), x / E * mean(E), E = N f
//     the effective library sizes, from src/size_factors.c's TMM.
//   * The transforms, per feature: log2 with zeros replaced by half the
//     feature's smallest positive value; logit, log(x / (1 - x)) with
//     non-finite values set to 0; arcsine square root.
//   * The fits, the same design for every feature: least squares from one
//     pivoted QR of the design (feature_lm.c, glm()'s tolerance 1e-11), or
//     REML with one random intercept and Satterthwaite's degrees of
//     freedom (feature_lmm.c), from one setup of the design.
//
// Every feature is independent of the others, so the results are the same
// for any number of threads.

#include "ecodive.h"
#include "norm_css.h"

#define M2_NORM_NONE    0
#define M2_NORM_PERCENT 1
#define M2_NORM_CLR     2
#define M2_NORM_CSS     3
#define M2_NORM_TMM     4

#define M2_TR_NONE      0
#define M2_TR_LOG       1
#define M2_TR_LOGIT     2
#define M2_TR_AST       3

// Feature statuses.
#define M2_OK           0
#define M2_PREVALENCE   1   // filtered: min_abundance / min_prevalence
#define M2_VARIANCE     2   // filtered: min_variance
#define M2_SAME         3   // all transformed values the same
#define M2_FAILED       4   // the mixed model did not converge
#define M2_AST_RANGE    5   // AST of a value beyond [-1, 1]


static da_table_t    m2_tab;
static const int    *m2_status_in;     // D: 0 kept, else filtered
static double       *m2_div;           // n: each sample's divisor (percent, css, tmm) or mean log (clr)
static double        m2_mul;           // tmm: the mean effective library size
static int           m2_norm, m2_tr;
static const double *m2_X;
static int           m2_P;
static const flm_t  *m2_qr;            // the design's QR (fixed effects)
static const lmm_design_t *m2_lmm;     // the design with its groups, or NULL

static double *m2_mem;  static size_t m2_mem_sz;   // per thread doubles

static double *m2_coef, *m2_se, *m2_df;            // D x P
static double *m2_mean, *m2_rsd, *m2_theta;        // D
static int    *m2_status;                          // D



//======================================================
// One feature's normalized, transformed values in every
// sample. Returns a status (M2_OK; M2_SAME for log of a
// feature without a positive value; M2_AST_RANGE).
//======================================================
static int m2_column (int f, double *y) {

  int n = m2_tab.n;

  // Zeros: 0, or log(0 + 1) minus the sample's mean (clr).
  for (int s = 0; s < n; s++) y[s] = m2_norm == M2_NORM_CLR ? -m2_div[s] : 0;

  for (int e = m2_tab.fpos[f]; e < m2_tab.fpos[f + 1]; e++) {
    int    s = m2_tab.fsam[e];
    double v = m2_tab.fval[e];
    if      (m2_norm == M2_NORM_PERCENT ||
             m2_norm == M2_NORM_CSS)     v = v / m2_div[s];
    else if (m2_norm == M2_NORM_TMM)     v = v / m2_div[s] * m2_mul;
    else if (m2_norm == M2_NORM_CLR)     v = log(v + 1) - m2_div[s];
    y[s] = v;
  }

  if (m2_tr == M2_TR_LOG) {
    // LOG(): zeros replaced by half the smallest positive value.
    double mn = R_PosInf;
    for (int s = 0; s < n; s++) if (y[s] > 0 && y[s] < mn) mn = y[s];
    if (mn == R_PosInf) return M2_SAME;   // no positive value: all log2(Inf)
    for (int s = 0; s < n; s++) y[s] = log2(y[s] == 0 ? mn / 2 : y[s]);
  }
  else if (m2_tr == M2_TR_LOGIT) {
    // LOGIT(): log(x / (1 - x)), non-finite (x = 0 or 1) set to 0.
    for (int s = 0; s < n; s++) {
      double v = log(y[s] / (1 - y[s]));
      y[s] = R_FINITE(v) ? v : 0;
    }
  }
  else if (m2_tr == M2_TR_AST) {
    for (int s = 0; s < n; s++) {
      double a = fabs(y[s]);
      if (a > 1) return M2_AST_RANGE;   // # nocov: maaslin2() checks the values first
      double v = asin(sqrt(a));
      y[s] = y[s] < 0 ? -v : v;
    }
  }

  return M2_OK;
}



//======================================================
// The workers: features interleaved over threads.
//======================================================
static void *m2_worker (void *arg) {

  int thread_i  = ((worker_t *) arg)->i;
  int n_threads = ((worker_t *) arg)->n;

  int n = m2_tab.n, D = m2_tab.D, P = m2_P;
  double *mem  = m2_mem + (size_t) thread_i * m2_mem_sz;
  double *y    = mem;  mem += n;
  double *qty  = mem;  mem += n;
  double *coef = mem;  mem += P;
  double *se   = mem;  mem += P;
  double *df   = mem;  mem += P;
  double *vc   = mem;  mem += (size_t) P * P;
  double *work = mem;  mem += (size_t) n + 3 * (size_t) P;
  double *lmem = mem;

  for (int f = thread_i; f < D; f += n_threads) {

    for (int j = 0; j < P; j++) coef[j] = se[j] = df[j] = R_NaN;
    double rsd = R_NaN, th = R_NaN, mean = R_NaN;
    int status = m2_status_in[f];

    if (!status) status = m2_column(f, y);

    if (!status) {
      long double s = 0;
      for (int i = 0; i < n; i++) s += y[i];
      mean = (double) (s / n);

      int same = 1;
      for (int i = 1; i < n; i++) if (y[i] != y[0]) { same = 0; break; }
      if (same) status = M2_SAME;
    }

    if (!status && !m2_lmm) {
      // The shared QR, with this thread's scratch.
      flm_t q = *m2_qr;
      q.work  = work;
      double rss;
      flm_fit(&q, y, qty, coef, &rss);
      flm_se(&q, y, qty, rss, 0, se, NULL);
      double dof = n - q.rank;
      for (int j = 0; j < P; j++) df[j] = ISNAN(coef[j]) ? R_NaN : dof;
      if (dof > 0) rsd = sqrt(rss / dof);
    }

    else if (!status) {
      double sigma, dev;
      double t = lmm_fit(m2_lmm, y, -1, lmem, coef, vc, df, &sigma, &dev);
      if (ISNAN(t)) {  // # nocov start: lmm_fit() finds the REML optimum of any full-rank design
        status = M2_FAILED;
        for (int j = 0; j < P; j++) coef[j] = df[j] = R_NaN;
      }  // # nocov end
      else {
        for (int j = 0; j < P; j++) se[j] = sqrt(vc[j + (size_t) P * j]);
        rsd = sigma;
        th  = t;
      }
    }

    for (int j = 0; j < P; j++) {
      m2_coef[f + (size_t) D * j] = coef[j];
      m2_se[f + (size_t) D * j]   = se[j];
      m2_df[f + (size_t) D * j]   = df[j];
    }
    m2_status[f] = status;
    m2_mean[f]   = mean;
    m2_rsd[f]    = rsd;
    m2_theta[f]  = th;
  }

  return NULL;
}



//======================================================
// R interface.
//
//   counts, margin  The table (any supported class).
//   min_abundance   A value counts toward prevalence when
//                   above this.
//   min_samples     A feature is kept when more samples
//                   than this have such values,
//   min_variance    and its variance (n - 1) is above this.
//   norm            0 none, 1 percent (TSS), 2 clr (CLR),
//                   3 css (CSS), 4 tmm (TMM). css and tmm
//                   raise "m2_sample <code> <sample>" (1
//                   empty over the kept features, 2 a CSS
//                   factor that isn't positive), which R
//                   rewords with the sample's name.
//   transform       0 none, 1 log, 2 logit, 3 ast.
//   X               n x P design.
//   groups          1-based random intercept groups, or
//                   NULL.
//
// Returns list(coef, se, df (D x P), status, n_nonzero,
// n_above, variance, mean, resid_sd, theta (D)). status:
// 0 fitted, 1 / 2 filtered by prevalence / variance, 3
// all values the same, 4 the mixed model failed, 5 AST
// out of range. mean: the mean transformed value.
//======================================================
SEXP C_maaslin2_fit(
    SEXP sexp_counts, SEXP sexp_margin, SEXP sexp_min_abundance,
    SEXP sexp_min_samples, SEXP sexp_min_variance, SEXP sexp_norm,
    SEXP sexp_transform, SEXP sexp_X, SEXP sexp_groups, SEXP sexp_n_threads ) {

  int n_thr = asInteger(sexp_n_threads);
  if (n_thr < 1) n_thr = 1;

  double min_ab  = asReal(sexp_min_abundance);
  double min_smp = asReal(sexp_min_samples);
  double min_var = asReal(sexp_min_variance);
  m2_norm = asInteger(sexp_norm);
  m2_tr   = asInteger(sexp_transform);

  da_table_init(sexp_counts, sexp_margin, 0, 0, n_thr, &m2_tab);
  int n = m2_tab.n, D = m2_tab.D;

  if (nrows(sexp_X) != n) error("The design must have one row per sample.");  // # nocov
  int P = ncols(sexp_X);
  m2_X = REAL(sexp_X);
  m2_P = P;

  const char *nms[] = {
    "coef", "se", "df", "status", "n_nonzero", "n_above", "variance",
    "mean", "resid_sd", "theta", "" };
  SEXP result = PROTECT(mkNamed(VECSXP, nms));
  SEXP s_coef = allocMatrix(REALSXP, D, P); SET_VECTOR_ELT(result, 0, s_coef);
  SEXP s_se   = allocMatrix(REALSXP, D, P); SET_VECTOR_ELT(result, 1, s_se);
  SEXP s_df   = allocMatrix(REALSXP, D, P); SET_VECTOR_ELT(result, 2, s_df);
  SEXP s_st   = allocVector(INTSXP, D);     SET_VECTOR_ELT(result, 3, s_st);
  SEXP s_nz   = allocVector(INTSXP, D);     SET_VECTOR_ELT(result, 4, s_nz);
  SEXP s_ab   = allocVector(INTSXP, D);     SET_VECTOR_ELT(result, 5, s_ab);
  SEXP s_var  = allocVector(REALSXP, D);    SET_VECTOR_ELT(result, 6, s_var);
  SEXP s_mn   = allocVector(REALSXP, D);    SET_VECTOR_ELT(result, 7, s_mn);
  SEXP s_rsd  = allocVector(REALSXP, D);    SET_VECTOR_ELT(result, 8, s_rsd);
  SEXP s_th   = allocVector(REALSXP, D);    SET_VECTOR_ELT(result, 9, s_th);


  //--------------------------------------------------------
  // The filters, on the input values. The variance as
  // var(): a long double mean, corrected by the mean
  // deviation, then the sum of squares.
  //--------------------------------------------------------
  int *st_in = (int *) R_alloc((size_t) D + 1, sizeof(int));
  for (int f = 0; f < D; f++) {
    int lo = m2_tab.fpos[f], hi = m2_tab.fpos[f + 1], nnz = hi - lo;
    int nz = 0, above = 0;
    long double sum = 0;
    for (int e = lo; e < hi; e++) {
      double v = m2_tab.fval[e];
      if (v > 0)      nz++;
      if (v > min_ab) above++;
      sum += v;
    }
    if (0 > min_ab) above += n - nnz;

    double var = R_NaN;
    if (n > 1) {
      long double m = sum / n;
      if (R_FINITE((double) m)) {
        long double t = 0;
        for (int e = lo; e < hi; e++) t += m2_tab.fval[e] - m;
        t += (n - nnz) * (0 - m);
        m += t / n;
      }
      long double ss = 0;
      for (int e = lo; e < hi; e++) { long double d = m2_tab.fval[e] - m; ss += d * d; }
      ss += (n - nnz) * (m * m);
      var = (double) (ss / (n - 1));
    }

    INTEGER(s_nz)[f]  = nz;
    INTEGER(s_ab)[f]  = above;
    REAL(s_var)[f]    = var;
    st_in[f] = !(above > min_smp) ? M2_PREVALENCE : (!(var > min_var) ? M2_VARIANCE : M2_OK);
  }
  m2_status_in = st_in;


  //--------------------------------------------------------
  // Each sample's divisor over the kept features.
  //--------------------------------------------------------
  m2_div = (double *) R_alloc((size_t) n + 1, sizeof(double));
  if (m2_norm == M2_NORM_PERCENT || m2_norm == M2_NORM_CLR) {
    long double *tot = alloc_ldouble((size_t) n + 1);
    int kept = 0;
    for (int s = 0; s < n; s++) tot[s] = 0;
    for (int f = 0; f < D; f++) {
      if (st_in[f]) continue;
      kept++;
      for (int e = m2_tab.fpos[f]; e < m2_tab.fpos[f + 1]; e++)
        tot[m2_tab.fsam[e]] += m2_norm == M2_NORM_PERCENT ?
          (long double) m2_tab.fval[e] : (long double) log(m2_tab.fval[e] + 1);
    }
    for (int s = 0; s < n; s++) {
      if (m2_norm == M2_NORM_PERCENT) {
        double t = (double) tot[s];
        m2_div[s] = t > DBL_EPSILON ? t : DBL_EPSILON;
      }
      else {
        m2_div[s] = kept ? (double) (tot[s] / kept) : 0;
      }
    }
  }
  else if (m2_norm == M2_NORM_CSS || m2_norm == M2_NORM_TMM) {

    // The kept features' values by sample, in feature order
    // (a counting sort of the table by feature).
    int *beg = (int *) R_alloc((size_t) n + 1, sizeof(int));
    int *end = (int *) R_alloc((size_t) n + 1, sizeof(int));
    for (int s = 0; s <= n; s++) beg[s] = 0;
    int kept = 0, nnz = 0;
    for (int f = 0; f < D; f++) {
      if (st_in[f]) continue;
      kept++;
      for (int e = m2_tab.fpos[f]; e < m2_tab.fpos[f + 1]; e++)
        if (m2_tab.fval[e] != 0) { beg[m2_tab.fsam[e] + 1]++; nnz++; }
    }
    for (int s = 0; s < n; s++) beg[s + 1] += beg[s];
    for (int s = 0; s < n; s++) end[s] = beg[s];
    int    *otu = (int *)    R_alloc((size_t) nnz + 1, sizeof(int));
    double *val = (double *) R_alloc((size_t) nnz + 1, sizeof(double));
    for (int f = 0, k = 0; f < D; f++) {
      if (st_in[f]) continue;
      for (int e = m2_tab.fpos[f]; e < m2_tab.fpos[f + 1]; e++) {
        double v = m2_tab.fval[e];
        if (v == 0) continue;
        int s = m2_tab.fsam[e], d = end[s]++;
        otu[d] = k;
        val[d] = v;
      }
      k++;
    }
    for (int s = 0; s < n; s++)
      if (end[s] == beg[s]) error("m2_sample 1 %d", s + 1);

    if (m2_norm == M2_NORM_CSS) {
      double p, *nf = (double *) R_alloc((size_t) n + 1, sizeof(double));
      int    bad = 0;
      int    rc  = css_factors(n, kept, beg, end, val, CSS_STAT, n_thr, &p, nf, &bad);
      if (rc) error("m2_sample 2 %d", bad + 1);  // CSS_ERR_FACTOR: empty samples are checked above
      for (int s = 0; s < n; s++) m2_div[s] = nf[s] / 1000;
    }
    else {
      double *f = (double *) R_alloc((size_t) n + 1, sizeof(double));
      double *N = (double *) R_alloc((size_t) n + 1, sizeof(double));
      int     ref = 0;
      tmm_factors(n, kept, beg, end, otu, val, n_thr, f, N, &ref);
      long double sum = 0;
      for (int s = 0; s < n; s++) { m2_div[s] = N[s] * f[s]; sum += m2_div[s]; }
      m2_mul = (double) (sum / n);
    }
  }
  else {
    for (int s = 0; s < n; s++) m2_div[s] = 1;
  }


  //--------------------------------------------------------
  // The design, once.
  //--------------------------------------------------------
  int *grp = NULL, J = 0;
  if (!isNull(sexp_groups)) {
    grp = (int *) R_alloc((size_t) n + 1, sizeof(int));
    for (int s = 0; s < n; s++) { grp[s] = INTEGER(sexp_groups)[s] - 1; if (grp[s] + 1 > J) J = grp[s] + 1; }
  }

  flm_t qr;
  lmm_design_t lmm;
  m2_qr = NULL; m2_lmm = NULL;
  if (grp) {
    lmm_design_init(&lmm, m2_X, grp, n, P, J);
    m2_lmm = &lmm;
  }
  else {
    double *fmem  = (double *) R_alloc(flm_doubles(n, P, 0), sizeof(double));
    int    *fimem = (int *)    R_alloc((size_t) P + 1, sizeof(int));
    flm_init(&qr, fmem, fimem, n, P, 0);
    flm_decompose(&qr, m2_X, n, NULL, n, P, 1e-11);
    m2_qr = &qr;
  }

  int nt = threads_for(n_thr, (double) D * n * (P + 2) * (grp ? 40 : 2), 1e6);

  m2_mem_sz = 3 * (size_t) n + 3 * (size_t) P + (size_t) P * P + 3 * (size_t) P + 16;
  if (grp) m2_mem_sz += lmm_doubles(n, P, J);
  m2_mem = (double *) R_alloc((size_t) nt * m2_mem_sz, sizeof(double));

  m2_coef = REAL(s_coef); m2_se = REAL(s_se); m2_df = REAL(s_df);
  m2_status = INTEGER(s_st);
  m2_mean = REAL(s_mn); m2_rsd = REAL(s_rsd); m2_theta = REAL(s_th);

  run_parallel(m2_worker, nt, D < 100 ? 100 : D);

  UNPROTECT(1);
  return result;
}
