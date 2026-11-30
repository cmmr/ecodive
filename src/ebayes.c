// Copyright (c) 2026 ecodive authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// limma's empirical Bayes moderation of per-feature variances: shared by
// limma(), limma_voom() and, later, edger() (item 93) and metagenomeseq()
// (item 94). See plans/edger.md, "Shared empirical Bayes".
//
// Clean room: written from Smyth (2004, "Linear models and empirical Bayes
// methods for assessing differential expression in microarray
// experiments", SAGMB 3(1), article 3: section 6.2 and the appendix),
// Phipson et al. (2016, AOAS 10:946-963) and limma's documentation
// (fitfdist.Rd, squeezeVar.Rd, ebayes.Rd, trigammainverse.Rd,
// classifytestsF.Rd); limma (GPL) was run for its outputs only, never
// read. The details its documentation leaves open were settled from
// limma 4.0.0's outputs, as plans/edger.md records:
//
//   - fitFDist() leaves out values that are NA, negative or infinite, and
//     those with df1 NA or <= 0; with none left, scale and df2 are NaN;
//     with one, scale is that value and df2 is 0.
//   - Values below 1e-5 times their median are raised to it (a median of
//     0 counts as 1), with limma's warnings (flags here).
//   - With a covariate, log(x) + logmdigamma(df1 / 2) is regressed on a
//     natural cubic spline in it with k = 0, 1, 2, 3 degrees of freedom
//     for 1-2, 3-5, 6-29 and 30+ values (at most the number of distinct
//     covariate values - 1), interior knots at type 7 quantiles of the
//     covariate (as splines::ns(x, df = k)); the residual variance divides
//     by G - k - 1. Left-out values get the curve's prediction.
//   - When the moments give no finite df2 (the log variances vary no more
//     than chance), df2 is infinite and the scale is the mean of the
//     (raised) values without a covariate, the exponentiated trend of the
//     log values with one.
//   - squeezeVar(): a feature with df 0 gets the prior variance; with
//     df2 infinite every feature does.
//
// Interface (declared in ecodive.h):
//
//   eb_logmdigamma(x)             log(x) - digamma(x), accurate for large x.
//   eb_trigamma_inverse(x)        y with trigamma(y) = x.
//   eb_fit_fdist(G, x, df1, cov, scale, df2)
//                                 limma's fitFDist(): scale (G values with
//                                 a covariate, else 1) and df2; returns
//                                 EB_WARN_* flags.
//   eb_squeeze_var(G, var, df, cov, method, var_post, var_prior, df_prior)
//                                 limma's squeezeVar(): method EB_FIT_LEGACY
//                                 (fitFDist()); EB_FIT_UNEQUAL_DF1 is the
//                                 place for fitFDistUnequalDF1() (item 93).
//   eb_moderated_t(...)           moderated t and total df (eBayes()).
//   eb_moderated_f(q, t, chol)    moderated F of q t-statistics, given the
//                                 Cholesky factor of their correlation.
//
// Everything here runs on one thread, in a fixed order: no R API calls
// beyond memory (R_alloc), so threads could call eb_moderated_*(), but the
// fits are cross-feature reductions and run once.

#include "ecodive.h"
#include "special.h"


//======================================================
// log(x) - digamma(x) for x > 0, without the
// cancellation of the difference for large x: the
// recurrence up to x >= 10, then the asymptotic series
// 1/(2x) + sum B_2k / (2k x^2k).
//======================================================
double eb_logmdigamma (double x) {
  if (!(x > 0)) return R_NaN;
  if (!R_FINITE(x)) return 0;
  double r = 0, x0 = x;
  while (x < 10) { r += 1 / x; x += 1; }
  double f = 1 / (x * x);
  double t = f * (1.0 / 12 + f * (-1.0 / 120 + f * (1.0 / 252 + f * (-1.0 / 240 +
             f * (1.0 / 132 + f * (-691.0 / 32760 + f * (1.0 / 12)))))));
  return r + log(x0 / x) + 0.5 / x + t;
}



//======================================================
// The inverse of trigamma (Smyth 2004, appendix):
// Newton's method on 1/trigamma(y), from y = 1/2 + 1/x,
// which converges monotonically; 1/x and 1/sqrt(x) for
// extreme x, where trigamma(y) is 1/y and 1/y^2.
//======================================================
double eb_trigamma_inverse (double x) {
  if (ISNAN(x))   return x;
  if (!(x > 0))   return R_NaN;
  if (x > 1e7)    return 1 / sqrt(x);
  if (x < 1e-6)   return 1 / x;
  double y = 0.5 + 1 / x;
  for (int it = 0; it < 50; it++) {
    double tri = sp_trigamma(y);
    double dif = tri * (1 - tri / x) / sp_tetragamma(y);
    y += dif;
    if (-dif / y < 1e-8) break;
  }
  return y;
}



//======================================================
// R's mean(): a long double sum, then the refinement
// step.
//======================================================
static double eb_mean (const double *v, int n) {
  long double s = 0;
  for (int i = 0; i < n; i++) s += v[i];
  s /= n;
  if (R_FINITE((double) s)) {
    long double t = 0;
    for (int i = 0; i < n; i++) t += v[i] - s;
    s += t / n;
  }
  return (double) s;
}


static int cmp_dbl (const void *a, const void *b) {
  double x = *(const double *) a, y = *(const double *) b;
  return (x > y) - (x < y);
}


// Type 7 quantile of sorted s (n values).
static double eb_quantile7 (const double *s, int n, double p) {
  double h  = (n - 1) * p;
  int    lo = (int) floor(h + 4 * DBL_EPSILON);
  if (lo >= n - 1) return s[n - 1];
  double g  = h - lo;
  if (g < 4 * DBL_EPSILON) return s[lo];
  return (1 - g) * s[lo] + g * s[lo + 1];
}


//======================================================
// The natural cubic spline basis of x (k + 1 columns:
// 1, x, and k - 1 truncated-power columns) for knots
// kn[0] < ... < kn[k] (boundaries kn[0], kn[k]): the
// space splines::ns(x, df = k) spans with an intercept,
// linear beyond the boundaries. x is scaled to the
// boundaries first, for conditioning. B: ldb x (k + 1),
// rows 0 .. m - 1 filled.
//======================================================
static void eb_ns_basis (
    const double *x, int m, const double *kn, int k, double *B, int ldb ) {

  double a = kn[0], w = kn[k] - kn[0];
  if (!(w > 0)) w = 1;

  for (int i = 0; i < m; i++) {
    double u = (x[i] - a) / w;
    B[i] = 1;
    if (k >= 1) B[i + (size_t) ldb] = u;
    if (k < 2) continue;
    double uK = 1;                                      // the last knot, scaled
    double pK = u > uK ? (u - uK) * (u - uK) * (u - uK) : 0;
    double uL = (kn[k - 1] - a) / w;                    // the next to last
    double pL = u > uL ? (u - uL) * (u - uL) * (u - uL) : 0;
    double dL = (pL - pK) / (uK - uL);
    for (int j = 0; j < k - 1; j++) {
      double uj = (kn[j] - a) / w;
      double pj = u > uj ? (u - uj) * (u - uj) * (u - uj) : 0;
      B[i + (size_t) ldb * (j + 2)] = (pj - pK) / (uK - uj) - dL;
    }
  }
}



//======================================================
// fitFDist() (Smyth 2004, section 6.2): x ~ scale *
// F(df1, df2), by the moments of log(x). Without a
// covariate, scale[0] is set; with one, scale[0 .. G-1].
//======================================================
int eb_fit_fdist (
    int G, const double *x, const double *df1, const double *covariate,
    double *scale, double *df2 ) {

  int flags = 0;
  int ns = covariate ? G : 1;

  // The values in use.
  int    *ok  = (int *)    R_alloc((size_t) G + 1, sizeof(int));
  double *xv  = (double *) R_alloc((size_t) G + 1, sizeof(double));
  double *e   = (double *) R_alloc((size_t) G + 1, sizeof(double));
  double *tg  = (double *) R_alloc((size_t) G + 1, sizeof(double));
  int m = 0;
  for (int g = 0; g < G; g++) {
    double d = df1[g];
    if (R_FINITE(x[g]) && x[g] >= 0 && !ISNAN(d) && d > 0 &&
        (!covariate || R_FINITE(covariate[g]))) {
      ok[m] = g;
      xv[m] = x[g];
      m++;
    }
  }

  if (m == 0) {
    for (int s = 0; s < ns; s++) scale[s] = R_NaN;
    *df2 = R_NaN;
    return flags;
  }
  if (m == 1) {
    for (int s = 0; s < ns; s++) scale[s] = xv[0];
    *df2 = 0;
    return flags;
  }

  // Raise small values to 1e-5 times the median.
  double *srt = (double *) R_alloc((size_t) m, sizeof(double));
  memcpy(srt, xv, (size_t) m * sizeof(double));
  qsort(srt, (size_t) m, sizeof(double), cmp_dbl);
  double med = (m % 2) ? srt[m / 2] : (srt[m / 2 - 1] + srt[m / 2]) / 2;
  if (med == 0) { flags |= EB_WARN_HALF; med = 1; }
  else if (srt[0] == 0) flags |= EB_WARN_ZERO;
  double lo = 1e-5 * med;
  for (int i = 0; i < m; i++) if (xv[i] < lo) xv[i] = lo;

  for (int i = 0; i < m; i++) {
    double d = df1[ok[i]];
    e[i]  = log(xv[i]) + eb_logmdigamma(d / 2);
    tg[i] = sp_trigamma(d / 2);
  }

  double  emean = 0, evar;
  double *fit   = NULL;           // with a covariate: the trend at every g

  if (!covariate) {
    emean = eb_mean(e, m);
    long double ss = 0;
    for (int i = 0; i < m; i++) { double r = e[i] - emean; ss += (long double) r * r; }
    evar = (double) (ss / (m - 1));
  }

  else {

    // The spline's degrees of freedom.
    double *cv = (double *) R_alloc((size_t) m, sizeof(double));
    for (int i = 0; i < m; i++) cv[i] = covariate[ok[i]];
    qsort(cv, (size_t) m, sizeof(double), cmp_dbl);
    int u = 1;
    for (int i = 1; i < m; i++) if (cv[i] != cv[i - 1]) u++;
    int k = m < 3 ? 0 : m < 6 ? 1 : m < 30 ? 2 : 3;
    if (k > u - 1) k = u - 1;

    // Knots: the range, and k - 1 interior quantiles.
    double kn[4];
    kn[0] = cv[0];
    kn[k > 0 ? k : 0] = cv[m - 1];
    for (int j = 1; j < k; j++) kn[j] = eb_quantile7(cv, m, (double) j / k);

    int     P  = k + 1;
    double *B  = (double *) R_alloc((size_t) m * P, sizeof(double));
    double *ce = (double *) R_alloc((size_t) m, sizeof(double));
    for (int i = 0; i < m; i++) ce[i] = covariate[ok[i]];
    eb_ns_basis(ce, m, kn, k, B, m);

    flm_t   q;
    double *mem  = (double *) R_alloc(flm_doubles(m, P, 0), sizeof(double));
    int    *imem = (int *)    R_alloc((size_t) P + 1, sizeof(int));
    double *qty  = (double *) R_alloc((size_t) m, sizeof(double));
    double *res  = (double *) R_alloc((size_t) m, sizeof(double));
    double  coef[4], rss;
    flm_init(&q, mem, imem, m, P, 0);
    flm_decompose(&q, B, m, NULL, m, P, 1e-7);
    flm_fit(&q, e, qty, coef, &rss);
    flm_resid(&q, qty, res);

    long double ss = 0;
    for (int i = 0; i < m; i++) ss += (long double) res[i] * res[i];
    evar = (double) (ss / (m - P));

    // The trend at every feature, used or not.
    fit = (double *) R_alloc((size_t) G, sizeof(double));
    double *b1 = (double *) R_alloc((size_t) P, sizeof(double));
    for (int g = 0; g < G; g++) {
      double c = covariate[g];
      if (!R_FINITE(c)) { fit[g] = R_NaN; continue; }
      eb_ns_basis(&c, 1, kn, k, b1, 1);
      long double s = 0;
      for (int j = 0; j < P; j++) if (!ISNAN(coef[j])) s += (long double) coef[j] * b1[j];
      fit[g] = (double) s;
    }
    for (int i = 0; i < m; i++) fit[ok[i]] = e[i] - res[i];
  }

  evar -= eb_mean(tg, m);

  double d0, adj;
  if (evar > 0) {
    d0  = 2 * eb_trigamma_inverse(evar);
    adj = eb_logmdigamma(d0 / 2);
  }
  else {
    d0  = R_PosInf;
    adj = 0;
  }

  *df2 = d0;
  if (!covariate) scale[0] = R_FINITE(d0) ? exp(emean - adj) : eb_mean(xv, m);
  else for (int g = 0; g < G; g++) scale[g] = exp(fit[g] - adj);

  return flags;
}



//======================================================
// squeezeVar(): the posterior variances (var_post, G),
// the prior (var_prior: G values with a covariate, else
// 1) and its df (df_prior, 1).
//======================================================
int eb_squeeze_var (
    int G, const double *var, const double *df, const double *covariate,
    int method, double *var_post, double *var_prior, double *df_prior ) {

  if (method != EB_FIT_LEGACY)
    error("ebayes: fitFDistUnequalDF1() is not implemented yet.");  // # nocov

  int flags = eb_fit_fdist(G, var, df, covariate, var_prior, df_prior);
  double d0 = *df_prior;

  for (int g = 0; g < G; g++) {
    double s0 = var_prior[covariate ? g : 0];
    double d  = df[g];
    if (ISNAN(d0) || ISNAN(d)) var_post[g] = R_NaN;
    else if (!R_FINITE(d0) || d == 0) var_post[g] = s0;
    else var_post[g] = (d0 * s0 + d * var[g]) / (d0 + d);
  }
  return flags;
}



//======================================================
// eBayes()'s moderated t-statistics: t (G x P) =
// coef / (stdev_unscaled sqrt(var_post)), on df_total
// (G) = min(df_prior + df_residual, sum(df_residual)).
//======================================================
void eb_moderated_t (
    int G, int P, const double *coef, const double *stdev_unscaled,
    const double *df_residual, const double *var_post, double df_prior,
    double *t, double *df_total ) {

  long double dsum = 0;
  for (int g = 0; g < G; g++) if (!ISNAN(df_residual[g])) dsum += df_residual[g];

  for (int g = 0; g < G; g++) {
    double dt = df_prior + df_residual[g];
    if (dt > (double) dsum) dt = (double) dsum;
    df_total[g] = dt;
    double s = sqrt(var_post[g]);
    for (int j = 0; j < P; j++) {
      size_t i = g + (size_t) G * j;
      t[i] = coef[i] / stdev_unscaled[i] / s;
    }
  }
}



//======================================================
// The moderated F-statistic of q t-statistics whose
// correlation is L L' (L: q x q lower triangular,
// column-major): |L^-1 t|^2 / q (classifyTestsF()).
// NaN if any t is.
//======================================================
double eb_moderated_f (int q, const double *t, const double *L, double *work) {
  long double ss = 0;
  for (int i = 0; i < q; i++) {
    if (ISNAN(t[i])) return R_NaN;
    long double s = t[i];
    for (int k = 0; k < i; k++) s -= (long double) L[i + (size_t) q * k] * work[k];
    work[i] = (double) (s / L[i + (size_t) q * i]);
    ss += (long double) work[i] * work[i];
  }
  return (double) (ss / q);
}



//======================================================
// R interfaces.
//======================================================

// squeezeVar(var, df, covariate): list(var_post, var_prior,
// df_prior, flags). df: length 1 or G; covariate NULL or G.
SEXP C_ebayes_squeeze(SEXP sexp_var, SEXP sexp_df, SEXP sexp_cov) {

  int G = LENGTH(sexp_var);
  const double *df = REAL(sexp_df);
  if (LENGTH(sexp_df) != G) {
    double *d = (double *) R_alloc((size_t) G + 1, sizeof(double));
    for (int g = 0; g < G; g++) d[g] = df[0];
    df = d;
  }
  const double *cov = isNull(sexp_cov) ? NULL : REAL(sexp_cov);

  const char *nms[] = { "var_post", "var_prior", "df_prior", "flags", "" };
  SEXP result = PROTECT(mkNamed(VECSXP, nms));
  SEXP s_post  = allocVector(REALSXP, G);             SET_VECTOR_ELT(result, 0, s_post);
  SEXP s_prior = allocVector(REALSXP, cov ? G : 1);   SET_VECTOR_ELT(result, 1, s_prior);
  double d0;
  int flags = eb_squeeze_var(
    G, REAL(sexp_var), df, cov, EB_FIT_LEGACY, REAL(s_post), REAL(s_prior), &d0 );
  SET_VECTOR_ELT(result, 2, ScalarReal(d0));
  SET_VECTOR_ELT(result, 3, ScalarInteger(flags));

  UNPROTECT(1);
  return result;
}


// fitFDist(x, df1, covariate): list(scale, df2, flags).
SEXP C_ebayes_fit_fdist(SEXP sexp_x, SEXP sexp_df1, SEXP sexp_cov) {

  int G = LENGTH(sexp_x);
  const double *cov = isNull(sexp_cov) ? NULL : REAL(sexp_cov);
  const char *nms[] = { "scale", "df2", "flags", "" };
  SEXP result = PROTECT(mkNamed(VECSXP, nms));
  SEXP s_scale = allocVector(REALSXP, cov ? G : 1); SET_VECTOR_ELT(result, 0, s_scale);
  double d2;
  int flags = eb_fit_fdist(G, REAL(sexp_x), REAL(sexp_df1), cov, REAL(s_scale), &d2);
  SET_VECTOR_ELT(result, 1, ScalarReal(d2));
  SET_VECTOR_ELT(result, 2, ScalarInteger(flags));
  UNPROTECT(1);
  return result;
}


// eb_trigamma_inverse() (what = 0) or eb_logmdigamma() (what = 1) of
// each x, for the tests.
SEXP C_ebayes_special(SEXP sexp_x, SEXP sexp_what) {
  int n = LENGTH(sexp_x), what = asInteger(sexp_what);
  SEXP out = PROTECT(allocVector(REALSXP, n));
  for (int i = 0; i < n; i++) {
    double x = REAL(sexp_x)[i];
    REAL(out)[i] = what == 0 ? eb_trigamma_inverse(x) : eb_logmdigamma(x);
  }
  UNPROTECT(1);
  return out;
}


// eBayes(): moderated t (G x P) and df_total (G) from coef and
// stdev_unscaled (G x P), df_residual and var_post (G) and df_prior; and
// the moderated F of the columns f_cols (0-based; empty: none), whose
// correlation is chol (lower triangular, q x q). Returns list(t,
// df_total, f).
SEXP C_ebayes_moderate(
    SEXP sexp_coef, SEXP sexp_sdu, SEXP sexp_df, SEXP sexp_var_post,
    SEXP sexp_df_prior, SEXP sexp_f_cols, SEXP sexp_chol ) {

  int G = nrows(sexp_coef), P = ncols(sexp_coef), q = LENGTH(sexp_f_cols);
  const char *nms[] = { "t", "df_total", "f", "" };
  SEXP result = PROTECT(mkNamed(VECSXP, nms));
  SEXP s_t  = allocMatrix(REALSXP, G, P); SET_VECTOR_ELT(result, 0, s_t);
  SEXP s_dt = allocVector(REALSXP, G);    SET_VECTOR_ELT(result, 1, s_dt);
  SEXP s_f  = allocVector(REALSXP, q ? G : 0); SET_VECTOR_ELT(result, 2, s_f);

  eb_moderated_t(
    G, P, REAL(sexp_coef), REAL(sexp_sdu), REAL(sexp_df), REAL(sexp_var_post),
    asReal(sexp_df_prior), REAL(s_t), REAL(s_dt) );

  if (q) {
    const int *cols = INTEGER(sexp_f_cols);
    double *tv   = (double *) R_alloc((size_t) q, sizeof(double));
    double *work = (double *) R_alloc((size_t) q, sizeof(double));
    for (int g = 0; g < G; g++) {
      for (int k = 0; k < q; k++) tv[k] = REAL(s_t)[g + (size_t) G * cols[k]];
      REAL(s_f)[g] = eb_moderated_f(q, tv, REAL(sexp_chol), work);
    }
  }

  UNPROTECT(1);
  return result;
}
