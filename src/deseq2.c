// Copyright (c) 2026 ecodive authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// DESeq2 (Love, Huber & Anders 2014): negative binomial GLMs per feature,
// with dispersions shrunk towards a trend shared by all features.
//
// Clean room: written from the paper, the documentation of DESeq2 1.42.1
// (its Rd pages and vignette) and of PyDESeq2 0.6.0, and the outputs of
// both, whose code (LGPL and MIT) was not read. How each rule below was
// settled from outputs is recorded in plans/deseq2.md.
//
// The table is read by feature (da_table_init(), norm 'none'), so that it
// stays sparse. Per feature, given the size factors s:
//
//   Pass A (C_deseq2_gene): the base mean and variance of the normalized
//     counts y / s; a rough dispersion (the smaller of a moments estimate
//     and one from a least squares fit of y / s to the design), the
//     expected counts mu (the design's cell means of y / s, times s, when
//     the design has one cell per column; else the NB fit with the rough
//     dispersion), and the gene-wise dispersion: the maximum of the
//     Cox-Reid adjusted profile likelihood (McCarthy et al. 2012) in
//     log(a), solved to full precision by Newton steps with exact
//     derivatives and step halving, within [min_disp, max_disp].
//
//   (R: the trend of the dispersions on the mean, and the prior.)
//
//   Pass B (C_deseq2_fit): the MAP dispersion (the same likelihood plus a
//     normal prior on log(a) around the trend), the final dispersion (the
//     gene-wise one for dispersion outliers), the coefficients by IRLS
//     with a small ridge (1e-6 on the log2 scale) and DESeq2's stopping
//     rule (and Newton steps on the penalized likelihood when IRLS fails),
//     Wald standard errors from the sandwich (M + L)^-1 M (M + L)^-1, the
//     reduced model's deviance (likelihood ratio tests), and Cook's
//     distances against a robust dispersion.
//
// Each feature is computed on its own, by one thread, in a fixed order, so
// results are identical for any number of threads.

#include "ecodive.h"
#include "special.h"


//======================================================
// Small dense algebra (P x P, column-major).
//======================================================

// In-place Cholesky factor (lower) of a symmetric positive definite A.
// Returns 0 when A isn't positive definite.
static int ds_chol (double *A, int P) {
  for (int j = 0; j < P; j++) {
    double d = A[j + P * j];
    for (int k = 0; k < j; k++) d -= A[j + P * k] * A[j + P * k];
    if (!(d > 0)) return 0;
    d = sqrt(d);
    A[j + P * j] = d;
    for (int i = j + 1; i < P; i++) {
      double s = A[i + P * j];
      for (int k = 0; k < j; k++) s -= A[i + P * k] * A[j + P * k];
      A[i + P * j] = s / d;
    }
  }
  return 1;
}

// Solves L L' x = b in place.
static void ds_chol_solve (const double *L, int P, double *b) {
  for (int i = 0; i < P; i++) {
    double s = b[i];
    for (int k = 0; k < i; k++) s -= L[i + P * k] * b[k];
    b[i] = s / L[i + P * i];
  }
  for (int i = P - 1; i >= 0; i--) {
    double s = b[i];
    for (int k = i + 1; k < P; k++) s -= L[k + P * i] * b[k];
    b[i] = s / L[i + P * i];
  }
}

// The inverse of L L' (P x P) into Ainv.
static void ds_chol_inv (const double *L, int P, double *Ainv) {
  for (int j = 0; j < P; j++) {
    double *col = Ainv + P * j;
    for (int i = 0; i < P; i++) col[i] = i == j;
    ds_chol_solve(L, P, col);
  }
}


static int cmp_dbl (const void *a, const void *b) {
  double x = *(const double *) a, y = *(const double *) b;
  return (x > y) - (x < y);
}

// R's mean(x, trim): sorts x (k values, in place) and averages all but
// floor(k trim) values at each end.
static double ds_trim_mean (double *x, int k, double trim) {
  qsort(x, (size_t) k, sizeof(double), cmp_dbl);
  int lo = (int) floor(k * trim);
  long double s = 0;
  for (int i = lo; i < k - lo; i++) s += x[i];
  return (double) (s / (k - 2 * lo));
}



//======================================================
// The shared state of both passes.
//======================================================
typedef struct {
  const da_table_t *tab;
  int     n, P, P0, K;
  const double *sf;         // n: size factors
  const double *X;          // n x P
  const double *X0;         // n x P0 (reduced design), or NULL
  const double *C;          // P x K contrasts, or NULL
  const flm_t  *qx, *qx0;   // QR of X and X0 (shared; work per thread)
  int     linear_mu;        // 1: initial mu from the cell means
  const int *cell;          // n: each sample's cell (distinct design row)
  const int *cell_n;        // each cell's size
  int     n_cells;
  double  min_disp, max_disp, minmu, lam, beta_tol;
  int     maxit;
  double  xim;              // mean(1 / s)

  // Pass B.
  const double *disp_in;    // D: gene-wise dispersions (or given)
  const double *log_trend;  // D: log trend at each feature (or NULL)
  double  prior_var;
  double  outlier_log;      // log a > log trend + this: an outlier
  int     fixed;            // 1: disp_in is the final dispersion
  double  cooks_cut;
  int     min_rep;          // replace in cells with >= min_rep samples
  int     want_cooks;       // 1: return every Cook's distance
  int     replacing;        // 1: outliers are replaced, so the maximum
                            //    Cook's distance is over cells of 3 to
                            //    min_rep - 1 samples (else 3 or more)

  size_t  ws_size;          // doubles of scratch per thread
  double *ws;
} ds_t;

static const ds_t *DS;



//======================================================
// DESeq2's deviance: -2 times the NB log likelihood of y
// given mu and a. y holds the counts (n) and then their
// lgamma(y + 1) (n): see ds_counts().
//======================================================
static double ds_dev (const double *y, const double *mu, int n, double a) {
  long double s = 0;
  for (int i = 0; i < n; i++) s += nb_logdens(y[i], mu[i], a, y[n + i]);
  return (double) (-2 * s);
}

// The penalized log likelihood (mu unfloored), for the Newton fallback;
// -Inf where it overflows.
static double ds_pen_ll (
    const ds_t *c, const double *X, int P, const double *y, double a,
    const double *b, double *mu ) {
  int n = c->n;
  double s = 0;
  for (int i = 0; i < n; i++) {
    double eta = log(c->sf[i]);
    for (int j = 0; j < P; j++) eta += X[i + (size_t) n * j] * b[j];
    if (eta > 700) return R_NegInf;
    mu[i] = exp(eta);
    s += nb_logdens(y[i], mu[i], a, 0);
  }
  double pen = 0;
  for (int j = 0; j < P; j++) pen += b[j] * b[j];
  return s - 0.5 * c->lam * pen;
}



//======================================================
// IRLS for the NB GLM with log link, offset log(s), and
// ridge lam on every coefficient (DESeq2's rules): from
// the least squares fit of log(y / s + 0.1), mu floored
// at minmu, until |dev - dev_old| / (|dev| + 0.1) <
// beta_tol; giving up when a coefficient's size exceeds
// 30 or after maxit iterations, when Newton steps on the
// penalized likelihood (mu unfloored) find the optimum
// instead. Returns 1 (IRLS converged), 2 (Newton) or 0.
// beta (P), mu (n, floored), *dev (DESeq2's deviance at
// mu), *iter. ws: 4 n + 4 P^2 + 6 P + flm work.
//======================================================
static int ds_irls (
    const ds_t *c, const double *X, int P, const flm_t *qx, const double *y,
    double a, double *beta, double *mu, double *dev, int *iter, double *ws ) {

  int n = c->n;
  double *t    = ws;            // n
  double *w    = t + n;         // n
  double *z    = w + n;         // n
  double *qty  = z + n;         // n
  double *A    = qty + n;       // P^2
  double *Hm   = A + P * P;     // P^2
  double *b    = Hm + P * P;    // P
  double *b0   = b + P;         // P
  double *g    = b0 + P;        // P
  double *bn   = g + P;         // P
  double *fw   = bn + P;        // flm work: n + 3 P

  flm_t q = *qx;
  q.work = fw;

  for (int i = 0; i < n; i++) t[i] = log(y[i] / c->sf[i] + 0.1);
  double rss;
  flm_fit(&q, t, qty, b0, &rss);
  memcpy(beta, b0, (size_t) P * sizeof(double));

  for (int i = 0; i < n; i++) {
    double eta = 0;
    for (int j = 0; j < P; j++) eta += X[i + (size_t) n * j] * beta[j];
    mu[i] = c->sf[i] * exp(eta);
    if (mu[i] < c->minmu) mu[i] = c->minmu;
  }
  double d = ds_dev(y, mu, n, a);
  int conv = 0, it;

  for (it = 1; it <= c->maxit; it++) {

    for (int i = 0; i < n; i++) {
      w[i] = mu[i] / (1 + a * mu[i]);
      z[i] = log(mu[i] / c->sf[i]) + (y[i] - mu[i]) / mu[i];
    }
    for (int j = 0; j < P; j++) {
      const double *xj = X + (size_t) n * j;
      double s = 0;
      for (int i = 0; i < n; i++) s += xj[i] * w[i] * z[i];
      b[j] = s;
      for (int k = 0; k <= j; k++) {
        const double *xk = X + (size_t) n * k;
        double v = 0;
        for (int i = 0; i < n; i++) v += xj[i] * w[i] * xk[i];
        A[j + P * k] = A[k + P * j] = v;
      }
      A[j + P * j] += c->lam;
    }
    if (!ds_chol(A, P)) break;  // # nocov
    ds_chol_solve(A, P, b);

    int big = 0;
    for (int j = 0; j < P; j++) if (!(fabs(b[j]) <= 30)) big = 1;
    if (big) break;
    memcpy(beta, b, (size_t) P * sizeof(double));

    for (int i = 0; i < n; i++) {
      double eta = 0;
      for (int j = 0; j < P; j++) eta += X[i + (size_t) n * j] * beta[j];
      mu[i] = c->sf[i] * exp(eta);
      if (mu[i] < c->minmu) mu[i] = c->minmu;
    }
    double dn = ds_dev(y, mu, n, a);
    if (fabs(dn - d) / (fabs(dn) + 0.1) < c->beta_tol) { conv = 1; d = dn; break; }
    d = dn;
  }
  *iter = it > c->maxit ? c->maxit : it;

  if (!conv) {

    // Newton steps on the penalized likelihood, from the least
    // squares start, halving each step until it doesn't lose.
    memcpy(beta, b0, (size_t) P * sizeof(double));
    double f = ds_pen_ll(c, X, P, y, a, beta, mu);
    conv = 2;
    for (int k = 0; k < 500; k++) {
      for (int j = 0; j < P; j++) {
        const double *xj = X + (size_t) n * j;
        double s = 0;
        for (int i = 0; i < n; i++) {
          w[i] = mu[i] * (1 + a * y[i]) / ((1 + a * mu[i]) * (1 + a * mu[i]));
          s += xj[i] * (y[i] - mu[i]) / (1 + a * mu[i]);
        }
        g[j] = s - c->lam * beta[j];
      }
      for (int j = 0; j < P; j++) {
        const double *xj = X + (size_t) n * j;
        for (int l = 0; l <= j; l++) {
          const double *xl = X + (size_t) n * l;
          double v = 0;
          for (int i = 0; i < n; i++) v += xj[i] * w[i] * xl[i];
          Hm[j + P * l] = Hm[l + P * j] = v;
        }
        Hm[j + P * j] += c->lam;
      }
      if (!ds_chol(Hm, P)) { conv = 0; break; }  // # nocov
      memcpy(b, g, (size_t) P * sizeof(double));
      ds_chol_solve(Hm, P, b);

      double step = 1, fn = R_NegInf, mx = 0, bmx = 0;
      for (int h = 0; h < 60; h++) {
        for (int j = 0; j < P; j++) bn[j] = beta[j] + step * b[j];
        fn = ds_pen_ll(c, X, P, y, a, bn, t);
        if (fn >= f) break;
        step /= 2;
      }
      if (!(fn >= f)) break;   // No step gains: the optimum, to rounding.
      for (int j = 0; j < P; j++) {
        if (fabs(bn[j] - beta[j]) > mx) mx = fabs(bn[j] - beta[j]);
        if (fabs(bn[j]) > bmx) bmx = fabs(bn[j]);
      }
      memcpy(beta, bn, (size_t) P * sizeof(double));
      memcpy(mu, t, (size_t) n * sizeof(double));
      f = fn;
      if (mx <= 1e-12 * (1 + bmx)) break;
    }
    for (int i = 0; i < n; i++) {
      double eta = 0;
      for (int j = 0; j < P; j++) eta += X[i + (size_t) n * j] * beta[j];
      mu[i] = c->sf[i] * exp(eta);
      if (mu[i] < c->minmu) mu[i] = c->minmu;
    }
    d = ds_dev(y, mu, n, a);
  }

  *dev = d;
  return conv;
}



//======================================================
// The Cox-Reid adjusted profile log likelihood of log(a)
// at la (mu fixed), and its first two derivatives in la;
// with a normal prior (mean pm, variance pv) when pv > 0.
// ws: 6 P^2.
//======================================================
static double ds_cr (
    const ds_t *c, const double *y, const double *mu, double la, double pm,
    double pv, double *f1, double *f2, double *ws ) {

  int n = c->n, P = c->P;
  const double *X = c->X;
  double a = exp(la);
  double *M  = ws;
  double *M1 = M + P * P;
  double *M2 = M1 + P * P;
  double *B  = M2 + P * P;
  double *Cm = B + P * P;

  memset(M, 0, (size_t) 3 * P * P * sizeof(double));
  double ll = 0, l1 = 0, l2 = 0;
  for (int i = 0; i < n; i++) {
    double v, d1, d2;
    nb_logdens_da(y[i], mu[i], a, &v, &d1, &d2);
    ll += v; l1 += d1; l2 += d2;
    double wi = mu[i] / (1 + a * mu[i]);
    double w2 = wi * wi, w3 = w2 * wi;
    for (int j = 0; j < P; j++) {
      double xj = X[i + (size_t) n * j];
      for (int k = 0; k <= j; k++) {
        double xx = xj * X[i + (size_t) n * k];
        M[j + P * k]  += wi * xx;
        M1[j + P * k] -= w2 * xx;
        M2[j + P * k] += 2 * w3 * xx;
      }
    }
  }
  for (int j = 0; j < P; j++)
    for (int k = 0; k < j; k++) {
      M[k + P * j]  = M[j + P * k];
      M1[k + P * j] = M1[j + P * k];
      M2[k + P * j] = M2[j + P * k];
    }

  if (!ds_chol(M, P)) { *f1 = R_NaN; *f2 = R_NaN; return R_NegInf; }  // # nocov
  double logdet = 0;
  for (int j = 0; j < P; j++) logdet += 2 * log(M[j + P * j]);

  // B = M^-1 M1, Cm = M^-1 M2.
  memcpy(B,  M1, (size_t) P * P * sizeof(double));
  memcpy(Cm, M2, (size_t) P * P * sizeof(double));
  for (int j = 0; j < P; j++) { ds_chol_solve(M, P, B + P * j); ds_chol_solve(M, P, Cm + P * j); }
  double trB = 0, trBB = 0, trC = 0;
  for (int j = 0; j < P; j++) {
    trB += B[j + P * j];
    trC += Cm[j + P * j];
    for (int k = 0; k < P; k++) trBB += B[j + P * k] * B[k + P * j];
  }

  double fa1 = l1 - 0.5 * trB;
  double fa2 = l2 - 0.5 * (trC - trBB);
  double f   = ll - 0.5 * logdet;
  *f1 = a * fa1;
  *f2 = a * fa1 + a * a * fa2;

  if (pv > 0) {
    double d = la - pm;
    f   -= d * d / (2 * pv);
    *f1 -= d / pv;
    *f2 -= 1 / pv;
  }
  return f;
}


// The maximum of ds_cr() over la in [log min_disp, log max_disp], by
// ascent from la0: Newton steps (gradient steps where the function is
// convex), each halved until it gains, until the step is below 1e-11.
// Returns exp(la).
static double ds_disp_fit (
    const ds_t *c, const double *y, const double *mu, double la0, double pm,
    double pv, double *ws, int *n_iter ) {

  double lo = log(c->min_disp), hi = log(c->max_disp);
  double la = la0 < lo ? lo : la0 > hi ? hi : la0;
  double f1, f2;
  double f = ds_cr(c, y, mu, la, pm, pv, &f1, &f2, ws);
  int it;

  for (it = 1; it <= 200; it++) {
    if (!R_FINITE(f1)) break;  // # nocov
    double s = (f2 < 0) ? -f1 / f2 : (f1 > 0 ? 1 : -1);
    if (s > 3) s = 3; else if (s < -3) s = -3;
    if ((la <= lo && s < 0) || (la >= hi && s > 0)) break;

    double ln = la, fn = R_NegInf, g1 = 0, g2 = 0;
    int ok = 0;
    double s0 = s;
    for (int h = 0; h < 60; h++) {
      ln = la + s;
      if (ln < lo) ln = lo; else if (ln > hi) ln = hi;
      fn = ds_cr(c, y, mu, ln, pm, pv, &g1, &g2, ws);
      if (fn >= f) { ok = 1; break; }
      s /= 2;
    }
    // Near the maximum, a Newton step's gain is below the rounding of the
    // likelihood: take small Newton steps where the function is concave.
    if (!ok && f2 < 0 && fabs(s0) < 1e-4) {  // # nocov start
      ln = la + s0;
      if (ln < lo) ln = lo; else if (ln > hi) ln = hi;
      fn = ds_cr(c, y, mu, ln, pm, pv, &g1, &g2, ws);
      ok = R_FINITE(fn) && fn >= f - 1e-10 * (fabs(f) + 1);
    }  // # nocov end
    if (!ok) break;
    double step = fabs(ln - la);
    la = ln; f = fn; f1 = g1; f2 = g2;
    if (step < 1e-11) break;
  }
  if (n_iter) *n_iter = it;
  return exp(la);
}



//======================================================
// Per feature: the counts, base mean and variance, the
// rough dispersion and the initial mu.
//======================================================
// Feature f's counts (n), then their lgamma(y + 1) (n).
static void ds_counts (const ds_t *c, int f, double *y) {
  int n = c->n;
  da_table_column(c->tab, f, y);
  for (int i = 0; i < n; i++) y[n + i] = y[i] > 1 ? sp_lgamma(y[i] + 1) : 0;
}

// Returns 1 if the feature is all zero. Sets *bmean, *bvar and, unless
// all zero, mu (n) and *a0 (the rough dispersion).
static int ds_start (
    const ds_t *c, const double *y, double *bmean, double *bvar, double *a0,
    double *mu, double *ws ) {

  int n = c->n, P = c->P;
  double *yn  = ws;            // n
  double *qty = yn + n;        // n
  double *res = qty + n;       // n
  double *cf  = res + n;       // P
  double *rest = cf + P;

  int any = 0;
  long double m = 0;
  for (int i = 0; i < n; i++) { yn[i] = y[i] / c->sf[i]; m += yn[i]; if (y[i] != 0) any = 1; }
  double mean = (double) (m / n);
  long double v = 0;
  for (int i = 0; i < n; i++) v += (yn[i] - mean) * (yn[i] - mean);
  *bmean = mean;
  *bvar  = (double) (v / (n - 1));
  if (!any) return 1;

  // Rough dispersions: moments, and the least squares fit.
  double mom = (*bvar - c->xim * mean) / (mean * mean);
  flm_t q = *c->qx;
  q.work = rest;
  double rss;
  flm_fit(&q, yn, qty, cf, &rss);
  flm_resid(&q, qty, res);
  long double r = 0;
  for (int i = 0; i < n; i++) {
    double fit = yn[i] - res[i];
    if (fit < 1) fit = 1;
    r += ((yn[i] - fit) * (yn[i] - fit) - fit) / (fit * fit);
  }
  double rde = (double) (r / (n - P));
  if (rde < 0) rde = 0;
  double a = mom < rde ? mom : rde;
  if (!(a >= c->min_disp)) a = c->min_disp;
  if (a > c->max_disp) a = c->max_disp;
  *a0 = a;

  // The initial mu.
  if (c->linear_mu) {
    double *cm = rest;                 // n_cells sums, then counts
    double *cn = cm + c->n_cells;
    for (int k = 0; k < c->n_cells; k++) { cm[k] = 0; cn[k] = 0; }
    for (int i = 0; i < n; i++) { cm[c->cell[i]] += yn[i]; cn[c->cell[i]] += 1; }
    for (int i = 0; i < n; i++) {
      mu[i] = c->sf[i] * cm[c->cell[i]] / cn[c->cell[i]];
      if (mu[i] < c->minmu) mu[i] = c->minmu;
    }
  }
  else {
    double dev; int iter;
    double *beta = rest;
    ds_irls(c, c->X, P, c->qx, y, a, beta, mu, &dev, &iter, beta + P);
  }
  return 0;
}



//======================================================
// Pass A: gene-wise dispersions.
//======================================================
static double *pa_mean, *pa_var, *pa_disp, *pa_init;
static int    *pa_zero, *pa_iter;

static void *ds_gene_worker (void *arg) {

  int thread_i  = ((worker_t *) arg)->i;
  int n_threads = ((worker_t *) arg)->n;
  const ds_t *c = DS;
  int n = c->n, D = c->tab->D;

  double *ws = c->ws + (size_t) thread_i * c->ws_size;
  double *y  = ws;               // 2 n: counts, lgamma(y + 1)
  double *mu = y + 2 * (size_t) n;
  double *rest = mu + n;

  for (int f = thread_i; f < D; f += n_threads) {
    ds_counts(c, f, y);
    double a0;
    pa_zero[f] = ds_start(c, y, pa_mean + f, pa_var + f, &a0, mu, rest);
    if (pa_zero[f]) { pa_disp[f] = R_NaN; pa_init[f] = R_NaN; pa_iter[f] = 0; continue; }
    pa_init[f] = a0;
    pa_disp[f] = ds_disp_fit(c, y, mu, log(a0), 0, 0, rest, pa_iter + f);
  }
  return NULL;
}



//======================================================
// The robust dispersion for Cook's distances: per cell
// with k >= 3 samples, c(k) times the trimmed mean of the
// squared deviations of y / s from the cell's trimmed
// mean (trim 1/3, c = 2.04 for k = 3; 1/4, 1.86 for k in
// 4..23; 1/8, 1.51 from 24), the largest over the cells;
// with no such cell, 1.51 times the same with trim 1/8
// over all samples. Then (V - m) / m^2 (m: the mean of
// y / s), at least 0.04.
//======================================================
static double ds_robust_disp (const ds_t *c, const double *y, double mean, double *ws) {

  int n = c->n;
  double *v = ws, *sq = ws + n;
  double V = R_NegInf;
  int any = 0;

  for (int k = 0; k < c->n_cells; k++) {
    int m = c->cell_n[k];
    if (m < 3) continue;
    any = 1;
    double trim  = m == 3 ? 1.0 / 3 : m < 24 ? 0.25 : 0.125;
    double scale = m == 3 ? 2.04    : m < 24 ? 1.86 : 1.51;
    int j = 0;
    for (int i = 0; i < n; i++) if (c->cell[i] == k) v[j++] = y[i] / c->sf[i];
    double tm = ds_trim_mean(v, m, trim);
    for (int i = 0; i < m; i++) sq[i] = (v[i] - tm) * (v[i] - tm);
    double s = scale * ds_trim_mean(sq, m, trim);
    if (s > V) V = s;
  }
  if (!any) {
    for (int i = 0; i < n; i++) v[i] = y[i] / c->sf[i];
    double tm = ds_trim_mean(v, n, 0.125);
    for (int i = 0; i < n; i++) sq[i] = (v[i] - tm) * (v[i] - tm);
    V = 1.51 * ds_trim_mean(sq, n, 0.125);
  }
  double a = (V - mean) / (mean * mean);
  return a > 0.04 ? a : 0.04;
}



//======================================================
// Pass B: MAP dispersions, the fit, Wald statistics,
// the reduced fit and Cook's distances.
//======================================================
static double *pb_map, *pb_disp, *pb_beta, *pb_se, *pb_con, *pb_cse;
static double *pb_dev, *pb_dev0, *pb_maxc, *pb_cooks;
static int    *pb_out, *pb_conv, *pb_conv0, *pb_iter, *pb_nrep, *pb_iter_map, *pb_above;

static void *ds_fit_worker (void *arg) {

  int thread_i  = ((worker_t *) arg)->i;
  int n_threads = ((worker_t *) arg)->n;
  const ds_t *c = DS;
  int n = c->n, D = c->tab->D, P = c->P, K = c->K;

  double *ws   = c->ws + (size_t) thread_i * c->ws_size;
  double *y    = ws;             // 2 n: counts, lgamma(y + 1)
  double *mu   = y + 2 * (size_t) n;
  double *mu2  = mu + n;
  double *h    = mu2 + n;
  double *muu  = h + n;          // n: mu unfloored
  double *beta = muu + n;        // P
  double *b0   = beta + P;       // P0
  double *A    = b0 + P;         // P^2
  double *Hi   = A + P * P;      // P^2
  double *V    = Hi + P * P;     // P^2
  double *T    = V + P * P;      // P^2
  double *rest = T + P * P;

  for (int f = thread_i; f < D; f += n_threads) {

    ds_counts(c, f, y);
    double bmean, bvar, a0;
    int zero = ds_start(c, y, &bmean, &bvar, &a0, mu, rest);

    double *bf = pb_beta + f, *sf = pb_se + f;
    if (zero) {
      pb_map[f] = pb_disp[f] = R_NaN;
      pb_out[f] = 0; pb_conv[f] = 0; pb_iter[f] = 0; pb_iter_map[f] = 0;
      pb_dev[f] = R_NaN; pb_maxc[f] = R_NaN; pb_nrep[f] = 0; pb_above[f] = 0;
      for (int j = 0; j < P; j++) { bf[(size_t) D * j] = R_NaN; sf[(size_t) D * j] = R_NaN; }
      for (int k = 0; k < K; k++) { pb_con[f + (size_t) D * k] = R_NaN; pb_cse[f + (size_t) D * k] = R_NaN; }
      if (pb_dev0) { pb_dev0[f] = R_NaN; pb_conv0[f] = 0; }
      if (pb_cooks) for (int i = 0; i < n; i++) pb_cooks[i + (size_t) n * f] = R_NaN;
      continue;
    }

    // The dispersion.
    double ag = c->disp_in[f], a;
    if (c->fixed) {
      a = ag;
      pb_map[f] = R_NaN; pb_out[f] = 0; pb_iter_map[f] = 0;
    }
    else {
      double lt = c->log_trend[f];
      double am = ds_disp_fit(c, y, mu, lt, lt, c->prior_var, rest, pb_iter_map + f);
      pb_map[f] = am;
      pb_out[f] = log(ag) > lt + c->outlier_log;
      a = pb_out[f] ? ag : am;
    }
    pb_disp[f] = a;

    // The coefficients.
    double dev;
    int iter;
    int conv = ds_irls(c, c->X, P, c->qx, y, a, beta, mu2, &dev, &iter, rest);
    pb_conv[f] = conv > 0;
    pb_iter[f] = iter;
    // The deviance and Cook's residuals use mu unfloored; the
    // weights (standard errors, leverages) the fit's floored mu.
    for (int i = 0; i < n; i++) {
      double eta = 0;
      for (int j = 0; j < P; j++) eta += c->X[i + (size_t) n * j] * beta[j];
      muu[i] = c->sf[i] * exp(eta);
    }
    pb_dev[f]  = ds_dev(y, muu, n, a);

    // M = X'WX, Hi = (M + lam I)^-1, V = Hi M Hi.
    for (int i = 0; i < n; i++) h[i] = mu2[i] / (1 + a * mu2[i]);
    for (int j = 0; j < P; j++)
      for (int k = 0; k <= j; k++) {
        double s = 0;
        for (int i = 0; i < n; i++) s += c->X[i + (size_t) n * j] * h[i] * c->X[i + (size_t) n * k];
        A[j + P * k] = A[k + P * j] = s;
      }
    memcpy(T, A, (size_t) P * P * sizeof(double));
    for (int j = 0; j < P; j++) T[j + P * j] += c->lam;
    ds_chol(T, P);
    ds_chol_inv(T, P, Hi);
    for (int j = 0; j < P; j++)          // T = M Hi
      for (int k = 0; k < P; k++) {
        double s = 0;
        for (int l = 0; l < P; l++) s += A[j + P * l] * Hi[l + P * k];
        T[j + P * k] = s;
      }
    for (int j = 0; j < P; j++)          // V = Hi T
      for (int k = 0; k < P; k++) {
        double s = 0;
        for (int l = 0; l < P; l++) s += Hi[j + P * l] * T[l + P * k];
        V[j + P * k] = s;
      }
    for (int j = 0; j < P; j++) {
      bf[(size_t) D * j] = beta[j];
      sf[(size_t) D * j] = sqrt(V[j + P * j]);
    }
    for (int k = 0; k < K; k++) {
      const double *cv = c->C + (size_t) P * k;
      double e = 0, s = 0;
      for (int j = 0; j < P; j++) {
        e += cv[j] * beta[j];
        for (int l = 0; l < P; l++) s += cv[j] * V[j + P * l] * cv[l];
      }
      pb_con[f + (size_t) D * k] = e;
      pb_cse[f + (size_t) D * k] = sqrt(s);
    }

    // The reduced model (likelihood ratio test).
    if (c->X0) {
      double dev0; int it0;
      double *mu0 = rest + 4 * (size_t) n + 4 * (size_t) P * P + 6 * (size_t) P + (size_t) n + 3 * (size_t) P;
      int conv0 = ds_irls(c, c->X0, c->P0, c->qx0, y, a, b0, mu0, &dev0, &it0, rest);
      pb_conv0[f] = conv0 > 0;
      for (int i = 0; i < n; i++) {
        double eta = 0;
        for (int j = 0; j < c->P0; j++) eta += c->X0[i + (size_t) n * j] * b0[j];
        mu0[i] = c->sf[i] * exp(eta);
      }
      pb_dev0[f]  = ds_dev(y, mu0, n, a);
    }

    // Cook's distances: h_i = w_i x_i' Hi x_i.
    double tau = ds_robust_disp(c, y, bmean, rest);
    double mx = R_NegInf;
    int nrep = 0, anyc = 0, imx = -1;
    for (int i = 0; i < n; i++) {
      double q = 0;
      for (int j = 0; j < P; j++)
        for (int k = 0; k < P; k++)
          q += c->X[i + (size_t) n * j] * Hi[j + P * k] * c->X[i + (size_t) n * k];
      double hi = h[i] * q;
      double r  = y[i] - muu[i];
      double cd = r * r / (muu[i] + tau * muu[i] * muu[i]) * hi / ((1 - hi) * (1 - hi)) / P;
      if (pb_cooks) pb_cooks[i + (size_t) n * f] = cd;
      int m = c->cell_n[c->cell[i]];
      if (m >= 3 && !(c->replacing && m >= c->min_rep)) {
        anyc = 1;
        if (cd > mx) { mx = cd; imx = i; }
      }
      if (m >= c->min_rep && cd > c->cooks_cut) nrep++;
    }
    pb_maxc[f] = anyc ? mx : R_NaN;
    pb_nrep[f] = nrep;

    // How many samples count more than the sample with the
    // largest Cook's distance.
    int above = 0;
    if (imx >= 0) for (int i = 0; i < n; i++) if (y[i] > y[imx]) above++;
    pb_above[f] = above;
  }
  return NULL;
}



//======================================================
// R interface.
//======================================================

// The design's cells: each sample's distinct row (0-based, in order of
// first appearance), and their sizes. Returns the number of cells.
static int ds_cells (const double *X, int n, int P, int *cell, int *cell_n) {
  int nc = 0;
  int *rep = (int *) R_alloc((size_t) n, sizeof(int));  // each cell's first sample
  for (int i = 0; i < n; i++) {
    int k;
    for (k = 0; k < nc; k++) {
      int r = rep[k], same = 1;
      for (int j = 0; j < P && same; j++) if (X[i + (size_t) n * j] != X[r + (size_t) n * j]) same = 0;
      if (same) break;
    }
    if (k == nc) { cell_n[nc] = 0; rep[nc] = i; nc++; }
    cell[i] = k;
    cell_n[k]++;
  }
  return nc;
}


static void ds_setup (
    ds_t *c, da_table_t *tab, SEXP sexp_counts, SEXP sexp_margin, SEXP sexp_sf,
    SEXP sexp_X, SEXP sexp_ctl, int n_thr ) {

  da_table_init(sexp_counts, sexp_margin, 0, 0, n_thr, tab);
  int n = tab->n;
  int P = ncols(sexp_X);
  if (nrows(sexp_X) != n || length(sexp_sf) != n)  // # nocov start
    error("The design and size factors must have one row per sample.");  // # nocov end

  double *ctl = REAL(sexp_ctl);
  memset(c, 0, sizeof(ds_t));
  c->tab      = tab;
  c->n        = n;
  c->P        = P;
  c->sf       = REAL(sexp_sf);
  c->X        = REAL(sexp_X);
  c->min_disp = ctl[0];
  c->max_disp = ctl[1];
  c->minmu    = ctl[2];
  c->lam      = ctl[3];
  c->beta_tol = ctl[4];
  c->maxit    = (int) ctl[5];
  c->linear_mu = (int) ctl[6];

  long double xi = 0;
  for (int i = 0; i < n; i++) xi += 1 / c->sf[i];
  c->xim = (double) (xi / n);

  int *cell   = (int *) R_alloc((size_t) n, sizeof(int));
  int *cell_n = (int *) R_alloc((size_t) n, sizeof(int));
  c->n_cells = ds_cells(c->X, n, P, cell, cell_n);
  c->cell    = cell;
  c->cell_n  = cell_n;

  flm_t *qx = (flm_t *) R_alloc(1, sizeof(flm_t));
  double *mem = (double *) R_alloc(flm_doubles(n, P, 0), sizeof(double));
  int   *imem = (int *)    R_alloc((size_t) P + 1, sizeof(int));
  flm_init(qx, mem, imem, n, P, 0);
  flm_decompose(qx, c->X, n, NULL, n, P, 1e-7);
  c->qx = qx;
}


static void ds_alloc_ws (ds_t *c, int nt) {
  int n = c->n, P = c->P > c->P0 ? c->P : c->P0;
  c->ws_size = 16 * (size_t) n + 16 * (size_t) P * P + 24 * (size_t) P + 64;
  c->ws = (double *) R_alloc((size_t) nt * c->ws_size, sizeof(double));
}


// ctl: min_disp, max_disp, minmu, lam, beta_tol, maxit, linear_mu.
// Returns list(base_mean, base_var, disp_gene, all_zero, disp_init, iter).
SEXP C_deseq2_gene (
    SEXP sexp_counts, SEXP sexp_margin, SEXP sexp_sf, SEXP sexp_X, SEXP sexp_ctl,
    SEXP sexp_n_threads ) {

  int n_thr = asInteger(sexp_n_threads);
  if (n_thr < 1) n_thr = 1;
  da_table_t tab;
  ds_t c;
  ds_setup(&c, &tab, sexp_counts, sexp_margin, sexp_sf, sexp_X, sexp_ctl, n_thr);
  int D = tab.D, n = c.n, P = c.P;

  const char *nms[] = { "base_mean", "base_var", "disp_gene", "all_zero", "disp_init", "iter", "" };
  SEXP result = PROTECT(mkNamed(VECSXP, nms));
  SEXP s_m = allocVector(REALSXP, D); SET_VECTOR_ELT(result, 0, s_m);
  SEXP s_v = allocVector(REALSXP, D); SET_VECTOR_ELT(result, 1, s_v);
  SEXP s_d = allocVector(REALSXP, D); SET_VECTOR_ELT(result, 2, s_d);
  SEXP s_z = allocVector(LGLSXP,  D); SET_VECTOR_ELT(result, 3, s_z);
  SEXP s_i = allocVector(REALSXP, D); SET_VECTOR_ELT(result, 4, s_i);
  SEXP s_t = allocVector(INTSXP,  D); SET_VECTOR_ELT(result, 5, s_t);

  int nt = threads_for(n_thr, (double) D * n * (P * P + 20) * 30, 1e6);
  ds_alloc_ws(&c, nt);
  DS = &c;
  pa_mean = REAL(s_m); pa_var = REAL(s_v); pa_disp = REAL(s_d);
  pa_zero = LOGICAL(s_z); pa_init = REAL(s_i); pa_iter = INTEGER(s_t);
  run_parallel(ds_gene_worker, nt, D < 100 ? 100 : D);

  UNPROTECT(1);
  return result;
}


// disp: the gene-wise (fixed = FALSE) or final (TRUE) dispersions;
// log_trend: the trend's log at each feature (NULL when fixed); prior:
// c(prior_var, outlier_log, cooks_cutoff, min_replicates, want_cooks);
// X0: the reduced design or NULL; C: P x K contrasts (K >= 0).
SEXP C_deseq2_fit (
    SEXP sexp_counts, SEXP sexp_margin, SEXP sexp_sf, SEXP sexp_X, SEXP sexp_ctl,
    SEXP sexp_disp, SEXP sexp_log_trend, SEXP sexp_fixed, SEXP sexp_prior,
    SEXP sexp_X0, SEXP sexp_C, SEXP sexp_n_threads ) {

  int n_thr = asInteger(sexp_n_threads);
  if (n_thr < 1) n_thr = 1;
  da_table_t tab;
  ds_t c;
  ds_setup(&c, &tab, sexp_counts, sexp_margin, sexp_sf, sexp_X, sexp_ctl, n_thr);
  int D = tab.D, n = c.n, P = c.P;

  double *pr = REAL(sexp_prior);
  c.disp_in     = REAL(sexp_disp);
  c.fixed       = asLogical(sexp_fixed);
  c.log_trend   = isNull(sexp_log_trend) ? NULL : REAL(sexp_log_trend);
  c.prior_var   = pr[0];
  c.outlier_log = pr[1];
  c.cooks_cut   = pr[2];
  // Inf (no replacement) as INT_MAX: converting Inf to int is undefined.
  c.min_rep     = pr[3] < INT_MAX ? (int) pr[3] : INT_MAX;
  c.want_cooks  = (int) pr[4];
  c.replacing   = (int) pr[5];
  c.K           = ncols(sexp_C);
  c.C           = REAL(sexp_C);

  if (!isNull(sexp_X0)) {
    c.X0 = REAL(sexp_X0);
    c.P0 = ncols(sexp_X0);
    flm_t *q0 = (flm_t *) R_alloc(1, sizeof(flm_t));
    double *mem = (double *) R_alloc(flm_doubles(n, c.P0, 0), sizeof(double));
    int   *imem = (int *)    R_alloc((size_t) c.P0 + 1, sizeof(int));
    flm_init(q0, mem, imem, n, c.P0, 0);
    flm_decompose(q0, c.X0, n, NULL, n, c.P0, 1e-7);
    c.qx0 = q0;
  }
  int K = c.K;

  const char *nms[] = {
    "disp_map", "dispersion", "disp_outlier", "beta", "se", "contrast",
    "contrast_se", "deviance", "converged", "iter", "max_cooks", "n_replace",
    "deviance0", "converged0", "cooks", "iter_map", "n_above", "" };
  SEXP result = PROTECT(mkNamed(VECSXP, nms));
  SEXP s;
  s = allocVector(REALSXP, D);    SET_VECTOR_ELT(result, 0, s);  pb_map  = REAL(s);
  s = allocVector(REALSXP, D);    SET_VECTOR_ELT(result, 1, s);  pb_disp = REAL(s);
  s = allocVector(LGLSXP, D);     SET_VECTOR_ELT(result, 2, s);  pb_out  = LOGICAL(s);
  s = allocMatrix(REALSXP, D, P); SET_VECTOR_ELT(result, 3, s);  pb_beta = REAL(s);
  s = allocMatrix(REALSXP, D, P); SET_VECTOR_ELT(result, 4, s);  pb_se   = REAL(s);
  s = allocMatrix(REALSXP, D, K); SET_VECTOR_ELT(result, 5, s);  pb_con  = REAL(s);
  s = allocMatrix(REALSXP, D, K); SET_VECTOR_ELT(result, 6, s);  pb_cse  = REAL(s);
  s = allocVector(REALSXP, D);    SET_VECTOR_ELT(result, 7, s);  pb_dev  = REAL(s);
  s = allocVector(LGLSXP, D);     SET_VECTOR_ELT(result, 8, s);  pb_conv = LOGICAL(s);
  s = allocVector(INTSXP, D);     SET_VECTOR_ELT(result, 9, s);  pb_iter = INTEGER(s);
  s = allocVector(REALSXP, D);    SET_VECTOR_ELT(result, 10, s); pb_maxc = REAL(s);
  s = allocVector(INTSXP, D);     SET_VECTOR_ELT(result, 11, s); pb_nrep = INTEGER(s);
  pb_dev0 = NULL; pb_conv0 = NULL; pb_cooks = NULL;
  if (c.X0) {
    s = allocVector(REALSXP, D);  SET_VECTOR_ELT(result, 12, s); pb_dev0  = REAL(s);
    s = allocVector(LGLSXP, D);   SET_VECTOR_ELT(result, 13, s); pb_conv0 = LOGICAL(s);
  }
  if (c.want_cooks) {
    s = allocMatrix(REALSXP, n, D); SET_VECTOR_ELT(result, 14, s); pb_cooks = REAL(s);
  }
  s = allocVector(INTSXP, D);     SET_VECTOR_ELT(result, 15, s); pb_iter_map = INTEGER(s);
  s = allocVector(INTSXP, D);     SET_VECTOR_ELT(result, 16, s); pb_above = INTEGER(s);

  int nt = threads_for(n_thr, (double) D * n * (P * P + 20) * 40, 1e6);
  ds_alloc_ws(&c, nt);
  DS = &c;
  run_parallel(ds_fit_worker, nt, D < 100 ? 100 : D);

  UNPROTECT(1);
  return result;
}


// The counts of features idx (1-based) as an n x m matrix.
SEXP C_deseq2_columns (SEXP sexp_counts, SEXP sexp_margin, SEXP sexp_idx) {
  da_table_t tab;
  da_table_init(sexp_counts, sexp_margin, 0, 0, 1, &tab);
  int n = tab.n, m = length(sexp_idx);
  SEXP out = PROTECT(allocMatrix(REALSXP, n, m));
  for (int k = 0; k < m; k++) {
    int f = INTEGER(sexp_idx)[k] - 1;
    if (f < 0 || f >= tab.D) error("Feature index out of range.");  // # nocov
    da_table_column(&tab, f, REAL(out) + (size_t) n * k);
  }
  UNPROTECT(1);
  return out;
}


// Per feature, whether it is non-zero in any sample where `use` is TRUE.
SEXP C_deseq2_nonzero (SEXP sexp_counts, SEXP sexp_margin, SEXP sexp_use) {
  da_table_t tab;
  da_table_init(sexp_counts, sexp_margin, 0, 0, 1, &tab);
  const int *use = LOGICAL(sexp_use);
  SEXP out = PROTECT(allocVector(LGLSXP, tab.D));
  for (int f = 0; f < tab.D; f++) {
    int nz = 0;
    for (int e = tab.fpos[f]; e < tab.fpos[f + 1]; e++)
      if (tab.fval[e] != 0 && use[tab.fsam[e]]) { nz = 1; break; }
    LOGICAL(out)[f] = nz;
  }
  UNPROTECT(1);
  return out;
}



//======================================================
// LFC shrinkage with a Cauchy prior (Zhu, Ibrahim & Love
// 2019, apeglm's model): per feature, the maximum of the
// log posterior
//
//   sum_i log NB(y_i; s_i exp(x_i' b), a)
//     + log Cauchy(b_c; 0, S) + sum_{j != c} log N(b_j; 0, 15^2)
//
// over b (natural log scale), by Newton steps on the
// observed information (a multiple of the identity added
// where it isn't positive definite), each halved until it
// gains; from the MLE and from the MLE with b_c = 0, the
// better of the two. The posterior SD of b_c is from the
// inverse observed information at the maximum (NaN where
// that isn't positive definite).
//======================================================
static const double *sh_mle, *sh_disp;
static double *sh_map, *sh_sd;
static int     sh_c;
static double  sh_scale;

static double sh_logpost (const ds_t *c, const double *y, const double *b, double a, double *mu) {
  int n = c->n, P = c->P;
  long double s = 0;
  for (int i = 0; i < n; i++) {
    double eta = log(c->sf[i]);
    for (int j = 0; j < P; j++) eta += c->X[i + (size_t) n * j] * b[j];
    if (eta > 700) return R_NegInf;
    mu[i] = exp(eta);
    s += nb_logdens(y[i], mu[i], a, 0);
  }
  for (int j = 0; j < P; j++) {
    if (j == sh_c) s -= log1p((b[j] / sh_scale) * (b[j] / sh_scale));
    else           s -= b[j] * b[j] / (2 * 225.0);
  }
  return (double) s;
}

// The negative Hessian of the log posterior at b (mu given) into Hn.
static void sh_hess (const ds_t *c, const double *y, const double *b, const double *mu, double a, double *Hn) {
  int n = c->n, P = c->P;
  for (int j = 0; j < P; j++)
    for (int k = 0; k <= j; k++) {
      double v = 0;
      for (int i = 0; i < n; i++) {
        double u = 1 + a * mu[i];
        v += c->X[i + (size_t) n * j] * mu[i] * (1 + a * y[i]) / (u * u) * c->X[i + (size_t) n * k];
      }
      Hn[j + P * k] = Hn[k + P * j] = v;
    }
  for (int j = 0; j < P; j++) {
    if (j == sh_c) {
      double s2 = sh_scale * sh_scale, b2 = b[j] * b[j];
      Hn[j + P * j] += 2 * (s2 - b2) / ((s2 + b2) * (s2 + b2));
    }
    else Hn[j + P * j] += 1 / 225.0;
  }
}

// Maximizes the log posterior from b (P, overwritten). Returns its value.
static double sh_fit (const ds_t *c, const double *y, double a, double *b, double *ws) {
  int n = c->n, P = c->P;
  double *mu = ws, *mu2 = mu + n, *g = mu2 + n, *Hn = g + P, *L = Hn + P * P, *bn = L + P * P;
  double f = sh_logpost(c, y, b, a, mu);
  if (!R_FINITE(f)) return f;  // # nocov
  for (int it = 0; it < 500; it++) {
    for (int j = 0; j < P; j++) {
      double s = 0;
      for (int i = 0; i < n; i++) s += c->X[i + (size_t) n * j] * (y[i] - mu[i]) / (1 + a * mu[i]);
      g[j] = s - (j == sh_c ? 2 * b[j] / (sh_scale * sh_scale + b[j] * b[j]) : b[j] / 225.0);
    }
    sh_hess(c, y, b, mu, a, Hn);
    double mxd = 0;
    for (int j = 0; j < P; j++) if (fabs(Hn[j + P * j]) > mxd) mxd = fabs(Hn[j + P * j]);
    double tau = 0;
    for (int k = 0; k < 60; k++) {
      memcpy(L, Hn, (size_t) P * P * sizeof(double));
      for (int j = 0; j < P; j++) L[j + P * j] += tau;
      if (ds_chol(L, P)) break;
      tau = tau == 0 ? 1e-8 * (mxd + 1) : tau * 10;
    }
    memcpy(bn, g, (size_t) P * sizeof(double));
    ds_chol_solve(L, P, bn);
    double step = 1, fn = R_NegInf;
    double *bt = bn + P;
    for (int h = 0; h < 60; h++) {
      for (int j = 0; j < P; j++) bt[j] = b[j] + step * bn[j];
      fn = sh_logpost(c, y, bt, a, mu2);
      if (fn >= f) break;
      step /= 2;
    }
    if (!(fn >= f) && tau == 0) {  // # nocov start
      // Near the maximum (where the information is positive definite), a
      // Newton step's gain is below the rounding of the log posterior:
      // take small steps.
      double mx0 = 0;
      for (int j = 0; j < P; j++) if (fabs(bn[j]) > mx0) mx0 = fabs(bn[j]);
      if (mx0 < 1e-4) {
        for (int j = 0; j < P; j++) bt[j] = b[j] + bn[j];
        fn = sh_logpost(c, y, bt, a, mu2);
        if (!(fn >= f - 1e-10 * (fabs(f) + 1))) fn = R_NegInf;
        else fn = f > fn ? f : fn;
      }
    }  // # nocov end
    if (!(fn >= f)) break;
    double mx = 0, bmx = 0;
    for (int j = 0; j < P; j++) {
      if (fabs(bt[j] - b[j]) > mx) mx = fabs(bt[j] - b[j]);
      if (fabs(bt[j]) > bmx) bmx = fabs(bt[j]);
    }
    memcpy(b, bt, (size_t) P * sizeof(double));
    memcpy(mu, mu2, (size_t) n * sizeof(double));
    f = fn;
    if (mx <= 1e-12 * (1 + bmx)) break;
  }
  return f;
}

static void *ds_shrink_worker (void *arg) {

  int thread_i  = ((worker_t *) arg)->i;
  int n_threads = ((worker_t *) arg)->n;
  const ds_t *c = DS;
  int n = c->n, D = c->tab->D, P = c->P;

  double *ws = c->ws + (size_t) thread_i * c->ws_size;
  double *y  = ws;                     // 2 n
  double *b1 = y + 2 * (size_t) n;     // P
  double *b2 = b1 + P;                 // P
  double *rest = b2 + P;

  for (int f = thread_i; f < D; f += n_threads) {
    int ok = 1;
    for (int j = 0; j < P; j++) {
      b1[j] = sh_mle[f + (size_t) D * j];
      if (!R_FINITE(b1[j])) ok = 0;
    }
    double a = sh_disp[f];
    if (!ok || !R_FINITE(a)) { sh_map[f] = R_NaN; sh_sd[f] = R_NaN; continue; }
    ds_counts(c, f, y);

    memcpy(b2, b1, (size_t) P * sizeof(double));
    b2[sh_c] = 0;
    double f1 = sh_fit(c, y, a, b1, rest);
    double f2 = sh_fit(c, y, a, b2, rest);
    double *b = (f2 > f1) ? b2 : b1;
    sh_map[f] = b[sh_c];

    double *mu = rest, *Hn = rest + n, *Hi = Hn + P * P;
    sh_logpost(c, y, b, a, mu);
    sh_hess(c, y, b, mu, a, Hn);
    if (ds_chol(Hn, P)) {
      ds_chol_inv(Hn, P, Hi);
      sh_sd[f] = sqrt(Hi[sh_c + P * sh_c]);
    }
    else sh_sd[f] = R_NaN;  // # nocov
  }
  return NULL;
}


// mle: D x P coefficients (natural log) to start from; disp: D final
// dispersions; coef: the shrunk column (1-based); scale: the Cauchy
// scale. Returns list(map, sd) of that coefficient (natural log).
SEXP C_deseq2_shrink (
    SEXP sexp_counts, SEXP sexp_margin, SEXP sexp_sf, SEXP sexp_X, SEXP sexp_ctl,
    SEXP sexp_mle, SEXP sexp_disp, SEXP sexp_coef, SEXP sexp_scale,
    SEXP sexp_n_threads ) {

  int n_thr = asInteger(sexp_n_threads);
  if (n_thr < 1) n_thr = 1;
  da_table_t tab;
  ds_t c;
  ds_setup(&c, &tab, sexp_counts, sexp_margin, sexp_sf, sexp_X, sexp_ctl, n_thr);
  int D = tab.D, n = c.n, P = c.P;

  const char *nms[] = { "map", "sd", "" };
  SEXP result = PROTECT(mkNamed(VECSXP, nms));
  SEXP s_m = allocVector(REALSXP, D); SET_VECTOR_ELT(result, 0, s_m);
  SEXP s_s = allocVector(REALSXP, D); SET_VECTOR_ELT(result, 1, s_s);

  sh_mle   = REAL(sexp_mle);
  sh_disp  = REAL(sexp_disp);
  sh_c     = asInteger(sexp_coef) - 1;
  sh_scale = asReal(sexp_scale);
  sh_map   = REAL(s_m);
  sh_sd    = REAL(s_s);

  int nt = threads_for(n_thr, (double) D * n * (P * P + 20) * 40, 1e6);
  ds_alloc_ws(&c, nt);
  DS = &c;
  run_parallel(ds_shrink_worker, nt, D < 100 ? 100 : D);

  UNPROTECT(1);
  return result;
}



//======================================================
// norm = 'iterate', one update of the size factors s
// given each feature's dispersion a and mean q (of y / s,
// from the dispersions' fit): per sample, the maximum of
// the NB likelihood of the features whose negative log
// likelihood is at most its 0.95 quantile (type 7; the
// set is re-cut at every step), by Newton steps on
// log(s_i) with q and a fixed, until a step is below
// 1e-12; then scaled to a geometric mean of 1. Features
// with a non-finite a or q are left out.
//======================================================
static int cmp_dbl2 (const void *a, const void *b) {
  double x = *(const double *) a, y = *(const double *) b;
  return (x > y) - (x < y);
}

SEXP C_deseq2_iterate_sf (
    SEXP sexp_counts, SEXP sexp_margin, SEXP sexp_sf, SEXP sexp_disp, SEXP sexp_q,
    SEXP sexp_quant ) {

  da_table_t tab;
  da_table_init(sexp_counts, sexp_margin, 0, 0, 1, &tab);
  int n = tab.n, D = tab.D;
  const double *a = REAL(sexp_disp), *q = REAL(sexp_q);
  double quant = asReal(sexp_quant);

  int *use = (int *) R_alloc((size_t) D + 1, sizeof(int));
  int m = 0;
  for (int f = 0; f < D; f++) if (R_FINITE(a[f]) && R_FINITE(q[f]) && q[f] > 0) use[m++] = f;

  double *u    = (double *) R_alloc((size_t) n, sizeof(double));
  double *s    = (double *) R_alloc((size_t) n, sizeof(double));
  double *g    = (double *) R_alloc((size_t) n, sizeof(double));
  double *H    = (double *) R_alloc((size_t) n, sizeof(double));
  double *nll  = (double *) R_alloc((size_t) m + 1, sizeof(double));
  double *srt  = (double *) R_alloc((size_t) m + 1, sizeof(double));
  double *y    = (double *) R_alloc((size_t) n, sizeof(double));
  for (int i = 0; i < n; i++) u[i] = log(REAL(sexp_sf)[i]);

  for (int it = 0; it < 100 && m > 0; it++) {

    for (int i = 0; i < n; i++) { s[i] = exp(u[i]); g[i] = 0; H[i] = 0; }

    for (int k = 0; k < m; k++) {
      int f = use[k];
      da_table_column(&tab, f, y);
      long double t = 0;
      for (int i = 0; i < n; i++) t -= nb_logdens(y[i], s[i] * q[f], a[f], NAN);
      nll[k] = srt[k] = (double) t;
    }
    qsort(srt, (size_t) m, sizeof(double), cmp_dbl2);
    double h = (m - 1) * quant;
    int lo = (int) floor(h);
    double cut = srt[lo];
    if (lo + 1 < m) cut += (h - lo) * (srt[lo + 1] - srt[lo]);

    for (int k = 0; k < m; k++) {
      if (!(nll[k] <= cut)) continue;
      int f = use[k];
      da_table_column(&tab, f, y);
      for (int i = 0; i < n; i++) {
        double mu = s[i] * q[f], v = 1 + a[f] * mu;
        g[i] += (y[i] - mu) / v;
        H[i] += mu * (1 + a[f] * y[i]) / (v * v);
      }
    }

    double mx = 0;
    for (int i = 0; i < n; i++) {
      double st = H[i] > 0 ? g[i] / H[i] : 0;
      if (st > 5) st = 5; else if (st < -5) st = -5;
      u[i] += st;
      if (fabs(st) > mx) mx = fabs(st);
    }
    if (mx < 1e-12) break;
  }

  long double c = 0;
  for (int i = 0; i < n; i++) c += u[i];
  double cm = (double) (c / n);
  SEXP out = PROTECT(allocVector(REALSXP, n));
  for (int i = 0; i < n; i++) REAL(out)[i] = exp(u[i] - cm);
  UNPROTECT(1);
  return out;
}


// Each sample's total count.
SEXP C_deseq2_sample_totals (SEXP sexp_counts, SEXP sexp_margin) {
  da_table_t tab;
  da_table_init(sexp_counts, sexp_margin, 0, 0, 1, &tab);
  SEXP out = PROTECT(allocVector(REALSXP, tab.n));
  double *t = REAL(out);
  for (int i = 0; i < tab.n; i++) t[i] = 0;
  for (int e = 0; e < tab.fpos[tab.D]; e++) t[tab.fsam[e]] += tab.fval[e];
  UNPROTECT(1);
  return out;
}


// The Cox-Reid adjusted profile log likelihood of each feature (with the
// initial mu of pass A) at dispersions `disp`, and its derivative in
// log(a): list(value, slope). For the tests: ecodive's maximum is never
// below the references' estimates.
static const double *cr_disp;
static double *cr_val, *cr_slope;

static void *ds_cr_worker (void *arg) {
  int thread_i  = ((worker_t *) arg)->i;
  int n_threads = ((worker_t *) arg)->n;
  const ds_t *c = DS;
  int n = c->n, D = c->tab->D;
  double *ws = c->ws + (size_t) thread_i * c->ws_size;
  double *y = ws, *mu = y + 2 * (size_t) n, *rest = mu + n;
  for (int f = thread_i; f < D; f += n_threads) {
    ds_counts(c, f, y);
    double bm, bv, a0, f2;
    if (ds_start(c, y, &bm, &bv, &a0, mu, rest) || !(cr_disp[f] > 0)) {
      cr_val[f] = R_NaN; cr_slope[f] = R_NaN; continue;
    }
    cr_val[f] = ds_cr(c, y, mu, log(cr_disp[f]), 0, 0, cr_slope + f, &f2, rest);
  }
  return NULL;
}

SEXP C_deseq2_cr (
    SEXP sexp_counts, SEXP sexp_margin, SEXP sexp_sf, SEXP sexp_X, SEXP sexp_ctl,
    SEXP sexp_disp ) {
  da_table_t tab;
  ds_t c;
  ds_setup(&c, &tab, sexp_counts, sexp_margin, sexp_sf, sexp_X, sexp_ctl, 1);
  int D = tab.D;
  const char *nms[] = { "value", "slope", "" };
  SEXP result = PROTECT(mkNamed(VECSXP, nms));
  SEXP s_v = allocVector(REALSXP, D); SET_VECTOR_ELT(result, 0, s_v);
  SEXP s_s = allocVector(REALSXP, D); SET_VECTOR_ELT(result, 1, s_s);
  cr_disp = REAL(sexp_disp); cr_val = REAL(s_v); cr_slope = REAL(s_s);
  ds_alloc_ws(&c, 1);
  DS = &c;
  run_parallel(ds_cr_worker, 1, 1);
  UNPROTECT(1);
  return result;
}
