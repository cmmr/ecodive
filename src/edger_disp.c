// Copyright (c) 2026 ecodive authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// edger_lrt() and edger_exact(): edgeR's negative binomial dispersions by
// weighted likelihood empirical Bayes (estimateDisp(), McCarthy, Chen &
// Smyth 2012; Chen, Lun & Smyth 2014), then glmFit() + glmLRT() or the
// classic exactTest() (Robinson & Smyth 2008).
//
// Clean room: written from those papers and edgeR's documentation
// (estimateDisp.Rd, WLEB.Rd, maximizeInterpolant.Rd, loessByCol.Rd,
// equalizeLibSizes.Rd, q2qnbinom.Rd, condLogLikDerSize.Rd, exactTest.Rd,
// glmLRT.Rd) and Loader (1999, "Local Regression and Likelihood") for
// locfit's evaluation tree; edgeR and locfit (GPL) were run for their
// outputs only, never read. The rules settled from edgeR 5.0.0's outputs
// (plans/edger.md, edger_lrt() and edger_exact()):
//
//   1. filterByExpr() and TMM, as edger() (limma.c's lim_prepare()).
//   2. The features used: at least 5 counts in total ("sel").
//   3. Each sel feature's log-likelihood on the grid phi_k = 0.1 * 2^t_k,
//      t_k = -10, -9, ..., 10:
//        - with a design: the Cox-Reid adjusted profile likelihood, with
//          the observations fitted at (nearly) zero left out: those with
//          y = 0 and mu < 1e-4 in the fit at dispersion 0.05, and the
//          design reduced to independent columns on the rest;
//        - classic (groups, no design): the conditional likelihood of the
//          pseudo-counts within each group (summed over groups), at delta
//          = phi / (1 + phi); the pseudo-counts are equalizeLibSizes()'s
//          (step 9) at the conditional ML dispersion of the pseudo-counts
//          at 0.01 (optimize() over delta in [1e-4, 100/101], tol 1e-6).
//   4. The common dispersion: the maximum of the spline (FMM) through the
//      summed log-likelihoods (maximizeInterpolant()).
//   5. AveLogCPM at the common dispersion (the covariate of the trend, and
//      the result's logCPM).
//   6. The trend: each grid column smoothed over AveLogCPM by locfit with
//      degree 0 (locfitByCol(): tricube weights, nearest-neighbour
//      bandwidth h(v) = the floor(span n)-th smallest |x - v|, fitted at
//      the vertices of a bisection tree on [min x, max x] whose cells are
//      split while longer than 0.8 min(h) at their ends, and linear in
//      between), span = chooseLowessSpan(n, 50, 0.3, 1/3); the trended
//      dispersion maximizes each feature's smoothed row.
//   7. The prior df: limma's squeezeVar() of deviance / df from the GLMs
//      at the trended dispersions (the design, or ~ group when classic),
//      df = the observations not fitted at zero (y = 0, mu < 1e-4) minus
//      the rank of their design rows, with AveLogCPM as covariate
//      (fitFDist() with a spline trend when every df is equal, else
//      fitFDistUnequalDF1()); prior.n = df_prior / (n - p).
//   8. The tagwise dispersion maximizes the row l + prior.n m (m the
//      smoothed row); the trended one when df_prior is infinite. Features
//      not used (fewer than 5 counts) get the trend of the used feature
//      with the smallest AveLogCPM, for both.
//   9. equalizeLibSizes(): pseudo-counts q2qnbinom(y, lambda L_i, lambda
//      Lbar, phi), lambda each group's (or, for exactTest(), the pair's)
//      mglmOneGroup() mean, Lbar the geometric mean of the library sizes;
//      q2qnbinom() is the mean of the normal and the gamma quantile maps
//      (lower tails below the input mean, upper ones above). The
//      dispersion's pseudo-counts are clipped at 0; exactTest()'s are not.
//  10. glmLRT(): LR = the reduced model's deviance minus the full one's,
//      at each feature's tagwise dispersion; logFC from the fit with prior
//      counts 0.125 L_i / mean(L) (as edger()). Deviances here (and in step
//      7) are edgeR's: 1e-8 is added to y and mu, and below dispersion 1e-4
//      the series to second order in the dispersion is used.
//  11. exactTest(): on the pair's pseudo-counts at the tagwise dispersion,
//      the conditional (beta-binomial) distribution of group 1's rounded
//      sum given the total, two-sided p = min(1, 2 min(both tails));
//      when both unrounded sums exceed 900, the beta approximation with
//      shapes n_j mu / (1 + phi mu), mu = total / (n1 + n2), and a
//      continuity correction of 0.5. logFC: each group's mglmOneGroup()
//      mean with prior counts 0.125 L_i / mean(L) (library sizes L_i + 2
//      of them), at the tagwise dispersion.
//
// Every per-feature step runs in worker threads, each feature on its own,
// and cross-feature steps run in a fixed order, so results are identical
// for any number of threads. Rmath's gamma and beta distribution functions
// (q2qnbinom(), the beta approximation) run on the main thread.

#include "ecodive.h"
#include "special.h"
#include <Rmath.h>

#define DG_NGRID 21
#define DG_ZERO  1e-4


//======================================================
// R's spline(method = "fmm") coefficients (Forsythe,
// Malcolm & Moler 1977, SPLINE): s(x) = y_i + b_i t +
// c_i t^2 + d_i t^3, t = x - x_i, end conditions from
// cubics through the first and last four points.
//======================================================
static void dg_fmm (int n, const double *x, const double *y, double *b, double *c, double *d) {
  if (n < 3) {                                          // # nocov start
    double s = (n == 2) ? (y[1] - y[0]) / (x[1] - x[0]) : 0;
    for (int i = 0; i < n; i++) { b[i] = s; c[i] = d[i] = 0; }
    return;
  }                                                     // # nocov end
  int nm1 = n - 1;
  d[0] = x[1] - x[0];
  c[1] = (y[1] - y[0]) / d[0];
  for (int i = 1; i < nm1; i++) {
    d[i] = x[i + 1] - x[i];
    b[i] = 2 * (d[i - 1] + d[i]);
    c[i + 1] = (y[i + 1] - y[i]) / d[i];
    c[i] = c[i + 1] - c[i];
  }
  b[0]   = -d[0];
  b[nm1] = -d[n - 2];
  c[0] = c[nm1] = 0;
  if (n > 3) {
    c[0]   = c[2] / (x[3] - x[1]) - c[1] / (x[2] - x[0]);
    c[nm1] = c[n - 2] / (x[nm1] - x[n - 3]) - c[n - 3] / (x[n - 2] - x[n - 4]);
    c[0]   = c[0] * d[0] * d[0] / (x[3] - x[0]);
    c[nm1] = -c[nm1] * d[n - 2] * d[n - 2] / (x[nm1] - x[n - 4]);
  }
  for (int i = 1; i <= nm1; i++) {
    double t = d[i - 1] / b[i - 1];
    b[i] = b[i] - t * d[i - 1];
    c[i] = c[i] - t * c[i - 1];
  }
  c[nm1] = c[nm1] / b[nm1];
  for (int i = n - 2; i >= 0; i--) c[i] = (c[i] - d[i] * c[i + 1]) / b[i];
  b[nm1] = (y[nm1] - y[n - 2]) / d[n - 2] + d[n - 2] * (c[n - 2] + 2 * c[nm1]);
  for (int i = 0; i < nm1; i++) {
    b[i] = (y[i + 1] - y[i]) / d[i] - d[i] * (c[i + 1] + 2 * c[i]);
    d[i] = (c[i + 1] - c[i]) / d[i];
    c[i] = 3 * c[i];
  }
  c[nm1] = 3 * c[nm1];
  d[nm1] = d[n - 2];
}


// maximizeInterpolant(): the maximum of the FMM spline through (x, y),
// searched in the two segments next to the largest y (first if tied).
// work: 3 n doubles.
static double dg_maxinterp (int n, const double *x, const double *y, double *work) {
  double *b = work, *c = b + n, *d = c + n;
  int k = 0;
  for (int i = 1; i < n; i++) if (y[i] > y[k]) k = i;
  dg_fmm(n, x, y, b, c, d);
  double best = x[k], bv = y[k];
  for (int seg = k - 1; seg <= k; seg++) {
    if (seg < 0 || seg >= n - 1) continue;
    double h = x[seg + 1] - x[seg];
    // s'(t) = b + 2 c t + 3 d t^2.
    double A = 3 * d[seg], B = 2 * c[seg], C = b[seg], r[2];
    int nr = 0;
    if (A != 0) {
      double D = B * B - 4 * A * C;
      if (D >= 0) {
        double sq = sqrt(D);
        r[nr++] = (-B + sq) / (2 * A);
        r[nr++] = (-B - sq) / (2 * A);
      }
    }
    else if (B != 0) r[nr++] = -C / B;                  // # nocov
    for (int j = 0; j < nr; j++) {
      double t = r[j];
      if (!(t >= 0 && t <= h)) continue;
      double v = y[seg] + t * (b[seg] + t * (c[seg] + t * d[seg]));
      if (v > bv) { bv = v; best = x[seg] + t; }
    }
  }
  return best;
}



//======================================================
// locfit(y ~ x, deg = 0, alpha = span) at every x, for
// each column of Y (n x m, row-major: Y[i * m + j]):
// fitted at the vertices of locfit's bisection tree,
// linear in between (step 6 above). Main thread.
//======================================================
typedef struct { double x; int i; } dg_pt_t;

static int dg_cmp_pt (const void *a, const void *b) {
  const dg_pt_t *p = a, *q = b;
  if (p->x < q->x) return -1;
  if (p->x > q->x) return  1;
  return (p->i > q->i) - (p->i < q->i);
}

// The k-th smallest |xs - v| over the sorted xs (k >= 1).
static double dg_knn (const double *xs, int n, double v, int k) {
  int lo = 0, hi = n;                       // first xs >= v
  while (lo < hi) { int m = (lo + hi) / 2; if (xs[m] < v) lo = m + 1; else hi = m; }
  int l = lo - 1, r = lo;
  double h = 0;
  for (int c = 0; c < k; c++) {
    double dl = (l >= 0) ? v - xs[l] : R_PosInf;
    double dr = (r < n)  ? xs[r] - v : R_PosInf;
    if (dl <= dr) { h = dl; l--; } else { h = dr; r++; }
  }
  return h;
}

#define DG_MAXV 4096

void dg_locfit0 (int n, const double *x, int m, const double *Y, double span, double *out) {

  dg_pt_t *pt = (dg_pt_t *) R_alloc((size_t) n, sizeof(dg_pt_t));
  double  *xs = (double *)  R_alloc((size_t) n, sizeof(double));
  for (int i = 0; i < n; i++) { pt[i].x = x[i]; pt[i].i = i; }
  qsort(pt, (size_t) n, sizeof(dg_pt_t), dg_cmp_pt);
  for (int i = 0; i < n; i++) xs[i] = pt[i].x;
  int k = (int) floor(n * span + 1e-10);
  if (k < 1) k = 1;                                     // # nocov
  if (k > n) k = n;                                     // # nocov

  // The tree's vertices (depth first; the vertex set does not depend on
  // the order).
  double *vx = (double *) R_alloc(DG_MAXV, sizeof(double));
  double *vh = (double *) R_alloc(DG_MAXV, sizeof(double));
  int    *sa = (int *)    R_alloc(DG_MAXV, sizeof(int));
  int    *sb = (int *)    R_alloc(DG_MAXV, sizeof(int));
  int nv = 2, ns = 1;
  vx[0] = xs[0]; vx[1] = xs[n - 1];
  vh[0] = dg_knn(xs, n, vx[0], k); vh[1] = dg_knn(xs, n, vx[1], k);
  sa[0] = 0; sb[0] = 1;
  while (ns > 0) {
    ns--;
    int a = sa[ns], b = sb[ns];
    double hmin = vh[a] < vh[b] ? vh[a] : vh[b];
    if (vx[b] - vx[a] > 0.8 * hmin && nv < DG_MAXV - 1 && ns < DG_MAXV - 2) {
      double mid = (vx[a] + vx[b]) / 2;
      vx[nv] = mid; vh[nv] = dg_knn(xs, n, mid, k);
      sa[ns] = nv; sb[ns] = b; ns++;
      sa[ns] = a;  sb[ns] = nv; ns++;
      nv++;
    }
  }

  // Sorted vertices and their local constant fits.
  dg_pt_t *vo = (dg_pt_t *) R_alloc((size_t) nv, sizeof(dg_pt_t));
  for (int v = 0; v < nv; v++) { vo[v].x = vx[v]; vo[v].i = v; }
  qsort(vo, (size_t) nv, sizeof(dg_pt_t), dg_cmp_pt);
  double *vf = (double *) R_alloc((size_t) nv * m, sizeof(double));
  double *wt = (double *) R_alloc((size_t) n, sizeof(double));
  for (int v = 0; v < nv; v++) {
    double z = vo[v].x, h = vh[vo[v].i];
    long double sw = 0;
    for (int i = 0; i < n; i++) {
      double d = fabs(x[i] - z), w = 0;
      if (h > 0) { double u = d / h; if (u < 1) { double t = 1 - u * u * u; w = t * t * t; } }
      else w = (d == 0);                                // # nocov
      wt[i] = w; sw += w;
    }
    for (int j = 0; j < m; j++) {
      long double s = 0;
      for (int i = 0; i < n; i++) if (wt[i] > 0) s += wt[i] * Y[(size_t) i * m + j];
      vf[(size_t) v * m + j] = (double) (s / sw);
    }
  }

  // Linear between the vertices.
  for (int i = 0; i < n; i++) {
    double z = x[i];
    int a = 0, b = nv - 1;
    while (a < b - 1) { int c = (a + b) / 2; if (z < vo[c].x) b = c; else a = c; }
    double t = (vo[b].x > vo[a].x) ? (z - vo[a].x) / (vo[b].x - vo[a].x) : 0;
    for (int j = 0; j < m; j++) {
      double fa = vf[(size_t) a * m + j], fb = vf[(size_t) b * m + j];
      out[(size_t) i * m + j] = (t == 0) ? fa : (t == 1) ? fb : fa + t * (fb - fa);
    }
  }
}



//======================================================
// Designs on the observations not fitted at zero: the
// rows kept and, greedily, the columns independent of
// the earlier ones (Gram-Schmidt, tolerance 1e-7).
// Returns the rank; Xr (nk x rank, column-major).
// work: n * p + n doubles.
//======================================================
static int dg_reduce (const double *X, int n, int p, const char *keep, double *Xr, int *nk_out, double *work) {
  int nk = 0;
  for (int i = 0; i < n; i++) nk += keep[i];
  double *Q = work, *v = work + (size_t) n * p;
  int r = 0;
  for (int j = 0; j < p; j++) {
    int c = 0;
    long double nn = 0;
    for (int i = 0; i < n; i++) if (keep[i]) { v[c] = X[i + (size_t) n * j]; nn += v[c] * v[c]; c++; }
    double n0 = sqrt((double) nn);
    for (int q = 0; q < r; q++) {
      long double dt = 0;
      for (int i = 0; i < nk; i++) dt += Q[i + (size_t) nk * q] * v[i];
      for (int i = 0; i < nk; i++) v[i] -= (double) dt * Q[i + (size_t) nk * q];
    }
    long double rn = 0;
    for (int i = 0; i < nk; i++) rn += v[i] * v[i];
    double r1 = sqrt((double) rn);
    if (n0 > 0 && r1 > 1e-7 * n0) {
      for (int i = 0; i < nk; i++) Q[i + (size_t) nk * r] = v[i] / r1;
      if (Xr) {
        c = 0;
        for (int i = 0; i < n; i++) if (keep[i]) Xr[c++ + (size_t) nk * r] = X[i + (size_t) n * j];
      }
      r++;
    }
  }
  if (nk_out) *nk_out = nk;
  return r;
}



//======================================================
// q2qnbinom() (step 9).
//======================================================
static double dg_q2q (double x, double im, double om, double phi) {
  if (!(im > 0) || !(om > 0)) return x;                 // # nocov
  double vi = im * (1 + phi * im), vo = om * (1 + phi * om);
  double zn = om + (x - im) / sqrt(vi) * sqrt(vo);
  double si = 1 + phi * im, so = 1 + phi * om;
  double ga;
  if (x < im) ga = qgamma(pgamma(x, im / si, si, 1, 1), om / so, so, 1, 1);
  else        ga = qgamma(pgamma(x, im / si, si, 0, 1), om / so, so, 0, 1);
  return (zn + ga) / 2;
}



//======================================================
// The shared state of the per-feature passes.
//======================================================
typedef struct {
  const da_table_t   *tab;
  int                 n, G, p;
  const double       *X;            // n x p
  const egl_design_t *des;          // the full design
  int                 K;
  const egl_design_t *red;          // K reduced designs
  const double       *off, *L;      // n
  int                 pass;
  // classic:
  int                 ng;           // groups
  const int          *grp;          // n: 0-based group, or NULL
  const egl_design_t *gdes;         // the ~ group design
  // The grid:
  double              grid[DG_NGRID];
  const int          *sel;          // Gs: kept-feature index of each sel feature
  int                 Gs;
  const int          *dz;           // Gs: each sel feature's design (index into dd), -1: full
  const egl_design_t *dd;
  const char         *zmask;        // Gs x n: zero-fitted observations (design path)
  const double       *pseudo;       // Gs x n (classic)
  double              phi;          // a single dispersion (pass-dependent)
  const double       *phis;         // per kept feature
  double             *work;         // per thread
  size_t              wsz;
  // Results:
  char               *zm;           // Gs x n: zero mask at 0.05
  double             *l0;           // Gs x 21
  double             *ave;          // G
  double             *dev, *dfa;    // Gs
  double             *lr, *coef;    // G x K, G x p
} dg_t;

static dg_t DG;

#define DG_PASS_ZERO   0   // fit at 0.05: the zero mask (design path)
#define DG_PASS_GRID   1   // the grid's log-likelihoods
#define DG_PASS_AVE    2   // AveLogCPM at phi
#define DG_PASS_DEV    3   // fits at the trended dispersions: deviance, df
#define DG_PASS_LRT    4   // glmLRT() at the tagwise dispersions

// edgeR's unit deviance (nbinomUnitDeviance(), settled from its outputs):
// 1e-8 added to y and mu; below dispersion 1e-4, the Poisson deviance with
// the series' first two dispersion terms.
static double dg_unit_dev (double y, double mu, double phi) {
  double a = y + 1e-8, b = mu + 1e-8, dd = a - b;
  double pl = a * log(a / b);
  if (phi < 1e-4)
    return 2 * (pl - dd) - phi * dd * dd + phi * phi * dd * dd * (a + 2 * b) / 3;
  return 2 * (pl - (a + 1 / phi) * (log1p(phi * a) - log1p(phi * b)));
}

// The conditional log-likelihood of n counts with equal means, size r.
static double dg_condll (const double *y, int n, double r) {
  long double t = 0, z = 0;
  for (int i = 0; i < n; i++) { t += sp_lgamma(y[i] + r); z += y[i]; }
  return (double) (t + sp_lgamma(n * r) - sp_lgamma((double) z + n * r) - n * sp_lgamma(r));
}

static void *dg_worker (void *arg) {

  int ti = ((worker_t *) arg)->i, nt = ((worker_t *) arg)->n;
  const dg_t *s = &DG;
  int n = s->n, p = s->p;

  double *w    = s->work + (size_t) ti * s->wsz;
  double *y    = w;
  double *mu   = y   + n;
  double *yk   = mu  + n;
  double *ok   = yk  + n;
  double *yg   = ok  + n;
  double *beta = yg  + n;
  double *rw   = beta + p + 1;                 // n * p + n
  double *gw   = rw + (size_t) n * p + n;
  char   *keep = (char *) (gw + egl_work_doubles(n, p > 1 ? p : 1) + 8);

  int lim = (s->pass == DG_PASS_AVE || s->pass == DG_PASS_LRT) ? s->G : s->Gs;
  for (int q = ti; q < lim; q += nt) {
    int g = (lim == s->G) ? q : s->sel[q];
    da_table_column(s->tab, g, y);

    if (s->pass == DG_PASS_AVE) {
      s->ave[g] = egl_ave_log_cpm(y, n, s->L, 2, s->phi);
      continue;
    }

    if (s->pass == DG_PASS_ZERO) {
      egl_fit(s->des, y, s->off, 0.05, NULL, mu, gw);
      for (int i = 0; i < n; i++) s->zm[(size_t) q * n + i] = (y[i] < DG_ZERO && mu[i] < DG_ZERO);
      continue;
    }

    if (s->pass == DG_PASS_GRID) {
      double *l = s->l0 + (size_t) q * DG_NGRID;
      if (s->grp) {
        const double *ps = s->pseudo + (size_t) q * n;
        for (int k = 0; k < DG_NGRID; k++) {
          double ph = s->grid[k], r = 1 / ph;
          long double t = 0;
          for (int j = 0; j < s->ng; j++) {
            int m = 0;
            for (int i = 0; i < n; i++) if (s->grp[i] == j) yg[m++] = ps[i];
            t += dg_condll(yg, m, r);
          }
          l[k] = (double) t;
        }
      }
      else {
        const egl_design_t *d = (s->dz[q] < 0) ? s->des : &s->dd[s->dz[q]];
        const double *yy = y, *oo = s->off;
        if (s->dz[q] >= 0) {
          int m = 0;
          for (int i = 0; i < n; i++) if (!s->zmask[(size_t) q * n + i]) { yk[m] = y[i]; ok[m] = s->off[i]; m++; }
          yy = yk; oo = ok;
        }
        // From the largest dispersion down, each fit warm-started from the
        // last (the first from the null model).
        for (int j = 0; j < d->p; j++) beta[j] = R_NaN;
        for (int k = DG_NGRID - 1; k >= 0; k--) l[k] = egl_apl_from(d, yy, oo, s->grid[k], beta, gw);
      }
      continue;
    }

    if (s->pass == DG_PASS_DEV) {
      const egl_design_t *d = s->grp ? s->gdes : s->des;
      double ph = s->phis[g];
      egl_fit(d, y, s->off, ph, NULL, mu, gw);
      long double dv = 0;
      for (int i = 0; i < n; i++) {
        dv += dg_unit_dev(y[i], mu[i], ph);
        keep[i] = !(y[i] < DG_ZERO && mu[i] < DG_ZERO);
      }
      s->dev[q] = (double) dv;
      int nk, rk = dg_reduce(d->X, n, d->p, keep, NULL, &nk, rw);
      s->dfa[q] = nk - rk;
      continue;
    }

    // DG_PASS_LRT: the full and reduced deviances, the coefficients with
    // prior counts.
    double ph = s->phis[g];
    egl_fit(s->des, y, s->off, ph, NULL, mu, gw);
    long double dv = 0;
    for (int i = 0; i < n; i++) dv += dg_unit_dev(y[i], mu[i], ph);
    s->dev[g] = (double) dv;
    for (int k = 0; k < s->K; k++) {
      egl_fit(&s->red[k], y, s->off, ph, NULL, yk, gw);
      long double t = 0;
      for (int i = 0; i < n; i++) t += dg_unit_dev(y[i], yk[i], ph);
      s->lr[g + (size_t) s->G * k] = (double) (t - dv);
    }
    long double ml = 0;
    for (int i = 0; i < n; i++) ml += s->L[i];
    double mL = (double) (ml / n);
    for (int i = 0; i < n; i++) {
      double pc = 0.125 * s->L[i] / mL;
      yk[i] = y[i] + pc;
      ok[i] = log(s->L[i] + 2 * pc);
    }
    egl_fit(s->des, yk, ok, ph, beta, mu, gw);
    for (int j = 0; j < p; j++) s->coef[g + (size_t) s->G * j] = beta[j];
  }
  return NULL;
}

static void dg_run (dg_t *s, int n_thr, int pass) {
  s->pass = pass;
  int lim = (pass == DG_PASS_AVE || pass == DG_PASS_LRT) ? s->G : s->Gs;
  double per = (pass == DG_PASS_AVE) ? 20 : (pass == DG_PASS_GRID) ? 21 * (s->p + 4) * (s->p + 4) * 4 :
               (s->p + 4) * (s->p + 4) * (s->K + 2);
  run_parallel(dg_worker, threads_for(n_thr, (double) lim * s->n * per, 1e6), lim < 100 ? 100 : lim);
}



//======================================================
// Pseudo-counts (equalizeLibSizes(), step 9) of the sel
// features, by group, at dispersion phi (one value, or
// per kept feature with phis), clipped at 0 or not.
// out: Gs x n. Main thread (Rmath).
//======================================================
static void dg_pseudo (dg_t *s, double phi, const double *phis, int clip, double *out) {
  int n = s->n;
  double *y  = (double *) R_alloc((size_t) n, sizeof(double));
  double *yg = (double *) R_alloc((size_t) n, sizeof(double));
  double *og = (double *) R_alloc((size_t) n, sizeof(double));
  double *mu = (double *) R_alloc((size_t) n, sizeof(double));
  double *gw = (double *) R_alloc(egl_work_doubles(n, 1) + 8, sizeof(double));
  double *one = (double *) R_alloc((size_t) n, sizeof(double));
  for (int i = 0; i < n; i++) one[i] = 1;
  long double ll = 0;
  for (int i = 0; i < n; i++) ll += log(s->L[i]);
  double Lbar = exp((double) (ll / n));

  // One design of ones per group size.
  egl_design_t *d1 = (egl_design_t *) R_alloc((size_t) n + 1, sizeof(egl_design_t));
  char *have = (char *) R_alloc((size_t) n + 1, sizeof(char));
  memset(have, 0, (size_t) n + 1);

  for (int q = 0; q < s->Gs; q++) {
    int g = s->sel[q];
    double ph = phis ? phis[g] : phi;
    da_table_column(s->tab, g, y);
    for (int j = 0; j < s->ng; j++) {
      int m = 0;
      for (int i = 0; i < n; i++) if (s->grp[i] == j) { yg[m] = y[i]; og[m] = s->off[i]; m++; }
      if (!have[m]) { egl_design_init(&d1[m], one, m, 1); have[m] = 1; }
      double b;
      egl_fit(&d1[m], yg, og, ph, &b, mu, gw);
      double lam = exp(b);
      for (int i = 0; i < n; i++) if (s->grp[i] == j) {
        double v = dg_q2q(y[i], lam * s->L[i], lam * Lbar, ph);
        out[(size_t) q * n + i] = (clip && v < 0) ? 0 : v;
      }
    }
  }
}


// The classic conditional ML dispersion (estimateCommonDisp()): optimize
// over delta, the summed conditional log-likelihood of the pseudo-counts.
typedef struct { const dg_t *s; const double *ps; double *yg; } dg_cml_t;

static double dg_cml_obj (double delta, void *ctx) {
  const dg_cml_t *c = ctx;
  const dg_t *s = c->s;
  int n = s->n;
  double r = (1 - delta) / delta;
  long double t = 0;
  for (int q = 0; q < s->Gs; q++)
    for (int j = 0; j < s->ng; j++) {
      int m = 0;
      for (int i = 0; i < n; i++) if (s->grp[i] == j) c->yg[m++] = c->ps[(size_t) q * n + i];
      t += dg_condll(c->yg, m, r);
    }
  return -(double) t;
}



//======================================================
// exactTest() for one feature (step 11): y1 (n1), y2
// (n2) pseudo-counts, dispersion phi.
//======================================================
static double dg_exact_p (const double *y1, int n1, const double *y2, int n2, double phi) {
  long double u1 = 0, u2 = 0;
  for (int i = 0; i < n1; i++) u1 += y1[i];
  for (int i = 0; i < n2; i++) u2 += y2[i];
  double s1u = (double) u1, s2u = (double) u2;

  if (s1u > 900 && s2u > 900) {
    double su = s1u + s2u, m = su / (n1 + n2);
    double a = n1 * m / (1 + phi * m), b = n2 * m / (1 + phi * m);
    double lo = pbeta((s1u + 0.5) / su, a, b, 1, 0);
    double hi = pbeta((s1u - 0.5) / su, a, b, 0, 0);
    double p = 2 * fmin(lo, hi);
    return p < 1 ? p : 1;
  }

  double s1 = nearbyint(s1u), s2 = nearbyint(s2u);
  if (s1 < 0) s1 = 0;                                   // # nocov
  if (s2 < 0) s2 = 0;                                   // # nocov
  double S = s1 + s2;
  if (S == 0) return 1;
  double r = 1 / phi, al = n1 * r, be = n2 * r;

  // Beta-binomial(S, al, be) at s1; the tails by the ratio recurrence
  // outward from s1.
  double lp0 = sp_lgamma(s1 + al) - sp_lgamma(al) - sp_lgamma(s1 + 1)
             + sp_lgamma(s2 + be) - sp_lgamma(be) - sp_lgamma(s2 + 1)
             - (sp_lgamma(S + al + be) - sp_lgamma(al + be) - sp_lgamma(S + 1));
  double p0 = exp(lp0);
  long double lo = p0, hi = p0;
  double t = p0;
  for (double k = s1; k > 0; k--) {                    // k -> k - 1
    t *= (k / (k - 1 + al)) * ((S - k + be) / (S - k + 1));
    lo += t;
    if (t < 1e-18 * (double) lo) break;
  }
  t = p0;
  for (double k = s1; k < S; k++) {                    // k -> k + 1
    t *= ((k + al) / (k + 1)) * ((S - k) / (S - k - 1 + be));
    hi += t;
    if (t < 1e-18 * (double) hi) break;
  }
  double p = 2 * fmin((double) lo, (double) hi);
  return p < 1 ? p : 1;
}



//======================================================
// C_edger_disp(counts, margin, norm, X, Xred, group,
// pair, filter, cpus): estimateDisp() and then glmLRT()
// (group NULL) or exactTest() (group: 0-based integer
// per sample; pair: the two groups compared, 0-based).
// Returns list(keep (D), lib_size, norm_factors (n),
// ave_log_cpm (G, at the common dispersion), common,
// trended, tagwise (G), prior_df, prior_n, span, n_used,
// and for glmLRT(): lr (G x K), coef (G x p), deviance
// (G); for exactTest(): p_value, log_fc (G)).
//======================================================
SEXP C_edger_disp(
    SEXP sexp_counts, SEXP sexp_margin, SEXP sexp_norm, SEXP sexp_X,
    SEXP sexp_Xred, SEXP sexp_group, SEXP sexp_pair, SEXP sexp_filter,
    SEXP sexp_n_threads ) {

  int norm   = asInteger(sexp_norm);
  int filter = asLogical(sexp_filter);
  int n_thr  = asInteger(sexp_n_threads);
  if (n_thr < 1) n_thr = 1;
  int classic = !isNull(sexp_group);

  SEXP dims = getAttrib(sexp_X, R_DimSymbol);
  int n_X = INTEGER(dims)[0], p = INTEGER(dims)[1];

  lim_prep_t pp;
  lim_prepare(sexp_counts, sexp_margin, norm, REAL(sexp_X), p, filter, n_thr, &pp);
  int n = pp.n, D = pp.D, G = pp.G;
  if (n_X != n) error("The design must have one row per sample.");  // # nocov

  egl_design_t des;
  egl_design_init(&des, REAL(sexp_X), n, p);
  int K = classic ? 0 : LENGTH(sexp_Xred);
  egl_design_t *red = (egl_design_t *) R_alloc((size_t) K + 1, sizeof(egl_design_t));
  for (int k = 0; k < K; k++) {
    SEXP Xk = VECTOR_ELT(sexp_Xred, k);
    egl_design_init(&red[k], REAL(Xk), n, INTEGER(getAttrib(Xk, R_DimSymbol))[1]);
  }

  double *off = (double *) R_alloc((size_t) n, sizeof(double));
  for (int i = 0; i < n; i++) off[i] = log(pp.L[i]);

  const char *nms[] = {
    "keep", "lib_size", "norm_factors", "ave_log_cpm", "common", "trended",
    "tagwise", "prior_df", "prior_n", "span", "n_used", "lr", "coef",
    "deviance", "p_value", "log_fc", "used", "sq_var", "sq_df", "" };
  SEXP result = PROTECT(mkNamed(VECSXP, nms));
  SEXP s_keep = allocVector(LGLSXP, D);  SET_VECTOR_ELT(result, 0, s_keep);
  SEXP s_L    = allocVector(REALSXP, n); SET_VECTOR_ELT(result, 1, s_L);
  SEXP s_nf   = allocVector(REALSXP, n); SET_VECTOR_ELT(result, 2, s_nf);
  SEXP s_ave  = allocVector(REALSXP, G); SET_VECTOR_ELT(result, 3, s_ave);
  SEXP s_tr   = allocVector(REALSXP, G); SET_VECTOR_ELT(result, 5, s_tr);
  SEXP s_tag  = allocVector(REALSXP, G); SET_VECTOR_ELT(result, 6, s_tag);
  for (int f = 0; f < D; f++) LOGICAL(s_keep)[f] = pp.keep[f];
  memcpy(REAL(s_L),  pp.L,  (size_t) n * sizeof(double));
  memcpy(REAL(s_nf), pp.nf, (size_t) n * sizeof(double));

  dg_t *s = &DG;
  memset(s, 0, sizeof(dg_t));
  s->tab = &pp.tab; s->n = n; s->G = G; s->p = p; s->X = REAL(sexp_X);
  s->des = &des; s->K = K; s->red = red; s->off = off; s->L = pp.L;
  for (int k = 0; k < DG_NGRID; k++) s->grid[k] = 0.1 * pow(2.0, k - 10);
  s->wsz  = 6 * (size_t) n + (size_t) p + 1 + (size_t) n * p + n + egl_work_doubles(n, p > 1 ? p : 1) + 8 + n / 8 + 2;
  s->work = (double *) R_alloc((size_t) n_thr * s->wsz, sizeof(double));
  s->ave  = REAL(s_ave);

  // The ~ group design (classic).
  int *grp = NULL, ng = 0;
  egl_design_t gdes;
  if (classic) {
    grp = INTEGER(sexp_group);
    for (int i = 0; i < n; i++) if (grp[i] + 1 > ng) ng = grp[i] + 1;
    double *Xg = (double *) R_alloc((size_t) n * ng, sizeof(double));
    for (int j = 0; j < ng; j++)
      for (int i = 0; i < n; i++) Xg[i + (size_t) n * j] = (j == 0) ? 1 : (grp[i] == j);
    egl_design_init(&gdes, Xg, n, ng);
    s->grp = grp; s->ng = ng; s->gdes = &gdes;
  }
  int pdf = classic ? ng : p;


  //--------------------------------------------------------
  // The features used: at least 5 counts.
  //--------------------------------------------------------
  int *sel = (int *) R_alloc((size_t) G + 1, sizeof(int));
  int Gs = 0;
  {
    double *y = (double *) R_alloc((size_t) n, sizeof(double));
    for (int g = 0; g < G; g++) {
      da_table_column(&pp.tab, g, y);
      long double t = 0;
      for (int i = 0; i < n; i++) t += y[i];
      if ((double) t >= 5) sel[Gs++] = g;
    }
  }
  if (Gs == 0)
    error("Too few counts to estimate the dispersions: no feature has 5 or more.");
  s->sel = sel; s->Gs = Gs;
  s->l0  = (double *) R_alloc((size_t) Gs * DG_NGRID, sizeof(double));


  //--------------------------------------------------------
  // The grid's log-likelihoods.
  //--------------------------------------------------------
  if (classic) {
    double *ps = (double *) R_alloc((size_t) Gs * n, sizeof(double));
    dg_pseudo(s, 0.01, NULL, 1, ps);
    double *yg = (double *) R_alloc((size_t) n, sizeof(double));
    dg_cml_t c = { s, ps, yg };
    double dl = eb_fmin(dg_cml_obj, &c, 1e-4, 100.0 / 101, 1e-6);
    double ph1 = dl / (1 - dl);
    dg_pseudo(s, ph1, NULL, 1, ps);
    s->pseudo = ps;
  }
  else {
    // The observations fitted at zero, and the designs without them.
    s->zm = (char *) R_alloc((size_t) Gs * n + 1, sizeof(char));
    dg_run(s, n_thr, DG_PASS_ZERO);
    int *dz = (int *) R_alloc((size_t) Gs + 1, sizeof(int));
    egl_design_t *dd = (egl_design_t *) R_alloc((size_t) Gs + 1, sizeof(egl_design_t));
    int nd = 0;
    // Distinct masks: sorted by mask, each new mask a design.
    dg_pt_t *ord = (dg_pt_t *) R_alloc((size_t) Gs + 1, sizeof(dg_pt_t));
    int nz = 0;
    for (int q = 0; q < Gs; q++) {
      dz[q] = -1;
      int any = 0;
      for (int i = 0; i < n; i++) any |= s->zm[(size_t) q * n + i];
      if (any) { ord[nz].x = 0; ord[nz].i = q; nz++; }
    }
    double *rw = (double *) R_alloc((size_t) n * p + n + 1, sizeof(double));
    int *rep = (int *) R_alloc((size_t) Gs + 1, sizeof(int));   // a feature with each design's mask
    for (int a = 0; a < nz; a++) {
      int q = ord[a].i, found = -1;
      for (int b = 0; b < nd && found < 0; b++)
        if (!memcmp(s->zm + (size_t) q * n, s->zm + (size_t) rep[b] * n, (size_t) n)) found = b;
      if (found < 0 && nd < 4096) {
        char *keep = (char *) R_alloc((size_t) n, sizeof(char));
        for (int i = 0; i < n; i++) keep[i] = !s->zm[(size_t) q * n + i];
        double *Xr = (double *) R_alloc((size_t) n * p + 1, sizeof(double));
        int nk, rk = dg_reduce(REAL(sexp_X), n, p, keep, Xr, &nk, rw);
        egl_design_init(&dd[nd], Xr, nk, rk);
        rep[nd] = q; found = nd++;
      }
      if (found < 0) {                                  // # nocov start
        // Very many masks: the remaining features keep every observation.
        memset(s->zm + (size_t) q * n, 0, (size_t) n);
        continue;
      }                                                 // # nocov end
      dz[q] = found;
    }
    s->dz = dz; s->dd = dd; s->zmask = s->zm;
  }
  dg_run(s, n_thr, DG_PASS_GRID);


  //--------------------------------------------------------
  // The common dispersion, AveLogCPM, the trend.
  //--------------------------------------------------------
  double th[DG_NGRID], tot[DG_NGRID], mw[3 * DG_NGRID];
  for (int k = 0; k < DG_NGRID; k++) {
    th[k] = k - 10;
    long double t = 0;
    for (int q = 0; q < Gs; q++) t += s->l0[(size_t) q * DG_NGRID + k];
    tot[k] = (double) t;
  }
  double common = 0.1 * pow(2.0, dg_maxinterp(DG_NGRID, th, tot, mw));
  SET_VECTOR_ELT(result, 4, ScalarReal(common));

  s->phi = common;
  dg_run(s, n_thr, DG_PASS_AVE);

  double span = 0.3 + 0.7 * pow(50.0 / Gs, 1.0 / 3);
  if (span > 1) span = 1;
  double *xs = (double *) R_alloc((size_t) Gs, sizeof(double));
  for (int q = 0; q < Gs; q++) xs[q] = s->ave[sel[q]];
  double *m0 = (double *) R_alloc((size_t) Gs * DG_NGRID, sizeof(double));
  dg_locfit0(Gs, xs, DG_NGRID, s->l0, span, m0);

  double *trend = REAL(s_tr), *tag = REAL(s_tag);
  for (int q = 0; q < Gs; q++)
    trend[sel[q]] = 0.1 * pow(2.0, dg_maxinterp(DG_NGRID, th, m0 + (size_t) q * DG_NGRID, mw));
  // The features not used: the trend at the used feature with the
  // smallest AveLogCPM (first if tied).
  int qmin = 0;
  for (int q = 1; q < Gs; q++) if (xs[q] < xs[qmin]) qmin = q;
  {
    char *used = (char *) R_alloc((size_t) G + 1, sizeof(char));
    memset(used, 0, (size_t) G + 1);
    for (int q = 0; q < Gs; q++) used[sel[q]] = 1;
    for (int g = 0; g < G; g++) if (!used[g]) trend[g] = trend[sel[qmin]];
  }


  //--------------------------------------------------------
  // The prior df (squeezeVar()), the tagwise dispersions.
  //--------------------------------------------------------
  s->phis = trend;
  s->dev  = (double *) R_alloc((size_t) Gs + 1, sizeof(double));
  s->dfa  = (double *) R_alloc((size_t) Gs + 1, sizeof(double));
  dg_run(s, n_thr, DG_PASS_DEV);
  double *v = (double *) R_alloc((size_t) Gs + 1, sizeof(double));
  double *vp = (double *) R_alloc((size_t) Gs + 1, sizeof(double));
  double *s0 = (double *) R_alloc((size_t) Gs + 1, sizeof(double));
  int equal = 1;
  for (int q = 0; q < Gs; q++) {
    v[q] = s->dev[q] / s->dfa[q];
    if (s->dfa[q] != s->dfa[0]) equal = 0;
  }
  double d0;
  eb_squeeze_var(Gs, v, s->dfa, xs, equal ? EB_FIT_LEGACY : EB_FIT_UNEQUAL_DF1, vp, s0, &d0);
  {
    SEXP s_used = allocVector(LGLSXP, G);   SET_VECTOR_ELT(result, 16, s_used);
    SEXP s_sv   = allocVector(REALSXP, Gs); SET_VECTOR_ELT(result, 17, s_sv);
    SEXP s_sd   = allocVector(REALSXP, Gs); SET_VECTOR_ELT(result, 18, s_sd);
    for (int g = 0; g < G; g++) LOGICAL(s_used)[g] = 0;
    for (int q = 0; q < Gs; q++) { LOGICAL(s_used)[sel[q]] = 1; REAL(s_sv)[q] = v[q]; REAL(s_sd)[q] = s->dfa[q]; }
  }
  double prior_n = d0 / (n - pdf);
  SET_VECTOR_ELT(result, 7, ScalarReal(d0));
  SET_VECTOR_ELT(result, 8, ScalarReal(prior_n));
  SET_VECTOR_ELT(result, 9, ScalarReal(span));
  SET_VECTOR_ELT(result, 10, ScalarInteger(Gs));

  memcpy(tag, trend, (size_t) G * sizeof(double));
  if (R_FINITE(prior_n)) {
    double row[DG_NGRID];
    for (int q = 0; q < Gs; q++) {
      for (int k = 0; k < DG_NGRID; k++)
        row[k] = s->l0[(size_t) q * DG_NGRID + k] + prior_n * m0[(size_t) q * DG_NGRID + k];
      tag[sel[q]] = 0.1 * pow(2.0, dg_maxinterp(DG_NGRID, th, row, mw));
    }
  }


  //--------------------------------------------------------
  // glmLRT() or exactTest().
  //--------------------------------------------------------
  s->phis = tag;
  if (!classic) {
    SEXP s_lr   = allocMatrix(REALSXP, G, K); SET_VECTOR_ELT(result, 11, s_lr);
    SEXP s_coef = allocMatrix(REALSXP, G, p); SET_VECTOR_ELT(result, 12, s_coef);
    SEXP s_dev  = allocVector(REALSXP, G);    SET_VECTOR_ELT(result, 13, s_dev);
    s->lr = REAL(s_lr); s->coef = REAL(s_coef); s->dev = REAL(s_dev);
    dg_run(s, n_thr, DG_PASS_LRT);
  }
  else {
    int a = INTEGER(sexp_pair)[0], b = INTEGER(sexp_pair)[1];
    SEXP s_p  = allocVector(REALSXP, G); SET_VECTOR_ELT(result, 14, s_p);
    SEXP s_fc = allocVector(REALSXP, G); SET_VECTOR_ELT(result, 15, s_fc);

    // The pair's samples.
    int n1 = 0, n2 = 0;
    int *i1 = (int *) R_alloc((size_t) n, sizeof(int));
    int *i2 = (int *) R_alloc((size_t) n, sizeof(int));
    for (int i = 0; i < n; i++) { if (grp[i] == a) i1[n1++] = i; else if (grp[i] == b) i2[n2++] = i; }
    int np = n1 + n2;
    double *Lp = (double *) R_alloc((size_t) np, sizeof(double));
    for (int i = 0; i < n1; i++) Lp[i] = pp.L[i1[i]];
    for (int i = 0; i < n2; i++) Lp[n1 + i] = pp.L[i2[i]];
    long double ll = 0, sl = 0;
    for (int i = 0; i < np; i++) { ll += log(Lp[i]); sl += Lp[i]; }
    double Lbar = exp((double) (ll / np)), mL = (double) (sl / np);

    double *one = (double *) R_alloc((size_t) np, sizeof(double));
    for (int i = 0; i < np; i++) one[i] = 1;
    egl_design_t dp, d1, d2;
    egl_design_init(&dp, one, np, 1);
    egl_design_init(&d1, one, n1, 1);
    egl_design_init(&d2, one, n2, 1);
    double *y  = (double *) R_alloc((size_t) n, sizeof(double));
    double *yp = (double *) R_alloc((size_t) np, sizeof(double));
    double *op = (double *) R_alloc((size_t) np, sizeof(double));
    double *ya = (double *) R_alloc((size_t) np, sizeof(double));
    double *oa = (double *) R_alloc((size_t) np, sizeof(double));
    double *mu = (double *) R_alloc((size_t) np, sizeof(double));
    double *ps = (double *) R_alloc((size_t) np, sizeof(double));
    double *gw = (double *) R_alloc(egl_work_doubles(np, 1) + 8, sizeof(double));
    for (int g = 0; g < G; g++) {
      double ph = tag[g];
      da_table_column(&pp.tab, g, y);
      for (int i = 0; i < n1; i++) yp[i] = y[i1[i]];
      for (int i = 0; i < n2; i++) yp[n1 + i] = y[i2[i]];
      for (int i = 0; i < np; i++) op[i] = log(Lp[i]);

      // The pseudo-counts at the pair's common mean (not clipped).
      double bb;
      egl_fit(&dp, yp, op, ph, &bb, mu, gw);
      double lam = exp(bb);
      for (int i = 0; i < np; i++) ps[i] = dg_q2q(yp[i], lam * Lp[i], lam * Lbar, ph);
      REAL(s_p)[g] = dg_exact_p(ps, n1, ps + n1, n2, ph);

      // logFC with prior counts.
      double b1, b2;
      for (int i = 0; i < np; i++) {
        double pc = 0.125 * Lp[i] / mL;
        ya[i] = yp[i] + pc; oa[i] = log(Lp[i] + 2 * pc);
      }
      egl_fit(&d1, ya, oa, ph, &b1, mu, gw);
      egl_fit(&d2, ya + n1, oa + n1, ph, &b2, mu, gw);
      REAL(s_fc)[g] = (b2 - b1) / M_LN2;
    }
  }

  UNPROTECT(1);
  return result;
}


// For the tests: dg_locfit0() of each column of Y (n x m) over x.
SEXP C_edger_locfit(SEXP sexp_x, SEXP sexp_Y, SEXP sexp_span) {
  int n = LENGTH(sexp_x), m = INTEGER(getAttrib(sexp_Y, R_DimSymbol))[1];
  double *Yr = (double *) R_alloc((size_t) n * m, sizeof(double));
  double *Fr = (double *) R_alloc((size_t) n * m, sizeof(double));
  for (int i = 0; i < n; i++) for (int j = 0; j < m; j++) Yr[(size_t) i * m + j] = REAL(sexp_Y)[i + (size_t) n * j];
  dg_locfit0(n, REAL(sexp_x), m, Yr, asReal(sexp_span), Fr);
  SEXP out = PROTECT(allocMatrix(REALSXP, n, m));
  for (int i = 0; i < n; i++) for (int j = 0; j < m; j++) REAL(out)[i + (size_t) n * j] = Fr[(size_t) i * m + j];
  UNPROTECT(1);
  return out;
}
