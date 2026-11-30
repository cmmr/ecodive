// Copyright (c) 2026 ecodive authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// LOWESS: robust locally weighted regression of a scatterplot (Cleveland
// 1979, "Robust locally weighted regression and smoothing scatterplots",
// JASA 74:829-836; and the algorithm as Cleveland 1981 describes it,
// "LOWESS: a program for smoothing scatterplots by robust locally weighted
// regression", The American Statistician 35:54). Written from those papers
// and from the documentation (?lowess) and outputs of R's lowess(), whose
// code (GPL) was not read; the rules settled from outputs are in
// plans/deseq2.md.
//
// Shared by deseq2() (independent filtering) and, later, limma's voom and
// edgeR's trends (plans/edger.md).
//
// For each x_i (sorted), a straight line is fitted by weighted least
// squares to the k = max(min(floor(f n + 1e-7), n), 2) points nearest x_i
// (ties at the edge of the window broken towards the left), with tricube
// weights (1 - (d / h)^3)^3 of the distance d over the window's half
// width h (1 within 0.001 h, 0 beyond 0.999 h). Points within `delta` of
// the last fitted x are not fitted but interpolated linearly (points tied
// with it take its value). Then `iter` robustness steps reweight each
// point by the bisquare (1 - u^2)^2 of u = |residual| / (6 median
// |residual|).

#include "ecodive.h"


// The fitted value at xs from points nleft .. nright (0-based) and the
// points beyond nright tied with them, with robustness weights rw (or
// none). w (n) is scratch. Returns 0 when every weight is zero.
static int lowess_point (
    const double *x, const double *y, int n, double xs, double *ys,
    int nleft, int nright, double *w, int robust, const double *rw ) {

  double range = x[n - 1] - x[0];
  double h     = fmax(xs - x[nleft], x[nright] - xs);
  double h9    = 0.999 * h;
  double h1    = 0.001 * h;

  // The weights, out to the last point within h9 (beyond nright too,
  // for ties).
  double a = 0;
  int j = nleft, nrt;
  while (j < n) {
    w[j] = 0;
    double r = fabs(x[j] - xs);
    if (r <= h9) {
      if (r <= h1) w[j] = 1;
      else {
        double q = r / h;
        q = 1 - q * q * q;
        w[j] = q * q * q;
      }
      if (robust) w[j] *= rw[j];
      a += w[j];
    }
    else if (x[j] > xs) break;
    j++;
  }
  nrt = j - 1;

  if (a <= 0) return 0;

  for (j = nleft; j <= nrt; j++) w[j] /= a;

  // The weighted line, unless the window's points barely spread.
  if (h > 0) {
    a = 0;
    for (j = nleft; j <= nrt; j++) a += w[j] * x[j];
    double b = xs - a;
    double c = 0;
    for (j = nleft; j <= nrt; j++) c += w[j] * (x[j] - a) * (x[j] - a);
    if (sqrt(c) > 0.001 * range) {
      b /= c;
      for (j = nleft; j <= nrt; j++) w[j] *= b * (x[j] - a) + 1;
    }
  }

  double s = 0;
  for (j = nleft; j <= nrt; j++) s += w[j] * y[j];
  *ys = s;
  return 1;
}


static int cmp_dbl (const void *a, const void *b) {
  double u = *(const double *) a, v = *(const double *) b;
  return (u > v) - (u < v);
}


//======================================================
// lowess(x, y, n, f, iter, delta): x sorted increasing.
// Writes the smoothed values to ys (n). rw (n), res (n)
// and work (2 n) are scratch: on return rw holds the
// robustness weights and res the residuals y - ys.
//======================================================
void lowess (
    const double *x, const double *y, int n, double f, int iter, double delta,
    double *ys, double *rw, double *res, double *work ) {

  if (n < 2) { if (n == 1) ys[0] = y[0]; return; }

  int ns = (int) (f * n + 1e-7);
  if (ns > n) ns = n;
  if (ns < 2) ns = 2;

  for (int it = 0; it <= iter; it++) {

    int nleft = 0, nright = ns - 1, last = -1, i = 0;

    for (;;) {

      // Slide the window while it gets closer to x_i.
      while (nright < n - 1) {
        double d1 = x[i] - x[nleft];
        double d2 = x[nright + 1] - x[i];
        if (d1 <= d2) break;
        nleft++;
        nright++;
      }

      if (!lowess_point(x, y, n, x[i], ys + i, nleft, nright, work, it > 0, rw))
        ys[i] = y[i];

      // Interpolate the points skipped since the last fit.
      if (last < i - 1) {
        double denom = x[i] - x[last];
        for (int j = last + 1; j < i; j++) {
          double alpha = (x[j] - x[last]) / denom;
          ys[j] = alpha * ys[i] + (1 - alpha) * ys[last];
        }
      }

      // The next point to fit: the last within delta of x_i
      // (the points tied with x_i take its value).
      last = i;
      double cut = x[last] + delta;
      for (i = last + 1; i < n; i++) {
        if (x[i] > cut) break;
        if (x[i] == x[last]) { ys[i] = ys[last]; last = i; }
      }
      i = i - 1 > last + 1 ? i - 1 : last + 1;
      if (last >= n - 1) break;
    }

    for (i = 0; i < n; i++) res[i] = y[i] - ys[i];

    if (it >= iter) break;

    // Robustness weights from 6 median |residual|.
    double sc = 0;
    for (i = 0; i < n; i++) { rw[i] = fabs(res[i]); sc += rw[i]; }
    sc /= n;
    memcpy(work + n, rw, (size_t) n * sizeof(double));
    qsort(work + n, (size_t) n, sizeof(double), cmp_dbl);
    int m1 = n / 2;
    double cmad = (n % 2) ? 6 * work[n + m1]
                          : 3 * (work[n + m1 - 1] + work[n + m1]);

    if (cmad < 1e-7 * sc) break;

    double c9 = 0.999 * cmad, c1 = 0.001 * cmad;
    for (i = 0; i < n; i++) {
      double r = fabs(res[i]);
      if (r <= c1)      rw[i] = 1;
      else if (r <= c9) { double u = r / cmad; u = 1 - u * u; rw[i] = u * u; }
      else              rw[i] = 0;
    }
  }
}


// R entry, for the tests: lowess() of x (sorted) and y.
SEXP C_lowess (SEXP sexp_x, SEXP sexp_y, SEXP sexp_f, SEXP sexp_iter, SEXP sexp_delta) {
  int n = length(sexp_x);
  SEXP ys = PROTECT(allocVector(REALSXP, n));
  double *buf = (double *) R_alloc((size_t) 4 * n + 1, sizeof(double));
  lowess(REAL(sexp_x), REAL(sexp_y), n, asReal(sexp_f), asInteger(sexp_iter),
         asReal(sexp_delta), REAL(ys), buf, buf + n, buf + 2 * (size_t) n);
  UNPROTECT(1);
  return ys;
}
