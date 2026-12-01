// Copyright (c) 2026 ecodive authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// Linear quantile regression (Koenker & Bassett 1978) by a simplex method
// on the vertices of the problem, with optional L1 penalties: minimize
//
//     sum_i  w+_i max(r_i, 0) + w-_i max(-r_i, 0),   r_i = y_i - x_i' b,
//
// over b (p coefficients). Ordinary quantile regression at level tau has
// w+ = tau and w- = 1 - tau for every observation; an L1 penalty
// lambda_j |b_j| is the pseudo-observation x = lambda_j e_j, y = 0 with
// w+ = w- = 1 (Koenker 2005, section 6.2; the lasso of Koenker & Mizera).
//
// Clean room: written from Koenker & Bassett (1978), Barrodale & Roberts
// (1974) and Koenker (2005, "Quantile Regression", chapter 6): a solution
// is attained at a vertex, where p observations (the basis h) are fitted
// exactly, b = X_h^-1 y_h. From a vertex, dropping basis observation m in
// direction s (+1 or -1) moves b along d = s X_h^-1 e_m; with g = sum over
// the other observations of psi_i(r_i) x_i (psi = w+ for r > 0, -w- for r
// < 0) and a = X_h^-T g, the objective's slope is -a_m + w-_k (s = +1) or
// a_m + w+_k (s = -1). The vertex is optimal when every slope is >= 0;
// otherwise the most negative one is followed, and the step is the
// minimum of the piecewise-linear objective along the edge (a weighted
// median of the breakpoints r_i / c_i, c_i = x_i' d): Barrodale and
// Roberts' step through several vertices at once. The observation at that
// breakpoint replaces the dropped one. quantreg (GPL) was run for its
// outputs only, never read.
//
// For continuous responses (ConQuR jitters its counts) the solution is
// unique with probability one and this finds it; where it is not unique,
// any optimal vertex may be returned.
//
// Every function may run in threads, given its own workspace.

#include "ecodive.h"


// LU decomposition with partial pivoting of the p x p A (column-major), in
// place; piv: p. Returns 0 if singular.
static int rqs_lu (double *A, int p, int *piv) {
  for (int c = 0; c < p; c++) {
    int r = c;
    double mx = fabs(A[c + (size_t) p * c]);
    for (int i = c + 1; i < p; i++) {
      double v = fabs(A[i + (size_t) p * c]);
      if (v > mx) { mx = v; r = i; }
    }
    piv[c] = r;
    if (!(mx > 0)) return 0;
    if (r != c)
      for (int j = 0; j < p; j++) {
        double t = A[c + (size_t) p * j];
        A[c + (size_t) p * j] = A[r + (size_t) p * j];
        A[r + (size_t) p * j] = t;
      }
    double d = A[c + (size_t) p * c];
    for (int i = c + 1; i < p; i++) {
      double f = (A[i + (size_t) p * c] /= d);
      if (f == 0) continue;
      for (int j = c + 1; j < p; j++) A[i + (size_t) p * j] -= f * A[c + (size_t) p * j];
    }
  }
  return 1;
}

// Solves A x = b (trans = 0) or A' x = b (trans = 1) with rqs_lu()'s
// factors, in place.
static void rqs_solve (const double *LU, int p, const int *piv, double *b, int trans) {
  if (!trans) {
    // The row swaps (whole rows, so all of them first), then L.
    for (int c = 0; c < p; c++)
      if (piv[c] != c) { double t = b[c]; b[c] = b[piv[c]]; b[piv[c]] = t; }
    for (int c = 0; c < p; c++)
      for (int i = c + 1; i < p; i++) b[i] -= LU[i + (size_t) p * c] * b[c];
    for (int i = p - 1; i >= 0; i--) {
      double s = b[i];
      for (int j = i + 1; j < p; j++) s -= LU[i + (size_t) p * j] * b[j];
      b[i] = s / LU[i + (size_t) p * i];
    }
  }
  else {
    for (int i = 0; i < p; i++) {
      double s = b[i];
      for (int j = 0; j < i; j++) s -= LU[j + (size_t) p * i] * b[j];
      b[i] = s / LU[i + (size_t) p * i];
    }
    for (int i = p - 1; i >= 0; i--) {
      double s = b[i];
      for (int j = i + 1; j < p; j++) s -= LU[j + (size_t) p * i] * b[j];
      b[i] = s;
    }
    for (int c = p - 1; c >= 0; c--)
      if (piv[c] != c) { double t = b[c]; b[c] = b[piv[c]]; b[piv[c]] = t; }
  }
}


size_t rqs_work_doubles (int N, int p) {
  return 5 * (size_t) N + 2 * (size_t) p * p + 8 * (size_t) p + 16;
}
size_t rqs_work_ints (int N, int p) {
  return 2 * (size_t) N + 4 * (size_t) p + 4;
}


// The row x_i of observation i: rows 0 .. n - 1 of X (n x p,
// column-major), then the penalty rows lam[j] e_j for the penalized j.
typedef struct {
  int n, p, N;
  const double *X, *y, *lam;
  const int *pen;      // the penalized columns, in order (N - n of them)
} rqs_prob_t;

static inline double rqs_x (const rqs_prob_t *P, int i, int j) {
  if (i < P->n) return P->X[i + (size_t) P->n * j];
  int k = P->pen[i - P->n];
  return (j == k) ? P->lam[k] : 0;
}
static inline double rqs_y (const rqs_prob_t *P, int i) {
  return (i < P->n) ? P->y[i] : 0;
}
static inline double rqs_xb (const rqs_prob_t *P, int i, const double *b) {
  if (i < P->n) {
    double s = 0;
    for (int j = 0; j < P->p; j++) s += P->X[i + (size_t) P->n * j] * b[j];
    return s;
  }
  int k = P->pen[i - P->n];
  return P->lam[k] * b[k];
}


// The step ends at the first breakpoint where the slope is no longer
// negative (within rounding).
#define RQS_STOP(s) ((s) >= -1e-10)

typedef struct { double t, w; int i; } rqs_bp_t;

static int rqs_cmp_bp (const void *a, const void *b) {
  double x = ((const rqs_bp_t *) a)->t, y = ((const rqs_bp_t *) b)->t;
  if (x < y) return -1;
  if (x > y) return 1;
  int i = ((const rqs_bp_t *) a)->i, j = ((const rqs_bp_t *) b)->i;
  return (i > j) - (i < j);
}


//------------------------------------------------------
// Quantile regression at one tau.
//
//   n, p     observations and coefficients (X: n x p, column-major).
//   X, y     the design and response.
//   tau      the quantile level; every observation's weights are tau and
//            1 - tau (wt: optional per-observation multipliers, or NULL).
//   lam      p penalties (NULL: none); lam[j] > 0 adds lam[j] |b_j|.
//   basis    p rows of the starting vertex (in), the solution's (out);
//            basis[0] < 0 to start from scratch.
//   b        p: the solution.
//   work, iwork   rqs_work_doubles(N, p), rqs_work_ints(N, p), N = n +
//            the number of penalized coefficients.
//
// Returns the number of simplex steps, or -1 (a singular design) or -2
// (no convergence in 50 N + 1000 steps).
//------------------------------------------------------
int rqs_fit (
    int n, int p, const double *X, const double *y, double tau,
    const double *wt, const double *lam, int *basis, double *b,
    double *work, int *iwork ) {

  int *pen  = iwork;              // p
  int *inb  = pen + p;            // N: position in the basis, or -1
  int *piv  = inb + n + p;        // p
  int npen  = 0;
  if (lam) for (int j = 0; j < p; j++) if (lam[j] > 0) pen[npen++] = j;
  int N = n + npen;

  rqs_prob_t P = { n, p, N, X, y, lam, pen };

  double  *r   = work;            // N: residuals
  double  *c   = r + N;           // N: x_i' d
  rqs_bp_t *bp = (rqs_bp_t *) (c + N);   // N breakpoints (3 N doubles)
  double  *LU  = c + 4 * (size_t) N;     // p x p
  double  *A   = LU + (size_t) p * p;    // p x p scratch
  double  *g   = A + (size_t) p * p;     // p
  double  *d   = g + p;                  // p
  double  *yb  = d + p;                  // p
  double  *R   = yb + p;                 // 2 p: directions of the first stage

  // Weights of observation i.
  #define WP(i) ((i) < n ? tau * (wt ? wt[i] : 1) : 1.0)
  #define WM(i) ((i) < n ? (1 - tau) * (wt ? wt[i] : 1) : 1.0)

  for (int i = 0; i < N; i++) inb[i] = -1;

  // A starting vertex: the given basis, or Barrodale and Roberts' first
  // stage from b = 0: p steps, each bringing in the coefficient (and
  // sign) of steepest descent, along the edge that keeps the rows fitted
  // so far fitted, to the minimum along it (where one more row is
  // fitted).
  int fresh = basis[0] < 0;
  for (int m = 0; m < p && !fresh; m++)
    if (basis[m] < 0 || basis[m] >= N || inb[basis[m]] >= 0) fresh = 1;
    else inb[basis[m]] = m;
  if (fresh) {
    int *S   = piv + p;       // p: the coefficients brought in, in order
    int *isS = S + p;         // p
    for (int i = 0; i < N; i++) { inb[i] = -1; r[i] = rqs_y(&P, i); }
    for (int j = 0; j < p; j++) { b[j] = 0; isS[j] = 0; }
    double *dd = R;           // p: the trial direction; R + p: the best one
    double *db = R + p;
    for (int m = 0; m < p; m++) {
      for (int a = 0; a < m; a++)
        for (int q = 0; q < m; q++) A[a + (size_t) m * q] = rqs_x(&P, basis[a], S[q]);
      if (m > 0 && !rqs_lu(A, m, piv)) return -1;   // # nocov
      double best = R_PosInf;
      int bj = -1;
      for (int j = 0; j < p; j++) {
        if (isS[j]) continue;
        for (int a = 0; a < m; a++) yb[a] = -rqs_x(&P, basis[a], j);
        if (m > 0) rqs_solve(A, m, piv, yb, 0);
        for (int q = 0; q < p; q++) dd[q] = 0;
        dd[j] = 1;
        for (int a = 0; a < m; a++) dd[S[a]] = yb[a];
        double sp = 0, zp = 0, zm = 0;   // sum psi c; one-sided terms of zero residuals
        for (int i = 0; i < N; i++) {
          if (inb[i] >= 0) continue;
          double ci = rqs_xb(&P, i, dd);
          if (ci == 0) continue;
          if (r[i] > 0) sp += WP(i) * ci;
          else if (r[i] < 0) sp -= WM(i) * ci;
          else {
            zp += fabs(ci) * (ci > 0 ? WM(i) : WP(i));
            zm += fabs(ci) * (ci < 0 ? WM(i) : WP(i));
          }
        }
        double s1 = -sp + zp, s2 = sp + zm;
        if (s1 < best) { best = s1; bj = j; for (int q = 0; q < p; q++) db[q] = dd[q]; }
        if (s2 < best) { best = s2; bj = j; for (int q = 0; q < p; q++) db[q] = -dd[q]; }
      }
      if (bj < 0) return -1;   // # nocov

      // The step along db: the breakpoint where the slope reaches 0.
      int nb = 0;
      for (int i = 0; i < N; i++) {
        if (inb[i] >= 0) continue;
        double ci = rqs_xb(&P, i, db);
        c[i] = ci;
        if (ci == 0) continue;
        if (r[i] == 0) { bp[nb].t = 0; bp[nb].w = 0; bp[nb].i = i; nb++; continue; }
        double t = r[i] / ci;
        if (t > 0) {
          bp[nb].t = t;
          bp[nb].w = fabs(ci) * (WP(i) + WM(i));
          bp[nb].i = i;
          nb++;
        }
      }
      if (nb == 0) return -1;   // # nocov: a zero column
      qsort(bp, (size_t) nb, sizeof(rqs_bp_t), rqs_cmp_bp);
      double slope = best;
      int q = 0;
      for (; q < nb - 1; q++) {
        slope += bp[q].w;
        if (RQS_STOP(slope)) break;
      }
      double t = bp[q].t;
      int enter = bp[q].i;
      for (int j = 0; j < p; j++) b[j] += t * db[j];
      for (int i = 0; i < N; i++) if (inb[i] < 0) r[i] -= t * c[i];
      r[enter] = 0;
      basis[m] = enter;
      inb[enter] = m;
      S[m] = bj;
      isS[bj] = 1;
    }
  }

  int max_steps = 50 * N + 1000;
  for (int step = 0; step <= max_steps; step++) {

    // The vertex: X_h b = y_h.
    for (int m = 0; m < p; m++) {
      yb[m] = rqs_y(&P, basis[m]);
      for (int j = 0; j < p; j++) LU[m + (size_t) p * j] = rqs_x(&P, basis[m], j);
    }
    if (!rqs_lu(LU, p, piv)) return -1;
    memcpy(b, yb, (size_t) p * sizeof(double));
    rqs_solve(LU, p, piv, b, 0);

    // Residuals and g.
    for (int j = 0; j < p; j++) g[j] = 0;
    for (int i = 0; i < N; i++) {
      if (inb[i] >= 0) { r[i] = 0; continue; }
      double ri = rqs_y(&P, i) - rqs_xb(&P, i, b);
      r[i] = ri;
      double ps = (ri > 0) ? WP(i) : (ri < 0) ? -WM(i) : 0;
      if (ps == 0) continue;
      if (i < n) for (int j = 0; j < p; j++) g[j] += ps * X[i + (size_t) n * j];
      else { int k = pen[i - n]; g[k] += ps * lam[k]; }
    }
    rqs_solve(LU, p, piv, g, 1);      // a = X_h^-T g

    // The steepest descent among the 2 p edges.
    int    bm = -1, bs = 0;
    double best = -1e-10;
    for (int m = 0; m < p; m++) {
      int k = basis[m];
      double dp = -g[m] + WM(k), dm = g[m] + WP(k);
      if (dp < best) { best = dp; bm = m; bs = 1; }
      if (dm < best) { best = dm; bm = m; bs = -1; }
    }
    if (bm < 0) return step;

    // Direction d = s X_h^-1 e_m, and c_i = x_i' d.
    for (int j = 0; j < p; j++) d[j] = 0;
    d[bm] = bs;
    rqs_solve(LU, p, piv, d, 0);
    // Rows already at zero residual (a degenerate vertex) leave zero at
    // once, adding one side's weight; the others add both sides' when
    // their residual changes sign. Directions this small relative to the
    // largest are rounding (they would make a near-singular basis).
    double cmax = 0;
    for (int i = 0; i < N; i++) {
      if (inb[i] >= 0) continue;
      c[i] = rqs_xb(&P, i, d);
      if (fabs(c[i]) > cmax) cmax = fabs(c[i]);
    }
    double ctol = 1e-12 * cmax;
    int nb = 0;
    for (int i = 0; i < N; i++) {
      if (inb[i] >= 0) continue;
      double ci = c[i];
      if (!(fabs(ci) > ctol)) continue;
      if (r[i] == 0) {
        bp[nb].t = 0;
        bp[nb].w = fabs(ci) * (ci > 0 ? WM(i) : WP(i));
        bp[nb].i = i;
        nb++;
        continue;
      }
      double t = r[i] / ci;
      if (t > 0) {
        bp[nb].t = t;
        bp[nb].w = fabs(ci) * (WP(i) + WM(i));
        bp[nb].i = i;
        nb++;
      }
    }

    // The step: the breakpoint where the slope becomes >= 0.
    qsort(bp, (size_t) nb, sizeof(rqs_bp_t), rqs_cmp_bp);
    double slope = best;
    int enter = -1;
    for (int q = 0; q < nb; q++) {
      slope += bp[q].w;
      if (RQS_STOP(slope)) { enter = bp[q].i; break; }
    }
    if (enter < 0) return -2;   // # nocov: unbounded (cannot happen with a full-rank design)

    int leave = basis[bm];
    inb[leave] = -1;
    inb[enter] = bm;
    basis[bm]  = enter;
  }
  #undef WP
  #undef WM
  return -2;   // # nocov
}


//======================================================
// R interface (for tests): coefficients at each tau
// (p x K), warm-started from the previous tau's vertex.
//======================================================
SEXP C_rq_simplex (SEXP sexp_X, SEXP sexp_y, SEXP sexp_taus, SEXP sexp_lam, SEXP sexp_warm) {
  int warm = asLogical(sexp_warm);
  int n = INTEGER(getAttrib(sexp_X, R_DimSymbol))[0];
  int p = INTEGER(getAttrib(sexp_X, R_DimSymbol))[1];
  int K = LENGTH(sexp_taus);
  const double *lam = isNull(sexp_lam) ? NULL : REAL(sexp_lam);
  int N = n + p;
  double *work  = (double *) R_alloc(rqs_work_doubles(N, p), sizeof(double));
  int    *iwork = (int *)    R_alloc(rqs_work_ints(N, p), sizeof(int));
  int    *basis = (int *)    R_alloc((size_t) p, sizeof(int));
  basis[0] = -1;
  SEXP res   = PROTECT(allocMatrix(REALSXP, p, K));
  SEXP steps = PROTECT(allocVector(INTSXP, K));
  for (int k = 0; k < K; k++) {
    if (!warm) basis[0] = -1;
    INTEGER(steps)[k] = rqs_fit(
      n, p, REAL(sexp_X), REAL(sexp_y), REAL(sexp_taus)[k], NULL, lam,
      basis, REAL(res) + (size_t) p * k, work, iwork );
  }
  setAttrib(res, install("steps"), steps);
  UNPROTECT(2);
  return res;
}
