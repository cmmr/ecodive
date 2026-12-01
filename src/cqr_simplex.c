// Copyright (c) 2026 ecodive authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// Composite quantile regression with an L1 penalty (Zou & Yuan 2008): over
// intercepts b_1 .. b_K and slopes beta (p), minimize
//
//     sum_k sum_i rho_tau_k(W_i - b_k - z_i' beta) + lambda sum_j |beta_j|,
//
// exactly, as the linear program it is, by the simplex method on vertices
// of rqs_fit() (src/rq_simplex.c; Koenker 2005, chapter 6), with its
// structure used: the rows are (k, i) and the p penalty rows; a vertex
// fits K + p of them exactly, at least one per k (the "primary" row of k
// gives b_k = W_i - z_i' beta), and the p others ("extra" rows: a second
// row (k, i') of some k, or a penalty row) fix beta through a p x p system
// (z_i' - z_prim(k))' beta = W_i' - W_prim(k), or beta_j = 0. Every solve
// with the (K + p) x (K + p) basis is then O(K p + p^3), and each step
// O(K n): residuals e_i - b_k, directions d_bk + z_i' d_beta, and the
// weighted median of the breakpoints by selection.
//
// Clean room: written from Zou & Yuan (2008) and Koenker (2005). ConQuR
// calls cqrReg's cqr.fit.lasso(method = "cd") (GPL), a coordinate-descent
// approximation; that package was run for its outputs only.
//
// Thread-safe given its own workspace.

#include "ecodive.h"


typedef struct { double t, w; int r; } cqr_bp_t;


// LU with partial pivoting and solves (as rq_simplex.c's).
static int cqr_lu (double *A, int p, int *piv) {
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

static void cqr_solve (const double *LU, int p, const int *piv, double *b, int trans) {
  if (!trans) {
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


// The breakpoint where the slope, starting at s0 < 0 and rising by w at
// each breakpoint in order of (t, r), first reaches >= -1e-10: by
// weighted quickselect (expected O(N)). Reorders bp. Returns its index.
static inline int cqr_lt (const cqr_bp_t *a, const cqr_bp_t *b) {
  return a->t < b->t || (a->t == b->t && a->r < b->r);
}
static int cqr_cmp (const void *a, const void *b) {
  return cqr_lt((const cqr_bp_t *) b, (const cqr_bp_t *) a) - cqr_lt((const cqr_bp_t *) a, (const cqr_bp_t *) b);
}
static int cqr_wsel (cqr_bp_t *bp, int N, double s0) {
  int lo = 0, hi = N - 1;
  double s = s0;
  while (lo < hi) {
    // Median of three as the pivot.
    int mid = lo + (hi - lo) / 2;
    cqr_bp_t a = bp[lo], b = bp[mid], c = bp[hi], pv;
    if (cqr_lt(&a, &b)) pv = cqr_lt(&b, &c) ? b : (cqr_lt(&a, &c) ? c : a);
    else                pv = cqr_lt(&a, &c) ? a : (cqr_lt(&b, &c) ? c : b);
    // Partition: < pv to the left, then pv, then > pv.
    int i = lo, j = hi;
    while (i <= j) {
      while (cqr_lt(&bp[i], &pv)) i++;
      while (cqr_lt(&pv, &bp[j])) j--;
      if (i <= j) { cqr_bp_t t = bp[i]; bp[i] = bp[j]; bp[j] = t; i++; j--; }
    }
    // [lo, j] < pv-ish, [i, hi] >= ; sum of the left part.
    long double sl = 0;
    for (int q = lo; q <= j; q++) sl += bp[q].w;
    if (j >= lo && s + (double) sl >= -1e-10) { hi = j; continue; }
    s += (double) sl;
    // Elements strictly between j and i equal pv.
    for (int q = j + 1; q < i; q++) {
      s += bp[q].w;
      if (s >= -1e-10) return q;
    }
    lo = i;
  }
  return lo;
}


// A row's perturbation in (0.5, 1.5): a hash of the row (splitmix64), so
// that no sum of a few perturbations cancels (an additive sequence, such
// as the golden ratio's, would leave the degenerate vertices degenerate).
static inline double cqr_eps (int q) {
  uint64_t z = (uint64_t) q + 0x9E3779B97F4A7C15ULL;
  z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ULL;
  z = (z ^ (z >> 27)) * 0x94D049BB133111EBULL;
  z ^= z >> 31;
  return 0.5 + (double) (z >> 11) * 0x1.0p-53;
}

size_t cqr_work_doubles (int n, int p, int K) {
  size_t N = (size_t) K * n + p;
  return 2 * N + 3 * N + (size_t) n * 3 + 2 * (size_t) p * p + 12 * (size_t) p + 8 * (size_t) K + 16
         + (size_t) n * (p + 1) + rqs_work_doubles(n + p + 1, p + 1) + (size_t) p + 2;
}
size_t cqr_work_ints (int n, int p, int K) {
  return 4 * (size_t) K + 6 * (size_t) p + 2 * ((size_t) K * n + p) + (size_t) n + 8
         + rqs_work_ints(n + p + 1, p + 1) + (size_t) p + 2;
}


//------------------------------------------------------
// The fit.
//
//   n, p, Z (n x p, column-major), W (n), K taus, lambda > 0.
//   B   out: beta (p), then the intercepts (K).
//
// Returns the simplex steps, or -1 (singular), -2 (no convergence).
//------------------------------------------------------
int cqr_fit_composite (
    int n, int p, const double *Z, const double *W, int K, const double *taus,
    double lambda, double *B, double *work, int *iwork ) {

  int N = K * n + p;                       // rows: (k, i) = k n + i; then penalties
  double   *r    = work;                   // N residuals
  double   *c    = r + N;                  // N directions
  cqr_bp_t *bp   = (cqr_bp_t *) (c + N);   // N (3 N doubles)
  double   *e    = c + 4 * (size_t) N;     // n: W - Z beta
  double   *u    = e + n;                  // n: Z d_beta
  double   *sv   = u + n;                  // n: sum_k psi
  double   *S    = sv + n;                 // p x p
  double   *beta = S + (size_t) p * p;     // p
  double   *db   = beta + p;               // p
  double   *rhs  = db + p;                 // p
  double   *gb   = rhs + p;                // p: g's beta part / a's extra part
  double   *b    = gb + p;                 // K: intercepts
  double   *dk   = b + K;                  // K: d_b
  double   *ga   = dk + K;                 // K: g's b part / a's primary part
  int *prim  = iwork;                      // K: each k's primary sample
  int *xr    = prim + K;                   // p: extra rows (row ids)
  int *piv   = xr + p;                     // p
  int *inb   = piv + p;                    // N: 0 nonbasic, 1 primary, 2 extra

  for (int q = 0; q < N; q++) inb[q] = 0;

  // Start: the vertex of the quantile regression (intercept and slopes,
  // the slopes penalized) at the level nearest 0.5, for its block k0 (one
  // of its fitted rows the primary, the others extra rows), and for every
  // other block the tau_k-quantile of the residuals. If that fit fails,
  // beta = 0 (the penalty rows) with b_k a tau_k-quantile of W.
  {
    double *Xm  = ga + K;                          // n x (p + 1)
    double *lm  = Xm + (size_t) n * (p + 1);       // p + 1
    double *bm  = lm + p + 1;                      // p + 1 (in the residuals' slot later)
    double *rw  = bm + p + 1;
    int    *bas = inb + N + n;                     // p + 1
    int    *riw = bas + p + 1;
    int k0 = 0;
    for (int k = 1; k < K; k++) if (fabs(taus[k] - 0.5) < fabs(taus[k0] - 0.5)) k0 = k;
    for (int i = 0; i < n; i++) {
      Xm[i] = 1;
      for (int j = 0; j < p; j++) Xm[i + (size_t) n * (j + 1)] = Z[i + (size_t) n * j];
    }
    lm[0] = 0;
    for (int j = 0; j < p; j++) lm[j + 1] = lambda;
    bas[0] = -1;
    int ok = rqs_fit(n, p + 1, Xm, W, taus[k0], NULL, lm, bas, bm, rw, riw) >= 0;
    if (ok) {
      // rqs_fit's rows: data 0 .. n - 1, then the penalized columns' rows
      // in order (all p slopes).
      int a = 0, have = 0;
      for (int m = 0; m <= p; m++) {
        int r0 = bas[m];
        if (r0 < n && !have) { prim[k0] = r0; inb[k0 * n + r0] = 1; have = 1; }
        else if (r0 < n) { xr[a] = k0 * n + r0; inb[xr[a]] = 2; a++; }
        else { xr[a] = K * n + (r0 - n); inb[xr[a]] = 2; a++; }
      }
      ok = have && a == p;
      if (ok) {
        for (int i = 0; i < n; i++) {
          double v = W[i];
          for (int j = 0; j < p; j++) v -= Z[i + (size_t) n * j] * bm[j + 1];
          bp[i].t = v; bp[i].w = 0; bp[i].r = i;
        }
        qsort(bp, (size_t) n, sizeof(cqr_bp_t), cqr_cmp);
        for (int k = 0; k < K; k++) {
          if (k == k0) continue;
          int idx = (int) ceil(taus[k] * n) - 1;
          if (idx < 0) idx = 0;
          if (idx > n - 1) idx = n - 1;
          prim[k] = bp[idx].r;
          inb[k * n + prim[k]] = 1;
        }
      }
      else for (int q = 0; q < N; q++) inb[q] = 0;   // # nocov
    }
    if (!ok) {   // # nocov start
      for (int i = 0; i < n; i++) { bp[i].t = W[i]; bp[i].w = 0; bp[i].r = i; }
      qsort(bp, (size_t) n, sizeof(cqr_bp_t), cqr_cmp);
      for (int k = 0; k < K; k++) {
        int idx = (int) ceil(taus[k] * n) - 1;
        if (idx < 0) idx = 0;
        if (idx > n - 1) idx = n - 1;
        prim[k] = bp[idx].r;
        inb[k * n + prim[k]] = 1;
      }
      for (int j = 0; j < p; j++) { xr[j] = K * n + j; inb[K * n + j] = 2; }
    }   // # nocov end
  }

  #define ROWK(q) ((q) < K * n ? (q) / n : -1)
  #define ROWI(q) ((q) < K * n ? (q) % n : -1)
  #define WP(q) ((q) < K * n ? taus[(q) / n] : 1.0)
  #define WM(q) ((q) < K * n ? 1 - taus[(q) / n] : 1.0)

  // Every row's response is perturbed by eps(q) (lexicographic
  // perturbation: no two residuals tie, so no vertex is degenerate); the
  // final vertex is recomputed from the data. Residuals are not rounded
  // to zero: a non-basic row set to exactly zero makes the vertex
  // degenerate again, and two rows can then trade places forever with
  // steps of length zero.
  double wmax = 0;
  for (int i = 0; i < n; i++) if (fabs(W[i]) > wmax) wmax = fabs(W[i]);
  double es = 1e-9 * (1 + wmax);
  #define EPS(q) (pert ? es * cqr_eps(q) : 0.0)
  int pert = 1;

  // Typical fits take a few times K + p steps; the cap ends a stalled
  // fit (which the caller reports) in seconds rather than hours.
  int max_steps = 100 * (K + p) + 20 * n + 1000;
  for (int step = 0; step <= max_steps; step++) {

    // S: the extra rows' p x p system.
    for (int a = 0; a < p; a++) {
      int q = xr[a];
      if (q >= K * n) {
        for (int j = 0; j < p; j++) S[a + (size_t) p * j] = (j == q - K * n) ? lambda : 0;
        rhs[a] = EPS(q);
      }
      else {
        int k = ROWK(q), i = ROWI(q), i0 = prim[k];
        for (int j = 0; j < p; j++) S[a + (size_t) p * j] = Z[i + (size_t) n * j] - Z[i0 + (size_t) n * j];
        rhs[a] = (W[i] - W[i0]) + (EPS(q) - EPS(k * n + i0));
      }
    }
    if (!cqr_lu(S, p, piv)) return -1;     // # nocov
    memcpy(beta, rhs, (size_t) p * sizeof(double));
    cqr_solve(S, p, piv, beta, 0);
    for (int i = 0; i < n; i++) {
      double s = W[i];
      for (int j = 0; j < p; j++) s -= Z[i + (size_t) n * j] * beta[j];
      e[i] = s;
    }
    for (int k = 0; k < K; k++) b[k] = e[prim[k]] + EPS(k * n + prim[k]);
    if (!pert) {
      memcpy(B, beta, (size_t) p * sizeof(double));
      memcpy(B + p, b, (size_t) K * sizeof(double));
      return step;
    }

    // Residuals, g = sum over nonbasic rows of psi x.
    for (int i = 0; i < n; i++) sv[i] = 0;
    for (int k = 0; k < K; k++) ga[k] = 0;
    for (int j = 0; j < p; j++) gb[j] = 0;
    for (int k = 0; k < K; k++) {
      double tk = taus[k];
      for (int i = 0; i < n; i++) {
        int q = k * n + i;
        if (inb[q]) { r[q] = 0; continue; }
        double rq = (e[i] + EPS(q)) - b[k];
        r[q] = rq;
        double ps = rq > 0 ? tk : rq < 0 ? -(1 - tk) : 0;
        ga[k] += ps;
        sv[i] += ps;
      }
    }
    for (int i = 0; i < n; i++)
      if (sv[i] != 0) for (int j = 0; j < p; j++) gb[j] += sv[i] * Z[i + (size_t) n * j];
    for (int j = 0; j < p; j++) {
      int q = K * n + j;
      if (inb[q]) { r[q] = 0; continue; }
      double rq = EPS(q) - lambda * beta[j];
      r[q] = rq;
      gb[j] += (rq > 0 ? 1 : rq < 0 ? -1 : 0) * lambda;
    }

    // a = X_h^-T g: extra part from S' a_x = g_beta - sum_k g_b[k] z_prim(k).
    for (int j = 0; j < p; j++) {
      long double s = gb[j];
      for (int k = 0; k < K; k++) s -= ga[k] * Z[prim[k] + (size_t) n * j];
      rhs[j] = (double) s;
    }
    cqr_solve(S, p, piv, rhs, 1);            // rhs: a for the extra rows
    for (int a = 0; a < p; a++) {
      int q = xr[a];
      if (q < K * n) ga[ROWK(q)] -= rhs[a];  // ga: a for the primary rows
    }

    // The steepest edge (the perturbation leaves no degenerate vertex, so
    // every step lowers the objective and the method can't cycle).
    int bq = -1, bs = 0;
    double best = -1e-10;
    for (int k = 0; k < K; k++) {
      int q = k * n + prim[k];
      double dp = -ga[k] + WM(q), dm = ga[k] + WP(q);
      if (dp < best) { best = dp; bq = q; bs = 1; }
      if (dm < best) { best = dm; bq = q; bs = -1; }
    }
    for (int a = 0; a < p; a++) {
      int q = xr[a];
      double dp = -rhs[a] + WM(q), dm = rhs[a] + WP(q);
      if (dp < best) { best = dp; bq = q; bs = 1; }
      if (dm < best) { best = dm; bq = q; bs = -1; }
    }
    if (bq < 0) { pert = 0; continue; }   // optimal: the vertex without perturbation

    // The direction: x_q' d = s for the leaving row, 0 for the others.
    for (int a = 0; a < p; a++) rhs[a] = 0;
    // A leaving extra row: S d_beta = s e_a. A leaving primary of k: b_k
    // moves by s - u_prim(k), so k's extra rows need (z_i - z_prim)'
    // d_beta = -s.
    if (inb[bq] == 2)
      for (int a = 0; a < p; a++) if (xr[a] == bq) rhs[a] = bs;
    for (int a = 0; a < p; a++) db[a] = rhs[a];
    if (inb[bq] == 1) {
      int k = ROWK(bq);
      for (int a = 0; a < p; a++) {
        int q = xr[a];
        db[a] = (q < K * n && ROWK(q) == k) ? -bs : 0;
      }
    }
    cqr_solve(S, p, piv, db, 0);            // d_beta
    for (int i = 0; i < n; i++) {
      double s = 0;
      for (int j = 0; j < p; j++) s += Z[i + (size_t) n * j] * db[j];
      u[i] = s;
    }
    // d_b: primary rows keep x'd = 0, i.e. d_bk = -u_prim(k); the leaving
    // primary's d_bk = s - u_prim(k).
    for (int k = 0; k < K; k++) dk[k] = -u[prim[k]];
    if (inb[bq] == 1) dk[ROWK(bq)] += bs;

    // Breakpoints. Directions this small relative to the largest are
    // rounding (taking them would make a near-singular basis); rows at
    // zero residual (rare, given the perturbation) leave zero at once,
    // adding one side's weight.
    double cmax = 0;
    for (int k = 0; k < K; k++)
      for (int i = 0; i < n; i++) {
        int q = k * n + i;
        if (inb[q]) continue;
        double cq = dk[k] + u[i];
        c[q] = cq;
        if (fabs(cq) > cmax) cmax = fabs(cq);
      }
    for (int j = 0; j < p; j++) {
      int q = K * n + j;
      if (inb[q]) continue;
      c[q] = lambda * db[j];
      if (fabs(c[q]) > cmax) cmax = fabs(c[q]);
    }
    double ctol = 1e-12 * cmax;
    int nb = 0;
    for (int q = 0; q < N; q++) {
      if (inb[q]) continue;
      double cq = c[q];
      if (!(fabs(cq) > ctol)) continue;
      double two = (q < K * n) ? 1 : 2;   // w+ + w-: tau + (1 - tau), or 1 + 1
      if (r[q] == 0) {
        bp[nb].t = 0; bp[nb].w = fabs(cq) * (cq > 0 ? WM(q) : WP(q)); bp[nb].r = q; nb++;
        continue;
      }
      double t = r[q] / cq;
      if (t > 0) { bp[nb].t = t; bp[nb].w = fabs(cq) * two; bp[nb].r = q; nb++; }
    }
    if (nb == 0) return -2;                 // # nocov: unbounded
    long double tot = 0;
    for (int q = 0; q < nb; q++) tot += bp[q].w;
    if ((double) tot + best < -1e-10) return -2;   // # nocov
    int qe = cqr_wsel(bp, nb, best);
    int enter = bp[qe].r;

    // The basis update.
    int lk = ROWK(bq), ek = ROWK(enter);
    if (inb[bq] == 1) {
      if (ek == lk) { prim[lk] = ROWI(enter); inb[enter] = 1; }
      else {
        // Promote one of k's extra rows (there is one: the direction moved
        // only b_k otherwise, and only k's rows could enter).
        int a0 = -1;
        for (int a = 0; a < p; a++) if (xr[a] < K * n && ROWK(xr[a]) == lk) { a0 = a; break; }
        if (a0 < 0) return -1;              // # nocov
        prim[lk] = ROWI(xr[a0]);
        inb[xr[a0]] = 1;
        xr[a0] = enter;
        inb[enter] = 2;
      }
    }
    else {
      for (int a = 0; a < p; a++) if (xr[a] == bq) { xr[a] = enter; break; }
      inb[enter] = 2;
    }
    inb[bq] = 0;
  }
  #undef EPS
  #undef ROWK
  #undef ROWI
  #undef WP
  #undef WM
  return -2;   // # nocov
}


// R interface (for tests): c(beta, b) and the steps.
SEXP C_cqr_composite (SEXP sexp_Z, SEXP sexp_W, SEXP sexp_taus, SEXP sexp_lambda) {
  int n = INTEGER(getAttrib(sexp_Z, R_DimSymbol))[0];
  int p = INTEGER(getAttrib(sexp_Z, R_DimSymbol))[1];
  int K = LENGTH(sexp_taus);
  double *work  = (double *) R_alloc(cqr_work_doubles(n, p, K), sizeof(double));
  int    *iwork = (int *)    R_alloc(cqr_work_ints(n, p, K), sizeof(int));
  SEXP res = PROTECT(allocVector(REALSXP, p + K));
  int st = cqr_fit_composite(n, p, REAL(sexp_Z), REAL(sexp_W), K, REAL(sexp_taus),
                             asReal(sexp_lambda), REAL(res), work, iwork);
  SEXP steps = PROTECT(ScalarInteger(st));
  setAttrib(res, install("steps"), steps);
  UNPROTECT(2);
  return res;
}
