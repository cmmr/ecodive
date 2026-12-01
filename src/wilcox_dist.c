// Copyright (c) 2026 ecodive authors
// Licensed under the MIT License: https://opensource.org/license/mit

// The exact null distribution of Wilcoxon's rank sum statistic W (the
// Mann-Whitney U) without ties, for samples of m and n values: P(W = u)
// for u = 0 .. m n, the share of the choose(m + n, m) ways to give the
// first sample m of the ranks 1 .. m + n whose ranks sum to
// u + m (m + 1) / 2. ecodive computes it itself, so that its p-values and
// intervals don't depend on the running R's [pq]wilcox() (rewritten in R
// 4.6.0; until 4.6.2 it re-used cached counts wrongly when m or n
// changed, PR#19375).
//
// The distribution of W for (m, n) is that for (n, m), so the smaller
// side k is counted: the k-subsets of 0 .. N - 1 (the ranks less one) by
// their sum, adding one value at a time. One pass for a total N gives
// every split of N, so each distinct N is counted once.

#include "ecodive.h"


//======================================================
// R interface. m, n: integer vectors of sample sizes
// (pairs). Returns a list with, for each pair, the
// numeric vector P(W = 0 .. m n).
//======================================================
SEXP C_wilcox_dist(SEXP sexp_m, SEXP sexp_n) {

  int        np = length(sexp_m);
  const int *M  = INTEGER(sexp_m);
  const int *Nn = INTEGER(sexp_n);

  int Nmax = 0;
  for (int j = 0; j < np; j++) {
    if (M[j] == NA_INTEGER || Nn[j] == NA_INTEGER || M[j] < 0 || Nn[j] < 0 ||
        M[j] + Nn[j] > 1000)
      error("Wilcoxon's exact distribution needs sample sizes from 0 to 1000 in all.");
    if (M[j] + Nn[j] > Nmax) Nmax = M[j] + Nn[j];
  }

  SEXP res = PROTECT(allocVector(VECSXP, np));

  for (int N = 0; N <= Nmax; N++) {

    // The largest smaller side among the pairs with this total.
    int kmax = -1;
    for (int j = 0; j < np; j++) {
      if (M[j] + Nn[j] != N) continue;
      int k = M[j] < Nn[j] ? M[j] : Nn[j];
      if (k > kmax) kmax = k;
    }
    if (kmax < 0) continue;

    const void *vmax = vmaxget();

    // f[k * w + s]: the k-subsets of the values added so far with sum s.
    // The largest sum of k values of 0 .. N - 1 grows with k (k <= N / 2).
    size_t w    = (size_t) kmax * (N - 1) - (size_t) kmax * (kmax - 1) / 2 + 1;
    double *f   = (double *) R_alloc((size_t) (kmax + 1) * w, sizeof(double));
    int    *top = (int *)    R_alloc((size_t) kmax + 1, sizeof(int));
    memset(f, 0, (size_t) (kmax + 1) * w * sizeof(double));
    for (int k = 0; k <= kmax; k++) top[k] = -1;
    f[0]   = 1;
    top[0] = 0;

    for (int i = 0; i < N; i++) {
      for (int k = (i + 1 < kmax ? i + 1 : kmax); k >= 1; k--) {
        if (top[k - 1] < 0) continue;
        const double *src = f + (size_t) (k - 1) * w;
        double       *dst = f + (size_t) k * w + i;
        for (int s = 0; s <= top[k - 1]; s++) dst[s] += src[s];
        if (top[k - 1] + i > top[k]) top[k] = top[k - 1] + i;
      }
    }

    for (int j = 0; j < np; j++) {
      if (M[j] + Nn[j] != N) continue;
      int    k   = M[j] < Nn[j] ? M[j] : Nn[j];
      int    mn  = M[j] * Nn[j];
      size_t off = (size_t) k * w + (size_t) k * (k - 1) / 2;  // W = sum - k (k - 1) / 2
      SEXP   p   = allocVector(REALSXP, (R_xlen_t) mn + 1);
      SET_VECTOR_ELT(res, j, p);
      double *pp = REAL(p);
      long double tot = 0;
      for (int u = 0; u <= mn; u++) tot += f[off + u];
      for (int u = 0; u <= mn; u++) pp[u] = (double) (f[off + u] / tot);
    }

    vmaxset(vmax);
  }

  UNPROTECT(1);
  return res;
}
