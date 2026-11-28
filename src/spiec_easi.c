// Copyright (c) 2026 ecodive authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// The two solvers in this file are ported from scikit-learn 1.9.1: the
// graphical lasso, `_graphical_lasso(mode = "cd")` and `_dual_gap()` in
// sklearn/covariance/_graph_lasso.py, and the lasso on a Gram matrix it
// calls, `enet_coordinate_descent_gram()` and `gap_enet_gram()` in
// sklearn/linear_model/_cd_fast.pyx (beta = 0, cyclic order, positive =
// FALSE, with its gap safe screening). Those files are covered by this
// license:
//
//   BSD 3-Clause License
//
//   Copyright (c) 2007-2026 The scikit-learn developers.
//   All rights reserved.
//
//   Redistribution and use in source and binary forms, with or without
//   modification, are permitted provided that the following conditions are
//   met:
//
//   * Redistributions of source code must retain the above copyright
//     notice, this list of conditions and the following disclaimer.
//
//   * Redistributions in binary form must reproduce the above copyright
//     notice, this list of conditions and the following disclaimer in the
//     documentation and/or other materials provided with the distribution.
//
//   * Neither the name of the copyright holder nor the names of its
//     contributors may be used to endorse or promote products derived from
//     this software without specific prior written permission.
//
//   THIS SOFTWARE IS PROVIDED BY THE COPYRIGHT HOLDERS AND CONTRIBUTORS
//   "AS IS" AND ANY EXPRESS OR IMPLIED WARRANTIES, INCLUDING, BUT NOT
//   LIMITED TO, THE IMPLIED WARRANTIES OF MERCHANTABILITY AND FITNESS FOR A
//   PARTICULAR PURPOSE ARE DISCLAIMED. IN NO EVENT SHALL THE COPYRIGHT
//   HOLDER OR CONTRIBUTORS BE LIABLE FOR ANY DIRECT, INDIRECT, INCIDENTAL,
//   SPECIAL, EXEMPLARY, OR CONSEQUENTIAL DAMAGES (INCLUDING, BUT NOT
//   LIMITED TO, PROCUREMENT OF SUBSTITUTE GOODS OR SERVICES; LOSS OF USE,
//   DATA, OR PROFITS; OR BUSINESS INTERRUPTION) HOWEVER CAUSED AND ON ANY
//   THEORY OF LIABILITY, WHETHER IN CONTRACT, STRICT LIABILITY, OR TORT
//   (INCLUDING NEGLIGENCE OR OTHERWISE) ARISING IN ANY WAY OUT OF THE USE
//   OF THIS SOFTWARE, EVEN IF ADVISED OF THE POSSIBILITY OF SUCH DAMAGE.
//
// Changes from scikit-learn, for ecodive (see plans/spiec_easi.md):
//
//   - An optional penalty on the diagonal of the precision matrix
//     (`pen_diag`), as in Friedman et al. (2008) and huge: the working
//     covariance's diagonal is then S_ii + lambda instead of S_ii, and the
//     dual gap counts the diagonal in the l1 norm. Without it, the solver is
//     scikit-learn's.
//   - The starting precision is the Cholesky inverse of the (positive
//     definite) shrunk starting covariance, where scikit-learn takes its
//     eigendecomposition-based pseudo-inverse. The cost function, which
//     scikit-learn computes to report it and to raise an error when it is
//     not finite, is replaced by that test alone: the sign of det(P).
//   - Sums are plain loops in index order, not BLAS calls.
//   - In the SPIEC-EASI pipeline, each column's lasso stops at a hundredth
//     of the outer tolerance (SE_ENET_TOL); scikit-learn's default stops
//     both at 1e-4.
//   - The neighbourhood-selection lasso (Meinshausen & Buhlmann 2006) uses
//     the same coordinate descent, on the correlation matrix with one node
//     left out: minimize (1/2) b'S_{-i,-i} b - S_{-i,i}'b + lambda |b|_1,
//     which is (1 / 2n) ||z_i - Z_{-i} b||^2 + lambda |b|_1 on standardized
//     data, with ||y||^2 = S_ii.
//
// The SPIEC-EASI pipeline around them (clr, lambda path, StARS) is written
// from Kurtz et al. (2015) and Liu, Roeder & Wasserman (2010). StARS runs
// one task per subsample: each draws its samples from its own PCG stream,
// computes their correlation matrix, and fits the whole lambda path with
// warm starts, so it doesn't depend on the number of threads. Edge counts
// are added with integer atomics, which are exact in any order.

#include "ecodive.h"
#include <float.h>  // DBL_EPSILON

#define SE_GLASSO 0
#define SE_MB     1

// The graphical lasso's column lassos stop at this fraction of its own
// tolerance (scikit-learn uses the same value for both, enet_tol = tol).
// When they stop as loosely as the outer duality gap, a warm-started
// column often returns without moving, and the gap can drift or cycle
// without ever reaching tol (scikit-learn's own graphical_lasso() does so
// on some inputs); a hundredth of it converges, in fewer sweeps.
#define SE_ENET_TOL 0.01


//======================================================
// Workspace for one fit of the path.
//======================================================
typedef struct {
  int     D;
  double *S;        // D x D correlation matrix
  double *C;        // D x D working covariance (glasso)
  double *P;        // D x D precision (glasso)
  double *W;        // D x D coefficients, column i = node i (MB)
  double *sub;      // (D - 1) x (D - 1) Gram matrix without one node
  double *w;        // D - 1: one lasso's coefficients
  double *q;        // D - 1
  double *Qw;       // D - 1
  double *XtA;      // D - 1
  int    *active;   // D - 1
  char   *excluded; // D - 1
  char   *constant; // D: zero variance in this sample set
  int     n_const;
  int     n_nonconv;
} se_ws_t;


static void ws_free (se_ws_t *ws) {
  free(ws->S); free(ws->C); free(ws->P); free(ws->W); free(ws->sub);
  free(ws->w); free(ws->q); free(ws->Qw); free(ws->XtA); free(ws->active);
  free(ws->excluded); free(ws->constant);
  memset(ws, 0, sizeof(se_ws_t));
}


// 0 on success. `own`: WS_S to allocate S, WS_STATE to allocate the
// path's state (C for glasso, W for MB); without them, the caller points
// them at memory of its own.
#define WS_S     1
#define WS_STATE 2
static int ws_alloc (se_ws_t *ws, int D, int estimator, int own) {
  memset(ws, 0, sizeof(se_ws_t));
  ws->D = D;
  size_t DD = (size_t) D * D, d1 = (size_t) D - 1, dd1 = d1 * d1;
  if (own & WS_S) ws->S = (double *) malloc(DD * sizeof(double));
  ws->sub      = (double *) malloc((dd1 + 1) * sizeof(double));
  ws->w        = (double *) malloc((d1 + 1) * sizeof(double));
  ws->q        = (double *) malloc((d1 + 1) * sizeof(double));
  ws->Qw       = (double *) malloc((d1 + 1) * sizeof(double));
  ws->XtA      = (double *) malloc((d1 + 1) * sizeof(double));
  ws->active   = (int *)    malloc((d1 + 1) * sizeof(int));
  ws->excluded = (char *)   malloc(d1 + 1);
  ws->constant = (char *)   malloc((size_t) D);
  if (estimator == SE_GLASSO) {
    if (own & WS_STATE) ws->C = (double *) malloc(DD * sizeof(double));
    ws->P = (double *) malloc(DD * sizeof(double));
  } else {
    if (own & WS_STATE) ws->W = (double *) malloc(DD * sizeof(double));
  }
  int ok = (ws->S || !(own & WS_S)) && ws->sub && ws->w && ws->q && ws->Qw &&
    ws->XtA && ws->active && ws->excluded && ws->constant &&
    (estimator == SE_GLASSO ? ((ws->C || !(own & WS_STATE)) && ws->P)
                            : (ws->W || !(own & WS_STATE)));
  if (!ok) { ws_free(ws); return 1; }
  return 0;
}



//======================================================
// The correlation matrix of rows `rows` (m of them, or all n when
// NULL) of Z (n x D, column-major), into ws->S. A feature whose values
// are all equal (to 64 ulps of the largest |value| of Z) is flagged
// constant: its correlations are 0 and its diagonal 1, so it is an
// isolated node. `Xc`: m x D doubles of scratch.
//======================================================
static void se_cor (const double *Z, int n, int D, const int *rows, int m,
                    se_ws_t *ws, double *Xc) {

  double *S = ws->S;
  ws->n_const = 0;

  // The scale of the values, for "equal to rounding".
  double big = 0;
  for (int j = 0; j < D; j++) {
    const double *z = Z + (size_t) j * n;
    for (int r = 0; r < m; r++) {
      double v = fabs(rows ? z[rows[r]] : z[r]);
      if (v > big) big = v;
    }
  }

  for (int j = 0; j < D; j++) {
    const double *z = Z + (size_t) j * n;
    double *x = Xc + (size_t) j * m;
    double mean = 0;
    for (int r = 0; r < m; r++) {
      double v = rows ? z[rows[r]] : z[r];
      x[r]  = v;
      mean += v;
    }
    mean /= m;
    double ss = 0, lo = x[0], hi = x[0];
    for (int r = 0; r < m; r++) {
      if (x[r] < lo) lo = x[r];
      if (x[r] > hi) hi = x[r];
      x[r] -= mean;
      ss   += x[r] * x[r];
    }
    int is_const = (hi - lo) <= 64 * DBL_EPSILON * big || !(ss > 0);
    ws->constant[j] = (char) is_const;
    if (is_const) {
      ws->n_const++;
      memset(x, 0, (size_t) m * sizeof(double));
    } else {
      double s = 1 / sqrt(ss);
      for (int r = 0; r < m; r++) x[r] *= s;
    }
  }

  for (int j = 0; j < D; j++) {
    const double *xj = Xc + (size_t) j * m;
    S[j + (size_t) j * D] = 1;
    for (int k = j + 1; k < D; k++) {
      const double *xk = Xc + (size_t) k * m;
      double s = 0;
      for (int r = 0; r < m; r++) s += xj[r] * xk[r];
      if (s >  1) s =  1;
      if (s < -1) s = -1;
      S[k + (size_t) j * D] = s;
      S[j + (size_t) k * D] = s;
    }
  }
}


// The largest off-diagonal |S_ij| (sklearn's alpha_max()).
static double se_lambda_max (const double *S, int D) {
  double m = 0;
  for (int j = 0; j < D; j++)
    for (int i = j + 1; i < D; i++) {
      double v = fabs(S[i + (size_t) j * D]);
      if (v > m) m = v;
    }
  return m;
}



//======================================================
// gap_enet_gram(), beta = 0, positive = 0. Returns the gap and sets
// *dual_norm; fills XtA = q - Qw.
//======================================================
static double gap_gram (int p, const double *w, double alpha, const double *Qw,
                        const double *q, double y_norm2, double *XtA,
                        double *dual_norm) {

  double q_dot_w = 0, wQw = 0;
  for (int j = 0; j < p; j++) q_dot_w += w[j] * q[j];
  for (int j = 0; j < p; j++) wQw     += w[j] * Qw[j];
  double R_norm2 = y_norm2 + wQw - 2.0 * q_dot_w;
  double Ry      = y_norm2 - q_dot_w;

  for (int j = 0; j < p; j++) XtA[j] = q[j] - Qw[j];

  if (alpha == 0) {
    // OLS: no dual gap; the squared norm of the gradient.
    double g = 0;
    for (int j = 0; j < p; j++) g += XtA[j] * XtA[j];
    *dual_norm = g;
    return g;
  }

  double dn = 0;
  for (int j = 0; j < p; j++) if (fabs(XtA[j]) > dn) dn = fabs(XtA[j]);
  *dual_norm = dn;

  double l1 = 0;
  for (int j = 0; j < p; j++) l1 += fabs(w[j]);

  // dual_gap_formulation_A()
  double primal = 0.5 * R_norm2 + alpha * l1;
  double scale  = dn > alpha ? alpha / dn : 1.0;
  double dual   = -0.5 * (scale * scale) * R_norm2 + scale * Ry;
  return primal - dual;
}


// The gap safe screening rule (sklearn's, Eq. 11 of arXiv:1802.07481).
// `first`: the first screening, which also excludes features with
// Q_jj = 0 and considers all features. Returns the active count.
static int screen (int p, double *w, double alpha, const double *Q,
                   double *Qw, const double *XtA, double gap,
                   double dual_norm, int *active, char *excluded, int first) {
  double radius = sqrt(2 * fabs(gap)) / alpha;
  double den    = alpha > dual_norm ? alpha : dual_norm;
  int n_active  = 0;
  for (int j = 0; j < p; j++) {
    const double *Qj = Q + (size_t) j * p;
    if (first) {
      if (Qj[j] == 0) { w[j] = 0; excluded[j] = 1; continue; }
    } else if (excluded[j]) continue;
    double d_j = (1 - fabs(XtA[j] / den)) / sqrt(Qj[j]);
    if (d_j <= radius) {
      active[n_active++] = j;
      excluded[j] = 0;
    } else {
      if (w[j] != 0) {
        double wj = w[j];
        for (int k = 0; k < p; k++) Qw[k] -= wj * Qj[k];
        w[j] = 0;
      }
      excluded[j] = 1;
    }
  }
  return n_active;
}


//======================================================
// enet_coordinate_descent_gram() with beta = 0: minimizes
//   (1/2) w'Qw - q'w + alpha |w|_1
// from the starting w, for a p x p symmetric Q. Returns 1 when it
// converged (dual gap <= tol * y_norm2) and 0 when it hit max_iter.
//======================================================
static int cd_gram (int p, double *w, double alpha, const double *Q,
                    const double *q, double y_norm2, int max_iter, double tol,
                    se_ws_t *ws) {

  double *Qw = ws->Qw, *XtA = ws->XtA;
  int *active = ws->active;
  char *excluded = ws->excluded;
  int do_screening = alpha != 0;
  double d_w_tol = tol, dual_norm;

  // Qw = Q w
  for (int k = 0; k < p; k++) Qw[k] = 0;
  for (int j = 0; j < p; j++) {
    if (w[j] == 0) continue;
    const double *Qj = Q + (size_t) j * p;
    double wj = w[j];
    for (int k = 0; k < p; k++) Qw[k] += wj * Qj[k];
  }

  tol *= y_norm2;

  double gap = gap_gram(p, w, alpha, Qw, q, y_norm2, XtA, &dual_norm);
  if (0 <= gap && gap <= tol) return 1;

  int n_active = p;
  if (do_screening)
    n_active = screen(p, w, alpha, Q, Qw, XtA, gap, dual_norm, active, excluded, 1);

  for (int n_iter = 0; n_iter < max_iter; n_iter++) {

    double w_max = 0, d_w_max = 0;

    for (int f = 0; f < n_active; f++) {
      int j = do_screening ? active[f] : f;
      const double *Qj = Q + (size_t) j * p;
      if (Qj[j] == 0) continue;

      double w_j = w[j];
      double tmp = q[j] - Qw[j] + w_j * Qj[j];
      double a   = fabs(tmp) - alpha;
      double s   = tmp > 0 ? 1.0 : (tmp < 0 ? -1.0 : 0.0);
      w[j] = s * (a > 0 ? a : 0) / Qj[j];

      if (w[j] != w_j) {
        double dw = w[j] - w_j;
        for (int k = 0; k < p; k++) Qw[k] += dw * Qj[k];
      }

      double d_w_j = fabs(w[j] - w_j);
      if (d_w_j > d_w_max) d_w_max = d_w_j;
      if (fabs(w[j]) > w_max) w_max = fabs(w[j]);
    }

    if (w_max == 0 || d_w_max / w_max <= d_w_tol || n_iter == max_iter - 1) {

      gap = gap_gram(p, w, alpha, Qw, q, y_norm2, XtA, &dual_norm);
      if (gap <= tol) return 1;

      if (do_screening)
        n_active = screen(p, w, alpha, Q, Qw, XtA, gap, dual_norm, active, excluded, 0);
    }
  }

  return 0;
}



//======================================================
// Inverse of a symmetric positive definite D x D matrix A, by Cholesky,
// into out (which may not alias A). Returns 1 if A is not positive
// definite. `L` is D x D scratch.
//======================================================
static int spd_inverse (const double *A, int D, double *out, double *L) {

  // L lower triangular, A = L L'
  for (int j = 0; j < D; j++) {
    double d = A[j + (size_t) j * D];
    for (int k = 0; k < j; k++) d -= L[j + (size_t) k * D] * L[j + (size_t) k * D];
    if (!(d > 0)) return 1;
    d = sqrt(d);
    L[j + (size_t) j * D] = d;
    for (int i = j + 1; i < D; i++) {
      double s = A[i + (size_t) j * D];
      for (int k = 0; k < j; k++) s -= L[i + (size_t) k * D] * L[j + (size_t) k * D];
      L[i + (size_t) j * D] = s / d;
    }
  }

  // L^-1, in place (lower triangular)
  for (int j = 0; j < D; j++) {
    L[j + (size_t) j * D] = 1 / L[j + (size_t) j * D];
    for (int i = j + 1; i < D; i++) {
      double s = 0;
      for (int k = j; k < i; k++) s -= L[i + (size_t) k * D] * L[k + (size_t) j * D];
      L[i + (size_t) j * D] = s / L[i + (size_t) i * D];
    }
  }

  // A^-1 = L^-T L^-1
  for (int j = 0; j < D; j++)
    for (int i = j; i < D; i++) {
      double s = 0;
      for (int k = i; k < D; k++) s += L[k + (size_t) i * D] * L[k + (size_t) j * D];
      out[i + (size_t) j * D] = s;
      out[j + (size_t) i * D] = s;
    }

  return 0;
}



//======================================================
// The sign of det(A) (D x D), by LU with partial pivoting on a copy in
// `LU`, as numpy's slogdet() takes it: 1, -1, or 0 (singular or not
// finite).
//======================================================
static int det_sign (const double *A, int D, double *LU) {
  memcpy(LU, A, (size_t) D * D * sizeof(double));
  int sign = 1;
  for (int k = 0; k < D; k++) {
    int piv = k;
    double big = fabs(LU[k + (size_t) k * D]);
    for (int i = k + 1; i < D; i++)
      if (fabs(LU[i + (size_t) k * D]) > big) { big = fabs(LU[i + (size_t) k * D]); piv = i; }
    if (!(big > 0) || !R_FINITE(big)) return 0;
    if (piv != k) {
      sign = -sign;
      for (int j = 0; j < D; j++) {
        double t = LU[k + (size_t) j * D];
        LU[k + (size_t) j * D]   = LU[piv + (size_t) j * D];
        LU[piv + (size_t) j * D] = t;
      }
    }
    double pk = LU[k + (size_t) k * D];
    if (pk < 0) sign = -sign;
    for (int i = k + 1; i < D; i++) {
      double f = LU[i + (size_t) k * D] / pk;
      if (f == 0) continue;
      for (int j = k + 1; j < D; j++) LU[i + (size_t) j * D] -= f * LU[k + (size_t) j * D];
    }
  }
  return sign;
}



//======================================================
// _graphical_lasso(mode = "cd") at one alpha, on ws->S. ws->C holds the
// starting covariance (cov_init; S itself for a cold start) and gets the
// estimated covariance; ws->P gets the precision. `L` is D x D scratch.
// Returns 0, or 1 where scikit-learn raises its FloatingPointError (the
// precision is not finite, or after the first sweep, without convergence,
// its determinant is not positive) or (alpha = 0) S is singular. Counts a fit that hit max_iter in ws->n_nonconv.
//======================================================
static int glasso_fit (se_ws_t *ws, double alpha, int pen_diag, int max_iter,
                       double tol, double enet_tol, double *L) {

  int D = ws->D, p = D - 1;
  const double *S = ws->S;
  double *C = ws->C, *P = ws->P, *sub = ws->sub, *coefs = ws->w, *row = ws->q;
  size_t DD = (size_t) D * D;

  if (alpha == 0) {
    memcpy(C, S, DD * sizeof(double));
    return spd_inverse(S, D, P, L);
  }

  for (size_t k = 0; k < DD; k++) C[k] *= 0.95;
  for (int j = 0; j < D; j++)
    C[j + (size_t) j * D] = S[j + (size_t) j * D] + (pen_diag ? alpha : 0);
  if (spd_inverse(C, D, P, L)) return 1;

  int enet_max = max_iter > 20 ? max_iter : 20;
  int converged = 0;

  for (int it = 0; it < max_iter; it++) {

    for (int idx = 0; idx < D; idx++) {

      // sub = C without row and column idx (sklearn's sub_covariance)
      if (idx > 0) {
        int di = idx - 1;
        for (int k = 0, r = 0; k < D; k++) {
          if (k == idx) continue;
          double v = C[k + (size_t) di * D];
          sub[r + (size_t) di * p] = v;
          sub[di + (size_t) r * p] = v;
          r++;
        }
      } else {
        for (int j = 1; j < D; j++)
          memcpy(sub + (size_t) (j - 1) * p, C + 1 + (size_t) j * D, (size_t) p * sizeof(double));
      }

      double ydot = 0, Pii = P[idx + (size_t) idx * D];
      for (int k = 0, r = 0; k < D; k++) {
        if (k == idx) continue;
        row[r]   = S[k + (size_t) idx * D];
        ydot    += row[r] * row[r];
        coefs[r] = -(P[k + (size_t) idx * D] / (Pii + 1000 * DBL_EPSILON));
        r++;
      }

      // As in scikit-learn, a column's lasso may stop at enet_max
      // iterations; the outer duality gap decides convergence.
      cd_gram(p, coefs, alpha, sub, row, ydot, enet_max, enet_tol, ws);

      // Update the precision matrix.
      double cc = 0;
      for (int k = 0, r = 0; k < D; k++) {
        if (k == idx) continue;
        cc += C[k + (size_t) idx * D] * coefs[r++];
      }
      Pii = 1.0 / (C[idx + (size_t) idx * D] - cc);
      P[idx + (size_t) idx * D] = Pii;
      for (int k = 0, r = 0; k < D; k++) {
        if (k == idx) continue;
        double v = -Pii * coefs[r++];
        P[k + (size_t) idx * D] = v;
        P[idx + (size_t) k * D] = v;
      }

      // C[idx, -idx] = sub %*% coefs
      double *tmp = ws->Qw;
      for (int r = 0; r < p; r++) tmp[r] = 0;
      for (int c = 0; c < p; c++) {
        double b = coefs[c];
        if (b == 0) continue;
        const double *sc = sub + (size_t) c * p;
        for (int r = 0; r < p; r++) tmp[r] += sc[r] * b;
      }
      for (int k = 0, r = 0; k < D; k++) {
        if (k == idx) continue;
        C[k + (size_t) idx * D] = tmp[r];
        C[idx + (size_t) k * D] = tmp[r];
        r++;
      }
    }

    double sum = 0;
    for (size_t k = 0; k < DD; k++) sum += P[k];
    if (!R_FINITE(sum)) return 1;

    // _dual_gap()
    double gap = 0, l1 = 0, l1d = 0;
    for (size_t k = 0; k < DD; k++) { gap += S[k] * P[k]; l1 += fabs(P[k]); }
    for (int j = 0; j < D; j++) l1d += fabs(P[j + (size_t) j * D]);
    gap -= D;
    gap += alpha * (pen_diag ? l1 : l1 - l1d);

    if (fabs(gap) < tol) { converged = 1; break; }

    // scikit-learn's cost is -2 loglik + ..., with fast_logdet(P) = -Inf
    // unless det(P) > 0; a non-finite cost after the first sweep raises
    // "Non SPD result". Only the determinant's sign is needed.
    if (it > 0 && !(det_sign(P, D, L) > 0)) return 1;
  }

  if (!converged) ws->n_nonconv++;
  return 0;
}



//======================================================
// Meinshausen-Buhlmann at one alpha: one lasso per node, each warm
// started from its column of ws->W (the node's coefficients at the
// previous alpha; zeros for a cold start).
//======================================================
static void mb_fit (se_ws_t *ws, double alpha, int max_iter, double tol) {

  int D = ws->D, p = D - 1;
  const double *S = ws->S;
  double *sub = ws->sub, *w = ws->w, *q = ws->q, *W = ws->W;

  for (int i = 0; i < D; i++) {

    if (i > 0) {
      int di = i - 1;
      for (int k = 0, r = 0; k < D; k++) {
        if (k == i) continue;
        double v = S[k + (size_t) di * D];
        sub[r + (size_t) di * p] = v;
        sub[di + (size_t) r * p] = v;
        r++;
      }
    } else {
      for (int j = 1; j < D; j++)
        memcpy(sub + (size_t) (j - 1) * p, S + 1 + (size_t) j * D, (size_t) p * sizeof(double));
    }

    double *Wi = W + (size_t) i * D;
    for (int k = 0, r = 0; k < D; k++) {
      if (k == i) continue;
      q[r] = S[k + (size_t) i * D];
      w[r] = Wi[k];
      r++;
    }

    if (!cd_gram(p, w, alpha, sub, q, S[i + (size_t) i * D], max_iter, tol, ws))
      ws->n_nonconv++;

    for (int k = 0, r = 0; k < D; k++) {
      if (k == i) continue;
      Wi[k] = w[r++];
    }
    Wi[i] = 0;
  }
}


// Whether features i and j (i > j) are linked in the current fit.
static inline int se_edge (const se_ws_t *ws, int estimator, int rule_and,
                           int i, int j) {
  int D = ws->D;
  if (estimator == SE_GLASSO) return ws->P[i + (size_t) j * D] != 0;
  int a = ws->W[j + (size_t) i * D] != 0;   // j in node i's regression
  int b = ws->W[i + (size_t) j * D] != 0;   // i in node j's regression
  return rule_and ? (a && b) : (a || b);
}


// Cold start of the path.
static void se_start (se_ws_t *ws, int estimator) {
  size_t DD = (size_t) ws->D * ws->D;
  if (estimator == SE_GLASSO) memcpy(ws->C, ws->S, DD * sizeof(double));
  else                        memset(ws->W, 0, DD * sizeof(double));
}


// One fit of the path at lambda[k], from the state the fit at
// lambda[k - 1] left. Returns non-zero on failure.
static int se_step (se_ws_t *ws, int estimator, double alpha, int pen_diag,
                    int max_iter, double tol, double *L) {
  if (estimator == SE_GLASSO)
    return glasso_fit(ws, alpha, pen_diag, max_iter, tol, tol * SE_ENET_TOL, L);
  mb_fit(ws, alpha, max_iter, tol);
  return 0;
}



//======================================================
// StARS: shared state and workers.
//
// Two ways to run the subsamples, with the same results:
//
//   - By rounds (se_round_worker): every subsample advances one lambda
//     per round, keeping its own warm start (and correlation matrix)
//     between rounds. After each round, the instability so far is known,
//     and StARS stops at the first lambda whose (monotonized) instability
//     is above the cap: no smaller lambda can be selected, and the
//     ill-conditioned end of the path, by far the slowest, is never
//     fitted. Needs D^2 doubles per subsample (2 D^2 to keep the
//     correlations too).
//   - Whole paths (se_worker), one subsample per task, when those states
//     would need more than `state_bytes` (2 GB from R). The same cut is
//     applied afterwards.
//======================================================

typedef struct {
  double *S;      // D x D correlations (or NULL: recomputed each round)
  double *warm;   // D x D: the glasso's covariance, or MB's coefficients
} se_sub_t;

static struct {
  const double *Z;
  int     n, D, m, B, L;
  int     estimator, rule_and, pen_diag, max_iter;
  double  tol;
  const double *lambda;
  const int    *subs;    // m x B, 0-based, or NULL to draw
  uint64_t seed;
  int    *counts;        // npairs x L
  int    *drawn;         // m x B: the subsamples used (0-based)
  int     next;
  int     fail;          // 1: memory
  int    *fail_at;       // B: the first lambda (0-based) whose fit failed, or L
  int    *nonconv;       // L: fits that hit max_iter, per lambda
  int     k;             // by rounds: the current lambda
  int     store_S;       // by rounds: keep each subsample's correlations
  se_sub_t *state;       // by rounds: B
} se;


static int cmp_int (const void *a, const void *b) {
  int x = *(const int *) a, y = *(const int *) b;
  return (x > y) - (x < y);
}


// Subsample b's rows (0-based, sorted) into `rows`: given, or a partial
// Fisher-Yates shuffle from its own PCG stream. `perm`: n ints.
static void se_draw (int b, int *rows, int *perm) {
  int n = se.n, m = se.m;
  if (se.subs) {
    memcpy(rows, se.subs + (size_t) b * m, (size_t) m * sizeof(int));
    return;
  }
  pcg32_random_t rng;
  pcg32_srandom_r(&rng, se.seed, (uint64_t) b);
  for (int i = 0; i < n; i++) perm[i] = i;
  for (int i = 0; i < m; i++) {
    int j = i + (int) pcg32_bounded(&rng, (uint32_t) (n - i));
    int t = perm[i]; perm[i] = perm[j]; perm[j] = t;
  }
  memcpy(rows, perm, (size_t) m * sizeof(int));
  qsort(rows, (size_t) m, sizeof(int), cmp_int);
}


// Adds the current fit's edges to the counts of lambda k.
static void se_count (const se_ws_t *ws, int k) {
  int D = se.D;
  int *cnt = se.counts + (size_t) k * ((size_t) D * (D - 1) / 2);
  for (int j = 0; j < D; j++) {
    size_t base = dist_col_start(j, D);
    for (int i = j + 1; i < D; i++)
      if (se_edge(ws, se.estimator, se.rule_and, i, j))
        __atomic_fetch_add(cnt + base + (i - j - 1), 1, __ATOMIC_RELAXED);
  }
}


// StARS's instability at one lambda from its edge counts over B
// subsamples: 4 sum c (B - c) / (B^2 choose(D, 2)), as SpiecEasi (both
// triangles). The sum is exact, so R's stars_instability() gets the same
// double.
static double se_instability (const int *cnt, size_t npairs, int B) {
  int64_t sum = 0;
  for (size_t e = 0; e < npairs; e++) sum += (int64_t) cnt[e] * (B - cnt[e]);
  return (4.0 * (double) sum) / ((double) B * (double) B * (double) npairs);
}


// Whole paths: one subsample per task.
static void *se_worker (void *arg) {
  (void) arg;

  int D = se.D, n = se.n, m = se.m;
  se_ws_t ws;
  if (ws_alloc(&ws, D, se.estimator, WS_S | WS_STATE)) {  // # nocov start: out of memory
    __atomic_store_n(&se.fail, 1, __ATOMIC_RELAXED);
    return NULL;
  }                                                       // # nocov end
  double *Xc   = (double *) malloc((size_t) m * D * sizeof(double));
  int    *perm = (int *)    malloc((size_t) n * sizeof(int));
  double *L    = se.estimator == SE_GLASSO ?
    (double *) malloc((size_t) D * D * sizeof(double)) : NULL;
  if (!Xc || !perm || (se.estimator == SE_GLASSO && !L)) {  // # nocov start: out of memory
    __atomic_store_n(&se.fail, 1, __ATOMIC_RELAXED);
    free(Xc); free(perm); free(L); ws_free(&ws);
    return NULL;
  }                                                         // # nocov end

  for (;;) {
    int b = __atomic_fetch_add(&se.next, 1, __ATOMIC_RELAXED);
    if (b >= se.B) break;
    if (__atomic_load_n(&se.fail, __ATOMIC_RELAXED)) break;

    int *rows = se.drawn + (size_t) b * m;
    se_draw(b, rows, perm);
    se_cor(se.Z, n, D, rows, m, &ws, Xc);
    se_start(&ws, se.estimator);

    for (int k = 0; k < se.L; k++) {
      ws.n_nonconv = 0;
      if (se_step(&ws, se.estimator, se.lambda[k], se.pen_diag, se.max_iter, se.tol, L)) {
        se.fail_at[b] = k;   // the rest of this path is left out
        break;
      }
      if (ws.n_nonconv)
        __atomic_fetch_add(se.nonconv + k, ws.n_nonconv, __ATOMIC_RELAXED);
      se_count(&ws, k);
    }
  }

  free(Xc); free(perm); free(L); ws_free(&ws);
  return NULL;
}


// By rounds: every subsample fits lambda se.k, from its saved state.
static void *se_round_worker (void *arg) {
  (void) arg;

  int D = se.D, n = se.n, m = se.m, k = se.k;
  int need_cor = k == 0 || !se.store_S;
  se_ws_t ws;
  if (ws_alloc(&ws, D, se.estimator, se.store_S ? 0 : WS_S)) {  // # nocov start: out of memory
    __atomic_store_n(&se.fail, 1, __ATOMIC_RELAXED);
    return NULL;
  }                                                             // # nocov end
  double *Xc   = need_cor ? (double *) malloc((size_t) m * D * sizeof(double)) : NULL;
  int    *perm = k == 0 ? (int *) malloc((size_t) n * sizeof(int)) : NULL;
  double *L    = se.estimator == SE_GLASSO ?
    (double *) malloc((size_t) D * D * sizeof(double)) : NULL;
  if ((need_cor && !Xc) || (k == 0 && !perm) || (se.estimator == SE_GLASSO && !L)) {  // # nocov start: out of memory
    __atomic_store_n(&se.fail, 1, __ATOMIC_RELAXED);
    free(Xc); free(perm); free(L); ws_free(&ws);
    return NULL;
  }                                                                                  // # nocov end
  double *own_S = ws.S;

  for (;;) {
    int b = __atomic_fetch_add(&se.next, 1, __ATOMIC_RELAXED);
    if (b >= se.B) break;
    if (__atomic_load_n(&se.fail, __ATOMIC_RELAXED)) break;

    se_sub_t *st = se.state + b;
    int *rows = se.drawn + (size_t) b * m;
    if (k == 0) se_draw(b, rows, perm);

    ws.S = se.store_S ? st->S : own_S;
    if (need_cor) se_cor(se.Z, n, D, rows, m, &ws, Xc);
    if (se.estimator == SE_GLASSO) ws.C = st->warm;
    else                           ws.W = st->warm;
    if (k == 0) se_start(&ws, se.estimator);

    ws.n_nonconv = 0;
    if (se_step(&ws, se.estimator, se.lambda[k], se.pen_diag, se.max_iter, se.tol, L)) {
      se.fail_at[b] = k;
      continue;
    }
    if (ws.n_nonconv)
      __atomic_fetch_add(se.nonconv + k, ws.n_nonconv, __ATOMIC_RELAXED);
    se_count(&ws, k);
  }

  ws.S = own_S;
  ws.C = NULL;
  ws.W = NULL;
  free(Xc); free(perm); free(L); ws_free(&ws);
  return NULL;
}



//======================================================
// R interface: the clr of x + pseudocount, dense, samples x features.
//======================================================
SEXP C_spiec_easi_clr (SEXP sexp_counts, SEXP sexp_margin, SEXP sexp_pc,
                       SEXP sexp_n_threads) {
  da_table_t t;
  da_table_init(sexp_counts, sexp_margin, 2, asReal(sexp_pc),
                asInteger(sexp_n_threads), &t);
  SEXP res = PROTECT(allocMatrix(REALSXP, t.n, t.D));
  double *z = REAL(res);
  for (int f = 0; f < t.D; f++) da_table_column(&t, f, z + (size_t) f * t.n);
  UNPROTECT(1);
  return res;
}



//======================================================
// R interface: the lambda path and the StARS edge counts.
//
// Z          n x D clr values
// lambda     the path (decreasing), or NULL for n_lambdas values from
//            the largest |correlation| down to ratio times it
// subs       m x B integer matrix of 0-based sample indices, or NULL to
//            draw B subsamples of m with PCG from `seed`
// cap        StARS's cap: stop after the first lambda whose monotonized
//            instability is above it (unless `full`)
// full       fit the whole path (for the tests)
// state_bytes  the most memory for the subsamples' saved states, to run
//            by rounds
//
// Returns list(lambda, counts (npairs x L), subsamples (m x B), nonconv
// (L: fits that hit max_iter at each lambda), n_fit (the lambdas fitted on
// every subsample; counts and nonconv are 0 after them), stop (0: the end
// of the path, 1: the cap, 2: a fit failed at lambda n_fit + 1), fail (1:
// memory), n_const (full data)).
//======================================================
SEXP C_spiec_easi_stars (
    SEXP sexp_Z, SEXP sexp_lambda, SEXP sexp_n_lambdas, SEXP sexp_ratio,
    SEXP sexp_subs, SEXP sexp_B, SEXP sexp_m, SEXP sexp_seed,
    SEXP sexp_estimator, SEXP sexp_rule_and, SEXP sexp_pen_diag,
    SEXP sexp_max_iter, SEXP sexp_tol, SEXP sexp_cap, SEXP sexp_full,
    SEXP sexp_state_bytes, SEXP sexp_n_threads ) {

  int n = nrows(sexp_Z), D = ncols(sexp_Z);
  int estimator = asInteger(sexp_estimator);
  int B = isNull(sexp_subs) ? asInteger(sexp_B) : ncols(sexp_subs);
  int m = isNull(sexp_subs) ? asInteger(sexp_m) : nrows(sexp_subs);
  double cap = asReal(sexp_cap);
  int full = asLogical(sexp_full) == TRUE;
  int n_threads = asInteger(sexp_n_threads);
  if (n_threads < 1) n_threads = 1;

  // The full data's correlations: the lambda path, and constant features.
  se_ws_t ws;
  if (ws_alloc(&ws, D, SE_MB, WS_S)) error("Memory allocation failed.");  // # nocov
  double *Xc = (double *) malloc((size_t) n * D * sizeof(double));
  if (!Xc) { ws_free(&ws); error("Memory allocation failed."); }  // # nocov
  se_cor(REAL(sexp_Z), n, D, NULL, n, &ws, Xc);
  free(Xc);
  double lmax = se_lambda_max(ws.S, D);
  int n_const = ws.n_const;
  ws_free(&ws);

  SEXP sexp_path;
  if (isNull(sexp_lambda)) {
    int L = asInteger(sexp_n_lambdas);
    double ratio = asReal(sexp_ratio);
    sexp_path = PROTECT(allocVector(REALSXP, L));
    double *lp = REAL(sexp_path), a = log(lmax), b = log(lmax * ratio);
    // R's exp(seq(log(max), log(min), length.out = L))
    if (L == 1) lp[0] = lmax;
    else {
      double by = (b - a) / (L - 1);
      for (int k = 0; k < L - 1; k++) lp[k] = exp(a + k * by);
      lp[L - 1] = exp(b);
    }
  } else {
    sexp_path = PROTECT(duplicate(sexp_lambda));
  }
  int L = length(sexp_path);

  size_t npairs = (size_t) D * (D - 1) / 2;
  SEXP sexp_counts = PROTECT(allocMatrix(INTSXP, (int) npairs, L));
  memset(INTEGER(sexp_counts), 0, npairs * L * sizeof(int));
  SEXP sexp_drawn = PROTECT(allocMatrix(INTSXP, m, B));
  SEXP sexp_nc    = PROTECT(allocVector(INTSXP, L));
  memset(INTEGER(sexp_nc), 0, (size_t) L * sizeof(int));
  int *fail_at = (int *) R_alloc((size_t) B, sizeof(int));
  for (int b = 0; b < B; b++) fail_at[b] = L;

  se.Z = REAL(sexp_Z); se.n = n; se.D = D; se.m = m; se.B = B; se.L = L;
  se.estimator = estimator;
  se.rule_and  = asInteger(sexp_rule_and);
  se.pen_diag  = asInteger(sexp_pen_diag);
  se.max_iter  = asInteger(sexp_max_iter);
  se.tol       = asReal(sexp_tol);
  se.lambda    = REAL(sexp_path);
  se.subs      = isNull(sexp_subs) ? NULL : INTEGER(sexp_subs);
  se.seed      = (uint64_t) asInteger(sexp_seed);
  se.counts    = INTEGER(sexp_counts);
  se.drawn     = INTEGER(sexp_drawn);
  se.nonconv   = INTEGER(sexp_nc);
  se.fail_at   = fail_at;
  se.fail = 0;

  int nt = n_threads < B ? n_threads : B;
  if (nt < 1) nt = 1;

  double DD8 = (double) D * D * sizeof(double);
  double state_bytes = asReal(sexp_state_bytes);
  int by_rounds = (double) B * DD8 <= state_bytes;
  int n_fit = 0, stop = 0;
  double mono = -1;

  if (by_rounds) {

    se.store_S = 2.0 * B * DD8 <= state_bytes;
    se.state   = (se_sub_t *) R_alloc((size_t) B, sizeof(se_sub_t));
    for (int b = 0; b < B; b++) {
      se.state[b].warm = (double *) R_alloc((size_t) D * D, sizeof(double));
      se.state[b].S    = se.store_S ?
        (double *) R_alloc((size_t) D * D, sizeof(double)) : NULL;
    }

    for (int k = 0; k < L; k++) {
      se.k = k; se.next = 0;
      run_parallel(se_round_worker, nt, nt > 1 ? 100 : 1);
      if (se.fail) break;
      int failed = 0;
      for (int b = 0; b < B; b++) if (fail_at[b] == k) failed = 1;
      if (failed) {
        // The other subsamples' counts at this lambda are left out too.
        memset(INTEGER(sexp_counts) + (size_t) k * npairs, 0, npairs * sizeof(int));
        INTEGER(sexp_nc)[k] = 0;
        stop = 2;
        break;
      }
      n_fit = k + 1;
      double raw = se_instability(INTEGER(sexp_counts) + (size_t) k * npairs, npairs, B);
      if (raw > mono) mono = raw;
      if (!full && mono > cap) { stop = 1; break; }
      R_CheckUserInterrupt();
    }

  } else {

    se.next = 0;
    run_parallel(se_worker, nt, nt > 1 ? 100 : 1);

    // The same cut as by rounds.
    int n_ok = L;
    for (int b = 0; b < B; b++) if (fail_at[b] < n_ok) n_ok = fail_at[b];
    for (int k = 0; k < n_ok; k++) {
      n_fit = k + 1;
      double raw = se_instability(INTEGER(sexp_counts) + (size_t) k * npairs, npairs, B);
      if (raw > mono) mono = raw;
      if (!full && mono > cap) { stop = 1; break; }
    }
    if (stop == 0 && n_ok < L) stop = 2;
    memset(INTEGER(sexp_counts) + (size_t) n_fit * npairs, 0,
           (size_t) (L - n_fit) * npairs * sizeof(int));
    memset(INTEGER(sexp_nc) + n_fit, 0, (size_t) (L - n_fit) * sizeof(int));
  }

  SEXP res = PROTECT(allocVector(VECSXP, 8));
  SET_VECTOR_ELT(res, 0, sexp_path);
  SET_VECTOR_ELT(res, 1, sexp_counts);
  SET_VECTOR_ELT(res, 2, sexp_drawn);
  SET_VECTOR_ELT(res, 3, sexp_nc);
  SET_VECTOR_ELT(res, 4, ScalarInteger(n_fit));
  SET_VECTOR_ELT(res, 5, ScalarInteger(stop));
  SET_VECTOR_ELT(res, 6, ScalarInteger(se.fail));
  SET_VECTOR_ELT(res, 7, ScalarInteger(n_const));
  SEXP nms = PROTECT(allocVector(STRSXP, 8));
  const char *nm[] = { "lambda", "counts", "subsamples", "nonconv", "n_fit", "stop", "fail", "n_const" };
  for (int i = 0; i < 8; i++) SET_STRING_ELT(nms, i, mkChar(nm[i]));
  setAttrib(res, R_NamesSymbol, nms);
  UNPROTECT(6);
  return res;
}



//======================================================
// R interface: the full-data fit down the path `lambda`, warm started.
// Returns list(weights (packed, at the last lambda), constant (D
// logical), nonconv (L), n_fit (the lambdas fitted before one failed;
// the weights are NA unless all were), and with `details`: path (D x D x L
// matrices: the precision for glasso, the coefficients for MB, column i
// = node i), cov (glasso: D x D x L)).
//======================================================
SEXP C_spiec_easi_fit (
    SEXP sexp_Z, SEXP sexp_lambda, SEXP sexp_estimator, SEXP sexp_rule_and,
    SEXP sexp_pen_diag, SEXP sexp_max_iter, SEXP sexp_tol, SEXP sexp_details ) {

  int n = nrows(sexp_Z), D = ncols(sexp_Z), L = length(sexp_lambda);
  int estimator = asInteger(sexp_estimator);
  int rule_and  = asInteger(sexp_rule_and);
  int pen_diag  = asInteger(sexp_pen_diag);
  int max_iter  = asInteger(sexp_max_iter);
  double tol    = asReal(sexp_tol);
  int details   = asLogical(sexp_details) == TRUE;
  const double *lambda = REAL(sexp_lambda);
  size_t DD = (size_t) D * D, npairs = (size_t) D * (D - 1) / 2;

  // R's allocations first, so that none can fail while memory of our own
  // is held.
  SEXP sexp_w     = PROTECT(allocVector(REALSXP, (R_xlen_t) npairs));
  SEXP sexp_const = PROTECT(allocVector(LGLSXP, D));
  SEXP sexp_nc    = PROTECT(allocVector(INTSXP, L));
  memset(INTEGER(sexp_nc), 0, (size_t) L * sizeof(int));
  SEXP dims       = PROTECT(allocVector(INTSXP, 3));
  INTEGER(dims)[0] = D; INTEGER(dims)[1] = D; INTEGER(dims)[2] = details ? L : 0;
  SEXP sexp_path  = PROTECT(allocArray(REALSXP, dims));
  if (!(details && estimator == SE_GLASSO)) INTEGER(dims)[2] = 0;
  SEXP sexp_cov   = PROTECT(allocArray(REALSXP, dims));
  SEXP res        = PROTECT(allocVector(VECSXP, 6));
  SEXP nms        = PROTECT(allocVector(STRSXP, 6));

  se_ws_t ws;
  if (ws_alloc(&ws, D, estimator, WS_S | WS_STATE)) error("Memory allocation failed.");  // # nocov
  double *Xc = (double *) malloc((size_t) n * D * sizeof(double));
  double *Lw = estimator == SE_GLASSO ? (double *) malloc(DD * sizeof(double)) : NULL;
  if (!Xc || (estimator == SE_GLASSO && !Lw)) {    // # nocov start
    free(Xc); free(Lw); ws_free(&ws);
    error("Memory allocation failed.");
  }                                                // # nocov end

  se_cor(REAL(sexp_Z), n, D, NULL, n, &ws, Xc);
  free(Xc);
  for (int j = 0; j < D; j++) LOGICAL(sexp_const)[j] = ws.constant[j];

  se_start(&ws, estimator);
  int n_fit = L;
  for (int k = 0; k < L; k++) {
    ws.n_nonconv = 0;
    if (se_step(&ws, estimator, lambda[k], pen_diag, max_iter, tol, Lw)) { n_fit = k; break; }
    INTEGER(sexp_nc)[k] = ws.n_nonconv;
    if (details) {
      memcpy(REAL(sexp_path) + k * DD, estimator == SE_GLASSO ? ws.P : ws.W, DD * sizeof(double));
      if (estimator == SE_GLASSO) memcpy(REAL(sexp_cov) + k * DD, ws.C, DD * sizeof(double));
    }
  }
  int fail = n_fit < L;
  if (details && fail) {
    for (size_t e = (size_t) n_fit * DD; e < (size_t) L * DD; e++) {
      REAL(sexp_path)[e] = NA_REAL;
      if (estimator == SE_GLASSO) REAL(sexp_cov)[e] = NA_REAL;
    }
  }

  double *wt = REAL(sexp_w);
  if (!fail) {
    for (int j = 0; j < D; j++) {
      size_t base = dist_col_start(j, D);
      for (int i = j + 1; i < D; i++) {
        double v = 0;
        if (se_edge(&ws, estimator, rule_and, i, j)) {
          if (estimator == SE_GLASSO) {
            v = -ws.P[i + (size_t) j * D] /
              sqrt(ws.P[i + (size_t) i * D] * ws.P[j + (size_t) j * D]);
          } else {
            // SpiecEasi's symBeta(mode = "ave")
            v = (ws.W[j + (size_t) i * D] + ws.W[i + (size_t) j * D]) / 2;
          }
        }
        wt[base + (i - j - 1)] = v;
      }
    }
  } else {
    for (size_t k = 0; k < npairs; k++) wt[k] = NA_REAL;
  }

  free(Lw);
  ws_free(&ws);

  SET_VECTOR_ELT(res, 0, sexp_w);
  SET_VECTOR_ELT(res, 1, sexp_const);
  SET_VECTOR_ELT(res, 2, sexp_nc);
  SET_VECTOR_ELT(res, 3, ScalarInteger(n_fit));
  SET_VECTOR_ELT(res, 4, sexp_path);
  SET_VECTOR_ELT(res, 5, sexp_cov);
  const char *nm[] = { "weights", "constant", "nonconv", "n_fit", "path", "cov" };
  for (int i = 0; i < 6; i++) SET_STRING_ELT(nms, i, mkChar(nm[i]));
  setAttrib(res, R_NamesSymbol, nms);
  UNPROTECT(8);
  return res;
}



//======================================================
// R interface, for the tests: scikit-learn's graphical_lasso(S, alpha,
// tol, enet_tol) (pen_diag = 0) on a given S, from cov_init (NULL: S),
// and one lasso on a Gram matrix. Returns list(covariance, precision, fail, n_nonconv).
//======================================================
SEXP C_se_glasso (SEXP sexp_S, SEXP sexp_alpha, SEXP sexp_pen_diag,
                  SEXP sexp_max_iter, SEXP sexp_tol, SEXP sexp_enet_tol,
                  SEXP sexp_cov_init) {
  int D = nrows(sexp_S);
  size_t DD = (size_t) D * D;
  se_ws_t ws;
  if (ws_alloc(&ws, D, SE_GLASSO, WS_S | WS_STATE)) error("Memory allocation failed.");  // # nocov
  double *Lw = (double *) malloc(DD * sizeof(double));
  if (!Lw) { ws_free(&ws); error("Memory allocation failed."); }  // # nocov
  memcpy(ws.S, REAL(sexp_S), DD * sizeof(double));
  memcpy(ws.C, isNull(sexp_cov_init) ? REAL(sexp_S) : REAL(sexp_cov_init), DD * sizeof(double));
  ws.n_nonconv = 0;
  int fail = glasso_fit(&ws, asReal(sexp_alpha), asInteger(sexp_pen_diag),
                        asInteger(sexp_max_iter), asReal(sexp_tol),
                        asReal(sexp_enet_tol), Lw);
  SEXP sC = PROTECT(allocMatrix(REALSXP, D, D));
  SEXP sP = PROTECT(allocMatrix(REALSXP, D, D));
  memcpy(REAL(sC), ws.C, DD * sizeof(double));
  memcpy(REAL(sP), ws.P, DD * sizeof(double));
  int nnc = ws.n_nonconv;
  free(Lw); ws_free(&ws);
  SEXP res = PROTECT(allocVector(VECSXP, 4));
  SET_VECTOR_ELT(res, 0, sC);
  SET_VECTOR_ELT(res, 1, sP);
  SET_VECTOR_ELT(res, 2, ScalarInteger(fail));
  SET_VECTOR_ELT(res, 3, ScalarInteger(nnc));
  UNPROTECT(3);
  return res;
}


SEXP C_se_lasso_gram (SEXP sexp_Q, SEXP sexp_q, SEXP sexp_y_norm2,
                      SEXP sexp_alpha, SEXP sexp_max_iter, SEXP sexp_tol) {
  int p = nrows(sexp_Q);
  se_ws_t ws;
  if (ws_alloc(&ws, p + 1, SE_MB, WS_S | WS_STATE)) error("Memory allocation failed.");  // # nocov
  SEXP res = PROTECT(allocVector(REALSXP, p + 1));
  double *w = REAL(res);
  memset(w, 0, (size_t) (p + 1) * sizeof(double));
  w[p] = cd_gram(p, w, asReal(sexp_alpha), REAL(sexp_Q), REAL(sexp_q),
                 asReal(sexp_y_norm2), asInteger(sexp_max_iter), asReal(sexp_tol), &ws);
  ws_free(&ws);
  UNPROTECT(1);
  return res;
}
