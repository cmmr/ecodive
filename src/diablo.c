// Copyright (c) 2026 ecodive authors
// Licensed under the MIT License: https://opensource.org/license/mit


/*
 * DIABLO (diablo()): multi-block sparse PLS discriminant analysis, and its
 * cross-validation (diablo_tune()). Written from Singh et al. (2019),
 * Tenenhaus et al. (2014; SGCCA), Tenenhaus & Tenenhaus (2011; RGCCA) and
 * Lê Cao et al. (2011): a clean-room implementation. mixOmics'
 * block.splsda() (AGPL-3) was run only to compare outputs; its source was
 * not read. What the papers leave open was settled from those outputs
 * (see the plan's "Decisions made while implementing").
 *
 * Blocks X_1 .. X_Q (each centred and scaled: pca.c's matrix-free table A_q)
 * and the centred, scaled dummy matrix Y (n x g) of the groups form J = Q + 1
 * blocks, linked by the symmetric design matrix C (J x J, zero diagonal;
 * every X-Y link is 1). Component h maximises
 *
 *     sum_{j != k} c_jk cov(X_j a_j, X_k a_k),   |a_j| = 1,
 *
 * with keep_j non-zero entries in a_j (none dropped for Y), by SGCCA's
 * block relaxation with the Horst scheme:
 *
 *   1. Start: a_q is the top left singular vector u_q of M_q = X_q' Y (q <=
 *      Q), and a_Y the top right singular vector of M_1. The pairs (u_q,
 *      v_q) are signed so that v_q' v_1 >= 0, so that the blocks start
 *      pointing the same way.
 *   2. y_j = X_j a_j.
 *   3. For j = 1 .. J in turn (using the blocks already updated):
 *        z_j = sum_{k != j} c_jk y_k,
 *        a_j = S(X_j' z_j) / |S(X_j' z_j)|  (S: spls_soft_threshold(), as
 *              splsda()'s; Y: no thresholding),
 *        y_j = X_j a_j.
 *   4. Stop once max_j |a_j - a_j,old|^2 < tol, or after max_iters sweeps.
 *
 * Then each X block is deflated on its own variate t_q = y_q
 * (X_q <- X_q - t_q p_q', p_q = X_q' t_q / t_q' t_q), and Y on the average
 * of the X blocks' regression deflations:
 *
 *     Y <- Y - (1/Q) sum_q t_q (t_q' Y) / (t_q' t_q).
 *
 * X_q is never formed: plsda.c's pls_x_t keeps T and P and applies them
 * through pca.c's products, so sparse tables stay sparse.
 *
 * Threads. A fit (C_diablo()) runs its products threaded, with fixed-order
 * sums (pca.c). Cross-validation (C_diablo_cv()) fits components 1 .. h-1
 * of one fold that way, then component h once for each combination of
 * candidate keeps, one combination per task through run_parallel(): each
 * task works serially on its own copies of T, P and Y, with its own
 * scratch (pca_mult_ws() / pca_cross_ws()), and reads the shared tables.
 * Every task's arithmetic is the same whichever thread runs it, so results
 * are identical for any number of threads.
 */

#include "ecodive.h"

#include <float.h> // DBL_EPSILON


//======================================================
// One component's workspace. a, y, v: J pointers each.
// For the fit, the products are threaded (n_threads in
// each pls_x_t); for a cross-validation task, serial,
// with the task's own scratch.
//======================================================
typedef struct {
  int        Q, n, g, max_iters;
  double     tol;
  const double *C;  // J x J design.
  pls_x_t   *x;     // Q deflated blocks.
  double    *Y;     // n x g, deflated in place.
  double   **a;     // Weights: p_q each, then g.
  double   **y;     // Variates: n each.
  double   **a0;    // Previous weights.
  double   **v;     // p_q (or g) scratch.
  double    *work;  // max p scratch.
  double    *z;     // n
  double    *M;     // max p x g
  double    *G;     // g x g, then g vals, g x g vecs, 2g tmp.
  double     sv1;   // The first component's start: top singular value of M_1.
} dbl_ws_t;


static size_t ws_doubles(int Q, int n, int g, const int *p) {
  size_t s = 0, pmax = (size_t) g;
  for (int q = 0; q < Q; q++) {
    s += 3 * (size_t) p[q];
    if ((size_t) p[q] > pmax) pmax = p[q];
  }
  s += 3 * (size_t) g;                 // a, a0, v for Y
  s += (size_t) (Q + 1) * n;           // y
  s += pmax + n + pmax * g;            // work, z, M
  s += 2 * (size_t) g * g + 3 * (size_t) g + 8;
  s += (size_t) n * g;                 // Y
  return s;
}

// Carves `mem` (ws_doubles() long) and `ptrs` (4 (Q + 1)
// pointers) into ws.
static void ws_carve(dbl_ws_t *ws, int Q, int n, int g, const int *p,
                     double *mem, double **ptrs) {
  int J = Q + 1;
  ws->Q = Q; ws->n = n; ws->g = g;
  ws->a  = ptrs;
  ws->y  = ptrs + J;
  ws->a0 = ptrs + 2 * J;
  ws->v  = ptrs + 3 * J;
  size_t pmax = (size_t) g;
  for (int j = 0; j < J; j++) {
    int len = (j < Q) ? p[j] : g;
    if ((size_t) len > pmax) pmax = len;
    ws->a[j]  = mem; mem += len;
    ws->a0[j] = mem; mem += len;
    ws->v[j]  = mem; mem += len;
    ws->y[j]  = mem; mem += n;
  }
  ws->work = mem; mem += pmax;
  ws->z    = mem; mem += n;
  ws->M    = mem; mem += pmax * g;
  ws->G    = mem; mem += 2 * (size_t) g * g + 3 * (size_t) g + 8;
  ws->Y    = mem;
}


// y = X_j a_j (Y's block: Y a_Y).
static void block_mult(dbl_ws_t *ws, int j) {
  int n = ws->n, g = ws->g;
  if (j < ws->Q) { pls_x_mult(ws->x + j, ws->a[j], ws->y[j]); return; }
  double *y = ws->y[j];
  for (int i = 0; i < n; i++) {
    double s = 0;
    for (int c = 0; c < g; c++) s += ws->Y[(size_t) c * n + i] * ws->a[j][c];
    y[i] = s;
  }
}

// v = X_j' z (p_j), or Y' z (g).
static void block_cross(dbl_ws_t *ws, int j, const double *z, double *v) {
  int n = ws->n, g = ws->g;
  if (j < ws->Q) { pls_xt_mult(ws->x + j, z, 1, v); return; }
  for (int c = 0; c < g; c++) v[c] = lz_dot(ws->Y + (size_t) c * n, z, n);
}


// Top singular triplet of M = X_q' Y (p x g): u (p),
// v (g); returns the singular value (0: u and v are 0).
static double top_pair(dbl_ws_t *ws, int q, double *u, double *v) {

  int     p = ws->x[q].p, g = ws->g;
  double *M = ws->M, *G = ws->G;
  double *vals = G + (size_t) g * g, *vecs = vals + g, *tmp = vecs + (size_t) g * g;

  pls_xt_mult(ws->x + q, ws->Y, g, M);

  for (int a = 0; a < g; a++)
    for (int b = a; b < g; b++)
      G[(size_t) a * g + b] = G[(size_t) b * g + a] =
        lz_dot(M + (size_t) a * p, M + (size_t) b * p, p);

  if (g == 1) { vals[0] = G[0]; vecs[0] = 1; }
  else if (lz_sym_eigen(G, g, vals, vecs, tmp)) return -1; // # nocov

  for (int j = 0; j < p; j++) {
    double s = 0;
    for (int a = 0; a < g; a++) s += M[(size_t) a * p + j] * vecs[a];
    u[j] = s;
  }
  double nu = sqrt(lz_dot(u, u, p));
  if (!(nu > 0)) {
    memset(u, 0, (size_t) p * sizeof(double));
    memset(v, 0, (size_t) g * sizeof(double));
    return 0;
  }
  for (int j = 0; j < p; j++) u[j] /= nu;
  for (int a = 0; a < g; a++) v[a] = vecs[a];
  return nu;
}


//======================================================
// Fits the next component with keep[q] features per X
// block. Returns 1 if fitted, 0 if what is left has no
// covariance with Y (nothing deflated), -1 on a failed
// eigen-decomposition. The variates are in ws->y and
// the weights in ws->a; *iters and *conv are set. Does
// not deflate: see dbl_deflate().
//======================================================
static int dbl_component(dbl_ws_t *ws, const int *keep, int first, int *iters, int *conv) {

  int Q = ws->Q, J = Q + 1, n = ws->n, g = ws->g;
  const double *C = ws->C;

  *iters = 0;
  *conv  = 1;

  // Columns of Y that are all but 0 become 0 (as splsda.c).
  for (int c = 0; c < g; c++) {
    double *yc = ws->Y + (size_t) c * n;
    int zero = 1;
    for (int i = 0; i < n && zero; i++) if (!(fabs(yc[i]) < 10 * DBL_EPSILON)) zero = 0;
    if (zero) memset(yc, 0, (size_t) n * sizeof(double));
  }

  // Start: each block's top singular pair with Y.
  double *v1 = ws->v[Q]; // g
  for (int q = 0; q < Q; q++) {
    double *vq = (q == 0) ? v1 : ws->a0[Q];
    double  s  = top_pair(ws, q, ws->a[q], vq);
    if (s < 0) return -1; // # nocov
    if (q == 0) {
      if (first) ws->sv1 = s;
      if (!(s > 0) || s <= sqrt(DBL_EPSILON) * ws->sv1) return 0;
      memcpy(ws->a[Q], v1, (size_t) g * sizeof(double));
    }
    else if (lz_dot(vq, v1, g) < 0) {
      int p = ws->x[q].p;
      for (int j = 0; j < p; j++) ws->a[q][j] = -ws->a[q][j];
    }
  }
  for (int j = 0; j < J; j++) block_mult(ws, j);

  // Block relaxation.
  *conv = 0;
  for (int it = 1; it <= ws->max_iters; it++) {

    double dmax = 0;

    for (int j = 0; j < J; j++) {

      int     len = (j < Q) ? ws->x[j].p : g;
      double *z   = ws->z, *v = ws->v[j], *a = ws->a[j];

      memset(z, 0, (size_t) n * sizeof(double));
      for (int k = 0; k < J; k++) {
        double c = C[(size_t) k * J + j];
        if (k == j || c == 0) continue;
        const double *yk = ws->y[k];
        for (int i = 0; i < n; i++) z[i] += c * yk[i];
      }

      block_cross(ws, j, z, v);
      if (j < Q) spls_soft_threshold(v, len, keep[j], ws->work);
      double nv = sqrt(lz_dot(v, v, len));
      if (!(nv > 0)) return 0;

      double d = 0;
      for (int e = 0; e < len; e++) {
        double u = v[e] / nv;
        d   += (u - a[e]) * (u - a[e]);
        a[e] = u;
      }
      if (d > dmax) dmax = d;
      block_mult(ws, j);
    }

    *iters = it;
    if (dmax < ws->tol) { *conv = 1; break; }
  }

  for (int q = 0; q < Q; q++)
    if (!(lz_dot(ws->y[q], ws->y[q], n) > 0)) return 0; // # nocov

  return 1;
}


// Deflates each X block on its own variate (pl: the
// loadings, p_q each) and Y on the average of their
// regression deflations.
static void dbl_deflate(dbl_ws_t *ws, double **pl) {

  int Q = ws->Q, n = ws->n, g = ws->g;
  double *Y = ws->Y, *d = ws->z;

  for (int c = 0; c < g; c++) {
    double *yc = Y + (size_t) c * n;
    double  acc;
    for (int i = 0; i < n; i++) d[i] = 0;
    for (int q = 0; q < Q; q++) {
      const double *t = ws->y[q];
      double tt = lz_dot(t, t, n);
      acc = lz_dot(t, yc, n) / tt;
      for (int i = 0; i < n; i++) d[i] += t[i] * acc;
    }
    for (int i = 0; i < n; i++) yc[i] -= d[i] / Q;
  }

  for (int q = 0; q < Q; q++) {
    pls_x_t      *x = ws->x + q;
    const double *t = ws->y[q];
    double tt = lz_dot(t, t, n);
    pls_xt_mult(x, t, 1, pl[q]);
    for (int j = 0; j < x->p; j++) pl[q][j] /= tt;
    pls_x_deflate(x, t, pl[q]);
  }
}


//======================================================
// Reading the R arguments.
//======================================================
typedef struct {
  int          Q;
  pca_table_t *tbl;
  int         *p;
  double      *total;
} blocks_t;

static void read_blocks(
    blocks_t *b, SEXP sexp_counts, SEXP sexp_margins, SEXP sexp_norms,
    SEXP sexp_pcs, SEXP sexp_scales, int n_threads ) {

  int Q = length(sexp_counts);
  b->Q     = Q;
  b->tbl   = (pca_table_t *) R_alloc(Q, sizeof(pca_table_t));
  b->p     = (int *)         R_alloc(Q, sizeof(int));
  b->total = (double *)      R_alloc(Q, sizeof(double));

  for (int q = 0; q < Q; q++) {
    SEXP m = PROTECT(ScalarInteger(INTEGER(sexp_margins)[q]));
    b->total[q] = pca_table_init(
      VECTOR_ELT(sexp_counts, q), m, INTEGER(sexp_norms)[q],
      REAL(sexp_pcs)[q], LOGICAL(sexp_scales)[q] == TRUE, n_threads, b->tbl + q );
    UNPROTECT(1);
    b->p[q] = b->tbl[q].p;
  }
}

static int args_ok(SEXP counts, SEXP margins, SEXP norms, SEXP pcs, SEXP scales) {
  int Q = length(counts);
  return Q >= 1 && isNewList(counts) && isInteger(margins) && isInteger(norms) &&
         isReal(pcs) && isLogical(scales) && length(margins) == Q &&
         length(norms) == Q && length(pcs) == Q && length(scales) == Q;
}


//======================================================
// R interface: the fit. counts: a list of the Q blocks
// (any table type); margins, norms, pseudocounts,
// scales: one per block; Y (n x g) the centred (and
// scaled) dummy matrix; keep: Q x k integer matrix;
// design: (Q + 1) x (Q + 1).
//
// Returns list(blocks, y_weights (g x k'), y_scores
// (n x k'), n_iters (k'), converged (k')), blocks being
// a list with, per block, list(scores (n x k'),
// weights (p x k'), loadings (p x k'), eig (k'), total,
// center (p), weight (p), ss (p: each column's sum of
// squares in the centred, scaled table), y_cross (p x g:
// the table's cross-product with Y)), for the k' <= k components
// fitted. Each component's signs follow the first
// block's largest score (positive), for every block
// and Y together.
//======================================================
SEXP C_diablo(
    SEXP sexp_counts, SEXP sexp_margins, SEXP sexp_norms, SEXP sexp_pcs,
    SEXP sexp_scales, SEXP sexp_y, SEXP sexp_keep, SEXP sexp_design,
    SEXP sexp_max_iters, SEXP sexp_tol, SEXP sexp_n_threads ) {

  int    max_iters = asInteger(sexp_max_iters);
  double tol       = asReal(sexp_tol);
  int    n_threads = asInteger(sexp_n_threads);
  int    Q         = length(sexp_counts);
  int    J         = Q + 1;
  int    g         = ncols(sexp_y);
  int    max_k     = ncols(sexp_keep);

  if (!args_ok(sexp_counts, sexp_margins, sexp_norms, sexp_pcs, sexp_scales) ||
      !isReal(sexp_y) || !isInteger(sexp_keep) || nrows(sexp_keep) != Q ||
      max_k < 1 || !isReal(sexp_design) || nrows(sexp_design) != J ||
      ncols(sexp_design) != J || g < 1 || max_iters < 1 || n_threads < 1)
    error("Invalid arguments to C_diablo()."); // # nocov

  init_n_ptrs(10 * Q + 10);

  blocks_t b;
  read_blocks(&b, sexp_counts, sexp_margins, sexp_norms, sexp_pcs, sexp_scales, n_threads);
  int n = b.tbl[0].n;
  for (int q = 1; q < Q; q++)
    if (b.tbl[q].n != n) { free_all(); error("Invalid arguments to C_diablo()."); } // # nocov
  if (nrows(sexp_y) != n) { free_all(); error("Invalid arguments to C_diablo()."); } // # nocov

  pls_x_t *x = (pls_x_t *) R_alloc(Q, sizeof(pls_x_t));
  for (int q = 0; q < Q; q++) {
    pls_x_t xq = {
      .n = n, .p = b.p[q], .k = 0, .max_k = max_k, .n_threads = n_threads,
      .tbl = b.tbl + q, .scratch = NULL,
      .T = (double *) R_alloc((size_t) n * max_k, sizeof(double)),
      .P = (double *) R_alloc((size_t) b.p[q] * max_k, sizeof(double)) };
    x[q] = xq;
  }

  dbl_ws_t ws;
  double  *mem  = (double *)  R_alloc(ws_doubles(Q, n, g, b.p), sizeof(double));
  double **ptrs = (double **) R_alloc((size_t) 4 * J, sizeof(double *));
  ws_carve(&ws, Q, n, g, b.p, mem, ptrs);
  ws.max_iters = max_iters;
  ws.tol       = tol;
  ws.C         = REAL(sexp_design);
  ws.x         = x;
  ws.sv1       = 0;
  memcpy(ws.Y, REAL(sexp_y), (size_t) n * g * sizeof(double));

  // Per component: weights W_q, Y weights, Y scores.
  double **W  = (double **) R_alloc(Q, sizeof(double *));
  double **pl = (double **) R_alloc(Q, sizeof(double *));
  for (int q = 0; q < Q; q++) {
    W[q]  = (double *) R_alloc((size_t) b.p[q] * max_k, sizeof(double));
    pl[q] = (double *) R_alloc(b.p[q], sizeof(double));
  }
  double *AY  = (double *) R_alloc((size_t) g * max_k, sizeof(double));
  double *U   = (double *) R_alloc((size_t) n * max_k, sizeof(double));
  int    *its = (int *)    R_alloc(max_k, sizeof(int));
  int    *cvg = (int *)    R_alloc(max_k, sizeof(int));
  int     k   = 0;

  for (int h = 0; h < max_k; h++) {
    int ok = dbl_component(&ws, INTEGER(sexp_keep) + (size_t) h * Q, h == 0, its + h, cvg + h);
    if (ok < 0) { free_all(); error("DIABLO: eigen-decomposition failed to converge."); } // # nocov
    if (ok == 0) break;
    for (int q = 0; q < Q; q++)
      memcpy(W[q] + (size_t) h * b.p[q], ws.a[q], (size_t) b.p[q] * sizeof(double));
    memcpy(AY + (size_t) h * g, ws.a[Q], (size_t) g * sizeof(double));
    memcpy(U + (size_t) h * n, ws.y[Q], (size_t) n * sizeof(double));
    dbl_deflate(&ws, pl);
    k = h + 1;
    if (user_interrupted()) { free_all(); error("Interrupted."); } // # nocov
  }


  //--------------------------------------------------
  // Results.
  //--------------------------------------------------
  double *sgn = (double *) R_alloc(k > 0 ? k : 1, sizeof(double));
  for (int h = 0; h < k; h++) {
    const double *t = x[0].T + (size_t) h * n;
    sgn[h] = (t[lz_sign_index(t, n)] < 0) ? -1 : 1;
  }

  SEXP sexp_blocks = PROTECT(allocVector(VECSXP, Q));
  const char *bnames[] = {
    "scores", "weights", "loadings", "eig", "total", "center", "weight",
    "ss", "y_cross", "" };

  for (int q = 0; q < Q; q++) {

    int p = b.p[q];
    SEXP sexp_b = PROTECT(mkNamed(VECSXP, bnames));
    SET_VECTOR_ELT(sexp_blocks, q, sexp_b);
    UNPROTECT(1);

    SEXP s_t   = allocMatrix(REALSXP, n, k); SET_VECTOR_ELT(sexp_b, 0, s_t);
    SEXP s_w   = allocMatrix(REALSXP, p, k); SET_VECTOR_ELT(sexp_b, 1, s_w);
    SEXP s_p   = allocMatrix(REALSXP, p, k); SET_VECTOR_ELT(sexp_b, 2, s_p);
    SEXP s_eig = allocVector(REALSXP, k);    SET_VECTOR_ELT(sexp_b, 3, s_eig);
    SET_VECTOR_ELT(sexp_b, 4, ScalarReal(b.total[q]));
    SEXP s_mu  = allocVector(REALSXP, p);    SET_VECTOR_ELT(sexp_b, 5, s_mu);
    SEXP s_wf  = allocVector(REALSXP, p);    SET_VECTOR_ELT(sexp_b, 6, s_wf);
    SEXP s_ss  = allocVector(REALSXP, p);    SET_VECTOR_ELT(sexp_b, 7, s_ss);
    SEXP s_yx  = allocMatrix(REALSXP, p, g); SET_VECTOR_ELT(sexp_b, 8, s_yx);

    for (int h = 0; h < k; h++) {
      const double *t  = x[q].T + (size_t) h * n;
      const double *pp = x[q].P + (size_t) h * p;
      const double *w  = W[q]   + (size_t) h * p;
      for (int i = 0; i < n; i++) REAL(s_t)[(size_t) h * n + i] = sgn[h] * t[i];
      for (int j = 0; j < p; j++) {
        REAL(s_w)[(size_t) h * p + j] = sgn[h] * w[j];
        REAL(s_p)[(size_t) h * p + j] = sgn[h] * pp[j];
      }
      REAL(s_eig)[h] = lz_dot(t, t, n) * lz_dot(pp, pp, p) / (n - 1);
    }
    pca_table_stats(b.tbl + q, REAL(s_mu), REAL(s_wf));
    pca_table_ss(b.tbl + q, REAL(s_ss));
    pca_cross(b.tbl + q, REAL(sexp_y), g, REAL(s_yx), n_threads);
  }

  SEXP sexp_ay  = PROTECT(allocMatrix(REALSXP, g, k));
  SEXP sexp_u   = PROTECT(allocMatrix(REALSXP, n, k));
  SEXP sexp_its = PROTECT(allocVector(INTSXP, k));
  SEXP sexp_cvg = PROTECT(allocVector(LGLSXP, k));
  for (int h = 0; h < k; h++) {
    for (int c = 0; c < g; c++) REAL(sexp_ay)[(size_t) h * g + c] = sgn[h] * AY[(size_t) h * g + c];
    for (int i = 0; i < n; i++) REAL(sexp_u)[(size_t) h * n + i]  = sgn[h] * U[(size_t) h * n + i];
    INTEGER(sexp_its)[h] = its[h];
    LOGICAL(sexp_cvg)[h] = cvg[h];
  }

  free_all();

  const char *names[] = { "blocks", "y_weights", "y_scores", "n_iters", "converged", "" };
  SEXP sexp_result = PROTECT(mkNamed(VECSXP, names));
  SET_VECTOR_ELT(sexp_result, 0, sexp_blocks);
  SET_VECTOR_ELT(sexp_result, 1, sexp_ay);
  SET_VECTOR_ELT(sexp_result, 2, sexp_u);
  SET_VECTOR_ELT(sexp_result, 3, sexp_its);
  SET_VECTOR_ELT(sexp_result, 4, sexp_cvg);

  UNPROTECT(6);
  return sexp_result;
}



//======================================================
// Cross-validation: one fold of diablo_tune(), for
// component h = ncol(keep_prev) + 1. Components 1 .. h-1
// are fitted once to the training blocks (keep_prev,
// Q x (h-1)), then component h once for each column of
// `combos` (Q x m), in parallel.
//======================================================

// Rotations Ws = W (P'W)^-1 (p x k): P'W is upper
// triangular, so by back-substitution.
static void dbl_rotations(const double *W, const double *P, int p, int k, double *Ws) {
  for (int b = 0; b < k; b++) {
    double *wsb = Ws + (size_t) b * p;
    memcpy(wsb, W + (size_t) b * p, (size_t) p * sizeof(double));
    for (int c = 0; c < b; c++) {
      double r = lz_dot(P + (size_t) c * p, W + (size_t) b * p, p);
      const double *wsc = Ws + (size_t) c * p;
      for (int j = 0; j < p; j++) wsb[j] -= wsc[j] * r;
    }
    double rbb = lz_dot(P + (size_t) b * p, W + (size_t) b * p, p);
    for (int j = 0; j < p; j++) wsb[j] /= rbb;
  }
}

typedef struct {
  // Shared, read-only.
  int            Q, n, g, h, m, nt, max_iters;
  double         tol, sv1;
  const double  *C;
  const int     *combos;   // Q x m
  const int     *p;
  pls_x_t       *x0;       // Q blocks after h-1 components.
  const double  *Y0;       // n x g after h-1 components.
  double       **W0;       // Q: p_q x h, the first h-1 columns filled.
  ecomatrix_t  **te;       // Q test tables.
  double       **mu, **wf; // Q: training means and 1 / sd.
  // Per thread.
  double       **mem;      // ws memory
  double      ***ptrs;     // 4 J pointers for ws, then 4 Q for the copies
  double       **xmem;     // T, P, W, Ws, scratch, projection scratch
  pls_x_t      **xs;       // Q blocks
  // Outputs (per combination c):
  double       **t_out;    // Q: n x m (component h's training scores)
  double       **test_out; // Q: nt x h x m
  double        *u_out;    // n x m (Y scores)
  int           *fit_out;  // m
} cv_job_t;

static cv_job_t *cvj;

static void *cv_worker(void *arg) {

  int thread_i  = ((worker_t *) arg)->i;
  int n_threads = ((worker_t *) arg)->n;
  cv_job_t *J0  = cvj;
  int Q = J0->Q, n = J0->n, g = J0->g, h = J0->h, nt = J0->nt;

  for (int c = thread_i; c < J0->m; c += n_threads) {

    // This thread's blocks: copies of T, P, and W.
    double  *xm  = J0->xmem[thread_i];
    pls_x_t *xs  = J0->xs[thread_i];
    double **pp  = J0->ptrs[thread_i] + 4 * (Q + 1);
    double **Wc  = pp, **Wsc = pp + Q, **pl = pp + 2 * Q, **sc = pp + 3 * Q;

    for (int q = 0; q < Q; q++) {
      int p = J0->p[q];
      xs[q]         = J0->x0[q];
      xs[q].n_threads = 1;
      xs[q].T       = xm; xm += (size_t) n * h;
      xs[q].P       = xm; xm += (size_t) p * h;
      xs[q].max_k   = h;
      xs[q].scratch = xm; xm += pca_scratch_size(xs[q].tbl);
      memcpy(xs[q].T, J0->x0[q].T, (size_t) n * (h - 1) * sizeof(double));
      memcpy(xs[q].P, J0->x0[q].P, (size_t) p * (h - 1) * sizeof(double));
      Wc[q]  = xm; xm += (size_t) p * h;
      Wsc[q] = xm; xm += (size_t) p * h;
      pl[q]  = xm; xm += p;
      sc[q]  = xm; xm += ((size_t) p + 2) * h;
      memcpy(Wc[q], J0->W0[q], (size_t) p * (h - 1) * sizeof(double));
    }

    dbl_ws_t ws;
    ws_carve(&ws, Q, n, g, J0->p, J0->mem[thread_i], J0->ptrs[thread_i]);
    ws.max_iters = J0->max_iters;
    ws.tol       = J0->tol;
    ws.C         = J0->C;
    ws.x         = xs;
    ws.sv1       = J0->sv1;
    memcpy(ws.Y, J0->Y0, (size_t) n * g * sizeof(double));

    int its, cvg;
    int ok = dbl_component(&ws, J0->combos + (size_t) c * Q, h == 1, &its, &cvg);
    J0->fit_out[c] = (ok == 1);

    if (ok == 1) {
      for (int q = 0; q < Q; q++)
        memcpy(Wc[q] + (size_t) (h - 1) * J0->p[q], ws.a[q], (size_t) J0->p[q] * sizeof(double));
      memcpy(J0->u_out + (size_t) c * n, ws.y[Q], (size_t) n * sizeof(double));
      dbl_deflate(&ws, pl);
      for (int q = 0; q < Q; q++) {
        int p = J0->p[q];
        memcpy(J0->t_out[q] + (size_t) c * n, xs[q].T + (size_t) (h - 1) * n, (size_t) n * sizeof(double));
        dbl_rotations(Wc[q], xs[q].P, p, h, Wsc[q]);
        spls_project(J0->te[q], J0->mu[q], J0->wf[q], Wsc[q], p, h,
                     J0->test_out[q] + (size_t) c * nt * h, sc[q]);
      }
    }
    else {
      for (int q = 0; q < Q; q++) {
        for (int i = 0; i < n; i++) J0->t_out[q][(size_t) c * n + i] = NA_REAL;
        for (size_t e = 0; e < (size_t) nt * h; e++)
          J0->test_out[q][(size_t) c * nt * h + e] = NA_REAL;
      }
      for (int i = 0; i < n; i++) J0->u_out[(size_t) c * n + i] = NA_REAL;
    }
  }

  return NULL;
}


//======================================================
// R interface: train, test: lists of the Q blocks'
// triplet tables (samples in rows, the same features);
// norms, pseudocounts, scales: per block; Y (n x g);
// keep_prev: Q x (h-1); combos: Q x m; design.
//
// Returns list(k (components 1..h-1 fitted), t_prev
// (list: n x (h-1) per block), u_prev (n x (h-1)),
// t (list: n x m per block), u (n x m), test (list:
// nt x h x m per block), fitted (m)).
//======================================================
SEXP C_diablo_cv(
    SEXP sexp_train, SEXP sexp_test, SEXP sexp_norms, SEXP sexp_pcs,
    SEXP sexp_scales, SEXP sexp_y, SEXP sexp_keep_prev, SEXP sexp_combos,
    SEXP sexp_design, SEXP sexp_max_iters, SEXP sexp_tol, SEXP sexp_n_threads ) {

  int    max_iters = asInteger(sexp_max_iters);
  double tol       = asReal(sexp_tol);
  int    n_threads = asInteger(sexp_n_threads);
  int    Q         = length(sexp_train);
  int    J         = Q + 1;
  int    g         = ncols(sexp_y);
  int    h1        = ncols(sexp_keep_prev);
  int    h         = h1 + 1;
  int    m         = ncols(sexp_combos);

  SEXP margins = PROTECT(allocVector(INTSXP, Q));
  for (int q = 0; q < Q; q++) INTEGER(margins)[q] = 1;

  if (!args_ok(sexp_train, margins, sexp_norms, sexp_pcs, sexp_scales) ||
      !isNewList(sexp_test) || length(sexp_test) != Q || !isReal(sexp_y) ||
      !isInteger(sexp_keep_prev) || nrows(sexp_keep_prev) != Q ||
      !isInteger(sexp_combos) || nrows(sexp_combos) != Q || m < 1 ||
      !isReal(sexp_design) || nrows(sexp_design) != J || ncols(sexp_design) != J ||
      g < 1 || max_iters < 1 || n_threads < 1)
    error("Invalid arguments to C_diablo_cv()."); // # nocov

  init_n_ptrs(20 * Q + 10);

  // Test tables first (pca_table_init() keeps pointers
  // into its own ecomatrix).
  ecomatrix_t **te = (ecomatrix_t **) R_alloc(Q, sizeof(ecomatrix_t *));
  SEXP one = PROTECT(ScalarInteger(1));
  for (int q = 0; q < Q; q++) {
    te[q] = new_ecomatrix(VECTOR_ELT(sexp_test, q), one);
    for (int e = 0; e < te[q]->nnz; e++)
      if (!R_FINITE(te[q]->val_vec[e])) {
        free_all();                                                       // # nocov
        error("`counts` must not contain NA, NaN, or infinite values.");  // # nocov
      }
    int norm = INTEGER(sexp_norms)[q];
    if (norm) normalize(te[q], norm, n_threads, REAL(sexp_pcs)[q], NULL);
  }

  blocks_t b;
  read_blocks(&b, sexp_train, margins, sexp_norms, sexp_pcs, sexp_scales, n_threads);
  int n = b.tbl[0].n, nt = te[0]->n_samples;
  for (int q = 0; q < Q; q++)
    if (b.tbl[q].n != n || te[q]->n_samples != nt || te[q]->n_otus != b.p[q]) {
      free_all();                                     // # nocov
      error("Invalid arguments to C_diablo_cv().");   // # nocov
    }
  if (nrows(sexp_y) != n) { free_all(); error("Invalid arguments to C_diablo_cv()."); } // # nocov

  double **mu = (double **) R_alloc(Q, sizeof(double *));
  double **wf = (double **) R_alloc(Q, sizeof(double *));
  pls_x_t *x  = (pls_x_t *) R_alloc(Q, sizeof(pls_x_t));
  double **W0 = (double **) R_alloc(Q, sizeof(double *));
  double **pl = (double **) R_alloc(Q, sizeof(double *));
  for (int q = 0; q < Q; q++) {
    int p = b.p[q];
    mu[q] = (double *) R_alloc(p, sizeof(double));
    wf[q] = (double *) R_alloc(p, sizeof(double));
    pca_table_stats(b.tbl + q, mu[q], wf[q]);
    pls_x_t xq = {
      .n = n, .p = p, .k = 0, .max_k = h, .n_threads = n_threads,
      .tbl = b.tbl + q, .scratch = NULL,
      .T = (double *) R_alloc((size_t) n * h, sizeof(double)),
      .P = (double *) R_alloc((size_t) p * h, sizeof(double)) };
    x[q]  = xq;
    W0[q] = (double *) R_alloc((size_t) p * h, sizeof(double));
    pl[q] = (double *) R_alloc(p, sizeof(double));
  }

  // Components 1 .. h-1.
  dbl_ws_t ws;
  double  *mem  = (double *)  R_alloc(ws_doubles(Q, n, g, b.p), sizeof(double));
  double **ptrs = (double **) R_alloc((size_t) 4 * J, sizeof(double *));
  ws_carve(&ws, Q, n, g, b.p, mem, ptrs);
  ws.max_iters = max_iters;
  ws.tol       = tol;
  ws.C         = REAL(sexp_design);
  ws.x         = x;
  ws.sv1       = 0;
  memcpy(ws.Y, REAL(sexp_y), (size_t) n * g * sizeof(double));

  SEXP sexp_tprev = PROTECT(allocVector(VECSXP, Q));
  SEXP sexp_uprev = PROTECT(allocMatrix(REALSXP, n, h1));
  for (int q = 0; q < Q; q++) SET_VECTOR_ELT(sexp_tprev, q, allocMatrix(REALSXP, n, h1));

  int k = 0, its, cvg;
  for (int a = 0; a < h1; a++) {
    int ok = dbl_component(&ws, INTEGER(sexp_keep_prev) + (size_t) a * Q, a == 0, &its, &cvg);
    if (ok < 0) { free_all(); error("DIABLO: eigen-decomposition failed to converge."); } // # nocov
    if (ok == 0) break;
    for (int q = 0; q < Q; q++)
      memcpy(W0[q] + (size_t) a * b.p[q], ws.a[q], (size_t) b.p[q] * sizeof(double));
    memcpy(REAL(sexp_uprev) + (size_t) a * n, ws.y[Q], (size_t) n * sizeof(double));
    dbl_deflate(&ws, pl);
    k = a + 1;
  }
  for (int a = 0; a < h1; a++)
    for (int q = 0; q < Q; q++)
      for (int i = 0; i < n; i++)
        REAL(VECTOR_ELT(sexp_tprev, q))[(size_t) a * n + i] =
          (a < k) ? x[q].T[(size_t) a * n + i] : NA_REAL;
  for (int a = k; a < h1; a++)
    for (int i = 0; i < n; i++) REAL(sexp_uprev)[(size_t) a * n + i] = NA_REAL;

  SEXP sexp_t   = PROTECT(allocVector(VECSXP, Q));
  SEXP sexp_tst = PROTECT(allocVector(VECSXP, Q));
  SEXP sexp_u   = PROTECT(allocMatrix(REALSXP, n, m));
  SEXP sexp_fit = PROTECT(allocVector(LGLSXP, m));
  for (int q = 0; q < Q; q++) {
    SET_VECTOR_ELT(sexp_t,   q, allocMatrix(REALSXP, n, m));
    SET_VECTOR_ELT(sexp_tst, q, alloc3DArray(REALSXP, nt, h, m));
  }

  if (k < h1) {
    for (int c = 0; c < m; c++) LOGICAL(sexp_fit)[c] = 0;
    for (int q = 0; q < Q; q++) {
      for (size_t e = 0; e < (size_t) n * m; e++) REAL(VECTOR_ELT(sexp_t, q))[e] = NA_REAL;
      for (size_t e = 0; e < (size_t) nt * h * m; e++) REAL(VECTOR_ELT(sexp_tst, q))[e] = NA_REAL;
    }
    for (size_t e = 0; e < (size_t) n * m; e++) REAL(sexp_u)[e] = NA_REAL;
  }
  else {

    // Component h, one combination per task.
    int nth = (n_threads < m) ? n_threads : m;
    if (nth < 1) nth = 1;

    size_t wsd = ws_doubles(Q, n, g, b.p), xsz = 0;
    for (int q = 0; q < Q; q++)
      xsz += (size_t) n * h + 4 * (size_t) b.p[q] * h + b.p[q] +
             ((size_t) b.p[q] + 2) * h + pca_scratch_size(b.tbl + q);

    cv_job_t jb = {
      .Q = Q, .n = n, .g = g, .h = h, .m = m, .nt = nt, .max_iters = max_iters,
      .tol = tol, .sv1 = ws.sv1, .C = REAL(sexp_design),
      .combos = INTEGER(sexp_combos), .p = b.p, .x0 = x, .Y0 = ws.Y, .W0 = W0,
      .te = te, .mu = mu, .wf = wf,
      .mem  = (double **)  R_alloc(nth, sizeof(double *)),
      .ptrs = (double ***) R_alloc(nth, sizeof(double **)),
      .xmem = (double **)  R_alloc(nth, sizeof(double *)),
      .xs   = (pls_x_t **) R_alloc(nth, sizeof(pls_x_t *)),
      .t_out    = (double **) R_alloc(Q, sizeof(double *)),
      .test_out = (double **) R_alloc(Q, sizeof(double *)),
      .u_out = REAL(sexp_u), .fit_out = LOGICAL(sexp_fit) };

    for (int i = 0; i < nth; i++) {
      jb.mem[i]  = (double *)  R_alloc(wsd, sizeof(double));
      jb.ptrs[i] = (double **) R_alloc((size_t) 4 * J + 4 * (size_t) Q, sizeof(double *));
      jb.xmem[i] = (double *)  R_alloc(xsz, sizeof(double));
      jb.xs[i]   = (pls_x_t *) R_alloc(Q, sizeof(pls_x_t));
    }
    for (int q = 0; q < Q; q++) {
      jb.t_out[q]    = REAL(VECTOR_ELT(sexp_t, q));
      jb.test_out[q] = REAL(VECTOR_ELT(sexp_tst, q));
    }

    cvj = &jb;
    run_parallel(cv_worker, nth, (nth > 1) ? 100 : 1);
    cvj = NULL;
  }

  free_all();

  const char *names[] = { "k", "t_prev", "u_prev", "t", "u", "test", "fitted", "" };
  SEXP sexp_result = PROTECT(mkNamed(VECSXP, names));
  SET_VECTOR_ELT(sexp_result, 0, ScalarInteger(k));
  SET_VECTOR_ELT(sexp_result, 1, sexp_tprev);
  SET_VECTOR_ELT(sexp_result, 2, sexp_uprev);
  SET_VECTOR_ELT(sexp_result, 3, sexp_t);
  SET_VECTOR_ELT(sexp_result, 4, sexp_u);
  SET_VECTOR_ELT(sexp_result, 5, sexp_tst);
  SET_VECTOR_ELT(sexp_result, 6, sexp_fit);

  UNPROTECT(9);
  return sexp_result;
}
