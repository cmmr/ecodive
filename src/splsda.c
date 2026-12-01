// Copyright (c) 2026 ecodive authors
// Licensed under the MIT License: https://opensource.org/license/mit


/*
 * Sparse partial least squares discriminant analysis (splsda()) and its
 * cross-validation (splsda_tune()), written from Lê Cao et al. (2008,
 * 2011): a clean-room implementation. mixOmics' splsda() (GPL) was run
 * only to compare outputs; its source was not read.
 *
 * sPLS-DA is plsda.c's PLS regression (mode A, regression deflation of X
 * and Y) with an L1 penalty on each component's X weights. With X_a and
 * Y_a the deflated (centred, scaled) table and dummy matrix before
 * component a, and M = X_a' Y_a (p x g), Lê Cao et al. (2008) start from
 * M's top singular vectors (u, v) and iterate
 *
 *     u <- S(M v, lambda) / |S(M v, lambda)|      (S: soft-thresholding)
 *     v <- M' u / |M' u|                          (Y is not penalized)
 *
 * until the squared change in u is below `tol` (at most `max_iters`
 * times). lambda is set so that `keep` features stay non-zero: the
 * features whose |(M v)_j| is at least the keep-th largest are kept, and
 * the soft-threshold is the largest |(M v)_j| of the features dropped
 * (mixOmics' `keepX`, and its rule for ties, read from its outputs: every
 * feature tied at the keep-th value is kept). Then, as in plsda.c,
 *
 *     t = X_a u,  p = X_a' t / t't,  q = Y_a' t / t't,
 *     X_{a+1} = X_a - t p',  Y_{a+1} = Y_a - t q'.
 *
 * With keep = p there is no thresholding: u converges at once to M's top
 * singular vector, plsda()'s weights.
 *
 * Scores of new samples (predictions): T = X_new W (P'W)^-1, X_new centred
 * and scaled by the training table's means and standard deviations
 * (pca_table_stats()). P'W is upper triangular with a unit diagonal (in
 * exact arithmetic), since X_a w_b = 0 for b < a.
 *
 * The table is pca.c's matrix-free A = J Z D^-1 (pca_table_init()), and
 * X_a is plsda.c's pls_x_t: nothing of size n x p is formed, and sparse
 * tables stay sparse. Only one table can be set up at a time (pca.c keeps
 * it in static variables), so cross-validation fits its folds one after
 * another, with the products inside each fit threaded. The products sum
 * in fixed blocks, and everything else runs in a fixed order on the main
 * thread, so results are identical for any number of threads.
 *
 * For block_splsda() (DIABLO), spls_soft_threshold() is the shared sparse
 * step; spls_project() the shared prediction of scores.
 */

#include "ecodive.h"

#include <float.h> // DBL_EPSILON


//======================================================
// Soft-thresholding to `keep` features: v (length p) in
// place. Every feature whose |v_j| is at least the
// keep-th largest |v| is kept (so ties at that value
// keep more than `keep`), shrunk towards 0 by the
// largest |v| of the features dropped. `work` needs p
// doubles. Returns the number of non-zero entries.
//======================================================
int spls_soft_threshold(double *v, int p, int keep, double *work) {

  int nz = 0;

  if (keep >= p) {
    for (int j = 0; j < p; j++) if (v[j] != 0) nz++;
    return nz;
  }

  for (int j = 0; j < p; j++) work[j] = fabs(v[j]);
  rPsort(work, p, p - keep);
  double ak = work[p - keep]; // The keep-th largest |v|.

  double lam = 0; // The largest |v| below it.
  for (int j = 0; j < p; j++) {
    double a = fabs(v[j]);
    if (a < ak && a > lam) lam = a;
  }

  for (int j = 0; j < p; j++) {
    double a = fabs(v[j]);
    if (a >= ak && a > lam) { v[j] = (v[j] > 0) ? a - lam : lam - a; nz++; }
    else                    { v[j] = 0; }
  }

  return nz;
}



//======================================================
// Scores of new samples: out (n x k) = X_new Ws, where
// X_new = (Z - 1 mu') diag(w) and Z is the normalized
// new table `em` (zeros count as em->clr_vec[i] for
// CLR, as in pca.c). `a` needs (p + 2) * k doubles of
// scratch.
//======================================================
void spls_project(
    const ecomatrix_t *em, const double *mu, const double *w,
    const double *Ws, int p, int k, double *out, double *a ) {

  int     n  = em->n_samples;
  double *c  = a + (size_t) p * k;  // mu' diag(w) Ws
  double *s  = c + k;               // 1' diag(w) Ws
  const double *z0v = em->clr_vec;

  for (int b = 0; b < k; b++) {
    double cb = 0, sb = 0;
    for (int j = 0; j < p; j++) {
      double ab = w[j] * Ws[(size_t) b * p + j];
      a[(size_t) b * p + j] = ab;
      cb += mu[j] * ab;
      sb += ab;
    }
    c[b] = cb;
    s[b] = sb;
  }

  for (int i = 0; i < n; i++) {
    double z0 = z0v ? z0v[i] : 0;
    for (int b = 0; b < k; b++) {
      const double *ab  = a + (size_t) b * p;
      double        acc = z0 * s[b] - c[b];
      for (int e = em->pos_vec[i]; e < em->pos_vec[i + 1]; e++)
        acc += (em->val_vec[e] - z0) * ab[em->otu_vec[e]];
      out[(size_t) b * n + i] = acc;
    }
  }
}



//======================================================
// Ws = W (P'W)^-1, for W and P p x k (back-substitution:
// P'W is upper triangular).
//======================================================
static void spls_rotations(const double *W, const double *P, int p, int k, double *Ws) {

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



//======================================================
// The fit: workspace and one component.
//======================================================
typedef struct {
  int     n, p, g;
  int     max_iters;
  double  tol;
  double *Y;     // n x g, deflated in place.
  double *M;     // p x g
  double *v;     // g
  double *z;     // p
  double *work;  // p
  double  sv1;   // The first component's top singular value.
} spls_ws_t;


static void spls_ws_init(spls_ws_t *ws, int n, int p, int g, int max_iters, double tol) {
  ws->n = n; ws->p = p; ws->g = g;
  ws->max_iters = max_iters;
  ws->tol  = tol;
  ws->Y    = (double *) R_alloc((size_t) n * g, sizeof(double));
  ws->M    = (double *) R_alloc((size_t) p * g, sizeof(double));
  ws->v    = (double *) R_alloc(g, sizeof(double));
  ws->z    = (double *) R_alloc(p, sizeof(double));
  ws->work = (double *) R_alloc(p, sizeof(double));
  ws->sv1  = 0;
}


// Fits component x->k with `keep` features: weights w
// (p), scores t (n), loadings pl (p) and Y loadings q
// (g), then deflates X and Y. Returns 1 if fitted, 0 if
// what is left of X has no covariance with Y (nothing
// changed). Sets *iters and *conv.
static int spls_component(
    pls_x_t *x, spls_ws_t *ws, int keep,
    double *w, double *t, double *pl, double *q, int *iters, int *conv ) {

  int     n = ws->n, p = ws->p, g = ws->g;
  double *Y = ws->Y, *M = ws->M, *v = ws->v;

  *iters = 0;
  *conv  = 1;

  // Columns of Y that are all but 0 become 0 (as plsda.c).
  for (int c = 0; c < g; c++) {
    double *y = Y + (size_t) c * n;
    int     zero = 1;
    for (int i = 0; i < n && zero; i++) if (!(fabs(y[i]) < 10 * DBL_EPSILON)) zero = 0;
    if (zero) memset(y, 0, (size_t) n * sizeof(double));
  }

  // Start: M's top singular vectors.
  double s = pls_weights(x, Y, g, M, w);
  if (x->k == 0) ws->sv1 = s;
  if (!(s > 0) || s <= sqrt(DBL_EPSILON) * ws->sv1) return 0;

  for (int c = 0; c < g; c++) v[c] = lz_dot(M + (size_t) c * p, w, p);
  double nv = sqrt(lz_dot(v, v, g));
  for (int c = 0; c < g; c++) v[c] /= nv;

  // u <- S(M v) / |.|, v <- M'u / |.|, until u settles.
  *conv = 0;
  for (int it = 1; it <= ws->max_iters; it++) {

    double *z = ws->z;
    for (int j = 0; j < p; j++) {
      double sj = 0;
      for (int c = 0; c < g; c++) sj += M[(size_t) c * p + j] * v[c];
      z[j] = sj;
    }
    spls_soft_threshold(z, p, keep, ws->work);
    double nz = sqrt(lz_dot(z, z, p));
    if (!(nz > 0)) return 0; // # nocov

    double d = 0;
    for (int j = 0; j < p; j++) {
      double u = z[j] / nz;
      d   += (u - w[j]) * (u - w[j]);
      w[j] = u;
    }

    for (int c = 0; c < g; c++) v[c] = lz_dot(M + (size_t) c * p, w, p);
    nv = sqrt(lz_dot(v, v, g));
    if (nv > 0) for (int c = 0; c < g; c++) v[c] /= nv;

    *iters = it;
    if (d < ws->tol) { *conv = 1; break; }
  }

  // Scores, loadings, Y loadings; deflate.
  pls_x_mult(x, w, t);
  double tt = lz_dot(t, t, n);
  if (!(tt > 0)) return 0; // # nocov

  pls_xt_mult(x, t, 1, pl);
  for (int j = 0; j < p; j++) pl[j] /= tt;

  for (int c = 0; c < g; c++) q[c] = lz_dot(Y + (size_t) c * n, t, n) / tt;

  for (int c = 0; c < g; c++) {
    double *y = Y + (size_t) c * n;
    for (int i = 0; i < n; i++) y[i] -= t[i] * q[c];
  }
  pls_x_deflate(x, t, pl);

  return 1;
}



//======================================================
// R interface: the fit. Y (n x g) is the centred (and,
// if `scale`, scaled) dummy matrix; keep (length k) the
// features kept per component.
//
// Returns list(scores (n x k'), weights (p x k'),
// loadings (p x k'), y_loadings (g x k'), eig (k'),
// total, n_iters (k'), converged (k'), center (p),
// weight (p)), for the k' <= k components fitted. eig,
// total: as C_plsda(). center, weight: each feature's
// mean and 1 / sd (pca_table_stats()).
//======================================================
SEXP C_splsda(
    SEXP sexp_counts, SEXP sexp_margin, SEXP sexp_norm,
    SEXP sexp_pseudocount, SEXP sexp_scale, SEXP sexp_y, SEXP sexp_keep,
    SEXP sexp_max_iters, SEXP sexp_tol, SEXP sexp_n_threads ) {

  int    norm        = asInteger(sexp_norm);
  double pseudocount = asReal(sexp_pseudocount);
  int    scale       = asLogical(sexp_scale) == TRUE;
  int    max_k       = length(sexp_keep);
  int    max_iters   = asInteger(sexp_max_iters);
  double tol         = asReal(sexp_tol);
  int    n_threads   = asInteger(sexp_n_threads);
  int    g           = ncols(sexp_y);

  if (max_k < 1 || n_threads < 1 || g < 1 || !isReal(sexp_y) ||
      !isInteger(sexp_keep) || max_iters < 1)
    error("Invalid arguments to C_splsda()."); // # nocov

  const int *keep = INTEGER(sexp_keep);

  init_n_ptrs(10);

  pca_table_t tbl;
  double total = pca_table_init(
    sexp_counts, sexp_margin, norm, pseudocount, scale, n_threads, &tbl );

  int n = tbl.n, p = tbl.p;

  if (nrows(sexp_y) != n) {
    free_all();                                 // # nocov
    error("Invalid arguments to C_splsda().");  // # nocov
  }

  pls_x_t x = {
    .n = n, .p = p, .k = 0, .max_k = max_k, .n_threads = n_threads,
    .T = (double *) R_alloc((size_t) n * max_k, sizeof(double)),
    .P = (double *) R_alloc((size_t) p * max_k, sizeof(double)) };

  spls_ws_t ws;
  spls_ws_init(&ws, n, p, g, max_iters, tol);
  memcpy(ws.Y, REAL(sexp_y), (size_t) n * g * sizeof(double));

  double *W   = (double *) R_alloc((size_t) p * max_k, sizeof(double));
  double *Q   = (double *) R_alloc((size_t) g * max_k, sizeof(double));
  double *ev  = (double *) R_alloc(max_k, sizeof(double));
  int    *its = (int *)    R_alloc(max_k, sizeof(int));
  int    *cvg = (int *)    R_alloc(max_k, sizeof(int));
  double *t   = (double *) R_alloc(n, sizeof(double));
  double *pl  = (double *) R_alloc(p, sizeof(double));
  int     k   = 0;

  for (int a = 0; a < max_k; a++) {
    double *w = W + (size_t) a * p;
    if (!spls_component(&x, &ws, keep[a], w, t, pl, Q + (size_t) a * g, its + a, cvg + a))
      break;
    ev[a] = lz_dot(t, t, n) * lz_dot(pl, pl, p) / (n - 1);
    k     = a + 1;
    if (user_interrupted()) { free_all(); error("Interrupted."); } // # nocov
  }


  //--------------------------------------------------
  // Results, each component flipped so that its largest
  // score is positive.
  //--------------------------------------------------
  SEXP sexp_scores = PROTECT(allocMatrix(REALSXP, n, k));
  SEXP sexp_w      = PROTECT(allocMatrix(REALSXP, p, k));
  SEXP sexp_p      = PROTECT(allocMatrix(REALSXP, p, k));
  SEXP sexp_q      = PROTECT(allocMatrix(REALSXP, g, k));
  SEXP sexp_eig    = PROTECT(allocVector(REALSXP, k));
  SEXP sexp_its    = PROTECT(allocVector(INTSXP, k));
  SEXP sexp_cvg    = PROTECT(allocVector(LGLSXP, k));
  SEXP sexp_mu     = PROTECT(allocVector(REALSXP, p));
  SEXP sexp_wf     = PROTECT(allocVector(REALSXP, p));

  for (int a = 0; a < k; a++) {

    const double *ta = x.T + (size_t) a * n;
    double sgn = (ta[lz_sign_index(ta, n)] < 0) ? -1 : 1;

    for (int i = 0; i < n; i++) REAL(sexp_scores)[(size_t) a * n + i] = sgn * ta[i];
    for (int j = 0; j < p; j++) {
      REAL(sexp_w)[(size_t) a * p + j] = sgn * W[(size_t) a * p + j];
      REAL(sexp_p)[(size_t) a * p + j] = sgn * x.P[(size_t) a * p + j];
    }
    for (int c = 0; c < g; c++) REAL(sexp_q)[(size_t) a * g + c] = sgn * Q[(size_t) a * g + c];

    REAL(sexp_eig)[a]    = ev[a];
    INTEGER(sexp_its)[a] = its[a];
    LOGICAL(sexp_cvg)[a] = cvg[a];
  }

  pca_table_stats(REAL(sexp_mu), REAL(sexp_wf));

  free_all();

  const char *names[] = {
    "scores", "weights", "loadings", "y_loadings", "eig", "total",
    "n_iters", "converged", "center", "weight", "" };
  SEXP sexp_result = PROTECT(mkNamed(VECSXP, names));
  SET_VECTOR_ELT(sexp_result, 0, sexp_scores);
  SET_VECTOR_ELT(sexp_result, 1, sexp_w);
  SET_VECTOR_ELT(sexp_result, 2, sexp_p);
  SET_VECTOR_ELT(sexp_result, 3, sexp_q);
  SET_VECTOR_ELT(sexp_result, 4, sexp_eig);
  SET_VECTOR_ELT(sexp_result, 5, ScalarReal(total));
  SET_VECTOR_ELT(sexp_result, 6, sexp_its);
  SET_VECTOR_ELT(sexp_result, 7, sexp_cvg);
  SET_VECTOR_ELT(sexp_result, 8, sexp_mu);
  SET_VECTOR_ELT(sexp_result, 9, sexp_wf);

  UNPROTECT(10);
  return sexp_result;
}



//======================================================
// R interface: scores of new samples. `counts` is any
// table (samples by `margin`) with the fit's features
// in order; norm and pseudocount as the fit's; center,
// weight from C_splsda(); Ws (p x k) the rotations
// W (P'W)^-1. Returns the n x k scores.
//======================================================
SEXP C_splsda_project(
    SEXP sexp_counts, SEXP sexp_margin, SEXP sexp_norm,
    SEXP sexp_pseudocount, SEXP sexp_center, SEXP sexp_weight,
    SEXP sexp_ws, SEXP sexp_n_threads ) {

  int    norm        = asInteger(sexp_norm);
  double pseudocount = asReal(sexp_pseudocount);
  int    n_threads   = asInteger(sexp_n_threads);
  int    p           = length(sexp_center);
  int    k           = ncols(sexp_ws);

  if (n_threads < 1 || nrows(sexp_ws) != p || length(sexp_weight) != p)
    error("Invalid arguments to C_splsda_project()."); // # nocov

  init_n_ptrs(10);

  ecomatrix_t *em = new_ecomatrix(sexp_counts, sexp_margin);
  for (int e = 0; e < em->nnz; e++)
    if (!R_FINITE(em->val_vec[e])) {
      free_all();
      error("`counts` must not contain NA, NaN, or infinite values.");
    }
  if (em->n_otus != p) {
    free_all();                                         // # nocov
    error("Invalid arguments to C_splsda_project().");  // # nocov
  }
  if (norm) normalize(em, norm, n_threads, pseudocount, NULL);

  int     n = em->n_samples;
  double *a = (double *) R_alloc(((size_t) p + 2) * (k > 0 ? k : 1), sizeof(double));

  SEXP sexp_out = PROTECT(allocMatrix(REALSXP, n, k));
  spls_project(em, REAL(sexp_center), REAL(sexp_weight), REAL(sexp_ws), p, k, REAL(sexp_out), a);

  free_all();
  UNPROTECT(1);
  return sexp_out;
}



//======================================================
// R interface: one cross-validation fold of
// splsda_tune(), for component h = length(keep_prev) + 1.
// Fits components 1..h-1 to the training table with
// keep_prev, then component h once for each number of
// features in `cand`, and gives the scores of the test
// samples for each. Both tables are triplets with
// samples in rows (margin 1), with the same features.
//
// Returns list(k (components 1..h-1 fitted), t_prev
// (n x (h-1) training scores), q_prev (g x (h-1)),
// t (n x m: component h's training scores per
// candidate), q (g x m), test (n_test x h x m: the test
// scores per candidate), fitted (m, logical)). When
// fewer than h - 1 components could be fitted, or
// component h for a candidate, its test scores are NA.
//======================================================
SEXP C_splsda_cv(
    SEXP sexp_train, SEXP sexp_test, SEXP sexp_norm,
    SEXP sexp_pseudocount, SEXP sexp_scale, SEXP sexp_y,
    SEXP sexp_keep_prev, SEXP sexp_cand,
    SEXP sexp_max_iters, SEXP sexp_tol, SEXP sexp_n_threads ) {

  int    norm        = asInteger(sexp_norm);
  double pseudocount = asReal(sexp_pseudocount);
  int    scale       = asLogical(sexp_scale) == TRUE;
  int    h1          = length(sexp_keep_prev);  // h - 1
  int    h           = h1 + 1;
  int    m           = length(sexp_cand);
  int    max_iters   = asInteger(sexp_max_iters);
  double tol         = asReal(sexp_tol);
  int    n_threads   = asInteger(sexp_n_threads);
  int    g           = ncols(sexp_y);

  if (m < 1 || n_threads < 1 || g < 1 || !isReal(sexp_y) || max_iters < 1 ||
      !isInteger(sexp_keep_prev) || !isInteger(sexp_cand))
    error("Invalid arguments to C_splsda_cv()."); // # nocov

  const int *keep_prev = INTEGER(sexp_keep_prev);
  const int *cand      = INTEGER(sexp_cand);
  SEXP       one       = PROTECT(ScalarInteger(1));

  init_n_ptrs(20);

  // The test table first: pca_table_init() keeps pointers
  // into its own ecomatrix, which this one doesn't touch.
  ecomatrix_t *te = new_ecomatrix(sexp_test, one);
  for (int e = 0; e < te->nnz; e++)
    if (!R_FINITE(te->val_vec[e])) {
      free_all();                                                       // # nocov
      error("`counts` must not contain NA, NaN, or infinite values.");  // # nocov
    }
  if (norm) normalize(te, norm, n_threads, pseudocount, NULL);

  pca_table_t tbl;
  pca_table_init(sexp_train, one, norm, pseudocount, scale, n_threads, &tbl);

  int n = tbl.n, p = tbl.p, nt = te->n_samples;

  if (nrows(sexp_y) != n || te->n_otus != p) {
    free_all();                                    // # nocov
    error("Invalid arguments to C_splsda_cv().");  // # nocov
  }

  double *mu = (double *) R_alloc(p, sizeof(double));
  double *wf = (double *) R_alloc(p, sizeof(double));
  pca_table_stats(mu, wf);

  pls_x_t x = {
    .n = n, .p = p, .k = 0, .max_k = h, .n_threads = n_threads,
    .T = (double *) R_alloc((size_t) n * h, sizeof(double)),
    .P = (double *) R_alloc((size_t) p * h, sizeof(double)) };

  spls_ws_t ws;
  spls_ws_init(&ws, n, p, g, max_iters, tol);
  memcpy(ws.Y, REAL(sexp_y), (size_t) n * g * sizeof(double));

  double *W   = (double *) R_alloc((size_t) p * h, sizeof(double));
  double *Ws  = (double *) R_alloc((size_t) p * h, sizeof(double));
  double *Q   = (double *) R_alloc((size_t) g * h, sizeof(double));
  double *Y0  = (double *) R_alloc((size_t) n * g, sizeof(double));
  double *pl  = (double *) R_alloc(p, sizeof(double));
  double *t   = (double *) R_alloc(n, sizeof(double));
  double *sc  = (double *) R_alloc(((size_t) p + 2) * h, sizeof(double));
  int     its, cvg, k = 0;

  for (int a = 0; a < h1; a++) {
    if (!spls_component(&x, &ws, keep_prev[a], W + (size_t) a * p,
                        t, pl, Q + (size_t) a * g, &its, &cvg))
      break;
    k = a + 1;
  }
  memcpy(Y0, ws.Y, (size_t) n * g * sizeof(double));

  SEXP sexp_tprev = PROTECT(allocMatrix(REALSXP, n, h1));
  SEXP sexp_qprev = PROTECT(allocMatrix(REALSXP, g, h1));
  SEXP sexp_t     = PROTECT(allocMatrix(REALSXP, n, m));
  SEXP sexp_q     = PROTECT(allocMatrix(REALSXP, g, m));
  SEXP sexp_tst   = PROTECT(alloc3DArray(REALSXP, nt, h, m));
  SEXP sexp_fit   = PROTECT(allocVector(LGLSXP, m));

  for (int a = 0; a < h1; a++) {
    for (int i = 0; i < n; i++)
      REAL(sexp_tprev)[(size_t) a * n + i] = (a < k) ? x.T[(size_t) a * n + i] : NA_REAL;
    for (int c = 0; c < g; c++)
      REAL(sexp_qprev)[(size_t) a * g + c] = (a < k) ? Q[(size_t) a * g + c] : NA_REAL;
  }

  for (int c = 0; c < m; c++) {

    double *out = REAL(sexp_tst) + (size_t) c * nt * h;
    int     ok  = 0;

    if (k == h1) {
      x.k = h1;
      memcpy(ws.Y, Y0, (size_t) n * g * sizeof(double));
      ok = spls_component(&x, &ws, cand[c], W + (size_t) h1 * p,
                          REAL(sexp_t) + (size_t) c * n, pl,
                          REAL(sexp_q) + (size_t) c * g, &its, &cvg);
    }

    LOGICAL(sexp_fit)[c] = ok;

    if (ok) {
      spls_rotations(W, x.P, p, h, Ws);
      spls_project(te, mu, wf, Ws, p, h, out, sc);
    }
    else {
      for (size_t e = 0; e < (size_t) nt * h; e++) out[e] = NA_REAL;
      for (int i = 0; i < n; i++) REAL(sexp_t)[(size_t) c * n + i] = NA_REAL;
      for (int v = 0; v < g; v++) REAL(sexp_q)[(size_t) c * g + v] = NA_REAL;
    }

    if (user_interrupted()) { free_all(); error("Interrupted."); } // # nocov
  }

  free_all();

  const char *names[] = { "k", "t_prev", "q_prev", "t", "q", "test", "fitted", "" };
  SEXP sexp_result = PROTECT(mkNamed(VECSXP, names));
  SET_VECTOR_ELT(sexp_result, 0, ScalarInteger(k));
  SET_VECTOR_ELT(sexp_result, 1, sexp_tprev);
  SET_VECTOR_ELT(sexp_result, 2, sexp_qprev);
  SET_VECTOR_ELT(sexp_result, 3, sexp_t);
  SET_VECTOR_ELT(sexp_result, 4, sexp_q);
  SET_VECTOR_ELT(sexp_result, 5, sexp_tst);
  SET_VECTOR_ELT(sexp_result, 6, sexp_fit);

  UNPROTECT(8);
  return sexp_result;
}
