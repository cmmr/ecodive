/*
 * Pairwise Controlled Manifold Approximation (PaCMAP; Wang, Huang,
 * Rudin & Shaposhnik 2021), from a distance matrix.
 *
 * C port of the pair selection (scale_dist(), sample_neighbors_pair(),
 * sample_FP(), sample_MN_pair_deterministic(),
 * sample_FP_pair_deterministic()), the gradient (pacmap_grad()), the
 * weight schedule (find_weight()) and the Adam step
 * (update_embedding_adam()) of the Python package pacmap 0.9.1
 * (pacmap/pacmap.py), modified for ecodive:
 *
 *   - Distances come from `dm`, not from a feature table: neighbours
 *     are exact (knn_from_dist() in knn.c) rather than approximate
 *     (FAISS, Annoy or Voyager), each sample's own entry is never
 *     among them, and mid-near candidates are compared by `dm`.
 *   - Arithmetic is in double precision, not single.
 *   - Random draws come from PCG (pcg_basic.c), one stream per sample
 *     for its mid-near pairs and one for its further pairs, consumed
 *     in order, not from numba's generator reseeded for every pair.
 *     Results are identical for any number of threads. A test hook
 *     takes the draws (uniform integers in 0 .. n - 1) from R instead.
 *   - Ties in the scaled neighbour distances go to the closer
 *     neighbour (a stable sort), and sigma is the mean of the 4th to
 *     6th neighbours' distances, or of all of them when there are
 *     fewer than 4.
 *   - Each sample's gradient is summed by one thread, over the pairs
 *     it belongs to, in the order of PaCMAP's serial loop, so the
 *     result is the same as that loop's in double precision.
 *
 * pacmap is covered by this license:
 *
 *   Copyright 2020 Yingfan Wang, Haiyang Huang, Cynthia Rudin, Yaron
 *   Shaposhnik
 *
 *   Licensed under the Apache License, Version 2.0 (the "License");
 *   you may not use this file except in compliance with the License.
 *   You may obtain a copy of the License at
 *
 *       http://www.apache.org/licenses/LICENSE-2.0
 *
 *   Unless required by applicable law or agreed to in writing, software
 *   distributed under the License is distributed on an "AS IS" BASIS,
 *   WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or
 *   implied. See the License for the specific language governing
 *   permissions and limitations under the License.
 *
 * Changes Copyright 2026 ecodive authors, under the same license.
 */

#include "ecodive.h"

// Points per parallel task.
#define PM_ROWS 64

// Candidates drawn for each mid-near pair.
#define PM_MN_CAND 6


//======================================================
// Where a sample's random draws come from: its own PCG
// stream, or (test hook) a buffer of draws from R.
//======================================================
typedef struct {
  rng_t      rng;
  const int *buf;   // NULL for PCG.
  int        len;
  int        pos;
} pm_draw_t;


// A uniform integer in 0 .. n - 1; -1 when a buffer runs out.
static inline int pm_draw (pm_draw_t *s, int n) {
  if (!s->buf) return (int) rng_below(&s->rng, (uint64_t) n);
  if (s->pos >= s->len) return -1;
  return s->buf[s->pos++];
}


// sample_FP(): `m` distinct draws, none equal to `self` or
// to any of reject[0 .. n_reject - 1]. Returns 0, or -1 if
// a buffer ran out.
static int pm_sample (
    pm_draw_t *s, int n, int m, const int *reject, int n_reject,
    int self, int *out ) {

  for (int i = 0; i < m; i++) {
    for (;;) {
      int j = pm_draw(s, n);
      if (j < 0) return -1;
      if (j == self) continue;
      int ok = 1;
      for (int k = 0; k < i && ok; k++)        if (out[k] == j)    ok = 0;
      for (int k = 0; k < n_reject && ok; k++) if (reject[k] == j) ok = 0;
      if (ok) { out[i] = j; break; }
    }
  }
  return 0;
}


// Distance between samples i != j from the packed lower triangle.
static inline double pm_dist (const double *d, int n, int i, int j) {
  if (i > j) { int t = i; i = j; j = t; }
  return d[dist_col_start(i, n) + (j - i - 1)];
}



//======================================================
// Pair selection.
//======================================================
static int           pp_n;
static int           pp_nb, pp_extra, pp_mn, pp_fp;
static uint64_t      pp_seed;
static const double *pp_d;
static const int    *pp_kidx;   // n x extra neighbours.
static const double *pp_kdist;
static const double *pp_sig;    // n
static int          *pp_nb_out; // n x nb
static int          *pp_mn_out; // n x mn
static int          *pp_fp_out; // n x fp
static const int    *pp_buf_mn; // n x pp_buf_len, or NULL.
static const int    *pp_buf_fp;
static int           pp_buf_len;
static int          *pp_fail;   // n


static void *sigma_worker (void *arg) {

  int thread_i  = ((worker_t *) arg)->i;
  int n_threads = ((worker_t *) arg)->n;
  int n         = pp_n;
  int ke        = pp_extra;
  int n_tasks   = (n + PM_ROWS - 1) / PM_ROWS;
  double *sig   = (double *) pp_sig;

  // PaCMAP: the mean of knn_distances[:, 3:6], at least 1e-10.
  int lo = (ke > 3) ? 3 : 0;
  int hi = (ke < 6) ? ke : 6;

  for (int task = thread_i; task < n_tasks; task += n_threads) {
    int i1 = (task + 1) * PM_ROWS; if (i1 > n) i1 = n;
    for (int i = task * PM_ROWS; i < i1; i++) {
      const double *dd = pp_kdist + (size_t) i * ke;
      double s = 0;
      for (int c = lo; c < hi; c++) s += dd[c];
      s /= (hi - lo);
      sig[i] = (s > 1e-10) ? s : 1e-10;
    }
  }
  return NULL;
}


static void *pairs_worker (void *arg) {

  int thread_i  = ((worker_t *) arg)->i;
  int n_threads = ((worker_t *) arg)->n;
  int n         = pp_n;
  int ke        = pp_extra;
  int nb        = pp_nb;
  int n_tasks   = (n + PM_ROWS - 1) / PM_ROWS;

  // Scratch for one sample's candidates (ke <= nb + 50).
  double *sc  = (double *) malloc((size_t) (ke > 0 ? ke : 1) * sizeof(double));
  int    *ord = (int *)    malloc((size_t) (ke > 0 ? ke : 1) * sizeof(int));

  if (!sc || !ord) { // # nocov start
    free(sc); free(ord);
    for (int i = thread_i; i < n; i += n_threads) pp_fail[i] = 2;
    return NULL;
  } // # nocov end

  for (int task = thread_i; task < n_tasks; task += n_threads) {

    int i1 = (task + 1) * PM_ROWS; if (i1 > n) i1 = n;

    for (int i = task * PM_ROWS; i < i1; i++) {

      //--------------------------------------------
      // Neighbour pairs: the nb candidates with the
      // smallest d^2 / sigma_i / sigma_j.
      //--------------------------------------------
      const int    *ki = pp_kidx  + (size_t) i * ke;
      const double *kd = pp_kdist + (size_t) i * ke;

      for (int c = 0; c < ke; c++) {
        sc[c] = kd[c] * kd[c] / pp_sig[i] / pp_sig[ki[c]];
        // Insertion sort: stable, so ties keep the closer neighbour.
        int p = c;
        while (p > 0 && sc[ord[p - 1]] > sc[c]) { ord[p] = ord[p - 1]; p--; }
        ord[p] = c;
      }

      int *nbo = pp_nb_out + (size_t) i * nb;
      for (int c = 0; c < nb; c++) nbo[c] = ki[ord[c]];


      //--------------------------------------------
      // Mid-near pairs: of 6 random samples, the
      // second closest; each new pair distinct from
      // this sample's earlier ones.
      //--------------------------------------------
      pm_draw_t s;
      if (pp_mn > 0) {
        s.buf = pp_buf_mn ? pp_buf_mn + (size_t) i * pp_buf_len : NULL;
        s.len = pp_buf_len;
        s.pos = 0;
        if (!s.buf) rng_seed(&s.rng, pp_seed, 2 * (uint64_t) i + 1);

        int *mno = pp_mn_out + (size_t) i * pp_mn;

        for (int j = 0; j < pp_mn; j++) {
          int    cand[PM_MN_CAND];
          double dc[PM_MN_CAND];
          if (pm_sample(&s, n, PM_MN_CAND, mno, j, i, cand)) { pp_fail[i] = 1; break; }
          for (int t = 0; t < PM_MN_CAND; t++) dc[t] = pm_dist(pp_d, n, i, cand[t]);
          int a = 0;
          for (int t = 1; t < PM_MN_CAND; t++) if (dc[t] < dc[a]) a = t;
          int b = (a == 0) ? 1 : 0;
          for (int t = b + 1; t < PM_MN_CAND; t++) if (t != a && dc[t] < dc[b]) b = t;
          mno[j] = cand[b];
        }
      }


      //--------------------------------------------
      // Further pairs: random samples other than
      // the neighbours.
      //--------------------------------------------
      if (pp_fp > 0) {
        s.buf = pp_buf_fp ? pp_buf_fp + (size_t) i * pp_buf_len : NULL;
        s.len = pp_buf_len;
        s.pos = 0;
        if (!s.buf) rng_seed(&s.rng, pp_seed, 2 * (uint64_t) i + 2);

        if (pm_sample(&s, n, pp_fp, nbo, nb, i, pp_fp_out + (size_t) i * pp_fp))
          pp_fail[i] = 1;
      }
    }
  }

  free(sc);
  free(ord);
  return NULL;
}


//======================================================
// R interface. `sexp_counts` is c(n_neighbors, extra
// neighbours to rank (n_neighbors + 50, at most n - 1),
// mid-near pairs, further pairs) per sample. With
// `sexp_draws` NULL, draws come from PCG and `sexp_seed`;
// otherwise it is list(mn, fp), each an integer vector of
// n x L draws (sample-major, 0-based) for the tests.
// Returns list(nb, mn, fp): each sample's partners,
// sample-major and 0-based.
//======================================================
SEXP C_pacmap_pairs (
    SEXP sexp_dist, SEXP sexp_n, SEXP sexp_counts, SEXP sexp_seed,
    SEXP sexp_draws, SEXP sexp_n_threads ) {

  int n         = asInteger(sexp_n);
  int n_threads = asInteger(sexp_n_threads);
  int nb        = INTEGER(sexp_counts)[0];
  int ke        = INTEGER(sexp_counts)[1];
  int mn        = INTEGER(sexp_counts)[2];
  int fp        = INTEGER(sexp_counts)[3];

  if (n < 2 || nb < 1 || ke < nb || ke > n - 1 || mn < 0 || fp < 0 ||
      (mn > 0 && mn > n - PM_MN_CAND) || fp > n - 1 - nb || n_threads < 1)
    error("Invalid arguments to C_pacmap_pairs()."); // # nocov

  pp_n      = n;
  pp_nb     = nb;
  pp_extra  = ke;
  pp_mn     = mn;
  pp_fp     = fp;
  pp_seed   = (uint64_t) asInteger(sexp_seed); // sign-extended, as elsewhere
  pp_d      = REAL(sexp_dist);
  pp_buf_mn = NULL;
  pp_buf_fp = NULL;
  pp_buf_len = 0;

  if (!isNull(sexp_draws)) {
    SEXP bmn = VECTOR_ELT(sexp_draws, 0);
    SEXP bfp = VECTOR_ELT(sexp_draws, 1);
    pp_buf_len = (int) (XLENGTH(bmn) / n);
    if ((size_t) XLENGTH(bmn) != (size_t) n * pp_buf_len ||
        XLENGTH(bfp) != XLENGTH(bmn))
      error("Invalid draws for C_pacmap_pairs()."); // # nocov
    pp_buf_mn = INTEGER(bmn);
    pp_buf_fp = INTEGER(bfp);
  }

  int    *kidx  = (int *)    R_alloc((size_t) n * ke, sizeof(int));
  double *kdist = (double *) R_alloc((size_t) n * ke, sizeof(double));
  double *sig   = (double *) R_alloc(n, sizeof(double));
  int    *fail  = (int *)    R_alloc(n, sizeof(int));
  memset(fail, 0, (size_t) n * sizeof(int));

  knn_from_dist(pp_d, n, ke, 0, kidx, kdist, n_threads);

  SEXP sexp_result = PROTECT(allocVector(VECSXP, 3));
  SEXP sexp_names  = PROTECT(allocVector(STRSXP, 3));
  SET_STRING_ELT(sexp_names, 0, mkChar("nb"));
  SET_STRING_ELT(sexp_names, 1, mkChar("mn"));
  SET_STRING_ELT(sexp_names, 2, mkChar("fp"));
  setAttrib(sexp_result, R_NamesSymbol, sexp_names);
  SET_VECTOR_ELT(sexp_result, 0, allocVector(INTSXP, (R_xlen_t) n * nb));
  SET_VECTOR_ELT(sexp_result, 1, allocVector(INTSXP, (R_xlen_t) n * mn));
  SET_VECTOR_ELT(sexp_result, 2, allocVector(INTSXP, (R_xlen_t) n * fp));

  pp_kidx   = kidx;
  pp_kdist  = kdist;
  pp_sig    = sig;
  pp_nb_out = INTEGER(VECTOR_ELT(sexp_result, 0));
  pp_mn_out = INTEGER(VECTOR_ELT(sexp_result, 1));
  pp_fp_out = INTEGER(VECTOR_ELT(sexp_result, 2));
  pp_fail   = fail;

  int nt = threads_for(n_threads, (double) n * (ke * 8 + (mn + fp) * 20), 1e5);
  run_parallel(sigma_worker, nt, n);
  run_parallel(pairs_worker, nt, n);

  for (int i = 0; i < n; i++) {
    if (fail[i] == 2) error("Out of memory in C_pacmap_pairs()."); // # nocov
    if (fail[i])      error("Not enough draws for sample %d.", i + 1);
  }

  UNPROTECT(2);
  return sexp_result;
}



//======================================================
// Layout: full-batch gradients, then Adam.
//======================================================

// One kind of pair: each sample i's c partners are
// part[i * c .. (i + 1) * c - 1]; the pairs naming j as
// partner are src[ptr[j] .. ptr[j + 1] - 1] (pair indices,
// ascending).
typedef struct {
  int        c;
  const int *part;
  int       *ptr;
  int       *src;
} pm_pairs_t;

static int         pl_n, pl_dim;
static pm_pairs_t  pl_pairs[3];       // Neighbours, mid-near, further.
static double      pl_w[3];
static const double *pl_y;            // n x dim, point-major.
static double       *pl_grad;         // n x dim, point-major.


// Sample p's term from pair (i, j) of kind `kind`, as
// pacmap_grad() adds it: grad[i] += w * y_ij and
// grad[j] -= w * y_ij (further pairs: the opposite signs).
static inline void pm_term (int kind, int p, int i, int j, double *g, double *y) {

  int     dim = pl_dim;
  const double *yi = pl_y + (size_t) i * dim;
  const double *yj = pl_y + (size_t) j * dim;

  double d_ij = 1.0;
  for (int d = 0; d < dim; d++) {
    y[d]  = yi[d] - yj[d];
    d_ij += y[d] * y[d];
  }

  double w;
  int    add;
  if (kind == 0) {
    w   = pl_w[0] * (20.0 / ((10.0 + d_ij) * (10.0 + d_ij)));
    add = (p == i);
  }
  else if (kind == 1) {
    w   = pl_w[1] * 20000.0 / ((10000.0 + d_ij) * (10000.0 + d_ij));
    add = (p == i);
  }
  else {
    w   = pl_w[2] * 2.0 / ((1.0 + d_ij) * (1.0 + d_ij));
    add = (p != i);
  }

  if (add) for (int d = 0; d < dim; d++) g[d] += w * y[d];
  else     for (int d = 0; d < dim; d++) g[d] -= w * y[d];
}


static void *grad_worker (void *arg) {

  int thread_i  = ((worker_t *) arg)->i;
  int n_threads = ((worker_t *) arg)->n;
  int n         = pl_n;
  int dim       = pl_dim;
  int n_tasks   = (n + PM_ROWS - 1) / PM_ROWS;

  double y[64];
  double *yb = (dim <= 64) ? y : (double *) malloc((size_t) dim * sizeof(double));
  if (!yb) return NULL; // # nocov

  for (int task = thread_i; task < n_tasks; task += n_threads) {

    int p1 = (task + 1) * PM_ROWS; if (p1 > n) p1 = n;

    for (int p = task * PM_ROWS; p < p1; p++) {

      double *g = pl_grad + (size_t) p * dim;
      for (int d = 0; d < dim; d++) g[d] = 0;

      // Each kind's pairs in index order: p's own (p * c ..
      // (p + 1) * c - 1), merged with those naming p.
      for (int kind = 0; kind < 3; kind++) {

        const pm_pairs_t *pr = pl_pairs + kind;
        int c = pr->c;
        if (c == 0) continue;

        int own = p * c, own_end = own + c;
        int in  = pr->ptr[p], in_end = pr->ptr[p + 1];

        while (own < own_end || in < in_end) {
          if (in >= in_end || (own < own_end && own < pr->src[in])) {
            pm_term(kind, p, p, pr->part[own], g, yb);
            own++;
          }
          else {
            int t = pr->src[in];
            pm_term(kind, p, t / c, p, g, yb);
            in++;
          }
        }
      }
    }
  }

  if (yb != y) free(yb);
  return NULL;
}


//======================================================
// R interface. `sexp_pairs` is C_pacmap_pairs()'s result,
// `sexp_init` the n x dim start (column-major), `sexp_iters`
// c(phase 1, phase 2, phase 3, total to run), `sexp_lr`
// the learning rate. Returns the n x dim layout.
//======================================================
SEXP C_pacmap_layout (
    SEXP sexp_pairs, SEXP sexp_init, SEXP sexp_iters, SEXP sexp_lr,
    SEXP sexp_n_threads ) {

  int n         = nrows(sexp_init);
  int dim       = ncols(sexp_init);
  int n_threads = asInteger(sexp_n_threads);
  int ph1       = INTEGER(sexp_iters)[0];
  int ph2       = INTEGER(sexp_iters)[1];
  int total     = INTEGER(sexp_iters)[3];
  double lr     = asReal(sexp_lr);

  if (n < 1 || dim < 1 || n_threads < 1 || total < 0)
    error("Invalid arguments to C_pacmap_layout()."); // # nocov

  size_t n_pairs = 0;
  for (int kind = 0; kind < 3; kind++) {
    SEXP v = VECTOR_ELT(sexp_pairs, kind);
    pm_pairs_t *pr = pl_pairs + kind;
    pr->c    = (int) (XLENGTH(v) / n);
    pr->part = INTEGER(v);
    if ((size_t) XLENGTH(v) != (size_t) n * pr->c)
      error("Invalid pairs for C_pacmap_layout()."); // # nocov
    n_pairs += XLENGTH(v);

    // Who names each sample: a counting sort, in pair order.
    pr->ptr = (int *) R_alloc((size_t) n + 1, sizeof(int));
    pr->src = (int *) R_alloc(XLENGTH(v) > 0 ? XLENGTH(v) : 1, sizeof(int));
    memset(pr->ptr, 0, ((size_t) n + 1) * sizeof(int));
    int m = (int) XLENGTH(v);
    for (int t = 0; t < m; t++) {
      if (pr->part[t] < 0 || pr->part[t] >= n || pr->part[t] == t / pr->c)
        error("Invalid pairs for C_pacmap_layout()."); // # nocov
      pr->ptr[pr->part[t] + 1]++;
    }
    for (int j = 0; j < n; j++) pr->ptr[j + 1] += pr->ptr[j];
    int *pos = (int *) R_alloc((size_t) n, sizeof(int));
    memcpy(pos, pr->ptr, (size_t) n * sizeof(int));
    for (int t = 0; t < m; t++) pr->src[pos[pr->part[t]]++] = t;
  }

  size_t nk = (size_t) n * dim;
  double *y    = (double *) R_alloc(nk, sizeof(double));
  double *grad = (double *) R_alloc(nk, sizeof(double));
  double *m1   = (double *) R_alloc(nk, sizeof(double));
  double *v2   = (double *) R_alloc(nk, sizeof(double));

  const double *init = REAL(sexp_init);
  for (int i = 0; i < n; i++)
    for (int d = 0; d < dim; d++)
      y[(size_t) i * dim + d] = init[i + (size_t) d * n];
  memset(m1, 0, nk * sizeof(double));
  memset(v2, 0, nk * sizeof(double));

  pl_n    = n;
  pl_dim  = dim;
  pl_y    = y;
  pl_grad = grad;

  // Each pair is visited twice, once for each of its samples.
  n_threads = threads_for(n_threads, (double) n_pairs * 2 * (dim * 4 + 10), 2e5);

  const double beta1 = 0.9, beta2 = 0.999;

  for (int itr = 0; itr < total; itr++) {

    // find_weight(): w_MN falls from 1000 to 3 over phase 1.
    if (itr < ph1) {
      pl_w[1] = (1 - (double) itr / ph1) * 1000.0 + (double) itr / ph1 * 3.0;
      pl_w[0] = 2.0;
      pl_w[2] = 1.0;
    }
    else if (itr < ph1 + ph2) {
      pl_w[1] = 3.0;
      pl_w[0] = 3.0;
      pl_w[2] = 1.0;
    }
    else {
      pl_w[1] = 0.0;
      pl_w[0] = 1.0;
      pl_w[2] = 1.0;
    }

    run_parallel(grad_worker, n_threads, n);

    // update_embedding_adam().
    double lr_t = lr * sqrt(1.0 - pow(beta2, itr + 1)) / (1.0 - pow(beta1, itr + 1));
    for (size_t i = 0; i < nk; i++) {
      m1[i] += (1 - beta1) * (grad[i] - m1[i]);
      v2[i] += (1 - beta2) * (grad[i] * grad[i] - v2[i]);
      y[i]  -= lr_t * m1[i] / (sqrt(v2[i]) + 1e-7);
    }

    if (itr % 10 == 9) R_CheckUserInterrupt();
  }

  SEXP sexp_result = PROTECT(allocMatrix(REALSXP, n, dim));
  double *res = REAL(sexp_result);
  for (int i = 0; i < n; i++)
    for (int d = 0; d < dim; d++)
      res[i + (size_t) d * n] = y[(size_t) i * dim + d];

  UNPROTECT(1);
  return sexp_result;
}
