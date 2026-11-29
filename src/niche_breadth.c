// Copyright (c) 2026 ecodive authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// Niche breadth indices (R/niche_breadth.r): for each feature, how evenly its
// abundance spreads over K states (samples, or groups of samples), from p_j,
// its share of its abundance in state j:
//
//   levins      Levins' (1968) B = 1 / sum_j p_j^2.
//   levins_std  Hurlbert's (1978) standardized B_A = (B - 1) / (K - 1).
//   shannon     H = -sum_j p_j log p_j.
//   hurlbert    Hurlbert's (1978) B' = 1 / sum_j (p_j^2 / q_j), for state
//               resources q (summing to 1).
//   feinsinger  Feinsinger et al.'s (1981) PS = sum_j min(p_j, q_j)
//               = 1 - 1/2 sum_j |p_j - q_j|.
//   occurrence  The number of states with p_j > 0.
//
// A sample's values are normalized first (none, percent, chord, hellinger,
// binary), and a state's value is the mean of its samples' values. The
// formulas follow EcoNiche's niche_width_calc(), levins_calc_binned() and
// levins_calc_group() (MIT; see R/niche_breadth.r for its notice).
//
// niche_breadth_test() compares each feature's index with its values in
// null tables (null_models.c): draw r uses PCG stream r, and its values are
// stored per feature in draw order, so the null means, sds, quantiles and
// counts are the same for any number of threads. When the n_draws x D values
// would pass a memory limit, features are processed in blocks, each block
// drawing the same null tables again (same streams) rather than storing
// them.
//
// Observed and null values go through the same steps in the same order
// (each sample's divisor from exact integer sums, states in order), so a
// null table equal to the observed one gives exactly the observed values.

#include "ecodive.h"

#define NB_NONE      0
#define NB_PERCENT   1
#define NB_CHORD     2
#define NB_HELLINGER 3
#define NB_BINARY    4

#define NB_LEVINS     0
#define NB_LEVINS_STD 1
#define NB_SHANNON    2
#define NB_HURLBERT   3
#define NB_FEINSINGER 4
#define NB_OCCURRENCE 5
#define NB_N_INDEX    6


//======================================================
// The states.
//======================================================
typedef struct {
  int     n_all, n, D, K;
  int     grouped, norm;
  int    *use;      // n: the table's index of used sample i
  int    *inv;      // n_all: used index, or -1
  int    *state;    // n: state of used sample i (ungrouped: i)
  double *gsize;    // K: samples per state
  double *q;        // K: resources (NULL: equal)
} nb_t;

static void nb_setup (nb_t *nb, SEXP sexp_state, int K, SEXP sexp_q, int norm, int D) {

  int n_all = LENGTH(sexp_state);
  const int *st = INTEGER(sexp_state);
  nb->n_all = n_all; nb->D = D; nb->K = K; nb->norm = norm;
  nb->inv   = (int *) R_alloc((size_t) n_all + 1, sizeof(int));
  nb->use   = (int *) R_alloc((size_t) n_all + 1, sizeof(int));
  nb->state = (int *) R_alloc((size_t) n_all + 1, sizeof(int));
  nb->gsize = (double *) R_alloc((size_t) K + 1, sizeof(double));
  for (int k = 0; k < K; k++) nb->gsize[k] = 0;

  int n = 0, grouped = 0;
  for (int s = 0; s < n_all; s++) {
    if (st[s] < 0) { nb->inv[s] = -1; continue; }
    if (st[s] >= K) error("Bad state.");  // # nocov
    nb->inv[s] = n; nb->use[n] = s; nb->state[n] = st[s];
    nb->gsize[st[s]]++;
    if (st[s] != n) grouped = 1;
    n++;
  }
  if (n != K) grouped = 1;
  nb->n = n;
  nb->grouped = grouped;
  nb->q = isNull(sexp_q) ? NULL : REAL(sexp_q);
}


// Per used sample, the divisor of its values: its total (percent,
// hellinger) or the root of its sum of squares (chord).
static void nb_divisors (const nb_t *nb, const double *dep, const double *ss, double *div) {
  for (int i = 0; i < nb->n; i++) {
    switch (nb->norm) {
      case NB_PERCENT:
      case NB_HELLINGER: div[i] = dep[i];       break;
      case NB_CHORD:     div[i] = sqrt(ss[i]);  break;
      default:           div[i] = 1;            break;
    }
  }
}

static inline double nb_tr (int norm, double x, double div) {
  switch (norm) {
    case NB_PERCENT:   return x / div;
    case NB_CHORD:     return x / div;
    case NB_HELLINGER: return sqrt(x / div);
    case NB_BINARY:    return 1;
    default:           return x;
  }
}


// Scratch per thread.
typedef struct {
  double *y;    // non-zero state values, in state order
  int    *st;   // their states
  double *acc;  // K: grouped sums
} nb_ws_t;

static void nb_ws_init (const nb_t *nb, nb_ws_t *ws) {
  ws->y   = (double *) R_alloc((size_t) nb->K + 1, sizeof(double));
  ws->st  = (int *)    R_alloc((size_t) nb->K + 1, sizeof(int));
  ws->acc = (double *) R_alloc((size_t) nb->K + 1, sizeof(double));
}


// The indices from a feature's m non-zero state values y (states st, in
// order). which: one index (0 .. 5), or -1 for all. out[NB_N_INDEX];
// returns the total.
static double nb_indices (const nb_t *nb, const double *y, const int *st, int m,
                          int which, double *out) {

  double T = 0;
  for (int j = 0; j < m; j++) T += y[j];

  int all = which < 0;
  if (!(T > 0)) {
    for (int k = 0; k < NB_N_INDEX; k++) out[k] = NA_REAL;
    out[NB_OCCURRENCE] = 0;
    return 0;
  }

  int K = nb->K;
  const double *q = nb->q;
  double s2 = 0, sl = 0, sh = 0, sf = 0;
  int do_l = all || which == NB_LEVINS || which == NB_LEVINS_STD;
  int do_s = all || which == NB_SHANNON;
  int do_h = all || which == NB_HURLBERT;
  int do_f = all || which == NB_FEINSINGER;

  for (int j = 0; j < m; j++) {
    double p  = y[j] / T;
    double qj = q ? q[st[j]] : 1.0 / K;
    if (do_l) s2 += p * p;
    if (do_s) sl += p * log(p);
    if (do_h) sh += p * p / qj;
    if (do_f) sf += p < qj ? p : qj;
  }

  double B = 1 / s2;
  out[NB_LEVINS]     = B;
  out[NB_LEVINS_STD] = K > 1 ? (B - 1) / (K - 1) : NA_REAL;
  out[NB_SHANNON]    = -sl;
  out[NB_HURLBERT]   = 1 / sh;
  out[NB_FEINSINGER] = sf;
  out[NB_OCCURRENCE] = m;
  return T;
}


// The non-zero state values of one feature, from its raw values x[k] in
// used samples smp[k] (k = 0 .. cnt-1, in sample order). Returns m.
static int nb_states (const nb_t *nb, nb_ws_t *ws, const double *div,
                      const double *x, const int *smp, int cnt) {
  int m = 0;
  if (!nb->grouped) {
    for (int k = 0; k < cnt; k++) {
      if (!(x[k] > 0)) continue;
      int i = smp[k];
      ws->y[m] = nb_tr(nb->norm, x[k], div[i]);
      ws->st[m++] = i;
    }
    return m;
  }
  double *acc = ws->acc;
  for (int g = 0; g < nb->K; g++) acc[g] = 0;
  for (int k = 0; k < cnt; k++) {
    if (!(x[k] > 0)) continue;
    int i = smp[k];
    acc[nb->state[i]] += nb_tr(nb->norm, x[k], div[i]);
  }
  for (int g = 0; g < nb->K; g++)
    if (acc[g] > 0) { ws->y[m] = acc[g] / nb->gsize[g]; ws->st[m++] = g; }
  return m;
}



//======================================================
// Observed values.
//======================================================

// Each used sample's total and sum of squares, from the table (exact for
// counts below 2^53 / their size).
static void nb_obs_sums (const nb_t *nb, const da_table_t *tab, double *dep, double *ss) {
  for (int i = 0; i < nb->n; i++) dep[i] = ss[i] = 0;
  for (int f = 0; f < tab->D; f++)
    for (int e = tab->fpos[f]; e < tab->fpos[f + 1]; e++) {
      int i = nb->inv[tab->fsam[e]];
      if (i < 0) continue;
      double v = tab->fval[e];
      dep[i] += v; ss[i] += v * v;
    }
}

// One feature's raw values in used samples, from the table.
static int nb_obs_column (const nb_t *nb, const da_table_t *tab, int f, double *x, int *smp) {
  int cnt = 0;
  for (int e = tab->fpos[f]; e < tab->fpos[f + 1]; e++) {
    int i = nb->inv[tab->fsam[e]];
    if (i < 0) continue;
    x[cnt] = tab->fval[e]; smp[cnt++] = i;
  }
  return cnt;
}


static const nb_t       *ob_nb;
static const da_table_t *ob_tab;
static const double     *ob_div;
static nb_ws_t          *ob_ws;
static double          **ob_x;
static int             **ob_smp;
static double           *ob_total;
static double           *ob_out;   // D x NB_N_INDEX

static void *obs_worker (void *arg) {
  int thread_i  = ((worker_t *) arg)->i;
  int n_threads = ((worker_t *) arg)->n;
  const nb_t *nb = ob_nb;
  int D = nb->D;
  double out[NB_N_INDEX];
  for (int f = thread_i; f < D; f += n_threads) {
    int cnt = nb_obs_column(nb, ob_tab, f, ob_x[thread_i], ob_smp[thread_i]);
    int m   = nb_states(nb, ob_ws + thread_i, ob_div, ob_x[thread_i], ob_smp[thread_i], cnt);
    ob_total[f] = nb_indices(nb, ob_ws[thread_i].y, ob_ws[thread_i].st, m, -1, out);
    for (int k = 0; k < NB_N_INDEX; k++) ob_out[(size_t) k * D + f] = out[k];
  }
  return NULL;
}

// Observed indices of every feature into total[D] and out[NB_N_INDEX x D]
// (index-major).
static void nb_observed (const nb_t *nb, const da_table_t *tab, int nt, double *total, double *out) {

  double *dep = (double *) R_alloc((size_t) nb->n + 1, sizeof(double));
  double *ss  = (double *) R_alloc((size_t) nb->n + 1, sizeof(double));
  double *div = (double *) R_alloc((size_t) nb->n + 1, sizeof(double));
  nb_obs_sums(nb, tab, dep, ss);
  nb_divisors(nb, dep, ss, div);

  nb_ws_t *ws  = (nb_ws_t *) R_alloc((size_t) nt, sizeof(nb_ws_t));
  double **x   = (double **) R_alloc((size_t) nt, sizeof(double *));
  int    **smp = (int **)    R_alloc((size_t) nt, sizeof(int *));
  for (int t = 0; t < nt; t++) {
    nb_ws_init(nb, ws + t);
    x[t]   = (double *) R_alloc((size_t) nb->n + 1, sizeof(double));
    smp[t] = (int *)    R_alloc((size_t) nb->n + 1, sizeof(int));
  }

  ob_nb = nb; ob_tab = tab; ob_div = div; ob_ws = ws; ob_x = x; ob_smp = smp;
  ob_total = total; ob_out = out;
  run_parallel(obs_worker, nt, nb->D < 100 ? 100 : nb->D);
}



//======================================================
// R interface: observed indices. For a table of n
// samples and D features (`margin` as in ecomatrix.c),
// `state` (one integer per sample: 0 .. K - 1, or -1 to
// leave it out), K, `resources` (NULL, or K values
// summing to 1) and `norm` (NB_* code):
//
// Returns list(total, levins, levins_std, shannon,
// hurlbert, feinsinger, occurrence), each of length D.
//======================================================
SEXP C_niche_breadth(
    SEXP sexp_counts, SEXP sexp_margin, SEXP sexp_norm, SEXP sexp_state,
    SEXP sexp_K, SEXP sexp_resources, SEXP sexp_cpus ) {

  int nt = asInteger(sexp_cpus);
  if (nt < 1) nt = 1;

  da_table_t tab;
  da_table_init(sexp_counts, sexp_margin, 0, 0, nt, &tab);
  if (LENGTH(sexp_state) != tab.n) error("`state` must have one value per sample.");  // # nocov

  nb_t nb;
  nb_setup(&nb, sexp_state, asInteger(sexp_K), sexp_resources, asInteger(sexp_norm), tab.D);
  int D = tab.D;

  SEXP result = PROTECT(allocVector(VECSXP, 1 + NB_N_INDEX));
  SEXP total  = PROTECT(allocVector(REALSXP, D));
  SEXP vals   = PROTECT(allocMatrix(REALSXP, D, NB_N_INDEX));

  nt = threads_for(nt, (double) tab.fpos[D] * 20 + (double) D * nb.K, 2e5);
  nb_observed(&nb, &tab, nt, REAL(total), REAL(vals));

  SET_VECTOR_ELT(result, 0, total);
  const char *nms[] = { "total", "levins", "levins_std", "shannon", "hurlbert",
                        "feinsinger", "occurrence" };
  SEXP names = PROTECT(allocVector(STRSXP, 1 + NB_N_INDEX));
  SET_STRING_ELT(names, 0, mkChar(nms[0]));
  for (int k = 0; k < NB_N_INDEX; k++) {
    SEXP v = allocVector(REALSXP, D);
    SET_VECTOR_ELT(result, k + 1, v);
    memcpy(REAL(v), REAL(vals) + (size_t) k * D, (size_t) D * sizeof(double));
    SET_STRING_ELT(names, k + 1, mkChar(nms[k + 1]));
  }
  setAttrib(result, R_NamesSymbol, names);

  UNPROTECT(4);
  return result;
}



//======================================================
// The test.
//======================================================

// The used samples' totals (depth[n]) and the features' totals over them
// (ftot[D]), as ints; returns the fill. inv: each sample's used index, or
// -1 to leave it out (NULL: every sample).
static int nb_margins (const da_table_t *tab, const int *inv, int n, int *depth, int *ftot) {
  double *dd = (double *) R_alloc((size_t) n + 1, sizeof(double));
  for (int i = 0; i < n; i++) dd[i] = 0;
  int fill = 0;
  for (int f = 0; f < tab->D; f++) {
    double ft = 0;
    for (int e = tab->fpos[f]; e < tab->fpos[f + 1]; e++) {
      int i = inv ? inv[tab->fsam[e]] : tab->fsam[e];
      if (i < 0 || !(tab->fval[e] > 0)) continue;
      ft += tab->fval[e]; dd[i] += tab->fval[e]; fill++;
    }
    if (ft > INT_MAX) error("A feature's total is above %d.", INT_MAX);  // # nocov
    ftot[f] = (int) ft;
  }
  for (int i = 0; i < n; i++) {
    if (dd[i] > INT_MAX) error("A sample's total is above %d.", INT_MAX);  // # nocov
    depth[i] = (int) dd[i];
  }
  return fill;
}

static struct {
  const nb_t   *nb;
  cnull_t      *cn;
  cnull_ws_t   *cws;       // per thread
  nb_ws_t      *ws;        // per thread
  double      **x, **dep, **ss, **div;  // per thread: n
  int         **smp;       // per thread: n
  int           index;
  uint64_t      seed;
  SEXP          tables;    // supplied null tables, or R_NilValue
  const double **tab_ptr;  // their values (n_all x D each)
  int           f0, f1;    // this block's features
  int           r0, nr;    // this round's draws
  int           n_draws;
  int           next;      // the next draw to claim
  double       *vals;      // (f1 - f0) x n_draws, by feature
  int          *failed;    // per draw
} nt_;


// Claims draws one at a time, so that threads stay busy when draws take
// different times; each draw's values depend only on its stream.
static void *test_worker (void *arg) {

  int thread_i = ((worker_t *) arg)->i;
  const nb_t *nb = nt_.nb;
  int n = nb->n, R = nt_.n_draws;
  cnull_ws_t *cws = nt_.cws + thread_i;
  nb_ws_t    *ws  = nt_.ws  + thread_i;
  double *x = nt_.x[thread_i], *dep = nt_.dep[thread_i], *ss = nt_.ss[thread_i];
  double *div = nt_.div[thread_i];
  int *smp = nt_.smp[thread_i];
  int *map = cws->map;
  double out[NB_N_INDEX];

  for (;;) {

    int b = __atomic_fetch_add(&nt_.next, 1, __ATOMIC_RELAXED);
    if (b >= nt_.nr) break;
    int r = nt_.r0 + b;

    if (nt_.tab_ptr) {
      const double *tv = nt_.tab_ptr[r];
      for (int f = 0; f < nb->D; f++)
        for (int i = 0; i < n; i++)
          map[(size_t) f * n + i] = (int) tv[(size_t) f * nb->n_all + nb->use[i]];
      nt_.failed[r] = 0;
    }
    else {
      nt_.failed[r] = cnull_draw(nt_.cn, cws, nt_.seed, (uint64_t) r);
    }

    // Each sample's total and sum of squares in this table.
    for (int i = 0; i < n; i++) dep[i] = ss[i] = 0;
    if (nb->norm == NB_PERCENT || nb->norm == NB_HELLINGER || nb->norm == NB_CHORD) {
      for (int f = 0; f < nb->D; f++) {
        const int *col = map + (size_t) f * n;
        for (int i = 0; i < n; i++) {
          double v = col[i];
          dep[i] += v; ss[i] += v * v;
        }
      }
    }
    nb_divisors(nb, dep, ss, div);

    for (int f = nt_.f0; f < nt_.f1; f++) {
      const int *col = map + (size_t) f * n;
      int cnt = 0;
      for (int i = 0; i < n; i++)
        if (col[i] > 0) { x[cnt] = col[i]; smp[cnt++] = i; }
      int m = nb_states(nb, ws, div, x, smp, cnt);
      nb_indices(nb, ws->y, ws->st, m, nt_.index, out);
      nt_.vals[(size_t) (f - nt_.f0) * R + r] = out[nt_.index];
    }
  }
  return NULL;
}


// Per feature: summaries of its null values (in draw order).
static struct {
  const double *vals, *obs;
  int     n_draws, f0, f1;
  double  plo, phi;
  double *buf;            // per thread: n_draws
  double *mean, *sd, *lo, *hi, *n_ge, *n_le, *n_used;
} ns_;

static int cmp_dbl (const void *a, const void *b) {
  double x = *(const double *) a, y = *(const double *) b;
  return (x > y) - (x < y);
}

// The type 7 quantile (Hyndman & Fan 1996) of sorted v[0 .. R-1].
static double quantile7 (const double *v, int R, double p) {
  double h  = 1 + (R - 1) * p;
  int    lo = (int) floor(h), hi = (int) ceil(h);
  double q  = v[lo - 1];
  if (h > lo && v[hi - 1] != q) q = (1 - (h - lo)) * q + (h - lo) * v[hi - 1];
  return q;
}

static void *summary_worker (void *arg) {
  int thread_i  = ((worker_t *) arg)->i;
  int n_threads = ((worker_t *) arg)->n;
  int R = ns_.n_draws;
  double *buf = ns_.buf + (size_t) thread_i * R;

  for (int f = ns_.f0 + thread_i; f < ns_.f1; f += n_threads) {
    const double *v = ns_.vals + (size_t) (f - ns_.f0) * R;
    double o = ns_.obs[f];
    int k = 0;
    double sum = 0, ge = 0, le = 0;
    for (int r = 0; r < R; r++) {
      double x = v[r];
      if (ISNAN(x)) continue;
      buf[k++] = x;
      sum += x;
      if (!ISNAN(o)) {
        double tol = 1e-12 * (fabs(o) > fabs(x) ? fabs(o) : fabs(x));
        if (x >= o - tol) ge++;
        if (x <= o + tol) le++;
      }
    }
    ns_.n_used[f] = k;
    if (k == 0) {
      ns_.mean[f] = ns_.sd[f] = ns_.lo[f] = ns_.hi[f] = NA_REAL;
      ns_.n_ge[f] = ns_.n_le[f] = NA_REAL;
      continue;
    }
    double mu = sum / k, m2 = 0;
    for (int j = 0; j < k; j++) m2 += (buf[j] - mu) * (buf[j] - mu);
    ns_.mean[f] = mu;
    ns_.sd[f]   = k > 1 ? sqrt(m2 / (k - 1)) : NA_REAL;
    qsort(buf, (size_t) k, sizeof(double), cmp_dbl);
    ns_.lo[f]   = quantile7(buf, k, ns_.plo);
    ns_.hi[f]   = quantile7(buf, k, ns_.phi);
    ns_.n_ge[f] = ISNAN(o) ? NA_REAL : ge;
    ns_.n_le[f] = ISNAN(o) ? NA_REAL : le;
  }
  return NULL;
}



//======================================================
// R interface: the test. As C_niche_breadth(), for a
// table of whole numbers, with:
//   index      NB_* index code (one index).
//   model      CNULL_* code.
//   n_draws, seed.
//   tables     NULL, or a list of n_draws null tables
//              (numeric n x D matrices, samples x
//              features), used instead of drawing.
//   probs      c(lower, upper): the interval's quantiles.
//   mem_limit  Bytes for the n_draws x D null values;
//              above it, features go in blocks.
//   keep       TRUE: also return the null values.
//
// Returns list(obs, null_mean, null_sd, lower, upper,
// n_ge, n_le, n_used, n_failed, null), where n_ge and
// n_le count null values >= and <= the observed (within
// a relative 1e-12), and null is an n_draws x D matrix
// (keep) or NULL.
//======================================================
SEXP C_niche_breadth_test(
    SEXP sexp_counts, SEXP sexp_margin, SEXP sexp_norm, SEXP sexp_state,
    SEXP sexp_K, SEXP sexp_resources, SEXP sexp_index, SEXP sexp_model,
    SEXP sexp_n_draws, SEXP sexp_seed, SEXP sexp_tables, SEXP sexp_probs,
    SEXP sexp_mem_limit, SEXP sexp_keep, SEXP sexp_cpus ) {

  int    n_thr   = asInteger(sexp_cpus);
  int    index   = asInteger(sexp_index);
  int    model   = asInteger(sexp_model);
  int    R       = asInteger(sexp_n_draws);
  int    keep    = asLogical(sexp_keep);
  double mem_lim = asReal(sexp_mem_limit);
  if (n_thr < 1) n_thr = 1;
  if (R < 1 || index < 0 || index >= NB_N_INDEX) error("Bad arguments.");  // # nocov

  da_table_t tab;
  da_table_init(sexp_counts, sexp_margin, 0, 0, n_thr, &tab);
  if (LENGTH(sexp_state) != tab.n) error("`state` must have one value per sample.");  // # nocov

  nb_t nb;
  nb_setup(&nb, sexp_state, asInteger(sexp_K), sexp_resources, asInteger(sexp_norm), tab.D);
  int n = nb.n, D = tab.D;

  // Observed values.
  double *total = (double *) R_alloc((size_t) D + 1, sizeof(double));
  double *ovals = (double *) R_alloc((size_t) D * NB_N_INDEX + 1, sizeof(double));
  nb_observed(&nb, &tab, threads_for(n_thr, (double) tab.fpos[D] * 20, 2e5), total, ovals);
  const double *obs = ovals + (size_t) index * D;

  // Margins of the used samples, and the observed fill.
  int *depth = (int *) R_alloc((size_t) n + 1, sizeof(int));
  int *ftot  = (int *) R_alloc((size_t) D + 1, sizeof(int));
  int  fill  = nb_margins(&tab, nb.inv, n, depth, ftot);

  cnull_t cn;
  cnull_init(&cn, model, n, D, depth, ftot, fill);

  // Supplied tables.
  const double **tab_ptr = NULL;
  if (!isNull(sexp_tables)) {
    if (LENGTH(sexp_tables) != R) error("`tables` must hold n_draws tables.");  // # nocov
    tab_ptr = (const double **) R_alloc((size_t) R, sizeof(double *));
    for (int r = 0; r < R; r++) {
      SEXP t = VECTOR_ELT(sexp_tables, r);
      if (TYPEOF(t) != REALSXP || XLENGTH(t) != (R_xlen_t) nb.n_all * D)
        error("Each null table must be a numeric matrix of the table's size.");  // # nocov
      tab_ptr[r] = REAL(t);
    }
  }

  // Threads: as many as the work and the memory allow.
  double per_thr = cnull_ws_bytes(model, n, D) + 40.0 * n + 24.0 * nb.K;
  int nt = n_thr;
  if (nt > R) nt = R;
  double cap = floor(2147483648.0 / per_thr);
  if (cap < 1) cap = 1;
  if (nt > cap) nt = (int) cap;

  nt_.nb = &nb; nt_.cn = &cn; nt_.index = index; nt_.n_draws = R;
  nt_.seed = (uint64_t) (int64_t) asInteger(sexp_seed);
  nt_.tab_ptr = tab_ptr;
  nt_.cws = (cnull_ws_t *) R_alloc((size_t) nt, sizeof(cnull_ws_t));
  nt_.ws  = (nb_ws_t *)    R_alloc((size_t) nt, sizeof(nb_ws_t));
  nt_.x   = (double **)    R_alloc((size_t) nt, sizeof(double *));
  nt_.dep = (double **)    R_alloc((size_t) nt, sizeof(double *));
  nt_.ss  = (double **)    R_alloc((size_t) nt, sizeof(double *));
  nt_.div = (double **)    R_alloc((size_t) nt, sizeof(double *));
  nt_.smp = (int **)       R_alloc((size_t) nt, sizeof(int *));
  for (int t = 0; t < nt; t++) {
    cnull_ws_init(&cn, nt_.cws + t);
    nb_ws_init(&nb, nt_.ws + t);
    nt_.x[t]   = (double *) R_alloc((size_t) n + 1, sizeof(double));
    nt_.dep[t] = (double *) R_alloc((size_t) n + 1, sizeof(double));
    nt_.ss[t]  = (double *) R_alloc((size_t) n + 1, sizeof(double));
    nt_.div[t] = (double *) R_alloc((size_t) n + 1, sizeof(double));
    nt_.smp[t] = (int *)    R_alloc((size_t) n + 1, sizeof(int));
  }
  nt_.failed = (int *) R_alloc((size_t) R, sizeof(int));

  // Feature blocks within the memory limit.
  double fb = floor(mem_lim / (8.0 * R));
  int blk = fb < 1 ? 1 : fb > D ? D : (int) fb;
  if (blk < 1) blk = 1;
  nt_.vals = (double *) R_alloc((size_t) blk * R + 1, sizeof(double));

  SEXP result = PROTECT(allocVector(VECSXP, 10));
  const char *nms[] = { "obs", "null_mean", "null_sd", "lower", "upper",
                        "n_ge", "n_le", "n_used", "n_failed", "null" };
  SEXP res_v[8];
  for (int k = 0; k < 8; k++) {
    res_v[k] = allocVector(REALSXP, D);
    SET_VECTOR_ELT(result, k, res_v[k]);
  }
  SEXP sexp_null = R_NilValue;
  if (keep) {
    sexp_null = allocMatrix(REALSXP, R, D);
    SET_VECTOR_ELT(result, 9, sexp_null);
  }
  memcpy(REAL(res_v[0]), obs, (size_t) D * sizeof(double));

  ns_.obs = obs; ns_.n_draws = R; ns_.vals = nt_.vals;
  ns_.plo = REAL(sexp_probs)[0]; ns_.phi = REAL(sexp_probs)[1];
  int nts = threads_for(n_thr, (double) blk * R * 20, 2e5);
  ns_.buf = (double *) R_alloc((size_t) nts * R, sizeof(double));
  ns_.mean = REAL(res_v[1]); ns_.sd = REAL(res_v[2]); ns_.lo = REAL(res_v[3]);
  ns_.hi = REAL(res_v[4]); ns_.n_ge = REAL(res_v[5]); ns_.n_le = REAL(res_v[6]);
  ns_.n_used = REAL(res_v[7]);

  // Rounds of draws between checks for an interrupt.
  int round = 8 * nt;
  if (round < 16) round = 16;

  for (int f0 = 0; f0 < D; f0 += blk) {
    nt_.f0 = f0;
    nt_.f1 = f0 + blk < D ? f0 + blk : D;
    for (int r0 = 0; r0 < R; r0 += round) {
      nt_.r0   = r0;
      nt_.nr   = r0 + round <= R ? round : R - r0;
      nt_.next = 0;
      run_parallel(test_worker, nt, nt > 1 ? 1000 : 1);
      if (user_interrupted()) {  // # nocov start: needs a user interrupt
        UNPROTECT(1);
        error("Interrupted.");
      }                          // # nocov end
    }
    ns_.f0 = nt_.f0; ns_.f1 = nt_.f1;
    run_parallel(summary_worker, nts, nts > 1 ? 1000 : 1);
    if (keep)
      for (int f = nt_.f0; f < nt_.f1; f++)
        for (int r = 0; r < R; r++)
          REAL(sexp_null)[(size_t) f * R + r] = nt_.vals[(size_t) (f - nt_.f0) * R + r];
  }

  int n_failed = 0;
  for (int r = 0; r < R; r++) n_failed += nt_.failed[r];
  SET_VECTOR_ELT(result, 8, ScalarInteger(n_failed));

  SEXP names = PROTECT(allocVector(STRSXP, 10));
  for (int k = 0; k < 10; k++) SET_STRING_ELT(names, k, mkChar(nms[k]));
  setAttrib(result, R_NamesSymbol, names);

  UNPROTECT(2);
  return result;
}



//======================================================
// R interface: null tables, for the tests. For a table
// of whole numbers (samples x features, `margin` as in
// ecomatrix.c), the CNULL_* model, n_draws and seed:
// returns a list of n_draws dense n x D matrices.
//======================================================
SEXP C_count_null_tables(
    SEXP sexp_counts, SEXP sexp_margin, SEXP sexp_model, SEXP sexp_n_draws,
    SEXP sexp_seed ) {

  int model = asInteger(sexp_model);
  int R     = asInteger(sexp_n_draws);

  da_table_t tab;
  da_table_init(sexp_counts, sexp_margin, 0, 0, 1, &tab);
  int n = tab.n, D = tab.D;

  int *depth = (int *) R_alloc((size_t) n + 1, sizeof(int));
  int *ftot  = (int *) R_alloc((size_t) D + 1, sizeof(int));
  int  fill  = nb_margins(&tab, NULL, n, depth, ftot);

  cnull_t cn;
  cnull_init(&cn, model, n, D, depth, ftot, fill);
  cnull_ws_t ws;
  cnull_ws_init(&cn, &ws);

  SEXP result = PROTECT(allocVector(VECSXP, R));
  for (int r = 0; r < R; r++) {
    cnull_draw(&cn, &ws, (uint64_t) (int64_t) asInteger(sexp_seed), (uint64_t) r);
    SEXP m = allocMatrix(INTSXP, n, D);
    SET_VECTOR_ELT(result, r, m);
    memcpy(INTEGER(m), ws.map, (size_t) n * D * sizeof(int));
  }
  UNPROTECT(1);
  return result;
}



//======================================================
// R interface: community breadth. For a table (`margin`
// as in ecomatrix.c) and b (one breadth per feature, NA
// to leave a feature out): per sample, the mean of b over
// its features with a value > 0, weighted by the values
// (weighted = 1) or not. NA for a sample with none.
//======================================================
SEXP C_niche_breadth_community(
    SEXP sexp_counts, SEXP sexp_margin, SEXP sexp_b, SEXP sexp_weighted ) {

  int weighted = asLogical(sexp_weighted);
  da_table_t tab;
  da_table_init(sexp_counts, sexp_margin, 0, 0, 1, &tab);
  int n = tab.n, D = tab.D;
  if (LENGTH(sexp_b) != D) error("`b` must have one value per feature.");  // # nocov
  const double *b = REAL(sexp_b);

  double *num = (double *) R_alloc((size_t) n + 1, sizeof(double));
  double *den = (double *) R_alloc((size_t) n + 1, sizeof(double));
  for (int s = 0; s < n; s++) num[s] = den[s] = 0;

  for (int f = 0; f < D; f++) {
    if (ISNAN(b[f])) continue;
    for (int e = tab.fpos[f]; e < tab.fpos[f + 1]; e++) {
      double v = tab.fval[e];
      if (!(v > 0)) continue;
      double w = weighted ? v : 1;
      num[tab.fsam[e]] += w * b[f];
      den[tab.fsam[e]] += w;
    }
  }

  SEXP result = PROTECT(allocVector(REALSXP, n));
  for (int s = 0; s < n; s++) REAL(result)[s] = den[s] > 0 ? num[s] / den[s] : NA_REAL;
  UNPROTECT(1);
  return result;
}



// Hypergeometric draws, for the sampler's tests: n_draws values of
// Hypergeometric(good, bad, sample), from stream 0 of seed.
SEXP C_rng_hypergeom (SEXP sexp_n_draws, SEXP sexp_good, SEXP sexp_bad, SEXP sexp_sample,
                      SEXP sexp_seed) {
  int  nd = asInteger(sexp_n_draws);
  SEXP out = PROTECT(allocVector(REALSXP, nd));
  rng_t rng;
  rng_seed(&rng, (uint64_t) (int64_t) asInteger(sexp_seed), 0);
  int64_t good = (int64_t) asReal(sexp_good), bad = (int64_t) asReal(sexp_bad);
  int64_t smp  = (int64_t) asReal(sexp_sample);
  for (int i = 0; i < nd; i++) REAL(out)[i] = (double) rng_hypergeom(&rng, good, bad, smp);
  UNPROTECT(1);
  return out;
}
