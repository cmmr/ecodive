// Copyright (c) 2026 ecodive authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// The Stegen community-assembly framework: beta MPD and beta MNTD (Webb et
// al. 2008; Fine & Kembel 2011), beta NTI (Stegen et al. 2012, 2013), the
// abundance-based Raup-Crick of Bray-Curtis (Stegen et al. 2013, after
// Chase et al. 2011) and Chase et al.'s incidence-based Raup-Crick, for
// beta_mpd(), beta_mntd() (and their weighted forms), beta_nti(),
// raup_crick_bray() and raup_crick_null(). Written from the papers and
// from the documented behaviour and outputs of picante, iCAMP and vegan
// (none of whose source was read); see plans/assembly_processes.md.
//
//
// Beta MNTD and beta MPD (C_beta_phylo)
// --------------------------------------
// With f the abundances of a sample (raw counts: the weighted forms divide
// by the sample's total W), and d patristic distances along the tree:
//
//   weighted MNTD    1/2 [ sum_{i in k} f_ik/W_k min_{j in l} d_ij
//                        + sum_{j in l} f_jl/W_l min_{i in k} d_ij ]
//   unweighted MNTD  [ sum_{i in k} min_j d_ij + sum_{j in l} min_i d_ij ]
//                    / (S_k + S_l)
//   weighted MPD     sum_{i in k} sum_{j in l} f_ik f_jl d_ij / (W_k W_l)
//   unweighted MPD   the same with f = 1.
//
// A taxon in both samples is at distance 0 from itself.
//
// MNTD with a tree: for a sample l, the distance from every tip of the
// tree to the nearest tip of l takes two passes over the tree (the nearest
// below each node, bottom-up; then the nearest outside it, top-down). Then
// the term of each partner k is a lookup per taxon of k. Each pair's two
// terms are written to two slots (one from each sample's pass), so that
// samples can be processed on any thread, and summed in a fixed order.
//
// MPD with a tree: on the "virtual tree" of the union of the two samples'
// tips (ptree_vtree(), in phylo_structure.c), with w_A, w_B the two
// samples' weights below each edge,
//   sum_e L_e (w_A,e (W_B - w_B,e) + w_B,e (W_A - w_A,e)) / (W_A W_B).
//
// With `taxa_dm` instead of a tree, distances are read from the packed
// triangle: O(S_k S_l) per pair.
//
// Null draws (beta NTI): draw r shuffles the taxa across the tree's tips
// (Stegen's "taxa shuffle"; the tree pruned to the table's taxa), with PCG
// stream r, the same shuffle for every pair. Draws run in rounds; each
// task is one draw, over every sample. After a round, the values are
// folded into each pair's running mean and sum of squares (Welford) in
// draw order, so results are identical for any number of threads.
//
//
// Raup-Crick (C_raup_crick)
// -------------------------
// The regional pool is the table's taxa; o_i is the number of samples
// holding taxon i and m_i its mean relative abundance over the non-empty
// samples (iCAMP's default `meta.ab`). A null community for a sample with
// S taxa and N individuals:
//
//   1. S distinct taxa drawn without replacement, each draw with
//      probability proportional to o_i among the taxa not yet drawn
//      (vegan's "r1" null model; Chase et al. 2011);
//   2. (abundance) one individual each, then the other N - S individuals
//      multinomially among the S drawn taxa, with probabilities
//      proportional to m_i (Stegen et al. 2013): one at a time from an
//      alias table (Vose 1991) when there are at most ALIAS_RATIO per
//      taxon, else by conditional binomials (rng_multinom()). The alias
//      draws use one 32-bit number each, so their probabilities are kept
//      to within about S / 2^32.
//
// Step 1 draws a uniform entry of the table's non-zero entries (taxon i
// has o_i of them), rejecting taxa already drawn, while the drawn taxa
// hold less than half the entries; then from a Fenwick tree of the
// remaining counts (exact integer arithmetic). Both draw from the same
// distribution, so the switch changes speed, not results.
//
// Each draw r makes one null table: a null community for every sample, k
// from PCG stream r * n + k, used for all of k's pairs (as iCAMP's RC.pc()
// and vegan's oecosimu() do), so a pair's values don't depend on `pairs`
// or the number of threads. Draws are the parallel tasks.
//
//   mode 0, raup_crick_bray(): each pair's Bray-Curtis dissimilarity,
//     (N_k + N_l - 2 sum min) / (N_k + N_l), compared with the observed
//     one (exact integer ratios, so equal ratios tie exactly).
//   mode 1, raup_crick_null(): presence only (step 1), and the number of
//     taxa each pair shares.
//
// Returned per pair: the observed statistic, and the numbers of null
// values below, equal to, and above it.
//
// Lemire, D. (2019). Fast random integer generation in an interval. ACM
// Transactions on Modeling and Computer Simulation, 29(1), 3.
// Vose, M. D. (1991). A linear algorithm for generating random numbers
// with a given distribution. IEEE Transactions on Software Engineering,
// 17(9), 972-975.

#include "ecodive.h"

#define STOP(...) do { free_all(); error(__VA_ARGS__); } while (0)

// Null communities: individuals one at a time (alias table) when there are
// at most this many per taxon to add, else conditional binomials.
#ifndef ALIAS_RATIO
#define ALIAS_RATIO 12
#endif


//======================================================
// The observed table, CSR, non-zero values only.
//======================================================
typedef struct {
  int     n, D, nnz;
  int    *rpos, *ridx;
  double *rval;
} csr_t;

static void read_csr (SEXP sexp_counts, SEXP sexp_margin, csr_t *x) {
  init_n_ptrs(20);
  ecomatrix_t *em = new_ecomatrix(sexp_counts, sexp_margin);
  int n = em->n_samples, D = em->n_otus, nnz = 0;
  for (int e = 0; e < em->nnz; e++) {
    double v = em->val_vec[e];
    if (ISNAN(v) || !R_FINITE(v)) STOP("`counts` must not contain NA, NaN, or infinite values.");
    if (v < 0)                    STOP("`counts` must not contain negative values.");
    if (v > 0) nnz++;
  }
  x->n = n; x->D = D; x->nnz = nnz;
  x->rpos = (int *)    R_alloc((size_t) n + 1, sizeof(int));
  x->ridx = (int *)    R_alloc((size_t) nnz + 1, sizeof(int));
  x->rval = (double *) R_alloc((size_t) nnz + 1, sizeof(double));
  int k = 0;
  x->rpos[0] = 0;
  for (int i = 0; i < n; i++) {
    for (int e = em->pos_vec[i]; e < em->pos_vec[i + 1]; e++)
      if (em->val_vec[e] > 0) { x->ridx[k] = em->otu_vec[e]; x->rval[k++] = em->val_vec[e]; }
    x->rpos[i + 1] = k;
  }
  free_all();
}


//======================================================
// The pairs: all (i < j), or those listed (1-based
// positions in the distance triangle, sorted, unique).
// pi[p] < pj[p]; pd[p] the 0-based position.
//======================================================
typedef struct {
  int     P;
  int    *pi, *pj;
  double *pd;      // positions as doubles (n_dist can pass 2^31)
} pairs_t;

static void make_pairs (SEXP sexp_pairs, int n, pairs_t *pr) {
  double n_dist = (double) n * (n - 1) / 2;
  if (isNull(sexp_pairs)) {
    if (n_dist > INT_MAX) error("Too many samples: use `pairs`."); // # nocov
    int P = (int) n_dist, p = 0;
    pr->P  = P;
    pr->pi = (int *)    R_alloc(P > 0 ? P : 1, sizeof(int));
    pr->pj = (int *)    R_alloc(P > 0 ? P : 1, sizeof(int));
    pr->pd = (double *) R_alloc(P > 0 ? P : 1, sizeof(double));
    for (int c = 0; c < n; c++)
      for (int r = c + 1; r < n; r++, p++) { pr->pi[p] = c; pr->pj[p] = r; pr->pd[p] = p; }
    return;
  }
  int P = LENGTH(sexp_pairs);
  const double *v = REAL(sexp_pairs);
  pr->P  = P;
  pr->pi = (int *)    R_alloc(P > 0 ? P : 1, sizeof(int));
  pr->pj = (int *)    R_alloc(P > 0 ? P : 1, sizeof(int));
  pr->pd = (double *) R_alloc(P > 0 ? P : 1, sizeof(double));
  // Column c (0-based) of the triangle starts at position start(c).
  int    c     = 0;
  double start = 0;
  for (int p = 0; p < P; p++) {
    double d = v[p] - 1;
    if (!(d >= 0 && d < n_dist) || (p > 0 && !(v[p] > v[p - 1])))
      error("Invalid arguments to C_beta_phylo()."); // # nocov
    while (d >= start + (n - 1 - c)) { start += n - 1 - c; c++; }
    pr->pi[p] = c;
    pr->pj[p] = c + 1 + (int) (d - start);
    pr->pd[p] = d;
  }
}



//======================================================
// Beta MPD / MNTD: shared state.
//======================================================
typedef struct {
  const csr_t   *x;
  const pairs_t *pr;
  const ptree_t *pt;      // tree, or NULL
  const double  *dm;      // packed T x T triangle, or NULL
  int     T, stat, weighted;
  int    *tq;             // tip id -> preorder number (tree)
  int    *c2;             // preorder number -> its second child (tree)
  double *W;              // per sample: total (weighted) or richness
  // Per sample l: its partners, as (k, p, slot).
  int    *apos, *ak, *ap, *as;
  // Draws.
  uint64_t seed;
  const int *perms;       // supplied shuffles (n_draws x D), or NULL
  int     r0, nb;
  double *buf;            // nb x 2P
  // Per-thread scratch.
  ptree_ws_t *ws;
  double **b1, **up;      // N each (tree MNTD)
  int    **tipof;         // D: each taxon's tip under this draw
  int    **fq;            // D: its preorder number (tree)
  int    **mk;            // T: union marks (MPD)
  int    **rec;           // T: shuffle scratch
  int    **utip;  double **uw, **wa, **wb;
} bp_ctx_t;

static bp_ctx_t bp;


// Nearest tip of sample l, at every node (preorder), into nn.
static void nearest_tips (int thread, int l, double *nn) {
  const ptree_t *pt = bp.pt;
  int     N  = pt->N;
  double *b  = bp.b1[thread], *up = bp.up[thread];
  const int *par = pt->par, *fq = bp.fq[thread];
  const double *len = pt->len;
  for (int q = 0; q < N; q++) b[q] = R_PosInf;
  for (int e = bp.x->rpos[l]; e < bp.x->rpos[l + 1]; e++) b[fq[bp.x->ridx[e]]] = 0;
  for (int q = N - 1; q > 0; q--) {
    double c = b[q] + len[q];
    if (c < b[par[q]]) b[par[q]] = c;
  }
  up[0] = R_PosInf;
  for (int q = 1; q < N; q++) {
    int p = par[q];
    int s = (q == p + 1) ? bp.c2[p] : p + 1;
    double sib = b[s] + len[s];
    double u   = up[p] < sib ? up[p] : sib;
    up[q] = len[q] + u;
  }
  for (int q = 0; q < N; q++) nn[q] = b[q] < up[q] ? b[q] : up[q];
}


#define DMV(a, b) ((a) > (b) ? \
  dm[(size_t) (b) * T - (size_t) (b) * ((b) + 1) / 2 + (size_t) ((a) - (b) - 1)] : \
  dm[(size_t) (a) * T - (size_t) (a) * ((a) + 1) / 2 + (size_t) ((b) - (a) - 1)])


// Beta MPD of samples i and j (unnormalised sum; divided by W_i W_j).
static double bmpd_pair (int thread, int i, int j) {

  const csr_t *x = bp.x;
  const int   *tipof = bp.tipof[thread];
  int weighted = bp.weighted;

  if (!bp.pt) {
    const double *dm = bp.dm;
    size_t T = (size_t) bp.T;
    double s = 0;
    for (int e = x->rpos[i]; e < x->rpos[i + 1]; e++) {
      int    a  = tipof[x->ridx[e]];
      double wa = weighted ? x->rval[e] : 1, t = 0;
      for (int g = x->rpos[j]; g < x->rpos[j + 1]; g++) {
        int b = tipof[x->ridx[g]];
        if (a != b) t += (weighted ? x->rval[g] : 1) * DMV(a, b);
      }
      s += wa * t;
    }
    return s;
  }

  // The union of the two samples' tips, each tip's slot in mk (+1).
  int    *mk = bp.mk[thread], *utip = bp.utip[thread];
  double *uw = bp.uw[thread], *wa = bp.wa[thread], *wb = bp.wb[thread];
  int U = 0;
  for (int e = x->rpos[i]; e < x->rpos[i + 1]; e++) {
    int t = tipof[x->ridx[e]];
    mk[t] = U + 1; utip[U] = t; wa[U] = weighted ? x->rval[e] : 1; wb[U] = 0; U++;
  }
  for (int e = x->rpos[j]; e < x->rpos[j + 1]; e++) {
    int t = tipof[x->ridx[e]];
    double w = weighted ? x->rval[e] : 1;
    if (mk[t]) wb[mk[t] - 1] = w;
    else { mk[t] = U + 1; utip[U] = t; wa[U] = 0; wb[U] = w; U++; }
  }
  for (int u = 0; u < U; u++) { mk[utip[u]] = 0; uw[u] = u + 1; }

  ptree_ws_t *ws = bp.ws + thread;
  int m = ptree_vtree(bp.pt, ws, U, utip, uw);

  // ws->w holds each tip's slot + 1 (0 at the other nodes); ws->b1 and
  // ws->b2 are free here: the weights below each node.
  double *A = ws->b1, *B = ws->b2, WA = 0, WB = 0;
  for (int v = 0; v < m; v++) {
    int u = (int) ws->w[v];
    if (u > 0) { A[v] = wa[u - 1]; B[v] = wb[u - 1]; WA += A[v]; WB += B[v]; }
    else       { A[v] = B[v] = 0; }
  }
  for (int v = m - 1; v > 0; v--) { A[ws->par[v]] += A[v]; B[ws->par[v]] += B[v]; }
  double s = 0;
  for (int v = 1; v < m; v++)
    s += ws->len[v] * (A[v] * (WB - B[v]) + B[v] * (WA - A[v]));
  return s;
}


// Sample l's terms of all its pairs, into buf (2 slots per pair).
static void sample_terms (int thread, int l, double *buf) {

  const csr_t *x = bp.x;
  int  S_l = x->rpos[l + 1] - x->rpos[l];
  int  weighted = bp.weighted;
  if (bp.apos[l] == bp.apos[l + 1]) return;

  if (bp.stat == 0) {
    // MPD: each pair once, from its larger sample; slot 1 is 0.
    for (int a = bp.apos[l]; a < bp.apos[l + 1]; a++) {
      int k = bp.ak[a], p = bp.ap[a];
      if (bp.as[a] != 0) continue;
      double v = (S_l == 0 || x->rpos[k + 1] == x->rpos[k]) ? NA_REAL : bmpd_pair(thread, k, l);
      buf[2 * (size_t) p]     = v;
      buf[2 * (size_t) p + 1] = 0;
    }
    return;
  }

  // MNTD: for each partner k, sum over k's taxa of the distance to the
  // nearest taxon of l.
  const int *tipof = bp.tipof[thread];

  if (S_l == 0) {
    for (int a = bp.apos[l]; a < bp.apos[l + 1]; a++)
      buf[2 * (size_t) bp.ap[a] + bp.as[a]] = NA_REAL;
    return;
  }

  if (bp.pt) {
    double *nn = bp.up[thread] + bp.pt->N;   // second half of `up`
    nearest_tips(thread, l, nn);
    const int *fq = bp.fq[thread];
    for (int a = bp.apos[l]; a < bp.apos[l + 1]; a++) {
      int k = bp.ak[a];
      double s = 0;
      for (int e = x->rpos[k]; e < x->rpos[k + 1]; e++)
        s += (weighted ? x->rval[e] : 1) * nn[fq[x->ridx[e]]];
      if (x->rpos[k + 1] == x->rpos[k]) s = NA_REAL;
      else if (weighted) s /= bp.W[k];
      buf[2 * (size_t) bp.ap[a] + bp.as[a]] = s;
    }
    return;
  }

  const double *dm = bp.dm;
  size_t T = (size_t) bp.T;
  for (int a = bp.apos[l]; a < bp.apos[l + 1]; a++) {
    int k = bp.ak[a];
    double s = 0;
    for (int e = x->rpos[k]; e < x->rpos[k + 1]; e++) {
      int    ta = tipof[x->ridx[e]];
      double mn = R_PosInf;
      for (int g = x->rpos[l]; g < x->rpos[l + 1]; g++) {
        int tb = tipof[x->ridx[g]];
        double d = (ta == tb) ? 0 : DMV(ta, tb);
        if (d < mn) mn = d;
      }
      s += (weighted ? x->rval[e] : 1) * mn;
    }
    if (x->rpos[k + 1] == x->rpos[k]) s = NA_REAL;
    else if (weighted) s /= bp.W[k];
    buf[2 * (size_t) bp.ap[a] + bp.as[a]] = s;
  }
}


// The value of pair p from its two slots.
static inline double pair_value (const double *buf, int p) {
  double s = buf[2 * (size_t) p] + buf[2 * (size_t) p + 1];
  if (ISNAN(s)) return NA_REAL;
  int i = bp.pr->pi[p], j = bp.pr->pj[p];
  if (bp.stat == 0) return s / (bp.W[i] * bp.W[j]);
  return bp.weighted ? 0.5 * s : s / (bp.W[i] + bp.W[j]);
}


// Sets thread's tipof (and fq) for draw r (r < 0: identity).
static void set_draw (int thread, int r, int *rec) {
  int D = bp.x->D, T = bp.T;
  int *tipof = bp.tipof[thread];
  if (r < 0) {
    for (int f = 0; f < D; f++) tipof[f] = f;
  }
  else if (bp.perms) {
    const int *pm = bp.perms + (size_t) r * D;
    for (int f = 0; f < D; f++) tipof[f] = pm[f];
  }
  else {
    // A uniform shuffle of the T tips (Fisher-Yates); taxon f gets the
    // tip in position f.
    pcg32_random_t rng;
    pcg32_srandom_r(&rng, bp.seed, (uint64_t) r);
    for (int t = 0; t < T; t++) rec[t] = t;
    for (int t = T - 1; t > 0; t--) {
      int j = (int) pcg32_bounded(&rng, (uint32_t) (t + 1));
      int v = rec[t]; rec[t] = rec[j]; rec[j] = v;
    }
    for (int f = 0; f < D; f++) tipof[f] = rec[f];
  }
  if (bp.pt) {
    int *fq = bp.fq[thread];
    for (int f = 0; f < D; f++) fq[f] = bp.tq[tipof[f]];
  }
}


static void *obs_worker (void *arg) {
  int thread_i  = ((worker_t *) arg)->i;
  int n_threads = ((worker_t *) arg)->n;
  set_draw(thread_i, -1, NULL);
  for (int l = thread_i; l < bp.x->n; l += n_threads)
    sample_terms(thread_i, l, bp.buf);
  return NULL;
}


static void *null_worker (void *arg) {
  int thread_i  = ((worker_t *) arg)->i;
  int n_threads = ((worker_t *) arg)->n;
  size_t P2 = 2 * (size_t) bp.pr->P;
  for (int b = thread_i; b < bp.nb; b += n_threads) {
    set_draw(thread_i, bp.r0 + b, bp.rec[thread_i]);
    double *buf = bp.buf + (size_t) b * P2;
    for (int l = 0; l < bp.x->n; l++) sample_terms(thread_i, l, buf);
  }
  return NULL;
}


// Folds a round of draws into the running sums, pairs statically shared.
static double *f_mean, *f_m2;
static int    *f_used;
static void *fold_worker (void *arg) {
  int thread_i  = ((worker_t *) arg)->i;
  int n_threads = ((worker_t *) arg)->n;
  size_t P2 = 2 * (size_t) bp.pr->P;
  for (int p = thread_i; p < bp.pr->P; p += n_threads) {
    for (int b = 0; b < bp.nb; b++) {
      double v = pair_value(bp.buf + (size_t) b * P2, p);
      if (ISNAN(v)) continue;
      int    k = ++f_used[p];
      double d = v - f_mean[p];
      f_mean[p] += d / k;
      f_m2[p]   += d * (v - f_mean[p]);
    }
  }
  return NULL;
}


//======================================================
// R interface.
//
// counts     samples x D taxa; taxa are tips 0 .. D - 1.
// epar, echd, elen: a binary tree over T = D tips, or
//            NULL with dm (packed, T = D).
// stat       0 MPD, 1 MNTD.
// pairs      NULL, or sorted 1-based positions (double).
// n_draws    shuffles (0: observed only); seed.
// perms      NULL, or an integer n_draws x D matrix of
//            0-based tips (row r: draw r), used instead.
//
// Returns list(obs, mean, sd, n_used), each over the
// whole triangle (NA where not computed).
//======================================================
SEXP C_beta_phylo (
    SEXP sexp_counts, SEXP sexp_margin,
    SEXP sexp_epar, SEXP sexp_echd, SEXP sexp_elen, SEXP sexp_dm,
    SEXP sexp_stat, SEXP sexp_weighted, SEXP sexp_pairs,
    SEXP sexp_n_draws, SEXP sexp_seed, SEXP sexp_cpus, SEXP sexp_perms ) {

  int stat      = asInteger(sexp_stat);
  int weighted  = asLogical(sexp_weighted);
  int n_draws   = asInteger(sexp_n_draws);
  int n_threads = asInteger(sexp_cpus);
  double seed_d = asReal(sexp_seed);
  int tree      = !isNull(sexp_epar);

  if (stat < 0 || stat > 1 || weighted == NA_LOGICAL || n_draws < 0 ||
      n_threads < 1 || !R_FINITE(seed_d))
    error("Invalid arguments to C_beta_phylo()."); // # nocov

  csr_t x;
  read_csr(sexp_counts, sexp_margin, &x);
  int n = x.n, D = x.D, T = D;

  if (D < 1) error("Invalid arguments to C_beta_phylo()."); // # nocov
  if (tree && (XLENGTH(sexp_epar) != 2 * (R_xlen_t) T - 2 ||
               XLENGTH(sexp_echd) != XLENGTH(sexp_epar) ||
               XLENGTH(sexp_elen) != XLENGTH(sexp_epar)))
    error("Invalid arguments to C_beta_phylo()."); // # nocov
  if (!tree && XLENGTH(sexp_dm) != (R_xlen_t) T * (T - 1) / 2)
    error("Invalid arguments to C_beta_phylo()."); // # nocov
  if (!isNull(sexp_perms) && (TYPEOF(sexp_perms) != INTSXP ||
      XLENGTH(sexp_perms) != (R_xlen_t) n_draws * D))
    error("Invalid arguments to C_beta_phylo()."); // # nocov

  pairs_t pr;
  make_pairs(sexp_pairs, n, &pr);
  int P = pr.P;

  memset(&bp, 0, sizeof(bp));
  bp.x = &x; bp.pr = &pr; bp.T = T; bp.stat = stat; bp.weighted = weighted;
  bp.seed  = (uint64_t) (int64_t) seed_d;
  bp.perms = isNull(sexp_perms) ? NULL : INTEGER(sexp_perms);
  bp.dm    = tree ? NULL : REAL(sexp_dm);

  ptree_t pt;
  if (tree) {
    if (T < 2 || ptree_init(&pt, T, INTEGER(sexp_epar), INTEGER(sexp_echd), REAL(sexp_elen)))
      error("Invalid arguments to C_beta_phylo()."); // # nocov
    bp.pt = &pt;
    bp.tq = (int *) R_alloc(T, sizeof(int));
    for (int t = 0; t < T; t++) bp.tq[t] = pt.tpre[pt.tpos[t]];
    bp.c2 = (int *) R_alloc(pt.N, sizeof(int));
    for (int q = 0; q < pt.N; q++)
      bp.c2[q] = (pt.tip[q] >= 0) ? -1 : q + 1 + pt.size[q + 1];
  }

  // Per sample: total weight (weighted) or richness, and richness.
  bp.W = (double *) R_alloc(n > 0 ? n : 1, sizeof(double));
  int smax = 1;
  for (int i = 0; i < n; i++) {
    double w = 0;
    for (int e = x.rpos[i]; e < x.rpos[i + 1]; e++) w += weighted ? x.rval[e] : 1;
    bp.W[i] = w;
    if (x.rpos[i + 1] - x.rpos[i] > smax) smax = x.rpos[i + 1] - x.rpos[i];
  }

  // Partners of each sample: (k, p, slot); slot 0 from the larger sample.
  bp.apos = (int *) R_alloc((size_t) n + 1, sizeof(int));
  memset(bp.apos, 0, ((size_t) n + 1) * sizeof(int));
  for (int p = 0; p < P; p++) { bp.apos[pr.pi[p] + 1]++; bp.apos[pr.pj[p] + 1]++; }
  for (int i = 0; i < n; i++) bp.apos[i + 1] += bp.apos[i];
  size_t na = 2 * (size_t) P + 1;
  bp.ak = (int *) R_alloc(na, sizeof(int));
  bp.ap = (int *) R_alloc(na, sizeof(int));
  bp.as = (int *) R_alloc(na, sizeof(int));
  {
    int *fill = (int *) R_alloc((size_t) n + 1, sizeof(int));
    memcpy(fill, bp.apos, (size_t) n * sizeof(int));
    for (int p = 0; p < P; p++) {
      int i = pr.pi[p], j = pr.pj[p], a;
      a = fill[j]++; bp.ak[a] = i; bp.ap[a] = p; bp.as[a] = 0;
      a = fill[i]++; bp.ak[a] = j; bp.ap[a] = p; bp.as[a] = 1;
    }
  }

  // Threads and their scratch.
  double work1 = (double) n * (tree && stat == 1 ? 4.0 * T : 0) + 20.0 * x.nnz * (n > 1 ? n - 1 : 1);
  if (P < (double) n * (n - 1) / 2 && n > 1) work1 = work1 * P / ((double) n * (n - 1) / 2) + (double) n * T;
  int nt = threads_for(n_threads, work1 * (n_draws > 0 ? n_draws : 1), 2e5);
  if (nt < 1) nt = 1;

  bp.ws    = (ptree_ws_t *) R_alloc(nt, sizeof(ptree_ws_t));
  bp.b1    = (double **) R_alloc(nt, sizeof(double *));
  bp.up    = (double **) R_alloc(nt, sizeof(double *));
  bp.tipof = (int **)    R_alloc(nt, sizeof(int *));
  bp.fq    = (int **)    R_alloc(nt, sizeof(int *));
  bp.mk    = (int **)    R_alloc(nt, sizeof(int *));
  bp.rec   = (int **)    R_alloc(nt, sizeof(int *));
  bp.utip  = (int **)    R_alloc(nt, sizeof(int *));
  bp.uw    = (double **) R_alloc(nt, sizeof(double *));
  bp.wa    = (double **) R_alloc(nt, sizeof(double *));
  bp.wb    = (double **) R_alloc(nt, sizeof(double *));
  for (int t = 0; t < nt; t++) {
    bp.tipof[t] = (int *) R_alloc(D, sizeof(int));
    bp.mk[t]    = (int *) R_alloc(T, sizeof(int));
    memset(bp.mk[t], 0, (size_t) T * sizeof(int));
    bp.rec[t]   = (int *) R_alloc(T, sizeof(int));
    bp.fq[t] = NULL; bp.b1[t] = bp.up[t] = NULL;
    bp.utip[t] = NULL; bp.uw[t] = bp.wa[t] = bp.wb[t] = NULL;
    if (tree) {
      bp.fq[t] = (int *) R_alloc(D, sizeof(int));
      if (stat == 1) {
        bp.b1[t] = (double *) R_alloc(pt.N, sizeof(double));
        bp.up[t] = (double *) R_alloc(2 * (size_t) pt.N, sizeof(double));
      }
      else {
        int cap = 2 * smax;
        ptree_ws_init(bp.ws + t, cap);
        bp.utip[t] = (int *)    R_alloc(cap, sizeof(int));
        bp.uw[t]   = (double *) R_alloc(cap, sizeof(double));
        bp.wa[t]   = (double *) R_alloc(cap, sizeof(double));
        bp.wb[t]   = (double *) R_alloc(cap, sizeof(double));
      }
    }
  }

  // Results over the whole triangle.
  double  n_dist = (double) n * (n - 1) / 2;
  R_xlen_t ND    = (R_xlen_t) n_dist;
  const char *names[] = { "obs", "mean", "sd", "n_used", "" };
  SEXP result = PROTECT(mkNamed(VECSXP, names));
  SEXP s_obs  = PROTECT(allocVector(REALSXP, ND));
  SEXP s_mean = PROTECT(allocVector(REALSXP, ND));
  SEXP s_sd   = PROTECT(allocVector(REALSXP, ND));
  SEXP s_used = PROTECT(allocVector(INTSXP, ND));
  double *obs = REAL(s_obs), *mean = REAL(s_mean), *sd = REAL(s_sd);
  int    *used = INTEGER(s_used);
  for (R_xlen_t d = 0; d < ND; d++) { obs[d] = mean[d] = sd[d] = NA_REAL; used[d] = 0; }

  // Observed.
  bp.buf = (double *) R_alloc(2 * (size_t) P + 1, sizeof(double));
  run_parallel(obs_worker, threads_for(nt, work1, 2e5), n > 0 ? n : 1);
  for (int p = 0; p < P; p++) obs[(R_xlen_t) pr.pd[p]] = pair_value(bp.buf, p);

  // Draws, in rounds.
  if (n_draws > 0 && P > 0) {
    f_mean = (double *) R_alloc(P, sizeof(double));
    f_m2   = (double *) R_alloc(P, sizeof(double));
    f_used = (int *)    R_alloc(P, sizeof(int));
    for (int p = 0; p < P; p++) { f_mean[p] = f_m2[p] = 0; f_used[p] = 0; }

    size_t per = 2 * (size_t) P;
    int    B   = (int) ((size_t) 8388608 / per);
    if (B < nt) B = nt;
    if (B < 1)      B = 1;
    if (B > n_draws) B = n_draws;
    bp.buf = (double *) R_alloc((size_t) B * per, sizeof(double));
    int fold_nt = threads_for(nt, (double) B * P * 4, 2e5);

    for (int r0 = 0; r0 < n_draws; r0 += B) {
      bp.r0 = r0;
      bp.nb = (r0 + B <= n_draws) ? B : n_draws - r0;
      run_parallel(null_worker, nt, nt > 1 ? 1000 : 1);
      run_parallel(fold_worker, fold_nt, fold_nt > 1 ? 1000 : 1);
      if (user_interrupted()) {       // # nocov start: needs a user interrupt
        memset(&bp, 0, sizeof(bp));
        UNPROTECT(5);
        error("Interrupted.");
      }                               // # nocov end
    }

    for (int p = 0; p < P; p++) {
      R_xlen_t d = (R_xlen_t) pr.pd[p];
      used[d] = f_used[p];
      mean[d] = f_used[p] > 0 ? f_mean[p] : NA_REAL;
      sd[d]   = f_used[p] > 1 ? sqrt(f_m2[p] / (f_used[p] - 1)) : NA_REAL;
    }
  }

  SET_VECTOR_ELT(result, 0, s_obs);
  SET_VECTOR_ELT(result, 1, s_mean);
  SET_VECTOR_ELT(result, 2, s_sd);
  SET_VECTOR_ELT(result, 3, s_used);
  memset(&bp, 0, sizeof(bp));
  UNPROTECT(5);
  return result;
}



//======================================================
// Raup-Crick: shared state.
//======================================================
typedef struct {
  const csr_t   *x;
  const pairs_t *pr;
  int      mode, n_draws;
  double   n_dist;
  uint64_t seed;
  int64_t *Ni;            // per sample: total individuals (mode 0)
  int     *Si;            // per sample: richness
  int64_t  urn;           // non-zero entries (sum of occupancies)
  int     *occ;           // D: occupancy
  double  *ma;            // D: mean relative abundance
  double  *obs;           // P: observed statistic
  int      r0, nb;
  // Supplied nulls (mode 0: rows (r, p, side); mode 1: rows (r, k)), CSR.
  const int *spos, *sidx; const double *sval;
  // Results per pair: counts below / equal / above.
  int     *lt, *eq, *gt;
  // Per-thread scratch.
  int    **drawn;  int64_t **cnt;   // drawn flags (2D); counts (D)
  int64_t **fen;                   // D + 1: Fenwick tree of occupancies
  double **tp;                     // D: multinomial probabilities
  int    **al;                     // 3 x D: alias table and its lists
  uint64_t **thr;                  // D: alias thresholds
  // One null table per draw, per thread.
  int    **npos, **nidx;
  int64_t **ncnt, **ntot;
} rc_ctx_t;

static rc_ctx_t rc;


// A uniform integer in 0 .. bound - 1, exactly: Lemire's (2019) nearly
// divisionless method (a division only when a rejection is possible).
static inline uint32_t bounded32 (pcg32_random_t *rng, uint32_t bound) {
  uint64_t m = (uint64_t) pcg32_random_r(rng) * bound;
  uint32_t l = (uint32_t) m;
  if (l < bound) {
    uint32_t t = (uint32_t) (-bound) % bound;
    while (l < t) {  // # nocov start: a rejection, with probability below bound / 2^32
      m = (uint64_t) pcg32_random_r(rng) * bound;
      l = (uint32_t) m;
    }                // # nocov end
  }
  return (uint32_t) (m >> 32);
}

static inline int64_t rng_bounded64 (pcg32_random_t *rng, int64_t bound) {
  if (bound <= (int64_t) UINT32_MAX) return (int64_t) bounded32(rng, (uint32_t) bound);
  // Two 32-bit halves, rejection on the 64-bit range.  # nocov start
  uint64_t b = (uint64_t) bound, lim = UINT64_MAX - UINT64_MAX % b;
  for (;;) {
    uint64_t r = ((uint64_t) pcg32_random_r(rng) << 32) | pcg32_random_r(rng);
    if (r < lim) return (int64_t) (r % b);
  }  // # nocov end
}


// Fenwick tree over D integer weights (1-based internally).
static void fen_add (int64_t *f, int D, int i, int64_t v) {
  for (i++; i <= D; i += i & -i) f[i] += v;
}
// The taxon i with prefix(i) <= u < prefix(i + 1), for 0 <= u < total.
static int fen_find (const int64_t *f, int D, int64_t u) {
  int pos = 0, step = 1;
  while (step * 2 <= D) step *= 2;
  for (; step > 0; step /= 2) {
    if (pos + step <= D && f[pos + step] <= u) { pos += step; u -= f[pos]; }
  }
  return pos;
}


// Null community of sample k from rng: its S taxa into tx (in the order
// drawn), and with `abund`, their counts into tc. Returns S.
static int null_community (int thread, int k, pcg32_random_t *rng, rng_t *rr,
                           int abund, int *tx, int64_t *tc) {

  int     D = rc.x->D, S = rc.Si[k];
  int    *drawn = rc.drawn[thread];
  int64_t mass = 0, total = rc.urn;
  int     fen_on = 0;
  int64_t *fen = rc.fen[thread];

  for (int s = 0; s < S; s++) {
    int f;
    if (!fen_on && 2 * mass < total) {
      do {
        int64_t e = rng_bounded64(rng, total);
        f = rc.x->ridx[e];
      } while (drawn[f]);
    }
    else {
      if (!fen_on) {
        for (int t = 0; t < s; t++) fen_add(fen, D, tx[t], -(int64_t) rc.occ[tx[t]]);
        fen_on = 1;
      }
      int64_t u = rng_bounded64(rng, total - mass);
      f = fen_find(fen, D, u);
      fen_add(fen, D, f, -(int64_t) rc.occ[f]);
    }
    drawn[f] = 1;
    mass    += rc.occ[f];
    tx[s]    = f;
  }
  for (int s = 0; s < S; s++) {
    drawn[tx[s]] = 0;
    if (fen_on) fen_add(fen, D, tx[s], (int64_t) rc.occ[tx[s]]);
  }

  if (abund) {
    int64_t rest = rc.Ni[k] - S;
    double *p = rc.tp[thread], sp = 0;
    for (int s = 0; s < S; s++) { tc[s] = 1; sp += rc.ma[tx[s]]; }
    if (rest > 0 && rest <= ALIAS_RATIO * (int64_t) S) {
      // Few individuals per taxon: one at a time, from an alias table
      // (Vose 1991): O(S + N).
      // Each draw takes one 32-bit number u: the slot is the high half of
      // u S, and the low half decides between the slot and its alias, so
      // probabilities are kept to within about S / 2^32.
      int *al = rc.al[thread], *sm = al + S, *lg = al + 2 * (size_t) S;
      uint64_t *thr = rc.thr[thread];
      int  ns = 0, nl = 0;
      for (int s = 0; s < S; s++) {
        p[s]  = rc.ma[tx[s]] * S / sp;
        al[s] = s;
        if (p[s] < 1) sm[ns++] = s; else lg[nl++] = s;
      }
      while (ns > 0 && nl > 0) {
        int a = sm[--ns], g = lg[--nl];
        al[a] = g;
        p[g]  = (p[g] + p[a]) - 1;
        if (p[g] < 1) sm[ns++] = g; else lg[nl++] = g;
      }
      while (nl > 0) p[lg[--nl]] = 1;
      while (ns > 0) p[sm[--ns]] = 1;  // rounding
      for (int s = 0; s < S; s++)
        thr[s] = p[s] >= 1 ? ((uint64_t) 1 << 32) : (uint64_t) (p[s] * 4294967296.0);
      for (int64_t t = 0; t < rest; t++) {
        uint64_t m = (uint64_t) pcg32_random_r(&rr->pcg) * (uint64_t) S;
        int      i = (int) (m >> 32);
        if ((m & 0xFFFFFFFFu) >= thr[i]) i = al[i];
        tc[i]++;
      }
    }
    else if (rest > 0) {
      // Many: conditional binomials, O(S).
      for (int s = 0; s < S; s++) p[s] = rc.ma[tx[s]] / sp;
      int64_t *out = tc + S;   // scratch after the S counts (2S long)
      rng_multinom(rr, rest, p, S, out);
      for (int s = 0; s < S; s++) tc[s] += out[s];
    }
  }
  return S;
}


static inline void tally (int p, double v) {
  double o = rc.obs[p];
  if      (v < o) rc.lt[p]++;
  else if (v > o) rc.gt[p]++;
  else            rc.eq[p]++;
}


// Each draw's null table (tasks: draws): one null community per sample,
// sample k from stream r * n + k (or the supplied rows), then each pair's
// statistic: mode 0 Bray-Curtis, mode 1 shared taxa. Values go to rc_vals
// (nb x P).
static double *rc_vals;
static void *rc_draw_worker (void *arg) {
  int thread_i  = ((worker_t *) arg)->i;
  int n_threads = ((worker_t *) arg)->n;
  int  n = rc.x->n, abund = rc.mode == 0;
  int *npos = rc.npos[thread_i], *nidx = rc.nidx[thread_i];
  int64_t *ncnt = rc.ncnt[thread_i], *ntot = rc.ntot[thread_i];
  int64_t *cnt  = rc.cnt[thread_i];   // D: the first sample's counts
  for (int b = thread_i; b < rc.nb; b += n_threads) {
    int r = rc.r0 + b;
    const int *pos, *idx;
    if (rc.spos) {
      pos = rc.spos + (size_t) r * n;  // rows (r, k): positions are global
      idx = rc.sidx;
      for (int k = 0; k < n; k++) {
        int64_t t = 0;
        for (int e = pos[k]; e < pos[k + 1]; e++) {
          ncnt[e - pos[0]] = abund ? (int64_t) rc.sval[e] : 1;
          t += ncnt[e - pos[0]];
        }
        ntot[k] = t;
      }
    }
    else {
      npos[0] = 0;
      for (int k = 0; k < n; k++) {
        rng_t rr;
        rng_seed(&rr, rc.seed, (uint64_t) r * n + k);
        int S = null_community(thread_i, k, &rr.pcg, &rr, abund, nidx + npos[k], ncnt + npos[k]);
        if (!abund) for (int s = 0; s < S; s++) ncnt[npos[k] + s] = 1;
        npos[k + 1] = npos[k] + S;
        ntot[k] = abund ? rc.Ni[k] : S;
      }
      pos = npos; idx = nidx;
    }
    const int64_t *cv = ncnt - pos[0];  // counts, indexed as idx
    double *out = rc_vals + (size_t) b * rc.pr->P;
    // Pairs are sorted by their first sample.
    int cur = -1;
    for (int p = 0; p < rc.pr->P; p++) {
      int i = rc.pr->pi[p], j = rc.pr->pj[p];
      if (i != cur) {
        if (cur >= 0) for (int e = pos[cur]; e < pos[cur + 1]; e++) cnt[idx[e]] = 0;
        cur = i;
        for (int e = pos[i]; e < pos[i + 1]; e++) cnt[idx[e]] = cv[e];
      }
      int64_t sh = 0;
      for (int e = pos[j]; e < pos[j + 1]; e++) {
        int64_t c = cnt[idx[e]], v = cv[e];
        sh += c < v ? c : v;
      }
      if (abund) {
        int64_t tot = ntot[i] + ntot[j];
        out[p] = tot > 0 ? (double) (tot - 2 * sh) / (double) tot : NA_REAL;
      }
      else out[p] = (double) sh;
    }
    if (cur >= 0) for (int e = pos[cur]; e < pos[cur + 1]; e++) cnt[idx[e]] = 0;
  }
  return NULL;
}


//======================================================
// R interface.
//
// counts    samples x D taxa (mode 0: whole numbers).
// mode      0 raup_crick_bray(), 1 raup_crick_null().
// pairs     NULL, or sorted 1-based positions (double).
// supplied  NULL, or a table of null communities,
//           n_draws x n rows (draw, sample).
//
// Returns list(obs, lt, eq, gt) over the whole triangle.
//======================================================
SEXP C_raup_crick (
    SEXP sexp_counts, SEXP sexp_margin, SEXP sexp_mode, SEXP sexp_pairs,
    SEXP sexp_n_draws, SEXP sexp_seed, SEXP sexp_cpus, SEXP sexp_supplied ) {

  int mode      = asInteger(sexp_mode);
  int n_draws   = asInteger(sexp_n_draws);
  int n_threads = asInteger(sexp_cpus);
  double seed_d = asReal(sexp_seed);
  if (mode < 0 || mode > 1 || n_draws < 0 || n_threads < 1 || !R_FINITE(seed_d))
    error("Invalid arguments to C_raup_crick()."); // # nocov

  csr_t x;
  read_csr(sexp_counts, sexp_margin, &x);
  int n = x.n, D = x.D;
  if (mode == 0)
    for (int e = 0; e < x.nnz; e++)
      if (x.rval[e] != floor(x.rval[e]) || x.rval[e] > 4.5e15)
        error("`counts` must be whole numbers (counts of individuals)."); // # nocov

  pairs_t pr;
  make_pairs(sexp_pairs, n, &pr);
  int P = pr.P;

  memset(&rc, 0, sizeof(rc));
  rc.x = &x; rc.pr = &pr; rc.mode = mode; rc.n_draws = n_draws;
  rc.n_dist = (double) n * (n - 1) / 2;
  rc.seed = (uint64_t) (int64_t) seed_d;
  rc.urn  = x.nnz;

  rc.Si  = (int *)     R_alloc(n > 0 ? n : 1, sizeof(int));
  rc.Ni  = (int64_t *) R_alloc(n > 0 ? n : 1, sizeof(int64_t));
  rc.occ = (int *)     R_alloc(D > 0 ? D : 1, sizeof(int));
  rc.ma  = (double *)  R_alloc(D > 0 ? D : 1, sizeof(double));
  for (int f = 0; f < D; f++) { rc.occ[f] = 0; rc.ma[f] = 0; }
  int smax = 1;
  for (int i = 0; i < n; i++) {
    int64_t N = 0;
    for (int e = x.rpos[i]; e < x.rpos[i + 1]; e++) { N += (int64_t) x.rval[e]; rc.occ[x.ridx[e]]++; }
    rc.Ni[i] = N;
    rc.Si[i] = x.rpos[i + 1] - x.rpos[i];
    if (rc.Si[i] > smax) smax = rc.Si[i];
    double tot = 0;
    for (int e = x.rpos[i]; e < x.rpos[i + 1]; e++) tot += x.rval[e];
    for (int e = x.rpos[i]; e < x.rpos[i + 1]; e++) rc.ma[x.ridx[e]] += x.rval[e] / tot;
  }

  // Supplied null communities, CSR.
  if (!isNull(sexp_supplied)) {
    SEXP sexp_one = PROTECT(ScalarInteger(1));
    csr_t s;
    read_csr(sexp_supplied, sexp_one, &s);
    UNPROTECT(1);
    size_t rows = (size_t) n_draws * n;
    if (s.D != D || (size_t) s.n != rows) error("Invalid arguments to C_raup_crick()."); // # nocov
    rc.spos = s.rpos; rc.sidx = s.ridx; rc.sval = s.rval;
  }

  // Observed statistics.
  rc.obs = (double *) R_alloc(P > 0 ? P : 1, sizeof(double));
  {
    int *mark = (int *) R_alloc(D > 0 ? D : 1, sizeof(int));
    int64_t *cv = (int64_t *) R_alloc(D > 0 ? D : 1, sizeof(int64_t));
    for (int f = 0; f < D; f++) { mark[f] = 0; cv[f] = 0; }
    int cur = -1;
    for (int p = 0; p < P; p++) {
      int i = pr.pi[p], j = pr.pj[p];
      if (i != cur) {
        if (cur >= 0) for (int e = x.rpos[cur]; e < x.rpos[cur + 1]; e++) { mark[x.ridx[e]] = 0; cv[x.ridx[e]] = 0; }
        cur = i;
        for (int e = x.rpos[i]; e < x.rpos[i + 1]; e++) { mark[x.ridx[e]] = 1; cv[x.ridx[e]] = (int64_t) x.rval[e]; }
      }
      if (mode == 0) {
        if (rc.Si[i] == 0 || rc.Si[j] == 0) { rc.obs[p] = NA_REAL; continue; }
        int64_t sh = 0;
        for (int e = x.rpos[j]; e < x.rpos[j + 1]; e++) {
          int64_t c = cv[x.ridx[e]], v = (int64_t) x.rval[e];
          sh += c < v ? c : v;
        }
        int64_t tot = rc.Ni[i] + rc.Ni[j];
        rc.obs[p] = (double) (tot - 2 * sh) / (double) tot;
      }
      else {
        int sh = 0;
        for (int e = x.rpos[j]; e < x.rpos[j + 1]; e++) sh += mark[x.ridx[e]];
        rc.obs[p] = sh;
      }
    }
  }

  // Threads and scratch.
  double work = (double) n_draws * ((double) n * smax * (mode == 0 ? 30.0 : 8.0) + (double) P * smax * 2);
  int nt = threads_for(n_threads, work, 2e5);
  if (nt < 1) nt = 1;
  rc.drawn = (int **)     R_alloc(nt, sizeof(int *));
  rc.cnt   = (int64_t **) R_alloc(nt, sizeof(int64_t *));
  rc.fen   = (int64_t **) R_alloc(nt, sizeof(int64_t *));
  rc.tp    = (double **)  R_alloc(nt, sizeof(double *));
  rc.al    = (int **)     R_alloc(nt, sizeof(int *));
  rc.thr   = (uint64_t **) R_alloc(nt, sizeof(uint64_t *));
  rc.npos  = (int **)     R_alloc(nt, sizeof(int *));
  rc.nidx  = (int **)     R_alloc(nt, sizeof(int *));
  rc.ncnt  = (int64_t **) R_alloc(nt, sizeof(int64_t *));
  rc.ntot  = (int64_t **) R_alloc(nt, sizeof(int64_t *));
  for (int t = 0; t < nt; t++) {
    rc.drawn[t] = (int *)     R_alloc(2 * (size_t) D, sizeof(int));
    memset(rc.drawn[t], 0, 2 * (size_t) D * sizeof(int));
    rc.cnt[t]   = (int64_t *) R_alloc(D, sizeof(int64_t));
    memset(rc.cnt[t], 0, (size_t) D * sizeof(int64_t));
    rc.fen[t]   = (int64_t *) R_alloc((size_t) D + 1, sizeof(int64_t));
    memset(rc.fen[t], 0, ((size_t) D + 1) * sizeof(int64_t));
    for (int f = 0; f < D; f++) fen_add(rc.fen[t], D, f, rc.occ[f]);
    rc.tp[t] = (double *)  R_alloc(D, sizeof(double));
    rc.al[t] = (int *)     R_alloc(3 * (size_t) D, sizeof(int));
    rc.thr[t] = (uint64_t *) R_alloc(D, sizeof(uint64_t));
    rc.npos[t] = (int *)     R_alloc((size_t) n + 1, sizeof(int));
    rc.nidx[t] = (int *)     R_alloc((size_t) x.nnz + 1, sizeof(int));
    rc.ncnt[t] = (int64_t *) R_alloc((size_t) (rc.spos ? rc.spos[(size_t) n_draws * n] : x.nnz) + D + 1, sizeof(int64_t));
    rc.ntot[t] = (int64_t *) R_alloc((size_t) n + 1, sizeof(int64_t));
  }

  rc.lt = (int *) R_alloc(P > 0 ? P : 1, sizeof(int));
  rc.eq = (int *) R_alloc(P > 0 ? P : 1, sizeof(int));
  rc.gt = (int *) R_alloc(P > 0 ? P : 1, sizeof(int));
  for (int p = 0; p < P; p++) rc.lt[p] = rc.eq[p] = rc.gt[p] = 0;

  if (n_draws > 0 && P > 0) {
    int B = (int) ((size_t) 4194304 / (size_t) P);
    if (B < nt) B = nt;
    if (B < 1) B = 1;
    if (B > n_draws) B = n_draws;
    rc_vals = (double *) R_alloc((size_t) B * P, sizeof(double));
    for (int r0 = 0; r0 < n_draws; r0 += B) {
      rc.r0 = r0;
      rc.nb = (r0 + B <= n_draws) ? B : n_draws - r0;
      run_parallel(rc_draw_worker, nt, nt > 1 ? 1000 : 1);
      for (int b = 0; b < rc.nb; b++)
        for (int p = 0; p < P; p++)
          if (!ISNAN(rc.obs[p])) tally(p, rc_vals[(size_t) b * P + p]);
      if (user_interrupted()) { memset(&rc, 0, sizeof(rc)); error("Interrupted."); }
    }
  }

  R_xlen_t ND = (R_xlen_t) rc.n_dist;
  const char *names[] = { "obs", "lt", "eq", "gt", "" };
  SEXP result = PROTECT(mkNamed(VECSXP, names));
  SEXP s_obs  = PROTECT(allocVector(REALSXP, ND));
  SEXP s_lt   = PROTECT(allocVector(INTSXP, ND));
  SEXP s_eq   = PROTECT(allocVector(INTSXP, ND));
  SEXP s_gt   = PROTECT(allocVector(INTSXP, ND));
  for (R_xlen_t d = 0; d < ND; d++) {
    REAL(s_obs)[d] = NA_REAL;
    INTEGER(s_lt)[d] = INTEGER(s_eq)[d] = INTEGER(s_gt)[d] = NA_INTEGER;
  }
  for (int p = 0; p < P; p++) {
    R_xlen_t d = (R_xlen_t) pr.pd[p];
    REAL(s_obs)[d] = rc.obs[p];
    if (!ISNAN(rc.obs[p])) {
      INTEGER(s_lt)[d] = rc.lt[p]; INTEGER(s_eq)[d] = rc.eq[p]; INTEGER(s_gt)[d] = rc.gt[p];
    }
  }
  SET_VECTOR_ELT(result, 0, s_obs);
  SET_VECTOR_ELT(result, 1, s_lt);
  SET_VECTOR_ELT(result, 2, s_eq);
  SET_VECTOR_ELT(result, 3, s_gt);
  memset(&rc, 0, sizeof(rc));
  UNPROTECT(5);
  return result;
}
