// Copyright (c) 2026 ecodive authors
// Licensed under the MIT License: https://opensource.org/license/mit

#ifndef ECODIVE_H
#define ECODIVE_H

// No contraction of a * b + c into one fused multiply-add (FMA), which
// rounds once instead of twice. Clang contracts by default (Apple silicon
// and other targets with FMA), and so does GCC wherever the target has
// FMA (aarch64, or x86-64-v3 such as Ubuntu's amd64v3 packages). The last
// bits then differ from x86-64's, which moves tie-breaks: other splits in
// random_forest(), other ranks of tied values, other p-values. Without
// contraction, every platform does the same arithmetic as the reference
// implementations. GCC has no STDC FP_CONTRACT (it warns), hence its own
// pragma, and only where it could contract. Before any #include, so that
// inline functions from headers are compiled the same way.
#if defined(__clang__)
#  pragma STDC FP_CONTRACT OFF
#elif defined(__GNUC__) && defined(__FP_FAST_FMA)
#  pragma GCC optimize ("fp-contract=off")
#endif

#include <R.h>
#include <Rinternals.h>
#include <R_ext/Rdynload.h> // R_registerRoutines, R_useDynamicSymbols

#include <inttypes.h> // uint32_t, uint64_t
#include <math.h>     // exp, fabs, floor, log, lgamma, pow, round, sqrt
#include <string.h>   // memcpy, memset, strlen, strncpy
#include <stdlib.h>   // calloc, free, malloc, NULL, qsort, strtod
#include <stddef.h>   // size_t
#include "pcg_basic.h"

// A uniform integer in 0 .. bound - 1, without modulo bias: pcg-cpp's
// bounded draw, which uwot uses for negative samples.
// n long doubles from R_alloc(), aligned to 16 bytes. R_alloc() aligns only
// to 8, and long double needs 16 on x86_64 and on 64-bit Arm Linux, so
// UBSan reports misaligned loads and stores otherwise.
static inline long double *alloc_ldouble (size_t n) {
  uintptr_t p = (uintptr_t) R_alloc(n * sizeof(long double) + 15, 1);
  return (long double *) ((p + 15) & ~(uintptr_t) 15);
}

static inline uint32_t pcg32_bounded(pcg32_random_t *rng, uint32_t bound) {
  uint32_t threshold = (0u - bound) % bound;
  for (;;) {
    uint32_t r = pcg32_random_r(rng);
    if (r >= threshold) return r % bound;
  }
}


// Detect if pthread is available.
#if defined __has_include
#  if __has_include (<pthread.h>)
#    include <pthread.h>
#    define HAVE_PTHREAD
#  endif
#endif

typedef void *(*pthread_func_t)(void *);


// ecomatrix data structure
typedef struct {
  int     n_samples;
  int     n_otus;
  int     nnz;
  int    *sam_vec;
  int    *pos_vec;
  int    *otu_vec;
  double *val_vec;
  double *clr_vec;
  SEXP    sexp_sample_names;
} ecomatrix_t;

// ecotree data structures
typedef struct {
  int    edge;
  int    parent;
  double length;
} node_t;

typedef struct {
  int     n_edges;
  double *edge_lengths;
  node_t *node_vec;
} ecotree_t;

typedef struct {
  int i;
  int n;
} worker_t;


/* --- ecomatrix.c --- */
ecomatrix_t* new_ecomatrix(SEXP sexp_matrix, SEXP sexp_margin);
double* rw_val_vec(ecomatrix_t *em);
double* rw_clr_vec(ecomatrix_t *em);

/* --- ecotree.c --- */
ecotree_t* new_ecotree(SEXP sexp_phylo_tree);

/* --- get.c --- */
SEXP get(SEXP, const char *);
void set(SEXP, const char *, SEXP);

/* --- lanczos.c --- */
// W = B * V for `m` column-major columns of length n.
typedef void (*lanczos_op_t)(const double *V, double *W, int m, void *ctx);

typedef struct {
  int          n;         // In: vector length (B is n x n).
  int          k;         // In: eigenpairs wanted, 1 <= k <= dims.
  int          dims;      // In: dimension of B's range, at most.
  int          deflate;   // In: keep vectors orthogonal to ones.
  const double *basis;    // In: n x n_basis orthonormal columns to
  int          n_basis;   //     keep vectors orthogonal to, or NULL/0.
  double       scale;     // In: trace(B), for convergence tests.
  lanczos_op_t op;        // In: product function.
  void        *ctx;       // In: passed on to op.
  double      *vecs;      // Out: n x k unit eigenvectors.
  double      *vals;      // Out: k eigenvalues, decreasing.
  double      *resid;     // Out: k relative residual norms.
  int          steps;     // Out: products with blocks.
  int          converged; // Out: 1 if converged.

  // Optional. Left at 0 / NULL, each keeps the default,
  // and lanczos() runs exactly as without these fields.
  int          max_basis; // In: basis size before a thick restart (default LZ_BASIS, 60).
  int          rr_every;  // In: Rayleigh-Ritz every this many steps, and
                          //     whenever a restart or the end is due (default 1).
  double       tol;       // In: residual tolerance, replacing both LZ_TOL and
                          //     LZ_TOL_STALL (default 0: those).
  int          early_stop;// In: if set, also stop (as converged) once the largest
  double       stop_above;//     Ritz value is above stop_above with its residual
  double       stop_tol;  //     at most stop_tol (INFINITY: at once). Ritz values
                          //     never exceed B's largest eigenvalue, so this
                          //     proves that eigenvalue is above stop_above.
  uint64_t     stream;    // In: PCG stream of the starting block (default 54).
  double      *ritz;      // Out: if not NULL, up to n_ritz of the final Ritz
  int          n_ritz;    //      vectors (n x n_ritz, largest first; signs not
  int          n_ritz_out;//      fixed), and how many were written.
  int          max_steps; // In: give up (not converged) after this many
                          //     products with blocks (default LZ_MAX_STEPS).
  int          n_threads; // In: the threads the caller may use (default 0:
                          //     one). Each step on blocks of vectors takes
                          //     as many as its work is worth (threads_for());
                          //     results are the same for any number.
} lanczos_t;

void   lanczos(lanczos_t *lz);
double lz_dot(const double *x, const double *y, int n);
void   lz_center(double *x, int n);
int    lz_sym_eigen(const double *A, int s, double *vals, double *vecs, double *tmp);
int    lz_sym_eigenvalues(const double *A, int s, double *vals, double *work, double *tmp);
int    lz_gen_eigenvalues(double *A, int s, double *wr, double *wi, double *ort);
int    lz_sign_index(const double *x, int n);
void   lz_combine(const double *V, int n, int s, const double *Y, int m, double *X);
void   lz_project_out(const double *F, int f, double *x, int n);
void   lz_fill_random(double *x, size_t n, pcg32_random_t *rng);
int    lz_orthonormalize(const double *V, int s, double *R, int m, int n,
                         int deflate, const double *F, int f, pcg32_random_t *rng);
void   lz_extend_h(const double *V, const double *W, double *H, int M, int s_w, int s_v, int n);
void   lz_restart_h(const double *V, const double *W, double *H, int M, int keep, int n);

/* --- dist objects --- */
// Offset of element (j + 1, j) in a dist object's packed
// lower triangle for n samples. Column j's elements, rows
// j + 1 to n - 1, follow it in order.
static inline size_t dist_col_start(int j, int n) {
  return (size_t) j * (size_t) n - (size_t) j * (size_t) (j + 1) / 2;
}

/* --- permute.c --- */
// Where permutation tests get their permutations: a
// supplied matrix, or random shuffles within strata, one
// PCG stream (seed, k) per permutation k. See permute.c.
typedef struct {
  int           n;      // Samples.
  const int    *perms;  // n x n_perm 0-based permutations, or NULL.
  uint64_t      seed;
  const int    *order;  // Samples, ordered by stratum.
  const int    *sbeg;   // Stratum s is order[sbeg[s]] ..
  int           ns;     // ... order[sbeg[s + 1] - 1].
} perm_source_t;

void perm_source_init(perm_source_t *ps, int n, SEXP sexp_perms, SEXP sexp_strata, int seed);
void perm_source_get(const perm_source_t *ps, int k, int *p);
int  pair_seed(int seed, int pair);

/* --- permanova.c: one block of permutations of a one-factor design --- */
#define PERMANOVA_FW 32  // Permutations per block.
#define PERMANOVA_FW_WORK(n) ((size_t) (n) * PERMANOVA_FW + PERMANOVA_FW + 2 * (size_t) (n))
void permanova_factor_block(const double *d, int n, const int *grp, const double *inv_ng,
                            double sst, const perm_source_t *ps, int k0, int nb,
                            double *work, int *p, double *out);

/* --- gower.c --- */
// Products with Gower's centered matrix G = -1/2 J D^2 J.
typedef struct {
  int           n;          // Samples.
  const double *dist;       // Packed lower triangle of D.
  const double *F;          // n x f orthonormal columns to project
  int           f;          //   out of each product, or NULL/0.
  int           max_m;      // Vectors per pass over `dist`.
  double       *xr, *yr;    // n x max_m scratch.
  int           n_threads;  // Threads for a pass of GOWER_W vectors.
  int           n_req;      // Threads asked for.
  double        shift;      // Distances are read as d + shift (default 0;
                            //   set with gower_set_shift()).
  double        max_d;      // Out: the largest distance as given.
  double       *yr2;        // n x max_m scratch for gower_mult2(), or NULL.
} gower_t;

double gower_init(gower_t *g, const double *dist, int n, int max_m, int n_threads);
void   gower_mult(const double *V, double *W, int m, void *ctx);
double gower_set_shift(gower_t *g, double shift);
void   gower_mult2(const double *V, double *W, double *W2, int m, gower_t *g);

/* --- knn.c --- */
void knn_from_dist(const double *dist, int n, int k, int include_self,
                   int *idx, double *dd, int n_threads);

/* --- mantel.c: Kendall's tau-b pieces, shared with bioenv.c --- */
int64_t kendall_sort_count(int *a, int *buf, size_t len);
double  kendall_tied_sorted(const int *a, size_t len);

/* --- rng_dist.c: continuous distributions on PCG --- */
typedef struct {
  pcg32_random_t pcg;
  int            has_spare;   // rng_norm()'s second value of a pair
  double         spare;
} rng_t;

void   rng_seed(rng_t *r, uint64_t seed, uint64_t stream);
double rng_unif(rng_t *r);
double rng_norm(rng_t *r);
double rng_gamma(rng_t *r, double shape);
double rng_log_gamma(rng_t *r, double shape);

/* --- phylo_structure.c: patristic distances among a sample's tips --- */
// A binary tree over tips 0 .. T - 1, by preorder number q = 0 .. N - 1.
typedef struct {
  int     T, N;     // tips; nodes (2T - 1)
  double *dep;      // q: distance from the root
  int    *size;     // q: nodes in its subtree (preorder span)
  int    *par;      // q: parent's preorder number (-1: root)
  double *len;      // q: length of the edge to its parent
  int    *tip;      // q: tip id, or -1
  int    *tpos;     // tip id: rank among the tips in preorder
  int    *tpre;     // rank: preorder number
  int    *rmq;      // sparse table: LCAs of tips adjacent in preorder
  int     levels;
  int    *lg;       // 0 .. T: floor(log2(x))
} ptree_t;

// Scratch for one sample's virtual tree (per thread).
typedef struct {
  int     cap;      // most tips
  int    *key, *node, *par, *c1, *stk, *leaf, *tq, *tp, *tpo;
  double *kw, *len, *w, *b1, *b2, *tw;
} ptree_ws_t;

int    ptree_init(ptree_t *pt, int T, const int *epar, const int *echd,
                  const double *elen);
void   ptree_ws_init(ptree_ws_t *ws, int cap);
int    ptree_vtree(const ptree_t *pt, ptree_ws_t *ws, int S, const int *tips,
                   const double *wt);
double ptree_pair_sum(ptree_ws_t *ws, int m);

/* --- rng_binomial.c: binomial and multinomial draws (NumPy's sampler) --- */
int64_t rng_binom(rng_t *rng, int64_t n, double p);
void    rng_multinom(rng_t *rng, int64_t n, const double *p, int d, int64_t *out);
int64_t rng_hypergeom(rng_t *rng, int64_t good, int64_t bad, int64_t sample);
uint64_t rng_below64(rng_t *rng, uint64_t bound);

// A uniform integer in 0 .. bound - 1 (bound >= 1), exactly: Lemire's
// (2019) nearly divisionless method below 2^32 (a division only when a
// rejection is possible); rng_below64() above.
static inline uint64_t rng_below (rng_t *rng, uint64_t bound) {
  if (bound > UINT32_MAX) return rng_below64(rng, bound);  // # nocov
  uint32_t b = (uint32_t) bound;
  uint64_t m = (uint64_t) pcg32_random_r(&rng->pcg) * b;
  uint32_t l = (uint32_t) m;
  if (l < b) {
    uint32_t t = (uint32_t) (0u - b) % b;
    while (l < t) {
      m = (uint64_t) pcg32_random_r(&rng->pcg) * b;
      l = (uint32_t) m;
    }
  }
  return m >> 32;
}

/* --- null_models.c: null models for count and presence-absence tables --- */
#define CNULL_R2DTABLE      0
#define CNULL_QUASISWAP     1
#define CNULL_QUASISWAP_BIN 2   // binary margins: r2dtable, then quasiswaps to 0/1

typedef struct {
  int        model, n, D;     // CNULL_*; samples; features
  const int *depth, *total;   // n, D: the margins
  const int *forder;          // features by decreasing total
  int        n_big;           // forder[0 .. n_big-1] are dealt by hypergeometric draws
  int64_t    N;               // the grand total
  int        fill;            // the observed fill (quasiswap_count)
  double     max_fails;       // proposals without a move before giving up
  double     stall;           // binary quasiswap: proposals without progress before greedy steps
} cnull_t;

typedef struct {
  int     *map;   // n x D table, by feature: map[f * n + s]
  int     *pos;   // quasiswap: each cell's place in nz, or -1
  uint64_t *nz;   // quasiswap: the non-zero cells, (feature << 32) | sample
  int64_t *cap;   // n: samples' remaining capacity
  int64_t *fen;   // n + 1: their Fenwick tree
  int      F;     // binary quasiswap: nz[0 .. F-1] are the presences
  int     *big;   // binary quasiswap: cells above 1, in its greedy phase
  int      big_cap;
  int      greedy;  // binary quasiswap: 1 if the last table took greedy steps
} cnull_ws_t;

void   cnull_init(cnull_t *cn, int model, int n, int D, const int *depth,
                  const int *total, int fill);
void   cnull_ws_init(const cnull_t *cn, cnull_ws_t *ws);
double cnull_ws_bytes(int model, int n, int D);
int    cnull_draw(const cnull_t *cn, cnull_ws_t *ws, uint64_t seed, uint64_t stream);

// Presence-absence tables: n rows (samples) x D columns (features).
#define BNULL_R00        0
#define BNULL_R0         1
#define BNULL_R1         2
#define BNULL_R2         3
#define BNULL_C0         4
#define BNULL_CURVEBALL  5
#define BNULL_QUASISWAP  6
#define BNULL_IND_SWAP   7
#define BNULL_TRIAL_SWAP 8

typedef struct {
  int            model, n, D, F;   // BNULL_*; rows; columns; presences
  const int     *rpos, *ridx;      // the observed presences by row (CSR)
  const int     *rsum, *csum;      // row and column counts
  const int     *cpos;             // column starts, from csum
  int            n_swaps;          // curveball trades; swaps
  int            nested;           // swaps: no other table has the margins
  const int64_t *w;                // r1, r2: column weights
  cnull_t        cn;               // quasiswap: the r2dtable start
} bnull_t;

typedef struct {
  int           *row, *col;        // F: the null table's presences
  int           *arr, *rec;        // max(n, D): null_draw_k()'s scratch
  int           *feat;             // F: columns in the rows' CSR layout
  int           *map;              // swaps: n x D entry map, -1 if absent
  unsigned char *bits;             // r00: n x D cells
  int64_t       *fen;              // r1, r2: Fenwick tree of column weights
  int           *mark, *pool;      // curveball: D each
  cnull_ws_t     cws;              // quasiswap
} bnull_ws_t;

void   bnull_init(bnull_t *bn, int model, int n, int D, const int *rpos,
                  const int *ridx, int n_swaps);
void   bnull_ws_init(const bnull_t *bn, bnull_ws_t *ws);
double bnull_ws_bytes(int model, int n, int D, int F);
int    bnull_draw(const bnull_t *bn, bnull_ws_t *ws, uint64_t seed, uint64_t stream);

void   null_draw_k(pcg32_random_t *rng, int *arr, int *rec, int N, int k, int *out);
int    null_swap_attempt(pcg32_random_t *rng, int n, int D, int *map, int *feat,
                         double *val);
int    null_all_nested(int n, int D, const int *rpos, const int *ridx);

/* --- rank_tests.c: rank tests shared by ancom.c and lefse.c --- */
typedef struct { double v; int g; } vg_t;   // a value and its group

void   rank_sort_vg(vg_t *a, int n);
double rank_kruskal_h(vg_t *vg, int n, const int *ng, int k, double *rsum);
double rank_sum_ties(vg_t *vg, int n, double *ties);

/* --- lda.c: the one-sided Jacobi SVD, shared with lefse.c --- */
int lda_jacobi_svd(double *A, int m, int c, double *V, double *s, double *tmp);

/* --- rarefaction_curve.c: closed forms of rarefaction, shared with hill_extrapolation --- */
int    rc_freq(const double *vals, int nnz, double *buf, double *k, double *f,
               double *N, double *S);
void   rc_absence(double N, double d, const double *U, int u, double *A);
double rc_coverage(double N, double d, int K, const double *k,
                   const double *f, const double *a);
double rc_coverage_full(double N, int K, const double *k, const double *f);

/* --- memory.c --- */
void  init_n_ptrs(int n);
void* safe_malloc(size_t bytes);
int   is_safe_ptr(void *ptr);
void  free_all(void);
void* free_one(void *ptr);
void* maybe_free_one(void *ptr);

/* --- normalize.c --- */
// The `norm` codes, as R/validate.r's NORM_* constants.
#define NORM_NONE          0
#define NORM_PERCENT       1
#define NORM_CLR           2
#define NORM_CHORD         3
#define NORM_BINARY        4
#define NORM_RCLR          5
#define NORM_HELLINGER     6
#define NORM_LOG           7
#define NORM_CHISQ         8
#define NORM_CSS           9   // Size factors (size_factors.c) from here on.
#define NORM_TMM          10
#define NORM_RLE          11
#define NORM_RLE_POSCOUNTS 12
#define NORM_GMPR         13
#define IS_SF_NORM(n) ((n) >= NORM_CSS && (n) <= NORM_GMPR)

// `use`: NULL, or per sample 0 to leave a sample out of the size
// factors (envfit() and pcoa_biplot()'s unmatched samples), which
// the size-factor norms then leave as they are.
void normalize(ecomatrix_t *em, int norm, int n_threads, double pseudocount_,
               const int *use);

/* --- size_factors.c --- */
typedef struct {
  int     css_variant;   // In: CSS_FAST (0) or CSS_STAT (src/norm_css.h).
  double  quantile;      // CSS: the percentile.
  double *norm_factors;  // Per sample: CSS normFactors, or TMM factors.
  double *lib_size;      // Per sample: TMM library sizes.
  int     reference;     // TMM: the reference sample (0-based).
} sf_info_t;
void sf_compute(ecomatrix_t *em, int norm, int n_threads, const int *use,
                double *sf, sf_info_t *info);
int  tmm_factors(int n, int D, const int *beg, const int *end, const int *otu,
                 const double *val, int n_threads, double *f, double *N, int *ref);

/* --- da_tests.c: a normalized table by feature, for the DA tests --- */
typedef struct {
  int     n, D;     // Samples, features.
  int    *fpos;     // Feature f's stored values are fval[fpos[f] ..
  int    *fsam;     //   fpos[f + 1] - 1], of samples fsam[...] (in order).
  double *fval;
  double *z0;       // Each sample's value for a zero (NaN: missing).
} da_table_t;

void da_table_init(SEXP sexp_counts, SEXP sexp_margin, int norm, double pc,
                   int n_threads, da_table_t *t);
void da_table_column(const da_table_t *t, int f, double *y);

/* --- lowess.c: R's lowess() (Cleveland 1979), for deseq2() and the limma
   and edgeR ports. x sorted; rw, res (n) and work (2 n) scratch. --- */
void lowess(const double *x, const double *y, int n, double f, int iter,
            double delta, double *ys, double *rw, double *res, double *work);

/* --- nb_glm.c: the negative binomial log density of a whole count y and
   its derivatives in the dispersion a (Var = mu + a mu^2), accurate as
   a -> 0. lgy1: lgamma(y + 1), or NaN to compute it. --- */
void   nb_gterms(double y, double a, double *g, double *g1, double *g2);
double nb_logdens(double y, double mu, double a, double lgy1);
void   nb_logdens_da(double y, double mu, double a, double *ll, double *d1, double *d2);

/* --- feature_lm.c: least squares for one design and many responses --- */
// A pivoted Householder QR of an n x p design, as LINPACK's dqrdc2 (which
// lm() uses): columns whose remaining norm falls below tol times their own
// are moved to the end and left out (aliased, coefficient NaN).
typedef struct {
  int     n, p, rank;
  double *a;        // n x p: R above the diagonal, Householder vectors below.
  double *qraux;    // p: each reflection's first element (0: none).
  int    *pivot;    // p: the design column in each position.
  double *rinv;     // p x p: the inverse of R (rank x rank, upper).
  double *q1;       // n x p: Q's first rank columns, or NULL.
  double *h;        // n: leverages, or NULL (with q1).
  double *work;     // n + p scratch.
} flm_t;

size_t flm_doubles(int n, int p, int want_q1);
void   flm_init(flm_t *q, double *mem, int *imem, int n, int p, int want_q1);
void   flm_decompose(flm_t *q, const double *X, int ldx, const int *rows,
                     int n, int p, double tol);
void   flm_fit(const flm_t *q, const double *y, double *qty, double *coef,
               double *rss);
void   flm_se(const flm_t *q, const double *y, const double *qty, double rss,
              int se_type, double *se, double *resid);
void   flm_resid(const flm_t *q, const double *qty, double *resid);

/* --- maaslin3.c: glm.fit(family = binomial())'s IRLS for one response
   (a = 0; maaslin3's augmentation when a > 0), shared with metagenomeseq.c.
   coef, se: P values (NaN where aliased); w->q.rank the final rank. Returns
   warnings: 1 not converged, 2 fitted probabilities numerically 0 or 1. --- */
typedef struct {
  double *xw, *zw, *qty, *eta, *mu, *b;    // n*P, n, n, 3n, 3n, P
  flm_t   q;                               // flm_init(n, P)
} glm_work_t;
int m3_glm(const double *X, int n, int P, const double *y, double a,
           glm_work_t *w, double *coef, double *se);

/* --- ebayes.c: limma's empirical Bayes (Smyth 2004), shared by limma(),
   limma_voom(), and later edger() and metagenomeseq(). See the file's
   header for what each does and the rules settled from limma's outputs. --- */
#define EB_FIT_LEGACY       0   // fitFDist(): moments of log(x) (Smyth 2004)
#define EB_FIT_UNEQUAL_DF1  1   // fitFDistUnequalDF1() (limma >= 3.61.8; item 93)
#define EB_FIT_UNEQUAL_DF1_ROBUST 2   // fitFDistUnequalDF1(robust = TRUE)
#define EB_WARN_ZERO        1   // zero variances were raised to 1e-5 * median
#define EB_WARN_HALF        2   // more than half of the variances are zero

double eb_logmdigamma(double x);
double eb_trigamma_inverse(double x);
// x ~ scale * F(df1, df2). covariate: NULL, or G values (a spline trend;
// scale then has G values, else 1). Returns EB_WARN_* flags.
int    eb_fit_fdist(int G, const double *x, const double *df1,
                    const double *covariate, double *scale, double *df2);
// limma's fitFDistUnequalDF1() (prior_weights: NULL or G): as
// eb_fit_fdist(), with a lowess trend for the covariate. Returns 0.
int    eb_fit_fdist_unequal_df1(int G, const double *x, const double *df1,
                                const double *covariate,
                                const double *prior_weights, double *scale,
                                double *df2);
// fitFDistUnequalDF1(robust = TRUE): also df2_shrunk (G) and df2_outlier
// (NaN without outliers). Returns 1 with outliers, else 0.
int    eb_fit_fdist_unequal_df1_robust(int G, const double *x,
                                       const double *df1,
                                       const double *covariate, double *scale,
                                       double *df2, double *df2_shrunk,
                                       double *df2_outlier);
// Posterior variances (G), the prior variance (G with a covariate, else 1)
// and df. method: EB_FIT_LEGACY or EB_FIT_UNEQUAL_DF1. Returns EB_WARN_*
// flags.
int    eb_squeeze_var(int G, const double *var, const double *df,
                      const double *covariate, int method, double *var_post,
                      double *var_prior, double *df_prior);
// squeezeVar(robust = TRUE), fitFDistUnequalDF1(): df_prior per value (G),
// df_outlier (NaN without outliers).
int    eb_squeeze_var_robust(int G, const double *var, const double *df,
                             const double *covariate, double *var_post,
                             double *var_prior, double *df_prior,
                             double *df_outlier);
// t (G x P, column-major) and df_total (G), as eBayes().
void   eb_moderated_t(int G, int P, const double *coef,
                      const double *stdev_unscaled, const double *df_residual,
                      const double *var_post, double df_prior, double *t,
                      double *df_total);
// |L^-1 t|^2 / q for the q t-statistics t, whose correlation is L L'
// (L lower triangular, q x q); work: q doubles. NaN if any t is.
double eb_moderated_f(int q, const double *t, const double *L, double *work);
// Brent's minimizer of f(x, ctx) on [a, b] (R's optimize()).
double eb_fmin(double (*f)(double, void *), void *ctx, double a, double b,
               double tol);
// A lowess with prior weights (limma's weightedLowess(), iterations = 1):
// fit (n) at x, any order; npts anchor points.
void   eb_wlowess(const double *x, const double *y, const double *w, int n,
                  double span, int npts, double *fit);

/* --- limma.c: filterByExpr(), the kept table and effective library sizes,
   shared by limma_voom() and edger(). --- */
typedef struct {
  int         n, D, G;    // samples, features, kept features
  int        *keep;       // D: kept?
  double     *N, *Nk;     // n: column totals, over all and over the kept
  double     *L, *nf;     // n: effective library sizes, normalization factors
  da_table_t  tab;        // the kept features (G) by feature
} lim_prep_t;
void lim_prepare(SEXP sexp_counts, SEXP sexp_margin, int norm, const double *Xd,
                 int P, int filter, int n_thr, lim_prep_t *pp);

/* --- edger_glm.c: edgeR's negative binomial GLMs (shared by edger() and
   batch_combat_seq(); see the file's header). Var(y) = mu + phi mu^2;
   designs n x p, column-major, full rank. --- */
typedef struct {
  int           n, p;
  const double *X;
  int           oneway;   // exactly p distinct rows: fitted per group
  int           ngrp;     // distinct rows
  int          *grp;      // n: each sample's distinct row (group), 0-based
  double       *ginv;     // p x p: coefficients = ginv (groups' log means)
  double       *xtx;      // p x p: X'X
} egl_design_t;

typedef struct {
  double  phi;
  int    *have;           // per panel: computed?
  double *cf;             // per panel: Chebyshev coefficients of log E, log V
} egl_mtab_t;

void   egl_design_init(egl_design_t *d, const double *X, int n, int p);
size_t egl_work_doubles(int n, int p);
double egl_unit_dev(double y, double mu, double phi);
int    egl_fit(const egl_design_t *d, const double *y, const double *off,
               double phi, double *beta, double *mu, double *work);
void   egl_leverage(const egl_design_t *d, const double *mu, double phi,
                    double *h, double *work);
double egl_apl(const egl_design_t *d, const double *y, const double *off,
               double phi, double *work);
// Warm-started versions (start / beta: p coefficients, or NULL).
int    egl_fit_from(const egl_design_t *d, const double *y, const double *off,
                    double phi, const double *start, double *beta, double *mu,
                    double *work);
int    egl_fit_phis(const egl_design_t *d, const double *y, const double *off,
                    const double *phis, const double *start, double *beta,
                    double *mu, double *work);
double egl_apl_from(const egl_design_t *d, const double *y, const double *off,
                    double phi, double *beta, double *work);
double egl_common_disp(const egl_design_t *d, int G, const double *Y,
                       const double *off, int n_threads);
double egl_ave_log_cpm(const double *y, int n, const double *L, double prior,
                       double phi);
void   egl_dev_moments(double m, double phi, double *E, double *V);
void   egl_mtab_init(egl_mtab_t *t, double phi);
void   egl_mtab_need(egl_mtab_t *t, double mlo, double mhi, int n_threads);
void   egl_mtab_get(const egl_mtab_t *t, double m, double *E, double *V);

/* --- edger_disp.c: edgeR's estimateDisp(), glmLRT(), exactTest() --- */
// locfit(deg = 0) of each column of Y (n x m, row-major) over x.
void   dg_locfit0(int n, const double *x, int m, const double *Y, double span,
                  double *out);
// maximizeInterpolant(): the maximum of the FMM spline through (x, y).
// work: 3 n doubles.
double dg_maxinterp(int n, const double *x, const double *y, double *work);

/* --- rq_simplex.c: quantile regression (with L1 penalties) by simplex --- */
size_t rqs_work_doubles(int N, int p);
size_t rqs_work_ints(int N, int p);
int    rqs_fit(int n, int p, const double *X, const double *y, double tau,
               const double *wt, const double *lam, int *basis, double *b,
               double *work, int *iwork);

/* --- cqr_simplex.c: composite quantile regression (L1 penalty), exactly --- */
size_t cqr_work_doubles(int n, int p, int K);
size_t cqr_work_ints(int n, int p, int K);
int    cqr_fit_composite(int n, int p, const double *Z, const double *W, int K,
                         const double *taus, double lambda, double *B,
                         double *work, int *iwork);

/* --- feature_lmm.c: REML random-intercept models for many responses --- */
typedef struct {
  int           n, p, J;
  const int    *grp;    // n: each sample's group, 0-based
  const double *nj;     // J: group sizes
  const double *xbar;   // J x p: group means of the design
  const double *xc;     // n x p: the design, centred within groups
  const double *wxx;    // p x p: xc' xc
} lmm_design_t;

void   lmm_design_init(lmm_design_t *d, const double *X, const int *grp,
                       int n, int p, int J);
size_t lmm_design_doubles(int n, int p, int J);
void   lmm_design_init_mem(lmm_design_t *d, const double *X, const int *grp,
                           int n, int p, int J, double *mem, long double *acc);
size_t lmm_doubles(int n, int p, int J);
double lmm_fit(const lmm_design_t *d, const double *y, double theta,
               double *mem, double *coef, double *vcov, double *df,
               double *sigma, double *dev);
double lmm_fit_ext(const lmm_design_t *d, const double *y, double theta,
                   double *mem, double *coef, double *vcov, double *df,
                   double *sigma, double *dev, double *dvdt, double *amat);

/* --- rpca.c: shared with rpca_phylo.c --- */
void rpca_filter(int N0, int P0, const int *tpos, const int *tidx, const double *tval,
                 double msc, double mfc, double mff, int drop_single,
                 int *s_new, int *f_new, int *single, int *n_single, int *n, int *m);
SEXP rpca_core(int n, int m, int *rpos, int *ridx, double *rval,
               int r, int max_iter, double tol, int want_dm, int debug,
               double step, int n_threads, const char *no_var);
SEXP rpca_list_append(SEXP x, const char **names, SEXP *vals, int k);

/* --- pca.c: the centred (scaled) table, shared with rda(), plsda(), oplsda(),
 * splsda() and diablo(). Each pca_table_init() sets up a table of its own (a
 * handle), so several can be in use at once. --- */
typedef struct {
  int           n, p, nnz;  // Samples, features, non-zeros.
  const double *w_feat;     // 1 / sd per feature (scale), or NULL.
  void         *ctx;        // The table's state (pca.c); pca_gram_mult()'s ctx.
} pca_table_t;

double pca_table_init(SEXP counts, SEXP margin, int norm, double pseudocount,
                      int scale, int n_threads, pca_table_t *t);
void   pca_gram_mult(const double *V, double *W, int m, void *ctx);
void   pca_cross(const pca_table_t *t, const double *U, int m, double *L, int n_threads);
void   pca_mult(const pca_table_t *t, const double *V, int m, double *S, int n_threads);
size_t pca_scratch_size(const pca_table_t *t);
void   pca_cross_ws(const pca_table_t *t, const double *U, int m, double *L,
                    int n_threads, double *scratch);
void   pca_mult_ws(const pca_table_t *t, const double *V, int m, double *S,
                   int n_threads, double *scratch);
void   pca_table_stats(const pca_table_t *t, double *mu, double *w);
void   pca_table_ss(const pca_table_t *t, double *ss);

/* --- plsda.c: PLS on pca.c's table, for plsda() and oplsda() --- */
// The deflated table X_a = A - T P', A being pca_table_init()'s table `tbl`.
// With `scratch` (pca_scratch_size() doubles) and n_threads = 1, the
// products touch nothing shared, so several threads can each use their own
// pls_x_t on one table.
typedef struct {
  int     n, p;       // Samples, features.
  int     k, max_k;   // Deflations so far; room in T and P.
  double *T;          // n x max_k scores (column-major).
  double *P;          // p x max_k loadings.
  int     n_threads;
  const pca_table_t *tbl;
  double *scratch;    // Or NULL: the table's own.
} pls_x_t;

void   pls_x_mult(const pls_x_t *x, const double *v, double *out);
void   pls_xt_mult(const pls_x_t *x, const double *U, int m, double *L);
void   pls_x_deflate(pls_x_t *x, const double *t, const double *p);
double pls_weights(const pls_x_t *x, const double *Y, int g, double *M, double *w);

/* --- splsda.c: sparse PLS, for splsda() (and block_splsda()) --- */
int    spls_soft_threshold(double *v, int p, int keep, double *work);
void   spls_project(const ecomatrix_t *em, const double *mu, const double *w,
                    const double *Ws, int p, int k, double *out, double *a);

/* --- cca.c: the chi-square table of cca() --- */
double        cca_table_init(SEXP counts, SEXP margin, int n_threads, int *n,
                             int *p, int **empty);
const double *cca_sqrt_r(void);
const double *cca_sqrt_c(void);
void          cca_gram_mult(const double *V, double *W, int m, void *ctx);
void          cca_cross(const double *U, int m, double *L);
void          cca_perm_inertia(const double *x, int px, perm_source_t *ps,
                               int n_perm, double *out);
void          cca_perm_inertia_fixed(const double *Q, int rq, int rz,
                                     perm_source_t *ps, int n_perm,
                                     double *out_all, double *out_z);

/* --- assoc_network.c: compressed adjacency of an undirected graph --- */
typedef struct {
  int     n;
  int     m;      // Edges (each stored twice).
  int    *ptr;    // Node v's neighbours are adj[ptr[v]] .. adj[ptr[v + 1] - 1],
  int    *adj;    // in increasing order, each with its edge's value val[]
  double *val;    // (a length or a weight).
} nw_graph_t;

void nw_build(nw_graph_t *g, int n, SEXP sexp_from, SEXP sexp_to, SEXP sexp_val);

/* --- parallel.c --- */
void run_parallel(pthread_func_t func, int n_threads, int n_tasks);
int  user_interrupted(void);
void stop_thread_pool(void);
SEXP C_stop_thread_pool(void);

// How many of n_threads are worth starting for `work` units, when each
// thread should get at least `min_work` (about a millisecond's worth):
// starting and joining threads costs more than smaller shares save, and
// far more when the cores are busy with other processes. Results are the
// same for any number of threads.
static inline int threads_for (int n_threads, double work, double min_work) {
  double t = work / min_work;
  if (!(t >= 2)) return 1;
  return t < n_threads ? (int) t : n_threads;
}


#endif
