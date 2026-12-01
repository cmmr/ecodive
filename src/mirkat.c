// Copyright (c) 2026 ecodive authors
// Licensed under the MIT License: https://opensource.org/license/mit

/*
 * mirkat(): the microbiome regression-based kernel association
 * test (Zhao et al. 2015). Two parts are in C:
 *
 * 1. C_mirkat_perm(): the kernel statistic Q = s' K s for the
 *    observed residuals and for each permutation of them, for
 *    several kernels at once. Permutation p moves K's rows and
 *    columns together, Q = r' K[p, p] r, which is s' K s with
 *    s[p[a]] = r[a].
 *
 *    Determinism: permutation k (k >= 1) comes from its own PCG
 *    stream, seeded with (seed, k), or from a supplied matrix,
 *    and permutation 0 is the identity. Permutations are split
 *    into fixed blocks of MK_FW; one thread computes a block,
 *    and every sum runs in a fixed order. So results are
 *    bit-identical for any number of threads.
 *
 * 2. C_mirkat_qf(): the exact upper tail P(sum_j w_j X_j > 0),
 *    X_j ~ chi-squared with h_j degrees of freedom, for weights
 *    of either sign. Both of MiRKAT's small-sample tests reduce
 *    to this. It inverts the moment generating function
 *    M(s) = prod_j (1 - 2 w_j s)^(-h_j / 2) along a vertical line
 *    in the complex plane (Bromwich's integral, as in the
 *    numerical inversion of characteristic functions of Davies
 *    1973, 1980 and Imhof 1961):
 *
 *        P(Q > 0) = (1 / 2 pi i) int_{a - i inf}^{a + i inf} M(s) / s ds
 *
 *    for 0 < a < 1 / (2 max w), and -P(Q < 0) for the same
 *    integral with 1 / (2 min w) < a < 0. The line goes through
 *    the saddle point of M(a) / |a| on whichever side has the
 *    smaller value there, which gives the smaller tail directly,
 *    with relative accuracy even far in the tail. With s = a + i a
 *    t and conjugate symmetry,
 *
 *        P = (M(a) / pi) int_0^inf f(t) dt,
 *        f(t) = |M(s) / M(a)| (sgn(a) cos th + t sin th) / (1 + t^2),
 *
 *    where th = arg M(s) = sum_j (h_j / 2) atan(2 w_j |a| t / b_j)
 *    and b_j = 1 - 2 w_j a > 0. f is even, analytic in a strip
 *    around the real axis, and decays like t^(-1 - H/2) with H the
 *    total degrees of freedom. The substitution t = sinh(u) makes
 *    that decay exponential in u, and the trapezoid rule in u then
 *    converges exponentially as its step shrinks. The step is
 *    halved until two successive sums agree to 1e-14. The range is
 *    cut where a bound on the rest of the integral falls below
 *    1e-16 (see qf_tail_bound()).
 *
 * References:
 *   Davies, R. B. (1973). Numerical inversion of a characteristic
 *     function. Biometrika, 60, 415-417.
 *   Davies, R. B. (1980). Algorithm AS 155: the distribution of a
 *     linear combination of chi-squared random variables. Applied
 *     Statistics, 29, 323-333.
 *   Imhof, J. P. (1961). Computing the distribution of quadratic
 *     forms in normal variables. Biometrika, 48, 419-426.
 */

#include "ecodive.h"

#define MK_FW 16  // Permutations per block.


//------------------------------------------------------
// Shared with the worker threads. Read-only, except for
// the parts of the output that each block owns.
//------------------------------------------------------
static int           mk_n;      // Samples.
static int           mk_m;      // Kernels.
static const double *mk_k;      // m packed lower triangles (with diagonals).
static size_t        mk_klen;   // n (n + 1) / 2.
static const double *mk_r;      // Residuals.
static perm_source_t mk_ps;     // Where permutations come from.
static int           mk_blk0;   // Blocks for this round:
static int           mk_blk1;   // ... mk_blk0 to mk_blk1 - 1.
static int           mk_total;  // Permutations, including the identity.
static double       *mk_out;    // mk_total x m statistics.
static double       *mk_work;   // Per-thread workspace ...
static size_t        mk_wlen;   // ... of this many doubles.
static int          *mk_iwork;  // Per-thread integer workspace (n each).


//------------------------------------------------------
// Each task is one block of MK_FW permutations. S holds
// the permuted residuals, row-major (n x MK_FW): s[a * FW
// + b] for sample a under the block's permutation b.
// Unused lanes are 0.
//------------------------------------------------------
static void *mirkat_worker(void *arg) {

  int thread_i  = ((worker_t *) arg)->i;
  int n_threads = ((worker_t *) arg)->n;
  int n         = mk_n;

  double *S   = mk_work + (size_t) thread_i * mk_wlen;   // n x FW
  double *t   = S + (size_t) n * MK_FW;                   // FW
  double *acc = t + MK_FW;                                // FW
  int    *p   = mk_iwork + (size_t) thread_i * n;         // n

  for (int blk = mk_blk0 + thread_i; blk < mk_blk1; blk += n_threads) {

    int k0 = blk * MK_FW;
    int nb = mk_total - k0;
    if (nb > MK_FW) nb = MK_FW;

    memset(S, 0, (size_t) n * MK_FW * sizeof(double));
    for (int b = 0; b < nb; b++) {
      perm_source_get(&mk_ps, k0 + b, p);
      for (int a = 0; a < n; a++)
        S[(size_t) p[a] * MK_FW + b] = mk_r[a];
    }

    for (int k = 0; k < mk_m; k++) {

      const double *K = mk_k + (size_t) k * mk_klen;
      for (int b = 0; b < MK_FW; b++) acc[b] = 0;

      // Q = sum_j s_j (K_jj s_j + 2 sum_{i > j} K_ij s_i)
      for (int j = 0; j < n; j++) {

        const double *col = K + (size_t) j * n - (size_t) j * (j - 1) / 2;
        const double *sj  = S + (size_t) j * MK_FW;

        for (int b = 0; b < MK_FW; b++) t[b] = 0;
        for (int i = j + 1; i < n; i++) {
          double        kij = col[i - j];
          const double *si  = S + (size_t) i * MK_FW;
          for (int b = 0; b < MK_FW; b++) t[b] += kij * si[b];
        }
        for (int b = 0; b < MK_FW; b++)
          acc[b] += sj[b] * (col[0] * sj[b] + 2 * t[b]);
      }

      for (int b = 0; b < nb; b++)
        mk_out[(size_t) k * mk_total + k0 + b] = acc[b];
    }
  }

  return NULL;
}


//======================================================
// R interface.
//
// kern:   m packed lower triangles of the kernels, with
//         their diagonals: column j holds rows j .. n - 1,
//         as K[lower.tri(K, diag = TRUE)] (double).
// r:      residuals (double, length n).
// perms:  n x n_perm integer matrix of 0-based permutations,
//         or NULL for random ones.
// strata: each sample's stratum, 0 .. n_strata - 1, or NULL.
// opts:   c(n_perm, seed, n_threads).
//
// Returns an (n_perm + 1) x m matrix of Q = r' K[p, p] r,
// the observed one first.
//======================================================
SEXP C_mirkat_perm(
    SEXP sexp_kern, SEXP sexp_r, SEXP sexp_perms, SEXP sexp_strata,
    SEXP sexp_opts ) {

  int n         = LENGTH(sexp_r);
  int n_perm    = INTEGER(sexp_opts)[0];
  int seed      = INTEGER(sexp_opts)[1];
  int n_threads = INTEGER(sexp_opts)[2];
  size_t klen   = (size_t) n * (n + 1) / 2;

  if (n < 1 || n_perm < 0 || n_threads < 1 ||
      XLENGTH(sexp_kern) < (R_xlen_t) klen || XLENGTH(sexp_kern) % klen != 0)
    error("Invalid arguments to C_mirkat_perm()."); // # nocov

  mk_n     = n;
  mk_m     = (int) (XLENGTH(sexp_kern) / klen);
  mk_k     = REAL(sexp_kern);
  mk_klen  = klen;
  mk_r     = REAL(sexp_r);
  mk_total = n_perm + 1;

  perm_source_init(&mk_ps, n, sexp_perms, sexp_strata, seed);

  int n_blocks = (int) (((size_t) mk_total + MK_FW - 1) / MK_FW);
  if (n_threads > n_blocks) n_threads = n_blocks;

  mk_wlen  = (size_t) n * MK_FW + 2 * MK_FW;
  mk_work  = (double *) R_alloc(mk_wlen * n_threads, sizeof(double));
  mk_iwork = (int *)    R_alloc((size_t) n * n_threads, sizeof(int));

  SEXP sexp_out = PROTECT(allocMatrix(REALSXP, mk_total, mk_m));
  mk_out = REAL(sexp_out);


  //--------------------------------------------------
  // Rounds of blocks, checking for interrupts between
  // them. Each round has at least ~1e8 multiply-adds per
  // thread, or every remaining block.
  //--------------------------------------------------
  double blk_work  = (double) klen * MK_FW * mk_m + 1;
  double rounds    = 1e8 * n_threads / blk_work;
  int    per_round = (rounds < n_blocks) ? (int) rounds : n_blocks;
  if (per_round < n_threads) per_round = n_threads;

  int tasks_hint = (blk_work > 1e5) ? 100 : 1;

  for (mk_blk0 = 0; mk_blk0 < n_blocks; mk_blk0 = mk_blk1) {

    mk_blk1 = (n_blocks - mk_blk0 > per_round) ? mk_blk0 + per_round : n_blocks;

    int nt = (mk_blk1 - mk_blk0 < n_threads) ? mk_blk1 - mk_blk0 : n_threads;
    run_parallel(mirkat_worker, nt, (mk_blk1 - mk_blk0 > 1) ? tasks_hint : 1);

    if (mk_blk1 < n_blocks) R_CheckUserInterrupt();
  }

  UNPROTECT(1);
  return sexp_out;
}



//======================================================
// The exact tail of a chi-squared mixture (see the top).
//======================================================

typedef struct {
  int           r;    // Terms.
  const double *w;    // Weights (non-zero).
  const double *h;    // Degrees of freedom (> 0).
  double        a;    // Where the line crosses the real axis.
  double       *b;    // 1 - 2 w_j a, all > 0.
  double       *c;    // e_j^2: |1 - 2 w_j s|^2 = b_j^2 (1 + c_j t^2).
  double       *e;    // 2 w_j |a| / b_j.
} qf_t;


// phi(a) = log M(a) - log |a|, and its first two
// derivatives.
static void qf_phi(const double *w, const double *h, int r, double a,
                   double *f0, double *f1, double *f2) {
  double s0 = 0, s1 = 0, s2 = 0;
  for (int j = 0; j < r; j++) {
    double bj = 1 - 2 * w[j] * a;
    double q  = w[j] / bj;
    s0 += h[j] * log(bj);
    s1 += h[j] * q;
    s2 += h[j] * q * q;
  }
  *f0 = -0.5 * s0 - log(fabs(a));
  *f1 = s1 - 1 / a;
  *f2 = 2 * s2 + 1 / (a * a);
}


// The minimum of phi on (lo, hi), an interval on one side
// of 0 that ends at 0 and at a pole of M. phi is convex
// there and goes to +inf at both ends, so its derivative has
// one root: found by Newton's method, kept in a shrinking
// bracket and bisected when a step would leave it.
static double qf_saddle(const double *w, const double *h, int r,
                        double lo, double hi, double *phi_min) {

  double x = 0.5 * (lo + hi), f0, f1, f2;

  for (int it = 0; it < 200; it++) {

    qf_phi(w, h, r, x, &f0, &f1, &f2);
    if (f1 > 0) hi = x; else lo = x;

    double nx = x - f1 / f2;
    if (!(nx > lo && nx < hi)) nx = 0.5 * (lo + hi);
    if (fabs(nx - x) <= 1e-15 * fabs(x) || hi - lo <= 1e-15 * fabs(x)) { x = nx; break; }
    x = nx;
  }

  qf_phi(w, h, r, x, &f0, &f1, &f2);
  *phi_min = f0;
  return x;
}


// f(t) of the comment at the top.
static double qf_f(const qf_t *q, double t) {

  double le = 0, th = 0, t2 = t * t;
  for (int j = 0; j < q->r; j++) {
    le += q->h[j] * log1p(q->c[j] * t2);
    th += q->h[j] * atan(q->e[j] * t);
  }
  le *= -0.25;
  th *= 0.5;

  double sg = (q->a > 0) ? 1 : -1;
  return exp(le) * (sg * cos(th) + t * sin(th)) / (1 + t2);
}


// An upper bound on the integral of |f| from T to infinity.
// |f(t)| <= 2 g(t) / t, g(t) = prod_j (1 + c_j t^2)^(-h_j/4).
// For t >= T and any set S of terms, each factor in S is at
// most its value at T times (T/t)^(h_j/2) (1 + 1/(c_j T^2))^(h_j/4),
// and the others are at most their value at T. So
//   int_T^inf |f| <= g(T) prod_S (1 + 1/(c_j T^2))^(h_j/4) * 4 / H_S,
// with H_S = sum_S h_j. S is chosen as the terms with
// c_j T^2 >= 1, or >= 1/4, or >= 4, whichever bound is least.
static double qf_tail_bound(const qf_t *q, double T) {

  double T2 = T * T, lg = 0;
  for (int j = 0; j < q->r; j++) lg += q->h[j] * log1p(q->c[j] * T2);
  lg *= -0.25;

  const double cuts[3] = { 0.25, 1, 4 };
  double best = INFINITY;
  for (int s = 0; s < 3; s++) {
    double lc = 0, H = 0;
    for (int j = 0; j < q->r; j++) {
      double x = q->c[j] * T2;
      if (x >= cuts[s]) { lc += q->h[j] * log1p(1 / x); H += q->h[j]; }
    }
    if (H > 0) {
      double bound = exp(lg + 0.25 * lc) * 4 / H;
      if (bound < best) best = bound;
    }
  }
  return best;
}


// P(sum_j w_j X_j > 0). Sets *ok to 0 if the sums didn't
// converge to 1e-14 within the step limit.
static double qf_upper(const double *w, const double *h, int r, int *ok) {

  *ok = 1;

  double wmin = 0, wmax = 0;
  for (int j = 0; j < r; j++) {
    if (w[j] < wmin) wmin = w[j];
    if (w[j] > wmax) wmax = w[j];
  }
  if (wmax <= 0) return 0;  // Q <= 0 always.
  if (wmin >= 0) return 1;  // Q > 0 almost surely.


  //--------------------------------------------------
  // The line through the saddle point on the side with
  // the smaller tail.
  //--------------------------------------------------
  double up = 0.5 / wmax, dn = 0.5 / wmin;  // dn < 0 < up
  double phi_p, phi_m;
  double a_p = qf_saddle(w, h, r, 0, up, &phi_p);
  double a_m = qf_saddle(w, h, r, dn, 0, &phi_m);
  double a   = (phi_p <= phi_m) ? a_p : a_m;

  qf_t q;
  q.r = r; q.w = w; q.h = h; q.a = a;
  q.b = (double *) R_alloc((size_t) 3 * r, sizeof(double));
  q.c = q.b + r;
  q.e = q.c + r;

  double logM = 0;
  for (int j = 0; j < r; j++) {
    q.b[j]  = 1 - 2 * w[j] * a;
    q.e[j]  = 2 * w[j] * fabs(a) / q.b[j];
    q.c[j]  = q.e[j] * q.e[j];
    logM   -= 0.5 * h[j] * log(q.b[j]);
  }


  //--------------------------------------------------
  // Half-width of the strip where f is analytic, in u
  // (t = sinh u): f has poles at t = +-i (from 1/s) and
  // branch points at t = +-i / |e_j|. sinh maps the strip
  // |Im u| < asin(d) (d <= 1) into the region free of
  // them.
  //--------------------------------------------------
  double emax = 0;
  for (int j = 0; j < r; j++) if (fabs(q.e[j]) > emax) emax = fabs(q.e[j]);
  double dt = (emax > 1) ? 1 / emax : 1;
  double du = asin(dt);


  //--------------------------------------------------
  // Where to stop: the rest of the integral below 1e-16.
  //--------------------------------------------------
  double T = 1;
  while (qf_tail_bound(&q, T) > 1e-16 && T < 1e300) T *= 2;
  double umax = asinh(T);


  //--------------------------------------------------
  // Trapezoid sums in u, halving the step until two
  // successive sums agree to 1e-14 (relative, or 1e-300
  // absolute).
  //--------------------------------------------------
  double step = du / 2;
  double sum  = 0.5 * qf_f(&q, 0);  // cosh(0) = 1
  for (long k = 1; k * step <= umax; k++) {
    double u = k * step;
    sum += qf_f(&q, sinh(u)) * cosh(u);
  }
  double est = sum * step;

  for (int it = 0; ; it++) {

    // The midpoints of the current step.
    double mid = 0;
    for (long k = 0; (k + 0.5) * step <= umax; k++) {
      double u = (k + 0.5) * step;
      mid += qf_f(&q, sinh(u)) * cosh(u);
    }

    sum  += mid;
    step /= 2;
    double nest = sum * step;

    int done = fabs(nest - est) <= 1e-14 * fabs(nest) || fabs(nest - est) <= 1e-300;
    est = nest;
    if (done) break;

    if (it >= 12) { *ok = 0; break; } // # nocov
  }

  double tail = exp(logM) * est / M_PI;  // P(Q > 0) for a > 0; -P(Q < 0) for a < 0.
  double p    = (a > 0) ? tail : 1 + tail;

  if (p < 0) p = 0;
  if (p > 1) p = 1;
  return p;
}


//======================================================
// R interface.
//
// w: weights (double), non-zero.
// h: degrees of freedom (double), > 0, same length.
//
// Returns c(p, ok): p = P(sum_j w_j X_j > 0), ok = 1 if the
// integral converged.
//======================================================
SEXP C_mirkat_qf(SEXP sexp_w, SEXP sexp_h) {

  int r = LENGTH(sexp_w);
  if (LENGTH(sexp_h) != r) error("Invalid arguments to C_mirkat_qf()."); // # nocov

  int ok;
  double p = qf_upper(REAL(sexp_w), REAL(sexp_h), r, &ok);

  SEXP sexp_res = PROTECT(allocVector(REALSXP, 2));
  REAL(sexp_res)[0] = p;
  REAL(sexp_res)[1] = ok;
  UNPROTECT(1);
  return sexp_res;
}
