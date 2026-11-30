/*
 * composition_power(): power of HMP's generalized Wald-type test that
 * several groups share one mean composition (Xmcupo), by Monte Carlo
 * simulation from Dirichlet-multinomial distributions.
 *
 * C port of MC.Xmcupo.statistics(), Xmcupo.statistics.Hnull.Ha(),
 * Xmcupo.statistics(), weirMoM() and Dirichlet.multinomial() from the R
 * package HMP 2.0.1 (La Rosa et al. 2012; R/MC.Xmcupo.statistics.R,
 * R/Xmcupo.statistics.Hnull.Ha.R, R/Xmcupo.statistics.R, R/weirMoM.R,
 * R/Dirichlet.multinomial.R), modified for ecodive:
 *
 *   - Random draws come from PCG, one stream per simulated study (see
 *     rng_dist.c and rng_binomial.c), not from R's generator, so
 *     results are identical for any number of threads, but not to
 *     HMP's draws.
 *   - Dirichlet draws are normalized on the log scale (rng_log_gamma()),
 *     so that tiny shapes never give an all-zero composition.
 *   - theta = 0 simulates a plain multinomial (HMP divides by 0).
 *   - The statistic of each study is returned; the critical value and
 *     the share of studies above it are computed in R (HMP returns
 *     (#exceed + 1) / (numMC + 1)).
 *
 * HMP is covered by this license:
 *
 *   Copyright 2019 Patricio S. La Rosa, Elena Deych, Sharina Carter,
 *   Berkley Shands, Dake Yang, William D. Shannon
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
 *
 * La Rosa, P. S., Brooks, J. P., Deych, E., Boone, E. L., Edwards, D. J.,
 * Wang, Q., Sodergren, E., Weinstock, G., & Shannon, W. D. (2012).
 * Hypothesis testing and power calculations for taxonomic-based human
 * microbiome data. PLoS ONE, 7, e52078.
 */

#include "ecodive.h"


//======================================================
// weirMoM(): Weir & Hill's moment estimate of theta for
// one group's n x J counts X (column-major, leading
// dimension ld), given the group's proportions pi. As
// HMP, each sample's depth is its total + 1e-6.
//======================================================
static double weir_mom(const double *X, int n, int ld, int J, const double *pi, double *rs) {

  if (n == 1) return 0;

  double total = 0, srs = 0, srs2 = 0;
  for (int i = 0; i < n; i++) {
    double r = 0;
    for (int j = 0; j < J; j++) r += X[i + (size_t) j * ld];
    total += r;
    rs[i]  = r + 0.000001;
    srs   += rs[i];
    srs2  += rs[i] * rs[i];
  }

  double msp = 0, msg = 0;
  for (int i = 0; i < n; i++) {
    double a = 0, b = 0;
    for (int j = 0; j < J; j++) {
      double p = X[i + (size_t) j * ld] / rs[i];
      a += (p - pi[j]) * (p - pi[j]);
      b += p * (1 - p);
    }
    msp += a * rs[i];
    msg += b * rs[i];
  }
  msp /= (n - 1);
  msg /= (total - n);
  double nc = (srs - srs2 / srs) / (n - 1);

  return (msp - msg) / (msp + (nc - 1) * msg);
}


//======================================================
// One group's parameters from its n x J counts: pi =
// pooled proportions (zeros replaced as Xmcupo.statistics.
// Hnull.Ha() does when `replace`), theta = weirMoM(), and
// xsc = (theta (sum N^2 - sum N) + sum N) / (sum N)^2 for
// depths N (the sample totals). Returns 0 if the group
// has no reads.
//======================================================
static int group_params(
    const double *X, int n, int ld, int J, int replace,
    double *pi, double *theta, double *xsc, double *rs ) {

  double total = 0, sn2 = 0;
  for (int j = 0; j < J; j++) pi[j] = 0;
  for (int i = 0; i < n; i++) {
    double r = 0;
    for (int j = 0; j < J; j++) {
      double v = X[i + (size_t) j * ld];
      pi[j] += v;
      r     += v;
    }
    total += r;
    sn2   += r * r;
  }
  if (!(total > 0)) return 0;

  // HMP: colSums(x) / sum(x).
  for (int j = 0; j < J; j++) pi[j] /= total;

  if (replace) {
    int nz = 0;
    for (int j = 0; j < J; j++) if (pi[j] == 0) nz++;
    if (nz > 0) {
      double sub = nz / ((J - nz) * 2 * (total + 1));
      for (int j = 0; j < J; j++)
        pi[j] = (pi[j] != 0) ? pi[j] - sub : 1 / (2 * (total + 1));
    }
  }

  *theta = weir_mom(X, n, ld, J, pi, rs);
  *xsc   = (*theta * (sn2 - total) + total) / (total * total);
  return 1;
}


//======================================================
// Xmcupo.statistics(): pis is J x G (group g's
// proportions at pis + g * J). Taxa with no share in any
// group are left out.
//======================================================
static double xmcupo(const double *pis, const double *xsc, int J, int G) {

  double sw = 0;
  for (int g = 0; g < G; g++) sw += 1 / xsc[g];

  double x = 0;
  for (int g = 0; g < G; g++) {
    double s = 0;
    for (int j = 0; j < J; j++) {
      double tot = 0, pw = 0;
      for (int h = 0; h < G; h++) {
        tot += pis[j + (size_t) h * J];
        pw  += pis[j + (size_t) h * J] / xsc[h];
      }
      if (tot == 0) continue;
      double pi0 = pw / sw;
      double dd  = pis[j + (size_t) g * J] - pi0;
      s += dd * dd / pi0;
    }
    x += s / xsc[g];
  }
  return x;
}



//------------------------------------------------------
// Shared with the worker threads.
//------------------------------------------------------
static int           cp_J, cp_G;
static const double *cp_pi;      // J x G
static const double *cp_shape;   // J x G Dirichlet shapes (0: absent)
static const double *cp_theta;   // G
static const double *cp_depth;   // Depths to recycle, by group:
static const int    *cp_doff;    // ... group g's are cp_depth[doff[g] .. doff[g+1]-1].
static const int    *cp_size;    // This size: samples per group.
static int           cp_s, cp_n_draws, cp_seed, cp_nmax;
static double       *cp_work;
static size_t        cp_wlen;
static int64_t      *cp_iwork;
static double       *cp_out;     // n_draws x n_sizes


static void *cp_worker(void *arg) {

  int thread_i  = ((worker_t *) arg)->i;
  int n_threads = ((worker_t *) arg)->n;
  int J = cp_J, G = cp_G, ld = cp_nmax;

  double  *X    = cp_work + (size_t) thread_i * cp_wlen;   // nmax x J
  double  *pis  = X + (size_t) ld * J;                     // J x G
  double  *xsc  = pis + (size_t) J * G;                    // G
  double  *p    = xsc + G;                                 // J
  double  *rs   = p + J;                                   // nmax
  int64_t *cnt  = cp_iwork + (size_t) thread_i * J;        // J

  for (int b = thread_i; b < cp_n_draws; b += n_threads) {

    rng_t r;
    rng_seed(&r, (uint64_t) cp_seed, (uint64_t) cp_s * cp_n_draws + b + 1);

    int ok = 1;
    for (int g = 0; g < G; g++) {

      const double *pi    = cp_pi    + (size_t) g * J;
      const double *shape = cp_shape + (size_t) g * J;
      int           nd    = cp_doff[g + 1] - cp_doff[g];
      int           n     = cp_size[g];

      //--------------------------------------------
      // Dirichlet.multinomial(): each sample's
      // composition from a Dirichlet (or pi itself
      // when theta = 0), then its reads.
      //--------------------------------------------
      for (int i = 0; i < n; i++) {

        if (cp_theta[g] > 0) {
          double mx = -INFINITY;
          for (int j = 0; j < J; j++)
            if (shape[j] > 0) {
              p[j] = rng_log_gamma(&r, shape[j]);
              if (p[j] > mx) mx = p[j];
            }
          double sum = 0;
          for (int j = 0; j < J; j++)
            if (shape[j] > 0) { p[j] = exp(p[j] - mx); sum += p[j]; }
            else              { p[j] = 0; }
          for (int j = 0; j < J; j++) p[j] /= sum;
        }
        else {
          for (int j = 0; j < J; j++) p[j] = pi[j];
        }

        double depth = cp_depth[cp_doff[g] + i % nd];
        rng_multinom(&r, (int64_t) depth, p, J, cnt);
        for (int j = 0; j < J; j++) X[i + (size_t) j * ld] = (double) cnt[j];
      }

      double theta;
      if (!group_params(X, n, ld, J, 1, pis + (size_t) g * J, &theta, xsc + g, rs))
        ok = 0; // # nocov: depths are positive
    }

    cp_out[(size_t) cp_s * cp_n_draws + b] = ok ? xmcupo(pis, xsc, J, G) : NA_REAL;
  }

  return NULL;
}


//======================================================
// R interface: each simulated study's Xmcupo.
//
// pi:     J x G matrix of each group's mean proportions.
// theta:  each group's overdispersion, 0 <= theta < 1.
// depth:  the depths to recycle, group by group.
// doff:   group g's depths are depth[doff[g] + 1 ..
//         doff[g + 1]] (length G + 1, from 0).
// sizes:  n_sizes x G integer matrix of samples per group.
// opts:   c(n_draws, seed, n_threads).
//
// Returns an n_draws x n_sizes matrix.
//======================================================
SEXP C_composition_power(
    SEXP sexp_pi, SEXP sexp_theta, SEXP sexp_depth, SEXP sexp_doff,
    SEXP sexp_sizes, SEXP sexp_opts ) {

  int J         = nrows(sexp_pi);
  int G         = ncols(sexp_pi);
  int n_sizes   = nrows(sexp_sizes);
  int n_draws   = INTEGER(sexp_opts)[0];
  int n_threads = INTEGER(sexp_opts)[2];

  if (J < 2 || G < 2 || ncols(sexp_sizes) != G || length(sexp_theta) != G ||
      length(sexp_doff) != G + 1 || n_draws < 1 || n_threads < 1)
    error("Invalid arguments to C_composition_power()."); // # nocov

  cp_J       = J;
  cp_G       = G;
  cp_pi      = REAL(sexp_pi);
  cp_theta   = REAL(sexp_theta);
  cp_depth   = REAL(sexp_depth);
  cp_doff    = INTEGER(sexp_doff);
  cp_n_draws = n_draws;
  cp_seed    = INTEGER(sexp_opts)[1];

  // Shapes pi (1 - theta) / theta.
  double *shape = (double *) R_alloc((size_t) J * G, sizeof(double));
  for (int g = 0; g < G; g++)
    for (int j = 0; j < J; j++) {
      double t = cp_theta[g];
      shape[j + (size_t) g * J] = (t > 0) ? cp_pi[j + (size_t) g * J] * (1 - t) / t : 0;
    }
  cp_shape = shape;

  const int *sizes = INTEGER(sexp_sizes);
  int nmax = 1;
  for (size_t i = 0; i < (size_t) n_sizes * G; i++)
    if (sizes[i] > nmax) nmax = sizes[i];
  cp_nmax = nmax;

  int nt   = (n_threads < n_draws) ? n_threads : n_draws;
  cp_wlen  = (size_t) nmax * J + (size_t) J * G + G + J + nmax;
  cp_work  = (double *)  R_alloc(cp_wlen * nt, sizeof(double));
  cp_iwork = (int64_t *) R_alloc((size_t) J * nt, sizeof(int64_t));

  SEXP res = PROTECT(allocMatrix(REALSXP, n_draws, n_sizes));
  cp_out   = REAL(res);

  int *size = (int *) R_alloc(G, sizeof(int));
  for (int s = 0; s < n_sizes; s++) {

    double work = 0;
    for (int g = 0; g < G; g++) {
      size[g] = sizes[s + (size_t) g * n_sizes];
      work   += (double) size[g] * J;
    }
    cp_size = size;
    cp_s    = s;

    run_parallel(cp_worker, nt, (work > 1e4 && n_draws > 1) ? 100 : n_draws);
    R_CheckUserInterrupt();
  }

  UNPROTECT(1);
  return res;
}


//======================================================
// R interface: HMP's estimates and statistic for given
// counts, for the pilot (Xmcupo.sevsample(): replace =
// FALSE) and for tests (Xmcupo.statistics.Hnull.Ha()'s
// steps on given simulated counts: replace = TRUE).
//
// counts: n x J (double); grp: each sample's group, 0 ..
// G - 1.
//
// Returns list(statistic, pi (J x G), theta (G)).
//======================================================
SEXP C_xmcupo(SEXP sexp_counts, SEXP sexp_grp, SEXP sexp_G, SEXP sexp_replace) {

  int        n       = nrows(sexp_counts);
  int        J       = ncols(sexp_counts);
  int        G       = asInteger(sexp_G);
  int        replace = asLogical(sexp_replace);
  const int *grp     = INTEGER(sexp_grp);
  const double *C    = REAL(sexp_counts);

  const char *names[] = { "statistic", "pi", "theta", "" };
  SEXP res = PROTECT(mkNamed(VECSXP, names));
  SET_VECTOR_ELT(res, 1, allocMatrix(REALSXP, J, G));
  SET_VECTOR_ELT(res, 2, allocVector(REALSXP, G));
  double *pis   = REAL(VECTOR_ELT(res, 1));
  double *theta = REAL(VECTOR_ELT(res, 2));
  double *xsc   = (double *) R_alloc(G, sizeof(double));
  double *rs    = (double *) R_alloc(n, sizeof(double));
  double *X     = (double *) R_alloc((size_t) n * J, sizeof(double));

  int ok = 1;
  for (int g = 0; g < G; g++) {
    int m = 0;
    for (int i = 0; i < n; i++) {
      if (grp[i] != g) continue;
      for (int j = 0; j < J; j++) X[m + (size_t) j * n] = C[i + (size_t) j * n];
      m++;
    }
    if (m == 0 || !group_params(X, m, n, J, replace, pis + (size_t) g * J, theta + g, xsc + g, rs)) {
      ok = 0;
      theta[g] = NA_REAL;
      for (int j = 0; j < J; j++) pis[j + (size_t) g * J] = NA_REAL;
    }
  }

  SET_VECTOR_ELT(res, 0, ScalarReal(ok ? xmcupo(pis, xsc, J, G) : NA_REAL));
  UNPROTECT(1);
  return res;
}
