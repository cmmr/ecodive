// Copyright (c) 2026 ecodive authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// batch_combat_seq() (R/batch_combat_seq.r): a C port of ComBat_seq() and
// its helpers vec2mat(), monte_carlo_int_NB() and match_quantiles() from
// sva 3.60.0 (R/ComBat_seq.R, R/helper_seq.R; identical in sva 3.50.0),
// restructured for ecodive, see plans/batch_correction.md.
//
// sva's notice:
//
//   sva: Copyright (c) Jeffrey T. Leek, W. Evan Johnson, Hilary S. Parker,
//   Elana J. Fertig, Andrew E. Jaffe, Yuqing Zhang, John D. Storey and
//   Leonardo Collado Torres (the authors named in sva's DESCRIPTION, which
//   has no other copyright line). Licensed under the Artistic License 2.0,
//   below.
//
//   This file is a modified version of that code (Artistic License 2.0,
//   section 4), distributed as part of the package ecodive, which is not
//   sva and doesn't prevent sva from being installed. How it differs: the
//   computation is threaded C over features (and, for the shrinkage, over
//   batches and features) on a table read in any of ecodive's formats,
//   with every sum in a fixed order; the edgeR functions ComBat_seq()
//   calls (estimateGLMCommonDisp(), estimateGLMTagwiseDisp(), glmFit() with
//   prior counts) are not edgeR's code but ecodive's clean-room versions
//   (src/edger_glm.c, matched to edgeR's outputs); the shrinkage weighs the
//   other features by their likelihoods on the log scale (relative to the
//   largest), where monte_carlo_int_NB() multiplies densities that
//   underflow to 0 for large batches (and then skips the shrinkage);
//   `gene.subset.n`'s random subsets are drawn with PCG from a seed rather
//   than R's sample(); nothing is printed; and the estimates are returned
//   with the corrected table. The user-visible differences are listed in
//   ?batch_combat_seq ("Differences from sva").
//
//   Artistic License 2.0
//
//   Copyright (c) 2000-2006, The Perl Foundation.
//
//   Everyone is permitted to copy and distribute verbatim copies of this
//   license document, but changing it is not allowed.
//
//   Preamble
//   ********
//
//   This license establishes the terms under which a given free software
//   Package may be copied, modified, distributed, and/or redistributed.  The
//   intent is that the Copyright Holder maintains some artistic control over
//   the development of that Package while still keeping the Package
//   available as open source and free software.
//
//   You are always permitted to make arrangements wholly outside of this
//   license directly with the Copyright Holder of a given Package.  If the
//   terms of this license do not permit the full use that you propose to
//   make of the Package, you should contact the Copyright Holder and seek a
//   different licensing arrangement.
//
//   Definitions
//   ***********
//
//   "Copyright Holder" means the individual(s) or organization(s) named in
//   the copyright notice for the entire Package.
//
//   "Contributor" means any party that has contributed code or other
//   material to the Package, in accordance with the Copyright Holder's
//   procedures.
//
//   "You" and "your" means any person who would like to copy, distribute, or
//   modify the Package.
//
//   "Package" means the collection of files distributed by the Copyright
//   Holder, and derivatives of that collection and/or of those files.  A
//   given Package may consist of either the Standard Version, or a Modified
//   Version.
//
//   "Distribute" means providing a copy of the Package or making it
//   accessible to anyone else, or in the case of a company or organization,
//   to others outside of your company or organization.
//
//   "Distributor Fee" means any fee that you charge for Distributing this
//   Package or providing support for this Package to another party.  It does
//   not mean licensing fees.
//
//   "Standard Version" refers to the Package if it has not been modified, or
//   has been modified only in ways explicitly requested by the Copyright
//   Holder.
//
//   "Modified Version" means the Package, if it has been changed, and such
//   changes were not explicitly requested by the Copyright Holder.
//
//   "Original License" means this Artistic License as Distributed with the
//   Standard Version of the Package, in its current version or as it may be
//   modified by The Perl Foundation in the future.
//
//   "Source" form means the source code, documentation source, and
//   configuration files for the Package.
//
//   "Compiled" form means the compiled bytecode, object code, binary, or any
//   other form resulting from mechanical transformation or translation of
//   the Source form.
//
//   Permission for Use and Modification Without Distribution
//   ********************************************************
//
//   (1) You are permitted to use the Standard Version and create and use
//   Modified Versions for any purpose without restriction, provided that you
//   do not Distribute the Modified Version.
//
//   Permissions for Redistribution of the Standard Version
//   ******************************************************
//
//   (2) You may Distribute verbatim copies of the Source form of the
//   Standard Version of this Package in any medium without restriction,
//   either gratis or for a Distributor Fee, provided that you duplicate all
//   of the original copyright notices and associated disclaimers.  At your
//   discretion, such verbatim copies may or may not include a Compiled form
//   of the Package.
//
//   (3) You may apply any bug fixes, portability changes, and other
//   modifications made available from the Copyright Holder.  The resulting
//   Package will still be considered the Standard Version, and as such will
//   be subject to the Original License.
//
//   Distribution of Modified Versions of the Package as Source
//   **********************************************************
//
//   (4) You may Distribute your Modified Version as Source (either gratis or
//   for a Distributor Fee, and with or without a Compiled form of the
//   Modified Version) provided that you clearly document how it differs from
//   the Standard Version, including, but not limited to, documenting any
//   non-standard features, executables, or modules, and provided that you do
//   at least ONE of the following:
//
//   (a) make the Modified Version available to the Copyright Holder of the
//   Standard Version, under the Original License, so that the Copyright
//   Holder may include your modifications in the Standard Version.
//
//   (b) ensure that installation of your Modified Version does not prevent
//   the user installing or running the Standard Version.  In addition, the
//   Modified Version must bear a name that is different from the name of the
//   Standard Version.
//
//   (c) allow anyone who receives a copy of the Modified Version to make the
//   Source form of the Modified Version available to others under
//
//   (i) the Original License or
//
//   (ii) a license that permits the licensee to freely copy, modify and
//   redistribute the Modified Version using the same licensing terms that
//   apply to the copy that the licensee received, and requires that the
//   Source form of the Modified Version, and of any works derived from it,
//   be made freely available in that license fees are prohibited but
//   Distributor Fees are allowed.
//
//   Distribution of Compiled Forms of the Standard Version or Modified
//   ******************************************************************
//   Versions without the Source
//   ***************************
//
//   (5) You may Distribute Compiled forms of the Standard Version without
//   the Source, provided that you include complete instructions on how to
//   get the Source of the Standard Version.  Such instructions must be valid
//   at the time of your distribution.  If these instructions, at any time
//   while you are carrying out such distribution, become invalid, you must
//   provide new instructions on demand or cease further distribution.  If
//   you provide valid instructions or cease distribution within thirty days
//   after you become aware that the instructions are invalid, then you do
//   not forfeit any of your rights under this license.
//
//   (6) You may Distribute a Modified Version in Compiled form without the
//   Source, provided that you comply with Section 4 with respect to the
//   Source of the Modified Version.
//
//   Aggregating or Linking the Package
//   **********************************
//
//   (7) You may aggregate the Package (either the Standard Version or
//   Modified Version) with other packages and Distribute the resulting
//   aggregation provided that you do not charge a licensing fee for the
//   Package.  Distributor Fees are permitted, and licensing fees for other
//   components in the aggregation are permitted.  The terms of this license
//   apply to the use and Distribution of the Standard or Modified Versions
//   as included in the aggregation.
//
//   (8) You are permitted to link Modified and Standard Versions with other
//   works, to embed the Package in a larger work of your own, or to build
//   stand-alone binary or bytecode versions of applications that include the
//   Package, and Distribute the result without restriction, provided the
//   result does not expose a direct interface to the Package.
//
//   Items That are Not Considered Part of a Modified Version
//   ********************************************************
//
//   (9) Works (including, but not limited to, modules and scripts) that
//   merely extend or make use of the Package, do not, by themselves, cause
//   the Package to be a Modified Version.  In addition, such works are not
//   considered parts of the Package itself, and are not subject to the terms
//   of this license.
//
//   General Provisions
//   ******************
//
//   (10) Any use, modification, and distribution of the Standard or Modified
//   Versions is governed by this Artistic License.  By using, modifying or
//   distributing the Package, you accept this license.  Do not use, modify,
//   or distribute the Package, if you do not accept this license.
//
//   (11) If your Modified Version has been derived from a Modified Version
//   made by someone other than you, you are nevertheless required to ensure
//   that your Modified Version complies with the requirements of this
//   license.
//
//   (12) This license does not grant you the right to use any trademark,
//   service mark, tradename, or logo of the Copyright Holder.
//
//   (13) This license includes the non-exclusive, worldwide, free-of-charge
//   patent license to make, have made, use, offer to sell, sell, import and
//   otherwise transfer the Package with respect to any patent claims
//   licensable by the Copyright Holder that are necessarily infringed by the
//   Package.  If you institute patent litigation (including a cross-claim or
//   counterclaim) against any party alleging that the Package constitutes
//   direct or contributory patent infringement, then this Artistic License
//   to you shall terminate on the date that such litigation is filed.
//
//   (14) Disclaimer of Warranty: THE PACKAGE IS PROVIDED BY THE COPYRIGHT
//   HOLDER AND CONTRIBUTORS "AS IS' AND WITHOUT ANY EXPRESS OR IMPLIED
//   WARRANTIES.  THE IMPLIED WARRANTIES OF MERCHANTABILITY, FITNESS FOR A
//   PARTICULAR PURPOSE, OR NON-INFRINGEMENT ARE DISCLAIMED TO THE EXTENT
//   PERMITTED BY YOUR LOCAL LAW.  UNLESS REQUIRED BY LAW, NO COPYRIGHT
//   HOLDER OR CONTRIBUTOR WILL BE LIABLE FOR ANY DIRECT, INDIRECT,
//   INCIDENTAL, OR CONSEQUENTIAL DAMAGES ARISING IN ANY WAY OUT OF THE USE
//   OF THE PACKAGE, EVEN IF ADVISED OF THE POSSIBILITY OF SUCH DAMAGE.
//
// The steps, with every sum in a fixed order (so results are the same for
// any number of threads):
//
//   1. Per feature (threads): its counts, their means per batch, and
//      whether it has a non-zero count in every batch (features without
//      are returned unchanged, as in sva).
//   2. The library sizes: the kept features' column sums (main thread).
//   3. Per batch: the common dispersion (egl_common_disp(), edgeR's
//      estimateGLMCommonDisp() with every feature as the subset: those with
//      5 or more counts in the batch, the batch's design `Xb`, offsets log
//      library size), then (threads, per batch and feature) the genewise
//      dispersions with prior.df = 0 (estimateGLMTagwiseDisp()): the
//      Cox-Reid APL on the grid common * 2^grid, maximized by the FMM
//      spline through it (dg_maxinterp(), maximizeInterpolant()); features
//      with fewer than 5 counts in the batch, and batches whose design is
//      `NULL` (too few residual df), keep the common value.
//   4. Per feature (threads): glmFit(prior.count = 1e-4) on the whole
//      design (batch indicators, then covariates) with each sample's
//      batch's dispersion: the prior-count coefficients (addPriorCount():
//      prior counts 1e-4 L_i / mean(L), library sizes L_i + 2 of them) give
//      alpha (the batch coefficients weighted by batch size); refitted with
//      offsets log L_i + alpha, the fitted values (without prior counts)
//      are mu_hat and the prior-count batch coefficients gamma_hat.
//   5. shrink: per batch and feature (threads), gamma and phi averaged over
//      the other features (or a random subset of n_sub of them), each
//      weighted by the likelihood of this feature's counts in the batch
//      under that feature's means and dispersion (log scale, relative to
//      the largest).
//   6. mu* = exp(log(mu_hat) - gamma*), phi* = the mean over batches of the
//      dispersions; counts above 1 are mapped to 1 + qnbinom(pnbinom(y - 1,
//      mu_hat, phi_b), mu*, phi*), unless that probability is within 1e-4
//      of 1 (main thread: R's own pnbinom() and qnbinom(), from Rmath).
//   7. Per feature (threads): each batch's means after.

#include "ecodive.h"
#include "special.h"
#include <Rmath.h>

#define BS_PRIOR 1e-4


static int           bs_n, bs_D, bs_B, bs_p, bs_K, bs_ngrid, bs_shrink, bs_nsub;
static uint64_t      bs_seed;
static const da_table_t *bs_tab;
static const int    *bs_batch;     // n: each sample's batch, 0-based
static double       *bs_out;       // n x D: counts, then the result
static int          *bs_keep;      // D
static const int    *bs_kept;      // K
static const int    *bs_bsam;      // samples ordered by batch ...
static const int    *bs_bpos;      // ... batch b's are bsam[bpos[b] .. bpos[b + 1] - 1]
static double       *bs_L;         // n: library sizes
static double        bs_meanL;
static const egl_design_t *bs_des;  // the whole design
static egl_design_t *bs_bdes;      // B: each batch's design
static int          *bs_bfull;     // B: genewise dispersions estimated
static double       *bs_common;    // B
static const double *bs_grid;      // ngrid: log2 offsets
static double       *bs_ghat, *bs_gstar, *bs_phat, *bs_pstar;   // D x B
static double       *bs_alpha;     // D
static double       *bs_mu;        // n x D: mu_hat
static double       *bs_mean0, *bs_mean1, *bs_overall;
static double       *bs_buf;       // per thread
static size_t        bs_buf_sz;


// The mean of the batch's counts and of all of them.
static void *bs_read_worker (void *arg) {
  int ti = ((worker_t *) arg)->i, nt = ((worker_t *) arg)->n;
  int n = bs_n, D = bs_D, B = bs_B;
  for (int f = ti; f < D; f += nt) {
    double *y = bs_out + (size_t) n * f;
    da_table_column(bs_tab, f, y);
    int keep = 1;
    for (int b = 0; b < B; b++) {
      int lo = bs_bpos[b], hi = bs_bpos[b + 1], any = 0;
      long double m = 0;
      for (int k = lo; k < hi; k++) { double v = y[bs_bsam[k]]; m += v; if (v != 0) any = 1; }
      bs_mean0[f + (size_t) D * b] = (double) (m / (hi - lo));
      if (!any) keep = 0;
    }
    long double m = 0;
    for (int s = 0; s < n; s++) m += y[s];
    bs_overall[f] = (double) (m / n);
    bs_keep[f] = keep;
  }
  return NULL;
}


// Genewise dispersions: tasks are (batch, kept feature).
static void *bs_disp_worker (void *arg) {
  int ti = ((worker_t *) arg)->i, nt = ((worker_t *) arg)->n;
  int n = bs_n, D = bs_D, B = bs_B, K = bs_K, ng = bs_ngrid;
  double *buf = bs_buf + (size_t) ti * bs_buf_sz;
  double *yb  = buf;              // n
  double *ob  = yb + n;           // n
  double *apl = ob + n;           // ngrid
  double *mw  = apl + ng;         // 3 ngrid
  double *bt  = mw + 3 * (size_t) ng;   // n (coefficients, p_b <= n)
  double *wk  = bt + n;
  for (long t = ti; t < (long) B * K; t += nt) {
    int b = (int) (t / K), f = bs_kept[t % K];
    size_t i = f + (size_t) D * b;
    double cd = bs_common[b];
    bs_phat[i] = cd;
    if (!bs_bfull[b]) continue;
    const double *y = bs_out + (size_t) n * f;
    int lo = bs_bpos[b], hi = bs_bpos[b + 1], nb = hi - lo;
    long double s = 0;
    for (int k = 0; k < nb; k++) {
      int smp = bs_bsam[lo + k];
      yb[k] = y[smp];
      ob[k] = log(bs_L[smp]);
      s += yb[k];
    }
    if (!((double) s >= 5)) continue;
    const egl_design_t *d = &bs_bdes[b];
    for (int j = 0; j < d->p; j++) bt[j] = R_NaN;
    for (int g = 0; g < ng; g++)
      apl[g] = egl_apl_from(d, yb, ob, cd * pow(2.0, bs_grid[g]), bt, wk);
    bs_phat[i] = cd * pow(2.0, dg_maxinterp(ng, bs_grid, apl, mw));
  }
  return NULL;
}


// glmFit(prior.count = 1e-4)'s coefficients: the fit to y + pc_i with
// offsets log(Lg_i + 2 pc_i), pc_i = 1e-4 Lg_i / mean(Lg), Lg_i =
// exp(off_i).
static void bs_prior_fit (
    const double *y, const double *off, const double *phis, double *yp,
    double *op, double *beta, double *mu, double *wk ) {
  int n = bs_n;
  long double s = 0;
  for (int i = 0; i < n; i++) { op[i] = exp(off[i]); s += op[i]; }
  double m = (double) (s / n);
  for (int i = 0; i < n; i++) {
    double pc = BS_PRIOR * op[i] / m;
    yp[i] = y[i] + pc;
    op[i] = log(op[i] + 2 * pc);
  }
  egl_fit_phis(bs_des, yp, op, phis, NULL, beta, mu, wk);
}


// The two GLM fits of each kept feature.
static void *bs_fit_worker (void *arg) {
  int ti = ((worker_t *) arg)->i, nt = ((worker_t *) arg)->n;
  int n = bs_n, D = bs_D, B = bs_B, K = bs_K, p = bs_p;
  double *buf  = bs_buf + (size_t) ti * bs_buf_sz;
  double *phis = buf;            // n
  double *off  = phis + n;       // n
  double *yp   = off + n;        // n
  double *op   = yp + n;         // n
  double *mt   = op + n;         // n
  double *beta = mt + n;         // p
  double *wk   = beta + p;
  for (int k = ti; k < K; k += nt) {
    int f = bs_kept[k];
    const double *y = bs_out + (size_t) n * f;
    for (int i = 0; i < n; i++) {
      phis[i] = bs_phat[f + (size_t) D * bs_batch[i]];
      off[i]  = log(bs_L[i]);
    }
    bs_prior_fit(y, off, phis, yp, op, beta, mt, wk);
    double a = 0;
    for (int b = 0; b < B; b++) a += beta[b] * ((double) (bs_bpos[b + 1] - bs_bpos[b]) / n);
    bs_alpha[f] = a;
    for (int i = 0; i < n; i++) off[i] = log(bs_L[i]) + a;
    egl_fit_phis(bs_des, y, off, phis, NULL, NULL, bs_mu + (size_t) n * f, wk);
    bs_prior_fit(y, off, phis, yp, op, beta, mt, wk);
    for (int b = 0; b < B; b++) {
      bs_ghat[f + (size_t) D * b]  = beta[b];
      bs_gstar[f + (size_t) D * b] = beta[b];
      bs_pstar[f + (size_t) D * b] = bs_phat[f + (size_t) D * b];
    }
  }
  return NULL;
}


// monte_carlo_int_NB(): tasks are (batch, kept feature).
static void *bs_shrink_worker (void *arg) {
  int ti = ((worker_t *) arg)->i, nt = ((worker_t *) arg)->n;
  int n = bs_n, D = bs_D, B = bs_B, K = bs_K;
  double *buf = bs_buf + (size_t) ti * bs_buf_sz;
  double *lw  = buf;                     // K
  double *lgy = lw + K;                  // n
  int    *idx = (int *) (lgy + n);       // K ints
  for (long t = ti; t < (long) B * K; t += nt) {
    int b = (int) (t / K), k = (int) (t % K), f = bs_kept[k];
    int lo = bs_bpos[b], hi = bs_bpos[b + 1];
    const double *x = bs_out + (size_t) n * f;
    for (int s = lo; s < hi; s++) lgy[s - lo] = sp_lgamma(x[bs_bsam[s]] + 1);

    // The other features (all, or a random subset of them).
    int m = 0;
    if (bs_nsub > 0) {
      rng_t r;
      rng_seed(&r, bs_seed, (uint64_t) b * D + f);
      for (int j = 0; j < K - 1; j++) idx[j] = j < k ? j : j + 1;
      for (int j = 0; j < bs_nsub; j++) {
        int c = j + (int) rng_below(&r, (uint64_t) (K - 1 - j));
        int tmp = idx[j]; idx[j] = idx[c]; idx[c] = tmp;
      }
      m = bs_nsub;
    }
    else for (int j = 0; j < K; j++) if (j != k) idx[m++] = j;

    double mx = R_NegInf;
    for (int j = 0; j < m; j++) {
      int g = bs_kept[idx[j]];
      double ph = bs_phat[g + (size_t) D * b];
      const double *mu = bs_mu + (size_t) n * g;
      long double l = 0;
      for (int s = lo; s < hi; s++) {
        int smp = bs_bsam[s];
        l += nb_logdens(x[smp], mu[smp], ph, lgy[s - lo]);
      }
      lw[j] = ISNAN((double) l) ? R_NegInf : (double) l;
      if (lw[j] > mx) mx = lw[j];
    }
    size_t i = f + (size_t) D * b;
    if (!R_FINITE(mx)) continue;       // every weight 0: unchanged, as sva
    long double sw = 0, sg = 0, sp = 0;
    for (int j = 0; j < m; j++) {
      int g = bs_kept[idx[j]];
      double w = exp(lw[j] - mx);
      sw += w;
      sg += w * bs_ghat[g + (size_t) D * b];
      sp += w * bs_phat[g + (size_t) D * b];
    }
    bs_gstar[i] = (double) (sg / sw);
    bs_pstar[i] = (double) (sp / sw);
  }
  return NULL;
}


// Each batch's means after the adjustment.
static void *bs_means_worker (void *arg) {
  int ti = ((worker_t *) arg)->i, nt = ((worker_t *) arg)->n;
  int n = bs_n, D = bs_D, B = bs_B;
  for (int f = ti; f < D; f += nt) {
    const double *y = bs_out + (size_t) n * f;
    for (int b = 0; b < B; b++) {
      int lo = bs_bpos[b], hi = bs_bpos[b + 1];
      long double m = 0;
      for (int k = lo; k < hi; k++) m += y[bs_bsam[k]];
      bs_mean1[f + (size_t) D * b] = (double) (m / (hi - lo));
    }
  }
  return NULL;
}



//======================================================
// R interface.
//
//   counts, margin   the table (whole numbers, checked in R).
//   batch            n: 0-based batch codes.
//   X                n x p: batch indicators, then covariates.
//   n_batches        B.
//   bdesigns         list of B designs, one per batch (its samples' rows,
//                    in order): cbind(1, covariates), or a column of ones.
//   bfull            B logicals: estimate genewise dispersions.
//   grid             the log2 grid of the genewise dispersions.
//   shrink, shrink_disp, n_sub (0: every other feature), seed.
//   details          also return mu_hat.
//======================================================
SEXP C_batch_combat_seq(
    SEXP sexp_counts, SEXP sexp_margin, SEXP sexp_batch, SEXP sexp_X,
    SEXP sexp_n_batches, SEXP sexp_bdesigns, SEXP sexp_bfull, SEXP sexp_grid,
    SEXP sexp_shrink, SEXP sexp_shrink_disp, SEXP sexp_n_sub, SEXP sexp_seed,
    SEXP sexp_details, SEXP sexp_n_threads ) {

  int n_thr = asInteger(sexp_n_threads);
  if (n_thr < 1) n_thr = 1;

  da_table_t tab;
  da_table_init(sexp_counts, sexp_margin, NORM_NONE, 0, n_thr, &tab);
  int n = tab.n, D = tab.D;
  int B = asInteger(sexp_n_batches);
  int p = INTEGER(getAttrib(sexp_X, R_DimSymbol))[1];
  int details = asLogical(sexp_details);
  int shrink_disp = asLogical(sexp_shrink_disp);

  bs_n = n; bs_D = D; bs_B = B; bs_p = p;
  bs_tab    = &tab;
  bs_batch  = INTEGER(sexp_batch);
  bs_shrink = asLogical(sexp_shrink);
  bs_nsub   = asInteger(sexp_n_sub);
  bs_seed   = (uint64_t) (int64_t) asInteger(sexp_seed);
  bs_grid   = REAL(sexp_grid);
  bs_ngrid  = LENGTH(sexp_grid);

  const char *nms[] = {
    "adjusted", "keep", "gamma_hat", "gamma_star", "delta_hat", "delta_star",
    "dispersion", "common", "status", "which", "means_before", "means_after",
    "overall", "mu_hat", "" };
  SEXP result = PROTECT(mkNamed(VECSXP, nms));
  SEXP s_out  = allocMatrix(REALSXP, n, D); SET_VECTOR_ELT(result, 0, s_out);
  SEXP s_keep = allocVector(LGLSXP, D);     SET_VECTOR_ELT(result, 1, s_keep);
  SEXP s_gh   = allocMatrix(REALSXP, D, B); SET_VECTOR_ELT(result, 2, s_gh);
  SEXP s_gs   = allocMatrix(REALSXP, D, B); SET_VECTOR_ELT(result, 3, s_gs);
  SEXP s_ph   = allocMatrix(REALSXP, D, B); SET_VECTOR_ELT(result, 4, s_ph);
  SEXP s_ps   = allocMatrix(REALSXP, D, B); SET_VECTOR_ELT(result, 5, s_ps);
  SEXP s_disp = allocVector(REALSXP, D);    SET_VECTOR_ELT(result, 6, s_disp);
  SEXP s_cd   = allocVector(REALSXP, B);    SET_VECTOR_ELT(result, 7, s_cd);
  SEXP s_wh   = allocVector(INTSXP, 1);     SET_VECTOR_ELT(result, 9, s_wh);
  SEXP s_m0   = allocMatrix(REALSXP, D, B); SET_VECTOR_ELT(result, 10, s_m0);
  SEXP s_m1   = allocMatrix(REALSXP, D, B); SET_VECTOR_ELT(result, 11, s_m1);
  SEXP s_ov   = allocVector(REALSXP, D);    SET_VECTOR_ELT(result, 12, s_ov);
  int status = 0;

  bs_out   = REAL(s_out);
  bs_keep  = LOGICAL(s_keep);
  bs_ghat  = REAL(s_gh); bs_gstar = REAL(s_gs);
  bs_phat  = REAL(s_ph); bs_pstar = REAL(s_ps);
  bs_common = REAL(s_cd);
  bs_mean0 = REAL(s_m0); bs_mean1 = REAL(s_m1); bs_overall = REAL(s_ov);
  INTEGER(s_wh)[0] = NA_INTEGER;
  for (size_t i = 0; i < (size_t) D * B; i++)
    bs_ghat[i] = bs_gstar[i] = bs_phat[i] = bs_pstar[i] = bs_mean1[i] = R_NaN;
  for (int f = 0; f < D; f++) REAL(s_disp)[f] = R_NaN;
  for (int b = 0; b < B; b++) bs_common[b] = R_NaN;

  // Samples by batch.
  int *bpos = (int *) R_alloc((size_t) B + 1, sizeof(int));
  int *bsam = (int *) R_alloc((size_t) n + 1, sizeof(int));
  memset(bpos, 0, ((size_t) B + 1) * sizeof(int));
  for (int s = 0; s < n; s++) bpos[bs_batch[s] + 1]++;
  for (int b = 0; b < B; b++) bpos[b + 1] += bpos[b];
  int *fill = (int *) R_alloc((size_t) B + 1, sizeof(int));
  memcpy(fill, bpos, ((size_t) B + 1) * sizeof(int));
  for (int s = 0; s < n; s++) bsam[fill[bs_batch[s]]++] = s;
  bs_bpos = bpos;
  bs_bsam = bsam;

  int tasks = D < 100 ? 100 : D;
  int nt = threads_for(n_thr, (double) D * n * 4, 1e6);

  // 1. Counts; which features have counts in every batch.
  run_parallel(bs_read_worker, nt, tasks);
  int K = 0;
  for (int f = 0; f < D; f++) K += bs_keep[f];
  int *kept = (int *) R_alloc((size_t) K + 1, sizeof(int));
  K = 0;
  for (int f = 0; f < D; f++) if (bs_keep[f]) kept[K++] = f;
  bs_K = K;
  bs_kept = kept;
  if (K == 0) status = 1;

  // 2. Library sizes (colSums of the kept features).
  bs_L = (double *) R_alloc((size_t) n, sizeof(double));
  {
    long double ml = 0;
    for (int s = 0; s < n; s++) {
      long double t = 0;
      for (int k = 0; k < K; k++) t += bs_out[s + (size_t) n * kept[k]];
      bs_L[s] = (double) t;
      ml += bs_L[s];
    }
    bs_meanL = (double) (ml / n);
  }

  size_t wsz = egl_work_doubles(n, p);
  bs_buf_sz = 8 * (size_t) n + 4 * (size_t) bs_ngrid + (size_t) p + 2 * (size_t) K + wsz + 16;
  bs_buf    = (double *) R_alloc((size_t) n_thr * bs_buf_sz, sizeof(double));

  // 3. Dispersions per batch.
  bs_bdes  = (egl_design_t *) R_alloc((size_t) B, sizeof(egl_design_t));
  bs_bfull = LOGICAL(sexp_bfull);
  for (int b = 0; b < B && !status; b++) {
    SEXP Xb = VECTOR_ELT(sexp_bdesigns, b);
    int lo = bpos[b], nb = bpos[b + 1] - lo;
    int pb = INTEGER(getAttrib(Xb, R_DimSymbol))[1];
    egl_design_init(&bs_bdes[b], REAL(Xb), nb, pb);
    int Gb = 0;
    int *rows = (int *) R_alloc((size_t) K + 1, sizeof(int));
    for (int k = 0; k < K; k++) {
      long double t = 0;
      for (int j = 0; j < nb; j++) t += bs_out[bsam[lo + j] + (size_t) n * kept[k]];
      if ((double) t >= 5) rows[Gb++] = kept[k];
    }
    if (Gb == 0) { status = 2; INTEGER(s_wh)[0] = b + 1; break; }
    double *Yb = (double *) R_alloc((size_t) Gb * nb, sizeof(double));
    double *ob = (double *) R_alloc((size_t) nb, sizeof(double));
    for (int j = 0; j < nb; j++) {
      ob[j] = log(bs_L[bsam[lo + j]]);
      for (int g = 0; g < Gb; g++) Yb[g + (size_t) Gb * j] = bs_out[bsam[lo + j] + (size_t) n * rows[g]];
    }
    bs_common[b] = egl_common_disp(&bs_bdes[b], Gb, Yb, ob, n_thr);
  }

  if (!status) {
    long BK = (long) B * K;
    int dt = threads_for(n_thr, (double) BK * n * bs_ngrid * 20, 1e6);
    run_parallel(bs_disp_worker, dt, BK < 100 ? 100 : (int) (BK > INT_MAX ? INT_MAX : BK));

    // 4. The GLM fits.
    egl_design_t des;
    egl_design_init(&des, REAL(sexp_X), n, p);
    bs_des   = &des;
    bs_alpha = (double *) R_alloc((size_t) D + 1, sizeof(double));
    bs_mu    = (double *) R_alloc((size_t) n * D + 1, sizeof(double));
    int ft = threads_for(n_thr, (double) K * n * (p + 4) * 60, 1e6);
    run_parallel(bs_fit_worker, ft, K < 100 ? 100 : K);

    // 5. Shrinkage.
    if (bs_shrink && bs_nsub > K - 1) { status = 3; bs_shrink = 0; }
    if (bs_shrink) {
      int st = threads_for(n_thr, (double) BK * K * n / B * 30, 1e6);
      run_parallel(bs_shrink_worker, st, BK < 100 ? 100 : (int) (BK > INT_MAX ? INT_MAX : BK));
    }
    if (!shrink_disp)
      for (int k = 0; k < K; k++)
        for (int b = 0; b < B; b++)
          bs_pstar[kept[k] + (size_t) D * b] = bs_phat[kept[k] + (size_t) D * b];

    // 6. The batch-free distribution and quantile matching.
    if (status) K = 0;
    double *disp = REAL(s_disp);
    for (int k = 0; k < K; k++) {
      int f = kept[k];
      long double s = 0;
      for (int b = 0; b < B; b++) s += bs_pstar[f + (size_t) D * b];
      double phs = (double) (s / B);
      disp[f] = phs;
      double *y = bs_out + (size_t) n * f;
      const double *mu = bs_mu + (size_t) n * f;
      for (int i = 0; i < n; i++) {
        if (y[i] <= 1) continue;
        int b = bs_batch[i];
        double tp = pnbinom_mu(y[i] - 1, 1 / bs_phat[f + (size_t) D * b], mu[i], 1, 0);
        if (fabs(tp - 1) < 1e-4) continue;
        double ms = exp(log(mu[i]) - bs_gstar[f + (size_t) D * b]);
        y[i] = 1 + qnbinom_mu(tp, 1 / phs, ms, 1, 0);
      }
    }
    run_parallel(bs_means_worker, nt, tasks);

    if (details) {
      SEXP s_mu = allocMatrix(REALSXP, n, D);
      SET_VECTOR_ELT(result, 13, s_mu);
      double *m = REAL(s_mu);
      for (size_t i = 0; i < (size_t) n * D; i++) m[i] = R_NaN;
      for (int k = 0; k < K; k++)
        memcpy(m + (size_t) n * kept[k], bs_mu + (size_t) n * kept[k], (size_t) n * sizeof(double));
    }
  }

  SET_VECTOR_ELT(result, 8, ScalarInteger(status));
  UNPROTECT(1);
  return result;
}


//======================================================
// For tests: glmFit(prior.count = 1e-4) of each row of Y
// (G x n) on X with dispersions phi (G x n) and offsets
// off (n): list(coefficients (G x p, prior counts),
// fitted (G x n, without)).
//======================================================
SEXP C_combat_seq_glm (SEXP sexp_Y, SEXP sexp_X, SEXP sexp_phi, SEXP sexp_off) {
  int G = INTEGER(getAttrib(sexp_Y, R_DimSymbol))[0];
  int n = INTEGER(getAttrib(sexp_Y, R_DimSymbol))[1];
  int p = INTEGER(getAttrib(sexp_X, R_DimSymbol))[1];
  egl_design_t des;
  egl_design_init(&des, REAL(sexp_X), n, p);
  bs_des = &des;
  bs_n   = n;
  double *wk = (double *) R_alloc(egl_work_doubles(n, p) + 8 * (size_t) n + p, sizeof(double));
  double *y = wk + egl_work_doubles(n, p), *ph = y + n, *yp = ph + n, *op = yp + n, *mt = op + n, *b = mt + n;
  SEXP co = PROTECT(allocMatrix(REALSXP, G, p));
  SEXP fi = PROTECT(allocMatrix(REALSXP, G, n));
  for (int g = 0; g < G; g++) {
    for (int i = 0; i < n; i++) {
      y[i]  = REAL(sexp_Y)[g + (size_t) G * i];
      ph[i] = REAL(sexp_phi)[g + (size_t) G * i];
    }
    egl_fit_phis(&des, y, REAL(sexp_off), ph, NULL, NULL, mt, wk);
    for (int i = 0; i < n; i++) REAL(fi)[g + (size_t) G * i] = mt[i];
    bs_prior_fit(y, REAL(sexp_off), ph, yp, op, b, mt, wk);
    for (int j = 0; j < p; j++) REAL(co)[g + (size_t) G * j] = b[j];
  }
  SEXP res = PROTECT(allocVector(VECSXP, 2));
  SET_VECTOR_ELT(res, 0, co);
  SET_VECTOR_ELT(res, 1, fi);
  UNPROTECT(3);
  return res;
}
