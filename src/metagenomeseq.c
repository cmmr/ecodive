// metagenomeseq() and metagenomeseq_zig(): metagenomeSeq's zero-inflated
// log-normal model (fitFeatureModel(), fitZeroLogNormal()) and
// zero-inflated Gaussian mixture model (fitZig()).
//
// C port of fitFeatureModel(), fitZeroLogNormal() (calcPosComponent(),
// calcZeroComponent(), calcShrinkParameters(), calcZeroAdjustment(),
// calcStandardError()) and fitZig() (.do_fitZig(), doCountMStep(),
// doZeroMStep(), doEStep(), getPi(), getCountDensity(),
// getNegativeLogLikelihoods(), getEpsilon(), isItStillActive(),
// calculateEffectiveSamples()) from metagenomeSeq 1.56.0; restructured for
// ecodive (the limma, glmnet, density() and glm.fit() steps they call
// rewritten from documentation and outputs), see plans/metagenomeseq.md.
// The differences from metagenomeSeq are listed in ?metagenomeseq,
// "Differences from metagenomeSeq".
//
// metagenomeSeq's notice:
//
//   metagenomeSeq: Copyright (c) Joseph Nathaniel Paulson, Nathan D. Olson,
//   Domenick J. Braccia, Justin Wagner, Hisham Talukder, Mihai Pop and
//   Hector Corrada Bravo (the authors named in metagenomeSeq's DESCRIPTION,
//   which has no other copyright line). Licensed under the Artistic License
//   2.0, below.
//
//   This file is a modified version of that code (Artistic License 2.0,
//   section 4), distributed as part of the package ecodive, which is not
//   metagenomeSeq and doesn't prevent metagenomeSeq from being installed.
//   How it differs: written in C, each feature fitted on its own in
//   threads, the steps across features in a fixed order; the GPL steps
//   (limma, glmnet, density(), glm.fit()) reimplemented as described below;
//   every feature reported, with the special cases flagged. The
//   user-visible differences are listed in ?metagenomeseq ("Differences
//   from metagenomeSeq"). ecodive's own parts are Copyright (c) 2026
//   ecodive authors, under the MIT License
//   (https://opensource.org/license/mit).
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
// The steps metagenomeSeq delegates to GPL code were written clean room,
// from documentation and outputs (limma 3.58.1 and 4.0.0, glmnet 5.2,
// R 4.3.3):
//
//   lmFit() with 0/1 weights: least squares over the positive samples,
//     aliased coefficients NA (dqrdc2's pivoting, tol 1e-7), df the
//     positive samples minus the rank. calcPosComponent()'s residuals are
//     NA wherever a coefficient is, so an aliased fit has s2 = 0.
//   glmnet(alpha = 0) of the positive values on c(1, x): its own intercept,
//     the constant column 0, and for the group column x, the closed form
//     b = Sxy / (Sxx (1 + lambda / sd(y))) (sd with divisor n): the ridge
//     term of the standardized x, on y scaled by its sd. Equal to glmnet
//     to 1e-15.
//   glmnet(family = "binomial", alpha = 0, penalty.factor = c(1, 1, 0)):
//     the penalty factors are rescaled to sum to the number of columns (3),
//     so the group column's ridge term is 1.5 lambda / 2 (b sd(x))^2 on
//     the mean log likelihood, the scaling column unpenalized; solved here
//     to convergence by Newton's method (glmnet stops at its threshold,
//     about 1e-4 away).
//   density(): the mode of R's default Gaussian kernel estimate on its 512
//     point grid from min - 3 bw to max + 3 bw, bw = bw.nrd0(), non-finite
//     values left out; evaluated exactly here (R bins the data), so only
//     near-ties could pick another grid point. It is reported only: it
//     enters no result (the excluded features it is given to are refitted
//     by the fallback).
//   glm.fit(family = binomial()): R's IRLS, m3_glm() in maaslin3.c.
//   squeezeVar(), eBayes(): as limma 4 (ebayes.c): the original
//     fitFDist() when every df is equal (fitZig's eBayes(legacy = TRUE),
//     the fallback, the zero part), else fitFDistUnequalDF1() (the
//     positive part's variances, whose df are the positive samples minus
//     2). limma 3.58 and earlier used fitFDist() for both.
//
// Every per-feature step runs in worker threads, each feature on its own;
// the steps across features (the density modes, squeezeVar(), the ridge
// scales, the EM's zero model) run on the main thread in feature order,
// so results are identical for any number of threads.

#include "ecodive.h"
#include <Rmath.h>
#include <limits.h>  // INT_MAX


//======================================================
// The raw table by feature, over the samples in use.
//======================================================
typedef struct {
  int     n, D;
  int    *fpos;     // feature f's values: fval[fpos[f] .. fpos[f + 1] - 1],
  int    *fsam;     //   of the samples fsam[...] (0-based, among those in use)
  double *fval;
} mgs_tab_t;

static void mgs_tab_init (const ecomatrix_t *em, const int *use, mgs_tab_t *t) {

  int ns = em->n_samples, D = em->n_otus, nnz = em->nnz;
  int *map = (int *) R_alloc((size_t) ns + 1, sizeof(int));
  int n = 0;
  for (int s = 0; s < ns; s++) map[s] = (!use || use[s]) ? n++ : -1;

  int    *fpos = (int *)    R_alloc((size_t) D + 1,   sizeof(int));
  int    *fsam = (int *)    R_alloc((size_t) nnz + 1, sizeof(int));
  double *fval = (double *) R_alloc((size_t) nnz + 1, sizeof(double));
  int    *fill = (int *)    R_alloc((size_t) D + 1,   sizeof(int));

  memset(fpos, 0, ((size_t) D + 1) * sizeof(int));
  for (int s = 0; s < ns; s++) {
    if (map[s] < 0) continue;
    for (int e = em->pos_vec[s]; e < em->pos_vec[s + 1]; e++)
      if (em->val_vec[e] != 0) fpos[em->otu_vec[e] + 1]++;
  }
  for (int f = 0; f < D; f++) fpos[f + 1] += fpos[f];
  memcpy(fill, fpos, ((size_t) D + 1) * sizeof(int));
  for (int s = 0; s < ns; s++) {
    if (map[s] < 0) continue;
    for (int e = em->pos_vec[s]; e < em->pos_vec[s + 1]; e++) {
      if (em->val_vec[e] == 0) continue;
      int d = fill[em->otu_vec[e]]++;
      fsam[d] = map[s];
      fval[d] = em->val_vec[e];
    }
  }

  t->n = n; t->D = D; t->fpos = fpos; t->fsam = fsam; t->fval = fval;
}

// Feature f's raw values in every sample in use.
static void mgs_column (const mgs_tab_t *t, int f, double *y) {
  memset(y, 0, (size_t) t->n * sizeof(double));
  for (int e = t->fpos[f]; e < t->fpos[f + 1]; e++) y[t->fsam[e]] = t->fval[e];
}



//======================================================
// Small helpers.
//======================================================
static int cmp_dbl (const void *a, const void *b) {
  double x = *(const double *) a, y = *(const double *) b;
  return (x > y) - (x < y);
}

// R's median() of n values (sorted in place).
static double mgs_median (double *v, int n) {
  qsort(v, (size_t) n, sizeof(double), cmp_dbl);
  return n % 2 ? v[n / 2] : (v[n / 2 - 1] + v[n / 2]) / 2;
}

// R's mean(): a long double sum, refined.
static double mgs_mean (const double *v, int n) {
  long double s = 0;
  for (int i = 0; i < n; i++) s += v[i];
  s /= n;
  if (R_FINITE((double) s)) {
    long double t = 0;
    for (int i = 0; i < n; i++) t += v[i] - s;
    s += t / n;
  }
  return (double) s;
}

// R's var() (divisor n - 1) of the non-NaN values among n; NaN for fewer
// than two.
static double mgs_var (const double *v, int n) {
  long double s = 0;
  int m = 0;
  for (int i = 0; i < n; i++) if (!ISNAN(v[i])) { s += v[i]; m++; }
  if (m < 2) return R_NaN;
  long double mu = s / m, ss = 0;
  for (int i = 0; i < n; i++) if (!ISNAN(v[i])) { long double d = v[i] - mu; ss += d * d; }
  return (double) (ss / (m - 1));
}

// Type 7 quantile of sorted s (m values).
static double mgs_q7 (const double *s, int m, double p) {
  double h = (m - 1) * p;
  int    j = (int) floor(h);
  double g = h - j;
  if (j + 1 >= m) return s[m - 1];
  return g == 0 ? s[j] : (1 - g) * s[j] + g * s[j + 1];
}



//======================================================
// The mode of density(x, na.rm = TRUE): the grid point of
// R's 512-point grid where the Gaussian kernel estimate
// with bandwidth bw.nrd0() is highest (the first of
// equals). Non-finite values are left out; NaN with
// fewer than two values left. bw is returned too.
//======================================================
static double mgs_density_mode (const double *x, int n, double *bw_out) {

  double *v = (double *) R_alloc((size_t) n + 1, sizeof(double));
  int m = 0;
  for (int i = 0; i < n; i++) if (R_FINITE(x[i])) v[m++] = x[i];
  *bw_out = R_NaN;
  if (m < 2) return R_NaN;

  // bw.nrd0(): 0.9 min(sd, IQR / 1.34) m^-1/5; when that minimum is 0,
  // the sd, else |first value|, else 1.
  double first = v[0];
  double hi = sqrt(mgs_var(v, m));
  qsort(v, (size_t) m, sizeof(double), cmp_dbl);
  double iqr = mgs_q7(v, m, 0.75) - mgs_q7(v, m, 0.25);
  double lo  = fmin(hi, iqr / 1.34);
  if (!(lo > 0)) lo = hi;
  if (!(lo > 0)) lo = fabs(first);
  if (!(lo > 0)) lo = 1;
  double bw = 0.9 * lo * pow((double) m, -0.2);
  *bw_out = bw;

  double from = v[0] - 3 * bw, to = v[m - 1] + 3 * bw;
  double by   = (to - from) / 511;
  double best = -1, mode = R_NaN;
  for (int k = 0; k < 512; k++) {
    double g = k == 511 ? to : from + k * by;
    long double d = 0;
    for (int i = 0; i < m; i++) {
      double u = (g - v[i]) / bw;
      if (fabs(u) < 40) d += exp(-0.5 * u * u);
    }
    if ((double) d > best) { best = (double) d; mode = g; }
  }
  return mode;
}



//======================================================
// limma 4's squeezeVar(): fitFDist() when every finite
// df is the same, else fitFDistUnequalDF1().
//======================================================
static int mgs_squeeze (
    int G, const double *var, const double *df, double *var_post,
    double *var_prior, double *df_prior ) {
  int method = EB_FIT_LEGACY;
  double d1 = R_NaN;
  for (int g = 0; g < G; g++) {
    if (!R_FINITE(df[g])) continue;
    if (ISNAN(d1)) d1 = df[g];
    else if (df[g] != d1) { method = EB_FIT_UNEQUAL_DF1; break; }
  }
  return eb_squeeze_var(G, var, df, NULL, method, var_post, var_prior, df_prior);
}



//======================================================
// Solves the p x p system A x = b (A symmetric positive
// definite, overwritten) by Cholesky; 1 on failure.
//======================================================
static int mgs_chol_solve (double *A, int p, double *b) {
  for (int j = 0; j < p; j++) {
    double d = A[j + p * j];
    for (int k = 0; k < j; k++) d -= A[j + p * k] * A[j + p * k];
    if (!(d > 0)) return 1;
    d = sqrt(d);
    A[j + p * j] = d;
    for (int i = j + 1; i < p; i++) {
      double s = A[i + p * j];
      for (int k = 0; k < j; k++) s -= A[i + p * k] * A[j + p * k];
      A[i + p * j] = s / d;
    }
  }
  for (int i = 0; i < p; i++) {
    double s = b[i];
    for (int k = 0; k < i; k++) s -= A[i + p * k] * b[k];
    b[i] = s / A[i + p * i];
  }
  for (int i = p - 1; i >= 0; i--) {
    double s = b[i];
    for (int k = i + 1; k < p; k++) s -= A[k + p * i] * b[k];
    b[i] = s / A[i + p * i];
  }
  return 0;
}



//======================================================
// metagenomeseq(): fitFeatureModel()'s shared state.
// Designs: M (n x 3) = [1, x, log(nf / median(nf))],
// the positive part's c(1, x).
//======================================================
#define FFM_MAX_NEWTON 100

typedef struct {
  const mgs_tab_t *tab;
  const double *div;        // n: nf / median(nf) (MRcounts(sl = median))
  const double *M;          // n x 3
  int    shrink_zero;
  int    stage;             // 1: fits; 2: ridges, adjustment, se; 3: fallback
  // Per thread scratch.
  double *buf; size_t buf_sz;
  double *mem; size_t mem_sz;
  int    *imem;
  const flm_t *full;        // stage 3: the QR of M
  // Cross-feature values for stage 2.
  const int *exclude, *zero_exclude, *fallback;
  const double *v_post;     // positive variances after squeezeVar (or s2)
  int    shrink_pos;
  double tau_pos, lambda_zero;
  // Results (D rows).
  double *fitln;            // D x 4: b0, b1, s2, df
  double *fitzero;          // D x 5: beta0, beta1, beta2, s2, df
  double *log_fc, *adj, *se, *mean_log;
  int    *n_pos;            // D x 2: positive samples in group 0, 1
  int    *glm_warn;         // D: glm.fit's warnings (1 not converged, 2 fitted 0/1)
  double *fb;               // D x 4: fallback coefficient x, its unscaled SD, s2, df
} ffm_t;

static ffm_t FFM;

#define FFM_BUF(n) (12 * (size_t) (n) + 64)


static void *ffm_worker (void *arg) {

  int ti = ((worker_t *) arg)->i, nt = ((worker_t *) arg)->n;
  const ffm_t *s = &FFM;
  int n = s->tab->n, D = s->tab->D;
  const double *M = s->M, *x = M + n, *scl = M + 2 * (size_t) n;

  double *y   = s->buf + (size_t) ti * s->buf_sz;
  double *yl  = y   + n;
  double *pz  = yl  + n;
  double *qty = pz  + n;
  double *p1  = qty + n;
  double *p0  = p1  + n;
  double *pp  = p0  + n;
  double *Mp  = pp  + n;          // n x 2: the positive design
  double *small = Mp + 2 * (size_t) n;   // 64
  int    *rows  = s->imem + (size_t) ti * ((size_t) n + 12);
  int    *piv   = rows + n;

  double *mem = s->mem + (size_t) ti * s->mem_sz;
  flm_t pq;
  flm_init(&pq, mem, piv, n, 2, 0);
  mem += flm_doubles(n, 2, 0);

  glm_work_t gw;
  gw.xw  = mem; mem += (size_t) n * 3;
  gw.zw  = mem; mem += n;
  gw.qty = mem; mem += n;
  gw.eta = mem; mem += 3 * (size_t) n;
  gw.mu  = mem; mem += 3 * (size_t) n;
  gw.b   = mem; mem += 3;
  flm_init(&gw.q, mem, piv + 2, n, 3, 0);
  mem += flm_doubles(n, 3, 0);

  flm_t iq, lq;                   // the information matrices' QRs
  flm_init(&iq, mem, piv + 5, 3, 3, 0);
  mem += flm_doubles(3, 3, 0);
  flm_init(&lq, mem, piv + 8, 2, 2, 0);
  mem += flm_doubles(2, 2, 0);

  for (int i = 0; i < n; i++) { Mp[i] = 1; Mp[i + n] = x[i]; }

  for (int f = ti; f < D; f += nt) {

    mgs_column(s->tab, f, y);
    int npos = 0, c0 = 0, c1 = 0;
    long double ml = 0;
    for (int i = 0; i < n; i++) {
      y[i] = y[i] / s->div[i];            // MRcounts(norm = TRUE, sl = median(nf))
      pz[i] = y[i] > 0 ? 1 : 0;
      if (y[i] > 0) {
        rows[npos] = i;
        yl[npos]   = log(y[i]);
        ml += yl[npos];
        npos++;
        if (x[i] == 0) c0++; else c1++;
      }
    }

    double *fl = s->fitln, *fz = s->fitzero;
    size_t f0 = f, f1 = f + (size_t) D, f2 = f + 2 * (size_t) D, f3 = f + 3 * (size_t) D;

    if (s->stage == 1) {

      s->n_pos[f]     = c0;
      s->n_pos[f + D] = c1;
      s->mean_log[f]  = npos ? (double) (ml / npos) : R_NaN;

      //--------------------------------------------------
      // calcPosComponent(): least squares of the log
      // positive values on c(1, x).
      //--------------------------------------------------
      double b[2] = { R_NaN, R_NaN }, rss, df = 0, s2;
      if (npos > 0) {
        flm_decompose(&pq, Mp, n, rows, npos, 2, 1e-7);
        flm_fit(&pq, yl, qty, b, &rss);
        df = npos - pq.rank;
      }
      long double ss = 0;
      if (!ISNAN(b[0]) && !ISNAN(b[1]))
        for (int k = 0; k < npos; k++) {
          double r = yl[k] - (b[0] + b[1] * x[rows[k]]);
          ss += (long double) r * r;
        }
      s2 = (double) ss / df;
      fl[f0] = b[0]; fl[f1] = b[1]; fl[f2] = s2; fl[f3] = df;

      //--------------------------------------------------
      // calcZeroComponent(): logistic regression of
      // presence on M.
      //--------------------------------------------------
      double beta[3], gse[3];
      s->glm_warn[f] = m3_glm(M, n, 3, pz, 0, &gw, beta, gse);
      double dfz = n - gw.q.rank, s2z = R_NaN;
      if (!ISNAN(beta[0]) && !ISNAN(beta[1]) && !ISNAN(beta[2])) {
        long double sz = 0;
        for (int i = 0; i < n; i++) {
          double e = 0;
          e += M[i] * beta[0]; e += x[i] * beta[1]; e += scl[i] * beta[2];
          double mc = exp(e), r = pz[i] - mc / (1 + mc);
          sz += (long double) r * r;
        }
        s2z = (double) sz / dfz;
      }
      fz[f0] = beta[0]; fz[f1] = beta[1]; fz[f2] = beta[2];
      fz[f3] = s2z;     fz[f + 4 * (size_t) D] = dfz;
      continue;
    }

    if (s->stage == 3) {
      //--------------------------------------------------
      // The fallback: least squares of log(m + 1) on M.
      //--------------------------------------------------
      if (!s->fallback[f]) continue;
      for (int i = 0; i < n; i++) yl[i] = log(y[i] + 1);
      flm_t qq = *s->full;
      qq.work  = small;
      double cf[3], rss;
      flm_fit(&qq, yl, qty, cf, &rss);
      double dfr = n - qq.rank, sdu = R_NaN;
      for (int k = 0; k < qq.rank; k++) {
        if (qq.pivot[k] != 1) continue;
        long double v = 0;
        for (int m = k; m < qq.rank; m++) { double r = qq.rinv[k + 3 * (size_t) m]; v += (long double) r * r; }
        sdu = sqrt((double) v);
      }
      s->fb[f0] = cf[1]; s->fb[f1] = sdu;
      s->fb[f2] = dfr > 0 ? rss / dfr : R_NaN; s->fb[f3] = dfr;
      continue;
    }

    //----------------------------------------------------
    // Stage 2.
    //----------------------------------------------------
    if (s->shrink_zero && (s->exclude[f] || s->zero_exclude[f]))
      fz[f0] = fz[f1] = fz[f2] = R_NaN;    // zeroRidge's NA rows

    if (s->exclude[f]) {
      // No ridge (NA coefficients with shrink_pos), adjustment NA, but 0
      // for zeroExclude features, whose se is sqrt(s2): with shrink_pos
      // FALSE they keep their least squares fold change.
      if (s->shrink_pos) fl[f0] = fl[f1] = R_NaN;
      fl[f2] = s->v_post[f];
      int z0 = s->zero_exclude[f];
      s->adj[f]    = z0 ? 0 : R_NaN;
      s->log_fc[f] = fl[f1] + s->adj[f];
      s->se[f]     = z0 ? sqrt(fl[f2]) : R_NaN;
      continue;
    }

    double sv = s->v_post[f];
    fl[f2] = sv;

    // The positive part's ridge regression (glmnet, alpha = 0).
    if (s->shrink_pos) {
      long double sy = 0, sx = 0;
      for (int k = 0; k < npos; k++) { sy += yl[k]; sx += x[rows[k]]; }
      double my = (double) (sy / npos), mx = (double) (sx / npos);
      long double sxx = 0, sxy = 0, syy = 0;
      for (int k = 0; k < npos; k++) {
        double dx = x[rows[k]] - mx, dy = yl[k] - my;
        sxx += (long double) dx * dx; sxy += (long double) dx * dy; syy += (long double) dy * dy;
      }
      double sdy = sqrt((double) (syy / npos));
      double lam = sv / (npos * s->tau_pos);
      double b1  = sdy > 0 ? (double) (sxy / (sxx * (1 + lam / sdy))) : 0;
      fl[f0] = my - b1 * mx;
      fl[f1] = b1;
    }

    double beta[3] = { fz[f0], fz[f1], fz[f2] };
    if (s->shrink_zero && s->zero_exclude[f]) beta[0] = beta[1] = beta[2] = 0;   // unused

    // The zero part's ridge (glmnet, binomial), on all but zeroExclude.
    if (s->shrink_zero && !s->zero_exclude[f]) {
      long double mx = 0;
      for (int i = 0; i < n; i++) mx += x[i];
      double mxd = (double) (mx / n);
      long double vx = 0;
      for (int i = 0; i < n; i++) vx += (long double) (x[i] - mxd) * (x[i] - mxd);
      double k = 1.5 * s->lambda_zero * (double) (vx / n);
      double g[3], H[9];
      for (int it = 0; it < FFM_MAX_NEWTON; it++) {
        for (int a = 0; a < 3; a++) { g[a] = 0; for (int c = 0; c < 3; c++) H[a + 3 * c] = 0; }
        for (int i = 0; i < n; i++) {
          double zi[3] = { 1, x[i], scl[i] };
          double e  = beta[0] + beta[1] * x[i] + beta[2] * scl[i];
          double pr = 1 / (1 + exp(-e)), w = pr * (1 - pr);
          for (int a = 0; a < 3; a++) {
            g[a] += (pz[i] - pr) * zi[a];
            for (int c = 0; c < 3; c++) H[a + 3 * c] += w * zi[a] * zi[c];
          }
        }
        for (int a = 0; a < 3; a++) { g[a] /= n; for (int c = 0; c < 3; c++) H[a + 3 * c] /= n; }
        g[1] -= k * beta[1];
        H[4] += k;
        if (mgs_chol_solve(H, 3, g)) break;   // # nocov
        double step = 0;
        for (int a = 0; a < 3; a++) { beta[a] += g[a]; step = fmax(step, fabs(g[a])); }
        if (step < 1e-12) break;
      }
      fz[f0] = beta[0]; fz[f1] = beta[1]; fz[f2] = beta[2];
    }

    // calcZeroAdjustment(): log(mean p1 / mean p0).
    for (int i = 0; i < n; i++) {
      double t0 = 0, t1 = 0, t = 0;
      t1 += beta[0]; t1 += beta[1];     t1 += scl[i] * beta[2];
      t0 += beta[0]; t0 += 0 * beta[1]; t0 += scl[i] * beta[2];
      t  += beta[0]; t  += x[i] * beta[1]; t += scl[i] * beta[2];
      p1[i] = exp(t1) / (1 + exp(t1));
      p0[i] = exp(t0) / (1 + exp(t0));
      pp[i] = exp(t)  / (1 + exp(t));
    }
    double adj = s->zero_exclude[f] ? 0 : log(mgs_mean(p1, n) / mgs_mean(p0, n));
    s->adj[f]    = adj;
    s->log_fc[f] = fl[f1] + adj;

    // calcStandardError() (after Mills): the delta method's variance.
    if (s->zero_exclude[f]) { s->se[f] = sqrt(sv); continue; }

    double b0 = fl[f0];
    double mu0 = exp(b0 + 0 * fl[f1] + 0.5 * sv);
    long double s_q1 = 0, s_p1 = 0, s_q0 = 0, s_p0 = 0, s_m1 = 0, s_m0 = 0;
    // R's mean() of each product (refinement left out: these are sums of
    // n positive terms).
    for (int i = 0; i < n; i++) {
      double q1 = p1[i] * (1 - p1[i]) * mu0, q0 = p0[i] * (1 - p0[i]) * mu0;
      s_q1 += q1; s_q0 += q0;
      s_p1 += p1[i] * mu0; s_p0 += p0[i] * mu0;
      s_m1 += scl[i] * p1[i] * (1 - p1[i]) * mu0;
      s_m0 += scl[i] * p0[i] * (1 - p0[i]) * mu0;
    }
    double mq1 = (double) (s_q1 / n), mq0 = (double) (s_q0 / n);
    double mp1 = (double) (s_p1 / n), mp0 = (double) (s_p0 / n);
    double mm1 = (double) (s_m1 / n), mm0 = (double) (s_m0 / n);
    double gz[3] = { mq1 / mp1 - mq0 / mp0, mq1 / mp1, mm1 / mp1 - mm0 / mp0 };

    // The information of the zero part, M' diag(p (1 - p)) M, and of the
    // positive part, M+' diag(p) M+; qr.solve() refuses a singular one
    // (rank below 3 or 2 at tol 1e-7): se NA.
    double Iz[9], In[4];
    for (int a = 0; a < 3; a++) for (int c = 0; c < 3; c++) {
      long double v = 0;
      for (int i = 0; i < n; i++) v += (long double) M[i + (size_t) n * a] * pp[i] * (1 - pp[i]) * M[i + (size_t) n * c];
      Iz[a + 3 * c] = (double) v;
    }
    for (int a = 0; a < 2; a++) for (int c = 0; c < 2; c++) {
      long double v = 0;
      for (int i = 0; i < n; i++) v += (long double) M[i + (size_t) n * a] * pp[i] * M[i + (size_t) n * c];
      In[a + 2 * c] = (double) v;
    }

    double var = R_NaN;
    flm_decompose(&iq, Iz, 3, NULL, 3, 3, 1e-7);
    if (iq.rank == 3) {
      // gz' Iz^-1 gz, column by column of Iz^-1 (qr.solve()).
      double e[3], col[3], qt[3];
      long double v = 0;
      for (int c = 0; c < 3; c++) {
        double rs;
        e[0] = e[1] = e[2] = 0; e[c] = 1;
        flm_fit(&iq, e, qt, col, &rs);
        v += (long double) gz[c] * (col[0] * gz[0] + col[1] * gz[1] + col[2] * gz[2]);
      }
      // The positive part's (2, 2) element of In^-1, times s2 (the
      // gradient's 1); the third block's gradient is 0.
      double e2[2] = { 0, 1 }, c2[2], q2[2], rs;
      flm_decompose(&lq, In, 2, NULL, 2, 2, 1e-7);
      if (lq.rank == 2) {
        flm_fit(&lq, e2, q2, c2, &rs);
        var = (double) v + sv * c2[1];
      }
    }
    s->se[f] = sqrt(var);
  }

  return NULL;
}


static void ffm_run (ffm_t *s, int n_thr, int stage) {
  s->stage = stage;
  int n = s->tab->n, D = s->tab->D;
  int nt = threads_for(n_thr, (double) D * n * 40, 1e6);
  run_parallel(ffm_worker, nt, D < 100 ? 100 : D);
}



//======================================================
// metagenomeseq(): the whole of fitFeatureModel().
//
//   counts, margin  The table.
//   norm            A size-factor norm code (CSS by default).
//   use             Per sample, 1 to keep (contrast), 0 to
//                   drop before normalization.
//   x               Per kept sample, 1 treatment, 0 reference.
//   shrink_pos,     spos, szero.
//   shrink_zero
//   v_post          NULL, or the D positive variances to use
//                   in place of squeezeVar()'s (the tests).
//
// Returns list(log_fc, se, adj_factor, n_pos (D x 2),
// mean_log, exclude, zero_exclude, fallback, fitln (D x 4),
// fitzero (D x 5), smode_pos, smode_zero, tau_pos, tau_zero,
// df_prior, s2_prior, fb_df_prior, fb_s2_prior, flags,
// size_factors, norm_factors, quantile, glm_warn).
//======================================================
SEXP C_metagenomeseq(
    SEXP sexp_counts, SEXP sexp_margin, SEXP sexp_norm, SEXP sexp_use,
    SEXP sexp_x, SEXP sexp_shrink_pos, SEXP sexp_shrink_zero, SEXP sexp_v_post,
    SEXP sexp_n_threads ) {

  int norm   = asInteger(sexp_norm);
  int n_thr  = asInteger(sexp_n_threads);
  if (n_thr < 1) n_thr = 1;

  init_n_ptrs(10);
  ecomatrix_t *em = new_ecomatrix(sexp_counts, sexp_margin);
  int ns = em->n_samples, D = em->n_otus;
  const int *use = sexp_use == R_NilValue ? NULL : INTEGER(sexp_use);

  // Size factors (and CSS's normFactors) of the samples in use.
  double *sf = (double *) R_alloc((size_t) ns, sizeof(double));
  double *nf = (double *) R_alloc((size_t) ns, sizeof(double));
  double *ls = (double *) R_alloc((size_t) ns, sizeof(double));
  sf_info_t info;
  info.css_variant  = 0;
  info.quantile     = NA_REAL;
  info.reference    = -1;
  info.norm_factors = nf;
  info.lib_size     = ls;
  for (int s = 0; s < ns; s++) nf[s] = ls[s] = NA_REAL;
  sf_compute(em, norm, n_thr, use, sf, &info);

  mgs_tab_t tab;
  mgs_tab_init(em, use, &tab);
  free_all();
  int n = tab.n;

  // metagenomeSeq's normFactors: CSS's own, else the size factors.
  double *nfu = (double *) R_alloc((size_t) n, sizeof(double));
  for (int s = 0, k = 0; s < ns; s++)
    if (!use || use[s]) { nfu[k++] = norm == NORM_CSS ? nf[s] : sf[s]; }
  double *tmp = (double *) R_alloc((size_t) n, sizeof(double));
  memcpy(tmp, nfu, (size_t) n * sizeof(double));
  double med = mgs_median(tmp, n);

  double *M   = (double *) R_alloc(3 * (size_t) n, sizeof(double));
  double *div = (double *) R_alloc((size_t) n, sizeof(double));
  const double *xv = REAL(sexp_x);
  for (int i = 0; i < n; i++) {
    div[i] = nfu[i] / med;
    M[i] = 1;
    M[i + n] = xv[i];
    M[i + 2 * (size_t) n] = log(nfu[i] / med);
  }


  //--------------------------------------------------------
  // Results.
  //--------------------------------------------------------
  const char *nms[] = {
    "log_fc", "se", "adj_factor", "n_pos", "mean_log", "exclude",
    "zero_exclude", "fallback", "fitln", "fitzero", "smode_pos", "smode_zero",
    "tau_pos", "tau_zero", "df_prior", "s2_prior", "fb_df_prior", "fb_s2_prior",
    "flags", "size_factors", "norm_factors", "quantile", "glm_warn", "scaling", "" };
  SEXP result = PROTECT(mkNamed(VECSXP, nms));
  SEXP s_lfc = allocVector(REALSXP, D);    SET_VECTOR_ELT(result, 0, s_lfc);
  SEXP s_se  = allocVector(REALSXP, D);    SET_VECTOR_ELT(result, 1, s_se);
  SEXP s_adj = allocVector(REALSXP, D);    SET_VECTOR_ELT(result, 2, s_adj);
  SEXP s_np  = allocMatrix(INTSXP, D, 2);  SET_VECTOR_ELT(result, 3, s_np);
  SEXP s_ml  = allocVector(REALSXP, D);    SET_VECTOR_ELT(result, 4, s_ml);
  SEXP s_ex  = allocVector(LGLSXP, D);     SET_VECTOR_ELT(result, 5, s_ex);
  SEXP s_zx  = allocVector(LGLSXP, D);     SET_VECTOR_ELT(result, 6, s_zx);
  SEXP s_fb  = allocVector(LGLSXP, D);     SET_VECTOR_ELT(result, 7, s_fb);
  SEXP s_fl  = allocMatrix(REALSXP, D, 4); SET_VECTOR_ELT(result, 8, s_fl);
  SEXP s_fz  = allocMatrix(REALSXP, D, 5); SET_VECTOR_ELT(result, 9, s_fz);
  SEXP s_gw  = allocVector(INTSXP, D);     SET_VECTOR_ELT(result, 22, s_gw);

  ffm_t *s = &FFM;
  memset(s, 0, sizeof(ffm_t));
  s->tab = &tab; s->div = div; s->M = M;
  s->shrink_pos  = asLogical(sexp_shrink_pos);
  s->shrink_zero = asLogical(sexp_shrink_zero);
  s->fitln = REAL(s_fl); s->fitzero = REAL(s_fz);
  s->log_fc = REAL(s_lfc); s->adj = REAL(s_adj); s->se = REAL(s_se);
  s->mean_log = REAL(s_ml); s->n_pos = INTEGER(s_np); s->glm_warn = INTEGER(s_gw);
  s->buf_sz = FFM_BUF(n);
  s->mem_sz = flm_doubles(n, 2, 0) + flm_doubles(n, 3, 0) + flm_doubles(3, 3, 0) +
              flm_doubles(2, 2, 0) + 11 * (size_t) n + 3;
  s->buf  = (double *) R_alloc((size_t) n_thr * s->buf_sz, sizeof(double));
  s->mem  = (double *) R_alloc((size_t) n_thr * s->mem_sz, sizeof(double));
  s->imem = (int *)    R_alloc((size_t) n_thr * ((size_t) n + 12), sizeof(int));


  //--------------------------------------------------------
  // Stage 1: the positive and zero components.
  //--------------------------------------------------------
  ffm_run(s, n_thr, 1);

  double *fl = s->fitln, *fz = s->fitzero;
  int *ex = LOGICAL(s_ex), *zx = LOGICAL(s_zx), *fb = LOGICAL(s_fb);
  int n_ex = 0;
  for (int f = 0; f < D; f++) {
    int zeros2 = fl[f + 2 * (size_t) D] == 0;
    ex[f] = zeros2 || s->n_pos[f] <= 1 || s->n_pos[f + D] <= 1;
    zx[f] = s->n_pos[f] + s->n_pos[f + D] >= n - 3;
    n_ex += ex[f];
  }

  double bw;
  double smode = mgs_density_mode(fl + 2 * (size_t) D, D, &bw);
  for (int f = 0; f < D; f++) if (fl[f + 2 * (size_t) D] == 0) fl[f + 2 * (size_t) D] = smode;

  // calcShrinkParameters() on the positive part.
  int G = D - n_ex;
  double *v_post = (double *) R_alloc((size_t) D, sizeof(double));
  double tau_pos = R_NaN, d0 = R_NaN, s0 = R_NaN;
  int flags = 0;
  double *gv = (double *) R_alloc((size_t) D + 1, sizeof(double));
  double *gd = (double *) R_alloc((size_t) D + 1, sizeof(double));
  double *gp = (double *) R_alloc((size_t) D + 1, sizeof(double));
  for (int f = 0; f < D; f++) v_post[f] = fl[f + 2 * (size_t) D];
  if (s->shrink_pos) {
    int g = 0;
    for (int f = 0; f < D; f++) if (!ex[f]) {
      gv[g] = fl[f + 2 * (size_t) D]; gd[g] = fl[f + 3 * (size_t) D]; gp[g] = fl[f + (size_t) D]; g++;
    }
    for (int f = 0; f < D; f++) v_post[f] = smode;
    if (G > 0) {
      double *vp = (double *) R_alloc((size_t) G, sizeof(double));
      flags = mgs_squeeze(G, gv, gd, vp, &s0, &d0);
      for (int f = 0, k = 0; f < D; f++) if (!ex[f]) v_post[f] = vp[k++];
      tau_pos = mgs_var(gp, G);
    }
  }
  if (sexp_v_post != R_NilValue) {
    const double *vi = REAL(sexp_v_post);
    for (int f = 0; f < D; f++) v_post[f] = vi[f];
  }

  // The zero part's density mode (for the excluded features), and
  // calcShrinkParameters() on it with shrink_zero.
  double bwz;
  double smode_z = mgs_density_mode(fz + 3 * (size_t) D, D, &bwz);
  for (int f = 0; f < D; f++) if (ex[f]) fz[f + 3 * (size_t) D] = smode_z;
  double tau_zero = R_NaN, lambda_zero = R_NaN;
  if (s->shrink_zero) {
    int g = 0;
    for (int f = 0; f < D; f++) if (!ex[f]) { gv[g] = fz[f + 3 * (size_t) D]; gd[g] = fz[f + 4 * (size_t) D]; gp[g] = fz[f + (size_t) D]; g++; }
    if (G > 0) {
      double *vp = (double *) R_alloc((size_t) G, sizeof(double));
      double zs0, zd0;
      flags |= mgs_squeeze(G, gv, gd, vp, &zs0, &zd0);
      for (int f = 0; f < D; f++) fz[f + 3 * (size_t) D] = smode_z;
      for (int f = 0, k = 0; f < D; f++) if (!ex[f]) fz[f + 3 * (size_t) D] = vp[k++];
      tau_zero    = mgs_var(gp, G);
      lambda_zero = 1 / (n * tau_zero);
    }
  }


  //--------------------------------------------------------
  // Stage 2: ridges, adjustment factors, standard errors.
  //--------------------------------------------------------
  s->exclude = ex; s->zero_exclude = zx; s->v_post = v_post;
  s->tau_pos = tau_pos; s->lambda_zero = lambda_zero;
  ffm_run(s, n_thr, 2);


  //--------------------------------------------------------
  // Stage 3: the fallback for the features without a log
  // fold change (lmFit() of log(m + 1) on M, eBayes()).
  //--------------------------------------------------------
  int n_fb = 0;
  for (int f = 0; f < D; f++) { fb[f] = ISNAN(s->log_fc[f]); n_fb += fb[f]; }
  double fd0 = R_NaN, fs0 = R_NaN;
  if (n_fb > 0) {
    flm_t full;
    double *fmem  = (double *) R_alloc(flm_doubles(n, 3, 0), sizeof(double));
    int    *fimem = (int *)    R_alloc(4, sizeof(int));
    flm_init(&full, fmem, fimem, n, 3, 0);
    flm_decompose(&full, M, n, NULL, n, 3, 1e-7);
    s->full     = &full;
    s->fallback = fb;
    s->fb       = (double *) R_alloc(4 * (size_t) D, sizeof(double));
    ffm_run(s, n_thr, 3);
    int k = 0;
    for (int f = 0; f < D; f++) if (fb[f]) { gv[k] = s->fb[f + 2 * (size_t) D]; gd[k] = s->fb[f + 3 * (size_t) D]; k++; }
    double *vp = (double *) R_alloc((size_t) n_fb, sizeof(double));
    flags |= mgs_squeeze(n_fb, gv, gd, vp, &fs0, &fd0);
    k = 0;
    for (int f = 0; f < D; f++) if (fb[f]) {
      s->log_fc[f] = s->fb[f];
      s->se[f]     = sqrt(vp[k++]) * s->fb[f + (size_t) D];
    }
  }

  SET_VECTOR_ELT(result, 10, ScalarReal(smode));
  SET_VECTOR_ELT(result, 11, ScalarReal(smode_z));
  SET_VECTOR_ELT(result, 12, ScalarReal(tau_pos));
  SET_VECTOR_ELT(result, 13, ScalarReal(tau_zero));
  SET_VECTOR_ELT(result, 14, ScalarReal(d0));
  SET_VECTOR_ELT(result, 15, ScalarReal(s0));
  SET_VECTOR_ELT(result, 16, ScalarReal(fd0));
  SET_VECTOR_ELT(result, 17, ScalarReal(fs0));
  SET_VECTOR_ELT(result, 18, ScalarInteger(flags));

  SEXP s_sf = allocVector(REALSXP, n);  SET_VECTOR_ELT(result, 19, s_sf);
  SEXP s_nf = allocVector(REALSXP, n);  SET_VECTOR_ELT(result, 20, s_nf);
  SEXP s_sc = allocVector(REALSXP, n);  SET_VECTOR_ELT(result, 23, s_sc);
  for (int s2 = 0, k = 0; s2 < ns; s2++) if (!use || use[s2]) {
    REAL(s_sf)[k] = sf[s2];
    REAL(s_nf)[k] = nfu[k];
    REAL(s_sc)[k] = M[k + 2 * (size_t) n];
    k++;
  }
  SET_VECTOR_ELT(result, 21, ScalarReal(info.quantile));

  UNPROTECT(1);
  return result;
}



//======================================================
// metagenomeseq_zig(): fitZig()'s EM.
//======================================================
typedef struct {
  const mgs_tab_t *tab;
  const double *X;          // n x P count design
  int    P, df_modified, stage;   // stage 1: count M-step; 2: E-step
  const double *zres;       // n: the zero model's standardized residuals
  int    *active;           // D
  double *z;                // n x D (feature f: z + f n)
  double *coef, *sdu, *sigma, *df, *amean;   // D x P, D x P, D, D, D
  double *nll, *n_eff;      // D
  int    *n_pos_w;          // D: samples with 1 - z > 0
  double *buf; size_t buf_sz;
  double *mem; size_t mem_sz;
  int    *imem;
} zig_t;

static zig_t ZIG;

#define ZIG_BUF(n, P) (5 * (size_t) (n) + (size_t) (n) * (P) + 2 * (size_t) (P))


static void *zig_worker (void *arg) {

  int ti = ((worker_t *) arg)->i, nt = ((worker_t *) arg)->n;
  const zig_t *s = &ZIG;
  int n = s->tab->n, D = s->tab->D, P = s->P;
  const double *X = s->X;

  double *y   = s->buf + (size_t) ti * s->buf_sz;
  double *yw  = y   + n;
  double *qty = yw  + n;
  double *w   = qty + n;
  double *r   = w   + n;
  double *Xw  = r   + n;
  double *cf  = Xw  + (size_t) n * P;
  double *sd  = cf  + P;

  int *rows = s->imem + (size_t) ti * ((size_t) P + 1 + n);
  flm_t q;
  flm_init(&q, s->mem + (size_t) ti * s->mem_sz, rows + n, n, P, 0);

  for (int f = ti; f < D; f += nt) {

    mgs_column(s->tab, f, y);
    for (int i = 0; i < n; i++) y[i] = log2(y[i] + 1);
    double *z = s->z + (size_t) n * f;

    if (s->stage == 1) {
      if (!s->active[f]) continue;

      // lmFit(y, X, weights = 1 - z): weighted least squares, leaving out
      // samples whose weight is NaN (a feature whose fit had sigma 0, so
      // NaN residuals and z, as an all-zero one).
      long double am = 0, sw = 0;
      int n_obs = 0;
      for (int i = 0; i < n; i++) {
        am += y[i];
        w[i] = 1 - z[i];
        sw  += w[i];
        double rw = sqrt(w[i]);
        for (int j = 0; j < P; j++) Xw[i + (size_t) n * j] = X[i + (size_t) n * j] * rw;
        if (!ISNAN(w[i])) { rows[n_obs] = i; yw[n_obs++] = y[i] * rw; }
      }
      double rss = R_NaN;
      for (int j = 0; j < P; j++) cf[j] = sd[j] = R_NaN;
      int rank = 0;
      if (n_obs > 0) {
        flm_decompose(&q, Xw, n, n_obs == n ? NULL : rows, n_obs, P, 1e-7);
        flm_fit(&q, yw, qty, cf, &rss);
        rank = q.rank;
        for (int k = 0; k < q.rank; k++) {
          long double v = 0;
          for (int m = k; m < q.rank; m++) { double e = q.rinv[k + (size_t) P * m]; v += (long double) e * e; }
          sd[q.pivot[k]] = sqrt((double) v);
        }
      }
      double dfr = n_obs - rank;
      for (int j = 0; j < P; j++) {
        s->coef[f + (size_t) D * j] = cf[j];
        s->sdu[f + (size_t) D * j]  = sd[j];
      }
      s->sigma[f] = dfr > 0 ? sqrt(rss / dfr) : R_NaN;
      s->df[f]    = s->df_modified ? (double) sw - P : dfr;
      s->amean[f] = (double) (am / n);
      continue;
    }

    // E-step (every feature): z of the zeros, from the count residuals
    // of the feature's last fit and the zero model; then its negative
    // log likelihood and effective samples.
    double sig = s->sigma[f];
    for (int i = 0; i < n; i++) {
      double mu = 0;
      for (int j = 0; j < P; j++) mu += s->coef[f + (size_t) D * j] * X[i + (size_t) n * j];
      r[i] = (y[i] - mu) / sig;
    }
    long double nl = 0, ne = 0;
    int npw = 0;
    for (int i = 0; i < n; i++) {
      double pi = plogis(s->zres[i], 0, 1, 1, 0);
      double cd = dnorm(r[i], 0, 1, 0);
      double zi;
      if (y[i] == 0) {
        double w1 = pi, w2 = cd * (1 - pi);
        zi = w1 / (w1 + w2);
        if (zi > 1 - 1e-6) zi = 1 - 1e-6;
      }
      else zi = 0;
      z[i] = zi;
      double t = (1 - zi) * dnorm(r[i], 0, 1, 1);
      t = t + zi * log(pi);
      t = t + (1 - zi) * log(1 - pi);
      nl += t;
      ne += 1 - zi;
      if (ISNAN(zi)) npw = INT_MAX;
      else if (1 - zi > 0 && npw < INT_MAX) npw++;
    }
    s->nll[f]     = (double) -nl;
    s->n_eff[f]   = (double) ne;
    s->n_pos_w[f] = npw;
  }

  return NULL;
}


static void zig_run (zig_t *s, int n_thr, int stage) {
  s->stage = stage;
  int n = s->tab->n, D = s->tab->D, P = s->P;
  int nt = threads_for(n_thr, (double) D * n * (stage == 1 ? P * P + 4 : P + 8), 1e6);
  run_parallel(zig_worker, nt, D < 100 ? 100 : D);
}



//======================================================
// metagenomeseq_zig(): the EM of .do_fitZig(), with the
// default zero model ~ 1 + log(libSize).
//
//   X            n x P count design (with the scaling
//                column when css_offset).
//   df_modified  dfMethod = "modified".
//   max_iters    maxit; tol: tol.
//   want_z       1: return z too (the tests).
//
// Returns list(coef, stdev_unscaled (D x P), sigma, df,
// amean, n_effective, active, zero_coef, zero_sigma,
// n_iters, lib_size, z (n x D, or NULL), nll).
//======================================================
SEXP C_metagenomeseq_zig(
    SEXP sexp_counts, SEXP sexp_margin, SEXP sexp_X, SEXP sexp_df_modified,
    SEXP sexp_max_iters, SEXP sexp_tol, SEXP sexp_n_threads, SEXP sexp_want_z ) {

  int    n_thr     = asInteger(sexp_n_threads);
  int    max_iters = asInteger(sexp_max_iters);
  double tol       = asReal(sexp_tol);
  if (n_thr < 1) n_thr = 1;

  init_n_ptrs(10);
  ecomatrix_t *em = new_ecomatrix(sexp_counts, sexp_margin);
  mgs_tab_t tab;
  mgs_tab_init(em, NULL, &tab);

  int n = tab.n, D = tab.D;
  SEXP dims = getAttrib(sexp_X, R_DimSymbol);
  if (INTEGER(dims)[0] != n) { free_all(); error("The design must have one row per sample."); }  // # nocov
  int P = INTEGER(dims)[1];

  // libSize(): the sample totals.
  double *lib = (double *) R_alloc((size_t) n, sizeof(double));
  for (int s = 0; s < n; s++) {
    long double t = 0;
    for (int e = em->pos_vec[s]; e < em->pos_vec[s + 1]; e++) t += em->val_vec[e];
    lib[s] = (double) t;
    if (!(lib[s] > 0)) {
      char name[128];
      SEXP nm = em->sexp_sample_names;
      if (nm != R_NilValue && TYPEOF(nm) == STRSXP && STRING_ELT(nm, s) != NA_STRING)
        snprintf(name, sizeof(name), "'%s'", CHAR(STRING_ELT(nm, s)));
      else
        snprintf(name, sizeof(name), "%d", s + 1);
      free_all();
      error("Sample %s has no counts: the zero model needs log(library size).", name);
    }
  }
  free_all();

  const char *nms[] = {
    "coef", "stdev_unscaled", "sigma", "df", "amean", "n_effective", "active",
    "zero_coef", "zero_sigma", "n_iters", "lib_size", "z", "nll", "" };
  SEXP result = PROTECT(mkNamed(VECSXP, nms));
  SEXP s_cf  = allocMatrix(REALSXP, D, P); SET_VECTOR_ELT(result, 0, s_cf);
  SEXP s_sdu = allocMatrix(REALSXP, D, P); SET_VECTOR_ELT(result, 1, s_sdu);
  SEXP s_sig = allocVector(REALSXP, D);    SET_VECTOR_ELT(result, 2, s_sig);
  SEXP s_df  = allocVector(REALSXP, D);    SET_VECTOR_ELT(result, 3, s_df);
  SEXP s_am  = allocVector(REALSXP, D);    SET_VECTOR_ELT(result, 4, s_am);
  SEXP s_ne  = allocVector(REALSXP, D);    SET_VECTOR_ELT(result, 5, s_ne);
  SEXP s_act = allocVector(LGLSXP, D);     SET_VECTOR_ELT(result, 6, s_act);
  SEXP s_zc  = allocVector(REALSXP, 2);    SET_VECTOR_ELT(result, 7, s_zc);
  SEXP s_lib = allocVector(REALSXP, n);    SET_VECTOR_ELT(result, 10, s_lib);
  SEXP s_nll = allocVector(REALSXP, D);    SET_VECTOR_ELT(result, 12, s_nll);
  memcpy(REAL(s_lib), lib, (size_t) n * sizeof(double));

  zig_t *s = &ZIG;
  memset(s, 0, sizeof(zig_t));
  s->tab = &tab; s->X = REAL(sexp_X); s->P = P;
  s->df_modified = asLogical(sexp_df_modified);
  s->active = LOGICAL(s_act);
  s->coef = REAL(s_cf); s->sdu = REAL(s_sdu); s->sigma = REAL(s_sig);
  s->df = REAL(s_df); s->amean = REAL(s_am); s->nll = REAL(s_nll); s->n_eff = REAL(s_ne);
  s->z       = (double *) R_alloc((size_t) n * D, sizeof(double));
  s->n_pos_w = (int *)    R_alloc((size_t) D, sizeof(int));
  double *zres    = (double *) R_alloc((size_t) n, sizeof(double));
  double *nll_old = (double *) R_alloc((size_t) D, sizeof(double));
  s->zres = zres;
  s->buf_sz = ZIG_BUF(n, P);
  s->mem_sz = flm_doubles(n, P, 0);
  s->buf  = (double *) R_alloc((size_t) n_thr * s->buf_sz, sizeof(double));
  s->mem  = (double *) R_alloc((size_t) n_thr * s->mem_sz, sizeof(double));
  s->imem = (int *)    R_alloc((size_t) n_thr * ((size_t) P + 1 + n), sizeof(int));

  // Start: z = 0.5 for the zeros, 0 elsewhere.
  for (int f = 0; f < D; f++) {
    double *z = s->z + (size_t) n * f;
    for (int i = 0; i < n; i++) z[i] = 0.5;
    for (int e = tab.fpos[f]; e < tab.fpos[f + 1]; e++) z[tab.fsam[e]] = 0;
    s->active[f] = 1;
    nll_old[f]   = R_PosInf;
  }

  // The zero model's design, ~ 1 + log(libSize), and its QR.
  double *Z = (double *) R_alloc(2 * (size_t) n, sizeof(double));
  for (int i = 0; i < n; i++) { Z[i] = 1; Z[i + n] = log(lib[i]); }
  flm_t zq;
  flm_init(&zq, (double *) R_alloc(flm_doubles(n, 2, 0), sizeof(double)), (int *) R_alloc(2, sizeof(int)), n, 2, 0);
  flm_decompose(&zq, Z, n, NULL, n, 2, 1e-7);
  double *lp  = (double *) R_alloc((size_t) n, sizeof(double));
  double *zqt = (double *) R_alloc((size_t) n, sizeof(double));
  long double *zs = (long double *) R_alloc((size_t) n, sizeof(long double));
  int *nz = (int *) R_alloc((size_t) n, sizeof(int));
  int *nn = (int *) R_alloc((size_t) n, sizeof(int));
  double zcoef[2] = { R_NaN, R_NaN }, zsig = R_NaN;

  int it = 0;
  for (;;) {
    int any = 0;
    for (int f = 0; f < D; f++) any |= s->active[f];
    if (!any || it >= max_iters) break;

    // Count M-step.
    zig_run(s, n_thr, 1);

    // Zero M-step: each sample's mean z over its zeros, clamped to
    // [1e-8, 1 - 1e-8] (1e-8 without zeros); least squares of its logit
    // on Z; standardized residuals.
    // (mean(na.rm = TRUE): NaN z are left out; a sample with zeros but
    // only NaN z among them gets NaN, as R.)
    for (int i = 0; i < n; i++) { zs[i] = 0; nz[i] = D; nn[i] = 0; }
    for (int f = 0; f < D; f++) {
      const double *z = s->z + (size_t) n * f;
      for (int e = tab.fpos[f]; e < tab.fpos[f + 1]; e++) nz[tab.fsam[e]]--;
      for (int i = 0; i < n; i++) {               // z is 0 off the zeros
        if (ISNAN(z[i])) nn[i]++;
        else zs[i] += z[i];
      }
    }
    for (int i = 0; i < n; i++) {
      double pi;
      if (nz[i] == 0) pi = 1e-8;
      else if (nz[i] == nn[i]) pi = R_NaN;   // # nocov
      else {
        pi = (double) (zs[i] / (nz[i] - nn[i]));
        pi = pi <= 1e-8 ? 1e-8 : (pi >= 1 - 1e-8 ? 1 - 1e-8 : pi);
      }
      lp[i] = log(pi / (1 - pi));
    }
    double rss;
    flm_fit(&zq, lp, zqt, zcoef, &rss);
    flm_resid(&zq, zqt, zres);
    double mr = mgs_mean(zres, n);
    long double ss = 0;
    for (int i = 0; i < n; i++) ss += (long double) (zres[i] - mr) * (zres[i] - mr);
    zsig = sqrt((double) (ss / (n - 1))) + 1e-3;
    for (int i = 0; i < n; i++) zres[i] /= zsig;

    // E-step, negative log likelihoods.
    zig_run(s, n_thr, 2);

    // isItStillActive().
    for (int f = 0; f < D; f++) {
      double nl = s->nll[f];
      double eps = R_FINITE(nll_old[f]) ? (nll_old[f] - nl) / nll_old[f] : R_PosInf;
      if (s->active[f]) s->active[f] = !R_FINITE(eps) || eps > tol;
      if (ISNAN(eps)) s->active[f] = 0;
      nll_old[f] = nl;
    }
    it++;
    for (int f = 0; f < D; f++) if (s->n_pos_w[f] <= P) s->active[f] = 0;
  }

  REAL(s_zc)[0] = zcoef[0];
  REAL(s_zc)[1] = zcoef[1];
  SET_VECTOR_ELT(result, 8, ScalarReal(zsig));
  SET_VECTOR_ELT(result, 9, ScalarInteger(it));
  if (asLogical(sexp_want_z)) {
    SEXP s_z = allocMatrix(REALSXP, n, D);
    SET_VECTOR_ELT(result, 11, s_z);
    memcpy(REAL(s_z), s->z, (size_t) n * D * sizeof(double));
  }

  UNPROTECT(1);
  return result;
}



//======================================================
// For the tests: mgs_density_mode() of x, c(mode, bw).
//======================================================
SEXP C_mgs_density_mode (SEXP sexp_x) {
  double bw, mode = mgs_density_mode(REAL(sexp_x), LENGTH(sexp_x), &bw);
  SEXP res = PROTECT(allocVector(REALSXP, 2));
  REAL(res)[0] = mode;
  REAL(res)[1] = bw;
  UNPROTECT(1);
  return res;
}
