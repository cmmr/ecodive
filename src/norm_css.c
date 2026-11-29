// Copyright (c) 2026 ecodive authors
// Licensed under the MIT License: https://opensource.org/license/mit
// (for ecodive's own parts; the code ported from metagenomeSeq is under the
// Artistic License 2.0 below)
//
// Cumulative-sum scaling (CSS; Paulson et al. 2013): the size factors of
// size_factors(norm = 'css') and normalize(norm = 'css'), and the hook for
// maaslin2(norm = 'css'). A C port of cumNormStatFast()
// (R/cumNormStatFast.R), cumNormStat() with qFlag = TRUE (R/cumNormStat.R)
// and calcNormFactors() / cumNormMat() (R/cumNorm.R, R/cumNormMat.R) from
// metagenomeSeq 1.54.0 (Bioconductor 3.23; these files are identical in
// 1.43.0 and 1.56.0); restructured for ecodive, see
// plans/normalization_factors.md.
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
//   How it differs: the L x n matrix of each sample's sorted non-zero values
//   (L, the most non-zero values in any sample) and the matrix of their
//   quantiles are never formed: each sample's non-zero values are sorted
//   once, the reference (the row means of that matrix) is summed row by row
//   over the samples in their order, each quantile is computed when needed,
//   and each row's median absolute difference is found by selection;
//   samples are threaded, with results that don't depend on the thread
//   count. cumNormStat()'s reference, built from every feature's sorted
//   values with the zero rows then dropped, is the same as
//   cumNormStatFast()'s for non-negative tables, so both variants share it
//   and differ only in the samples they refuse. User-visible differences:
//   an empty sample is an error naming it (cumNormStatFast() fails with
//   another message), and when no percentile qualifies (identical samples,
//   or a single sample) 0.5 is used instead of failing; the "Default value
//   being used." message is not shown (size_factors() returns the
//   percentile as its "quantile" attribute). They are listed in
//   ?size_factors ("Differences from metagenomeSeq").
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


#include "ecodive.h"
#include "norm_css.h"


//======================================================
// Type 7 quantile of the m sorted values s at probability
// p (Hyndman & Fan 1996; R's ?quantile): j = floor(1 +
// (m - 1) p), g its fractional part, (1 - g) s[j] + g
// s[j + 1], 1-based. Tied neighbours give that value.
//======================================================
double css_quantile7(const double *s, int m, double p) {

  double idx = 1 + (m - 1) * p;
  double j   = floor(idx);
  double g   = idx - j;
  int    lo  = (int) j - 1;

  if (lo >= m - 1) return s[m - 1];
  if (lo < 0)      lo = 0;                // # nocov (p >= 0)
  if (g <= 0)      return s[lo];
  double a = s[lo], b = s[lo + 1];
  if (a == b) return a;
  return (1 - g) * a + g * b;
}


static int css_cmp(const void *a, const void *b) {
  double x = *(const double *) a, y = *(const double *) b;
  return (x > y) - (x < y);
}


// The k-th smallest (0-based) of v[0 .. n-1], which is
// reordered (Hoare's selection).
static double css_select(double *v, int n, int k) {
  int lo = 0, hi = n - 1;
  while (lo < hi) {
    double pivot = v[lo + (hi - lo) / 2];
    int i = lo, j = hi;
    while (i <= j) {
      while (v[i] < pivot) i++;
      while (v[j] > pivot) j--;
      if (i <= j) { double t = v[i]; v[i] = v[j]; v[j] = t; i++; j--; }
    }
    if (k <= j)      hi = j;
    else if (k >= i) lo = i;
    else             return v[k];
  }
  return v[k];
}


// The median of v[0 .. n-1] (reordered): for an even n, the mean of the
// two middle values, as matrixStats' rowMedians() computes it.
double css_median(double *v, int n) {
  int    h  = n / 2;
  double hi = css_select(v, n, h);
  if (n % 2) return hi;
  double lo = v[0];                       // The largest of v[0 .. h-1].
  for (int i = 1; i < h; i++) if (v[i] > lo) lo = v[i];
  return (lo + hi) / 2;
}


//======================================================
// Worker state
//======================================================
static int           css_n;
static int           css_L;
static const int    *css_beg;
static const int    *css_end;
static const double *css_val;
static int          *css_off;   // Sample k's sorted values: css_sv + css_off[k].
static double       *css_sv;
static double       *css_ref;   // Per row: the reference.
static double       *css_d;     // Per row: the median absolute difference.
static double       *css_buf;   // n_threads x n scratch.

#define CSS_M(k) (css_off[(k) + 1] - css_off[k])


static void *css_sort_worker(void *arg) {
  int i = ((worker_t *) arg)->i, nt = ((worker_t *) arg)->n;
  for (int k = i; k < css_n; k += nt) {
    double *s = css_sv + css_off[k];
    int     m = CSS_M(k);
    memcpy(s, css_val + css_beg[k], (size_t) m * sizeof(double));
    qsort(s, (size_t) m, sizeof(double), css_cmp);
  }
  return NULL;
}


// Row r of the L-row matrix whose column k holds sample k's
// sorted non-zero values at the bottom and zeros above.
static inline double css_cell(int k, int r) {
  int t = r - (css_L - CSS_M(k));
  return t >= 0 ? css_sv[css_off[k] + t] : 0;
}


static void *css_row_worker(void *arg) {
  int i = ((worker_t *) arg)->i, nt = ((worker_t *) arg)->n;
  int L = css_L, n = css_n;
  double *buf = css_buf + (size_t) i * n;
  double  den = (L > 1) ? (double) (L - 1) : 1;

  for (int r = i; r < L; r += nt) {

    // The row mean, summed over the samples in their order.
    long double sum = 0;
    for (int k = 0; k < n; k++) sum += css_cell(k, r);
    double ref = (double) (sum / n);
    css_ref[r] = ref;

    // Each sample's quantile at seq(0, 1, length.out = L)[r].
    double p = (L > 1) ? r / den : 0;
    for (int k = 0; k < n; k++)
      buf[k] = fabs(ref - css_quantile7(css_sv + css_off[k], CSS_M(k), p));
    css_d[r] = css_median(buf, n);
  }
  return NULL;
}


//======================================================
// CSS size factors, for n samples whose non-zero values
// (all positive and finite, in feature order) are
// val[beg[k]] .. val[end[k] - 1], out of n_features
// features.
//
//   variant       CSS_FAST: cumNormStatFast()'s percentile
//                 (a sample with one non-zero value is
//                 an error); CSS_STAT: cumNormStat(qFlag =
//                 TRUE)'s, as MaAsLin 2 uses (allowed).
//   p             Out: the percentile chosen.
//   norm_factors  Out, n values: metagenomeSeq's
//                 normFactors (calcNormFactors()): the
//                 sample's sum of (x - eps) over its
//                 values with x - eps <= its p-quantile of
//                 non-zero values, zeros adding -eps each.
//                 MRcounts(norm = TRUE) divides by
//                 normFactor / 1000.
//   bad           Out: the sample of an error.
//
// Returns 0, or CSS_ERR_EMPTY (a sample has no non-zero
// value), CSS_ERR_ONE (CSS_FAST: a sample has exactly one)
// or CSS_ERR_FACTOR (a factor isn't positive: values so
// small that the -eps of the zeros outweigh them). Main
// thread only; memory from R_alloc().
//======================================================
int css_factors(
    int n, int n_features, const int *beg, const int *end, const double *val,
    int variant, int n_threads, double *p, double *norm_factors, int *bad ) {

  *p = NA_REAL;

  // Each sample's number of non-zero values.
  int *off = (int *) R_alloc((size_t) n + 1, sizeof(int));
  off[0] = 0;
  int L = 0;
  for (int k = 0; k < n; k++) {
    int m = end[k] - beg[k];
    if (m == 0)                           { *bad = k; return CSS_ERR_EMPTY; }
    if (m == 1 && variant == CSS_FAST)    { *bad = k; return CSS_ERR_ONE;   }
    if (m > L) L = m;
    off[k + 1] = off[k] + m;
  }

  css_n   = n;
  css_L   = L;
  css_beg = beg;
  css_end = end;
  css_val = val;
  css_off = off;
  css_sv  = (double *) R_alloc((size_t) off[n] + 1, sizeof(double));
  css_ref = (double *) R_alloc((size_t) L, sizeof(double));
  css_d   = (double *) R_alloc((size_t) L, sizeof(double));
  css_buf = (double *) R_alloc((size_t) n_threads * n, sizeof(double));

  run_parallel(css_sort_worker, n_threads, n);
  run_parallel(css_row_worker,  n_threads, L);


  // The first relative change of the median difference
  // above 0.1 (cumNormStatFast()'s `rel`); its position
  // over L is the percentile, at least 0.5. NaN (0 / 0)
  // never qualifies; x / 0 for x > 0 does.
  double pct = 0.5;
  for (int r = 0; r + 1 < L; r++) {
    if (fabs(css_d[r + 1] - css_d[r]) / css_d[r + 1] > 0.1) {
      pct = (double) (r + 1) / L;
      break;
    }
  }
  if (pct <= 0.5) pct = 0.5;
  *p = pct;


  // calcNormFactors(): each sample's p-quantile of its
  // non-zero values, then the sum of (x - eps) up to it,
  // the zeros' -eps included.
  double eps = DBL_EPSILON;
  for (int k = 0; k < n; k++) {
    int    m = CSS_M(k);
    double q = css_quantile7(css_sv + off[k], m, pct);
    long double sum = 0;
    for (int e = beg[k]; e < end[k]; e++) {
      double x = val[e] - eps;
      if (x <= q) sum += x;
    }
    sum += (long double) (-eps) * (n_features - m);
    norm_factors[k] = (double) sum;
    if (!(norm_factors[k] > 0)) { *bad = k; return CSS_ERR_FACTOR; }
  }

  return 0;
}
