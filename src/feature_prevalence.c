// Copyright (c) 2026 ecodive authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// The shared per-feature kernel of core_features() (R/core_features.r) and
// the planned shared_features() and abundance_heatmap(): for each group of
// samples and each feature, the number of samples whose value is above
// each of T detection limits, the sum of its values, and order statistics
// of its values (median, maximum, and any quantiles), zeros included.
//
// The rules it serves restate q2-feature-table's core-features (BSD-3; a
// feature is core at fraction f when it is non-zero in at least f * n
// samples, with a seven-number summary of each core feature's values by
// pandas' linear interpolation) and the microbiome R package's prevalence()
// (BSD-2; a feature is present when its value is above `detection`).
// Restructured for ecodive: one pass for every detection limit, group and
// quantile, threaded over features. Their notices:
//
// q2-feature-table's notice:
//
//   Copyright (c) 2016-2026, QIIME 2 development team.
//   All rights reserved.
//
//   Redistribution and use in source and binary forms, with or without
//   modification, are permitted provided that the following conditions are
//   met:
//
//   * Redistributions of source code must retain the above copyright
//     notice, this list of conditions and the following disclaimer.
//
//   * Redistributions in binary form must reproduce the above copyright
//     notice, this list of conditions and the following disclaimer in the
//     documentation and/or other materials provided with the distribution.
//
//   * Neither the name of the copyright holder nor the names of its
//     contributors may be used to endorse or promote products derived from
//     this software without specific prior written permission.
//
//   THIS SOFTWARE IS PROVIDED BY THE COPYRIGHT HOLDERS AND CONTRIBUTORS "AS
//   IS" AND ANY EXPRESS OR IMPLIED WARRANTIES, INCLUDING, BUT NOT LIMITED
//   TO, THE IMPLIED WARRANTIES OF MERCHANTABILITY AND FITNESS FOR A
//   PARTICULAR PURPOSE ARE DISCLAIMED. IN NO EVENT SHALL THE COPYRIGHT HOLDER
//   OR CONTRIBUTORS BE LIABLE FOR ANY DIRECT, INDIRECT, INCIDENTAL, SPECIAL,
//   EXEMPLARY, OR CONSEQUENTIAL DAMAGES (INCLUDING, BUT NOT LIMITED TO,
//   PROCUREMENT OF SUBSTITUTE GOODS OR SERVICES; LOSS OF USE, DATA, OR
//   PROFITS; OR BUSINESS INTERRUPTION) HOWEVER CAUSED AND ON ANY THEORY OF
//   LIABILITY, WHETHER IN CONTRACT, STRICT LIABILITY, OR TORT (INCLUDING
//   NEGLIGENCE OR OTHERWISE) ARISING IN ANY WAY OUT OF THE USE OF THIS
//   SOFTWARE, EVEN IF ADVISED OF THE POSSIBILITY OF SUCH DAMAGE.
//
// microbiome's notice (BSD_2_clause; its LICENSE file gives "YEAR:
// 2011-2017, COPYRIGHT HOLDER: Leo Lahti, Sudarshan Shetty, Jarkko
// Salojarvi"):
//
//   Copyright (c) 2011-2017, Leo Lahti, Sudarshan Shetty, Jarkko Salojarvi
//   All rights reserved.
//
//   Redistribution and use in source and binary forms, with or without
//   modification, are permitted provided that the following conditions are
//   met:
//
//   1. Redistributions of source code must retain the above copyright
//      notice, this list of conditions and the following disclaimer.
//   2. Redistributions in binary form must reproduce the above copyright
//      notice, this list of conditions and the following disclaimer in the
//      documentation and/or other materials provided with the distribution.
//
//   THIS SOFTWARE IS PROVIDED BY THE COPYRIGHT HOLDERS AND CONTRIBUTORS "AS
//   IS" AND ANY EXPRESS OR IMPLIED WARRANTIES, INCLUDING, BUT NOT LIMITED
//   TO, THE IMPLIED WARRANTIES OF MERCHANTABILITY AND FITNESS FOR A
//   PARTICULAR PURPOSE ARE DISCLAIMED. IN NO EVENT SHALL THE COPYRIGHT HOLDER
//   OR CONTRIBUTORS BE LIABLE FOR ANY DIRECT, INDIRECT, INCIDENTAL, SPECIAL,
//   EXEMPLARY, OR CONSEQUENTIAL DAMAGES (INCLUDING, BUT NOT LIMITED TO,
//   PROCUREMENT OF SUBSTITUTE GOODS OR SERVICES; LOSS OF USE, DATA, OR
//   PROFITS; OR BUSINESS INTERRUPTION) HOWEVER CAUSED AND ON ANY THEORY OF
//   LIABILITY, WHETHER IN CONTRACT, STRICT LIABILITY, OR TORT (INCLUDING
//   NEGLIGENCE OR OTHERWISE) ARISING IN ANY WAY OUT OF THE USE OF THIS
//   SOFTWARE, EVEN IF ADVISED OF THE POSSIBILITY OF SUCH DAMAGE.
//
// The table is read by feature (da_table_init() in da_tests.c, with norm
// 'none' or 'percent' and no pseudocount, so a zero stays 0). One pass over
// each feature's stored values, in sample order, adds them to their group's
// sum and copies them to that group's slice of a per-thread buffer; each
// slice is then sorted, and
//
//   * n_present[g, j, t] is the number of the slice's values above
//     detections[t] (by binary search), plus the group's zeros when
//     detections[t] < 0;
//   * the order statistics are those of the full column of the group's
//     n_g values: the zeros sit between the negative and positive values.
//     Quantiles are R's quantile(type = 7) (which pandas' and numpy's
//     'linear' method also give), computed as R computes them; the median
//     is R's median().
//
// Each feature's results depend only on its own values, and its sums run in
// sample order, so the output is identical for any number of threads, for
// dense and sparse input, and for either margin.

#include "ecodive.h"

#define NORM_NONE    0
#define NORM_PERCENT 1


static const da_table_t *fp_tab;
static const int        *fp_group;  // per sample: 0 .. G - 1, or -1 (left out)
static const int        *fp_ng;     // per group: its number of samples
static int               fp_G, fp_T, fp_Q;
static const double     *fp_det;    // T detections
static const double     *fp_probs;  // Q probabilities, in [0, 1]
static double           *fp_buf;    // per thread: n doubles
static int              *fp_off;    // per thread: 2 * G + 1 ints
static int              *fp_present;// G x D x T
static double           *fp_sum;    // G x D
static double           *fp_median; // G x D
static double           *fp_max;    // G x D
static double           *fp_quant;  // G x D x Q


static int cmp_double (const void *a, const void *b) {
  double x = *(const double *) a, y = *(const double *) b;
  return (x > y) - (x < y);
}


// The number of the m sorted values in v that are at most d.
static int n_at_most (const double *v, int m, double d) {
  int lo = 0, hi = m;
  while (lo < hi) {
    int mid = lo + (hi - lo) / 2;
    if (v[mid] <= d) lo = mid + 1;
    else             hi = mid;
  }
  return lo;
}


// The number of the m sorted values in v that are below 0.
static int n_negative (const double *v, int m) {
  int lo = 0, hi = m;
  while (lo < hi) {
    int mid = lo + (hi - lo) / 2;
    if (v[mid] < 0) lo = mid + 1;
    else            hi = mid;
  }
  return lo;
}


// The k-th (0-based) smallest of a group's values: the m sorted non-zero
// values in v, of which `neg` are negative, with z zeros between.
static double order_stat (const double *v, int neg, int z, int k) {
  if (k < neg)     return v[k];
  if (k < neg + z) return 0;
  return v[k - z];
}


static void *fp_worker (void *arg) {

  int thread_i  = ((worker_t *) arg)->i;
  int n_threads = ((worker_t *) arg)->n;

  const da_table_t *tab = fp_tab;
  int     D = tab->D, G = fp_G, T = fp_T, Q = fp_Q;
  double *buf = fp_buf + (size_t) thread_i * tab->n;
  int    *cnt = fp_off + (size_t) thread_i * (2 * G + 1);
  int    *beg = cnt + G;   // G + 1 offsets into buf

  for (int f = thread_i; f < D; f += n_threads) {

    size_t  o   = (size_t) f * G;
    double *sum = fp_sum + o;

    // The non-zero values of each group, in sample order.
    for (int g = 0; g < G; g++) { cnt[g] = 0; sum[g] = 0; }
    for (int e = tab->fpos[f]; e < tab->fpos[f + 1]; e++) {
      int g = fp_group[tab->fsam[e]];
      if (g >= 0 && tab->fval[e] != 0) cnt[g]++;
    }
    beg[0] = 0;
    for (int g = 0; g < G; g++) { beg[g + 1] = beg[g] + cnt[g]; cnt[g] = 0; }
    for (int e = tab->fpos[f]; e < tab->fpos[f + 1]; e++) {
      int    g = fp_group[tab->fsam[e]];
      double v = tab->fval[e];
      if (g < 0 || v == 0) continue;
      sum[g] += v;
      buf[beg[g] + cnt[g]++] = v;
    }

    for (int g = 0; g < G; g++) {

      double *v   = buf + beg[g];
      int     m   = cnt[g];
      int     ng  = fp_ng[g];
      int     z   = ng - m;
      if (m > 1) qsort(v, (size_t) m, sizeof(double), cmp_double);
      int     neg = n_negative(v, m);

      for (int t = 0; t < T; t++) {
        double d = fp_det[t];
        int    k = m - n_at_most(v, m, d);
        if (d < 0) k += z;
        fp_present[o + g + (size_t) t * G * D] = k;
      }

      if (ng == 0) {
        fp_median[o + g] = R_NaN;
        fp_max[o + g]    = R_NaN;
        for (int q = 0; q < Q; q++) fp_quant[o + g + (size_t) q * G * D] = R_NaN;
        continue;
      }

      // R's median(): the middle value, or the mean of the two middle ones.
      int half = ng / 2;
      fp_median[o + g] = (ng % 2)
        ? order_stat(v, neg, z, half)
        : (order_stat(v, neg, z, half - 1) + order_stat(v, neg, z, half)) / 2;
      fp_max[o + g] = order_stat(v, neg, z, ng - 1);

      // R's quantile(type = 7).
      for (int q = 0; q < Q; q++) {
        double idx = 1 + (double) (ng - 1) * fp_probs[q];
        double lo  = floor(idx), hi = ceil(idx);
        double qs  = order_stat(v, neg, z, (int) lo - 1);
        if (idx > lo) {
          double xh = order_stat(v, neg, z, (int) hi - 1);
          if (xh != qs) {
            double h = idx - lo;
            qs = (1 - h) * qs + h * xh;
          }
        }
        fp_quant[o + g + (size_t) q * G * D] = qs;
      }
    }
  }

  return NULL;
}



//======================================================
// R interface. For a table of n samples and D features
// (`margin` as in ecomatrix.c), normalized by `norm`
// (NORM_NONE or NORM_PERCENT: each sample's share of its
// total), with `group` (one integer per sample: 0 .. G - 1,
// or -1 to leave the sample out), G, `detections` (T
// numbers, in any order) and `probs` (Q numbers in [0, 1],
// possibly none):
//
// Returns list(
//   n_present  integer G x D x T: samples with value > detections[t];
//                (zeros count only when detections[t] < 0)
//   sum        double  G x D: the sum of the values, in sample order;
//   median     double  G x D: R's median(), zeros included;
//   max        double  G x D: the largest value (0 if none is above 0);
//   quantiles  double  G x D x Q: R's quantile(type = 7) at `probs`;
//   n_samples  integer G: the samples in each group).
// Order statistics are NaN for a group with no samples.
//======================================================
SEXP C_feature_prevalence(
    SEXP sexp_counts, SEXP sexp_margin, SEXP sexp_norm, SEXP sexp_group,
    SEXP sexp_n_groups, SEXP sexp_detections, SEXP sexp_probs,
    SEXP sexp_n_threads ) {

  int G     = asInteger(sexp_n_groups);
  int norm  = asInteger(sexp_norm);
  int n_thr = asInteger(sexp_n_threads);
  int T     = LENGTH(sexp_detections);
  int Q     = LENGTH(sexp_probs);
  if (n_thr < 1) n_thr = 1;
  if (G < 1) error("No groups.");  // # nocov
  if (norm != NORM_NONE && norm != NORM_PERCENT)
    error("`norm` must be 'none' or 'percent'.");  // # nocov
  for (int q = 0; q < Q; q++)
    if (!(REAL(sexp_probs)[q] >= 0 && REAL(sexp_probs)[q] <= 1))
      error("`probs` must be in [0, 1].");  // # nocov

  da_table_t tab;
  da_table_init(sexp_counts, sexp_margin, norm, 0, n_thr, &tab);
  int n = tab.n, D = tab.D;

  if (LENGTH(sexp_group) != n)
    error("`group` must have one value per sample.");  // # nocov

  SEXP sexp_ng = PROTECT(allocVector(INTSXP, G));
  int *ng = INTEGER(sexp_ng);
  for (int g = 0; g < G; g++) ng[g] = 0;
  for (int s = 0; s < n; s++) {
    int g = INTEGER(sexp_group)[s];
    if (g >= G) error("`group` must be below `n_groups`.");  // # nocov
    if (g >= 0) ng[g]++;
  }

  SEXP sexp_present = PROTECT(alloc3DArray(INTSXP,  G, D, T));
  SEXP sexp_sum     = PROTECT(allocMatrix(REALSXP, G, D));
  SEXP sexp_median  = PROTECT(allocMatrix(REALSXP, G, D));
  SEXP sexp_max     = PROTECT(allocMatrix(REALSXP, G, D));
  SEXP sexp_quant   = PROTECT(alloc3DArray(REALSXP, G, D, Q));

  // Threads only for enough work: about 30 ns per stored value (with its
  // sort) and T binary searches per feature and group.
  int    nnz  = tab.fpos[D];
  double work = ((double) nnz * 30 + (double) D * G * (T + Q + 2) * 10);
  int    nt   = threads_for(n_thr, work, 1e6);

  fp_tab     = &tab;
  fp_group   = INTEGER(sexp_group);
  fp_ng      = ng;
  fp_G       = G;
  fp_T       = T;
  fp_Q       = Q;
  fp_det     = REAL(sexp_detections);
  fp_probs   = REAL(sexp_probs);
  fp_buf     = (double *) R_alloc((size_t) nt * n + 1, sizeof(double));
  fp_off     = (int *)    R_alloc((size_t) nt * (2 * G + 1), sizeof(int));
  fp_present = INTEGER(sexp_present);
  fp_sum     = REAL(sexp_sum);
  fp_median  = REAL(sexp_median);
  fp_max     = REAL(sexp_max);
  fp_quant   = REAL(sexp_quant);

  run_parallel(fp_worker, nt, D < 100 ? 100 : D);

  SEXP result = PROTECT(allocVector(VECSXP, 6));
  SET_VECTOR_ELT(result, 0, sexp_present);
  SET_VECTOR_ELT(result, 1, sexp_sum);
  SET_VECTOR_ELT(result, 2, sexp_median);
  SET_VECTOR_ELT(result, 3, sexp_max);
  SET_VECTOR_ELT(result, 4, sexp_quant);
  SET_VECTOR_ELT(result, 5, sexp_ng);

  SEXP names = PROTECT(allocVector(STRSXP, 6));
  SET_STRING_ELT(names, 0, mkChar("n_present"));
  SET_STRING_ELT(names, 1, mkChar("sum"));
  SET_STRING_ELT(names, 2, mkChar("median"));
  SET_STRING_ELT(names, 3, mkChar("max"));
  SET_STRING_ELT(names, 4, mkChar("quantiles"));
  SET_STRING_ELT(names, 5, mkChar("n_samples"));
  setAttrib(result, R_NamesSymbol, names);

  UNPROTECT(8);
  return result;
}
