// Copyright (c) 2026 ecodive authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// The per-group, per-feature summaries shared by core_features(),
// shared_features() and abundance_heatmap() (see plans/core_features.md):
// for each group of samples and each feature, the number of samples whose
// value is above each of T detections, the sum of its values, their median
// (zeros included) and their maximum.
//
// One pass over the table's stored values, in feature order (da_table_init()
// in da_tests.c, normalized by `norm`). Each thread owns whole features: it
// copies a feature's non-zero values into its own scratch, one slice per
// group, in the samples' order (summing them in that order), sorts each
// slice, and finds the counts above each detection by binary search. Each
// feature's results depend only on its own values, so they are the same for
// any number of threads, and for dense or sparse input.

#include "ecodive.h"


static const da_table_t *fp_tab;
static const int        *fp_group;   // per sample: 0 .. G - 1, or -1 (left out)
static int               fp_G;
static int               fp_T;
static const double     *fp_det;     // T detections, ascending
static const int        *fp_n_g;     // G: samples per group
static int              *fp_present; // G x D x T
static double           *fp_sum;     // G x D
static double           *fp_median;  // G x D
static double           *fp_max;     // G x D
static double           *fp_buf;     // per thread: n doubles
static int              *fp_cnt;     // per thread: 2 G ints


static int fp_cmp (const void *a, const void *b) {
  double x = *(const double *) a, y = *(const double *) b;
  return (x > y) - (x < y);
}


// The number of the k ascending values `v` that are above `det`.
static int fp_above (const double *v, int k, double det) {
  int lo = 0, hi = k;   // the first index with v[i] > det
  while (lo < hi) {
    int mid = lo + (hi - lo) / 2;
    if (v[mid] > det) hi = mid; else lo = mid + 1;
  }
  return k - lo;
}


static void *fp_worker (void *arg) {

  int thread_i  = ((worker_t *) arg)->i;
  int n_threads = ((worker_t *) arg)->n;

  const da_table_t *tab = fp_tab;
  int     D   = tab->D, G = fp_G, T = fp_T;
  double *buf = fp_buf + (size_t) thread_i * tab->n;
  int    *cnt = fp_cnt + (size_t) thread_i * 2 * G;   // non-zeros, then offsets
  int    *off = cnt + G;

  for (int f = thread_i; f < D; f += n_threads) {

    size_t  o   = (size_t) f * G;
    double *sum = fp_sum + o;

    // Each group's non-zero values, in sample order.
    for (int g = 0; g < G; g++) { cnt[g] = 0; sum[g] = 0; }
    for (int e = tab->fpos[f]; e < tab->fpos[f + 1]; e++) {
      int g = fp_group[tab->fsam[e]];
      if (g >= 0 && tab->fval[e] != 0) cnt[g]++;
    }
    for (int g = 0, at = 0; g < G; g++) { off[g] = at; at += cnt[g]; cnt[g] = 0; }
    for (int e = tab->fpos[f]; e < tab->fpos[f + 1]; e++) {
      int    g = fp_group[tab->fsam[e]];
      double v = tab->fval[e];
      if (g < 0 || v == 0) continue;
      sum[g] += v;
      buf[off[g] + cnt[g]++] = v;
    }

    for (int g = 0; g < G; g++) {

      double *v  = buf + off[g];
      int     k  = cnt[g];
      int     ng = fp_n_g[g];
      if (k > 1) qsort(v, (size_t) k, sizeof(double), fp_cmp);

      for (int t = 0; t < T; t++)
        fp_present[g + G * ((size_t) f + (size_t) D * t)] = fp_above(v, k, fp_det[t]);

      // The median of all ng values: z = ng - k zeros, then v.
      double med = R_NaN, mx = R_NaN;
      if (ng > 0) {
        int z  = ng - k;
        int i1 = (ng - 1) / 2, i2 = ng / 2;
        double a = i1 < z ? 0 : v[i1 - z];
        double b = i2 < z ? 0 : v[i2 - z];
        med = (i1 == i2) ? a : (double) (((long double) a + b) / 2);
        mx  = k > 0 ? v[k - 1] : 0;
      }
      fp_median[o + g] = med;
      fp_max[o + g]    = mx;
    }
  }

  return NULL;
}



//======================================================
// R interface. For a count table of n samples and D
// features (`margin` as in ecomatrix.c), normalized by
// `norm` (normalize.c's code: 0 none, 1 percent), with
// `group` (one integer per sample: 0 .. G - 1, or -1 to
// leave the sample out), G, and T ascending detections:
//
// Returns list(n_present (integer G x D x T: samples with
// a value above detections[t]), sum, median, max (double
// G x D; median and max are NaN for an empty group), and
// n_samples (integer G)).
//======================================================
SEXP C_feature_prevalence(
    SEXP sexp_counts, SEXP sexp_margin, SEXP sexp_norm, SEXP sexp_group,
    SEXP sexp_n_groups, SEXP sexp_detections, SEXP sexp_n_threads ) {

  int G     = asInteger(sexp_n_groups);
  int T     = LENGTH(sexp_detections);
  int n_thr = asInteger(sexp_n_threads);
  if (n_thr < 1) n_thr = 1;
  if (G < 1) error("No groups.");  // # nocov

  da_table_t tab;
  da_table_init(sexp_counts, sexp_margin, asInteger(sexp_norm), 0, n_thr, &tab);
  int n = tab.n, D = tab.D;

  if (LENGTH(sexp_group) != n)
    error("`group` must have one value per sample.");  // # nocov

  SEXP sexp_present = PROTECT(alloc3DArray(INTSXP, G, D, T));
  SEXP sexp_sum     = PROTECT(allocMatrix(REALSXP, G, D));
  SEXP sexp_median  = PROTECT(allocMatrix(REALSXP, G, D));
  SEXP sexp_max     = PROTECT(allocMatrix(REALSXP, G, D));
  SEXP sexp_n       = PROTECT(allocVector(INTSXP, G));

  const int *group = INTEGER(sexp_group);
  int *n_g = INTEGER(sexp_n);
  for (int g = 0; g < G; g++) n_g[g] = 0;
  for (int s = 0; s < n; s++) if (group[s] >= 0 && group[s] < G) n_g[group[s]]++;

  // Threads only for enough work: about 30 ns per stored value.
  int nnz = tab.fpos[D];
  int nt  = threads_for(n_thr, ((double) nnz + D) * 30, 1e6);

  fp_tab     = &tab;
  fp_group   = group;
  fp_G       = G;
  fp_T       = T;
  fp_det     = REAL(sexp_detections);
  fp_n_g     = n_g;
  fp_present = INTEGER(sexp_present);
  fp_sum     = REAL(sexp_sum);
  fp_median  = REAL(sexp_median);
  fp_max     = REAL(sexp_max);
  fp_buf     = (double *) R_alloc((size_t) nt * n + 1, sizeof(double));
  fp_cnt     = (int *)    R_alloc((size_t) nt * 2 * G, sizeof(int));

  run_parallel(fp_worker, nt, D < 100 ? 100 : D);

  SEXP result = PROTECT(allocVector(VECSXP, 5));
  SET_VECTOR_ELT(result, 0, sexp_present);
  SET_VECTOR_ELT(result, 1, sexp_sum);
  SET_VECTOR_ELT(result, 2, sexp_median);
  SET_VECTOR_ELT(result, 3, sexp_max);
  SET_VECTOR_ELT(result, 4, sexp_n);

  SEXP names = PROTECT(allocVector(STRSXP, 5));
  SET_STRING_ELT(names, 0, mkChar("n_present"));
  SET_STRING_ELT(names, 1, mkChar("sum"));
  SET_STRING_ELT(names, 2, mkChar("median"));
  SET_STRING_ELT(names, 3, mkChar("max"));
  SET_STRING_ELT(names, 4, mkChar("n_samples"));
  setAttrib(result, R_NamesSymbol, names);

  UNPROTECT(7);
  return result;
}
