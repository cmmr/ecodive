// Copyright (c) 2026 ecodive authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// Cohesion (Herren & McMahon 2017), written from the paper and the
// documentation of their script (CohesionScript v1.1, GPL-2). The script
// was run for its outputs only; none of its code was read. See
// plans/network_roles.md.
//
//   C_feature_rel_stats()  Each feature's mean relative abundance (its
//                          share of each sample's total, averaged over the
//                          samples with a non-zero total), the number of
//                          samples it is in, and each sample's total.
//   C_feature_rel_dense()  The relative abundances of some features, as a
//                          dense samples x features matrix.
//   C_cohesion_null()      The null model's expected correlations: for each
//                          focal feature i, n_draws times, the other
//                          features are shuffled and their Pearson
//                          correlations with i computed; the expected
//                          correlation of j with i is the median over the
//                          draws (R's median(): the mean of the two middle
//                          values for an even number).
//                            taxa shuffle: each other feature's values are
//                              permuted across the samples, independently;
//                            row shuffle: in each sample, the other
//                              features' non-zero values are permuted
//                              among those features (zeros stay).
//                          The focal feature's values are kept. Each of
//                          these details is what the script's outputs
//                          show (its medians matched to within the
//                          differences between its own runs).
//
// Threads: one task per focal feature. Draw d of focal i takes its random
// numbers from its own PCG stream (rng_seed(seed, i * n_draws + d + 1)),
// and each task writes only its own column of the result, so results are
// identical for any number of threads.
//
// Herren, C. M., & McMahon, K. D. (2017). Cohesion: a method for
//   quantifying the connectivity of microbial communities. ISME J, 11,
//   2426-2438.

#include "ecodive.h"

#include <math.h>


//======================================================
// Relative abundances.
//======================================================

// Each sample's total, from a table by feature.
static void rel_totals(const da_table_t *t, double *tot) {
  for (int s = 0; s < t->n; s++) tot[s] = 0;
  for (int f = 0; f < t->D; f++)
    for (int e = t->fpos[f]; e < t->fpos[f + 1]; e++) tot[t->fsam[e]] += t->fval[e];
}

// R interface: counts, margin, cpus. Returns
// list(mean, n_present, totals).
SEXP C_feature_rel_stats(SEXP sexp_counts, SEXP sexp_margin, SEXP sexp_cpus) {

  int cpus = asInteger(sexp_cpus);
  da_table_t t;
  da_table_init(sexp_counts, sexp_margin, NORM_NONE, 0, cpus < 1 ? 1 : cpus, &t);

  SEXP res  = PROTECT(allocVector(VECSXP, 3));
  SEXP smu  = PROTECT(allocVector(REALSXP, t.D)); SET_VECTOR_ELT(res, 0, smu);
  SEXP sprs = PROTECT(allocVector(INTSXP,  t.D)); SET_VECTOR_ELT(res, 1, sprs);
  SEXP stot = PROTECT(allocVector(REALSXP, t.n)); SET_VECTOR_ELT(res, 2, stot);

  double *tot = REAL(stot);
  rel_totals(&t, tot);
  int n_used = 0;
  for (int s = 0; s < t.n; s++) if (tot[s] > 0) n_used++;

  for (int f = 0; f < t.D; f++) {
    double sum = 0;
    int    np  = 0;
    for (int e = t.fpos[f]; e < t.fpos[f + 1]; e++) {
      double v = t.fval[e];
      if (v > 0) {
        np++;
        sum += v / tot[t.fsam[e]];
      }
    }
    REAL(smu)[f]     = n_used ? sum / n_used : 0;
    INTEGER(sprs)[f] = np;
  }

  UNPROTECT(4);
  return res;
}


// R interface: counts, margin, keep (0-based features),
// cpus. Returns the n x length(keep) matrix of relative
// abundances (0 in samples with a total of 0).
SEXP C_feature_rel_dense(SEXP sexp_counts, SEXP sexp_margin, SEXP sexp_keep, SEXP sexp_cpus) {

  int cpus = asInteger(sexp_cpus);
  da_table_t t;
  da_table_init(sexp_counts, sexp_margin, NORM_NONE, 0, cpus < 1 ? 1 : cpus, &t);

  int        k    = LENGTH(sexp_keep);
  const int *keep = INTEGER(sexp_keep);
  double    *tot  = (double *) R_alloc((size_t) t.n + 1, sizeof(double));
  rel_totals(&t, tot);

  SEXP    res = PROTECT(allocMatrix(REALSXP, t.n, k));
  double *x   = REAL(res);
  memset(x, 0, (size_t) t.n * k * sizeof(double));
  for (int c = 0; c < k; c++) {
    int f = keep[c];
    if (f < 0 || f >= t.D) error("Invalid arguments to C_feature_rel_dense()."); // # nocov
    double *col = x + (size_t) c * t.n;
    for (int e = t.fpos[f]; e < t.fpos[f + 1]; e++)
      if (tot[t.fsam[e]] > 0) col[t.fsam[e]] = t.fval[e] / tot[t.fsam[e]];
  }

  UNPROTECT(1);
  return res;
}



//======================================================
// The null model.
//======================================================

static const double *cn_x;      // n x p relative abundances.
static const double *cn_z;      // n x p centred columns scaled to unit norm (0: no variance).
static int           cn_n, cn_p, cn_draws, cn_model;
static uint64_t      cn_seed;
static double       *cn_out;    // p x p: column i holds focal i's medians.
static int           cn_trace;  // A focal feature whose permutations to keep, or -1.
static int          *cn_perms;  // Its permutations (see C_cohesion_null()).
static char         *cn_work;
static size_t        cn_wlen;
static size_t        cn_ny;     // Room for the shuffled table: max(n * p, draws).
static int           cn_nm;     // max(n, p).

static int dbl_cmp(const void *a, const void *b) {
  double x = *(const double *) a, y = *(const double *) b;
  return (x > y) - (x < y);
}

// R's median() of v[0 .. m - 1] (sorts v).
static double median_of(double *v, int m) {
  qsort(v, (size_t) m, sizeof(double), dbl_cmp);
  return (m % 2) ? v[m / 2] : (v[m / 2 - 1] + v[m / 2]) / 2;
}

// The correlation of the focal column with y (length n),
// whose mean and norm are computed here: 0 when either has
// no variance. zf is the focal's centred, unit-norm column.
static double cor_with(const double *zf, const double *y, int n) {
  double mu = 0;
  for (int s = 0; s < n; s++) mu += y[s];
  mu /= n;
  double ss = 0, cp = 0;
  for (int s = 0; s < n; s++) {
    double d = y[s] - mu;
    ss += d * d;
    cp += zf[s] * d;
  }
  if (!(ss > 0)) return 0;
  return cp / sqrt(ss);
}

static void *cn_worker(void *arg) {

  int thread_i  = ((worker_t *) arg)->i;
  int n_threads = ((worker_t *) arg)->n;
  int n = cn_n, p = cn_p, D = cn_draws;

  char   *w    = cn_work + (size_t) thread_i * cn_wlen;
  double *buf  = (double *) w;   w += (size_t) D * p * sizeof(double);
  double *y    = (double *) w;   w += cn_ny * sizeof(double);
  int    *perm = (int *) w;      w += ((size_t) cn_nm + (size_t) p) * sizeof(int);

  for (int i = thread_i; i < p; i += n_threads) {

    const double *zi = cn_z + (size_t) i * n;
    int zero_i = 1;
    for (int s = 0; s < n; s++) if (zi[s] != 0) { zero_i = 0; break; }

    for (int d = 0; d < D; d++) {

      rng_t rng;
      rng_seed(&rng, cn_seed, (uint64_t) i * D + d + 1);
      double *out = buf + (size_t) d * p;
      int    *tp  = (cn_trace == i) ? cn_perms + (size_t) d * n * p : NULL;

      if (cn_model == 1) {

        // Taxa shuffle: each other column permuted across
        // the samples. cor(z_i, pi(x_j)) = sum_s z_i[s]
        // z_j[pi(s)], with z_j centred and of unit norm.
        for (int s = 0; s < n; s++) perm[s] = s;
        for (int j = 0; j < p; j++) {
          if (j == i) { out[j] = 1; continue; }
          for (int t = n - 1; t > 0; t--) {
            int u = (int) pcg32_bounded(&rng.pcg, (uint32_t) t + 1);
            int x = perm[t]; perm[t] = perm[u]; perm[u] = x;
          }
          if (tp) memcpy(tp + (size_t) j * n, perm, (size_t) n * sizeof(int));
          const double *zj = cn_z + (size_t) j * n;
          double cp = 0;
          for (int s = 0; s < n; s++) cp += zi[s] * zj[perm[s]];
          out[j] = zero_i ? 0 : cp;
        }
      }

      else {

        // Row shuffle: in each sample, the other columns'
        // non-zero values permuted among them (zeros stay).
        int *oth = perm + cn_nm;
        for (int s = 0; s < n; s++) {
          int m = 0;
          for (int j = 0; j < p; j++) {
            if (j == i) continue;
            double v = cn_x[(size_t) j * n + s];
            y[(size_t) j * n + s] = v;
            if (tp) tp[(size_t) s * p + j] = j;
            if (v != 0) oth[m++] = j;
          }
          for (int a = 0; a < m; a++) perm[a] = oth[a];
          for (int t = m - 1; t > 0; t--) {
            int u = (int) pcg32_bounded(&rng.pcg, (uint32_t) t + 1);
            int x = perm[t]; perm[t] = perm[u]; perm[u] = x;
          }
          // Column oth[a] takes the value of column perm[a].
          for (int a = 0; a < m; a++)
            y[(size_t) oth[a] * n + s] = cn_x[(size_t) perm[a] * n + s];
          if (tp) for (int a = 0; a < m; a++) tp[(size_t) s * p + oth[a]] = perm[a];
        }
        for (int j = 0; j < p; j++)
          out[j] = (j == i) ? 1 : (zero_i ? 0 : cor_with(zi, y + (size_t) j * n, n));
      }
    }

    // Medians over the draws, per feature (y, no longer
    // needed, is the scratch).
    double *col = cn_out + (size_t) i * p;
    for (int j = 0; j < p; j++) {
      for (int d = 0; d < D; d++) y[d] = buf[(size_t) d * p + j];
      col[j] = (j == i) ? 1 : median_of(y, D);
    }
  }

  return NULL;
}


//======================================================
// R interface.
//
// x:        the n x p matrix of relative abundances.
// model:    1 taxa shuffle, 2 row shuffle.
// draws:    draws per focal feature.
// seed:     the seed.
// trace:    a focal feature (0-based) whose permutations to
//           return, or -1.
// cpus:     threads.
//
// Returns the p x p matrix E, E[j, i] the expected
// correlation of feature j with focal feature i (diagonal
// 1). With trace >= 0, attribute "perms" holds that focal's
// permutations (0-based): for the taxa shuffle, an n x p x
// draws array, [s, j, d] the sample whose value of j sample
// s takes in draw d (column i unused); for the row shuffle,
// p x n x draws, [j, s, d] the feature whose value j takes
// in sample s (j itself where the value is 0; row i
// unused).
//======================================================
SEXP C_cohesion_null(SEXP sexp_x, SEXP sexp_model, SEXP sexp_draws, SEXP sexp_seed,
                     SEXP sexp_trace, SEXP sexp_cpus) {

  int n    = nrows(sexp_x);
  int p    = ncols(sexp_x);
  int D    = asInteger(sexp_draws);
  int cpus = asInteger(sexp_cpus);
  if (n < 2 || p < 2 || D < 1 || cpus < 1) error("Invalid arguments to C_cohesion_null()."); // # nocov

  cn_x     = REAL(sexp_x);
  cn_n     = n;
  cn_p     = p;
  cn_draws = D;
  cn_model = asInteger(sexp_model);
  cn_seed  = (uint64_t) asInteger(sexp_seed);
  cn_trace = asInteger(sexp_trace);

  // Centred columns of unit norm (0 for a column with no
  // variance).
  double *z = (double *) R_alloc((size_t) n * p, sizeof(double));
  for (int j = 0; j < p; j++) {
    const double *xj = cn_x + (size_t) j * n;
    double       *zj = z + (size_t) j * n;
    double mu = 0;
    for (int s = 0; s < n; s++) mu += xj[s];
    mu /= n;
    double ss = 0;
    for (int s = 0; s < n; s++) { zj[s] = xj[s] - mu; ss += zj[s] * zj[s]; }
    double nr = (ss > 0) ? sqrt(ss) : 0;
    for (int s = 0; s < n; s++) zj[s] = (nr > 0) ? zj[s] / nr : 0;
  }
  cn_z = z;

  SEXP res = PROTECT(allocMatrix(REALSXP, p, p));
  cn_out   = REAL(res);
  cn_perms = NULL;
  if (cn_trace >= 0) {
    SEXP sp = PROTECT(allocVector(INTSXP, (R_xlen_t) n * p * D));
    memset(INTEGER(sp), 0, (size_t) n * p * D * sizeof(int));
    setAttrib(res, install("perms"), sp);
    UNPROTECT(1);
    cn_perms = INTEGER(sp);
  }

  // Each task's room: the draws (D x p), the shuffled table
  // (n x p, also the medians' scratch, so at least D), and
  // two index vectors.
  cn_ny = (size_t) n * p;
  if (cn_ny < (size_t) D) cn_ny = (size_t) D;
  cn_nm   = n > p ? n : p;
  cn_wlen = ((size_t) D * p + cn_ny) * sizeof(double) + ((size_t) cn_nm + p) * sizeof(int);
  cn_wlen = (cn_wlen + 15) / 16 * 16;

  int nt = threads_for(cpus, (double) p * p * n * D, 2e5);
  if (nt > p) nt = p;
  cn_work = R_alloc((size_t) nt * cn_wlen, 1);

  run_parallel(cn_worker, nt, nt > 1 ? 100 : 1);

  UNPROTECT(1);
  return res;
}
