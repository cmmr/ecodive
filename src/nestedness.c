// Copyright (c) 2026 ecodive authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// Nestedness of a table (R/nestedness.r): NODF (Almeida-Neto et al. 2008)
// and its weighted form WNODF (Almeida-Neto & Ulrich 2011), observed and in
// null tables (null_models.c), for nodf(), weighted_nodf() and nodf_test().
//
// For rows a, b of the table with fills (counts of non-zero cells) F_a >
// F_b, the pair scores 100 k_ab / F_b, where k_ab counts the columns where
// both are present (NODF), or where x_a > x_b > 0 (WNODF; x_a >= x_b > 0
// with `wbinary`, as vegan's nestednodf() offers). With `order = TRUE` every
// pair with unequal fills is scored, larger fill first (the table sorted by
// decreasing fill, as vegan and FALCON sort it, makes the result
// order-free); with `order = FALSE` only pairs whose earlier row has the
// larger fill. Pairs with equal fills score 0. N_rows is the sum over the
// n (n - 1) / 2 pairs of rows (empty rows included, as vegan counts them)
// divided by their number; N_columns likewise; NODF divides the two sums
// by the number of pairs of both. These are the formulas of FALCON's NODF.R
// and WNODF.R (MIT; Stephen Beckett 2013) and of the order-free form in
// Mika Straka's nestedness_calculator (MIT, 2017; overlaps divided by the
// smaller degree where degrees differ). Their notices:
//
//   The MIT License (MIT)
//
//   Copyright (c) 2013 Stephen Beckett
//
//   Permission is hereby granted, free of charge, to any person obtaining a
//   copy of this software and associated documentation files (the
//   "Software"), to deal in the Software without restriction, including
//   without limitation the rights to use, copy, modify, merge, publish,
//   distribute, sublicense, and/or sell copies of the Software, and to
//   permit persons to whom the Software is furnished to do so, subject to
//   the following conditions:
//
//   The above copyright notice and this permission notice shall be included
//   in all copies or substantial portions of the Software.
//
//   THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS
//   OR IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF
//   MERCHANTABILITY, FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT.
//   IN NO EVENT SHALL THE AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY
//   CLAIM, DAMAGES OR OTHER LIABILITY, WHETHER IN AN ACTION OF CONTRACT,
//   TORT OR OTHERWISE, ARISING FROM, OUT OF OR IN CONNECTION WITH THE
//   SOFTWARE OR THE USE OR OTHER DEALINGS IN THE SOFTWARE.
//
//   MIT License
//
//   Copyright (c) 2017 Mika J. Straka
//
//   Permission is hereby granted, free of charge, to any person obtaining a
//   copy of this software and associated documentation files (the
//   "Software"), to deal in the Software without restriction, including
//   without limitation the rights to use, copy, modify, merge, publish,
//   distribute, sublicense, and/or sell copies of the Software, and to
//   permit persons to whom the Software is furnished to do so, subject to
//   the following conditions:
//
//   The above copyright notice and this permission notice shall be included
//   in all copies or substantial portions of the Software.
//
//   THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS
//   OR IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF
//   MERCHANTABILITY, FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT.
//   IN NO EVENT SHALL THE AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY
//   CLAIM, DAMAGES OR OTHER LIABILITY, WHETHER IN AN ACTION OF CONTRACT,
//   TORT OR OTHERWISE, ARISING FROM, OUT OF OR IN CONNECTION WITH THE
//   SOFTWARE OR THE USE OR OTHER DEALINGS IN THE SOFTWARE.
//
//
// Only co-occurring pairs
// -----------------------
// Rather than visiting all pairs, ecodive sums, for each row b,
//
//   S_b = sum over its columns j of #{rows a in column j that "beat" b},
//
// where a beats b when F_a > F_b (and, with `order = FALSE`, a comes
// first; for WNODF, x_aj > x_bj). Then sum_a k_ab = S_b, and N_rows'
// numerator is 100 sum_b S_b / F_b. Each column's counts take one sort of
// its entries and a sweep with a Fenwick tree (WNODF: over the ranks of the
// values; NODF with `order = FALSE`: over the fills), so a table costs
// O(nnz log n) rather than the O(sum of squared fills) of visiting every
// co-occurring pair. WNODF with `order = FALSE` (three conditions) counts by
// visiting the pairs within each column. Columns' counts likewise, over the
// rows. The counts are integers, so their sums are exact, and the sums of
// S_b / F_b run in row order: the same for any number of threads.
//
// Null tables
// -----------
// nodf_test() draws n_draws null tables (bnull_draw(), one PCG stream per
// draw, so any thread can draw any table) and scores each on the three
// statistics. With weights, the observed non-zero values are then dealt at
// random onto the null table's presences: freely, within rows, or within
// columns (vegan's r00_samp, r0_samp, c0_samp and swsh_samp ideas), from a
// second PCG stream of the draw (stream 2^62 + r). Threads claim draws one
// at a time; each draw's values go into its own slot.
//
// Almeida-Neto, M., Guimaraes, P., Guimaraes, P. R., Loyola, R. D., &
// Ulrich, W. (2008). A consistent metric for nestedness analysis in
// ecological systems: reconciling concept and measurement. Oikos, 117,
// 1227-1239.
//
// Almeida-Neto, M., & Ulrich, W. (2011). A straightforward computational
// approach for measuring nestedness using quantitative matrices.
// Environmental Modelling & Software, 26, 173-178.

#include "ecodive.h"

#define STOP(...) do { free_all(); error(__VA_ARGS__); } while (0)

#define SHUF_FREE 0
#define SHUF_ROWS 1
#define SHUF_COLS 2

// Brute force below this many entries in a line.
#define SMALL_LINE 24


//======================================================
// Settings and per-thread scratch.
//======================================================
typedef struct {
  int n, D;
  int weighted, given, wbinary;   // given: order = FALSE
} nd_opt_t;

typedef struct {
  // The table, by row (columns increasing) and by column (rows
  // increasing); eid: each entry's index into v[].
  int    *rpos, *rcol, *reid;    // n + 1, F, F
  int    *cpos, *crow, *ceid;    // D + 1, F, F
  int    *tpos, *trow, *teid;    // scratch for the first pass
  double *v;                     // F: the values (weighted)
  int     cap;                   // F allocated
  // Line kernels: m = max(n, D) + 1.
  int    *lf;                    // m: the line's entries' fills
  double *lx;                    // m: their values
  int    *lc;                    // m: their counts
  int    *lr;                    // m: value ranks
  int    *fen;                   // m + 1: Fenwick tree (all zero between uses)
  uint64_t *key;                 // m: sort keys
  int    *tmp;                   // m
  int64_t *S;                    // m: per-owner sums
} nd_ws_t;


static void nd_ws_init (nd_ws_t *ws, int n, int D, int F) {
  int m = (n > D ? n : D) + 1;
  ws->cap  = F;
  ws->rpos = (int *) R_alloc((size_t) n + 1, sizeof(int));
  ws->cpos = (int *) R_alloc((size_t) D + 1, sizeof(int));
  ws->tpos = (int *) R_alloc((size_t) n + 1, sizeof(int));
  ws->rcol = (int *) R_alloc((size_t) F + 1, sizeof(int));
  ws->reid = (int *) R_alloc((size_t) F + 1, sizeof(int));
  ws->crow = (int *) R_alloc((size_t) F + 1, sizeof(int));
  ws->ceid = (int *) R_alloc((size_t) F + 1, sizeof(int));
  ws->trow = (int *) R_alloc((size_t) F + 1, sizeof(int));
  ws->teid = (int *) R_alloc((size_t) F + 1, sizeof(int));
  ws->v    = (double *) R_alloc((size_t) F + 1, sizeof(double));
  ws->lf   = (int *)    R_alloc((size_t) m, sizeof(int));
  ws->lx   = (double *) R_alloc((size_t) m, sizeof(double));
  ws->lc   = (int *)    R_alloc((size_t) m, sizeof(int));
  ws->lr   = (int *)    R_alloc((size_t) m, sizeof(int));
  ws->fen  = (int *)    R_alloc((size_t) m + 1, sizeof(int));
  ws->key  = (uint64_t *) R_alloc((size_t) m, sizeof(uint64_t));
  ws->tmp  = (int *)    R_alloc((size_t) m, sizeof(int));
  ws->S    = (int64_t *) R_alloc((size_t) m, sizeof(int64_t));
  memset(ws->fen, 0, ((size_t) m + 1) * sizeof(int));
}

static double nd_ws_bytes (int n, int D, int F) {
  double m = (n > D ? n : D) + 1;
  return 4.0 * (n + D) * 2 + 36.0 * F + 48.0 * m;
}


// The views from F entries (row[e], col[e]): by column (rows increasing),
// then by row (columns increasing). Entry e keeps index e (into v[]).
static void nd_views (const nd_opt_t *o, nd_ws_t *ws, int F, const int *row, const int *col) {

  int n = o->n, D = o->D;
  int *tpos = ws->tpos, *cpos = ws->cpos, *rpos = ws->rpos;

  // Pass 1: by row, entries in their order.
  memset(tpos, 0, ((size_t) n + 1) * sizeof(int));
  for (int e = 0; e < F; e++) tpos[row[e] + 1]++;
  for (int i = 0; i < n; i++) tpos[i + 1] += tpos[i];
  for (int e = 0; e < F; e++) { int q = tpos[row[e]]++; ws->teid[q] = e; }
  for (int i = n; i > 0; i--) tpos[i] = tpos[i - 1];
  tpos[0] = 0;

  // Pass 2: by column, rows increasing.
  memset(cpos, 0, ((size_t) D + 1) * sizeof(int));
  for (int e = 0; e < F; e++) cpos[col[e] + 1]++;
  for (int f = 0; f < D; f++) cpos[f + 1] += cpos[f];
  for (int i = 0; i < n; i++)
    for (int q = tpos[i]; q < tpos[i + 1]; q++) {
      int e = ws->teid[q], p = cpos[col[e]]++;
      ws->crow[p] = i; ws->ceid[p] = e;
    }
  for (int f = D; f > 0; f--) cpos[f] = cpos[f - 1];
  cpos[0] = 0;

  // Pass 3: by row, columns increasing.
  memcpy(rpos, tpos, ((size_t) n + 1) * sizeof(int));
  for (int f = 0; f < D; f++)
    for (int p = cpos[f]; p < cpos[f + 1]; p++) {
      int e = ws->ceid[p], q = tpos[ws->crow[p]]++;
      ws->rcol[q] = f; ws->reid[q] = e;
    }
}



//======================================================
// One line's counts: lc[k] = #{l : l beats k}, for its K
// entries with fills lf[] and values lx[] (weighted), in
// owner order.
//======================================================

static int cmp_u64 (const void *a, const void *b) {
  uint64_t x = *(const uint64_t *) a, y = *(const uint64_t *) b;
  return (x > y) - (x < y);
}

static inline int beats (const nd_opt_t *o, const nd_ws_t *ws, int l, int k) {
  if (ws->lf[l] <= ws->lf[k]) return 0;
  if (o->given && l > k) return 0;
  if (o->weighted) return o->wbinary ? ws->lx[l] >= ws->lx[k] : ws->lx[l] > ws->lx[k];
  return 1;
}

static inline void fen_add (int *fen, int m, int i, int v) {
  for (i++; i <= m; i += i & -i) fen[i] += v;
}
static inline int fen_sum (const int *fen, int i) {  // entries 0 .. i - 1
  int s = 0;
  for (; i > 0; i -= i & -i) s += fen[i];
  return s;
}

static void line_counts (const nd_opt_t *o, nd_ws_t *ws, int K, int maxfill) {

  int *lc = ws->lc, *lf = ws->lf;

  if (K < SMALL_LINE || (o->weighted && o->given)) {
    for (int k = 0; k < K; k++) {
      int c = 0;
      for (int l = 0; l < K; l++) c += beats(o, ws, l, k);
      lc[k] = c;
    }
    return;
  }

  uint64_t *key = ws->key;

  if (!o->weighted && !o->given) {
    // The number of fills above each: sort the fills.
    for (int k = 0; k < K; k++) key[k] = (uint64_t) lf[k];
    qsort(key, (size_t) K, sizeof(uint64_t), cmp_u64);
    for (int k = 0; k < K; k++) {
      // Entries with fill <= lf[k]: upper bound.
      int lo = 0, hi = K;
      while (lo < hi) { int mid = (lo + hi) / 2; if (key[mid] <= (uint64_t) lf[k]) lo = mid + 1; else hi = mid; }
      lc[k] = K - lo;
    }
    return;
  }

  int *fen = ws->fen;

  if (!o->weighted) {
    // order = FALSE: earlier entries with a larger fill, by a sweep with a
    // Fenwick tree over the fills (1 .. maxfill).
    for (int k = 0; k < K; k++) {
      lc[k] = k - fen_sum(fen, lf[k] + 1);
      fen_add(fen, maxfill + 1, lf[k], 1);
    }
    for (int k = 0; k < K; k++) fen_add(fen, maxfill + 1, lf[k], -1);
    return;
  }

  // WNODF, order = TRUE: the values' ranks (ties equal), then entries by
  // decreasing fill, a group of equal fills at a time, counting the larger
  // fills' entries with larger (or equal) values.
  int *lr = ws->lr;
  double *lx = ws->lx;
  {
    // Sort by value: the values' order is that of their bits (all > 0).
    for (int k = 0; k < K; k++) {
      uint64_t b;
      memcpy(&b, lx + k, sizeof(b));
      key[k] = b;
    }
    qsort(key, (size_t) K, sizeof(uint64_t), cmp_u64);
    int R = 0;
    for (int k = 0; k < K; k++) if (k == 0 || key[k] != key[k - 1]) key[R++] = key[k];
    for (int k = 0; k < K; k++) {
      uint64_t b;
      memcpy(&b, lx + k, sizeof(b));
      int lo = 0, hi = R;
      while (lo < hi) { int mid = (lo + hi) / 2; if (key[mid] < b) lo = mid + 1; else hi = mid; }
      lr[k] = lo;   // 0 .. R - 1
    }
    for (int k = 0; k < K; k++)
      key[k] = ((uint64_t) (uint32_t) (INT_MAX - lf[k]) << 32) | (uint32_t) k;
    qsort(key, (size_t) K, sizeof(uint64_t), cmp_u64);
    int in = 0;
    for (int g = 0; g < K; ) {
      int h = g, f = lf[(uint32_t) key[g]];
      while (h < K && lf[(uint32_t) key[h]] == f) h++;
      for (int t = g; t < h; t++) {
        int k = (int) (uint32_t) key[t];
        lc[k] = in - fen_sum(fen, o->wbinary ? lr[k] : lr[k] + 1);
      }
      for (int t = g; t < h; t++) fen_add(fen, R, lr[(uint32_t) key[t]], 1);
      in += h - g;
      g = h;
    }
    for (int k = 0; k < K; k++) fen_add(fen, R, lr[k], -1);
  }
}



//======================================================
// The statistics of the table in ws's views: out[0] NODF,
// out[1] samples' (rows') part, out[2] features' part.
//======================================================
static void nd_score (const nd_opt_t *o, nd_ws_t *ws, double *out) {

  int n = o->n, D = o->D;
  const int *rpos = ws->rpos, *cpos = ws->cpos;
  int64_t *S = ws->S;
  double sum[2];

  for (int dim = 0; dim < 2; dim++) {
    // dim 0: pairs of rows, counted along the columns; dim 1: pairs of
    // columns, along the rows.
    int        n_own  = dim == 0 ? n : D;
    int        n_line = dim == 0 ? D : n;
    const int *opos   = dim == 0 ? rpos : cpos;      // owners' fills
    const int *lpos   = dim == 0 ? cpos : rpos;
    const int *lown   = dim == 0 ? ws->crow : ws->rcol;
    const int *leid   = dim == 0 ? ws->ceid : ws->reid;
    int maxfill = 0;
    for (int a = 0; a < n_own; a++) {
      S[a] = 0;
      if (opos[a + 1] - opos[a] > maxfill) maxfill = opos[a + 1] - opos[a];
    }

    for (int j = 0; j < n_line; j++) {
      int p0 = lpos[j], K = lpos[j + 1] - p0;
      if (K < 2) continue;
      for (int k = 0; k < K; k++) {
        int a = lown[p0 + k];
        ws->lf[k] = opos[a + 1] - opos[a];
        if (o->weighted) ws->lx[k] = ws->v[leid[p0 + k]];
      }
      line_counts(o, ws, K, maxfill);
      for (int k = 0; k < K; k++) S[lown[p0 + k]] += ws->lc[k];
    }

    double s = 0;
    for (int a = 0; a < n_own; a++)
      if (S[a]) s += (double) S[a] / (opos[a + 1] - opos[a]);
    sum[dim] = s;
  }

  double pr = (double) n * (n - 1) / 2, pc = (double) D * (D - 1) / 2;
  out[1] = pr > 0 ? 100 * sum[0] / pr : NA_REAL;
  out[2] = pc > 0 ? 100 * sum[1] / pc : NA_REAL;
  out[0] = pr + pc > 0 ? 100 * (sum[0] + sum[1]) / (pr + pc) : NA_REAL;
}



//======================================================
// The observed table.
//======================================================
typedef struct {
  int     n, D, F;
  int    *rpos, *ridx;   // presences by row (CSR), columns increasing
  double *rval;          // their values
  double *cval;          // the values by column (rows increasing)
  int    *cpos;
} nd_table_t;

static void nd_read (SEXP sexp_counts, SEXP sexp_margin, nd_table_t *t) {

  init_n_ptrs(20);
  ecomatrix_t *em = new_ecomatrix(sexp_counts, sexp_margin);
  int n = em->n_samples, D = em->n_otus, F = 0;
  for (int e = 0; e < em->nnz; e++) {
    double x = em->val_vec[e];
    if (ISNAN(x) || !R_FINITE(x)) STOP("`counts` must not contain NA, NaN, or infinite values.");
    if (x < 0)                    STOP("`counts` must not contain negative values.");
    if (x > 0) F++;
  }
  t->n = n; t->D = D; t->F = F;
  t->rpos = (int *)    R_alloc((size_t) n + 1, sizeof(int));
  t->ridx = (int *)    R_alloc((size_t) F + 1, sizeof(int));
  t->rval = (double *) R_alloc((size_t) F + 1, sizeof(double));
  int k = 0;
  t->rpos[0] = 0;
  for (int i = 0; i < n; i++) {
    for (int e = em->pos_vec[i]; e < em->pos_vec[i + 1]; e++)
      if (em->val_vec[e] > 0) { t->ridx[k] = em->otu_vec[e]; t->rval[k++] = em->val_vec[e]; }
    t->rpos[i + 1] = k;
  }
  free_all();

  // Columns increasing within each row (insertion sort: usually sorted).
  for (int i = 0; i < n; i++)
    for (int e = t->rpos[i] + 1; e < t->rpos[i + 1]; e++) {
      int c = t->ridx[e]; double x = t->rval[e]; int q = e;
      while (q > t->rpos[i] && t->ridx[q - 1] > c) {
        t->ridx[q] = t->ridx[q - 1]; t->rval[q] = t->rval[q - 1]; q--;  // # nocov: ecomatrix.c sorts
      }
      t->ridx[q] = c; t->rval[q] = x;
    }

  // The values by column.
  t->cpos = (int *)    R_alloc((size_t) D + 1, sizeof(int));
  t->cval = (double *) R_alloc((size_t) F + 1, sizeof(double));
  int *fill = (int *) R_alloc((size_t) D + 1, sizeof(int));
  memset(t->cpos, 0, ((size_t) D + 1) * sizeof(int));
  for (int e = 0; e < F; e++) t->cpos[t->ridx[e] + 1]++;
  for (int f = 0; f < D; f++) t->cpos[f + 1] += t->cpos[f];
  memcpy(fill, t->cpos, (size_t) D * sizeof(int));
  for (int e = 0; e < F; e++) t->cval[fill[t->ridx[e]]++] = t->rval[e];
}


// The observed table into ws's views (entries in CSR order).
static void nd_load_observed (const nd_opt_t *o, const nd_table_t *t, nd_ws_t *ws,
                              int *row, int *col) {
  for (int i = 0; i < t->n; i++)
    for (int e = t->rpos[i]; e < t->rpos[i + 1]; e++) { row[e] = i; col[e] = t->ridx[e]; }
  nd_views(o, ws, t->F, row, col);
  memcpy(ws->v, t->rval, (size_t) t->F * sizeof(double));
}


static void unpack_settings (SEXP w, SEXP ord, SEXP wb, nd_opt_t *o) {
  o->weighted = asLogical(w);
  o->given    = !asLogical(ord);
  o->wbinary  = asLogical(wb);
}


//======================================================
// R interface: the observed statistics. counts, margin
// (as ecomatrix.c), weighted, order, wbinary. Returns
// list(stat = c(nodf, samples, features), row_fill,
// col_fill, row_total, col_total, cell_row, cell_col,
// cell_val) with the cells 1-based, by row.
//======================================================
SEXP C_nodf (SEXP sexp_counts, SEXP sexp_margin, SEXP sexp_weighted, SEXP sexp_order,
             SEXP sexp_wbinary) {

  nd_table_t t;
  nd_read(sexp_counts, sexp_margin, &t);
  int n = t.n, D = t.D, F = t.F;

  nd_opt_t o;
  o.n = n; o.D = D;
  unpack_settings(sexp_weighted, sexp_order, sexp_wbinary, &o);

  nd_ws_t ws;
  nd_ws_init(&ws, n, D, F);
  int *row = (int *) R_alloc((size_t) F + 1, sizeof(int));
  int *col = (int *) R_alloc((size_t) F + 1, sizeof(int));
  nd_load_observed(&o, &t, &ws, row, col);

  SEXP result = PROTECT(allocVector(VECSXP, 8));
  SEXP stat   = allocVector(REALSXP, 3);
  SET_VECTOR_ELT(result, 0, stat);
  nd_score(&o, &ws, REAL(stat));

  SEXP rf = allocVector(INTSXP, n);  SET_VECTOR_ELT(result, 1, rf);
  SEXP cf = allocVector(INTSXP, D);  SET_VECTOR_ELT(result, 2, cf);
  SEXP rt = allocVector(REALSXP, n); SET_VECTOR_ELT(result, 3, rt);
  SEXP ct = allocVector(REALSXP, D); SET_VECTOR_ELT(result, 4, ct);
  SEXP ci = allocVector(INTSXP, F);  SET_VECTOR_ELT(result, 5, ci);
  SEXP cj = allocVector(INTSXP, F);  SET_VECTOR_ELT(result, 6, cj);
  SEXP cx = allocVector(REALSXP, F); SET_VECTOR_ELT(result, 7, cx);
  for (int f = 0; f < D; f++) { INTEGER(cf)[f] = t.cpos[f + 1] - t.cpos[f]; REAL(ct)[f] = 0; }
  for (int i = 0; i < n; i++) {
    double s = 0;
    INTEGER(rf)[i] = t.rpos[i + 1] - t.rpos[i];
    for (int e = t.rpos[i]; e < t.rpos[i + 1]; e++) {
      s += t.rval[e];
      REAL(ct)[t.ridx[e]] += t.rval[e];
      INTEGER(ci)[e] = i + 1; INTEGER(cj)[e] = t.ridx[e] + 1; REAL(cx)[e] = t.rval[e];
    }
    REAL(rt)[i] = s;
  }

  SEXP names = PROTECT(allocVector(STRSXP, 8));
  const char *nms[] = { "stat", "row_fill", "col_fill", "row_total", "col_total",
                        "cell_row", "cell_col", "cell_val" };
  for (int k = 0; k < 8; k++) SET_STRING_ELT(names, k, mkChar(nms[k]));
  setAttrib(result, R_NamesSymbol, names);
  UNPROTECT(2);
  return result;
}



//======================================================
// Null tables.
//======================================================
static struct {
  const nd_opt_t   *o;
  const nd_table_t *t;
  const bnull_t    *bn;
  bnull_ws_t       *bws;      // per thread
  nd_ws_t          *ws;       // per thread
  double          **buf;      // per thread: F values to shuffle
  int               shuffle;
  uint64_t          seed;
  const double    **tab_ptr;  // supplied tables (n x D each), or NULL
  int               r0, nr, next;
  double           *vals;     // n_draws x 3, by draw
  int              *failed;   // per draw
  int              *greedy;   // per draw: quasiswap took greedy steps
} nn_;


// Null table r into thread i's views (and values).
static int nn_table (int thread_i, int r) {

  const nd_opt_t   *o = nn_.o;
  const nd_table_t *t = nn_.t;
  nd_ws_t    *ws  = nn_.ws + thread_i;
  bnull_ws_t *bws = nn_.bws + thread_i;
  int n = o->n, D = o->D;

  if (nn_.tab_ptr) {
    // A supplied table: its non-zero cells, by row.
    const double *tv = nn_.tab_ptr[r];
    int F = 0;
    for (int i = 0; i < n; i++)
      for (int f = 0; f < D; f++) if (tv[(size_t) f * n + i] > 0) F++;
    if (F > ws->cap) return -1;
    double *buf = nn_.buf[thread_i];
    F = 0;
    for (int i = 0; i < n; i++)
      for (int f = 0; f < D; f++) {
        double x = tv[(size_t) f * n + i];
        if (x > 0) { bws->row[F] = i; bws->col[F] = f; buf[F++] = x; }
      }
    nd_views(o, ws, F, bws->row, bws->col);
    memcpy(ws->v, buf, (size_t) F * sizeof(double));
    return 0;
  }

  int failed = bnull_draw(nn_.bn, bws, nn_.seed, (uint64_t) r);
  int F = t->F;
  nd_views(o, ws, F, bws->row, bws->col);

  if (o->weighted) {
    // The observed values dealt onto the presences, from a stream of the
    // draw's own.
    rng_t rng;
    rng_seed(&rng, nn_.seed, ((uint64_t) 1 << 62) | (uint64_t) r);
    double *buf = nn_.buf[thread_i];
    #define SHUFFLE(x, k) do { for (int a_ = (k) - 1; a_ > 0; a_--) { \
        int b_ = (int) rng_below(&rng, (uint64_t) a_ + 1);            \
        double y_ = (x)[a_]; (x)[a_] = (x)[b_]; (x)[b_] = y_; } } while (0)
    if (nn_.shuffle == SHUF_COLS) {
      memcpy(buf, t->cval, (size_t) F * sizeof(double));
      for (int f = 0; f < D; f++) {
        int p0 = ws->cpos[f], k = ws->cpos[f + 1] - p0;
        SHUFFLE(buf + p0, k);
        for (int p = 0; p < k; p++) ws->v[ws->ceid[p0 + p]] = buf[p0 + p];
      }
    }
    else {
      memcpy(buf, t->rval, (size_t) F * sizeof(double));
      if (nn_.shuffle == SHUF_ROWS) {
        for (int i = 0; i < n; i++) {
          int q0 = ws->rpos[i], k = ws->rpos[i + 1] - q0;
          SHUFFLE(buf + q0, k);
        }
      }
      else SHUFFLE(buf, F);
      for (int q = 0; q < F; q++) ws->v[ws->reid[q]] = buf[q];
    }
    #undef SHUFFLE
  }
  return failed;
}


static void *nn_worker (void *arg) {
  int thread_i = ((worker_t *) arg)->i;
  for (;;) {
    int b = __atomic_fetch_add(&nn_.next, 1, __ATOMIC_RELAXED);
    if (b >= nn_.nr) break;
    int r = nn_.r0 + b;
    int failed = nn_table(thread_i, r);
    nn_.failed[r] = failed;
    nn_.greedy[r] = !nn_.tab_ptr && nn_.bn->model == BNULL_QUASISWAP && nn_.bws[thread_i].cws.greedy;
    double *out = nn_.vals + (size_t) r * 3;
    if (failed) { out[0] = out[1] = out[2] = NA_REAL; continue; }
    nd_score(nn_.o, nn_.ws + thread_i, out);
  }
  return NULL;
}


// The model's default n_swaps (n_swaps < 0), at least 1000: enough for the
// null mean and sd of NODF to settle on test tables (60 x 357, 200 x 278,
// 400 x 1398; plans/nestedness.md), where FALCON's 5 n curveball trades,
// 2 F independent swaps or 500 F trial swaps were not.
static int default_swaps (int model, int n, int F) {
  double s = 0;
  switch (model) {
    case BNULL_CURVEBALL:  s = 20.0 * n;   break;
    case BNULL_IND_SWAP:   s = 10.0 * F;   break;
    case BNULL_TRIAL_SWAP: s = 1000.0 * F; break;
    default: break;
  }
  if (s < 1000) s = 1000;
  return s > INT_MAX ? INT_MAX : (int) s;
}


// Shared setup of the test and of the null-table hook.
static void nn_setup (const nd_table_t *t, int model, int n_swaps, bnull_t *bn) {
  if (model == BNULL_QUASISWAP && (double) t->n * t->D > INT_MAX)
    error("quasiswap needs n x D below %d cells.", INT_MAX);  // # nocov
  bnull_init(bn, model, t->n, t->D, t->rpos, t->ridx, n_swaps);
}


//======================================================
// R interface: the test. counts, margin, weighted,
// order, wbinary; model (BNULL_*), shuffle (SHUF_*, used
// when weighted), n_draws, n_swaps (< 0: the model's
// default), seed, cpus; tables: NULL or a list of
// n_draws numeric n x D null tables used instead.
// Returns list(obs, null (n_draws x 3), n_swaps, nested,
// n_failed, n_greedy).
//======================================================
SEXP C_nodf_test (
    SEXP sexp_counts, SEXP sexp_margin, SEXP sexp_weighted, SEXP sexp_order,
    SEXP sexp_wbinary, SEXP sexp_model, SEXP sexp_shuffle, SEXP sexp_n_draws,
    SEXP sexp_n_swaps, SEXP sexp_seed, SEXP sexp_cpus, SEXP sexp_tables ) {

  int model   = asInteger(sexp_model);
  int R       = asInteger(sexp_n_draws);
  int n_swaps = asInteger(sexp_n_swaps);
  int n_thr   = asInteger(sexp_cpus);
  if (n_thr < 1) n_thr = 1;
  if (R < 1 || model < BNULL_R00 || model > BNULL_TRIAL_SWAP)
    error("Invalid arguments to C_nodf_test().");  // # nocov

  nd_table_t t;
  nd_read(sexp_counts, sexp_margin, &t);
  int n = t.n, D = t.D, F = t.F;

  nd_opt_t o;
  o.n = n; o.D = D;
  unpack_settings(sexp_weighted, sexp_order, sexp_wbinary, &o);

  if (n_swaps < 0) n_swaps = default_swaps(model, n, F);
  int both = model >= BNULL_CURVEBALL;
  int nested = both ? null_all_nested(n, D, t.rpos, t.ridx) : 0;

  bnull_t bn;
  nn_setup(&t, model, n_swaps, &bn);

  // Supplied tables.
  const double **tab_ptr = NULL;
  int cap = F;
  if (!isNull(sexp_tables)) {
    if (LENGTH(sexp_tables) != R) error("`tables` must hold n_draws tables.");  // # nocov
    tab_ptr = (const double **) R_alloc((size_t) R, sizeof(double *));
    for (int r = 0; r < R; r++) {
      SEXP x = VECTOR_ELT(sexp_tables, r);
      if (TYPEOF(x) != REALSXP || XLENGTH(x) != (R_xlen_t) n * D)
        error("Each null table must be a numeric matrix of the table's size.");  // # nocov
      tab_ptr[r] = REAL(x);
      int k = 0;
      for (R_xlen_t c = 0; c < XLENGTH(x); c++) if (REAL(x)[c] > 0) k++;
      if (k > cap) cap = k;
    }
  }

  // Threads: as many as the work and memory allow (2 GB of scratch).
  double per_thr = bnull_ws_bytes(model, n, D, cap) + nd_ws_bytes(n, D, cap) + 8.0 * cap;
  int nt = threads_for(n_thr, (double) R * ((double) F * 10 + n + D), 2e5);
  if (nt > R) nt = R;
  double lim = floor(2147483648.0 / per_thr);
  if (lim < 1) lim = 1;
  if (nt > lim) nt = (int) lim;

  nn_.o = &o; nn_.t = &t; nn_.bn = &bn;
  nn_.shuffle = asInteger(sexp_shuffle);
  nn_.seed    = (uint64_t) (int64_t) asInteger(sexp_seed);
  nn_.tab_ptr = tab_ptr;
  nn_.bws = (bnull_ws_t *) R_alloc((size_t) nt, sizeof(bnull_ws_t));
  nn_.ws  = (nd_ws_t *)    R_alloc((size_t) nt, sizeof(nd_ws_t));
  nn_.buf = (double **)    R_alloc((size_t) nt, sizeof(double *));
  for (int k = 0; k < nt; k++) {
    if (tab_ptr) {
      bnull_t b0 = bn; b0.F = cap; b0.model = BNULL_R0;  // row / col arrays only
      bnull_ws_init(&b0, nn_.bws + k);
    }
    else bnull_ws_init(&bn, nn_.bws + k);
    nd_ws_init(nn_.ws + k, n, D, cap);
    nn_.buf[k] = (double *) R_alloc((size_t) cap + 1, sizeof(double));
  }
  nn_.failed = (int *) R_alloc((size_t) R, sizeof(int));
  nn_.greedy = (int *) R_alloc((size_t) R, sizeof(int));

  SEXP result = PROTECT(allocVector(VECSXP, 6));
  SEXP obs    = allocVector(REALSXP, 3);
  SET_VECTOR_ELT(result, 0, obs);
  SEXP null   = allocMatrix(REALSXP, R, 3);
  SET_VECTOR_ELT(result, 1, null);
  nn_.vals = (double *) R_alloc((size_t) R * 3, sizeof(double));

  // The observed statistics, through the same code.
  {
    int *row = (int *) R_alloc((size_t) F + 1, sizeof(int));
    int *col = (int *) R_alloc((size_t) F + 1, sizeof(int));
    nd_load_observed(&o, &t, nn_.ws, row, col);
    nd_score(&o, nn_.ws, REAL(obs));
  }

  int round = 8 * nt;
  if (round < 16) round = 16;
  for (int r0 = 0; r0 < R; r0 += round) {
    nn_.r0   = r0;
    nn_.nr   = r0 + round <= R ? round : R - r0;
    nn_.next = 0;
    run_parallel(nn_worker, nt, nt > 1 ? 1000 : 1);
    if (user_interrupted()) {  // # nocov start: needs a user interrupt
      UNPROTECT(1);
      error("Interrupted.");
    }                          // # nocov end
  }

  int n_failed = 0, n_greedy = 0;
  for (int r = 0; r < R; r++) {
    if (nn_.failed[r] < 0) error("A null table has more presences than expected.");  // # nocov
    n_failed += nn_.failed[r];
    n_greedy += nn_.greedy[r];
    for (int k = 0; k < 3; k++) REAL(null)[(size_t) k * R + r] = nn_.vals[(size_t) r * 3 + k];
  }

  SET_VECTOR_ELT(result, 2, ScalarInteger(n_swaps));
  SET_VECTOR_ELT(result, 3, ScalarLogical(nested));
  SET_VECTOR_ELT(result, 4, ScalarInteger(n_failed));
  SET_VECTOR_ELT(result, 5, ScalarInteger(n_greedy));
  SEXP names = PROTECT(allocVector(STRSXP, 6));
  const char *nms[] = { "obs", "null", "n_swaps", "nested", "n_failed", "n_greedy" };
  for (int k = 0; k < 6; k++) SET_STRING_ELT(names, k, mkChar(nms[k]));
  setAttrib(result, R_NamesSymbol, names);
  UNPROTECT(2);
  return result;
}



//======================================================
// R interface: null tables, for the tests. As
// C_nodf_test()'s first arguments, and stall (> 0: the
// quasiswap's proposals before greedy steps); returns a
// list of n_draws n x D numeric matrices (0/1, or the
// values dealt when weighted), with attribute "greedy":
// how many took greedy steps.
//======================================================
SEXP C_nodf_null_tables (
    SEXP sexp_counts, SEXP sexp_margin, SEXP sexp_weighted, SEXP sexp_model,
    SEXP sexp_shuffle, SEXP sexp_n_draws, SEXP sexp_n_swaps, SEXP sexp_seed,
    SEXP sexp_stall ) {

  int model   = asInteger(sexp_model);
  int R       = asInteger(sexp_n_draws);
  int n_swaps = asInteger(sexp_n_swaps);

  nd_table_t t;
  nd_read(sexp_counts, sexp_margin, &t);
  int n = t.n, D = t.D, F = t.F;

  nd_opt_t o;
  o.n = n; o.D = D;
  o.weighted = asLogical(sexp_weighted); o.given = 0; o.wbinary = 0;
  if (n_swaps < 0) n_swaps = default_swaps(model, n, F);

  bnull_t bn;
  nn_setup(&t, model, n_swaps, &bn);
  if (asReal(sexp_stall) > 0) bn.cn.stall = asReal(sexp_stall);
  bnull_ws_t bws;
  nd_ws_t ws;
  bnull_ws_init(&bn, &bws);
  nd_ws_init(&ws, n, D, F);
  double *buf = (double *) R_alloc((size_t) F + 1, sizeof(double));

  nn_.o = &o; nn_.t = &t; nn_.bn = &bn; nn_.bws = &bws; nn_.ws = &ws; nn_.buf = &buf;
  nn_.shuffle = asInteger(sexp_shuffle);
  nn_.seed    = (uint64_t) (int64_t) asInteger(sexp_seed);
  nn_.tab_ptr = NULL;

  SEXP result = PROTECT(allocVector(VECSXP, R));
  int n_greedy = 0;
  for (int r = 0; r < R; r++) {
    nn_table(0, r);
    if (model == BNULL_QUASISWAP) n_greedy += bws.cws.greedy;
    SEXP m = allocMatrix(REALSXP, n, D);
    SET_VECTOR_ELT(result, r, m);
    memset(REAL(m), 0, (size_t) n * D * sizeof(double));
    for (int i = 0; i < n; i++)
      for (int q = ws.rpos[i]; q < ws.rpos[i + 1]; q++)
        REAL(m)[(size_t) ws.rcol[q] * n + i] = o.weighted ? ws.v[ws.reid[q]] : 1;
  }
  SEXP greedy = PROTECT(ScalarInteger(n_greedy));
  setAttrib(result, install("greedy"), greedy);
  UNPROTECT(2);
  return result;
}
