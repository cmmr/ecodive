// Copyright (c) 2026 ecodive authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// Null models for count tables: random tables that keep some of an observed
// table's margins, drawn from ecodive's PCG streams (rng_dist.c), for
// niche_breadth_test() (R/niche_breadth.r). Shared with the planned binary
// models of nodf_test() (plans/nestedness.md), which add their generators
// here.
//
//   r2dtable         Both margins: every sample's depth and every feature's
//                    total. Uniform over the ways of dealing the reads (a
//                    random permutation of their feature labels), so the
//                    table follows the multiple hypergeometric distribution,
//                    as R's r2dtable() (Patefield 1981) does; the draws
//                    differ from R's.
//   quasiswap_count  Both margins and the fill (the number of non-zero
//                    cells): an r2dtable table whose fill is then restored by
//                    2 x 2 moves that keep the margins (Miklos & Podani
//                    2004's quasiswap idea, for counts), as vegan's
//                    'quasiswap_count' describes it. Written from vegan's
//                    documentation only (commsim.Rd, permatfull.Rd; vegan is
//                    GPL), never its code.
//
// The random table. Features are dealt in turn, largest total first; a
// feature with c reads, given each sample's remaining capacity r_s (reads not
// yet dealt; R = their sum), puts x_s ~ Hypergeometric(good = r_s, bad =
// R_after, sample = c remaining) reads in sample s, where R_after is the
// capacity of the samples after s, until its reads run out. Once features
// are small (c log2 n < n), their reads are dealt one at a time instead,
// each to a sample chosen with probability r_s / R (a Fenwick tree over the
// capacities). Both are exact draws from the same distribution, whatever
// the order.
//
// The fill restoration (quasiswap_count). While the table's fill F differs
// from the observed F0, propose a 2 x 2 submatrix and one of its diagonals
// by picking two non-zero cells P (feature f1, sample s1) and Q (f2, s2)
// uniformly from a list of the non-zero cells (rejected if they share a
// feature or a sample); the other diagonal is U = (f1, s2), V = (f2, s1).
// The move takes d = min(P, Q) reads from P and Q and adds them to U and V
// (margins unchanged), emptying P or Q or both. It is acceptable if it
// doesn't take the fill further from F0: |F' - F0| <= |F - F0|, so moves
// that keep the fill are made too, and a move may overshoot F0 by one (two
// cells emptied at once). When the other diagonal's move (with U, V > 0) is
// acceptable as well, this one is made half the time (the other is made
// when U and V are proposed). Every (submatrix, diagonal) with non-zero
// cells is proposed with the same probability, so this is the same as
// inspecting uniformly random 2 x 2 submatrices and making one of their
// acceptable moves at random. This is vegan's rule, settled on its
// outputs: the distribution of its final tables, for every table with the
// margins of small examples, matched these moves' exact absorption
// probabilities (and not those of stricter variants); see
// plans/niche_breadth.md.
//
// Raising the fill by min(P, Q) can't fill a last empty cell (that needs
// two empty cells on one diagonal), nor leave 2 x a permutation matrix of a
// binary table, so vegan never finishes on, e.g., a table with no zeros.
// When the fill must rise and no move has changed it in 20 F^2 proposals
// (far more than any move that exists takes to come up), moves of d = 1
// read are made instead until the fill changes.
//
// It stops when F = F0, or, after a long run of
// proposals without a change of fill, gives up on that table (reported).
// The tables keep both margins and the fill, but are not uniform over such
// tables (nor are vegan's).
//
// The table is dense and by feature: map[f * n + s] holds feature f's count
// in sample s, so the swaps can read any cell and a feature's column is
// contiguous for computing statistics.
//
// Miklos, I., & Podani, J. (2004). Randomization of presence-absence
// matrices: comments and new algorithms. Ecology, 85, 86-92.
//
// Patefield, W. M. (1981). Algorithm AS 159: an efficient method of
// generating random R x C tables with given row and column totals. Applied
// Statistics, 30, 91-97.

#include "ecodive.h"


//======================================================
// Setup: margins, and the order features are dealt in.
//======================================================

static int cmp_total_desc (const void *a, const void *b, const int *total) {
  int fa = *(const int *) a, fb = *(const int *) b;
  if (total[fa] != total[fb]) return total[fa] > total[fb] ? -1 : 1;
  return fa < fb ? -1 : (fa > fb);
}

// Sorts features by decreasing total (ties by index): insertion into a
// counting order would do, but D log D is small beside a draw.
static const int *sort_total;
static int cmp_sort (const void *a, const void *b) { return cmp_total_desc(a, b, sort_total); }


// n samples, D features; depth[n] and total[D] (int, >= 0), fill F0.
// Allocates with R_alloc().
void cnull_init (cnull_t *cn, int model, int n, int D, const int *depth,
                 const int *total, int fill) {

  cn->model = model;
  cn->n     = n;
  cn->D     = D;
  cn->depth = depth;
  cn->total = total;
  cn->fill  = fill;
  cn->N     = 0;
  for (int s = 0; s < n; s++) cn->N += depth[s];

  int *ord = (int *) R_alloc((size_t) D + 1, sizeof(int));
  for (int f = 0; f < D; f++) ord[f] = f;
  sort_total = total;
  qsort(ord, (size_t) D, sizeof(int), cmp_sort);
  cn->forder = ord;

  // Features with c log2 n >= n are dealt by conditional hypergeometric
  // draws over the samples; the rest one read at a time.
  double lg = log2((double) (n > 1 ? n : 2));
  int big = 0;
  while (big < D && (double) total[ord[big]] * lg >= n) big++;
  cn->n_big = big;

  cn->max_fails = 1000000.0 + 50.0 * (double) n * D;
}


// Scratch for one thread: the table and the lists the moves need.
void cnull_ws_init (const cnull_t *cn, cnull_ws_t *ws) {
  size_t nD = (size_t) cn->n * cn->D;
  ws->map = (int *)     R_alloc(nD + 1, sizeof(int));
  ws->cap = (int64_t *) R_alloc((size_t) cn->n + 1, sizeof(int64_t));
  ws->fen = (int64_t *) R_alloc((size_t) cn->n + 1, sizeof(int64_t));
  ws->pos = NULL;
  ws->nz  = NULL;
  if (cn->model == CNULL_QUASISWAP) {
    ws->pos = (int *)      R_alloc(nD + 1, sizeof(int));
    ws->nz  = (uint64_t *) R_alloc(nD + 1, sizeof(uint64_t));
  }
}


// Bytes of scratch per thread.
double cnull_ws_bytes (int model, int n, int D) {
  double nD = (double) n * D;
  return nD * (model == CNULL_QUASISWAP ? 16.0 : 4.0) + 16.0 * n + 4.0 * D;
}



//======================================================
// r2dtable.
//======================================================

// The Fenwick tree over cap[0 .. n-1]: fen[1 .. n].
static void fen_build (int64_t *fen, const int64_t *cap, int n) {
  fen[0] = 0;
  for (int i = 1; i <= n; i++) fen[i] = cap[i - 1];
  for (int i = 1; i <= n; i++) {
    int j = i + (i & -i);
    if (j <= n) fen[j] += fen[i];
  }
}

// The sample holding read u (0 <= u < the total), i.e. the smallest s with
// cap[0] + ... + cap[s] > u.
static int fen_find (const int64_t *fen, int n, int top, int64_t u) {
  int i = 0;
  for (int step = top; step > 0; step >>= 1) {
    int j = i + step;
    if (j <= n && fen[j] <= u) { i = j; u -= fen[j]; }
  }
  return i;   // 0-based sample index
}

static void fen_dec (int64_t *fen, int n, int s) {
  for (int i = s + 1; i <= n; i += i & -i) fen[i]--;
}


static void r2dtable (const cnull_t *cn, cnull_ws_t *ws, rng_t *rng) {

  int n = cn->n, D = cn->D;
  int     *map = ws->map;
  int64_t *cap = ws->cap;
  int64_t  R   = cn->N;

  memset(map, 0, (size_t) n * D * sizeof(int));
  for (int s = 0; s < n; s++) cap[s] = cn->depth[s];

  // Large features: conditional hypergeometric draws over the samples.
  for (int k = 0; k < cn->n_big; k++) {
    int     f   = cn->forder[k];
    int64_t c   = cn->total[f];
    int64_t rem = R;
    int    *col = map + (size_t) f * n;
    R -= c;
    for (int s = 0; s < n && c > 0; s++) {
      int64_t g = cap[s];
      if (g == 0) continue;
      rem -= g;
      int64_t x = rng_hypergeom(rng, g, rem, c);
      col[s]  = (int) x;
      cap[s] -= x;
      c      -= x;
    }
  }

  if (cn->n_big == D) return;

  // Small features: one read at a time.
  int top = 1;
  while (top * 2 <= n) top *= 2;
  fen_build(ws->fen, cap, n);
  for (int k = cn->n_big; k < D; k++) {
    int  f   = cn->forder[k];
    int *col = map + (size_t) f * n;
    for (int c = cn->total[f]; c > 0; c--) {
      int s = fen_find(ws->fen, n, top, (int64_t) rng_below(rng, (uint64_t) R));
      col[s]++;
      fen_dec(ws->fen, n, s);
      R--;
    }
  }
}



//======================================================
// The fill restoration (quasiswap_count).
//======================================================

// The non-zero list holds each cell as (feature << 32) | sample, so that
// proposals need no division; pos[] is each cell's place in it.
#define NZ_KEY(f, s) (((uint64_t) (uint32_t) (f) << 32) | (uint32_t) (s))
#define NZ_CELL(k)   ((int) ((k) >> 32) * n + (int) (uint32_t) (k))
#define NZ_ADD(c, k) do { ws->pos[c] = F; ws->nz[F++] = (k); } while (0)
#define NZ_DEL(c) do { int p_ = ws->pos[c]; uint64_t l_ = ws->nz[--F]; \
                       ws->nz[p_] = l_; ws->pos[NZ_CELL(l_)] = p_; ws->pos[c] = -1; } while (0)

// Returns 1 if it gave up before reaching the observed fill.
static int restore_fill (const cnull_t *cn, cnull_ws_t *ws, rng_t *rng) {

  int  n = cn->n, D = cn->D, F0 = cn->fill;
  int *map = ws->map;

  int F = 0;
  for (int f = 0; f < D; f++)
    for (int s = 0; s < n; s++) {
      int c = f * n + s;
      if (map[c] > 0) NZ_ADD(c, NZ_KEY(f, s));
      else            ws->pos[c] = -1;
    }

  // Proposals since the fill last changed, and how many make the fill
  // stuck (when raising it).
  double since = 0;
  double stuck = 20.0 * F * F;
  if (stuck > cn->max_fails / 2) stuck = cn->max_fails / 2;
  while (F != F0) {

    if (since > cn->max_fails) return 1;  // # nocov
    since++;

    if (F < 2) continue;  // # nocov: needs a table of one non-zero cell
    uint64_t k1 = ws->nz[rng_below(rng, (uint64_t) F)];
    uint64_t k2 = ws->nz[rng_below(rng, (uint64_t) F)];
    int f1 = (int) (k1 >> 32), s1 = (int) (uint32_t) k1;
    int f2 = (int) (k2 >> 32), s2 = (int) (uint32_t) k2;
    if (f1 == f2 || s1 == s2) continue;

    int c1 = f1 * n + s1, c2 = f2 * n + s2;
    int cu = f1 * n + s2, cv = f2 * n + s1;
    int P = map[c1], Q = map[c2], U = map[cu], V = map[cv];
    int dist = abs(F - F0);

    // This diagonal: d = min(P, Q) (or 1, raising a stuck fill) from P
    // and Q to U and V.
    int up = F < F0 && since > stuck;
    int d  = up ? 1 : P < Q ? P : Q;
    int ch = -(P == d) - (Q == d) + (U == 0) + (V == 0);
    if (abs(F + ch - F0) > dist) continue;

    // When the other diagonal's move is acceptable too, each is taken
    // half the time (the other one when its own cells are proposed).
    if (U > 0 && V > 0) {
      int d2  = up ? 1 : U < V ? U : V;
      int ch2 = -(U == d2) - (V == d2);
      if (abs(F + ch2 - F0) <= dist && (pcg32_random_r(&rng->pcg) & 1u)) continue;
    }

    map[c1] -= d; map[c2] -= d;
    if (map[c1] == 0) NZ_DEL(c1);
    if (map[c2] == 0) NZ_DEL(c2);
    if (map[cu] == 0) NZ_ADD(cu, NZ_KEY(f1, s2));
    if (map[cv] == 0) NZ_ADD(cv, NZ_KEY(f2, s1));
    map[cu] += d; map[cv] += d;
    if (ch != 0) since = 0;
  }

  return 0;
}

#undef NZ_KEY
#undef NZ_CELL
#undef NZ_ADD
#undef NZ_DEL



//======================================================
// One null table into ws->map, from stream `stream` of
// `seed`. Returns 1 if quasiswap_count's restoration gave
// up (the table then has a different fill).
//======================================================
int cnull_draw (const cnull_t *cn, cnull_ws_t *ws, uint64_t seed, uint64_t stream) {

  rng_t rng;
  rng_seed(&rng, seed, stream);

  r2dtable(cn, ws, &rng);
  if (cn->model == CNULL_QUASISWAP) return restore_fill(cn, ws, &rng);
  return 0;
}
