// Copyright (c) 2026 ecodive authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// Null models: random tables that keep some of an observed table's margins,
// drawn from ecodive's PCG streams (rng_dist.c), one stream per table.
//
// Count tables (niche_breadth_test(), R/niche_breadth.r):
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
// Presence-absence tables (nodf_test(), R/nestedness.r; and the swaps of
// mpd_ses() / mntd_ses(), R/phylo_structure.r). n rows (samples) x D
// columns (features), F presences; names as vegan's commsim (written from
// its documentation and the papers, never its code):
//
//   r00               F distinct cells, uniformly (Wright et al. 1998).
//   r0                Each row's presences in distinct random columns.
//   r1, r2            Each row's presences in distinct columns drawn one
//                     at a time with probability proportional to the
//                     column's frequency (r1) or its square (r2), as R's
//                     sample(prob =) without replacement does.
//   c0                Each column's presences in distinct random rows
//                     (Jonsson 2001).
//   curveball         Both margins: n_swaps trades of Strona et al. (2014),
//                     ported from FALCON's CREATEBINNULL2.R (MIT; notice
//                     below): two random rows pool the columns found in only
//                     one of them and deal them back at random, each row
//                     keeping its count.
//   quasiswap         Both margins (Miklos & Podani 2004): an r2dtable table
//                     with the margins, whose counts above 1 are then
//                     removed by quasiswaps: a uniformly random 2 x 2
//                     submatrix, one unit moved from a diagonal (a, d) to
//                     the other (b, c) when a + d - b - c >= 2, i.e. when the
//                     move doesn't raise the sum of squares (so ordinary
//                     swaps are made too), until every cell is 0 or 1. This
//                     rule was settled on vegan's outputs: over 8 small
//                     tables whose every table with the margins can be
//                     enumerated, the frequencies of vegan's final tables
//                     matched this rule's exact absorption probabilities and
//                     rejected stricter and looser ones (plans/nestedness.md).
//   independent_swap  n_swaps successful checkerboard swaps, and
//   trial_swap        n_swaps attempted ones (Gotelli & Entsminger 2001;
//                     Miklos & Podani 2004): swap_attempt() below, adapted
//                     from phylocom (BSD-3; notice below).
//
// Every table is a draw of its own: the sequential models (curveball, the
// swaps) run a chain of their own from the observed table.
//
//
// curveball's trade follows FALCON's CREATEBINNULL2.R:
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
// The swap moves (null_swap_attempt()) are adapted from IndependentSwap()
// and TrialSwap() in phylocom 4.2's src/combase.c, restructured for ecodive:
// one presence map per thread, PCG draws, and each null matrix a chain of
// its own from the observed table. phylocom's notice:
//
//   phylocom Version 4.2 (c) 2009 Campbell O. Webb, David D. Ackerly,
//   Steven W. Kembel. All rights reserved.
//
//   Redistribution and use in source and binary forms, with or without
//   modification, are permitted provided that the following conditions are
//   met:
//
//   - Redistributions of source code must retain the above copyright
//     notice, this list of conditions and the following disclaimer.
//   - Redistributions in binary form must reproduce the above copyright
//     notice, this list of conditions and the following disclaimer in the
//     documentation and/or other materials provided with the distribution.
//   - The names of the authors may not be used to endorse or promote
//     products derived from this software without specific prior written
//     permission.
//
//   THIS SOFTWARE IS PROVIDED BY THE COPYRIGHT HOLDERS AND CONTRIBUTORS
//   "AS IS" AND ANY EXPRESS OR IMPLIED WARRANTIES, INCLUDING, BUT NOT
//   LIMITED TO, THE IMPLIED WARRANTIES OF MERCHANTABILITY AND FITNESS FOR
//   A PARTICULAR PURPOSE ARE DISCLAIMED. IN NO EVENT SHALL THE COPYRIGHT
//   OWNER OR CONTRIBUTORS BE LIABLE FOR ANY DIRECT, INDIRECT, INCIDENTAL,
//   SPECIAL, EXEMPLARY, OR CONSEQUENTIAL DAMAGES (INCLUDING, BUT NOT
//   LIMITED TO, PROCUREMENT OF SUBSTITUTE GOODS OR SERVICES; LOSS OF USE,
//   DATA, OR PROFITS; OR BUSINESS INTERRUPTION) HOWEVER CAUSED AND ON ANY
//   THEORY OF LIABILITY, WHETHER IN CONTRACT, STRICT LIABILITY, OR TORT
//   (INCLUDING NEGLIGENCE OR OTHERWISE) ARISING IN ANY WAY OUT OF THE USE
//   OF THIS SOFTWARE, EVEN IF ADVISED OF THE POSSIBILITY OF SUCH DAMAGE.
//
//
// Count tables in detail
// ----------------------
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
// Gotelli, N. J., & Entsminger, G. L. (2001). Swap and fill algorithms in
// null model analysis: rethinking the knight's tour. Oecologia, 129,
// 281-291.
//
// Jonsson, B. G. (2001). A null model for randomization tests of nestedness
// in species assemblages. Oecologia, 127, 309-313.
//
// Miklos, I., & Podani, J. (2004). Randomization of presence-absence
// matrices: comments and new algorithms. Ecology, 85, 86-92.
//
// Patefield, W. M. (1981). Algorithm AS 159: an efficient method of
// generating random R x C tables with given row and column totals. Applied
// Statistics, 30, 91-97.
//
// Strona, G., Nappo, D., Boccacci, F., Fattorini, S., & San-Miguel-Ayanz,
// J. (2014). A fast and unbiased procedure to randomize ecological binary
// matrices with fixed row and column totals. Nature Communications, 5, 4114.
//
// Wright, D. H., Patterson, B. D., Mikkelson, G. M., Cutler, A., & Atmar,
// W. (1998). A comparative analysis of nested subset patterns of species
// composition. Oecologia, 113, 1-20.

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
  cn->stall     = 100.0 * (double) cn->N;
  if (cn->stall < 1e5) cn->stall = 1e5;
}


// Scratch for one thread: the table and the lists the moves need.
void cnull_ws_init (const cnull_t *cn, cnull_ws_t *ws) {
  size_t nD = (size_t) cn->n * cn->D;
  ws->map = (int *)     R_alloc(nD + 1, sizeof(int));
  ws->cap = (int64_t *) R_alloc((size_t) cn->n + 1, sizeof(int64_t));
  ws->fen = (int64_t *) R_alloc((size_t) cn->n + 1, sizeof(int64_t));
  ws->pos = NULL;
  ws->nz  = NULL;
  ws->big = NULL;
  ws->big_cap = 0;
  ws->greedy = 0;
  if (cn->model == CNULL_QUASISWAP || cn->model == CNULL_QUASISWAP_BIN) {
    ws->pos = (int *)      R_alloc(nD + 1, sizeof(int));
    ws->nz  = (uint64_t *) R_alloc(nD + 1, sizeof(uint64_t));
  }
  if (cn->model == CNULL_QUASISWAP_BIN) {
    ws->big_cap = (int) (cn->N / 2 + 1);
    ws->big     = (int *) R_alloc((size_t) ws->big_cap, sizeof(int));
  }
}


// Bytes of scratch per thread.
double cnull_ws_bytes (int model, int n, int D) {
  double nD = (double) n * D;
  return nD * (model == CNULL_R2DTABLE ? 4.0 : 16.0) + 16.0 * n + 4.0 * D;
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


// The quasiswap of a binary table (Miklos & Podani 2004): moves of one unit
// from a diagonal (P, Q) to the other (U, V) when P + Q - U - V >= 2, until
// no cell is above 1. Proposals pick P and Q from the non-zero cells, so
// each (submatrix, diagonal) with non-zero cells comes up equally often, as
// when inspecting uniformly random submatrices (only one of a submatrix's
// diagonals can qualify).
//
// Near the end, a lowering move can need one of a few rare pairs of cells
// (a count above 1 in a feature found in nearly every sample), and the
// ordinary swaps made meanwhile can take minutes. So once cn->stall
// proposals in a row have not lowered the excess, the rest of the table's
// proposals take P from the cells above 1 (vegan's 'greedyqswap' idea),
// which ends it quickly; ws->greedy records that it happened. Returns 1 if
// it gave up (not known to happen).
static int restore_binary (const cnull_t *cn, cnull_ws_t *ws, rng_t *rng) {

  int  n = cn->n, D = cn->D;
  int *map = ws->map;

  // F non-zero cells; X units above 1.
  int     F = 0;
  int64_t X = 0;
  for (int f = 0; f < D; f++)
    for (int s = 0; s < n; s++) {
      int c = f * n + s;
      if (map[c] > 0) { NZ_ADD(c, NZ_KEY(f, s)); X += map[c] - 1; }
      else              ws->pos[c] = -1;
    }

  // The greedy phase's list of cells above 1 (stale entries are dropped
  // when drawn; the list is rebuilt when full or empty).
  int *big = ws->big, nb = 0, cap = ws->big_cap;
  ws->greedy = 0;
  #define BIG_REBUILD() do { nb = 0; for (int e_ = 0; e_ < F && nb < cap; e_++) { \
      int c_ = NZ_CELL(ws->nz[e_]); if (map[c_] > 1) big[nb++] = c_; } } while (0)

  double since = 0;
  while (X > 0) {

    if (since > cn->max_fails) return 1;  // # nocov
    since++;
    if (!ws->greedy && since > cn->stall) { ws->greedy = 1; BIG_REBUILD(); }

    uint64_t k1;
    if (ws->greedy) {
      for (;;) {
        if (nb == 0) BIG_REBUILD();
        int t = (int) rng_below(rng, (uint64_t) nb), c = big[t];
        if (map[c] > 1) { k1 = ws->nz[ws->pos[c]]; break; }
        big[t] = big[--nb];
      }
    }
    else k1 = ws->nz[rng_below(rng, (uint64_t) F)];
    uint64_t k2 = ws->nz[rng_below(rng, (uint64_t) F)];
    int f1 = (int) (k1 >> 32), s1 = (int) (uint32_t) k1;
    int f2 = (int) (k2 >> 32), s2 = (int) (uint32_t) k2;
    if (f1 == f2 || s1 == s2) continue;

    int c1 = f1 * n + s1, c2 = f2 * n + s2;
    int cu = f1 * n + s2, cv = f2 * n + s1;
    int P = map[c1], Q = map[c2], U = map[cu], V = map[cv];
    if (P + Q - U - V < 2) continue;

    X += -(P > 1) - (Q > 1) + (U > 0) + (V > 0);
    if ((P > 1) + (Q > 1) > (U > 0) + (V > 0)) since = 0;
    map[c1]--; map[c2]--;
    if (map[c1] == 0) NZ_DEL(c1);
    if (map[c2] == 0) NZ_DEL(c2);
    if (map[cu] == 0) NZ_ADD(cu, NZ_KEY(f1, s2));
    if (map[cv] == 0) NZ_ADD(cv, NZ_KEY(f2, s1));
    map[cu]++; map[cv]++;
    if (ws->greedy) {
      if (map[cu] == 2) { if (nb == cap) BIG_REBUILD(); else big[nb++] = cu; }
      if (map[cv] == 2) { if (nb == cap) BIG_REBUILD(); else big[nb++] = cv; }
    }
  }
  #undef BIG_REBUILD

  ws->F = F;
  return 0;
}

#undef NZ_KEY
#undef NZ_CELL
#undef NZ_ADD
#undef NZ_DEL



//======================================================
// One null table into ws->map, from stream `stream` of
// `seed`. Returns 1 if quasiswap_count's restoration gave
// up (the table then has a different fill), or the binary
// quasiswap's (the table then has counts above 1).
//======================================================
int cnull_draw (const cnull_t *cn, cnull_ws_t *ws, uint64_t seed, uint64_t stream) {

  rng_t rng;
  rng_seed(&rng, seed, stream);

  r2dtable(cn, ws, &rng);
  if (cn->model == CNULL_QUASISWAP)     return restore_fill(cn, ws, &rng);
  if (cn->model == CNULL_QUASISWAP_BIN) return restore_binary(cn, ws, &rng);
  return 0;
}



//======================================================
// Presence-absence tables: helpers shared with
// phylo_structure.c.
//======================================================

// Ordered draw of k of 0 .. N - 1 without replacement, into out[], with arr
// (the identity, length >= N) restored: a partial Fisher-Yates shuffle,
// undone.
void null_draw_k (pcg32_random_t *rng, int *arr, int *rec, int N, int k, int *out) {
  for (int t = 0; t < k; t++) {
    int j = t + (int) pcg32_bounded(rng, (uint32_t) (N - t));
    int x = arr[j]; arr[j] = arr[t]; arr[t] = x;
    rec[t] = j;
    out[t] = x;
  }
  for (int t = k - 1; t >= 0; t--) {
    int j = rec[t];
    int x = arr[j]; arr[j] = arr[t]; arr[t] = x;
  }
}


// One swap attempt (adapted from phylocom; see the header) on an n x D
// table whose presences are entries e (column feat[e], value val[e], or no
// values when val is NULL), with map[i * D + f] the entry at row i, column
// f, or -1. Returns 1 if a checkerboard was swapped. Each entry keeps its
// value, as in phylocom: a feature's values follow it to the other row.
int null_swap_attempt (pcg32_random_t *rng, int n, int D, int *map, int *feat, double *val) {

  int i1 = (int) pcg32_bounded(rng, (uint32_t) n);
  int i2 = (int) pcg32_bounded(rng, (uint32_t) (n - 1)); if (i2 >= i1) i2++;
  int f1 = (int) pcg32_bounded(rng, (uint32_t) D);
  int f2 = (int) pcg32_bounded(rng, (uint32_t) (D - 1)); if (f2 >= f1) f2++;

  size_t a = (size_t) i1 * D + f1, b = (size_t) i1 * D + f2;
  size_t c = (size_t) i2 * D + f1, d = (size_t) i2 * D + f2;

  // (i1, f1) and (i2, f2) present, the others absent, or the reverse.
  if (map[a] >= 0 && map[d] >= 0 && map[b] < 0 && map[c] < 0) {
    int ea = map[a], ed = map[d];
    feat[ea] = f2; feat[ed] = f1;
    if (val) { double t = val[ea]; val[ea] = val[ed]; val[ed] = t; }
    map[a] = -1; map[d] = -1; map[b] = ea; map[c] = ed;
    return 1;
  }
  if (map[b] >= 0 && map[c] >= 0 && map[a] < 0 && map[d] < 0) {
    int eb = map[b], ec = map[c];
    feat[eb] = f1; feat[ec] = f2;
    if (val) { double t = val[eb]; val[eb] = val[ec]; val[ec] = t; }
    map[b] = -1; map[c] = -1; map[a] = eb; map[d] = ec;
    return 1;
  }
  return 0;
}


// 1 when no 2 x 2 checkerboard exists, so the observed table is the only
// one with its margins (and no swap is possible): with the rows ranked by
// their counts, decreasing, every column must be present in exactly the
// first k rows, k its count. rpos / ridx: the presences by row (CSR).
// Allocates with R_alloc().
int null_all_nested (int n, int D, const int *rpos, const int *ridx) {

  if (n < 2 || D < 2) return 1;
  int *ord    = (int *) R_alloc(n, sizeof(int));
  int *rnk    = (int *) R_alloc(n, sizeof(int));
  int *freq   = (int *) R_alloc(D, sizeof(int));
  int *mx     = (int *) R_alloc(D, sizeof(int));
  int *bucket = (int *) R_alloc((size_t) D + 2, sizeof(int));

  // Counting sort by count, decreasing.
  memset(bucket, 0, ((size_t) D + 2) * sizeof(int));
  for (int i = 0; i < n; i++) bucket[D - (rpos[i + 1] - rpos[i]) + 1]++;
  for (int k = 0; k <= D; k++) bucket[k + 1] += bucket[k];
  for (int i = 0; i < n; i++) ord[bucket[D - (rpos[i + 1] - rpos[i])]++] = i;
  for (int k = 0; k < n; k++) rnk[ord[k]] = k;
  memset(freq, 0, (size_t) D * sizeof(int));
  for (int f = 0; f < D; f++) mx[f] = -1;
  for (int i = 0; i < n; i++)
    for (int e = rpos[i]; e < rpos[i + 1]; e++) {
      int f = ridx[e];
      freq[f]++;
      if (rnk[i] > mx[f]) mx[f] = rnk[i];
    }
  for (int f = 0; f < D; f++) if (freq[f] && mx[f] != freq[f] - 1) return 0;
  return 1;
}



//======================================================
// Presence-absence tables: the models.
//======================================================

// n rows, D columns; the observed presences by row (rpos[n + 1], ridx[F],
// columns increasing). Allocates with R_alloc().
void bnull_init (bnull_t *bn, int model, int n, int D, const int *rpos,
                 const int *ridx, int n_swaps) {

  int F = rpos[n];
  bn->model   = model;
  bn->n       = n;
  bn->D       = D;
  bn->F       = F;
  bn->rpos    = rpos;
  bn->ridx    = ridx;
  bn->n_swaps = n_swaps;
  bn->w       = NULL;

  int *rsum = (int *) R_alloc((size_t) n + 1, sizeof(int));
  int *csum = (int *) R_alloc((size_t) D + 1, sizeof(int));
  int *cpos = (int *) R_alloc((size_t) D + 1, sizeof(int));
  memset(csum, 0, ((size_t) D + 1) * sizeof(int));
  for (int i = 0; i < n; i++) rsum[i] = rpos[i + 1] - rpos[i];
  for (int e = 0; e < F; e++) csum[ridx[e]]++;
  cpos[0] = 0;
  for (int f = 0; f < D; f++) cpos[f + 1] = cpos[f] + csum[f];
  bn->rsum = rsum;
  bn->csum = csum;
  bn->cpos = cpos;

  bn->nested = 0;
  if (model == BNULL_IND_SWAP || model == BNULL_TRIAL_SWAP)
    bn->nested = null_all_nested(n, D, rpos, ridx);

  if (model == BNULL_R1 || model == BNULL_R2) {
    int64_t *w = (int64_t *) R_alloc((size_t) D + 1, sizeof(int64_t));
    for (int f = 0; f < D; f++)
      w[f] = model == BNULL_R1 ? csum[f] : (int64_t) csum[f] * csum[f];
    bn->w = w;
  }

  if (model == BNULL_QUASISWAP)
    cnull_init(&bn->cn, CNULL_QUASISWAP_BIN, n, D, rsum, csum, F);
}


// Bytes of scratch per thread.
double bnull_ws_bytes (int model, int n, int D, int F) {
  double nD = (double) n * D, m = n > D ? n : D;
  double b  = 8.0 * F + 8.0 * m;
  switch (model) {
    case BNULL_R00:        b += nD;                                   break;
    case BNULL_R1:
    case BNULL_R2:         b += 8.0 * D;                              break;
    case BNULL_CURVEBALL:  b += 4.0 * F + 8.0 * D;                    break;
    case BNULL_QUASISWAP:  b += cnull_ws_bytes(CNULL_QUASISWAP_BIN, n, D); break;
    case BNULL_IND_SWAP:
    case BNULL_TRIAL_SWAP: b += 4.0 * F + 4.0 * nD;                   break;
    default:                                                          break;
  }
  return b;
}


// Fenwick tree over int64 weights: fen[1 .. D].
static void fen64_add (int64_t *fen, int D, int f, int64_t v) {
  for (int i = f + 1; i <= D; i += i & -i) fen[i] += v;
}

// The column holding weight unit u (0 <= u < the total).
static int fen64_find (const int64_t *fen, int D, int top, int64_t u) {
  int i = 0;
  for (int step = top; step > 0; step >>= 1) {
    int j = i + step;
    if (j <= D && fen[j] <= u) { i = j; u -= fen[j]; }
  }
  return i;
}


// Scratch for one thread.
void bnull_ws_init (const bnull_t *bn, bnull_ws_t *ws) {

  int n = bn->n, D = bn->D, F = bn->F, m = n > D ? n : D;
  size_t nD = (size_t) n * D;
  memset(ws, 0, sizeof(*ws));
  ws->row = (int *) R_alloc((size_t) F + 1, sizeof(int));
  ws->col = (int *) R_alloc((size_t) F + 1, sizeof(int));
  ws->arr = (int *) R_alloc((size_t) m + 1, sizeof(int));
  ws->rec = (int *) R_alloc((size_t) m + 1, sizeof(int));
  for (int k = 0; k < m; k++) ws->arr[k] = k;

  switch (bn->model) {
    case BNULL_R00:
      ws->bits = (unsigned char *) R_alloc(nD + 1, sizeof(unsigned char));
      memset(ws->bits, 0, nD + 1);
      break;
    case BNULL_R1:
    case BNULL_R2:
      ws->fen = (int64_t *) R_alloc((size_t) D + 1, sizeof(int64_t));
      memset(ws->fen, 0, ((size_t) D + 1) * sizeof(int64_t));
      for (int f = 0; f < D; f++) fen64_add(ws->fen, D, f, bn->w[f]);
      break;
    case BNULL_CURVEBALL:
      ws->feat = (int *) R_alloc((size_t) F + 1, sizeof(int));
      ws->mark = (int *) R_alloc((size_t) D + 1, sizeof(int));
      ws->pool = (int *) R_alloc((size_t) D + 1, sizeof(int));
      memset(ws->mark, 0, ((size_t) D + 1) * sizeof(int));
      break;
    case BNULL_QUASISWAP:
      cnull_ws_init(&bn->cn, &ws->cws);
      break;
    case BNULL_IND_SWAP:
    case BNULL_TRIAL_SWAP:
      ws->feat = (int *) R_alloc((size_t) F + 1, sizeof(int));
      if (!bn->nested) {
        ws->map = (int *) R_alloc(nD + 1, sizeof(int));
        for (size_t c = 0; c < nD; c++) ws->map[c] = -1;
      }
      break;
    default: break;
  }
}


// One curveball trade between two random rows (FALCON's CREATEBINNULL2.R):
// the columns in both stay; those in only one are pooled, shuffled, and the
// first row takes as many as it had.
static void curveball_trade (const bnull_t *bn, bnull_ws_t *ws, rng_t *rng) {

  int n = bn->n;
  int a = (int) rng_below(rng, (uint64_t) n);
  int b = (int) rng_below(rng, (uint64_t) (n - 1)); if (b >= a) b++;
  int *fa = ws->feat + bn->rpos[a], na = bn->rpos[a + 1] - bn->rpos[a];
  int *fb = ws->feat + bn->rpos[b], nb = bn->rpos[b + 1] - bn->rpos[b];
  int *mark = ws->mark, *pool = ws->pool;

  // mark: 1 in a only, 2 in both.
  for (int k = 0; k < na; k++) mark[fa[k]] = 1;
  int u = 0;
  for (int k = 0; k < nb; k++) {
    if (mark[fb[k]]) mark[fb[k]] = 2;
    else             pool[u++] = fb[k];
  }
  int ub = u;
  for (int k = 0; k < na; k++) if (mark[fa[k]] == 1) pool[u++] = fa[k];
  int ua = u - ub;

  if (ua > 0 && ub > 0) {
    // The columns a takes: a random ua of the pool.
    for (int t = 0; t < ua; t++) {
      int j = t + (int) rng_below(rng, (uint64_t) (u - t));
      int x = pool[j]; pool[j] = pool[t]; pool[t] = x;
    }
    int qa = 0, qb = 0;
    for (int k = 0; k < na; k++) if (mark[fa[k]] == 2) fa[qa++] = fa[k];
    for (int k = 0; k < nb; k++) if (mark[fb[k]] == 2) fb[qb++] = fb[k];
    for (int t = 0;  t < ua; t++) fa[qa++] = pool[t];
    for (int t = ua; t < u;  t++) fb[qb++] = pool[t];
  }

  for (int k = 0; k < na; k++) mark[fa[k]] = 0;
  for (int k = 0; k < nb; k++) mark[fb[k]] = 0;
}


// One null table: its F presences into ws->row[], ws->col[], from stream
// `stream` of `seed`. Returns 1 if quasiswap gave up (not known to happen).
int bnull_draw (const bnull_t *bn, bnull_ws_t *ws, uint64_t seed, uint64_t stream) {

  int n = bn->n, D = bn->D, F = bn->F;
  int *row = ws->row, *col = ws->col;
  rng_t rng;
  rng_seed(&rng, seed, stream);

  switch (bn->model) {

    case BNULL_R00: {
      // F distinct cells (Floyd's algorithm), or the N - F absent ones.
      int64_t N = (int64_t) n * D;
      int     absent = (int64_t) F * 2 > N;
      int64_t K = absent ? N - F : F;
      unsigned char *bits = ws->bits;
      int e = 0;
      for (int64_t j = N - K; j < N; j++) {
        int64_t t = (int64_t) rng_below(&rng, (uint64_t) (j + 1));
        if (bits[t]) t = j;
        bits[t] = 1;
        if (!absent) { row[e] = (int) (t / D); col[e] = (int) (t % D); e++; }
      }
      if (absent) {
        for (int64_t c = 0; c < N; c++) {
          if (bits[c]) { bits[c] = 0; continue; }
          row[e] = (int) (c / D); col[e] = (int) (c % D); e++;
        }
      }
      else {
        for (e = 0; e < F; e++) bits[(int64_t) row[e] * D + col[e]] = 0;
      }
      return 0;
    }

    case BNULL_R0: {
      for (int i = 0; i < n; i++) {
        int e0 = bn->rpos[i], k = bn->rpos[i + 1] - e0;
        null_draw_k(&rng.pcg, ws->arr, ws->rec, D, k, col + e0);
        for (int t = 0; t < k; t++) row[e0 + t] = i;
      }
      return 0;
    }

    case BNULL_R1:
    case BNULL_R2: {
      int64_t *fen = ws->fen, tot = 0;
      for (int f = 0; f < D; f++) tot += bn->w[f];
      int top = 1;
      while (top * 2 <= D) top *= 2;
      for (int i = 0; i < n; i++) {
        int e0 = bn->rpos[i], k = bn->rpos[i + 1] - e0;
        int64_t left = tot;
        for (int t = 0; t < k; t++) {
          int f = fen64_find(fen, D, top, (int64_t) rng_below(&rng, (uint64_t) left));
          col[e0 + t] = f; row[e0 + t] = i;
          fen64_add(fen, D, f, -bn->w[f]);
          left -= bn->w[f];
        }
        for (int t = 0; t < k; t++) fen64_add(fen, D, col[e0 + t], bn->w[col[e0 + t]]);
      }
      return 0;
    }

    case BNULL_C0: {
      for (int f = 0; f < D; f++) {
        int e0 = bn->cpos[f], k = bn->csum[f];
        null_draw_k(&rng.pcg, ws->arr, ws->rec, n, k, row + e0);
        for (int t = 0; t < k; t++) col[e0 + t] = f;
      }
      return 0;
    }

    case BNULL_CURVEBALL: {
      memcpy(ws->feat, bn->ridx, (size_t) F * sizeof(int));
      if (n >= 2)
        for (int s = 0; s < bn->n_swaps; s++) curveball_trade(bn, ws, &rng);
      for (int i = 0; i < n; i++)
        for (int e = bn->rpos[i]; e < bn->rpos[i + 1]; e++) { row[e] = i; col[e] = ws->feat[e]; }
      return 0;
    }

    case BNULL_QUASISWAP: {
      cnull_ws_t *cws = &ws->cws;
      int failed = cnull_draw(&bn->cn, cws, seed, stream);
      if (failed) return 1;  // # nocov: not known to happen
      for (int e = 0; e < F; e++) {
        uint64_t k = cws->nz[e];
        col[e] = (int) (k >> 32); row[e] = (int) (uint32_t) k;
      }
      return 0;
    }

    case BNULL_IND_SWAP:
    case BNULL_TRIAL_SWAP: {
      int *feat = ws->feat, *map = ws->map;
      memcpy(feat, bn->ridx, (size_t) F * sizeof(int));
      if (!bn->nested) {
        for (int i = 0; i < n; i++)
          for (int e = bn->rpos[i]; e < bn->rpos[i + 1]; e++) map[(size_t) i * D + feat[e]] = e;
        if (bn->model == BNULL_IND_SWAP) {
          for (int s = 0; s < bn->n_swaps; )
            s += null_swap_attempt(&rng.pcg, n, D, map, feat, NULL);
        }
        else {
          for (int s = 0; s < bn->n_swaps; s++)
            null_swap_attempt(&rng.pcg, n, D, map, feat, NULL);
        }
        for (int i = 0; i < n; i++)
          for (int e = bn->rpos[i]; e < bn->rpos[i + 1]; e++) map[(size_t) i * D + feat[e]] = -1;
      }
      for (int i = 0; i < n; i++)
        for (int e = bn->rpos[i]; e < bn->rpos[i + 1]; e++) { row[e] = i; col[e] = feat[e]; }
      return 0;
    }

    default: return 0;  // # nocov
  }
}
