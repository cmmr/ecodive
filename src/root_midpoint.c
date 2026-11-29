// Copyright (c) 2026 ecodive authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// C port of TreeNode.root_at_midpoint() (with maxdist(), unroot(), insert()
// and unrooted_move()) from scikit-bio 0.7.4 (skbio/tree/_tree.py);
// restructured for ecodive's edge matrices, see plans/root_midpoint.md.
// The ported parts are under scikit-bio's license:
//
// Copyright (c) 2013--, scikit-bio development team.
// All rights reserved.
//
// Redistribution and use in source and binary forms, with or without
// modification, are permitted provided that the following conditions are met:
//
// * Redistributions of source code must retain the above copyright notice,
//   this list of conditions and the following disclaimer.
//
// * Redistributions in binary form must reproduce the above copyright notice,
//   this list of conditions and the following disclaimer in the documentation
//   and/or other materials provided with the distribution.
//
// * Neither the names scikit-bio, skbio, or biocore nor the names of its
//   contributors may be used to endorse or promote products derived from
//   this software without specific prior written permission.
//
// THIS SOFTWARE IS PROVIDED BY THE COPYRIGHT HOLDERS AND CONTRIBUTORS "AS IS"
// AND ANY EXPRESS OR IMPLIED WARRANTIES, INCLUDING, BUT NOT LIMITED TO, THE
// IMPLIED WARRANTIES OF MERCHANTABILITY AND FITNESS FOR A PARTICULAR PURPOSE
// ARE DISCLAIMED. IN NO EVENT SHALL THE COPYRIGHT HOLDER OR CONTRIBUTORS BE
// LIABLE FOR ANY DIRECT, INDIRECT, INCIDENTAL, SPECIAL, EXEMPLARY, OR
// CONSEQUENTIAL DAMAGES (INCLUDING, BUT NOT LIMITED TO, PROCUREMENT OF
// SUBSTITUTE GOODS OR SERVICES; LOSS OF USE, DATA, OR PROFITS; OR BUSINESS
// INTERRUPTION) HOWEVER CAUSED AND ON ANY THEORY OF LIABILITY, WHETHER IN
// CONTRACT, STRICT LIABILITY, OR TORT (INCLUDING NEGLIGENCE OR OTHERWISE)
// ARISING IN ANY WAY OUT OF THE USE OF THIS SOFTWARE, EVEN IF ADVISED OF THE
// POSSIBILITY OF SUCH DAMAGE.

#include "ecodive.h"
#include <math.h>


// Nodes are 0-based here: tips 0 .. T - 1, internal nodes T .. N - 1 (the
// input numbers minus one), and N for a root inserted on a branch. Every
// array is R_alloc()ed, so an error() frees it. Child lists keep the order
// scikit-bio would read them in from the same Newick (edge-matrix order);
// each list has one spare slot, for the parent that unrooted_move() appends.

typedef struct {
  int     T;     // tips
  int     n;     // node slots (N + 1)
  int    *par;   // parent, -1 at the root
  double *len;   // length of the branch above
  int    *lab;   // where the node's label comes from: an input node, or -1
  int    *cs;    // start of the child list in cb
  int    *cn;    // children
  int    *cb;    // child buffer
} rm_tree_t;


static void rm_remove_child (rm_tree_t *t, int p, int c) {
  int *ch = t->cb + t->cs[p], k = t->cn[p], i = 0;
  while (ch[i] != c) i++;
  for (; i < k - 1; i++) ch[i] = ch[i + 1];
  t->cn[p]--;
}

static void rm_replace_child (rm_tree_t *t, int p, int c, int by) {
  int *ch = t->cb + t->cs[p], i = 0;
  while (ch[i] != c) i++;
  ch[i] = by;
}

static void rm_append_child (rm_tree_t *t, int p, int c) {
  t->cb[t->cs[p] + t->cn[p]++] = c;
}


// Python's sum() of floats (3.12 and later): Neumaier's compensated sum,
// which scikit-bio's TreeNode.depth() uses to choose the climbing tip.
static void neumaier_add (double *sum, double *comp, double x) {
  double s = *sum, u = s + x;
  if (fabs(s) >= fabs(x)) *comp += (s - u) + x;
  else                    *comp += (x - u) + s;
  *sum = u;
}


/*
 * Midpoint rooting.
 *
 * sexp_edge:        integer edge matrix (validated in R: one root, every
 *                   other node a child once, tips 1 .. T never parents).
 * sexp_len:         finite edge lengths.
 * sexp_ntip:        T.
 * sexp_edge_labels: FALSE, node labels stay with their nodes; TRUE, each
 *                   label belongs to the branch above its node and moves
 *                   with it (scikit-bio's branch_attrs = ["name"]).
 *
 * Returns list(edge, edge.length, Nnode, node_src, case) where node_src[i]
 * is the input node (1-based) whose label internal node T + 1 + i takes, or
 * 0 for none, and case is 1 (the root is an existing node) or 2 (a node was
 * inserted on a branch).
 */
SEXP C_root_midpoint (SEXP sexp_edge, SEXP sexp_len, SEXP sexp_ntip, SEXP sexp_edge_labels) {

  int     n_edges = nrows(sexp_edge);
  int    *edge    = INTEGER(sexp_edge);
  double *elen    = REAL(sexp_len);
  int     T       = asInteger(sexp_ntip);
  int     by_edge = asLogical(sexp_edge_labels);
  int     N       = n_edges + 1;
  int     n       = N + 1;

  rm_tree_t tree, *t = &tree;
  t->T   = T;
  t->n   = n;
  t->par = (int*)    R_alloc(n, sizeof(int));
  t->len = (double*) R_alloc(n, sizeof(double));
  t->lab = (int*)    R_alloc(n, sizeof(int));
  t->cs  = (int*)    R_alloc(n, sizeof(int));
  t->cn  = (int*)    R_alloc(n, sizeof(int));

  int *deg   = (int*) R_alloc(n, sizeof(int));
  int *alive = (int*) R_alloc(n, sizeof(int));
  int *stack = (int*) R_alloc(n, sizeof(int));

  for (int v = 0; v < n; v++) {
    t->par[v] = -1; t->len[v] = 0; deg[v] = 0; alive[v] = (v < N);
    t->lab[v] = (v >= T && v < N) ? v : -1;
  }


  //________________________________________________________
  // The input tree, children in edge-matrix order.
  //________________________________________________________
  for (int e = 0; e < n_edges; e++) {
    int p = edge[e] - 1, c = edge[n_edges + e] - 1;
    t->par[c] = p;
    t->len[c] = elen[e];
    deg[p]++;
  }
  int root = 0;
  while (t->par[root] >= 0) root++;

  int *cs0 = (int*) R_alloc(n + 1, sizeof(int));
  int *cb0 = (int*) R_alloc(N, sizeof(int));
  int *fill = (int*) R_alloc(n, sizeof(int));
  cs0[0] = 0;
  for (int v = 0; v < n; v++) { cs0[v + 1] = cs0[v] + deg[v]; fill[v] = cs0[v]; }
  for (int e = 0; e < n_edges; e++) {
    int p = edge[e] - 1;
    cb0[fill[p]++] = edge[n_edges + e] - 1;
  }

  // Every node reachable from the root (no cycles).
  int top = 0, seen = 0;
  stack[top++] = root;
  while (top > 0 && seen <= N) {
    int v = stack[--top];
    seen++;
    for (int i = cs0[v]; i < cs0[v + 1]; i++) stack[top++] = cb0[i];
  }
  if (seen != N)
    error("`tree` contains a cycle: not every node descends from the root.");


  //________________________________________________________
  // 1. Unroot a rooted tree (scikit-bio unroot()): the root's
  //    chosen child is merged into the root. Not when both
  //    children are tips (a two-tip tree): scikit-bio would
  //    drop a tip there.
  //________________________________________________________
  int chosen = -1, other = -1, side = 0;
  if (deg[root] == 2) {
    int c0 = cb0[cs0[root]], c1 = cb0[cs0[root] + 1];
    if (!(c0 < T && c1 < T)) {
      side   = (c0 < T && c1 >= T) ? 1 : 0;
      chosen = side ? c1 : c0;
      other  = side ? c0 : c1;
    }
  }

  // Child lists with one spare slot each (two for an inserted root).
  int total = 0;
  for (int v = 0; v < n; v++) {
    int d = (v == N) ? 1 : deg[v];
    if (chosen >= 0) {
      if (v == root)   d = deg[chosen] + 1;
      if (v == chosen) d = 0;
    }
    t->cs[v] = total;
    t->cn[v] = 0;
    total   += d + 1;
  }
  t->cb = (int*) R_alloc(total, sizeof(int));

  for (int v = 0; v < N; v++) {
    if (chosen >= 0 && (v == root || v == chosen)) continue;
    for (int i = cs0[v]; i < cs0[v + 1]; i++) rm_append_child(t, v, cb0[i]);
  }
  if (chosen >= 0) {
    if (side) rm_append_child(t, root, other);
    for (int i = cs0[chosen]; i < cs0[chosen + 1]; i++) {
      rm_append_child(t, root, cb0[i]);
      t->par[cb0[i]] = root;
    }
    if (!side) rm_append_child(t, root, other);
    t->len[other] = t->len[other] + t->len[chosen];
    t->lab[root]  = chosen;  // scikit-bio moves the node's attributes
    alive[chosen] = 0;
    t->par[chosen] = -1;
  }


  //________________________________________________________
  // 2. The diameter (scikit-bio maxdist()), children before
  //    parents: the reverse of a preorder.
  //________________________________________________________
  double *up  = (double*) R_alloc(n, sizeof(double));
  double *in  = (double*) R_alloc(n, sizeof(double));
  int    *upt = (int*)    R_alloc(n, sizeof(int));
  int    *it1 = (int*)    R_alloc(n, sizeof(int));
  int    *it2 = (int*)    R_alloc(n, sizeof(int));
  int    *ord = (int*)    R_alloc(n, sizeof(int));

  int n_ord = 0;
  top = 0;
  stack[top++] = root;
  while (top > 0) {
    int v = stack[--top];
    ord[n_ord++] = v;
    for (int i = 0; i < t->cn[v]; i++) stack[top++] = t->cb[t->cs[v] + i];
  }

  for (int j = n_ord - 1; j >= 0; j--) {
    int  v  = ord[j];
    int  k  = t->cn[v];
    int *ch = t->cb + t->cs[v];

    if (k == 0) {  // a tip
      up[v] = 0; upt[v] = v; in[v] = 0; it1[v] = it2[v] = -1;
    }
    else if (k == 1) {
      int c  = ch[0];
      up[v]  = up[c] + t->len[c]; upt[v] = upt[c];
      in[v]  = in[c]; it1[v] = it1[c]; it2[v] = it2[c];
    }
    else {
      // The two largest up + length, as the first two of a stable sort in
      // decreasing order; the first largest `in`, as Python's max().
      int    b1 = -1, b2 = -1, bi = 0;
      double u1 = 0, u2 = 0;
      for (int i = 0; i < k; i++) {
        int    c = ch[i];
        double u = up[c] + t->len[c];
        if      (b1 < 0 || u > u1) { b2 = b1; u2 = u1; b1 = c; u1 = u; }
        else if (b2 < 0 || u > u2) { b2 = c; u2 = u; }
        if (in[c] > in[ch[bi]]) bi = i;
      }
      int    c = ch[bi];
      double x = u1 + u2;
      if (x > in[c]) { in[v] = x;     it1[v] = upt[b1]; it2[v] = upt[b2]; }
      else           { in[v] = in[c]; it1[v] = it1[c];  it2[v] = it2[c];  }
      up[v] = u1; upt[v] = upt[b1];
    }
  }

  double D = in[root];
  if (!(D != 0))
    error("Midpoint rooting needs a positive tip-to-tip distance; all are 0.");
  int t1 = it1[root], t2 = it2[root];


  //________________________________________________________
  // 4. Find the midpoint (scikit-bio's climb).
  //________________________________________________________
  double h = D / 2.0;

  int *mark = deg;  // reused
  for (int v = 0; v < n; v++) mark[v] = 0;
  for (int v = t1; v >= 0; v = t->par[v]) mark[v] = 1;
  int lca = t2;
  while (!mark[lca]) lca = t->par[lca];

  double depth1 = 0, comp = 0;
  for (int v = t1; v != lca; v = t->par[v]) neumaier_add(&depth1, &comp, t->len[v]);
  if (comp != 0 && isfinite(comp)) depth1 += comp;

  int    climb = (depth1 > h) ? t1 : t2;
  double dist  = 0;
  int    v     = climb;
  while (v != lca && dist + t->len[v] < h) {
    dist = dist + t->len[v];
    v    = t->par[v];
  }

  int new_root, rm_case;
  if (v == lca) {
    // Rounding carried the climb to the LCA (scikit-bio would climb past
    // it); the LCA is the midpoint to rounding.
    new_root = lca;        // # nocov
    rm_case  = 1;          // # nocov
  }
  else if (dist + t->len[v] == h) {
    new_root = t->par[v];
    rm_case  = 1;
  }
  else {
    // A new node on v's branch (scikit-bio insert()).
    int    R = N, p = t->par[v];
    double d = h - dist;
    rm_replace_child(t, p, v, R);
    t->par[R] = p;
    rm_append_child(t, R, v);
    t->par[v] = R;
    t->len[R] = t->len[v] - d;
    t->len[v] = d;
    t->lab[R] = by_edge ? t->lab[v] : -1;
    alive[R]  = 1;
    new_root  = R;
    rm_case   = 2;
  }


  //________________________________________________________
  // 5. Reroot (scikit-bio unrooted_move()): reverse the
  //    edges from the new root up to the old root. Each old
  //    parent becomes the last child of its old child and
  //    takes over that child's branch length (and, by edge,
  //    its label).
  //________________________________________________________
  int *old_child = upt;  // reused
  for (int u = 0; u < n; u++) old_child[u] = -1;

  int curr = new_root, prev = -1, p;
  while ((p = t->par[curr]) >= 0) {
    rm_remove_child(t, p, curr);
    rm_append_child(t, curr, p);
    old_child[p] = curr;
    t->par[curr] = prev;
    prev = curr;
    curr = p;
  }
  while (old_child[curr] >= 0) {
    int c = old_child[curr];
    t->par[curr] = c;
    t->len[curr] = t->len[c];
    if (by_edge) t->lab[curr] = t->lab[c];
    curr = c;
  }
  t->len[new_root] = 0;
  if (by_edge) t->lab[new_root] = -1;


  //________________________________________________________
  // Tidy the old root (ecodive, not scikit-bio).
  //  - A root with one child is left with none: drop it, and
  //    any one-child ancestors left with none (scikit-bio
  //    leaves an unnamed tip).
  //  - In a two-tip tree it is left with one child: splice it
  //    out, so the root has the two tips.
  //________________________________________________________
  if (root != new_root) {
    int o = root;
    while (o >= T && t->cn[o] == 0) {
      int q = t->par[o];
      rm_remove_child(t, q, o);
      alive[o] = 0;
      o = q;
    }
    if (T == 2 && alive[root] && t->cn[root] == 1) {
      int c = t->cb[t->cs[root]], q = t->par[root];
      rm_replace_child(t, q, root, c);
      t->par[c] = q;
      t->len[c] = t->len[root] + t->len[c];
      alive[root] = 0;
    }
  }


  //________________________________________________________
  // 6. Renumber as ape does: tips keep 1 .. T, internal
  //    nodes in preorder from T + 1 (the root); edges in that
  //    preorder.
  //________________________________________________________
  int n_int = 0;
  for (int u = T; u < n; u++) if (alive[u]) n_int++;

  SEXP sexp_res   = PROTECT(allocVector(VECSXP, 5));
  SEXP sexp_edges = PROTECT(allocMatrix(INTSXP, T + n_int - 1, 2));
  SEXP sexp_elen  = PROTECT(allocVector(REALSXP, T + n_int - 1));
  SEXP sexp_src   = PROTECT(allocVector(INTSXP, n_int));
  int    *oe   = INTEGER(sexp_edges);
  double *ol   = REAL(sexp_elen);
  int    *src  = INTEGER(sexp_src);
  int    *id   = ord;  // reused
  int     m    = T + n_int - 1, e = 0, next = T + 1;

  top = 0;
  stack[top++] = new_root;
  while (top > 0) {
    int u = stack[--top];
    if (u < T) {
      id[u] = u + 1;
    } else {
      id[u] = next;
      src[next - T - 1] = t->lab[u] + 1;
      next++;
    }
    if (u != new_root) {
      oe[e]     = id[t->par[u]];
      oe[m + e] = id[u];
      ol[e]     = t->len[u];
      e++;
    }
    for (int i = t->cn[u] - 1; i >= 0; i--) stack[top++] = t->cb[t->cs[u] + i];
  }

  SET_VECTOR_ELT(sexp_res, 0, sexp_edges);
  SET_VECTOR_ELT(sexp_res, 1, sexp_elen);
  SET_VECTOR_ELT(sexp_res, 2, ScalarInteger(n_int));
  SET_VECTOR_ELT(sexp_res, 3, sexp_src);
  SET_VECTOR_ELT(sexp_res, 4, ScalarInteger(rm_case));

  UNPROTECT(4);
  return sexp_res;
}


/*
 * How the root that ecodive's tree walks use (node T + 1) sits in the tree:
 * c(children, u1, u2), where u1 >= u2 are the two largest distances from
 * the root to a tip through different children (u2 = NA for one child).
 * A root with three or more children and u1 > u2 looks unrooted; one with
 * u1 == u2 is at the tree's midpoint.
 */
SEXP C_root_balance (SEXP sexp_edge, SEXP sexp_len, SEXP sexp_ntip) {

  int     n_edges = nrows(sexp_edge);
  int    *edge    = INTEGER(sexp_edge);
  double *elen    = REAL(sexp_len);
  int     T       = asInteger(sexp_ntip);
  int     N       = n_edges + 1;
  int     root    = T;

  // Deepest tip below each node: children before parents. Nodes are
  // numbered so that a parent's number need not be below its child's, so
  // go by a preorder from the root.
  int    *par = (int*)    R_alloc(N, sizeof(int));
  double *len = (double*) R_alloc(N, sizeof(double));
  int    *deg = (int*)    R_alloc(N + 1, sizeof(int));
  int    *cb  = (int*)    R_alloc(N, sizeof(int));
  int    *ord = (int*)    R_alloc(N, sizeof(int));
  double *dep = (double*) R_alloc(N, sizeof(double));

  if (root >= N) return R_NilValue;  // # nocov
  for (int v = 0; v <= N; v++) deg[v] = 0;
  for (int v = 0; v < N; v++) { par[v] = -1; len[v] = 0; dep[v] = (v < T) ? 0 : R_NegInf; }
  for (int e = 0; e < n_edges; e++) {
    int p = edge[e] - 1, c = edge[n_edges + e] - 1;
    if (p < 0 || p >= N || c < 0 || c >= N) return R_NilValue;  // # nocov
    par[c] = p; len[c] = elen[e]; deg[p + 1]++;
  }
  for (int v = 0; v < N; v++) deg[v + 1] += deg[v];
  int *fill = ord;
  for (int v = 0; v < N; v++) fill[v] = deg[v];
  for (int e = 0; e < n_edges; e++) cb[fill[edge[e] - 1]++] = edge[n_edges + e] - 1;

  int *stack = (int*) R_alloc(N, sizeof(int));
  int  top = 0, n_ord = 0;
  stack[top++] = root;
  while (top > 0 && n_ord < N) {
    int v = stack[--top];
    ord[n_ord++] = v;
    for (int i = deg[v]; i < deg[v + 1]; i++) {
      if (top >= N) return R_NilValue;  // # nocov
      stack[top++] = cb[i];
    }
  }
  for (int j = n_ord - 1; j > 0; j--) {
    int v = ord[j], p = par[v];
    double d = dep[v] + len[v];
    if (d > dep[p]) dep[p] = d;
  }

  double u1 = R_NegInf, u2 = R_NegInf;
  int    k  = deg[root + 1] - deg[root];
  for (int i = deg[root]; i < deg[root + 1]; i++) {
    double u = dep[cb[i]] + len[cb[i]];
    if (u > u1) { u2 = u1; u1 = u; } else if (u > u2) u2 = u;
  }

  SEXP sexp_res = PROTECT(allocVector(REALSXP, 3));
  REAL(sexp_res)[0] = k;
  REAL(sexp_res)[1] = (k > 0) ? u1 : NA_REAL;
  REAL(sexp_res)[2] = (k > 1) ? u2 : NA_REAL;
  UNPROTECT(1);
  return sexp_res;
}
