// Copyright (c) 2026 ecodive authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// Measures of an association network's robustness, written from the
// papers cited below (formula work; see plans/network_roles.md). The
// implementations of robustness by extinction (Yuan et al.'s scripts,
// ggClusterNet) are unlicensed or GPL and were run for their outputs only;
// none of their source was read.
//
//   C_network_natconn()     Natural connectivity (Wu et al. 2010): the log
//                           of the mean of exp() of the adjacency matrix's
//                           eigenvalues, from the eigenvalues of each
//                           connected component (lanczos.c's
//                           lz_sym_eigenvalues(), dense, O(k^3) for a
//                           component of k nodes). As NetCoMi's outputs
//                           show, its matrix is the weighted adjacency
//                           with 1 on the diagonal, which adds 1 to every
//                           eigenvalue, and so 1 to the value.
//   C_network_efficiency()  Global efficiency (Latora & Marchiori 2001) of
//                           the network, and of the network without each
//                           node in turn (Gol'dshtein et al. 2004), on hops
//                           (breadth-first search) or edge lengths
//                           (Dijkstra).
//   C_network_robustness()  Nodes removed in random (or given) orders: the
//                           share of nodes that survive (Montesinos-Navarro
//                           et al. 2017; Yuan et al. 2021), the share in
//                           the largest connected component, and the
//                           natural connectivity (of the binary adjacency
//                           matrix, as ggClusterNet's attack curves), after
//                           each number of removals.
//
// Threads: C_network_efficiency() has one task per removed node, and
// C_network_robustness() one per draw. Each task's values go to their own
// slots, and every sum runs in a fixed order inside one task, so results
// are identical for any number of threads. Draw b's random order comes
// from its own PCG stream (rng_seed(seed, b + 1)).
//
// Wu, J., Barahona, M., Tan, Y.-J., & Deng, H.-Z. (2010). Natural
//   connectivity of complex networks. Chin Phys Lett, 27, 078902.
// Latora, V., & Marchiori, M. (2001). Efficient behavior of small-world
//   networks. Phys Rev Lett, 87, 198701.
// Gol'dshtein, V., Koganov, G. A., & Surdutovich, G. I. (2004).
//   Vulnerability and hierarchy of complex networks. arXiv:cond-mat/0409298.
// Montesinos-Navarro, A., Hiraldo, F., Tella, J. L., & Blanco, G. (2017).
//   Network structure embracing mutualism-antagonism continuums increases
//   community robustness. Nat Ecol Evol, 1, 1661-1669.
// Yuan, M. M., et al. (2021). Climate warming enhances microbial network
//   complexity and stability. Nat Clim Change, 11, 343-348.

#include "ecodive.h"

#include <math.h>


//======================================================
// Natural connectivity.
//======================================================

// Workspace for nc_value(): `kmax` is the size of the
// largest component that will be seen.
typedef struct {
  double *dense;   // kmax * kmax: a component's adjacency, then work.
  double *vals;    // kmax
  double *tmp;     // 2 * kmax
  double *all;     // n: every eigenvalue.
  int    *label;   // n: the component's local index, or -1.
  int    *queue;   // n
} nc_work_t;

static size_t nc_bytes(int n, int kmax) {
  return ((size_t) kmax * kmax + 3 * (size_t) kmax + (size_t) n) * sizeof(double) +
         2 * (size_t) n * sizeof(int);
}

static void nc_init(nc_work_t *w, char *buf, int n, int kmax) {
  w->dense = (double *) buf;  buf += (size_t) kmax * kmax * sizeof(double);
  w->vals  = (double *) buf;  buf += (size_t) kmax * sizeof(double);
  w->tmp   = (double *) buf;  buf += 2 * (size_t) kmax * sizeof(double);
  w->all   = (double *) buf;  buf += (size_t) n * sizeof(double);
  w->label = (int *) buf;     buf += (size_t) n * sizeof(int);
  w->queue = (int *) buf;
}

static int int_cmp(const void *a, const void *b) {
  int x = *(const int *) a, y = *(const int *) b;
  return (x > y) - (x < y);
}

// The natural connectivity ln((1/N) sum_i exp(lambda_i)),
// unnormalised, of the graph on the nodes with alive[v]
// (all when NULL), N of them, with edge weights g->val
// (or 1 when `binary`). The eigenvalues are those of each
// component (a node alone has eigenvalue 0), with the
// largest factored out of the sum so that exp() never
// overflows. Sets *failed if an eigenvalue didn't
// converge. N = 0 gives NaN.
static double nc_value(const nw_graph_t *g, const char *alive, int binary,
                       nc_work_t *w, int *failed) {

  int n = g->n, na = 0, nv = 0;

  for (int v = 0; v < n; v++) w->label[v] = -1;

  for (int v = 0; v < n; v++) {
    if (alive && !alive[v]) continue;
    na++;
    if (w->label[v] >= 0) continue;

    // The component of v, by breadth-first search.
    int head = 0, tail = 0;
    w->queue[tail++] = v;
    w->label[v]      = 0;
    while (head < tail) {
      int u = w->queue[head++];
      for (int x = g->ptr[u]; x < g->ptr[u + 1]; x++) {
        int t = g->adj[x];
        if ((alive && !alive[t]) || w->label[t] >= 0) continue;
        w->label[t]      = 0;
        w->queue[tail++] = t;
      }
    }

    int k = tail;
    if (k == 1) { w->all[nv++] = 0; continue; }

    // Local indices in increasing node order.
    qsort(w->queue, (size_t) k, sizeof(int), int_cmp);
    for (int i = 0; i < k; i++) w->label[w->queue[i]] = i;

    double *A = w->dense;
    memset(A, 0, (size_t) k * k * sizeof(double));
    for (int i = 0; i < k; i++) {
      int u = w->queue[i];
      for (int x = g->ptr[u]; x < g->ptr[u + 1]; x++) {
        int t = g->adj[x];
        if (alive && !alive[t]) continue;
        A[(size_t) i * k + w->label[t]] = binary ? 1 : g->val[x];
      }
    }

    // A is read (lower triangle) as it is copied into
    // itself, so it can be its own workspace.
    if (lz_sym_eigenvalues(A, k, w->vals, A, w->tmp)) *failed = 1; // # nocov
    for (int i = 0; i < k; i++) w->all[nv++] = w->vals[i];
  }

  if (na == 0) return R_NaN;

  double top = w->all[0];
  for (int i = 1; i < nv; i++) if (w->all[i] > top) top = w->all[i];
  double s = 0;
  for (int i = 0; i < nv; i++) s += exp(w->all[i] - top);

  return top + log(s) - log((double) na);
}

// Normalised by N - ln N, about the value for a complete
// graph of N nodes (with its self-loops) as N grows.
static double nc_norm(double nc, int na) {
  if (na < 1) return R_NaN;
  return nc / (na - log((double) na));
}


// The largest component's size: the size of the largest
// component a node of the graph is in.
static int largest_component(const nw_graph_t *g, int *label, int *queue) {
  int n = g->n, best = 0;
  for (int v = 0; v < n; v++) label[v] = 0;
  for (int v = 0; v < n; v++) {
    if (label[v]) continue;
    int head = 0, tail = 0;
    queue[tail++] = v;
    label[v]      = 1;
    while (head < tail) {
      int u = queue[head++];
      for (int x = g->ptr[u]; x < g->ptr[u + 1]; x++) {
        int t = g->adj[x];
        if (label[t]) continue;
        label[t]      = 1;
        queue[tail++] = t;
      }
    }
    if (tail > best) best = tail;
  }
  return best;
}


//======================================================
// R interface: n, from, to (0-based), w (weights),
// binary (logical). Returns c(natural connectivity,
// normalised), over all n nodes, of the adjacency matrix
// with 1 on its diagonal (NetCoMi's).
//======================================================
SEXP C_network_natconn(SEXP sexp_n, SEXP sexp_from, SEXP sexp_to, SEXP sexp_w, SEXP sexp_binary) {

  int n      = asInteger(sexp_n);
  int binary = asLogical(sexp_binary);
  if (n < 1) error("Invalid arguments to C_network_natconn()."); // # nocov

  nw_graph_t g;
  nw_build(&g, n, sexp_from, sexp_to, sexp_w);

  int *label = (int *) R_alloc((size_t) n, sizeof(int));
  int *queue = (int *) R_alloc((size_t) n, sizeof(int));
  int  kmax  = largest_component(&g, label, queue);

  nc_work_t w;
  nc_init(&w, R_alloc(nc_bytes(n, kmax), 1), n, kmax);

  int    failed = 0;
  double nc     = nc_value(&g, NULL, binary, &w, &failed);
  if (failed) warning("An eigenvalue of the natural connectivity did not converge."); // # nocov

  SEXP res = PROTECT(allocVector(REALSXP, 2));
  REAL(res)[0] = nc + 1;
  REAL(res)[1] = nc_norm(nc + 1, n);
  UNPROTECT(1);
  return res;
}



//======================================================
// Global efficiency.
//======================================================

typedef struct { double key; int node; } ef_heap_t;

static void ef_push(ef_heap_t *h, int *size, double key, int node) {
  int i = (*size)++;
  while (i > 0) {
    int p = (i - 1) / 2;
    if (h[p].key < key || (h[p].key == key && h[p].node <= node)) break;
    h[i] = h[p];
    i = p;
  }
  h[i].key  = key;
  h[i].node = node;
}

static ef_heap_t ef_pop(ef_heap_t *h, int *size) {
  ef_heap_t top  = h[0];
  ef_heap_t last = h[--(*size)];
  int i = 0, n = *size;
  for (;;) {
    int c = 2 * i + 1;
    if (c >= n) break;
    if (c + 1 < n && (h[c + 1].key < h[c].key ||
                      (h[c + 1].key == h[c].key && h[c + 1].node < h[c].node))) c++;
    if (last.key < h[c].key || (last.key == h[c].key && last.node <= h[c].node)) break;
    h[i] = h[c];
    i = c;
  }
  if (n > 0) h[i] = last;
  return top;
}

static nw_graph_t  ef_g;
static int         ef_hops;     // 1: every edge has length 1 (BFS).
static int        *ef_comp;     // n: each node's component.
static double     *ef_src;      // n: sum of 1 / d from each source, whole graph.
static double     *ef_sum;      // n: the sum over ordered pairs without node i.
static char       *ef_work;
static size_t      ef_wlen;
static int         ef_pass;     // 0: whole graph (ef_src); 1: without each node.

// Sum of 1 / d(s, t) over the nodes t reached from s,
// avoiding node `skip`.
static double ef_from(int s, int skip, double *dist, int *queue, ef_heap_t *heap, char *done) {

  const nw_graph_t *g = &ef_g;
  double sum = 0;

  if (ef_hops) {
    int head = 0, tail = 0;
    queue[tail++] = s;
    dist[s]       = 0;
    while (head < tail) {
      int u = queue[head++];
      if (u != s) sum += 1 / dist[u];
      for (int x = g->ptr[u]; x < g->ptr[u + 1]; x++) {
        int t = g->adj[x];
        if (t == skip || !isinf(dist[t])) continue;
        dist[t]       = dist[u] + 1;
        queue[tail++] = t;
      }
    }
    for (int i = 0; i < tail; i++) dist[queue[i]] = INFINITY;
    return sum;
  }

  int hs = 0, nd = 0;
  dist[s] = 0;
  ef_push(heap, &hs, 0, s);
  while (hs > 0) {
    ef_heap_t top = ef_pop(heap, &hs);
    int u = top.node;
    if (done[u] || top.key != dist[u]) continue;
    done[u]     = 1;
    queue[nd++] = u;
    if (u != s) sum += 1 / dist[u];
    for (int x = g->ptr[u]; x < g->ptr[u + 1]; x++) {
      int t = g->adj[x];
      if (t == skip || done[t]) continue;
      double alt = dist[u] + g->val[x];
      if (alt < dist[t]) {
        dist[t] = alt;
        ef_push(heap, &hs, alt, t);
      }
    }
  }
  // Reset what was touched: the nodes settled, and their
  // neighbours (whose dist may have been lowered).
  for (int i = 0; i < nd; i++) {
    int u = queue[i];
    dist[u] = INFINITY;
    done[u] = 0;
    for (int x = g->ptr[u]; x < g->ptr[u + 1]; x++) dist[g->adj[x]] = INFINITY;
  }
  return sum;
}

static void *ef_worker(void *arg) {

  int thread_i  = ((worker_t *) arg)->i;
  int n_threads = ((worker_t *) arg)->n;
  int n         = ef_g.n;

  char      *w     = ef_work + (size_t) thread_i * ef_wlen;
  double    *dist  = (double *) w;     w += (size_t) n * sizeof(double);
  ef_heap_t *heap  = (ef_heap_t *) w;  w += (2 * (size_t) ef_g.m + 1) * sizeof(ef_heap_t);
  int       *queue = (int *) w;        w += (size_t) n * sizeof(int);
  char      *done  = w;

  for (int v = 0; v < n; v++) { dist[v] = INFINITY; done[v] = 0; }

  for (int i = thread_i; i < n; i += n_threads) {

    if (ef_pass == 0) {
      ef_src[i] = ef_from(i, -1, dist, queue, heap, done);
      continue;
    }

    // Without node i: only the pairs in i's component
    // change. Sources in fixed order.
    double sum = 0;
    for (int s = 0; s < n; s++) {
      if (s == i) continue;
      sum += (ef_comp[s] == ef_comp[i]) ? ef_from(s, i, dist, queue, heap, done) : ef_src[s];
    }
    ef_sum[i] = sum;
  }

  return NULL;
}


//======================================================
// R interface.
//
// n:     nodes (each with at least one edge).
// from, to: 0-based ends of each edge.
// len:   each edge's length (positive), used unless `hops`.
// hops:  logical: every edge has length 1.
// cpus:  threads.
//
// Returns list(sum, sum_without): the sum of 1 / d over
// the ordered pairs of distinct nodes (0 for pairs not
// connected), of the whole graph, and of the graph without
// node i, for each i.
//======================================================
SEXP C_network_efficiency(SEXP sexp_n, SEXP sexp_from, SEXP sexp_to, SEXP sexp_len,
                          SEXP sexp_hops, SEXP sexp_cpus) {

  int n    = asInteger(sexp_n);
  int cpus = asInteger(sexp_cpus);
  if (n < 1 || cpus < 1) error("Invalid arguments to C_network_efficiency()."); // # nocov

  nw_build(&ef_g, n, sexp_from, sexp_to, sexp_len);
  ef_hops = asLogical(sexp_hops);
  if (!ef_hops)
    for (int x = 0; x < 2 * ef_g.m; x++)
      if (!(ef_g.val[x] > 0) || !isfinite(ef_g.val[x]))
        error("Invalid arguments to C_network_efficiency()."); // # nocov

  SEXP res = PROTECT(allocVector(VECSXP, 2));
  SEXP s1  = PROTECT(allocVector(REALSXP, 1)); SET_VECTOR_ELT(res, 0, s1);
  SEXP s2  = PROTECT(allocVector(REALSXP, n)); SET_VECTOR_ELT(res, 1, s2);

  // Components (each node's first node).
  ef_comp    = (int *) R_alloc((size_t) n, sizeof(int));
  int *queue = (int *) R_alloc((size_t) n, sizeof(int));
  for (int v = 0; v < n; v++) ef_comp[v] = -1;
  for (int v = 0; v < n; v++) {
    if (ef_comp[v] >= 0) continue;
    int head = 0, tail = 0;
    queue[tail++] = v;
    ef_comp[v]    = v;
    while (head < tail) {
      int u = queue[head++];
      for (int x = ef_g.ptr[u]; x < ef_g.ptr[u + 1]; x++) {
        int t = ef_g.adj[x];
        if (ef_comp[t] >= 0) continue;
        ef_comp[t]    = v;
        queue[tail++] = t;
      }
    }
  }

  ef_src  = (double *) R_alloc((size_t) n, sizeof(double));
  ef_sum  = REAL(s2);
  ef_wlen = (size_t) n * sizeof(double) + (2 * (size_t) ef_g.m + 1) * sizeof(ef_heap_t) +
            (size_t) n * sizeof(int) + (size_t) n;
  ef_wlen = (ef_wlen + 15) / 16 * 16;

  // Work: one search, about (m + n) steps, per source; the
  // second pass runs about n of them per task.
  double one = 2.0 * ef_g.m + n;
  int    nt  = threads_for(cpus, (double) n * one, 2e5);
  if (nt > n) nt = n;
  ef_work = R_alloc((size_t) (nt > 1 ? nt : 1) * ef_wlen, 1);

  ef_pass = 0;
  run_parallel(ef_worker, nt, nt > 1 ? 100 : 1);

  nt = threads_for(cpus, (double) n * n * one, 2e5);
  if (nt > n) nt = n;
  if (nt > 1) ef_work = R_alloc((size_t) nt * ef_wlen, 1);
  ef_pass = 1;
  run_parallel(ef_worker, nt, nt > 1 ? 100 : 1);

  double total = 0;
  for (int s = 0; s < n; s++) total += ef_src[s];
  REAL(s1)[0] = total;

  UNPROTECT(3);
  return res;
}



//======================================================
// Robustness.
//======================================================

static nw_graph_t  rb_g;        // Weights: the associations r.
static const double *rb_b;      // n: each node's abundance weight.
static const int  *rb_k;        // n_frac: nodes removed, increasing.
static int         rb_nf;
static int         rb_draws;
static const int  *rb_orders;   // n x draws (0-based), or NULL.
static uint64_t    rb_seed;
static int         rb_nc;       // Whether to compute natural connectivity.
static int         rb_kmax;
static double     *rb_surv;     // n_frac x draws
static double     *rb_lcc;      // n_frac x draws
static double     *rb_natc;     // n_frac x draws
static char       *rb_work;
static size_t      rb_wlen;
static int         rb_failed;   // An eigenvalue failed to converge (any task).

static void *rb_worker(void *arg) {

  int thread_i  = ((worker_t *) arg)->i;
  int n_threads = ((worker_t *) arg)->n;
  const nw_graph_t *g = &rb_g;
  int n = g->n;

  char *w      = rb_work + (size_t) thread_i * rb_wlen;
  int  *order  = (int *) w;   w += (size_t) n * sizeof(int);
  int  *rank   = (int *) w;   w += (size_t) n * sizeof(int);
  int  *parent = (int *) w;   w += (size_t) n * sizeof(int);
  int  *size   = (int *) w;   w += (size_t) n * sizeof(int);
  char *alive  = w;           w += ((size_t) n + 15) / 16 * 16;
  nc_work_t ncw;
  if (rb_nc) nc_init(&ncw, w, n, rb_kmax);

  for (int b = thread_i; b < rb_draws; b += n_threads) {

    double *surv = rb_surv + (size_t) b * rb_nf;
    double *lcc  = rb_lcc  + (size_t) b * rb_nf;
    double *natc = rb_natc ? rb_natc + (size_t) b * rb_nf : NULL;

    // The order of removal: given, or a Fisher-Yates
    // shuffle on draw b's own stream.
    if (rb_orders) {
      memcpy(order, rb_orders + (size_t) b * n, (size_t) n * sizeof(int));
    }
    else {
      rng_t rng;
      rng_seed(&rng, rb_seed, (uint64_t) b + 1);
      for (int v = 0; v < n; v++) order[v] = v;
      for (int t = n - 1; t > 0; t--) {
        int u = (int) pcg32_bounded(&rng.pcg, (uint32_t) t + 1);
        int x = order[t]; order[t] = order[u]; order[u] = x;
      }
    }
    for (int v = 0; v < n; v++) rank[order[v]] = v;

    // The surviving share and natural connectivity, for
    // each number removed k: the first k of `order` are
    // gone. A remaining node survives when the
    // abundance-weighted sum of its associations with the
    // remaining nodes is above 0 (summed afresh, in
    // neighbour order, so that a node with no remaining
    // neighbours has exactly 0).
    for (int f = 0; f < rb_nf; f++) {
      int k = rb_k[f];
      for (int v = 0; v < n; v++) alive[v] = rank[v] >= k;
      int s = 0;
      for (int v = 0; v < n; v++) {
        if (!alive[v]) continue;
        double sum = 0;
        for (int x = g->ptr[v]; x < g->ptr[v + 1]; x++)
          if (alive[g->adj[x]]) sum += rb_b[g->adj[x]] * g->val[x];
        if (sum > 0) s++;
      }
      surv[f] = (double) s / n;
      if (natc) {
        int failed = 0;
        natc[f] = nc_value(g, alive, 1, &ncw, &failed);
        if (failed) rb_failed = 1; // # nocov
      }
    }

    // The largest component, by union-find, adding nodes
    // back in reverse order of removal.
    int big = 0, f = rb_nf - 1;
    for (int v = 0; v < n; v++) { parent[v] = -1; size[v] = 0; }
    for (int k = n; k >= 0; k--) {
      while (f >= 0 && rb_k[f] == k) lcc[f--] = (double) big / n;
      if (k == 0) break;
      int v = order[k - 1];
      parent[v] = v;
      size[v]   = 1;
      if (big < 1) big = 1;
      for (int x = g->ptr[v]; x < g->ptr[v + 1]; x++) {
        int u = g->adj[x];
        if (parent[u] < 0) continue;
        int a = v, c = u;
        while (parent[a] != a) { parent[a] = parent[parent[a]]; a = parent[a]; }
        while (parent[c] != c) { parent[c] = parent[parent[c]]; c = parent[c]; }
        if (a == c) continue;
        if (size[a] < size[c]) { int t = a; a = c; c = t; }
        parent[c] = a;
        size[a]  += size[c];
        if (size[a] > big) big = size[a];
      }
    }
  }

  return NULL;
}


//======================================================
// R interface.
//
// n:       nodes.
// from, to: 0-based ends of each edge; r: its association.
// b:       each node's weight (mean relative abundance, or 1).
// k:       the numbers of nodes removed, increasing, from
//          0 to n.
// orders:  an n x draws integer matrix of removal orders
//          (0-based), or NULL for random ones.
// draws, seed: random orders and their seed.
// nc:      logical: compute natural connectivity.
// cpus:    threads.
//
// Returns list(surviving, lcc, natural) of length(k) x
// draws matrices (natural is NULL without nc). Natural
// connectivity is Wu et al.'s, unnormalised, of the binary
// adjacency matrix (0 on the diagonal) of the remaining
// nodes (as ggClusterNet's nc()); NaN when none remain.
//======================================================
SEXP C_network_robustness(SEXP sexp_n, SEXP sexp_from, SEXP sexp_to, SEXP sexp_r,
                          SEXP sexp_b, SEXP sexp_k, SEXP sexp_orders, SEXP sexp_draws,
                          SEXP sexp_seed, SEXP sexp_nc, SEXP sexp_cpus) {

  int n     = asInteger(sexp_n);
  int cpus  = asInteger(sexp_cpus);
  int draws = asInteger(sexp_draws);
  if (n < 1 || cpus < 1 || draws < 1 || LENGTH(sexp_b) != n)
    error("Invalid arguments to C_network_robustness()."); // # nocov

  nw_build(&rb_g, n, sexp_from, sexp_to, sexp_r);
  rb_b      = REAL(sexp_b);
  rb_k      = INTEGER(sexp_k);
  rb_nf     = LENGTH(sexp_k);
  rb_draws  = draws;
  rb_orders = isNull(sexp_orders) ? NULL : INTEGER(sexp_orders);
  rb_seed   = (uint64_t) asInteger(sexp_seed);
  rb_nc     = asLogical(sexp_nc);
  rb_failed = 0;

  for (int f = 0; f < rb_nf; f++)
    if (rb_k[f] < 0 || rb_k[f] > n || (f > 0 && rb_k[f] <= rb_k[f - 1]))
      error("Invalid arguments to C_network_robustness()."); // # nocov
  if (rb_orders && XLENGTH(sexp_orders) != (R_xlen_t) n * draws)
    error("Invalid arguments to C_network_robustness()."); // # nocov

  SEXP res = PROTECT(allocVector(VECSXP, 3));
  SEXP s1  = PROTECT(allocMatrix(REALSXP, rb_nf, draws)); SET_VECTOR_ELT(res, 0, s1);
  SEXP s2  = PROTECT(allocMatrix(REALSXP, rb_nf, draws)); SET_VECTOR_ELT(res, 1, s2);
  rb_surv  = REAL(s1);
  rb_lcc   = REAL(s2);
  rb_natc  = NULL;
  if (rb_nc) {
    SEXP s3 = PROTECT(allocMatrix(REALSXP, rb_nf, draws));
    SET_VECTOR_ELT(res, 2, s3);
    UNPROTECT(1);
    rb_natc = REAL(s3);
  }

  int *label = (int *) R_alloc((size_t) n, sizeof(int));
  int *queue = (int *) R_alloc((size_t) n, sizeof(int));
  rb_kmax    = largest_component(&rb_g, label, queue);

  rb_wlen = 4 * (size_t) n * sizeof(int) + ((size_t) n + 15) / 16 * 16;
  if (rb_nc) rb_wlen += nc_bytes(n, rb_kmax);
  rb_wlen = (rb_wlen + 15) / 16 * 16;

  // Work per draw: about (n + m) per fraction, and the
  // eigenvalues (about kmax^3) with natural connectivity.
  double work = (double) rb_nf * (2.0 * rb_g.m + n);
  if (rb_nc) work += (double) rb_nf * rb_kmax * rb_kmax * rb_kmax;
  int nt = threads_for(cpus, work * draws, 2e5);
  if (nt > draws) nt = draws;
  rb_work = R_alloc((size_t) nt * rb_wlen, 1);

  run_parallel(rb_worker, nt, nt > 1 ? 100 : 1);

  if (rb_failed) warning("An eigenvalue of the natural connectivity did not converge."); // # nocov

  UNPROTECT(3);
  return res;
}
