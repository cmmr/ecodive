// Copyright (c) 2026 ecodive authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// Sample-based species accumulation and pooled richness estimators, for
// species_accumulation(), species_pool() and species_pool_accumulation().
// Written in a clean room from the papers (vegan, iNEXT and SpadeR are GPL
// and were only run, for their outputs). See plans/species_accumulation.md.
//
//   * The exact (expected) accumulation curve over all orders of the
//     samples (Ugland et al. 2003; Colwell et al. 2004, 2012), with the
//     absence probabilities of rarefaction_curve.c (rc_absence(), with N
//     samples in place of N reads); its conditional sd (vegan's, computed
//     as a variance across samples, without forming feature pairs) and
//     its unconditional sd (Colwell et al. 2012).
//   * Coleman et al.'s (1982) random-placement curve.
//   * Curves over random orders of the samples, and the pool estimators as
//     samples are added (incidence: Chao2, jackknives, bootstrap, ICE;
//     abundance: Chao1 and ACE of the pooled reads).
//   * The pool estimators and their standard errors (Chao 1987; Chiu et
//     al. 2014; Smith & van Belle 1984; Lee & Chao 1994; Chao & Chiu 2016).
//
//   C_species_pool()      pool estimates per group
//   C_species_closed()    exact and Coleman curves per group
//   C_species_random()    per-order curves or pool estimates per group
//   C_species_summary()   mean, sd and quantiles of each column
//   C_species_pooled()    each group's pooled reads per feature

#include "ecodive.h"


//======================================================
// The table by group: each group's samples ("slots", in
// input order), their features present (renumbered
// within the group) and values, and each feature's
// incidence (the samples of the group it is in).
//======================================================

static int     sa_G;      // Groups.
static int    *sa_gpos;   // Group g's slots: sa_gpos[g] .. sa_gpos[g + 1] - 1.
static int    *sa_gsam;   // Each slot's sample (0-based, in counts).
static int    *sa_spos;   // Slot t's features: sa_feat[sa_spos[t] .. sa_spos[t + 1] - 1].
static int    *sa_feat;   // Local feature ids (0 .. D_g - 1).
static double *sa_val;    // Their values.
static int    *sa_dpos;   // Group g's features: sa_dpos[g] .. sa_dpos[g + 1] - 1.
static int    *sa_Y;      // Each (group, feature)'s incidence.
static int    *sa_fcls;   // Each (group, feature)'s class: its index among the group's distinct incidences.
static int    *sa_kpos;   // Group g's classes: sa_kpos[g] .. sa_kpos[g + 1] - 1.
static double *sa_kval;   // Each class's incidence (increasing) ...
static double *sa_kQ;     // ... and its number of features.
static int     sa_maxN, sa_maxD, sa_maxK;

#define GN(g) (sa_gpos[(g) + 1] - sa_gpos[(g)])
#define GD(g) (sa_dpos[(g) + 1] - sa_dpos[(g)])
#define GK(g) (sa_kpos[(g) + 1] - sa_kpos[(g)])

static void sa_setup (SEXP sexp_counts, SEXP sexp_margin, SEXP sexp_grp, int G) {

  ecomatrix_t *em = new_ecomatrix(sexp_counts, sexp_margin);
  int n = em->n_samples, D = em->n_otus;
  const int *grp = INTEGER(sexp_grp);
  if (G < 1 || LENGTH(sexp_grp) != n) {
    free_all();                                   // # nocov
    error("Groups don't match the samples.");     // # nocov
  }
  for (int s = 0; s < n; s++)
    if (grp[s] >= G) {
      free_all();                                 // # nocov
      error("Groups don't match the samples.");   // # nocov
    }

  sa_G    = G;
  sa_gpos = (int *) safe_malloc((size_t) (G + 1) * sizeof(int));
  for (int g = 0; g <= G; g++) sa_gpos[g] = 0;
  for (int s = 0; s < n; s++) if (grp[s] >= 0) sa_gpos[grp[s] + 1]++;
  for (int g = 0; g < G; g++) sa_gpos[g + 1] += sa_gpos[g];
  int T = sa_gpos[G];

  sa_gsam = (int *) safe_malloc((size_t) (T + 1) * sizeof(int));
  int *fill = (int *) safe_malloc((size_t) (G + 1) * sizeof(int));
  for (int g = 0; g < G; g++) fill[g] = sa_gpos[g];
  for (int s = 0; s < n; s++) if (grp[s] >= 0) sa_gsam[fill[grp[s]]++] = s;

  sa_spos = (int *) safe_malloc((size_t) (T + 1) * sizeof(int));
  sa_spos[0] = 0;
  for (int t = 0; t < T; t++) {
    int s = sa_gsam[t], c = 0;
    for (int i = em->pos_vec[s]; i < em->pos_vec[s + 1]; i++) if (em->val_vec[i] > 0) c++;
    sa_spos[t + 1] = sa_spos[t] + c;
  }
  int nnz = sa_spos[T];

  sa_feat = (int *)    safe_malloc((size_t) (nnz + 1) * sizeof(int));
  sa_val  = (double *) safe_malloc((size_t) (nnz + 1) * sizeof(double));
  sa_Y    = (int *)    safe_malloc((size_t) (nnz + 1) * sizeof(int));
  sa_fcls = (int *)    safe_malloc((size_t) (nnz + 1) * sizeof(int));
  sa_dpos = (int *)    safe_malloc((size_t) (G + 1) * sizeof(int));
  int *map = (int *)   safe_malloc((size_t) (D + 1) * sizeof(int));
  for (int o = 0; o < D; o++) map[o] = -1;

  sa_dpos[0] = 0;
  sa_maxN = 1; sa_maxD = 1;
  for (int g = 0; g < G; g++) {
    int Dg = 0, *Y = sa_Y + sa_dpos[g];
    for (int t = sa_gpos[g]; t < sa_gpos[g + 1]; t++) {
      int s = sa_gsam[t], k = sa_spos[t];
      for (int i = em->pos_vec[s]; i < em->pos_vec[s + 1]; i++) {
        if (!(em->val_vec[i] > 0)) continue;
        int o = em->otu_vec[i];
        if (map[o] < 0) { map[o] = Dg; Y[Dg] = 0; Dg++; }
        sa_feat[k] = map[o];
        sa_val[k]  = em->val_vec[i];
        Y[map[o]]++;
        k++;
      }
    }
    for (int t = sa_gpos[g]; t < sa_gpos[g + 1]; t++) {
      int s = sa_gsam[t];
      for (int i = em->pos_vec[s]; i < em->pos_vec[s + 1]; i++) map[em->otu_vec[i]] = -1;
    }
    sa_dpos[g + 1] = sa_dpos[g] + Dg;
    if (GN(g) > sa_maxN) sa_maxN = GN(g);
    if (Dg    > sa_maxD) sa_maxD = Dg;
  }

  // Each group's distinct incidences (classes) and their counts.
  sa_kpos = (int *)    safe_malloc((size_t) (G + 1) * sizeof(int));
  sa_kval = (double *) safe_malloc((size_t) (sa_dpos[G] + 1) * sizeof(double));
  sa_kQ   = (double *) safe_malloc((size_t) (sa_dpos[G] + 1) * sizeof(double));
  int *cls = (int *)   safe_malloc((size_t) (sa_maxN + 2) * sizeof(int));
  sa_kpos[0] = 0;
  sa_maxK = 1;
  for (int g = 0; g < G; g++) {
    int N = GN(g), K = 0, *Y = sa_Y + sa_dpos[g], *fc = sa_fcls + sa_dpos[g];
    double *kv = sa_kval + sa_kpos[g], *kq = sa_kQ + sa_kpos[g];
    for (int y = 0; y <= N; y++) cls[y] = 0;
    for (int i = 0; i < GD(g); i++) cls[Y[i]]++;
    for (int y = 1; y <= N; y++) {
      if (cls[y] == 0) continue;
      kv[K] = y; kq[K] = cls[y]; cls[y] = K; K++;
    }
    for (int i = 0; i < GD(g); i++) fc[i] = cls[Y[i]];
    sa_kpos[g + 1] = sa_kpos[g] + K;
    if (K > sa_maxK) sa_maxK = K;
  }
}


// Q_k: the number of the group's features found in exactly k of its
// samples, from its classes, for k = 1 .. kmax (Q[0] unused).
static void sa_freq (int g, double *Q, int kmax) {
  for (int k = 0; k <= kmax; k++) Q[k] = 0;
  for (int c = sa_kpos[g]; c < sa_kpos[g + 1]; c++)
    if (sa_kval[c] <= kmax) Q[(int) sa_kval[c]] = sa_kQ[c];
}




//======================================================
// Pool estimators from the incidence frequencies Q_k of
// T samples (Q[k], k = 1 .. kmax; Q[1] and Q[2] always).
//
// Standard errors are by the delta method under a
// multinomial model for the Q_k (Chao 1987; Chiu et al.
// 2014, web appendix): for an estimate S_obs + f0(Q),
//
//   Var = sum_k (1 + e_k)^2 Q_k - (sum_k (1 + e_k) Q_k)^2 / S,
//
// with e_k = d f0 / d Q_k and S the estimate. Expanded,
// so that nothing large cancels:
//
//   Var = f0 + sum_k e_k^2 Q_k - (sum_k e_k Q_k - f0)^2 / S.
//
// For Chao2 this is exactly vegan's two forms.
//======================================================

static double delta_var (double f0, double S, const double *e, const double *Q, int kmax) {
  double se2 = 0, eq = 0;
  for (int k = 1; k <= kmax; k++) { se2 += e[k] * e[k] * Q[k]; eq += e[k] * Q[k]; }
  double d = eq - f0;
  double v = f0 + se2 - ((S > 0) ? d * d / S : 0);
  return (v > 0) ? v : 0;
}


// Chao2 (Chao 1987), with the small-sample factor A of Chiu et al.
// (2014): S + A Q1^2 / (2 Q2), or with Q2 = 0 (or bias_corrected),
// S + A Q1 (Q1 - 1) / (2 (Q2 + 1)).
static double chao2_est (double S, double Q1, double Q2, double A, int bc, double *var) {
  double f0, e[3] = {0, 0, 0}, Q[3] = {0, Q1, Q2};
  if (bc || Q2 == 0) {
    f0   = A * Q1 * (Q1 - 1) / (2 * (Q2 + 1));
    e[1] = A * (2 * Q1 - 1) / (2 * (Q2 + 1));
    e[2] = -f0 / (Q2 + 1);
  }
  else {
    f0   = A * Q1 * Q1 / (2 * Q2);
    e[1] = A * Q1 / Q2;
    e[2] = -A * Q1 * Q1 / (2 * Q2 * Q2);
  }
  if (var) *var = delta_var(f0, S + f0, e, Q, 2);
  return S + f0;
}


// ICE, the incidence-based coverage estimator (Lee & Chao 1994), with
// the sample coverage of the infrequent features estimated as in Chao &
// Chiu (2016, Eq. 12b; SpadeR's ChaoSpecies()):
//
//   ICE = S_freq + S_inf / C + Q1 / C * gamma^2,
//   C   = 1 - Q1 / U * A,  A = (T - 1) Q1 / ((T - 1) Q1 + 2 Q2)
//         (with Q2 = 0: (T - 1)(Q1 - 1) / ((T - 1)(Q1 - 1) + 2)),
//   gamma^2 = max(S_inf / C * T / (T - 1) * W / (U (U - 1)) - 1, 0),
//
// where the infrequent features are those in at most `cut` samples,
// S_inf of them, with U incidences and W = sum k (k - 1) Q_k. Q has
// kmax = max(cut, 2) entries. The derivatives e_k are analytic.
static double ice_est (double S, const double *Q, int cut, double T, double *var, double *e) {

  int    kmax = (cut > 2) ? cut : 2;
  double Q1 = Q[1], Q2 = Q[2];
  double Sinf = 0, U = 0, W = 0;
  for (int k = 1; k <= cut; k++) { Sinf += Q[k]; U += k * Q[k]; W += (double) k * (k - 1) * Q[k]; }
  for (int k = 0; k <= kmax; k++) e[k] = 0;

  if (Sinf == 0) { if (var) *var = 0; return S; }

  double A = 0, dA1 = 0, dA2 = 0;
  if (Q1 > 0 && Q2 > 0) {
    double den = (T - 1) * Q1 + 2 * Q2;
    A   = (T - 1) * Q1 / den;
    dA1 = 2 * (T - 1) * Q2 / (den * den);
    dA2 = -2 * (T - 1) * Q1 / (den * den);
  }
  else if (Q1 > 0) {
    double den = (T - 1) * (Q1 - 1) + 2;
    A   = (T - 1) * (Q1 - 1) / den;
    dA1 = 2 * (T - 1) / (den * den);
  }
  double C  = 1 - Q1 / U * A;
  double c0 = T / (T - 1);
  double R  = (U > 1) ? Sinf / C * c0 * W / (U * (U - 1)) : 0;
  double g2 = (R > 1) ? R - 1 : 0;
  double f0 = Sinf / C - Sinf + Q1 * g2 / C;

  for (int k = 1; k <= kmax; k++) {
    double dS  = (k <= cut) ? 1 : 0, dU = k * dS, dW = (double) k * (k - 1) * dS;
    double dQ1 = (k == 1) ? 1 : 0,   dQ2 = (k == 2) ? 1 : 0;
    double dA  = dQ1 * dA1 + dQ2 * dA2;
    double dC  = -((dQ1 * A + Q1 * dA) / U - Q1 * A * dU / (U * U));
    double dg2 = 0;
    if (R > 1) {
      double uu = U * (U - 1);
      dg2 = c0 * ((dS * W + Sinf * dW) / (C * uu) -
                  Sinf * W * (dC / C + dU / U + dU / (U - 1)) / (C * uu));
    }
    e[k] = dS / C - Sinf * dC / (C * C) - dS + dQ1 * g2 / C + Q1 * dg2 / C - Q1 * g2 * dC / (C * C);
  }

  if (var) *var = delta_var(f0, S + f0, e, Q, kmax);
  return S + f0;
}




//======================================================
// species_pool(): the estimators for each group.
//======================================================

// Each feature's samples within the group (for the
// bootstrap's co-occurring pairs).
static int    *bp_fpos, *bp_fslot;
static int     bp_g;
static double *bp_tab;        // (z / N)^N, z = 0 .. N.
static double *bp_contrib;    // Each feature's sum over its pairs.
static int    *bp_cnt, *bp_touch;

// The pairs (i, j > i) that share a sample: each adds
// ((N - Y_i - Y_j + C_ij) / N)^N - g(Y_i, Y_j), where C_ij
// is the number of samples with both and g the term the
// class sum gave the pair as if they never met: ((N - Y_i
// - Y_j) / N)^N, or 0 when Y_i + Y_j > N (they must meet).
static void *boot_pairs_worker (void *arg) {
  int  t = ((worker_t *) arg)->i, n = ((worker_t *) arg)->n;
  int  g = bp_g, N = GN(g), Dg = GD(g);
  int *cnt = bp_cnt + (size_t) t * sa_maxD, *touch = bp_touch + (size_t) t * sa_maxD;
  const int *Y = sa_Y + sa_dpos[g];
  int  base = sa_gpos[g];

  for (int i = t; i < Dg; i += n) {
    int nt = 0;
    for (int a = bp_fpos[i]; a < bp_fpos[i + 1]; a++) {
      int slot = base + bp_fslot[a];
      for (int b = sa_spos[slot]; b < sa_spos[slot + 1]; b++) {
        int j = sa_feat[b];
        if (j <= i) continue;
        if (cnt[j] == 0) touch[nt++] = j;
        cnt[j]++;
      }
    }
    double acc = 0;
    for (int u = 0; u < nt; u++) {
      int j = touch[u], z = N - Y[i] - Y[j];
      acc += bp_tab[z + cnt[j]] - ((z >= 0) ? bp_tab[z] : 0);
      cnt[j] = 0;
    }
    bp_contrib[i] = acc;
  }
  return NULL;
}


// Columns of C_species_pool()'s result.
#define SP_COLS 14

SEXP C_species_pool (SEXP sexp_counts, SEXP sexp_margin, SEXP sexp_grp,
                     SEXP sexp_n_grp, SEXP sexp_small, SEXP sexp_bc,
                     SEXP sexp_cutoff, SEXP sexp_n_threads) {

  init_n_ptrs(40);
  int G = asInteger(sexp_n_grp), small = asLogical(sexp_small), bc = asLogical(sexp_bc);
  int cut = asInteger(sexp_cutoff), n_threads = asInteger(sexp_n_threads);
  if (n_threads < 1) n_threads = 1;

  sa_setup(sexp_counts, sexp_margin, sexp_grp, G);

  int kmax = (sa_maxN > cut) ? sa_maxN : cut;
  if (kmax < 2) kmax = 2;
  double *Q  = (double *) safe_malloc((size_t) (kmax + 1) * sizeof(double));
  double *e  = (double *) safe_malloc((size_t) (kmax + 1) * sizeof(double));
  double *Qc = (double *) safe_malloc((size_t) (kmax + 1) * sizeof(double));
  double *r  = (double *) safe_malloc((size_t) (sa_maxN + 1) * sizeof(double));
  bp_tab     = (double *) safe_malloc((size_t) (sa_maxN + 1) * sizeof(double));
  bp_fpos    = (int *)    safe_malloc((size_t) (sa_maxD + 1) * sizeof(int));
  bp_fslot   = (int *)    safe_malloc((size_t) (sa_spos[sa_gpos[G]] + 1) * sizeof(int));
  bp_contrib = (double *) safe_malloc((size_t) (sa_maxD + 1) * sizeof(double));
  bp_cnt     = (int *)    safe_malloc((size_t) n_threads * sa_maxD * sizeof(int));
  bp_touch   = (int *)    safe_malloc((size_t) n_threads * sa_maxD * sizeof(int));
  memset(bp_cnt, 0, (size_t) n_threads * sa_maxD * sizeof(int));

  SEXP sexp_res = PROTECT(allocMatrix(REALSXP, G, SP_COLS));
  double *res = REAL(sexp_res);
  #define RES(g, c) res[(size_t) (c) * G + (g)]

  for (int g = 0; g < G; g++) {

    int    N  = GN(g), Dg = GD(g);
    double Nd = N, S = Dg;
    const int *Y = sa_Y + sa_dpos[g];
    sa_freq(g, Q, kmax);
    double Q1 = Q[1], Q2 = Q[2], var;

    RES(g, 0) = Nd;
    RES(g, 1) = S;

    // Chao2.
    double A = small ? (Nd - 1) / Nd : 1;
    RES(g, 2) = chao2_est(S, Q1, Q2, A, bc, &var);
    RES(g, 3) = sqrt(var);

    // First-order jackknife, and its variance (Smith & van Belle 1984):
    // (N - 1) / N * (sum_s r_s^2 - Q1^2 / N), r_s being the features
    // found only in sample s.
    for (int s = 0; s < N; s++) r[s] = 0;
    for (int t = 0; t < N; t++) {
      int slot = sa_gpos[g] + t;
      for (int b = sa_spos[slot]; b < sa_spos[slot + 1]; b++)
        if (Y[sa_feat[b]] == 1) r[t] += 1;
    }
    double rr = 0;
    for (int s = 0; s < N; s++) rr += r[s] * r[s];
    RES(g, 4) = S + Q1 * (Nd - 1) / Nd;
    var = (rr - Q1 * Q1 / Nd) * (Nd - 1) / Nd;
    RES(g, 5) = (var > 0) ? sqrt(var) : 0;

    // Second-order jackknife.
    RES(g, 6) = S + Q1 * (2 * Nd - 3) / Nd - Q2 * (Nd - 2) * (Nd - 2) / (Nd * (Nd - 1));

    // Bootstrap (Smith & van Belle 1984): S + sum_i q_i, q_i = (1 - Y_i /
    // N)^N, and its variance, sum_i q_i (1 - q_i) + 2 sum_{i < j}
    // [(Z_ij / N)^N - q_i q_j], Z_ij being the samples with neither.
    // Pairs are summed by incidence class, as if no pair met, then
    // corrected for the pairs that share a sample.
    for (int z = 0; z <= N; z++) bp_tab[z] = pow((double) z / Nd, Nd);
    int     K  = GK(g);
    double *kv = sa_kval + sa_kpos[g], *kq = sa_kQ + sa_kpos[g];
    double  bs = 0, bv = 0, cs = 0;
    for (int a = 0; a < K; a++) {
      double qa = pow(1 - kv[a] / Nd, Nd);
      bs += kq[a] * qa;
      bv += kq[a] * qa * (1 - qa);
      for (int b = a; b < K; b++) {
        double qb = pow(1 - kv[b] / Nd, Nd);
        double np = (a == b) ? kq[a] * (kq[a] - 1) / 2 : kq[a] * kq[b];
        int    z  = N - (int) kv[a] - (int) kv[b];
        cs += np * (((z >= 0) ? bp_tab[z] : 0) - qa * qb);
      }
    }

    if (Dg > 1) {
      for (int i = 0; i <= Dg; i++) bp_fpos[i] = 0;
      for (int t = 0; t < N; t++) {
        int slot = sa_gpos[g] + t;
        for (int b = sa_spos[slot]; b < sa_spos[slot + 1]; b++) bp_fpos[sa_feat[b] + 1]++;
      }
      for (int i = 0; i < Dg; i++) bp_fpos[i + 1] += bp_fpos[i];
      int *fl = bp_touch;  // fill pointers (bp_touch is free here)
      for (int i = 0; i < Dg; i++) fl[i] = bp_fpos[i];
      for (int t = 0; t < N; t++) {
        int slot = sa_gpos[g] + t;
        for (int b = sa_spos[slot]; b < sa_spos[slot + 1]; b++) bp_fslot[fl[sa_feat[b]]++] = t;
      }
      bp_g = g;
      run_parallel(boot_pairs_worker, n_threads, Dg);
      for (int i = 0; i < Dg; i++) cs += bp_contrib[i];
      if (user_interrupted()) {
        free_all(); UNPROTECT(1); error("Interrupted."); // # nocov
      }
    }
    var = bv + 2 * cs;
    RES(g, 7) = S + bs;
    RES(g, 8) = (var > 0) ? sqrt(var) : 0;

    // ICE.
    for (int k = 0; k <= kmax; k++) Qc[k] = Q[k];
    RES(g, 9)  = ice_est(S, Qc, cut, Nd, &var, e);
    RES(g, 10) = sqrt(var);

    RES(g, 11) = Q1;
    RES(g, 12) = Q2;
    double U = 0;
    for (int c = 0; c < K; c++) U += kv[c] * kq[c];
    RES(g, 13) = U;
  }
  #undef RES

  free_all();
  UNPROTECT(1);
  return sexp_res;
}




//======================================================
// species_accumulation(method = 'exact' or 'coleman'):
// richness and sd at m = 1 .. N samples, per group.
//======================================================

static int     cl_method;      // 0: exact, 1: coleman
static int     cl_cond;        // exact: conditioned sd
static double *cl_gamma;       // exact, unconditioned: each group's estimate
static int    *cl_rpos;        // Group g's rows: cl_rpos[g] .. cl_rpos[g + 1] - 1
static double *cl_rich, *cl_sd;
static double *cl_A, *cl_v, *cl_y;

static void *closed_worker (void *arg) {
  int     t = ((worker_t *) arg)->i, n = ((worker_t *) arg)->n;
  double *A = cl_A + (size_t) t * sa_maxK, *v = cl_v + (size_t) t * sa_maxK;
  double *y = cl_y + (size_t) t * sa_maxN;
  int     n_rows = cl_rpos[sa_G];
  int     g = 0;

  for (int r = t; r < n_rows; r += n) {

    while (r >= cl_rpos[g + 1]) g++;
    int     N  = GN(g), K = GK(g), m = r - cl_rpos[g] + 1;
    double  Nd = N, md = m, S = GD(g);
    double *kv = sa_kval + sa_kpos[g], *kq = sa_kQ + sa_kpos[g];

    if (cl_method == 1) {
      // Coleman et al. (1982): S(m) = sum_i [1 - (1 - m / N)^Y_i], and
      // sd^2 = sum_i p_i (1 - p_i), p_i = (1 - m / N)^Y_i.
      double base = 1 - md / Nd, s = 0, v2 = 0;
      for (int k = 0; k < K; k++) {
        double p = pow(base, kv[k]);
        s  += kq[k] * (1 - p);
        v2 += kq[k] * p * (1 - p);
      }
      cl_rich[r] = s;
      cl_sd[r]   = sqrt(v2);
      continue;
    }

    // The chance a_k(m) = C(N - k, m) / C(N, m) that a feature in k of
    // the N samples is in none of m of them, drawn without replacement.
    rc_absence(Nd, md, kv, K, A);
    double e = 0;
    for (int k = 0; k < K; k++) e += kq[k] * A[k];
    double rich = S - e;
    cl_rich[r] = rich;

    if (N == 1) { cl_sd[r] = 0; continue; }

    if (!cl_cond) {
      // Unconditional (Colwell et al. 2012): sum_k Q_k (1 - a_k)^2 -
      // S(m)^2 / S_hat. NaN where negative, as vegan.
      double s2 = 0;
      for (int k = 0; k < K; k++) s2 += kq[k] * (1 - A[k]) * (1 - A[k]);
      s2 -= rich * rich / cl_gamma[g];
      cl_sd[r] = sqrt(s2);
      continue;
    }

    // Conditional (vegan's): sum_{i,j} r_ij w_i w_j, w_i = sqrt(p_i (1 -
    // p_i)), p_i = a_{Y_i}(m), r_ij the correlation of features i and j
    // over the samples. With v_i = w_i / sigma_i (sigma_i the sd of
    // feature i's 0/1 incidences, divisor N), that is the variance (divisor
    // N) over the samples of y_s = sum_{i in s} v_i. Features in every
    // sample have p_i = 0 and add nothing.
    for (int k = 0; k < K; k++) {
      double f = kv[k] / Nd;
      v[k] = (kv[k] < Nd && A[k] > 0) ? sqrt(A[k] * (1 - A[k])) / sqrt(f * (1 - f)) : 0;
    }
    const int *fc = sa_fcls + sa_dpos[g];
    double ybar = 0;
    for (int s = 0; s < N; s++) {
      int slot = sa_gpos[g] + s;
      double ys = 0;
      for (int b = sa_spos[slot]; b < sa_spos[slot + 1]; b++) ys += v[fc[sa_feat[b]]];
      y[s]  = ys;
      ybar += ys;
    }
    ybar /= Nd;
    double ss = 0;
    for (int s = 0; s < N; s++) ss += (y[s] - ybar) * (y[s] - ybar);
    cl_sd[r] = sqrt(ss / Nd);
  }
  return NULL;
}


SEXP C_species_closed (SEXP sexp_counts, SEXP sexp_margin, SEXP sexp_grp,
                       SEXP sexp_n_grp, SEXP sexp_method, SEXP sexp_cond,
                       SEXP sexp_gamma, SEXP sexp_n_threads) {

  init_n_ptrs(40);
  int G = asInteger(sexp_n_grp), n_threads = asInteger(sexp_n_threads);
  if (n_threads < 1) n_threads = 1;
  cl_method = asInteger(sexp_method);
  cl_cond   = asLogical(sexp_cond);
  cl_gamma  = REAL(sexp_gamma);

  sa_setup(sexp_counts, sexp_margin, sexp_grp, G);
  if (LENGTH(sexp_gamma) < G) {
    free_all();                                 // # nocov
    error("`gamma` doesn't match the groups."); // # nocov
  }

  cl_rpos = (int *) safe_malloc((size_t) (G + 1) * sizeof(int));
  cl_rpos[0] = 0;
  for (int g = 0; g < G; g++) cl_rpos[g + 1] = cl_rpos[g] + GN(g);
  int n_rows = cl_rpos[G];

  cl_A = (double *) safe_malloc((size_t) n_threads * sa_maxK * sizeof(double));
  cl_v = (double *) safe_malloc((size_t) n_threads * sa_maxK * sizeof(double));
  cl_y = (double *) safe_malloc((size_t) n_threads * sa_maxN * sizeof(double));

  SEXP sexp_rich = PROTECT(allocVector(REALSXP, n_rows));
  SEXP sexp_sd   = PROTECT(allocVector(REALSXP, n_rows));
  cl_rich = REAL(sexp_rich);
  cl_sd   = REAL(sexp_sd);

  // The conditional sd costs a pass over the table per row.
  double work = (cl_method == 0 && cl_cond) ? (double) n_rows * (sa_spos[sa_gpos[G]] + sa_maxN)
                                            : (double) n_rows * sa_maxK;
  run_parallel(closed_worker, threads_for(n_threads, work, 1e5), (work >= 2e5) ? 100 : 1);

  SEXP sexp_result = PROTECT(allocVector(VECSXP, 2));
  SET_VECTOR_ELT(sexp_result, 0, sexp_rich);
  SET_VECTOR_ELT(sexp_result, 1, sexp_sd);

  free_all();
  UNPROTECT(3);
  return sexp_result;
}




//======================================================
// Random orders of the samples (or the given order):
// per order, the richness after each sample (mode 0),
// the incidence pool estimators (mode 1), or the
// abundance ones of the pooled reads (mode 2).
//======================================================

#define SA_BLOCK 8        // Orders per task.
#define SA_BOOT_K 40      // Bootstrap classes summed (see below).

static int      rn_mode, rn_n_perm, rn_first, rn_min, rn_small, rn_bc, rn_cut, rn_n_est;
static perm_source_t *rn_ps;
static int     *rn_tpos;   // Group g's tasks: rn_tpos[g] .. rn_tpos[g + 1] - 1
static int     *rn_rows;   // Each group's rows (sample counts reported)
static double **rn_out;    // Each group's n_perm x (n_est * rows) results
static int     *rn_perm, *rn_stamp, *rn_Yv;
static double  *rn_Q, *rn_X, *rn_e;
static int      rn_kmax, rn_hk;   // Histogram sizes: incidences; abundances (max(cutoff, 2))

static void *random_worker (void *arg) {

  int     t = ((worker_t *) arg)->i, n = ((worker_t *) arg)->n;
  int    *p     = rn_perm  + (size_t) t * sa_maxN;
  int    *stamp = rn_stamp + (size_t) t * sa_maxD;
  int    *Y     = rn_Yv    + (size_t) t * sa_maxD;
  double *X     = rn_X     + (size_t) t * sa_maxD;
  double *Q     = rn_Q     + (size_t) t * (rn_kmax + 1);
  double *e     = rn_e     + (size_t) t * (rn_kmax + 1);
  int     cur   = 0;       // This thread's stamp for the order in hand.
  int     n_tasks = rn_tpos[sa_G];
  int     g = 0;

  for (int task = t; task < n_tasks; task += n) {

    while (task >= rn_tpos[g + 1]) g++;
    int N = GN(g), base = sa_gpos[g];
    int k0 = (task - rn_tpos[g]) * SA_BLOCK, k1 = k0 + SA_BLOCK;
    if (k1 > rn_n_perm) k1 = rn_n_perm;
    double *out = rn_out[g];
    int     np  = rn_n_perm;

    for (int k = k0; k < k1; k++) {

      perm_source_get(rn_ps + g, (rn_first == 0) ? 0 : k + 1, p);
      cur++;
      double S = 0;
      int    row = 0;

      if (rn_mode == 1) for (int y = 0; y <= rn_kmax; y++) Q[y] = 0;
      double rare_sum = 0, rare_nnz = 0;  // mode 2
      if (rn_mode == 2) for (int y = 0; y <= rn_hk; y++) Q[y] = 0;

      for (int m = 1; m <= N; m++) {

        int slot = base + p[m - 1];

        for (int b = sa_spos[slot]; b < sa_spos[slot + 1]; b++) {
          int i = sa_feat[b];
          if (stamp[i] != cur) { stamp[i] = cur; Y[i] = 0; X[i] = 0; }
          if (rn_mode == 0) {
            if (Y[i] == 0) { Y[i] = 1; S++; }
          }
          else if (rn_mode == 1) {
            int y = Y[i];
            if (y == 0) S++;
            else        Q[y]--;
            Y[i] = y + 1;
            Q[y + 1]++;
          }
          else {
            double x0 = X[i], x1 = x0 + sa_val[b];
            if (x0 == 0) S++;
            if (x0 > 0 && x0 <= rn_hk) Q[(int) x0]--;
            if (x1 <= rn_hk)           Q[(int) x1]++;
            if (x0 > 0 && x0 <= rn_cut) { rare_sum -= x0; rare_nnz--; }
            if (x1 <= rn_cut)           { rare_sum += x1; rare_nnz++; }
            X[i] = x1;
          }
        }

        if (rn_mode == 0) { out[k + (size_t) np * (m - 1)] = S; continue; }
        if (m < rn_min) continue;

        double *o  = out + k + (size_t) np * row * rn_n_est;
        double  md = m;
        o[0] = S;

        if (rn_mode == 1) {
          double Q1 = Q[1], Q2 = (m >= 2) ? Q[2] : 0;
          if (m == 1) {
            for (int c = 1; c < rn_n_est; c++) o[(size_t) np * c] = NA_REAL;
          }
          else {
            double A = rn_small ? (md - 1) / md : 1;
            o[(size_t) np * 1] = chao2_est(S, Q1, Q2, A, rn_bc, NULL);
            o[(size_t) np * 2] = S + Q1 * (md - 1) / md;
            o[(size_t) np * 3] = S + Q1 * (2 * md - 3) / md - Q2 * (md - 2) * (md - 2) / (md * (md - 1));
            // Bootstrap: S + sum_k Q_k (1 - k / m)^m. (1 - k / m)^m <= e^-k,
            // so classes above SA_BOOT_K = 40 add less than S e^-41, under
            // a 2e-18 share of the estimate (at least S): they are left out.
            double bs = 0;
            int    kt = (m < SA_BOOT_K) ? m : SA_BOOT_K;
            for (int c = 1; c <= kt; c++) if (Q[c] > 0) bs += Q[c] * pow(1 - c / md, md);
            o[(size_t) np * 4] = S + bs;
            o[(size_t) np * 5] = ice_est(S, Q, rn_cut, md, NULL, e);
          }
        }
        else {
          // Chao1 and ACE of the pooled reads, as chao1() and ace().
          double F1 = Q[1], F2 = Q[2], chao;
          if (!rn_bc && F1 && F2) chao = S + (F1 * F1) / (F2 * 2);
          else                    chao = S + F1 * (F1 - 1) / (2 * (F2 + 1));
          o[(size_t) np * 1] = chao;

          double res = 0;
          for (int c = 1; c <= rn_cut; c++) res += c * (c - 1) * Q[c];
          double pc = (1 - (Q[1] / rare_sum));
          res = res * rare_nnz / (pc * rare_sum * (rare_sum - 1)) - 1;
          if (res < 0) res = 0;
          o[(size_t) np * 2] = (S - rare_nnz) + rare_nnz / pc + res * Q[1] / pc;
        }
        row++;
      }
    }
  }
  return NULL;
}


SEXP C_species_random (SEXP sexp_counts, SEXP sexp_margin, SEXP sexp_grp,
                       SEXP sexp_n_grp, SEXP sexp_perms, SEXP sexp_n_perm,
                       SEXP sexp_seed, SEXP sexp_mode, SEXP sexp_first,
                       SEXP sexp_min, SEXP sexp_small, SEXP sexp_bc,
                       SEXP sexp_cutoff, SEXP sexp_n_threads) {

  init_n_ptrs(40);
  int G = asInteger(sexp_n_grp), n_threads = asInteger(sexp_n_threads);
  if (n_threads < 1) n_threads = 1;
  rn_n_perm = asInteger(sexp_n_perm);
  rn_mode   = asInteger(sexp_mode);
  rn_first  = asInteger(sexp_first);
  rn_min    = asInteger(sexp_min);
  rn_small  = asLogical(sexp_small);
  rn_bc     = asLogical(sexp_bc);
  rn_cut    = asInteger(sexp_cutoff);
  rn_n_est  = (rn_mode == 0) ? 1 : (rn_mode == 1) ? 6 : 3;
  int seed  = asInteger(sexp_seed);

  sa_setup(sexp_counts, sexp_margin, sexp_grp, G);

  if (!isNull(sexp_perms) && (G != 1 || nrows(sexp_perms) != GN(0) || ncols(sexp_perms) != rn_n_perm)) {
    free_all();                                         // # nocov
    error("The permutations don't match the samples."); // # nocov
  }

  rn_ps   = (perm_source_t *) R_alloc((size_t) G + 1, sizeof(perm_source_t));
  rn_tpos = (int *) safe_malloc((size_t) (G + 1) * sizeof(int));
  rn_rows = (int *) safe_malloc((size_t) (G + 1) * sizeof(int));
  rn_out  = (double **) safe_malloc((size_t) (G + 1) * sizeof(double *));

  SEXP sexp_result = PROTECT(allocVector(VECSXP, G));
  int  n_blocks = (rn_n_perm + SA_BLOCK - 1) / SA_BLOCK;
  rn_tpos[0] = 0;
  for (int g = 0; g < G; g++) {
    int N = GN(g);
    perm_source_init(rn_ps + g, N, sexp_perms, R_NilValue, seed);
    rn_rows[g] = (rn_mode == 0) ? N : ((N >= rn_min) ? N - rn_min + 1 : 0);
    SEXP m = allocMatrix(REALSXP, rn_n_perm, rn_n_est * rn_rows[g]);
    SET_VECTOR_ELT(sexp_result, g, m);
    rn_out[g] = REAL(m);
    rn_tpos[g + 1] = rn_tpos[g] + ((N > 0) ? n_blocks : 0);
  }

  rn_hk    = (rn_cut > 2) ? rn_cut : 2;
  rn_kmax  = (sa_maxN > rn_cut) ? sa_maxN : rn_cut;
  if (rn_kmax < 2) rn_kmax = 2;
  rn_perm  = (int *)    safe_malloc((size_t) n_threads * sa_maxN * sizeof(int));
  rn_stamp = (int *)    safe_malloc((size_t) n_threads * sa_maxD * sizeof(int));
  rn_Yv    = (int *)    safe_malloc((size_t) n_threads * sa_maxD * sizeof(int));
  rn_X     = (double *) safe_malloc((size_t) n_threads * sa_maxD * sizeof(double));
  rn_Q     = (double *) safe_malloc((size_t) n_threads * (rn_kmax + 1) * sizeof(double));
  rn_e     = (double *) safe_malloc((size_t) n_threads * (rn_kmax + 1) * sizeof(double));
  memset(rn_stamp, 0, (size_t) n_threads * sa_maxD * sizeof(int));

  double work = (double) rn_n_perm * (sa_spos[sa_gpos[G]] + sa_gpos[G] * (rn_mode == 1 ? 50.0 : 1.0));
  run_parallel(random_worker, threads_for(n_threads, work, 1e5), (rn_tpos[G] > 1) ? 100 : 1);

  free_all();
  UNPROTECT(1);
  return sexp_result;
}




//======================================================
// Each column's mean, sd (divisor n - 1) and quantiles
// at probs[0] and probs[1] (R's type 7), as a 4-row
// matrix. NaN in a column gives NaN mean and sd, and NA
// quantiles.
//======================================================

static const double *sm_x;
static double       *sm_out, *sm_buf;
static int           sm_n, sm_c;
static double        sm_p[2];

static int cmp_dbl (const void *a, const void *b) {
  double x = *(const double *) a, y = *(const double *) b;
  return (x > y) - (x < y);
}

static void *summary_worker (void *arg) {
  int     t = ((worker_t *) arg)->i, n = ((worker_t *) arg)->n;
  double *buf = sm_buf + (size_t) t * sm_n;
  for (int c = t; c < sm_c; c += n) {
    const double *x = sm_x + (size_t) c * sm_n;
    double *o = sm_out + (size_t) c * 4;
    int bad = 0;
    double s = 0;
    for (int i = 0; i < sm_n; i++) { if (ISNAN(x[i])) bad = 1; s += x[i]; }
    if (bad) { o[0] = o[1] = R_NaN; o[2] = o[3] = NA_REAL; continue; }
    double mu = s / sm_n, ss = 0;
    for (int i = 0; i < sm_n; i++) ss += (x[i] - mu) * (x[i] - mu);
    o[0] = mu;
    o[1] = (sm_n > 1) ? sqrt(ss / (sm_n - 1)) : NA_REAL;
    memcpy(buf, x, (size_t) sm_n * sizeof(double));
    qsort(buf, (size_t) sm_n, sizeof(double), cmp_dbl);
    for (int j = 0; j < 2; j++) {
      double index = 1 + (sm_n - 1) * sm_p[j];
      double lo = floor(index), hi = ceil(index);
      double qs = buf[(int) lo - 1], xh = buf[(int) hi - 1];
      if (index > lo && xh != qs) {
        double h = index - lo;
        qs = (1 - h) * qs + h * xh;
      }
      o[2 + j] = qs;
    }
  }
  return NULL;
}

SEXP C_species_summary (SEXP sexp_x, SEXP sexp_probs, SEXP sexp_n_threads) {
  init_n_ptrs(5);
  int n_threads = asInteger(sexp_n_threads);
  if (n_threads < 1) n_threads = 1;
  sm_n = nrows(sexp_x);
  sm_c = ncols(sexp_x);
  sm_x = REAL(sexp_x);
  sm_p[0] = REAL(sexp_probs)[0];
  sm_p[1] = REAL(sexp_probs)[1];
  SEXP res = PROTECT(allocMatrix(REALSXP, 4, sm_c));
  sm_out = REAL(res);
  if (sm_n > 0 && sm_c > 0) {
    sm_buf = (double *) safe_malloc((size_t) n_threads * sm_n * sizeof(double));
    double work = (double) sm_c * sm_n * 10;
    run_parallel(summary_worker, threads_for(n_threads, work, 1e5), (sm_c >= 100) ? 100 : 1);
  }
  free_all();
  UNPROTECT(1);
  return res;
}




//======================================================
// Each group's pooled reads per feature: a G x D matrix
// (D the table's features), for the rarefaction method.
//======================================================

SEXP C_species_pooled (SEXP sexp_counts, SEXP sexp_margin, SEXP sexp_grp,
                       SEXP sexp_n_grp) {
  init_n_ptrs(10);
  int G = asInteger(sexp_n_grp);
  ecomatrix_t *em = new_ecomatrix(sexp_counts, sexp_margin);
  int n = em->n_samples, D = em->n_otus;
  const int *grp = INTEGER(sexp_grp);
  SEXP res = PROTECT(allocMatrix(REALSXP, G, D));
  double *x = REAL(res);
  memset(x, 0, (size_t) G * D * sizeof(double));
  for (int s = 0; s < n; s++) {
    if (grp[s] < 0) continue;
    for (int i = em->pos_vec[s]; i < em->pos_vec[s + 1]; i++)
      if (em->val_vec[i] > 0) x[(size_t) em->otu_vec[i] * G + grp[s]] += em->val_vec[i];
  }
  free_all();
  UNPROTECT(1);
  return res;
}
