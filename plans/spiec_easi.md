# `spiec_easi_mb()`, `spiec_easi_glasso()`: sparse inverse-covariance networks (SPIEC-EASI)

**Priority:** 65. **Tier:** clean room for the SPIEC-EASI pipeline and StARS.
SpiecEasi is GPL (≥ 3; also on Bioconductor 2.0.0) and output-only, and so
are its back ends huge (GPL-2) and pulsar (GPL ≥ 3), checked on CRAN on
2026-11-20. The solvers are a **port** from scikit-learn 1.9.1 (BSD-3, verified
2026-11-20 from its `COPYING`): `_graphical_lasso()` in
`sklearn/covariance/_graph_lasso.py`, and `enet_coordinate_descent_gram()`
in `sklearn/linear_model/_cd_fast.pyx`. Read [README.md](README.md), then
[sparcc.md](sparcc.md) (output structure) and
[assoc_network.md](assoc_network.md).


## What it is

SPIEC-EASI (Kurtz et al. 2015) clr-transforms the counts, then estimates
a **sparse conditional-dependence graph**: two taxa are linked if they are
associated *given all the others*. That removes the indirect correlations a
correlation network shows. The penalty is chosen by StARS stability
selection. It has 2,019 citations, 1,335 of them in 2022–26, and 627
microbiome full-text mentions (OpenAlex/Europe PMC, 2026-11-19). In its own
simulations S-E(MB) "beat SparCC and CCREPE ... under almost all tested
benchmark scenarios". A 2025 preprint finds SparCC more robust on realistic
data. Note both in the docs.


## Names

The paper defines two named variants, "S-E(MB)" and "S-E(glasso)", which are
different estimators (per-node lasso regressions vs a penalised likelihood).
So there is **one function each** (README rule), not SpiecEasi's
`method = "mb" / "glasso"`:

- `spiec_easi_mb()`: Meinshausen–Bühlmann neighbourhood selection;
- `spiec_easi_glasso()`: graphical lasso.

`spiec_easi` is SpiecEasi's `spiec.easi()` in snake_case (rule 5). The base
name is the method's (rule 1), and the variant is a suffix (rule 2), so the
family sorts together. SpiecEasi's other modes (`"slr"`, Ising/Poisson
models) are not planned. No registry alias starts with `spi` (checked
2026-11-20). Both join `feature_assoc()` (assoc_network.md) if it is
accepted. Their arguments avoid `method` and any prefix of `method` /
`counts`.


## Design

### Signatures

```r
spiec_easi_mb(counts, margin = 1L, pseudocount = 1, rule = 'or',
              n_lambdas = 20L, lambda_min_ratio = 1e-3, lambda = NULL,
              n_subsamples = 20L, subsample_size = NULL,
              max_instability = 0.05, max_iters = 100L, tol = 1e-4,
              clust = NULL, seed = 0L, cpus = n_cpus())

spiec_easi_glasso(counts, margin = 1L, pseudocount = 1,
                  n_lambdas = 20L, lambda_min_ratio = 1e-3, lambda = NULL,
                  n_subsamples = 20L, subsample_size = NULL,
                  max_instability = 0.05, max_iters = 100L, tol = 1e-4,
                  clust = NULL, seed = 0L, cpus = n_cpus())
```

- `pseudocount = 1`: the paper adds "a unit pseudo count to the original
  count data". It is part of the method, so it is the default. This is an
  exception to the shared `NULL` rule, as `dirmult_ttest()`'s prior is;
  document it.
- `n_lambdas`, `lambda_min_ratio`, `lambda`: the glossary names (as in
  `coda_lasso()`). The defaults are SpiecEasi's `nlambda = 20`,
  `lambda.min.ratio = 1e-3`. **Unverified:** read `?SpiecEasi::spiec.easi`
  and take the path itself from `se$lambda` in the fixtures.
- `n_subsamples` (StARS `rep.num`, said to default to 20) and
  `subsample_size` (`NULL`: ⌊10√n⌋ when n > 144, else ⌊0.8 n⌋, pulsar's
  documented rule; the paper says "80% in the standard setting").
  **Unverified**; confirm from SpiecEasi/pulsar docs.
- `max_instability`: StARS's β = 0.05 (a cap, hence the `max_` rule).
- `rule` (MB only): `'or'` / `'and'` combine the two neighbourhoods. Every
  reference treats this as an option (huge `sym`, SpiecEasi), so it stays an
  argument. The default follows SpiecEasi (said to be `'or'`; **unverified**).
- `max_iters`, `tol`: the solver's (sklearn's `max_iter = 100`,
  `tol = 1e-4`).

### Pipeline (Kurtz et al. 2015, Methods)

1. \eqn{Z = \mathrm{clr}(x + \text{pseudocount})}, per sample (eq. 1). Then
   each feature is standardised over samples. The paper's eq. 5 uses the
   covariance \eqn{\hat\Gamma}. huge, which SpiecEasi calls, is believed to
   work on the **correlation** matrix. **Unverified**: decide from the
   fixtures (do `se$est$path` estimates match a fit on `cor(Z)` or on
   `cov(Z)`?) and document.
2. **λ path:** \eqn{\lambda_\max = \max_{i\ne j}|S_{ij}|} (sklearn's
   `alpha_max()`, the point above which all edges vanish), then
   `n_lambdas` values log-spaced down to `lambda_min_ratio · λmax`.
   **Check the spacing against `se$lambda`.**
3. **Estimator per λ, warm-started down the path:**
   - **glasso:** port sklearn's `_graphical_lasso(mode = "cd")`: block
     coordinate descent over columns; each column is a lasso on the Gram
     matrix (`enet_coordinate_descent_gram`, `beta = 0`); the dual-gap stop
     (`_dual_gap()`); the 0.95 shrink of the starting off-diagonals. sklearn
     **doesn't penalise the diagonal**. Friedman et al. (2008) do (start with
     \eqn{W = S + \lambda I}), and so does R's glasso by default. Keep an
     internal `penalize_diagonal` switch, set it to whatever matches
     SpiecEasi's fixtures, and say which in the docs. The weights are partial
     correlations \eqn{-\Theta_{ij}/\sqrt{\Theta_{ii}\Theta_{jj}}}.
   - **MB:** for each node, a lasso of \eqn{Z_i} on \eqn{Z_{\neg i}}, using the
     same coordinate-descent kernel on the Gram matrix \eqn{S}. Eq. 3 writes
     \eqn{\tfrac1n\|\cdot\|^2 + \lambda\|\beta\|_1}; huge/glmnet use
     \eqn{\tfrac1{2n}}. The λ scale must match the fixtures' path, so take
     the factor from them. Edges come from `rule`. Weights follow the paper:
     an AND edge gets the average of \eqn{\beta_{ij}} and \eqn{\beta_{ji}};
     an OR-only edge gets its single non-zero β. Clip to [−1, 1] and warn
     if any value falls outside.
4. **StARS** (Liu, Roeder & Wasserman 2010), from the paper:
   - `n_subsamples` subsamples of `subsample_size` samples, without
     replacement. Draw them with PCG, one stream per subsample.
   - Fit the whole path on each, recomputing the clr's standardisation on
     the subsample (check against the fixtures).
   - \eqn{\hat\theta_{ij}(\lambda)} is the edge's frequency;
     \eqn{D(\lambda) = \binom{p}{2}^{-1}\sum_{i<j} 2\hat\theta(1-\hat\theta)}.
   - Monotonise from the largest λ: \eqn{\bar D(\lambda_k) = \max_{l\le k}
     D(\lambda_l)}. Select the **smallest λ with \eqn{\bar D \le}
     `max_instability`**.
   - The result is the full-data fit at that λ. The subsample frequencies at
     that λ are reported as edge stability. The paper uses them to rank edges.
   - If even the largest λ exceeds the cap, take the largest and warn. If
     the selection is the smallest λ on the path, warn that the path may be
     too short (lower `lambda_min_ratio`), as SpiecEasi does.

### Threads, determinism, memory

- One task per subsample (plus one for the full data). Each runs its whole
  path sequentially with warm starts, so it is independent of `cpus`. Sum
  edge counts per λ in subsample order after the join.
- The glasso keeps D × D dense matrices, about 3 D² doubles per thread
  (D = 1,000: 24 MB per thread). Cap the thread count by memory, and give
  the cost in the docs. MB needs only the Gram matrix (shared, read-only)
  plus O(D) per node.
- Every sum runs in fixed order. sklearn's coordinate descent runs in
  cyclic order (`random = False`); keep it.

### Result (feature-correlation structure from sparcc.md)

An `ecodive_dist` over features, a **similarity**: partial correlations
(glasso) or symmetrised β (MB), 0 for non-edges. Attributes:

- `method = "spiec_easi_mb"` / `"spiec_easi_glasso"`;
- `n_samples`;
- `lambda_selected`: the chosen λ, and `max_instability`, the cap that
  qualifies it;
- `stability`: parallel packed edge frequencies at the selected λ (in the
  internal `DIST_PARALLEL`, so `dist_reorder()` reorders it; see
  sparcc.md);
- `lambda`: the path;
- `instability`: \eqn{\bar D} per λ.

The `FEATURE_ASSOCS` registry rows (see assoc_network.md) mark both as
similarities over features with `sparse = TRUE`, telling
`assoc_network(threshold = NULL)` to take non-zero entries as edges.

There are no p-values: SPIEC-EASI gives none. A `plot()` of the λ path
against instability would be a small extra (`plot.ecodive_dist` stays the
heatmap); leave it for later.


## Reference implementations

- **Port:** scikit-learn 1.9.1, as above. It needs the BSD-3 text in the C
  file's header and a new `Files:` stanza in `inst/COPYRIGHTS`. scikit-learn
  is already in `Authors@R`; extend its comment ("graphical lasso,
  coordinate descent"). Fixture generator
  `data-raw/expected/spiec_easi.py`: `sklearn.covariance.graphical_lasso(S,
  alpha)` on fixed S at several α. Match precision and covariance at 1e-10
  with `penalize_diagonal = FALSE`. Use `sklearn.linear_model.Lasso`
  (`fit_intercept = False`, on the standardised Z) for the MB node
  regressions.
- **Output-only:** SpiecEasi (`spiec.easi(X, method = "mb" / "glasso",
  nlambda, lambda.min.ratio, pulsar.params = list(rep.num, seed))`), in
  `data-raw/expected/spiec_easi.r`. Save:
  - the λ path (match at 1e-12);
  - the full-data estimates at each λ (`se$est$path`, `getOptBeta`,
    `getOptiCov`): edges identical, values at 1e-6, since the solvers'
    tolerances differ;
  - StARS's `summary` and selected index.

  StARS subsamples come from R's RNG, so for exact selection checks an
  internal `spiec_easi_details()` takes a subsample index matrix. The
  generator records pulsar's subsample indices if its outputs expose them
  (**unverified**); otherwise it recomputes the StARS rule in base R on
  indices it draws itself, using the huge path on each subsample.


## Plotting

Follows [README.md](README.md) § "Result attributes and plots".

- Title: `dist_result()` sets `display$title` automatically, e.g.
  "SPIEC-EASI (neighbourhood selection)" or "SPIEC-EASI (graphical
  lasso)".
- The default plot is the `plot.ecodive_dist()` heatmap of the selected
  network's weights (similarity scale, feature labels, from the registry).
- The StARS path is stored as results (`lambda`, `instability`,
  `lambda_selected`, `max_instability`), so a `plot(type = 'stability')`
  can show the selection and the cap.

## Tests

- glasso and lasso kernels against the sklearn fixtures (1e-10).
- The KKT conditions hold at every λ (subgradient check, 1e-8).
- At λ ≥ λmax the graph is empty; on a tiny problem with λ = 0 and n > D,
  glasso gives `solve(S)`.
- StARS rule on hand-made \eqn{D(\lambda)} sequences (monotonisation, cap
  never reached, selection at the end of the path).
- SpiecEasi fixtures as above, on two tables (D = 20, n = 100; D = 60,
  n = 40, so p > n).
- `identical()` for `cpus` 1, 2 and 4; the same `seed` gives the same
  result.
- Errors and edge cases: D < 3; n < 4; a constant feature (zero variance
  after clr: drop it with a warning, or error; decide and test);
  `subsample_size` ≥ n.
- Smoke-test lines.


## Docs

- One Rd page for both functions (`@rdname`), explaining conditional
  dependence vs correlation, MB vs glasso, StARS, and the edge stability.
- Note the cost (n_subsamples × path).
- "Differences from SpiecEasi": PCG subsamples; sklearn's solver; the
  diagonal-penalty choice; the defaults.
- "Same names": none (SpiecEasi's is `spiec.easi()`).
- NEWS. Add `n_subsamples`, `subsample_size`, `max_instability` and `rule`
  to parameter_names.md.


## References

- Kurtz, Z. D., Müller, C. L., Miraldi, E. R., Littman, D. R., Blaser, M. J.,
  & Bonneau, R. A. (2015). Sparse and compositionally robust inference of
  microbial ecological networks. *PLoS Computational Biology*, 11,
  e1004226. doi:10.1371/journal.pcbi.1004226
- Meinshausen, N., & Bühlmann, P. (2006). High-dimensional graphs and
  variable selection with the Lasso. *Annals of Statistics*, 34,
  1436–1462. doi:10.1214/009053606000000281
- Friedman, J., Hastie, T., & Tibshirani, R. (2008). Sparse inverse
  covariance estimation with the graphical lasso. *Biostatistics*, 9,
  432–441. doi:10.1093/biostatistics/kxm045
- Liu, H., Roeder, K., & Wasserman, L. (2010). Stability approach to
  regularization selection (StARS) for high dimensional graphical models.
  *NeurIPS 23*. arXiv:1006.3316 (no DOI)
- Pedregosa, F., et al. (2011). Scikit-learn: machine learning in Python.
  *JMLR*, 12, 2825–2830 (no DOI).


## Decisions made while implementing (item 65, 2026-11-28)

Asked of the user at the start:

- **Zero-variance features** (all clr values equal): kept as **isolated
  nodes** (no edges, same labels as the input, so networks of two groups
  line up), with a warning naming them. In a subsample they are isolated
  silently. Detected as a range within 64 ulps of the largest |clr value|.
- **MB weights: match SpiecEasi.** Its `symBeta(mode = "ave")` is
  \eqn{(B + B^\top)/2}, so an OR-only edge gets **half** its single β, not
  the plan's "single non-zero β". With `rule = 'and'`, the weights are
  masked to the AND edges (SpiecEasi's `symBeta(getOptBeta())` keeps the
  OR-only entries; the fixtures mask them with `getRefit()`).
- **`plot(type = 'stability')` now:** added to `plot.ecodive_dist()` as
  `type = c('heatmap', 'stability')`, reading only the result's
  attributes (`lambda`, `instability`, `lambda_selected`,
  `max_instability`); an error for a `dist` without them.

Settled from SpiecEasi's outputs (black box; see the exposure record):

- **The pipeline:** \eqn{\mathrm{clr}(x + 1)} per sample (SpiecEasi's
  `est$data` equals it exactly), then the **correlation** matrix
  (`cor()`); the λ path is `exp(seq(log(λmax), log(ratio · λmax),
  length.out = n))` with λmax the largest off-diagonal |correlation|
  (matches to 1e-15).
- **huge's graphical lasso penalizes the diagonal** (its covariance's
  diagonal is 1 + λ), so `pen_diag = TRUE` in the pipeline; the internal
  switch stays for the scikit-learn fixtures (`FALSE`). The dual gap then
  counts the diagonal in the l1 norm.
- **MB's λ** is on the \eqn{\frac{1}{2n}} scale on the standardized data
  (the lasso on the Gram matrix \eqn{S}, with \eqn{\|y\|^2 = S_{ii} = 1});
  huge's `beta[[k]]` has node i's regression in **column** i.
- **StARS:** pulsar's `summary` is \eqn{\sum_{i \ne j} 2\theta(1-\theta) /
  \binom{D}{2}}, **twice** Liu et al.'s D (both triangles), already
  monotonized; `opt.ind` is the largest index with summary ≤ `thresh`.
  ecodive uses pulsar's scale, so `max_instability = 0.05` means what
  SpiecEasi's `thresh = 0.05` means; documented. Computed from the exact
  integer sum \eqn{\sum c (B - c)}, the same double in C and R.
- **Subsample size:** `floor(n * ratio)`, ratio 0.8 for n ≤ 144 and
  \eqn{10\sqrt n / n} above (pulsar's default; SpiecEasi doesn't pass
  `subsample.ratio`, although its `pulsar.params` page says 0.8): observed
  29, 79, 115, 120, 122, 141, 316 for n = 37, 99, 144, 145, 150, 200, 1000.
- **Edges at λmax:** huge reports the pair at exactly λmax with a weight
  of ~1e-16; ecodive's soft threshold gives an exact 0. The tests skip
  λ1 for the full-data edges.

Made while implementing:

- **Registry:** both join `FEATURE_ASSOCS` (the plan) as similarities,
  range [-1, 1], `fisher_z = FALSE`, `sparse = TRUE`. Aliases `semb`,
  `meinshausenbuhlmann`, `neighbourhoodselection`, `neighborhoodselection`
  (MB) and `seglasso`, `glasso`, `graphicallasso` (glasso), checked against
  every registry (test-assoc_network.r, also for the prefixes `spi`,
  `semb`, `glasso`, `graphical`, `neighbo`, `meinshausen`); `spiec_easi`
  alone matches both and is an error.
- **`tol` defaults to 1e-6**, not scikit-learn's 1e-4: at 1e-4 the glasso
  weights were 4.5e-4 from SpiecEasi's and MB's top-of-path edge counts
  drifted (d60: 3, 4, 22 pairs at λ1–3, against 1, 0, 1), for ~10% more
  time.
- **The glasso's column lassos stop at `tol / 100`** (`SE_ENET_TOL` in
  src/spiec_easi.c). With scikit-learn's equal tolerances a warm-started
  column often returns without moving and the outer gap drifts or cycles
  (scikit-learn's own `graphical_lasso(S, 0.3)` on the d20 fixture runs all
  100 iterations, its gap growing from -1.6e-4 to beyond -3.7e-4); a
  hundredth converged everywhere tried, in fewer sweeps. `C_se_glasso`
  takes `enet_tol` separately so the scikit-learn fixtures compare
  iteration for iteration. Friedman's update of \eqn{\Theta_{ii}} from the
  updated column was tried and was worse; scikit-learn's is kept.
- **Glasso failure:** scikit-learn's rule exactly: fail when the precision
  is not finite, or, after the first sweep without convergence, its
  determinant is not positive (`fast_logdet` = -Inf makes the cost
  non-finite); the cost itself isn't computed, only the sign of det(P) (LU
  with partial pivoting). An earlier, stricter check (any
  \eqn{\Theta_{ii} \le 0} during a sweep) was dropped: those are transient
  and recover. The clr correlation matrix is always singular, so failures
  happen near λ = 0 (d60: from λ14); a subsample's path stops there, StARS
  selects among the λs before the first failure, with a warning if the
  selection lands at the cut, and λ = 0 on a singular S is an error.
- **StARS stops early, exactly.** \eqn{\bar D} never decreases, so no λ after
  the first one above the cap can be selected. The subsamples are fitted
  by rounds (one λ each, in parallel, each keeping its warm start and
  correlation matrix between rounds: 2D² doubles, or D² with the
  correlations recomputed) and StARS stops after that λ; `instability` is
  `NA` after it. The badly conditioned end of the path took >99% of the
  time (200 × 150: 0.14 s to the cut, 51 s for the whole glasso path on 4
  threads). When the states would need more than 2 GB, each subsample's
  whole path runs on one thread instead and the same cut is applied, with
  identical results (tested with `state_bytes`). `spiec_easi_details()`
  fits the whole path, for the fixtures.
- **Non-convergence** is warned about only for fits at or above the
  selected λ; below it, the near-unpenalized fits on the collinear clr are
  slow by nature and don't shape the result.
- **Weights beyond ±1** (MB's coefficients of collinear features, or a
  non-converged glasso) are **kept, with a warning**, not clipped (the plan
  said clip): as `sparcc()` does, and SpiecEasi returns them unclipped.
- **`assoc_pairs()`:** `threshold` now defaults to `NULL`, the same rule as
  `assoc_network()` (factored out as `assoc_threshold()`): a sparse
  method's non-zero entries, a method's own `threshold` attribute, else 0.3
  (unchanged for sparcc and rho_p). A SPIEC-EASI result's pairs get a
  `stability` column; the header says `|r| > 0` for the strict cutoff.
- **Starting precision:** the Cholesky inverse of the shrunk starting
  covariance (positive definite) instead of scikit-learn's `pinvh()`;
  sums are plain loops in index order. Results match scikit-learn to
  3e-15 relative (5e-14 at tol 1e-10), and 1.4e-8 for the one fixture where
  scikit-learn itself doesn't converge (100 cycling iterations).
- **Threads:** one task per subsample per round, edge counts added with
  integer atomics (exact in any order). Threads are capped so that their
  scratch (~4 D² + m D doubles each) stays under 2 GB.
- **Arguments:** at least 3 features and 4 samples; `n_subsamples ≥ 2`;
  `2 ≤ subsample_size < n`; `lambda` decreasing and non-negative;
  `0 < max_instability ≤ 1`; `pseudocount` through the shared log-ratio
  rule (positive; `NULL` = half the smallest non-zero value, with a
  warning).
- **References: run, output only.** SpiecEasi 1.1.2 (the jsDelivr
  mirror's tag `1.1.1` of github.com/zdk123/SpiecEasi, whose `DESCRIPTION`
  says 1.1.2; Bioconductor 3.18 has no SpiecEasi, and the current master,
  1.99.0, needs R ≥ 4.5 and phyloseq), built against RcppArmadillo with
  `CXX11STD = -std=gnu++14` in a user Makevars; huge 2.0.1, pulsar 0.3.14,
  glmnet 5.2, VGAM 1.1-14 from CRAN; scikit-learn 1.9.1 in a virtualenv. **Exposure record:** no source file of SpiecEasi, huge or
  pulsar was opened. Read: SpiecEasi's `DESCRIPTION` (tag 1.1.1 and master),
  its Rd pages for `spiec.easi`, `pulsar.params`, `sparseiCov`, `symBeta`,
  `getOptInd`, `neighborhood.net`, `clr` and `norm_pseudo`, pulsar's for
  `pulsar`, `getLamPath` and `getMaxCov` (all via `tools::Rd2txt`), the
  file listing, `str()` of the returned objects, and the outputs.
  pulsar's subsamples were recorded by passing it a wrapper of SpiecEasi's
  exported `sparseiCov()` as `fun` (the arguments `spiec.easi()` shows in
  `se$select$call`), and checked by an identical StARS summary.
  scikit-learn's `_graph_lasso.py` and `_cd_fast.pyx` (BSD-3) were read
  and ported.
- **Fixtures:** `data-raw/expected/spiec_easi_refs.r` (tables d20: 100 × 20
  and d60: 40 × 60; five SpiecEasi runs: glasso and MB on both, MB 'and' on
  d20; SpiecEasi's timings), `data-raw/expected/spiec_easi.py`
  (scikit-learn's `graphical_lasso()` at 3 α × 2 tolerances on d20 and one
  on the singular 45-feature corner of d60; `Lasso` node-wise on d20 at 3
  α), folded by `data-raw/expected/spiec_easi.r` into
  `tests/tinytests/expected/spiec_easi.rds` (165 kB).


## Outcome (from the implementing session's final report)

**Item 65, done 2026-11-28.** Commit `32506b5` (work), then this tick.

- Tests: 40,583 at home and 561 in CRAN mode before the merge with item 48
  (baseline 39,354 and 547); `R CMD check --no-manual --ignore-vignettes`
  OK but for the existing installed-size NOTE.
- scikit-learn 1.9.1: `graphical_lasso()` iteration for iteration, 3e-15
  relative (5e-14 at tol 1e-10; 1.4e-8 where scikit-learn itself cycles
  for 100 iterations); `Lasso` node-wise 1e-13.
- SpiecEasi 1.1.2 (huge 2.0.1, pulsar 0.3.14), given pulsar's recorded
  subsamples, 5 runs (d20 glasso/MB/MB-and, d60 glasso/MB): λ path 3e-16
  relative; the same selected λ in all 5; StARS edge counts equal but for
  ≤ 4 pair-λ cells per run (one subsample each, at huge's tolerance) where
  the problem is well posed; full-data edges identical along the path
  (but for huge's 1e-16 edge at λmax); selected weights within 6.1e-6
  (glasso 1.8e-8). With p > n, MB's edge counts differ from huge's below
  λ8, where the lasso solution is not unique.
- Speed, one core, against `spiec.easi()` (StARS / bounded StARS):
  100 × 20: MB 0.004 s (SpiecEasi 1.18 / 0.75 s), glasso 0.003 s (0.51 /
  0.55 s); 40 × 60: MB 0.005 s (2.7 / 1.1 s), glasso 0.017 s (71 / 10.7 s);
  200 × 150: MB 0.10 s (75 / 13.6 s), glasso 0.45 s (166 / 20.4 s). Most
  of it is the exact early stop; along the whole path the solvers run at
  1 to 7 times SpiecEasi's speed. Identical results for `cpus` 1, 2, 3, 4,
  sparse and dense input, and both StARS modes.
