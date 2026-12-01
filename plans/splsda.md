# `splsda()`: sparse PLS discriminant analysis

**Priority:** 85. **Tier:** clean room. Write it from Lê Cao, Boitard &
Besse (2011). mixOmics `splsda()` (GPL) is output-only. **Build after
`plsda()`** ([plsda_oplsda.md](plsda_oplsda.md)), whose NIPALS core this
extends. Read [README.md](README.md) first.

Following the one-function-per-method rule, it is its own function, not a
`sparse = TRUE` argument of `plsda()`.


## What it is

Sparse PLS-DA adds an L1 (soft-threshold) penalty to the PLS-DA loading
vectors. Each component then uses only a chosen number of features
(`keepX`), which selects discriminating taxa at the same time as it
ordinates. It's popular with mixOmics users in microbiome work.


## Design

- **Signature:** `splsda(counts, groups, data = NULL, n_features = 10L, margin = 1L, norm = 'none', pseudocount = NULL, scale = TRUE, n_axes = 2L, max_iters = 500L, tol = 1e-6, cpus = n_cpus())`.
  - `n_features` is the exact number of features kept per component: one
    integer, or one per component (mixOmics' `keepX`).
  - Tuning `n_features` by cross-validation is out of scope for v1.
- **Result:** as `plsda()`, with columns `sPLSDA1..` and attribute
  `selected` (each component's chosen features).
- **Wrapper:** joins `COUNT_ORDS`, with aliases `splsda` and
  `sparseplsda`. Check `splsda` against `plsda` — no prefix clash, since
  `s` comes first.
- **Masking:** `mixOmics::splsda`.


## Reference implementations

- **No suitable permissive implementation.** `sparse-pls` 0.1.3 (Python,
  MIT) is L1 *regression*, has no discriminant form, and cites no paper.
- **Write from Lê Cao et al. (2011),** and Lê Cao et al. (2008) for sPLS.
  - Within each NIPALS iteration, soft-threshold the X weight vector so
    that `n_features` features stay non-zero.
  - Deflate as PLS-DA does: mixOmics uses "regression" deflation of X for
    DA. Confirm this from the paper and mixOmics' documented behaviour.
- **Output-only fixtures (GPL):** mixOmics 6.36 `splsda(X, Y, ncomp,
  keepX)`, with `$variates$X`, `$loadings$X`, `selectVar()` and
  `$prop_expl_var`. Also sgPLS (GPL), optionally.


## Plotting

Follows [README.md](README.md) § "Result attributes and plots".

- The title comes from `ord_result()` automatically. Count tables have
  no title, so it is the method's name: "Sparse PLS-DA". The existing
  `plot.ecodive_ord()` uses it.
- A loadings plot type reads `selected` (each component's chosen
  features), already a result attribute.
- Test: `display$title` for one call.

## Tests

- With `n_features` equal to all features, `splsda()` equals `plsda()`.
- Selected features and loadings match mixOmics at 1e-8 (sign-matched),
  using the same scaling.
- Ties at the soft-threshold boundary are broken deterministically.
- Results are identical for any `cpus`; a smoke-test line.


## Docs

An Rd page next to `plsda()`, and NEWS.


## References

- Lê Cao, K.-A., Boitard, S., & Besse, P. (2011). Sparse PLS discriminant
  analysis: biologically relevant feature selection and graphical displays
  for multiclass problems. *BMC Bioinformatics*, 12, 253.
- Lê Cao, K.-A., Rossouw, D., Robert-Granié, C., & Besse, P. (2008). A
  sparse PLS for variable selection when integrating omics data.
  *Statistical Applications in Genetics and Molecular Biology*, 7(1), 35.


## Decisions made while implementing

Item 85. Clean room: written from Lê Cao et al. (2008, 2011), Rohart et
al. (2017) and its S1 Text, and mixOmics' Rd pages; mixOmics 6.26.0 (GPL)
was only run, for its outputs. Its source was never read.

Asked of the user at the start (2026-11-30), and answered:

1. **Tuning is a separate `splsda_tune()`** (as mixOmics' `tune.splsda()`),
   though the plan put tuning out of scope for v1: the brief asked for
   `perf()` / `tune.splsda()` error rates, and item 95 reuses it.
   `splsda()` stays a plain fit.
2. **A public `predict()` method**, `predict.ecodive_splsda()`, with a new
   class: `splsda()` results are `c('ecodive_splsda', 'ecodive_ord',
   'matrix', 'array')`.
3. **All three prediction distances**: `'max'`, `'centroids'`,
   `'mahalanobis'` (mixOmics' `max.dist`, `centroids.dist`,
   `mahalanobis.dist`).
4. **`splsda_tune()` chooses `n_axes`** by mixOmics' t-test rule (with 3 or
   more repeats; `NA` otherwise).

Made while implementing:

5. **Algorithm, read from mixOmics' outputs and matched exactly** (same
   iteration counts): start from the top singular vectors (u, v) of
   M = X_aᵀY_a (`pls_weights()`), then repeat u ← S(Mv)/|S(Mv)|,
   v ← Mᵀu/|Mᵀu|, stopping when |u_new − u|² < `tol`. Deflation is
   `plsda()`'s regression mode (X and Y on the X scores).
6. **The threshold and ties:** features whose |(Mv)_j| is at least the
   keep-th largest are kept, and λ is the largest |(Mv)_j| among those
   dropped (soft-thresholding). This is mixOmics' behaviour, checked on a
   duplicated column: it keeps every feature tied at the keep-th value, so
   a component can keep more than `n_features` (documented). It is not
   diablo.md's suggested "exactly keep, ties by index". mixOmics orders
   `selectVar()`'s ties differently; ours are in feature order, and the
   tests compare tied features as sets.
7. **`max_iters = 500`, `tol = 1e-6`.** mixOmics' `max.iter = m` runs up to
   m + 1 iterations, so `max_iters = m + 1` reproduces an unconverged
   mixOmics fit exactly (tested with `max_iters = 3`). Non-convergence warns
   ("component(s) … did not converge in … iterations"), as mixOmics does.
   The default `tol` matches mixOmics, and the fit equals mixOmics' at
   defaults too (the same iterations, not only the same fixed point).
8. **`n_features`**: one value or one per component; with several values
   and `n_axes` missing, `n_axes` is their number. Values above p keep
   every feature, which is `plsda()` (tested at 1e-12).
9. **Result:** columns `sPLSDA1..`; title "Sparse Partial Least Squares
   Discriminant Analysis" from the `COUNT_ORDS` name (as `plsda()`'s), not
   the plan's "Sparse PLS-DA". Attributes in order: `plsda()`'s (`method`,
   `eig`, `prop`, `trace`, `loadings`, `weights`, `y_loadings`, `vip`,
   `groups`, `centroids`), then `selected` (a list per component of
   feature names, or positions when unnamed, by decreasing |weight|),
   `n_iters`, and what `predict()` needs: `center` and `scale` (the
   training feature means and sds; `scale` absent with `scale = FALSE`;
   0 for constant features), `norm` (its name) and `pseudocount`. These
   are settings that qualify the results, as mixOmics keeps
   `scaled:center`, `scaled:scale` and `logratio`.
10. **Prediction** (Rohart et al. 2017, S1 Text): T = X_new W(PᵀW)⁻¹ with
    X_new centred and scaled by the training stats; `'max'` takes the
    largest column of TQᵀ unscaled to the dummy matrix's scale;
    `'centroids'` the nearest training-group mean score. Both match
    mixOmics' `predict()` exactly (scores and dummy values ≤ 1e-14).
    **`'mahalanobis'`** (revised 2026-12-01, see decision 21): the S1 Text
    says only "S is the variance-covariance matrix of x − G_k", and no
    fixed quadratic form reproduces mixOmics' classes (a grid over all
    2 × 2 matrices left at least 4 of 140 test samples different). The rule,
    from the specification of decision 21: S_h = (1/n) Σᵢ rᵢrᵢᵀ, each
    training score (first h components) centred on its own group's
    centroid, inverted exactly (`solve()`; singular is an error, as in
    mixOmics); with δ_k = x − g_k, h = 1 takes the smallest δ_k²/S, and
    h ≥ 2 the smallest Σⱼ (δ_kᵀS⁻¹δⱼ)², computed as the row sums of the
    squared entries of (ΔS⁻¹)Δᵀ. An exact tie is no group (`NA`; mixOmics
    reports "a/b", which CV counts as an error). Groups missing from a
    training fold are left out. Now identical to mixOmics' classes on every
    fixture, and in leave-one-out and M-fold tuning.
11. **New samples' features** are matched by name (extra ones ignored,
    missing ones 0 with a warning), as `predict.ecodive_random_forest()`.
    `predict()` and `splsda_tune()` accept only the per-sample norms
    (`none`, `percent`, `chord`, `hellinger`, `binary`, `clr`, `rclr`,
    `log`): the size-factor norms and `chisq` depend on all the samples,
    so held-out samples couldn't be normalized as the fit's were.
12. **`splsda_tune()`** follows `tune.splsda()`: per component, each
    candidate n_features is fitted with those already chosen; error per
    repeat over all samples' held-out predictions; choose the smallest
    mean error over repeats (the fewest features on ties; the grid is
    sorted and made unique, values above p become p). BER is the
    *unweighted* mean of the per-group error rates (checked with groups of
    14, 10 and 6; the paper's wording suggests weighting). Missing or
    unfittable predictions count as errors.
13. **Choosing `n_axes`**: starting from component 1, component h replaces
    the best b if a one-sided paired t-test of the repeats' errors
    (b − h > 0) has p < `alpha`; when the differences are all equal (t-test
    undefined), h wins if they are positive. mixOmics 6.26.0 ignores its
    `signif.threshold` (its choices were identical at 0.01, 0.05 and 0.3)
    and behaves as 0.01, so `alpha = 0.01` is the default; this rule
    reproduced mixOmics' choice in all 14 trials.
14. **Arguments of `splsda_tune()`:** `n_features` (a vector for every
    component, or a list of per-component grids; mixOmics'
    `already.tested.X` is a list with single values), `n_axes` (default:
    the number of groups, or the list's length), `prediction = 'max'`,
    `measure = 'ber'` (mixOmics' defaults), `n_folds = 5`, `folds`
    (a vector or column of `data` for one repeat, or a matrix with one
    column per repeat; overrides `n_folds`, `n_repeats`, `seed`),
    `n_repeats = 10`, `alpha = 0.01`, `seed = 0`. `n_folds` equal to n is
    leave-one-out, run once. No AUC.
15. **Folds:** `rf_folds()` (stratified, PCG) with seed `pair_seed(seed, r)`
    for repeat r. The public `folds` argument is the hook through which the
    tests share folds with the mixOmics fixture.
16. **C (`src/splsda.c`):** `C_splsda` (fit), `C_splsda_project` (scores of
    new samples, from the sparse normalized table), `C_splsda_cv` (one
    fold: components 1..h−1 once, then component h for every candidate,
    with the test samples' scores). pca.c keeps its table in statics, so
    folds run one after another, each fit's products threaded; results are
    identical for any `cpus`. pca.c gained `pca_table_stats()` (feature
    means and 1/sd), its only change. Exported to `ecodive.h` for item 95:
    `spls_soft_threshold()` and `spls_project()`.
17. **Rank plot:** `plot(ord, type = 'rank')` of an `splsda()` result
    shows each component's selected features and their weights (in
    `rank_source()`), rather than the (dense) loadings.
18. **Registry:** `splsda` sits after `rpca_phylo` in `COUNT_ORDS` with
    aliases `sparseplsda`, `sparsepartialleastsquaresda`,
    `sparsepartialleastsquaresdiscriminantanalysis`; `'pls'` still selects
    only `plsda`, `'s'` selects `splsda`. No alias collides with another
    registry.
19. **Fixtures:** `data-raw/expected/splsda.r` (mixOmics 6.26.0, the newest
    for R 4.3.3, not the plan's 6.36): nine fit cases (dune by management at
    default and tight `tol`, keepX 1, all features, Hellinger unscaled, CLR
    by moisture, a tie, unconverged, a 110 × 40 sparse table), a predict
    split, 140 test samples for the class rules, leave-one-out
    `tune.splsda()` for max/centroids × BER/overall, repeated 4-fold CV on
    shared folds (mixOmics' `splsda()` + `predict()` per fold), and
    `tune.splsda()`'s `choice.ncomp` from five Mfold runs.
20. **Speed:** 1,000 samples × 5,000 taxa, 3 components of 50: 0.07 s
    dense, 0.02 s from a sparse Matrix, vs 1.4 s for `mixOmics::splsda()`;
    tuning 3 sizes × 5 folds × 2 components: 0.5 s vs 6.7 s for
    `tune.splsda()`.

21. **Two-session clean room for `mahalanobis.dist`** (the repository
    owner's decision, 2026-12-01). The rule couldn't be read from outputs
    or documentation, so a separate session read mixOmics 6.26.0's source
    (installed from bioconda, since bioconductor.org was blocked) and
    handed back only a mathematical specification: no code, mixOmics
    identifiers or comments. This session, which never saw the source,
    implemented it from that specification. The spec also describes
    `block.splsda()`'s per-block rule and votes; those parts are in
    [diablo.md](diablo.md) for item 95. No code was ported, so there is no
    `inst/COPYRIGHTS` entry.

## Outcome (from the implementing session's final report)

Item 85, done 2026-12-01. Commit `e8229e22` (work), then a tick commit.

- **Exports:** `splsda()`, `splsda_tune()` (with `print()` / `plot()`),
  `predict.ecodive_splsda()`; `count_ord(counts, 'splsda', groups)`.
- **Tests:** CRAN suite 673 (baseline 670), full suite 54,073 (baseline
  53,715), all passing against an `-O2` install; `R CMD check --no-manual
  --ignore-vignettes`: only the existing installed-size NOTE. Coverage of
  `R/splsda.r` and `src/splsda.c` 100% after the last tests (99.2% / 99.3%
  before them, the rest being an unreachable check, since removed, and
  error paths since tested).
- **mixOmics 6.26.0** (newest for R 4.3.3): scores, weights, explained
  variance ≤ 5e-15 (tests at 1e-10), iteration counts and selected features
  identical (ties compared as sets), including unconverged fits;
  `predict()` scores and dummy values ≤ 3e-15, max / centroids classes
  identical; `tune.splsda()` leave-one-out errors, chosen keepX and
  per-class errors identical (≤ 1.1e-16); repeated M-fold on shared folds
  identical; the n_axes rule reproduces `choice.ncomp` in 14 of 14 runs.
- **`mahalanobis.dist`:** not matched at first; matched exactly since
  2026-12-01 (decisions 10 and 21).
- **Speed:** 1,000 × 5,000, 3 components of 50: 0.02 s sparse vs 1.4 s;
  tuning 3 sizes × 5 folds × 2 components: 0.5 s vs 6.7 s.
- **Changed tests of other functions:** `test-count_ord.r` (the listing
  and class now include `splsda`) and `test-sparcc.r` (its "no alias
  starts with `spar`" check, a snapshot from item 26, now checks `sparc`:
  `sparseplsda` etc. don't match `sparcc`).
- **For item 95 (`block_splsda()`):** reuse `spls_soft_threshold()` (the
  sparse step with mixOmics' tie rule), `spls_project()` (scores of new
  samples from a sparse normalized table), `pca_table_stats()`, plsda.c's
  `pls_x_t` products, and in R `splsda_dummy()`, `splsda_classify()`
  (the three distances), `splsda_error()` / `splsda_class_error()` (BER,
  overall), `splsda_choose_axes()` (the t-test rule), `splsda_triplets()`
  / `splsda_rows()` (fold subsets of any table type) and `rf_folds()` with
  `pair_seed(seed, r)`. `spls_component()` in splsda.c is static and
  takes M = XᵀY precomputed; DIABLO's inner component (Σ c_qj t⁽ʲ⁾) needs
  a variant that takes X_aᵀz each iteration. Because pca.c holds one table
  in statics, multi-block fits need pca.c made re-entrant (a table
  handle) first.
