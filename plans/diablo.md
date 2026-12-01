# `block_splsda()`: DIABLO, multi-block sparse PLS discriminant analysis

**Priority:** 95 (added 2026-11-28). **Tier:** clean room. Write it
from Singh et al. (2019), Tenenhaus et al. (2014, SGCCA), Tenenhaus &
Tenenhaus (2011, RGCCA) and Lê Cao et al. (2011, sPLS-DA). mixOmics is
output-only. **Build after `splsda()`** (item 85,
[splsda.md](splsda.md)), whose sparse weight step and deflated tables this
reuses; read [plsda_oplsda.md](plsda_oplsda.md)'s "Decisions made while
implementing", which define the PLS core (`src/plsda.c`). Read
[README.md](README.md) first.

References checked 2026-11-28:

| Reference | Licence (how verified) | Use |
|:----------|:-----------------------|:----|
| **mixOmics 6.37.4** (`mixOmics-org/mixOmics`, the repository `mixOmicsTeam/mixOmics` now redirects to) | **AGPL-3** (`DESCRIPTION`; GitHub licence API says AGPL-3.0; README lists mixOmics as GPL, and older releases were GPL) | **output-only**: Rd pages read (`block.splsda`, `tune.block.splsda`, `predict`, `circosPlot`, `plotDiablo`); no R source |
| RGCCA 3.0.3 (`rgcca-factory/RGCCA`; CRAN) | GPL-3 (`DESCRIPTION`, CRAN) | output-only: `rgcca(method = "sgcca")` as a second fixture for the unsupervised core |
| mvlearn 0.5.0 | MIT (`LICENSE`; PyPI) | **not a port source**: its `MCCA` / `KMCCA` / `GCCA` are regularized or kernel multiview CCA solved as eigenproblems, not SGCCA's sparse fixed point |
| mbpls 1.0.4 (DTU) | "new BSD" (PyPI metadata; the repository's LICENSE path returned 404) | not used: MB-PLS (Westerhuis et al.), which mixOmics' Rd says DIABLO differs from |
| scikit-learn | BSD-3 | has no multi-block or sparse PLS |
| Python "rgcca", "sgcca", "diablo", "mixomics" packages | none on PyPI (checked); a web search found no permissive SGCCA implementation | — |

**No permissively licensed SGCCA or DIABLO implementation was found**, so
the algorithm is written from the papers and checked against mixOmics'
outputs.


## What it is

DIABLO (Data Integration Analysis for Biomarker discovery using Latent
cOmponents; Singh et al. 2019) is mixOmics' `block.splsda()`. It takes
**several tables measured on the same samples** (e.g. a microbiome, a
metabolome and a host transcriptome) and a class label. It finds, for each
table ("block"), sparse components that are both:

- **correlated across blocks** (the omics agree), and
- **discriminating** the classes.

Each component selects `keepX` features per block, so the output is a
multi-omics signature.

The model (Singh et al. 2019, after SGCCA, Tenenhaus et al. 2014). With
blocks X⁽¹⁾ … X⁽Q⁾ (each n × p_q, centred and scaled), the dummy-coded
outcome as one more block X⁽Q+1⁾ = Y, and a symmetric **design matrix** C
(c_ij ∈ [0, 1], zero diagonal), the h-th component solves

max_{a⁽¹⁾…a⁽Q+1⁾} Σ_{i<j} c_ij cov(X_h⁽ⁱ⁾ a⁽ⁱ⁾, X_h⁽ʲ⁾ a⁽ʲ⁾)
s.t. ‖a⁽q⁾‖₂ = 1, ‖a⁽q⁾‖₁ ≤ λ_q,

on the deflated blocks X_h. mixOmics replaces λ_q by **keepX**: the
number of non-zero entries of a⁽q⁾. Every X block is linked to Y with
c = 1 (mixOmics' Rd: "the design matrix is changed to include
relationships to Y"). The X–X links trade correlation against
discrimination; Singh et al. recommend 0.1. `design = 0` gives separate
sPLS-DAs that share Y; 1 maximises correlation.

**Algorithm** (SGCCA's monotone block-relaxation, Horst scheme, which
mixOmics hard-codes: "scheme ... hardcoded to 'horst' and 'init' to
'svd.single'"). For component h:

1. **Initialise** each a⁽q⁾ as the first right singular vector of X_h⁽q⁾
   alone (`'svd.single'`). Its sign is fixed by ecodive's rule.
2. Compute the **variates** t⁽q⁾ = X_h⁽q⁾ a⁽q⁾.
3. For each block q in turn (Gauss–Seidel, using the updated variates of
   the blocks before q):
   - **inner component** z⁽q⁾ = Σ_{j≠q} c_qj t⁽ʲ⁾ (Horst: g(x) = x, so
     no sign weights; the centroid and factorial schemes would use
     sign(cov) or cov);
   - **outer weight** a⁽q⁾ = S(X_h⁽q⁾ᵀ z⁽q⁾, δ_q) / ‖S(…)‖₂, where S is
     soft-thresholding at δ_q = the (keepX_q + 1)-th largest |entry|.
     Exactly keepX_q entries stay non-zero; ties at the boundary break by
     feature index.
   - Y's weight is updated the same way, with no sparsity.
4. Repeat from step 2 until the criterion (or max |Δa|) changes by less
   than `tol`, at most `max_iters` times (mixOmics: 1e-6 and 100).
5. **Deflate** before component h + 1. Each block is regressed on its own
   variate: X⁽q⁾ ← X⁽q⁾ − t⁽q⁾ p⁽q⁾ᵀ, with p⁽q⁾ = X⁽q⁾ᵀ t⁽q⁾ / ‖t⁽q⁾‖².
   **How Y is deflated is to be settled from outputs** (see "Black-box
   protocol"): on its own variate (canonical, as SGCCA does) or on the X
   variates (regression mode, as `splsda()` does for its single X).

**Tuning** (`tune.block.splsda`):

- stratified M-fold (or leave-one-out) cross-validation, repeated
  `nrepeat` times, over **every combination** of the per-block `test.keepX`
  grids, one component at a time (earlier components' keepX fixed);
- error measured as the balanced error rate (BER) or the overall error,
  under a prediction distance (`max.dist`, `centroids.dist`,
  `mahalanobis.dist`), on the majority or **weighted vote** across blocks;
- the number of components chosen by one-sided t-tests of the error's
  improvement at `signif.threshold = 0.01` (Rohart et al. 2017 supplement).

**Prediction** (`predict`):

- each block predicts from its own variates;
- `max.dist` takes the largest predicted dummy;
- `centroids.dist` / `mahalanobis.dist` take the nearest class centroid
  in variate space;
- blocks are then combined by majority vote, or by a vote weighted by each
  block's `weights` (the correlation between its variate and Y's).

**Plots:**

- `plotIndiv` (per-block sample scores);
- `plotDiablo` (pairwise scatter plots of the blocks' h-th variates, with
  their Pearson correlations in the lower triangle);
- `plotVar` (correlation circles);
- `circosPlot` (links between selected features of different blocks
  whose similarity, "a generalisation of" González et al. 2012, exceeds a
  `cutoff`, typically 0.7);
- `plotLoadings`, `cimDiablo` (heatmap) and `network`.

**Demand** (retrieved 2026-11-28):

- OpenAlex citations 2022–26:
  - Singh et al. (2019), W2909472027: **1,003**, rising (121, 135, 187,
    214, 346 a year);
  - Tenenhaus et al. (2014, SGCCA), W2116662982: 133;
  - Lê Cao et al. (2011, sPLS-DA), W1992549770: 1,167 citations in all;
  - mixOmics (Rohart et al. 2017), W2950985821: 2,997, 468 → 840 a year.
- Europe PMC microbiome full-text mentions 2022–26 (each query ends
  `AND (microbiome OR microbiota) AND PUB_YEAR:[2022 TO 2026]`):

  | Query (before that suffix) | Hits |
  |:---------------------------|-----:|
  | `((DIABLO AND ("multi-omics" OR multiomics OR "data integration")) OR "block.splsda" OR "block sPLS-DA")` | **412** |
  | `(DIABLO OR "block.splsda") AND mixOmics` | 264 |
  | `(DIABLO OR "block.splsda")` | 559, inflated: SMAC/DIABLO is an apoptosis protein |
  | `mixOmics` | 1,234 |
  | `("sPLS-DA" OR splsda)` | 570 |
  | `("co-inertia" OR coinertia)` | 123 (for item 98) |
  | `(MOFA OR "multi-omics factor analysis")` | 359 (the main unsupervised alternative) |

  Baseline: `"Bray-Curtis"` 28,978.

**Why ecodive helps.**

- Tuning is the bottleneck. `tune.block.splsda()` refits the model for
  every combination of keepX values × folds × repeats; mixOmics' own
  examples warn about run time and parallelise with BiocParallel, whose
  results depend on the back end and seeds.
- Every fit is independent, so threaded C with per-fit PCG streams gives
  identical results for any `cpus`.
- Each block's products stay matrix-free and sparse (`pca_table_init()`,
  as `plsda()` does).
- mixOmics is a heavy Bioconductor dependency that microbiome users
  install for this one method.


## Names

- **`block_splsda()`** (recommended):
  - mixOmics' own name in snake case;
  - it ends in `da` (rule 3: every discriminant method does);
  - a later unsupervised `block_spls()` / `block_pls()` (see "Later")
    would sort with it.
  - "DIABLO" is named in the title and the docs, and is the plot title.
- Alternatives (**Ask the user**):
  - `diablo()`: the name users search for, but it breaks rule 3;
  - `splsda_block()`: rule 2's `<base>_<modifier>`, which sorts with
    `splsda()`, but no reference uses that order.
- **No wrapper:** it takes several tables (README keeps multi-input
  methods as plain functions; `rpca_joint()` and `coinertia()` likewise).
  It is not in `COUNT_ORDS`.
- **Masking:** `mixOmics::block.splsda` has a different spelling, so
  nothing is masked; the "Same names in other packages" section names it
  and `mixOmics::wrapper.sgccda`.


## Design

### Phases

1. **Fit** (`block_splsda()` with fixed `n_features`), with fixtures from
   mixOmics. This includes the per-block results and `print()`.
2. **Prediction and tuning:** `predict()`, cross-validated error rates,
   grid tuning of `n_features` and the choice of `n_axes`.
3. **Plots:**
   - `type = 'samples'` (per-block scores), `'diablo'` (pairwise variate
     plot), `'variables'` (correlation circle), `'loadings'` and
     `'circos'`;
   - `'heatmap'` (cimDiablo-like) is optional.

### What `splsda()` (item 85) must expose for this

splsda.md is still open. When it is implemented, these pieces should be
internal functions or C entry points (declared in `src/ecodive.h`) that
`block_splsda()` can call, rather than code inside `splsda()`:

1. **Sparse weight step:** `spls_soft_threshold(v, p, keep)`. It keeps
   exactly `keep` entries by soft-thresholding at the (keep + 1)-th
   largest |v_j|, breaks ties by index, and renormalises. It is the same
   step in both methods.
2. **Per-block tables:** `plsda()`'s matrix-free `pls_x_t` with
   `pls_x_mult()`, `pls_xt_mult()` and `pls_x_deflate()` (they exist since
   item 7). `block_splsda()` holds one `pls_x_t` per block. Each block may
   have its own `norm` and `scale`, through `pca_table_init()`.
3. **An iterative fit** with `max_iters` and `tol`: sparse weights have no
   closed form, unlike `plsda()`'s exact SVD. `splsda()` should write its
   NIPALS-style loop so that the "inner component" is an argument. With
   one X block, the inner component is Y's variate; DIABLO passes Σ c_qj
   t⁽ʲ⁾.
4. **Y deflation mode** as a C-level option (regression or canonical),
   since DIABLO's may differ from `splsda()`'s (black-box protocol).
5. **Dummy coding and groups:** `plsda()`'s `test_groups()` route and
   dummy matrix, scaled as `plsda()` scales it.
6. **Prediction distances** (`max`, `centroids`, `mahalanobis`) and
   **stratified folds** (`rf_folds()` in `R/random_forest.r`, or a shared
   helper): `splsda()`'s plan has no prediction in v1. If `splsda()`
   gains tuning first, DIABLO reuses it; otherwise phase 2 writes them so
   that `splsda()` can.
7. **Explained variance** per component and block, defined as
   `plsda()`'s `prop` (|t|²|p|² over the block's trace).

A test of the shared core: `block_splsda()` with one block and
`design = 0` equals `splsda()` on that block (at 1e-12 where the deflation
modes agree; otherwise on the first component only). mixOmics should show
the same; check it in the fixtures.

### Signature

```r
block_splsda(counts, groups, data = NULL, n_features = NULL,
             design = 0.1, margin = 1L, norm = 'none', pseudocount = NULL,
             scale = TRUE, n_axes = 2L, max_iters = 100L, tol = 1e-6,
             cpus = n_cpus())
```

- `counts`: a **named list** of tables over the same samples, matched by
  name (each table's samples in rows or columns per `margin`).
  - Count tables take any type `validate_counts()` reads.
  - A block that is not counts (metabolite intensities, already logged,
    possibly negative) is accepted as a numeric matrix or data frame with
    `norm = 'none'`, as `cross_assoc()` accepts its `y`.
  - Feature names may repeat across blocks, since results are per block.
  - Share the list-of-tables validation with `rpca_joint()` (item 100),
    whichever lands first.
- `groups`, `data`: the class labels, as `plsda()`.
- `n_features`: mixOmics' `keepX`. A named list with one entry per block:
  an integer per component (recycled), or `NULL` for all features. The
  default `NULL` keeps everything (mixOmics' default).
- `design`: one number in [0, 1] for every X–X link (mixOmics accepts a
  number), a Q × Q matrix with block names, `'full'` (1) or `'null'` (0).
  - X–Y links are always 1.
  - **Ask the user** about the default: 0.1 (Singh et al.'s
    recommendation, and what its vignettes use) or `'full'` (mixOmics'
    default when `design` is missing; confirm from outputs).
- `norm`, `pseudocount`, `scale`: one value for all blocks, or a named
  list per block. `norm = 'clr'` is the usual microbiome choice.
- `n_axes`: mixOmics' `ncomp`, the same for every block.
- `max_iters`, `tol`: the iteration (mixOmics' `max.iter`, `tol`).
- Phase 2 adds: `n_folds`, `folds`, `n_repeats`, `prediction`
  (`'max'`, `'centroids'`, `'mahalanobis'`), `vote` (`'weighted'`,
  `'majority'`), `measure` (`'ber'`, `'overall'`) and `seed`.
  - Tuning starts when any `n_features` entry is a **vector of
    candidates** (the glossary's "a vector is a grid", as
    `random_forest()`'s `max_features`). Per component, every combination
    of the blocks' candidates is cross-validated.
  - **Ask the user:** grids inside `block_splsda()` (as `random_forest()`
    and `coda_lasso()` tune inside), or a separate `block_splsda_tune()`
    like mixOmics?

### C and threads

- **Fit** (`src/block_splsda.c`): a block's products X⁽q⁾ᵀz and X⁽q⁾a
  are threaded inside `pca_mult()` / `pca_cross()`, as in `plsda()`.
  Blocks are updated in a fixed order. Results are identical for any
  `cpus` because those products use fixed-order sums.
- **Tuning:**
  - one task per (repeat, fold, keepX combination), each a serial fit on
    the training rows and a prediction of the held-out rows;
  - `run_parallel()` over tasks;
  - per-task errors summed in task order;
  - folds from PCG stream `pair_seed(seed, repeat)`, stratified by class
    (mixOmics: "stratified subsampling where all classes are represented
    in each fold").
- Cost: combinations × folds × repeats fits, each O(iterations × Σ_q
  nnz(X⁽q⁾) × n_axes). Document it with mixOmics' example grid.
- **Sparse input:** each block stays in its stored form (`pca_table_init()`
  handles CLR's dense-zero trick). Only Y (n × g) and the variates are
  dense.

### Result

A list of class `ecodive_block_splsda` (a plain list: several blocks
don't fit one `ecodive_ord` matrix):

- `scores`: a named list, one **`ecodive_ord`** per block (columns
  `sPLSDA1..`), built with `ord_result()`. Each has the attributes
  `plsda()` uses where they apply:
  - `method = 'block_splsda'`, `eig`, `prop`, `trace`;
  - `loadings`, `weights`, `selected` (each component's chosen features,
    as splsda.md's `selected`);
  - `groups`, `centroids`.

  So `plot(res$scores$microbiome)` already works.
- `design`: the full (Q + 1) × (Q + 1) matrix used, with Y.
- `y_weights`: Y's weight vectors.
- `block_weights`: a Q × n_axes matrix, each block variate's correlation
  with Y's variate (mixOmics' `weights`, used by the weighted vote).
- `correlation`: per component, the Q × Q correlations between the
  blocks' variates (what `plotDiablo` shows).
- `n_iters` (per component).
- Phase 2: `cv` (error rates per component, prediction rule and vote, with
  SDs over repeats), `n_features` (the chosen values, with a `grid`
  attribute holding every combination's error), and `n_axes_chosen` (the
  t-test choice).
- Attributes: `method = 'block_splsda'` and `display` (title).

`print()` writes its own summary (README: list results do):

- the blocks with their feature counts and kept features per component;
- the design;
- the block–Y correlations;
- after tuning, the chosen `n_features` and the CV error.

`as.data.frame()` gives the selected features (block, component, feature,
weight).

`predict.ecodive_block_splsda(object, newdata, prediction, vote)` comes
in phase 2. It needs the training centring and scaling, so the result
stores each block's `center` and `scale` vectors (as rule 1 results).

### Black-box protocol (phase 1; record the answers here)

Run mixOmics 6.37.4 (or the newest the container's R allows; record the
version) on `breast.TCGA` and on two microbiome-like tables, with
`tol = 1e-15, max.iter = 10000` for converged fixtures, and settle:

1. **Y's deflation**: refit with `n_features` = all and compare component
   2 under the two hypotheses (canonical: Y on its own variate;
   regression: Y on each / the X variates).
2. **Scaling**: blocks with n − 1 (as `plsda()` found); whether the dummy
   Y is scaled.
3. **Initialisation**: `'svd.single'` is the first right singular vector of
   each block; confirm, and the sign convention behind it.
4. **The convergence criterion**: Δcriterion or max |Δa|, and on which
   iterate the loop stops.
5. **The default `design`** when it is missing, and how a single number
   fills the matrix.
6. **`prop_expl_var`**: per block, as `plsda()`'s `prop`.
7. **`weights`**: the correlation of each block's variate with Y's
   variate, per component.
8. **circosPlot's similarity matrix** (returned invisibly, per its Rd):
   - González et al. (2012) for two blocks:
     s(x_j, y_k) = Σ_h cor(x_j, Z_h) cor(y_k, Z_h);
   - mixOmics' "generalisation" to several blocks: is Z_h each block's
     own variate, or a combined variate?
   - Record the formula that matches.
9. **plotVar's coordinates**: the correlation of each selected feature
   with its own block's variates, or with a combined variate.

Expect sign flips per component and block, and tie-breaking differences
at the keepX boundary. Fixtures avoid ties.

### Prediction rules, from item 85's two-session clean room (2026-12-01)

A separate session read mixOmics 6.26.0's source and handed back a
mathematical specification only (see [splsda.md](splsda.md), decisions 10
and 21). It covered `block.splsda()` too, and was verified there against
mixOmics with 0 mismatches. It has not yet been checked in ecodive:

- **Per block:** each block b predicts on its own with
  `splsda()`'s rules (now in `splsda_classify()`), using its own training
  variates T_b, predicted variates, centroids, S_{b,h} and n. `max.dist`,
  `centroids.dist` and `mahalanobis.dist` (the sum of squared cross-terms
  Σⱼ (δ_kᵀS⁻¹δⱼ)² for h ≥ 2, δ_k²/S for h = 1, S the pooled within-group
  covariance with divisor n) are as in `splsda()`.
- **Votes**, for columns 1..min_b H_b:
  - *Majority:* count each distinct label across blocks (a tie label
    "a/b" counts as its own label); a unique most frequent label wins, any
    tie at the top gives NA.
  - *Weighted:* the weight of block b is the mean over all H components of
    cor(T_b[, h], U[, h]), U being the fit's Y variates, the same weight for
    every column; sum the weights per distinct label; the largest wins, and
    a tie goes to the label that sorts **last** in R's sort order (never
    NA).
- **Blocks missing from new data** are left out of the per-block results
  and the votes, with a warning.
- **CV:** `perf()` reports both votes; `tune.block.splsda()` scores with
  the weighted vote when `weighted = TRUE` (the default), else the
  majority vote. A tie label always counts as an error.


## Reference implementations

- **Output-only fixtures** (`data-raw/expected/block_splsda.r`):
  - mixOmics `block.splsda()`: `$variates`, `$loadings`, `$prop_expl_var`,
    `$weights`, `selectVar()`;
  - `predict()` with each distance and vote;
  - `perf()` and `tune.block.splsda()` with supplied folds. mixOmics takes
    `seed`, but its folds come from R's RNG, so pass explicit folds where
    the API allows; otherwise compare tuning in distribution and test
    exactly with a hook taking folds.
  - Cases: two and three blocks; designs 0, 0.1 and 1; keepX equal to
    all; one block; CLR counts plus a log-metabolite block; unequal class
    sizes.
- **RGCCA 3.0.3** `rgcca(method = "sgcca", scheme = "horst")` on the
  unsupervised part (Y supplied as a block with no sparsity), as a
  cross-check of the SGCCA iteration. RGCCA's sparsity is an L1 radius,
  not a count, so compare at a radius that gives the same support.
- Deterministic parts at 1e-8 relative after sign matching (iterative, so
  1e-10 only with converged fixtures); CV errors exactly given the same
  folds.


## Plotting

Follows [README.md](README.md) § "Result attributes and plots".

- **Title:** "DIABLO (Block Sparse PLS-DA)", from `display$title` (the
  inputs are count tables, so no "of ..."). Each block's `ecodive_ord`
  gets "Sparse PLS-DA: <block>".
- `plot(res, type = 'samples')`: one panel per block (and optionally the
  blocks' average variate, mixOmics' `blocks = "average"`), coloured by
  `groups`, from `scores`.
- `type = 'diablo'`: plotDiablo. A pairs matrix of the blocks' variates
  on component `axis = 1`: scatter plots coloured by class in the upper
  triangle, correlations (from `correlation`) in the lower.
- `type = 'variables'`: correlation circles of the selected features,
  coloured by block, from stored per-feature correlations (computed at fit
  time and stored in each block's `ecodive_ord` as `feature_cor`; plots
  never recompute from data).
- `type = 'loadings'`: bar charts of each block's non-zero weights on one
  component, coloured by the class with the largest mean (plotLoadings'
  `contrib = "max"`). The per-feature class means are stored at fit time.
- `type = 'circos'`:
  - blocks as arcs, selected features as ticks;
  - links where |similarity| ≥ `cutoff` (default 0.7), coloured by sign
    with the network plots' colours (`network_sign_col()`);
  - drawn in base graphics with `graphics::xspline()` curves, as the
    network plots are;
  - the similarity matrix is computed at fit time (it depends only on
    stored correlations) and stored as `similarity`.
- Phase 2's `plot(type = 'cv')`: error rate against component, one line
  per prediction rule and vote.
- Test: `display$title` for one call; `plot()` uses it.


## Tests

- With one block and `design = 0`: equals `splsda()` (shared core).
- With `n_features` = all and `design = 0`: each block's first component
  equals the first sPLS-DA (PLS-DA) component of that block with Y.
- mixOmics fixtures (variates, loadings, selected features, `prop`,
  `weights`) at 1e-8 after sign matching; the supports are identical.
- **Monotone criterion:** the SGCCA objective never decreases over
  iterations (Tenenhaus et al. 2014's property), checked on random
  inputs.
- **Ties** at the keepX boundary: broken by feature index,
  deterministically.
- Edge cases:
  - blocks with different sample sets → error naming them;
  - a block with fewer features than `n_features` → error;
  - a constant feature (dropped as `plsda()` does);
  - two classes and many classes;
  - a singleton class;
  - `NA` in a block → error (mixOmics' NIPALS handling of missing values
    is "Later");
  - a non-count block with negative values and `norm = 'clr'` → error.
- Phase 2:
  - CV errors against mixOmics given the same folds;
  - predictions against mixOmics' `predict()` for all three distances and
    both votes;
  - the t-test choice of `n_axes`.
- `identical()` for `cpus` 1, 2 and 4: the fit, and the tuning.
- Smoke-test line (two small blocks, two components, no tuning).


## Docs

- An Rd page next to `splsda()` under Ordination → Supervised in
  `pkgdown/_pkgdown.yml`. Or a new "Multi-omics integration" subtitle
  with `coinertia()` and `rpca_joint()`: **Ask the user**.
- Explain:
  - the design trade-off (correlation against discrimination; why 0.1);
  - that supervised components always separate classes, so validate by
    cross-validation (phase 2) or a permutation test;
  - `norm` per block;
  - the cost of tuning.
- "Differences from mixOmics": exact tie-breaking, PCG folds, the
  circular base-graphics circos plot, and anything the black-box protocol
  finds.
- **Relation to other methods**, in Details:
  - **`coinertia()`** (item 98): unsupervised, exactly two tables; one SVD
    of the cross-covariance with ade4's row and column weights; tests the
    co-structure with the RV coefficient. Two-block DIABLO with `design =
    1`, no sparsity and no Y is close to PLS-SVD, which co-inertia with
    uniform weights equals on its first axis; later axes differ, because
    co-inertia doesn't deflate. **Shared code:** the pairwise variate plot
    (`type = 'diablo'`) and the RV coefficient (worth adding to
    `correlation` as a block-level summary) can be shared; whichever lands
    first writes them.
  - **`rpca_joint()`** (item 100): unsupervised, any number of tables, one
    **shared** set of sample scores fitted by robust-clr OptSpace, built
    for sparse compositional tables; no feature selection. DIABLO gives
    each block its own scores, linked by covariance and steered by the
    classes. **Shared code:** the named-list input validation and sample
    matching. Use `rpca_joint()` to explore and DIABLO to discriminate
    and select.
- NEWS. parameter_names.md: `design`, `n_repeats`, `prediction`, `vote`,
  `measure`; extend `n_features` (a list per block), `n_folds`, `folds`
  and `tol`.


## Open questions (each **Ask the user**)

1. The name: `block_splsda()` (recommended), `diablo()` or
   `splsda_block()`?
2. The default `design`: 0.1 (Singh et al.) or `'full'` (mixOmics' default
   when missing)?
3. Tuning inside `block_splsda()` (grids in `n_features`, as
   `random_forest()`), or a separate `block_splsda_tune()`?
4. The pkgdown home: Ordination → Supervised, or a new "Multi-omics
   integration" group with `coinertia()` and `rpca_joint()`?
5. Should `splsda()` (item 85) be written with the shared core described
   above even though only DIABLO needs it (recommended: yes, it costs
   little at that point)?


## Later

- **Unsupervised `block_spls()` / `block_pls()`** (mixOmics' `block.spls`,
  `block.pls`): the same core with a response block instead of a class,
  or no response.
- **MINT** (multi-study `mint.block.splsda`), multilevel decomposition of
  repeated measures, and NIPALS handling of missing values.
- The centroid and factorial schemes, and RGCCA's τ regularisation.
- `cimDiablo` heatmaps and relevance `network()` plots (the network could
  reuse `assoc_network()`'s drawing with the similarity matrix as
  associations).
- Permutation test of the CV error.


## References

- Singh, A., Shannon, C. P., Gautier, B., Rohart, F., Vacher, M.,
  Tebbutt, S. J., & Lê Cao, K.-A. (2019). DIABLO: an integrative approach
  for identifying key molecular drivers from multi-omics assays.
  *Bioinformatics*, 35, 3055–3062. doi:10.1093/bioinformatics/bty1054
- Tenenhaus, A., Philippe, C., Guillemot, V., Lê Cao, K.-A., Grill, J., &
  Frouin, V. (2014). Variable selection for generalized canonical
  correlation analysis. *Biostatistics*, 15, 569–583.
  doi:10.1093/biostatistics/kxu001
- Tenenhaus, A., & Tenenhaus, M. (2011). Regularized generalized canonical
  correlation analysis. *Psychometrika*, 76, 257–284.
  doi:10.1007/s11336-011-9206-8
- Lê Cao, K.-A., Boitard, S., & Besse, P. (2011). Sparse PLS discriminant
  analysis: biologically relevant feature selection and graphical
  displays for multiclass problems. *BMC Bioinformatics*, 12, 253.
  doi:10.1186/1471-2105-12-253
- Rohart, F., Gautier, B., Singh, A., & Lê Cao, K.-A. (2017). mixOmics: an
  R package for 'omics feature selection and multiple data integration.
  *PLoS Computational Biology*, 13, e1005752.
  doi:10.1371/journal.pcbi.1005752
- González, I., Lê Cao, K.-A., Davis, M. J., & Déjean, S. (2012).
  Visualising associations between paired 'omics' data sets. *BioData
  Mining*, 5, 19. doi:10.1186/1756-0381-5-19


## Decisions made while implementing

Item 95, 2026-12-01. Clean room: written from Singh et al. (2019),
Tenenhaus et al. (2014, SGCCA), Tenenhaus & Tenenhaus (2011, RGCCA), Lê Cao
et al. (2011) and mixOmics' Rd pages; mixOmics 6.26.0 (AGPL-3) was only run,
for its outputs. Its source was never read. No code was ported, so there is
no `inst/COPYRIGHTS` entry.

Asked of the user at the start (2026-12-01), and answered:

1. **The name is `diablo()`** (not the recommended `block_splsda()`), so the
   tuning function is **`diablo_tune()`** and the class `ecodive_diablo`.
   It breaks rule 3 ("discriminant methods end in `da`") by the user's
   choice; the docs name `mixOmics::block.splsda()` throughout.
2. **`design = 0.1`** by default (Singh et al.); mixOmics uses 1 ("full")
   when `design` is missing (confirmed from its outputs).
3. **Tuning is a separate `diablo_tune()`**, as `splsda_tune()`.
4. **pkgdown:** a new "Multi-omics integration" subtitle under Ordination
   (after "Supervised"), for `diablo()`, `diablo_tune()`,
   `predict.ecodive_diablo()` and `plot.ecodive_diablo()`.
5. (The plan's question 5, whether `splsda()` should expose a shared
   core, was moot: item 85 had exposed `spls_soft_threshold()` and
   `spls_project()`; `diablo.c` uses both.)

Settled from mixOmics' outputs (the black-box protocol):

6. **Start (`init = "svd"`, mixOmics' default; the plan's `"svd.single"`
   is only an option there):** each block's a_q is the top left singular
   vector of X_qᵀY (deflated), and Y's weight the top right singular
   vector of X_1ᵀY (the first block's). Reproduced mixOmics' criterion
   trace to 10 digits.
7. **Start signs:** LAPACK's signs are arbitrary, so ecodive aligns them:
   each block's pair (u_q, v_q) is flipped so that v_qᵀv_1 ≥ 0. Where
   LAPACK's signs happen to agree (most cases), the iterations are
   identical to mixOmics'; where they don't, mixOmics starts from
   misaligned blocks, needs a few more iterations, and stops at a slightly
   different point (same fixed point at a tight `tol`). The fixtures record
   which case each is in (`aligned`), and the tests compare iteration
   counts only for aligned starts; the others are fitted at `tol = 1e-24`.
8. **Update order:** Gauss–Seidel (blocks updated in turn, Y last, each
   using the blocks already updated), Horst scheme (z_j = Σ c_jk y_k),
   with `spls_soft_threshold()` (mixOmics' keepX rule: every feature tied
   at the keep-th value is kept, as in `splsda()`), none for Y.
9. **Stopping:** max over blocks (Y included) of |a_new − a_old|² < `tol`;
   reproduced mixOmics' iteration counts in 55 of 55 (case, tol) pairs.
   `max.iter = m` runs m + 1 iterations, so `max_iters = m + 1` reproduces
   an unconverged fit (tested with mixOmics' `max.iter = 2`). Default
   `max_iters = 500` (as `splsda()`; the plan's signature said 100), and
   non-convergence warns.
10. **Deflation (`mode = "regression"`, the only one block.splsda offers):**
    each X block on its own variate; **Y on the average of the X blocks'
    regression deflations**, Y ← Y − (1/Q) Σ_q t_q t_qᵀY / t_qᵀt_q. Found
    by regressing mixOmics' Y residual on the first variates (R² = 1,
    coefficients exactly 1/3 of each single-block deflation's); neither
    canonical nor per-block hypotheses fit.
11. **Scaling:** blocks with n − 1; the dummy Y centred and scaled (n − 1)
    as `splsda_dummy()` does. With per-block `scale`, Y is scaled unless
    every block has `scale = FALSE` (matches mixOmics' single `scale`).
12. **`prop_expl_var`** = |t|²|p|² / (block's total sum of squares), i.e.
    `plsda()`'s `prop`; the same for Y.
13. **`weights`** = cor(t_q,h, u_h) per block and component
    (`block_weights`); the weighted vote uses their mean over **all** the
    fit's components.
14. **Per-block prediction:** each block is an sPLS-DA model: scores
    X_new W(PᵀW)⁻¹, and Y loadings C_q = Yᵀt_q / t_qᵀt_q with the
    **original** scaled dummy Y (not the averaged-deflated one: matched to
    6e-16, the other hypothesis off by 2e-2). `splsda_classify()` then
    applies as in `splsda()`.
15. **Votes** (item 85's specification, now verified: 0 mismatches on 60
    test samples × 3 distances × 3 components, including tied majorities
    and a block missing from `newdata`): majority with NA on any tie at the
    top; weighted with ties to the label that sorts last. ecodive sorts
    labels by bytes (C locale, `method = "radix"`) for determinism; mixOmics
    uses the session's collation, which differs only for labels that differ
    in case or accents. An exact Mahalanobis tie gives `NA` in ecodive (no
    vote); mixOmics labels it "a/b", a label of its own (documented).
16. **circosPlot's similarity** is Σ_h cor(x_j, t_{q(j),h}) cor(x_k,
    t_{q(k),h}): each feature with **its own block's** variates (not a
    combined one), over the chosen components, for the features selected
    on them (matched to 2e-16). **plotVar** plots cor(feature, own block's
    variates) (matched to 1e-16).
17. **tune.block.splsda():** per component, every combination of the
    blocks' candidates (the first block's varying fastest), each model
    fitted with ncomp = h (so weighted-vote weights average components
    1..h), error per repeat over all held-out samples (tie / NA = error),
    smallest mean error wins, first combination on ties. Leave-one-out
    errors, chosen keepX and per-class errors identical (≤ 5.6e-17).
    `perf()`'s per-block and majority-vote errors equal ours for the same
    model; its weighted vote uses weights averaged over all H components
    even for column h < H, so `performance` matches it at h = H only
    (documented).

Made while implementing:

18. **`pca.c` is re-entrant.** Its statics became a per-table state
    (`pca_state_t`, reached through `pca_table_t$ctx`); `pca_cross()`,
    `pca_mult()` and `pca_table_stats()` take the table; `pca_cross_ws()` /
    `pca_mult_ws()` take caller scratch, and with one thread touch nothing
    static, so threads can share a table. Workers get the table through a
    per-call job struct. New: `pca_scratch_size()`, `pca_table_ss()`
    (column sums of squares, for `feature_cor`). `pls_x_t` gained `tbl` and
    `scratch`. Callers updated: `plsda.c`, `oplsda.c`, `splsda.c`,
    `dbrda.c` (rda, varpart, forward_select), `principal_response_curves.c`.
    Identity check: 19 results of `pca()`, `rda()`, `plsda()`, `oplsda()`,
    `splsda()` (+ predict, tune), `varpart()`, `forward_select()`, `lda()`,
    `count_ord()` and `principal_response_curves()`, dense and sparse, CLR
    and scaled, at `cpus` 1 and 4, `identical()` before and after; and
    their full test files pass unchanged.
19. **C (`src/diablo.c`):** `C_diablo` (fit; products threaded inside each
    block) and `C_diablo_cv` (one fold: components 1..h−1 once, then one
    task per combination through `run_parallel()`, each a serial fit on
    its own copies of T, P, Y and scratch, sharing the fold's tables).
    Results are identical for any `cpus`. Prediction reuses
    `C_splsda_project` per block.
20. **Signs:** each component is flipped by the first block's rule
    (largest |score| positive), every block and Y together, so cross-block
    correlations and `block_weights` keep mixOmics' meaning (positive).
21. **Inputs:** `counts` is a named list (unnamed → `block1`, ...; `"Y"`
    reserved); samples matched by name in the first block's order (blocks
    in another order are reordered through triplets), or by position when
    any block lacks names. `margin`, `norm`, `pseudocount`, `scale`: one
    value or one per block (list or vector; by name or position).
    `n_features`: `NULL` (all), one vector for every block, or a per-block
    list; values above p keep all. `n_axes` capped at n − 1 and the
    smallest block's p. Messages from a block's validation are prefixed
    `Block "<name>":`.
22. **Result:** a list (`scores`, `design`, `y_weights`, `y_scores`,
    `block_weights`, `correlation`, `n_iters`); each block an
    `ecodive_ord` with columns `DIABLO1..` (not the plan's `sPLSDA1..`,
    since the function is `diablo()`), title "DIABLO: <block>", and
    `splsda()`'s attributes plus `feature_cor` (selected features' own-block
    correlations, from P|t|² / (|x||t|)) and `group_means` (selected
    features' group means on the normalized scale, from AᵀY) — so the plots
    read stored values and never recompute from data. The whole result's
    title is "DIABLO (Block Sparse PLS-DA)". The similarity matrix is
    computed in `plot()` from `feature_cor` (it depends on the components
    plotted), not stored.
23. **`diablo_tune()`:** `n_features` grids per block, or per block and
    component (a list of grids; one value fixes a component, as
    `already.tested.X`); default `c(5, 10, 20)`, `n_axes = 2`,
    `prediction = 'max'`, `vote = 'weighted'`, `measure = 'ber'`,
    `n_folds = 5`, `n_repeats = 10`, `alpha = 0.01`, `seed = 0` (folds from
    `rf_folds()` with `pair_seed(seed, r)`, identical to `splsda_tune()`'s).
    A singular Mahalanobis covariance in a fold gives no group (an error)
    instead of stopping. Adds `performance`: the chosen model's errors for
    every prediction rule, each block and both votes (mixOmics' `perf()`).
24. **Plots** (base graphics): `samples` (each block's `plot.ecodive_ord`),
    `diablo` (pairs: scatter above, correlations below), `variables`
    (correlation circle), `loadings` (bars coloured by the group with the
    largest mean), `circos` (arcs, ticks, `xspline()` links coloured by
    `network_sign_col()`). No heatmap (optional in the plan).
25. **Not supported** (documented): missing values (NIPALS), the centroid
    and factorial schemes, `near.zero.var`, `init = "svd.single"`.
26. **Monotone criterion test:** Tenenhaus et al.'s monotonicity holds for
    a fixed L1 radius; with keepX the threshold moves every update, and the
    objective was seen to fall slightly. The test checks it without
    thresholding (where each block update maximizes its terms).
27. **Fixtures:** `data-raw/expected/diablo.r` (mixOmics 6.26.0, the newest
    for R 4.3.3): synthetic 48-sample, 3-group (20/16/12) data with a CLR
    microbiome block, a metabolite block partly driven by it and a host
    block; 7 fit cases (designs 0.1, 1, 0 and a matrix; one block; scale =
    FALSE with Hellinger; unconverged), a predict split (3 distances ×
    votes × 3 components, and a missing block), leave-one-out
    `tune.block.splsda()` for max/BER/weighted, centroids/overall/weighted
    and Mahalanobis/BER/majority, leave-one-out `perf()`, repeated 4-fold
    CV on shared folds (mixOmics' fit + predict per fold), and
    `choice.ncomp`. 60 KB.


## Outcome (from the implementing session's final report)

Item 95, done 2026-12-01. Commit `2551eb20` (work), then a tick commit.

- **Exports:** `diablo()`, `diablo_tune()` (with `print()` / `plot()`),
  `predict.ecodive_diablo()`, `print()`, `plot()` and `as.data.frame()` of
  `diablo()` results. No wrapper registry (several tables).
- **Tests:** CRAN suite 704 (baseline 700), full suite 56,310 (baseline
  55,815; `test-diablo.r` has 495), all passing against an `-O2` install;
  `R CMD check --no-manual --ignore-vignettes`: 3 NOTEs, all from the
  container (rmarkdown and ape unavailable) or existing (installed size).
  Coverage of `R/diablo.r` 99.6% → 100% after the last tests (one
  defensive check marked `# nocov`), `src/diablo.c` 100%.
- **mixOmics 6.26.0** (newest for R 4.3.3): components, weights, Y
  components and weights, explained variance and block weights ≤ 1e-14
  relative on breast.TCGA (identical iteration counts, default and tight
  `tol`) and to the tests' 1e-10 on the 7 fixture cases; selected features
  identical. `predict()`: scores ≤ 3e-14, dummy values ≤ 5e-15, classes
  per block and both votes identical for every distance and component,
  with a block missing. `tune.block.splsda()` leave-one-out errors (three
  rule / measure / vote settings), chosen keepX and per-class errors
  identical (≤ 6e-17); repeated M-fold on shared folds identical;
  `perf()`'s per-block and majority-vote errors identical, weighted vote at
  the last component. `choice.ncomp` reproduced.
- **`pca.c` refactor:** statics → per-table state; 19 results of every
  `pca.c` user `identical()` before and after at `cpus` 1 and 4; their full
  test files pass unchanged.
- **Speed** (1,000 samples; blocks of 5,000 sparse CLR taxa, 500
  metabolites and 2,000 genes; 3 components of 50): 0.25 s (sparse, 4
  threads), 0.29 s dense (0.57 s with 1 thread), vs 2.8 s for
  `block.splsda()`. Tuning (200 samples, two blocks, 3 × 3 combinations, 5
  folds, 2 components): 0.24 s (0.30 s with 1 thread) vs 2.8 s for
  `tune.block.splsda()`.
- **Open:** iteration counts differ from mixOmics' when LAPACK's starting
  signs disagree with ecodive's alignment (decision 7); `perf()`'s weighted
  vote for h < H is not reproduced (decision 17); missing values, the
  centroid / factorial schemes and `init = "svd.single"` are "Later".
