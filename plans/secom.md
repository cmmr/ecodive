# `secom_pearson()`, `secom_distance()`: bias-corrected correlations (SECOM)

**Priority:** 96. **Tier:** port of R code from the Bioconductor package
ANCOMBC (**Artistic-2.0**: verified 2026-11-20 from the DESCRIPTION of the
`devel` branch, version 2.15.1, commit `fe21fa6`; author and copyright
holder Huang Lin). Artistic-2.0 code may be ported with its notices (README
"Licensing"), as `ancombc()` already does. SECOM's code calls three **GPL**
helpers, which are output-only and must be replaced by clean-room
equivalents written from their definitions: `Hmisc::rcorr()`,
`DescTools::Winsorize()` and `energy::dcor.test()` (all GPL ≥ 2, checked
on CRAN on 2026-11-20). Read
[README.md](README.md), then [sparcc.md](sparcc.md) (output structure),
[assoc_network.md](assoc_network.md), and [ancombc.md](ancombc.md) for the
notice pattern.


## What it is

SECOM (Lin, Eggesbø & Peddada 2022) corrects log abundances for
sample-specific biases (differing sampling fractions) and taxon-specific
ones (centring), then estimates sparse correlations. It has two
correlations, the paper's three named estimators:

- **SECOM (Pearson1):** Pearson, sparsified by a cross-validated threshold;
- **SECOM (Pearson2):** Pearson, sparsified by p-value filtering;
- **SECOM (Distance):** distance correlation (any dependence, not only
  linear), with permutation p-values.

It has 195 citations, rising from 19 in 2023 to 67 in 2026 (OpenAlex
2026-11-19). It is the most-cited permissively licensed newer network
estimator.


## Names

- `secom_pearson()` and `secom_distance()`: one function per correlation
  measure, the paper's "Pearson" and "Distance" names (rule 2: base `secom`,
  modifier). ANCOMBC calls them `secom_linear()` / `secom_dist()`. "Pearson1"
  and "Pearson2" are two sparsifications of the *same* estimate, so they are
  `assoc_network()` options, not functions:
  - Pearson1: `assoc_network(x)`, whose default threshold is SECOM's
    cross-validated one;
  - Pearson2: `assoc_network(x, alpha = 0.005, p_adjust = 'none')`.
- **Spearman** (ANCOMBC's `secom_linear(method = "spearman")`; the paper's
  Theorem 2) is not offered at first. **Ask the user**:
  - a separate `secom_spearman()` would follow the one-function-per-variant
    rule;
  - an argument would follow the `mantel(method)` precedent, but it can't be
    called `method` inside `feature_assoc()`.
- No registry alias starts with `sec` (checked 2026-11-20). Both join
  `feature_assoc()` if it is accepted.


## Design

### Signatures

```r
secom_pearson(counts, margin = 1L, pseudocount = 0, bias_counts = NULL,
              winsorize = c(0.05, 0.95), max_bias_corr = 0.5,
              n_thresholds = 100L, n_splits = 10L, clust = NULL,
              seed = 0L, cpus = n_cpus())

secom_distance(counts, margin = 1L, pseudocount = 0, bias_counts = NULL,
               winsorize = c(0.05, 0.95), max_bias_corr = 0.5,
               permutations = 1000L, clust = NULL, seed = 0L,
               cpus = n_cpus())
```

ANCOMBC → ecodive names, with ANCOMBC's defaults:

| ANCOMBC | ecodive |
|:--------|:--------|
| `pseudo = 0` | `pseudocount = 0`: zeros are **missing** (`log(0)` → `NA`, pairwise-complete), as `ancombc2(pseudocount = 0)` already treats them |
| `aggregate_data` vs `data` | `counts` vs `bias_counts`: the biases are estimated from `bias_counts` (default `counts`). ANCOMBC estimates them on the fine table and correlates the aggregated one. The paper wants many taxa (> 50, warned) for the bias estimate. **Name to confirm with the user.** |
| `wins_quant` | `winsorize` |
| `corr_cut` | `max_bias_corr` |
| `thresh_len` | `n_thresholds` |
| `n_cv` | `n_splits`: repeated random splits, not folds |
| `R` | `permutations` |
| `n_cl` | `cpus` |
| `thresh_hard`, `max_p` | `assoc_network(threshold, alpha)` |

Not offered (say so in the docs):

- `prv_cut = 0.5` / `lib_cut = 1000` filtering. Follow `ancombc()`'s
  precedent: the docs show the two lines. Keep **taxa with prevalence ≥
  0.5 first, then samples whose depth over the kept taxa is ≥ 1000**, the
  order of `.data_core()` in `R/ancombc_prep.R`. Fixtures apply the same
  filter.
- `soft = TRUE` (the paper's eq. 12 is soft thresholding; ANCOMBC's default
  is hard).
- `alpha_grid` (default 0).
- The `corr_reg` output (eigenvalue-regularised correlations).
- Several ecosystems in one call (`data = list(gut, tongue)`).
- `tax_level` aggregation.

### Algorithm (ANCOMBC `R/secom_prep.R`, `R/secom_linear.R`, `R/sparse_linear.R`, `R/secom_dist.R`, `R/sparse_dist.R`)

1. **Sample biases** (`.s_diff_est()`; paper eq. 7), on `bias_counts`:
   - \eqn{o = \log(\text{bias\_counts})}, with zeros → `NA` (no pseudocount
     here, whatever `pseudocount` is);
   - centre each taxon over samples (`na.rm`);
   - weight \eqn{w_j = 1/\mathrm{var}_j} (n − 1 divisor, `na.rm`), dropping
     taxa whose weight isn't finite;
   - \eqn{\hat s_i} is the weighted mean of sample i's observed centred
     values. R's `weighted.mean(na.rm = TRUE)` drops the weights of missing
     values too: Σ x w / Σ w over the observed taxa.
   - **Not `ancombc()`'s code.** ANCOM-BC estimates its bias by EM (`src/ancombc.c`);
     SECOM uses this closed-form weighted mean. Reuse `ancombc()`'s input
     handling (`log_ratio_input()`, the sparse per-feature lists of
     `src/proportionality.c`), not its estimator.
2. **Bias-corrected abundances:** \eqn{\hat y_{ij} = (o_{ij} -
   \bar o_{\cdot j}) - \hat s_i}, with \eqn{o = \log(\text{counts} +
   \text{pseudocount})}, zeros → `NA` when the pseudocount is 0.
3. **Winsorise** each taxon to its `winsorize` quantiles (R type 7, over
   non-`NA` values), clamping. Clean room: DescTools is GPL, and clamping is
   all it does here.
4. **Co-occurrence** \eqn{n_{lm}}: the number of samples where both are
   non-`NA`. ANCOMBC warns when any is < 10. Pairs with \eqn{n_{lm} < 2}
   get correlation 0 and p = 1.
5. **Pearson** (`secom_pearson`): pairwise-complete Pearson r on the
   winsorised values, and the two-sided t-test p-value with \eqn{n_{lm}-2}
   df. That is textbook, and it is what `Hmisc::rcorr()` reports.
   **Unverified:** whether rcorr computes in single precision. If its r
   differs from `cor()` beyond 1e-12, match `stats::cor(use =
   "pairwise.complete.obs")` (ANCOMBC uses that for thresholding) and
   compare rcorr's at its own precision.
6. **CV threshold** (`.sparse_linear()` and `.thresh_loss_grid()`; port
   them):
   - The grid is `seq(0, max|r|, length = n_thresholds)`, where the maximum
     is taken over entries ≠ 1.
   - Each of `n_splits` splits takes a random training set of
     \eqn{n_1 = n - \lfloor n/\log n\rfloor} samples, and computes the
     pairwise-complete correlations of both halves.
   - The loss is ½‖hard-threshold(corr₁) − corr₂‖_F over non-`NA` entries,
     including the diagonal, with suffix sums as ANCOMBC does.
   - The chosen threshold is the one with the smallest mean loss (`which.min`:
     the first on ties).
   - Splits come from PCG, one stream per split. ANCOMBC uses doRNG, which
     can't be reproduced.
7. **Distance correlation** (`secom_distance`). Clean room from Székely,
   Rizzo & Bakirov (2007), since energy is GPL.
   - Per pair, on the rows where both are non-`NA` (ANCOMBC first drops
     rows missing x, then those missing y), compute the double-centred
     distance matrices A, B.
   - \eqn{\mathrm{dCov}^2_n = \frac1{m^2}\sum A_{ij}B_{ij}} and
     \eqn{\mathrm{dCor} = \sqrt{\mathrm{dCov}^2/\sqrt{\mathrm{dVar}^2_x
     \mathrm{dVar}^2_y}}}, 0 when a dVar is 0. The paper's Definition 1.
   - p-value: permute y's rows `permutations` times,
     \eqn{\sum A_{ij}B_{\pi i\,\pi j}}, and `perm_p()`. **Unverified:**
     energy's p-value formula (check that the fixtures' p-values are
     multiples of 1/(R+1)) and its index = 1 default.
   - A pair with a single complete row gets 0 / 1, as ANCOMBC.
   - The diagonal is 1.
8. **False-positive filter:** for each taxon, \eqn{\mathrm{cor}(\hat s,
   \hat y_{\cdot j})}, pairwise-complete on the *un-winsorised*
   \eqn{\hat y}. If it is > `max_bias_corr` for **both** taxa of a pair, that
   pair gets r = 0 and p = 1.
9. Taxa stay in input order. ANCOMBC sorts them alphabetically; fixtures
   are reordered to compare.

### C and threads

Steps 1–3 and 8 are O(nD) in R or C. Steps 5 and 7 are pairwise, in C:
- threaded over rows of the packed triangle, with the
  `src/proportionality.c` pattern (per-feature lists, fixed-order sums);
- for distance correlation, an O(m²) workspace per thread;
- PCG permutation streams per pair (pair index), so results are identical
  for any `cpus`.

The CV runs one task per split. Cost of `secom_distance()`: D²/2 × R × m².
Document it (D = 100, n = 200, R = 1000: ~2e11 operations, minutes on 4
cores). Huo & Székely's O(m log m) algorithm is a later optimisation; it
must give bit-identical permutation decisions, or the tolerance in
`perm_p()` must absorb the difference.

### Result (feature-correlation structure from sparcc.md)

An `ecodive_dist` over features, a **similarity**: ANCOMBC's `corr` /
`dcorr` after the false-positive filter. Attributes:

- `method = "secom_pearson"` / `"secom_distance"`;
- `n_samples`;
- for Pearson, `cv_threshold` (ANCOMBC's `thresh_opt`), chosen from the
  data.

Parallel attributes (in the internal `DIST_PARALLEL`; see sparcc.md):
`p_value` (`corr_p` / `dcorr_p`) and `n_pairs` (`mat_cooccur`, used by
`assoc_network_diff()`'s Fisher z). Other attributes:
- `bias`: \eqn{\hat s}, named by sample;
- for Pearson: `cv_error` (mean loss per threshold) and `thresholds`.

The `FEATURE_ASSOCS` registry (see assoc_network.md) marks both as
similarities over features, `fisher_z = TRUE` for `secom_pearson` only,
and `strict = TRUE` for `secom_pearson`: ANCOMBC zeroes |r| **≤** the
threshold, so `assoc_network(threshold = NULL)` must keep |r| **>**
`cv_threshold` here, unlike its usual ≥. Note it in both plans' docs.


## Licensing (as `ancombc()`)

- `R/secom.r` and `src/secom.c` headers carry ANCOMBC's notice ("ANCOMBC:
  Copyright (c) Huang Lin. Licensed under the Artistic License 2.0") and
  the section-4 statement: "C/R port of `.s_diff_est()`, `.abn_est()`,
  `.sparse_linear()`, `.thresh_loss_grid()`, `.sparse_dist()`,
  `secom_linear()` and `secom_dist()` from ANCOMBC <version>; restructured
  for ecodive (threaded C, PCG splits and permutations, clean-room
  replacements for Hmisc, DescTools and energy); see plans/secom.md".
- The user-visible differences go in the Rd's "Differences from ANCOMBC"
  section.
- Add a `Files:` stanza to `inst/COPYRIGHTS` (the Artistic-2.0 text is
  already there) and extend Huang Lin's `Authors@R` comment ("... and
  SECOM").
- **Version:** the devel code (2.15.1) was read for this plan. Port from the
  version used for the fixtures (2.8.1 installs on the R that the `ancombc()`
  fixtures used), after diffing its `secom_*` files against devel. The
  `.thresh_loss_grid()` suffix-sum refactor may be devel-only; the losses
  must agree either way.
- Note a docs/code mismatch in the reference: `thresh_hard` is documented
  as defaulting to 0.3 but defaults to 0 in the code.


## Reference implementations and fixtures

- `data-raw/expected/secom.r` runs ANCOMBC `secom_linear()` /
  `secom_dist()` on two tables (D = 60 with zeros; D = 120, n = 80) with
  `prv_cut`/`lib_cut` matching the pre-filter. It saves `s_diff_hat`,
  `y_hat`, `corr`, `corr_p`, `mat_cooccur`, `cv_error`, `thresh_grid`,
  `thresh_opt`, `corr_th`, `corr_fl`, `dcorr`, `dcorr_p`.
- **Deterministic parity at 1e-10:** `s_diff_hat`, `y_hat`, `corr`,
  `corr_p` (rcorr caveat above), `mat_cooccur`, `thresh_grid` and `dcorr`.
- **CV:** an internal `secom_details()` accepts a split-index matrix. The
  generator calls ANCOMBC's internal `.thresh_loss_grid()` (Artistic, so
  callable and readable) on the same splits. Match `cv_error` at 1e-10 and
  the chosen threshold exactly; `corr_th` / `corr_fl` then follow through
  `assoc_network()`.
- `dcorr_p` matches in distribution only (permutations differ). Check
  exactly with a supplied permutation matrix against a base-R
  implementation of the permutation test.


## Plotting

Follows [README.md](README.md) § "Result attributes and plots".

- Title: `dist_result()` sets `display$title` automatically, "SECOM
  (Pearson)" or "SECOM (distance correlation)".
- `p_value` attribute parallel to the triangle (as in
  [sparcc.md](sparcc.md)), reordered by `clust`.
- Plots: `plot.ecodive_dist()` (similarity scale, from the registry) and,
  via `assoc_network()`, the network plot titled "Association Network of
  SECOM (Pearson)".

## Tests

- Fixtures as above. Identities: dCor = 1 for exact linear pairs and ~0.5
  for \eqn{y = (x-5)^2} (paper, Supplementary Fig. 3, approximate); Pearson
  p-values equal `cor.test()`'s.
- The false-positive filter on a constructed taxon that tracks \eqn{\hat s}.
- Edge cases:
  - a pair with no overlap (0 / 1);
  - all-zero taxa (error, or dropped with a warning; decide);
  - n < 3;
  - D < 50 (warned, as ANCOMBC);
  - `bias_counts` with different samples (error).
- `identical()` for `cpus` 1, 2 and 4; same `seed`, same result.
- Smoke-test lines.


## Docs

One Rd page for both functions. It covers:
- the two biases, and why correcting them matters for correlations
  (the paper's Fig. 1);
- Pearson1/Pearson2/Distance and how to get each with `assoc_network()`;
- the filters to apply first;
- the cost of `secom_distance()`;
- "Differences from ANCOMBC";
- "Same names": none.

NEWS. Add `bias_counts`, `winsorize`, `max_bias_corr`, `n_thresholds` and
`n_splits` to parameter_names.md.


## References

- Lin, H., Eggesbø, M., & Peddada, S. D. (2022). Linear and nonlinear
  correlation estimators unveil undescribed taxa interactions in microbiome
  data. *Nature Communications*, 13, 4946.
  doi:10.1038/s41467-022-32243-x
- Székely, G. J., Rizzo, M. L., & Bakirov, N. K. (2007). Measuring and
  testing dependence by correlation of distances. *Annals of Statistics*,
  35, 2769–2794. doi:10.1214/009053607000000505
- Huo, X., & Székely, G. J. (2016). Fast computing for distance covariance.
  *Technometrics*, 58, 435–447. doi:10.1080/00401706.2015.1054435
- Lin, H., & Peddada, S. D. (2020), for ANCOM-BC; see ancombc.md.


## Decisions made while implementing (item 96, 2026-12-01)

Asked of the user at the start:

1. **Registry: both join `feature_assoc()`**, with the alias `secomlinear`
   (ANCOMBC's `secom_linear()`) for `secom_pearson`. `'SECOM (Pearson1)'`
   matches `secom_pearson` through its name; `'secom'` alone matches all
   three and is an error, as `'spiec_easi'` is. No other registry has a name
   or alias starting `sec` (checked with the README snippet, and in
   `test-assoc_network.r`).
2. **Spearman: a third function, `secom_spearman()`** (one function per
   variant), with the same signature and result as `secom_pearson()`.
3. **`bias_counts`** confirmed as the name.

Made while implementing:

4. **Reference: ANCOMBC 2.4.0** (Bioconductor 3.18, the version that
   installs on R 4.3.3 with Bioconductor 3.18, as the supervising session
   asked; the plan had 2.8.1). Hmisc 5.1-2, DescTools 0.99.54 and energy
   1.7-11 (GPL) were run for their outputs only. The `secom_*` files of
   2.4.0 were diffed against the devel branch (2.15.1, from jsDelivr):
   devel computes the CV loss as **half** the Frobenius norm, with the
   suffix sums of `.thresh_loss_grid()`, and adds `alpha_grid` and
   `corr_reg`; it returns `cor()`'s correlations rather than `rcorr()`'s
   (the same to 1e-16), calls `Winsorize(val = quantile(...))` (the same
   clamp), counts co-occurrences with `crossprod()` (the same counts) and
   takes dCor from `dcor.test()`'s estimates (the same value). The
   estimates and the chosen threshold are the same in both versions.
5. **`cv_error` is 2.4.0's**, the Frobenius norm (devel's is half of it;
   documented).
6. **The cutoff attribute is `threshold`**, not the plan's `cv_threshold`:
   `assoc_threshold()` (item 33) reads `threshold`, so `assoc_network(x)`
   and `assoc_pairs(x)` are Pearson1 with no argument. `thresholds` and
   `cv_error` hold the grid and its mean losses.
7. **Registry rows:** `secom_pearson` (similarity, −1..1, `fisher_z`,
   `strict`), `secom_spearman` (the same, without `fisher_z`: Fisher's z
   variance for Spearman is not 1/(n − 3)), `secom_distance` (similarity,
   0..1, neither; its default network cutoff is the generic 0.3). Titles
   "SECOM (Pearson)", "SECOM (Spearman)", "SECOM (distance correlation)".
8. **What the GPL helpers do, from their outputs** (no source read):
   `rcorr()`'s r equals `cor(use = "pairwise.complete.obs")` (1e-16: it is
   double precision); its P is the textbook two-sided t-test computed as
   `1 - pt()` (2.2e-16 absolute; 0 below about 1e-16), and |r| = 1 gives
   P = 0 even with 2 samples (df 0); its Spearman ranks each pair's common
   samples (midranks), as `cor(method = "spearman")` does. `Winsorize()`
   clamps at the type-7 quantiles of the non-missing values. `dcor()` is
   the V-statistic of Székely et al. (2007) (3e-16); `dcor.test()`'s
   p-values are (1 + k)/(R + 1).
9. **p-values** are `2 * pt(-|t|, n - 2)` (accurate where `1 - pt()`
   underflows), 0 for |r| = 1 (also with 2 samples, as Hmisc), and 1 for
   pairs with fewer than 2 samples or an undefined correlation (as
   ANCOMBC).
10. **Edge cases, as ANCOMBC unless noted:** a pair with fewer than 2
    samples in common is 0 (p 1); with exactly 2, ±1 (p 0); a feature
    constant on a pair's common samples gives `NA` (Pearson, Spearman) or
    0 (distance correlation), p 1. All-zero features are kept (no error):
    their pairs are 0 with p 1, under the co-occurrence warning. When no
    correlation is below 1 in absolute value the grid is all 0 (ANCOMBC's
    `seq()` fails). A sample with no counts in the features used for the
    biases gets an `NA` bias and `NA` values (warning); no usable feature is
    an error. At least 3 samples and 2 features. Warnings: fewer than 50
    bias features (as ANCOMBC), pairs with fewer than 10 samples in common
    or features with fewer than 10 values (as ANCOMBC), `NA` correlations.
11. **Co-occurrence** (`n_pairs`) counts the samples where neither value is
    missing; ANCOMBC's `mat_cooccur` also drops values that are exactly 0
    after winsorising (equal in every fixture). Documented.
12. **ANCOMBC's false-positive filter flags the wrong pairs when the
    feature names aren't sorted** (2.4.0 and devel): `corr_s` is in the
    input order, the correlation matrix in sorted order. ecodive keeps the
    input order and filters the right pairs; the fixtures use sorted names.
    Documented under "Differences from ANCOMBC".
13. **`bias_counts`**: the same samples, matched by name when both tables
    have names (reordered), else by position; read with the same `margin`.
    `pseudocount` applies to `counts` only: the biases always treat zeros
    as missing (ANCOMBC's `.s_diff_est()`).
14. **C (`src/secom.c`)**: `C_secom_prep()` (biases, `y`, winsorised `w`,
    each feature's correlation with the biases; long double sums, R's
    two-pass means), `C_secom_assoc()` (every pair, threaded over the rows
    of the packed triangle, from per-feature lists of non-missing values
    merged per pair), `C_secom_cv()` (per split, each pair's training and
    test correlations in one merge; each feature's sums of r2² and
    (r1 − r2)² bucketed by how many thresholds lie below |r1|, added in
    feature order; the loss at each threshold from prefix and suffix sums:
    no pair is stored), `C_secom_perms()` (a pair's permutations, for the
    tests). Identical for `cpus` 1, 2, 3, 4 and for dense, `Matrix`, `slam`
    and `margin = 2` input (tested).
15. **Random draws:** split s (1, 2, ...) is a partial Fisher–Yates
    shuffle from PCG stream s of `seed` xor a constant; pair k's
    permutations come from PCG stream k (packed, 1-based) of `seed`, each a
    Fisher–Yates shuffle of the identity. A permuted dCor reaches the
    observed one when it is at least dCor − sqrt(eps), as `perm_p()` and
    `cross_assoc()` count. `permutations = 0` gives no p-values.
16. **`assoc_network_diff()` changed:** a result with per-pair sample
    counts (`n_pairs`) no longer stops when one is 3 or less; those pairs
    get `z = NA` (sparse SECOM tables always have some). Scalar `n_samples`
    keep the error.
17. **Not stored:** the bias-corrected abundances (n × D); `secom_details()`
    returns them, with the winsorised values, each feature's correlation
    with the biases, the correlations before the filter, the per-split
    losses and the splits, and takes `splits` (ANCOMBC's, recorded by
    tracing `sample()` in the fixture script).
18. **Spearman's ranks without a sort per pair:** each feature's values are
    sorted once per half (per split), and a pair's midranks are read by
    walking those orders, keeping its common samples: the same numbers as
    ranking the pair's values (bit-identical results; tested against
    `cor(method = "spearman")` with heavy ties), 8× faster on 199 × 519.

### Reference results

- **ANCOMBC 2.4.0**, 7 cases (`tests/full/expected/secom.rds`, 98 KB:
  27 samples × 44 taxa with zeros, as Pearson, Spearman, with the filter
  at 0.3 and winsorising at 0.1/0.9, with pseudocount 1, and as distance
  correlation with 199 permutations; 20 genera of 39 samples with the
  biases from 100 ASVs, Pearson and distance with 99 permutations).
  Largest differences: biases 2.2e-16, bias-corrected abundances 4.4e-16,
  correlations 3.3e-16 (Spearman 5.6e-17, distance correlation 7.8e-16),
  p-values 6.7e-16 (absolute, against Hmisc's `1 - pt()`), CV errors on
  ANCOMBC's own splits 3.8e-16 (relative), threshold grid 2.2e-16;
  co-occurrence counts identical; the same threshold of the grid (its
  value can differ in the last bit); Pearson1 and Pearson2 edge sets
  identical. Distance correlation p-values agree in distribution (fewer
  than 1% of pairs more than 4 SE apart; correlation > 0.97), and are on
  energy's (1 + k)/(R + 1) grid.
- **Base R**: correlations equal `cor()`'s (1e-14), p-values
  `cor.test()`'s (1e-10 relative), the CV losses a direct Frobenius
  computation on the same splits (1e-12), and the distance correlation
  permutation test a base-R one on the same permutations, exactly.
- **Timing** (-O2, this container's 4 cores): 199 samples × 519 taxa
  (4.6% zeros): `secom_pearson()` 2.1 s on 1 thread, 0.7 s on 4;
  `secom_spearman()` 4.9 s, 1.6 s; `secom_distance()`, 188 × 105, 1,000
  permutations: 64 s, 19 s. ANCOMBC 2.4.0 on 94 × 60: `secom_linear()`
  1.4 s (Pearson) and 151 s (Spearman: R-level pairwise ranking, with both
  CV correlation matrices recomputed at each of the 100 thresholds);
  ecodive 0.015 s and 0.036 s. `secom_dist()` on 94 × 30 with 1,000
  permutations: 3.6 s; ecodive 1.3 s on 1 thread.
- **Tests**: `test-secom.r` 274 results (1.3 s); coverage of
  `R/secom.r` and `src/secom.c` 100%. Suites: CRAN 719 (baseline 700),
  full 56,090 (baseline 55,816), all OK; `R CMD check --no-manual
  --ignore-vignettes`: 1 NOTE (installed size, as before).


## Outcome (from the implementing session's final report)

**Item 96, done 2026-12-01.** Commit `86f7b20` (work), then the tick.

- Three functions (the user added `secom_spearman()`), all in
  `feature_assoc()`; `bias_counts` kept as the name.
- ANCOMBC 2.4.0: every deterministic output within 8e-16, thresholds and
  edge sets identical; distance correlation p-values in distribution.
- Speed: 199 × 519, Pearson 2.1 s / 0.7 s (1 / 4 threads), Spearman 4.9 s
  / 1.6 s; distance correlation 188 × 105 with 1,000 permutations 64 s /
  19 s. ANCOMBC: 70× (Pearson) to 4,000× (Spearman) slower; 2.8× for
  distance correlation.
- Tests: CRAN 719, full 56,090 (baselines 700, 55,816), all OK; coverage
  100% of `R/secom.r` and `src/secom.c`.
- Huo & Székely's O(m log m) distance covariance was added afterwards at
  the user's request (see below).


## Follow-up: Huo & Székely's fast distance covariance (2026-12-01, the user's request)

- **Algorithm** (written from Huo & Székely 2016; no energy code read), for
  the V-statistic that energy and ANCOMBC use (the paper's is the
  U-statistic): Σ A·B = Σ a·b − (2/m) Σ aᵢ bᵢ + a.. b.. / m². The row
  sums aᵢ come from prefix sums over the sorted values (long double); the
  cross term Σᵢⱼ |xᵢ − xⱼ||yᵢ − yⱼ| from one pass in x order with a Fenwick
  tree over y's dense ranks holding the count and the sums of y, x and xy
  (plus each rank's own sums, for the samples with equal y, which add
  nothing). Σ A² follows from Σ (x − x̄)² and the row sums. The values are
  centred first. A permutation permutes y's ranks, values and row sums,
  so each costs O(m log m), with O(m) memory (no m × m matrices).
- **Crossover at 60 samples in common**, per pair: below it the direct
  O(m²) sums are faster (times relative to the fast path: 0.63 at m = 30,
  0.76 at 50, 1.03 at 60, 1.46 at 100, 2.3 at 200, 7.5 at 500, 14 at
  1,000). The choice depends only on m, so results stay identical for any
  `cpus`; the direct path's matrices are capped at 59 × 59.
- **Agreement:** the two paths' distance correlations within 7.5e-15 on
  tables of 30 to 1,000 samples (zeros, heavy ties), and every permutation
  p-value identical. A new fixture case, `large_distance` (79 samples, 14
  taxa, 63 to 79 samples per pair), checks the fast path against ANCOMBC:
  2.3e-15. A base-R test checks exact p-values on a table with pairs on
  both sides of 60.
- **Timing:** 188 × 105, 1,000 permutations: 28 s on 1 thread, 7.5 s on 4
  (was 64 s and 19 s); 844 × 40: 22 s and 6.0 s.
