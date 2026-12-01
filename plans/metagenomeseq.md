# `metagenomeseq()` (zero-inflated log-normal, `fitFeatureModel()`) and `metagenomeseq_zig()` (zero-inflated Gaussian, `fitZig()`)

**Priority:** 94 (added 2026-11-28). **Tier:** port (metagenomeSeq
1.56.0, **Artistic-2.0**: keep its notice, document how the port differs)
+ **clean room** for the GPL functions it calls (limma's `lmFit()`,
`eBayes()`, `squeezeVar()`; glmnet's ridge; R's `glm.fit()` and
`density()`). Read [README.md](README.md) (the Artistic-2.0 rules),
[da_test.md](da_test.md), [normalization_factors.md](normalization_factors.md)
(item 76: CSS) and [edger.md](edger.md) (the shared empirical-Bayes code,
`src/ebayes.c`) first.

References checked 2026-11-28:

| Reference | Licence (how verified) | Use |
|:----------|:-----------------------|:----|
| **metagenomeSeq 1.56.0** (Bioconductor 3.24, `metagenomeSeq_1.56.0.tar.gz`, git commit 9b56d2a, 2026-11-23) | **Artistic-2.0**: `DESCRIPTION` "License: Artistic-2.0" (no LICENSE file: Artistic-2.0 is one of R's standard licences). No copyright line in any `R/` file, the README or `inst/CITATION`; the holders are the `DESCRIPTION` authors (Joseph N. Paulson, Nathan D. Olson, Domenick J. Braccia, Justin Wagner, Hisham Talukder, Mihai Pop, Hector Corrada Bravo) | **port source**: `fitFeatureModel.R`, `fitZeroLogNormal.R` (`calcPosComponent`, `calcZeroComponent`, `calcShrinkParameters`, `calcZeroAdjustment`, `calcStandardError`), `fitZig.R` (`.do_fitZig`), `doCountMStep.R`, `doZeroMStep.R`, `doEStep.R`, `getZ.R`, `getPi.R`, `getEpsilon.R`, `getNegativeLogLikelihoods.R`, `isItStillActive.R`, `getCountDensity.R`, `zigControl.R`, `MRcoefs.R`, `calculateEffectiveSamples.R`, `cumNorm*.R` (read in full for this plan) |
| limma 4.0.0 (`lmFit`, `eBayes(legacy = TRUE)`, `squeezeVar`, `duplicateCorrelation`) | GPL (>= 2) (`DESCRIPTION`) | **output-only**; Rd pages read. Written clean room in `src/ebayes.c` (edger.md) |
| glmnet 5.2 (`glmnet(alpha = 0)`: the ridge fits) | GPL-2 (CRAN) | output-only; its vignette and Rd may be read (`src/coda_lasso.c` already follows glmnet's gaussian scaling, from zeroSum's MIT code) |
| R's `glm.fit(family = binomial())`, `density()`, `quantile()`, `p.adjust()` | R is GPL | output-only; `glm.fit()`'s IRLS is already matched by `src/maaslin3.c` (`m3_glm()`, item 49) |
| Matrix `bdiag()` | GPL-2 \| 3 | not needed (a block-diagonal matrix) |
| gss (what `fitTimeSeries()` calls) | GPL (>= 2) | not used (see "Later") |
| Wrench 1.30.0 (normalization Yang & Chen paired with fitFeatureModel) | Artistic-2.0 (normalization_factors.md) | not planned (item 76) |


## What it is

metagenomeSeq (Paulson, Stine, Bravo & Pop 2013) introduced CSS
normalization and a **zero-inflated Gaussian (ZIG) mixture model**:

- **`fitZig()`** (what most papers cite and run): for \eqn{y_{ij} =
  \log_2(c_{ij} + 1)} of raw counts, each zero is either a technical zero
  (a point mass, probability \eqn{\pi_j}, a logistic function of the
  sample's log depth shared by all features) or a draw from the feature's
  Gaussian linear model, whose design includes the CSS scaling
  \eqn{\log_2(s_j/1000 + 1)} as a covariate. An EM algorithm alternates
  weighted least squares per feature (weights = posterior probability
  that a zero is a count zero) with the zero model; limma's moderated
  t-tests (Smyth 2004) on the final weighted fits give the p-values.
- **`fitFeatureModel()`** (the authors' current recommendation: the
  vignette says they "recommend fitFeatureModel over fitZig"): a
  **zero-inflated log-normal** model fitted per feature: a log-normal
  regression of the positive CSS-normalized values (with variances
  shrunk by limma's `squeezeVar()` and coefficients by ridge regression)
  and a logistic regression of presence on the design and the scaling;
  the log fold change is the positive part's coefficient plus an
  adjustment from the presence model, with a delta-method standard error
  (Mills, PhD thesis) and a normal p-value. Two groups only.

**Demand** (retrieved 2026-11-28): Paulson et al. (2013) **1,104 OpenAlex
citations 2022–26** (238, 201, 217, 220, 228; `cites:W2026006003`);
**816 Europe PMC microbiome full-text mentions 2022–26**, query
`(metagenomeSeq) AND (microbiome OR microbiota) AND PUB_YEAR:[2022 TO 2026]`
(514 with `AND ("differential abundance" OR "differentially abundant")`).
By model: `(fitZIG OR "zero-inflated Gaussian") AND (microbiome OR
microbiota) AND PUB_YEAR:[2022 TO 2026]` 161; `(fitFeatureModel OR
"zero-inflated log-normal") AND ...` 84; `(fitTimeSeries) AND ...` 6. Many
mentions are CSS normalization only (`("cumulative sum scaling" OR CSS)
AND metagenomeSeq AND PUB_YEAR:[2022 TO 2026]`: 321), which item 76
covers.

**Benchmark standing (for the docs).** The two models differ sharply:

- **fitZig** has **badly inflated FDR**. Weiss et al. (2017): the only
  method with many false positives on real null data, worse after
  rarefying. Wirbel et al. (2024): observed FDR around 80%. Mallick et
  al. (2021): metagenomeSeq "too liberal". Hawinkel et al. (2019, model
  not stated): did not control FDR, which rose with sample size, though
  it was the most powerful method.
- **fitFeatureModel** does better. Nearing et al. (2022, CSS): no FDR
  problem under random labels (noting this contradicts earlier reports),
  intermediate numbers of hits and consistency. Yang & Chen (2022, with
  Wrench normalization): "overall the best" in their unbalanced setting,
  good FDR control and decent power, with some inflation at 50 taxa and
  on shuffled real data; two groups only. Pelto et al. (2025, CSS with
  p = 0.5): tolerable conflict, 64% replication, but among the least
  sensitive. Wirbel et al. (2024): controlled FDR only with at least 200
  samples per group.

The docs warn strongly on `metagenomeseq_zig()` (pointing to
`metagenomeseq()`, `da_sensitivity()` and the plain tests) and mildly on
`metagenomeseq()` (two groups only, low sensitivity, FDR control needs
large groups in Wirbel's benchmark).


## Names

- **`metagenomeseq()`** = `fitFeatureModel()`, and **`metagenomeseq_zig()`**
  = `fitZig()`. The base name is the package's in lowercase (rule 1), as
  `maaslin3()`, `deseq2()`, `ancombc()`, `edger()`; the variant adds the
  model's own acronym (rule 2), ZIG being how papers name it.
  - Why the bare name goes to `fitFeatureModel()`: it is what the
    authors recommend (vignette, `fitFeatureModel` "our latest
    development"), and what the three benchmarks that label a tool just
    "metagenomeSeq" ran (Nearing, Yang & Chen, Pelto). As with `edger()`
    (the QL test edgeR recommends), the bare name is the recommended
    method and the suffixed name the older variant. Wirbel et al. call
    them "mgs" (fitZig) and "mgs2" (fitFeatureModel), and fitZig is what
    older papers cite, so the docs of both pages say which is which, and
    `da_test()`'s matching sends `'fitZIG'` and `'ZIG'` to
    `metagenomeseq_zig()`.
  - Alternatives considered: `metagenomeseq_ffm()` + `metagenomeseq_zig()`
    (symmetric, but "ffm" is a function-name abbreviation nobody uses;
    rule 4); `metagenomeseq_ziln()` (accurate, but obscure); `fitzig()`
    (reuses metagenomeSeq's function name for a different interface).
    **Ask the user.**
- **`DA_TESTS` rows:**

  | id | name | design | effect | base | zero_free_ok | signed | extra aliases (letters only) |
  |:---|:-----|:-------|:-------|:-----|:-------------|:-------|:-----------------------------|
  | `metagenomeseq` | metagenomeSeq (zero-inflated log-normal) | groups | `log_fc` | e | FALSE | TRUE | `fitfeaturemodel`, `zeroinflatedlognormal` |
  | `metagenomeseq_zig` | metagenomeSeq (zero-inflated Gaussian) | formula | `log2_fc` | 2 | FALSE | TRUE | `fitzig`, `zig`, `zeroinflatedgaussian` |

  `zero_free_ok = FALSE`: both model zeros. `metagenomeseq` letters are a
  prefix of `metagenomeseqzig`, so an exact id match must win (it does:
  `match_da_test()` tries exact ids first). Check `zig` and the others
  with README's snippet. Name strings could also be "metagenomeSeq" and
  "metagenomeSeq ZIG"; keep plot titles readable ("Volcano plot of
  metagenomeSeq (zero-inflated Gaussian)").
- Arguments clear `da_test()`'s rule (`shrink_positive`, `shrink_zero`,
  `css_offset`, `df_method`, `max_iters`, `tol` are not prefixes of
  `counts`, `method`, `groups`, `data`, `formula`).
- "Same names in other packages": none (metagenomeSeq's functions are
  `fitFeatureModel()` and `fitZig()`).


## Design

### Shared inputs

- Raw counts (non-negative; non-integers allowed: metagenomeSeq doesn't
  check), NA an error.
- **CSS** from item 76 (`size_factors(norm = 'css')`, whose
  `norm_factors` attribute is metagenomeSeq's `normFactors`, from
  `cumNormStatFast()`'s percentile, as `cumNorm()`'s default). Library
  sizes are the sample totals (`libSize()` of a new `MRexperiment`). Both
  functions wait for item 76.
- Samples are those of `counts`; to compare two levels of a larger
  grouping, the user subsets (or uses `contrast`, below).

### `metagenomeseq()`: port of `fitFeatureModel()` / `fitZeroLogNormal()`

```r
metagenomeseq(counts, groups, data = NULL, contrast = NULL, margin = 1L,
              norm = 'css', shrink_positive = TRUE, shrink_zero = FALSE,
              alpha = 0.05, p_adjust = 'BH', cpus = n_cpus())
```

- `groups`: two levels (metagenomeSeq stops with "Can't analyze
  currently." for more design columns). `contrast = c(treatment,
  reference)` picks two levels of a larger grouping and drops the other
  samples **before** normalization (as subsetting the `MRexperiment`
  would); without it, more than two levels is an error naming `contrast`.
  The reference is the second level of `contrast`, else `da_design()`'s
  first level (metagenomeSeq: `model.matrix()`'s first level).
- `norm`: `'css'` (default) or any other size-factor norm of
  `size_factors()` (only \eqn{s_j / \mathrm{median}(s)} enters, so the
  factors' scale doesn't matter); Yang & Chen's Wrench is not planned.
- `shrink_positive`, `shrink_zero`: `spos = TRUE`, `szero = FALSE`.
- `alpha`, `p_adjust`: `MRcoefs()`'s `adjustMethod = "fdr"` (BH) and its
  `alpha = 0.1` (only for IHW). ecodive's DA convention is `'holm'`,
  0.05. **Ask the user** (BH proposed, the reference's).
- `B` (permutation p-values) is a later step (`permutations`, `seed` with
  PCG).

**Algorithm** (metagenomeSeq 1.56.0). Notation: \eqn{s_j} size factors,
\eqn{m_{ij} = c_{ij} / (s_j / \mathrm{median}(s))} (`MRcounts(norm =
TRUE, sl = median(nf))`), \eqn{x_j \in \{0, 1\}} the group indicator,
design \eqn{M = [1, x, \log(s_j/\mathrm{median}(s))]} (`mmCount`),
positive design \eqn{M^+ = [1, x]}, \eqn{P_{ij} = 1\{m_{ij} > 0\}}.

1. **Positive component** (`calcPosComponent()`): per feature, least
   squares of \eqn{\log m_{ij}} on \eqn{M^+} over the samples with
   \eqn{P_{ij} = 1} (limma `lmFit(weights = P)`); \eqn{s^2_i = \sum_{P=1}
   r^2 / d_i} with \eqn{d_i} lmFit's residual df ✱ (from outputs: the
   number of positive samples minus 2, and what lmFit reports when that
   is \eqn{\le 0}).
2. **Exclusions:** `zeros2` = features with \eqn{s^2 = 0}; `exclude` =
   `zeros2` ∪ features with at most one positive sample in either group;
   `zeroExclude` = features positive in at least \eqn{n - 3} samples.
3. **Variance mode:** `smode` = the mode of `density(s2)` (R's default
   Gaussian KDE: bandwidth `bw.nrd0`, 512 grid points over the range
   ± 3 bandwidths); `zeros2` features get \eqn{s^2} = `smode`. Only the
   argmax grid point matters, so a direct KDE evaluated on R's grid
   (`seq(from, to, length.out = 512)`) gives the same mode as R's
   binned FFT except at near-ties ✱ (clean room from `?density` and
   `?bw.nrd0`; check on the fixtures, and record any tie).
4. **Shrink positive** (`calcShrinkParameters()`, default on):
   `squeezeVar(s2, df)` over the non-excluded features (excluded ones
   get `smode`); \eqn{\tau} = `var()` of the group coefficient over the
   non-excluded features. With unequal df (the usual case), limma ≥
   3.61.8 runs **`fitFDistUnequalDF1()`**, not Smyth's moments: see
   edger.md's "Shared empirical Bayes" for the risk; equal df use the
   legacy `fitFDist()`. Then, per non-excluded feature, a **ridge
   regression** (`glmnet(y = log m, x = M+, lambda = v_post / (n_i tau),
   alpha = 0)` on its positive samples, \eqn{n_i} of them): glmnet fits
   its own intercept, gives the constant column 0, standardizes \eqn{x}
   (1/n SD) and, for the gaussian family, scales the ridge term by
   \eqn{1/\mathrm{sd}(y)} (as `src/coda_lasso.c` notes). With one
   predictor this has a closed form, \eqn{\hat b = S_{xy} / (S_{xx} (1 +
   \lambda / \mathrm{sd}_y))} with \eqn{S_{xx} = \sum (x - \bar x)^2},
   \eqn{\hat b_0 = \bar y - \hat b \bar x} ✱ (confirm from glmnet outputs
   at 1e-10; glmnet's coordinate descent converges in one pass for one
   standardized predictor, but its `thresh = 1e-7` may stop earlier).
   The fitted \eqn{(\hat b_0, \hat b)} replace the OLS ones; \eqn{s^2}
   becomes \eqn{v_{post}}.
5. **Zero component** (`calcZeroComponent()`): per feature, logistic
   regression of \eqn{P_{ij}} on \eqn{M} (`glm.fit(binomial())`: R's IRLS,
   reused from `m3_glm()`), coefficients \eqn{\beta}, \eqn{s^2_0 = \sum_j
   (P_{ij} - \hat p_{ij})^2 / d} (residual df). Its density mode replaces
   the excluded features' \eqn{s^2_0}.
6. **Shrink zero** (`shrink_zero = TRUE`, off by default): the same with a
   **binomial ridge**, `glmnet(family = "binomial", lambda = 1/(n
   tau_0), alpha = 0, penalty.factor = c(1, 1, 0))` (the scaling column
   unpenalized), skipping `zeroExclude` ∪ `exclude`. No closed form:
   penalized IRLS to convergence, matched to glmnet at its tolerance ✱.
7. **Adjustment factor** (`calcZeroAdjustment()`): with \eqn{M^{(1)}},
   \eqn{M^{(0)}} = \eqn{M} with the group column set to 1 and 0,
   \eqn{\bar p_k = \mathrm{mean}_j\,\mathrm{logit}^{-1}(M^{(k)}_j\beta)};
   \eqn{a = \log(\bar p_1 / \bar p_0)}; `NA` for `exclude`, 0 for
   `zeroExclude`.
8. **Log fold change:** \eqn{\hat\ell = \hat b + a} (natural log).
9. **Standard error** (`calcStandardError()`, after Mills): per
   feature not in `exclude` ∪ `zeroExclude`, with \eqn{p = \mathrm{logit}^{-1}(M\beta)},
   \eqn{p_1, p_0} as above, \eqn{\mu_k = \exp(M^{(k)+} b + s^2/2)}:
   \eqn{I_z = M^\top \mathrm{diag}(p(1-p)) M}, \eqn{I_{ln} = M^{+\top}
   \mathrm{diag}(p) M^+}; if both invert (`qr.solve()` succeeds), the
   covariance is block-diagonal \eqn{(I_z^{-1}, s^2 I_{ln}^{-1}, 2s^4 /
   \sum p)}; the gradient is \eqn{g = (g_0, g_1, g_2, 0, 1, 0)} with
   \eqn{g_0 = \frac{\overline{p_1(1-p_1)\mu_0}}{\overline{p_1\mu_0}} -
   \frac{\overline{p_0(1-p_0)\mu_0}}{\overline{p_0\mu_0}}}, \eqn{g_1 =
   \frac{\overline{p_1(1-p_1)\mu_0}}{\overline{p_1\mu_0}}}, \eqn{g_2 =
   \frac{\overline{M_3 p_1(1-p_1)\mu_0}}{\overline{p_1\mu_0}} -
   \frac{\overline{M_3 p_0(1-p_0)\mu_0}}{\overline{p_0\mu_0}}} (bars:
   means over samples; \eqn{M_3} the scaling column); \eqn{se =
   \sqrt{g^\top \Sigma g}}. Port these exactly as written (including
   \eqn{\mu_0} in both numerators, which is the code's choice). A
   singular information gives `NA`. `zeroExclude`: \eqn{se = \sqrt{s^2}}.
10. **Fallback for `NA` log fold changes** (the `exclude` features): an
    OLS of \eqn{\log(m + 1)} on \eqn{M} (all samples) **over those
    features only**, then `eBayes()` (equal df: the legacy `fitFDist()`),
    \eqn{\hat\ell} = the group coefficient, \eqn{se = \sqrt{\tilde s^2}\,u}.
    The hyperparameters come from the excluded features alone (a quirk:
    port it, say so); with one excluded feature eBayes can't estimate
    them ✱ (reproduce limma's outcome or flag).
11. **Test:** \eqn{z = \hat\ell / se}, \eqn{p = 2(1 - \Phi(|z|))}; then
    `p_adjust` over features (missing left out).

**C:** `src/metagenomeseq.c`. Per-feature passes (steps 1, 4's ridge, 5,
7, 9, 10) thread over blocks of features; the cross-feature steps (the
density mode, `squeezeVar()`'s hyperparameters, \eqn{\tau}) run between
passes, summing in fixed feature blocks, so results are `identical()` for
any `cpus`. No random numbers (until `permutations`).

### `metagenomeseq_zig()`: port of `fitZig()` / `.do_fitZig()`

```r
metagenomeseq_zig(counts, formula = NULL, data = NULL, groups = NULL,
                  margin = 1L, css_offset = TRUE, df_method = 'modified',
                  max_iters = 10L, tol = 1e-4, alpha = 0.05,
                  p_adjust = 'BH', cpus = n_cpus())
```

- Model convention of [da_test.md](da_test.md) (`fitZig(mod = )` takes
  any design: covariates are allowed).
- `css_offset` (`useCSSoffset = TRUE`): add the column
  \eqn{\log_2(s_j/1000 + 1)} ("scalingFactor") to the count design, with
  CSS factors on metagenomeSeq's scale (`normFactors`, item 76's
  `norm_factors`). With `FALSE`, no normalization enters the count model
  (metagenomeSeq expects the user to add their own factors to the design;
  in ecodive, put them in `data` and `formula`).
- `df_method`, `max_iters`, `tol`: `zigControl()`'s `dfMethod =
  "modified"`, `maxit = 10`, `tol = 1e-4` (glossary: `max_iters` is a cap,
  `tol` a tolerance). `verbose` is not ported.
- The zero model is metagenomeSeq's default, \eqn{\mathrm{logit}\,\pi_j =
  \gamma_0 + \gamma_1 \log N_j} (`model.matrix(~1 + log(libSize))`); a
  user `zeroMod` is a later step (`zero_formula`).
- `useMixedModel` (limma's `duplicateCorrelation()`) is not planned.

**Algorithm** (metagenomeSeq 1.56.0), for \eqn{y_{ij} = \log_2(c_{ij} +
1)} (features \eqn{i}, samples \eqn{j}), count design \eqn{X} (rank
\eqn{p}), zero design \eqn{Z}:

1. **Start:** \eqn{z_{ij} = 0.5} for zeros, 0 otherwise; every feature
   active; NLL \eqn{= \infty}.
2. **Repeat while any feature is active and the iteration count is below
   `max_iters`:**
   - **Count M-step** (`doCountMStep()`), active features only: weighted
     least squares of \eqn{y_i} on \eqn{X} with weights \eqn{1 - z_{ij}}
     (`lmFit(weights = 1 - z)`): coefficients, \eqn{\sigma_i} =
     \eqn{\sqrt{\mathrm{WRSS}/(n - p)}} ✱ (lmFit's df: no weight is 0,
     since \eqn{z \le 1 - 10^{-6}}), unscaled SDs. With `'modified'`, the
     df stored for eBayes become \eqn{\sum_j (1 - z_{ij}) - p}, **but
     \eqn{\sigma_i} is not recomputed** (port as is). Standardized
     residuals \eqn{r_{ij} = (y_{ij} - x_j^\top\hat\beta_i)/\sigma_i}.
     Inactive features keep their last fit.
   - **Zero M-step** (`doZeroMStep()`), all features together: per sample
     \eqn{j}, \eqn{\pi_j} = mean of \eqn{z_{ij}} over the features where
     \eqn{c_{ij} = 0}, clamped to \eqn{[10^{-8}, 1 - 10^{-8}]} (\eqn{10^{-8}}
     when sample \eqn{j} has no zeros); OLS of \eqn{\mathrm{logit}\,\pi}
     on \eqn{Z} (`lm.fit()`); residuals \eqn{e_j}, \eqn{\sigma_0 =
     \mathrm{sd}(e) + 10^{-3}}, standardized \eqn{e_j / \sigma_0}.
   - **E-step** (`doEStep()`): \eqn{\hat\pi_j = \mathrm{logit}^{-1}(e_j /
     \sigma_0)} (`getPi()`: the logistic of the standardized
     **residual**, as written); for zeros, \eqn{z_{ij} = \hat\pi_j /
     (\hat\pi_j + (1 - \hat\pi_j)\phi(r_{ij}))}, capped at \eqn{1 -
     10^{-6}}; 0 for non-zeros.
   - `zUsed` bookkeeping (`getZ()`): metagenomeSeq stores it in the
     object's assay data but neither the fit nor the results use it
     (`calculateEffectiveSamples()` reads `z`); not ported.
   - **NLL** (`getNegativeLogLikelihoods()`): \eqn{-\sum_j [(1 -
     z_{ij})\log\phi(r_{ij}) + z_{ij}\log\hat\pi_j + (1 - z_{ij})\log(1 -
     \hat\pi_j)]}; \eqn{\varepsilon_i = (\mathrm{NLL}^{old}_i -
     \mathrm{NLL}_i)/\mathrm{NLL}^{old}_i} (\eqn{\infty} when the old one is
     infinite); a feature stays active while \eqn{\varepsilon_i > }
     `tol` or is non-finite; `NA` deactivates it (`isItStillActive()`).
   - Features with \eqn{\#\{j: 1 - z_{ij} > 0\} \le p} are deactivated
     (never true while every weight is positive, but port it).
3. **Moderated t** (`limma::eBayes(fit, legacy = TRUE)`): Smyth (2004)
   moments with the per-feature df from step 2 (unequal, possibly
   non-integer; legacy explicitly, so **no** `fitFDistUnequalDF1()`
   here), `src/ebayes.c`; \eqn{t_{ik} = \hat\beta_{ik}/(u_{ik}\tilde
   s_i)}, df \eqn{\min(d_0 + d_i, \sum d)}, two-sided p.
4. **Results** per feature × non-intercept, non-scaling design column
   (`MRcoefs(by = k)` for each \eqn{k}); `p_adjust` per covariate over
   features (`MRcoefs()` adjusts one column at a time). Effective samples
   \eqn{\sum_j (1 - z_{ij})} (`calculateEffectiveSamples()`), which the
   vignette recommends filtering on (at least the median: `eff = 0.5`).
   Note `MRcoefs()`'s `eff` filter is overwritten by `valid =
   1:length(padj)` and so has no effect in 1.56.0; ecodive reports
   `n_effective` and lets the user filter, and says so.

**C:** `src/metagenomeseq.c` (same file). Per EM iteration: the count
M-step and E-step thread over feature blocks; the zero M-step's per-sample
means of \eqn{z} are summed over features in fixed feature blocks, added
in block order (independent of `cpus`). Each feature's weighted fit is a
QR of \eqn{W^{1/2}X} (`src/feature_lm.c`). No random numbers.

### Results

- **`metagenomeseq()`**: `c('ecodive_metagenomeseq', 'data.frame')`, one
  row per feature: `feature, log_fc, se, z, adj_factor, p_value,
  p_adjusted, reject, n_positive, flag` (`flag`: "excluded: too few
  positive values" for the fallback fits, "zeroExclude", "singular
  information"). Attributes: `method`, `contrast` (the two levels),
  `norm`, `size_factors`, `tau` (positive and zero), `df_prior`,
  `s2_prior` (from `squeezeVar()`), `smode`, `alpha`, `p_adjust`,
  `log_base = exp(1)`, per feature `mean` (mean log positive value) for
  MA plots.
- **`metagenomeseq_zig()`**: `c('ecodive_metagenomeseq_zig',
  'data.frame')`, rows feature × covariate: `feature, covariate, log2_fc,
  se, t, df_total, p_value, p_adjusted, reject, n_effective`.
  Attributes: `method`, `formula`, `groups`, `design` (with the scaling
  column), `norm_factors`, `zero_coef` (\eqn{\gamma}), `n_iters` (the EM
  iterations run), `converged` (per feature), `df_prior`, `s2_prior`,
  `alpha`, `p_adjust`, `log_base = 2`, per feature `mean` (lmFit's
  `Amean`).
- Printing: `print_table_result`, header from `da_method_name()`.


## Reference implementations

- **Port from:** metagenomeSeq 1.56.0 (Artistic-2.0), the files above.
  File headers (`R/metagenomeseq.r`, `src/metagenomeseq.c`): the
  Artistic-2.0 text, "Copyright (c) Joseph N. Paulson, Nathan D. Olson,
  Domenick J. Braccia, Justin Wagner, Hisham Talukder, Mihai Pop and
  Hector Corrada Bravo (the metagenomeSeq authors)" (the package states no
  other notice), and "C port of fitFeatureModel(), fitZeroLogNormal() and
  fitZig() from metagenomeSeq 1.56.0; restructured for ecodive (the limma,
  glmnet and glm.fit steps they call rewritten from documentation), see
  plans/metagenomeseq.md". `inst/COPYRIGHTS` stanza (as item 76's for
  CSS: one stanza can cover both); `Authors@R`: the metagenomeSeq authors
  (`ctb`, `cph`) if item 76 hasn't added them.
- **Clean room inside the port:** the bodies of `lmFit()`, `eBayes()`,
  `squeezeVar()` (limma), `glmnet()` and R's `density()` / `glm.fit()`
  are not read; their documented behaviour and outputs define ecodive's
  versions (`src/ebayes.c` shared with [edger.md](edger.md); the IRLS from
  `src/maaslin3.c`).
- **Fixtures** (`data-raw/expected/metagenomeseq.r`): metagenomeSeq
  1.56.0, limma 4.0.0, glmnet in a scratch library. Cases: (a) the
  package's `lungData` example (`filterData(present = 30, depth = 1)`,
  `cumNorm(p = 0.5)`, `~ SmokingStatus`), the vignette's own call; (b) a
  sparse simulated 40 × 300 table, two groups; (c) `szero = TRUE`; (d)
  features hitting every exclusion rule (one positive in a group, all
  positive, constant positive values); (e) fitZig with a covariate and
  with `useCSSoffset = FALSE`, `dfMethod = "default"`, a run that hits
  `maxit`. Store `fitZeroLogNormal` components (`logFC`, `adjFactor`,
  `se`, `fitln`, `fitzero`, `tauPos`, `exclude`, `zeroExclude`),
  `pvalues`; for fitZig: `z`, `eb$t`, `eb$p.value`, `eb$s2.prior`,
  `eb$df.prior`, `fit$coefficients`, `fit$df.residual`, `stillActive`,
  `zeroCoef`. The `lungData` dataset is used only by the generator (not
  shipped).
- **Injection:** internal `metagenomeseq_details(z = , squeeze = )` fix
  the EM's weights or the squeezed variances, so later steps compare at
  1e-10 whatever the earlier ones.


## Plotting

Follows [README.md](README.md) § "Result attributes and plots".
[da_plots.md](da_plots.md)'s volcano (default) and MA types for both
(`plot.ecodive_metagenomeseq()`, `plot.ecodive_metagenomeseq_zig(covariate
= NULL)`), forest for the zig (t intervals). Titles from `DA_TESTS`
("Volcano plot of metagenomeSeq (zero-inflated log-normal)"); the inputs
are count tables, so no `display`. Read `alpha`, `log_base`, `reject`,
`mean`.


## Tests

- `metagenomeseq()`: `fitln`, `fitzero`, adjustment factors, SEs, log
  fold changes, p at 1e-10 where the steps are closed form or injected;
  end to end at the agreement `squeezeVar()` reaches (1e-10 with equal df
  and `fitFDist()`; the agreed tolerance with `fitFDistUnequalDF1()`);
  `smode` identical on the fixtures; exclusion sets identical; `reject`
  identical except features within the tolerance of `alpha` (listed).
- `metagenomeseq_zig()`: the EM's \eqn{z}, coefficients, df and
  `stillActive` after each iteration at 1e-12 (no optimiser: every step
  is closed form); moderated t and p at 1e-10.
- `identical()` for `cpus` 1, 2, 4; dense = `Matrix` = `slam`;
  `margin = 2`; `da_test(x, id, ...)` identical to the direct call; the
  aliases `'fitZIG'`, `'ZIG'`, `'fitFeatureModel'`, `'metagenomeSeq'`.
- Edge cases: three groups without `contrast` (error); a feature with no
  zeros (zig: \eqn{z = 0}, an ordinary fit); a sample with no zeros
  (\eqn{\pi = 10^{-8}}); every feature excluded (fallback for all); a
  feature all zero (error or `NA`, as metagenomeSeq ✱); n ≤ p.
- Smoke lines for both.


## Docs

- Rd page(s) in *Differential abundance* (one page for both, or two):
  the two models in a paragraph each; that `metagenomeseq()` is
  `fitFeatureModel()` and `metagenomeseq_zig()` is `fitZig()`; CSS.
- **Warnings:** `metagenomeseq_zig()`: Weiss (2017), Wirbel (2024, ~80%
  FDR), Mallick (2021): inflated false discoveries; prefer
  `metagenomeseq()`, the plain tests, and `da_sensitivity()`.
  `metagenomeseq()`: two groups only; low sensitivity (Pelto 2025); FDR
  control needed large groups in Wirbel (2024).
- **"Differences from metagenomeSeq"** (Artistic-2.0 §4 asks for it):
  every feature reported (flags for the exclusion rules); results for every
  covariate at once (zig); `contrast` subsetting (ffm); `n_effective`
  reported instead of `MRcoefs()`'s (inactive) `eff` filter; the limma,
  glmnet and `density()` steps reimplemented, with the measured agreement;
  NA an error; whichever `squeezeVar()` behaviour is used if it is not
  limma 4's.
- Glossary: `shrink_positive`, `shrink_zero`, `css_offset`, `df_method`
  (new). NEWS; pkgdown.


## Open questions

1. Names: `metagenomeseq()` / `metagenomeseq_zig()` (proposed), or
   `metagenomeseq_ffm()` / `metagenomeseq_zig()`? **Ask the user.**
2. Which first? `metagenomeseq_zig()` needs only the legacy eBayes
   (Smyth 2004, fully published) and is the most cited; `metagenomeseq()`
   is recommended and better behaved but needs `fitFDistUnequalDF1()` to
   match current limma (output-only reconstruction, see edger.md), plus a
   glmnet ridge and R's density mode. **Ask the user** (proposed: both
   together after `src/ebayes.c`, with `metagenomeseq()` matched to limma
   4 if `fitFDistUnequalDF1()` is settled, else to the legacy `fitFDist()`
   with the difference documented).
3. `p_adjust = 'BH'` (metagenomeSeq's) or ecodive's `'holm'`?
   **Ask the user.**


## Later

- `permutations` (fitFeatureModel's `B`): permutation p-values from PCG
  permutations of the group column (`seed`); metagenomeSeq uses R's
  `sample()` and `foreach` (a seed-like difference).
- A user zero model for `metagenomeseq_zig()` (`zero_formula`).
- **`fitTimeSeries()`: not planned.** It fits smoothing-spline ANOVAs
  (gss, GPL) per feature to find time intervals where two groups differ,
  with permutation p-values; 6 Europe PMC microbiome mentions 2022–26,
  and gss's penalized spline fit would be a large clean-room job. ecodive's
  longitudinal functions (`first_differences()`, `volatility()`,
  `feature_volatility()`) cover the common questions.
- Not planned: `fitPA()` (Fisher's exact test of presence), `fitDO()`
  (discovery odds), `fitLogNormal()` (metastats-style permutation t-test),
  `useMixedModel` (limma's `duplicateCorrelation()`).


## References

- Paulson, J. N., Stine, O. C., Bravo, H. C., & Pop, M. (2013).
  Differential abundance analysis for microbial marker-gene surveys.
  *Nature Methods*, 10, 1200–1202. doi:10.1038/nmeth.2658 (1,104 OpenAlex
  citations 2022–26; 816 Europe PMC microbiome mentions; retrieved
  2026-11-28).
- Mills, E. D. *Adjusting for covariates in zero-inflated gamma and
  zero-inflated log-normal models for semicontinuous data*. PhD thesis,
  University of Iowa (Iowa Research Online record
  9983777195602771; the source `calcStandardError()` cites as "ED
  Mills"; year and DOI to be confirmed from the record).
- Smyth, G. K. (2004). Linear models and empirical Bayes methods for
  assessing differential expression in microarray experiments.
  *Statistical Applications in Genetics and Molecular Biology*, 3(1),
  Article 3. doi:10.2202/1544-6115.1027
- Friedman, J., Hastie, T., & Tibshirani, R. (2010). Regularization paths
  for generalized linear models via coordinate descent. *Journal of
  Statistical Software*, 33(1), 1–22. doi:10.18637/jss.v033.i01 (glmnet)
- Nearing, J. T., et al. (2022). *Nature Communications*, 13, 342.
  doi:10.1038/s41467-022-28034-z
- Hawinkel, S., Mattiello, F., Bijnens, L., & Thas, O. (2019). A broken
  promise: microbiome differential abundance methods do not control the
  false discovery rate. *Briefings in Bioinformatics*, 20, 210–221.
  doi:10.1093/bib/bbx104
- Weiss, S., et al. (2017). Normalization and microbial differential
  abundance strategies depend upon data characteristics. *Microbiome*, 5,
  27. doi:10.1186/s40168-017-0237-y
- Yang, L., & Chen, J. (2022). A comprehensive evaluation of microbial
  differential abundance analysis methods: current status and potential
  solutions. *Microbiome*, 10, 130. doi:10.1186/s40168-022-01320-0
- Pelto, J., et al. (2025). *Briefings in Bioinformatics*, 26(2),
  bbaf130. doi:10.1093/bib/bbaf130
- Wirbel, J., et al. (2024). *Genome Biology*, 25, 247.
  doi:10.1186/s13059-024-03390-9
- Mallick, H., et al. (2021). *PLoS Computational Biology*, 17(11),
  e1009442. doi:10.1371/journal.pcbi.1009442
- Kumar, M. S., et al. (2018). Analysis and correction of compositional
  bias in sparse sequencing count data. *BMC Genomics*, 19, 799.
  doi:10.1186/s12864-018-5160-5 (Wrench)


## Decisions made while implementing (item 94)

`metagenomeseq()` and `metagenomeseq_zig()` (2026-12-01).

**The user's answers (one round, at the start):**

- **Names:** `metagenomeseq()` = `fitFeatureModel()`, `metagenomeseq_zig()`
  = `fitZig()`.
- **`squeezeVar()`:** match metagenomeSeq on Bioconductor 3.18 (1.43.0,
  limma 3.58.1), i.e. limma's legacy `fitFDist()` for `fitFeatureModel()`'s
  unequal df, now; document that limma 4 (`fitFDistUnequalDF1()`, item 93)
  differs, and leave the switch for later.
- **`p_adjust = 'BH'`** for both (`MRcoefs()`'s `"fdr"`), `alpha = 0.05`.
- **One Rd page** for both (`?metagenomeseq`), plus one plot page.

**References.** metagenomeSeq 1.43.0 (Bioconductor 3.18) and 1.56.0
(Bioconductor 3.24) were both downloaded: their `R/` directories differ
only in `fitZig.R`'s `eBayes(fit$fit, legacy = TRUE)` (1.56.0), which
limma 3.58.1 does anyway. The port follows 1.56.0; the fixtures come from
1.43.0 + limma 3.58.1 + glmnet 5.2 on R 4.3.3. limma, glmnet and R's GPL
code were never read; everything they do here was settled from their
documentation and outputs:

- **`lmFit(weights = P)`** (0/1 weights, `-Inf` for log 0): least squares
  over the positive samples (as `lm.fit()` on them, identical), aliased
  coefficients `NA`, df = positives minus rank. `calcPosComponent()`'s
  residuals are `NA` wherever a coefficient is (so an aliased fit, positive
  in one group only, has s2 = 0: a `zeros2` exclusion), and a df of 0 gives
  `Inf` or `NaN`.
- **`density()`** drops non-finite values; its bandwidth is `bw.nrd0()`
  (0.9 min(sd, IQR / 1.34) n^-1/5, falling back to the sd, then |x[1]|,
  then 1): ecodive's equals R's in every case tried (3,000 vectors and the
  fallbacks). The mode is taken from the exact Gaussian kernel estimate on
  R's 512-point grid (min - 3 bw to max + 3 bw); R bins the data, so in
  602 of 3,000 random vectors (mostly 2-10 values with two equal peaks) R
  picks another grid point. ecodive's point always has the highest exact
  density. **The mode enters no result**: it only fills in the variances
  of excluded features, which the fallback refits. On the fixtures it is
  identical except case b's positive mode (0.611 vs 0.622). Reported as the
  `smode` attribute.
- **`glmnet(alpha = 0)` (gaussian)** with one predictor and a constant
  column: b = Sxy / (Sxx (1 + lambda / sd_y)) (sd with divisor n), b0 =
  mean(y) - b mean(x); 4e-16 from glmnet. `coefficients(ridge)[colnames(
  positiveMod), ]` picks glmnet's own intercept (the first "(Intercept)"
  row), as the port does. A constant y gives b = 0.
- **`glmnet(family = "binomial", alpha = 0, penalty.factor = c(1, 1, 0))`**
  (`shrink_zero`): the penalty factors are rescaled to sum to 3 (the
  number of columns, the constant one included), so the group column's
  penalty is 1.5 lambda / 2 (b sd_x)^2 on the mean log likelihood (sd with
  divisor n), the scaling column unpenalized, glmnet's own intercept. That
  form matched glmnet to 1e-8-1e-10 on balanced simulations; 1, 2 and 3 as
  the factor didn't. ecodive solves it to convergence by Newton's method
  (gradient < 1e-12); **glmnet stops early** (thresh 1e-7): up to 1e-2 in
  the coefficients of nearly separated features (1e-5 with thresh 1e-14,
  whose gradient is still 9e-9). The fixtures store both runs
  (`ffm_tight()` in the generator runs metagenomeSeq's own functions with
  a `glmnet` that sets `thresh = 1e-14`); the tests compare with the tight
  one (log fold changes and se to 1e-6) and check ecodive's gradient.
- **`glm.fit(binomial())`**: `m3_glm()` (item 49), made non-static and
  declared in `ecodive.h` with its workspace type `glm_work_t` (the only
  change to `src/maaslin3.c`). It matches to ~1e-13 except where presence
  is separated by group (positive in every sample of a group, or in none):
  there glm.fit's IRLS diverges and stops at its iteration cap, and the
  huge coefficients differ at ~1e-6 relative (from rounding on a
  non-converged path). They enter the results only through `tau_zero`
  (`shrink_zero`); the adjustment factors saturate and still agree to
  1e-13. The tests compare zero fits only for unseparated features.
- **fitZig's all-zero features** (sigma 0): residuals 0/0 = `NaN`, so z is
  `NaN` for their zeros. Ported as metagenomeSeq behaves: the zero M-step's
  `mean(na.rm = TRUE)` leaves those z out; `rowSums((1 - z) > 0)` is `NA`,
  so they are never deactivated by it, and their eps is always `Inf` (the
  old NLL is `NaN`, not finite), so they stay active; lmFit() with `NaN`
  weights gives `NA` fits (ecodive leaves out samples with a `NaN` weight
  and gets none left). Their rows are `NaN`, never rejected, and
  `converged` is `FALSE`.
- **`eBayes()`**: `src/ebayes.c` as it is (`ebayes_squeeze()` and
  `C_ebayes_moderate` from R, `eb_squeeze_var(EB_FIT_LEGACY)` from C for
  the two `squeezeVar()` calls and the fallback's `eBayes()`). **No change
  to `src/ebayes.c`.** limma's zero-variance warnings are given with the
  same wording (`mgs_eb_warn()` duplicates `ebayes_squeeze()`'s two
  messages rather than editing `R/limma.r`, which item 93 is changing).

**Made while implementing:**

- **Ported quirks kept:** p = `2 * (1 - pnorm(|z|))` (0 beyond |z| ~ 8.3);
  the fallback's hyperparameters from the excluded features alone (one
  feature: df_prior 0, its own variance); `mu0` in both numerators of the
  standard error's gradient; with `shrink_positive = FALSE`, a feature
  both excluded and in `zeroExclude` keeps its least squares fold change
  with adjustment 0 and se sqrt(s2) (`adjFactor[zeroExclude] = 0` comes
  after `adjFactor[exclude] = NA`), so it isn't refitted; with
  `shrink_zero`, excluded and `zeroExclude` features' zero coefficients are
  `NA` (glmnet isn't run for them); fitZig's sigma isn't recomputed with
  the modified df.
- **`metagenomeseq()`'s groups:** `test_group_values()`; levels are the
  factor's, else radix-sorted; the first is the reference (`model.matrix()`'s);
  `contrast = c(treatment, reference)` keeps those two groups' samples,
  dropped before the size factors (`sf_compute(use = )`), no `NA` pooling.
  At least 4 samples. `norm`: `'css'` (metagenomeSeq's `normFactors` are
  CSS's own factors), `'tmm'`, `'rle'`, `'rle_poscounts'`, `'gmpr'`,
  `'percent'` (normFactors = the size factors); `'none'` is refused (a
  constant scaling column aliases the zero model).
- **`metagenomeseq_zig()`'s design:** `da_design()` (`formula` / `groups`
  convention), plus `scalingFactor` = log2(normFactors / 1000 + 1) from
  `size_factors(norm = 'css')`'s `norm_factors` with `css_offset`; at least
  one more sample than design columns. Zero model `~ 1 + log(libSize)`,
  libSize the sample totals; an empty sample is an error naming it.
  `max_iters` >= 1 (metagenomeSeq with `maxit = 0` fails).
- **Results:** `metagenomeseq()`: `feature, log_fc, se, z, adj_factor,
  p_value, p_adjusted, reject, n_positive, flag` (`flag`: `NA`,
  `"fallback"`, `"zero_exclude"`, `"singular"`); attributes `method`,
  `contrast`, `n`, `norm`, `size_factors`, `norm_factors`, `tau`
  (positive, zero), `df_prior`, `s2_prior`, `smode` (positive, zero),
  `alpha`, `p_adjust`, `log_base`, `mean` (mean log normalized positive
  value). `metagenomeseq_zig()`: `feature, covariate, log2_fc, se, t,
  df_total, p_value, p_adjusted, reject, n_effective`; attributes `method`,
  `formula`, `groups`, `design`, `norm_factors`, `lib_size`, `zero_coef`,
  `n_iters`, `converged`, `df_prior`, `s2_prior`, `s2_post`,
  `df_residual`, `mean`, `alpha`, `p_adjust`, `log_base`. Missing values
  are `NaN`. No `groups` attribute on `metagenomeseq()` (a group method,
  as `da_ttest()`).
- **Registry:** `DA_TESTS` rows `metagenomeseq` ("metagenomeSeq
  (zero-inflated log-normal)", groups, `log_fc`, base e, `zero_free_ok =
  FALSE`, aliases `fitfeaturemodel zeroinflatedlognormal`) and
  `metagenomeseq_zig` ("metagenomeSeq (zero-inflated Gaussian)", formula,
  `log2_fc`, base 2, FALSE, `fitzig zig zeroinflatedgaussian`). No alias
  is a name in any other registry (checked with README's snippet, and in
  the tests); `'metagenome'` is ambiguous (an error naming both);
  `'metagenomeSeq'` and `'metagenomeSeq ZIG'` hit the ids exactly.
- **Plots:** volcano (default), MA, forest (normal intervals for
  `metagenomeseq()`, moderated t for the zig; `conf_level`) and rank, via
  `da_plot()`; titles "Volcano plot of metagenomeSeq (zero-inflated
  log-normal)". Print headers from `da_method_name()`.
- **Licensing:** the Artistic-2.0 text and the metagenomeSeq authors'
  notice (names as in metagenomeSeq's DESCRIPTION, as item 76) head
  `src/metagenomeseq.c` and `R/metagenomeseq.r`; item 76's
  `inst/COPYRIGHTS` stanza now lists both files, with how they differ; the
  seven `Authors@R` entries' comments now name both functions.
- **Internal for tests:** `metagenomeseq_details(counts, ..., zig, squeeze)`
  (the C lists; `squeeze` injects the positive variances in place of
  `squeezeVar()`'s), `C_mgs_density_mode` (mode and bandwidth).
- **Not ported (later):** `B` permutation p-values, a user zero model,
  `useMixedModel`, `fitTimeSeries()`; `fitFDistUnequalDF1()` for
  `metagenomeseq()` once item 93 lands (`eb_squeeze_var(EB_FIT_UNEQUAL_DF1)`
  in `C_metagenomeseq()`'s positive `squeezeVar()` would be the one-line
  switch; the fallback's `eBayes()` has equal df, so legacy either way).


## Outcome (from the implementing session's final report)

- **Landed** in `cc5aec07` (2026-12-01): `metagenomeseq()`
  (`fitFeatureModel()`), `metagenomeseq_zig()` (`fitZig()`),
  `src/metagenomeseq.c` (Artistic-2.0 port + clean-room steps), the
  `DA_TESTS` rows (aliases `fitFeatureModel`, `fitZIG`, `ZIG`; no
  collisions), plots (volcano, MA, forest, rank), print labels; item 76's
  `inst/COPYRIGHTS` stanza and `Authors@R` comments extended. **No change
  to `src/ebayes.c`**; `m3_glm()` in `src/maaslin3.c` lost its `static`
  (declared in `ecodive.h` with `glm_work_t`).
- **Reference matches** (metagenomeSeq 1.43.0, limma 3.58.1, glmnet 5.2,
  R 4.3.3; lungData, a sparse 40 x 300 table, exclusion cases, contrast,
  `norm = 'percent'`): CSS factors exact; exclusion sets identical;
  positive fits 2e-12; zero fits 8e-13 (unseparated features); log fold
  changes 1.5e-13, se 2e-15, p-values 3e-14, BH 3e-14; fitZig coefficients
  3e-12, z after each of 1-3 iterations 7e-15, df / sigma 1e-13, moderated
  t 7e-13, p 2e-14, `stillActive` identical. Not to 1e-10, as documented:
  separated zero fits (glm.fit doesn't converge; ~1e-5), `shrink_zero`
  (glmnet stops early; 1.5e-7 from glmnet at thresh 1e-14, ecodive's
  gradient < 1e-12), and the density mode (exact KDE; differs on case b,
  enters no result).
- **Speed** (one core / four; metagenomeSeq): 100 x 2,000: ffm 0.09 / 0.04
  s (5.6 s), zig 0.15 / 0.07 s (0.8 s); 200 x 10,000: ffm 0.82 / 0.35 s
  (32.1 s), zig 1.11 / 0.68 s (4.7 s). Identical for `cpus` 1, 2, 4;
  dense = dgC = slam = `margin = 2`.
- **Tests:** CRAN suite 684 (baseline 675; +6 here, +3 from item 92),
  full suite 54,768 (`test-metagenomeseq.r` has 390); coverage of the new
  code 100% (`src/metagenomeseq.c` with three `nocov` lines,
  `R/metagenomeseq.r`). `R CMD check --no-manual --ignore-vignettes`: only
  the existing installed-size NOTE. Fixture `metagenomeseq.rds` 292 KB.
- **Open:** `fitFDistUnequalDF1()` for `metagenomeseq()` once item 93 lands
  (limma 4's `squeezeVar()`); `B` permutations, a user zero model,
  `useMixedModel`.


## Switch to `fitFDistUnequalDF1()` (after item 93, 2026-12-01)

The user's request once item 93 landed: `metagenomeseq()` now follows
limma 4. `C_metagenomeseq()`'s three `squeezeVar()` calls go through
`mgs_squeeze()`, which picks, as limma 4's `squeezeVar()` / `eBayes()`
do (and as `limma()` does since item 93), `fitFDist()` when every finite
df is equal and `fitFDistUnequalDF1()` otherwise. In practice only the
positive part's variances (df = positive samples minus 2) use the new
estimator; the zero part (`shrink_zero`, df n - 3), the fallback's
`eBayes()` (df n - 3) and fitZig's `eBayes(legacy = TRUE)` keep
`fitFDist()`. No change to `src/ebayes.c`.

- **Reference:** metagenomeSeq 1.56.0 with limma 4.0.0 (built from source
  on R 4.3.3, with statmod) and glmnet 5.2; the fixture generator now
  requires those versions, and adds case h (every feature positive in
  every sample: equal df, so `fitFDist()`). Matches: log fold changes
  6e-12, se 2e-12, p-values and BH 6e-12 (relative); fitZig unchanged
  (moderated t 4e-13, p 6e-14).
- **What changed against limma 3.58** (the previous fixtures): on the five
  `fitFeatureModel()` cases, p-values moved by up to about half their
  value on some features, and no feature's `reject` (BH at 0.05) changed.
  fitZig's results are the same to 1e-15.
- Docs ("Differences from metagenomeSeq", "Agreement"), NEWS and the C
  header say so.
