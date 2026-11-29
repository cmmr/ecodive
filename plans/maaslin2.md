# `maaslin2()`: per-feature linear models on log-TSS abundances (MaAsLin 2)

**Priority:** 71 (added 2026-11-28). **Tier:** port (Maaslin2 1.28.0,
MIT) for the method; the model fitting it delegates to GPL packages
(glm, lme4/lmerTest, MASS, cplm, pscl, glmmTMB) is **output-only**, and
ecodive already reproduces the LM parts from `maaslin3()`'s work (item 49).
Read [README.md](README.md), [da_test.md](da_test.md) and
[maaslin3.md](maaslin3.md) first; this plan reuses maaslin3's code and
decisions wherever MaAsLin 2 and MaAsLin 3 agree.

> **Scope approved by the user (2026-11-28).** MaAsLin 2 was marked "not
> planned" (compositional.md, "Not planned"; maaslin3.md, "What it is")
> because it is log-TSS regression with no compositional correction. The
> user approved it for the one-stop shop on the same terms as `lefse()`:
> users and reviewers expect it, its weaknesses are documented, and the
> docs point to `da_sensitivity()`, `maaslin3()` and the plain tests.

References checked 2026-11-28:

| Reference | Licence (how verified) | Use |
|:----------|:-----------------------|:----|
| **Maaslin2 1.28.0** (Bioconductor 3.24, `Maaslin2_1.28.0.tar.gz`, git commit 8c2a856, 2026-11-23) | **MIT**: `DESCRIPTION` "License: MIT + file LICENSE"; `LICENSE` "YEAR: 2018 / COPYRIGHT HOLDER: Harvard School of Public Health"; the full MIT text in the header of `R/Maaslin2.R` ("Copyright (c) 2018 Harvard School of Public Health"). The GitHub repo (biobakery/Maaslin2, `master` at 1.15.1) has the same `LICENSE` | **port source** (`R/Maaslin2.R`, `R/fit.R`, `R/utility_scripts.R`; read in full for this plan) |
| metagenomeSeq 1.56.0 `cumNormStat()`, `MRcounts()` (what MaAsLin 2's CSS calls) | **Artistic-2.0** (`DESCRIPTION`) | port source for CSS, via item 76 (see "Normalization") |
| edgeR 5.0.0 `calcNormFactors(method = "TMM")` (MaAsLin 2's TMM) | GPL (>= 2) (`DESCRIPTION`) | output-only; item 76 writes TMM clean room |
| vegan `decostand("total")`, chemometrics `clr()`, car `logit()` (TSS, CLR, LOGIT) | GPL (vegan GPL-2, chemometrics GPL (>= 3), car GPL (>= 2); CRAN) | not needed: one-line formulas, written from MaAsLin 2's own MIT code and the Rd pages |
| `stats::glm(family = gaussian)`, lme4 2.1-0 / lmerTest 3.2-1 (LM, LM with random effects) | GPL | output-only; already matched by `src/feature_lm.c` and `src/feature_lmm.c` (items 29, 49) |
| MASS 7.3-66 `glm.nb()`, cplm 0.7-12.1 `cpglm()`, pscl 1.5.9 `zeroinfl()`, glmmTMB 1.1.15.2 (NEGBIN, CPLM, ZINB, their random-effects versions) | MASS GPL-2 \| 3, cplm GPL (>= 2), pscl GPL-2, glmmTMB **AGPL-3** (CRAN DESCRIPTIONs, checked 2026-11-28) | output-only; later phases only (clean room) |
| statsmodels 0.14 (`NegativeBinomial`, `ZeroInflatedNegativeBinomialP`, `Tweedie`) | **BSD-3** (`LICENSE.txt`: "Copyright (C) 2006, Jonathan E. Taylor ... Copyright (c) 2009-2018 statsmodels Developers") | possible port source for the later count-model phases (its optimisers differ from MASS's and pscl's, so only the likelihoods and derivatives would be ported) |


## What it is

MaAsLin 2 (Mallick et al. 2021) fits, for every feature, a regression of
its (filtered, normalized, transformed) abundance on the metadata, with
optional random effects, and adjusts the coefficients' p-values together
(Benjamini-Hochberg over every feature × coefficient). Its default and
recommended model is a **linear model on log2 of total-sum-scaled (TSS)
abundances**, zeros replaced by half the feature's smallest non-zero
value; a random intercept per subject handles repeated measures. It also
offers CSS, TMM and CLR normalizations, AST and LOGIT transforms, and
count models (compound Poisson, negative binomial, zero-inflated NB).

Its own benchmark found linear models the only family with good FDR
control across designs, TSS the best power/FDR balance among
normalizations, and the count models (NEGBIN, ZINB, CPLM) often badly
inflated (above 75% FDR in some binary-metadata settings). It is
`maaslin3()`'s abundance model without MaAsLin 3's changes: zeros are
kept (replaced) rather than missing, there is no prevalence model, and
there is **no median comparison**, so it is a relative-abundance analysis
with no compositional correction.

**Demand** (retrieved 2026-11-28): Mallick et al. (2021) **2,656 OpenAlex
citations 2022–26** (195, 349, 542, 756, 814 per year; `cites:W3211779138`;
maaslin3.md recorded 2,850 on 2026-11-19, OpenAlex's counts move);
**2,327 Europe PMC microbiome full-text mentions 2022–26**, query
`(MaAsLin2 OR "MaAsLin 2") AND (microbiome OR microbiota) AND
PUB_YEAR:[2022 TO 2026]` (1,586 with `AND ("differential abundance" OR
"differentially abundant")`). It is the most cited DA paper of the period;
LEfSe is mentioned 8.6× as often (19,986 with the same query) and DESeq2
4.5× (10,375).

**Benchmark standing (for the docs).**

- **Nearing et al. (2022, 38 datasets):** run as TSS + AST (MaAsLin 2's
  option, not its default), raw and rarefied. Under random group labels it
  found no significant features in 6 of 8 unfiltered datasets, and both
  workflows were among the most consistent across studies; the authors
  suggest it (rarefied) for users wanting more power at the cost of
  possibly more false positives.
- **Yang & Chen (2022, Microbiome):** TSS-based, so exposed to
  compositional effects: FDR was acceptable only at low signal density in
  the unbalanced setting, though it was among the most powerful in the
  balanced setting and kept FDR within 10% under depth confounding.
- **Pelto et al. (2025, 69 gut datasets):** MaAsLin 2 defaults (TSS +
  LOG) were among the best: low conflict, 77% replication, and among the
  most sensitive of the consistent methods ("MaAsLin2/t-test").
- **Wirbel et al. (2024):** did not run the package, but their LM / LMEM
  gives p-values identical to MaAsLin 2's defaults, and it was among the
  few methods with proper FDR control and high sensitivity, including with
  confounders.
- Hawinkel et al. (2019) and Weiss et al. (2017) predate it (not
  included).

So the default LM is one of the better-behaved DA methods in realistic
benchmarks, but, being relative, it **inflates FDR when many features
shift in one direction** (Yang & Chen 2022), and the count-model options
inflate FDR (Mallick et al. 2021). The docs say both, and point to
`maaslin3()` (its median comparison is the compositional correction),
`da_sensitivity()` and `da_lm()`.


## Names

- **`maaslin2()`**: the package's name in lowercase (rule 1), as
  `maaslin3()`. Users know `Maaslin2::Maaslin2()`. "Same names in other
  packages": Maaslin2 (Bioconductor), the original (`Maaslin2()`, capital
  M).
- **`DA_TESTS` row:** name `MaAsLin 2`, id `maaslin2`, design `formula`,
  effect `coef`, base `2`, `zero_free_ok = TRUE` (the LM models
  transformed abundances; a zero-replaced table is valid input, and then
  the LOG pseudo-count rule simply never fires), signed `TRUE`. No extra
  letters-only aliases (see below).
- **`match_da_test()` changes** (R/da_test.r, `match_da_test()`, the
  `grepl('^maaslin[0-24-9]', digits)` line, ~line 395; and
  `tests/full/test-maaslin3.r` line 186, `expect_error(match_da_test('MaAsLin2'), 'MaAsLin 3')`):
  - The digit-exact step already resolves `'MaAsLin2'`, `'MaAsLin 2'` and
    `'maaslin2'` once the row exists (its id and name both reduce to
    `maaslin2` with digits kept). Narrow the error to `^maaslin[014-9]`
    (MaAsLin 1 and nonsense), worded "ecodive has MaAsLin 2 (`maaslin2`)
    and MaAsLin 3 (`maaslin3`)".
  - **`'maaslin'` without a digit stays `maaslin3`** (the successor), as
    today. Letters-only, both ids reduce to `maaslin`, so add
    `maaslin = 'maaslin3'` to `DA_DIGIT_ALIASES` (matched in the
    digit-exact step, before the ambiguous letters-only lookup) and test
    that `match_da_test('MaAsLin')` is maaslin3 and `'MaAsLin2'`,
    `'MaAsLin 2'`, `'maaslin2'` are maaslin2. **Ask the user** (it could
    instead be an error listing both).
  - Update test-maaslin3.r's line 186 to expect maaslin2, and the
    `da_test()` docs' "(MaAsLin 2 isn't in ecodive)" sentence.
  - Check with README's alias snippet; `maaslin2` is in no other registry.
- Arguments clear the `da_test()` / `da_sensitivity()` rule: none is a
  prefix of `counts`, `method`, `groups`, `data`, `formula`
  (`analysis_method`, `min_*`, `transform`, `standardize` are fine), and
  none is `pseudocounts`, `zeros`, `scale_sds`, `crossed`.


## Design

### Signature (phase 1)

```r
maaslin2(counts, formula = NULL, data = NULL, groups = NULL, margin = 1L,
         norm = 'percent', transform = 'log', analysis_method = 'lm',
         min_abundance = 0, min_prevalence = 0.1, min_variance = 0,
         standardize = TRUE, alpha = 0.05, p_adjust = 'holm',
         cpus = n_cpus())
```

- **Model convention** of [da_test.md](da_test.md): `formula` (fixed
  effects, plus random intercepts written `(1 | subject)`, as
  `maaslin3()` takes them), `groups` = the term of interest, `data`.
  MaAsLin 2's `fixed_effects` (default: every metadata column) and
  `random_effects` become the formula; `reference` becomes factor levels
  (`da_design()`: a factor's own order, else radix-sorted). MaAsLin 2
  requires `reference` for a character variable with more than two levels
  and orders two-level character variables with `factor()` (locale
  collation); say so under "Differences".
- **`norm`** (MaAsLin 2's `normalization`; names as ecodive's `norm`):
  - `'percent'` = **TSS** (default): each sample divided by its total
    **over the features that survive the filters** (MaAsLin 2 filters,
    then normalizes; `vegan::decostand("total")` in `TSSnorm()`).
  - `'clr'` = MaAsLin 2's **CLR**: `chemometrics::clr(x + 1)`, i.e.
    \eqn{\ln(x_{if} + 1) - \frac{1}{D}\sum_f \ln(x_{if} + 1)} over the
    kept features (natural log, pseudo-count fixed at 1, not ecodive's
    `log_pseudocount()` rule; there is no `pseudocount` argument).
  - `'css'` = metagenomeSeq CSS as MaAsLin 2 calls it:
    `cumNorm(p = cumNormStat(obj))` then `MRcounts(norm = TRUE, sl =
    1000)`. **Note:** MaAsLin 2 uses `cumNormStat()`, the slow original,
    not `cumNormStatFast()`, which item 76 ports and `cumNorm()` uses by
    default; they can choose different percentiles (`cumNormStat()`
    builds its reference from every feature's sorted values, zeros
    included, and takes quantiles of the non-zero values at as many points
    as the reference has positive entries). Port `cumNormStat()` (with
    `qFlag = TRUE`) as an internal variant of item 76's CSS code (same
    Artistic-2.0 file, same notices); whichever of item 76 and this plan
    lands first writes `src/norm_css.c`, and this plan adds the variant.
  - `'tmm'` = MaAsLin 2's **TMM**: `edgeR::calcNormFactors(method =
    "TMM")` on the kept features, effective library sizes \eqn{E_i = N_i
    f_i}, then \eqn{x_{if} \bar E / E_i} (\eqn{\bar E} = mean effective
    library size). Uses item 76's TMM factors (`size_factors(norm =
    'tmm')`'s `norm_factors` and `lib_size`), rescaled to MaAsLin 2's
    scale (the constant shifts only intercepts with LOG, but matters for
    the count models).
  - `'none'`.
  - `'css'` and `'tmm'` wait for item 76; until then they error with
    "needs item 76" wording ("not available yet").
- **`transform`** (MaAsLin 2's names, lowercase):
  - `'log'` (default): per feature, zeros replaced by **half the
    feature's smallest positive normalized value**, then \eqn{\log_2}
    (`LOG()`: `replace(x, x == 0, min(x[x > 0]) / 2)`).
  - `'logit'`: `car::logit(x, adjust = 0)`, \eqn{\ln(x / (1 - x))}, with
    non-finite results (x = 0 or 1) set to 0 (`LOGIT()`). ✱ car's
    `percents` default (divide by 100 when max > 1) can't trigger after
    TSS; with `norm = 'none'` and values > 1, check from outputs and
    mirror it or error.
  - `'ast'`: \eqn{\mathrm{sign}(x)\arcsin\sqrt{|x|}}; error if any |x| > 1
    (MaAsLin 2's message).
  - `'none'`.
  - MaAsLin 2's validity rules become errors with its wording: LOGIT and
    AST only with TSS or NONE; transforms other than NONE only with LM and
    CPLM; NEGBIN and ZINB only with CSS, TMM or NONE. **Added:** LOG with
    CLR is an error (MaAsLin 2 allows it, then `log2()` of negative CLR
    values gives NaN and every fit fails).
- **`analysis_method`** (MaAsLin 2's name and values, lowercase): `'lm'`
  only in phase 1; `'cplm'`, `'negbin'`, `'zinb'` are later phases and
  error until then. An argument, not separate functions: MaAsLin 2 (the
  only reference) treats them as options of one method, as `permdisp(type)`.
- **Filters** (MaAsLin 2's names and defaults; on the input values, before
  normalization):
  - keep a feature when the number of samples with value
    \eqn{> } `min_abundance` is \eqn{> n \times} `min_prevalence` (both
    strict, as MaAsLin 2);
  - then keep it when its variance (n − 1) over samples is \eqn{>}
    `min_variance` (so the default 0 drops constant features).
  - Filtered features are **reported** (every feature has rows, as in
    `maaslin3()`), with `NA` results and `flag` "Filtered: min_prevalence"
    or "Filtered: min_variance"; they take no part in TSS, CLR, CSS, TMM or
    the p-value adjustment, so the kept features' results equal
    MaAsLin 2's.
  - **Ask the user:** maaslin3.md left the filters to the user ("Not
    ported"), but MaAsLin 2's default `min_prevalence = 0.1` changes which
    features are normalized together and which are tested, so leaving it
    out makes the defaults disagree with MaAsLin 2 on almost every real
    table. Proposed: keep them, with MaAsLin 2's defaults.
- **`standardize`**: numeric metadata columns centred and scaled to SD 1
  (`scale()`, n − 1), as MaAsLin 2's `dplyr::mutate_if(is.numeric,
  scale)`; that includes 0/1 numeric columns and numeric grouping
  variables of random effects (harmless for a grouping). Same glossary
  meaning as `linda()` and `maaslin3()`.
- **`alpha`, `p_adjust`**: MaAsLin 2's `max_significance` (default
  **0.25**) and `correction` (default `'BH'`). ecodive's DA convention is
  `alpha = 0.05`, `p_adjust = 'holm'`, which maaslin3 adopted
  (maaslin3.md, "Asked of the user"). Proposed: the same here, with the
  docs giving MaAsLin 2's settings. **Ask the user.**
- **Not ported:** files, logging, plots (heatmap, scatter), `save_models`,
  residuals / fitted / ranef outputs, `cores` (→ `cpus`), reading TSV
  files and guessing the input's orientation (ecodive's `margin`).

### Algorithm (read from Maaslin2 1.28.0 `Maaslin2()`, `fit.data()`, `transformFeatures()`, `normalizeFeatures()`)

1. **Align** samples of `counts` and `data` (`match_rows()`); NA in a
   model variable is an error, as in ecodive's other DA methods (MaAsLin 2
   passes `na.action = na.exclude` per fit).
2. **Filter** (above), on the raw input values.
3. **Normalize** the kept features (above).
4. **Standardize** numeric metadata.
5. **Transform** each feature (above).
6. **Fit**, per feature, on all samples:
   - **Fixed effects only:** MaAsLin 2 calls `glm(expr ~ ..., family =
     'gaussian')`, whose summary is `lm()`'s: coefficient, standard error,
     t on the residual df, two-sided p. The design is the same for every
     feature (no missing values), so `src/feature_lm.c` decomposes it
     **once** and each feature is one `flm_fit()` (Q'y), as `da_lm()`
     does; `flm_se()` classical.
   - **Random intercepts:** `lmerTest::lmer(expr ~ fixed + (1 | g))`,
     REML, with `coef(summary())`'s Satterthwaite df and p (MaAsLin 2
     drops the df and t columns). `src/feature_lmm.c`'s `lmm_fit()`
     already matches lmerTest for one random intercept (maaslin3.md:
     coefficients 8.3e-7, p 4.4e-6 against lme4's optimizer, ecodive at
     the exact REML optimum). The design (and grouping) is the same for
     every feature, so `lmm_design_init()` runs once. Phase 1 takes **one**
     random-intercept term, as `maaslin3()`; MaAsLin 2 accepts several
     (`random_effects = "subject,site"`, Mallick et al.'s HMP2 analysis
     used two); several crossed or nested intercepts are a later step that
     needs a general LMM (shared with maaslin3's "Not done").
   - MaAsLin 2 drops the intercept row; the result has one row per
     feature × non-intercept design column.
7. **Adjust:** one `p.adjust(method = p_adjust)` over **all** rows
   (features × coefficients) together, missing p-values left out (R's
   `p.adjust` drops NAs from n), as `fit.data()` does. `reject =
   p_adjusted <= alpha` (MaAsLin 2's `qval <= max_significance`).
8. **Counts:** `n` (samples) and `n_nonzero` (samples with a raw value
   \eqn{> 0}, MaAsLin 2's `N.not.zero`, computed on the raw filtered
   table).

**Failures.** With the same design for every feature, an LM fails only for
a feature that is constant after transformation (zero residual variance:
`glm()` then reports p = NaN; ✱ reproduce what `summary.glm()` gives and
flag "All values are the same"). MaAsLin 2 wraps each fit in
`tryCatch(warning = function(w) return(fit1))` where `fit1` is not yet
assigned, so a warning during a fit should make MaAsLin 2 stop with
"object 'fit1' not found" ✱ (confirm from outputs with a fit that warns,
e.g. a non-converging mixed model); ecodive never stops for one feature:
it flags it ("The mixed model did not converge", maaslin3's wording) and
reports `NA`s, and the docs say so.

### C, threads and determinism

`src/maaslin2.c`, reusing maaslin3's building blocks:

- `da_table_init()` / `da_table_column()` read the table by feature
  (sparse stays sparse); a first pass gives per-sample totals over the
  kept features (long double, feature order, as `src/maaslin3.c` does for
  TSS) and per-feature prevalence and variance for the filters; CLR's
  per-sample mean of \eqn{\ln(x + 1)} over kept features; CSS / TMM
  divisors from item 76's code.
- Threads over blocks of features: normalize, transform (the LOG minimum
  is per feature, so local to the task), then the OLS or LMM fit.
  Each feature is independent; nothing is accumulated across features, so
  results are `identical()` for any `cpus`. No random numbers.
- `pt()` on the main thread for the Satterthwaite p-values, as maaslin3.

### Result

`c('ecodive_maaslin2', 'data.frame')`, one row per feature × non-intercept
covariate, ordered by feature (table order) then covariate (design order)
(MaAsLin 2 sorts by q): `feature, covariate, coef, se, dof, n, n_nonzero,
p_value, p_adjusted, reject, flag`.

- `covariate` is the design column name (`statusCD`), as `da_lm()` and
  `maaslin3()`; MaAsLin 2 splits it into `metadata` and `value`. The docs
  show how to recover them.
- `coef` is in units of the transformed abundance: log2 with `'log'`,
  natural-log ratios with `'clr'` + `'none'`, logits (natural), arcsine
  square roots, or proportions. `dof`: residual or Satterthwaite df (for
  the forest plot's t intervals; maaslin3's `dof_abundance`).
- Attributes: `method = 'maaslin2'`, `formula`, `groups`, `design`,
  `random` (mixed), `norm`, `transform`, `analysis_method`, `alpha`,
  `p_adjust`, `log_base` (2 with `'log'`; `exp(1)` with `'clr'` +
  `'none'` or `'logit'`; `NA` otherwise), `filters` (the three values
  used: results that qualify `reject`'s set of tested features), and per
  feature `mean` (mean transformed abundance), `prevalence`, `resid_sd`,
  `random_sd` (mixed), for the plots.
- Printing: `print_table_result`, header from `da_method_name()`.
- `da_sensitivity()`: the registry's `base` is `'2'` (the default
  transform). With another transform, `da_sensitivity()` should read the
  result's `log_base` attribute rather than the registry (✱ check how it
  reads `base` today and adjust it if needed). maaslin2 has no
  `pseudocount` or `scale_sd`, so `da_sensitivity()` can vary only zero
  replacements (`zero_free_ok = TRUE`).

### Later phases (each only if the user asks; **Ask the user**)

- **Several random intercepts** (`(1 | subject) + (1 | site)`): a general
  REML LMM with Satterthwaite df; shared with maaslin3's "Not done".
- **`'negbin'`**: `MASS::glm.nb()` (fixed effects: alternating
  `theta.ml()` and IRLS, Wald z p-values conditional on theta) and
  `glmmTMB(family = nbinom2)` with random intercepts (Laplace). Clean
  room from the MASS book / Rd and outputs; the NB log-likelihood and
  IRLS can share item 84's (`deseq2()`) or item 99's (edgeR `glmFit`)
  per-feature NB code, whichever lands first. Inputs are normalized
  values, usually non-integer (CSS, TMM), so the likelihood must take
  continuous y (lgamma form).
- **`'zinb'`**: `pscl::zeroinfl(dist = "negbin")` (intercept-only zero
  model in MaAsLin 2's formula; BFGS through R's `optim()`, which can be
  called from R) and `glmmTMB(ziformula = ~1)`; statsmodels'
  `ZeroInflatedNegativeBinomialP` (BSD-3) can supply the likelihood and
  gradient.
- **`'cplm'`**: `cplm::cpglm()` (Tweedie compound Poisson with the index
  p estimated by profile likelihood; the density by Dunn & Smyth's 2005
  series) and `glmmTMB(family = tweedie)`. The largest of the three.
- Mallick et al. (2021) found these models inflate FDR (above 75% in some
  settings), so their docs would carry a stronger warning than the LM's.
  Recommendation: don't build them unless users ask.


## Reference implementations

- **Port from:** Maaslin2 1.28.0 (MIT): `Maaslin2()` (filters, order of
  steps, reference handling, standardization, validity rules),
  `utility_scripts.R` (normalizations and transforms), `fit.R` (model
  calls, intercept dropping, joint BH, failure rows). Headers of
  `R/maaslin2.r` and `src/maaslin2.c`: the MIT text, "Copyright (c) 2018
  Harvard School of Public Health" (the same holder as maaslin3's, already
  credited as `cph` in `Authors@R`); `inst/COPYRIGHTS` stanza (extend
  maaslin3's). CSS's `cumNormStat()` port carries metagenomeSeq's
  Artistic-2.0 notice and the "how it differs" line (README).
- **Fixtures** (`data-raw/expected/maaslin2.r`): Maaslin2 1.28.0 and its
  dependencies in a scratch library under the scratchpad (never the
  user's library), `plot_heatmap = FALSE, plot_scatter = FALSE`, output to
  a temp dir; store `fit_data$results` (feature, metadata, value, coef,
  stderr, N, N.not.zero, pval, qval). Cases: (a) two groups, defaults
  (TSS + LOG, `min_prevalence = 0.1` filtering some features); (b) a
  three-level factor with `reference`, a numeric covariate and a 0/1
  numeric (standardized), filters at 0; (c) CLR + NONE, NONE + AST, TSS +
  LOGIT; (d) a random intercept (12 subjects × 4); (e) CSS + LOG and TMM +
  LOG (after item 76), including a table where `cumNormStat()` and
  `cumNormStatFast()` choose different percentiles; (f) `standardize =
  FALSE`, `correction = 'holm'`. Make sure every case keeps more features
  than covariates and has no exact ties at the transform's minimum.


## Plotting

Follows [README.md](README.md) § "Result attributes and plots".

- `plot.ecodive_maaslin2(x, type = c('volcano', 'forest'), covariate =
  NULL, ...)` through [da_plots.md](da_plots.md)'s helpers, as
  `plot.ecodive_da_lm()`: volcano (default; x = `coef`, labelled with the
  transform) and forest (t intervals from `coef`, `se`, `dof`,
  `conf_level = 0.95`). `covariate = NULL`: the first column of
  `groups`'s term, else the first non-intercept column.
- Title "Volcano plot of MaAsLin 2" (`da_plot_title()`), covariate in the
  subtitle; the input is a count table, so no `display`. Reads `alpha`,
  `log_base`, `reject`.


## Tests

- LM: coefficients, SEs and p at 1e-10 against the fixtures; q-values and
  `reject` identical; `n`, `n_nonzero` identical; the filtered features'
  rows `NA` with their flags, and the kept features' results unchanged by
  the filtered ones' presence (compare with a pre-filtered input and
  filters at 0).
- Random intercept: coefficients at 1e-6, p at 1e-5 (lme4's optimizer
  stops short; ecodive's REML criterion is never worse, as maaslin3's
  tests check).
- Transforms and norms: each against the fixtures; LOG's half-minimum
  rule per feature (a feature whose only non-zero values are equal);
  validity errors with MaAsLin 2's wording; LOG + CLR error.
- `identical()` for `cpus` 1, 2, 4; dense = `Matrix` = `slam`;
  `margin = 2`; `da_test(x, 'maaslin2', ...)` and `da_test(x, 'MaAsLin 2',
  ...)` identical to the direct call; the `match_da_test()` cases under
  **Names**.
- Edge cases: every feature filtered (error naming the filters); one kept
  feature; a feature constant after TSS + LOG; n ≤ number of design
  columns (error, as `da_design()`); NA in `data` (error); a character
  variable with three levels (radix-sorted reference; documented).
- Smoke line: `maaslin2(ex_counts, groups = c('a','a','b','b'),
  min_prevalence = 0)`-style call, class and finiteness only.


## Docs

Rd page in *Differential abundance*:

- What MaAsLin 2 does (filters → normalization → transform → per-feature
  LM, BH over everything), and what the coefficients mean (log2 fold
  change of relative abundance with the defaults).
- **A benchmarks paragraph**, as `lefse()`'s and `deseq2()`'s: good FDR
  control and replicability in Pelto (2025) and Wirbel (2024, as the
  equivalent LM) and consistent results in Nearing (2022); but no
  compositional correction, so FDR rises when many features change in one
  direction (Yang & Chen 2022); the count models (later phases) inflate
  FDR (Mallick 2021). Point to `maaslin3()` (its median comparison),
  `da_sensitivity()` and `da_lm()`.
- **"Differences from Maaslin2"** (MIT asks for no such section, but say
  it for users): every feature reported (filtered ones flagged); NA in
  metadata is an error, not dropped per fit; reference levels by
  `da_design()` (radix order; no `reference` argument, use factor levels);
  one random intercept; a failing feature is flagged instead of stopping
  the run; `alpha` / `p_adjust` defaults (if the user keeps ecodive's);
  LOG with CLR refused; results sorted by feature, not q.
- Glossary (`parameter_names.md` §1): `transform` (maaslin3's, values
  widened), `analysis_method`, `min_abundance`, `min_prevalence`,
  `min_variance` (new).
- `da_test()`'s method table, its matching paragraph, `@seealso`; NEWS;
  pkgdown "Compositional Data" → *Differential abundance*.
- compositional.md and maaslin3.md now point to this plan (edited
  2026-11-28).


## Open questions

1. Keep MaAsLin 2's filters as arguments, with its defaults
   (`min_prevalence = 0.1`)? maaslin3 left filters out. **Ask the user.**
2. `alpha = 0.05`, `p_adjust = 'holm'` (ecodive's convention, as
   maaslin3) or MaAsLin 2's `0.25` / `'BH'`? **Ask the user.**
3. `match_da_test('MaAsLin')` (no digit): maaslin3, as today, or an
   ambiguity error? **Ask the user.**
4. Build the later phases (several random intercepts; NEGBIN, ZINB, CPLM,
   with and without random effects) at all, given their FDR inflation?
   **Ask the user.**


## References

- Mallick, H., Rahnavard, A., McIver, L. J., Ma, S., Zhang, Y., Nguyen,
  L. H., Tickle, T. L., Weingart, G., Ren, B., Schwager, E. H.,
  Chatterjee, S., Thompson, K. N., Wilkinson, J. E., Subramanian, A., Lu,
  Y., Waldron, L., Paulson, J. N., Franzosa, E. A., Bravo, H. C., &
  Huttenhower, C. (2021). Multivariable association discovery in
  population-scale meta-omics studies. *PLoS Computational Biology*,
  17(11), e1009442. doi:10.1371/journal.pcbi.1009442 (2,656 OpenAlex
  citations 2022–26; 2,327 Europe PMC microbiome mentions; retrieved
  2026-11-28).
- Nickols, W. A., et al. (2026). MaAsLin 3. *Nature Methods*, 23(3),
  554–564. doi:10.1038/s41592-025-02923-9
- Nearing, J. T., et al. (2022). Microbiome differential abundance
  methods produce different results across 38 datasets. *Nature
  Communications*, 13, 342. doi:10.1038/s41467-022-28034-z
- Yang, L., & Chen, J. (2022). A comprehensive evaluation of microbial
  differential abundance analysis methods: current status and potential
  solutions. *Microbiome*, 10, 130. doi:10.1186/s40168-022-01320-0
- Pelto, J., Auranen, K., Kujala, J. V., & Lahti, L. (2025). Elementary
  methods provide more replicable results in microbial differential
  abundance analysis. *Briefings in Bioinformatics*, 26(2), bbaf130.
  doi:10.1093/bib/bbaf130
- Wirbel, J., Essex, M., Forslund, S. K., & Zeller, G. (2024). A
  realistic benchmark for differential abundance testing and confounder
  adjustment in human microbiome studies. *Genome Biology*, 25, 247.
  doi:10.1186/s13059-024-03390-9
- Paulson, J. N., Stine, O. C., Bravo, H. C., & Pop, M. (2013).
  Differential abundance analysis for microbial marker-gene surveys.
  *Nature Methods*, 10, 1200–1202. doi:10.1038/nmeth.2658 (CSS)
- Robinson, M. D., & Oshlack, A. (2010). A scaling normalization method
  for differential expression analysis of RNA-seq data. *Genome Biology*,
  11, R25. doi:10.1186/gb-2010-11-3-r25 (TMM)
- Kuznetsova, A., Brockhoff, P. B., & Christensen, R. H. B. (2017).
  lmerTest package: tests in linear mixed effects models. *Journal of
  Statistical Software*, 82(13), 1–26. doi:10.18637/jss.v082.i13
- Dunn, P. K., & Smyth, G. K. (2005). Series evaluation of Tweedie
  exponential dispersion model densities. *Statistics and Computing*, 15,
  267–280. doi:10.1007/s11222-005-4070-y (later CPLM phase)


## Decisions made while implementing (item 71, 2026-11-29)

Asked of the user at the start (one round):

- **Filters: kept, with MaAsLin 2's defaults** (`min_abundance = 0`,
  `min_prevalence = 0.1`, `min_variance = 0`). Filtered features are
  reported with `NaN` results and a flag.
- **`alpha = 0.05`, `p_adjust = 'holm'`** (ecodive's DA convention, as
  maaslin3); the docs and examples give MaAsLin 2's `0.25` / `'BH'`.
- **`match_da_test('MaAsLin')` (no digit) is an ambiguity error**, not
  maaslin3: "matches multiple options: maaslin2, maaslin3". maaslin3's
  `maaslin` alias was removed (both ids reduce to `maaslin` letters-only);
  the haystack keeps only the first entry for a shared prefix, so
  `match_da_test()` widens a match to both whenever the needle is a prefix
  of `maaslin` (`'maas'` too). `'MaAsLin2'`, `'MaAsLin 2'`, `'maaslin2'`
  resolve to maaslin2 through the digit-exact step; `'MaAsLin1'`,
  `'MaAsLin 4'`... error "ecodive has MaAsLin 2 (`maaslin2`) and MaAsLin 3
  (`maaslin3`)". `DA_DIGIT_ALIASES` unchanged.
- **Later phases (several random intercepts, NEGBIN, ZINB, CPLM): only if
  users ask.** `analysis_method = 'cplm' / 'negbin' / 'zinb'` errors,
  naming the FDR inflation (Mallick et al. 2021); not queued in TODO.md.

Settled from Maaslin2 1.28.0's source (MIT) and from the outputs of glm(),
lme4 2.1.0 / lmerTest 3.2.1, vegan's `decostand()`, chemometrics' `clr()`
and car's `logit()` (GPL, run only):

- **Version.** Maaslin2 1.28.0 (Bioconductor 3.24 tarball) installs on R
  4.3.3 as is (`Depends: R (>= 3.6)`), with its dependencies from
  Bioconductor 3.18 (metagenomeSeq 1.43.0, edgeR 4.0.16) and CRAN.
- **TSS of an empty sample**: `decostand("total")` divides by
  `max(total, .Machine$double.eps)` (its `parameters$total` shows
  2.22e-16), so the sample's values stay 0; ecodive does the same (fixture
  case `empty`).
- **CLR** = `log(x + 1)` minus its mean over the sample's kept features
  (natural log), matched to 6e-15.
- **A warning during a fit does not stop Maaslin2** (the plan expected
  "object 'fit1' not found"): with lme4's "Some predictor variables are on
  very different scales" for every feature, Maaslin2 logs "Fitting problem
  for feature i a warning was issued" and reports that fit's results
  (fixture case `scales`, which ecodive matches as the plain mixed case).
- **A feature constant after its transform** (e.g. TSS + NONE of a feature
  that is the same share of every sample): Maaslin2 reports glm()'s noise
  (coef -1.5e-16, p 0.43); ecodive flags "All values are the same" with
  `NaN`. Documented.
- **`car::logit()` of values above 1** reads them as percentages (its note
  "largest value of p > 1 so values of p interpreted as percents", per
  feature column); ecodive errors instead ("needs proportions"), since
  with TSS it can't happen and with NONE it silently rescales one feature
  but not another.
- **CSS percentiles.** No table was found where `cumNormStat()` and
  `cumNormStatFast()` differ: about 700 random tables (6 to 40 samples, 8
  to 400 features, negative-binomial counts with varied prevalence) all
  gave metagenomeSeq's floor, 0.5, for both. The fixture stores both
  percentiles (0.5, 0.5), the CSS factors and normalized table, and edgeR's
  TMM factors for the `css` / `tmm` cases.

Made while implementing:

- **Signature** as planned: `maaslin2(counts, formula = NULL, data = NULL,
  groups = NULL, margin = 1L, norm = 'percent', transform = 'log',
  analysis_method = 'lm', min_abundance = 0, min_prevalence = 0.1,
  min_variance = 0, standardize = TRUE, alpha = 0.05, p_adjust = 'holm',
  cpus = n_cpus())`. `test-wrapper_args.r` passes.
- **`norm`**: `'percent'`, `'clr'`, `'none'`; `'css'` and `'tmm'` error
  "is not available yet" (item 76 had not landed when this item finished;
  see Outcome). MaAsLin 2's own names (`'TSS'`) are not accepted, as in
  maaslin3.
- **Negative values** only with `norm = 'none'` and `transform = 'none'`
  or `'ast'` (AST keeps the sign). `'ast'` with `norm = 'none'` and |x| > 1
  errors with MaAsLin 2's message. `min_abundance` and `min_variance` may be
  any finite number (negative ones keep zeros / constant features, which
  are then flagged), `min_prevalence` in [0, 1].
- **LOG of a feature without a positive value** (only reachable with a
  negative `min_abundance` and `min_variance`): flagged "All values are the
  same" (MaAsLin 2 would take log2(Inf)).
- **Variance filter**: R's `var()` algorithm (long double mean corrected by
  the mean deviation, then the sum of squares), so that ties at
  `min_variance` go the same way.
- **Fits**: one pivoted QR of the design (glm()'s tolerance 1e-11) shared by
  every feature; with `(1 | id)`, `lmm_design_init()` once and
  `lmm_fit()` per feature. A random intercept needs a full-rank design
  (error); an aliased fixed-effects column is reported `NaN` with the flag
  "Aliased: a combination of other design columns" (glm()'s summary drops
  it, so MaAsLin 2 has no row).
- **Result** as planned: `feature, covariate, coef, se, dof, n, n_nonzero,
  p_value, p_adjusted, reject, flag`; flags `'Filtered: min_prevalence'`,
  `'Filtered: min_variance'`, `'All values are the same'`, `'The mixed
  model did not converge'` (unreachable in practice: `lmm_fit()` finds the
  optimum of any full-rank design; marked nocov), and the aliased one.
  `n`, `n_nonzero` and `prevalence` are reported for filtered features too.
  Attributes as planned, with `filters` a named numeric vector, `mean` the
  mean transformed value over all samples, and `log_base` 2 (log), e
  (logit, or clr + none), else NA.
- **Plots**: volcano (default), MA, forest and rank, as maaslin3's
  abundance model (`plot.ecodive_maaslin2(x, covariate, type, labels,
  n_features, conf_level, numerator, denominator, ...)`), the x-axis label
  naming the transform.
- **`DA_TESTS` row**: `MaAsLin 2, maaslin2, formula, coef, 2, TRUE, TRUE`,
  no aliases. `da_sensitivity()` already reads the result's `log_base`
  first, so `norm = 'clr', transform = 'none'` gives e: no change needed.
- **Speed** (4 cores, -O2): 200 samples x 2,000 features, `~ g + age`:
  0.03 s on 1 core; with `(1 | id)` (50 subjects): 0.23 s on 1 core, 0.11 s
  on 4.

Reference results (`data-raw/expected/maaslin2.r`, fixture
`tests/full/expected/maaslin2.rds`, 34 KB; 14 Maaslin2 runs on 7 tables,
12 compared now, `css` and `tmm` stored for later):

- Fixed effects, every normalization and transform (TSS + LOG with the
  default filters, a three-level factor + numeric + 0/1 numeric +
  character with Holm, CLR + NONE, TSS + LOGIT / AST / NONE, NONE + LOG /
  AST / LOGIT / NONE, all three filters at non-default values, an empty
  sample): coefficients 2.1e-13, standard errors 6.1e-16, p and q 2.6e-14
  relative; kept features, `N`, `N.not.zero` and `reject` identical.
- Random intercept (12 subjects x 4; and the same with lme4's scale
  warning): coefficients 2.0e-7, standard errors 3.8e-7, p and q 3.2e-6
  (lme4's optimizer).
- Threads 1, 2, 4, dense, double, `Matrix`, `slam` and `margin = 2`:
  identical, with and without a random intercept, and for CLR.


## Outcome (from the implementing session's final report)

**Item 71, done 2026-11-29.** Commit `47e4c17` (work); this tick.

- Tests: CRAN suite 610, full suite 43,750, all OK (baseline 607 and
  43,448). `R CMD check --no-manual --ignore-vignettes` (LANG=C.UTF-8): one
  NOTE (installed size). Coverage of `R/maaslin2.r` and `src/maaslin2.c`:
  100% (two unreachable C branches marked nocov).
- Maaslin2 1.28.0, 12 cases: fixed effects (every normalization and
  transform it offers but CSS and TMM, the filters, an empty sample)
  coefficients 2.1e-13, SE 6.1e-16, p and q 2.6e-14 relative; kept
  features, N, N.not.zero and `reject` identical. Random intercept
  (lmerTest): coefficients 2.0e-7, SE 3.8e-7, p and q 3.2e-6.
- Threads 1/2/4, dense / `Matrix` / `slam` / `margin = 2`: identical.
- Speed: 200 x 2,000, `~ g + age`: 0.03 s on 1 core; with `(1 | id)`,
  0.23 s on 1 core, 0.11 s on 4.
- **Open:** `norm = 'css'` and `'tmm'` error "not available yet": item 76
  (`size_factors()`, `src/norm_css.c`) had not landed on `main` when this
  item finished. The fixture already holds Maaslin2's `css` and `tmm` runs,
  the CSS factors and normalized table, `cumNormStat()` /
  `cumNormStatFast()` percentiles and edgeR's TMM factors; wiring them is
  `normalize`-side work plus `cumNormStat()` as a variant of item 76's
  percentile step (MaAsLin 2's TMM rescales `x * mean(E) / E_i`, E = N f).
  No table was found where the two CSS percentile functions differ (both
  give the 0.5 floor on ~700 random tables), so that variant can't yet be
  tested against a case where it matters.
- Found: a warning during a fit doesn't stop Maaslin2 (it logs it and
  keeps the fit); `decostand("total")` divides an empty sample by
  `.Machine$double.eps`; `car::logit()` reads values above 1 as
  percentages (ecodive errors instead).


## Follow-up: `norm = 'css'` and `'tmm'` (after item 76, 2026-11-29)

Done by item 76's session, at the user's request, once item 76 had landed.

- **CSS:** `C_maaslin2_fit()` builds the kept features' values by sample
  and calls `css_factors(..., CSS_STAT, ...)` (`src/norm_css.c`, the
  metagenomeSeq port with `cumNormStat()`'s rules); each value is divided
  by normFactor / 1000, as `MRcounts(norm = TRUE)`.
- **TMM:** `tmm_factors()` (new entry point in `src/size_factors.c`) on the
  kept features; each value becomes x / E × mean(E), E = N f, in
  `TMMnorm()`'s order of operations.
- A sample with no counts in the kept features is an error naming it
  (metagenomeSeq's `cumNormStat()` and edgeR both fail on it), as is a
  CSS factor that isn't positive (values below ~1e-15). C raises
  `m2_sample <code> <sample>`; R (`m2_sample_error()`) rewords it with the
  sample's name.
- **Fixture:** a new table `css_p` whose CSS percentile over the kept
  features is **0.607**, above metagenomeSeq's 0.5 floor (found with item
  76's port), with cases `css_p` (`~ grp + age`, defaults) and `tmm_p`
  (`min_prevalence = 0.3`). The fixture script was rerun with Maaslin2
  1.28.0, lme4 2.1.0 and lmerTest 3.2.1 (the versions recorded): every
  existing case, table and normalization is byte-identical. `css_p()` now
  `unname()`s metagenomeSeq's percentile, which carries a quantile name
  ("60.7%") when above the floor.
- **Matches** (relative): `css` coef 6.7e-15, p 7.9e-15; `tmm` coef
  9.6e-15, p 7.1e-15; `css_p` coef 1.3e-13, SE 4e-16, p 1.1e-14; `tmm_p`
  coef 1.8e-13, p 1.1e-14. Identical for `cpus` 1 and 4, dense and sparse.
- `cumNormStat()` and `cumNormStatFast()` agree on `css_p` too (0.607);
  for non-negative tables they build the same reference (see
  normalization_factors.md), so the variant differs only in accepting a
  sample with one non-zero value.

