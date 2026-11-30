# `permanova_power()`, `alpha_power()` (then `dirmult_power()`): power and sample size for microbiome studies

**Priority:** 83 (added 2026-11-28). **Tier:** port (scikit-bio
`skbio.stats.power`, BSD-3; Evident, BSD-3; HMP, Apache-2.0 for phase 2)
+ derived (on `permanova()`'s and the alpha tests' kernels); micropower
(GPL-2) is clean room, docs and outputs only. Read [README.md](README.md)
first.

References checked 2026-11-28:

| Reference | Licence (how verified) | Use |
|:----------|:-----------------------|:----|
| **scikit-bio 0.7.4** (2026-09-21), `skbio/stats/power.py` (1,230 lines) | **BSD-3** (`LICENSE.txt`: "Copyright (c) 2013--, scikit-bio development team"; GitHub API) | **port source** for the subsampling scheme. The module still exists in the current release, with no deprecation notice: `subsample_power()`, `subsample_paired_power()`, `confidence_bound()`, `paired_subsamples()`; `seed` since 0.6.3. Port from 0.7.4 |
| **Evident 0.4.0** (github.com/biocore/evident; QIIME 2 plugin) | **BSD-3** (`LICENSE`: "Copyright (c) 2022, Gibs"; GitHub API) | **port source** for the analytic route: Cohen's d (pooled SD) and f, and the t-test / one-way ANOVA power it takes from statsmodels |
| statsmodels `stats.power` (`TTestIndPower`, `FTestAnovaPower`) | BSD-3 (`LICENSE.txt`) | the formulas Evident calls; base R's `power.t.test()` and `power.anova.test()` compute the same, so nothing needs porting from it |
| **HMP 2.0.1** (La Rosa et al.; CRAN, **archived 2026-05-04**; mirror github.com/cran/HMP) | **Apache-2.0** (`DESCRIPTION`: "Apache License (== 2.0)", via crandb and the mirror) | **port source for phase 2** (`MC.Xmcupo.statistics()`, `Xmcupo.statistics()`, `weirMoM()`, `Dirichlet.multinomial()`; read). Keep the Apache notices (README) |
| micropower 0.4 (github.com/brendankelly/micropower, last push 2015) | **GPL-2** (`DESCRIPTION`) | **clean room**: its README, Rd pages (`bootPower`, `bootDM`, `calcOmega2`, `simPower`) and the paper only |
| MPrESS (github.com/JCVenterInstitute/MPress; Clarke et al. 2023) | GPL-2.0 (GitHub licence API) | output-only, for phase 3's comparison (DMM simulation + PERMANOVA / DESeq2) |
| vegan `adonis2()` | GPL | output-only: p-values of single draws, given the same permutation matrix |


## What it is

Reviewers and funders ask "how many samples do I need?". For microbiome
studies the answer is usually computed by simulation, because the tests
(PERMANOVA on a distance matrix, rank tests on alpha diversity) have no
simple closed-form power:

- **PERMANOVA power** (Kelly et al. 2015, micropower). Take a distance
  matrix with known groups: a pilot study, or one simulated to a target
  effect size ω². Draw n subjects per group from it, run PERMANOVA, and
  repeat. Power at n is the fraction of p-values below α. Kelly's
  effect size is the bias-corrected ω²:

  SS_T = (1/N) Σ_{i<j} d_ij², SS_W = Σ_g (1/n_g) Σ_{i<j in g} d_ij²,
  SS_A = SS_T − SS_W, a groups,

  ω² = [SS_A − (a − 1) SS_W/(N − a)] / [SS_T + SS_W/(N − a)].

- **scikit-bio's `subsample_power()`**: the same Monte Carlo idea for
  *any* test. Draw `counts` observations from each group without
  replacement, `num_iter` times per point and `num_runs` times per curve,
  and power = mean(p < α). `subsample_paired_power()` draws samples
  matched on control categories.
- **Alpha diversity**: Evident (Rahman et al. 2023) estimates Cohen's d
  (two groups) or f (more) from existing data and solves the t-test or
  one-way ANOVA power equations. Rank tests (Wilcoxon, Kruskal–Wallis),
  which microbiome papers use most, need resampling.
- **Dirichlet-multinomial power** (La Rosa et al. 2012, HMP): simulate
  read counts from a Dirichlet-multinomial with each group's mean
  composition π and overdispersion θ, compute a generalized Wald-type
  statistic (Xmcupo) comparing the groups' mean compositions, and count
  how often it exceeds the χ² critical value.
- **DA power**: simulate from a fitted model with chosen fold changes and
  run the DA test (MPrESS simulates from a Dirichlet mixture; ecodive has
  `dmm()`). Phase 3.

**Demand** (retrieved 2026-11-28):

- OpenAlex citations 2022–26 (query form as in TODO.md):
  - Kelly et al. (2015), W2102278586: **280** (59, 41, 39, 59, 82 a year);
  - La Rosa et al. (2012), W2034189943: **109**;
  - IMPACTT investigators (2022, how to obtain good distance matrices for
    power), W4224981545: 38 in all.
- Europe PMC microbiome full-text mentions 2022–26 (each query ends
  `AND (microbiome OR microbiota) AND PUB_YEAR:[2022 TO 2026]`):

  | Query (before that suffix) | Hits |
  |:---------------------------|-----:|
  | `("power analysis" OR "sample size calculation") AND (PERMANOVA OR "beta diversity")` | **1,386** |
  | `("power analysis" OR "sample size calculation" OR "sample size estimation") AND PERMANOVA` | 910 |
  | `("power analysis" OR "sample size calculation" OR "sample size estimation") AND ("alpha diversity")` | **1,398** |
  | `("power analysis" OR "sample size calculation" OR "power calculation")` | 8,005 (mostly generic G*Power statements) |
  | `("power analysis" OR "sample size") AND ("differential abundance") AND (simulation)` | 324 |
  | `("Kelly" AND PERMANOVA AND power)` | 222 |
  | `(micropower OR "MicroPower")` | 52 |
  | `("HMP" AND "Dirichlet-multinomial" AND power)` | 32 |
  | `("subsample_power" OR "skbio.stats.power")` | 0 |

  Many mentions are statements that no power analysis was done, which is
  itself the gap. Baseline: `"Bray-Curtis"` 28,978.

**Why ecodive helps.**

- Every reference loops in an interpreted language: skbio calls a Python
  test per draw; micropower calls R's PERMANOVA per bootstrap. Each draw
  is independent, which suits threaded C.
- PERMANOVA power needs draws × permutations × O(N²); ecodive can share
  one packed d² triangle across all of them.
- Determinism for any `cpus` comes from per-draw PCG streams. None of the
  references can parallelize reproducibly (skbio takes one generator,
  shared sequentially).
- micropower is GPL, unmaintained since 2015 and not on CRAN; HMP was
  archived from CRAN in 2026.


## Names

- **`permanova_power()`**: a companion of `permanova()` (rule 2), so they
  sort together. "PERMANOVA power" is how papers say it.
- **`alpha_power()`**: power of the `alpha_test()` family. A plain
  function, not in `ALPHA_TESTS` (it returns a power table, not a test);
  its `test` argument takes an `ALPHA_TESTS` id through
  `match_alpha_test()`.
- **Phase 2: `dirmult_power()`** (HMP's Dirichlet-multinomial power).
  **Ask the user**: `dirmult_` reads like `dirmult_ttest()` /
  `dirmult_lm()` (ALDEx-style DA), which this is not; alternatives are
  `hmp_power()` or `composition_power()`.
- **Phase 3: `da_power()`**: power of any `da_test()` method by simulation.
- No other package attached in microbiome work exports these names
  (`pwr` uses `pwr.t.test()` etc.). No registry alias starts with `power`
  (check with README's snippet when implementing).


## Design

### Phases

1. **`permanova_power()`** (pilot distance matrix, one grouping factor)
   and **`alpha_power()`** (analytic t / ANOVA, and resampling for any
   two-group or k-group alpha test). This is what users ask for most.
2. **`dirmult_power()`**: port of HMP's Monte Carlo Xmcupo power, with
   π and θ estimated from pilot counts (or given).
3. **`da_power()`** and **simulated distance matrices** for
   `permanova_power()` without a pilot (Kelly's simulation). See "Later".

### `permanova_power()`

```r
permanova_power(dm, groups, data = NULL, sizes = NULL, n_draws = 500L,
                alpha = 0.05, permutations = 999L, replace = FALSE,
                conf_level = 0.95, seed = 0L, cpus = n_cpus())
```

- `dm`, `groups`, `data`: as `permanova()` (`test_groups()`). One factor;
  formulas and `strata` are "Later".
- `sizes`: the subjects **per group** to evaluate. A vector means the
  same n in every group; a matrix has one column per group level (named
  by level) for unequal designs, as skbio's `ratio` and micropower's
  `subject_group_vector` allow.
  - Default `NULL`: 10 evenly spaced whole numbers from 3 to the
    smallest group's size (to twice it with `replace = TRUE`).
  - skbio's grid (`np.arange(min_counts, min(max_counts, largest),
    counts_interval)`) leaves out its upper end; ecodive's includes it.
    Say so.
  - **Ask the user** about the name `sizes`.
- `n_draws`: draws per size. skbio uses `num_iter = 500` per run, 10
  runs; micropower `boot_number = 100`. Default 500 (one run; the Monte
  Carlo error is reported instead of skbio's spread over runs).
- `replace`:
  - `FALSE` (skbio's `subsample_power()`): draws without replacement, so
    a size can't exceed its group;
  - `TRUE` (micropower's `bootDM()`): a bootstrap, where repeated
    subjects get distance 0 to their copies, as duplicating a row of a
    square matrix does.

  Duplicates inflate power, which the IMPACTT investigators (2022)
  discuss for micropower-style estimates. **Ask the user** about the
  default; recommended `FALSE`, with `TRUE` documented as micropower's
  bootstrap.
- `permutations`: per draw, as `permanova()`. p = (1 + #{F_b ≥ F})/(B + 1)
  (`perm_p()`). Power = the share of draws with **p < α** (skbio's
  strict `<`; Kelly's "P below the threshold").

**Algorithm (C, `src/permanova_power.c`):**

1. Square the distances once into the packed triangle; one pass over
   all n gives the pilot's F, R² and ω² (reported, so users see the effect
   size their pilot implies).
2. Tasks are (size s, draw b) pairs, numbered k = (s − 1) · n_draws + b.
   Each task gets PCG stream `pair_seed(seed, k)`:
   - it draws each group's subjects (partial Fisher–Yates without
     replacement, or uniform with replacement);
   - it builds a local index of positions into the packed triangle (copies
     of one subject read d = 0);
   - it runs a one-way PERMANOVA serially. SS_T is fixed. SS_W for the
     observed labels and for each of the B label permutations (drawn on
     the same stream, `perm_source`-style) uses the within-group sums of
     `src/group_kernel.h`.
   - It records p, F, R² and ω².
3. Tasks run through `run_parallel()` (threads over tasks, none inside a
   task). Per-size summaries are taken after all threads finish, in draw
   order, so results are identical for any `cpus`.
4. Cost: Σ_s n_draws · (B + 1) · N_s². Example: 10 sizes, 500 draws,
   999 permutations, N up to 60: about 1e10 steps. Document it, with a
   tip: fewer `permutations` (199) are enough when α = 0.05.

The internal hook `draws =` (a list of index vectors per task) and a
permutation matrix let tests check single draws exactly against
`permanova()` and `vegan::adonis2()`.

### `alpha_power()`

```r
alpha_power(x = NULL, groups = NULL, data = NULL, test = 'ttest',
            effect_size = NULL, sizes = NULL, power = NULL, alpha = 0.05,
            analytic = NULL, n_draws = 1000L, conf_level = 0.95,
            seed = 0L, cpus = n_cpus())
```

- `x`: alpha diversity values (a vector, or a matrix or data frame with
  a column per metric, as `alpha_test()`), with `groups` / `data`. It may
  be `NULL` when `effect_size` is given (planning with no pilot; analytic
  only).
- `test`: an `ALPHA_TESTS` id. Phase 1 supports `alpha_ttest` and
  `alpha_wilcoxon` (two groups) and `alpha_kruskal` and one-way `alpha_lm`
  (k groups). `alpha_cor` and models with covariates are "Later".
- `analytic` (glossary: as `rarefaction_curve()`'s): `NULL` = the closed
  form where the test has one (t-test, one-way ANOVA), else resampling;
  `TRUE` = closed form or an error; `FALSE` = resample.
- `effect_size`: Cohen's d (two groups) or f (k groups). Default:
  estimated from `x` (Evident):
  - d = |x̄₁ − x̄₂| / s_pooled, with s_pooled² = Σ_g (n_g − 1) s_g² /
    (N − k);
  - f = sqrt(Σ_g (n_g/N)(x̄_g − x̄)²) / s_pooled.
- `sizes`: per-group n (default as above); or `power` (one target, e.g.
  0.8) to **solve** for the per-group n (analytic only).

**Analytic route** (exactly base R's, so no dependency):

- **Two groups:** Student's t power, two-sided with both tails
  (`power.t.test(strict = TRUE)`), df = 2n − 2, ncp = d √(n/2).
  - Unequal sizes: ncp = d √(n₁n₂/(n₁ + n₂)), df = n₁ + n₂ − 2
    (statsmodels' `ratio`).
  - Welch has no exact closed form. The analytic route uses the pooled
    t-test for `alpha_ttest` whatever its `var_equal`, and the docs say
    so.
- **k groups:** the one-way F power, df₁ = k − 1, df₂ = N − k, ncp =
  f² N (statsmodels' `FTestAnovaPower`; equal to `power.anova.test()`).
- **Solving for n:** `uniroot()` on continuous n, then `ceiling()`.
  Evident reports the total for two groups as `ceiling(n₁) * 2`; ecodive
  reports per-group n and the total.

**Resampling route** (skbio's `subsample_power()` scheme): for each size,
`n_draws` draws of that many values per group from `x` (without
replacement; `"ind"` mode), each tested, with power = mean(p < α).

- Efficiency: with fixed sizes, the draws of one size form an n_draws ×
  (sizes × k) table whose columns are in a fixed group order, so the
  existing per-feature C kernels behind `alpha_wilcoxon()` /
  `alpha_kruskal()` (the `da_*` kernels) test **all draws at once**,
  treating each draw as a feature. That reuses their threads and exact
  p-values (normal approximation with ties, or exact, as each test does).
- Each draw's indices come from PCG stream `pair_seed(seed, k)`; the
  draws are built in R or C before the kernel call, so results are
  identical for any `cpus`.
- skbio's `"matched"` mode (paired draws) and
  `subsample_paired_power()` (control categories) are "Later".

### Result (both functions)

A data frame of class `c('ecodive_power', 'data.frame')`, one row per
size (and per metric, with a leading `metric` column, for a
multi-column `x`):

- `size` (per group; with unequal sizes, one `n_<level>` column per
  group), `n_total`;
- `power`, with `lower` and `upper` (the Wilson interval at
  `conf_level` over the draws; `NA` for the analytic route);
- `permanova_power()` only: `statistic` (mean pseudo-F), `r_squared` and
  `omega_squared` (means over draws).

Attributes (rule 1):

- `method` (`'permanova_power'`, `'alpha_power'`);
- `alpha`, `n_draws`, and `permutations` / `replace` (they qualify
  `power`);
- the pilot's effect sizes: `statistic`, `r_squared`, `omega_squared`
  (PERMANOVA), or `effect_size` with `effect_type` (`'cohen_d'`,
  `'cohen_f'`);
- `test` (alpha);
- `power_target` and `size_required` when `power` was given;
- `display`.

Print with `print_table_result` and a header ("PERMANOVA power at α =
0.05; pilot ω² = 0.08"). Add a header label to `print_df_label()`.

### Phase 2: `dirmult_power()` (port of HMP 2.0.1, Apache-2.0)

```r
dirmult_power(counts = NULL, groups = NULL, data = NULL, pi = NULL,
              theta = NULL, depths = NULL, sizes = NULL, n_draws = 1000L,
              alpha = 0.05, margin = 1L, seed = 0L, cpus = n_cpus())
```

- Parameters per group: π_g = the group's pooled proportions, and θ_g =
  Weir & Hill's moment estimate (`weirMoM()`):
  - MSP = (n − 1)⁻¹ Σ_i N_i Σ_j (p̂_ij − π_j)²;
  - MSG = (Σ_i N_i − n)⁻¹ Σ_i N_i Σ_j p̂_ij(1 − p̂_ij);
  - n_c = (Σ N_i − Σ N_i²/Σ N_i)/(n − 1);
  - θ = (MSP − MSG)/(MSP + (n_c − 1) MSG).

  These come from pilot `counts`, or `pi` (a groups × features matrix)
  and `theta` (one per group) are given. `depths`: the reads per
  simulated sample (one value, a vector to cycle, or the pilot's depths).
- Each draw simulates each group's `sizes` samples as Dirichlet-
  multinomial with shape π (1 − θ)/θ: a Dirichlet from the PCG Gamma
  sampler `rng_gamma()` that `dirmult_ttest()` uses, then a multinomial
  (`rng_multinom()` in `src/rng_binomial.c`, the NumPy port that
  `hill_extrapolation()` uses). It re-estimates π̂
  (zeros replaced as HMP does: 1/(2(N + 1)), taken off the non-zero
  shares) and θ̂, and computes
  - Xmcupo = Σ_g Σ_j (π̂_gj − π̂₀j)² / (π̂₀j x_g), with x_g = (θ̂_g(Σ N_i²
    − Σ N_i) + Σ N_i)/(Σ N_i)² and π̂₀ = Σ_g π̂_g/x_g / Σ_g 1/x_g;
- and power = the share of draws above the χ² critical value.
- **Reference quirks** (from HMP's source, which may be read):
  - **Degrees of freedom:** `MC.Xmcupo.statistics()` uses K(J − 1)
    (`length(group.theta) * (numTaxa - 1)`) while `Xmcupo.sevsample()`'s
    test uses (K − 1)(J − 1). **Ask the user**: match HMP's power
    (K(J − 1), conservative) or use the test's own df?
  - **Pseudo-count:** HMP returns (#exceed + 1)/(numMC + 1) and calls it
    a "pval". ecodive reports #exceed / n_draws, and the fixtures
    convert.
- Fixtures: HMP 2.0.1 from the CRAN archive. Exact in distribution only
  (R's RNG); the deterministic parts (Xmcupo, `weirMoM()`, the zero
  replacement) match at 1e-12 on given tables.
- Notices: `src/dirmult_power.c` and `R/dirmult_power.r` keep HMP's
  Apache-2.0 text; add a `Files:` stanza to `inst/COPYRIGHTS` and the
  HMP authors (La Rosa, Deych, Carter, Shands, Yang, Shannon) as `ctb` /
  `cph`.


## Reference implementations

- **Port:**
  - scikit-bio 0.7.4 `subsample_power()` / `_compare_distributions()` /
    `_calculate_power()` (the draw scheme, strict `<`);
  - Evident 0.4.0 `stats.py` (`calculate_pooled_stdev`,
    `calculate_cohens_d`, `calculate_cohens_f`) and `data_handler.py`'s
    choice of t-test for two groups and ANOVA for more;
  - HMP 2.0.1 (phase 2).
  - Credit scikit-bio (already in `inst/COPYRIGHTS` and `Authors@R`) and
    Evident ("Gibs", i.e. Gibraan Rahman and the Evident developers; add a
    stanza and `ctb` only if code is ported closely enough to need it,
    as neutral_model.md decided for neufit).
- **Fixtures** (`data-raw/expected/power_analysis.r` and `.py`):
  - `power.t.test()` / `power.anova.test()` (base R) and Evident's
    `power_analysis()` on a pilot alpha table: analytic power and solved
    n at 1e-10.
  - skbio `subsample_power()` with a PERMANOVA test function and with
    `scipy.stats.mannwhitneyu`: power curves in distribution (numpy's
    RNG differs): within 3 Monte Carlo SEs at every size.
  - micropower `bootPower()` (GPL, output-only) on simulated matrices,
    `replace = TRUE`: in distribution; its `calcOmega2()` at 1e-12
    against ecodive's pilot ω².
  - `vegan::adonis2()` with a fixed permutation matrix on single draws:
    p and F exact.
- **What differs and why:** one run of `n_draws` with a Wilson interval
  instead of skbio's `num_runs` × `num_iter` with `confidence_bound()`'s
  t interval (skbio's form can be had from `n_draws` and the per-draw
  p-values, which are not stored: say so); the default grid includes its
  top size.


## Plotting

Follows [README.md](README.md) § "Result attributes and plots".

- `plot()` of an `ecodive_power`: power (y, 0–1) against per-group n (x),
  with the Wilson band, points at the evaluated sizes, a dashed line at α
  (the null's power), and at `power_target` with the required n marked
  when present.
  - One line per metric for a multi-column alpha `x`.
  - The subtitle has the pilot effect size ("pilot ω² = 0.08", "d =
    0.45").
- Titles: `permanova_power()` uses `title_of("PERMANOVA Power", <dm's
  title>)` ("PERMANOVA Power of Bray-Curtis Dissimilarity").
  `alpha_power()` uses "Power of " plus the test's display name from
  `ALPHA_TESTS` ("Power of Wilcoxon Rank-Sum Test"; alpha values carry
  no title).


## Tests

- ω², R² and F of the pilot against `calcOmega2()`-style base-R formulas
  and `permanova()`'s own F, at 1e-12.
- Single draws (through the hook) against `permanova()` and
  `vegan::adonis2()` with the same permutation matrix: p and F exact.
- **The null:** shuffled groups give power within Monte Carlo error of α
  (at home, `n_draws = 2000`).
- **Monotone:** power increases with size on a strong effect (at home).
- Analytic: base R and Evident at 1e-10; solved n equals the smallest n
  whose power reaches the target.
- Resampling alpha power: the batched kernel's p-values for each draw
  equal `alpha_wilcoxon()` / `alpha_kruskal()` run on that draw's values
  (exact), on 20 draws.
- Edge cases:
  - a size above the group size with `replace = FALSE` → error naming
    the group;
  - one group → error;
  - n = 2 per group;
  - ties in alpha values;
  - `NA` in `x` (dropped, as `alpha_test()`);
  - `effect_size` without `x` with `analytic = FALSE` → error;
  - `power` with resampling → error.
- `identical()` for `cpus` 1, 2 and 4 (both functions).
- `display$title` for one call of each, and that `plot()` uses it.
- Smoke-test lines for `permanova_power()` (tiny: 2 sizes, 20 draws, 99
  permutations) and `alpha_power()`.


## Docs

- A new "Study Design" (or "Power Analysis") pkgdown section after
  "Hypothesis Tests". **Ask the user** about the name.
- Each Rd page explains:
  - what the pilot effect size means;
  - that power from a pilot is optimistic when the pilot is small (the
    effect is estimated with error);
  - that `replace = TRUE` inflates power;
  - how to read the curve.
- "Differences from scikit-bio / micropower / Evident" for each function.
- A short vignette section ("How many samples?") in the hypothesis-tests
  vignette.
- NEWS. parameter_names.md: `sizes`, `effect_size`, `power`, `replace`;
  extend `n_draws`, `alpha`, `analytic`, `conf_level`.


## Open questions (each **Ask the user**)

1. `permanova_power(replace =)` default: `FALSE` (skbio; recommended) or
   `TRUE` (micropower's bootstrap)?
2. The name `sizes` (per-group n to evaluate), or skbio-like
   `min_size` / `max_size` / `step`?
3. Phase 2's name: `dirmult_power()`, `hmp_power()` or
   `composition_power()`? And its df: HMP's power df K(J − 1), or the
   test's (K − 1)(J − 1)?
4. Is Kelly's simulation of distance matrices from a target mean, SD and
   ω² (no pilot data) wanted, or is pilot-based power enough? (See
   "Later".)
5. The pkgdown section's name.


## Later

- **Kelly's simulated distance matrices** (clean room from the paper and
  micropower's Rd). A uniform OTU vector is subsampled to a proportion
  that gives the target mean distance; the OTU number sets the SD; a share
  of OTUs is renamed in an "affected" group to make ω². It is implemented
  as `permanova_power(dm = NULL, mean_distance =, sd_distance =,
  omega_squared =)` or a `permanova_simulate()` helper. Unweighted and
  weighted Jaccard only (UniFrac needs simulated trees).
- **`da_power()`**: simulate from `dmm()` fits (or a DM per group) with
  chosen fold changes in chosen features; run any `da_test()` method;
  report per-feature power and the FDR. Compare with MPrESS's outputs.
  Clarke et al. (2023) found DMM simulation overestimates power.
- Formulas, `strata` and covariates in `permanova_power()` (power for one
  term of `permanova(formula =)`).
- `alpha_cor` (correlation power), `alpha_lm` with covariates or
  `(1 | subject)`, and repeated measures (Evident's
  `calculate_rm_anova_power()`).
- skbio's matched / paired draws (`subsample_paired_power()`).
- HMP's likelihood-ratio Xdc power (needs a plain Dirichlet-multinomial
  MLE; `dmm()` fits with a Gamma prior).


## References

- Kelly, B. J., Gross, R., Bittinger, K., Sherrill-Mix, S., Lewis, J. D.,
  Collman, R. G., Bushman, F. D., & Li, H. (2015). Power and sample-size
  estimation for microbiome studies using pairwise distances and
  PERMANOVA. *Bioinformatics*, 31, 2461–2468.
  doi:10.1093/bioinformatics/btv183
- La Rosa, P. S., Brooks, J. P., Deych, E., Boone, E. L., Edwards, D. J.,
  Wang, Q., Sodergren, E., Weinstock, G., & Shannon, W. D. (2012).
  Hypothesis testing and power calculations for taxonomic-based human
  microbiome data. *PLoS ONE*, 7, e52078.
  doi:10.1371/journal.pone.0052078
- Rahman, G., McDonald, D., Gonzalez, A., Vázquez-Baeza, Y., Jiang, L., et
  al. (2023). Determination of effect sizes for power analysis for
  microbiome studies using large microbiome databases. *Genes*, 14, 1239.
  doi:10.3390/genes14061239 (Evident)
- IMPACTT investigators (2022). Beta-diversity distance matrices for
  microbiome sample size and power calculations — how to obtain good
  estimates. *Computational and Structural Biotechnology Journal*, 20,
  2259–2267. doi:10.1016/j.csbj.2022.04.032
- Clarke, T. H., Greco, C., Brinkac, L., Nelson, K. E., & Singh, H.
  (2023). MPrESS: an R-package for accurately predicting power for
  comparisons of 16S rRNA microbiome taxa distributions including
  simulation by Dirichlet mixture modeling. *Microorganisms*, 11, 1166.
  doi:10.3390/microorganisms11051166
- Anderson, M. J. (2001). A new method for non-parametric multivariate
  analysis of variance. *Austral Ecology*, 26, 32–46.
  doi:10.1111/j.1442-9993.2001.01070.pp.x
- Cohen, J. (1988). *Statistical Power Analysis for the Behavioral
  Sciences* (2nd ed.). Lawrence Erlbaum.
- Weir, B. S., & Hill, W. G. (2002). Estimating F-statistics. *Annual
  Review of Genetics*, 36, 721–750.
  doi:10.1146/annurev.genet.36.050802.090940 (HMP's θ estimator)


## Decisions made while implementing (2026-11-29)

Item 83, phases 1 and 2. Files: `R/power.r` (`permanova_power()`,
`alpha_power()`, the shared helpers, `print()` and `plot()` of
`ecodive_power`), `R/composition_power.r`, `src/power.c` (the study draws
and `permanova_power()`'s tasks), `src/composition_power.c` (the HMP port);
`permanova_factor_block()` was factored out of `src/permanova.c`'s
one-factor worker and `pair_seed()` out of `C_pair_seed()` in
`src/permute.c`, so that both are shared.

**The user's answers to the upfront questions:**

- `replace = FALSE` by default (scikit-bio's draws); `TRUE` is micropower's
  bootstrap, documented as inflating power.
- The sizes argument is `sizes` (per group; a vector, or a matrix with one
  column per group). The pkgdown section is **"Power Analysis"**, after
  Hypothesis Tests.
- Phase 2 is built now, named **`composition_power()`** (asked a second time
  with the names explained: "HMP" is the package named after the Human
  Microbiome Project, "dirmult" reads like `dirmult_ttest()` / `dirmult_lm()`,
  which are a different thing).
- Phase 2's degrees of freedom are **an argument, default HMP's**: `df =
  'hmp'` (K(J − 1), as `MC.Xmcupo.statistics()`) or `'test'` ((K − 1)(J − 1),
  as `Xmcupo.sevsample()`).
- Kelly's simulated distance matrices (open question 4) stay in "Later"
  (offered as such in the question; not objected to).

**Made while implementing:**

- **The PERMANOVA kernel is permanova()'s own.** Each study runs
  `permanova_factor_block()` (the block of 32 permutations of the
  one-factor path, with `group_kernel.h`'s `group_chunk2()`) serially on the
  study's own packed triangle (copies of a subject at distance 0). Study k =
  s · n_draws + b + 1 draws its subjects from PCG stream
  (`pair_seed(seed, k)`, 0) and its permutations from `perm_source_get()`
  with seed `pair_seed(seed, k)`, streams 1 .. B: exactly `permanova(dm_k,
  groups_k, permutations = B, seed = pair_seed(seed, k))`'s, so each study's
  F and p are `identical()` to that call's (tested on 12 draws), and vegan's
  `adonis2()` given the same permutation matrix agrees (F and R² to 1e-12, p
  exactly). trace(G) is summed as `C_permanova()` sums it (by column, then
  over columns) and F as `permanova()` computes it, so the doubles match.
- **Default grid without replacement ends one below the smallest group**
  (3 to n_min − 1), not at n_min as the plan said: at a group's full size
  every draw is the pilot itself, so its power is 0 or 1 by construction
  (scikit-bio's `np.arange()` also stops short of its largest group). With
  `replace = TRUE` the grid goes to 2 · n_min. Given `sizes` may still
  reach a group's size.
- **`permutations`**: a count from 1 to 1e8 (no matrix: studies differ in
  size), and an error when (B + 1)⁻¹ ≥ α, since no p-value could then be
  below α.
- **Power counts p < α strictly** (scikit-bio); a study that can't be
  tested (all its distances 0, possible with `replace = TRUE`) has NA
  statistics and counts as not significant, in the denominator (skbio's
  NaN < α is false). Means of F, R², ω² leave NA studies out. Each study
  needs more subjects than groups (else an error).
- **Wilson's interval** at `conf_level` (`prop.test(correct = FALSE)`;
  tested to 1e-12); NA in closed form. Per-draw p-values aren't stored.
- **`alpha_power(test = NULL)`**: the plan's default was `'ttest'`; `NULL`
  follows Evident instead (the t-test for two groups, one-way ANOVA,
  `alpha_lm`, for more), so a 3-group pilot needs no `test`. A two-group
  test with more groups is an error naming `alpha_lm` and `alpha_kruskal`;
  `alpha_cor` is "Later" (an error).
- **Effect sizes** are Evident's (pooled SD; d = |x̄₁ − x̄₂| / s_p, f as
  the plan); `effect_type` is `'cohen_d'` for the two-group tests and
  `'cohen_f'` for `alpha_lm` / `alpha_kruskal` (even with two groups). With
  `x`, `effect_size` overrides the estimate for every metric (closed form
  only; with resampling it is an error).
- **Without `x`**, `groups` is the number of groups (default 2), or a
  `sizes` matrix gives it; `sizes` or `power` set the grid. The closed
  form's default grid is 10 sizes from 2 to the size reaching `power` (or
  0.95).
- **Solving for n**: `uniroot()` on the continuous per-group n (to 1e-10),
  then the smallest whole n whose power reaches the target (checked by
  stepping), so `size_required` is exact; with an effect of 0 it is `Inf`.
  Evident's two-group total is 2 · `size_required` (tested); for k groups
  statsmodels' continuous total equals k times ecodive's continuous root
  (1e-6).
- **Titles**: "Power of Student's t-test" and "Power of One-Way ANOVA" for
  the closed form (the registry's "Welch t-test" and "Linear Model" would
  misname it); resampling uses the registry's name. `permanova_power()`:
  `title_of('PERMANOVA Power', <dm's title>)`; `composition_power()`:
  "Power of Dirichlet-Multinomial Mean Composition Test".
- **Resampled tests**: draws come from `C_power_draws()` (the same draw
  code as `permanova_power()`); a size's draws form an N × n_draws matrix
  tested at once by `C_da_tests` (Wilcoxon: `da_wilcox_p()`; Welch's t:
  `da_ttest_values()`, alpha_ttest's default `var_equal = FALSE`),
  `C_alpha_ranks` + `kw_stat()` (Kruskal-Wallis), or `C_alpha_lm` with the
  one-way design (`alpha_lm()`'s `by = 'terms'` F). Each draw's p-value is
  `identical()` to the test function's on that draw (Wilcoxon, t,
  Kruskal-Wallis; `alpha_lm` to 1e-10). Values that are NA in a metric are
  left out of it (with `alpha_test()`'s warning), so each metric has its
  own group sizes and grid.
- **Printing**: `print_table_result` with the header "<title> (alpha =
  0.05; pilot omega^2 = 0.0702)" (`power_label()`, hooked into
  `print_df_label()`); ASCII in the header, plotmath ω² in the plot's
  subtitle (a UTF-8 string fails in pdf(NULL) under a C locale).
- **Plot**: power against per-group n (against `n_total` for unequal
  sizes), the Wilson band, points, a dashed line at α, a dotted line at
  `power_target` with each metric's `size_required` marked; one line per
  metric with a legend.
- **composition_power()** (HMP port): π = pooled proportions and θ =
  `weirMoM()` per group (`DM.MoM()`); taxa with no reads in the pilot are
  dropped. Depths default to each group's pilot depths, recycled; or one
  value, a vector, or a list per group. Default `sizes` with `counts`: 10
  values from 2 to twice the largest pilot group; required with `pi`. HMP's
  quirks kept: `weirMoM()`'s +1e-6 on depths, the zero replacement
  1/(2(N + 1)) taken evenly off the non-zero shares, x_g from the requested
  depths, strict `>` against the critical value. A pilot θ below 0 (less
  variable than a multinomial) is simulated as θ = 0 (a multinomial), with
  a warning; θ = 0 given is allowed; θ ≥ 1 is an error. Dirichlet draws
  are normalized on the log scale (`rng_log_gamma()`), one PCG stream per
  simulated study (`rng_seed(seed, k)`). Attributes: `pi`, `theta`, `df`
  (the number), the pilot's `statistic` and `phi` (HMP's modified Cramér's
  φ, from `Xmcupo.effectsize()`, when J ≥ K).
- **Licensing**: `R/power.r` carries scikit-bio's and Evident's BSD-3
  texts, `src/power.c` scikit-bio's; `R/composition_power.r` and
  `src/composition_power.c` keep HMP's Apache-2.0 notice ("Changes Copyright
  2026 ecodive authors, under the same license"). Three `inst/COPYRIGHTS`
  stanzas; `Authors@R`: the scikit-bio comment extended, Gibraan Rahman
  (Evident, "Gibs") and "HMP authors" (the six names) as ctb/cph.
- **Fixtures** (`data-raw/expected/power_analysis.r` and `.py`):
  micropower 0.4 calls vegan's `adonis()`, defunct in vegan 2.7, so it runs
  in a separate R process with vegan 2.6-4 (`MPLIB`). permute 0.10.1 breaks
  `adonis2(permutations = <matrix>)` in vegan 2.7.8 ("No default method for
  getType()"), so the fixtures use permute 0.9-7. Evident 0.4.0 keeps only
  `object`-dtype columns as categories, so under pandas 3 the metadata
  column is made `object` explicitly. HMP's simulation is checked exactly by
  replacing `Dirichlet.multinomial()` (with `assignInNamespace()`) so that
  `Xmcupo.statistics.Hnull.Ha()` runs on a given table.
- **Tolerances**: base R's `power.t.test()` / `power.anova.test()` 1e-12;
  Evident's t-test power 1e-10, its ANOVA power 1e-8 (statsmodels takes
  scipy's noncentral F, which differs from R's `pf()` in the tenth digit);
  simulated power within 3.5 Monte Carlo SEs (with a floor of 0.1 on the
  binomial SD for powers near 0 or 1).
- **The null test** averages 30 random groupings of an iid pilot (power
  from one pilot depends on how its groups happen to differ) and compares
  with the exact discrete expectation for 99 permutations and 5 vs 5
  (mean(pbinom(3, 99, (1:126) / 126)) = 0.036, not 0.05: p < 0.05 needs at
  most 3 of 99 permutations to reach F).


## Outcome (from the implementing session's final report)

**Item 83, phases 1 and 2, done 2026-11-30.** Commit `74dad98` (work); this
tick in a second commit. Phase 3 (`da_power()`, Kelly's simulated distance
matrices) remains in "Later".

- Tests on R 4.3.3, -O2 install: `test-power_analysis.r` 249 tests, plus 4
  smoke tests. Before merging items 77, 81 and 82: CRAN suite 639 and full
  suite 46,766 (baseline 635 / 46,517). On the merged tree: 659 / 48,533,
  all ok. Coverage (covr, the power tests and the smoke tests):
  `R/power.r`, `R/composition_power.r` and `src/composition_power.c`
  100%; `src/power.c` 98.8% (gcov counts two lines of the NA branch as
  missed, though a test checks the NAs it writes). `R CMD check
  --no-manual --ignore-vignettes`: the installed-size NOTE only.
- Reference comparisons (largest differences):
  - exact or to rounding: single studies against `permanova()` (F and p
    `identical()`) and `adonis2()` (F 6e-16, R² 4e-16, p identical);
    micropower's `calcOmega2()` 0; `power.t.test()` and
    `power.anova.test()` 0; Evident's d and f 2e-15, its t-test power
    6e-13 and ANOVA power 3.5e-10 (scipy's noncentral F against R's
    `pf()`); statsmodels' continuous solved n 5e-9 (uniroot tolerances);
    HMP's `DM.MoM()` π and θ 2e-16, `Xmcupo.sevsample()` 2e-16,
    `Xmcupo.effectsize()`'s modified Cramér's φ 0,
    `Xmcupo.statistics.Hnull.Ha()` on a given table 2e-16. Resampled alpha
    tests: each draw's p-value identical to `alpha_wilcoxon()`,
    `alpha_ttest()`, `alpha_kruskal()` (and `alpha_lm()` to 1e-10).
  - in distribution: scikit-bio's PERMANOVA power within 0.8 Monte Carlo
    SEs (largest |difference| 0.022), its Welch t-test and Kruskal-Wallis
    power within 1.0 and 2.0 SEs; micropower's `bootPower()` within 2.2
    SEs (0.672 vs 0.712 at 6 per group); HMP's `MC.Xmcupo.statistics()`
    within 1.3 SEs.
- Results identical for cpus 1, 2 and 4 (all three functions).
- Speed (4-core container): `permanova_power()` with 10 sizes × 500 draws
  × 999 permutations, up to 58 subjects, 2.0 s on 1 thread and 0.7 s on 4;
  one study of 20 + 20 with 999 permutations, 0.5 ms on 1 thread against
  28 ms for an `adonis2()` call (about 56×). `alpha_power()` Wilcoxon,
  100,000 draws, 0.9 s (about 11× a `wilcox.test()` loop).
  `composition_power()` with 100 taxa, 4 sizes × 1,000 studies, 2.5 s on 1
  thread and 0.7 s on 4; about 0.6 ms a study against HMP's 12.7 ms (about
  20× on one thread).
- Merge conflicts (items 77, 81, 82 landed meanwhile): `DESCRIPTION` (the
  scikit-bio comment: root_midpoint() and this item's phrase both kept),
  `R/print.r` (both sets of header hooks), `inst/COPYRIGHTS` (both
  stanzas), `plans/parameter_names.md` (the `n_draws` row: both items'
  uses).
- Open: `da_power()`; Kelly's distance-matrix simulation for planning
  without a pilot; formulas, strata and covariates in `permanova_power()`;
  `alpha_cor` and repeated-measures power; skbio's matched draws; HMP's
  Xdc (likelihood-ratio) power.
