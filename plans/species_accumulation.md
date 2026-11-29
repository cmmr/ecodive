# `species_accumulation()`, `species_pool()`, `species_pool_accumulation()`: sample-based species accumulation and pooled richness estimators

**Priority:** 75 (added 2026-11-28). **Tier:** clean room (vegan GPL-2:
documentation and outputs only) + formula (published estimators and their
variances). No permissive implementation exists to port. References
checked 2026-11-28:

| Reference | Licence (how verified) | Use |
|:----------|:-----------------------|:----|
| **vegan** 2.7-8 (CRAN, 2026-11-18) `specaccum()`, `specpool()`, `poolaccum()`, `estaccumR()` | GPL-2 (CRAN `DESCRIPTION`; GitHub master is 2.8-0, also GPL-2) | **output-only**. Read: `man/specaccum.Rd`, `man/specpool.Rd` and the vignette `diversity-vegan.Rnw` (sections "Species accumulation models" and "Species pool"). Fixture source. |
| EstimateS 9.1 (R. K. Colwell) | "freeware ... you must agree not to distribute" (User's Guide, read); closed source | docs only: its User's Guide (Appendix B lists the estimators; the formulas there are images, so the papers below are the source) |
| iNEXT 3.0.2 `ChaoRichness(datatype = 'incidence_freq')` | GPL (≥ 3) (CRAN `DESCRIPTION`) | output-only: a second fixture for Chao2 and its log-linear interval |
| SpadeR 0.1.1 `ChaoSpecies(datatype = 'incidence_freq')` | GPL (≥ 3) (CRAN `DESCRIPTION`) | output-only, optional: Chao2, jackknives, ICE |
| BiodiversityR 2.18-1 `accumresult()`, `accumcomp()` | GPL-3 (CRAN `DESCRIPTION`) | docs only (it wraps vegan); its per-group curves (`accumcomp`) inspired `groups` |
| fossil 0.4.0 `chao2()`, `jack1()`, `jack2()`, `spp.est()` | GPL (≥ 2) (CRAN `DESCRIPTION`) | not needed |
| spacc 0.11.0 (CRAN, 2026-10) | MIT + file LICENSE (CRAN `DESCRIPTION`) | not opened: spatially constrained accumulation (another method), and a new package whose Hill-number code may descend from GPL code (see [hill_extrapolation.md](hill_extrapolation.md)'s note on hillrep); not needed |
| scikit-bio 0.7.4 | BSD-3 | nothing to port: its alpha module has per-sample estimators only (`chao1`, `ace`, `michaelis_menten_fit`, ...), no incidence or accumulation estimators |

Read [README.md](README.md) first, then
[rarefaction_curves.md](rarefaction_curves.md) (the closed forms and their
C helpers, which this reuses) and [hill_incidence.md](hill_incidence.md)
(which shares the exact curve; see "Overlap with hill_incidence.md").


## What it is

A **species accumulation curve** (SAC) shows how the number of features
found grows as **samples** (sampling units) are added, where a
rarefaction curve ([rarefaction_curves.md](rarefaction_curves.md)) adds
**reads** within one sample. It answers "have we sampled enough
units (patients, plots, time points) to capture the habitat's richness?",
and the curve's slope at the last sample says how much another sample
would add. A **species pool** estimator extrapolates from the incidence
frequencies across a set of samples to the richness of the whole
assemblage they were drawn from, including features found in no sample
(Colwell & Coddington 1994):

- **Accumulators** (vegan's `specaccum()` methods):
  - `exact`: the expected curve over all orders of the samples, in closed
    form (Kindt's "exact" accumulator; the sample-based rarefaction of
    Ugland et al. 2003, Colwell et al. 2004's "Mao Tau"; Chiarucci et al.
    2008 note it was found many times);
  - `random`: the mean and sd over random orders (Gotelli & Colwell 2001);
  - `collector`: samples in the order given;
  - `coleman`: Coleman et al.'s (1982) random-placement curve;
  - `rarefaction`: individual-based rarefaction of the pooled reads, at
    the number of reads that many samples hold on average.
- **Pool estimators** (vegan's `specpool()`): Chao2 (Chao 1987, with the
  small-sample factor of Chiu et al. 2014), first- and second-order
  jackknife (Burnham & Overton 1978, 1979; Smith & van Belle 1984) and the
  bootstrap (Smith & van Belle 1984), with standard errors; per group of
  samples, as `specpool(pool =)`.
- **Accumulated pool estimators** (vegan's `poolaccum()`): each estimator
  as samples are added in random order, so users can see whether it has
  levelled off.

**Demand** (retrieved 2026-11-28). OpenAlex citations 2022–26:
Gotelli & Colwell (2001) 1,468 (W2107794977); Colwell & Coddington (1994)
626 (W2120108422); Chao (1987) 639 (W2041457600); Smith & van Belle (1984)
122 (W2065684844); Ugland et al. (2003) 154 (W2010436309); Burnham &
Overton (1978) 117, (1979) 127. Query form:
`https://api.openalex.org/works?filter=cites:<W>,publication_year:2022-2026`.
Europe PMC microbiome full-text mentions 2022–26, all with `AND
(microbiome OR microbiota) AND PUB_YEAR:[2022 TO 2026]`:

| Query (before the AND) | Hits |
|:-----------------------|-----:|
| `("species accumulation" OR specaccum OR Chao2 OR jackknife)` | 1,889 |
| `("species accumulation")` | 1,564 (257, 223, 247, 385, 452 in 2022–26: rising) |
| `("accumulation curve" OR "accumulation curves")` | 1,208 |
| `(Chao2 OR "Chao 2")` | 237 |
| `(specaccum)` | 147 |
| `("jackknife estimator" OR "jackknife 1" OR "jackknife 2" OR "first-order jackknife" OR "second-order jackknife" OR Jack1 OR Jack2)` | 28 |
| `(specpool OR poolaccum)` | 8 |

(Bare "jackknife" also matches jackknifed beta diversity and PCoA, so the
1,889 overstates; "species accumulation" is the clean count. Some papers
say "species accumulation curve" for a per-sample rarefaction curve; the
docs point those users to `rarefaction_curve()`.)

**Scores:** demand **4** (about 1,500 mentions, rising); effort **2**
(low-to-medium: published closed forms, the existing running-product
helpers, a permutation loop, and vegan's conventions pinned down from its
outputs). D − E = **2**.

**Why ecodive helps.** vegan's `specaccum(method = 'random')` and
`poolaccum()` loop in R over permutations, each recomputing richness from
the dense table, and `specpool()`'s bootstrap variance is a double loop
over feature pairs; microbiome tables (thousands of samples, tens of
thousands of features) make both slow. Here each random order costs one
pass over the stored values, threads split permutations, and results are
identical for any `cpus`.


## Names

- **`species_accumulation()`**: the field's term, spelled out (rule 4: an
  acronym like `sac` is cryptic; vegan's `specaccum` is a contraction that
  would mask vegan's function and whose result differs). Sorts beside the
  pool functions.
- **`species_pool()`**: vegan's `specpool()` spelled out ("extrapolated
  species richness in a species pool", vegan's title). Rejected:
  `richness_pool()` (the brief's example; "species pool" is the
  literature's term and sorts with `species_accumulation()`),
  `chao2()` (one estimator of four).
- **`species_pool_accumulation()`**: vegan's `poolaccum()`, rule 2
  (`<base>_<modifier>`). It is a separate function, not a `method` of
  `species_accumulation()`, because it returns several estimators per
  sample count (a different result) and vegan keeps it separate.
- `method` is an argument of `species_accumulation()` because every
  reference treats the accumulator as one (vegan `specaccum(method)`,
  BiodiversityR `accumresult(method)`; EstimateS computes them side by
  side). No wrapper runs these functions, so `method` is free (README's
  wrapper table).
- Arguments: `groups`, `data` (curves or pools per group, as
  `specpool(pool =)` and BiodiversityR's `accumcomp()`), `permutations`
  (a count or a matrix of orders, as vegan and `perm_matrix()`), `seed`,
  `margin`, `cpus`, `conf_level`. New, from vegan: `conditioned`
  (logical) and `gamma` (the pool estimator behind the unconditional sd);
  `min_sites` (vegan's `minsize`, by the glossary's `n_<unit>` /
  `min_<unit>` style: `min_subgroup` exists); `small_sample` (vegan's
  `smallsample`). Add them to [parameter_names.md](parameter_names.md) §1.
- **Same names in other packages:** none known (`vegan::specaccum`,
  `vegan::specpool`, `vegan::poolaccum`, `BiodiversityR::accumresult`,
  `fossil::spp.est` do the same things under other names).
- No registry: these are plain functions.


## Design

### Signatures

```r
species_accumulation(
  counts, method = 'exact', groups = NULL, data = NULL,
  permutations = 100L, conditioned = TRUE, gamma = 'jack1',
  margin = 1L, seed = 0L, cpus = n_cpus() )

species_pool(
  counts, groups = NULL, data = NULL, small_sample = TRUE,
  conf_level = 0.95, margin = 1L, cpus = n_cpus() )

species_pool_accumulation(
  counts, groups = NULL, data = NULL, permutations = 100L,
  min_sites = 3L, small_sample = TRUE, conf_level = 0.95,
  margin = 1L, seed = 0L, cpus = n_cpus() )
```

- `counts`: any non-negative table; only presence (> 0) is used, except
  by `method = 'rarefaction'` (and `'coleman'` if ✱1 finds it uses
  abundances), which needs integer counts (`assert_integer_counts()`
  only then).
- `method`: `'exact'`, `'random'`, `'collector'`, `'coleman'`,
  `'rarefaction'`, matched as vegan does (partial match).
- `groups` (+ `data`): one curve (or pool) per group of samples, by
  `per_sample()`'s rule; `NULL` = all samples together. A group with one
  sample gives a one-point curve and `NA` pool estimates (jackknife and
  Chao2 need at least two samples), with a warning naming it.
- `permutations`: for `'random'` and the pool accumulation, a count, or a
  matrix whose rows are orders of the samples (vegan accepts the same, so
  a shared matrix makes results comparable with vegan **exactly**; see
  Tests). A matrix is allowed only without `groups`.
- `conditioned`, `gamma`: only for `'exact'`: the sd conditional on the
  observed samples (vegan's default) or the unconditional one, which
  needs an estimate of total richness from `gamma` (`'jack1'`, vegan's
  default; `'chao'`, `'jack2'`, `'boot'`). **Ask the user** (Q2).
- `small_sample`: Chiu et al.'s (2014) (N − 1)/N factor on Chao2 and the
  first jackknife's term (vegan's `smallsample = TRUE`; EstimateS ≥ 9.1
  uses it too).

### Notation

For one pool (all samples, or one group): N sampling units (samples), Y_i
the number of samples feature i occurs in (its incidence frequency),
S_obs the number of features with Y_i > 0, Q_k the number of features
with Y_i = k (Q_1 "uniques", Q_2 "duplicates"), and U = Σ Y_i the number of
incidences. Q_k has at most min(N, S_obs) non-zero classes, so everything
below is computed from the frequency counts once they are known (one pass
over the stored values; sparse tables stay sparse).

### Accumulators

**`exact`** (Ugland et al. 2003; Colwell et al. 2004, 2012; vegan's
vignette eq. "kindt"): with a_k(m) = C(N − k, m) / C(N, m), the chance
that a feature found in k of the N samples is in none of m samples drawn
without replacement,

  S(m) = S_obs − Σ_k Q_k a_k(m),  m = 1, ..., N.

a_k(m) is `rc_absence()`'s running product with N samples in place of N
reads (`src/rarefaction_curve.c`, declared in `src/ecodive.h`): no new
kernel. The two sds:

- `conditioned = TRUE` (vegan's default; vegan's vignette eq. "kindtvar",
  attributed to Jari Oksanen, unpublished):
  s²(m) = Σ_i p_i (1 − p_i) + 2 Σ_{i<j} r_ij sqrt(p_i (1 − p_i)) sqrt(p_j
  (1 − p_j)), with p_i = a_{Y_i}(m) and r_ij the correlation of features
  i and j's incidences across the N samples. (The vignette prints the
  first term without its Σ: a typo.) The double sum need not be formed:
  with σ_i the sd of feature i's 0/1 incidences and w_i = sqrt(p_i (1 −
  p_i)) / σ_i, Σ_{i,j} r_ij w'_i w'_j (w'_i = σ_i w_i) is the variance
  across samples of y_s = Σ_i w_i x_si, so s²(m) = Var_s(y_s) up to the
  divisor, which cancels in a correlation (use the same divisor for the
  covariance and the σ_i). That is O(nnz) per m, threaded over m.
  Features in every sample or in none have σ_i = 0 and p_i(1 − p_i) = 0,
  so they add nothing. ✱1 Confirm on vegan's outputs that this is what it
  computes (sd at m = N is 0; the correlation is Pearson's on presence;
  the treatment of constant features).
- `conditioned = FALSE` (Colwell et al. 2012, eq. for sample-based data;
  vegan's docs: "moment-based ... based on an estimation of the
  extrapolated number of species"):
  s²(m) = Σ_k (1 − a_k(m))² Q_k − S(m)² / Ŝ, with Ŝ the pool estimate
  named by `gamma` (vegan's default `'jack1'`; Colwell et al. and EstimateS
  use Chao2). ✱2 Confirm the form and Ŝ on vegan's outputs.

**`random`**: for each order of the samples (a row of the permutation
matrix), the observed richness after the first m samples, m = 1..N;
`richness` is the mean over orders and `sd` their sd (n − 1 divisor; ✱3
vegan's divisor). Per order, each feature's **first position** (the
smallest rank among its samples) is found in one pass over the stored
values; then S(m) = #{i : first_i ≤ m} by a counting sort. O(nnz + N)
per order, O(N) memory per thread.

**`collector`**: the same for the given order only; `sd` is `NA`.

**`coleman`** (Coleman et al. 1982; vegan's vignette eq. "cole"):
S(m) = Σ_i [1 − (1 − m/N)^{f_i}], sd² = Σ_i p_i (1 − p_i) with p_i = (1 −
m/N)^{f_i}. ✱1 Whether vegan's f_i is the incidence frequency Y_i (the
vignette says "frequency", and prints the base as 1 − 1/n, apparently a
typo) or the pooled abundance (Coleman's random placement, as EstimateS
applies it to individuals); settle on outputs. vegan's note says the
method underestimates the curve and its sd ignores covariances; the docs
repeat that.

**`rarefaction`** (vegan: "applying `rarefy()` with number of individuals
corresponding to average number of individuals per site"): pool the
reads of the N samples (n reads in all); at m samples, d = m n / N reads,
rounded (✱4 rounding rule; vegan: "fitted values ... are based on rounded
integer counts"), and the expected richness and Heck's sd of a depth-d
subsample of the pooled sample: `rarefaction_curve()`'s closed forms
(`rc_absence()`, `heck_variance()`) on the pooled column sums. Column
`individuals` = d.

### Pool estimators (`species_pool()`)

With A = (N − 1)/N when `small_sample = TRUE`, else 1 (vegan's Rd and
vignette; Chao 1987; Chiu et al. 2014; Smith & van Belle 1984):

| Estimator | Ŝ | Var (of the added term only; Var(S_obs) = 0, as vegan) |
|:----------|:--|:----|
| Chao2, Q_2 > 0 | S_obs + A Q_1² / (2 Q_2) | Q_1 (A² G³/4 + A² G² + A G/2), G = Q_1/Q_2 |
| Chao2, Q_2 = 0 | S_obs + A Q_1 (Q_1 − 1) / 2 | ¼ A² Q_1 (2Q_1 − 1)² + ½ A Q_1 (Q_1 − 1) − ¼ A² Q_1⁴ / Ŝ |
| Jackknife 1 | S_obs + Q_1 A | (Σ_s r_s² − Q_1²/N) (N − 1)/N, r_s = uniques in sample s |
| Jackknife 2 | S_obs + Q_1 (2N − 3)/N − Q_2 (N − 2)² / (N (N − 1)) | none (vegan: "still missing") |
| Bootstrap | S_obs + Σ_i q_i, q_i = (1 − Y_i/N)^N | Σ_i q_i (1 − q_i) + 2 Σ_{i<j} [(Z_ij/N)^N − q_i q_j], Z_ij = samples with neither i nor j |

Notes, each ✱ to confirm on vegan's outputs (✱5):

- vegan's vignette prints the second jackknife with "+ f₂"; its Rd has
  "− a₂", which is Smith & van Belle's form. Use the minus.
- The vignette prints the first jackknife's variance with Q_1/N inside the
  bracket; Burnham & Overton's form has Q_1²/N. Settle on outputs.
- The vignette prints the bootstrap's pair sum as "2 Σ_{i ≠ j}"; with
  ordered pairs that double counts. Settle whether vegan sums ordered or
  unordered pairs.
- Chao2's log-linear interval (Chao 1987; EstimateS, iNEXT): T = Ŝ −
  S_obs, K = exp(z sqrt(log(1 + Var/T²))), lower = S_obs + T/K, upper =
  S_obs + T K (z from `conf_level`); with T = 0, the interval is
  [S_obs, S_obs]. vegan gives no interval; iNEXT's `ChaoRichness()` is the
  fixture.
- `species_pool()` follows vegan's Chao2: the classic form when Q_2 > 0,
  the bias-corrected one when Q_2 = 0. ecodive's `chao1()` defaults to the
  bias-corrected form everywhere (scikit-bio's convention). **Ask the
  user** (Q3) whether `species_pool()` should take `bias_corrected` (the
  glossary's argument) and with which default.

**The bootstrap variance's pair sum** is the one costly kernel. Split it:

1. Pairs that never co-occur have Z_ij = N − Y_i − Y_j, which depends only
   on their incidence classes: Σ over class pairs (a ≤ b) of the number
   of such pairs times [((N − a − b)/N)^N − q_a q_b], O(K²) for K distinct
   frequencies, after subtracting the co-occurring pairs from each class
   pair's count.
2. Co-occurring pairs (C_ij > 0) add [((N − Y_i − Y_j + C_ij)/N)^N −
   ((N − Y_i − Y_j)/N)^N] each. Enumerate them per feature i, over the
   samples containing i and the features j > i in those samples, counting
   C_ij in a per-thread length-D scratch array (cleared entry by entry):
   O(Σ_s S_s²) time, O(D) memory per thread, threads over i. Each i's
   contribution is summed in j order into its own slot, and the slots
   summed in i order afterwards, so the total is identical for any
   `cpus`. (500 samples of 300 features: 4.5 × 10⁷ pair visits.)

### Accumulated pool estimators (`species_pool_accumulation()`)

For each order (as `random`) and each m from `min_sites` to N, every
estimator of the table above computed on the first m samples (vegan's
`poolaccum()`: "estimate extrapolated richness indices of specpool ... for
random ordering"; its output has `S`, `chao`, `jack1`, `jack2`, `boot`).
Adding sample s updates the Y_i of its features, the Q_k histogram, and
each sample's unique count r_s in O(S_s); the bootstrap term Σ_k Q_k (1 −
k/m)^m is O(m) per step from the histogram. So one order costs O(nnz + N²)
and N ≤ a few thousand keeps it cheap. Summaries per (m, estimator): mean,
sd (✱3 divisor) and the `conf_level` quantile envelope (vegan's
`summary(alpha = 0.05)`: ✱6 R's quantile type; use type 7 if it matches).
Only point estimates are accumulated (vegan: the envelopes "are not based
on standard deviations estimated within specpool ... but on
permutations").

### Threads, determinism, sparse input

- Orders: row r of the permutation matrix, or PCG stream `(seed, r)`
  through `perm_matrix()` / `src/permute.c` (no `strata`), the same
  orders for `species_accumulation(method = 'random')` and
  `species_pool_accumulation()` with the same seed.
- Tasks are fixed blocks of orders (e.g. 8, independent of `cpus`); each
  writes its orders' curves into an `n_perm × N` buffer (100 × 2,000 × 8
  B = 1.6 MB); means, sds and quantiles are taken per m in order after
  `run_parallel()`. Identical for any `cpus`.
- Closed forms thread over m (exact, coleman, rarefaction) and over
  features (bootstrap pairs); every sum has a fixed order.
- The table is read through `src/ecomatrix.c` (dense, `Matrix`, slam):
  sparse stays sparse; nothing N × N or D × D is formed.

### Results

- `species_accumulation()`: `c('ecodive_species_accumulation',
  'data.frame')`, one row per group × m: `group` (only with `groups`),
  `sites` (m), `richness`, `sd` (`NA` for `collector`), and
  `individuals` (only for `rarefaction`). Attributes (results, rule 1):
  `method` (`'species_accumulation'`), `accumulator` (the `method`
  chosen; a setting that qualifies the result, as `pcoa()`'s
  `correction`), `n_perm` (random), `conditioned` and `gamma` (exact),
  `n_sites` (per group), and for `random` the per-order curves as
  `richness_perm` (an `n_perm × N` matrix, or a list per group) for the
  boxplot. `print_table_result`, header "Species accumulation".
- `species_pool()`: `c('ecodive_species_pool', 'data.frame')`, one row per
  group (or one row): `group`, `n_sites`, `observed`, `chao2`,
  `chao2_se`, `chao2_lower`, `chao2_upper`, `jack1`, `jack1_se`, `jack2`,
  `boot`, `boot_se`. Attributes `conf_level`, `small_sample`.
  `print_table_result`, header "Species pool estimates".
- `species_pool_accumulation()`: `c('ecodive_species_pool_accumulation',
  'data.frame')`, long: `group`, `sites`, `estimator` (factor: observed,
  chao2, jack1, jack2, boot), `mean`, `sd`, `lower`, `upper`. Attributes
  `n_perm`, `conf_level`. `print_table_result`.

### Overlap with hill_incidence.md

`exact`'s S(m) is the same number as the q = 0 interpolation of
incidence-based Hill numbers (Chao et al. 2014, Table 2:
S_obs − Σ_i C(T − Y_i, t)/C(T, t)), which
[hill_incidence.md](hill_incidence.md) adds to `hill_extrapolation()`.
**Ownership (recommended; Ask the user, Q1):** `species_accumulation()`
owns vegan's accumulators with vegan's sds (and `random`, `collector`,
`coleman`, `rarefaction`, which iNEXT doesn't have);
`hill_extrapolation(incidence = TRUE)` owns Hill-number interpolation
**and extrapolation** with coverage and bootstrap intervals. Both call
the same C (`rc_absence()` on the Q_k), so there is one kernel, and a
test checks the two agree to 1e-14. The alternative is to drop `exact`
from `species_accumulation()` and send users to `hill_extrapolation()`,
but vegan users expect `specaccum()`'s default curve and its sd.
Similarly, `species_pool()`'s Chao2 point estimate equals the incidence
q = 0 asymptote of `hill_extrapolation()` (its SE there is a bootstrap
SE, here Chiu et al.'s analytic one); a test checks the estimates agree.


## Reference implementations

- **Fixtures (output-only):** `data-raw/expected/species_accumulation.r`,
  with vegan 2.7-8 and iNEXT 3.0.2 installed into a scratch library:
  - `specaccum(x, m)` for every method, with `conditioned = TRUE` and
    `FALSE` and each `gamma`, and `method = 'random'` with a **stored
    permutation matrix** (vegan accepts one), which ecodive is given
    too: then `random` matches exactly, not only within Monte Carlo
    error.
  - `specpool(x)`, `specpool(x, pool)`, with `smallsample` both ways.
  - `poolaccum(x, permutations = <matrix>, minsize = 3)` and its
    `summary()`.
  - iNEXT `ChaoRichness(<incidence_freq>, datatype = 'incidence_freq')`
    for Chao2, its SE and interval.
  - Data: vegan's `BCI` and `dune` (small, in vegan; store the tables'
    incidence summaries, or the tables if small, in the `.rds`),
    `ex_counts`, a 60-sample sparse random table with a feature in every
    sample, features in one sample only, and an empty sample; edge pools
    with Q_2 = 0, Q_1 = 0, and N = 2.
- **Black-box protocol (do first; record the answers here):** ✱1 the
  conditional sd's correlation and constant features, and coleman's f_i;
  ✱2 the unconditional sd's form and Ŝ; ✱3 sd divisors; ✱4 the
  rarefaction method's rounding of d; ✱5 the jackknife-1 and bootstrap
  variances' exact forms (pairs ordered or not); ✱6 `summary.poolaccum`'s
  quantile type; and whether `specpool()` counts empty samples in N.


## Plotting

Follows [README.md](README.md) § "Result attributes and plots". The input
is a count table with no title, so there is no `display`.

- `plot(species_accumulation(...), ci = 2, type = 'curve')`: `richness`
  against `sites`, with a band of ± `ci` × `sd` (vegan's `ci = 2`
  multiplier; `ci = 0` drops it); one colour per group with a legend.
  `type = 'boxplot'` (random only, from `richness_perm`): a boxplot of the
  orders' richness at each m (vegan's `boxplot.specaccum`). Title
  "Species Accumulation Curve"; subtitle from `accumulator`: "Exact
  (expected over all orders)", "Random (100 orders)", "Collector",
  "Coleman", "Rarefaction of pooled reads"; x label "Samples", y
  "Features".
- `plot(species_pool_accumulation(...))`: one line per estimator (mean)
  with its quantile envelope, against `sites`; `group =` picks a group.
  Title "Accumulated Species Pool Estimates".
- `species_pool()`: no plot in the first version (a table of a few
  numbers per group).
- Base graphics through `plot_do()`; reads only columns and attributes.


## Tests (`tests/full/test-species_accumulation.r`)

- Every vegan fixture at 1e-12 (closed forms and `random` given vegan's
  own permutation matrix), iNEXT's Chao2 and interval at 1e-10.
- Identities: `exact` at m = N equals S_obs with sd 0; `exact` equals the
  mean of `random` over **all** N! orders on a 5-sample table
  (enumerated in the test); the conditional sd's O(nnz) form equals the
  explicit double sum over feature pairs in plain R at 1e-12; `rarefaction`
  equals `rarefaction_curve()` of the pooled sample at the same depths;
  `exact` equals `hill_extrapolation(incidence = TRUE, q = 0)`'s
  interpolation once [hill_incidence.md](hill_incidence.md) lands; Chao2
  equals its q = 0 asymptote.
- The bootstrap variance's split kernel equals a direct double loop over
  pairs in plain R on small tables at 1e-12.
- Groups: per-group results equal running on each group's samples alone.
- `identical()` for `cpus` 1, 2, 4 (random, pool accumulation, bootstrap
  variance); same `seed` identical, different seed different; dense =
  `dgCMatrix` = slam.
- Edge cases: N = 1 (curve of one point; pool `NA`, warning), N = 2;
  Q_1 = 0, Q_2 = 0, Q_1 = Q_2 = 0; an empty sample; a feature in every
  sample; a permutation matrix with the wrong shape (error); a matrix with
  `groups` (error); non-integer counts with `'rarefaction'` (error);
  unknown `method` or `gamma` (error listing them).
- Plot: each type runs; title and subtitle as above.
- Smoke: one line per function (`permutations = 9`).


## Docs

- One Rd page per function (or `species_accumulation` with the two pool
  functions on a shared page): what an accumulation curve and a pool
  estimate answer; samples versus reads (point to `rarefaction_curve()`
  for per-sample curves and to `hill_extrapolation(incidence = TRUE)` for
  extrapolation with coverage); estimators are lower bounds (vegan's and
  EstimateS's caution); Chao's 50% completeness rule (Q_1 / U < 0.5,
  EstimateS's guide quoting Chao); "Differences from vegan" (the sd
  computed without forming pairs, ecodive's RNG for orders, the
  interval added, ✱ items not matched).
- pkgdown: Alpha Diversity, "Depth and coverage" subtitle, beside
  `rarefaction_curve` and `hill_extrapolation`. NEWS. NAMESPACE (three
  `export()`s, `S3method(plot, ...)` ×2, `S3method(print, ...)` ×3).
- parameter_names.md §1: `conditioned`, `gamma`, `min_sites`,
  `small_sample`.


## Open questions

1. **Ask the user:** who owns the sample-based exact curve: keep `exact`
   in `species_accumulation()` (recommended; one shared C kernel with
   `hill_extrapolation(incidence = TRUE)`), or drop it there?
2. **Ask the user:** the `exact` sd's default: vegan's conditional sd
   (`conditioned = TRUE`, an unpublished approximation that ignores how
   pairs of features co-occur in subsets) or the unconditional one; and
   `gamma`'s default, vegan's `'jack1'` or Colwell et al.'s Chao2. (An
   **exact** conditional variance is also possible: Var = Σ_i a_i(1 − a_i)
   + 2 Σ_{i<j} (a_ij − a_i a_j), a_ij = C(N − Y_i − Y_j + C_ij, m)/C(N, m),
   grouping pairs by (Y_i, Y_j, C_ij); it is the variance that `random`'s
   sd converges to. Offer it as `conditioned = 'exact'`? Later, if
   wanted.)
3. **Ask the user:** Chao2's form in `species_pool()`: vegan's (classic,
   bias-corrected only when Q_2 = 0), or a `bias_corrected` argument with
   `chao1()`'s default `TRUE`?
4. **Ask the user:** the names `species_pool()` and
   `species_pool_accumulation()` (alternatives: `richness_pool()`,
   `pool_accumulation()`), and whether to keep vegan's `gamma` and
   `conditioned` argument names.


## Later

- **ICE** (Lee & Chao 1994; EstimateS, SpadeR), the incidence analogue of
  `ace()`: a column of `species_pool()`.
- **Abundance-based accumulation** (vegan's `estaccumR()`): Chao1 and ACE
  of the pooled reads as samples are added in random order.
- **Weights** (`specaccum(w =)`, sampling effort per sample) and
  `fitspecaccum()`'s nonlinear species-area models (Arrhenius, Lomolino,
  ...; would need `nls()`, base R).
- `specslope()`: the curve's slope at m, from the closed forms.


## References

- Burnham, K. P., & Overton, W. S. (1978). Estimation of the size of a
  closed population when capture probabilities vary among animals.
  *Biometrika*, 65, 625–633. doi:10.1093/biomet/65.3.625
- Burnham, K. P., & Overton, W. S. (1979). Robust estimation of population
  size when capture probabilities vary among animals. *Ecology*, 60,
  927–936. doi:10.2307/1936861
- Chao, A. (1987). Estimating the population size for capture-recapture
  data with unequal catchability. *Biometrics*, 43, 783–791.
  doi:10.2307/2531532
- Chiarucci, A., Bacaro, G., Rocchini, D., & Fattorini, L. (2008).
  Discovering and rediscovering the sample-based rarefaction formula in
  the ecological literature. *Community Ecology*, 9, 121–123.
  doi:10.1556/ComEc.9.2008.1.14
- Chiu, C.-H., Wang, Y.-T., Walther, B. A., & Chao, A. (2014). An improved
  nonparametric lower bound of species richness via a modified
  Good-Turing frequency formula. *Biometrics*, 70, 671–682.
  doi:10.1111/biom.12200
- Coleman, B. D., Mares, M. A., Willig, M. R., & Hsieh, Y.-H. (1982).
  Randomness, area, and species richness. *Ecology*, 63, 1121–1133.
  doi:10.2307/1937249
- Colwell, R. K., & Coddington, J. A. (1994). Estimating terrestrial
  biodiversity through extrapolation. *Philosophical Transactions of the
  Royal Society B*, 345, 101–118. doi:10.1098/rstb.1994.0091
- Colwell, R. K., Mao, C. X., & Chang, J. (2004). Interpolating,
  extrapolating, and comparing incidence-based species accumulation
  curves. *Ecology*, 85, 2717–2727. doi:10.1890/03-0557
- Colwell, R. K., Chao, A., Gotelli, N. J., Lin, S.-Y., Mao, C. X.,
  Chazdon, R. L., & Longino, J. T. (2012). Models and estimators linking
  individual-based and sample-based rarefaction, extrapolation and
  comparison of assemblages. *Journal of Plant Ecology*, 5, 3–21.
  doi:10.1093/jpe/rtr044
- Colwell, R. K. (2013). *EstimateS: Statistical estimation of species
  richness and shared species from samples*, version 9, User's Guide.
- Gotelli, N. J., & Colwell, R. K. (2001). Quantifying biodiversity:
  procedures and pitfalls in the measurement and comparison of species
  richness. *Ecology Letters*, 4, 379–391.
  doi:10.1046/j.1461-0248.2001.00230.x
- Lee, S.-M., & Chao, A. (1994). Estimating population size via sample
  coverage for closed capture-recapture models. *Biometrics*, 50, 88–97.
  doi:10.2307/2533199
- Palmer, M. W. (1990). The estimation of species richness by
  extrapolation. *Ecology*, 71, 1195–1198. doi:10.2307/1937387
- Smith, E. P., & van Belle, G. (1984). Nonparametric estimation of
  species richness. *Biometrics*, 40, 119–129. doi:10.2307/2530750
- Ugland, K. I., Gray, J. S., & Ellingsen, K. E. (2003). The
  species-accumulation curve and estimation of species richness. *Journal
  of Animal Ecology*, 72, 888–897. doi:10.1046/j.1365-2656.2003.00748.x


## Decisions made while implementing (2026-11-29)

The user's answers to the upfront questions:

- **Q1, Q2:** `species_accumulation()` keeps `exact`, with vegan's defaults
  (`conditioned = TRUE`, `gamma = 'jack1'`). The exact conditional variance
  (`conditioned = 'exact'`) is not offered.
- **Q3:** `species_pool()` takes `bias_corrected`, default `FALSE`: vegan's
  and iNEXT's classic Chao2, switching to the bias-corrected form only when
  Q₂ = 0. `TRUE` uses Q₁(Q₁ − 1)/(2(Q₂ + 1)) always.
- **Q4:** names as planned (`species_pool()`, `species_pool_accumulation()`,
  `conditioned`, `gamma`, `min_sites`, `small_sample`).
- **Scope:** vegan's `estaccumR()` (as `species_pool_accumulation(abundance =
  TRUE)`) and ICE (a `species_pool()` column and an accumulated estimator)
  were added now, from "Later".

Settled from vegan 2.7-8's outputs (the black-box protocol; ✱ items), each
matched to ≤ 1e-12 on dune, BCI, a 60-sample table and the edge tables:

- **✱1** The conditional sd is Σᵢⱼ rᵢⱼ wᵢ wⱼ with rᵢⱼ Pearson's correlation
  of the 0/1 presences and rᵢᵢ = 1 (the vignette's missing Σ is a typo);
  features in every sample have σ = 0 and pᵢ = 0 and add nothing (vegan's
  `cor()` gives NA for them). Computed as the variance (divisor N) over
  samples of yₛ = Σ_{i∈s} vᵢ, vᵢ = wᵢ/σᵢ, which depends only on Yᵢ, so a row
  costs one pass over the stored values. **Coleman's** fᵢ is the incidence
  Yᵢ, and the base is 1 − m/N (the vignette's 1 − 1/n is a typo).
- **✱2** The unconditional sd is √(Σₖ Qₖ(1 − aₖ)² − S(m)²/Ŝ), Ŝ from
  `specpool()` with its defaults; vegan gives NaN where the variance is
  negative (e.g. `gamma = 'jack2'` below S_obs), and so does ecodive.
- **✱3** Random curves' and pool accumulations' sds divide by n − 1
  (`sd()`); one order gives `NA`.
- **✱4** `rarefaction` takes d = `round(m * n / N)` (R's `round()`, half to
  even, of m n / N computed in that order: 5 reads in 6 samples give 2 at
  m = 3). vegan's `sites` is d/(n/N); ecodive's `sites` is m and d is
  `individuals`. Depth 0 (fewer reads than samples) gives richness 0.
- **✱5** vegan's first-jackknife variance subtracts **Q₁/N** (as its
  vignette prints), where Smith & van Belle's and Heltshe & Forrester's
  jackknife variance, (N − 1)/N Σₛ(rₛ − r̄)², has **Q₁²/N**. Judged a
  transcription slip; ecodive uses Q₁²/N, documents it under "Differences
  from vegan", and the tests check vegan's value through the exact relation
  se²_vegan − se² = (Q₁² − Q₁)(N − 1)/N². (The supervisor or the user can
  flip this: one line in `C_species_pool()`.) The bootstrap's pair sum is
  over unordered pairs (the vignette's i ≠ j double counts). The first
  jackknife always has the (N − 1)/N factor: `smallsample` changes Chao2
  only (estimate and SE). Chao2's SE is the delta method under a
  multinomial model for the Qₖ, which gives both of vegan's printed forms
  exactly: Var = f₀ + Σₖ eₖ²Qₖ − (Σₖ eₖQₖ − f₀)²/Ŝ, eₖ = ∂f₀/∂Qₖ.
- **✱6** `summary.poolaccum()`'s quantiles are type 7. It fails on NaN
  (estaccumR's ACE is NaN when every rare feature is a singleton); ecodive
  returns `NA` mean, sd and limits there.
- Empty samples count in N (`specpool()` and `specaccum()` both).
  `poolaccum()` reports m = `minsize` .. N; `estaccumR()` 1 .. N.
- With one sample, vegan returns S_obs for every estimate; ecodive returns
  `NA` with a warning, as planned. The exact curve's sd is 0 there.

Other decisions:

- **ICE** follows SpadeR's `ChaoSpecies()` (Chao & Chiu 2016, Eq. 12b): the
  infrequent features' coverage uses (T − 1)Q₁/((T − 1)Q₁ + 2Q₂) (the Q₂ = 0
  form with Q₁ − 1), γ² = max(S_infr/C · T/(T − 1) · Σ k(k−1)Qₖ /
  (U(U − 1)) − 1, 0), T = all samples, `cutoff = 10` (a new argument, as
  `ace()`'s). Its SE is the delta method with analytic derivatives (SpadeR
  agrees to its 3 printed decimals for Q₁ ≥ 2). With no infrequent features
  ICE = S_obs, SE 0; with U ≤ 1, γ² = 0. At Q₂ = 0 the derivative is taken
  within that branch.
- **iNEXT and SpadeR** switch to other variances for Q₁ ≤ 1 (iNEXT's Chao2
  SE is 0.428 with Q₁ = 0, where vegan's is 0); ecodive keeps the delta
  method throughout and documents it. iNEXT's `ChaoRichness()` rounds to 3
  decimals, so the 1e-10 check uses its unrounded `AsyEst` estimate; the SE
  and interval are checked to 5e-4. SpadeR's bias-corrected Chao2 SE uses
  Chao's approximation (0.3% off the delta method on dune).
- **Intervals:** Chao's log-linear interval for Chao2 and ICE; with Ŝ =
  S_obs it is [S_obs, S_obs].
- **Bootstrap variance** split as planned: class pairs as if no pair met,
  then each co-occurring pair corrected, with (z/N)^N tabulated for z = 0..N
  so a pair costs a lookup. A class pair with a + b > N gets 0 in the class
  sum (its pairs all meet). In the pool accumulation the bootstrap term sums
  classes k ≤ 40 only: (1 − k/m)^m ≤ e^(−k), so the rest is under 2e-18 of
  the estimate.
- **Abundance accumulation** (`abundance = TRUE`) mirrors `chao1()` and
  `ace()`'s arithmetic on the pooled reads (tested equal at 1e-14).
  `bias_corrected = NULL` and `min_sites = NULL` mean vegan's choice per data
  type (Chao2 classic and 3 samples; Chao1 bias-corrected and 1 sample).
  With `min_sites = 1` the incidence estimators are `NA` at m = 1.
- **Groups:** factor levels (unused dropped), else sorted; `NA` groups left
  out. Group g's order k uses the same stream (seed, k) as an ungrouped run,
  so a group's result is identical to running its samples alone (tested
  for every method). A `permutations` matrix needs `groups = NULL`.
  `collector` uses each group's samples in input order.
- **Results:** `species_accumulation()` as planned (`sites` an integer m;
  `richness_perm` orders × samples, a list by group with groups; `n_sites`
  named by group). `species_pool()` adds `ice`, `ice_se`, `ice_lower`,
  `ice_upper`, and the attributes `bias_corrected` and `cutoff` (they
  qualify columns). `species_pool_accumulation()` rows go by group,
  estimator, then sites; attributes `n_perm`, `conf_level`, `n_sites`.
- **Threads:** random orders in tasks of 8 per group; closed forms by row;
  bootstrap pairs by feature into per-feature slots summed in order;
  summaries by column. All `identical()` for `cpus` 1, 2, 4.
- **No ported code**, so no `inst/COPYRIGHTS` stanza or `Authors@R` change.
- **Plots:** as planned; the pool-accumulation subtitle is "Mean of N orders;
  bands: 95% of orders".
- The plan's identity "exact = `hill_extrapolation(incidence = TRUE, q =
  0)`" waits for item 89.


## Outcome (from the implementing session's final report)

Committed in 96ec2e6 (2026-11-29), merged with items 67 and 71 in a18d841.

- **Reference comparisons** (vegan 2.7-8 on dune, BCI, a 60-sample table
  with an empty sample, and edge tables with Q₂ = 0, Q₁ = 0, Q₁ = Q₂ = 0,
  Q₁ = 1, N = 2): `specaccum()` exact (conditional sd, and unconditional
  with each `gamma`), coleman, collector and random (given vegan's
  permutation matrix, per-order curves identical) all ≤ 1e-12 relative
  (largest absolute: 3.7e-13 on BCI's exact curve); rarefaction's richness
  ≤ 1e-12 and its sd ≤ 1e-9 relative (4.7e-10 absolute on BCI: vegan's
  `lchoose()` path; ecodive's is rarefaction_curve()'s running products).
  `specpool()` (both `smallsample`) ≤ 1e-12, except `jack1.se` by design
  (✱5; the exact relation is tested). `poolaccum()` and `estaccumR()`
  means, sd and type-7 envelopes ≤ 1e-12. iNEXT 3.0.2: Chao2 equals the
  unrounded `AsyEst` to 1e-12; `ChaoRichness()`'s SE and interval to its 3
  printed decimals (Q₁ ≥ 2). SpadeR 0.1.1: ICE estimate, SE and interval,
  Chao2 and both jackknives to its 3 decimals (Q₁ ≥ 2); bias-corrected
  Chao2's SE within 0.3% (SpadeR's approximation).
- **Tests:** 779 in test-species_accumulation.r and 3 smoke tests; 100% line
  coverage of the new R and C code. Both suites on an -O2 install: CRAN 610
  and full 44,227 (baseline 607 and 43,448), and after merging items 67 and
  71, 618 and 45,387, all ok. `R CMD check --no-manual --ignore-vignettes`:
  1 NOTE (installed size, as before).
- **Speed** (4-core container). 400 samples × 5,000 features (3% dense):
  vegan's exact curve 226 s (its D × D correlation matrix), ecodive 0.015 s
  on 1 thread; random 5.0 s vs 0.013 s; `specpool()` 5.2 s vs 0.036 s;
  `poolaccum()` 12.9 s vs 0.042 s; `estaccumR()` 115 s vs 0.04 s. 1,000
  samples × 20,000 features (400,000 non-zeros), 1 / 4 threads: exact
  0.24 / 0.10 s, unconditional 0.63 / 0.25 s, random (100 orders) 0.06 /
  0.04 s, `species_pool()` 0.53 / 0.25 s, pool accumulation 0.15 / 0.09 s,
  abundance 0.17 / 0.09 s; vegan took 110 s (random), 267 s (`specpool()`)
  and 198 s (`poolaccum()`) on the dense copy.
- **For item 89 (`hill_extrapolation(incidence = TRUE)`):** in
  `src/species_accumulation.c`, `sa_setup()` builds each group's incidence
  table (samples' feature lists, each feature's Yᵢ, the distinct classes
  `sa_kval`/`sa_kQ`), from which `rc_absence()` gives the q = 0
  interpolation exactly as `closed_worker()` does; `chao2_est()` (with the
  (T − 1)/T factor), `ice_est()` and `delta_var()` are static there and can
  move to `ecodive.h` if item 89 wants Chao2 or ICE asymptotes. The plan's
  identity tests (exact curve = q = 0 interpolation; Chao2 = q = 0
  asymptote) belong to item 89.
- **Open:** whether to keep the corrected first-jackknife SE (✱5) or match
  vegan's; the exact conditional variance (Q2's `conditioned = 'exact'`);
  weights and `fitspecaccum()` models (Later).
