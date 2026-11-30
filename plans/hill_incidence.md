# `hill_extrapolation(incidence = TRUE)`, `hill_standardize(incidence = TRUE)`: incidence-based (sample-based) Hill numbers, iNEXT-style

**Priority:** 89 (added 2026-11-28). **Tier:** **clean room**, as
[hill_extrapolation.md](hill_extrapolation.md) was: iNEXT 3.0.2 (CRAN,
2025-07-30) is GPL (≥ 3) (`DESCRIPTION`, re-checked 2026-11-28). Work only
from the papers (Chao et al. 2014, main text, Table 2 and Appendices C, H
and the bootstrap appendix; Colwell et al. 2012; Chao et al. 2023's Table
2 for the Shannon extrapolation), iNEXT's documentation (Rd and vignette)
and its outputs. Don't open iNEXT's `R/` or `src/`, nor the R code in the
paper's Ecological Archives supplement. References checked 2026-11-28:

| Reference | Licence (how verified) | Use |
|:----------|:-----------------------|:----|
| iNEXT 3.0.2 `iNEXT(datatype = 'incidence_freq' / 'incidence_raw')`, `estimateD()`, `ChaoRichness()`, `ChaoShannon()`, `ChaoSimpson()`, `DataInfo()` | GPL (≥ 3) (CRAN `DESCRIPTION`) | **output-only**; fixture source |
| iNEXT.3D, iNEXT.4steps (Chao lab) | GPL (≥ 3) (CRAN) | not needed (same estimators for taxonomic diversity) |
| SpadeR 0.1.1 `Diversity(datatype = 'incidence_freq')` | GPL (≥ 3) (CRAN `DESCRIPTION`) | not needed |
| EstimateS 9.1 | freeware, closed source (User's Guide) | not needed |
| hillrep, pynext | GPL descendants (see [hill_extrapolation.md](hill_extrapolation.md), "Permissive implementations") | excluded |
| spacc 0.11.0 (MIT, 2026-10) | CRAN `DESCRIPTION` | not opened (provenance unknown; see [species_accumulation.md](species_accumulation.md)) |

Read [README.md](README.md), [hill_extrapolation.md](hill_extrapolation.md)
(whose code this extends; especially its "Decisions made while
implementing") and [species_accumulation.md](species_accumulation.md)
(which shares the q = 0 curve).


## What it is

`hill_extrapolation()` treats each sample's **reads** as the sampling
units of one assemblage (iNEXT's `datatype = 'abundance'`). Chao et al.
(2014) give a parallel framework for **incidence data**: a set of T
sampling units (samples) per assemblage, each scored only for which
features are present. Each feature i has an incidence frequency Y_i (the
number of the T samples it occurs in), and Hill numbers are defined on
**relative incidences**. The same three products follow:

- rarefaction to t < T samples and extrapolation to T + t* samples,
  for q = 0, 1, 2;
- **sample coverage** for incidence data (Chao et al. 2014, Appendix C):
  the expected share of the assemblage's incidences that belong to
  features found in t samples;
- asymptotes: Chao2 (q = 0), the incidence Shannon estimator, the
  incidence Simpson estimator; and bootstrap intervals.

For microbiome data this answers "how many taxa does this **body site,
treatment arm or habitat** hold, and have we sampled enough subjects?":
the gamma diversity of a group of samples, compared at equal numbers of
samples or at equal sample coverage. It is the per-group, extrapolating
counterpart of [species_accumulation.md](species_accumulation.md)'s
curves. Per-read depth doesn't matter (only presence does), so unequal
sequencing depths affect it only through detection.

**Demand** (retrieved 2026-11-28). OpenAlex citations 2022–26: Chao et
al. (2014) 3,030 (W2171783890; it defines both data types, and most of its
citations are for abundance data); Colwell et al. (2012) 678
(W2116601594); iNEXT (Hsieh et al. 2016) 3,545 (W2460850757). Europe PMC
microbiome full-text mentions 2022–26, each with `AND (microbiome OR
microbiota) AND PUB_YEAR:[2022 TO 2026]`:

| Query (before the AND) | Hits |
|:-----------------------|-----:|
| `(iNEXT)` | 268 |
| `(iNEXT AND incidence)` | 43 |
| `(iNEXT AND (incidence_freq OR incidence_raw OR "incidence data" OR "incidence-based"))` | 5 |
| `("sample-based rarefaction" OR "sample-based extrapolation" OR "incidence-based rarefaction")` | 43 |
| `("sample coverage" OR "coverage-based rarefaction")` | 384 |

**Scores:** demand **2** (the incidence mode is a minority use of iNEXT in
microbiome papers: about 43 mentions); effort **2** (low-to-medium: the
estimators are item 64's with (T, U) in place of (n, n), but the q = 1, 2
forms and the bootstrap must be confirmed on iNEXT's outputs, clean room).
D − E = **0**.


## Names: an argument, not a new function

README: "Methods with several named variants get one function each ...
Use an argument only for options that every reference also treats as an
argument." Every reference treats the data type as an option of one
method: iNEXT (`datatype`), iNEXT.3D and iNEXT.4steps (`datatype`), SpadeR
(`datatype`), EstimateS (file types). The estimators, coverage, knots,
coverage inversion and bootstrap are the same code with two constants
changed. So, **recommended:** a new argument on the two existing
functions,

- **`incidence = FALSE`**: `TRUE` makes every group of samples (from
  `groups`) one assemblage, and its samples the sampling units;
- **`groups = NULL`, `data = NULL`**: the glossary's pair, by
  `per_sample()`'s rule; `NULL` = all samples form one assemblage. In
  this first version `groups` is an error when `incidence = FALSE`
  ("`groups` is used only with `incidence = TRUE`"); see Later.

Rejected: iNEXT's `datatype = 'incidence_raw'` (a string for one switch;
ecodive takes the samples × features table, so iNEXT's `incidence_freq`
input format, a vector of T and the Y_i, is data handling, which stays in
rbiom); separate functions `hill_incidence()` / `hill_incidence_standardize()`
(they would duplicate both signatures and result classes for one switch).
**Ask the user** (Q1).

The arguments that count "depth" (`depths`, `max_depth`, `n_depths`,
`hill_standardize(depth =)`) count **samples** when `incidence = TRUE`;
the docs say so. The result tables rename their columns as iNEXT does
(iNEXT reports `m` for abundance and `t` for incidence): see Results.


## Design

### Signatures (the new arguments follow `q`)

```r
hill_extrapolation(
  counts, q = c(0, 1, 2), incidence = FALSE, groups = NULL, data = NULL,
  depths = NULL, max_depth = NULL, n_depths = 40L, n_boot = 50L,
  conf_level = 0.95, margin = 1L, seed = 0L, cpus = n_cpus() )

hill_standardize(
  counts, q = c(0, 1, 2), incidence = FALSE, groups = NULL, data = NULL,
  coverage = NULL, depth = NULL, n_boot = 50L, conf_level = 0.95,
  margin = 1L, seed = 0L, cpus = n_cpus() )
```

Inserting arguments after `q` changes positional calls with four or more
positional arguments; the functions are unreleased (2.4.0), so that is
acceptable, but **Ask the user** (Q2) whether to append them before
`margin` instead.

- With `incidence = TRUE`, `counts` may be any non-negative table (only
  > 0 is used); integer counts are not required.
- An assemblage with T = 1 sample can't be extrapolated (every feature
  has Y_i = 1, so Q_2 = 0 and T − 1 = 0): give its observed values and
  `NA` elsewhere, with a warning naming it.

### Notation (Chao et al. 2014, "Sample-based (incidence) data")

For one assemblage: T sampling units, Y_i the incidence frequency of
feature i, S_obs = #{Y_i > 0}, Q_k = #{Y_i = k}, U = Σ_i Y_i (total
incidences). Abundance data's (n, X_i, f_k) become (T, Y_i, Q_k) wherever
n is the **binomial size** (the number of units drawn), and **U** wherever
n is the **total** that relative frequencies are divided by. In
abundance data both are n; that is the only structural change.

### Estimators (Chao et al. 2014, Table 2 and its footnotes)

Binomial ratios by the existing running products (`rc_absence()` /
`hx_absence()` with N = T).

- **Reference coverage** (Table 2 footnote; Appendix C):
  Ĉ(T) = 1 − (Q_1/U) [(T − 1) Q_1 / ((T − 1) Q_1 + 2 Q_2)]; ✱ with Q_2 = 0
  the abundance case's Appendix G variant, (T − 1)(Q_1 − 1)/((T − 1)(Q_1
  − 1) + 2), is expected (iNEXT does the same for abundance data).
- **Undetected richness** (Chao2, Chao 1987; Appendix C, Eq. C.5):
  Q̂_0 = ((T − 1)/T) Q_1² / (2 Q_2), or ((T − 1)/T) Q_1 (Q_1 − 1)/2 when
  Q_2 = 0 (✱ confirm the Q_2 = 0 form and whether iNEXT's incidence Chao2
  uses the bias-corrected form throughout; item 64 found Chao1 classic
  with the bias-corrected fallback).
- **Interpolation, t < T** (Table 2):
  - q = 0: S_obs − Σ_i C(T − Y_i, t)/C(T, t) (minimum-variance unbiased;
    the same number as `species_accumulation(method = 'exact')`).
  - q = 1: exp[−Σ_k (k/Û_t) log(k/Û_t) Q̂_k(t)], with Q̂_k(t) = Σ_{Y_i ≥ k}
    C(Y_i, k) C(T − Y_i, t − k)/C(T, t) (Appendix H, Eq. H.5) and
    **Û_t = t U / T**, the estimated expected number of incidences in t
    units. Since Σ_k k Q̂_k(t) = Û_t exactly (the hypergeometric mean), the
    exponent is log Û_t − (1/Û_t) Σ_i E[K_i log K_i], K_i ~
    Hypergeometric(T, Y_i, t): `hx_hyper_entropy()` per incidence class
    with T for N and Y for X, divided by Û_t instead of m.
  - q = 2: 1 / Σ_k (k/Û_t)² Q̂_k(t) = Û_t² / [Û_t + (t (t − 1)/(T (T −
    1))) Σ_i Y_i (Y_i − 1)] (from E[K²] of the hypergeometric; ✱ check
    this equals Table 2's estimator on iNEXT's outputs).
  - Coverage: Ĉ(t) = 1 − Σ_i (Y_i/U) C(T − Y_i, t)/C(T − 1, t) (Table 2,
    last row). Note the weights Y_i/U do not sum to 1 over a C(T − 1, t)
    ratio as the abundance weights X_i/n do; `rc_coverage()` divides by
    its N, so the incidence call scales by T/U (a new argument or a thin
    wrapper; `rc_coverage()`'s abundance results must stay unchanged).
- **At t = T:** observed values: S_obs; exp(−Σ_i (Y_i/U) log(Y_i/U));
  1/Σ_i (Y_i/U)²; and Ĉ(T).
- **Extrapolation, T + t*:**
  - q = 0 (Colwell et al. 2012; Chao et al. 2014, Table 2):
    S_obs + Q̂_0 [1 − (1 − Q_1/(T Q̂_0 + Q_1))^{t*}].
  - q = 1: Chao et al.'s (2023) unified form, as item 64 found iNEXT 3
    uses for abundance data: D_obs + (D̂(∞) − D_obs)[1 − (1 − β̂)^{t*}],
    β̂ = (D_obs − D(T − 1))/(D̂(∞) − D(T − 1)). ✱ Confirm on iNEXT's
    incidence outputs (b in the protocol).
  - q = 2: the interpolation formula with t = T + t* (Û_t = tU/T); ✱
    confirm.
  - Coverage: 1 − (Q_1/U)[(T − 1) Q_1/((T − 1) Q_1 + 2 Q_2)]^{t* + 1} (✱
    the Q_2 = 0 variant).
- **Asymptotes** (Table 2 footnote):
  - q = 0: S_obs + Q̂_0 (Chao2).
  - q = 1: exp(Ĥ), Ĥ the incidence entropy estimator of Appendix H, Eq.
    H.7. Expected form (✱ confirm): the abundance estimator of Chao, Wang
    & Jost (2013) applied to the Y_i with T in place of n, rescaled:
    Ĥ = (T/U) [Σ_{k=1}^{T−1} (1/k) Σ_{1 ≤ Y_i ≤ T−k} (Y_i/T) C(T − Y_i,
    k)/C(T − 1, k) + (Q_1/T)(1 − A)^{1−T} (−log A − Σ_{r=1}^{T−1} (1/r)(1 −
    A)^r)] + log(U/T), with A = 2 Q_2/((T − 1) Q_1 + 2 Q_2) (and the Q_2 = 0
    variant). `hx_hhat()` computes the bracket already.
  - q = 2: (1 − 1/T) U² / Σ_i Y_i (Y_i − 1) (Table 2 footnote: the
    incidence Simpson estimator); infinite when every feature is in one
    unit, as item 64's abundance case.
- **Coverage-based depths:** the same inversion; above T,
  t* = log(U (1 − C)/Q_1)/log B − 1, B = (T − 1) Q_1/((T − 1) Q_1 + 2
  Q_2); below T, item 64's interpolation search between whole t.
- **Knots and endpoint:** as item 64's (a) rule with T for n; default
  endpoint 2T (iNEXT's docs: "double the reference sample size").

### Bootstrap (Chao et al. 2014, the incidence part of the bootstrap appendix; ✱ every step)

Per assemblage:

1. The bootstrap assemblage: S_obs + ⌈Q̂_0⌉ features. A detected feature
   gets incidence probability π̂_i = (Y_i/T)[1 − λ̂ (1 − Y_i/T)^T], with
   λ̂ chosen so the undetected share matches the coverage deficit:
   λ̂ = (U/T)(1 − Ĉ(T)) / Σ_i (Y_i/T)(1 − Y_i/T)^T; each undetected
   feature gets (U/T)(1 − Ĉ(T))/⌈Q̂_0⌉.
2. A replicate draws each feature's Y*_i ~ Binomial(T, π̂_i)
   **independently** (incidence is a product of Bernoullis, not a
   multinomial), using `rng_binom()` (`src/rng_binomial.c`, NumPy's
   sampler, already ported). Features with Y*_i = 0 drop out.
3. Every output is recomputed from the Y*_i; SE = sd over replicates;
   intervals and lower-limit clipping as item 64's (d).

Black-box items: (d1) the exact π̂_i and λ̂ (from iNEXT's interval widths
on tiny assemblages, and if possible by rebuilding iNEXT's draws after
`set.seed()` and feeding them through item 64's `hx_run(boot =)` hook, as
item 64 did with `rmultinom()`; the incidence draws are likely
`rbinom()` calls in some order: find it by matching); (d2) whether
asymptotic SEs again use a fixed 100 replicates.

**Streams and threads:** replicate b of assemblage g uses PCG stream
`(seed, g * n_boot + b)`, as item 64 (assemblage index for sample index).
Tasks of 8 replicates, Welford within, Chan's update across tasks in
order: identical for any `cpus`.

### C changes (`src/hill_extrapolation.c`)

- `hx_t` gains `T` (binomial size) and `U` (normalizer); abundance sets
  both to n, so abundance results are bit-for-bit unchanged (a test
  checks `identical()` against outputs saved before the change).
- Frequency counts come from the incidence frequencies: one pass over the
  stored values per group, counting presence per feature (O(nnz)); the
  group's Q_k feed `hx_prepare()` as the f_k do now.
- Bootstrap draws switch from the multinomial to independent binomials
  when `incidence`.
- Cost: an assemblage has at most T ≤ a few thousand units, so incidence
  runs are cheaper than abundance runs at 10⁴–10⁵ reads.

### Results

As item 64's, with these differences when `incidence = TRUE`:

- The per-assemblage column is `group` (the group's label, or `"all"`),
  not `sample`; the count column is `units`, not `depth` (iNEXT: `t`
  instead of `m`).
- `info`: `group, units` (T), `incidences` (U), `s_obs, coverage, q1,
  ..., q10` (iNEXT's `DataInfo()` for incidence: `T, U, S.obs, SC,
  Q1..Q10`).
- `hill_standardize()`: rows are groups; attribute `units` instead of
  `depth`.
- New attribute `incidence` (`TRUE`/`FALSE`): it qualifies every value
  (rule 1 of "Result attributes"), and `plot()` reads it for its labels.


## Overlap with species_accumulation.md

The q = 0 interpolation here is `species_accumulation(method = 'exact')`'s
curve, and the q = 0 asymptote is `species_pool()`'s Chao2. **Ownership
(recommended, decided with [species_accumulation.md](species_accumulation.md)'s
Q1):** this plan owns Hill numbers of all three orders, their
**extrapolation**, coverage and bootstrap intervals (iNEXT's view);
`species_accumulation()` owns vegan's accumulators and their analytic sds;
`species_pool()` owns the analytic pool estimators and their SEs. The
shared numbers come from one C helper (the q = 0 sum over incidence
classes with `rc_absence()`), and each plan's tests check the agreement
(1e-14 for the curve; 1e-12 for Chao2's point estimate).


## Reference implementations

- **Fixtures:** extend `data-raw/expected/hill_extrapolation.r` (iNEXT
  3.0.2 in a scratch library) with incidence cases:
  `iNEXT(x, q = c(0, 1, 2), datatype = 'incidence_freq')` and
  `'incidence_raw'` (both should agree; check), `estimateD(...,
  datatype = 'incidence_freq', base = 'size' | 'coverage')`,
  `ChaoRichness()`, `ChaoShannon()`, `ChaoSimpson()`, `DataInfo()`.
  Data: iNEXT's `ant` and `ciliates` incidence examples (Chao et al.
  2014's Example 2 uses the ant data; its printed values are a second
  check); `ex_counts` with a grouping; a 60-sample sparse table in three
  groups; edge assemblages with Q_2 = 0, Q_1 = 0, every feature in one
  unit, T = 2.
- **Black-box protocol (do first; record every answer here):** (a) the
  knots with T for n; (b) the q = 1 and q = 2 extrapolation forms;
  (c) Ĉ(T), Q̂_0 and Ĥ with Q_2 = 0 and Q_1 = 0; (d) the bootstrap (d1,
  d2 above); (e) `incidence_raw` versus `incidence_freq` (same values?);
  (f) `estimateD()`'s default levels for incidence data.


## Plotting

`plot.ecodive_hill_extrapolation()` unchanged except labels from the
`incidence` attribute: x label "Number of sampling units" (Chao et al.
2014, Fig. 5) instead of "Number of reads"; one colour per group; titles
as item 64's ("Sample-size-based ..." stays: iNEXT uses it for both).


## Tests (added to `tests/full/test-hill_extrapolation.r`)

- Every iNEXT incidence fixture at 1e-10 (point estimates, coverage,
  asymptotes, `DataInfo`), `estimateD()` at 1e-10 (and item 64's 1e-5
  where iNEXT searches for a coverage depth).
- Identities: q = 0 interpolation equals `species_accumulation(method =
  'exact')` (once it exists) at 1e-14; the q = 0 asymptote equals
  `species_pool()`'s Chao2; the incidence code with T and U both set to
  n (internal hook) reproduces the abundance results exactly.
- The ant example reproduces the paper's printed numbers.
- SEs from 2,000 replicates within 10% of iNEXT's (as item 64), and
  exactly, given iNEXT's own draws through the hook, if (d1) finds them.
- Abundance outputs are `identical()` to before the change.
- `identical()` for `cpus` 1, 2, 4 and for replicate splits.
- Edge cases: T = 1 (warning, `NA`s), T = 2; Q_2 = 0; Q_1 = 0; every
  feature in one unit (infinite Simpson asymptote); an empty sample inside
  a group (counts as a unit with no incidences: ✱ check what iNEXT's
  `incidence_raw` does with an all-zero column); `groups` without
  `incidence` (error); non-integer counts allowed with `incidence = TRUE`.
- Smoke: one line, `incidence = TRUE`, `n_boot = 2`.


## Docs

On `?hill_extrapolation`: a section "Incidence data" (what a sampling unit
is; gamma diversity of a group; relative incidence; coverage for
incidence data; that read depth enters only through detection; choosing
T for a study), an example with `groups`, and "Differences from iNEXT"
(the input is the samples × features table, not `incidence_freq`; the
RNG; column names). NEWS (under the feature's entry). parameter_names.md:
`incidence` (new row), `groups` (add these functions to its users).


## Open questions

1. **Ask the user:** an `incidence` argument on `hill_extrapolation()`
   and `hill_standardize()` (recommended: every reference treats the data
   type as an option), or a separate pair of functions?
2. **Ask the user:** insert `incidence`, `groups`, `data` after `q`
   (recommended: they change what the other arguments mean), or append
   them before `margin` so existing positional calls keep working?
3. **Ask the user:** the result columns `group` / `units` in incidence
   mode (iNEXT renames `m` to `t`), or keep `sample` / `depth` for both?


## Later

- `groups` with abundance data: pool each group's reads into one
  assemblage (iNEXT on summed columns), for gamma diversity by reads.
- Orders other than 0, 1, 2 (as item 64's Later steps).
- Coverage-based comparisons of groups with a test (Chao et al. 2014's
  "non-overlapping intervals" are not a test).


## References

- Chao, A. (1987). Estimating the population size for capture-recapture
  data with unequal catchability. *Biometrics*, 43, 783–791.
  doi:10.2307/2531532
- Chao, A., Gotelli, N. J., Hsieh, T. C., Sander, E. L., Ma, K. H.,
  Colwell, R. K., & Ellison, A. M. (2014). Rarefaction and extrapolation
  with Hill numbers: a framework for sampling and estimation in species
  diversity studies. *Ecological Monographs*, 84, 45–67.
  doi:10.1890/13-0133.1 (main text and Table 2 read 2026-11-28 from the
  published PDF at uvm.edu/~ngotelli; appendices at Ecological Archives
  M084-003)
- Chao, A., Wang, Y. T., & Jost, L. (2013). Entropy and the species
  accumulation curve: a novel entropy estimator via discovery rates of new
  species. *Methods in Ecology and Evolution*, 4, 1091–1100.
  doi:10.1111/2041-210X.12108
- Chao, A., Thorn, S., Chiu, C.-H., et al. (2023). Rarefaction and
  extrapolation with beta diversity under a framework of Hill numbers: the
  iNEXT.beta3D standardization. *Ecological Monographs*, 93, e1588.
  doi:10.1002/ecm.1588
- Colwell, R. K., Chao, A., Gotelli, N. J., Lin, S.-Y., Mao, C. X.,
  Chazdon, R. L., & Longino, J. T. (2012). Models and estimators linking
  individual-based and sample-based rarefaction, extrapolation and
  comparison of assemblages. *Journal of Plant Ecology*, 5, 3–21.
  doi:10.1093/jpe/rtr044
- Hsieh, T. C., Ma, K. H., & Chao, A. (2016). iNEXT: an R package for
  rarefaction and extrapolation of species diversity (Hill numbers).
  *Methods in Ecology and Evolution*, 7, 1451–1456.
  doi:10.1111/2041-210X.12613


## Decisions made while implementing (2026-11-30)

The user's answers to the upfront questions:

- **Q1:** an `incidence` argument on `hill_extrapolation()` and
  `hill_standardize()`, not a separate pair of functions.
- **Q2:** `incidence`, `groups`, `data` come right after `q`.
- **Q3:** in incidence mode the per-assemblage column is `group` and the
  count column `units`; `info` has `group, units, incidences, s_obs,
  coverage, Q1..Q10` (upper case, so the frequency counts can't be taken
  for `hill_standardize()`'s order columns `q0`, `q1`, `q2`).
  `hill_standardize()` has attribute `units` instead of `depth`, and `base
  = 'units'` instead of `'depth'`.

Settled from iNEXT 3.0.2's incidence outputs (the black-box protocol):

- **(a) Knots:** item 64's rule with T for n (default endpoint 2T),
  matched on the ant, ciliates and simulated groups.
- **(b) Extrapolation:** every Table 2 form in the plan holds as written.
  Shannon diversity above T is Chao et al.'s (2023) unified form with
  β̂ = (D_obs − D(T − 1))/(D̂(∞) − D(T − 1)), as for abundance data; the
  q = 2 interpolation and extrapolation are 1/(ρ/t + (t − 1)/t ρ² S₂ᵀ),
  ρ = T/U, S₂ᵀ = ΣY(Y − 1)/(T(T − 1)), the same number as the plan's
  Û_t²/[Û_t + ...] form. All match to ≤ 4e-13.
- **One structural change, not two constants:** the C code keeps item 64's
  arithmetic in "T-form" (T for n, the Y_i for the X_i) and rescales where
  relative incidences divide by U: entropy H = ρ H_T − log ρ (so the
  interpolated Shannon exponent and the plan's Ĥ of Appendix H, (T/U)
  [bracket] + log(U/T), are the same rescaling), coverage C = 1 − ρ(1 −
  C_T) (computed as 1 − ρ s/(T − t) to keep precision), and U in Ĉ(T),
  the extrapolated coverage and its closed-form inversion. Richness needs
  nothing. At t = 1 richness is U/T (not 1). Abundance data is ρ = 1,
  and its outputs are bit-for-bit those of the code before the change
  (checked with `identical()` on seven calls, point estimates and
  bootstrap, against an install of 686c664; the internal `info` matrix
  gained a U column).
- **(c) Q₂ = 0, Q₁ = 0, all singletons, Q₁ = 1, a feature in every unit:**
  Chao2 with Q₁(Q₁ − 1)/2 when Q₂ = 0, and the (T − 1)(Q₁ − 1) variant in
  Ĉ, its extrapolation and A, as for abundance; all match.
- **The Simpson asymptote** is the closed form (1 − 1/T) U²/ΣY(Y − 1)
  (Table 2's footnote). iNEXT's incidence `AsyEst` differs from it by up to
  2e-7 relative, with either sign, and with every feature in one unit it
  gives a large finite number (1/(1.5·√ε) for T = 3, U = 4) where the
  formula is infinite: a numerical evaluation inside iNEXT (its abundance
  asymptote, by contrast, matched item 64 exactly). ecodive keeps the
  closed form (Inf there, as for abundance data); the tests compare that
  value at 1e-6 and say why; documented under "Differences from iNEXT".
- **(d) Bootstrap (d1):** the plan's assemblage exactly: detected features
  π̂_i = (Y_i/T)[1 − λ̂(1 − Y_i/T)^T], λ̂ = (Q₁/T)B / Σ(Y/T)(1 − Y/T)^T (the
  T-form coverage deficit), and ⌈Q̂₀⌉ undetected features of (Q₁/T)B/⌈Q̂₀⌉
  each, sorted most likely first. iNEXT draws **each feature's B
  replicates in turn**, `rbinom(B, T, π_i)` feature after feature (the
  matrix filled by rows), found by matching standard errors and the number
  of uniforms consumed (102 × 10 for nboot = 2 on a 10-feature assemblage:
  the curves' 2 replicates, then the asymptotes'). A warning iNEXT printed
  from `ChaoSimpson()` showed a `matrix(rbinom(length(pi.star) * B, t,
  pi.star), ncol = B)` call; that was output, not source, and isn't the
  order `iNEXT()` uses. With these draws through the hook, ecodive
  reproduces iNEXT's size-based, coverage and asymptotic SEs to 1e-10
  (Simpson asymptote 1e-5, its numerical error above), `estimateD(base =
  'size')` to 1e-10, and fixed-coverage SEs to 1e-4 (iNEXT's search).
  **(d2):** the asymptotes again use 100 replicates after the curves'.
  ecodive draws Y*_i ~ Binomial(T, π̂_i) with NumPy's sampler from replicate
  b's own stream; a replicate with no incidences at all gives 0 for every
  Hill number and coverage (iNEXT gives no rule; possible only for tiny
  groups).
- **(e)** `incidence_raw` and `incidence_freq` give iNEXT identical curves;
  an all-zero column of `incidence_raw` counts as a unit (T + 1), as
  ecodive's empty sample in a group does (and as `species_accumulation()`).
- **(f) `estimateD()`:** default levels as for abundance with T: base size,
  the smallest 2T; base coverage, the smallest Ĉ(2T). iNEXT's `SC` column
  carries its search error (≈1e-7), even for the group that sets the level.
- **iNEXT fails for T ≤ 2** ("Error in yi[i]:(nT - 1)"), and on small
  assemblages its incidence code also fails at random: it draws from R's RNG
  even with `nboot = 0` (its point estimates don't depend on the draws).
  The fixture generator retries with seeds 1, 2, ... ecodive computes every
  estimate for T = 2 (tested against the formulas by hand).

Other decisions:

- **Groups** go through species_accumulation's `sa_input()` (factor levels,
  unused dropped, else sorted; `NA` left out; `NULL` = one group `"all"`),
  so `groups`/`data` behave as in `species_pool()`. With `incidence =
  FALSE`, `groups` or `data` is an error (first version; Later unchanged).
- **T = 1** (a group of one sample): a warning, one size row at one unit
  with the observed Hill numbers (no coverage or intervals), no coverage
  rows, `NA` asymptotes and `info$coverage`; `hill_standardize()` gives an
  `NA` row. A group with no incidences: warning, no rows, `NA`s (as an
  empty sample).
- **C:** `C_hill_ext()` gains `groups` and `n_groups`; with groups, one
  O(nnz) pass builds each group's incidence classes (`hx_groups()`), and
  everything downstream is item 64's code with `hx_t` carrying `U`, `ρ`
  and an `inc` flag. `hx_run(grp =)` passes them; the per-assemblage
  depth lists are per group. An extra `hx_run()` with no rows finds the
  groups with no incidences before the main run.
- **The shared q = 0 helper** with species_accumulation.c was not
  factored out: both already call `rc_absence()`-style running products,
  and the tests check the agreement instead (q = 0 curve = the exact curve
  at 1e-14; asymptote = `species_pool()`'s Chao2 at 1e-12).
- **Tests and fixtures** are a separate file and fixture,
  `test-hill_incidence.r` and `data-raw/expected/hill_incidence.r`
  (`hill_incidence.rds`, 68 KB), rather than extending item 64's, so its
  fixture needn't be regenerated. Tables are built in the test from the
  stored incidence frequencies (ant, ciliates) or stored (`sim`).
- **The paper's Example 2 numbers** weren't available offline; the test
  checks the ant h50m summary (T = 599, U = 5,976, S = 227, Q₁ = 49, Q₂ =
  23, Ĉ = 0.9918) instead.
- **Plot:** x label "Number of sampling units"; `samples =` selects
  groups. `alpha_test()` takes the incidence `hill_standardize()` matrix
  with one value per group (tested with `alpha_test(hs, 'cor', groups =
  elevation)`).


## Outcome (from the implementing session's final report)

Committed in ee897dd (2026-11-30).

- **Reference comparisons** (iNEXT 3.0.2, `datatype = 'incidence_freq'`, on
  ant, ciliates, a simulated 60-sample table in three groups and six edge
  assemblages): size-based estimates and coverage ≤ 4e-13 (Shannon
  extrapolation included), asymptotes q = 0, 1 ≤ 8e-14, observed values and
  `DataInfo` exact (coverage to its 4 printed digits). The Simpson asymptote
  differs by ≤ 2e-7 (iNEXT's numerical evaluation; see Decisions).
  `estimateD()` at 1e-10 (size base, and coverage base when extrapolating),
  1e-5 when rarefying to a coverage (iNEXT's search), 1e-10 at iNEXT's own
  fractional unit counts. Bootstrap SEs with iNEXT's own draws through the
  hook: 1e-10 (size-based, coverage, asymptotes q = 0, 1, `estimateD(base =
  'size')`), 1e-5 for the Simpson asymptote, 1e-4 at fixed coverage. With
  ecodive's draws, SEs from 2,000 replicates within 10% of iNEXT's.
  Identities: q = 0 curve = `species_accumulation()`'s exact curve (1e-14),
  q = 0 asymptote = `species_pool()`'s Chao2 (1e-12); one feature per unit
  (T = U) reproduces the abundance results (1e-14).
- **Abundance results** are `identical()` to those of 686c664 (seven calls,
  with bootstrap).
- **Tests:** 1,130 in test-hill_incidence.r plus 2 smoke tests. Both suites
  on an -O2 install: CRAN 661 and full 49,663 (baseline 659 and 48,533),
  all ok. Line coverage of src/hill_extrapolation.c 100%; of
  R/hill_extrapolation.r 100% after the last fixes (covr). `R CMD check
  --no-manual --ignore-vignettes`: 1 NOTE (installed size, as before).
  gcc -O2 -Wall -Wextra with _FORTIFY_SOURCE: no warnings.
- **Speed** (4 groups × 100 samples × 3,000 features, ~1,200 features per
  group, 50 replicates, 4-core container): iNEXT 42.9 s; ecodive 0.11 s on
  1 thread (≈ 400×), 0.056 s on 4, 0.036 s from a sparse matrix.
  `hill_standardize()`: 0.045 s.
- **Open:** `groups` with abundance data (Later); the paper's Example 2
  printed numbers weren't checked (not available offline).
