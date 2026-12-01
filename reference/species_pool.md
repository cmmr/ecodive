# Species Pool Estimates

How many features the habitat that a set of samples came from holds in
all, including those found in none of the samples: nonparametric
estimates of total richness from how often features recur across the
samples (Colwell & Coddington 1994). `species_pool()` gives each
estimate and its standard error for all samples, or per group of
samples; `species_pool_accumulation()` gives each estimate as samples
are added in random orders, to show whether it has levelled off.

## Usage

``` r
species_pool(
  counts,
  groups = NULL,
  data = NULL,
  small_sample = TRUE,
  bias_corrected = FALSE,
  cutoff = 10L,
  conf_level = 0.95,
  margin = 1L,
  cpus = n_cpus()
)

species_pool_accumulation(
  counts,
  groups = NULL,
  data = NULL,
  permutations = 100L,
  abundance = FALSE,
  min_sites = NULL,
  small_sample = TRUE,
  bias_corrected = NULL,
  cutoff = 10L,
  conf_level = 0.95,
  margin = 1L,
  seed = 0L,
  cpus = n_cpus()
)
```

## Arguments

- counts:

  A table of non-negative values (samples \\\times\\ features by
  default; see `margin`); only presence (a value above 0) is used,
  except with `abundance = TRUE`, which needs whole numbers.

- groups:

  Optional: one pool per group of samples, as vegan's
  `specpool(pool = )`. The name of a column of `data`, or a vector with
  one value per sample. Samples whose group is `NA` are left out.
  Default: `NULL`, all samples together.

- data:

  A data frame of sample metadata (matched to the samples by row name,
  else in order), when `groups` names one of its columns.

- small_sample:

  `TRUE` (the default) to multiply Chao2's added term by \\(N - 1)/N\\
  (Chiu et al. 2014; vegan's `smallsample`).

- bias_corrected:

  For `species_pool()`: `FALSE` (the default) for Chao2's classic form,
  \\Q_1^2 / (2 Q_2)\\, switching to the bias-corrected one only when
  \\Q_2 = 0\\ (as vegan and iNEXT); `TRUE` for the bias-corrected form,
  \\Q_1 (Q_1 - 1) / (2 (Q_2 + 1))\\, always. For
  `species_pool_accumulation()`, the same for Chao2, or with
  `abundance = TRUE` for Chao1 (as
  [`chao1()`](https://cmmr.github.io/ecodive/reference/chao1.md));
  `NULL` (the default) is vegan's choice: `FALSE` for Chao2 and `TRUE`
  for Chao1.

- cutoff:

  The largest number of samples (for ICE) or reads (for ACE) that counts
  as rare. Default: `10`.

- conf_level:

  The confidence level of the intervals (and of the envelopes of
  `species_pool_accumulation()`). Default: `0.95`.

- margin:

  The table's orientation: `1` (the default) if samples are rows, `2` if
  they are columns. Ignored for `phyloseq` and similar objects, whose
  orientation is known.

- cpus:

  The number of CPU threads to use. Default:
  [`n_cpus()`](https://cmmr.github.io/ecodive/reference/n_cpus.md).

- permutations:

  For `species_pool_accumulation()`: the number of random orders
  (default `100`), or a matrix with one order of the samples per row
  (only with `groups = NULL`). See
  [`species_accumulation()`](https://cmmr.github.io/ecodive/reference/species_accumulation.md)
  for the streams `seed` sets.

- abundance:

  For `species_pool_accumulation()`: `FALSE` (the default) for the
  incidence estimators above (vegan's `poolaccum()`), `TRUE` for Chao1
  and ACE of the pooled reads (vegan's `estaccumR()`).

- min_sites:

  For `species_pool_accumulation()`: the fewest samples reported.
  Default: `NULL`, vegan's: 3 (`poolaccum()`'s `minsize`), or 1 with
  `abundance = TRUE`. With one sample, the incidence estimates are `NA`.

- seed:

  An integer seed for the random orders. Order \\k\\ is drawn from its
  own random stream, `(seed, k)`, so the same seed gives the same orders
  for any `cpus`, and `species_pool_accumulation()` uses the same
  orders. Default: `0`.

## Value

`species_pool()`: a data frame of class
`c("ecodive_species_pool", "data.frame")`, one row per group (or one
row): `group` (only with `groups`), `n_sites` (\\N\\, counting samples
with no features), `observed`, `chao2`, `chao2_se`, `chao2_lower`,
`chao2_upper`, `jack1`, `jack1_se`, `jack2`, `boot`, `boot_se`, `ice`,
`ice_se`, `ice_lower`, `ice_upper`. The estimates are `NA` for a group
of one sample, with a warning. Attributes: `conf_level`, `small_sample`,
`bias_corrected`, `cutoff`.

`species_pool_accumulation()`: a data frame of class
`c("ecodive_species_pool_accumulation", "data.frame")`, one row per
group (if any), estimator and number of samples: `group` (only with
`groups`), `estimator` (a factor: `observed`, `chao2`, `jack1`, `jack2`,
`boot`, `ice`; or with `abundance = TRUE`, `observed`, `chao1`, `ace`),
`sites`, and over the random orders, `mean`, `sd`, and `lower` and
`upper`, the quantiles that leave (1 - `conf_level`) / 2 of the orders
outside on each side (R's
[`stats::quantile()`](https://rdrr.io/r/stats/quantile.html), type 7, as
vegan's `summary.poolaccum()`). These envelopes are of the estimates
over orders, not standard errors of the estimates. Attributes: `n_perm`,
`conf_level`, `n_sites`.

## Details

With \\N\\ samples, \\S\_{obs}\\ features found, \\Q_k\\ of them in
exactly \\k\\ samples (\\Q_1\\ "uniques", \\Q_2\\ "duplicates"), and \\A
= (N - 1)/N\\ (or 1 with `small_sample = FALSE`):

- **Chao2** (Chao 1987, with the small-sample factor \\A\\ of Chiu et
  al. 2014): \\S\_{obs} + A Q_1^2 / (2 Q_2)\\; with \\Q_2 = 0\\ (or
  `bias_corrected = TRUE`), \\S\_{obs} + A Q_1 (Q_1 - 1) / (2 (Q_2 +
  1))\\. Its standard error is Chiu et al.'s (2014), by the delta
  method; for both of vegan's forms this is vegan's. The interval is
  Chao's (1987) log-linear one, which never falls below \\S\_{obs}\\:
  \\S\_{obs} + T/K\\ to \\S\_{obs} + T K\\, with \\T = \hat S -
  S\_{obs}\\ and \\K = \exp(z \sqrt{\log(1 + \mathrm{se}^2/T^2)})\\.

- **First-order jackknife** (Burnham & Overton 1978): \\S\_{obs} + Q_1
  (N - 1)/N\\, with Smith & van Belle's (1984) standard error,
  \\\sqrt{(N - 1)/N \\ (\sum_s r_s^2 - Q_1^2/N)}\\, where \\r_s\\ is the
  number of uniques in sample \\s\\.

- **Second-order jackknife**: \\S\_{obs} + Q_1 (2N - 3)/N - Q_2 (N -
  2)^2 / (N (N - 1))\\ (no standard error, as in vegan).

- **Bootstrap** (Smith & van Belle 1984): \\S\_{obs} + \sum_i q_i\\,
  \\q_i = (1 - Y_i/N)^N\\, where \\Y_i\\ is the number of samples
  feature \\i\\ is in, with standard error \\\sqrt{\sum_i q_i (1 -
  q_i) + 2 \sum\_{i \< j} \[(Z\_{ij}/N)^N - q_i q_j\]}\\, \\Z\_{ij}\\
  being the number of samples with neither feature.

- **ICE**, the incidence-based coverage estimator (Lee & Chao 1994),
  with the coverage estimate of Chao & Chiu (2016, Eq. 12b), as SpadeR's
  `ChaoSpecies()`: features in at most `cutoff` samples are
  "infrequent"; \\S\_{freq} + S\_{infr}/C + Q_1 \gamma^2 / C\\, where
  \\C = 1 - (Q_1/U)(N-1)Q_1/((N-1)Q_1 + 2Q_2)\\ is the infrequent
  features' estimated coverage (\\U\\ their incidences) and \\\gamma^2\\
  their squared coefficient of variation, \\\max\[(S\_{infr}/C)
  (N/(N-1)) \sum\_{k \le cutoff} k(k-1)Q_k / (U(U-1)) - 1, 0\]\\. Its
  standard error is by the delta method, and its interval log-linear, as
  Chao2's.

`species_pool_accumulation(abundance = TRUE)` instead pools the reads of
the samples added so far and gives their Chao1 and ACE estimates, as
[`chao1()`](https://cmmr.github.io/ecodive/reference/chao1.md) and
[`ace()`](https://cmmr.github.io/ecodive/reference/ace.md) give them for
one sample (vegan's `estaccumR()`).

**The estimates are lower bounds** of the true richness (vegan's and
EstimateS's caution): features too rare to be seen leave no trace in the
frequencies. Chao suggests Chao2 is reliable only while uniques are
under half of all incidences, \\Q_1 / U \< 0.5\\ (as EstimateS's guide
quotes it). For curves of richness against samples, see
[`species_accumulation()`](https://cmmr.github.io/ecodive/reference/species_accumulation.md).

## Differences from vegan

- vegan's `specpool()` subtracts \\Q_1/N\\, not \\Q_1^2/N\\, in the
  first jackknife's variance (its vignette prints the same formula). The
  jackknife variance, \\(N-1)/N \sum_s (r_s - \bar r)^2\\, has
  \\Q_1^2/N\\, as Smith & van Belle (1984) and Heltshe & Forrester
  (1983); ecodive uses it, so `jack1_se` is smaller than vegan's
  `jack1.se` wherever \\Q_1 \> 1\\: by \\\mathrm{se}^2\_{vegan} -
  \mathrm{se}^2 = (Q_1^2 - Q_1)(N-1)/N^2\\.

- `species_pool()` adds intervals, ICE, `bias_corrected` and groups
  given as `groups`/`data`. With one sample, vegan returns the observed
  richness for each estimate; ecodive returns `NA`.

- `species_pool_accumulation()` orders come from ecodive's own random
  streams, so they differ from vegan's within random error unless both
  are given the same `permutations` matrix.

## Differences from iNEXT and SpadeR

iNEXT's `ChaoRichness()` and SpadeR's `ChaoSpecies()` give the same
Chao2 and ICE, standard errors and intervals when \\Q_1 \ge 2\\; with
\\Q_1 \le 1\\ they switch to other variances, while ecodive keeps the
delta method's (vegan's, for Chao2), whose standard error is 0 when
\\Q_1 = 0\\, so that the interval is the estimate. SpadeR's
bias-corrected Chao2 (when \\Q_2 \> 0\\) uses Chao's approximate
variance; ecodive uses the delta method's (as vegan with \\Q_2 = 0\\),
which differs by under a few percent. SpadeR's jackknife standard errors
are by the delta method, not the jackknife's.

## Same names in other packages

None.
[`vegan::specpool()`](https://vegandevs.github.io/vegan/reference/specpool.html),
[`vegan::poolaccum()`](https://vegandevs.github.io/vegan/reference/specpool.html),
[`vegan::estaccumR()`](https://vegandevs.github.io/vegan/reference/specpool.html),
`fossil::spp.est()` and `SpadeR::ChaoSpecies()` give these estimates.

## References

Burnham, K. P., & Overton, W. S. (1978). Estimation of the size of a
closed population when capture probabilities vary among animals.
*Biometrika*, 65, 625–633.
[doi:10.1093/biomet/65.3.625](https://doi.org/10.1093/biomet/65.3.625)

Chao, A. (1987). Estimating the population size for capture-recapture
data with unequal catchability. *Biometrics*, 43, 783–791.
[doi:10.2307/2531532](https://doi.org/10.2307/2531532)

Chao, A., & Chiu, C.-H. (2016). Species richness: estimation and
comparison. *Wiley StatsRef: Statistics Reference Online*, 1–26.
[doi:10.1002/9781118445112.stat03432.pub2](https://doi.org/10.1002/9781118445112.stat03432.pub2)

Chiu, C.-H., Wang, Y.-T., Walther, B. A., & Chao, A. (2014). An improved
nonparametric lower bound of species richness via a modified Good-Turing
frequency formula. *Biometrics*, 70, 671–682.
[doi:10.1111/biom.12200](https://doi.org/10.1111/biom.12200)

Colwell, R. K., & Coddington, J. A. (1994). Estimating terrestrial
biodiversity through extrapolation. *Philosophical Transactions of the
Royal Society B*, 345, 101–118.
[doi:10.1098/rstb.1994.0091](https://doi.org/10.1098/rstb.1994.0091)

Heltshe, J. F., & Forrester, N. E. (1983). Estimating species richness
using the jackknife procedure. *Biometrics*, 39, 1–11.
[doi:10.2307/2530802](https://doi.org/10.2307/2530802)

Lee, S.-M., & Chao, A. (1994). Estimating population size via sample
coverage for closed capture-recapture models. *Biometrics*, 50, 88–97.
[doi:10.2307/2533199](https://doi.org/10.2307/2533199)

Smith, E. P., & van Belle, G. (1984). Nonparametric estimation of
species richness. *Biometrics*, 40, 119–129.
[doi:10.2307/2530750](https://doi.org/10.2307/2530750)

## See also

[`species_accumulation()`](https://cmmr.github.io/ecodive/reference/species_accumulation.md),
[`plot.ecodive_species_accumulation()`](https://cmmr.github.io/ecodive/reference/plot.ecodive_species_accumulation.md),
[`chao1()`](https://cmmr.github.io/ecodive/reference/chao1.md),
[`ace()`](https://cmmr.github.io/ecodive/reference/ace.md),
[`hill_extrapolation()`](https://cmmr.github.io/ecodive/reference/hill_extrapolation.md)

## Examples

``` r
    set.seed(1)
    x <- matrix(rpois(30 * 40, rep(rexp(40, 1/2), each = 30)), 30, 40)
    grp <- rep(c('A', 'B'), each = 15)

    species_pool(x)
#> # A data.frame: 1 × 15
#> # Species pool estimates
#>   n_sites observed chao2 chao2_se chao2_lower chao2_upper jack1 jack1_se jack2
#>     <int>    <dbl> <dbl>    <dbl>       <dbl>       <dbl> <dbl>    <dbl> <dbl>
#> 1      30       40    40        0          40          40    40        0    40
#> # … 6 more columns: boot <dbl>, boot_se <dbl>, ice <dbl>, ice_se <dbl>,
#> #   ice_lower <dbl>, ice_upper <dbl>
#> # Attributes: method, conf_level, small_sample, bias_corrected, cutoff
    species_pool(x, groups = grp)
#> # A data.frame: 2 × 16
#> # Species pool estimates
#>   group n_sites observed chao2 chao2_se chao2_lower chao2_upper jack1 jack1_se
#>   <fct>   <int>    <dbl> <dbl>    <dbl>       <dbl>       <dbl> <dbl>    <dbl>
#> 1 A          15       40  40.5     1.25          40          48  40.9    0.933
#> 2 B          15       39  39       0             39          39  39      0
#> # … 7 more columns: jack2 <dbl>, boot <dbl>, boot_se <dbl>, ice <dbl>,
#> #   ice_se <dbl>, ice_lower <dbl>, ice_upper <dbl>
#> # Attributes: method, conf_level, small_sample, bias_corrected, cutoff

    pa <- species_pool_accumulation(x, permutations = 50)
    pa
#> # A data.frame: 168 × 6
#> # Accumulated species pool estimates
#>    estimator sites  mean    sd lower upper
#>    <fct>     <int> <dbl> <dbl> <dbl> <dbl>
#>  1 observed      3  35.1 1.75   32    38
#>  2 observed      4  36.4 1.28   34    38.8
#>  3 observed      5  37.1 1.05   35    39
#>  4 observed      6  37.7 1.07   36    39.8
#>  5 observed      7  38.1 1.03   36    40
#>  6 observed      8  38.6 0.948  37    40
#>  7 observed      9  38.8 0.842  37    40
#>  8 observed     10  39.1 0.756  38    40
#>  9 observed     11  39.4 0.667  38    40
#> 10 observed     12  39.5 0.58   38.2  40
#> # … 158 more rows
#> # Use print(x, n = ...) to see more rows
#> # Attributes: method, n_perm, conf_level, n_sites
    plot(pa)


    # Chao1 and ACE of the pooled reads.
    pa <- species_pool_accumulation(x, permutations = 50, abundance = TRUE)
    plot(pa)

```
