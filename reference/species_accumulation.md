# Species Accumulation Curves

How the number of features found grows as **samples** are added: the
sample-based counterpart of a rarefaction curve, which adds *reads*
within one sample (see
[`rarefaction_curve()`](https://cmmr.github.io/ecodive/reference/rarefaction_curve.md)).
It answers "have we sampled enough units (patients, plots, time points)
to see most of the features of this habitat?". A curve still rising at
its last sample says more samples would find more features; its slope
there is how many one more sample would add.

## Usage

``` r
species_accumulation(
  counts,
  method = "exact",
  groups = NULL,
  data = NULL,
  permutations = 100L,
  conditioned = TRUE,
  gamma = "jack1",
  margin = 1L,
  seed = 0L,
  cpus = n_cpus()
)
```

## Arguments

- counts:

  A table of non-negative values (samples \\\times\\ features by
  default; see `margin`): a matrix, a `Matrix` or `slam` sparse matrix,
  or a `phyloseq`, `rbiom`, `SummarizedExperiment` or
  `TreeSummarizedExperiment` object. Sparse tables stay sparse. Whole
  numbers are needed only by `method = "rarefaction"` (and by
  `species_pool_accumulation(abundance = TRUE)`).

- method:

  The accumulator: `"exact"` (the default), `"random"`, `"collector"`,
  `"coleman"` or `"rarefaction"`. Case-insensitive, and a prefix is
  enough.

- groups:

  Optional: one curve per group of samples, as BiodiversityR's
  `accumcomp()`. The name of a column of `data`, or a vector with one
  value per sample (matched by name when both are named). Samples whose
  group is `NA` are left out. Default: `NULL`, all samples together.

- data:

  A data frame of sample metadata (matched to the samples by row name,
  else in order), when `groups` names one of its columns.

- permutations:

  For `method = "random"`: the number of random orders (default `100`),
  or a matrix with one order of the samples per row (whole numbers from
  1 to the number of samples), as vegan accepts. A matrix needs
  `groups = NULL`. With the same matrix, `"random"` gives exactly
  vegan's values.

- conditioned:

  For `method = "exact"`: `TRUE` (the default) for the standard
  deviation conditional on the samples, `FALSE` for the unconditional
  one.

- gamma:

  For `method = "exact"` with `conditioned = FALSE`: the estimate of
  total richness the unconditional sd needs, one of
  [`species_pool()`](https://cmmr.github.io/ecodive/reference/species_pool.md)'s
  (with its defaults): `"jack1"` (the default, vegan's), `"jack2"`,
  `"chao2"` (vegan's `"chao"`; Colwell et al. 2012 and EstimateS use
  it), `"boot"` or `"ice"`. A prefix is enough.

- margin:

  The table's orientation: `1` (the default) if samples are rows, `2` if
  they are columns. Ignored for `phyloseq` and similar objects, whose
  orientation is known.

- seed:

  An integer seed for the random orders. Order \\k\\ is drawn from its
  own random stream, `(seed, k)`, so the same seed gives the same orders
  for any `cpus`, and
  [`species_pool_accumulation()`](https://cmmr.github.io/ecodive/reference/species_pool.md)
  uses the same orders. Default: `0`.

- cpus:

  The number of CPU threads to use. Default:
  [`n_cpus()`](https://cmmr.github.io/ecodive/reference/n_cpus.md).

## Value

A data frame of class `c("ecodive_species_accumulation", "data.frame")`,
one row per group (if any) and number of samples:

- `group`: the group (a factor; only with `groups`).

- `sites`: the number of samples \\m\\, from 1 to the group's.

- `richness`: the expected or mean number of features (for
  `"collector"`, the number found).

- `sd`: its standard deviation (`NA` for `"collector"`, and for
  `"random"` with one order).

- `individuals`: only for `"rarefaction"`, the reads \\d\\ that \\m\\
  samples hold on average.

Attributes: `method` (`"species_accumulation"`), `accumulator` (the
`method` used), `n_sites` (the samples in each group); for `"exact"`,
`conditioned`, and with `conditioned = FALSE`, `gamma`; for `"random"`,
`n_perm` and `richness_perm`, the richness after each sample of each
order (an orders \\\times\\ samples matrix, or with `groups`, a list of
them by group).

## Details

Five accumulators, as
[`vegan::specaccum()`](https://vegandevs.github.io/vegan/reference/specaccum.html)'s:

- `"exact"` (the default): the expected number of features in \\m\\ of
  the \\N\\ samples, over all orders of the samples, in closed form
  (Kindt's exact accumulator; the sample-based rarefaction of Ugland et
  al. 2003, Colwell et al.'s 2004 "Mao Tau"; Chiarucci et al. 2008):
  \$\$S(m) = S\_{obs} - \sum_k Q_k \binom{N - k}{m} \Big/
  \binom{N}{m},\$\$ where \\Q_k\\ is the number of features found in
  exactly \\k\\ samples. Its standard deviation is either conditional on
  the samples (`conditioned = TRUE`, vegan's default and Jari Oksanen's
  unpublished estimator: \\\sum\_{i,j} r\_{ij} \sqrt{p_i(1 - p_i)}
  \sqrt{p_j(1 - p_j)}\\, where \\p_i\\ is the chance that feature \\i\\
  is in none of \\m\\ samples, and \\r\_{ij}\\ the correlation of
  features \\i\\ and \\j\\'s presences over the samples; 0 at \\m =
  N\\), or unconditional (`conditioned = FALSE`; Colwell et al. 2012:
  \\\sum_k Q_k (1 - p_k)^2 - S(m)^2 / \hat S\\, with \\\hat S\\ the
  estimated total richness named by `gamma`; above 0 at \\m = N\\).

- `"random"`: the mean and standard deviation over `permutations` random
  orders of the samples (Gotelli & Colwell 2001).

- `"collector"`: the samples in the order given (`sd` is `NA`).

- `"coleman"`: Coleman et al.'s (1982) random-placement curve, \\\sum_i
  \[1 - (1 - m/N)^{Y_i}\]\\, with \\Y_i\\ the number of samples feature
  \\i\\ is in, and sd \\\sqrt{\sum_i p_i (1 - p_i)}\\, \\p_i = (1 -
  m/N)^{Y_i}\\. It treats samples as drawn with replacement, so it falls
  below the exact curve, and its sd ignores how features co-occur
  (vegan's note).

- `"rarefaction"`: individual-based rarefaction of the samples' pooled
  reads (Hurlbert 1971, with Heck et al.'s 1975 sd, as
  [`rarefaction_curve()`](https://cmmr.github.io/ecodive/reference/rarefaction_curve.md)),
  at \\d = m n / N\\ reads, rounded (R's
  [`round()`](https://rdrr.io/r/base/Round.html)), where \\n\\ is the
  number of reads in all \\N\\ samples. Needs whole-number counts.

Every method except `"rarefaction"` uses only presence (a value above
0).

## Samples or reads

A species accumulation curve adds samples; a rarefaction curve
([`rarefaction_curve()`](https://cmmr.github.io/ecodive/reference/rarefaction_curve.md))
adds reads within each sample, and some papers call that a species
accumulation curve too. To extrapolate beyond the samples at hand, or
compare groups at equal coverage, see
[`hill_extrapolation()`](https://cmmr.github.io/ecodive/reference/hill_extrapolation.md).
To estimate how many features the samples' habitat holds in all, see
[`species_pool()`](https://cmmr.github.io/ecodive/reference/species_pool.md).

## Differences from vegan

- The conditional sd is computed as a variance across the samples of
  weighted presences, which equals vegan's sum over pairs of features
  without forming the pairs (so tens of thousands of features are
  cheap). It agrees with vegan's to about 1e-12.

- `"random"` orders come from ecodive's own random streams, so its
  values differ from vegan's within random error, unless both are given
  the same `permutations` matrix.

- For `"rarefaction"`, `sites` is \\m\\, a whole number; vegan's `sites`
  is \\d N / n\\.

- With `groups`, one curve per group (vegan's `specaccum()` has no
  groups). Weights (vegan's `w`) and `fitspecaccum()`'s models are not
  offered.

## Same names in other packages

None.
[`vegan::specaccum()`](https://vegandevs.github.io/vegan/reference/specaccum.html)
and `BiodiversityR::accumresult()` draw the same curves.

## References

Chiarucci, A., Bacaro, G., Rocchini, D., & Fattorini, L. (2008).
Discovering and rediscovering the sample-based rarefaction formula in
the ecological literature. *Community Ecology*, 9, 121–123.
[doi:10.1556/ComEc.9.2008.1.14](https://doi.org/10.1556/ComEc.9.2008.1.14)

Coleman, B. D., Mares, M. A., Willig, M. R., & Hsieh, Y.-H. (1982).
Randomness, area, and species richness. *Ecology*, 63, 1121–1133.
[doi:10.2307/1937249](https://doi.org/10.2307/1937249)

Colwell, R. K., Mao, C. X., & Chang, J. (2004). Interpolating,
extrapolating, and comparing incidence-based species accumulation
curves. *Ecology*, 85, 2717–2727.
[doi:10.1890/03-0557](https://doi.org/10.1890/03-0557)

Colwell, R. K., Chao, A., Gotelli, N. J., Lin, S.-Y., Mao, C. X.,
Chazdon, R. L., & Longino, J. T. (2012). Models and estimators linking
individual-based and sample-based rarefaction, extrapolation and
comparison of assemblages. *Journal of Plant Ecology*, 5, 3–21.
[doi:10.1093/jpe/rtr044](https://doi.org/10.1093/jpe/rtr044)

Gotelli, N. J., & Colwell, R. K. (2001). Quantifying biodiversity:
procedures and pitfalls in the measurement and comparison of species
richness. *Ecology Letters*, 4, 379–391.
[doi:10.1046/j.1461-0248.2001.00230.x](https://doi.org/10.1046/j.1461-0248.2001.00230.x)

Heck, K. L., van Belle, G., & Simberloff, D. (1975). Explicit
calculation of the rarefaction diversity measurement and the
determination of sufficient sample size. *Ecology*, 56, 1459–1461.
[doi:10.2307/1934716](https://doi.org/10.2307/1934716)

Hurlbert, S. H. (1971). The nonconcept of species diversity: a critique
and alternative parameters. *Ecology*, 52, 577–586.
[doi:10.2307/1934145](https://doi.org/10.2307/1934145)

Ugland, K. I., Gray, J. S., & Ellingsen, K. E. (2003). The
species-accumulation curve and estimation of species richness. *Journal
of Animal Ecology*, 72, 888–897.
[doi:10.1046/j.1365-2656.2003.00748.x](https://doi.org/10.1046/j.1365-2656.2003.00748.x)

## See also

[`plot.ecodive_species_accumulation()`](https://cmmr.github.io/ecodive/reference/plot.ecodive_species_accumulation.md),
[`species_pool()`](https://cmmr.github.io/ecodive/reference/species_pool.md),
[`species_pool_accumulation()`](https://cmmr.github.io/ecodive/reference/species_pool.md),
[`rarefaction_curve()`](https://cmmr.github.io/ecodive/reference/rarefaction_curve.md),
[`hill_extrapolation()`](https://cmmr.github.io/ecodive/reference/hill_extrapolation.md)

## Examples

``` r
    # A table of 30 samples.
    set.seed(1)
    x <- matrix(rpois(30 * 40, rep(rexp(40, 1/2), each = 30)), 30, 40)

    sac <- species_accumulation(x)
    sac
#> # A data.frame: 30 × 3
#> # Species accumulation
#>    sites richness    sd
#>    <int>    <dbl> <dbl>
#>  1     1     27   2.68
#>  2     2     32.5 2.19
#>  3     3     35   1.82
#>  4     4     36.4 1.51
#>  5     5     37.3 1.24
#>  6     6     38   1.04
#>  7     7     38.4 0.88
#>  8     8     38.8 0.762
#>  9     9     39   0.673
#> 10    10     39.2 0.602
#> # … 20 more rows
#> # Use print(x, n = ...) to see more rows
#> # Attributes: method, accumulator, n_sites, conditioned
    plot(sac)


    # Random orders, by group.
    grp <- rep(c('A', 'B'), each = 15)
    sac <- species_accumulation(x, 'random', groups = grp, permutations = 50)
    plot(sac)

    plot(sac, type = 'boxplot', group = 'B')

```
