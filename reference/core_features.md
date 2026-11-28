# Core Features (the Core Microbiome)

The **core microbiome**: the features (taxa, ASVs, genes) found in most
samples. A sample **has** a feature when its relative abundance is above
`detection`, and a feature is **core** when it is in at least a fraction
`prevalence` of the samples. `core_features()` reports every feature's
prevalence and abundance with the core at one (`detection`,
`prevalence`) pair, and keeps how the core changes over a grid of both,
which its
[plot()](https://cmmr.github.io/ecodive/reference/plot.ecodive_core_features.md)
draws. `core_abundance()` returns only the core's share of each sample.

## Usage

``` r
core_features(
  counts,
  groups = NULL,
  data = NULL,
  detection = 0,
  prevalence = 0.5,
  norm = "percent",
  detections = NULL,
  prevalences = NULL,
  margin = 1L,
  cpus = n_cpus()
)

core_abundance(
  counts,
  groups = NULL,
  data = NULL,
  detection = 0,
  prevalence = 0.5,
  norm = "percent",
  margin = 1L,
  cpus = n_cpus()
)
```

## Arguments

- counts:

  A table of counts or of relative abundances (samples \\\times\\
  features), or any of the objects listed under **Input Types**, with
  values of at least 0. Samples whose values are all 0 are left out,
  with a warning.

- groups:

  Optional: find the core separately within each group of samples (a
  habitat, a body site, a host stage, ...). One value per sample,
  matched to the samples by name when both are named, else in the
  samples' order; or, with `data`, the name of one of its columns.
  Samples whose group is `NA` are left out. Default: `NULL`, one core of
  every sample.

- data:

  Optional sample metadata: a data frame with one row per sample,
  holding `groups` as a column. Rows are matched to the samples in
  `counts` by row name; without row names, they must be in the same
  order as the samples. Default: `NULL`.

- detection:

  A sample has a feature when the feature's value is **above**
  `detection` (strictly). With `norm = "percent"`, a relative abundance
  from 0 to below 1 (`0.001` is 0.1%); with `norm = "none"`, in the
  table's own units. Default: `0`, any non-zero value.

- prevalence:

  A feature is core when it is in **at least** this fraction of the
  samples (of its group), and in at least one. A number from 0 to 1.
  Default: `0.5`.

- norm:

  The units of `detection` and of the abundances reported: `"percent"`
  (the default) divides each sample by its total, so values are relative
  abundances (from 0 to 1); `"none"` keeps the table's values (counts,
  as q2-feature-table uses them). No other normalization is accepted.
  Prevalence at `detection = 0` is the same either way.

- detections:

  The detection limits of the grid that the plots draw (`n_present_grid`
  and `core_sizes`), in the units of `detection`. Default: `NULL`, 0 and
  then 19 values log-spaced from 0.001 (or, with `norm = "none"`,
  from 1) to the largest value in the table, as microbiome's
  `plot_core()` draws them. `detection` is added if missing.

- prevalences:

  The prevalence thresholds of the grid of core sizes (`core_sizes`).
  Default: `NULL`, q2-feature-table's 11 fractions,
  `seq(0.5, 1, length.out = 11)`. `prevalence` is added if missing.

- margin:

  The margin containing samples. `1` if samples are rows, `2` if samples
  are columns. Ignored when `counts` is a special object class (e.g.
  `phyloseq`). Default: `1`

- cpus:

  How many parallel processing threads should be used. The default,
  [`n_cpus()`](https://cmmr.github.io/ecodive/reference/n_cpus.md), is
  the CPU cores this R process may use, within any limits set on it.
  Results are the same for any `cpus`.

## Value

`core_features()`: a data frame of class
`c("ecodive_core_features", "data.frame")`, with one row per feature
that has a non-zero value in at least one sample (with `groups`, per
group and feature: in one of the group's samples). Rows are ordered by
group, then core features first, then by prevalence and by mean
abundance (both descending), ties in the table's order. Columns:

- `group`:

  The group (a factor; only with `groups`).

- `feature`:

  The feature's name (its index if it has none).

- `n_present`:

  The number of samples with the feature above `detection`.

- `prevalence`:

  `n_present` over the number of samples (of the group).

- `mean_abundance`, `median_abundance`:

  The mean and median of the feature's values over the samples (of the
  group), zeros included: relative abundances with `norm = "percent"`.

- `core`:

  `TRUE` for a core feature.

Attributes (with `groups`, a value per group where it says so):

- `method`:

  `"core_features"`.

- `detection`, `prevalence`, `norm`:

  As used.

- `n_samples`:

  The samples used (a named integer per group).

- `n_absent`:

  The features with no non-zero value, which have no row (per group).

- `n_left_out`:

  The samples left out: those whose values are all 0, and with `groups`,
  those whose group is `NA`.

- `core_abundance`:

  Each sample's sum of the relative abundances of the core features,
  named by sample (`NA` for a sample whose values are all 0). Always
  relative abundances, whatever `norm`. With `groups`, a list by group
  of its samples' values, each sample's from its own group's core.

- `quantiles`:

  q2-feature-table's seven-number summary of each row: a matrix with one
  row per row of the result and columns `"2%"`, `"9%"`, `"25%"`,
  `"50%"`, `"75%"`, `"91%"` and `"98%"`, the quantiles of the feature's
  values over the samples (of the group), zeros included, as
  [`stats::quantile()`](https://rdrr.io/r/stats/quantile.html) computes
  them (its default, type 7, is also pandas' linear interpolation). Like
  `n_present_grid`, it is not subset with the rows.

- `detections`, `prevalences`:

  The grids, sorted.

- `n_present_grid`:

  An integer matrix: the `n_present` of each row (rows as the result's)
  at each of `detections` (columns).

- `core_sizes`:

  An integer matrix: the number of core features at each detection
  (rows) and prevalence (columns) of the grids; with `groups`, a list of
  such matrices, by group.

`core_abundance()`: the core abundance of each sample, a numeric vector
with one value per sample, in their order (named when they are), `NA`
for samples left out. With `groups`, each sample's from its own group's
core.

## Details

**The rule.** Detection is strict and prevalence inclusive: with the
defaults, a feature is core when it has a non-zero value in at least
half of the samples. The number of samples needed is \\\lceil p \\ n
\rceil\\ (at least 1), with \\p \\ n\\ rounded to remove floating-point
error, so \\p = 0.85\\ of 60 samples needs 51.

**Thresholds.** Studies of the core use detection limits from 0.001% to
4.5% and prevalences from 50% to 100% (100% the most common); Neu et al.
(2021) advise reporting the core at several of them, since a single
cutoff is arbitrary. The result keeps the core over a grid of both,
which the default plot shows.

**Depth.** A feature's prevalence depends on how deeply the samples were
sequenced: rare features are detected more often in deeper samples.
Compare cores of samples rarefied to the same depth
([`rarefy()`](https://cmmr.github.io/ecodive/reference/rarefy.md)), or
use a detection limit above the shallowest samples' \\1 / N\\.

The kernel is threaded over features, keeps sparse tables sparse, and
gives the same results for any `cpus`.

## Differences from microbiome and q2-feature-table

- microbiome's `core_members()` keeps features with prevalence **above**
  `prevalence` (more than 50% of the samples by default); ecodive's are
  at least `prevalence`, as q2's. microbiome's `include.lowest = TRUE`
  makes both its tests inclusive; ecodive's detection stays strict, so
  that `detection = 0` means present. Set `prevalence` a little higher
  to get microbiome's strict rule.

- microbiome's defaults are `detection = 1/100` in `core_members()` and
  `0.1/100` in `core_abundance()`; ecodive has one default, 0, as q2 and
  mia.

- microbiome's `plot_core()` heatmap orders features with equal sums of
  prevalences by their order in the table; ecodive's, by their order in
  the result.

- microbiome's `core_abundance()` returns `NA` when the core is empty;
  ecodive's is 0.

- microbiome's `plot_core(plot.type = "lineplot")` multiplies
  `prevalences` by 0.01, so with prevalences from 0 to 1 (as its help
  asks) every line counts the features present in about one sample;
  ecodive's `core_sizes` use the fractions as given.

- q2-feature-table counts non-zero values in the table it is given (here
  `norm = "none"`, `detection = 0`), and needs `fraction * n` samples
  computed in floating point, so that at its fraction 0.85 of 60 samples
  it asks for 52 (\\0.85 \times 60\\ is a little above 51 in binary);
  ecodive asks for 51. The two agree at every other fraction up to 59
  samples.

- q2's summaries are of counts; `quantiles` are in the units of `norm`.

## Same names in other packages

microbiome has `core_members()`, `core_abundance()` (also
`core_abundance()` here: the same idea and arguments, see above) and
`plot_core()`; mia has `getCore()` and `getPrevalence()`; QIIME 2 has
`qiime feature-table core-features`. Attaching microbiome and ecodive
together masks one `core_abundance()` with the other.

## Input Types

The `counts` parameter is designed to accept a simple numeric matrix,
but seamlessly supports objects from the following biological data
packages:

- `phyloseq`

- `rbiom`

- `SummarizedExperiment`

- `TreeSummarizedExperiment`

For large datasets, standard matrix operations may be slow. See
[`vignette('performance')`](https://cmmr.github.io/ecodive/articles/performance.md)
for details on using optimized formats (e.g. sparse matrices) and
parallel processing.

## References

Shade, A., & Handelsman, J. (2012). Beyond the Venn diagram: the hunt
for a core microbiome. *Environmental Microbiology*, 14, 4–12.
[doi:10.1111/j.1462-2920.2011.02585.x](https://doi.org/10.1111/j.1462-2920.2011.02585.x)

Neu, A. T., Allen, E. E., & Roy, K. (2021). Defining and quantifying the
core microbiome: challenges and prospects. *PNAS*, 118, e2104429118.
[doi:10.1073/pnas.2104429118](https://doi.org/10.1073/pnas.2104429118)

Bolyen, E., Rideout, J. R., Dillon, M. R., et al. (2019). Reproducible,
interactive, scalable and extensible microbiome data science using QIIME
2. *Nature Biotechnology*, 37, 852–857.
[doi:10.1038/s41587-019-0209-9](https://doi.org/10.1038/s41587-019-0209-9)

Lahti, L., & Shetty, S. (2017–). *microbiome R package*.
<https://github.com/microbiome/microbiome>

## See also

[`plot.ecodive_core_features()`](https://cmmr.github.io/ecodive/reference/plot.ecodive_core_features.md),
[`rarefy()`](https://cmmr.github.io/ecodive/reference/rarefy.md)

## Examples

``` r
    # Features with any reads in at least half of the samples.
    res <- core_features(ex_counts)
    res
#> # A data.frame: 6 × 6
#> # Core features: 6 of 6 features in at least 50% of samples above 0
#>   feature           n_present prevalence mean_abundance median_abundance  core
#>   <chr>                 <int>      <dbl>          <dbl>            <dbl> <lgl>
#> 1 Streptococcus             4       1            0.347          0.246     TRUE
#> 2 Bacteroides               4       1            0.251          0.00516   TRUE
#> 3 Haemophilus               4       1            0.156          0.0501    TRUE
#> 4 Propionibacterium         3       0.75         0.0631         0.00201   TRUE
#> 5 Staphylococcus            3       0.75         0.059          0.00138   TRUE
#> 6 Corynebacterium           2       0.5          0.124          0.000813  TRUE
#> # Attributes: method, detection, prevalence, norm, n_samples, n_absent,
#> #   n_left_out, core_abundance, quantiles, detections, prevalences,
#> #   n_present_grid, core_sizes
    attr(res, 'core_abundance')
#> Saliva   Gums   Nose  Stool 
#>      1      1      1      1 

    # Above 0.1% relative abundance in every sample.
    core_features(ex_counts, detection = 0.001, prevalence = 1)
#> # A data.frame: 6 × 6
#> # Core features: 3 of 6 features in at least 100% of samples above 0.1%
#>   feature           n_present prevalence mean_abundance median_abundance  core
#>   <chr>                 <int>      <dbl>          <dbl>            <dbl> <lgl>
#> 1 Streptococcus             4       1            0.347          0.246     TRUE
#> 2 Bacteroides               4       1            0.251          0.00516   TRUE
#> 3 Haemophilus               4       1            0.156          0.0501    TRUE
#> 4 Propionibacterium         3       0.75         0.0631         0.00201  FALSE
#> 5 Staphylococcus            3       0.75         0.059          0.00138  FALSE
#> 6 Corynebacterium           2       0.5          0.124          0.000813 FALSE
#> # Attributes: method, detection, prevalence, norm, n_samples, n_absent,
#> #   n_left_out, core_abundance, quantiles, detections, prevalences,
#> #   n_present_grid, core_sizes

    # One core per group.
    groups <- rep(c('A', 'B'), length.out = nrow(ex_counts))
    res <- core_features(ex_counts, groups)
    res
#> # A data.frame: 12 × 7
#> # Core features in at least 50% of samples above 0:
#> #   A: 6 of 6 (2 samples)
#> #   B: 6 of 6 (2 samples)
#>    group feature           n_present prevalence mean_abundance median_abundance
#>    <fct> <chr>                 <int>      <dbl>          <dbl>            <dbl>
#>  1 A     Haemophilus               2        1         0.262            0.262
#>  2 A     Streptococcus             2        1         0.246            0.246
#>  3 A     Propionibacterium         2        1         0.126            0.126
#>  4 A     Bacteroides               2        1         0.00389          0.00389
#>  5 A     Corynebacterium           1        0.5       0.246            0.246
#>  6 A     Staphylococcus            1        0.5       0.117            0.117
#>  7 B     Bacteroides               2        1         0.499            0.499
#>  8 B     Streptococcus             2        1         0.448            0.448
#>  9 B     Haemophilus               2        1         0.0499           0.0499
#> 10 B     Staphylococcus            2        1         0.00138          0.00138
#> 11 B     Corynebacterium           1        0.5       0.000813         0.000813
#> 12 B     Propionibacterium         1        0.5       0.000564         0.000564
#> # … 1 more column: core <lgl>
#> # Attributes: method, detection, prevalence, norm, n_samples, n_absent,
#> #   n_left_out, core_abundance, quantiles, detections, prevalences,
#> #   n_present_grid, core_sizes

    core_abundance(ex_counts, detection = 0.01)
#>      Saliva        Gums        Nose       Stool 
#> 0.991304348 0.993227991 0.023738872 0.003252033 
```
