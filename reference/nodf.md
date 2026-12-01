# Nestedness: NODF and WNODF

How **nested** a table is: whether poorer samples hold subsets of the
features of richer samples, and rarer features occur only where commoner
ones do. `nodf()` gives NODF, the nestedness metric based on overlap and
decreasing fill (Almeida-Neto et al. 2008), from presences and absences;
`weighted_nodf()` gives WNODF, its quantitative form (Almeida-Neto &
Ulrich 2011). Test either against null models with
[`nodf_test()`](https://cmmr.github.io/ecodive/reference/nodf_test.md).

## Usage

``` r
nodf(counts, order = TRUE, margin = 1L)

weighted_nodf(counts, order = TRUE, wbinary = FALSE, margin = 1L)
```

## Arguments

- counts:

  A table of non-negative values (samples \\\times\\ features), or any
  of the objects listed under **Input Types**. `nodf()` uses presence (a
  value above 0) only; `weighted_nodf()` compares the values.

- order:

  Sort the samples and the features by decreasing fill (number of
  non-zero values) first, so that the result doesn't depend on the
  table's order (`TRUE`, vegan's default and bipartite's `NODF2`), or
  use them in the order given (`FALSE`, bipartite's `NODF`), e.g. to
  test a hypothesis about an ordering such as samples along a gradient.
  Default: `TRUE`

- margin:

  The margin containing samples. `1` if samples are rows, `2` if samples
  are columns. Ignored when `counts` is a special object class (e.g.
  `phyloseq`). Default: `1`

- wbinary:

  For WNODF: count a pair of non-zero values as nested when the first is
  at least as large as the second (`TRUE`, so that presence-absence data
  give NODF), rather than strictly larger (`FALSE`, Almeida-Neto &
  Ulrich's definition). As vegan's `nestednodf(wbinary =)`. Default:
  `FALSE`

## Value

A named numeric vector `c(nodf, nodf_samples, nodf_features)` (vegan's
`"NODF"`, `"N.rows"` and `"N.columns"` with samples as rows), of class
`ecodive_nodf`, with attributes `method` (`"nodf"` or
`"weighted_nodf"`), `order`, `fill` (the share of non-zero cells),
`wbinary` (`weighted_nodf()` only), and what
[plot()](https://cmmr.github.io/ecodive/reference/plot.ecodive_nodf.md)
draws: `samples` and `features` (labels, in the plotted order) and
`cells` (a matrix of the non-zero cells' positions in that order and
their values). A part is `NA` when there are no pairs (one sample, or
one feature).

## Details

**NODF.** For two samples a and b with a's fill (its number of features)
larger than b's, the pair scores the percentage of b's features that a
also holds; a pair with equal fills scores 0 ("decreasing fill"). The
samples' part (`nodf_samples`) averages these scores over all
\\n(n-1)/2\\ pairs of samples; the features' part (`nodf_features`) does
the same for pairs of features, with a feature's fill its number of
samples; and `nodf` averages over the pairs of both. 0 is not nested and
100 perfectly nested. Empty samples and features count in the number of
pairs (as in vegan), and score 0.

**WNODF.** As NODF, but a pair (with a's fill larger than b's) scores
the percentage of b's non-zero values that are lower than a's value of
the same feature (or not higher, with `wbinary = TRUE`).

**Samples and features.** With samples as rows (`margin = 1`), sample
nestedness asks whether richer samples contain poorer ones, and feature
nestedness whether rare features occur where common ones do. A nested
table is also what uneven sampling effort produces: test against null
models
([`nodf_test()`](https://cmmr.github.io/ecodive/reference/nodf_test.md)),
and compare with Baselga's partition of beta diversity into turnover and
nestedness
([`beta_partition()`](https://cmmr.github.io/ecodive/reference/beta_partition.md)),
which asks a different question (how much of the dissimilarity between
samples comes from one holding a subset of the other).

**Scale.** NODF and WNODF run from 0 to 100, as in vegan, bipartite,
FALCON and the papers; the Earth Microbiome Project and Mika Straka's
`nestedness_calculator` report NODF / 100.

**Speed.** Only samples (and features) that share a feature (a sample)
contribute, so ecodive counts nested pairs from the non-zero values of
each feature (sample) rather than visiting every pair: \\O(nnz \log
n)\\, without forming a pairs matrix.

## Same names in other packages

`RInSp::NODF()` is a different index (individual specialization).
[`vegan::nestednodf()`](https://vegandevs.github.io/vegan/reference/nestedtemp.html)
and `bipartite::nested()` compute the same NODF and WNODF.

## References

Almeida-Neto, M., Guimarães, P., Guimarães, P. R., Loyola, R. D., &
Ulrich, W. (2008). A consistent metric for nestedness analysis in
ecological systems: reconciling concept and measurement. *Oikos*, 117,
1227–1239.
[doi:10.1111/j.0030-1299.2008.16644.x](https://doi.org/10.1111/j.0030-1299.2008.16644.x)

Almeida-Neto, M., & Ulrich, W. (2011). A straightforward computational
approach for measuring nestedness using quantitative matrices.
*Environmental Modelling & Software*, 26, 173–178.
[doi:10.1016/j.envsoft.2010.08.003](https://doi.org/10.1016/j.envsoft.2010.08.003)

Beckett, S. J., Boulton, C. A., & Williams, H. T. P. (2014). FALCON: a
software package for analysis of nestedness in bipartite networks.
*F1000Research*, 3, 185.
[doi:10.12688/f1000research.4831.1](https://doi.org/10.12688/f1000research.4831.1)

## See also

[`nodf_test()`](https://cmmr.github.io/ecodive/reference/nodf_test.md),
[`plot.ecodive_nodf()`](https://cmmr.github.io/ecodive/reference/plot.ecodive_nodf.md),
[`beta_partition()`](https://cmmr.github.io/ecodive/reference/beta_partition.md)

## Examples

``` r
    # Nestedness of the example table's samples and features.
    nodf(ex_counts)
#> Nestedness (NODF)
#> 
#>          nodf  nodf_samples nodf_features 
#>         72.62         79.17         70.00 
#> 
#> 4 samples x 6 features, fill 0.8333, sorted by fill
    weighted_nodf(ex_counts)
#> Weighted Nestedness (WNODF)
#> 
#>          nodf  nodf_samples nodf_features 
#>         28.73         36.67         25.56 
#> 
#> 4 samples x 6 features, fill 0.8333, sorted by fill

    # A perfectly nested table.
    x <- outer(1:6, 1:8, function (i, j) i + j <= 9) + 0
    nodf(x)
#> Nestedness (NODF)
#> 
#>          nodf  nodf_samples nodf_features 
#>         93.02        100.00         89.29 
#> 
#> 6 samples x 8 features, fill 0.6875, sorted by fill

    plot(nodf(ex_counts))
```
