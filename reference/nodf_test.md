# Nestedness Against Null Models

Tests whether a table is more nested (by NODF or WNODF, see
[`nodf()`](https://cmmr.github.io/ecodive/reference/nodf.md)) than
tables drawn from a null model, as vegan's `oecosimu()` does with
`nestednodf()`: the observed statistic against its values in `n_draws`
random tables that keep some of the observed table's properties.

## Usage

``` r
nodf_test(
  counts,
  weighted = FALSE,
  order = TRUE,
  null_model = "curveball",
  n_draws = 999L,
  n_swaps = NULL,
  alternative = "greater",
  wbinary = FALSE,
  margin = 1L,
  seed = 0L,
  cpus = n_cpus()
)
```

## Arguments

- counts:

  A table of non-negative values (samples \\\times\\ features), or any
  of the objects listed under **Input Types**.
  [`nodf()`](https://cmmr.github.io/ecodive/reference/nodf.md) uses
  presence (a value above 0) only;
  [`weighted_nodf()`](https://cmmr.github.io/ecodive/reference/nodf.md)
  compares the values.

- weighted:

  Test WNODF (`TRUE`) rather than NODF (`FALSE`). The null tables then
  get the observed non-zero values dealt onto their presences (see the
  table below). Default: `FALSE`

- order:

  Sort the samples and the features by decreasing fill (number of
  non-zero values) first, so that the result doesn't depend on the
  table's order (`TRUE`, vegan's default and bipartite's `NODF2`), or
  use them in the order given (`FALSE`, bipartite's `NODF`), e.g. to
  test a hypothesis about an ordering such as samples along a gradient.
  Default: `TRUE`

- null_model:

  How null tables are made: one of `"curveball"`, `"quasiswap"`,
  `"independent_swap"`, `"trial_swap"`, `"r00"`, `"r0"`, `"r1"`, `"r2"`
  or `"c0"` (see below). vegan's names are accepted too (`"swap"`,
  `"tswap"`, `"r00_samp"`, `"r0_samp"`, `"c0_samp"`, `"swsh_samp"`).
  Default: `"curveball"`

- n_draws:

  The number of null tables. Default: `999`

- n_swaps:

  For the sequential models, the steps each null table takes from the
  observed table: curveball trades, successful swaps
  (`"independent_swap"`) or attempted swaps (`"trial_swap"`). `NULL`
  (default) picks 20 \\\times\\ the number of samples (curveball
  trades), 10 \\\times\\ the number of presences (independent swaps) or
  1,000 \\\times\\ it (trial swaps), and at least 1,000: enough for
  NODF's null mean and sd to settle in ecodive's tests, where FALCON's 5
  \\\times\\ the number of samples was not.

- alternative:

  `"greater"` (more nested than the null tables), `"less"` or
  `"two.sided"`. Default: `"greater"`

- wbinary:

  For WNODF: count a pair of non-zero values as nested when the first is
  at least as large as the second (`TRUE`, so that presence-absence data
  give NODF), rather than strictly larger (`FALSE`, Almeida-Neto &
  Ulrich's definition). As vegan's `nestednodf(wbinary =)`. Default:
  `FALSE`

- margin:

  The margin containing samples. `1` if samples are rows, `2` if samples
  are columns. Ignored when `counts` is a special object class (e.g.
  `phyloseq`). Default: `1`

- seed:

  An integer seed for the null tables. The same `seed` gives the same
  tables, and the same results for any `cpus`. Default: `0`

- cpus:

  How many parallel processing threads should be used. The default,
  [`n_cpus()`](https://cmmr.github.io/ecodive/reference/n_cpus.md), is
  the CPU cores this R process may use, within any limits set on it.
  Results are the same for any `cpus`.

## Value

A list of class `c('ecodive_nodf_test', 'ecodive_test')`: `statistic`
(`c(nodf =)`, NODF or WNODF), `p_value`, `z`, `n_perm` (= `n_draws`),
`null_mean`, `null_sd`, and `nodf_samples` and `nodf_features`, each a
list of `statistic`, `null_mean`, `null_sd`, `z` and `p_value` for that
part; `null_model`, `n_swaps` (the sequential models), `n_greedy`
(`"quasiswap"`: how many null tables took greedy steps), `weighted`,
`order`, `alternative`, `fill`. Attributes `nodf_perm` (the null values
of NODF) and `parts_perm` (an `n_draws` \\\times\\ 2 matrix of the
parts' null values).

## Details

**Null models** (names as vegan's `commsim`):

|  |  |  |  |
|----|----|----|----|
| `null_model` | Keeps | How | WNODF's values |
| `"r00"` | the number of presences | presences in random cells (Wright et al. 1998) | dealt freely (vegan's `r00_samp`) |
| `"r0"` | each sample's richness | each sample's presences in random features | within samples (`r0_samp`) |
| `"r1"` | each sample's richness | features drawn with probability \\\propto\\ their frequency | within samples |
| `"r2"` | each sample's richness | \\\propto\\ squared frequency | within samples |
| `"c0"` | each feature's frequency | each feature's presences in random samples (Jonsson 2001) | within features (`c0_samp`) |
| `"curveball"` | both | `n_swaps` trades: two random samples pool the features only one of them has and deal them back (Strona et al. 2014) | dealt freely |
| `"quasiswap"` | both | a table with the margins but counts that may exceed 1, reduced to 0/1 by 2 \\\times\\ 2 quasiswaps (Miklós & Podani 2004) | dealt freely (`swsh_samp`) |
| `"independent_swap"` | both | `n_swaps` successful checkerboard swaps (Gotelli & Entsminger 2001) | dealt freely |
| `"trial_swap"` | both | `n_swaps` attempted swaps (Miklós & Podani 2004) | dealt freely |

**Which to use.** The models that keep both margins (`curveball`, the
default, `quasiswap` and the swaps) ask whether the table is more nested
than its samples' richness and its features' frequencies alone make it.
With `order = TRUE` they keep the decreasing-fill pattern too, so only
the overlaps vary: they are conservative (few false positives), as
Ulrich & Gotelli (2007) recommend. Models that keep one margin (`r0`,
used by the Earth Microbiome Project; `c0`) or none (`r00`) are liberal:
most real tables are "nested" against them, because uneven richness
alone creates nestedness (Ulrich et al. 2009). `curveball` and
`quasiswap` sample tables with both margins fast; `curveball` draws them
uniformly given enough trades.

**quasiswap's last steps.** On large tables, the last counts above 1 can
sit where only a few rare pairs of cells can remove them (a feature
found in nearly every sample), and the ordinary swaps made meanwhile can
take minutes per table. After 100 \\\times\\ (the number of presences)
proposals in a row that don't lower the counts, ecodive takes the rest
of that table's quasiswaps from the cells above 1 (the idea of vegan's
`greedyqswap`, which is slightly biased), so that each table takes about
a second; `n_greedy` says how many tables did. Prefer `"curveball"` for
large tables.

**Statistics** (as vegan's `oecosimu()`): `z` = (observed − mean of the
null values) / their sd (\\n-1\\ divisor); `p_value` = (the number of
null values at least as extreme + 1) / (`n_draws` + 1), and for
`"two.sided"`, \\\min(1, (2 \min(n\_\ge, n\_\le) + 1) / (n + 1))\\, with
\\n\_\ge\\ and \\n\_\le\\ the null values \\\ge\\ and \\\le\\ the
observed one, as vegan computes it. A null value within a relative
\\10^{-12}\\ of the observed counts as equal to it, so that rounding
doesn't decide ties.

**Differences from vegan.** Each null table is drawn independently (the
sequential models run a chain of their own from the observed table,
rather than vegan's one thinned chain), from ecodive's random number
generator (`seed`), so the tables differ from vegan's but come from the
same distribution; results are identical for any `cpus`. `z` is `NA`
(vegan: 0) when every null value is the same. Where no other table has
both margins (a perfectly nested table), the models that keep them can
only return the observed table: ecodive warns.

Fewer `n_draws` (e.g. 99) are quicker for exploring; large tables with
many draws take time on one thread.

## References

Gotelli, N. J., & Entsminger, G. L. (2001). Swap and fill algorithms in
null model analysis: rethinking the knight's tour. *Oecologia*, 129,
281–291.
[doi:10.1007/s004420100717](https://doi.org/10.1007/s004420100717)

Jonsson, B. G. (2001). A null model for randomization tests of
nestedness in species assemblages. *Oecologia*, 127, 309–313.
[doi:10.1007/s004420000601](https://doi.org/10.1007/s004420000601)

Miklós, I., & Podani, J. (2004). Randomization of presence-absence
matrices: comments and new algorithms. *Ecology*, 85, 86–92.
[doi:10.1890/03-0101](https://doi.org/10.1890/03-0101)

Strona, G., Nappo, D., Boccacci, F., Fattorini, S., & San-Miguel-Ayanz,
J. (2014). A fast and unbiased procedure to randomize ecological binary
matrices with fixed row and column totals. *Nature Communications*, 5,
4114. [doi:10.1038/ncomms5114](https://doi.org/10.1038/ncomms5114)

Ulrich, W., & Gotelli, N. J. (2007). Null model analysis of species
nestedness patterns. *Ecology*, 88, 1824–1831.
[doi:10.1890/06-1208.1](https://doi.org/10.1890/06-1208.1)

Ulrich, W., Almeida-Neto, M., & Gotelli, N. J. (2009). A consumer's
guide to nestedness analysis. *Oikos*, 118, 3–17.
[doi:10.1111/j.1600-0706.2008.17053.x](https://doi.org/10.1111/j.1600-0706.2008.17053.x)

Wright, D. H., Patterson, B. D., Mikkelson, G. M., Cutler, A., & Atmar,
W. (1998). A comparative analysis of nested subset patterns of species
composition. *Oecologia*, 113, 1–20.
[doi:10.1007/s004420050348](https://doi.org/10.1007/s004420050348)

## See also

[`nodf()`](https://cmmr.github.io/ecodive/reference/nodf.md),
[`plot.ecodive_test()`](https://cmmr.github.io/ecodive/reference/plot.ecodive_test.md)

## Examples

``` r
    # Are richer samples' features a superset of poorer ones'?
    res <- nodf_test(ex_counts, n_draws = 99)
    res
#> Nestedness (NODF)
#> 
#> nodf = 72.62, p = 0.8, z = 0.5006
#> Permutations: 99 (curveball null tables)
#> 
#> Null mean: 71.9, sd: 1.441
#> Samples: 79.17 (null 78.32 +/- 1.681, z = 0.5006, p = 0.8)
#> Features: 70 (null 69.33 +/- 1.345, z = 0.5006, p = 0.8)
#> Null model: curveball (1000 steps per table); alternative: greater; sorted by fill

    # Against a liberal null model: each sample's richness kept.
    nodf_test(ex_counts, null_model = 'r0', n_draws = 99)
#> Nestedness (NODF)
#> 
#> nodf = 72.62, p = 0.38, z = 1.089
#> Permutations: 99 (r0 null tables)
#> 
#> Null mean: 66.27, sd: 5.83
#> Samples: 79.17 (null 77.82 +/- 3.025, z = 0.4452, p = 0.53)
#> Features: 70 (null 61.65 +/- 7.625, z = 1.095, p = 0.38)
#> Null model: r0; alternative: greater; sorted by fill

    # Weighted NODF, the values shuffled onto curveball tables.
    nodf_test(ex_counts, weighted = TRUE, n_draws = 99)
#> Weighted Nestedness (WNODF)
#> 
#> nodf = 28.73, p = 0.61, z = -0.2259
#> Permutations: 99 (curveball null tables)
#> 
#> Null mean: 30.57, sd: 8.151
#> Samples: 36.67 (null 33.12 +/- 10.03, z = 0.3534, p = 0.37)
#> Features: 25.56 (null 29.55 +/- 9.079, z = -0.4401, p = 0.71)
#> Null model: curveball (1000 steps per table); alternative: greater; sorted by fill

    plot(res)
```
