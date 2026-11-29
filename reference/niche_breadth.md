# Niche Breadth, and Generalists and Specialists

How evenly each feature spreads over **states** (samples, or groups of
samples): Levins' niche breadth and its relatives (`niche_breadth()`);
each feature classed as a **habitat generalist**, **specialist** or
neither by comparing its breadth with null tables that keep the margins
(`niche_breadth_test()`, as EcolUtils' `spec.gen()`); and each sample's
community-level breadth, the mean breadth of its features
(`niche_breadth_community()`).

## Usage

``` r
niche_breadth(
  counts,
  index = "levins_std",
  groups = NULL,
  data = NULL,
  resources = NULL,
  norm = "percent",
  margin = 1L,
  cpus = n_cpus()
)

niche_breadth_test(
  counts,
  index = "levins_std",
  groups = NULL,
  data = NULL,
  resources = NULL,
  norm = "percent",
  null_model = "quasiswap_count",
  n_draws = 1000L,
  conf_level = 0.95,
  margin = 1L,
  seed = 0L,
  cpus = n_cpus()
)

niche_breadth_community(
  counts,
  breadth = NULL,
  weighted = TRUE,
  index = "levins_std",
  margin = 1L,
  cpus = n_cpus()
)
```

## Arguments

- counts:

  A table of counts or other non-negative values (samples \\\times\\
  features), or any of the objects listed under **Input Types**.
  `niche_breadth_test()` needs whole numbers: its null tables move
  individual reads. Samples with no counts are left out, with a warning.

- index:

  Which index to compute: `"levins_std"` (the default), `"levins"`,
  `"shannon"`, `"hurlbert"`, `"feinsinger"` or `"occurrence"`; see
  Details. `niche_breadth()` takes several and returns a column for
  each; `niche_breadth_test()` and `niche_breadth_community()` take one.

- groups:

  Optional: states are groups of samples (habitats, sites, bins of a
  gradient) instead of single samples, and a feature's value in a state
  is the **mean** of its (normalized) values over the group's samples.
  One value per sample, matched to the samples by name when both are
  named, else in the samples' order; or, with `data`, the name of one of
  its columns. Samples whose group is `NA` are left out. Default:
  `NULL`, each sample is a state.

- data:

  Optional sample metadata: a data frame with one row per sample,
  holding `groups` as a column. Rows are matched to the samples in
  `counts` by row name; without row names, they must be in the same
  order as the samples. Default: `NULL`.

- resources:

  Optional: how much of the resource (or habitat) each state offers,
  \\q_j\\, for `"hurlbert"` and `"feinsinger"`. One positive number per
  state (per group with `groups`, else per sample), matched by name when
  named, else in order (the groups' levels, or the samples' order);
  rescaled to sum to 1. Default: `NULL`, every state offers the same,
  \\q_j = 1/K\\.

- norm:

  How each sample's values are normalized before states are compared:
  `"percent"` (the default: relative abundances, so that a deeply
  sequenced sample doesn't count for more than a shallow one), `"none"`
  (the values as given, as spaa, MicroNiche and EcolUtils use them),
  `"hellinger"` (square roots of relative abundances), `"chord"` (each
  sample scaled to unit length) or `"binary"` (presence / absence).

- margin:

  The margin containing samples. `1` if samples are rows, `2` if samples
  are columns. Ignored when `counts` is a special object class (e.g.
  `phyloseq`). Default: `1`

- cpus:

  How many parallel processing threads should be used. The default,
  [`n_cpus()`](https://cmmr.github.io/ecodive/reference/n_cpus.md), is
  the CPU cores this R process may use, within any limits set on it.
  Results are the same for any `cpus`.

- null_model:

  How null tables are made: `"quasiswap_count"` (the default; also
  `"quasiswap"`, as EcolUtils' `perm.method` names it) keeps every
  sample's depth, every feature's total and the table's number of
  non-zero cells; `"r2dtable"` keeps the depths and totals only. See
  "The null models".

- n_draws:

  The number of null tables. Default: `1000`, as EcolUtils.

- conf_level:

  The central share of each feature's null values between `lower` and
  `upper`: a number strictly between 0 and 1. Default: `0.95`,
  EcolUtils' `probs = c(0.025, 0.975)`.

- seed:

  An integer seed for the null tables. The same `seed` gives identical
  results, for any number of `cpus`. Default: `0`

- breadth:

  For `niche_breadth_community()`: each feature's breadth, as a
  `niche_breadth()` result (its `index` column is used) or a numeric
  vector, matched to the features of `counts` by name when both are
  named, else in order. Features with an `NA` breadth (or missing from a
  named vector) are left out. Default: `NULL`,
  `niche_breadth(counts, index)`.

- weighted:

  For `niche_breadth_community()`: weight each feature's breadth by its
  relative abundance in the sample (`TRUE`, the default, as EcoNiche's
  `levins_calc_group()`) or average the breadths of the features present
  (`FALSE`).

## Value

`niche_breadth()`: a data frame of class
`c("ecodive_niche_breadth", "data.frame")`, one row per feature, with
columns `feature`, `total` (the sum of its state values: its normalized
values, averaged within groups), `occurrence` (the number of states it
is present in) and one column per `index`. A feature absent from every
state has `NA` indices. Attributes: `method` (`"niche_breadth"`),
`n_states` (\\K\\), `norm` (the units of `total`), and `resources` (the
\\q_j\\ used, named by state) when `index` includes `"hurlbert"` or
`"feinsinger"`.

`niche_breadth_test()`: a data frame of class
`c("ecodive_niche_breadth_test", "data.frame")`, one row per feature,
with columns:

- `feature`, `total`, `occurrence`:

  As in `niche_breadth()`.

- `obs`:

  The feature's `index`.

- `null_mean`, `null_sd`:

  The mean and standard deviation of its null values.

- `lower`, `upper`:

  The \\(1 - \\`conf_level`\\)/2\\ and \\(1 + \\`conf_level`\\)/2\\
  quantiles of its null values
  ([`stats::quantile()`](https://rdrr.io/r/stats/quantile.html)'s
  default type 7, as EcolUtils).

- `z`:

  \\(\\`obs`\\ - \\`null_mean`\\) / \\`null_sd` (`NA` when the null
  values are all equal, to within rounding).

- `p_value`:

  The two-sided permutation p-value: twice the smaller of the shares of
  null values at or above `obs` and at or below it, counting `obs`
  itself among them, at most 1. A null value within a relative
  \\10^{-12}\\ of `obs` counts as equal.

- `class`:

  A factor: `"specialist"` (`obs < lower`), `"generalist"`
  (`obs > upper`) or `"neutral"`; a difference must exceed a relative
  \\10^{-12}\\, so that rounding doesn't decide at the interval's ends.

Attributes: `method` (`"niche_breadth_test"`), `index`, `null_model`,
`n_draws`, `conf_level`, `n_states`, `norm`, and `resources` as above.

`niche_breadth_community()`: a numeric vector, one value per sample
(named by sample): the mean breadth of the features present in it
(weighted by their relative abundances with `weighted = TRUE`). `NA` for
a sample with no feature that has a breadth.

## Details

**The indices.** With \\p\_{j}\\ the share of a feature's abundance
found in state \\j\\ (\\j = 1, \ldots, K\\):

- `levins`: Levins' (1968) \\B = 1 / \sum_j p_j^2\\, the inverse Simpson
  index taken across states: from 1 (in one state only) to \\K\\
  (equally abundant in every state).

- `levins_std`: Hurlbert's (1978) standardized \\B_A = (B - 1)/(K -
  1)\\, from 0 to 1 (EcoNiche's `levins_Bstd`, and the "B" of most
  microbiome papers' figures). `NA` when \\K = 1\\. MicroNiche's
  `levins.Bn()` reports \\B / K\\ instead.

- `shannon`: \\H = -\sum_j p_j \log p_j\\ (natural log), from 0 to
  \\\log K\\ (spaa's and EcoNiche's Shannon breadth).

- `hurlbert`: Hurlbert's (1978) \\B' = 1 / \sum_j (p_j^2 / q_j)\\,
  breadth relative to how much of each state is available (`resources`
  \\q_j\\): 1 when the feature tracks the resources exactly. With equal
  resources, \\B' = B / K\\.

- `feinsinger`: Feinsinger et al.'s (1981) proportional similarity \\PS
  = 1 - \frac{1}{2}\sum_j \|p_j - q_j\| = \sum_j \min(p_j, q_j)\\, from
  \\\min_j q_j\\ to 1.

- `occurrence`: the number of states the feature is present in
  (EcolUtils' third option).

**Niche breadth across samples** is habitat breadth: how widely a
feature is spread over the sampled environments, not which resources it
uses. States should be comparable: with `norm = "none"`, a sample
sequenced ten times deeper weighs ten times more, so the default
normalizes each sample to relative abundances first (`groups` then
averages them).

**Generalists and specialists.** Microbial ecologists call features with
a broad niche habitat generalists and those with a narrow one
specialists (Pandit et al. 2009; Logares et al. 2013), usually by
comparing each feature's observed breadth with its breadth in tables
randomized by a null model (EcolUtils' `spec.gen()`, Salazar 2015):
above the null values' upper quantile, a generalist; below the lower
one, a specialist. The classes depend on the null model, and on rare
features: a feature seen in two samples can't be called a generalist,
and its null values hardly vary. Filtering rare features first (as
EcolUtils' example does) also makes the test faster. Classes are often
compared further, e.g. by subsetting `counts` to each class's features
and running
[`neutral_model()`](https://cmmr.github.io/ecodive/reference/neutral_model.md)
or
[`assembly_processes()`](https://cmmr.github.io/ecodive/reference/assembly_processes.md)
on each.

**The null models.** Null table \\r\\ is drawn from PCG stream \\r\\ of
`seed`, independently of the others.

- `"r2dtable"`: a random table with the same sample depths and feature
  totals, uniform over the ways of dealing the reads to the samples (the
  multiple hypergeometric distribution, as R's
  [`stats::r2dtable()`](https://rdrr.io/r/stats/r2dtable.html),
  Patefield 1981): each feature's reads are dealt in turn, by
  conditional hypergeometric draws (NumPy's sampler) or one read at a
  time.

- `"quasiswap_count"`: such a table, whose number of non-zero cells (the
  fill) is then brought back to the observed one by moves on random 2
  \\\times\\ 2 submatrices that keep both margins (Miklós & Podani
  2004's quasiswap idea for counts; vegan's `quasiswap_count`, which
  EcolUtils uses): a move takes the smaller of the two values on one
  diagonal from both of them and adds it to the other diagonal, emptying
  a cell; it is made if it doesn't take the fill further from the
  observed one (so moves that keep the fill are made too), choosing at
  random when both diagonals qualify. A random table spreads each
  feature's reads far more evenly than real (aggregated) data do, so
  restoring the fill matters: with `"r2dtable"` most features look like
  specialists. The tables keep both margins and the fill, but are not
  uniform over such tables (nor are vegan's). Their cost grows with the
  number of cells and with how far the random table's fill is from the
  observed one: about 0.6 s per table for 500 samples \\\times\\ 3,700
  features at 10\\

With `groups`, null tables are drawn over the samples that have a group,
and averaged within groups as the observed table is.

## Differences from EcolUtils, spaa, MicroNiche and EcoNiche

- `norm = "percent"` by default; spaa, MicroNiche, EcolUtils and
  EcoNiche's `niche_width_calc()` use the values as given
  (`norm = "none"`).

- The null tables are drawn by ecodive's own code, from PCG streams
  instead of R's random numbers: the same in distribution as vegan's
  `quasiswap_count` (whose moves were settled on its outputs, as its
  documentation doesn't give them all), not the same draws. vegan's
  moves can't raise the fill of some tables (they can't fill a last
  empty cell), so vegan and EcolUtils never finish on tables with no
  zeros, or with very few; when the fill must rise and no move has
  changed it in a long run, ecodive moves one read at a time instead.

- Features absent from every state are kept, with `NA` indices
  (EcolUtils expects them removed first; EcoNiche drops features below
  `min_occ = 3` and `min_abund = 5`).

- EcolUtils' `sign` is the `class` column here, with levels
  `"specialist"`, `"neutral"` and `"generalist"`.

- MicroNiche sums each group's counts; `groups` averages each group's
  (normalized) values, as EcoNiche's `agg_fun = "mean"` does. They agree
  for groups of equal size with `norm = "none"`. MicroNiche's
  `levins.Bn()` is `levins` divided by \\K\\.

## Same names in other packages

None known. spaa's `niche.width()`, EcolUtils' `spec.gen()`,
MicroNiche's `levins.Bn()`, `hurlberts.Bn()` and `feinsingers.PS()`, and
EcoNiche's `niche_width_calc()` and `levins_calc_group()` compute the
same quantities.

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

Levins, R. (1968). *Evolution in Changing Environments*. Princeton
University Press.

Hurlbert, S. H. (1978). The measurement of niche overlap and some
relatives. *Ecology*, 59, 67–77.
[doi:10.2307/1936632](https://doi.org/10.2307/1936632)

Feinsinger, P., Spears, E. E., & Poole, R. W. (1981). A simple measure
of niche breadth. *Ecology*, 62, 27–32.
[doi:10.2307/1936664](https://doi.org/10.2307/1936664)

Pandit, S. N., Kolasa, J., & Cottenie, K. (2009). Contrasts between
habitat generalists and specialists: an empirical extension to the basic
metacommunity framework. *Ecology*, 90, 2253–2262.
[doi:10.1890/08-0851.1](https://doi.org/10.1890/08-0851.1)

Logares, R., Lindström, E. S., Langenheder, S., et al. (2013).
Biogeography of bacterial communities exposed to progressive long-term
environmental change. *The ISME Journal*, 7, 937–948.
[doi:10.1038/ismej.2012.168](https://doi.org/10.1038/ismej.2012.168)

Miklós, I., & Podani, J. (2004). Randomization of presence-absence
matrices: comments and new algorithms. *Ecology*, 85, 86–92.
[doi:10.1890/03-0101](https://doi.org/10.1890/03-0101)

Patefield, W. M. (1981). Algorithm AS 159: an efficient method of
generating random R × C tables with given row and column totals.
*Applied Statistics*, 30, 91–97.
[doi:10.2307/2346669](https://doi.org/10.2307/2346669)

Finn, D. R., Yu, J., Ilhan, Z. E., et al. (2020). MicroNiche: an R
package for assessing microbial niche breadth and overlap from amplicon
sequencing data. *FEMS Microbiology Ecology*, 96, fiaa131.
[doi:10.1093/femsec/fiaa131](https://doi.org/10.1093/femsec/fiaa131)

Salazar, G. (2015). EcolUtils: utilities for community ecology analysis.
R package, <https://github.com/GuillemSalazar/EcolUtils>.

## See also

[`plot.ecodive_niche_breadth()`](https://cmmr.github.io/ecodive/reference/plot.ecodive_niche_breadth.md),
[`neutral_model()`](https://cmmr.github.io/ecodive/reference/neutral_model.md),
[`assembly_processes()`](https://cmmr.github.io/ecodive/reference/assembly_processes.md)

## Examples

``` r
    # 30 samples along a gradient: 20 features occur everywhere, 20 in
    # a few neighbouring samples each.
    set.seed(1)
    counts <- cbind(
      matrix(rpois(30 * 20, 20), 30, 20),
      sapply(1:20, function (j) rpois(30, 100 * (abs(1:30 - 1.5 * j) < 3))) )
    dimnames(counts) <- list(paste0('S', 1:30), paste0('F', 1:40))

    niche_breadth(counts, index = c('levins', 'levins_std', 'shannon'))
#> # A data.frame: 40 × 6
#> # Niche breadth across 30 states
#>    feature total occurrence levins levins_std shannon
#>    <chr>   <dbl>      <int>  <dbl>      <dbl>   <dbl>
#>  1 F1      0.809         30   28.9      0.961    3.38
#>  2 F2      0.811         30   28.3      0.941    3.37
#>  3 F3      0.852         30   28.6      0.952    3.38
#>  4 F4      0.77          30   28.7      0.956    3.38
#>  5 F5      0.764         30   28.3      0.942    3.37
#>  6 F6      0.779         30   27.9      0.928    3.36
#>  7 F7      0.743         30   27.9      0.927    3.36
#>  8 F8      0.771         30   28.3      0.94     3.37
#>  9 F9      0.795         30   28.2      0.937    3.37
#> 10 F10     0.83          30   28.4      0.943    3.37
#> # … 30 more rows
#> # Use print(x, n = ...) to see more rows
#> # Attributes: method, n_states, norm

    # States as groups of samples
    niche_breadth(counts, groups = rep(1:5, each = 6))
#> # A data.frame: 40 × 4
#> # Niche breadth across 5 states
#>    feature total occurrence levins_std
#>    <chr>   <dbl>      <int>      <dbl>
#>  1 F1      0.135          5      0.998
#>  2 F2      0.135          5      0.997
#>  3 F3      0.142          5      0.996
#>  4 F4      0.128          5      0.995
#>  5 F5      0.127          5      0.975
#>  6 F6      0.13           5      0.983
#>  7 F7      0.124          5      0.99
#>  8 F8      0.129          5      0.998
#>  9 F9      0.132          5      0.989
#> 10 F10     0.138          5      0.988
#> # … 30 more rows
#> # Use print(x, n = ...) to see more rows
#> # Attributes: method, n_states, norm

    res <- niche_breadth_test(counts, n_draws = 99)
    res
#> # A data.frame: 40 × 11
#> # Niche breadth null model test
#> # Standardized Levins' B (B_A); quasiswap_count null model, 99 draws, 95% interval
#> # 20 generalists, 0 neutral, 20 specialists
#>    feature total occurrence   obs null_mean null_sd lower upper     z p_value
#>    <chr>   <dbl>      <int> <dbl>     <dbl>   <dbl> <dbl> <dbl> <dbl>   <dbl>
#>  1 F1      0.809         30 0.961     0.373  0.0666 0.254 0.512  8.83    0.02
#>  2 F2      0.811         30 0.941     0.376  0.0614 0.273 0.496  9.2     0.02
#>  3 F3      0.852         30 0.952     0.368  0.0623 0.266 0.489  9.37    0.02
#>  4 F4      0.77          30 0.956     0.382  0.0744 0.224 0.515  7.72    0.02
#>  5 F5      0.764         30 0.942     0.36   0.0696 0.242 0.487  8.36    0.02
#>  6 F6      0.779         30 0.928     0.366  0.0571 0.268 0.457  9.84    0.02
#>  7 F7      0.743         30 0.927     0.362  0.062  0.249 0.495  9.11    0.02
#>  8 F8      0.771         30 0.94      0.377  0.0676 0.24  0.493  8.33    0.02
#>  9 F9      0.795         30 0.937     0.37   0.0603 0.252 0.492  9.4     0.02
#> 10 F10     0.83          30 0.943     0.377  0.0671 0.254 0.498  8.45    0.02
#> # … 30 more rows
#> # … 1 more column: class <fct>
#> # Use print(x, n = ...) to see more rows
#> # Attributes: method, n_states, norm, index, null_model, n_draws, conf_level
    plot(res)


    # Each sample's community breadth
    niche_breadth_community(counts)
#>        S1        S2        S3        S4        S5        S6        S7        S8 
#> 0.6619489 0.5852571 0.6066420 0.5413842 0.5284340 0.6158803 0.5181933 0.5212197 
#>        S9       S10       S11       S12       S13       S14       S15       S16 
#> 0.5769823 0.5349425 0.5419396 0.6065263 0.5467931 0.5336550 0.6241686 0.5379245 
#>       S17       S18       S19       S20       S21       S22       S23       S24 
#> 0.5362209 0.6247631 0.5460009 0.5506155 0.6009581 0.5360966 0.5282020 0.6058156 
#>       S25       S26       S27       S28       S29       S30 
#> 0.5500729 0.5299517 0.5898788 0.5073400 0.5886909 0.6805225 
```
