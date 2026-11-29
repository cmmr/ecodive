# Shared Features of Groups (Venn and UpSet)

Which features (taxa, ASVs, genes) each group of samples has, and how
many are shared by each combination of groups: the counts that a Venn
diagram or an UpSet plot of shared features shows. A feature is **in** a
group when its value is above `detection` in at least a fraction
`prevalence` of the group's samples (and in at least one), the rule of
[`core_features()`](https://cmmr.github.io/ecodive/reference/core_features.md).
The result has one row for each combination of groups that some features
are in exactly, which its
[plot()](https://cmmr.github.io/ecodive/reference/plot.ecodive_shared_features.md)
draws.

## Usage

``` r
shared_features(
  counts,
  groups,
  data = NULL,
  detection = 0,
  prevalence = 0,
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

  The group of each sample (a body site, a treatment, a host, ...): one
  value per sample, matched to the samples by name when both are named,
  else in the samples' order; or, with `data`, the name of one of its
  columns. At least 2 groups are needed. Groups are in the order of a
  factor's levels, else sorted. Samples whose group is `NA` are left
  out.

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

  A feature is in a group when it is above `detection` in **at least**
  this fraction of the group's samples, and in at least one. A number
  from 0 to 1. Default: `0`, in any one of the group's samples (see
  **Details**).

- norm:

  The units of `detection` and of the abundances reported: `"percent"`
  (the default) divides each sample by its total, so values are relative
  abundances (from 0 to 1); `"none"` keeps the table's values (counts,
  as q2-feature-table uses them). No other normalization is accepted.
  Prevalence at `detection = 0` is the same either way.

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

A data frame of class `c("ecodive_shared_features", "data.frame")` with
one row for each **exclusive** intersection that is not empty: each
combination of groups that some features are in, and in no other group.
These are the regions of a Venn diagram and the bars of an UpSet plot.
Rows are ordered by `n_features` (descending), then by `degree`, then by
the groups' order (combinations with earlier groups first). Columns:

- `groups`:

  The groups of the intersection, joined by `" & "`.

- `degree`:

  Their number.

- `n_features`:

  The number of features in exactly these groups.

- `share_features`:

  `n_features` over the number of features in any group.

- `n_inclusive`:

  The number of features in all of these groups, whether or not they are
  also in others (ComplexUpset's "inclusive intersection",
  ComplexHeatmap's `mode = "intersect"`).

- `mean_abundance`:

  The sum, over the intersection's features, of each feature's
  abundance: its mean value in the samples of each group it is in,
  summed over those groups and divided by the number of groups, so that
  each group counts equally whatever its number of samples, and a
  feature's values in groups it is not in don't count. Relative
  abundances with `norm = "percent"`. This is the value of MicEco's
  `ps_venn(weight = TRUE)` (see **Details**).

- `share_abundance`:

  `mean_abundance` over its sum over all the rows.

Attributes:

- `method`:

  `"shared_features"`.

- `detection`, `prevalence`, `norm`:

  As used.

- `n_samples`:

  The samples in each group (a named integer).

- `set_sizes`:

  The number of features in each group (a named integer).

- `patterns`:

  A logical matrix, one row per row of the result and one column per
  group: the groups of each intersection.

- `members`:

  A list with the names of the features of each row (their indices if
  they have none), named by `groups`.

- `presence`:

  A logical matrix of every feature (rows, named) \\\times\\ group:
  whether the feature is in the group.

- `n_absent`:

  The number of features in no group, which no row counts.

- `n_left_out`:

  The samples left out: those whose group is `NA`, and those whose
  values are all 0.

## Details

**What "in a group" means.** Most papers, and MicEco's `ps_venn()` by
default, count a feature as in a group when it has any reads in any of
the group's samples: here `detection = 0` and `prevalence = 0`, the
defaults. A group's set then grows with its number of samples and their
depth, so groups of unequal size or depth give misleading diagrams
(Shade & Handelsman 2012): a larger group "has" more features just by
being sampled more. Compare groups with equal numbers of samples,
rarefied to the same depth
([`rarefy()`](https://cmmr.github.io/ecodive/reference/rarefy.md)), or
ask for a feature in a share of the group's samples: `prevalence = 0.5`
makes each group's set its core, as
[`core_features()`](https://cmmr.github.io/ecodive/reference/core_features.md)
with `groups` finds it. A `detection` above 0 (with `norm = "percent"`,
a relative abundance such as `0.001`, 0.1%) ignores features too rare to
be detected in every sample.

Detection is strict and prevalence inclusive: a feature is in a group of
\\n\\ samples when it is above `detection` in at least \\\lceil p \\ n
\rceil\\ of them (at least 1), as in
[`core_features()`](https://cmmr.github.io/ecodive/reference/core_features.md).

**Exclusive intersections.** Each row counts the features in exactly its
groups: a feature in groups A, B and C is counted in the row `A & B & C`
only, not in `A & B`. These are the numbers in a Venn diagram's regions
and on the bars of UpSetR's, ComplexUpset's (`mode = "distinct"`) and
UpSetPlot's plots. A group's set size is the sum of the `n_features` of
the rows that include it; `n_inclusive` gives the features shared by the
groups of a row whatever else they are in.

**MicEco.** `prevalence` is MicEco's `fraction` (both inclusive; MicEco
has no detection limit, so keep `detection = 0`): the regions of
`ps_venn(ps, group, fraction = p, plot = FALSE)` are the `members` of
`shared_features(counts, group, prevalence = p)`, and the values of its
`weight = TRUE` diagram are `mean_abundance` (with `relative = FALSE`,
of `norm = "none"`).

**ampvis2.** `amp_venn(data, group_by, cut_a, cut_f)` (at most 3 groups)
puts an OTU in a group by the same rule, with `detection = cut_a / 100`
and `prevalence = cut_f / 100` (its abundance is strictly above `cut_a`%
in at least `cut_f`% of the group's samples): its regions are those of
`shared_features()`, except at `cut_f = 0`, where ampvis2 puts every OTU
in every group. Its percentages differ from `share_abundance`: they are
each region's share of the features' abundances averaged over all the
groups (not only those a feature is in), with the features in no group
("Non-core") in the total.

**Feature lists.** `attr(x, "members")` lists the features of each row,
as MicEco's `ps_venn(plot = FALSE)` does, and `attr(x, "presence")` says
which groups each feature is in.

The one pass over the table is threaded over features and keeps sparse
tables sparse; the result is the same for any `cpus`.

## Same names in other packages

MicEco has `ps_venn()`, ampvis2 `amp_venn()`, UpSetR and ComplexUpset
`upset()`, and gplots `venn()`. None is masked.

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

Lex, A., Gehlenborg, N., Strobelt, H., Vuillemot, R., & Pfister, H.
(2014). UpSet: visualization of intersecting sets. *IEEE Transactions on
Visualization and Computer Graphics*, 20, 1983–1992.
[doi:10.1109/TVCG.2014.2346248](https://doi.org/10.1109/TVCG.2014.2346248)

Conway, J. R., Lex, A., & Gehlenborg, N. (2017). UpSetR: an R package
for the visualization of intersecting sets and their properties.
*Bioinformatics*, 33, 2938–2940.
[doi:10.1093/bioinformatics/btx364](https://doi.org/10.1093/bioinformatics/btx364)

Shade, A., & Handelsman, J. (2012). Beyond the Venn diagram: the hunt
for a core microbiome. *Environmental Microbiology*, 14, 4–12.
[doi:10.1111/j.1462-2920.2011.02585.x](https://doi.org/10.1111/j.1462-2920.2011.02585.x)

## See also

[`plot.ecodive_shared_features()`](https://cmmr.github.io/ecodive/reference/plot.ecodive_shared_features.md);
[`core_features()`](https://cmmr.github.io/ecodive/reference/core_features.md)
for the features most samples share;
[`indicator_species()`](https://cmmr.github.io/ecodive/reference/indicator_species.md)
for features associated with a group;
[`da_test()`](https://cmmr.github.io/ecodive/reference/da_test.md) for
differences in abundance.

## Examples

``` r
    # ex_counts has 4 samples: Saliva, Gums, Nose and Stool.
    res <- shared_features(ex_counts, c('oral', 'oral', 'skin', 'gut'))
    res
#> # A data.frame: 3 × 7
#> # Shared features of 3 groups: 6 features in any group, 4 in all
#> # Present: in any sample of the group
#>   groups            degree n_features share_features n_inclusive mean_abundance
#>   <chr>              <int>      <int>          <dbl>       <int>          <dbl>
#> 1 gut & oral & skin      3          4          0.667           4         0.752
#> 2 gut & skin             2          1          0.167           5         0.165
#> 3 oral & skin            2          1          0.167           5         0.0834
#> # … 1 more column: share_abundance <dbl>
#> # Attributes: method, detection, prevalence, norm, n_samples, set_sizes,
#> #   patterns, members, presence, n_absent, n_left_out
    attr(res, 'members')
#> $`gut & oral & skin`
#> [1] "Streptococcus"  "Bacteroides"    "Haemophilus"    "Staphylococcus"
#> 
#> $`gut & skin`
#> [1] "Corynebacterium"
#> 
#> $`oral & skin`
#> [1] "Propionibacterium"
#> 
    plot(res)


    # Above 1% relative abundance.
    res <- shared_features(ex_counts, 1:4, detection = 0.01)
    res
#> # A data.frame: 4 × 7
#> # Shared features of 4 groups: 6 features in any group, 0 in all
#> # Present: above 1% in any sample of the group
#>   groups    degree n_features share_features n_inclusive mean_abundance
#>   <chr>      <int>      <int>          <dbl>       <int>          <dbl>
#> 1 3              1          3          0.5             4          0.244
#> 2 4              1          1          0.167           1          0.248
#> 3 1 & 2          2          1          0.167           2          0.155
#> 4 1 & 2 & 3      3          1          0.167           1          0.347
#> # … 1 more column: share_abundance <dbl>
#> # Attributes: method, detection, prevalence, norm, n_samples, set_sizes,
#> #   patterns, members, presence, n_absent, n_left_out
    plot(res)

    plot(res, 'venn')

```
