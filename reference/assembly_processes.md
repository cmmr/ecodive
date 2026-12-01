# Community Assembly Processes (QPEN)

Estimates which ecological process most shaped the difference between
each pair of samples, by Stegen et al.'s (2013, 2015) framework (iCAMP's
"quantitative process estimation", QPEN): **selection** where the
phylogenetic turnover differs from chance
([`beta_nti()`](https://cmmr.github.io/ecodive/reference/beta_nti.md)),
otherwise **dispersal** where the turnover of individuals does
([`raup_crick_bray()`](https://cmmr.github.io/ecodive/reference/raup_crick_bray.md)),
and otherwise **drift** ("undominated"). The proportions of pairs in
each class summarize a study, or each group.

## Usage

``` r
assembly_processes(
  counts = NULL,
  tree = NULL,
  taxa_dm = NULL,
  groups = NULL,
  data = NULL,
  n_draws = 999L,
  nti_threshold = 2,
  rc_threshold = 0.95,
  beta_nti = NULL,
  rc_bray = NULL,
  margin = 1L,
  seed = 0L,
  cpus = n_cpus()
)

# S3 method for class 'ecodive_assembly'
plot(x, type = c("bar", "scatter"), ...)
```

## Arguments

- counts:

  A numeric matrix of counts (samples \\\times\\ taxa), or any of the
  other objects listed in "Input Types"; whole numbers, for
  [`raup_crick_bray()`](https://cmmr.github.io/ecodive/reference/raup_crick_bray.md)
  (rarefy first). Can be `NULL` when `beta_nti` and `rc_bray` are both
  given.

- tree:

  A `phylo`-class object representing the phylogenetic tree for the OTUs
  in `counts`. The OTU identifiers given by `colnames(counts)` must be
  present in `tree`. Can be omitted if a tree is embedded with the
  `counts` object or as `attr(counts, 'tree')`. For
  [`faith()`](https://cmmr.github.io/ecodive/reference/faith.md),
  [`hill_phylo()`](https://cmmr.github.io/ecodive/reference/hill_phylo.md),
  [`shannon_phylo()`](https://cmmr.github.io/ecodive/reference/shannon_phylo.md)
  and the UniFrac variants other than
  [`weighted_unifrac()`](https://cmmr.github.io/ecodive/reference/weighted_unifrac.md),
  the result depends on where the tree is rooted; an unrooted tree (for
  example from FastTree) should be rooted first, e.g. with
  [`root_midpoint()`](https://cmmr.github.io/ecodive/reference/root_midpoint.md),
  and gets a warning when its root isn't at the midpoint.

- taxa_dm:

  Instead of `tree`: the dissimilarities among the taxa, as a `dist`
  object or symmetric matrix (picante's `dis`, which may be
  functional-trait distances, for instance). Labels are matched to the
  taxa of `counts`; without labels, rows are taken in the order of
  `counts`' taxa. An embedded tree is ignored when `taxa_dm` is given.

- groups:

  Optional: the samples' groups (one value per sample, or the name of a
  column of `data`). Then only the pairs of samples in the same group
  are computed and classified, and proportions are given for each group.
  Default: `NULL` (all pairs, one group).

- data:

  A data frame with one row per sample, holding `groups`. Matched to the
  samples by row names when it has them. Default: `NULL`

- n_draws:

  The number of null draws for
  [`beta_nti()`](https://cmmr.github.io/ecodive/reference/beta_nti.md)
  and
  [`raup_crick_bray()`](https://cmmr.github.io/ecodive/reference/raup_crick_bray.md).
  Default: `999`

- nti_threshold:

  \\\|\beta\textrm{NTI}\|\\ above this is selection. Default: `2`
  (Stegen et al.; iCAMP's default is 1.96).

- rc_threshold:

  \\\|\textrm{RC}\_{\textrm{bray}}\|\\ above this is dispersal. Default:
  `0.95`

- beta_nti, rc_bray:

  Optional: results of
  [`beta_nti()`](https://cmmr.github.io/ecodive/reference/beta_nti.md)
  and
  [`raup_crick_bray()`](https://cmmr.github.io/ecodive/reference/raup_crick_bray.md)
  (or any `dist` or square matrix of the values) to classify, instead of
  computing them. Compute them once to try other thresholds.

- margin:

  The margin containing samples. `1` if samples are rows, `2` if samples
  are columns. Ignored when `counts` is a special object class (e.g.
  `phyloseq`). Default: `1`

- seed:

  An integer seed for the shuffles. The same `seed` gives identical
  results, for any number of `cpus` and whichever `pairs` are computed.
  Default: `0`

- cpus:

  How many parallel processing threads should be used. The default,
  [`n_cpus()`](https://cmmr.github.io/ecodive/reference/n_cpus.md), is
  the CPU cores this R process may use, within any limits set on it.
  Results are the same for any `cpus`.

- x:

  A result of `assembly_processes()`.

- type:

  For [`plot()`](https://rdrr.io/r/graphics/plot.default.html): `"bar"`
  (the default), a stacked bar of the five proportions for each group
  (or all pairs); or `"scatter"`, \\\beta\\NTI against
  RC\\\_{\textrm{bray}}\\ for every pair, coloured by process, with the
  thresholds.

- ...:

  For [`plot()`](https://rdrr.io/r/graphics/plot.default.html):
  graphical parameters, such as `main`.

## Value

A data frame with one row per classified pair, of class
`c("ecodive_assembly", "data.frame")`, with columns:

- `sample_1`, `sample_2`: The pair's samples.

- `group`: Their group (with `groups` only).

- `beta_nti`, `rc_bray`: The pair's \\\beta\\NTI and
  RC\\\_{\textrm{bray}}\\.

- `process`: A factor with levels `"homogeneous selection"`,
  `"heterogeneous selection"`, `"homogenizing dispersal"`,
  `"dispersal limitation"` and `"undominated"`.

Attributes: `proportions`, a data frame with one row for all the pairs
(`group` `"all"`) and one per group, giving `n_pairs` and the proportion
of pairs in each of the five classes; `nti_threshold`, `rc_threshold`
and `n_draws` (`NA` when both were given).

## Details

Each pair of samples is put in the first class that applies:

|                         |                                            |
|-------------------------|--------------------------------------------|
| Class                   | When                                       |
| heterogeneous selection | \\\beta\\NTI \> `nti_threshold`            |
| homogeneous selection   | \\\beta\\NTI \< -`nti_threshold`           |
| dispersal limitation    | RC\\\_{\textrm{bray}}\\ \> `rc_threshold`  |
| homogenizing dispersal  | RC\\\_{\textrm{bray}}\\ \< -`rc_threshold` |
| undominated             | otherwise                                  |

Inequalities are strict, as in the papers and iCAMP's `qpen()`. Pairs
whose \\\beta\\NTI is `NA` (an empty sample) are left out; a pair that
needs RC\\\_{\textrm{bray}}\\ when it is `NA` gets an `NA` process.

The framework assumes phylogenetic signal in the taxa's niches (see
[`beta_nti()`](https://cmmr.github.io/ecodive/reference/beta_nti.md));
Stegen et al. (2015) and Zhou & Ning (2017) discuss its assumptions and
limits, and iCAMP (Ning et al. 2020) refines it by applying it within
phylogenetic bins. With many samples, `groups` (or fewer draws, for
exploration) saves time: every pair needs `n_draws` null values of both
statistics.

**Differences from iCAMP.** `qpen()`'s default `sig.bNTI` is 1.96; set
`nti_threshold = 1.96` to match. Its result has one row per pair with
both observed dissimilarities; ecodive's
[`beta_nti()`](https://cmmr.github.io/ecodive/reference/beta_nti.md) and
[`raup_crick_bray()`](https://cmmr.github.io/ecodive/reference/raup_crick_bray.md)
results hold them as attributes.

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

Stegen, J. C., Lin, X., Fredrickson, J. K., Chen, X., Kennedy, D. W.,
Murray, C. J., Rockhold, M. L., & Konopka, A. (2013). Quantifying
community assembly processes and identifying features that impose them.
*ISME Journal*, 7(11), 2069-2079.
[doi:10.1038/ismej.2013.93](https://doi.org/10.1038/ismej.2013.93)

Stegen, J. C., Lin, X., Fredrickson, J. K., & Konopka, A. E. (2015).
Estimating and mapping ecological processes influencing microbial
community assembly. *Frontiers in Microbiology*, 6, 370.
[doi:10.3389/fmicb.2015.00370](https://doi.org/10.3389/fmicb.2015.00370)

Zhou, J., & Ning, D. (2017). Stochastic community assembly: does it
matter in microbial ecology? *Microbiology and Molecular Biology
Reviews*, 81(4), e00002-17.
[doi:10.1128/MMBR.00002-17](https://doi.org/10.1128/MMBR.00002-17)

Ning, D., Yuan, M., Wu, L., Zhang, Y., Guo, X., Zhou, X., Yang, Y.,
Arkin, A. P., Firestone, M. K., & Zhou, J. (2020). A quantitative
framework reveals ecological drivers of grassland microbial community
assembly in response to warming. *Nature Communications*, 11, 4717.
[doi:10.1038/s41467-020-18560-z](https://doi.org/10.1038/s41467-020-18560-z)

## See also

[`beta_nti()`](https://cmmr.github.io/ecodive/reference/beta_nti.md),
[`raup_crick_bray()`](https://cmmr.github.io/ecodive/reference/raup_crick_bray.md),
[`neutral_model()`](https://cmmr.github.io/ecodive/reference/neutral_model.md).

Other Community assembly:
[`beta_nti()`](https://cmmr.github.io/ecodive/reference/beta_nti.md),
[`raup_crick_bray()`](https://cmmr.github.io/ecodive/reference/raup_crick_bray.md)

## Examples

``` r
    res <- assembly_processes(ex_counts, ex_tree, n_draws = 99)
    res
#> # A data.frame: 6 × 5
#> # Community Assembly Processes
#>   sample_1 sample_2 beta_nti rc_bray process
#>   <chr>    <chr>       <dbl>   <dbl> <fct>
#> 1 Saliva   Gums       -0.966   0.606 undominated
#> 2 Saliva   Nose       -1.16    1     dispersal limitation
#> 3 Saliva   Stool      -1.53    1     dispersal limitation
#> 4 Gums     Nose       -0.494   1     dispersal limitation
#> 5 Gums     Stool      -0.873   1     dispersal limitation
#> 6 Nose     Stool      -0.695   1     dispersal limitation
#> # Attributes: proportions, nti_threshold, rc_threshold, n_draws
    attr(res, 'proportions')
#>   group n_pairs homogeneous_selection heterogeneous_selection
#> 1   all       6                     0                       0
#>   homogenizing_dispersal dispersal_limitation undominated
#> 1                      0            0.8333333   0.1666667
    plot(res)


    # Classify again with other thresholds, without new draws.
    bnti <- beta_nti(ex_counts, ex_tree, n_draws = 99)
    rc   <- raup_crick_bray(ex_counts, n_draws = 99)
    assembly_processes(beta_nti = bnti, rc_bray = rc, nti_threshold = 1.96)
#> # A data.frame: 6 × 5
#> # Community Assembly Processes
#>   sample_1 sample_2 beta_nti rc_bray process
#>   <chr>    <chr>       <dbl>   <dbl> <fct>
#> 1 Saliva   Gums       -0.966   0.606 undominated
#> 2 Saliva   Nose       -1.16    1     dispersal limitation
#> 3 Saliva   Stool      -1.53    1     dispersal limitation
#> 4 Gums     Nose       -0.494   1     dispersal limitation
#> 5 Gums     Stool      -0.873   1     dispersal limitation
#> 6 Nose     Stool      -0.695   1     dispersal limitation
#> # Attributes: proportions, nti_threshold, rc_threshold, n_draws
```
