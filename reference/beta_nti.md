# Beta Nearest Taxon Index

Whether the phylogenetic turnover between two samples is greater or less
than chance: the standardized effect size of
[`weighted_beta_mntd()`](https://cmmr.github.io/ecodive/reference/beta_mpd.md)
against randomly shuffled taxa (Stegen et al. 2012, 2013). Values above
+2 mean more turnover than expected (**heterogeneous selection**), below
-2 less (**homogeneous selection**);
[`assembly_processes()`](https://cmmr.github.io/ecodive/reference/assembly_processes.md)
classifies the pairs.

## Usage

``` r
beta_nti(
  counts,
  tree = NULL,
  taxa_dm = NULL,
  weighted = TRUE,
  n_draws = 999L,
  margin = 1L,
  pairs = NULL,
  seed = 0L,
  cpus = n_cpus()
)
```

## Arguments

- counts:

  A numeric matrix of non-negative abundances (samples \\\times\\ taxa,
  see `margin`), or any of the other objects listed in "Input Types".
  Values need not be integers: the unweighted forms use only presence,
  and the weighted forms only relative abundances. The taxa must have
  names, to match them to the tips of `tree` or the labels of `taxa_dm`.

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

- weighted:

  Use the abundance-weighted beta MNTD, as Stegen et al. and iCAMP do
  ([`weighted_beta_mntd()`](https://cmmr.github.io/ecodive/reference/beta_mpd.md)),
  or the unweighted one
  ([`beta_mntd()`](https://cmmr.github.io/ecodive/reference/beta_mpd.md)).
  Default: `TRUE`

- n_draws:

  The number of shuffles (null draws). Default: `999`

- margin:

  The margin containing samples. `1` if samples are rows, `2` if samples
  are columns. Ignored when `counts` is a special object class (e.g.
  `phyloseq`). Default: `1`

- pairs:

  Which combinations of samples should distances be calculated for? The
  default value (`NULL`) calculates all-vs-all. Provide a numeric or
  logical vector specifying positions in the distance matrix to
  calculate. See examples.

- seed:

  An integer seed for the shuffles. The same `seed` gives identical
  results, for any number of `cpus` and whichever `pairs` are computed.
  Default: `0`

- cpus:

  How many parallel processing threads should be used. The default,
  [`n_cpus()`](https://cmmr.github.io/ecodive/reference/n_cpus.md), is
  the CPU cores this R process may use, within any limits set on it.
  Results are the same for any `cpus`.

## Value

A distance matrix of the \\\beta\\NTI values (class
`c("ecodive_dist", "dist")`, `method` `"beta_nti"`; negative values are
normal), with attributes:

- `beta_mntd`, `null_mean`, `null_sd`: the observed beta MNTD, and the
  mean and standard deviation (divisor \\n - 1\\) of the null values,
  each one per element of the distance matrix, in the same order.

- `n_draws`, `weighted`.

A pair with an empty sample is `NA`. When every null value equals the
observed one (`null_sd` is 0), \\\beta\\NTI is 0, as in iCAMP.

## Details

\$\$\beta\textrm{NTI}\_{kl} = \frac{\beta\textrm{MNTD}\_{kl} -
\overline{\beta\textrm{MNTD}}\_{\textrm{null}}}{\textrm{sd}(\beta\textrm{MNTD}\_{\textrm{null}})}\$\$

Each null draw shuffles the taxa across the tips of the tree (Kembel
2009's "taxa shuffle", picante's `taxaShuffle()`), the same shuffle for
every pair of samples, and recomputes beta MNTD. The tree is first
pruned to the taxa of `counts` (as Stegen et al. did), so the taxa are
shuffled among themselves. Taxa that are absent from every sample stay
in the pool: remove them first if they should not. With `taxa_dm`, the
labels are shuffled in the same way.

**Assumptions.** \\\beta\\NTI reads phylogenetic turnover as niche
turnover, which holds only if closely related taxa have similar habitat
preferences (phylogenetic signal), at least over short phylogenetic
distances. Check it first, for instance with a Mantel correlogram
([`mantel_correlogram()`](https://cmmr.github.io/ecodive/reference/mantel_correlogram.md))
between differences in the taxa's environmental optima and their
phylogenetic distances (Stegen et al. 2013, 2015). Stegen et al. used
counts rarefied to an equal depth.

**Speed and memory.** Each draw computes, for every sample, the distance
from every tip to the sample's nearest taxon (two passes over the tree),
then each pair's beta MNTD from lookups, so a draw costs about \\n T +
n\_{\textrm{pairs}} \bar{S}\\ steps for \\n\\ samples, \\T\\ taxa and
\\\bar{S}\\ taxa per sample, with no taxa \\\times\\ taxa matrix. Draws
run in parallel, each from its own random-number stream, and are summed
in a fixed order, so results are identical for any number of `cpus`. Use
`pairs` (for instance, only the pairs within treatments) to save time
with many samples.

**Differences from iCAMP and Stegen's scripts**

Given the same shuffles, the null values equal picante's `comdistnt()`
on the shuffled distance matrices to about \\10^{-12}\\, and
\\\beta\\NTI is iCAMP's `bNTIn.p()` formula; the shuffles themselves
differ (ecodive's random numbers, PCG, rather than R's), so values
differ by Monte Carlo error. iCAMP (as picante's `taxaShuffle()`)
shuffles the taxa across every tip of the distance matrix it is given,
where ecodive first prunes the tree (or `taxa_dm`) to the taxa of
`counts`: the same when, as usual, the tree's tips are the table's taxa.
iCAMP's default is 1000 draws. Its `correct.special` option is not
offered.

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

Stegen, J. C., Lin, X., Konopka, A. E., & Fredrickson, J. K. (2012).
Stochastic and deterministic assembly processes in subsurface microbial
communities. *ISME Journal*, 6(9), 1653-1664.
[doi:10.1038/ismej.2012.22](https://doi.org/10.1038/ismej.2012.22)

Stegen, J. C., Lin, X., Fredrickson, J. K., Chen, X., Kennedy, D. W.,
Murray, C. J., Rockhold, M. L., & Konopka, A. (2013). Quantifying
community assembly processes and identifying features that impose them.
*ISME Journal*, 7(11), 2069-2079.
[doi:10.1038/ismej.2013.93](https://doi.org/10.1038/ismej.2013.93)

Kembel, S. W. (2009). Disentangling niche and neutral influences on
community assembly: assessing the performance of community phylogenetic
structure tests. *Ecology Letters*, 12(9), 949-960.
[doi:10.1111/j.1461-0248.2009.01354.x](https://doi.org/10.1111/j.1461-0248.2009.01354.x)

Ning, D., Yuan, M., Wu, L., Zhang, Y., Guo, X., Zhou, X., Yang, Y.,
Arkin, A. P., Firestone, M. K., & Zhou, J. (2020). A quantitative
framework reveals ecological drivers of grassland microbial community
assembly in response to warming. *Nature Communications*, 11, 4717.
[doi:10.1038/s41467-020-18560-z](https://doi.org/10.1038/s41467-020-18560-z)

## See also

[`assembly_processes()`](https://cmmr.github.io/ecodive/reference/assembly_processes.md),
[`raup_crick_bray()`](https://cmmr.github.io/ecodive/reference/raup_crick_bray.md),
[`weighted_beta_mntd()`](https://cmmr.github.io/ecodive/reference/beta_mpd.md);
[`mntd_ses()`](https://cmmr.github.io/ecodive/reference/mpd_ses.md) for
the NTI of single samples.

Other Community assembly:
[`assembly_processes()`](https://cmmr.github.io/ecodive/reference/assembly_processes.md),
[`raup_crick_bray()`](https://cmmr.github.io/ecodive/reference/raup_crick_bray.md)

## Examples

``` r
    bnti <- beta_nti(ex_counts, ex_tree, n_draws = 99)
    bnti
#> # A dist: 4 samples (lower triangle)
#> # Beta Nearest Taxon Index (betaNTI)
#>       Saliva   Gums   Nose
#> Gums  -0.966
#> Nose  -1.16  -0.494
#> Stool -1.53  -0.873 -0.695
#> # Attributes: method, beta_mntd, null_mean, null_sd, n_draws, weighted
    plot(bnti)

```
