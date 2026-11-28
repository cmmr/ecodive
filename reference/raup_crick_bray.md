# Raup-Crick Dissimilarity from Null Communities

Whether two samples share fewer (or more) individuals or taxa than
communities assembled at random from the regional pool. Removes the
effect of differences in richness from beta diversity (Chase et al.
2011).

## Usage

``` r
raup_crick_bray(
  counts,
  n_draws = 999L,
  margin = 1L,
  pairs = NULL,
  seed = 0L,
  cpus = n_cpus()
)

raup_crick_null(
  counts,
  n_draws = 999L,
  margin = 1L,
  pairs = NULL,
  seed = 0L,
  cpus = n_cpus()
)
```

## Arguments

- counts:

  A numeric matrix of counts (samples \\\times\\ taxa, see `margin`), or
  any of the other objects listed in "Input Types". For
  `raup_crick_bray()`, whole numbers (individuals are drawn): rarefy
  first (see
  [`rarefy()`](https://cmmr.github.io/ecodive/reference/rarefy.md)), as
  Stegen et al. did. `raup_crick_null()` uses only presence.

- n_draws:

  The number of null tables (one null community per sample). Default:
  `999`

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

A distance matrix (class `c("ecodive_dist", "dist")`) with `method`
`"raup_crick_bray"` or `"raup_crick_null"`, and attributes:

- `raup_crick_bray()`: `bray`, the observed Bray-Curtis dissimilarities,
  one per element of the distance matrix, in the same order; and
  `n_draws`. RC\\\_{\textrm{bray}}\\ is in -1 .. 1.

- `raup_crick_null()`: `shared`, the observed numbers of shared taxa;
  and `n_draws`. Values are in \\1/(n\_{\textrm{draws}} + 1)\\ .. 1.

A pair with an empty sample is `NA`.

## Details

- `raup_crick_bray()`: **RC\\\_{\textrm{bray}}\\**, the abundance-based
  Raup-Crick of Stegen et al. (2013): where the observed Bray-Curtis
  dissimilarity falls among the Bray-Curtis dissimilarities of null
  communities, rescaled to -1 .. 1. Above +0.95: the samples share fewer
  individuals than chance (**dispersal limitation**, among pairs that
  [`beta_nti()`](https://cmmr.github.io/ecodive/reference/beta_nti.md)
  doesn't put down to selection); below -0.95: more (**homogenizing
  dispersal**). Also called RCbray or RC_bray.

- `raup_crick_null()`: Chase et al.'s incidence-based Raup-Crick
  dissimilarity, vegan's `raupcrick()`: the probability that null
  communities share no more taxa than observed, from 0 (more similar
  than chance) to 1 (less).

**Null communities.** The regional pool is the taxa of `counts`. Each
taxon's occupancy is the number of samples it occurs in, and its
regional abundance its mean relative abundance over the samples (as
iCAMP's default `meta.ab`; for rarefied counts, proportional to its
total count). A null community for a sample with \\S\\ taxa and \\N\\
individuals:

1.  draws \\S\\ distinct taxa, one at a time, each with probability
    proportional to its occupancy among those not yet drawn (vegan's
    `"r1"` null model);

2.  for `raup_crick_bray()`, gives each one individual and distributes
    the other \\N - S\\ individuals among them at random, with
    probabilities proportional to their regional abundances.

**RC\\\_{\textrm{bray}}\\.** Each draw makes one null community per
sample, used for all its pairs (as iCAMP's `RC.pc()` does), and computes
the Bray-Curtis dissimilarity of every pair of null communities. With
\\n\_\<\\ and \\n\_=\\ the numbers of null values below and equal to the
observed one, \\\alpha = (n\_\< + n\_=/2) / n\_{\textrm{draws}}\\ and
RC\\\_{\textrm{bray}} = 2\alpha - 1\\ (iCAMP's `RC.pc()`).

**Incidence-based Raup-Crick.** Each draw makes one null community per
sample (step 1 only), the same for all its pairs, as vegan's
`raupcrick()` does; with \\n\_\ge\\ the number of draws in which a pair
shares at least as many taxa as observed, the dissimilarity is
\\(n\_\ge + 1) / (n\_{\textrm{draws}} + 1)\\ (vegan's default tie
handling, `chase = FALSE`). It differs from
[`raup_crick()`](https://cmmr.github.io/ecodive/reference/raup_crick.md),
vegan's `vegdist(method = "raup")`, which assumes every taxon is equally
likely and needs no draws.

**Speed.** Drawing the taxa costs about \\O(S)\\ per community (taxa are
drawn from the table's non-zero entries, or from a Fenwick tree when the
drawn taxa become common), and the other individuals \\O(N)\\ (an alias
table) or, when there are many per taxon, \\O(S)\\ (conditional
binomials). A draw costs \\n\\ null communities and one pass over the
pairs. Draws run in parallel, each sample's null community from its own
random-number stream, so results are identical for any number of `cpus`,
and a pair's value doesn't depend on which other `pairs` are computed.

**Differences from iCAMP, Stegen's script and vegan**

The null model and the statistic follow iCAMP's `RC.pc()` (checked on
its outputs) and vegan's `raupcrick()`; ecodive draws with its own
random numbers (PCG), so values differ from theirs by Monte Carlo error
only. Given the same null communities, they agree exactly. Other
differences:

- Stegen et al. (2013) describe drawing null communities afresh for each
  pair; iCAMP, and ecodive, draw one per sample in each draw and use it
  for all of that sample's pairs (iCAMP's outputs show it: the null
  values of two pairs that share a sample are correlated). Each pair's
  null distribution is the same either way; only the correlation between
  pairs differs, and drawing costs \\n/2\\ times less.

- Stegen et al. (2013) weight the individuals by the taxa's regional
  abundance; ecodive, as iCAMP, uses their mean relative abundance,
  which is proportional to their total count when the counts are
  rarefied to one depth.

- Chase et al.'s script also offers other tie handling (vegan's
  `chase = TRUE`) and a rescaling to -1 .. 1 (`2 * x - 1`).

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

Chase, J. M., Kraft, N. J. B., Smith, K. G., Vellend, M., & Inouye, B.
D. (2011). Using null models to disentangle variation in community
dissimilarity from variation in alpha-diversity. *Ecosphere*, 2(2),
art24. [doi:10.1890/ES10-00117.1](https://doi.org/10.1890/ES10-00117.1)

Stegen, J. C., Lin, X., Fredrickson, J. K., Chen, X., Kennedy, D. W.,
Murray, C. J., Rockhold, M. L., & Konopka, A. (2013). Quantifying
community assembly processes and identifying features that impose them.
*ISME Journal*, 7(11), 2069-2079.
[doi:10.1038/ismej.2013.93](https://doi.org/10.1038/ismej.2013.93)

Ning, D., Yuan, M., Wu, L., Zhang, Y., Guo, X., Zhou, X., Yang, Y.,
Arkin, A. P., Firestone, M. K., & Zhou, J. (2020). A quantitative
framework reveals ecological drivers of grassland microbial community
assembly in response to warming. *Nature Communications*, 11, 4717.
[doi:10.1038/s41467-020-18560-z](https://doi.org/10.1038/s41467-020-18560-z)

## See also

[`assembly_processes()`](https://cmmr.github.io/ecodive/reference/assembly_processes.md),
[`beta_nti()`](https://cmmr.github.io/ecodive/reference/beta_nti.md),
[`raup_crick()`](https://cmmr.github.io/ecodive/reference/raup_crick.md),
[`bray()`](https://cmmr.github.io/ecodive/reference/bray.md).

Other Community assembly:
[`assembly_processes()`](https://cmmr.github.io/ecodive/reference/assembly_processes.md),
[`beta_nti()`](https://cmmr.github.io/ecodive/reference/beta_nti.md)

## Examples

``` r
    rc <- raup_crick_bray(ex_counts, n_draws = 99)
    rc
#> # A dist: 4 samples (lower triangle)
#> # Raup-Crick (Bray-Curtis)
#>       Saliva Gums Nose
#> Gums   0.606
#> Nose   1        1
#> Stool  1        1    1
#> # Attributes: method, bray, n_draws
    plot(rc)


    raup_crick_null(ex_counts, n_draws = 99)
#> # A dist: 4 samples (lower triangle)
#> # Raup-Crick Dissimilarity (Null Model)
#>       Saliva Gums Nose
#> Gums    0.29
#> Nose    1       1
#> Stool   1       1    1
#> # Attributes: method, shared, n_draws
```
