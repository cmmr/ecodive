# Faith's Phylogenetic Diversity (PD)

Calculates the sum of the branch lengths for all species present in a
sample.

## Usage

``` r
faith(counts, tree = NULL, margin = 1L, cpus = n_cpus())
```

## Arguments

- counts:

  A numeric matrix of count data (samples \\\times\\ features).
  Typically contains absolute abundances (integer counts), though
  proportions are also accepted.

- tree:

  A `phylo`-class object representing the phylogenetic tree for the OTUs
  in `counts`. The OTU identifiers given by `colnames(counts)` must be
  present in `tree`. Can be omitted if a tree is embedded with the
  `counts` object or as `attr(counts, 'tree')`. For `faith()`,
  [`hill_phylo()`](https://cmmr.github.io/ecodive/reference/hill_phylo.md),
  [`shannon_phylo()`](https://cmmr.github.io/ecodive/reference/shannon_phylo.md)
  and the UniFrac variants other than
  [`weighted_unifrac()`](https://cmmr.github.io/ecodive/reference/weighted_unifrac.md),
  the result depends on where the tree is rooted; an unrooted tree (for
  example from FastTree) should be rooted first, e.g. with
  [`root_midpoint()`](https://cmmr.github.io/ecodive/reference/root_midpoint.md),
  and gets a warning when its root isn't at the midpoint.

- margin:

  The margin containing samples. `1` if samples are rows, `2` if samples
  are columns. Ignored when `counts` is a special object class (e.g.
  `phyloseq`). Default: `1`

- cpus:

  How many parallel processing threads should be used. The default,
  [`n_cpus()`](https://cmmr.github.io/ecodive/reference/n_cpus.md), is
  the CPU cores this R process may use, within any limits set on it.
  Results are the same for any `cpus`.

## Details

Faith's PD is defined as: \$\$\sum\_{i = 1}^{n} L_i A_i\$\$

Where:

- \\n\\ : The number of branches in the phylogenetic tree.

- \\L_i\\ : The length of the \\i\\-th branch.

- \\A_i\\ : A binary value (1 if any descendants of branch \\i\\ are
  present in the sample, 0 otherwise).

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

Faith, D. P. (1992). Conservation evaluation and phylogenetic diversity.
*Biological Conservation*, 61(1), 1-10.
[doi:10.1016/0006-3207(92)91201-3](https://doi.org/10.1016/0006-3207%2892%2991201-3)

## See also

[`alpha_div()`](https://cmmr.github.io/ecodive/reference/alpha_div.md),
[`vignette('adiv')`](https://cmmr.github.io/ecodive/articles/adiv.md)

Other Phylogenetic metrics:
[`beta_mpd()`](https://cmmr.github.io/ecodive/reference/beta_mpd.md),
[`bwpd()`](https://cmmr.github.io/ecodive/reference/bwpd.md),
[`generalized_unifrac()`](https://cmmr.github.io/ecodive/reference/generalized_unifrac.md),
[`hill_phylo()`](https://cmmr.github.io/ecodive/reference/hill_phylo.md),
[`mpd()`](https://cmmr.github.io/ecodive/reference/mpd.md),
[`mpd_ses()`](https://cmmr.github.io/ecodive/reference/mpd_ses.md),
[`normalized_unifrac()`](https://cmmr.github.io/ecodive/reference/normalized_unifrac.md),
[`philr_distance()`](https://cmmr.github.io/ecodive/reference/philr_distance.md),
[`shannon_phylo()`](https://cmmr.github.io/ecodive/reference/shannon_phylo.md),
[`unweighted_unifrac()`](https://cmmr.github.io/ecodive/reference/unweighted_unifrac.md),
[`variance_adjusted_unifrac()`](https://cmmr.github.io/ecodive/reference/variance_adjusted_unifrac.md),
[`weighted_unifrac()`](https://cmmr.github.io/ecodive/reference/weighted_unifrac.md)

## Examples

``` r
    faith(ex_counts, tree = ex_tree)
#> Saliva   Gums   Nose  Stool 
#>    180    191    215    202 
```
