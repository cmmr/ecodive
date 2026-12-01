# Phylogenetic Entropy

Allen et al.'s (2009) phylogenetic generalisation of Shannon's entropy:
each branch of the tree contributes its length times the Shannon term of
the proportion of the sample's abundance below it.

## Usage

``` r
shannon_phylo(counts, tree = NULL, margin = 1L, cpus = n_cpus())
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
  `counts` object or as `attr(counts, 'tree')`. For
  [`faith()`](https://cmmr.github.io/ecodive/reference/faith.md),
  [`hill_phylo()`](https://cmmr.github.io/ecodive/reference/hill_phylo.md),
  `shannon_phylo()` and the UniFrac variants other than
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

With \\L_b\\ the length of branch \\b\\ and \\a_b\\ the proportion of
the sample's abundance in the tips below it, \$\$H_p = -\sum\_{b} L_b \\
a_b \ln a_b\$\$ (natural logarithms), over the branches with \\a_b \>
0\\. Branches between the sample's features and the root (\\a_b = 1\\)
contribute 0.

- One feature: 0.

- A star tree whose branches all have length \\L\\: \\L\\ times
  [`shannon()`](https://cmmr.github.io/ecodive/reference/shannon.md).

- It gives the phylogenetic Hill number of order 1: \\{}^1PD = \bar{T}
  \exp(H_p / \bar{T})\\, with \\\bar{T}\\ the abundance-weighted mean
  distance from the features to the root (see
  [`hill_phylo()`](https://cmmr.github.io/ecodive/reference/hill_phylo.md)).

\\a_b\\ is measured from the root, so the values depend on where the
tree is rooted (as for
[`faith()`](https://cmmr.github.io/ecodive/reference/faith.md)); root an
unrooted tree first, e.g. with
[`root_midpoint()`](https://cmmr.github.io/ecodive/reference/root_midpoint.md).

entropart's `AllenH(Ps, q = 1, PhyloTree, Normalize = FALSE)` gives the
same values (its default, `Normalize = TRUE`, divides by \\\bar{T}\\ on
an ultrametric tree). No other package's function has this name.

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

Allen, B., Kon, M., & Bar-Yam, Y. (2009). A new phylogenetic diversity
measure generalizing the Shannon index and its application to
phyllostomid bats. *American Naturalist*, 174(2), 236-243.
[doi:10.1086/600101](https://doi.org/10.1086/600101)

## See also

[`alpha_div()`](https://cmmr.github.io/ecodive/reference/alpha_div.md),
[`shannon()`](https://cmmr.github.io/ecodive/reference/shannon.md),
[`hill_phylo()`](https://cmmr.github.io/ecodive/reference/hill_phylo.md),
[`root_midpoint()`](https://cmmr.github.io/ecodive/reference/root_midpoint.md),
[`vignette('adiv')`](https://cmmr.github.io/ecodive/articles/adiv.md)

Other Phylogenetic metrics:
[`beta_mpd()`](https://cmmr.github.io/ecodive/reference/beta_mpd.md),
[`bwpd()`](https://cmmr.github.io/ecodive/reference/bwpd.md),
[`faith()`](https://cmmr.github.io/ecodive/reference/faith.md),
[`generalized_unifrac()`](https://cmmr.github.io/ecodive/reference/generalized_unifrac.md),
[`hill_phylo()`](https://cmmr.github.io/ecodive/reference/hill_phylo.md),
[`mpd()`](https://cmmr.github.io/ecodive/reference/mpd.md),
[`mpd_ses()`](https://cmmr.github.io/ecodive/reference/mpd_ses.md),
[`normalized_unifrac()`](https://cmmr.github.io/ecodive/reference/normalized_unifrac.md),
[`philr_distance()`](https://cmmr.github.io/ecodive/reference/philr_distance.md),
[`unweighted_unifrac()`](https://cmmr.github.io/ecodive/reference/unweighted_unifrac.md),
[`variance_adjusted_unifrac()`](https://cmmr.github.io/ecodive/reference/variance_adjusted_unifrac.md),
[`weighted_unifrac()`](https://cmmr.github.io/ecodive/reference/weighted_unifrac.md)

## Examples

``` r
    shannon_phylo(ex_counts, tree = ex_tree)
#>    Saliva      Gums      Nose     Stool 
#> 32.609497 16.463569 26.418296  2.097884 
```
