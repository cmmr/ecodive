# Balance-Weighted Phylogenetic Diversity (BWPD)

McCoy & Matsen's (2013) abundance-weighted, unrooted phylogenetic
diversity: each branch counts by how evenly the sample's abundance is
split across it. It doesn't depend on where (or whether) the tree is
rooted, and depends less on sequencing depth than Faith's PD, because
rare features add little.

## Usage

``` r
bwpd(counts, tree = NULL, theta = 0.5, margin = 1L, cpus = n_cpus())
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
  [`shannon_phylo()`](https://cmmr.github.io/ecodive/reference/shannon_phylo.md)
  and the UniFrac variants other than
  [`weighted_unifrac()`](https://cmmr.github.io/ecodive/reference/weighted_unifrac.md),
  the result depends on where the tree is rooted; an unrooted tree (for
  example from FastTree) should be rooted first, e.g. with
  [`root_midpoint()`](https://cmmr.github.io/ecodive/reference/root_midpoint.md),
  and gets a warning when its root isn't at the midpoint.

- theta:

  How strongly the balance weights count: a single number between 0
  and 1. `0` ignores abundances (the unrooted PD), `1` weights each
  branch by its full balance. Default: `0.5`, among the values McCoy &
  Matsen (2013) found to separate community states best.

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

With \\L_b\\ the length of branch \\b\\, and \\a_b\\ the proportion of
the sample's abundance on one side of it, \$\$\text{BWPD}\_\theta =
\sum\_{b : 0 \< a_b \< 1} L_b \big(2 \min(a_b, 1 -
a_b)\big)^{\theta}.\$\$ A branch with the whole sample on one side
(between the sample's features and the root, or leading only to absent
features) contributes nothing, so the root never matters, and a branch
that splits the sample in half counts fully.

- \\\theta = 0\\: the **unrooted PD** (Pardi & Goldman 2007), the total
  length of the smallest subtree that connects the sample's features,
  ignoring abundances.

- \\\theta = 1\\: the fully balance-weighted PD (guppy `fpd`'s `bwpd`
  column).

- One feature: 0.

scikit-bio's
`phydiv(counts, taxa, tree, rooted = False, weight = theta)` computes
the same; it names the variants \\\text{uPD}\\ (\\\theta = 0\\),
\\\text{uPD}\_w\\ (\\\theta = 1\\) and \\\text{uPD}\_{w\theta}\\.

**Differences from scikit-bio**

- `theta` is scikit-bio's `weight`.

- Always unrooted. scikit-bio's `phydiv()` computes the rooted variant
  when the tree's root has two children and `rooted` is not given.

- A sample with no observations is `NA` (scikit-bio gives 0).

No other package's function has this name.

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

McCoy, C. O., & Matsen, F. A. (2013). Abundance-weighted phylogenetic
diversity measures distinguish microbial community states and are robust
to sampling depth. *PeerJ*, 1, e157.
[doi:10.7717/peerj.157](https://doi.org/10.7717/peerj.157)

Pardi, F., & Goldman, N. (2007). Resource-aware taxon selection for
maximizing phylogenetic diversity. *Systematic Biology*, 56(3), 431-444.
[doi:10.1080/10635150701411279](https://doi.org/10.1080/10635150701411279)

## See also

[`alpha_div()`](https://cmmr.github.io/ecodive/reference/alpha_div.md),
[`faith()`](https://cmmr.github.io/ecodive/reference/faith.md),
[`hill_phylo()`](https://cmmr.github.io/ecodive/reference/hill_phylo.md),
[`vignette('adiv')`](https://cmmr.github.io/ecodive/articles/adiv.md)

Other Phylogenetic metrics:
[`beta_mpd()`](https://cmmr.github.io/ecodive/reference/beta_mpd.md),
[`faith()`](https://cmmr.github.io/ecodive/reference/faith.md),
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
    bwpd(ex_counts, tree = ex_tree)
#>   Saliva     Gums     Nose    Stool 
#> 93.96789 47.27874 69.66633 16.22334 
    
    # The unrooted PD, and fully weighted
    bwpd(ex_counts, tree = ex_tree, theta = 0)
#> Saliva   Gums   Nose  Stool 
#>    180    191    215    202 
    bwpd(ex_counts, tree = ex_tree, theta = 1)
#>    Saliva      Gums      Nose     Stool 
#> 83.478261 18.277652 48.908012  1.443902 
```
