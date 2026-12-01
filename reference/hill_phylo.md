# Phylogenetic Hill Numbers

Phylogenetic diversity of order \\q\\ (Chao, Chiu & Jost 2010): the
total branch length of a sample, with each branch counted by how much of
the sample's abundance lies below it. Order 0 is Faith's PD; higher
orders discount branches that lead only to rare features.

## Usage

``` r
hill_phylo(counts, tree = NULL, q = 2, margin = 1L, cpus = n_cpus())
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
  `hill_phylo()`,
  [`shannon_phylo()`](https://cmmr.github.io/ecodive/reference/shannon_phylo.md)
  and the UniFrac variants other than
  [`weighted_unifrac()`](https://cmmr.github.io/ecodive/reference/weighted_unifrac.md),
  the result depends on where the tree is rooted; an unrooted tree (for
  example from FastTree) should be rooted first, e.g. with
  [`root_midpoint()`](https://cmmr.github.io/ecodive/reference/root_midpoint.md),
  and gets a warning when its root isn't at the midpoint.

- q:

  The order: a single number of at least 0, where `Inf` is allowed. `0`
  gives [`faith()`](https://cmmr.github.io/ecodive/reference/faith.md),
  `1` a transform of
  [`shannon_phylo()`](https://cmmr.github.io/ecodive/reference/shannon_phylo.md),
  and `2` a transform of Rao's quadratic entropy
  ([`weighted_mpd()`](https://cmmr.github.io/ecodive/reference/mpd.md)).
  Default: `2`, as
  [`hill()`](https://cmmr.github.io/ecodive/reference/hill.md).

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

For one sample, let \\L_b\\ be the length of branch \\b\\ (the edge
above a node of the tree), and \\a_b\\ the proportion of the sample's
abundance found in the tips below it. Over the branches \\B\\ with \\a_b
\> 0\\ (the branches from the sample's features up to the root, Faith's
set), the **mean base change** is \$\$\bar{T} = \sum\_{b \in B} L_b
a_b,\$\$ the abundance-weighted mean distance from a feature to the
root, and the phylogenetic Hill number of order \\q\\ is
\$\${}^qPD(\bar{T}) = \bar{T} \cdot {}^q\bar{D}(\bar{T}), \quad
{}^q\bar{D}(\bar{T}) = \left(\sum\_{b \in B} \frac{L_b}{\bar{T}}
a_b^q\right)^{1/(1-q)},\$\$ with the limits \\{}^1\bar{D} = \exp(H_p /
\bar{T})\\, where \\H_p\\ is Allen's phylogenetic entropy
([`shannon_phylo()`](https://cmmr.github.io/ecodive/reference/shannon_phylo.md)),
and \\{}^\infty\bar{D} = 1 / \max a_b\\ (over branches of positive
length).

\\{}^q\bar{D}\\ is the **effective number of lineages**: the number of
equally abundant, equally long lineages, each of length \\\bar{T}\\,
that would have the same diversity. `hill_phylo()` returns \\{}^qPD\\,
in branch-length units; divide it by \\\bar{T}\\ for \\{}^q\bar{D}\\,
with \\\bar{T} = \sum_j p_j h_j\\ (\\p_j\\ the features' proportions,
\\h_j\\ their distances to the root, as from
`ape::node.depth.edgelength(tree)[1:Ntip]`).

Special values:

- \\q = 0\\: \\\sum\_{b \in B} L_b\\, exactly
  [`faith()`](https://cmmr.github.io/ecodive/reference/faith.md).

- \\q = 1\\: \\\bar{T} \exp(H_p / \bar{T})\\.

- \\q = 2\\: \\\bar{T}^2 / (\bar{T} - Q/2)\\, where \\Q\\ is Rao's
  quadratic entropy over patristic distances,
  [`weighted_mpd()`](https://cmmr.github.io/ecodive/reference/mpd.md):
  since \\\sum_b L_b a_b^2 = \bar{T} - Q/2\\.

- One feature: its distance to the root.

- A star tree whose branches all have length \\L\\: \\L\\ times
  [`hill()`](https://cmmr.github.io/ecodive/reference/hill.md).

Values decrease as \\q\\ grows. A sample whose features all sit at the
root (\\\bar{T} = 0\\) is `NA` for \\q \> 0\\.

**The root and the time scale**

\\\bar{T}\\ and the branch proportions are measured from the root, as
for [`faith()`](https://cmmr.github.io/ecodive/reference/faith.md), so
the values depend on where the tree is rooted. Root an unrooted tree
(for example from FastTree) first, e.g. with
[`root_midpoint()`](https://cmmr.github.io/ecodive/reference/root_midpoint.md);
[`bwpd()`](https://cmmr.github.io/ecodive/reference/bwpd.md) doesn't
depend on the root.

On an ultrametric tree, \\\bar{T}\\ is the root's age, the same for
every sample. On other trees (most microbiome trees) each sample has its
own \\\bar{T}\\, as Chao, Chiu & Jost (2010) propose, which keeps \\q =
0\\ equal to Faith's PD. iNEXT.3D instead uses one reference time for
every sample (`PDreftime`, by default the age of the root), and
lengthens a sample's root path until its deepest feature reaches it, so
the two agree on ultrametric trees, and otherwise for the samples that
hold a feature as deep as the reference time.

**Other packages**

- entropart's `ChaoPD(Ps, q, PhyloTree, Normalize = FALSE)` is
  \\{}^qPD\\, and its default `Normalize = TRUE` is \\{}^q\bar{D}\\.

- iNEXT.3D's
  `ObsAsy3D(diversity = "PD", method = "Observed", PDtype = "PD")` is
  \\{}^qPD\\ on an ultrametric tree (see above for other trees), and
  `PDtype = "meanPD"` is \\{}^qPD\\ divided by its reference time.

- hilldiv's `hill_div(count, qvalue, tree)` (ultrametric trees only) is
  \\{}^q\bar{D}\\, \\{}^qPD / T\\. Its \\q = 1\\ differs from the limit
  by about \\3 \times 10^{-6}\\ (relative).

None of these function names is the same as ecodive's.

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

Chao, A., Chiu, C.-H., & Jost, L. (2010). Phylogenetic diversity
measures based on Hill numbers. *Philosophical Transactions of the Royal
Society B*, 365(1558), 3599-3609.
[doi:10.1098/rstb.2010.0272](https://doi.org/10.1098/rstb.2010.0272)

Chao, A., Chiu, C.-H., & Jost, L. (2014). Unifying species diversity,
phylogenetic diversity, functional diversity, and related similarity and
differentiation measures through Hill numbers. *Annual Review of
Ecology, Evolution, and Systematics*, 45, 297-324.
[doi:10.1146/annurev-ecolsys-120213-091540](https://doi.org/10.1146/annurev-ecolsys-120213-091540)

Alberdi, A., & Gilbert, M. T. P. (2019). A guide to the application of
Hill numbers to DNA-based diversity analyses. *Molecular Ecology
Resources*, 19(4), 804-817.
[doi:10.1111/1755-0998.13014](https://doi.org/10.1111/1755-0998.13014)

## See also

[`alpha_div()`](https://cmmr.github.io/ecodive/reference/alpha_div.md),
[`hill()`](https://cmmr.github.io/ecodive/reference/hill.md),
[`shannon_phylo()`](https://cmmr.github.io/ecodive/reference/shannon_phylo.md),
[`bwpd()`](https://cmmr.github.io/ecodive/reference/bwpd.md),
[`root_midpoint()`](https://cmmr.github.io/ecodive/reference/root_midpoint.md),
[`vignette('adiv')`](https://cmmr.github.io/ecodive/articles/adiv.md)

Other Phylogenetic metrics:
[`beta_mpd()`](https://cmmr.github.io/ecodive/reference/beta_mpd.md),
[`bwpd()`](https://cmmr.github.io/ecodive/reference/bwpd.md),
[`faith()`](https://cmmr.github.io/ecodive/reference/faith.md),
[`generalized_unifrac()`](https://cmmr.github.io/ecodive/reference/generalized_unifrac.md),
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
    hill_phylo(ex_counts, tree = ex_tree)
#>   Saliva     Gums     Nose    Stool 
#> 88.63688 51.89604 66.36021 70.54370 
    
    # Order 0 is Faith's PD
    hill_phylo(ex_counts, tree = ex_tree, q = 0)
#> Saliva   Gums   Nose  Stool 
#>    180    191    215    202 
    faith(ex_counts, tree = ex_tree)
#> Saliva   Gums   Nose  Stool 
#>    180    191    215    202 
    
    # A profile over orders
    sapply(c(0, 1, 2, Inf), function (q) hill_phylo(ex_counts, ex_tree, q = q))
#>        [,1]     [,2]     [,3]     [,4]
#> Saliva  180 92.19660 88.63688 82.95604
#> Gums    191 61.80476 51.89604 46.37107
#> Nose    215 78.19463 66.36021 41.31082
#> Stool   202 71.94761 70.54370 70.16013
```
