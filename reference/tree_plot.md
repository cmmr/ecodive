# Draw a Phylogenetic or Taxonomic Tree with Values on Its Nodes

Draws a rooted tree, as a phylogram, cladogram, slanted tree,
dendrogram, circular or radial tree, or unrooted, and puts values on its
tips and internal nodes as coloured points: the clade loadings of
[`rpca_phylo()`](https://cmmr.github.io/ecodive/reference/rpca_phylo.md),
the balances of
[`philr()`](https://cmmr.github.io/ecodive/reference/philr.md), any
values you give, or what
[`lefse()`](https://cmmr.github.io/ecodive/reference/lefse.md) reports,
with LEfSe's overlays (its cladogram, in any layout).

## Usage

``` r
tree_plot(
  tree,
  values = NULL,
  type = c("phylogram", "cladogram", "slanted", "dendrogram", "circular", "radial",
    "unrooted"),
  groups = NULL,
  data = NULL,
  axes = 1L,
  labels = NULL,
  node_labels = 5L,
  clade_labels = NULL,
  legend = TRUE,
  col = NULL,
  ...
)
```

## Arguments

- tree:

  What to draw:

  - a `phylo` tree
    ([`read_tree()`](https://cmmr.github.io/ecodive/reference/read_tree.md),
    ape, or the `tree` attribute of a result);

  - an
    [`rpca_phylo()`](https://cmmr.github.io/ecodive/reference/rpca_phylo.md)
    ordination: its tree, with the loadings on axis `axes` as values;

  - a [`philr()`](https://cmmr.github.io/ecodive/reference/philr.md)
    result: its tree, with the mean of each balance as values, or, with
    `groups`, the difference between two groups' means;

  - a [`lefse()`](https://cmmr.github.io/ecodive/reference/lefse.md)
    result run with `taxonomy`: its clade tree, with LEfSe's overlays
    (see **LEfSe overlays**);

  - a taxonomy table, one row per feature and one column per rank
    (highest first), or a character vector of `";"`-separated lineages:
    the tree of its clades (see **Taxonomy tables**).

- values:

  Values to show on the nodes: numeric (a diverging colour scale,
  symmetric about 0, and points sized by the absolute value), or
  categorical (a factor or character vector: one colour per level; or
  logical: `TRUE` highlighted). Named by tip labels and/or internal node
  labels (`tree$node.label`), or unnamed with one value per node in
  node-number order (tips `1:Ntip`, then internal nodes). `NA` shows
  nothing. Or a
  [`lefse()`](https://cmmr.github.io/ecodive/reference/lefse.md) result,
  whose features are matched to the tip and node labels, to draw LEfSe's
  overlays on any tree (see **LEfSe overlays**). Default `NULL`: the
  values of `tree`'s result, or none.

- type:

  The layout:

  - `'phylogram'` (the default): rectangular, root at the left, each
    node at its distance from the root (summed branch lengths);

  - `'cladogram'`: rectangular, branch lengths ignored, all tips aligned
    at the right and each internal node placed by its height (the most
    edges from it down to a tip);

  - `'slanted'`: a phylogram with each branch a straight line from
    parent to child;

  - `'dendrogram'`: a phylogram turned so that the root is at the top
    and the tips at the bottom, as
    [`stats::hclust()`](https://rdrr.io/r/stats/hclust.html) trees are
    drawn;

  - `'circular'`: the phylogram wrapped around a circle, root at the
    centre, the first tip at 12 o'clock and the others clockwise (a fan;
    the default for a
    [`lefse()`](https://cmmr.github.io/ecodive/reference/lefse.md)
    result, LEfSe's cladogram);

  - `'radial'`: the cladogram wrapped around a circle, all tips on the
    outer ring;

  - `'unrooted'`: each clade spread over a share of the full circle in
    proportion to its tips, branches drawn to scale from the root at the
    centre (the equal-angle layout).

  A tree without branch lengths is drawn with aligned tips
  (`'cladogram'` for the rectangular types, `'radial'` for
  `'circular'`), and with branches of length 1 for `'unrooted'`.

- groups, data:

  For a [`philr()`](https://cmmr.github.io/ecodive/reference/philr.md)
  result only: two groups of samples, as the name of a column of `data`
  or one value per sample. The values are then the second group's mean
  balance minus the first's (the first in factor-level, else sorted,
  order).

- axes:

  For an
  [`rpca_phylo()`](https://cmmr.github.io/ecodive/reference/rpca_phylo.md)
  result: which axis's loadings to show. A single number. Default `1`.

- labels:

  How many tip labels to write: `NULL` (the default) writes all of them
  when there are at most 60 tips and none above (none for a
  [`lefse()`](https://cmmr.github.io/ecodive/reference/lefse.md)
  result's clade tree); a number writes that many, those with the
  largest absolute values (highlighted ones first for categorical
  values; the first tips without values); `TRUE` all; `FALSE` none.

- node_labels:

  With numeric values: how many internal nodes to name (their
  `node.label`), those with the largest absolute values. Default `5`.

- clade_labels:

  With categorical values: the depths (edges from the root; for a
  taxonomy tree, the ranks) whose highlighted clades are shaded and
  named. Default: `2:5` for a
  [`lefse()`](https://cmmr.github.io/ecodive/reference/lefse.md)
  result's clade tree (phylum to family when the first rank is the
  kingdom, as LEfSe), else none.

- legend:

  Whether to draw the colour key or legends. Default `TRUE`.

- col:

  Colours: for numeric values, a ramp of two or more colours (default
  `hcl.colors(65, 'Blue-Red 3')`); for categorical values, one colour
  per level, named by level or in level order (default
  [`grDevices::hcl.colors()`](https://rdrr.io/r/grDevices/palettes.html)'
  "Dark 3", as ecodive's other plots).

- ...:

  Passed on to
  [`graphics::plot.default()`](https://rdrr.io/r/graphics/plot.default.html),
  such as `main` or `sub`.

## Value

Invisibly, a data frame with one row per node in node-number order (tips
`1:Ntip`, then internal nodes), so that you can add to the plot: `node`,
`label` (the tip or node label), `parent` (`NA` at the root), `is_tip`,
`x` and `y` (where the node is drawn, in the plot's coordinates),
`value` (the value shown), `shaded` (whether its clade is shaded), and,
for the `'circular'`, `'radial'` and `'unrooted'` types, `theta` (the
angle, in radians clockwise from 12 o'clock: of the node, or of the
direction of its branch for `'unrooted'`) and `r` (the distance from the
root, 1 at the farthest node).

## Details

**The layouts.** Tips are spaced evenly in the order a depth-first walk
from the root meets them, taking each node's children in the order of
the rows of `tree$edge` (ape's "cladewise" order, as
[`read_tree()`](https://cmmr.github.io/ecodive/reference/read_tree.md)
writes it): the first tip at the top (`'phylogram'`, `'cladogram'`,
`'slanted'`), at the left (`'dendrogram'`), or at 12 o'clock (the
others, clockwise). Each internal node sits midway between its first and
last child. Along the other axis a node sits at its distance from the
root (the sum of the branch lengths, plus `tree$root.edge`), or, for
`'cladogram'` and `'radial'`, at the root's height minus its own. The
circular types divide that distance by the largest, and map the tips'
order onto the circle, so an internal node is again midway between its
first and last child; their branches are radial segments joined by arcs.
In the `'unrooted'` layout each clade owns the share of the circle that
its tips would have on a circular tree, and its branch points to the
middle of that share. The phylogram and cladogram are the same as ape's
`plot.phylo()` draws (with `use.edge.length = FALSE, node.depth = 2` for
the cladogram), though this is not ape's code.

**Values.** Numeric values are drawn as points filled on a diverging
scale symmetric about 0, sized by the square root of their absolute
value, with a colour key. Categorical values are drawn as points in one
colour per level, with a legend; an edge whose two ends share a level is
drawn again in its colour.

**PhILR balances.** Each internal node of a
[`philr()`](https://cmmr.github.io/ecodive/reference/philr.md) tree is
one balance: the log-ratio of the parts in its first child clade to
those in its second. With two `groups`, a positive value means that the
first child clade is relatively more abundant, against the second, in
the second group than in the first.

**Taxonomy tables.** ecodive doesn't parse taxonomy: give the table you
have (phyloseq's `tax_table()`, rbiom's taxonomy, or any matrix or data
frame with one column per rank), or lineage strings, which are split on
`";"` (each name trimmed of spaces, prefixes such as `"g__"` kept). A
clade is a lineage prefix, the names from the first rank to one rank, so
the same name under two parents is two clades; a lineage stops at its
first missing name (`NA` or `""`). Clades are labelled with their names
joined by `"|"` (`"Bacteria|Firmicutes|Clostridia"`), their children
sorted by name, every branch of length 1, so each rank is one ring of a
circular tree.

**LEfSe overlays.** A
[`lefse()`](https://cmmr.github.io/ecodive/reference/lefse.md) result,
as `tree` (run with `taxonomy`: its clade tree) or as `values` (on any
tree whose tip or node labels are its features, such as the phylogenetic
tree of its OTUs), is drawn as LEfSe's `lefse_plot_cladogram.py` draws
it (Segata et al. 2011): each of its features a point sized by its
largest class mean (`log_max_mean`, linearly, as LEfSe), filled with the
colour of the class it is enriched in when it is reported (`reject`) and
white otherwise; an edge whose ends are reported for the same class
drawn in its colour; reported clades at the depths in `clade_labels`
shaded past the tree, the shallower ones farther, each labelled in its
own band: the shallowest labelled depth with its name, the deeper ones
with a code (`a` to `z`, then `a0` to `z9`, then `0`, `1`, ...) listed
on the right; and a legend of the classes. The shading is a wedge in the
circular types, a band across the rectangular ones (below a dendrogram),
and, unrooted, a wedge from the clade's parent over the clade's share of
the circle. LEfSe's own figure is `type = 'circular'` on a clade tree
(each rank one ring, as all branches have length 1). Differences from
LEfSe's script: branches are radial segments and arcs at every rank
(LEfSe joins the outermost ranks by straight lines), tips are spaced
evenly with no extra gaps between clades (LEfSe's `clade_sep`), clades
not reported are white rather than yellow, a clade whose lineage stops
early ends there (LEfSe extends it to the outer ring; `type = 'radial'`
aligns its tip with the others), and the colours are ecodive's palette,
the same as [`plot()`](https://rdrr.io/r/graphics/plot.default.html)'s
bar chart.

## References

Segata, N., Izard, J., Waldron, L., Gevers, D., Miropolsky, L., Garrett,
W. S., & Huttenhower, C. (2011). Metagenomic biomarker discovery and
explanation. *Genome Biology*, 12, R60.
[doi:10.1186/gb-2011-12-6-r60](https://doi.org/10.1186/gb-2011-12-6-r60)

Silverman, J. D., Washburne, A. D., Mukherjee, S., & David, L. A.
(2017). A phylogenetic transform enhances analysis of compositional
microbiota data. *eLife*, 6, e21887.
[doi:10.7554/eLife.21887](https://doi.org/10.7554/eLife.21887)

Martino, C., McDonald, D., Cantrell, K., et al. (2022). Compositionally
aware phylogenetic beta-diversity measures better resolve microbiomes
associated with phenotype. *mSystems*, 7, e00050-22.
[doi:10.1128/msystems.00050-22](https://doi.org/10.1128/msystems.00050-22)

Felsenstein, J. (2004). *Inferring Phylogenies*. Sinauer.

## See also

[`read_tree()`](https://cmmr.github.io/ecodive/reference/read_tree.md),
[`rpca_phylo()`](https://cmmr.github.io/ecodive/reference/rpca_phylo.md),
[`philr()`](https://cmmr.github.io/ecodive/reference/philr.md),
[`lefse()`](https://cmmr.github.io/ecodive/reference/lefse.md).

## Examples

``` r
    # A tree in each layout.
    tree_plot(ex_tree)

    tree_plot(ex_tree, type = 'cladogram')

    tree_plot(ex_tree, type = 'circular')

    tree_plot(ex_tree, type = 'unrooted')


    # Clade loadings of phylogenetic robust Aitchison PCA.
    ord <- rpca_phylo(ex_counts, ex_tree, cpus = 1)
    tree_plot(ord)


    # Values of your own, by tip label; the layout is returned.
    lay <- tree_plot(ex_tree, values = c(Bacteroides = 2, Haemophilus = -1))

    lay
#>    node             label parent is_tip  x   y value shaded
#> 1     1       Haemophilus      8   TRUE 46 6.0    -1  FALSE
#> 2     2       Bacteroides      8   TRUE 70 5.0     2  FALSE
#> 3     3     Streptococcus     10   TRUE 41 4.0    NA  FALSE
#> 4     4    Staphylococcus     10   TRUE 34 3.0    NA  FALSE
#> 5     5   Corynebacterium     11   TRUE 47 2.0    NA  FALSE
#> 6     6 Propionibacterium     11   TRUE 36 1.0    NA  FALSE
#> 7     7                       NA  FALSE  0 4.0    NA  FALSE
#> 8     8                        7  FALSE  2 5.5    NA  FALSE
#> 9     9                        7  FALSE 11 2.5    NA  FALSE
#> 10   10                        9  FALSE 23 3.5    NA  FALSE
#> 11   11                        9  FALSE 23 1.5    NA  FALSE

    # A taxonomy table.
    tax <- data.frame(
      Phylum = c('Firmicutes', 'Firmicutes', 'Firmicutes', 'Bacteroidetes'),
      Class  = c('Clostridia', 'Clostridia', 'Bacilli', 'Bacteroidia'),
      Genus  = c('Blautia', 'Roseburia', 'Lactobacillus', 'Bacteroides') )
    tree_plot(tax, type = 'radial')


    # LEfSe's overlays on a phylogenetic tree of the features.
    set.seed(1)
    x <- matrix(rpois(30 * 6, 50), 30, 6, dimnames = list(NULL, ex_tree$tip.label))
    x[16:30, 1:2] <- x[16:30, 1:2] * 4
    res <- lefse(x, rep(c('a', 'b'), each = 15), n_boots = 5, cpus = 1)
    tree_plot(ex_tree, values = res, type = 'slanted')

```
