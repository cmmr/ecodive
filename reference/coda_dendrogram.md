# CoDa-Dendrogram

Draws the balances of a sequential binary partition of the features as a
dendrogram (Egozcue & Pawlowsky-Glahn 2005; Pawlowsky-Glahn & Egozcue
2011). For each balance it shows where the partition splits the
features, the balance's mean, its variance, and optionally box plots of
its distribution, for all samples or for several groups at once.

## Usage

``` r
coda_dendrogram(
  counts,
  basis = NULL,
  tree = NULL,
  groups = NULL,
  data = NULL,
  margin = 1L,
  pseudocount = NULL,
  limits = NULL,
  type = c("boxplot", "mean"),
  horiz = TRUE,
  labels = TRUE,
  legend = "topright",
  col = NULL,
  cpus = n_cpus(),
  ...
)
```

## Arguments

- counts:

  A count table (samples \\\times\\ features, see `margin`), or
  proportions, or an object of one of the types in **Input Types**.
  Counts, proportions and the output of
  [`replace_zeros()`](https://cmmr.github.io/ecodive/reference/replace_zeros.md)
  are all accepted.

- basis:

  The partition, as a sequential binary partition: a \\(D - 1) \times
  D\\ matrix of `1`, `-1` and `0`, one row per balance (`1` for the
  numerator's features, `-1` for the denominator's), as
  [`ilr()`](https://cmmr.github.io/ecodive/reference/ilr.md) takes it.
  Columns are matched to the features by name when both have names. The
  rows may come in any order, but they must nest: one row splits every
  feature, and each group of two or more features is split by exactly
  one other row. Row names name the balances. An orthonormal basis that
  is not an SBP has no tree, and is an error. Give `basis` or `tree`,
  not both.

- tree:

  The partition, as a `phylo` object whose tips include every feature:
  each internal node is one balance, its first child (in `tree$edge`)
  the numerator, as in
  [`philr()`](https://cmmr.github.io/ecodive/reference/philr.md). The
  tree is pruned to the features and resolved as
  [`philr()`](https://cmmr.github.io/ecodive/reference/philr.md) does it
  (see **The tree** there). `NULL` (the default) uses the tree inside
  `counts` (a phyloseq, rbiom or TreeSummarizedExperiment object, or
  `attr(counts, 'tree')`) when it has one; `FALSE`, or `NULL` with no
  tree to be found, clusters the features instead (see **The
  partition**).

- groups:

  The samples' groups, overlaid in one colour each: the name of a column
  of `data`, or a vector with one value per sample (matched to the
  samples by name when both are named). Default `NULL`: all samples
  together.

- data:

  A data frame of sample metadata, with one row per sample (matched by
  row name, else in order), when `groups` names one of its columns.

- margin:

  The margin containing samples. `1` if samples are rows, `2` if samples
  are columns. Ignored when `counts` is a special object class (e.g.
  `phyloseq`). Default: `1`

- pseudocount:

  Added to every value before taking logs. `NULL` (the default) adds
  nothing when `counts` has no zeros, and otherwise uses half the
  smallest non-zero value, with a warning. See **Pseudocount**.

- limits:

  The interval \\(-u, u)\\ that every balance's axis stands for, as
  `c(-u, u)`. Default `NULL`: \\u\\ is the largest absolute 5% or 95%
  quantile of any balance (in any group), rounded up to a round number
  by [`pretty()`](https://rdrr.io/r/base/pretty.html). Means and
  quantiles beyond the limits are drawn at the axis' end, with an open
  circle.

- type:

  `"boxplot"` (the default) draws, on each balance's axis, a box from
  the first to the third quartile, whiskers to the 5% and 95% quantiles,
  and a tick at the median. `"mean"` draws the partition, means and
  variances only.

- horiz:

  `TRUE` (the default) draws the paper's orientation: the features as
  rows, labelled on the left, the balances' axes vertical and their
  variances horizontal, growing to the right. `FALSE` draws
  compositions' orientation: the features along the bottom (the
  numerator side on the right), the axes horizontal and the variances
  vertical, growing upwards.

- labels:

  Whether to label the features: `TRUE` (the default), `FALSE`, or a
  number, to label only the first that many (from the numerator end).

- legend:

  Where to put the legend of the groups: one of `"topright"` (the
  default), `"topleft"`, `"bottomright"`, ... (as
  [`graphics::legend()`](https://rdrr.io/r/graphics/legend.html) takes
  them), or `NULL` for none.

- col:

  The colours: one per group, in the order of the groups' levels (or
  named by level), else one for everything. Default `NULL`: the palette
  of ecodive's other plots for groups, and the foreground colour
  without.

- cpus:

  How many parallel processing threads should be used. The default,
  [`n_cpus()`](https://cmmr.github.io/ecodive/reference/n_cpus.md), is
  the CPU cores this R process may use, within any limits set on it.
  Results are the same for any `cpus`.

- ...:

  Passed to
  [`graphics::plot.default()`](https://rdrr.io/r/graphics/plot.default.html):
  `main`, `sub`, `xlab`, `ylab`, `cex`, ...

## Value

Invisibly, a `data.frame` with one row per balance (in preorder, the
root first) and group (in level order), with columns

- `balance`: the balance's name (see **The partition**);

- `numerator`, `denominator`: its two groups of features, joined by
  `", "`;

- `group`: the group (`NA` without `groups`);

- `n`: the group's number of samples;

- `mean`, `var`: the balance's mean and variance (divisor \\n - 1\\;
  `NA` for a group of one sample);

- `var_prop`: `var` as a share of the group's total variance, the sum of
  `var` over the balances;

- `q05`, `q25`, `q50`, `q75`, `q95`: the balance's 5%, 25%, 50%, 75% and
  95% quantiles
  ([`stats::quantile()`](https://rdrr.io/r/stats/quantile.html)'s type
  7);

- `x`, `y`: where the group's mean is drawn, in the plot's coordinates.

Attributes: `sbp`, the partition used (one row per balance, in the
table's order, one column per feature); `limits`, the axes' \\(-u, u)\\;
`layout_group`, the group that placed the axes (`NA` without groups);
and `pseudocount`, the pseudocount used (`0` for none).

## Details

The plot is drawn at once, and a table of the balances is returned
invisibly.

A sequential binary partition (SBP) splits the \\D\\ features into two
groups, then splits each group in two, until every feature is on its
own: \\D - 1\\ splits. Each split gives one **balance**, an ilr
coordinate: for a numerator group \\G\_+\\ of \\r\\ features and a
denominator group \\G\_-\\ of \\s\\, \$\$b = \sqrt{\frac{r s}{r + s}}
\log \frac{(\prod\_{j \in G\_+} x_j)^{1/r}}{(\prod\_{k \in G\_-}
x_k)^{1/s}},\$\$ as computed by
[`ilr()`](https://cmmr.github.io/ecodive/reference/ilr.md) with
`basis = sbp` and by
[`balance()`](https://cmmr.github.io/ecodive/reference/balance.md).
Because the balances are coordinates in an orthonormal basis, **their
variances add up to the total variance** of the composition (the sum of
the variances of its clr values, or of all its log-ratio variances
divided by \\D\\).

The CoDa-dendrogram (Pawlowsky-Glahn & Egozcue 2011, section 5) shows,
with `horiz = TRUE`:

1.  **The partition**, as the links of a dendrogram. Each balance has a
    vertical **axis**, as long as it takes to join its two groups (its
    length means nothing). Every axis stands for the same interval
    \\(-u, u)\\ (`limits`), \\+u\\ at the numerator's end (the top), so
    marks on different axes can be compared by their place along them.

2.  **The mean** of each balance, where the axis meets the thick line
    leaving it.

3.  **The variance** of each balance, as the length of that thick line,
    which runs right to the axis of the balance above it (or, for the
    first balance, to the edge of the plot). The thick lines along any
    path from a feature to the right edge add up to at most the total
    variance, shown on the variance axis; a long line is a balance that
    explains much of the variance.

4.  Optionally (`type = "boxplot"`), **box plots** of each balance, on
    its axis, in the axis' \\(-u, u)\\ scale.

Features join their balance's axis by thin grey lines, which have no
meaning. With `horiz = FALSE`, the same plot is turned a quarter turn,
as compositions draws it: features along the bottom, the first balance
at the top, variances measured upwards.

## Groups

With `groups`, each group's means, variances and box plots are drawn in
its colour on the same axes, as Pawlowsky-Glahn & Egozcue (2011, Figure

1.  overlay two groups. The axes are placed by **the group with the
    largest total variance** (the paper plots "the most variable sample
    first"), so its thick lines join the axes; the other groups' means
    sit on the same axes, and their thick lines may stop short of the
    axis above or run past it. Box plots of the groups stand side by
    side on each axis, in level order. A group of one sample has a mean
    but no variance or box plot (with a warning).

To read it: a balance whose groups' means lie well apart while their
variances are similar may discriminate between the groups (check it with
a test, e.g.
[`alpha_ttest()`](https://cmmr.github.io/ecodive/reference/alpha_wilcoxon.md)
on the
[`balance()`](https://cmmr.github.io/ecodive/reference/balance.md));
means that coincide carry no information about the groups, even where
the variances differ (Pawlowsky-Glahn & Egozcue 2011, section 5).

## The partition

The partition comes from, in order:

- `basis`, an SBP given as a matrix. Its balances keep its row names,
  else they are named `b1`, `b2`, ... by their row.

- `tree`, or the tree inside `counts`: each internal node is a balance,
  named by the node labels when every node has a distinct one, as
  [`philr()`](https://cmmr.github.io/ecodive/reference/philr.md) names
  its coordinates (so the balances are
  [`philr()`](https://cmmr.github.io/ecodive/reference/philr.md)'s
  coordinates with uniform weights), else `n1`, `n2`, ... in the order
  of [`philr()`](https://cmmr.github.io/ecodive/reference/philr.md)'s
  columns.
  [`philr()`](https://cmmr.github.io/ecodive/reference/philr.md)'s
  weighted coordinates are not balances and are not drawn.

- Otherwise, **clustering**: Ward's method
  ([`stats::hclust()`](https://rdrr.io/r/stats/hclust.html)'s
  `"ward.D2"`) on the features' distances \\\sqrt{\tau\_{ij}}\\, the
  square roots of their log-ratio variances
  ([`vlr()`](https://cmmr.github.io/ecodive/reference/vlr.md), with the
  same pseudocount), which are Euclidean distances between the features'
  sample-centred log values. Each merge is a balance, its second branch
  (`merge[, 2]`) the numerator, as compositions'
  `CoDaDendrogram(mergetree =)` reads a merge, named `b1`, `b2`, ... in
  preorder. This is ecodive's choice: Pawlowsky-Glahn & Egozcue (2011,
  section 6) suggest choosing a partition with the help of the variation
  array
  ([`variation_array()`](https://cmmr.github.io/ecodive/reference/variation_array.md))
  and the biplot, and compositions' example clusters the features' clr
  values with Ward's method. A partition chosen with knowledge of the
  features (e.g. a phylogeny) is usually easier to interpret.

The features are drawn in the partition's preorder, numerator first, so
that each balance's numerator lies above (with `horiz = FALSE`, to the
right of) its denominator.

**Other packages**: compositions' `CoDaDendrogram()` draws the same plot
in the orientation of `horiz = FALSE`, with axes of \\(-4, 4)\\ by
default (`limits = c(-4, 4)` here); its name is spelled differently, so
neither function masks the other.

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

## Pseudocount

Logs of zero are undefined, so zeros need replacing first. The
pseudocount is added to every value (not only to zeros), as in
`normalize(norm = 'clr')`. With `pseudocount = NULL` (the default), no
pseudocount is used when `counts` has no zeros; otherwise half the
smallest non-zero value is, with a warning. To avoid a pseudocount,
replace the zeros first with
[`replace_zeros()`](https://cmmr.github.io/ecodive/reference/replace_zeros.md):
its result has none.

The choice of pseudocount is not neutral: it can distort the results,
especially for sparse tables. See
[`aitchison()`](https://cmmr.github.io/ecodive/reference/aitchison.md)
for references.

## References

Egozcue, J. J., & Pawlowsky-Glahn, V. (2005). Groups of parts and their
balances in compositional data analysis. *Mathematical Geology*, 37,
795–828.
[doi:10.1007/s11004-005-7381-9](https://doi.org/10.1007/s11004-005-7381-9)

Pawlowsky-Glahn, V., & Egozcue, J. J. (2011). Exploring compositional
data with the CoDa-dendrogram. *Austrian Journal of Statistics*, 40,
103–113.
[doi:10.17713/ajs.v40i1&2.202](https://doi.org/10.17713/ajs.v40i1%262.202)

Egozcue, J. J., Pawlowsky-Glahn, V., Mateu-Figueras, G., &
Barceló-Vidal, C. (2003). Isometric logratio transformations for
compositional data analysis. *Mathematical Geology*, 35, 279–300.
[doi:10.1023/A:1023818214614](https://doi.org/10.1023/A%3A1023818214614)

Morton, J. T., Sanders, J., Quinn, R. A., et al. (2017). Balance trees
reveal microbial niche differentiation. *mSystems*, 2, e00162-16.
[doi:10.1128/mSystems.00162-16](https://doi.org/10.1128/mSystems.00162-16)

## See also

[`ilr()`](https://cmmr.github.io/ecodive/reference/ilr.md) and
[`balance()`](https://cmmr.github.io/ecodive/reference/balance.md) for
the balances;
[`philr()`](https://cmmr.github.io/ecodive/reference/philr.md) for a
tree's;
[`variation_array()`](https://cmmr.github.io/ecodive/reference/variation_array.md)
for choosing a partition;
[`tree_plot()`](https://cmmr.github.io/ecodive/reference/tree_plot.md)
to draw values on a tree.

## Examples

``` r
    # Six genera, partitioned by Ward clustering
    x <- ex_counts[, 1:6]
    coda_dendrogram(x, pseudocount = 1)


    # A partition of your own, and two groups of samples
    sbp <- rbind(
      all     = c( 1,  1,  1, -1, -1, -1),
      left    = c( 1, -1, -1,  0,  0,  0),
      left_2  = c( 0,  1, -1,  0,  0,  0),
      right   = c( 0,  0,  0,  1, -1, -1),
      right_2 = c( 0,  0,  0,  0,  1, -1) )
    grp <- rep(c('A', 'B'), length.out = nrow(x))
    coda_dendrogram(x, sbp, groups = grp, pseudocount = 1)


    # Turned, as compositions draws it; the table of balances
    res <- coda_dendrogram(x, sbp, horiz = FALSE, type = 'mean', pseudocount = 1)

    res[, c('balance', 'mean', 'var', 'var_prop')]
#>   balance      mean        var   var_prop
#> 1     all 0.7645421  1.9903986 0.05670107
#> 2    left 1.4359932 11.3832344 0.32427755
#> 3  left_2 0.5864817  9.9929854 0.28467312
#> 4   right 0.9354100 11.5761287 0.32977258
#> 5 right_2 0.0108486  0.1606218 0.00457568
```
