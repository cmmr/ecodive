# Plot shared features

Draws a
[`shared_features()`](https://cmmr.github.io/ecodive/reference/shared_features.md)
result as a Venn diagram or an UpSet plot: the number of features in
each exclusive combination of groups.

## Usage

``` r
# S3 method for class 'ecodive_shared_features'
plot(
  x,
  type = c("auto", "venn", "upset"),
  weighted = FALSE,
  n_intersections = 40L,
  order_by = c("size", "degree"),
  col = NULL,
  ...
)
```

## Arguments

- x:

  A
  [`shared_features()`](https://cmmr.github.io/ecodive/reference/shared_features.md)
  result.

- type:

  What to draw:

  - `"auto"` (the default): a Venn diagram for 2 or 3 groups, an UpSet
    plot for 4 or more.

  - `"venn"`: a Venn diagram, for 2 to 5 groups: circles for 2 and 3,
    ellipses for 4 and 5. Each region shows its number of features, with
    its share of all the features in any group below (for 5 groups, the
    number only). The regions are all drawn about the same size,
    whatever their counts: the diagram is not to scale. The features in
    no group are counted in the corner.

  - `"upset"`: an UpSet plot (Lex et al. 2014), for any number of
    groups. A bar for each intersection (its number of features above
    it), and below it a matrix with a row per group, a dark dot where
    the intersection includes the group, joined by a line; to the left,
    each group's number of features. Groups are in their order in `x`.

- weighted:

  `TRUE` to weight the intersections by abundance (as MicEco's
  `weight`): a Venn region's percentage, and an UpSet bar's height, are
  then its `share_abundance`, the share of the features' mean relative
  abundance. Default: `FALSE`, shares of the number of features.

- n_intersections:

  For `type = "upset"`: the most intersections to draw, the largest
  first. Default: `40`, as UpSetR's `nintersects`.

- order_by:

  For `type = "upset"`: the order of the bars. `"size"` (the default, as
  UpSetR's `order.by = "freq"` and ComplexUpset's `"cardinality"`):
  largest first, ties by degree; `"degree"` (as UpSetPlot's default):
  intersections of fewer groups first, then the largest. Remaining ties
  go by the groups' order.

- col:

  The groups' colours, one per group: the Venn diagram's shapes, or the
  UpSet plot's set-size bars. Default: `NULL`,
  [`grDevices::hcl.colors()`](https://rdrr.io/r/grDevices/palettes.html)'s
  `"Dark 3"` palette for the Venn diagram and dark grey for the UpSet
  plot.

- ...:

  Passed on to
  [`graphics::plot.default()`](https://rdrr.io/r/graphics/plot.default.html),
  such as `main`, `sub` or `cex`.

## Value

`x`, invisibly.

## See also

[`shared_features()`](https://cmmr.github.io/ecodive/reference/shared_features.md)

## Examples

``` r
    groups <- c('oral', 'oral', 'skin', 'gut')
    res <- shared_features(ex_counts, groups)
    plot(res)

    plot(res, weighted = TRUE)

    plot(res, 'upset')

```
