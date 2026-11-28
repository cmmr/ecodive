# Plot core features

Draws a
[`core_features()`](https://cmmr.github.io/ecodive/reference/core_features.md)
result: how prevalence changes with the detection limit (microbiome's
`plot_core()` heatmap), the prevalence of the core features in each
group, the size of the core over a grid of thresholds
(q2-feature-table's figure), or each sample's core abundance.

## Usage

``` r
# S3 method for class 'ecodive_core_features'
plot(x, type = NULL, group = NULL, n_features = 30L, ...)
```

## Arguments

- x:

  A
  [`core_features()`](https://cmmr.github.io/ecodive/reference/core_features.md)
  result.

- type:

  What to draw:

  - `"detection"` (the default without `groups`): a heatmap of the
    prevalence of the `n_features` features with the largest sum of
    prevalences over `detections` (microbiome's order), most prevalent
    at the top, at each detection limit (columns). The column at
    `detection` is outlined, and core features' names are bold.

  - `"groups"` (the default with `groups`): a heatmap of features
    \\\times\\ groups, coloured by prevalence at `detection`, with a dot
    on each group's core features; rows are the features that are core
    in any group (up to `n_features`, by their largest prevalence).

  - `"size"`: the number of core features against the prevalence
    threshold (`prevalences`), one line for each of up to 5 detection
    limits (always including `detection`); with `groups`, one line per
    group at `detection`.

  - `"abundance"`: each sample's core abundance, one strip per group.

- group:

  For `type = "detection"` with `groups`: which group to draw (a name or
  position). Default: the first.

- n_features:

  The most features to draw in the heatmaps. Default `30`.

- ...:

  Passed on to
  [`graphics::image()`](https://rdrr.io/r/graphics/image.html)
  (heatmaps) or
  [`graphics::plot()`](https://rdrr.io/r/graphics/plot.default.html),
  such as `main` or `sub`.

## Value

`x`, invisibly.

## See also

[`core_features()`](https://cmmr.github.io/ecodive/reference/core_features.md)

## Examples

``` r
    res <- core_features(ex_counts)
    plot(res)

    plot(res, 'size')


    groups <- rep(c('A', 'B'), length.out = nrow(ex_counts))
    res <- core_features(ex_counts, groups)
    plot(res)

    plot(res, 'detection', group = 'B')

    plot(res, 'abundance')

```
