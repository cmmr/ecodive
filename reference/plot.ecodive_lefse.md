# Plot a LEfSe result

LEfSe's bar chart of LDA scores: one horizontal bar per reported feature
(`reject`), its length the feature's LDA score, coloured by the class it
is enriched in.

## Usage

``` r
# S3 method for class 'ecodive_lefse'
plot(
  x,
  type = c("bar", "phylogram", "cladogram", "slanted", "dendrogram", "circular",
    "radial", "unrooted"),
  n_features = Inf,
  ...
)
```

## Arguments

- x:

  The result of
  [`lefse()`](https://cmmr.github.io/ecodive/reference/lefse.md).

- type:

  `'bar'` (the default) for the bar chart of LDA scores, or any of
  [`tree_plot()`](https://cmmr.github.io/ecodive/reference/tree_plot.md)'s
  types to draw the clade tree with LEfSe's overlays, which needs a
  result run with `taxonomy`: `'circular'` is LEfSe's cladogram (`...`
  goes to
  [`tree_plot()`](https://cmmr.github.io/ecodive/reference/tree_plot.md)).
  To draw a result on a phylogenetic tree, use
  `tree_plot(tree, values = x)`.

- n_features:

  How many reported features to show, those with the largest scores.
  Default `Inf`: all of them.

- ...:

  Passed on to
  [`graphics::plot.default()`](https://rdrr.io/r/graphics/plot.default.html),
  such as `main`, `xlab`, `sub` or `xlim`; for a tree, to
  [`tree_plot()`](https://cmmr.github.io/ecodive/reference/tree_plot.md).

## Value

`x`, invisibly; for a tree, the layout that
[`tree_plot()`](https://cmmr.github.io/ecodive/reference/tree_plot.md)
returns, invisibly.

## Details

As LEfSe draws it: with two classes, the first class's bars point left
(negative) and the second's right, each sorted by score; with more, the
bars are grouped by class, in the classes' order, and sorted by score
within each. The dashed lines are at `lda_threshold`. The features that
passed both tests but scored at or below the threshold are not shown.

With `taxonomy`, the bars are labelled with the clades' own names (with
their full labels if two shown share a name).

## Examples

``` r
    set.seed(1)
    x <- matrix(rpois(40 * 12, 50), 40, 12, dimnames = list(NULL, paste0('F', 1:12)))
    x[21:40, 1:4] <- x[21:40, 1:4] * 4
    x[1:20, 5:6]  <- x[1:20, 5:6] * 3
    plot(lefse(x, rep(c('a', 'b'), each = 20), cpus = 1))
```
