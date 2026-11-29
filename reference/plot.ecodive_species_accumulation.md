# Plot species accumulation curves and pool estimates

Draws the curves of
[`species_accumulation()`](https://cmmr.github.io/ecodive/reference/species_accumulation.md):
richness against the number of samples, one line per group, with a band
of \\\pm\\ `ci` standard deviations (as vegan's `plot.specaccum()`); or,
for `method = "random"`, boxplots of the orders' richness at each number
of samples. For
[`species_pool_accumulation()`](https://cmmr.github.io/ecodive/reference/species_pool.md),
one line per estimator (its mean over the orders) with its envelope.

## Usage

``` r
# S3 method for class 'ecodive_species_accumulation'
plot(
  x,
  type = "curve",
  ci = 2,
  group = NULL,
  legend = "bottomright",
  col = NULL,
  ...
)

# S3 method for class 'ecodive_species_pool_accumulation'
plot(
  x,
  group = NULL,
  estimators = NULL,
  legend = "bottomright",
  col = NULL,
  ...
)
```

## Arguments

- x:

  The result of
  [`species_accumulation()`](https://cmmr.github.io/ecodive/reference/species_accumulation.md)
  or
  [`species_pool_accumulation()`](https://cmmr.github.io/ecodive/reference/species_pool.md).

- type:

  For
  [`species_accumulation()`](https://cmmr.github.io/ecodive/reference/species_accumulation.md):
  `"curve"` (the default) or `"boxplot"` (only for `method = "random"`).
  A prefix is enough.

- ci:

  The band's half-width, in standard deviations. Default: `2`; `0` draws
  no band.

- group:

  With groups: which group to draw (by name or position), for
  `type = "boxplot"` and for
  [`species_pool_accumulation()`](https://cmmr.github.io/ecodive/reference/species_pool.md).
  Default: the first.

- legend:

  Where to put the legend: a keyword for
  [`graphics::legend()`](https://rdrr.io/r/graphics/legend.html), such
  as `"bottomright"` (the default), or `NULL` for none.

- col:

  The lines' colours, one per group (or estimator). Defaults to
  [`grDevices::hcl.colors()`](https://rdrr.io/r/grDevices/palettes.html)'s
  `"Dark 3"` palette.

- ...:

  Passed on to
  [`graphics::plot.default()`](https://rdrr.io/r/graphics/plot.default.html)
  (or [`graphics::boxplot()`](https://rdrr.io/r/graphics/boxplot.html)),
  such as `main`, `sub`, `xlab`, `ylab`, `xlim` or `ylim`. They replace
  the defaults made from `x`.

- estimators:

  For
  [`species_pool_accumulation()`](https://cmmr.github.io/ecodive/reference/species_pool.md):
  which estimators to draw. Default: all.

## Value

`x`, invisibly.

## Details

The title is "Species Accumulation Curve" (or "Accumulated Species Pool
Estimates"); the subtitle names the accumulator, such as "Exact
(expected over all orders)" or "Random (100 orders)" (or the orders and
the envelopes' level). The axes are "Samples" and "Features".

## Examples

``` r
    set.seed(1)
    x   <- matrix(rpois(30 * 40, rep(rexp(40, 1/2), each = 30)), 30, 40)
    grp <- rep(c('A', 'B'), each = 15)

    plot(species_accumulation(x, groups = grp))

    plot(species_accumulation(x, 'random', permutations = 30), type = 'box')

    plot(species_pool_accumulation(x, permutations = 30))
```
