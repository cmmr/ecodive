# Plot a limma or limma-voom Result

Views of a
[`limma_voom()`](https://cmmr.github.io/ecodive/reference/limma_voom.md)
or [`limma()`](https://cmmr.github.io/ecodive/reference/limma_voom.md)
result: the volcano (default), MA, forest and rank plots of the other DA
methods (see
[`plot.ecodive_da_ttest()`](https://cmmr.github.io/ecodive/reference/plot.ecodive_da_ttest.md)),
and for
[`limma_voom()`](https://cmmr.github.io/ecodive/reference/limma_voom.md),
voom's mean-variance plot.

## Usage

``` r
# S3 method for class 'ecodive_limma_voom'
plot(
  x,
  covariate = NULL,
  type = c("volcano", "ma", "forest", "rank", "voom"),
  labels = 10,
  n_features = 30,
  numerator = NULL,
  denominator = NULL,
  ...
)

# S3 method for class 'ecodive_limma'
plot(
  x,
  covariate = NULL,
  type = c("volcano", "ma", "forest", "rank"),
  labels = 10,
  n_features = 30,
  numerator = NULL,
  denominator = NULL,
  ...
)
```

## Arguments

- x:

  The result of
  [`limma_voom()`](https://cmmr.github.io/ecodive/reference/limma_voom.md)
  or
  [`limma()`](https://cmmr.github.io/ecodive/reference/limma_voom.md).

- covariate:

  Which covariate's coefficients to plot, as named in the result's
  `covariate` column. Defaults to the first column of the term of
  interest (`groups`), or else to the first covariate.

- type:

  The plot: `"volcano"` (the default), `"ma"`, `"forest"`, `"rank"`, or
  (for
  [`limma_voom()`](https://cmmr.github.io/ecodive/reference/limma_voom.md))
  `"voom"`.

- labels:

  How many of the differentially abundant features to name (in the
  volcano, effect and MA plots), those with the smallest adjusted
  p-values. In the rank plot, the highlighted features with the largest
  effects. Default `10`; `0` for none.

- n_features:

  For `"forest"`: how many features to show, those with the smallest
  adjusted p-values (ties in the table's order). Default `30`; `Inf` for
  all.

- numerator, denominator:

  For `"rank"`: the features to highlight as the numerator (red) and
  denominator (blue) of a log ratio, such as those that
  [`log_ratio_features()`](https://cmmr.github.io/ecodive/reference/log_ratio_features.md)
  picks: their names, their indices among the result's features, or a
  logical vector with one value per feature, as for
  [`log_ratio()`](https://cmmr.github.io/ecodive/reference/log_ratio.md).
  They must not overlap.

- ...:

  Passed on to
  [`graphics::plot.default()`](https://rdrr.io/r/graphics/plot.default.html),
  such as `main`, `sub`, `xlab`, `xlim` or `cex`.

## Value

`x`, invisibly.

## Details

- `"volcano"`: the coefficient against the adjusted p-value.

- `"ma"`: the coefficient against the feature's mean (`ave_expr`: log2
  counts per million for
  [`limma_voom()`](https://cmmr.github.io/ecodive/reference/limma_voom.md)).

- `"forest"`: the coefficients and their confidence intervals (the
  result's `conf_level`) of the `n_features` most significant features.

- `"rank"`: every feature's coefficient, sorted.

- `"voom"`
  ([`limma_voom()`](https://cmmr.github.io/ecodive/reference/limma_voom.md)
  only): limma's `voom(plot = TRUE)`: each feature's \\\sqrt{\sigma}\\
  (the square root of its residual standard deviation before weighting)
  against its average log2 count, with the lowess curve that gives the
  weights.

## Rank plots

A rank plot (`type = "rank"`) draws every feature as a bar from 0 to its
effect, sorted from the smallest at the left to the largest at the right
(ties in the result's order), as Qurro's rank plot does (Fedarko et al.
2020,
[doi:10.1093/nargab/lqaa023](https://doi.org/10.1093/nargab/lqaa023) ).
With relative abundances, every feature's effect is known only up to a
shift shared by all of them, the unknown change in the total (Morton et
al. 2019,
[doi:10.1038/s41467-019-10656-5](https://doi.org/10.1038/s41467-019-10656-5)
): the ranking is what the data show, and the log ratio of features from
its two ends can be read without knowing the total. Pick them with
[`log_ratio_features()`](https://cmmr.github.io/ecodive/reference/log_ratio_features.md),
show where they sit with `numerator` and `denominator`, and plot their
log ratio sample by sample with
[`plot.ecodive_log_ratio()`](https://cmmr.github.io/ecodive/reference/plot.ecodive_log_ratio.md).

Without `numerator` or `denominator`, the differentially abundant
features (`reject = TRUE`) are drawn dark and the others light; with
them, the numerator's bars are red and the denominator's blue, with a
legend. The `labels` highlighted features with the largest effects are
named. Features with no estimate (`NaN`) are left out and counted in the
subtitle; for a model result, the bars are `covariate`'s effects.

## Examples

``` r
    set.seed(1)
    mu  <- exp(runif(80, 1, 6))
    x   <- matrix(rnbinom(12 * 80, mu = rep(mu, each = 12), size = 2), 12, 80)
    x[7:12, 1:6] <- x[7:12, 1:6] * 4
    res <- limma_voom(x, groups = rep(c('a', 'b'), each = 6), cpus = 1)
    plot(res)

    plot(res, type = 'ma')

    plot(res, type = 'voom')
```
