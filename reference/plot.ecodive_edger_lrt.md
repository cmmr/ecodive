# Plot an edgeR Likelihood-Ratio or Exact Test Result

Views of an
[`edger_lrt()`](https://cmmr.github.io/ecodive/reference/edger_lrt.md)
or
[`edger_exact()`](https://cmmr.github.io/ecodive/reference/edger_lrt.md)
result: the volcano (default), MA and rank plots of the other DA methods
(see
[`plot.ecodive_da_ttest()`](https://cmmr.github.io/ecodive/reference/plot.ecodive_da_ttest.md)),
and edgeR's `plotBCV()`.

## Usage

``` r
# S3 method for class 'ecodive_edger_lrt'
plot(
  x,
  covariate = NULL,
  type = c("volcano", "ma", "rank", "bcv"),
  labels = 10,
  numerator = NULL,
  denominator = NULL,
  ...
)

# S3 method for class 'ecodive_edger_exact'
plot(
  x,
  covariate = NULL,
  type = c("volcano", "ma", "rank", "bcv"),
  labels = 10,
  numerator = NULL,
  denominator = NULL,
  ...
)
```

## Arguments

- x:

  The result of
  [`edger_lrt()`](https://cmmr.github.io/ecodive/reference/edger_lrt.md)
  or
  [`edger_exact()`](https://cmmr.github.io/ecodive/reference/edger_lrt.md).

- covariate:

  Which covariate's log fold changes to plot, as named in the result's
  `covariate` column. Defaults to the first column of the term of
  interest (`groups`), or else to the first covariate.

- type:

  The plot: `"volcano"` (the default), `"ma"`, `"rank"` or `"bcv"`.

- labels:

  How many of the differentially abundant features to name (in the
  volcano, effect and MA plots), those with the smallest adjusted
  p-values. In the rank plot, the highlighted features with the largest
  effects. Default `10`; `0` for none.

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

- `"volcano"`: the log2 fold change against the adjusted p-value.

- `"ma"`: the log2 fold change against the feature's average log2 counts
  per million (edgeR's `plotMD()`).

- `"rank"`: every feature's log2 fold change, sorted.

- `"bcv"`: edgeR's `plotBCV()`: the biological coefficient of variation
  (the square root of the dispersion) of each feature (tagwise), the
  trend and the common value, against the average log CPM.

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
    res <- edger_exact(x, groups = rep(c('a', 'b'), each = 6), cpus = 1)
    plot(res)

    plot(res, type = 'bcv')
```
