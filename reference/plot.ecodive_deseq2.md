# Plot a DESeq2 Result

Volcano, MA, forest, rank and dispersion plots of a
[`deseq2()`](https://cmmr.github.io/ecodive/reference/deseq2.md) result.

## Usage

``` r
# S3 method for class 'ecodive_deseq2'
plot(
  x,
  covariate = NULL,
  type = c("volcano", "ma", "forest", "rank", "dispersion"),
  labels = 10,
  n_features = 30,
  shrunk = TRUE,
  conf_level = 0.95,
  numerator = NULL,
  denominator = NULL,
  ...
)
```

## Arguments

- x:

  The result of
  [`deseq2()`](https://cmmr.github.io/ecodive/reference/deseq2.md).

- covariate:

  Which covariate's log2 fold changes to plot, as named in the result's
  `covariate` column. Defaults to the first column of the term of
  interest (`groups`), or else to the first covariate.

- type:

  The plot: `"volcano"` (the default), `"ma"`, `"forest"`, `"rank"`, or
  `"dispersion"`.

- labels:

  How many of the differentially abundant features to name (in the
  volcano, effect and MA plots), those with the smallest adjusted
  p-values. In the rank plot, the highlighted features with the largest
  effects. Default `10`; `0` for none.

- n_features:

  For `"forest"`: how many features to show, those with the smallest
  adjusted p-values (ties in the table's order). Default `30`; `Inf` for
  all.

- shrunk:

  For a result with shrunk log fold changes (`shrink = 'apeglm'`):
  `TRUE` (the default) to plot those (and, in the forest plot, their
  posterior standard deviations) instead of the maximum likelihood
  estimates.

- conf_level:

  For `"forest"`: the confidence level of the intervals,
  \\\mathrm{log2\\fc} \pm z\\\mathrm{lfc\\se}\\ with \\z\\ the \\(1 +
  \\`conf_level`\\)/2\\ normal quantile. Default `0.95`.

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

- `"volcano"` (the default): the log2 fold change against
  \\-\log\_{10}\\ of the adjusted p-value.

- `"ma"`: the log2 fold change against the log2 mean normalized count
  (DESeq2's `plotMA()`).

- `"forest"`: the log2 fold changes and their Wald confidence intervals
  of the `n_features` most significant features.

- `"rank"`: every feature's log2 fold change, sorted (see **Rank
  plots**).

- `"dispersion"`: the gene-wise dispersions (black), their trend (red
  line) and the final dispersions (blue) against the mean normalized
  count, both on log scales, with the dispersion outliers (which kept
  their gene-wise value) circled (DESeq2's `plotDispEsts()`).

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
    mu  <- exp(runif(60, 2, 7))
    x   <- matrix(rnbinom(12 * 60, mu = rep(mu, each = 12),
                          size = rep(1 / (0.05 + 2 / mu), each = 12)), 12, 60)
    x[7:12, 1:5] <- x[7:12, 1:5] * 4
    res <- deseq2(x, groups = rep(c('a', 'b'), each = 6), cpus = 1)
    plot(res)

    plot(res, type = 'ma')

    plot(res, type = 'dispersion')
```
