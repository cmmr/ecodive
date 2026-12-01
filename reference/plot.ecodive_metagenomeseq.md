# Plot a metagenomeSeq Result

Views of a
[`metagenomeseq()`](https://cmmr.github.io/ecodive/reference/metagenomeseq.md)
or
[`metagenomeseq_zig()`](https://cmmr.github.io/ecodive/reference/metagenomeseq.md)
result, as for the other DA methods (see
[`plot.ecodive_da_ttest()`](https://cmmr.github.io/ecodive/reference/plot.ecodive_da_ttest.md)).

## Usage

``` r
# S3 method for class 'ecodive_metagenomeseq'
plot(
  x,
  type = c("volcano", "ma", "forest", "rank"),
  labels = 10,
  n_features = 30,
  conf_level = 0.95,
  numerator = NULL,
  denominator = NULL,
  ...
)

# S3 method for class 'ecodive_metagenomeseq_zig'
plot(
  x,
  covariate = NULL,
  type = c("volcano", "ma", "forest", "rank"),
  labels = 10,
  n_features = 30,
  conf_level = 0.95,
  numerator = NULL,
  denominator = NULL,
  ...
)
```

## Arguments

- x:

  The result of
  [`metagenomeseq()`](https://cmmr.github.io/ecodive/reference/metagenomeseq.md)
  or
  [`metagenomeseq_zig()`](https://cmmr.github.io/ecodive/reference/metagenomeseq.md).

- type:

  The plot: `"volcano"` (the default), `"ma"`, `"forest"` or `"rank"`.

- labels:

  How many of the differentially abundant features to name (in the
  volcano, effect and MA plots), those with the smallest adjusted
  p-values. In the rank plot, the highlighted features with the largest
  effects. Default `10`; `0` for none.

- n_features:

  For `"forest"`: how many features to show, those with the smallest
  adjusted p-values (ties in the table's order). Default `30`; `Inf` for
  all.

- conf_level:

  For `"forest"`: the confidence level of the intervals. Default `0.95`.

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

- covariate:

  For
  [`metagenomeseq_zig()`](https://cmmr.github.io/ecodive/reference/metagenomeseq.md):
  which covariate's coefficients to plot, as named in the result's
  `covariate` column. Defaults to the first column of the term of
  interest (`groups`), or else to the first covariate.

## Value

`x`, invisibly.

## Details

- `"volcano"`: the log fold change against the adjusted p-value.

- `"ma"`: the log fold change against the feature's mean: the mean log
  normalized positive value for
  [`metagenomeseq()`](https://cmmr.github.io/ecodive/reference/metagenomeseq.md),
  the mean log2 count for
  [`metagenomeseq_zig()`](https://cmmr.github.io/ecodive/reference/metagenomeseq.md).

- `"forest"`: the log fold changes and their confidence intervals of the
  `n_features` most significant features: normal intervals,
  \\\mathrm{log\\fc} \pm z\\\mathrm{se}\\, for
  [`metagenomeseq()`](https://cmmr.github.io/ecodive/reference/metagenomeseq.md);
  moderated t intervals for
  [`metagenomeseq_zig()`](https://cmmr.github.io/ecodive/reference/metagenomeseq.md).

- `"rank"`: every feature's log fold change, sorted.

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
    mu  <- exp(runif(60, 1, 5))
    x   <- matrix(rnbinom(20 * 60, mu = rep(mu, each = 20), size = 0.5), 20, 60)
    x[11:20, 1:6] <- x[11:20, 1:6] * 5
    grp <- rep(c('control', 'case'), each = 10)
    res <- metagenomeseq(x, grp, cpus = 1)
    plot(res)

    plot(res, type = 'ma')

    plot(metagenomeseq_zig(x, groups = grp, cpus = 1), type = 'forest')
```
