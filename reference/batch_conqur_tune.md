# Tune ConQuR's Fitting Strategy

Chooses
[`batch_conqur()`](https://cmmr.github.io/ecodive/reference/batch_conqur.md)'s
reference batch and fitting strategy, as ConQuR's `Tune_ConQuR()`: for
each candidate reference batch, the taxa are split into bands by
prevalence (the share of samples where they are present), and in each
band every candidate strategy is run on the band's taxa; the band keeps
the strategy (or the original counts) whose corrected taxa have the
smallest PERMANOVA \\R^2\\ of batch (on Bray-Curtis dissimilarities).
The reference batch whose combined table has the smallest \\R^2\\ is
chosen.

## Usage

``` r
batch_conqur_tune(
  counts,
  batch,
  formula = NULL,
  data = NULL,
  ref_batch = NULL,
  margin = 1L,
  logistic_lasso = FALSE,
  quantile_type = c("standard", "lasso"),
  simple_match = c(FALSE, TRUE),
  lambda_quantile = "2p/n",
  interpolate = FALSE,
  prevalence = seq(0, 1, by = 0.1),
  delta = 0.4999,
  taus = seq(0.005, 0.995, by = 0.005),
  libsize = FALSE,
  n_folds = 10L,
  seed = 0L,
  cpus = n_cpus()
)
```

## Arguments

- counts:

  A table of counts (samples \\\times\\ taxa: whole numbers, not
  negative), or any of the objects listed under **Input Types**.

- batch:

  The batch of each sample: one value per sample (matched to the samples
  by name when both are named), or the name of a column of `data`. At
  least two batches.

- formula:

  A one-sided formula over the columns of `data` naming the covariates
  whose effects are **kept**, such as `~ disease + age`. Default `NULL`:
  none. Covariates left out have their differences between batches
  removed with the batch effects.

- data:

  A data.frame of sample metadata, with the columns that `batch` and
  `formula` name. Rows are matched to the samples by name, or else by
  position.

- ref_batch:

  The candidate reference batches (ConQuR's `batch_ref_pool`). Default
  `NULL`: every batch.

- margin:

  The margin containing samples. `1` if samples are rows, `2` if samples
  are columns. Ignored when `counts` is a special object class (e.g.
  `phyloseq`). Default: `1`

- logistic_lasso, quantile_type, simple_match, lambda_quantile,
  interpolate:

  The candidate values of
  [`batch_conqur()`](https://cmmr.github.io/ecodive/reference/batch_conqur.md)'s
  arguments (ConQuR's `*_pool` arguments). Every combination is tried,
  except that `lambda_quantile` only varies the lasso and composite
  fits, and `simple_match = TRUE` is one candidate. Defaults: `FALSE`,
  `c("standard", "lasso")`, `c(FALSE, TRUE)`, `"2p/n"`, `FALSE`.

- prevalence:

  A numeric vector of increasing band edges between 0 and 1: taxa with a
  prevalence in (edge, next edge\] (the first band includes its lower
  edge) are tuned together. Default `seq(0, 1, by = 0.1)`, ConQuR's
  `cutoff = 0.1` over `frequencyL = 0` to `frequencyU = 1`. Taxa outside
  the edges are corrected with the standard strategy.

- delta:

  The interpolation window's exponent, in (0, 0.5): a larger `delta`
  gives a narrower window. Default `0.4999`.

- taus:

  The quantile levels modelled, in (0, 1). Default
  `seq(0.005, 0.995, by = 0.005)`. A finer grid is more precise.

- libsize:

  Model the library sizes (ConQuR's `ConQuR_libsize()`): presence
  depends on each sample's total, and the quantiles are those of the log
  relative abundances, so the corrected table keeps the samples' totals'
  between-batch differences. Default `FALSE`: library size differences
  between batches are removed as part of the batch effect.

- n_folds:

  The cross-validation folds of the logistic lasso. Default `10`, as
  ConQuR (glmnet's default).

- seed:

  Random seed (an integer) for the jitter added to the counts before
  their quantile regressions, and the logistic lasso's folds. Results
  are the same for any `cpus`. Default `0`.

- cpus:

  How many parallel processing threads should be used. The default,
  [`n_cpus()`](https://cmmr.github.io/ecodive/reference/n_cpus.md), is
  the CPU cores this R process may use, within any limits set on it.
  Results are the same for any `cpus`.

## Value

The corrected table of the chosen reference batch and strategies, as
[`batch_conqur()`](https://cmmr.github.io/ecodive/reference/batch_conqur.md)'s
(method `"conqur"`), with two more attributes:

- `strategies`:

  A data frame with a row per band: `band` (prevalence range), `taxa`
  (how many), `strategy` (`"original"`, `"simple_match"`, or the
  regressions, such as `"standard"` or
  `"logistic lasso + lasso (2p/n), interpolated"`), `r_squared` (its
  batch \\R^2\\) and `r_squared_original`.

- `r_squared`:

  Per candidate reference batch, the combined table's batch \\R^2\\.

## Details

Every candidate is a full
[`batch_conqur()`](https://cmmr.github.io/ecodive/reference/batch_conqur.md)
run on the band's taxa, so tuning costs the number of reference batches
times the number of strategies. Each \\R^2\\ uses the samples with any
count in the table scored.

## Differences from ConQuR

As
[`batch_conqur()`](https://cmmr.github.io/ecodive/reference/batch_conqur.md)'s,
plus: the taxa keep their order (ConQuR's `Tune_ConQuR()` returns them
grouped by band); band edges are given directly (`prevalence`) rather
than by `frequencyL`, `frequencyU` and `cutoff`; the \\R^2\\ is
[`permanova()`](https://cmmr.github.io/ecodive/reference/permanova.md)'s;
the strategies are returned as a data frame.

## References

Ling, W., Lu, J., Zhao, N., Lulla, A., Plantinga, A. M., Fu, W., Zhang,
A., Liu, H., Song, H., Li, Z., Chen, J., Randolph, T. W., Koay, W. L.
A., White, J. R., Launer, L. J., Fodor, A. A., Meyer, K. A., & Wu, M. C.
(2022). Batch effects removal for microbiome data via conditional
quantile regression. *Nature Communications*, 13, 5418.
[doi:10.1038/s41467-022-33071-9](https://doi.org/10.1038/s41467-022-33071-9)

## See also

[`batch_conqur()`](https://cmmr.github.io/ecodive/reference/batch_conqur.md)

## Examples

``` r
    set.seed(1)
    counts <- matrix(
      rnbinom(60 * 30, mu = 20, size = 1), 60, 30,
      dimnames = list(paste0('S', 1:60), paste0('T', 1:30)) )
    batch <- rep(c('b1', 'b2', 'b3'), each = 20)
    counts[21:40, 1:10] <- counts[21:40, 1:10] * 3

    x <- batch_conqur_tune(
      counts, batch, ref_batch = c('b1', 'b2'),
      prevalence = c(0, 0.5, 1), taus = seq(0.05, 0.95, by = 0.05) )
    attr(x, 'strategies')
#>    band taxa     strategy   r_squared r_squared_original
#> 1 0.5-1   30 simple_match -0.02562946          0.1195611
```
