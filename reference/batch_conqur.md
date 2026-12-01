# ConQuR Batch Correction

Removes batch effects from a count table by conditional quantile
regression (ConQuR; Ling et al. 2022), while keeping the effects of
named covariates. Each taxon's whole conditional distribution, its zeros
included, is aligned with the reference batch's: a logistic regression
models presence, quantile regressions model the non-zero counts, and
each count is moved to the same percentile of its batch-free
distribution. The corrected table is whole counts, and zeros can become
non-zero (and the reverse).

## Usage

``` r
batch_conqur(
  counts,
  batch,
  formula = NULL,
  data = NULL,
  ref_batch = NULL,
  margin = 1L,
  logistic_lasso = FALSE,
  quantile_type = "standard",
  simple_match = FALSE,
  lambda_quantile = "2p/n",
  interpolate = FALSE,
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

  The reference batch, which the others are aligned with (ConQuR's
  `batch_ref`). Default `NULL`: the first batch (the first level of a
  factor, else the smallest value), as the paper's "standard ConQuR"
  figures. ConQuR's authors advise choosing it deliberately, or with
  [`batch_conqur_tune()`](https://cmmr.github.io/ecodive/reference/batch_conqur_tune.md).

- margin:

  The margin containing samples. `1` if samples are rows, `2` if samples
  are columns. Ignored when `counts` is a special object class (e.g.
  `phyloseq`). Default: `1`

- logistic_lasso:

  Fit presence by lasso logistic regression, with the penalty chosen by
  10-fold cross-validation (`TRUE`), or by ordinary logistic regression
  (`FALSE`, the default). The lasso is used only for taxa present, and
  absent, in at least 9 samples.

- quantile_type:

  How the non-zero counts' quantiles are modelled: `"standard"` (the
  default): a quantile regression at each level of `taus`; `"lasso"`:
  L1-penalized quantile regressions; `"composite"`: composite quantile
  regression (the levels share their slopes; L1-penalized), which
  ConQuR's authors call aggressive.

- simple_match:

  Match each batch's empirical quantiles to the reference batch's,
  without regressions (and without the covariates). Default `FALSE`.
  With `TRUE`, `logistic_lasso`, `quantile_type`, `lambda_quantile` and
  `interpolate` are ignored.

- lambda_quantile:

  The penalty of the lasso and composite quantile regressions: `"2p/n"`
  (the default) or `"2p/logn"`, where p is the number of covariate and
  batch columns and n the number of non-zero counts.

- interpolate:

  Interpolate the conditional quantiles linearly between 0 and the
  quantile at \\n^{-\delta}\\ above the zero-positive change point,
  where the regressions are least stable (ConQuR's `interplt`). Default
  `FALSE`.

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

The corrected table: a dense numeric `matrix` of whole counts, of class
`ecodive_batch`, in the orientation of `counts`, with its names.
Attributes:

- `method`:

  `"conqur"`.

- `adjusted`:

  A logical per taxon: `FALSE` for taxa returned unchanged (absent
  everywhere, or with no more non-zero counts than the model has
  columns; for the lasso, fewer than 2; or, with a warning, whose
  quantile regressions could not be solved).

- `ref_batch`:

  The reference batch.

- `batch_means`, `batch_means_adjusted`:

  Taxon \\\times\\ batch matrices of the mean counts, before and after.

- `overall_means`:

  Each taxon's mean count over all samples, before.

See
[`batch_mmuphin()`](https://cmmr.github.io/ecodive/reference/batch_mmuphin.md)
for how the class behaves. ConQuR estimates no batch effect parameters,
so [`plot()`](https://rdrr.io/r/graphics/plot.default.html) draws only
the means.

## Details

**The model** (per taxon). Presence follows a logistic regression on the
covariates and the batch indicators (the reference batch the baseline).
The non-zero counts \\Y\\ are jittered, \\W = Y + U\\ with \\U\\ uniform
on (0, 1) (Machado & Santos Silva 2005), and their quantiles are linear
in the same terms at each level \\\tau\\ of `taus`. A sample's
conditional quantile function is 0 up to \\1 - \hat\pi\\ (its absence
probability), and above it \\\lceil \hat Q_W(\tau') - 1 \rceil\\ at the
level \\\tau'\\ of `taus` nearest \\(\tau - (1 - \hat\pi)) / \hat\pi\\.
The batch-free function is the same with the sample moved to the
reference batch.

**The matching.** A count is located on its own function: if the
function equals it at some levels, the corrected count is the rounded
mean of the batch-free function there; otherwise the batch-free value at
the highest level below it.

**Which taxa.** Taxa need more non-zero counts than the model has
columns (intercept, covariates and batch indicators); others are
returned unchanged. The lasso and composite fits need 2. Batch and
covariate levels absent from a taxon's non-zero samples are left out of
its quantile regressions.

**Which method.** ConQuR models each taxon's whole distribution without
parametric assumptions, so it suits zero-inflated, over-dispersed
microbiome counts, and its output is counts. Corrections can differ
between runs only through the jitter (`seed`). As with every batch
correction, covariates that differ between batches must be named in
`formula`, and corrected values are for exploration and pooled analyses
rather than for testing.

## Differences from ConQuR

`batch_conqur()` is a clean-room implementation of ConQuR 2.0's
`ConQuR()` and `ConQuR_libsize()` (Wodan Ling and Michael C. Wu; GPL-3):
written from the paper and ConQuR's documentation, and checked against
its outputs. Given ConQuR's own random draws, it reproduces its
corrected counts, except:

- `counts` may be samples \\\times\\ taxa or the transpose (`margin`)
  and any of ecodive's table types; covariates are a `formula` over
  `data` instead of a data frame; `ref_batch` defaults to the first
  batch.

- The jitter and the logistic lasso's folds come from ecodive's random
  number generator (`seed`), not R's, so results match ConQuR's only in
  distribution unless its draws are supplied.

- The quantile regressions are solved exactly by a simplex method. Where
  a regression's solution is not unique (quantreg warns "Solution may be
  nonunique"), the solution chosen can differ from quantreg's, equally
  optimal; in the fixture, 0.4% of counts differ for that reason.

- The lasso quantile regressions are solved exactly; quantreg's
  interior-point `rq.fit.lasso()` stops short of the optimum in many
  fits, so `quantile_type = "lasso"` agrees with ConQuR in distribution
  rather than count by count.

- The composite quantile regression is solved exactly as a linear
  program (in a fraction of the time); ConQuR's cqrReg uses coordinate
  descent, which stops short of the optimum.

- The logistic lasso is ecodive's own coordinate descent (glmnet's
  conventions: 100 penalties, its early stop, the CV deviance, the
  penalty with the smallest error, refitted), solved to convergence.

- With `libsize = TRUE` the counts are not jittered, so their quantile
  regressions often have many optimal solutions, and the corrected
  counts agree with ConQuR's in distribution (12% to 21% of counts
  differ in the fixtures). Given ConQuR's own regression coefficients,
  0.5% differ: a quantile equal to a count up to rounding is matched as
  equal here (to 1e-8, relative), where ConQuR compares exactly.

- Factor levels that are absent from a taxon's non-zero samples, and
  covariates collinear there, are left out of its quantile regressions.

- Errors are ecodive's; nothing is printed.

**Same names in other packages:** none. ConQuR's own functions are
`ConQuR()` and `ConQuR_libsize()`.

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

## References

Ling, W., Lu, J., Zhao, N., Lulla, A., Plantinga, A. M., Fu, W., Zhang,
A., Liu, H., Song, H., Li, Z., Chen, J., Randolph, T. W., Koay, W. L.
A., White, J. R., Launer, L. J., Fodor, A. A., Meyer, K. A., & Wu, M. C.
(2022). Batch effects removal for microbiome data via conditional
quantile regression. *Nature Communications*, 13, 5418.
[doi:10.1038/s41467-022-33071-9](https://doi.org/10.1038/s41467-022-33071-9)

Koenker, R., & Bassett, G. (1978). Regression quantiles. *Econometrica*,
46, 33–50. [doi:10.2307/1913643](https://doi.org/10.2307/1913643)

Machado, J. A. F., & Santos Silva, J. M. C. (2005). Quantiles for
counts. *Journal of the American Statistical Association*, 100,
1226–1237.
[doi:10.1198/016214505000000330](https://doi.org/10.1198/016214505000000330)

Zou, H., & Yuan, M. (2008). Composite quantile regression and the oracle
model selection theory. *The Annals of Statistics*, 36, 1108–1126.
[doi:10.1214/07-AOS507](https://doi.org/10.1214/07-AOS507)

## See also

[`batch_conqur_tune()`](https://cmmr.github.io/ecodive/reference/batch_conqur_tune.md);
[`batch_correct()`](https://cmmr.github.io/ecodive/reference/batch_correct.md);
[`batch_mmuphin()`](https://cmmr.github.io/ecodive/reference/batch_mmuphin.md),
[`batch_combat_seq()`](https://cmmr.github.io/ecodive/reference/batch_combat_seq.md);
[`plot.ecodive_batch()`](https://cmmr.github.io/ecodive/reference/plot.ecodive_batch.md).

## Examples

``` r
    # Three batches of 20 samples; batch b2 reads ten taxa 3x higher.
    set.seed(1)
    counts <- matrix(
      rnbinom(60 * 30, mu = 20, size = 1), 60, 30,
      dimnames = list(paste0('S', 1:60), paste0('T', 1:30)) )
    batch <- rep(c('b1', 'b2', 'b3'), each = 20)
    counts[21:40, 1:10] <- counts[21:40, 1:10] * 3

    x <- batch_conqur(counts, batch, taus = seq(0.05, 0.95, by = 0.05))
    x
#> # A matrix: 60 samples × 30 features
#> # Batch-corrected (ConQuR)
#> # 30 of 30 features adjusted
#>     T1 T2 T3 T4 T5 T6 T7 T8 T9 T10 T11 T12 T13 T14 T15 T16 T17 T18 T19 T20 T21
#> S1   6  6 41  2 55  9 17 57 36   1   9  65   0   7  17  22  23  24  15   8  53
#> S2   2 53  4  2 41 69  3  2 21   3  61   9   3  23  14  41  10   5  27   3   4
#> S3  12 20 23 11  7 45 18 16  8   2   3  26   2  13   8   1  31  16  46  40  41
#> S4   8 76 45 36  0  7  1 16 33  72  42  62  15  86  17  37   2  16  19  64  18
#> S5  66  2 20 32 26  5 27 39 62  23   3   1   5  15  64   7   8  34  15  23  16
#> S6   1  2 45 50  8  1  3  4  7  63   7  76  15  86  12  31   9  15  19  10  27
#> S7   9 13 27 11 73 31 21  5 41  48  11  40   8   6  19  10  17  13  30   1  47
#> S8   5 68  4  3  1 29 10  6 21  20  20   2   6  13  45  60   4  21  32  14   3
#> S9   2 27 18 37  8  5  2  6 11   7   3  11   0  21   1  35   1   7   3  19   3
#> S10 66  2  9  1  2 21 24  1 54  49  22   6  10   7  12   2   3  28   4   9  54
#> # … 50 more samples
#> # … 9 more columns: T22, T23, T24, T25, T26, T27, T28, T29, T30
#> # Use print(x, n = ...) to see more samples
#> # Attributes: method, adjusted, ref_batch, batch_means, batch_means_adjusted,
#> #   overall_means

    # Batch's share of the variation, before and after.
    permanova(bray(counts), batch)$statistic
#>        F 
#> 3.870219 
    permanova(bray(x), batch)$statistic
#>          F 
#> -0.6864944 

    plot(x)
```
