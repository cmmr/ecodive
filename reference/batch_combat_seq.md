# ComBat-seq Batch Correction

Removes batch effects from a count table, while keeping the effects of
named covariates: the negative binomial model of Zhang et al. (2020), a
port of `sva::ComBat_seq()`. The corrected table is still whole counts.

## Usage

``` r
batch_combat_seq(
  counts,
  batch,
  formula = NULL,
  data = NULL,
  margin = 1L,
  shrink = FALSE,
  shrink_disp = FALSE,
  n_shrink_features = NULL,
  seed = 0L,
  cpus = n_cpus()
)
```

## Arguments

- counts:

  A table of counts (samples \\\times\\ features: whole numbers, not
  negative), or any of the objects listed under **Input Types**.

- batch:

  The batch of each sample: one value per sample (matched to the samples
  by name when both are named), or the name of a column of `data`. At
  least two batches, each of at least two samples.

- formula:

  A one-sided formula over the columns of `data` naming the covariates
  whose effects are **kept**, such as `~ disease + age`. Default `NULL`:
  none. Covariates left out have their differences between batches
  removed with the batch effects.

- data:

  A data.frame of sample metadata, with the columns that `batch` and
  `formula` name. Rows are matched to the samples by name, or else by
  position.

- margin:

  The margin containing samples. `1` if samples are rows, `2` if samples
  are columns. Ignored when `counts` is a special object class (e.g.
  `phyloseq`). Default: `1`

- shrink:

  Shrink each feature's batch effects towards those of the other
  features, weighted by how well they fit it (sva's empirical Bayes
  "Monte Carlo integration"). Default `FALSE`, as sva. Its time grows
  with the square of the number of features: see `n_shrink_features`.

- shrink_disp:

  With `shrink = TRUE`, also shrink the dispersions. Default `FALSE`
  (sva's `shrink.disp`).

- n_shrink_features:

  With `shrink = TRUE`: `NULL` (the default) to average over every other
  feature, or a number of features to draw at random for each feature
  (sva's `gene.subset.n`), which saves time on large tables.

- seed:

  Random seed for `n_shrink_features`'s draws (an integer; results are
  the same for any `cpus`). Default `0`.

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

  `"combat_seq"`.

- `batch_effects`:

  A data frame with a row per feature and batch: `feature`, `batch`,
  `gamma_hat` (the batch's effect on the feature's log mean count, from
  the negative binomial model), `gamma_star` (after shrinkage; equal to
  `gamma_hat` without `shrink`), `delta_hat` (the feature's dispersion
  in the batch) and `delta_star` (after shrinkage with `shrink_disp`;
  else equal). `NA` for features not adjusted.

- `adjusted`:

  A logical per feature: `FALSE` for features with no counts in some
  batch, which are returned unchanged.

- `dispersion`:

  Each adjusted feature's dispersion in the batch-free distribution: the
  mean of its batches' (shrunken) dispersions.

- `common_dispersion`:

  Each batch's common dispersion, the starting point of its features'
  dispersions.

- `batch_means`, `batch_means_adjusted`:

  Feature \\\times\\ batch matrices of the mean counts, before and
  after.

- `overall_means`:

  Each feature's mean count over all samples, before.

See
[`batch_mmuphin()`](https://cmmr.github.io/ecodive/reference/batch_mmuphin.md)
for how the class behaves.

## Details

**The model.** Each feature's counts follow a negative binomial
distribution whose log mean is linear in the batch indicators and the
covariates, with the samples' library sizes (column sums of the adjusted
features) as offsets, and a dispersion per feature and batch. In each
batch, a common dispersion is estimated by Cox-Reid adjusted profile
likelihood over the features, then each feature's own (as edgeR's
`estimateGLMCommonDisp()` and `estimateGLMTagwiseDisp(prior.df = 0)`); a
batch with too few samples for its covariates uses the common value. The
model is fitted with a small prior count (1e-4, edgeR's `glmFit()`), its
batch coefficients are centred by their average weighted by batch size,
and \\\hat\gamma\\ are the batch coefficients of the refitted model,
\\\hat\mu\\ its fitted means.

**The adjustment.** The batch-free mean of each count is \\\mu^\* =
\hat\mu e^{-\gamma^\*}\\, and the batch-free dispersion the mean of the
feature's batch dispersions. Each count above 1 is replaced by the count
at the same quantile of the batch-free distribution: \\1 +
F^{-1}\_{\mu^\*, \phi^\*}(F\_{\hat\mu, \hat\phi}(y - 1))\\; counts of 0
and 1 are kept, as are counts in the far upper tail (a probability
within \\10^{-4}\\ of 1). Zeros stay zeros.

**Which method.** ComBat-seq models counts, so its output is counts,
ready for count-based methods
([`deseq2()`](https://cmmr.github.io/ecodive/reference/deseq2.md),
[`edger()`](https://cmmr.github.io/ecodive/reference/edger.md),
[`bray()`](https://cmmr.github.io/ecodive/reference/bray.md),
rarefaction). It was designed for RNA-seq and does not model zero
inflation: for sparse microbiome tables,
[`batch_mmuphin()`](https://cmmr.github.io/ecodive/reference/batch_mmuphin.md)
and
[`batch_conqur()`](https://cmmr.github.io/ecodive/reference/batch_conqur.md)
were designed for it. As with every batch correction, covariates that
differ between batches must be named in `formula`, and corrected values
are for exploration and pooled analyses rather than for testing.

## Differences from sva

`batch_combat_seq()` ports sva 3.60.0's `ComBat_seq()` (identical in
3.50.0; Artistic License 2.0; Yuqing Zhang, W. Evan Johnson and the
other sva authors). sva's code calls edgeR (GPL) for the dispersions and
the model fits; ecodive's versions of those steps are its own, written
from edgeR's documentation and papers and matched to edgeR's outputs.
The corrected counts agree with `ComBat_seq()`'s, except:

- `counts` is samples \\\times\\ features by default (`margin`); sva
  takes features \\\times\\ samples.

- `formula` and `data` name the covariates, instead of `group`,
  `covar_mod` and `full_mod`; `batch` and `data` follow ecodive's
  per-sample rules. Batches are the levels of a factor, else the sorted
  values.

- The model fits run to convergence; edgeR's stop at a tolerance of 1e-6
  for designs with covariates, so the estimates agree to about that (and
  to about 1e-10 without covariates), and a count can differ by one
  where a probability falls on a quantile's boundary (see the plan's
  measured agreement).

- With `shrink = TRUE`, the other features are weighted by their
  likelihoods on the log scale. sva multiplies the densities, which
  underflow to zero for batches of more than a few dozen samples; when
  every product is zero, sva leaves that feature unshrunk. Where sva's
  products are finite, the two agree to rounding.

- `n_shrink_features` draws its subsets with ecodive's random number
  generator from `seed`, not R's
  [`sample()`](https://rdrr.io/r/base/sample.html).

- Counts must be whole numbers; `NA` is refused. Nothing is printed.

**Same names in other packages:** none. sva's own function is
`ComBat_seq()`.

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

Zhang, Y., Parmigiani, G., & Johnson, W. E. (2020). ComBat-seq: batch
effect adjustment for RNA-seq count data. *NAR Genomics and
Bioinformatics*, 2, lqaa078.
[doi:10.1093/nargab/lqaa078](https://doi.org/10.1093/nargab/lqaa078)

McCarthy, D. J., Chen, Y., & Smyth, G. K. (2012). Differential
expression analysis of multifactor RNA-Seq experiments with respect to
biological variation. *Nucleic Acids Research*, 40, 4288–4297.
[doi:10.1093/nar/gks042](https://doi.org/10.1093/nar/gks042)

Cox, D. R., & Reid, N. (1987). Parameter orthogonality and approximate
conditional inference. *Journal of the Royal Statistical Society B*, 49,
1–39.
[doi:10.1111/j.2517-6161.1987.tb01422.x](https://doi.org/10.1111/j.2517-6161.1987.tb01422.x)

## See also

[`batch_correct()`](https://cmmr.github.io/ecodive/reference/batch_correct.md);
[`batch_mmuphin()`](https://cmmr.github.io/ecodive/reference/batch_mmuphin.md),
[`batch_conqur()`](https://cmmr.github.io/ecodive/reference/batch_conqur.md);
[`plot.ecodive_batch()`](https://cmmr.github.io/ecodive/reference/plot.ecodive_batch.md).

## Examples

``` r
    # Two runs of ten samples; the second reads ten features 3x higher.
    set.seed(1)
    counts <- matrix(
      rpois(20 * 30, 20), 20, 30,
      dimnames = list(paste0('S', 1:20), paste0('F', 1:30)) )
    batch <- rep(c('run1', 'run2'), each = 10)
    counts[11:20, 1:10] <- counts[11:20, 1:10] * 3

    x <- batch_combat_seq(counts, batch)
    x
#> # A matrix: 20 samples × 30 features
#> # Batch-corrected (ComBat-seq)
#> # 30 of 30 features adjusted
#>     F1 F2 F3 F4 F5 F6 F7 F8 F9 F10 F11 F12 F13 F14 F15 F16 F17 F18 F19 F20 F21
#> S1  23 28 16 39 21 17 25 23 25  26  15  13  22  19  15  17  20  17  14  14  18
#> S2  33 16 31 30 34 25 22 23 21  18  19  18  15  12  10  15  10  17  17  23  20
#> S3  33 31 25 23 31 25 17 18 28  36  20  22  11  10  17  21  15  15  11  13  12
#> S4  28 34 30 27 36 25 27 21 43  18  16  15  17  17  13  18  22   9  16  10  17
#> S5  18 23 28 30 29 30 23 42 22  20  13  13  19  14  19  11  18  14  20  10  20
#> S6  29 24 22 33 19 26 23 28 19  17  12   9  14  18  20  15  19  22  26  18  15
#> S7  30 25 21 28 28 24 21 30 21  17  14  13  17  23  17  12  11   9  10  10  14
#> S8  29 24 35 27 32 21 29 26 21  30  16  16  17  15  15   6  18  15  15  12  11
#> S9  24 29 38 22 31 26 39 25 24  27  16  21  10  20  14  18  17  15  15  19  12
#> S10 34 27 23 24 21 26 28 26 30  39   9  13  17  14  19  19  19  21  12  21  25
#> S11 49 30 37 55 36 50 61 51 56  30  27  21  22  28  25  26  38  20  24  16  38
#> S12 39 52 35 51 34 42 48 62 56  40  25  28  31  31  25  16  26  25  15  30  25
#> S13 42 40 66 42 60 42 38 53 40  28  24  33  26  32  24  30  30  30  27  27  37
#> S14 42 54 45 39 52 36 34 55 23  60  29  15  24  29  32  29  41  14  22  29  30
#> S15 49 40 52 40 54 56 36 32 40  29  31  25  30  15  25  23  29  22  20  22  21
#> S16 37 57 47 53 48 38 38 39 49  56  14  19  21  33  27  16  26  32  35  32  22
#> S17 54 48 39 39 60 48 44 31 42  47  22  29  36  30  25  28  22  29  32  26  24
#> S18 51 38 32 55 40 30 36 42 38  56  23  25  24  23  20  21  26  25  29  23  26
#> S19 56 48 58 49 46 34 50 45 42  39  30  33  20  19  32  32  22  32  27  16  25
#> S20 54 36 47 55 46 40 48 37 45  35  24  23  27  29  29  29  25  25  26  26  22
#> # … 9 more columns: F22, F23, F24, F25, F26, F27, F28, F29, F30
#> # Attributes: method, batch_effects, adjusted, dispersion, common_dispersion,
#> #   batch_means, batch_means_adjusted, overall_means

    # Batch's share of the variation, before and after.
    permanova(bray(counts), batch)$statistic
#>        F 
#> 51.06708 
    permanova(bray(x), batch)$statistic
#>       F 
#> 31.5941 

    plot(x, type = 'means')
```
