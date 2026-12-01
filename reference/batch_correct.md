# Batch Correction

Removes batch effects (study, sequencing run, extraction kit) from a
table, while keeping the effects of named covariates. Runs any of
ecodive's batch correction methods by name, as
[`replace_zeros()`](https://cmmr.github.io/ecodive/reference/replace_zeros.md)
does for zero replacements.

## Usage

``` r
batch_correct(counts, method, batch = NULL, formula = NULL, data = NULL, ...)
```

## Arguments

- counts:

  The table to correct (samples \\\times\\ features), or any of the
  objects listed under **Input Types**: counts for `mmuphin`,
  `combat_seq` and `conqur`; continuous values (or counts with `norm`)
  for `combat`.

- method:

  The name of a batch correction method: `"mmuphin"`, `"combat"`,
  `"combat_seq"` or `"conqur"`. Flexible matching is supported (see
  below). Programmatic access via
  [`list_batch_corrections()`](https://cmmr.github.io/ecodive/reference/batch_corrections.md).
  Required: there is no default.

- batch:

  The batch of each sample: one value per sample (matched to the samples
  by name when both are named), or the name of a column of `data`.

- formula:

  A one-sided formula over the columns of `data` naming the covariates
  whose effects are **kept**, such as `~ disease + age`. Default `NULL`:
  none.

- data:

  A data.frame of sample metadata, with the columns that `batch` and
  `formula` name. Rows are matched to the samples by name, or else by
  position.

- ...:

  Further arguments for the method's function, such as `margin`, `cpus`,
  [`batch_combat()`](https://cmmr.github.io/ecodive/reference/batch_combat.md)'s
  `norm`, or
  [`batch_conqur()`](https://cmmr.github.io/ecodive/reference/batch_conqur.md)'s
  `ref_batch`. Each method keeps its own defaults.

## Value

The method's result: the corrected table, of class `ecodive_batch`, with
the method's attributes. `batch_correct(counts, 'conqur', batch, ...)`
is the same as `batch_conqur(counts, batch, ...)`.

## Details

**List of Batch Correction Methods**

|  |  |
|----|----|
| Option / Function Name | Method Name |
| `mmuphin` | MMUPHin's zero-inflated empirical Bayes ([`batch_mmuphin()`](https://cmmr.github.io/ecodive/reference/batch_mmuphin.md)) |
| `combat` | ComBat, for continuous values ([`batch_combat()`](https://cmmr.github.io/ecodive/reference/batch_combat.md)) |
| `combat_seq` | ComBat-seq, negative binomial ([`batch_combat_seq()`](https://cmmr.github.io/ecodive/reference/batch_combat_seq.md)) |
| `conqur` | ConQuR, conditional quantile regression ([`batch_conqur()`](https://cmmr.github.io/ecodive/reference/batch_conqur.md)) |

`mmuphin` and `conqur` were designed for zero-inflated microbiome
counts; `combat` for continuous, roughly normal values (log intensities,
clr values); `combat_seq` for RNA-seq counts. Covariates that differ
between batches must be named in `formula`, or their effects are removed
with the batches'. Corrected tables are for exploration and pooled
analyses (ordination, PERMANOVA, prediction); differential abundance
across batches is better tested with batch as a covariate.

**Flexible name matching**

Case insensitive and partial matching, ignoring anything but letters.
E.g. `method = 'ComBat-seq'` or `'combatseq'` selects `combat_seq`.
MMUPHin's function name `'adjust_batch'` and `'zicombat'` select
`mmuphin`; `'conditional quantile regression'` selects `conqur`.

Finished code should always use the full primary option name to avoid
ambiguity with future additions to the list of methods.

**Same names in other packages**

None known.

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

## See also

[`batch_mmuphin()`](https://cmmr.github.io/ecodive/reference/batch_mmuphin.md),
[`batch_combat()`](https://cmmr.github.io/ecodive/reference/batch_combat.md),
[`batch_combat_seq()`](https://cmmr.github.io/ecodive/reference/batch_combat_seq.md),
[`batch_conqur()`](https://cmmr.github.io/ecodive/reference/batch_conqur.md),
[`list_batch_corrections()`](https://cmmr.github.io/ecodive/reference/batch_corrections.md);
[`plot.ecodive_batch()`](https://cmmr.github.io/ecodive/reference/plot.ecodive_batch.md).

## Examples

``` r
    set.seed(1)
    counts <- matrix(
      rpois(20 * 30, 20), 20, 30,
      dimnames = list(paste0('S', 1:20), paste0('F', 1:30)) )
    batch <- rep(c('run1', 'run2'), each = 10)
    counts[11:20, 1:10] <- counts[11:20, 1:10] * 3

    x <- batch_correct(counts, 'mmuphin', batch)
    x
#> # A matrix: 20 samples × 30 features
#> # Batch-corrected (MMUPHin Batch Correction)
#> # 30 of 30 features adjusted
#>     F1 F2 F3 F4 F5 F6 F7 F8 F9 F10 F11 F12 F13 F14 F15 F16 F17 F18 F19 F20 F21
#> S1  23 28 19 38 22 18 25 24 25  26  16  15  22  19  16  18  20  18  15  15  19
#> S2  31 17 29 30 32 25 23 23 21  19  19  18  16  14  12  16  12  17  18  23  19
#> S3  31 30 25 23 29 25 18 19 27  33  19  20  12  11  17  21  16  16  12  14  13
#> S4  27 32 29 26 34 25 26 21 38  19  17  16  17  17  14  18  21  11  17  12  17
#> S5  19 23 27 30 29 29 23 38 23  21  14  14  19  15  20  13  19  15  20  12  20
#> S6  29 24 23 33 20 26 23 27 21  19  14  12  15  18  21  16  20  23  26  19  16
#> S7  29 25 21 27 27 23 21 29 21  18  14  14  17  21  17  13  13  11  11  11  15
#> S8  28 23 32 26 30 21 28 25 21  28  16  16  17  15  16   8  18  15  15  13  12
#> S9  24 29 35 22 30 26 37 25 24  27  17  20  12  20  15  18  18  16  16  20  14
#> S10 33 26 24 24 22 26 28 26 29  36  11  14  18  15  20  20  19  22  13  22  24
#> S11 49 30 36 55 36 52 63 52 59  30  28  22  23  29  26  28  40  22  26  19  39
#> S12 40 53 34 51 34 43 49 64 59  40  26  29  32  32  26  18  27  27  18  31  26
#> S13 42 40 68 42 61 43 38 53 40  28  25  35  26  33  25  31  31  31  28  28  38
#> S14 42 55 45 40 52 37 34 55 22  62  30  16  25  30  33  30  43  17  24  29  31
#> S15 48 40 53 40 54 57 36 32 40  30  32  26  31  16  26  24  30  23  22  23  22
#> S16 38 60 48 53 49 39 39 39 51  59  15  20  22  34  28  18  27  33  36  32  23
#> S17 53 49 38 40 61 49 45 31 43  48  23  30  37  31  26  29  22  30  32  27  25
#> S18 51 38 31 54 39 30 36 43 38  58  25  26  25  24  21  23  26  26  30  24  27
#> S19 56 49 61 49 47 35 51 46 43  41  32  35  21  20  33  32  22  32  28  19  27
#> S20 53 36 47 55 46 41 48 37 47  36  25  24  28  30  30  30  25  27  27  27  23
#> # … 9 more columns: F22, F23, F24, F25, F26, F27, F28, F29, F30
#> # Attributes: method, batch_effects, adjusted, pseudocount, n_iters,
#> #   batch_means, batch_means_adjusted, overall_means

    # Every method, and its batch R^2 after.
    sapply(c('mmuphin', 'combat_seq', 'conqur'), function (m) {
      y <- batch_correct(counts, m, batch)
      permanova(bray(y), batch)$r2[[1]]
    })
#>     mmuphin  combat_seq      conqur 
#>  0.70353156  0.63705360 -0.04493281 
```
