# edgeR: Likelihood-Ratio and Exact Tests per Feature

edgeR's classic tests with per-feature negative binomial dispersions,
estimated by weighted likelihood empirical Bayes (`estimateDisp()`;
McCarthy et al. 2012, Chen et al. 2014): `edger_lrt()` runs `glmFit()`
and `glmLRT()` (likelihood-ratio tests of negative binomial GLMs, any
design); `edger_exact()` runs the classic `exactTest()` of two groups
(Robinson & Smyth 2008), the test of most microbiome benchmarks. edgeR
recommends its quasi-likelihood tests,
[`edger()`](https://cmmr.github.io/ecodive/reference/edger.md), over
both.

## Usage

``` r
edger_lrt(
  counts,
  formula = NULL,
  data = NULL,
  groups = NULL,
  contrast = NULL,
  margin = 1L,
  norm = "tmm",
  filter = TRUE,
  alpha = 0.05,
  p_adjust = "BH",
  cpus = n_cpus()
)

edger_exact(
  counts,
  groups,
  data = NULL,
  contrast = NULL,
  margin = 1L,
  norm = "tmm",
  filter = TRUE,
  alpha = 0.05,
  p_adjust = "BH",
  cpus = n_cpus()
)
```

## Arguments

- counts:

  A numeric matrix of non-negative counts (samples \\\times\\ features),
  or any of the objects listed under **Input Types**. Whole numbers are
  not required (edgeR's continuous generalization of the negative
  binomial), but the column totals must be library sizes: not
  proportions, CPM or rarefied values.

- formula:

  [`da_lm()`](https://cmmr.github.io/ecodive/reference/da_wilcoxon.md):
  the model, a one-sided formula over the columns of `data`, such as
  `~ status + age`, or the same as a string. Anything
  [`stats::model.matrix()`](https://rdrr.io/r/stats/model.matrix.html)
  accepts may be used. Every factor (and character or logical column) is
  coded with treatment contrasts, its first level (in sorted order, or a
  factor's own order) the reference. `NULL` (the default) is `~ groups`.

- data:

  A data frame of sample metadata, with the variables of `groups` or
  `formula`. Its rows are matched to the samples of `counts` by name
  when both have names, else by position.

- groups:

  For `edger_lrt()`: as
  [`edger()`](https://cmmr.github.io/ecodive/reference/edger.md). For
  `edger_exact()`: the grouping to compare, the name of a column of
  `data` or one value per sample; two groups, or pick two with
  `contrast`.

- contrast:

  For `edger_lrt()`: as
  [`edger()`](https://cmmr.github.io/ecodive/reference/edger.md). For
  `edger_exact()`: `NULL` (the default) when `groups` has exactly two
  groups (the first, sorted or the first factor level, is the
  reference), or two groups `c(treatment, reference)`. Every group's
  samples enter the dispersions, as edgeR's `exactTest(pair = )`.

- margin:

  The margin containing samples. `1` if samples are rows, `2` if samples
  are columns. Ignored when `counts` is a special object class (e.g.
  `phyloseq`). Default: `1`

- norm:

  The library-size normalization, by name: `'tmm'` (the default: edgeR's
  TMM factors, Robinson & Oshlack 2010, as `normLibSizes()`), `'none'`
  (the column totals), or another size-factor norm of
  [`size_factors()`](https://cmmr.github.io/ecodive/reference/size_factors.md)
  (`'rle'`, `'rle_poscounts'`, `'css'`, `'gmpr'`), whose factors \\s_i\\
  become edgeR-style normalization factors \\s_i / N_i\\, scaled to a
  geometric mean of 1. The effective library sizes \\L_i\\ enter the
  models as offsets \\\log L_i\\.

- filter:

  `TRUE` (the default) to keep only the features with enough counts
  first, as edgeR's `filterByExpr()` with its defaults (see
  **Filtering**); filtered features are reported with `NaN` statistics,
  never rejected, and flagged in the `filtered` attribute. `FALSE` keeps
  every feature.

- alpha:

  The significance level of the adjusted p-values: `reject` is
  `p_adjusted <= alpha`. Strictly between 0 and 1. Default: `0.05`.

- p_adjust:

  How to adjust the p-values for testing many features, within each
  covariate: any method of
  [`stats::p.adjust()`](https://rdrr.io/r/stats/p.adjust.html). Default
  `'BH'`, as edgeR's `topTags()` (ecodive's other DA methods default to
  `'holm'`).

- cpus:

  How many parallel processing threads should be used. The default,
  [`n_cpus()`](https://cmmr.github.io/ecodive/reference/n_cpus.md), is
  the CPU cores this R process may use, within any limits set on it.
  Results are the same for any `cpus`.

## Value

A data frame of class `ecodive_edger_lrt` or `ecodive_edger_exact` with
a row per feature and tested covariate (`edger_lrt()`: each design
column but the intercept, or the contrast; `edger_exact()`: the two
groups):

- `feature`, `covariate`: as
  [`edger()`](https://cmmr.github.io/ecodive/reference/edger.md); for
  `edger_exact()`, such as `"group: case vs control"`.

- `log2_fc`: edgeR's `logFC` (fitted with a prior count of 0.125).

- `log_cpm`: the feature's average log2 counts per million, edgeR's
  `logCPM`.

- `lr` (`edger_lrt()` only): the likelihood-ratio statistic, on 1 degree
  of freedom.

- `p_value`, `p_adjusted`, `reject` (`p_adjusted <= alpha`).

Attributes: `method`, `formula` and `design` (`edger_lrt()`), `groups`,
`contrast`, `norm`, `filtered` (per feature), `lib_size` (the effective
library sizes), `norm_factors`; the dispersions: `dispersion` (the
common dispersion), and per feature `trended`, `tagwise` (the
dispersions used in the tests) and `mean` (the average log2 CPM, at the
common dispersion); `prior_df` and `prior_n` (the empirical Bayes
weight: `prior_df` over the residual degrees of freedom), `span` (the
trend's); for `edger_lrt()`, `lr_test`: the likelihood-ratio test of all
the columns of the term of interest at once (as
[`edger()`](https://cmmr.github.io/ecodive/reference/edger.md)'s
`f_test`, with columns `feature`, `lr`, `df`, `p_value`, `p_adjusted`,
`reject`); `alpha`, `p_adjust` and `log_base` (2).

## Details

**Dispersions** (`estimateDisp()`). Each feature's log-likelihood is
computed on a grid of 21 dispersions, \\0.1 \times 2^k\\ for \\k = -10,
\ldots, 10\\: the Cox-Reid adjusted profile likelihood of its GLM
(`edger_lrt()`), or the conditional likelihood of its quantile-adjusted
pseudo-counts within each group (`edger_exact()`; Robinson & Smyth
2008), using the features with at least 5 counts in total. The common
dispersion maximizes the summed likelihood; the *trended* dispersions
maximize the likelihoods smoothed over the average log CPM (a local
average, edgeR's default `"locfit"` trend); and each feature's *tagwise*
dispersion maximizes its own log-likelihood plus \\n_0\\ times the
smoothed one, \\n_0\\ = `prior_n` set by limma's `squeezeVar()` from the
deviances at the trended dispersions. Maxima are found on cubic splines
through the grid. Features with fewer than 5 counts get the trend's
value at the least abundant feature used.

**Tests.** `edger_lrt()` refits each feature's GLM without the
coefficient (or contrast) at its tagwise dispersion and compares the
deviances with a \\\chi^2_1\\ distribution. `edger_exact()` rescales the
counts to equal library sizes (pseudo-counts) and computes the
probability of a split of the feature's total at least as uneven as the
observed one, given the total (two-sided: twice the smaller tail), with
a beta approximation when both groups' totals exceed 900.

**Filtering and normalization** as
[`edger()`](https://cmmr.github.io/ecodive/reference/edger.md)
(`filterByExpr()` and TMM by default).

**Benchmarks.** As
[`edger()`](https://cmmr.github.io/ecodive/reference/edger.md): edgeR's
false discovery rate is inflated on microbiome data (Nearing et al.
2022, who ran `exactTest()`; Hawinkel et al. 2019; Weiss et al. 2017).
The likelihood-ratio and exact tests treat the dispersions as known;
edgeR's quasi-likelihood tests
([`edger()`](https://cmmr.github.io/ecodive/reference/edger.md)) account
for their uncertainty and are edgeR's recommendation.

**Differences from edgeR.** Every covariate is tested at once; every
feature is reported, filtered ones flagged; `filter = TRUE` by default.
GLMs other than one-way layouts are fitted to convergence (edgeR stops
its iterations at a tolerance of \\10^{-6}\\), so for such designs the
dispersions and statistics can differ from edgeR's by about \\10^{-4}\\
relative (for one-way layouts and `edger_exact()`, they agree to about
\\10^{-8}\\). Not offered: `robust = TRUE` for the dispersions, other
trend methods, prior or observation weights, `glmTreat()`, and the
TMMwsp normalization.

**Computation.** Each feature's fits run in parallel; the sums, the
trend and the empirical Bayes step run in a fixed order, so results are
identical for any number of `cpus`.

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

McCarthy, D. J., Chen, Y., & Smyth, G. K. (2012). Differential
expression analysis of multifactor RNA-Seq experiments with respect to
biological variation. *Nucleic Acids Research*, 40, 4288-4297.
[doi:10.1093/nar/gks042](https://doi.org/10.1093/nar/gks042)

Chen, Y., Lun, A. T. L., & Smyth, G. K. (2014). Differential expression
analysis of complex RNA-seq experiments using edgeR. In S. Datta & D.
Nettleton (Eds.), *Statistical Analysis of Next Generation Sequencing
Data* (pp. 51-74). Springer.
[doi:10.1007/978-3-319-07212-8_3](https://doi.org/10.1007/978-3-319-07212-8_3)

Robinson, M. D., & Smyth, G. K. (2008). Small-sample estimation of
negative binomial dispersion, with applications to SAGE data.
*Biostatistics*, 9, 321-332.
[doi:10.1093/biostatistics/kxm030](https://doi.org/10.1093/biostatistics/kxm030)

Robinson, M. D., & Smyth, G. K. (2007). Moderated statistical tests for
assessing differences in tag abundance. *Bioinformatics*, 23, 2881-2887.
[doi:10.1093/bioinformatics/btm453](https://doi.org/10.1093/bioinformatics/btm453)

Robinson, M. D., McCarthy, D. J., & Smyth, G. K. (2010). edgeR: a
Bioconductor package for differential expression analysis of digital
gene expression data. *Bioinformatics*, 26, 139-140.
[doi:10.1093/bioinformatics/btp616](https://doi.org/10.1093/bioinformatics/btp616)

Nearing, J. T., Douglas, G. M., Hayes, M. G., et al. (2022). Microbiome
differential abundance methods produce different results across 38
datasets. *Nature Communications*, 13, 342.
[doi:10.1038/s41467-022-28034-z](https://doi.org/10.1038/s41467-022-28034-z)

Hawinkel, S., Mattiello, F., Bijnens, L., & Thas, O. (2019). A broken
promise: microbiome differential abundance methods do not control the
false discovery rate. *Briefings in Bioinformatics*, 20, 210-221.
[doi:10.1093/bib/bbx104](https://doi.org/10.1093/bib/bbx104)

Weiss, S., Xu, Z. Z., Peddada, S., et al. (2017). Normalization and
microbial differential abundance strategies depend upon data
characteristics. *Microbiome*, 5, 27.
[doi:10.1186/s40168-017-0237-y](https://doi.org/10.1186/s40168-017-0237-y)

## See also

[`edger()`](https://cmmr.github.io/ecodive/reference/edger.md),
[`da_test()`](https://cmmr.github.io/ecodive/reference/da_test.md),
[`limma_voom()`](https://cmmr.github.io/ecodive/reference/limma_voom.md),
[`deseq2()`](https://cmmr.github.io/ecodive/reference/deseq2.md),
[`plot.ecodive_edger_lrt()`](https://cmmr.github.io/ecodive/reference/plot.ecodive_edger_lrt.md).

## Examples

``` r
    set.seed(1)
    mu  <- exp(runif(80, 1, 6))
    x   <- matrix(rnbinom(12 * 80, mu = rep(mu, each = 12), size = 2), 12, 80)
    x[7:12, 1:6] <- x[7:12, 1:6] * 4
    colnames(x) <- paste0('f', 1:80)
    grp <- rep(c('control', 'case'), each = 6)

    res <- edger_lrt(x, groups = grp, cpus = 1)
    res
#> # A data.frame: 80 × 8
#> # edgeR likelihood-ratio test
#>    feature covariate    log2_fc log_cpm      lr    p_value p_adjusted reject
#>    <chr>   <chr>          <dbl>   <dbl>   <dbl>      <dbl>      <dbl>  <lgl>
#>  1 f1      groupcontrol  -2.41     12    12.6     0.000381     0.0104   TRUE
#>  2 f2      groupcontrol  -2.47     12.4  13.2     0.000287     0.0104   TRUE
#>  3 f3      groupcontrol  -0.92     13.5   2.06    0.151        0.84    FALSE
#>  4 f4      groupcontrol  -1.66     16.3   5.67    0.0173       0.178   FALSE
#>  5 f5      groupcontrol  -1.71     11.3   6.09    0.0136       0.178   FALSE
#>  6 f6      groupcontrol  -2.42     16    12.2     0.000471     0.0104   TRUE
#>  7 f7      groupcontrol  -0.68     14.6   1.05    0.305        0.84    FALSE
#>  8 f8      groupcontrol  -0.234    13.2   0.153   0.696        0.873   FALSE
#>  9 f9      groupcontrol   0.776    13.4   1.57    0.21         0.84    FALSE
#> 10 f10     groupcontrol NaN       NaN   NaN     NaN          NaN       FALSE
#> # … 70 more rows
#> # Use print(x, n = ...) to see more rows
#> # Attributes: method, formula, groups, design, norm, filtered, lib_size,
#> #   norm_factors, dispersion, trended, tagwise, mean, prior_df, prior_n, span,
#> #   alpha, p_adjust, log_base
    plot(res, type = 'bcv')


    ex <- edger_exact(x, groups = grp, cpus = 1)
    head(ex)
#> # A data.frame: 6 × 7
#> # edgeR exact test
#>   feature covariate              log2_fc log_cpm  p_value p_adjusted reject
#>   <chr>   <chr>                    <dbl>   <dbl>    <dbl>      <dbl>  <lgl>
#> 1 f1      group: control vs case   -2.41    12   0.000476     0.0124   TRUE
#> 2 f2      group: control vs case   -2.47    12.4 0.000385     0.0124   TRUE
#> 3 f3      group: control vs case   -0.92    13.5 0.158        0.864   FALSE
#> 4 f4      group: control vs case   -1.66    16.3 0.019        0.194   FALSE
#> 5 f5      group: control vs case   -1.71    11.3 0.0165       0.194   FALSE
#> 6 f6      group: control vs case   -2.42    16   0.000566     0.0124   TRUE
#> # Attributes: method, groups, contrast, norm, filtered, lib_size,
#> #   norm_factors, dispersion, trended, tagwise, mean, prior_df, prior_n, span,
#> #   alpha, p_adjust, log_base
```
