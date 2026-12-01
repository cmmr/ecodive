# edgeR: Quasi-Likelihood F-tests per Feature

Negative binomial generalized linear models per feature with edgeR's
quasi-likelihood (QL) F-tests, as edgeR 4 and later run them by default
(`glmQLFit()` and `glmQLFTest()`; Chen et al. 2025): one negative
binomial dispersion for every feature, bias-adjusted quasi-dispersions
moderated by empirical Bayes, and F-tests on the moderated
quasi-dispersions.

## Usage

``` r
edger(
  counts,
  formula = NULL,
  data = NULL,
  groups = NULL,
  contrast = NULL,
  margin = 1L,
  norm = "tmm",
  filter = TRUE,
  abundance_trend = TRUE,
  robust = FALSE,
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

  The grouping to compare: the name of a column of `data`, or a vector
  with one value per sample.
  [`da_lm()`](https://cmmr.github.io/ecodive/reference/da_wilcoxon.md):
  with `formula`, the name of its term of interest (the one
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html) shows by
  default); alone, the model `~ groups`.

- contrast:

  `NULL` (the default) to test every coefficient of the design except
  the intercept, each on its own; or two levels of a categorical
  variable, `c(treatment, reference)` (of `groups`, or else the first
  factor of `formula` that has both), to test their difference (edgeR's
  `contrast`).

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

- abundance_trend:

  `TRUE` (the default) to let the prior quasi-dispersion depend on each
  feature's average log CPM, as edgeR's
  `glmQLFit(abundance.trend = TRUE)`; `FALSE` for one prior value.

- robust:

  `FALSE` (the default), or `TRUE` to estimate the prior robustly, as
  edgeR's `glmQLFit(robust = TRUE)`: features whose quasi-dispersions
  are outliers (very large or very small) are downweighted in the
  prior's estimate, and get smaller prior degrees of freedom (limma's
  `fitFDistUnequalDF1(robust = TRUE)`).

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

A data frame of class `ecodive_edger` with a row per feature and tested
covariate (each design column but the intercept; or one row per feature
for a `contrast`):

- `feature`, `covariate`: as the design's column names
  ([`stats::model.matrix()`](https://rdrr.io/r/stats/model.matrix.html)),
  or the contrast, such as `"status: case vs control"`.

- `log2_fc`: the coefficient in log2 units, edgeR's `logFC` (fitted with
  a prior count of 0.125, which shrinks it slightly towards 0 and keeps
  it finite).

- `log_cpm`: the feature's average log2 counts per million, edgeR's
  `logCPM`.

- `f`, `df_total`: the quasi-likelihood F-statistic and its denominator
  degrees of freedom (the numerator's is 1).

- `p_value`, `p_adjusted`, `reject` (`p_adjusted <= alpha`).

Attributes: `method`, `formula`, `groups`, `contrast`, `design`, `norm`,
`filtered` (per feature), `lib_size` (the effective library sizes) and
`norm_factors`; `dispersion` (the negative binomial dispersion
\\\phi\\), `average_ql` (edgeR's `average.ql.dispersion` \\a\\); per
feature `s2` and `s2_post` (the raw and moderated quasi-dispersions),
`df_residual` (the adjusted residual degrees of freedom) and `mean` (the
average log CPM that the prior trend uses); `df_prior` (one value, or
one per feature with `robust`) and `s2_prior` (one value, or one per
feature with `abundance_trend`); `df_outlier` (with `robust`: the prior
degrees of freedom of an extreme outlier, `NaN` when there are none);
`f_test`, a data frame of the F-test of all the columns of the term of
interest at once (`groups`, else the first term; edgeR's
`glmQLFTest(coef = )` of several coefficients), with columns `feature`,
`f`, `df1`, `df2`, `p_value`, `p_adjusted`, `reject` (`NULL` with a
`contrast`); `abundance_trend`, `robust`, `alpha`, `p_adjust` and
`log_base` (2).

## Details

**The model.** The counts \\y\_{gi}\\ of feature \\g\\ follow a negative
binomial distribution with mean \\\mu\_{gi}\\, \\\log \mu\_{gi} =
x_i^\top \beta_g + \log L_i\\, and variance \\a \mu\_{gi} + \phi
\mu\_{gi}^2\\, scaled by a quasi-dispersion \\\sigma_g^2\\ per feature
(Lund et al. 2012). The negative binomial dispersion \\\phi\\ is common
to every feature: it maximizes the Cox-Reid adjusted profile likelihood
(McCarthy et al. 2012) summed over the most abundant features (the top
\\s G\\ by average log CPM, \\s\\ from edgeR's `chooseLowessSpan()`), at
most 4. The *average quasi-dispersion* \\a\\ (edgeR's
`average.ql.dispersion`, at least 1) scales the Poisson part of the
variance; the models are fitted at dispersion \\\phi / a\\.

**Bias-adjusted quasi-dispersions** (edgeR 4). Each observation's unit
deviance \\d\_{gi}\\ is treated as a scaled chi-square variable whose
mean and variance match the exact mean \\E\\ and variance \\V\\ of the
negative binomial unit deviance at its fitted mean: its adjusted
deviance is \\2 E d\_{gi} / V\\ on \\2 E^2 / V (1 - h\_{gi})\\ degrees
of freedom (\\h\_{gi}\\ the leverage). Their sums give each feature's
quasi-dispersion \\s_g^2\\ and its (fractional) residual degrees of
freedom \\d_g\\, unbiased even for very small counts, where the
classical deviances are not.

**Empirical Bayes.** The \\s_g^2\\ are moderated towards a prior
\\s_0^2\\ (a trend in average log CPM with `abundance_trend`) with
\\d_0\\ prior degrees of freedom, estimated as limma's
`fitFDistUnequalDF1()` does (weighted moments for the scale, profile
maximum likelihood for \\d_0\\), and the posterior is \\\tilde s_g^2 =
(d_0 s_0^2 + d_g s_g^2) / (d_0 + d_g)\\. With `robust = TRUE`, features
whose quasi-dispersions are unusually large or small under the first fit
(Benjamini-Hochberg adjusted two-sided p-values up to 0.3) are
downweighted (by those adjusted p-values) in a second fit, and each
feature gets its own \\d_0\\, smaller the more it looks like an outlier
(down to `df_outlier`).

**The F-test.** Each coefficient (or contrast) is tested by refitting
the model without it: \\F_g = \max(D^0_g - D_g, 0) / \tilde s_g^2\\, the
deviances' difference over the moderated quasi-dispersion, on 1 and
\\\min(d_0 + d_g, G (n - p))\\ degrees of freedom.

**Filtering.** As
[`limma_voom()`](https://cmmr.github.io/ecodive/reference/limma_voom.md):
`filter = TRUE` keeps the features with enough counts (edgeR's
`filterByExpr()` with its defaults), and library sizes and normalization
are then computed over the kept features, as the edgeR User's Guide
does.

**Benchmarks.** edgeR's false discovery rate is inflated on microbiome
data in every major benchmark: Nearing et al. (2022) found many
significant features and many false positives under random labels, and
recommend against it; Hawinkel et al. (2019) and Yang & Chen (2022)
found it did not control the FDR; and Pelto et al. (2025), who ran this
very quasi-likelihood pipeline, found it the most sensitive but among
the most inconsistent methods, with 18% of raw p-values below 0.05 under
permuted labels. Compare with
[`da_sensitivity()`](https://cmmr.github.io/ecodive/reference/da_sensitivity.md),
[`da_lm()`](https://cmmr.github.io/ecodive/reference/da_wilcoxon.md),
[`limma()`](https://cmmr.github.io/ecodive/reference/limma_voom.md) and
[`maaslin3()`](https://cmmr.github.io/ecodive/reference/maaslin3.md)
before relying on it. Like the other DA methods here, it compares
abundances relative to each sample's (normalized) total, not absolute
abundances.

**Differences from edgeR.** Every covariate is tested at once (edgeR's
`glmQLFTest()` tests one `coef` per call); every feature is reported,
filtered ones flagged; `filter = TRUE` by default (edgeR leaves
filtering to the user). The exact mean and variance of the unit
deviances are computed by summing the negative binomial distribution;
edgeR approximates them with Chebyshev polynomials (statmod's
`expectedDeviance()`), which differ from the exact values by about
\\10^{-4}\\ relative for most means, and by up to a few percent for
means below 0.01 with large dispersions: quasi-dispersions, F-statistics
and p-values agree with edgeR's to about that. Models other than one-way
layouts are fitted to convergence (edgeR stops its Levenberg iterations
at a tolerance of \\10^{-6}\\). edgeR's likelihood-ratio and exact tests
are
[`edger_lrt()`](https://cmmr.github.io/ecodive/reference/edger_lrt.md)
and
[`edger_exact()`](https://cmmr.github.io/ecodive/reference/edger_lrt.md).
Not offered: prior or observation weights, preset dispersions,
`glmTreat()`, the legacy pipeline (`legacy = TRUE`), and the TMMwsp
normalization.

**Computation.** Every per-feature fit runs in parallel, each feature on
its own; the dispersion's likelihood sum, the average quasi-dispersion
and the empirical Bayes step run in a fixed order. Results are identical
for any number of `cpus`.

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

Chen, Y., Chen, L., Lun, A. T. L., Baldoni, P. L., & Smyth, G. K.
(2025). edgeR v4: powerful differential analysis of sequencing data with
expanded functionality and improved support for small counts and larger
datasets. *Nucleic Acids Research*, 53(2), gkaf018.
[doi:10.1093/nar/gkaf018](https://doi.org/10.1093/nar/gkaf018)

Lund, S. P., Nettleton, D., McCarthy, D. J., & Smyth, G. K. (2012).
Detecting differential expression in RNA-sequence data using
quasi-likelihood with shrunken dispersion estimates. *Statistical
Applications in Genetics and Molecular Biology*, 11(5).
[doi:10.1515/1544-6115.1826](https://doi.org/10.1515/1544-6115.1826)

McCarthy, D. J., Chen, Y., & Smyth, G. K. (2012). Differential
expression analysis of multifactor RNA-Seq experiments with respect to
biological variation. *Nucleic Acids Research*, 40, 4288-4297.
[doi:10.1093/nar/gks042](https://doi.org/10.1093/nar/gks042)

Chen, Y., Lun, A. T. L., & Smyth, G. K. (2016). From reads to genes to
pathways: differential expression analysis of RNA-Seq experiments using
Rsubread and the edgeR quasi-likelihood pipeline. *F1000Research*, 5,
1438.
[doi:10.12688/f1000research.8987.2](https://doi.org/10.12688/f1000research.8987.2)

Robinson, M. D., McCarthy, D. J., & Smyth, G. K. (2010). edgeR: a
Bioconductor package for differential expression analysis of digital
gene expression data. *Bioinformatics*, 26, 139-140.
[doi:10.1093/bioinformatics/btp616](https://doi.org/10.1093/bioinformatics/btp616)

Robinson, M. D., & Oshlack, A. (2010). A scaling normalization method
for differential expression analysis of RNA-seq data. *Genome Biology*,
11, R25.
[doi:10.1186/gb-2010-11-3-r25](https://doi.org/10.1186/gb-2010-11-3-r25)

Nearing, J. T., Douglas, G. M., Hayes, M. G., et al. (2022). Microbiome
differential abundance methods produce different results across 38
datasets. *Nature Communications*, 13, 342.
[doi:10.1038/s41467-022-28034-z](https://doi.org/10.1038/s41467-022-28034-z)

Hawinkel, S., Mattiello, F., Bijnens, L., & Thas, O. (2019). A broken
promise: microbiome differential abundance methods do not control the
false discovery rate. *Briefings in Bioinformatics*, 20, 210-221.
[doi:10.1093/bib/bbx104](https://doi.org/10.1093/bib/bbx104)

Yang, L., & Chen, J. (2022). A comprehensive evaluation of microbial
differential abundance analysis methods: current status and potential
solutions. *Microbiome*, 10, 130.
[doi:10.1186/s40168-022-01320-0](https://doi.org/10.1186/s40168-022-01320-0)

Pelto, J., Auranen, K., Kujala, J. V., & Lahti, L. (2025). Elementary
methods provide more replicable results in microbial differential
abundance analysis. *Briefings in Bioinformatics*, 26(2), bbaf130.
[doi:10.1093/bib/bbaf130](https://doi.org/10.1093/bib/bbaf130)

## See also

[`edger_lrt()`](https://cmmr.github.io/ecodive/reference/edger_lrt.md),
[`edger_exact()`](https://cmmr.github.io/ecodive/reference/edger_lrt.md),
[`da_test()`](https://cmmr.github.io/ecodive/reference/da_test.md),
[`limma_voom()`](https://cmmr.github.io/ecodive/reference/limma_voom.md),
[`deseq2()`](https://cmmr.github.io/ecodive/reference/deseq2.md),
[`da_sensitivity()`](https://cmmr.github.io/ecodive/reference/da_sensitivity.md),
[`size_factors()`](https://cmmr.github.io/ecodive/reference/size_factors.md),
[`plot.ecodive_edger()`](https://cmmr.github.io/ecodive/reference/plot.ecodive_edger.md).

## Examples

``` r
    set.seed(1)
    mu  <- exp(runif(80, 1, 6))
    x   <- matrix(rnbinom(12 * 80, mu = rep(mu, each = 12), size = 2), 12, 80)
    x[7:12, 1:6] <- x[7:12, 1:6] * 4
    colnames(x) <- paste0('f', 1:80)
    grp <- rep(c('control', 'case'), each = 6)

    res <- edger(x, groups = grp, cpus = 1)
    res
#> # A data.frame: 80 × 9
#> # edgeR
#>    feature covariate    log2_fc log_cpm       f df_total    p_value p_adjusted
#>    <chr>   <chr>          <dbl>   <dbl>   <dbl>    <dbl>      <dbl>      <dbl>
#>  1 f1      groupcontrol  -2.41     12    11.9        660   0.000584     0.0133
#>  2 f2      groupcontrol  -2.47     12.4  12.9        660   0.000356     0.0133
#>  3 f3      groupcontrol  -0.92     13.5   2.1        660   0.148        0.843
#>  4 f4      groupcontrol  -1.66     16.3   5.69       660   0.0174       0.187
#>  5 f5      groupcontrol  -1.71     11.3   5.99       660   0.0146       0.187
#>  6 f6      groupcontrol  -2.42     16    11.9        660   0.000606     0.0133
#>  7 f7      groupcontrol  -0.68     14.6   1.13       660   0.287        0.843
#>  8 f8      groupcontrol  -0.233    13.2   0.136      660   0.713        0.873
#>  9 f9      groupcontrol   0.776    13.4   1.49       660   0.222        0.843
#> 10 f10     groupcontrol NaN       NaN   NaN          NaN NaN          NaN
#> # … 70 more rows
#> # … 1 more column: reject <lgl>
#> # Use print(x, n = ...) to see more rows
#> # Attributes: method, formula, groups, design, norm, filtered, lib_size,
#> #   norm_factors, dispersion, average_ql, df_prior, s2_prior, s2, s2_post,
#> #   df_residual, mean, abundance_trend, robust, alpha, p_adjust, log_base
    plot(res)

    plot(res, type = 'ql_disp')

```
