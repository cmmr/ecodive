# metagenomeSeq: Zero-Inflated Log-Normal and Gaussian Models

The two differential abundance models of metagenomeSeq (Paulson et al.
2013): `metagenomeseq()` is its `fitFeatureModel()`, a zero-inflated
log-normal model of two groups, which the authors recommend;
`metagenomeseq_zig()` is its `fitZig()`, the zero-inflated Gaussian
mixture model (ZIG) that most papers cite. Both use cumulative-sum
scaling (CSS) normalization.

## Usage

``` r
metagenomeseq(
  counts,
  groups,
  data = NULL,
  contrast = NULL,
  margin = 1L,
  norm = "css",
  shrink_positive = TRUE,
  shrink_zero = FALSE,
  alpha = 0.05,
  p_adjust = "BH",
  cpus = n_cpus()
)

metagenomeseq_zig(
  counts,
  formula = NULL,
  data = NULL,
  groups = NULL,
  margin = 1L,
  css_offset = TRUE,
  df_method = "modified",
  max_iters = 10L,
  tol = 1e-04,
  alpha = 0.05,
  p_adjust = "BH",
  cpus = n_cpus()
)
```

## Arguments

- counts:

  A numeric matrix of counts (samples \\\times\\ features), or any of
  the objects listed under **Input Types**. Whole numbers are not
  required, but values must not be negative.

- groups:

  For `metagenomeseq()`: the grouping to compare, the name of a column
  of `data` or one value per sample; two groups, or pick two with
  `contrast`. For `metagenomeseq_zig()`, the term of interest of
  `formula`, as
  [`da_lm()`](https://cmmr.github.io/ecodive/reference/da_wilcoxon.md).

- data:

  A data frame of sample metadata, with the variables of `groups` or
  `formula`. Its rows are matched to the samples of `counts` by name
  when both have names, else by position.

- contrast:

  `NULL` (the default) when `groups` has exactly two groups: the first
  (sorted, or the first factor level) is the reference. Otherwise two
  groups, `c(treatment, reference)`: the other samples are left out
  before normalization, as metagenomeSeq on a subset of the samples.

- margin:

  The margin containing samples. `1` if samples are rows, `2` if samples
  are columns. Ignored when `counts` is a special object class (e.g.
  `phyloseq`). Default: `1`

- norm:

  The size factors \\s_j\\ that scale each sample: `'css'` (the default:
  metagenomeSeq's `cumNorm()`, see
  [`size_factors()`](https://cmmr.github.io/ecodive/reference/size_factors.md)),
  or `'tmm'`, `'rle'`, `'rle_poscounts'`, `'gmpr'` or `'percent'` (the
  sample totals). Only their ratios enter the model.

- shrink_positive, shrink_zero:

  `fitFeatureModel()`'s `spos` and `szero`: whether to shrink the
  positive part's variances (limma's `squeezeVar()`) and group
  coefficients (a ridge regression), and the zero part's coefficients (a
  penalized logistic regression). Defaults `TRUE` and `FALSE`, as
  metagenomeSeq.

- alpha:

  The significance level of the adjusted p-values: `reject` is
  `p_adjusted <= alpha`. Strictly between 0 and 1. Default: `0.05`.

- p_adjust:

  How to adjust the p-values for testing many features (within each
  covariate for `metagenomeseq_zig()`): any method of
  [`stats::p.adjust()`](https://rdrr.io/r/stats/p.adjust.html). Default
  `'BH'`, as metagenomeSeq's `MRcoefs()` (`"fdr"`).

- cpus:

  How many parallel processing threads should be used. The default,
  [`n_cpus()`](https://cmmr.github.io/ecodive/reference/n_cpus.md), is
  the CPU cores this R process may use, within any limits set on it.
  Results are the same for any `cpus`.

- formula:

  [`da_lm()`](https://cmmr.github.io/ecodive/reference/da_wilcoxon.md):
  the model, a one-sided formula over the columns of `data`, such as
  `~ status + age`, or the same as a string. Anything
  [`stats::model.matrix()`](https://rdrr.io/r/stats/model.matrix.html)
  accepts may be used. Every factor (and character or logical column) is
  coded with treatment contrasts, its first level (in sorted order, or a
  factor's own order) the reference. `NULL` (the default) is `~ groups`.

- css_offset:

  For `metagenomeseq_zig()`: `TRUE` (the default, metagenomeSeq's
  `useCSSoffset`) to add each sample's \\\log_2(s_j / 1000 + 1)\\, with
  \\s_j\\ its CSS normalization factor, to the count model's design as a
  covariate (`"scalingFactor"`, not tested); `FALSE` to leave
  normalization to the user (put a factor in `data` and `formula`).

- df_method:

  The residual degrees of freedom given to the empirical Bayes step:
  `'modified'` (the default, `zigControl()`'s `dfMethod`), the effective
  samples \\\sum_j (1 - z\_{ij})\\ minus the number of design columns;
  or `'default'`, the samples minus the design's rank.

- max_iters, tol:

  The EM algorithm's cap on iterations (default 10) and tolerance
  (default `1e-4`): a feature stops being refitted when its negative log
  likelihood improves by a smaller proportion (`zigControl()`'s `maxit`
  and `tol`).

## Value

`metagenomeseq()`: a data frame of class `ecodive_metagenomeseq`, one
row per feature:

- `feature`.

- `log_fc`: the natural log fold change of the treatment group over the
  reference (`fitFeatureModel()`'s `logFC`).

- `se`, `z`: its standard error, and `log_fc / se`.

- `adj_factor`: the part of `log_fc` from the zero model (0 for the
  features positive in nearly every sample; `NaN` for the fallback
  features).

- `p_value`, `p_adjusted`, `reject` (`p_adjusted <= alpha`).

- `n_positive`: the samples where the feature is positive.

- `flag`: `NA`, or why the feature was treated differently: `"fallback"`
  (too few positive values in a group, or a positive variance of 0:
  fitted by the linear model of \\\log(m + 1)\\, see **Details**),
  `"zero_exclude"` (positive in all but at most 3 samples: no zero
  model), or `"singular"` (the information matrix of its standard error
  is singular: `se` and the p-values are `NaN`).

Attributes: `method`, `contrast` (the two groups), `n` (their sizes),
`norm`, `size_factors` and `norm_factors` (metagenomeSeq's
`normFactors`: CSS's own, else the size factors) of the samples used,
`tau` (the ridge regressions' scales, positive and zero part),
`df_prior` and `s2_prior` (`squeezeVar()`'s prior of the positive
variances), `smode` (the modes of the positive and zero parts'
variances), `alpha`, `p_adjust`, `log_base` (`exp(1)`), and per feature
`mean` (the mean log normalized positive value, for MA plots).

`metagenomeseq_zig()`: a data frame of class `ecodive_metagenomeseq_zig`
with a row per feature and covariate (each design column but the
intercept and `"scalingFactor"`):

- `feature`, `covariate`.

- `log2_fc`: the coefficient, a log2 fold change for a factor's level.

- `se`, `t`, `df_total`: its moderated standard error, t-statistic and
  degrees of freedom (limma's `eBayes()`).

- `p_value`, `p_adjusted`, `reject`.

- `n_effective`: the feature's effective samples, \\\sum_j (1 -
  z\_{ij})\\ (`calculateEffectiveSamples()`).

Attributes: `method`, `formula`, `groups`, `design` (with the scaling
column), `norm_factors` (CSS's, `NULL` without `css_offset`),
`lib_size`, `zero_coef` (the zero model's coefficients), `n_iters` (the
EM iterations run), `converged` (per feature: `FALSE` when it was still
being refitted after `max_iters`), `df_prior`, `s2_prior`, per feature
`s2_post`, `df_residual` and `mean` (the mean log2 count, limma's
`Amean`), `alpha`, `p_adjust` and `log_base` (2).

## Details

**The zero-inflated log-normal model (`metagenomeseq()`).** With
\\m\_{ij}\\ the counts divided by their sample's scaling factor \\s_j /
\mathrm{median}(s)\\, each feature has two parts:

- a *positive part*: the log of its positive values is fitted by least
  squares to the group; the residual variances are shrunk by limma's
  empirical Bayes (`squeezeVar()`, Smyth 2004), and the group effect by
  a ridge regression whose penalty is the feature's shrunk variance over
  the variance \\\tau\\ of the group effects of all features;

- a *zero part*: a logistic regression of presence on the group and the
  log scaling factor.

The log fold change is the positive part's group effect plus an
adjustment \\\log(\bar p_1 / \bar p_0)\\, the log ratio of the average
probabilities of presence in the two groups, so it compares mean
abundances counting the zeros. Its standard error comes from the delta
method (Mills; metagenomeSeq's `calcStandardError()`), and the p-value
from the normal distribution, \\2 (1 - \Phi(\|z\|))\\. Features positive
in at most one sample of a group, or whose positive values fit the group
exactly (variance 0), are refitted instead by a linear model of
\\\log(m + 1)\\ on the group and the log scaling factor, with its own
empirical Bayes moderation (over those features only, as metagenomeSeq;
`flag` `"fallback"`). Features positive in all but at most three samples
get no adjustment, and the positive part's standard deviation as their
standard error.

**The zero-inflated Gaussian model (`metagenomeseq_zig()`).** Each
feature's \\y\_{ij} = \log_2(c\_{ij} + 1)\\ is a mixture: a zero is
either a technical zero, with a probability \\\pi_j\\ that depends on
the sample's library size \\N_j\\ (\\\mathrm{logit}\\\pi_j\\ linear in
\\\log N_j\\, shared by all features), or a draw from the feature's
Gaussian linear model of `formula` (plus the CSS scaling with
`css_offset`). An EM algorithm alternates weighted least squares per
feature, with weights \\1 - z\_{ij}\\ (the posterior probability that a
zero is a count), the zero model, and the update of \\z\\. Limma's
moderated t-tests (`eBayes()`) on the last weighted fits give the
p-values. The vignette suggests keeping the features with at least the
median `n_effective`.

**Benchmarks.** `metagenomeseq_zig()` has badly inflated false discovery
rates on real data: the only method with many false positives on null
data in Weiss et al. (2017), an observed FDR around 80\\ and
uncontrolled FDR that grew with sample size in Hawinkel et al. (2019).
Prefer `metagenomeseq()`, the plain tests
([`da_lm()`](https://cmmr.github.io/ecodive/reference/da_wilcoxon.md),
[`da_wilcoxon()`](https://cmmr.github.io/ecodive/reference/da_wilcoxon.md))
and
[`da_sensitivity()`](https://cmmr.github.io/ecodive/reference/da_sensitivity.md).
`metagenomeseq()` does better: it controlled the FDR under random labels
in Nearing et al. (2022) and was "overall the best" in the unbalanced
setting of Yang & Chen (2022), but compares two groups only, was among
the least sensitive methods in Pelto et al. (2025), and controlled the
FDR only with at least 200 samples per group in Wirbel et al. (2024).
Wirbel et al. call `fitZig()` "mgs" and `fitFeatureModel()` "mgs2";
papers that say only "metagenomeSeq" ran `fitZig()` until about 2016,
and either since.

**Differences from metagenomeSeq.** This is a modified port of
metagenomeSeq 1.56.0's `fitFeatureModel()` and `fitZig()`
(Artistic-2.0). Every feature is reported, with `flag` for the special
cases; `metagenomeseq_zig()` reports every covariate at once (as one
`MRcoefs(by = )` call each), and `n_effective` instead of applying
`MRcoefs()`'s `eff` filter (which has no effect in 1.56.0); `contrast`
picks two groups of a larger grouping; `norm` offers other size factors
than CSS. The steps metagenomeSeq delegates to limma (`lmFit()`,
`squeezeVar()`, `eBayes()`), glmnet (the ridge regressions) and R
([`glm.fit()`](https://rdrr.io/r/stats/glm.html),
[`density()`](https://rdrr.io/r/stats/density.html)) are reimplemented:
the variance shrinkage follows limma 4 (the prior of `metagenomeseq()`'s
positive variances, whose degrees of freedom differ, by
`fitFDistUnequalDF1()`; the original `fitFDist()` when they are all
equal, and for `metagenomeseq_zig()`), so `metagenomeseq()`'s results
differ somewhat from metagenomeSeq's with limma 3.58 or earlier
(Bioconductor 3.18), which used `fitFDist()` throughout; with
`shrink_zero = TRUE` the penalized logistic regression is solved to
convergence, where glmnet stops about \\10^{-4}\\ away; the density mode
`smode`, which only fills in the variances of features refitted by the
fallback, is evaluated exactly rather than by R's binned approximation.
`NA`s in `counts` are an error. Not ported: `fitFeatureModel()`'s
permutation p-values (`B`), a user zero model and the mixed model of
`fitZig()`, and `fitTimeSeries()`.

**Agreement with metagenomeSeq.** Matched to metagenomeSeq 1.56.0 with
limma 4.0.0 and glmnet 5.2 on the package's `lungData` example and
simulated tables: the scaling, the exclusions, the positive and zero
fits, the shrunk variances, the adjustment factors, standard errors, log
fold changes and p-values of `fitFeatureModel()`, and `fitZig()`'s
weights \\z\\, coefficients, degrees of freedom, moderated t and
p-values, agree to about \\10^{-10}\\. The exceptions are fits that
don't converge in metagenomeSeq either: the zero part's logistic
regression of a feature present in every sample of a group, or in none
(whose coefficients diverge, and agree to about \\10^{-5}\\; they enter
the results only through `shrink_zero`'s \\\tau\\), and glmnet's
penalized logistic regressions with `shrink_zero = TRUE` (above).

**Computation.** Each feature is fitted on its own, in parallel; the
steps that pool features (the variance shrinkage, \\\tau\\, the EM's
zero model) run once, in a fixed order. Results are identical for any
number of `cpus`.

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

Paulson, J. N., Stine, O. C., Bravo, H. C., & Pop, M. (2013).
Differential abundance analysis for microbial marker-gene surveys.
*Nature Methods*, 10, 1200-1202.
[doi:10.1038/nmeth.2658](https://doi.org/10.1038/nmeth.2658)

Smyth, G. K. (2004). Linear models and empirical Bayes methods for
assessing differential expression in microarray experiments.
*Statistical Applications in Genetics and Molecular Biology*, 3(1),
Article 3.
[doi:10.2202/1544-6115.1027](https://doi.org/10.2202/1544-6115.1027)

Friedman, J., Hastie, T., & Tibshirani, R. (2010). Regularization paths
for generalized linear models via coordinate descent. *Journal of
Statistical Software*, 33(1), 1-22.
[doi:10.18637/jss.v033.i01](https://doi.org/10.18637/jss.v033.i01)

Weiss, S., Xu, Z. Z., Peddada, S., et al. (2017). Normalization and
microbial differential abundance strategies depend upon data
characteristics. *Microbiome*, 5, 27.
[doi:10.1186/s40168-017-0237-y](https://doi.org/10.1186/s40168-017-0237-y)

Hawinkel, S., Mattiello, F., Bijnens, L., & Thas, O. (2019). A broken
promise: microbiome differential abundance methods do not control the
false discovery rate. *Briefings in Bioinformatics*, 20, 210-221.
[doi:10.1093/bib/bbx104](https://doi.org/10.1093/bib/bbx104)

Mallick, H., Rahnavard, A., McIver, L. J., et al. (2021). Multivariable
association discovery in population-scale meta-omics studies. *PLoS
Computational Biology*, 17(11), e1009442.
[doi:10.1371/journal.pcbi.1009442](https://doi.org/10.1371/journal.pcbi.1009442)

Nearing, J. T., Douglas, G. M., Hayes, M. G., et al. (2022). Microbiome
differential abundance methods produce different results across 38
datasets. *Nature Communications*, 13, 342.
[doi:10.1038/s41467-022-28034-z](https://doi.org/10.1038/s41467-022-28034-z)

Yang, L., & Chen, J. (2022). A comprehensive evaluation of microbial
differential abundance analysis methods: current status and potential
solutions. *Microbiome*, 10, 130.
[doi:10.1186/s40168-022-01320-0](https://doi.org/10.1186/s40168-022-01320-0)

Wirbel, J., Essex, M., Forslund, S. K., & Zeller, G. (2024). A realistic
benchmark for differential abundance testing and confounder adjustment
in human microbiome studies. *Genome Biology*, 25, 247.
[doi:10.1186/s13059-024-03390-9](https://doi.org/10.1186/s13059-024-03390-9)

Pelto, J., Auranen, K., Kujala, J. V., & Lahti, L. (2025). Elementary
methods provide more replicable results in microbial differential
abundance analysis. *Briefings in Bioinformatics*, 26, bbaf130.
[doi:10.1093/bib/bbaf130](https://doi.org/10.1093/bib/bbaf130)

## See also

[`da_test()`](https://cmmr.github.io/ecodive/reference/da_test.md),
[`size_factors()`](https://cmmr.github.io/ecodive/reference/size_factors.md),
[`limma()`](https://cmmr.github.io/ecodive/reference/limma_voom.md),
[`deseq2()`](https://cmmr.github.io/ecodive/reference/deseq2.md),
[`da_sensitivity()`](https://cmmr.github.io/ecodive/reference/da_sensitivity.md),
[`plot.ecodive_metagenomeseq()`](https://cmmr.github.io/ecodive/reference/plot.ecodive_metagenomeseq.md).

## Examples

``` r
    set.seed(1)
    mu  <- exp(runif(60, 1, 5))
    x   <- matrix(rnbinom(20 * 60, mu = rep(mu, each = 20), size = 0.5), 20, 60)
    x[11:20, 1:6] <- x[11:20, 1:6] * 5
    colnames(x) <- paste0('f', 1:60)
    grp <- rep(c('control', 'case'), each = 10)

    res <- metagenomeseq(x, grp, cpus = 1)
    res
#> # A data.frame: 60 × 10
#> # metagenomeSeq (zero-inflated log-normal)
#>    feature  log_fc    se       z adj_factor p_value p_adjusted reject n_positive
#>    <chr>     <dbl> <dbl>   <dbl>      <dbl>   <dbl>      <dbl>  <lgl>      <int>
#>  1 f1       0.0104 0.742  0.0141      0.618   0.989      0.989  FALSE         15
#>  2 f2      -0.891  1.29  -0.689       0       0.491      0.989  FALSE         18
#>  3 f3      -2.03   1.31  -1.55        0       0.121      0.989  FALSE         19
#>  4 f4      -0.483  1.43  -0.339       0       0.735      0.989  FALSE         19
#>  5 f5       0.0448 0.906  0.0494      0.91    0.961      0.989  FALSE         12
#>  6 f6      -0.116  1.53  -0.076       0       0.939      0.989  FALSE         18
#>  7 f7       0.0897 1.51   0.0595      0       0.953      0.989  FALSE         19
#>  8 f8       0.041  0.782  0.0524      0.101   0.958      0.989  FALSE         16
#>  9 f9      -0.428  0.72  -0.595      -0.47    0.552      0.989  FALSE         15
#> 10 f10     -0.681  0.929 -0.732      -0.667   0.464      0.989  FALSE         11
#> # … 50 more rows
#> # … 1 more column: flag <chr>
#> # Use print(x, n = ...) to see more rows
#> # Attributes: method, contrast, n, norm, size_factors, norm_factors, tau,
#> #   df_prior, s2_prior, smode, alpha, p_adjust, log_base, mean
    plot(res)


    # The zero-inflated Gaussian model (fitZig()).
    zig <- metagenomeseq_zig(x, groups = grp, cpus = 1)
    zig
#> # A data.frame: 60 × 10
#> # metagenomeSeq (zero-inflated Gaussian)
#>    feature covariate    log2_fc    se       t df_total p_value p_adjusted reject
#>    <chr>   <chr>          <dbl> <dbl>   <dbl>    <dbl>   <dbl>      <dbl>  <lgl>
#>  1 f1      groupcontrol  -0.373 0.829 -0.45       25.2 0.657        0.998  FALSE
#>  2 f2      groupcontrol  -1.73  0.89  -1.94       27.8 0.0623       0.935  FALSE
#>  3 f3      groupcontrol  -2.79  0.958 -2.92       28.8 0.00677      0.276  FALSE
#>  4 f4      groupcontrol  -0.369 1.03  -0.359      28.7 0.722        0.998  FALSE
#>  5 f5      groupcontrol  -0.509 1     -0.509      22.9 0.616        0.998  FALSE
#>  6 f6      groupcontrol  -0.985 1.23  -0.799      27.8 0.431        0.998  FALSE
#>  7 f7      groupcontrol   0.089 1.13   0.0788     28.8 0.938        0.998  FALSE
#>  8 f8      groupcontrol  -0.104 1.16  -0.0901     26.2 0.929        0.998  FALSE
#>  9 f9      groupcontrol   0.368 0.751  0.49       25   0.628        0.998  FALSE
#> 10 f10     groupcontrol   0.316 1.02   0.308      22.2 0.761        0.998  FALSE
#> # … 50 more rows
#> # … 1 more column: n_effective <dbl>
#> # Use print(x, n = ...) to see more rows
#> # Attributes: method, formula, groups, design, norm_factors, lib_size,
#> #   zero_coef, n_iters, converged, df_prior, s2_prior, s2_post, df_residual,
#> #   mean, alpha, p_adjust, log_base
```
