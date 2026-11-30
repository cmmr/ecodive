# Negative Binomial Models for Differential Abundance (DESeq2)

Tests each feature for differential abundance with DESeq2 (Love, Huber &
Anders 2014): a negative binomial generalized linear model per feature,
with sample size factors and a dispersion shrunk towards a trend shared
by all features; Wald or likelihood ratio tests, outlier handling by
Cook's distances, and independent filtering. Optionally, log fold
changes shrunk with a heavy-tailed prior (apeglm's, Zhu et al. 2019).

## Usage

``` r
deseq2(
  counts,
  formula = NULL,
  data = NULL,
  groups = NULL,
  contrast = NULL,
  margin = 1L,
  norm = "rle_poscounts",
  fit_type = "parametric",
  cooks = TRUE,
  refit_outliers = TRUE,
  min_replicates = 7L,
  independent_filter = TRUE,
  alpha = 0.05,
  p_adjust = "BH",
  test = "wald",
  reduced = NULL,
  lfc_threshold = 0,
  alternative = "two.sided",
  shrink = "none",
  cpus = n_cpus()
)
```

## Arguments

- counts:

  A numeric matrix of counts (samples \\\times\\ features), or any of
  the objects listed under **Input Types**. Whole numbers only: DESeq2
  models counts, not proportions or normalized values. Features that are
  zero in every sample get `NA` results.

- formula:

  The model, a one-sided formula over the columns of `data`, such as
  `~ status + age`, or the same as a string. Every factor (and character
  or logical column) is coded with treatment contrasts, its first level
  (in sorted order, or a factor's own order) the reference, as DESeq2
  does. Fixed effects only. `NULL` (the default) is `~ groups`.

- data:

  A data frame of sample metadata, with the variables of `groups` or
  `formula`. Its rows are matched to the samples of `counts` by name
  when both have names, else by position.

- groups:

  The term of interest (a fixed effect): with `formula`, the name of one
  of its terms (the one
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html) shows by
  default); alone, the name of a column of `data` or a vector with one
  value per sample, and the model is `~ groups`.

- contrast:

  `NULL` (the default) for a row per feature and design column (every
  one but the intercept), or `c(treatment, reference)`: two levels of a
  factor of `formula` (`groups`, if it is one), for a row per feature
  with the log2 fold change of `treatment` over `reference` (DESeq2's
  `results(contrast = c(var, treatment, reference))`).

- margin:

  The margin containing samples. `1` if samples are rows, `2` if samples
  are columns. Ignored when `counts` is a special object class (e.g.
  `phyloseq`). Default: `1`

- norm:

  The size factors: `'rle_poscounts'` (the default; DESeq2's
  `type = "poscounts"`, which works when every feature has zeros, as in
  most microbiome tables), `'rle'` (DESeq2's default median of ratios,
  `type = "ratio"`, which needs a feature that is non-zero in every
  sample), `'iterate'` (DESeq2's `type = "iterate"`), any other size
  factor of
  [`size_factors()`](https://cmmr.github.io/ecodive/reference/size_factors.md)
  (`'css'`, `'tmm'`, `'gmpr'`), or a vector of positive size factors,
  one per sample.

- fit_type:

  The trend of the dispersions on the mean: `'parametric'` (the default;
  \\a_0 + a_1 / \mu\\) or `'mean'` (a constant). See **Dispersions**.

- cooks:

  `TRUE` (the default) to give a feature with an outlying count (by
  Cook's distance; see **Outliers**) the p-value `NA`.

- refit_outliers:

  `TRUE` (the default) to replace the outlying counts of samples in
  cells (design rows) with at least `min_replicates` samples and refit
  those features.

- min_replicates:

  The smallest cell in which outliers are replaced (DESeq2's
  `minReplicatesForReplace`). Default `7`; `Inf` for none.

- independent_filter:

  `TRUE` (the default) to filter the features by their mean normalized
  count before adjusting the p-values (see **Independent filtering**).

- alpha:

  The significance level behind `reject`, which also sets the target of
  the independent filtering (so it changes `p_adjusted` too). Default
  `0.05`, as ecodive's other methods (DESeq2's `results()` uses `0.1`).

- p_adjust:

  How to adjust the p-values over features, per covariate: `'BH'` (the
  default, as DESeq2) or any other method of
  [`stats::p.adjust()`](https://rdrr.io/r/stats/p.adjust.html). `NA`
  p-values are left out of the family.

- test:

  `'wald'` (the default) for Wald tests of each coefficient (or the
  contrast), or `'lrt'` for a likelihood ratio test of `formula` against
  `reduced`.

- reduced:

  For `test = 'lrt'`: the reduced model, a formula nested in `formula`,
  such as `~ 1` or `~ age`.

- lfc_threshold:

  A log2 fold change threshold for the Wald tests (DESeq2's
  `lfcThreshold`): see `alternative`. Default `0`.

- alternative:

  The alternative hypothesis of the Wald tests, for a log2 fold change
  \\\beta\\ and `lfc_threshold` \\t\\: `'two.sided'` (the default;
  \\\|\beta\| \> t\\, DESeq2's `"greaterAbs"`), `'equivalence'`
  (\\\|\beta\| \< t\\, `"lessAbs"`), `'greater'` (\\\beta \> t\\) or
  `'less'` (\\\beta \< -t\\).

- shrink:

  `'none'` (the default) or `'apeglm'`, to add log fold changes shrunk
  with apeglm's adaptive Cauchy prior (see **Shrinkage**). The tests are
  unchanged.

- cpus:

  How many parallel processing threads should be used. The default,
  [`n_cpus()`](https://cmmr.github.io/ecodive/reference/n_cpus.md), is
  the CPU cores this R process may use, within any limits set on it.
  Results are the same for any `cpus`.

## Value

A data frame of class `c('ecodive_deseq2', 'data.frame')` with a row per
feature and covariate (every design column but the intercept; one per
feature with `contrast` or `test = 'lrt'`), in the order of `counts`:

- `feature`: the feature's name, or its index as text.

- `covariate`: the design column, as
  [`stats::model.matrix()`](https://rdrr.io/r/stats/model.matrix.html)
  names it (`'statussick'`, `'age'`); with `contrast`, such as
  `'status: sick vs healthy'`; with `test = 'lrt'`, the terms of
  `formula` that `reduced` drops (such as `'status'`).

- `base_mean`: the mean of the feature's normalized counts.

- `log2_fc`: the log2 fold change (the maximum likelihood estimate of
  the coefficient, or of the contrast). With `test = 'lrt'`, of the last
  design column that `reduced` drops (or of `contrast`).

- `lfc_se`: its standard error.

- `stat`: the Wald statistic, or the likelihood ratio statistic.

- `p_value`: its p-value; `NA` for features flagged by Cook's distance
  and those zero everywhere.

- `p_adjusted`: adjusted with `p_adjust`, per covariate; `NA` also for
  the features below the independent filter's threshold.

- `reject`: `p_adjusted < alpha` (`FALSE` where `NA`).

- With `shrink = 'apeglm'`: `log2_fc_shrunk` and `lfc_se_shrunk`, the
  posterior mode and standard deviation (log2).

Attributes: `method` (`'deseq2'`), `formula`, `groups` (the term of
interest, or `NULL`), `contrast`, `design` (the model matrix), `norm`,
`size_factors` (named by sample), `fit_type` (the trend used: it may
have fallen back to `'mean'`), `trend` (its coefficients `c(a0, a1)`, or
`c(mean = )`), `prior_var` (the prior variance of the log dispersions),
`test`, `alpha`, `p_adjust`, `filter_threshold` (per covariate, the base
mean below which features were filtered; `NA` without filtering),
`log_base` (`2`), with `shrink`, `shrink_scale` (the Cauchy prior's
scale, natural log, per covariate), and per feature (named by feature):
`dispersion` (the final dispersion), `disp_gene` (gene-wise),
`disp_trend`, `disp_map`, `disp_outlier` (kept its gene-wise
dispersion), `cooks_outlier` (p-value set to `NA`), `refitted` (outliers
replaced), `converged` and `mean` (the log2 base mean).
[`plot()`](https://rdrr.io/r/graphics/plot.default.html) draws volcano,
MA, forest, rank and dispersion plots of them
([`plot.ecodive_deseq2()`](https://cmmr.github.io/ecodive/reference/plot.ecodive_deseq2.md)).

## Details

**The model.** The counts \\K\_{ij}\\ of feature \\i\\ in sample \\j\\
are negative binomial with mean \\\mu\_{ij} = s_j q\_{ij}\\ and variance
\\\mu\_{ij} + \alpha_i \mu\_{ij}^2\\, with \\\log q\_{ij} = x_j^\top
\beta_i\\: \\s_j\\ is the sample's size factor (`norm`), \\\alpha_i\\
the feature's dispersion, and the coefficients \\\beta_i\\ (reported in
log2) are log fold changes. Size factors make this a relative
(compositional) analysis, like ecodive's other DA methods, with no
further compositional correction. The default `'rle_poscounts'` is the
median ratio of each sample's positive counts to the features' geometric
means over their positive counts (the DESeq2 vignette's advice for
microbiome data, from phyloseq's).

**Dispersions.** Each feature's gene-wise dispersion maximizes the
Cox-Reid adjusted profile likelihood (McCarthy et al. 2012). A trend on
the mean normalized count \\\bar\mu\\ is fitted to them, either \\a_0 +
a_1 / \bar\mu\\ by a gamma GLM with identity link, refitted without the
features whose ratio to the fit is below \\10^{-4}\\ or at least 15
(`'parametric'`; if that fails, `'mean'` is used, with a warning), or
their 0.1%-trimmed mean (`'mean'`). The final (MAP) dispersion adds a
normal prior on \\\log \alpha\\ around the trend, whose variance is the
squared MAD of the log residuals less their expected sampling variance
\\\psi_1((n - p)/2)\\ (at least 0.25). Features more than two residual
SDs above the trend keep their gene-wise dispersion.

**Tests.** The coefficients are fitted by iteratively reweighted least
squares, with a tiny ridge penalty (\\10^{-6}\\ per log2 coefficient) as
DESeq2's. The Wald test divides each log2 fold change by its standard
error; with `lfc_threshold`, it tests against that threshold. The
likelihood ratio test compares the deviances of `formula` and `reduced`,
fitted with the same dispersions, to a \\\chi^2\\ distribution with the
difference in their number of columns as degrees of freedom.

**Outliers.** Cook's distances measure each count's influence on its
feature's fit, against a robust dispersion. A feature whose largest
distance (over samples in cells, distinct rows of the design, with at
least 3 samples) exceeds the 0.99 quantile of \\F(p, n - p)\\ gets the
p-value `NA`, unless at least 3 samples count more than the sample with
that distance. With `refit_outliers`, outlying counts of samples in
cells with at least `min_replicates` samples are first replaced by the
feature's 20%-trimmed mean of normalized counts times the size factor,
and the feature is refitted (with the trend and prior already fitted);
only the other cells' samples then count for `NA`.

**Independent filtering.** Features with a low mean normalized count
rarely reach significance. At 50 quantiles of the base means, the number
of rejections at `alpha` is counted after adjusting the p-values of the
features above the quantile; the threshold is the lowest whose count is
within one residual standard deviation of the maximum of a
[`stats::lowess()`](https://rdrr.io/r/stats/lowess.html) fit to those
counts (Bourgon et al. 2010). Features below it get `p_adjusted = NA`.
ecodive also filters this way with a `p_adjust` other than BH.

**Shrinkage.** With `shrink = 'apeglm'`, each covariate's coefficient
(or the contrast's, as the coefficient of the design releveled to its
reference) gets a Cauchy prior with scale \\\min(\sqrt{A}, 1)\\, \\A\\
the maximum likelihood variance of the true effects given the MLEs and
their standard errors; the other coefficients get \\N(0, 15^2)\\. The
shrunk log2 fold change is the posterior mode, its standard error the
posterior SD from the observed information. These are better estimates
of effect sizes for ranking and plotting; the tests stay on the MLEs, as
DESeq2 recommends.

**Benchmarks.** DESeq2 is the most used count model for microbiome data,
but in benchmarks on real data it was among the most sensitive and least
consistent methods (Pelto et al. 2025, where 10.5% of its unadjusted
p-values fell below 0.05 with permuted labels), did not control false
discoveries (Wirbel et al. 2024; also Weiss et al. 2017, Hawinkel et al.
2019), and was intermediate in Nearing et al. (2022). Check its findings
with
[`da_sensitivity()`](https://cmmr.github.io/ecodive/reference/da_sensitivity.md)
and with the plain tests
([`da_wilcoxon()`](https://cmmr.github.io/ecodive/reference/da_wilcoxon.md),
[`da_lm()`](https://cmmr.github.io/ecodive/reference/da_wilcoxon.md)).

**Differences from DESeq2 and PyDESeq2.** Written from DESeq2 1.42.1's
documentation and the outputs of DESeq2 and PyDESeq2 0.6.0 (their code
was not read). Given the same dispersions, coefficients, standard
errors, statistics, p-values, Cook's distances and the independent
filter equal DESeq2's to rounding. Otherwise:

- Dispersions are solved to full precision. DESeq2's line search and
  PyDESeq2's optimizer stop short (DESeq2's gene-wise estimates are
  often 1e-4 to 10% from the optimum), so ecodive's dispersions, and all
  that follows, differ slightly; their likelihood is never lower.

- When the parametric trend fails, ecodive uses `'mean'`; DESeq2 a local
  regression (locfit), which ecodive doesn't offer.

- With 3 or fewer residual degrees of freedom, DESeq2 estimates the
  prior variance by simulation; ecodive by maximum likelihood under the
  same model (with a warning). The two differ slightly.

- Where IRLS fails (DESeq2 then uses
  [`optim()`](https://rdrr.io/r/stats/optim.html)), ecodive maximizes
  the penalized likelihood by Newton steps, to full precision; DESeq2's
  leverages for those features (and so their Cook's distances) are not
  those of its final fit, ecodive's are.

- With `test = 'lrt'`, `log2_fc` is that of the last design column that
  `reduced` drops; DESeq2 reports the design's last coefficient (the
  same when the tested term comes last in `formula`).

- Shrinkage: the prior scale is solved exactly (apeglm finds it to about
  1e-4), and the posterior mode to full precision; refitted features use
  their replaced counts (DESeq2's `lfcShrink()` uses the original
  counts); a contrast may be shrunk. Not offered: DESeq2's
  `type = "normal"` and `"ashr"` shrinkage.

- `norm = 'iterate'` follows DESeq2's description (alternating
  intercept-only dispersions and a likelihood of the best-fitting 95% of
  features), solved to full precision; DESeq2's factors differ by about
  1e-3.

- Every covariate is reported at once; `alpha` defaults to 0.05; the
  default `norm` is `'rle_poscounts'`. Not offered: `fitType = "local"`
  or `"glmGamPoi"`, the VST and rlog transforms, observation weights,
  and per-sample normalization factors.

**Computation.** The table is read by feature from its sparse form, and
every feature's fits run in C, threaded over features (`cpus`); results
are identical for any number of threads.

## Same names in other packages

None known: DESeq2's own entry point is `DESeq()`, PyDESeq2's
`DeseqDataSet.deseq2()`.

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

Love, M. I., Huber, W., & Anders, S. (2014). Moderated estimation of
fold change and dispersion for RNA-seq data with DESeq2. *Genome
Biology*, 15, 550.
[doi:10.1186/s13059-014-0550-8](https://doi.org/10.1186/s13059-014-0550-8)

Muzellec, B., Teleńczuk, M., Cabeli, V., & Andreux, M. (2023). PyDESeq2:
a python package for bulk RNA-seq differential expression analysis.
*Bioinformatics*, 39(9), btad547.
[doi:10.1093/bioinformatics/btad547](https://doi.org/10.1093/bioinformatics/btad547)

McCarthy, D. J., Chen, Y., & Smyth, G. K. (2012). Differential
expression analysis of multifactor RNA-Seq experiments with respect to
biological variation. *Nucleic Acids Research*, 40, 4288-4297.
[doi:10.1093/nar/gks042](https://doi.org/10.1093/nar/gks042)

Zhu, A., Ibrahim, J. G., & Love, M. I. (2019). Heavy-tailed prior
distributions for sequence count data: removing the noise and preserving
large differences. *Bioinformatics*, 35, 2084-2092.
[doi:10.1093/bioinformatics/bty895](https://doi.org/10.1093/bioinformatics/bty895)

Bourgon, R., Gentleman, R., & Huber, W. (2010). Independent filtering
increases detection power for high-throughput experiments. *PNAS*, 107,
9546-9551.
[doi:10.1073/pnas.0914005107](https://doi.org/10.1073/pnas.0914005107)

Cleveland, W. S. (1979). Robust locally weighted regression and
smoothing scatterplots. *Journal of the American Statistical
Association*, 74, 829-836.
[doi:10.1080/01621459.1979.10481038](https://doi.org/10.1080/01621459.1979.10481038)

McMurdie, P. J., & Holmes, S. (2014). Waste not, want not: why rarefying
microbiome data is inadmissible. *PLoS Computational Biology*, 10,
e1003531.
[doi:10.1371/journal.pcbi.1003531](https://doi.org/10.1371/journal.pcbi.1003531)

Weiss, S., Xu, Z. Z., Peddada, S., et al. (2017). Normalization and
microbial differential abundance strategies depend upon data
characteristics. *Microbiome*, 5, 27.
[doi:10.1186/s40168-017-0237-y](https://doi.org/10.1186/s40168-017-0237-y)

Hawinkel, S., Mattiello, F., Bijnens, L., & Thas, O. (2019). A broken
promise: microbiome differential abundance methods do not control the
false discovery rate. *Briefings in Bioinformatics*, 20, 210-221.
[doi:10.1093/bib/bbx104](https://doi.org/10.1093/bib/bbx104)

Nearing, J. T., Douglas, G. M., Hayes, M. G., et al. (2022). Microbiome
differential abundance methods produce different results across 38
datasets. *Nature Communications*, 13, 342.
[doi:10.1038/s41467-022-28034-z](https://doi.org/10.1038/s41467-022-28034-z)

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
[`linda()`](https://cmmr.github.io/ecodive/reference/linda.md),
[`da_sensitivity()`](https://cmmr.github.io/ecodive/reference/da_sensitivity.md),
[`plot.ecodive_deseq2()`](https://cmmr.github.io/ecodive/reference/plot.ecodive_deseq2.md).

## Examples

``` r
    # Counts with a dispersion trend, 5 features 4x higher in 'case'.
    set.seed(1)
    mu  <- exp(runif(60, 2, 7))
    x   <- matrix(rnbinom(12 * 60, mu = rep(mu, each = 12),
                          size = rep(1 / (0.05 + 2 / mu), each = 12)), 12, 60)
    x[7:12, 1:5] <- x[7:12, 1:5] * 4
    meta <- data.frame(trt = rep(c('ctrl', 'case'), each = 6))

    deseq2(x, groups = 'trt', data = meta, cpus = 1)
#> # A data.frame: 60 × 9
#> # DESeq2
#>    feature covariate base_mean log2_fc lfc_se    stat  p_value p_adjusted reject
#>    <chr>   <chr>         <dbl>   <dbl>  <dbl>   <dbl>    <dbl>      <dbl>  <lgl>
#>  1 1       trtctrl       72.2  -2.07    0.319  -6.48  9.15e-11   1.37e-09   TRUE
#>  2 2       trtctrl      116    -2.29    0.242  -9.44  3.65e-21   1.09e-19   TRUE
#>  3 3       trtctrl      322    -1.73    0.227  -7.6   3.05e-14   6.09e-13   TRUE
#>  4 4       trtctrl     1510    -1.8     0.167 -10.8    4.5e-27    2.7e-25   TRUE
#>  5 5       trtctrl       45.5  -1.66    0.344  -4.82  1.41e-06    1.7e-05   TRUE
#>  6 6       trtctrl      639     0.0991  0.222   0.445    0.656      0.887  FALSE
#>  7 7       trtctrl      721    -0.11    0.22   -0.501    0.616      0.887  FALSE
#>  8 8       trtctrl      198     0.0687  0.194   0.355    0.723      0.887  FALSE
#>  9 9       trtctrl      161     0.0569  0.235   0.242    0.809      0.887  FALSE
#> 10 10      trtctrl        9.31 -0.212   0.561  -0.378    0.705      0.887  FALSE
#> # … 50 more rows
#> # Use print(x, n = ...) to see more rows
#> # Attributes: method, formula, groups, design, norm, size_factors, fit_type,
#> #   trend, prior_var, test, alpha, p_adjust, filter_threshold, log_base,
#> #   dispersion, disp_gene, disp_trend, disp_map, disp_outlier, cooks_outlier,
#> #   refitted, converged, mean

    # The same with shrunk log fold changes, and a likelihood ratio test.
    res <- deseq2(x, groups = 'trt', data = meta, shrink = 'apeglm', cpus = 1)
    head(res$log2_fc_shrunk)
#> [1] -1.96945020 -2.23897127 -1.67133281 -1.77440971 -1.51971518  0.07606807
    deseq2(x, ~ trt, meta, test = 'lrt', reduced = ~ 1, cpus = 1)
#> # A data.frame: 60 × 9
#> # DESeq2
#>    feature covariate base_mean log2_fc lfc_se     stat  p_value p_adjusted
#>    <chr>   <chr>         <dbl>   <dbl>  <dbl>    <dbl>    <dbl>      <dbl>
#>  1 1       trt           72.2  -2.07    0.319  40.2    2.34e-10   3.51e-09
#>  2 2       trt          116    -2.29    0.242  85.1    2.87e-20   8.61e-19
#>  3 3       trt          322    -1.73    0.227  55      1.18e-13   2.35e-12
#>  4 4       trt         1510    -1.8     0.167 110      1.15e-25   6.89e-24
#>  5 5       trt           45.5  -1.66    0.344  22.7     1.9e-06   2.28e-05
#>  6 6       trt          639     0.0991  0.222   0.198     0.656      0.887
#>  7 7       trt          721    -0.11    0.22    0.251     0.616      0.887
#>  8 8       trt          198     0.0687  0.194   0.126     0.723      0.887
#>  9 9       trt          161     0.0569  0.235   0.0584    0.809      0.887
#> 10 10      trt            9.31 -0.212   0.561   0.143     0.706      0.887
#> # … 50 more rows
#> # … 1 more column: reject <lgl>
#> # Use print(x, n = ...) to see more rows
#> # Attributes: method, formula, design, norm, size_factors, fit_type, trend,
#> #   prior_var, test, alpha, p_adjust, filter_threshold, log_base, dispersion,
#> #   disp_gene, disp_trend, disp_map, disp_outlier, cooks_outlier, refitted,
#> #   converged, mean
```
