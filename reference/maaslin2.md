# Multivariable Association with Linear Models (MaAsLin 2)

Fits, for each feature, a linear model of its normalized and transformed
abundance on the covariates of a model (Mallick et al. 2021), after
filtering out rare and constant features, and adjusts the coefficients'
p-values together. With the defaults, the model is of \\\log_2\\
relative abundance, zeros replaced by half the feature's smallest
non-zero proportion. A port of Maaslin2 1.28.0's linear models.

## Usage

``` r
maaslin2(
  counts,
  formula = NULL,
  data = NULL,
  groups = NULL,
  margin = 1L,
  norm = "percent",
  transform = "log",
  analysis_method = "lm",
  min_abundance = 0,
  min_prevalence = 0.1,
  min_variance = 0,
  standardize = TRUE,
  alpha = 0.05,
  p_adjust = "holm",
  cpus = n_cpus()
)
```

## Arguments

- counts:

  A numeric matrix of non-negative abundances (samples \\\times\\
  features), counts or proportions, or any of the objects listed under
  **Input Types**. Negative values are allowed only with `norm = 'none'`
  and `transform = 'none'` or `'ast'`.

- formula:

  The model, a one-sided formula over the columns of `data`, such as
  `~ status + age`, or the same as a string. Anything
  [`stats::model.matrix()`](https://rdrr.io/r/stats/model.matrix.html)
  accepts may be used. Every factor (and character or logical column) is
  coded with treatment contrasts, its first level (in sorted order, or a
  factor's own order) the reference. One random intercept may be added,
  as in lme4: `~ status + age + (1 | subject)` (see **Repeated
  measures**). `NULL` (the default) is `~ groups`.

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

- margin:

  The margin containing samples. `1` if samples are rows, `2` if samples
  are columns. Ignored when `counts` is a special object class (e.g.
  `phyloseq`). Default: `1`

- norm:

  How the kept features are normalized (MaAsLin 2's `normalization`):
  `'percent'` (the default; each sample's values divided by its total
  over the kept features, MaAsLin 2's `'TSS'`), `'clr'` (MaAsLin 2's
  `'CLR'`: \\\ln(x + 1)\\ minus its mean over the sample's kept
  features), `'css'` (MaAsLin 2's `'CSS'`: metagenomeSeq's
  cumulative-sum scaling, with `cumNormStat()`'s percentile, as
  `MRcounts(norm = TRUE)`), `'tmm'` (MaAsLin 2's `'TMM'`: each sample
  divided by its edgeR TMM effective library size and multiplied by
  their mean), or `'none'`. CSS and TMM are computed over the kept
  features, as
  [`size_factors()`](https://cmmr.github.io/ecodive/reference/size_factors.md)
  computes them, so a sample without counts in those is an error.

- transform:

  The transform of the normalized values (MaAsLin 2's `transform`):
  `'log'` (the default): \\\log_2\\, each feature's zeros replaced first
  by half its smallest positive value; `'logit'`: \\\ln(x / (1 - x))\\,
  with 0 for values of 0 or 1; `'ast'`: the arcsine square root,
  \\\mathrm{sign}(x) \arcsin\sqrt{\|x\|}\\; or `'none'`. `'logit'` and
  `'ast'` need `norm = 'percent'` or `'none'` (and values between 0 and
  1, or -1 and 1); `'log'` can't be used with `norm = 'clr'`.

- analysis_method:

  The per-feature model: `'lm'` (the default and only choice; MaAsLin
  2's `'LM'`). MaAsLin 2's count models (`'cplm'`, `'negbin'`, `'zinb'`)
  aren't ported (see **Details**).

- min_abundance, min_prevalence:

  A feature is tested only when more than `min_prevalence` (a
  proportion) of the samples have a value above `min_abundance`, in
  `counts` as given. Defaults `0` and `0.1`, as MaAsLin 2: present in
  more than 10% of the samples.

- min_variance:

  A feature is tested only when the variance of its values in `counts`
  (over the samples) is above this. Default `0`, as MaAsLin 2: constant
  features are left out.

- standardize:

  `TRUE` (the default, as MaAsLin 2) to centre and scale every numeric
  variable of `formula` to unit standard deviation before fitting, so
  that their coefficients are per standard deviation; `FALSE` for
  coefficients per unit.

- alpha:

  The significance level for `reject` (MaAsLin 2's `max_significance`).
  Default `0.05` (MaAsLin 2: `0.25`).

- p_adjust:

  How to adjust the p-values for testing many features and covariates:
  any method of
  [`stats::p.adjust()`](https://rdrr.io/r/stats/p.adjust.html)
  (`'holm'`, the default, as ecodive's other DA methods; `'BH'`, as
  MaAsLin 2; `'hochberg'`, `'hommel'`, `'bonferroni'`, `'BY'`, `'fdr'`,
  `'none'`). Every feature's and covariate's p-value is adjusted
  together, as one family.

- cpus:

  How many parallel processing threads should be used. The default,
  [`n_cpus()`](https://cmmr.github.io/ecodive/reference/n_cpus.md), is
  the CPU cores this R process may use, within any limits set on it.
  Results are the same for any `cpus`.

## Value

A data frame of class `c('ecodive_maaslin2', 'data.frame')` with a row
per feature and covariate (every design column but the intercept), in
the order of `counts`:

- `feature`, `covariate`: the feature's name (or its index as text), and
  the design column, as
  [`stats::model.matrix()`](https://rdrr.io/r/stats/model.matrix.html)
  names it (`'statusmoderate'`, `'age'`).

- `coef`, `se`: the coefficient, in units of the transformed abundance
  (log2 fold change in relative abundance, with the defaults), and its
  standard error.

- `dof`: its degrees of freedom: the residual's, or with a random
  intercept Satterthwaite's.

- `n`: the number of samples; `n_nonzero`: those where the feature's
  value is above 0 (MaAsLin 2's `N` and `N.not.zero`).

- `p_value`, `p_adjusted`: the t-test's p-value and its adjustment
  (MaAsLin 2's `pval` and `qval`).

- `reject`: `TRUE` when `p_adjusted` is at most `alpha`.

- `flag`: why a feature has no results, or `NA`:
  `'Filtered: min_prevalence'`, `'Filtered: min_variance'` (left out by
  the filters, before normalizing), `'All values are the same'`
  (constant after transforming), `'The mixed model did not converge'`,
  or `'Aliased: a combination of other design columns'`.

Values that can't be estimated are `NaN`. Attributes: `method`
(`'maaslin2'`), `formula`, `groups` (the term of interest, or `NULL`),
`design` (the model matrix, standardized), `random` (with a random
intercept: its grouping variable), `norm`, `transform`,
`analysis_method`, `alpha`, `p_adjust`, `filters` (the values of
`min_abundance`, `min_prevalence` and `min_variance`), `log_base` (of
the coefficients: `2` with `transform = 'log'`, `exp(1)` with `'logit'`,
or with `norm = 'clr'` and `transform = 'none'`; else `NA`), and per
feature (named by feature, `NaN` for those filtered out) `mean` (its
mean transformed abundance), `prevalence` (the proportion of samples
where its value is above 0), `resid_sd` (the model's residual standard
deviation) and, with a random intercept, `random_sd` (the random
intercepts' standard deviation).
[`plot()`](https://rdrr.io/r/graphics/plot.default.html) draws volcano,
MA, forest and rank plots
([`plot.ecodive_maaslin2()`](https://cmmr.github.io/ecodive/reference/plot.ecodive_maaslin2.md)).

## Details

**The steps**, as MaAsLin 2's:

1.  **Filter**: features present (above `min_abundance`) in too few
    samples, or with too little variance, are set aside. They are
    reported with a `flag` and no results, and take no part in the
    normalization or the adjustment.

2.  **Normalize** the kept features (`norm`).

3.  **Standardize** the numeric covariates (`standardize`).

4.  **Transform** each feature (`transform`).

5.  **Fit** each feature's linear model to `formula` by least squares,
    over all the samples, and test each coefficient with a t-test on the
    residual degrees of freedom (as MaAsLin 2's
    `glm(family = 'gaussian')`).

6.  **Adjust** every feature's and covariate's p-value together
    (`p_adjust`).

With the defaults, a coefficient is the change in \\\log_2\\ of the
feature's proportion of each sample per unit of the covariate (per
standard deviation of a numeric one), or between a factor's level and
its reference: a \\\log_2\\ fold change of relative abundance, with
zeros replaced.

**Repeated measures.** With `(1 | id)` in `formula`, each feature's
model gets a random intercept for each value of `id` (a subject, say).
It is a linear mixed model fitted by restricted maximum likelihood
(REML), as MaAsLin 2's `lmerTest::lmer()`, with Satterthwaite's degrees
of freedom; ecodive finds the REML optimum exactly (see
[`linda()`](https://cmmr.github.io/ecodive/reference/linda.md)), where
lme4's optimizer stops a little short, so results differ from MaAsLin
2's by about \\10^{-6}\\.

**What the benchmarks say.** MaAsLin 2's default linear model (TSS +
LOG) is among the better-behaved DA methods in realistic benchmarks:
Pelto et al. (2025) found it among the most replicable and sensitive
over 69 gut datasets, Wirbel et al. (2024) found the equivalent linear
model to control the false discovery rate (FDR) with confounders, and
Nearing et al. (2022) found its results among the most consistent across
38 datasets. But it models **relative** abundance with no compositional
correction, so its FDR rises when many features change in the same
direction (Yang & Chen 2022).
[`maaslin3()`](https://cmmr.github.io/ecodive/reference/maaslin3.md)
(whose median comparison is that correction),
[`linda()`](https://cmmr.github.io/ecodive/reference/linda.md) and
[`da_sensitivity()`](https://cmmr.github.io/ecodive/reference/da_sensitivity.md)
are alternatives or checks. MaAsLin 2's count models (`CPLM`, `NEGBIN`,
`ZINB`) inflated the FDR in its own benchmark (above 75% in some
settings; Mallick et al. 2021), and aren't ported.

**Differences from Maaslin2.** The results are those of Maaslin2 1.28.0
(to about \\10^{-10}\\, or \\10^{-6}\\ with a random intercept), except
that:

- Every feature is reported: those filtered out, and those that can't be
  fitted, with `NaN` and a `flag`. MaAsLin 2 leaves out the filtered
  ones; a feature constant after its transform gets its numerical noise
  as results there.

- A mixed model that doesn't converge is flagged (with `NaN` results).
  MaAsLin 2 reports lme4's fit, and logs any warning it gives (such as
  lme4's for covariates on very different scales).

- `p_adjust` defaults to `'holm'` and `alpha` to `0.05` (MaAsLin 2:
  `'BH'` and `0.25`).

- Factor levels: a factor's own order, else sorted in the C locale, the
  first level the reference; there is no `reference` argument (make the
  variable a factor with its levels in order). MaAsLin 2 sorts in the
  session's locale, and needs `reference` for a variable of more than
  two levels that isn't a factor.

- Missing values in `data` are an error (MaAsLin 2 leaves those samples
  out of each fit).

- Of random effects, one random intercept, `(1 | id)`; MaAsLin 2 takes
  several.

- `transform = 'log'` with `norm = 'clr'` is an error (MaAsLin 2 takes
  \\\log_2\\ of negative CLR values, so every fit fails), as is
  `'logit'` of values above 1 (MaAsLin 2 then reads values as
  percentages).

- The result is one data frame in the order of `counts`, with the design
  column in `covariate` (MaAsLin 2: sorted by q-value, with the variable
  and its level in `metadata` and `value`; for a factor, `covariate` is
  the variable's name followed by the level).

- Not ported: the count models, the plots, files and logs,
  `save_models`, residuals, fitted values and random effects, and
  reading tables from files.

**Computation.** The table is read by feature from its sparse form, the
design decomposed once, and the features fitted in parallel C, each from
its own values, so results are identical for any number of `cpus`.

## Same names in other packages

Maaslin2 (Bioconductor) has `Maaslin2()`, the original.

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

Pelto, J., Auranen, K., Kujala, J. V., & Lahti, L. (2025). Elementary
methods provide more replicable results in microbial differential
abundance analysis. *Briefings in Bioinformatics*, 26(2), bbaf130.
[doi:10.1093/bib/bbaf130](https://doi.org/10.1093/bib/bbaf130)

Wirbel, J., Essex, M., Forslund, S. K., & Zeller, G. (2024). A realistic
benchmark for differential abundance testing and confounder adjustment
in human microbiome studies. *Genome Biology*, 25, 247.
[doi:10.1186/s13059-024-03390-9](https://doi.org/10.1186/s13059-024-03390-9)

Kuznetsova, A., Brockhoff, P. B., & Christensen, R. H. B. (2017).
lmerTest package: tests in linear mixed effects models. *Journal of
Statistical Software*, 82(13), 1-26.
[doi:10.18637/jss.v082.i13](https://doi.org/10.18637/jss.v082.i13)

## See also

[`da_test()`](https://cmmr.github.io/ecodive/reference/da_test.md),
[`maaslin3()`](https://cmmr.github.io/ecodive/reference/maaslin3.md),
[`da_lm()`](https://cmmr.github.io/ecodive/reference/da_wilcoxon.md),
[`linda()`](https://cmmr.github.io/ecodive/reference/linda.md),
[`da_sensitivity()`](https://cmmr.github.io/ecodive/reference/da_sensitivity.md).

## Examples

``` r
    # 40 samples, 30 features; f1 to f4 are more abundant in group b.
    set.seed(1)
    x <- matrix(rpois(40 * 30, 8) * rbinom(40 * 30, 1, 0.7), 40, 30)
    colnames(x) <- paste0('f', 1:30)
    meta <- data.frame(
      grp = rep(c('a', 'b'), each = 20),
      age = round(runif(40, 20, 60)) )
    x[21:40, 1:4] <- x[21:40, 1:4] * 5

    res <- maaslin2(x, ~ grp + age, meta, groups = 'grp')
    res
#> # A data.frame: 60 × 11
#> # MaAsLin 2
#>    feature covariate    coef    se   dof     n n_nonzero  p_value p_adjusted
#>    <chr>   <chr>       <dbl> <dbl> <dbl> <int>     <int>    <dbl>      <dbl>
#>  1 f1      grpb       1.69   0.399    37    40        27 0.000146   0.00861
#>  2 f1      age       -0.145  0.202    37    40        27    0.478   1
#>  3 f2      grpb       1.06   0.491    37    40        24   0.0383   1
#>  4 f2      age       -0.132  0.249    37    40        24    0.598   1
#>  5 f3      grpb       1.2    0.405    37    40        31   0.0054   0.303
#>  6 f3      age       -0.0656 0.205    37    40        31    0.751   1
#>  7 f4      grpb       1.85   0.343    37    40        31 3.99e-06   0.000239
#>  8 f4      age       -0.537  0.173    37    40        31  0.00374   0.213
#>  9 f5      grpb      -0.669  0.317    37    40        27   0.0414   1
#> 10 f5      age        0.318  0.16     37    40        27   0.0547   1
#> # … 50 more rows
#> # … 2 more columns: reject <lgl>, flag <chr>
#> # Use print(x, n = ...) to see more rows
#> # Attributes: method, formula, groups, design, norm, transform,
#> #   analysis_method, alpha, p_adjust, filters, log_base, mean, prevalence,
#> #   resid_sd
    plot(res)


    # As MaAsLin 2's defaults would give it.
    maaslin2(x, ~ grp + age, meta, p_adjust = 'BH', alpha = 0.25)
#> # A data.frame: 60 × 11
#> # MaAsLin 2
#>    feature covariate    coef    se   dof     n n_nonzero  p_value p_adjusted
#>    <chr>   <chr>       <dbl> <dbl> <dbl> <int>     <int>    <dbl>      <dbl>
#>  1 f1      grpb       1.69   0.399    37    40        27 0.000146   0.00438
#>  2 f1      age       -0.145  0.202    37    40        27    0.478   0.735
#>  3 f2      grpb       1.06   0.491    37    40        24   0.0383   0.218
#>  4 f2      age       -0.132  0.249    37    40        24    0.598   0.813
#>  5 f3      grpb       1.2    0.405    37    40        31   0.0054   0.0648
#>  6 f3      age       -0.0656 0.205    37    40        31    0.751   0.884
#>  7 f4      grpb       1.85   0.343    37    40        31 3.99e-06   0.000239
#>  8 f4      age       -0.537  0.173    37    40        31  0.00374   0.0561
#>  9 f5      grpb      -0.669  0.317    37    40        27   0.0414   0.218
#> 10 f5      age        0.318  0.16     37    40        27   0.0547   0.253
#> # … 50 more rows
#> # … 2 more columns: reject <lgl>, flag <chr>
#> # Use print(x, n = ...) to see more rows
#> # Attributes: method, formula, design, norm, transform, analysis_method,
#> #   alpha, p_adjust, filters, log_base, mean, prevalence, resid_sd

    # The design column's variable and level, as MaAsLin 2's `metadata`
    # and `value`.
    res$metadata <- ifelse(startsWith(res$covariate, 'grp'), 'grp', res$covariate)
    res$value    <- sub('^grp', '', res$covariate)

    # Two samples from each of 20 subjects: a random intercept per subject.
    meta$subject <- rep(sprintf('s%02d', 1:20), 2)
    maaslin2(x, ~ grp + age + (1 | subject), meta, groups = 'grp')
#> # A data.frame: 60 × 11
#> # MaAsLin 2
#>    feature covariate    coef    se   dof     n n_nonzero  p_value p_adjusted
#>    <chr>   <chr>       <dbl> <dbl> <dbl> <int>     <int>    <dbl>      <dbl>
#>  1 f1      grpb       1.69   0.399  37      40        27 0.000146    0.00861
#>  2 f1      age       -0.145  0.202  37      40        27    0.478    1
#>  3 f2      grpb       1.04   0.45   19.3    40        24    0.032    1
#>  4 f2      age       -0.0905 0.256  33.1    40        24    0.726    1
#>  5 f3      grpb       1.2    0.384  19.8    40        31  0.00539    0.296
#>  6 f3      age       -0.0711 0.21   32.2    40        31    0.737    1
#>  7 f4      grpb       1.85   0.342  19.7    40        31 2.76e-05    0.00166
#>  8 f4      age       -0.537  0.174  30.2    40        31  0.00426    0.239
#>  9 f5      grpb      -0.673  0.248  19.8    40        27   0.0136    0.735
#> 10 f5      age        0.328  0.163  36.7    40        27   0.0517    1
#> # … 50 more rows
#> # … 2 more columns: reject <lgl>, flag <chr>
#> # Use print(x, n = ...) to see more rows
#> # Attributes: method, formula, groups, design, random, norm, transform,
#> #   analysis_method, alpha, p_adjust, filters, log_base, mean, prevalence,
#> #   resid_sd, random_sd
```
