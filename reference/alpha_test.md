# Alpha Diversity Testing

Runs any of ecodive's tests of alpha diversity values by name, as
[`dist_test()`](https://cmmr.github.io/ecodive/reference/dist_test.md)
does for distance matrices: does a grouping, or a numeric variable,
explain differences in alpha diversity?

## Usage

``` r
alpha_test(x, test, groups = NULL, data = NULL, formula = NULL, ...)
```

## Arguments

- x:

  The alpha diversity values: a numeric vector with one value per
  sample, such as from
  [`alpha_div()`](https://cmmr.github.io/ecodive/reference/alpha_div.md),
  or a matrix or data frame with a row per sample and a column per
  metric, such as
  `sapply(c('shannon', 'observed'), alpha_div, counts = counts)`,
  [`alpha_div_rarefied()`](https://cmmr.github.io/ecodive/reference/rarefied_diversity.md)
  or
  [`hill_standardize()`](https://cmmr.github.io/ecodive/reference/hill_extrapolation.md)
  build. Each metric is tested separately. Values that are not finite
  (`NA`, `NaN`, `Inf`) are missing, and left out of their metric's test.

- test:

  The name of a test: `"alpha_cor"`, `"alpha_kruskal"`, `"alpha_lm"`,
  `"alpha_ttest"`, or `"alpha_wilcoxon"`. Flexible matching is supported
  (see below). Programmatic access via
  [`list_alpha_tests()`](https://cmmr.github.io/ecodive/reference/alpha_tests.md).

- groups:

  The variable to test: the name of a column of `data`, or a vector with
  one value per sample, matched to the samples of `x` by name when both
  are named, else in the same order. For
  [`alpha_lm()`](https://cmmr.github.io/ecodive/reference/alpha_wilcoxon.md)
  with `formula`, the name of its term of interest; see below. Each test
  takes categorical groups, numeric values, or both: see
  [`list_alpha_tests()`](https://cmmr.github.io/ecodive/reference/alpha_tests.md).

- data:

  A data frame of sample metadata, with a row per sample, matched to the
  samples of `x` by row name when both have names, else by position.
  Default: `NULL`.

- formula:

  For
  [`alpha_lm()`](https://cmmr.github.io/ecodive/reference/alpha_wilcoxon.md),
  the model: a one-sided formula over the columns of `data`, such as
  `~ treatment + age`, with at most one random intercept,
  `(1 | subject)`, for repeated measures. The other tests take a formula
  of one variable, `~ treatment`, as `groups = "treatment"`.

- ...:

  Further arguments for the test's function, such as `pairwise`,
  `p_adjust`, `conf_level`, `cpus`, `contrast`
  ([`alpha_wilcoxon()`](https://cmmr.github.io/ecodive/reference/alpha_wilcoxon.md),
  [`alpha_ttest()`](https://cmmr.github.io/ecodive/reference/alpha_wilcoxon.md)),
  `posthoc`
  ([`alpha_kruskal()`](https://cmmr.github.io/ecodive/reference/alpha_wilcoxon.md)),
  `by`
  ([`alpha_lm()`](https://cmmr.github.io/ecodive/reference/alpha_wilcoxon.md)),
  or `method`
  ([`alpha_cor()`](https://cmmr.github.io/ecodive/reference/alpha_wilcoxon.md)).
  Each test keeps its own defaults.

## Value

The test's result, unchanged: `alpha_test(x, 'alpha_kruskal', ...)` is
identical to `alpha_kruskal(x, ...)`, attributes included. Every result
is a data frame with a row per metric (and pair, term or coefficient)
and a `method` attribute, the test's id. See
[`alpha_wilcoxon()`](https://cmmr.github.io/ecodive/reference/alpha_wilcoxon.md).

## Details

**List of Tests**

|  |  |  |
|----|----|----|
| Option / Function Name | Test Name | Groups |
| `alpha_cor` | Spearman's or Pearson's correlation test | numeric |
| `alpha_kruskal` | Kruskal-Wallis test, with Dunn's post-hoc tests | categorical |
| `alpha_lm` | Linear model (ANOVA, regression, or a mixed model with `(1 \| subject)`) | categorical or numeric |
| `alpha_ttest` | Welch's (or Student's) t-test | categorical |
| `alpha_wilcoxon` | Wilcoxon rank-sum (Mann-Whitney) test | categorical |

**Which test.** For two groups,
[`alpha_wilcoxon()`](https://cmmr.github.io/ecodive/reference/alpha_wilcoxon.md)
(or
[`alpha_ttest()`](https://cmmr.github.io/ecodive/reference/alpha_wilcoxon.md));
for more,
[`alpha_kruskal()`](https://cmmr.github.io/ecodive/reference/alpha_wilcoxon.md),
with `pairwise = TRUE` for Dunn's tests of each pair; for a numeric
variable,
[`alpha_cor()`](https://cmmr.github.io/ecodive/reference/alpha_wilcoxon.md).
With covariates, or repeated measures of the same subjects, use
[`alpha_lm()`](https://cmmr.github.io/ecodive/reference/alpha_wilcoxon.md):
`formula = ~ treatment + age`, or `~ treatment + (1 | subject)`.
Treating repeated samples of a subject as independent is the most common
error in tests of alpha diversity: their values are correlated, so
p-values come out too small.

**Sequencing depth.** Alpha diversity depends on how deeply each sample
was sequenced. Test values that are comparable: rarefied
([`alpha_div_rarefied()`](https://cmmr.github.io/ecodive/reference/rarefied_diversity.md)),
standardized to the same coverage or depth
([`hill_standardize()`](https://cmmr.github.io/ecodive/reference/hill_extrapolation.md)),
or add log depth to a model (`~ treatment + log(depth)`).

**Groups and models.** The group tests compare the samples by one
variable, `groups`: a column name of `data`, or one value per sample.
[`alpha_lm()`](https://cmmr.github.io/ecodive/reference/alpha_wilcoxon.md)
fits a model, `formula`, of any number of variables; `groups` names its
term of interest (the one `pairwise = TRUE` compares and plots show),
and `groups` alone is `formula = ~ groups`. A one-variable `formula`
works for the group tests too. Samples with a missing value (`NA`) in
`groups` or a variable of `formula` are left out, with a warning.

**Several metrics.** A matrix or data frame `x` gets a test per column,
and p-values are adjusted (`p_adjust`, with `pairwise = TRUE`) across
the pairs of each metric only, never across metrics or covariates. To
adjust a whole table, call
[`stats::p.adjust()`](https://rdrr.io/r/stats/p.adjust.html) on its
`p_value` column.

**Flexible name matching**

Case insensitive and partial matching, ignoring anything but letters.
E.g. `test = 'Wilcoxon'`, `'Mann-Whitney'` or `'rank sum'` selects
`alpha_wilcoxon`; `'Kruskal-Wallis'`, `'KW'` or `'Dunn'` selects
`alpha_kruskal`; `'t-test'` or `'Welch'` selects `alpha_ttest`; `'lm'`,
`'ANOVA'`, `'lmer'`, `'mixed model'` or `'emmeans'` selects `alpha_lm`;
and `'Spearman'`, `'Pearson'` or `'correlation'` selects `alpha_cor`
(whose `method` is still `'spearman'` unless given).
[`da_test()`](https://cmmr.github.io/ecodive/reference/da_test.md)'s
per-feature tests share some of these names; each wrapper finds its own.

Finished code should always use the full primary option name to avoid
ambiguity with future additions to the list of tests.

**Same names in other packages**

None known.

## See also

[`alpha_wilcoxon()`](https://cmmr.github.io/ecodive/reference/alpha_wilcoxon.md),
[`alpha_kruskal()`](https://cmmr.github.io/ecodive/reference/alpha_wilcoxon.md),
[`alpha_ttest()`](https://cmmr.github.io/ecodive/reference/alpha_wilcoxon.md),
[`alpha_lm()`](https://cmmr.github.io/ecodive/reference/alpha_wilcoxon.md),
[`alpha_cor()`](https://cmmr.github.io/ecodive/reference/alpha_wilcoxon.md),
[`list_alpha_tests()`](https://cmmr.github.io/ecodive/reference/alpha_tests.md);
[`alpha_div()`](https://cmmr.github.io/ecodive/reference/alpha_div.md)
for the values;
[`dist_test()`](https://cmmr.github.io/ecodive/reference/dist_test.md)
and [`da_test()`](https://cmmr.github.io/ecodive/reference/da_test.md)
for tests of distances and of count tables.

## Examples

``` r
    # Shannon diversity and richness of 30 samples in three groups.
    set.seed(1)
    counts <- matrix(rpois(30 * 40, 4), 30, 40)
    rownames(counts) <- paste0('S', 1:30)
    meta <- data.frame(
      row.names = rownames(counts),
      treatment = rep(c('ctrl', 'low', 'high'), each = 10),
      age       = round(runif(30, 20, 60)) )
    counts[meta$treatment == 'high', 1:10] <- 0
    adiv <- sapply(c('shannon', 'observed'), alpha_div, counts = counts)

    alpha_test(adiv, 'kruskal', 'treatment', meta)
#> # A data.frame: 2 × 7
#> # Kruskal-Wallis Test
#>   metric       n n_groups     h   dof epsilon_squared  p_value
#>   <chr>    <int>    <int> <dbl> <dbl>           <dbl>    <dbl>
#> 1 shannon     30        3  19.4     2           0.67  6.07e-05
#> 2 observed    30        3  20.9     2           0.721 2.87e-05
#> # Attributes: method, values

    # Dunn's tests of each pair of groups.
    res <- alpha_test(adiv, 'kruskal', 'treatment', meta, pairwise = TRUE)
    attr(res, 'pairwise')
#>     metric group1 group2 n1 n2 mean_rank1 mean_rank2          z      p_value
#> 1  shannon   ctrl   high 10 10       21.0        5.5  3.9370039 8.250525e-05
#> 2  shannon   ctrl    low 10 10       21.0       20.0  0.2540003 7.994954e-01
#> 3  shannon   high    low 10 10        5.5       20.0 -3.6830037 2.305018e-04
#> 4 observed   ctrl   high 10 10       20.5        5.5  3.9609175 7.466232e-05
#> 5 observed   ctrl    low 10 10       20.5       20.5  0.0000000 1.000000e+00
#> 6 observed   high    low 10 10        5.5       20.5 -3.9609175 7.466232e-05
#>     p_adjusted
#> 1 0.0002475158
#> 2 0.7994953619
#> 3 0.0004610037
#> 4 0.0002239870
#> 5 1.0000000000
#> 6 0.0002239870

    # With a covariate.
    alpha_test(adiv, 'lm', 'treatment', meta, ~ treatment + age)
#> # A data.frame: 6 × 8
#> # Linear Model: sequential F-tests (type I)
#>   metric   term         df   sum_sq   mean_sq      f den_df  p_value
#>   <chr>    <chr>     <int>    <dbl>     <dbl>  <dbl>  <dbl>    <dbl>
#> 1 shannon  treatment     2   0.635    0.318   321        26 4.76e-19
#> 2 shannon  age           1   0.0031   0.0031    3.13     26   0.0886
#> 3 shannon  Residuals    26   0.0257   0.00099 NaN       NaN      NaN
#> 4 observed treatment     2 680      340       569        26 3.46e-22
#> 5 observed age           1   1.36     1.36      2.27     26    0.144
#> 6 observed Residuals    26  15.5      0.598   NaN       NaN      NaN
#> # Attributes: method, formula, groups, by, conf_level, r_squared,
#> #   adj_r_squared, values

    # A numeric variable.
    alpha_test(adiv, 'spearman', 'age', meta)
#> # A data.frame: 2 × 8
#> # Spearman's rank correlation
#>   metric       n estimate statistic   dof ci_lower ci_upper p_value
#>   <chr>    <int>    <dbl>     <dbl> <dbl>    <dbl>    <dbl>   <dbl>
#> 1 shannon     30  0.00245      4480    28      NaN      NaN   0.99
#> 2 observed    30  0.0243       4390    28      NaN      NaN   0.899
#> # Attributes: method, correlation, conf_level, values
```
