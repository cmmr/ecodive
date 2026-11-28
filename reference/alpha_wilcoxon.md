# Tests of Alpha Diversity

Classical tests of whether alpha diversity differs between groups of
samples, or changes with a numeric variable: Wilcoxon's rank-sum test
(`alpha_wilcoxon()`), Welch's t-test (`alpha_ttest()`), the
Kruskal-Wallis test with Dunn's post-hoc tests (`alpha_kruskal()`),
linear models, ANOVA and mixed models with a random intercept
(`alpha_lm()`), and Spearman's or Pearson's correlation test
(`alpha_cor()`). Each tests every metric (column) of `x` separately, and
gives the results of base R's
[`stats::wilcox.test()`](https://rdrr.io/r/stats/wilcox.test.html),
[`stats::t.test()`](https://rdrr.io/r/stats/t.test.html),
[`stats::kruskal.test()`](https://rdrr.io/r/stats/kruskal.test.html),
[`stats::lm()`](https://rdrr.io/r/stats/lm.html) (with
[`stats::anova()`](https://rdrr.io/r/stats/anova.html),
[`stats::drop1()`](https://rdrr.io/r/stats/add1.html) and
[`stats::confint()`](https://rdrr.io/r/stats/confint.html)) or
[`stats::cor.test()`](https://rdrr.io/r/stats/cor.test.html), and for
mixed models those of lmerTest and emmeans, computed in parallel C.
[`alpha_test()`](https://cmmr.github.io/ecodive/reference/alpha_test.md)
runs any of them by name.

## Usage

``` r
alpha_wilcoxon(
  x,
  groups,
  data = NULL,
  contrast = NULL,
  pairwise = FALSE,
  p_adjust = "holm",
  conf_level = 0.95,
  cpus = n_cpus()
)

alpha_ttest(
  x,
  groups,
  data = NULL,
  contrast = NULL,
  var_equal = FALSE,
  pairwise = FALSE,
  p_adjust = "holm",
  conf_level = 0.95,
  cpus = n_cpus()
)

alpha_kruskal(
  x,
  groups,
  data = NULL,
  pairwise = FALSE,
  posthoc = "dunn",
  p_adjust = "holm",
  cpus = n_cpus()
)

alpha_lm(
  x,
  formula = NULL,
  data = NULL,
  groups = NULL,
  by = "terms",
  pairwise = FALSE,
  p_adjust = "holm",
  conf_level = 0.95,
  cpus = n_cpus()
)

alpha_cor(
  x,
  groups,
  data = NULL,
  method = "spearman",
  conf_level = 0.95,
  cpus = n_cpus()
)
```

## Arguments

- x:

  The alpha diversity values: a numeric vector with one value per sample
  (such as from
  [`alpha_div()`](https://cmmr.github.io/ecodive/reference/alpha_div.md)),
  or a matrix or data frame with a row per sample and a column per
  metric (such as
  `sapply(c('shannon', 'observed'), alpha_div, counts = counts)`,
  [`alpha_div_rarefied()`](https://cmmr.github.io/ecodive/reference/rarefied_diversity.md)
  or
  [`hill_standardize()`](https://cmmr.github.io/ecodive/reference/hill_extrapolation.md)).
  Samples are matched to `data` and `groups` by name when both have
  names, else by position. Values that are not finite (`NA`, `NaN`,
  `Inf`) are missing: each metric is tested on the samples where it is
  finite, with a warning.

- groups:

  The grouping to compare (`alpha_cor()`: the numeric variable to
  correlate with): the name of a column of `data`, or a vector with one
  value per sample. `alpha_lm()`: with `formula`, the name of its term
  of interest (the one `pairwise = TRUE` compares and
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html) shows);
  alone, the model `~ groups`. Samples with a missing value (`NA`) are
  left out, with a warning.

- data:

  A data frame of sample metadata, with a row per sample, holding
  `groups` and the variables of `formula`. Its rows are matched to the
  samples of `x` by name when both have names, else by position.
  Default: `NULL`.

- contrast:

  `alpha_wilcoxon()`, `alpha_ttest()`: which two groups to compare, as
  `c(group1, group2)`; effects are `group1` minus `group2`. Use `NA` as
  `group2` to compare `group1` with all other samples pooled. `NULL`
  (the default) needs exactly two groups, and compares the first (in
  sorted order, or a factor's first level) with the second.

- pairwise:

  If `TRUE`, also compare every pair of groups, each with its p-values
  adjusted by `p_adjust` across the pairs of its metric. For
  `alpha_wilcoxon()` and `alpha_ttest()`, the result then has a row per
  metric and pair (each pair tested on its own two groups' samples); for
  `alpha_kruskal()` and `alpha_lm()`, the pairs are in the result's
  `pairwise` attribute. Default: `FALSE`.

- p_adjust:

  How to adjust the pairs' p-values (only with `pairwise = TRUE`): any
  method of [`stats::p.adjust()`](https://rdrr.io/r/stats/p.adjust.html)
  (`'holm'`, the default; `'BH'`; `'bonferroni'`; `'none'`; ...). Each
  metric's pairs are one family; to adjust across metrics too, call
  [`stats::p.adjust()`](https://rdrr.io/r/stats/p.adjust.html) on the
  table's `p_value` column.

- conf_level:

  The confidence level of the intervals (`ci_lower`, `ci_upper`).
  Strictly between 0 and 1. Default: `0.95`.

- cpus:

  How many threads to use. Results are identical for any number.
  Default: all available CPU cores
  ([`n_cpus()`](https://cmmr.github.io/ecodive/reference/n_cpus.md)).

- var_equal:

  `alpha_ttest()`: `FALSE` (the default) for Welch's t-test, `TRUE` for
  Student's, with a pooled variance.

- posthoc:

  `alpha_kruskal()` with `pairwise = TRUE`: how to compare each pair of
  groups: `'dunn'` (the default), Dunn's (1964) z-tests on the ranks of
  all samples; or `'kruskal'`, the Kruskal-Wallis test on each pair's
  samples alone, as QIIME 2's `alpha-group-significance`.

- formula:

  `alpha_lm()`: the model, a one-sided formula over the columns of
  `data`, such as `~ treatment + age`, or the same as a string. Factors
  (and character or logical columns) are coded with treatment contrasts,
  their first level (in sorted order, or a factor's own order) the
  reference. One random intercept, such as `(1 | subject)`, makes it a
  linear mixed model, for repeated measures of the same subjects. `NULL`
  (the default) is `~ groups`.

- by:

  `alpha_lm()`: what to test, as
  [`permanova()`](https://cmmr.github.io/ecodive/reference/permanova.md)'s
  `by`: `'terms'` (the default) for sequential F-tests of each term, in
  the order of `formula` (type I,
  [`stats::anova()`](https://rdrr.io/r/stats/anova.html)); `'margin'`
  for an F-test of each term that can be dropped from the model
  ([`stats::drop1()`](https://rdrr.io/r/stats/add1.html), type III for
  terms not in an interaction); `'overall'` for one F-test of the whole
  model; `'onedf'` for a t-test of each coefficient
  ([`stats::summary.lm()`](https://rdrr.io/r/stats/summary.lm.html)).
  Mixed models take `'margin'` (their default) or `'onedf'`.

- method:

  `alpha_cor()`: `'spearman'` (the default; rank correlation) or
  `'pearson'`.

## Value

A data frame, with a row per metric (and pair, term or coefficient), in
the order of `x`'s columns, then of the pairs (in the groups' order:
`"a"` with `"b"`, `"a"` with `"c"`, ..., `"b"` with `"c"`, ...) or of
the terms. Its class is `c('ecodive_alpha_wilcoxon', 'data.frame')` (and
`_ttest`, `_kruskal`, `_lm` or `_cor`). Every result starts with
`metric` (the column name of `x`, or for a vector, its variable name)
and has a `p_value` column; pairwise results also `p_adjusted`. Missing
results (a group without values, a constant metric) are `NaN`.

- `alpha_wilcoxon()`: `group1`, `group2`, `n1`, `n2` (each group's
  number of values), `w` (Wilcoxon's \\W\\: `group1`'s rank sum minus
  its smallest possible value), `auc` (\\W / (n_1 n_2)\\, the
  probability that a `group1` value is above a `group2` value, ties
  counting half), `median_diff` (`group1`'s median minus `group2`'s),
  `location_shift` (the Hodges-Lehmann estimate: the median of the \\n_1
  n_2\\ differences between the groups' values), `ci_lower`, `ci_upper`
  (its confidence interval), `p_value`.

- `alpha_ttest()`: `group1`, `group2`, `n1`, `n2`, `mean1`, `mean2`,
  `diff` (`mean1 - mean2`), `ci_lower`, `ci_upper`, `t`, `dof`,
  `cohen_d` (`diff` divided by the pooled standard deviation, with
  \\n_1 + n_2 - 2\\ degrees of freedom), `p_value`.

- `alpha_kruskal()`: `n`, `n_groups` (the groups with values), `h`
  (Kruskal-Wallis' \\H\\, corrected for ties), `dof`, `epsilon_squared`
  (\\H (n + 1) / (n^2 - 1)\\, Tomczak & Tomczak 2014's effect size),
  `p_value`. With `pairwise = TRUE`, the `pairwise` attribute has
  `metric`, `group1`, `group2`, `n1`, `n2`, then for Dunn's tests
  `mean_rank1`, `mean_rank2`, `z`, and for `posthoc = 'kruskal'` `h`;
  then `p_value` and `p_adjusted`.

- `alpha_lm()`: by `'terms'` or `'margin'`, `term`, `df`, `sum_sq`,
  `mean_sq`, `f`, `den_df` and `p_value` (`'terms'` adds a `"Residuals"`
  row per metric, as [`anova()`](https://rdrr.io/r/stats/anova.html));
  by `'overall'`, `df`, `den_df`, `f`, `p_value`; by `'onedf'`,
  `covariate` (the design column, `'(Intercept)'` first), `estimate`,
  `se`, `t`, `dof`, `ci_lower`, `ci_upper`, `p_value`. With
  `pairwise = TRUE`, the `pairwise` attribute has `metric`, `group1`,
  `group2`, `estimate` (the difference between the two groups' model
  means), `se`, `dof`, `t`, `ci_lower`, `ci_upper`, `p_value`,
  `p_adjusted`.

- `alpha_cor()`: `n`, `estimate` (Spearman's \\\rho\\ or Pearson's
  \\r\\), `statistic` (Spearman's \\S\\, or Pearson's \\t\\), `dof`
  (\\n - 2\\), `ci_lower`, `ci_upper` (Pearson's, by Fisher's z; `NaN`
  for Spearman's), `p_value`.

Attributes: `method` (the function's name); `values` (a list of `x`, the
samples' values as tested, a matrix with a column per metric, and
`groups`, their groups or variable, for
[`plot()`](https://rdrr.io/r/graphics/plot.default.html)); and as they
apply, `contrast` (the two groups compared, when not pairwise),
`conf_level`, `var_equal`, `p_adjust` and `posthoc` (with
`pairwise = TRUE`), `pairwise` (the pairs' table, `alpha_kruskal()` and
`alpha_lm()`), and for `alpha_lm()`: `formula`, `groups` (the term of
interest, or `NULL`), `by`, and per metric (named by metric) `r_squared`
and `adj_r_squared` (linear models) or `random` (the random intercept's
variable), `random_sd` and `resid_sd` (the random intercept's and the
residuals' standard deviations; mixed models).

## Details

**The tests.** For each metric:

- `alpha_wilcoxon()`: `wilcox.test(a, b, conf.int = TRUE)` of `group1`'s
  values `a` and `group2`'s `b`, two-sided, with its defaults as of R
  4.6.0: the exact p-value when both groups have fewer than 50 values
  (with ties, from the exact distribution given the ties), else the
  normal approximation, corrected for ties and continuity. The
  Hodges-Lehmann estimate is the median of the differences; without ties
  and with both groups under 50, its interval is the exact one
  (Hollander, Wolfe & Chicken 2014), as
  [`wilcox.test()`](https://rdrr.io/r/stats/wilcox.test.html)'s;
  otherwise it is the interval of shifts that the normal approximation
  (with continuity correction) doesn't reject, solved exactly as order
  statistics of the differences, where
  [`wilcox.test()`](https://rdrr.io/r/stats/wilcox.test.html) searches
  for it numerically with
  [`stats::uniroot()`](https://rdrr.io/r/stats/uniroot.html) (so its
  ends, and its estimate, differ from these by up to about \\10^{-4}\\
  of the data's scale). With ties and both groups under 50, R 4.6.0 and
  later invert the exact test given the ties instead, and can give a
  narrower or wider interval. When no interval of differences reaches
  `conf_level` (very small groups), the interval is \\(-\infty,
  \infty)\\, as
  [`wilcox.test()`](https://rdrr.io/r/stats/wilcox.test.html)'s from R
  4.6.0 on (before, it gave the range of the differences).

- `alpha_ttest()`:
  `t.test(a, b, var.equal = var_equal, conf.level = conf_level)`. With a
  group of a single sample, Welch's test has no variance for it: its
  statistics are `NaN`, with a warning.

- `alpha_kruskal()`: `kruskal.test(values, groups)`: \\H = (12 / (n (n +
  1)) \sum_j R_j^2 / n_j - 3 (n + 1)) / (1 - \sum (t^3 - t) / (n^3 -
  n))\\, with \\R_j\\ group \\j\\'s rank sum and \\t\\ the sizes of the
  ties, against \\\chi^2\\ with (groups - 1) degrees of freedom.
  Dunn's (1964) test of groups \\a\\ and \\b\\ is \\z = (\bar R_a - \bar
  R_b) / \sqrt{(n (n + 1) / 12 - \sum (t^3 - t) / (12 (n - 1))) (1 /
  n_a + 1 / n_b)}\\, on the ranks of all samples, with a two-sided
  normal p-value, as scikit-posthocs' `posthoc_dunn()` and FSA's
  `dunnTest()`.

- `alpha_lm()`: `lm(values ~ ...)` with `formula`'s design; by
  `'terms'`, [`anova()`](https://rdrr.io/r/stats/anova.html); by
  `'margin'`, `drop1(test = 'F')`; by `'overall'`,
  [`summary()`](https://rdrr.io/r/base/summary.html)'s F-statistic; by
  `'onedf'`, [`summary()`](https://rdrr.io/r/base/summary.html)'s
  coefficients with
  [`confint()`](https://rdrr.io/r/stats/confint.html)'s intervals. With
  `pairwise = TRUE`, the differences between each pair of `groups`'
  levels in the one fitted model, with its residual degrees of freedom,
  as `emmeans::pairs(emmeans(fit, ~ groups), adjust = 'none')`:
  covariates are held at the same values for both levels, and every
  sample informs the residual variance. `groups` must then be a factor,
  not in an interaction.

- `alpha_lm()` with `(1 | subject)`: a linear mixed model fitted by REML
  (as `lme4::lmer()`), with Satterthwaite's degrees of freedom for each
  coefficient and contrast (as lmerTest and
  `emmeans(..., lmer.df = 'satterthwaite')`); by `'margin'`, lmerTest's
  [`drop1()`](https://rdrr.io/r/stats/add1.html): an F-test of each
  term's coefficients, with the denominator degrees of freedom of Fai &
  Cornelius (1996) for several (as lmerTest: 2 when a contrast's own
  degrees of freedom are 2 or fewer, and their common value when they
  are all equal). The subjects must not be determined by the fixed
  effects (as when each has a group of its own), or the random
  intercept's variance can't be estimated: that is an error. A fit whose
  random intercept has no variance (a singular fit) is the linear
  model's, with its standard errors.

- `alpha_cor()`: `cor.test(values, groups, method, exact = FALSE)`:
  Pearson's t-test, with Fisher's z interval (for at least 4 samples);
  or Spearman's \\\rho\\ of the average ranks, with the p-value of \\t =
  \rho \sqrt{(n - 2) / (1 - \rho^2)}\\ (as SciPy's `spearmanr()` and
  QIIME 2's `alpha-correlation`; R's exact p-value for small samples
  without ties isn't computed).

**Which test.** Wilcoxon's and Kruskal-Wallis' tests need no assumption
about the values' distribution; the t-test and linear models assume
roughly normal residuals, which Shannon diversity often has and richness
less often. Use `alpha_lm()` for covariates, and its random intercept
for repeated measures of the same subjects: their values are correlated,
and testing them as independent gives p-values that are too small. Alpha
diversity depends on sequencing depth, so test values that are
comparable across samples
([`alpha_div_rarefied()`](https://cmmr.github.io/ecodive/reference/rarefied_diversity.md),
[`hill_standardize()`](https://cmmr.github.io/ecodive/reference/hill_extrapolation.md)),
or add log depth to the model.

**Differences from other implementations.**

- dunn.test reports one-sided p-values, \\P(Z \ge \|z\|)\\, unless
  `altp = TRUE`; these are two-sided, as FSA's and scikit-posthocs'.

- QIIME 2's `alpha-group-significance` adjusts the pairs' p-values with
  Benjamini-Hochberg (`p_adjust = 'BH'`); the default here is Holm's.

- emmeans' default degrees of freedom for mixed models are
  Kenward-Roger's; these are Satterthwaite's
  (`lmer.df = 'satterthwaite'`).

- rbiom's `adiv_stats()` adjusts the p-values of its whole table, and
  compares pairs by refitting the model to each pair's samples.

**Computation.** Each metric is a task of its own in C (the ranks, the
Hodges-Lehmann order statistics, selected from the \\n_1 n_2\\
differences without forming them, and the least-squares and REML fits),
so results are identical for any number of `cpus`. The p-values are
those of base R to rounding (about \\10^{-12}\\).

## References

Dunn, O. J. (1964). Multiple comparisons using rank sums.
*Technometrics*, 6, 241-252.
[doi:10.1080/00401706.1964.10490181](https://doi.org/10.1080/00401706.1964.10490181)

Fai, A. H.-T., & Cornelius, P. L. (1996). Approximate F-tests of
multiple degree of freedom hypotheses in generalized least squares
analyses of unbalanced split-plot experiments. *Journal of Statistical
Computation and Simulation*, 54, 363-378.
[doi:10.1080/00949659608811740](https://doi.org/10.1080/00949659608811740)

Hollander, M., Wolfe, D. A., & Chicken, E. (2014). *Nonparametric
Statistical Methods* (3rd ed.). Wiley.

Kruskal, W. H., & Wallis, W. A. (1952). Use of ranks in one-criterion
variance analysis. *Journal of the American Statistical Association*,
47, 583-621.
[doi:10.1080/01621459.1952.10483441](https://doi.org/10.1080/01621459.1952.10483441)

Kuznetsova, A., Brockhoff, P. B., & Christensen, R. H. B. (2017).
lmerTest package: tests in linear mixed effects models. *Journal of
Statistical Software*, 82(13), 1-26.
[doi:10.18637/jss.v082.i13](https://doi.org/10.18637/jss.v082.i13)

Tomczak, M., & Tomczak, E. (2014). The need to report effect size
estimates revisited. *Trends in Sport Sciences*, 21, 19-25.

## See also

[`alpha_test()`](https://cmmr.github.io/ecodive/reference/alpha_test.md),
[`alpha_div()`](https://cmmr.github.io/ecodive/reference/alpha_div.md),
[`plot.ecodive_alpha_test()`](https://cmmr.github.io/ecodive/reference/plot.ecodive_alpha_test.md),
[`da_wilcoxon()`](https://cmmr.github.io/ecodive/reference/da_wilcoxon.md)
for the same tests of each feature of a count table.

## Examples

``` r
    # Shannon diversity and richness of 24 samples in three groups.
    set.seed(1)
    counts <- matrix(rpois(24 * 30, 3), 24, 30)
    rownames(counts) <- paste0('S', 1:24)
    meta <- data.frame(
      row.names = rownames(counts),
      diet      = rep(c('A', 'B', 'C'), each = 8),
      subject   = rep(paste0('P', 1:8), 3),
      age       = rep(round(runif(8, 20, 60)), 3) )
    counts[meta$diet == 'C', 1:8] <- 0
    adiv <- sapply(c('shannon', 'observed'), alpha_div, counts = counts)

    # Two groups.
    alpha_wilcoxon(adiv, 'diet', meta, contrast = c('A', 'C'))
#> # A data.frame: 2 × 12
#> # Wilcoxon Rank-Sum Test
#>   metric   group1 group2    n1    n2     w   auc median_diff location_shift
#>   <chr>    <chr>  <chr>  <int> <int> <dbl> <dbl>       <dbl>          <dbl>
#> 1 shannon  A      C          8     8    64     1       0.287          0.282
#> 2 observed A      C          8     8    64     1       7              7
#> # … 3 more columns: ci_lower <dbl>, ci_upper <dbl>, p_value <dbl>
#> # Attributes: method, contrast, conf_level, values

    # Every pair of groups.
    alpha_ttest(adiv, 'diet', meta, pairwise = TRUE)
#> # A data.frame: 6 × 15
#> # Welch t-test
#>   metric   group1 group2    n1    n2 mean1 mean2   diff ci_lower ci_upper     t
#>   <chr>    <chr>  <chr>  <int> <int> <dbl> <dbl>  <dbl>    <dbl>    <dbl> <dbl>
#> 1 shannon  A      B          8     8  3.22  3.26 -0.04   -0.0767 -0.00323 -2.34
#> 2 shannon  A      C          8     8  3.22  2.93  0.289   0.251   0.326   16.7
#> 3 shannon  B      C          8     8  3.26  2.93  0.329   0.288   0.369   17.3
#> 4 observed A      B          8     8 28.9  29.4  -0.5    -1.45    0.447   -1.14
#> 5 observed A      C          8     8 28.9  21.4   7.5     6.48    8.52    15.7
#> 6 observed B      C          8     8 29.4  21.4   8       7.1     8.9     19.2
#> # … 4 more columns: dof <dbl>, cohen_d <dbl>, p_value <dbl>, p_adjusted <dbl>
#> # Attributes: method, var_equal, conf_level, p_adjust, values

    # All groups, with Dunn's tests of each pair.
    res <- alpha_kruskal(adiv, 'diet', meta, pairwise = TRUE)
    res
#> # A data.frame: 2 × 7
#> # Kruskal-Wallis Test
#>   metric       n n_groups     h   dof epsilon_squared  p_value
#>   <chr>    <int>    <int> <dbl> <dbl>           <dbl>    <dbl>
#> 1 shannon     24        3  18.2     2           0.793 0.000109
#> 2 observed    24        3  16.6     2           0.723 0.000245
#> # Attributes: method, posthoc, p_adjust, pairwise, values
#> 
#> # A data.frame: 6 × 10
#> # Dunn's tests (p-values adjusted by Holm's method)
#>   metric   group1 group2    n1    n2 mean_rank1 mean_rank2      z  p_value
#>   <chr>    <chr>  <chr>  <int> <int>      <dbl>      <dbl>  <dbl>    <dbl>
#> 1 shannon  A      B          8     8       13.5       19.5 -1.7     0.0897
#> 2 shannon  A      C          8     8       13.5        4.5  2.55    0.0109
#> 3 shannon  B      C          8     8       19.5        4.5  4.24  2.21e-05
#> 4 observed A      B          8     8       15.3       17.7 -0.689    0.491
#> 5 observed A      C          8     8       15.3        4.5  3.14   0.00171
#> 6 observed B      C          8     8       17.7        4.5  3.83  0.000131
#> # … 1 more column: p_adjusted <dbl>
    plot(res, metric = 'observed')


    # Repeated measures of each subject: a random intercept.
    alpha_lm(adiv, ~ diet + age + (1 | subject), meta, groups = 'diet', pairwise = TRUE)
#> # A data.frame: 4 × 8
#> # Linear Mixed Model: F-tests of each term (marginal)
#>   metric   term     df     sum_sq    mean_sq       f den_df  p_value
#>   <chr>    <chr> <int>      <dbl>      <dbl>   <dbl>  <dbl>    <dbl>
#> 1 shannon  diet      2   0.514      0.257    194         20 7.93e-14
#> 2 shannon  age       1   0.000169   0.000169   0.127     20    0.725
#> 3 observed diet      2 321        161        252         20 6.44e-15
#> 4 observed age       1   3.9        3.9        6.12      20   0.0224
#> # Attributes: method, formula, groups, by, conf_level, p_adjust, pairwise,
#> #   random, random_sd, resid_sd, values
#> 
#> # A data.frame: 6 × 11
#> # Pairwise contrasts (p-values adjusted by Holm's method)
#>   metric   group1 group2 estimate     se   dof     t ci_lower ci_upper  p_value
#>   <chr>    <chr>  <chr>     <dbl>  <dbl> <dbl> <dbl>    <dbl>    <dbl>    <dbl>
#> 1 shannon  A      B        -0.04  0.0182    20 -2.2   -0.0779 -0.00201     0.04
#> 2 shannon  A      C         0.289 0.0182    20 15.9    0.251   0.327   8.54e-13
#> 3 shannon  B      C         0.329 0.0182    20 18.1    0.291   0.367   7.51e-14
#> 4 observed A      B        -0.5   0.399     20 -1.25  -1.33    0.332      0.224
#> 5 observed A      C         7.5   0.399     20 18.8    6.67    8.33     3.5e-14
#> 6 observed B      C         8     0.399     20 20.1    7.17    8.83    1.02e-14
#> # … 1 more column: p_adjusted <dbl>

    # A numeric variable.
    alpha_cor(adiv, 'age', meta)
#> # A data.frame: 2 × 8
#> # Spearman's rank correlation
#>   metric       n estimate statistic   dof ci_lower ci_upper p_value
#>   <chr>    <int>    <dbl>     <dbl> <dbl>    <dbl>    <dbl>   <dbl>
#> 1 shannon     24   0.0473      2190    22      NaN      NaN   0.826
#> 2 observed    24   0.16        1930    22      NaN      NaN   0.454
#> # Attributes: method, correlation, conf_level, values
```
