# Power and Sample Size for Tests of Alpha Diversity

How many samples per group does a study need to detect a difference in
alpha diversity? `alpha_power()` answers for the tests of
[`alpha_test()`](https://cmmr.github.io/ecodive/reference/alpha_test.md):
in closed form for the t-test and one-way ANOVA, from the effect size of
a pilot study (as Evident does) or one you give; and by resampling the
pilot's values for any of the tests, rank tests included (as
scikit-bio's `subsample_power()` does).

## Usage

``` r
alpha_power(
  x = NULL,
  groups = NULL,
  data = NULL,
  test = NULL,
  effect_size = NULL,
  sizes = NULL,
  power = NULL,
  alpha = 0.05,
  analytic = NULL,
  n_draws = 1000L,
  conf_level = 0.95,
  seed = 0L,
  cpus = n_cpus()
)
```

## Arguments

- x:

  The pilot study's alpha diversity values: a numeric vector, or a
  matrix or data frame with one column per metric, as
  [`alpha_test()`](https://cmmr.github.io/ecodive/reference/alpha_test.md)
  takes. Or `NULL` to plan from an `effect_size` alone (the analytic
  route only).

- groups:

  The pilot's groups: a vector with one value per sample, or the name of
  a column of `data`. Without `x`: the number of groups (default 2).

- data:

  Sample metadata, holding the column named in `groups`. Default:
  `NULL`.

- test:

  The test to plan for: an id or alias of
  [`alpha_test()`](https://cmmr.github.io/ecodive/reference/alpha_test.md)'s
  tests (see
  [`list_alpha_tests()`](https://cmmr.github.io/ecodive/reference/alpha_tests.md)).
  Supported: `"alpha_ttest"`, `"alpha_wilcoxon"` (two groups),
  `"alpha_kruskal"` and a one-way `"alpha_lm"` (any number of groups).
  Default (`NULL`): as Evident, the t-test for two groups and the
  one-way ANOVA (`"alpha_lm"`) for more.

- effect_size:

  For the analytic route: Cohen's \\d\\ (two groups) or \\f\\ (one-way
  ANOVA). Default: estimated from `x` (see **Effect sizes**).

- sizes:

  The study sizes to evaluate: the number of samples in **each** group.
  A vector gives the same number in every group; a matrix with one
  column per group gives unequal designs, one row per study size.
  Default: 10 evenly spaced whole numbers, from 3 to the smallest
  group's size when resampling, and from 2 to the size that reaches a
  power of 0.95 (or `power`) in closed form.

- power:

  A target power, such as `0.8`: also solve for the smallest number of
  samples per group (equal groups) whose power reaches it. Analytic
  route only. Default: `NULL`.

- alpha:

  The significance level. Default: `0.05`.

- analytic:

  `NULL` (the default): in closed form when the test has one (the t-test
  and one-way ANOVA), else by resampling. `TRUE`: in closed form, or an
  error. `FALSE`: by resampling.

- n_draws:

  When resampling: the number of studies drawn at each size. Default:
  `1000`.

- conf_level:

  The confidence level of the intervals (`ci_lower`, `ci_upper`).
  Strictly between 0 and 1. Default: `0.95`.

- seed:

  When resampling: an integer seed for the draws. Default: `0`.

- cpus:

  How many threads to use. Results are identical for any number.
  Default: all available CPU cores
  ([`n_cpus()`](https://cmmr.github.io/ecodive/reference/n_cpus.md)).

## Value

A data frame of class `c("ecodive_power", "data.frame")`, with one row
per study size (and metric, when `x` has several: a leading `metric`
column): `size` (or one `n_<group>` column per group, for unequal
sizes), `n_total`, `power`, and Wilson's interval `lower`, `upper` (`NA`
in closed form).

Attributes: `method` (`"alpha_power"`), `test`, `analytic`, `alpha`,
`n_draws` (`NA` in closed form), `conf_level`; the effect size,
`effect_size` (one per metric) and `effect_type` (`"cohen_d"` or
`"cohen_f"`); and with `power`, `power_target` and `size_required` (one
per metric).

## Details

**Effect sizes**

As in Evident, from the pilot's values: for two groups, Cohen's \\d =
\|\bar{x}\_1 - \bar{x}\_2\| / s_p\\; for more, Cohen's \\f =
\sqrt{\sum_g (n_g / N)(\bar{x}\_g - \bar{x})^2} / s_p\\; with the pooled
standard deviation \\s_p^2 = \sum_g (n_g - 1) s_g^2 / (N - k)\\.
Conventionally, \\d\\ = 0.2, 0.5, 0.8 and \\f\\ = 0.1, 0.25, 0.4 are
small, medium and large effects (Cohen 1988).

**Closed form**

- Two groups (`alpha_ttest`): the power of Student's two-sided t-test,
  with both tails, \\df = n_1 + n_2 - 2\\ and noncentrality \\d
  \sqrt{n_1 n_2 / (n_1 + n_2)}\\: `power.t.test(strict = TRUE)` and
  statsmodels' `TTestIndPower`.
  [`alpha_ttest()`](https://cmmr.github.io/ecodive/reference/alpha_wilcoxon.md)
  itself defaults to Welch's test, which has no exact power formula;
  with equal group sizes the two hardly differ.

- More groups (`alpha_lm`): the one-way ANOVA's F test, with \\k - 1\\
  and \\N - k\\ degrees of freedom and noncentrality \\f^2 N\\:
  [`power.anova.test()`](https://rdrr.io/r/stats/power.anova.test.html)
  and statsmodels' `FTestAnovaPower`.

- With `power`, the per-group size is solved for (with
  [`uniroot()`](https://rdrr.io/r/stats/uniroot.html)), rounded up, and
  checked: `size_required` is the smallest whole number whose power
  reaches `power`.

**Resampling**

At each size, `n_draws` studies are drawn from the pilot's values,
`sizes` from each group without replacement (scikit-bio's "ind" mode),
and each is tested as
[`alpha_test()`](https://cmmr.github.io/ecodive/reference/alpha_test.md)
would: Welch's t-test, the Wilcoxon rank-sum test (exact p-values for
small groups), Kruskal-Wallis, or the linear model's F test. Each draw
is tested by the same C code as those functions, all draws of a size at
once. The power is the share of draws with \\p \< \alpha\\, with
Wilson's interval. The draws come from `seed`, one random number stream
per study, so results are identical for any `cpus`.

**Reading the curve**

Power rises with the number of samples. Power from a pilot is
optimistic: the pilot's effect is estimated with error, more so when the
pilot is small. Resampling can't go beyond the pilot's group sizes; the
closed form can, under its assumptions (normal values, equal variances).

**Differences from Evident and scikit-bio**

- Evident solves for the total number of observations; `alpha_power()`
  solves for the number per group (equal groups) and reports both. For
  two groups Evident's total is `2 * ceiling(n)`, as here; for more
  groups it is not rounded.

- Evident tabulates power over `alpha` and the total; `alpha_power()`
  gives a power curve over the sizes, and solves only for the size.

- scikit-bio repeats its draws `num_runs` times; `alpha_power()` makes
  one run of `n_draws` draws, with Wilson's interval. Its grid of sizes
  leaves out its upper end; the default `sizes` includes it.

## References

Cohen, J. (1988). *Statistical Power Analysis for the Behavioral
Sciences* (2nd ed.). Lawrence Erlbaum.

Rahman, G., McDonald, D., Gonzalez, A., Vázquez-Baeza, Y., Jiang, L., et
al. (2023). Determination of effect sizes for power analysis for
microbiome studies using large microbiome databases. *Genes*, 14, 1239.
[doi:10.3390/genes14061239](https://doi.org/10.3390/genes14061239)

## See also

[`alpha_test()`](https://cmmr.github.io/ecodive/reference/alpha_test.md),
[`permanova_power()`](https://cmmr.github.io/ecodive/reference/permanova_power.md),
[`plot.ecodive_power()`](https://cmmr.github.io/ecodive/reference/plot.ecodive_power.md)

## Examples

``` r
    # A pilot study: Shannon diversity of 20 samples in two diets.
    set.seed(1)
    meta <- data.frame(diet = rep(c('A', 'B'), each = 10))
    shannon <- c(rnorm(10, 3.0, 0.4), rnorm(10, 3.4, 0.4))

    # Power of the t-test from the pilot's effect size, and the samples
    # per group for 80% power.
    pwr <- alpha_power(shannon, 'diet', meta, power = 0.8)
    pwr
#> # A data.frame: 10 × 5
#> # Power of Student's t-test (alpha = 0.05; d = 1.19)
#>     size n_total power lower upper
#>    <int>   <int> <dbl> <dbl> <dbl>
#>  1     2       4 0.114    NA    NA
#>  2     3       6 0.205    NA    NA
#>  3     4       8 0.296    NA    NA
#>  4     6      12 0.463    NA    NA
#>  5     7      14 0.536    NA    NA
#>  6     8      16 0.603    NA    NA
#>  7     9      18 0.661    NA    NA
#>  8    11      22 0.758    NA    NA
#>  9    12      24 0.797    NA    NA
#> 10    13      26 0.831    NA    NA
#> # Attributes: method, test, analytic, alpha, n_draws, conf_level, effect_size,
#> #   effect_type, power_target, size_required
    attr(pwr, 'size_required')
#> shannon 
#>      13 
    plot(pwr)


    # The Wilcoxon test, by resampling the pilot.
    alpha_power(shannon, 'diet', meta, test = 'wilcoxon', n_draws = 200)
#> # A data.frame: 7 × 5
#> # Power of Wilcoxon Rank-Sum Test (alpha = 0.05; d = 1.19)
#>    size n_total power lower  upper
#>   <int>   <int> <dbl> <dbl>  <dbl>
#> 1     3       6 0     0     0.0188
#> 2     4       8 0.175 0.129 0.234
#> 3     5      10 0.26  0.204 0.325
#> 4     6      12 0.31  0.25  0.377
#> 5     7      14 0.365 0.301 0.434
#> 6     8      16 0.575 0.506 0.641
#> 7     9      18 1     0.981 1
#> # Attributes: method, test, analytic, alpha, n_draws, conf_level, effect_size,
#> #   effect_type

    # Planning with no pilot: a medium effect (d = 0.5).
    alpha_power(effect_size = 0.5, power = 0.8)
#> # A data.frame: 10 × 5
#> # Power of Student's t-test (alpha = 0.05; d = 0.5)
#>     size n_total  power lower upper
#>    <int>   <int>  <dbl> <dbl> <dbl>
#>  1     2       4 0.0615    NA    NA
#>  2     9      18 0.17      NA    NA
#>  3    16      32 0.278     NA    NA
#>  4    23      46 0.382     NA    NA
#>  5    30      60 0.478     NA    NA
#>  6    36      72 0.553     NA    NA
#>  7    43      86 0.63      NA    NA
#>  8    50     100 0.697     NA    NA
#>  9    57     114 0.754     NA    NA
#> 10    64     128 0.801     NA    NA
#> # Attributes: method, test, analytic, alpha, n_draws, conf_level, effect_size,
#> #   effect_type, power_target, size_required

    # Three groups, one-way ANOVA, f = 0.25.
    alpha_power(effect_size = 0.25, groups = 3, sizes = c(10, 20, 40, 60))
#> # A data.frame: 4 × 5
#> # Power of One-Way ANOVA (alpha = 0.05; f = 0.25)
#>    size n_total power lower upper
#>   <int>   <int> <dbl> <dbl> <dbl>
#> 1    10      30 0.195    NA    NA
#> 2    20      60 0.374    NA    NA
#> 3    40     120 0.676    NA    NA
#> 4    60     180 0.855    NA    NA
#> # Attributes: method, test, analytic, alpha, n_draws, conf_level, effect_size,
#> #   effect_type
```
