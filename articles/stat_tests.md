# Statistical Tests

## Introduction

An ordination plot can suggest that groups of samples differ. ecodive’s
permutation tests check whether the difference is real: does a variable,
such as treatment or body site, explain the distances between samples?

Each test takes a distance matrix (`dm`) from any beta diversity metric,
plus the variable to test: either a vector with one value per sample, or
the name of a column in a data frame of sample metadata (`data`).

| Function | Test | Variable | Question |
|:---|:---|:---|:---|
| [`permanova()`](https://cmmr.github.io/ecodive/reference/permanova.md) | Permutational Multivariate Analysis of Variance | either | Do group centroids differ? How much variance (R²) does it explain? |
| [`permdisp()`](https://cmmr.github.io/ecodive/reference/permdisp.md) | Homogeneity of Multivariate Dispersions | categorical | Do groups differ in their spread? |
| [`anosim()`](https://cmmr.github.io/ecodive/reference/anosim.md) | Analysis of Similarities | categorical | Are distances within groups smaller than between them (ranks)? |
| [`mrpp()`](https://cmmr.github.io/ecodive/reference/mrpp.md) | Multi-Response Permutation Procedure | categorical | Are distances within groups smaller than expected? |
| [`mantel()`](https://cmmr.github.io/ecodive/reference/mantel.md) | Mantel Test | numeric | Do distances correlate with differences in a numeric variable, or with another distance matrix? |
| [`mantel_partial()`](https://cmmr.github.io/ecodive/reference/mantel_partial.md) | Partial Mantel Test | numeric | Do they still, after removing the effect of a third distance matrix? |
| [`mirkat()`](https://cmmr.github.io/ecodive/reference/mirkat.md) | Microbiome Regression-based Kernel Association Test | numeric or two groups | Is composition associated with an outcome, after adjusting for covariates? |

They give the same statistics as `vegan`’s `adonis2()`, `betadisper()`,
[`anosim()`](https://cmmr.github.io/ecodive/reference/anosim.md),
[`mrpp()`](https://cmmr.github.io/ecodive/reference/mrpp.md),
[`mantel()`](https://cmmr.github.io/ecodive/reference/mantel.md), and
`mantel.partial()` (and
[`mirkat()`](https://cmmr.github.io/ecodive/reference/mirkat.md) the
same p-values as `MiRKAT::MiRKAT()`), with permutations run in parallel
C, and the p-values are identical for any number of threads.

The examples use R’s built-in `iris` data, as in
[`vignette('ordination')`](https://cmmr.github.io/ecodive/articles/ordination.md):
150 flowers, four measurements each, and three species.

``` r

library(ecodive)

dm <- bray(iris[, 1:4])
```

## PERMANOVA

[`permanova()`](https://cmmr.github.io/ecodive/reference/permanova.md)
is the most widely used test. Give the grouping variable as a column
name of `data`, or as a vector.

``` r

res <- permanova(dm, 'Species', iris)
res
#> Permutational multivariate analysis of variance (PERMANOVA) of Bray-Curtis Dissimilarity
#> 
#> F = 532.7, p = 0.001, z = 577.6
#> Permutations: 999 (free)
#> 
#> Model R2 = 0.8788. Model tested as a whole:
#> 
#>           Df SumOfSqs     R2     F Pr(>F)    
#> Model      2   2.3173 0.8788 532.7  0.001 ***
#> Residual 147   0.3197 0.1212                 
#> Total    149   2.6370 1.0000                 
#> ---
#> Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1
```

Species explain most of the variation between flowers (`R2`), and no
permutation of the labels did as well (`p`). The p-value cannot be
smaller than 1 / (`permutations` + 1), so use more permutations for a
more precise one.

[`plot()`](https://rdrr.io/r/graphics/plot.default.html) shows the
pseudo-F of every permutation, and the observed one far beyond them:

``` r

plot(res)
```

![](stat_tests_files/figure-html/unnamed-chunk-4-1.png)

A `formula` tests several variables at once. `by = 'terms'` tests each
in turn, as `adonis2()` does, and `strata` restricts permutations to
within blocks (such as subjects in a repeated-measures design).

``` r

permanova(dm, data = iris, formula = ~ Species + Sepal.Width, by = 'terms')
#> Permutational multivariate analysis of variance (PERMANOVA) of Bray-Curtis Dissimilarity
#> 
#> F = 825, p = 0.001, z = 1105
#> Permutations: 999 (free)
#> 
#> Model R2 = 0.9443. Terms added sequentially (first to last):
#> 
#>              Df SumOfSqs     R2      F Pr(>F)    
#> Species       2   2.3173 0.8788 1151.7  0.001 ***
#> Sepal.Width   1   0.1728 0.0655  171.8  0.001 ***
#> Residual    146   0.1469 0.0557                  
#> Total       149   2.6370 1.0000                  
#> ---
#> Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1
```

## Checking the spread

PERMANOVA can also give a small p-value when groups have the same center
but different spreads.
[`permdisp()`](https://cmmr.github.io/ecodive/reference/permdisp.md)
tests the spread on its own; a significant result means a PERMANOVA
difference may come partly or wholly from dispersion.

``` r

res <- permdisp(dm, 'Species', iris)
#> Warning: Some squared distances to group centres are negative, and were set to
#> 0.
res
#> Homogeneity of multivariate dispersions (PERMDISP) of Bray-Curtis Dissimilarity
#> 
#> F = 0.5676, p = 0.573, z = -0.4401
#> Permutations: 999 (free)
#> 
#> Distances to group centroids:
#>     setosa versicolor  virginica 
#>    0.03781    0.04248    0.04103 
#> 
#>            Df  Sum Sq   Mean Sq     F N.Perm Pr(>F)
#> Groups      2 0.00057 0.0002852 0.568    999  0.573
#> Residuals 147 0.07386 0.0005024
plot(res)
```

![](stat_tests_files/figure-html/unnamed-chunk-6-1.png)

Here the three species are equally spread, so the PERMANOVA result above
reflects a real difference in their centers. The warning comes from
Bray-Curtis distances not being Euclidean: a flower can then sit at a
negative squared distance from its species’ center, which
[`permdisp()`](https://cmmr.github.io/ecodive/reference/permdisp.md)
sets to zero (Anderson 2006).

## ANOSIM and MRPP

[`anosim()`](https://cmmr.github.io/ecodive/reference/anosim.md)
compares the ranks of distances within and between groups. `R` near 1
means every group is distinct, and near 0 means no difference.
[`mrpp()`](https://cmmr.github.io/ecodive/reference/mrpp.md) compares
the average distance within groups with what random groups would give.

``` r

anosim(dm, 'Species', iris)
#> Analysis of similarities (ANOSIM) of Bray-Curtis Dissimilarity
#> 
#> R = 0.8576, p = 0.001, z = 79.4
#> Permutations: 999 (free)
#> 
#> Mean rank of the distances, between and within groups:
#>            pairs mean_rank
#> Between     7500   7163.90
#> setosa      1225   2239.66
#> versicolor  1225   2457.85
#> virginica   1225   2418.15

res <- mrpp(dm, 'Species', iris)
res
#> Multi-response permutation procedure (MRPP) of Bray-Curtis Dissimilarity
#> 
#> delta = 0.05795, p = 0.001, z = -78.9
#> Permutations: 999 (free)
#> 
#> Mean within-group distances (weights: n):
#>        setosa versicolor virginica
#> delta 0.05502     0.0602   0.05861
#> n          50         50        50
#> 
#> Expected delta: 0.158
#> Chance-corrected within-group agreement A: 0.6332
```

[`plot()`](https://rdrr.io/r/graphics/plot.default.html) of an MRPP
result shows each group’s mean within-group distance, with their
weighted mean (the observed \delta) and the mean of all distances (the
\delta expected by chance); `type = 'null'` shows the permutations
instead, as for the other tests.

``` r

plot(res)
```

![](stat_tests_files/figure-html/unnamed-chunk-8-1.png)

## Pairwise comparisons

When an overall test finds that the groups differ, the next question is
usually which ones. `pairwise = TRUE` reruns the test on each pair of
groups’ samples, and adjusts the pairs’ p-values for multiple testing
(Holm’s method by default; `p_adjust = 'BH'` controls the false
discovery rate instead). The overall result is unchanged.

``` r

res <- permanova(dm, 'Species', iris, pairwise = TRUE)
res$pairwise
#>                               F        R2         z   n n_perm p_value
#> setosa-versicolor     552.51266 0.8493496 412.88785 100    999   0.001
#> setosa-virginica     1001.54509 0.9108722 688.94049 100    999   0.001
#> versicolor-virginica   91.82959 0.4837475  75.54295 100    999   0.001
#>                      p_adjusted
#> setosa-versicolor         0.003
#> setosa-virginica          0.003
#> versicolor-virginica      0.003
```

`p_value` is each pair’s own permutation p-value, and `p_adjusted` the
value to report.
[`anosim()`](https://cmmr.github.io/ecodive/reference/anosim.md) and
[`mrpp()`](https://cmmr.github.io/ecodive/reference/mrpp.md) take the
same arguments, and
[`permdisp()`](https://cmmr.github.io/ecodive/reference/permdisp.md)
adds adjusted p-values to its pairwise t tests:

``` r

permdisp(dm, 'Species', iris, pairwise = TRUE)$pairwise
#> Warning: Some squared distances to group centres are negative, and were set to
#> 0.
#>                               t Df          z   n n_perm   p_value p_value_perm
#> setosa-versicolor    -1.0328277 98 -1.0325057 100    999 0.3042267        0.294
#> setosa-virginica     -0.7327500 98 -0.7079531 100    999 0.4654599        0.471
#> versicolor-virginica  0.3204074 98  0.2900848 100    999 0.7493417        0.764
#>                      p_adjusted p_adjusted_perm
#> setosa-versicolor     0.9126800           0.882
#> setosa-virginica      0.9309198           0.942
#> versicolor-virginica  0.9309198           0.942
```

## Mantel test

[`mantel()`](https://cmmr.github.io/ecodive/reference/mantel.md)
correlates `dm` with a numeric variable, or with a second distance
matrix: here, whether flowers with similar petals also have similar
sepals. `method` can be `'pearson'`, `'spearman'`, or `'kendall'`.

``` r

sepals <- bray(iris[, 1:2])
petals <- bray(iris[, 3:4])

res <- mantel(sepals, petals, method = 'spearman')
res
#> Mantel test (Spearman) of Bray-Curtis Dissimilarity and Bray-Curtis Dissimilarity
#> 
#> r = 0.69, p = 0.001, z = 35.65
#> Permutations: 999 (free)
#> 
#> Correlation: Spearman's rank correlation rho
#> Alternative: greater (r is more positive than by chance)
#> Samples: 150
plot(res)
```

![](stat_tests_files/figure-html/unnamed-chunk-11-1.png)

[`mantel_partial()`](https://cmmr.github.io/ecodive/reference/mantel_partial.md)
removes the effect of a third set of distances, `given`: here, whether
sepals and petals still match after accounting for petal width alone.

``` r

mantel_partial(sepals, petals, given = 'Petal.Width', data = iris, method = 'spearman')
#> Partial Mantel test (Spearman) of Bray-Curtis Dissimilarity and Bray-Curtis Dissimilarity
#> 
#> r = 0.3918, p = 0.001, z = 12.4
#> Permutations: 999 (free)
#> 
#> Correlation: Spearman's rank correlation rho
#> Alternative: greater (r is more positive than by chance)
#> Samples: 150
```

[`mantel_correlogram()`](https://cmmr.github.io/ecodive/reference/mantel_correlogram.md)
splits the pairs of samples into classes by a second distance, usually
geographic, and runs a Mantel test for each class: how similarity
changes with distance. Here, petal measurements stand in for
coordinates: flowers with close petals have similar sepals (a positive
statistic), and those with distant petals dissimilar ones.

``` r

res <- mantel_correlogram(sepals, iris[, 3:4])
res
#> # A data.frame: 15 × 7
#> # Mantel correlogram of Bray-Curtis Dissimilarity
#>    class_from class_to class_mid n_pairs       r p_value p_adjusted
#>         <dbl>    <dbl>     <dbl>   <int>   <dbl>   <dbl>      <dbl>
#>  1      0        0.418     0.209    1987  0.385    0.001      0.001
#>  2      0.418    0.835     0.626    1383  0.29     0.001      0.002
#>  3      0.835    1.25      1.04      987  0.189    0.001      0.003
#>  4      1.25     1.67      1.46      795  0.107    0.001      0.004
#>  5      1.67     2.09      1.88      648 -0.0104   0.24       0.24
#>  6      2.09     2.51      2.3       565 -0.0948   0.001      0.006
#>  7      2.51     2.92      2.71      791 -0.11     0.001      0.007
#>  8      2.92     3.34      3.13      793 NA       NA         NA
#>  9      3.34     3.76      3.55      798 NA       NA         NA
#> 10      3.76     4.18      3.97      761 NA       NA         NA
#> 11      4.18     4.59      4.38      672 NA       NA         NA
#> 12      4.59     5.01      4.8       560 NA       NA         NA
#> 13      5.01     5.43      5.22      263 NA       NA         NA
#> 14      5.43     5.85      5.64      140 NA       NA         NA
#> 15      5.85     6.26      6.05       32 NA       NA         NA
#> # Attributes: breaks, method, alternative, p_adjust, progressive, n_perm,
#> #   permutation, r_perm
plot(res)
```

![](stat_tests_files/figure-html/unnamed-chunk-13-1.png)

[`mantel_regression()`](https://cmmr.github.io/ecodive/reference/mantel_regression.md)
regresses `dm` on several distance matrices at once (multiple regression
on distance matrices, MRM), with a permutation p-value for each term and
for the whole model: here, which of petal length, petal width and
species explains the differences in sepals. A numeric column’s distances
are its differences, and a factor’s are 0 (same species) or 1
(different).

``` r

res <- mantel_regression(sepals ~ Petal.Length + Petal.Width + Species, data = iris)
res
#> Multiple Regression on Distance Matrices of Bray-Curtis Dissimilarity
#> 
#> R2 = 0.5388, F = 4350, p = 0.001
#> Permutations: 999 (free)
#> Regression: least squares on the distances
#> Samples: 150 (11175 pairs)
#> 
#>          term  estimate std_estimate      t p_value
#>   (Intercept)   0.04423               88.77   1.000
#>  Petal.Length   0.02926        1.039  65.36   0.001
#>   Petal.Width  -0.01933      -0.2884 -17.85   0.001
#>       Species -0.007284     -0.07981 -8.541   0.001
plot(res)
```

![](stat_tests_files/figure-html/unnamed-chunk-14-1.png)

## Kernel tests

[`mirkat()`](https://cmmr.github.io/ecodive/reference/mirkat.md) is the
microbiome regression-based kernel association test (MiRKAT; Zhao et
al. 2015). It turns each distance matrix into a kernel of similarities
between samples, regresses the outcome on the covariates (`formula`),
and asks whether samples with similar communities have similar
residuals. A numeric outcome is continuous (a linear model) and a
categorical one with two groups is binary (a logistic model). P-values
come from the test’s exact small-sample null distribution by default
(`p_method = 'davies'`), or from permutations: here, whether sepal shape
is associated with petal length within species.

``` r

mirkat(sepals, 'Petal.Length', iris, formula = ~ Species)
#> Microbiome Regression-based Kernel Association Test of Bray-Curtis Dissimilarity
#> 
#> Q = 16.57, p < 2.2e-16
#> Permutations: 0
#> 
#> Outcome: continuous (linear model)
#> Covariates: 2
#> Samples: 150
#> Kernel p-values: exact small-sample test
```

With a list of distance matrices, each is tested, and an omnibus p-value
asks whether any of them is associated with the outcome, allowing for
having tried several: here, whether sepals or petals distinguish
*versicolor* from *virginica*.

``` r

two <- iris[iris$Species != 'setosa', ]
res <- mirkat(list(sepals = bray(two[, 1:2]), petals = bray(two[, 3:4])), 'Species', two)
res
#> Microbiome Regression-based Kernel Association Test
#> 
#> min_p = 0.001, p = 0.001, z = NA
#> Permutations: 999 (free)
#> 
#> Outcome: binary (logistic model)
#> Covariates: 0
#> Samples: 100
#> Kernel p-values: exact small-sample test
#> Omnibus: minimum p-value, by permutation
#> 
#>  metric      Q   p_value
#>  sepals  1.318 3.934e-07
#>  petals 13.980 1.311e-26
plot(res)
```

![](stat_tests_files/figure-html/unnamed-chunk-16-1.png)

## How many samples?

Before a study, the question is the reverse: how many samples would a
test need to detect the differences seen in a pilot study?
[`permanova_power()`](https://cmmr.github.io/ecodive/reference/permanova_power.md)
draws studies of several sizes from a pilot distance matrix, runs
[`permanova()`](https://cmmr.github.io/ecodive/reference/permanova.md)
on each, and reports the share that are significant: the power at each
size (Kelly et al. 2015). Here the pilot is 12 flowers each of two
species, compared on their sepals alone.

``` r

pilot <- iris[c(51:62, 101:112), ]
pwr   <- permanova_power(bray(pilot[, 1:2]), 'Species', pilot,
                         n_draws = 100, permutations = 199)
pwr
#> # A data.frame: 9 × 8
#> # PERMANOVA Power of Bray-Curtis Dissimilarity (alpha = 0.05; pilot omega^2 = 0.067)
#>    size n_total power  lower upper statistic r_squared omega_squared
#>   <int>   <int> <dbl>  <dbl> <dbl>     <dbl>     <dbl>         <dbl>
#> 1     3       6  0    0      0.037      1.98     0.27         0.0824
#> 2     4       8  0.05 0.0215 0.112      2.07     0.209        0.0725
#> 3     5      10  0.05 0.0215 0.112      1.87     0.163        0.055
#> 4     6      12  0.13 0.0776 0.21       2.32     0.166        0.0777
#> 5     7      14  0.13 0.0776 0.21       2.34     0.15         0.0748
#> 6     8      16  0.13 0.0776 0.21       2.41     0.137        0.0713
#> 7     9      18  0.14 0.0853 0.221      2.65     0.135        0.0768
#> 8    10      20  0.07 0.0343 0.137      2.39     0.115        0.0625
#> 9    11      22  0.1  0.0552 0.174      2.74     0.119        0.0716
#> # Attributes: method, alpha, n_draws, permutations, replace, conf_level,
#> #   statistic, r_squared, omega_squared
plot(pwr)
```

![](stat_tests_files/figure-html/unnamed-chunk-17-1.png)

`attr(pwr, 'omega_squared')` is the effect size the pilot shows. Plan
for a size whose power reaches the target, often 0.8, and allow for a
pilot’s optimism: its effect is estimated with error.

[`alpha_power()`](https://cmmr.github.io/ecodive/reference/alpha_power.md)
does the same for tests of alpha diversity values: in closed form for
the t-test and the one-way ANOVA, from the pilot’s Cohen’s d or f (or
one you give), and by resampling the pilot for rank tests. `power = 0.8`
solves for the samples per group.

``` r

alpha_power(pilot$Sepal.Width, 'Species', pilot, power = 0.8)
#> # A data.frame: 10 × 5
#> # Power of Student's t-test (alpha = 0.05; d = 0.366)
#>     size n_total  power lower upper
#>    <int>   <int>  <dbl> <dbl> <dbl>
#>  1     2       4 0.0562    NA    NA
#>  2    15      30 0.162     NA    NA
#>  3    28      56 0.27      NA    NA
#>  4    41      82 0.374     NA    NA
#>  5    54     108 0.47      NA    NA
#>  6    67     134 0.557     NA    NA
#>  7    80     160 0.634     NA    NA
#>  8    93     186 0.7       NA    NA
#>  9   106     212 0.756     NA    NA
#> 10   119     238 0.803     NA    NA
#> # Attributes: method, test, analytic, alpha, n_draws, conf_level, effect_size,
#> #   effect_type, power_target, size_required
alpha_power(pilot$Sepal.Width, 'Species', pilot, test = 'wilcoxon', n_draws = 200)
#> # A data.frame: 9 × 5
#> # Power of Wilcoxon Rank-Sum Test (alpha = 0.05; d = 0.366)
#>    size n_total power    lower  upper
#>   <int>   <int> <dbl>    <dbl>  <dbl>
#> 1     3       6 0     0        0.0188
#> 2     4       8 0.005 0.000883 0.0278
#> 3     5      10 0.005 0.000883 0.0278
#> 4     6      12 0.005 0.000883 0.0278
#> 5     7      14 0     0        0.0188
#> 6     8      16 0     0        0.0188
#> 7     9      18 0     0        0.0188
#> 8    10      20 0     0        0.0188
#> 9    11      22 0     0        0.0188
#> # Attributes: method, test, analytic, alpha, n_draws, conf_level, effect_size,
#> #   effect_type
```

[`composition_power()`](https://cmmr.github.io/ecodive/reference/composition_power.md)
estimates the power to show that groups differ in their mean taxa
composition, by Dirichlet-multinomial simulation (as the HMP package
does).

## Running tests by name

[`dist_test()`](https://cmmr.github.io/ecodive/reference/dist_test.md)
runs any test by name, as
[`dist_ord()`](https://cmmr.github.io/ecodive/reference/dist_ord.md)
does for ordinations. It checks that the variable suits the test
(categorical or numeric), and names are matched forgivingly: `'adonis2'`
finds `permanova` and `'betadisper'` finds `permdisp`.

``` r

dist_test(dm, 'adonis2', 'Species', iris)
#> Permutational multivariate analysis of variance (PERMANOVA) of Bray-Curtis Dissimilarity
#> 
#> F = 532.7, p = 0.001, z = 577.6
#> Permutations: 999 (free)
#> 
#> Model R2 = 0.8788. Model tested as a whole:
#> 
#>           Df SumOfSqs     R2     F Pr(>F)    
#> Model      2   2.3173 0.8788 532.7  0.001 ***
#> Residual 147   0.3197 0.1212                 
#> Total    149   2.6370 1.0000                 
#> ---
#> Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1
```

Each result converts to a one-row data frame with the same columns, so
several tests combine into one table.

`mirkat` tests a numeric or two-group variable, so it is left out here,
where `Species` has three.

``` r

tests <- setdiff(list_dist_tests(val = 'id', groups = 'categorical'), 'mirkat')

do.call(rbind, lapply(tests, function (test)
  as.data.frame(dist_test(dm, test, 'Species', iris)) ))
#> Warning: Some squared distances to group centres are negative, and were set to
#> 0.
#>        test stat_name    statistic p_value           z n_perm
#> 1    anosim         R   0.85763011   0.001  79.3963367    999
#> 2      mrpp     delta   0.05794548   0.001 -78.9020283    999
#> 3 permanova         F 532.74262193   0.001 577.5590509    999
#> 4  permdisp         F   0.56763808   0.573  -0.4401028    999
```

## Reproducibility

Permutations come from ecodive’s own random number generator, set by
`seed` (default `0`), so the same call always gives the same p-value, on
any computer and with any number of `cpus`. R’s
[`set.seed()`](https://rdrr.io/r/base/Random.html) has no effect.

``` r

identical(
  permanova(dm, 'Species', iris, seed = 1, cpus = 1),
  permanova(dm, 'Species', iris, seed = 1, cpus = 2) )
#> [1] TRUE
```
