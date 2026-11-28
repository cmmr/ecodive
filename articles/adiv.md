# Alpha Diversity

## Input Matrix

We will use the `ex_counts` dataset included with ecodive. This feature
table contains counts of bacterial genera across various samples.

``` r

library(ecodive)

counts <- rarefy(ex_counts)
t(counts)
#>                   Saliva Gums Nose Stool
#> Streptococcus        162  309    6     1
#> Bacteroides            2    2    0   341
#> Corynebacterium        0    0  171     1
#> Haemophilus          180   34    0     1
#> Propionibacterium      1    0   82     0
#> Staphylococcus         0    0   86     1
```

## Alpha Diversity

Alpha diversity measures diversity within a single sample. In `ecodive`,
metrics are grouped into categories based on the aspect of diversity
they quantify.

### Richness Metrics

Richness metrics estimate the number of distinct features (e.g., genera)
in a sample. The simplest metric,
[`observed()`](https://cmmr.github.io/ecodive/reference/observed.md),
counts features with non-zero abundance.

``` r

# Equivalent to rowSums(counts > 0)
observed(counts)
#> Saliva   Gums   Nose  Stool 
#>      4      3      4      5 
```

The **Chao1** estimator extends this by inferring the number of
unobserved, low-abundance features based on the ratio of singletons
(`counts == 1`) to doubletons (`counts == 2`).

``` r

# Infers 3 unobserved genera
chao1(c(1, 1, 1, 1, 2, 5, 5, 5))
#> [1] 11

# Infers no unobserved genera
chao1(c(1, 2, 2, 2, 2, 5, 5, 5))
#> [1] 8

chao1(counts)
#> Saliva   Gums   Nose  Stool 
#>      4      3      4     11 
```

By default,
[`chao1()`](https://cmmr.github.io/ecodive/reference/chao1.md) is the
bias-corrected estimator, as in scikit-bio and QIIME 2.
`chao1(bias_corrected = FALSE)` gives the classic formula, which is
larger when there are few doubletons.

### Diversity Metrics

Diversity metrics account for both richness and evenness (how equally
abundances are distributed).

**Simpson’s index** is often used as a measure of evenness, representing
the probability that two randomly selected individuals belong to
different species.

``` r

# High Evenness (0.8) vs Low Evenness (0.07)
simpson(c(20, 20, 20, 20, 20))
#> [1] 0.8
simpson(c(100, 1, 1, 1, 1))
#> [1] 0.07507396

# Stool < Gums < Saliva < Nose
sort(simpson(counts))
#>      Stool       Gums     Saliva       Nose 
#> 0.02302037 0.18806133 0.50725478 0.63539593 
```

The **Shannon diversity index** (entropy) is another common metric that
weights both richness and evenness.

``` r

# High richness, High evenness
shannon(rep(100, 100))
#> [1] 4.60517

# Stool < Gums < Saliva < Nose
sort(shannon(counts))
#>      Stool       Gums     Saliva       Nose 
#> 0.07927797 0.35692121 0.74119910 1.10615349 
```

### Dominance Metrics

Dominance metrics focus on the abundance of the most common species. The
**Berger-Parker** index is the proportional abundance of the single most
abundant feature.

``` r

# Stool is dominated by Bacteroides (341/345 counts -> ~0.99)
# Nose is more balanced; Corynebacterium is max (171/345 counts -> ~0.49)
sort(berger(counts))
#>      Nose    Saliva      Gums     Stool 
#> 0.4956522 0.5217391 0.8956522 0.9884058 
```

### Evenness Metrics

Evenness metrics measure how equally the observed features share the
sample, apart from how many there are. **Pielou’s evenness** is
Shannon’s entropy divided by its largest possible value, \ln n for n
observed features; QIIME 2’s `core-metrics` reports it.

``` r

# Perfectly even (1) vs dominated by one genus (0.13)
pielou(c(20, 20, 20, 20, 20))
#> [1] 1
pielou(c(100, 1, 1, 1, 1))
#> [1] 0.1344212

# Stool < Gums < Saliva < Nose
sort(pielou(counts))
#>      Stool       Gums     Saliva       Nose 
#> 0.04925817 0.32488369 0.53466213 0.79792108 
```

[`heip()`](https://cmmr.github.io/ecodive/reference/heip.md),
[`simpson_evenness()`](https://cmmr.github.io/ecodive/reference/simpson_evenness.md)
and
[`mcintosh_evenness()`](https://cmmr.github.io/ecodive/reference/mcintosh_evenness.md)
are other evenness indices.

### Hill Numbers

The **Hill numbers** ^qD are the “effective number of species”: how many
equally abundant features would give the same diversity. The order q
sets how much weight abundant features get, and unifies the common
indices: q = 0 is richness, q = 1 is the exponential of Shannon’s
entropy, q = 2 is the inverse Simpson index, and q = \infty is the
inverse Berger-Parker index.

``` r

# A diversity profile: q = 0, 1, 2 and Inf
sapply(c(0, 1, 2, Inf), function (q) hill(counts, q = q))
#>        [,1]     [,2]     [,3]     [,4]
#> Saliva    4 2.098450 2.029446 1.916667
#> Gums      3 1.428923 1.231620 1.116505
#> Nose      4 3.022709 2.742701 2.017544
#> Stool     5 1.082505 1.023563 1.011730
```

[`renyi()`](https://cmmr.github.io/ecodive/reference/renyi.md) and
[`tsallis()`](https://cmmr.github.io/ecodive/reference/tsallis.md) are
the entropies of the same orders.

### Coverage

**Good’s coverage**, 1 - F_1 / X_T, estimates the fraction of the
community’s individuals that belong to features seen in the sample:
values near 1 mean that deeper sequencing would find few new features.

``` r

goods_coverage(counts)
#>    Saliva      Gums      Nose     Stool 
#> 0.9971014 1.0000000 1.0000000 0.9884058 
```

### Equal Depth or Equal Coverage

Rarefying throws reads away to make samples equally deep. Instead,
[`hill_extrapolation()`](https://cmmr.github.io/ecodive/reference/hill_extrapolation.md)
estimates each sample’s Hill numbers (q = 0, 1, 2) at any depth, by
rarefaction below its size and extrapolation above it, with its sample
coverage there and its asymptotic estimates (Chao et al. 2014, as iNEXT
does), and [`plot()`](https://rdrr.io/r/graphics/plot.default.html)
draws the curves.
[`hill_standardize()`](https://cmmr.github.io/ecodive/reference/hill_extrapolation.md)
then gives every sample’s Hill numbers at one common **coverage** (the
default: equally complete samples, as Chao & Jost 2012 recommend) or one
common depth, ready to compare or test. Bootstrap intervals come with
`n_boot`.

``` r

hill_standardize(ex_counts, n_boot = 0)
#> # A matrix: 4 samples x 3 orders
#> # Hill numbers at coverage 0.9967
#>          q0   q1   q2
#> Saliva 3.92 2.1  2.03
#> Gums   3.61 1.44 1.23
#> Nose   4.72 3.1  2.76
#> Stool  7.92 1.05 1.01
#> # Attributes: depth, coverage, method, level, base, conf_level

# The depth each sample needs to reach that coverage
round(attr(hill_standardize(ex_counts, n_boot = 0), 'depth'))
#> Saliva   Gums   Nose  Stool 
#>    318    336    205   1230 
```

### Several Metrics at Once

[`alpha_div()`](https://cmmr.github.io/ecodive/reference/alpha_div.md)
computes one metric per call, and always returns one value per sample.
To collect several metrics in a matrix, call it for each:

``` r

sapply(c('observed', 'shannon', 'pielou', 'goods_coverage'), alpha_div, counts = counts)
#>        observed    shannon     pielou goods_coverage
#> Saliva        4 0.74119910 0.53466213      0.9971014
#> Gums          3 0.35692121 0.32488369      1.0000000
#> Nose          4 1.10615349 0.79792108      1.0000000
#> Stool         5 0.07927797 0.04925817      0.9884058
```

### Testing Alpha Diversity

[`alpha_test()`](https://cmmr.github.io/ecodive/reference/alpha_test.md)
tests whether a grouping, or a numeric variable, explains differences in
alpha diversity, testing each metric (column) separately: Wilcoxon’s
rank-sum test
([`alpha_wilcoxon()`](https://cmmr.github.io/ecodive/reference/alpha_wilcoxon.md)),
Welch’s t-test
([`alpha_ttest()`](https://cmmr.github.io/ecodive/reference/alpha_wilcoxon.md)),
the Kruskal-Wallis test with Dunn’s post-hoc tests
([`alpha_kruskal()`](https://cmmr.github.io/ecodive/reference/alpha_wilcoxon.md)),
linear and mixed models
([`alpha_lm()`](https://cmmr.github.io/ecodive/reference/alpha_wilcoxon.md)),
and Spearman’s or Pearson’s correlation
([`alpha_cor()`](https://cmmr.github.io/ecodive/reference/alpha_wilcoxon.md)).
Test values that are comparable across samples: rarefied
([`alpha_div_rarefied()`](https://cmmr.github.io/ecodive/reference/rarefied_diversity.md)),
standardized to one coverage
([`hill_standardize()`](https://cmmr.github.io/ecodive/reference/hill_extrapolation.md)),
or with log depth in the model.

``` r

set.seed(1)
counts <- matrix(rpois(24 * 30, 3), 24, 30)
counts[17:24, 1:8] <- 0
meta <- data.frame(
  diet    = rep(c('A', 'B', 'C'), each = 8),
  subject = rep(paste0('P', 1:8), 3) )
adiv <- sapply(c('shannon', 'observed'), alpha_div, counts = counts)

alpha_test(adiv, 'kruskal', 'diet', meta, pairwise = TRUE)
#> # A data.frame: 2 x 7
#> # Kruskal-Wallis Test
#>   metric       n n_groups     h   dof epsilon_squared  p_value
#>   <chr>    <int>    <int> <dbl> <dbl>           <dbl>    <dbl>
#> 1 shannon     24        3  18.2     2           0.793 0.000109
#> 2 observed    24        3  16.6     2           0.723 0.000245
#> # Attributes: method, posthoc, p_adjust, pairwise, values
#> 
#> # A data.frame: 6 x 10
#> # Dunn's tests (p-values adjusted by Holm's method)
#>   metric   group1 group2    n1    n2 mean_rank1 mean_rank2      z  p_value
#>   <chr>    <chr>  <chr>  <int> <int>      <dbl>      <dbl>  <dbl>    <dbl>
#> 1 shannon  A      B          8     8       13.5       19.5 -1.7     0.0897
#> 2 shannon  A      C          8     8       13.5        4.5  2.55    0.0109
#> 3 shannon  B      C          8     8       19.5        4.5  4.24  2.21e-05
#> 4 observed A      B          8     8       15.3       17.7 -0.689    0.491
#> 5 observed A      C          8     8       15.3        4.5  3.14   0.00171
#> 6 observed B      C          8     8       17.7        4.5  3.83  0.000131
#> # ... 1 more column: p_adjusted <dbl>
```

Each subject here was sampled on every diet. Repeated samples of a
subject aren’t independent, so give the subject a random intercept, as
`lme4::lmer()` does; `pairwise = TRUE` compares the diets within the one
model, as emmeans’ [`pairs()`](https://rdrr.io/r/graphics/pairs.html),
with Satterthwaite’s degrees of freedom:

``` r

alpha_lm(adiv, ~ diet + (1 | subject), meta, groups = 'diet', pairwise = TRUE)
#> # A data.frame: 2 x 8
#> # Linear Mixed Model: F-tests of each term (marginal)
#>   metric   term     df  sum_sq mean_sq     f den_df  p_value
#>   <chr>    <chr> <int>   <dbl>   <dbl> <dbl>  <dbl>    <dbl>
#> 1 shannon  diet      2   0.514   0.257   203     21 1.87e-14
#> 2 observed diet      2 321     161       241     14 1.43e-11
#> # Attributes: method, formula, groups, by, conf_level, p_adjust, pairwise,
#> #   random, random_sd, resid_sd, values
#> 
#> # A data.frame: 6 x 11
#> # Pairwise contrasts (p-values adjusted by Holm's method)
#>   metric   group1 group2 estimate     se   dof     t ci_lower ci_upper  p_value
#>   <chr>    <chr>  <chr>     <dbl>  <dbl> <dbl> <dbl>    <dbl>    <dbl>    <dbl>
#> 1 shannon  A      B        -0.04  0.0178    21 -2.24   -0.077 -0.00292   0.0358
#> 2 shannon  A      C         0.289 0.0178    21 16.2     0.252  0.326   2.41e-13
#> 3 shannon  B      C         0.329 0.0178    21 18.4     0.292  0.366   1.88e-14
#> 4 observed A      B        -0.5   0.408     14 -1.22   -1.38   0.376      0.241
#> 5 observed A      C         7.5   0.408     14 18.4     6.62   8.38    3.39e-11
#> 6 observed B      C         8     0.408     14 19.6     7.12   8.88    1.42e-11
#> # ... 1 more column: p_adjusted <dbl>
```

[`plot()`](https://rdrr.io/r/graphics/plot.default.html) draws a
metric’s values by group, with brackets labelled by the pairs’ p-values
(`type = "forest"` for the pairs’ effects and intervals).

### Phylogenetic Metrics

Phylogenetic metrics use a phylogenetic tree to incorporate evolutionary
distance. **Faith’s Phylogenetic Diversity (PD)** calculates the total
branch length spanned by the features present in a sample.

``` r

# ex_tree:
#
#       +----------44---------- Haemophilus
#   +-2-|
#   |   +----------------68---------------- Bacteroides  
#   |                      
#   |             +---18---- Streptococcus
#   |      +--12--|       
#   |      |      +--11-- Staphylococcus
#   +--11--|              
#          |      +-----24----- Corynebacterium
#          +--12--|
#                 +--13-- Propionibacterium


faith(c(Propionibacterium = 1, Corynebacterium = 1), tree = ex_tree)
#> [1] 60

faith(c(Propionibacterium = 1, Haemophilus = 1), tree = ex_tree)
#> [1] 82

# Nose < Gums < Saliva < Stool
sort(faith(counts, tree = ex_tree))
#>   Nose   Gums Saliva  Stool 
#>    101    155    180    202 
```

### Rarefaction Curves

A **rarefaction curve** shows a sample’s diversity as it is subsampled
to ever smaller depths. A curve that levels off says the sample was
sequenced deeply enough; the curves also help choose a depth to rarefy
to.
[`rarefaction_curve()`](https://cmmr.github.io/ecodive/reference/rarefaction_curve.md)
computes richness exactly (the expected number of features in a random
subsample, with its standard deviation), and any other metric by
rarefying `times` times at each depth. Every row also has the expected
sample coverage at that depth. Use the unrarefied counts:

``` r

rarefaction_curve(ex_counts, n_depths = 5)
#> # A data.frame: 17 × 6
#> # Rarefaction curves
#>    sample metric   depth value    sd coverage
#>    <chr>  <chr>    <int> <dbl> <dbl>    <dbl>
#>  1 Saliva observed     1  1    0        0.491
#>  2 Saliva observed   253  3.66 0.51     0.996
#>  3 Saliva observed   345  4    0        0.997
#>  4 Gums   observed     1  1    0        0.811
#>  5 Gums   observed   253  3.31 0.774    0.996
#>  6 Gums   observed   506  4.11 0.722    0.997
#>  7 Gums   observed   758  4.71 0.497    0.998
#>  8 Gums   observed   886  5    0        0.998
#>  9 Nose   observed     1  1    0        0.359
#> 10 Nose   observed   253  4.87 0.702    0.997
#> 11 Nose   observed   506  5.5  0.611    0.998
#> 12 Nose   observed   758  5.88 0.342    0.999
#> 13 Nose   observed  1011  6    0        1
#> 14 Stool  observed     1  1    0        0.987
#> 15 Stool  observed   253  2.65 0.982    0.993
#> 16 Stool  observed   506  4.29 0.762    0.993
#> 17 Stool  observed   615  5    0        0.994
#> # Attributes: totals, analytic, times, average

# Shannon diversity by resampling; a line at a planned depth of 345.
rc <- rarefaction_curve(ex_counts, c('observed', 'shannon'))
plot(rc, 'shannon', depth = 345)

# Rarefy each sample to 99.5% expected coverage instead of one depth.
# Stool's estimated coverage (99.4%) falls short, so it is dropped.
rowSums(rarefy(ex_counts, coverage = 0.995))
#> Saliva   Gums   Nose 
#>    220    136    120 
```

## Formulas

Given:

- n : Number of features (e.g. species, OTUs, ASVs).
- X_i : Integer count of the i-th feature.
- X_T : Total of all counts (sequencing depth). X_T = \sum\_{i=1}^{n}
  X_i
- P_i : Proportional abundance of the i-th feature. P_i = X_i / X_T
- F_1 : Number of singletons (X_i = 1).
- F_2 : Number of doubletons (X_i = 2).
- H : Shannon’s entropy, -\sum\_{i=1}^{n} P_i \ln P_i.
- q : The order of a Hill number or entropy (`q`, default 2).

[TABLE]

### Abundance-based Coverage Estimator (ACE)

Given:

- r : Rare cutoff (features with \le r counts are considered rare).
- F\_{rare} : Number of rare features.
- F\_{abund} : Number of abundant features (\> r counts).
- X\_{rare} : Total counts belonging to rare features.
- C\_{ace} : Sample abundance coverage estimator.
- \gamma\_{ace}^2 : Estimated coefficient of variation.

C\_{ace} = 1 - \frac{F_1}{X\_{rare}}

\gamma\_{ace}^2 = \max\left\[\frac{F\_{rare}
\sum\_{i=1}^{r}i(i-1)F_i}{C\_{ace}X\_{rare}(X\_{rare} - 1)} - 1,
0\right\]

D\_{ace} = F\_{abund} + \frac{F\_{rare}}{C\_{ace}} +
\frac{F_1}{C\_{ace}}\gamma\_{ace}^2

### Faith’s Phylogenetic Diversity (Faith’s PD)

Given n branches with lengths L and a binary vector A indicating
presence (1) or absence (0) of descendants on each branch:

\sum\_{i = 1}^{n} L_i A_i
