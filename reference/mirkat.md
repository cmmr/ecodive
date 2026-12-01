# Microbiome Regression-based Kernel Association Test (MiRKAT)

Tests whether overall community composition is associated with an
outcome, continuous or binary, adjusting for covariates (Zhao et al.
2015). Each distance matrix becomes a kernel, and the test asks whether
samples with similar communities have similar outcomes beyond what the
covariates explain. Several distance matrices (UniFrac variants and
Bray-Curtis, say) can be tested at once, with an omnibus p-value. Gives
the same p-values as `MiRKAT::MiRKAT()`.

## Usage

``` r
mirkat(
  dm,
  groups,
  data = NULL,
  formula = NULL,
  p_method = "davies",
  omnibus = "permutation",
  permutations = 999L,
  strata = NULL,
  seed = 0L,
  cpus = n_cpus()
)
```

## Arguments

- dm:

  The distances: a `dist` object, such as from
  [`beta_div()`](https://cmmr.github.io/ecodive/reference/beta_div.md)
  or [`bray()`](https://cmmr.github.io/ecodive/reference/bray.md), or a
  symmetric numeric matrix of distances. Or, for the omnibus test, a
  list of them, named for the metrics (as
  `list(bray = ..., unifrac = ...)`), all of the same samples. Distances
  in a list are matched to the first one's samples by name when they all
  have names.

- groups:

  The outcome: with `data`, the name of one of its columns, or a vector
  with one value per row of `data`; without `data`, a vector with one
  value per sample, matched to the samples by name when it has names,
  otherwise in the same order. Numbers are a continuous outcome; a
  factor, character, or logical vector with two categories is a binary
  outcome. A numeric 0/1 vector is continuous: give a binary outcome as
  a factor, character, or logical vector.

- data:

  Optional sample metadata: a data frame with one row per sample, whose
  columns `groups`, `formula`, and `strata` can name. Rows are matched
  to the samples in `dm` by row name, and rows for other samples are
  ignored; without row names, they must be in the same order as `dm`.
  Default: `NULL`.

- formula:

  Covariates to adjust for: a one-sided formula of columns of `data`,
  such as `~ age + sex`. Default: `NULL` (no covariates; the null model
  has only an intercept).

- p_method:

  How each kernel's p-value is computed: `'davies'` (the exact
  small-sample test, MiRKAT's default), `'liu'` (Liu, Tang &
  Zhang's (2009) approximation to the asymptotic test), `'moment'`
  (MiRKAT's moment-matching approximation), or `'permutation'`. Default:
  `'davies'`.

- omnibus:

  With several distance matrices, how their p-values are combined:
  `'permutation'` (the minimum p-value, calibrated by permuting the
  residuals) or `'cauchy'` (the Cauchy combination test, which needs no
  permutations). Default: `'permutation'`.

- permutations:

  The number of permutations, for `p_method = 'permutation'` and for the
  permutation omnibus test. Default: `999`. Alternatively, a matrix with
  one permutation of `1:n` per row, to use instead of random ones.

- strata:

  Permute samples only within these groups (blocks), for designs such as
  repeated measures. With `data`, the name of one of its columns, or a
  vector with one value per row of `data`. Without `data`, a vector with
  one value per sample, matched to the samples by name when it has
  names, otherwise in the same order. Default: `NULL` (free
  permutation).

- seed:

  An integer seed for the random permutations. The same seed gives the
  same p-values. Default: `0`

- cpus:

  How many parallel processing threads should be used. The default,
  [`n_cpus()`](https://cmmr.github.io/ecodive/reference/n_cpus.md), is
  the CPU cores this R process may use, within any limits set on it.
  Results are the same for any `cpus`.

## Value

A list of class `c('ecodive_mirkat', 'ecodive_test')`, with:

- `statistic`: For one distance matrix, the kernel score statistic
  `c(Q = ...)`: \\Q = r^\top K r / \hat\sigma^2\\ for a continuous
  outcome and \\Q = r^\top K r\\ for a binary one. For several, the
  omnibus statistic: `c(min_p = ...)`, the smallest of the kernels'
  permutation p-values (`omnibus = 'permutation'`), or
  `c(cauchy = ...)`, the Cauchy combination statistic.

- `p_value`: The p-value; for several distance matrices, the omnibus
  p-value.

- `z`: For `p_method = 'permutation'` and one distance matrix, the
  standardized effect size `(Q - mean(q_perm)) / sd(q_perm)`; else `NA`.

- `n_perm`: The number of permutations (0 if none were needed).

- `outcome`: `'continuous'` or `'binary'`, as inferred from `groups`.

- `p_method`: How each kernel's p-value was computed.

- `omnibus`: For several distance matrices, `'permutation'` or
  `'cauchy'`; else `NA`.

- `kernels`: A data frame with one row per distance matrix: `metric`
  (its name in the `dm` list, else its `method`), `Q`, and `p_value`.

- `n`: The number of samples.

- `n_covariates`: The number of covariate columns in the null model,
  besides the intercept, after any that are redundant are dropped.

- `permutation`: How samples were permuted: `'free'`, `'within strata'`,
  or `'supplied matrix'`; `NULL` when there were no permutations.

Attribute `q_perm` (one distance matrix) or `min_p_perm` (several) holds
the statistics of the permutations.
[`as.data.frame()`](https://rdrr.io/r/base/as.data.frame.html) gives the
main results as one row.

## Details

**Method**

Each distance matrix \\D\\ becomes a kernel, a matrix of similarities
between samples: Gower's centred matrix \\K = -\frac{1}{2} J D^{(2)}
J\\, with \\D^{(2)}\\ the squared distances and \\J = I - 11^\top/n\\,
made positive semi-definite by setting its negative eigenvalues to zero
(as `MiRKAT::D2K()`). The null model regresses the outcome on the
covariates (and an intercept): by least squares for a continuous
outcome, and by logistic regression for a binary one. With \\r\\ its
residuals, the variance-component score statistic is \\Q = r^\top K r\\,
large when samples with similar communities have similar residuals.

**P-values**

Under the null hypothesis, \\Q\\ is distributed as a weighted sum of
\\\chi^2_1\\ variables. Its p-value comes from:

- `'davies'`: the exact small-sample test that `MiRKAT::MiRKAT()`
  computes by default (Chen et al. 2016). For a continuous outcome, with
  \\P\\ the projection off the covariates and \\c = r^\top K r / r^\top
  r\\, the p-value is \\P(\sum_j (\lambda_j - c)\chi^2_1 \> 0)\\, with
  \\\lambda_j\\ the \\n - d\\ eigenvalues of \\P K P\\ on the residual
  space (\\d\\ columns in the null model). This is exact for normal
  errors at any sample size. For a binary outcome, MiRKAT applies the
  same form with \\c = r^\top K r / n\\ and the eigenvalues of \\P_w
  V^{1/2} K V^{1/2} P_w\\, where \\V\\ holds the logistic variances
  \\\mu_i(1-\mu_i)\\ and \\P_w\\ is the projection off \\V^{1/2}\\ times
  the covariates.

- `'liu'`: Liu, Tang & Zhang's (2009) four-moment approximation to the
  asymptotic distribution of the score statistic, a mixture of
  \\\chi^2_1\\ with the eigenvalues of \\P K P\\ (continuous; the
  statistic is scaled by the residual variance \\\hat\sigma^2\\) or of
  \\P_w V^{1/2} K V^{1/2} P_w\\ (binary). Not in MiRKAT; the same as
  `CompQuadForm::liu()` on those eigenvalues.

- `'moment'`: MiRKAT's moment matching to a scaled \\\chi^2\\: for a
  continuous outcome, Satterthwaite's approximation with the efficient
  information that allows for estimating \\\sigma^2\\; for a binary one,
  the small-sample adjustment of Lee et al. (2012), which matches the
  mean and the exact variance of \\Q\\ under the Bernoulli model and
  takes the degrees of freedom from the kurtosis.

- `'permutation'`: the residuals are permuted (the rows and columns of
  \\K\\ are shuffled together, with \\r\\ held fixed), and the p-value
  is the proportion of the permutations, with the observed one, whose
  \\Q\\ is larger, counting ties (within \\10^{-10}\\ relative) as half,
  as MiRKAT does.

For `'davies'`, ecodive computes \\P(\sum_j w_j \chi^2\_{h_j} \> 0)\\
exactly, to about 12 significant digits even far in the tail, by
numerical inversion of the moment generating function along a line
through its saddle point (see "Differences from MiRKAT").

**Several distance matrices**

With a list of distance matrices, each is tested as above, and the
omnibus test asks whether any of them is associated with the outcome
(Zhao et al. 2015's optimal MiRKAT).

- `omnibus = 'permutation'`: each permutation of the residuals gives
  every kernel a permutation p-value (its rank among all the
  permutations, ties counting half), and the smallest over the kernels.
  The omnibus p-value is the rank of the observed smallest p-value among
  the permuted ones. As in MiRKAT, this uses the permutation p-values
  whatever `p_method` is.

- `omnibus = 'cauchy'`: the Cauchy combination test (Liu & Xie 2020) of
  the kernels' p-values, with equal weights: \\t = \frac{1}{m}\sum_k
  \tan((0.5 - p_k)\pi)\\, and \\p = 1 - F\_{Cauchy}(t)\\. It needs no
  permutations.

**Speed and memory**

Each kernel takes an \\n \times n\\ eigendecomposition (by R's LAPACK),
as in MiRKAT. Permuted statistics are computed in parallel C, one pass
over each kernel's lower triangle per block of 16 permutations, with no
permuted matrix copied.

**Reproducibility**

The permutations come from `seed`, not from R's random number generator,
so [`set.seed()`](https://rdrr.io/r/base/Random.html) has no effect.
P-values are identical from run to run and for any number of `cpus`. The
random permutations differ from MiRKAT's, so permutation p-values agree
with it only up to sampling error, unless the same `permutations` matrix
is used: MiRKAT's permutations with `set.seed(s)` are
`t(replicate(nperm, sample(n)))` after `set.seed(s)`.

**Differences from MiRKAT::MiRKAT()**

- `mirkat()` takes distance matrices (and builds the kernels as
  `MiRKAT::D2K()` does), not kernels.

- The outcome type is inferred from `groups`, not given as `out_type`.

- Covariates are a `formula` over `data`; samples are matched by name.

- `'davies'` p-values are exact to about 12 digits. MiRKAT calls
  `CompQuadForm::davies()` with `acc = 1e-6`, so its p-values agree with
  ecodive's to about \\10^{-6}\\, and when that algorithm fails (as it
  can for low-rank kernels) MiRKAT reports p = 2.

- `'liu'` is added, and `strata` and a supplied `permutations` matrix.

- P-values are upper-tail probabilities, not one minus the distribution
  function, so small p-values aren't rounded to 0.

- Eigenvalues are compared with zero relative to the largest one
  (\\10^{-10}\\ of it), where MiRKAT uses an absolute \\10^{-10}\\, so
  that rescaling the distances doesn't change the p-values.

## References

Chen, J., Chen, W., Zhao, N., Wu, M. C., & Schaid, D. J. (2016). Small
sample kernel association tests for human genetic and microbiome
association studies. *Genetic Epidemiology*, 40(1), 5-19.
[doi:10.1002/gepi.21934](https://doi.org/10.1002/gepi.21934)

Davies, R. B. (1980). Algorithm AS 155: the distribution of a linear
combination of \\\chi^2\\ random variables. *Applied Statistics*, 29(3),
323-333. [doi:10.2307/2346911](https://doi.org/10.2307/2346911)

Lee, S., Emond, M. J., Bamshad, M. J., et al. (2012). Optimal unified
approach for rare-variant association testing with application to
small-sample case-control whole-exome sequencing studies. *American
Journal of Human Genetics*, 91(2), 224-237.
[doi:10.1016/j.ajhg.2012.06.007](https://doi.org/10.1016/j.ajhg.2012.06.007)

Liu, H., Tang, Y., & Zhang, H. H. (2009). A new chi-square approximation
to the distribution of non-negative definite quadratic forms in
non-central normal variables. *Computational Statistics & Data
Analysis*, 53(4), 853-856.
[doi:10.1016/j.csda.2008.11.025](https://doi.org/10.1016/j.csda.2008.11.025)

Liu, Y., & Xie, J. (2020). Cauchy combination test: a powerful test with
analytic p-value calculation under arbitrary dependency structures.
*Journal of the American Statistical Association*, 115(529), 393-402.
[doi:10.1080/01621459.2018.1554485](https://doi.org/10.1080/01621459.2018.1554485)

Zhao, N., Chen, J., Carroll, I. M., Ringel-Kulka, T., Epstein, M. P.,
Zhou, H., Zhou, J. J., Ringel, Y., Li, H., & Wu, M. C. (2015). Testing
in microbiome-profiling studies with MiRKAT, the microbiome
regression-based kernel association test. *American Journal of Human
Genetics*, 96(5), 797-807.
[doi:10.1016/j.ajhg.2015.04.003](https://doi.org/10.1016/j.ajhg.2015.04.003)

## See also

[`dist_test()`](https://cmmr.github.io/ecodive/reference/dist_test.md),
[`permanova()`](https://cmmr.github.io/ecodive/reference/permanova.md),
[`beta_div()`](https://cmmr.github.io/ecodive/reference/beta_div.md)

## Examples

``` r
    # 40 samples; the first five genera rise with a continuous outcome.
    set.seed(1)
    counts <- matrix(rpois(40 * 20, 5), 40, 20)
    rownames(counts) <- paste0('S', 1:40)
    meta <- data.frame(
      row.names = rownames(counts),
      bmi       = round(rnorm(40, 25, 3), 1),
      age       = round(runif(40, 20, 60)),
      sick      = rep(c('no', 'yes'), each = 20) )
    counts[, 1:5] <- counts[, 1:5] + round((meta$bmi - 20) / 2)

    dm <- bray(counts)

    # A continuous outcome, adjusting for age.
    mirkat(dm, 'bmi', meta, formula = ~ age)
#> Microbiome Regression-based Kernel Association Test of Bray-Curtis Dissimilarity
#> 
#> Q = 5.982, p = 1.781e-10
#> Permutations: 0
#> 
#> Outcome: continuous (linear model)
#> Covariates: 1
#> Samples: 40
#> Kernel p-values: exact small-sample test

    # A binary outcome.
    mirkat(dm, 'sick', meta)
#> Microbiome Regression-based Kernel Association Test of Bray-Curtis Dissimilarity
#> 
#> Q = 0.3243, p = 0.4159
#> Permutations: 0
#> 
#> Outcome: binary (logistic model)
#> Covariates: 0
#> Samples: 40
#> Kernel p-values: exact small-sample test

    # Several distance matrices, with an omnibus p-value.
    dms <- list(bray = dm, jaccard = jaccard(counts), euclid = euclidean(counts))
    res <- mirkat(dms, 'bmi', meta, cpus = 1)
    res
#> Microbiome Regression-based Kernel Association Test
#> 
#> min_p = 0.001, p = 0.0015, z = NA
#> Permutations: 999 (free)
#> 
#> Outcome: continuous (linear model)
#> Covariates: 0
#> Samples: 40
#> Kernel p-values: exact small-sample test
#> Omnibus: minimum p-value, by permutation
#> 
#>   metric         Q   p_value
#>     bray 6.168e+00 8.111e-11
#>  jaccard 5.376e-03 5.962e-01
#>   euclid 2.372e+04 7.780e-13
    res$kernels
#>    metric            Q      p_value
#> 1    bray 6.167820e+00 8.111299e-11
#> 2 jaccard 5.375938e-03 5.961951e-01
#> 3  euclid 2.371945e+04 7.779840e-13
    plot(res)

```
