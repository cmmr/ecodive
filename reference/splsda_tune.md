# Choose sPLS-DA's Number of Features and Components by Cross-Validation

Estimates by repeated, stratified cross-validation how well an
[`splsda()`](https://cmmr.github.io/ecodive/reference/splsda.md) model
classifies new samples, for each number of features in a grid, one
component at a time, and chooses the number of features for each
component and the number of components (as `mixOmics::tune.splsda()`;
Rohart et al. 2017).

## Usage

``` r
splsda_tune(
  counts,
  groups,
  data = NULL,
  n_features = c(5, 10, 15, 20, 30, 50),
  margin = 1L,
  norm = "none",
  pseudocount = NULL,
  scale = TRUE,
  n_axes = NULL,
  prediction = "max",
  measure = "ber",
  n_folds = 5L,
  folds = NULL,
  n_repeats = 10L,
  alpha = 0.01,
  max_iters = 500L,
  tol = 1e-06,
  seed = 0L,
  cpus = n_cpus()
)

# S3 method for class 'ecodive_splsda_tune'
print(x, ...)

# S3 method for class 'ecodive_splsda_tune'
plot(x, ...)
```

## Arguments

- counts:

  A numeric matrix of feature abundances (samples \\\times\\ features),
  or any of the table types listed under "Input Types".

- groups:

  The known group of each sample: a vector or factor with one value per
  sample, matched to the samples in `counts` by name when both are
  named, else in the same order. Or, when `data` is given, the name of
  one of its columns (or a vector with one value per row of `data`).
  Every distinct value is a group, numbers included; there must be at
  least two. A factor's unused levels are dropped.

- data:

  Sample metadata: a data frame with one row per sample, holding the
  column named in `groups`. Rows are matched to the samples in `counts`
  by row name, and rows for other samples are ignored; without row
  names, they must be in the same order as the samples. Default: `NULL`.

- n_features:

  The numbers of features to try (`mixOmics`' `test.keepX`): a vector of
  whole numbers, tried for every component, or a list with one such
  vector per component (a single number fixes that component, as
  `mixOmics`' `already.tested.X`). Values above the number of features
  become it. Default: `c(5, 10, 15, 20, 30, 50)`.

- margin:

  The margin containing samples. `1` if samples are rows, `2` if samples
  are columns. Ignored when `counts` is a special object class (e.g.
  `phyloseq`). Default: `1`

- norm:

  Normalize the incoming counts. Options are:

  - `'none'`: No transformation.

  - `'percent'`: Relative abundance (sample abundances sum to 1).

  - `'hellinger'`: Square root of relative abundance (the Hellinger
    transformation).

  - `'binary'`: Unweighted presence/absence (each count is either 0 or
    1).

  - `'clr'`: Centered log ratio.

  - `'rclr'`: Robust centered log ratio.

  - `'log'`: Log relative abundance (log-TSS), with `pseudocount` added
    to every value first.

  - `'chisq'`: The chi-square transformation, which uses the whole
    table's feature totals (see
    [`normalize()`](https://cmmr.github.io/ecodive/reference/normalize.md)).

  - `'css'`, `'tmm'`, `'rle'`, `'rle_poscounts'`, `'gmpr'`: Library-size
    normalizations (cumulative-sum scaling, trimmed mean of M-values,
    relative log expression, and geometric mean of pairwise ratios):
    each sample divided by its size factor, which depends on every
    sample in the table (see
    [`size_factors()`](https://cmmr.github.io/ecodive/reference/size_factors.md)
    and
    [`normalize()`](https://cmmr.github.io/ecodive/reference/normalize.md)).

  Default: `'none'`.

- pseudocount:

  Value added to counts to handle zeros when `norm = 'clr'` or `'log'`.
  Ignored for other normalization methods. See **Pseudocount** section.

- scale:

  Scale each feature to unit variance (after `norm`, before the
  analysis), and each column of the dummy matrix too, as scikit-learn's
  `PLSRegression(scale = True)` and `mixOmics::plsda(scale = TRUE)` do,
  so that every feature has equal weight. Features with constant values
  are left out: their weights, loadings and VIP are 0. Default: `TRUE`

- n_axes:

  The number of components to tune. Default: the number of groups
  (Rohart et al. found one fewer usually enough), or the length of
  `n_features` when it is a list.

- prediction:

  How to assign each held-out sample to a group: `"max"`, `"centroids"`
  or `"mahalanobis"` (see
  [`predict.ecodive_splsda()`](https://cmmr.github.io/ecodive/reference/predict.ecodive_splsda.md)).
  Default: `"max"`.

- measure:

  The error to minimize: `"ber"`, the balanced error rate (the mean over
  the groups of the share of each group's samples misclassified), or
  `"overall"`, the share of all samples misclassified. Default: `"ber"`.

- n_folds:

  The number of folds. Each repeat splits the samples into `n_folds`
  folds with about the same share of each group (stratified; drawn with
  `seed`). `n_folds` equal to the number of samples is leave-one-out
  cross-validation, which is run once whatever `n_repeats`. Default:
  `5`.

- folds:

  The folds instead: a vector with each sample's fold (any labels), or a
  column name of `data`, for one repeat; or a matrix with one row per
  sample and one column per repeat. Overrides `n_folds`, `n_repeats` and
  `seed`. Default: `NULL`.

- n_repeats:

  How many times to repeat the cross-validation with new folds
  (`mixOmics`' `nrepeat`). At least 3 are needed to choose the number of
  components. Default: `10`.

- alpha:

  The significance level of the t-tests that choose the number of
  components. Default: `0.01`.

- max_iters:

  The most iterations to run for each component (`mixOmics`' `max.iter`,
  which allows one more). Default: `500`.

- tol:

  The iterations for a component stop once the squared change in its
  (unit-length) weights is below `tol` (`mixOmics`' `tol`). Default:
  `1e-6`.

- seed:

  An integer seed for the folds. Default: `0`.

- cpus:

  How many parallel processing threads should be used. The default,
  [`n_cpus()`](https://cmmr.github.io/ecodive/reference/n_cpus.md), is
  the CPU cores this R process may use, within any limits set on it.
  Results are the same for any `cpus`.

- x:

  An `ecodive_splsda_tune` result.

- ...:

  For [`plot()`](https://rdrr.io/r/graphics/plot.default.html),
  arguments for
  [`graphics::plot.default()`](https://rdrr.io/r/graphics/plot.default.html)
  (such as `main`, `xlab`, `log`); not used by
  [`print()`](https://rdrr.io/r/base/print.html).

## Value

A list of class `ecodive_splsda_tune`:

- `error`:

  A data frame with one row per component and number of features tried:
  `component`, `n_features`, `error` (the mean over repeats of the
  cross-validated error) and `error_sd` (its standard deviation over
  repeats; `NA` for one repeat).

- `n_features`:

  The chosen number of features for each component: the one with the
  smallest mean error (the fewest features, on ties), given those chosen
  for the components before it.

- `n_axes`:

  The chosen number of components (see "Details"), or `NA` with fewer
  than 3 repeats.

- `error_repeats`:

  The error of each repeat (rows) with the chosen numbers of features,
  for 1, 2, ... components (columns).

- `error_class`:

  The error rate of each group (rows) with the chosen numbers of
  features, for 1, 2, ... components (columns), the mean over repeats.

- `folds`:

  Each sample's fold (rows) in each repeat (columns).

Attributes `method` (`"splsda_tune"`), `prediction`, `measure` and
`alpha`.

## Details

**Cross-validation**

For component \\h\\, each number of features in its grid is tried with
the numbers already chosen for components \\1, \ldots, h - 1\\: for each
repeat and fold,
[`splsda()`](https://cmmr.github.io/ecodive/reference/splsda.md) with
\\h\\ components is fitted to the other folds (normalized, centred and
scaled on their own), the held-out samples are assigned to groups with
[predict()](https://cmmr.github.io/ecodive/reference/predict.ecodive_splsda.md)
(`prediction`), and the error (`measure`) of the repeat is measured over
all samples' predictions. The number of features with the smallest mean
error over repeats is chosen. This is `mixOmics::tune.splsda()`'s
procedure: given the same folds, the errors are the same, for every
`prediction` and `measure`. A sample predicted as no group (a
`"mahalanobis"` tie) counts as misclassified.

**The number of components**

As `mixOmics::tune.splsda()` (Rohart et al. 2017): starting from one
component, each further component \\h\\ is compared with the best so
far, \\b\\, by a one-sided paired t-test of the repeats' errors (is
\\b\\'s error greater than \\h\\'s?); if its p-value is below `alpha`,
\\h\\ becomes the best. (When the differences are all equal, so that the
t-test is undefined, \\h\\ is better if they are positive.) `mixOmics`
6.26 uses 0.01 whatever its `signif.threshold`.

**Cost and reproducibility**

Each component costs one fit per number of features, fold and repeat.
Each fit's products are threaded; results are identical for any number
of `cpus`, and for a given `seed`.

## References

Rohart, F., Gautier, B., Singh, A., & Lê Cao, K.-A. (2017). mixOmics: an
R package for 'omics feature selection and multiple data integration.
*PLoS Computational Biology*, 13(11), e1005752.
[doi:10.1371/journal.pcbi.1005752](https://doi.org/10.1371/journal.pcbi.1005752)

## See also

[`splsda()`](https://cmmr.github.io/ecodive/reference/splsda.md),
[`predict.ecodive_splsda()`](https://cmmr.github.io/ecodive/reference/predict.ecodive_splsda.md)

## Examples

``` r
    counts <- round(iris[, 1:4] * 10)
    tune   <- splsda_tune(
      counts, 'Species', iris, n_features = 1:4, n_folds = 5,
      n_repeats = 3, cpus = 1 )
    tune
#> sPLS-DA tuning: 3 components, 5 folds, 3 repeats; balanced error rate, "max" prediction
#>  component n_features error error_sd
#>  sPLSDA1   1          0.333 0.000   
#>  sPLSDA2   1          0.191 0.004   
#>  sPLSDA3   1          0.169 0.014   
#> Number of components: 2
    plot(tune)


    # Then fit with the choices.
    splsda(counts, 'Species', iris, n_features = tune$n_features)
#> # A matrix: 150 samples × 3 axes
#> # Sparse Partial Least Squares Discriminant Analysis
#> # % of variance: 71.8, 22.5, 2.2
#>    sPLSDA1 sPLSDA2  sPLSDA3
#>  1   -1.34   0.443 -0.0501
#>  2   -1.34  -0.704  0.0151
#>  3   -1.39  -0.269  0.0449
#>  4   -1.28  -0.45  -0.0539
#>  5   -1.34   0.673 -0.0631
#>  6   -1.17   1.43  -0.00765
#>  7   -1.34   0.214  0.0941
#>  8   -1.28   0.238 -0.093
#>  9   -1.34  -0.933  0.0281
#> 10   -1.28  -0.45  -0.185
#> # … 140 more samples
#> # Use print(x, n = ...) to see more samples
#> # Attributes: method, eig, prop, trace, loadings, weights, y_loadings, vip,
#> #   groups, centroids, selected, n_iters, center, scale, norm, pseudocount
```
