# Predict the Groups of New Samples from an sPLS-DA

Places new samples on the components of an
[`splsda()`](https://cmmr.github.io/ecodive/reference/splsda.md) fit and
assigns each to a group, by one of `mixOmics`' prediction distances.

## Usage

``` r
# S3 method for class 'ecodive_splsda'
predict(
  object,
  counts,
  margin = 1L,
  n_axes = NULL,
  prediction = "max",
  type = "class",
  cpus = n_cpus(),
  ...
)
```

## Arguments

- object:

  An [`splsda()`](https://cmmr.github.io/ecodive/reference/splsda.md)
  result.

- counts:

  The new samples' table, with the same features as the fit's, in any of
  the types
  [`splsda()`](https://cmmr.github.io/ecodive/reference/splsda.md)
  takes. Features are matched by name (in any order) when both have
  names, else by position. Features of the fit that are missing count as
  0 (with a warning), and others are ignored. Normalized as the fit's
  table was.

- margin:

  The margin containing samples in `counts`: `1` if samples are rows,
  `2` if they are columns. Default: `1`.

- n_axes:

  How many of the fit's components to use. Default: all.

- prediction:

  How to assign a group (`mixOmics`' `dist`; see "Details"): `"max"`
  (`max.dist`), `"centroids"` (`centroids.dist`) or `"mahalanobis"`
  (`mahalanobis.dist`). Default: `"max"`.

- type:

  What to return: `"class"` (the predicted group), `"scores"` (the new
  samples' scores) or `"dummy"` (the predicted dummy matrix). Default:
  `"class"`.

- cpus:

  How many threads to use for normalizing `counts`.

- ...:

  Not used.

## Value

For `type = "class"`, a factor with the fit's groups as levels, one
value per new sample (named by sample); `NA` where two groups tie
exactly under `"mahalanobis"`. For `"scores"`, a matrix with one row per
new sample and one column per component. For `"dummy"`, a matrix with
one row per new sample and one column per group.

## Details

The new samples are normalized as the fit's table, then centred and
scaled by the fit's feature means and standard deviations (attributes
`center` and `scale`). Their scores are \\T = X W (P^T W)^{-1}\\, for
the fit's weights \\W\\ and loadings \\P\\, so that the fit's own
samples get their own scores back. Then (Rohart et al. 2017, S1 Text):

- `"max"`: the predicted dummy matrix is \\T Q^T\\, for Y loadings
  \\Q\\, unscaled and uncentred back to the dummy matrix's scale; each
  sample's group is its largest column.

- `"centroids"`: the group whose centroid (the mean score of its samples
  in the fit) is nearest, in Euclidean distance.

- `"mahalanobis"`: `mixOmics`' Mahalanobis rule. With \\S\\ the pooled
  within-group covariance of the fit's scores (each sample centred on
  its group's centroid, divided by the number of samples) and \\\delta_k
  = t - G_k\\ for centroids \\G_k\\: with one component, the group with
  the smallest \\\delta_k^2 / S\\; with more, the group with the
  smallest \\\sum_j (\delta_k^T S^{-1} \delta_j)^2\\, which is not the
  usual Mahalanobis distance \\\delta_k^T S^{-1} \delta_k\\ (though with
  two groups it picks the same group). An exact tie gives no group
  (`NA`), and a singular \\S\\ is an error, as in `mixOmics`.

All three give the same groups (and `"max"` the same predicted values)
as `mixOmics`' [`predict()`](https://rdrr.io/r/stats/predict.html) with
`max.dist`, `centroids.dist` and `mahalanobis.dist`.

`norm` must be one that treats each sample on its own (`"none"`,
`"percent"`, `"chord"`, `"hellinger"`, `"binary"`, `"clr"`, `"rclr"` or
`"log"`), so that new samples are normalized as the fit's were.

## References

Rohart, F., Gautier, B., Singh, A., & Lê Cao, K.-A. (2017). mixOmics: an
R package for 'omics feature selection and multiple data integration.
*PLoS Computational Biology*, 13(11), e1005752.
[doi:10.1371/journal.pcbi.1005752](https://doi.org/10.1371/journal.pcbi.1005752)

## See also

[`splsda()`](https://cmmr.github.io/ecodive/reference/splsda.md),
[`splsda_tune()`](https://cmmr.github.io/ecodive/reference/splsda_tune.md)

## Examples

``` r
    counts <- round(iris[, 1:4] * 10)
    train  <- seq(1, 150, by = 2)
    fit    <- splsda(counts[train, ], iris$Species[train], n_features = 2)
    pred   <- predict(fit, counts[-train, ])
    table(pred, iris$Species[-train])
#>             
#> pred         setosa versicolor virginica
#>   setosa         24          0         0
#>   versicolor      1         17         2
#>   virginica       0          8        23
```
