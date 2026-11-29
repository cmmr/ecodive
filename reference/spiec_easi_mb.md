# SPIEC-EASI Networks

Estimates which features are **conditionally** associated, given all the
others, with SPIEC-EASI (Kurtz et al. 2015): a sparse network whose
edges are the non-zero entries of the inverse covariance matrix of the
clr-transformed counts. `spiec_easi_mb()` finds each feature's
neighbours by a lasso regression on all the others (Meinshausen &
Bühlmann 2006), and `spiec_easi_glasso()` estimates the whole sparse
inverse covariance matrix at once (the graphical lasso, Friedman et al.
2008). The amount of sparsity is chosen by StARS stability selection
(Liu et al. 2010).

## Usage

``` r
spiec_easi_mb(
  counts,
  margin = 1L,
  pseudocount = 1,
  rule = "or",
  n_lambdas = 20L,
  lambda_min_ratio = 0.001,
  lambda = NULL,
  n_subsamples = 20L,
  subsample_size = NULL,
  max_instability = 0.05,
  max_iters = 100L,
  tol = 1e-06,
  clust = NULL,
  seed = 0L,
  cpus = n_cpus()
)

spiec_easi_glasso(
  counts,
  margin = 1L,
  pseudocount = 1,
  n_lambdas = 20L,
  lambda_min_ratio = 0.001,
  lambda = NULL,
  n_subsamples = 20L,
  subsample_size = NULL,
  max_instability = 0.05,
  max_iters = 100L,
  tol = 1e-06,
  clust = NULL,
  seed = 0L,
  cpus = n_cpus()
)
```

## Arguments

- counts:

  A numeric matrix of counts (samples \\\times\\ features), or any of
  the objects listed under **Input Types**. The network is over the
  **features** (the columns when `margin = 1`), and needs at least 3
  features and 4 samples.

- margin:

  The margin containing samples. `1` if samples are rows, `2` if samples
  are columns. Ignored when `counts` is a special object class (e.g.
  `phyloseq`). Default: `1`

- pseudocount:

  Added to every count before the clr transform. Default `1`, as
  SPIEC-EASI adds "a unit pseudo count" (this is part of the method, so
  it is not ecodive's usual `NULL`). `NULL` adds half the smallest
  non-zero value when there are zeros, with a warning, as ecodive's
  other log-ratio functions do.

- rule:

  `spiec_easi_mb()` only. How to combine the two neighbourhood
  regressions into an edge: `'or'` (the default, as in SpiecEasi) links
  \\i\\ and \\j\\ when either selects the other; `'and'` when both do.

- n_lambdas:

  How many values of the penalty \\\lambda\\ to try, log-spaced from
  \\\lambda\_{\max}\\ (the largest absolute correlation, at which the
  network is empty) down to `lambda_min_ratio` times it. Default `20L`.

- lambda_min_ratio:

  The smallest \\\lambda\\ of the path, as a fraction of
  \\\lambda\_{\max}\\. Default `1e-3`.

- lambda:

  A decreasing vector of penalties to use instead of the path that
  `n_lambdas` and `lambda_min_ratio` make. Default `NULL`.

- n_subsamples:

  How many subsamples StARS draws. Default `20L`.

- subsample_size:

  How many samples each subsample has, fewer than the whole. `NULL` (the
  default) takes \\\lfloor 0.8 n \rfloor\\ when \\n \le 144\\ and
  \\\lfloor 10 \sqrt{n} \rfloor\\ above, as SpiecEasi does.

- max_instability:

  StARS's cap \\\beta\\ on the instability: the selected network is the
  densest one along the path whose instability stays at or below this.
  Default `0.05`. See **StARS**.

- max_iters:

  The most iterations of the solver: of the graphical lasso's sweeps
  over the columns (each column's lasso may take as many, and at least
  20), or of each regression's coordinate descent for `spiec_easi_mb()`.
  Default `100L`.

- tol:

  The solver's convergence tolerance. For `spiec_easi_glasso()`, on the
  graphical lasso's duality gap (each column's lasso stops at a
  hundredth of it, relative to the column's squared norm); for
  `spiec_easi_mb()`, on each regression's duality gap (the features are
  standardized). Default `1e-6` (scikit-learn's is `1e-4`; the smaller
  value follows SpiecEasi's estimates more closely, for little more
  time).

- clust:

  Whether and how to cluster the features (rows and columns) of the
  result, as for
  [`vlr()`](https://cmmr.github.io/ecodive/reference/vlr.md) (see
  [`beta_div()`](https://cmmr.github.io/ecodive/reference/beta_div.md)'s
  `clust`). The weights are clustered as the dissimilarities \\1 - w\\.

- seed:

  An integer seed for drawing the subsamples. The same `seed` gives the
  same results, for any number of `cpus`.

- cpus:

  How many parallel processing threads should be used. The default,
  [`n_cpus()`](https://cmmr.github.io/ecodive/reference/n_cpus.md), is
  the CPU cores this R process may use, within any limits set on it.
  Results are the same for any `cpus`.

## Value

A `dist` object **over the features** (the packed lower triangle, as
[`sparcc()`](https://cmmr.github.io/ecodive/reference/sparcc.md)
returns), labelled with the feature names, of class
`c("ecodive_dist", "dist")`. It holds the edge weights of the selected
network, and 0 for pairs with no edge: for `spiec_easi_glasso()`, the
partial correlations \\-\Theta\_{ij} / \sqrt{\Theta\_{ii}
\Theta\_{jj}}\\ of the estimated inverse covariance \\\Theta\\; for
`spiec_easi_mb()`, the mean of the two regression coefficients
\\(\beta\_{ij} + \beta\_{ji}) / 2\\, as SpiecEasi's `symBeta()` gives
them (so an edge that only one of the two regressions selects has half
of that one's coefficient). Besides `dist`'s `Size`, `Labels`, `Diag`
and `Upper`, its attributes are:

- `method`: `"spiec_easi_mb"` or `"spiec_easi_glasso"`.

- `n_samples`: the number of samples.

- `lambda_selected`: the \\\lambda\\ that StARS selected.

- `max_instability`: the cap it was selected with.

- `lambda`: the whole path of \\\lambda\\, decreasing.

- `instability`: StARS's (monotonized) instability at each \\\lambda\\
  of the path, down to the first one above `max_instability`, and `NA`
  after it, where StARS stops (see **StARS**).

- `stability`: each pair's edge frequency over the subsamples at the
  selected \\\lambda\\, **parallel to the triangle** (same length and
  order: `stability[k]` belongs to `x[k]`), from 0 to 1. Kurtz et al.
  use it to rank the edges.

- `display`: the title for plots and printing, and the `clust` it was
  made with (see
  [ecodive_display](https://cmmr.github.io/ecodive/reference/ecodive_display.md)).

- `order`: with `clust`, each feature's position in the input.

The weights are a **similarity** in a `dist` container whose zeros mean
"no edge":
[`assoc_network()`](https://cmmr.github.io/ecodive/reference/assoc_network.md)
makes a network of the non-zero entries by default, and
[`assoc_pairs()`](https://cmmr.github.io/ecodive/reference/assoc_pairs.md)
lists them. `plot(x)` draws them as a heatmap, and
`plot(x, type = "stability")` the StARS path (see
[`plot.ecodive_dist()`](https://cmmr.github.io/ecodive/reference/plot.ecodive_dist.md)).
They must not be given as `dm` to an ordination or test.

## Details

**Conditional dependence.** A correlation network links two features
whenever they vary together, also when they only both follow a third
one. In a Gaussian graphical model, features \\i\\ and \\j\\ are
independent **given all the others** exactly when entry \\(i, j)\\ of
the inverse covariance matrix \\\Theta = \Sigma^{-1}\\ is 0. SPIEC-EASI
estimates where those zeros are, which removes such indirect links.

**The pipeline.** The counts are transformed to \\z = \mathrm{clr}(x +
\text{pseudocount})\\ per sample. The clr removes the samples' totals,
and with many features its covariance is close to that of the log
absolute abundances (Kurtz et al. 2015). The estimators work on the \\D
\times D\\ correlation matrix \\S\\ of \\z\\ (each feature is
standardized over the samples), and \\\lambda\_{\max} = \max\_{i \ne j}
\|S\_{ij}\|\\.

- `spiec_easi_mb()`, S-E(MB): for each feature \\i\\, the lasso
  \\\min\_\beta \frac{1}{2n} \\z_i - Z\_{-i}\beta\\^2 + \lambda
  \\\beta\\\_1\\ on the standardized \\z\\. Its non-zero coefficients
  are \\i\\'s neighbourhood, and `rule` combines the two neighbourhoods
  of each pair.

- `spiec_easi_glasso()`, S-E(glasso): \\\min\_{\Theta \succ 0}
  \mathrm{tr}(S\Theta) - \log\det\Theta + \lambda \\\Theta\\\_1\\, with
  the penalty on every entry, the diagonal included (as SpiecEasi,
  through huge, and Friedman et al. 2008).

MB is the faster of the two, and was the more accurate in Kurtz et al.'s
simulations; the graphical lasso gives a positive definite estimate of
\\\Theta\\, and so partial correlations as weights. Each path is fitted
with warm starts, from the largest \\\lambda\\ down.

**StARS.** The penalty is chosen by stability (Liu et al. 2010): the
whole path is fitted again on each of `n_subsamples` subsamples of
`subsample_size` samples (drawn without replacement, with the clr
standardized on each subsample), and \\\hat\theta\_{ij}(\lambda)\\ is
the fraction of them in which \\i\\ and \\j\\ are linked. The
instability is \\D(\lambda) = \sum\_{i \ne j} 2\hat\theta\_{ij}(1 -
\hat\theta\_{ij}) / \binom{D}{2}\\ (the sum over both triangles, as
SpiecEasi's StARS computes it: twice Liu et al.'s average over pairs),
made monotone from the largest \\\lambda\\ down, \\\bar D(\lambda_k) =
\max\_{l \le k} D(\lambda_l)\\. The smallest \\\lambda\\ with \\\bar D
\le\\ `max_instability` is selected, and the network is the fit to all
the samples at that \\\lambda\\. If even the first \\\lambda\\ is above
the cap, the first is taken, with a warning; if the last is selected, a
warning says that the path may be too short (lower `lambda_min_ratio`).

Since \\\bar D\\ never decreases, no \\\lambda\\ after the first one
above the cap can be selected: the subsamples are fitted one \\\lambda\\
at a time, all together, and StARS stops there. The selection is the
same as along the whole path, and the badly conditioned end of the path,
which takes most of the time (see **The end of the path**), is usually
never fitted.

**Which to use.** In Kurtz et al.'s (2015) simulations S-E(MB) beat
SparCC and CCREPE in almost all benchmark scenarios, but a 2025 preprint
finds [`sparcc()`](https://cmmr.github.io/ecodive/reference/sparcc.md)
more robust on realistic data.

**Zero variance.** A feature whose clr values are all equal has no
correlations; it is kept in the result as an isolated feature (no
edges), with a warning. In a subsample, such a feature is isolated
silently.

**The end of the path.** The clr values of the \\D\\ features sum to 0
in every sample, so their correlation matrix is singular: near \\\lambda
= 0\\, the problems are badly conditioned. The solvers may then not
converge within `max_iters` (a warning is given only for fits at or
above the selected \\\lambda\\, which are the ones that shape the
result), and MB's coefficients can exceed 1 in absolute value. The
graphical lasso can fail outright there, when its working covariance
stops being positive definite (scikit-learn raises an error in that
case): a subsample's path then stops at that \\\lambda\\, and StARS
chooses among the \\\lambda\\ before the first failure in any subsample,
with a warning if it would have gone further. The selected \\\lambda\\
is usually far above that point.

## Cost

StARS fits the path down to the first \\\lambda\\ above the cap on each
of `n_subsamples` subsamples, and the full data once more down to the
selected \\\lambda\\. At each \\\lambda\\, the subsamples are fitted in
parallel on `cpus` threads. Each subsample keeps its fit (and its
correlation matrix) between \\\lambda\\s: \\2 D^2\\ doubles for \\D\\
features (16 MB for 1,000), or \\D^2\\ when the subsamples would need
more than 2 GB together. Beyond that, each subsample's whole path is
fitted on its own thread instead, with the same results, but more
slowly. Each thread also needs about \\3 D^2\\ doubles, and the threads
are limited to 2 GB. The graphical lasso's cost per sweep grows as
\\D^3\\ in the worst case, MB's as \\D^2\\ per regression; filter out
rare features first for large tables.

## Differences from SpiecEasi

With the same settings, the \\\lambda\\ path, the subsample frequencies
given the same subsamples, and the selected network agree with
`SpiecEasi::spiec.easi(method = "mb" / "glasso")`, and the weights agree
to the solvers' tolerances. Otherwise:

- The subsamples are drawn with ecodive's own generator (PCG), one
  stream per subsample, so results are the same on every platform and
  for any number of `cpus`, but differ from SpiecEasi's, which uses R's
  random numbers. With few subsamples, StARS may then select a
  neighbouring \\\lambda\\.

- The solvers are scikit-learn's coordinate descent (graphical lasso and
  lasso), with the diagonal penalized as in huge, where SpiecEasi calls
  huge's. They solve the same problems, to different tolerances. The
  graphical lasso's inner lasso stops at a hundredth of `tol`
  (scikit-learn stops both at the same tolerance, and can then fail to
  converge). With fewer samples than features, the lasso's solution is
  not unique at small \\\lambda\\, and MB's networks there can differ
  from huge's; the selected network is usually far above.

- `spiec_easi_glasso()` returns partial correlations; SpiecEasi's
  `getOptiCov()` gives the inverse covariance itself.

- StARS stops at the first \\\lambda\\ above the cap, which gives the
  same selection as SpiecEasi's StARS (unlike its approximate
  `sel.criterion = "bstars"`), in a fraction of the time; the
  `instability` after it is `NA`.

- The defaults are SpiecEasi's (`nlambda = 20`,
  `lambda.min.ratio = 1e-3`, `rep.num = 20`, `thresh = 0.05`,
  `sym = "or"`, and pulsar's subsample size), with SpiecEasi's argument
  names in ecodive's style; but `tol`, and the graphical lasso's tighter
  inner tolerance, are ecodive's.

## Same names in other packages

None: SpiecEasi's function is `spiec.easi()`.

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

Kurtz, Z. D., Müller, C. L., Miraldi, E. R., Littman, D. R., Blaser, M.
J., & Bonneau, R. A. (2015). Sparse and compositionally robust inference
of microbial ecological networks. *PLoS Computational Biology*, 11,
e1004226.
[doi:10.1371/journal.pcbi.1004226](https://doi.org/10.1371/journal.pcbi.1004226)

Meinshausen, N., & Bühlmann, P. (2006). High-dimensional graphs and
variable selection with the Lasso. *Annals of Statistics*, 34,
1436–1462.
[doi:10.1214/009053606000000281](https://doi.org/10.1214/009053606000000281)

Friedman, J., Hastie, T., & Tibshirani, R. (2008). Sparse inverse
covariance estimation with the graphical lasso. *Biostatistics*, 9,
432–441.
[doi:10.1093/biostatistics/kxm045](https://doi.org/10.1093/biostatistics/kxm045)

Liu, H., Roeder, K., & Wasserman, L. (2010). Stability approach to
regularization selection (StARS) for high dimensional graphical models.
*Advances in Neural Information Processing Systems*, 23. arXiv:1006.3316

Pedregosa, F., et al. (2011). Scikit-learn: machine learning in Python.
*Journal of Machine Learning Research*, 12, 2825–2830.

## See also

[`assoc_network()`](https://cmmr.github.io/ecodive/reference/assoc_network.md),
the network of the selected edges;
[`assoc_pairs()`](https://cmmr.github.io/ecodive/reference/assoc_pairs.md);
[`sparcc()`](https://cmmr.github.io/ecodive/reference/sparcc.md),
correlations rather than conditional dependence;
[`feature_assoc()`](https://cmmr.github.io/ecodive/reference/feature_assoc.md);
[`plot.ecodive_dist()`](https://cmmr.github.io/ecodive/reference/plot.ecodive_dist.md).

## Examples

``` r
    # 80 samples of 15 taxa: 2 depends on 1, and 4 on 3.
    set.seed(1)
    basis <- matrix(rnorm(80 * 15), 80, 15)
    basis[, 2] <- basis[, 1] + rnorm(80, sd = 0.5)
    basis[, 4] <- basis[, 3] - rnorm(80, sd = 0.5)
    counts <- matrix(
      rpois(1200, exp(basis + 4)), 80, 15,
      dimnames = list(NULL, paste0('OTU', 1:15)) )

    net <- spiec_easi_mb(counts, cpus = 1)
    net
#> # A dist: 15 features (lower triangle)
#> # SPIEC-EASI (neighbourhood selection)
#>       OTU1 OTU2  OTU3 OTU4 OTU5 OTU6 OTU7 OTU8 OTU9 OTU10 OTU11 OTU12 OTU13
#> OTU2   0.3
#> OTU3   0      0
#> OTU4   0      0 0.435
#> OTU5   0      0 0        0
#> OTU6   0      0 0        0    0
#> OTU7   0      0 0        0    0    0
#> OTU8   0      0 0        0    0    0    0
#> OTU9   0      0 0        0    0    0    0    0
#> OTU10  0      0 0        0    0    0    0    0    0
#> OTU11  0      0 0        0    0    0    0    0    0     0
#> OTU12  0      0 0        0    0    0    0    0    0     0     0
#> OTU13  0      0 0        0    0    0    0    0    0     0     0     0
#> OTU14  0      0 0        0    0    0    0    0    0     0     0     0     0
#> OTU15  0      0 0        0    0    0    0    0    0     0     0     0     0
#> # … 1 more column: OTU14
#> # Attributes: method, n_samples, lambda_selected, max_instability, lambda,
#> #   instability, stability

    # The selected edges, with their stability over the subsamples
    assoc_pairs(net)
#> # A data.frame: 2 × 4
#> # SPIEC-EASI (neighbourhood selection): pairs with |r| > 0
#>   from  to    association stability
#>   <chr> <chr>       <dbl>     <dbl>
#> 1 OTU3  OTU4        0.435         1
#> 2 OTU1  OTU2        0.3           1
#> # Attributes: method, threshold, strict

    # The network
    assoc_network(net)
#> Association Network of SPIEC-EASI (neighbourhood selection)
#> 15 features, 2 edges (100% positive) with |r| >= 0
#> 13 components; the largest has 2 features
#> 2 clusters, modularity 0.5
#> Hubs (eigenvector): none
#> Zi-Pi roles: 4 peripheral, 0 connector, 0 module hub, 0 network hub

    # The StARS path
    plot(net, type = 'stability')


    net <- spiec_easi_glasso(counts, cpus = 1)
    plot(net)

```
