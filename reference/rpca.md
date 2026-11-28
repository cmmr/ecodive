# Robust Aitchison PCA (RPCA)

Ordinates samples straight from a count table, treating zeros as missing
values rather than replacing them with pseudocounts. Robust Aitchison
PCA (Martino et al. 2019) is the method of DEICODE and of QIIME 2's
`gemelli` plugin: a robust centered log-ratio transform of the non-zero
counts, completion of the missing entries with a low-rank matrix
(OptSpace), and a PCA of the completed matrix. It returns sample scores
and feature loadings for a biplot.

## Usage

``` r
rpca(
  counts,
  margin = 1L,
  n_axes = 3L,
  max_iters = 5L,
  tol = 1e-05,
  min_sample_count = 0,
  min_feature_count = 0,
  min_feature_frequency = 0,
  distances = FALSE,
  cpus = n_cpus()
)
```

## Arguments

- counts:

  A numeric matrix of count data (samples \\\times\\ features), or any
  of the other objects listed in "Input Types". Values must be finite
  and non-negative; they need not be integers (proportions give the same
  result as counts).

- margin:

  The margin containing samples. `1` if samples are rows, `2` if samples
  are columns. Ignored when `counts` is a special object class (e.g.
  `phyloseq`). Default: `1`

- n_axes:

  The rank of the low-rank model, which is also the number of axes
  returned: a whole number from 1 to 10 (gemelli suggests fewer than
  10). Default: `3`

- max_iters:

  The largest number of OptSpace gradient descent iterations; fewer are
  run if `tol` is reached first. More is not better: see "Iterations".
  Default: `5`

- tol:

  Stop early once the root mean squared error of the fit to the
  (rescaled) observed values falls below `tol`. Default: `1e-5`

- min_sample_count:

  Drop samples whose total count (after the feature filters) is not
  above this. Default: `0`

- min_feature_count:

  Drop features whose total count is not above this. Default: `0`

- min_feature_frequency:

  Drop features that are non-zero in no more than this percentage of
  samples (0 to 100). Default: `0`

- distances:

  If `TRUE`, also return gemelli's distances between samples, as a
  `dist` object in attribute `dm`. See "Distances" below. Default:
  `FALSE`

- cpus:

  How many parallel processing threads should be used. The default,
  [`n_cpus()`](https://cmmr.github.io/ecodive/reference/n_cpus.md), is
  the CPU cores this R process may use, within any limits set on it.
  Results are the same for any `cpus`.

## Value

A numeric matrix with one row per kept sample and one column per axis,
named `"RPCA1"`, `"RPCA2"`, etc., as described in "Ordination result"
below. Samples removed by the filters (see "Method") have no row. Rows
are named after the samples, or numbered by their position in `counts`
if it has no sample names, so that the kept samples can always be
identified. Its attributes are:

- `method`: `"rpca"`.

- `eig`: The variance of each axis: \\s^2 / (n - 1)\\ for \\n\\ kept
  samples, as for
  [`pca()`](https://cmmr.github.io/ecodive/reference/pca.md). See
  "Relation to gemelli's results".

- `prop`: The proportion of the centered completed matrix's total
  variance that each axis explains, `eig / trace`. This is gemelli's
  `proportion_explained`.

- `trace`: The centered completed matrix's total variance: the sum of
  all `n_axes` axes' variances. (The completed matrix has rank
  `n_axes`.)

- `loadings`: A matrix with one row per kept feature and one column per
  axis: the unit-length feature loadings, for a biplot.

- `cost`: The root mean squared error of the low-rank fit to the
  observed values, after OptSpace's initialization and after each
  iteration (on OptSpace's rescaled data, as gemelli measures it).

- `n_iters`: The number of OptSpace iterations run.

- `dm`: Only with `distances = TRUE`. A `dist` object of distances
  between the kept samples, of class `c("ecodive_dist", "dist")`, as
  [`beta_div()`](https://cmmr.github.io/ecodive/reference/beta_div.md)
  returns.

## Details

**Method**

1.  **Filtering.** Features are kept if their total count is above
    `min_feature_count` and they are non-zero in more than
    `min_feature_frequency` percent of samples; then samples are kept if
    their total over those features is above `min_sample_count`; then
    features that are zero in every remaining sample are dropped. These
    are gemelli's filters with its defaults: at `0`, they only drop
    samples and features that are entirely zero. (gemelli's
    documentation suggests a `min_sample_count` of at least 500.)
    Samples with a single non-zero feature are also dropped, with a
    warning: see "Differences from gemelli". The result has rows for the
    kept samples only.

2.  **Robust clr.** For each sample, the log of each non-zero count
    minus the mean log over its non-zero counts (as
    [`normalize()`](https://cmmr.github.io/ecodive/reference/normalize.md)
    with `norm = 'rclr'`). Zeros are missing values: they are not part
    of the mean and are not given a value.

3.  **Matrix completion.** OptSpace (Keshavan, Montanari & Oh 2010) fits
    a rank-`n_axes` matrix \\USV^T\\ to the observed values only: it
    starts from their top `n_axes` singular vectors and runs up to
    `max_iters` steps of gradient descent on the Grassmann manifold,
    re-fitting the \\k \times k\\ matrix \\S\\ after each step.

4.  **PCA.** The completed matrix \\X = USV^T\\ is centered (columns,
    then rows) and decomposed as \\X = u\\\mathrm{diag}(s)\\v^T\\. The
    sample scores are \\u\\\mathrm{diag}(s)\\ and the feature loadings
    \\v\\. So `ord %*% t(attr(ord, 'loadings'))` is the centered
    completed matrix, and
    [`pcoa()`](https://cmmr.github.io/ecodive/reference/pcoa.md) of the
    Euclidean distances between its rows would give the same scores.

`rpca()` takes a count table, not distances, so like
[`pca()`](https://cmmr.github.io/ecodive/reference/pca.md) it is called
directly rather than through
[`dist_ord()`](https://cmmr.github.io/ecodive/reference/dist_ord.md).

**Relation to gemelli's results**

gemelli reports the singular values \\s\\ as its "eigenvalues", the
unscaled \\u\\ as its sample loadings, and \\s^2 / \sum s^2\\ as the
proportion explained. Here `eig` is a variance, \\s^2 / (n - 1)\\, on
the same scale as
[`pca()`](https://cmmr.github.io/ecodive/reference/pca.md)'s, and the
scores are \\u\\\mathrm{diag}(s)\\, as for
[`pca()`](https://cmmr.github.io/ecodive/reference/pca.md) and
[`pcoa()`](https://cmmr.github.io/ecodive/reference/pcoa.md). So, for an
ordination `ord` of \\n\\ samples, gemelli's eigenvalues are
`sqrt(attr(ord, 'eig') * (n - 1))` and its sample loadings are
`sweep(ord, 2, sqrt(attr(ord, 'eig') * (n - 1)), '/')`. `prop` and the
feature loadings are the same as gemelli's.

**Speed and memory**

gemelli works with dense \\n \times p\\ arrays. `rpca()` never forms
one: every step works from the non-zero counts and the \\n \times k\\
and \\p \times k\\ factors, in parallel C. The initial singular vectors
come from block Lanczos iteration using sparse products (the same solver
as [`pca()`](https://cmmr.github.io/ecodive/reference/pca.md) and
[`pcoa()`](https://cmmr.github.io/ecodive/reference/pcoa.md)); the
descent's cost and gradients are sums over the non-zero counts; the line
search's cost along the search direction is a quartic polynomial whose
coefficients take one pass; and the final PCA reduces to \\k \times k\\
problems.

Each descent step takes time proportional to the number of non-zero
counts times \\k^2\\, plus \\k^4/4\\ per sample for re-fitting \\S\\.
The initial SVD takes a number of steps that depends on the gap between
the `n_axes`-th and next singular values, each a pass over the non-zero
counts plus work on a basis of \\\min(n, p)\\-long vectors. Memory
beyond the input is about 24 bytes per non-zero count, plus about \\80
(n + p) k\\ bytes for the factors, plus about 1.5 kB per sample or per
feature, whichever there are fewer of, for the Lanczos basis.

Threads (`cpus`) share every pass over the non-zero counts; small tables
use one thread. Results are identical from run to run and for any number
of `cpus`; R's random number generator is neither used nor changed. Each
axis is flipped so that its largest score in absolute value is positive,
with the loadings flipped to match.

**Biplots**

The scores are \\u\\\mathrm{diag}(s)\\ and the loadings are the unit
vectors \\v\\: a distance (form) biplot, in which distances between
samples are preserved and each feature's arrow shows the direction in
which its robust clr increases. (gemelli, and QIIME 2's Emperor, plot
\\u\\ and \\v\\.) The loadings are much shorter than the scores;
`plot(ord)` scales them to fit among the samples and draws them as
arrows (see
[`plot.ecodive_ord()`](https://cmmr.github.io/ecodive/reference/plot.ecodive_ord.md)).
`plot(ord, scaling = 'covariance')` draws the compositional (covariance)
biplot instead, in which rays and `links` read as standard deviations of
the completed rclr values and of their log ratios, and
`scaling = 'contribution'` marks the features that contribute most; see
"Compositional biplots" in
[`plot.ecodive_ord()`](https://cmmr.github.io/ecodive/reference/plot.ecodive_ord.md):

    ord <- rpca(ex_counts, n_axes = 2)
    plot(ord)

**Iterations**

OptSpace minimizes the error on the observed values only, so with many
iterations it can overfit them, and the completed values (and the
eigenvalues) can grow far beyond the data. For example, on a 20
\\\times\\ 10 table with half its counts zero, the first singular value
was 15.5 after 5 iterations, 30.2 after 50, and 41.7 after 400;
gemelli's own OptSpace behaves the same. The default of 5 is gemelli's
and is recommended; `cost` shows how the fit changes.

**Distances**

With `distances = TRUE`, `rpca()` also returns the distances that
gemelli returns with its ordination (which it describes as the Aitchison
distance of the sample loadings): Euclidean distances between the rows
of OptSpace's sample factor \\U\\, which are normalized so that each of
its `n_axes` columns has a squared length of about \\n\\, before the
singular values in \\S\\ are applied. All `n_axes` axes count equally in
them. They are computed in parallel straight into a `dist` object, so
they can go to
[`pcoa()`](https://cmmr.github.io/ecodive/reference/pcoa.md),
[`nmds()`](https://cmmr.github.io/ecodive/reference/nmds.md) or
[`permanova()`](https://cmmr.github.io/ecodive/reference/permanova.md),
and nothing of size \\n \times n\\ is made without `distances = TRUE`.

They differ from two other distances:

- `dist(ord)`: Euclidean distances between the returned scores, i.e.
  between the samples' rows of the centered completed matrix, where each
  axis counts in proportion to its variance.

- [`robust_aitchison()`](https://cmmr.github.io/ecodive/reference/robust_aitchison.md):
  Euclidean distances between the samples' robust clr values with no
  completion: missing values count as 0, so each pair of samples is
  compared on the features observed in either, and no low-rank model is
  fitted. For a table with no zeros and `n_axes` at least the rank of
  its clr matrix, the completed matrix is the clr matrix, so `dist(ord)`
  is then the same as
  [`robust_aitchison()`](https://cmmr.github.io/ecodive/reference/robust_aitchison.md)
  and
  [`aitchison()`](https://cmmr.github.io/ecodive/reference/aitchison.md).

**Differences from gemelli**

`rpca()` is a port of `gemelli.rpca.rpca()` (gemelli 0.0.13), and gives
its results to within rounding error and the initial SVD's tolerance,
with these exceptions. On the package's test tables, results agree with
gemelli's to about \\10^{-13}\\ (relative). Ill-conditioned problems
agree less closely: when the `n_axes`-th and next singular values of the
rclr matrix are nearly tied, the initial subspace (in gemelli as here)
is only determined to about \\10^{-15}\\ divided by their relative gap,
and results can then differ from gemelli's by \\10^{-10}\\ or more.

- gemelli's OptSpace treats any robust clr value that is exactly 0 as
  missing, which depends on rounding. Here a value is missing exactly
  when its count is 0.

- gemelli keeps samples with a single non-zero feature. Their robust clr
  is 0, which gemelli treats as missing, so they have no observed values
  and their position only reflects the other samples. `rpca()` drops
  them with a warning.

- gemelli requires \\2 \le k \le \min(n, p) - 1\\. `rpca()` accepts
  `n_axes = 1`, and reduces `n_axes` above \\\min(n, p) - 1\\ with a
  warning. It also limits `n_axes` to 10, because re-fitting \\S\\ takes
  time in proportion to \\k^4\\; gemelli has no limit but suggests \\k
  \< 10\\. gemelli adds an axis of zeros when \\k = 2\\; `rpca()`
  doesn't.

- gemelli's `rpca()` takes `max_iterations` but doesn't pass it on, so
  it always runs 5 iterations; here `max_iters` is used. `tol` is
  OptSpace's own.

- `eig` and the scores are scaled as described in "Relation to gemelli's
  results".

- Axes whose variance is at rounding-error level (below
  `sqrt(.Machine$double.eps)` times the larger of the first axis's and
  the rclr values' sum of squares, i.e. variation below about
  \\10^{-4}\\ of the data's in amplitude) are dropped with a warning; if
  no axis is left (e.g. all samples have the same composition), `rpca()`
  stops with an error. gemelli returns such axes.

- The line search's trial costs are computed from a polynomial rather
  than by re-summing, which differs only by rounding; in a borderline
  case that can change which step length is accepted.

## Sequencing depth

`rpca()` is not a correction for uneven sequencing depth. The robust clr
divides each sample by the geometric mean of its own non-zero counts, so
scaling a sample's counts changes nothing; but a deeper sample has more
non-zero features, so which values are missing (the zeros that OptSpace
completes) depends on depth, and depth can reach the result that way (an
inference from the method, not a measured effect). Schloss (2026)
corrected "numerous problems" in the benchmark that had supported robust
Aitchison PCA and found that it "was not insensitive to uneven
sequencing effort and did not perform as well as rarefaction" (see also
Schloss 2024).

To check a result, correlate its axes with log library size, fit library
size onto it with
[`envfit()`](https://cmmr.github.io/ecodive/reference/envfit.md)
(\\r^2\\ and a permutation p-value), and compare it with an ordination
of rarefied data from
[`beta_div_rarefied()`](https://cmmr.github.io/ecodive/reference/rarefied_diversity.md),
here rarefied to the smallest library so that no sample is dropped:

    depth <- rowSums(counts)
    ord   <- rpca(counts)
    cor(ord, log(depth[rownames(ord)]))              # per axis
    envfit(ord, data.frame(log_depth = log(depth)))

    dm_rar  <- beta_div_rarefied(counts, 'robust_aitchison', depth = min(depth))
    ord_rar <- pcoa(dm_rar, n_axes = 2)
    procrustes_test(ord_rar, ord)

## Ordination result

Every ordination function
([`pcoa()`](https://cmmr.github.io/ecodive/reference/pcoa.md),
[`pca()`](https://cmmr.github.io/ecodive/reference/pca.md), `rpca()`,
[`dbrda()`](https://cmmr.github.io/ecodive/reference/dbrda.md),
[`capda()`](https://cmmr.github.io/ecodive/reference/capda.md),
[`capscale()`](https://cmmr.github.io/ecodive/reference/capscale.md),
[`mds()`](https://cmmr.github.io/ecodive/reference/mds.md),
[`nmds()`](https://cmmr.github.io/ecodive/reference/nmds.md),
[`isomap()`](https://cmmr.github.io/ecodive/reference/isomap.md),
[`tsne()`](https://cmmr.github.io/ecodive/reference/tsne.md),
[`umap()`](https://cmmr.github.io/ecodive/reference/umap.md),
[`diffusion_map()`](https://cmmr.github.io/ecodive/reference/diffusion_map.md),
and so
[`dist_ord()`](https://cmmr.github.io/ecodive/reference/dist_ord.md))
returns the same kind of object: a numeric matrix with one row per
sample and one column per axis, so that it can go straight into a data
frame. Rows are named after the samples, when the input has names.
Columns are named after the method: `"PCoA1"`, `"PC1"`, `"RPCA1"`,
`"dbRDA1"` or `"CAP1"` (then `"MDS1"` for unconstrained axes), `"MDS1"`,
`"NMDS1"`, `"Isomap1"`, `"TSNE1"`, `"UMAP1"`, `"DC1"`, and so on.

Its attributes always begin with these three, in this order, each with
one value per column:

- `method`: The method's ID, e.g. `"pcoa"` or `"nmds"`.

- `eig`: Each axis's eigenvalue, on the method's own scale:
  [`pcoa()`](https://cmmr.github.io/ecodive/reference/pcoa.md) and
  [`isomap()`](https://cmmr.github.io/ecodive/reference/isomap.md) give
  the eigenvalues of Gower's centered matrix (sums of squares);
  [`pca()`](https://cmmr.github.io/ecodive/reference/pca.md) and
  `rpca()` give variances, which are
  [`pcoa()`](https://cmmr.github.io/ecodive/reference/pcoa.md)'s divided
  by \\n - 1\\ for \\n\\ samples; and
  [`dbrda()`](https://cmmr.github.io/ecodive/reference/dbrda.md) and
  [`capscale()`](https://cmmr.github.io/ecodive/reference/capscale.md)
  follow `vegan`, which also divides by \\n - 1\\ when any distance is 4
  or more.
  [`diffusion_map()`](https://cmmr.github.io/ecodive/reference/diffusion_map.md)
  gives the eigenvalues of its transition matrix. `NA` for
  [`mds()`](https://cmmr.github.io/ecodive/reference/mds.md),
  [`nmds()`](https://cmmr.github.io/ecodive/reference/nmds.md),
  [`tsne()`](https://cmmr.github.io/ecodive/reference/tsne.md), and
  [`umap()`](https://cmmr.github.io/ecodive/reference/umap.md), which
  have no eigenvalues.

- `prop`: The proportion of the total variance (or inertia) that each
  axis explains. Unlike `eig`, it is comparable between methods, so use
  it to label axes. `NA` where it isn't defined.

Attributes particular to the method follow them, and last `display`,
with the ordination's title for
[`plot()`](https://rdrr.io/r/graphics/plot.default.html) and
[`print()`](https://rdrr.io/r/base/print.html): the method's name, and
for the methods that take distances, the distance matrix's title, such
as "Principal Coordinates Analysis of Bray-Curtis Dissimilarity" (see
[ecodive_display](https://cmmr.github.io/ecodive/reference/ecodive_display.md)).
The matrix has class `"ecodive_ord"` (as well as `"matrix"`), so that
[`print()`](https://rdrr.io/r/base/print.html) lists the other
attributes by name rather than in full, and
[`plot()`](https://rdrr.io/r/graphics/plot.default.html) draws the
samples on the first two axes, labelled from the attributes, with any
loadings, constraints and centroids on top (see
[`plot.ecodive_ord()`](https://cmmr.github.io/ecodive/reference/plot.ecodive_ord.md)).
`plot(ord, "Species", iris)` colours the samples by a column of
metadata. Subsetting with `[`, or
[`as.data.frame()`](https://rdrr.io/r/base/as.data.frame.html), gives a
plain matrix or data frame without the attributes.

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

Martino, C., Morton, J. T., Marotz, C. A., Thompson, L. R., Tripathi,
A., Knight, R., & Zengler, K. (2019). A novel sparse compositional
technique reveals microbial perturbations. *mSystems*, 4(1), e00016-19.
[doi:10.1128/mSystems.00016-19](https://doi.org/10.1128/mSystems.00016-19)

Schloss, P. D. (2026). Rarefaction is better than robust Aitchison PCA
and other compositional data analysis methods at controlling for uneven
sequencing effort. *mSystems*, 11, e00930-26.
[doi:10.1128/msystems.00930-26](https://doi.org/10.1128/msystems.00930-26)

Schloss, P. D. (2024). Rarefaction is currently the best approach to
control for uneven sequencing effort in amplicon sequence analyses.
*mSphere*, 9, e00354-23.
[doi:10.1128/msphere.00354-23](https://doi.org/10.1128/msphere.00354-23)

Keshavan, R. H., Montanari, A., & Oh, S. (2010). Matrix completion from
a few entries. *IEEE Transactions on Information Theory*, 56(6),
2980-2998.
[doi:10.1109/TIT.2010.2046205](https://doi.org/10.1109/TIT.2010.2046205)

Aitchison, J. (1986). *The Statistical Analysis of Compositional Data*.
Chapman & Hall, London.

Martino, C. (2019). *gemelli* (Python package, version 0.0.13). BSD
3-Clause License. <https://pypi.org/project/gemelli/>

## See also

[`pca()`](https://cmmr.github.io/ecodive/reference/pca.md), which with
`norm = 'rclr'` keeps zeros as 0 rather than completing them;
[`rpca_phylo()`](https://cmmr.github.io/ecodive/reference/rpca_phylo.md),
the same over the nodes of a phylogenetic tree;
[`pcoa()`](https://cmmr.github.io/ecodive/reference/pcoa.md);
[`robust_aitchison()`](https://cmmr.github.io/ecodive/reference/robust_aitchison.md);
[`beta_div_rarefied()`](https://cmmr.github.io/ecodive/reference/rarefied_diversity.md),
for a rarefied comparison.

## Examples

``` r
    ord <- rpca(iris[, 1:4])
    plot(ord, 'Species', iris)

    ord
#> # A matrix: 150 samples × 3 axes
#> # Robust Aitchison PCA
#> # % of variance: 96.8, 2.7, 0.5
#>    RPCA1    RPCA2    RPCA3
#> 1  1.24   0.00549  0.00832
#> 2  1.14  -0.0501   0.0566
#> 3  1.17   0.0369   0.0156
#> 4  1.12  -0.0828  -0.0332
#> 5  1.25   0.0188  -0.0217
#> 6  0.787  0.234   -0.0196
#> 7  0.898  0.207   -0.0291
#> 8  1.2   -0.0565  -0.0155
#> 9  1.08  -0.0507  -0.0103
#> 10 1.63  -0.433   -0.0324
#> # … 140 more samples
#> # Use print(x, n = ...) to see more samples
#> # Attributes: method, eig, prop, trace, loadings, cost, n_iters
    str(ord)
#>  'ecodive_ord' num [1:150, 1:3] 1.24 1.14 1.17 1.12 1.25 ...
#>  - attr(*, "dimnames")=List of 2
#>   ..$ : chr [1:150] "1" "2" "3" "4" ...
#>   ..$ : chr [1:3] "RPCA1" "RPCA2" "RPCA3"
#>  - attr(*, "method")= chr "rpca"
#>  - attr(*, "eig")= num [1:3] 0.67591 0.01909 0.00325
#>  - attr(*, "prop")= num [1:3] 0.96799 0.02735 0.00466
#>  - attr(*, "trace")= num 0.698
#>  - attr(*, "loadings")= num [1:4, 1:3] 0.349 0.575 -0.216 -0.708 -0.117 ...
#>   ..- attr(*, "dimnames")=List of 2
#>   .. ..$ : chr [1:4] "Sepal.Length" "Sepal.Width" "Petal.Length" "Petal.Width"
#>   .. ..$ : chr [1:3] "RPCA1" "RPCA2" "RPCA3"
#>  - attr(*, "cost")= num [1:2] 2.67e-15 2.62e-15
#>  - attr(*, "n_iters")= int 1
#>  - attr(*, "display")=List of 1
#>   ..$ title: chr "Robust Aitchison PCA"
```
