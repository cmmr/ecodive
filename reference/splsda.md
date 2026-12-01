# Sparse Partial Least Squares Discriminant Analysis (sPLS-DA)

Supervised ordination that selects features: the components of a
(normalized) count table that best separate known groups, each built
from a chosen number of features only. Sparse PLS-DA (Lê Cao et al.
2011) is [`plsda()`](https://cmmr.github.io/ecodive/reference/plsda.md)
with an L1 penalty on each component's feature weights, so the features
it keeps are the ones that discriminate the groups. Gives the same
results as `mixOmics::splsda()`, computed straight from sparse input
without forming any dense table.

## Usage

``` r
splsda(
  counts,
  groups,
  data = NULL,
  n_features = 10L,
  margin = 1L,
  norm = "none",
  pseudocount = NULL,
  scale = TRUE,
  n_axes = 2L,
  max_iters = 500L,
  tol = 1e-06,
  cpus = n_cpus()
)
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

  The number of features each component keeps (`mixOmics`' `keepX`): one
  whole number for every component, or one per component. Values above
  the number of features keep them all (and then the component is
  [`plsda()`](https://cmmr.github.io/ecodive/reference/plsda.md)'s).
  Default: `10`.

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

  The number of components to return. Default: `2`, or the length of
  `n_features` when it gives one value per component. Reduced to \\n -
  1\\ for \\n\\ samples, or to the number of features, if fewer; and,
  with a warning, to the number of components that the table can fit
  (see [`plsda()`](https://cmmr.github.io/ecodive/reference/plsda.md)).

- max_iters:

  The most iterations to run for each component (`mixOmics`' `max.iter`,
  which allows one more). Default: `500`.

- tol:

  The iterations for a component stop once the squared change in its
  (unit-length) weights is below `tol` (`mixOmics`' `tol`). Default:
  `1e-6`.

- cpus:

  How many parallel processing threads should be used. The default,
  [`n_cpus()`](https://cmmr.github.io/ecodive/reference/n_cpus.md), is
  the CPU cores this R process may use, within any limits set on it.
  Results are the same for any `cpus`.

## Value

A numeric matrix with one row per sample and one column per component,
named `"sPLSDA1"`, `"sPLSDA2"`, etc., of class `ecodive_splsda` (for
[predict()](https://cmmr.github.io/ecodive/reference/predict.ecodive_splsda.md))
as well as `ecodive_ord` (see "Ordination result" below). The values are
the X scores (`mixOmics`' `variates$X`). Attributes, as
[`plsda()`](https://cmmr.github.io/ecodive/reference/plsda.md)'s:

- `method`: `"splsda"`.

- `eig`, `prop`, `trace`: the variance of the table each component
  explains, its proportion of the total (`mixOmics`' `prop_expl_var$X`),
  and the total, as for
  [`plsda()`](https://cmmr.github.io/ecodive/reference/plsda.md).

- `loadings`: the X loadings (one row per feature, one column per
  component). They are not sparse.

- `weights`: the X weights, unit-length columns that are zero except for
  the features each component keeps (`mixOmics`' `loadings$X`).

- `y_loadings`, `vip`, `groups`, `centroids`: as for
  [`plsda()`](https://cmmr.github.io/ecodive/reference/plsda.md).

Then:

- `selected`: a list with one element per component: the features it
  keeps (names, or positions when the features have no names), ordered
  by decreasing absolute weight (`mixOmics::selectVar()`).

- `n_iters`: the iterations run for each component.

- `center`, `scale`: each feature's mean and standard deviation in the
  normalized table (`scale` only with `scale = TRUE`; 0 for constant
  features), and `norm` and `pseudocount`: the normalization. These are
  what
  [predict()](https://cmmr.github.io/ecodive/reference/predict.ecodive_splsda.md)
  needs to place new samples.

## Details

**Method**

As for [`plsda()`](https://cmmr.github.io/ecodive/reference/plsda.md),
let \\X_a\\ and \\Y_a\\ be what is left of the centred (and scaled)
table and dummy matrix of the groups before component \\a\\, and \\M =
X_a^T Y_a\\. Sparse PLS (Lê Cao et al. 2008) starts from the top
singular vectors \\u\\ and \\v\\ of \\M\\ (PLS-DA's weights) and
alternates

- \\u \leftarrow S(M v) / \|S(M v)\|\\, where \\S\\ soft-thresholds each
  element, \\S(z)\_j = \mathrm{sign}(z_j) \max(\|z_j\| - \lambda, 0)\\,
  with \\\lambda\\ chosen so that `n_features` features stay non-zero;

- \\v \leftarrow M^T u / \|M^T u\|\\ (the groups are not penalized);

until the squared change in \\u\\ is below `tol`, at most `max_iters`
times (with a warning if it doesn't settle). The weights are \\w = u\\;
scores, loadings and the deflation of both tables are then
[`plsda()`](https://cmmr.github.io/ecodive/reference/plsda.md)'s
(regression mode, as `mixOmics::splsda()`; Lê Cao et al. 2011).
\\\lambda\\ is the largest \\\|(Mv)\_j\|\\ of the features dropped: the
features kept are those whose \\\|(Mv)\_j\|\\ is at least the
`n_features`-th largest, so features tied at that value are all kept (as
by `mixOmics::splsda()`), and a component can keep more than
`n_features` when features are tied (such as identical columns).

With `n_features` at least the number of features, nothing is
thresholded and the result is
[`plsda()`](https://cmmr.github.io/ecodive/reference/plsda.md)'s.

**Choosing `n_features` and `n_axes`**

[`splsda_tune()`](https://cmmr.github.io/ecodive/reference/splsda_tune.md)
chooses both by cross-validation, and estimates how well the model
classifies new samples. As for any supervised ordination, the plot
separates the groups whether or not they differ; see
[`plsda()`](https://cmmr.github.io/ecodive/reference/plsda.md)'s
"Validate the separation".

**Matching mixOmics**

`splsda()` gives the same scores, weights (`loadings$X`), selected
features (`selectVar()`) and explained variance (`prop_expl_var$X`) as
`mixOmics::splsda(X, Y, ncomp, keepX)` with the same `scale`, `tol` and
`max.iter`, fitted to the normalized table, up to the signs of the
components: the same iterations from the same start. Its loadings and Y
loadings are those of the PLS model, as for
[`plsda()`](https://cmmr.github.io/ecodive/reference/plsda.md).

**Same names in other packages**

`mixOmics::splsda()` shares its name with ecodive's `splsda()`, and
whichever package was attached last masks the other's. Write
`ecodive::splsda()`, or use
[`count_ord()`](https://cmmr.github.io/ecodive/reference/count_ord.md),
which always runs ecodive's, to be sure.

**Component signs and reproducibility**

As for [`plsda()`](https://cmmr.github.io/ecodive/reference/plsda.md):
each component is flipped so that its largest score in absolute value is
positive. Results are identical from run to run and for any number of
`cpus`.

## Ordination result

Every ordination function
([`pcoa()`](https://cmmr.github.io/ecodive/reference/pcoa.md),
[`pca()`](https://cmmr.github.io/ecodive/reference/pca.md),
[`rpca()`](https://cmmr.github.io/ecodive/reference/rpca.md),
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
  [`rpca()`](https://cmmr.github.io/ecodive/reference/rpca.md) give
  variances, which are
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

## Pseudocount

The `pseudocount` parameter is only relevant when `norm = 'clr'` or
`norm = 'log'`.

Zeros are undefined in the centered log-ratio (CLR) transformation and
in the log of proportions. If `norm` is `'clr'` or `'log'`,
`pseudocount` is `NULL` (the default), and zeros are detected, the
function uses half the minimum non-zero value (`min(x[x>0]) / 2`) and
issues a warning.

To suppress the warning, provide an explicit value (e.g., `1`), or
replace the zeros first with
[`replace_zeros()`](https://cmmr.github.io/ecodive/reference/replace_zeros.md),
whose result needs no pseudocount.

**Why this matters:** The choice of pseudocount is not neutral; it acts
as a weighting factor that can significantly distort downstream results,
especially for sparse datasets. See Gloor et al. (2017) and Kaul et al.
(2017) for open-access discussions on the mathematical implications, or
Costea et al. (2014) for the impact on community clustering.

See [`aitchison`](https://cmmr.github.io/ecodive/reference/aitchison.md)
for references.

## References

Lê Cao, K.-A., Boitard, S., & Besse, P. (2011). Sparse PLS discriminant
analysis: biologically relevant feature selection and graphical displays
for multiclass problems. *BMC Bioinformatics*, 12, 253.
[doi:10.1186/1471-2105-12-253](https://doi.org/10.1186/1471-2105-12-253)

Lê Cao, K.-A., Rossouw, D., Robert-Granié, C., & Besse, P. (2008). A
sparse PLS for variable selection when integrating omics data.
*Statistical Applications in Genetics and Molecular Biology*, 7(1), 35.
[doi:10.2202/1544-6115.1390](https://doi.org/10.2202/1544-6115.1390)

Rohart, F., Gautier, B., Singh, A., & Lê Cao, K.-A. (2017). mixOmics: an
R package for 'omics feature selection and multiple data integration.
*PLoS Computational Biology*, 13(11), e1005752.
[doi:10.1371/journal.pcbi.1005752](https://doi.org/10.1371/journal.pcbi.1005752)

## See also

[`splsda_tune()`](https://cmmr.github.io/ecodive/reference/splsda_tune.md),
[`predict.ecodive_splsda()`](https://cmmr.github.io/ecodive/reference/predict.ecodive_splsda.md),
[`plsda()`](https://cmmr.github.io/ecodive/reference/plsda.md),
[`oplsda()`](https://cmmr.github.io/ecodive/reference/oplsda.md),
[`permanova()`](https://cmmr.github.io/ecodive/reference/permanova.md),
[`count_ord()`](https://cmmr.github.io/ecodive/reference/count_ord.md)

## Examples

``` r
    # Sparse PLS-DA of iris, as if its measurements were counts.
    counts <- round(iris[, 1:4] * 10)
    ord    <- splsda(counts, 'Species', iris, n_features = c(2, 1))
    ord
#> # A matrix: 150 samples × 2 axes
#> # Sparse Partial Least Squares Discriminant Analysis
#> # % of variance: 71.3, 22.5
#>    sPLSDA1 sPLSDA2
#>  1   -1.87   0.479
#>  2   -1.87  -0.668
#>  3   -1.91  -0.221
#>  4   -1.83  -0.427
#>  5   -1.87   0.708
#>  6   -1.57   1.48
#>  7   -1.78   0.276
#>  8   -1.83   0.261
#>  9   -1.87  -0.898
#> 10   -1.92  -0.453
#> # … 140 more samples
#> # Use print(x, n = ...) to see more samples
#> # Attributes: method, eig, prop, trace, loadings, weights, y_loadings, vip,
#> #   groups, centroids, selected, n_iters, center, scale, norm, pseudocount
    plot(ord)

    attr(ord, 'selected')
#> $sPLSDA1
#> [1] "Petal.Length" "Petal.Width" 
#> 
#> $sPLSDA2
#> [1] "Sepal.Width"
#> 

    # CLR-transformed microbiome counts, 5 features per component.
    grp <- rep(c('a', 'b'), length.out = nrow(ex_counts))
    ord <- splsda(ex_counts, grp, n_features = 5, norm = 'clr', pseudocount = 1)
    attr(ord, 'selected')
#> $sPLSDA1
#> [1] "Bacteroides"       "Propionibacterium" "Corynebacterium"  
#> [4] "Staphylococcus"    "Streptococcus"    
#> 
#> $sPLSDA2
#> [1] "Haemophilus"     "Staphylococcus"  "Bacteroides"     "Streptococcus"  
#> [5] "Corynebacterium"
#> 
    plot(ord, type = 'rank')

```
