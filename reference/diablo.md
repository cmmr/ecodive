# DIABLO: Multi-Block Sparse PLS Discriminant Analysis

Supervised integration of several tables measured on the same samples (a
microbiome, a metabolome, a host transcriptome, ...): for each table
("block"), sparse components that both separate known groups and agree
with the other blocks' components, each built from a chosen number of
features. DIABLO (Singh et al. 2019) is a multi-block
[`splsda()`](https://cmmr.github.io/ecodive/reference/splsda.md): sparse
generalized canonical correlation analysis (SGCCA; Tenenhaus et al.
2014) with the groups' dummy matrix as one more block. Gives the same
results as `mixOmics::block.splsda()`, computed straight from sparse
input without forming any dense table.

## Usage

``` r
diablo(
  counts,
  groups,
  data = NULL,
  n_features = NULL,
  design = 0.1,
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

  A named list of two or more tables (one is allowed) over the same
  samples: count tables of any type ecodive reads, or numeric matrices
  or data frames of other measurements (such as log intensities, which
  may be negative, with `norm = "none"`). When every table has sample
  names, the samples are matched by name (the first table's order is
  kept); otherwise they must be in the same order. Unnamed lists are
  named `"block1"`, `"block2"`, etc.

- groups:

  The group of each sample: a vector with one value per sample, or the
  name of a column of `data`. As for
  [`plsda()`](https://cmmr.github.io/ecodive/reference/plsda.md).

- data:

  A data frame with a column named by `groups`, its rows matched to the
  samples by name (or in order).

- n_features:

  The number of features each block's components keep (`mixOmics`'
  `keepX`): a list with one element per block (matched by name, or in
  order), each one whole number for every component or one per
  component, or `NULL` for all of that block's features. A single vector
  applies to every block. Values above a block's number of features keep
  them all. Default: `NULL`, every feature.

- design:

  How strongly the blocks' components are linked to each other (each
  block's link to the groups is always 1): one number between 0 and 1
  for every pair of blocks, `"full"` (1) or `"null"` (0), or a symmetric
  matrix with one row and column per block (matched by name when it has
  names). Default: `0.1` (Singh et al. 2019's recommendation: mostly
  discrimination; see Details).

- margin, norm, pseudocount, scale:

  As for [`plsda()`](https://cmmr.github.io/ecodive/reference/plsda.md):
  one value for every block, or a list (or vector) with one per block.
  `scale` scales each block's features to unit variance.

- n_axes:

  The number of components of every block (`mixOmics`' `ncomp`).
  Default: `2`, or the length of `n_features`' vectors when they give
  one value per component. Reduced to \\n - 1\\ for \\n\\ samples, or to
  the smallest block's number of features; and, with a warning, to the
  number of components that the blocks can fit.

- max_iters:

  The most iterations to run for each component (`mixOmics`' `max.iter`,
  which allows one more). Default: `500`.

- tol:

  The iterations for a component stop once the largest squared change in
  any block's (unit-length) weights is below `tol` (`mixOmics`' `tol`).
  Default: `1e-6`.

- cpus:

  How many threads to use. Results are the same for any number.

## Value

A list of class `ecodive_diablo`:

- `scores`: a named list with one ordination per block (see "Ordination
  result" below), columns `"DIABLO1"`, `"DIABLO2"`, etc.: the block's
  components (`mixOmics`' `variates`), so that
  `plot(res$scores$metabolome)` plots one block. Each has
  [`splsda()`](https://cmmr.github.io/ecodive/reference/splsda.md)'s
  attributes: `method` (`"diablo"`), `eig`, `prop`, `trace`, `loadings`,
  `weights` (`mixOmics`' `loadings`), `y_loadings` (the block's
  regression of the groups' dummy matrix on its scores, for prediction),
  `groups`, `centroids`, `selected`, `center`, `scale`, `norm`,
  `pseudocount`; and `feature_cor` (the correlation of each selected
  feature with the block's components: `mixOmics::plotVar()`'s
  coordinates) and `group_means` (each selected feature's mean in each
  group, in the normalized table).

- `design`: the design matrix used, with a row and column for the groups
  (`"Y"`).

- `y_weights`, `y_scores`: the weights and components of the groups'
  dummy matrix (`mixOmics`' `loadings$Y`, `variates$Y`).

- `block_weights`: a matrix with one row per block and one column per
  component: the correlation of each block's component with the groups'
  (`mixOmics`' `weights`). Their means over the components weight the
  blocks' votes in
  [predict()](https://cmmr.github.io/ecodive/reference/predict.ecodive_diablo.md).

- `correlation`: an array, blocks \\\times\\ blocks \\\times\\
  components, of the correlations between the blocks' components.

- `n_iters`: the iterations run for each component.

The list's attributes are `method` (`"diablo"`) and `display` (its
title).

## Details

**Method**

Each block \\X_q\\ (\\q = 1 \dots Q\\) is centred and, with `scale`,
scaled, and the groups' dummy matrix \\Y\\ likewise (scaled unless every
block has `scale = FALSE`). Component \\h\\ finds a unit weight vector
\\a_j\\ for every block (\\Y\\ included) that maximizes \$\$\sum\_{j \ne
k} c\_{jk} \mathrm{cov}(X_j a_j, X_k a_k)\$\$ with `n_features` non-zero
weights in each \\a_q\\, \\c\_{jk}\\ being the design (1 between each
block and \\Y\\). It is found by SGCCA's block relaxation with the Horst
scheme (Tenenhaus et al. 2014): start each \\a_q\\ from the top singular
vectors of \\X_q^T Y\\, then update the blocks in turn, \\a_j \leftarrow
S(X_j^T z_j) / \|S(X_j^T z_j)\|\\ with \\z_j = \sum\_{k \ne j} c\_{jk}
X_k a_k\\ and \\S\\
[`splsda()`](https://cmmr.github.io/ecodive/reference/splsda.md)'s
soft-thresholding (no thresholding for \\Y\\), until the largest squared
change in a weight vector is below `tol`. Each block is then deflated on
its own component, and \\Y\\ on the average of the blocks' regression
deflations (as `mixOmics::block.splsda()`'s regression mode).

**The design**

The links between blocks trade discrimination against agreement:
`design = 0` fits each block's sparse PLS-DA separately (they share only
the groups), and `design = 1` makes the blocks' components as correlated
as they can be. Singh et al. (2019) found 0.1 a good compromise, with
clearly better prediction than 1 and much of its agreement.

**Normalization per block**

Give each block the normalization that suits it:
`norm = list(microbiome = "clr", metabolome = "none")`, for instance,
with `pseudocount` as a list too. Blocks that aren't counts (log
intensities, already transformed values) are used as they are with
`norm = "none"`.

**Validate the separation**

Supervised components separate the groups whether or not the groups
differ, so judge the model by cross-validation:
[`diablo_tune()`](https://cmmr.github.io/ecodive/reference/diablo_tune.md)
chooses `n_features` and `n_axes` and estimates how well the model
classifies new samples, and
[predict()](https://cmmr.github.io/ecodive/reference/predict.ecodive_diablo.md)
classifies new ones.

**Matching mixOmics**

`diablo()` gives the same components, weights, selected features,
explained variance (`prop_expl_var`) and block weights (`weights`) as
`mixOmics::block.splsda(X, Y, ncomp, keepX, design)` with the same
`scale`, `tol` and `max.iter` (and its default `init = "svd"`,
`scheme = "horst"`), fitted to the normalized tables, up to each
component's sign: the same iterations from the same start.

Differences:

- `design` defaults to 0.1; `mixOmics` uses 1 when `design` is missing.

- Features tied at a block's `n_features`-th largest weight are all
  kept, as by `mixOmics` and
  [`splsda()`](https://cmmr.github.io/ecodive/reference/splsda.md).

- The starting vectors' signs are aligned (each block's singular vector
  with \\Y\\ pointing the same way as the first block's); `mixOmics`
  takes LAPACK's signs, which can start the iterations elsewhere (the
  same fit when they converge to the same point).

- Each component's signs are set by the first block (its largest score
  is positive), for every block and \\Y\\ together.

- `mixOmics::block.splsda()`'s `near.zero.var`, missing values and the
  centroid and factorial schemes are not supported: tables must have no
  `NA`s.

**Relation to other methods**

With one block, `diablo()` is
[`splsda()`](https://cmmr.github.io/ecodive/reference/splsda.md) (at
convergence). Unsupervised methods for several tables give different
answers: co-inertia analysis finds the shared structure of exactly two
tables with no groups, and joint robust PCA gives all tables one set of
sample scores. Use DIABLO to discriminate known groups and select the
features of each table that do so together.

**Component signs and reproducibility**

Results are identical from run to run and for any number of `cpus`.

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

Singh, A., Shannon, C. P., Gautier, B., Rohart, F., Vacher, M., Tebbutt,
S. J., & Lê Cao, K.-A. (2019). DIABLO: an integrative approach for
identifying key molecular drivers from multi-omics assays.
*Bioinformatics*, 35, 3055–3062.
[doi:10.1093/bioinformatics/bty1054](https://doi.org/10.1093/bioinformatics/bty1054)

Tenenhaus, A., Philippe, C., Guillemot, V., Lê Cao, K.-A., Grill, J., &
Frouin, V. (2014). Variable selection for generalized canonical
correlation analysis. *Biostatistics*, 15, 569–583.
[doi:10.1093/biostatistics/kxu001](https://doi.org/10.1093/biostatistics/kxu001)

Tenenhaus, A., & Tenenhaus, M. (2011). Regularized generalized canonical
correlation analysis. *Psychometrika*, 76, 257–284.
[doi:10.1007/s11336-011-9206-8](https://doi.org/10.1007/s11336-011-9206-8)

Lê Cao, K.-A., Boitard, S., & Besse, P. (2011). Sparse PLS discriminant
analysis: biologically relevant feature selection and graphical displays
for multiclass problems. *BMC Bioinformatics*, 12, 253.
[doi:10.1186/1471-2105-12-253](https://doi.org/10.1186/1471-2105-12-253)

Rohart, F., Gautier, B., Singh, A., & Lê Cao, K.-A. (2017). mixOmics: an
R package for 'omics feature selection and multiple data integration.
*PLoS Computational Biology*, 13(11), e1005752.
[doi:10.1371/journal.pcbi.1005752](https://doi.org/10.1371/journal.pcbi.1005752)

## See also

[`diablo_tune()`](https://cmmr.github.io/ecodive/reference/diablo_tune.md),
[`predict.ecodive_diablo()`](https://cmmr.github.io/ecodive/reference/predict.ecodive_diablo.md),
[`plot.ecodive_diablo()`](https://cmmr.github.io/ecodive/reference/plot.ecodive_diablo.md),
[`splsda()`](https://cmmr.github.io/ecodive/reference/splsda.md),
[`plsda()`](https://cmmr.github.io/ecodive/reference/plsda.md)

## Examples

``` r
    # Two blocks measured on the same 40 samples.
    set.seed(1)
    grp   <- rep(c('a', 'b'), each = 20)
    micro <- matrix(rpois(40 * 30, 5), 40, 30,
                    dimnames = list(paste0('s', 1:40), paste0('taxon', 1:30)))
    micro[grp == 'b', 1:3] <- micro[grp == 'b', 1:3] + 10
    metab <- matrix(rnorm(40 * 20), 40, 20,
                    dimnames = list(paste0('s', 1:40), paste0('m', 1:20)))
    metab[grp == 'b', 1:2] <- metab[grp == 'b', 1:2] + 2

    res <- diablo(list(micro = micro, metab = metab), grp,
                  n_features = list(micro = 5, metab = 3),
                  norm = list(micro = 'clr', metab = 'none'),
                  pseudocount = list(micro = 1, metab = NULL))
    res
#> DIABLO (Block Sparse PLS-DA): 2 blocks, 40 samples, 2 groups, 2 components
#>  block features kept DIABLO1 cor Y DIABLO1 kept DIABLO2 cor Y DIABLO2
#>  micro 30       5            0.970         5            0.385        
#>  metab 20       3            0.810         3            0.426        
#> Design: 0.1 between blocks, 1 with the groups
    res$scores$micro
#> # A matrix: 40 samples × 2 axes
#> # DIABLO: micro
#> # % of variance: 11.9, 7.9
#>     DIABLO1 DIABLO2
#> s1     1.26   4
#> s2     1.2   -0.957
#> s3     1.85  -1.44
#> s4     1.19  -1.09
#> s5     1.8    0.104
#> s6     1.18  -1.73
#> s7     1.44  -0.108
#> s8     1.81  -0.899
#> s9     1.44  -0.14
#> s10    2.52   0.892
#> # … 30 more samples
#> # Use print(x, n = ...) to see more samples
#> # Attributes: method, eig, prop, trace, loadings, weights, y_loadings, groups,
#> #   centroids, selected, feature_cor, group_means, center, scale, norm,
#> #   pseudocount
    plot(res)

    plot(res, type = 'diablo')
```
