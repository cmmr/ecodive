# Diffusion Map

Ordinates samples from their distances, for plotting beta diversity, by
a random walk among each sample's nearest neighbours: samples that the
walk links by many short paths end up close together. Suits continuous
gradients and trajectories, such as time series and successions, which
[`pcoa()`](https://cmmr.github.io/ecodive/reference/pcoa.md) bends into
arches. A parallel C port of the diffusion maps of pydiffmap
(`kernel = "gaussian"`) and scanpy's `tl.diffmap()`
(`kernel = "adaptive"` or `"umap"`).

## Usage

``` r
diffusion_map(
  dm,
  n_axes = 3L,
  n_neighbors = 15L,
  kernel = "gaussian",
  epsilon = "bgh",
  alpha = 0.5,
  t = 1,
  cpus = n_cpus()
)
```

## Arguments

- dm:

  A `dist` object, such as from
  [`beta_div()`](https://cmmr.github.io/ecodive/reference/beta_div.md)
  or [`bray()`](https://cmmr.github.io/ecodive/reference/bray.md), or a
  symmetric numeric matrix of distances. Must not contain `NA`s or
  negative values.

- n_axes:

  The number of diffusion components to return, after the trivial first
  one. Default: `3`. Reduced to \\n - 1\\ for \\n\\ samples.

- n_neighbors:

  How many nearest neighbours of each sample (not counting the sample
  itself) the kernel links it to. Values larger than \\n - 1\\ are
  reduced to \\n - 1\\. Default: `15`. (In pydiffmap's `k` and scanpy's
  `n_neighbors`, the sample counts among its own neighbours: give them
  `n_neighbors + 1`.)

- kernel:

  How to weight the links between neighbours: `"gaussian"` (the default;
  pydiffmap's), `"adaptive"` (scanpy's `method = "gauss"`, Haghverdi et
  al.'s), or `"umap"` (scanpy's default, UMAP's fuzzy graph). See
  "Kernels" below.

- epsilon:

  For `kernel = "gaussian"`, the bandwidth \\\varepsilon\\ (in squared
  units of `dm`): a positive number, or `"bgh"` (the default) to choose
  it from the data, by Berry, Harlim & Giannakis's rule, as pydiffmap
  does. Not used by the other kernels.

- alpha:

  The density normalization \\\alpha\\ of Coifman & Lafon, between 0 and
  1: `0` is the classical normalized graph Laplacian, `0.5` (the
  default, as in pydiffmap) the Fokker-Planck diffusion, and `1` the
  Laplace-Beltrami operator, which removes the effect of how densely the
  samples cover each region (scanpy always uses 1).

- t:

  The diffusion time \\t\\: each component is scaled by its eigenvalue
  to the power `t`, so that larger `t` shrinks the finer-scale
  components. A number of at least 0; `0` returns the unscaled
  eigenvectors. Default: `1`.

- cpus:

  How many parallel processing threads should be used. The default,
  [`n_cpus()`](https://cmmr.github.io/ecodive/reference/n_cpus.md), is
  the CPU cores this R process may use, within any limits set on it.
  Results are the same for any `cpus`.

## Value

A numeric matrix with one row per sample and one column per diffusion
component, named `"DC1"`, `"DC2"`, etc., as described in "Ordination
result" below. Its attributes are:

- `method`: `"diffusion_map"`.

- `eig`: The eigenvalue \\\lambda\\ of each component: of the transition
  matrix \\P\\, in \\(0, 1\]\\, largest first. The trivial eigenvalue 1
  of the constant eigenvector is left out.

- `prop`: `NA`: the eigenvalues don't partition a total variance.

- `kernel`: `"gaussian"`, `"adaptive"`, or `"umap"`.

- `epsilon`: The bandwidth \\\varepsilon\\ used, given or chosen (`NA`
  for the other kernels).

- `alpha`, `t`: As given.

- `n_neighbors`: The number of neighbours used.

- `components`: The number of connected components of the kernel's
  graph. `1` if it is connected (see below).

- `membership`: Each sample's component, an integer vector named by
  sample. Components are numbered in order of their first sample.

## Details

**Method**

1.  **Neighbours.** Each sample's `n_neighbors` nearest other samples,
    from `dm`. Ties are broken by sample order. Two samples are linked
    if either is among the other's neighbours.

2.  **Kernel.** Each link gets a weight \\K\_{ij}\\ from its distance
    \\d\_{ij}\\ (see "Kernels"); unlinked pairs get 0.

3.  **Density normalization.** With \\q_i = \sum_j K\_{ij}\\,
    \\K^{(\alpha)}\_{ij} = K\_{ij} / (q_i q_j)^\alpha\\.

4.  **Transition matrix.** \\P = D^{-1} K^{(\alpha)}\\, where \\D\\ is
    the diagonal matrix of the row sums \\d_i\\ of \\K^{(\alpha)}\\: the
    probabilities of a random walk's steps. Its eigenvalues are those of
    the symmetric \\T = D^{-1/2} K^{(\alpha)} D^{-1/2}\\, and its right
    eigenvectors are \\\psi = D^{-1/2} \phi\\ for \\T\\'s eigenvectors
    \\\phi\\; those are what is computed.

5.  **Diffusion map.** \\P\\'s largest eigenvalue is 1, with a constant
    eigenvector, which is dropped. The next `n_axes` eigenvectors, each
    scaled so that \\\sum_i \pi_i \psi_i^2 = 1\\, where \\\pi_i = d_i /
    \sum d\\ is the walk's stationary distribution, and multiplied by
    \\\lambda^t\\, are the coordinates (Coifman & Lafon 2006). The
    Euclidean distance between two samples' coordinates, over all the
    components, is then their diffusion distance at time \\t\\: how
    differently \\t\\ steps of the walk spread from each. Components
    with eigenvalues that aren't positive are dropped with a warning.

**Kernels**

- `"gaussian"`, pydiffmap's: \\K\_{ij} = \exp(-d\_{ij}^2 /
  4\varepsilon)\\, and \\K\_{ii} = 1\\, since pydiffmap counts each
  sample among its own neighbours. With `epsilon = "bgh"`,
  \\\varepsilon\\ is the power of 2, from \\2^{-40}\\ to \\2^{40}\\, at
  which \\\log \sum \exp(-d^2 / 4\varepsilon)\\, over the squared
  distances from each sample to itself and its neighbours, grows fastest
  against \\\log \varepsilon\\ (Berry, Harlim & Giannakis 2015; that
  rule assumes Euclidean distances, as pydiffmap warns, but works as a
  scale for others too).

- `"adaptive"`, scanpy's `method = "gauss"` (Haghverdi et al. 2016):
  each sample has its own width \\\sigma_i\\, where \\\sigma_i^2\\ is
  the median of its squared distances to its neighbours, and \\K\_{ij} =
  \sqrt{2 \sigma_i \sigma_j / (\sigma_i^2 + \sigma_j^2)} \exp(-d\_{ij}^2
  / (\sigma_i^2 + \sigma_j^2))\\, with \\K\_{ii} = 0\\. Narrow in dense
  regions and wide in sparse ones. Stops with an error if two linked
  samples both have \\\sigma = 0\\ (more than half their neighbours are
  duplicates).

- `"umap"`, scanpy's default: the fuzzy graph of
  [`umap()`](https://cmmr.github.io/ecodive/reference/umap.md) (uwot's,
  with the sample counted among its own `n_neighbors + 1` neighbours):
  \\w\_{ij} = \exp(-(d\_{ij} - \rho_i) / \sigma_i)\\, where \\\rho_i\\
  is the distance to the nearest neighbour and \\\sigma_i\\ is chosen so
  that each sample's weights sum to \\\log_2(\\`n_neighbors + 1`\\)\\,
  combined as \\K\_{ij} = w\_{ij} + w\_{ji} - w\_{ij} w\_{ji}\\, with
  \\K\_{ii} = 0\\.

The three agree on the general shape of a gradient; their eigenvalues
and the scale of their components differ.

**Disconnected neighbour graphs**

If the kernel's graph falls apart into \\c \> 1\\ connected components
(with clustered data, or a very small `epsilon`), no walk crosses
between them, and the eigenvalue 1 repeats \\c\\ times. Its eigenvectors
other than the constant one are constant on each component, and their
choice is arbitrary; `diffusion_map()` returns the first \\c - 1\\ of an
orthonormal basis built from the components in order (by Gram-Schmidt on
the indicators of components 2, 3, ..., after the constant vector), with
a warning. These components only separate the clusters; the following
ones show the structure within them. Raise `n_neighbors` (or `epsilon`)
to connect the graph.

**Speed and memory**

Neighbours are found straight from `dm`, in parallel, in about \\n^2\\
time; an \\n \times n\\ matrix is never made. The kernel and transition
matrix are sparse, with at most \\2 n\\ `n_neighbors` links (plus \\n\\
for the Gaussian kernel's diagonal), taking about 20 bytes each, besides
about 28 bytes per sample per neighbour while the kernel is built. The
eigenvectors come from block Lanczos iteration on the sparse \\T\\, as
in [`pcoa()`](https://cmmr.github.io/ecodive/reference/pcoa.md) (from a
dense solver up to 64 samples), with a basis of up to 100 vectors of
length \\n\\ (fewer above about 80,000 samples, so that each of its two
blocks stays within 64 MB). The leading eigenvalues of a diffusion map
are often very close together, which slows Lanczos down; it is run on a
polynomial in \\T\\ that spreads them apart, for five cheap sparse
products per step, and their eigenvalues then come from \\T\\ itself.
Choosing `epsilon` by `"bgh"` takes 81 passes over the neighbour
distances, divided among `cpus`.

**Differences from pydiffmap**

With `kernel = "gaussian"` and `n_neighbors` one less than pydiffmap's
`k`, `diffusion_map()` builds the same kernel and transition matrix as
`pydiffmap.diffusion_map.DiffusionMap.from_sklearn(k, epsilon, alpha, metric = "precomputed")`
(its default `bandwidth_type = None`), and the same eigenvalues and
eigenvectors, up to rounding and sign, except:

- **Scaling.** pydiffmap returns the eigenvalues of its generator \\L =
  (P - I) / \varepsilon\\, \\(\lambda - 1) / \varepsilon\\, and
  coordinates scaled by \\\sqrt{-1 / (\text{its eigenvalue})}\\ from
  unit-length eigenvectors. `diffusion_map()` returns \\\lambda\\ and
  the Coifman-Lafon coordinates \\\lambda^t \psi\\.

- **Ties.** pydiffmap (scikit-learn's neighbour search) breaks ties
  among neighbours in an order that isn't specified; `diffusion_map()`
  prefers the earlier sample, and always counts the sample itself, even
  among duplicates.

- **Not offered:** variable bandwidths (`bandwidth_type`), weight and
  density functions, `bgh_generous`, the bandwidth normalization, and
  out-of-sample extension
  ([`transform()`](https://rdrr.io/r/base/transform.html) of new
  samples).

**Differences from scanpy**

With `kernel = "adaptive"` or `"umap"`, `alpha = 1`, and `n_neighbors`
one less than scanpy's, `diffusion_map()` builds the same transition
matrix as `scanpy.tl.diffmap()` after
`scanpy.pp.neighbors(method = "gauss")` or `scanpy.pp.neighbors()` on
the same exact neighbours, except:

- **Components.** scanpy's `X_diffmap` holds \\T\\'s unit-length
  eigenvectors \\\phi\\, the trivial one first (`DC0`), unscaled.
  `diffusion_map()` drops the trivial one and returns \\\lambda^t
  \psi\\, with \\\psi_i = \phi_i / \sqrt{\pi_i}\\.

- **Precision.** scanpy rounds its eigenvalues and eigenvectors to
  single precision, and umap-learn computes the UMAP kernel in single
  precision; `diffusion_map()` uses double precision throughout. Its
  UMAP kernel is uwot's, which umap-learn's matches up to that rounding.

- **Neighbours.** scanpy finds approximate neighbours (by pynndescent)
  for large data; `diffusion_map()` always finds the exact ones.

**Coming from destiny**

destiny's `DiffusionMap()` (a different name, so the two don't mask each
other) has its own kernel and conventions, so its components differ from
those of all three kernels here.

**Reproducibility**

Given the same `dm` and arguments, results, including all attributes,
are bit-for-bit identical from run to run, in fresh R sessions, and for
any number of `cpus`. Each sample's neighbours, kernel row, and share of
each product with \\T\\ are computed by one thread in a fixed order of
operations, and sums across samples run in sample order. The
eigenvectors are as reproducible as
[`pcoa()`](https://cmmr.github.io/ecodive/reference/pcoa.md)'s. Each
component's sign is set as in
[`pcoa()`](https://cmmr.github.io/ecodive/reference/pcoa.md): its first
coordinate within a relative \\10^{-8}\\ of the largest in absolute
value is positive. No random numbers are drawn from R. Results can
differ in the last bits between computers or compilers, and components
whose eigenvalues are nearly tied can mix, as in any eigendecomposition.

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
`diffusion_map()`, and so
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
  or more. `diffusion_map()` gives the eigenvalues of its transition
  matrix. `NA` for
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

## References

Coifman, R. R., & Lafon, S. (2006). Diffusion maps. *Applied and
Computational Harmonic Analysis*, 21(1), 5-30.
[doi:10.1016/j.acha.2006.04.006](https://doi.org/10.1016/j.acha.2006.04.006)

Berry, T., Harlim, J., & Giannakis, D. (2015). Nonparametric forecasting
of low-dimensional dynamical systems. *Physical Review E*, 91, 032915.
[doi:10.1103/PhysRevE.91.032915](https://doi.org/10.1103/PhysRevE.91.032915)

Haghverdi, L., Buettner, M., Wolf, F. A., Buettner, F., & Theis, F. J.
(2016). Diffusion pseudotime robustly reconstructs lineage branching.
*Nature Methods*, 13, 845-848.
[doi:10.1038/nmeth.3971](https://doi.org/10.1038/nmeth.3971)

Wolf, F. A., Angerer, P., & Theis, F. J. (2018). SCANPY: large-scale
single-cell gene expression data analysis. *Genome Biology*, 19, 15.
[doi:10.1186/s13059-017-1382-0](https://doi.org/10.1186/s13059-017-1382-0)

## See also

[`isomap()`](https://cmmr.github.io/ecodive/reference/isomap.md),
[`umap()`](https://cmmr.github.io/ecodive/reference/umap.md),
[`pcoa()`](https://cmmr.github.io/ecodive/reference/pcoa.md),
[`dist_ord()`](https://cmmr.github.io/ecodive/reference/dist_ord.md)

## Examples

``` r
    dm  <- bray(iris[, 1:4])
    ord <- diffusion_map(dm, n_neighbors = 10)
#> Warning: The neighbor graph has 2 connected components; the first 1 diffusion components only separate them. Increase `n_neighbors` or `epsilon` to avoid this.
    plot(ord, 'Species', iris)

    ord
#> # A matrix: 150 samples × 3 axes
#> # Diffusion Map of Bray-Curtis Dissimilarity
#>     DC1    DC2       DC3
#>  1 1.42 -0.25  -3.41e-14
#>  2 1.42 -0.25     -4e-14
#>  3 1.42 -0.249 -4.12e-14
#>  4 1.42 -0.249 -4.31e-14
#>  5 1.42 -0.25  -3.54e-14
#>  6 1.42 -0.25  -3.39e-14
#>  7 1.42 -0.249 -4.12e-14
#>  8 1.42 -0.25  -3.54e-14
#>  9 1.42 -0.248 -4.37e-14
#> 10 1.42 -0.25  -3.96e-14
#> # … 140 more samples
#> # Use print(x, n = ...) to see more samples
#> # Attributes: method, eig, prop, kernel, epsilon, alpha, t, n_neighbors,
#> #   components, membership
    str(ord)
#>  'ecodive_ord' num [1:150, 1:3] 1.42 1.42 1.42 1.42 1.42 ...
#>  - attr(*, "dimnames")=List of 2
#>   ..$ : NULL
#>   ..$ : chr [1:3] "DC1" "DC2" "DC3"
#>  - attr(*, "method")= chr "diffusion_map"
#>  - attr(*, "eig")= num [1:3] 1 1 1
#>  - attr(*, "prop")= num [1:3] NA NA NA
#>  - attr(*, "kernel")= chr "gaussian"
#>  - attr(*, "epsilon")= num 6.1e-05
#>  - attr(*, "alpha")= num 0.5
#>  - attr(*, "t")= num 1
#>  - attr(*, "n_neighbors")= int 10
#>  - attr(*, "components")= int 2
#>  - attr(*, "membership")= int [1:150] 1 1 1 1 1 1 1 1 1 1 ...
#>  - attr(*, "display")=List of 1
#>   ..$ title: chr "Diffusion Map of Bray-Curtis Dissimilarity"
```
