# Copyright (c) 2026 ecodive authors
# Licensed under the MIT License: https://opensource.org/license/mit
#
# The computations behind diffusion_map() are in src/diffusion_map.c, a C
# port of parts of pydiffmap 0.2.0.1 (MIT) and scanpy 1.13.0 (BSD-3), whose
# license texts it carries (and inst/COPYRIGHTS). This file is ecodive's own.



#' Diffusion Map
#'
#' Ordinates samples from their distances, for plotting beta diversity, by
#' a random walk among each sample's nearest neighbours: samples that the
#' walk links by many short paths end up close together. Suits continuous
#' gradients and trajectories, such as time series and successions, which
#' [pcoa()] bends into arches. A parallel C port of the diffusion maps of
#' pydiffmap (`kernel = "gaussian"`) and scanpy's `tl.diffmap()`
#' (`kernel = "adaptive"` or `"umap"`).
#'
#' @inheritParams documentation
#'
#' @param dm  A `dist` object, such as from [beta_div()] or [bray()], or a
#'        symmetric numeric matrix of distances. Must not contain `NA`s or
#'        negative values.
#'
#' @param n_axes   The number of diffusion components to return, after the
#'        trivial first one. Default: `3`. Reduced to \eqn{n - 1} for
#'        \eqn{n} samples.
#'
#' @param n_neighbors   How many nearest neighbours of each sample (not
#'        counting the sample itself) the kernel links it to. Values larger
#'        than \eqn{n - 1} are reduced to \eqn{n - 1}. Default: `15`. (In
#'        pydiffmap's `k` and scanpy's `n_neighbors`, the sample counts
#'        among its own neighbours: give them `n_neighbors + 1`.)
#'
#' @param kernel   How to weight the links between neighbours: `"gaussian"`
#'        (the default; pydiffmap's), `"adaptive"` (scanpy's
#'        `method = "gauss"`, Haghverdi et al.'s), or `"umap"` (scanpy's
#'        default, UMAP's fuzzy graph). See "Kernels" below.
#'
#' @param epsilon   For `kernel = "gaussian"`, the bandwidth
#'        \eqn{\varepsilon} (in squared units of `dm`): a positive number,
#'        or `"bgh"` (the default) to choose it from the data, by Berry,
#'        Harlim & Giannakis's rule, as pydiffmap does. Not used by the
#'        other kernels.
#'
#' @param alpha   The density normalization \eqn{\alpha} of Coifman &
#'        Lafon, between 0 and 1: `0` is the classical normalized graph
#'        Laplacian, `0.5` (the default, as in pydiffmap) the Fokker-Planck
#'        diffusion, and `1` the Laplace-Beltrami operator, which removes
#'        the effect of how densely the samples cover each region (scanpy
#'        always uses 1).
#'
#' @param t   The diffusion time \eqn{t}: each component is scaled by its
#'        eigenvalue to the power `t`, so that larger `t` shrinks the
#'        finer-scale components. A number of at least 0; `0` returns the
#'        unscaled eigenvectors. Default: `1`.
#'
#' @return A numeric matrix with one row per sample and one column per
#'   diffusion component, named `"DC1"`, `"DC2"`, etc., as described in
#'   "Ordination result" below. Its attributes are:
#'
#'   * `method`: `"diffusion_map"`.
#'   * `eig`: The eigenvalue \eqn{\lambda} of each component: of the
#'     transition matrix \eqn{P}, in \eqn{(0, 1]}, largest first. The
#'     trivial eigenvalue 1 of the constant eigenvector is left out.
#'   * `prop`: `NA`: the eigenvalues don't partition a total variance.
#'   * `kernel`: `"gaussian"`, `"adaptive"`, or `"umap"`.
#'   * `epsilon`: The bandwidth \eqn{\varepsilon} used, given or chosen
#'     (`NA` for the other kernels).
#'   * `alpha`, `t`: As given.
#'   * `n_neighbors`: The number of neighbours used.
#'   * `components`: The number of connected components of the kernel's
#'     graph. `1` if it is connected (see below).
#'   * `membership`: Each sample's component, an integer vector named by
#'     sample. Components are numbered in order of their first sample.
#'
#' @details
#'
#' **Method**
#'
#' 1. **Neighbours.** Each sample's `n_neighbors` nearest other samples,
#'    from `dm`. Ties are broken by sample order. Two samples are linked if
#'    either is among the other's neighbours.
#' 2. **Kernel.** Each link gets a weight \eqn{K_{ij}} from its distance
#'    \eqn{d_{ij}} (see "Kernels"); unlinked pairs get 0.
#' 3. **Density normalization.** With \eqn{q_i = \sum_j K_{ij}},
#'    \eqn{K^{(\alpha)}_{ij} = K_{ij} / (q_i q_j)^\alpha}.
#' 4. **Transition matrix.** \eqn{P = D^{-1} K^{(\alpha)}}, where \eqn{D}
#'    is the diagonal matrix of the row sums \eqn{d_i} of
#'    \eqn{K^{(\alpha)}}: the probabilities of a random walk's steps. Its
#'    eigenvalues are those of the symmetric
#'    \eqn{T = D^{-1/2} K^{(\alpha)} D^{-1/2}}, and its right eigenvectors
#'    are \eqn{\psi = D^{-1/2} \phi} for \eqn{T}'s eigenvectors \eqn{\phi};
#'    those are what is computed.
#' 5. **Diffusion map.** \eqn{P}'s largest eigenvalue is 1, with a
#'    constant eigenvector, which is dropped. The next `n_axes`
#'    eigenvectors, each scaled so that
#'    \eqn{\sum_i \pi_i \psi_i^2 = 1}, where \eqn{\pi_i = d_i / \sum d} is
#'    the walk's stationary distribution, and multiplied by
#'    \eqn{\lambda^t}, are the coordinates (Coifman & Lafon 2006). The
#'    Euclidean distance between two samples' coordinates, over all the
#'    components, is then their diffusion distance at time \eqn{t}: how
#'    differently \eqn{t} steps of the walk spread from each.
#'    Components with eigenvalues that aren't positive are dropped with a
#'    warning.
#'
#'
#' **Kernels**
#'
#' * `"gaussian"`, pydiffmap's: \eqn{K_{ij} = \exp(-d_{ij}^2 /
#'   4\varepsilon)}, and \eqn{K_{ii} = 1}, since pydiffmap counts each
#'   sample among its own neighbours. With `epsilon = "bgh"`,
#'   \eqn{\varepsilon} is the power of 2, from \eqn{2^{-40}} to
#'   \eqn{2^{40}}, at which \eqn{\log \sum \exp(-d^2 / 4\varepsilon)}, over
#'   the squared distances from each sample to itself and its neighbours,
#'   grows fastest against \eqn{\log \varepsilon} (Berry, Harlim &
#'   Giannakis 2015; that rule assumes Euclidean distances, as pydiffmap
#'   warns, but works as a scale for others too).
#' * `"adaptive"`, scanpy's `method = "gauss"` (Haghverdi et al. 2016):
#'   each sample has its own width \eqn{\sigma_i}, where \eqn{\sigma_i^2}
#'   is the median of its squared distances to its neighbours, and
#'   \eqn{K_{ij} = \sqrt{2 \sigma_i \sigma_j / (\sigma_i^2 + \sigma_j^2)}
#'   \exp(-d_{ij}^2 / (\sigma_i^2 + \sigma_j^2))}, with
#'   \eqn{K_{ii} = 0}. Narrow in dense regions and wide in sparse ones.
#'   Stops with an error if two linked samples both have \eqn{\sigma = 0}
#'   (more than half their neighbours are duplicates).
#' * `"umap"`, scanpy's default: the fuzzy graph of [umap()] (uwot's, with
#'   the sample counted among its own `n_neighbors + 1` neighbours):
#'   \eqn{w_{ij} = \exp(-(d_{ij} - \rho_i) / \sigma_i)}, where \eqn{\rho_i}
#'   is the distance to the nearest neighbour and \eqn{\sigma_i} is chosen
#'   so that each sample's weights sum to \eqn{\log_2(}`n_neighbors + 1`\eqn{)},
#'   combined as \eqn{K_{ij} = w_{ij} + w_{ji} - w_{ij} w_{ji}}, with
#'   \eqn{K_{ii} = 0}.
#'
#' The three agree on the general shape of a gradient; their eigenvalues
#' and the scale of their components differ.
#'
#'
#' **Disconnected neighbour graphs**
#'
#' If the kernel's graph falls apart into \eqn{c > 1} connected components
#' (with clustered data, or a very small `epsilon`), no walk crosses
#' between them, and the eigenvalue 1 repeats \eqn{c} times. Its
#' eigenvectors other than the constant one are constant on each component,
#' and their choice is arbitrary; `diffusion_map()` returns the first
#' \eqn{c - 1} of an orthonormal basis built from the components in order
#' (by Gram-Schmidt on the indicators of components 2, 3, ..., after the
#' constant vector), with a warning. These components only separate the
#' clusters; the following ones show the structure within them. Raise
#' `n_neighbors` (or `epsilon`) to connect the graph.
#'
#'
#' **Speed and memory**
#'
#' Neighbours are found straight from `dm`, in parallel, in about
#' \eqn{n^2} time; an \eqn{n \times n} matrix is never made. The kernel
#' and transition matrix are sparse, with at most \eqn{2 n} `n_neighbors`
#' links (plus \eqn{n} for the Gaussian kernel's diagonal), taking about 20
#' bytes each, besides about 28 bytes per sample per neighbour while the
#' kernel is built. The eigenvectors come from block Lanczos iteration on
#' the sparse \eqn{T}, as in [pcoa()] (from a dense solver up to 64
#' samples), with a basis of up to 100 vectors of length \eqn{n} (fewer
#' above about 80,000 samples, so that each of its two blocks stays within
#' 64 MB). The leading eigenvalues of a diffusion map are often very close
#' together, which slows Lanczos down; it is run on a polynomial in
#' \eqn{T} that spreads them apart, for five cheap sparse products per
#' step, and their eigenvalues then come from \eqn{T} itself. Choosing
#' `epsilon` by `"bgh"` takes 81 passes over the neighbour distances,
#' divided among `cpus`.
#'
#'
#' **Differences from pydiffmap**
#'
#' With `kernel = "gaussian"` and `n_neighbors` one less than pydiffmap's
#' `k`, `diffusion_map()` builds the same kernel and transition matrix as
#' `pydiffmap.diffusion_map.DiffusionMap.from_sklearn(k, epsilon, alpha,
#' metric = "precomputed")` (its default `bandwidth_type = None`), and the
#' same eigenvalues and eigenvectors, up to rounding and sign, except:
#'
#' * **Scaling.** pydiffmap returns the eigenvalues of its generator
#'   \eqn{L = (P - I) / \varepsilon}, \eqn{(\lambda - 1) / \varepsilon},
#'   and coordinates scaled by \eqn{\sqrt{-1 / (\text{its eigenvalue})}}
#'   from unit-length eigenvectors. `diffusion_map()` returns \eqn{\lambda}
#'   and the Coifman-Lafon coordinates \eqn{\lambda^t \psi}.
#' * **Ties.** pydiffmap (scikit-learn's neighbour search) breaks ties among
#'   neighbours in an order that isn't specified; `diffusion_map()` prefers
#'   the earlier sample, and always counts the sample itself, even among
#'   duplicates.
#' * **Not offered:** variable bandwidths (`bandwidth_type`), weight and
#'   density functions, `bgh_generous`, the bandwidth normalization, and
#'   out-of-sample extension (`transform()` of new samples).
#'
#'
#' **Differences from scanpy**
#'
#' With `kernel = "adaptive"` or `"umap"`, `alpha = 1`, and `n_neighbors` one
#' less than scanpy's, `diffusion_map()` builds the same transition matrix as
#' `scanpy.tl.diffmap()` after `scanpy.pp.neighbors(method = "gauss")` or
#' `scanpy.pp.neighbors()` on the same exact neighbours, except:
#'
#' * **Components.** scanpy's `X_diffmap` holds \eqn{T}'s unit-length
#'   eigenvectors \eqn{\phi}, the trivial one first (`DC0`), unscaled.
#'   `diffusion_map()` drops the trivial one and returns
#'   \eqn{\lambda^t \psi}, with \eqn{\psi_i = \phi_i / \sqrt{\pi_i}}.
#' * **Precision.** scanpy rounds its eigenvalues and eigenvectors to
#'   single precision, and umap-learn computes the UMAP kernel in single
#'   precision; `diffusion_map()` uses double precision throughout. Its UMAP
#'   kernel is uwot's, which umap-learn's matches up to that rounding.
#' * **Neighbours.** scanpy finds approximate neighbours (by pynndescent)
#'   for large data; `diffusion_map()` always finds the exact ones.
#'
#'
#' **Coming from destiny**
#'
#' destiny's `DiffusionMap()` (a different name, so the two don't mask
#' each other) has its own kernel and conventions, so its components differ
#' from those of all three kernels here.
#'
#'
#' **Reproducibility**
#'
#' Given the same `dm` and arguments, results, including all attributes,
#' are bit-for-bit identical from run to run, in fresh R sessions, and for
#' any number of `cpus`. Each sample's neighbours, kernel row, and share of
#' each product with \eqn{T} are computed by one thread in a fixed order of
#' operations, and sums across samples run in sample order. The
#' eigenvectors are as reproducible as `pcoa()`'s. Each component's sign
#' is set as in `pcoa()`: its first coordinate within a relative
#' \eqn{10^{-8}} of the largest in absolute value is positive. No random
#' numbers are drawn from R. Results can differ in the last bits between
#' computers or compilers, and components whose eigenvalues are nearly
#' tied can mix, as in any eigendecomposition.
#'
#' @references
#' Coifman, R. R., & Lafon, S. (2006). Diffusion maps. *Applied and
#' Computational Harmonic Analysis*, 21(1), 5-30.
#' \doi{10.1016/j.acha.2006.04.006}
#'
#' Berry, T., Harlim, J., & Giannakis, D. (2015). Nonparametric forecasting
#' of low-dimensional dynamical systems. *Physical Review E*, 91, 032915.
#' \doi{10.1103/PhysRevE.91.032915}
#'
#' Haghverdi, L., Buettner, M., Wolf, F. A., Buettner, F., & Theis, F. J.
#' (2016). Diffusion pseudotime robustly reconstructs lineage branching.
#' *Nature Methods*, 13, 845-848. \doi{10.1038/nmeth.3971}
#'
#' Wolf, F. A., Angerer, P., & Theis, F. J. (2018). SCANPY: large-scale
#' single-cell gene expression data analysis. *Genome Biology*, 19, 15.
#' \doi{10.1186/s13059-017-1382-0}
#'
#' @inheritSection ordination_section Ordination result
#'
#' @seealso [isomap()], [umap()], [pcoa()], [dist_ord()]
#'
#' @export
#' @examples
#'     dm  <- bray(iris[, 1:4])
#'     ord <- diffusion_map(dm, n_neighbors = 10)
#'     plot(ord, 'Species', iris)
#'     ord
#'     str(ord)
#'
diffusion_map <- function (
    dm, n_axes = 3L, n_neighbors = 15L, kernel = 'gaussian', epsilon = 'bgh',
    alpha = 0.5, t = 1, cpus = n_cpus() ) {

  validate_cpus()
  k <- ord_k(n_axes)

  kernels <- c('gaussian', 'adaptive', 'umap')
  if (!is.character(kernel) || length(kernel) != 1 ||
      is.na(kernel <- pmatch(kernel, kernels)))
    stop('`kernel` must be "gaussian", "adaptive", or "umap".', call. = FALSE)
  kernel <- kernels[[kernel]]

  explicit    <- !missing(n_neighbors)
  requested   <- n_neighbors
  n_neighbors <- ord_arg(
    n_neighbors, '`n_neighbors` must be a whole number of at least 1.',
    whole = TRUE, lo = 1 )

  if (kernel == 'gaussian') {
    if (identical(epsilon, 'bgh')) {
      epsilon <- NA_real_
    } else {
      epsilon <- ord_arg(epsilon, '`epsilon` must be "bgh" or a positive number.')
      if (epsilon == 0)
        stop('`epsilon` must be "bgh" or a positive number.', call. = FALSE)
    }
  } else {
    if (!missing(epsilon))
      stop('`epsilon` is only used with kernel = "gaussian".', call. = FALSE)
    epsilon <- NA_real_
  }

  alpha <- ord_arg(alpha, '`alpha` must be a number from 0 to 1.', hi = 1)
  t     <- ord_arg(t,     '`t` must be a number of at least 0.')


  dv     <- dist_vector(dm)
  dm     <- dv$dm
  n      <- dv$n
  labels <- dv$labels

  k <- min(k, n - 1L)

  if (n_neighbors > n - 1L && n >= 2) {
    if (explicit)
      warning(sprintf(
        '`n_neighbors` = %s is more than the %d other samples; using %d.',
        format(requested), n - 1L, n - 1L ), call. = FALSE)
    n_neighbors <- n - 1L
  }

  if (n < 2) {

    # One sample or none: no axes.
    points     <- matrix(numeric(0), nrow = n, ncol = 0)
    eig        <- numeric(0)
    components <- n
    membership <- seq_len(n)
    n_neighbors <- 0L

  } else {

    graph <- if (kernel == 'umap') {
      .Call(C_umap_graph, dm, n, n_neighbors + 1L, c(1, 1, 1), cpus)
    } else {
      .Call(
        C_diffmap_kernel, dm, n, n_neighbors, if (kernel == 'gaussian') 1L else 2L,
        epsilon, cpus )
    }

    if (kernel == 'gaussian') epsilon <- graph$epsilon

    if (anyNA(graph$x))
      stop(
        'The adaptive kernel is undefined between linked samples whose ',
        'median distance to their neighbors is 0 (duplicates); increase ',
        '`n_neighbors`, or use kernel = "gaussian".', call. = FALSE )

    res <- .Call(C_diffmap_eigen, graph$p, graph$j, graph$x, alpha, k, cpus)
    rm(graph)

    if (!res$converged) # nocov start
      warning('Diffusion map eigenvectors did not converge; coordinates may be inexact.', call. = FALSE)
    # nocov end

    components <- res$components
    membership <- res$membership

    if (components > 1)
      warning(sprintf(paste(
        'The neighbor graph has %d connected components; the first %d',
        'diffusion components only separate them. Increase `%s` to avoid this.' ),
        components, min(components - 1L, k),
        if (kernel == 'gaussian') 'n_neighbors` or `epsilon' else 'n_neighbors' ),
      call. = FALSE )

    eig  <- res$values
    keep <- if (length(eig)) ord_keep(eig, k) else logical(0) # nocov (C_diffmap_eigen() returns at least 1 value for n >= 2)
    eig  <- eig[keep]

    points <- res$vectors[, keep, drop = FALSE]
    points <- ord_flip(sweep(points, 2L, eig ^ t, `*`))
  }

  names(membership) <- labels

  ord_result(
    points, 'diffusion_map', labels, prefix = 'DC', from = dv$title,
    eig         = eig,
    kernel      = kernel,
    epsilon     = epsilon,
    alpha       = alpha,
    t           = t,
    n_neighbors = n_neighbors,
    components  = components,
    membership  = membership )
}
