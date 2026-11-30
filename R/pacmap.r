# Copyright 2020 Yingfan Wang, Haiyang Huang, Cynthia Rudin, Yaron Shaposhnik
# Changes Copyright 2026 ecodive authors
#
# pacmap() follows the Python package pacmap 0.9.1 (pacmap/pacmap.py:
# PaCMAP.decide_num_pairs(), generate_pair() and pacmap()), modified for
# ecodive as described in src/pacmap.c and in "Differences from PaCMAP"
# below. pacmap is covered by this license:
#
#   Licensed under the Apache License, Version 2.0 (the "License");
#   you may not use this file except in compliance with the License.
#   You may obtain a copy of the License at
#
#       http://www.apache.org/licenses/LICENSE-2.0
#
#   Unless required by applicable law or agreed to in writing, software
#   distributed under the License is distributed on an "AS IS" BASIS,
#   WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or
#   implied. See the License for the specific language governing
#   permissions and limitations under the License.



#' Pairwise Controlled Manifold Approximation (PaCMAP)
#'
#' Ordinates samples from their distances, for plotting beta diversity, by
#' placing near neighbours in `dm` near each other on the plot while keeping
#' clusters that are far apart in `dm` apart. A parallel C port of the
#' `PaCMAP` Python package (Wang et al. 2021) that works from `dm` directly.
#'
#' @inheritParams documentation
#'
#' @param dm  A `dist` object, such as from [beta_div()] or [bray()], or a
#'        symmetric numeric matrix of distances. Must not contain `NA`s.
#'
#' @param n_axes   The number of dimensions. Default: `2`
#'
#' @param n_neighbors   How many nearest neighbours of each sample (not
#'        counting the sample itself) to pull close. Reduced for small
#'        numbers of samples; see "Pairs" below. Default: `10`
#'
#' @param mn_ratio   How many mid-near pairs to sample per sample, as a
#'        multiple of `n_neighbors`. Mid-near pairs hold together samples
#'        that are moderately close, keeping the global structure.
#'        Default: `0.5`
#'
#' @param fp_ratio   How many further pairs to sample per sample, as a
#'        multiple of `n_neighbors`. Further pairs push apart samples that
#'        are not neighbours. Default: `2`
#'
#' @param n_iters   The number of iterations: a single number, the total, run
#'        as phases of 100, 100, and the rest (so shorter runs stop part way
#'        through the schedule), or three numbers, the lengths of the three
#'        phases, as PaCMAP's `num_iters`. Default: `450` (phases of 100,
#'        100 and 250).
#'
#' @param init   The starting coordinates: `"pcoa"` (the default),
#'        `"random"`, or a numeric matrix with one row per sample and
#'        `n_axes` columns. See "Starting coordinates" below.
#'
#' @param learning_rate   The learning rate (step size) of the Adam
#'        optimizer. Default: `1`
#'
#' @param seed   An integer seed for the random parts of the method: the
#'        mid-near and further pairs, and random starting coordinates. The
#'        same seed gives the same result. Default: `0`
#'
#' @return A numeric matrix with one row per sample and one column per
#'   dimension, named `"PaCMAP1"`, `"PaCMAP2"`, etc., as described in
#'   "Ordination result" below. `method` is `"pacmap"`; `eig` and `prop` are
#'   `NA`, as PaCMAP has no eigenvalues. Then come:
#'
#'   * `init`: How the starting coordinates were chosen: `"pcoa"`,
#'     `"random"`, or `"matrix"` (given in `init`); `"none"` for fewer than
#'     2 samples, which are placed at 0.
#'   * `n_iters`: The number of iterations run.
#'   * `n_neighbors`, `n_mid_near`, `n_further`: The numbers of neighbour,
#'     mid-near and further pairs used per sample.
#'   * `mn_ratio`, `fp_ratio`: The ratios given.
#'
#' @details
#'
#' **Method**
#'
#' PaCMAP (Wang et al. 2021) attracts and repels three kinds of pairs of
#' samples, with weights that change over the course of the fit.
#'
#' 1. **Neighbour pairs.** The `n_neighbors + 50` nearest neighbours of each
#'    sample \eqn{i} are found exactly from `dm` (ties go to the sample that
#'    comes first). Each distance \eqn{d_{ij}} is scaled to
#'    \eqn{d_{ij}^2 / (\sigma_i \sigma_j)}, where \eqn{\sigma_i} is the mean
#'    distance from \eqn{i} to its 4th, 5th and 6th neighbours, and the
#'    `n_neighbors` neighbours with the smallest scaled distances are paired
#'    with \eqn{i}.
#' 2. **Mid-near pairs.** For each of sample \eqn{i}'s mid-near pairs, 6
#'    other samples are drawn at random, and the second closest of them to
#'    \eqn{i} is paired with it.
#' 3. **Further pairs.** Samples drawn at random, other than \eqn{i}'s
#'    neighbour pairs, are paired with \eqn{i}.
#' 4. **Layout.** With \eqn{\tilde d_{ij} = 1 + \|y_i - y_j\|^2} on the plot,
#'    the loss is the sum of \eqn{w_{NB} \tilde d_{ij} / (10 + \tilde d_{ij})}
#'    over neighbour pairs, \eqn{w_{MN} \tilde d_{ij} / (10000 + \tilde
#'    d_{ij})} over mid-near pairs, and \eqn{w_{FP} / (1 + \tilde d_{ij})}
#'    over further pairs. In the first phase, \eqn{w_{MN}} falls linearly
#'    from 1000 towards 3, with \eqn{w_{NB} = 2}, \eqn{w_{FP} = 1}; in the
#'    second, \eqn{w_{NB} = w_{MN} = 3}, \eqn{w_{FP} = 1}; in the third,
#'    \eqn{w_{NB} = w_{FP} = 1} and mid-near pairs are dropped. Each
#'    iteration computes every sample's gradient, then moves all of them by
#'    the Adam optimizer (\eqn{\beta_1 = 0.9}, \eqn{\beta_2 = 0.999},
#'    \eqn{\epsilon = 10^{-7}}). Finally, the coordinates are centered, and
#'    each axis is flipped so that its largest absolute coordinate is
#'    positive.
#'
#'
#' **Pairs**
#'
#' As in PaCMAP, `round(n_neighbors * mn_ratio)` mid-near and
#' `round(n_neighbors * fp_ratio)` further pairs are used per sample (rounding
#' halves to even). With \eqn{n} samples, `n_neighbors` is reduced to at most
#' \eqn{n - 1}, the further pairs to at most \eqn{n - 1 -} `n_neighbors`, and
#' the mid-near pairs to at most \eqn{n - 1}; if all three together still
#' come to \eqn{n} or more, they are set to \eqn{\lfloor r \rfloor},
#' \eqn{\lfloor r \cdot} `mn_ratio` \eqn{\rfloor} and \eqn{\lfloor r \cdot}
#' `fp_ratio` \eqn{\rfloor}, with \eqn{r = n / (1 + } `mn_ratio` \eqn{+}
#' `fp_ratio`\eqn{)}. If that leaves no neighbour or no further pairs, it is
#' an error, as in PaCMAP: with the defaults, PaCMAP needs at least 4
#' samples. Then, because each mid-near pair needs 6 new candidates, there
#' are at most \eqn{n - 6} mid-near pairs.
#'
#'
#' **Starting coordinates**
#'
#' * `"pcoa"`: The first `n_axes` axes of [pcoa()], times 0.01. For
#'   Euclidean distances between samples with more than 100 features, this
#'   is PaCMAP's default start (0.01 times the PCA scores). If `dm` has
#'   fewer than `n_axes` axes with positive eigenvalues, the `"random"` start
#'   is used instead.
#' * `"random"`: Normal coordinates with standard deviation 0.0001, as in
#'   PaCMAP.
#' * A matrix: Used as is. (PaCMAP standardizes a given matrix's columns
#'   and multiplies them by 0.0001; do that first to match it.)
#'
#' **A faster start from [pca()].** The PCoA start reads all the distances
#' at every step of its eigensolver, and can take about half of the run time
#' for thousands of samples. When `dm` holds Euclidean distances between the
#' rows of a table you have at hand (such as [euclidean()] of counts, or
#' Hellinger distances, the Euclidean distances after `norm = "hellinger"`),
#' a PCA of that table gives the same start (the same axes, up to their
#' signs, which don't change `pacmap()`'s result), and is far faster when
#' there are fewer features than samples: pass `init = 0.01 * pca(counts,
#' norm = ..., n_axes = 2)`, with the `norm` that gave `dm` (see the
#' examples). For other distances, such as Bray-Curtis, a PCA of suitably
#' transformed counts (e.g. `norm = "hellinger"`) is a different start, but
#' gave layouts of the same quality in our tests.
#'
#'
#' **Differences from PaCMAP**
#'
#' * PaCMAP takes a feature table, and finds approximate neighbours (with
#'   FAISS, Annoy or Voyager) under a Euclidean, Manhattan, angular or
#'   Hamming distance; it does not accept precomputed distances. `pacmap()`
#'   takes any distances, finds the neighbours exactly, and compares
#'   mid-near candidates by `dm`. PaCMAP also replaces a table with more than
#'   100 features by its first 100 principal components before finding
#'   neighbours; with `dm`, nothing is approximated.
#' * PaCMAP computes in single precision; `pacmap()` in double precision.
#' * The random numbers come from `seed` (PCG streams), not from numba's
#'   generator, so `set.seed()` has no effect, and R's random number stream
#'   is left untouched. Each sample's mid-near and further pairs are drawn
#'   from its own two streams, so they don't depend on the number of
#'   threads. PaCMAP with `random_state` reseeds its generator with
#'   `random_state + i * n_MN + j` for sample \eqn{i}'s \eqn{j}th mid-near
#'   pair and `random_state + i` for its further pairs, so its streams
#'   overlap between samples. Given the same random draws, `pacmap()` picks
#'   the same pairs as PaCMAP, and given the same pairs and start, it gives
#'   the same layout as PaCMAP's code run in double precision.
#' * PaCMAP hangs when a sample needs more mid-near pairs than there are
#'   samples to draw 6 candidates from; `pacmap()` uses at most \eqn{n - 6}.
#' * \eqn{\sigma_i} is the mean distance to the 4th to 6th neighbours, or,
#'   with fewer than 4 neighbours, to all of them (PaCMAP's would be `NaN`).
#'   Ties in scaled distance go to the closer neighbour.
#' * `n_iters` counts all iterations: PaCMAP's single-number `num_iters`
#'   counts only the third phase.
#' * A given matrix of starting coordinates is used as is (see above), and
#'   the result is centered and its axes' signs fixed.
#'
#'
#' **Speed and memory**
#'
#' `pacmap()` reads the packed triangle of `dm` directly, keeping only the
#' `n_neighbors + 50` closest of each sample. Beyond `dm` itself, memory use
#' is proportional to \eqn{n} times the number of pairs per sample. `cpus`
#' threads find the neighbours, sample the pairs, and compute each
#' iteration's gradients.
#'
#'
#' **Reproducibility**
#'
#' Results are identical from run to run and for any number of `cpus`.
#'
#' @references
#' Wang, Y., Huang, H., Rudin, C., & Shaposhnik, Y. (2021). Understanding how
#' dimension reduction tools work: An empirical approach to deciphering
#' t-SNE, UMAP, TriMap, and PaCMAP for data visualization. *Journal of
#' Machine Learning Research*, 22(201), 1-73.
#' \url{https://jmlr.org/papers/v22/20-1061.html}
#'
#' Wang, Y., Huang, H., Rudin, C., & Shaposhnik, Y. PaCMAP: Pairwise
#' Controlled Manifold Approximation Projection. Python package, version
#' 0.9.1 (Apache License 2.0), the basis of this port.
#' \url{https://github.com/YingfanWang/PaCMAP}
#'
#' @inheritSection ordination_section Ordination result
#'
#' @seealso [umap()], [tsne()], [pcoa()], [dist_ord()], [beta_div()]
#'
#' @export
#' @examples
#'     dm  <- bray(iris[, 1:4])
#'     ord <- pacmap(dm)
#'     plot(ord, 'Species', iris)
#'     ord
#'
#'     # The same start from a PCA of the table, for Euclidean distances.
#'     x   <- iris[, 1:4]
#'     ord <- pacmap(euclidean(x), init = 0.01 * pca(x, n_axes = 2))
#'
pacmap <- function (
    dm, n_axes = 2L, n_neighbors = 10L, mn_ratio = 0.5, fp_ratio = 2,
    n_iters = 450L, init = 'pcoa', learning_rate = 1, seed = 0L,
    cpus = n_cpus() ) {

  validate_cpus()
  validate_seed()

  k           <- ord_k(n_axes)
  n_neighbors <- ord_arg(n_neighbors, '`n_neighbors` must be a whole number of at least 1.', whole = TRUE, lo = 1)
  mn_ratio    <- ord_arg(mn_ratio, '`mn_ratio` must be a number of at least 0.')
  fp_ratio    <- ord_arg(fp_ratio, '`fp_ratio` must be a number greater than 0.', lo = .Machine$double.xmin)
  learning_rate <- ord_arg(learning_rate, '`learning_rate` must be a number greater than 0.', lo = .Machine$double.xmin)

  phases <- pacmap_phases(n_iters)

  ia       <- ord_init_arg(init, c('pcoa', 'random'))
  init     <- ia$init
  init_mtx <- ia$mtx


  dv     <- dist_vector(dm)
  dm     <- dv$dm
  n      <- dv$n
  labels <- dv$labels

  # A constant column would stay constant: its gradients are all zero.
  if (!is.null(init_mtx)) {
    init_mtx <- ord_init_matrix(init_mtx, n, k)
    if (n >= 2 && any(apply(init_mtx, 2L, function (v) all(v == v[[1]]))))
      stop('`init` must not have a column whose values are all the same.', call. = FALSE)
  }

  if (as.double(n) * k > .Machine$integer.max)
    stop('`n_axes` is too large: ', n, ' samples times `n_axes` dimensions must be ',
         'at most ', .Machine$integer.max, '.', call. = FALSE)

  counts <- if (n >= 2) pacmap_counts(n, n_neighbors, mn_ratio, fp_ratio) else c(0L, 0L, 0L)

  result <- function (x, init) {
    x <- unname(x)
    if (!all(is.finite(x)))
      stop(
        'PaCMAP diverged: coordinates became infinite or NaN. ',
        'Try a smaller `learning_rate`.', call. = FALSE )
    if (n > 0) x <- ord_flip(scale(x, center = TRUE, scale = FALSE))
    ord_result(
      matrix(x, n, k), 'pacmap', labels, prefix = 'PaCMAP', from = dv$title,
      init        = init,
      n_iters     = phases[[4]],
      n_neighbors = counts[[1]],
      n_mid_near  = counts[[2]],
      n_further   = counts[[3]],
      mn_ratio    = mn_ratio,
      fp_ratio    = fp_ratio )
  }

  if (n < 2) {
    # One sample or none: nothing to arrange.
    x <- if (is.null(init_mtx)) matrix(0, n, k) else init_mtx
    return (result(x, if (init == 'matrix') init else 'none'))
  }

  # Pair indices are ints in C.
  if (as.double(n) * sum(counts) > .Machine$integer.max)  # nocov start: needs millions of samples
    stop('Too many pairs: ', n, ' samples times ', sum(counts), ' pairs per sample.', call. = FALSE)  # nocov end


  #--------------------------------------------------
  # Pairs.
  #--------------------------------------------------
  pairs <- pacmap_pairs(dm, n, counts, seed, NULL, cpus)


  #--------------------------------------------------
  # Starting coordinates.
  #--------------------------------------------------
  if (init == 'pcoa') {
    x <- pcoa_start(dm, n, k, cpus)
    if (is.null(x)) init <- 'random'
    else            x    <- 0.01 * x
  }
  else if (init == 'matrix') {
    x <- init_mtx
  }

  if (init == 'random')
    x <- matrix(1e-4 * .Call(C_rng_dist, n * k, 2L, 0, seed, 0), n, k)

  rm(dm)


  #--------------------------------------------------
  # Layout.
  #--------------------------------------------------
  x <- .Call(C_pacmap_layout, pairs, x, phases, learning_rate, cpus)

  result(x, init)
}



# `n_iters` as c(phase 1, phase 2, phase 3, total to run): a total runs
# the schedule (100, 100, rest) for that many iterations.
pacmap_phases <- function (n_iters) {

  msg <- '`n_iters` must be a whole number of at least 0, or three of them.'
  if (!is.numeric(n_iters) || !length(n_iters) %in% c(1L, 3L))
    stop(msg, call. = FALSE)
  n_iters <- vapply(n_iters, ord_arg, integer(1), msg = msg, whole = TRUE)

  if (length(n_iters) == 3) {
    total <- sum(as.double(n_iters))
    if (total > .Machine$integer.max) stop(msg, call. = FALSE)
    return (c(n_iters, as.integer(total)))
  }

  c(100L, 100L, max(n_iters - 200L, 0L), n_iters)
}



# PaCMAP.decide_num_pairs(): the numbers of neighbour, mid-near and
# further pairs per sample, for n >= 2 samples. Mid-near pairs are then
# capped at n - 6, so that each can draw 6 new candidates.
pacmap_counts <- function (n, n_neighbors, mn_ratio, fp_ratio) {

  # round() halves to even, as Python's round() does.
  n_mn <- round(n_neighbors * mn_ratio)
  n_fp <- round(n_neighbors * fp_ratio)

  n_nb <- min(n_neighbors, n - 1)
  n_fp <- min(n_fp, n - 1 - n_nb)
  n_mn <- min(n_mn, n - 1)

  if (n_nb + n_mn + n_fp >= n) {
    r    <- n / (1 + mn_ratio + fp_ratio)
    n_nb <- floor(r)
    n_mn <- floor(r * mn_ratio)
    n_fp <- floor(r * fp_ratio)
  }

  # After the rearrangement, n_nb + n_fp < n unless r * mn_ratio, rounded,
  # floors to 0 when it shouldn't: guard against that, where PaCMAP would
  # hang drawing further pairs.
  n_fp <- min(n_fp, n - 1 - n_nb)

  if (n_nb < 1 || n_fp < 1)
    stop(
      'Too few samples (', n, ') for PaCMAP: with these `n_neighbors`, ',
      '`mn_ratio` and `fp_ratio`, each sample would get no ',
      if (n_nb < 1) 'neighbour' else 'further', ' pairs.', call. = FALSE )

  n_mn <- max(min(n_mn, n - 6), 0)

  as.integer(c(n_nb, n_mn, n_fp))
}



# The pairs: list(nb, mn, fp) of 0-based partners, sample-major. `draws`,
# for the tests, is NULL (PCG draws from `seed`) or list(mn, fp) of n x L
# matrices of 0-based draws, one row per sample.
pacmap_pairs <- function (dm, n, counts, seed, draws, cpus) {

  extra <- as.integer(min(counts[[1]] + 50L, n - 1L))

  if (!is.null(draws))
    draws <- lapply(draws, function (m) as.integer(t(m)))

  .Call(
    C_pacmap_pairs, dm, n, c(counts[[1]], extra, counts[[2]], counts[[3]]),
    seed, draws, cpus )
}
