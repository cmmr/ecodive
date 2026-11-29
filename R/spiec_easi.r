# Copyright (c) 2026 ecodive authors
# Licensed under the MIT License: https://opensource.org/license/mit
#
# SPIEC-EASI (Kurtz et al. 2015): the pipeline and StARS written from the
# papers alone; the solvers are ported from scikit-learn (src/spiec_easi.c).
# See plans/spiec_easi.md.



#' SPIEC-EASI Networks
#'
#' Estimates which features are **conditionally** associated, given all the
#' others, with SPIEC-EASI (Kurtz et al. 2015): a sparse network whose
#' edges are the non-zero entries of the inverse covariance matrix of the
#' clr-transformed counts. `spiec_easi_mb()` finds each feature's
#' neighbours by a lasso regression on all the others (Meinshausen &
#' Bühlmann 2006), and `spiec_easi_glasso()` estimates the whole sparse
#' inverse covariance matrix at once (the graphical lasso, Friedman et al.
#' 2008). The amount of sparsity is chosen by StARS stability selection
#' (Liu et al. 2010).
#'
#' @inheritParams documentation
#'
#' @param counts  A numeric matrix of counts (samples \eqn{\times}
#'        features), or any of the objects listed under **Input Types**.
#'        The network is over the **features** (the columns when `margin =
#'        1`), and needs at least 3 features and 4 samples.
#'
#' @param pseudocount  Added to every count before the clr transform.
#'        Default `1`, as SPIEC-EASI adds "a unit pseudo count" (this is part
#'        of the method, so it is not ecodive's usual `NULL`). `NULL` adds
#'        half the smallest non-zero value when there are zeros, with a
#'        warning, as ecodive's other log-ratio functions do.
#'
#' @param rule  `spiec_easi_mb()` only. How to combine the two
#'        neighbourhood regressions into an edge: `'or'` (the default, as in
#'        SpiecEasi) links \eqn{i} and \eqn{j} when either selects the other;
#'        `'and'` when both do.
#'
#' @param n_lambdas  How many values of the penalty \eqn{\lambda} to try,
#'        log-spaced from \eqn{\lambda_{\max}} (the largest absolute
#'        correlation, at which the network is empty) down to
#'        `lambda_min_ratio` times it. Default `20L`.
#'
#' @param lambda_min_ratio  The smallest \eqn{\lambda} of the path, as a
#'        fraction of \eqn{\lambda_{\max}}. Default `1e-3`.
#'
#' @param lambda  A decreasing vector of penalties to use instead of the
#'        path that `n_lambdas` and `lambda_min_ratio` make. Default `NULL`.
#'
#' @param n_subsamples  How many subsamples StARS draws. Default `20L`.
#'
#' @param subsample_size  How many samples each subsample has, fewer than
#'        the whole. `NULL` (the default) takes \eqn{\lfloor 0.8 n
#'        \rfloor}{floor(0.8 n)} when \eqn{n \le 144} and \eqn{\lfloor 10
#'        \sqrt{n} \rfloor}{floor(10 sqrt(n))} above, as SpiecEasi does.
#'
#' @param max_instability  StARS's cap \eqn{\beta} on the instability: the
#'        selected network is the densest one along the path whose
#'        instability stays at or below this. Default `0.05`. See
#'        **StARS**.
#'
#' @param max_iters  The most iterations of the solver: of the graphical
#'        lasso's sweeps over the columns (each column's lasso may take as
#'        many, and at least 20), or of each regression's coordinate descent
#'        for `spiec_easi_mb()`. Default `100L`.
#'
#' @param tol  The solver's convergence tolerance. For
#'        `spiec_easi_glasso()`, on the graphical lasso's duality gap (each
#'        column's lasso stops at a hundredth of it, relative to the
#'        column's squared norm); for `spiec_easi_mb()`, on each
#'        regression's duality gap (the features are standardized). Default
#'        `1e-6` (scikit-learn's is `1e-4`; the smaller value follows
#'        SpiecEasi's estimates more closely, for little more time).
#'
#' @param seed  An integer seed for drawing the subsamples. The same `seed`
#'        gives the same results, for any number of `cpus`.
#'
#' @param clust  Whether and how to cluster the features (rows and columns)
#'        of the result, as for [vlr()] (see [beta_div()]'s `clust`). The
#'        weights are clustered as the dissimilarities \eqn{1 - w}.
#'
#' @return A `dist` object **over the features** (the packed lower
#'   triangle, as [sparcc()] returns), labelled with the feature names, of
#'   class `c("ecodive_dist", "dist")`. It holds the edge weights of the
#'   selected network, and 0 for pairs with no edge: for
#'   `spiec_easi_glasso()`, the partial correlations
#'   \eqn{-\Theta_{ij} / \sqrt{\Theta_{ii} \Theta_{jj}}} of the estimated
#'   inverse covariance \eqn{\Theta}; for `spiec_easi_mb()`, the mean of
#'   the two regression coefficients \eqn{(\beta_{ij} + \beta_{ji}) / 2},
#'   as SpiecEasi's `symBeta()` gives them (so an edge that only one of the
#'   two regressions selects has half of that one's coefficient). Besides
#'   `dist`'s `Size`, `Labels`, `Diag` and `Upper`, its attributes are:
#'
#'   * `method`: `"spiec_easi_mb"` or `"spiec_easi_glasso"`.
#'   * `n_samples`: the number of samples.
#'   * `lambda_selected`: the \eqn{\lambda} that StARS selected.
#'   * `max_instability`: the cap it was selected with.
#'   * `lambda`: the whole path of \eqn{\lambda}, decreasing.
#'   * `instability`: StARS's (monotonized) instability at each
#'     \eqn{\lambda} of the path, down to the first one above
#'     `max_instability`, and `NA` after it, where StARS stops (see
#'     **StARS**).
#'   * `stability`: each pair's edge frequency over the subsamples at the
#'     selected \eqn{\lambda}, **parallel to the triangle** (same length and
#'     order: `stability[k]` belongs to `x[k]`), from 0 to 1. Kurtz et al.
#'     use it to rank the edges.
#'   * `display`: the title for plots and printing, and the `clust` it was
#'     made with (see [ecodive_display]).
#'   * `order`: with `clust`, each feature's position in the input.
#'
#'   The weights are a **similarity** in a `dist` container whose zeros mean
#'   "no edge": [assoc_network()] makes a network of the non-zero entries
#'   by default, and [assoc_pairs()] lists them. `plot(x)` draws them as a
#'   heatmap, and `plot(x, type = "stability")` the StARS path (see
#'   [plot.ecodive_dist()]). They must not be given as `dm` to an
#'   ordination or test.
#'
#' @details
#' **Conditional dependence.** A correlation network links two features
#' whenever they vary together, also when they only both follow a third
#' one. In a Gaussian graphical model, features \eqn{i} and \eqn{j} are
#' independent **given all the others** exactly when entry \eqn{(i, j)} of
#' the inverse covariance matrix \eqn{\Theta = \Sigma^{-1}} is 0. SPIEC-EASI
#' estimates where those zeros are, which removes such indirect links.
#'
#' **The pipeline.** The counts are transformed to
#' \eqn{z = \mathrm{clr}(x + \text{pseudocount})} per sample. The clr
#' removes the samples' totals, and with many features its covariance is
#' close to that of the log absolute abundances (Kurtz et al. 2015). The
#' estimators work on the \eqn{D \times D} correlation matrix \eqn{S} of
#' \eqn{z} (each feature is standardized over the samples), and \eqn{\lambda_{\max} =
#' \max_{i \ne j} |S_{ij}|}.
#'
#' * `spiec_easi_mb()`, S-E(MB): for each feature \eqn{i}, the lasso
#'   \eqn{\min_\beta \frac{1}{2n} \|z_i - Z_{-i}\beta\|^2 + \lambda
#'   \|\beta\|_1} on the standardized \eqn{z}. Its non-zero coefficients
#'   are \eqn{i}'s neighbourhood, and `rule` combines the two
#'   neighbourhoods of each pair.
#' * `spiec_easi_glasso()`, S-E(glasso): \eqn{\min_{\Theta \succ 0}
#'   \mathrm{tr}(S\Theta) - \log\det\Theta + \lambda \|\Theta\|_1}, with the
#'   penalty on every entry, the diagonal included (as SpiecEasi, through
#'   huge, and Friedman et al. 2008).
#'
#' MB is the faster of the two, and was the more accurate in Kurtz et al.'s
#' simulations; the graphical lasso gives a positive definite estimate of
#' \eqn{\Theta}, and so partial correlations as weights. Each path is fitted
#' with warm starts, from the largest \eqn{\lambda} down.
#'
#' **StARS.** The penalty is chosen by stability (Liu et al. 2010): the
#' whole path is fitted again on each of `n_subsamples` subsamples of
#' `subsample_size` samples (drawn without replacement, with the clr
#' standardized on each subsample), and \eqn{\hat\theta_{ij}(\lambda)} is the
#' fraction of them in which \eqn{i} and \eqn{j} are linked. The
#' instability is \eqn{D(\lambda) = \sum_{i \ne j} 2\hat\theta_{ij}(1 -
#' \hat\theta_{ij}) / \binom{D}{2}} (the sum over both triangles, as
#' SpiecEasi's StARS computes it: twice Liu et al.'s average over pairs),
#' made monotone from the largest \eqn{\lambda} down, \eqn{\bar D(\lambda_k)
#' = \max_{l \le k} D(\lambda_l)}. The smallest \eqn{\lambda} with
#' \eqn{\bar D \le} `max_instability` is selected, and the network is the
#' fit to all the samples at that \eqn{\lambda}. If even the first
#' \eqn{\lambda} is above the cap, the first is taken, with a warning; if
#' the last is selected, a warning says that the path may be too short
#' (lower `lambda_min_ratio`).
#'
#' Since \eqn{\bar D} never decreases, no \eqn{\lambda} after the first one
#' above the cap can be selected: the subsamples are fitted one
#' \eqn{\lambda} at a time, all together, and StARS stops there. The
#' selection is the same as along the whole path, and the badly conditioned
#' end of the path, which takes most of the time (see **The end of the
#' path**), is usually never fitted.
#'
#' **Which to use.** In Kurtz et al.'s (2015) simulations S-E(MB) beat
#' SparCC and CCREPE in almost all benchmark scenarios, but a 2025 preprint
#' finds [sparcc()] more robust on realistic data.
#'
#' **Zero variance.** A feature whose clr values are all equal has no
#' correlations; it is kept in the result as an isolated feature (no edges),
#' with a warning. In a subsample, such a feature is isolated silently.
#'
#' **The end of the path.** The clr values of the \eqn{D} features sum to 0
#' in every sample, so their correlation matrix is singular: near
#' \eqn{\lambda = 0}, the problems are badly conditioned. The solvers may
#' then not converge within `max_iters` (a warning is given only for fits
#' at or above the selected \eqn{\lambda}, which are the ones that shape
#' the result), and MB's coefficients can exceed 1 in absolute value. The
#' graphical lasso can fail outright there, when its working covariance
#' stops being positive definite (scikit-learn raises an error in that
#' case): a subsample's path then stops at that \eqn{\lambda}, and StARS
#' chooses among the \eqn{\lambda} before the first failure in any
#' subsample, with a warning if it would have gone further. The selected
#' \eqn{\lambda} is usually far above that point.
#'
#' @section Cost:
#'   StARS fits the path down to the first \eqn{\lambda} above the cap on
#'   each of `n_subsamples` subsamples, and the full data once more down to
#'   the selected \eqn{\lambda}. At each \eqn{\lambda}, the subsamples are
#'   fitted in parallel on `cpus` threads. Each subsample keeps its fit (and
#'   its correlation matrix) between \eqn{\lambda}s: \eqn{2 D^2} doubles
#'   for \eqn{D} features (16 MB for 1,000), or \eqn{D^2} when the
#'   subsamples would need more than 2 GB together. Beyond that, each
#'   subsample's whole path is fitted on its own thread instead, with the
#'   same results, but more slowly. Each thread also needs about \eqn{3 D^2}
#'   doubles, and the threads are limited to 2 GB. The graphical lasso's
#'   cost per sweep grows as \eqn{D^3} in the worst case, MB's as \eqn{D^2}
#'   per regression; filter out rare features first for large tables.
#'
#' @section Differences from SpiecEasi:
#'   With the same settings, the \eqn{\lambda} path, the subsample
#'   frequencies given the same subsamples, and the selected network agree
#'   with `SpiecEasi::spiec.easi(method = "mb" / "glasso")`, and the weights
#'   agree to the solvers' tolerances. Otherwise:
#'
#'   * The subsamples are drawn with ecodive's own generator (PCG), one
#'     stream per subsample, so results are the same on every platform and
#'     for any number of `cpus`, but differ from SpiecEasi's, which uses R's
#'     random numbers. With few subsamples, StARS may then select a
#'     neighbouring \eqn{\lambda}.
#'   * The solvers are scikit-learn's coordinate descent (graphical lasso
#'     and lasso), with the diagonal penalized as in huge, where SpiecEasi
#'     calls huge's. They solve the same problems, to different tolerances.
#'     The graphical lasso's inner lasso stops at a hundredth of `tol`
#'     (scikit-learn stops both at the same tolerance, and can then fail to
#'     converge). With fewer samples than features, the lasso's solution
#'     is not unique at small \eqn{\lambda}, and MB's networks there can
#'     differ from huge's; the selected network is usually far above.
#'   * `spiec_easi_glasso()` returns partial correlations; SpiecEasi's
#'     `getOptiCov()` gives the inverse covariance itself.
#'   * StARS stops at the first \eqn{\lambda} above the cap, which gives
#'     the same selection as SpiecEasi's StARS (unlike its approximate
#'     `sel.criterion = "bstars"`), in a fraction of the time; the
#'     `instability` after it is `NA`.
#'   * The defaults are SpiecEasi's (`nlambda = 20`, `lambda.min.ratio =
#'     1e-3`, `rep.num = 20`, `thresh = 0.05`, `sym = "or"`, and pulsar's
#'     subsample size), with SpiecEasi's argument names in ecodive's
#'     style; but `tol`, and the graphical lasso's tighter inner tolerance,
#'     are ecodive's.
#'
#' @section Same names in other packages:
#'   None: SpiecEasi's function is `spiec.easi()`.
#'
#' @inheritSection documentation Input Types
#'
#' @references
#' Kurtz, Z. D., Müller, C. L., Miraldi, E. R., Littman, D. R., Blaser, M. J.,
#' & Bonneau, R. A. (2015). Sparse and compositionally robust inference of
#' microbial ecological networks. *PLoS Computational Biology*, 11,
#' e1004226. \doi{10.1371/journal.pcbi.1004226}
#'
#' Meinshausen, N., & Bühlmann, P. (2006). High-dimensional graphs and
#' variable selection with the Lasso. *Annals of Statistics*, 34,
#' 1436–1462. \doi{10.1214/009053606000000281}
#'
#' Friedman, J., Hastie, T., & Tibshirani, R. (2008). Sparse inverse
#' covariance estimation with the graphical lasso. *Biostatistics*, 9,
#' 432–441. \doi{10.1093/biostatistics/kxm045}
#'
#' Liu, H., Roeder, K., & Wasserman, L. (2010). Stability approach to
#' regularization selection (StARS) for high dimensional graphical models.
#' *Advances in Neural Information Processing Systems*, 23. arXiv:1006.3316
#'
#' Pedregosa, F., et al. (2011). Scikit-learn: machine learning in Python.
#' *Journal of Machine Learning Research*, 12, 2825–2830.
#'
#' @seealso [assoc_network()], the network of the selected edges;
#'   [assoc_pairs()]; [sparcc()], correlations rather than conditional
#'   dependence; [feature_assoc()]; [plot.ecodive_dist()].
#'
#' @export
#' @examples
#'     # 80 samples of 15 taxa: 2 depends on 1, and 4 on 3.
#'     set.seed(1)
#'     basis <- matrix(rnorm(80 * 15), 80, 15)
#'     basis[, 2] <- basis[, 1] + rnorm(80, sd = 0.5)
#'     basis[, 4] <- basis[, 3] - rnorm(80, sd = 0.5)
#'     counts <- matrix(
#'       rpois(1200, exp(basis + 4)), 80, 15,
#'       dimnames = list(NULL, paste0('OTU', 1:15)) )
#'
#'     net <- spiec_easi_mb(counts, cpus = 1)
#'     net
#'
#'     # The selected edges, with their stability over the subsamples
#'     assoc_pairs(net)
#'
#'     # The network
#'     assoc_network(net)
#'
#'     # The StARS path
#'     plot(net, type = 'stability')
#'
#'     net <- spiec_easi_glasso(counts, cpus = 1)
#'     plot(net)
#'
spiec_easi_mb <- function (
    counts, margin = 1L, pseudocount = 1, rule = 'or',
    n_lambdas = 20L, lambda_min_ratio = 1e-3, lambda = NULL,
    n_subsamples = 20L, subsample_size = NULL,
    max_instability = 0.05, max_iters = 100L, tol = 1e-6,
    clust = NULL, seed = 0L, cpus = n_cpus() ) {

  spiec_easi_run(environment(), 'spiec_easi_mb')
}


#' @rdname spiec_easi_mb
#' @export
spiec_easi_glasso <- function (
    counts, margin = 1L, pseudocount = 1,
    n_lambdas = 20L, lambda_min_ratio = 1e-3, lambda = NULL,
    n_subsamples = 20L, subsample_size = NULL,
    max_instability = 0.05, max_iters = 100L, tol = 1e-6,
    clust = NULL, seed = 0L, cpus = n_cpus() ) {

  spiec_easi_run(environment(), 'spiec_easi_glasso')
}



# spiec_easi_*() with the details the tests need. `estimator`: 'mb' or
# 'glasso'. `subsamples`: an m x B matrix of 1-based sample indices to use
# in place of the PCG draws. `pen_diag`: penalize the glasso's diagonal.
# With `details`, StARS and the full data's fit run along the whole path
# (not only down to the first lambda above the cap), and a list is
# returned: result, lambda, n_fit, frequencies (npairs x L),
# instability_raw, instability, selected, path (D x D x L: precision, or
# coefficients with column i = node i), cov (glasso), subsamples
# (1-based). `state_bytes`: the most memory for running StARS by rounds
# (0 runs each subsample's whole path; see src/spiec_easi.c).
spiec_easi_details <- function (
    counts, estimator = 'mb', margin = 1L, pseudocount = 1, rule = 'or',
    n_lambdas = 20L, lambda_min_ratio = 1e-3, lambda = NULL,
    n_subsamples = 20L, subsample_size = NULL,
    max_instability = 0.05, max_iters = 100L, tol = 1e-6,
    seed = 0L, cpus = n_cpus(), subsamples = NULL, pen_diag = TRUE,
    details = TRUE, state_bytes = 2^31 ) {

  clust <- NULL
  if (estimator != 'mb') rule <- 'or'
  spiec_easi_run(
    environment(), paste0('spiec_easi_', estimator),
    subsamples = subsamples, pen_diag = pen_diag, details = details,
    state_bytes = state_bytes )
}



# The StARS selection: the index of the smallest lambda (largest index) whose
# monotonized instability is at most `cap`; 1 when none is. `instability` is
# already monotonized.
stars_select <- function (instability, cap) {
  ok <- which(instability <= cap)
  if (length(ok) == 0L) return (1L)
  max(ok)
}


# Instability per lambda from edge counts (npairs x L) over B subsamples, on
# SpiecEasi's scale (both triangles over choose(D, 2): 4 mean theta (1 -
# theta) over the pairs), then monotonized. Computed as C's se_instability()
# does, from the exact sum of c (B - c), so that both get the same doubles.
stars_instability <- function (counts, B, D) {
  raw <- 4 * colSums(counts * (B - as.double(counts))) / (B * B * choose(D, 2))
  list(raw = raw, monotone = cummax(raw))
}



spiec_easi_run <- function (
    env, method, subsamples = NULL, pen_diag = TRUE, details = FALSE,
    state_bytes = 2^31 ) {

  mb <- method == 'spiec_easi_mb'
  if (mb) env$rule <- match.arg(env$rule, c('or', 'and'))
  rule_and <- mb && env$rule == 'and'

  validate_clust(env)
  validate_seed(env)
  info <- log_ratio_input('SPIEC-EASI', env = env, dense_out = FALSE)
  D    <- info$D
  n    <- info$n
  cpus <- env$cpus

  if (D < 3L)
    stop('`counts` must have at least 3 features for SPIEC-EASI.', call. = FALSE)
  if (n < 4L)
    stop('`counts` must have at least 4 samples for SPIEC-EASI.', call. = FALSE)

  count_arg <- function (arg, min) {
    v <- env[[arg]]
    if (!is.numeric(v) || length(v) != 1L || !is.finite(v) || v < min ||
        v %% 1 != 0 || v > .Machine$integer.max)
      stop('`', arg, '` must be a single integer of at least ', min, '.', call. = FALSE)
    as.integer(v)
  }
  num_arg <- function (arg, lo, hi, what) {
    v <- env[[arg]]
    if (!is.numeric(v) || length(v) != 1L || !is.finite(v) || !(v > lo) || !(v < hi))
      stop('`', arg, '` must be ', what, '.', call. = FALSE)
    as.double(v)
  }

  max_iters <- count_arg('max_iters', 1)
  tol       <- num_arg('tol', 0, Inf, 'a single positive number')
  cap       <- env$max_instability
  if (!is.numeric(cap) || length(cap) != 1L || !is.finite(cap) || cap <= 0 || cap > 1)
    stop('`max_instability` must be a single number above 0 and at most 1.', call. = FALSE)
  cap <- as.double(cap)

  lambda <- env$lambda
  if (is.null(lambda)) {
    n_lambdas <- count_arg('n_lambdas', 1)
    ratio     <- num_arg('lambda_min_ratio', 0, 1, 'a single number between 0 and 1')
  }
  else {
    if (!is.numeric(lambda) || length(lambda) < 1L || !all(is.finite(lambda)) ||
        any(lambda < 0) || any(diff(lambda) >= 0))
      stop('`lambda` must be NULL or a decreasing vector of non-negative numbers.', call. = FALSE)
    lambda    <- as.double(lambda)
    n_lambdas <- length(lambda)
    ratio     <- 0
  }

  if (is.null(subsamples)) {
    B <- count_arg('n_subsamples', 2)
    m <- env$subsample_size
    if (is.null(m)) {
      sr <- if (n > 144) 10 * sqrt(n) / n else 0.8
      m  <- floor(n * sr)
    }
    else {
      if (!is.numeric(m) || length(m) != 1L || !is.finite(m) || m %% 1 != 0 || m < 2)
        stop('`subsample_size` must be NULL or a single integer of at least 2.', call. = FALSE)
      if (m >= n)
        stop(
          '`subsample_size` must be smaller than the number of samples (', n, ').',
          call. = FALSE )
    }
    m <- as.integer(m)
    subs <- NULL
  }
  else {
    subs <- subsamples
    stopifnot(is.matrix(subs), nrow(subs) >= 2L, ncol(subs) >= 2L,
              all(subs >= 1 & subs <= n), all(subs %% 1 == 0))
    B    <- ncol(subs)
    m    <- nrow(subs)
    subs <- matrix(as.integer(subs) - 1L, m, B)
  }

  # Memory: each task keeps about 4 D^2 doubles and an m x D copy of the
  # data; at most 2 GB across the threads.
  per_task <- (4 * as.double(D)^2 + as.double(m) * D) * 8
  nt <- max(1L, min(as.integer(cpus), as.integer(floor(2^31 / per_task))))

  estimator <- if (mb) 1L else 0L

  Z <- .Call(C_spiec_easi_clr, env$counts, env$margin, env$pseudocount, cpus)

  st <- .Call(
    C_spiec_easi_stars, Z, lambda, n_lambdas, ratio, subs, B, m, env$seed,
    estimator, as.integer(rule_and), as.integer(pen_diag), max_iters, tol,
    cap, isTRUE(details), as.double(state_bytes), nt )

  if (st$fail == 1L) stop('Memory allocation failed.', call. = FALSE)      # nocov

  # StARS stops at the first lambda whose instability is above the cap
  # (no smaller one can be selected), or before the first lambda whose fit
  # failed on a subsample (the graphical lasso, near the unpenalized end:
  # see spiec_easi_fail()); `n_fit` lambdas were fitted on every subsample.
  lambda <- st$lambda
  L      <- length(lambda)
  n_fit  <- st$n_fit
  if (n_fit == 0L) spiec_easi_fail(lambda[1])
  inst   <- stars_instability(st$counts, B, D)
  if (n_fit < L) {
    inst$raw[-seq_len(n_fit)]      <- NA_real_
    inst$monotone[-seq_len(n_fit)] <- NA_real_
  }
  k <- stars_select(inst$monotone[seq_len(n_fit)], cap)

  fit <- .Call(
    C_spiec_easi_fit, Z, if (details) lambda else lambda[seq_len(k)],
    estimator, as.integer(rule_and), as.integer(pen_diag), max_iters, tol,
    isTRUE(details) )

  if (details) {
    # The weights at the selected lambda: refit down to it.
    fit_k <- .Call(
      C_spiec_easi_fit, Z, lambda[seq_len(k)], estimator, as.integer(rule_and),
      as.integer(pen_diag), max_iters, tol, FALSE )
    if (fit_k$n_fit < k) spiec_easi_fail(lambda[fit_k$n_fit + 1L])  # nocov: defensive, all subsamples fit
    weights <- fit_k$weights
  }
  else {
    if (fit$n_fit < k) spiec_easi_fail(lambda[fit$n_fit + 1L])  # nocov: defensive, all subsamples fit
    weights <- fit$weights
  }

  r <- weights
  attributes(r) <- list(
    Size   = D,
    Labels = info$features,
    Diag   = FALSE,
    Upper  = FALSE,
    class  = c('ecodive_dist', 'dist') )
  attr(r, 'method')          <- method
  attr(r, 'n_samples')       <- n
  attr(r, 'lambda_selected') <- lambda[k]
  attr(r, 'max_instability') <- cap
  attr(r, 'lambda')          <- lambda
  attr(r, 'instability')     <- inst$monotone
  attr(r, 'stability')       <- st$counts[, k] / B
  r <- set_display(r, title = FEATURE_ASSOCS$name[match(method, FEATURE_ASSOCS$id)])


  #--------------------------------------------------------
  # Warnings.
  #--------------------------------------------------------
  if (any(fit$constant)) {
    nm <- if (is.null(info$features)) which(fit$constant) else info$features[fit$constant]
    warning(sprintf(
      '%d feature%s with zero variance after the clr (%s) %s no edges.',
      sum(fit$constant), if (sum(fit$constant) > 1) 's' else '',
      paste(utils::head(nm, 5), collapse = ', '),
      if (sum(fit$constant) > 1) 'have' else 'has' ), call. = FALSE )
  }

  if (inst$monotone[1] > cap)
    warning(sprintf(
      paste0(
        'The instability is above `max_instability` (%g) at every lambda; ',
        'the largest lambda (%g) was selected.' ), cap, lambda[1]), call. = FALSE )
  else if (st$stop == 2L && k == n_fit)
    warning(sprintf(
      paste0(
        'The graphical lasso failed at lambda = %g and below (the correlation ',
        'matrix is too ill-conditioned there), so StARS selected the last ',
        'lambda before it; a smaller one might have been stable. Try ',
        'spiec_easi_mb().' ), lambda[n_fit + 1L]), call. = FALSE )
  else if (st$stop == 0L && k == L && L > 1L)
    warning(
      'StARS selected the smallest lambda of the path: the path may be too ',
      'short (lower `lambda_min_ratio`).', call. = FALSE )

  # Fits below the selected lambda don't change the result: the clr's
  # collinearity makes the near-unpenalized end of the path slow to converge.
  n_nc <- sum(st$nonconv[seq_len(k)]) + sum(fit$nonconv[seq_len(k)])
  if (n_nc > 0L)
    warning(sprintf(
      paste0(
        'The solver did not converge within `max_iters` (%d) in %d of the ',
        'fits at or above the selected lambda; raise `max_iters` or `tol`.' ),
      max_iters, n_nc), call. = FALSE )

  n_big <- sum(abs(r) > 1)
  if (n_big > 0L)
    warning(sprintf(
      '%d of the %d edge weights are beyond -1 or 1 (%s).', n_big, sum(r != 0),
      if (mb) 'regression coefficients of strongly collinear features'
      else 'the graphical lasso did not reach a positive definite estimate' ), # nocov (glasso_fit() in src/spiec_easi.c stops on a non-PD estimate)
      call. = FALSE )

  r <- dist_clust(r, env$clust, cpus)

  if (!isTRUE(details)) return (r)

  path <- fit$path
  dn   <- list(info$features, info$features, NULL)
  if (!is.null(info$features)) dimnames(path) <- dn
  cov  <- if (!mb) fit$cov
  if (!is.null(cov) && !is.null(info$features)) dimnames(cov) <- dn

  list(
    result          = r,
    lambda          = lambda,
    n_fit           = n_fit,
    frequencies     = st$counts / B,
    instability_raw = inst$raw,
    instability     = inst$monotone,
    selected        = k,
    path            = path,
    cov             = cov,
    subsamples      = st$subsamples + 1L )
}


# The graphical lasso fails when its working covariance stops being positive
# definite: near lambda = 0 when the correlation matrix is singular (more
# features than samples), or at lambda = 0 itself.
spiec_easi_fail <- function (lambda) {
  stop(sprintf(
    paste0(
      'The graphical lasso failed at lambda = %g: the correlation matrix is ',
      'too ill-conditioned there. Use a larger `lambda_min_ratio` or `lambda`, ',
      'or spiec_easi_mb().' ), lambda), call. = FALSE )
}



#------------------------------------------------------------------------------
# plot(type = 'stability')
#------------------------------------------------------------------------------

# The StARS path of a spiec_easi_*() result: instability against lambda,
# with the cap and the selected lambda.
spiec_easi_plot_stability <- function (x, args) {

  lam  <- attr(x, 'lambda',          exact = TRUE)
  inst <- attr(x, 'instability',     exact = TRUE)
  sel  <- attr(x, 'lambda_selected', exact = TRUE)
  cap  <- attr(x, 'max_instability', exact = TRUE)
  if (is.null(lam) || is.null(inst) || is.null(sel) || is.null(cap))
    stop(
      '`type = "stability"` needs the StARS path of a spiec_easi_mb() or ',
      'spiec_easi_glasso() result.', call. = FALSE )
  if (any(lam <= 0))
    stop('`type = "stability"` needs positive lambdas (a log scale).', call. = FALSE)

  main <- display_title(x)
  if (is.null(main)) main <- 'SPIEC-EASI'
  ll <- log(lam)

  plot_do(
    graphics::plot.default, c(list(ll, inst), args),
    list(type = 'b', pch = 20, col = PLOT_MUTED, las = 1, main = main,
         sub = sprintf('lambda = %s selected', format(sel, digits = 3)),
         xlab = 'log(lambda)', ylab = 'Instability',
         ylim = range(c(0, inst, cap), na.rm = TRUE),
         xlim = if (length(ll) > 1L) rev(range(ll)) else ll + c(0.5, -0.5)) )
  graphics::abline(h = cap, lty = 2, col = 'grey40')
  graphics::abline(v = log(sel), lty = 2, col = PLOT_HIGHLIGHT)
  graphics::points(log(sel), inst[match(sel, lam)], pch = 19, col = PLOT_HIGHLIGHT)
}
