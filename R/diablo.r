# Copyright (c) 2026 ecodive authors
# Licensed under the MIT License: https://opensource.org/license/mit



#' DIABLO: Multi-Block Sparse PLS Discriminant Analysis
#'
#' Supervised integration of several tables measured on the same samples
#' (a microbiome, a metabolome, a host transcriptome, ...): for each table
#' ("block"), sparse components that both separate known groups and agree
#' with the other blocks' components, each built from a chosen number of
#' features. DIABLO (Singh et al. 2019) is a multi-block [splsda()]: sparse
#' generalized canonical correlation analysis (SGCCA; Tenenhaus et al. 2014)
#' with the groups' dummy matrix as one more block. Gives the same results
#' as `mixOmics::block.splsda()`, computed straight from sparse input
#' without forming any dense table.
#'
#' @inherit pseudocount_section
#'
#' @param counts  A named list of two or more tables (one is allowed) over
#'        the same samples: count tables of any type ecodive reads, or
#'        numeric matrices or data frames of other measurements (such as
#'        log intensities, which may be negative, with `norm = "none"`).
#'        When every table has sample names, the samples are matched by
#'        name (the first table's order is kept); otherwise they must be in
#'        the same order. Unnamed lists are named `"block1"`, `"block2"`,
#'        etc.
#'
#' @param groups  The group of each sample: a vector with one value per
#'        sample, or the name of a column of `data`. As for [plsda()].
#'
#' @param data  A data frame with a column named by `groups`, its rows
#'        matched to the samples by name (or in order).
#'
#' @param n_features  The number of features each block's components keep
#'        (`mixOmics`' `keepX`): a list with one element per block (matched
#'        by name, or in order), each one whole number for every component
#'        or one per component, or `NULL` for all of that block's features.
#'        A single vector applies to every block. Values above a block's
#'        number of features keep them all. Default: `NULL`, every feature.
#'
#' @param design  How strongly the blocks' components are linked to each
#'        other (each block's link to the groups is always 1): one number
#'        between 0 and 1 for every pair of blocks, `"full"` (1) or `"null"`
#'        (0), or a symmetric matrix with one row and column per block
#'        (matched by name when it has names). Default: `0.1` (Singh et al.
#'        2019's recommendation: mostly discrimination; see Details).
#'
#' @param margin,norm,pseudocount,scale  As for [plsda()]: one value for
#'        every block, or a list (or vector) with one per block. `scale`
#'        scales each block's features to unit variance.
#'
#' @param n_axes  The number of components of every block (`mixOmics`'
#'        `ncomp`). Default: `2`, or the length of `n_features`' vectors
#'        when they give one value per component. Reduced to \eqn{n - 1}
#'        for \eqn{n} samples, or to the smallest block's number of
#'        features; and, with a warning, to the number of components that
#'        the blocks can fit.
#'
#' @param max_iters  The most iterations to run for each component
#'        (`mixOmics`' `max.iter`, which allows one more). Default: `500`.
#'
#' @param tol   The iterations for a component stop once the largest squared
#'        change in any block's (unit-length) weights is below `tol`
#'        (`mixOmics`' `tol`). Default: `1e-6`.
#'
#' @param cpus  How many threads to use. Results are the same for any
#'        number.
#'
#' @return A list of class `ecodive_diablo`:
#'
#'   * `scores`: a named list with one ordination per block (see
#'     "Ordination result" below), columns `"DIABLO1"`, `"DIABLO2"`, etc.:
#'     the block's components (`mixOmics`' `variates`), so that
#'     `plot(res$scores$metabolome)` plots one block. Each has [splsda()]'s
#'     attributes: `method` (`"diablo"`), `eig`, `prop`, `trace`,
#'     `loadings`, `weights` (`mixOmics`' `loadings`), `y_loadings` (the
#'     block's regression of the groups' dummy matrix on its scores, for
#'     prediction), `groups`, `centroids`, `selected`, `center`, `scale`,
#'     `norm`, `pseudocount`; and `feature_cor` (the correlation of each
#'     selected feature with the block's components: `mixOmics::plotVar()`'s
#'     coordinates) and `group_means` (each selected feature's mean in each
#'     group, in the normalized table).
#'   * `design`: the design matrix used, with a row and column for the
#'     groups (`"Y"`).
#'   * `y_weights`, `y_scores`: the weights and components of the groups'
#'     dummy matrix (`mixOmics`' `loadings$Y`, `variates$Y`).
#'   * `block_weights`: a matrix with one row per block and one column per
#'     component: the correlation of each block's component with the
#'     groups' (`mixOmics`' `weights`). Their means over the components
#'     weight the blocks' votes in [predict()][predict.ecodive_diablo].
#'   * `correlation`: an array, blocks \eqn{\times} blocks \eqn{\times}
#'     components, of the correlations between the blocks' components.
#'   * `n_iters`: the iterations run for each component.
#'
#'   The list's attributes are `method` (`"diablo"`) and `display` (its
#'   title).
#'
#' @details
#'
#' **Method**
#'
#' Each block \eqn{X_q} (\eqn{q = 1 \dots Q}) is centred and, with `scale`,
#' scaled, and the groups' dummy matrix \eqn{Y} likewise (scaled unless
#' every block has `scale = FALSE`). Component \eqn{h} finds a unit weight
#' vector \eqn{a_j} for every block (\eqn{Y} included) that maximizes
#' \deqn{\sum_{j \ne k} c_{jk} \mathrm{cov}(X_j a_j, X_k a_k)}{sum_{j != k}
#' c_jk cov(X_j a_j, X_k a_k)}
#' with `n_features` non-zero weights in each \eqn{a_q}, \eqn{c_{jk}} being
#' the design (1 between each block and \eqn{Y}). It is found by SGCCA's
#' block relaxation with the Horst scheme (Tenenhaus et al. 2014): start
#' each \eqn{a_q} from the top singular vectors of \eqn{X_q^T Y}, then
#' update the blocks in turn, \eqn{a_j \leftarrow S(X_j^T z_j) /
#' |S(X_j^T z_j)|}{a_j <- S(X_j' z_j) / |S(X_j' z_j)|} with
#' \eqn{z_j = \sum_{k \ne j} c_{jk} X_k a_k}{z_j = sum_{k != j} c_jk X_k
#' a_k} and \eqn{S} [splsda()]'s soft-thresholding (no thresholding for
#' \eqn{Y}), until the largest squared change in a weight vector is below
#' `tol`. Each block is then deflated on its own component, and \eqn{Y} on
#' the average of the blocks' regression deflations (as
#' `mixOmics::block.splsda()`'s regression mode).
#'
#' **The design**
#'
#' The links between blocks trade discrimination against agreement:
#' `design = 0` fits each block's sparse PLS-DA separately (they share only
#' the groups), and `design = 1` makes the blocks' components as correlated
#' as they can be. Singh et al. (2019) found 0.1 a good compromise, with
#' clearly better prediction than 1 and much of its agreement.
#'
#' **Normalization per block**
#'
#' Give each block the normalization that suits it: `norm = list(microbiome
#' = "clr", metabolome = "none")`, for instance, with `pseudocount` as a
#' list too. Blocks that aren't counts (log intensities, already
#' transformed values) are used as they are with `norm = "none"`.
#'
#' **Validate the separation**
#'
#' Supervised components separate the groups whether or not the groups
#' differ, so judge the model by cross-validation: [diablo_tune()] chooses
#' `n_features` and `n_axes` and estimates how well the model classifies
#' new samples, and [predict()][predict.ecodive_diablo] classifies new
#' ones.
#'
#' **Matching mixOmics**
#'
#' `diablo()` gives the same components, weights, selected features,
#' explained variance (`prop_expl_var`) and block weights (`weights`) as
#' `mixOmics::block.splsda(X, Y, ncomp, keepX, design)` with the same
#' `scale`, `tol` and `max.iter` (and its default `init = "svd"`,
#' `scheme = "horst"`), fitted to the normalized tables, up to each
#' component's sign: the same iterations from the same start.
#'
#' Differences:
#' * `design` defaults to 0.1; `mixOmics` uses 1 when `design` is missing.
#' * Features tied at a block's `n_features`-th largest weight are all
#'   kept, as by `mixOmics` and [splsda()].
#' * The starting vectors' signs are aligned (each block's singular vector
#'   with \eqn{Y} pointing the same way as the first block's); `mixOmics`
#'   takes LAPACK's signs, which can start the iterations elsewhere (the
#'   same fit when they converge to the same point).
#' * Each component's signs are set by the first block (its largest
#'   score is positive), for every block and \eqn{Y} together.
#' * `mixOmics::block.splsda()`'s `near.zero.var`, missing values and the
#'   centroid and factorial schemes are not supported: tables must have no
#'   `NA`s.
#'
#' **Relation to other methods**
#'
#' With one block, `diablo()` is [splsda()] (at convergence). Unsupervised
#' methods for several tables give different answers: co-inertia analysis
#' finds the shared structure of exactly two tables with no groups, and
#' joint robust PCA gives all tables one set of sample scores. Use DIABLO
#' to discriminate known groups and select the features of each table that
#' do so together.
#'
#' **Component signs and reproducibility**
#'
#' Results are identical from run to run and for any number of `cpus`.
#'
#' @references
#' Singh, A., Shannon, C. P., Gautier, B., Rohart, F., Vacher, M., Tebbutt,
#' S. J., & Lê Cao, K.-A. (2019). DIABLO: an integrative approach for
#' identifying key molecular drivers from multi-omics assays.
#' *Bioinformatics*, 35, 3055–3062. \doi{10.1093/bioinformatics/bty1054}
#'
#' Tenenhaus, A., Philippe, C., Guillemot, V., Lê Cao, K.-A., Grill, J., &
#' Frouin, V. (2014). Variable selection for generalized canonical
#' correlation analysis. *Biostatistics*, 15, 569–583.
#' \doi{10.1093/biostatistics/kxu001}
#'
#' Tenenhaus, A., & Tenenhaus, M. (2011). Regularized generalized canonical
#' correlation analysis. *Psychometrika*, 76, 257–284.
#' \doi{10.1007/s11336-011-9206-8}
#'
#' Lê Cao, K.-A., Boitard, S., & Besse, P. (2011). Sparse PLS discriminant
#' analysis: biologically relevant feature selection and graphical displays
#' for multiclass problems. *BMC Bioinformatics*, 12, 253.
#' \doi{10.1186/1471-2105-12-253}
#'
#' Rohart, F., Gautier, B., Singh, A., & Lê Cao, K.-A. (2017). mixOmics: an
#' R package for 'omics feature selection and multiple data integration.
#' *PLoS Computational Biology*, 13(11), e1005752.
#' \doi{10.1371/journal.pcbi.1005752}
#'
#' @inheritSection ordination_section Ordination result
#' @inheritSection documentation Input Types
#'
#' @seealso [diablo_tune()], [predict.ecodive_diablo()],
#'   [plot.ecodive_diablo()], [splsda()], [plsda()]
#'
#' @export
#' @examples
#'     # Two blocks measured on the same 40 samples.
#'     set.seed(1)
#'     grp   <- rep(c('a', 'b'), each = 20)
#'     micro <- matrix(rpois(40 * 30, 5), 40, 30,
#'                     dimnames = list(paste0('s', 1:40), paste0('taxon', 1:30)))
#'     micro[grp == 'b', 1:3] <- micro[grp == 'b', 1:3] + 10
#'     metab <- matrix(rnorm(40 * 20), 40, 20,
#'                     dimnames = list(paste0('s', 1:40), paste0('m', 1:20)))
#'     metab[grp == 'b', 1:2] <- metab[grp == 'b', 1:2] + 2
#'
#'     res <- diablo(list(micro = micro, metab = metab), grp,
#'                   n_features = list(micro = 5, metab = 3),
#'                   norm = list(micro = 'clr', metab = 'none'),
#'                   pseudocount = list(micro = 1, metab = NULL))
#'     res
#'     res$scores$micro
#'     plot(res)
#'     plot(res, type = 'diablo')
diablo <- function (
    counts, groups, data = NULL, n_features = NULL, design = 0.1,
    margin = 1L, norm = 'none', pseudocount = NULL, scale = TRUE,
    n_axes = 2L, max_iters = 500L, tol = 1e-6, cpus = n_cpus() ) {

  if (missing(groups)) groups <- NULL
  validate_cpus()

  bl  <- diablo_blocks(counts, margin, norm, pseudocount, scale, cpus)
  Q   <- length(bl$blocks)
  bn  <- names(bl$blocks)
  n   <- bl$n
  p   <- vapply(bl$blocks, `[[`, integer(1), 'p')

  max_iters <- splsda_whole(max_iters, 'max_iters', 1)
  diablo_tol(tol)
  dsg <- diablo_design(design, bn)

  nf <- diablo_n_features(n_features, bn, p)
  if (missing(n_axes) && max(lengths(nf)) > 1) n_axes <- max(lengths(nf))
  k <- ord_k(n_axes)
  for (q in seq_len(Q)) if (length(nf[[q]]) != 1 && length(nf[[q]]) != k)
    stop(sprintf(
      '`n_features` has %d values for block "%s"; give one, or one per component (`n_axes` = %d).',
      length(nf[[q]]), bn[[q]], k ), call. = FALSE )

  grp <- splsda_groups(groups, data, n, bl$samples)
  lev <- levels(grp)
  ys  <- splsda_dummy(grp, bl$y_scale)

  k_max <- min(k, n - 1L, p)
  keep  <- matrix(0L, Q, k_max)
  for (q in seq_len(Q)) keep[q, ] <- as.integer(pmin(rep_len(nf[[q]], k), p[[q]]))[seq_len(k_max)]

  res <- .Call(
    C_diablo, lapply(bl$blocks, `[[`, 'counts'), bl$margins, bl$norms,
    bl$pseudocounts, bl$scales, ys$y, keep, dsg, max_iters, as.double(tol), cpus )

  kk <- length(res$n_iters)
  if (kk < k_max)
    warning(sprintf(
      paste(
        'only %d of the first %d components could be fitted:',
        'the rest of the blocks have no covariance with `groups`' ),
      kk, k_max ), call. = FALSE )

  if (!all(res$converged))
    warning(sprintf(
      'component%s %s did not converge in %d iterations (`max_iters`).',
      if (sum(!res$converged) > 1) 's' else '',
      paste(which(!res$converged), collapse = ', '), max_iters ), call. = FALSE )

  axes <- if (kk > 0) paste0('DIABLO', seq_len(kk)) else NULL
  u    <- res$y_scores

  scores <- lapply(seq_len(Q), function (q)
    diablo_block_result(res$blocks[[q]], bl$blocks[[q]], bn[[q]], grp, ys, n, axes, bl$samples))
  names(scores) <- bn

  bw <- matrix(NA_real_, Q, kk, dimnames = list(bn, axes))
  cr <- array(NA_real_, c(Q, Q, kk), dimnames = list(bn, bn, axes))
  for (h in seq_len(kk)) {
    th <- vapply(scores, function (s) unclass(s)[, h], numeric(n))
    th <- matrix(th, nrow = n)
    bw[, h]  <- diablo_cor(th, u[, h])
    cr[, , h] <- diablo_cor_mat(th)
  }

  dimnames(res$y_weights) <- list(lev, axes)
  dimnames(u)             <- list(bl$samples, axes)
  names(res$n_iters)      <- axes

  out <- structure(
    list(
      scores        = scores,
      design        = dsg,
      y_weights     = res$y_weights,
      y_scores      = u,
      block_weights = bw,
      correlation   = cr,
      n_iters       = res$n_iters ),
    method = 'diablo',
    class  = 'ecodive_diablo' )
  set_display(out, title = 'DIABLO (Block Sparse PLS-DA)')
}



#------------------------------------------------------------------------------
# Internals of diablo()
#------------------------------------------------------------------------------

DIABLO_PREFIX <- 'DIABLO'

diablo_tol <- function (tol) {
  if (!is.numeric(tol) || length(tol) != 1 || !is.finite(tol) || tol <= 0)
    stop('`tol` must be a number greater than 0.', call. = FALSE)
}

# One block's ordination, from C_diablo()'s list `r`.
diablo_block_result <- function (r, b, name, grp, ys, n, axes, samples) {

  kk  <- length(axes)
  p   <- b$p
  fid <- if (is.null(b$features)) seq_len(p) else b$features
  w   <- r$weights
  T   <- r$scores

  selected <- lapply(seq_len(kk), function (a) {
    wa <- w[, a]
    i  <- which(wa != 0)
    fid[i[order(-abs(wa[i]), i, method = 'radix')]]
  })
  names(selected) <- axes
  sel <- sort(unique(unlist(lapply(seq_len(kk), function (a) which(w[, a] != 0)))))

  tt  <- colSums(T^2)
  yl  <- if (kk > 0) crossprod(ys$y, T) / rep(tt, each = ncol(ys$y)) else matrix(0, ncol(ys$y), 0)

  # Correlations of the selected features with the block's components:
  # X't = P |t|^2 (the components are orthogonal), |x_j| = sqrt(ss_j).
  fc <- r$loadings[sel, , drop = FALSE] * rep(tt, each = length(sel))
  fc <- fc / outer(sqrt(r$ss[sel]), sqrt(tt))
  fc[!is.finite(fc)] <- 0

  # Group means of the selected features (normalized; not centred).
  cnt <- as.vector(table(grp))
  gm  <- r$y_cross[sel, , drop = FALSE] * rep(ys$scale / cnt, each = length(sel))
  sds <- if (b$scale) ifelse(r$weight > 0, 1 / r$weight, 0) else rep(1, p)
  gm  <- gm * sds[sel] + r$center[sel]

  centroids <- if (kk > 0) rowsum(T, grp, reorder = TRUE) / cnt else matrix(0, nlevels(grp), 0)

  feat <- list(b$features, axes)
  dimnames(r$loadings) <- feat
  dimnames(w)          <- feat
  dimnames(yl)         <- list(levels(grp), axes)
  dimnames(centroids)  <- list(levels(grp), axes)
  dimnames(fc)         <- list(fid[sel], axes)
  dimnames(gm)         <- list(fid[sel], levels(grp))
  if (!is.null(samples)) names(grp) <- samples

  center <- r$center
  names(center) <- b$features
  sdv <- NULL
  if (b$scale) {
    sdv <- ifelse(r$weight > 0, 1 / r$weight, 0)
    names(sdv) <- b$features
  }
  trace <- r$total / (n - 1)

  out <- ord_result(
    T, 'diablo', samples, prefix = DIABLO_PREFIX,
    eig         = r$eig,
    prop        = if (trace > 0) r$eig / trace else r$eig,
    trace       = trace,
    loadings    = r$loadings,
    weights     = w,
    y_loadings  = yl,
    groups      = grp,
    centroids   = centroids,
    selected    = selected,
    feature_cor = fc,
    group_means = gm,
    center      = center,
    scale       = sdv,
    norm        = NORM_NAMES[[b$norm + 1L]],
    pseudocount = b$pseudocount )
  set_display(out, title = paste0('DIABLO: ', name))
}

# Correlations of each column of `x` with `y` (0 where either is constant).
diablo_cor <- function (x, y) {
  x <- sweep(x, 2L, colMeans(x))
  y <- y - mean(y)
  r <- colSums(x * y) / sqrt(colSums(x^2) * sum(y^2))
  r[!is.finite(r)] <- 0
  r
}

diablo_cor_mat <- function (x) {
  x <- sweep(x, 2L, colMeans(x))
  s <- sqrt(colSums(x^2))
  r <- crossprod(x) / outer(s, s)
  r[!is.finite(r)] <- 0
  r
}


# The blocks: validated, with per-block settings, and samples matched.
diablo_blocks <- function (counts, margin, norm, pseudocount, scale, cpus, need_two = FALSE) {

  if (!is.list(counts) || is.data.frame(counts) || length(counts) < 1)
    stop('`counts` must be a list of tables (blocks) over the same samples.', call. = FALSE)
  Q  <- length(counts)
  bn <- names(counts)
  if (is.null(bn)) bn <- paste0('block', seq_len(Q))
  if (anyNA(bn) || any(!nzchar(bn)))
    stop('Every block in `counts` must be named (or none).', call. = FALSE)
  if (anyDuplicated(bn))
    stop(sprintf('Block names must be unique; %s is repeated.',
                 name_list(unique(bn[duplicated(bn)]))), call. = FALSE)
  if ('Y' %in% bn)
    stop('"Y" is reserved for the groups; rename that block.', call. = FALSE)

  margin      <- diablo_setting(margin, 'margin', bn)
  norm        <- diablo_setting(norm, 'norm', bn)
  pseudocount <- diablo_setting(pseudocount, 'pseudocount', bn)
  scale       <- diablo_setting(scale, 'scale', bn)

  blocks <- lapply(seq_len(Q), function (q) tryCatch(
    diablo_block(counts[[q]], margin[[q]], norm[[q]], pseudocount[[q]], scale[[q]]),
    error = function (e) stop(sprintf('Block "%s": %s', bn[[q]], conditionMessage(e)), call. = FALSE),
    warning = function (w) {
      warning(sprintf('Block "%s": %s', bn[[q]], conditionMessage(w)), call. = FALSE)
      suppressWarnings(diablo_block(counts[[q]], margin[[q]], norm[[q]], pseudocount[[q]], scale[[q]]))
    }))
  names(blocks) <- bn

  # Samples: matched by name, in the first block's order.
  sams <- lapply(blocks, `[[`, 'samples')
  ns   <- vapply(blocks, `[[`, integer(1), 'n')
  if (all(!vapply(sams, is.null, logical(1)))) {
    s1 <- sams[[1]]
    if (anyDuplicated(s1))
      stop(sprintf('Block "%s" has repeated sample names.', bn[[1]]), call. = FALSE)
    for (q in seq_len(Q)[-1]) {
      sq <- sams[[q]]
      if (anyDuplicated(sq))
        stop(sprintf('Block "%s" has repeated sample names.', bn[[q]]), call. = FALSE)
      if (length(sq) != length(s1) || !setequal(sq, s1))
        stop(sprintf(
          'Blocks "%s" and "%s" have different samples; every block must have the same samples.',
          bn[[1]], bn[[q]] ), call. = FALSE )
      if (!identical(sq, s1)) {
        b  <- blocks[[q]]
        tr <- splsda_triplets(b$counts, b$margin, cpus)
        b$counts <- splsda_rows(tr, match(s1, sq), b$p)
        b$margin <- 1L
        blocks[[q]] <- b
      }
    }
    samples <- s1
  }
  else {
    if (length(unique(ns)) > 1)
      stop(sprintf(
        'The blocks have different numbers of samples (%s); without sample names in every block, they must have the same samples in the same order.',
        paste(ns, collapse = ', ') ), call. = FALSE )
    samples <- NULL
  }

  list(
    blocks       = blocks,
    n            = ns[[1]],
    samples      = samples,
    margins      = vapply(blocks, `[[`, integer(1), 'margin'),
    norms        = vapply(blocks, `[[`, integer(1), 'norm'),
    pseudocounts = vapply(blocks, function (b) as.double(b$pseudocount), numeric(1)),
    scales       = vapply(blocks, `[[`, logical(1), 'scale'),
    y_scale      = any(vapply(blocks, `[[`, logical(1), 'scale')) )
}

# A per-block setting: one value for all, or a list / vector with one per
# block (by name, or in order).
diablo_setting <- function (x, arg, bn) {
  Q <- length(bn)
  if (is.null(x)) return (rep(list(NULL), Q))
  if (!is.list(x)) {
    if (length(x) == 1) return (rep(list(x), Q))
    x <- as.list(x)
  }
  if (!is.null(names(x)) && all(nzchar(names(x)))) {
    if (!setequal(names(x), bn) || length(x) != Q)
      stop(sprintf('`%s` must have one value per block, named %s.', arg, name_list(bn)), call. = FALSE)
    return (unname(x[bn]))
  }
  if (length(x) != Q)
    stop(sprintf('`%s` must have one value, or one per block (%d).', arg, Q), call. = FALSE)
  unname(x)
}

# One block, as the other count methods check it.
diablo_block <- function (counts, margin, norm, pseudocount, scale) {

  if (is.null(margin)) margin <- 1L
  if (is.null(norm))   norm   <- 'none'
  if (is.null(scale))  scale  <- TRUE
  if (!is.character(norm) || length(norm) != 1)
    stop('`norm` must be one of the normalizations, such as "none" or "clr".')
  splsda_flag(scale, 'scale')
  if (is.data.frame(counts)) counts <- as.matrix(counts)

  validate_counts()
  validate_norm()
  validate_margin()
  if (anyNA(stored_values(counts)))
    stop('`counts` must not contain NA, NaN, or infinite values.')
  validate_pseudocount()

  sh <- splsda_shape(counts, margin)
  if (sh$n < 2) stop('`counts` must have at least 2 samples.')
  list(
    counts = counts, margin = margin, norm = norm, pseudocount = pseudocount,
    scale = scale, n = sh$n, p = sh$p, samples = sh$dn[[1]], features = sh$dn[[2]] )
}

# The (Q + 1) x (Q + 1) design matrix, with Y last.
diablo_design <- function (design, bn) {

  Q <- length(bn)
  if (is.character(design)) {
    design <- splsda_match(design, 'design', c('full', 'null'))
    design <- if (design == 'full') 1 else 0
  }
  if (!is.numeric(design))
    stop('`design` must be a number between 0 and 1, "full", "null", or a matrix.', call. = FALSE)

  if (length(design) == 1 && !is.matrix(design)) {
    if (!is.finite(design) || design < 0 || design > 1)
      stop('`design` must be between 0 and 1.', call. = FALSE)
    C <- matrix(design, Q, Q)
  }
  else {
    C <- as.matrix(design)
    if (nrow(C) != Q || ncol(C) != Q)
      stop(sprintf('`design` must be a %d x %d matrix, one row and column per block.', Q, Q),
           call. = FALSE)
    dn <- dimnames(C)
    if (!is.null(dn[[1]]) && !is.null(dn[[2]])) {
      if (!setequal(dn[[1]], bn) || !setequal(dn[[2]], bn))
        stop(sprintf('`design`\'s row and column names must be the blocks\' names (%s).',
                     name_list(bn)), call. = FALSE)
      C <- C[bn, bn, drop = FALSE]
    }
    if (any(!is.finite(C)) || any(C < 0) || any(C > 1))
      stop('`design` must be between 0 and 1.', call. = FALSE)
    if (!isTRUE(all.equal(C, t(C), check.attributes = FALSE)))
      stop('`design` must be symmetric.', call. = FALSE)
  }
  storage.mode(C) <- 'double'
  diag(C) <- 0
  out <- rbind(cbind(C, 1), 1)
  out[Q + 1, Q + 1] <- 0
  dimnames(out) <- list(c(bn, 'Y'), c(bn, 'Y'))
  out
}

# n_features: a list, one element per block (NULL: every feature).
diablo_n_features <- function (x, bn, p) {
  Q <- length(bn)
  if (is.null(x)) return (lapply(p, function (pq) pq))
  if (!is.list(x)) x <- rep(list(x), Q)
  else x <- diablo_setting(x, 'n_features', bn)
  lapply(seq_len(Q), function (q)
    if (is.null(x[[q]])) p[[q]] else splsda_n_features(x[[q]]) )
}



#' Predict the Groups of New Samples from a DIABLO Model
#'
#' Places new samples on each block's components of a [diablo()] fit,
#' assigns them to a group in each block by one of `mixOmics`' prediction
#' distances, and combines the blocks' groups by a (weighted) vote.
#'
#' @param object  A [diablo()] result.
#'
#' @param counts  The new samples: a named list of tables, a subset of the
#'        fit's blocks (matched by name), each with the fit's features
#'        (matched by name; extra features are ignored, missing ones taken
#'        as 0 with a warning). Blocks of the fit that are missing are left
#'        out of the vote, with a warning.
#'
#' @param margin  The margin containing samples in each table: one value,
#'        or one per block. Default: `1`.
#'
#' @param n_axes  How many of the fit's components to use. Default: all.
#'
#' @param prediction  How each block assigns a group (`mixOmics`' `dist`):
#'        `"max"` (the largest predicted dummy variable), `"centroids"` (the
#'        nearest group centroid of the block's components) or
#'        `"mahalanobis"` (the nearest in Mahalanobis distance), as
#'        [predict()][predict.ecodive_splsda] for [splsda()]. Default:
#'        `"max"`.
#'
#' @param vote  How the blocks' groups are combined: `"weighted"` (each
#'        block's vote weighted by its `block_weights`, averaged over all the
#'        fit's components; `mixOmics`' `WeightedVote`) or `"majority"`
#'        (`MajorityVote`). Default: `"weighted"`.
#'
#' @param type  What to return: `"class"` (the voted group), `"blocks"`
#'        (each block's group: a data frame with one factor column per
#'        block), `"scores"` (a list of each block's components) or
#'        `"dummy"` (a list of each block's predicted dummy matrix).
#'        Default: `"class"`.
#'
#' @param cpus  How many threads to use for normalizing `counts`.
#'
#' @param ...   Not used.
#'
#' @return For `type = "class"`, a factor with the fit's groups as levels,
#'   named by sample; `NA` where the majority vote is tied (or a block's
#'   Mahalanobis distances tie). Otherwise as `type` describes.
#'
#' @details
#' Each block predicts on its own, exactly as an [splsda()] fit of that
#' block would (its own components, Y loadings and centroids). The majority
#' vote takes the group that most blocks predict, or `NA` when two or more
#' groups tie for most. The weighted vote sums each group's block weights
#' and takes the largest; a tie goes to the group whose label sorts last
#' (as `mixOmics`'s does; sorted by bytes, as in the C locale), so it is
#' never `NA` unless every block is. A block whose Mahalanobis distances tie
#' exactly gives `NA` and doesn't vote (`mixOmics` labels it `"a/b"`, a label
#' of its own in the majority vote).
#'
#' New samples are normalized as the fit's were (`norm`, `pseudocount`),
#' then centred and scaled by the fit's feature means and standard
#' deviations. Only normalizations that treat each sample on its own can be
#' used (see [predict()][predict.ecodive_splsda]).
#'
#' @references
#' Rohart, F., Gautier, B., Singh, A., & Lê Cao, K.-A. (2017). mixOmics: an
#' R package for 'omics feature selection and multiple data integration.
#' *PLoS Computational Biology*, 13(11), e1005752.
#' \doi{10.1371/journal.pcbi.1005752}
#'
#' @seealso [diablo()], [diablo_tune()]
#'
#' @export
#' @examples
#'     set.seed(1)
#'     grp   <- rep(c('a', 'b'), each = 20)
#'     micro <- matrix(rpois(40 * 30, 5), 40, 30,
#'                     dimnames = list(paste0('s', 1:40), paste0('taxon', 1:30)))
#'     micro[grp == 'b', 1:3] <- micro[grp == 'b', 1:3] + 10
#'     metab <- matrix(rnorm(40 * 20), 40, 20,
#'                     dimnames = list(paste0('s', 1:40), paste0('m', 1:20)))
#'     metab[grp == 'b', 1:2] <- metab[grp == 'b', 1:2] + 2
#'     train <- c(1:15, 21:35)
#'
#'     res <- diablo(list(micro = micro[train, ], metab = metab[train, ]),
#'                   grp[train], n_features = 5)
#'     predict(res, list(micro = micro[-train, ], metab = metab[-train, ]))
#'     predict(res, list(micro = micro[-train, ], metab = metab[-train, ]),
#'             type = 'blocks', prediction = 'centroids')
predict.ecodive_diablo <- function (
    object, counts, margin = 1L, n_axes = NULL, prediction = 'max',
    vote = 'weighted', type = 'class', cpus = n_cpus(), ... ) {

  if (missing(counts)) stop('`counts` (the new samples) is required.', call. = FALSE)
  prediction <- splsda_match(prediction, 'prediction', c('max', 'centroids', 'mahalanobis'))
  vote       <- splsda_match(vote, 'vote', c('weighted', 'majority'))
  type       <- splsda_match(type, 'type', c('class', 'blocks', 'scores', 'dummy'))
  validate_cpus()

  if (!inherits(object, 'ecodive_diablo') || !is.list(object$scores))
    stop('`object` must be a diablo() result.', call. = FALSE)
  bn <- names(object$scores)
  if (!is.list(counts) || is.data.frame(counts) || is.null(names(counts)))
    stop('`counts` must be a named list of tables, named as the fit\'s blocks.', call. = FALSE)
  extra <- setdiff(names(counts), bn)
  if (length(extra))
    stop(sprintf('`counts` has blocks the fit doesn\'t: %s.', name_list(extra)), call. = FALSE)
  use <- bn[bn %in% names(counts)]
  if (length(use) < length(bn))
    warning(sprintf(
      'Block%s %s %s not in `counts`, so %s left out.',
      if (length(bn) - length(use) > 1) 's' else '', name_list(setdiff(bn, use)),
      if (length(bn) - length(use) > 1) 'are' else 'is',
      if (length(bn) - length(use) > 1) 'they are' else 'it is' ), call. = FALSE )
  margin <- diablo_setting(margin, 'margin', names(counts))
  names(margin) <- names(counts)

  kk <- ncol(object$scores[[1]])
  if (kk == 0) stop('`object` has no components.', call. = FALSE)
  h <- if (is.null(n_axes)) kk else splsda_whole(n_axes, 'n_axes', 1)
  if (h > kk)
    stop(sprintf('`n_axes` (%d) is more than the fit\'s %d components.', h, kk), call. = FALSE)

  sc <- lapply(use, function (b) tryCatch(
    diablo_project(object$scores[[b]], counts[[b]], margin[[b]], h, cpus),
    error = function (e) stop(sprintf('Block "%s": %s', b, conditionMessage(e)), call. = FALSE),
    warning = function (w) {
      warning(sprintf('Block "%s": %s', b, conditionMessage(w)), call. = FALSE)
      suppressWarnings(diablo_project(object$scores[[b]], counts[[b]], margin[[b]], h, cpus))
    } ))
  names(sc) <- use

  # The samples: matched by name across blocks.
  sams <- lapply(sc, rownames)
  if (all(!vapply(sams, is.null, logical(1)))) {
    s1 <- sams[[1]]
    for (b in use[-1]) {
      if (!setequal(sams[[b]], s1) || length(sams[[b]]) != length(s1))
        stop(sprintf('Blocks "%s" and "%s" of `counts` have different samples.', use[[1]], b),
             call. = FALSE)
      sc[[b]] <- sc[[b]][s1, , drop = FALSE]
    }
  }
  else if (length(unique(vapply(sc, nrow, integer(1)))) > 1)
    stop('The blocks of `counts` have different numbers of samples.', call. = FALSE)
  s1 <- rownames(sc[[1]])
  nn <- nrow(sc[[1]])

  if (type == 'scores') return (sc)

  grp <- attr(object$scores[[1]], 'groups')
  lev <- levels(grp)
  ys  <- splsda_dummy(grp, any(vapply(object$scores, function (s) !is.null(attr(s, 'scale')), logical(1))))

  if (type == 'dummy') {
    out <- lapply(use, function (b) {
      yh <- splsda_dummy_pred(
        sc[[b]], attr(object$scores[[b]], 'y_loadings')[, seq_len(h), drop = FALSE], ys )
      dimnames(yh) <- list(s1, lev)
      yh })
    names(out) <- use
    return (out)
  }

  cls <- vapply(use, function (b) {
    s <- object$scores[[b]]
    splsda_classify(
      sc[[b]], unclass(s)[, seq_len(h), drop = FALSE],
      attr(s, 'y_loadings')[, seq_len(h), drop = FALSE], grp, ys, prediction )
  }, integer(nn))
  cls <- matrix(cls, nrow = nn, dimnames = list(s1, use))

  if (type == 'blocks') {
    out <- as.data.frame(lapply(use, function (b) factor(lev[cls[, b]], levels = lev)),
                         optional = TRUE)
    names(out) <- use
    if (!is.null(s1)) rownames(out) <- s1
    return (out)
  }

  w   <- rowMeans(object$block_weights)[use]
  res <- diablo_vote(cls, w, vote, lev)
  out <- factor(lev[res], levels = lev)
  names(out) <- s1
  out
}


# One block's scores of new samples: `s` is the fit's ordination of the block.
diablo_project <- function (s, counts, margin, h, cpus) {

  att <- attributes(s)
  splsda_local_norm(att$norm)
  if (is.data.frame(counts)) counts <- as.matrix(counts)
  validate_counts()
  validate_margin()

  w     <- att$weights
  P     <- att$loadings
  feats <- rownames(w)
  p     <- nrow(w)

  sh <- splsda_shape(counts, margin)
  if (is.null(feats) || is.null(sh$dn[[2]])) {
    if (sh$p != p)
      stop(sprintf(
        '`counts` has %d features, but the fit has %d; give both feature names.',
        sh$p, p ), call. = FALSE )
    col <- seq_len(p)
  }
  else {
    col  <- match(sh$dn[[2]], feats)
    miss <- p - length(unique(col[!is.na(col)]))
    if (miss == p) stop('`counts` has none of the fit\'s features.', call. = FALSE)
    if (miss > 0)
      warning(sprintf(
        '%d of the fit\'s %d features %s not in `counts`; taken as 0.',
        miss, p, if (miss == 1) 'is' else 'are' ), call. = FALSE )
  }
  tr  <- splsda_triplets(counts, margin, cpus)
  cj  <- col[tr$j]
  ok  <- !is.na(cj)
  stm <- splsda_stm(tr$i[ok], cj[ok], tr$v[ok], sh$n, p)

  sds <- att$scale
  wf  <- if (is.null(sds)) rep(1, p) else ifelse(sds > 0, 1 / sds, 0)
  hh  <- seq_len(h)
  Ws  <- w[, hh, drop = FALSE] %*% solve(crossprod(P[, hh, drop = FALSE], w[, hh, drop = FALSE]))
  Ws  <- unname(Ws)
  storage.mode(Ws) <- 'double'

  norm <- match(att$norm, NORM_NAMES) - 1L
  scores <- .Call(
    C_splsda_project, stm, 1L, norm, as.double(att$pseudocount), as.double(att$center),
    as.double(wf), Ws, cpus )
  if (!all(is.finite(scores)))
    stop('The normalized `counts` contain NA, NaN, or infinite values.', call. = FALSE) # nocov
  dimnames(scores) <- list(sh$dn[[1]], colnames(s)[hh])
  scores
}


# Votes: `cls` (samples x blocks) of group indices (NA: none), block
# weights `w`, group labels `lev`; returns group indices.
diablo_vote <- function (cls, w, vote, lev) {

  n    <- nrow(cls)
  K    <- length(lev)
  cnt  <- matrix(if (vote == 'weighted') -Inf else 0, n, K)
  for (b in seq_len(ncol(cls))) {
    cb  <- cls[, b]
    ok  <- which(!is.na(cb))
    idx <- cbind(ok, cb[ok])
    if (vote == 'weighted') { cv <- cnt[idx]; cnt[idx] <- ifelse(is.finite(cv), cv, 0) + w[[b]] }
    else                    cnt[idx] <- cnt[idx] + 1
  }
  none <- rowSums(!is.na(cls)) == 0

  if (vote == 'majority') {
    mx  <- apply(cnt, 1L, max)
    res <- max.col(cnt, ties.method = 'first')
    res[rowSums(cnt == mx) > 1 | none] <- NA_integer_
    return (res)
  }

  # Weighted: a tie goes to the label that sorts last.
  perm <- order(lev, method = 'radix')
  res  <- perm[max.col(cnt[, perm, drop = FALSE], ties.method = 'last')]
  res[none] <- NA_integer_
  res
}



#' Choose DIABLO's Numbers of Features and Components by Cross-Validation
#'
#' Estimates by repeated, stratified cross-validation how well a
#' [diablo()] model classifies new samples, for every combination of the
#' blocks' candidate numbers of features, one component at a time, and
#' chooses each block's number of features for each component and the
#' number of components (as `mixOmics::tune.block.splsda()`).
#'
#' @inheritParams diablo
#' @inheritParams splsda_tune
#'
#' @param n_features  The numbers of features to try (`mixOmics`'
#'        `test.keepX`): one vector of candidates for every block, or a
#'        list with one element per block (matched by name, or in order):
#'        a vector of candidates for every component, or a list of one
#'        vector per component (a single value fixes that component's
#'        number, as `mixOmics`' `already.tested.X`). Every combination of
#'        the blocks' candidates is tried for each component. Values above
#'        a block's number of features become that number. Default:
#'        `c(5, 10, 20)` for every block.
#'
#' @param n_axes  The number of components to tune. Default: `2`, or the
#'        length of `n_features`' per-component lists.
#'
#' @param prediction  How each block assigns a held-out sample to a group:
#'        `"max"`, `"centroids"` or `"mahalanobis"`, as for
#'        [predict()][predict.ecodive_diablo]. Default: `"max"` (`mixOmics`'
#'        default).
#'
#' @param vote  How the blocks' groups are combined: `"weighted"` (the
#'        default, as `mixOmics`' `weighted = TRUE`) or `"majority"`.
#'
#' @param measure  The error to minimize: `"ber"`, the balanced error rate
#'        (the mean of the groups' error rates; the default), or
#'        `"overall"`, the proportion of samples misclassified.
#'
#' @return A list of class `ecodive_diablo_tune`:
#'
#'   * `error`: a data frame with one row per component and combination
#'     tried: `component`, one column per block (its number of features),
#'     `error` (the mean over repeats) and `error_sd` (the standard
#'     deviation over repeats; `NA` with one repeat).
#'   * `n_features`: the chosen numbers of features, a list with one
#'     vector per block (one value per component), ready for [diablo()]'s
#'     `n_features`.
#'   * `n_axes`: the chosen number of components (see Details), or `NA`
#'     with fewer than 3 repeats.
#'   * `error_repeats`: each repeat's error at each component's chosen
#'     numbers of features (repeats \eqn{\times} components).
#'   * `error_class`: each group's error rate at each component's chosen
#'     numbers of features, averaged over repeats.
#'   * `performance`: the cross-validated errors of the chosen model with
#'     1, 2, ... components, for every `prediction`, by each block alone
#'     and by both votes (as `mixOmics::perf()`): a data frame with
#'     `component`, `prediction`, `vote` (`"majority"`, `"weighted"`, or
#'     the block whose own predictions they are), `error` and `error_sd`.
#'   * `folds`: each sample's fold in each repeat (samples \eqn{\times}
#'     repeats).
#'
#'   Attributes `method` (`"diablo_tune"`), `prediction`, `vote`, `measure`
#'   and `alpha`.
#'
#' @details
#' For component \eqn{h}, with the numbers of features already chosen for
#' components \eqn{1 \dots h - 1}, every combination of the blocks'
#' candidates is fitted to each fold's training samples, the held-out
#' samples are classified by each block (`prediction`) and the blocks'
#' votes combined (`vote`), and the error (`measure`) is computed over all
#' samples for each repeat. The combination with the smallest mean error
#' over repeats is chosen (the first in the order of `error`, where the
#' first block's candidates vary fastest, on ties). Each fold is normalized,
#' centred and scaled on its own training samples. Held-out samples that
#' can't be classified (a tied majority vote, or a fold that can't fit the
#' components) count as errors.
#'
#' The number of components is chosen as by [splsda_tune()]: from
#' component 1, component \eqn{h} replaces the best so far when a one-sided
#' paired t-test of the repeats' errors says it is better at level
#' `alpha`.
#'
#' **Folds** are stratified by group, as `mixOmics`' are (each fold has
#' about the same share of each group), and drawn from `seed`, so results
#' are the same on every run and for any `cpus`; `n_folds` equal to the
#' number of samples is leave-one-out, run once. Pass `folds` to use your
#' own.
#'
#' **Cost**: each component fits (number of combinations) \eqn{\times}
#' `n_folds` \eqn{\times} `n_repeats` models, so a grid of 3 values for
#' each of 3 blocks fits 27 models per fold and component. The fits of one
#' fold run in parallel on `cpus` threads.
#'
#' **Matching mixOmics**: with the same folds, the errors, chosen numbers of
#' features and per-group errors equal `mixOmics::tune.block.splsda()`'s
#' (leave-one-out, or M-fold with the folds `mixOmics` drew), and the
#' `performance` errors equal `mixOmics::perf()`'s for the same model,
#' except the weighted vote of models with fewer components than fitted:
#' `perf()` weights each block by its correlations averaged over all the
#' model's components, and `performance` by those of the components used.
#'
#' @references
#' Rohart, F., Gautier, B., Singh, A., & Lê Cao, K.-A. (2017). mixOmics: an
#' R package for 'omics feature selection and multiple data integration.
#' *PLoS Computational Biology*, 13(11), e1005752.
#' \doi{10.1371/journal.pcbi.1005752}
#'
#' Singh, A., Shannon, C. P., Gautier, B., Rohart, F., Vacher, M., Tebbutt,
#' S. J., & Lê Cao, K.-A. (2019). DIABLO: an integrative approach for
#' identifying key molecular drivers from multi-omics assays.
#' *Bioinformatics*, 35, 3055–3062. \doi{10.1093/bioinformatics/bty1054}
#'
#' @seealso [diablo()], [predict.ecodive_diablo()], [splsda_tune()]
#'
#' @export
#' @examples
#'     set.seed(1)
#'     grp   <- rep(c('a', 'b'), each = 20)
#'     micro <- matrix(rpois(40 * 30, 5), 40, 30,
#'                     dimnames = list(paste0('s', 1:40), paste0('taxon', 1:30)))
#'     micro[grp == 'b', 1:3] <- micro[grp == 'b', 1:3] + 10
#'     metab <- matrix(rnorm(40 * 20), 40, 20,
#'                     dimnames = list(paste0('s', 1:40), paste0('m', 1:20)))
#'     metab[grp == 'b', 1:2] <- metab[grp == 'b', 1:2] + 2
#'
#'     tn <- diablo_tune(list(micro = micro, metab = metab), grp,
#'                       n_features = c(2, 5, 10), n_repeats = 3, cpus = 2)
#'     tn
#'     plot(tn)
#'     res <- diablo(list(micro = micro, metab = metab), grp,
#'                   n_features = tn$n_features)
diablo_tune <- function (
    counts, groups, data = NULL, n_features = c(5, 10, 20), design = 0.1,
    margin = 1L, norm = 'none', pseudocount = NULL, scale = TRUE,
    n_axes = 2L, prediction = 'max', vote = 'weighted', measure = 'ber',
    n_folds = 5L, folds = NULL, n_repeats = 10L, alpha = 0.01,
    max_iters = 500L, tol = 1e-6, seed = 0L, cpus = n_cpus() ) {

  if (missing(groups)) groups <- NULL
  validate_cpus()

  prediction <- splsda_match(prediction, 'prediction', c('max', 'centroids', 'mahalanobis'))
  vote       <- splsda_match(vote, 'vote', c('weighted', 'majority'))
  measure    <- splsda_match(measure, 'measure', c('ber', 'overall'))
  max_iters  <- splsda_whole(max_iters, 'max_iters', 1)
  diablo_tol(tol)
  if (!is.numeric(alpha) || length(alpha) != 1 || !is.finite(alpha) || alpha <= 0 || alpha >= 1)
    stop('`alpha` must be a number between 0 and 1.', call. = FALSE)
  if (!is.numeric(seed) || length(seed) != 1 || !is.finite(seed) || seed %% 1 != 0)
    stop('`seed` must be a whole number.', call. = FALSE)
  seed <- as.integer(seed)

  bl  <- diablo_blocks(counts, margin, norm, pseudocount, scale, cpus)
  for (q in seq_along(bl$blocks))
    tryCatch(splsda_local_norm(NORM_NAMES[[bl$norms[[q]] + 1L]]), error = function (e)
      stop(sprintf('Block "%s": %s', names(bl$blocks)[[q]], conditionMessage(e)), call. = FALSE))
  Q   <- length(bl$blocks)
  bn  <- names(bl$blocks)
  n   <- bl$n
  p   <- vapply(bl$blocks, `[[`, integer(1), 'p')
  dsg <- diablo_design(design, bn)
  grp <- splsda_groups(groups, data, n, bl$samples)
  lev <- levels(grp)
  ng  <- length(lev)

  # The grids: per block, one per component.
  grids <- if (is.list(n_features)) diablo_setting(n_features, 'n_features', bn)
           else rep(list(n_features), Q)
  lens <- vapply(grids, function (g) if (is.list(g)) length(g) else NA_integer_, integer(1))
  H <- if (!missing(n_axes) || all(is.na(lens))) splsda_whole(n_axes, 'n_axes', 1)
       else max(lens, na.rm = TRUE)
  grids <- lapply(seq_len(Q), function (q) {
    g <- grids[[q]]
    if (!is.list(g)) g <- rep(list(g), H)
    if (length(g) != H)
      stop(sprintf(
        '`n_features` has %d grids for block "%s"; give one, or one per component (`n_axes` = %d).',
        length(g), bn[[q]], H ), call. = FALSE )
    lapply(g, function (v) sort(unique(pmin(splsda_n_features(v), p[[q]])))) })
  names(grids) <- bn
  combos <- lapply(seq_len(H), function (h) {
    cm <- t(as.matrix(expand.grid(lapply(grids, `[[`, h), KEEP.OUT.ATTRS = FALSE)))
    storage.mode(cm) <- 'integer'
    cm })

  fold <- diablo_folds(folds, data, n, n_folds, n_repeats, grp, seed, bl$samples)
  R    <- ncol(fold)

  tr <- lapply(bl$blocks, function (b) splsda_triplets(b$counts, b$margin, cpus))


  # One component at a time.
  chosen  <- matrix(0L, Q, 0)
  err_df  <- NULL
  perf_df <- NULL
  err_rep <- matrix(NA_real_, R, H)
  err_cls <- matrix(NA_real_, ng, H)
  preds   <- c('max', 'centroids', 'mahalanobis')

  for (h in seq_len(H)) {

    cmb  <- combos[[h]]
    m    <- ncol(cmb)
    pred <- array(NA_integer_, c(n, m, R))
    fits <- list()

    for (r in seq_len(R)) for (f in sort(unique(fold[, r]))) {

      te  <- which(fold[, r] == f)
      trn <- which(fold[, r] != f)
      g   <- grp[trn]
      ys  <- splsda_dummy(g, bl$y_scale)

      cv <- .Call(
        C_diablo_cv,
        lapply(seq_len(Q), function (q) splsda_rows(tr[[q]], trn, p[[q]])),
        lapply(seq_len(Q), function (q) splsda_rows(tr[[q]], te, p[[q]])),
        bl$norms, bl$pseudocounts, bl$scales, ys$y, chosen, cmb, dsg,
        max_iters, as.double(tol), cpus )

      fits[[length(fits) + 1L]] <- list(r = r, te = te, g = g, ys = ys, cv = cv)
      for (c in seq_len(m))
        pred[te, c, r] <- diablo_cv_classes(cv, c, g, ys, prediction, vote, lev, h)$vote
    }

    # Errors: m x R.
    e <- matrix(NA_real_, m, R)
    for (c in seq_len(m)) for (r in seq_len(R))
      e[c, r] <- splsda_error(pred[, c, r], grp, measure)
    me   <- rowMeans(e)
    best <- which.min(me)
    if (length(best) == 0) best <- 1L # nocov (every error NA)
    chosen <- cbind(chosen, cmb[, best])

    df <- data.frame(component = h, t(cmb), check.names = FALSE)
    df$error    <- me
    df$error_sd <- if (R > 1) apply(e, 1, stats::sd) else NA_real_
    err_df <- rbind(err_df, df)

    err_rep[, h] <- e[best, ]
    err_cls[, h] <- rowMeans(vapply(seq_len(R), function (r)
      splsda_class_error(pred[, best, r], grp), numeric(ng)))

    # The chosen model's errors under every rule.
    perf_df <- rbind(perf_df, diablo_performance(fits, best, n, R, grp, lev, h, measure, bn))
  }

  axes <- paste0(DIABLO_PREFIX, seq_len(H))
  nf   <- lapply(seq_len(Q), function (q) stats::setNames(chosen[q, ], axes))
  names(nf) <- bn
  rownames(err_df) <- NULL
  rownames(perf_df) <- NULL
  dimnames(err_rep) <- list(paste0('repeat', seq_len(R)), axes)
  dimnames(err_cls) <- list(lev, axes)
  dimnames(fold)    <- list(bl$samples, paste0('repeat', seq_len(R)))

  structure(
    list(
      error         = err_df,
      n_features    = nf,
      n_axes        = splsda_choose_axes(err_rep, alpha),
      error_repeats = err_rep,
      error_class   = err_cls,
      performance   = perf_df,
      folds         = fold ),
    method     = 'diablo_tune',
    prediction = prediction,
    vote       = vote,
    measure    = measure,
    alpha      = alpha,
    class      = 'ecodive_diablo_tune' )
}


# The folds: an n x R integer matrix (splsda_tune()'s rules).
diablo_folds <- function (folds, data, n, n_folds, n_repeats, grp, seed, sams) {
  if (!is.null(folds)) {
    if (is.matrix(folds) || is.data.frame(folds)) {
      fm <- as.matrix(folds)
      if (nrow(fm) != n)
        stop(sprintf('`folds` must have one row per sample (%d).', n), call. = FALSE)
      fm <- lapply(seq_len(ncol(fm)), function (r) fm[, r])
    }
    else {
      idx <- if (is.null(data)) NULL else splsda_data_rows(data, n, sams)
      fm  <- list(per_sample(folds, 'folds', data, idx, sams, n, ref = '`counts`'))
    }
    if (length(fm) < 1) stop('`folds` must have at least one column.', call. = FALSE)
    fold <- vapply(fm, function (f) {
      if (anyNA(f)) stop('`folds` must not contain NAs.', call. = FALSE)
      ff <- factor(f, levels = sort(unique(f), method = 'radix'))
      if (nlevels(ff) < 2) stop('`folds` must have at least two folds.', call. = FALSE)
      as.integer(ff)
    }, integer(n))
    fold <- matrix(fold, nrow = n)
  }
  else {
    n_folds   <- splsda_whole(n_folds, 'n_folds', 2)
    n_repeats <- splsda_whole(n_repeats, 'n_repeats', 1)
    if (n_folds > n)
      stop(sprintf('`n_folds` (%d) must be at most the number of samples (%d).', n_folds, n),
           call. = FALSE)
    if (n_folds == n) fold <- matrix(seq_len(n), ncol = 1)
    else fold <- vapply(seq_len(n_repeats), function (r)
      as.integer(rf_folds(grp, TRUE, n_folds, pair_seed(seed, r))), integer(n))
    fold <- matrix(fold, nrow = n)
  }
  for (r in seq_len(ncol(fold))) for (f in unique(fold[, r]))
    if (sum(fold[, r] != f) < 2)
      stop(sprintf('Fold %s leaves fewer than two training samples.', f), call. = FALSE)
  fold
}


# Held-out classes of combination `c` of one fold (C_diablo_cv()'s `cv`),
# per block and voted. `preds`: the prediction rules wanted.
diablo_cv_classes <- function (cv, c, g, ys, prediction, vote, lev, h) {

  Q  <- length(cv$t)
  nt <- dim(cv$test[[1]])[[1]]
  if (!cv$fitted[[c]])
    return (list(blocks = matrix(NA_integer_, nt, Q), vote = rep(NA_integer_, nt)))

  uu  <- cbind(cv$u_prev, cv$u[, c])
  cls <- matrix(NA_integer_, nt, Q)
  w   <- numeric(Q)
  for (q in seq_len(Q)) {
    tt <- cbind(cv$t_prev[[q]], cv$t[[q]][, c])
    tn <- matrix(cv$test[[q]][, , c], nrow = nt)
    qq <- crossprod(ys$y, tt) / rep(colSums(tt^2), each = ncol(ys$y))
    w[[q]] <- mean(vapply(seq_len(h), function (k) diablo_cor(tt[, k, drop = FALSE], uu[, k]), numeric(1)))
    cls[, q] <- tryCatch(
      splsda_classify(tn, tt, qq, g, ys, prediction),
      error = function (e) rep(NA_integer_, nt) )
  }
  list(blocks = cls, vote = if (is.null(vote)) NULL else diablo_vote(cls, w, vote, lev),
       weights = w)
}


# mixOmics::perf()-like errors of the chosen combination `best`, for every
# prediction rule, each block and both votes.
diablo_performance <- function (fits, best, n, R, grp, lev, h, measure, bn) {
  Q    <- length(bn)
  rows <- NULL
  for (pr in c('max', 'centroids', 'mahalanobis')) {
    pb <- array(NA_integer_, c(n, Q + 2L, R))
    for (fi in fits) {
      cc <- diablo_cv_classes(fi$cv, best, fi$g, fi$ys, pr, NULL, lev, h)
      pb[fi$te, seq_len(Q), fi$r] <- cc$blocks
      pb[fi$te, Q + 1L, fi$r] <- diablo_vote(cc$blocks, cc$weights, 'majority', lev)
      pb[fi$te, Q + 2L, fi$r] <- diablo_vote(cc$blocks, cc$weights, 'weighted', lev)
    }
    e <- matrix(NA_real_, Q + 2L, R)
    for (v in seq_len(Q + 2L)) for (r in seq_len(R)) e[v, r] <- splsda_error(pb[, v, r], grp, measure)
    rows <- rbind(rows, data.frame(
      component  = h,
      prediction = pr,
      vote       = c(bn, 'majority', 'weighted'),
      error      = rowMeans(e),
      error_sd   = if (R > 1) apply(e, 1, stats::sd) else NA_real_ ))
  }
  rows
}



#------------------------------------------------------------------------------
# print(), as.data.frame() and plot() of diablo()
#------------------------------------------------------------------------------

#' @rdname plot.ecodive_diablo
#' @export
print.ecodive_diablo <- function (x, ...) {

  sc <- x$scores
  Q  <- length(sc)
  k  <- ncol(sc[[1]])
  n  <- nrow(sc[[1]])
  g  <- attr(sc[[1]], 'groups')

  cat(sprintf(
    '%s: %d block%s, %d samples, %d groups, %d component%s\n',
    display_title(x), Q, if (Q == 1) '' else 's', n, nlevels(g), k,
    if (k == 1) '' else 's' ))

  tab <- data.frame(
    block    = names(sc),
    features = vapply(sc, function (s) nrow(attr(s, 'weights')), integer(1)),
    check.names = FALSE )
  for (h in seq_len(k)) {
    nm <- colnames(sc[[1]])[[h]]
    tab[[paste('kept', nm)]] <- vapply(sc, function (s) length(attr(s, 'selected')[[h]]), integer(1))
    tab[[paste('cor Y', nm)]] <- sprintf('%.3f', x$block_weights[, h])
  }
  print(tab, row.names = FALSE, right = FALSE)

  if (Q > 1) {
    d  <- x$design[seq_len(Q), seq_len(Q), drop = FALSE]
    od <- d[upper.tri(d)]
    if (length(unique(od)) == 1) cat(sprintf('Design: %s between blocks, 1 with the groups\n', format(od[[1]])))
    else { cat('Design (1 with the groups):\n'); print(d) }
  }
  invisible(x)
}


#' @rdname plot.ecodive_diablo
#' @param row.names,optional  Not used.
#' @export
as.data.frame.ecodive_diablo <- function (x, row.names = NULL, optional = FALSE, ...) {
  rows <- lapply(names(x$scores), function (b) {
    s <- x$scores[[b]]
    w <- attr(s, 'weights')
    do.call(rbind, lapply(seq_len(ncol(w)), function (h) {
      sel <- attr(s, 'selected')[[h]]
      data.frame(
        block = b, component = colnames(w)[[h]], feature = as.character(sel),
        weight = unname(w[sel, h]),
        stringsAsFactors = FALSE )
    }))
  })
  out <- do.call(rbind, rows)
  if (is.null(out))
    out <- data.frame(block = character(0), component = character(0),
                      feature = character(0), weight = numeric(0))
  rownames(out) <- NULL
  out
}


#' Plot a DIABLO Model
#'
#' Plots of a [diablo()] fit: each block's samples, the blocks' components
#' against each other, the selected features' correlations, their weights,
#' and a circos plot of the links between blocks.
#'
#' @param x  A [diablo()] result.
#'
#' @param type  What to plot:
#'   * `"samples"` (the default): each block's samples on two components,
#'     coloured by group, one panel per block ([plot()][plot.ecodive_ord]
#'     of each block's ordination; `mixOmics::plotIndiv()`).
#'   * `"diablo"`: the blocks' components on component `axis` against each
#'     other, coloured by group, with their correlations
#'     (`mixOmics::plotDiablo()`).
#'   * `"variables"`: the correlation circle of every block's selected
#'     features on two components, coloured by block
#'     (`mixOmics::plotVar()`).
#'   * `"loadings"`: each block's non-zero weights on component `axis`,
#'     coloured by the group in which the feature's mean is largest
#'     (`mixOmics::plotLoadings(contrib = "max")`).
#'   * `"circos"`: the blocks as arcs of a circle and their selected
#'     features as ticks, with a link between features of different blocks
#'     whose similarity is at least `cutoff` in absolute value, red when
#'     positive and blue when negative (`mixOmics::circosPlot()`). The
#'     similarity of two features is \eqn{\sum_h r_{1h} r_{2h}}, where
#'     \eqn{r_{ih}} is feature \eqn{i}'s correlation with its own block's
#'     component \eqn{h} (González et al. 2012, as generalized by
#'     `mixOmics`), over the components `axis` (default: all).
#'
#' @param axes  For `"samples"` and `"variables"`: which two components to
#'        plot. Default: `c(1, 2)` (or `1` twice with one component).
#'
#' @param axis  For `"diablo"` and `"loadings"`: the component. For
#'        `"circos"`: the components, default all.
#'
#' @param blocks  Which blocks to plot (names or numbers). Default: all.
#'
#' @param cutoff  For `"circos"`: the smallest absolute similarity to link.
#'        Default: `0.7`.
#'
#' @param legend  Where to put the legend, as for [plot()][plot.ecodive_ord],
#'        or `NULL` for none.
#'
#' @param col  Colours of the groups (or, for `"variables"` and
#'        `"circos"`, of the blocks).
#'
#' @param ...  For `plot()`, graphical parameters such as `main`; not used
#'        by `print()` and `as.data.frame()`.
#'
#' @return `x`, invisibly; `as.data.frame()` gives the selected features: a
#'   data frame with `block`, `component`, `feature` and `weight`.
#'
#' @references
#' González, I., Lê Cao, K.-A., Davis, M. J., & Déjean, S. (2012).
#' Visualising associations between paired 'omics' data sets. *BioData
#' Mining*, 5, 19. \doi{10.1186/1756-0381-5-19}
#'
#' @seealso [diablo()]
#'
#' @export
#' @examples
#'     set.seed(1)
#'     grp   <- rep(c('a', 'b', 'c'), each = 15)
#'     micro <- matrix(rpois(45 * 30, 5), 45, 30,
#'                     dimnames = list(paste0('s', 1:45), paste0('taxon', 1:30)))
#'     micro[grp == 'b', 1:3] <- micro[grp == 'b', 1:3] + 8
#'     metab <- matrix(rnorm(45 * 20), 45, 20,
#'                     dimnames = list(paste0('s', 1:45), paste0('m', 1:20)))
#'     metab[grp == 'c', 1:2] <- metab[grp == 'c', 1:2] + 2
#'     metab[, 3] <- micro[, 1] / 4 + rnorm(45)
#'
#'     res <- diablo(list(micro = micro, metab = metab), grp,
#'                   n_features = list(micro = 6, metab = 4))
#'     plot(res)
#'     plot(res, type = 'diablo')
#'     plot(res, type = 'variables')
#'     plot(res, type = 'loadings')
#'     plot(res, type = 'circos', cutoff = 0.5)
#'     as.data.frame(res)
plot.ecodive_diablo <- function (
    x, type = 'samples', axes = c(1, 2), axis = NULL, blocks = NULL,
    cutoff = 0.7, legend = 'topright', col = NULL, ... ) {

  type <- splsda_match(type, 'type', c('samples', 'diablo', 'variables', 'loadings', 'circos'))
  pos  <- plot_legend_pos(legend)
  sc   <- x$scores
  bn   <- names(sc)
  k    <- ncol(sc[[1]])
  if (k == 0) stop('`x` has no components to plot.', call. = FALSE)

  if (is.null(blocks)) use <- bn
  else {
    use <- if (is.numeric(blocks)) bn[blocks] else blocks
    if (!length(use) || anyNA(use) || !all(use %in% bn))
      stop(sprintf('`blocks` must name blocks of `x` (%s).', name_list(bn)), call. = FALSE)
    use <- unique(use)
  }

  args  <- list(...)
  title <- if (is.null(args$main)) display_title(x) else args$main
  args$main <- NULL
  grp   <- attr(sc[[1]], 'groups')
  lev   <- levels(grp)
  gcol  <- if (!is.null(col) && type %in% c('samples', 'diablo', 'loadings')) rep_len(col, length(lev))
           else grDevices::hcl.colors(max(length(lev), 2L), 'Dark 3')[seq_along(lev)]
  bcol  <- if (!is.null(col) && type %in% c('variables', 'circos')) rep_len(col, length(bn))
           else grDevices::hcl.colors(max(length(bn), 3L), 'Set 2')[seq_along(bn)]
  names(bcol) <- bn

  ax1 <- function (a, what) {
    if (is.null(a)) a <- 1L
    if (!is.numeric(a) || length(a) != 1 || !is.finite(a) || a %% 1 != 0 || a < 1 || a > k)
      stop(sprintf('`axis` must be a component number from 1 to %d.', k), call. = FALSE)
    as.integer(a)
  }

  if (type == 'samples') {
    if (k > 1 && (!is.numeric(axes) || length(axes) != 2 || any(!axes %in% seq_len(k))))
      stop(sprintf('`axes` must be two component numbers from 1 to %d.', k), call. = FALSE)
    op <- graphics::par(mfrow = grDevices::n2mfrow(length(use)), oma = c(0, 0, 2, 0))
    on.exit(graphics::par(op))
    for (b in use) {
      s <- sc[[b]]
      do.call(graphics::plot, c(list(
        s, axes = axes, legend = if (b == use[[1]]) legend else NULL,
        col = if (is.null(col)) NULL else gcol, main = b ), args))
    }
    graphics::mtext(title, outer = TRUE, font = 2, cex = 1.2)
    return (invisible(x))
  }

  if (type == 'diablo') {
    a  <- ax1(axis)
    Q  <- length(use)
    if (Q < 2) stop('`type = "diablo"` needs at least two blocks.', call. = FALSE)
    op <- graphics::par(mfrow = c(Q, Q), mar = c(1.5, 1.5, 0.5, 0.5), oma = c(1, 1, 3, 1))
    on.exit(graphics::par(op))
    pc <- gcol[as.integer(grp)]
    for (i in seq_len(Q)) for (j in seq_len(Q)) {
      ti <- unclass(sc[[use[[i]]]])[, a]
      tj <- unclass(sc[[use[[j]]]])[, a]
      if (i == j) {
        graphics::plot.new()
        graphics::text(0.5, 0.5, use[[i]], cex = 1.3, font = 2)
      }
      else if (i < j) {
        do.call(graphics::plot, c(list(tj, ti, col = pc, pch = 16, xlab = '', ylab = '', cex = 0.8), args))
      }
      else {
        graphics::plot.new()
        r <- x$correlation[use[[i]], use[[j]], a]
        graphics::text(0.5, 0.5, sprintf('%.2f', r), cex = 1 + abs(r))
      }
    }
    graphics::mtext(sprintf('%s: component %d', title, a), outer = TRUE, font = 2, cex = 1.1)
    if (!is.null(pos)) {
      graphics::par(fig = c(0, 1, 0, 1), oma = c(0, 0, 0, 0), mar = c(0, 0, 0, 0), new = TRUE)
      graphics::plot.new()
      plot_legend(pos, lev, gcol, pch = 16)
    }
    return (invisible(x))
  }

  if (type == 'variables') {
    if (k < 2) stop('`type = "variables"` needs at least two components.', call. = FALSE)
    if (!is.numeric(axes) || length(axes) != 2 || any(!axes %in% seq_len(k)))
      stop(sprintf('`axes` must be two component numbers from 1 to %d.', k), call. = FALSE)
    th <- seq(0, 2 * pi, length.out = 200)
    do.call(graphics::plot, c(list(
      0, 0, type = 'n', xlim = c(-1, 1), ylim = c(-1, 1), asp = 1,
      xlab = colnames(sc[[1]])[[axes[[1]]]], ylab = colnames(sc[[1]])[[axes[[2]]]],
      main = title ), args))
    graphics::lines(cos(th), sin(th), col = 'grey60')
    graphics::lines(0.5 * cos(th), 0.5 * sin(th), col = 'grey80', lty = 2)
    graphics::abline(h = 0, v = 0, col = 'grey85')
    for (b in use) {
      fc <- attr(sc[[b]], 'feature_cor')
      graphics::text(fc[, axes[[1]]], fc[, axes[[2]]], rownames(fc), col = bcol[[b]], cex = 0.7)
    }
    plot_legend(pos, use, bcol[use], pch = 15)
    return (invisible(x))
  }

  if (type == 'loadings') {
    a  <- ax1(axis)
    op <- graphics::par(mfrow = grDevices::n2mfrow(length(use)), oma = c(0, 0, 2, 0),
                        mar = c(3, 7, 2, 1))
    on.exit(graphics::par(op))
    for (b in use) {
      s   <- sc[[b]]
      w   <- attr(s, 'weights')[, a]
      sel <- attr(s, 'selected')[[a]]
      ii  <- if (is.character(sel)) match(sel, rownames(attr(s, 'weights'))) else sel
      gm  <- attr(s, 'group_means')
      gmi <- gm[match(as.character(sel), rownames(gm)), , drop = FALSE]
      top <- max.col(gmi, ties.method = 'first')
      ord <- rev(seq_along(sel))
      graphics::barplot(
        w[ii][ord], names.arg = as.character(sel)[ord], horiz = TRUE, las = 1,
        col = gcol[top][ord], border = NA, cex.names = 0.7, main = b )
    }
    graphics::mtext(sprintf('%s: component %d', title, a), outer = TRUE, font = 2, cex = 1.1)
    if (!is.null(pos)) {
      graphics::par(fig = c(0, 1, 0, 1), oma = c(0, 0, 0, 0), mar = c(0, 0, 0, 0), new = TRUE)
      graphics::plot.new()
      plot_legend(pos, lev, gcol, pch = 15)
    }
    return (invisible(x))
  }

  # Circos.
  comps <- if (is.null(axis)) seq_len(k) else {
    if (!is.numeric(axis) || any(!axis %in% seq_len(k)))
      stop(sprintf('`axis` must be component numbers from 1 to %d.', k), call. = FALSE)
    unique(as.integer(axis)) }
  if (!is.numeric(cutoff) || length(cutoff) != 1 || !is.finite(cutoff) || cutoff < 0 || cutoff > 1)
    stop('`cutoff` must be a number between 0 and 1.', call. = FALSE)
  S <- diablo_similarity(x, use, comps)
  ff <- attr(S, 'block')
  nf <- length(ff)

  graphics::plot.new()
  do.call(graphics::plot.window, list(xlim = c(-1.3, 1.3), ylim = c(-1.3, 1.3), asp = 1))
  graphics::title(main = title)

  # Feature angles: blocks in order, with a gap between blocks.
  gap  <- 0.15
  nb   <- length(use)
  step <- (2 * pi - nb * gap) / nf
  ang  <- numeric(nf); a0 <- pi / 2; i0 <- 0
  for (b in use) {
    ib <- which(ff == b)
    ang[ib] <- a0 - (seq_along(ib) - 0.5) * step
    th <- seq(a0, a0 - length(ib) * step, length.out = 50)
    graphics::lines(cos(th), sin(th), col = bcol[[b]], lwd = 8, lend = 1)
    mid <- a0 - length(ib) * step / 2
    graphics::text(1.22 * cos(mid), 1.22 * sin(mid), b, font = 2, col = bcol[[b]])
    a0 <- a0 - length(ib) * step - gap
  }
  for (i in seq_len(nf))
    graphics::text(1.06 * cos(ang[[i]]), 1.06 * sin(ang[[i]]), rownames(S)[[i]], cex = 0.5,
                   srt = if (cos(ang[[i]]) >= 0) ang[[i]] * 180 / pi else ang[[i]] * 180 / pi + 180,
                   adj = c(if (cos(ang[[i]]) >= 0) 0 else 1, 0.5))

  li <- which(abs(S) >= cutoff & upper.tri(S) & outer(ff, ff, '!='), arr.ind = TRUE)
  for (e in seq_len(nrow(li))) {
    i <- li[e, 1]; j <- li[e, 2]
    graphics::xspline(
      c(0.95 * cos(ang[[i]]), 0, 0.95 * cos(ang[[j]])),
      c(0.95 * sin(ang[[i]]), 0, 0.95 * sin(ang[[j]])),
      shape = c(0, 1, 0), open = TRUE, border = network_sign_col(S[i, j]),
      lwd = 1 + 2 * (abs(S[i, j]) - cutoff) / max(1 - cutoff, 1e-9) )
  }
  plot_legend(pos, c('positive', 'negative'), network_sign_col(c(1, -1)), pch = NA, lty = 1)
  invisible(x)
}


# The circos similarity of the features selected on components `comps` of
# blocks `use`: sum over comps of the products of their correlations with
# their own blocks' components (stored at fit time). Attribute `block`.
diablo_similarity <- function (x, use, comps) {
  rows <- lapply(use, function (b) {
    s   <- x$scores[[b]]
    fc  <- attr(s, 'feature_cor')
    sel <- unique(unlist(lapply(comps, function (h) as.character(attr(s, 'selected')[[h]]))))
    fc[match(sel, rownames(fc)), comps, drop = FALSE]
  })
  blk <- rep(use, vapply(rows, nrow, integer(1)))
  F   <- do.call(rbind, rows)
  S   <- F %*% t(F)
  attr(S, 'block') <- blk
  S
}



#------------------------------------------------------------------------------
# print() and plot() of diablo_tune()
#------------------------------------------------------------------------------

#' @rdname diablo_tune
#' @param x  An `ecodive_diablo_tune` result.
#' @param ...  For `plot()`, arguments for [graphics::plot.default()] (such
#'   as `main`); not used by `print()`.
#' @export
print.ecodive_diablo_tune <- function (x, ...) {

  R    <- nrow(x$error_repeats)
  H    <- ncol(x$error_repeats)
  meas <- if (attr(x, 'measure') == 'ber') 'balanced error rate' else 'overall error rate'
  nf   <- max(x$folds[, 1])

  cat(sprintf(
    'DIABLO tuning: %d component%s, %d folds, %d repeat%s; %s, "%s" prediction, %s vote\n',
    H, if (H == 1) '' else 's', nf, R, if (R == 1) '' else 's',
    meas, attr(x, 'prediction'), attr(x, 'vote') ))

  bn  <- names(x$n_features)
  err <- x$error
  tab <- data.frame(component = colnames(x$error_repeats), check.names = FALSE)
  for (b in bn) tab[[b]] <- unname(x$n_features[[b]])
  best <- vapply(seq_len(H), function (h) {
    e  <- err[err$component == h, , drop = FALSE]
    ok <- Reduce(`&`, lapply(bn, function (b) e[[b]] == x$n_features[[b]][[h]]))
    which(err$component == h)[which(ok)[[1]]]
  }, integer(1))
  tab$error    <- sprintf('%.3f', err$error[best])
  tab$error_sd <- ifelse(is.na(err$error_sd[best]), '', sprintf('%.3f', err$error_sd[best]))
  print(tab, row.names = FALSE, right = FALSE)
  if (is.na(x$n_axes)) cat('Number of components: not chosen (fewer than 3 repeats)\n')
  else cat(sprintf('Number of components: %d\n', x$n_axes))
  invisible(x)
}


#' @rdname diablo_tune
#' @export
plot.ecodive_diablo_tune <- function (x, ...) {

  err  <- x$error
  bn   <- names(x$n_features)
  args <- list(...)
  H    <- ncol(x$error_repeats)
  col  <- grDevices::hcl.colors(max(H, 2), 'Dark 3')[seq_len(H)]
  lab  <- do.call(paste, c(lapply(bn, function (b) err[[b]]), sep = '_'))
  m    <- max(tabulate(err$component))
  same <- all(vapply(seq_len(H), function (h)
    identical(lab[err$component == h], lab[err$component == 1]), logical(1)))
  hi   <- err$error + ifelse(is.na(err$error_sd), 0, err$error_sd)
  lo   <- err$error - ifelse(is.na(err$error_sd), 0, err$error_sd)

  defaults <- list(
    x = c(1, m), y = range(c(lo, hi), na.rm = TRUE), type = 'n',
    xaxt = if (same) 'n' else 's',
    xlab = paste0('Features (', paste(bn, collapse = '_'), ')'),
    ylab = if (attr(x, 'measure') == 'ber') 'Balanced error rate' else 'Error rate',
    main = 'DIABLO tuning' )
  do.call(graphics::plot, utils::modifyList(defaults, args))
  if (same)
    graphics::axis(1, at = seq_len(m), labels = lab[err$component == 1], las = 2, cex.axis = 0.7)

  for (h in seq_len(H)) {
    i <- which(err$component == h)
    graphics::lines(seq_along(i), err$error[i], col = col[[h]], type = 'b', pch = 1)
    if (any(!is.na(err$error_sd[i])))
      graphics::segments(seq_along(i), lo[i], seq_along(i), hi[i], col = col[[h]])
    ok <- Reduce(`&`, lapply(bn, function (b) err[[b]][i] == x$n_features[[b]][[h]]))
    b1 <- which(ok)[[1]]
    graphics::points(b1, err$error[i][[b1]], col = col[[h]], pch = 19)
  }
  graphics::legend(
    'topright', legend = colnames(x$error_repeats), col = col, lty = 1, pch = 19, bty = 'n' )
  invisible(x)
}
