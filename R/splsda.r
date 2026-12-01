# Copyright (c) 2026 ecodive authors
# Licensed under the MIT License: https://opensource.org/license/mit



#' Sparse Partial Least Squares Discriminant Analysis (sPLS-DA)
#'
#' Supervised ordination that selects features: the components of a
#' (normalized) count table that best separate known groups, each built
#' from a chosen number of features only. Sparse PLS-DA (Lê Cao et al.
#' 2011) is [plsda()] with an L1 penalty on each component's feature
#' weights, so the features it keeps are the ones that discriminate the
#' groups. Gives the same results as `mixOmics::splsda()`, computed
#' straight from sparse input without forming any dense table.
#'
#' @inherit pseudocount_section
#' @inheritParams plsda
#'
#' @param n_features  The number of features each component keeps
#'        (`mixOmics`' `keepX`): one whole number for every component, or
#'        one per component. Values above the number of features keep them
#'        all (and then the component is [plsda()]'s). Default: `10`.
#'
#' @param n_axes   The number of components to return. Default: `2`, or
#'        the length of `n_features` when it gives one value per component.
#'        Reduced to \eqn{n - 1} for \eqn{n} samples, or to the number of
#'        features, if fewer; and, with a warning, to the number of
#'        components that the table can fit (see [plsda()]).
#'
#' @param max_iters  The most iterations to run for each component
#'        (`mixOmics`' `max.iter`, which allows one more). Default: `500`.
#'
#' @param tol   The iterations for a component stop once the squared change
#'        in its (unit-length) weights is below `tol` (`mixOmics`' `tol`).
#'        Default: `1e-6`.
#'
#' @return A numeric matrix with one row per sample and one column per
#'   component, named `"sPLSDA1"`, `"sPLSDA2"`, etc., of class
#'   `ecodive_splsda` (for [predict()][predict.ecodive_splsda]) as well as
#'   `ecodive_ord` (see "Ordination result" below). The values are the X
#'   scores (`mixOmics`' `variates$X`). Attributes, as [plsda()]'s:
#'
#'   * `method`: `"splsda"`.
#'   * `eig`, `prop`, `trace`: the variance of the table each component
#'     explains, its proportion of the total (`mixOmics`' `prop_expl_var$X`),
#'     and the total, as for [plsda()].
#'   * `loadings`: the X loadings (one row per feature, one column per
#'     component). They are not sparse.
#'   * `weights`: the X weights, unit-length columns that are zero except
#'     for the features each component keeps (`mixOmics`' `loadings$X`).
#'   * `y_loadings`, `vip`, `groups`, `centroids`: as for [plsda()].
#'
#'   Then:
#'
#'   * `selected`: a list with one element per component: the features it
#'     keeps (names, or positions when the features have no names), ordered
#'     by decreasing absolute weight (`mixOmics::selectVar()`).
#'   * `n_iters`: the iterations run for each component.
#'   * `center`, `scale`: each feature's mean and standard deviation in the
#'     normalized table (`scale` only with `scale = TRUE`; 0 for constant
#'     features), and `norm` and `pseudocount`: the normalization. These
#'     are what [predict()][predict.ecodive_splsda] needs to place new
#'     samples.
#'
#' @details
#'
#' **Method**
#'
#' As for [plsda()], let \eqn{X_a} and \eqn{Y_a} be what is left of the
#' centred (and scaled) table and dummy matrix of the groups before
#' component \eqn{a}, and \eqn{M = X_a^T Y_a}. Sparse PLS (Lê Cao et al.
#' 2008) starts from the top singular vectors \eqn{u} and \eqn{v} of
#' \eqn{M} (PLS-DA's weights) and alternates
#'
#' * \eqn{u \leftarrow S(M v) / |S(M v)|}{u <- S(Mv) / |S(Mv)|}, where
#'   \eqn{S} soft-thresholds each element, \eqn{S(z)_j =
#'   \mathrm{sign}(z_j) \max(|z_j| - \lambda, 0)}{S(z)_j = sign(z_j)
#'   max(|z_j| - lambda, 0)}, with \eqn{\lambda} chosen so that
#'   `n_features` features stay non-zero;
#' * \eqn{v \leftarrow M^T u / |M^T u|}{v <- M'u / |M'u|} (the groups are
#'   not penalized);
#'
#' until the squared change in \eqn{u} is below `tol`, at most `max_iters`
#' times (with a warning if it doesn't settle). The weights are
#' \eqn{w = u}; scores, loadings and the deflation of both tables are then
#' [plsda()]'s (regression mode, as `mixOmics::splsda()`; Lê Cao et al.
#' 2011). \eqn{\lambda} is the largest \eqn{|(Mv)_j|} of the features
#' dropped: the features kept are those whose \eqn{|(Mv)_j|} is at least the
#' `n_features`-th largest, so features tied at that value are all kept
#' (as by `mixOmics::splsda()`), and a component can keep more than
#' `n_features` when features are tied (such as identical columns).
#'
#' With `n_features` at least the number of features, nothing is
#' thresholded and the result is [plsda()]'s.
#'
#' **Choosing `n_features` and `n_axes`**
#'
#' [splsda_tune()] chooses both by cross-validation, and estimates how
#' well the model classifies new samples. As for any supervised ordination,
#' the plot separates the groups whether or not they differ; see
#' [plsda()]'s "Validate the separation".
#'
#' **Matching mixOmics**
#'
#' `splsda()` gives the same scores, weights (`loadings$X`), selected
#' features (`selectVar()`) and explained variance (`prop_expl_var$X`) as
#' `mixOmics::splsda(X, Y, ncomp, keepX)` with the same `scale`, `tol` and
#' `max.iter`, fitted to the normalized table, up to the signs of the
#' components: the same iterations from the same start. Its loadings and
#' Y loadings are those of the PLS model, as for [plsda()].
#'
#' **Same names in other packages**
#'
#' `mixOmics::splsda()` shares its name with ecodive's `splsda()`, and
#' whichever package was attached last masks the other's. Write
#' `ecodive::splsda()`, or use [count_ord()], which always runs ecodive's,
#' to be sure.
#'
#' **Component signs and reproducibility**
#'
#' As for [plsda()]: each component is flipped so that its largest score in
#' absolute value is positive. Results are identical from run to run and
#' for any number of `cpus`.
#'
#' @references
#' Lê Cao, K.-A., Boitard, S., & Besse, P. (2011). Sparse PLS discriminant
#' analysis: biologically relevant feature selection and graphical displays
#' for multiclass problems. *BMC Bioinformatics*, 12, 253.
#' \doi{10.1186/1471-2105-12-253}
#'
#' Lê Cao, K.-A., Rossouw, D., Robert-Granié, C., & Besse, P. (2008). A
#' sparse PLS for variable selection when integrating omics data.
#' *Statistical Applications in Genetics and Molecular Biology*, 7(1), 35.
#' \doi{10.2202/1544-6115.1390}
#'
#' Rohart, F., Gautier, B., Singh, A., & Lê Cao, K.-A. (2017). mixOmics: an
#' R package for 'omics feature selection and multiple data integration.
#' *PLoS Computational Biology*, 13(11), e1005752.
#' \doi{10.1371/journal.pcbi.1005752}
#'
#' @inheritSection ordination_section Ordination result
#' @inheritSection documentation Input Types
#'
#' @seealso [splsda_tune()], [predict.ecodive_splsda()], [plsda()],
#'   [oplsda()], [permanova()], [count_ord()]
#'
#' @export
#' @examples
#'     # Sparse PLS-DA of iris, as if its measurements were counts.
#'     counts <- round(iris[, 1:4] * 10)
#'     ord    <- splsda(counts, 'Species', iris, n_features = c(2, 1))
#'     ord
#'     plot(ord)
#'     attr(ord, 'selected')
#'
#'     # CLR-transformed microbiome counts, 5 features per component.
#'     grp <- rep(c('a', 'b'), length.out = nrow(ex_counts))
#'     ord <- splsda(ex_counts, grp, n_features = 5, norm = 'clr', pseudocount = 1)
#'     attr(ord, 'selected')
#'     plot(ord, type = 'rank')
#'
splsda <- function (
    counts, groups, data = NULL, n_features = 10L, margin = 1L,
    norm = 'none', pseudocount = NULL, scale = TRUE, n_axes = 2L,
    max_iters = 500L, tol = 1e-6, cpus = n_cpus() ) {

  if (missing(groups)) groups <- NULL

  validate_counts()
  validate_norm()
  validate_pseudocount()
  validate_margin()
  validate_cpus()

  nf <- splsda_n_features(n_features)
  if (missing(n_axes) && length(nf) > 1) n_axes <- length(nf)
  k  <- ord_k(n_axes)
  if (length(nf) != 1 && length(nf) != k)
    stop(sprintf(
      '`n_features` has %d values; give one, or one per component (`n_axes` = %d).',
      length(nf), k ), call. = FALSE )

  splsda_flag(scale, 'scale')
  max_iters <- splsda_whole(max_iters, 'max_iters', 1)
  if (!is.numeric(tol) || length(tol) != 1 || !is.finite(tol) || tol <= 0)
    stop('`tol` must be a number greater than 0.', call. = FALSE)

  sh <- splsda_shape(counts, margin)
  n  <- sh$n
  p  <- sh$p
  dn <- sh$dn

  grp <- splsda_groups(groups, data, n, dn[[1]])
  lev <- levels(grp)
  y   <- splsda_dummy(grp, scale)$y

  k_max <- min(k, n - 1L, p)
  keep  <- as.integer(pmin(rep_len(nf, k), p))[seq_len(k_max)]

  res <- .Call(
    C_splsda, counts, margin, norm, pseudocount, scale, y, keep,
    max_iters, as.double(tol), cpus )

  kk <- ncol(res$scores)
  if (kk < k_max)
    warning(sprintf(
      paste(
        'only %d of the first %d components could be fitted:',
        'the rest of the table has no covariance with `groups`' ),
      kk, k_max ), call. = FALSE )

  if (!all(res$converged))
    warning(sprintf(
      'component%s %s did not converge in %d iterations (`max_iters`).',
      if (sum(!res$converged) > 1) 's' else '',
      paste(which(!res$converged), collapse = ', '), max_iters ), call. = FALSE )

  axes <- if (kk > 0) paste0('sPLSDA', seq_len(kk)) else NULL
  w    <- res$weights

  # VIP, as plsda()'s.
  ssy <- colSums(res$scores^2) * colSums(res$y_loadings^2)
  num <- w^2 * rep(ssy, each = p)
  for (a in seq_len(kk)[-1]) num[, a] <- num[, a - 1L] + num[, a]
  vip <- sqrt(p * sweep(num, 2L, cumsum(ssy), '/'))

  centroids <- rowsum(res$scores, grp, reorder = TRUE) / as.vector(table(grp))

  # Each component's features, by decreasing |weight|.
  fid <- if (is.null(dn[[2]])) seq_len(p) else dn[[2]]
  selected <- lapply(seq_len(kk), function (a) {
    wa <- w[, a]
    i  <- which(wa != 0)
    fid[i[order(-abs(wa[i]), i, method = 'radix')]]
  })
  names(selected) <- axes

  feat <- list(dn[[2]], axes)
  dimnames(res$loadings)   <- feat
  dimnames(w)              <- feat
  dimnames(vip)            <- feat
  dimnames(res$y_loadings) <- list(lev, axes)
  dimnames(centroids)      <- list(lev, axes)
  if (!is.null(dn[[1]])) names(grp) <- dn[[1]]

  center <- res$center
  names(center) <- dn[[2]]
  sds <- NULL
  if (scale) {
    sds <- ifelse(res$weight > 0, 1 / res$weight, 0)
    names(sds) <- dn[[2]]
  }

  trace <- res$total / (n - 1)

  out <- ord_result(
    res$scores, 'splsda', dn[[1]], prefix = 'sPLSDA',
    eig         = res$eig,
    prop        = if (trace > 0) res$eig / trace else res$eig,
    trace       = trace,
    loadings    = res$loadings,
    weights     = w,
    y_loadings  = res$y_loadings,
    vip         = vip,
    groups      = grp,
    centroids   = centroids,
    selected    = selected,
    n_iters     = res$n_iters,
    center      = center,
    scale       = sds,
    norm        = NORM_NAMES[[norm + 1L]],
    pseudocount = pseudocount )

  class(out) <- c('ecodive_splsda', class(out))
  out
}



#' Predict the Groups of New Samples from an sPLS-DA
#'
#' Places new samples on the components of an [splsda()] fit and assigns
#' each to a group, by one of `mixOmics`' prediction distances.
#'
#' @param object  An [splsda()] result.
#'
#' @param counts  The new samples' table, with the same features as the
#'        fit's, in any of the types [splsda()] takes. Features are matched
#'        by name (in any order) when both have names, else by position.
#'        Features of the fit that are missing count as 0 (with a warning),
#'        and others are ignored. Normalized as the fit's table was.
#'
#' @param margin  The margin containing samples in `counts`: `1` if samples
#'        are rows, `2` if they are columns. Default: `1`.
#'
#' @param n_axes  How many of the fit's components to use. Default: all.
#'
#' @param prediction  How to assign a group (`mixOmics`' `dist`; see
#'        "Details"): `"max"` (`max.dist`), `"centroids"`
#'        (`centroids.dist`) or `"mahalanobis"` (`mahalanobis.dist`).
#'        Default: `"max"`.
#'
#' @param type  What to return: `"class"` (the predicted group), `"scores"`
#'        (the new samples' scores) or `"dummy"` (the predicted dummy
#'        matrix). Default: `"class"`.
#'
#' @param cpus  How many threads to use for normalizing `counts`.
#'
#' @param ...   Not used.
#'
#' @return For `type = "class"`, a factor with the fit's groups as levels,
#'   one value per new sample (named by sample); `NA` where two groups tie
#'   exactly under `"mahalanobis"`. For `"scores"`, a matrix
#'   with one row per new sample and one column per component. For
#'   `"dummy"`, a matrix with one row per new sample and one column per
#'   group.
#'
#' @details
#' The new samples are normalized as the fit's table, then centred and
#' scaled by the fit's feature means and standard deviations (attributes
#' `center` and `scale`). Their scores are \eqn{T = X W (P^T W)^{-1}}, for
#' the fit's weights \eqn{W} and loadings \eqn{P}, so that the fit's own
#' samples get their own scores back. Then (Rohart et al. 2017, S1 Text):
#'
#' * `"max"`: the predicted dummy matrix is \eqn{T Q^T}, for Y loadings
#'   \eqn{Q}, unscaled and uncentred back to the dummy matrix's scale; each
#'   sample's group is its largest column.
#' * `"centroids"`: the group whose centroid (the mean score of its samples
#'   in the fit) is nearest, in Euclidean distance.
#' * `"mahalanobis"`: `mixOmics`' Mahalanobis rule. With \eqn{S} the
#'   pooled within-group covariance of the fit's scores (each sample centred
#'   on its group's centroid, divided by the number of samples) and
#'   \eqn{\delta_k = t - G_k} for centroids \eqn{G_k}: with one component,
#'   the group with the smallest \eqn{\delta_k^2 / S}; with more, the group
#'   with the smallest \eqn{\sum_j (\delta_k^T S^{-1} \delta_j)^2}{sum_j
#'   (delta_k' S^-1 delta_j)^2}, which is not the usual Mahalanobis
#'   distance \eqn{\delta_k^T S^{-1} \delta_k} (though with two groups it
#'   picks the same group). An exact tie gives no group (`NA`), and a
#'   singular \eqn{S} is an error, as in `mixOmics`.
#'
#' All three give the same groups (and `"max"` the same predicted values) as
#' `mixOmics`' `predict()` with `max.dist`, `centroids.dist` and
#' `mahalanobis.dist`.
#'
#' `norm` must be one that treats each sample on its own (`"none"`,
#' `"percent"`, `"chord"`, `"hellinger"`, `"binary"`, `"clr"`, `"rclr"` or
#' `"log"`), so that new samples are normalized as the fit's were.
#'
#' @references
#' Rohart, F., Gautier, B., Singh, A., & Lê Cao, K.-A. (2017). mixOmics: an
#' R package for 'omics feature selection and multiple data integration.
#' *PLoS Computational Biology*, 13(11), e1005752.
#' \doi{10.1371/journal.pcbi.1005752}
#'
#' @seealso [splsda()], [splsda_tune()]
#'
#' @export
#' @examples
#'     counts <- round(iris[, 1:4] * 10)
#'     train  <- seq(1, 150, by = 2)
#'     fit    <- splsda(counts[train, ], iris$Species[train], n_features = 2)
#'     pred   <- predict(fit, counts[-train, ])
#'     table(pred, iris$Species[-train])
#'
predict.ecodive_splsda <- function (
    object, counts, margin = 1L, n_axes = NULL, prediction = 'max',
    type = 'class', cpus = n_cpus(), ... ) {

  if (missing(counts)) stop('`counts` (the new samples) is required.', call. = FALSE)
  prediction <- splsda_match(prediction, 'prediction', c('max', 'centroids', 'mahalanobis'))
  type       <- splsda_match(type, 'type', c('class', 'scores', 'dummy'))

  validate_counts()
  validate_margin()
  validate_cpus()

  att  <- attributes(object)
  nm   <- att$norm
  if (is.null(nm) || is.null(att$weights) || is.null(att$center))
    stop('`object` must be an splsda() result.', call. = FALSE)
  splsda_local_norm(nm)

  w    <- att$weights
  P    <- att$loadings
  kk   <- ncol(w)
  if (kk == 0) stop('`object` has no components.', call. = FALSE)
  h    <- if (is.null(n_axes)) kk else splsda_whole(n_axes, 'n_axes', 1)
  if (h > kk)
    stop(sprintf('`n_axes` (%d) is more than the fit\'s %d components.', h, kk), call. = FALSE)

  feats <- rownames(w)
  p     <- nrow(w)

  # The new table, as triplets on the fit's features.
  sh <- splsda_shape(counts, margin)
  if (is.null(feats) || is.null(sh$dn[[2]])) {
    if (sh$p != p)
      stop(sprintf(
        '`counts` has %d features, but the fit has %d; give both feature names.',
        sh$p, p ), call. = FALSE )
    col <- seq_len(p)
  }
  else {
    col <- match(sh$dn[[2]], feats)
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
  Ws  <- w[, seq_len(h), drop = FALSE] %*%
    solve(crossprod(P[, seq_len(h), drop = FALSE], w[, seq_len(h), drop = FALSE]))
  Ws  <- unname(Ws)
  storage.mode(Ws) <- 'double'

  norm <- match(nm, NORM_NAMES) - 1L
  pc   <- att$pseudocount
  scores <- .Call(
    C_splsda_project, stm, 1L, norm, as.double(pc), as.double(att$center),
    as.double(wf), Ws, cpus )
  if (!all(is.finite(scores)))
    stop('The normalized `counts` contain NA, NaN, or infinite values.', call. = FALSE)
  dimnames(scores) <- list(sh$dn[[1]], colnames(object)[seq_len(h)])

  if (type == 'scores') return (scores)

  grp <- att$groups
  ys  <- splsda_dummy(grp, !is.null(sds))
  if (type == 'dummy') {
    yh <- splsda_dummy_pred(scores, att$y_loadings[, seq_len(h), drop = FALSE], ys)
    dimnames(yh) <- list(sh$dn[[1]], levels(grp))
    return (yh)
  }

  tr_scores <- unclass(object)[, seq_len(h), drop = FALSE]
  cls <- splsda_classify(
    scores, tr_scores, att$y_loadings[, seq_len(h), drop = FALSE], grp, ys, prediction )
  out <- factor(levels(grp)[cls], levels = levels(grp))
  names(out) <- sh$dn[[1]]
  out
}



#' Choose sPLS-DA's Number of Features and Components by Cross-Validation
#'
#' Estimates by repeated, stratified cross-validation how well an
#' [splsda()] model classifies new samples, for each number of features
#' in a grid, one component at a time, and chooses the number of features
#' for each component and the number of components (as
#' `mixOmics::tune.splsda()`; Rohart et al. 2017).
#'
#' @inheritParams splsda
#'
#' @param n_features  The numbers of features to try (`mixOmics`'
#'        `test.keepX`): a vector of whole numbers, tried for every
#'        component, or a list with one such vector per component (a
#'        single number fixes that component, as `mixOmics`'
#'        `already.tested.X`). Values above the number of features become
#'        it. Default: `c(5, 10, 15, 20, 30, 50)`.
#'
#' @param n_axes  The number of components to tune. Default: the number of
#'        groups (Rohart et al. found one fewer usually enough), or the
#'        length of `n_features` when it is a list.
#'
#' @param prediction  How to assign each held-out sample to a group:
#'        `"max"`, `"centroids"` or `"mahalanobis"` (see
#'        [predict.ecodive_splsda()]). Default: `"max"`.
#'
#' @param measure  The error to minimize: `"ber"`, the balanced error rate
#'        (the mean over the groups of the share of each group's samples
#'        misclassified), or `"overall"`, the share of all samples
#'        misclassified. Default: `"ber"`.
#'
#' @param n_folds  The number of folds. Each repeat splits the samples into
#'        `n_folds` folds with about the same share of each group (stratified;
#'        drawn with `seed`). `n_folds` equal to the number of samples is
#'        leave-one-out cross-validation, which is run once whatever
#'        `n_repeats`. Default: `5`.
#'
#' @param folds  The folds instead: a vector with each sample's fold (any
#'        labels), or a column name of `data`, for one repeat; or a matrix
#'        with one row per sample and one column per repeat. Overrides
#'        `n_folds`, `n_repeats` and `seed`. Default: `NULL`.
#'
#' @param n_repeats  How many times to repeat the cross-validation with new
#'        folds (`mixOmics`' `nrepeat`). At least 3 are needed to choose the
#'        number of components. Default: `10`.
#'
#' @param alpha  The significance level of the t-tests that choose the
#'        number of components. Default: `0.01`.
#'
#' @param seed  An integer seed for the folds. Default: `0`.
#'
#' @return A list of class `ecodive_splsda_tune`:
#'
#'   \item{`error`}{A data frame with one row per component and number of
#'     features tried: `component`, `n_features`, `error` (the mean over
#'     repeats of the cross-validated error) and `error_sd` (its standard
#'     deviation over repeats; `NA` for one repeat).}
#'   \item{`n_features`}{The chosen number of features for each component:
#'     the one with the smallest mean error (the fewest features, on ties),
#'     given those chosen for the components before it.}
#'   \item{`n_axes`}{The chosen number of components (see "Details"), or
#'     `NA` with fewer than 3 repeats.}
#'   \item{`error_repeats`}{The error of each repeat (rows) with the chosen
#'     numbers of features, for 1, 2, ... components (columns).}
#'   \item{`error_class`}{The error rate of each group (rows) with the
#'     chosen numbers of features, for 1, 2, ... components (columns), the
#'     mean over repeats.}
#'   \item{`folds`}{Each sample's fold (rows) in each repeat (columns).}
#'
#'   Attributes `method` (`"splsda_tune"`), `prediction`, `measure` and
#'   `alpha`.
#'
#' @details
#'
#' **Cross-validation**
#'
#' For component \eqn{h}, each number of features in its grid is tried
#' with the numbers already chosen for components \eqn{1, \ldots, h - 1}:
#' for each repeat and fold, [splsda()] with \eqn{h} components is fitted to
#' the other folds (normalized, centred and scaled on their own), the
#' held-out samples are assigned to groups with
#' [predict()][predict.ecodive_splsda] (`prediction`), and the error
#' (`measure`) of the repeat is measured over all samples' predictions. The
#' number of features with the smallest mean error over repeats is chosen.
#' This is `mixOmics::tune.splsda()`'s procedure: given the same folds, the
#' errors are the same, for every `prediction` and `measure`. A sample
#' predicted as no group (a `"mahalanobis"` tie) counts as misclassified.
#'
#' **The number of components**
#'
#' As `mixOmics::tune.splsda()` (Rohart et al. 2017): starting from one
#' component, each further component \eqn{h} is compared with the best so
#' far, \eqn{b}, by a one-sided paired t-test of the repeats' errors (is
#' \eqn{b}'s error greater than \eqn{h}'s?); if its p-value is below `alpha`,
#' \eqn{h} becomes the best. (When the differences are all equal, so that
#' the t-test is undefined, \eqn{h} is better if they are positive.)
#' `mixOmics` 6.26 uses 0.01 whatever its `signif.threshold`.
#'
#' **Cost and reproducibility**
#'
#' Each component costs one fit per number of features, fold and repeat.
#' Each fit's products are threaded; results are identical for any number
#' of `cpus`, and for a given `seed`.
#'
#' @references
#' Rohart, F., Gautier, B., Singh, A., & Lê Cao, K.-A. (2017). mixOmics: an
#' R package for 'omics feature selection and multiple data integration.
#' *PLoS Computational Biology*, 13(11), e1005752.
#' \doi{10.1371/journal.pcbi.1005752}
#'
#' @seealso [splsda()], [predict.ecodive_splsda()]
#'
#' @export
#' @examples
#'     counts <- round(iris[, 1:4] * 10)
#'     tune   <- splsda_tune(
#'       counts, 'Species', iris, n_features = 1:4, n_folds = 5,
#'       n_repeats = 3, cpus = 1 )
#'     tune
#'     plot(tune)
#'
#'     # Then fit with the choices.
#'     splsda(counts, 'Species', iris, n_features = tune$n_features)
#'
splsda_tune <- function (
    counts, groups, data = NULL, n_features = c(5, 10, 15, 20, 30, 50),
    margin = 1L, norm = 'none', pseudocount = NULL, scale = TRUE,
    n_axes = NULL, prediction = 'max', measure = 'ber', n_folds = 5L,
    folds = NULL, n_repeats = 10L, alpha = 0.01, max_iters = 500L,
    tol = 1e-6, seed = 0L, cpus = n_cpus() ) {

  if (missing(groups)) groups <- NULL

  validate_counts()
  validate_norm()
  validate_pseudocount()
  validate_margin()
  validate_cpus()

  prediction <- splsda_match(prediction, 'prediction', c('max', 'centroids', 'mahalanobis'))
  measure    <- splsda_match(measure, 'measure', c('ber', 'overall'))
  splsda_flag(scale, 'scale')
  splsda_local_norm(NORM_NAMES[[norm + 1L]])
  max_iters <- splsda_whole(max_iters, 'max_iters', 1)
  if (!is.numeric(tol) || length(tol) != 1 || !is.finite(tol) || tol <= 0)
    stop('`tol` must be a number greater than 0.', call. = FALSE)
  if (!is.numeric(alpha) || length(alpha) != 1 || !is.finite(alpha) || alpha <= 0 || alpha >= 1)
    stop('`alpha` must be a number between 0 and 1.', call. = FALSE)
  if (!is.numeric(seed) || length(seed) != 1 || !is.finite(seed) || seed %% 1 != 0)
    stop('`seed` must be a whole number.', call. = FALSE)
  seed <- as.integer(seed)

  sh  <- splsda_shape(counts, margin)
  n   <- sh$n
  p   <- sh$p
  dn  <- sh$dn
  grp <- splsda_groups(groups, data, n, dn[[1]])
  lev <- levels(grp)
  ng  <- length(lev)


  # The grids, one per component.
  if (is.list(n_features)) {
    if (length(n_features) < 1) stop('`n_features` must not be empty.', call. = FALSE)
    grids <- lapply(n_features, splsda_n_features)
    if (is.null(n_axes)) n_axes <- length(grids)
  }
  else grids <- list(splsda_n_features(n_features))
  H <- if (is.null(n_axes)) ng else splsda_whole(n_axes, 'n_axes', 1)
  if (length(grids) == 1) grids <- rep(grids, H)
  if (length(grids) != H)
    stop(sprintf(
      '`n_features` has %d grids; give one, or one per component (`n_axes` = %d).',
      length(grids), H ), call. = FALSE )
  grids <- lapply(grids, function (g) sort(unique(pmin(g, p))))


  # The folds: n x R.
  if (!is.null(folds)) {
    if (is.matrix(folds) || is.data.frame(folds)) {
      fm <- as.matrix(folds)
      if (nrow(fm) != n)
        stop(sprintf('`folds` must have one row per sample (%d).', n), call. = FALSE)
      fm <- lapply(seq_len(ncol(fm)), function (r) fm[, r])
    }
    else {
      idx <- if (is.null(data)) NULL else splsda_data_rows(data, n, dn[[1]])
      fm  <- list(per_sample(folds, 'folds', data, idx, dn[[1]], n, ref = '`counts`'))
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
  R <- ncol(fold)
  for (r in seq_len(R)) for (f in unique(fold[, r]))
    if (sum(fold[, r] != f) < 2)
      stop(sprintf('Fold %s leaves fewer than two training samples.', f), call. = FALSE)

  tr <- splsda_triplets(counts, margin, cpus)


  # One component at a time.
  chosen  <- integer(0)
  err_df  <- NULL
  err_rep <- matrix(NA_real_, R, H)
  err_cls <- matrix(NA_real_, ng, H)

  for (h in seq_len(H)) {

    cand <- as.integer(grids[[h]])
    m    <- length(cand)
    pred <- array(NA_integer_, c(n, m, R))

    for (r in seq_len(R)) for (f in sort(unique(fold[, r]))) {

      te  <- which(fold[, r] == f)
      trn <- which(fold[, r] != f)
      g   <- grp[trn]
      ys  <- splsda_dummy(g, scale)

      cv <- .Call(
        C_splsda_cv, splsda_rows(tr, trn, p), splsda_rows(tr, te, p),
        norm, pseudocount, scale, ys$y, chosen, cand, max_iters,
        as.double(tol), cpus )

      for (c in seq_len(m)) {
        if (!cv$fitted[[c]]) next
        tn <- matrix(cv$test[, , c], nrow = length(te))
        tt <- cbind(cv$t_prev, cv$t[, c])
        qq <- cbind(cv$q_prev, cv$q[, c])
        pred[te, c, r] <- splsda_classify(tn, tt, qq, g, ys, prediction)
      }
    }

    # Errors: m x R, and per class at each candidate.
    e <- matrix(NA_real_, m, R)
    for (c in seq_len(m)) for (r in seq_len(R))
      e[c, r] <- splsda_error(pred[, c, r], grp, measure)
    me   <- rowMeans(e)
    best <- which.min(me)
    if (length(best) == 0) best <- 1L # nocov (every error NA)
    chosen <- c(chosen, cand[[best]])

    err_df <- rbind(err_df, data.frame(
      component  = h,
      n_features = cand,
      error      = me,
      error_sd   = if (R > 1) apply(e, 1, stats::sd) else NA_real_ ))
    err_rep[, h] <- e[best, ]
    err_cls[, h] <- rowMeans(vapply(seq_len(R), function (r)
      splsda_class_error(pred[, best, r], grp), numeric(ng)))
  }

  axes <- paste0('sPLSDA', seq_len(H))
  names(chosen) <- axes
  dimnames(err_rep) <- list(paste0('repeat', seq_len(R)), axes)
  dimnames(err_cls) <- list(lev, axes)
  dimnames(fold)    <- list(dn[[1]], paste0('repeat', seq_len(R)))

  structure(
    list(
      error         = err_df,
      n_features    = chosen,
      n_axes        = splsda_choose_axes(err_rep, alpha),
      error_repeats = err_rep,
      error_class   = err_cls,
      folds         = fold ),
    method     = 'splsda_tune',
    prediction = prediction,
    measure    = measure,
    alpha      = alpha,
    class      = 'ecodive_splsda_tune' )
}



#------------------------------------------------------------------------------
# print() and plot() of splsda_tune()
#------------------------------------------------------------------------------

#' @rdname splsda_tune
#' @param x  An `ecodive_splsda_tune` result.
#' @param ...  For `plot()`, arguments for [graphics::plot.default()] (such
#'   as `main`, `xlab`, `log`); not used by `print()`.
#' @export
print.ecodive_splsda_tune <- function (x, ...) {

  R    <- nrow(x$error_repeats)
  H    <- length(x$n_features)
  meas <- if (attr(x, 'measure') == 'ber') 'balanced error rate' else 'overall error rate'

  cat(sprintf(
    'sPLS-DA tuning: %d component%s, %d fold%s, %d repeat%s; %s, "%s" prediction\n',
    H, if (H == 1) '' else 's', max(x$folds[, 1]), if (max(x$folds[, 1]) == 1) '' else 's',
    R, if (R == 1) '' else 's', meas, attr(x, 'prediction') ))

  err <- x$error
  best <- err[err$n_features == x$n_features[err$component], , drop = FALSE]
  best <- best[!duplicated(best$component), , drop = FALSE]
  tab <- data.frame(
    component  = names(x$n_features),
    n_features = unname(x$n_features),
    error      = sprintf('%.3f', best$error),
    error_sd   = ifelse(is.na(best$error_sd), '', sprintf('%.3f', best$error_sd)) )
  print(tab, row.names = FALSE, right = FALSE)
  if (is.na(x$n_axes)) cat('Number of components: not chosen (fewer than 3 repeats)\n')
  else cat(sprintf('Number of components: %d\n', x$n_axes))
  invisible(x)
}


#' @rdname splsda_tune
#' @export
plot.ecodive_splsda_tune <- function (x, ...) {

  err  <- x$error
  args <- list(...)
  H    <- length(x$n_features)
  col  <- grDevices::hcl.colors(max(H, 2), 'Dark 3')[seq_len(H)]
  hi   <- err$error + ifelse(is.na(err$error_sd), 0, err$error_sd)
  lo   <- err$error - ifelse(is.na(err$error_sd), 0, err$error_sd)

  defaults <- list(
    x = range(err$n_features), y = range(c(lo, hi), na.rm = TRUE), type = 'n',
    log = if (length(unique(err$n_features)) > 1 && min(err$n_features) > 0) 'x' else '',
    xlab = 'Number of features',
    ylab = if (attr(x, 'measure') == 'ber') 'Balanced error rate' else 'Error rate',
    main = 'sPLS-DA tuning' )
  do.call(graphics::plot, utils::modifyList(defaults, args))

  for (h in seq_len(H)) {
    e <- err[err$component == h, , drop = FALSE]
    graphics::lines(e$n_features, e$error, col = col[[h]], type = 'b', pch = 1)
    if (any(!is.na(e$error_sd)))
      graphics::segments(e$n_features, e$error - e$error_sd,
                         e$n_features, e$error + e$error_sd, col = col[[h]])
    b <- e[e$n_features == x$n_features[[h]], , drop = FALSE][1, ]
    graphics::points(b$n_features, b$error, col = col[[h]], pch = 19)
  }
  graphics::legend(
    'topright', legend = names(x$n_features), col = col, lty = 1, pch = 19, bty = 'n' )
  invisible(x)
}



#------------------------------------------------------------------------------
# Internals (also for block_splsda())
#------------------------------------------------------------------------------

# n_features: whole numbers of at least 1.
splsda_n_features <- function (x) {
  if (!is.numeric(x) || length(x) < 1 || any(!is.finite(x)) || any(x %% 1 != 0) || any(x < 1))
    stop('`n_features` must be whole numbers of at least 1.', call. = FALSE)
  as.integer(x)
}

splsda_whole <- function (x, arg, lo) {
  if (!is.numeric(x) || length(x) != 1 || !is.finite(x) || x %% 1 != 0 || x < lo)
    stop(sprintf('`%s` must be a whole number of at least %d.', arg, lo), call. = FALSE)
  as.integer(x)
}

splsda_flag <- function (x, arg) {
  if (!isTRUE(x) && !isFALSE(x))
    stop(sprintf('`%s` must be TRUE or FALSE.', arg), call. = FALSE)
}

splsda_match <- function (x, arg, choices) {
  if (!is.character(x) || length(x) != 1 || is.na(x))
    stop(sprintf('`%s` must be one of %s.', arg, name_list(choices)), call. = FALSE)
  i <- pmatch(tolower(x), choices)
  if (is.na(i))
    stop(sprintf('`%s` must be one of %s.', arg, name_list(choices)), call. = FALSE)
  choices[[i]]
}

# Normalizations that treat each sample on its own: new samples (and
# held-out folds) are then normalized as the fit's samples were.
splsda_local_norm <- function (nm) {
  ok <- c('none', 'percent', 'chord', 'hellinger', 'binary', 'clr', 'rclr', 'log')
  if (!nm %in% ok)
    stop(sprintf(
      '`norm = "%s"` depends on all the samples together, so new or held-out samples can\'t be normalized as the fit\'s; use one of %s.',
      nm, name_list(ok) ), call. = FALSE )
}

# Dimensions and names, with samples first.
splsda_shape <- function (counts, margin) {
  switch(
    EXPR = get_matrix_package(counts),
    'base'   = { dims <- dim(counts);                 dn <- dimnames(counts) },
    'slam'   = { dims <- c(counts$nrow, counts$ncol); dn <- counts$dimnames  },
    'Matrix' = { dims <- counts@Dim;                  dn <- counts@Dimnames  } )
  if (is.null(dn)) dn <- list(NULL, NULL)
  if (margin == 2L) { dims <- rev(dims); dn <- rev(dn) }
  list(n = as.integer(dims[[1]]), p = as.integer(dims[[2]]), dn = dn)
}

# The rows of `data` for each sample (as test_groups() matches them).
# (`data` was checked by test_groups() already.)
splsda_data_rows <- function (data, n, sams) {
  data <- as.data.frame(data, stringsAsFactors = FALSE)
  rn   <- if (.row_names_info(data) > 0) rownames(data) else NULL
  match_rows(sams, n, rn, nrow(data), ref = '`counts`')
}

# The groups, as a factor (plsda()'s rules).
splsda_groups <- function (groups, data, n, sams) {
  tg  <- test_groups(groups, data, n, sams, ref = '`counts`')
  grp <- tg$data[[tg$col]]
  grp <- if (is.factor(grp)) droplevels(grp) else factor(grp)
  if (nlevels(grp) < 2)
    stop('`groups` must have at least two different values.', call. = FALSE)
  grp
}

# The dummy matrix of `grp` (all its levels), centred and, with `scale`,
# scaled to unit variance; with each column's centre and scale (1 for a
# constant column, such as a group missing from a training fold).
splsda_dummy <- function (grp, scale) {
  n  <- length(grp)
  y  <- outer(as.integer(grp), seq_len(nlevels(grp)), '==') + 0
  ym <- colMeans(y)
  y  <- sweep(y, 2L, ym)
  ysd <- rep(1, ncol(y))
  if (scale) {
    s <- sqrt(colSums(y^2) / (n - 1))
    ysd[s > 0] <- s[s > 0]
    y <- sweep(y, 2L, ysd, '/')
  }
  list(y = y, center = ym, scale = ysd)
}

# The predicted dummy matrix from scores `tn` and Y loadings `q` (g x h).
splsda_dummy_pred <- function (tn, q, ys) {
  yh <- tn %*% t(q)
  sweep(sweep(yh, 2L, ys$scale, '*'), 2L, ys$center, '+')
}

# Each new sample's group (index into levels(grp)): scores `tn` (m x h),
# the fit's scores `tr` (n x h), Y loadings `q` (g x h), groups `grp`.
splsda_classify <- function (tn, tr, q, grp, ys, prediction) {

  if (prediction == 'max')
    return (max.col(splsda_dummy_pred(tn, q, ys), ties.method = 'first'))

  # The groups present (a training fold may lack some), and their centroids.
  cnt <- tabulate(as.integer(grp), nlevels(grp))
  pg  <- which(cnt > 0)
  cen <- rowsum(tr, grp, reorder = TRUE) / cnt[pg]
  cen <- cen[match(levels(grp)[pg], rownames(cen)), , drop = FALSE]

  if (prediction == 'centroids') {
    d <- vapply(seq_along(pg), function (k)
      rowSums(sweep(tn, 2L, cen[k, ])^2), numeric(nrow(tn)))
    d <- matrix(d, nrow = nrow(tn))
    return (pg[apply(d, 1L, which.min)])
  }

  # Mahalanobis: S, the pooled within-group covariance of the scores
  # (divisor n). With one component, d_k = delta_k^2 / S; with h >= 2,
  # d_k = sum_j (delta_k' S^-1 delta_j)^2, for delta_k = x - g_k.
  h   <- ncol(tr)
  res <- tr - cen[match(as.integer(grp), pg), , drop = FALSE]
  S   <- crossprod(res) / nrow(tr)
  Si  <- tryCatch(solve(S), error = function (e) stop(
    'The within-group covariance of the scores is singular, so `prediction = ',
    '"mahalanobis"` is undefined; use fewer components or another `prediction`.',
    call. = FALSE ))

  vapply(seq_len(nrow(tn)), function (i) {
    D <- -sweep(cen, 2L, tn[i, ])          # K x h: x - g_k
    d <- if (h == 1L) D[, 1]^2 / S[1, 1] else rowSums(((D %*% Si) %*% t(D))^2)
    k <- which(d == min(d))
    if (length(k) == 1L) pg[[k]] else NA_integer_  # Ties: no group (an error in CV).
  }, integer(1))
}

# Error of predicted group indices `pred` (NA: wrong) against `grp`.
splsda_error <- function (pred, grp, measure) {
  wrong <- is.na(pred) | pred != as.integer(grp)
  if (measure == 'overall') return (mean(wrong))
  mean(splsda_class_error(pred, grp))
}

splsda_class_error <- function (pred, grp) {
  wrong <- is.na(pred) | pred != as.integer(grp)
  vapply(seq_len(nlevels(grp)), function (k) mean(wrong[as.integer(grp) == k]), numeric(1))
}

# The number of components: sequential one-sided paired t-tests of the
# repeats' errors against the best so far (mixOmics' rule).
splsda_choose_axes <- function (err_rep, alpha) {
  if (nrow(err_rep) < 3) return (NA_integer_)
  best <- 1L
  for (h in seq_len(ncol(err_rep))[-1]) {
    d <- err_rep[, best] - err_rep[, h]
    p <- if (all(d == d[[1]])) (if (d[[1]] > 0) 0 else 1)
         else stats::t.test(d, alternative = 'greater')$p.value
    if (p < alpha) best <- h
  }
  best
}

# Raw triplets (1-based, samples in rows) of any table type.
splsda_triplets <- function (counts, margin, cpus) {
  if (is.logical(counts) && is.matrix(counts)) storage.mode(counts) <- 'double'
  tr <- .Call(C_normalize, counts, margin, NORM_NONE, NA_real_, FALSE, cpus)
  list(
    i = as.integer(if (margin == 2L) tr$j else tr$i) + 1L,
    j = as.integer(if (margin == 2L) tr$i else tr$j) + 1L,
    v = as.double(tr$x) )
}

splsda_stm <- function (i, j, v, n, p)
  structure(
    list(i = as.integer(i), j = as.integer(j), v = as.double(v),
         nrow = as.integer(n), ncol = as.integer(p), dimnames = NULL),
    class = 'simple_triplet_matrix' )

# Rows `idx` (in that order) of the triplets, as a simple_triplet_matrix.
splsda_rows <- function (tr, idx, p) {
  map  <- integer(max(tr$i, idx, 0L))
  map[idx] <- seq_along(idx)
  keep <- map[tr$i] > 0L
  splsda_stm(map[tr$i[keep]], tr$j[keep], tr$v[keep], length(idx), p)
}
