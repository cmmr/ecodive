# Copyright (c) 2026 ecodive authors
# Licensed under the MIT License: https://opensource.org/license/mit



#' edgeR: Likelihood-Ratio and Exact Tests per Feature
#'
#' edgeR's classic tests with per-feature negative binomial dispersions,
#' estimated by weighted likelihood empirical Bayes (`estimateDisp()`;
#' McCarthy et al. 2012, Chen et al. 2014): `edger_lrt()` runs
#' `glmFit()` and `glmLRT()` (likelihood-ratio tests of negative binomial
#' GLMs, any design); `edger_exact()` runs the classic `exactTest()` of two
#' groups (Robinson & Smyth 2008), the test of most microbiome benchmarks.
#' edgeR recommends its quasi-likelihood tests, [edger()], over both.
#'
#' @inheritParams edger
#'
#' @param groups  For `edger_lrt()`: as [edger()]. For `edger_exact()`:
#'        the grouping to compare, the name of a column of `data` or one
#'        value per sample; two groups, or pick two with `contrast`.
#'
#' @param contrast  For `edger_lrt()`: as [edger()]. For `edger_exact()`:
#'        `NULL` (the default) when `groups` has exactly two groups (the
#'        first, sorted or the first factor level, is the reference), or two
#'        groups `c(treatment, reference)`. Every group's samples enter the
#'        dispersions, as edgeR's `exactTest(pair = )`.
#'
#' @return A data frame of class `ecodive_edger_lrt` or
#'   `ecodive_edger_exact` with a row per feature and tested covariate
#'   (`edger_lrt()`: each design column but the intercept, or the
#'   contrast; `edger_exact()`: the two groups):
#'
#'   * `feature`, `covariate`: as [edger()]; for `edger_exact()`, such as
#'     `"group: case vs control"`.
#'   * `log2_fc`: edgeR's `logFC` (fitted with a prior count of 0.125).
#'   * `log_cpm`: the feature's average log2 counts per million, edgeR's
#'     `logCPM`.
#'   * `lr` (`edger_lrt()` only): the likelihood-ratio statistic, on 1
#'     degree of freedom.
#'   * `p_value`, `p_adjusted`, `reject` (`p_adjusted <= alpha`).
#'
#'   Attributes: `method`, `formula` and `design` (`edger_lrt()`),
#'   `groups`, `contrast`, `norm`, `filtered` (per feature), `lib_size`
#'   (the effective library sizes), `norm_factors`; the dispersions:
#'   `dispersion` (the common dispersion), and per feature `trended`,
#'   `tagwise` (the dispersions used in the tests) and `mean` (the average
#'   log2 CPM, at the common dispersion); `prior_df` and `prior_n` (the
#'   empirical Bayes weight: `prior_df` over the residual degrees of
#'   freedom), `span` (the trend's); for `edger_lrt()`, `lr_test`: the
#'   likelihood-ratio test of all the columns of the term of interest at
#'   once (as [edger()]'s `f_test`, with columns `feature`, `lr`, `df`,
#'   `p_value`, `p_adjusted`, `reject`); `alpha`, `p_adjust` and
#'   `log_base` (2).
#'
#' @details
#' **Dispersions** (`estimateDisp()`). Each feature's log-likelihood is
#' computed on a grid of 21 dispersions, \eqn{0.1 \times 2^k} for \eqn{k =
#' -10, \ldots, 10}: the Cox-Reid adjusted profile likelihood of its GLM
#' (`edger_lrt()`), or the conditional likelihood of its quantile-adjusted
#' pseudo-counts within each group (`edger_exact()`; Robinson & Smyth
#' 2008), using the features with at least 5 counts in total. The common
#' dispersion maximizes the summed likelihood; the *trended* dispersions
#' maximize the likelihoods smoothed over the average log CPM (a local
#' average, edgeR's default `"locfit"` trend); and each feature's *tagwise*
#' dispersion maximizes its own log-likelihood plus \eqn{n_0} times the
#' smoothed one, \eqn{n_0} = `prior_n` set by limma's `squeezeVar()` from
#' the deviances at the trended dispersions. Maxima are found on cubic
#' splines through the grid. Features with fewer than 5 counts get the
#' trend's value at the least abundant feature used.
#'
#' **Tests.** `edger_lrt()` refits each feature's GLM without the
#' coefficient (or contrast) at its tagwise dispersion and compares the
#' deviances with a \eqn{\chi^2_1} distribution. `edger_exact()` rescales
#' the counts to equal library sizes (pseudo-counts) and computes the
#' probability of a split of the feature's total at least as uneven as the
#' observed one, given the total (two-sided: twice the smaller tail), with
#' a beta approximation when both groups' totals exceed 900.
#'
#' **Filtering and normalization** as [edger()] (`filterByExpr()` and
#' TMM by default).
#'
#' **Benchmarks.** As [edger()]: edgeR's false discovery rate is inflated
#' on microbiome data (Nearing et al. 2022, who ran `exactTest()`;
#' Hawinkel et al. 2019; Weiss et al. 2017). The likelihood-ratio and exact
#' tests treat the dispersions as known; edgeR's quasi-likelihood tests
#' ([edger()]) account for their uncertainty and are edgeR's recommendation.
#'
#' **Differences from edgeR.** Every covariate is tested at once; every
#' feature is reported, filtered ones flagged; `filter = TRUE` by default.
#' GLMs other than one-way layouts are fitted to convergence (edgeR stops
#' its iterations at a tolerance of \eqn{10^{-6}}), so for such designs
#' the dispersions and statistics can differ from edgeR's by about
#' \eqn{10^{-4}} relative (for one-way layouts and `edger_exact()`, they
#' agree to about \eqn{10^{-8}}). Not offered: `robust = TRUE` for the
#' dispersions, other trend methods, prior or observation weights,
#' `glmTreat()`, and the TMMwsp normalization.
#'
#' **Computation.** Each feature's fits run in parallel; the sums, the
#' trend and the empirical Bayes step run in a fixed order, so results are
#' identical for any number of `cpus`.
#'
#' @inheritSection documentation Input Types
#'
#' @references
#' McCarthy, D. J., Chen, Y., & Smyth, G. K. (2012). Differential
#' expression analysis of multifactor RNA-Seq experiments with respect to
#' biological variation. *Nucleic Acids Research*, 40, 4288-4297.
#' \doi{10.1093/nar/gks042}
#'
#' Chen, Y., Lun, A. T. L., & Smyth, G. K. (2014). Differential expression
#' analysis of complex RNA-seq experiments using edgeR. In S. Datta & D.
#' Nettleton (Eds.), *Statistical Analysis of Next Generation Sequencing
#' Data* (pp. 51-74). Springer. \doi{10.1007/978-3-319-07212-8_3}
#'
#' Robinson, M. D., & Smyth, G. K. (2008). Small-sample estimation of
#' negative binomial dispersion, with applications to SAGE data.
#' *Biostatistics*, 9, 321-332. \doi{10.1093/biostatistics/kxm030}
#'
#' Robinson, M. D., & Smyth, G. K. (2007). Moderated statistical tests for
#' assessing differences in tag abundance. *Bioinformatics*, 23,
#' 2881-2887. \doi{10.1093/bioinformatics/btm453}
#'
#' Robinson, M. D., McCarthy, D. J., & Smyth, G. K. (2010). edgeR: a
#' Bioconductor package for differential expression analysis of digital
#' gene expression data. *Bioinformatics*, 26, 139-140.
#' \doi{10.1093/bioinformatics/btp616}
#'
#' Nearing, J. T., Douglas, G. M., Hayes, M. G., et al. (2022). Microbiome
#' differential abundance methods produce different results across 38
#' datasets. *Nature Communications*, 13, 342.
#' \doi{10.1038/s41467-022-28034-z}
#'
#' Hawinkel, S., Mattiello, F., Bijnens, L., & Thas, O. (2019). A broken
#' promise: microbiome differential abundance methods do not control the
#' false discovery rate. *Briefings in Bioinformatics*, 20, 210-221.
#' \doi{10.1093/bib/bbx104}
#'
#' Weiss, S., Xu, Z. Z., Peddada, S., et al. (2017). Normalization and
#' microbial differential abundance strategies depend upon data
#' characteristics. *Microbiome*, 5, 27. \doi{10.1186/s40168-017-0237-y}
#'
#' @seealso [edger()], [da_test()], [limma_voom()], [deseq2()],
#'   [plot.ecodive_edger_lrt()].
#'
#' @export
#' @examples
#'     set.seed(1)
#'     mu  <- exp(runif(80, 1, 6))
#'     x   <- matrix(rnbinom(12 * 80, mu = rep(mu, each = 12), size = 2), 12, 80)
#'     x[7:12, 1:6] <- x[7:12, 1:6] * 4
#'     colnames(x) <- paste0('f', 1:80)
#'     grp <- rep(c('control', 'case'), each = 6)
#'
#'     res <- edger_lrt(x, groups = grp, cpus = 1)
#'     res
#'     plot(res, type = 'bcv')
#'
#'     ex <- edger_exact(x, groups = grp, cpus = 1)
#'     head(ex)
#'
edger_lrt <- function (
    counts, formula = NULL, data = NULL, groups = NULL, contrast = NULL,
    margin = 1L, norm = 'tmm', filter = TRUE, alpha = 0.05, p_adjust = 'BH',
    cpus = n_cpus() ) {

  edger_disp_fit(environment(), 'lrt')
}


#' @rdname edger_lrt
#' @export
edger_exact <- function (
    counts, groups, data = NULL, contrast = NULL, margin = 1L, norm = 'tmm',
    filter = TRUE, alpha = 0.05, p_adjust = 'BH', cpus = n_cpus() ) {

  if (missing(groups)) groups <- NULL
  edger_disp_fit(environment(), 'exact')
}



#------------------------------------------------------------------------------
# edger_lrt() and edger_exact(): checks, the C pipeline (src/edger_disp.c),
# the result. details = TRUE returns list(result, fit (the C list)).
#------------------------------------------------------------------------------
edger_disp_fit <- function (env, test, details = FALSE) {

  opts <- c('tmm', 'none', 'rle', 'rle_poscounts', 'css', 'gmpr')
  norm <- env$norm
  if (!is.character(norm) || length(norm) != 1L || is.na(norm) || !tolower(norm) %in% opts)
    stop(
      "`norm` must be one of 'tmm', 'none', 'rle', 'rle_poscounts', 'css', ",
      "or 'gmpr'.", call. = FALSE )
  env$norm        <- tolower(norm)
  env$pseudocount <- NULL
  filter <- env$filter
  if (!isTRUE(filter) && !isFALSE(filter)) stop('`filter` must be TRUE or FALSE.', call. = FALSE)

  info <- da_input(env)
  D    <- info$D
  n    <- info$n

  counts <- env$counts
  pkg  <- get_matrix_package(counts)
  vals <- switch(pkg, base = counts, slam = counts$v, Matrix = counts@x)
  if (any(vals < 0))
    stop('`counts` must not contain negative values.', call. = FALSE)
  remove('vals', 'counts')
  norm_i <- match(info$norm, NORM_NAMES) - 1L


  #--------------------------------------------------------
  # The design and the tests.
  #--------------------------------------------------------
  if (test == 'lrt') {
    des <- da_design(env$formula, env$data, env$groups, info$samples, n, 'edger_lrt')
    X   <- des$X
    P   <- ncol(X)
    dX  <- X
    attributes(dX) <- list(dim = dim(X))
    storage.mode(dX) <- 'double'
    tst <- edger_tests(des, dX, env$contrast)
    res <- .Call(
      C_edger_disp, env$counts, env$margin, norm_i, dX,
      lapply(tst$red, function (m) { storage.mode(m) <- 'double'; m }), NULL, NULL,
      filter, env$cpus )
    covs  <- tst$covs
    K     <- ncol(tst$cw)
    fcols <- tst$fcols
  }
  else {
    g   <- test_group_values(env$groups, env$data, n, info$samples, ref = '`counts`')
    val <- g$groups
    lev <- if (is.factor(val)) levels(val) else sort(unique(val), method = 'radix')
    lab <- as.character(lev)
    gi  <- if (is.factor(val)) as.integer(val) else match(val, lev)
    ct  <- env$contrast
    if (is.null(ct)) {
      if (length(lab) != 2L)
        stop(
          'edger_exact() compares two groups, and `groups` has ', length(lab),
          ': choose two with `contrast = c(treatment, reference)`.', call. = FALSE )
      trt <- 2L
      ref <- 1L
    }
    else {
      if (is.factor(ct)) ct <- as.character(ct)
      if (!is.atomic(ct) || length(ct) != 2L || anyNA(ct))
        stop('`contrast` must be two groups, c(treatment, reference).', call. = FALSE)
      find <- function (v) {
        i <- match(as.character(v), lab)
        if (is.na(i))
          stop(
            '`contrast` group "', v, '" is not one of the groups in `groups`: ',
            paste0('"', lab, '"', collapse = ', '), '.', call. = FALSE )
        i
      }
      trt <- find(ct[[1]])
      ref <- find(ct[[2]])
      if (trt == ref)
        stop('The two groups in `contrast` must be different.', call. = FALSE)
    }
    if (n - length(lab) < 1L)
      stop('edger_exact() needs replicates: more samples than groups.', call. = FALSE)
    dX <- stats::model.matrix(~ factor(gi, levels = seq_along(lab)))
    attributes(dX) <- list(dim = dim(dX))
    storage.mode(dX) <- 'double'
    res <- .Call(
      C_edger_disp, env$counts, env$margin, norm_i, dX, list(),
      as.integer(gi) - 1L, as.integer(c(ref, trt)) - 1L, filter, env$cpus )
    covs  <- sprintf('%s: %s vs %s', g$col, lab[[trt]], lab[[ref]])
    K     <- 1L
    fcols <- integer(0)
  }
  keep <- res$keep
  G    <- sum(keep)


  #--------------------------------------------------------
  # Statistics: every feature, filtered ones NaN.
  #--------------------------------------------------------
  full <- function (m) {
    out <- matrix(NaN, D, ncol(m))
    out[keep, ] <- m
    out[is.na(out)] <- NaN
    out
  }
  if (test == 'lrt') {
    lr   <- res$lr
    lrK  <- lr[, seq_len(K), drop = FALSE]
    pval <- stats::pchisq(lrK, 1, lower.tail = FALSE)
    lfc  <- (res$coef %*% tst$cw) / log(2)
    lr_m <- full(lrK)
  }
  else {
    pval <- matrix(res$p_value, ncol = 1L)
    lfc  <- matrix(res$log_fc, ncol = 1L)
  }
  lfc_m <- full(lfc)
  p_m   <- full(pval)
  lcpm  <- full(matrix(res$ave_log_cpm, ncol = 1L))[, 1]

  padj   <- p_m
  reject <- matrix(FALSE, D, K)
  for (k in seq_len(K)) {
    adj <- da_adjust(p_m[, k], env$p_adjust, env$alpha)
    padj[, k]   <- adj$p_adjusted
    reject[, k] <- adj$reject
  }

  byrow    <- function (m) as.vector(t(m))
  features <- info$features

  out <- data.frame(
    feature    = rep(features, each = K),
    covariate  = rep(covs, times = D),
    log2_fc    = byrow(lfc_m),
    log_cpm    = rep(lcpm, each = K),
    stringsAsFactors = FALSE )
  if (test == 'lrt') out$lr <- byrow(lr_m)
  out$p_value    <- byrow(p_m)
  out$p_adjusted <- byrow(padj)
  out$reject     <- byrow(reject)

  ltab <- NULL
  if (test == 'lrt' && length(fcols) > 1L) {
    q    <- length(fcols)
    lv   <- lr[, K + 1L]
    lp   <- stats::pchisq(lv, q, lower.tail = FALSE)
    lv   <- full(matrix(lv, ncol = 1L))[, 1]
    lp   <- full(matrix(lp, ncol = 1L))[, 1]
    adj  <- da_adjust(lp, env$p_adjust, env$alpha)
    ltab <- data.frame(
      feature    = features,
      lr         = lv,
      df         = rep(q, D),
      p_value    = lp,
      p_adjusted = adj$p_adjusted,
      reject     = adj$reject,
      stringsAsFactors = FALSE )
    attr(ltab, 'covariates') <- covs[fcols]
  }

  by_feat <- function (v) stats::setNames(full(matrix(v, ncol = 1L))[, 1], features)
  samples <- info$samples

  attr(out, 'method')       <- paste0('edger_', test)
  if (test == 'lrt') {
    attr(out, 'formula')    <- des$formula
    attr(out, 'groups')     <- des$groups
    attr(out, 'contrast')   <- env$contrast
    attr(out, 'design')     <- X
  }
  else {
    attr(out, 'groups')     <- stats::setNames(as.character(val), samples)
    attr(out, 'contrast')   <- c(treatment = lab[[trt]], reference = lab[[ref]])
  }
  attr(out, 'norm')         <- info$norm
  attr(out, 'filtered')     <- stats::setNames(!keep, features)
  attr(out, 'lib_size')     <- stats::setNames(res$lib_size, samples)
  attr(out, 'norm_factors') <- stats::setNames(res$norm_factors, samples)
  attr(out, 'dispersion')   <- res$common
  attr(out, 'trended')      <- by_feat(res$trended)
  attr(out, 'tagwise')      <- by_feat(res$tagwise)
  attr(out, 'mean')         <- by_feat(res$ave_log_cpm)
  attr(out, 'prior_df')     <- res$prior_df
  attr(out, 'prior_n')      <- res$prior_n
  attr(out, 'span')         <- res$span
  if (test == 'lrt') attr(out, 'lr_test') <- ltab
  attr(out, 'alpha')        <- env$alpha
  attr(out, 'p_adjust')     <- env$p_adjust
  attr(out, 'log_base')     <- 2
  class(out) <- c(paste0('ecodive_edger_', test), 'data.frame')

  if (details) return (list(result = out, fit = res))
  out
}


# For the tests: edger_lrt() or edger_exact() returning list(result, fit).
edger_disp_details <- function (counts, ..., test = 'lrt') {
  f    <- if (test == 'lrt') edger_lrt else edger_exact
  args <- formals(f)[-1L]
  args <- lapply(args[!vapply(args, function (a) identical(a, quote(expr = )), logical(1))], eval)
  args <- utils::modifyList(args, list(...))
  env  <- list2env(c(list(counts = counts), args))
  if (is.null(env$groups)) env$groups <- NULL
  edger_disp_fit(env, test, details = TRUE)
}



#' Plot an edgeR Likelihood-Ratio or Exact Test Result
#'
#' Views of an [edger_lrt()] or [edger_exact()] result: the volcano
#' (default), MA and rank plots of the other DA methods (see
#' [plot.ecodive_da_ttest()]), and edgeR's `plotBCV()`.
#'
#' * `"volcano"`: the log2 fold change against the adjusted p-value.
#' * `"ma"`: the log2 fold change against the feature's average log2
#'   counts per million (edgeR's `plotMD()`).
#' * `"rank"`: every feature's log2 fold change, sorted.
#' * `"bcv"`: edgeR's `plotBCV()`: the biological coefficient of variation
#'   (the square root of the dispersion) of each feature (tagwise), the
#'   trend and the common value, against the average log CPM.
#'
#' @param x  The result of [edger_lrt()] or [edger_exact()].
#'
#' @param covariate  Which covariate's log fold changes to plot, as named
#'        in the result's `covariate` column. Defaults to the first column
#'        of the term of interest (`groups`), or else to the first
#'        covariate.
#'
#' @param type  The plot: `"volcano"` (the default), `"ma"`, `"rank"` or
#'        `"bcv"`.
#'
#' @inheritParams plot.ecodive_da_ttest
#'
#' @inheritSection plot.ecodive_ancombc Rank plots
#'
#' @return `x`, invisibly.
#'
#' @export
#' @examples
#'     set.seed(1)
#'     mu  <- exp(runif(80, 1, 6))
#'     x   <- matrix(rnbinom(12 * 80, mu = rep(mu, each = 12), size = 2), 12, 80)
#'     x[7:12, 1:6] <- x[7:12, 1:6] * 4
#'     res <- edger_exact(x, groups = rep(c('a', 'b'), each = 6), cpus = 1)
#'     plot(res)
#'     plot(res, type = 'bcv')
plot.ecodive_edger_lrt <- function (
    x, covariate = NULL, type = c('volcano', 'ma', 'rank', 'bcv'),
    labels = 10, numerator = NULL, denominator = NULL, ... ) {

  type <- test_plot_type(type, c('volcano', 'ma', 'rank', 'bcv'))
  if (type == 'bcv') {
    rank_only(type, numerator, denominator)
    edger_plot_bcv(x, list(...))
    return (invisible(x))
  }
  covariate <- da_rank_covariate(x, covariate)
  r <- x[x$covariate == covariate, , drop = FALSE]
  da_plot(
    x, type, labels, 30L, list(...),
    est = r$log2_fc, p = r$p_adjusted, reject = r$reject, feature = r$feature,
    mean = r$log_cpm, what = covariate, est_lab = lfc_label(x),
    mean_lab = 'Average log2 counts per million',
    num = numerator, den = denominator )
  invisible(x)
}


#' @rdname plot.ecodive_edger_lrt
#' @export
plot.ecodive_edger_exact <- plot.ecodive_edger_lrt


# edgeR's plotBCV(): the square roots of the tagwise, trended and common
# dispersions against the average log CPM.
edger_plot_bcv <- function (x, args) {
  a  <- attr(x, 'mean', exact = TRUE)
  tg <- attr(x, 'tagwise', exact = TRUE)
  tr <- attr(x, 'trended', exact = TRUE)
  cm <- attr(x, 'dispersion', exact = TRUE)
  if (is.null(a) || is.null(tg) || is.null(tr))  # nocov start
    stop('This result has no dispersions: fit it again with this version of ecodive.', call. = FALSE)  # nocov end
  i <- which(is.finite(a) & is.finite(tg) & is.finite(tr))
  plot_do(
    graphics::plot.default, c(list(a[i], sqrt(tg[i])), args),
    list(
      pch = 16, cex = 0.45, col = 'black', las = 1,
      ylim = range(c(0, sqrt(c(tg[i], tr[i], cm))), na.rm = TRUE),
      main = paste('Dispersions of', da_method_name(attr(x, 'method', exact = TRUE))),
      xlab = 'Average log2 counts per million',
      ylab = 'Biological coefficient of variation',
      sub  = sprintf(
        'Common dispersion %s; prior df %s',
        format(cm, digits = 3), format(attr(x, 'prior_df', exact = TRUE), digits = 3) ) ))
  o <- order(a[i])
  graphics::lines(a[i][o], sqrt(tr[i][o]), col = 'blue', lwd = 2)
  graphics::abline(h = sqrt(cm), col = 'red', lwd = 2)
  graphics::legend(
    'topright', legend = c('Tagwise', 'Trend', 'Common'), bty = 'n',
    col = c('black', 'blue', 'red'), pch = c(16, NA, NA), lty = c(NA, 1, 1) )
  invisible()
}
