# Copyright (c) 2026 ecodive authors
# Licensed under the MIT License: https://opensource.org/license/mit



#' limma and limma-voom: Moderated t-tests per Feature
#'
#' Linear models per feature with limma's empirical Bayes moderation of
#' the residual variances (Smyth 2004): `limma()` on a normalized table,
#' and `limma_voom()` on counts, with voom's precision weights (Law et al.
#' 2014).
#'
#' @inheritParams da_lm
#'
#' @param counts  A numeric matrix of non-negative abundances (samples
#'        \eqn{\times} features), or any of the objects listed under **Input
#'        Types**. For `limma_voom()`, counts (whole numbers are not
#'        required, but the column totals must be library sizes: not
#'        proportions, CPM or rarefied values).
#'
#' @param contrast  `NULL` (the default) to test every coefficient of the
#'        design except the intercept, each against zero; or two levels of
#'        a categorical variable, `c(treatment, reference)` (of `groups`, or
#'        else the first factor of `formula` that has both), to test their
#'        difference (limma's `contrasts.fit()`).
#'
#' @param norm  For `limma_voom()`: the library-size normalization, by
#'        name: `'tmm'` (the default: edgeR's TMM factors, Robinson &
#'        Oshlack 2010, as `normLibSizes()`), `'none'` (the column totals),
#'        or another size-factor norm of [size_factors()] (`'rle'`,
#'        `'rle_poscounts'`, `'css'`, `'gmpr'`), whose factors \eqn{s_i}
#'        become edgeR-style normalization factors \eqn{s_i / N_i}, scaled
#'        to a geometric mean of 1. (`'rle'` takes DESeq2's median of log
#'        ratios, edgeR's `"RLE"` the median of ratios: they differ slightly
#'        when an even number of features is positive in every sample.) For `limma()`: any `norm` of
#'        [normalize()] (default `'log'`: log relative abundances with the
#'        pseudocount rule below; see **Normalization**).
#'
#' @param filter  `TRUE` (the default) to keep only the features with
#'        enough counts first, as edgeR's `filterByExpr()` with its
#'        defaults (see **Filtering**); filtered features are reported with
#'        `NaN` statistics, never rejected, and flagged in the `filtered`
#'        attribute. `FALSE` keeps every feature.
#'
#' @param span  The span of voom's lowess curve (a proportion of the
#'        features). `NULL` (the default) chooses it from the number of
#'        features \eqn{G} kept, as limma 4: \eqn{0.3 + 0.7 (50 / G)^{1/3}},
#'        or 1 for \eqn{G \le 50}. limma before version 3.61 (and Nearing et
#'        al. 2022) used `0.5`.
#'
#' @param trend  For `limma()`: `TRUE` to let the prior variance depend on
#'        each feature's mean value (*limma-trend*: limma's `eBayes(trend =
#'        TRUE)`), `FALSE` (the default) for one prior variance.
#'
#' @param conf_level  The confidence level of the intervals `ci_lower`,
#'        `ci_upper` (moderated \eqn{t}, as limma's `topTable(confint =
#'        TRUE)`). Default `0.95`.
#'
#' @param p_adjust  How to adjust the p-values for testing many features,
#'        within each covariate: any method of [stats::p.adjust()]. Default
#'        `'BH'`, as limma's `topTable()` (ecodive's other DA methods
#'        default to `'holm'`).
#'
#' @return A data frame of class `ecodive_limma_voom` or `ecodive_limma`
#'   with a row per feature and tested covariate (each design column but
#'   the intercept; or one row per feature for a `contrast`):
#'
#'   * `feature`, `covariate`: as the design's column names
#'     ([stats::model.matrix()]), or the contrast, such as `"status: case
#'     vs control"`.
#'   * `log2_fc` (`limma_voom()`) or `estimate` (`limma()`): the
#'     coefficient, limma's `logFC`; in log2 counts per million for
#'     `limma_voom()`, in `norm` units for `limma()`.
#'   * `ci_lower`, `ci_upper`: its confidence interval.
#'   * `t`, `df_total`: the moderated t-statistic and its degrees of
#'     freedom.
#'   * `ave_expr`: the feature's mean log2 CPM (`limma_voom()`) or mean
#'     normalized value (`limma()`), limma's `AveExpr`.
#'   * `p_value`, `p_adjusted`, `reject` (`p_adjusted <= alpha`).
#'
#'   Attributes: `method`, `formula`, `groups`, `contrast`, `design`,
#'   `norm`; `df_prior` and `s2_prior` (limma's `df.prior` and `s2.prior`:
#'   one prior variance, or one per feature with `trend = TRUE`); per
#'   feature `s2_post` (the moderated variances), `df_residual` and `mean`
#'   (= `ave_expr`); `f_test`, a data frame of the moderated F-test of all
#'   the columns of the term of interest at once (`groups`, else the first
#'   term; limma's `topTable(coef = )` F, with columns `feature`, `f`,
#'   `df1`, `df2` (\eqn{d_0 + d_g}, which unlike `df_total` limma doesn't
#'   cap), `p_value`, `p_adjusted`, `reject`; `NULL` with a `contrast`); `conf_level`, `alpha`, `p_adjust` and `log_base` (2 for
#'   `limma_voom()`; for `limma()`, `exp(1)` with a log norm, else `NA`).
#'   `limma_voom()` adds `filtered` (per feature), `lib_size` (the
#'   effective library sizes) and `norm_factors`, `span`, and voom's
#'   mean-variance points and curve, `voom_xy` and `voom_line` (data
#'   frames of `x`, `y`; limma's `voom.xy`, `voom.line`). `limma()` adds
#'   `pseudocount` and `trend`.
#'
#' @details
#' **The model.** For each feature \eqn{g}, the values \eqn{y_g} (one per
#' sample) are fitted by least squares to the design \eqn{X} of `formula`
#' (treatment contrasts, as [da_lm()]), giving coefficients \eqn{\hat
#' \beta_g}, their unscaled standard deviations \eqn{u_{gj}} (the square
#' roots of the diagonal of \eqn{(X^\top W_g X)^{-1}}) and a residual
#' variance \eqn{s_g^2} on \eqn{d_g} degrees of freedom. The variances are
#' then moderated (Smyth 2004): they are taken to be scaled \eqn{\chi^2}
#' draws around true variances that follow a scaled inverse \eqn{\chi^2}
#' prior with \eqn{d_0} degrees of freedom and scale \eqn{s_0^2}, estimated
#' from all features' \eqn{s_g^2} by the moments of \eqn{\log s_g^2}
#' (limma's `fitFDist()`). Each feature's posterior variance \eqn{\tilde
#' s_g^2 = (d_0 s_0^2 + d_g s_g^2) / (d_0 + d_g)} replaces \eqn{s_g^2} in
#' the t-statistic, \eqn{t_{gj} = \hat\beta_{gj} / (u_{gj} \tilde s_g)},
#' on \eqn{d_0 + d_g} degrees of freedom (at most the features' total).
#' Features with few samples borrow strength from the others, so the test
#' is more powerful than [da_lm()]'s ordinary t-test when samples are few.
#' The moderated F-test (`f_test`) tests several coefficients at once
#' from their t-statistics and the correlation of the coefficients.
#'
#' **limma-voom.** Counts are turned into log2 counts per million, \eqn{y
#' = \log_2\{(x + 0.5) / (L + 1) \times 10^6\}} with the effective library
#' sizes \eqn{L} (TMM by default). A first least-squares fit per feature
#' gives the square root of its residual standard deviation, and a
#' [stats::lowess()] curve of those against each feature's average log
#' count (its mean \eqn{y} plus the mean \eqn{\log_2(L + 1)}, minus
#' \eqn{\log_2 10^6}; features with no counts left out) captures how
#' variability falls with abundance. Each observation's fitted log count
#' is read off the curve (interpolated linearly, constant beyond its ends)
#' to predict its standard deviation \eqn{\sigma}, and its weight is
#' \eqn{1/\sigma^4}: the features are then fitted again by weighted least
#' squares, and moderated as above. `plot(x, type = 'voom')` shows the
#' curve.
#'
#' **Filtering.** `filter = TRUE` keeps the features that have at least
#' 10 counts, in counts per million of the samples' totals \eqn{N}, in at
#' least \eqn{k} samples (\eqn{x_i 10^6 / N_i \ge 10 \cdot 10^6 /
#' \mathrm{median}(N)}), and a total of at least 15: \eqn{k} is the
#' smallest group size, or more generally the smallest inverse leverage of
#' the design, and for \eqn{k > 10}, \eqn{10 + 0.7 (k - 10)}, at most 40
#' (edgeR 5's `filterByExpr()`). It uses the design only for \eqn{k}, so
#' it doesn't favour any comparison. Library sizes and normalization are
#' then computed over the kept features, as the edgeR User's Guide does
#' (`keep.lib.sizes = FALSE`).
#'
#' **Normalization (`limma()`).** `limma()` fits the `norm`-transformed
#' table as it is. Wirbel et al. (2024) ran limma on log relative
#' abundances (`norm = 'log'`, the default) and found it among the few
#' methods that controlled false discoveries. With `norm = 'rclr'`, zeros
#' are missing, so features have their own residual degrees of freedom,
#' and the prior is then estimated as limma 4's `eBayes()` does by default
#' for unequal df, by `fitFDistUnequalDF1()` (weighted moments for the
#' scale, profile maximum likelihood for \eqn{d_0}, a weighted lowess trend
#' with `trend = TRUE`; see [edger()]); with equal df, by the original
#' moment estimator (`fitFDist()`).
#'
#' **Benchmarks.** On microbiome data, limma-voom called the most
#' significant features of all methods on unfiltered tables and had high
#' false discovery rates under random labels in 5 of 8 unfiltered
#' datasets, but behaved after a 10% prevalence filter, and was the second
#' most consistent method across studies (Nearing et al. 2022, with TMM);
#' Hawinkel et al. (2019) found it controlled the FDR in non-parametric
#' simulations but not in all parametric ones. Keep `filter = TRUE`, or
#' filter by prevalence first, and compare with [da_sensitivity()],
#' [da_lm()] and `limma()`, which Wirbel et al. (2024) found well behaved.
#' Like the other DA methods here, these compare abundances relative to
#' each sample's (normalized) total, not absolute abundances.
#'
#' **Differences from limma.** Every covariate is tested at once (limma's
#' `topTable()` reports one `coef` per call); every feature is reported,
#' filtered ones flagged; `filter = TRUE` by default (limma leaves
#' filtering to the user); `p_adjust` within each covariate over the
#' unfiltered features, as `topTable()`. Not offered: limma's B-statistic
#' (`lods`), `robust = TRUE` (Phipson et al. 2016), `voomLmFit()` (limma
#' 4's recommended voom, with sample weights), blocking, array or sample
#' weights, `treat()`, and the TMMwsp normalization.
#'
#' **Agreement with limma.** Matched to limma 4.0.0 (and its `voom()`
#' with limma 3.58's `span = 0.5`) on designed and simulated tables: voom's
#' weights, curve and span, the coefficients, standard errors, prior
#' degrees of freedom and variance (with and without `trend`), moderated t
#' and F, and the p-values agree to about \eqn{10^{-10}}. The details the
#' documentation leaves open were settled from limma's and edgeR's
#' outputs: features with a residual variance of 0 or below
#' \eqn{10^{-5}} times the median are raised to it for the prior only;
#' features without residual degrees of freedom get the prior variance;
#' `trend = TRUE` fits a natural cubic spline with 1, 2 or 3 degrees of
#' freedom for 3-5, 6-29 or 30 and more features (at most the number of
#' distinct means minus one).
#'
#' **Computation.** The per-feature fits run in parallel, each feature on
#' its own (one QR decomposition of the design for `limma()`, a weighted
#' one per feature for `limma_voom()`, whose weights are never stored);
#' voom's curve and the empirical Bayes step run once, in a fixed order.
#' Results are identical for any number of `cpus`.
#'
#' @inheritSection pseudocount_section Pseudocount
#'
#' @inheritSection documentation Input Types
#'
#' @references
#' Smyth, G. K. (2004). Linear models and empirical Bayes methods for
#' assessing differential expression in microarray experiments.
#' *Statistical Applications in Genetics and Molecular Biology*, 3(1),
#' Article 3. \doi{10.2202/1544-6115.1027}
#'
#' Law, C. W., Chen, Y., Shi, W., & Smyth, G. K. (2014). voom: precision
#' weights unlock linear model analysis tools for RNA-seq read counts.
#' *Genome Biology*, 15, R29. \doi{10.1186/gb-2014-15-2-r29}
#'
#' Ritchie, M. E., Phipson, B., Wu, D., Hu, Y., Law, C. W., Shi, W., &
#' Smyth, G. K. (2015). limma powers differential expression analyses for
#' RNA-sequencing and microarray studies. *Nucleic Acids Research*, 43,
#' e47. \doi{10.1093/nar/gkv007}
#'
#' Phipson, B., Lee, S., Majewski, I. J., Alexander, W. S., & Smyth, G. K.
#' (2016). Robust hyperparameter estimation protects against hypervariable
#' genes and improves power to detect differential expression. *Annals of
#' Applied Statistics*, 10, 946-963. \doi{10.1214/16-AOAS920}
#'
#' Chen, Y., Lun, A. T. L., & Smyth, G. K. (2016). From reads to genes to
#' pathways: differential expression analysis of RNA-Seq experiments using
#' Rsubread and the edgeR quasi-likelihood pipeline. *F1000Research*, 5,
#' 1438. \doi{10.12688/f1000research.8987.2}
#'
#' Robinson, M. D., & Oshlack, A. (2010). A scaling normalization method
#' for differential expression analysis of RNA-seq data. *Genome Biology*,
#' 11, R25. \doi{10.1186/gb-2010-11-3-r25}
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
#' Wirbel, J., Essex, M., Forslund, S. K., & Zeller, G. (2024). A realistic
#' benchmark for differential abundance testing and confounder adjustment in
#' human microbiome studies. *Genome Biology*, 25, 247.
#' \doi{10.1186/s13059-024-03390-9}
#'
#' @seealso [da_test()], [da_lm()], [deseq2()], [da_sensitivity()],
#'   [size_factors()], [plot.ecodive_limma_voom()].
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
#'     res <- limma_voom(x, groups = grp, cpus = 1)
#'     res
#'     plot(res)
#'     plot(res, type = 'voom')
#'
#'     # limma-trend on log relative abundances.
#'     limma(x, groups = grp, trend = TRUE, cpus = 1)
#'
limma_voom <- function (
    counts, formula = NULL, data = NULL, groups = NULL, contrast = NULL,
    margin = 1L, norm = 'tmm', filter = TRUE, span = NULL, conf_level = 0.95,
    alpha = 0.05, p_adjust = 'BH', cpus = n_cpus() ) {

  limma_fit(environment(), voom = TRUE)
}


#' @rdname limma_voom
#' @export
limma <- function (
    counts, formula = NULL, data = NULL, groups = NULL, contrast = NULL,
    margin = 1L, norm = 'log', pseudocount = NULL, trend = FALSE,
    conf_level = 0.95, alpha = 0.05, p_adjust = 'BH', cpus = n_cpus() ) {

  limma_fit(environment(), voom = FALSE)
}



#------------------------------------------------------------------------------
# limma() and limma_voom(): checks, the C fits, empirical Bayes, the result.
#------------------------------------------------------------------------------
limma_fit <- function (env, voom, details = FALSE) {

  id <- if (voom) 'limma_voom' else 'limma'

  flag <- function (arg) {
    v <- env[[arg]]
    if (!isTRUE(v) && !isFALSE(v)) stop('`', arg, '` must be TRUE or FALSE.', call. = FALSE)
    v
  }

  if (voom) {
    opts <- c('tmm', 'none', 'rle', 'rle_poscounts', 'css', 'gmpr')
    norm <- env$norm
    if (!is.character(norm) || length(norm) != 1L || is.na(norm) || !tolower(norm) %in% opts)
      stop(
        "`norm` must be one of 'tmm', 'none', 'rle', 'rle_poscounts', 'css', ",
        "or 'gmpr'.", call. = FALSE )
    env$norm        <- tolower(norm)
    env$pseudocount <- NULL
    filter <- flag('filter')
    span   <- env$span
    if (!is.null(span) && (!is.numeric(span) || length(span) != 1L || is.na(span) ||
                           !(span > 0 && span <= 1)))
      stop('`span` must be NULL or a single number in (0, 1].', call. = FALSE)
  }
  else {
    trend <- flag('trend')
  }

  info <- da_input(env)
  D    <- info$D
  n    <- info$n

  if (voom) {
    counts <- env$counts
    pkg  <- get_matrix_package(counts)
    vals <- switch(pkg, base = counts, slam = counts$v, Matrix = counts@x)
    if (any(vals < 0))
      stop('`counts` must not contain negative values.', call. = FALSE)
    remove('vals', 'counts')
  }

  des <- da_design(env$formula, env$data, env$groups, info$samples, n, id)
  X   <- des$X
  P   <- ncol(X)
  dX  <- X
  attributes(dX) <- list(dim = dim(X))
  storage.mode(dX) <- 'double'

  # da_design() has checked that n > ncol(X), so residual df >= 1.
  qx <- qr(dX)

  ct <- deseq2_contrast(env$contrast, des)


  #--------------------------------------------------------
  # The per-feature fits.
  #--------------------------------------------------------
  if (voom) {
    res <- .Call(
      C_limma_voom, env$counts, env$margin, match(info$norm, NORM_NAMES) - 1L,
      dX, filter, if (is.null(span)) NA_real_ else as.double(span), env$cpus, details )
    keep <- res$keep
  }
  else {
    res  <- .Call(
      C_limma, env$counts, env$margin, env$norm, as.double(env$pseudocount),
      dX, env$cpus )
    keep <- rep(TRUE, D)
  }


  #--------------------------------------------------------
  # Empirical Bayes.
  #--------------------------------------------------------
  # limma 4's eBayes(): the original estimator (fitFDist()) when every
  # feature has the same residual df, else fitFDistUnequalDF1().
  cov <- if (!voom && trend) res$amean
  dfu <- unique(res$df[is.finite(res$df)])
  eb  <- ebayes_squeeze(res$sigma^2, res$df, cov, method = if (length(dfu) > 1L) 'unequal' else 'legacy')

  # The design's coefficient correlations (unweighted, as limma's
  # cov.coefficients), for contrasts and the F-test.
  est  <- qx$pivot[seq_len(qx$rank)]
  V    <- matrix(NA_real_, P, P)
  V[est, est] <- chol2inv(qx$qr[seq_len(qx$rank), seq_len(qx$rank), drop = FALSE])
  Rcor <- suppressWarnings(stats::cov2cor(V))

  coef <- res$coef
  sdu  <- res$stdev_unscaled
  int  <- des$intercept + 1L

  if (!is.null(ct)) {
    # contrasts.fit(): the contrast's coefficient and its unscaled SD,
    # from each feature's SDs and the design's correlations.
    w    <- ct$vec
    j    <- which(w != 0)
    cf   <- coef[, j, drop = FALSE] %*% w[j]
    S    <- sdu[, j, drop = FALSE] * rep(w[j], each = nrow(sdu))
    su   <- sqrt(rowSums((S %*% Rcor[j, j, drop = FALSE]) * S))
    coefM <- matrix(cf, ncol = 1L)
    sduM  <- matrix(su, ncol = 1L)
    covs  <- ct$label
    fcols <- integer(0)
  }
  else {
    tst <- setdiff(seq_len(P), int)
    if (!length(tst))
      stop('`formula` must have at least one term besides the intercept.', call. = FALSE)
    coefM <- coef[, tst, drop = FALSE]
    sduM  <- sdu[, tst, drop = FALSE]
    covs  <- colnames(X)[tst]

    # The F-test's columns: those of the term of interest (`groups`,
    # else the first term), without aliased ones.
    asg   <- attr(X, 'assign')
    terms <- attr(stats::terms(des$formula), 'term.labels')
    term  <- if (!is.null(des$groups) && des$groups %in% terms) match(des$groups, terms) else
             min(asg[tst])
    fcols <- which(asg[tst] == term & tst %in% est)
  }

  chol <- if (length(fcols)) t(chol(Rcor[tst[fcols], tst[fcols], drop = FALSE])) else matrix(0, 0, 0)
  mod  <- .Call(
    C_ebayes_moderate, coefM, sduM, as.double(res$df), eb$var_post,
    as.double(eb$df_prior), as.integer(fcols - 1L), chol )

  tstat <- mod$t
  dft   <- mod$df_total
  K     <- ncol(coefM)
  pval  <- 2 * stats::pt(-abs(tstat), dft)
  qq    <- stats::qt((1 + env$conf_level) / 2, dft)
  marg  <- sqrt(eb$var_post) * sduM * qq


  #--------------------------------------------------------
  # Every feature, filtered ones NaN.
  #--------------------------------------------------------
  full <- function (m) {
    out <- matrix(NaN, D, ncol(m))
    out[keep, ] <- m
    out[is.na(out)] <- NaN
    out
  }
  est_m <- full(coefM)
  t_m   <- full(tstat)
  p_m   <- full(pval)
  lo_m  <- full(coefM - marg)
  hi_m  <- full(coefM + marg)
  dft_m <- full(matrix(dft, ncol = 1L))
  ave   <- full(matrix(res$amean, ncol = 1L))[, 1]

  padj   <- p_m
  reject <- matrix(FALSE, D, K)
  for (k in seq_len(K)) {
    adj <- da_adjust(p_m[, k], env$p_adjust, env$alpha)
    padj[, k]   <- adj$p_adjusted
    reject[, k] <- adj$reject
  }

  byrow    <- function (m) as.vector(t(m))
  features <- info$features
  effect   <- if (voom) 'log2_fc' else 'estimate'

  out <- data.frame(
    feature    = rep(features, each = K),
    covariate  = rep(covs, times = D),
    est        = byrow(est_m),
    ci_lower   = byrow(lo_m),
    ci_upper   = byrow(hi_m),
    t          = byrow(t_m),
    df_total   = rep(dft_m[, 1], each = K),
    ave_expr   = rep(ave, each = K),
    p_value    = byrow(p_m),
    p_adjusted = byrow(padj),
    reject     = byrow(reject),
    stringsAsFactors = FALSE )
  names(out)[[3]] <- effect

  ftab <- NULL
  if (length(fcols)) {
    q   <- length(fcols)
    fv  <- full(matrix(mod$f, ncol = 1L))[, 1]
    # limma's F-test uses df_prior + df_residual, not capped as df_total.
    df2 <- full(matrix(eb$df_prior + res$df, ncol = 1L))[, 1]
    fp  <- stats::pf(fv, q, df2, lower.tail = FALSE)
    fp[is.na(fp)] <- NaN
    adj <- da_adjust(fp, env$p_adjust, env$alpha)
    ftab <- data.frame(
      feature    = features,
      f          = fv,
      df1        = rep(q, D),
      df2        = df2,
      p_value    = fp,
      p_adjusted = adj$p_adjusted,
      reject     = adj$reject,
      stringsAsFactors = FALSE )
    attr(ftab, 'covariates') <- covs[fcols]
  }

  by_feat <- function (v) stats::setNames(full(matrix(v, ncol = 1L))[, 1], features)
  s2_prior <- if (length(eb$var_prior) > 1L) by_feat(eb$var_prior) else eb$var_prior

  attr(out, 'method')      <- id
  attr(out, 'formula')     <- des$formula
  attr(out, 'groups')      <- des$groups
  attr(out, 'contrast')    <- env$contrast
  attr(out, 'design')      <- X
  attr(out, 'norm')        <- info$norm
  if (!voom) {
    attr(out, 'pseudocount') <- env$pseudocount
    attr(out, 'trend')       <- trend
  }
  else {
    samples <- info$samples
    attr(out, 'filtered')     <- stats::setNames(!keep, features)
    attr(out, 'lib_size')     <- stats::setNames(res$lib_size, samples)
    attr(out, 'norm_factors') <- stats::setNames(res$norm_factors, samples)
    attr(out, 'span')         <- res$span
    kept <- features[keep]
    attr(out, 'voom_xy')      <- data.frame(
      feature = kept[res$voom_i], x = res$voom_x, y = res$voom_y, stringsAsFactors = FALSE )
    attr(out, 'voom_line')    <- data.frame(x = res$line_x, y = res$line_y)
  }
  attr(out, 'df_prior')    <- eb$df_prior
  attr(out, 's2_prior')    <- s2_prior
  attr(out, 's2_post')     <- by_feat(eb$var_post)
  attr(out, 'df_residual') <- by_feat(res$df)
  attr(out, 'mean')        <- stats::setNames(ave, features)
  attr(out, 'f_test')      <- ftab
  attr(out, 'conf_level')  <- env$conf_level
  attr(out, 'alpha')       <- env$alpha
  attr(out, 'p_adjust')    <- env$p_adjust
  attr(out, 'log_base')    <- if (voom) 2 else info$log_base
  class(out) <- c(paste0('ecodive_', id), 'data.frame')

  if (details) return (list(result = out, fit = res, eb = eb))
  out
}


# For the tests: limma_voom() (voom = TRUE) or limma() returning
# list(result, fit (the C fits of the kept features; for voom, with the
# weights), eb (ebayes_squeeze()'s list)).
limma_details <- function (counts, ..., voom = TRUE) {
  f    <- if (voom) limma_voom else limma
  args <- lapply(as.list(formals(f))[-1L], eval)
  args <- utils::modifyList(args, list(...))
  env  <- list2env(c(list(counts = counts), args))
  limma_fit(env, voom, details = TRUE)
}



#------------------------------------------------------------------------------
# limma's squeezeVar(var, df, covariate) (src/ebayes.c), with its
# warnings. For limma(), limma_voom(), edger() and metagenomeseq().
# method: 'legacy' (fitFDist(), limma's eBayes(legacy = TRUE)), 'unequal'
# (fitFDistUnequalDF1(), limma 4's default for unequal df) or 'robust'
# (fitFDistUnequalDF1(robust = TRUE)). Returns list(var_post, var_prior
# (one, or one per feature with a covariate), df_prior (one per feature
# when robust), flags, df_outlier (robust: NaN without outliers)).
#------------------------------------------------------------------------------
ebayes_squeeze <- function (var, df, covariate = NULL, method = 'legacy') {
  r <- .Call(
    C_ebayes_squeeze, as.double(var), as.double(df),
    if (!is.null(covariate)) as.double(covariate),
    switch(method, legacy = 0L, unequal = 1L, robust = 2L) )
  if (bitwAnd(r$flags, 2L))
    warning(
      'More than half of the residual variances are exactly zero: the ',
      'empirical Bayes moderation is unreliable.', call. = FALSE )
  else if (bitwAnd(r$flags, 1L))
    warning(
      'Some residual variances are exactly zero; they were raised to ',
      '1e-5 times the median to estimate the prior (as limma does).', call. = FALSE )
  r
}



#' Plot a limma or limma-voom Result
#'
#' Views of a [limma_voom()] or [limma()] result: the volcano (default),
#' MA, forest and rank plots of the other DA methods (see
#' [plot.ecodive_da_ttest()]), and for [limma_voom()], voom's mean-variance
#' plot.
#'
#' * `"volcano"`: the coefficient against the adjusted p-value.
#' * `"ma"`: the coefficient against the feature's mean (`ave_expr`: log2
#'   counts per million for [limma_voom()]).
#' * `"forest"`: the coefficients and their confidence intervals (the
#'   result's `conf_level`) of the `n_features` most significant features.
#' * `"rank"`: every feature's coefficient, sorted.
#' * `"voom"` ([limma_voom()] only): limma's `voom(plot = TRUE)`: each
#'   feature's \eqn{\sqrt{\sigma}} (the square root of its residual
#'   standard deviation before weighting) against its average log2 count,
#'   with the lowess curve that gives the weights.
#'
#' @param x  The result of [limma_voom()] or [limma()].
#'
#' @param covariate  Which covariate's coefficients to plot, as named in
#'        the result's `covariate` column. Defaults to the first column of
#'        the term of interest (`groups`), or else to the first covariate.
#'
#' @param type  The plot: `"volcano"` (the default), `"ma"`, `"forest"`,
#'        `"rank"`, or (for [limma_voom()]) `"voom"`.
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
#'     res <- limma_voom(x, groups = rep(c('a', 'b'), each = 6), cpus = 1)
#'     plot(res)
#'     plot(res, type = 'ma')
#'     plot(res, type = 'voom')
plot.ecodive_limma_voom <- function (
    x, covariate = NULL, type = c('volcano', 'ma', 'forest', 'rank', 'voom'),
    labels = 10, n_features = 30, numerator = NULL, denominator = NULL, ... ) {

  type <- test_plot_type(type, c('volcano', 'ma', 'forest', 'rank', 'voom'))
  if (type == 'voom') {
    rank_only(type, numerator, denominator)
    limma_plot_voom(x, list(...))
    return (invisible(x))
  }
  limma_plot(x, covariate, type, labels, n_features, numerator, denominator, list(...))
  invisible(x)
}


#' @rdname plot.ecodive_limma_voom
#' @export
plot.ecodive_limma <- function (
    x, covariate = NULL, type = c('volcano', 'ma', 'forest', 'rank'),
    labels = 10, n_features = 30, numerator = NULL, denominator = NULL, ... ) {

  type <- test_plot_type(type, c('volcano', 'ma', 'forest', 'rank'))
  limma_plot(x, covariate, type, labels, n_features, numerator, denominator, list(...))
  invisible(x)
}


# The shared DA plots of a limma result.
limma_plot <- function (x, covariate, type, labels, n_features, num, den, args) {
  voom      <- inherits(x, 'ecodive_limma_voom')
  covariate <- da_rank_covariate(x, covariate)
  r   <- x[x$covariate == covariate, , drop = FALSE]
  est <- if (voom) r$log2_fc else r$estimate
  da_plot(
    x, type, labels, n_features, args,
    est = est, p = r$p_adjusted, reject = r$reject, feature = r$feature,
    mean = attr(x, 'mean', exact = TRUE), lo = r$ci_lower, hi = r$ci_upper,
    what     = covariate,
    est_lab  = if (voom) lfc_label(x) else da_effect_label(x, 'Coefficient'),
    mean_lab = if (voom) 'Average log2 counts per million' else
               sprintf('Mean abundance (%s)', da_norm_units(x)),
    interval = sprintf('%s confidence intervals', plot_pct(attr(x, 'conf_level', exact = TRUE))),
    num = num, den = den )
}


# voom's mean-variance plot.
limma_plot_voom <- function (x, args) {
  xy <- attr(x, 'voom_xy', exact = TRUE)
  ln <- attr(x, 'voom_line', exact = TRUE)
  if (is.null(xy) || is.null(ln))  # nocov start
    stop('This result has no voom trend: fit it again with this version of ecodive.', call. = FALSE)  # nocov end
  plot_do(
    graphics::plot.default, c(list(xy$x, xy$y), args),
    list(
      pch = 16, cex = 0.45, col = 'black', las = 1,
      main = paste('Mean-variance trend of', da_method_name(attr(x, 'method', exact = TRUE))),
      xlab = 'log2( count size + 0.5 )', ylab = 'Sqrt( standard deviation )',
      sub  = sprintf('voom: lowess span %s', format(attr(x, 'span', exact = TRUE), digits = 3)) ))
  graphics::lines(ln$x, ln$y, col = 'red', lwd = 2)
  invisible()
}
