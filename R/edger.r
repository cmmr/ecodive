# Copyright (c) 2026 ecodive authors
# Licensed under the MIT License: https://opensource.org/license/mit



#' edgeR: Quasi-Likelihood F-tests per Feature
#'
#' Negative binomial generalized linear models per feature with edgeR's
#' quasi-likelihood (QL) F-tests, as edgeR 4 and later run them by default
#' (`glmQLFit()` and `glmQLFTest()`; Chen et al. 2025): one negative
#' binomial dispersion for every feature, bias-adjusted quasi-dispersions
#' moderated by empirical Bayes, and F-tests on the moderated
#' quasi-dispersions.
#'
#' @inheritParams limma_voom
#'
#' @param counts  A numeric matrix of non-negative counts (samples
#'        \eqn{\times} features), or any of the objects listed under **Input
#'        Types**. Whole numbers are not required (edgeR's continuous
#'        generalization of the negative binomial), but the column totals
#'        must be library sizes: not proportions, CPM or rarefied values.
#'
#' @param contrast  `NULL` (the default) to test every coefficient of the
#'        design except the intercept, each on its own; or two levels of a
#'        categorical variable, `c(treatment, reference)` (of `groups`, or
#'        else the first factor of `formula` that has both), to test their
#'        difference (edgeR's `contrast`).
#'
#' @param norm  The library-size normalization, by name: `'tmm'` (the
#'        default: edgeR's TMM factors, Robinson & Oshlack 2010, as
#'        `normLibSizes()`), `'none'` (the column totals), or another
#'        size-factor norm of [size_factors()] (`'rle'`, `'rle_poscounts'`,
#'        `'css'`, `'gmpr'`), whose factors \eqn{s_i} become edgeR-style
#'        normalization factors \eqn{s_i / N_i}, scaled to a geometric mean
#'        of 1. The effective library sizes \eqn{L_i} enter the models as
#'        offsets \eqn{\log L_i}.
#'
#' @param abundance_trend  `TRUE` (the default) to let the prior
#'        quasi-dispersion depend on each feature's average log CPM, as
#'        edgeR's `glmQLFit(abundance.trend = TRUE)`; `FALSE` for one prior
#'        value.
#'
#' @param robust  `FALSE` (the default), or `TRUE` to estimate the prior
#'        robustly, as edgeR's `glmQLFit(robust = TRUE)`: features whose
#'        quasi-dispersions are outliers (very large or very small) are
#'        downweighted in the prior's estimate, and get smaller prior
#'        degrees of freedom (limma's `fitFDistUnequalDF1(robust = TRUE)`).
#'
#' @param p_adjust  How to adjust the p-values for testing many features,
#'        within each covariate: any method of [stats::p.adjust()]. Default
#'        `'BH'`, as edgeR's `topTags()` (ecodive's other DA methods
#'        default to `'holm'`).
#'
#' @return A data frame of class `ecodive_edger` with a row per feature and
#'   tested covariate (each design column but the intercept; or one row per
#'   feature for a `contrast`):
#'
#'   * `feature`, `covariate`: as the design's column names
#'     ([stats::model.matrix()]), or the contrast, such as `"status: case
#'     vs control"`.
#'   * `log2_fc`: the coefficient in log2 units, edgeR's `logFC` (fitted
#'     with a prior count of 0.125, which shrinks it slightly towards 0 and
#'     keeps it finite).
#'   * `log_cpm`: the feature's average log2 counts per million, edgeR's
#'     `logCPM`.
#'   * `f`, `df_total`: the quasi-likelihood F-statistic and its
#'     denominator degrees of freedom (the numerator's is 1).
#'   * `p_value`, `p_adjusted`, `reject` (`p_adjusted <= alpha`).
#'
#'   Attributes: `method`, `formula`, `groups`, `contrast`, `design`,
#'   `norm`, `filtered` (per feature), `lib_size` (the effective library
#'   sizes) and `norm_factors`; `dispersion` (the negative binomial
#'   dispersion \eqn{\phi}), `average_ql` (edgeR's `average.ql.dispersion`
#'   \eqn{a}); per feature `s2` and `s2_post` (the raw and moderated
#'   quasi-dispersions), `df_residual` (the adjusted residual degrees of
#'   freedom) and `mean` (the average log CPM that the prior trend uses);
#'   `df_prior` (one value, or one per feature with `robust`) and
#'   `s2_prior` (one value, or one per feature with `abundance_trend`);
#'   `df_outlier` (with `robust`: the prior degrees of freedom of an extreme
#'   outlier, `NaN` when there are none); `f_test`, a data frame of the
#'   F-test of all the
#'   columns of the term of interest at once (`groups`, else the first
#'   term; edgeR's `glmQLFTest(coef = )` of several coefficients), with
#'   columns `feature`, `f`, `df1`, `df2`, `p_value`, `p_adjusted`,
#'   `reject` (`NULL` with a `contrast`); `abundance_trend`, `robust`,
#'   `alpha`, `p_adjust` and `log_base` (2).
#'
#' @details
#' **The model.** The counts \eqn{y_{gi}} of feature \eqn{g} follow a
#' negative binomial distribution with mean \eqn{\mu_{gi}}, \eqn{\log
#' \mu_{gi} = x_i^\top \beta_g + \log L_i}, and variance \eqn{a \mu_{gi} +
#' \phi \mu_{gi}^2}, scaled by a quasi-dispersion \eqn{\sigma_g^2} per
#' feature (Lund et al. 2012). The negative binomial dispersion \eqn{\phi}
#' is common to every feature: it maximizes the Cox-Reid adjusted profile
#' likelihood (McCarthy et al. 2012) summed over the most abundant features
#' (the top \eqn{s G} by average log CPM, \eqn{s} from edgeR's
#' `chooseLowessSpan()`), at most 4. The *average quasi-dispersion*
#' \eqn{a} (edgeR's `average.ql.dispersion`, at least 1) scales the
#' Poisson part of the variance; the models are fitted at dispersion
#' \eqn{\phi / a}.
#'
#' **Bias-adjusted quasi-dispersions** (edgeR 4). Each observation's unit
#' deviance \eqn{d_{gi}} is treated as a scaled chi-square variable whose
#' mean and variance match the exact mean \eqn{E} and variance \eqn{V} of
#' the negative binomial unit deviance at its fitted mean: its adjusted
#' deviance is \eqn{2 E d_{gi} / V} on \eqn{2 E^2 / V (1 - h_{gi})} degrees
#' of freedom (\eqn{h_{gi}} the leverage). Their sums give each feature's
#' quasi-dispersion \eqn{s_g^2} and its (fractional) residual degrees of
#' freedom \eqn{d_g}, unbiased even for very small counts, where the
#' classical deviances are not.
#'
#' **Empirical Bayes.** The \eqn{s_g^2} are moderated towards a prior
#' \eqn{s_0^2} (a trend in average log CPM with `abundance_trend`) with
#' \eqn{d_0} prior degrees of freedom, estimated as limma's
#' `fitFDistUnequalDF1()` does (weighted moments for the scale, profile
#' maximum likelihood for \eqn{d_0}), and the posterior is \eqn{\tilde
#' s_g^2 = (d_0 s_0^2 + d_g s_g^2) / (d_0 + d_g)}. With `robust = TRUE`,
#' features whose quasi-dispersions are unusually large or small under the
#' first fit (Benjamini-Hochberg adjusted two-sided p-values up to 0.3) are
#' downweighted (by those adjusted p-values) in a second fit, and each
#' feature gets its own \eqn{d_0}, smaller the more it looks like an
#' outlier (down to `df_outlier`).
#'
#' **The F-test.** Each coefficient (or contrast) is tested by refitting
#' the model without it: \eqn{F_g = \max(D^0_g - D_g, 0) / \tilde s_g^2},
#' the deviances' difference over the moderated quasi-dispersion, on 1 and
#' \eqn{\min(d_0 + d_g, G (n - p))} degrees of freedom.
#'
#' **Filtering.** As [limma_voom()]: `filter = TRUE` keeps the features
#' with enough counts (edgeR's `filterByExpr()` with its defaults), and
#' library sizes and normalization are then computed over the kept
#' features, as the edgeR User's Guide does.
#'
#' **Benchmarks.** edgeR's false discovery rate is inflated on microbiome
#' data in every major benchmark: Nearing et al. (2022) found many
#' significant features and many false positives under random labels, and
#' recommend against it; Hawinkel et al. (2019) and Yang & Chen (2022)
#' found it did not control the FDR; and Pelto et al. (2025), who ran
#' this very quasi-likelihood pipeline, found it the most sensitive but
#' among the most inconsistent methods, with 18% of raw p-values below 0.05
#' under permuted labels. Compare with [da_sensitivity()], [da_lm()],
#' [limma()] and [maaslin3()] before relying on it. Like the other DA
#' methods here, it compares abundances relative to each sample's
#' (normalized) total, not absolute abundances.
#'
#' **Differences from edgeR.** Every covariate is tested at once (edgeR's
#' `glmQLFTest()` tests one `coef` per call); every feature is reported,
#' filtered ones flagged; `filter = TRUE` by default (edgeR leaves
#' filtering to the user). The exact mean and variance of the unit
#' deviances are computed by summing the negative binomial distribution;
#' edgeR approximates them with Chebyshev polynomials (statmod's
#' `expectedDeviance()`), which differ from the exact values by about
#' \eqn{10^{-4}} relative for most means, and by up to a few percent for
#' means below 0.01 with large dispersions: quasi-dispersions, F-statistics
#' and p-values agree with edgeR's to about that. Models other than one-way
#' layouts are fitted to convergence (edgeR stops its Levenberg iterations
#' at a tolerance of \eqn{10^{-6}}). edgeR's likelihood-ratio and exact
#' tests are [edger_lrt()] and [edger_exact()]. Not offered: prior or
#' observation weights, preset dispersions, `glmTreat()`, the legacy
#' pipeline (`legacy = TRUE`), and the TMMwsp normalization.
#'
#' **Computation.** Every per-feature fit runs in parallel, each feature on
#' its own; the dispersion's likelihood sum, the average quasi-dispersion
#' and the empirical Bayes step run in a fixed order. Results are identical
#' for any number of `cpus`.
#'
#' @inheritSection documentation Input Types
#'
#' @references
#' Chen, Y., Chen, L., Lun, A. T. L., Baldoni, P. L., & Smyth, G. K.
#' (2025). edgeR v4: powerful differential analysis of sequencing data with
#' expanded functionality and improved support for small counts and larger
#' datasets. *Nucleic Acids Research*, 53(2), gkaf018.
#' \doi{10.1093/nar/gkaf018}
#'
#' Lund, S. P., Nettleton, D., McCarthy, D. J., & Smyth, G. K. (2012).
#' Detecting differential expression in RNA-sequence data using
#' quasi-likelihood with shrunken dispersion estimates. *Statistical
#' Applications in Genetics and Molecular Biology*, 11(5).
#' \doi{10.1515/1544-6115.1826}
#'
#' McCarthy, D. J., Chen, Y., & Smyth, G. K. (2012). Differential
#' expression analysis of multifactor RNA-Seq experiments with respect to
#' biological variation. *Nucleic Acids Research*, 40, 4288-4297.
#' \doi{10.1093/nar/gks042}
#'
#' Chen, Y., Lun, A. T. L., & Smyth, G. K. (2016). From reads to genes to
#' pathways: differential expression analysis of RNA-Seq experiments using
#' Rsubread and the edgeR quasi-likelihood pipeline. *F1000Research*, 5,
#' 1438. \doi{10.12688/f1000research.8987.2}
#'
#' Robinson, M. D., McCarthy, D. J., & Smyth, G. K. (2010). edgeR: a
#' Bioconductor package for differential expression analysis of digital
#' gene expression data. *Bioinformatics*, 26, 139-140.
#' \doi{10.1093/bioinformatics/btp616}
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
#' Yang, L., & Chen, J. (2022). A comprehensive evaluation of microbial
#' differential abundance analysis methods: current status and potential
#' solutions. *Microbiome*, 10, 130. \doi{10.1186/s40168-022-01320-0}
#'
#' Pelto, J., Auranen, K., Kujala, J. V., & Lahti, L. (2025). Elementary
#' methods provide more replicable results in microbial differential
#' abundance analysis. *Briefings in Bioinformatics*, 26(2), bbaf130.
#' \doi{10.1093/bib/bbaf130}
#'
#' @seealso [edger_lrt()], [edger_exact()], [da_test()], [limma_voom()],
#'   [deseq2()], [da_sensitivity()], [size_factors()],
#'   [plot.ecodive_edger()].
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
#'     res <- edger(x, groups = grp, cpus = 1)
#'     res
#'     plot(res)
#'     plot(res, type = 'ql_disp')
#'
edger <- function (
    counts, formula = NULL, data = NULL, groups = NULL, contrast = NULL,
    margin = 1L, norm = 'tmm', filter = TRUE, abundance_trend = TRUE,
    robust = FALSE, alpha = 0.05, p_adjust = 'BH', cpus = n_cpus() ) {

  edger_fit(environment())
}



#------------------------------------------------------------------------------
# edger(): checks, the C pipeline, empirical Bayes, F-tests, the result.
# dispersion: NA to estimate (only edger_details() sets it).
#------------------------------------------------------------------------------
edger_fit <- function (env, details = FALSE, dispersion = NA_real_) {

  flag <- function (arg) {
    v <- env[[arg]]
    if (!isTRUE(v) && !isFALSE(v)) stop('`', arg, '` must be TRUE or FALSE.', call. = FALSE)
    v
  }

  opts <- c('tmm', 'none', 'rle', 'rle_poscounts', 'css', 'gmpr')
  norm <- env$norm
  if (!is.character(norm) || length(norm) != 1L || is.na(norm) || !tolower(norm) %in% opts)
    stop(
      "`norm` must be one of 'tmm', 'none', 'rle', 'rle_poscounts', 'css', ",
      "or 'gmpr'.", call. = FALSE )
  env$norm        <- tolower(norm)
  env$pseudocount <- NULL
  filter <- flag('filter')
  trend  <- flag('abundance_trend')
  robust <- flag('robust')

  info <- da_input(env)
  D    <- info$D
  n    <- info$n

  counts <- env$counts
  pkg  <- get_matrix_package(counts)
  vals <- switch(pkg, base = counts, slam = counts$v, Matrix = counts@x)
  if (any(vals < 0))
    stop('`counts` must not contain negative values.', call. = FALSE)
  remove('vals', 'counts')

  des <- da_design(env$formula, env$data, env$groups, info$samples, n, 'edger')
  X   <- des$X
  P   <- ncol(X)
  dX  <- X
  attributes(dX) <- list(dim = dim(X))
  storage.mode(dX) <- 'double'
  tst  <- edger_tests(des, dX, env$contrast)
  red  <- tst$red
  cw   <- tst$cw
  covs <- tst$covs
  fcols <- tst$fcols
  K <- ncol(cw)


  #--------------------------------------------------------
  # The fits (C).
  #--------------------------------------------------------
  res <- .Call(
    C_edger, env$counts, env$margin, match(info$norm, NORM_NAMES) - 1L, dX,
    lapply(red, function (m) { storage.mode(m) <- 'double'; m }), filter,
    as.double(dispersion), env$cpus, details )
  keep <- res$keep
  G    <- sum(keep)


  #--------------------------------------------------------
  # Empirical Bayes (limma's fitFDistUnequalDF1()), F-tests.
  #--------------------------------------------------------
  eb <- ebayes_squeeze(
    res$s2, res$df, if (trend) res$ave_log_cpm, method = if (robust) 'robust' else 'unequal' )

  df_res   <- G * (n - P)
  df_total <- pmin(eb$df_prior + res$df, df_res)
  lr       <- res$lr
  fstat    <- pmax(lr[, seq_len(K), drop = FALSE], 0) / eb$var_post
  pval     <- stats::pf(fstat, 1, df_total, lower.tail = FALSE)
  lfc      <- (res$coef %*% cw) / log(2)


  #--------------------------------------------------------
  # Every feature, filtered ones NaN.
  #--------------------------------------------------------
  full <- function (m) {
    out <- matrix(NaN, D, ncol(m))
    out[keep, ] <- m
    out[is.na(out)] <- NaN
    out
  }
  lfc_m <- full(lfc)
  f_m   <- full(fstat)
  p_m   <- full(pval)
  dft   <- full(matrix(df_total, ncol = 1L))[, 1]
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
    f          = byrow(f_m),
    df_total   = rep(dft, each = K),
    p_value    = byrow(p_m),
    p_adjusted = byrow(padj),
    reject     = byrow(reject),
    stringsAsFactors = FALSE )

  ftab <- NULL
  if (length(fcols) > 1L) {
    q    <- length(fcols)
    fv   <- pmax(lr[, K + 1L], 0) / q / eb$var_post
    fp   <- stats::pf(fv, q, df_total, lower.tail = FALSE)
    fv   <- full(matrix(fv, ncol = 1L))[, 1]
    fp   <- full(matrix(fp, ncol = 1L))[, 1]
    adj  <- da_adjust(fp, env$p_adjust, env$alpha)
    ftab <- data.frame(
      feature    = features,
      f          = fv,
      df1        = rep(q, D),
      df2        = dft,
      p_value    = fp,
      p_adjusted = adj$p_adjusted,
      reject     = adj$reject,
      stringsAsFactors = FALSE )
    attr(ftab, 'covariates') <- covs[fcols]
  }

  by_feat  <- function (v) stats::setNames(full(matrix(v, ncol = 1L))[, 1], features)
  s2_prior <- if (length(eb$var_prior) > 1L) by_feat(eb$var_prior) else eb$var_prior
  samples  <- info$samples

  attr(out, 'method')          <- 'edger'
  attr(out, 'formula')         <- des$formula
  attr(out, 'groups')          <- des$groups
  attr(out, 'contrast')        <- env$contrast
  attr(out, 'design')          <- X
  attr(out, 'norm')            <- info$norm
  attr(out, 'filtered')        <- stats::setNames(!keep, features)
  attr(out, 'lib_size')        <- stats::setNames(res$lib_size, samples)
  attr(out, 'norm_factors')    <- stats::setNames(res$norm_factors, samples)
  attr(out, 'dispersion')      <- res$dispersion
  attr(out, 'average_ql')      <- res$average_ql
  attr(out, 'df_prior')        <- if (robust) by_feat(eb$df_prior) else eb$df_prior
  attr(out, 'df_outlier')      <- if (robust) eb$df_outlier
  attr(out, 's2_prior')        <- s2_prior
  attr(out, 's2')              <- by_feat(res$s2)
  attr(out, 's2_post')         <- by_feat(eb$var_post)
  attr(out, 'df_residual')     <- by_feat(res$df)
  attr(out, 'mean')            <- by_feat(res$ave_log_cpm)
  attr(out, 'f_test')          <- ftab
  attr(out, 'abundance_trend') <- trend
  attr(out, 'robust')          <- robust
  attr(out, 'alpha')           <- env$alpha
  attr(out, 'p_adjust')        <- env$p_adjust
  attr(out, 'log_base')        <- 2
  class(out) <- c('ecodive_edger', 'data.frame')

  if (details) return (list(result = out, fit = res, eb = eb))
  out
}


# For the tests: edger() returning list(result, fit (the C list, with
# unit matrices of the kept features), eb), optionally at a given NB
# dispersion.
edger_details <- function (counts, ..., dispersion = NA_real_) {
  args <- lapply(as.list(formals(edger))[-1L], eval)
  args <- utils::modifyList(args, list(...))
  env  <- list2env(c(list(counts = counts), args))
  edger_fit(env, details = TRUE, dispersion = dispersion)
}


#------------------------------------------------------------------------------
# The tests of edger() and edger_lrt(): each a reduced design (the design
# without the column, or for a contrast its null space), the log fold
# changes' weights (cw, p x K), the covariates' labels, and the term of
# interest's columns (fcols: tested together, as one more reduced design,
# when it has more than one).
#------------------------------------------------------------------------------
edger_tests <- function (des, dX, contrast) {
  X   <- des$X
  P   <- ncol(X)
  int <- des$intercept + 1L
  ct  <- deseq2_contrast(contrast, des)
  if (!is.null(ct)) {
    N <- qr.Q(qr(matrix(ct$vec, ncol = 1L)), complete = TRUE)[, -1L, drop = FALSE]
    return (list(
      red = list(dX %*% N), cw = matrix(ct$vec, ncol = 1L), covs = ct$label,
      fcols = integer(0) ))
  }
  tst <- setdiff(seq_len(P), int)
  if (!length(tst))
    stop('`formula` must have at least one term besides the intercept.', call. = FALSE)
  red  <- lapply(tst, function (j) dX[, -j, drop = FALSE])
  cw   <- diag(P)[, tst, drop = FALSE]
  covs <- colnames(X)[tst]

  # The term of interest (`groups`, else the first term): its columns
  # tested together when it has more than one.
  asg   <- attr(X, 'assign')
  terms <- attr(stats::terms(des$formula), 'term.labels')
  term  <- if (!is.null(des$groups) && des$groups %in% terms) match(des$groups, terms) else
           min(asg[tst])
  fcols <- which(asg[tst] == term)
  if (length(fcols) > 1L) red <- c(red, list(dX[, -tst[fcols], drop = FALSE]))
  list(red = red, cw = cw, covs = covs, fcols = fcols)
}



#' Plot an edgeR Result
#'
#' Views of an [edger()] result: the volcano (default), MA and rank plots
#' of the other DA methods (see [plot.ecodive_da_ttest()]), and edgeR's
#' quasi-dispersion plot.
#'
#' * `"volcano"`: the log2 fold change against the adjusted p-value.
#' * `"ma"`: the log2 fold change against the feature's average log2
#'   counts per million (edgeR's `plotMD()`).
#' * `"rank"`: every feature's log2 fold change, sorted.
#' * `"ql_disp"`: edgeR's `plotQLDisp()`: the quarter-root of each
#'   feature's raw and moderated quasi-dispersions against its average log
#'   CPM, with the prior (trend).
#'
#' @param x  The result of [edger()].
#'
#' @param covariate  Which covariate's log fold changes to plot, as named
#'        in the result's `covariate` column. Defaults to the first column
#'        of the term of interest (`groups`), or else to the first
#'        covariate.
#'
#' @param type  The plot: `"volcano"` (the default), `"ma"`, `"rank"` or
#'        `"ql_disp"`.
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
#'     res <- edger(x, groups = rep(c('a', 'b'), each = 6), cpus = 1)
#'     plot(res)
#'     plot(res, type = 'ma')
#'     plot(res, type = 'ql_disp')
plot.ecodive_edger <- function (
    x, covariate = NULL, type = c('volcano', 'ma', 'rank', 'ql_disp'),
    labels = 10, numerator = NULL, denominator = NULL, ... ) {

  type <- test_plot_type(type, c('volcano', 'ma', 'rank', 'ql_disp'))
  if (type == 'ql_disp') {
    rank_only(type, numerator, denominator)
    edger_plot_ql(x, list(...))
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


# edgeR's plotQLDisp(): quarter-roots of the raw and squeezed
# quasi-dispersions against the average log CPM, with the prior.
edger_plot_ql <- function (x, args) {
  a  <- attr(x, 'mean', exact = TRUE)
  s2 <- attr(x, 's2', exact = TRUE)
  sp <- attr(x, 's2_post', exact = TRUE)
  pr <- attr(x, 's2_prior', exact = TRUE)
  if (is.null(a) || is.null(s2) || is.null(sp))  # nocov start
    stop('This result has no quasi-dispersions: fit it again with this version of ecodive.', call. = FALSE)  # nocov end
  i  <- which(is.finite(a) & is.finite(s2) & is.finite(sp))
  qr <- function (v) v^0.25
  plot_do(
    graphics::plot.default, c(list(a[i], qr(s2[i])), args),
    list(
      pch = 16, cex = 0.45, col = 'black', las = 1,
      ylim = range(qr(c(s2[i], sp[i])), na.rm = TRUE),
      main = paste('Quasi-dispersions of', da_method_name(attr(x, 'method', exact = TRUE))),
      xlab = 'Average log2 counts per million', ylab = 'Quarter-root mean deviance',
      sub  = sprintf(
        'NB dispersion %s; prior df %s',
        format(attr(x, 'dispersion', exact = TRUE), digits = 3),
        edger_df_label(attr(x, 'df_prior', exact = TRUE)) ) ))
  graphics::points(a[i], qr(sp[i]), pch = 16, cex = 0.45, col = 'red')
  if (length(pr) > 1L) {
    o <- order(a[i])
    graphics::lines(a[i][o], qr(pr[i][o]), col = 'blue', lwd = 2)
  }
  else graphics::abline(h = qr(pr), col = 'blue', lwd = 2)
  graphics::legend(
    'topright', legend = c('Raw', 'Squeezed', 'Trend'), bty = 'n',
    col = c('black', 'red', 'blue'), pch = c(16, 16, NA), lty = c(NA, NA, 1) )
  invisible()
}


# The prior df for a plot's subtitle: the value, or (robust) the median of
# the features' values.
edger_df_label <- function (d) {
  if (length(d) > 1L) paste('median', format(stats::median(d, na.rm = TRUE), digits = 3))
  else format(d, digits = 3)
}
