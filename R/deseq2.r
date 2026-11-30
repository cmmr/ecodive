# Copyright (c) 2026 ecodive authors
# Licensed under the MIT License: https://opensource.org/license/mit
#
# DESeq2, written clean room from Love, Huber & Anders (2014), the
# documentation of DESeq2 1.42.1 and PyDESeq2 0.6.0, and both packages'
# outputs; neither's code (LGPL, MIT) was read. How each rule was settled
# from outputs is recorded in plans/deseq2.md. The per-feature work is in
# src/deseq2.c.



#' Negative Binomial Models for Differential Abundance (DESeq2)
#'
#' Tests each feature for differential abundance with DESeq2 (Love, Huber &
#' Anders 2014): a negative binomial generalized linear model per feature,
#' with sample size factors and a dispersion shrunk towards a trend shared
#' by all features; Wald or likelihood ratio tests, outlier handling by
#' Cook's distances, and independent filtering. Optionally, log fold
#' changes shrunk with a heavy-tailed prior (apeglm's, Zhu et al. 2019).
#'
#' @inheritParams linda
#'
#' @param counts  A numeric matrix of counts (samples \eqn{\times}
#'        features), or any of the objects listed under **Input Types**.
#'        Whole numbers only: DESeq2 models counts, not proportions or
#'        normalized values. Features that are zero in every sample get
#'        `NA` results.
#'
#' @param formula  The model, a one-sided formula over the columns of
#'        `data`, such as `~ status + age`, or the same as a string. Every
#'        factor (and character or logical column) is coded with treatment
#'        contrasts, its first level (in sorted order, or a factor's own
#'        order) the reference, as DESeq2 does. Fixed effects only. `NULL`
#'        (the default) is `~ groups`.
#'
#' @param contrast  `NULL` (the default) for a row per feature and design
#'        column (every one but the intercept), or `c(treatment,
#'        reference)`: two levels of a factor of `formula` (`groups`, if it
#'        is one), for a row per feature with the log2 fold change of
#'        `treatment` over `reference` (DESeq2's `results(contrast = c(var,
#'        treatment, reference))`).
#'
#' @param norm  The size factors: `'rle_poscounts'` (the default; DESeq2's
#'        `type = "poscounts"`, which works when every feature has zeros, as
#'        in most microbiome tables), `'rle'` (DESeq2's default median of
#'        ratios, `type = "ratio"`, which needs a feature that is non-zero
#'        in every sample), `'iterate'` (DESeq2's `type = "iterate"`), any
#'        other size factor of [size_factors()] (`'css'`, `'tmm'`,
#'        `'gmpr'`), or a vector of positive size factors, one per sample.
#'
#' @param fit_type  The trend of the dispersions on the mean:
#'        `'parametric'` (the default; \eqn{a_0 + a_1 / \mu}) or `'mean'`
#'        (a constant). See **Dispersions**.
#'
#' @param cooks  `TRUE` (the default) to give a feature with an outlying
#'        count (by Cook's distance; see **Outliers**) the p-value `NA`.
#'
#' @param refit_outliers  `TRUE` (the default) to replace the outlying
#'        counts of samples in cells (design rows) with at least
#'        `min_replicates` samples and refit those features.
#'
#' @param min_replicates  The smallest cell in which outliers are replaced
#'        (DESeq2's `minReplicatesForReplace`). Default `7`; `Inf` for none.
#'
#' @param independent_filter  `TRUE` (the default) to filter the features
#'        by their mean normalized count before adjusting the p-values (see
#'        **Independent filtering**).
#'
#' @param alpha  The significance level behind `reject`, which also sets the
#'        target of the independent filtering (so it changes `p_adjusted`
#'        too). Default `0.05`, as ecodive's other methods (DESeq2's
#'        `results()` uses `0.1`).
#'
#' @param p_adjust  How to adjust the p-values over features, per
#'        covariate: `'BH'` (the default, as DESeq2) or any other method of
#'        [stats::p.adjust()]. `NA` p-values are left out of the family.
#'
#' @param test  `'wald'` (the default) for Wald tests of each coefficient
#'        (or the contrast), or `'lrt'` for a likelihood ratio test of
#'        `formula` against `reduced`.
#'
#' @param reduced  For `test = 'lrt'`: the reduced model, a formula nested
#'        in `formula`, such as `~ 1` or `~ age`.
#'
#' @param lfc_threshold  A log2 fold change threshold for the Wald tests
#'        (DESeq2's `lfcThreshold`): see `alternative`. Default `0`.
#'
#' @param alternative  The alternative hypothesis of the Wald tests, for a
#'        log2 fold change \eqn{\beta} and `lfc_threshold` \eqn{t}:
#'        `'two.sided'` (the default; \eqn{|\beta| > t}, DESeq2's
#'        `"greaterAbs"`), `'equivalence'` (\eqn{|\beta| < t},
#'        `"lessAbs"`), `'greater'` (\eqn{\beta > t}) or `'less'`
#'        (\eqn{\beta < -t}).
#'
#' @param shrink  `'none'` (the default) or `'apeglm'`, to add log fold
#'        changes shrunk with apeglm's adaptive Cauchy prior (see
#'        **Shrinkage**). The tests are unchanged.
#'
#' @return A data frame of class `c('ecodive_deseq2', 'data.frame')` with a
#'   row per feature and covariate (every design column but the intercept;
#'   one per feature with `contrast` or `test = 'lrt'`), in the order of
#'   `counts`:
#'
#'   * `feature`: the feature's name, or its index as text.
#'   * `covariate`: the design column, as [stats::model.matrix()] names it
#'     (`'statussick'`, `'age'`); with `contrast`, such as `'status: sick
#'     vs healthy'`; with `test = 'lrt'`, the terms of `formula` that
#'     `reduced` drops (such as `'status'`).
#'   * `base_mean`: the mean of the feature's normalized counts.
#'   * `log2_fc`: the log2 fold change (the maximum likelihood estimate of
#'     the coefficient, or of the contrast). With `test = 'lrt'`, of the
#'     last design column that `reduced` drops (or of `contrast`).
#'   * `lfc_se`: its standard error.
#'   * `stat`: the Wald statistic, or the likelihood ratio statistic.
#'   * `p_value`: its p-value; `NA` for features flagged by Cook's
#'     distance and those zero everywhere.
#'   * `p_adjusted`: adjusted with `p_adjust`, per covariate; `NA` also
#'     for the features below the independent filter's threshold.
#'   * `reject`: `p_adjusted < alpha` (`FALSE` where `NA`).
#'   * With `shrink = 'apeglm'`: `log2_fc_shrunk` and `lfc_se_shrunk`, the
#'     posterior mode and standard deviation (log2).
#'
#'   Attributes: `method` (`'deseq2'`), `formula`, `groups` (the term of
#'   interest, or `NULL`), `contrast`, `design` (the model matrix), `norm`,
#'   `size_factors` (named by sample), `fit_type` (the trend used: it may
#'   have fallen back to `'mean'`), `trend` (its coefficients `c(a0, a1)`,
#'   or `c(mean = )`), `prior_var` (the prior variance of the log
#'   dispersions), `test`, `alpha`, `p_adjust`, `filter_threshold` (per
#'   covariate, the base mean below which features were filtered; `NA`
#'   without filtering), `log_base` (`2`), with `shrink`, `shrink_scale`
#'   (the Cauchy prior's scale, natural log, per covariate), and per
#'   feature (named by feature): `dispersion` (the final dispersion),
#'   `disp_gene` (gene-wise), `disp_trend`, `disp_map`, `disp_outlier`
#'   (kept its gene-wise dispersion), `cooks_outlier` (p-value set to `NA`),
#'   `refitted` (outliers replaced), `converged` and `mean` (the log2 base
#'   mean). [plot()] draws volcano, MA, forest, rank and dispersion plots of
#'   them ([plot.ecodive_deseq2()]).
#'
#' @details
#' **The model.** The counts \eqn{K_{ij}} of feature \eqn{i} in sample
#' \eqn{j} are negative binomial with mean \eqn{\mu_{ij} = s_j q_{ij}} and
#' variance \eqn{\mu_{ij} + \alpha_i \mu_{ij}^2}, with \eqn{\log q_{ij} =
#' x_j^\top \beta_i}: \eqn{s_j} is the sample's size factor (`norm`),
#' \eqn{\alpha_i} the feature's dispersion, and the coefficients
#' \eqn{\beta_i} (reported in log2) are log fold changes. Size factors
#' make this a relative (compositional) analysis, like ecodive's other DA
#' methods, with no further compositional correction. The default
#' `'rle_poscounts'` is the median ratio of each sample's positive counts
#' to the features' geometric means over their positive counts (the
#' DESeq2 vignette's advice for microbiome data, from phyloseq's).
#'
#' **Dispersions.** Each feature's gene-wise dispersion maximizes the
#' Cox-Reid adjusted profile likelihood (McCarthy et al. 2012). A trend on
#' the mean normalized count \eqn{\bar\mu} is fitted to them, either
#' \eqn{a_0 + a_1 / \bar\mu} by a gamma GLM with identity link, refitted
#' without the features whose ratio to the fit is below \eqn{10^{-4}} or at
#' least 15 (`'parametric'`; if that fails, `'mean'` is used, with a
#' warning), or their 0.1%-trimmed mean (`'mean'`). The final (MAP)
#' dispersion adds a normal prior on \eqn{\log \alpha} around the trend,
#' whose variance is the squared MAD of the log residuals less their
#' expected sampling variance \eqn{\psi_1((n - p)/2)} (at least 0.25).
#' Features more than two residual SDs above the trend keep their
#' gene-wise dispersion.
#'
#' **Tests.** The coefficients are fitted by iteratively reweighted least
#' squares, with a tiny ridge penalty (\eqn{10^{-6}} per log2 coefficient)
#' as DESeq2's. The Wald test divides each log2 fold change by its
#' standard error; with `lfc_threshold`, it tests against that threshold.
#' The likelihood ratio test compares the deviances of `formula` and
#' `reduced`, fitted with the same dispersions, to a \eqn{\chi^2}
#' distribution with the difference in their number of columns as degrees
#' of freedom.
#'
#' **Outliers.** Cook's distances measure each count's influence on its
#' feature's fit, against a robust dispersion. A feature whose largest
#' distance (over samples in cells, distinct rows of the design, with at
#' least 3 samples) exceeds the 0.99 quantile of \eqn{F(p, n - p)} gets
#' the p-value `NA`, unless at least 3 samples count more than the sample
#' with that distance. With `refit_outliers`, outlying counts of samples
#' in cells with at least `min_replicates` samples are first replaced by
#' the feature's 20%-trimmed mean of normalized counts times the size
#' factor, and the feature is refitted (with the trend and prior already
#' fitted); only the other cells' samples then count for `NA`.
#'
#' **Independent filtering.** Features with a low mean normalized count
#' rarely reach significance. At 50 quantiles of the base means, the
#' number of rejections at `alpha` is counted after adjusting the p-values
#' of the features above the quantile; the threshold is the lowest whose
#' count is within one residual standard deviation of the maximum of a
#' [stats::lowess()] fit to those counts (Bourgon et al. 2010). Features
#' below it get `p_adjusted = NA`. ecodive also filters this way with a
#' `p_adjust` other than BH.
#'
#' **Shrinkage.** With `shrink = 'apeglm'`, each covariate's coefficient
#' (or the contrast's, as the coefficient of the design releveled to its
#' reference) gets a Cauchy prior with scale \eqn{\min(\sqrt{A}, 1)},
#' \eqn{A} the maximum likelihood variance of the true effects given the
#' MLEs and their standard errors; the other coefficients get
#' \eqn{N(0, 15^2)}. The shrunk log2 fold change is the posterior mode, its
#' standard error the posterior SD from the observed information. These
#' are better estimates of effect sizes for ranking and plotting; the
#' tests stay on the MLEs, as DESeq2 recommends.
#'
#' **Benchmarks.** DESeq2 is the most used count model for microbiome
#' data, but in benchmarks on real data it was among the most sensitive
#' and least consistent methods (Pelto et al. 2025, where 10.5% of its
#' unadjusted p-values fell below 0.05 with permuted labels), did not
#' control false discoveries (Wirbel et al. 2024; also Weiss et al. 2017,
#' Hawinkel et al. 2019), and was intermediate in Nearing et al. (2022).
#' Check its findings with [da_sensitivity()] and with the plain tests
#' ([da_wilcoxon()], [da_lm()]).
#'
#' **Differences from DESeq2 and PyDESeq2.** Written from DESeq2 1.42.1's
#' documentation and the outputs of DESeq2 and PyDESeq2 0.6.0 (their code
#' was not read). Given the same dispersions, coefficients, standard
#' errors, statistics, p-values, Cook's distances and the independent
#' filter equal DESeq2's to rounding. Otherwise:
#'
#' * Dispersions are solved to full precision. DESeq2's line search and
#'   PyDESeq2's optimizer stop short (DESeq2's gene-wise estimates are
#'   often 1e-4 to 10% from the optimum), so ecodive's dispersions, and
#'   all that follows, differ slightly; their likelihood is never lower.
#' * When the parametric trend fails, ecodive uses `'mean'`; DESeq2 a
#'   local regression (locfit), which ecodive doesn't offer.
#' * With 3 or fewer residual degrees of freedom, DESeq2 estimates the
#'   prior variance by simulation; ecodive by maximum likelihood under the
#'   same model (with a warning). The two differ slightly.
#' * Where IRLS fails (DESeq2 then uses `optim()`), ecodive maximizes the
#'   penalized likelihood by Newton steps, to full precision; DESeq2's
#'   leverages for those features (and so their Cook's distances) are
#'   not those of its final fit, ecodive's are.
#' * With `test = 'lrt'`, `log2_fc` is that of the last design column
#'   that `reduced` drops; DESeq2 reports the design's last coefficient
#'   (the same when the tested term comes last in `formula`).
#' * Shrinkage: the prior scale is solved exactly (apeglm finds it to
#'   about 1e-4), and the posterior mode to full precision; refitted
#'   features use their replaced counts (DESeq2's `lfcShrink()` uses the
#'   original counts); a contrast may be shrunk. Not offered: DESeq2's
#'   `type = "normal"` and `"ashr"` shrinkage.
#' * `norm = 'iterate'` follows DESeq2's description (alternating
#'   intercept-only dispersions and a likelihood of the best-fitting 95%
#'   of features), solved to full precision; DESeq2's factors differ by
#'   about 1e-3.
#' * Every covariate is reported at once; `alpha` defaults to 0.05; the
#'   default `norm` is `'rle_poscounts'`. Not offered: `fitType =
#'   "local"` or `"glmGamPoi"`, the VST and rlog transforms, observation
#'   weights, and per-sample normalization factors.
#'
#' **Computation.** The table is read by feature from its sparse form, and
#' every feature's fits run in C, threaded over features (`cpus`); results
#' are identical for any number of threads.
#'
#' @section Same names in other packages:
#' None known: DESeq2's own entry point is `DESeq()`, PyDESeq2's
#' `DeseqDataSet.deseq2()`.
#'
#' @inheritSection documentation Input Types
#'
#' @references
#' Love, M. I., Huber, W., & Anders, S. (2014). Moderated estimation of
#' fold change and dispersion for RNA-seq data with DESeq2. *Genome
#' Biology*, 15, 550. \doi{10.1186/s13059-014-0550-8}
#'
#' Muzellec, B., Teleńczuk, M., Cabeli, V., & Andreux, M. (2023).
#' PyDESeq2: a python package for bulk RNA-seq differential expression
#' analysis. *Bioinformatics*, 39(9), btad547.
#' \doi{10.1093/bioinformatics/btad547}
#'
#' McCarthy, D. J., Chen, Y., & Smyth, G. K. (2012). Differential
#' expression analysis of multifactor RNA-Seq experiments with respect to
#' biological variation. *Nucleic Acids Research*, 40, 4288-4297.
#' \doi{10.1093/nar/gks042}
#'
#' Zhu, A., Ibrahim, J. G., & Love, M. I. (2019). Heavy-tailed prior
#' distributions for sequence count data: removing the noise and
#' preserving large differences. *Bioinformatics*, 35, 2084-2092.
#' \doi{10.1093/bioinformatics/bty895}
#'
#' Bourgon, R., Gentleman, R., & Huber, W. (2010). Independent filtering
#' increases detection power for high-throughput experiments. *PNAS*, 107,
#' 9546-9551. \doi{10.1073/pnas.0914005107}
#'
#' Cleveland, W. S. (1979). Robust locally weighted regression and
#' smoothing scatterplots. *Journal of the American Statistical
#' Association*, 74, 829-836. \doi{10.1080/01621459.1979.10481038}
#'
#' McMurdie, P. J., & Holmes, S. (2014). Waste not, want not: why
#' rarefying microbiome data is inadmissible. *PLoS Computational
#' Biology*, 10, e1003531. \doi{10.1371/journal.pcbi.1003531}
#'
#' Weiss, S., Xu, Z. Z., Peddada, S., et al. (2017). Normalization and
#' microbial differential abundance strategies depend upon data
#' characteristics. *Microbiome*, 5, 27. \doi{10.1186/s40168-017-0237-y}
#'
#' Hawinkel, S., Mattiello, F., Bijnens, L., & Thas, O. (2019). A broken
#' promise: microbiome differential abundance methods do not control the
#' false discovery rate. *Briefings in Bioinformatics*, 20, 210-221.
#' \doi{10.1093/bib/bbx104}
#'
#' Nearing, J. T., Douglas, G. M., Hayes, M. G., et al. (2022). Microbiome
#' differential abundance methods produce different results across 38
#' datasets. *Nature Communications*, 13, 342.
#' \doi{10.1038/s41467-022-28034-z}
#'
#' Wirbel, J., Essex, M., Forslund, S. K., & Zeller, G. (2024). A realistic
#' benchmark for differential abundance testing and confounder adjustment
#' in human microbiome studies. *Genome Biology*, 25, 247.
#' \doi{10.1186/s13059-024-03390-9}
#'
#' Pelto, J., Auranen, K., Kujala, J. V., & Lahti, L. (2025). Elementary
#' methods provide more replicable results in microbial differential
#' abundance analysis. *Briefings in Bioinformatics*, 26, bbaf130.
#' \doi{10.1093/bib/bbaf130}
#'
#' @seealso [da_test()], [size_factors()], [linda()], [da_sensitivity()],
#'   [plot.ecodive_deseq2()].
#'
#' @export
#' @examples
#'     # Counts with a dispersion trend, 5 features 4x higher in 'case'.
#'     set.seed(1)
#'     mu  <- exp(runif(60, 2, 7))
#'     x   <- matrix(rnbinom(12 * 60, mu = rep(mu, each = 12),
#'                           size = rep(1 / (0.05 + 2 / mu), each = 12)), 12, 60)
#'     x[7:12, 1:5] <- x[7:12, 1:5] * 4
#'     meta <- data.frame(trt = rep(c('ctrl', 'case'), each = 6))
#'
#'     deseq2(x, groups = 'trt', data = meta, cpus = 1)
#'
#'     # The same with shrunk log fold changes, and a likelihood ratio test.
#'     res <- deseq2(x, groups = 'trt', data = meta, shrink = 'apeglm', cpus = 1)
#'     head(res$log2_fc_shrunk)
#'     deseq2(x, ~ trt, meta, test = 'lrt', reduced = ~ 1, cpus = 1)
deseq2 <- function (
    counts, formula = NULL, data = NULL, groups = NULL, contrast = NULL,
    margin = 1L, norm = 'rle_poscounts', fit_type = 'parametric',
    cooks = TRUE, refit_outliers = TRUE, min_replicates = 7L,
    independent_filter = TRUE, alpha = 0.05, p_adjust = 'BH', test = 'wald',
    reduced = NULL, lfc_threshold = 0, alternative = 'two.sided',
    shrink = 'none', cpus = n_cpus() ) {

  deseq2_fit(environment())$result
}



# The pipeline. `inject` (for the tests): list(dispersions =, size_factors =)
# fixes the final dispersions (skipping their estimation) and/or the size
# factors. Returns list(result, and every intermediate).
deseq2_fit <- function (env, inject = NULL) {

  #--------------------------------------------------------
  # Arguments.
  #--------------------------------------------------------
  validate_counts(env)
  validate_margin(env)
  validate_cpus(env)

  counts <- env$counts
  margin <- env$margin
  cpus   <- env$cpus
  if (is.logical(counts) && is.matrix(counts)) storage.mode(counts) <- 'double'

  pkg  <- get_matrix_package(counts)
  vals <- switch(pkg, base = counts, slam = counts$v, Matrix = counts@x)
  if (!is.numeric(vals))
    stop('`counts` must be numeric.', call. = FALSE)
  if (!all(is.finite(vals)))
    stop('`counts` must not contain NA, NaN, or infinite values.', call. = FALSE)
  if (any(vals < 0))
    stop('`counts` must not contain negative values.', call. = FALSE)
  if (any(vals != round(vals)))
    stop(
      'DESeq2 models counts: `counts` must be whole numbers (not ',
      'proportions or normalized values).', call. = FALSE )
  if (!any(vals != 0))
    stop('Every feature is zero in every sample.', call. = FALSE)
  remove('vals')

  switch(
    EXPR = pkg,
    'base'   = { dims <- dim(counts);                 dn <- dimnames(counts) },
    'slam'   = { dims <- c(counts$nrow, counts$ncol); dn <- counts$dimnames  },
    'Matrix' = { dims <- counts@Dim;                  dn <- counts@Dimnames  } )
  D <- as.integer(dims[[3L - margin]])
  n <- as.integer(dims[[margin]])
  features <- if (length(dn[[3L - margin]])) as.character(dn[[3L - margin]]) else as.character(seq_len(D))
  samples  <- if (length(dn[[margin]])) as.character(dn[[margin]])

  flag <- function (arg) {
    v <- env[[arg]]
    if (!isTRUE(v) && !isFALSE(v)) stop('`', arg, '` must be TRUE or FALSE.', call. = FALSE)
    v
  }
  cooks   <- flag('cooks')
  refit   <- flag('refit_outliers')
  ifilter <- flag('independent_filter')

  alpha <- env$alpha
  if (!is.numeric(alpha) || length(alpha) != 1L || is.na(alpha) || !(alpha > 0 && alpha < 1))
    stop('`alpha` must be a single number strictly between 0 and 1.', call. = FALSE)
  p_adjust <- pairwise_method(TRUE, env$p_adjust, TRUE)

  one_of <- function (arg, opts) {
    v <- env[[arg]]
    if (!is.character(v) || length(v) != 1L || is.na(v) || !tolower(v) %in% opts)
      stop('`', arg, '` must be ', paste0("'", opts, "'", collapse = ', '), '.', call. = FALSE)
    tolower(v)
  }
  fit_type    <- one_of('fit_type', c('parametric', 'mean'))
  test        <- one_of('test', c('wald', 'lrt'))
  alternative <- one_of('alternative', c('two.sided', 'equivalence', 'greater', 'less'))
  shrink      <- one_of('shrink', c('none', 'apeglm'))

  min_rep <- env$min_replicates
  if (!is.numeric(min_rep) || length(min_rep) != 1L || is.na(min_rep) || min_rep < 1 ||
      (is.finite(min_rep) && min_rep != round(min_rep)))
    stop('`min_replicates` must be a whole number of at least 1, or Inf.', call. = FALSE)

  lfc_t <- env$lfc_threshold
  if (!is.numeric(lfc_t) || length(lfc_t) != 1L || !is.finite(lfc_t) || lfc_t < 0)
    stop('`lfc_threshold` must be a single non-negative number.', call. = FALSE)
  if (test == 'lrt' && (lfc_t > 0 || alternative != 'two.sided'))
    stop(
      '`lfc_threshold` and `alternative` apply to the Wald test, not to ',
      '`test = "lrt"`.', call. = FALSE )
  if (alternative == 'equivalence' && lfc_t == 0)
    stop('`alternative = "equivalence"` needs a positive `lfc_threshold`.', call. = FALSE)


  #--------------------------------------------------------
  # The design (and the reduced one, for the LRT).
  #--------------------------------------------------------
  if (!is.null(formula_random(env$formula)$random))
    stop('deseq2() fits fixed effects only: `formula` must not have `(1 | ...)`.', call. = FALSE)
  des <- withCallingHandlers(
    da_design(env$formula, env$data, env$groups, samples, n, 'DESeq2'),
    warning = function (w)
      if (grepl('rank deficient', conditionMessage(w))) invokeRestart('muffleWarning') )
  X <- des$X
  P <- ncol(X)
  Xd <- X
  attributes(Xd) <- list(dim = dim(X))
  storage.mode(Xd) <- 'double'
  if (qr(Xd)$rank < P)
    stop(
      'The design is rank deficient: some of its columns are combinations ',
      'of others. Remove the redundant terms from `formula`.', call. = FALSE )
  if (n - P < 1)  # nocov: da_design() needs more samples than columns
    stop('DESeq2 needs more samples than design columns.', call. = FALSE)  # nocov

  cells  <- deseq2_cells(Xd)
  cell_n <- tabulate(cells)

  X0 <- NULL
  if (test == 'lrt') {
    if (is.null(env$reduced))
      stop('`test = "lrt"` needs `reduced`, a formula nested in `formula`, such as `~ 1`.', call. = FALSE)
    X0 <- deseq2_reduced(env$reduced, des, samples, n)
  }
  else if (!is.null(env$reduced))
    stop('`reduced` is for `test = "lrt"`.', call. = FALSE)

  ct <- deseq2_contrast(env$contrast, des)


  #--------------------------------------------------------
  # Size factors.
  #--------------------------------------------------------
  norm <- env$norm
  if (!is.null(inject$size_factors)) {
    sf <- as.double(inject$size_factors)
    norm <- 'given'
  }
  else if (is.numeric(norm)) {
    if (length(norm) != n || !all(is.finite(norm)) || any(norm <= 0))
      stop('Size factors given as `norm` must be positive, one per sample.', call. = FALSE)
    sf   <- as.double(norm)
    norm <- 'given'
  }
  else {
    if (!is.character(norm) || length(norm) != 1L || is.na(norm))
      stop(
        "`norm` must be 'rle_poscounts', 'rle', 'css', 'tmm', 'gmpr', ",
        "'iterate', or a vector of size factors.", call. = FALSE )
    opts <- c('rle_poscounts', 'rle', 'css', 'tmm', 'gmpr', 'iterate')
    if (!tolower(norm) %in% opts)
      stop(
        "`norm` must be 'rle_poscounts', 'rle', 'css', 'tmm', 'gmpr', ",
        "'iterate', or a vector of size factors.", call. = FALSE )
    norm <- tolower(norm)
    sf <- if (norm == 'iterate') NULL
          else as.double(size_factors(counts, norm, margin, cpus))
  }

  ctl <- c(
    min_disp = 1e-8, max_disp = max(10, n), minmu = 0.5,
    lam = 1e-6 / log(2)^2, beta_tol = 1e-8, maxit = 100,
    linear_mu = as.double(max(cells) == P) )

  if (is.null(sf)) sf <- deseq2_iterate_sf(counts, margin, fit_type, cpus)
  names(sf) <- samples
  if (any(!is.finite(sf) | sf <= 0))  # nocov: size_factors() checks
    stop('The size factors must be positive.', call. = FALSE)  # nocov


  #--------------------------------------------------------
  # Gene-wise dispersions, the trend, the prior.
  #--------------------------------------------------------
  A <- .Call(C_deseq2_gene, counts, margin, sf, Xd, ctl, cpus)

  cutoff <- stats::qf(0.99, P, n - P)
  Cm     <- if (is.null(ct)) matrix(0, P, 0) else matrix(ct$vec, P, 1)

  if (!is.null(inject$dispersions)) {
    disp_in <- as.double(inject$dispersions)
    trend   <- list(fit_type = 'given', coef = NULL, values = rep(NaN, D))
    prior   <- list(var_log = NaN, prior_var = NaN)
    fixed   <- TRUE
    ltrend  <- NULL
  }
  else {
    trend <- deseq2_trend(A$disp_gene, A$base_mean, A$all_zero, fit_type)
    prior <- deseq2_prior(A$disp_gene, trend$values, A$all_zero, n, P)
    disp_in <- A$disp_gene
    fixed   <- FALSE
    ltrend  <- log(trend$values)
  }
  replacing <- refit && any(cell_n >= min_rep)
  pr <- c(prior$prior_var, 2 * sqrt(prior$var_log), cutoff, min_rep, 0, replacing)
  B  <- .Call(C_deseq2_fit, counts, margin, sf, Xd, ctl, disp_in, ltrend, fixed, pr, X0, Cm, cpus)


  #--------------------------------------------------------
  # Outliers: replace and refit.
  #--------------------------------------------------------
  refitted <- rep(FALSE, D)
  replaced <- NULL
  if (replacing && any(B$n_replace > 0L)) {

    idx <- which(B$n_replace > 0L)
    K   <- .Call(C_deseq2_columns, counts, margin, idx)
    pr1 <- c(0, 0, cutoff, min_rep, 1, 1)
    ck  <- .Call(C_deseq2_fit, K, 1L, sf, Xd, ctl, B$dispersion[idx], NULL, TRUE, pr1, NULL, matrix(0, P, 0), cpus)$cooks
    out <- ck > cutoff & cell_n[cells] >= min_rep
    for (k in seq_along(idx)) {
      o <- out[, k]
      tm <- mean(K[, k] / sf, trim = 0.2)
      K[o, k] <- as.integer(tm * sf[o])
    }
    replaced <- list(features = idx, samples = out, counts = K)

    A2 <- .Call(C_deseq2_gene, K, 1L, sf, Xd, ctl, cpus)
    if (fixed) {
      B2 <- .Call(C_deseq2_fit, K, 1L, sf, Xd, ctl, disp_in[idx], NULL, TRUE, pr, X0, Cm, cpus)
    }
    else {
      lt2 <- log(trend$fun(A2$base_mean))
      B2  <- .Call(C_deseq2_fit, K, 1L, sf, Xd, ctl, A2$disp_gene, lt2, FALSE, pr, X0, Cm, cpus)
      trend$values[idx] <- exp(lt2)
    }
    for (nm in c('base_mean', 'base_var', 'disp_gene', 'all_zero')) A[[nm]][idx] <- A2[[nm]]
    for (nm in names(B2)) {
      if (is.null(B2[[nm]]) || nm %in% c('cooks', 'n_replace', 'max_cooks', 'n_above')) next
      if (is.matrix(B2[[nm]])) B[[nm]][idx, ] <- B2[[nm]] else B[[nm]][idx] <- B2[[nm]]
    }
    refitted[idx] <- TRUE
  }


  #--------------------------------------------------------
  # The tests.
  #--------------------------------------------------------
  cook_out <- rep(FALSE, D)
  if (cooks) cook_out <- !is.na(B$max_cooks) & B$max_cooks > cutoff & B$n_above < 3L

  zero <- A$all_zero

  # With `contrast`, a feature that is zero in every sample of both levels
  # compared has log2_fc 0 (DESeq2's results(contrast = )).
  if (!is.null(ct)) {
    side <- des$data[[ct$var]] %in% ct$levels
    both_zero <- !.Call(C_deseq2_nonzero, counts, margin, side) & !zero
  }

  if (test == 'lrt') {
    stat <- B$deviance0 - B$deviance
    p    <- stats::pchisq(stat, P - ncol(X0), lower.tail = FALSE)
    j    <- if (!is.null(ct)) 0L else deseq2_lrt_column(X, X0)
    est  <- if (j == 0L) B$contrast[, 1] else B$beta[, j]
    se   <- if (j == 0L) B$contrast_se[, 1] else B$se[, j]
    if (j == 0L) est[both_zero] <- 0
    tab  <- list(list(
      covariate = deseq2_lrt_label(attr(X0, 'formula'), des, X, X0),
      est = est / log(2), se = se / log(2), stat = stat, p = p, j = j ))
  }
  else {
    js <- if (!is.null(ct)) 0L else setdiff(seq_len(P), des$intercept + 1L)
    if (!length(js))
      stop('`formula` must have at least one term besides the intercept.', call. = FALSE)
    tab <- lapply(js, function (j) {
      est <- (if (j == 0L) B$contrast[, 1] else B$beta[, j]) / log(2)
      se  <- (if (j == 0L) B$contrast_se[, 1] else B$se[, j]) / log(2)
      if (j == 0L) est[both_zero] <- 0
      w   <- deseq2_wald(est, se, lfc_t, alternative)
      list(covariate = if (j == 0L) ct$label else colnames(X)[[j]],
           est = est, se = se, stat = w$stat, p = w$p, j = j)
    })
  }

  filt <- list()
  for (k in seq_along(tab)) {
    t <- tab[[k]]
    t$p[zero | cook_out] <- NA
    t$est[zero] <- NA; t$se[zero] <- NA; t$stat[zero] <- NA
    f <- if (ifilter) deseq2_filter(t$p, A$base_mean, alpha, p_adjust)
         else list(p_adjusted = da_adjust(t$p, p_adjust, alpha)$p_adjusted, threshold = NA_real_, theta = NA_real_)
    t$padj <- f$p_adjusted
    tab[[k]] <- t
    filt[[k]] <- f
  }

  shrink_scale <- NULL
  if (shrink == 'apeglm') {
    for (k in seq_along(tab)) {
      sh <- deseq2_shrink(tab[[k]], counts, margin, sf, Xd, ctl, B, ct, des, replaced, cpus)
      tab[[k]]$shr    <- sh$est
      tab[[k]]$shr_se <- sh$se
      shrink_scale[[tab[[k]]$covariate]] <- sh$scale
    }
  }

  K  <- length(tab)
  nn <- function (x) { x[is.na(x)] <- NA_real_; x }
  out <- data.frame(
    feature    = rep(features, each = K),
    covariate  = rep(vapply(tab, `[[`, '', 'covariate'), times = D),
    base_mean  = rep(A$base_mean, each = K),
    log2_fc    = nn(as.vector(t(sapply(tab, `[[`, 'est')))),
    lfc_se     = nn(as.vector(t(sapply(tab, `[[`, 'se')))),
    stat       = nn(as.vector(t(sapply(tab, `[[`, 'stat')))),
    p_value    = nn(as.vector(t(sapply(tab, `[[`, 'p')))),
    p_adjusted = nn(as.vector(t(sapply(tab, `[[`, 'padj')))),
    stringsAsFactors = FALSE )
  if (K == 1L) for (nm in names(out)[-(1:3)]) out[[nm]] <- as.vector(out[[nm]])
  out$reject <- !is.na(out$p_adjusted) & out$p_adjusted < alpha
  if (shrink == 'apeglm') {
    out$log2_fc_shrunk <- nn(as.vector(t(sapply(tab, `[[`, 'shr'))))
    out$lfc_se_shrunk  <- nn(as.vector(t(sapply(tab, `[[`, 'shr_se'))))
  }

  by_feat <- function (x) stats::setNames(x, features)
  attr(out, 'method')         <- 'deseq2'
  attr(out, 'formula')        <- des$formula
  attr(out, 'groups')         <- des$groups
  attr(out, 'contrast')       <- env$contrast
  attr(out, 'design')         <- X
  attr(out, 'norm')           <- norm
  attr(out, 'size_factors')   <- sf
  attr(out, 'fit_type')       <- trend$fit_type
  attr(out, 'trend')          <- trend$coef
  attr(out, 'prior_var')      <- prior$prior_var
  if (shrink == 'apeglm') attr(out, 'shrink_scale') <- unlist(shrink_scale)
  attr(out, 'test')           <- test
  attr(out, 'alpha')          <- alpha
  attr(out, 'p_adjust')       <- p_adjust
  attr(out, 'filter_threshold') <- stats::setNames(vapply(filt, `[[`, 0, 'threshold'), vapply(tab, `[[`, '', 'covariate'))
  attr(out, 'log_base')       <- 2
  attr(out, 'dispersion')     <- by_feat(B$dispersion)
  attr(out, 'disp_gene')      <- by_feat(A$disp_gene)
  attr(out, 'disp_trend')     <- by_feat(trend$values)
  attr(out, 'disp_map')       <- by_feat(B$disp_map)
  attr(out, 'disp_outlier')   <- by_feat(B$disp_outlier)
  attr(out, 'cooks_outlier')  <- by_feat(cook_out)
  attr(out, 'refitted')       <- by_feat(refitted)
  attr(out, 'converged')      <- by_feat(B$converged)
  attr(out, 'mean')           <- by_feat(log2(A$base_mean))
  class(out) <- c('ecodive_deseq2', 'data.frame')

  list(
    result = out, sf = sf, A = A, B = B, trend = trend, prior = prior,
    cutoff = cutoff, replaced = replaced, filter = filt, X = Xd, X0 = X0 )
}



# Each sample's cell: its distinct row of the design (1-based, in order of
# first appearance).
deseq2_cells <- function (X) {
  key <- apply(X, 1L, function (r) paste(format(r, digits = 17), collapse = '\r'))
  match(key, unique(key))
}


# The dispersion trend: list(fit_type (as used), coef, values (per
# feature, NaN for all-zero ones), fun (the trend at given means)).
# 'parametric': a0 + a1 / mean, a gamma GLM with identity link of the
# gene-wise dispersions (>= 1e-7) on 1 / mean, refitted on the features
# whose ratio to the fit lies in (1e-4, 15) until the coefficients' log
# changes square-sum below 1e-6; falls back to 'mean' (with a warning)
# when that fails. 'mean': the 0.1%-trimmed mean of those dispersions.
deseq2_trend <- function (disp, m, zero, fit_type) {

  use <- !zero & disp >= 1e-7
  if (!any(use))
    stop(
      'Every gene-wise dispersion estimate is below 1e-7 (no counts vary ',
      'more than Poisson): DESeq2 can\'t fit a trend.', call. = FALSE )

  if (fit_type == 'parametric') {
    coefs <- deseq2_parametric(disp[use], m[use])
    if (is.null(coefs)) {
      warning(
        'The dispersions\' trend on the mean isn\'t captured by a0 + a1 / mean: ',
        'using fit_type = "mean" instead (DESeq2 uses a local fit here).', call. = FALSE )
      fit_type <- 'mean'
    }
  }
  if (fit_type == 'mean') {
    v   <- mean(disp[use], trim = 0.001)
    fun <- function (x) rep(v, length(x))
    coefs <- c(mean = v)
  }
  else {
    fun <- function (x) coefs[[1]] + coefs[[2]] / x
  }

  vals <- rep(NaN, length(disp))
  vals[!zero] <- fun(m[!zero])
  list(fit_type = fit_type, coef = coefs, values = vals, fun = fun)
}


# The parametric trend's coefficients c(a0, a1), or NULL when its fit
# fails (no convergence in 10 refits, or a coefficient not positive).
deseq2_parametric <- function (disp, m) {
  x <- cbind(1, 1 / m)
  coefs <- c(0.1, 1)
  for (it in seq_len(10)) {
    r    <- disp / drop(x %*% coefs)
    keep <- r > 1e-4 & r < 15
    if (sum(keep) < 3L) return (NULL)
    new  <- deseq2_gamma_glm(x[keep, , drop = FALSE], disp[keep], coefs)
    if (is.null(new) || any(!(new > 0))) return (NULL)
    done  <- sum(log(new / coefs)^2) < 1e-6
    coefs <- new
    if (done) return (stats::setNames(coefs, c('a0', 'a1')))
  }
  NULL  # nocov: no convergence in 10 refits
}


# glm(y ~ x - 1, family = Gamma(link = 'identity'), start = start)'s
# coefficients, by its IRLS (Fisher scoring) as ?glm.control describes it:
# weighted least squares with weights 1 / mu^2 and working response y,
# until |dev - dev_old| / (|dev| + 0.1) < 1e-8, halving steps that leave
# the fitted means non-positive. NULL if it fails.
deseq2_gamma_glm <- function (x, y, start) {
  dev_fn <- function (mu) sum(-2 * (log(y / mu) - (y - mu) / mu))
  b   <- start
  mu  <- drop(x %*% b)
  if (any(!(mu > 0))) return (NULL)  # nocov: the start is the last fit
  dev <- dev_fn(mu)
  for (it in seq_len(25)) {
    w   <- 1 / mu
    new <- qr.coef(qr(x * w), y * w)
    mun <- drop(x %*% new)
    k   <- 0
    while (any(!(mun > 0)) && k < 50) {
      new <- (new + b) / 2
      mun <- drop(x %*% new)
      k   <- k + 1
    }
    if (any(!(mun > 0))) return (NULL)  # nocov
    devn <- dev_fn(mun)
    b    <- new
    mu   <- mun
    if (abs(devn - dev) / (abs(devn) + 0.1) < 1e-8) return (b)
    dev <- devn
  }
  NULL
}


# The prior on the log dispersions: var_log (the squared MAD of the log
# gene-wise dispersions about the trend, over those >= 1e-6) and
# prior_var (var_log less the expected sampling variance trigamma((n - P)
# / 2), at least 0.25). With 3 or fewer residual degrees of freedom f,
# where that approximation fails, Love et al. (2014) model the residuals
# as log(X / f) + N(0, sigma^2), X ~ chi^2_f, and choose sigma^2 by
# simulation; ecodive takes the maximum likelihood sigma^2 under that
# model instead (deterministic, from the exact density), with a warning.
deseq2_prior <- function (disp, trend, zero, n, P) {
  use <- !zero & disp >= 1e-6
  r   <- log(disp[use]) - log(trend[use])
  v   <- stats::mad(r)^2
  f   <- n - P
  if (f > 3)
    return (list(var_log = v, prior_var = max(v - trigamma(f / 2), 0.25)))

  warning(
    'With ', f, ' residual degree', if (f > 1) 's', ' of freedom (samples ',
    'less design columns), the prior variance of the log dispersions is ',
    'estimated by maximum likelihood; DESeq2 estimates it by simulation, so ',
    'the two differ slightly.', call. = FALSE )
  list(var_log = v, prior_var = max(deseq2_prior_ml(r, f), 0.25))
}


# The maximum likelihood sigma^2 for residuals r ~ log(X / f) + N(0,
# sigma^2), X ~ chi^2_f: the density of log(X / f) on a fine grid u,
# convolved with the normal on a grid of r values and interpolated.
deseq2_prior_ml <- function (r, f) {
  u  <- seq(-45, 6, length.out = 4001)
  du <- u[[2]] - u[[1]]
  g  <- stats::dchisq(f * exp(u), f) * f * exp(u)
  rg <- seq(min(r) - 1e-6, max(r) + 1e-6, length.out = 801)
  dif <- outer(rg, u, '-')
  ll <- function (s) {
    s <- max(s, 1e-6)
    d <- drop(stats::dnorm(dif, sd = s) %*% g) * du
    sum(log(pmax(stats::approx(rg, d, r)$y, 1e-300)))
  }
  s <- stats::optimize(ll, c(0, 10), maximum = TRUE, tol = 1e-8)$maximum
  s^2
}


# Wald statistics and p-values for estimates and standard errors (log2),
# against `lfc_threshold` with `alternative`.
deseq2_wald <- function (est, se, thr, alternative) {
  if (thr == 0 && alternative == 'two.sided') {
    stat <- est / se
    return (list(stat = stat, p = 2 * stats::pnorm(-abs(stat))))
  }
  switch(
    alternative,
    two.sided = {
      stat <- sign(est) * pmax((abs(est) - thr) / se, 0)
      p    <- pmin(1, 2 * stats::pnorm((abs(est) - thr) / se, lower.tail = FALSE))
    },
    equivalence = {
      up   <- stats::pnorm((est - thr) / se)
      lo   <- stats::pnorm((est + thr) / se, lower.tail = FALSE)
      p    <- pmax(up, lo)
      stat <- pmax(pmin(thr - est, est + thr) / se, 0)
    },
    greater = {
      stat <- pmax((est - thr) / se, 0)
      p    <- stats::pnorm((est - thr) / se, lower.tail = FALSE)
    },
    less = {
      stat <- pmin((est + thr) / se, 0)
      p    <- stats::pnorm((est + thr) / se)
    } )
  list(stat = stat, p = p)
}


# Independent filtering by the base means (Bourgon et al. 2010), as
# DESeq2's results(): at 50 quantiles theta of the base means, from the
# fraction of them that are zero to 0.95, the number of rejections at
# alpha after adjusting the p-values of the features at or above that
# quantile; a lowess() fit (f = 1/5) of those numbers on theta; the
# smallest theta whose number exceeds the fit's maximum less the root mean
# square of its residuals (the first, when no number exceeds 10). Returns
# list(p_adjusted (NA below the threshold), threshold, theta).
deseq2_filter <- function (p, m, alpha, p_adjust) {

  ok <- !is.na(p)
  if (!any(ok))
    return (list(p_adjusted = p, threshold = NA_real_, theta = NA_real_))
  lo    <- mean(m == 0)
  theta <- if (lo < 0.95) seq(lo, 0.95, length.out = 50) else lo
  cuts  <- stats::quantile(m, theta)
  rej   <- vapply(cuts, function (cut) {
    pass <- ok & m >= cut
    q <- stats::p.adjust(p[pass], p_adjust)
    sum(q < alpha, na.rm = TRUE)
  }, numeric(1))

  j <- 1L
  if (length(theta) > 1L && max(rej) > 10) {
    fit <- deseq2_lowess(theta, rej, 1 / 5)
    res <- rej - fit
    thr <- max(fit) - sqrt(mean(res^2))
    j   <- which(rej > thr)[[1]]
  }

  pass <- ok & m >= cuts[[j]]
  padj <- rep(NA_real_, length(p))
  padj[pass] <- stats::p.adjust(p[pass], p_adjust)
  list(p_adjusted = padj, threshold = unname(cuts[[j]]), theta = theta[[j]],
       rejections = rej, thetas = theta)
}


# R's lowess(x, y, f) (iter = 3, delta = 0.01 diff(range(x))) for x
# sorted increasing, in C (src/lowess.c).
deseq2_lowess <- function (x, y, f = 2 / 3, iter = 3L, delta = 0.01 * diff(range(x))) {
  .Call(C_lowess, as.double(x), as.double(y), as.double(f), as.integer(iter), as.double(delta))
}


# The reduced design for the LRT: its model matrix, which must have fewer
# columns than the full design and lie in its span.
deseq2_reduced <- function (reduced, des, samples, n) {
  if (is.character(reduced) && length(reduced) == 1L && !is.na(reduced)) {
    txt <- if (grepl('~', reduced, fixed = TRUE)) reduced else paste('~', reduced)
    reduced <- tryCatch(stats::as.formula(txt, env = globalenv()), error = function (e) NULL)
  }
  if (!inherits(reduced, 'formula'))
    stop('`reduced` must be a formula, such as `~ 1`.', call. = FALSE)
  if (length(reduced) == 3L) reduced <- reduced[-2L]

  data <- des$data
  rownames(data) <- NULL
  tt <- stats::terms(reduced, data = data)
  miss <- setdiff(all.vars(tt), names(data))
  if (length(miss))
    stop('Not found in `data`: ', name_list(miss), call. = FALSE)
  mf <- stats::model.frame(tt, data, na.action = stats::na.pass)
  is_fac <- vapply(mf, is.factor, logical(1))
  ctr <- stats::setNames(rep(list('contr.treatment'), sum(is_fac)), names(mf)[is_fac])
  X0  <- stats::model.matrix(tt, mf, contrasts.arg = if (length(ctr)) ctr)
  attributes(X0) <- list(dim = dim(X0), dimnames = list(NULL, colnames(X0)))
  storage.mode(X0) <- 'double'

  X  <- des$X
  attributes(X) <- list(dim = dim(X))
  P0 <- ncol(X0)
  if (P0 >= ncol(X))
    stop('`reduced` must have fewer design columns than `formula`.', call. = FALSE)
  if (qr(X0)$rank < P0)
    stop('The reduced design is rank deficient.', call. = FALSE)
  if (qr(cbind(X, X0))$rank > ncol(X))
    stop('`reduced` must be nested in `formula`.', call. = FALSE)
  attr(X0, 'formula') <- reduced
  X0
}


# The design column whose coefficient an LRT result reports: the last one
# not in the reduced design (DESeq2 reports the design's last coefficient).
deseq2_lrt_column <- function (X, X0) {
  max(setdiff(seq_len(ncol(X)), match(colnames(X0), colnames(X))))
}


# The `covariate` of an LRT result: the terms of `formula` that `reduced`
# drops, such as "group" or "group + age".
deseq2_lrt_label <- function (reduced, des, X, X0) {
  full <- attr(stats::terms(des$formula), 'term.labels')
  lab  <- setdiff(full, attr(stats::terms(reduced), 'term.labels'))
  if (!length(lab)) lab <- setdiff(colnames(X), colnames(X0))  # nocov: a reparametrized term
  paste(lab, collapse = ' + ')
}


# `contrast = c(treatment, reference)`: two levels of the term of interest
# (`groups`, else the first factor of the formula with both levels).
# Returns NULL, or list(vec (one weight per design column), label, var,
# levels).
deseq2_contrast <- function (contrast, des) {
  if (is.null(contrast)) return (NULL)
  if (!is.character(contrast) || length(contrast) != 2L || anyNA(contrast) ||
      contrast[[1]] == contrast[[2]])
    stop('`contrast` must be two different levels: c(treatment, reference).', call. = FALSE)

  X   <- des$X
  lev <- attr(X, 'xlevels')
  v   <- des$groups
  if (is.null(v) || !v %in% names(lev)) {
    hit <- names(lev)[vapply(lev, function (l) all(contrast %in% l), logical(1))]
    if (!length(hit))
      stop(
        '`contrast` must name two levels of a categorical variable of ',
        '`formula`: ', name_list(contrast), call. = FALSE )
    v <- hit[[1]]
  }
  if (!all(contrast %in% lev[[v]]))
    stop('`contrast` must name two levels of `', v, '`: ', name_list(lev[[v]]), call. = FALSE)

  vec <- stats::setNames(rep(0, ncol(X)), colnames(X))
  for (k in 1:2) {
    nm <- paste0(v, contrast[[k]])
    if (nm %in% names(vec)) vec[[nm]] <- if (k == 1L) 1 else -1
    else if (contrast[[k]] != lev[[v]][[1]])  # nocov start: a level of an interaction only
      stop('`contrast`: no design column for level `', contrast[[k]], '` of `', v, '`.', call. = FALSE)  # nocov end
  }
  list(vec = unname(vec), label = sprintf('%s: %s vs %s', v, contrast[[1]], contrast[[2]]),
       var = v, levels = contrast)
}


# apeglm-style shrinkage of one table's coefficient (Zhu et al. 2019): a
# Cauchy prior of scale min(sqrt(A), 1), A the maximum likelihood
# variance of the true effects given the MLEs b and standard errors s (b ~
# N(0, A + s^2), over features with both; within [1e-6, 400]), on that
# coefficient, and N(0, 15^2) on the others; the MAP and posterior SD
# (log2) of each feature, from src/deseq2.c. A contrast is shrunk as the
# coefficient of the design releveled to its reference; refitted features
# use their replaced counts. Returns list(est, se, scale).
deseq2_shrink <- function (t, counts, margin, sf, X, ctl, B, ct, des, replaced, cpus) {

  b  <- t$est * log(2)
  s  <- t$se * log(2)
  ok <- is.finite(b) & is.finite(s)
  score <- function (A) sum((b[ok]^2 - A - s[ok]^2) / (A + s[ok]^2)^2)
  A <- if (!any(ok) || score(1e-6) <= 0) 1e-6
       else if (score(400) >= 0) 400  # nocov
       else stats::uniroot(score, c(1e-6, 400), tol = 1e-12)$root
  scale <- min(sqrt(A), 1)

  beta <- B$beta
  Xs   <- X
  j    <- t$j
  if (j == 0L) {
    rel <- deseq2_relevel(des, ct)
    Xs  <- rel$X
    j   <- rel$j
    beta <- t(qr.coef(qr(Xs), X %*% t(beta)))
    beta[!is.finite(B$beta[, 1L]), ] <- NaN
  }
  storage.mode(beta) <- 'double'

  sh <- .Call(C_deseq2_shrink, counts, margin, sf, Xs, ctl, beta, B$dispersion, j, scale, cpus)
  if (!is.null(replaced)) {
    idx <- replaced$features
    s2  <- .Call(C_deseq2_shrink, replaced$counts, 1L, sf, Xs, ctl,
                 beta[idx, , drop = FALSE], B$dispersion[idx], j, scale, cpus)
    sh$map[idx] <- s2$map
    sh$sd[idx]  <- s2$sd
  }
  list(est = sh$map / log(2), se = sh$sd / log(2), scale = scale)
}


# The design with the contrast's variable releveled to its reference level,
# and the column of its treatment level: list(X, j).
deseq2_relevel <- function (des, ct) {
  data <- des$data
  rownames(data) <- NULL
  v <- data[[ct$var]]
  data[[ct$var]] <- stats::relevel(factor(as.character(v), levels = levels(v)), ct$levels[[2]])
  tt <- stats::terms(des$formula, data = data)
  mf <- stats::model.frame(tt, data, na.action = stats::na.pass)
  is_fac <- vapply(mf, is.factor, logical(1))
  ctr <- stats::setNames(rep(list('contr.treatment'), sum(is_fac)), names(mf)[is_fac])
  Xs <- stats::model.matrix(tt, mf, contrasts.arg = if (length(ctr)) ctr)
  j  <- match(paste0(ct$var, ct$levels[[1]]), colnames(Xs))
  attributes(Xs) <- list(dim = dim(Xs))
  storage.mode(Xs) <- 'double'
  list(X = Xs, j = j)
}


# norm = 'iterate' (DESeq2's type = "iterate"): from size factors of 1,
# alternately the dispersions of the intercept-only model (gene-wise, the
# trend, MAP) and an update of the size factors (C_deseq2_iterate_sf():
# each sample's maximum of the likelihood of the features whose negative
# log likelihood is at most its 0.95 quantile, the features' means fixed;
# geometric mean 1), until the factors change by less than 1e-7 in log, at
# most 30 times.
deseq2_iterate_sf <- function (counts, margin, fit_type, cpus) {

  if (any(.Call(C_deseq2_sample_totals, counts, margin) <= 0))
    stop("norm = 'iterate' needs every sample to have a non-zero count.", call. = FALSE)
  n   <- count_samples(counts, margin)$n
  X1  <- matrix(1, n, 1)
  ctl <- c(1e-8, max(10, n), 0.5, 1e-6 / log(2)^2, 1e-8, 100, 1)
  sf  <- rep(1, n)

  for (it in seq_len(30)) {
    A <- .Call(C_deseq2_gene, counts, margin, sf, X1, ctl, cpus)
    if (all(A$all_zero)) break  # nocov: checked by the caller
    tr <- suppressWarnings(deseq2_trend(A$disp_gene, A$base_mean, A$all_zero, fit_type))
    pr <- suppressWarnings(deseq2_prior(A$disp_gene, tr$values, A$all_zero, n, 1L))
    pr <- c(pr$prior_var, 2 * sqrt(pr$var_log), Inf, Inf, 0, 0)
    B  <- .Call(C_deseq2_fit, counts, margin, sf, X1, ctl, A$disp_gene, log(tr$values), FALSE, pr, NULL, matrix(0, 1, 0), cpus)
    q  <- ifelse(A$all_zero, NaN, A$base_mean)
    new <- .Call(C_deseq2_iterate_sf, counts, margin, sf, B$dispersion, q, 0.95)
    done <- max(abs(log(new) - log(sf))) < 1e-7
    sf <- new
    if (done) break
  }
  sf
}



#' Plot a DESeq2 Result
#'
#' Volcano, MA, forest, rank and dispersion plots of a [deseq2()] result.
#'
#' * `"volcano"` (the default): the log2 fold change against
#'   \eqn{-\log_{10}} of the adjusted p-value.
#' * `"ma"`: the log2 fold change against the log2 mean normalized count
#'   (DESeq2's `plotMA()`).
#' * `"forest"`: the log2 fold changes and their Wald confidence intervals
#'   of the `n_features` most significant features.
#' * `"rank"`: every feature's log2 fold change, sorted (see **Rank
#'   plots**).
#' * `"dispersion"`: the gene-wise dispersions (black), their trend (red
#'   line) and the final dispersions (blue) against the mean normalized
#'   count, both on log scales, with the dispersion outliers (which kept
#'   their gene-wise value) circled (DESeq2's `plotDispEsts()`).
#'
#' @param x  The result of [deseq2()].
#'
#' @param covariate  Which covariate's log2 fold changes to plot, as named
#'        in the result's `covariate` column. Defaults to the first column
#'        of the term of interest (`groups`), or else to the first
#'        covariate.
#'
#' @param type  The plot: `"volcano"` (the default), `"ma"`, `"forest"`,
#'        `"rank"`, or `"dispersion"`.
#'
#' @param shrunk  For a result with shrunk log fold changes (`shrink =
#'        'apeglm'`): `TRUE` (the default) to plot those (and, in the forest
#'        plot, their posterior standard deviations) instead of the maximum
#'        likelihood estimates.
#'
#' @param conf_level  For `"forest"`: the confidence level of the
#'        intervals, \eqn{\mathrm{log2\_fc} \pm z\,\mathrm{lfc\_se}} with
#'        \eqn{z} the \eqn{(1 + }`conf_level`\eqn{)/2} normal quantile.
#'        Default `0.95`.
#'
#' @inheritParams plot.ecodive_linda
#'
#' @inheritSection plot.ecodive_ancombc Rank plots
#'
#' @return `x`, invisibly.
#'
#' @export
#' @examples
#'     set.seed(1)
#'     mu  <- exp(runif(60, 2, 7))
#'     x   <- matrix(rnbinom(12 * 60, mu = rep(mu, each = 12),
#'                           size = rep(1 / (0.05 + 2 / mu), each = 12)), 12, 60)
#'     x[7:12, 1:5] <- x[7:12, 1:5] * 4
#'     res <- deseq2(x, groups = rep(c('a', 'b'), each = 6), cpus = 1)
#'     plot(res)
#'     plot(res, type = 'ma')
#'     plot(res, type = 'dispersion')
plot.ecodive_deseq2 <- function (
    x, covariate = NULL, type = c('volcano', 'ma', 'forest', 'rank', 'dispersion'),
    labels = 10, n_features = 30, shrunk = TRUE, conf_level = 0.95,
    numerator = NULL, denominator = NULL, ... ) {

  type <- test_plot_type(type, c('volcano', 'ma', 'forest', 'rank', 'dispersion'))
  if (type == 'dispersion') {
    rank_only(type, numerator, denominator)
    deseq2_plot_dispersion(x, list(...))
    return (invisible(x))
  }

  if (!isTRUE(shrunk) && !isFALSE(shrunk))
    stop('`shrunk` must be TRUE or FALSE.', call. = FALSE)
  if (!is.numeric(conf_level) || length(conf_level) != 1L || is.na(conf_level) ||
      !(conf_level > 0 && conf_level < 1))
    stop('`conf_level` must be a single number strictly between 0 and 1.', call. = FALSE)

  covariate <- da_rank_covariate(x, covariate)
  r   <- x[x$covariate == covariate, , drop = FALSE]
  shr <- shrunk && 'log2_fc_shrunk' %in% names(r)
  est <- if (shr) r$log2_fc_shrunk else r$log2_fc
  se  <- if (shr) r$lfc_se_shrunk  else r$lfc_se
  q   <- stats::qnorm((1 + conf_level) / 2)

  da_plot(
    x, type, labels, n_features, list(...),
    est = est, p = r$p_adjusted, reject = r$reject, feature = r$feature,
    mean = attr(x, 'mean', exact = TRUE), lo = est - q * se, hi = est + q * se,
    what     = covariate,
    est_lab  = if (shr) 'Log2 fold change (shrunk)' else lfc_label(x),
    mean_lab = 'Mean of normalized counts (log2)',
    interval = sprintf('%s %s', plot_pct(conf_level),
                       if (shr) 'posterior intervals' else 'Wald confidence intervals'),
    num = numerator, den = denominator )

  invisible(x)
}


# DESeq2's plotDispEsts(): gene-wise, trend and final dispersions against
# the base mean, log-log.
deseq2_plot_dispersion <- function (x, args) {
  m  <- 2^attr(x, 'mean', exact = TRUE)
  dg <- attr(x, 'disp_gene', exact = TRUE)
  dt <- attr(x, 'disp_trend', exact = TRUE)
  df <- attr(x, 'dispersion', exact = TRUE)
  out <- attr(x, 'disp_outlier', exact = TRUE)
  if (is.null(dg) || is.null(df) || is.null(m))  # nocov start
    stop('This result has no dispersions: fit it again with this version of ecodive.', call. = FALSE)  # nocov end
  ok <- is.finite(m) & m > 0 & is.finite(dg) & is.finite(df)
  if (!any(ok))
    stop('No feature has dispersions to plot.', call. = FALSE)
  ylim <- range(dg[ok], df[ok], dt[ok & is.finite(dt)], finite = TRUE)

  # Room for the y axis's labels (1e-08).
  opar <- graphics::par('mar')
  on.exit(graphics::par(mar = opar))
  graphics::par(mar = pmax(opar, c(0, 5.1, 0, 0)))

  plot_do(
    graphics::plot.default, c(list(m[ok], dg[ok]), args),
    list(
      log = 'xy', pch = 16, cex = 0.45, col = 'black', las = 1, ylim = ylim,
      main = da_plot_title(x, 'dispersion'), xlab = 'Mean of normalized counts',
      ylab = 'Dispersion',
      sub = sprintf('fit: %s; %d dispersion outliers', attr(x, 'fit_type', exact = TRUE), sum(out[ok] %in% TRUE)) ))
  graphics::points(m[ok], df[ok], pch = 16, cex = 0.45, col = 'dodgerblue')
  o <- ok & out %in% TRUE
  if (any(o)) graphics::points(m[o], df[o], pch = 1, cex = 1.6, col = 'dodgerblue')
  t <- ok & is.finite(dt)
  if (any(t)) {
    i <- which(t)[order(m[t])]
    graphics::lines(m[i], dt[i], col = 'red', lwd = 2)
  }
  graphics::legend(
    'bottomleft', c('gene-wise', 'trend', 'final'), bty = 'n', cex = 0.8,
    pch = c(16, NA, 16), lty = c(NA, 1, NA), lwd = c(NA, 2, NA),
    col = c('black', 'red', 'dodgerblue') )
  invisible()
}


# For the tests: deseq2() with `dispersions` (final) and/or `size_factors`
# fixed, returning every intermediate (deseq2_fit()'s list).
deseq2_details <- function (counts, ..., dispersions = NULL, size_factors = NULL) {
  args <- lapply(as.list(formals(deseq2))[-1L], eval)
  args <- utils::modifyList(args, list(...))
  env  <- list2env(c(list(counts = counts), args))
  deseq2_fit(env, inject = list(dispersions = dispersions, size_factors = size_factors))
}
