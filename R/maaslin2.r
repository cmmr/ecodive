# Copyright (c) 2026 ecodive authors
# Licensed under the MIT License: https://opensource.org/license/mit
#
# maaslin2() is a port of MaAsLin 2 (Maaslin2 1.28.0, Bioconductor; MIT,
# Copyright (c) 2018 Harvard School of Public Health; the notice is in
# src/maaslin2.c and inst/COPYRIGHTS): R/Maaslin2.R Maaslin2()'s option
# checks and order of steps, R/fit.R fit.data()'s intercept dropping and
# joint adjustment, restructured for ecodive (see plans/maaslin2.md). The
# filters, normalizations, transforms and fits are in src/maaslin2.c.

#' Multivariable Association with Linear Models (MaAsLin 2)
#'
#' Fits, for each feature, a linear model of its normalized and transformed
#' abundance on the covariates of a model (Mallick et al. 2021), after
#' filtering out rare and constant features, and adjusts the coefficients'
#' p-values together. With the defaults, the model is of \eqn{\log_2}
#' relative abundance, zeros replaced by half the feature's smallest
#' non-zero proportion. A port of Maaslin2 1.28.0's linear models.
#'
#' @inheritParams maaslin3
#'
#' @param counts  A numeric matrix of non-negative abundances (samples
#'        \eqn{\times} features), counts or proportions, or any of the
#'        objects listed under **Input Types**. Negative values are allowed
#'        only with `norm = 'none'` and `transform = 'none'` or `'ast'`.
#'
#' @param norm  How the kept features are normalized (MaAsLin 2's
#'        `normalization`): `'percent'` (the default; each sample's values
#'        divided by its total over the kept features, MaAsLin 2's `'TSS'`),
#'        `'clr'` (MaAsLin 2's `'CLR'`: \eqn{\ln(x + 1)} minus its mean over
#'        the sample's kept features), `'css'` (MaAsLin 2's `'CSS'`:
#'        metagenomeSeq's cumulative-sum scaling, with `cumNormStat()`'s
#'        percentile, as `MRcounts(norm = TRUE)`), `'tmm'` (MaAsLin 2's
#'        `'TMM'`: each sample divided by its edgeR TMM effective library
#'        size and multiplied by their mean), or `'none'`. CSS and TMM are
#'        computed over the kept features, as [size_factors()] computes
#'        them, so a sample without counts in those is an error.
#'
#' @param transform  The transform of the normalized values (MaAsLin 2's
#'        `transform`): `'log'` (the default): \eqn{\log_2}, each feature's
#'        zeros replaced first by half its smallest positive value;
#'        `'logit'`: \eqn{\ln(x / (1 - x))}, with 0 for values of 0 or 1;
#'        `'ast'`: the arcsine square root, \eqn{\mathrm{sign}(x)
#'        \arcsin\sqrt{|x|}}; or `'none'`. `'logit'` and `'ast'` need
#'        `norm = 'percent'` or `'none'` (and values between 0 and 1, or -1
#'        and 1); `'log'` can't be used with `norm = 'clr'`.
#'
#' @param analysis_method  The per-feature model: `'lm'` (the default and
#'        only choice; MaAsLin 2's `'LM'`). MaAsLin 2's count models
#'        (`'cplm'`, `'negbin'`, `'zinb'`) aren't ported (see **Details**).
#'
#' @param min_abundance,min_prevalence  A feature is tested only when more
#'        than `min_prevalence` (a proportion) of the samples have a value
#'        above `min_abundance`, in `counts` as given. Defaults `0` and
#'        `0.1`, as MaAsLin 2: present in more than 10% of the samples.
#'
#' @param min_variance  A feature is tested only when the variance of its
#'        values in `counts` (over the samples) is above this. Default `0`,
#'        as MaAsLin 2: constant features are left out.
#'
#' @param standardize  `TRUE` (the default, as MaAsLin 2) to centre and
#'        scale every numeric variable of `formula` to unit standard
#'        deviation before fitting, so that their coefficients are per
#'        standard deviation; `FALSE` for coefficients per unit.
#'
#' @param alpha  The significance level for `reject` (MaAsLin 2's
#'        `max_significance`). Default `0.05` (MaAsLin 2: `0.25`).
#'
#' @param p_adjust  How to adjust the p-values for testing many features
#'        and covariates: any method of [stats::p.adjust()] (`'holm'`, the
#'        default, as ecodive's other DA methods; `'BH'`, as MaAsLin 2;
#'        `'hochberg'`, `'hommel'`, `'bonferroni'`, `'BY'`, `'fdr'`,
#'        `'none'`). Every feature's and covariate's p-value is adjusted
#'        together, as one family.
#'
#' @return A data frame of class `c('ecodive_maaslin2', 'data.frame')` with
#'   a row per feature and covariate (every design column but the
#'   intercept), in the order of `counts`:
#'
#'   * `feature`, `covariate`: the feature's name (or its index as text),
#'     and the design column, as [stats::model.matrix()] names it
#'     (`'statusmoderate'`, `'age'`).
#'   * `coef`, `se`: the coefficient, in units of the transformed abundance
#'     (log2 fold change in relative abundance, with the defaults), and its
#'     standard error.
#'   * `dof`: its degrees of freedom: the residual's, or with a random
#'     intercept Satterthwaite's.
#'   * `n`: the number of samples; `n_nonzero`: those where the feature's
#'     value is above 0 (MaAsLin 2's `N` and `N.not.zero`).
#'   * `p_value`, `p_adjusted`: the t-test's p-value and its adjustment
#'     (MaAsLin 2's `pval` and `qval`).
#'   * `reject`: `TRUE` when `p_adjusted` is at most `alpha`.
#'   * `flag`: why a feature has no results, or `NA`: `'Filtered:
#'     min_prevalence'`, `'Filtered: min_variance'` (left out by the
#'     filters, before normalizing), `'All values are the same'` (constant
#'     after transforming), `'The mixed model did not converge'`, or
#'     `'Aliased: a combination of other design columns'`.
#'
#'   Values that can't be estimated are `NaN`. Attributes: `method`
#'   (`'maaslin2'`), `formula`, `groups` (the term of interest, or `NULL`),
#'   `design` (the model matrix, standardized), `random` (with a random
#'   intercept: its grouping variable), `norm`, `transform`,
#'   `analysis_method`, `alpha`, `p_adjust`, `filters` (the values of
#'   `min_abundance`, `min_prevalence` and `min_variance`), `log_base` (of
#'   the coefficients: `2` with `transform = 'log'`, `exp(1)` with
#'   `'logit'`, or with `norm = 'clr'` and `transform = 'none'`; else
#'   `NA`), and per feature (named by feature, `NaN` for those filtered
#'   out) `mean` (its mean transformed abundance), `prevalence` (the
#'   proportion of samples where its value is above 0), `resid_sd` (the
#'   model's residual standard deviation) and, with a random intercept,
#'   `random_sd` (the random intercepts' standard deviation). [plot()]
#'   draws volcano, MA, forest and rank plots ([plot.ecodive_maaslin2()]).
#'
#' @details
#' **The steps**, as MaAsLin 2's:
#'
#' 1. **Filter**: features present (above `min_abundance`) in too few
#'    samples, or with too little variance, are set aside. They are
#'    reported with a `flag` and no results, and take no part in the
#'    normalization or the adjustment.
#' 2. **Normalize** the kept features (`norm`).
#' 3. **Standardize** the numeric covariates (`standardize`).
#' 4. **Transform** each feature (`transform`).
#' 5. **Fit** each feature's linear model to `formula` by least squares,
#'    over all the samples, and test each coefficient with a t-test on the
#'    residual degrees of freedom (as MaAsLin 2's `glm(family =
#'    'gaussian')`).
#' 6. **Adjust** every feature's and covariate's p-value together
#'    (`p_adjust`).
#'
#' With the defaults, a coefficient is the change in \eqn{\log_2} of the
#' feature's proportion of each sample per unit of the covariate (per
#' standard deviation of a numeric one), or between a factor's level and
#' its reference: a \eqn{\log_2} fold change of relative abundance, with
#' zeros replaced.
#'
#' **Repeated measures.** With `(1 | id)` in `formula`, each feature's model
#' gets a random intercept for each value of `id` (a subject, say). It is a
#' linear mixed model fitted by restricted maximum likelihood (REML), as
#' MaAsLin 2's `lmerTest::lmer()`, with Satterthwaite's degrees of freedom;
#' ecodive finds the REML optimum exactly (see [linda()]), where lme4's
#' optimizer stops a little short, so results differ from MaAsLin 2's by
#' about \eqn{10^{-6}}.
#'
#' **What the benchmarks say.** MaAsLin 2's default linear model (TSS +
#' LOG) is among the better-behaved DA methods in realistic benchmarks:
#' Pelto et al. (2025) found it among the most replicable and sensitive
#' over 69 gut datasets, Wirbel et al. (2024) found the equivalent linear
#' model to control the false discovery rate (FDR) with confounders, and
#' Nearing et al. (2022) found its results among the most consistent
#' across 38 datasets. But it models **relative** abundance with no
#' compositional correction, so its FDR rises when many features change in
#' the same direction (Yang & Chen 2022). [maaslin3()] (whose median
#' comparison is that correction), [linda()] and [da_sensitivity()] are
#' alternatives or checks. MaAsLin 2's count models (`CPLM`, `NEGBIN`,
#' `ZINB`) inflated the FDR in its own benchmark (above 75% in some
#' settings; Mallick et al. 2021), and aren't ported.
#'
#' **Differences from Maaslin2.** The results are those of Maaslin2 1.28.0
#' (to about \eqn{10^{-10}}, or \eqn{10^{-6}} with a random intercept),
#' except that:
#'
#' * Every feature is reported: those filtered out, and those that can't
#'   be fitted, with `NaN` and a `flag`. MaAsLin 2 leaves out the filtered
#'   ones; a feature constant after its transform gets its numerical noise
#'   as results there.
#' * A mixed model that doesn't converge is flagged (with `NaN` results).
#'   MaAsLin 2 reports lme4's fit, and logs any warning it gives (such as
#'   lme4's for covariates on very different scales).
#' * `p_adjust` defaults to `'holm'` and `alpha` to `0.05` (MaAsLin 2:
#'   `'BH'` and `0.25`).
#' * Factor levels: a factor's own order, else sorted in the C locale,
#'   the first level the reference; there is no `reference` argument (make
#'   the variable a factor with its levels in order). MaAsLin 2 sorts in
#'   the session's locale, and needs `reference` for a variable of more
#'   than two levels that isn't a factor.
#' * Missing values in `data` are an error (MaAsLin 2 leaves those samples
#'   out of each fit).
#' * Of random effects, one random intercept, `(1 | id)`; MaAsLin 2 takes
#'   several.
#' * `transform = 'log'` with `norm = 'clr'` is an error (MaAsLin 2 takes
#'   \eqn{\log_2} of negative CLR values, so every fit fails), as is
#'   `'logit'` of values above 1 (MaAsLin 2 then reads values as
#'   percentages).
#' * The result is one data frame in the order of `counts`, with the
#'   design column in `covariate` (MaAsLin 2: sorted by q-value, with the
#'   variable and its level in `metadata` and `value`; for a factor,
#'   `covariate` is the variable's name followed by the level).
#' * Not ported: the count models, the plots, files
#'   and logs, `save_models`, residuals, fitted values and random effects,
#'   and reading tables from files.
#'
#' **Computation.** The table is read by feature from its sparse form, the
#' design decomposed once, and the features fitted in parallel C, each from
#' its own values, so results are identical for any number of `cpus`.
#'
#' @section Same names in other packages:
#' Maaslin2 (Bioconductor) has `Maaslin2()`, the original.
#'
#' @inheritSection documentation Input Types
#'
#' @references
#' Mallick, H., Rahnavard, A., McIver, L. J., et al. (2021). Multivariable
#' association discovery in population-scale meta-omics studies. *PLoS
#' Computational Biology*, 17(11), e1009442.
#' \doi{10.1371/journal.pcbi.1009442}
#'
#' Nearing, J. T., Douglas, G. M., Hayes, M. G., et al. (2022). Microbiome
#' differential abundance methods produce different results across 38
#' datasets. *Nature Communications*, 13, 342.
#' \doi{10.1038/s41467-022-28034-z}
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
#' Wirbel, J., Essex, M., Forslund, S. K., & Zeller, G. (2024). A realistic
#' benchmark for differential abundance testing and confounder adjustment
#' in human microbiome studies. *Genome Biology*, 25, 247.
#' \doi{10.1186/s13059-024-03390-9}
#'
#' Kuznetsova, A., Brockhoff, P. B., & Christensen, R. H. B. (2017).
#' lmerTest package: tests in linear mixed effects models. *Journal of
#' Statistical Software*, 82(13), 1-26. \doi{10.18637/jss.v082.i13}
#'
#' @seealso [da_test()], [maaslin3()], [da_lm()], [linda()],
#'   [da_sensitivity()].
#'
#' @export
#' @examples
#'     # 40 samples, 30 features; f1 to f4 are more abundant in group b.
#'     set.seed(1)
#'     x <- matrix(rpois(40 * 30, 8) * rbinom(40 * 30, 1, 0.7), 40, 30)
#'     colnames(x) <- paste0('f', 1:30)
#'     meta <- data.frame(
#'       grp = rep(c('a', 'b'), each = 20),
#'       age = round(runif(40, 20, 60)) )
#'     x[21:40, 1:4] <- x[21:40, 1:4] * 5
#'
#'     res <- maaslin2(x, ~ grp + age, meta, groups = 'grp')
#'     res
#'     plot(res)
#'
#'     # As MaAsLin 2's defaults would give it.
#'     maaslin2(x, ~ grp + age, meta, p_adjust = 'BH', alpha = 0.25)
#'
#'     # The design column's variable and level, as MaAsLin 2's `metadata`
#'     # and `value`.
#'     res$metadata <- ifelse(startsWith(res$covariate, 'grp'), 'grp', res$covariate)
#'     res$value    <- sub('^grp', '', res$covariate)
#'
#'     # Two samples from each of 20 subjects: a random intercept per subject.
#'     meta$subject <- rep(sprintf('s%02d', 1:20), 2)
#'     maaslin2(x, ~ grp + age + (1 | subject), meta, groups = 'grp')
#'
maaslin2 <- function (
    counts, formula = NULL, data = NULL, groups = NULL, margin = 1L,
    norm = 'percent', transform = 'log', analysis_method = 'lm',
    min_abundance = 0, min_prevalence = 0.1, min_variance = 0,
    standardize = TRUE, alpha = 0.05, p_adjust = 'holm', cpus = n_cpus() ) {

  env <- environment()

  #--------------------------------------------------------
  # Arguments.
  #--------------------------------------------------------
  norm_name <- m2_choice(norm, 'norm', c('percent', 'clr', 'css', 'tmm', 'none'))
  env$norm  <- 'none'
  info <- da_input(env)
  norm <- norm_name
  counts <- env$counts
  n <- info$n
  D <- info$D

  transform <- m2_choice(transform, 'transform', c('log', 'logit', 'ast', 'none'))

  am <- analysis_method
  if (is.character(am) && length(am) == 1L && !is.na(am) && tolower(am) %in% c('cplm', 'negbin', 'zinb'))
    stop(
      "`analysis_method = '", am, "'`: of MaAsLin 2's models, ecodive has the ",
      "linear model ('lm') only. Its count models inflated the false ",
      'discovery rate in its own benchmark (Mallick et al. 2021).', call. = FALSE )
  analysis_method <- m2_choice(am, 'analysis_method', c('lm', 'lm'))

  if (transform %in% c('logit', 'ast') && !norm %in% c('percent', 'none'))
    stop(
      "`transform = '", transform, "'` can only be used with `norm = 'percent'` ",
      "or `'none'`, as in MaAsLin 2.", call. = FALSE )
  if (norm == 'clr' && transform == 'log')
    stop(
      "`transform = 'log'` needs positive values, and clr values are logs ",
      "already (with negative values): use `transform = 'none'`.", call. = FALSE )

  vals <- stored_values(counts)
  if (norm != 'none' || transform %in% c('log', 'logit')) {
    if (any(vals < 0))
      stop('`counts` must not contain negative values', if (norm == 'none')
        paste0(" (except with norm = 'none' and transform = 'none' or 'ast')"), '.', call. = FALSE)
  }
  if (norm == 'none' && transform == 'logit' && any(vals > 1))
    stop(
      "`transform = 'logit'` needs proportions, values between 0 and 1: ",
      "use `norm = 'percent'`.", call. = FALSE )
  if (norm == 'none' && transform == 'ast' && any(abs(vals) > 1))
    stop(
      'AST transform is only valid for values between -1 and 1. Please ',
      'select an appropriate normalization option or normalize your data ',
      'prior to running.', call. = FALSE )
  remove('vals')

  for (a in c('min_abundance', 'min_variance')) {
    v <- env[[a]]
    if (!is.numeric(v) || length(v) != 1L || !is.finite(v))
      stop('`', a, '` must be a single finite number.', call. = FALSE)
  }
  if (!is.numeric(min_prevalence) || length(min_prevalence) != 1L || is.na(min_prevalence) ||
      min_prevalence < 0 || min_prevalence > 1)
    stop('`min_prevalence` must be a single number between 0 and 1.', call. = FALSE)
  if (!isTRUE(standardize) && !isFALSE(standardize))
    stop('`standardize` must be TRUE or FALSE.', call. = FALSE)

  alpha    <- env$alpha
  p_adjust <- env$p_adjust


  #--------------------------------------------------------
  # The design, with an optional random intercept.
  #--------------------------------------------------------
  rnd <- formula_random(formula)
  des <- da_design(
    rnd$fixed, data, groups, info$samples, n, 'maaslin2()',
    standardize = standardize )
  X  <- des$X
  P  <- ncol(X)
  dX <- X
  attributes(dX) <- list(dim = dim(X))
  storage.mode(dX) <- 'double'

  keep <- setdiff(seq_len(P), des$intercept + 1L)
  if (!length(keep))
    stop('`formula` must have at least one term besides the intercept.', call. = FALSE)
  covariates <- colnames(X)[keep]
  K <- length(keep)

  mixed <- !is.null(rnd$random)
  codes <- NULL
  if (mixed) {
    v <- rnd$random
    if (!v %in% names(des$data))
      stop('Not found in `data`: ', name_list(v), call. = FALSE)
    idv <- des$data[[v]]
    if (anyNA(idv))
      stop('Missing values (NA) in `data` column ', name_list(v), call. = FALSE)
    idf   <- factor(as.character(idv), levels = sort(unique(as.character(idv)), method = 'radix'))
    codes <- as.integer(idf)
    J <- max(codes)
    if (J < 2L)
      stop('The random intercept\'s `', v, '` must have at least two values.', call. = FALSE)
    if (J >= n)
      stop(
        'The random intercept\'s `', v, '` must have fewer values than there ',
        'are samples (', J, ' values, ', n, ' samples).', call. = FALSE )
    if (qr(dX)$rank < P)
      stop(
        'With a random intercept, the design must be of full rank: no column ',
        'may be a combination of others.', call. = FALSE )
  }


  #--------------------------------------------------------
  # The fits.
  #--------------------------------------------------------
  fit <- tryCatch(
    .Call(
      C_maaslin2_fit, counts, env$margin, as.double(min_abundance),
      as.double(n * min_prevalence), as.double(min_variance),
      match(norm, c('none', 'percent', 'clr', 'css', 'tmm')) - 1L,
      match(transform, c('none', 'log', 'logit', 'ast')) - 1L,
      dX, codes, cpus ),
    error = function (e) m2_sample_error(e, norm, info$samples) )

  st <- fit$status
  if (all(st %in% 1:2))
    stop(
      'No feature passes the filters (min_abundance = ', min_abundance,
      ', min_prevalence = ', min_prevalence, ', min_variance = ', min_variance,
      '): lower them.', call. = FALSE )
  if (any(st == 5L))  # nocov start: the R checks above catch these
    stop(
      'AST transform is only valid for values between -1 and 1. Please ',
      'select an appropriate normalization option or normalize your data ',
      'prior to running.', call. = FALSE )  # nocov end

  coef <- fit$coef[, keep, drop = FALSE]
  se   <- fit$se[, keep, drop = FALSE]
  dof  <- fit$df[, keep, drop = FALSE]
  p    <- 2 * stats::pt(-abs(coef / se), dof)

  flag <- rep(NA_character_, D)
  flag[st == 1L] <- 'Filtered: min_prevalence'
  flag[st == 2L] <- 'Filtered: min_variance'
  flag[st == 3L] <- 'All values are the same'
  flag[st == 4L] <- 'The mixed model did not converge'
  flag <- matrix(flag, D, K)
  flag[is.na(flag) & is.na(coef)] <- 'Aliased: a combination of other design columns'

  q  <- p
  ok <- !is.na(p)
  q[ok] <- stats::p.adjust(p[ok], p_adjust)
  rej <- !is.na(q) & q <= alpha


  #--------------------------------------------------------
  # The result, a row per feature and covariate.
  #--------------------------------------------------------
  byrow <- function (m) { v <- as.vector(t(m)); if (is.double(v)) v[is.na(v)] <- NaN; v }
  features <- info$features

  out <- data.frame(
    feature    = rep(features, each = K),
    covariate  = rep(covariates, times = D),
    coef       = byrow(coef),
    se         = byrow(se),
    dof        = byrow(dof),
    n          = rep(n, D * K),
    n_nonzero  = rep(fit$n_nonzero, each = K),
    p_value    = byrow(p),
    p_adjusted = byrow(q),
    reject     = as.vector(t(rej)),
    flag       = as.vector(t(flag)),
    stringsAsFactors = FALSE )

  nan <- function (v) { v[is.na(v)] <- NaN; stats::setNames(v, features) }

  attr(out, 'method')          <- 'maaslin2'
  attr(out, 'formula')         <- if (mixed) formula_with_random(des$formula, rnd$random) else des$formula
  attr(out, 'groups')          <- des$groups
  attr(out, 'design')          <- X
  if (mixed) attr(out, 'random') <- rnd$random
  attr(out, 'norm')            <- norm
  attr(out, 'transform')       <- transform
  attr(out, 'analysis_method') <- analysis_method
  attr(out, 'alpha')           <- alpha
  attr(out, 'p_adjust')        <- p_adjust
  attr(out, 'filters')         <- c(
    min_abundance = as.double(min_abundance), min_prevalence = as.double(min_prevalence),
    min_variance = as.double(min_variance) )
  attr(out, 'log_base')        <- if (transform == 'log') 2
    else if (transform == 'logit' || (norm == 'clr' && transform == 'none')) exp(1)
    else NA_real_
  attr(out, 'mean')            <- nan(fit$mean)
  attr(out, 'prevalence')      <- nan(fit$n_nonzero / n)
  attr(out, 'resid_sd')        <- nan(fit$resid_sd)
  if (mixed) attr(out, 'random_sd') <- nan(fit$theta * fit$resid_sd)
  class(out) <- c('ecodive_maaslin2', 'data.frame')
  out
}



# A single choice among `opts`, by name (case ignored).
m2_choice <- function (x, what, opts) {
  opts <- unique(opts)
  if (!is.character(x) || length(x) != 1L || is.na(x) || !tolower(x) %in% opts)
    stop('`', what, '` must be ',
         if (length(opts) == 1L) paste0("'", opts, "'")
         else paste0(paste0("'", opts[-length(opts)], "'", collapse = ', '),
                     ", or '", opts[[length(opts)]], "'"),
         '.', call. = FALSE)
  tolower(x)
}



#' Plot a MaAsLin 2 Result
#'
#' Views of a [maaslin2()] result for one covariate, each feature a point
#' (or a row), with the features rejected highlighted and the most
#' significant of them named:
#'
#' * `"volcano"` (the default): the coefficient against its adjusted
#'   p-value.
#' * `"ma"`: the coefficient against the feature's mean transformed
#'   abundance.
#' * `"forest"`: the coefficients and their confidence intervals of the
#'   `n_features` most significant features.
#' * `"rank"`: every feature's coefficient, sorted (see **Rank plots**).
#'
#' @param x  The result of [maaslin2()].
#'
#' @param covariate  Which covariate to plot, as named in the result's
#'        `covariate` column (such as `"statusmoderate"` or `"age"`).
#'        Defaults to the first column of the term of interest (`groups`),
#'        or else to the first covariate.
#'
#' @param type  The plot: `"volcano"` (the default), `"ma"`, `"forest"`,
#'        or `"rank"`.
#'
#' @inheritParams plot.ecodive_linda
#'
#' @inheritSection plot.ecodive_ancombc Rank plots
#'
#' @details
#' Coefficients are in the units of the result's `norm` and `transform`
#' (log2 by default, its `log_base`).
#'
#' * **Volcano plot.** The y axis is \eqn{-\log_{10}} of the adjusted
#'   p-value (0 is drawn at the smallest positive double), with a dashed
#'   line at `alpha`.
#' * **MA plot.** The x axis is the feature's mean transformed abundance
#'   (the `mean` attribute).
#' * **Forest plot.** Bars over \eqn{\mathrm{coef} \pm q\,\mathrm{se}},
#'   with \eqn{q} the \eqn{(1 + }`conf_level`\eqn{)/2} quantile of the t
#'   distribution with `dof` degrees of freedom; they aren't adjusted for
#'   testing many features.
#'
#' Features whose values are `NaN` (those filtered out, among others) are
#' left out. The subtitle names the covariate and counts the features
#' rejected.
#'
#' @return `x`, invisibly.
#'
#' @export
#' @examples
#'     set.seed(1)
#'     x <- matrix(rpois(30 * 25, 10) * rbinom(30 * 25, 1, 0.7), 30, 25)
#'     x[16:30, 1:3] <- x[16:30, 1:3] * 6
#'     res <- maaslin2(x, groups = rep(c('a', 'b'), each = 15))
#'     plot(res)
#'     plot(res, type = 'ma')
#'     plot(res, type = 'forest', n_features = 10)
#'     plot(res, type = 'rank', numerator = 1:3)
plot.ecodive_maaslin2 <- function (
    x, covariate = NULL, type = c('volcano', 'ma', 'forest', 'rank'), labels = 10,
    n_features = 30, conf_level = 0.95, numerator = NULL, denominator = NULL, ... ) {

  type <- test_plot_type(type, c('volcano', 'ma', 'forest', 'rank'))
  covariate <- da_rank_covariate(x, covariate)

  if (!is.numeric(conf_level) || length(conf_level) != 1L || is.na(conf_level) ||
      !(conf_level > 0 && conf_level < 1))
    stop('`conf_level` must be a single number strictly between 0 and 1.', call. = FALSE)

  r   <- x[x$covariate == covariate, , drop = FALSE]
  q   <- suppressWarnings(stats::qt((1 + conf_level) / 2, r$dof))
  b   <- attr(x, 'log_base', exact = TRUE)
  tr  <- attr(x, 'transform', exact = TRUE)
  est_lab <- if (isTRUE(b == 2)) 'Coefficient (log2)'
    else if (identical(tr, 'logit')) 'Coefficient (logit)'
    else if (isTRUE(abs(b - exp(1)) < 1e-12)) 'Coefficient (natural log)'
    else if (identical(tr, 'ast')) 'Coefficient (arcsine square root)'
    else 'Coefficient'

  da_plot(
    x, type, labels, n_features, list(...),
    est = r$coef, p = r$p_adjusted, reject = r$reject, feature = r$feature,
    mean = attr(x, 'mean', exact = TRUE),
    lo = r$coef - q * r$se, hi = r$coef + q * r$se,
    what     = covariate,
    est_lab  = est_lab,
    mean_lab = 'Mean abundance (transformed)',
    interval = sprintf('unadjusted %s confidence intervals', plot_pct(conf_level)),
    num = numerator, den = denominator )

  invisible(x)
}


# C_maaslin2_fit()'s "m2_sample <code> <sample>" errors (norm = 'css' or
# 'tmm'), reworded with the sample's name; other errors as they are.
m2_sample_error <- function (e, norm, samples) {
  m <- regmatches(conditionMessage(e), regexec('m2_sample ([0-9]+) ([0-9]+)', conditionMessage(e)))[[1]]
  if (!length(m)) stop(e)  # nocov
  s  <- as.integer(m[[3]])
  nm <- if (is.null(samples)) s else paste0("'", samples[[s]], "'")
  if (m[[2]] == '1')
    stop(
      'Sample ', nm, ' has no counts in the features kept by the filters; ',
      "MaAsLin 2's ", toupper(norm), ' normalization needs some. Remove it, ',
      'or lower `min_abundance`, `min_prevalence` or `min_variance`.', call. = FALSE )
  stop(
    'Sample ', nm, "'s values are too small for CSS normalization (its ",
    'factor is not positive). Scale them up, or choose another `norm`.', call. = FALSE )
}
