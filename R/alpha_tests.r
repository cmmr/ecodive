# Copyright (c) 2026 ecodive authors
# Licensed under the MIT License: https://opensource.org/license/mit



#' Tests of Alpha Diversity
#'
#' Classical tests of whether alpha diversity differs between groups of
#' samples, or changes with a numeric variable: Wilcoxon's rank-sum test
#' (`alpha_wilcoxon()`), Welch's t-test (`alpha_ttest()`), the
#' Kruskal-Wallis test with Dunn's post-hoc tests (`alpha_kruskal()`),
#' linear models, ANOVA and mixed models with a random intercept
#' (`alpha_lm()`), and Spearman's or Pearson's correlation test
#' (`alpha_cor()`). Each tests every metric (column) of `x` separately, and
#' gives the results of base R's [stats::wilcox.test()], [stats::t.test()],
#' [stats::kruskal.test()], [stats::lm()] (with [stats::anova()],
#' [stats::drop1()] and [stats::confint()]) or [stats::cor.test()], and for
#' mixed models those of lmerTest and emmeans, computed in parallel C.
#' [alpha_test()] runs any of them by name.
#'
#' @param x  The alpha diversity values: a numeric vector with one value
#'        per sample (such as from [alpha_div()]), or a matrix or data frame
#'        with a row per sample and a column per metric (such as
#'        `sapply(c('shannon', 'observed'), alpha_div, counts = counts)`,
#'        [alpha_div_rarefied()] or [hill_standardize()]). Samples are
#'        matched to `data` and `groups` by name when both have names, else
#'        by position. Values that are not finite (`NA`, `NaN`, `Inf`) are
#'        missing: each metric is tested on the samples where it is finite,
#'        with a warning.
#'
#' @param groups  The grouping to compare (`alpha_cor()`: the numeric
#'        variable to correlate with): the name of a column of `data`, or a
#'        vector with one value per sample. `alpha_lm()`: with `formula`,
#'        the name of its term of interest (the one `pairwise = TRUE`
#'        compares and [plot()] shows); alone, the model `~ groups`. Samples
#'        with a missing value (`NA`) are left out, with a warning.
#'
#' @param data  A data frame of sample metadata, with a row per sample,
#'        holding `groups` and the variables of `formula`. Its rows are
#'        matched to the samples of `x` by name when both have names, else
#'        by position. Default: `NULL`.
#'
#' @param formula  `alpha_lm()`: the model, a one-sided formula over the
#'        columns of `data`, such as `~ treatment + age`, or the same as a
#'        string. Factors (and character or logical columns) are coded with
#'        treatment contrasts, their first level (in sorted order, or a
#'        factor's own order) the reference. One random intercept, such as
#'        `(1 | subject)`, makes it a linear mixed model, for repeated
#'        measures of the same subjects. `NULL` (the default) is `~ groups`.
#'
#' @param contrast  `alpha_wilcoxon()`, `alpha_ttest()`: which two groups
#'        to compare, as `c(group1, group2)`; effects are `group1` minus
#'        `group2`. Use `NA` as `group2` to compare `group1` with all other
#'        samples pooled. `NULL` (the default) needs exactly two groups, and
#'        compares the first (in sorted order, or a factor's first level)
#'        with the second.
#'
#' @param pairwise  If `TRUE`, also compare every pair of groups, each with
#'        its p-values adjusted by `p_adjust` across the pairs of its metric.
#'        For `alpha_wilcoxon()` and `alpha_ttest()`, the result then has a
#'        row per metric and pair (each pair tested on its own two groups'
#'        samples); for `alpha_kruskal()` and `alpha_lm()`, the pairs are in
#'        the result's `pairwise` attribute. Default: `FALSE`.
#'
#' @param p_adjust  How to adjust the pairs' p-values (only with `pairwise =
#'        TRUE`): any method of [stats::p.adjust()] (`'holm'`, the default;
#'        `'BH'`; `'bonferroni'`; `'none'`; ...). Each metric's pairs are
#'        one family; to adjust across metrics too, call [stats::p.adjust()]
#'        on the table's `p_value` column.
#'
#' @param conf_level  The confidence level of the intervals (`ci_lower`,
#'        `ci_upper`). Strictly between 0 and 1. Default: `0.95`.
#'
#' @param var_equal  `alpha_ttest()`: `FALSE` (the default) for Welch's
#'        t-test, `TRUE` for Student's, with a pooled variance.
#'
#' @param posthoc  `alpha_kruskal()` with `pairwise = TRUE`: how to compare
#'        each pair of groups: `'dunn'` (the default), Dunn's (1964) z-tests
#'        on the ranks of all samples; or `'kruskal'`, the Kruskal-Wallis
#'        test on each pair's samples alone, as QIIME 2's
#'        `alpha-group-significance`.
#'
#' @param by  `alpha_lm()`: what to test, as [permanova()]'s `by`:
#'        `'terms'` (the default) for sequential F-tests of each term, in the
#'        order of `formula` (type I, [stats::anova()]); `'margin'` for an
#'        F-test of each term that can be dropped from the model
#'        ([stats::drop1()], type III for terms not in an interaction);
#'        `'overall'` for one F-test of the whole model; `'onedf'` for a
#'        t-test of each coefficient ([stats::summary.lm()]). Mixed models take
#'        `'margin'` (their default) or `'onedf'`.
#'
#' @param method  `alpha_cor()`: `'spearman'` (the default; rank
#'        correlation) or `'pearson'`.
#'
#' @param cpus  How many threads to use. Results are identical for any
#'        number. Default: all available CPU cores ([n_cpus()]).
#'
#' @return A data frame, with a row per metric (and pair, term or
#'   coefficient), in the order of `x`'s columns, then of the pairs (in the
#'   groups' order: `"a"` with `"b"`, `"a"` with `"c"`, ..., `"b"` with
#'   `"c"`, ...) or of the terms. Its class is
#'   `c('ecodive_alpha_wilcoxon', 'data.frame')` (and `_ttest`, `_kruskal`,
#'   `_lm` or `_cor`). Every result starts with `metric` (the column name
#'   of `x`, or for a vector, its variable name) and has a `p_value`
#'   column; pairwise results also `p_adjusted`. Missing results (a group
#'   without values, a constant metric) are `NaN`.
#'
#'   * `alpha_wilcoxon()`: `group1`, `group2`, `n1`, `n2` (each group's
#'     number of values), `w` (Wilcoxon's \eqn{W}: `group1`'s rank sum minus
#'     its smallest possible value), `auc` (\eqn{W / (n_1 n_2)}, the
#'     probability that a `group1` value is above a `group2` value, ties
#'     counting half), `median_diff` (`group1`'s median minus `group2`'s),
#'     `location_shift` (the Hodges-Lehmann estimate: the median of the
#'     \eqn{n_1 n_2} differences between the groups' values), `ci_lower`,
#'     `ci_upper` (its confidence interval), `p_value`.
#'   * `alpha_ttest()`: `group1`, `group2`, `n1`, `n2`, `mean1`, `mean2`,
#'     `diff` (`mean1 - mean2`), `ci_lower`, `ci_upper`, `t`, `dof`,
#'     `cohen_d` (`diff` divided by the pooled standard deviation, with
#'     \eqn{n_1 + n_2 - 2} degrees of freedom), `p_value`.
#'   * `alpha_kruskal()`: `n`, `n_groups` (the groups with values), `h`
#'     (Kruskal-Wallis' \eqn{H}, corrected for ties), `dof`,
#'     `epsilon_squared` (\eqn{H (n + 1) / (n^2 - 1)}, Tomczak & Tomczak
#'     2014's effect size), `p_value`. With `pairwise = TRUE`, the
#'     `pairwise` attribute has `metric`, `group1`, `group2`, `n1`, `n2`,
#'     then for Dunn's tests `mean_rank1`, `mean_rank2`, `z`, and for
#'     `posthoc = 'kruskal'` `h`; then `p_value` and `p_adjusted`.
#'   * `alpha_lm()`: by `'terms'` or `'margin'`, `term`, `df`, `sum_sq`,
#'     `mean_sq`, `f`, `den_df` and `p_value` (`'terms'` adds a
#'     `"Residuals"` row per metric, as `anova()`); by `'overall'`, `df`,
#'     `den_df`, `f`, `p_value`; by `'onedf'`, `covariate` (the design
#'     column, `'(Intercept)'` first), `estimate`, `se`, `t`, `dof`,
#'     `ci_lower`, `ci_upper`, `p_value`. With `pairwise = TRUE`, the
#'     `pairwise` attribute has `metric`, `group1`, `group2`, `estimate`
#'     (the difference between the two groups' model means), `se`, `dof`,
#'     `t`, `ci_lower`, `ci_upper`, `p_value`, `p_adjusted`.
#'   * `alpha_cor()`: `n`, `estimate` (Spearman's \eqn{\rho} or Pearson's
#'     \eqn{r}), `statistic` (Spearman's \eqn{S}, or Pearson's \eqn{t}),
#'     `dof` (\eqn{n - 2}), `ci_lower`, `ci_upper` (Pearson's, by Fisher's
#'     z; `NaN` for Spearman's), `p_value`.
#'
#'   Attributes: `method` (the function's name); `values` (a list of `x`,
#'   the samples' values as tested, a matrix with a column per metric, and
#'   `groups`, their groups or variable, for [plot()]); and as they apply,
#'   `contrast` (the two groups compared, when not pairwise), `conf_level`,
#'   `var_equal`, `p_adjust` and `posthoc` (with `pairwise = TRUE`),
#'   `pairwise` (the pairs' table, `alpha_kruskal()` and `alpha_lm()`),
#'   and for `alpha_lm()`: `formula`, `groups` (the term of interest, or
#'   `NULL`), `by`, and per metric (named by metric) `r_squared` and
#'   `adj_r_squared` (linear models) or `random` (the random intercept's
#'   variable), `random_sd` and `resid_sd` (the random intercept's and the
#'   residuals' standard deviations; mixed models).
#'
#' @details
#' **The tests.** For each metric:
#'
#' * `alpha_wilcoxon()`: `wilcox.test(a, b, conf.int = TRUE)` of `group1`'s
#'   values `a` and `group2`'s `b`, two-sided, with its defaults as of R
#'   4.6.0: the exact p-value when both groups have fewer than 50 values
#'   (with ties, from the exact distribution given the ties), else the
#'   normal approximation, corrected for ties and continuity. The
#'   Hodges-Lehmann estimate is the median of the differences; without ties
#'   and with both groups under 50, its interval is the exact one
#'   (Hollander, Wolfe & Chicken 2014), as `wilcox.test()`'s; otherwise it is
#'   the interval of shifts that the normal approximation (with continuity
#'   correction) doesn't reject, solved exactly as order statistics of the
#'   differences, where `wilcox.test()` searches for it numerically with
#'   [stats::uniroot()] (so its ends, and its estimate, differ from these
#'   by up to about \eqn{10^{-4}} of the data's scale). With ties and both
#'   groups under 50, R 4.6.0 and later invert the exact test given the
#'   ties instead, and can give a narrower or wider interval.
#'   When no interval of differences reaches `conf_level` (very small
#'   groups), the interval is \eqn{(-\infty, \infty)}, as `wilcox.test()`'s
#'   from R 4.6.0 on (before, it gave the range of the differences).
#' * `alpha_ttest()`: `t.test(a, b, var.equal = var_equal, conf.level =
#'   conf_level)`. With a group of a single sample, Welch's test has no
#'   variance for it: its statistics are `NaN`, with a warning.
#' * `alpha_kruskal()`: `kruskal.test(values, groups)`: \eqn{H = (12 / (n (n
#'   + 1)) \sum_j R_j^2 / n_j - 3 (n + 1)) / (1 - \sum (t^3 - t) / (n^3 -
#'   n))}, with \eqn{R_j} group \eqn{j}'s rank sum and \eqn{t} the sizes of
#'   the ties, against \eqn{\chi^2} with (groups - 1) degrees of freedom.
#'   Dunn's (1964) test of groups \eqn{a} and \eqn{b} is \eqn{z = (\bar R_a
#'   - \bar R_b) / \sqrt{(n (n + 1) / 12 - \sum (t^3 - t) / (12 (n - 1)))
#'   (1 / n_a + 1 / n_b)}}, on the ranks of all samples, with a two-sided
#'   normal p-value, as scikit-posthocs' `posthoc_dunn()` and FSA's
#'   `dunnTest()`.
#' * `alpha_lm()`: `lm(values ~ ...)` with `formula`'s design; by
#'   `'terms'`, `anova()`; by `'margin'`, `drop1(test = 'F')`; by
#'   `'overall'`, `summary()`'s F-statistic; by `'onedf'`, `summary()`'s
#'   coefficients with `confint()`'s intervals. With `pairwise = TRUE`, the
#'   differences between each pair of `groups`' levels in the one fitted
#'   model, with its residual degrees of freedom, as
#'   `emmeans::pairs(emmeans(fit, ~ groups), adjust = 'none')`: covariates
#'   are held at the same values for both levels, and every sample informs
#'   the residual variance. `groups` must then be a factor, not in an
#'   interaction.
#' * `alpha_lm()` with `(1 | subject)`: a linear mixed model fitted by REML
#'   (as `lme4::lmer()`), with Satterthwaite's degrees of freedom for each
#'   coefficient and contrast (as lmerTest and `emmeans(..., lmer.df =
#'   'satterthwaite')`); by `'margin'`, lmerTest's `drop1()`: an F-test of
#'   each term's coefficients, with the denominator degrees of freedom of
#'   Fai & Cornelius (1996) for several (as lmerTest: 2 when a contrast's
#'   own degrees of freedom are 2 or fewer, and their common value when
#'   they are all equal). The subjects must not be determined by the fixed
#'   effects (as when each has a group of its own), or the random
#'   intercept's variance can't be estimated: that is an error. A fit whose
#'   random intercept has no variance (a singular fit) is the linear
#'   model's, with its standard errors.
#' * `alpha_cor()`: `cor.test(values, groups, method, exact = FALSE)`:
#'   Pearson's t-test, with Fisher's z interval (for at least 4 samples);
#'   or Spearman's \eqn{\rho} of the average ranks, with the p-value of
#'   \eqn{t = \rho \sqrt{(n - 2) / (1 - \rho^2)}} (as SciPy's `spearmanr()`
#'   and QIIME 2's `alpha-correlation`; R's exact p-value for small samples
#'   without ties isn't computed).
#'
#' **Which test.** Wilcoxon's and Kruskal-Wallis' tests need no assumption
#' about the values' distribution; the t-test and linear models assume
#' roughly normal residuals, which Shannon diversity often has and
#' richness less often. Use `alpha_lm()` for covariates, and its random
#' intercept for repeated measures of the same subjects: their values are
#' correlated, and testing them as independent gives p-values that are
#' too small. Alpha diversity depends on sequencing depth, so test values
#' that are comparable across samples ([alpha_div_rarefied()],
#' [hill_standardize()]), or add log depth to the model.
#'
#' **Differences from other implementations.**
#'
#' * dunn.test reports one-sided p-values, \eqn{P(Z \ge |z|)}, unless
#'   `altp = TRUE`; these are two-sided, as FSA's and scikit-posthocs'.
#' * QIIME 2's `alpha-group-significance` adjusts the pairs' p-values with
#'   Benjamini-Hochberg (`p_adjust = 'BH'`); the default here is Holm's.
#' * emmeans' default degrees of freedom for mixed models are
#'   Kenward-Roger's; these are Satterthwaite's (`lmer.df =
#'   'satterthwaite'`).
#' * rbiom's `adiv_stats()` adjusts the p-values of its whole table, and
#'   compares pairs by refitting the model to each pair's samples.
#'
#' **Computation.** Each metric is a task of its own in C (the ranks, the
#' Hodges-Lehmann order statistics, selected from the \eqn{n_1 n_2}
#' differences without forming them, and the least-squares and REML
#' fits), so results are identical for any number of `cpus`. The p-values
#' are those of base R to rounding (about \eqn{10^{-12}}).
#'
#' @references
#' Dunn, O. J. (1964). Multiple comparisons using rank sums.
#' *Technometrics*, 6, 241-252. \doi{10.1080/00401706.1964.10490181}
#'
#' Fai, A. H.-T., & Cornelius, P. L. (1996). Approximate F-tests of multiple
#' degree of freedom hypotheses in generalized least squares analyses of
#' unbalanced split-plot experiments. *Journal of Statistical Computation
#' and Simulation*, 54, 363-378. \doi{10.1080/00949659608811740}
#'
#' Hollander, M., Wolfe, D. A., & Chicken, E. (2014). *Nonparametric
#' Statistical Methods* (3rd ed.). Wiley.
#'
#' Kruskal, W. H., & Wallis, W. A. (1952). Use of ranks in one-criterion
#' variance analysis. *Journal of the American Statistical Association*,
#' 47, 583-621. \doi{10.1080/01621459.1952.10483441}
#'
#' Kuznetsova, A., Brockhoff, P. B., & Christensen, R. H. B. (2017).
#' lmerTest package: tests in linear mixed effects models. *Journal of
#' Statistical Software*, 82(13), 1-26. \doi{10.18637/jss.v082.i13}
#'
#' Tomczak, M., & Tomczak, E. (2014). The need to report effect size
#' estimates revisited. *Trends in Sport Sciences*, 21, 19-25.
#'
#' @seealso [alpha_test()], [alpha_div()], [plot.ecodive_alpha_test()],
#'   [da_wilcoxon()] for the same tests of each feature of a count table.
#'
#' @export
#' @examples
#'     # Shannon diversity and richness of 24 samples in three groups.
#'     set.seed(1)
#'     counts <- matrix(rpois(24 * 30, 3), 24, 30)
#'     rownames(counts) <- paste0('S', 1:24)
#'     meta <- data.frame(
#'       row.names = rownames(counts),
#'       diet      = rep(c('A', 'B', 'C'), each = 8),
#'       subject   = rep(paste0('P', 1:8), 3),
#'       age       = rep(round(runif(8, 20, 60)), 3) )
#'     counts[meta$diet == 'C', 1:8] <- 0
#'     adiv <- sapply(c('shannon', 'observed'), alpha_div, counts = counts)
#'
#'     # Two groups.
#'     alpha_wilcoxon(adiv, 'diet', meta, contrast = c('A', 'C'))
#'
#'     # Every pair of groups.
#'     alpha_ttest(adiv, 'diet', meta, pairwise = TRUE)
#'
#'     # All groups, with Dunn's tests of each pair.
#'     res <- alpha_kruskal(adiv, 'diet', meta, pairwise = TRUE)
#'     res
#'     plot(res, metric = 'observed')
#'
#'     # Repeated measures of each subject: a random intercept.
#'     alpha_lm(adiv, ~ diet + age + (1 | subject), meta, groups = 'diet', pairwise = TRUE)
#'
#'     # A numeric variable.
#'     alpha_cor(adiv, 'age', meta)
#'
alpha_wilcoxon <- function (
    x, groups, data = NULL, contrast = NULL, pairwise = FALSE,
    p_adjust = 'holm', conf_level = 0.95, cpus = n_cpus() ) {

  if (missing(groups)) groups <- NULL
  p_given <- !missing(p_adjust)
  alpha_two_sample(environment(), 'alpha_wilcoxon', alpha_label(substitute(x)))
}


#' @rdname alpha_wilcoxon
#' @export
alpha_ttest <- function (
    x, groups, data = NULL, contrast = NULL, var_equal = FALSE,
    pairwise = FALSE, p_adjust = 'holm', conf_level = 0.95, cpus = n_cpus() ) {

  if (missing(groups)) groups <- NULL
  p_given <- !missing(p_adjust)
  alpha_two_sample(environment(), 'alpha_ttest', alpha_label(substitute(x)))
}


#' @rdname alpha_wilcoxon
#' @export
alpha_kruskal <- function (
    x, groups, data = NULL, pairwise = FALSE, posthoc = 'dunn',
    p_adjust = 'holm', cpus = n_cpus() ) {

  if (missing(groups)) groups <- NULL
  p_given  <- !missing(p_adjust)
  ph_given <- !missing(posthoc)
  alpha_kruskal_fit(environment(), alpha_label(substitute(x)))
}


#' @rdname alpha_wilcoxon
#' @export
alpha_lm <- function (
    x, formula = NULL, data = NULL, groups = NULL, by = 'terms',
    pairwise = FALSE, p_adjust = 'holm', conf_level = 0.95, cpus = n_cpus() ) {

  p_given  <- !missing(p_adjust)
  by_given <- !missing(by)
  alpha_lm_fit(environment(), alpha_label(substitute(x)))
}


#' @rdname alpha_wilcoxon
#' @export
alpha_cor <- function (
    x, groups, data = NULL, method = 'spearman', conf_level = 0.95,
    cpus = n_cpus() ) {

  if (missing(groups)) groups <- NULL
  alpha_cor_fit(environment(), alpha_label(substitute(x)))
}



#------------------------------------------------------------------------------
# Input.
#------------------------------------------------------------------------------

# A vector's metric label: its variable name, or 'x'.
alpha_label <- function (expr) {
  if (is.name(expr)) as.character(expr) else 'x'
}


# `x` as an n x m double matrix, NaN where not finite. Returns list(X,
# metrics, samples).
alpha_values <- function (x, xname) {

  bad <- function () stop(
    '`x` must be a numeric vector with one value per sample, or a numeric ',
    'matrix or data frame with a row per sample and a column per metric.',
    call. = FALSE )

  if (is.data.frame(x)) {
    if (!length(x) || !all(vapply(x, is.numeric, logical(1)))) bad()
    samples <- if (.row_names_info(x) > 0) rownames(x) else NULL
    metrics <- names(x)
    X <- matrix(as.double(unlist(x, use.names = FALSE)), nrow(x), length(x))
  }
  else if (is.matrix(x)) {
    if (!is.numeric(x)) bad()
    samples <- rownames(x)
    metrics <- colnames(x)
    X <- matrix(as.double(x), nrow(x), ncol(x))
  }
  else if (is.atomic(x) && is.null(dim(x)) && is.numeric(x)) {
    samples <- names(x)
    metrics <- xname
    X <- matrix(as.double(x), ncol = 1L)
  }
  else bad()

  if (ncol(X) < 1L) stop('`x` must have at least one metric (column).', call. = FALSE)
  if (nrow(X) < 2L) stop('`x` must have at least two samples.', call. = FALSE)

  if (is.null(metrics)) metrics <- as.character(seq_len(ncol(X)))
  blank <- is.na(metrics) | !nzchar(metrics)
  metrics[blank] <- as.character(which(blank))
  if (!is.null(samples) && (anyNA(samples) || anyDuplicated(samples))) {
    if (anyDuplicated(samples))
      stop('`x` has duplicate sample names.', call. = FALSE)
    samples <- NULL
  }

  X[!is.finite(X)] <- NaN
  list(X = X, metrics = as.character(metrics), samples = samples)
}


# `data` as a data frame (a vector becomes its column `group`), or NULL.
alpha_data <- function (data) {
  if (is.null(data)) return (NULL)
  if (is.null(dim(data)) && is.atomic(data)) {
    nms  <- names(data)
    data <- data.frame(group = data, stringsAsFactors = FALSE)
    if (!is.null(nms) && !anyDuplicated(nms) && !anyNA(nms)) rownames(data) <- nms
  }
  if (!is.data.frame(data)) {
    if (!is.matrix(data))
      stop('`data` must be a data.frame, matrix, vector, or factor.', call. = FALSE)
    data <- as.data.frame(data, stringsAsFactors = FALSE)
  }
  data
}


# The variable `groups` (a column name of `data`, or values) for each
# sample of `x`. Returns list(values (one per sample, NA kept), name (the
# column's name, or NULL), data (aligned with the samples, or NULL)).
alpha_variable <- function (groups, data, n, samples) {

  if (is.null(groups))
    stop('`groups` is required: one value per sample, or a column name of `data`.', call. = FALSE)
  if (!is.atomic(groups) || !is.null(dim(groups)))
    stop(
      '`groups` must be a vector or factor with one value per sample, ',
      'or the name of a column of `data`.', call. = FALSE )

  data <- alpha_data(data)
  idx  <- NULL
  if (!is.null(data)) {
    dn  <- if (.row_names_info(data) > 0) rownames(data) else NULL
    idx <- match_rows(samples, n, dn, nrow(data), ref = '`x`')
  }

  val  <- per_sample(groups, 'groups', data, idx, samples, n, ref = '`x`')
  name <- if (!is.null(data) && is.character(groups) && length(groups) == 1L &&
              groups %in% names(data)) groups

  # A factor's NA level (from addNA()) is a group like any other.
  if (is.factor(val) && anyNA(levels(val))) {
    lev <- levels(val)
    lev[is.na(lev)] <- make.unique(c(lev[!is.na(lev)], 'NA'))[[sum(!is.na(lev)) + 1L]]
    levels(val) <- lev
  }

  list(values = val, name = name, data = if (!is.null(data)) data[idx, , drop = FALSE])
}


# Samples with NA left out, with a warning naming `what`. Returns the
# logical vector of samples kept.
alpha_keep <- function (miss, what) {
  if (any(miss))
    warning(
      sum(miss), ' sample', if (sum(miss) > 1) 's', ' with a missing value ',
      '(NA) in ', what, if (sum(miss) > 1) ' were' else ' was', ' left out.',
      call. = FALSE )
  !miss
}


# One warning per metric with missing (non-finite) values.
alpha_missing_warning <- function (X, metrics) {
  nm <- colSums(is.na(X))
  for (j in which(nm > 0))
    warning(
      'Metric "', metrics[[j]], '": ', nm[[j]], ' sample', if (nm[[j]] > 1) 's',
      ' with a missing or non-finite value (NA, NaN, or Inf) ',
      if (nm[[j]] > 1) 'were' else 'was', ' left out of its test.', call. = FALSE )
}


# A categorical variable as a factor: a factor's levels (those used), FALSE
# before TRUE, or sorted values.
alpha_factor <- function (v) {
  if (is.factor(v)) return (droplevels(v))
  lev <- sort(unique(v), method = 'radix')
  factor(v, levels = lev, labels = as.character(lev))
}


alpha_conf_level <- function (v) {
  if (!is.numeric(v) || length(v) != 1L || is.na(v) || !(v > 0 && v < 1))
    stop('`conf_level` must be a single number strictly between 0 and 1.', call. = FALSE)
  as.double(v)
}


alpha_flag <- function (v, arg) {
  if (!isTRUE(v) && !isFALSE(v)) stop('`', arg, '` must be TRUE or FALSE.', call. = FALSE)
  v
}


# p.adjust() over the non-NaN p-values of each metric (`by`, its index).
alpha_adjust <- function (p, by, method) {
  out <- p
  for (k in unique(by)) {
    i  <- which(by == k & !is.na(p))
    if (length(i)) out[i] <- stats::p.adjust(p[i], method)
  }
  out
}


# Rows of a table built one comparison (pair, term) at a time, each a data
# frame with a row per metric, reordered by metric, then comparison.
alpha_rows <- function (parts) {
  out <- do.call(rbind, parts)
  m   <- nrow(parts[[1]])
  ord <- order(rep(seq_len(m), length(parts)), rep(seq_along(parts), each = m))
  out <- out[ord, , drop = FALSE]
  rownames(out) <- NULL
  out
}


# Double columns' NA as NaN.
alpha_nan <- function (df) {
  for (j in seq_along(df)) if (is.double(df[[j]])) df[[j]][is.na(df[[j]])] <- NaN
  df
}


# The result: class, `method`, then the given attributes in order.
alpha_result <- function (out, id, ...) {
  out   <- alpha_nan(out)
  attrs <- list(...)
  attr(out, 'method') <- id
  for (a in names(attrs)) if (!is.null(attrs[[a]])) attr(out, a) <- attrs[[a]]
  class(out) <- c(paste0('ecodive_', id), 'data.frame')
  out
}


# The common part of the group tests: the values, the groups (NA left
# out), checks. Returns list(X, metrics, groups (factor, or numeric for
# alpha_cor()), name).
alpha_group_input <- function (env, xname, categorical = TRUE) {

  validate_cpus(env)
  vals <- alpha_values(env$x, xname)
  n    <- nrow(vals$X)
  var  <- alpha_variable(env$groups, env$data, n, vals$samples)

  keep <- alpha_keep(is.na(var$values),
    if (is.null(var$name)) '`groups`' else paste0('`data` column ', name_list(var$name)) )
  X <- vals$X[keep, , drop = FALSE]
  g <- var$values[keep]

  if (categorical) {
    g <- alpha_factor(g)
    if (nlevels(g) < 2L)
      stop('`groups` must have at least two different values.', call. = FALSE)
  }
  else if (!is.numeric(g) || is.factor(g)) {
    stop(
      '`groups` must be numeric for a correlation; for categorical groups, ',
      'use alpha_wilcoxon(), alpha_kruskal(), or alpha_lm().', call. = FALSE )
  }

  alpha_missing_warning(X, vals$metrics)
  list(X = X, metrics = vals$metrics, groups = g, name = var$name)
}



#------------------------------------------------------------------------------
# alpha_wilcoxon() and alpha_ttest().
#------------------------------------------------------------------------------
alpha_two_sample <- function (env, id, xname) {

  ttest <- id == 'alpha_ttest'
  conf_level <- alpha_conf_level(env$conf_level)
  pairwise   <- alpha_flag(env$pairwise, 'pairwise')
  p_method   <- pairwise_method(pairwise, env$p_adjust, env$p_given)
  if (ttest) var_equal <- alpha_flag(env$var_equal, 'var_equal')

  inp <- alpha_group_input(env, xname)
  X   <- inp$X
  g   <- inp$groups
  lev <- levels(g)
  m   <- ncol(X)


  #--------------------------------------------------------
  # The comparisons: each a side per sample (1, 2, or 0).
  #--------------------------------------------------------
  if (pairwise) {
    if (!is.null(env$contrast))
      stop('Give `contrast` or `pairwise = TRUE`, not both.', call. = FALSE)
    combos <- utils::combn(length(lev), 2L)
    gi     <- as.integer(g)
    sides  <- lapply(seq_len(ncol(combos)), function (k)
      ifelse(gi == combos[1, k], 1L, ifelse(gi == combos[2, k], 2L, 0L)) )
    g1 <- lev[combos[1, ]]
    g2 <- lev[combos[2, ]]
    contrast <- NULL
  }
  else {
    if (is.null(env$contrast) && length(lev) > 2L)
      stop(
        '`groups` has ', length(lev), ' groups: give `contrast = c(group1, ',
        'group2)` to compare two of them, or `pairwise = TRUE` to compare ',
        'every pair, or test them all with alpha_kruskal().', call. = FALSE )
    ct <- if (is.null(env$contrast)) dirmult_contrast(g, lev[1:2]) else dirmult_contrast(g, env$contrast)
    sides    <- list(ct$side)
    g1       <- ct$contrast[[1]]
    g2       <- ct$contrast[[2]]
    contrast <- c(group1 = g1, group2 = g2)
  }


  #--------------------------------------------------------
  # Each comparison, every metric at once.
  #--------------------------------------------------------
  warned <- character(0)
  parts <- lapply(seq_along(sides), function (k) {

    side <- sides[[k]]
    res  <- .Call(C_da_tests, X, 1L, 0L, 0, side, if (ttest) 2L else 1L, env$cpus)
    m1   <- res[, 1]
    m2   <- res[, 2]

    base <- data.frame(
      metric = inp$metrics,
      group1 = rep(g1[[k]], m),
      group2 = rep(g2[[k]], m),
      n1     = as.integer(m1),
      n2     = as.integer(m2),
      stringsAsFactors = FALSE )

    if (ttest) {
      if (!var_equal) for (s in 1:2) {
        lab <- if (s == 1L) g1[[k]] else g2[[k]]
        if (sum(side == s) == 1L && !lab %in% warned) {
          warned <<- c(warned, lab)
          warning(
            'Group "', lab, '" has a single sample, so no variance: Welch\'s ',
            '`t`, p-values and intervals with it are NaN.', call. = FALSE )
        }
      }
      tt <- da_ttest_values(res, var_equal, conf_level)
      return (cbind(base, data.frame(
        mean1    = res[, 3],
        mean2    = res[, 4],
        diff     = res[, 3] - res[, 4],
        ci_lower = tt$ci_lower,
        ci_upper = tt$ci_upper,
        t        = tt$t,
        dof      = tt$dof,
        cohen_d  = (res[, 3] - res[, 4]) / tt$pooled_sd,
        p_value  = tt$p )))
    }

    wp <- da_wilcox_p(res)
    hl <- alpha_hodges_lehmann(X, side, m1, m2, wp$exact, conf_level, env$cpus)
    cbind(base, data.frame(
      w              = wp$w,
      auc            = wp$w / (m1 * m2),
      median_diff    = res[, 5] - res[, 6],
      location_shift = hl[, 1],
      ci_lower       = hl[, 2],
      ci_upper       = hl[, 3],
      p_value        = wp$p ))
  })

  out <- alpha_rows(parts)
  if (pairwise)
    out$p_adjusted <- alpha_adjust(out$p_value, rep(seq_len(m), each = length(sides)), p_method)

  alpha_result(
    out, id,
    contrast   = contrast,
    var_equal  = if (ttest) var_equal,
    conf_level = conf_level,
    p_adjust   = p_method,
    values     = list(x = alpha_x(X, inp$metrics), groups = g, name = inp$name) )
}


# The values as kept, with the metrics' names.
alpha_x <- function (X, metrics) {
  colnames(X) <- metrics
  X
}


# The Hodges-Lehmann estimate (the median of the n1 n2 differences) and
# its interval, as order statistics of the differences. Exact without
# ties when both sides are under 50 (as wilcox.test() from R 4.6.2, from
# ecodive's own distribution: wilcox_ci_rank()); otherwise the shifts that
# the normal approximation, with its continuity correction and variance
# corrected for the ties within each side, doesn't reject. When no
# interval of differences reaches the level (rank 0), (-Inf, Inf).
# Returns an m x 3 matrix.
alpha_hodges_lehmann <- function (X, side, m1, m2, exact, conf_level, cpus) {

  N  <- m1 * m2
  a2 <- (1 - conf_level) / 2
  kl <- rep(NaN, length(N))

  if (any(exact)) {
    key <- paste(m1, m2)
    for (k in unique(key[exact])) {
      i <- which(key == k & exact)
      kl[i] <- wilcox_ci_rank(a2, m1[[i[[1]]]], m2[[i[[1]]]])
    }
  }
  approx <- !exact & N > 0
  if (any(approx)) {
    t1 <- .Call(C_alpha_ranks, X, as.integer(side == 1L), 1L, cpus)$ties
    t2 <- .Call(C_alpha_ranks, X, as.integer(side == 2L), 1L, cpus)$ties
    nt <- m1 + m2
    sg <- sqrt(m1 * m2 / 12 * ((nt + 1) - (t1 + t2) / (nt * (nt - 1))))
    k  <- ceiling(N / 2 - stats::qnorm(1 - a2) * sg - 0.5)
    kl[approx] <- pmin(k, N)[approx]
  }

  # No interval of differences reaches the level: the whole line, as
  # wilcox.test() from R 4.6.0 on.
  out <- .Call(C_alpha_hl, X, as.integer(side), cbind(kl, N + 1 - kl), cpus)
  all <- !is.na(kl) & kl < 1 & N > 0
  out[all, 2] <- -Inf
  out[all, 3] <- Inf
  out
}



#------------------------------------------------------------------------------
# alpha_kruskal().
#------------------------------------------------------------------------------
alpha_kruskal_fit <- function (env, xname) {

  pairwise <- alpha_flag(env$pairwise, 'pairwise')
  p_method <- pairwise_method(pairwise, env$p_adjust, env$p_given)

  posthoc <- env$posthoc
  if (!is.character(posthoc) || length(posthoc) != 1L || is.na(posthoc) ||
      !posthoc %in% c('dunn', 'kruskal'))
    stop("`posthoc` must be 'dunn' or 'kruskal'.", call. = FALSE)
  if (!pairwise && env$ph_given)
    stop('`posthoc` is only used with `pairwise = TRUE`.', call. = FALSE)

  inp <- alpha_group_input(env, xname)
  X   <- inp$X
  g   <- inp$groups
  lev <- levels(g)
  G   <- length(lev)
  m   <- ncol(X)

  rk  <- .Call(C_alpha_ranks, X, as.integer(g), G, env$cpus)
  kw  <- kw_stat(rk)

  out <- data.frame(
    metric          = inp$metrics,
    n               = as.integer(kw$n),
    n_groups        = as.integer(kw$k),
    h               = kw$h,
    dof             = kw$k - 1,
    epsilon_squared = kw$h * (kw$n + 1) / (kw$n^2 - 1),
    p_value         = kw$p,
    stringsAsFactors = FALSE )


  #--------------------------------------------------------
  # Pairs: Dunn's z on the overall ranks, or Kruskal-Wallis
  # on each pair's samples.
  #--------------------------------------------------------
  pw <- NULL
  if (pairwise) {

    combos <- utils::combn(G, 2L)
    N      <- kw$n
    s2     <- N * (N + 1) / 12 - rk$ties / (12 * (N - 1))

    parts <- lapply(seq_len(ncol(combos)), function (k) {

      a  <- combos[1, k]
      b  <- combos[2, k]
      na <- rk$n[, a]
      nb <- rk$n[, b]
      base <- data.frame(
        metric = inp$metrics,
        group1 = rep(lev[[a]], m),
        group2 = rep(lev[[b]], m),
        n1     = as.integer(na),
        n2     = as.integer(nb),
        stringsAsFactors = FALSE )

      if (posthoc == 'dunn') {
        r1 <- rk$rank_sum[, a] / na
        r2 <- rk$rank_sum[, b] / nb
        z  <- (r1 - r2) / sqrt(s2 * (1 / na + 1 / nb))
        z[!(na > 0 & nb > 0)] <- NaN
        return (cbind(base, data.frame(
          mean_rank1 = r1,
          mean_rank2 = r2,
          z          = z,
          p_value    = 2 * stats::pnorm(-abs(z)) )))
      }

      gi    <- as.integer(g)
      codes <- ifelse(gi == a, 1L, ifelse(gi == b, 2L, 0L))
      kp    <- kw_stat(.Call(C_alpha_ranks, X, codes, 2L, env$cpus))
      cbind(base, data.frame(h = kp$h, p_value = kp$p))
    })

    pw <- alpha_nan(alpha_rows(parts))
    pw$p_adjusted <- alpha_adjust(pw$p_value, rep(seq_len(m), each = ncol(combos)), p_method)
  }

  alpha_result(
    out, 'alpha_kruskal',
    posthoc  = if (pairwise) posthoc,
    p_adjust = p_method,
    pairwise = pw,
    values   = list(x = alpha_x(X, inp$metrics), groups = g, name = inp$name) )
}


# Kruskal-Wallis' H from C_alpha_ranks()'s result: list(n, k (groups with
# values), h, p).
kw_stat <- function (rk) {
  cnt <- rk$n
  N   <- rowSums(cnt)
  k   <- rowSums(cnt > 0)
  S   <- rowSums(ifelse(cnt > 0, rk$rank_sum^2 / cnt, 0))
  h   <- (12 * S / (N * (N + 1)) - 3 * (N + 1)) / (1 - rk$ties / (N^3 - N))
  h[k < 2] <- NaN
  p   <- stats::pchisq(h, k - 1, lower.tail = FALSE)
  list(n = N, k = k, h = h, p = p)
}



#------------------------------------------------------------------------------
# alpha_lm().
#------------------------------------------------------------------------------
alpha_lm_fit <- function (env, xname) {

  validate_cpus(env)
  conf_level <- alpha_conf_level(env$conf_level)
  pairwise   <- alpha_flag(env$pairwise, 'pairwise')
  p_method   <- pairwise_method(pairwise, env$p_adjust, env$p_given)

  by <- env$by
  if (!is.character(by) || length(by) != 1L || is.na(by) ||
      !by %in% c('terms', 'margin', 'overall', 'onedf'))
    stop("`by` must be 'terms', 'margin', 'overall', or 'onedf'.", call. = FALSE)

  vals    <- alpha_values(env$x, xname)
  n       <- nrow(vals$X)
  samples <- vals$samples
  metrics <- vals$metrics

  rnd     <- formula_random(env$formula)
  mixed   <- !is.null(rnd$random)
  if (mixed) {
    if (!env$by_given) by <- 'margin'
    else if (by %in% c('terms', 'overall'))
      stop(
        "`by = '", by, "'` isn't available for mixed models (with a random ",
        "intercept): use 'margin' or 'onedf'.", call. = FALSE )
  }


  #--------------------------------------------------------
  # `data` aligned with the samples; `groups` values as its
  # column `group`; samples with NA in a variable left out.
  #--------------------------------------------------------
  formula <- rnd$fixed
  groups  <- env$groups
  if (is.null(formula) && is.null(groups))
    stop(
      '`formula` or `groups` is required, such as `formula = ~ treatment + age` ',
      'or `groups = "treatment"`.', call. = FALSE )

  data <- alpha_data(env$data)
  idx  <- NULL
  if (!is.null(data)) {
    dn  <- if (.row_names_info(data) > 0) rownames(data) else NULL
    idx <- match_rows(samples, n, dn, nrow(data), ref = '`x`')
  }
  al <- if (!is.null(data)) data[idx, , drop = FALSE]

  if (!is.null(groups)) {
    if (!is.atomic(groups) || !is.null(dim(groups)))
      stop(
        '`groups` must be the name of a column of `data`, or a vector with ',
        'one value per sample.', call. = FALSE )
    is_name <- is.character(groups) && length(groups) == 1L && !is.na(groups) &&
      !is.null(data) && groups %in% names(data)
    if (!is_name) {
      if (!is.null(formula))
        stop(
          'With `formula`, `groups` must name its term of interest, a ',
          'column of `data` in `formula`.', call. = FALSE )
      if (!is.null(data) && 'group' %in% names(data))
        stop(
          '`data` already has a column named "group": give `groups` as the ',
          'name of a column of `data`.', call. = FALSE )
      gv <- per_sample(groups, 'groups', data, idx, samples, n, ref = '`x`')
      if (is.null(al)) al <- data.frame(group = gv, stringsAsFactors = FALSE)
      else             al[['group']] <- gv
      groups <- 'group'
    }
    if (is.null(formula))
      formula <- stats::as.formula(call('~', as.name(groups)), env = globalenv())
  }
  if (is.null(al))
    stop('`data` is required: a data.frame of sample metadata.', call. = FALSE)

  f    <- formula
  if (is.character(f) && length(f) == 1L && !is.na(f))
    f <- tryCatch(str2lang(if (grepl('~', f, fixed = TRUE)) f else paste('~', f)), error = function (e) NULL)
  vars <- intersect(unique(c(tryCatch(all.vars(f), error = function (e) character(0)), rnd$random)), names(al))
  vna  <- vars[vapply(al[vars], anyNA, logical(1))]
  miss <- if (length(vna)) !stats::complete.cases(al[vna]) else logical(n)
  keep <- alpha_keep(miss, paste0('`data` column', if (length(vna) > 1) 's', ' ', name_list(vna)))

  Y  <- vals$X[keep, , drop = FALSE]
  al <- al[keep, , drop = FALSE]
  ss <- if (!is.null(samples)) samples[keep]
  rownames(al) <- ss
  nk <- nrow(Y)

  des <- da_design(formula, al, groups, ss, nk, 'A linear model')
  X   <- des$X
  P   <- ncol(X)
  asg <- attr(X, 'assign')
  tl  <- attr(X, 'term.labels')
  int <- as.integer(des$intercept >= 0L)
  dX  <- X
  attributes(dX) <- list(dim = dim(X))
  storage.mode(dX) <- 'double'
  covariates <- colnames(X)
  m <- ncol(Y)

  alpha_missing_warning(Y, metrics)


  #--------------------------------------------------------
  # The fits.
  #--------------------------------------------------------
  if (mixed) {
    v <- rnd$random
    if (!v %in% names(des$data))
      stop('Not found in `data`: ', name_list(v), call. = FALSE)
    codes <- as.integer(factor(as.character(des$data[[v]])))
    J <- max(codes)
    if (J < 2L)
      stop('The random intercept\'s `', v, '` must have at least two values.', call. = FALSE)
    if (J >= nk)
      stop(
        'The random intercept\'s `', v, '` must have fewer values than there ',
        'are samples (', J, ' values, ', nk, ' samples).', call. = FALSE )
    if (qr(dX)$rank < P)
      stop('A mixed model needs a design of full rank.', call. = FALSE)
    Z <- outer(codes, seq_len(J), '==') + 0
    if (qr(cbind(dX, Z))$rank == P)
      stop(
        'The random intercept\'s `', v, '` is confounded with the fixed ',
        'effects (they fix each of its values\' mean), so its variance ',
        'can\'t be estimated.', call. = FALSE )

    fit <- .Call(C_alpha_lmm, dX, Y, codes, env$cpus)
    failed <- which(!is.finite(fit$sigma))
    if (length(failed))
      warning(
        'The mixed model could not be fitted to metric', if (length(failed) > 1) 's', ' ',
        name_list(metrics[failed]), ' (too few values, or too few subjects, ',
        'left): its results are NaN.', call. = FALSE )
    V    <- fit$vcov
    coef <- fit$coef
    dof  <- fit$df
  }
  else {
    fit   <- .Call(C_alpha_lm, dX, Y, 1e-7, env$cpus)
    dfres <- as.double(fit$n - fit$rank)
    dfres[!(dfres > 0)] <- NaN
    s2    <- fit$rss / dfres
    V     <- fit$xtxi * s2
    coef  <- fit$coef
    dof   <- matrix(dfres, m, P)

    int_eff <- if (int) fit$effects[, 1L] else 0
    mss     <- rowSums(fit$effects^2, na.rm = TRUE) - ifelse(is.na(int_eff), 0, int_eff^2)
    r2      <- mss / (mss + fit$rss)
    adj_r2  <- 1 - (1 - r2) * ((fit$n - int) / dfres)
  }


  #--------------------------------------------------------
  # The table.
  #--------------------------------------------------------
  term_row <- function (term, df, sum_sq, f, den_df) {
    data.frame(
      metric  = metrics,
      term    = rep(term, m),
      df      = as.integer(df),
      sum_sq  = sum_sq,
      mean_sq = sum_sq / df,
      f       = f,
      den_df  = den_df,
      p_value = stats::pf(f, df, den_df, lower.tail = FALSE),
      stringsAsFactors = FALSE )
  }

  if (by == 'terms') {
    parts <- lapply(seq_along(tl), function (t) {
      eff <- fit$effects[, asg == t, drop = FALSE]
      df  <- rowSums(!is.na(eff))
      ss  <- rowSums(eff^2, na.rm = TRUE)
      ss[df == 0] <- NaN
      term_row(tl[[t]], df, ss, (ss / df) / s2, dfres)
    })
    parts <- c(parts, list(data.frame(
      metric  = metrics,
      term    = rep('Residuals', m),
      df      = as.integer(fit$n - fit$rank),
      sum_sq  = fit$rss,
      mean_sq = fit$rss / dfres,
      f       = NaN,
      den_df  = NaN,
      p_value = NaN,
      stringsAsFactors = FALSE )))
    out <- alpha_rows(parts)
  }

  else if (by == 'margin') {
    scope <- stats::drop.scope(stats::terms(des$formula))
    if (!length(scope))
      stop('`formula` has no terms to test.', call. = FALSE)
    parts <- lapply(match(scope, tl), function (t) {
      cols <- which(asg == t)
      if (mixed) {
        L   <- diag(P)[cols, , drop = FALSE]
        res <- vapply(seq_len(m), function (i)
          lmm_ftest(L, coef[i, ], V[i, , ], fit$dvdt[i, , ], fit$amat[i, ], fit$sigma[[i]]),
          numeric(2) )
        q  <- length(cols)
        ms <- res[1, ] * fit$sigma^2
        return (term_row(tl[[t]], rep(q, m), ms * q, res[1, ], res[2, ]))
      }
      Xr <- dX[, asg != t, drop = FALSE]
      if (ncol(Xr)) {
        fr <- .Call(C_alpha_lm, Xr, Y, 1e-7, env$cpus)
        rr <- fr$rss
        kr <- fr$rank
      }
      else {
        rr <- colSums(Y^2, na.rm = TRUE)
        kr <- integer(m)
      }
      df <- fit$rank - kr
      ss <- rr - fit$rss
      ss[df == 0] <- NaN
      term_row(tl[[t]], df, ss, (ss / df) / s2, dfres)
    })
    out <- alpha_rows(parts)
  }

  else if (by == 'overall') {
    df <- fit$rank - int
    f  <- (mss / df) / s2
    f[df == 0] <- NaN
    out <- data.frame(
      metric  = metrics,
      df      = as.integer(df),
      den_df  = dfres,
      f       = f,
      p_value = stats::pf(f, df, dfres, lower.tail = FALSE),
      stringsAsFactors = FALSE )
  }

  else {
    a <- (1 - conf_level) / 2
    parts <- lapply(seq_len(P), function (j) {
      est <- coef[, j]
      se  <- sqrt(V[, j, j])
      d   <- dof[, j]
      tt  <- est / se
      data.frame(
        metric    = metrics,
        covariate = rep(covariates[[j]], m),
        estimate  = est,
        se        = se,
        t         = tt,
        dof       = d,
        ci_lower  = est + se * stats::qt(a, d),
        ci_upper  = est + se * stats::qt(1 - a, d),
        p_value   = 2 * stats::pt(-abs(tt), d),
        stringsAsFactors = FALSE )
    })
    out <- alpha_rows(parts)
  }


  #--------------------------------------------------------
  # Pairs of `groups`' levels: contrasts of the one model.
  #--------------------------------------------------------
  pw <- NULL
  if (pairwise) {

    gname <- des$groups
    if (is.null(gname))
      stop('`pairwise = TRUE` needs `groups`: the factor whose levels to compare.', call. = FALSE)
    lev <- attr(X, 'xlevels')[[gname]]
    if (is.null(lev))
      stop(
        '`pairwise = TRUE` compares the levels of a categorical `groups`, but `',
        gname, '` is numeric.', call. = FALSE )
    tt <- stats::terms(des$formula)
    fm <- attr(tt, 'factors')
    if (any(fm[gname, ] > 0 & attr(tt, 'order') > 1L))
      stop(
        '`pairwise = TRUE` needs `', gname, '` not to be in an interaction: ',
        'its differences then depend on the other variable.', call. = FALSE )

    ti   <- match(gname, tl)
    cols <- which(asg == ti)
    L    <- length(lev)
    colf <- if (length(cols) == L - 1L) c(NA, cols) else if (length(cols) == L) cols
    if (is.null(colf))
      stop('`pairwise = TRUE` needs `', gname, '` coded with treatment contrasts.', call. = FALSE) # nocov

    combos <- utils::combn(L, 2L)
    a      <- (1 - conf_level) / 2
    parts  <- lapply(seq_len(ncol(combos)), function (k) {

      l <- numeric(P)
      i1 <- colf[[combos[1, k]]]
      i2 <- colf[[combos[2, k]]]
      if (!is.na(i1)) l[i1] <- l[i1] + 1
      if (!is.na(i2)) l[i2] <- l[i2] - 1
      nz <- which(l != 0)

      est <- drop(coef[, nz, drop = FALSE] %*% l[nz])
      v   <- 0
      for (j in nz) for (h in nz) v <- v + l[j] * l[h] * V[, j, h]

      if (mixed) {
        gt <- 0
        for (j in nz) for (h in nz) gt <- gt + l[j] * l[h] * fit$dvdt[, j, h]
        gs <- 2 * v / fit$sigma
        A  <- fit$amat
        q  <- gt^2 * A[, 1] + 2 * gt * gs * A[, 2] + gs^2 * A[, 3]
        d  <- ifelse(q > 0, 2 * v^2 / q, NaN)
      }
      else d <- dfres

      se <- sqrt(v)
      tv <- est / se
      data.frame(
        metric   = metrics,
        group1   = rep(lev[[combos[1, k]]], m),
        group2   = rep(lev[[combos[2, k]]], m),
        estimate = est,
        se       = se,
        dof      = d,
        t        = tv,
        ci_lower = est + se * stats::qt(a, d),
        ci_upper = est + se * stats::qt(1 - a, d),
        p_value  = 2 * stats::pt(-abs(tv), d),
        stringsAsFactors = FALSE )
    })

    pw <- alpha_nan(alpha_rows(parts))
    pw$p_adjusted <- alpha_adjust(pw$p_value, rep(seq_len(m), each = ncol(combos)), p_method)
  }


  #--------------------------------------------------------
  # What plots show: the term of interest, or else the
  # first term if it is a variable.
  #--------------------------------------------------------
  pv <- if (!is.null(des$groups)) des$groups else if (length(tl) && tl[[1]] %in% names(des$data)) tl[[1]]

  nm <- function (v) stats::setNames(v, metrics)
  alpha_result(
    out, 'alpha_lm',
    formula       = if (mixed) formula_with_random(des$formula, rnd$random) else des$formula,
    groups        = des$groups,
    by            = by,
    conf_level    = conf_level,
    p_adjust      = p_method,
    pairwise      = pw,
    r_squared     = if (!mixed) nm(r2),
    adj_r_squared = if (!mixed) nm(adj_r2),
    random        = if (mixed) rnd$random,
    random_sd     = if (mixed) nm(fit$theta * fit$sigma),
    resid_sd      = if (mixed) nm(fit$sigma),
    values        = list(
      x      = alpha_x(Y, metrics),
      groups = if (!is.null(pv)) des$data[[pv]],
      name   = pv ))
}


# An F-test of the contrasts L b (q x p) of one metric's mixed model, as
# lmerTest's: F = (L b)' (L V L')^-1 (L b) / q, with Satterthwaite's
# denominator degrees of freedom for one contrast, and for several Fai &
# Cornelius' (1996): each eigen-direction of L V L' gets Satterthwaite's
# nu_k, E = sum nu_k / (nu_k - 2), and ddf = 2 E / (E - q); 2 when any
# nu_k <= 2, and the common nu_k when they are all equal (within 1e-6), as
# lmerTest's outputs show. Returns c(f, ddf).
lmm_ftest <- function (L, b, V, dV, A, sigma) {

  if (anyNA(b) || anyNA(V) || anyNA(dV) || anyNA(A) || !is.finite(sigma))
    return (c(NaN, NaN))

  Am  <- matrix(c(A[[1]], A[[2]], A[[2]], A[[3]]), 2L)
  sat <- function (l) {
    v <- drop(l %*% V %*% l)
    g <- c(drop(l %*% dV %*% l), 2 * v / sigma)
    q <- drop(g %*% Am %*% g)
    if (q > 0) 2 * v^2 / q else NaN
  }

  q  <- nrow(L)
  Lb <- drop(L %*% b)
  if (q == 1L) {
    l <- L[1, ]
    return (c(Lb^2 / drop(l %*% V %*% l), sat(l)))
  }

  e  <- eigen(L %*% V %*% t(L), symmetric = TRUE)
  PL <- t(e$vectors) %*% L
  f  <- sum(drop(t(e$vectors) %*% Lb)^2 / e$values) / q
  nu <- apply(PL, 1L, sat)
  if (anyNA(nu)) return (c(f, NaN))

  # Settled from lmerTest's outputs: equal nu_k (as a balanced design's
  # between-subject contrasts have) give that df; otherwise any nu_k <= 2
  # gives 2 (as does E <= q, which needs one).
  if (max(nu) - min(nu) <= 1e-6 * max(nu)) return (c(f, mean(nu)))
  if (any(nu <= 2)) return (c(f, 2))
  E <- sum(nu / (nu - 2))
  c(f, 2 * E / (E - q))
}



#------------------------------------------------------------------------------
# alpha_cor().
#------------------------------------------------------------------------------
alpha_cor_fit <- function (env, xname) {

  conf_level <- alpha_conf_level(env$conf_level)
  method     <- env$method
  if (!is.character(method) || length(method) != 1L || is.na(method) ||
      !method %in% c('spearman', 'pearson'))
    stop("`method` must be 'spearman' or 'pearson'.", call. = FALSE)

  inp <- alpha_group_input(env, xname, categorical = FALSE)
  X   <- inp$X
  y   <- as.double(inp$groups)
  if (!all(is.finite(y)))
    stop('`groups` must not have infinite values.', call. = FALSE)

  res <- .Call(C_alpha_cor, X, y, method == 'spearman', env$cpus)
  n   <- res$n
  r   <- res$r
  r[n < 3L] <- NaN
  df  <- n - 2

  if (method == 'pearson') {
    stat <- sqrt(df) * r / sqrt(1 - r^2)
    z    <- atanh(r)
    se   <- 1 / sqrt(n - 3)
    zq   <- stats::qnorm((1 + conf_level) / 2)
    lo   <- ifelse(n > 3, tanh(z - zq * se), NaN)
    hi   <- ifelse(n > 3, tanh(z + zq * se), NaN)
    tt   <- stat
  }
  else {
    stat <- (n^3 - n) * (1 - r) / 6
    rr   <- 1 - 6 * stat / (n * (n^2 - 1))
    tt   <- rr / sqrt((1 - rr^2) / df)
    lo   <- hi <- rep(NaN, length(r))
  }
  p <- 2 * pmin(stats::pt(tt, df), stats::pt(tt, df, lower.tail = FALSE))
  p <- pmin(p, 1)

  out <- data.frame(
    metric    = inp$metrics,
    n         = as.integer(n),
    estimate  = r,
    statistic = stat,
    dof       = as.double(df),
    ci_lower  = lo,
    ci_upper  = hi,
    p_value   = p,
    stringsAsFactors = FALSE )

  alpha_result(
    out, 'alpha_cor',
    correlation = method,
    conf_level  = conf_level,
    values      = list(x = alpha_x(X, inp$metrics), groups = y, name = inp$name) )
}



#------------------------------------------------------------------------------
# Printing: the table (print_ecodive), then a kruskal or lm result's pairs.
#------------------------------------------------------------------------------

#' @export
print.ecodive_alpha_wilcoxon <- function (x, n = NULL, width = NULL, digits = 3L, ...) {
  print_alpha_test(x, n = n, width = width, digits = digits)
}
#' @export
print.ecodive_alpha_ttest   <- print.ecodive_alpha_wilcoxon
#' @export
print.ecodive_alpha_kruskal <- print.ecodive_alpha_wilcoxon
#' @export
print.ecodive_alpha_lm      <- print.ecodive_alpha_wilcoxon
#' @export
print.ecodive_alpha_cor     <- print.ecodive_alpha_wilcoxon


print_alpha_test <- function (x, n = NULL, width = NULL, digits = 3L) {

  df  <- x
  class(df) <- 'data.frame'
  sym <- print_sym()
  cat(
    print_table_lines(
      df,
      c(sprintf('A data.frame: %d %s %d', nrow(df), sym$times, length(df)), alpha_print_label(x)),
      n = n, width = width, digits = digits,
      attrs = print_attrs(x, c('names', 'row.names', 'class')) ),
    sep = '\n' )

  pw <- attr(x, 'pairwise', exact = TRUE)
  if (is.data.frame(pw)) {
    pa   <- attr(x, 'p_adjust', exact = TRUE)
    what <- if (identical(attr(x, 'posthoc', exact = TRUE), 'dunn')) "Dunn's tests"
            else if (identical(attr(x, 'posthoc', exact = TRUE), 'kruskal')) 'Kruskal-Wallis tests of each pair'
            else 'Pairwise contrasts'
    adj  <- if (is.null(pa) || pa == 'none') ' (p-values not adjusted)'
            else paste0(' (p-values adjusted by ', p_adjust_name(pa), ')')
    cat('\n')
    cat(
      print_table_lines(
        pw,
        c(sprintf('A data.frame: %d %s %d', nrow(pw), sym$times, length(pw)), paste0(what, adj)),
        n = n, width = width, digits = digits ),
      sep = '\n' )
  }
  invisible(x)
}


# The header of a printed result: the test's name (and for alpha_lm(),
# what it tested).
alpha_print_label <- function (x) {
  m <- attr(x, 'method', exact = TRUE)
  if (is.null(m)) return (NULL)
  nm <- alpha_method_name(m)
  if (m == 'alpha_cor') {
    cm <- attr(x, 'correlation', exact = TRUE)
    if (identical(cm, 'spearman')) nm <- "Spearman's rank correlation"
    if (identical(cm, 'pearson'))  nm <- "Pearson's correlation"
  }
  if (m == 'alpha_ttest' && isTRUE(attr(x, 'var_equal', exact = TRUE))) nm <- "Student's t-test"
  if (m == 'alpha_lm') {
    mixed <- !is.null(attr(x, 'random', exact = TRUE))
    if (mixed) nm <- 'Linear Mixed Model'
    by <- attr(x, 'by', exact = TRUE)
    if (!is.null(by))
      nm <- paste0(nm, ': ', switch(by,
        terms   = 'sequential F-tests (type I)',
        margin  = 'F-tests of each term (marginal)',
        overall = 'F-test of the model',
        onedf   = 'coefficients',
        by ))
  }
  nm
}
