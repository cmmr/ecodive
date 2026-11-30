# Copyright (c) 2026 ecodive authors
# Licensed under the MIT License: https://opensource.org/license/mit
#
# The draws of permanova_power() and alpha_power() follow scikit-bio 0.7.4's
# subsample_power() (skbio/stats/power.py: subsample_power(),
# _compare_distributions(), _calculate_power()), and alpha_power()'s effect
# sizes follow Evident 0.4.0's stats.py (calculate_pooled_stdev(),
# calculate_cohens_d(), calculate_cohens_f()) and data_handler.py,
# restructured for ecodive. micropower (GPL-2) was used through its
# documentation and outputs only. scikit-bio and Evident are covered by
# these licenses:
#
#   Copyright (c) 2013--, scikit-bio development team.
#   All rights reserved.
#
#   Redistribution and use in source and binary forms, with or without modification,
#   are permitted provided that the following conditions are met:
#
#   * Redistributions of source code must retain the above copyright notice, this
#     list of conditions and the following disclaimer.
#
#   * Redistributions in binary form must reproduce the above copyright notice, this
#     list of conditions and the following disclaimer in the documentation and/or
#     other materials provided with the distribution.
#
#   * Neither the names scikit-bio, skbio, or biocore nor the names of its
#     contributors may be used to endorse or promote products derived from
#     this software without specific prior written permission.
#
#   THIS SOFTWARE IS PROVIDED BY THE COPYRIGHT HOLDERS AND CONTRIBUTORS "AS IS" AND
#   ANY EXPRESS OR IMPLIED WARRANTIES, INCLUDING, BUT NOT LIMITED TO, THE IMPLIED
#   WARRANTIES OF MERCHANTABILITY AND FITNESS FOR A PARTICULAR PURPOSE ARE
#   DISCLAIMED. IN NO EVENT SHALL THE COPYRIGHT HOLDER OR CONTRIBUTORS BE LIABLE FOR
#   ANY DIRECT, INDIRECT, INCIDENTAL, SPECIAL, EXEMPLARY, OR CONSEQUENTIAL DAMAGES
#   (INCLUDING, BUT NOT LIMITED TO, PROCUREMENT OF SUBSTITUTE GOODS OR SERVICES;
#   LOSS OF USE, DATA, OR PROFITS; OR BUSINESS INTERRUPTION) HOWEVER CAUSED AND ON
#   ANY THEORY OF LIABILITY, WHETHER IN CONTRACT, STRICT LIABILITY, OR TORT
#   (INCLUDING NEGLIGENCE OR OTHERWISE) ARISING IN ANY WAY OUT OF THE USE OF THIS
#   SOFTWARE, EVEN IF ADVISED OF THE POSSIBILITY OF SUCH DAMAGE.
#
#   Copyright (c) 2022, Gibs
#   All rights reserved.
#
#   Redistribution and use in source and binary forms, with or without
#   modification, are permitted provided that the following conditions are met:
#
#   1. Redistributions of source code must retain the above copyright notice, this
#      list of conditions and the following disclaimer.
#
#   2. Redistributions in binary form must reproduce the above copyright notice,
#      this list of conditions and the following disclaimer in the documentation
#      and/or other materials provided with the distribution.
#
#   3. Neither the name of the copyright holder nor the names of its
#      contributors may be used to endorse or promote products derived from
#      this software without specific prior written permission.
#
#   THIS SOFTWARE IS PROVIDED BY THE COPYRIGHT HOLDERS AND CONTRIBUTORS "AS IS"
#   AND ANY EXPRESS OR IMPLIED WARRANTIES, INCLUDING, BUT NOT LIMITED TO, THE
#   IMPLIED WARRANTIES OF MERCHANTABILITY AND FITNESS FOR A PARTICULAR PURPOSE ARE
#   DISCLAIMED. IN NO EVENT SHALL THE COPYRIGHT HOLDER OR CONTRIBUTORS BE LIABLE
#   FOR ANY DIRECT, INDIRECT, INCIDENTAL, SPECIAL, EXEMPLARY, OR CONSEQUENTIAL
#   DAMAGES (INCLUDING, BUT NOT LIMITED TO, PROCUREMENT OF SUBSTITUTE GOODS OR
#   SERVICES; LOSS OF USE, DATA, OR PROFITS; OR BUSINESS INTERRUPTION) HOWEVER
#   CAUSED AND ON ANY THEORY OF LIABILITY, WHETHER IN CONTRACT, STRICT LIABILITY,
#   OR TORT (INCLUDING NEGLIGENCE OR OTHERWISE) ARISING IN ANY WAY OUT OF THE USE
#   OF THIS SOFTWARE, EVEN IF ADVISED OF THE POSSIBILITY OF SUCH DAMAGE.



#' Power and Sample Size for PERMANOVA
#'
#' How many subjects per group does a study need for PERMANOVA to detect
#' the differences seen in a pilot study? `permanova_power()` draws studies
#' of each size from a pilot distance matrix with known groups, runs a
#' PERMANOVA on each, and reports the share of them that are significant:
#' the power at that size (Kelly et al. 2015). It does this in parallel C,
#' with [permanova()]'s own kernel.
#'
#' @inheritParams permanova
#' @inheritParams documentation
#'
#' @param groups  The groups of the pilot study: a vector or factor with
#'        one value per sample, or the name of a column of `data`.
#'        Categories (factor, character, or logical).
#'
#' @param sizes  The study sizes to evaluate: the number of subjects drawn
#'        from **each** group. A vector of whole numbers gives the same
#'        number in every group; a matrix with one column per group (named
#'        by the groups' levels, or in their order) gives unequal designs,
#'        one row per study size. Default: 10 evenly spaced whole numbers
#'        from 3 to the size of the smallest group (twice that with
#'        `replace = TRUE`).
#'
#' @param n_draws  The number of studies drawn at each size. Default:
#'        `500`.
#'
#' @param alpha  The significance level: a study is significant when its
#'        PERMANOVA p-value is below `alpha`. Default: `0.05`.
#'
#' @param permutations  The number of permutations of each study's
#'        PERMANOVA. Default: `999`. 199 are usually enough for `alpha =
#'        0.05`, and five times faster.
#'
#' @param replace  How subjects are drawn from each pilot group:
#'
#'   * `FALSE` (the default): without replacement, as scikit-bio's
#'     `subsample_power()`. A size can't exceed its group.
#'   * `TRUE`: with replacement, a bootstrap, as micropower's `bootDM()`.
#'     A subject drawn twice is at distance 0 from its copy, which makes
#'     groups look tighter than they are, so power is overestimated.
#'
#' @param conf_level  The confidence level of the interval around each
#'        power estimate. Default: `0.95`.
#'
#' @param seed  An integer seed for the draws and the permutations.
#'        Default: `0`.
#'
#' @return A data frame of class `c("ecodive_power", "data.frame")`, with
#'   one row per study size:
#'
#'   * `size`: The subjects per group; with unequal sizes, one column
#'     `n_<group>` per group instead.
#'   * `n_total`: The subjects in all.
#'   * `power`: The share of the studies with a p-value below `alpha`.
#'   * `lower`, `upper`: Wilson's interval for the power, at `conf_level`.
#'   * `statistic`, `r_squared`, `omega_squared`: The mean pseudo-\eqn{F},
#'     \eqn{R^2} and \eqn{\omega^2} of the studies.
#'
#'   Attributes: `method` (`"permanova_power"`); `alpha`, `n_draws`,
#'   `permutations`, `replace` and `conf_level`, which qualify the power;
#'   and the pilot's own `statistic` (pseudo-\eqn{F}), `r_squared` and
#'   `omega_squared`.
#'
#' @details
#'
#' **Method**
#'
#' At each size, `n_draws` studies are drawn from the pilot: `sizes`
#' subjects from each group, without replacement (or with it, for
#' `replace = TRUE`). Each study's distances are those of its subjects in
#' `dm`. A one-way PERMANOVA of each study gives a p-value from
#' `permutations` permutations, \eqn{(1 + \#\{F_{perm} \ge F\}) / (1 +
#' permutations)}, exactly as [permanova()] computes it. The power is the
#' share of the studies with \eqn{p < \alpha} (scikit-bio's strict
#' inequality), with Wilson's score interval at `conf_level`.
#'
#'
#' **The pilot's effect size**
#'
#' The attributes give the effect the pilot shows: its pseudo-\eqn{F}, its
#' \eqn{R^2} (the share of the total sum of squares between groups), and
#' Kelly et al.'s \eqn{\omega^2}, which corrects \eqn{R^2} for the
#' between-group variation expected by chance:
#' \deqn{\omega^2 = \frac{SS_A - (a - 1) SS_W / (N - a)}{SS_T + SS_W / (N - a)}}
#' with \eqn{SS_T = \frac{1}{N}\sum_{i<j} d_{ij}^2}, \eqn{SS_W =
#' \sum_g \frac{1}{n_g}\sum_{i<j \in g} d_{ij}^2}, \eqn{SS_A = SS_T -
#' SS_W}, \eqn{a} groups and \eqn{N} subjects. The mean \eqn{\omega^2} of
#' the drawn studies, in the result, is close to the pilot's.
#'
#'
#' **Reading the curve**
#'
#' Power rises with the study size, towards 1 when the groups differ and
#' staying at about `alpha` when they don't. The smallest size whose power
#' reaches the target (often 0.8) is the size to plan for. Power from a pilot
#' is optimistic: the pilot's effect is estimated with error, and a pilot
#' chosen because it looked promising overstates it. Planning for a
#' somewhat larger study than the curve suggests is prudent, all the more
#' when the pilot is small. Sizes larger than the pilot's groups need
#' `replace = TRUE`, whose power is inflated further by the duplicated
#' subjects (IMPACTT investigators 2022).
#'
#'
#' **Speed**
#'
#' The work is about `n_draws * (permutations + 1) * n_total^2 / 2` for
#' each size: 10 sizes of up to 60 subjects, with 500 draws and 999
#' permutations, is about \eqn{10^{10}} steps. Each study's PERMANOVA runs
#' on one thread; studies run in parallel.
#'
#'
#' **Reproducibility**
#'
#' Each study draws its subjects and its permutations from a random number
#' stream of its own, seeded from `seed` and the study's number, so results
#' are identical from run to run and for any number of `cpus`, and
#' `set.seed()` has no effect.
#'
#'
#' **Differences from scikit-bio and micropower**
#'
#' * scikit-bio's `subsample_power()` repeats `num_iter` draws `num_runs`
#'   times and reports the spread over the runs (`confidence_bound()`).
#'   `permanova_power()` makes one run of `n_draws` draws and gives Wilson's
#'   interval for it. The studies' p-values are not kept.
#' * scikit-bio's grid of sizes, `np.arange(min_counts, max_counts,
#'   counts_interval)`, leaves out its upper end; the default `sizes`
#'   includes it.
#' * micropower's `bootPower()` draws with replacement (`replace = TRUE`
#'   here) from simulated distance matrices; simulating distance matrices
#'   without a pilot is not offered (yet).
#' * The random draws differ from both packages', so the power agrees with
#'   theirs only up to Monte Carlo error.
#'
#' @references
#' Kelly, B. J., Gross, R., Bittinger, K., Sherrill-Mix, S., Lewis, J. D.,
#' Collman, R. G., Bushman, F. D., & Li, H. (2015). Power and sample-size
#' estimation for microbiome studies using pairwise distances and
#' PERMANOVA. *Bioinformatics*, 31, 2461-2468.
#' \doi{10.1093/bioinformatics/btv183}
#'
#' IMPACTT investigators (2022). Beta-diversity distance matrices for
#' microbiome sample size and power calculations: how to obtain good
#' estimates. *Computational and Structural Biotechnology Journal*, 20,
#' 2259-2267. \doi{10.1016/j.csbj.2022.04.032}
#'
#' @seealso [permanova()], [alpha_power()], [composition_power()],
#'   [plot.ecodive_power()]
#'
#' @export
#' @examples
#'     # A pilot study: 12 samples in each of two groups, with a modest
#'     # difference in their first five genera.
#'     set.seed(1)
#'     counts <- matrix(rpois(24 * 20, 10), 24, 20)
#'     counts[13:24, 1:5] <- counts[13:24, 1:5] + 4
#'     dm  <- bray(counts)
#'     grp <- rep(c('control', 'treated'), each = 12)
#'
#'     # Power at 3 to 12 subjects per group (few draws, for speed).
#'     pwr <- permanova_power(dm, grp, n_draws = 50, permutations = 199)
#'     pwr
#'     plot(pwr)
#'
#'     # Unequal groups: twice as many treated as control subjects.
#'     sizes <- cbind(control = 3:6, treated = 2 * (3:6))
#'     permanova_power(dm, grp, sizes = sizes, n_draws = 50, permutations = 199)
#'
permanova_power <- function (
    dm, groups, data = NULL, sizes = NULL, n_draws = 500L, alpha = 0.05,
    permutations = 999L, replace = FALSE, conf_level = 0.95, seed = 0L,
    cpus = n_cpus() ) {

  validate_seed()
  validate_cpus()
  n_draws    <- power_n_draws(n_draws)
  alpha      <- power_level(alpha, 'alpha')
  conf_level <- power_level(conf_level, 'conf_level')
  replace    <- power_flag(replace, 'replace')

  if (is.matrix(permutations) || !is.numeric(permutations) || length(permutations) != 1 ||
      !is.finite(permutations) || permutations < 1 || permutations %% 1 != 0 ||
      permutations > 1e8)
    stop('`permutations` must be a whole number from 1 to 1e8.', call. = FALSE)
  permutations <- as.integer(permutations)
  if (1 / (permutations + 1) >= alpha)
    stop(
      'With ', permutations, ' permutations, no p-value can be below `alpha` = ',
      alpha, ': use at least ', ceiling(1 / alpha), ' permutations.', call. = FALSE )

  if (missing(groups)) groups <- NULL
  dv <- dist_vector(dm)
  n  <- dv$n
  if (n < 3)
    stop('`dm` must have at least 3 samples.', call. = FALSE)

  g   <- power_groups(test_group_values(groups, data, n, dv$labels)$groups)
  lev <- levels(g)
  G   <- length(lev)
  ng  <- tabulate(as.integer(g), G)
  codes <- as.integer(g) - 1L

  sz <- power_sizes(sizes, lev, ng, if (replace) 2L * min(ng) else min(ng) - 1L, replace)


  #--------------------------------------------------------
  # The pilot's effect size, from permanova()'s kernel.
  #--------------------------------------------------------
  pil <- perm_ss(dv$dm, n, grp = codes, pm = perm_matrix(0L, n), cpus = cpus)
  ssa <- pil$ss[1, 1]
  sst <- pil$total
  ssw <- sst - ssa
  df1 <- G - 1
  df2 <- n - G
  if (!(sst > 0))
    stop('All distances in `dm` are 0, so there is nothing to test.', call. = FALSE)
  pilot <- list(
    statistic     = if (df2 > 0) (ssa / df1) / (ssw / df2) else NA_real_,
    r_squared     = ssa / sst,
    omega_squared = if (df2 > 0) (ssa - df1 * ssw / df2) / (sst + ssw / df2) else NA_real_ )


  #--------------------------------------------------------
  # The studies.
  #--------------------------------------------------------
  res <- .Call(
    C_permanova_power, dv$dm, codes, sz$sizes,
    as.integer(c(n_draws, permutations, seed, replace, cpus)) )

  out <- power_table(sz, colSums(res$p < alpha, na.rm = TRUE), n_draws, conf_level)
  out$statistic     <- colMeans(res$f,      na.rm = TRUE)
  out$r_squared     <- colMeans(res$r2,     na.rm = TRUE)
  out$omega_squared <- colMeans(res$omega2, na.rm = TRUE)
  out[] <- lapply(out, function (v) { v[is.nan(v)] <- NA; v })

  power_result(
    out, 'permanova_power',
    alpha         = alpha,
    n_draws       = n_draws,
    permutations  = permutations,
    replace       = replace,
    conf_level    = conf_level,
    statistic     = pilot$statistic,
    r_squared     = pilot$r_squared,
    omega_squared = pilot$omega_squared,
    title         = title_of('PERMANOVA Power', dv$title) )
}



#' Power and Sample Size for Tests of Alpha Diversity
#'
#' How many samples per group does a study need to detect a difference in
#' alpha diversity? `alpha_power()` answers for the tests of
#' [alpha_test()]: in closed form for the t-test and one-way ANOVA, from the
#' effect size of a pilot study (as Evident does) or one you give; and by
#' resampling the pilot's values for any of the tests, rank tests included
#' (as scikit-bio's `subsample_power()` does).
#'
#' @inheritParams alpha_wilcoxon
#' @inheritParams permanova_power
#'
#' @param x  The pilot study's alpha diversity values: a numeric vector,
#'        or a matrix or data frame with one column per metric, as
#'        [alpha_test()] takes. Or `NULL` to plan from an `effect_size`
#'        alone (the analytic route only).
#'
#' @param groups  The pilot's groups: a vector with one value per sample,
#'        or the name of a column of `data`. Without `x`: the number of
#'        groups (default 2).
#'
#' @param data  Sample metadata, holding the column named in `groups`.
#'        Default: `NULL`.
#'
#' @param test  The test to plan for: an id or alias of [alpha_test()]'s
#'        tests (see [list_alpha_tests()]). Supported: `"alpha_ttest"`,
#'        `"alpha_wilcoxon"` (two groups), `"alpha_kruskal"` and a one-way
#'        `"alpha_lm"` (any number of groups). Default (`NULL`): as Evident,
#'        the t-test for two groups and the one-way ANOVA (`"alpha_lm"`) for
#'        more.
#'
#' @param effect_size  For the analytic route: Cohen's \eqn{d} (two groups)
#'        or \eqn{f} (one-way ANOVA). Default: estimated from `x` (see
#'        **Effect sizes**).
#'
#' @param sizes  The study sizes to evaluate: the number of samples in
#'        **each** group. A vector gives the same number in every group; a
#'        matrix with one column per group gives unequal designs, one row
#'        per study size. Default: 10 evenly spaced whole numbers, from 3 to
#'        the smallest group's size when resampling, and from 2 to the size
#'        that reaches a power of 0.95 (or `power`) in closed form.
#'
#' @param power  A target power, such as `0.8`: also solve for the smallest
#'        number of samples per group (equal groups) whose power reaches
#'        it. Analytic route only. Default: `NULL`.
#'
#' @param analytic  `NULL` (the default): in closed form when the test has
#'        one (the t-test and one-way ANOVA), else by resampling. `TRUE`: in
#'        closed form, or an error. `FALSE`: by resampling.
#'
#' @param n_draws  When resampling: the number of studies drawn at each
#'        size. Default: `1000`.
#'
#' @param alpha  The significance level. Default: `0.05`.
#'
#' @param seed  When resampling: an integer seed for the draws. Default:
#'        `0`.
#'
#' @return A data frame of class `c("ecodive_power", "data.frame")`, with
#'   one row per study size (and metric, when `x` has several: a leading
#'   `metric` column): `size` (or one `n_<group>` column per group, for
#'   unequal sizes), `n_total`, `power`, and Wilson's interval `lower`,
#'   `upper` (`NA` in closed form).
#'
#'   Attributes: `method` (`"alpha_power"`), `test`, `analytic`, `alpha`,
#'   `n_draws` (`NA` in closed form), `conf_level`; the effect size,
#'   `effect_size` (one per metric) and `effect_type` (`"cohen_d"` or
#'   `"cohen_f"`); and with `power`, `power_target` and `size_required` (one
#'   per metric).
#'
#' @details
#'
#' **Effect sizes**
#'
#' As in Evident, from the pilot's values: for two groups, Cohen's
#' \eqn{d = |\bar{x}_1 - \bar{x}_2| / s_p}; for more, Cohen's \eqn{f =
#' \sqrt{\sum_g (n_g / N)(\bar{x}_g - \bar{x})^2} / s_p}; with the pooled
#' standard deviation \eqn{s_p^2 = \sum_g (n_g - 1) s_g^2 / (N - k)}.
#' Conventionally, \eqn{d} = 0.2, 0.5, 0.8 and \eqn{f} = 0.1, 0.25, 0.4 are
#' small, medium and large effects (Cohen 1988).
#'
#'
#' **Closed form**
#'
#' * Two groups (`alpha_ttest`): the power of Student's two-sided t-test,
#'   with both tails, \eqn{df = n_1 + n_2 - 2} and noncentrality \eqn{d
#'   \sqrt{n_1 n_2 / (n_1 + n_2)}}: `power.t.test(strict = TRUE)` and
#'   statsmodels' `TTestIndPower`. `alpha_ttest()` itself defaults to
#'   Welch's test, which has no exact power formula; with equal group
#'   sizes the two hardly differ.
#' * More groups (`alpha_lm`): the one-way ANOVA's F test, with \eqn{k - 1}
#'   and \eqn{N - k} degrees of freedom and noncentrality \eqn{f^2 N}:
#'   `power.anova.test()` and statsmodels' `FTestAnovaPower`.
#' * With `power`, the per-group size is solved for (with `uniroot()`),
#'   rounded up, and checked: `size_required` is the smallest whole number
#'   whose power reaches `power`.
#'
#'
#' **Resampling**
#'
#' At each size, `n_draws` studies are drawn from the pilot's values,
#' `sizes` from each group without replacement (scikit-bio's "ind" mode),
#' and each is tested as [alpha_test()] would: Welch's t-test, the Wilcoxon
#' rank-sum test (exact p-values for small groups), Kruskal-Wallis, or the
#' linear model's F test. Each draw is tested by the same C code as those
#' functions, all draws of a size at once. The power is the share of draws
#' with \eqn{p < \alpha}, with Wilson's interval. The draws come from
#' `seed`, one random number stream per study, so results are identical for
#' any `cpus`.
#'
#'
#' **Reading the curve**
#'
#' Power rises with the number of samples. Power from a pilot is
#' optimistic: the pilot's effect is estimated with error, more so when
#' the pilot is small. Resampling can't go beyond the pilot's group sizes;
#' the closed form can, under its assumptions (normal values, equal
#' variances).
#'
#'
#' **Differences from Evident and scikit-bio**
#'
#' * Evident solves for the total number of observations; `alpha_power()`
#'   solves for the number per group (equal groups) and reports both. For
#'   two groups Evident's total is `2 * ceiling(n)`, as here; for more
#'   groups it is not rounded.
#' * Evident tabulates power over `alpha` and the total; `alpha_power()`
#'   gives a power curve over the sizes, and solves only for the size.
#' * scikit-bio repeats its draws `num_runs` times; `alpha_power()` makes
#'   one run of `n_draws` draws, with Wilson's interval. Its grid of sizes
#'   leaves out its upper end; the default `sizes` includes it.
#'
#' @references
#' Cohen, J. (1988). *Statistical Power Analysis for the Behavioral
#' Sciences* (2nd ed.). Lawrence Erlbaum.
#'
#' Rahman, G., McDonald, D., Gonzalez, A., Vázquez-Baeza, Y., Jiang, L.,
#' et al. (2023). Determination of effect sizes for power analysis for
#' microbiome studies using large microbiome databases. *Genes*, 14, 1239.
#' \doi{10.3390/genes14061239}
#'
#' @seealso [alpha_test()], [permanova_power()], [plot.ecodive_power()]
#'
#' @export
#' @examples
#'     # A pilot study: Shannon diversity of 20 samples in two diets.
#'     set.seed(1)
#'     meta <- data.frame(diet = rep(c('A', 'B'), each = 10))
#'     shannon <- c(rnorm(10, 3.0, 0.4), rnorm(10, 3.4, 0.4))
#'
#'     # Power of the t-test from the pilot's effect size, and the samples
#'     # per group for 80% power.
#'     pwr <- alpha_power(shannon, 'diet', meta, power = 0.8)
#'     pwr
#'     attr(pwr, 'size_required')
#'     plot(pwr)
#'
#'     # The Wilcoxon test, by resampling the pilot.
#'     alpha_power(shannon, 'diet', meta, test = 'wilcoxon', n_draws = 200)
#'
#'     # Planning with no pilot: a medium effect (d = 0.5).
#'     alpha_power(effect_size = 0.5, power = 0.8)
#'
#'     # Three groups, one-way ANOVA, f = 0.25.
#'     alpha_power(effect_size = 0.25, groups = 3, sizes = c(10, 20, 40, 60))
#'
alpha_power <- function (
    x = NULL, groups = NULL, data = NULL, test = NULL, effect_size = NULL,
    sizes = NULL, power = NULL, alpha = 0.05, analytic = NULL,
    n_draws = 1000L, conf_level = 0.95, seed = 0L, cpus = n_cpus() ) {

  validate_seed()
  validate_cpus()
  alpha      <- power_level(alpha, 'alpha')
  conf_level <- power_level(conf_level, 'conf_level')
  if (!is.null(analytic)) analytic <- power_flag(analytic, 'analytic')
  if (!is.null(power)) power <- power_level(power, 'power')
  if (!is.null(effect_size) &&
      (!is.numeric(effect_size) || length(effect_size) != 1 || !is.finite(effect_size) || effect_size < 0))
    stop('`effect_size` must be a single number of at least 0.', call. = FALSE)


  #--------------------------------------------------------
  # The pilot's values and groups, or the number of groups.
  #--------------------------------------------------------
  if (is.null(x)) {
    if (is.null(effect_size))
      stop('Give the pilot\'s values `x`, or an `effect_size`.', call. = FALSE)
    G <- if (is.matrix(sizes)) ncol(sizes) else if (is.null(groups)) 2L else groups
    if (!is.numeric(G) || length(G) != 1 || !is.finite(G) || G < 2 || G %% 1 != 0)
      stop('Without `x`, `groups` must be the number of groups: a whole number of at least 2.', call. = FALSE)
    G   <- as.integer(G)
    lev <- if (is.matrix(sizes) && !is.null(colnames(sizes))) colnames(sizes) else as.character(seq_len(G))
    X   <- NULL
    metrics <- NULL
  }
  else {
    env <- environment()
    inp <- alpha_group_input(env, alpha_label(substitute(x)))
    X   <- inp$X
    g   <- inp$groups
    lev <- levels(g)
    G   <- length(lev)
    metrics <- inp$metrics
  }

  id <- if (is.null(test)) {
    if (G == 2L) 'alpha_ttest' else 'alpha_lm'
  } else match_alpha_test(test)$id
  if (!id %in% c('alpha_ttest', 'alpha_wilcoxon', 'alpha_kruskal', 'alpha_lm'))
    stop(
      'alpha_power() supports the tests alpha_ttest, alpha_wilcoxon, ',
      'alpha_kruskal and alpha_lm (one-way), not ', id, '.', call. = FALSE )
  two <- id %in% c('alpha_ttest', 'alpha_wilcoxon')
  if (two && G > 2L)
    stop(
      '`test = "', id, '"` compares two groups, but there are ', G, ': plan ',
      'for alpha_lm (one-way ANOVA) or alpha_kruskal instead.', call. = FALSE )

  has_form <- id %in% c('alpha_ttest', 'alpha_lm')
  if (is.null(analytic)) analytic <- has_form
  if (analytic && !has_form)
    stop(
      '`', id, '` has no closed-form power: use `analytic = FALSE` (or NULL) ',
      'to resample the pilot\'s values.', call. = FALSE )
  if (!analytic) {
    if (is.null(X))
      stop(
        'Resampling (`analytic = FALSE`) needs the pilot\'s values `x`; an ',
        '`effect_size` alone needs the closed form.', call. = FALSE )
    if (!is.null(power))
      stop('`power` (solving for the size) needs the closed form (`analytic = TRUE`).', call. = FALSE)
    if (!is.null(effect_size))
      stop('`effect_size` is for the closed form: resampling uses the pilot\'s values.', call. = FALSE)
  }
  type <- if (two) 'cohen_d' else 'cohen_f'


  #--------------------------------------------------------
  # Effect sizes, per metric.
  #--------------------------------------------------------
  if (is.null(X)) {
    es <- effect_size
  }
  else {
    es <- vapply(seq_len(ncol(X)), function (j) {
      ok <- is.finite(X[, j])
      power_effect(X[ok, j], g[ok], type)
    }, numeric(1))
    names(es) <- metrics
    if (!is.null(effect_size)) es[] <- effect_size
  }


  #--------------------------------------------------------
  # Closed form.
  #--------------------------------------------------------
  req <- NULL
  if (analytic) {

    if (!is.null(power)) {
      req <- vapply(es, function (e) power_solve(e, G, alpha, power, type), numeric(1))
      if (!is.null(names(es))) names(req) <- names(es)
    }

    if (is.null(sizes)) {
      top <- if (!is.null(req)) max(req[is.finite(req)], 3)
             else max(vapply(es, function (e) power_solve(e, G, alpha, 0.95, type), numeric(1)), 3)
      if (!is.finite(top)) top <- 100
      sizes <- unique(round(seq(2, top, length.out = 10)))
    }
    sz <- power_sizes(sizes, lev, NULL, NULL, TRUE)

    parts <- lapply(seq_along(es), function (j) {
      pw <- power_analytic(es[[j]], sz$sizes, alpha, type)
      out <- power_table(sz, pw, NA, conf_level)
      if (!is.null(metrics) && length(metrics) > 1)
        out <- cbind(data.frame(metric = metrics[[j]], stringsAsFactors = FALSE), out)
      out
    })
    n_draws <- NA_integer_
  }


  #--------------------------------------------------------
  # Resampling.
  #--------------------------------------------------------
  else {

    n_draws <- power_n_draws(n_draws)
    parts <- lapply(seq_len(ncol(X)), function (j) {
      ok <- is.finite(X[, j])
      v  <- X[ok, j]
      gj <- g[ok]
      ng <- tabulate(as.integer(gj), G)
      if (any(ng == 0))
        stop('Group "', lev[ng == 0][[1]], '" has no values for metric ', metrics[[j]], '.', call. = FALSE)
      sz <- power_sizes(sizes, lev, ng, min(ng) - 1L, FALSE)
      hits <- vapply(seq_len(nrow(sz$sizes)), function (s) {
        p <- alpha_power_draws(v, gj, sz$sizes[s, ], s - 1L, n_draws, id, seed, cpus)
        sum(p < alpha, na.rm = TRUE)
      }, numeric(1))
      out <- power_table(sz, hits, n_draws, conf_level)
      if (length(metrics) > 1)
        out <- cbind(data.frame(metric = metrics[[j]], stringsAsFactors = FALSE), out)
      out
    })
  }

  out <- do.call(rbind, parts)
  rownames(out) <- NULL

  name <- if (analytic && id == 'alpha_ttest') "Student's t-test"
          else if (analytic && id == 'alpha_lm') 'One-Way ANOVA'
          else alpha_method_name(id)

  power_result(
    out, 'alpha_power',
    test          = id,
    analytic      = analytic,
    alpha         = alpha,
    n_draws       = n_draws,
    conf_level    = conf_level,
    effect_size   = es,
    effect_type   = type,
    power_target  = power,
    size_required = req,
    title         = paste('Power of', name) )
}



#------------------------------------------------------------------------------
# alpha_power(): the p-values of n_draws studies of one size, drawn from
# values v in groups g (a factor), tested all at once by the kernels behind
# alpha_test(), each draw as a feature.
#------------------------------------------------------------------------------
alpha_power_draws <- function (v, g, size, s, n_draws, id, seed, cpus) {

  G   <- nlevels(g)
  idx <- .Call(
    C_power_draws, as.integer(g) - 1L, as.integer(size),
    as.integer(c(s, n_draws, seed, 0L)) )
  V     <- matrix(v[idx], nrow = nrow(idx))
  codes <- rep(seq_len(G), size)

  switch(
    id,
    alpha_wilcoxon = da_wilcox_p(.Call(C_da_tests, V, 1L, 0L, 0, codes, 1L, cpus))$p,
    alpha_ttest    = da_ttest_values(.Call(C_da_tests, V, 1L, 0L, 0, codes, 2L, cpus), FALSE, 0.95)$p,
    alpha_kruskal  = kw_stat(.Call(C_alpha_ranks, V, codes, G, cpus))$p,
    alpha_lm       = {
      dX  <- stats::model.matrix(~ f, data.frame(f = factor(codes, levels = seq_len(G))))
      attributes(dX) <- list(dim = dim(dX))
      fit <- .Call(C_alpha_lm, dX, V, 1e-7, cpus)
      dfres <- as.double(fit$n - fit$rank)
      dfres[!(dfres > 0)] <- NaN
      eff <- fit$effects[, -1L, drop = FALSE]
      df  <- rowSums(!is.na(eff))
      ss  <- rowSums(eff^2, na.rm = TRUE)
      ss[df == 0] <- NaN
      stats::pf((ss / df) / (fit$rss / dfres), df, dfres, lower.tail = FALSE)
    } )
}



#------------------------------------------------------------------------------
# Shared by the power functions.
#------------------------------------------------------------------------------

# A probability strictly between 0 and 1.
power_level <- function (v, arg) {
  if (!is.numeric(v) || length(v) != 1 || !is.finite(v) || v <= 0 || v >= 1)
    stop('`', arg, '` must be a single number between 0 and 1.', call. = FALSE)
  as.double(v)
}

power_flag <- function (v, arg) {
  if (!is.logical(v) || length(v) != 1 || is.na(v))
    stop('`', arg, '` must be TRUE or FALSE.', call. = FALSE)
  v
}

power_n_draws <- function (v) {
  if (!is.numeric(v) || length(v) != 1 || !is.finite(v) || v < 1 || v %% 1 != 0 || v > 1e7)
    stop('`n_draws` must be a whole number from 1 to 1e7.', call. = FALSE)
  as.integer(v)
}


# The pilot's groups as a factor of at least two groups.
power_groups <- function (g) {
  if (!(is.factor(g) || is.character(g) || is.logical(g)))
    stop('`groups` must be categorical: a factor, character, or logical vector.', call. = FALSE)
  g <- droplevels(factor(g, exclude = NULL))
  if (nlevels(g) < 2L)
    stop('`groups` must have at least two different values.', call. = FALSE)
  g
}


# Checks `sizes`, or makes the default grid: 10 evenly spaced whole numbers
# from 3 (or fewer) to `top`. `ng`: each group's size, to check against when
# `replace` is FALSE (NULL: no limit); `need_df`: each study must have more
# samples than groups. Returns list(sizes (an integer matrix,
# one column per group), equal, lev).
power_sizes <- function (sizes, lev, ng, top, replace, need_df = TRUE) {

  G <- length(lev)

  if (is.null(sizes)) {
    if (top < 2) {
      small <- lev[which.min(ng)]
      stop('Group "', small, '" has only ', min(ng), ' sample: give `sizes`, or `replace = TRUE`.', call. = FALSE)
    }
    sizes <- unique(round(seq(min(3, top), top, length.out = 10)))
  }

  if (!is.numeric(sizes) || length(sizes) == 0 || anyNA(sizes) || any(!is.finite(sizes)) ||
      any(sizes < 1) || any(sizes %% 1 != 0) || any(sizes > 1e6))
    stop('`sizes` must be whole numbers of at least 1.', call. = FALSE)

  if (is.matrix(sizes)) {
    if (ncol(sizes) != G)
      stop('A `sizes` matrix must have one column per group (', G, ').', call. = FALSE)
    if (!is.null(colnames(sizes))) {
      i <- match(lev, colnames(sizes))
      if (anyNA(i))
        stop('The columns of `sizes` must be named by the groups: ', name_list(lev), '.', call. = FALSE)
      sizes <- sizes[, i, drop = FALSE]
    }
    m     <- matrix(as.integer(sizes), nrow(sizes), G)
    equal <- FALSE
  }
  else {
    m     <- matrix(as.integer(sizes), length(sizes), G)
    equal <- TRUE
  }

  if (need_df && any(rowSums(m) <= G))
    stop('Each study needs more samples in all than groups (', G, '), to leave residual degrees of freedom.', call. = FALSE)

  if (!replace && !is.null(ng)) {
    over <- which(apply(m, 2L, max) > ng)
    if (length(over))
      stop(
        'Group "', lev[[over[[1]]]], '" has ', ng[[over[[1]]]], ' samples, ',
        'fewer than the ', max(m[, over[[1]]]), ' in `sizes`: draw with ',
        '`replace = TRUE`, or give smaller `sizes`.', call. = FALSE )
  }

  colnames(m) <- lev
  list(sizes = m, equal = equal, lev = lev)
}


# The size columns of a power table, then power (hits / n_draws, or `hits`
# itself when n_draws is NA: closed form) with Wilson's interval.
power_table <- function (sz, hits, n_draws, conf_level) {

  m   <- sz$sizes
  out <- if (sz$equal) data.frame(size = m[, 1L])
         else stats::setNames(as.data.frame(m), paste0('n_', sz$lev))
  out$n_total <- as.integer(rowSums(m))

  if (is.na(n_draws)) {
    out$power <- as.double(hits)
    out$lower <- NA_real_
    out$upper <- NA_real_
  }
  else {
    ci <- power_wilson(hits, n_draws, conf_level)
    out$power <- hits / n_draws
    out$lower <- ci$lower
    out$upper <- ci$upper
  }
  out
}


# Wilson's score interval for x successes in n, as prop.test(correct =
# FALSE).
power_wilson <- function (x, n, conf_level) {
  z  <- stats::qnorm(1 - (1 - conf_level) / 2)
  p  <- x / n
  z2 <- z * z
  ce <- (p + z2 / (2 * n)) / (1 + z2 / n)
  hw <- z * sqrt(p * (1 - p) / n + z2 / (4 * n * n)) / (1 + z2 / n)
  list(lower = pmax(0, ce - hw), upper = pmin(1, ce + hw))
}


# Evident's effect sizes: Cohen's d (two groups) or f, with the pooled
# standard deviation.
power_effect <- function (v, g, type) {
  g  <- droplevels(g)
  ng <- tabulate(as.integer(g), nlevels(g))
  if (nlevels(g) < 2L || sum(ng) <= nlevels(g)) return (NA_real_)
  mu <- vapply(split(v, g), mean, numeric(1))
  s2 <- vapply(split(v, g), function (u) if (length(u) > 1) stats::var(u) else 0, numeric(1))
  sp <- sqrt(sum(s2 * (ng - 1)) / (sum(ng) - length(ng)))
  if (type == 'cohen_d')
    return (abs(mu[[1]] - mu[[2]]) / sp)
  sqrt(sum(ng / sum(ng) * (mu - mean(v))^2)) / sp
}


# Closed-form power at each row of `sizes` (one column per group).
power_analytic <- function (es, sizes, alpha, type) {
  n  <- sizes
  N  <- rowSums(n)
  if (type == 'cohen_d') {
    df  <- N - 2
    ncp <- es * sqrt(n[, 1] * n[, 2] / (n[, 1] + n[, 2]))
    qu  <- stats::qt(alpha / 2, df, lower.tail = FALSE)
    stats::pt(qu, df, ncp = ncp, lower.tail = FALSE) +
      stats::pt(-qu, df, ncp = ncp, lower.tail = TRUE)
  }
  else {
    k  <- ncol(n)
    q  <- stats::qf(alpha, k - 1, N - k, lower.tail = FALSE)
    stats::pf(q, k - 1, N - k, ncp = es^2 * N, lower.tail = FALSE)
  }
}


# The continuous per-group size at which the closed form reaches `target`,
# with G equal groups (uniroot(), as statsmodels' solve_power()).
power_root <- function (es, G, alpha, target, type, hi = 1e7) {
  f <- function (n) power_analytic(es, matrix(n, 1, G), alpha, type) - target
  lo <- 1 + 1 / G + 1e-8          # N - G > 0
  if (!(es > 0) || f(hi) < 0) return (Inf)
  if (f(lo) >= 0) return (lo)
  stats::uniroot(f, c(lo, hi), tol = 1e-10)$root
}


# The smallest whole per-group size whose power reaches `target`.
power_solve <- function (es, G, alpha, target, type) {
  if (!is.finite(es)) return (NA_real_)
  r <- power_root(es, G, alpha, target, type)
  if (!is.finite(r)) return (Inf)
  pw <- function (n) power_analytic(es, matrix(n, 1, G), alpha, type)
  n  <- max(2, ceiling(r))
  while (n > 2 && pw(n - 1) >= target) n <- n - 1
  while (pw(n) < target) n <- n + 1
  n
}


# The result: a data frame of class ecodive_power, with its attributes.
power_result <- function (out, method, ..., title) {
  attrs <- list(...)
  attr(out, 'method') <- method
  for (nm in names(attrs)) attr(out, nm) <- attrs[[nm]]
  class(out) <- c('ecodive_power', 'data.frame')
  set_display(out, title = title)
}


# print()'s header: the title, then the level and the pilot's effect size.
power_label <- function (x) {
  title <- display_title(x)
  if (is.null(title)) title <- 'Power'
  alpha <- attr(x, 'alpha', exact = TRUE)
  bits  <- if (is.numeric(alpha)) paste0('alpha = ', plot_num(alpha)) else NULL
  bits  <- c(bits, power_effect_label(x))
  if (length(bits)) paste0(title, ' (', paste(bits, collapse = '; '), ')') else title
}


# "pilot omega^2 = 0.08", "d = 0.45" (one metric), or NULL.
power_effect_label <- function (x) {
  w2 <- attr(x, 'omega_squared', exact = TRUE)
  if (is.numeric(w2) && length(w2) == 1)
    return (paste0('pilot omega^2 = ', plot_num(w2)))
  es <- attr(x, 'effect_size', exact = TRUE)
  ty <- attr(x, 'effect_type', exact = TRUE)
  if (is.numeric(es) && length(es) == 1 && is.character(ty))
    return (paste0(if (ty == 'cohen_d') 'd' else 'f', ' = ', plot_num(es)))
  x2 <- attr(x, 'phi', exact = TRUE)
  if (is.numeric(x2) && length(x2) == 1)
    return (paste0('pilot modified Cramer\'s phi = ', plot_num(x2)))
  NULL
}


#' @export
print.ecodive_power <- function (x, n = NULL, width = NULL, digits = 3L, ...) {
  print_table_result(x, n = n, width = width, digits = digits, ...)
}



#' Plot a Power Curve
#'
#' Draws the power of [permanova_power()], [alpha_power()] or
#' [composition_power()] against the number of samples per group: one line
#' per metric, with the confidence band of simulated power, a dashed line
#' at `alpha` (the power when there is no effect), and, when a target
#' `power` was given, a line at it with the required size marked.
#'
#' @param x  An `ecodive_power` result.
#' @param legend  Where to put the legend of metrics: a keyword of
#'        [graphics::legend()], or `NULL` for none. Default:
#'        `"bottomright"`.
#' @param col  Colours of the lines, one per metric. Default: the "Dark 3"
#'        palette.
#' @param ...  Passed to [graphics::plot.default()], such as `main`,
#'        `xlab` or `ylim`.
#'
#' @return `x`, invisibly.
#'
#' @seealso [permanova_power()], [alpha_power()], [composition_power()]
#'
#' @export
#' @examples
#'     pwr <- alpha_power(effect_size = 0.5, power = 0.8)
#'     plot(pwr)
#'
plot.ecodive_power <- function (x, legend = 'bottomright', col = NULL, ...) {

  pos <- plot_legend_pos(legend)
  if (nrow(x) == 0)
    stop('`x` has no rows: there is nothing to draw.', call. = FALSE)

  df    <- as.data.frame(unclass(x), stringsAsFactors = FALSE)
  args  <- list(...)
  xs    <- if ('size' %in% names(df)) df$size else df$n_total
  xlab  <- if ('size' %in% names(df)) 'Samples per group' else 'Samples in all'
  met   <- if ('metric' %in% names(df)) factor(df$metric, levels = unique(df$metric)) else factor(rep('all', nrow(df)))
  lev   <- levels(met)
  k     <- length(lev)
  cols  <- if (is.null(col)) plot_palette(k) else rep_len(col, k)
  alpha <- attr(x, 'alpha', exact = TRUE)
  tgt   <- attr(x, 'power_target', exact = TRUE)
  req   <- attr(x, 'size_required', exact = TRUE)

  w2  <- attr(x, 'omega_squared', exact = TRUE)
  sub <- if (is.numeric(w2) && length(w2) == 1)
    bquote('pilot' ~ omega^2 == .(plot_num(w2)))
  else power_effect_label(x)
  if (is.null(sub) && !is.null(attr(x, 'effect_size', exact = TRUE)) && k > 1)
    sub <- paste0(
      if (identical(attr(x, 'effect_type', exact = TRUE), 'cohen_d')) 'd' else 'f', ': ',
      paste0(lev, ' ', vapply(attr(x, 'effect_size', exact = TRUE), plot_num, ''), collapse = ', ') )

  plot_do(
    graphics::plot.default, c(list(NA, NA), args),
    list(
      type = 'n', xlim = range(xs), ylim = c(0, 1),
      main = plot_title(x, 'Power'), sub = sub,
      xlab = xlab, ylab = 'Power' ))

  if (is.numeric(alpha)) graphics::abline(h = alpha, lty = 2, col = PLOT_MUTED)
  if (is.numeric(tgt))   graphics::abline(h = tgt, lty = 3, col = PLOT_MUTED)

  lwd <- plot_arg(args, 'lwd', 2)
  for (i in seq_len(k)) {
    j <- which(met == lev[[i]])
    j <- j[order(xs[j])]
    if (length(j) > 1 && any(is.finite(df$lower[j])))
      graphics::polygon(
        c(xs[j], rev(xs[j])), c(df$lower[j], rev(df$upper[j])),
        col = grDevices::adjustcolor(cols[[i]], alpha.f = 0.2), border = NA )
    graphics::lines(xs[j], df$power[j], col = cols[[i]], lwd = lwd)
    graphics::points(xs[j], df$power[j], col = cols[[i]], pch = 19)
    if (is.numeric(tgt) && length(req) >= i && is.finite(req[[i]]) && 'size' %in% names(df)) {
      graphics::abline(v = req[[i]], lty = 3, col = cols[[i]])
      graphics::points(req[[i]], tgt, pch = 4, cex = 1.5, col = cols[[i]], lwd = 2)
    }
  }
  if (k > 1) plot_legend(pos, lev, cols, 19, lty = 1)

  invisible(x)
}
