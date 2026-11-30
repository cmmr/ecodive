# composition_power(): a port of the Monte Carlo power of HMP 2.0.1's
# generalized Wald-type test of mean compositions (MC.Xmcupo.statistics(),
# Xmcupo.statistics.Hnull.Ha(), Xmcupo.statistics(), Xmcupo.sevsample(),
# Xmcupo.effectsize(), weirMoM(), DM.MoM()), modified for ecodive: the
# simulation runs in C (src/composition_power.c) on PCG, and the parameters
# and results are checked and returned as ecodive's other power functions
# do. HMP is covered by this license:
#
#   Copyright 2019 Patricio S. La Rosa, Elena Deych, Sharina Carter,
#   Berkley Shands, Dake Yang, William D. Shannon
#
#   Licensed under the Apache License, Version 2.0 (the "License");
#   you may not use this file except in compliance with the License.
#   You may obtain a copy of the License at
#
#       http://www.apache.org/licenses/LICENSE-2.0
#
#   Unless required by applicable law or agreed to in writing, software
#   distributed under the License is distributed on an "AS IS" BASIS,
#   WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or
#   implied. See the License for the specific language governing
#   permissions and limitations under the License.
#
# Changes Copyright 2026 ecodive authors, under the same license.



#' Power and Sample Size for Comparing Mean Compositions
#'
#' How many samples per group does a study need to show that groups differ
#' in their mean taxa composition? `composition_power()` simulates studies
#' of read counts from a Dirichlet-multinomial distribution for each group,
#' with the mean proportions and overdispersion of a pilot study (or ones
#' you give), tests each with the generalized Wald-type statistic of La Rosa
#' et al. (2012), and reports the share that reject: the power. It ports the
#' power calculation of the HMP package (`MC.Xmcupo.statistics()`), in
#' parallel C.
#'
#' @inheritParams permanova_power
#' @inheritParams documentation
#'
#' @param counts  The pilot study's counts: a matrix of samples (rows) by
#'        taxa, or a sparse matrix, phyloseq or rbiom object, as [dirmult_ttest()]
#'        takes (see `margin`). Or
#'        `NULL`, with `pi` and `theta`.
#'
#' @param groups  The pilot's groups: a vector with one value per sample,
#'        or the name of a column of `data`.
#'
#' @param data  Sample metadata, holding the column named in `groups`.
#'        Default: `NULL`.
#'
#' @param pi  Instead of `counts`: each group's mean proportions, a matrix
#'        with one row per group (row names are the groups' names) and one
#'        column per taxon. Each row is scaled to sum to 1.
#'
#' @param theta  With `pi`: each group's overdispersion, between 0 (a
#'        multinomial: no more variation between samples than sampling
#'        gives) and 1. One value for all groups, or one per group.
#'
#' @param depths  The number of reads of each simulated sample. One
#'        number, or a vector that each group's samples cycle through, or a
#'        list with such a vector per group. Default, with `counts`: each
#'        group's pilot depths, in turn.
#'
#' @param sizes  The study sizes to evaluate: the number of samples in
#'        **each** group (a vector), or a matrix with one column per group
#'        for unequal designs. Default, with `counts`: 10 evenly spaced
#'        whole numbers from 2 to twice the largest pilot group. Required
#'        with `pi`.
#'
#' @param n_draws  The number of studies simulated at each size. Default:
#'        `1000` (HMP suggests at least 1,000).
#'
#' @param df  The degrees of freedom of the \eqn{\chi^2} critical value:
#'
#'   * `'hmp'` (the default): \eqn{K(J - 1)}, for \eqn{K} groups and
#'     \eqn{J} taxa, as HMP's `MC.Xmcupo.statistics()` uses. Conservative:
#'     its power is lower.
#'   * `'test'`: \eqn{(K - 1)(J - 1)}, the test's own (HMP's
#'     `Xmcupo.sevsample()`).
#'
#' @param alpha  The significance level of each simulated study's test.
#'        Default: `0.05`.
#'
#' @param seed  An integer seed for the simulation. Default: `0`.
#'
#' @param margin  When `counts` is a matrix: `1` if samples are rows
#'        (the default), `2` if samples are columns.
#'
#' @return A data frame of class `c("ecodive_power", "data.frame")`, with
#'   one row per study size: `size` (or one `n_<group>` column per group,
#'   for unequal sizes), `n_total`, `power` (the share of studies whose
#'   statistic exceeds the critical value), and Wilson's interval `lower`,
#'   `upper`.
#'
#'   Attributes: `method` (`"composition_power"`); `alpha`, `n_draws`, `df`
#'   (the degrees of freedom used) and `conf_level`; the parameters
#'   simulated, `pi` (groups by taxa) and `theta`; and with `counts`, the
#'   pilot's own `statistic` (its \eqn{X_{mcupo}}) and `phi` (HMP's modified
#'   Cramér's \eqn{\phi}, the pilot's effect size, from 0 to 1).
#'
#' @details
#'
#' **Method**
#'
#' Each group's mean proportions \eqn{\pi_g} are its pooled proportions in
#' the pilot (the sum of each taxon's reads over all reads), and its
#' overdispersion \eqn{\theta_g} is Weir & Hill's moment estimate, as HMP's
#' `DM.MoM()`. Taxa with no reads in the pilot are left out.
#'
#' Each simulated sample draws its composition from a Dirichlet distribution
#' with shape \eqn{\pi_g (1 - \theta_g) / \theta_g}, then its reads from a
#' multinomial. For each study, \eqn{\pi_g} and \eqn{\theta_g} are estimated
#' again (taxa with no reads in a group get a share \eqn{1 / (2(N_g + 1))},
#' taken evenly from the others, for \eqn{N_g} the group's reads), and
#' \deqn{X_{mcupo} = \sum_g \sum_j \frac{(\hat\pi_{gj} - \hat\pi_{0j})^2}{\hat\pi_{0j}\, x_g}}
#' with \eqn{x_g = (\hat\theta_g (\sum_i N_i^2 - \sum_i N_i) + \sum_i N_i) /
#' (\sum_i N_i)^2} over the group's samples and \eqn{\hat\pi_0} the
#' \eqn{1/x_g}-weighted mean of the \eqn{\hat\pi_g}. The power is the share
#' of studies with \eqn{X_{mcupo}} above the \eqn{1 - \alpha} quantile of
#' \eqn{\chi^2_{df}}, with Wilson's interval at `conf_level`.
#'
#'
#' **Reading the result**
#'
#' A pilot whose groups differ little has a small `phi`, and needs many
#' samples. Power from a pilot is optimistic, as its differences are
#' estimated with error. The simulation assumes each group's samples follow
#' one Dirichlet-multinomial: real communities that form clusters vary more,
#' which this power doesn't account for.
#'
#'
#' **Reproducibility**
#'
#' Each simulated study has a random number stream of its own, seeded from
#' `seed` and the study's number, so results are identical from run to run
#' and for any number of `cpus`; `set.seed()` has no effect.
#'
#'
#' **Differences from HMP**
#'
#' * HMP returns \eqn{(\#\{X > q\} + 1) / (numMC + 1)} and calls it a
#'   p-value; `composition_power()` returns the share \eqn{\#\{X > q\} /
#'   n\_draws}, with an interval, at each of `sizes`.
#' * HMP takes the parameters and the depths of every sample;
#'   `composition_power()` also estimates them from pilot counts.
#' * `df = 'test'` uses the test's own degrees of freedom, which HMP's
#'   power calculation doesn't.
#' * \eqn{\theta = 0} simulates a multinomial (HMP divides by 0); a negative
#'   pilot estimate (less variation than a multinomial) is set to 0, with a
#'   warning.
#' * The random draws differ from HMP's (which uses R's generator), so the
#'   power agrees with HMP's only up to Monte Carlo error.
#'
#' @references
#' La Rosa, P. S., Brooks, J. P., Deych, E., Boone, E. L., Edwards, D. J.,
#' Wang, Q., Sodergren, E., Weinstock, G., & Shannon, W. D. (2012).
#' Hypothesis testing and power calculations for taxonomic-based human
#' microbiome data. *PLoS ONE*, 7, e52078.
#' \doi{10.1371/journal.pone.0052078}
#'
#' Weir, B. S., & Hill, W. G. (2002). Estimating F-statistics. *Annual
#' Review of Genetics*, 36, 721-750.
#' \doi{10.1146/annurev.genet.36.050802.090940}
#'
#' @seealso [permanova_power()], [alpha_power()], [plot.ecodive_power()]
#'
#' @export
#' @examples
#'     # A pilot study: 8 samples in each of two groups, 10 taxa.
#'     set.seed(1)
#'     counts <- matrix(rpois(16 * 10, 50), 16, 10)
#'     counts[9:16, 1:2] <- counts[9:16, 1:2] + 15
#'     grp <- rep(c('A', 'B'), each = 8)
#'
#'     pwr <- composition_power(counts, grp, sizes = c(2, 4, 6, 8), n_draws = 200)
#'     pwr
#'     plot(pwr)
#'
#'     # From given parameters, as HMP's MC.Xmcupo.statistics().
#'     pi <- rbind(A = c(0.4, 0.3, 0.2, 0.1), B = c(0.3, 0.3, 0.2, 0.2))
#'     composition_power(pi = pi, theta = 0.01, depths = 1000,
#'                       sizes = c(5, 10, 20), n_draws = 200)
#'
composition_power <- function (
    counts = NULL, groups = NULL, data = NULL, pi = NULL, theta = NULL,
    depths = NULL, sizes = NULL, n_draws = 1000L, alpha = 0.05,
    df = 'hmp', margin = 1L, conf_level = 0.95, seed = 0L,
    cpus = n_cpus() ) {

  validate_seed()
  validate_cpus()
  n_draws    <- power_n_draws(n_draws)
  alpha      <- power_level(alpha, 'alpha')
  conf_level <- power_level(conf_level, 'conf_level')
  if (!is.character(df) || length(df) != 1 || !df %in% c('hmp', 'test'))
    stop("`df` must be 'hmp' or 'test'.", call. = FALSE)


  #--------------------------------------------------------
  # The parameters: from the pilot, or given.
  #--------------------------------------------------------
  pilot <- NULL
  if (!is.null(counts)) {

    if (!is.null(pi) || !is.null(theta))
      stop('Give `counts` (a pilot), or `pi` and `theta`, not both.', call. = FALSE)

    env  <- environment()
    info <- dirmult_input(env, 'composition_power()')
    X    <- as.matrix(env$counts)
    if (env$margin == 2L) X <- t(X)
    storage.mode(X) <- 'double'
    dimnames(X) <- NULL

    g     <- power_groups(test_group_values(groups, data, info$n, info$samples, ref = '`counts`')$groups)
    lev   <- levels(g)
    G     <- length(lev)
    codes <- as.integer(g) - 1L

    taxa <- if (is.null(info$features)) as.character(seq_len(info$D)) else info$features
    keep <- colSums(X) > 0
    if (sum(keep) < 2L)
      stop('`counts` must have reads in at least 2 taxa.', call. = FALSE)
    X    <- X[, keep, drop = FALSE]
    taxa <- taxa[keep]

    dep <- rowSums(X)
    if (any(dep == 0))
      stop('Every sample in `counts` must have reads.', call. = FALSE)

    est   <- .Call(C_xmcupo, X, codes, G, FALSE)
    pmat  <- t(est$pi)
    th    <- est$theta
    pilot <- list(statistic = est$statistic, deps = split(dep, g))
    if (is.null(depths)) depths <- unname(pilot$deps)
    if (is.null(sizes))  sizes  <- unique(round(seq(2, 2 * max(tabulate(as.integer(g), G)), length.out = 10)))
  }

  else {

    if (is.null(pi) || is.null(theta))
      stop('Give the pilot\'s `counts`, or both `pi` and `theta`.', call. = FALSE)
    if (is.null(depths))
      stop('`depths` is required with `pi`: the reads of each simulated sample.', call. = FALSE)
    if (is.null(sizes))
      stop('`sizes` is required with `pi`: the samples per group to simulate.', call. = FALSE)

    if (is.data.frame(pi)) pi <- as.matrix(pi)
    if (!is.matrix(pi) || !is.numeric(pi) || nrow(pi) < 2 || ncol(pi) < 2 ||
        any(!is.finite(pi)) || any(pi < 0))
      stop('`pi` must be a numeric matrix with one row per group (at least 2) and one column per taxon (at least 2), of proportions.', call. = FALSE)
    rs <- rowSums(pi)
    if (any(rs <= 0))
      stop('Each row of `pi` must have a positive sum.', call. = FALSE)
    pmat <- pi / rs
    G    <- nrow(pmat)
    lev  <- if (is.null(rownames(pi))) as.character(seq_len(G)) else rownames(pi)
    taxa <- if (is.null(colnames(pi))) as.character(seq_len(ncol(pi))) else colnames(pi)

    if (!is.numeric(theta) || !length(theta) %in% c(1L, G) || any(!is.finite(theta)))
      stop('`theta` must be one number, or one per group (row of `pi`).', call. = FALSE)
    th <- rep_len(as.double(theta), G)
  }

  if (any(th >= 1, na.rm = TRUE) || anyNA(th))
    stop('`theta` must be below 1.', call. = FALSE)
  if (any(th < 0)) {
    if (is.null(pilot))
      stop('`theta` must be at least 0.', call. = FALSE)
    warning(
      'Group', if (sum(th < 0) > 1) 's', ' ', name_list(lev[th < 0]), ' vary less ',
      'than a multinomial (theta estimated below 0): simulated with theta = 0.',
      call. = FALSE )
    th[th < 0] <- 0
  }
  J <- ncol(pmat)
  dimnames(pmat) <- list(lev, taxa)
  names(th) <- lev


  #--------------------------------------------------------
  # Depths, by group.
  #--------------------------------------------------------
  if (!is.list(depths)) depths <- rep(list(depths), G)
  if (length(depths) != G)
    stop('A list of `depths` must have one vector per group (', G, ').', call. = FALSE)
  for (d in depths)
    if (!is.numeric(d) || length(d) == 0 || any(!is.finite(d)) || any(d < 1) ||
        any(d %% 1 != 0) || any(d > 2^53))
      stop('`depths` must be whole numbers of at least 1.', call. = FALSE)
  doff <- as.integer(c(0, cumsum(lengths(depths))))

  sz <- power_sizes(sizes, lev, NULL, NULL, TRUE, need_df = FALSE)


  #--------------------------------------------------------
  # Pilot effect size: HMP's modified Cramer's phi.
  #--------------------------------------------------------
  phi <- NULL
  if (!is.null(pilot) && J >= G) {
    xsc <- vapply(seq_len(G), function (k) {
      N <- pilot$deps[[k]]
      (est$theta[[k]] * (sum(N^2) - sum(N)) + sum(N)) / sum(N)^2
    }, numeric(1))
    unit <- diag(1, G, J)
    phi  <- sqrt(pilot$statistic / composition_xmcupo_r(unit, xsc))
  }


  #--------------------------------------------------------
  # The studies.
  #--------------------------------------------------------
  stat <- .Call(
    C_composition_power, t(pmat), as.double(th), as.double(unlist(depths)),
    doff, sz$sizes, as.integer(c(n_draws, seed, cpus)) )

  dof  <- if (df == 'hmp') G * (J - 1) else (G - 1) * (J - 1)
  crit <- stats::qchisq(1 - alpha, dof)
  out  <- power_table(sz, colSums(stat > crit, na.rm = TRUE), n_draws, conf_level)

  power_result(
    out, 'composition_power',
    alpha      = alpha,
    n_draws    = n_draws,
    df         = dof,
    conf_level = conf_level,
    pi         = pmat,
    theta      = th,
    statistic  = if (!is.null(pilot)) pilot$statistic,
    phi        = phi,
    title      = 'Power of Dirichlet-Multinomial Mean Composition Test' )
}



# HMP's Xmcupo.statistics() in R, for the modified Cramer's phi: pis is
# groups x taxa; taxa with no share in any group are left out.
composition_xmcupo_r <- function (pis, xsc) {
  pis <- pis[, colSums(pis) != 0, drop = FALSE]
  pi0 <- colSums(pis / xsc) / sum(1 / xsc)
  sum(rowSums(sweep(pis, 2, pi0)^2 / rep(pi0, each = nrow(pis))) / xsc)
}


# For the tests: HMP's estimates and Xmcupo of given counts (samples x
# taxa), as Xmcupo.sevsample() (replace = FALSE) or with the zero
# replacement of Xmcupo.statistics.Hnull.Ha() (replace = TRUE).
composition_xmcupo <- function (counts, groups, replace = FALSE) {
  g <- factor(groups)
  X <- as.matrix(counts)
  storage.mode(X) <- 'double'
  dimnames(X) <- NULL
  .Call(C_xmcupo, X, as.integer(g) - 1L, nlevels(g), replace)
}
