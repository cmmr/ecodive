# Copyright (c) 2026 ecodive authors
# Licensed under the MIT License: https://opensource.org/license/mit
#
# Sample-based species accumulation curves and pooled richness estimators,
# written in a clean room from the papers cited below. vegan (specaccum(),
# specpool(), poolaccum(), estaccumR()), iNEXT and SpadeR are GPL and were
# only run, to make test fixtures. See plans/species_accumulation.md.



#' Species Accumulation Curves
#'
#' How the number of features found grows as **samples** are added: the
#' sample-based counterpart of a rarefaction curve, which adds *reads*
#' within one sample (see [rarefaction_curve()]). It answers "have we
#' sampled enough units (patients, plots, time points) to see most of the
#' features of this habitat?". A curve still rising at its last sample says
#' more samples would find more features; its slope there is how many one
#' more sample would add.
#'
#' Five accumulators, as `vegan::specaccum()`'s:
#'
#' * `"exact"` (the default): the expected number of features in \eqn{m}
#'   of the \eqn{N} samples, over all orders of the samples, in closed form
#'   (Kindt's exact accumulator; the sample-based rarefaction of Ugland et
#'   al. 2003, Colwell et al.'s 2004 "Mao Tau"; Chiarucci et al. 2008):
#'   \deqn{S(m) = S_{obs} - \sum_k Q_k \binom{N - k}{m} \Big/ \binom{N}{m},}
#'   where \eqn{Q_k} is the number of features found in exactly \eqn{k}
#'   samples. Its standard deviation is either conditional on the samples
#'   (`conditioned = TRUE`, vegan's default and Jari Oksanen's unpublished
#'   estimator: \eqn{\sum_{i,j} r_{ij} \sqrt{p_i(1 - p_i)} \sqrt{p_j(1 -
#'   p_j)}}, where \eqn{p_i} is the chance that feature \eqn{i} is in none
#'   of \eqn{m} samples, and \eqn{r_{ij}} the correlation of features
#'   \eqn{i} and \eqn{j}'s presences over the samples; 0 at \eqn{m = N}),
#'   or unconditional (`conditioned = FALSE`; Colwell et al. 2012:
#'   \eqn{\sum_k Q_k (1 - p_k)^2 - S(m)^2 / \hat S}, with \eqn{\hat S} the
#'   estimated total richness named by `gamma`; above 0 at \eqn{m = N}).
#' * `"random"`: the mean and standard deviation over `permutations`
#'   random orders of the samples (Gotelli & Colwell 2001).
#' * `"collector"`: the samples in the order given (`sd` is `NA`).
#' * `"coleman"`: Coleman et al.'s (1982) random-placement curve,
#'   \eqn{\sum_i [1 - (1 - m/N)^{Y_i}]}, with \eqn{Y_i} the number of
#'   samples feature \eqn{i} is in, and sd \eqn{\sqrt{\sum_i p_i (1 -
#'   p_i)}}, \eqn{p_i = (1 - m/N)^{Y_i}}. It treats samples as drawn with
#'   replacement, so it falls below the exact curve, and its sd ignores how
#'   features co-occur (vegan's note).
#' * `"rarefaction"`: individual-based rarefaction of the samples' pooled
#'   reads (Hurlbert 1971, with Heck et al.'s 1975 sd, as
#'   [rarefaction_curve()]), at \eqn{d = m n / N} reads, rounded (R's
#'   [round()]), where \eqn{n} is the number of reads in all \eqn{N}
#'   samples. Needs whole-number counts.
#'
#' Every method except `"rarefaction"` uses only presence (a value above 0).
#'
#' @param counts  A table of non-negative values (samples \eqn{\times}
#'        features by default; see `margin`): a matrix, a `Matrix` or `slam`
#'        sparse matrix, or a `phyloseq`, `rbiom`, `SummarizedExperiment`
#'        or `TreeSummarizedExperiment` object. Sparse tables stay sparse.
#'        Whole numbers are needed only by `method = "rarefaction"` (and by
#'        `species_pool_accumulation(abundance = TRUE)`).
#'
#' @param method  The accumulator: `"exact"` (the default), `"random"`,
#'        `"collector"`, `"coleman"` or `"rarefaction"`. Case-insensitive,
#'        and a prefix is enough.
#'
#' @param groups  Optional: one curve per group of samples, as
#'        BiodiversityR's `accumcomp()`. The name of a column of `data`, or a
#'        vector with one value per sample (matched by name when both are
#'        named). Samples whose group is `NA` are left out. Default: `NULL`,
#'        all samples together.
#'
#' @param data  A data frame of sample metadata (matched to the samples by
#'        row name, else in order), when `groups` names one of its columns.
#'
#' @param permutations  For `method = "random"`: the number of random orders
#'        (default `100`), or a matrix with one order of the samples per row
#'        (whole numbers from 1 to the number of samples), as vegan accepts.
#'        A matrix needs `groups = NULL`. With the same matrix, `"random"`
#'        gives exactly vegan's values.
#'
#' @param conditioned  For `method = "exact"`: `TRUE` (the default) for the
#'        standard deviation conditional on the samples, `FALSE` for the
#'        unconditional one.
#'
#' @param gamma  For `method = "exact"` with `conditioned = FALSE`: the
#'        estimate of total richness the unconditional sd needs, one of
#'        [species_pool()]'s (with its defaults): `"jack1"` (the default,
#'        vegan's), `"jack2"`, `"chao2"` (vegan's `"chao"`; Colwell et al.
#'        2012 and EstimateS use it), `"boot"` or `"ice"`. A prefix is
#'        enough.
#'
#' @param margin  The table's orientation: `1` (the default) if samples are
#'        rows, `2` if they are columns. Ignored for `phyloseq` and similar
#'        objects, whose orientation is known.
#'
#' @param seed  An integer seed for the random orders. Order \eqn{k} is
#'        drawn from its own random stream, `(seed, k)`, so the same seed
#'        gives the same orders for any `cpus`, and
#'        [species_pool_accumulation()] uses the same orders. Default: `0`.
#'
#' @param cpus  The number of CPU threads to use. Default: [n_cpus()].
#'
#' @return A data frame of class `c("ecodive_species_accumulation",
#'   "data.frame")`, one row per group (if any) and number of samples:
#'   * `group`: the group (a factor; only with `groups`).
#'   * `sites`: the number of samples \eqn{m}, from 1 to the group's.
#'   * `richness`: the expected or mean number of features (for
#'     `"collector"`, the number found).
#'   * `sd`: its standard deviation (`NA` for `"collector"`, and for
#'     `"random"` with one order).
#'   * `individuals`: only for `"rarefaction"`, the reads \eqn{d} that
#'     \eqn{m} samples hold on average.
#'
#'   Attributes: `method` (`"species_accumulation"`), `accumulator` (the
#'   `method` used), `n_sites` (the samples in each group); for `"exact"`,
#'   `conditioned`, and with `conditioned = FALSE`, `gamma`; for
#'   `"random"`, `n_perm` and `richness_perm`, the richness after each
#'   sample of each order (an orders \eqn{\times} samples matrix, or with
#'   `groups`, a list of them by group).
#'
#' @section Samples or reads:
#' A species accumulation curve adds samples; a rarefaction curve
#' ([rarefaction_curve()]) adds reads within each sample, and some papers
#' call that a species accumulation curve too. To extrapolate beyond the
#' samples at hand, or compare groups at equal coverage, see
#' [hill_extrapolation()]. To estimate how many features the samples' habitat
#' holds in all, see [species_pool()].
#'
#' @section Differences from vegan:
#' * The conditional sd is computed as a variance across the samples of
#'   weighted presences, which equals vegan's sum over pairs of features
#'   without forming the pairs (so tens of thousands of features are cheap).
#'   It agrees with vegan's to about 1e-12.
#' * `"random"` orders come from ecodive's own random streams, so its values
#'   differ from vegan's within random error, unless both are given the same
#'   `permutations` matrix.
#' * For `"rarefaction"`, `sites` is \eqn{m}, a whole number; vegan's `sites`
#'   is \eqn{d N / n}.
#' * With `groups`, one curve per group (vegan's `specaccum()` has no
#'   groups). Weights (vegan's `w`) and `fitspecaccum()`'s models are not
#'   offered.
#'
#' @section Same names in other packages:
#' None. `vegan::specaccum()` and `BiodiversityR::accumresult()` draw the
#' same curves.
#'
#' @references
#' Chiarucci, A., Bacaro, G., Rocchini, D., & Fattorini, L. (2008).
#' Discovering and rediscovering the sample-based rarefaction formula in the
#' ecological literature. *Community Ecology*, 9, 121--123.
#' \doi{10.1556/ComEc.9.2008.1.14}
#'
#' Coleman, B. D., Mares, M. A., Willig, M. R., & Hsieh, Y.-H. (1982).
#' Randomness, area, and species richness. *Ecology*, 63, 1121--1133.
#' \doi{10.2307/1937249}
#'
#' Colwell, R. K., Mao, C. X., & Chang, J. (2004). Interpolating,
#' extrapolating, and comparing incidence-based species accumulation curves.
#' *Ecology*, 85, 2717--2727. \doi{10.1890/03-0557}
#'
#' Colwell, R. K., Chao, A., Gotelli, N. J., Lin, S.-Y., Mao, C. X., Chazdon,
#' R. L., & Longino, J. T. (2012). Models and estimators linking
#' individual-based and sample-based rarefaction, extrapolation and
#' comparison of assemblages. *Journal of Plant Ecology*, 5, 3--21.
#' \doi{10.1093/jpe/rtr044}
#'
#' Gotelli, N. J., & Colwell, R. K. (2001). Quantifying biodiversity:
#' procedures and pitfalls in the measurement and comparison of species
#' richness. *Ecology Letters*, 4, 379--391.
#' \doi{10.1046/j.1461-0248.2001.00230.x}
#'
#' Heck, K. L., van Belle, G., & Simberloff, D. (1975). Explicit calculation
#' of the rarefaction diversity measurement and the determination of
#' sufficient sample size. *Ecology*, 56, 1459--1461. \doi{10.2307/1934716}
#'
#' Hurlbert, S. H. (1971). The nonconcept of species diversity: a critique
#' and alternative parameters. *Ecology*, 52, 577--586.
#' \doi{10.2307/1934145}
#'
#' Ugland, K. I., Gray, J. S., & Ellingsen, K. E. (2003). The
#' species-accumulation curve and estimation of species richness. *Journal
#' of Animal Ecology*, 72, 888--897. \doi{10.1046/j.1365-2656.2003.00748.x}
#'
#' @seealso [plot.ecodive_species_accumulation()], [species_pool()],
#'   [species_pool_accumulation()], [rarefaction_curve()],
#'   [hill_extrapolation()]
#'
#' @export
#' @examples
#'     # A table of 30 samples.
#'     set.seed(1)
#'     x <- matrix(rpois(30 * 40, rep(rexp(40, 1/2), each = 30)), 30, 40)
#'
#'     sac <- species_accumulation(x)
#'     sac
#'     plot(sac)
#'
#'     # Random orders, by group.
#'     grp <- rep(c('A', 'B'), each = 15)
#'     sac <- species_accumulation(x, 'random', groups = grp, permutations = 50)
#'     plot(sac)
#'     plot(sac, type = 'boxplot', group = 'B')
#'
species_accumulation <- function (
    counts, method = 'exact', groups = NULL, data = NULL,
    permutations = 100L, conditioned = TRUE, gamma = 'jack1',
    margin = 1L, seed = 0L, cpus = n_cpus() ) {

  method <- sa_choice(method, SA_METHODS, 'method')
  inp    <- sa_input(environment(), integer = method == 'rarefaction')
  counts <- inp$counts
  G      <- inp$G
  N      <- inp$n_sites

  out_extra <- list()

  if (method %in% c('exact', 'coleman')) {

    gam <- numeric(G)
    if (method == 'exact') {
      conditioned <- sa_flag(conditioned, 'conditioned')
      gamma       <- sa_choice(gamma, SA_GAMMAS, 'gamma')
      if (!conditioned) {
        pool <- .Call(
          C_species_pool, counts, margin, inp$code, G, TRUE, FALSE, 10L, cpus )
        gam  <- pool[, SA_POOL_COLS[[gamma]]]
      }
      out_extra$conditioned <- conditioned
      if (!conditioned) out_extra$gamma <- gamma
    }

    res  <- .Call(
      C_species_closed, counts, margin, inp$code, G,
      if (method == 'exact') 0L else 1L, isTRUE(conditioned), as.double(gam), cpus )
    rich <- res[[1]]
    sd   <- res[[2]]
  }

  else if (method %in% c('random', 'collector')) {

    if (method == 'random') {
      pm <- perm_matrix(permutations, inp$n)
      if (pm$n_perm < 1)
        stop('`permutations` must be at least 1.', call. = FALSE)
      if (!is.null(pm$perms) && inp$grouped)
        stop('A `permutations` matrix needs `groups = NULL`.', call. = FALSE)
      perms  <- pm$perms
      n_perm <- pm$n_perm
      first  <- 1L
    }
    else {
      perms  <- NULL
      n_perm <- 1L
      first  <- 0L
    }

    res <- .Call(
      C_species_random, counts, margin, inp$code, G, perms, n_perm, seed,
      0L, first, 1L, TRUE, FALSE, 10L, cpus )
    smry <- lapply(res, function (m) sa_summary(m, 0.5, cpus))
    rich <- unlist(lapply(smry, function (s) s[1, ]), use.names = FALSE)
    sd   <- unlist(lapply(smry, function (s) s[2, ]), use.names = FALSE)
    if (method == 'collector') sd[] <- NA_real_

    if (method == 'random') {
      out_extra$n_perm <- n_perm
      out_extra$richness_perm <- if (inp$grouped) stats::setNames(res, inp$lev) else res[[1]]
    }
  }

  else {   # rarefaction

    pooled <- .Call(C_species_pooled, counts, margin, inp$code, G)
    reads  <- rowSums(pooled)
    gi     <- rep(seq_len(G), N)
    m      <- sequence(N)
    ind    <- round(m * reads[gi] / N[gi])
    use    <- ind >= 1
    rich   <- numeric(length(m))
    sd     <- numeric(length(m))
    if (any(use)) {
      row_pos <- as.integer(c(0L, cumsum(tabulate(gi[use], G))))
      cf <- .Call(C_rarefaction_curve, pooled, 1L, row_pos, as.integer(ind[use]), cpus)
      rich[use] <- cf$value
      sd[use]   <- cf$sd
    }
  }

  out <- data.frame(
    sites    = sequence(N),
    richness = as.double(rich),
    sd       = as.double(sd) )
  if (method == 'rarefaction') out$individuals <- as.integer(ind)
  if (inp$grouped)
    out <- cbind(group = factor(rep(inp$lev, N), levels = inp$lev), out)
  rownames(out) <- NULL

  attr(out, 'method')      <- 'species_accumulation'
  attr(out, 'accumulator') <- method
  attr(out, 'n_sites')     <- inp$n_sites_attr
  for (a in names(out_extra)) attr(out, a) <- out_extra[[a]]
  class(out) <- c('ecodive_species_accumulation', 'data.frame')
  out
}




#' Species Pool Estimates
#'
#' How many features the habitat that a set of samples came from holds in
#' all, including those found in none of the samples: nonparametric
#' estimates of total richness from how often features recur across the
#' samples (Colwell & Coddington 1994). `species_pool()` gives each estimate
#' and its standard error for all samples, or per group of samples;
#' `species_pool_accumulation()` gives each estimate as samples are added in
#' random orders, to show whether it has levelled off.
#'
#' With \eqn{N} samples, \eqn{S_{obs}} features found, \eqn{Q_k} of them in
#' exactly \eqn{k} samples (\eqn{Q_1} "uniques", \eqn{Q_2} "duplicates"),
#' and \eqn{A = (N - 1)/N} (or 1 with `small_sample = FALSE`):
#'
#' * **Chao2** (Chao 1987, with the small-sample factor \eqn{A} of Chiu et
#'   al. 2014): \eqn{S_{obs} + A Q_1^2 / (2 Q_2)}; with \eqn{Q_2 = 0} (or
#'   `bias_corrected = TRUE`), \eqn{S_{obs} + A Q_1 (Q_1 - 1) / (2 (Q_2 +
#'   1))}. Its standard error is Chiu et al.'s (2014), by the delta method;
#'   for both of vegan's forms this is vegan's. The interval is Chao's
#'   (1987) log-linear one, which never falls below \eqn{S_{obs}}:
#'   \eqn{S_{obs} + T/K} to \eqn{S_{obs} + T K}, with \eqn{T = \hat S -
#'   S_{obs}} and \eqn{K = \exp(z \sqrt{\log(1 + \mathrm{se}^2/T^2)})}.
#' * **First-order jackknife** (Burnham & Overton 1978):
#'   \eqn{S_{obs} + Q_1 (N - 1)/N}, with Smith & van Belle's (1984)
#'   standard error, \eqn{\sqrt{(N - 1)/N \, (\sum_s r_s^2 - Q_1^2/N)}},
#'   where \eqn{r_s} is the number of uniques in sample \eqn{s}.
#' * **Second-order jackknife**: \eqn{S_{obs} + Q_1 (2N - 3)/N - Q_2 (N -
#'   2)^2 / (N (N - 1))} (no standard error, as in vegan).
#' * **Bootstrap** (Smith & van Belle 1984): \eqn{S_{obs} + \sum_i q_i},
#'   \eqn{q_i = (1 - Y_i/N)^N}, where \eqn{Y_i} is the number of samples
#'   feature \eqn{i} is in, with standard error \eqn{\sqrt{\sum_i q_i (1 -
#'   q_i) + 2 \sum_{i < j} [(Z_{ij}/N)^N - q_i q_j]}}, \eqn{Z_{ij}} being
#'   the number of samples with neither feature.
#' * **ICE**, the incidence-based coverage estimator (Lee & Chao 1994), with
#'   the coverage estimate of Chao & Chiu (2016, Eq. 12b), as SpadeR's
#'   `ChaoSpecies()`: features in at most `cutoff` samples are
#'   "infrequent"; \eqn{S_{freq} + S_{infr}/C + Q_1 \gamma^2 / C}, where
#'   \eqn{C = 1 - (Q_1/U)(N-1)Q_1/((N-1)Q_1 + 2Q_2)} is the infrequent
#'   features' estimated coverage (\eqn{U} their incidences) and
#'   \eqn{\gamma^2} their squared coefficient of variation, \eqn{\max[(S_{infr}/C)
#'   (N/(N-1)) \sum_{k \le cutoff} k(k-1)Q_k / (U(U-1)) - 1, 0]}. Its
#'   standard error is by the delta method, and its interval log-linear, as
#'   Chao2's.
#'
#' `species_pool_accumulation(abundance = TRUE)` instead pools the reads of
#' the samples added so far and gives their Chao1 and ACE estimates, as
#' [chao1()] and [ace()] give them for one sample (vegan's `estaccumR()`).
#'
#' **The estimates are lower bounds** of the true richness (vegan's and
#' EstimateS's caution): features too rare to be seen leave no trace in the
#' frequencies. Chao suggests Chao2 is reliable only while uniques are under
#' half of all incidences, \eqn{Q_1 / U < 0.5} (as EstimateS's guide quotes
#' it). For curves of richness against samples, see [species_accumulation()].
#'
#' @inheritParams species_accumulation
#'
#' @param counts  A table of non-negative values (samples \eqn{\times}
#'        features by default; see `margin`); only presence (a value above 0)
#'        is used, except with `abundance = TRUE`, which needs whole numbers.
#'
#' @param groups  Optional: one pool per group of samples, as vegan's
#'        `specpool(pool = )`. The name of a column of `data`, or a vector
#'        with one value per sample. Samples whose group is `NA` are left
#'        out. Default: `NULL`, all samples together.
#'
#' @param small_sample  `TRUE` (the default) to multiply Chao2's added term
#'        by \eqn{(N - 1)/N} (Chiu et al. 2014; vegan's `smallsample`).
#'
#' @param bias_corrected  For `species_pool()`: `FALSE` (the default) for
#'        Chao2's classic form, \eqn{Q_1^2 / (2 Q_2)}, switching to the
#'        bias-corrected one only when \eqn{Q_2 = 0} (as vegan and iNEXT);
#'        `TRUE` for the bias-corrected form, \eqn{Q_1 (Q_1 - 1) / (2 (Q_2 +
#'        1))}, always. For `species_pool_accumulation()`, the same for
#'        Chao2, or with `abundance = TRUE` for Chao1 (as [chao1()]);
#'        `NULL` (the default) is vegan's choice: `FALSE` for Chao2 and
#'        `TRUE` for Chao1.
#'
#' @param cutoff  The largest number of samples (for ICE) or reads (for
#'        ACE) that counts as rare. Default: `10`.
#'
#' @param conf_level  The confidence level of the intervals (and of the
#'        envelopes of `species_pool_accumulation()`). Default: `0.95`.
#'
#' @return `species_pool()`: a data frame of class
#'   `c("ecodive_species_pool", "data.frame")`, one row per group (or one
#'   row): `group` (only with `groups`), `n_sites` (\eqn{N}, counting
#'   samples with no features), `observed`, `chao2`, `chao2_se`,
#'   `chao2_lower`, `chao2_upper`, `jack1`, `jack1_se`, `jack2`, `boot`,
#'   `boot_se`, `ice`, `ice_se`, `ice_lower`, `ice_upper`. The estimates are
#'   `NA` for a group of one sample, with a warning. Attributes:
#'   `conf_level`, `small_sample`, `bias_corrected`, `cutoff`.
#'
#' @section Differences from vegan:
#' * vegan's `specpool()` subtracts \eqn{Q_1/N}, not \eqn{Q_1^2/N}, in the
#'   first jackknife's variance (its vignette prints the same formula). The
#'   jackknife variance, \eqn{(N-1)/N \sum_s (r_s - \bar r)^2}, has
#'   \eqn{Q_1^2/N}, as Smith & van Belle (1984) and Heltshe & Forrester
#'   (1983); ecodive uses it, so `jack1_se` is smaller than vegan's
#'   `jack1.se` wherever \eqn{Q_1 > 1}: by
#'   \eqn{\mathrm{se}^2_{vegan} - \mathrm{se}^2 = (Q_1^2 - Q_1)(N-1)/N^2}.
#' * `species_pool()` adds intervals, ICE, `bias_corrected` and groups given
#'   as `groups`/`data`. With one sample, vegan returns the observed
#'   richness for each estimate; ecodive returns `NA`.
#' * `species_pool_accumulation()` orders come from ecodive's own random
#'   streams, so they differ from vegan's within random error unless both are
#'   given the same `permutations` matrix.
#'
#' @section Differences from iNEXT and SpadeR:
#' iNEXT's `ChaoRichness()` and SpadeR's `ChaoSpecies()` give the same Chao2
#' and ICE, standard errors and intervals when \eqn{Q_1 \ge 2}; with
#' \eqn{Q_1 \le 1} they switch to other variances, while ecodive keeps the
#' delta method's (vegan's, for Chao2), whose standard error is 0 when
#' \eqn{Q_1 = 0}, so that the interval is the estimate. SpadeR's
#' bias-corrected Chao2 (when \eqn{Q_2 > 0}) uses Chao's approximate
#' variance; ecodive uses the delta method's (as vegan with \eqn{Q_2 = 0}),
#' which differs by under a few percent. SpadeR's jackknife standard
#' errors are by the delta method, not the jackknife's.
#'
#' @section Same names in other packages:
#' None. `vegan::specpool()`, `vegan::poolaccum()`, `vegan::estaccumR()`,
#' `fossil::spp.est()` and `SpadeR::ChaoSpecies()` give these estimates.
#'
#' @references
#' Burnham, K. P., & Overton, W. S. (1978). Estimation of the size of a
#' closed population when capture probabilities vary among animals.
#' *Biometrika*, 65, 625--633. \doi{10.1093/biomet/65.3.625}
#'
#' Chao, A. (1987). Estimating the population size for capture-recapture
#' data with unequal catchability. *Biometrics*, 43, 783--791.
#' \doi{10.2307/2531532}
#'
#' Chao, A., & Chiu, C.-H. (2016). Species richness: estimation and
#' comparison. *Wiley StatsRef: Statistics Reference Online*, 1--26.
#' \doi{10.1002/9781118445112.stat03432.pub2}
#'
#' Chiu, C.-H., Wang, Y.-T., Walther, B. A., & Chao, A. (2014). An improved
#' nonparametric lower bound of species richness via a modified Good-Turing
#' frequency formula. *Biometrics*, 70, 671--682. \doi{10.1111/biom.12200}
#'
#' Colwell, R. K., & Coddington, J. A. (1994). Estimating terrestrial
#' biodiversity through extrapolation. *Philosophical Transactions of the
#' Royal Society B*, 345, 101--118. \doi{10.1098/rstb.1994.0091}
#'
#' Heltshe, J. F., & Forrester, N. E. (1983). Estimating species richness
#' using the jackknife procedure. *Biometrics*, 39, 1--11.
#' \doi{10.2307/2530802}
#'
#' Lee, S.-M., & Chao, A. (1994). Estimating population size via sample
#' coverage for closed capture-recapture models. *Biometrics*, 50, 88--97.
#' \doi{10.2307/2533199}
#'
#' Smith, E. P., & van Belle, G. (1984). Nonparametric estimation of species
#' richness. *Biometrics*, 40, 119--129. \doi{10.2307/2530750}
#'
#' @seealso [species_accumulation()], [plot.ecodive_species_accumulation()],
#'   [chao1()], [ace()], [hill_extrapolation()]
#'
#' @export
#' @examples
#'     set.seed(1)
#'     x <- matrix(rpois(30 * 40, rep(rexp(40, 1/2), each = 30)), 30, 40)
#'     grp <- rep(c('A', 'B'), each = 15)
#'
#'     species_pool(x)
#'     species_pool(x, groups = grp)
#'
#'     pa <- species_pool_accumulation(x, permutations = 50)
#'     pa
#'     plot(pa)
#'
#'     # Chao1 and ACE of the pooled reads.
#'     pa <- species_pool_accumulation(x, permutations = 50, abundance = TRUE)
#'     plot(pa)
#'
species_pool <- function (
    counts, groups = NULL, data = NULL, small_sample = TRUE,
    bias_corrected = FALSE, cutoff = 10L, conf_level = 0.95,
    margin = 1L, cpus = n_cpus() ) {

  inp <- sa_input(environment())
  small_sample   <- sa_flag(small_sample, 'small_sample')
  bias_corrected <- sa_flag(bias_corrected, 'bias_corrected')
  cutoff         <- rc_check_whole(cutoff, 'cutoff', 1, 'a whole number of at least 1')
  conf_level     <- hx_check_conf(conf_level)

  res <- .Call(
    C_species_pool, inp$counts, margin, inp$code, inp$G, small_sample,
    bias_corrected, cutoff, cpus )

  z   <- stats::qnorm((1 + conf_level) / 2)
  obs <- res[, 2]
  chao_ci <- sa_interval(obs, res[, 3], res[, 4], z)
  ice_ci  <- sa_interval(obs, res[, 10], res[, 11], z)

  out <- data.frame(
    n_sites     = as.integer(res[, 1]),
    observed    = obs,
    chao2       = res[, 3],
    chao2_se    = res[, 4],
    chao2_lower = chao_ci$lower,
    chao2_upper = chao_ci$upper,
    jack1       = res[, 5],
    jack1_se    = res[, 6],
    jack2       = res[, 7],
    boot        = res[, 8],
    boot_se     = res[, 9],
    ice         = res[, 10],
    ice_se      = res[, 11],
    ice_lower   = ice_ci$lower,
    ice_upper   = ice_ci$upper )

  one <- out$n_sites < 2
  if (any(one)) {
    out[one, -(1:2)] <- NA_real_
    sa_warn_one(inp, one, 'no pool estimates')
  }

  if (inp$grouped)
    out <- cbind(group = factor(inp$lev, levels = inp$lev), out)
  rownames(out) <- NULL

  attr(out, 'method')         <- 'species_pool'
  attr(out, 'conf_level')     <- conf_level
  attr(out, 'small_sample')   <- small_sample
  attr(out, 'bias_corrected') <- bias_corrected
  attr(out, 'cutoff')         <- cutoff
  class(out) <- c('ecodive_species_pool', 'data.frame')
  out
}




#' @rdname species_pool
#'
#' @param abundance  For `species_pool_accumulation()`: `FALSE` (the default)
#'        for the incidence estimators above (vegan's `poolaccum()`), `TRUE`
#'        for Chao1 and ACE of the pooled reads (vegan's `estaccumR()`).
#'
#' @param min_sites  For `species_pool_accumulation()`: the fewest samples
#'        reported. Default: `NULL`, vegan's: 3 (`poolaccum()`'s `minsize`),
#'        or 1 with `abundance = TRUE`. With one sample, the incidence
#'        estimates are `NA`.
#'
#' @param permutations  For `species_pool_accumulation()`: the number of
#'        random orders (default `100`), or a matrix with one order of the
#'        samples per row (only with `groups = NULL`). See
#'        [species_accumulation()] for the streams `seed` sets.
#'
#' @return `species_pool_accumulation()`: a data frame of class
#'   `c("ecodive_species_pool_accumulation", "data.frame")`, one row per
#'   group (if any), estimator and number of samples: `group` (only with
#'   `groups`), `estimator` (a factor: `observed`, `chao2`, `jack1`, `jack2`,
#'   `boot`, `ice`; or with `abundance = TRUE`, `observed`, `chao1`, `ace`),
#'   `sites`, and over the random orders, `mean`, `sd`, and `lower` and
#'   `upper`, the quantiles that leave (1 - `conf_level`) / 2 of the orders
#'   outside on each side (R's [stats::quantile()], type 7, as vegan's
#'   `summary.poolaccum()`). These envelopes are of the estimates over
#'   orders, not standard errors of the estimates. Attributes: `n_perm`,
#'   `conf_level`, `n_sites`.
#'
#' @export
species_pool_accumulation <- function (
    counts, groups = NULL, data = NULL, permutations = 100L,
    abundance = FALSE, min_sites = NULL, small_sample = TRUE,
    bias_corrected = NULL, cutoff = 10L, conf_level = 0.95,
    margin = 1L, seed = 0L, cpus = n_cpus() ) {

  abundance <- sa_flag(abundance, 'abundance')
  inp <- sa_input(environment(), integer = abundance)
  small_sample <- sa_flag(small_sample, 'small_sample')
  if (is.null(bias_corrected)) bias_corrected <- abundance
  bias_corrected <- sa_flag(bias_corrected, 'bias_corrected')
  if (is.null(min_sites)) min_sites <- if (abundance) 1L else 3L
  min_sites  <- rc_check_whole(min_sites, 'min_sites', 1, 'NULL or a whole number of at least 1')
  cutoff     <- rc_check_whole(cutoff, 'cutoff', 1, 'a whole number of at least 1')
  conf_level <- hx_check_conf(conf_level)

  pm <- perm_matrix(permutations, inp$n)
  if (pm$n_perm < 1)
    stop('`permutations` must be at least 1.', call. = FALSE)
  if (!is.null(pm$perms) && inp$grouped)
    stop('A `permutations` matrix needs `groups = NULL`.', call. = FALSE)

  few <- inp$n_sites < min_sites
  if (any(few))
    warning(
      if (inp$grouped)
        sprintf('%d group%s with fewer than `min_sites` (%d) samples: no rows (%s).',
                sum(few), if (sum(few) == 1) '' else 's', min_sites,
                name_list(inp$lev[few]))
      else sprintf('Fewer than `min_sites` (%d) samples: no rows.', min_sites),
      call. = FALSE )

  res <- .Call(
    C_species_random, inp$counts, margin, inp$code, inp$G, pm$perms,
    pm$n_perm, seed, if (abundance) 2L else 1L, 1L, min_sites, small_sample,
    bias_corrected, cutoff, cpus )

  est   <- if (abundance) SA_ABUND_EST else SA_INCID_EST
  probs <- c((1 - conf_level) / 2, (1 + conf_level) / 2)
  parts <- lapply(seq_len(inp$G), function (g) {
    rows <- max(0L, inp$n_sites[[g]] - min_sites + 1L)
    s    <- sa_summary(res[[g]], probs, cpus)
    if (rows == 0) return (NULL)
    # Columns are (sites, estimator) pairs, estimator fastest; rows of the
    # result go by estimator, then sites.
    col  <- as.vector(t(matrix(seq_len(rows * length(est)), length(est), rows)))
    data.frame(
      group     = rep(g, rows * length(est)),
      estimator = factor(rep(est, each = rows), levels = est),
      sites     = rep(seq.int(min_sites, length.out = rows), length(est)),
      mean      = s[1, col],
      sd        = s[2, col],
      lower     = s[3, col],
      upper     = s[4, col] )
  })
  out <- do.call(rbind, parts)
  if (is.null(out))
    out <- data.frame(
      group = integer(0), estimator = factor(character(0), levels = est),
      sites = integer(0), mean = numeric(0), sd = numeric(0),
      lower = numeric(0), upper = numeric(0) )
  for (v in c('mean', 'sd', 'lower', 'upper')) out[[v]][is.nan(out[[v]])] <- NA_real_
  out$sites <- as.integer(out$sites)
  if (inp$grouped) out$group <- factor(inp$lev[out$group], levels = inp$lev)
  else             out$group <- NULL
  rownames(out) <- NULL

  attr(out, 'method')     <- 'species_pool_accumulation'
  attr(out, 'n_perm')     <- pm$n_perm
  attr(out, 'conf_level') <- conf_level
  attr(out, 'n_sites')    <- inp$n_sites_attr
  class(out) <- c('ecodive_species_pool_accumulation', 'data.frame')
  out
}




#------------------------------------------------------------------------------
# Helpers.
#------------------------------------------------------------------------------

SA_METHODS   <- c('exact', 'random', 'collector', 'coleman', 'rarefaction')
SA_GAMMAS    <- c('jack1', 'jack2', 'chao2', 'boot', 'ice')
SA_INCID_EST <- c('observed', 'chao2', 'jack1', 'jack2', 'boot', 'ice')
SA_ABUND_EST <- c('observed', 'chao1', 'ace')

# Columns of C_species_pool()'s result holding each estimate.
SA_POOL_COLS <- c(chao2 = 3L, jack1 = 5L, jack2 = 7L, boot = 8L, ice = 10L)


# `v`, matched to `choices` (exactly, else by a unique prefix, ignoring
# case).
sa_choice <- function (v, choices, arg) {
  if (is.character(v) && length(v) == 1 && !is.na(v) && nzchar(v)) {
    needle <- tolower(v)
    hit    <- if (needle %in% choices) needle else choices[startsWith(choices, needle)]
    if (length(hit) == 1) return (hit)
  }
  stop('`', arg, '` must be one of ', paste0('"', choices, '"', collapse = ', '), '.', call. = FALSE)
}


# A single TRUE or FALSE.
sa_flag <- function (v, arg) {
  if (!(identical(v, TRUE) || identical(v, FALSE)))
    stop('`', arg, '` must be TRUE or FALSE.', call. = FALSE)
  v
}


# Checks `counts` (non-negative, no NAs; whole numbers if `integer`),
# `margin`, `seed` (if present) and `cpus` in the caller's environment, and
# sorts the samples into groups. Returns the table, and for the groups: G,
# each sample's group code (0-based; -1 to leave out), the levels, each
# group's number of samples, and the `n_sites` attribute.
sa_input <- function (env, integer = FALSE) {

  validate_counts(env)
  validate_margin(env)
  validate_cpus(env)
  if (exists('seed', envir = env, inherits = FALSE)) validate_seed(env)
  if (integer) assert_integer_counts(env)

  counts <- env$counts
  margin <- env$margin
  vals   <- stored_values(counts)
  if (!is.numeric(vals) && !is.logical(vals))
    stop('`counts` must be numeric.', call. = FALSE)
  if (anyNA(vals))
    stop('`counts` must not contain missing values (NA).', call. = FALSE)
  if (any(vals < 0))
    stop('`counts` must not contain negative values.', call. = FALSE)

  if (is.matrix(counts)) {
    if (!is.double(counts)) storage.mode(counts) <- 'double'
  }
  else if (inherits(counts, 'simple_triplet_matrix')) {
    if (!is.double(counts$v)) counts$v <- as.double(counts$v)
  }

  smp    <- count_samples(counts, margin)
  n      <- smp$n
  labels <- smp$labels

  data <- env$data
  idx  <- NULL
  if (!is.null(data)) {
    if (!is.data.frame(data) && !is.matrix(data))
      stop('`data` must be a data.frame.', call. = FALSE)
    data <- as.data.frame(data, stringsAsFactors = FALSE)
    rn   <- if (.row_names_info(data) > 0) rownames(data) else NULL
    idx  <- match_rows(labels, n, rn, nrow(data), ref = '`counts`')
  }

  groups  <- env$groups
  grouped <- !is.null(groups)
  if (grouped) {
    src <- if (!is.null(data) && is.character(groups) && length(groups) == 1 &&
               !is.na(groups) && groups %in% names(data)) groups
    g <- per_sample(groups, 'groups', data, idx, labels, n, ref = '`counts`')
    f <- if (is.factor(g)) droplevels(g) else factor(g)
    if (nlevels(f) == 0)
      stop(
        if (is.null(src)) '`groups`' else paste0('`data` column ', name_list(src)),
        ' has no groups: every value is NA.', call. = FALSE )
    lev  <- levels(f)
    code <- ifelse(is.na(f), -1L, as.integer(f) - 1L)
  }
  else {
    lev  <- 'all'
    code <- rep(0L, n)
  }

  n_sites <- tabulate(code[code >= 0L] + 1L, length(lev))
  list(
    counts = counts, n = n, grouped = grouped, G = length(lev),
    code = as.integer(code), lev = lev, n_sites = n_sites,
    n_sites_attr = if (grouped) stats::setNames(n_sites, lev) else n_sites )
}


# Warns about the groups `which` (logical) of one sample.
sa_warn_one <- function (inp, which, what) {
  warning(
    if (inp$grouped)
      sprintf('%d group%s of one sample (%s): %s.', sum(which),
              if (sum(which) == 1) '' else 's', name_list(inp$lev[which]), what)
    else paste0('One sample: ', what, '.'),
    call. = FALSE )
}


# Each column's mean, sd and quantiles at `probs` (a 4-row matrix), from an
# orders x values matrix.
sa_summary <- function (m, probs, cpus) {
  .Call(C_species_summary, m, as.double(rep_len(probs, 2)), cpus)
}


# Chao's (1987) log-linear interval for an estimate `est` with standard
# error `se` above the observed richness `obs`.
sa_interval <- function (obs, est, se, z) {
  f0 <- est - obs
  K  <- exp(z * sqrt(log(1 + se^2 / f0^2)))
  lower <- obs + f0 / K
  upper <- obs + f0 * K
  zero  <- !is.na(f0) & f0 <= 0
  lower[zero] <- est[zero]
  upper[zero] <- est[zero]
  list(lower = lower, upper = upper)
}




#------------------------------------------------------------------------------
# Plots.
#------------------------------------------------------------------------------

#' Plot species accumulation curves and pool estimates
#'
#' Draws the curves of [species_accumulation()]: richness against the number
#' of samples, one line per group, with a band of \eqn{\pm} `ci` standard
#' deviations (as vegan's `plot.specaccum()`); or, for `method = "random"`,
#' boxplots of the orders' richness at each number of samples. For
#' [species_pool_accumulation()], one line per estimator (its mean over the
#' orders) with its envelope.
#'
#' @param x  The result of [species_accumulation()] or
#'        [species_pool_accumulation()].
#'
#' @param type  For [species_accumulation()]: `"curve"` (the default) or
#'        `"boxplot"` (only for `method = "random"`). A prefix is enough.
#'
#' @param ci  The band's half-width, in standard deviations. Default: `2`;
#'        `0` draws no band.
#'
#' @param group  With groups: which group to draw (by name or position), for
#'        `type = "boxplot"` and for [species_pool_accumulation()]. Default:
#'        the first.
#'
#' @param estimators  For [species_pool_accumulation()]: which estimators to
#'        draw. Default: all.
#'
#' @param legend  Where to put the legend: a keyword for
#'        [graphics::legend()], such as `"bottomright"` (the default), or
#'        `NULL` for none.
#'
#' @param col  The lines' colours, one per group (or estimator). Defaults to
#'        [grDevices::hcl.colors()]'s `"Dark 3"` palette.
#'
#' @param ...  Passed on to [graphics::plot.default()] (or
#'        [graphics::boxplot()]), such as `main`, `sub`, `xlab`, `ylab`,
#'        `xlim` or `ylim`. They replace the defaults made from `x`.
#'
#' @details
#' The title is "Species Accumulation Curve" (or "Accumulated Species Pool
#' Estimates"); the subtitle names the accumulator, such as "Exact (expected
#' over all orders)" or "Random (100 orders)" (or the orders and the
#' envelopes' level). The axes are "Samples" and "Features".
#'
#' @return `x`, invisibly.
#'
#' @export
#' @examples
#'     set.seed(1)
#'     x   <- matrix(rpois(30 * 40, rep(rexp(40, 1/2), each = 30)), 30, 40)
#'     grp <- rep(c('A', 'B'), each = 15)
#'
#'     plot(species_accumulation(x, groups = grp))
#'     plot(species_accumulation(x, 'random', permutations = 30), type = 'box')
#'     plot(species_pool_accumulation(x, permutations = 30))
plot.ecodive_species_accumulation <- function (
    x, type = 'curve', ci = 2, group = NULL, legend = 'bottomright',
    col = NULL, ... ) {

  pos  <- plot_legend_pos(legend)
  type <- sa_choice(type, c('curve', 'boxplot'), 'type')
  if (!is.numeric(ci) || length(ci) != 1 || is.na(ci) || ci < 0)
    stop('`ci` must be a single number of at least 0.', call. = FALSE)
  if (nrow(x) == 0)
    stop('`x` has no rows: there is nothing to draw.', call. = FALSE)

  acc  <- attr(x, 'accumulator', exact = TRUE)
  lab  <- sa_plot_labels(x)
  args <- list(...)
  grouped <- 'group' %in% names(x)
  lev  <- if (grouped) levels(x$group) else 'all'

  if (type == 'boxplot') {
    if (!identical(acc, 'random'))
      stop('`type = "boxplot"` needs `method = "random"`.', call. = FALSE)
    perm <- attr(x, 'richness_perm', exact = TRUE)
    g    <- sa_plot_group(group, lev)
    if (is.list(perm)) perm <- perm[[g]]
    colnames(perm) <- seq_len(ncol(perm))
    plot_do(
      graphics::boxplot, c(list(perm), args),
      list(
        main = lab$main, sub = lab$sub, xlab = lab$xlab, ylab = lab$ylab,
        col = if (is.null(col)) 'grey90' else col[[1]] ))
    return (invisible(x))
  }

  gi   <- if (grouped) as.integer(x$group) else rep(1L, nrow(x))
  k    <- length(lev)
  cols <- if (is.null(col)) plot_palette(k) else rep_len(col, k)
  sdv  <- ifelse(is.finite(x$sd), x$sd, 0)
  lo   <- x$richness - ci * sdv
  hi   <- x$richness + ci * sdv

  plot_do(
    graphics::plot.default, c(list(NA, NA), args),
    list(
      type = 'n',
      xlim = range(x$sites),
      ylim = range(c(x$richness, if (ci > 0) c(lo, hi)), finite = TRUE),
      main = lab$main, sub = lab$sub, xlab = lab$xlab, ylab = lab$ylab ))

  lwd <- plot_arg(args, 'lwd', 2)
  for (i in seq_len(k)) {
    j <- which(gi == i)   # every group has a sample, so a row
    if (ci > 0 && length(j) > 1 && any(sdv[j] > 0))
      graphics::polygon(
        c(x$sites[j], rev(x$sites[j])), c(lo[j], rev(hi[j])),
        col = grDevices::adjustcolor(cols[[i]], alpha.f = 0.2), border = NA )
    if (length(j) > 1) graphics::lines(x$sites[j], x$richness[j], col = cols[[i]], lwd = lwd)
    else               graphics::points(x$sites[j], x$richness[j], col = cols[[i]], pch = 19)
  }
  if (grouped) plot_legend(pos, lev, cols, NA, lty = 1)

  invisible(x)
}


#' @rdname plot.ecodive_species_accumulation
#' @export
plot.ecodive_species_pool_accumulation <- function (
    x, group = NULL, estimators = NULL, legend = 'bottomright',
    col = NULL, ... ) {

  pos <- plot_legend_pos(legend)
  if (nrow(x) == 0)
    stop('`x` has no rows: there is nothing to draw.', call. = FALSE)
  x0 <- x

  if ('group' %in% names(x)) {
    g <- sa_plot_group(group, levels(x$group))
    x <- x[as.integer(x$group) == g, , drop = FALSE]
  }
  have <- levels(x$estimator)
  if (is.null(estimators)) estimators <- have
  if (!is.character(estimators) || length(estimators) == 0 || !all(estimators %in% have))
    stop('`estimators` must be some of ', paste0('"', have, '"', collapse = ', '), '.', call. = FALSE)
  estimators <- unique(estimators)
  x <- x[as.character(x$estimator) %in% estimators, , drop = FALSE]
  if (nrow(x) == 0)
    stop('There are no rows to draw.', call. = FALSE)  # nocov: every group with rows has every estimator

  k    <- length(estimators)
  cols <- if (is.null(col)) plot_palette(k) else rep_len(col, k)
  args <- list(...)
  n_perm <- attr(x, 'n_perm', exact = TRUE)
  conf   <- attr(x, 'conf_level', exact = TRUE)

  plot_do(
    graphics::plot.default, c(list(NA, NA), args),
    list(
      type = 'n',
      xlim = range(x$sites),
      ylim = range(c(x$mean, x$lower, x$upper), finite = TRUE),
      main = 'Accumulated Species Pool Estimates',
      sub  = if (!is.null(n_perm))
               sprintf('Mean of %s orders; bands: %g%% of orders',
                       format(n_perm, scientific = FALSE), 100 * conf),
      xlab = 'Samples', ylab = 'Features' ))

  lwd <- plot_arg(args, 'lwd', 2)
  for (i in seq_len(k)) {
    j <- which(as.character(x$estimator) == estimators[[i]])
    b <- j[is.finite(x$lower[j]) & is.finite(x$upper[j])]
    if (length(b) > 1)
      graphics::polygon(
        c(x$sites[b], rev(x$sites[b])), c(x$lower[b], rev(x$upper[b])),
        col = grDevices::adjustcolor(cols[[i]], alpha.f = 0.15), border = NA )
    j <- j[is.finite(x$mean[j])]
    if (length(j) > 1) graphics::lines(x$sites[j], x$mean[j], col = cols[[i]], lwd = lwd)
    else if (length(j)) graphics::points(x$sites[j], x$mean[j], col = cols[[i]], pch = 19)
  }
  plot_legend(pos, estimators, cols, NA, lty = 1)

  invisible(x0)
}


# The position of `group` (a name or a number) among `lev`; the first by
# default.
sa_plot_group <- function (group, lev) {
  if (is.null(group)) return (1L)
  g <- if (is.numeric(group)) as.integer(group) else match(as.character(group), lev)
  if (length(g) != 1 || is.na(g) || g < 1 || g > length(lev))
    stop('`group` must be one of ', paste0('"', lev, '"', collapse = ', '),
         ', or its position.', call. = FALSE)
  g
}


# The default title, subtitle and axis labels of plot(species_accumulation()).
sa_plot_labels <- function (x) {
  acc    <- attr(x, 'accumulator', exact = TRUE)
  n_perm <- attr(x, 'n_perm', exact = TRUE)
  list(
    main = 'Species Accumulation Curve',
    sub  = switch(
      if (is.null(acc)) '' else acc,
      exact       = 'Exact (expected over all orders)',
      random      = sprintf('Random (%s order%s)', format(n_perm, scientific = FALSE),
                            if (identical(as.integer(n_perm), 1L)) '' else 's'),
      collector   = 'Collector',
      coleman     = 'Coleman',
      rarefaction = 'Rarefaction of pooled reads',
      NULL ),
    xlab = 'Samples',
    ylab = 'Features' )
}
