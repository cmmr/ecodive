# Copyright (c) 2026 ecodive authors
# Licensed under the MIT License: https://opensource.org/license/mit
#
# batch_conqur() and batch_conqur_tune(): ConQuR's conditional quantile
# regression batch correction (Ling et al. 2022), with src/batch_conqur.c,
# src/rq_simplex.c and src/cqr_simplex.c. Clean room (ConQuR is GPL-3):
# written from the paper, its supplement and ConQuR's documentation, with
# what they leave open settled from ConQuR 2.0's outputs and traced calls
# (plans/batch_correction.md, item 99).



#' ConQuR Batch Correction
#'
#' Removes batch effects from a count table by conditional quantile
#' regression (ConQuR; Ling et al. 2022), while keeping the effects of named
#' covariates. Each taxon's whole conditional distribution, its zeros
#' included, is aligned with the reference batch's: a logistic regression
#' models presence, quantile regressions model the non-zero counts, and each
#' count is moved to the same percentile of its batch-free distribution.
#' The corrected table is whole counts, and zeros can become non-zero (and
#' the reverse).
#'
#' @inheritParams batch_mmuphin
#'
#' @param counts  A table of counts (samples \eqn{\times} taxa: whole
#'        numbers, not negative), or any of the objects listed under
#'        **Input Types**.
#'
#' @param batch  The batch of each sample: one value per sample (matched to
#'        the samples by name when both are named), or the name of a column
#'        of `data`. At least two batches.
#'
#' @param ref_batch  The reference batch, which the others are aligned with
#'        (ConQuR's `batch_ref`). Default `NULL`: the first batch (the first
#'        level of a factor, else the smallest value), as the paper's
#'        "standard ConQuR" figures. ConQuR's authors advise choosing it
#'        deliberately, or with [batch_conqur_tune()].
#'
#' @param logistic_lasso  Fit presence by lasso logistic regression, with
#'        the penalty chosen by 10-fold cross-validation (`TRUE`), or by
#'        ordinary logistic regression (`FALSE`, the default). The lasso is
#'        used only for taxa present, and absent, in at least 9 samples.
#'
#' @param quantile_type  How the non-zero counts' quantiles are modelled:
#'        `"standard"` (the default): a quantile regression at each level of
#'        `taus`; `"lasso"`: L1-penalized quantile regressions;
#'        `"composite"`: composite quantile regression (the levels share
#'        their slopes; L1-penalized), which ConQuR's authors call
#'        aggressive.
#'
#' @param simple_match  Match each batch's empirical quantiles to the
#'        reference batch's, without regressions (and without the
#'        covariates). Default `FALSE`. With `TRUE`, `logistic_lasso`,
#'        `quantile_type`, `lambda_quantile` and `interpolate` are ignored.
#'
#' @param lambda_quantile  The penalty of the lasso and composite quantile
#'        regressions: `"2p/n"` (the default) or `"2p/logn"`, where p is the
#'        number of covariate and batch columns and n the number of non-zero
#'        counts.
#'
#' @param interpolate  Interpolate the conditional quantiles linearly
#'        between 0 and the quantile at \eqn{n^{-\delta}} above the
#'        zero-positive change point, where the regressions are least stable
#'        (ConQuR's `interplt`). Default `FALSE`.
#'
#' @param delta  The interpolation window's exponent, in (0, 0.5): a larger
#'        `delta` gives a narrower window. Default `0.4999`.
#'
#' @param taus  The quantile levels modelled, in (0, 1). Default `seq(0.005,
#'        0.995, by = 0.005)`. A finer grid is more precise.
#'
#' @param libsize  Model the library sizes (ConQuR's `ConQuR_libsize()`):
#'        presence depends on each sample's total, and the quantiles are
#'        those of the log relative abundances, so the corrected table keeps
#'        the samples' totals' between-batch differences. Default `FALSE`:
#'        library size differences between batches are removed as part of
#'        the batch effect.
#'
#' @param n_folds  The cross-validation folds of the logistic lasso.
#'        Default `10`, as ConQuR (glmnet's default).
#'
#' @param seed  Random seed (an integer) for the jitter added to the
#'        counts before their quantile regressions, and the logistic lasso's
#'        folds. Results are the same for any `cpus`. Default `0`.
#'
#' @return The corrected table: a dense numeric `matrix` of whole counts,
#'   of class `ecodive_batch`, in the orientation of `counts`, with its
#'   names. Attributes:
#'   \describe{
#'     \item{`method`}{`"conqur"`.}
#'     \item{`adjusted`}{A logical per taxon: `FALSE` for taxa returned
#'       unchanged (absent everywhere, or with no more non-zero counts than
#'       the model has columns; for the lasso, fewer than 2; or, with a
#'       warning, whose quantile regressions could not be solved).}
#'     \item{`ref_batch`}{The reference batch.}
#'     \item{`batch_means`, `batch_means_adjusted`}{Taxon \eqn{\times}
#'       batch matrices of the mean counts, before and after.}
#'     \item{`overall_means`}{Each taxon's mean count over all samples,
#'       before.}
#'   }
#'   See [batch_mmuphin()] for how the class behaves. ConQuR estimates no
#'   batch effect parameters, so `plot()` draws only the means.
#'
#' @details
#' **The model** (per taxon). Presence follows a logistic regression on the
#' covariates and the batch indicators (the reference batch the baseline).
#' The non-zero counts \eqn{Y} are jittered, \eqn{W = Y + U} with \eqn{U}
#' uniform on (0, 1) (Machado & Santos Silva 2005), and their quantiles are
#' linear in the same terms at each level \eqn{\tau} of `taus`. A sample's
#' conditional quantile function is 0 up to \eqn{1 - \hat\pi} (its absence
#' probability), and above it \eqn{\lceil \hat Q_W(\tau') - 1 \rceil} at the
#' level \eqn{\tau'} of `taus` nearest \eqn{(\tau - (1 - \hat\pi)) /
#' \hat\pi}. The batch-free function is the same with the sample moved to
#' the reference batch.
#'
#' **The matching.** A count is located on its own function: if the
#' function equals it at some levels, the corrected count is the rounded
#' mean of the batch-free function there; otherwise the batch-free value at
#' the highest level below it.
#'
#' **Which taxa.** Taxa need more non-zero counts than the model has
#' columns (intercept, covariates and batch indicators); others are
#' returned unchanged. The lasso and composite fits need 2. Batch and
#' covariate levels absent from a taxon's non-zero samples are left out of
#' its quantile regressions.
#'
#' **Which method.** ConQuR models each taxon's whole distribution without
#' parametric assumptions, so it suits zero-inflated, over-dispersed
#' microbiome counts, and its output is counts. Corrections can differ
#' between runs only through the jitter (`seed`). As with every batch
#' correction, covariates that differ between batches must be named in
#' `formula`, and corrected values are for exploration and pooled analyses
#' rather than for testing.
#'
#' @section Differences from ConQuR:
#'
#' `batch_conqur()` is a clean-room implementation of ConQuR 2.0's
#' `ConQuR()` and `ConQuR_libsize()` (Wodan Ling and Michael C. Wu; GPL-3):
#' written from the paper and ConQuR's documentation, and checked against
#' its outputs. Given ConQuR's own random draws, it reproduces its corrected
#' counts, except:
#'
#' * `counts` may be samples \eqn{\times} taxa or the transpose (`margin`)
#'   and any of ecodive's table types; covariates are a `formula` over
#'   `data` instead of a data frame; `ref_batch` defaults to the first
#'   batch.
#' * The jitter and the logistic lasso's folds come from ecodive's random
#'   number generator (`seed`), not R's, so results match ConQuR's only in
#'   distribution unless its draws are supplied.
#' * The quantile regressions are solved exactly by a simplex method.
#'   Where a regression's solution is not unique (quantreg warns "Solution
#'   may be nonunique"), the solution chosen can differ from quantreg's,
#'   equally optimal; in the fixture, 0.4% of counts differ for that reason.
#' * The lasso quantile regressions are solved exactly; quantreg's
#'   interior-point `rq.fit.lasso()` stops short of the optimum in many
#'   fits, so `quantile_type = "lasso"` agrees with ConQuR in distribution
#'   rather than count by count.
#' * The composite quantile regression is solved exactly as a linear
#'   program (in a fraction of the time); ConQuR's cqrReg uses coordinate
#'   descent, which stops short of the optimum.
#' * The logistic lasso is ecodive's own coordinate descent (glmnet's
#'   conventions: 100 penalties, its early stop, the CV deviance, the
#'   penalty with the smallest error, refitted), solved to convergence.
#' * With `libsize = TRUE` the counts are not jittered, so their quantile
#'   regressions often have many optimal solutions, and the corrected
#'   counts agree with ConQuR's in distribution (12% to 21% of counts
#'   differ in the fixtures). Given ConQuR's own regression coefficients,
#'   0.5% differ: a quantile equal to a count up to rounding is matched as
#'   equal here (to 1e-8, relative), where ConQuR compares exactly.
#' * Factor levels that are absent from a taxon's non-zero samples, and
#'   covariates collinear there, are left out of its quantile regressions.
#' * Errors are ecodive's; nothing is printed.
#'
#' **Same names in other packages:** none. ConQuR's own functions are
#' `ConQuR()` and `ConQuR_libsize()`.
#'
#' @inheritSection documentation Input Types
#'
#' @references
#' Ling, W., Lu, J., Zhao, N., Lulla, A., Plantinga, A. M., Fu, W., Zhang,
#' A., Liu, H., Song, H., Li, Z., Chen, J., Randolph, T. W., Koay, W. L. A.,
#' White, J. R., Launer, L. J., Fodor, A. A., Meyer, K. A., & Wu, M. C.
#' (2022). Batch effects removal for microbiome data via conditional
#' quantile regression. *Nature Communications*, 13, 5418.
#' \doi{10.1038/s41467-022-33071-9}
#'
#' Koenker, R., & Bassett, G. (1978). Regression quantiles.
#' *Econometrica*, 46, 33–50. \doi{10.2307/1913643}
#'
#' Machado, J. A. F., & Santos Silva, J. M. C. (2005). Quantiles for counts.
#' *Journal of the American Statistical Association*, 100, 1226–1237.
#' \doi{10.1198/016214505000000330}
#'
#' Zou, H., & Yuan, M. (2008). Composite quantile regression and the oracle
#' model selection theory. *The Annals of Statistics*, 36, 1108–1126.
#' \doi{10.1214/07-AOS507}
#'
#' @seealso [batch_conqur_tune()]; [batch_correct()]; [batch_mmuphin()],
#'   [batch_combat_seq()]; [plot.ecodive_batch()].
#'
#' @export
#' @examples
#'     # Three batches of 20 samples; batch b2 reads ten taxa 3x higher.
#'     set.seed(1)
#'     counts <- matrix(
#'       rnbinom(60 * 30, mu = 20, size = 1), 60, 30,
#'       dimnames = list(paste0('S', 1:60), paste0('T', 1:30)) )
#'     batch <- rep(c('b1', 'b2', 'b3'), each = 20)
#'     counts[21:40, 1:10] <- counts[21:40, 1:10] * 3
#'
#'     x <- batch_conqur(counts, batch, taus = seq(0.05, 0.95, by = 0.05))
#'     x
#'
#'     # Batch's share of the variation, before and after.
#'     permanova(bray(counts), batch)$statistic
#'     permanova(bray(x), batch)$statistic
#'
#'     plot(x)
batch_conqur <- function (
    counts, batch, formula = NULL, data = NULL, ref_batch = NULL,
    margin = 1L, logistic_lasso = FALSE, quantile_type = 'standard',
    simple_match = FALSE, lambda_quantile = '2p/n', interpolate = FALSE,
    delta = 0.4999, taus = seq(0.005, 0.995, by = 0.005), libsize = FALSE,
    n_folds = 10L, seed = 0L, cpus = n_cpus() ) {

  if (missing(batch)) batch <- NULL
  info <- batch_input()
  conqur_counts(info)
  validate_seed()
  design <- batch_design(batch, formula, data, info, min_size = 1L)
  opts   <- conqur_options(
    design, ref_batch, logistic_lasso, quantile_type, simple_match,
    lambda_quantile, interpolate, delta, taus, libsize, n_folds )

  res <- conqur_core(info, design, opts, seed, cpus)
  conqur_result(res, info, design, opts)
}



#' Tune ConQuR's Fitting Strategy
#'
#' Chooses [batch_conqur()]'s reference batch and fitting strategy, as
#' ConQuR's `Tune_ConQuR()`: for each candidate reference batch, the taxa
#' are split into bands by prevalence (the share of samples where they are
#' present), and in each band every candidate strategy is run on the band's
#' taxa; the band keeps the strategy (or the original counts) whose
#' corrected taxa have the smallest PERMANOVA \eqn{R^2} of batch (on
#' Bray-Curtis dissimilarities). The reference batch whose combined table
#' has the smallest \eqn{R^2} is chosen.
#'
#' @inheritParams batch_conqur
#'
#' @param ref_batch  The candidate reference batches (ConQuR's
#'        `batch_ref_pool`). Default `NULL`: every batch.
#'
#' @param logistic_lasso,quantile_type,simple_match,lambda_quantile,interpolate
#'        The candidate values of [batch_conqur()]'s arguments (ConQuR's
#'        `*_pool` arguments). Every combination is tried, except that
#'        `lambda_quantile` only varies the lasso and composite fits, and
#'        `simple_match = TRUE` is one candidate. Defaults: `FALSE`,
#'        `c("standard", "lasso")`, `c(FALSE, TRUE)`, `"2p/n"`, `FALSE`.
#'
#' @param prevalence  A numeric vector of increasing band edges between 0 and 1:
#'        taxa with a prevalence in (edge, next edge] (the first band
#'        includes its lower edge) are tuned together. Default `seq(0, 1, by
#'        = 0.1)`, ConQuR's `cutoff = 0.1` over `frequencyL = 0` to
#'        `frequencyU = 1`. Taxa outside the edges are corrected with the
#'        standard strategy.
#'
#' @return The corrected table of the chosen reference batch and
#'   strategies, as [batch_conqur()]'s (method `"conqur"`), with two more
#'   attributes:
#'   \describe{
#'     \item{`strategies`}{A data frame with a row per band: `band`
#'       (prevalence range), `taxa` (how many), `strategy` (`"original"`,
#'       `"simple_match"`, or the regressions, such as
#'       `"standard"` or `"logistic lasso + lasso (2p/n), interpolated"`),
#'       `r_squared` (its batch \eqn{R^2}) and `r_squared_original`.}
#'     \item{`r_squared`}{Per candidate reference batch, the combined
#'       table's batch \eqn{R^2}.}
#'   }
#'
#' @details
#' Every candidate is a full [batch_conqur()] run on the band's taxa, so
#' tuning costs the number of reference batches times the number of
#' strategies. Each \eqn{R^2} uses the samples with any count in the table
#' scored.
#'
#' @section Differences from ConQuR:
#'
#' As [batch_conqur()]'s, plus: the taxa keep their order (ConQuR's
#' `Tune_ConQuR()` returns them grouped by band); band edges are given
#' directly (`prevalence`) rather than by `frequencyL`, `frequencyU` and
#' `cutoff`; the \eqn{R^2} is [permanova()]'s; the strategies are returned
#' as a data frame.
#'
#' @references
#' Ling, W., Lu, J., Zhao, N., Lulla, A., Plantinga, A. M., Fu, W., Zhang,
#' A., Liu, H., Song, H., Li, Z., Chen, J., Randolph, T. W., Koay, W. L. A.,
#' White, J. R., Launer, L. J., Fodor, A. A., Meyer, K. A., & Wu, M. C.
#' (2022). Batch effects removal for microbiome data via conditional
#' quantile regression. *Nature Communications*, 13, 5418.
#' \doi{10.1038/s41467-022-33071-9}
#'
#' @seealso [batch_conqur()]
#'
#' @export
#' @examples
#'     set.seed(1)
#'     counts <- matrix(
#'       rnbinom(60 * 30, mu = 20, size = 1), 60, 30,
#'       dimnames = list(paste0('S', 1:60), paste0('T', 1:30)) )
#'     batch <- rep(c('b1', 'b2', 'b3'), each = 20)
#'     counts[21:40, 1:10] <- counts[21:40, 1:10] * 3
#'
#'     x <- batch_conqur_tune(
#'       counts, batch, ref_batch = c('b1', 'b2'),
#'       prevalence = c(0, 0.5, 1), taus = seq(0.05, 0.95, by = 0.05) )
#'     attr(x, 'strategies')
batch_conqur_tune <- function (
    counts, batch, formula = NULL, data = NULL, ref_batch = NULL,
    margin = 1L, logistic_lasso = FALSE,
    quantile_type = c('standard', 'lasso'), simple_match = c(FALSE, TRUE),
    lambda_quantile = '2p/n', interpolate = FALSE,
    prevalence = seq(0, 1, by = 0.1), delta = 0.4999,
    taus = seq(0.005, 0.995, by = 0.005), libsize = FALSE, n_folds = 10L,
    seed = 0L, cpus = n_cpus() ) {

  if (missing(batch)) batch <- NULL
  info <- batch_input()
  conqur_counts(info)
  validate_seed()
  design <- batch_design(batch, formula, data, info, min_size = 1L)
  lev    <- design$levels

  refs <- if (is.null(ref_batch)) lev else {
    if (!is.atomic(ref_batch) || !length(ref_batch) || anyNA(ref_batch) ||
        !all(as.character(ref_batch) %in% lev))
      stop('`ref_batch` must be one or more of the batches: ', name_list(lev), '.', call. = FALSE)
    unique(as.character(ref_batch))
  }

  flag_set <- function (v, arg) {
    if (!is.logical(v) || !length(v) || anyNA(v))
      stop('`', arg, '` must be TRUE, FALSE, or both.', call. = FALSE)
    unique(v)
  }
  ll  <- flag_set(logistic_lasso, 'logistic_lasso')
  sm  <- flag_set(simple_match, 'simple_match')
  itp <- flag_set(interpolate, 'interpolate')
  if (!is.character(quantile_type) || !length(quantile_type) || anyNA(quantile_type) ||
      !all(quantile_type %in% c('standard', 'lasso', 'composite')))
    stop('`quantile_type` must be one or more of "standard", "lasso" and "composite".', call. = FALSE)
  if (!is.character(lambda_quantile) || !length(lambda_quantile) || anyNA(lambda_quantile) ||
      !all(lambda_quantile %in% c('2p/n', '2p/logn')))
    stop('`lambda_quantile` must be one or both of "2p/n" and "2p/logn".', call. = FALSE)
  if (!is.numeric(prevalence) || length(prevalence) < 2 || anyNA(prevalence) ||
      any(prevalence < 0 | prevalence > 1) || any(diff(prevalence) <= 0))
    stop('`prevalence` must be two or more increasing values in [0, 1].', call. = FALSE)

  # The candidate strategies.
  cands <- list()
  if (any(!sm))
    for (l in ll) for (qt in unique(quantile_type)) for (it in itp)
      for (lq in if (qt == 'standard') '2p/n' else unique(lambda_quantile))
        cands[[length(cands) + 1L]] <- list(
          logistic_lasso = l, quantile_type = qt, simple_match = FALSE,
          lambda_quantile = lq, interpolate = it )
  if (any(sm))
    cands[[length(cands) + 1L]] <- list(
      logistic_lasso = FALSE, quantile_type = 'standard', simple_match = TRUE,
      lambda_quantile = '2p/n', interpolate = FALSE )

  # Prevalence bands of the taxa.
  pres <- conqur_presence(info)
  J    <- info$D
  band <- findInterval(pres, prevalence, left.open = TRUE, rightmost.closed = FALSE)
  band[pres == prevalence[[1]]] <- 1L
  band[band >= length(prevalence)] <- 0L
  bands <- sort(unique(band[band > 0]))
  labs  <- sprintf('%g-%g', prevalence[-length(prevalence)], prevalence[-1])

  # R^2 of batch for a corrected sub-table (samples x taxa, dense).
  r2 <- function (tab) {
    keep <- rowSums(tab) > 0
    g <- design$batch[keep]
    if (sum(keep) < 3 || nlevels(droplevels(g)) < 2) return (NA_real_)
    unname(permanova(bray(tab[keep, , drop = FALSE], cpus = cpus), g, permutations = 0, cpus = cpus)$r2[[1]])
  }

  orig <- conqur_dense(info)       # samples x taxa
  best_tab <- NULL; best_r2 <- Inf; best_ref <- NULL; best_strat <- NULL
  r2_refs  <- stats::setNames(numeric(length(refs)), refs)

  for (rb in refs) {
    tab   <- orig
    strat <- data.frame(
      band = labs[bands], taxa = tabulate(band, length(labs))[bands],
      strategy = 'original', r_squared = NA_real_, r_squared_original = NA_real_,
      stringsAsFactors = FALSE )
    for (bi in seq_along(bands)) {
      cols <- which(band == bands[[bi]])
      sub  <- orig[, cols, drop = FALSE]
      r0   <- r2(sub)
      strat$r_squared_original[[bi]] <- r0
      best <- r0; pick <- 'original'; pick_tab <- sub
      for (cd in cands) {
        o  <- conqur_options(design, rb, cd$logistic_lasso, cd$quantile_type,
                             cd$simple_match, cd$lambda_quantile, cd$interpolate,
                             delta, taus, libsize, n_folds)
        si <- conqur_subinfo(info, cols)
        out <- conqur_core(si, design, o, seed, cpus)$adjusted
        ri <- r2(out)
        if (!is.na(ri) && (is.na(best) || ri < best)) {
          best <- ri; pick <- conqur_label(cd); pick_tab <- out
        }
      }
      strat$strategy[[bi]]  <- pick
      strat$r_squared[[bi]] <- best
      tab[, cols] <- pick_tab
    }
    # Taxa outside the bands: the standard strategy.
    out_cols <- which(band == 0L)
    if (length(out_cols)) {
      o <- conqur_options(design, rb, FALSE, 'standard', FALSE, '2p/n', FALSE,
                          delta, taus, libsize, n_folds)
      tab[, out_cols] <- conqur_core(conqur_subinfo(info, out_cols), design, o, seed, cpus)$adjusted
    }
    rr <- r2(tab)
    r2_refs[[rb]] <- rr
    if (is.null(best_tab) || (!is.na(rr) && rr < best_r2)) {
      best_tab <- tab; best_r2 <- rr; best_ref <- rb; best_strat <- strat
    }
  }

  o <- conqur_options(design, best_ref, FALSE, 'standard', FALSE, '2p/n',
                      FALSE, delta, taus, libsize, n_folds)
  res <- list(adjusted = best_tab, fitted = rep(TRUE, J))
  rownames(best_strat) <- NULL
  out <- conqur_result(res, info, design, o)
  attr(out, 'strategies') <- best_strat
  attr(out, 'r_squared')  <- r2_refs
  out
}



#------------------------------------------------------------------------------
# Internals.
#------------------------------------------------------------------------------

# Counts must be whole numbers.
conqur_counts <- function (info) {
  if (any(info$vals != round(info$vals)))
    stop('`counts` must be whole numbers: ConQuR models counts.', call. = FALSE)
}


# Checks and settles the options.
conqur_options <- function (
    design, ref_batch, logistic_lasso, quantile_type, simple_match,
    lambda_quantile, interpolate, delta, taus, libsize, n_folds ) {

  lev <- design$levels
  ref <- 1L
  if (!is.null(ref_batch)) {
    if (!is.atomic(ref_batch) || length(ref_batch) != 1 || is.na(ref_batch) ||
        !as.character(ref_batch) %in% lev)
      stop('`ref_batch` must be one of the batches: ', name_list(lev), '.', call. = FALSE)
    ref <- match(as.character(ref_batch), lev)
  }

  logistic_lasso <- batch_flag(logistic_lasso, 'logistic_lasso')
  simple_match   <- batch_flag(simple_match, 'simple_match')
  interpolate    <- batch_flag(interpolate, 'interpolate')
  libsize        <- batch_flag(libsize, 'libsize')

  if (!is.character(quantile_type) || length(quantile_type) != 1 || is.na(quantile_type) ||
      !quantile_type %in% c('standard', 'lasso', 'composite'))
    stop('`quantile_type` must be "standard", "lasso" or "composite".', call. = FALSE)
  if (!is.character(lambda_quantile) || length(lambda_quantile) != 1 || is.na(lambda_quantile) ||
      !lambda_quantile %in% c('2p/n', '2p/logn'))
    stop('`lambda_quantile` must be "2p/n" or "2p/logn".', call. = FALSE)
  if (!is.numeric(delta) || length(delta) != 1 || is.na(delta) || !(delta > 0 && delta < 0.5))
    stop('`delta` must be a single number in (0, 0.5).', call. = FALSE)
  if (!is.numeric(taus) || !length(taus) || anyNA(taus) || any(taus <= 0 | taus >= 1))
    stop('`taus` must be quantile levels in (0, 1).', call. = FALSE)
  taus <- sort(unique(as.double(taus)))
  if (!is.numeric(n_folds) || length(n_folds) != 1 || is.na(n_folds) ||
      n_folds < 3 || n_folds %% 1 != 0)
    stop('`n_folds` must be a whole number, 3 or more.', call. = FALSE)

  list(
    ref = ref, ref_batch = lev[[ref]], logistic_lasso = logistic_lasso,
    quantile_type = quantile_type, simple_match = simple_match,
    lambda_kind = as.integer(lambda_quantile == '2p/logn'),
    interpolate = interpolate, delta = as.double(delta), taus = taus,
    libsize = libsize, n_folds = as.integer(n_folds) )
}


# The strategy's label for batch_conqur_tune().
conqur_label <- function (cd) {
  if (cd$simple_match) return ('simple_match')
  s <- cd$quantile_type
  if (cd$quantile_type != 'standard') s <- sprintf('%s (%s)', s, cd$lambda_quantile)
  if (cd$logistic_lasso) s <- paste('logistic lasso +', s)
  if (cd$interpolate) s <- paste0(s, ', interpolated')
  s
}


# Each taxon's prevalence (share of samples with a count).
conqur_presence <- function (info) {
  y <- conqur_dense(info)
  colMeans(y > 0)
}


# The table as a dense samples x taxa matrix (no dimnames).
conqur_dense <- function (info) {
  m <- info$counts
  pkg <- get_matrix_package(m)
  m <- switch(pkg, base = m, slam = as.matrix(m), Matrix = as.matrix(m))
  if (info$margin == 2L) m <- t(m)
  m <- unname(m)
  storage.mode(m) <- 'double'
  m
}


# batch_input()'s result for a subset of taxa (as a dense table).
conqur_subinfo <- function (info, cols) {
  y <- conqur_dense(info)[, cols, drop = FALSE]
  list(
    counts = y, margin = 1L, n = info$n, D = length(cols), labels = info$labels,
    features = if (!is.null(info$features)) info$features[cols],
    dn = list(info$labels, if (!is.null(info$features)) info$features[cols]),
    vals = as.vector(y), sparse = FALSE )
}


# The design for the regressions: intercept, covariates, batch indicators
# (the reference the baseline).
conqur_design <- function (design, ref) {
  n   <- length(design$codes)
  B   <- length(design$levels)
  oth <- setdiff(seq_len(B), ref)
  bm  <- matrix(0, n, length(oth))
  for (k in seq_along(oth)) bm[design$codes == oth[[k]] - 1L, k] <- 1
  X <- cbind(1, design$mod, bm)
  storage.mode(X) <- 'double'
  list(X = unname(X), bcol = ncol(X) - length(oth) + seq_along(oth))
}


#------------------------------------------------------------------------------
# The correction (tests pass ConQuR's own draws as `draws`: list(U = per
# taxon jitter, folds = per taxon logistic lasso folds)).
#------------------------------------------------------------------------------
conqur_core <- function (info, design, opts, seed, cpus, draws = NULL) {

  n  <- info$n
  J  <- info$D
  K  <- length(opts$taus)
  ds <- conqur_design(design, opts$ref)
  X  <- ds$X
  P  <- ncol(X)
  L  <- NULL

  pio <- pic <- matrix(0, n, J)
  qt  <- if (opts$simple_match) -1L else match(opts$quantile_type, c('standard', 'lasso', 'composite')) - 1L
  Zl <- Zlc <- NULL

  if (!opts$simple_match) {
    y   <- conqur_dense(info)
    nnz <- colSums(y > 0)
    if (opts$libsize) L <- rowSums(y)

    # The logistic design (with the library sizes for libsize).
    XL  <- if (opts$libsize) cbind(X, L) else X
    XLc <- XL
    XLc[, ds$bcol] <- 0

    need  <- if (qt == 1L) nnz >= 2 else nnz > P
    lasso <- opts$logistic_lasso & need & pmin(nnz, n - nnz) >= 9
    if (any(lasso)) {
      Z  <- XL[, -1, drop = FALSE]
      ce <- colMeans(Z)
      sc <- apply(Z, 2, stats::sd)
      ok <- sc > 0
      Zl  <- scale(Z[, ok, drop = FALSE], ce[ok], sc[ok])
      Zlc <- scale(XLc[, -1, drop = FALSE][, ok, drop = FALSE], ce[ok], sc[ok])
      attributes(Zl) <- list(dim = dim(Zl)); attributes(Zlc) <- list(dim = dim(Zlc))
      pio[, lasso] <- NaN
    }
    fam <- stats::binomial()
    for (j in which(need & !lasso)) {
      fit <- suppressWarnings(stats::glm.fit(XL, as.double(y[, j] > 0), family = fam))
      b <- fit$coefficients
      b[is.na(b)] <- 0
      pio[, j] <- fam$linkinv(drop(XL %*% b))
      pic[, j] <- fam$linkinv(drop(XLc %*% b))
    }
  }

  hookU <- hookF <- NULL
  if (!is.null(draws)) {
    hookU <- lapply(draws$U, as.double)
    hookF <- lapply(draws$folds, as.integer)
  }

  opt_vec <- c(qt, opts$interpolate, opts$libsize, opts$lambda_kind, seed, opts$n_folds)
  res <- .Call(
    C_batch_conqur, info$counts, info$margin, X, as.integer(ds$bcol),
    c(FALSE, rep(TRUE, P - 1L)), opts$taus, pio, pic, Zl, Zlc,
    as.double(opt_vec), opts$delta, L, hookU, hookF, cpus )
  if (res$status > 0L)  # nocov start
    warning(
      res$status, ' taxa left unchanged: their quantile regressions could not be solved.',
      call. = FALSE )  # nocov end
  res
}


# The result: the corrected table with batch_result()'s attributes.
conqur_result <- function (res, info, design, opts) {
  out <- res$adjusted
  D   <- info$D
  B   <- length(design$levels)
  lev <- design$levels
  m0 <- m1 <- matrix(NA_real_, D, B)
  y  <- conqur_dense(info)
  for (b in seq_len(B)) {
    s <- design$codes == b - 1L
    m0[, b] <- colMeans(y[s, , drop = FALSE])
    m1[, b] <- colMeans(out[s, , drop = FALSE])
  }
  r <- list(
    adjusted = out, means_before = m0, means_after = m1,
    overall = colMeans(y) )
  batch_result(
    r, info, design, 'conqur', res$fitted == 1L,
    attrs = list(ref_batch = opts$ref_batch) )
}
