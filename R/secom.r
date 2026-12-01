# Copyright (c) 2026 ecodive authors
# Licensed under the MIT License: https://opensource.org/license/mit
#
# SECOM (Lin, Eggesbo & Peddada 2022): an R and C port (src/secom.c) of
# .s_diff_est(), .abn_est(), .sparse_linear(), .sparse_dist(),
# secom_linear() and secom_dist() from the R package ANCOMBC 2.4.0. ANCOMBC's
# notice:
#
#   ANCOMBC: Copyright (c) Huang Lin.
#   Licensed under the Artistic License 2.0. The full text of the license
#   is in inst/COPYRIGHTS, and at
#   https://opensource.org/license/artistic-2-0.
#
#   This file is a modified version of that code (Artistic License 2.0,
#   section 4): restructured for ecodive (threaded C, PCG splits and
#   permutations, Huo & Szekely's fast distance covariance, clean-room
#   replacements for Hmisc's rcorr(), DescTools's
#   Winsorize() and energy's dcor() and dcor.test()), distributed as part of
#   the package ecodive, which is not ANCOMBC and doesn't prevent ANCOMBC
#   from being installed. See plans/secom.md, and the "Differences from
#   ANCOMBC" section below.



#' SECOM: Bias-Corrected Correlations
#'
#' Estimates the correlations between the features of a count table after
#' removing the biases that sequencing puts into their abundances, with
#' SECOM (Lin, Eggesbø & Peddada 2022). `secom_pearson()` and
#' `secom_spearman()` estimate linear and rank correlations, sparsified by a
#' cross-validated threshold; `secom_distance()` estimates distance
#' correlations, which detect any kind of dependence, with permutation
#' p-values.
#'
#' @inheritParams documentation
#'
#' @param counts  A numeric matrix of counts (samples \eqn{\times}
#'        features), or any of the objects listed under **Input Types**.
#'        Correlations are taken between the **features** (the columns when
#'        `margin = 1`), and need at least 2 features and 3 samples. Filter
#'        rare features and shallow samples first (see **Filtering**).
#'
#' @param pseudocount  Added to every count of `counts` before the logs are
#'        taken. The default, `0`, treats zeros as **missing values**, as
#'        SECOM does: each pair of features is then correlated over the
#'        samples where both are present. A positive value keeps every
#'        sample. The sample biases are always estimated with zeros as
#'        missing values.
#'
#' @param bias_counts  The table to estimate the sample biases from: `NULL`
#'        (the default) for `counts` itself, or a table of the same samples
#'        (matched by name when both have names, else in the same order)
#'        with other features, read with the same `margin`. SECOM's
#'        estimate is consistent only with many features (more than 50;
#'        fewer give a warning), so correlations between, say, genera are
#'        best corrected with biases estimated from the ASVs they were
#'        summed from (ANCOMBC's `data`, versus its `aggregate_data`).
#'
#' @param winsorize  The lower and upper quantiles at which each feature's
#'        bias-corrected values are clamped before the correlations are
#'        taken, to limit the influence of outliers. Default `c(0.05,
#'        0.95)`; `c(0, 1)` clamps nothing.
#'
#' @param max_bias_corr  A pair of features whose values **both** correlate
#'        with the sample biases by more than this gets correlation 0 and
#'        p-value 1: such features have very small variances, and their
#'        correlation would be an artefact of the bias correction. Default
#'        `0.5`; `Inf` turns the filter off.
#'
#' @param n_thresholds  `secom_pearson()` and `secom_spearman()`: how many
#'        thresholds the cross-validation tries, evenly spaced from 0 to the
#'        largest absolute correlation below 1. Default `100L`.
#'
#' @param n_splits  `secom_pearson()` and `secom_spearman()`: how many
#'        random splits of the samples the cross-validation averages over.
#'        Default `10L`.
#'
#' @param permutations  `secom_distance()`: how many permutations to test
#'        each pair's distance correlation with; `0L` for no p-values.
#'        Default `1000L`. See **Cost**.
#'
#' @param seed  An integer seed for the cross-validation splits and the
#'        permutations. The same `seed` gives the same results, for any
#'        number of `cpus`.
#'
#' @param clust  Whether and how to cluster the features (rows and columns)
#'        of the result, as for [vlr()] (see [beta_div()]'s `clust`). The
#'        correlations are clustered as the dissimilarities \eqn{1 - r}.
#'
#' @return A `dist` object **over the features** (the packed lower
#'   triangle, as [sparcc()] returns), labelled with the feature names, of
#'   class `c("ecodive_dist", "dist")`. It holds every pair's correlation
#'   (Pearson's \eqn{r}, Spearman's \eqn{\rho}, or the distance correlation,
#'   from 0 to 1), unthresholded, with the false-positive filter applied:
#'   ANCOMBC's `corr` or `dcorr`. Pairs with fewer than 2 samples in common
#'   are 0 (p-value 1), pairs with exactly 2 are \eqn{\pm 1} (p-value 0, as
#'   ANCOMBC: see the warning about pairs with few samples), and pairs where
#'   a feature is constant on their common samples are `NA` (p-value 1;
#'   distance correlation 0). Besides
#'   `dist`'s `Size`, `Labels`, `Diag` and `Upper`, its attributes are:
#'
#'   * `method`: `"secom_pearson"`, `"secom_spearman"` or
#'     `"secom_distance"`.
#'   * `n_samples`: the number of samples.
#'   * `bias`: the estimated sample biases \eqn{\hat{s}_i}, named by sample.
#'   * `threshold`: `secom_pearson()` and `secom_spearman()`: the
#'     cross-validated threshold (ANCOMBC's `thresh_opt`). The sparse
#'     estimate keeps the correlations **above** it in absolute value, as
#'     [assoc_network()] and [assoc_pairs()] do by default.
#'   * `thresholds`, `cv_error`: the thresholds tried, and each one's mean
#'     cross-validation error (ANCOMBC's `thresh_grid` and `cv_error`).
#'   * `p_value`: one p-value per pair, **parallel to the triangle** (same
#'     length and order: `p_value[k]` belongs to `x[k]`); Pearson's and
#'     Spearman's from the \eqn{t} distribution with \eqn{n_{ij} - 2}
#'     degrees of freedom, distance correlation's from permutations (absent
#'     with `permutations = 0`). Not adjusted for testing every pair.
#'   * `n_pairs`: each pair's number of samples in common (where neither
#'     is missing), parallel to the triangle (ANCOMBC's `mat_cooccur`).
#'     [assoc_network_diff()] uses it for Fisher's \eqn{z}.
#'   * `display`: the title for plots and printing, and the `clust` it was
#'     made with (see [ecodive_display]).
#'   * `order`: with `clust`, each feature's position in the input.
#'
#'   The correlations are a **similarity** in a `dist` container: they must
#'   not be given as `dm` to an ordination or test.
#'
#' @details
#' **Two biases.** The counts of feature \eqn{j} in sample \eqn{i} reflect
#' its absolute abundance \eqn{a_{ij}} times a sampling fraction
#' \eqn{c_i} that differs between samples (the share of the ecosystem
#' that ended up sequenced), and a sequencing efficiency \eqn{e_j} that
#' differs between features. On the log scale, \eqn{\log O_{ij} = \log
#' a_{ij} + \log c_i + \log e_j}: the sample bias \eqn{\log c_i} is common
#' to every feature of a sample, so it makes every pair of features look
#' positively correlated (Lin et al. 2022, Fig. 1), however they are
#' related in the ecosystem. The feature bias is a constant per feature and
#' drops out when each feature is centred. SECOM estimates the sample
#' biases, removes them, and correlates what is left:
#'
#' 1. Each feature's logs (zeros are missing values) are centred over the
#'    samples, and \eqn{\hat{s}_i} is a weighted mean of sample \eqn{i}'s
#'    centred logs, each feature weighted by the inverse of its variance
#'    (features with fewer than 2 values, or none that differ, are left
#'    out). This needs many features, from `bias_counts`.
#' 2. The bias-corrected abundances are \eqn{\hat{y}_{ij} = (o_{ij} -
#'    \bar{o}_{\cdot j}) - \hat{s}_i}, with \eqn{o = \log(}`counts +
#'    pseudocount`\eqn{)}.
#' 3. Each feature's \eqn{\hat{y}} are winsorised at its `winsorize`
#'    quantiles (type 7, over its non-missing values).
#' 4. Each pair is correlated over the samples where both are present, and
#'    the false-positive filter (`max_bias_corr`, computed on the
#'    unwinsorised \eqn{\hat{y}}) is applied.
#'
#' **Three estimators.** The paper names three; each is a result of these
#' functions with [assoc_network()] (or [assoc_pairs()]) applied:
#'
#' * **SECOM (Pearson1)**: `assoc_network(secom_pearson(x))`. Hard
#'   thresholding: the correlations whose absolute value is above the
#'   cross-validated `threshold`. The threshold minimises the Frobenius
#'   distance between the thresholded correlations of a random training
#'   set of \eqn{n - \lfloor n/\log n \rfloor} samples and the correlations
#'   of the other samples, averaged over `n_splits` splits.
#' * **SECOM (Pearson2)**: `assoc_network(secom_pearson(x), threshold = 0,
#'   alpha = 0.005, p_adjust = "none")`. The correlations with p-values of
#'   at most 0.005 (ANCOMBC's `max_p`).
#' * **SECOM (Distance)**: `assoc_network(secom_distance(x), threshold = 0,
#'   alpha = 0.005, p_adjust = "none")`. Distance correlation detects any
#'   kind of dependence, not only a linear one, and is 0 only for
#'   independent features (in the population). It is never negative.
#'
#' `secom_spearman()` is Pearson1 and Pearson2 on ranks (the paper's
#' Theorem 2): each pair's values are ranked over the samples they share.
#'
#' **Filtering.** SECOM is meant for features that are present in many
#' samples, and samples with enough reads. ANCOMBC first keeps the features
#' present in at least half the samples (`prv_cut = 0.5`), then the samples
#' with at least 1,000 reads over those features (`lib_cut = 1000`); do the
#' same before calling these functions:
#'
#' ```
#' x <- x[, colMeans(x > 0) >= 0.5, drop = FALSE]
#' x <- x[rowSums(x) >= 1000, , drop = FALSE]
#' ```
#'
#' A warning is given when a pair of features has fewer than 10 samples in
#' common, or a feature fewer than 10 non-zero samples: their correlations
#' are unstable.
#'
#' @section Cost:
#'   `secom_pearson()` and `secom_spearman()` correlate every pair once on
#'   all the samples, and twice for each of `n_splits` splits: about
#'   \eqn{(2 \times} `n_splits` \eqn{+ 1) D^2 n / 2} operations for
#'   \eqn{D} features and \eqn{n} samples (Spearman's take about twice
#'   as long: each feature is sorted once per split, and each pair's ranks
#'   are read from those orders). `secom_distance()` computes each
#'   pair's distance covariance, and again for each permutation, with Huo &
#'   Székely's (2016) \eqn{O(m \log m)} algorithm, for \eqn{m} samples in
#'   common (directly, in \eqn{O(m^2)}, when \eqn{m < 60}, where that is
#'   faster): about \eqn{D^2 / 2 \times} `permutations` \eqn{\times}
#'   \eqn{30 m \log_2 m} operations, half a minute on one thread for 105
#'   features and 188 samples with 1,000 permutations, and \eqn{O(n)} memory
#'   per thread. The pairs are spread over `cpus` threads.
#'
#' @section Differences from ANCOMBC:
#'   These functions are a port of ANCOMBC's `secom_linear()` and
#'   `secom_dist()` (version 2.4.0), and give the same estimates. The
#'   differences:
#'
#'   * **No filtering:** `prv_cut` and `lib_cut` are not offered; filter
#'     first (see **Filtering**). Nor are `tax_level` (aggregate the table
#'     yourself, and give the finer one as `bias_counts`), several
#'     ecosystems in one call, `soft` thresholding, or the hard threshold
#'     and p-value cut-off (`thresh_hard`, `max_p`), which are
#'     [assoc_network()]'s `threshold` and `alpha`.
#'   * **One function per estimator:** `secom_linear(method = "pearson")`
#'     is `secom_pearson()`, `method = "spearman"` is `secom_spearman()`,
#'     and `secom_dist()` is `secom_distance()`. The thresholded and
#'     filtered matrices (`corr_th`, `corr_fl`, `dcorr_fl`) come from
#'     [assoc_network()] (see **Three estimators**).
#'   * **Random draws:** the cross-validation splits and the permutations
#'     come from ecodive's own random number generator, not R's, so the
#'     threshold and the distance correlation p-values differ from
#'     ANCOMBC's by chance (they agree in distribution).
#'   * **Feature order:** ANCOMBC sorts the features by name, and its
#'     false-positive filter then marks the pairs of the sorted table
#'     with the flags of the unsorted one, so it filters the wrong pairs
#'     when the names are not already sorted. ecodive keeps the features in
#'     input order and filters the right pairs.
#'   * **Co-occurrence:** `n_pairs` counts the samples where neither value
#'     is missing; ANCOMBC's `mat_cooccur` also leaves out the (very rare)
#'     values that are exactly 0 after the bias correction and
#'     winsorisation.
#'   * **Cross-validation error:** `cv_error` is ANCOMBC 2.4.0's, the
#'     Frobenius norm. Later versions report half of it; the threshold is
#'     the same.
#'   * **Undefined values:** a sample with no counts in the features used
#'     for the biases gets a missing bias (with a warning), and so missing
#'     values for every feature. When no correlation is below 1 in absolute
#'     value, the thresholds are all 0 (ANCOMBC stops with an error).
#'
#' @section Same names in other packages:
#'   None.
#'
#' @references
#' Lin, H., Eggesbø, M., & Peddada, S. D. (2022). Linear and nonlinear
#' correlation estimators unveil undescribed taxa interactions in microbiome
#' data. *Nature Communications*, 13, 4946.
#' \doi{10.1038/s41467-022-32243-x}
#'
#' Székely, G. J., Rizzo, M. L., & Bakirov, N. K. (2007). Measuring and
#' testing dependence by correlation of distances. *The Annals of
#' Statistics*, 35, 2769–2794. \doi{10.1214/009053607000000505}
#'
#' Huo, X., & Székely, G. J. (2016). Fast computing for distance
#' covariance. *Technometrics*, 58, 435–447.
#' \doi{10.1080/00401706.2015.1054435}
#'
#' @seealso [feature_assoc()], [assoc_network()], [assoc_pairs()],
#'   [sparcc()], [ancombc()] (the same authors' differential abundance
#'   test, with the same kind of bias correction).
#'
#' @export
#' @examples
#'     # 50 samples of 60 taxa, sequenced with different sampling fractions.
#'     # In the ecosystem, OTU1 and OTU2 are positively correlated, OTU3 and
#'     # OTU4 negatively, and the rest independent.
#'     set.seed(1)
#'     abund <- matrix(rnorm(50 * 60), 50, 60)
#'     abund[, 2] <- abund[, 1] + rnorm(50, sd = 0.5)
#'     abund[, 4] <- -abund[, 3] + rnorm(50, sd = 0.5)
#'     frac   <- rnorm(50, sd = 1.5)     # log sampling fractions
#'     counts <- matrix(
#'       rpois(3000, exp(abund + frac + 3)), 50, 60,
#'       dimnames = list(NULL, paste0('OTU', 1:60)) )
#'
#'     # ANCOMBC's filters: taxa present in at least half the samples, then
#'     # samples with at least 1,000 reads.
#'     counts <- counts[, colMeans(counts > 0) >= 0.5]
#'     counts <- counts[rowSums(counts) >= 1000, ]
#'
#'     # The sampling fractions make every pair look correlated ...
#'     raw <- cor(log(counts + 1))
#'     summary(raw[lower.tri(raw)])
#'
#'     # ... until SECOM removes them.
#'     r <- secom_pearson(counts)
#'     r
#'     summary(as.vector(r))
#'
#'     # SECOM (Pearson1): the pairs above the cross-validated threshold.
#'     attr(r, 'threshold')
#'     assoc_pairs(r)
#'
#'     # SECOM (Pearson2): the pairs with p <= 0.005.
#'     assoc_pairs(r, threshold = 0, alpha = 0.005, p_adjust = 'none')
#'
#'     # SECOM (Distance), with fewer permutations than the default.
#'     d <- secom_distance(counts, permutations = 199)
#'     assoc_pairs(d, threshold = 0, alpha = 0.005, p_adjust = 'none')
#'
secom_pearson <- function (
    counts, margin = 1L, pseudocount = 0, bias_counts = NULL,
    winsorize = c(0.05, 0.95), max_bias_corr = 0.5, n_thresholds = 100L,
    n_splits = 10L, clust = NULL, seed = 0L, cpus = n_cpus() ) {

  secom_fit(environment(), 'secom_pearson')
}


#' @rdname secom_pearson
#' @export
secom_spearman <- function (
    counts, margin = 1L, pseudocount = 0, bias_counts = NULL,
    winsorize = c(0.05, 0.95), max_bias_corr = 0.5, n_thresholds = 100L,
    n_splits = 10L, clust = NULL, seed = 0L, cpus = n_cpus() ) {

  secom_fit(environment(), 'secom_spearman')
}


#' @rdname secom_pearson
#' @export
secom_distance <- function (
    counts, margin = 1L, pseudocount = 0, bias_counts = NULL,
    winsorize = c(0.05, 0.95), max_bias_corr = 0.5, permutations = 1000L,
    clust = NULL, seed = 0L, cpus = n_cpus() ) {

  secom_fit(environment(), 'secom_distance')
}



# secom_*() with the details the tests need. `id` names the function;
# `splits`: an n1 x n_splits matrix of 1-based training samples to use in
# place of random splits (n1 = n - floor(n / log(n))). Returns list(result,
# bias, y (n x D, bias-corrected), w (winsorised), corr_s (each feature's
# correlation with the biases), r_raw (before the false-positive filter),
# loss (n_splits x n_thresholds), splits, n_bias).
secom_details <- function (
    counts, id = 'secom_pearson', margin = 1L, pseudocount = 0,
    bias_counts = NULL, winsorize = c(0.05, 0.95), max_bias_corr = 0.5,
    n_thresholds = 100L, n_splits = 10L, permutations = 1000L, seed = 0L,
    cpus = n_cpus(), splits = NULL ) {

  clust <- NULL
  secom_fit(environment(), id, details = TRUE, splits = splits)
}


# The permutations secom_distance() uses for packed pair `pair` (1-based)
# with `m` samples in common: an m x n_perm matrix of 1-based indices.
secom_perms <- function (m, n_perm, seed, pair) {
  .Call(C_secom_perms, as.integer(m), as.integer(n_perm), as.integer(seed), as.integer(pair))
}



secom_fit <- function (env, id, details = FALSE, splits = NULL) {

  validate_clust(env)
  info  <- secom_input(env)
  validate_seed(env)
  n     <- info$n
  D     <- info$D
  cpus  <- env$cpus
  seed  <- env$seed

  count_arg <- function (arg, min) {
    v <- env[[arg]]
    if (!is.numeric(v) || length(v) != 1L || !is.finite(v) || v < min ||
        v %% 1 != 0 || v > .Machine$integer.max)
      stop(
        '`', arg, '` must be a single ',
        if (min > 0) 'positive' else 'non-negative', ' integer.', call. = FALSE )
    as.integer(v)
  }

  wins <- env$winsorize
  if (!is.numeric(wins) || length(wins) != 2L || anyNA(wins) ||
      wins[[1]] < 0 || wins[[2]] > 1 || wins[[1]] > wins[[2]])
    stop(
      '`winsorize` must be two probabilities, the lower one first, ',
      'such as c(0.05, 0.95).', call. = FALSE )

  mbc <- env$max_bias_corr
  if (!is.numeric(mbc) || length(mbc) != 1L || is.na(mbc))
    stop('`max_bias_corr` must be a single number.', call. = FALSE)

  kind <- switch(id, secom_pearson = 0L, secom_spearman = 1L, secom_distance = 2L)
  linear <- kind < 2L
  if (linear) {
    n_thresholds <- count_arg('n_thresholds', 1)
    n_splits     <- count_arg('n_splits', 1)
    n1           <- as.integer(n - floor(n / log(n)))
    if (!is.null(splits)) {
      splits <- as.matrix(splits)
      stopifnot(
        is.numeric(splits), nrow(splits) == n1, all(splits >= 1 & splits <= n),
        all(splits %% 1 == 0), all(apply(splits, 2, anyDuplicated) == 0) )
      storage.mode(splits) <- 'integer'
      n_splits <- ncol(splits)
    }
  }
  else {
    permutations <- count_arg('permutations', 0)
  }


  #--------------------------------------------------------
  # The biases, the bias-corrected abundances, winsorised.
  #--------------------------------------------------------
  prep <- .Call(
    C_secom_prep, env$counts, env$margin, as.double(env$pseudocount),
    info$bias, info$bias_margin, as.double(wins) )

  if (prep$n_bias == 0L)
    stop(
      'No feature can be used to estimate the sample biases: each needs ',
      'non-zero counts in at least 2 samples, not all equal.', call. = FALSE )

  if (info$D_bias < 50L)
    warning(sprintf(
      paste0(
        'The sample biases were estimated from %d features. SECOM needs ',
        'many (more than 50) for its estimate to be consistent: give a ',
        'finer table as `bias_counts`.' ), info$D_bias), call. = FALSE )

  bias <- prep$bias
  n_nan <- sum(is.na(bias))
  if (n_nan > 0L)
    warning(sprintf(
      paste0(
        '%d of the %d samples have no counts in the features used for the ',
        'sample biases, so their biases, and all their values, are ',
        'missing.' ), n_nan, n), call. = FALSE )
  bias[is.na(bias)] <- NA_real_
  names(bias) <- info$samples


  #--------------------------------------------------------
  # The correlations.
  #--------------------------------------------------------
  res <- .Call(C_secom_assoc, prep$w, kind, if (linear) 0L else permutations, seed, cpus)
  r   <- res$r
  np  <- res$n_pairs

  nobs <- colSums(!is.na(prep$w))
  if (any(np < 10L) || any(nobs < 10L))
    warning(
      'Some pairs of features have fewer than 10 samples in common (or ',
      'some features fewer than 10 non-zero samples): their correlations ',
      'are unstable. Pairs with fewer than 2 have correlation 0 and ',
      'p-value 1. See `attr(x, "n_pairs")`.', call. = FALSE )

  if (linear) {
    df <- np - 2
    tt <- r * sqrt(df / (1 - r^2))
    p  <- 2 * stats::pt(-abs(tt), df)
    p[!is.na(r) & abs(r) == 1] <- 0     # also with 2 samples, as Hmisc
    p[np < 2L | is.na(p)] <- 1
  }
  else if (permutations > 0L) {
    p <- (res$hits + 1) / (permutations + 1)
  }
  else p <- NULL


  #--------------------------------------------------------
  # The cross-validated threshold.
  #--------------------------------------------------------
  if (linear) {
    v    <- abs(r[!is.na(r) & r != 1])
    top  <- if (length(v)) max(v) else 0
    grid <- seq(0, top, length.out = n_thresholds)
    cv   <- .Call(
      C_secom_cv, prep$w, kind, as.double(grid), splits, n_splits, n1, seed, cpus )
    cv_error  <- colMeans(cv$loss)
    threshold <- grid[[which.min(cv_error)]]
  }


  #--------------------------------------------------------
  # The false-positive filter.
  #--------------------------------------------------------
  r_raw <- r
  flag  <- which(!is.na(prep$corr_s) & prep$corr_s > mbc)
  if (length(flag) >= 2L) {
    ii  <- rep(flag, times = length(flag))
    jj  <- rep(flag, each  = length(flag))
    k   <- ii < jj
    ii  <- ii[k]
    jj  <- jj[k]
    pos <- (ii - 1) * D - (ii - 1) * ii / 2 + (jj - ii)
    r[pos] <- 0
    if (!is.null(p)) p[pos] <- 1
  }

  n_na <- sum(is.na(r))
  if (n_na > 0L)
    warning(sprintf(
      paste0(
        '%d of the %d pairs have no correlation (a feature is constant on ',
        'their samples in common), and are NA.' ), n_na, length(r)), call. = FALSE )


  #--------------------------------------------------------
  # The result.
  #--------------------------------------------------------
  attributes(r) <- list(
    Size   = D,
    Labels = info$features,
    Diag   = FALSE,
    Upper  = FALSE,
    class  = c('ecodive_dist', 'dist') )
  attr(r, 'method')    <- id
  attr(r, 'n_samples') <- n
  attr(r, 'bias')      <- bias
  if (linear) {
    attr(r, 'threshold')  <- threshold
    attr(r, 'thresholds') <- grid
    attr(r, 'cv_error')   <- cv_error
  }
  if (!is.null(p)) attr(r, 'p_value') <- p
  attr(r, 'n_pairs') <- np
  r <- set_display(r, title = FEATURE_ASSOCS$name[match(id, FEATURE_ASSOCS$id)])
  r <- dist_clust(r, env$clust, cpus)

  if (!isTRUE(details)) return (r)

  dn <- list(info$samples, info$features)
  y  <- prep$y; dimnames(y) <- dn
  w  <- prep$w; dimnames(w) <- dn
  list(
    result = r,
    bias   = bias,
    y      = y,
    w      = w,
    corr_s = stats::setNames(prep$corr_s, info$features),
    r_raw  = r_raw,
    loss   = if (linear) cv$loss,
    splits = if (linear) cv$splits,
    n_bias = prep$n_bias )
}



# Checks the tables of secom_*() in `env`: `counts` (numeric, finite,
# non-negative; at least 3 samples and 2 features), `pseudocount`, and
# `bias_counts` (the same samples, by name when both are named). Returns
# the sizes, names, and the bias table (NULL for `counts`) with its margin.
secom_input <- function (env) {

  validate_counts(env)
  validate_margin(env)
  validate_cpus(env)

  tab <- secom_table(env$counts, '`counts`', env)
  env$counts <- tab$counts
  margin <- env$margin

  if (tab$D < 2L)
    stop('`counts` must have at least 2 features for SECOM.', call. = FALSE)
  if (tab$n < 3L)
    stop('`counts` must have at least 3 samples for SECOM.', call. = FALSE)

  pc <- env$pseudocount
  if (!is.numeric(pc) || length(pc) != 1L || !is.finite(pc) || pc < 0)
    stop('`pseudocount` must be a single non-negative number.', call. = FALSE)

  bias <- NULL
  bmargin <- margin
  D_bias  <- tab$D
  if (!is.null(env$bias_counts)) {

    be <- new.env(parent = environment(secom_input))
    be$counts <- env$bias_counts
    be$margin <- margin
    validate_counts(be)
    validate_margin(be)
    bt <- secom_table(be$counts, '`bias_counts`', be)
    bmargin <- be$margin

    if (bt$n != tab$n)
      stop(
        '`bias_counts` must have the same samples as `counts`: it has ',
        bt$n, ', and `counts` has ', tab$n, '.', call. = FALSE )
    if (!is.null(tab$samples) && !is.null(bt$samples) &&
        !identical(bt$samples, tab$samples)) {
      if (!setequal(bt$samples, tab$samples) || anyDuplicated(bt$samples))
        stop('`bias_counts` must have the same samples as `counts`.', call. = FALSE)
      i <- match(tab$samples, bt$samples)
      bt$counts <- if (bmargin == 1L) bt$counts[i, , drop = FALSE]
                   else               bt$counts[, i, drop = FALSE]
    }
    bias   <- bt$counts
    D_bias <- bt$D
  }

  list(
    n           = tab$n,
    D           = tab$D,
    D_bias      = D_bias,
    features    = tab$features,
    samples     = tab$samples,
    bias        = bias,
    bias_margin = bmargin )
}


# One table of secom_input(), already through validate_counts(): its
# values checked, and its sizes and names (by env$margin).
secom_table <- function (counts, what, env) {

  if (is.logical(counts) && is.matrix(counts)) storage.mode(counts) <- 'double'

  pkg  <- get_matrix_package(counts)
  vals <- switch(pkg, base = counts, slam = counts$v, Matrix = counts@x)
  if (!is.numeric(vals))
    stop(what, ' must be numeric.', call. = FALSE)
  if (!all(is.finite(vals)))
    stop(what, ' must not contain NA, NaN, or infinite values.', call. = FALSE)
  if (any(vals < 0))
    stop(what, ' must not contain negative values.', call. = FALSE)
  remove('vals')

  margin <- env$margin
  switch(
    EXPR = pkg,
    'base'   = { dims <- dim(counts);                 dn <- dimnames(counts) },
    'slam'   = { dims <- c(counts$nrow, counts$ncol); dn <- counts$dimnames  },
    'Matrix' = { dims <- counts@Dim;                  dn <- counts@Dimnames  } )

  list(
    counts   = counts,
    D        = as.integer(dims[[3L - margin]]),
    n        = as.integer(dims[[margin]]),
    features = if (length(dn[[3L - margin]])) as.character(dn[[3L - margin]]),
    samples  = if (length(dn[[margin]])) as.character(dn[[margin]]) )
}
