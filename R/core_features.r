# Copyright (c) 2026 ecodive authors
# Licensed under the MIT License: https://opensource.org/license/mit
#
# core_features() and core_abundance(): the core microbiome by prevalence
# and detection, with src/feature_prevalence.c for the one pass over the
# table. Ported from two sources, restructured for ecodive (see
# plans/core_features.md):
#
#  * q2-feature-table's core-features (q2_feature_table/_core_features/
#    _visualizer.py, 2026.10.1): a feature is core at fraction f when it is
#    present in at least f * n samples (inclusive), at q2's fractions
#    np.linspace(0.5, 1, 11); each feature's seven-number summary (the 2, 9,
#    25, 50, 75, 91 and 98th percentiles by linear interpolation). Here
#    "present" is "above `detection`" (q2's rule is detection 0 on counts),
#    and the count needed is rounded so that 0.85 * 60 asks for 51 samples,
#    not 52.
#  * The microbiome R package's prevalence(), core_members(),
#    core_abundance() and plot_core() (1.35.2): a sample has a feature when
#    its relative abundance is above `detection` (strict); the core's
#    abundance in each sample is the sum of its members' relative
#    abundances; plot_core()'s heatmap of prevalence over detection
#    thresholds log-spaced from 0.001 to the largest relative abundance,
#    features ordered by their sum of prevalences. Here a feature needs at
#    least, not more than, the prevalence (q2's rule), and an empty core has
#    abundance 0, not NA.
#
# q2-feature-table's notice:
#
#   Copyright (c) 2016-2026, QIIME 2 development team.
#   All rights reserved.
#
#   Redistribution and use in source and binary forms, with or without
#   modification, are permitted provided that the following conditions are
#   met:
#
#   * Redistributions of source code must retain the above copyright
#     notice, this list of conditions and the following disclaimer.
#
#   * Redistributions in binary form must reproduce the above copyright
#     notice, this list of conditions and the following disclaimer in the
#     documentation and/or other materials provided with the distribution.
#
#   * Neither the name of the copyright holder nor the names of its
#     contributors may be used to endorse or promote products derived from
#     this software without specific prior written permission.
#
#   THIS SOFTWARE IS PROVIDED BY THE COPYRIGHT HOLDERS AND CONTRIBUTORS "AS
#   IS" AND ANY EXPRESS OR IMPLIED WARRANTIES, INCLUDING, BUT NOT LIMITED
#   TO, THE IMPLIED WARRANTIES OF MERCHANTABILITY AND FITNESS FOR A
#   PARTICULAR PURPOSE ARE DISCLAIMED. IN NO EVENT SHALL THE COPYRIGHT HOLDER
#   OR CONTRIBUTORS BE LIABLE FOR ANY DIRECT, INDIRECT, INCIDENTAL, SPECIAL,
#   EXEMPLARY, OR CONSEQUENTIAL DAMAGES (INCLUDING, BUT NOT LIMITED TO,
#   PROCUREMENT OF SUBSTITUTE GOODS OR SERVICES; LOSS OF USE, DATA, OR
#   PROFITS; OR BUSINESS INTERRUPTION) HOWEVER CAUSED AND ON ANY THEORY OF
#   LIABILITY, WHETHER IN CONTRACT, STRICT LIABILITY, OR TORT (INCLUDING
#   NEGLIGENCE OR OTHERWISE) ARISING IN ANY WAY OUT OF THE USE OF THIS
#   SOFTWARE, EVEN IF ADVISED OF THE POSSIBILITY OF SUCH DAMAGE.
#
# microbiome's notice (BSD_2_clause; its LICENSE file gives "YEAR:
# 2011-2017, COPYRIGHT HOLDER: Leo Lahti, Sudarshan Shetty, Jarkko
# Salojarvi"):
#
#   Copyright (c) 2011-2017, Leo Lahti, Sudarshan Shetty, Jarkko Salojarvi
#   All rights reserved.
#
#   Redistribution and use in source and binary forms, with or without
#   modification, are permitted provided that the following conditions are
#   met:
#
#   1. Redistributions of source code must retain the above copyright
#      notice, this list of conditions and the following disclaimer.
#   2. Redistributions in binary form must reproduce the above copyright
#      notice, this list of conditions and the following disclaimer in the
#      documentation and/or other materials provided with the distribution.
#
#   THIS SOFTWARE IS PROVIDED BY THE COPYRIGHT HOLDERS AND CONTRIBUTORS "AS
#   IS" AND ANY EXPRESS OR IMPLIED WARRANTIES, INCLUDING, BUT NOT LIMITED
#   TO, THE IMPLIED WARRANTIES OF MERCHANTABILITY AND FITNESS FOR A
#   PARTICULAR PURPOSE ARE DISCLAIMED. IN NO EVENT SHALL THE COPYRIGHT HOLDER
#   OR CONTRIBUTORS BE LIABLE FOR ANY DIRECT, INDIRECT, INCIDENTAL, SPECIAL,
#   EXEMPLARY, OR CONSEQUENTIAL DAMAGES (INCLUDING, BUT NOT LIMITED TO,
#   PROCUREMENT OF SUBSTITUTE GOODS OR SERVICES; LOSS OF USE, DATA, OR
#   PROFITS; OR BUSINESS INTERRUPTION) HOWEVER CAUSED AND ON ANY THEORY OF
#   LIABILITY, WHETHER IN CONTRACT, STRICT LIABILITY, OR TORT (INCLUDING
#   NEGLIGENCE OR OTHERWISE) ARISING IN ANY WAY OUT OF THE USE OF THIS
#   SOFTWARE, EVEN IF ADVISED OF THE POSSIBILITY OF SUCH DAMAGE.



#' Core Features (the Core Microbiome)
#'
#' The **core microbiome**: the features (taxa, ASVs, genes) found in most
#' samples. A sample **has** a feature when its relative abundance is above
#' `detection`, and a feature is **core** when it is in at least a fraction
#' `prevalence` of the samples. `core_features()` reports every feature's
#' prevalence and abundance with the core at one (`detection`,
#' `prevalence`) pair, and keeps how the core changes over a grid of both,
#' which its [plot()][plot.ecodive_core_features] draws. `core_abundance()`
#' returns only the core's share of each sample.
#'
#' @inheritParams documentation
#'
#' @param counts  A table of counts or of relative abundances (samples
#'        \eqn{\times}{x} features), or any of the objects listed under
#'        **Input Types**, with values of at least 0. Samples whose values
#'        are all 0 are left out, with a warning.
#'
#' @param groups  Optional: find the core separately within each group of
#'        samples (a habitat, a body site, a host stage, ...). One value per
#'        sample, matched to the samples by name when both are named, else
#'        in the samples' order; or, with `data`, the name of one of its
#'        columns. Samples whose group is `NA` are left out. Default:
#'        `NULL`, one core of every sample.
#'
#' @param data  Optional sample metadata: a data frame with one row per
#'        sample, holding `groups` as a column. Rows are matched to the
#'        samples in `counts` by row name; without row names, they must be in
#'        the same order as the samples. Default: `NULL`.
#'
#' @param detection  A sample has a feature when the feature's value is
#'        **above** `detection` (strictly). With `norm = "percent"`, a
#'        relative abundance from 0 to below 1 (`0.001` is 0.1%); with
#'        `norm = "none"`, in the table's own units. Default: `0`, any
#'        non-zero value.
#'
#' @param prevalence  A feature is core when it is in **at least** this
#'        fraction of the samples (of its group), and in at least one. A
#'        number from 0 to 1. Default: `0.5`.
#'
#' @param norm  The units of `detection` and of the abundances reported:
#'        `"percent"` (the default) divides each sample by its total, so
#'        values are relative abundances (from 0 to 1); `"none"` keeps the
#'        table's values (counts, as q2-feature-table uses them). No other
#'        normalization is accepted. Prevalence at `detection = 0` is the
#'        same either way.
#'
#' @param detections  The detection limits of the grid that the plots draw
#'        (`n_present_grid` and `core_sizes`), in the units of `detection`.
#'        Default: `NULL`, 0 and then 19 values log-spaced from 0.001 (or,
#'        with `norm = "none"`, from 1) to the largest value in the table,
#'        as microbiome's `plot_core()` draws them. `detection` is added if
#'        missing.
#'
#' @param prevalences  The prevalence thresholds of the grid of core sizes
#'        (`core_sizes`). Default: `NULL`, q2-feature-table's 11 fractions,
#'        `seq(0.5, 1, length.out = 11)`. `prevalence` is added if missing.
#'
#' @return `core_features()`: a data frame of class
#'   `c("ecodive_core_features", "data.frame")`, with one row per feature
#'   that has a non-zero value in at least one sample (with `groups`, per
#'   group and feature: in one of the group's samples). Rows are ordered by
#'   group, then core features first, then by prevalence and by mean
#'   abundance (both descending), ties in the table's order. Columns:
#'   \describe{
#'     \item{`group`}{The group (a factor; only with `groups`).}
#'     \item{`feature`}{The feature's name (its index if it has none).}
#'     \item{`n_present`}{The number of samples with the feature above
#'       `detection`.}
#'     \item{`prevalence`}{`n_present` over the number of samples (of the
#'       group).}
#'     \item{`mean_abundance`, `median_abundance`}{The mean and median of
#'       the feature's values over the samples (of the group), zeros
#'       included: relative abundances with `norm = "percent"`.}
#'     \item{`core`}{`TRUE` for a core feature.}
#'   }
#'   Attributes (with `groups`, a value per group where it says so):
#'   \describe{
#'     \item{`method`}{`"core_features"`.}
#'     \item{`detection`, `prevalence`, `norm`}{As used.}
#'     \item{`n_samples`}{The samples used (a named integer per group).}
#'     \item{`n_absent`}{The features with no non-zero value, which have no
#'       row (per group).}
#'     \item{`n_left_out`}{The samples left out: those whose values are all
#'       0, and with `groups`, those whose group is `NA`.}
#'     \item{`core_abundance`}{Each sample's sum of the relative abundances
#'       of the core features, named by sample (`NA` for a sample whose
#'       values are all 0). Always relative abundances, whatever `norm`. With
#'       `groups`, a list by group of its samples' values, each sample's from
#'       its own group's core.}
#'     \item{`quantiles`}{q2-feature-table's seven-number summary of each
#'       row: a matrix with one row per row of the result and columns
#'       `"2%"`, `"9%"`, `"25%"`, `"50%"`, `"75%"`, `"91%"` and `"98%"`,
#'       the quantiles of the feature's values over the samples (of the
#'       group), zeros included, as [stats::quantile()] computes them (its
#'       default, type 7, is also pandas' linear interpolation). Like
#'       `n_present_grid`, it is not subset with the rows.}
#'     \item{`detections`, `prevalences`}{The grids, sorted.}
#'     \item{`n_present_grid`}{An integer matrix: the `n_present` of each
#'       row (rows as the result's) at each of `detections` (columns).}
#'     \item{`core_sizes`}{An integer matrix: the number of core features
#'       at each detection (rows) and prevalence (columns) of the grids;
#'       with `groups`, a list of such matrices, by group.}
#'   }
#'
#'   `core_abundance()`: the core abundance of each sample, a numeric vector
#'   with one value per sample, in their order (named when they are), `NA`
#'   for samples left out. With `groups`, each sample's from its own group's
#'   core.
#'
#' @details
#' **The rule.** Detection is strict and prevalence inclusive: with the
#' defaults, a feature is core when it has a non-zero value in at least half
#' of the samples. The number of samples needed is \eqn{\lceil p \, n
#' \rceil}{ceiling(p n)} (at least 1), with \eqn{p \, n}{p n} rounded to
#' remove floating-point error, so \eqn{p = 0.85} of 60 samples needs 51.
#'
#' **Thresholds.** Studies of the core use detection limits from 0.001% to
#' 4.5% and prevalences from 50% to 100% (100% the most common); Neu et
#' al. (2021) advise reporting the core at several of them, since a single
#' cutoff is arbitrary. The result keeps the core over a grid of both, which
#' the default plot shows.
#'
#' **Depth.** A feature's prevalence depends on how deeply the samples were
#' sequenced: rare features are detected more often in deeper samples.
#' Compare cores of samples rarefied to the same depth ([rarefy()]), or use
#' a detection limit above the shallowest samples' \eqn{1 / N}.
#'
#' The kernel is threaded over features, keeps sparse tables sparse, and
#' gives the same results for any `cpus`.
#'
#' @section Differences from microbiome and q2-feature-table:
#' * microbiome's `core_members()` keeps features with prevalence **above**
#'   `prevalence` (more than 50% of the samples by default); ecodive's are
#'   at least `prevalence`, as q2's. microbiome's `include.lowest = TRUE`
#'   makes both its tests inclusive; ecodive's detection stays strict, so
#'   that `detection = 0` means present. Set `prevalence` a little higher to
#'   get microbiome's strict rule.
#' * microbiome's defaults are `detection = 1/100` in `core_members()` and
#'   `0.1/100` in `core_abundance()`; ecodive has one default, 0, as q2 and
#'   mia.
#' * microbiome's `plot_core()` heatmap orders features with equal sums of
#'   prevalences by their order in the table; ecodive's, by their order in
#'   the result.
#' * microbiome's `core_abundance()` returns `NA` when the core is empty;
#'   ecodive's is 0.
#' * microbiome's `plot_core(plot.type = "lineplot")` multiplies
#'   `prevalences` by 0.01, so with prevalences from 0 to 1 (as its help
#'   asks) every line counts the features present in about one sample;
#'   ecodive's `core_sizes` use the fractions as given.
#' * q2-feature-table counts non-zero values in the table it is given (here
#'   `norm = "none"`, `detection = 0`), and needs `fraction * n` samples
#'   computed in floating point, so that at its fraction 0.85 of 60 samples
#'   it asks for 52 (\eqn{0.85 \times 60}{0.85 * 60} is a little above 51
#'   in binary); ecodive asks for 51. The two agree at every other fraction
#'   up to 59 samples.
#' * q2's summaries are of counts; `quantiles` are in the units of `norm`.
#'
#' @section Same names in other packages:
#' microbiome has `core_members()`, `core_abundance()` (also
#' `core_abundance()` here: the same idea and arguments, see above) and
#' `plot_core()`; mia has `getCore()` and `getPrevalence()`; QIIME 2 has
#' `qiime feature-table core-features`. Attaching microbiome and ecodive
#' together masks one `core_abundance()` with the other.
#'
#' @inheritSection documentation Input Types
#'
#' @references
#' Shade, A., & Handelsman, J. (2012). Beyond the Venn diagram: the hunt
#' for a core microbiome. *Environmental Microbiology*, 14, 4–12.
#' \doi{10.1111/j.1462-2920.2011.02585.x}
#'
#' Neu, A. T., Allen, E. E., & Roy, K. (2021). Defining and quantifying the
#' core microbiome: challenges and prospects. *PNAS*, 118, e2104429118.
#' \doi{10.1073/pnas.2104429118}
#'
#' Bolyen, E., Rideout, J. R., Dillon, M. R., et al. (2019). Reproducible,
#' interactive, scalable and extensible microbiome data science using QIIME
#' 2. *Nature Biotechnology*, 37, 852–857.
#' \doi{10.1038/s41587-019-0209-9}
#'
#' Lahti, L., & Shetty, S. (2017–). *microbiome R package*.
#' <https://github.com/microbiome/microbiome>
#'
#' @seealso [plot.ecodive_core_features()], [rarefy()]
#'
#' @export
#' @examples
#'     # Features with any reads in at least half of the samples.
#'     res <- core_features(ex_counts)
#'     res
#'     attr(res, 'core_abundance')
#'
#'     # Above 0.1% relative abundance in every sample.
#'     core_features(ex_counts, detection = 0.001, prevalence = 1)
#'
#'     # One core per group.
#'     groups <- rep(c('A', 'B'), length.out = nrow(ex_counts))
#'     res <- core_features(ex_counts, groups)
#'     res
#'
#'     core_abundance(ex_counts, detection = 0.01)
#'
core_features <- function (
    counts, groups = NULL, data = NULL, detection = 0, prevalence = 0.5,
    norm = 'percent', detections = NULL, prevalences = NULL, margin = 1L,
    cpus = n_cpus() ) {

  info <- core_input()
  res  <- core_compute(info, grids = TRUE)
  res
}


#' @rdname core_features
#' @export
core_abundance <- function (
    counts, groups = NULL, data = NULL, detection = 0, prevalence = 0.5,
    norm = 'percent', margin = 1L, cpus = n_cpus() ) {

  info <- core_input(grids = FALSE)
  core_compute(info, grids = FALSE)
}



#------------------------------------------------------------------------------
# Checks the arguments of core_features(), core_abundance() and
# shared_features() (in the caller's environment), so that the three read
# `counts`, `groups`, `data`, `detection`, `prevalence` and `norm` the same
# way. Returns a list of what core_compute() needs. With `grids = FALSE`
# (core_abundance(), shared_features()), `detections` and `prevalences` are
# not read: the grids are `detection` and `prevalence` alone.
#------------------------------------------------------------------------------
core_input <- function (env = parent.frame(), grids = TRUE) {

  validate_counts(env)
  validate_margin(env)
  validate_cpus(env)

  counts <- env$counts
  margin <- env$margin
  if (is.logical(counts) && is.matrix(counts)) storage.mode(counts) <- 'double'

  vals <- stored_values(counts)
  if (!is.numeric(vals))
    stop('`counts` must be numeric.', call. = FALSE)
  if (!all(is.finite(vals)))
    stop('`counts` must not contain NA, NaN, or infinite values.', call. = FALSE)
  if (any(vals < 0))
    stop('`counts` must not contain negative values.', call. = FALSE)

  # The units: relative abundances or the table's own.
  norm <- env$norm
  k    <- if (is.character(norm) && length(norm) == 1 && !is.na(norm))
            pmatch(tolower(norm), c('percent', 'none'))
  if (is.null(k) || is.na(k))
    stop(
      '`norm` must be "percent" (relative abundances) or "none" (the ',
      "table's own values).", call. = FALSE )
  norm <- c('percent', 'none')[[k]]
  pct  <- norm == 'percent'

  det_ok <- function (d) is.numeric(d) && all(is.finite(d)) && all(d >= 0) && (!pct || all(d < 1))
  det_msg <- if (pct) 'from 0 to below 1 (relative abundances, as norm = "percent")'
             else 'of at least 0'

  detection <- env$detection
  if (length(detection) != 1 || !det_ok(detection))
    stop('`detection` must be a single number ', det_msg, '.', call. = FALSE)
  detection <- as.double(detection)

  prevalence <- env$prevalence
  if (!is.numeric(prevalence) || length(prevalence) != 1 || !is.finite(prevalence) ||
      prevalence < 0 || prevalence > 1)
    stop('`prevalence` must be a single number from 0 to 1.', call. = FALSE)
  prevalence <- as.double(prevalence)

  detections  <- if (grids) env$detections else detection
  if (!is.null(detections) && (length(detections) == 0 || !det_ok(detections)))
    stop('`detections` must be NULL or numbers ', det_msg, '.', call. = FALSE)

  prevalences <- if (grids) env$prevalences else prevalence
  if (!is.null(prevalences) &&
      (!is.numeric(prevalences) || length(prevalences) == 0 ||
       !all(is.finite(prevalences)) || any(prevalences < 0 | prevalences > 1)))
    stop('`prevalences` must be NULL or numbers from 0 to 1.', call. = FALSE)
  if (is.null(prevalences)) prevalences <- seq(0.5, 1, length.out = 11L)
  prevalences <- sort(unique(c(as.double(prevalences), prevalence)))

  # Sizes and names.
  smp  <- count_samples(counts, margin)
  dn   <- switch(
    get_matrix_package(counts),
    base = dimnames(counts), slam = counts$dimnames, Matrix = counts@Dimnames )
  dims <- switch(
    get_matrix_package(counts),
    base = dim(counts), slam = c(counts$nrow, counts$ncol), Matrix = counts@Dim )
  n <- smp$n
  D <- as.integer(dims[[3L - margin]])
  features <- if (length(dn[[3L - margin]])) as.character(dn[[3L - margin]])
              else as.character(seq_len(D))

  # Groups of samples (one group without `groups`); NA groups are left out.
  data <- env$data
  idx  <- NULL
  if (!is.null(data)) {
    if (!is.data.frame(data) && !is.matrix(data))
      stop('`data` must be a data.frame.', call. = FALSE)
    data <- as.data.frame(data, stringsAsFactors = FALSE)
    rn   <- if (.row_names_info(data) > 0) rownames(data) else NULL
    idx  <- match_rows(smp$labels, n, rn, nrow(data), ref = '`counts`')
  }

  groups  <- env$groups
  grouped <- !is.null(groups)
  if (grouped) {
    src <- if (!is.null(data) && is.character(groups) && length(groups) == 1 &&
               !is.na(groups) && groups %in% names(data)) groups
    g <- per_sample(groups, 'groups', data, idx, smp$labels, n, ref = '`counts`')
    f <- if (is.factor(g)) droplevels(g) else factor(g)
    if (nlevels(f) == 0)
      stop(
        if (is.null(src)) '`groups`' else paste0('`data` column ', name_list(src)),
        ' has no groups: every value is NA.', call. = FALSE )
    lev  <- levels(f)
    code <- ifelse(is.na(f), -1L, as.integer(f) - 1L)
  }
  else {
    lev  <- NULL
    code <- rep(0L, n)
  }

  # Samples with no counts are left out.
  depth <- sample_totals(counts, margin)
  empty <- depth == 0 & code >= 0L
  if (all(empty[code >= 0L]))
    stop('Every sample in `counts` is empty (all values are 0).', call. = FALSE)
  if (any(empty))
    warning(
      'Left out ', sum(empty), ' sample', if (sum(empty) == 1) '' else 's',
      ' whose values are all 0: ',
      name_list(if (is.null(smp$labels)) which(empty) else smp$labels[empty]),
      '.', call. = FALSE )
  code0 <- code             # each sample's group, with the empty ones
  code[empty] <- -1L

  # The grid of detections: by default 0, then 19 values log-spaced from
  # 0.001 (or 1) to the largest value in the samples used.
  if (is.null(detections)) {
    tr  <- .Call(
      C_normalize, counts, margin, if (pct) NORM_PERCENT else NORM_NONE,
      numeric(0), FALSE, env$cpus )
    s   <- if (margin == 1L) tr$i else tr$j
    top <- max(tr$x[code[s + 1L] >= 0L])
    lo  <- if (pct) 0.001 else 1
    detections <- if (top > lo) c(0, 10 ^ seq(log10(lo), log10(top), length.out = 19L)) else 0
  }
  detections <- sort(unique(c(as.double(detections), detection)))

  list(
    counts = counts, margin = margin, cpus = env$cpus, norm = norm,
    detection = detection, prevalence = prevalence,
    detections = detections, prevalences = prevalences,
    n = n, D = D, labels = smp$labels, features = features,
    grouped = grouped, lev = lev, code = code, code0 = code0 )
}



# The number of samples of `n` a feature must be in, at prevalence `p`: at
# least p * n (rounded to remove floating-point error), and at least 1.
core_needed <- function (p, n) {
  pmax(1, ceiling(p * n - 1e-9 * pmax(1, n)))
}



#------------------------------------------------------------------------------
# core_features() (grids = TRUE) or core_abundance() (grids = FALSE) from
# core_input()'s list.
#------------------------------------------------------------------------------
core_compute <- function (info, grids) {

  G     <- max(1L, length(info$lev))
  probs <- if (grids) c(0.02, 0.09, 0.25, 0.5, 0.75, 0.91, 0.98) else numeric(0)
  det_k <- if (grids) sort(unique(c(0, info$detections))) else sort(unique(c(0, info$detection)))

  st <- .Call(
    C_feature_prevalence, info$counts, info$margin,
    if (info$norm == 'percent') NORM_PERCENT else NORM_NONE,
    as.integer(info$code), G, det_k, probs, info$cpus )

  n_g    <- st$n_samples
  t_det  <- match(info$detection, det_k)
  t_zero <- match(0, det_k)
  nz     <- matrix(st$n_present[, , t_zero], G)   # non-zero values
  np     <- matrix(st$n_present[, , t_det],  G)   # values above `detection`
  core   <- np >= core_needed(info$prevalence, n_g)   # G x D (recycled by row)

  # Each sample's core abundance: its own group's core features' share of
  # its total.
  cab <- rep(NA_real_, info$n)
  for (k in seq_len(G)) {
    s <- which(info$code == (k - 1L))
    if (length(s) == 0) next
    if (!any(core[k, ])) { cab[s] <- 0; next }
    seg <- ifelse(core[k, ], 0L, -1L)
    cab[s] <- .Call(
      C_comp_bar_segments, info$counts, info$margin, seg, 1L, -1L,
      as.integer(s - 1L), NULL, 0L, 0, info$cpus )$proportions[1, ]
  }
  names(cab) <- info$labels

  if (!grids) return (cab)


  #--------------------------------------------------
  # The table: one row per group and present feature.
  #--------------------------------------------------
  rows <- vector('list', G)
  for (k in seq_len(G)) {
    j   <- which(nz[k, ] > 0)
    ng  <- n_g[[k]]
    df  <- data.frame(
      feature          = info$features[j],
      n_present        = np[k, j],
      prevalence       = np[k, j] / ng,
      mean_abundance   = st$sum[k, j] / ng,
      median_abundance = st$median[k, j],
      core             = core[k, j],
      stringsAsFactors = FALSE )
    o  <- order(!df$core, -df$prevalence, -df$mean_abundance, method = 'radix')
    df <- df[o, , drop = FALSE]
    j  <- j[o]
    if (info$grouped)
      df <- cbind(data.frame(group = factor(rep(info$lev[[k]], nrow(df)), levels = info$lev)), df)
    rows[[k]] <- list(
      df = df,
      q  = matrix(st$quantiles[k, j, ], length(j), length(probs)),
      g  = matrix(st$n_present[k, j, match(info$detections, det_k)], length(j), length(info$detections)) )
  }

  res <- do.call(rbind, lapply(rows, `[[`, 'df'))
  rownames(res) <- NULL

  quant <- do.call(rbind, lapply(rows, `[[`, 'q'))
  colnames(quant) <- paste0(format(100 * probs, trim = TRUE), '%')
  grid  <- do.call(rbind, lapply(rows, `[[`, 'g'))
  storage.mode(grid) <- 'integer'

  # Core sizes over the grid of detections x prevalences, per group.
  sizes <- lapply(seq_len(G), function (k) {
    need <- core_needed(info$prevalences, n_g[[k]])
    m <- vapply(
      match(info$detections, det_k),
      function (t) vapply(need, function (q) sum(st$n_present[k, , t] >= q), integer(1)),
      integer(length(need)) )
    m <- matrix(as.integer(m), length(need))
    t(m)
  })

  one <- function (v) { if (info$grouped) names(v) <- info$lev; v }

  attr(res, 'method')         <- 'core_features'
  attr(res, 'detection')      <- info$detection
  attr(res, 'prevalence')     <- info$prevalence
  attr(res, 'norm')           <- info$norm
  attr(res, 'n_samples')      <- one(as.integer(n_g))
  attr(res, 'n_absent')       <- one(as.integer(rowSums(nz == 0)))
  attr(res, 'n_left_out')     <- sum(info$code < 0L)
  attr(res, 'core_abundance') <- if (!info$grouped) cab else
    stats::setNames(lapply(seq_len(G) - 1L, function (k) cab[info$code0 == k]), info$lev)
  attr(res, 'quantiles')      <- quant
  attr(res, 'detections')     <- info$detections
  attr(res, 'prevalences')    <- info$prevalences
  attr(res, 'n_present_grid') <- grid
  attr(res, 'core_sizes')     <- if (info$grouped) stats::setNames(sizes, info$lev) else sizes[[1]]
  res <- set_display(res, title = 'Core features')
  class(res) <- c('ecodive_core_features', 'data.frame')
  res
}



#------------------------------------------------------------------------------
# print(): the header's line for each group, e.g. "Core features: 23 of 412
# features in at least 50% of samples above 0".
#------------------------------------------------------------------------------
core_features_label <- function (x) {

  title <- plot_title(x, 'Core features')
  p     <- attr(x, 'prevalence', exact = TRUE)
  d     <- attr(x, 'detection',  exact = TRUE)
  ns    <- attr(x, 'n_samples',  exact = TRUE)
  if (is.null(p) || is.null(d) || is.null(ns) || !'core' %in% names(x)) return (title)

  what <- sprintf(
    'in at least %s of samples above %s',
    core_pct(p), core_det(d, attr(x, 'norm', exact = TRUE)) )

  if (!'group' %in% names(x))
    return (sprintf('%s: %d of %d features %s', title, sum(x$core), nrow(x), what))

  lev   <- names(ns)
  lines <- vapply(lev, function (g) {
    in_g <- x$group == g
    sprintf('  %s: %d of %d (%d sample%s)', g, sum(x$core[in_g]), sum(in_g), ns[[g]],
            if (ns[[g]] == 1) '' else 's')
  }, character(1))
  c(sprintf('%s %s:', title, what), lines)
}


# A fraction as a percentage: "50%", "12.5%".
core_pct <- function (p) {
  paste0(trimws(formatC(100 * p, digits = 3L, format = 'g')), '%')
}

# A detection limit, in its units: "0", "0.1%" or "5".
core_det <- function (d, norm) {
  if (d == 0) return ('0')
  if (identical(norm, 'percent')) core_pct(d) else trimws(formatC(d, digits = 3L, format = 'g'))
}



#' Plot core features
#'
#' Draws a [core_features()] result: how prevalence changes with the
#' detection limit (microbiome's `plot_core()` heatmap), the prevalence of
#' the core features in each group, the size of the core over a grid of
#' thresholds (q2-feature-table's figure), or each sample's core abundance.
#'
#' @param x  A [core_features()] result.
#'
#' @param type  What to draw:
#'   * `"detection"` (the default without `groups`): a heatmap of the
#'     prevalence of the `n_features` features with the largest sum of
#'     prevalences over `detections` (microbiome's order), most prevalent at
#'     the top, at each detection limit (columns). The column at `detection`
#'     is outlined, and core features' names are bold.
#'   * `"groups"` (the default with `groups`): a heatmap of features
#'     \eqn{\times}{x} groups, coloured by prevalence at `detection`, with a
#'     dot on each group's core features; rows are the features that are core
#'     in any group (up to `n_features`, by their largest prevalence).
#'   * `"size"`: the number of core features against the prevalence
#'     threshold (`prevalences`), one line for each of up to 5 detection
#'     limits (always including `detection`); with `groups`, one line per
#'     group at `detection`.
#'   * `"abundance"`: each sample's core abundance, one strip per group.
#'
#' @param group  For `type = "detection"` with `groups`: which group to draw
#'        (a name or position). Default: the first.
#'
#' @param n_features  The most features to draw in the heatmaps. Default
#'        `30`.
#'
#' @param ...  Passed on to [graphics::image()] (heatmaps) or
#'        [graphics::plot()], such as `main` or `sub`.
#'
#' @return `x`, invisibly.
#'
#' @seealso [core_features()]
#'
#' @export
#' @examples
#'     res <- core_features(ex_counts)
#'     plot(res)
#'     plot(res, 'size')
#'
#'     groups <- rep(c('A', 'B'), length.out = nrow(ex_counts))
#'     res <- core_features(ex_counts, groups)
#'     plot(res)
#'     plot(res, 'detection', group = 'B')
#'     plot(res, 'abundance')
#'
plot.ecodive_core_features <- function (
    x, type = NULL, group = NULL, n_features = 30L, ...) {

  args <- list(...)
  need <- c('n_samples', 'detections', 'prevalences', 'n_present_grid', 'core_sizes', 'core_abundance')
  if (any(vapply(need, function (a) is.null(attr(x, a, exact = TRUE)), logical(1))) ||
      !is.matrix(attr(x, 'n_present_grid', exact = TRUE)) ||
      nrow(attr(x, 'n_present_grid', exact = TRUE)) != nrow(x))
    stop(
      '`x` has lost the attributes its plots read (rows taken with `[` drop ',
      'them): plot the whole core_features() result.', call. = FALSE )

  grouped <- 'group' %in% names(x)
  choices <- c('detection', 'groups', 'size', 'abundance')
  if (is.null(type)) type <- if (grouped) 'groups' else 'detection'
  type <- test_plot_type(type, choices)
  if (type == 'groups' && !grouped)
    stop('`type = "groups"` is only for a result made with `groups`.', call. = FALSE)

  n_features <- plot_count(n_features, 'n_features')
  if (n_features < 1) stop('`n_features` must be at least 1.', call. = FALSE)

  ns  <- attr(x, 'n_samples', exact = TRUE)
  lev <- if (grouped) names(ns) else NULL
  k   <- 1L
  if (!is.null(group)) {
    if (!grouped)
      stop('`group` is only for a result made with `groups`.', call. = FALSE)
    k <- if (is.numeric(group)) group else match(group, lev)
    if (length(k) != 1 || is.na(k) || k < 1 || k > length(lev) || k != round(k))
      stop('`group` must name one group of `x`: ', name_list(lev), '.', call. = FALSE)
  }

  switch(
    type,
    detection = core_plot_detection(x, k, lev, n_features, args),
    groups    = core_plot_groups(x, lev, n_features, args),
    size      = core_plot_size(x, lev, args),
    abundance = core_plot_abundance(x, lev, args) )

  invisible(x)
}



# Labels for detection limits on an axis: percentages, or the table's units.
core_det_labels <- function (d, norm) {
  vapply(d, function (v) {
    if (v == 0) '0'
    else if (identical(norm, 'percent')) paste0(trimws(formatC(100 * v, digits = 2L, format = 'g')), '%')
    else trimws(formatC(v, digits = 3L, format = 'g'))
  }, character(1))
}


# A subtitle's note of the samples left out (no group, or all zeros).
core_left_out <- function (x) {
  m <- attr(x, 'n_left_out', exact = TRUE)
  if (is.null(m) || m == 0) NULL else sprintf('%d sample%s left out', m, if (m == 1) '' else 's')
}


# A heatmap of `z` (rows x columns, the first row at the top), coloured by
# prevalence from 0 to 1, with row labels `rlab` (bold where `bold`), column
# labels `clab` and the colour key.
core_heatmap <- function (z, rlab, bold, clab, main, sub, xlab, args) {

  R   <- nrow(z)
  C   <- ncol(z)
  pal <- plot_arg(args, 'col', grDevices::hcl.colors(64, 'YlGnBu', rev = TRUE))
  brk <- seq(0, 1, length.out = length(pal) + 1L)

  opar <- graphics::par('mai')
  on.exit(graphics::par(mai = opar))
  mai <- opar
  mai[2L] <- max(mai[2L], max(graphics::strwidth(rlab, 'inch', cex = 0.7, font = 2), 0) + 0.25)
  mai[1L] <- max(mai[1L], max(graphics::strwidth(clab, 'inch', cex = 0.7), 0) + 0.6)
  mai[4L] <- max(mai[4L], 1)
  graphics::par(mai = mai)

  plot_do(
    graphics::image, c(list(seq_len(C), seq_len(R), t(z[rev(seq_len(R)), , drop = FALSE])), plot_drop(args, 'col')),
    list(
      col = pal, breaks = brk, axes = FALSE, xlab = '', ylab = '',
      main = main, sub = sub ))
  graphics::mtext(
    rev(rlab), side = 2, at = seq_len(R), las = 1, line = 0.3, cex = 0.7,
    font = ifelse(rev(bold), 2, 1) )
  graphics::axis(1, at = seq_len(C), labels = clab, las = 2, tick = FALSE, cex.axis = 0.7)
  graphics::mtext(xlab, side = 1, line = max(mai[1L] / graphics::par('csi') - 1.5, 2), cex = 0.8)
  graphics::box()
  dist_plot_key(pal, brk, 'Prevalence')
  invisible(NULL)
}


# The rows of the prevalence grid P to draw, top first: the `n` with the
# largest sums of prevalences, as microbiome's plot_core() orders them (ties
# keep their order in P, the later row drawn higher).
core_detection_rows <- function (P, n) {
  rev(utils::tail(order(rowSums(P), method = 'radix'), n))
}


core_plot_detection <- function (x, k, lev, n_features, args) {

  rows <- if (is.null(lev)) seq_len(nrow(x)) else which(x$group == lev[[k]])
  if (length(rows) == 0)
    stop('`x` has no features to plot', if (!is.null(lev)) paste0(' in group ', name_list(lev[[k]])), '.', call. = FALSE)
  ng   <- attr(x, 'n_samples', exact = TRUE)[[k]]
  det  <- attr(x, 'detections', exact = TRUE)
  norm <- attr(x, 'norm', exact = TRUE)
  P    <- attr(x, 'n_present_grid', exact = TRUE)[rows, , drop = FALSE] / ng

  o    <- core_detection_rows(P, n_features)
  z    <- P[o, , drop = FALSE]
  feat <- x$feature[rows][o]
  core <- x$core[rows][o]

  sub <- paste(c(
    sprintf('%d sample%s', ng, if (ng == 1) '' else 's'),
    if (!is.null(lev)) paste('group', lev[[k]]),
    core_left_out(x),
    sprintf('core (bold): at least %s above %s',
      core_pct(attr(x, 'prevalence', exact = TRUE)), core_det(attr(x, 'detection', exact = TRUE), norm)) ),
    collapse = ', ' )

  core_heatmap(
    z, feat, core, core_det_labels(det, norm),
    main = plot_title(x, 'Core features'), sub = sub,
    xlab = if (identical(norm, 'percent')) 'Detection limit (relative abundance)' else 'Detection limit',
    args = args )

  # Outline the column of `detection`.
  j <- match(attr(x, 'detection', exact = TRUE), det)
  graphics::rect(j - 0.5, 0.5, j + 0.5, nrow(z) + 0.5, border = PLOT_HIGHLIGHT, lwd = 2, xpd = NA)
}


core_plot_groups <- function (x, lev, n_features, args) {

  feats <- unique(x$feature[x$core])
  if (length(feats) == 0)
    stop('`x` has no core features in any group to plot.', call. = FALSE)

  G  <- length(lev)
  gi <- match(as.character(x$group), lev)
  fi <- match(x$feature, feats)
  ok <- !is.na(fi)
  P  <- matrix(0, length(feats), G)
  C  <- matrix(FALSE, length(feats), G)
  P[cbind(fi[ok], gi[ok])] <- x$prevalence[ok]
  C[cbind(fi[ok], gi[ok])] <- x$core[ok]

  # The features most prevalent in any group first; ties in order of
  # appearance.
  o <- order(-apply(P, 1, max), method = 'radix')
  o <- utils::head(o, n_features)
  P <- P[o, , drop = FALSE]
  C <- C[o, , drop = FALSE]

  norm <- attr(x, 'norm', exact = TRUE)
  sub  <- paste(c(
    sprintf('core (dots): at least %s of samples above %s',
      core_pct(attr(x, 'prevalence', exact = TRUE)), core_det(attr(x, 'detection', exact = TRUE), norm)),
    core_left_out(x) ),
    collapse = ', ' )

  core_heatmap(
    P, feats[o], rep(FALSE, length(o)), lev,
    main = plot_title(x, 'Core features'), sub = sub, xlab = 'Group', args = args )

  R  <- nrow(P)
  ij <- which(C, arr.ind = TRUE)
  if (nrow(ij))
    graphics::points(ij[, 2], R + 1 - ij[, 1], pch = 16, cex = 0.6, col = PLOT_HIGHLIGHT)
}


core_plot_size <- function (x, lev, args) {

  det   <- attr(x, 'detections', exact = TRUE)
  prev  <- attr(x, 'prevalences', exact = TRUE)
  sizes <- attr(x, 'core_sizes', exact = TRUE)
  norm  <- attr(x, 'norm', exact = TRUE)
  t0    <- match(attr(x, 'detection', exact = TRUE), det)

  if (is.null(lev)) {
    # Up to 5 detection limits spread over the grid, with `detection`.
    ts  <- unique(round(seq(1, length(det), length.out = min(5L, length(det)))))
    if (!t0 %in% ts) ts[[which.min(abs(ts - t0))]] <- t0
    ts  <- sort(unique(ts))
    Y   <- t(sizes[ts, , drop = FALSE])
    lab <- paste('above', core_det_labels(det[ts], norm))
    ttl <- 'Detection limit'
  }
  else {
    Y   <- vapply(sizes, function (m) as.double(m[t0, ]), double(length(prev)))
    Y   <- matrix(Y, length(prev))
    lab <- lev
    ttl <- paste('Above', core_det(det[[t0]], norm))
  }
  cols <- plot_palette(ncol(Y))

  plot_do(
    graphics::plot.default, c(list(range(prev), c(0, max(Y, 1))), args),
    list(
      type = 'n', las = 1, main = plot_title(x, 'Core features'),
      sub = core_left_out(x),
      xlab = 'Prevalence threshold (fraction of samples)', ylab = 'Number of core features' ))
  for (i in seq_len(ncol(Y)))
    graphics::lines(prev, Y[, i], type = 'o', pch = 16, col = cols[[i]], lwd = 1.5)
  graphics::legend(
    'topright', legend = lab, col = cols, pch = 16, lty = 1, title = ttl,
    bg = 'white', cex = 0.8, inset = 0.01 )
}


core_plot_abundance <- function (x, lev, args) {

  cab <- attr(x, 'core_abundance', exact = TRUE)
  if (!is.list(cab)) cab <- list(cab)
  strip <- rep(seq_along(cab), lengths(cab))
  y     <- unlist(cab, use.names = FALSE)
  ok    <- !is.na(y)
  strip <- strip[ok]
  y     <- y[ok]
  cols  <- plot_palette(length(cab))

  plot_do(
    graphics::plot.default, c(list(strip, y), args),
    list(
      col = cols[strip], pch = 16, xaxt = 'n', las = 1,
      xlim = c(0.5, length(cab) + 0.5), ylim = c(0, max(y, 0.01)),
      main = plot_title(x, 'Core features'), sub = core_left_out(x),
      xlab = '', ylab = 'Core abundance (share of each sample)' ))
  if (!is.null(lev)) graphics::axis(1, at = seq_along(lev), labels = lev)
}
