# Copyright (c) 2026 ecodive authors
# Licensed under the MIT License: https://opensource.org/license/mit
#
# nodf(), weighted_nodf() and nodf_test(): nestedness of a table by NODF
# (Almeida-Neto et al. 2008) and WNODF (Almeida-Neto & Ulrich 2011), against
# null models, with src/nestedness.c and the binary null models of
# src/null_models.c. The formulas follow FALCON (MIT) and
# nestedness_calculator (MIT), whose notices are in src/nestedness.c; vegan's
# conventions and null models were written from its documentation, its
# outputs and the papers (vegan is GPL; its code was not read).



# Null models (src/null_models.c's BNULL_* codes), how weighted_nodf()'s
# values are dealt onto a null table's presences (0 freely, 1 within rows,
# 2 within columns), and accepted spellings (vegan's names).
NODF_NULL_MODELS <- c(
  r00 = 0L, r0 = 1L, r1 = 2L, r2 = 3L, c0 = 4L, curveball = 5L,
  quasiswap = 6L, independent_swap = 7L, trial_swap = 8L )

NODF_SHUFFLE <- c(
  r00 = 0L, r0 = 1L, r1 = 1L, r2 = 1L, c0 = 2L, curveball = 0L,
  quasiswap = 0L, independent_swap = 0L, trial_swap = 0L )

NODF_NULL_ALIASES <- c(
  swap = 'independent_swap', tswap = 'trial_swap',
  r00samp = 'r00', r0samp = 'r0', c0samp = 'c0', swshsamp = 'quasiswap' )

NODF_TITLES <- c(
  nodf          = 'Nestedness (NODF)',
  weighted_nodf = 'Weighted Nestedness (WNODF)' )



#' Nestedness: NODF and WNODF
#'
#' How **nested** a table is: whether poorer samples hold subsets of the
#' features of richer samples, and rarer features occur only where commoner
#' ones do. `nodf()` gives NODF, the nestedness metric based on overlap and
#' decreasing fill (Almeida-Neto et al. 2008), from presences and absences;
#' `weighted_nodf()` gives WNODF, its quantitative form (Almeida-Neto &
#' Ulrich 2011). Test either against null models with [nodf_test()].
#'
#' @inheritParams documentation
#'
#' @param counts  A table of non-negative values (samples \eqn{\times}
#'        features), or any of the objects listed under **Input Types**.
#'        `nodf()` uses presence (a value above 0) only; `weighted_nodf()`
#'        compares the values.
#'
#' @param order   Sort the samples and the features by decreasing fill
#'        (number of non-zero values) first, so that the result doesn't
#'        depend on the table's order (`TRUE`, vegan's default and
#'        bipartite's `NODF2`), or use them in the order given (`FALSE`,
#'        bipartite's `NODF`), e.g. to test a hypothesis about an ordering
#'        such as samples along a gradient. Default: `TRUE`
#'
#' @param wbinary   For WNODF: count a pair of non-zero values as nested
#'        when the first is at least as large as the second (`TRUE`, so that
#'        presence-absence data give NODF), rather than strictly larger
#'        (`FALSE`, Almeida-Neto & Ulrich's definition). As vegan's
#'        `nestednodf(wbinary =)`. Default: `FALSE`
#'
#' @details
#'
#' **NODF.** For two samples a and b with a's fill (its number of features)
#' larger than b's, the pair scores the percentage of b's features that a
#' also holds; a pair with equal fills scores 0 ("decreasing fill"). The
#' samples' part (`nodf_samples`) averages these scores over all
#' \eqn{n(n-1)/2} pairs of samples; the features' part (`nodf_features`)
#' does the same for pairs of features, with a feature's fill its number of
#' samples; and `nodf` averages over the pairs of both. 0 is not nested and
#' 100 perfectly nested. Empty samples and features count in the number of
#' pairs (as in vegan), and score 0.
#'
#' **WNODF.** As NODF, but a pair (with a's fill larger than b's) scores the
#' percentage of b's non-zero values that are lower than a's value of the
#' same feature (or not higher, with `wbinary = TRUE`).
#'
#' **Samples and features.** With samples as rows (`margin = 1`), sample
#' nestedness asks whether richer samples contain poorer ones, and feature
#' nestedness whether rare features occur where common ones do. A nested
#' table is also what uneven sampling effort produces: test against null
#' models ([nodf_test()]), and compare with Baselga's partition of beta
#' diversity into turnover and nestedness ([beta_partition()]), which asks a
#' different question (how much of the dissimilarity between samples comes
#' from one holding a subset of the other).
#'
#' **Scale.** NODF and WNODF run from 0 to 100, as in vegan, bipartite,
#' FALCON and the papers; the Earth Microbiome Project and Mika Straka's
#' `nestedness_calculator` report NODF / 100.
#'
#' **Speed.** Only samples (and features) that share a feature (a sample)
#' contribute, so ecodive counts nested pairs from the non-zero values of
#' each feature (sample) rather than visiting every pair: \eqn{O(nnz \log
#' n)}, without forming a pairs matrix.
#'
#' @return A named numeric vector `c(nodf, nodf_samples, nodf_features)`
#'   (vegan's `"NODF"`, `"N.rows"` and `"N.columns"` with samples as rows),
#'   of class `ecodive_nodf`, with attributes `method` (`"nodf"` or
#'   `"weighted_nodf"`), `order`, `fill` (the share of non-zero cells),
#'   `wbinary` (`weighted_nodf()` only), and what [plot()][plot.ecodive_nodf]
#'   draws: `samples` and `features` (labels, in the plotted order) and
#'   `cells` (a matrix of the non-zero cells' positions in that order and
#'   their values). A part is `NA` when there are no pairs (one sample, or
#'   one feature).
#'
#' @section Same names in other packages:
#' `RInSp::NODF()` is a different index (individual specialization).
#' `vegan::nestednodf()` and `bipartite::nested()` compute the same NODF
#' and WNODF.
#'
#' @references
#' Almeida-Neto, M., Guimarães, P., Guimarães, P. R., Loyola, R. D., &
#' Ulrich, W. (2008). A consistent metric for nestedness analysis in
#' ecological systems: reconciling concept and measurement. *Oikos*, 117,
#' 1227–1239. \doi{10.1111/j.0030-1299.2008.16644.x}
#'
#' Almeida-Neto, M., & Ulrich, W. (2011). A straightforward computational
#' approach for measuring nestedness using quantitative matrices.
#' *Environmental Modelling & Software*, 26, 173–178.
#' \doi{10.1016/j.envsoft.2010.08.003}
#'
#' Beckett, S. J., Boulton, C. A., & Williams, H. T. P. (2014). FALCON: a
#' software package for analysis of nestedness in bipartite networks.
#' *F1000Research*, 3, 185. \doi{10.12688/f1000research.4831.1}
#'
#' @seealso [nodf_test()], [plot.ecodive_nodf()], [beta_partition()]
#'
#' @export
#' @examples
#'     # Nestedness of the example table's samples and features.
#'     nodf(ex_counts)
#'     weighted_nodf(ex_counts)
#'
#'     # A perfectly nested table.
#'     x <- outer(1:6, 1:8, function (i, j) i + j <= 9) + 0
#'     nodf(x)
#'
#'     plot(nodf(ex_counts))
nodf <- function (counts, order = TRUE, margin = 1L) {
  nodf_observed(counts, weighted = FALSE, order = order, wbinary = FALSE, margin = margin)
}


#' @rdname nodf
#' @export
weighted_nodf <- function (counts, order = TRUE, wbinary = FALSE, margin = 1L) {
  nodf_observed(counts, weighted = TRUE, order = order, wbinary = wbinary, margin = margin)
}



#' Nestedness Against Null Models
#'
#' Tests whether a table is more nested (by NODF or WNODF, see [nodf()])
#' than tables drawn from a null model, as vegan's `oecosimu()` does with
#' `nestednodf()`: the observed statistic against its values in `n_draws`
#' random tables that keep some of the observed table's properties.
#'
#' @inheritParams nodf
#' @inheritParams documentation
#'
#' @param seed   An integer seed for the null tables. The same `seed` gives
#'        the same tables, and the same results for any `cpus`. Default: `0`
#'
#' @param weighted   Test WNODF (`TRUE`) rather than NODF (`FALSE`). The
#'        null tables then get the observed non-zero values dealt onto their
#'        presences (see the table below). Default: `FALSE`
#'
#' @param null_model   How null tables are made: one of `"curveball"`,
#'        `"quasiswap"`, `"independent_swap"`, `"trial_swap"`, `"r00"`,
#'        `"r0"`, `"r1"`, `"r2"` or `"c0"` (see below). vegan's names are
#'        accepted too (`"swap"`, `"tswap"`, `"r00_samp"`, `"r0_samp"`,
#'        `"c0_samp"`, `"swsh_samp"`). Default: `"curveball"`
#'
#' @param n_draws   The number of null tables. Default: `999`
#'
#' @param n_swaps   For the sequential models, the steps each null table
#'        takes from the observed table: curveball trades, successful swaps
#'        (`"independent_swap"`) or attempted swaps (`"trial_swap"`).
#'        `NULL` (default) picks 20 \eqn{\times} the number of samples
#'        (curveball trades), 10 \eqn{\times} the number of presences
#'        (independent swaps) or 1,000 \eqn{\times} it (trial swaps), and
#'        at least 1,000: enough for NODF's null mean and sd to settle in
#'        ecodive's tests, where FALCON's 5 \eqn{\times} the number of
#'        samples was not.
#'
#' @param alternative   `"greater"` (more nested than the null tables),
#'        `"less"` or `"two.sided"`. Default: `"greater"`
#'
#' @details
#'
#' **Null models** (names as vegan's `commsim`):
#'
#' | `null_model` | Keeps | How | WNODF's values |
#' |:--|:--|:--|:--|
#' | `"r00"` | the number of presences | presences in random cells (Wright et al. 1998) | dealt freely (vegan's `r00_samp`) |
#' | `"r0"` | each sample's richness | each sample's presences in random features | within samples (`r0_samp`) |
#' | `"r1"` | each sample's richness | features drawn with probability \eqn{\propto} their frequency | within samples |
#' | `"r2"` | each sample's richness | \eqn{\propto} squared frequency | within samples |
#' | `"c0"` | each feature's frequency | each feature's presences in random samples (Jonsson 2001) | within features (`c0_samp`) |
#' | `"curveball"` | both | `n_swaps` trades: two random samples pool the features only one of them has and deal them back (Strona et al. 2014) | dealt freely |
#' | `"quasiswap"` | both | a table with the margins but counts that may exceed 1, reduced to 0/1 by 2 \eqn{\times} 2 quasiswaps (Miklós & Podani 2004) | dealt freely (`swsh_samp`) |
#' | `"independent_swap"` | both | `n_swaps` successful checkerboard swaps (Gotelli & Entsminger 2001) | dealt freely |
#' | `"trial_swap"` | both | `n_swaps` attempted swaps (Miklós & Podani 2004) | dealt freely |
#'
#' **Which to use.** The models that keep both margins (`curveball`, the
#' default, `quasiswap` and the swaps) ask whether the table is more nested
#' than its samples' richness and its features' frequencies alone make it.
#' With `order = TRUE` they keep the decreasing-fill pattern too, so only
#' the overlaps vary: they are conservative (few false positives), as Ulrich
#' & Gotelli (2007) recommend. Models that keep one margin (`r0`, used by
#' the Earth Microbiome Project; `c0`) or none (`r00`) are liberal: most
#' real tables are "nested" against them, because uneven richness alone
#' creates nestedness (Ulrich et al. 2009). `curveball` and `quasiswap`
#' sample tables with both margins fast; `curveball` draws them uniformly
#' given enough trades.
#'
#' **quasiswap's last steps.** On large tables, the last counts above 1 can
#' sit where only a few rare pairs of cells can remove them (a feature found
#' in nearly every sample), and the ordinary swaps made meanwhile can take
#' minutes per table. After 100 \eqn{\times} (the number of presences)
#' proposals in a row that don't lower the counts, ecodive takes the rest of
#' that table's quasiswaps from the cells above 1 (the idea of vegan's
#' `greedyqswap`, which is slightly biased), so that each table takes about a
#' second; `n_greedy` says how many tables did. Prefer `"curveball"` for
#' large tables.
#'
#' **Statistics** (as vegan's `oecosimu()`): `z` = (observed − mean of the
#' null values) / their sd (\eqn{n-1} divisor); `p_value` = (the number of
#' null values at least as extreme + 1) / (`n_draws` + 1), and for
#' `"two.sided"`, \eqn{\min(1, (2 \min(n_\ge, n_\le) + 1) / (n + 1))}, with
#' \eqn{n_\ge} and \eqn{n_\le} the null values \eqn{\ge} and \eqn{\le} the
#' observed one, as vegan computes it. A null value within a relative
#' \eqn{10^{-12}} of the observed counts as equal to it, so that rounding
#' doesn't decide ties.
#'
#' **Differences from vegan.** Each null table is drawn independently (the
#' sequential models run a chain of their own from the observed table,
#' rather than vegan's one thinned chain), from ecodive's random number
#' generator (`seed`), so the tables differ from vegan's but come from the
#' same distribution; results are identical for any `cpus`. `z` is `NA`
#' (vegan: 0) when every null value is the same. Where no other table has
#' both margins (a perfectly nested table), the models that keep them can
#' only return the observed table: ecodive warns.
#'
#' Fewer `n_draws` (e.g. 99) are quicker for exploring; large tables with
#' many draws take time on one thread.
#'
#' @return A list of class `c('ecodive_nodf_test', 'ecodive_test')`: `statistic`
#'   (`c(nodf =)`, NODF or WNODF), `p_value`, `z`, `n_perm` (= `n_draws`),
#'   `null_mean`, `null_sd`, and `nodf_samples` and `nodf_features`, each a
#'   list of `statistic`, `null_mean`, `null_sd`, `z` and `p_value` for that
#'   part; `null_model`, `n_swaps` (the sequential models), `n_greedy`
#'   (`"quasiswap"`: how many null tables took greedy steps), `weighted`,
#'   `order`, `alternative`, `fill`. Attributes `nodf_perm` (the null values
#'   of NODF) and `parts_perm` (an `n_draws` \eqn{\times} 2 matrix of the
#'   parts' null values).
#'
#' @references
#' Gotelli, N. J., & Entsminger, G. L. (2001). Swap and fill algorithms in
#' null model analysis: rethinking the knight's tour. *Oecologia*, 129,
#' 281–291. \doi{10.1007/s004420100717}
#'
#' Jonsson, B. G. (2001). A null model for randomization tests of nestedness
#' in species assemblages. *Oecologia*, 127, 309–313.
#' \doi{10.1007/s004420000601}
#'
#' Miklós, I., & Podani, J. (2004). Randomization of presence-absence
#' matrices: comments and new algorithms. *Ecology*, 85, 86–92.
#' \doi{10.1890/03-0101}
#'
#' Strona, G., Nappo, D., Boccacci, F., Fattorini, S., & San-Miguel-Ayanz,
#' J. (2014). A fast and unbiased procedure to randomize ecological binary
#' matrices with fixed row and column totals. *Nature Communications*, 5,
#' 4114. \doi{10.1038/ncomms5114}
#'
#' Ulrich, W., & Gotelli, N. J. (2007). Null model analysis of species
#' nestedness patterns. *Ecology*, 88, 1824–1831. \doi{10.1890/06-1208.1}
#'
#' Ulrich, W., Almeida-Neto, M., & Gotelli, N. J. (2009). A consumer's guide
#' to nestedness analysis. *Oikos*, 118, 3–17.
#' \doi{10.1111/j.1600-0706.2008.17053.x}
#'
#' Wright, D. H., Patterson, B. D., Mikkelson, G. M., Cutler, A., & Atmar,
#' W. (1998). A comparative analysis of nested subset patterns of species
#' composition. *Oecologia*, 113, 1–20. \doi{10.1007/s004420050348}
#'
#' @seealso [nodf()], [plot.ecodive_test()]
#'
#' @export
#' @examples
#'     # Are richer samples' features a superset of poorer ones'?
#'     res <- nodf_test(ex_counts, n_draws = 99)
#'     res
#'
#'     # Against a liberal null model: each sample's richness kept.
#'     nodf_test(ex_counts, null_model = 'r0', n_draws = 99)
#'
#'     # Weighted NODF, the values shuffled onto curveball tables.
#'     nodf_test(ex_counts, weighted = TRUE, n_draws = 99)
#'
#'     plot(res)
nodf_test <- function (
    counts, weighted = FALSE, order = TRUE, null_model = 'curveball',
    n_draws = 999L, n_swaps = NULL, alternative = 'greater', wbinary = FALSE,
    margin = 1L, seed = 0L, cpus = n_cpus() ) {

  nodf_test_core(
    counts, weighted, order, null_model, n_draws, n_swaps, alternative,
    wbinary, margin, seed, cpus )
}



#------------------------------------------------------------------------------
# The checked table and settings, for the functions above.
#------------------------------------------------------------------------------
nodf_input <- function (env = parent.frame()) {

  validate_counts(env)
  validate_margin(env)

  counts <- env$counts
  if (is.logical(counts) && is.matrix(counts)) storage.mode(counts) <- 'double'
  vals <- switch(get_matrix_package(counts), base = counts, slam = counts$v, Matrix = counts@x)
  if (!is.numeric(vals))
    stop('`counts` must be numeric.', call. = FALSE)

  flag <- function (x, nm) {
    if (!is.logical(x) || length(x) != 1L || is.na(x))
      stop('`', nm, '` must be TRUE or FALSE.', call. = FALSE)
    x
  }
  order   <- flag(env$order, 'order')
  wbinary <- flag(env$wbinary, 'wbinary')

  margin <- env$margin
  smp <- count_samples(counts, margin)
  fts <- count_samples(counts, 3L - margin)
  list(
    counts   = counts,
    margin   = margin,
    order    = order,
    wbinary  = wbinary,
    samples  = if (is.null(smp$labels)) as.character(seq_len(smp$n)) else smp$labels,
    features = if (is.null(fts$labels)) as.character(seq_len(fts$n)) else fts$labels )
}


nodf_observed <- function (counts, weighted, order, wbinary, margin) {

  info <- nodf_input()
  res  <- .Call(C_nodf, info$counts, info$margin, weighted, info$order, info$wbinary)
  n <- length(info$samples)
  D <- length(info$features)

  # The plotted order: by decreasing fill (then total, for WNODF), ties in
  # the table's order; or as given.
  if (info$order) {
    so <- if (weighted) order(-res$row_fill, -res$row_total) else order(-res$row_fill)
    fo <- if (weighted) order(-res$col_fill, -res$col_total) else order(-res$col_fill)
  }
  else { so <- seq_len(n); fo <- seq_len(D) }

  cells <- cbind(
    sample  = match(res$cell_row, so),
    feature = match(res$cell_col, fo),
    value   = if (weighted) res$cell_val else rep(1, length(res$cell_val)) )

  out <- stats::setNames(res$stat, c('nodf', 'nodf_samples', 'nodf_features'))
  method <- if (weighted) 'weighted_nodf' else 'nodf'
  attr(out, 'method')   <- method
  attr(out, 'order')    <- info$order
  attr(out, 'fill')     <- length(res$cell_val) / (as.double(n) * D)
  if (weighted) attr(out, 'wbinary') <- info$wbinary
  attr(out, 'samples')  <- info$samples[so]
  attr(out, 'features') <- info$features[fo]
  attr(out, 'cells')    <- cells
  class(out) <- 'ecodive_nodf'
  out
}



#------------------------------------------------------------------------------
# The test.
#   null_tables  Internal hook, for exact comparisons with other software: a
#                list of numeric tables (samples x features, as `counts` with
#                margin = 1) used as the null tables instead of drawing them.
#------------------------------------------------------------------------------
nodf_test_core <- function (
    counts, weighted = FALSE, order = TRUE, null_model = 'curveball',
    n_draws = 999L, n_swaps = NULL, alternative = 'greater', wbinary = FALSE,
    margin = 1L, seed = 0L, cpus = n_cpus(), null_tables = NULL ) {

  if (!is.logical(weighted) || length(weighted) != 1L || is.na(weighted))
    stop('`weighted` must be TRUE or FALSE.', call. = FALSE)
  null_model <- niche_match(
    null_model, names(NODF_NULL_MODELS), '`null_model`', aliases = NODF_NULL_ALIASES )
  alternative <- niche_match(alternative, c('greater', 'less', 'two.sided'), '`alternative`')

  if (!is.null(null_tables)) n_draws <- length(null_tables)
  if (!is.numeric(n_draws) || length(n_draws) != 1L || is.na(n_draws) ||
      n_draws < 1 || n_draws > .Machine$integer.max || n_draws %% 1 != 0)
    stop('`n_draws` must be a whole number of at least 1.', call. = FALSE)
  n_draws <- as.integer(n_draws)

  seq_model <- null_model %in% c('curveball', 'independent_swap', 'trial_swap')
  if (is.null(n_swaps)) n_swaps <- -1L
  else {
    if (!is.numeric(n_swaps) || length(n_swaps) != 1L || is.na(n_swaps) ||
        n_swaps < 0 || n_swaps > .Machine$integer.max || n_swaps %% 1 != 0)
      stop('`n_swaps` must be NULL or a whole number of at least 0.', call. = FALSE)
    n_swaps <- as.integer(n_swaps)
  }
  validate_seed()
  validate_cpus()

  info <- nodf_input()
  n <- length(info$samples)
  D <- length(info$features)

  if (!is.null(null_tables)) {
    null_tables <- lapply(null_tables, function (m) {
      m <- as.matrix(m)
      if (!identical(as.integer(dim(m)), c(n, D)) || !is.numeric(m))
        stop('Each null table must be a numeric ', n, ' x ', D, ' matrix.', call. = FALSE)
      storage.mode(m) <- 'double'
      m
    })
  }

  st <- .Call(
    C_nodf_test, info$counts, info$margin, weighted, info$order, info$wbinary,
    NODF_NULL_MODELS[[null_model]], NODF_SHUFFLE[[null_model]], n_draws,
    n_swaps, seed, cpus, null_tables )

  if (is.null(null_tables) && st$nested)
    warning(
      'No other table has the observed margins (every pair of samples is ',
      'nested), so every "', null_model, '" null table is the observed one.',
      call. = FALSE )
  if (st$n_failed > 0)  # nocov start: no such table is known
    warning(
      st$n_failed, ' of ', n_draws, ' quasiswap null tables still had counts ',
      'above 1 after a long run without progress; they are left out.', call. = FALSE )  # nocov end

  obs  <- st$obs
  null <- st$null
  summ <- lapply(1:3, function (k) nodf_summary(obs[[k]], null[, k], alternative))

  fill <- nodf_fill(info)
  part <- function (s) list(
    statistic = s$statistic, null_mean = s$null_mean, null_sd = s$null_sd,
    z = s$z, p_value = s$p_value )

  parts <- null[, 2:3, drop = FALSE]
  colnames(parts) <- c('nodf_samples', 'nodf_features')

  res <- new_ecodive_test(
    class         = 'ecodive_nodf_test',
    title         = NODF_TITLES[[if (weighted) 'weighted_nodf' else 'nodf']],
    statistic     = c(nodf = obs[[1]]),
    p_value       = summ[[1]]$p_value,
    z             = summ[[1]]$z,
    n_perm        = n_draws,
    null_mean     = summ[[1]]$null_mean,
    null_sd       = summ[[1]]$null_sd,
    nodf_samples  = part(summ[[2]]),
    nodf_features = part(summ[[3]]),
    null_model    = if (is.null(null_tables)) null_model else 'supplied',
    n_swaps       = if (seq_model && is.null(null_tables)) st$n_swaps,
    n_greedy      = if (null_model == 'quasiswap' && is.null(null_tables)) st$n_greedy,
    weighted      = weighted,
    order         = info$order,
    alternative   = alternative,
    fill          = fill,
    perm          = null[, 1],
    permutation   = paste(if (is.null(null_tables)) null_model else 'supplied', 'null tables') )
  attr(res, 'parts_perm') <- parts
  res
}


# The share of non-zero cells.
nodf_fill <- function (info) {
  nz <- switch(
    get_matrix_package(info$counts),
    base   = sum(info$counts > 0, na.rm = TRUE),
    slam   = sum(info$counts$v > 0),
    Matrix = sum(info$counts@x > 0) )
  nz / (as.double(length(info$samples)) * length(info$features))
}


# z and p of one statistic against its null values, as vegan's oecosimu()
# (two-sided: min(1, (2 min(n_ge, n_le) + 1) / (n + 1))), with null values
# within a relative 1e-12 of the observed counted as equal.
nodf_summary <- function (obs, null, alternative) {
  null <- null[!is.na(null)]
  n    <- length(null)
  if (is.na(obs) || n == 0)
    return (list(statistic = obs, null_mean = NA_real_, null_sd = NA_real_,
                 z = NA_real_, p_value = NA_real_))
  mu  <- mean(null)
  sdv <- if (n > 1) stats::sd(null) else NA_real_
  z   <- if (!is.na(sdv) && sdv > 1e-12 * max(abs(null))) (obs - mu) / sdv else NA_real_
  tol <- 1e-12 * pmax(abs(obs), abs(null))
  ge  <- sum(null >= obs - tol)
  le  <- sum(null <= obs + tol)
  p   <- switch(
    alternative,
    greater   = (ge + 1) / (n + 1),
    less      = (le + 1) / (n + 1),
    two.sided = min(1, (2 * min(ge, le) + 1) / (n + 1)) )
  list(statistic = obs, null_mean = mu, null_sd = sdv, z = z, p_value = p)
}



#------------------------------------------------------------------------------
# Null tables, for the tests: a list of n_draws dense samples x features
# matrices (0/1, or the observed values dealt onto the presences when
# `weighted`), with attribute `greedy` (how many quasiswap tables took greedy
# steps; `stall` sets the proposals without progress before they start).
#------------------------------------------------------------------------------
nodf_null_tables <- function (
    counts, null_model = 'curveball', n_draws = 1L, n_swaps = NULL,
    weighted = FALSE, seed = 0L, margin = 1L, stall = NULL ) {
  null_model <- niche_match(
    null_model, names(NODF_NULL_MODELS), '`null_model`', aliases = NODF_NULL_ALIASES )
  .Call(
    C_nodf_null_tables, counts, as.integer(margin), weighted,
    NODF_NULL_MODELS[[null_model]], NODF_SHUFFLE[[null_model]], as.integer(n_draws),
    if (is.null(n_swaps)) -1L else as.integer(n_swaps), as.integer(seed),
    if (is.null(stall)) -1 else as.double(stall) )
}



#------------------------------------------------------------------------------
# Printing and plotting.
#------------------------------------------------------------------------------

#' @export
print.ecodive_nodf <- function (x, digits = max(3L, getOption('digits') - 3L), ...) {
  method <- attr(x, 'method', exact = TRUE)
  title  <- if (!is.null(method) && method %in% names(NODF_TITLES)) NODF_TITLES[[method]] else 'Nestedness'
  cat(title, '\n\n', sep = '')
  v <- unclass(x)
  attributes(v) <- NULL
  names(v) <- names(x)
  print(v, digits = digits)
  fill  <- attr(x, 'fill', exact = TRUE)
  order <- attr(x, 'order', exact = TRUE)
  cat('\n', length(attr(x, 'samples', exact = TRUE)), ' samples x ',
      length(attr(x, 'features', exact = TRUE)), ' features, fill ',
      if (is.null(fill)) 'NA' else formatC(fill, digits = digits, format = 'g'),
      if (isTRUE(order)) ', sorted by fill' else if (isFALSE(order)) ', in the order given',
      '\n', sep = '')
  invisible(x)
}


#' Plot a Nestedness Result
#'
#' The table packed for nestedness: samples (rows, top to bottom) and
#' features (columns, left to right) in the order NODF used, sorted by
#' decreasing fill with `order = TRUE`, the non-zero cells dark (shaded by
#' value for WNODF), as vegan's `plot.nestednodf()` draws it. A nested table
#' fills the top-left corner.
#'
#' @param x   A result of [nodf()] or [weighted_nodf()].
#'
#' @param ...   Passed to [graphics::image()] (e.g. `main`, `col`).
#'
#' @return `x`, invisibly.
#'
#' @export
#' @examples
#'     plot(nodf(ex_counts))
#'     plot(weighted_nodf(ex_counts))
plot.ecodive_nodf <- function (x, ...) {

  cells <- attr(x, 'cells', exact = TRUE)
  smp   <- attr(x, 'samples', exact = TRUE)
  fts   <- attr(x, 'features', exact = TRUE)
  if (is.null(cells) || is.null(smp) || is.null(fts))
    stop('`x` has no table to plot: make it with nodf() or weighted_nodf().', call. = FALSE)

  n <- length(smp)
  D <- length(fts)
  weighted <- identical(attr(x, 'method', exact = TRUE), 'weighted_nodf')

  # z[feature, sample], samples drawn top to bottom.
  z <- matrix(NA_real_, D, n)
  v <- if (weighted) log1p(cells[, 'value']) else rep(1, nrow(cells))
  z[cbind(cells[, 'feature'], n + 1L - cells[, 'sample'])] <- v

  method <- attr(x, 'method', exact = TRUE)
  title  <- if (!is.null(method) && method %in% names(NODF_TITLES)) NODF_TITLES[[method]] else 'Nestedness'
  sub <- sprintf(
    'NODF = %s (samples %s, features %s)', plot_num(x[[1]]), plot_num(x[[2]]), plot_num(x[[3]]) )
  if (weighted) sub <- sub('NODF', 'WNODF', sub, fixed = TRUE)

  args <- list(...)
  plot_do(
    graphics::image, c(list(x = seq_len(D), y = seq_len(n), z = z), args),
    list(
      main = title, sub = sub, xlab = 'Features', ylab = 'Samples',
      col  = if (weighted) grDevices::grey.colors(32, start = 0.75, end = 0.05) else 'grey20',
      axes = FALSE, useRaster = n * D > 1e4 ))
  graphics::box()

  invisible(x)
}


#' @export
test_details.ecodive_nodf_test <- function (x, digits) {
  fmt  <- function (v) if (is.null(v) || is.na(v)) 'NA' else trimws(formatC(v, digits = digits, format = 'g'))
  fmtp <- function (v) if (is.null(v) || is.na(v)) 'NA' else format.pval(v, digits = digits)
  part <- function (lab, p) paste0(
    lab, ': ', fmt(p$statistic), ' (null ', fmt(p$null_mean), ' +/- ',
    fmt(p$null_sd), ', z = ', fmt(p$z), ', p = ', fmtp(p$p_value), ')' )
  c(
    paste0('Null mean: ', fmt(x$null_mean), ', sd: ', fmt(x$null_sd)),
    part('Samples', x$nodf_samples),
    part('Features', x$nodf_features),
    paste0(
      'Null model: ', x$null_model,
      if (!is.null(x$n_swaps)) paste0(' (', x$n_swaps, ' steps per table)'),
      '; alternative: ', x$alternative,
      if (isTRUE(x$order)) '; sorted by fill' else '; in the order given') )
}


#' @rdname plot.ecodive_test
#' @export
plot.ecodive_nodf_test <- function (x, type = 'null', ...) {
  test_plot_type(type, 'null')
  args <- list(...)
  nm   <- if (isTRUE(x$weighted)) 'WNODF' else 'NODF'
  dflt <- list(
    xlab = sprintf('%s in %d null tables (%s)', nm, x$n_perm, x$null_model),
    sub  = sprintf('%s = %s, p = %s, z = %s', nm, plot_num(x$statistic),
                   plot_p(x$p_value), plot_num(x$z)) )
  do.call(test_plot_null, c(list(x), args, dflt[setdiff(names(dflt), names(args))]))
}
