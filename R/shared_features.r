# Copyright (c) 2026 ecodive authors
# Licensed under the MIT License: https://opensource.org/license/mit
#
# shared_features(): the features each group of samples has, and how many
# are in each exclusive combination of groups, drawn as a Venn diagram or an
# UpSet plot. A feature is in a group by core_features()'s rule applied to
# the group's samples (src/feature_prevalence.c does the one pass over the
# table). The counting is ecodive's own (see plans/shared_features.md). The
# UpSet plot follows the layout and defaults of UpSetR (MIT; Conway, Lex &
# Gehlenborg 2017), ComplexUpset (MIT) and UpSetPlot (BSD-3): bars of the
# intersections' sizes above a matrix of dots, the groups' set sizes as bars
# to the left, the 40 largest intersections ordered by size or by degree, and
# empty ones not drawn. Those are layout ideas restated, not code: no code was
# copied from them. The Venn shapes are those of plot.ecodive_varpart()
# (R/plot_varpart.r), with a new five-set layout.



#' Shared Features of Groups (Venn and UpSet)
#'
#' Which features (taxa, ASVs, genes) each group of samples has, and how
#' many are shared by each combination of groups: the counts that a Venn
#' diagram or an UpSet plot of shared features shows. A feature is **in** a
#' group when its value is above `detection` in at least a fraction
#' `prevalence` of the group's samples (and in at least one), the rule of
#' [core_features()]. The result has one row for each combination of groups
#' that some features are in exactly, which its
#' [plot()][plot.ecodive_shared_features] draws.
#'
#' @inheritParams core_features
#' @inheritParams documentation
#'
#' @param groups  The group of each sample (a body site, a treatment, a
#'        host, ...): one value per sample, matched to the samples by name
#'        when both are named, else in the samples' order; or, with `data`,
#'        the name of one of its columns. At least 2 groups are needed.
#'        Groups are in the order of a factor's levels, else sorted. Samples
#'        whose group is `NA` are left out.
#'
#' @param prevalence  A feature is in a group when it is above `detection` in
#'        **at least** this fraction of the group's samples, and in at least
#'        one. A number from 0 to 1. Default: `0`, in any one of the group's
#'        samples (see **Details**).
#'
#' @return A data frame of class `c("ecodive_shared_features", "data.frame")`
#'   with one row for each **exclusive** intersection that is not empty: each
#'   combination of groups that some features are in, and in no other group.
#'   These are the regions of a Venn diagram and the bars of an UpSet plot.
#'   Rows are ordered by `n_features` (descending), then by `degree`, then by
#'   the groups' order (combinations with earlier groups first). Columns:
#'   \describe{
#'     \item{`groups`}{The groups of the intersection, joined by `" & "`.}
#'     \item{`degree`}{Their number.}
#'     \item{`n_features`}{The number of features in exactly these groups.}
#'     \item{`share_features`}{`n_features` over the number of features in
#'       any group.}
#'     \item{`n_inclusive`}{The number of features in all of these groups,
#'       whether or not they are also in others (ComplexUpset's "inclusive
#'       intersection", ComplexHeatmap's `mode = "intersect"`).}
#'     \item{`mean_abundance`}{The sum, over the intersection's features, of
#'       each feature's abundance: its mean value in the samples of each
#'       group it is in, summed over those groups and divided by the number
#'       of groups, so that each group counts equally whatever its number of
#'       samples, and a feature's values in groups it is not in don't count.
#'       Relative abundances with `norm = "percent"`. This is the value of
#'       MicEco's `ps_venn(weight = TRUE)` (see **Details**).}
#'     \item{`share_abundance`}{`mean_abundance` over its sum over all the
#'       rows.}
#'   }
#'   Attributes:
#'   \describe{
#'     \item{`method`}{`"shared_features"`.}
#'     \item{`detection`, `prevalence`, `norm`}{As used.}
#'     \item{`n_samples`}{The samples in each group (a named integer).}
#'     \item{`set_sizes`}{The number of features in each group (a named
#'       integer).}
#'     \item{`patterns`}{A logical matrix, one row per row of the result and
#'       one column per group: the groups of each intersection.}
#'     \item{`members`}{A list with the names of the features of each row
#'       (their indices if they have none), named by `groups`.}
#'     \item{`presence`}{A logical matrix of every feature (rows, named)
#'       \eqn{\times}{x} group: whether the feature is in the group.}
#'     \item{`n_absent`}{The number of features in no group, which no row
#'       counts.}
#'     \item{`n_left_out`}{The samples left out: those whose group is `NA`,
#'       and those whose values are all 0.}
#'   }
#'
#' @details
#' **What "in a group" means.** Most papers, and MicEco's `ps_venn()` by
#' default, count a feature as in a group when it has any reads in any of
#' the group's samples: here `detection = 0` and `prevalence = 0`, the
#' defaults. A group's set then grows with its number of samples and their
#' depth, so groups of unequal size or depth give misleading diagrams (Shade
#' & Handelsman 2012): a larger group "has" more features just by being
#' sampled more. Compare groups with equal numbers of samples, rarefied to
#' the same depth ([rarefy()]), or ask for a feature in a share of the
#' group's samples: `prevalence = 0.5` makes each group's set its core, as
#' [core_features()] with `groups` finds it. A `detection` above 0 (with
#' `norm = "percent"`, a relative abundance such as `0.001`, 0.1%) ignores
#' features too rare to be detected in every sample.
#'
#' Detection is strict and prevalence inclusive: a feature is in a group of
#' \eqn{n} samples when it is above `detection` in at least \eqn{\lceil p \,
#' n \rceil}{ceiling(p n)} of them (at least 1), as in [core_features()].
#'
#' **Exclusive intersections.** Each row counts the features in exactly its
#' groups: a feature in groups A, B and C is counted in the row `A & B & C`
#' only, not in `A & B`. These are the numbers in a Venn diagram's regions
#' and on the bars of UpSetR's, ComplexUpset's (`mode = "distinct"`) and
#' UpSetPlot's plots. A group's set size is the sum of the `n_features` of
#' the rows that include it; `n_inclusive` gives the features shared by the
#' groups of a row whatever else they are in.
#'
#' **MicEco.** `prevalence` is MicEco's `fraction` (both inclusive; MicEco
#' has no detection limit, so keep `detection = 0`): the regions of
#' `ps_venn(ps, group, fraction = p, plot = FALSE)` are the `members` of
#' `shared_features(counts, group, prevalence = p)`, and the values of its
#' `weight = TRUE` diagram are `mean_abundance` (with `relative = FALSE`, of
#' `norm = "none"`).
#'
#' **ampvis2.** `amp_venn(data, group_by, cut_a, cut_f)` (at most 3 groups)
#' puts an OTU in a group by the same rule, with `detection = cut_a / 100`
#' and `prevalence = cut_f / 100` (its abundance is strictly above `cut_a`%
#' in at least `cut_f`% of the group's samples): its regions are those of
#' `shared_features()`, except at `cut_f = 0`, where ampvis2 puts every OTU
#' in every group. Its percentages differ from `share_abundance`: they are
#' each region's share of the features' abundances averaged over all the
#' groups (not only those a feature is in), with the features in no group
#' ("Non-core") in the total.
#'
#' **Feature lists.** `attr(x, "members")` lists the features of each row,
#' as MicEco's `ps_venn(plot = FALSE)` does, and `attr(x, "presence")` says
#' which groups each feature is in.
#'
#' The one pass over the table is threaded over features and keeps sparse
#' tables sparse; the result is the same for any `cpus`.
#'
#' @section Same names in other packages:
#' MicEco has `ps_venn()`, ampvis2 `amp_venn()`, UpSetR and ComplexUpset
#' `upset()`, and gplots `venn()`. None is masked.
#'
#' @inheritSection documentation Input Types
#'
#' @references
#' Lex, A., Gehlenborg, N., Strobelt, H., Vuillemot, R., & Pfister, H.
#' (2014). UpSet: visualization of intersecting sets. *IEEE Transactions on
#' Visualization and Computer Graphics*, 20, 1983–1992.
#' \doi{10.1109/TVCG.2014.2346248}
#'
#' Conway, J. R., Lex, A., & Gehlenborg, N. (2017). UpSetR: an R package for
#' the visualization of intersecting sets and their properties.
#' *Bioinformatics*, 33, 2938–2940. \doi{10.1093/bioinformatics/btx364}
#'
#' Shade, A., & Handelsman, J. (2012). Beyond the Venn diagram: the hunt
#' for a core microbiome. *Environmental Microbiology*, 14, 4–12.
#' \doi{10.1111/j.1462-2920.2011.02585.x}
#'
#' @seealso [plot.ecodive_shared_features()]; [core_features()] for the
#'   features most samples share; [indicator_species()] for features
#'   associated with a group; [da_test()] for differences in abundance.
#'
#' @export
#' @examples
#'     # ex_counts has 4 samples: Saliva, Gums, Nose and Stool.
#'     res <- shared_features(ex_counts, c('oral', 'oral', 'skin', 'gut'))
#'     res
#'     attr(res, 'members')
#'     plot(res)
#'
#'     # Above 1% relative abundance.
#'     res <- shared_features(ex_counts, 1:4, detection = 0.01)
#'     res
#'     plot(res)
#'     plot(res, 'venn')
#'
shared_features <- function (
    counts, groups, data = NULL, detection = 0, prevalence = 0,
    norm = 'percent', margin = 1L, cpus = n_cpus() ) {

  if (missing(groups) || is.null(groups))
    stop('`groups` is required: the group of each sample.', call. = FALSE)

  info <- core_input(grids = FALSE)
  shared_compute(info)
}



#------------------------------------------------------------------------------
# shared_features() from core_input()'s list.
#------------------------------------------------------------------------------
shared_compute <- function (info) {

  lev <- info$lev
  G   <- length(lev)

  st <- .Call(
    C_feature_prevalence, info$counts, info$margin,
    if (info$norm == 'percent') NORM_PERCENT else NORM_NONE,
    as.integer(info$code), G, info$detection, numeric(0), info$cpus )

  n_g <- stats::setNames(as.integer(st$n_samples), lev)
  if (sum(n_g > 0) < 2)
    stop(
      'shared_features() needs at least 2 groups with samples; `groups` has ',
      if (G == 1) paste('only', name_list(lev)) else
        paste0(sum(n_g > 0), ' (', name_list(lev[n_g > 0]), ')'),
      '.', call. = FALSE )

  # Each feature is in each group, or not (features x groups).
  np       <- matrix(st$n_present[, , 1L], G)
  presence <- t(np >= core_needed(info$prevalence, n_g))
  dimnames(presence) <- list(info$features, lev)

  in_any <- rowSums(presence) > 0
  # Each feature's abundance, as MicEco's ps_venn(weight = TRUE): its mean
  # value in each group it is in, summed, over the number of groups (with
  # samples). Each group counts equally, whatever its number of samples.
  has   <- n_g > 0
  gm    <- st$sum / ifelse(has, n_g, 1)
  abund <- colSums(gm * t(presence)) / sum(has)
  P      <- presence[in_any, , drop = FALSE]

  # Each feature's pattern as a number (exact in a double up to 52 groups),
  # else as a string of 0s and 1s.
  if (G <= 52L) {
    key <- numeric(nrow(P))
    for (g in seq_len(G)) key <- key + P[, g] * 2 ^ (g - 1L)
  }
  else {
    key <- do.call(paste0, lapply(seq_len(G), function (g) as.integer(P[, g])))
  }
  u   <- unique(key)
  idx <- match(key, u)
  n   <- tabulate(idx, length(u))
  M   <- P[!duplicated(idx), , drop = FALSE]
  dimnames(M) <- list(NULL, lev)
  deg <- as.integer(rowSums(M))
  f   <- factor(idx, levels = seq_along(u))
  ab  <- vapply(split(abund[in_any], f), sum, numeric(1), USE.NAMES = FALSE)
  mem <- split(info$features[in_any], f)

  # Largest first, then by degree, then combinations of earlier groups first.
  o <- do.call(order, c(
    list(-n, deg), lapply(seq_len(G), function (g) !M[, g]), list(method = 'radix') ))
  M   <- M[o, , drop = FALSE]
  nm  <- apply(M, 1L, function (r) paste(lev[r], collapse = ' & '))
  if (length(nm) == 0) nm <- character(0)
  n   <- n[o]
  tot <- sum(abund[in_any])

  res <- data.frame(
    groups          = nm,
    degree          = deg[o],
    n_features      = n,
    share_features  = n / max(sum(n), 1L),
    n_inclusive     = shared_inclusive(M, n),
    mean_abundance  = ab[o],
    share_abundance = if (tot > 0) ab[o] / tot else ab[o],
    stringsAsFactors = FALSE )

  if (nrow(res) == 0)
    message(
      'No feature is in any group (', shared_rule(info$detection, info$prevalence, info$norm),
      '), so no row is returned.' )

  attr(res, 'method')     <- 'shared_features'
  attr(res, 'detection')  <- info$detection
  attr(res, 'prevalence') <- info$prevalence
  attr(res, 'norm')       <- info$norm
  attr(res, 'n_samples')  <- n_g
  attr(res, 'set_sizes')  <- stats::setNames(as.integer(colSums(presence)), lev)
  attr(res, 'patterns')   <- M
  attr(res, 'members')    <- stats::setNames(unname(mem[o]), nm)
  attr(res, 'presence')   <- presence
  attr(res, 'n_absent')   <- sum(!in_any)
  attr(res, 'n_left_out') <- sum(info$code < 0L)
  res <- set_display(res, title = 'Shared features')
  class(res) <- c('ecodive_shared_features', 'data.frame')
  res
}



#------------------------------------------------------------------------------
# The inclusive size of each exclusive intersection: for row r of the
# logical matrix M (intersections x groups) with n[r] features, the sum of
# n[s] over the rows s whose groups include all of row r's. A superset-sum
# (zeta) transform over all 2^G combinations when that is cheaper than
# comparing every pair of rows, which it is only for few groups.
#------------------------------------------------------------------------------
shared_inclusive <- function (M, n, zeta = ncol(M) <= 20L && nrow(M)^2 > 2^ncol(M)) {

  R <- nrow(M)
  G <- ncol(M)
  if (R == 0) return (integer(0))

  if (zeta) {
    code <- integer(R)
    for (g in seq_len(G)) code <- code + M[, g] * 2L ^ (g - 1L)
    f   <- numeric(2 ^ G)
    f[code + 1] <- n
    all <- seq_len(2 ^ G) - 1L
    for (g in seq_len(G)) {
      lo <- all[bitwAnd(all, 2L ^ (g - 1L)) == 0L]
      f[lo + 1] <- f[lo + 1] + f[lo + 2 ^ (g - 1L) + 1]
    }
    return (as.integer(f[code + 1]))
  }

  vapply(seq_len(R), function (r) {
    s <- M[r, ]
    as.integer(sum(n[rowSums(M[, s, drop = FALSE]) == sum(s)]))
  }, integer(1))
}



# The rule for "in a group", in words: "in any sample of the group", "above
# 0.1% in at least 50% of the group's samples".
shared_rule <- function (detection, prevalence, norm) {
  paste0(
    if (detection > 0) paste('above', core_det(detection, norm), ''),
    if (prevalence == 0) 'in any sample of the group'
    else sprintf("in at least %s of the group's samples", core_pct(prevalence)) )
}



#------------------------------------------------------------------------------
# print(): the header, e.g. "Shared features of 3 groups: 412 features in
# any group, 57 in all".
#------------------------------------------------------------------------------
shared_features_label <- function (x) {

  title <- plot_title(x, 'Shared features')
  ss    <- attr(x, 'set_sizes', exact = TRUE)
  if (is.null(ss) || !is.matrix(attr(x, 'presence', exact = TRUE))) return (title)

  # From `presence`, which still counts every feature after rows are taken
  # with `[`.
  pr <- attr(x, 'presence', exact = TRUE)
  k  <- rowSums(pr)
  c(
    sprintf(
      '%s of %d groups: %d features in any group, %d in all', title,
      length(ss), sum(k > 0), sum(k == length(ss)) ),
    sprintf(
      'Present: %s', shared_rule(
        attr(x, 'detection', exact = TRUE), attr(x, 'prevalence', exact = TRUE),
        attr(x, 'norm', exact = TRUE) )) )
}



#' Plot shared features
#'
#' Draws a [shared_features()] result as a Venn diagram or an UpSet plot: the
#' number of features in each exclusive combination of groups.
#'
#' @param x  A [shared_features()] result.
#'
#' @param type  What to draw:
#'   * `"auto"` (the default): a Venn diagram for 2 or 3 groups, an UpSet
#'     plot for 4 or more.
#'   * `"venn"`: a Venn diagram, for 2 to 5 groups: circles for 2 and 3,
#'     ellipses for 4 and 5. Each region shows its number of features, with
#'     its share of all the features in any group below (for 5 groups, the
#'     number only). The regions are all drawn about the same size, whatever
#'     their counts: the diagram is not to scale. The features in no group
#'     are counted in the corner.
#'   * `"upset"`: an UpSet plot (Lex et al. 2014), for any number of groups.
#'     A bar for each intersection (its number of features above it), and
#'     below it a matrix with a row per group, a dark dot where the
#'     intersection includes the group, joined by a line; to the left, each
#'     group's number of features. Groups are in their order in `x`.
#'
#' @param weighted  `TRUE` to weight the intersections by abundance (as
#'        MicEco's `weight`): a Venn region's percentage, and an UpSet bar's
#'        height, are then its `share_abundance`, the share of the features'
#'        mean relative abundance. Default: `FALSE`, shares of the number of
#'        features.
#'
#' @param n_intersections  For `type = "upset"`: the most intersections to
#'        draw, the largest first. Default: `40`, as UpSetR's `nintersects`.
#'
#' @param order_by  For `type = "upset"`: the order of the bars. `"size"`
#'        (the default, as UpSetR's `order.by = "freq"` and ComplexUpset's
#'        `"cardinality"`): largest first, ties by degree; `"degree"` (as
#'        UpSetPlot's default): intersections of fewer groups first, then the
#'        largest. Remaining ties go by the groups' order.
#'
#' @param col  The groups' colours, one per group: the Venn diagram's
#'        shapes, or the UpSet plot's set-size bars. Default: `NULL`,
#'        [grDevices::hcl.colors()]'s `"Dark 3"` palette for the Venn diagram
#'        and dark grey for the UpSet plot.
#'
#' @param ...  Passed on to [graphics::plot.default()], such as `main`,
#'        `sub` or `cex`.
#'
#' @return `x`, invisibly.
#'
#' @seealso [shared_features()]
#'
#' @export
#' @examples
#'     groups <- c('oral', 'oral', 'skin', 'gut')
#'     res <- shared_features(ex_counts, groups)
#'     plot(res)
#'     plot(res, weighted = TRUE)
#'     plot(res, 'upset')
#'
plot.ecodive_shared_features <- function (
    x, type = c('auto', 'venn', 'upset'), weighted = FALSE,
    n_intersections = 40L, order_by = c('size', 'degree'), col = NULL, ...) {

  args <- list(...)
  pat  <- attr(x, 'patterns', exact = TRUE)
  ss   <- attr(x, 'set_sizes', exact = TRUE)
  if (is.null(ss) || !is.matrix(pat) || nrow(pat) != nrow(x) ||
      is.null(attr(x, 'n_absent', exact = TRUE)))
    stop(
      '`x` must be a whole shared_features() result: its rows must match its ',
      '`patterns` attribute, which rows taken with `[` do not.', call. = FALSE )
  if (nrow(x) == 0)
    stop(
      '`x` has no features in any group to plot: lower `detection` or ',
      '`prevalence` in shared_features().', call. = FALSE )

  type <- test_plot_type(type, c('auto', 'venn', 'upset'))
  if (!isTRUE(weighted) && !isFALSE(weighted))
    stop('`weighted` must be TRUE or FALSE.', call. = FALSE)
  if (identical(order_by, c('size', 'degree'))) order_by <- 'size'
  if (!is.character(order_by) || length(order_by) != 1 || !order_by %in% c('size', 'degree'))
    stop('`order_by` must be "size" or "degree".', call. = FALSE)
  n_intersections <- plot_count(n_intersections, 'n_intersections')
  if (n_intersections < 1) stop('`n_intersections` must be at least 1.', call. = FALSE)

  G <- length(ss)
  if (type == 'auto') type <- if (G <= 3L) 'venn' else 'upset'
  if (type == 'venn' && G > 5L)
    stop(
      'A Venn diagram draws 2 to 5 groups, and `x` has ', G,
      ': use type = "upset".', call. = FALSE )

  if (type == 'venn') shared_plot_venn(x, names(ss), weighted, col, args)
  else shared_plot_upset(x, ss, weighted, n_intersections, order_by, col, args)

  invisible(x)
}



# A share as a percentage with 2 significant digits: "12%", "4.6%", "0%".
shared_pct <- function (v) {
  paste0(trimws(formatC(100 * v, digits = 2L, format = 'fg')), '%')
}


# The subtitle: the rule, what the percentages are of, and the samples left
# out.
shared_subtitle <- function (x, what) {
  paste(c(
    paste('Present', shared_rule(
      attr(x, 'detection', exact = TRUE), attr(x, 'prevalence', exact = TRUE),
      attr(x, 'norm', exact = TRUE) )),
    what, core_left_out(x) ), collapse = '; ')
}


shared_plot_venn <- function (x, lev, weighted, col, args) {

  G   <- length(lev)
  lay <- venn_layout(G)
  col <- if (is.null(col)) plot_palette(G) else rep_len(col, G)

  pat  <- attr(x, 'patterns', exact = TRUE)
  keys <- apply(pat, 1L, function (r) paste(which(r), collapse = ','))
  shr  <- if (weighted) x$share_abundance else x$share_features
  what <- if (G == 5L) NULL
          else if (weighted) '% of mean abundance'
          else sprintf('%% of %d features', sum(x$n_features))

  plot_do(
    graphics::plot.default, c(list(NA, NA), args),
    list(
      type = 'n', asp = 1, xlim = lay$xlim, ylim = lay$ylim, axes = FALSE,
      xlab = '', ylab = '', main = plot_title(x, 'Shared features'),
      sub = shared_subtitle(x, what) ))

  plot_venn_shapes(lay, lev, col)

  cex <- c(1, 0.95, 0.8, 0.7)[[G - 1L]]
  for (key in names(lay$labels)) {
    at <- lay$labels[[key]]
    i  <- match(key, keys)
    n  <- if (is.na(i)) 0L else x$n_features[[i]]
    if (G == 5L) {
      graphics::text(at[[1]], at[[2]], format(n), cex = cex)
    }
    else {
      graphics::text(at[[1]], at[[2]], format(n), adj = c(0.5, -0.05), cex = cex)
      graphics::text(
        at[[1]], at[[2]], shared_pct(if (is.na(i)) 0 else shr[[i]]),
        adj = c(0.5, 1.15), cex = 0.75 * cex, col = 'grey35' )
    }
  }

  graphics::text(
    lay$xlim[[2]], lay$ylim[[1]],
    paste('In no group:', attr(x, 'n_absent', exact = TRUE)),
    adj = c(1, 0), cex = 0.8, xpd = NA )
}


# The rows of the UpSet plot's bars, left to right: the `n_int` with the
# largest `val` (the bars' heights), ordered by size (largest first) or by
# degree (fewest groups first, then largest). Ties go by row order, which is
# by size, then degree, then the groups' order.
shared_upset_rows <- function (val, degree, n_int, order_by) {
  rows <- seq_along(val)
  keep <- utils::head(order(-val, rows, method = 'radix'), n_int)
  if (order_by == 'size') keep[order(-val[keep], keep, method = 'radix')]
  else keep[order(degree[keep], -val[keep], keep, method = 'radix')]
}


shared_plot_upset <- function (x, ss, weighted, n_int, order_by, col, args) {

  lev <- names(ss)
  G   <- length(lev)
  pat <- attr(x, 'patterns', exact = TRUE)
  val <- if (weighted) 100 * x$share_abundance else x$n_features

  keep <- shared_upset_rows(val, x$degree, n_int, order_by)
  R    <- length(keep)
  val  <- val[keep]
  pat  <- pat[keep, , drop = FALSE]
  lab  <- if (weighted) shared_pct(val / 100) else format(val, trim = TRUE)

  main <- plot_arg(args, 'main', plot_title(x, 'Shared features'))
  sub  <- plot_arg(args, 'sub', shared_subtitle(x, if (R < nrow(x))
            sprintf('the %d largest of %d intersections', R, nrow(x))))
  args <- plot_drop(args, c('main', 'sub'))
  bar_col <- if (is.null(col)) rep('grey25', G) else rep_len(col, G)

  old <- graphics::par(c('mai', 'mfrow', 'oma', 'cex'))
  on.exit({
    graphics::par(mfrow = old$mfrow)
    graphics::par(mai = old$mai, oma = old$oma, cex = old$cex)
  })

  hm <- min(0.55, max(0.3, 0.05 * G))
  graphics::par(oma = c(if (is.null(sub)) 0 else 1.5, 0, if (is.null(main)) 0.5 else 2.5, 0))
  graphics::layout(matrix(c(0L, 1L, 3L, 2L), 2L, byrow = TRUE), heights = c(1 - hm, hm), widths = c(0.25, 0.75))
  graphics::par(cex = 1)

  # The groups' names go in the matrix's left margin, which the bars share.
  name_w <- max(graphics::strwidth(lev, 'inch', cex = 0.8)) + 0.15
  left   <- max(name_w, 0.75)
  right  <- 0.15

  # 1. The intersections' bars.
  graphics::par(mai = c(0.05, left, 0.1, right))
  ymax <- max(val)
  plot_do(
    graphics::plot.default, c(list(NA, NA), args),
    list(
      type = 'n', xlim = c(0.5, R + 0.5), ylim = c(0, 1.15 * ymax), xaxs = 'i',
      yaxs = 'i', axes = FALSE, xlab = '', ylab = '' ))
  graphics::rect(seq_len(R) - 0.35, 0, seq_len(R) + 0.35, val, col = 'grey25', border = NA)
  bw  <- graphics::par('pin')[[1]] / R
  lcx <- max(0.4, min(0.75, 0.95 * bw / max(graphics::strwidth(lab, 'inch', cex = 1))))
  graphics::text(seq_len(R), val, lab, pos = 3, offset = 0.2, cex = lcx, xpd = NA)
  at <- pretty(c(0, ymax))
  if (!weighted) at <- at[at == round(at)]
  graphics::axis(2, at = at, las = 1, cex.axis = 0.75)
  graphics::mtext(
    if (weighted) 'Share of mean abundance (%)' else 'Features in exactly these groups',
    side = 2, line = 2.6, cex = 0.75 )

  # 2. The matrix: one row per group, the first at the top.
  graphics::par(mai = c(0.1, left, 0.05, right))
  graphics::plot.new()
  graphics::plot.window(xlim = c(0.5, R + 0.5), ylim = c(0.5, G + 0.5), xaxs = 'i', yaxs = 'i')
  y  <- G + 1L - seq_len(G)
  sh <- seq_len(G) %% 2L == 0L
  if (any(sh))
    graphics::rect(0.5, y[sh] - 0.5, R + 0.5, y[sh] + 0.5, col = 'grey95', border = NA)
  pin <- graphics::par('pin')
  dcx <- max(0.3, min(1.6, 0.6 * min(pin[[1]] / R, pin[[2]] / G) / (0.6 * graphics::par('cin')[[2]])))
  graphics::points(rep(seq_len(R), each = G), rep(y, R), pch = 16, cex = dcx, col = 'grey85')
  for (i in seq_len(R)) {
    yi <- y[pat[i, ]]
    if (length(yi) > 1L)
      graphics::segments(i, min(yi), i, max(yi), col = 'grey25', lwd = max(1, 2 * dcx))
    graphics::points(rep(i, length(yi)), yi, pch = 16, cex = dcx, col = 'grey25')
  }
  ncx <- max(0.4, min(0.8, 0.9 * pin[[2]] / G / graphics::par('csi')))
  graphics::mtext(lev, side = 2, at = y, las = 1, line = 0.3, cex = ncx)

  # 3. The groups' set sizes, growing to the left.
  graphics::par(mai = c(0.1, 0.1, 0.05, 0.05))
  graphics::plot.new()
  graphics::plot.window(xlim = c(1.1 * max(ss, 1), 0), ylim = c(0.5, G + 0.5), xaxs = 'i', yaxs = 'i')
  graphics::rect(ss, y - 0.3, 0, y + 0.3, col = bar_col, border = NA)
  graphics::mtext('Set size', side = 3, line = 0.1, cex = 0.7)
  if (max(ss) > 0)
    graphics::text(ss, y, ss, pos = 2, offset = 0.2, cex = min(0.7, ncx), xpd = NA)

  if (!is.null(main)) graphics::title(main = main, outer = TRUE, line = 0.5)
  if (!is.null(sub)) graphics::mtext(sub, side = 1, outer = TRUE, line = 0.3, cex = 0.8)
}
