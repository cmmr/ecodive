# Copyright (c) 2026 ecodive authors
# Licensed under the MIT License: https://opensource.org/license/mit



#' Plot an Alpha Diversity Test
#'
#' Plots one metric of an [alpha_test()] result: by default, boxplots of
#' the metric's values in each group with brackets between the groups
#' compared, labelled by their p-values; or the compared pairs' effects
#' with their confidence intervals; or, for a numeric variable, the values
#' against it. Nothing is recomputed: the plot is made from the result,
#' which keeps the values it tested (its `values` attribute).
#'
#' @param x  A result of [alpha_wilcoxon()], [alpha_ttest()],
#'        [alpha_kruskal()], [alpha_lm()], [alpha_cor()], or
#'        [alpha_test()].
#'
#' @param metric  Which metric to plot: a column name of the tested `x`,
#'        or its number. Default: the first.
#'
#' @param type  What to draw: `"box"` for boxplots of the values by group,
#'        with each sample a point and brackets between the pairs compared;
#'        `"forest"` for each compared pair's effect and interval (two-group
#'        tests, and the `pairwise = TRUE` results of [alpha_kruskal()] and
#'        [alpha_lm()]); or `"scatter"` for the values against a numeric
#'        variable ([alpha_cor()], and [alpha_lm()] whose term of interest
#'        is numeric). Default: `"scatter"` for a numeric variable,
#'        `"box"` otherwise.
#'
#' @param ...  Passed on to [graphics::boxplot()] (`"box"`) or
#'        [graphics::plot.default()] (`"forest"`, `"scatter"`), such as
#'        `main`, `sub`, `xlab`, `ylab`, `col` or `ylim`; they replace the
#'        defaults made from `x`.
#'
#' @details
#' The title is the test's name, " of ", and the metric: its display name
#' when it is an id of [alpha_div()] ("Kruskal-Wallis Test of Shannon
#' Diversity Index"), else its label as given. One metric is plotted at a
#' time.
#'
#' * `"box"`: a box per group. The brackets join the pairs that were
#'   compared, labelled with their p-values (adjusted, when the result has
#'   `p_adjusted`): the two groups of a two-group test, or every pair of a
#'   pairwise result. With more than 10 pairs, only those with a p-value of
#'   0.05 or less are drawn. The subtitle gives the overall test, for
#'   [alpha_kruskal()] (\eqn{H} and its p-value) and [alpha_lm()] (the
#'   term of interest's F-test, by `'terms'` or `'margin'`).
#' * `"forest"`: a row per pair, `"a - b"`: the Hodges-Lehmann estimate
#'   ([alpha_wilcoxon()]), the difference in means ([alpha_ttest()]), the
#'   difference in model means ([alpha_lm()]), each with its interval; or
#'   Dunn's \eqn{z} ([alpha_kruskal()]). Pairs with a p-value (adjusted,
#'   when it is) of 0.05 or less are filled.
#' * `"scatter"`: each sample's value against the variable, with the
#'   correlation and its p-value in the subtitle ([alpha_cor()]).
#'
#' @return `x`, invisibly.
#'
#' @name plot.ecodive_alpha_test
#' @export
#' @examples
#'     set.seed(1)
#'     counts <- matrix(rpois(24 * 30, 3), 24, 30)
#'     counts[17:24, 1:8] <- 0
#'     grp  <- rep(c('A', 'B', 'C'), each = 8)
#'     adiv <- sapply(c('shannon', 'observed'), alpha_div, counts = counts)
#'
#'     res <- alpha_kruskal(adiv, grp, pairwise = TRUE)
#'     plot(res)
#'     plot(res, metric = 'observed', type = 'forest')
#'
#'     res <- alpha_wilcoxon(adiv, grp, contrast = c('A', 'C'))
#'     plot(res, metric = 2)
#'
#'     plot(alpha_cor(adiv, rep(1:8, 3)))
#'
plot.ecodive_alpha_wilcoxon <- function (x, metric = NULL, type = NULL, ...) {
  alpha_plot(x, metric, type, ...)
}

#' @rdname plot.ecodive_alpha_test
#' @export
plot.ecodive_alpha_ttest <- function (x, metric = NULL, type = NULL, ...) {
  alpha_plot(x, metric, type, ...)
}

#' @rdname plot.ecodive_alpha_test
#' @export
plot.ecodive_alpha_kruskal <- function (x, metric = NULL, type = NULL, ...) {
  alpha_plot(x, metric, type, ...)
}

#' @rdname plot.ecodive_alpha_test
#' @export
plot.ecodive_alpha_lm <- function (x, metric = NULL, type = NULL, ...) {
  alpha_plot(x, metric, type, ...)
}

#' @rdname plot.ecodive_alpha_test
#' @export
plot.ecodive_alpha_cor <- function (x, metric = NULL, type = NULL, ...) {
  alpha_plot(x, metric, type, ...)
}



alpha_plot <- function (x, metric, type, ...) {

  id   <- attr(x, 'method', exact = TRUE)
  vals <- attr(x, 'values', exact = TRUE)
  if (is.null(id) || is.null(vals))
    stop(
      '`x` has no `values` attribute (or `method`), which its plot needs: ',
      'plot the result as returned.', call. = FALSE )

  metrics <- colnames(vals$x)
  if (is.null(metric)) metric <- 1L
  j <- if (is.character(metric) && length(metric) == 1L) match(metric, metrics)
       else if (is.numeric(metric) && length(metric) == 1L && metric == round(metric)) as.integer(metric)
       else NA_integer_
  if (is.na(j) || j < 1L || j > length(metrics))
    stop(
      '`metric` must be one of ', paste0('"', metrics, '"', collapse = ', '),
      ', or a number from 1 to ', length(metrics), '.', call. = FALSE )
  mname <- metrics[[j]]

  g       <- vals$groups
  numeric <- !is.null(g) && is.numeric(g) && !is.factor(g)
  pairs   <- alpha_plot_pairs(x, id, mname)

  choices <- c(
    if (!is.null(g) && !numeric) 'box',
    if (!is.null(pairs) && any(is.finite(pairs$effect))) 'forest',
    if (numeric) 'scatter' )
  if (!length(choices))
    stop('This result has no variable to plot the values by.', call. = FALSE)
  if (is.null(type)) type <- choices[[1]]
  if (!is.character(type) || length(type) != 1L || !type %in% choices)
    stop('`type` must be ', paste0('"', choices, '"', collapse = ' or '), ' for this result.', call. = FALSE)

  title <- paste(alpha_print_label_short(x), 'of', alpha_metric_name(mname))
  y     <- vals$x[, j]
  ok    <- !is.na(y)

  switch(type,
    box     = alpha_plot_box(y[ok], g[ok], pairs, title, mname, alpha_plot_sub(x, id, mname), ...),
    forest  = alpha_plot_forest(pairs, title, mname, ...),
    scatter = alpha_plot_scatter(y[ok], g[ok], title, mname, vals$name, alpha_plot_sub(x, id, mname), ...) )

  invisible(x)
}


# The test's name, for a plot's title.
alpha_print_label_short <- function (x) {
  nm <- alpha_print_label(x)
  sub(':.*$', '', nm)
}


# A metric's display name: METRICS' name for an alpha_div() id.
alpha_metric_name <- function (label) {
  i <- match(label, METRICS$id)
  if (is.na(i)) label else METRICS$name[[i]]
}


# The pairs compared for one metric: data.frame(group1, group2, effect,
# lower, upper, p), or NULL.
alpha_plot_pairs <- function (x, id, mname) {

  df <- if (id %in% c('alpha_wilcoxon', 'alpha_ttest')) x
        else attr(x, 'pairwise', exact = TRUE)
  if (!is.data.frame(df) || !nrow(df)) return (NULL)
  df <- df[df$metric == mname, , drop = FALSE]

  eff <- switch(id,
    alpha_wilcoxon = df$location_shift,
    alpha_ttest    = df$diff,
    alpha_kruskal  = if (!is.null(df$z)) df$z else rep(NaN, nrow(df)),
    alpha_lm       = df$estimate )
  lo <- if (!is.null(df$ci_lower)) df$ci_lower else rep(NaN, nrow(df))
  hi <- if (!is.null(df$ci_upper)) df$ci_upper else rep(NaN, nrow(df))
  p  <- if (!is.null(df$p_adjusted)) df$p_adjusted else df$p_value

  data.frame(
    group1 = as.character(df$group1),
    group2 = as.character(df$group2),
    effect = eff,
    lower  = lo,
    upper  = hi,
    p      = p,
    stringsAsFactors = FALSE )
}


# The subtitle: the overall test of the metric.
alpha_plot_sub <- function (x, id, mname) {
  row <- x[x$metric == mname, , drop = FALSE]
  if (!nrow(row)) return (NULL)
  if (id == 'alpha_kruskal')
    return (sprintf('H = %s, %s', alpha_fmt(row$h[[1]]), alpha_fmt_p(row$p_value[[1]])))
  if (id == 'alpha_cor')
    return (sprintf(
      '%s = %s, %s',
      if (identical(attr(x, 'correlation', exact = TRUE), 'spearman')) 'rho' else 'r',
      alpha_fmt(row$estimate[[1]]), alpha_fmt_p(row$p_value[[1]]) ))
  if (id == 'alpha_lm') {
    g <- attr(x, 'groups', exact = TRUE)
    if (!is.null(row$term) && !is.null(g) && g %in% row$term) {
      r <- row[row$term == g, , drop = FALSE]
      return (sprintf('%s: F = %s, %s', g, alpha_fmt(r$f[[1]]), alpha_fmt_p(r$p_value[[1]])))
    }
    if (identical(attr(x, 'by', exact = TRUE), 'overall'))
      return (sprintf('F = %s, %s', alpha_fmt(row$f[[1]]), alpha_fmt_p(row$p_value[[1]])))
  }
  NULL
}


alpha_fmt <- function (v) trimws(formatC(v, digits = 3, format = 'g'))

alpha_fmt_p <- function (p) {
  if (is.na(p)) return ('p = NA')
  if (p < 0.001) return ('p < 0.001')
  paste('p =', formatC(p, digits = 2, format = 'g'))
}


alpha_plot_box <- function (y, g, pairs, title, mname, sub, ...) {

  g <- droplevels(as.factor(g))

  # A two-group test of one group against the rest: those two boxes.
  if (!is.null(pairs) && nrow(pairs) == 1L && is.na(pairs$group2)) {
    rest <- make.unique(c(levels(g), 'others'))[[nlevels(g) + 1L]]
    g    <- factor(ifelse(g == pairs$group1, pairs$group1, rest), levels = c(pairs$group1, rest))
    pairs$group2 <- rest
  }
  else if (!is.null(pairs) && nrow(pairs) == 1L) {
    keep <- g %in% c(pairs$group1, pairs$group2)
    y <- y[keep]
    g <- droplevels(g[keep])
  }

  lev <- levels(g)
  if (!is.null(pairs)) {
    pairs <- pairs[!is.na(pairs$p) & pairs$group1 %in% lev & pairs$group2 %in% lev, , drop = FALSE]
    if (nrow(pairs) > 10L) pairs <- pairs[pairs$p <= 0.05, , drop = FALSE]
  }
  nb <- if (is.null(pairs)) 0L else nrow(pairs)

  rng  <- range(y)
  span <- diff(rng)
  if (!(span > 0)) span <- max(1, abs(rng[[1]]))
  step <- span * 0.08
  top  <- rng[[2]] + step * (nb + 0.5)

  args <- list(...)
  defs <- list(
    main = title, sub = sub, xlab = '', ylab = mname,
    ylim = c(rng[[1]], top), col = 'grey90', outline = FALSE, las = 1 )
  args <- c(list(split(y, g)), utils::modifyList(defs, args))
  do.call(graphics::boxplot, args)

  # The points, spread across each box by rank (no random jitter).
  for (k in seq_along(lev)) {
    v <- y[g == lev[[k]]]
    if (!length(v)) next  # nocov: g has no unused levels (droplevels() above)
    off <- if (length(v) > 1) seq(-0.15, 0.15, length.out = length(v))[rank(v, ties.method = 'first')] else 0
    graphics::points(k + off, v, pch = 16, cex = 0.6, col = '#00000099')
  }

  # Brackets, shortest pairs lowest.
  if (nb) {
    pos  <- cbind(match(pairs$group1, lev), match(pairs$group2, lev))
    ord  <- order(abs(pos[, 2] - pos[, 1]), pmin(pos[, 1], pos[, 2]))
    tick <- step * 0.25
    for (r in seq_along(ord)) {
      i  <- ord[[r]]
      x1 <- pos[i, 1]; x2 <- pos[i, 2]
      h  <- rng[[2]] + step * (r - 0.4)
      graphics::segments(c(x1, x1, x2), c(h - tick, h, h), c(x1, x2, x2), c(h, h, h - tick))
      graphics::text((x1 + x2) / 2, h, alpha_fmt_p(pairs$p[[i]]), pos = 3, offset = 0.2, cex = 0.75)
    }
  }
}


alpha_plot_forest <- function (pairs, title, mname, ...) {

  k    <- nrow(pairs)
  labs <- paste(pairs$group1, ifelse(is.na(pairs$group2), 'others', pairs$group2), sep = ' - ')
  ci   <- !all(is.na(pairs$lower))
  xs   <- c(pairs$effect, if (ci) c(pairs$lower, pairs$upper), 0)
  xs   <- xs[is.finite(xs)]
  if (!length(xs)) xs <- 0  # nocov: 'forest' needs a finite effect
  sig  <- !is.na(pairs$p) & pairs$p <= 0.05
  yy   <- rev(seq_len(k))

  args <- list(...)
  defs <- list(
    main = title, sub = NULL,
    xlab = if (ci) paste('Difference in', mname) else "Dunn's z",
    ylab = '', xlim = range(xs), ylim = c(0.5, k + 0.5), yaxt = 'n', type = 'n' )
  do.call(graphics::plot.default, c(list(range(xs), c(1, k)), utils::modifyList(defs, args)))
  graphics::axis(2, at = yy, labels = labs, las = 1, cex.axis = 0.8)
  graphics::abline(v = 0, lty = 2, col = 'grey50')
  if (ci) graphics::segments(pairs$lower, yy, pairs$upper, yy)
  graphics::points(pairs$effect, yy, pch = ifelse(sig, 16, 1))
}


alpha_plot_scatter <- function (y, v, title, mname, vname, sub, ...) {
  args <- list(...)
  defs <- list(
    main = title, sub = sub, xlab = if (is.null(vname)) 'groups' else vname,
    ylab = mname, pch = 16, las = 1 )
  do.call(graphics::plot.default, c(list(v, y), utils::modifyList(defs, args)))
}
