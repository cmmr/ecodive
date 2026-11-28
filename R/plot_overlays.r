# Copyright (c) 2026 ecodive authors
# Licensed under the MIT License: https://opensource.org/license/mit


# Group overlays for plot.ecodive_ord() and ternary_plot(): ellipses (or,
# on one axis, intervals), convex hulls and spiders, one per group. See
# "Ellipses, hulls and spiders" in ?plot.ecodive_ord and plans/ord_ellipses.md.
#
# No reference code was read. The normal-theory regions are textbook
# (Hotelling 1931; Friendly, Monette & Fox 2013). The data ellipse's radius
# and divisor, vegan's sd/se forms and weights, the multivariate-t
# iteration behind ggplot2's stat_ellipse(type = "t") (MASS::cov.trob()),
# and the spanning-ellipse iteration behind vegan's kind = "ehull"
# (cluster::ellipsoidhull(), Titterington 1976) were settled from those
# functions' documentation and outputs only.



# The kinds of `ellipses`, in the order the docs list them.
PLOT_ELLIPSE_KINDS <- c('confidence', 'prediction', 'data', 'data_t', 'sd', 'se', 'ehull')


# Checks `ellipses` (a kind, or its unique prefix) and `conf_level`.
# Returns the canonical kind, or 'none'.
plot_ellipses_arg <- function (ellipses, conf_level, kinds = PLOT_ELLIPSE_KINDS) {

  all <- c('none', kinds)
  msg <- paste0(
    '`ellipses` must be ', paste0('"', all[-length(all)], '"', collapse = ', '),
    ' or "', all[[length(all)]], '".' )
  if (!is.character(ellipses) || length(ellipses) != 1L || is.na(ellipses) || !nzchar(ellipses))
    stop(msg, call. = FALSE)

  kind <- if (ellipses %in% all) ellipses else {
    hit <- all[startsWith(all, ellipses)]
    if (length(hit) > 1L)
      stop(sprintf(
        '`ellipses = "%s"` is ambiguous: it could be %s.', ellipses,
        paste0('"', hit, '"', collapse = ' or ') ), call. = FALSE)
    if (length(hit) == 0L) stop(msg, call. = FALSE)
    hit
  }

  if (is.null(conf_level)) {
    if (!kind %in% c('none', 'sd', 'se', 'ehull'))
      stop(
        '`conf_level = NULL` (one standard deviation or error) is for ',
        '`ellipses = "sd"` or `"se"`.', call. = FALSE )
  }
  else if (!is.numeric(conf_level) || length(conf_level) != 1L || is.na(conf_level) ||
           !(conf_level > 0 && conf_level < 1)) {
    stop('`conf_level` must be a single number strictly between 0 and 1.', call. = FALSE)
  }

  kind
}


# Checks `hulls`: TRUE or FALSE.
plot_hulls_arg <- function (hulls) {
  if (!isTRUE(hulls) && !isFALSE(hulls))
    stop('`hulls` must be TRUE or FALSE.', call. = FALSE)
  hulls
}


# Checks `spiders`: FALSE, TRUE (centroids), "centroid" or "median" (or a
# prefix). Returns NULL, 'centroid' or 'median'.
plot_spiders_arg <- function (spiders) {
  if (isFALSE(spiders)) return (NULL)
  if (isTRUE(spiders))  return ('centroid')
  if (is.character(spiders) && length(spiders) == 1L && !is.na(spiders) && nzchar(spiders)) {
    i <- pmatch(spiders, c('centroid', 'median'))
    if (!is.na(i)) return (c('centroid', 'median')[[i]])
  }
  stop('`spiders` must be TRUE, FALSE, "centroid" or "median".', call. = FALSE)
}


# Checks `fill`: FALSE (0), TRUE (0.25), or an opacity from 0 to 1.
# Returns the opacity.
plot_fill_arg <- function (fill) {
  if (isFALSE(fill)) return (0)
  if (isTRUE(fill))  return (0.25)
  if (!is.numeric(fill) || length(fill) != 1L || is.na(fill) || fill < 0 || fill > 1)
    stop('`fill` must be TRUE, FALSE, or an opacity from 0 to 1.', call. = FALSE)
  as.double(fill)
}



#--------------------------------------------------
# Centres and scatters.
#--------------------------------------------------

# The mean and covariance of the rows of `Z` (m x p): divisor m - 1, or,
# with weights `w` (normalized to sum to 1), the weighted mean and
# stats::cov.wt()'s unbiased weighted covariance, divisor 1 - sum(w^2).
plot_moments <- function (Z, w = NULL) {
  if (is.null(w))
    return (list(center = colMeans(Z), cov = stats::cov(Z)))
  w   <- w / sum(w)
  ctr <- colSums(w * Z)
  D   <- sweep(Z, 2L, ctr)
  list(center = ctr, cov = crossprod(D * sqrt(w)) / (1 - sum(w ^ 2)))
}


# Location and scatter of a multivariate t distribution with `nu` degrees of
# freedom (Kent, Tyler & Vardi 1994), as MASS::cov.trob() returns them by
# default (the iteration settled from its outputs): from the mean and the
# covariance of divisor m, each step reweights the points by (nu + p) / (nu
# + d2), d2 their squared Mahalanobis distances; the scatter it reports is
# the reweighted one about the previous centre, of divisor m, and the next
# step's is about the new centre, of divisor sum(w). It stops when no weight
# moves by `tol` or more, or after `maxit` steps.
plot_trob <- function (Z, nu = 5, tol = 0.01, maxit = 25L) {
  m   <- nrow(Z)
  p   <- ncol(Z)
  mu  <- colMeans(Z)
  V   <- crossprod(sweep(Z, 2L, mu)) / m
  w   <- rep(1, m)
  for (it in seq_len(maxit)) {
    D    <- sweep(Z, 2L, mu)
    wold <- w
    w    <- (nu + p) / (nu + rowSums((D %*% solve(V)) * D))
    S    <- crossprod(D * sqrt(w)) / m
    mu   <- colSums(w * Z) / sum(w)
    if (it > 1L && max(abs(w - wold)) < tol) break
    V    <- crossprod(sweep(Z, 2L, mu) * sqrt(w)) / sum(w)
  }
  list(center = mu, cov = S)
}


# The spanning ellipse of the rows of `Z` by Titterington's (1976)
# multiplicative algorithm, as cluster::ellipsoidhull() computes it for
# vegan's ordiellipse(kind = "ehull") (settled from its outputs): design
# weights u start equal; with c = sum(u z) and S = sum(u (z - c)(z - c)'),
# each step multiplies u by d2 / p, until the largest d2 is within `tol` of
# p. The ellipse is d2 = p: the points lie inside it or within `tol` of its
# edge.
plot_ehull_fit <- function (Z, tol = 0.01, maxit = 5000L) {
  m <- nrow(Z)
  p <- ncol(Z)
  u <- rep(1 / m, m)
  for (it in 0:maxit) {
    ctr <- colSums(u * Z)
    D   <- sweep(Z, 2L, ctr)
    S   <- crossprod(D * sqrt(u))
    d2  <- rowSums((D %*% solve(S)) * D)
    if (max(d2) - p <= tol) break
    u   <- u * d2 / p
  }
  list(center = ctr, cov = S)
}


# Whether a p x p covariance is usable: finite, and (for p = 2) its smaller
# eigenvalue above 1e-10 times its larger.
plot_cov_ok <- function (S) {
  if (!all(is.finite(S))) return (FALSE)
  if (length(S) == 1L) return (S[[1]] > 0)
  ev <- eigen(S, symmetric = TRUE, only.values = TRUE)$values
  ev[[1]] > 0 && ev[[2]] > ev[[1]] * 1e-10
}



#--------------------------------------------------
# Ellipses and intervals.
#--------------------------------------------------

# The squared Mahalanobis radius of a `kind` region for m points in p
# dimensions, at `conf_level` (NULL: one standard deviation or error), with
# `sw2` = sum(w^2) of the normalized weights (1 / m unweighted), which 'se'
# uses: the covariance of the (weighted) mean is S * sw2.
plot_ellipse_r2 <- function (m, kind, conf_level, p = 2L, sw2 = 1 / m) {
  switch(
    kind,
    confidence = {
      f <- stats::qf(conf_level, p, m - p)
      p * (m - 1) / (m * (m - p)) * f },
    prediction = {
      f <- stats::qf(conf_level, p, m - p)
      p * (m + 1) * (m - 1) / (m * (m - p)) * f },
    data   = ,
    data_t = p * stats::qf(conf_level, p, m - 1),
    sd     = if (is.null(conf_level)) 1 else stats::qchisq(conf_level, p),
    se     = sw2 * (if (is.null(conf_level)) 1 else stats::qchisq(conf_level, p)),
    ehull  = p )
}


# The `kind` ellipse of the points `Z` (m x 2), with optional weights `w`
# (used by the moment kinds), as list(xy = 200 points (200 x 2), center,
# cov, r2): the curve (z - center)' cov^-1 (z - center) = r2. NULL for
# fewer than 3 points or a singular covariance.
plot_ellipse <- function (Z, kind, conf_level, w = NULL) {

  m <- nrow(Z)
  if (m < 3L) return (NULL)

  mo <- plot_moments(Z, if (kind %in% c('data_t', 'ehull')) NULL else w)
  if (!plot_cov_ok(mo$cov)) return (NULL)
  if (kind == 'data_t') mo <- plot_trob(Z)
  if (kind == 'ehull')  mo <- plot_ehull_fit(Z)

  sw2 <- if (is.null(w) || kind %in% c('data_t', 'ehull')) 1 / m else sum((w / sum(w)) ^ 2)
  r2  <- plot_ellipse_r2(m, kind, conf_level, 2L, sw2)
  R   <- chol(mo$cov)
  th  <- seq(0, 2 * pi, length.out = 201L)[-201L]
  U   <- cbind(cos(th), sin(th))
  xy  <- sweep(sqrt(r2) * U %*% R, 2L, mo$center, '+')
  list(xy = xy, center = mo$center, cov = mo$cov, r2 = r2)
}


# The `kind` interval of the values `z`, the one-axis form of
# plot_ellipse(): list(range = c(low, high), center, var, r2), or NULL for
# fewer than 2 values or none apart. 'ehull' gives the range, the smallest
# interval holding them all.
plot_interval <- function (z, kind, conf_level, w = NULL) {

  m <- length(z)
  if (m < 2L) return (NULL)
  Z  <- matrix(z, ncol = 1L)
  mo <- plot_moments(Z, if (kind %in% c('data_t', 'ehull')) NULL else w)
  if (!plot_cov_ok(mo$cov)) return (NULL)

  if (kind == 'ehull') {
    rng <- range(z)
    return (list(range = rng, center = mean(rng), var = (diff(rng) / 2) ^ 2, r2 = 1))
  }
  if (kind == 'data_t') mo <- plot_trob(Z)

  sw2  <- if (is.null(w) || kind == 'data_t') 1 / m else sum((w / sum(w)) ^ 2)
  r2   <- plot_ellipse_r2(m, kind, conf_level, 1L, sw2)
  half <- sqrt(r2 * mo$cov[[1]])
  list(range = mo$center[[1]] + c(-half, half), center = mo$center[[1]], var = mo$cov[[1]], r2 = r2)
}



#--------------------------------------------------
# Hulls and spiders.
#--------------------------------------------------

# The convex hull of the points `Z` (m x 2), as its vertices in order
# (grDevices::chull()); the segment between the two points furthest apart
# when the hull has no area (two points, or collinear ones); NULL for one
# point.
plot_hull <- function (Z) {
  if (nrow(Z) < 2L) return (NULL)
  H <- Z[grDevices::chull(Z), , drop = FALSE]
  if (nrow(H) >= 3L) {
    x <- H[, 1]; y <- H[, 2]
    j <- c(seq_len(nrow(H))[-1L], 1L)
    area <- abs(sum(x * y[j] - x[j] * y)) / 2
    ext  <- max(diff(range(Z[, 1])), diff(range(Z[, 2])))
    if (area > 1e-10 * ext ^ 2) return (H)
  }
  d <- as.matrix(stats::dist(H))
  k <- which(d == max(d), arr.ind = TRUE)[1L, ]
  H[k, , drop = FALSE]
}


# The centre that the spiders of the points `Z` (m x p) join: their
# (weighted) mean, or their (weighted) spatial median, which minimizes the
# sum of (weighted) Euclidean distances to them (on one axis, the ordinary
# or weighted median). NULL for one point, which draws no spider.
plot_spider_center <- function (Z, how, w = NULL) {
  m <- nrow(Z)
  if (m < 2L) return (NULL)
  if (how == 'centroid') return (plot_moments(Z, w)$center)
  if (ncol(Z) == 1L) return (plot_median_1d(Z[, 1], w))
  .Call(C_spatial_median, Z * 1, if (is.null(w)) NULL else as.double(w))
}


# The median of `z`: the midpoint of the middle two values for an even
# count; with weights, the smallest value with at least half the weight at
# or below it (the midpoint, when exactly half).
plot_median_1d <- function (z, w = NULL) {
  if (is.null(w)) return (stats::median(z))
  o  <- order(z)
  z  <- z[o]
  cw <- cumsum(w[o]) / sum(w)
  i  <- which(cw >= 0.5 - 1e-12)[[1]]
  if (abs(cw[[i]] - 0.5) <= 1e-12 && i < length(z)) (z[[i]] + z[[i + 1L]]) / 2 else z[[i]]
}



#--------------------------------------------------
# All the overlays of a plot.
#--------------------------------------------------

# The overlays of the points `Z` (n x p, p = 1 or 2) in the groups `g`
# (plot_groups()'s list) coloured by `look` (ord_plot_look()'s), with the
# user's `col`: one per group with samples (the NA group has none), or one
# for all the samples ("all") without groups; none for numeric groups (with
# a warning). `w` are the samples' weights, or NULL. With `na_group`, the NA
# group (named "NA") gets overlays too, as in ternary_plot(); `what` names
# the points in the warning. Returns a list with
# one element per group, list(col, idx, ellipse, hull, center), and the
# attribute `none`, the groups too small for an ellipse.
plot_overlays <- function (
    Z, g, look, col, kind, conf_level, hulls, spiders, w = NULL,
    na_group = FALSE, what = 'points' ) {

  out <- list()
  attr(out, 'none') <- character(0)
  if (kind == 'none' && !hulls && is.null(spiders)) return (out)

  if (!is.null(g$values)) {
    warning(
      'Numeric `groups` are drawn as a gradient, so no ',
      plot_overlay_names(kind, hulls, spiders), ' are drawn. ',
      'Give factor(groups) for one per value.', call. = FALSE )
    return (out)
  }

  if (is.null(g$f)) {
    sets <- list(all = seq_len(nrow(Z)))
    cols <- list(all = if (is.null(col) || length(col) != 1L) graphics::par('fg') else col)
  }
  else {
    lev  <- levels(g$f)
    sets <- lapply(seq_along(lev), function (k) which(as.integer(g$f) == k))
    names(sets) <- ifelse(is.na(lev), 'NA', lev)
    keep <- lengths(sets) > 0 & (na_group | !is.na(lev))
    sets <- sets[keep]
    cols <- as.list(look$pal[keep])
    names(cols) <- names(sets)
  }

  none <- character(0)
  one  <- ncol(Z) == 1L
  for (nm in names(sets)) {
    i  <- sets[[nm]]
    Zi <- Z[i, , drop = FALSE]
    wi <- if (is.null(w)) NULL else w[i]
    e  <- NULL
    if (kind != 'none') {
      e <- if (one) plot_interval(Zi[, 1], kind, conf_level, wi)
           else     plot_ellipse(Zi, kind, conf_level, wi)
      if (is.null(e)) none <- c(none, nm)
    }
    out[[nm]] <- list(
      col     = cols[[nm]],
      idx     = i,
      ellipse = e,
      hull    = if (hulls) { if (one) { if (length(i) > 1L) range(Zi) } else plot_hull(Zi) },
      center  = if (!is.null(spiders)) plot_spider_center(Zi, spiders, wi) )
  }

  if (length(none))
    warning(
      sprintf(
        'No %s for %s with fewer than %d samples or %s: %s.',
        if (one) 'interval' else 'ellipse',
        if (length(none) == 1L) '1 group' else paste(length(none), 'groups'),
        if (one) 2L else 3L,
        if (one) 'no spread' else paste('collinear', what),
        name_list(none) ),
      call. = FALSE )
  attr(out, 'none') <- none
  out
}


# "ellipses, hulls or spiders", for messages.
plot_overlay_names <- function (kind, hulls, spiders) {
  nms <- c(if (kind != 'none') 'ellipses', if (hulls) 'hulls', if (!is.null(spiders)) 'spiders')
  if (length(nms) == 1L) nms else
    paste(paste(nms[-length(nms)], collapse = ', '), 'or', nms[[length(nms)]])
}


# The subtitle's pieces for the overlays: "95% confidence ellipses", "1-sd
# ellipses", "convex hulls", "spiders to medians", ... `word` is
# "ellipses", "regions" (ternary_plot()) or "intervals" (one axis).
plot_overlay_sub <- function (kind, conf_level, hulls, spiders, weighted = FALSE, word = 'ellipses') {
  pct <- if (!is.null(conf_level)) plot_pct(conf_level)
  e <- switch(
    kind,
    none       = NULL,
    confidence = ,
    prediction = ,
    data       = paste(pct, kind, word),
    data_t     = paste(pct, 'robust data', word),
    sd         = ,
    se         = if (is.null(conf_level)) paste0('1-', kind, ' ', word) else paste(pct, kind, word),
    ehull      = paste('enclosing', word) )
  c(
    e,
    if (hulls) 'convex hulls',
    if (!is.null(spiders)) paste0('spiders to ', spiders, 's'),
    if (weighted) 'weighted by sample totals' )
}



#--------------------------------------------------
# Drawing.
#--------------------------------------------------

# Translucent fills of the ellipses and hulls of `ov` (two axes), with
# opacity `fill`, drawn before the points.
plot_overlay_fills <- function (ov, fill) {
  for (o in ov) {
    fc <- grDevices::adjustcolor(o$col, alpha.f = fill)
    if (!is.null(o$hull) && nrow(o$hull) >= 3L)
      graphics::polygon(o$hull[, 1], o$hull[, 2], col = fc, border = NA)
    if (!is.null(o$ellipse))
      graphics::polygon(o$ellipse$xy[, 1], o$ellipse$xy[, 2], col = fc, border = NA)
  }
  invisible()
}


# The outlines of `ov` on two axes, over the points `Z`: spiders, then
# hulls, then ellipses.
plot_overlay_lines <- function (ov, Z) {
  for (o in ov) {
    if (!is.null(o$center))
      graphics::segments(
        Z[o$idx, 1], Z[o$idx, 2], o$center[[1]], o$center[[2]], col = o$col, lwd = 1 )
  }
  for (o in ov) {
    if (is.null(o$hull)) next
    if (nrow(o$hull) >= 3L) graphics::polygon(o$hull[, 1], o$hull[, 2], border = o$col, col = NA)
    else graphics::segments(o$hull[1, 1], o$hull[1, 2], o$hull[2, 1], o$hull[2, 2], col = o$col)
  }
  for (o in ov) {
    if (!is.null(o$ellipse))
      graphics::polygon(o$ellipse$xy[, 1], o$ellipse$xy[, 2], border = o$col, col = NA, lwd = 1.5)
  }
  invisible()
}


# The overlays of `ov` on a strip chart: each group's points at x = its
# strip `at`, values `z`. Hulls are boxes around the strip (filled with
# opacity `fill`), spiders lines from each point to a tick at the centre,
# and intervals bars with end caps beside the strip.
plot_overlay_strips <- function (ov, z, at, fill) {
  for (nm in names(ov)) {
    o <- ov[[nm]]
    x <- at[[nm]]
    if (!is.null(o$hull)) {
      fc <- if (fill > 0) grDevices::adjustcolor(o$col, alpha.f = fill) else NA
      graphics::rect(x - 0.12, o$hull[[1]], x + 0.12, o$hull[[2]], border = o$col, col = fc)
    }
    if (!is.null(o$center)) {
      graphics::segments(x, z[o$idx], x, o$center, col = o$col)
      graphics::segments(x - 0.2, o$center, x + 0.2, o$center, col = o$col, lwd = 2)
    }
    if (!is.null(o$ellipse)) {
      r <- o$ellipse$range
      graphics::segments(x + 0.25, r[[1]], x + 0.25, r[[2]], col = o$col, lwd = 1.5)
      graphics::segments(x + 0.21, r, x + 0.29, r, col = o$col, lwd = 1.5)
    }
  }
  invisible()
}


# The coordinates of every overlay of `ov` (two axes: an n x 2 matrix; one
# axis: a vector), so that the plot's limits hold them.
plot_overlay_xy <- function (ov) {
  do.call(rbind, lapply(ov, function (o) rbind(
    if (!is.null(o$ellipse)) { if (is.null(o$ellipse$xy)) cbind(o$ellipse$range) else o$ellipse$xy },
    if (!is.null(o$center)) matrix(o$center, nrow = 1L) )))
}
