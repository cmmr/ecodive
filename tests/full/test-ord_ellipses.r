#test_that("ord_ellipses", {

  # Group overlays of plot.ecodive_ord() and ternary_plot(): ellipses,
  # intervals, hulls and spiders. The references (vegan, ggplot2, car,
  # MASS) were run by data-raw/expected/ord_ellipses.r.

  ref <- readRDS(file.path('expected', 'ord_ellipses.rds'))

  # Draws on a null device.
  pl <- function (...) {
    grDevices::pdf(NULL)
    on.exit(grDevices::dev.off())
    plot(...)
  }

  # The plot's subtitle and limits (par('usr')), from a call of plot().
  pl_info <- function (...) {
    grDevices::pdf(NULL)
    on.exit(grDevices::dev.off())
    grDevices::dev.control('enable')
    plot(...)
    usr <- graphics::par('usr')
    sub <- NULL
    for (cl in grDevices::recordPlot()[[1]])
      if (identical(cl[[2]][[1]]$name, 'C_title')) sub <- cl[[2]][[3]]
    list(sub = sub, usr = usr)
  }

  # The overlays of one reference set, as plot() computes them.
  grp <- function (f) list(f = f, values = NULL, numeric = FALSE, title = NULL)
  ov <- function (set, kind = 'none', conf = 0.95, hulls = FALSE, spiders = FALSE, w = set$w) {
    g <- grp(set$g)
    suppressWarnings(plot_overlays(
      set$X, g, ord_plot_look(g, NULL, NULL), NULL, plot_ellipses_arg(kind, conf),
      conf, hulls, plot_spiders_arg(spiders), w ))
  }

  # The largest |q / r2 - 1| over points P, for the quadratic form q of
  # centre `ctr` and covariance S.
  qf_err <- function (P, ctr, S, r2) {
    D <- sweep(P, 2, ctr)
    max(abs(rowSums((D %*% solve(S)) * D) / r2 - 1))
  }
  rel <- function (a, b) max(abs(a - b)) / max(abs(b))
  area <- function (e) pi * e$r2 * sqrt(det(e$cov))
  shoelace <- function (H) {
    j <- c(seq_len(nrow(H))[-1], 1)
    abs(sum(H[, 1] * H[j, 2] - H[j, 1] * H[, 2])) / 2
  }

  sets <- c('pcoa', 'rda1', 'small', 'cca1', 'cca2', 'cca3')


  #--------------------------------------------------
  # vegan: sd, se (with and without conf) and ehull ellipses.
  #--------------------------------------------------
  worst <- 0
  for (s in sets) {
    set <- ref[[s]]
    for (k in c('sd', 'sd95', 'se', 'se95', 'ehull')) {
      kind <- sub('95', '', k)
      conf <- if (grepl('95', k)) 0.95 else NULL
      o <- ov(set, kind, conf)
      drawn <- names(o)[!vapply(o, function (x) is.null(x$ellipse), TRUE)]
      expect_true(length(drawn) >= 1, info = paste(s, k))
      for (nm in drawn) {
        e <- o[[nm]]$ellipse
        v <- set[[k]][[nm]]
        d <- c(
          rel(e$center, v$center),
          rel(e$cov * e$r2, v$cov * v$scale ^ 2),
          abs(area(e) / v$area - 1) )
        worst <- max(worst, d)
        expect_true(all(d < 1e-10), info = paste(s, k, nm))
      }
    }
  }
  expect_true(worst < 1e-10)


  #--------------------------------------------------
  # vegan: hulls and spiders.
  #--------------------------------------------------
  for (s in sets) {
    set <- ref[[s]]
    o   <- ov(set, hulls = TRUE)
    for (nm in names(o)) {
      H <- o[[nm]]$hull
      V <- set$hull[[nm]]$vertices
      expect_identical(nrow(H), nrow(V), info = paste(s, nm))
      key <- function (M) M[order(M[, 1], M[, 2]), , drop = FALSE]
      expect_equal(key(unname(H)), key(V), tolerance = 1e-12, info = paste(s, nm))
      if (nrow(H) >= 3)
        expect_equal(shoelace(H), set$hull[[nm]]$area, tolerance = 1e-12, info = paste(s, nm))
    }

    oc <- ov(set, spiders = 'centroid')
    for (nm in names(oc))
      expect_equal(unname(oc[[nm]]$center), set$centroid[[nm]], tolerance = 1e-12, info = paste(s, nm))

    # vegan's medians stop early; ecodive's are exact: no worse a sum of
    # distances than vegan's, and no better a sum nearby.
    om <- ov(set, spiders = 'median')
    for (nm in names(om)) {
      i  <- which(set$g == nm)
      Z  <- set$X[i, , drop = FALSE]
      wi <- if (is.null(set$w)) rep(1, length(i)) else set$w[i]
      f  <- function (ctr) sum(wi * sqrt(rowSums(sweep(Z, 2, ctr) ^ 2)))
      cm <- om[[nm]]$center
      expect_true(max(abs(cm - set$median[[nm]])) < 2e-4, info = paste(s, nm))
      expect_true(f(cm) <= f(set$median[[nm]]) * (1 + 1e-14), info = paste(s, nm))
      for (a in seq(0, 2 * pi, length.out = 9)[-9])
        expect_true(f(cm) <= f(cm + 1e-6 * c(cos(a), sin(a))), info = paste(s, nm))
    }
  }


  #--------------------------------------------------
  # ggplot2 and car: data ellipses, normal and robust (t).
  #--------------------------------------------------
  for (s in c('pcoa', 'rda1', 'small')) {
    set <- ref[[s]]
    on  <- ov(set, 'data', w = NULL)
    ot  <- ov(set, 'data_t', w = NULL)
    for (nm in names(set$gg_norm)) {
      e <- on[[nm]]$ellipse
      expect_true(qf_err(set$gg_norm[[nm]], e$center, e$cov, e$r2) < 1e-10, info = paste(s, nm))
      expect_true(qf_err(set$car[[nm]],     e$center, e$cov, e$r2) < 1e-10, info = paste(s, nm))
      e <- ot[[nm]]$ellipse
      expect_true(qf_err(set$gg_t[[nm]],       e$center, e$cov, e$r2) < 1e-10, info = paste(s, nm))
      expect_true(qf_err(set$car_robust[[nm]], e$center, e$cov, e$r2) < 1e-10, info = paste(s, nm))
      expect_equal(unname(e$center), set$trob[[nm]]$center, tolerance = 1e-10)
      expect_equal(unname(e$cov),    set$trob[[nm]]$cov,    tolerance = 1e-10)
      # The stored points lie on the quadratic form, the data ellipse's.
      m <- sum(set$g == nm)
      expect_equal(e$r2, 2 * stats::qf(0.95, 2, m - 1), tolerance = 1e-14)
    }
  }

  # MASS::cov.trob()'s iteration and stopping rule, on 30 planes.
  for (r in ref$trob_sim) {
    t <- plot_trob(r$Z)
    expect_equal(unname(t$center), r$center, tolerance = 1e-10)
    expect_equal(unname(t$cov),    r$cov,    tolerance = 1e-10)
  }
  # Stopped early, it returns the last step's.
  Z  <- ref$trob_sim[[1]]$Z
  D  <- sweep(Z, 2, colMeans(Z))
  w1 <- 7 / (5 + rowSums((D %*% solve(crossprod(D) / nrow(Z))) * D))
  t1 <- plot_trob(Z, maxit = 1L)
  expect_equal(unname(t1$center), colSums(w1 * Z) / sum(w1), tolerance = 1e-12)
  expect_equal(unname(t1$cov), unname(crossprod(D * sqrt(w1)) / nrow(Z)), tolerance = 1e-12)

  # The spanning ellipse stopped early, and at a tight tolerance: every
  # point inside or on it.
  Z  <- ref$small$X[1:4, ]
  e1 <- plot_ehull_fit(Z, maxit = 0L)
  expect_equal(unname(e1$center), colMeans(Z))
  e2 <- plot_ehull_fit(Z, tol = 1e-12, maxit = 1e6L)
  expect_true(max(rowSums((sweep(Z, 2, e2$center) %*% solve(e2$cov)) * sweep(Z, 2, e2$center))) <= 2 + 1e-10)


  #--------------------------------------------------
  # Confidence and prediction regions: formulas, ternary_plot()'s old
  # helper bit for bit, and coverage.
  #--------------------------------------------------

  # ternary_plot()'s ellipse before the helpers moved (ecodive's own code).
  old_ellipse <- function (Z, kind, conf_level) {
    m <- nrow(Z)
    if (m < 3L) return (NULL)
    zbar <- colMeans(Z)
    S    <- stats::cov(Z)
    ev   <- eigen(S, symmetric = TRUE, only.values = TRUE)$values
    if (!all(is.finite(ev)) || !(ev[[1]] > 0) || ev[[2]] <= ev[[1]] * 1e-10) return (NULL)
    f  <- stats::qf(conf_level, 2, m - 2)
    r2 <- if (kind == 'confidence') 2 * (m - 1) / (m * (m - 2)) * f
          else                      2 * (m + 1) * (m - 1) / (m * (m - 2)) * f
    R  <- chol(S)
    th <- seq(0, 2 * pi, length.out = 201L)[-201L]
    U  <- cbind(cos(th), sin(th))
    sweep(sqrt(r2) * U %*% R, 2L, zbar, '+')
  }
  set.seed(1)
  for (m in c(3, 4, 10, 57)) for (kind in c('confidence', 'prediction')) for (lvl in c(0.5, 0.95)) {
    Z <- cbind(rnorm(m), rnorm(m) + seq_len(m) / m)
    expect_identical(plot_ellipse(Z, kind, lvl)$xy, old_ellipse(Z, kind, lvl))
  }
  expect_null(plot_ellipse(matrix(1:4, 2), 'confidence', 0.95))

  for (m in c(3, 8, 40)) {
    f <- stats::qf(0.9, 2, m - 2)
    expect_equal(plot_ellipse_r2(m, 'confidence', 0.9), 2 * (m - 1) / (m * (m - 2)) * f)
    expect_equal(plot_ellipse_r2(m, 'prediction', 0.9), 2 * (m + 1) * (m - 1) / (m * (m - 2)) * f)
    expect_equal(plot_ellipse_r2(m, 'data', 0.9), 2 * stats::qf(0.9, 2, m - 1))
    expect_equal(plot_ellipse_r2(m, 'sd', NULL), 1)
    expect_equal(plot_ellipse_r2(m, 'se', NULL), 1 / m)
    expect_equal(plot_ellipse_r2(m, 'se', 0.9), stats::qchisq(0.9, 2) / m)
    expect_equal(plot_ellipse_r2(m, 'ehull', NULL), 2)
  }

  # Coverage: the confidence region holds the true mean, and the
  # prediction region a new draw, in 95% (+- 1.5%) of 2,000 groups of 10.
  set.seed(42)
  hit_c <- hit_p <- 0
  S0 <- matrix(c(2, 0.8, 0.8, 1), 2)
  R0 <- chol(S0)
  for (b in 1:2000) {
    Z  <- matrix(rnorm(20), 10) %*% R0
    z1 <- as.vector(rnorm(2) %*% R0)
    S  <- stats::cov(Z)
    zb <- colMeans(Z)
    q  <- function (v) sum((v - zb) * solve(S, v - zb))
    hit_c <- hit_c + (q(c(0, 0)) <= plot_ellipse_r2(10, 'confidence', 0.95))
    hit_p <- hit_p + (q(z1)      <= plot_ellipse_r2(10, 'prediction', 0.95))
  }
  expect_true(abs(hit_c / 2000 - 0.95) < 0.015)
  expect_true(abs(hit_p / 2000 - 0.95) < 0.015)


  #--------------------------------------------------
  # Intervals on one axis.
  #--------------------------------------------------
  z  <- c(2.1, 3.4, 1.9, 5.2, 4.4, 3.3, 2.8)
  m  <- length(z)
  tq <- stats::qt(0.975, m - 1)
  expect_equal(plot_interval(z, 'confidence', 0.95)$range,
               as.vector(stats::t.test(z)$conf.int), tolerance = 1e-12)
  expect_equal(plot_interval(z, 'prediction', 0.95)$range,
               mean(z) + c(-1, 1) * tq * sd(z) * sqrt(1 + 1 / m), tolerance = 1e-12)
  expect_equal(plot_interval(z, 'data', 0.95)$range,
               mean(z) + c(-1, 1) * tq * sd(z), tolerance = 1e-12)
  expect_equal(plot_interval(z, 'sd', NULL)$range, mean(z) + c(-1, 1) * sd(z), tolerance = 1e-12)
  expect_equal(plot_interval(z, 'se', 0.95)$range,
               mean(z) + c(-1, 1) * stats::qnorm(0.975) * sd(z) / sqrt(m), tolerance = 1e-12)
  expect_equal(plot_interval(z, 'ehull', NULL)$range, range(z))
  ti <- plot_interval(z, 'data_t', 0.95)
  tt <- plot_trob(matrix(z, ncol = 1))
  expect_equal(ti$range, tt$center + c(-1, 1) * tq * sqrt(tt$cov[[1]]), tolerance = 1e-12)
  expect_null(plot_interval(3, 'data', 0.95))
  expect_null(plot_interval(c(3, 3, 3), 'data', 0.95))
  # Weighted: the weighted mean and cov.wt()'s variance, and sum(w^2) for se.
  w  <- c(1, 2, 1, 3, 1, 1, 2)
  wn <- w / sum(w)
  cw <- stats::cov.wt(matrix(z, ncol = 1), wt = wn)
  expect_equal(plot_interval(z, 'sd', NULL, w)$range,
               cw$center + c(-1, 1) * sqrt(cw$cov[[1]]), tolerance = 1e-12)
  expect_equal(plot_interval(z, 'se', NULL, w)$range,
               cw$center + c(-1, 1) * sqrt(cw$cov[[1]] * sum(wn ^ 2)), tolerance = 1e-12)


  #--------------------------------------------------
  # Centres: spatial medians, and the median on one axis.
  #--------------------------------------------------
  P <- rbind(c(0, 0), c(2, 0))
  expect_equal(.Call(C_spatial_median, P, NULL), c(1, 0))
  expect_equal(.Call(C_spatial_median, P, c(1, 1)), c(1, 0))
  expect_equal(.Call(C_spatial_median, P, c(1, 3)), c(2, 0))
  expect_equal(.Call(C_spatial_median, P[1, , drop = FALSE], NULL), c(0, 0))
  # A point that outweighs the others is the median.
  P <- rbind(c(0, 0), c(1, 0), c(0, 1), c(5, 5))
  expect_equal(.Call(C_spatial_median, P, c(10, 1, 1, 1)), c(0, 0))
  expect_null(plot_spider_center(P[1, , drop = FALSE], 'median'))
  # Starting at a data point (the weighted centroid): it stays there when
  # the others' pull is weaker than its weight (Vardi & Zhang), and moves
  # off it otherwise.
  P <- rbind(c(0, 0), c(3, 1), c(-3, 1), c(0, -2))
  expect_equal(.Call(C_spatial_median, P, c(1, 1, 1, 1)), c(0, 0))
  w <- c(0.1, 1, 1, 1)
  cm <- .Call(C_spatial_median, P, w)
  f  <- function (ctr) sum(w * sqrt(rowSums(sweep(P, 2, ctr) ^ 2)))
  expect_true(cm[[2]] < -0.01)
  for (a in seq(0, 2 * pi, length.out = 9)[-9])
    expect_true(f(cm) <= f(cm + 1e-6 * c(cos(a), sin(a))))
  expect_identical(plot_median_1d(c(3, 1, 2)), 2)
  expect_identical(plot_median_1d(c(4, 1, 2, 3)), 2.5)
  expect_identical(plot_median_1d(c(4, 1, 2, 3), c(1, 1, 1, 1)), 2.5)
  expect_identical(plot_median_1d(c(4, 1, 2, 3), c(1, 1, 1, 5)), 3)
  expect_identical(plot_median_1d(c(4, 1, 2, 3), c(5, 1, 1, 1)), 4)
  expect_identical(plot_median_1d(c(1, 2, 3), c(1, 1, 2)), 2.5)
  expect_identical(plot_spider_center(matrix(c(1, 5, 2)), 'median'), 2)


  #--------------------------------------------------
  # Hulls of few or collinear points.
  #--------------------------------------------------
  expect_null(plot_hull(matrix(c(1, 2), 1)))
  H <- plot_hull(rbind(c(0, 0), c(1, 1)))
  expect_equal(H[order(H[, 1]), ], rbind(c(0, 0), c(1, 1)))
  H <- plot_hull(rbind(c(0, 0), c(1, 1), c(3, 3), c(2, 2)))
  expect_identical(nrow(H), 2L)
  expect_equal(sort(H[, 1]), c(0, 3))


  #--------------------------------------------------
  # Groups: small, collinear, NA, unused, numeric, none.
  #--------------------------------------------------
  x <- structure(
    cbind(c(0, 1, 0.3, 1.4, 3, 3.5, 3.1, -1, -1.6, 5, 6, 7, 8),
          c(0, 0.2, 1.1, 1.3, 2, 2.6, 3.2, 3, 2.5, 5, 6, 7, 0)),
    dimnames = list(paste0('S', 1:13), c('Axis.1', 'Axis.2')),
    method = 'pcoa', eig = c(2, 1), prop = c(0.6, 0.3), class = c('ecodive_ord', 'matrix', 'array') )
  g <- factor(c('A', 'A', 'A', 'A', 'B', 'B', 'B', 'C', 'C', 'D', 'D', 'D', NA),
              levels = c('A', 'B', 'C', 'D', 'E'))
  expect_warning(
    o <- ord_overlays(x, g, ellipses = 'data', hulls = TRUE, spiders = TRUE),
    "No ellipse for 2 groups with fewer than 3 samples or collinear points: 'C', 'D'" )
  expect_identical(names(o), c('A', 'B', 'C', 'D'))
  expect_null(o$C$ellipse)
  expect_null(o$D$ellipse)
  expect_identical(nrow(o$C$hull), 2L)
  expect_identical(nrow(o$D$hull), 2L)
  expect_false(is.null(o$C$center))
  expect_identical(attr(o, 'none'), c('C', 'D'))
  expect_identical(o$A$col, plot_palette(5)[[1]])
  # One sample: no hull or spider.
  g1 <- factor(c(rep('A', 12), 'B'))
  expect_warning(o <- ord_overlays(x, g1, ellipses = 'sd', hulls = TRUE, spiders = TRUE), "'B'")
  expect_null(o$B$hull)
  expect_null(o$B$center)

  # Numeric groups: a gradient, with a warning, and nothing drawn.
  expect_warning(
    o <- ord_overlays(x, as.numeric(1:13), ellipses = 'data', hulls = TRUE),
    'no ellipses or hulls are drawn' )
  expect_identical(length(o), 0L)
  expect_warning(ord_overlays(x, as.numeric(1:13), spiders = TRUE), 'no spiders are drawn')
  expect_warning(ord_overlays(x, as.numeric(1:13), ellipses = 'sd', hulls = TRUE, spiders = TRUE),
                 'no ellipses, hulls or spiders are drawn')
  expect_identical(plot_overlay_names('none', FALSE, 'median'), 'spiders')

  # No groups: one overlay for all.
  o <- ord_overlays(x, ellipses = 'confidence', hulls = TRUE)
  expect_identical(names(o), 'all')
  expect_identical(o$all$idx, 1:13)
  expect_identical(length(ord_overlays(x)), 0L)

  # Without groups, a single `col` colours the overlays.
  look <- ord_plot_look(grp(NULL), 'red', NULL)
  o    <- plot_overlays(unclass(x)[, 1:2], list(f = NULL, values = NULL), look, 'red', 'none', 0.95, TRUE, NULL)
  expect_identical(o$all$col, 'red')

  expect_false(plot_cov_ok(matrix(NA_real_, 2, 2)))
  expect_false(plot_cov_ok(matrix(0, 1, 1)))


  #--------------------------------------------------
  # Arguments.
  #--------------------------------------------------
  expect_identical(plot_ellipses_arg('conf', 0.9), 'confidence')
  expect_identical(plot_ellipses_arg('data', 0.9), 'data')
  expect_identical(plot_ellipses_arg('data_', 0.9), 'data_t')
  expect_identical(plot_ellipses_arg('e', NULL), 'ehull')
  expect_identical(plot_ellipses_arg('n', NULL), 'none')
  expect_error(plot_ellipses_arg('s', 0.95), 'is ambiguous: it could be "sd" or "se"')
  expect_error(plot_ellipses_arg('da', 0.95), 'could be "data" or "data_t"')
  expect_error(plot_ellipses_arg('x', 0.95), '`ellipses` must be "none", "confidence"')
  expect_error(plot_ellipses_arg('', 0.95), '`ellipses` must be')
  expect_error(plot_ellipses_arg(TRUE, 0.95), '`ellipses` must be')
  expect_error(plot_ellipses_arg(NA_character_, 0.95), '`ellipses` must be')
  expect_error(plot_ellipses_arg('confidence', NULL), '`conf_level = NULL`')
  expect_error(plot_ellipses_arg('data', 1), 'strictly between 0 and 1')
  expect_error(plot_ellipses_arg('sd', c(0.5, 0.9)), 'strictly between 0 and 1')
  expect_identical(plot_ellipses_arg('sd', NULL), 'sd')
  expect_identical(plot_spiders_arg(FALSE), NULL)
  expect_identical(plot_spiders_arg(TRUE), 'centroid')
  expect_identical(plot_spiders_arg('med'), 'median')
  expect_error(plot_spiders_arg('mean'), '`spiders` must be TRUE, FALSE, "centroid" or "median"')
  expect_error(plot_spiders_arg(NA), '`spiders` must be')
  expect_error(plot_hulls_arg('yes'), '`hulls` must be TRUE or FALSE')
  expect_identical(plot_fill_arg(FALSE), 0)
  expect_identical(plot_fill_arg(TRUE), 0.25)
  expect_identical(plot_fill_arg(1L), 1)
  expect_error(plot_fill_arg(2), '`fill` must be TRUE, FALSE, or an opacity from 0 to 1')
  expect_error(plot_fill_arg('a'), '`fill` must be')

  ord <- pcoa(bray(iris[, 1:4]))
  expect_error(pl(ord, ellipses = 'x'), '`ellipses` must be')
  expect_error(pl(ord, hulls = NA), '`hulls` must be TRUE or FALSE')
  expect_error(pl(ord, spiders = 2), '`spiders` must be')
  expect_error(pl(ord, fill = -1), '`fill` must be')
  expect_error(pl(ord, ellipses = 'pred', conf_level = NULL), '`conf_level = NULL`')
  expect_error(pl(pca(iris[, 1:4]), type = 'rank', hulls = TRUE), 'not in a rank plot')


  #--------------------------------------------------
  # Plots: subtitles, limits, scalings, weights, every ordination class.
  #--------------------------------------------------
  info <- pl_info(ord, 'Species', iris, ellipses = 'confidence', hulls = TRUE, spiders = 'median')
  expect_identical(info$sub, '95% confidence ellipses; convex hulls; spiders to medians')
  expect_identical(pl_info(ord, 'Species', iris, ellipses = 'sd', conf_level = NULL)$sub, '1-sd ellipses')
  expect_identical(pl_info(ord, 'Species', iris, ellipses = 'se', conf_level = 0.9)$sub, '90% se ellipses')
  expect_identical(pl_info(ord, 'Species', iris, ellipses = 'data_t')$sub, '95% robust data ellipses')
  expect_identical(pl_info(ord, 'Species', iris, ellipses = 'ehull')$sub, 'enclosing ellipses')
  expect_identical(pl_info(ord, 'Species', iris, spiders = TRUE)$sub, 'spiders to centroids')
  expect_identical(pl_info(ord, 'Species', iris, ellipses = 'pred', sub = 'Mine')$sub, 'Mine')
  expect_identical(plot_overlay_sub('data', 0.95, FALSE, NULL, word = 'regions'), '95% data regions')

  # The plot's limits hold the ellipses (prediction ellipses reach beyond
  # the samples).
  info <- pl_info(ord, 'Species', iris, ellipses = 'prediction', conf_level = 0.999)
  o    <- ord_overlays(ord, 'Species', iris, ellipses = 'prediction', conf_level = 0.999)
  exy  <- do.call(rbind, lapply(o, function (e) e$ellipse$xy))
  expect_true(all(exy[, 1] >= info$usr[[1]] & exy[, 1] <= info$usr[[2]]))
  expect_true(all(exy[, 2] >= info$usr[[3]] & exy[, 2] <= info$usr[[4]]))
  expect_true(max(exy[, 1]) > max(ord[, 1]) || min(exy[, 1]) < min(ord[, 1]))

  # Overlays follow `scaling` and `axes`.
  r  <- rda(iris[, 1:4])
  o1 <- ord_overlays(r, iris$Species, scaling = 1, spiders = TRUE)
  p1 <- ord_plot_scaling(r, 1:2, 1, 0)$rows
  expect_equal(o1$setosa$center, colMeans(p1[iris$Species == 'setosa', ]))
  o3 <- ord_overlays(ord, iris$Species, axes = c(1, 3), spiders = TRUE)
  expect_equal(unname(o3$setosa$center), unname(colMeans(ord[iris$Species == 'setosa', c(1, 3)])))

  # Weights: cca() and ca() results carry vegan's site weights, which the
  # moment kinds and spiders use, and the subtitle says so.
  set.seed(3)
  exc <- matrix(rpois(24 * 10, rep(c(5, 20, 50), length.out = 240)), 24,
                dimnames = list(paste0('S', 1:24), paste0('F', 1:10)))
  dn  <- ecodive::cca(exc)
  w  <- attr(dn, 'weights')
  expect_equal(unname(w), unname(rowSums(exc) / sum(exc)), tolerance = 1e-14)
  expect_identical(names(w), rownames(exc))
  expect_equal(attr(ca(exc), 'weights'), w, tolerance = 1e-14)
  gx <- rep(c('a', 'b', 'c', 'd'), length.out = nrow(exc))
  ow <- ord_overlays(dn, gx, ellipses = 'sd', spiders = TRUE)
  i  <- gx == 'a'
  cw <- stats::cov.wt(unclass(dn)[i, 1:2], wt = w[i] / sum(w[i]))
  expect_equal(unname(ow$a$center), unname(cw$center))
  expect_equal(unname(ow$a$ellipse$center), unname(cw$center))
  expect_equal(unname(ow$a$ellipse$cov), unname(cw$cov))
  expect_identical(pl_info(dn, gx, ellipses = 'sd')$sub, '95% sd ellipses; weighted by sample totals')
  expect_identical(pl_info(dn, gx, ellipses = 'data_t')$sub, '95% robust data ellipses')
  expect_null(ord_plot_weights(dn, 'ehull', NULL))
  expect_null(ord_plot_weights(dn, 'none', NULL))
  expect_identical(ord_plot_weights(dn, 'none', 'median'), unname(w))
  du <- dn
  attr(du, 'weights') <- NULL
  expect_null(ord_plot_weights(du, 'sd', NULL))
  ou <- ord_overlays(du, gx, ellipses = 'sd')
  expect_equal(unname(ou$a$ellipse$cov), unname(stats::cov(unclass(dn)[i, 1:2])))
  attr(du, 'weights') <- -w
  expect_null(ord_plot_weights(du, 'sd', NULL))

  # One axis (a strip chart): intervals, hulls and spiders per strip.
  l1 <- lda(iris[1:100, 1:4], factor(iris$Species[1:100]))
  expect_identical(ncol(l1), 1L)
  info <- pl_info(l1, ellipses = 'confidence', hulls = TRUE, spiders = TRUE, fill = TRUE)
  expect_identical(info$sub, '95% confidence intervals; convex hulls; spiders to centroids')
  o <- ord_overlays(l1, ellipses = 'prediction', hulls = TRUE, spiders = 'median')
  expect_identical(names(o), c('setosa', 'versicolor'))
  zz <- unclass(l1)[1:50, 1]
  expect_equal(o$setosa$ellipse$range, plot_interval(zz, 'prediction', 0.95)$range)
  expect_equal(o$setosa$hull, range(zz))
  expect_equal(o$setosa$center, stats::median(zz))
  expect_true(info$usr[[3]] <= min(c(o$setosa$ellipse$range, o$versicolor$ellipse$range)))
  # A one-axis result without groups, and a group of one.
  p1 <- pcoa(bray(iris[, 1:4]), n_axes = 1)
  expect_silent(pl(p1, ellipses = 'sd', hulls = TRUE, spiders = TRUE))
  g1 <- c(rep('a', 149), 'b')
  expect_warning(pl(p1, g1, ellipses = 'sd'), "No interval for 1 group with fewer than 2 samples or no spread: 'b'")

  # Fills: under the points (or over them with `type`), and with only a
  # hull segment to draw.
  expect_silent(pl(ord, 'Species', iris, ellipses = 'data', hulls = TRUE, fill = 0.3))
  expect_silent(pl(ord, 'Species', iris, ellipses = 'data', fill = TRUE, type = 'n'))
  expect_silent(pl(ord, 'Species', iris, ellipses = 'data', fill = TRUE, cex = 2))
  x2 <- x
  x2[3:13, ] <- rep(x2[2, ], each = 11)
  expect_silent(pl(x2, hulls = TRUE, fill = TRUE))

  # Every kind of ordination draws all three.
  draws <- function (o, ...) expect_silent(pl(o, ..., ellipses = 'data', hulls = TRUE, spiders = TRUE, fill = 0.2))
  draws(ord, 'Species', iris)
  draws(nmds(bray(iris[, 1:4]), seed = 1), iris$Species)
  draws(pca(iris[, 1:4]), iris$Species, scaling = 'covariance')
  draws(pca(iris[, 1:4]), iris$Species, scaling = 'contribution')
  draws(rda(iris[, 1:4]), iris$Species, scaling = 1)
  draws(rda(iris[, 1:4], data = iris, formula = ~ Species), 'Species', iris, scaling = 3)
  draws(dn, gx, scaling = 1)
  draws(ca(exc), gx, scaling = 3)
  draws(lda(iris[, 1:4], 'Species', iris))
  draws(plsda(iris[, 1:4], 'Species', iris))
  pr <- procrustes(pcoa(bray(iris[, 1:4])), pca(iris[, 1:4]))
  draws(pr, iris$Species)
  pt <- procrustes_test(pcoa(bray(iris[, 1:4])), pca(iris[, 1:4]), permutations = 9)
  expect_silent({
    grDevices::pdf(NULL)
    plot(pt, type = 'fit', groups = iris$Species, ellipses = 'sd', hulls = TRUE)
    grDevices::dev.off()
  })


  #--------------------------------------------------
  # ternary_plot(): the new kinds, hulls and spiders, in ilr coordinates.
  #--------------------------------------------------
  tp <- function (...) {
    grDevices::pdf(NULL)
    on.exit(grDevices::dev.off())
    ternary_plot(...)
  }
  V   <- rbind(c(1, -1, 0) / sqrt(2), c(1, 1, -2) / sqrt(6))
  ilr <- function (P) log(as.matrix(P)) %*% t(V)
  cl  <- function (m) m / rowSums(m)

  set.seed(5)
  xt  <- matrix(rpois(30 * 4, 50) + 1, 30, dimnames = list(NULL, paste0('F', 1:4)))
  gt  <- rep(c('A', 'B', 'C'), each = 10)
  r   <- tp(xt, parts = 1:3, groups = gt, ellipses = 'data_t', hulls = TRUE, spiders = TRUE, fill = 0.3)
  Z   <- ilr(r[, 1:3])
  for (k in c('A', 'B', 'C')) {
    i <- gt == k
    # Ellipses: the robust data ellipse of the group's ilr points.
    e <- plot_ellipse(Z[i, ], 'data_t', 0.95)
    expect_true(qf_err(ilr(attr(r, 'ellipses')[[k]][, 1:3]), e$center, e$cov, e$r2) < 1e-10)
    # Hulls: every 50th point is a vertex of the ilr points' hull.
    H  <- attr(r, 'hulls')[[k]]
    hv <- ilr(H[seq(1, nrow(H), by = 50), 1:3])
    expect_equal(unname(hv), unname(plot_hull(Z[i, ])), tolerance = 1e-12)
    expect_equal(unname(H[, 'x']), unname(tp_xy(H[, 1:3])[, 'x']))
    # Spiders: to the closed geometric mean.
    gm <- exp(colMeans(log(as.matrix(r[i, 1:3]))))
    expect_equal(unname(attr(r, 'spiders')[[k]][1, 1:3]), unname(gm / sum(gm)), tolerance = 1e-13)
  }
  expect_identical(colnames(attr(r, 'spiders')$A), c('F1', 'F2', 'F3', 'x', 'y'))
  r  <- tp(xt, parts = 1:3, groups = gt, spiders = 'median', center = TRUE, hulls = TRUE)
  Zc <- ilr(r[, 1:3])
  med <- .Call(C_spatial_median, Zc[gt == 'B', ] * 1, NULL)
  expect_equal(as.vector(ilr(attr(r, 'spiders')$B[, 1:3, drop = FALSE])), med, tolerance = 1e-12)
  expect_identical(attr(r, 'ellipses'), list())
  # Every new kind, with and without groups; two-point hulls; fills.
  for (k in c('data', 'sd', 'se', 'ehull')) {
    r <- tp(xt, parts = 1:3, groups = gt, ellipses = k, conf_level = if (k %in% c('sd', 'se')) NULL else 0.9)
    expect_identical(names(attr(r, 'ellipses')), c('A', 'B', 'C'))
  }
  r <- tp(xt[1:2, ], parts = 1:3, hulls = TRUE, spiders = TRUE, fill = TRUE)
  expect_identical(nrow(attr(r, 'hulls')$all), 51L)
  expect_identical(names(attr(r, 'spiders')), 'all')
  r <- tp(xt, parts = 1:3, ellipses = 'sd', conf_level = NULL, fill = TRUE)
  expect_identical(names(attr(r, 'ellipses')), 'all')
  expect_error(tp(xt, groups = gt, hulls = TRUE), 'apply to samples mode only')
  expect_error(tp(xt, groups = gt, spiders = TRUE), 'apply to samples mode only')
  expect_error(tp(xt, parts = 1:3, spiders = 'x'), '`spiders` must be')
  expect_error(tp(xt, parts = 1:3, fill = 3), '`fill` must be')
  # Zeros: hulls and spiders need logs, so the pseudocount is used.
  xz <- xt
  xz[1, 1] <- 0
  expect_warning(r <- tp(xz, parts = 1:3, hulls = TRUE), 'pseudocount')
  expect_true(attr(r, 'pseudocount') > 0)

#})
