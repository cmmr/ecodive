# Writes tests/full/expected/ord_ellipses.rds: reference group overlays
# (ellipses, hulls, spiders) for test-ord_ellipses.r, so that the tests need
# no reference package.
#
# Run from the package root:  Rscript data-raw/expected/ord_ellipses.r
#
# vegan, car, MASS and cluster are GPL, and ggplot2's stat_ellipse() was
# adapted from car: only their outputs are used, never their source.
# Generated with vegan 2.7.8 (cluster 2.1.8.3), ggplot2 4.0.4, car 3.1-5
# and MASS 7.3-60.0.1, under R 4.3.3.
#
# Holds one element per set of coordinates:
#
#   pcoa    Classical scaling (stats::cmdscale(), 2 axes) of the Bray-Curtis
#           dissimilarities of iris[, 1:4] (vegan::vegdist()), grouped by
#           species.
#   rda1    vegan::rda(iris[, 1:4]) sites in scaling 1, axes 1-2, by
#           species.
#   small   A made-up 9-point plane, groups of 4, 3 and 2 points.
#   cca1, cca2, cca3
#           vegan::cca(dune) sites in scalings 1, 2 and 3, axes 1-2, by
#           Management, with the sites' weights (`w`), which vegan uses.
#
# Each holds `X` (the coordinates), `g` (the groups), `w` (NULL, or the
# weights) and:
#
#   sd, sd95, se, se95, ehull
#           vegan::ordiellipse(kind = "sd", "se" without and with conf =
#           0.95, and "ehull"): per group, `center`, `cov` and `scale` (the
#           ellipse is cov * scale^2), and `area` (from summary()).
#   hull    vegan::ordihull(): per group, the vertices (unique rows) and
#           `area`.
#   centroid, median
#           vegan::ordispider(spiders = "centroid", "median"): each group's
#           centre (the end of its spiders).
#   gg_norm, gg_t
#           ggplot2::stat_ellipse(type = "norm", "t", level = 0.95): the
#           drawn points of each group (ggplot2 draws none below 4 points).
#   car, car_robust
#           car::dataEllipse(levels = 0.95, robust = FALSE, TRUE): the drawn
#           points of each group of 4 or more.
#   trob    MASS::cov.trob(): each group's `center` and `cov`.
#
# `trob_sim` holds MASS::cov.trob() of 30 simulated planes of 5 to 60
# points (with an outlier), to check the iteration and its stopping rule:
# list(Z, center, cov, iter).

lib <- Sys.getenv('ECODIVE_REF_LIB')   # where vegan 2.7.8 etc. are installed
if (nzchar(lib)) .libPaths(c(strsplit(lib, ':')[[1]], .libPaths()))

suppressPackageStartupMessages({
  library(vegan)
  library(ggplot2)
  library(car)
  library(MASS)
})
stopifnot(packageVersion('vegan') == '2.7.8')

data(dune, dune.env)

refs <- function (X, g, w = NULL, ord = NULL, scaling = NULL) {

  X <- unname(as.matrix(X))
  g <- factor(g)
  # ordiellipse() and friends draw on the current plot.
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off())
  plot(X, asp = 1)

  # vegan works on `ord` (to use its weights) or on the matrix.
  call_vegan <- function (fun, ...) {
    if (is.null(ord)) fun(X, g, ...)
    else fun(ord, g, scaling = scaling, choices = 1:2, ...)
  }
  ell <- function (...) {
    e <- call_vegan(ordiellipse, draw = 'none', ...)
    a <- summary(e)
    lapply(stats::setNames(names(e), names(e)), function (nm) list(
      center = unname(e[[nm]]$center), cov = unname(e[[nm]]$cov),
      scale = e[[nm]]$scale, area = unname(a['Area', nm]) ))
  }

  big <- names(which(table(g) >= 4))
  gg  <- function (type) {
    df <- data.frame(x = X[, 1], y = X[, 2], g = g)
    df <- df[df$g %in% big, ]
    L  <- suppressWarnings(layer_data(
      ggplot(df, aes(x, y, group = g)) + stat_ellipse(type = type, level = 0.95) ))
    lv <- levels(droplevels(df$g))
    lapply(stats::setNames(lv, lv), function (nm)
      unname(as.matrix(L[L$group == match(nm, lv), c('x', 'y')])) )
  }
  cr <- function (robust) lapply(stats::setNames(big, big), function (nm) {
    i <- g == nm
    unname(dataEllipse(X[i, 1], X[i, 2], levels = 0.95, draw = FALSE, robust = robust))
  })

  h  <- call_vegan(ordihull, draw = 'none')
  ha <- summary(h)
  sc <- call_vegan(ordispider, spiders = 'centroid')
  sm <- call_vegan(ordispider, spiders = 'median')
  first <- function (s) lapply(stats::setNames(levels(g), levels(g)), function (nm)
    unname(s[which(g == nm)[[1]], ]) )

  list(
    X = X, g = g, w = w,
    sd    = ell(kind = 'sd'),
    sd95  = ell(kind = 'sd', conf = 0.95),
    se    = ell(kind = 'se'),
    se95  = ell(kind = 'se', conf = 0.95),
    ehull = ell(kind = 'ehull'),
    hull  = lapply(stats::setNames(names(h), names(h)), function (nm) list(
      vertices = unique(unname(h[[nm]])), area = unname(ha['Area', nm]) )),
    centroid = first(sc),
    median   = first(sm),
    gg_norm  = gg('norm'),
    gg_t     = gg('t'),
    car        = cr(FALSE),
    car_robust = cr(TRUE),
    trob = lapply(stats::setNames(big, big), function (nm) {
      r <- cov.trob(X[g == nm, ])
      list(center = unname(r$center), cov = unname(r$cov))
    }) )
}

d   <- vegdist(iris[, 1:4], 'bray')
out <- list(
  pcoa  = refs(cmdscale(d, k = 2), iris$Species),
  rda1  = refs(scores(rda(iris[, 1:4]), display = 'sites', scaling = 1, choices = 1:2), iris$Species),
  small = refs(
    cbind(c(0, 1, 0.3, 1.4, 3, 3.5, 3.1, -1, -1.6),
          c(0, 0.2, 1.1, 1.3, 2, 2.6, 3.2, 3, 2.5)),
    rep(c('A', 'B', 'C'), c(4, 3, 2)) ) )

o <- cca(dune)
for (sc in 1:3)
  out[[paste0('cca', sc)]] <- refs(
    scores(o, display = 'sites', scaling = sc, choices = 1:2),
    dune.env$Management, w = unname(weights(o, display = 'sites')),
    ord = o, scaling = sc )

set.seed(2)
out$trob_sim <- lapply(1:30, function (i) {
  m <- sample(5:60, 1)
  Z <- cbind(rnorm(m), rnorm(m) * runif(1, 0.2, 3))
  Z[1, ] <- Z[1, ] * runif(1, 1, 6)
  r <- cov.trob(Z)
  list(Z = Z, center = unname(r$center), cov = unname(r$cov), iter = r$iter)
})

saveRDS(out, 'tests/full/expected/ord_ellipses.rds', version = 2)
