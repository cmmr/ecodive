# Copyright (c) 2026 ecodive authors
# Licensed under the MIT License: https://opensource.org/license/mit


# Helpers for heatmaps drawn with graphics::image(): abundance_heatmap()
# uses them; plot.ecodive_dist(), plot.ecodive_cross_assoc() and
# composition_barplot() may adopt them later, without changing their output.


# Draws the matrix `z` into the current plot, in user coordinates where
# column j is the cell [xs[j] - 0.5, xs[j] + 0.5] and row i the cell
# [r - 0.5, r + 0.5] with r = nrow(z) - i + 1: the first row at the top,
# as image() would draw it at the bottom. Columns missing from `xs` (gaps)
# and NA values are left blank. Drawn as a raster image above 100 columns,
# where the device can. `args` (the user's, for image()) override the
# defaults.
heatmap_panel <- function (z, xs, pal, brk, args = list()) {
  R  <- nrow(z)
  W  <- max(xs)
  zz <- matrix(NA_real_, W, R)
  zz[xs, ] <- t(z[rev(seq_len(R)), , drop = FALSE])
  rast <- W > 100 && identical(grDevices::dev.capabilities('rasterImage')$rasterImage, 'yes')
  plot_do(
    graphics::image, c(list(x = seq(0.5, W + 0.5), y = seq(0.5, R + 0.5), z = zz), args),
    list(col = pal, breaks = brk, zlim = range(brk), add = TRUE, useRaster = rast) )
  invisible()
}


# Draws the tree `hc` (from stats::hclust()) in the current plot: its
# leaves (observation j at `leaf[j]`, in user coordinates along the axis)
# at `base` inches on the device, and its root `size` inches from there
# (negative: towards the left or the bottom). `horiz`: the leaves run down
# the y axis and the tree grows along x. Each merge sits midway between its
# two branches, at its height.
heatmap_tree <- function (hc, leaf, base, size, horiz = FALSE) {

  mg  <- hc$merge
  h   <- hc$height
  k   <- nrow(mg)
  top <- max(abs(h), 0)
  if (!(top > 0)) top <- 1

  at <- numeric(k)
  a0 <- a1 <- h0 <- h1 <- numeric(3L * k)
  pos <- function (e) if (e < 0) leaf[[-e]] else at[[e]]
  hgt <- function (e) if (e < 0) 0 else h[[e]]

  for (i in seq_len(k)) {
    pa <- pos(mg[i, 1]); pb <- pos(mg[i, 2])
    at[[i]] <- (pa + pb) / 2
    s <- 3L * (i - 1L) + 1:3
    a0[s] <- c(pa, pb, pa)
    a1[s] <- c(pa, pb, pb)
    h0[s] <- c(hgt(mg[i, 1]), hgt(mg[i, 2]), h[[i]])
    h1[s] <- h[[i]]
  }

  h0 <- base + size * h0 / top
  h1 <- base + size * h1 / top
  if (horiz) {
    graphics::segments(
      graphics::grconvertX(h0, 'inches', 'user'), a0,
      graphics::grconvertX(h1, 'inches', 'user'), a1, xpd = NA )
  }
  else {
    graphics::segments(
      a0, graphics::grconvertY(h0, 'inches', 'user'),
      a1, graphics::grconvertY(h1, 'inches', 'user'), xpd = NA )
  }
  invisible()
}
