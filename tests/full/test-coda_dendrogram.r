#test_that("coda_dendrogram", {

  # coda_dendrogram(): compositions::CoDaDendrogram()'s balances, means,
  # variances and drawing (data-raw/expected/coda_dendrogram.r), the
  # identities, the partitions, the layout, groups, and errors. Every plot
  # here goes to pdf(NULL), which is closed again.

  draw <- function (...) {
    grDevices::pdf(NULL)
    on.exit(grDevices::dev.off())
    v <- withVisible(coda_dendrogram(...))
    attr(v$value, 'visible') <- v$visible
    v$value
  }

  # The segments, title and subtitle a call draws, from its display list.
  recorded <- function (...) {
    grDevices::pdf(NULL)
    on.exit(grDevices::dev.off())
    grDevices::dev.control('enable')
    coda_dendrogram(...)
    calls <- grDevices::recordPlot()[[1]]
    seg <- NULL
    ttl <- NULL
    for (cl in calls) {
      fn <- cl[[2]][[1]]$name
      a  <- cl[[2]]
      if (identical(fn, 'C_segments'))
        seg <- rbind(seg, cbind(x0 = a[[2]], y0 = a[[3]], x1 = a[[4]], y1 = a[[5]]))
      if (identical(fn, 'C_title'))
        ttl <- list(main = a[[2]], sub = a[[3]], xlab = a[[4]], ylab = a[[5]])
    }
    list(segments = seg, title = ttl)
  }

  # Segments as a set: ends ordered, zero-length ones dropped, rows sorted.
  canon <- function (m) {
    sw <- m[, 'x0'] > m[, 'x1'] | (m[, 'x0'] == m[, 'x1'] & m[, 'y0'] > m[, 'y1'])
    m[sw, ] <- m[sw, c(3, 4, 1, 2)]
    m <- m[abs(m[, 1] - m[, 3]) + abs(m[, 2] - m[, 4]) > 1e-12, , drop = FALSE]
    m[do.call(order, as.data.frame(round(m, 9))), , drop = FALSE]
  }

  rowkey <- function (m) apply(m, 1L, paste, collapse = ',')

  # A matrix without its attributes but its dimensions.
  plain <- function (m) {
    m <- unclass(m)
    attributes(m) <- list(dim = dim(m))
    m
  }

  dev0  <- grDevices::dev.cur()


  # -----------------------------------------------------------------------
  # compositions::CoDaDendrogram() (outputs): balances, means, variances,
  # and every segment drawn, with horiz = FALSE (compositions' orientation)
  # and axes (-4, 4).
  # -----------------------------------------------------------------------

  cases <- readRDS('expected/coda_dendrogram.rds')
  for (nm in names(cases)) {
    cs   <- cases[[nm]]
    args <- list(cs$x, horiz = FALSE, limits = c(-4, 4), type = 'mean', labels = FALSE)
    if (is.null(cs$merge) && is.null(cs$tree)) args$basis <- cs$sbp
    if (!is.null(cs$tree)) args$tree <- cs$tree
    r <- do.call(draw, args)

    # The same partition, row for row (no sign flips).
    sbp <- attr(r, 'sbp')
    i   <- match(rowkey(sbp), rowkey(cs$sbp[, colnames(sbp)]))
    expect_false(anyNA(i), info = nm)
    expect_equal(r$mean, unname(cs$mean[i]), tolerance = 1e-12, info = nm)
    expect_equal(r$var,  unname(cs$var[i]),  tolerance = 1e-12, info = nm)
    b <- plain(ilr(cs$x, basis = sbp))
    expect_equal(b, plain(cs$balances[, i, drop = FALSE]), tolerance = 1e-12, info = nm)

    # Every segment: axes, variance bars and the leaves' lines.
    mine   <- canon(do.call(recorded, args)$segments)
    theirs <- canon(cs$segments)
    expect_identical(dim(mine), dim(theirs), info = nm)
    expect_true(max(abs(mine - theirs)) < 1e-12, info = nm)
  }

  # The paper's partition (Pawlowsky-Glahn & Egozcue 2011, Table 2): the
  # pooled total variance is the 2.65 of Figure 1's caption.
  food <- cases$food
  r <- draw(food$x, food$sbp)
  expect_identical(round(sum(r$var), 2), 2.65)

  # Groups: each group's means and variances are compositions' for that
  # group alone; East (the more variable) places the axes.
  r <- draw(food$x, food$sbp, groups = food$group, limits = c(-4, 4), horiz = FALSE)
  expect_identical(attr(r, 'layout_group'), 'E')
  for (g in c('W', 'E')) {
    rg <- r[r$group == g, ]
    cg <- cases[[paste0('food_', g)]]
    expect_equal(rg$mean, unname(cg$mean), tolerance = 1e-12)
    expect_equal(rg$var,  unname(cg$var),  tolerance = 1e-12)
    expect_identical(rg$n, rep(sum(food$group == g), 8L))
  }
  # East's layout is compositions' drawing of East alone.
  re <- draw(food$x[food$group == 'E', ], food$sbp, limits = c(-4, 4), horiz = FALSE)
  expect_identical(r$x[r$group == 'E'], re$x)
  expect_identical(r$y[r$group == 'E'], re$y)
  # West's means sit on the same axes (y), at West's own place along them.
  expect_identical(r$y[r$group == 'W'], re$y)


  # -----------------------------------------------------------------------
  # Identities: balances are ilr() coordinates; their variances add up to
  # the total variance.
  # -----------------------------------------------------------------------

  set.seed(2)
  xs <- matrix(
    stats::rpois(20 * 10, exp(stats::rnorm(200, 2, 1.2))), 20, 10,
    dimnames = list(sprintf('S%02d', 1:20), paste0('G', 1:10)) )
  stopifnot(any(xs == 0))
  x <- xs[, 1:8]
  r <- draw(x, pseudocount = 1)
  sbp <- attr(r, 'sbp')
  B <- plain(ilr(x, basis = sbp, pseudocount = 1))
  expect_identical(r$mean, unname(colMeans(B)))
  expect_identical(r$var, unname(apply(B, 2L, stats::var)))
  clr <- log(x + 1) - rowMeans(log(x + 1))
  expect_equal(sum(r$var), sum(apply(clr, 2L, stats::var)), tolerance = 1e-12)
  expect_equal(sum(r$var), attr(variation_array(x, pseudocount = 1), 'total_var'), tolerance = 1e-12)
  expect_equal(sum(r$var_prop), 1, tolerance = 1e-12)
  q <- apply(B, 2L, stats::quantile, probs = c(0.05, 0.25, 0.5, 0.75, 0.95), type = 7, names = FALSE)
  expect_identical(unname(as.matrix(r[, c('q05', 'q25', 'q50', 'q75', 'q95')])), t(q))
  expect_identical(attr(r, 'pseudocount'), 1)
  expect_identical(r$balance, paste0('b', 1:7))
  expect_true(all(is.na(r$group)) && all(r$n == nrow(x)))
  expect_identical(r$numerator[[1]], paste(colnames(x)[sbp[1, ] > 0], collapse = ', '))
  expect_identical(r$denominator[[1]], paste(colnames(x)[sbp[1, ] < 0], collapse = ', '))

  # The default limits: the largest |5% or 95% quantile|, made round.
  m <- max(abs(c(r$q05, r$q95)))
  expect_identical(attr(r, 'limits'), c(-1, 1) * max(pretty(c(0, m))))

  # The pseudocount rule: none without zeros, else half the smallest value.
  expect_identical(attr(draw(x + 1), 'pseudocount'), 0)
  expect_warning(r2 <- draw(x), 'pseudocount')
  expect_identical(attr(r2, 'pseudocount'), min(x[x > 0]) / 2)


  # -----------------------------------------------------------------------
  # Partitions.
  # -----------------------------------------------------------------------

  # Ward clustering of sqrt(vlr()), each merge's second branch the
  # numerator, rows in preorder.
  hc <- stats::hclust(sqrt(vlr(x, pseudocount = 1)), 'ward.D2')
  expect_identical(unname(sbp), unname(sbp_from_hclust(hc$merge, 8L)))

  # A hand-built merge: ((1, 2), (3, (4, 5))).
  mg <- rbind(c(-1L, -2L), c(-4L, -5L), c(-3L, 2L), c(1L, 3L))
  expect_identical(
    sbp_from_hclust(mg, 5L),
    matrix(
      c(-1, -1,  1,  1,  1,
         0,  0, -1,  1,  1,
         0,  0,  0, -1,  1,
        -1,  1,  0,  0,  0 ), 4, 5, byrow = TRUE,
      dimnames = list(paste0('b', 1:4), NULL) ))
  expect_silent(ilr(nz_counts, basis = sbp_from_hclust(mg, 5L)))

  # A tree: philr()'s uniform coordinates, by node label.
  r  <- draw(ecodive::ex_counts, tree = ecodive::ex_tree, pseudocount = 1)
  ph <- philr(ecodive::ex_counts, ecodive::ex_tree, pseudocount = 1)
  expect_identical(sort(r$balance), sort(colnames(ph)))
  B  <- plain(ilr(ecodive::ex_counts, basis = attr(r, 'sbp'), pseudocount = 1))
  expect_equal(B, plain(ph[, r$balance]), tolerance = 1e-12)
  expect_equal(r$mean, unname(colMeans(ph)[r$balance]), tolerance = 1e-12)
  sp <- sbp_from_phylo(attr(ph, 'tree'))
  expect_identical(rownames(sp), colnames(ph))
  expect_identical(colnames(sp), colnames(ecodive::ex_counts))

  # The tree inside `counts` is used; tree = FALSE clusters instead.
  xt <- ecodive::ex_counts
  attr(xt, 'tree') <- ecodive::ex_tree
  expect_identical(draw(xt, pseudocount = 1)$balance, r$balance)
  axes_of <- function (r) sprintf('; axes (%s, %s)', plot_num(attr(r, 'limits')[[1]]), plot_num(attr(r, 'limits')[[2]]))
  expect_identical(
    recorded(xt, pseudocount = 1)$title$sub,
    paste0('Partition: from the tree', axes_of(r)) )
  rw <- draw(xt, tree = FALSE, pseudocount = 1)
  expect_identical(rw$balance, paste0('b', 1:5))
  expect_identical(
    recorded(xt, tree = FALSE, pseudocount = 1)$title$sub,
    paste0('Partition: Ward clustering of log-ratio variances', axes_of(rw)) )
  # A given basis wins over the tree inside `counts`.
  hel <- sign(helmert_basis(6L))
  rb  <- draw(xt, hel, pseudocount = 1)
  expect_identical(rb$balance, paste0('b', 5:1))
  expect_identical(recorded(xt, hel, pseudocount = 1)$title$sub, paste0('Partition: given', axes_of(rb)))

  # A polytomy is resolved, with a warning; tips that aren't features are
  # dropped.
  tp <- read_tree('((a:1,b:1,c:1):1,(d:1,e:1,z:1):1);')
  xp <- nz_counts
  colnames(xp) <- c('a', 'b', 'c', 'd', 'e')
  expect_warning(rp <- draw(xp, tree = tp), 'more than two children')
  expect_identical(nrow(rp), 4L)
  tp <- read_tree('(((a:1,b:1,c:1):1,(d:1,e:1):1):1,z:5);')
  expect_warning(draw(xp, tree = tp), '1 node with')
  tp <- read_tree('((a:1,b:1,c:1):1,d:1,e:1);')
  w  <- character(0)
  withCallingHandlers(draw(xp, tree = tp), warning = function (e) {
    w <<- c(w, conditionMessage(e))
    invokeRestart('muffleWarning') })
  expect_true(any(grepl('has 2 nodes with more than two children', w)))
  # An unrooted tree whose root isn't at the midpoint.
  tu <- read_tree('(a:1,b:1,(c:1,(d:1,e:5):1):1);')
  w  <- character(0)
  withCallingHandlers(draw(xp, tree = tu), warning = function (e) {
    w <<- c(w, conditionMessage(e))
    invokeRestart('muffleWarning') })
  expect_true(any(grepl('unrooted', w)))

  # A given SBP: rows in any order, named by row; columns matched by name.
  sc <- cases$scrambled
  r  <- draw(sc$x, sc$sbp)
  expect_identical(r$balance, c('b2', 'b3', 'b6', 'b4', 'b5', 'b1'))
  sbp <- sc$sbp
  rownames(sbp) <- paste0('r', 1:6)
  expect_identical(draw(sc$x, sbp[, 7:1])$balance, c('r2', 'r3', 'r6', 'r4', 'r5', 'r1'))
  expect_identical(attr(draw(sc$x, sbp[, 7:1]), 'sbp'), attr(draw(sc$x, sbp), 'sbp'))

  # Without feature names: the basis's, else 1..D.
  xu <- unname(sc$x)
  expect_identical(colnames(attr(draw(xu, sc$sbp), 'sbp')), LETTERS[1:7])
  expect_identical(colnames(attr(draw(xu, unname(sc$sbp)), 'sbp')), as.character(1:7))
  expect_identical(colnames(attr(draw(xu), 'sbp')), as.character(1:7))
  expect_identical(draw(xu, unname(sc$sbp))$mean, draw(sc$x, sc$sbp)$mean)

  # sbp_tree(): the partition's tree, and why a matrix isn't one.
  expect_error(sbp_tree(rbind(c(1, -1, 0), c(0, 1, -1))), 'no row splits every feature')
  expect_error(sbp_tree(rbind(c(1, -1, 1), c(1, -1, -1))), 'more than one row')
  expect_error(sbp_tree(rbind(c(1, 1, -1, -1), c(1, -1, 0, 0), c(1, 0, -1, 0))), 'rows 2 and 3 overlap')
  expect_error(sbp_tree(rbind(c(1, 1, -1, -1), c(1, -1, 0, 0), c(0, 1, 0, -1))), 'denominator of row 1')
  expect_error(sbp_tree(rbind(c(1, 1, -1, -1), c(0, 0, 1, -1), c(1, 0, -1, 0))), 'numerator of row 1')
  expect_error(sbp_tree(rbind(c(1, 1, 1, -1), c(1, -1, 0, 0), c(1, -1, -1, 0))), 'denominator of row 3')
  # An orthogonal SBP that doesn't nest (a Hadamard basis).
  had <- rbind(c(1, 1, -1, -1), c(1, -1, 1, -1), c(1, -1, -1, 1))
  expect_silent(ilr(nz_counts[, 1:4], basis = had))
  expect_error(draw(nz_counts[, 1:4], had), 'not a sequential binary partition: more than one row')


  # -----------------------------------------------------------------------
  # The layout.
  # -----------------------------------------------------------------------

  x <- xs
  r <- draw(x, pseudocount = 1)
  sbp <- attr(r, 'sbp')
  D   <- ncol(sbp)
  phy <- sbp_tree(sbp)
  w   <- tree_walk(phy)
  par <- w$parent[D + 1:(D - 1)] - D
  expect_identical(w$pre[w$pre > D] - D, 1:(D - 1))     # rows in preorder

  # x: each axis is its variance left of its parent's; the first balance's
  # line ends at the right edge W; all x >= 0, one at 0.
  ch <- which(par > 0)
  expect_equal(r$x[ch] + r$var[ch], r$x[par[ch]], tolerance = 1e-12)
  W <- r$x[[1]] + r$var[[1]]
  expect_true(all(r$x >= 0) && min(r$x) == 0)
  expect_equal(max(vapply(seq_len(D - 1), function (k) {
    s <- 0
    while (k > 0) { s <- s + r$var[[k]]; k <- par[[k]] }
    s }, 0)), W, tolerance = 1e-12)

  # y: each mean within its axis, at its place in (-u, u).
  lay <- cd_layout(w, D, r$mean, r$var, attr(r, 'limits')[[2]])
  expect_identical(sort(lay$leaf), as.double(1:D))
  expect_identical(lay$leaf[which(sbp[1, ] > 0)] > max(lay$leaf[which(sbp[1, ] < 0)]), rep(TRUE, sum(sbp[1, ] > 0)))
  expect_identical(lay$p, r$y)
  expect_identical(lay$h, r$x)
  expect_true(all(lay$lo < r$y & r$y < lay$hi))
  u <- attr(r, 'limits')[[2]]
  expect_equal((r$y - lay$lo) / (lay$hi - lay$lo) * 2 * u - u, r$mean, tolerance = 1e-12)

  # horiz = FALSE: the same layout, turned.
  rv <- draw(x, pseudocount = 1, horiz = FALSE)
  expect_identical(rv$x, r$y)
  expect_identical(rv$y, r$x)

  # Clamping: means beyond the limits sit at the axis' end.
  rc <- draw(x, pseudocount = 1, limits = c(-0.1, 0.1))
  big <- rc$mean > 0.1
  sml <- rc$mean < -0.1
  expect_true(any(big) && any(sml))
  lc <- cd_layout(w, D, rc$mean, rc$var, 0.1)
  expect_identical(rc$y[big], lc$hi[big])
  expect_identical(rc$y[sml], lc$lo[sml])
  expect_identical(attr(rc, 'limits'), c(-0.1, 0.1))
  expect_identical(rc$var, r$var)

  # No variance at all (identical samples): drawn, W = 0.
  x0 <- matrix(rep(1:5, each = 4), 4, 5, dimnames = list(NULL, letters[1:5]))
  r0 <- draw(x0)
  expect_true(all(r0$var == 0) && all(r0$x == 0))
  expect_identical(attr(draw(x0 * 0 + 3), 'limits'), c(-1, 1))

  # Two features: one balance.
  r2 <- draw(nz_counts[, 1:2])
  expect_identical(nrow(r2), 1L)
  expect_identical(r2$x, 0)
  expect_identical(r2$var_prop, 1)


  # -----------------------------------------------------------------------
  # Groups.
  # -----------------------------------------------------------------------

  set.seed(1)
  x   <- matrix(rpois(30 * 6, 20), 30, 6, dimnames = list(sprintf('S%02d', 1:30), paste0('F', 1:6)))
  x[1:10, 1] <- x[1:10, 1] * 8
  grp <- rep(c('b', 'a', 'c'), each = 10)
  meta <- data.frame(site = grp, row.names = rownames(x))
  r   <- draw(x, groups = grp)
  B   <- plain(ilr(x, basis = attr(r, 'sbp')))
  expect_identical(r$group, rep(c('a', 'b', 'c'), 5))
  for (g in c('a', 'b', 'c')) {
    i <- grp == g
    expect_identical(r$mean[r$group == g], unname(colMeans(B[i, ])))
    expect_identical(r$var[r$group == g],  unname(apply(B[i, ], 2L, stats::var)))
    expect_equal(sum(r$var_prop[r$group == g]), 1, tolerance = 1e-12)
  }
  tot <- tapply(r$var, r$group, sum)
  expect_identical(attr(r, 'layout_group'), names(which.max(tot)))
  lg  <- r[r$group == attr(r, 'layout_group'), ]
  for (g in c('a', 'b', 'c')) expect_identical(r$x[r$group == g], lg$x)
  expect_identical(draw(x, groups = 'site', data = meta)[, 1:15], r[, 1:15])
  expect_identical(recorded(x, groups = 'site', data = meta)$title$xlab,
                   sprintf('Variance (total = %s in %s)', plot_num(max(tot)), attr(r, 'layout_group')))
  expect_identical(recorded(x)$title$xlab, sprintf('Variance (total = %s)', plot_num(sum(draw(x)$var))))
  # A factor keeps its level order; colours by name.
  rf <- draw(x, groups = factor(grp, levels = c('c', 'b', 'a', 'zz')), col = c(a = 'red', b = 'blue', c = 'green', zz = 'grey'))
  expect_identical(rf$group[1:3], c('c', 'b', 'a'))
  # Numeric groups are levels; NA is a group of its own.
  expect_identical(unique(draw(x, groups = rep(1:2, 15))$group), c('1', '2'))
  gna <- grp
  gna[1:3] <- NA
  expect_identical(unique(draw(x, groups = gna)$group), c('a', 'b', 'c', 'NA'))
  nna <- rep(1:2, 15)
  nna[1:3] <- NA
  expect_identical(unique(draw(x, groups = nna)$group), c('1', '2', 'NA'))

  # A group of one sample: a mean, no variance (one warning).
  g1 <- grp
  g1[[30]] <- 'z'
  expect_warning(r1 <- draw(x, groups = g1), '"z" has one sample')
  expect_true(all(is.na(r1$var[r1$group == 'z'])) && all(r1$n[r1$group == 'z'] == 1L))
  expect_identical(r1$mean[r1$group == 'z'], unname(B[30, ]))
  g2 <- g1
  g2[[29]] <- 'y'
  expect_warning(draw(x, groups = g2, type = 'mean'), '"y", "z" have one sample')
  expect_error(draw(x[1:2, ], groups = c('a', 'b')), 'a group of at least 2 samples')
  expect_error(draw(x[1, , drop = FALSE]), 'at least 2 samples')
  expect_error(draw(x[1, , drop = FALSE], sign(helmert_basis(6L))), 'A CoDa-dendrogram needs at least 2 samples')


  # -----------------------------------------------------------------------
  # Drawing, and what it leaves behind.
  # -----------------------------------------------------------------------

  seed0 <- get('.Random.seed', globalenv())
  r <- draw(x, groups = grp)
  expect_false(attr(r, 'visible'))
  rec <- recorded(x, groups = grp, main = 'Mine', type = 'mean', labels = 2, legend = 'bottomleft')
  expect_identical(rec$title$main, 'Mine')
  expect_identical(rec$title$sub, sprintf('Partition: Ward clustering of log-ratio variances; axes (-%s, %s)', attr(r, 'limits')[2], attr(r, 'limits')[2]))
  expect_identical(recorded(x)$title$main, 'CoDa-dendrogram')
  expect_true(is.data.frame(draw(x, labels = FALSE, legend = NULL, horiz = FALSE, axes = FALSE)))
  expect_true(is.data.frame(draw(x, groups = grp, limits = c(-0.2, 0.2), horiz = FALSE, yaxt = 'n')))
  expect_true(is.data.frame(draw(x, xaxt = 'n', col = 'blue')))
  expect_identical(draw(x, margin = 1L), draw(t(x), margin = 2L))
  expect_identical(draw(x, cpus = 1L), draw(x, cpus = 4L))
  expect_identical(draw(x, groups = grp, cpus = 1L), draw(x, groups = grp, cpus = 2L))

  expect_identical(grDevices::dev.cur(), dev0)
  expect_identical(get('.Random.seed', globalenv()), seed0)


  # -----------------------------------------------------------------------
  # Errors.
  # -----------------------------------------------------------------------

  expect_error(draw(x, food$sbp, tree = ecodive::ex_tree), 'Give `basis` or `tree`, not both')
  expect_error(draw(x, helmert_basis(6L)), 'an orthonormal basis has no tree')
  expect_error(draw(x, food$sbp), '`basis` must be a 5 x 6 matrix')
  expect_error(draw(ecodive::ex_counts[, 1:5], tree = read_tree('((a:1,b:1):1,c:1);')), 'not in `tree`')
  expect_error(draw(x, tree = 'x'), 'not a valid phylo')
  expect_error(draw(x, limits = c(-1, 2)), '`limits` must be NULL or c\\(-u, u\\)')
  expect_error(draw(x, limits = c(1, -1)), '`limits`')
  expect_error(draw(x, limits = 3), '`limits`')
  expect_error(draw(x, limits = c(-Inf, Inf)), '`limits`')
  expect_error(draw(x, type = 'x'), 'should be one of')
  expect_error(draw(x, horiz = NA), '`horiz` must be TRUE or FALSE')
  expect_error(draw(x, labels = -1), '`labels`')
  expect_error(draw(x, legend = 'nowhere'), '`legend`')
  expect_error(draw(x[, 1, drop = FALSE]), 'at least 2 features')
  expect_error(draw(x, groups = 1:3), '`groups`')

#})
