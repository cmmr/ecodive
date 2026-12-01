#test_that("tree_plot", {

  # tree_plot(): the layouts by hand, values and their sources, the
  # drawing on a null device, the circular layout and LEfSe's cladogram,
  # and errors. Every plot here goes to pdf(NULL), which is closed again.

  draw <- function (...) {
    grDevices::pdf(NULL)
    on.exit(grDevices::dev.off())
    v <- withVisible(tree_plot(...))
    attr(v$value, 'visible') <- v$visible
    v$value
  }

  # The title and subtitle that a call draws, from the recorded display list.
  titles <- function (...) {
    grDevices::pdf(NULL)
    on.exit(grDevices::dev.off())
    grDevices::dev.control('enable')
    tree_plot(...)
    calls <- grDevices::recordPlot()[[1]]
    for (cl in calls) {
      fn <- cl[[2]][[1]]
      if (identical(fn$name, 'C_title')) return (list(main = cl[[2]][[2]], sub = cl[[2]][[3]]))
    }
    NULL   # nocov
  }


  # -----------------------------------------------------------------------
  # The rectangular layout.
  # -----------------------------------------------------------------------

  tr  <- read_tree('((a:1,b:2)x:1,((c:1,d:0.5)y:2,e:4)z:0.5)r;')
  lay <- tree_layout(tr)
  ntip <- 5L
  expect_identical(lay$label, c('a', 'b', 'c', 'd', 'e', 'r', 'x', 'z', 'y'))
  # Tips Ntip..1 in preorder; internal nodes at their first and last child.
  expect_identical(lay$y[1:5], c(5, 4, 3, 2, 1))
  int <- which(!lay$is_tip)
  expect_identical(lay$y[int], (lay$y[lay$first[int]] + lay$y[lay$last[int]]) / 2)
  expect_identical(lay$y[int], c(3.125, 4.5, 1.75, 2.5))
  # x: the summed branch lengths from the root.
  expect_identical(lay$x, c(2, 3, 3.5, 3, 4.5, 0, 1, 0.5, 2.5))
  expect_identical(lay$parent, c(7L, 7L, 9L, 9L, 8L, NA, 6L, 6L, 8L))
  expect_identical(lay$depth, c(2L, 2L, 3L, 3L, 2L, 0L, 1L, 1L, 2L))
  expect_identical(lay$lo, c(5, 4, 3, 2, 1, 1, 4, 1, 2))
  expect_identical(lay$hi, c(5, 4, 3, 2, 1, 5, 5, 3, 3))
  expect_false(attr(lay, 'no_lengths'))
  # A root edge moves everything right.
  tr2 <- tr
  tr2$root.edge <- 1.5
  expect_identical(tree_layout(tr2)$x, lay$x + 1.5)
  expect_identical(draw(tr2)$x, lay$x + 1.5)

  # Aligned tips: x = the root's height minus the node's; tips at the max.
  la <- tree_layout(tr, aligned = TRUE)
  expect_identical(la$x, c(3, 3, 3, 3, 3, 0, 2, 1, 2))
  expect_identical(la$y, lay$y)
  expect_true(all(la$x[la$is_tip] == max(la$x)))
  # Each node at least one step right of its parent; tips aligned.
  expect_true(all(la$x[-6] >= la$x[la$parent[-6]] + 1))

  # Walk helpers (shared with coda_dendrogram()).
  expect_identical(tree_preorder(tr), c(6L, 7L, 1L, 2L, 8L, 9L, 3L, 4L, 5L))
  ch <- tree_children(tr)
  expect_identical(ch[[6]], c(7L, 8L))
  expect_identical(ch[[8]], c(9L, 5L))
  expect_identical(ch[[1]], integer(0))

  # On ecodive::ex_tree, by hand: summed lengths.
  le <- tree_layout(ecodive::ex_tree)
  len <- function (v) { s <- 0; while (!is.na(le$parent[v])) { s <- s + ecodive::ex_tree$edge.length[ecodive::ex_tree$edge[, 2] == v]; v <- le$parent[v] }; s }
  expect_equal(le$x, vapply(seq_len(nrow(le)), len, 0), tolerance = 1e-15)
  expect_identical(sort(le$y[le$is_tip]), as.double(1:6))

  # A polytomy and a one-child node.
  tp <- read_tree('((a:1,b:1,c:1,d:1)x:1,(e:2)y:1)r;')
  lp <- tree_layout(tp)
  expect_identical(lp$y[c(1:5)], c(5, 4, 3, 2, 1))
  expect_identical(lp$y[lp$label == 'x'], 3.5)
  expect_identical(lp$y[lp$label == 'y'], 1)
  expect_identical(lp$x[lp$label == 'e'], 3)

  # A caterpillar of 5,000 tips: no recursion.
  n   <- 5000L
  nw  <- paste0(strrep('(', n - 1L), 't1:1', paste0(',t', 2:n, ':1):1', collapse = ''), ';')
  cat <- read_tree(nw)
  lc  <- tree_layout(cat)
  expect_identical(nrow(lc), 2L * n - 1L)
  expect_identical(max(lc$depth), n - 1L)
  expect_identical(max(lc$x), as.double(n - 1L))
  lc <- tree_layout(cat, TRUE)
  expect_true(all(lc$x[lc$is_tip] == n - 1))

  # No branch lengths: tips aligned, and a note.
  t0 <- read_tree('((a,b),c);')
  l0 <- tree_layout(t0)
  expect_true(attr(l0, 'no_lengths'))
  expect_identical(l0$x, c(2, 2, 2, 0, 1))
  tz <- read_tree('((a:0,b:0):0,c:0);')
  expect_true(attr(tree_layout(tz), 'no_lengths'))


  # -----------------------------------------------------------------------
  # Values.
  # -----------------------------------------------------------------------

  v <- tree_values(c(a = 1, z = -2), tr)
  expect_identical(v, c(1, NA, NA, NA, NA, NA, NA, -2, NA))
  v <- tree_values(as.double(1:9), tr)
  expect_identical(v, as.double(1:9))
  v <- tree_values(factor(c(x = 'p', e = 'q')), tr)
  expect_identical(as.character(v), c(NA, NA, NA, NA, 'q', NA, 'p', NA, NA))
  expect_identical(levels(v), c('p', 'q'))
  expect_error(tree_values(c(a = 1, nope = 2, nada = 3), tr), 'not tip or node labels of `tree`: "nope", "nada"')
  expect_error(tree_values(1:3, tr), 'one value per node \\(Ntip \\+ Nnode = 9\\)')
  expect_error(tree_values(c(q = 1, w = 2, s = 3, t = 4, u = 5, v = 6), tr), '"q", "w", "s", "t", "u", \\.\\.\\.')
  t3 <- read_tree('((a:1,b:1):1,c:1);')
  expect_identical(tree_values(c(c = 2, a = 1), t3), c(1, NA, 2, NA, NA))
  expect_error(tree_values(c(x = 1), t3), 'not tip or node labels')
  expect_error(tree_values(list(1), tr), 'must be a numeric')
  expect_identical(levels(tree_factor(c(TRUE, FALSE, NA))), 'TRUE')
  expect_identical(as.character(tree_factor(c(TRUE, FALSE, NA))), c('TRUE', NA, NA))
  expect_identical(levels(tree_factor(c('b', 'a', NA, 'b'))), c('a', 'b'))

  z <- draw(tr, values = c(a = 1, z = -2, y = 0.5))
  expect_false(attr(z, 'visible'))
  expect_identical(names(z), c('node', 'label', 'parent', 'is_tip', 'x', 'y', 'value', 'shaded'))
  expect_identical(z$value, c(1, NA, NA, NA, NA, NA, NA, -2, 0.5))
  expect_identical(z$x, lay$x)
  expect_identical(z$y, lay$y)
  expect_identical(titles(tr)$main, NULL)

  # rpca_phylo(): the loadings of one axis.
  ord <- rpca_phylo(ecodive::ex_counts, ecodive::ex_tree, n_axes = 2, cpus = 1)
  z   <- draw(ord, axes = 2)
  L   <- attr(ord, 'loadings')
  tro <- attr(ord, 'tree')
  expect_identical(z$value, unname(L[c(tro$tip.label, tro$node.label), 2]))
  expect_identical(titles(ord)$main, 'Phylogenetic Robust Aitchison PCA: loadings on axis 1')
  expect_error(draw(ord, axes = 1:2), '`axes` must be one axis number from 1 to 2')
  expect_error(draw(ord, axes = 3), '`axes`')
  expect_error(draw(ord, values = 1), '`values` can\'t be given with an rpca_phylo\\(\\) result')
  expect_error(draw(ord, groups = 1:4), '`groups` and `data` are only used with a philr')

  # philr(): mean balances, or the difference between two groups.
  p  <- suppressWarnings(philr(ecodive::ex_counts, ecodive::ex_tree, pseudocount = 1))
  tp <- attr(p, 'tree')
  z  <- draw(p)
  expect_equal(z$value[-(1:6)], unname(colMeans(p)[tp$node.label]), tolerance = 1e-15)
  expect_true(all(is.na(z$value[1:6])))
  expect_identical(titles(p)$main, 'PhILR balances')
  g  <- c('a', 'a', 'b', 'b')
  z  <- draw(p, groups = g)
  dd <- colMeans(p[3:4, ]) - colMeans(p[1:2, ])
  expect_equal(z$value[-(1:6)], unname(dd[tp$node.label]), tolerance = 1e-15)
  expect_identical(titles(p, groups = g)$sub, 'Mean balance in b minus in a')
  meta <- data.frame(grp = factor(g, levels = c('b', 'a')), row.names = rownames(ecodive::ex_counts))
  z2 <- draw(p, groups = 'grp', data = meta)
  expect_equal(z2$value, -z$value, tolerance = 1e-15)
  # margin = 2: coordinates in rows.
  p2 <- suppressWarnings(philr(t(ecodive::ex_counts), ecodive::ex_tree, margin = 2, pseudocount = 1))
  expect_equal(draw(p2, groups = g)$value, z$value, tolerance = 1e-14)
  expect_error(draw(p, groups = c('a', 'b', 'c', 'c')), 'exactly two groups; it has 3')
  expect_error(draw(p, groups = c('a', NA, 'b', 'b')), 'must not contain NAs')
  expect_error(draw(p, data = meta), '`data` is only used with `groups`')
  expect_error(draw(p, values = 1), 'can\'t be given with a philr')
  expect_error(draw(ecodive::ex_tree, groups = g), 'only used with a philr')


  # -----------------------------------------------------------------------
  # Drawing options.
  # -----------------------------------------------------------------------

  z <- draw(tr, type = 'cladogram', labels = FALSE, legend = FALSE)
  expect_identical(z$x, la$x)
  expect_identical(titles(t0)$sub, 'no branch lengths: tips aligned')
  expect_identical(draw(t0)$x, l0$x)
  # labels as counts; node labels by largest absolute value.
  expect_identical(tree_count_labels(NULL, 60L), Inf)
  expect_identical(tree_count_labels(NULL, 61L), 0)
  expect_identical(tree_count_labels(3, 61L), 3)
  d <- list(n_lab = 2, lay = lay, val = c(1, -5, 3, NA, NA, NA, NA, NA, NA), cat = FALSE)
  expect_identical(tree_label_tips(d), c(2L, 3L))
  d$val <- NULL
  expect_identical(tree_label_tips(d), c(1L, 2L))
  d$cat <- TRUE
  d$val <- factor(c(NA, NA, 'a', NA, 'b', NA, NA, NA, NA))
  expect_identical(tree_label_tips(d), c(3L, 5L))
  d$n_lab <- 0
  expect_identical(tree_label_tips(d), integer(0))
  z <- draw(tr, values = as.double(-4:4), labels = 2, node_labels = 2, col = c('green', 'white', 'purple'))
  expect_identical(z$value, as.double(-4:4))
  z <- draw(tr, values = rep(0, 9))
  expect_identical(z$value, rep(0, 9))
  z <- draw(tr, values = rep(NA_real_, 9))
  expect_true(all(is.na(z$value)))
  z <- draw(tr, values = c(x = 'p', z = 'q', y = 'q', d = 'q'), col = c(q = 'red', p = 'blue'))
  expect_identical(as.character(z$value), c(NA, NA, NA, 'q', NA, NA, 'p', 'q', 'q'))
  z <- draw(tr, values = c(a = TRUE, b = FALSE), col = 'red', type = 'circular')
  expect_identical(as.character(z$value), c('TRUE', rep(NA, 8)))
  expect_error(draw(tr, values = c(x = 'p', z = 'q'), col = 'red'), '`col` must have a colour per level')
  expect_error(draw(tr, values = 1:9, col = 'red'), '`col` must be two or more colours')
  expect_error(draw(tr, type = 'fan'), "'arg' should be one of")
  expect_error(draw(tr, legend = 'top'), '`legend` must be TRUE or FALSE')
  expect_error(draw(tr, labels = -1), '`labels` must be')
  expect_error(draw(tr, clade_labels = 0), '`clade_labels` must be depths')
  expect_identical(tree_clade_depths(FALSE), integer(0))
  expect_identical(tree_clade_depths(c(3, 2, 2)), 2:3)
  expect_identical(titles(tr, main = 'Mine')$main, 'Mine')

  # Errors in the tree.
  expect_error(draw(list(edge = 1)), '`tree` must be a phylo tree')
  expect_error(draw(42), '`tree` must be a phylo tree')
  bad <- tr
  bad$edge.length[2] <- -1
  expect_error(draw(bad), 'negative branch lengths')
  expect_identical(draw(bad, type = 'cladogram')$x, la$x)
  bad <- tr
  bad$edge <- bad$edge[-1, ]     # node 7 loses its parent: two roots
  bad$edge.length <- bad$edge.length[-1]
  expect_error(draw(bad), 'must have one root; it has 2')
  # A cycle (6 -> 7 -> 6) that the root (4) doesn't reach.
  cyc <- list(
    edge = matrix(c(4L, 1L,  4L, 5L,  5L, 2L,  6L, 7L,  7L, 6L,  6L, 3L), ncol = 2, byrow = TRUE),
    Nnode = 4L, tip.label = c('a', 'b', 'c'), edge.length = rep(1, 6) )
  class(cyc) <- 'phylo'
  expect_error(draw(cyc), 'not a valid rooted tree')
  one <- list(edge = matrix(c(2L, 1L), 1), Nnode = 1L, tip.label = 'a', edge.length = 1)
  class(one) <- 'phylo'
  expect_error(draw(one), 'at least two tips')


  # -----------------------------------------------------------------------
  # The circular layout.
  # -----------------------------------------------------------------------

  zc <- draw(tr, type = 'circular', values = c(a = 1, z = -2))
  expect_identical(names(zc), c('node', 'label', 'parent', 'is_tip', 'x', 'y', 'value', 'shaded', 'theta', 'r'))
  expect_identical(zc$r, lay$x / max(lay$x))
  expect_equal(zc$theta[1:5], 2 * pi * (0:4) / 5, tolerance = 1e-15)
  int <- which(!lay$is_tip)
  expect_equal(zc$theta[int], (zc$theta[lay$first[int]] + zc$theta[lay$last[int]]) / 2, tolerance = 1e-15)
  expect_equal(zc$x, zc$r * sin(zc$theta), tolerance = 1e-15)
  expect_equal(zc$y, zc$r * cos(zc$theta), tolerance = 1e-15)
  expect_identical(draw(tr2, type = 'circular')$r, (lay$x + 1.5) / max(lay$x + 1.5))

  # Arcs: points at most a degree apart, at the radius, between the angles.
  a <- tree_arcs(c(0, 1), c(pi / 2, 1.5), c(1, 0.5))
  expect_identical(sum(is.na(a$x)), 2L)
  expect_identical(a$id[!is.na(a$id)], rep(1:2, c(91L, 30L)))
  i1 <- which(a$id == 1)
  expect_equal(sqrt(a$x[i1] ^ 2 + a$y[i1] ^ 2), rep(1, 91), tolerance = 1e-15)
  expect_equal(atan2(a$x[i1], a$y[i1])[c(1, 91)], c(0, pi / 2), tolerance = 1e-15)
  expect_identical(lengths(tree_arcs(numeric(0), numeric(0), numeric(0))), c(x = 0L, y = 0L, id = 0L))
  s <- tree_sectors(c(0.5, 1), c(1, 2), c(0.2, 0.4), c(1.3, 1.1))
  expect_identical(sum(is.na(s$x)), 2L)
  rr <- sqrt(s$x ^ 2 + s$y ^ 2)
  expect_equal(range(rr[!is.na(rr)]), c(0.2, 1.3), tolerance = 1e-15)

  # Label codes, as LEfSe's uniqueid().
  cd <- tree_codes(26L + 260L + 3L)
  expect_identical(cd[c(1, 26, 27, 36, 37, 286, 287, 289)], c('a', 'z', 'a0', 'a9', 'b0', 'z9', '0', '2'))
  expect_identical(tree_codes(0L), character(0))
  expect_identical(tree_dark('#FFFFFF'), '#8C8C8C')


  # -----------------------------------------------------------------------
  # Taxonomy tables, and LEfSe's cladogram.
  # -----------------------------------------------------------------------

  tax <- data.frame(
    Phylum = c('F', 'F', 'F', 'B', 'B'),
    Class  = c('C', 'C', 'Ba', 'Bd', 'Bd'),
    Genus  = c('g1', 'g2', 'g3', 'g4', 'g5') )
  zt <- draw(tax, type = 'radial')
  expect_identical(zt$label[zt$is_tip], c('B|Bd|g4', 'B|Bd|g5', 'F|Ba|g3', 'F|C|g1', 'F|C|g2'))
  expect_identical(zt$r[!zt$is_tip], c(0, 1, 2, 1, 2, 2) / 3)
  expect_identical(draw(c('F;C;g1', 'B;Bd;g4'))$label[1:2], c('B|Bd|g4', 'F|C|g1'))
  # Categorical values with shading at depths 1 and 2.
  hv <- c('B' = 'x', 'B|Bd' = 'x', 'F|C' = 'y', 'F|C|g1' = 'y')
  zs <- draw(tax, values = hv, clade_labels = 1:2, type = 'circular')
  expect_identical(zs$label[zs$shaded], c('B', 'B|Bd', 'F|C'))
  zr <- draw(tax, values = hv, clade_labels = 1:2)
  expect_identical(zr$shaded, zs$shaded)

  # The wedges: radii and angles as LEfSe's (D = 3 ranks: w = 0.65 / 3).
  d   <- list(lay = tree_layout(taxonomy_tree(taxonomy_table(tax))$tree), cat = TRUE,
              depths = 1:2, name = NULL)
  d$val <- tree_values(factor(hv), taxonomy_tree(taxonomy_table(tax))$tree)
  st  <- list(fill = ifelse(is.na(d$val), NA, 'red'))
  cl  <- tree_clades(d, st)
  expect_identical(d$lay$label[cl$node], c('B|Bd', 'B', 'F|C'))
  expect_identical(cl$text, c('a', 'B', 'b'))
  expect_identical(cl$key, c('a: Bd', NA, 'b: C'))

  # lefse(taxonomy =) results.
  set.seed(3)
  x <- matrix(rpois(20 * 5, 40), 20, 5, dimnames = list(NULL, paste0('F', 1:5)))
  x[11:20, 1:2] <- x[11:20, 1:2] * 4
  grp <- rep(c('a', 'b'), each = 10)
  r   <- lefse(x, grp, taxonomy = tax, cpus = 1L)
  z   <- draw(r)
  expect_true('theta' %in% names(z))                    # circular by default
  tt  <- attr(r, 'tree')
  lab <- c(tt$tip.label, tt$node.label)
  expect_identical(as.character(z$value), ifelse(r$reject, r$enriched, NA)[match(lab, r$feature)])
  expect_identical(titles(r)$main, 'LEfSe cladogram')
  expect_identical(titles(r)$sub, sprintf('a vs b: %d of 10 clades reported', sum(r$reject)))
  expect_true(any(z$shaded))
  expect_true(all(r$reject[match(z$label[z$shaded], r$feature)]))
  z <- draw(r, type = 'phylogram', labels = TRUE)
  expect_false('theta' %in% names(z))
  grDevices::pdf(NULL)
  lp <- withVisible(plot(r, type = 'cladogram', legend = FALSE))
  expect_identical(withVisible(plot(r))$value, r)
  grDevices::dev.off()
  expect_false(lp$visible)
  expect_identical(nrow(lp$value), 11L)
  expect_error(draw(r, values = 1), 'can\'t be given with a lefse')
  expect_error(draw(lefse(x, grp, cpus = 1L)), 'run lefse\\(\\) with `taxonomy`')

  # Equal point sizes; nothing highlighted at the labelled depths.
  st <- tree_style(list(lay = tree_layout(tr), cat = FALSE, val = NULL, white = TRUE, size = rep(2, 9)))
  expect_identical(st$cex, rep(1.25, 9))
  zn <- draw(tax, values = c('F|C|g1' = 'y'), clade_labels = 1:2, type = 'circular')
  expect_false(any(zn$shaded))

  # A deep tree (10 ranks): wedges one rank wide (LEfSe's perc_ext of 1).
  deep <- matrix(paste0('r', rep(1:10, each = 2), c('a', 'b')), 2, 10, byrow = FALSE)
  deep[2, 1:5] <- deep[1, 1:5]
  dv <- stats::setNames(c('x', 'x'), c(paste(deep[1, 1:6], collapse = '|'), paste(deep[2, 1:6], collapse = '|')))
  zd <- draw(deep, values = dv, clade_labels = 6)
  expect_identical(sum(zd$shaded), 2L)
  zd <- draw(deep, values = dv, clade_labels = 6, type = 'circular')
  expect_identical(sum(zd$shaded), 2L)

  # Many clades: codes past z, and the legend's columns.
  big <- data.frame(P = rep(paste0('P', 1:2), each = 40), C = paste0('C', 1:80), G = paste0('G', 1:80))
  bv  <- stats::setNames(rep('x', 82), c('P1', 'P2', paste0('P', rep(1:2, each = 40), '|C', 1:80)))
  zb  <- draw(big, values = bv, clade_labels = 1:2, type = 'circular')
  expect_identical(sum(zb$shaded), 82L)
  zb  <- draw(big, values = bv, clade_labels = 1:2)
  expect_identical(sum(zb$shaded), 82L)

  # -----------------------------------------------------------------------
  # Every type: where the nodes go.
  # -----------------------------------------------------------------------

  types <- c('phylogram', 'cladogram', 'slanted', 'dendrogram', 'circular', 'radial', 'unrooted')
  zz <- lapply(stats::setNames(types, types), function (ty) draw(tr, values = c(a = 1, z = -2), type = ty))
  for (ty in types) {
    expect_false(attr(zz[[ty]], 'visible'), info = ty)
    expect_identical(zz[[ty]]$value, c(1, NA, NA, NA, NA, NA, NA, -2, NA), info = ty)
    expect_identical('theta' %in% names(zz[[ty]]), ty %in% c('circular', 'radial', 'unrooted'), info = ty)
  }
  expect_identical(zz$slanted$x, lay$x)
  expect_identical(zz$slanted$y, lay$y)
  expect_identical(zz$cladogram$x, la$x)
  expect_identical(zz$dendrogram$x, 6 - lay$y)
  expect_identical(zz$dendrogram$y, max(lay$x) - lay$x)
  expect_identical(zz$radial$r, la$x / max(la$x))
  expect_identical(zz$radial$theta, zz$circular$theta)
  # Unrooted: each branch to scale, pointing to the middle of its clade's
  # share of the circle; tips' directions evenly spaced.
  u  <- zz$unrooted
  p  <- u$parent
  ok <- !is.na(p)
  expect_equal(sqrt((u$x[ok] - u$x[p[ok]]) ^ 2 + (u$y[ok] - u$y[p[ok]]) ^ 2), lay$len[ok], tolerance = 1e-14)
  expect_equal(atan2(u$x[ok] - u$x[p[ok]], u$y[ok] - u$y[p[ok]]) %% (2 * pi), u$theta[ok], tolerance = 1e-14)
  expect_equal(u$theta[1:5], 2 * pi * (0:4 + 0.5) / 5, tolerance = 1e-15)
  expect_identical(c(u$x[[6]], u$y[[6]]), c(0, 0))
  expect_equal(max(u$r), 1)
  # Without branch lengths: aligned, or of length 1 when unrooted.
  expect_identical(titles(t0, type = 'unrooted')$sub, 'no branch lengths: all of length 1')
  expect_identical(titles(t0, type = 'cladogram')$sub, NULL)
  z0 <- draw(t0, type = 'unrooted')
  expect_equal(sqrt((z0$x[1:3] - z0$x[z0$parent[1:3]]) ^ 2 + (z0$y[1:3] - z0$y[z0$parent[1:3]]) ^ 2), rep(1, 3), tolerance = 1e-14)
  expect_identical(draw(t0, type = 'circular')$r, draw(t0, type = 'radial')$r)
  neg <- tr
  neg$edge.length[2] <- -1
  for (ty in c('dendrogram', 'slanted', 'unrooted', 'circular'))
    expect_error(draw(neg, type = ty), 'negative branch lengths', info = ty)
  expect_identical(draw(neg, type = 'radial')$r, zz$radial$r)
  # A root edge, and labels in each type.
  for (ty in types) {
    expect_identical(nrow(draw(tr2, type = ty, labels = TRUE)), 9L, info = ty)
    expect_identical(nrow(draw(tr, type = ty, values = as.double(-4:4), legend = TRUE)), 9L, info = ty)
  }

  # Window limits: room for labels and the key; one scale with asp = 1.
  grDevices::pdf(NULL)
  graphics::plot.new()
  w1 <- tree_window(c(0, 10, 0, 5), c(0, 1, 0, 0), 1, asp = FALSE)
  pin <- graphics::par('pin')
  expect_equal(diff(w1$xlim), 10 / (1 - 2 / pin[[1]]), tolerance = 1e-12)
  expect_identical(w1$ylim, c(0, 5))
  w2 <- tree_window(c(-1, 1, -1, 1), rep(0.5, 4), 1, asp = TRUE)
  expect_equal(w2$sx, w2$sy)
  expect_true(diff(w2$xlim) >= 2 + 2 * w2$sx - 1e-12 && diff(w2$ylim) >= 2 + 1 * w2$sy - 1e-12)
  grDevices::dev.off()

  # Wedges.
  wg <- tree_wedges(c(0, 1), c(0, 1), c(0, 1), c(1, 2), c(2, 1))
  expect_identical(sum(is.na(wg$x)), 2L)
  expect_identical(c(wg$x[[1]], wg$y[[1]]), c(0, 0))


  # -----------------------------------------------------------------------
  # LEfSe's overlays in every type, and on a phylogenetic tree.
  # -----------------------------------------------------------------------

  for (ty in types) {
    z <- draw(r, type = ty)
    expect_identical(z$shaded, draw(r)$shaded, info = ty)
    expect_true(any(z$shaded), info = ty)
    grDevices::pdf(NULL)
    lp <- withVisible(plot(r, type = ty))
    grDevices::dev.off()
    expect_false(lp$visible, info = ty)
    expect_identical(lp$value$shaded, z$shaded, info = ty)
  }
  for (ty in types)
    expect_identical(draw(tax, values = hv, clade_labels = 1:2, type = ty, labels = TRUE)$shaded, zs$shaded, info = ty)
  zb2 <- lapply(types, function (ty) draw(big, values = bv, clade_labels = 1:2, type = ty))
  expect_true(all(vapply(zb2, function (z) sum(z$shaded), 1L) == 82L))

  # A flat lefse() result on the tree of its features.
  et <- ecodive::ex_tree
  set.seed(6)
  xf <- matrix(rpois(30 * 6, 50), 30, 6, dimnames = list(NULL, et$tip.label))
  xf[16:30, 1:2] <- xf[16:30, 1:2] * 4
  rf <- lefse(xf, rep(c('a', 'b'), each = 15), n_boots = 5L, cpus = 1L)
  zf <- draw(et, values = rf, type = 'unrooted')
  i  <- match(et$tip.label, rf$feature)
  expect_identical(as.character(zf$value[1:6]), ifelse(rf$reject, rf$enriched, NA)[i])
  expect_true(all(is.na(zf$value[-(1:6)])))
  expect_identical(titles(et, values = rf)$main, 'LEfSe: features reported')
  expect_identical(titles(et, values = rf)$sub, sprintf('a vs b: %d of 6 features reported', sum(rf$reject)))
  expect_identical(titles(et, values = rf, main = 'Mine')$main, 'Mine')
  zf <- draw(et, values = rf[3:6, ], clade_labels = 2)
  expect_identical(sum(!is.na(zf$value)) <= 4L, TRUE)
  rr <- rf
  rr$feature <- paste0('x', seq_len(nrow(rr)))
  expect_error(draw(et, values = rr), 'None of the lefse\\(\\) result\'s features')
  # A clade result on its own tree, given as values.
  expect_identical(draw(attr(r, 'tree'), values = r)$value, draw(r)$value)
  expect_identical(titles(attr(r, 'tree'), values = r)$main, 'LEfSe: clades reported')
  expect_error(tree_values(list(1), tr), 'or a lefse\\(\\) result')


  # The random number stream is untouched, and no device is left open.
  set.seed(5)
  s0 <- get('.Random.seed', globalenv())
  draw(r)
  draw(tr, values = as.double(1:9), type = 'circular')
  expect_identical(get('.Random.seed', globalenv()), s0)

#})
