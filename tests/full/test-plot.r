#test_that("plot", {

  # The plot() methods draw on a null device. They return their argument
  # invisibly, take their labels from the result, and leave R's random
  # number generator alone.

  grDevices::pdf(NULL)

  cpus <- 1L
  dm   <- bray(iris[, 1:4], cpus = cpus)
  cnt  <- round(iris[, 1:4] * 10)
  two  <- droplevels(subset(iris, Species != 'setosa'))

  # Returns its argument invisibly.
  invisibly <- function (x, ...) {
    v <- withVisible(plot(x, ...))
    identical(v$value, x) && !v$visible
  }



  # Ordinations. ====

  ord <- pcoa(dm, cpus = cpus)
  expect_true(invisibly(ord))
  expect_true(invisibly(ord, 'Species', iris))
  expect_true(invisibly(ord, iris$Species, axes = c(1, 3)))
  expect_true(invisibly(ord, 'Sepal.Length', iris))           # a gradient
  expect_true(invisibly(ord, col = iris$Species))              # as for a matrix
  expect_true(invisibly(ord, 'Species', iris, legend = NULL, main = 'x', asp = NA))
  expect_true(invisibly(ord, 'Species', iris, col = c(setosa = 'red', versicolor = 'blue', virginica = 'green')))

  # Every method, with its overlays.
  ords <- list(
    pcoa      = pcoa(dm, correction = 'cailliez', cpus = cpus),
    mds       = mds(dm, cpus = cpus),
    nmds      = nmds(dm, cpus = cpus),
    isomap    = isomap(dm, n_neighbors = 50, cpus = cpus),
    tsne      = tsne(dm, cpus = cpus),
    umap      = umap(dm, cpus = cpus),
    dbrda     = dbrda(dm, 'Species', iris, cpus = cpus),
    capscale  = capscale(dm, data = iris, formula = ~ Species + Sepal.Width, cpus = cpus),
    rda       = rda(cnt, data = iris, formula = ~ Species + Sepal.Width, norm = 'hellinger', cpus = cpus),
    rda_u     = rda(cnt, norm = 'hellinger', cpus = cpus),
    cca       = cca(cnt, 'Species', iris, cpus = cpus),
    ca        = ca(cnt, cpus = cpus),
    pca       = pca(iris[, 1:4], scale = TRUE, cpus = cpus),
    rpca      = rpca(cnt, cpus = cpus),
    rpca_phy  = rpca_phylo(ecodive::ex_counts, ecodive::ex_tree, n_axes = 2, cpus = cpus),
    lda       = lda(iris[, 1:4], 'Species', iris),
    plsda     = plsda(cnt, 'Species', iris),
    oplsda    = oplsda(round(two[, 1:4] * 10), 'Species', two),
    procr     = procrustes(pcoa(dm, n_axes = 2, cpus = cpus), pca(iris[, 1:4], n_axes = 2, cpus = cpus)) )

  for (nm in names(ords)) {
    o <- ords[[nm]]
    expect_true(invisibly(o), info = nm)
    if (nrow(o) == nrow(iris))
      expect_true(invisibly(o, 'Species', iris), info = nm)
    expect_true(invisibly(o, loadings = Inf, biplot = FALSE, centroids = FALSE, target = FALSE), info = nm)
  }

  # One axis: a strip chart, by group, with the same colours, symbols and
  # legends as two.
  ord1 <- lda(two[, 1:4], 'Species', two)
  expect_identical(ncol(ord1), 1L)
  expect_true(invisibly(ord1))
  expect_true(invisibly(ord1, groups = NULL, legend = NULL))
  expect_silent(plot(ord1, pch = c(1, 2)))
  pc1 <- pca(iris[, 1:4], n_axes = 1, cpus = cpus)
  expect_true(invisibly(pc1))
  expect_silent(plot(pc1, iris$Sepal.Length))
  expect_silent(plot(pc1, col = iris$Species))
  expect_silent(plot(pc1, 'Species', iris, xaxt = 'n'))

  # Titles and labels, from the attributes.
  expect_identical(ord_method_name('pcoa'), 'Principal Coordinates Analysis')
  expect_identical(ord_method_name('oplsda'), 'Orthogonal Partial Least Squares Discriminant Analysis')
  expect_identical(ord_method_name('procrustes'), 'Procrustes Rotation')
  expect_identical(ord_method_name('other'), 'other')

  expect_identical(ord_axis_labels(ord)[1:2], c('PCoA1 (89.0%)', 'PCoA2 (9.3%)'))
  expect_identical(ord_axis_labels(ords$nmds), c('NMDS1', 'NMDS2'))

  expect_null(ord_subtitle(ord))
  expect_true(grepl('^Cailliez correction, constant [0-9.]+$', ord_subtitle(ords$pcoa)))
  expect_true(grepl('^Stress = [0-9.]+$', ord_subtitle(ords$nmds)))
  expect_identical(ord_subtitle(ords$isomap), '50 nearest neighbours')
  expect_true(grepl('^KL divergence = [0-9.]+, perplexity = 30$', ord_subtitle(ords$tsne)))
  expect_identical(ord_subtitle(ords$umap), '15 nearest neighbours')
  expect_identical(
    ord_subtitle(ords$dbrda),
    sprintf('R-squared = %s, adj. R-squared = %s',
            plot_num(attr(ords$dbrda, 'r_squared')), plot_num(attr(ords$dbrda, 'adj_r_squared'))) )
  expect_null(ord_subtitle(ords$rda_u))   # no constraints
  expect_true(grepl('^R2X = [0-9.]+, R2Y = [0-9.]+$', ord_subtitle(ords$oplsda)))
  expect_true(grepl('^Procrustes sum of squares = [0-9.e+-]+$', ord_subtitle(ords$procr)))

  # Groups: by column name (which titles the legend), or by vector, matched
  # by name when both are named.
  g <- ord_plot_groups(ord, 'Species', iris)
  expect_identical(g$f, iris$Species)
  expect_identical(g$title, 'Species')
  g <- ord_plot_groups(ord, as.character(iris$Species), NULL)
  expect_identical(levels(g$f), levels(iris$Species))
  expect_null(g$title)
  g <- ord_plot_groups(ords$plsda, NULL, NULL)   # the stored groups
  expect_identical(g$f, iris$Species)

  named <- ord
  rownames(named) <- paste0('s', 1:150)
  v <- setNames(as.character(iris$Species), paste0('s', 1:150))[150:1]
  expect_identical(as.character(ord_plot_groups(named, v, NULL)$f), as.character(iris$Species))

  g <- ord_plot_groups(ord, c(NA, as.character(iris$Species[-1])), NULL)
  expect_identical(nlevels(g$f), 4L)   # NA is a group of its own

  g <- ord_plot_groups(ord, 'Sepal.Length', iris)
  expect_null(g$f)
  expect_identical(g$values, iris$Sepal.Length)

  # Unused levels keep their colours, and are left out of the legend.
  f    <- factor(rep(c('a', 'c'), 75), levels = c('a', 'b', 'c'))
  look <- ord_plot_look(ord_plot_groups(ord, f, NULL), c('red', 'green', 'blue'), NULL)
  expect_identical(unique(look$col), c('red', 'blue'))
  expect_identical(look$legend, c('a', 'c'))
  expect_identical(look$legend_col, c('red', 'blue'))
  expect_identical(look$used, c(TRUE, FALSE, TRUE))

  # Colours: one per level, the user's (by name or in order) or the palette.
  g    <- ord_plot_groups(ord, 'Species', iris)
  look <- ord_plot_look(g, NULL, NULL)
  expect_identical(look$pal, plot_palette(3))
  expect_identical(look$col, plot_palette(3)[as.integer(iris$Species)])
  expect_identical(look$legend, levels(iris$Species))
  expect_identical(look$pch, 16)
  look <- ord_plot_look(g, c(virginica = 'c', setosa = 'a', versicolor = 'b'), 1)
  expect_identical(look$pal, c('a', 'b', 'c'))
  expect_identical(look$pch, 1)
  look <- ord_plot_look(g, c('x', 'y'), NULL)
  expect_identical(look$pal, c('x', 'y', 'x'))
  look <- ord_plot_look(list(f = NULL, values = NULL), NULL, NULL)
  expect_identical(look$pch, 1)

  # A gradient: low to high, with a legend of round values in the range.
  g    <- ord_plot_groups(ord, 'Sepal.Length', iris)
  look <- ord_plot_look(g, c('white', 'black'), NULL)
  expect_identical(look$col[which.min(iris$Sepal.Length)], '#FFFFFF')
  expect_identical(look$col[which.max(iris$Sepal.Length)], '#000000')
  at <- as.numeric(look$legend)
  expect_true(all(at >= min(iris$Sepal.Length) & at <= max(iris$Sepal.Length)))

  # A constant one has one value in its legend; one of NAs, none.
  look <- ord_plot_look(ord_plot_groups(ord, rep(3, 150), NULL), NULL, NULL)
  expect_identical(look$legend, '3')
  look <- ord_plot_look(ord_plot_groups(ord, rep(NA_real_, 150), NULL), NULL, NULL)
  expect_null(look$legend)
  expect_identical(look$col, rep(PLOT_MUTED, 150))
  expect_silent(plot(ord, rep(NA_real_, 150)))

  # Centroids of the plotted groups are labelled with the group.
  g    <- ord_plot_groups(ords$dbrda, 'Species', iris)
  look <- ord_plot_look(g, NULL, NULL)
  lc   <- ord_centroid_labels(rownames(attr(ords$dbrda, 'centroids')), g, look)
  expect_identical(lc$labels, c('setosa', 'versicolor', 'virginica'))
  expect_identical(lc$col, plot_palette(3))
  lc <- ord_centroid_labels(c('Speciessetosa', 'Other'), list(f = NULL), NULL)
  expect_identical(lc$labels, c('Speciessetosa', 'Other'))
  g  <- ord_plot_groups(ords$plsda, NULL, NULL)
  lc <- ord_centroid_labels(rownames(attr(ords$plsda, 'centroids')), g, ord_plot_look(g, NULL, NULL))
  expect_identical(lc$labels, levels(iris$Species))

  # Arrows: constraints of factor levels are left out with their centroids,
  # and the longest loadings are kept.
  bp <- ord_plot_biplot(attr(ords$capscale, 'biplot'), 1:2, attr(ords$capscale, 'centroids'))
  expect_identical(rownames(bp), 'Sepal.Width')
  bp <- ord_plot_biplot(attr(ords$capscale, 'biplot'), 1:2, NULL)
  expect_identical(nrow(bp), 3L)
  ld <- ord_plot_scaling(ords$pca, 1:2, NULL, 2)$cols
  len <- rowSums(attr(ords$pca, 'loadings')[, 1:2] ^ 2)
  expect_identical(rownames(ld), names(sort(len, decreasing = TRUE))[1:2])

  m <- plot_arrow_mul(cbind(c(1, -2), c(0.5, 1)), c(4, 1))
  expect_equal(m, 0.8 * min(4 / 2, 1 / 1))

  # Errors.
  expect_error(plot(ord, axes = c(1, 1)), 'two different axis numbers from 1 to 3')
  expect_error(plot(ord, axes = c(1, 4)), 'two different axis numbers from 1 to 3')
  expect_error(plot(ord, axes = 1), 'two different axis numbers')
  expect_error(plot(ord, legend = 'middle'), '`legend` must be one of')
  expect_error(plot(ord, loadings = -1), '`loadings` must be a number')
  expect_error(plot(ord, biplot = NA), '`biplot` must be TRUE or FALSE')
  expect_error(plot(ord, iris$Species[1:10]), 'has 10 values, but `x` has 150 samples')
  expect_error(plot(ord, 'Species'), 'names a column, but `data` is not given')
  expect_error(plot(ord, 'Nope', iris), 'not one')
  expect_error(plot(ord, 'Species', iris[1:10, ]), 'has 10 rows, but `x` has 150 samples')



  # Biplot scalings. ====

  # Reference coordinates, written by data-raw/expected/biplot_scaling.r:
  # vegan 2.7.8's scores() in scalings 1-3, easyCODA's unweighted PCA() and
  # compositions' princomp.acomp().
  ref <- readRDS(file.path('expected', 'biplot_scaling.rds'))

  # `a` with each column's sign matched to `b`'s.
  sign_to <- function (a, b) sweep(a, 2, sign(colSums(a * b)), '*')
  # The drawn features, in the loadings' order.
  in_order <- function (cols, nms) cols[match(nms, rownames(cols)), , drop = FALSE]
  # Axis pairs that cover all k axes.
  pairs_of <- function (k) unique(lapply(seq(1, k - 1, 2), function (i) c(min(i, k - 1), min(i, k - 1) + 1)))

  sc_fn <- ord_plot_scaling

  # Canonical names, vegan's numbers and names, and prefixes.
  expect_identical(ord_scaling_arg(NULL), NULL)
  expect_identical(ord_scaling_arg(1), 'form')
  expect_identical(ord_scaling_arg(2L), 'covariance')
  expect_identical(ord_scaling_arg(3), 'symmetric')
  expect_identical(ord_scaling_arg('sites'), 'form')
  expect_identical(ord_scaling_arg('species'), 'covariance')
  expect_identical(ord_scaling_arg('cov'), 'covariance')
  expect_identical(ord_scaling_arg('contr'), 'contribution')
  expect_identical(ord_scaling_arg('Form'), 'form')
  expect_error(ord_scaling_arg('x'), "`scaling` must be 'form', 'covariance', 'contribution' or 'symmetric'")
  expect_error(ord_scaling_arg('co'), '`scaling` must be')    # ambiguous
  expect_error(ord_scaling_arg(4), '`scaling` must be')
  expect_error(ord_scaling_arg(c(1, 2)), '`scaling` must be')
  expect_error(ord_scaling_arg(NA), '`scaling` must be')

  # Round multipliers: 1, 2 or 5 times a power of 10, rounded down.
  expect_identical(ord_round_mult(0.37), 0.2)
  expect_identical(ord_round_mult(23), 20)
  expect_identical(ord_round_mult(7.9), 5)
  expect_identical(ord_round_mult(1), 1)
  expect_identical(ord_round_mult(0.05), 0.05)
  expect_identical(ord_round_mult(Inf), 1)
  is_round <- function (m) signif(m / 10 ^ floor(log10(m)), 10) %in% c(1, 2, 5)


  # A zero-free composition: its clr PCA on all axes.
  bx  <- ref$clr$counts
  bn  <- nrow(bx)
  bp  <- ncol(bx)
  bk  <- bp - 1L
  clr <- log(bx) - rowMeans(log(bx))
  bo  <- pca(bx, norm = 'clr', n_axes = bk, cpus = cpus)
  S   <- unclass(bo)[, ]
  V   <- attr(bo, 'loadings')
  lam <- attr(bo, 'eig')
  expect_identical(attr(bo, 'norm'), 'clr')
  expect_false(attr(bo, 'scale'))
  expect_identical(attr(pca(bx, norm = 'Hellinger', scale = TRUE, cpus = cpus), 'norm'), 'hellinger')

  # Covariance column points over all axes: their lengths are the clr
  # values' standard deviations, and the links between them the standard
  # deviations of the log ratios (Aitchison & Greenacre 2002, section 3).
  cv <- sweep(V, 2, sqrt(lam), '*')
  expect_equal(sqrt(rowSums(cv ^ 2)), apply(clr, 2, stats::sd), tolerance = 1e-12)
  expect_equal(as.matrix(stats::dist(cv)), sqrt(as.matrix(vlr(bx))), tolerance = 1e-12, check.attributes = FALSE)
  lr_sd <- outer(seq_len(bp), seq_len(bp), Vectorize(function (i, j) stats::sd(log(bx[, i] / bx[, j]))))
  expect_equal(as.matrix(stats::dist(cv)), lr_sd, tolerance = 1e-12, check.attributes = FALSE)

  # On two axes, each link is its planar length, and no longer than the
  # full value ("from below").
  r <- suppressWarnings(sc_fn(bo, 1:2, 'covariance', 0, links = colnames(bx)))
  expect_identical(nrow(r$links), as.integer(choose(bp, 2)))
  expect_identical(nrow(r$cols), bp)        # the linked features, though loadings = 0
  nm   <- rownames(r$cols)
  full <- lr_sd[cbind(match(nm[r$links$from], colnames(bx)), match(nm[r$links$to], colnames(bx)))]
  expect_equal(r$links$length, sqrt(rowSums((cv[nm[r$links$from], 1:2] - cv[nm[r$links$to], 1:2]) ^ 2)), tolerance = 1e-12, check.attributes = FALSE)
  expect_true(all(r$links$length <= full + 1e-12))
  expect_true(any(r$links$length < full - 1e-3))

  # Each scaling, on every axis pair: rows x cols / mult = S V', and the
  # references.
  v1 <- ref$clr$vegan
  ec <- ref$clr$easycoda
  const <- ((bn - 1) * v1$tot_chi) ^ 0.25   # vegan's scores() constant
  expect_equal(attr(bo, 'trace'), v1$tot_chi, tolerance = 1e-12)
  expect_equal(lam, ref$clr$compositions$sdev[1:bk] ^ 2, tolerance = 1e-10)
  expect_equal(sign_to(V, ref$clr$compositions$loadings[, 1:bk]), ref$clr$compositions$loadings[, 1:bk], tolerance = 1e-10, check.attributes = FALSE)
  expect_equal(sign_to(S, ref$clr$compositions$scores[, 1:bk]), ref$clr$compositions$scores[, 1:bk], tolerance = 1e-10, check.attributes = FALSE)
  expect_equal(ec$sv[1:bk], sqrt(lam * (bn - 1) / (bn * bp)), tolerance = 1e-12)

  for (ax in pairs_of(bk)) {
    info <- paste(ax, collapse = ',')
    fm <- sc_fn(bo, ax, 'form', Inf)
    cvr <- sc_fn(bo, ax, 'covariance', Inf)
    ct <- sc_fn(bo, ax, 'contribution', Inf)

    for (r in list(fm, cvr, ct))
      expect_equal(r$rows %*% t(r$cols) / r$mult, S[, ax] %*% t(V[rownames(r$cols), ax]), tolerance = 1e-12, info = info)

    # Form: vegan's scaling 1 (times constants); easyCODA's row principal
    # coordinates (times sqrt(p)).
    expect_equal(sign_to(fm$rows, v1$sites1[, ax]), v1$sites1[, ax] * sqrt((bn - 1) * v1$tot_chi) / const, tolerance = 1e-10, check.attributes = FALSE, info = info)
    expect_equal(sign_to(in_order(fm$cols, colnames(bx)) / fm$mult, v1$species1[, ax]), v1$species1[, ax] / const, tolerance = 1e-10, check.attributes = FALSE, info = info)
    expect_equal(sign_to(fm$rows, ec$rowpcoord[, ax]), ec$rowpcoord[, ax] * sqrt(bp), tolerance = 1e-10, check.attributes = FALSE, info = info)

    # Covariance: unit-variance rows, and vegan's scaling 2 and easyCODA's
    # standard rows and principal columns (times constants).
    expect_equal(apply(cvr$rows, 2, stats::var), c(1, 1), tolerance = 1e-12, check.attributes = FALSE, info = info)
    expect_identical(cvr$mult, 1)
    expect_equal(sign_to(cvr$rows, v1$sites2[, ax]), v1$sites2[, ax] * sqrt(bn - 1) / const, tolerance = 1e-10, check.attributes = FALSE, info = info)
    expect_equal(sign_to(in_order(cvr$cols, colnames(bx)), v1$species2[, ax]), v1$species2[, ax] * sqrt(v1$tot_chi) / const, tolerance = 1e-10, check.attributes = FALSE, info = info)
    expect_equal(sign_to(cvr$rows, ec$rowcoord[, ax]), ec$rowcoord[, ax] * sqrt((bn - 1) / bn), tolerance = 1e-10, check.attributes = FALSE, info = info)
    expect_equal(sign_to(in_order(cvr$cols, colnames(bx)), ec$colpcoord[, ax]), ec$colpcoord[, ax] * sqrt(bn / (bn - 1)), tolerance = 1e-10, check.attributes = FALSE, info = info)

    # Contribution: the loadings themselves, easyCODA's contribution
    # coordinates (standard coordinates times the square root of the
    # columns' equal masses), times a round multiplier.
    expect_true(is_round(ct$mult), info = info)
    cc <- sweep(ec$colcoord[, ax], 1, sqrt(ec$colmass), '*')
    expect_equal(sign_to(in_order(ct$cols, colnames(bx)) / ct$mult, cc), cc, tolerance = 1e-10, check.attributes = FALSE, info = info)
  }

  # The default is the form biplot, without a subtitle.
  d0 <- sc_fn(bo, 1:2, NULL, 10)
  expect_identical(d0[c('rows', 'cols', 'mult')], sc_fn(bo, 1:2, 'form', 10)[c('rows', 'cols', 'mult')])
  expect_null(d0$sub)
  expect_identical(sc_fn(bo, 1:2, 1, 10)$rows, d0$rows)
  expect_identical(sc_fn(bo, 1:2, 2, 10)$rows, cvr <- sc_fn(bo, 1:2, 'covariance', 10)$rows)
  expect_identical(sc_fn(bo, 1:2, 'form', 10)$sub, 'form biplot')
  expect_identical(
    sc_fn(bo, 1:2, 'covariance', 10)$sub,
    sprintf('covariance biplot, plane explains %s%% of the variance', round(100 * sum(attr(bo, 'prop')[1:2]))) )
  ct <- sc_fn(bo, 1:2, 'contribution', 10)
  expect_identical(ct$sub, paste('contribution biplot, feature coordinates', print_sym()$times, format(ct$mult)))

  # Which features: the longest, or (contribution) those contributing most
  # to the plane, highlighted and labelled when above average on an axis.
  expect_equal(colSums(V ^ 2), rep(1, bk), tolerance = 1e-12, check.attributes = FALSE)
  r <- sc_fn(bo, 2:3, 'contribution', 3)
  contrib <- (lam[2] * V[, 2] ^ 2 + lam[3] * V[, 3] ^ 2) / (lam[2] + lam[3])
  expect_identical(rownames(r$cols), names(sort(contrib, decreasing = TRUE))[1:3])
  hi <- unname(V[rownames(r$cols), 2] ^ 2 > 1 / bp | V[rownames(r$cols), 3] ^ 2 > 1 / bp)
  expect_identical(r$label, hi)
  expect_identical(r$col, ifelse(hi, PLOT_HIGHLIGHT, PLOT_MUTED))
  r <- sc_fn(bo, 1:2, 'covariance', 2)
  expect_identical(rownames(r$cols), names(sort(rowSums(cv[, 1:2] ^ 2), decreasing = TRUE))[1:2])
  r <- sc_fn(bo, 1:2, 'form', 2)
  expect_identical(rownames(r$cols), names(sort(rowSums(V[, 1:2] ^ 2), decreasing = TRUE))[1:2])

  # Links: every pair of a vector, or the rows of a pair matrix, by name or
  # position, with their features always drawn.
  expect_identical(ord_link_pairs(c('b', 'a', 'c'), letters[1:4]), rbind(c(2L, 1L), c(2L, 3L), c(1L, 3L)))
  expect_identical(ord_link_pairs(c(4, 1), letters[1:4]), rbind(c(4L, 1L)))
  expect_identical(ord_link_pairs(rbind(c('a', 'd'), c('b', 'c')), letters[1:4]), rbind(c(1L, 4L), c(2L, 3L)))
  expect_identical(ord_link_pairs(data.frame(x = 1:2, y = 3:4), letters[1:4]), rbind(c(1L, 3L), c(2L, 4L)))
  expect_identical(ord_link_pairs(factor(c('a', 'b')), letters[1:4]), rbind(c(1L, 2L)))
  expect_error(ord_link_pairs('a', letters[1:4]), 'needs at least two features')
  expect_error(ord_link_pairs(c('a', 'a'), letters[1:4]), 'needs at least two features')
  expect_error(ord_link_pairs(c('a', 'x', 'y'), letters[1:4]), "not in the loadings: 'x', 'y'")
  expect_error(ord_link_pairs(c(1, 5), letters[1:4]), "not in the loadings: '5'")
  expect_error(ord_link_pairs(rbind(c('a', 'a')), letters[1:4]), 'pairs a feature with itself')
  expect_error(ord_link_pairs(matrix(1:6, 2), letters[1:4]), 'two-column matrix')
  expect_error(ord_link_pairs(c(TRUE, FALSE), letters[1:4]), 'must be a vector')
  expect_error(ord_link_pairs(c('a', NA), letters[1:4]), 'must be a vector')

  r <- suppressWarnings(sc_fn(bo, 1:2, 'covariance', 1, links = c('F6', 'F7')))
  expect_identical(nrow(r$cols), 3L)
  expect_identical(rownames(r$cols)[r$links$from], 'F6')
  expect_identical(rownames(r$cols)[r$links$to],   'F7')


  # rpca() and rpca_phylo(): the same identities.
  phy <- suppressWarnings(rpca_phylo(ecodive::ex_counts, ecodive::ex_tree, n_axes = 2, cpus = cpus))
  for (o in list(ords$rpca, phy)) {
    info <- attr(o, 'method')
    So   <- unclass(o)[, 1:2]
    Vo   <- attr(o, 'loadings')
    lo   <- attr(o, 'eig')[1:2]
    expect_equal(colSums(Vo ^ 2), rep(1, ncol(Vo)), tolerance = 1e-10, check.attributes = FALSE, info = info)
    for (s in c('form', 'covariance', 'contribution')) {
      r <- sc_fn(o, 1:2, s, Inf)
      expect_equal(r$rows %*% t(r$cols) / r$mult, So %*% t(Vo[rownames(r$cols), 1:2]), tolerance = 1e-10, info = info)
    }
    r <- sc_fn(o, 1:2, 'covariance', Inf)
    expect_equal(apply(r$rows, 2, stats::var), c(1, 1), tolerance = 1e-10, check.attributes = FALSE, info = info)
    expect_equal(in_order(r$cols, rownames(Vo)), sweep(Vo[, 1:2], 2, sqrt(lo), '*'), tolerance = 1e-12, check.attributes = FALSE, info = info)
    r <- sc_fn(o, 1:2, 'contribution', 2)
    contrib <- as.vector(Vo[, 1:2] ^ 2 %*% lo) / sum(lo)
    expect_identical(rownames(r$cols), rownames(Vo)[order(contrib, decreasing = TRUE)[1:2]], info = info)
    expect_true(is_round(r$mult), info = info)
  }


  # rda(), cca() and ca(): vegan's scalings 1, 2 and 3 of sites, species,
  # constraints and centroids, from the stored scaling 2.
  vfits <- list(
    rda   = function (k) suppressMessages(rda(ref$dune, data = ref$dune_env, formula = ~ Management + A1 + Condition(Moisture), norm = 'hellinger', n_axes = k, cpus = cpus)),
    rda_u = function (k) rda(ref$dune, norm = 'hellinger', n_axes = k, cpus = cpus),
    cca   = function (k) cca(ref$dune, data = ref$dune_env, formula = ~ Management + A1, n_axes = k, cpus = cpus),
    ca    = function (k) ca(ref$dune, n_axes = k, cpus = cpus) )

  for (nm in names(vfits)) {
    vr  <- ref[[nm]]
    o   <- vfits[[nm]](vr$k)
    expect_identical(ncol(o), vr$k, info = nm)
    pts <- 'sites'   # vegan names the "wa" scores so
    for (s in 1:3) {
      vs <- vr[[paste0('scaling', s)]]
      for (ax in pairs_of(vr$k)) {
        info <- sprintf('%s, scaling %d, axes %s', nm, s, paste(ax, collapse = ','))
        r    <- sc_fn(o, ax, s, Inf)
        sg   <- sign(colSums(r$rows * vs[[pts]][, ax]))
        flip <- function (m) sweep(m, 2, sg, '*')
        expect_equal(flip(r$rows), vs[[pts]][, ax], tolerance = 1e-10, check.attributes = FALSE, info = info)
        expect_equal(
          flip(in_order(r$cols, rownames(vs$species)) / r$mult), vs$species[, ax],
          tolerance = 1e-10, check.attributes = FALSE, info = info )
        expect_equal(r$col_mul, 1 / r$row_mul, info = info)
        if (!is.null(vs$biplot)) {
          bpr <- sweep(attr(o, 'biplot')[rownames(vs$biplot), ax, drop = FALSE], 2, r$row_mul, '*')
          expect_equal(flip(bpr), vs$biplot[, ax], tolerance = 1e-10, check.attributes = FALSE, info = info)
          cnr <- sweep(attr(o, 'centroids')[rownames(vs$centroids), ax, drop = FALSE], 2, r$row_mul, '*')
          expect_equal(flip(cnr), vs$centroids[, ax], tolerance = 1e-10, check.attributes = FALSE, info = info)
        }
        expect_identical(r$sub, sprintf('scaling %d', s), info = info)
        expect_identical(r$style, if (startsWith(nm, 'rda')) 'arrows' else 'points', info = info)
      }
    }
    # The default is what is stored, scaling 2, without a subtitle.
    r <- sc_fn(o, 1:2, NULL, Inf)
    expect_equal(r$rows, unclass(o)[, 1:2], check.attributes = FALSE, info = nm)
    expect_null(r$sub, info = nm)
    expect_identical(sc_fn(o, 1:2, 'sites', 5)$rows, sc_fn(o, 1:2, 1, 5)$rows, info = nm)
    expect_identical(sc_fn(o, 1:2, 'symmetric', 5)$rows, sc_fn(o, 1:2, 3, 5)$rows, info = nm)
  }


  # Drawing: each scaling and alias, with links; existing calls unchanged.
  lx <- colnames(bx)
  expect_true(invisibly(bo))
  for (s in list('form', 'covariance', 'contribution', 1, 2, 'sites', 'species'))
    expect_true(invisibly(bo, scaling = s), info = format(s))
  expect_true(invisibly(bo, scaling = 'covariance', links = lx[1:3]))
  expect_true(invisibly(bo, scaling = 'covariance', links = rbind(lx[1:2], lx[c(3, 5)]), loadings = 0))
  expect_true(invisibly(bo, 'g', data.frame(g = rep(c('a', 'b'), c(12, 13))), scaling = 'contribution', axes = c(2, 3), legend = NULL))
  expect_true(invisibly(bo, scaling = 'covariance', sub = 'mine', main = 'x'))
  for (nm in c('rpca', 'rpca_phy')) {
    expect_true(invisibly(ords[[nm]], scaling = 'covariance'), info = nm)
    expect_true(invisibly(ords[[nm]], scaling = 'contribution', loadings = 3), info = nm)
  }
  expect_true(invisibly(ords$rpca, scaling = 'covariance', links = 1:3))
  for (nm in c('rda', 'rda_u', 'cca', 'ca')) for (s in list(1, 2, 3, 'symmetric'))
    expect_true(invisibly(ords[[nm]], scaling = s), info = nm)
  expect_true(invisibly(ords$rda, 'Species', iris, scaling = 1, centroids = FALSE))
  expect_true(invisibly(pc1, scaling = 'covariance'))    # one axis: a strip chart
  expect_error(plot(pc1, scaling = 'x'), '`scaling` must be')

  # Errors and warnings.
  expect_error(plot(bo, scaling = 'x'), "`scaling` must be 'form', 'covariance'")
  expect_error(plot(bo, scaling = 3), "is for rda\\(\\), cca\\(\\) and ca\\(\\). A pca\\(\\) biplot takes")
  expect_error(plot(ords$rpca, scaling = 'symmetric'), 'A rpca\\(\\) biplot takes')
  expect_error(plot(ord, scaling = 'covariance'), 'not pcoa\\(\\)')
  expect_error(plot(ord, scaling = 1), 'not pcoa\\(\\)')
  expect_error(plot(ords$cca, scaling = 'contribution'), "An cca\\(\\) result takes vegan's scaling 1, 2 or 3")
  expect_error(plot(bo, links = lx[1:2]), "`links` needs `scaling = 'covariance'`: only there")
  expect_error(plot(bo, scaling = 'contribution', links = lx[1:2]), "`links` needs `scaling = 'covariance'`")
  expect_error(plot(ords$rda, scaling = 2, links = 1:2), 'only for the results of pca\\(\\), rpca\\(\\) and rpca_phylo\\(\\)')
  expect_error(plot(bo, scaling = 'covariance', links = lx[1]), 'needs at least two features')
  expect_error(plot(bo, scaling = 'covariance', links = c(lx[1], 'nope')), "not in the loadings: 'nope'")

  expect_warning(
    plot(pca(bx, norm = 'hellinger', cpus = cpus), scaling = 'covariance', links = lx[1:2]),
    "links of `pca\\(norm = 'hellinger'\\)` show standard deviations of differences of hellinger values, not of log ratios" )
  expect_warning(
    plot(pca(bx, norm = 'clr', scale = TRUE, cpus = cpus), scaling = 'covariance', links = lx[1:2]),
    "pca\\(norm = 'clr', scale = TRUE\\)` show standard deviations of differences of standardized clr values" )
  expect_identical(ord_links_norm_msg('clr', FALSE), NULL)
  expect_true(grepl('the untransformed values', ord_links_norm_msg('none', FALSE)))
  expect_true(grepl('may not show', ord_links_norm_msg(NULL, NULL)))
  expect_true(grepl('of relative abundances, not', ord_links_norm_msg('percent', FALSE)))
  expect_true(grepl('of rclr values, whose zeros stay 0', ord_links_norm_msg('rclr', FALSE)))
  # Without a method: no subtitle, and no scaling.
  o_nm <- ord
  attr(o_nm, 'method') <- NULL
  expect_null(ord_subtitle(o_nm))
  expect_identical(plot(o_nm), o_nm)
  expect_error(plot(o_nm, scaling = 1), 'not this one\\.')
  expect_silent(plot(bo, scaling = 'covariance', links = lx[1:3]))   # 95% on the plane
  expect_true(sum(attr(bo, 'prop')[1:2]) >= 0.5)

  # A plane with under half the variance: independent features.
  set.seed(1)
  flat <- matrix(round(exp(rnorm(40 * 10, 4))), 40, 10, dimnames = list(NULL, paste0('f', 1:10)))
  fo   <- pca(flat + 1, norm = 'clr', cpus = cpus)
  expect_true(sum(attr(fo, 'prop')[1:2]) < 0.5)
  expect_warning(
    plot(fo, scaling = 'covariance', links = c('f1', 'f2')),
    'The two axes explain [0-9]+% of the variance, so link lengths may greatly underestimate' )
  expect_silent(plot(fo, scaling = 'covariance'))   # no links, no warning


  # Permutation tests. ====

  res <- list(
    permanova = permanova(dm, 'Species', iris, permutations = 19, cpus = cpus),
    anosim    = anosim(dm, 'Species', iris, permutations = 19, cpus = cpus),
    mrpp      = mrpp(dm, 'Species', iris, permutations = 19, cpus = cpus),
    mantel    = mantel(dm, euclidean(iris[, 1:2]), permutations = 19, cpus = cpus),
    partial   = mantel_partial(dm, 'Sepal.Length', given = 'Petal.Width', data = iris, permutations = 19, cpus = cpus),
    permdisp  = suppressWarnings(permdisp(dm, 'Species', iris, permutations = 19, cpus = cpus)),
    protest   = procrustes_test(ords$procr, pca(iris[, 1:4], n_axes = 2, cpus = cpus), permutations = 19, cpus = cpus) )

  for (nm in names(res)) {
    expect_true(invisibly(res[[nm]]), info = nm)
    expect_true(invisibly(res[[nm]], type = 'null'), info = nm)
    expect_true(invisibly(res[[nm]], type = 'null', main = 'x', breaks = 5, col = 'white'), info = nm)
  }
  expect_true(invisibly(res$mrpp, 'groups', col = 'white'))
  expect_true(invisibly(res$permdisp, 'groups'))
  expect_true(invisibly(suppressWarnings(permdisp(dm, 'Species', iris, type = 'median', permutations = 19, cpus = cpus))))
  expect_true(invisibly(res$protest, 'fit', groups = 'Species', data = iris))

  expect_identical(test_subtitle(res$permanova), sprintf(
    'F = %s, p = 0.05, z = %s', plot_num(res$permanova$statistic), plot_num(res$permanova$z) ))
  expect_identical(
    test_subtitle(mrpp(dm, 'Species', iris, permutations = 0, cpus = cpus)),
    sprintf('delta = %s', plot_num(res$mrpp$statistic)) )

  expect_error(plot(res$permanova, 'groups'), '`type` must be "null"')
  expect_error(plot(res$mrpp, 'fit'), '`type` must be "groups" or "null"')
  expect_error(plot(res$protest, 'groups'), '`type` must be "fit" or "null"')
  expect_error(
    plot(permanova(dm, 'Species', iris, permutations = 0, cpus = cpus)),
    'no permutations to plot' )

  # The x axis spans the whole histogram, and the observed statistic.
  plot(res$mantel)
  usr <- graphics::par('usr')
  brk <- graphics::hist(attr(res$mantel, 'r_perm'), plot = FALSE)$breaks
  expect_true(usr[[1]] <= min(brk) && usr[[2]] >= max(brk, res$mantel$statistic))
  plot(res$mantel, breaks = 3)
  usr <- graphics::par('usr')
  brk <- graphics::hist(attr(res$mantel, 'r_perm'), breaks = 3, plot = FALSE)$breaks
  expect_true(usr[[1]] <= min(brk) && usr[[2]] >= max(brk))
  # Without permutations, MRPP and PERMDISP still have their groups.
  expect_true(invisibly(mrpp(dm, 'Species', iris, permutations = 0, cpus = cpus)))



  # envfit(). ====

  fit <- envfit(ord, iris, permutations = 19, cpus = cpus)
  expect_true(invisibly(fit))
  plot(ord, 'Species', iris)
  expect_true(invisibly(fit, add = TRUE))
  expect_true(invisibly(fit, add = TRUE, p_max = 0.01))  # nothing left
  expect_true(invisibly(fit, axes = c(1, 3)))
  plot(1:2, 1:2)   # axes that don't cross 0
  expect_true(invisibly(fit, add = TRUE))
  expect_true(invisibly(envfit(ord, iris[, 1:4], permutations = 0, cpus = cpus)))  # no factors
  expect_true(invisibly(envfit(ord, iris[, 5, drop = FALSE], permutations = 0, cpus = cpus)))  # no vectors
  expect_error(plot(fit, add = NA), '`add` must be TRUE or FALSE')
  expect_error(plot(fit, axes = c(1, 4)), 'two different axis numbers from 1 to 3')
  expect_error(plot(envfit(pcoa(dm, n_axes = 1, cpus = cpus), iris, permutations = 0, cpus = cpus)), 'only one axis')



  # simper(), dirmult_ttest(), ancom(). ====

  sp <- simper(cnt, 'Species', iris, permutations = 19, cpus = cpus)
  expect_true(invisibly(sp))
  expect_true(invisibly(sp, n_taxa = 2, pairs = 'setosa-virginica', sub = 'x'))
  expect_true(invisibly(simper(cnt, 'Species', iris, permutations = 0, cpus = cpus)))
  expect_silent(plot(sp, col = 'grey40'))
  expect_error(plot(sp, pairs = 'a-b'), '`pairs` must be among')
  expect_error(plot(sp, n_taxa = NA), '`n_taxa` must be a number')
  expect_error(plot(sp, n_taxa = 0), '`n_taxa` must be at least 1')

  # The rows go to dotchart() in the order it sorts them to, last pair
  # first, so that it moves none of them (R < 3.6.2 didn't move `pch`), each
  # pair's largest last (at the top).
  rows <- simper_plot_rows(sp$pair, unique(sp$pair), 2)
  expect_identical(sort.list(as.numeric(rows$groups), decreasing = TRUE), seq_along(rows$groups))
  expect_identical(levels(rows$groups), unique(sp$pair))
  for (p in unique(sp$pair)) {
    a <- sp$average[rows$idx[rows$groups == p]]
    expect_identical(a, sort(sp$average[sp$pair == p], decreasing = TRUE)[2:1], info = p)
  }

  dt <- dirmult_ttest(cnt, 'Species', iris, cpus = cpus)
  expect_true(invisibly(dt))
  expect_true(invisibly(dt, labels = 0, main = 'x'))
  expect_true(invisibly(dirmult_ttest(cnt, 'Species', iris, contrast = c('setosa', 'virginica'), cpus = cpus)))

  # Log fold changes are labelled from the result's `log_base`.
  expect_identical(attr(dt, 'log_base'), 2)
  expect_identical(lfc_label(dt), 'Log2 fold change')
  expect_identical(lfc_label(structure(1, log_base = exp(1))), 'Log fold change')
  expect_identical(lfc_label(structure(1, log_base = 10)), 'Log10 fold change')
  expect_identical(lfc_label(structure(1, log_base = 3)), 'Log fold change (base 3)')
  expect_identical(lfc_label(structure(1, log_base = NA_real_)), 'Log fold change')
  expect_identical(lfc_label(1), 'Log fold change')

  set.seed(1)
  x <- matrix(rpois(200, 20), 10, dimnames = list(NULL, paste0('F', 1:20)))
  x[1:5, 1:3] <- x[1:5, 1:3] * 8
  an <- ancom(x, rep(c('a', 'b'), each = 5), cpus = cpus)
  expect_true(invisibly(an))
  expect_true(invisibly(an, n_features = 5, sub = 'x'))
  expect_silent(plot(an, col = 'red'))
  expect_error(plot(an, n_features = 0), '`n_features` must be at least 1')
  an0 <- an
  attr(an0, 'cutoff') <- NA_real_   # nothing could be rejected
  an0$reject <- FALSE
  expect_true(invisibly(an0))



  # Distance matrices. ====

  # ecodive's distances have class c('ecodive_dist', 'dist'), and every
  # function for dist objects works on them.
  rho <- rho_p(ecodive::ex_counts + 1)
  for (d in list(
      dm, bray(ecodive::ex_counts), beta_div(ecodive::ex_counts, 'jaccard'),
      unweighted_unifrac(ecodive::ex_counts, tree = ecodive::ex_tree),
      weighted_unifrac(ecodive::ex_counts, tree = ecodive::ex_tree),
      vlr(ecodive::ex_counts + 1), rho, phi_s(ecodive::ex_counts + 1),
      attr(rpca(cnt, distances = TRUE, cpus = cpus), 'dm') )) {
    expect_identical(class(d), c('ecodive_dist', 'dist'))
    expect_identical(dim(as.matrix(d)), rep(attr(d, 'Size'), 2))
    expect_true(invisibly(d))
  }
  m  <- as.matrix(bray(ecodive::ex_counts))
  d0 <- stats::as.dist(m)
  expect_equal(as.vector(bray(ecodive::ex_counts)), as.vector(d0))
  expect_identical(class(stats::as.dist(bray(ecodive::ex_counts))), c('ecodive_dist', 'dist'))
  expect_true(any(grepl('Saliva', capture.output(print(bray(ecodive::ex_counts))))))

  expect_true(invisibly(dm, 'Species', iris))
  expect_true(invisibly(dm, iris$Sepal.Length, key = FALSE, main = 'x'))
  expect_true(invisibly(dm, 'Species', iris, col = grDevices::gray.colors(10)))
  expect_true(invisibly(dm, useRaster = FALSE))

  # Titles from the method, if any.
  expect_identical(dist_plot_name(dm)$title, 'Bray-Curtis Dissimilarity')
  expect_identical(dist_plot_name(rho)$title, 'Proportionality (rho_p)')
  expect_identical(dist_plot_name(rho)$unit, 'features')
  expect_identical(dist_plot_name(rho)$key, 'rho_p')
  expect_identical(dist_plot_name(stats::dist(1:3))$title, 'euclidean')   # its `method`
  expect_identical(dist_plot_name(structure(1:3, Size = 3L, class = 'dist'))$title, 'Distances')

  # The heatmap restores the margins it widened.
  mai <- graphics::par('mai')
  plot(dm, 'Species', iris)
  expect_equal(graphics::par('mai'), mai)

  expect_error(plot(dm, key = NA), '`key` must be TRUE or FALSE')
  expect_error(plot(dm, iris$Species[1:10]), 'has 10 values, but `x` has 150 samples')
  one <- structure(numeric(0), Size = 1L, class = c('ecodive_dist', 'dist'))
  expect_error(plot(one), 'at least 2 samples')



  # ancombc() and its post-hoc tests. ====

  ax <- rbind(
    c(1, 10, 16, 0, 0, 12, 0, 7), c(0, 10, 45, 2, 1, 25, 1, 9),
    c(4,  8, 22, 1, 5, 14, 1, 5), c(1, 11, 22, 1, 4, 14, 1, 3),
    c(4,  7, 36, 0, 0, 19, 0, 9), c(2, 30, 26, 0, 0, 12, 1, 0),
    c(1, 36, 10, 1, 5, 15, 2, 9), c(1, 25, 11, 2, 2,  8, 0, 5),
    c(1, 36, 23, 0, 2, 11, 1, 2), c(3, 60, 33, 3, 4, 14, 1, 6),
    c(3, 57, 30, 3, 1,  3, 0, 4), c(0, 65, 23, 0, 2,  2, 0, 8),
    c(2, 46, 19, 0, 1,  2, 0, 1), c(0, 41, 26, 0, 2,  0, 0, 3),
    c(3, 46, 20, 0, 0,  3, 0, 0) )
  dimnames(ax) <- list(paste0('S', 1:15), paste0('F', 1:8))
  am <- data.frame(
    status = rep(c('mild', 'moderate', 'severe'), each = 5),
    age    = c(25, 48, 23, 35, 52, 51, 18, 29, 40, 29, 44, 39, 26, 37, 46),
    row.names = rownames(ax) )
  fit  <- ancombc2(ax, ~ status + age, am, groups = 'status', cpus = cpus)
  fit1 <- ancombc(ax + 1, ~ status + age, am, cpus = cpus)

  # Volcano plots, of the first covariate after the intercept by default.
  expect_true(invisibly(fit))
  expect_true(invisibly(fit1, 'age', labels = 0, main = 'x'))
  expect_true(invisibly(fit, '(Intercept)'))
  expect_identical(ancombc_plot_name(fit), 'ANCOM-BC2')
  expect_identical(ancombc_plot_name(fit1), 'ANCOM-BC')
  expect_identical(ancombc_plot_groups(fit), 'status')
  expect_identical(ancombc_plot_groups(fit1), 'the groups')
  expect_identical(attr(fit, 'log_base'), exp(1))
  expect_identical(attr(fit1, 'log_base'), exp(1))
  expect_identical(lfc_label(fit), 'Log fold change')
  expect_error(plot(fit, 'nope'), '`covariate` must be one of')
  expect_error(plot(fit, c('age', 'statussevere')), '`covariate` must be one of')
  expect_true(invisibly(ancombc(ax + 1, ~ 1, am, cpus = cpus)))   # the intercept alone

  # Heatmaps of the comparisons; dot charts of the global and trend tests.
  ap <- ancombc_pairwise(fit, cpus = cpus)
  ad <- ancombc_dunnett(fit, n_bootstraps = 20L, cpus = cpus)
  ag <- ancombc_global(fit, cpus = cpus)
  at <- ancombc_trend(fit, n_bootstraps = 20L, cpus = cpus)
  expect_identical(attr(ap, 'log_base'), exp(1))
  expect_identical(attr(ad, 'log_base'), exp(1))
  expect_null(attr(ag, 'log_base'))   # no log fold changes
  expect_null(attr(at, 'log_base'))
  for (r in list(ap, ad, ag, at)) {
    expect_true(invisibly(r), info = class(r)[[1]])
    expect_true(invisibly(r, n_features = 3, main = 'x', sub = 'y'), info = class(r)[[1]])
    expect_error(plot(r, n_features = 0), '`n_features` must be at least 1', info = class(r)[[1]])
  }
  expect_true(invisibly(ap, digits = 0, col = grDevices::gray.colors(5)))
  expect_error(plot(ap, digits = -1), '`digits` must be a number')
  expect_true(invisibly(ancombc_pairwise(fit1, groups = 'status', cpus = cpus)))   # no sensitivity analysis

  # The heatmap restores the margins it widened.
  mai <- graphics::par('mai')
  plot(ap)
  expect_equal(graphics::par('mai'), mai)

  # Features with no estimate, and a feature that's all NA, are drawn blank.
  ap_na <- ap
  ap_na$log_fc[ap_na$feature == 'F1'] <- NaN
  ap_na$p_adjusted[ap_na$feature == 'F1'] <- NA
  expect_silent(plot(ap_na))
  ap_na$log_fc <- NaN
  expect_silent(plot(ap_na))



  # bioenv(), forward_select(), varpart(). ====

  be <- bioenv(dm, iris[, 1:4], cpus = cpus)
  expect_true(invisibly(be))
  expect_true(invisibly(be, xaxt = 'n'))
  expect_true(invisibly(bioenv(dm, iris[, 1:4], given = 'Sepal.Width', cpus = cpus)))

  fs <- forward_select(
    iris[, 3:4], ~ Species + Sepal.Length + Sepal.Width, iris,
    norm = 'hellinger', permutations = 19, cpus = cpus )
  expect_true(invisibly(fs))
  expect_identical(forward_select_how(fs), 'RDA (hellinger)')
  fs0 <- fs[0, ]
  attributes(fs0)[c('global', 'next_best', 'stop', 'method', 'norm')] <- attributes(fs)[c('global', 'next_best', 'stop', 'method', 'norm')]
  expect_true(invisibly(fs0))   # nothing selected
  fs1 <- forward_select(iris[, 3:4], ~ Species, iris, permutations = 19, cpus = cpus)
  expect_null(attr(fs1, 'next_best'))
  expect_true(invisibly(fs1))   # no candidate left over
  expect_identical(forward_select_how(fs1), 'RDA')

  sets <- list(
    a = ~ Species, b = ~ Sepal.Length, c = ~ Sepal.Width, d = ~ Petal.Width )
  for (k in 2:4) {
    vp <- do.call(varpart, c(list(iris[, 3:4]), sets[seq_len(k)], list(data = iris, norm = 'hellinger', cpus = cpus)))
    expect_true(invisibly(vp), info = k)
  }
  expect_true(invisibly(vp, digits = 3, col = 'grey', main = 'x'))
  expect_error(plot(vp, digits = -1), '`digits` must be a number')
  # Untransformed RDA, db-RDA and CCA.
  expect_true(invisibly(varpart(iris[, 3:4], ~ Species, ~ Sepal.Length, data = iris, cpus = cpus)))
  expect_true(invisibly(varpart(dm, ~ Species, ~ Sepal.Length, data = iris, cpus = cpus)))
  expect_true(invisibly(varpart(cnt, ~ Species, ~ Sepal.Length, data = iris, chisquare = TRUE, cpus = cpus)))

  # Each fraction's label sits in its sets' shapes, and no others.
  inside <- function (e, p) {
    r  <- e[['angle']] * pi / 180
    dx <- p[[1]] - e[['x']]
    dy <- p[[2]] - e[['y']]
    u  <-  dx * cos(r) + dy * sin(r)
    v  <- -dx * sin(r) + dy * cos(r)
    (u / e[['a']]) ^ 2 + (v / e[['b']]) ^ 2 < 1
  }
  for (k in 2:5) {
    lay <- venn_layout(k)
    reg <- if (k < 5) varpart_regions(k) else
      unlist(lapply(1:5, function (m) utils::combn(5, m, simplify = FALSE)), recursive = FALSE)
    expect_identical(sort(names(lay$labels)), sort(vapply(reg, paste, '', collapse = ',')), info = k)
    for (r in reg) {
      p   <- lay$labels[[paste(r, collapse = ',')]]
      hit <- vapply(seq_len(k), function (i) inside(lay$shapes[i, ], p), TRUE)
      expect_identical(which(hit), as.integer(r), info = paste(k, paste(r, collapse = ',')))
    }
    # The names lie outside every shape.
    for (i in seq_len(k)) {
      hit <- vapply(seq_len(k), function (j) inside(lay$shapes[j, ], lay$names[i, ]), TRUE)
      expect_false(any(hit), info = paste(k, i))
    }
  }
  expect_null(venn_layout(6))



  # Helpers. ====

  expect_identical(plot_num(30), '30')
  expect_identical(plot_num(0.0378123), '0.0378')
  expect_identical(plot_num(NA), 'NA')
  expect_identical(plot_p(0.001), '0.001')
  expect_identical(plot_cap('spearman'), 'Spearman')
  expect_identical(plot_count(TRUE, 'n'), Inf)
  expect_identical(plot_count(FALSE, 'n'), 0)
  expect_identical(plot_count(2.7, 'n'), 2)
  expect_null(plot_legend_pos(NULL))
  expect_null(plot_legend_pos(FALSE))
  expect_identical(plot_legend_pos('topleft'), 'topleft')

  # Defaults give way to the user's arguments.
  f <- function (...) list(...)
  expect_identical(plot_do(f, list(main = 'u'), list(main = 'd', xlab = 'x')), list(main = 'u', xlab = 'x'))
  expect_identical(plot_do(f, list(main = NULL), list(main = 'd')), list(main = NULL))
  expect_identical(plot_arg(list(sub = 's'), 'sub', 'd'), 's')
  expect_identical(plot_arg(list(), 'sub', 'd'), 'd')
  expect_true(plot_x_axis(list()))
  expect_false(plot_x_axis(list(axes = FALSE)))
  expect_false(plot_x_axis(list(xaxt = 'n')))
  expect_identical(plot_dot_args(list(col = 'r', sub = 's', cex = 1)), list(cex = 1, color = 'r'))
  expect_identical(plot_dot_args(list(col = 'r', color = 'b')), list(color = 'b'))

  grDevices::dev.off()

  # A title too wide for the plot is wrapped.
  grDevices::pdf(NULL, width = 3, height = 3)
  plot.new()
  long <- 'Permutational multivariate analysis of variance (PERMANOVA)'
  expect_true(grepl('\n', plot_fit_title(long), fixed = TRUE))
  expect_identical(gsub('\n', ' ', plot_fit_title(long), fixed = TRUE), long)
  expect_identical(plot_fit_title('PCoA'), 'PCoA')
  expect_identical(plot_fit_title(NULL), NULL)
  grDevices::dev.off()

  grDevices::pdf(NULL, width = 12, height = 7)
  plot.new()
  expect_identical(plot_fit_title(long), long)
  grDevices::dev.off()



  # Edge cases. ====

  grDevices::pdf(NULL)

  # Alpha diversity tests: no variable to plot by; many pairs, of which only
  # the significant ones get brackets; a constant metric; one group against
  # the rest; an F-test of the whole model.
  set.seed(1)
  am <- data.frame(g = rep(letters[1:6], each = 4), age = 1:24)
  ax <- cbind(shannon = stats::rnorm(24) + rep(1:6, each = 4) * 3, observed = rep(5, 24))
  expect_error(plot(alpha_lm(ax, ~ 1, am, cpus = cpus)), 'no variable to plot the values by')
  ak <- alpha_kruskal(ax, 'g', am, pairwise = TRUE, cpus = cpus)
  expect_true(invisibly(ak))
  expect_true(invisibly(ak, metric = 'observed'))
  expect_true(invisibly(alpha_wilcoxon(ax, 'g', am, contrast = c('a', NA), cpus = cpus)))
  al <- alpha_lm(ax, ~ age, am, by = 'overall', cpus = cpus)
  expect_true(invisibly(al))
  expect_identical(alpha_plot_sub(al, 'alpha_lm', 'shannon'), 'F = 411, p < 0.001')
  expect_null(alpha_plot_sub(al, 'alpha_lm', 'nope'))
  expect_identical(alpha_fmt_p(NA), 'p = NA')
  # Pairs without Dunn's z; no pairs, with a group of one sample; Pearson's
  # r; a numeric variable given as an unnamed vector.
  expect_true(invisibly(alpha_kruskal(ax, 'g', am, pairwise = TRUE, posthoc = 'kruskal', cpus = cpus)))
  am1 <- am
  am1$g[[1]] <- 'z'
  expect_true(invisibly(alpha_kruskal(ax, 'g', am1, cpus = cpus)))
  ac <- alpha_cor(ax, 'age', am, method = 'pearson', cpus = cpus)
  expect_true(startsWith(alpha_plot_sub(ac, 'alpha_cor', 'shannon'), 'r = '))
  expect_true(invisibly(ac))
  expect_true(invisibly(alpha_cor(ax, am$age, cpus = cpus)))

  # Ordinations: argument checks; no axes; unnamed axes and loadings; a
  # gradient too narrow for round legend values; Isomap's radius.
  expect_error(plot(ord, type = 'rank', axes = 'a'), '`axes` must be an axis number')
  ord0 <- matrix(numeric(0), 150, 0)
  attributes(ord0) <- c(list(dim = c(150L, 0L)), attributes(ord)[setdiff(names(attributes(ord)), c('dim', 'dimnames'))])
  expect_error(plot(ord0), '`x` has no axes to plot')
  expect_error(plot(ord, 'Species', data = list(Species = iris$Species)), '`data` must be a data.frame')
  expect_identical(ord_method_name('my_method'), 'my_method')
  expect_null(ord_method_name(NULL))
  expect_identical(ord_axis_labels(matrix(0, 2, 2)), c('Axis 1', 'Axis 2'))
  look <- ord_plot_look(list(f = NULL, values = c(1, 1 + 1e-15)), NULL, NULL)
  expect_identical(length(look$legend), 2L)
  iso <- isomap(dm, radius = 0.5, cpus = cpus)
  expect_identical(ord_subtitle(iso), 'Neighbours within a radius of 0.5')
  pcn <- pca(iris[, 1:4], cpus = cpus)
  dimnames(attr(pcn, 'loadings')) <- NULL
  expect_true(invisibly(pcn))
  colnames(pcn) <- NULL
  expect_identical(rank_source(pcn, axes = 2)$what, 'Axis 2')
  expect_identical(rank_source(pcn)$feature, 1:4)
  expect_true(invisibly(pcn, type = 'rank'))
  zero <- matrix(0, 3, 2)
  expect_null(ord_plot_rays(zero, 'red', rep(TRUE, 3)))

  # The shared helpers.
  expect_identical(plot_p(NA), 'NA')
  expect_identical(plot_p(numeric(0)), 'NA')
  expect_identical(plot_arrow_mul(zero, c(1, 1)), 1)
  expect_null(plot_arrows(zero, 'red'))
  expect_null(plot_label(numeric(0), numeric(0), character(0), 'red'))
  expect_identical(plot_pct(NA), '')
  expect_error(plot(envfit(ord, iris, permutations = 0, cpus = cpus), p_max = 'a'), '`p_max` must be a number')
  fs_db <- structure(list(), method = 'dbrda')
  expect_identical(forward_select_how(fs_db), 'db-RDA')

  # Differential abundance labels without a norm or log base.
  expect_identical(da_norm_units(structure(list(), norm = 1)), 'none')
  expect_identical(da_effect_label(structure(list(), norm = NULL), 'Difference'), 'Difference')
  expect_identical(
    da_rank_contrast(structure(list(), contrast = c('a', NA), n = c(3L, 4L))),
    'a (n = 3) vs all others (n = 4)' )
  expect_null(da_rank_contrast(structure(list(), contrast = 'a')))

  # Distance matrices: all zero; reordered with numeric groups.
  expect_true(invisibly(bray(matrix(1, 3, 2), cpus = cpus)))
  expect_true(invisibly(bray(matrix(0, 3, 2), cpus = cpus)))   # all NaN
  g <- dist_plot_groups(structure(1, order = c(3L, 1L, 2L)), 3L, NULL, c(10, 20, 30), NULL)
  expect_identical(g$values, c(30, 10, 20))

  # varpart(): a fraction that is NA; not 2 to 4 sets.
  vp_na <- vp
  vp_na[nrow(vp_na), 'adj_r_squared'] <- NA
  expect_true(invisibly(vp_na))
  vp_1 <- vp
  attr(vp_1, 'set_labels') <- attr(vp, 'set_labels')[1]
  expect_error(plot(vp_1), '`x` must partition 2, 3 or 4 sets')

  # log_ratio() with no samples.
  lr  <- log_ratio(iris[, 1:4], 'Petal.Width', 'Sepal.Length')
  lr0 <- structure(numeric(0), class = class(lr))
  expect_error(plot(lr0), '`x` has no samples to plot')

  # Networks: sized by degree when hubs aren't known; the layout checked.
  set.seed(1)
  nb  <- matrix(stats::rnorm(40 * 8), 40, 8)
  nb[, 2:4] <- nb[, 2:4] + nb[, 1]
  nc  <- matrix(stats::rpois(320, exp(nb + 3)), 40, 8, dimnames = list(NULL, paste0('F', 1:8)))
  net <- assoc_network(suppressWarnings(sparcc(nc, n_draws = 5, seed = 1, cpus = cpus)))
  attr(net, 'hubs') <- NA
  expect_true(invisibly(net))
  expect_error(plot(net, isolated = NA), '`isolated` must be TRUE or FALSE')
  expect_error(plot(net, layout = matrix(1:4, 2)), '`layout` must be a numeric matrix')

  # Networks of one edge, and one differential association.
  m1 <- diag(4)
  dimnames(m1) <- list(paste0('F', 1:4), paste0('F', 1:4))
  m1[1, 2] <- m1[2, 1] <- 0.9
  m2 <- m1
  m2[1, 2] <- m2[2, 1] <- 0.1
  n1 <- assoc_network(m1, threshold = 0.5, cpus = cpus)
  expect_identical(nrow(n1$edges), 1L)
  expect_true(invisibly(n1))
  m3 <- m1
  m3[3, 4] <- m3[4, 3] <- 0.8
  n3 <- assoc_network(m3, threshold = 0.5, cpus = cpus)
  expect_identical(nrow(n3$edges), 2L)
  expect_true(invisibly(assoc_network_compare(n1, n3, permutations = 0, cpus = cpus)))
  dd <- assoc_network_diff(m1, m2, n_samples = c(30, 30))
  expect_identical(sum(dd$reject), 1L)
  expect_true(invisibly(dd))
  dd <- assoc_network_diff(m2, m3, n_samples = c(30, 30))
  expect_identical(sum(dd$reject), 2L)
  expect_true(invisibly(dd))

  # A rank plot with nothing finite.
  attr(pcn, 'loadings')[] <- NaN
  expect_error(plot(pcn, type = 'rank'), 'No feature has a finite effect')

  grDevices::dev.off()



  # R's random number generator is untouched. ====

  grDevices::pdf(NULL)
  set.seed(42)
  seed <- .Random.seed
  plot(ord, 'Species', iris)
  plot(bo, scaling = 'covariance', links = lx[1:3])
  plot(bo, scaling = 'contribution')
  plot(ords$rda, scaling = 1)
  plot(ords$lda)
  plot(ord1)
  plot(res$permanova)
  plot(sp)
  plot(vp)
  expect_identical(.Random.seed, seed)
  grDevices::dev.off()

#})
