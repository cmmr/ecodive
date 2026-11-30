#test_that("pacmap", {

  # Reference results from PaCMAP 0.9.1, from data-raw/expected/pacmap.r
  # and pacmap.py.
  ref <- readRDS('expected/pacmap.rds')


  #--------------------------------------------------
  # Pair counts: PaCMAP.decide_num_pairs() on a grid,
  # then ecodive's cap of mid-near pairs at n - 6.
  #--------------------------------------------------
  cg <- ref$counts
  for (r in seq_len(nrow(cg))) {
    row <- cg[r, ]
    run <- function () pacmap_counts(row$n, as.integer(row$n_neighbors), row$mn_ratio, row$fp_ratio)
    if (row$error) {
      expect_error(run(), 'Too few samples')
    }
    else {
      expect_identical(run(), as.integer(c(row$nb, max(min(row$mn, row$n - 6), 0), row$fp)))
    }
  }
  expect_error(pacmap_counts(3, 10L, 0.5, 2), 'no neighbour pairs')


  #--------------------------------------------------
  # Pairs, given PaCMAP's random draws, and the layout
  # of PaCMAP's own code (in double precision) from
  # those pairs and 0.01 times the PCoA start.
  #--------------------------------------------------
  for (nm in names(ref$exact)) {

    e  <- ref$exact[[nm]]
    n  <- attr(e$dm, 'Size')
    dv <- as.vector(e$dm)

    expect_equal(pcoa_start(dv, n, ncol(e$P), 1L), e$P, tolerance = 1e-10)

    for (cpus in c(1L, 3L)) {
      pr <- pacmap_pairs(dv, n, e$counts, 0L, list(mn = e$draws_mn, fp = e$draws_fp), cpus)
      expect_identical(pr$nb, as.integer(t(e$nb)))
      expect_identical(pr$mn, as.integer(t(e$mn)))
      expect_identical(pr$fp, as.integer(t(e$fp)))
    }

    for (s in seq_along(e$snapshots)) {
      it <- e$snapshots[[s]]
      y1 <- .Call(C_pacmap_layout, pr, 0.01 * e$P, c(e$phases, it), e$lr, 1L)
      y4 <- .Call(C_pacmap_layout, pr, 0.01 * e$P, c(e$phases, it), e$lr, 4L)
      expect_identical(y1, y4)
      expect_equal(y1, e$Y[, , s], tolerance = 1e-10)
    }

    # PaCMAP's own (single precision) result.
    expect_equal(y1, e$Y_f32, tolerance = 1e-4)
  }

  # Too few draws for the hook.
  e <- ref$exact$small9
  expect_error(
    pacmap_pairs(as.vector(e$dm), 9L, e$counts, 0L, list(mn = e$draws_mn[, 1:3], fp = e$draws_fp[, 1:3]), 1L),
    'Not enough draws' )


  #--------------------------------------------------
  # Quality, against PaCMAP end to end: neighbours
  # kept, trustworthiness and random triplet accuracy
  # (Wang et al. 2021), on the swiss roll and the
  # Hellinger-transformed GEMS-like counts.
  #--------------------------------------------------

  # Fraction of each sample's m nearest neighbours in D kept among its m
  # nearest in the embedding Y.
  knn_kept <- function (D, Y, m = 10) {
    E <- as.matrix(dist(Y))
    mean(vapply(seq_len(nrow(D)), function (i)
      length(intersect(order(D[i, ])[2:(m + 1)], order(E[i, ])[2:(m + 1)])) / m, 0 ))
  }

  # Trustworthiness (Venna & Kaski 2001) of the embedding's m nearest
  # neighbours.
  trustworthiness <- function (D, Y, m = 10) {
    E <- as.matrix(dist(Y))
    n <- nrow(D)
    s <- sum(vapply(seq_len(n), function (i) {
      rk <- integer(n)
      rk[order(D[i, ])] <- 0:(n - 1)
      sum(pmax(rk[order(E[i, ])[2:(m + 1)]] - m, 0))
    }, 0))
    1 - 2 * s / (n * m * (2 * n - 3 * m - 1))
  }

  # Random triplet accuracy: how often the embedding orders d(i, j) and
  # d(i, k) as D does, over a fixed set of 5000 triplets.
  triplet_accuracy <- function (D, Y) {
    E <- as.matrix(dist(Y))
    t <- 1:5000
    n <- nrow(D)
    i <- t %% n + 1; j <- (t * 37 + 11) %% n + 1; k <- (t * 101 + 29) %% n + 1
    ok <- i != j & i != k & j != k
    i <- i[ok]; j <- j[ok]; k <- k[ok]
    mean((D[cbind(i, j)] < D[cbind(i, k)]) == (E[cbind(i, j)] < E[cbind(i, k)]))
  }

  quality <- function (D, Y)
    c(knn = knn_kept(D, Y), trust = trustworthiness(D, Y), triplet = triplet_accuracy(D, Y))

  X <- list(
    swiss = ref$data$swiss,
    gems  = sqrt(ref$data$gems / rowSums(ref$data$gems)) )

  for (nm in names(X)) {
    dm <- dist(X[[nm]])
    D  <- as.matrix(dm)
    qp <- apply(ref$quality[[nm]], 3, function (Y) quality(D, Y))
    qe <- vapply(0:2, function (s) quality(D, pacmap(dm, seed = s)), numeric(3))
    # Each run is as good as PaCMAP's worst, give or take its spread.
    expect_true(all(qe['knn', ]     > min(qp['knn', ])     - 0.03))
    expect_true(all(qe['trust', ]   > min(qp['trust', ])   - 0.01))
    expect_true(all(qe['triplet', ] > min(qp['triplet', ]) - 0.06))
    # And on average about as good.
    expect_true(all(abs(rowMeans(qe) - rowMeans(qp)) < c(0.03, 0.01, 0.04)))
  }


  #--------------------------------------------------
  # Defaults.
  #--------------------------------------------------
  dm <- bray(iris[, 1:4])
  p  <- pacmap(dm)

  expect_identical(dim(p), c(150L, 2L))
  expect_identical(colnames(p), c('PaCMAP1', 'PaCMAP2'))
  expect_identical(
    names(attributes(no_display(p))),
    c('dim', 'dimnames', 'method', 'eig', 'prop', 'init', 'n_iters', 'n_neighbors',
      'n_mid_near', 'n_further', 'mn_ratio', 'fp_ratio', 'class') )
  expect_identical(attr(p, 'method'), 'pacmap')
  expect_identical(attr(p, 'eig'),  c(NA_real_, NA_real_))
  expect_identical(attr(p, 'prop'), c(NA_real_, NA_real_))
  expect_identical(attr(p, 'init'), 'pcoa')
  expect_identical(attr(p, 'n_iters'), 450L)
  expect_identical(c(attr(p, 'n_neighbors'), attr(p, 'n_mid_near'), attr(p, 'n_further')), c(10L, 5L, 20L))
  expect_equal(unname(colMeans(p)), c(0, 0))
  expect_identical(
    attr(p, 'display')$title,
    'Pairwise Controlled Manifold Approximation of Bray-Curtis Dissimilarity' )
  expect_identical(dist_ord(dm, 'pacmap'), p)
  expect_identical(dist_ord(dm, 'PaCMAP', seed = 1), pacmap(dm, seed = 1))

  # The plot: its title and subtitle.
  grDevices::pdf(NULL)
  expect_silent(plot(p, 'Species', iris))
  grDevices::dev.off()
  expect_identical(display_title(p), attr(p, 'display')$title)
  expect_identical(ord_subtitle(p), '10 nearest neighbours, 5 mid-near and 20 further pairs')

  # Clusters: setosa apart from the rest.
  cl <- stats::cutree(stats::hclust(dist(p), 'single'), 2)
  expect_identical(as.vector(table(cl[iris$Species == 'setosa'])), 50L)
  expect_true(all(cl[iris$Species == 'setosa'] != cl[iris$Species != 'setosa'][[1]]))

  # Deterministic, for any number of cpus, and R's RNG untouched.
  set.seed(1)
  rs <- .Random.seed
  expect_identical(pacmap(dm, cpus = 1), p)
  expect_identical(pacmap(dm, cpus = 2), p)
  expect_identical(pacmap(dm, cpus = 4), p)
  expect_identical(.Random.seed, rs)
  rm(rs)
  expect_false(identical(pacmap(dm, seed = 1), p))

  # Enough samples for several threads.
  big <- dist(ref$data$swiss)
  b1  <- pacmap(big, n_iters = 60, cpus = 1)
  expect_identical(pacmap(big, n_iters = 60, cpus = 2), b1)
  expect_identical(pacmap(big, n_iters = 60, cpus = 4), b1)
  expect_identical(pacmap(big, n_iters = 60, init = 'random', cpus = 1),
                   pacmap(big, n_iters = 60, init = 'random', cpus = 4))

  # Pairs from PCG: valid, distinct, and the same for any cpus.
  pr <- pacmap_pairs(as.vector(big), 600L, c(10L, 5L, 20L), 0L, NULL, 1L)
  expect_identical(pacmap_pairs(as.vector(big), 600L, c(10L, 5L, 20L), 0L, NULL, 4L), pr)
  nb <- matrix(pr$nb, 600, byrow = TRUE)
  mn <- matrix(pr$mn, 600, byrow = TRUE)
  fp <- matrix(pr$fp, 600, byrow = TRUE)
  D  <- as.matrix(big)
  kn <- t(apply(D, 1, function (r) order(r)[2:61] - 1L))
  expect_true(all(vapply(1:600, function (i) all(nb[i, ] %in% kn[i, ]), TRUE)))
  expect_true(all(apply(mn, 1, anyDuplicated) == 0))
  expect_true(all(apply(fp, 1, anyDuplicated) == 0))
  expect_true(all(mn != 0:599) && all(fp != 0:599))
  expect_true(all(vapply(1:600, function (i) !any(fp[i, ] %in% nb[i, ]), TRUE)))
  # Mid-near pairs are closer than random ones.
  expect_true(mean(D[cbind(1:600, mn[, 1] + 1L)]) < mean(D[cbind(1:600, fp[, 1] + 1L)]))


  #--------------------------------------------------
  # Options.
  #--------------------------------------------------

  # Three axes; other pair settings; three phases.
  p3 <- pacmap(dm, n_axes = 3, n_neighbors = 5, mn_ratio = 1, fp_ratio = 3,
               n_iters = c(50, 30, 20), learning_rate = 0.5)
  expect_identical(dim(p3), c(150L, 3L))
  expect_identical(colnames(p3), paste0('PaCMAP', 1:3))
  expect_identical(attr(p3, 'n_iters'), 100L)
  expect_identical(c(attr(p3, 'n_neighbors'), attr(p3, 'n_mid_near'), attr(p3, 'n_further')), c(5L, 5L, 15L))
  expect_identical(attr(p3, 'mn_ratio'), 1)
  expect_identical(attr(p3, 'fp_ratio'), 3)

  # n_iters as a total: phases of 100, 100 and the rest, cut short.
  expect_identical(pacmap_phases(450), c(100L, 100L, 250L, 450L))
  expect_identical(pacmap_phases(150), c(100L, 100L, 0L, 150L))
  expect_identical(pacmap_phases(c(10, 0, 5)), c(10L, 0L, 5L, 15L))
  expect_identical(pacmap(dm, n_iters = c(100, 100, 250)), p)
  p0 <- pacmap(dm, n_iters = 0)
  expect_identical(attr(p0, 'n_iters'), 0L)
  P  <- pcoa_start(as.vector(dm), 150L, 2L, 1L)
  expect_equal(unclass(p0), ord_flip(scale(0.01 * P, scale = FALSE)), check.attributes = FALSE)

  # No mid-near pairs.
  pm0 <- pacmap(dm, mn_ratio = 0, n_iters = 50)
  expect_identical(attr(pm0, 'n_mid_near'), 0L)
  expect_true(all(is.finite(pm0)))

  # Random start: PCG normals times 1e-4.
  pr0 <- pacmap(dm, init = 'random', n_iters = 0, seed = 3)
  expect_identical(attr(pr0, 'init'), 'random')
  x0  <- matrix(1e-4 * .Call(C_rng_dist, 300L, 2L, 0, 3L, 0), 150, 2)
  expect_equal(unclass(pr0), ord_flip(scale(x0, scale = FALSE)), check.attributes = FALSE)
  expect_false(identical(pacmap(dm, init = 'random'), p))

  # A given start, used as is.
  m  <- 0.01 * P
  pmx <- pacmap(dm, init = m)
  expect_identical(attr(pmx, 'init'), 'matrix')
  expect_identical(unclass(no_display(pmx))[, ], unclass(no_display(p))[, ])
  expect_identical(pacmap(dm, init = as.data.frame(m)), pmx)
  expect_error(pacmap(dm, init = matrix(0, 150, 2)), 'all the same')

  # The documented PCA start: for Euclidean distances, the PCoA start up to
  # signs, so the same layout.
  x  <- iris[, 1:4]
  pe <- pacmap(euclidean(x), init = 0.01 * pca(x, n_axes = 2))
  expect_identical(attr(pe, 'init'), 'matrix')
  expect_equal(unclass(pe), unclass(pacmap(euclidean(x))), check.attributes = FALSE, tolerance = 1e-8)
  expect_error(pacmap(dm, init = matrix(0, 3, 2)), '150 rows and 2 columns')

  # PCoA with too few positive axes falls back to the random start.
  d4 <- dist(c(0, 1, 2, 3, 4, 5, 6, 7))
  q  <- pacmap(d4, n_axes = 2, n_iters = 20)
  expect_identical(attr(q, 'init'), 'random')

  # Matrix input; labels kept.
  dmm <- as.matrix(dm)
  dimnames(dmm) <- list(paste0('s', 1:150), paste0('s', 1:150))
  pl <- pacmap(dmm, n_iters = 10)
  expect_identical(rownames(pl), paste0('s', 1:150))


  #--------------------------------------------------
  # Small numbers of samples.
  #--------------------------------------------------

  # Rearranged pair counts: 9 samples get 2, 1 and 5.
  d9 <- ref$exact$small9$dm
  p9 <- pacmap(d9)
  expect_identical(c(attr(p9, 'n_neighbors'), attr(p9, 'n_mid_near'), attr(p9, 'n_further')), c(2L, 1L, 5L))
  expect_true(all(is.finite(p9)))

  # 4 samples: sigma from the 3 neighbours there are.
  p4 <- pacmap(dist(c(0, 1, 3, 7)), n_axes = 1)
  expect_identical(c(attr(p4, 'n_neighbors'), attr(p4, 'n_mid_near'), attr(p4, 'n_further')), c(1L, 0L, 2L))
  expect_true(all(is.finite(p4)))

  # Too few samples.
  expect_error(pacmap(dist(1:3)), 'Too few samples \\(3\\)')
  expect_error(pacmap(dist(1:2)), 'Too few samples')

  # One sample or none.
  p1 <- pacmap(as.dist(matrix(0, 1, 1)))
  expect_identical(dim(p1), c(1L, 2L))
  expect_identical(attr(p1, 'init'), 'none')
  expect_identical(unname(unclass(p1)[1, ]), c(0, 0))
  expect_identical(attr(pacmap(as.dist(matrix(0, 1, 1)), init = matrix(5, 1, 2)), 'init'), 'matrix')

  # Duplicates.
  dd <- dist(rep(c(1, 2, 3, 5, 8), each = 4))
  expect_true(all(is.finite(pacmap(dd))))


  #--------------------------------------------------
  # Invalid input.
  #--------------------------------------------------
  expect_error(pacmap(dm, n_axes = 0), '`n_axes` must be')
  expect_error(pacmap(dm, n_neighbors = 0), '`n_neighbors` must be')
  expect_error(pacmap(dm, n_neighbors = 2.5), '`n_neighbors` must be')
  expect_error(pacmap(dm, mn_ratio = -1), '`mn_ratio` must be')
  expect_error(pacmap(dm, fp_ratio = 0), '`fp_ratio` must be')
  expect_error(pacmap(dm, learning_rate = 0), '`learning_rate` must be')
  expect_error(pacmap(dm, n_iters = -1), '`n_iters` must be')
  expect_error(pacmap(dm, n_iters = c(1, 2)), '`n_iters` must be')
  expect_error(pacmap(dm, n_iters = 'a'), '`n_iters` must be')
  expect_error(pacmap(dm, n_iters = c(1, 2, NA)), '`n_iters` must be')
  expect_error(pacmap(dm, n_iters = rep(2e9, 3)), '`n_iters` must be')
  expect_error(pacmap(dm, init = 'pca'), '`init` must be')
  expect_error(pacmap(dm, seed = 0.5))
  expect_error(pacmap(dm, cpus = 0))
  expect_error(pacmap(dist(c(1, 2, NA))))
  expect_error(pacmap(dm, n_iters = 5, learning_rate = 1e308), 'PaCMAP diverged')
  expect_error(pacmap(dm, n_axes = 1e8, n_iters = 5), '`n_axes` is too large')

  rm(ref, e, dm, p, big, D)

#})
