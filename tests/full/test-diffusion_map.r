#test_that("diffusion_map", {

  # Threads for direct .Call()s: on CRAN, at most 2 (_R_CHECK_LIMIT_CORES_).
  max_cpus <- if (at_home()) 4L else 2L

  # Largest absolute difference between two coordinate matrices, relative to
  # the largest coordinate, after matching each axis's sign.
  coord_diff <- function (x, y) {
    x <- matrix(x, nrow(x))
    y <- matrix(y, nrow(y))
    y <- sweep(y, 2, sign(colSums(x * y)), '*')
    max(abs(x - y)) / max(abs(y))
  }

  # The coordinates alone.
  vals <- function (x) { x <- unclass(x); attributes(x) <- list(dim = dim(x)); x }

  # A kernel given as 1-based triplets (both triangles), by rows.
  csr <- function (i, j, x, n) {
    o <- order(i, j)
    list(p = c(0L, cumsum(tabulate(i, n))), j = j[o] - 1L, x = x[o])
  }

  eigen_stage <- function (g, alpha, k, cpus = 1L)
    .Call(C_diffmap_eigen, g$p, g$j, g$x, as.double(alpha), as.integer(k), as.integer(cpus))



  # pydiffmap and scanpy reference results (see data-raw/expected/diffusion_map.py). ====

  if (at_home()) {

    expected <- readRDS('expected/diffusion_map.rds')

    for (fx in expected$cases) {

      name <- fx$case
      inp  <- expected$dm[[fx$data]]
      dm   <- if (is.matrix(inp)) dist(inp) else inp
      n    <- attr(dm, 'Size')
      k    <- fx$n_axes

      args <- list(
        dm, n_axes = k, n_neighbors = fx$n_neighbors, kernel = fx$kernel,
        alpha = fx$alpha, t = 0, cpus = 1 )
      if (fx$kernel == 'gaussian')
        args$epsilon <- if (is.na(fx$epsilon)) 'bgh' else fx$epsilon

      split <- name == 'clusters_eps'
      ord   <- if (split) suppressWarnings(do.call(diffusion_map, args))
               else       do.call(diffusion_map, args)

      expect_identical(ncol(ord), k, info = name)

      # The two clusters: eigenvalue 1 is double, and the reference's basis
      # of its eigenvectors arbitrary; compare the components after it.
      cols <- if (split) 2:k else 1:k

      if (fx$kernel == 'umap') {

        # umap-learn computes the fuzzy graph in single precision;
        # ecodive's (uwot's) is in double precision.
        expect_true(max(abs(attr(ord, 'eig') - fx$eig)) < 1e-7, info = name)
        expect_true(coord_diff(vals(ord), fx$psi) < 1e-6, info = name)

      } else {

        expect_true(max(abs(attr(ord, 'eig') / fx$eig - 1)) < 1e-12, info = name)
        # swiss_eps's eigenvalues are within 1e-5 of 1, so nearly coincide,
        # and its eigenvectors magnify the kernel's last-bit differences
        # between math libraries: 2.7e-10 with glibc 2.28 (R 3.6.3 in
        # Docker), the other cases 1e-12 or less.
        tol <- if (name == 'swiss_eps') 1e-9 else 2e-10
        expect_true(coord_diff(vals(ord)[, cols], fx$psi[, cols]) < tol, info = name)
      }

      if (fx$kernel == 'gaussian') {

        # pydiffmap chose the same neighbours, and the same epsilon.
        expect_true(fx$knn_same, info = name)
        expect_identical(attr(ord, 'epsilon'), fx$eps_used, info = name)

        # The kernel's row sums.
        g <- .Call(C_diffmap_kernel, as.vector(dm), n, fx$n_neighbors, 1L, fx$eps_used, 1L)
        q <- vapply(seq_len(n), function (i) sum(g$x[seq.int(g$p[[i]] + 1L, length.out = g$p[[i + 1L]] - g$p[[i]])]), 0)
        expect_true(max(abs(q / fx$q - 1)) < 1e-13, info = name)

        # pydiffmap's own outputs: eigenvalues of L = (P - I) / eps, and
        # unit eigenvectors scaled by sqrt(-1 / evals). Compared as
        # 1 + eps * evals, since lambda - 1 loses most of its digits
        # when lambda is within 1e-5 of 1 (as for swiss_eps).
        if (!split) {
          eps <- fx$eps_used
          expect_true(max(abs(1 + eps * fx$pydiffmap_evals - attr(ord, 'eig'))) < 1e-13, info = name)
          unit <- sweep(vals(ord), 2, sqrt(colSums(vals(ord)^2)), '/')
          expect_true(coord_diff(sweep(unit, 2, sqrt(-1 / fx$pydiffmap_evals), '*'), fx$pydiffmap_dmap) < 2e-10, info = name)
        }

      } else if (fx$kernel == 'adaptive') {

        g <- .Call(C_diffmap_kernel, as.vector(dm), n, fx$n_neighbors, 2L, NA_real_, 1L)
        q <- vapply(seq_len(n), function (i) sum(g$x[seq.int(g$p[[i]] + 1L, length.out = g$p[[i + 1L]] - g$p[[i]])]), 0)
        expect_true(max(abs(q / fx$q - 1)) < 1e-13, info = name)

      } else {

        g <- .Call(C_umap_graph, as.vector(dm), n, fx$n_neighbors + 1L, c(1, 1, 1), 1L)
        q <- vapply(seq_len(n), function (i) sum(g$x[seq.int(g$p[[i]] + 1L, length.out = g$p[[i + 1L]] - g$p[[i]])]), 0)
        expect_true(max(abs(q / fx$q - 1)) < 1e-5, info = name)
      }

      # The eigen stage, on scanpy's own kernel.
      if (!is.null(fx$kernel_x)) {
        res <- eigen_stage(csr(fx$kernel_i, fx$kernel_j, fx$kernel_x, n), fx$alpha, k)
        expect_true(max(abs(res$values / fx$eig - 1)) < 1e-12, info = name)
        expect_true(coord_diff(res$vectors, fx$psi) < 2e-10, info = name)
      }

      # scanpy.tl.diffmap()'s own (single precision) components: phi,
      # trivial first, so psi = phi / sqrt(pi), and pi = phi_0^2.
      if (!is.null(fx$scanpy_dc)) {
        expect_true(max(abs(attr(ord, 'eig') - fx$scanpy_evals[-1])) < 1e-5, info = name)
        phi <- fx$scanpy_dc
        pi  <- phi[, 1]^2 / sum(phi[, 1]^2)
        psi <- phi[, -1, drop = FALSE] / sqrt(pi)
        psi <- sweep(psi, 2, sqrt(colSums(pi * psi^2)), '/')
        expect_true(coord_diff(vals(ord), psi) < 1e-4, info = name)
      }
    }
  }



  # Shared ordination result format. ====

  set.seed(1)
  pos <- sort(runif(80, 0, 10))
  m   <- outer(pos, seq(-1, 11, length.out = 30), function (p, o) 50 * exp(-(p - o)^2 / 4))
  m   <- matrix(rpois(length(m), m), nrow(m), dimnames = list(paste0('S', 1:80), NULL))
  d   <- bray(m)
  x   <- diffusion_map(d, cpus = 1)

  expect_identical(class(x), c('ecodive_ord', 'matrix', 'array'))
  expect_true(is.double(x))
  expect_identical(
    names(attributes(no_display(x))),
    c('dim', 'dimnames', 'method', 'eig', 'prop', 'kernel', 'epsilon', 'alpha',
      't', 'n_neighbors', 'components', 'membership', 'class') )
  expect_identical(dimnames(x), list(attr(d, 'Labels'), c('DC1', 'DC2', 'DC3')))
  expect_identical(attr(x, 'method'), 'diffusion_map')
  expect_identical(attr(x, 'prop'), rep(NA_real_, 3))
  expect_identical(attr(x, 'kernel'), 'gaussian')
  expect_identical(attr(x, 'alpha'), 0.5)
  expect_identical(attr(x, 't'), 1)
  expect_identical(attr(x, 'n_neighbors'), 15L)
  expect_identical(attr(x, 'components'), 1L)
  expect_identical(attr(x, 'membership'), setNames(rep(1L, 80), attr(d, 'Labels')))
  expect_identical(attr(x, 'display')$title, 'Diffusion Map of Bray-Curtis Dissimilarity')
  expect_identical(ord_flip(vals(x)), vals(x))

  # epsilon is a power of 2.
  e <- attr(x, 'epsilon')
  expect_identical(e, 2^round(log2(e)))

  # Eigenvalues in (0, 1], decreasing, the trivial 1 dropped.
  eig <- attr(x, 'eig')
  expect_true(all(eig > 0 & eig < 1) && !is.unsorted(rev(eig)))

  # Through dist_ord(), by name and aliases.
  expect_identical(dist_ord(d, 'diffusion_map', cpus = 1), x)
  expect_identical(dist_ord(d, 'diffusion map', seed = 1, cpus = 1), x)
  expect_identical(dist_ord(d, 'diffmap', cpus = 1), x)
  expect_identical(dist_ord(d, 'DMAP', cpus = 1), x)
  expect_identical(match_dist_ord('diffusion')$id, 'diffusion_map')

  # A symmetric matrix gives the same result as a dist.
  expect_identical(no_display(diffusion_map(as.matrix(d), cpus = 1)), no_display(x))

  # Plots, with the title.
  grDevices::pdf(NULL)
  expect_silent(plot(x))
  grDevices::dev.off()



  # The coordinates: psi * lambda^t, psi P-weighted orthonormal. ====

  x0 <- diffusion_map(d, n_axes = 5, t = 0, cpus = 1)
  x2 <- diffusion_map(d, n_axes = 5, t = 2.5, cpus = 1)
  expect_identical(attr(x0, 'eig'), attr(x2, 'eig'))
  expect_equal(vals(x2), sweep(vals(x0), 2, attr(x0, 'eig')^2.5, '*'), tolerance = 1e-14)

  # Dense check of the transition matrix's eigenpairs.
  n <- 80
  g <- .Call(C_diffmap_kernel, as.vector(d), n, 15L, 1L, attr(x, 'epsilon'), 1L)
  K <- matrix(0, n, n)
  for (i in seq_len(n)) {
    e <- seq.int(g$p[[i]] + 1L, length.out = g$p[[i + 1L]] - g$p[[i]])
    K[i, g$j[e] + 1L] <- g$x[e]
  }
  expect_true(isSymmetric(K))
  expect_identical(diag(K), rep(1, n))
  q  <- rowSums(K)
  Ka <- K / sqrt(outer(q, q))
  dd <- rowSums(Ka)
  P  <- Ka / dd
  pi <- dd / sum(dd)
  psi <- vals(x0)
  expect_true(max(abs(P %*% psi - sweep(psi, 2, attr(x0, 'eig'), '*'))) < 1e-10)
  expect_equal(crossprod(psi, pi * psi), diag(5), tolerance = 1e-10)
  expect_true(max(abs(colSums(pi * psi))) < 1e-10)  # orthogonal to the constant

  # Neighbors: the kernel links each sample to its n_neighbors nearest (and
  # those that list it), and nothing else.
  dmat <- as.matrix(d)
  diag(dmat) <- Inf
  near <- t(apply(dmat, 1, function (r) order(r)[1:15]))
  link <- matrix(FALSE, n, n)
  link[cbind(rep(1:n, 15), as.vector(near))] <- TRUE
  link <- link | t(link)
  diag(link) <- TRUE
  expect_identical(K > 0 | link, link)

  # kernel = 'adaptive': zero diagonal, Haghverdi's weights.
  ga <- .Call(C_diffmap_kernel, as.vector(d), n, 15L, 2L, NA_real_, 1L)
  dsort <- t(apply(dmat, 1, sort))[, 1:15]
  ssq   <- apply(dsort^2, 1, stats::median)
  expect_equal(ga$sigma, unname(sqrt(ssq)), tolerance = 1e-14)
  Ka2 <- matrix(0, n, n)
  for (i in seq_len(n)) {
    e <- seq.int(ga$p[[i]] + 1L, length.out = ga$p[[i + 1L]] - ga$p[[i]])
    Ka2[i, ga$j[e] + 1L] <- ga$x[e]
  }
  den <- outer(ssq, ssq, '+')
  ref <- unname(sqrt(2 * outer(sqrt(ssq), sqrt(ssq)) / den) * exp(-as.matrix(d)^2 / den))
  ref[!link] <- 0
  diag(ref) <- 0
  expect_equal(Ka2, ref, tolerance = 1e-13)

  xa <- diffusion_map(d, kernel = 'adaptive', alpha = 1, cpus = 1)
  expect_identical(attr(xa, 'kernel'), 'adaptive')
  expect_identical(attr(xa, 'epsilon'), NA_real_)
  xu <- diffusion_map(d, kernel = 'umap', cpus = 1)
  expect_identical(attr(xu, 'kernel'), 'umap')
  expect_identical(diffusion_map(d, kernel = 'ad', alpha = 1, cpus = 1), xa)



  # Identical results for any number of threads. ====

  set.seed(2)
  big <- dist(cbind(runif(700), runif(700), runif(700)))
  for (kern in c('gaussian', 'adaptive', 'umap')) {
    r1 <- diffusion_map(big, n_axes = 4, kernel = kern, cpus = 1)
    for (cpus in 2:max_cpus)
      expect_identical(diffusion_map(big, n_axes = 4, kernel = kern, cpus = cpus), r1, info = kern)
  }
  for (cpus in 2:max_cpus) {
    expect_identical(
      .Call(C_diffmap_kernel, as.vector(big), 700L, 15L, 1L, NA_real_, cpus),
      .Call(C_diffmap_kernel, as.vector(big), 700L, 15L, 1L, NA_real_, 1L) )
  }



  # Disconnected neighbor graphs. ====

  set.seed(3)
  cl <- dist(rbind(
    matrix(rnorm(40), 20), matrix(rnorm(40), 20) + 100, matrix(rnorm(40), 20) - 100 ))
  expect_warning(
    xc <- diffusion_map(cl, n_axes = 4, n_neighbors = 5, epsilon = 1, cpus = 1),
    '3 connected components; the first 2' )
  expect_identical(attr(xc, 'components'), 3L)
  expect_identical(unname(attr(xc, 'membership')), rep(1:3, each = 20))
  expect_identical(attr(xc, 'eig')[1:2], c(1, 1))
  expect_true(attr(xc, 'eig')[[3]] < 1)

  # The first two components are constant on each cluster; the next lies
  # within one cluster.
  v <- vals(xc)
  for (j in 1:2) for (cc in 1:3)
    expect_true(diff(range(v[(cc - 1) * 20 + 1:20, j])) == 0)
  expect_identical(sum(vapply(1:3, function (cc) any(abs(v[(cc - 1) * 20 + 1:20, 3]) > 1e-12), TRUE)), 1L)

  expect_warning(diffusion_map(cl, n_neighbors = 5, kernel = 'umap', cpus = 1), 'Increase `n_neighbors` to avoid')

  # Every sample on its own: n - 1 components, all with eigenvalue 1.
  expect_warning(
    xs <- diffusion_map(cl, n_axes = 70, n_neighbors = 2, epsilon = 1e-10, cpus = 1),
    '60 connected components' )
  expect_identical(attr(xs, 'eig'), rep(1, 59))



  # Edge cases. ====

  # n = 0, 1, 2, 3.
  e0 <- diffusion_map(structure(numeric(0), Size = 0L, class = 'dist'))
  expect_identical(dim(e0), c(0L, 0L))
  e1 <- diffusion_map(structure(numeric(0), Size = 1L, class = 'dist'))
  expect_identical(dim(e1), c(1L, 0L))
  expect_identical(attr(e1, 'components'), 1L)

  d2 <- structure(1, Size = 2L, Labels = c('a', 'b'), class = 'dist')
  x2 <- diffusion_map(d2, epsilon = 1, cpus = 1)
  expect_identical(dim(x2), c(2L, 1L))
  # K = [1 w; w 1] gives P's second eigenvalue (1 - w) / (1 + w).
  w <- exp(-1 / 4)
  expect_equal(attr(x2, 'eig'), (1 - w) / (1 + w), tolerance = 1e-15)
  expect_equal(abs(vals(x2)[, 1]), rep((1 - w) / (1 + w), 2), tolerance = 1e-15)

  d3 <- dist(c(0, 1, 3))
  x3 <- diffusion_map(d3, n_axes = 5, cpus = 1)
  expect_identical(dim(x3), c(3L, 2L))

  # Duplicates and ties.
  dup <- dist(c(0, 0, 0, 1, 1, 2, 3, 3, 5))
  xd  <- diffusion_map(dup, n_neighbors = 3, cpus = 1)
  expect_true(all(is.finite(xd)))
  expect_error(
    diffusion_map(dist(c(0, 0, 0, 0, 1, 5, 9, 9, 9, 9)), n_neighbors = 3, kernel = 'adaptive'),
    'median distance' )

  # n_neighbors larger than n - 1: a warning, and n - 1 used.
  expect_warning(xn <- diffusion_map(d3, n_neighbors = 10, cpus = 1), 'more than the 2 other')
  expect_identical(attr(xn, 'n_neighbors'), 2L)

  # Labels from a matrix.
  mm <- as.matrix(d3)
  dimnames(mm) <- list(c('x', 'y', 'z'), c('x', 'y', 'z'))
  expect_identical(rownames(diffusion_map(mm, cpus = 1)), c('x', 'y', 'z'))

  # Invalid arguments.
  expect_error(diffusion_map(d, n_axes = 0), '`n_axes`')
  expect_error(diffusion_map(d, n_neighbors = 0), '`n_neighbors`')
  expect_error(diffusion_map(d, n_neighbors = 1.5), '`n_neighbors`')
  expect_error(diffusion_map(d, kernel = 'cosine'), '`kernel`')
  expect_error(diffusion_map(d, epsilon = 0), '`epsilon`')
  expect_error(diffusion_map(d, epsilon = -1), '`epsilon`')
  expect_error(diffusion_map(d, epsilon = 'auto'), '`epsilon`')
  expect_error(diffusion_map(d, kernel = 'umap', epsilon = 1), 'only used with')
  expect_error(diffusion_map(d, alpha = 1.5), '`alpha`')
  expect_error(diffusion_map(d, alpha = NA), '`alpha`')
  expect_error(diffusion_map(d, t = -1), '`t`')
  expect_error(diffusion_map(d, cpus = 0), 'cpus')
  bad <- as.matrix(d3); bad[1, 2] <- bad[2, 1] <- NA
  expect_error(diffusion_map(bad), 'NA')

#})
