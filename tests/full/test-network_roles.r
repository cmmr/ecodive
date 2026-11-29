#test_that("network roles", {

  # Zi-Pi roles and natural connectivity in assoc_network(), and
  # assoc_network_vulnerability(), assoc_network_robustness() and
  # assoc_cohesion(): against the references' outputs (data-raw/expected/
  # network_roles.r: NetCoMi, igraph, ggClusterNet, Yuan et al.'s script,
  # the cohesion script, bctpy, NetworkX), against base-R implementations
  # of the formulas, and their edge cases, determinism and argument checks.

  ref <- readRDS(file.path('expected', 'network_roles.rds'))

  # A diagonal matrix with names: a network without edges.
  eye <- function (n) {
    m <- diag(n)
    dimnames(m) <- list(letters[1:n], letters[1:n])
    m
  }

  # A network from an edge list: a correlation matrix with r on the edges.
  graph_net <- function (n, from, to, r = rep(0.8, length(from)), ...) {
    m <- diag(n)
    m[cbind(from, to)] <- m[cbind(to, from)] <- r
    dimnames(m) <- list(paste0('v', 1:n), paste0('v', 1:n))
    assoc_network(m, threshold = 0.1, ...)
  }

  # Zi and Pi by hand (Guimera & Amaral 2005), with each cluster-0 node a
  # module of its own and sd() (divisor m - 1).
  zipi <- function (net, weighted = FALSE) {
    nd <- net$nodes
    n  <- nrow(nd)
    W  <- matrix(0, n, n)
    ij <- cbind(match(net$edges$from, nd$feature), match(net$edges$to, nd$feature))
    W[ij] <- W[ij[, 2:1]] <- if (weighted) net$edges$similarity else 1
    mod <- ifelse(nd$cluster > 0, nd$cluster, max(nd$cluster) + seq_len(n))
    k   <- rowSums(W)
    kap <- sapply(seq_len(n), function (i) sum(W[i, mod == mod[i]]))
    z   <- sapply(seq_len(n), function (i) {
      v <- kap[mod == mod[i]]
      s <- if (length(v) > 1) sd(v) else 0
      if (s > 1e-12 * max(abs(v))) (kap[i] - mean(v)) / s else 0
    })
    p <- sapply(seq_len(n), function (i) {
      if (k[i] == 0) return (0)
      1 - sum(tapply(W[i, ], mod, sum)^2) / k[i]^2
    })
    list(z = z, p = p)
  }


  #----------------------------------------------------------------
  # Zi-Pi and natural connectivity against bctpy, NetCoMi, by hand.
  #----------------------------------------------------------------
  for (i in seq_along(ref$networks)) {
    r   <- ref$networks[[i]]
    net <- do.call(assoc_network, c(list(r$A), r$args))
    nd  <- net$nodes
    expect_identical(nd$cluster, r$cluster, info = paste('clusters', i))

    # bctpy's Zi has divisor m (numpy's std); ecodive's m - 1.
    mod   <- ifelse(nd$cluster > 0, nd$cluster, max(nd$cluster) + seq_along(nd$cluster))
    msz   <- tabulate(mod)[mod]
    scale <- ifelse(msz > 1, sqrt((msz - 1) / msz), 1)
    wd    <- r$args$weighted_degree
    zb    <- if (wd) r$bct$z_weighted else r$bct$z_binary
    pb    <- if (wd) r$bct$p_weighted else r$bct$p_binary
    expect_equal(nd$within_module, zb * scale, tolerance = 1e-12, info = paste('Zi', i))
    expect_equal(nd$participation, pb, tolerance = 1e-12, info = paste('Pi', i))
    h <- zipi(net, wd)
    expect_equal(nd$within_module, h$z, tolerance = 1e-12, info = paste('Zi by hand', i))
    expect_equal(nd$participation, h$p, tolerance = 1e-12, info = paste('Pi by hand', i))

    # Natural connectivity: NetCoMi's, and eigen() of I + W.
    expect_equal(net$global[['natural_connectivity']], r$natconn[['normalised']],
                 tolerance = 1e-10, info = paste('natconn', i))
    W <- matrix(0, nrow(nd), nrow(nd))
    ij <- cbind(match(net$edges$from, nd$feature), match(net$edges$to, nd$feature))
    W[ij] <- W[ij[, 2:1]] <- net$edges$similarity
    N  <- nrow(W)
    ev <- eigen(W + diag(N), symmetric = TRUE, only.values = TRUE)$values
    expect_equal(log(mean(exp(ev))), r$natconn[['raw']], tolerance = 1e-10)
    expect_equal(net$global[['natural_connectivity']], log(mean(exp(ev))) / (N - log(N)), tolerance = 1e-10)

    # Efficiency and vulnerability: igraph, ggClusterNet, NetworkX.
    v  <- assoc_network_vulnerability(net)
    vd <- assoc_network_vulnerability(net, lengths = 'distance')
    li <- match(r$linked, nd$feature)
    expect_equal(attr(v,  'efficiency'), r$efficiency[['hops']],     tolerance = 1e-12)
    expect_equal(attr(v,  'efficiency'), r$networkx_efficiency,       tolerance = 1e-12)
    expect_equal(attr(vd, 'efficiency'), r$efficiency[['distance']], tolerance = 1e-12)
    expect_equal(v$vulnerability[li],  r$vulnerability_hops,     tolerance = 1e-10, info = paste('vul', i))
    expect_equal(vd$vulnerability[li], r$vulnerability_distance, tolerance = 1e-10, info = paste('vul d', i))
    expect_true(all(is.na(v$vulnerability[-li])))
    expect_identical(attr(v, 'vulnerability'), max(v$vulnerability, na.rm = TRUE))
  }

  # Two 5-cliques joined by one edge: Zi 0 in each (equal within-module
  # degrees), Pi 0 except at the bridge: 1 - (4/5)^2 - (1/5)^2 = 0.32.
  e <- t(combn(5, 2))
  net <- graph_net(10, c(e[, 1], e[, 1] + 5, 1), c(e[, 2], e[, 2] + 5, 6))
  expect_identical(net$nodes$cluster, rep(1:2, each = 5))
  expect_equal(net$nodes$within_module, rep(0, 10), tolerance = 1e-12)
  expect_equal(net$nodes$participation, c(0.32, 0, 0, 0, 0, 0.32, 0, 0, 0, 0), tolerance = 1e-12)
  expect_identical(as.character(net$nodes$role), rep('peripheral', 10))
  expect_identical(levels(net$nodes$role), c('peripheral', 'connector', 'module_hub', 'network_hub'))
  expect_identical(attr(net, 'role_cutoffs'), c(2.5, 0.62))
  expect_identical(names(net$nodes)[6:11],
                   c('cluster', 'within_module', 'participation', 'role', 'hub', 'in_lcc'))

  # A star of 9 leaves (split into clusters by the greedy rule).
  net <- graph_net(10, rep(1, 9), 2:10)
  expect_true(all(net$nodes$cluster %in% 0:2))
  h <- zipi(net)
  expect_equal(net$nodes$within_module, h$z, tolerance = 1e-12)
  expect_equal(net$nodes$participation, h$p, tolerance = 1e-12)

  # A module of 9 nodes where one node passes Zi = 2.5: the centre of a
  # star of 9 has Zi = 8/3 (network_roles(), given the clusters: two such
  # stars, joined leaf to leaf).
  from <- c(rep(1, 8), rep(10, 8), 2)
  to   <- c(2:9, 11:18, 11)
  cl   <- rep(1:2, each = 9)
  ro   <- network_roles(18, from, to, rep(1, 17), cl, c(2.5, 0.62))
  expect_equal(ro$within_module[1], 8 / 3, tolerance = 1e-12)
  expect_identical(as.character(ro$role[c(1, 10)]), c('module_hub', 'module_hub'))
  expect_identical(as.character(ro$role[2]), 'peripheral')
  expect_equal(ro$participation[2], 0.5, tolerance = 1e-12)

  # Roles exactly at the cutoffs are peripheral (strict >).
  z1 <- ro$within_module[1]
  p2 <- ro$participation[2]
  ro <- network_roles(18, from, to, rep(1, 17), cl, c(z1, p2))
  expect_identical(as.character(ro$role[1:2]), c('peripheral', 'peripheral'))
  ro <- network_roles(18, from, to, rep(1, 17), cl, c(z1 - 1e-9, p2 - 1e-9))
  expect_identical(as.character(ro$role[1:2]), c('module_hub', 'connector'))
  ro <- network_roles(18, c(from[-17], 1), c(to[-17], 10), rep(1, 17), cl, c(2.5, 0.1))
  expect_identical(as.character(ro$role[c(1, 10)]), c('network_hub', 'network_hub'))

  # A cluster-0 node with edges is a module of its own: Zi 0, and Pi
  # from its neighbours' modules.
  ro <- network_roles(5, c(1, 1, 2, 3), c(2, 3, 3, 4), rep(1, 4), c(1L, 1L, 1L, 0L, 0L), c(2.5, 0.62))
  expect_identical(ro$within_module[4:5], c(0, 0))
  expect_identical(ro$participation[4], 0)
  expect_equal(ro$participation[3], 1 - (2/3)^2 - (1/3)^2, tolerance = 1e-14)
  expect_identical(as.character(ro$role), c(rep('peripheral', 4), NA))

  # A ring of 12 split into modules, and isolated nodes (cluster 0, no
  # role, Pi 0).
  net <- graph_net(14, 1:12, c(2:12, 1))
  h   <- zipi(net)
  expect_equal(net$nodes$within_module, h$z, tolerance = 1e-12)
  expect_equal(net$nodes$participation, h$p, tolerance = 1e-12)
  expect_identical(net$nodes$cluster[13:14], c(0L, 0L))
  expect_true(all(is.na(net$nodes$role[13:14])))
  expect_identical(net$nodes$participation[13:14], c(0, 0))
  expect_identical(net$nodes$within_module[13:14], c(0, 0))

  # clusters = 'none': no roles.
  net <- graph_net(6, 1:5, 2:6, clusters = 'none')
  expect_true(all(is.na(net$nodes$within_module)) && all(is.na(net$nodes$participation)))
  expect_true(all(is.na(net$nodes$role)) && is.factor(net$nodes$role))
  expect_true(any(grepl('Zi-Pi roles: none', capture.output(print(net)))))

  # Without edges: Pi 0, Zi 0, no roles; natural connectivity of I.
  net <- assoc_network(eye(5))
  expect_identical(net$nodes$participation, rep(0, 5))
  expect_identical(net$nodes$within_module, rep(0, 5))
  expect_true(all(is.na(net$nodes$role)))
  expect_equal(net$global[['natural_connectivity']], 1 / (5 - log(5)), tolerance = 1e-14)

  # Weighted links (weighted_degree = TRUE) with equal weights but for
  # rounding: Zi 0, not noise.
  e   <- t(combn(5, 2))
  net <- graph_net(10, c(e[, 1], e[, 1] + 5, 1), c(e[, 2], e[, 2] + 5, 6),
                   r = c(rep(0.7, 20), 0.3), weighted_degree = TRUE)
  expect_equal(net$nodes$within_module, rep(0, 10), tolerance = 1e-12)

  # Natural connectivity: large weights (no overflow).
  m <- matrix(0.99, 200, 200); diag(m) <- 1
  dimnames(m) <- list(paste0('f', 1:200), paste0('f', 1:200))
  nc <- assoc_network(m)$global[['natural_connectivity']]
  ev <- eigen(m * 0 + (1 - sqrt(0.005)) * (1 - diag(200)) + diag(200), symmetric = TRUE, only.values = TRUE)$values
  expect_equal(nc, (max(ev) + log(sum(exp(ev - max(ev)))) - log(200)) / (200 - log(200)), tolerance = 1e-10)

  # C_network_natconn() against eigen(), weighted and binary, on a graph
  # of several components.
  set.seed(1)
  e  <- unique(t(apply(matrix(sample(40, 120, TRUE), ncol = 2), 1, sort)))
  e  <- e[e[, 1] != e[, 2], ]
  w  <- runif(nrow(e))
  W  <- matrix(0, 40, 40); W[e] <- W[e[, 2:1]] <- w
  for (bin in c(FALSE, TRUE)) {
    v  <- .Call(C_network_natconn, 40L, e[, 1] - 1L, e[, 2] - 1L, w, bin)
    ev <- eigen(if (bin) (W > 0) + diag(40) else W + diag(40), symmetric = TRUE, only.values = TRUE)$values
    expect_equal(v[[1]], log(mean(exp(ev))), tolerance = 1e-12)
    expect_equal(v[[2]], log(mean(exp(ev))) / (40 - log(40)), tolerance = 1e-12)
  }


  #----------------------------------------------------------------
  # Vulnerability: paths, stars, complete graphs.
  #----------------------------------------------------------------
  # A path a - b - c - d - e: the middle node is the most vulnerable.
  net <- graph_net(5, 1:4, 2:5)
  v   <- assoc_network_vulnerability(net)
  eff <- function (D) { n <- nrow(D); sum(1 / D[row(D) != col(D)]) / (n * (n - 1)) }
  Dp  <- abs(outer(1:5, 1:5, '-'))
  expect_equal(attr(v, 'efficiency'), eff(Dp), tolerance = 1e-14)
  expect_identical(which.max(v$vulnerability), 3L)
  expect_equal(v$vulnerability, sapply(1:5, function (i) {
    side <- (1:5)[-i] < i
    D    <- Dp[-i, -i]
    D[outer(side, side, '!=')] <- Inf
    (eff(Dp) - eff(D)) / eff(Dp)
  }), tolerance = 1e-12)

  # A star: removing its centre leaves no edges (V = 1).
  net <- graph_net(6, rep(1, 5), 2:6)
  v   <- assoc_network_vulnerability(net)
  expect_equal(v$vulnerability[1], 1)
  expect_equal(attr(v, 'efficiency'), (10 + 20 * 0.5) / 30, tolerance = 1e-14)

  # A complete graph: every V the same (0: efficiency stays 1).
  e   <- t(combn(6, 2))
  net <- graph_net(6, e[, 1], e[, 2])
  v   <- assoc_network_vulnerability(net)
  expect_equal(v$vulnerability, rep(0, 6), tolerance = 1e-14)
  expect_equal(attr(v, 'efficiency'), 1)

  # Two nodes: E without one is 0.
  net <- graph_net(3, 1, 2)
  v   <- assoc_network_vulnerability(net)
  expect_equal(v$vulnerability, c(1, 1, NA))

  # Without edges: NA.
  v <- assoc_network_vulnerability(assoc_network(eye(3)))
  expect_true(all(is.na(v$vulnerability)) && is.na(attr(v, 'vulnerability')) && attr(v, 'efficiency') == 0)

  # Distances, by hand: Floyd-Warshall on d.
  net <- do.call(assoc_network, c(list(ref$networks[[3]]$A), ref$networks[[3]]$args))
  vd  <- assoc_network_vulnerability(net, lengths = 'distance')
  lk  <- net$nodes$feature[!is.na(vd$vulnerability)]
  n   <- length(lk)
  D   <- matrix(Inf, n, n); diag(D) <- 0
  ij  <- cbind(match(net$edges$from, lk), match(net$edges$to, lk))
  D[ij] <- D[ij[, 2:1]] <- net$edges$distance
  for (k in 1:n) D <- pmin(D, outer(D[, k], D[k, ], '+'))
  expect_equal(attr(vd, 'efficiency'), eff(D), tolerance = 1e-12)

  # An edge with d = 0 (r = 1) isn't used for 'distance'.
  m <- diag(3); m[1, 2] <- m[2, 1] <- 1; m[2, 3] <- m[3, 2] <- 0.5
  dimnames(m) <- list(letters[1:3], letters[1:3])
  vd <- assoc_network_vulnerability(assoc_network(m), lengths = 'distance')
  expect_identical(vd$feature, letters[1:3])
  expect_true(is.na(vd$vulnerability[1]))

  # Threads.
  net <- do.call(assoc_network, c(list(ref$networks[[6]]$A), ref$networks[[6]]$args))
  v1  <- assoc_network_vulnerability(net, cpus = 1)
  expect_identical(assoc_network_vulnerability(net, cpus = 2), v1)
  expect_identical(assoc_network_vulnerability(net, cpus = 4), v1)
  vd1 <- assoc_network_vulnerability(net, 'distance', cpus = 1)
  expect_identical(assoc_network_vulnerability(net, 'distance', cpus = 4), vd1)

  # Arguments.
  expect_error(assoc_network_vulnerability(list()), '`net` must be a network from assoc_network()')
  expect_error(assoc_network_vulnerability(net, lengths = 'x'), '`lengths` must be one of')


  #----------------------------------------------------------------
  # Robustness: Yuan et al.'s and ggClusterNet's rand.remov.once() and
  # nc() on the same removals.
  #----------------------------------------------------------------
  for (k in seq_along(ref$robustness)) {
    rb  <- ref$robustness[[k]]
    net <- assoc_network(rb$A, threshold = rb$threshold)
    li  <- match(rb$linked, net$nodes$feature)
    N   <- length(li)
    for (u in rb$runs) {
      ord <- li[c(u$removed, setdiff(seq_len(N), u$removed))]
      res <- network_robustness_core(
        net, rb$counts, fractions = length(u$removed) / N, weighted = u$weighted,
        orders = matrix(ord, ncol = 1L) )
      lab <- sprintf('robustness %d seed %d f %s w %s', k, u$seed, u$fraction, u$weighted)
      expect_identical(res$n_removed, length(u$removed), info = lab)
      expect_equal(res$surviving, u$yuan, tolerance = 1e-14, info = lab)
      expect_equal(res$surviving, u$ggc,  tolerance = 1e-14, info = lab)
      expect_equal(res$natural_connectivity, u$nc, tolerance = 1e-10, info = lab)
    }
  }

  # By hand: the extinction rule, the largest component, and natural
  # connectivity, for several given orders.
  rb  <- ref$robustness[[2]]
  net <- assoc_network(rb$A, threshold = rb$threshold)
  lk  <- rb$linked
  N   <- length(lk)
  M   <- matrix(0, N, N)
  ij  <- cbind(match(net$edges$from, lk), match(net$edges$to, lk))
  M[ij] <- M[ij[, 2:1]] <- pmin(pmax(net$edges$association, -1), 1)
  b   <- colMeans(rb$counts / rowSums(rb$counts))[lk]
  set.seed(3)
  ords <- replicate(5, sample(N))
  fr   <- c(0, 0.1, 0.25, 0.5, 0.75, 1)
  res  <- network_robustness_core(
    net, rb$counts, fractions = fr, orders = matrix(match(lk, net$nodes$feature)[ords], N) )
  hand <- sapply(1:5, function (d) sapply(round(fr * N), function (k) {
    keep <- setdiff(seq_len(N), ords[seq_len(k), d])
    surv <- sum(vapply(keep, function (i) sum(b[keep] * M[keep, i]) > 0, logical(1))) / N
    lcc  <- if (length(keep)) {
      A <- (M[keep, keep, drop = FALSE] != 0) * 1
      R <- diag(length(keep)) + A
      for (s in seq_len(length(keep))) R <- (R %*% (diag(length(keep)) + A) > 0) * 1
      max(rowSums(R)) / N
    } else 0
    nc   <- if (length(keep)) {
      ev <- eigen((M[keep, keep, drop = FALSE] != 0) * 1, symmetric = TRUE, only.values = TRUE)$values
      log(mean(exp(ev)))
    } else NA
    c(surv, lcc, nc)
  }), simplify = 'array')
  expect_equal(res$surviving, rowMeans(hand[1, , ]), tolerance = 1e-14)
  expect_equal(res$lcc_fraction, rowMeans(hand[2, , ]), tolerance = 1e-14)
  expect_equal(res$natural_connectivity, rowMeans(hand[3, , ]), tolerance = 1e-10)
  expect_equal(res$surviving_sd, apply(hand[1, , ], 1, sd), tolerance = 1e-12)
  expect_equal(attr(res, 'draws'), unname(hand[1, , ]), tolerance = 1e-14)
  expect_identical(res$surviving[fr == 1], 0)
  expect_identical(res$lcc_fraction[fr == 1], 0)
  expect_true(is.na(res$natural_connectivity[fr == 1]))
  xs <- fr; ys <- res$surviving
  expect_equal(attr(res, 'robustness'), sum(diff(xs) * (ys[-1] + ys[-6]) / 2), tolerance = 1e-14)
  expect_identical(attr(res, 'robustness_half'), res$surviving[fr == 0.5])

  # The area adds the points for none and all removed.
  r2 <- network_robustness_core(
    net, rb$counts, fractions = c(0.25, 0.5), orders = matrix(match(lk, net$nodes$feature)[ords], N) )
  s0 <- rowMeans(hand[1, , ])[1]
  expect_equal(attr(r2, 'robustness'),
               sum(diff(c(0, 0.25, 0.5, 1)) * (c(s0, r2$surviving) + c(r2$surviving, 0)) / 2),
               tolerance = 1e-14)

  # Unweighted: b = 1, and `counts` isn't needed.
  r1 <- network_robustness_core(net, weighted = FALSE, fractions = fr, orders = matrix(match(lk, net$nodes$feature)[ords], N))
  hand1 <- sapply(1:5, function (d) sapply(round(fr * N), function (k) {
    keep <- setdiff(seq_len(N), ords[seq_len(k), d])
    sum(vapply(keep, function (i) sum(M[keep, i]) > 0, logical(1))) / N
  }))
  expect_equal(r1$surviving, rowMeans(hand1), tolerance = 1e-14)
  expect_false(attr(r1, 'weighted'))

  # Only positive edges and uniform weights: no node with an edge goes
  # extinct, so at fraction 0 all survive.
  net <- graph_net(8, 1:7, 2:8)
  r0  <- assoc_network_robustness(net, weighted = FALSE, fractions = c(0, 1), n_draws = 3)
  expect_identical(r0$surviving, c(1, 0))
  expect_identical(r0$lcc_fraction, c(1, 0))

  # Random removal: monotone draws, identical for any cpus and run.
  net <- do.call(assoc_network, c(list(ref$networks[[5]]$A), ref$networks[[5]]$args))
  cnt <- matrix(rpois(20 * 30, 10), 20, 30, dimnames = list(NULL, net$nodes$feature))
  ra  <- assoc_network_robustness(net, cnt, n_draws = 30, cpus = 1)
  expect_identical(assoc_network_robustness(net, cnt, n_draws = 30, cpus = 2), ra)
  expect_identical(assoc_network_robustness(net, cnt, n_draws = 30, cpus = 4), ra)
  expect_false(identical(assoc_network_robustness(net, cnt, n_draws = 30, seed = 1), ra))
  # The largest component only shrinks along a draw's order (the
  # surviving share needn't: removing a node's negative partner can save
  # it).
  rl <- network_robustness_core(net, cnt, fractions = seq(0, 1, by = 0.1), n_draws = 1)
  expect_true(all(diff(rl$lcc_fraction) <= 0))
  expect_identical(dim(attr(ra, 'draws')), c(20L, 30L))
  expect_identical(ra$fraction, seq(0.05, 1, by = 0.05))
  expect_identical(attr(ra, 'n_draws'), 30L)
  expect_identical(attr(ra, 'removal'), 'random')
  expect_identical(attr(ra, 'robustness_half'), ra$surviving[10])

  # Random draws are uniform orders: each node is removed first equally
  # often (in distribution).
  r1 <- assoc_network_robustness(graph_net(4, 1:3, 2:4), weighted = FALSE, fractions = 0.25, n_draws = 4000)
  # Removing an end leaves 3 of 4 linked (0.75); a middle node leaves the
  # end beside it alone (extinct): 0.5. Expected mean 0.625.
  expect_equal(r1$surviving, 0.625, tolerance = 0.01)

  # Targeted removal: deterministic, one draw, SDs NA.
  rd <- assoc_network_robustness(net, cnt, removal = 'degree')
  expect_identical(attr(rd, 'n_draws'), 1L)
  expect_true(all(is.na(rd$surviving_sd)))
  lk  <- net$nodes$feature %in% c(net$edges$from, net$edges$to)
  ord <- order(-net$nodes$degree[lk], seq_len(sum(lk)))
  r2  <- network_robustness_core(net, cnt, orders = matrix(which(lk)[ord], ncol = 1))
  expect_equal(rd$surviving, r2$surviving)
  rb2 <- assoc_network_robustness(net, cnt, removal = 'betweenness')
  ord <- order(-net$nodes$betweenness[lk], seq_len(sum(lk)))
  r2  <- network_robustness_core(net, cnt, orders = matrix(which(lk)[ord], ncol = 1))
  expect_equal(rb2$lcc_fraction, r2$lcc_fraction)
  rk  <- assoc_network_robustness(net, cnt, removal = 'keystone')
  nd  <- net$nodes[lk, ]
  ks  <- !is.na(nd$role) & nd$role != 'peripheral'
  ord <- order(!ks, ifelse(ks, -nd$within_module, 0), -nd$degree, seq_len(nrow(nd)))
  r2  <- network_robustness_core(net, cnt, orders = matrix(which(lk)[ord], ncol = 1))
  expect_equal(rk$surviving, r2$surviving)
  expect_error(
    assoc_network_robustness(assoc_network(ref$networks[[1]]$A, clusters = 'none'), removal = 'keystone', weighted = FALSE),
    'needs the Zi-Pi roles' )

  # Without natural connectivity: NA, and the rest unchanged.
  r0 <- assoc_network_robustness(net, cnt, n_draws = 30, natural_connectivity = FALSE)
  expect_true(all(is.na(r0$natural_connectivity)) && all(is.na(r0$natural_connectivity_sd)))
  expect_identical(r0[1:6], ra[1:6])
  expect_error(assoc_network_robustness(net, cnt, natural_connectivity = NA),
               '`natural_connectivity` must be TRUE or FALSE')

  # Sparse counts and samples in columns.
  r3 <- assoc_network_robustness(net, t(cnt), margin = 2L, n_draws = 30, cpus = 1)
  expect_identical(r3, ra)
  if (requireNamespace('Matrix', quietly = TRUE)) {
    sp <- Matrix::Matrix(cnt, sparse = TRUE)
    expect_identical(assoc_network_robustness(net, sp, n_draws = 30), ra)
  }
  if (requireNamespace('slam', quietly = TRUE)) {
    st <- slam::as.simple_triplet_matrix(cnt)
    expect_identical(assoc_network_robustness(net, st, n_draws = 30), ra)
  }

  # A sample without counts doesn't count in the means.
  cz <- rbind(cnt, 0)
  expect_identical(assoc_network_robustness(net, cz, n_draws = 30), ra)

  # Arguments.
  expect_error(assoc_network_robustness(list()), '`net` must be a network')
  expect_error(assoc_network_robustness(net), '`weighted = TRUE` needs `counts`')
  expect_error(assoc_network_robustness(net, cnt[, 1:5]), '`counts` must have every feature')
  expect_error(assoc_network_robustness(net, cnt, removal = 'x'), '`removal` must be one of')
  expect_error(assoc_network_robustness(net, cnt, fractions = 2), '`fractions` must be numbers from 0 to 1')
  expect_error(assoc_network_robustness(net, cnt, fractions = NA), '`fractions` must be numbers from 0 to 1')
  expect_error(assoc_network_robustness(net, cnt, n_draws = 0), '`n_draws` must be a whole number')
  expect_error(assoc_network_robustness(net, cnt, weighted = NA), '`weighted` must be TRUE or FALSE')
  expect_error(assoc_network_robustness(net, -cnt), 'non-negative, finite')
  expect_error(assoc_network_robustness(assoc_network(eye(3))),
               'The network has no edges')


  #----------------------------------------------------------------
  # Cohesion: the script's custom route (exact) and null models (in
  # distribution); base R with the C code's own permutations (exact).
  #----------------------------------------------------------------
  for (k in seq_along(ref$cohesion)) {
    cs <- ref$cohesion[[k]]
    co <- assoc_cohesion(cs$counts, x = cs$R, persistence = cs$persistence)
    cn <- attr(co, 'connectedness')
    expect_identical(cn$feature, cs$kept)
    expect_equal(cn$positive, cs$custom$positive, tolerance = 1e-12)
    expect_equal(cn$negative, cs$custom$negative, tolerance = 1e-12)
    expect_equal(co$positive, cs$custom$cohesion_positive, tolerance = 1e-12)
    expect_equal(co$negative, cs$custom$cohesion_negative, tolerance = 1e-12)
    expect_identical(attr(co, 'null_model'), 'custom')
    expect_null(attr(co, 'n_draws'))
    expect_identical(attr(co, 'dropped'), setdiff(colnames(cs$counts), cs$kept))

    # The null models: the medians of 200 draws, the script's against
    # ecodive's, differ about as much as two of the script's runs do (a
    # mean absolute difference of about 0.01 to 0.02).
    keep <- match(cs$kept, colnames(cs$counts))
    ru   <- (cs$counts / rowSums(cs$counts))[, keep]
    for (nm in c('taxa_shuffle', 'row_shuffle')) {
      E  <- .Call(C_cohesion_null, ru, if (nm == 'taxa_shuffle') 1L else 2L, 200L, 5L, -1L, 2L)
      o  <- row(E) != col(E)
      dd <- E[o] - cs$null[[nm]]$expected[o]
      expect_true(abs(mean(dd)) < 0.01, info = paste(nm, k))
      expect_true(mean(abs(dd)) < 0.025, info = paste(nm, k))
      expect_identical(diag(E), rep(1, ncol(E)))
    }
  }

  # The null models by hand, with the C code's permutations.
  cs   <- ref$cohesion[[1]]
  keep <- match(cs$kept, colnames(cs$counts))
  ru   <- (cs$counts / rowSums(cs$counts))[, keep]
  n    <- nrow(ru); p <- ncol(ru); D <- 7L
  for (i in c(1L, 4L)) {
    E  <- .Call(C_cohesion_null, ru, 1L, D, 9L, i - 1L, 1L)
    pm <- array(attr(E, 'perms'), c(n, p, D)) + 1L
    hand <- sapply(seq_len(p), function (j) {
      if (j == i) return (1)
      median(sapply(seq_len(D), function (d) cor(ru[, i], ru[pm[, j, d], j])))
    })
    expect_equal(E[, i], hand, tolerance = 1e-12)
    expect_true(all(apply(pm[, -i, ], 2:3, function (v) setequal(v, seq_len(n)))))

    E  <- .Call(C_cohesion_null, ru, 2L, D, 9L, i - 1L, 1L)
    pm <- array(attr(E, 'perms'), c(p, n, D)) + 1L
    hand <- sapply(seq_len(p), function (j) {
      if (j == i) return (1)
      median(sapply(seq_len(D), function (d) {
        y <- sapply(seq_len(n), function (s) ru[s, pm[j, s, d]])
        cor(ru[, i], y)
      }))
    })
    expect_equal(E[, i], hand, tolerance = 1e-12)
    # Zeros stay; non-zero values move only among non-zero places.
    expect_true(all(sapply(seq_len(D), function (d) all(sapply(seq_len(n), function (s) {
      src <- pm[-i, s, d]
      all((ru[s, -i] == 0) == (ru[s, src] == 0))
    })))))
  }

  # The whole function by hand, given the null model's matrix.
  co <- assoc_cohesion(cs$counts, persistence = cs$persistence, n_draws = 20, seed = 4)
  E  <- .Call(C_cohesion_null, ru, 1L, 20L, 4L, -1L, 1L)
  cc <- cor(ru) - E
  diag(cc) <- 0
  pos <- apply(cc, 2, function (v) if (any(v > 0)) mean(v[v > 0]) else 0)
  neg <- apply(cc, 2, function (v) if (any(v < 0)) mean(v[v < 0]) else 0)
  expect_equal(attr(co, 'connectedness')$positive, unname(pos), tolerance = 1e-14)
  expect_equal(attr(co, 'connectedness')$negative, unname(neg), tolerance = 1e-14)
  expect_equal(co$positive, as.vector(ru %*% pos), tolerance = 1e-14)
  expect_equal(co$negative, as.vector(ru %*% neg), tolerance = 1e-14)
  expect_identical(attr(co, 'null_model'), 'taxa_shuffle')
  expect_identical(attr(co, 'n_draws'), 20L)
  expect_identical(co$sample, as.character(seq_len(nrow(cs$counts))))
  expect_identical(attr(co, 'method'), 'assoc_cohesion')

  # Threads, seeds, and table forms.
  c1 <- assoc_cohesion(cs$counts, n_draws = 25, null_model = 'row_shuffle', cpus = 1)
  expect_identical(assoc_cohesion(cs$counts, n_draws = 25, null_model = 'row_shuffle', cpus = 2), c1)
  expect_identical(assoc_cohesion(cs$counts, n_draws = 25, null_model = 'row_shuffle', cpus = 4), c1)
  c1 <- assoc_cohesion(cs$counts, n_draws = 25, cpus = 1)
  expect_identical(assoc_cohesion(cs$counts, n_draws = 25, cpus = 4), c1)
  expect_identical(assoc_cohesion(t(cs$counts), n_draws = 25, margin = 2L), c1)
  expect_false(identical(assoc_cohesion(cs$counts, n_draws = 25, seed = 1L), c1))
  if (requireNamespace('Matrix', quietly = TRUE))
    expect_identical(assoc_cohesion(Matrix::Matrix(cs$counts, sparse = TRUE), n_draws = 25), c1)
  if (requireNamespace('slam', quietly = TRUE))
    expect_identical(assoc_cohesion(slam::as.simple_triplet_matrix(cs$counts), n_draws = 25), c1)

  # The persistence filter: kept when present in more than
  # ceiling(persistence * n) samples (the script's rule).
  cnt <- cs$counts
  np  <- colSums(cnt > 0)
  for (pp in c(0, 0.1, 0.5, 26 / 30, 0.9)) {
    kept <- colnames(cnt)[np > ceiling(pp * nrow(cnt))]
    if (length(kept) < 2) next
    co <- assoc_cohesion(cnt, x = cs$R, persistence = pp)
    expect_identical(attr(co, 'connectedness')$feature, kept, info = paste('persistence', pp))
  }
  expect_error(assoc_cohesion(cnt, persistence = 1), 'Fewer than two features pass the filters')

  # min_abundance.
  mr <- colMeans(cnt / rowSums(cnt))
  co <- assoc_cohesion(cnt, x = cs$R, persistence = 0, min_abundance = median(mr))
  expect_identical(attr(co, 'connectedness')$feature, colnames(cnt)[mr >= median(mr) & np > 0])

  # A sample without counts: NA cohesion, left out of the correlations.
  cz <- rbind(cnt[1:10, ], 0, cnt[11:30, ])
  rownames(cz) <- paste0('s', 1:31)
  co <- assoc_cohesion(cz, n_draws = 25)
  expect_true(is.na(co$positive[11]) && is.na(co$negative[11]))
  expect_equal(co$positive[-11], c1$positive, tolerance = 1e-14)
  expect_identical(co$sample, paste0('s', 1:31))

  # A feature with the same relative abundance in every sample:
  # connectedness 0, and no effect on the others'.
  cv <- cnt[, 1:8]
  cv <- cbind(cv, rowSums(cv))      # half of every sample
  colnames(cv)[9] <- 'const'
  co <- assoc_cohesion(cv, n_draws = 15)
  cn <- attr(co, 'connectedness')
  expect_identical(cn$positive[cn$feature == 'const'], 0)
  expect_identical(cn$negative[cn$feature == 'const'], 0)
  expect_true(all(is.finite(co$positive)))

  # x: association results, matched by name, missing ones dropped.
  sp <- suppressWarnings(sparcc(cnt, n_draws = 5, cpus = 1))
  co <- assoc_cohesion(cnt, x = sp)
  m  <- as.matrix(sp)
  k  <- attr(co, 'connectedness')$feature
  cc <- m[k, k]; diag(cc) <- 0
  expect_equal(attr(co, 'connectedness')$positive,
               unname(apply(cc, 2, function (v) if (any(v > 0)) mean(v[v > 0]) else 0)), tolerance = 1e-14)
  R2 <- cs$R[-2, -2]
  expect_warning(co <- assoc_cohesion(cnt, x = R2, persistence = cs$persistence),
                 '1 feature of `counts` is missing from `x` and was dropped')
  expect_false('T2' %in% attr(co, 'connectedness')$feature)
  expect_true('T2' %in% attr(co, 'dropped'))
  expect_warning(assoc_cohesion(cnt, x = cs$R[-(2:3), -(2:3)], persistence = cs$persistence),
                 '2 features of `counts` are missing from `x` and were dropped')
  se <- suppressWarnings(spiec_easi_mb(cnt, n_lambdas = 5L, n_subsamples = 4L, cpus = 1))
  expect_true(inherits(assoc_cohesion(cnt, x = se), 'ecodive_cohesion'))

  # Arguments.
  expect_error(assoc_cohesion(cnt, x = vlr(cnt)), 'a dissimilarity')
  expect_error(assoc_cohesion(cnt, x = unname(cs$R)), '`x` must be an association result or a square')
  expect_error(assoc_cohesion(cnt, null_model = 'x'), '`null_model` must be one of')
  expect_error(assoc_cohesion(cnt, n_draws = 0), '`n_draws` must be a whole number')
  expect_error(assoc_cohesion(cnt, persistence = 2), '`persistence` must be a single number')
  expect_error(assoc_cohesion(cnt, min_abundance = -1), '`min_abundance` must be a single number')
  expect_error(assoc_cohesion(cnt[1:2, ]), 'at least 3 samples')
  expect_error(assoc_cohesion(-cnt), 'non-negative, finite')
  # Unnamed features and samples are numbered.
  co <- assoc_cohesion(unname(cnt), n_draws = 5)
  expect_identical(attr(co, 'connectedness')$feature[1], '1')


  #----------------------------------------------------------------
  # Titles, printing and plots.
  #----------------------------------------------------------------
  set.seed(1)
  basis <- matrix(rnorm(40 * 12), 40, 12)
  basis[, 2:5] <- basis[, 2:5] + basis[, 1]
  counts <- matrix(rpois(480, exp(basis + 3)), 40, 12, dimnames = list(NULL, paste0('OTU', 1:12)))
  net <- assoc_network(sparcc(counts, n_draws = 5, cpus = 1), threshold = 0.2)
  v   <- assoc_network_vulnerability(net)
  rob <- assoc_network_robustness(net, counts, n_draws = 10)
  coh <- assoc_cohesion(counts, n_draws = 10)
  expect_identical(attr(v, 'display')$title, 'Vulnerability of Association Network of SparCC Correlation')
  expect_identical(attr(rob, 'display')$title, 'Robustness of Association Network of SparCC Correlation')
  expect_identical(attr(coh, 'display')$title, 'Cohesion')

  out <- capture.output(print(net))
  expect_true(any(grepl('^Zi-Pi roles: [0-9]+ peripheral, [0-9]+ connector', out)))
  out <- capture.output(print(v))
  expect_identical(out[2], '# Vulnerability of Association Network of SparCC Correlation')
  expect_true(grepl('^# Global efficiency', out[3]))
  out <- capture.output(print(rob))
  expect_true(grepl('Random removal \\(10 draws\\); robustness index', out[3]))
  out <- capture.output(print(assoc_network_robustness(net, counts, removal = 'degree', fractions = 0.3)))
  expect_true(grepl('Degree removal; robustness index [0-9.]+$', out[3]))
  out <- capture.output(print(coh))
  expect_true(grepl('12 features kept, 0 dropped; null model: taxa shuffle, 10 draws', out[3]))
  out <- capture.output(print(assoc_cohesion(counts, x = sparcc(counts, n_draws = 5))))
  expect_true(grepl('associations given', out[3]))

  # Labels without their attributes (rows subset with `[`).
  bare <- function (x) { y <- x; attributes(y) <- attributes(x)[c('names', 'row.names', 'class')]; y }
  expect_identical(network_vulnerability_label(bare(v)), 'Vulnerability')
  expect_identical(network_robustness_label(bare(rob)), 'Robustness')
  expect_identical(cohesion_label(bare(coh)), 'Cohesion')
  vn <- v; attr(vn, 'vulnerability') <- NA_real_
  expect_true(grepl('(none)', network_vulnerability_label(vn)[2], fixed = TRUE))

  expect_identical(as.data.frame(net), net$nodes)

  drawn <- function (x, ...) {
    vv <- withVisible(plot(x, ...))
    identical(vv$value, x) && !vv$visible
  }
  grDevices::pdf(NULL)
  expect_true(drawn(net, type = 'roles'))
  expect_true(drawn(net, type = 'roles', labels = FALSE, legend = NULL))
  expect_true(drawn(net, 'roles', legend = 'topleft', main = 'x'))
  expect_true(drawn(net, type = 'network'))
  expect_true(drawn(graph_net(18, c(rep(1, 8), rep(10, 8), 2), c(2:9, 11:18, 11), role_cutoffs = c(0.5, 0.3)),
                    type = 'roles'))
  expect_true(drawn(assoc_network_robustness(net, counts, n_draws = 3, natural_connectivity = FALSE),
                    which = 'natural_connectivity'))
  expect_true(drawn(bare(coh)))
  expect_true(drawn(v))
  expect_true(drawn(v, n_features = 3, main = 'x', col = 'blue'))
  expect_true(drawn(rob))
  expect_true(drawn(rob, which = 'surviving'))
  expect_true(drawn(rob, which = c('lcc_fraction', 'natural_connectivity'), main = 'x', col = 'blue'))
  expect_true(drawn(assoc_network_robustness(net, counts, removal = 'degree')))
  expect_true(drawn(coh))
  expect_true(drawn(coh, groups = rep(c('a', 'b'), 20), labels = TRUE))
  expect_true(drawn(coh, groups = rep(c('a', 'b'), 20), legend = NULL))
  expect_error(plot(net, type = 'x'), '`type` must be')
  expect_error(plot(assoc_network(sparcc(counts, n_draws = 5, cpus = 1), clusters = 'none'), type = 'roles'),
               'has no Zi-Pi roles')
  expect_error(plot(rob, which = 'x'), '`which` must name one or more')
  expect_error(plot(v, n_features = 0), '`n_features` must be at least 1')
  expect_error(plot(assoc_network_vulnerability(assoc_network(eye(3)))),
               'No feature has a vulnerability')
  expect_error(plot(coh, groups = 1:3), '`groups` must have one value per sample')
  grDevices::dev.off()

  # Arguments of assoc_network().
  expect_error(assoc_network(ref$networks[[1]]$A, role_cutoffs = 2.5), '`role_cutoffs` must be two numbers')
  expect_error(assoc_network(ref$networks[[1]]$A, role_cutoffs = c(2.5, 2)), '`role_cutoffs` must be two numbers')
  expect_error(assoc_network(ref$networks[[1]]$A, role_cutoffs = c(NA, 0.5)), '`role_cutoffs` must be two numbers')

  # No registry has the new names (README's alias check).
  for (reg in c('METRICS', 'ORDINATIONS', 'COUNT_ORDS', 'DIST_TESTS', 'ZERO_REPLACEMENTS', 'DA_TESTS', 'ALPHA_TESTS', 'FEATURE_ASSOCS'))
    expect_identical(grep('^(assoc|net|cohesion)', names(exact_names(reg)), value = TRUE), character(0), info = reg)

#})
