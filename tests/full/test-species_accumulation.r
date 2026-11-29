#test_that("species accumulation", {

  # species_accumulation(), species_pool() and species_pool_accumulation():
  # every method against vegan 2.7-8's specaccum(), specpool(), poolaccum()
  # and estaccumR() (random orders given vegan's own permutation matrix);
  # Chao2 against iNEXT 3.0.2, ICE and Chao2 against SpadeR 0.1.1 (both
  # print 3 decimals); identities with plain-R double sums, the alpha
  # metrics and rarefaction_curve(); groups; determinism; edge cases,
  # errors, printing and plotting.
  # Fixtures: data-raw/expected/species_accumulation.r.

  exit_if_not(requireNamespace("Matrix", quietly = TRUE))

  fx   <- readRDS('expected/species_accumulation.rds')
  cpus <- 2L

  # Relative difference, against max(|y|, 1); NaN or NA in the same places
  # count as no difference (and elsewhere as Inf).
  rel <- function (x, y) {
    x <- as.double(x); y <- as.double(y)
    if (length(x) != length(y)) return (Inf)
    nx <- is.na(x); ny <- is.na(y)
    if (any(nx != ny)) return (Inf)
    d <- abs(x[!nx] - y[!ny]) / pmax(abs(y[!ny]), 1)
    if (length(d)) max(d) else 0
  }

  # Plain-R references, from the papers.
  incid <- function (x) { P <- x > 0; P[, colSums(P) > 0, drop = FALSE] * 1 }
  absent <- function (N, k, m) ifelse(N - k >= m, exp(lchoose(N - k, m) - lchoose(N, m)), 0)

  # vegan's conditional sd, by its double sum over feature pairs.
  cond_sd_pairs <- function (x) {
    P <- incid(x); N <- nrow(P); Y <- colSums(P)
    R <- suppressWarnings(stats::cor(P)); R[is.na(R)] <- 0; diag(R) <- 1
    vapply(seq_len(N), function (m) {
      p <- absent(N, Y, m); w <- sqrt(p * (1 - p))
      v <- sum(outer(w, w) * R)
      sqrt(max(v, 0))
    }, 0)
  }

  # The bootstrap's variance, by its double loop over pairs.
  boot_var_pairs <- function (x) {
    P <- incid(x); N <- nrow(P); Y <- colSums(P)
    q <- (1 - Y / N)^N
    Z <- crossprod(1 - P)
    pr <- (Z / N)^N - outer(q, q)
    sum(q * (1 - q)) + 2 * sum(pr[upper.tri(pr)])
  }

  # A delta-method variance (multinomial Q_k), by central differences.
  delta_se <- function (f, Q) {
    est <- f(Q)
    d <- vapply(seq_along(Q), function (i) {
      e <- replace(numeric(length(Q)), i, 1e-6)
      (f(Q + e) - f(Q - e)) / 2e-6
    }, 0)
    sqrt(sum(d^2 * Q) - sum(d * Q)^2 / est)
  }
  ice_ref <- function (Q, T, cut = 10) {
    k <- seq_along(Q); inf <- k <= cut
    Q1 <- Q[1]; Q2 <- if (length(Q) > 1) Q[2] else 0
    Sinf <- sum(Q[inf]); U <- sum(k[inf] * Q[inf]); W <- sum(k[inf] * (k[inf] - 1) * Q[inf])
    A <- if (Q2 > 0) (T - 1) * Q1 / ((T - 1) * Q1 + 2 * Q2) else (T - 1) * (Q1 - 1) / ((T - 1) * (Q1 - 1) + 2)
    C <- 1 - Q1 / U * A
    g2 <- max(Sinf / C * T / (T - 1) * W / (U * (U - 1)) - 1, 0)
    sum(Q[!inf]) + Sinf / C + Q1 / C * g2
  }
  chao_bc_ref <- function (Q, T) sum(Q) + (T - 1) / T * Q[1] * (Q[1] - 1) / (2 * (Q[2] + 1))



  # Against vegan. ====

  for (nm in names(fx$tables)) {

    x  <- fx$tables[[nm]]
    r  <- fx$ref[[nm]]
    N  <- nrow(x)
    sa <- r$specaccum

    for (me in c('exact', 'coleman', 'collector')) {
      e <- species_accumulation(x, me, cpus = cpus)
      expect_true(rel(e$richness, sa[[me]]$richness) < 1e-12, info = paste(nm, me))
      if (me != 'collector')
        expect_true(rel(e$sd, sa[[me]]$sd) < 1e-12, info = paste(nm, me, 'sd'))
      else
        expect_true(all(is.na(e$sd)), info = nm)
      expect_identical(e$sites, seq_len(N))
    }

    e <- species_accumulation(x, 'rarefaction', cpus = cpus)
    expect_identical(e$individuals, as.integer(sa$rarefaction$individuals), info = nm)
    expect_true(rel(e$richness, sa$rarefaction$richness) < 1e-12, info = nm)
    expect_true(rel(e$sd, sa$rarefaction$sd) < 1e-9, info = nm)

    for (g in c('jack1', 'chao', 'jack2', 'boot')) {
      e <- species_accumulation(x, conditioned = FALSE, gamma = g, cpus = cpus)
      expect_true(rel(e$sd, sa[[paste0('uncond_', g)]]$sd) < 1e-12, info = paste(nm, g))
      expect_identical(attr(e, 'gamma'), if (g == 'chao') 'chao2' else g)
    }

    e <- species_accumulation(x, 'random', permutations = r$perms, cpus = cpus)
    expect_true(rel(e$richness, r$random$richness) < 1e-13, info = nm)
    expect_true(rel(e$sd, r$random$sd) < 1e-12, info = nm)
    expect_identical(attr(e, 'richness_perm'), t(r$random$perm), info = nm)
    expect_identical(attr(e, 'n_perm'), 20L)

    for (small in c(TRUE, FALSE)) {
      v <- r$specpool[[if (small) 'small' else 'large']]
      p <- species_pool(x, small_sample = small, cpus = cpus)
      expect_true(rel(
        unlist(p[c('observed', 'chao2', 'chao2_se', 'jack1', 'jack2', 'boot', 'boot_se')]),
        v[c('Species', 'chao', 'chao.se', 'jack1', 'jack2', 'boot', 'boot.se')] ) < 1e-12, info = nm)
      expect_identical(p$n_sites, as.integer(v[['n']]))
      # vegan subtracts Q1 / N where the jackknife variance has Q1^2 / N.
      P  <- incid(x)
      Q1 <- sum(colSums(P) == 1)
      expect_true(rel(v[['jack1.se']]^2 - p$jack1_se^2, (Q1^2 - Q1) * (N - 1) / N^2) < 1e-12, info = nm)
    }

    est <- c(S = 'observed', chao = 'chao2', jack1 = 'jack1', jack2 = 'jack2', boot = 'boot')
    if (N >= 3) {
      pa <- species_pool_accumulation(x, permutations = r$perms, cpus = cpus)
      for (k in seq_along(est)) {
        z <- pa[pa$estimator == est[[k]], ]
        expect_identical(z$sites, 3:N)
        expect_true(rel(z$mean, r$poolaccum$means[, k + 1]) < 1e-12, info = paste(nm, est[[k]]))
        s <- r$poolaccum$summary[[names(est)[[k]]]]
        if (!is.null(s))
          expect_true(rel(as.matrix(z[, c('mean', 'lower', 'upper', 'sd')]), s[, 2:5]) < 1e-12,
                      info = paste(nm, est[[k]]))
      }
    }
    else {
      expect_warning(pa <- species_pool_accumulation(x, permutations = r$perms, cpus = cpus), 'Fewer')
      expect_identical(nrow(pa), 0L)
    }

    if (all(x %% 1 == 0)) {
      ea  <- species_pool_accumulation(x, permutations = r$perms, abundance = TRUE, cpus = cpus)
      est <- c(S = 'observed', chao = 'chao1', ace = 'ace')
      for (k in seq_along(est)) {
        z <- ea[ea$estimator == est[[k]], ]
        expect_identical(z$sites, seq_len(N))
        expect_true(rel(z$mean, r$estaccumR$means[, k + 1]) < 1e-12, info = paste(nm, est[[k]]))
        s <- r$estaccumR$summary[[names(est)[[k]]]]
        if (!is.null(s))
          expect_true(rel(as.matrix(z[, c('mean', 'lower', 'upper', 'sd')]), s[, 2:5]) < 1e-12,
                      info = paste(nm, est[[k]]))
      }
    }
  }

  # specpool(pool = ).
  p <- species_pool(fx$tables$dune, groups = fx$management, cpus = cpus)
  v <- fx$pool_groups
  expect_identical(as.character(p$group), rownames(v))
  expect_true(rel(
    as.matrix(p[, c('observed', 'chao2', 'chao2_se', 'jack1', 'jack2', 'boot', 'boot_se', 'n_sites')]),
    as.matrix(v[, c('Species', 'chao', 'chao.se', 'jack1', 'jack2', 'boot', 'boot.se', 'n')]) ) < 1e-12)



  # Against iNEXT and SpadeR (both print 3 decimals). ====

  for (nm in names(fx$tables)) {
    x  <- fx$tables[[nm]]
    r  <- fx$ref[[nm]]
    p  <- species_pool(x, cpus = cpus)
    Q1 <- sum(colSums(x > 0) == 1)

    if (!is.null(r$inext$asy))
      expect_true(rel(p$chao2, r$inext$asy) < 1e-12, info = nm)
    i <- r$inext$chao
    expect_true(abs(p$chao2 - i[[2]]) <= 5e-4 + 1e-9, info = nm)
    if (Q1 >= 2)
      expect_true(max(abs(unlist(p[c('chao2_se', 'chao2_lower', 'chao2_upper')]) - i[3:5])) <= 5e-4 + 1e-9, info = nm)

    s <- r$spade
    if (!is.null(s)) {
      if (Q1 >= 2)
        expect_true(max(abs(unlist(p[c('chao2', 'chao2_se', 'chao2_lower', 'chao2_upper')]) - s[1, ])) <= 5e-4 + 1e-9, info = nm)
      expect_true(abs(p$ice - s[3, 1]) <= 5e-4 + 1e-9, info = nm)
      if (Q1 >= 2)
        expect_true(max(abs(unlist(p[c('ice_se', 'ice_lower', 'ice_upper')]) - s[3, 2:4])) <= 5e-4 + 1e-9, info = nm)
      expect_true(max(abs(c(p$jack1, p$jack2) - s[4:5, 1])) <= 5e-4 + 1e-9, info = nm)
      bc <- species_pool(x, bias_corrected = TRUE, cpus = cpus)
      expect_true(abs(bc$chao2 - s[2, 1]) <= 5e-4 + 1e-9, info = nm)
      # SpadeR's approximate variance for the bias-corrected form.
      if (Q1 >= 2 && sum(colSums(x > 0) == 2) > 0)
        expect_true(abs(bc$chao2_se / s[2, 2] - 1) < 0.01, info = nm)
    }
  }



  # Identities. ====

  sim <- fx$tables$sim
  dune <- fx$tables$dune

  # The conditional sd without pairs equals vegan's double sum.
  for (x in list(sim, dune, fx$tables$q2zero)) {
    e <- species_accumulation(x, cpus = cpus)
    expect_true(rel(e$sd, cond_sd_pairs(x)) < 1e-12)
    expect_identical(e$sd[[nrow(x)]], 0)
    expect_identical(e$richness[[nrow(x)]], as.double(sum(colSums(x) > 0)))
  }

  # The exact curve is the mean over all orders.
  x5 <- sim[c(1, 5, 9, 14, 30), ]
  perms <- as.matrix(expand.grid(rep(list(1:5), 5)))
  perms <- perms[apply(perms, 1, function (v) length(unique(v)) == 5), ]
  expect_identical(nrow(perms), 120L)
  expect_true(rel(
    species_accumulation(x5, 'random', permutations = perms, cpus = cpus)$richness,
    species_accumulation(x5, cpus = cpus)$richness ) < 1e-13)

  # The given order is the collector's.
  expect_identical(
    species_accumulation(sim, 'random', permutations = matrix(seq_len(60), 1), cpus = cpus)$richness,
    species_accumulation(sim, 'collector', cpus = cpus)$richness )

  # The exact curve's formula, and Coleman's.
  P <- incid(sim); Y <- colSums(P)
  expect_true(rel(species_accumulation(sim, cpus = cpus)$richness,
                  vapply(1:60, function (m) sum(1 - absent(60, Y, m)), 0)) < 1e-12)
  expect_true(rel(species_accumulation(sim, 'coleman', cpus = cpus)$richness,
                  vapply(1:60, function (m) sum(1 - (1 - m / 60)^Y), 0)) < 1e-12)

  # The bootstrap's variance, split by class and co-occurring pairs.
  for (x in list(sim, dune, fx$tables$bci, fx$tables$n2)) {
    p <- species_pool(x, cpus = cpus)
    expect_true(rel(p$boot_se^2, boot_var_pairs(x)) < 1e-12)
  }

  # ICE's and the bias-corrected Chao2's standard errors: the delta method.
  x2 <- matrix(0, 10, 20)   # every feature in two samples: gamma^2 = 0
  for (j in 1:20) x2[c(j %% 10 + 1, (j + 3) %% 10 + 1), j] <- 1
  expect_identical(species_pool(x2, cpus = cpus)$ice, 20)
  for (x in list(sim, dune, fx$tables$bci, x2)) {
    N <- nrow(x); Q <- tabulate(colSums(x > 0), N)
    p <- species_pool(x, cpus = cpus)
    expect_true(rel(p$ice, ice_ref(Q, N)) < 1e-12)
    expect_true(abs(p$ice_se - delta_se(function (q) ice_ref(q, N), Q)) < 1e-6)
    b <- species_pool(x, bias_corrected = TRUE, cpus = cpus)
    expect_true(rel(b$chao2, chao_bc_ref(Q, N)) < 1e-12)
    expect_true(abs(b$chao2_se - delta_se(function (q) chao_bc_ref(q, N), Q)) < 1e-6)
  }
  # ICE with another cutoff, and with no infrequent features.
  N <- 60; Q <- tabulate(colSums(sim > 0), N)
  expect_true(rel(species_pool(sim, cutoff = 4, cpus = cpus)$ice, ice_ref(Q, N, 4)) < 1e-12)
  expect_true(abs(species_pool(sim, cutoff = 4, cpus = cpus)$ice_se -
                  delta_se(function (q) ice_ref(q, N, 4), Q)) < 1e-6)
  z <- species_pool(fx$tables$q12zero, cutoff = 2, cpus = cpus)
  expect_identical(c(z$ice, z$ice_se, z$ice_lower, z$ice_upper), c(3, 0, 3, 3))

  # The log-linear interval.
  p <- species_pool(dune, conf_level = 0.9, cpus = cpus)
  f0 <- p$chao2 - p$observed
  K  <- exp(stats::qnorm(0.95) * sqrt(log(1 + p$chao2_se^2 / f0^2)))
  expect_true(rel(c(p$chao2_lower, p$chao2_upper), p$observed + c(f0 / K, f0 * K)) < 1e-14)
  expect_identical(attr(p, 'conf_level'), 0.9)

  # The rarefaction method is rarefaction_curve() of the pooled reads.
  e  <- species_accumulation(sim, 'rarefaction', cpus = cpus)
  rc <- rarefaction_curve(matrix(colSums(sim), 1), depths = unique(e$individuals), cpus = cpus)
  i  <- match(e$individuals, rc$depth)
  expect_identical(e$richness, rc$value[i])
  expect_identical(e$sd, rc$sd[i])
  # Too few reads for one per sample: 0 at depth 0.
  few <- matrix(0, 6, 2); few[1, 1] <- 1; few[2, 2] <- 1
  e <- species_accumulation(few, 'rarefaction', cpus = cpus)
  expect_identical(e$individuals, c(0L, 1L, 1L, 1L, 2L, 2L))
  expect_identical(e$richness[[1]], 0)
  expect_identical(e$sd[[1]], 0)

  # Each order's pool estimates are species_pool() of its first m samples.
  ord <- c(7, 3, 22, 41, 1, 13, 60, 18, 5, 33)
  pm  <- matrix(c(ord, setdiff(seq_len(60), ord)), 1)
  for (bc in c(FALSE, TRUE)) for (small in c(TRUE, FALSE)) {
    pa <- species_pool_accumulation(sim, permutations = pm, min_sites = 2, bias_corrected = bc,
                                    small_sample = small, cpus = cpus)
    for (m in 2:10) {
      p <- species_pool(sim[ord[seq_len(m)], ], bias_corrected = bc, small_sample = small, cpus = cpus)
      z <- pa[pa$sites == m, ]
      expect_true(rel(z$mean, unlist(p[c('observed', 'chao2', 'jack1', 'jack2', 'boot', 'ice')])) < 1e-13,
                  info = paste(m, bc, small))
    }
    expect_true(all(is.na(pa$sd)))
  }
  # With one sample, the estimators are NA.
  pa <- species_pool_accumulation(sim, permutations = pm, min_sites = 1, cpus = cpus)
  z  <- pa[pa$sites == 1, ]
  expect_identical(z$mean[[1]], as.double(sum(sim[7, ] > 0)))
  expect_true(all(is.na(z$mean[-1])))

  # The abundance estimators are chao1() and ace() of the pooled reads.
  for (bc in c(TRUE, FALSE)) {
    ea <- species_pool_accumulation(sim, permutations = pm, abundance = TRUE, bias_corrected = bc, cpus = cpus)
    for (m in c(1, 2, 5, 10)) {
      pooled <- matrix(colSums(sim[ord[seq_len(m)], , drop = FALSE]), 1)
      z <- ea[ea$sites == m, ]
      expect_equal(z$mean, c(observed(pooled), chao1(pooled, bias_corrected = bc), ace(pooled)),
                   tolerance = 1e-14, info = paste(m, bc))
    }
  }
  ea <- species_pool_accumulation(sim, permutations = pm, abundance = TRUE, cutoff = 3, cpus = cpus)
  pooled <- matrix(colSums(sim[ord[1:4], ]), 1)
  expect_equal(ea$mean[ea$sites == 4 & ea$estimator == 'ace'], ace(pooled, cutoff = 3), tolerance = 1e-14)
  # Defaults follow vegan: Chao1 bias-corrected, Chao2 classic.
  expect_identical(
    species_pool_accumulation(sim, permutations = pm, abundance = TRUE, cpus = cpus),
    species_pool_accumulation(sim, permutations = pm, abundance = TRUE, bias_corrected = TRUE, min_sites = 1, cpus = cpus) )
  expect_identical(
    species_pool_accumulation(sim, permutations = pm, cpus = cpus),
    species_pool_accumulation(sim, permutations = pm, bias_corrected = FALSE, min_sites = 3, cpus = cpus) )

  # Random orders: the summary's quantiles are R's type 7.
  pa <- species_pool_accumulation(sim, permutations = 30, conf_level = 0.8, cpus = cpus)
  sa <- species_accumulation(sim, 'random', permutations = 30, cpus = cpus)
  z  <- pa[pa$estimator == 'observed', ]
  rp <- attr(sa, 'richness_perm')
  expect_true(rel(z$mean, colMeans(rp)[3:60]) < 1e-14)
  expect_true(rel(z$sd, apply(rp, 2, stats::sd)[3:60]) < 1e-13)
  q <- apply(rp, 2, stats::quantile, probs = c(0.1, 0.9), names = FALSE)
  expect_true(rel(c(z$lower, z$upper), c(q[1, 3:60], q[2, 3:60])) < 1e-14)
  expect_true(rel(sa$richness, colMeans(rp)) < 1e-14)
  expect_identical(dim(rp), c(30L, 60L))



  # Groups. ====

  grp <- rep(c('b', 'a', NA, 'c'), length.out = 60)
  g_of <- function (lv) sim[which(grp == lv), , drop = FALSE]
  for (me in c('exact', 'random', 'collector', 'coleman', 'rarefaction')) {
    e <- species_accumulation(sim, me, groups = grp, permutations = 25, seed = 4, cpus = cpus)
    expect_identical(levels(e$group), c('a', 'b', 'c'))
    expect_identical(attr(e, 'n_sites'), c(a = 15L, b = 15L, c = 15L))
    for (lv in c('a', 'b', 'c')) {
      one <- species_accumulation(g_of(lv), me, permutations = 25, seed = 4, cpus = cpus)
      z   <- e[e$group == lv, ]
      rownames(z) <- NULL
      expect_identical(z$richness, one$richness, info = paste(me, lv))
      expect_identical(z$sd, one$sd, info = paste(me, lv))
      if (me == 'random')
        expect_identical(attr(e, 'richness_perm')[[lv]], attr(one, 'richness_perm'))
    }
  }
  e <- species_accumulation(sim, conditioned = FALSE, gamma = 'ice', groups = grp, cpus = cpus)
  expect_identical(e$sd[e$group == 'c'],
                   species_accumulation(g_of('c'), conditioned = FALSE, gamma = 'ice', cpus = cpus)$sd)

  p <- species_pool(sim, groups = grp, cpus = cpus)
  for (lv in c('a', 'b', 'c'))
    expect_identical(unlist(p[p$group == lv, -1]), unlist(species_pool(g_of(lv), cpus = cpus)))

  meta <- data.frame(arm = grp, row.names = paste0('S', 1:60))
  simn <- sim; rownames(simn) <- paste0('S', 1:60)
  pa <- species_pool_accumulation(simn, 'arm', meta[60:1, , drop = FALSE], permutations = 12, seed = 9, cpus = cpus)
  for (lv in c('a', 'c')) {
    one <- species_pool_accumulation(g_of(lv), permutations = 12, seed = 9, cpus = cpus)
    z   <- pa[pa$group == lv, -1]
    expect_identical(as.list(z), as.list(one)[names(z)], info = lv)
  }
  ea <- species_pool_accumulation(simn, 'arm', meta, permutations = 5, abundance = TRUE, cpus = cpus)
  expect_identical(nlevels(ea$estimator), 3L)
  expect_identical(nrow(ea), 3L * 3L * 15L)

  # The same orders for both functions, with the same seed.
  rp <- attr(species_accumulation(sim, 'random', permutations = 7, seed = 2, cpus = cpus), 'richness_perm')
  pa <- species_pool_accumulation(sim, permutations = 7, seed = 2, min_sites = 1, cpus = cpus)
  expect_true(rel(pa$mean[pa$estimator == 'observed'], colMeans(rp)) < 1e-14)



  # Determinism, seeds and table types. ====

  big <- Matrix::rsparsematrix(150, 900, density = 0.05, rand.x = function (k) stats::rpois(k, 2) + 1)
  bigd <- as.matrix(big)
  grp2 <- rep(1:3, 50)
  runs <- list(
    function (c) species_accumulation(big, cpus = c),
    function (c) species_accumulation(big, 'random', permutations = 50, cpus = c),
    function (c) species_accumulation(big, 'random', groups = grp2, permutations = 30, cpus = c),
    function (c) species_pool(big, groups = grp2, cpus = c),
    function (c) species_pool(big, cpus = c),
    function (c) species_pool_accumulation(big, permutations = 40, cpus = c),
    function (c) species_pool_accumulation(big, permutations = 40, abundance = TRUE, cpus = c) )
  for (k in seq_along(runs)) {
    r1 <- runs[[k]](1L)
    expect_identical(r1, runs[[k]](2L), info = k)
    expect_identical(r1, runs[[k]](4L), info = k)
  }

  a <- species_accumulation(sim, 'random', permutations = 10, seed = 1, cpus = cpus)
  expect_identical(a, species_accumulation(sim, 'random', permutations = 10, seed = 1, cpus = cpus))
  expect_false(identical(a$richness, species_accumulation(sim, 'random', permutations = 10, seed = 2, cpus = cpus)$richness))

  for (me in c('exact', 'random', 'rarefaction')) {
    d <- species_accumulation(bigd, me, permutations = 10, cpus = cpus)
    expect_identical(d, species_accumulation(big, me, permutations = 10, cpus = cpus), info = me)
    expect_identical(d, species_accumulation(slam::as.simple_triplet_matrix(bigd), me, permutations = 10, cpus = cpus), info = me)
    expect_identical(d, species_accumulation(t(bigd), me, permutations = 10, margin = 2, cpus = cpus), info = me)
  }
  expect_identical(species_pool(bigd, cpus = cpus), species_pool(big, cpus = cpus))
  expect_identical(species_pool(sim > 0, cpus = cpus), species_pool(sim, cpus = cpus))



  # Edge cases. ====

  # One sample: a one-point curve; no pool estimates.
  one <- sim[1, , drop = FALSE]
  e <- species_accumulation(one, cpus = cpus)
  expect_identical(c(e$richness, e$sd), c(sum(one > 0), 0))
  e <- species_accumulation(one, conditioned = FALSE, cpus = cpus)
  expect_identical(e$sd, 0)
  expect_warning(p <- species_pool(one, cpus = cpus), 'One sample: no pool estimates')
  expect_true(all(is.na(unlist(p[-(1:2)]))))
  expect_identical(p$observed, as.double(sum(one > 0)))
  expect_warning(
    p <- species_pool(sim[1:3, ], groups = c('x', 'y', 'y'), cpus = cpus),
    "1 group of one sample \\('x'\\)" )
  expect_true(is.na(p$chao2[[1]]) && !is.na(p$chao2[[2]]))
  expect_warning(z <- species_pool_accumulation(sim[1:2, ], cpus = cpus), 'Fewer than `min_sites` \\(3\\)')
  expect_identical(nrow(z), 0L)
  expect_identical(levels(z$estimator), c('observed', 'chao2', 'jack1', 'jack2', 'boot', 'ice'))
  expect_warning(
    z <- species_pool_accumulation(sim[1:5, ], groups = c(1, 1, 2, 2, 2), cpus = cpus),
    "1 group with fewer than `min_sites`" )
  expect_identical(unique(as.character(z$group)), '2')
  expect_warning(
    z <- species_pool_accumulation(sim[1:7, ], groups = c(1, 1, 2, 2, 3, 3, 3), cpus = cpus),
    "2 groups with fewer than `min_sites`" )
  expect_warning(
    p <- species_pool(sim[1:3, ], groups = c('x', 'y', 'z'), cpus = cpus),
    "3 groups of one sample" )

  # Factors, data without row names, slam tables of integers.
  f <- factor(grp, levels = c('c', 'b', 'a', 'unused'))
  p <- species_pool(sim, groups = f, cpus = cpus)
  expect_identical(levels(p$group), c('c', 'b', 'a'))
  expect_identical(p$chao2, species_pool(sim, groups = grp, cpus = cpus)$chao2[3:1])
  p2 <- species_pool(sim, groups = 'arm', data = data.frame(arm = grp), cpus = cpus)
  expect_identical(p2$chao2, p$chao2[3:1])
  expect_error(species_pool(sim, groups = 'arm', data = data.frame(arm = rep(NA, 60))),
               "`data` column 'arm' has no groups")
  si <- slam::as.simple_triplet_matrix(sim)
  si$v <- as.integer(si$v)
  expect_identical(species_accumulation(si, 'rarefaction', cpus = cpus),
                   species_accumulation(sim, 'rarefaction', cpus = cpus))

  # An empty sample counts; a feature in every sample adds nothing to the sd.
  e1 <- species_accumulation(sim[1:59, ], cpus = cpus)
  e2 <- species_accumulation(sim, cpus = cpus)
  expect_identical(nrow(e2), 60L)
  expect_identical(species_pool(sim, cpus = cpus)$n_sites, 60L)
  expect_false(isTRUE(all.equal(e1$richness, e2$richness[1:59])))
  every <- matrix(1, 4, 3)
  e <- species_accumulation(every, cpus = cpus)
  expect_identical(c(e$richness, e$sd), c(rep(3, 4), rep(0, 4)))
  expect_identical(unlist(species_pool(every, cpus = cpus)[c('chao2', 'chao2_se', 'jack1', 'jack1_se', 'boot_se', 'ice_se')]),
                   c(chao2 = 3, chao2_se = 0, jack1 = 3, jack1_se = 0, boot_se = 0, ice_se = 0))
  # One feature; no features at all.
  p <- species_pool(matrix(c(1, 0, 2), 3, 1), cpus = cpus)
  expect_true(rel(p$boot_se^2, boot_var_pairs(matrix(c(1, 0, 2), 3, 1))) < 1e-14)
  p <- species_pool(matrix(0, 3, 2), cpus = cpus)
  expect_identical(unlist(p[c('observed', 'chao2', 'jack1', 'jack2', 'boot', 'ice')]),
                   c(observed = 0, chao2 = 0, jack1 = 0, jack2 = 0, boot = 0, ice = 0))
  e <- species_accumulation(matrix(0, 3, 2), 'random', permutations = 3, cpus = cpus)
  expect_identical(e$richness, c(0, 0, 0))
  e <- species_accumulation(matrix(0, 3, 2), 'rarefaction', cpus = cpus)
  expect_identical(c(e$richness, e$individuals), c(0, 0, 0, 0, 0, 0))

  # Q1 = 0: the Chao2 interval is the estimate.
  p <- species_pool(fx$tables$q1zero, cpus = cpus)
  expect_identical(c(p$chao2_se, p$chao2_lower, p$chao2_upper), c(0, 4, 4))

  # One order: no sd.
  e <- species_accumulation(sim, 'random', permutations = 1, cpus = cpus)
  expect_true(all(is.na(e$sd)))
  expect_identical(sa_plot_labels(e)$sub, 'Random (1 order)')

  # NaN ACE (every rare feature a singleton) gives NA summaries.
  ea <- species_pool_accumulation(matrix(c(1, 0, 0, 1, 0, 1), 3), permutations = 4, abundance = TRUE, cpus = cpus)
  expect_true(all(is.na(unlist(ea[ea$estimator == 'ace' & ea$sites < 3, c('mean', 'sd', 'lower', 'upper')]))))
  # vegan's NaN for a negative unconditional variance.
  e <- species_accumulation(fx$tables$q1zero, conditioned = FALSE, gamma = 'jack2', cpus = cpus)
  expect_true(all(is.nan(e$sd)))



  # Errors. ====

  expect_error(species_accumulation(sim, 'nope'), '`method` must be one of "exact", "random", "collector", "coleman", "rarefaction"')
  expect_error(species_accumulation(sim, 'r'), '`method` must be one of')
  expect_identical(attr(species_accumulation(sim, 'RAND', permutations = 2), 'accumulator'), 'random')
  expect_error(species_accumulation(sim, gamma = 'x'), '`gamma` must be one of "jack1", "jack2", "chao2", "boot", "ice"')
  expect_error(species_accumulation(sim, conditioned = NA), '`conditioned` must be TRUE or FALSE')
  expect_error(species_accumulation(sim, 'random', permutations = 0), 'at least 1')
  expect_error(species_accumulation(sim, 'random', permutations = matrix(1:3, 1)), 'must have 60 columns')
  expect_error(species_accumulation(sim, 'random', groups = grp, permutations = matrix(1:60, 1)), 'needs `groups = NULL`')
  expect_error(species_pool_accumulation(sim, groups = grp, permutations = matrix(1:60, 1)), 'needs `groups = NULL`')
  expect_error(species_pool_accumulation(sim, permutations = 0), 'at least 1')
  expect_error(species_accumulation(sim + 0.5, 'rarefaction'), 'whole numbers')
  expect_error(species_pool_accumulation(sim + 0.5, abundance = TRUE), 'whole numbers')
  expect_identical(nrow(species_pool_accumulation(sim + 0.5, permutations = 2)), 6L * 58L)
  expect_error(species_pool(-sim), 'negative')
  sna <- sim; sna[1, 1] <- NA
  expect_error(species_pool(sna), 'missing values')
  expect_error(species_pool(matrix('a', 2, 2)), 'numeric')
  expect_error(species_pool(sim, groups = rep(NA, 60)), 'has no groups')
  expect_error(species_pool(simn, groups = 'arm', data = meta[, 1]), 'data.frame')
  expect_error(species_pool(simn, groups = 'nope', data = meta), 'column')
  expect_error(species_pool(sim, small_sample = 1), '`small_sample` must be TRUE or FALSE')
  expect_error(species_pool(sim, bias_corrected = 'yes'), '`bias_corrected` must be TRUE or FALSE')
  expect_error(species_pool(sim, cutoff = 0), '`cutoff` must be a whole number of at least 1')
  expect_error(species_pool(sim, conf_level = 1), '`conf_level`')
  expect_error(species_pool_accumulation(sim, min_sites = 0), '`min_sites` must be NULL or a whole number')
  expect_error(species_pool_accumulation(sim, abundance = 'no'), '`abundance` must be TRUE or FALSE')
  expect_error(species_accumulation(sim, seed = 1.5), '`seed`')



  # Printing and plotting. ====

  e <- species_accumulation(sim, groups = grp, cpus = cpus)
  out <- utils::capture.output(print(e))
  expect_true(any(grepl('Species accumulation', out)))
  out <- utils::capture.output(print(species_pool(sim, cpus = cpus)))
  expect_true(any(grepl('Species pool estimates', out)))
  pa <- species_pool_accumulation(simn, 'arm', meta, permutations = 5, cpus = cpus)
  out <- utils::capture.output(print(pa))
  expect_true(any(grepl('Accumulated species pool estimates', out)))
  expect_identical(attr(e, 'method'), 'species_accumulation')
  expect_identical(attr(e, 'conditioned'), TRUE)
  expect_null(attr(e, 'gamma'))

  labs <- function (me) sa_plot_labels(species_accumulation(sim, me, permutations = 5, cpus = cpus))
  expect_identical(labs('exact'), list(
    main = 'Species Accumulation Curve', sub = 'Exact (expected over all orders)',
    xlab = 'Samples', ylab = 'Features' ))
  expect_identical(labs('random')$sub, 'Random (5 orders)')
  expect_identical(labs('collector')$sub, 'Collector')
  expect_identical(labs('coleman')$sub, 'Coleman')
  expect_identical(labs('rarefaction')$sub, 'Rarefaction of pooled reads')
  expect_null(sa_plot_labels(data.frame())$sub)

  grDevices::pdf(NULL)
  r1 <- species_accumulation(sim, 'random', groups = grp, permutations = 5, cpus = cpus)
  expect_identical(plot(e), e)
  expect_identical(plot(e, ci = 0, col = 1:3, legend = NULL, main = 'x'), e)
  expect_identical(plot(r1, type = 'box', group = 'c'), r1)
  expect_identical(plot(r1, type = 'box', group = 2, col = 'red'), r1)
  r0 <- species_accumulation(sim, 'random', permutations = 5, cpus = cpus)
  expect_identical(plot(r0, type = 'boxplot'), r0)
  expect_identical(plot(species_accumulation(one, cpus = cpus)), species_accumulation(one, cpus = cpus))
  expect_identical(plot(species_accumulation(sim, 'collector', cpus = cpus)), species_accumulation(sim, 'collector', cpus = cpus))
  expect_identical(plot(pa), pa)
  expect_identical(plot(pa, group = 'c', estimators = c('chao2', 'ice'), col = 2:3), pa)
  pa1 <- species_pool_accumulation(sim, permutations = 3, min_sites = 60, cpus = cpus)
  expect_identical(plot(pa1), pa1)
  expect_error(plot(e, type = 'boxplot'), 'needs `method = "random"`')
  expect_error(plot(e, ci = -1), '`ci`')
  expect_error(plot(e, type = 'pie'), '`type`')
  expect_error(plot(r1, type = 'box', group = 'z'), '`group` must be one of "a", "b", "c"')
  expect_error(plot(e[0, ]), 'no rows')
  expect_error(plot(pa, estimators = 'chao1'), '`estimators` must be some of')
  expect_error(plot(z <- suppressWarnings(species_pool_accumulation(sim[1:2, ], cpus = cpus))), 'no rows')
  grDevices::dev.off()

#})
