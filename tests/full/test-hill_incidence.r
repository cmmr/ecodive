#test_that("hill extrapolation of incidence data", {

  # hill_extrapolation(incidence = TRUE) and hill_standardize(incidence =
  # TRUE): point estimates against iNEXT 3.0.2's iNEXT(), estimateD() and
  # DataInfo() with datatype = 'incidence_freq'; the bootstrap's standard
  # errors exactly, given iNEXT's own draws, and by distribution with
  # ecodive's draws; identities with the abundance code,
  # species_accumulation() and species_pool(); determinism; edge cases,
  # errors, printing and plotting.
  # Fixtures: data-raw/expected/hill_incidence.r.

  exit_if_not(requireNamespace("Matrix", quietly = TRUE))

  fx   <- readRDS('expected/hill_incidence.rds')
  cpus <- 2L

  # Relative difference, against max(|y|, 1e-300); equal infinities count
  # as no difference.
  rel <- function (x, y) {
    d <- ifelse(is.infinite(x) & x == y, 0, abs(x - y) / pmax(abs(y), 1e-300))
    if (length(d)) max(d) else 0
  }

  # A samples x features table (and each sample's group) with the incidence
  # frequencies of `freq` (iNEXT's incidence_freq vectors: T, then the
  # Y_i): feature i is in Y_i of its group's T samples, spread out, with
  # counts other than 1 (only presence matters).
  build <- function (freq) {
    D   <- max(lengths(freq)) - 1L
    tab <- list(); grp <- character(0)
    for (g in names(freq)) {
      T <- freq[[g]][[1]]; Y <- freq[[g]][-1]
      m <- matrix(0, T, D)
      for (i in seq_along(Y)) if (Y[[i]] > 0)
        m[((7L * i + seq_len(Y[[i]])) %% T) + 1L, i] <- 1 + (i %% 3)
      tab[[g]] <- m
      grp <- c(grp, rep(g, T))
    }
    x <- do.call(rbind, tab)
    dimnames(x) <- list(sprintf('u%04d', seq_len(nrow(x))), sprintf('f%04d', seq_len(D)))
    list(x = x, groups = grp)
  }



  # Point estimates against iNEXT(). ====

  tabs <- lapply(fx$freq, build)

  for (nm in names(fx$freq)) {
    b   <- tabs[[nm]]
    he  <- hill_extrapolation(b$x, incidence = TRUE, groups = b$groups, n_boot = 0, cpus = cpus)
    ref <- fx$curves[[nm]]
    s   <- he$size
    expect_identical(names(s), c('group', 'q', 'units', 'method', 'estimate', 'lower', 'upper', 'coverage', 'coverage_lower', 'coverage_upper'))
    expect_true(isTRUE(attr(he, 'incidence')))

    # The same numbers of units (iNEXT's knots, with T for n), group by group.
    expect_identical(
      sort(paste(s$group, s$q, s$units)), sort(paste(ref$group, ref$q, ref$units)), info = nm )
    i <- match(paste(ref$group, ref$q, ref$units), paste(s$group, s$q, s$units))
    s <- s[i, ]
    expect_identical(s$method, ref$method, info = nm)
    expect_true(rel(s$estimate, ref$qD) < 1e-10, info = nm)
    expect_true(max(abs(s$coverage - ref$SC)) < 1e-10, info = nm)
    q1x <- ref$q == 1 & ref$method == 'extrapolation'
    expect_true(rel(s$estimate[q1x], ref$qD[q1x]) < 1e-10, info = nm)

    # Asymptotes and observed values. iNEXT's Simpson asymptote for
    # incidence data is (1 - 1/T) U^2 / sum Y (Y - 1) to within its own
    # numerical error (up to 2e-7 here), and large but finite where every
    # feature is in one unit, where ecodive's is Inf.
    a  <- fx$asy[[nm]]
    ha <- he$asymptotic[match(paste(a$group, a$q), paste(he$asymptotic$group, he$asymptotic$q)), ]
    expect_true(rel(ha$observed, a$observed) < 1e-10, info = nm)
    expect_true(rel(ha$estimate[a$q < 2], a$estimate[a$q < 2]) < 1e-10, info = nm)
    fin <- a$q == 2 & is.finite(ha$estimate)
    expect_true(rel(ha$estimate[fin], a$estimate[fin]) < 1e-6, info = nm)
    inf <- a$q == 2 & !is.finite(ha$estimate)
    expect_true(all(a$estimate[inf] > 1e6), info = nm)

    # DataInfo (whose coverage is rounded to 4 digits).
    di <- fx$info[[nm]]
    hi <- he$info[match(di$group, he$info$group), ]
    expect_identical(names(he$info), c('group', 'units', 'incidences', 's_obs', 'coverage', paste0('Q', 1:10)))
    expect_identical(hi$units, as.double(di$T), info = nm)
    expect_identical(hi$incidences, as.double(di$U), info = nm)
    expect_identical(hi$s_obs, as.double(di$s_obs), info = nm)
    expect_identical(unname(as.matrix(hi[paste0('Q', 1:10)])), unname(as.matrix(di[paste0('Q', 1:10)])) + 0, info = nm)
    expect_identical(round(hi$coverage, 4), di$SC, info = nm)

    # By coverage: iNEXT's units come from a numerical search (about 1e-5
    # off), so the rows whose coverage is a level of ours, away from flat
    # stretches.
    cv <- he$coverage
    rc <- fx$cov[[nm]]
    expect_identical(names(cv), c('group', 'q', 'coverage', 'units', 'method', 'estimate', 'lower', 'upper'))
    n_checked <- 0
    for (r in seq_len(nrow(rc))) {
      w <- which(cv$group == rc$group[r] & cv$q == rc$q[r] & abs(cv$coverage - rc$SC[r]) < 1e-9)
      if (length(w) != 1) next
      sr <- ref$qD[ref$group == rc$group[r] & ref$q == rc$q[r] & ref$units == rc$units[r]]
      if (length(sr) == 1 && abs(sr / rc$qD[r] - 1) > 1e-4) next
      if (rc$method[r] != 'rarefaction')
        expect_true(rel(cv$estimate[w], rc$qD[r]) < 1e-10, info = paste(nm, r))
      else if (abs(cv$units[w] - rc$units[r]) < 1e-3)
        expect_true(rel(cv$estimate[w], rc$qD[r]) < 1e-4, info = paste(nm, r))
      n_checked <- n_checked + 1
    }
    expect_true(n_checked > nrow(rc) / 2, info = nm)
  }

  # incidence_raw and incidence_freq give iNEXT the same curves.
  expect_true(fx$raw_equal)



  # estimateD(). ====

  ed <- fx$estd
  for (tb in unique(ed$table)) {
    b <- tabs[[tb]]
    for (given in c(FALSE, TRUE)) {

      e <- ed[ed$table == tb & ed$base == 'size' & ed$given == given, ]
      for (lv in unique(e$units)) {
        hs <- hill_standardize(b$x, incidence = TRUE, groups = b$groups, depth = lv, n_boot = 0, cpus = cpus)
        r  <- e[e$units == lv, ]
        v  <- unclass(hs)[cbind(match(r$group, rownames(hs)), r$q + 1)]
        expect_true(rel(v, r$qD) < 1e-10, info = paste(tb, lv))
        expect_true(max(abs(attr(hs, 'coverage')[r$group] - r$SC)) < 1e-10, info = paste(tb, lv))
        expect_identical(unname(attr(hs, 'method')[r$group]), r$method, info = paste(tb, lv))
        expect_identical(unname(attr(hs, 'units')[r$group]), r$units)
        expect_identical(attr(hs, 'base'), 'units')
      }

      e <- ed[ed$table == tb & ed$base == 'coverage' & ed$given == given, ]
      if (!given) {
        # The default level: the smallest coverage at twice the groups' T
        # (iNEXT's SC column carries its search's error, about 1e-7 here).
        hs <- hill_standardize(b$x, incidence = TRUE, groups = b$groups, n_boot = 0, cpus = cpus)
        h2 <- hill_extrapolation(b$x, incidence = TRUE, groups = b$groups, q = 0, n_boot = 0, cpus = cpus)$size
        T2 <- 2 * vapply(fx$freq[[tb]], `[[`, 0, 1)
        expect_identical(attr(hs, 'level'), min(h2$coverage[h2$units == T2[h2$group]]), info = tb)
        expect_true(max(abs(attr(hs, 'level') - e$SC)) < 1e-6, info = tb)
        expect_identical(attr(hs, 'base'), 'coverage')
      }
      for (lv in if (given) c(0.8, 0.95, 0.99, 1) else attr(hs, 'level')) {
        hs <- hill_standardize(b$x, incidence = TRUE, groups = b$groups, coverage = lv, n_boot = 0, cpus = cpus)
        r  <- e[if (given) abs(e$SC - lv) < 1e-6 | (lv == 1 & !is.finite(e$units)) else TRUE, ]
        r  <- r[sapply(seq_len(nrow(r)), function (i) {
          d <- attr(hs, 'units')[[r$group[i]]]
          (is.infinite(d) && is.infinite(r$units[i])) || (is.finite(d) && is.finite(r$units[i]) && abs(d - r$units[i]) < 1e-3)
        }), , drop = FALSE]
        if (nrow(r) == 0) next
        v   <- unclass(hs)[cbind(match(r$group, rownames(hs)), r$q + 1)]
        ext <- r$method != 'rarefaction'
        q2a <- r$q == 2 & is.infinite(r$units)  # the Simpson asymptote: see above
        expect_true(rel(v[ext & !q2a], r$qD[ext & !q2a]) < 1e-10, info = paste(tb, lv))
        expect_true(rel(v[q2a], r$qD[q2a]) < 1e-6, info = paste(tb, lv))
        if (any(!ext)) expect_true(rel(v[!ext], r$qD[!ext]) < 1e-5, info = paste(tb, lv))
      }
    }

    # At iNEXT's own (fractional) numbers of units, the straight line between
    # whole numbers reproduces its estimates exactly.
    e   <- ed[ed$table == tb & ed$base == 'coverage' & is.finite(ed$units) & ed$method == 'rarefaction', ]
    lev <- sort(unique(b$groups))
    for (g in unique(e$group)) {
      r  <- e[e$group == g, ]
      sz <- lapply(lev, function (k) if (k == g) sort(unique(r$units)) else numeric(0))
      em <- lapply(lev, function (k) numeric(0))
      res <- ecodive:::hx_run(b$x, 1L, sz, em, em, 0:2, 0L, 0L, cpus, grp = match(b$groups, lev) - 1L)
      i   <- match(r$units, sort(unique(r$units)))
      expect_true(rel(res$size[cbind(i, r$q + 1)], r$qD) < 1e-10, info = paste(tb, g))
      expect_true(max(abs(res$size[i, 4] - r$SC)) < 1e-10, info = paste(tb, g))
    }
  }



  # The bootstrap with iNEXT's own draws: exact standard errors. ====

  bt <- fx$boot
  b  <- build(fx$freq$ant['h1500m'])
  sz <- as.double(bt$sizes)
  em <- list(numeric(0))
  g0 <- rep(0L, nrow(b$x))

  # The assemblage: detected features and ceiling(Q0) undetected ones.
  Y  <- fx$freq$ant$h1500m[-1]; T <- fx$freq$ant$h1500m[[1]]
  Q1 <- sum(Y == 1); Q2 <- sum(Y == 2)
  expect_equal(length(bt$p), sum(Y > 0) + ceiling((T - 1) / T * Q1^2 / (2 * Q2)))

  r1 <- ecodive:::hx_run(b$x, 1L, list(sz), list(rep(NA_real_, length(sz))), list(sz), 0:2, 200L, 0L, cpus, boot = list(bt$draws1), grp = g0)
  bs <- bt$size
  for (q in 0:2) {
    k  <- which(bs$q == q)
    se <- r1$size_sd[match(bs$units[k], sz), q + 1]
    expect_true(rel(se, bs$se[k]) < 1e-10, info = q)
  }
  k <- which(bs$q == 0 & !bs$sc_clipped)
  expect_true(rel(r1$size_sd[match(bs$units[k], sz), 4], bs$sc_se[k]) < 1e-10)

  # At fixed coverage, each replicate solves for its own number of units.
  bc <- bt$coverage[bt$coverage$units > 1, ]
  lv <- unique(bc$SC)
  rc <- ecodive:::hx_run(b$x, 1L, em, list(lv), list(rep(NA_real_, length(lv))), 0:2, 200L, 0L, cpus, boot = list(bt$draws1), grp = g0)
  expect_true(rel(rc$cov_sd[cbind(match(bc$SC, lv), bc$q + 1)], bc$se) < 1e-4)

  # The asymptotes, from the next 100 draws (iNEXT's Simpson asymptote
  # carries its numerical error into its SE).
  r2 <- ecodive:::hx_run(b$x, 1L, em, em, em, 0:2, 100L, 0L, cpus, boot = list(bt$draws2), grp = g0)
  expect_true(rel(r2$asy_sd[1, 1:2], bt$asy_se[1:2]) < 1e-10)
  expect_true(rel(r2$asy_sd[1, 3], bt$asy_se[3]) < 1e-5)

  # estimateD(): at 100 units exactly; at coverage 0.95 to iNEXT's search.
  re <- ecodive:::hx_run(b$x, 1L, list(100), em, em, 0:2, 60L, 0L, cpus, boot = list(bt$draws_e), grp = g0)
  expect_true(rel(re$size_sd[1, 1:3], bt$estd_size_se) < 1e-10)
  re <- ecodive:::hx_run(b$x, 1L, em, list(0.95), list(NA_real_), 0:2, 60L, 0L, cpus, boot = list(bt$draws_e), grp = g0)
  expect_true(rel(re$cov_sd[1, ], bt$estd_cov_se) < 1e-4)

  # Standard errors by distribution: ecodive's draws (independent binomials)
  # against iNEXT's, both from 2,000 replicates (for the asymptotes,
  # iNEXT's from 20 runs of 100).
  he  <- hill_extrapolation(b$x, incidence = TRUE, depths = c(100, 400), n_boot = 2000, seed = 5, cpus = cpus)
  ref <- fx$se2000
  expect_true(rel(he$asymptotic$se, ref$asy$se) < 0.1)
  h   <- he$size[match(paste(ref$size$q, ref$size$units), paste(he$size$q, he$size$units)), ]
  expect_true(rel((h$upper - h$estimate) / stats::qnorm(0.975), ref$size$se) < 0.1)
  expect_identical(he$size$group[1], 'all')

  # The intervals: estimate +- z se, lower limits stopping at 0 (the
  # asymptotic richness's at the observed richness), coverage's at 0 and 1.
  b  <- tabs$sim
  he <- hill_extrapolation(b$x, incidence = TRUE, groups = b$groups, n_boot = 30, conf_level = 0.9, seed = 2, cpus = cpus)
  z  <- stats::qnorm(0.95)
  s  <- he$size
  se <- (s$upper - s$estimate) / z
  expect_true(all(is.finite(se)))
  expect_true(max(abs(s$lower - pmax(0, s$estimate - z * se))) < 1e-10)
  a  <- he$asymptotic
  expect_true(max(abs(a$upper - (a$estimate + z * a$se))) < 1e-10)
  expect_true(all(a$lower[a$q == 0] >= a$observed[a$q == 0]))
  expect_true(all(s$coverage_upper <= 1 & s$coverage_lower >= 0))

  # A tiny group whose replicates can hold no incidences at all (each has
  # probability (2/3)^3): those count as no diversity and no coverage.
  tiny <- rbind(a = c(2, 0), b = c(0, 0), c = c(0, 0))
  ht   <- hill_extrapolation(tiny, incidence = TRUE, n_boot = 40, cpus = cpus)
  expect_true(all(is.finite(ht$size$upper)) && all(ht$size$lower >= 0))
  expect_true(all(ht$size$coverage_lower >= 0 & ht$size$coverage_upper <= 1))



  # Identities. ====

  # Incidence data with one feature per sampling unit (T = U) is abundance
  # data with each unit an observation: the same results.
  x  <- c(5, 3, 3, 2, 1, 1, 1, 1, 7, 2)
  ab <- matrix(x, 1, dimnames = list('one', paste0('f', seq_along(x))))
  un <- matrix(0, sum(x), length(x), dimnames = list(NULL, colnames(ab)))
  un[cbind(seq_len(sum(x)), rep(seq_along(x), x))] <- 1
  ha <- hill_extrapolation(ab, n_boot = 0, cpus = cpus)
  hi <- hill_extrapolation(un, incidence = TRUE, groups = rep('one', sum(x)), n_boot = 0, cpus = cpus)
  for (tb in c('size', 'coverage', 'asymptotic')) {
    u <- hi[[tb]]; names(u) <- names(ha[[tb]])
    expect_equal(u, ha[[tb]], tolerance = 1e-14, info = tb)
  }
  expect_identical(
    unclass(hill_standardize(un, incidence = TRUE, groups = rep('one', sum(x)), coverage = 0.9, n_boot = 0))[1, ],
    unclass(hill_standardize(ab, coverage = 0.9, n_boot = 0))[1, ] )

  # The q = 0 curve is species_accumulation()'s exact curve, and the q = 0
  # asymptote species_pool()'s Chao2 (classic, with (T - 1)/T).
  b  <- tabs$sim
  he <- hill_extrapolation(b$x, incidence = TRUE, groups = b$groups, depths = 1:20, max_depth = 20, q = 0, n_boot = 0, cpus = cpus)
  sa <- species_accumulation(b$x, groups = b$groups, cpus = cpus)
  i  <- match(paste(he$size$group, he$size$units), paste(sa$group, sa$sites))
  expect_false(anyNA(i))
  expect_true(rel(he$size$estimate, sa$richness[i]) < 1e-14)
  sp <- species_pool(b$x, groups = b$groups, cpus = cpus)
  expect_true(rel(he$asymptotic$estimate, sp$chao2[match(he$asymptotic$group, sp$group)]) < 1e-12)

  # One sampling unit holds U / T features on average (q = 0, 1, 2 alike).
  he <- hill_extrapolation(b$x, incidence = TRUE, groups = b$groups, depths = 1, n_boot = 0, cpus = cpus)
  r1 <- he$size[he$size$units == 1, ]
  ui <- he$info$incidences / he$info$units
  expect_equal(r1$estimate, rep(ui, each = 3), tolerance = 1e-12)

  # Ant data, h50m: Chao et al. (2014)'s Example 2 (T = 599, U = 5,976,
  # 227 species, Q1 = 49, Q2 = 23).
  ha <- hill_extrapolation(tabs$ant$x, incidence = TRUE, groups = tabs$ant$groups, n_boot = 0, cpus = cpus)
  i  <- ha$info[ha$info$group == 'h50m', ]
  expect_identical(c(i$units, i$incidences, i$s_obs, i$Q1, i$Q2), c(599, 5976, 227, 49, 23))
  expect_identical(round(i$coverage, 4), 0.9918)



  # Determinism, table types, groups. ====

  b  <- tabs$sim
  h1 <- hill_extrapolation(b$x, incidence = TRUE, groups = b$groups, n_boot = 20, seed = 4, cpus = 1L)
  for (cp in c(2L, 4L)) expect_identical(hill_extrapolation(b$x, incidence = TRUE, groups = b$groups, n_boot = 20, seed = 4, cpus = cp), h1, info = cp)
  expect_false(identical(hill_extrapolation(b$x, incidence = TRUE, groups = b$groups, n_boot = 20, seed = 5, cpus = 2L)$size$upper, h1$size$upper))
  s1 <- hill_standardize(b$x, incidence = TRUE, groups = b$groups, n_boot = 20, seed = 4, cpus = 1L)
  for (cp in c(2L, 4L)) expect_identical(hill_standardize(b$x, incidence = TRUE, groups = b$groups, n_boot = 20, seed = 4, cpus = cp), s1, info = cp)

  # Sparse and dense; margin = 2; groups from `data`; presence only.
  expect_identical(hill_extrapolation(Matrix::Matrix(b$x, sparse = TRUE), incidence = TRUE, groups = b$groups, n_boot = 20, seed = 4, cpus = cpus), h1)
  expect_identical(hill_extrapolation(t(b$x), margin = 2L, incidence = TRUE, groups = b$groups, n_boot = 20, seed = 4, cpus = cpus), h1)
  md <- data.frame(site = b$groups, row.names = rownames(b$x))
  expect_identical(hill_extrapolation(b$x, incidence = TRUE, groups = 'site', data = md, n_boot = 20, seed = 4, cpus = cpus), h1)
  expect_identical(hill_extrapolation((b$x > 0) * 0.5, incidence = TRUE, groups = b$groups, n_boot = 20, seed = 4, cpus = cpus), h1)
  expect_identical(hill_standardize(Matrix::Matrix(b$x, sparse = TRUE), incidence = TRUE, groups = b$groups, n_boot = 20, seed = 4, cpus = cpus), s1)

  # Groups: factor levels in order (unused ones dropped); NA groups left
  # out; NULL is one group of every sample.
  f  <- factor(b$groups, levels = c('c', 'zz', 'a', 'b'))
  hf <- hill_extrapolation(b$x, incidence = TRUE, groups = f, n_boot = 0, cpus = cpus)
  expect_identical(hf$info$group, c('c', 'a', 'b'))
  ga <- ifelse(b$groups == 'a', 'a', NA)
  hn <- hill_extrapolation(b$x, incidence = TRUE, groups = ga, n_boot = 0, cpus = cpus)
  ho <- hill_extrapolation(b$x[b$groups == 'a', ], incidence = TRUE, n_boot = 0, cpus = cpus)
  expect_identical(hn$size$estimate, ho$size$estimate)
  expect_identical(ho$info$group, 'all')

  # An empty sample inside a group is a sampling unit with no incidences.
  xe <- rbind(b$x[b$groups == 'a', ], empty = 0)
  he <- hill_extrapolation(xe, incidence = TRUE, n_boot = 0, cpus = cpus)
  fr <- c(21, colSums(b$x[b$groups == 'a', ] > 0))
  hf <- hill_extrapolation(build(list(all = fr))$x, incidence = TRUE, n_boot = 0, cpus = cpus)
  expect_identical(he$info$units, 21)
  expect_equal(he$size, hf$size, tolerance = 1e-14)



  # Edge cases. ====

  # T = 2 (iNEXT fails there): the formulas hold.
  x2 <- rbind(c(1, 1, 0, 1), c(1, 0, 1, 0))   # Y = 2, 1, 1, 1: Q1 = 3, Q2 = 1
  he <- hill_extrapolation(x2, incidence = TRUE, n_boot = 0, cpus = cpus)
  a  <- he$asymptotic
  expect_equal(a$estimate[1], 4 + (1 / 2) * 9 / 2, tolerance = 1e-14)          # Chao2
  expect_equal(a$estimate[3], (1 - 1 / 2) * 25 / 2, tolerance = 1e-14)         # (1 - 1/T) U^2 / sum Y(Y - 1)
  expect_equal(he$size$estimate[he$size$units == 1], rep(5 / 2, 3), tolerance = 1e-14)
  expect_equal(he$info$coverage, 1 - 3 / 5 * (3 / (3 + 2)), tolerance = 1e-14)

  # A group of one sample: the observed values only, with a warning.
  x1 <- rbind(b$x[1:3, ], b$x[4, , drop = FALSE])
  g1 <- c('a', 'a', 'a', 'z')
  expect_warning(he <- hill_extrapolation(x1, incidence = TRUE, groups = g1, n_boot = 5, cpus = cpus), "group of one sample \\('z'\\)")
  z1 <- he$size[he$size$group == 'z', ]
  expect_identical(unique(z1$units), 1)
  expect_identical(z1$method, rep('observed', 3))
  expect_equal(z1$estimate[1], sum(b$x[4, ] > 0))
  expect_true(all(is.na(z1$coverage)) && all(is.na(z1$lower)))
  expect_false(any(he$coverage$group == 'z'))
  za <- he$asymptotic[he$asymptotic$group == 'z', ]
  expect_true(all(is.na(za$estimate)) && all(is.finite(za$observed)))
  expect_true(is.na(he$info$coverage[he$info$group == 'z']))
  expect_warning(hs <- hill_standardize(x1, incidence = TRUE, groups = g1, n_boot = 0, cpus = cpus), 'one sample')
  expect_true(all(is.na(hs['z', ])) && all(is.finite(hs['a', ])))

  # A group with no incidences: no estimates, with a warning.
  x0 <- rbind(b$x[1:3, ], 0, 0)
  g0 <- c('a', 'a', 'a', 'e', 'e')
  expect_warning(he <- hill_extrapolation(x0, incidence = TRUE, groups = g0, n_boot = 5, cpus = cpus), "no incidences \\('e'\\)")
  expect_false(any(he$size$group == 'e'))
  expect_true(all(is.na(he$asymptotic$estimate[he$asymptotic$group == 'e'])))
  expect_identical(he$info$units[he$info$group == 'e'], 2)
  expect_warning(hs <- hill_standardize(x0, incidence = TRUE, groups = g0, depth = 2, n_boot = 0, cpus = cpus), 'no incidences')
  expect_true(all(is.na(hs['e', ])))

  # Several such groups, and no group with estimates at all.
  x3 <- rbind(b$x[1:2, ], 0, 0, b$x[3, , drop = FALSE], b$x[4, , drop = FALSE])
  ws <- character(0)
  he <- withCallingHandlers(
    hill_extrapolation(x3, incidence = TRUE, groups = c('a', 'a', 'c', 'c', 'd', 'e'), n_boot = 0, cpus = cpus),
    warning = function (w) { ws <<- c(ws, conditionMessage(w)); invokeRestart('muffleWarning') } )
  expect_identical(length(ws), 2L)
  expect_true(grepl("^1 group with no incidences \\('c'\\)", ws[[1]]))
  expect_true(grepl("^2 groups of one sample \\('d', 'e'\\)", ws[[2]]))
  expect_identical(sort(unique(he$size$group)), c('a', 'd', 'e'))
  expect_warning(he <- hill_extrapolation(matrix(0, 4, 3), incidence = TRUE, groups = c(1, 1, 2, 2), n_boot = 3, cpus = cpus), '2 groups with no incidences')
  expect_identical(c(nrow(he$size), nrow(he$coverage)), c(0L, 0L))
  expect_true(all(is.na(he$asymptotic$estimate)))
  expect_identical(he$info$units, c(2, 2))

  # Every feature in one unit: an infinite Simpson asymptote.
  he <- hill_extrapolation(diag(3), incidence = TRUE, n_boot = 0, cpus = cpus)
  expect_identical(he$asymptotic$estimate[3], Inf)



  # Errors. ====

  b <- tabs$edge
  expect_error(hill_extrapolation(b$x, groups = b$groups), 'only with `incidence = TRUE`')
  expect_error(hill_standardize(b$x, data = data.frame(a = 1)), 'only with `incidence = TRUE`')
  expect_error(hill_extrapolation(b$x, incidence = NA), '`incidence` must be TRUE or FALSE')
  expect_error(hill_extrapolation(b$x, incidence = 'yes'), '`incidence` must be TRUE or FALSE')
  expect_error(hill_extrapolation(b$x, incidence = TRUE, groups = rep(NA, nrow(b$x))), 'no groups')
  expect_error(hill_extrapolation(-b$x, incidence = TRUE), 'negative')



  # hill_standardize(), alpha_test(), printing and plotting. ====

  b  <- tabs$ant
  hs <- hill_standardize(b$x, incidence = TRUE, groups = b$groups, depth = 100, n_boot = 10, cpus = cpus)
  expect_true(inherits(hs, 'ecodive_hill_standardize') && is.matrix(hs))
  expect_identical(rownames(hs), sort(unique(b$groups)))
  expect_identical(colnames(hs), c('q0', 'q1', 'q2'))
  expect_true(isTRUE(attr(hs, 'incidence')))
  expect_null(attr(hs, 'depth'))
  expect_identical(attr(hs, 'level'), 100)
  expect_true(is.matrix(attr(hs, 'lower')))
  out <- capture.output(print(hs))
  expect_true(any(grepl('5 groups', out)) && any(grepl('at 100 sampling units', out)))
  expect_true(any(grepl('at 1 sampling unit$', capture.output(print(
    hill_standardize(b$x, incidence = TRUE, groups = b$groups, depth = 1, n_boot = 0, cpus = cpus) )))))
  hc <- hill_standardize(b$x, incidence = TRUE, groups = b$groups, n_boot = 0, cpus = cpus)
  expect_true(any(grepl('at coverage', capture.output(print(hc)))))

  # alpha_test() takes it, one row per group.
  elev <- c(h1070m = 1070, h1500m = 1500, h2000m = 2000, h500m = 500, h50m = 50)[rownames(hs)]
  at <- alpha_test(hs, 'cor', groups = elev)
  expect_true(inherits(at, 'data.frame') || inherits(at, 'ecodive_test') || is.list(at))

  he  <- hill_extrapolation(b$x, incidence = TRUE, groups = b$groups, n_boot = 5, cpus = cpus)
  out <- capture.output(print(he))
  expect_true(any(grepl('incidence data', out)) && any(grepl('5 groups', out)))
  expect_identical(ecodive:::hx_plot_labels('depth', 0, 0.95, TRUE, TRUE)$xlab, 'Number of sampling units')
  expect_identical(ecodive:::hx_plot_labels('depth', 0, 0.95, TRUE, FALSE)$xlab, 'Depth')
  grDevices::pdf(NULL)
  for (ty in c('depth', 'completeness', 'coverage'))
    expect_identical(plot(he, type = ty, q = 1, samples = c('h50m', 'h500m')), he)
  expect_identical(plot(he), he)
  grDevices::dev.off()

#})
