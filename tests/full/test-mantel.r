#test_that("mantel", {

  ex <- readRDS('expected/mantel.rds')
  x  <- ex$x
  n  <- attr(x, 'Size')



  # Same statistics as vegan::mantel(), given the same permutations: stored
  # results. Every permuted statistic, and so every
  # p-value, matches. (test-mantel_partial.r has mantel.partial()'s.) ====

  for (cs in ex$cases) {
    if (!is.null(cs$z)) next

    res <- mantel(x, ex[[cs$y]], method = cs$method, permutations = ex$perms, cpus = 1)

    info <- paste(cs$method, cs$y)
    expect_equal(res$statistic[["r"]], cs$statistic, tolerance = 1e-12, info = info)
    expect_identical(res$p_value, cs$signif, info = info)
    expect_equal(attr(res, 'r_perm'), cs$perm, tolerance = 1e-12, info = info)
  }



  # Result format. ====

  res <- mantel(x, ex$y, permutations = 99, cpus = 1)

  expect_identical(class(res), c('ecodive_mantel', 'ecodive_test'))
  expect_identical(names(res), c(
    'statistic', 'p_value', 'z', 'n_perm',
    'method', 'alternative', 'partial', 'n', 'permutation' ))
  expect_identical(names(res$statistic), 'r')
  expect_identical(res$method, 'pearson')
  expect_identical(res$alternative, 'greater')
  expect_false(res$partial)
  expect_identical(res$n, n)
  expect_identical(res$n_perm, 99L)
  expect_identical(res$permutation, 'free')
  expect_identical(attr(res, 'display')$title, 'Mantel test (Pearson)')
  expect_identical(length(attr(res, 'r_perm')), 99L)
  expect_true(res$p_value >= 1 / 100 && res$p_value <= 1)

  r_perm <- attr(res, 'r_perm')
  expect_equal(res$z, (res$statistic[["r"]] - mean(r_perm)) / sd(r_perm))

  res0 <- mantel(x, ex$y, permutations = 0)
  expect_identical(res0$p_value, NA_real_)
  expect_identical(res0$z, NA_real_)
  expect_identical(res0$n_perm, 0L)
  expect_identical(attr(res0, 'r_perm'), numeric(0))

  res <- mantel(x, ex$y, method = 'kendall', permutations = 9,
                strata = rep(1:2, n / 2), alternative = 'less')
  expect_identical(res$permutation, 'within strata')
  expect_identical(res$alternative, 'less')
  expect_identical(attr(res, 'display')$title, 'Mantel test (Kendall)')
  expect_identical(
    mantel(x, ex$y, permutations = ex$perms[1:3, ])$permutation,
    'supplied matrix' )

  details <- test_details.ecodive_mantel(res, 4)
  expect_true(is.character(details) && length(details) == 3)
  expect_true(any(grepl("Kendall's", details)))

  # The shared printout and data frame row.
  expect_stdout(print(res), 'Mantel test \\(Kendall\\)')
  expect_stdout(print(res), "Kendall's rank correlation tau-b")
  rs <- mantel(x, ex$y, method = 'spearman', alternative = 'two.sided', permutations = 9)
  expect_stdout(print(rs), "Spearman's rank correlation rho")
  expect_stdout(print(rs), 'two-sided (|r| is larger than by chance)', fixed = TRUE)
  row <- as.data.frame(res)
  expect_identical(row$test, 'mantel')
  expect_identical(row$stat_name, 'r')
  expect_identical(row$statistic, res$statistic[['r']])
  expect_identical(row$p_value, res$p_value)



  # The statistic is stats::cor() of the distances, for every method, with
  # and without ties (dist(age) is heavily tied). ====

  for (method in c('pearson', 'spearman', 'kendall')) {
    for (y in list(ex$y, ex$a)) {
      expect_equal(
        mantel(x, y, method = method, permutations = 0)$statistic[["r"]],
        stats::cor(as.vector(x), as.vector(y), method = method),
        tolerance = 1e-12, info = method )
    }
  }

  # Kendall, both counting paths: a target with more than 4096 distinct
  # values (merge sort), and an x with ties within its tie groups.
  set.seed(2)
  m  <- 100
  xb <- dist(round(rnorm(m), 1))      # many ties
  yb <- dist(rnorm(m))                # no ties
  zb <- dist(sample(1:4, m, TRUE))    # few values
  for (pair in list(list(xb, yb), list(yb, xb), list(xb, zb), list(yb, zb))) {
    expect_equal(
      mantel(pair[[1]], pair[[2]], method = 'kendall', permutations = 0)$statistic[["r"]],
      stats::cor(as.vector(pair[[1]]), as.vector(pair[[2]]), method = 'kendall'),
      tolerance = 1e-12 )
  }



  # Each permutation relabels dm's samples, as in vegan. ====

  set.seed(3)
  perms <- t(replicate(5, sample(n)))
  dmx   <- as.matrix(x)

  for (method in c('pearson', 'spearman', 'kendall')) {
    res <- mantel(x, ex$a, method = method, permutations = perms, cpus = 1)
    ref <- apply(perms, 1, function (p)
      stats::cor(as.vector(stats::as.dist(dmx[p, p])), as.vector(ex$a), method = method))
    expect_equal(attr(res, 'r_perm'), ref, tolerance = 1e-12, info = method)
  }

  # The identity gives back the observed statistic.
  res <- mantel(x, ex$y, permutations = matrix(seq_len(n), 2, n, byrow = TRUE))
  expect_equal(attr(res, 'r_perm'), rep(res$statistic[["r"]], 2), tolerance = 1e-14)
  expect_identical(res$p_value, 1)



  # P-values for each alternative. ====

  eps <- sqrt(.Machine$double.eps)
  for (alt in c('greater', 'less', 'two.sided')) {
    res <- mantel(x, ex$y, permutations = 49, alternative = alt, cpus = 1)
    rp  <- attr(res, 'r_perm')
    hit <- switch(alt,
      greater   = rp >= res$statistic[["r"]] - eps,
      less      = rp <= res$statistic[["r"]] + eps,
      two.sided = abs(rp) >= abs(res$statistic[["r"]]) - eps )
    expect_identical(res$p_value, (sum(hit) + 1) / 50, info = alt)
  }



  # Reproducible: the same seed gives the same permutations, for any number
  # of threads. ====

  cpus <- c(1, 2, 3, 4)
  strata <- rep(1:3, length.out = n)

  for (method in c('pearson', 'spearman', 'kendall')) {
    res <- lapply(cpus, function (cp)
      mantel(x, ex$a, method = method, permutations = 199, strata = strata, cpus = cp))
    for (r in res[-1]) expect_identical(r, res[[1]], info = method)
  }

  a <- mantel(x, ex$y, permutations = 29, seed = 1)
  b <- mantel(x, ex$y, permutations = 29, seed = 1)
  d <- mantel(x, ex$y, permutations = 29, seed = 2)
  expect_identical(a, b)
  expect_false(identical(attr(a, 'r_perm'), attr(d, 'r_perm')))



  # Strata: samples are only shuffled within them. With y = 1 between
  # strata and 0 within, every within-strata permutation keeps the sum over
  # pairs, so every permuted statistic is the observed one. ====

  grp <- rep(c('A', 'B', 'C'), each = n / 3)
  ys  <- stats::as.dist(outer(grp, grp, "!=") * 1)
  res <- mantel(x, ys, permutations = 50, strata = grp)
  expect_equal(attr(res, 'r_perm'), rep(res$statistic[["r"]], 50), tolerance = 1e-12)

  free <- mantel(x, ys, permutations = 50)
  expect_true(stats::sd(attr(free, 'r_perm')) > 0)

  # Named strata are matched to the samples.
  labs <- attr(x, 'Labels')
  res2 <- mantel(x, ys, permutations = 50, strata = rev(stats::setNames(grp, labs)))
  expect_identical(res2, res)



  # Inputs: matched by sample name; numeric vectors; matrices. ====

  y   <- ex$y
  ym  <- as.matrix(y)
  shf <- sample(n)

  ref <- mantel(x, y, permutations = 19)
  expect_identical(mantel(x, ym, permutations = 19), ref)
  expect_identical(mantel(x, stats::as.dist(ym[shf, shf]), permutations = 19), ref)
  # dm's order is the one permuted: y follows it.
  expect_identical(
    mantel(as.matrix(x)[shf, shf], y, permutations = 19),
    mantel(as.matrix(x)[shf, shf], ym[shf, shf], permutations = 19) )

  # A numeric vector: its absolute differences, as dist() computes them.
  age <- stats::setNames(seq_len(n) %% 7 + 0.5, labs)
  ref <- mantel(x, stats::dist(age), permutations = 19)
  expect_identical(mantel(x, age, permutations = 19), ref)
  expect_identical(mantel(x, rev(age), permutations = 19), ref)
  expect_identical(mantel(x, unname(age), permutations = 19), ref)



  # `data`: y and strata as its column names, with rows matched to
  # the samples by name (extra rows ignored). ====

  meta <- data.frame(
    row.names = labs,
    age = seq_len(n) %% 7 + 0.5,
    ph  = round(seq_len(n) / 3, 1) %% 2,
    blk = rep(1:3, length.out = n),
    grp = rep(c('a', 'b'), length.out = n),
    stringsAsFactors = FALSE )
  v <- function (col) stats::setNames(meta[[col]], labs)

  ref <- mantel(x, v('age'), permutations = 19)
  expect_identical(mantel(x, 'age', meta, permutations = 19), ref)

  extra <- data.frame(row.names = 'X', age = 99, ph = 0, blk = 1, grp = 'a')
  shuffled <- rbind(meta[rev(seq_len(n)), ], extra)
  expect_identical(mantel(x, 'age', data = shuffled, permutations = 19), ref)

  expect_identical(
    mantel(x, 'age', meta, strata = 'blk', permutations = 19),
    mantel(x, v('age'), strata = v('blk'), permutations = 19) )
  expect_identical(
    mantel(x, ex$y, meta, strata = meta$blk, permutations = 19),
    mantel(x, ex$y, strata = v('blk'), permutations = 19) )

  # Without row names, rows are in dm's order.
  expect_identical(mantel(x, 'age', data = `rownames<-`(meta, NULL), permutations = 19), ref)

  na_meta <- meta
  na_meta$age[[3]] <- NA
  expect_error(mantel(x, 'age'), '`y` names a column, but `data` is not given')
  expect_error(mantel(x, 'nope', meta), '`y` is not a column of `data`')
  expect_error(mantel(x, 'grp', meta), 'not numeric.*permanova')
  expect_error(mantel(x, 'age', na_meta), 'Missing values')
  expect_error(mantel(x, 'age', meta[-1, ]), 'no row in `data`')
  expect_error(mantel(x, 'age', list(age = 1)), '`data` must be a data.frame')
  expect_error(mantel(x), '`y` is required')



  # Errors and warnings. ====

  expect_error(mantel(x, 1:5), '`y` has 5 samples, but `dm` has 30')
  expect_error(mantel(x, c(age[-1], Z = 1)), '`y` has no samples named "S01"')
  expect_error(mantel(x, c(age[-(1:6)], Z1 = 1, Z2 = 1, Z3 = 1, Z4 = 1, Z5 = 1, Z6 = 1)),
               '"S01", "S02", "S03", "S04", "S05", and 1 more.', fixed = TRUE)
  expect_error(mantel(x, matrix(1:6, 2, 3)), '`y` must be a dist object')
  expect_error(mantel(x, c(NA, age[-1])), '`y` must not contain NA')
  # The partial test is mantel_partial(): mantel() has no `given`.
  expect_error(mantel(x, y, given = ex$z), 'unused argument')
  expect_error(mantel(stats::dist(1:2), stats::dist(1:2)), 'at least 3 samples')
  expect_error(mantel(x, y, method = 'foo'))
  expect_error(mantel(x, y, alternative = 'foo'))
  expect_error(mantel(x, y, permutations = -1), '`permutations` must be')
  expect_error(mantel(x, y, permutations = perms, strata = grp), 'not both')
  expect_error(mantel(x, y, strata = grp[-1]), 'has 29 values')
  expect_error(mantel(x, y, strata = c(NA, grp[-1])), 'must not contain NA')
  expect_error(mantel(x, y, seed = 1.5), '`seed`')
  expect_error(mantel(x, y, cpus = 0), '`cpus`')

  expect_warning(
    res <- mantel(x, stats::dist(rep(1, n)), permutations = 9),
    'same distance between every pair' )
  expect_identical(res$statistic[["r"]], NA_real_)
  expect_identical(res$p_value, NA_real_)
  expect_identical(attr(res, 'r_perm'), rep(NA_real_, 9))



  # -----------------------------------------------------------------------
  # Inputs at the edges: overflowing differences, duplicate names, tiny
  # distances, and Kendall's tau with more distinct distances than its
  # small-alphabet counter takes.
  # -----------------------------------------------------------------------

  set.seed(1)
  xy6 <- matrix(stats::runif(12), 6, dimnames = list(letters[1:6], NULL))
  dm6 <- stats::dist(xy6)
  expect_error(
    mantel(dm6, c(1e308, -1e308, 0, 1, 2, 3), permutations = 9),
    'The differences between values of `y` are too large' )
  m2 <- as.matrix(dm6)
  dimnames(m2) <- list(c('a', 'a', 'b', 'c', 'd', 'e'), c('a', 'a', 'b', 'c', 'd', 'e'))
  expect_error(mantel(m2, stats::setNames(1:6, letters[6:1]), permutations = 9), '`dm` has duplicate sample names')
  expect_error(
    mantel(dm6, stats::setNames(1:6, c('f', 'e', 'd', 'c', 'b', 'b')), permutations = 9),
    '`y` has duplicate sample names' )

  # Distances near the smallest doubles: scaled before their sum of squares
  # underflows.
  expect_equal(
    mantel(dm6 * 1e-150, stats::dist(1:6) * 1e-150, permutations = 9)$statistic,
    mantel(dm6, stats::dist(1:6), permutations = 9)$statistic, tolerance = 1e-12 )

  # 4,950 distinct distances among 100 samples.
  set.seed(2)
  big <- stats::dist(matrix(stats::runif(200), 100))
  yb  <- stats::dist(matrix(stats::runif(200), 100))
  kb  <- mantel(big, yb, method = 'kendall', permutations = 3, cpus = 1)
  expect_equal(kb$statistic[[1]], stats::cor(as.vector(big), as.vector(yb), method = 'kendall'), tolerance = 1e-12)
  expect_identical(mantel(big, yb, method = 'kendall', permutations = 3, cpus = 2), kb)

#})
