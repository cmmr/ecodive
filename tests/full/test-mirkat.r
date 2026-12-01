#test_that("mirkat", {

  ex     <- readRDS('expected/mirkat.rds')
  counts <- ex$counts
  meta   <- ex$meta
  n      <- nrow(counts)

  dms <- list(
    bray    = bray(counts),
    jaccard = jaccard(counts),
    euclid  = euclidean(sqrt(counts)) )

  meth_of <- function (m) if (m == 'moment') 'moment' else m



  # The same p-values as MiRKAT::MiRKAT(), for a continuous and a binary
  # outcome, with and without covariates, one kernel and three. ====
  #
  # 'davies': MiRKAT calls CompQuadForm::davies() with acc = 1e-6, so its
  # p-values are only that accurate; mirkat()'s are exact (see the mixture
  # tests below). 'moment': to rounding. 'permutation', and the permutation
  # omnibus test: MiRKAT's permutations, given as a matrix, give the same
  # p-values exactly.

  for (cs in ex$cases) {

    info <- paste(cs$groups, cs$covs, cs$method)
    tol  <- if (cs$method == 'davies') 1e-6 else 1e-10

    one <- mirkat(
      dms$bray, cs$groups, meta, formula = cs$formula, p_method = cs$method,
      permutations = ex$perms, cpus = 1 )
    expect_equal(one$p_value, cs$p_one, tolerance = tol, scale = 1, info = info)
    expect_identical(one$outcome, if (cs$groups == 'bmi') 'continuous' else 'binary', info = info)

    multi <- mirkat(
      dms, cs$groups, meta, formula = cs$formula, p_method = cs$method,
      permutations = ex$perms, cpus = 2 )
    expect_equal(multi$kernels$p_value, cs$p_kernels, tolerance = tol, scale = 1, info = info)
    expect_equal(multi$p_value, cs$p_omnibus, tolerance = 1e-12, scale = 1, info = info)
    expect_identical(multi$kernels$metric, names(dms), info = info)

    if (!is.null(cs$p_cauchy)) {
      ca <- mirkat(
        dms, cs$groups, meta, formula = cs$formula, p_method = cs$method,
        omnibus = 'cauchy', cpus = 1 )
      expect_equal(ca$p_value, cs$p_cauchy, tolerance = tol, scale = 1, info = info)
      expect_identical(ca$n_perm, 0L, info = info)
      expect_identical(ca$omnibus, 'cauchy', info = info)
    }
  }



  # The exact upper tail of a chi-squared mixture, P(sum_j w_j X_j > 0), as
  # CompQuadForm::imhof() at 1e-14 and davies() at acc = 1e-13 (where it
  # converges: it fails for several of these). ====

  for (mx in ex$mixtures) {
    p <- mirkat_qf(mx$w, mx$h)
    expect_equal(p, mx$imhof, tolerance = 1e-10, info = paste(mx$w, collapse = ' '))
    if (mx$davies <= 1)
      expect_equal(p, mx$davies, tolerance = 1e-9, info = paste(mx$w, collapse = ' '))
  }

  # Closed forms: X1 / X2 is F(1, 1), so P(w1 X1 - w2 X2 > 0) =
  # (2 / pi) atan(sqrt(w1 / w2)); and one weight of each sign with many
  # degrees of freedom is an F distribution.
  expect_equal(mirkat_qf(c(2, -1), c(1, 1)), 2 / pi * atan(sqrt(2)), tolerance = 1e-13)
  expect_equal(mirkat_qf(c(1, -3), c(1, 1)), 1 / 3, tolerance = 1e-13)
  expect_equal(mirkat_qf(c(1, -1e6), c(1, 1)), 2 / pi * atan(1e-3), tolerance = 1e-12)
  expect_equal(
    mirkat_qf(c(1, -0.2), c(4, 9)),
    stats::pf(0.2 * 9 / 4, 4, 9, lower.tail = FALSE), tolerance = 1e-13 )
  expect_equal(
    mirkat_qf(c(1, -50), c(3, 6)),
    stats::pf(50 * 6 / 3, 3, 6, lower.tail = FALSE), tolerance = 1e-11 )  # far tail, ~2e-5
  expect_equal(
    mirkat_qf(c(1, -400), c(10, 10)),
    stats::pf(400, 10, 10, lower.tail = FALSE), tolerance = 1e-10 )  # ~1e-11
  expect_equal(
    mirkat_qf(c(1, -1 / 400), c(10, 10)),
    stats::pf(1 / 400, 10, 10, lower.tail = FALSE), tolerance = 1e-13 ) # ~1 - 1e-11

  # Weights of one sign, and none.
  expect_identical(mirkat_qf(c(1, 2), c(1, 1)), 1)
  expect_identical(mirkat_qf(c(-1, -2), c(1, 3)), 0)
  expect_identical(mirkat_qf(numeric(0), numeric(0)), 1)



  # Liu, Tang & Zhang's approximation, as CompQuadForm::liu(). ====

  for (lv in ex$liu)
    for (i in seq_along(lv$q))
      expect_equal(mirkat_liu(lv$q[[i]], lv$lambda), lv$p[[i]], tolerance = 1e-12)
  expect_identical(mirkat_liu(1, numeric(0)), 1)



  # The statistic and the null distribution, computed in R from the
  # formulas. ====

  D  <- as.matrix(dms$bray)
  J  <- diag(n) - 1 / n
  G  <- -0.5 * J %*% D^2 %*% J
  eg <- eigen(G, symmetric = TRUE)
  K  <- eg$vectors %*% diag(pmax(eg$values, 0)) %*% t(eg$vectors)

  # Continuous, with age: Q = r'Kr / s2; the exact p-value is that of
  # sum_j (lambda_j - c) X_j > 0 over the n - d eigenvalues of PKP, with
  # c = r'Kr / r'r.
  Z  <- cbind(1, meta$age)
  P  <- diag(n) - Z %*% solve(crossprod(Z), t(Z))
  r  <- drop(P %*% meta$bmi)
  s2 <- sum(r^2) / (n - 2)
  qq <- drop(r %*% K %*% r)
  res <- mirkat(dms$bray, 'bmi', meta, formula = ~ age)
  expect_equal(res$statistic[['Q']], qq / s2, tolerance = 1e-10)
  lam <- eigen(P %*% K %*% P, symmetric = TRUE, only.values = TRUE)$values[1:(n - 2)]
  expect_equal(res$p_value, mirkat_qf(lam - qq / sum(r^2), rep(1, n - 2)), tolerance = 1e-10)

  # Liu's on the same eigenvalues, with the statistic Q.
  res <- mirkat(dms$bray, 'bmi', meta, formula = ~ age, p_method = 'liu')
  expect_equal(res$p_value, mirkat_liu(qq / s2, lam[lam > 1e-10 * lam[1]]), tolerance = 1e-10)

  # Binary, with age: Q = r'Kr with logistic residuals; the exact p-value
  # subtracts Q / n from the eigenvalues of P_w V^1/2 K V^1/2 P_w.
  yb  <- as.numeric(meta$sick == 'yes')
  fit <- stats::glm(yb ~ meta$age, family = stats::binomial())
  mu  <- fitted(fit)
  v   <- mu * (1 - mu)
  r   <- yb - mu
  Pw  <- diag(n) - sqrt(v) * Z %*% solve(t(Z) %*% (v * Z), t(Z * sqrt(v)))
  M   <- Pw %*% (sqrt(v) * t(sqrt(v) * K)) %*% Pw
  qq  <- drop(r %*% K %*% r)
  res <- mirkat(dms$bray, 'sick', meta, formula = ~ age)
  expect_equal(res$statistic[['Q']], qq, tolerance = 1e-8)
  nu  <- eigen(M, symmetric = TRUE, only.values = TRUE)$values[1:(n - 2)]
  expect_equal(res$p_value, mirkat_qf(nu - qq / n, rep(1, n - 2)), tolerance = 1e-8)
  res <- mirkat(dms$bray, 'sick', meta, formula = ~ age, p_method = 'liu')
  expect_equal(res$p_value, mirkat_liu(qq, nu[nu > 1e-10 * nu[1]]), tolerance = 1e-8)

  # Permuted statistics: r' K[p, p] r / s2, the identity first.
  res <- mirkat(dms$bray, 'bmi', meta, p_method = 'permutation', permutations = ex$perms[1:20, ])
  r   <- meta$bmi - mean(meta$bmi)
  s2  <- sum(r^2) / (n - 1)
  qp  <- apply(ex$perms[1:20, ], 1, function (p) drop(r %*% K[p, p] %*% r)) / s2
  expect_equal(attr(res, 'q_perm'), qp, tolerance = 1e-10)
  expect_equal(res$z, (res$statistic[['Q']] - mean(qp)) / sd(qp), tolerance = 1e-10)
  expect_identical(res$permutation, 'supplied matrix')



  # The outcome's type comes from `groups`. ====

  y  <- meta$sick == 'yes'
  p0 <- mirkat(dms$bray, y)$p_value
  expect_identical(mirkat(dms$bray, y)$outcome, 'binary')
  expect_equal(mirkat(dms$bray, ifelse(y, 'b', 'a'))$p_value, p0, tolerance = 1e-12)
  expect_equal(mirkat(dms$bray, factor(ifelse(y, 'b', 'a')))$p_value, p0, tolerance = 1e-12)
  expect_equal(mirkat(dms$bray, factor(ifelse(y, 'b', 'a'), c('b', 'a')))$p_value, p0, tolerance = 1e-12)
  expect_equal(mirkat(dms$bray, !y)$p_value, p0, tolerance = 1e-12)
  # Unused levels don't count.
  expect_equal(mirkat(dms$bray, factor(ifelse(y, 'b', 'a'), c('a', 'b', 'c')))$p_value, p0, tolerance = 1e-12)

  # A numeric 0/1 outcome is continuous.
  res <- mirkat(dms$bray, as.numeric(y))
  expect_identical(res$outcome, 'continuous')

  expect_error(mirkat(dms$bray, rep(c('a', 'b', 'c'), 10)), 'two categories')
  expect_error(mirkat(dms$bray, rep('a', 30)), 'two categories')
  expect_error(mirkat(dms$bray, rep(2, 30)), 'constant')
  expect_error(mirkat(dms$bray, as.complex(1:30)), 'must be numeric')
  expect_error(mirkat(dms$bray, c(Inf, 1:29)), 'finite')
  expect_error(mirkat(dms$bray, c(NA, 1:29)), 'NA')
  expect_error(mirkat(dms$bray), '`groups` is required')



  # dist_test(). ====

  expect_identical(
    no_display(dist_test(dms$bray, 'mirkat', 'bmi', meta, formula = ~ age)),
    no_display(mirkat(dms$bray, 'bmi', meta, formula = ~ age)) )
  expect_equal(
    dist_test(dms$bray, 'mirkat', 'sick', meta)$p_value,
    mirkat(dms$bray, 'sick', meta)$p_value )
  expect_error(dist_test(dms$bray, 'mirkat', rep(c('a', 'b', 'c'), 10)), 'has 3 categories')
  expect_error(dist_test(dms$bray, 'mirkat', 'x', data.frame(x = rep(c('a', 'b', 'c'), 10))), 'has 3 categories')
  expect_identical(match_dist_test('MiRKAT')$id, 'mirkat')
  expect_identical(match_dist_test('kernel association')$id, 'mirkat')
  expect_true('mirkat' %in% list_dist_tests(val = 'id', groups = 'numeric'))
  expect_true('mirkat' %in% list_dist_tests(val = 'id', groups = 'categorical'))



  # Several distance matrices: names, alignment by sample name, and
  # errors. ====

  un <- mirkat(unname(dms), 'bmi', meta, omnibus = 'cauchy')
  expect_identical(un$kernels$metric, c('bray', 'jaccard', 'euclidean'))
  un <- mirkat(list(as.matrix(dms$bray), as.matrix(dms$bray)), 'bmi', meta, omnibus = 'cauchy')
  expect_identical(un$kernels$metric, c('dm1', 'dm2'))
  expect_equal(un$kernels$p_value[[1]], un$kernels$p_value[[2]])

  o   <- rev(seq_len(n))
  shf <- as.dist(as.matrix(dms$jaccard)[o, o])
  a   <- mirkat(dms[1:2], 'bmi', meta, omnibus = 'cauchy')
  b   <- mirkat(list(bray = dms$bray, jaccard = shf), 'bmi', meta, omnibus = 'cauchy')
  expect_equal(b$kernels, a$kernels, tolerance = 1e-12)

  expect_error(mirkat(list(dms$bray, bray(counts[-1, ])), 'bmi', meta), 'same samples')
  bad <- shf
  attr(bad, 'Labels')[[1]] <- 'zzz'
  expect_error(mirkat(list(dms$bray, bad), 'bmi', meta), 'same samples')
  expect_error(mirkat(list(), 'bmi', meta), 'list of them')
  expect_error(mirkat('a', 'bmi', meta), 'list of them')

  # A matrix of distances is the same as a dist.
  expect_equal(
    mirkat(as.matrix(dms$bray), 'bmi', meta)$p_value,
    mirkat(dms$bray, 'bmi', meta)$p_value, tolerance = 1e-12 )



  # Permutations: identical for any number of threads, strata, and edge
  # cases. ====

  r1 <- mirkat(dms, 'bmi', meta, formula = ~ age, p_method = 'permutation', permutations = 99, cpus = 1)
  r2 <- mirkat(dms, 'bmi', meta, formula = ~ age, p_method = 'permutation', permutations = 99, cpus = 2)
  r4 <- mirkat(dms, 'bmi', meta, formula = ~ age, p_method = 'permutation', permutations = 99, cpus = 4)
  expect_identical(r1, r2)
  expect_identical(r1, r4)
  expect_identical(r1$permutation, 'free')
  expect_identical(length(attr(r1, 'min_p_perm')), 99L)
  expect_true(is.na(r1$z))

  s1 <- mirkat(dms$bray, 'sick', meta, p_method = 'permutation', strata = 'sex', permutations = 99, cpus = 1)
  s3 <- mirkat(dms$bray, 'sick', meta, p_method = 'permutation', strata = 'sex', permutations = 99, cpus = 3)
  expect_identical(s1, s3)
  expect_identical(s1$permutation, 'within strata')
  expect_error(
    mirkat(dms$bray, 'sick', meta, p_method = 'permutation', strata = 'sex', permutations = ex$perms),
    'not both' )

  # Different seeds, different permutations; the p-values agree with the
  # exact test statistically.
  e  <- mirkat(dms$bray, 'bmi', meta)$p_value
  pp <- mirkat(dms$bray, 'bmi', meta, p_method = 'permutation', permutations = 4999, seed = 3)$p_value
  expect_true(abs(pp - e) < 0.03)
  expect_false(identical(
    mirkat(dms$bray, 'bmi', meta, p_method = 'permutation', permutations = 99, seed = 1)$p_value,
    mirkat(dms$bray, 'bmi', meta, p_method = 'permutation', permutations = 99, seed = 2)$p_value ))

  # No permutations: NA.
  res <- mirkat(dms$bray, 'bmi', meta, p_method = 'permutation', permutations = 0)
  expect_true(is.na(res$p_value) && is.na(res$kernels$p_value))
  expect_identical(res$n_perm, 0L)
  res <- mirkat(dms, 'bmi', meta, permutations = 0)
  expect_true(is.na(res$p_value) && is.na(res$statistic[['min_p']]))
  expect_true(all(is.finite(res$kernels$p_value)))
  expect_null(res$permutation)



  # Edge cases. ====

  # Distances that are all zero: nothing to test, p = 1.
  z0 <- dms$bray * 0
  for (m in c('davies', 'liu', 'moment'))
    for (g in c('bmi', 'sick'))
      expect_identical(mirkat(z0, g, meta, p_method = m)$p_value, 1, info = paste(m, g))

  # Three samples: the smallest.
  res <- mirkat(bray(counts[1:3, ]), c(1, 2, 4))
  expect_true(res$p_value >= 0 && res$p_value <= 1)
  expect_error(mirkat(bray(counts[1:2, ]), c(1, 2)), 'at least 3')
  expect_error(mirkat(bray(counts[1:4, ]), c(1, 2, 4, 3), meta[1:4, ], formula = ~ age + sex), 'Too few samples')

  # Redundant covariates are dropped.
  meta2 <- transform(meta, age2 = 2 * age)
  expect_equal(
    mirkat(dms$bray, 'bmi', meta2, formula = ~ age + age2)$p_value,
    mirkat(dms$bray, 'bmi', meta2, formula = ~ age)$p_value, tolerance = 1e-12 )
  expect_identical(mirkat(dms$bray, 'bmi', meta2, formula = ~ age + age2)$n_covariates, 1L)

  # Groups completely separated by a covariate.
  sep <- data.frame(row.names = rownames(meta), g = rep(c('a', 'b'), each = 15), x = c(1:15, 31:45))
  expect_error(mirkat(dms$bray, 'g', sep, formula = ~ x), 'separated')

  expect_error(mirkat(dms$bray, meta$bmi, formula = ~ age), '`data` is required')
  expect_error(mirkat(dms$bray, 'bmi', meta, p_method = 'imhof'), "`p_method` must be 'davies'")
  expect_error(mirkat(dms, 'bmi', meta, omnibus = 'fisher'), "`omnibus` must be 'permutation'")



  # Results, printing and plots. ====

  res <- mirkat(dms$bray, 'bmi', meta, formula = ~ age)
  expect_inherits(res, c('ecodive_mirkat', 'ecodive_test'))
  expect_identical(
    attr(res, 'display')$title,
    'Microbiome Regression-based Kernel Association Test of Bray-Curtis Dissimilarity' )
  expect_identical(names(res$statistic), 'Q')
  expect_identical(res$n, n)
  expect_identical(res$n_covariates, 1L)
  expect_true(is.na(res$omnibus))
  expect_identical(nrow(res$kernels), 1L)
  expect_identical(as.data.frame(res)$test, 'mirkat')

  out <- capture.output(print(res))
  expect_true(any(grepl('^Q = .*, p = ', out)))
  expect_false(any(grepl('z = ', out)))
  expect_true(any(grepl('Outcome: continuous', out)))

  multi <- mirkat(dms, 'sick', meta, permutations = 99)
  expect_identical(attr(multi, 'display')$title, 'Microbiome Regression-based Kernel Association Test')
  out <- capture.output(print(multi))
  expect_true(any(grepl('min_p = ', out)))
  expect_true(any(grepl('Omnibus: minimum p-value', out)))
  expect_true(any(grepl('jaccard', out)))
  out <- capture.output(print(mirkat(dms, 'sick', meta, omnibus = 'cauchy', p_method = 'liu')))
  expect_true(any(grepl('Omnibus: Cauchy', out)))
  expect_true(any(grepl("Liu's approximation", out)))
  expect_true(any(grepl('logistic model', out)))
  # A p-value below 2.2e-16.
  tiny <- mirkat(bray(iris[, 1:2]), 'Petal.Length', iris)
  expect_true(tiny$p_value < 1e-16)
  out <- capture.output(print(tiny))
  expect_true(any(grepl('^Q = .*, p < 2.2e-16$', out)))
  grDevices::pdf(NULL)
  expect_identical(plot(tiny), tiny)
  grDevices::dev.off()
  out <- capture.output(print(mirkat(dms$bray, 'sick', meta, p_method = 'moment')))
  expect_true(any(grepl('moment matching', out)))
  out <- capture.output(print(mirkat(dms$bray, 'sick', meta, p_method = 'permutation', permutations = 9)))
  expect_true(any(grepl('z = ', out)))

  grDevices::pdf(NULL)
  expect_identical(plot(res), res)                    # one bar
  expect_identical(plot(multi), multi)                # bars and the omnibus line
  expect_identical(plot(multi, type = 'null'), multi)
  perm1 <- mirkat(dms$bray, 'bmi', meta, p_method = 'permutation', permutations = 49)
  expect_identical(plot(perm1), perm1)                # the null distribution
  expect_identical(plot(perm1, type = 'kernels'), perm1)
  expect_error(plot(res, type = 'null'), 'no permutations')
  expect_error(plot(res, type = 'groups'), '`type` must be')
  grDevices::dev.off()

#})
