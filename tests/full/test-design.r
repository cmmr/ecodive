#test_that("design", {

  # The shared model-design helpers: model_design() (the constrained
  # ordinations and the distance tests), da_design() (the differential
  # abundance tests), per_sample(), formula_random() and perm_matrix().

  d <- data.frame(a = 1:8, g = rep(c('x', 'y'), 4), h = rep(c('p', 'p', 'q', 'q'), 2))



  # model_design(). ====

  expect_error(model_design(n = 4), '`data` is required')
  expect_error(model_design(NULL, n = 4), '`data` is required')
  expect_error(model_design(list(a = 1:4), n = 4), '`data` must be a data.frame, matrix')

  # A named vector is one variable, matched to the samples by name.
  v <- c(s4 = 'b', s1 = 'a', s2 = 'b', s3 = 'a')
  r <- model_design(v, n = 4, labels = paste0('s', 1:4))
  expect_identical(r$idx, c(2L, 3L, 4L, 1L))
  expect_identical(r$term_labels, 'group')

  # A matrix becomes a data frame.
  r <- model_design(as.matrix(d[1:4, 'a', drop = FALSE]), n = 4)
  expect_identical(r$term_labels, 'a')
  expect_equal(as.vector(r$x), c(-1.5, -0.5, 0.5, 1.5))

  # The formula: not a formula; a response, which is dropped; Condition()
  # terms in an interaction; a constant condition, which removes nothing.
  expect_error(model_design(d, formula = 1, n = 8), '`formula` must be a formula')
  expect_identical(model_design(d, formula = y ~ a, n = 8)$term_labels, 'a')
  expect_error(model_design(d, formula = ~ Condition(a):g, n = 8), 'cannot be part of an interaction')
  r <- model_design(d, formula = ~ g + Condition(1), n = 8)
  expect_null(r$z)
  expect_identical(r$term_labels, 'g')
  # A formula without an environment: the global one.
  expect_identical(model_design(d, formula = structure(quote(~ a), class = 'formula'), n = 8)$term_labels, 'a')

  # NA and infinite values in the formula's columns.
  dn <- d; dn$a[1] <- NA; dn$g[2] <- NA
  expect_error(model_design(dn, ~ a + g, n = 8), "Missing values (NA) in `data` columns: 'a', 'g'", fixed = TRUE)
  di <- d; di$a[1] <- Inf; di$b <- c(-Inf, 1:7)
  expect_error(model_design(di, ~ a + b, n = 8), "Infinite values in `data` columns: 'a', 'b'")

  # Condition() bases.
  expect_null(condition_basis(NULL))
  expect_null(condition_basis(matrix(0, 4, 2)))      # rank 0

  # Per-sample values without `data`.
  expect_error(per_sample(1:3, 'y', NULL, NULL, NULL, 4), '`y` has 3 values, but `dm` has 4 samples')
  expect_error(per_sample('a', 'y', NULL, NULL, NULL, 4), '`y` names a column, but `data` is not given')
  expect_error(per_sample(list(1), 'y', d, 1:8, NULL, 8), 'or the name of a column of `data`')
  expect_error(match_rows(NULL, 4, NULL, 1L), '`data` has 1 row, but `dm` has 4 samples')
  expect_error(match_rows(NULL, 1, NULL, 2L), '`data` has 2 rows, but `dm` has 1 sample.', fixed = TRUE)
  # Duplicated names can't match: by position.
  expect_identical(
    per_sample(c(a = 1, a = 2, b = 3, c = 4), 'y', NULL, NULL, paste0('s', 1:4), 4),
    c(a = 1, a = 2, b = 3, c = 4) )

  # Permutations.
  expect_error(perm_matrix(1e9, 4), 'at most 1e8')



  # da_design(). ====

  dd <- function (formula, data = d, groups = NULL)
    da_design(formula, data, groups, NULL, 8, 'test')

  expect_error(dd(~ a, list(a = 1:8)), '`data` must be a data.frame, matrix')
  expect_identical(colnames(dd(~ a, as.matrix(d[, 'a', drop = FALSE]))$X), c('(Intercept)', 'a'))
  expect_error(dd(NULL, groups = list(1)), '`groups` must be the name of a column')
  expect_error(dd(NULL, cbind(d, group = 1), groups = rep(1:2, 4)), 'already has a column named "group"')
  # Values for `groups`, with `data`: a new column `group`.
  r <- dd(NULL, groups = rep(c('u', 'v'), 4))
  expect_identical(colnames(r$X), c('(Intercept)', 'groupv'))
  expect_identical(as.character(r$data$group), rep(c('u', 'v'), 4))
  # A response is dropped.
  expect_identical(colnames(dd(y ~ g)$X), c('(Intercept)', 'gy'))
  expect_identical(colnames(dd(structure(quote(y ~ a), class = 'formula'))$X), c('(Intercept)', 'a'))
  expect_error(dd(~ a + g, dn), "Missing values (NA) in `data` columns: 'a', 'g'", fixed = TRUE)
  expect_error(dd(~ a + b, di), "Infinite values in `data` columns: 'a', 'b'")
  expect_error(dd(~ 0), '`formula` has no terms')
  # Factors only in an interaction have no main effect to rebase.
  expect_warning(dd(~ a + g:h), 'rank deficient')
  expect_identical(suppressWarnings(dd(~ a + g:h))$factors, list())

  # Random intercepts: anything but a formula is left as it is.
  expect_identical(formula_random(NULL), list(fixed = NULL, random = NULL))
  expect_identical(formula_random(~ g + (1 | h))$random, 'h')
  expect_error(formula_random(~ g + x | h), 'one random intercept')

  # match_da_test()'s argument.
  expect_error(match_da_test(c('ancom', 'linda')), '`method` must be length 1')
  expect_error(match_da_test(NA_character_), '`method` must not be NA')



  # dist_vector(): an integer matrix becomes doubles.
  dv <- dist_vector(matrix(c(0L, 1L, 2L, 1L, 0L, 3L, 2L, 3L, 0L), 3))
  expect_identical(dv$dm, c(1, 2, 3))
  expect_error(dist_vector(structure(c('a', 'b', 'c'), Size = 3L, class = 'dist')), '`dm` must be numeric')



  # pairwise_table() and the p.adjust() methods' names. ====

  expect_null(pairwise_table(NULL, factor('a'), NULL, 0, 1L, 'holm', 'F', NULL))
  expect_identical(
    vapply(c('holm', 'hochberg', 'hommel', 'bonferroni', 'BH', 'fdr', 'BY', 'none'), p_adjust_name, ''),
    c(holm = "Holm's method", hochberg = "Hochberg's method", hommel = "Hommel's method",
      bonferroni = 'Bonferroni', BH = 'Benjamini-Hochberg', fdr = 'Benjamini-Hochberg',
      BY = 'Benjamini-Yekutieli', none = 'none') )

#})
