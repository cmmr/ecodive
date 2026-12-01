# Copyright (c) 2026 ecodive authors
# Licensed under the MIT License: https://opensource.org/license/mit



#' Microbiome Regression-based Kernel Association Test (MiRKAT)
#'
#' Tests whether overall community composition is associated with an
#' outcome, continuous or binary, adjusting for covariates (Zhao et al.
#' 2015). Each distance matrix becomes a kernel, and the test asks whether
#' samples with similar communities have similar outcomes beyond what the
#' covariates explain. Several distance matrices (UniFrac variants and
#' Bray-Curtis, say) can be tested at once, with an omnibus p-value.
#' Gives the same p-values as `MiRKAT::MiRKAT()`.
#'
#' @inheritParams documentation
#'
#' @param dm  The distances: a `dist` object, such as from [beta_div()] or
#'        [bray()], or a symmetric numeric matrix of distances. Or, for the
#'        omnibus test, a list of them, named for the metrics (as
#'        `list(bray = ..., unifrac = ...)`), all of the same samples.
#'        Distances in a list are matched to the first one's samples by
#'        name when they all have names.
#'
#' @param groups  The outcome: with `data`, the name of one of its columns,
#'        or a vector with one value per row of `data`; without `data`, a
#'        vector with one value per sample, matched to the samples by name
#'        when it has names, otherwise in the same order. Numbers are a
#'        continuous outcome; a factor, character, or logical vector with
#'        two categories is a binary outcome. A numeric 0/1 vector is
#'        continuous: give a binary outcome as a factor, character, or
#'        logical vector.
#'
#' @param data  Optional sample metadata: a data frame with one row per
#'        sample, whose columns `groups`, `formula`, and `strata` can name.
#'        Rows are matched to the samples in `dm` by row name, and rows for
#'        other samples are ignored; without row names, they must be in the
#'        same order as `dm`. Default: `NULL`.
#'
#' @param formula  Covariates to adjust for: a one-sided formula of columns
#'        of `data`, such as `~ age + sex`. Default: `NULL` (no covariates;
#'        the null model has only an intercept).
#'
#' @param p_method  How each kernel's p-value is computed: `'davies'` (the
#'        exact small-sample test, MiRKAT's default), `'liu'` (Liu, Tang &
#'        Zhang's (2009) approximation to the asymptotic test), `'moment'`
#'        (MiRKAT's moment-matching approximation), or `'permutation'`.
#'        Default: `'davies'`.
#'
#' @param omnibus  With several distance matrices, how their p-values are
#'        combined: `'permutation'` (the minimum p-value, calibrated by
#'        permuting the residuals) or `'cauchy'` (the Cauchy combination
#'        test, which needs no permutations). Default: `'permutation'`.
#'
#' @param permutations  The number of permutations, for
#'        `p_method = 'permutation'` and for the permutation omnibus test.
#'        Default: `999`. Alternatively, a matrix with one permutation of
#'        `1:n` per row, to use instead of random ones.
#'
#' @param seed  An integer seed for the random permutations. The same seed
#'        gives the same p-values. Default: `0`
#'
#' @return A list of class `c('ecodive_mirkat', 'ecodive_test')`, with:
#'
#'   * `statistic`: For one distance matrix, the kernel score statistic
#'     `c(Q = ...)`: \eqn{Q = r^\top K r / \hat\sigma^2} for a continuous
#'     outcome and \eqn{Q = r^\top K r} for a binary one. For several, the
#'     omnibus statistic: `c(min_p = ...)`, the smallest of the kernels'
#'     permutation p-values (`omnibus = 'permutation'`), or
#'     `c(cauchy = ...)`, the Cauchy combination statistic.
#'   * `p_value`: The p-value; for several distance matrices, the omnibus
#'     p-value.
#'   * `z`: For `p_method = 'permutation'` and one distance matrix, the
#'     standardized effect size `(Q - mean(q_perm)) / sd(q_perm)`; else
#'     `NA`.
#'   * `n_perm`: The number of permutations (0 if none were needed).
#'   * `outcome`: `'continuous'` or `'binary'`, as inferred from `groups`.
#'   * `p_method`: How each kernel's p-value was computed.
#'   * `omnibus`: For several distance matrices, `'permutation'` or
#'     `'cauchy'`; else `NA`.
#'   * `kernels`: A data frame with one row per distance matrix: `metric`
#'     (its name in the `dm` list, else its `method`), `Q`, and `p_value`.
#'   * `n`: The number of samples.
#'   * `n_covariates`: The number of covariate columns in the null model,
#'     besides the intercept, after any that are redundant are dropped.
#'   * `permutation`: How samples were permuted: `'free'`, `'within strata'`,
#'     or `'supplied matrix'`; `NULL` when there were no permutations.
#'
#'   Attribute `q_perm` (one distance matrix) or `min_p_perm` (several)
#'   holds the statistics of the permutations. `as.data.frame()` gives the
#'   main results as one row.
#'
#' @details
#'
#' **Method**
#'
#' Each distance matrix \eqn{D} becomes a kernel, a matrix of similarities
#' between samples: Gower's centred matrix \eqn{K = -\frac{1}{2} J D^{(2)} J},
#' with \eqn{D^{(2)}} the squared distances and \eqn{J = I - 11^\top/n}, made
#' positive semi-definite by setting its negative eigenvalues to zero (as
#' `MiRKAT::D2K()`). The null model regresses the outcome on the covariates
#' (and an intercept): by least squares for a continuous outcome, and by
#' logistic regression for a binary one. With \eqn{r} its residuals, the
#' variance-component score statistic is \eqn{Q = r^\top K r}, large when
#' samples with similar communities have similar residuals.
#'
#'
#' **P-values**
#'
#' Under the null hypothesis, \eqn{Q} is distributed as a weighted sum of
#' \eqn{\chi^2_1} variables. Its p-value comes from:
#'
#' * `'davies'`: the exact small-sample test that `MiRKAT::MiRKAT()`
#'   computes by default (Chen et al. 2016). For a continuous outcome, with
#'   \eqn{P} the projection off the covariates and \eqn{c = r^\top K r /
#'   r^\top r}, the p-value is \eqn{P(\sum_j (\lambda_j - c)\chi^2_1 > 0)},
#'   with \eqn{\lambda_j} the \eqn{n - d} eigenvalues of \eqn{P K P} on the
#'   residual space (\eqn{d} columns in the null model). This is exact for
#'   normal errors at any sample size. For a binary outcome, MiRKAT applies
#'   the same form with \eqn{c = r^\top K r / n} and the eigenvalues of
#'   \eqn{P_w V^{1/2} K V^{1/2} P_w}, where \eqn{V} holds the logistic
#'   variances \eqn{\mu_i(1-\mu_i)} and \eqn{P_w} is the projection off
#'   \eqn{V^{1/2}} times the covariates.
#' * `'liu'`: Liu, Tang & Zhang's (2009) four-moment approximation to the
#'   asymptotic distribution of the score statistic, a mixture of
#'   \eqn{\chi^2_1} with the eigenvalues of \eqn{P K P} (continuous; the
#'   statistic is scaled by the residual variance \eqn{\hat\sigma^2}) or of
#'   \eqn{P_w V^{1/2} K V^{1/2} P_w} (binary). Not in MiRKAT; the same as
#'   `CompQuadForm::liu()` on those eigenvalues.
#' * `'moment'`: MiRKAT's moment matching to a scaled \eqn{\chi^2}: for a
#'   continuous outcome, Satterthwaite's approximation with the efficient
#'   information that allows for estimating \eqn{\sigma^2}; for a binary
#'   one, the small-sample adjustment of Lee et al. (2012), which matches
#'   the mean and the exact variance of \eqn{Q} under the Bernoulli model
#'   and takes the degrees of freedom from the kurtosis.
#' * `'permutation'`: the residuals are permuted (the rows and columns of
#'   \eqn{K} are shuffled together, with \eqn{r} held fixed), and the
#'   p-value is the proportion of the permutations, with the observed one,
#'   whose \eqn{Q} is larger, counting ties (within \eqn{10^{-10}} relative)
#'   as half, as MiRKAT does.
#'
#' For `'davies'`, ecodive computes \eqn{P(\sum_j w_j \chi^2_{h_j} > 0)}
#' exactly, to about 12 significant digits even far in the tail, by
#' numerical inversion of the moment generating function along a line
#' through its saddle point (see "Differences from MiRKAT").
#'
#'
#' **Several distance matrices**
#'
#' With a list of distance matrices, each is tested as above, and the
#' omnibus test asks whether any of them is associated with the outcome
#' (Zhao et al. 2015's optimal MiRKAT).
#'
#' * `omnibus = 'permutation'`: each permutation of the residuals gives
#'   every kernel a permutation p-value (its rank among all the
#'   permutations, ties counting half), and the smallest over the kernels.
#'   The omnibus p-value is the rank of the observed smallest p-value among
#'   the permuted ones. As in MiRKAT, this uses the permutation p-values
#'   whatever `p_method` is.
#' * `omnibus = 'cauchy'`: the Cauchy combination test (Liu & Xie 2020) of
#'   the kernels' p-values, with equal weights:
#'   \eqn{t = \frac{1}{m}\sum_k \tan((0.5 - p_k)\pi)}, and \eqn{p = 1 -
#'   F_{Cauchy}(t)}. It needs no permutations.
#'
#'
#' **Speed and memory**
#'
#' Each kernel takes an \eqn{n \times n} eigendecomposition (by R's
#' LAPACK), as in MiRKAT. Permuted statistics are computed in parallel C,
#' one pass over each kernel's lower triangle per block of 16
#' permutations, with no permuted matrix copied.
#'
#'
#' **Reproducibility**
#'
#' The permutations come from `seed`, not from R's random number generator,
#' so `set.seed()` has no effect. P-values are identical from run to run and
#' for any number of `cpus`. The random permutations differ from MiRKAT's,
#' so permutation p-values agree with it only up to sampling error, unless
#' the same `permutations` matrix is used: MiRKAT's permutations with
#' `set.seed(s)` are `t(replicate(nperm, sample(n)))` after `set.seed(s)`.
#'
#'
#' **Differences from MiRKAT::MiRKAT()**
#'
#' * `mirkat()` takes distance matrices (and builds the kernels as
#'   `MiRKAT::D2K()` does), not kernels.
#' * The outcome type is inferred from `groups`, not given as `out_type`.
#' * Covariates are a `formula` over `data`; samples are matched by name.
#' * `'davies'` p-values are exact to about 12 digits. MiRKAT calls
#'   `CompQuadForm::davies()` with `acc = 1e-6`, so its p-values agree with
#'   ecodive's to about \eqn{10^{-6}}, and when that algorithm fails (as it
#'   can for low-rank kernels) MiRKAT reports p = 2.
#' * `'liu'` is added, and `strata` and a supplied `permutations` matrix.
#' * P-values are upper-tail probabilities, not one minus the distribution
#'   function, so small p-values aren't rounded to 0.
#' * Eigenvalues are compared with zero relative to the largest one
#'   (\eqn{10^{-10}} of it), where MiRKAT uses an absolute \eqn{10^{-10}}, so
#'   that rescaling the distances doesn't change the p-values.
#'
#' @references
#' Chen, J., Chen, W., Zhao, N., Wu, M. C., & Schaid, D. J. (2016). Small
#' sample kernel association tests for human genetic and microbiome
#' association studies. *Genetic Epidemiology*, 40(1), 5-19.
#' \doi{10.1002/gepi.21934}
#'
#' Davies, R. B. (1980). Algorithm AS 155: the distribution of a linear
#' combination of \eqn{\chi^2} random variables. *Applied Statistics*,
#' 29(3), 323-333. \doi{10.2307/2346911}
#'
#' Lee, S., Emond, M. J., Bamshad, M. J., et al. (2012). Optimal unified
#' approach for rare-variant association testing with application to
#' small-sample case-control whole-exome sequencing studies. *American
#' Journal of Human Genetics*, 91(2), 224-237.
#' \doi{10.1016/j.ajhg.2012.06.007}
#'
#' Liu, H., Tang, Y., & Zhang, H. H. (2009). A new chi-square approximation
#' to the distribution of non-negative definite quadratic forms in
#' non-central normal variables. *Computational Statistics & Data
#' Analysis*, 53(4), 853-856. \doi{10.1016/j.csda.2008.11.025}
#'
#' Liu, Y., & Xie, J. (2020). Cauchy combination test: a powerful test with
#' analytic p-value calculation under arbitrary dependency structures.
#' *Journal of the American Statistical Association*, 115(529), 393-402.
#' \doi{10.1080/01621459.2018.1554485}
#'
#' Zhao, N., Chen, J., Carroll, I. M., Ringel-Kulka, T., Epstein, M. P.,
#' Zhou, H., Zhou, J. J., Ringel, Y., Li, H., & Wu, M. C. (2015). Testing
#' in microbiome-profiling studies with MiRKAT, the microbiome
#' regression-based kernel association test. *American Journal of Human
#' Genetics*, 96(5), 797-807. \doi{10.1016/j.ajhg.2015.04.003}
#'
#' @seealso [dist_test()], [permanova()], [beta_div()]
#'
#' @export
#' @examples
#'     # 40 samples; the first five genera rise with a continuous outcome.
#'     set.seed(1)
#'     counts <- matrix(rpois(40 * 20, 5), 40, 20)
#'     rownames(counts) <- paste0('S', 1:40)
#'     meta <- data.frame(
#'       row.names = rownames(counts),
#'       bmi       = round(rnorm(40, 25, 3), 1),
#'       age       = round(runif(40, 20, 60)),
#'       sick      = rep(c('no', 'yes'), each = 20) )
#'     counts[, 1:5] <- counts[, 1:5] + round((meta$bmi - 20) / 2)
#'
#'     dm <- bray(counts)
#'
#'     # A continuous outcome, adjusting for age.
#'     mirkat(dm, 'bmi', meta, formula = ~ age)
#'
#'     # A binary outcome.
#'     mirkat(dm, 'sick', meta)
#'
#'     # Several distance matrices, with an omnibus p-value.
#'     dms <- list(bray = dm, jaccard = jaccard(counts), euclid = euclidean(counts))
#'     res <- mirkat(dms, 'bmi', meta, cpus = 1)
#'     res
#'     res$kernels
#'     plot(res)
#'
mirkat <- function (
    dm, groups, data = NULL, formula = NULL, p_method = 'davies',
    omnibus = 'permutation', permutations = 999L, strata = NULL,
    seed = 0L, cpus = n_cpus() ) {

  validate_seed()
  validate_cpus()

  p_method <- mirkat_choice(p_method, 'p_method', c('davies', 'liu', 'moment', 'permutation'))
  omnibus  <- mirkat_choice(omnibus,  'omnibus',  c('permutation', 'cauchy'))
  if (missing(groups)) groups <- NULL


  #--------------------------------------------------------
  # The distance matrices, aligned with the first one's
  # samples.
  #--------------------------------------------------------
  ks  <- mirkat_dists(dm)
  dvs <- ks$dvs
  n   <- dvs[[1]]$n
  lab <- dvs[[1]]$labels
  m   <- length(dvs)

  if (n < 3)
    stop('`dm` must have at least 3 samples.', call. = FALSE)


  #--------------------------------------------------------
  # The outcome, and its type.
  #--------------------------------------------------------
  g      <- test_groups(groups, data, n, lab, strata)
  y      <- g$data[[g$col]]
  strata <- strata_codes(g$strata)

  if (is.factor(y) || is.character(y) || is.logical(y)) {
    cats <- if (is.factor(y)) levels(droplevels(y)) else sort(unique(as.character(y)))
    if (length(cats) != 2)
      stop(
        'A categorical outcome must have two categories (a binary outcome); ',
        '`groups` has ', length(cats), '. MiRKAT tests continuous and binary ',
        'outcomes only.', call. = FALSE )
    y       <- as.numeric(as.character(y) == cats[[2]])
    outcome <- 'binary'
  }
  else if (is.numeric(y)) {
    y <- as.double(y)
    if (!all(is.finite(y)))
      stop('`groups` must have finite values.', call. = FALSE)
    if (max(y) - min(y) <= 1e-12 * max(abs(y)))
      stop('The outcome (`groups`) is constant: there is nothing to test.', call. = FALSE)
    outcome <- 'continuous'
  }
  else {
    stop(
      '`groups` must be numeric (a continuous outcome), or a factor, ',
      'character, or logical vector with two categories (a binary ',
      'outcome).', call. = FALSE )
  }


  #--------------------------------------------------------
  # The null model's design: the intercept and the
  # covariates, without redundant columns.
  #--------------------------------------------------------
  Z <- matrix(1, n, 1)
  if (!is.null(formula)) {
    if (is.null(data))
      stop('`data` is required with `formula`: the sample metadata.', call. = FALSE)
    des <- model_design(g$data, formula, lab, n, env = parent.frame())
    Z   <- cbind(Z, des$x, des$z)
  }
  qz <- qr(Z, tol = 1e-7)
  d  <- qz$rank
  Z  <- Z[, qz$pivot[seq_len(d)], drop = FALSE]

  if (n - d < 2)
    stop(
      'Too few samples (', n, ') for the null model\'s ', d, ' columns: ',
      'at least ', d + 2, ' are needed.', call. = FALSE )

  null <- mirkat_null(y, Z, outcome)


  #--------------------------------------------------------
  # Each kernel's statistic and p-value.
  #--------------------------------------------------------
  kern <- lapply(dvs, function (dv) mirkat_kernel(dv$dm, n))
  stats <- lapply(kern, function (B) mirkat_stat(B, null, outcome, p_method, n, d))

  Q  <- vapply(stats, `[[`, numeric(1), 'Q')
  pk <- vapply(stats, `[[`, numeric(1), 'p')


  #--------------------------------------------------------
  # Permutations of the residuals, for permutation
  # p-values and the permutation omnibus test.
  #--------------------------------------------------------
  need_perm <- p_method == 'permutation' || (m > 1 && omnibus == 'permutation')
  pm        <- if (need_perm) perm_matrix(permutations, n) else list(n_perm = 0L, perms = NULL)

  if (!is.null(pm$perms) && !is.null(strata))
    stop('Give `strata` or a `permutations` matrix, not both.', call. = FALSE)

  how   <- NULL
  numer <- NULL   # Twice each permutation p-value's numerator.
  qperm <- NULL

  if (pm$n_perm > 0) {

    packed <- unlist(lapply(kern, function (B) {
      K <- tcrossprod(B)
      K[lower.tri(K, diag = TRUE)] }), use.names = FALSE)
    storage.mode(packed) <- 'double'

    qp <- .Call(
      C_mirkat_perm, packed, as.double(null$r), pm$perms, strata,
      as.integer(c(pm$n_perm, seed, cpus)) )

    numer <- apply(qp, 2L, mirkat_rank_numer)
    if (!is.matrix(numer)) numer <- matrix(numer, nrow = nrow(qp))  # nocov (apply() keeps a matrix for 2+ rows)
    # On the scale of Q (r'Kr / s2 for a continuous outcome).
    qperm <- qp[-1L, , drop = FALSE]
    if (outcome == 'continuous') qperm <- qperm / null$s2

    how <- if (!is.null(pm$perms)) 'supplied matrix' else if (!is.null(strata)) 'within strata' else 'free'

    if (p_method == 'permutation')
      pk <- numer[1L, ] / (2 * (pm$n_perm + 1))
  }
  else if (p_method == 'permutation') {
    pk[] <- NA_real_
  }

  kernels <- data.frame(
    metric = ks$names, Q = unname(Q), p_value = unname(pk),
    stringsAsFactors = FALSE )


  #--------------------------------------------------------
  # One kernel: its result. Several: the omnibus test.
  #--------------------------------------------------------
  title <- 'Microbiome Regression-based Kernel Association Test'
  z     <- NA_real_
  perm  <- numeric(0)

  if (m == 1) {
    stat <- c(Q = unname(Q[[1]]))
    p    <- unname(pk[[1]])
    if (p_method == 'permutation' && pm$n_perm > 0) {
      perm <- qperm[, 1]
      z    <- perm_z(stat[[1]], perm)
    }
    from <- dvs[[1]]$title
  }
  else if (omnibus == 'cauchy') {
    tc   <- mean(tan((0.5 - pk) * pi))
    stat <- c(cauchy = tc)
    p    <- stats::pcauchy(tc, lower.tail = FALSE)
    from <- NULL
  }
  else {
    B <- pm$n_perm
    if (B > 0) {
      mins <- apply(numer, 1L, min)
      stat <- c(min_p = mins[[1]] / (2 * (B + 1)))
      p    <- (2 * (1 + sum(mins[-1L] < mins[[1]])) + sum(mins[-1L] == mins[[1]])) / (2 * (B + 1))
      perm <- mins[-1L] / (2 * (B + 1))
    }
    else {
      stat <- c(min_p = NA_real_)
      p    <- NA_real_
    }
    from <- NULL
  }

  new_ecodive_test(
    class        = 'ecodive_mirkat',
    title        = title,
    from         = from,
    statistic    = stat,
    p_value      = p,
    z            = z,
    n_perm       = pm$n_perm,
    outcome      = outcome,
    p_method     = p_method,
    omnibus      = if (m > 1) omnibus else NA_character_,
    kernels      = kernels,
    n            = n,
    n_covariates = d - 1L,
    perm         = perm,
    permutation  = how )
}



# match.arg() with ecodive's message.
mirkat_choice <- function (x, arg, choices) {
  if (!is.character(x) || length(x) != 1 || is.na(x) || !x %in% choices)
    stop('`', arg, '` must be ', paste0("'", choices, "'", collapse = ', '), '.', call. = FALSE)
  x
}



#------------------------------------------------------------------------------
# `dm` as a list of dist_vector()s of the same samples, in the first one's
# order, with a name for each. Returns list(dvs, names).
#------------------------------------------------------------------------------
mirkat_dists <- function (dm) {

  one <- inherits(dm, 'dist') || is.matrix(dm) || is.data.frame(dm) ||
    (!is.list(dm) && !is.null(dim(dm)))

  if (one) {
    dv <- dist_vector(dm)
    nm <- attr(dm, 'method', exact = TRUE)
    return (list(dvs = list(dv), names = if (is.character(nm) && length(nm) == 1) nm else 'dm'))
  }

  if (!is.list(dm) || length(dm) == 0)
    stop(
      '`dm` must be a dist object or a symmetric matrix of distances, or a ',
      'list of them.', call. = FALSE )

  dvs <- lapply(dm, dist_vector)
  n   <- dvs[[1]]$n
  if (any(vapply(dvs, `[[`, integer(1), 'n') != n))
    stop('The distance matrices in `dm` must all have the same samples.', call. = FALSE)

  # Names: the list's, else each one's metric.
  nms <- names(dm)
  if (is.null(nms)) nms <- rep('', length(dm))
  for (i in which(is.na(nms) | nms == '')) {
    meth     <- attr(dm[[i]], 'method', exact = TRUE)
    nms[[i]] <- if (is.character(meth) && length(meth) == 1) meth else paste0('dm', i)
  }
  nms <- make.unique(nms)

  # Align by name when every one is labelled.
  lab <- dvs[[1]]$labels
  for (i in seq_along(dvs)[-1]) {
    li <- dvs[[i]]$labels
    if (is.null(lab) || is.null(li) || identical(li, lab)) next
    o <- match(lab, li)
    if (anyNA(o) || anyDuplicated(lab))
      stop('The distance matrices in `dm` must all have the same samples.', call. = FALSE)
    full <- mirkat_full(dvs[[i]]$dm, n)[o, o]
    dvs[[i]]$dm     <- full[lower.tri(full)]
    dvs[[i]]$labels <- lab
  }

  list(dvs = dvs, names = nms)
}


# The full n x n matrix of a packed lower triangle (zero diagonal).
mirkat_full <- function (v, n) {
  x <- matrix(0, n, n)
  x[lower.tri(x)] <- v
  x + t(x)
}



#------------------------------------------------------------------------------
# The kernel of a distance matrix, as MiRKAT::D2K(): Gower's centred matrix
# G = -1/2 J D^2 J, with its negative eigenvalues set to zero. Returned as a
# factor B (n x rank) with K = B B'.
#------------------------------------------------------------------------------
mirkat_kernel <- function (dm, n) {

  d2 <- mirkat_full(dm, n)^2
  rm <- rowMeans(d2)
  G  <- -0.5 * (d2 - rm - rep(rm, each = n) + mean(rm))

  e   <- eigen(G, symmetric = TRUE)
  pos <- e$values > 0
  e$vectors[, pos, drop = FALSE] * rep(sqrt(e$values[pos]), each = n)
}



#------------------------------------------------------------------------------
# The null model. Z: the design (intercept and covariates), full rank.
# Returns list(r (residuals), rss, s2, d, and for a binary outcome mu and the
# orthonormal basis qw of V^1/2 Z; for a continuous one, the orthonormal
# basis qz of Z).
#------------------------------------------------------------------------------
mirkat_null <- function (y, Z, outcome) {

  n <- nrow(Z)
  d <- ncol(Z)

  if (outcome == 'continuous') {
    qz <- qr.Q(qr(Z))
    r  <- y - drop(qz %*% crossprod(qz, y))
    rss <- sum(r^2)
    return (list(r = r, rss = rss, s2 = rss / (n - d), qz = qz, d = d))
  }

  fail <- function (msg)
    stop(
      'The logistic regression of the outcome on the covariates failed (',
      msg, '): the groups may be completely separated by the covariates.',
      call. = FALSE )

  fit <- withCallingHandlers(
    stats::glm.fit(Z, y, family = stats::binomial()),
    warning = function (w) fail(sub('^glm.fit: ', '', conditionMessage(w))) )

  mu  <- fit$fitted.values
  eps <- 10 * .Machine$double.eps
  if (!isTRUE(fit$converged)) fail('it did not converge') # nocov (glm.fit() warns first)
  if (any(mu < eps | mu > 1 - eps)) fail('fitted probabilities of 0 or 1') # nocov (glm.fit() warns first)

  v  <- mu * (1 - mu)
  qw <- qr.Q(qr(sqrt(v) * Z))
  r  <- y - mu

  list(r = r, rss = sum(r^2), mu = mu, v = v, qw = qw, d = d)
}



#------------------------------------------------------------------------------
# One kernel's statistic and p-value (NA for p_method = 'permutation', which
# is filled in later). B: the kernel's factor. Returns list(Q, raw = r'Kr, p).
#------------------------------------------------------------------------------
mirkat_stat <- function (B, null, outcome, p_method, n, d) {

  r   <- null$r
  raw <- sum(crossprod(B, r)^2)

  # A: the kernel's factor on the residual space, so that its eigenvalues
  # are those of A A' = P K P (continuous) or P_w V^1/2 K V^1/2 P_w (binary).
  if (outcome == 'continuous') {
    A <- B - null$qz %*% crossprod(null$qz, B)
    Q <- raw / null$s2
  }
  else {
    A <- sqrt(null$v) * B
    A <- A - null$qw %*% crossprod(null$qw, A)
    Q <- raw
  }

  if (p_method == 'permutation')
    return (list(Q = Q, raw = raw, p = NA_real_))

  C    <- crossprod(A)
  vecs <- p_method == 'moment' && outcome == 'binary'
  e    <- if (ncol(C)) eigen(C, symmetric = TRUE, only.values = !vecs) else list(values = numeric(0))
  vals <- e$values
  tol  <- 1e-10 * max(c(vals, 0))
  keep <- vals > tol
  lam  <- vals[keep]

  p <- switch(p_method,

    davies = {
      # P(sum_j (lambda_j - c) X_j > 0) over the n - d dimensions of the
      # residual space, where eigenvalues not kept are 0.
      cc  <- if (outcome == 'continuous') raw / null$rss else raw / n
      lam <- utils::head(lam, n - d)
      w   <- c(lam - cc, -cc)
      h   <- c(rep(1, length(lam)), n - d - length(lam))
      ok  <- h > 0 & abs(w) > 1e-12 * max(abs(w))
      mirkat_qf(w[ok], h[ok])
    },

    liu = mirkat_liu(Q, lam),

    moment = {
      if (outcome == 'continuous') {
        E   <- sum(vals) / 2
        iss <- (n - d) / 2
        itt <- sum(C^2) / 2
        eff <- itt - E^2 / iss
        if (!(E > 0 && eff > 0)) 1
        else stats::pchisq(Q * E / eff, 2 * E^2 / eff, lower.tail = FALSE)
      }
      else {
        mirkat_moment_binary(Q, lam, A %*% e$vectors[, keep, drop = FALSE], null$mu)
      }
    })

  list(Q = Q, raw = raw, p = p)
}



#------------------------------------------------------------------------------
# P(sum_j w_j X_j > 0), X_j ~ chi-squared with h_j degrees of freedom: 1
# without terms (Q is 0, the test has nothing to go on).
#------------------------------------------------------------------------------
mirkat_qf <- function (w, h) {
  if (length(w) == 0) return (1)
  res <- .Call(C_mirkat_qf, as.double(w), as.double(h))
  if (res[[2]] != 1)
    warning('The p-value of the chi-squared mixture did not converge fully.', call. = FALSE) # nocov
  res[[1]]
}



#------------------------------------------------------------------------------
# Liu, Tang & Zhang (2009): P(sum_j lam_j X_j > q), X_j ~ chi-squared(1),
# lam_j > 0, from a noncentral chi-squared with the same skewness (and, when
# possible, kurtosis).
#------------------------------------------------------------------------------
mirkat_liu <- function (q, lam) {

  if (length(lam) == 0) return (1)

  c1 <- sum(lam)
  c2 <- sum(lam^2)
  c3 <- sum(lam^3)
  c4 <- sum(lam^4)
  s1 <- c3 / c2^1.5
  s2 <- c4 / c2^2

  # s1^2 <= s2 here: c3^2 <= c2 c4 (Cauchy-Schwarz). The first branch is
  # Liu et al.'s for noncentral terms, kept for completeness.
  if (s1^2 > s2) {
    a     <- 1 / (s1 - sqrt(s1^2 - s2)) # nocov start
    delta <- s1 * a^3 - a^2
    l     <- a^2 - 2 * delta            # nocov end
  }
  else {
    a     <- 1 / s1
    delta <- 0
    l     <- 1 / s1^2
  }

  x <- (q - c1) / sqrt(2 * c2) * sqrt(2) * a + l + delta
  stats::pchisq(x, l, ncp = delta, lower.tail = FALSE)
}



#------------------------------------------------------------------------------
# MiRKAT's moment matching for a binary outcome (the small-sample method of
# Lee et al. 2012): the mean and exact variance of Q = r'Kr under the
# Bernoulli model, and degrees of freedom from the kurtosis.
#
#   lam  The eigenvalues of M = P_w V^1/2 K V^1/2 P_w kept (> 0).
#   AV   A times their eigenvectors of A'A: the eigenvectors of M, times
#        sqrt(lam).
#------------------------------------------------------------------------------
mirkat_moment_binary <- function (Q, lam, AV, mu) {

  if (length(lam) == 0) return (1)

  U  <- AV / rep(sqrt(lam), each = nrow(AV))
  U2 <- U^2
  gm <- (3 * mu^2 - 3 * mu + 1) / (mu * (1 - mu))

  C <- crossprod(U2, gm * U2) - 3 * crossprod(U2) + 1
  diag(C) <- diag(C) + 2

  EQ <- sum(lam)
  VQ <- drop(crossprod(lam, C %*% lam)) - EQ^2
  lt <- lam * sqrt((diag(C) - 1) / 2)
  df <- sum(lt^2)^2 / sum(lt^4)

  if (!(VQ > 0)) return (1) # nocov (a degenerate Bernoulli model)

  q <- (Q - EQ) * sqrt(2 * df) / sqrt(VQ) + df
  stats::pchisq(q, df, lower.tail = FALSE)
}



#------------------------------------------------------------------------------
# Permutation p-values of every row of a column of statistics (the observed
# one first): with rank R (ascending, ties averaged) among all n_perm + 1,
# p = 1 - (R - 1) / (n_perm + 1) = (1 + #greater + #ties / 2) / (n_perm + 1).
# Values within 1e-10 (relative to the largest) are ties. Returns the
# numerators doubled, 2 + 2 #greater + #ties, as integers in a double.
#------------------------------------------------------------------------------
mirkat_rank_numer <- function (x) {
  tol <- 1e-10 * max(abs(x))
  s   <- sort(x, method = 'radix')
  le  <- findInterval(x + tol, s)                     # values <= x + tol
  lt  <- findInterval(x - tol, s, left.open = TRUE)   # values < x - tol
  2 * (1 + length(x) - le) + (le - lt - 1)
}



#------------------------------------------------------------------------------
# Printing and plots.
#------------------------------------------------------------------------------
#' @export
test_details.ecodive_mirkat <- function (x, digits) {

  how <- switch(x$p_method,
    davies      = 'exact small-sample test',
    liu         = "Liu's approximation",
    moment      = 'moment matching',
    permutation = 'permutations' )

  out <- c(
    paste0('Outcome: ', x$outcome, if (x$outcome == 'binary') ' (logistic model)' else ' (linear model)'),
    paste0('Covariates: ', x$n_covariates),
    paste0('Samples: ', x$n),
    paste0('Kernel p-values: ', how) )

  if (nrow(x$kernels) > 1) {
    out <- c(
      out,
      paste0('Omnibus: ', if (x$omnibus == 'cauchy') 'Cauchy combination' else 'minimum p-value, by permutation'),
      '',
      utils::capture.output(print(
        data.frame(
          metric  = x$kernels$metric,
          Q       = signif(x$kernels$Q, digits),
          p_value = signif(x$kernels$p_value, digits) ),
        row.names = FALSE )) )
  }

  out
}


#' @rdname plot.ecodive_test
#' @export
plot.ecodive_mirkat <- function (x, type = NULL, ...) {

  if (is.null(type))
    type <- if (nrow(x$kernels) == 1 && x$n_perm > 0) 'null' else 'kernels'
  type <- test_plot_type(type, c('kernels', 'null'))
  if (type == 'null') return (test_plot_null(x, ...))

  p   <- x$kernels$p_value
  lp  <- -log10(pmax(p, 1e-300))
  top <- max(c(lp, -log10(0.05), if (!is.na(x$p_value)) -log10(max(x$p_value, 1e-300))), na.rm = TRUE)

  plot_do(
    graphics::barplot, c(list(stats::setNames(lp, x$kernels$metric)), list(...)),
    list(
      main = test_title(x), sub = test_subtitle(x),
      ylab = '-log10(p-value)', col = 'grey85',
      ylim = c(0, 1.15 * top), las = 1 ))

  graphics::abline(h = -log10(0.05), lty = 2)
  if (nrow(x$kernels) > 1 && !is.na(x$p_value)) {
    graphics::abline(h = -log10(max(x$p_value, 1e-300)), col = PLOT_HIGHLIGHT, lwd = 2)
    plot_legend(
      'topright', c('Omnibus p-value', 'p = 0.05'),
      col = c(PLOT_HIGHLIGHT, 'black'), pch = NULL, lty = c(1, 2) )
  }

  invisible(x)
}
