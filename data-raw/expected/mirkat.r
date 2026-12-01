# Expected results for tests/full/test-mirkat.r, from MiRKAT 1.2.3
# (MiRKAT(), D2K()) and CompQuadForm 1.4.4 (davies(), imhof(), liu()).
# Both are GPL: they are run here for their outputs only. Run from the
# package root, with both installed:
#
#     Rscript data-raw/expected/mirkat.r
#
# Writes tests/full/expected/mirkat.rds.
#
# * cases: MiRKAT() p-values for a continuous and a binary outcome, with
#   no covariates, one, and two (one of them binary), for one kernel and
#   for three, with method = 'davies', 'moment' and 'permutation', and
#   the Cauchy and permutation omnibus p-values. MiRKAT draws its
#   permutations as t(replicate(nperm, sample(n))) after set.seed(), so
#   the same matrix, given to mirkat(), gives the same permutation
#   p-values exactly.
# * mixtures: P(sum_j w_j X_j > 0) for fixed weight sets of either sign
#   (X_j chi-squared with h_j df), from davies() at acc = 1e-13 and
#   imhof() at 1e-14, the reference for mirkat()'s exact p-values.
# * liu: liu(q, lambda) for fixed positive eigenvalue sets.

library(ecodive)
library(MiRKAT)
library(CompQuadForm)

set.seed(1)
n <- 30

counts <- matrix(rpois(n * 25, 5) * rbinom(n * 25, 1, 0.7), n, 25)
dimnames(counts) <- list(sprintf('S%02d', 1:n), paste0('OTU', 1:25))
storage.mode(counts) <- 'integer'

meta <- data.frame(
  row.names = rownames(counts),
  age  = round(rnorm(n, 40, 10)),
  sex  = factor(sample(c('f', 'm'), n, TRUE)) )
meta$bmi  <- round(22 + counts[, 1] / 3 + (meta$age - 40) / 10 + rnorm(n), 2)
meta$sick <- factor(
  ifelse(runif(n) < plogis(counts[, 2] / 4 - 1 + (meta$age - 40) / 20), 'yes', 'no'),
  c('no', 'yes') )

dms <- list(
  bray    = bray(counts),
  jaccard = jaccard(counts),
  euclid  = euclidean(sqrt(counts)) )
Ks <- lapply(dms, function (d) D2K(as.matrix(d)))

B <- 199
set.seed(7)
perms <- t(replicate(B, sample(n)))

covs <- list(
  none = list(X = NULL,                                       formula = NULL),
  age  = list(X = cbind(meta$age),                            formula = ~ age),
  both = list(X = cbind(meta$age, as.numeric(meta$sex == 'm')), formula = ~ age + sex) )

cases <- list()
for (out in c('C', 'D')) {
  y <- if (out == 'C') meta$bmi else as.numeric(meta$sick == 'yes')
  for (cv in names(covs)) {
    for (meth in c('davies', 'moment', 'permutation')) {
      set.seed(7)
      multi <- suppressWarnings(MiRKAT(y, covs[[cv]]$X, Ks, out_type = out, method = meth, nperm = B))
      cauchy <- if (meth != 'permutation')
        suppressWarnings(MiRKAT(y, covs[[cv]]$X, Ks, out_type = out, method = meth, omnibus = 'cauchy'))$omnibus_p
      set.seed(7)
      one <- suppressWarnings(MiRKAT(y, covs[[cv]]$X, Ks$bray, out_type = out, method = meth, nperm = B))
      cases[[length(cases) + 1]] <- list(
        groups    = if (out == 'C') 'bmi' else 'sick',
        covs      = cv,
        formula   = covs[[cv]]$formula,
        method    = meth,
        p_one     = unname(one$p_values),
        p_kernels = unname(multi$p_values),
        p_omnibus = multi$omnibus_p,
        p_cauchy  = cauchy )
    }
  }
}


# Fixed mixtures, P(sum w X > 0).
mix_sets <- list(
  list(w = c(1, -0.5),                         h = c(1, 1)),
  list(w = c(1, -3),                           h = c(1, 1)),
  list(w = c(1, 0.5, 0.1, -0.3),               h = rep(1, 4)),
  list(w = c(5, 2, 1, 0.5, 0.2, 0.1, -1.5),    h = rep(1, 7)),
  list(w = exp(-(0:29) / 3) - 0.4,             h = rep(1, 30)),
  list(w = c(10, rep(1e-3, 20), -0.002),       h = rep(1, 22)),
  list(w = c(1e-3, -1e3),                      h = c(1, 1)),
  list(w = c(1, -0.3),                         h = c(1, 7)),
  list(w = c(0.8, 0.4, 0.3, 0.2, 0.1, -0.25),  h = c(1, 1, 1, 1, 1, 12)) )
set.seed(3)
mix_sets[[length(mix_sets) + 1]] <- list(w = round(rnorm(60), 4), h = rep(1, 60))

mixtures <- lapply(mix_sets, function (s) {
  s$davies <- davies(0, s$w, h = s$h, acc = 1e-13, lim = 1e7)$Qq
  s$imhof  <- imhof(0, s$w, h = s$h, epsabs = 1e-14, epsrel = 1e-14, limit = 1e5)$Qq
  s
})


# Liu's approximation.
liu_sets <- list(
  c(5, 2, 1, 0.5, 0.2, 0.1),
  exp(-(0:29) / 3),
  c(1, 1, 1),
  c(10, rep(0.01, 50)) )
liu <- lapply(liu_sets, function (lam) {
  q <- c(0.3, 1, 3, 10) * sum(lam)
  list(lambda = lam, q = q, p = vapply(q, function (x) liu(x, lam), numeric(1)))
})


saveRDS(
  list(
    counts = counts, meta = meta, perms = perms,
    cases = cases, mixtures = mixtures, liu = liu ),
  'tests/full/expected/mirkat.rds', version = 2 )
