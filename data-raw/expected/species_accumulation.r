# Writes tests/full/expected/species_accumulation.rds: reference values for
# test-species_accumulation.r, so that the tests need no reference package.
#
# Run from the package root, with vegan 2.7-8, iNEXT 3.0.2 and SpadeR 0.1.1
# installed:
#
#     Rscript data-raw/expected/species_accumulation.r
#
# vegan, iNEXT and SpadeR are GPL: only their outputs are used, never their
# source.
#
# Tables (`tables`, each samples x features, whole numbers):
#   dune     vegan's dune (20 x 30).
#   bci      vegan's BCI (50 x 225).
#   sim      60 simulated samples x 120 features (R's RNG, seed 75), with a
#            feature in every sample, features in one sample only, and an
#            empty sample (row 60).
#   q2zero   5 samples, incidences 1, 1, 1, 3, 5 (Q2 = 0).
#   q1zero   5 samples, incidences 2, 2, 3, 5 (Q1 = 0).
#   q12zero  5 samples, incidences 3, 4, 5 (Q1 = Q2 = 0).
#   n2       2 samples, incidences 1, 1, 2, 2, 1.
#   q1one    5 samples, incidences 1, 3, 4 (Q1 = 1, Q2 = 0).
#   odd      6 samples of 5 reads in all, for the rounding of `individuals`
#            (m n / N = 2.5 at m = 3: R's round() gives 2).
#
# Fields, for each table name:
#   specaccum   vegan::specaccum(): for method "exact" (conditioned),
#               "coleman", "rarefaction" and "collector": richness, sd (and
#               individuals); "uncond_<gamma>" for conditioned = FALSE with
#               each gamma ("jack1", "chao", "jack2", "boot").
#   random      vegan::specaccum(method = "random") with `perms` (a matrix
#               of 20 orders, set.seed(1)): richness, sd and perm.
#   specpool    vegan::specpool() with smallsample TRUE and FALSE.
#   poolaccum   vegan::poolaccum(x, permutations = perms, minsize = 3):
#               `summary`, summary()'s matrices for S, chao, jack1, jack2,
#               boot (columns N, mean, 2.5%, 97.5%, Std.Dev.), or NULL where
#               summary() fails; `means`, its `means` (N, then the means).
#   estaccumR   The same for vegan::estaccumR() (S, chao, ace).
#   inext       iNEXT::ChaoRichness(datatype = "incidence_freq") (rounded
#               to 3 decimals by iNEXT) and the unrounded Chao2 of
#               iNEXT()'s AsyEst (NULL where iNEXT fails).
#   spade       SpadeR::ChaoSpecies(datatype = "incidence_freq", k = 10):
#               the rows Chao2, Chao2-bc, ICE, 1st and 2nd order jackknife
#               (Estimate, s.e., 95%Lower, 95%Upper; rounded to 3 decimals
#               by SpadeR).
# Plus `pool_groups`: vegan::specpool(dune, dune.env$Management).

suppressMessages({
  library(vegan)
  library(iNEXT)
  library(SpadeR)
})
stopifnot(
  packageVersion('vegan')  == '2.7.8',
  packageVersion('iNEXT')  == '3.0.2',
  packageVersion('SpadeR') == '0.1.1' )


# Tables -------------------------------------------------------------------

mk <- function (Y, N) {
  m <- matrix(0, N, length(Y))
  for (j in seq_along(Y)) m[seq_len(Y[j]), j] <- j + 1
  m
}

data(dune, dune.env, BCI)

set.seed(75)
sim <- matrix(0, 60, 120)
p   <- stats::rbeta(120, 0.3, 2)
for (j in seq_len(120)) sim[, j] <- stats::rbinom(60, 1, p[j]) * stats::rpois(60, 4)
sim[, 1]   <- stats::rpois(60, 3) + 1    # in every sample
sim[60, ]  <- 0                          # an empty sample
sim[, 120] <- c(5, rep(0, 59))           # in one sample only
sim <- sim[, colSums(sim) > 0 | seq_len(120) == 1]

odd <- matrix(0, 6, 3)
odd[1, 1] <- 3; odd[2, 2] <- 1; odd[3, 3] <- 1

tables <- list(
  dune    = as.matrix(dune),
  bci     = as.matrix(BCI),
  sim     = sim,
  q2zero  = mk(c(1, 1, 1, 3, 5), 5),
  q1zero  = mk(c(2, 2, 3, 5), 5),
  q12zero = mk(c(3, 4, 5), 5),
  n2      = mk(c(1, 1, 2, 2, 1), 2),
  q1one   = mk(c(1, 3, 4), 5),
  odd     = odd )
for (nm in names(tables)) dimnames(tables[[nm]]) <- NULL


# References ---------------------------------------------------------------

sac <- function (s) {
  r <- list(richness = s$richness, sd = if (is.null(s$sd)) NA else s$sd)
  if (!is.null(s$individuals)) r$individuals <- s$individuals
  r
}

# summary()'s matrices; NULL where it fails (quantile() refuses the NaN
# that estimateR() gives ACE when every rare feature is a singleton). The
# means are kept as well.
pool_summary <- function (pa, keys) {
  s <- tryCatch(summary(pa), error = function (e) NULL)
  list(
    summary = if (!is.null(s))
      stats::setNames(lapply(keys, function (k) unname(as.matrix(s[[k]]))), keys),
    means = unname(pa$means) )
}

ref <- list()
for (nm in names(tables)) {

  x <- tables[[nm]]
  N <- nrow(x)
  out <- list()

  out$specaccum <- list(
    exact       = sac(specaccum(x, 'exact')),
    coleman     = sac(specaccum(x, 'coleman')),
    rarefaction = sac(specaccum(x, 'rarefaction')),
    collector   = sac(specaccum(x, 'collector')) )
  for (g in c('jack1', 'chao', 'jack2', 'boot'))
    out$specaccum[[paste0('uncond_', g)]] <-
      sac(suppressWarnings(specaccum(x, 'exact', conditioned = FALSE, gamma = g)))

  set.seed(1)
  perms <- t(replicate(20, sample(N)))
  r <- specaccum(x, 'random', permutations = perms)
  out$perms  <- perms
  out$random <- list(richness = r$richness, sd = r$sd, perm = unname(r$perm))

  out$specpool <- list(
    small = unlist(specpool(x)),
    large = unlist(specpool(x, smallsample = FALSE)) )

  if (N >= 3) {
    pa <- poolaccum(x, permutations = perms, minsize = 3)
    out$poolaccum <- pool_summary(pa, c('S', 'chao', 'jack1', 'jack2', 'boot'))
  }
  ea <- suppressWarnings(estaccumR(x, permutations = perms, parallel = 1))
  out$estaccumR <- pool_summary(ea, c('S', 'chao', 'ace'))

  inc <- c(N, colSums(x > 0)[colSums(x > 0) > 0])
  out$inext <- list(
    chao = tryCatch(
      unlist(ChaoRichness(inc, datatype = 'incidence_freq')),
      error = function (e) NULL ),
    asy  = tryCatch(
      iNEXT(inc, q = 0, datatype = 'incidence_freq', nboot = 0)$AsyEst[1, 'Estimator'],
      error = function (e) NULL ))

  sp <- tryCatch(
    ChaoSpecies(inc, datatype = 'incidence_freq', k = 10, conf = 0.95)$Species_table,
    error = function (e) NULL )
  if (!is.null(sp))
    out$spade <- unname(as.matrix(sp[c(2, 3, 5, 7, 8), ]))

  ref[[nm]] <- out
}

pool_groups <- specpool(dune, dune.env$Management)

versions <- c(
  R      = as.character(getRversion()),
  vegan  = as.character(packageVersion('vegan')),
  iNEXT  = as.character(packageVersion('iNEXT')),
  SpadeR = as.character(packageVersion('SpadeR')) )

saveRDS(
  list(
    tables = tables, ref = ref, management = as.character(dune.env$Management),
    pool_groups = pool_groups, versions = versions ),
  file.path('tests', 'full', 'expected', 'species_accumulation.rds'),
  version = 2 )
