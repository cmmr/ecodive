# Writes tests/full/expected/hill_incidence.rds, and the same values as text
# under data-raw/expected/hill_incidence/: reference values for
# test-hill_incidence.r (hill_extrapolation(incidence = TRUE) and
# hill_standardize(incidence = TRUE)), so that the tests need no reference
# package.
#
# Run from the package root, with ecodive and iNEXT installed:
#
#     Rscript data-raw/expected/hill_incidence.r
#
# iNEXT is GPL: only its outputs are used, never its source.
# Generated with R 4.3.3 and iNEXT 3.0.2 (versions stored in `versions`).
#
# Incidence data (`freq`, each a named list of iNEXT's incidence_freq
# vectors: the number of sampling units T, then each feature's incidence
# frequency Y_i; the tests build a samples x features table from them):
#   ant       iNEXT's ant data (Chao et al. 2014's Example 2): five
#             elevations, T = 599, 230, 150, 200, 200.
#   ciliates  iNEXT's ciliates data (incidence_raw, three deserts), as
#             frequencies. `raw_equal`: whether iNEXT gives the same curves
#             for incidence_raw and incidence_freq.
#   sim       60 simulated samples x 120 features in three groups of 20
#             (R's RNG, seed 89; `sim_counts` and `sim_groups` hold the
#             table itself, counts not just presences).
#   edge      small assemblages: Q2 = 0; Q1 = 0; all singletons (T = 3);
#             Q1 = 1; a feature in every unit; and `small` (T = 6).
#
# Fields, for each name (`curves`, `cov`, `asy`, `info`), from
# iNEXT::iNEXT(freq, q = c(0, 1, 2), datatype = 'incidence_freq', nboot = 0):
#   curves   size_based (group, q, units, method, qD, SC).
#   cov      coverage_based (group, q, SC, units, method, qD).
#   asy      AsyEst (group, q, observed, estimate).
#   info     DataInfo (group, T, U, s_obs, SC, Q1 .. Q10).
#   estd     iNEXT::estimateD(datatype = 'incidence_freq') on ant and sim:
#            base 'size' and 'coverage', default and given levels (table,
#            group, q, base, given, units, method, SC, qD).
#   boot     The bootstrap, with iNEXT's own draws, for ant's h1500m (T =
#            200): set.seed(7), then iNEXT(..., size = boot$sizes, nboot =
#            200), whose draws are, settled from the outputs, each feature's
#            200 replicates in turn, rbinom(200, T, p_i), for the
#            assemblage p (Chao et al. 2014's: detected features' adjusted
#            incidence probabilities and ceiling(Q0) undetected ones) most
#            likely first: the first 200 replicates (draws1) give the size-
#            and coverage-based standard errors, the next 100 (draws2) the
#            asymptotes'. Then set.seed(5) and estimateD(..., nboot = 60) at
#            100 units and at coverage 0.95, each with draws_e. Standard
#            errors are (UCL - estimate) / qnorm(0.975).
#   se2000   iNEXT's standard errors with nboot = 2000 (set.seed(11)) for
#            ant's h1500m at 100, 200 and 400 units, and for the asymptotes
#            the root mean square of 20 runs' (set.seed(11 + k)).

library(ecodive)
library(iNEXT)
stopifnot(packageVersion('iNEXT') == '3.0.2')

dir <- file.path('data-raw', 'expected', 'hill_incidence')
dir.create(dir, showWarnings = FALSE)

# iNEXT's incidence code draws from R's RNG even with nboot = 0 (its point
# estimates don't depend on the draws), and on small assemblages it fails
# with some of them ("Error in yi[i]:(nT - 1) : NA/NaN argument"): retry
# with seeds 1, 2, ... until a call succeeds.
retry <- function (f) {
  for (s in 1:100) {
    set.seed(s)
    r <- tryCatch(f(), error = function (e) NULL)
    if (!is.null(r)) return (r)
  }
  stop('iNEXT failed with every seed.')
}


# Data -----------------------------------------------------------------------

data(ant, package = 'iNEXT')
data(ciliates, package = 'iNEXT')

cil_freq  <- lapply(ciliates, function (m) c(ncol(m), unname(rowSums(m))))
raw_equal <- isTRUE(all.equal(
  retry(function () iNEXT(ciliates, q = c(0, 1, 2), datatype = 'incidence_raw', nboot = 0))$iNextEst,
  retry(function () iNEXT(cil_freq, q = c(0, 1, 2), datatype = 'incidence_freq', nboot = 0))$iNextEst ))

set.seed(89)
sim_groups <- rep(c('a', 'b', 'c'), each = 20)
sim_counts <- t(vapply(seq_len(60), function (s) {
  p <- stats::rbeta(120, 0.3, 3) * c(a = 1, b = 0.6, c = 1.5)[[sim_groups[[s]]]]
  stats::rbinom(120, 1, pmin(p, 1)) * (1 + stats::rpois(120, 3))
}, numeric(120)))
dimnames(sim_counts) <- list(sprintf('s%02d', 1:60), sprintf('f%03d', 1:120))
sim_freq <- lapply(split(seq_len(60), sim_groups), function (i)
  c(length(i), unname(colSums(sim_counts[i, , drop = FALSE] > 0))))

freq <- list(
  ant      = lapply(ant, function (v) unname(v)),
  ciliates = cil_freq,
  sim      = sim_freq,
  edge     = list(
    q2_zero    = c(10, 1, 1, 1, 1, 3, 4, 7, 10),
    q1_zero    = c(10, 2, 2, 3, 4, 7, 10),
    singletons = c(3, 1, 1, 1, 1),
    q1_one     = c(4, 1, 2, 2, 3),
    every_unit = c(5, 5, 5, 2, 1, 1, 2),
    small      = c(6, 4, 1, 1, 3, 2, 1, 2, 3) ))


# Curves, asymptotes and data info ---------------------------------------------

curves <- cov <- asy <- info <- list()
for (nm in names(freq)) {
  o  <- retry(function () iNEXT(freq[[nm]], q = c(0, 1, 2), datatype = 'incidence_freq', nboot = 0))
  sb <- o$iNextEst$size_based
  cb <- o$iNextEst$coverage_based
  curves[[nm]] <- data.frame(
    group = as.character(sb$Assemblage), q = sb$Order.q, units = sb$t,
    method = tolower(as.character(sb$Method)), qD = sb$qD, SC = sb$SC,
    stringsAsFactors = FALSE )
  cov[[nm]] <- data.frame(
    group = as.character(cb$Assemblage), q = cb$Order.q, SC = cb$SC, units = cb$t,
    method = tolower(as.character(cb$Method)), qD = cb$qD, stringsAsFactors = FALSE )
  a <- o$AsyEst
  asy[[nm]] <- data.frame(
    group = as.character(a$Assemblage),
    q = match(a$Diversity, c('Species richness', 'Shannon diversity', 'Simpson diversity')) - 1,
    observed = a$Observed, estimate = a$Estimator, stringsAsFactors = FALSE )
  di <- retry(function () DataInfo(freq[[nm]], datatype = 'incidence_freq'))
  info[[nm]] <- data.frame(
    group = as.character(di$Assemblage), T = di$T, U = di$U, s_obs = di$S.obs, SC = di$SC,
    di[, paste0('Q', 1:10)], stringsAsFactors = FALSE )
  utils::write.csv(curves[[nm]], file.path(dir, paste0('curves_', nm, '.csv')), row.names = FALSE)
  utils::write.csv(cov[[nm]],    file.path(dir, paste0('cov_', nm, '.csv')),    row.names = FALSE)
  utils::write.csv(asy[[nm]],    file.path(dir, paste0('asy_', nm, '.csv')),    row.names = FALSE)
  utils::write.csv(info[[nm]],   file.path(dir, paste0('info_', nm, '.csv')),   row.names = FALSE)
}


# estimateD ----------------------------------------------------------------------

estd <- list()
for (nm in c('ant', 'sim')) {
  for (base in c('size', 'coverage')) {
    levels <- if (base == 'size') list(NULL, c(10, 150)) else list(NULL, c(0.8, 0.95, 0.99, 1))
    for (lv in levels) {
      e <- retry(function () estimateD(freq[[nm]], q = c(0, 1, 2), datatype = 'incidence_freq', base = base, level = lv, nboot = 0))
      estd[[length(estd) + 1L]] <- data.frame(
        table = nm, group = as.character(e$Assemblage), q = e$Order.q, base = base,
        given = !is.null(lv), units = e$t, method = tolower(as.character(e$Method)),
        SC = e$SC, qD = e$qD, stringsAsFactors = FALSE )
    }
  }
}
estd <- do.call(rbind, estd)
utils::write.csv(estd, file.path(dir, 'estimateD.csv'), row.names = FALSE)


# The bootstrap, with iNEXT's own draws -------------------------------------------

x  <- freq$ant$h1500m
T  <- x[[1]]
Y  <- x[-1]
Y  <- Y[Y > 0]
U  <- sum(Y)
Q1 <- sum(Y == 1); Q2 <- sum(Y == 2)
B   <- (T - 1) * Q1 / ((T - 1) * Q1 + 2 * Q2)
def <- Q1 / T * B
Q0  <- ceiling((T - 1) / T * Q1^2 / (2 * Q2))
lam <- def / sum(Y / T * (1 - Y / T)^T)
p   <- sort(c(Y / T * (1 - lam * (1 - Y / T)^T), rep(def / Q0, Q0)), decreasing = TRUE)
draw <- function (nb) matrix(stats::rbinom(length(p) * nb, T, rep(p, each = nb)), ncol = nb, byrow = TRUE)

z     <- stats::qnorm(0.975)
sizes <- c(1, 10, 50, 199, 200, 201, 300)
one   <- list(h1500m = x)
set.seed(7)
o <- iNEXT(one, q = c(0, 1, 2), datatype = 'incidence_freq', size = sizes, nboot = 200)
set.seed(7)
draws1 <- draw(200)
draws2 <- draw(100)
sb <- o$iNextEst$size_based
cb <- o$iNextEst$coverage_based
boot <- list(
  sizes  = sort(unique(sb$t)),
  p      = p,
  draws1 = draws1,
  draws2 = draws2,
  size   = data.frame(
    q = sb$Order.q, units = sb$t, se = (sb$qD.UCL - sb$qD) / z,
    sc_se = (sb$SC.UCL - sb$SC) / z, sc_clipped = sb$SC.UCL >= 1 | sb$SC.LCL <= 0 ),
  coverage = data.frame(q = cb$Order.q, units = cb$t, SC = cb$SC, se = (cb$qD.UCL - cb$qD) / z),
  asy_se = o$AsyEst$s.e. )

set.seed(5)
e_size <- estimateD(one, q = c(0, 1, 2), datatype = 'incidence_freq', base = 'size', level = 100, nboot = 60)
set.seed(5)
e_cov <- estimateD(one, q = c(0, 1, 2), datatype = 'incidence_freq', base = 'coverage', level = 0.95, nboot = 60)
set.seed(5)
boot$draws_e <- draw(60)
boot$estd_size_se <- (e_size$qD.UCL - e_size$qD) / z
boot$estd_cov_se  <- (e_cov$qD.UCL - e_cov$qD) / z
storage.mode(boot$draws1) <- storage.mode(boot$draws2) <- storage.mode(boot$draws_e) <- 'integer'
utils::write.csv(boot$size,     file.path(dir, 'boot_size.csv'),     row.names = FALSE)
utils::write.csv(boot$coverage, file.path(dir, 'boot_coverage.csv'), row.names = FALSE)


# Standard errors from 2,000 replicates --------------------------------------------

set.seed(11)
o  <- iNEXT(one, q = c(0, 1, 2), datatype = 'incidence_freq', size = c(100, 200, 400), nboot = 2000)
sb <- o$iNextEst$size_based
sb <- sb[sb$t %in% c(100, 200, 400), ]
asy_se <- sapply(1:20, function (k) {
  set.seed(11 + k)
  iNEXT(one, q = c(0, 1, 2), datatype = 'incidence_freq', size = 200, nboot = 2)$AsyEst$s.e.
})
se2000 <- list(
  asy  = data.frame(q = 0:2, se = sqrt(rowMeans(asy_se^2))),
  size = data.frame(q = sb$Order.q, units = sb$t, se = (sb$qD.UCL - sb$qD) / z) )


versions <- c(R = as.character(getRversion()), iNEXT = as.character(packageVersion('iNEXT')))
writeLines(paste(names(versions), versions), file.path(dir, 'versions.txt'))

saveRDS(
  list(
    freq = freq, raw_equal = raw_equal, sim_counts = sim_counts, sim_groups = sim_groups,
    curves = curves, cov = cov, asy = asy, info = info, estd = estd, boot = boot,
    se2000 = se2000, versions = versions ),
  file.path('tests', 'full', 'expected', 'hill_incidence.rds'),
  version = 2 )
