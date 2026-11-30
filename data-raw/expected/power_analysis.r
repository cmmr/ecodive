# Writes tests/full/expected/power_analysis.rds: inputs and reference
# results for test-power_analysis.r, so that the tests need no reference
# package. Base R's power.t.test() and power.anova.test() and prop.test()
# are called by the tests themselves.
#
# Run from the package root, in three steps:
#
#     Rscript data-raw/expected/power_analysis.r inputs   # the data, as CSV
#     python  data-raw/expected/power_analysis.py         # Python's outputs
#     Rscript data-raw/expected/power_analysis.r          # R's, and the .rds
#
# The data (written to data-raw/expected/power_analysis/ by the first step,
# every real number a hexadecimal float, read back exactly):
#
#   dm.csv      A pilot distance matrix (Bray-Curtis, from ecodive's bray())
#               of 24 simulated samples in two groups of 12, `a` with a
#               modest difference: the packed lower triangle, and groups.csv
#               the samples' groups.
#   alpha.csv   Shannon diversity of 30 samples in three groups of 10 (a, b,
#               c), with ties: the alpha tests' pilot.
#   comp.csv    Counts of 14 samples (groups A: 8, B: 6) of 7 taxa, from a
#               Dirichlet-multinomial (overdispersed); and comp0.csv, a
#               table of two groups of 4 with zeros in some taxa of one
#               group (for HMP's zero replacement).
#
# References (output only for GPL code; HMP's Apache-2.0 code is ported):
#
#   Python (power_analysis.py): scikit-bio 0.7.4's subsample_power() with a
#   PERMANOVA test function on dm.csv, and with mannwhitneyu on alpha.csv
#   (power curves, compared in distribution), its _calculate_power() and
#   confidence_bound() on fixed p-values; Evident 0.4.0's effect sizes and
#   power_analysis(); statsmodels 0.15.0's solve_power().
#
#   micropower 0.4 (GPL-2; run with vegan 2.6-4, whose adonis() it calls):
#   calcOmega2() of the pilot, and bootPower() power at three sizes
#   (2,000 bootstrap draws each), compared in distribution with
#   permanova_power(replace = TRUE).
#
#   vegan 2.7.8 adonis2() (GPL) on three single draws of
#   permanova_power(), with the permutations it used: F and p.
#
#   HMP 2.0.1 (Apache-2.0): DM.MoM() (pi, theta) and Xmcupo.sevsample()
#   and Xmcupo.effectsize() of comp.csv; Xmcupo.statistics.Hnull.Ha() on
#   comp0.csv's table, given through a replaced Dirichlet.multinomial() (so
#   the zero replacement and theta of the simulation are checked exactly);
#   and MC.Xmcupo.statistics() power at two sizes (2,000 studies each),
#   compared in distribution.
#
# Library paths: R_LIBS must give ecodive, micropower, HMP and vegan
# 2.7.8; MPLIB a library with vegan 2.6-4, for micropower.

dir  <- file.path('data-raw', 'expected', 'power_analysis')
args <- commandArgs(TRUE)
hexw <- function (x) ifelse(is.na(x), 'NA', sprintf('%a', x))
hex  <- function (x) as.numeric(ifelse(x == 'NA', NA, x))


if (identical(args, 'inputs')) {

  library(ecodive)
  dir.create(dir, showWarnings = FALSE, recursive = TRUE)

  # The pilot distance matrix.
  set.seed(83)
  lam <- matrix(rgamma(30, 2, 0.2), 24, 30, byrow = TRUE)
  lam[13:24, 1:6] <- lam[13:24, 1:6] * 1.6
  counts <- matrix(rpois(24 * 30, lam * rgamma(24 * 30, 4, 4)), 24, 30)
  dm <- bray(counts)
  write.csv(data.frame(d = hexw(as.vector(dm))), file.path(dir, 'dm.csv'), row.names = FALSE)
  write.csv(data.frame(group = rep(c('a', 'b'), each = 12)), file.path(dir, 'groups.csv'), row.names = FALSE)

  # Alpha diversity values, rounded to two decimals (ties).
  set.seed(8301)
  g  <- rep(c('a', 'b', 'c'), each = 10)
  sh <- round(rnorm(30, 3 + 0.35 * (g == 'b') + 0.2 * (g == 'c'), 0.4), 2)
  write.csv(data.frame(group = g, shannon = hexw(sh)), file.path(dir, 'alpha.csv'), row.names = FALSE)

  # Dirichlet-multinomial counts.
  set.seed(8302)
  rdm <- function (n, pi, theta, depth) {
    t(vapply(seq_len(n), function (i) {
      p <- rgamma(length(pi), pi * (1 - theta) / theta)
      stats::rmultinom(1, depth[[i]], p / sum(p))
    }, numeric(length(pi))))
  }
  piA <- c(0.30, 0.20, 0.15, 0.12, 0.10, 0.08, 0.05)
  piB <- c(0.22, 0.24, 0.15, 0.12, 0.12, 0.10, 0.05)
  comp <- rbind(
    rdm(8, piA, 0.02, sample(800:1500, 8)),
    rdm(6, piB, 0.03, sample(800:1500, 6)) )
  write.csv(
    data.frame(group = rep(c('A', 'B'), c(8, 6)), comp),
    file.path(dir, 'comp.csv'), row.names = FALSE )
  comp0 <- rbind(
    rdm(4, c(0.5, 0.3, 0.2, 0, 0), 0.05, rep(60, 4)),
    rdm(4, c(0.3, 0.2, 0.2, 0.2, 0.1), 0.05, rep(80, 4)) )
  write.csv(
    data.frame(group = rep(c('A', 'B'), each = 4), comp0),
    file.path(dir, 'comp0.csv'), row.names = FALSE )

  quit(save = 'no')
}


#----------------------------------------------------------
# References from R.
#----------------------------------------------------------
library(ecodive)
stopifnot(
  packageVersion('HMP')        == '2.0.1',
  packageVersion('micropower') == '0.4',
  packageVersion('vegan')      == '2.7.8' )

dvec  <- hex(read.csv(file.path(dir, 'dm.csv'), colClasses = 'character')$d)
grp   <- read.csv(file.path(dir, 'groups.csv'))$group
alpha <- read.csv(file.path(dir, 'alpha.csv'), colClasses = c('character', 'character'))
alpha$shannon <- hex(alpha$shannon)
comp  <- read.csv(file.path(dir, 'comp.csv'))
comp0 <- read.csv(file.path(dir, 'comp0.csv'))

n  <- length(grp)
dm <- structure(dvec, Size = n, class = 'dist', Diag = FALSE, Upper = FALSE)
D  <- as.matrix(dm)


#----------------------------------------------------------
# micropower: calcOmega2() and bootPower(), in a separate
# R process with vegan 2.6-4.
#----------------------------------------------------------
mp_script <- tempfile(fileext = '.R')
mp_out    <- tempfile(fileext = '.rds')
saveRDS(D, mp_in <- tempfile(fileext = '.rds'))
writeLines(c(
  'suppressMessages(library(micropower))',
  'stopifnot(packageVersion("vegan") == "2.6.4", packageVersion("micropower") == "0.4")',
  sprintf('D <- readRDS("%s")', mp_in),
  sprintf('g <- rep(1:2, each = %d)', n / 2),
  'nm <- paste0("g", g, "s", ave(g, g, FUN = seq_along))',
  'dimnames(D) <- list(nm, nm)',
  'set.seed(8303)',
  'pw <- sapply(c(4L, 6L, 9L), function (s) {',
  '  b <- suppressMessages(bootPower(list(pilot = D), boot_number = 2000, subject_group_vector = c(s, s), alpha = 0.05))',
  '  mean(b$p < 0.05)',
  '})',
  sprintf('saveRDS(list(omega2 = calcOmega2(D), boot_sizes = c(4L, 6L, 9L), boot_power = pw, boot_n = 2000L), "%s")', mp_out) ),
  mp_script )
mplib <- Sys.getenv('MPLIB')
stopifnot(nzchar(mplib))
rc <- system2(
  file.path(R.home('bin'), 'Rscript'), mp_script,
  env = paste0('R_LIBS=', paste(c(mplib, strsplit(Sys.getenv('R_LIBS'), ':')[[1]]), collapse = ':')) )
stopifnot(rc == 0)
micropower <- readRDS(mp_out)


#----------------------------------------------------------
# vegan::adonis2() on single draws of permanova_power():
# draws 1 to 3 of size index 2 (5 subjects per group) of
# 50 draws, seed 7, 199 permutations.
#----------------------------------------------------------
codes <- as.integer(factor(grp)) - 1L
idx   <- .Call(ecodive:::C_power_draws, codes, c(5L, 5L), c(1L, 50L, 7L, 0L))
adonis <- lapply(1:3, function (b) {
  i  <- idx[, b]
  sd <- ecodive:::pair_seed(7L, 1L * 50L + b)
  pm <- .Call(ecodive:::C_perm_indices, 10L, 199L, NULL, sd)
  a  <- vegan::adonis2(stats::as.dist(D[i, i]) ~ g, data.frame(g = grp[i]), permutations = t(pm))
  list(idx = i, f = a$F[[1]], p = a$`Pr(>F)`[[1]], r2 = a$R2[[1]])
})


#----------------------------------------------------------
# HMP.
#----------------------------------------------------------
cmat <- as.matrix(comp[, -1])
gA   <- cmat[comp$group == 'A', ]
gB   <- cmat[comp$group == 'B', ]
fitA <- HMP::DM.MoM(gA)
fitB <- HMP::DM.MoM(gB)
sev  <- HMP::Xmcupo.sevsample(list(gA, gB))
eff  <- HMP::Xmcupo.effectsize(list(gA, gB))

# Hnull.Ha on a given table: Dirichlet.multinomial() returns comp0's rows.
c0  <- as.matrix(comp0[, -1])
tabs <- list(c0[1:4, ], c0[5:8, ])
k <- 0L
utils::assignInNamespace('Dirichlet.multinomial', function (Nrs, shape) {
  k <<- k + 1L
  tabs[[k]]
}, 'HMP')
gp <- list(
  list(pi = colSums(tabs[[1]]) / sum(tabs[[1]]), theta = 0.05, nrs = rowSums(tabs[[1]])),
  list(pi = colSums(tabs[[2]]) / sum(tabs[[2]]), theta = 0.05, nrs = rowSums(tabs[[2]])) )
hnull <- HMP:::Xmcupo.statistics.Hnull.Ha(gp)

# Monte Carlo power with HMP's own Dirichlet.multinomial().
utils::assignInNamespace('Dirichlet.multinomial', function (Nrs, shape) {
  dmData <- matrix(0, length(Nrs), length(shape))
  for (i in seq_along(Nrs))
    dmData[i, ] <- stats::rmultinom(1, Nrs[i], dirmult::rdirichlet(1, shape))
  dmData
}, 'HMP')
set.seed(8304)
mc_pi    <- rbind(c(0.40, 0.30, 0.20, 0.10), c(0.32, 0.30, 0.20, 0.18))
mc_theta <- c(0.02, 0.02)
mc_sizes <- c(4L, 8L)
mc_power <- sapply(mc_sizes, function (s) {
  pv <- HMP::MC.Xmcupo.statistics(
    list(rep(1000, s), rep(1000, s)), numMC = 2000, group.pi = mc_pi,
    group.theta = mc_theta, siglev = 0.05 )
  pv * 2001 - 1   # exceedances: HMP returns (x + 1) / (numMC + 1)
}) / 2000

hmp <- list(
  pi = rbind(A = fitA$pi, B = fitB$pi), theta = c(A = fitA$theta, B = fitB$theta),
  statistic = sev[['Xmcupo statistics']], p = sev[['p value']],
  phi = unname(eff[['Modified-Cramer Phi']]), cramer = unname(eff[['Cramer Phi']]),
  comp0 = c0, hnull = hnull,
  mc_pi = mc_pi, mc_theta = mc_theta, mc_sizes = mc_sizes, mc_power = mc_power, mc_n = 2000L )


#----------------------------------------------------------
# Python's outputs.
#----------------------------------------------------------
rd <- function (f) read.csv(file.path(dir, f), colClasses = 'character')
num <- function (df) { df[] <- lapply(df, function (v) if (all(grepl('^-?0x|^NA$|^nan$|^inf$', v))) hex(v) else v); df }
py <- list(
  skbio_perm   = num(rd('py_skbio_permanova.csv')),
  skbio_mwu    = num(rd('py_skbio_mannwhitney.csv')),
  skbio_calc   = num(rd('py_skbio_calc.csv')),
  evident      = num(rd('py_evident.csv')),
  evident_n    = num(rd('py_evident_n.csv')) )


#----------------------------------------------------------
# The fixture.
#----------------------------------------------------------
saveRDS(
  list(
    dm = dvec, groups = grp, alpha = alpha, comp = comp, comp0 = comp0,
    micropower = micropower, adonis = adonis, hmp = hmp, py = py ),
  file.path('tests', 'full', 'expected', 'power_analysis.rds'), version = 2 )
