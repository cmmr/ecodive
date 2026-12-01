# Writes tests/full/expected/alpha_wilcox.rds: base R's wilcox.test(conf.int
# = TRUE) results for the samples that test-alpha_test.r compares
# alpha_wilcoxon() with, as R 4.6.2 gives them, with the samples
# themselves.
#
# Why stored rather than called by the test: R 4.6.0 changed wilcox.test()
# (exact p-values given ties; (-Inf, Inf) when no interval of differences
# reaches the level), R-devel snapshots from 2026 have one or the other by
# revision, and R < 4.6 has neither. alpha_wilcoxon() gives R 4.6.2's
# results on every R. The samples are stored too: R's own rnorm() and
# runif() can differ in the last bit between platforms (FMA arithmetic on
# Apple silicon), and the test looks results up by identical() samples.
#
# Run from the package root with R >= 4.6.2 on x86-64:
#
#     Rscript data-raw/expected/alpha_wilcox.r
#
# Contents: x (test-alpha_test.r's 40 x 3 metrics, set.seed(48)), g (its
# groups), v, big and tb (the section's own samples), and `tests`, a list of
# list(a, b, conf.level, exact, result), result being wilcox.test()'s
# "htest" object for unname(a) against unname(b).

stopifnot(getRversion() >= '4.6.2')

# The samples, made as test-alpha_test.r made them.
set.seed(48)
n <- 40L
g <- rep(c('a', 'b', 'c'), c(14, 13, 13))
x <- cbind(
  shannon  = rnorm(n, 3) + 0.6 * (g == 'b'),
  observed = rpois(n, 30) + 6L * (g == 'c'),
  pielou   = runif(n) )
rownames(x) <- sprintf('S%02d', seq_len(n))

set.seed(2)
v <- c(rnorm(5), rnorm(6, 1))
set.seed(5)
big <- c(rnorm(60), rnorm(60, 0.4))
set.seed(6)
tb <- c(sample(1:12, 55, TRUE), sample(3:14, 58, TRUE))


tests <- list()
wt <- function (a, b, conf.level = 0.95, exact = NULL) {
  a <- unname(a); b <- unname(b)
  r <- suppressWarnings(wilcox.test(a, b, conf.int = TRUE, conf.level = conf.level, exact = exact))
  tests[[length(tests) + 1L]] <<- list(
    a = a, b = b, conf.level = conf.level, exact = exact, result = r )
}

# Exact, without ties: 5 vs 6 at three levels; 2 vs 3, where no interval
# reaches 0.99; 3 vs 3 at 0.9, where P(W <= 0) is 0.05 itself (R 4.6.2
# then takes the next rank).
for (cl in c(0.8, 0.95, 0.99)) wt(v[1:5], v[6:11], conf.level = cl)
wt(v[1:2], v[6:8], conf.level = 0.99)
wt(c(1.1, 2.3, 3.7), c(0.4, 2.9, 5.2), conf.level = 0.9)

# Every pair of groups, every metric (observed richness has ties); one
# group against the others pooled.
pairs <- list(c('a', 'b'), c('a', 'c'), c('b', 'c'))
for (k in colnames(x)) for (p in pairs) wt(x[g == p[[1]], k], x[g == p[[2]], k])
wt(x[g == 'b', 1], x[g != 'b', 1])

# Ties: p-values exact given them. alpha_wilcoxon()'s interval with ties
# is the normal approximation's (R >= 4.6 inverts the exact test given the
# ties instead), so that sample is also stored with exact = FALSE.
wt(c(3, 5, 5, 7, 8, 8), c(5, 6, 8, 9, 9, 10, 11))
wt(c(3, 5, 5, 7, 8, 8, 4), c(5, 6, 8, 9, 9, 10, 11, 4))
wt(c(3, 5, 5, 7, 8, 8, 4), c(5, 6, 8, 9, 9, 10, 11, 4), exact = FALSE)

# The normal approximation: 60 vs 60, and 55 vs 58 with ties.
for (cl in c(0.9, 0.95)) wt(big[1:60], big[61:120], conf.level = cl)
wt(tb[1:55], tb[56:113])


ref <- list(
  r_version = R.version.string, x = x, g = g, v = v, big = big, tb = tb,
  tests = tests )
saveRDS(ref, file.path('tests', 'full', 'expected', 'alpha_wilcox.rds'), version = 2)
