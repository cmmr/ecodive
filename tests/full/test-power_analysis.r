# permanova_power(), alpha_power() and composition_power().
#
# References (data-raw/expected/power_analysis.r and .py, folded into
# expected/power_analysis.rds):
#   * micropower 0.4 (GPL-2, output only): calcOmega2() of the pilot, and
#     bootPower() power at three sizes (in distribution);
#   * vegan::adonis2() on three single draws, with the same permutations: F,
#     R^2 and p exactly;
#   * scikit-bio 0.7.4's subsample_power() with PERMANOVA, Welch's t-test
#     and Kruskal-Wallis (in distribution);
#   * Evident 0.4.0's effect sizes and power, and statsmodels' solve_power();
#   * HMP 2.0.1: DM.MoM(), Xmcupo.sevsample(), Xmcupo.effectsize(),
#     Xmcupo.statistics.Hnull.Ha() on a given table, and MC.Xmcupo.statistics()
#     power (in distribution).
# Base R's power.t.test(), power.anova.test() and prop.test() are called
# here.

E <- readRDS(file.path('expected', 'power_analysis.rds'))

rel <- function (a, b) max(abs(a - b) / pmax(abs(b), 1e-300))
q   <- function (expr) suppressWarnings(expr)
A   <- function (x, nm) attr(x, nm, exact = TRUE)

# Within k Monte Carlo standard errors of each other: power p1 from n1
# draws and p2 from n2 (with a floor, for powers of 0 or 1).
mc_close <- function (p1, n1, p2, n2, k = 3.5) {
  p  <- (p1 * n1 + p2 * n2) / (n1 + n2)
  se <- sqrt(pmax(p * (1 - p), 0.01) * (1 / n1 + 1 / n2))
  all(abs(p1 - p2) <= k * se)
}

n   <- length(E$groups)
dm  <- structure(E$dm, Size = n, class = 'dist', Diag = FALSE, Upper = FALSE)
D   <- as.matrix(dm)
grp <- E$groups
codes <- as.integer(factor(grp)) - 1L


#--------------------------------------------------
# The pilot's effect size: micropower's calcOmega2(),
# and permanova()'s F and R^2.
#--------------------------------------------------
pw <- permanova_power(dm, grp, sizes = c(3, 6), n_draws = 20, permutations = 49, cpus = 2)
expect_true(rel(A(pw, 'omega_squared'), E$micropower$omega2) < 1e-12)
pm <- permanova(dm, grp, permutations = 0)
expect_true(rel(A(pw, 'statistic'), unname(pm$statistic)) < 1e-12)
expect_true(rel(A(pw, 'r_squared'), pm$r2) < 1e-12)
expect_inherits(pw, 'ecodive_power')
expect_identical(names(pw), c('size', 'n_total', 'power', 'lower', 'upper', 'statistic', 'r_squared', 'omega_squared'))
expect_identical(pw$size, c(3L, 6L))
expect_identical(pw$n_total, c(6L, 12L))
expect_identical(A(pw, 'method'), 'permanova_power')
expect_identical(A(pw, "permutations"), 49L)
expect_identical(A(pw, 'n_draws'), 20L)
expect_false(A(pw, 'replace'))


#--------------------------------------------------
# Single draws, exactly: the drawn subjects, and their
# F, R^2 and p against vegan::adonis2() (same
# permutations) and permanova() (same seed).
#--------------------------------------------------
sizes <- matrix(c(4L, 5L, 6L), 3, 2)
res <- .Call(C_permanova_power, E$dm, codes, sizes, c(50L, 199L, 7L, 0L, 2L))
idx <- .Call(C_power_draws, codes, c(5L, 5L), c(1L, 50L, 7L, 0L))
for (b in 1:3) {
  a <- E$adonis[[b]]
  expect_identical(idx[, b], a$idx)
  expect_true(rel(res$f[b, 2], a$f) < 1e-12)
  expect_true(rel(res$r2[b, 2], a$r2) < 1e-12)
  expect_identical(res$p[b, 2], a$p)
}
for (b in 1:12) {
  i  <- idx[, b]
  pb <- permanova(stats::as.dist(D[i, i]), grp[i], permutations = 199, seed = pair_seed(7L, 50L + b))
  expect_identical(unname(pb$statistic), res$f[b, 2])
  expect_identical(pb$p_value, res$p[b, 2])
  ssw <- (1 - pb$r2) * pb$table$SumOfSqs[[3]]
  w2  <- (pb$table$SumOfSqs[[1]] - ssw / 8) / (pb$table$SumOfSqs[[3]] + ssw / 8)
  expect_true(abs(res$omega2[b, 2] - w2) < 1e-12)
}

# Power counts p < alpha strictly (scikit-bio's _calculate_power()): with
# 199 permutations, p = 10 / 200 = 0.05 is not significant at 0.05.
expect_true(any(res$p == 0.05))
pw <- permanova_power(dm, grp, sizes = 4:6, n_draws = 50, permutations = 199, seed = 7, cpus = 1)
expect_identical(pw$power, colSums(res$p < 0.05) / 50)
expect_true(rel(pw$statistic, colMeans(res$f)) < 1e-12)
expect_true(rel(pw$omega_squared, colMeans(res$omega2)) < 1e-12)
for (i in seq_len(nrow(E$py$skbio_calc)))
  expect_identical(E$py$skbio_calc$power[[i]], as.numeric(E$py$skbio_calc$k[[i]]) / 100)

# Wilson's interval, as prop.test(correct = FALSE).
for (k in c(0, 3, 25, 49, 50)) {
  ci <- power_wilson(k, 50, 0.9)
  pt <- suppressWarnings(stats::prop.test(k, 50, conf.level = 0.9, correct = FALSE)$conf.int)
  expect_true(abs(ci$lower - pt[[1]]) < 1e-12 && abs(ci$upper - pt[[2]]) < 1e-12)
}


#--------------------------------------------------
# In distribution: scikit-bio's subsample_power() with
# PERMANOVA, and micropower's bootPower() (with
# replacement, 999 permutations, as adonis()).
#--------------------------------------------------
sk <- E$py$skbio_perm
pw <- permanova_power(dm, grp, sizes = as.integer(sk$size), n_draws = 1000, permutations = 199, seed = 1)
expect_true(mc_close(pw$power, 1000, sk$power, as.numeric(sk$n[[1]])))

mp <- E$micropower
pw <- permanova_power(dm, grp, sizes = mp$boot_sizes, n_draws = 1000, replace = TRUE, seed = 2)
expect_true(mc_close(pw$power, 1000, mp$boot_power, mp$boot_n))
expect_true(A(pw, 'replace'))


#--------------------------------------------------
# The null, and a strong effect.
#--------------------------------------------------
# The null: power from one pilot depends on how its groups happen to
# differ, so average over 30 random groupings of an iid pilot. With 99
# permutations and 5 vs 5 subjects (126 distinct splits), p < 0.05 when at
# most 3 permutations reach F: expected mean(pbinom(3, 99, (1:126) / 126)).
set.seed(831)
xn  <- matrix(rnorm(200 * 4), 200, 4)
dn  <- dist(xn)
nul <- vapply(1:30, function (k) {
  gk <- sample(rep(c('u', 'v'), 100))
  permanova_power(dn, gk, sizes = 5, n_draws = 200, permutations = 99, seed = k)$power
}, 0)
expect_true(abs(mean(nul) - mean(stats::pbinom(3, 99, (1:126) / 126))) < 0.015)

gn <- rep(c('u', 'v'), 100)
xs <- xn
xs[gn == 'v', 1] <- xs[gn == 'v', 1] + 2
ps <- permanova_power(dist(xs), gn, sizes = c(3, 5, 8, 12), n_draws = 300, permutations = 99)
expect_true(all(diff(ps$power) > 0))
expect_true(ps$power[[4]] > 0.9)


#--------------------------------------------------
# The same for any cpus.
#--------------------------------------------------
r1 <- permanova_power(dm, grp, n_draws = 120, permutations = 49, cpus = 1)
for (cp in c(2, 4))
  expect_identical(permanova_power(dm, grp, n_draws = 120, permutations = 49, cpus = cp), r1)
expect_identical(r1$size, c(3L, 4L, 5L, 6L, 7L, 8L, 9L, 10L, 11L))  # 3 to 12 - 1
r1 <- permanova_power(dm, grp, n_draws = 120, permutations = 49, replace = TRUE, cpus = 1)
expect_identical(max(r1$size), 24L)
expect_identical(permanova_power(dm, grp, n_draws = 120, permutations = 49, replace = TRUE, cpus = 4), r1)


#--------------------------------------------------
# Unequal sizes, data, and edge cases.
#--------------------------------------------------
meta <- data.frame(g = grp, row.names = paste0('S', seq_len(n)))
dmn  <- dm
attr(dmn, 'Labels') <- rownames(meta)
su  <- cbind(b = c(6L, 8L), a = c(3L, 4L))
pu  <- permanova_power(dmn, 'g', meta, sizes = su, n_draws = 40, permutations = 49)
expect_identical(names(pu)[1:3], c('n_a', 'n_b', 'n_total'))
expect_identical(pu$n_a, c(3L, 4L))
expect_identical(pu$n_total, c(9L, 12L))
expect_identical(no_display(pu), no_display(permanova_power(dm, grp, sizes = cbind(c(3L, 4L), c(6L, 8L)), n_draws = 40, permutations = 49)))
expect_identical(A(pu, 'display')$title, 'PERMANOVA Power')
expect_identical(A(permanova_power(bray(abs(xn[1:20, ])), gn[1:20], sizes = 3, n_draws = 5, permutations = 49), 'display')$title,
                 'PERMANOVA Power of Bray-Curtis Dissimilarity')

p2 <- permanova_power(dm, grp, sizes = 2, n_draws = 30, permutations = 49)
expect_identical(p2$power, 0)  # 2 vs 2: at most 3 distinct F values
expect_true(is.finite(p2$statistic))

expect_error(permanova_power(dm, grp, sizes = 13, permutations = 49), 'Group "a" has 12 samples')
expect_silent(permanova_power(dm, grp, sizes = 13, n_draws = 5, permutations = 49, replace = TRUE))
expect_error(permanova_power(dm, rep('a', n)), 'at least two different')
expect_error(permanova_power(dm, as.numeric(factor(grp))), 'categorical')
expect_error(permanova_power(dm, grp, permutations = 10), 'no p-value can be below')
expect_error(permanova_power(dm, grp, permutations = matrix(1:24, 1)), 'whole number from 1')
expect_error(permanova_power(dm, grp, sizes = cbind(x = 3, y = 3)), 'named by the groups')
expect_error(permanova_power(dm, grp, sizes = cbind(3, 3, 3)), 'one column per group')
expect_error(permanova_power(dm, grp, sizes = 1), 'more samples in all than groups')
expect_error(permanova_power(dm, grp, sizes = 2.5), 'whole numbers')
expect_error(permanova_power(dm, grp, n_draws = 0), '`n_draws`')
expect_error(permanova_power(dm, grp, alpha = 1), '`alpha`')
expect_error(permanova_power(dm, grp, replace = NA), '`replace`')
expect_error(permanova_power(stats::as.dist(D[1:2, 1:2]), grp[1:2]), 'at least 3 samples')
expect_error(permanova_power(dist(matrix(0, 6, 2)), rep(1:2, 3) > 1, sizes = 2), 'All distances')
expect_error(permanova_power(dm, c(rep('a', n - 1), 'b')), 'Group "b" has only 1 sample')

# All distances of a draw 0: NA, counted as not significant.
z <- dist(rbind(matrix(0, 3, 2), matrix(1, 3, 2)))
pz <- q(permanova_power(z, rep(c('a', 'b'), 3), sizes = 2, n_draws = 10, permutations = 49, replace = TRUE))
expect_true(pz$power >= 0 && pz$power <= 1)

# Printing and plotting.
out <- capture.output(print(pw))
expect_true(any(grepl('PERMANOVA Power', out)) && any(grepl('pilot omega\\^2', out)))

titles <- function (x, ...) {
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off())
  grDevices::dev.control('enable')
  v <- withVisible(plot(x, ...))
  expect_identical(v$value, x)
  expect_false(v$visible)
  txt <- unlist(lapply(grDevices::recordPlot()[[1]], function (op) {
    a <- unlist(op[[2]], recursive = TRUE)
    a[vapply(a, is.character, logical(1))]
  }))
  gsub('\n', ' ', unique(unlist(txt)))
}
expect_true('PERMANOVA Power' %in% titles(pu))
expect_true('PERMANOVA Power' %in% titles(pw, col = 'red', legend = NULL))
expect_error(plot(pw[0, ]), 'no rows')



#==================================================
# alpha_power()
#==================================================
al <- E$alpha
ab <- al[al$group %in% c('a', 'b'), ]
ev <- E$py$evident
evn <- E$py$evident_n


#--------------------------------------------------
# Closed form: Evident's effect sizes and power, base
# R's power.t.test() and power.anova.test().
#--------------------------------------------------
r2 <- alpha_power(ab$shannon, ab$group, sizes = c(2, 4, 6, 10, 20, 40))
e2 <- ev[ev$groups == 'a-b', ]
expect_true(rel(A(r2, 'effect_size'), e2$effect[[1]]) < 1e-12)
expect_identical(A(r2, 'effect_type'), 'cohen_d')
expect_identical(A(r2, 'test'), 'alpha_ttest')
expect_true(A(r2, 'analytic'))
expect_identical(A(r2, 'n_draws'), NA_integer_)
expect_true(rel(r2$power[match(as.numeric(e2$total) / 2, r2$size)], e2$power) < 1e-10)
bt <- vapply(r2$size, function (s) stats::power.t.test(n = s, delta = A(r2, 'effect_size'), strict = TRUE)$power, 0)
expect_true(rel(r2$power, bt) < 1e-12)
expect_true(all(is.na(r2$lower)) && all(is.na(r2$upper)))

r3 <- alpha_power(al$shannon, al$group, sizes = c(4, 6, 10, 20, 40))
e3 <- ev[ev$groups == 'a-b-c', ]
expect_true(rel(A(r3, 'effect_size'), e3$effect[[1]]) < 1e-12)
expect_identical(A(r3, 'effect_type'), 'cohen_f')
expect_identical(A(r3, 'test'), 'alpha_lm')
# statsmodels takes scipy's noncentral F, which differs from R's pf() in
# the tenth digit.
expect_true(rel(r3$power, e3$power) < 1e-8)
f  <- A(r3, 'effect_size')
ba <- vapply(r3$size, function (s) stats::power.anova.test(groups = 3, n = s, between.var = f^2 * 3 / 2, within.var = 1)$power, 0)
expect_true(rel(r3$power, ba) < 1e-12)

# Solving for the size: statsmodels' continuous solution, Evident's total,
# and the smallest whole size that reaches the target.
s2 <- alpha_power(ab$shannon, ab$group, power = 0.8)
n2 <- A(s2, 'size_required')
expect_true(abs(power_root(A(s2, 'effect_size'), 2, 0.05, 0.8, 'cohen_d') - evn$n_cont[[1]]) < 1e-6)
expect_identical(unname(2 * n2), evn$total[[1]])
expect_identical(A(s2, 'power_target'), 0.8)
s3 <- alpha_power(al$shannon, al$group, power = 0.8)
n3 <- A(s3, 'size_required')
expect_true(abs(power_root(A(s3, 'effect_size'), 3, 0.05, 0.8, 'cohen_f') - evn$n_cont[[2]]) < 1e-6)
expect_true(abs(3 * power_root(A(s3, 'effect_size'), 3, 0.05, 0.8, 'cohen_f') - evn$total[[2]]) < 1e-6)
for (cs in list(list(s2, 2, 'cohen_d'), list(s3, 3, 'cohen_f'))) {
  nr <- A(cs[[1]], 'size_required')
  es <- A(cs[[1]], 'effect_size')
  expect_true(power_analytic(es, matrix(nr, 1, cs[[2]]), 0.05, cs[[3]]) >= 0.8)
  expect_true(power_analytic(es, matrix(nr - 1, 1, cs[[2]]), 0.05, cs[[3]]) < 0.8)
  expect_true(nr %in% cs[[1]]$size)
}

# No pilot: an effect size, and the number of groups.
d5 <- alpha_power(effect_size = 0.5, power = 0.8)
expect_identical(unname(A(d5, 'size_required')), 64)
expect_identical(max(d5$size), 64L)
f3 <- alpha_power(effect_size = 0.25, groups = 3, sizes = c(10, 20))
expect_true(rel(f3$power, vapply(c(10, 20), function (s)
  stats::power.anova.test(groups = 3, n = s, between.var = 0.25^2 * 3 / 2, within.var = 1)$power, 0)) < 1e-12)
expect_identical(A(f3, 'display')$title, 'Power of One-Way ANOVA')
expect_identical(A(d5, 'display')$title, "Power of Student's t-test")
fu <- alpha_power(effect_size = 0.5, sizes = cbind(x = c(10, 20), y = c(20, 40)))
expect_identical(names(fu)[1:3], c('n_x', 'n_y', 'n_total'))
tu <- stats::pt(stats::qt(0.975, 28), 28, ncp = 0.5 * sqrt(200 / 30), lower.tail = FALSE) +
      stats::pt(-stats::qt(0.975, 28), 28, ncp = 0.5 * sqrt(200 / 30))
expect_true(rel(fu$power[[1]], tu) < 1e-12)
expect_equal(alpha_power(effect_size = 0, power = 0.8, sizes = 5)$power, 0.05)
expect_identical(unname(A(alpha_power(effect_size = 0, power = 0.8, sizes = 5), 'size_required')), Inf)
expect_true(alpha_power(effect_size = 3, power = 0.5)$size[[1]] == 2)


#--------------------------------------------------
# Resampling: each draw tested as alpha_test() tests
# it, by the same kernels.
#--------------------------------------------------
v3 <- al$shannon
g3 <- factor(al$group)
g2 <- factor(ab$group)
for (id in c('alpha_wilcoxon', 'alpha_ttest')) {
  p   <- alpha_power_draws(ab$shannon, g2, c(4L, 6L), 1L, 20L, id, 5L, 2L)
  idx <- .Call(C_power_draws, as.integer(g2) - 1L, c(4L, 6L), c(1L, 20L, 5L, 0L))
  ref <- vapply(1:20, function (b) {
    i <- idx[, b]
    if (id == 'alpha_wilcoxon') alpha_wilcoxon(ab$shannon[i], g2[i], cpus = 1)$p_value
    else alpha_ttest(ab$shannon[i], g2[i], cpus = 1)$p_value
  }, 0)
  expect_identical(p, ref, info = id)
}
idx <- .Call(C_power_draws, as.integer(g3) - 1L, c(3L, 4L, 5L), c(2L, 20L, 5L, 0L))
p   <- alpha_power_draws(v3, g3, c(3L, 4L, 5L), 2L, 20L, 'alpha_kruskal', 5L, 2L)
ref <- vapply(1:20, function (b) alpha_kruskal(v3[idx[, b]], g3[idx[, b]], cpus = 1)$p_value, 0)
expect_identical(p, ref)
p   <- alpha_power_draws(v3, g3, c(3L, 4L, 5L), 2L, 20L, 'alpha_lm', 5L, 2L)
ref <- vapply(1:20, function (b) {
  i <- idx[, b]
  alpha_lm(v3[i], ~ g, data.frame(g = g3[i]), cpus = 1)$p_value[[1]]
}, 0)
expect_true(rel(p, ref) < 1e-10)

# In distribution: scikit-bio's subsample_power() with Welch's t-test and
# Kruskal-Wallis.
sk <- E$py$skbio_mwu
st <- sk[sk$test == 'ttest', ]
rt <- alpha_power(ab$shannon, ab$group, test = 'ttest', analytic = FALSE, sizes = as.integer(st$size), n_draws = 2000, seed = 1)
expect_true(mc_close(rt$power, 2000, st$power, 1000))
expect_false(A(rt, 'analytic'))
expect_identical(A(rt, 'display')$title, 'Power of Welch t-test')
sk3 <- sk[sk$test == 'kruskal', ]
rk <- alpha_power(al$shannon, al$group, test = 'kruskal', sizes = as.integer(sk3$size), n_draws = 2000, seed = 2)
expect_true(mc_close(rk$power, 2000, sk3$power, 1000))
expect_identical(A(rk, 'display')$title, 'Power of Kruskal-Wallis Test')
expect_identical(A(rk, 'effect_type'), 'cohen_f')

# Several metrics, NA dropped, data, any cpus.
X <- cbind(shannon = al$shannon, rich = round(al$shannon * 10))
X[5, 2] <- NA
meta3 <- data.frame(grp = al$group)
w1 <- q(alpha_power(X[al$group != 'c', ], 'grp', meta3[al$group != 'c', , drop = FALSE], test = 'wilcoxon', n_draws = 200, cpus = 1))
expect_identical(names(w1)[1:2], c('metric', 'size'))
expect_identical(unique(w1$metric), c('shannon', 'rich'))
expect_identical(max(w1$size[w1$metric == 'rich']), 8L)  # a has 9 values left
expect_identical(names(A(w1, 'effect_size')), c('shannon', 'rich'))
expect_warning(alpha_power(X, 'grp', meta3, test = 'kruskal', n_draws = 10), 'rich')
for (cp in c(2, 4))
  expect_identical(q(alpha_power(X[al$group != 'c', ], 'grp', meta3[al$group != 'c', , drop = FALSE], test = 'wilcoxon', n_draws = 200, cpus = cp)), w1)
k1 <- q(alpha_power(X, 'grp', meta3, test = 'lm', analytic = FALSE, n_draws = 150, cpus = 1))
expect_identical(q(alpha_power(X, 'grp', meta3, test = 'lm', analytic = FALSE, n_draws = 150, cpus = 4)), k1)
m3 <- q(alpha_power(X, 'grp', meta3, sizes = c(5, 10)))
expect_identical(nrow(m3), 4L)
expect_identical(A(m3, 'test'), 'alpha_lm')
expect_true(any(grepl('shannon', titles(m3))))
expect_true('Power of One-Way ANOVA' %in% titles(s3))
expect_true(any(grepl("Student's t-test", capture.output(print(s2)))))

# Errors.
expect_error(alpha_power(), 'or an `effect_size`')
expect_error(alpha_power(effect_size = 0.5, analytic = FALSE), 'needs the pilot')
expect_error(alpha_power(ab$shannon, ab$group, test = 'wilcoxon', power = 0.8), 'needs the closed form')
expect_error(alpha_power(ab$shannon, ab$group, test = 'wilcoxon', analytic = TRUE), 'no closed-form power')
expect_error(alpha_power(ab$shannon, ab$group, analytic = FALSE, effect_size = 1), 'is for the closed form')
expect_error(alpha_power(al$shannon, al$group, test = 'ttest'), 'compares two groups')
expect_error(alpha_power(al$shannon, al$group, test = 'cor'), 'supports the tests')
expect_error(alpha_power(ab$shannon, ab$group, test = 'wilcoxon', sizes = 11), 'Group "a" has 10 samples')
expect_error(alpha_power(effect_size = 0.5, groups = 1.5), 'number of groups')
expect_error(alpha_power(effect_size = -1), '`effect_size`')
expect_error(alpha_power(effect_size = 0.5, power = 1), '`power`')
expect_error(alpha_power(ab$shannon, ab$group, analytic = NA), '`analytic`')
expect_error(q(alpha_power(c(1, 2, NA, NA), c('a', 'a', 'b', 'b'), test = 'wilcoxon', sizes = 1)), 'Group "b" has no values')
expect_error(alpha_power(ab$shannon, rep('a', 20)), 'at least two')

# n = 2 per group, and ties.
t2 <- alpha_power(c(1, 1, 2, 2, 3, 3), c('a', 'a', 'a', 'b', 'b', 'b'), test = 'wilcoxon', sizes = 2, n_draws = 50)
expect_identical(t2$power, 0)
expect_identical(A(t2, 'effect_type'), 'cohen_d')



#==================================================
# composition_power()
#==================================================
H  <- E$hmp
cm <- as.matrix(E$comp[, -1])
cg <- E$comp$group


#--------------------------------------------------
# HMP's estimates and statistics, exactly.
#--------------------------------------------------
xs <- composition_xmcupo(cm, cg)
expect_true(rel(t(xs$pi), unname(H$pi)) < 1e-12)
expect_true(rel(xs$theta, unname(H$theta)) < 1e-12)
expect_true(rel(xs$statistic, H$statistic) < 1e-12)
cp <- composition_power(cm, cg, sizes = c(3, 6), n_draws = 50)
expect_true(rel(A(cp, 'statistic'), H$statistic) < 1e-12)
expect_true(rel(A(cp, 'phi'), H$phi) < 1e-12)
expect_true(rel(unname(A(cp, 'pi')), unname(H$pi)) < 1e-12)
expect_true(rel(unname(A(cp, 'theta')), unname(H$theta)) < 1e-12)
expect_identical(A(cp, 'df'), 2 * 6)
expect_identical(A(cp, 'method'), 'composition_power')
expect_identical(dimnames(A(cp, 'pi')), list(c('A', 'B'), paste0('X', 1:7)))

# Xmcupo.statistics.Hnull.Ha() on a given simulated table: zero
# replacement, theta re-estimated.
c0 <- E$comp0
z0 <- composition_xmcupo(as.matrix(c0[, -1]), c0$group, replace = TRUE)
expect_true(rel(z0$statistic, H$hnull) < 1e-12)
expect_true(all(z0$pi > 0))


#--------------------------------------------------
# In distribution: HMP's MC.Xmcupo.statistics().
#--------------------------------------------------
pi <- H$mc_pi
rownames(pi) <- c('g1', 'g2')
mc <- composition_power(pi = pi, theta = H$mc_theta, depths = 1000, sizes = H$mc_sizes, n_draws = 2000, seed = 4)
expect_true(mc_close(mc$power, 2000, H$mc_power, H$mc_n))
expect_identical(A(mc, 'df'), 6)
mt <- composition_power(pi = pi, theta = H$mc_theta, depths = 1000, sizes = H$mc_sizes, n_draws = 2000, seed = 4, df = 'test')
expect_identical(A(mt, 'df'), 3)
expect_true(all(mt$power >= mc$power))
expect_identical(A(mt, 'statistic'), NULL)

# The same for any cpus; depths as a list; unequal sizes; theta = 0.
c1 <- composition_power(cm, cg, n_draws = 100, cpus = 1)
for (cpu in c(2, 4)) expect_identical(composition_power(cm, cg, n_draws = 100, cpus = cpu), c1)
expect_identical(c1$size, as.integer(unique(round(seq(2, 16, length.out = 10)))))
cl <- composition_power(pi = pi, theta = c(0, 0.5), depths = list(c(100, 200), 300), sizes = cbind(g1 = 1:2, g2 = 2:3), n_draws = 30)
expect_identical(names(cl)[1:3], c('n_g1', 'n_g2', 'n_total'))
expect_true(all(cl$power >= 0 & cl$power <= 1))
ct <- composition_power(t(cm), cg, margin = 2, sizes = c(3, 6), n_draws = 50)
expect_identical(ct, cp)
expect_identical(A(cp, 'display')$title, 'Power of Dirichlet-Multinomial Mean Composition Test')
expect_true(A(cp, 'display')$title %in% titles(cp))
expect_true(any(grepl("Cramer's phi", capture.output(print(cp)))))

# Errors and warnings.
set.seed(832)
pois <- matrix(rpois(10 * 4, 100), 10, 4)
expect_warning(composition_power(pois, rep(1:2, 5) > 1, sizes = 3, n_draws = 5), 'vary less than a multinomial')
expect_error(composition_power(cm, cg, pi = pi), 'not both')
expect_error(composition_power(pi = pi), 'both `pi` and `theta`')
expect_error(composition_power(pi = pi, theta = 0.1, sizes = 3), '`depths` is required')
expect_error(composition_power(pi = pi, theta = 0.1, depths = 10), '`sizes` is required')
expect_error(composition_power(pi = pi, theta = 1, depths = 10, sizes = 3), 'below 1')
expect_error(composition_power(pi = pi, theta = -0.1, depths = 10, sizes = 3), 'at least 0')
expect_error(composition_power(pi = pi, theta = 1:3 / 10, depths = 10, sizes = 3), 'one per group')
expect_error(composition_power(pi = pi[1, , drop = FALSE], theta = 0.1, depths = 10, sizes = 3), 'one row per group')
expect_error(composition_power(pi = pi * 0, theta = 0.1, depths = 10, sizes = 3), 'positive sum')
expect_error(composition_power(pi = pi, theta = 0.1, depths = list(10), sizes = 3), 'one vector per group')
expect_error(composition_power(pi = pi, theta = 0.1, depths = 0.5, sizes = 3), 'whole numbers')
expect_error(composition_power(cm, cg, df = 'x'), "'hmp' or 'test'")
expect_error(composition_power(cbind(cm[, 1], 0), cg), 'at least 2 taxa')
expect_error(composition_power(rbind(cm, 0), c(cg, 'A')), 'must have reads')
expect_identical(nrow(composition_power(pi = as.data.frame(pi), theta = 0.1, depths = 50, sizes = 1, n_draws = 5)), 1L)


#--------------------------------------------------
# Remaining paths.
#--------------------------------------------------
# A drawn study whose distances are all 0 (copies of identical subjects):
# NA, counted as not significant.
zp <- dist(rbind(c(0, 0), c(0, 0), c(0, 0), c(0, 0), c(0, 0), c(1, 1)))
zr <- .Call(C_permanova_power, as.vector(zp), c(0L, 0L, 0L, 1L, 1L, 1L), matrix(2L, 1, 2), c(40L, 49L, 1L, 1L, 1L))
expect_true(anyNA(zr$p) && !all(is.na(zr$p)))
expect_true(all(is.na(zr$f[is.na(zr$p)])))
pz <- permanova_power(zp, c(0, 0, 0, 1, 1, 1) > 0, sizes = 2, n_draws = 40, permutations = 49, replace = TRUE, seed = 1)
expect_identical(pz$power, sum(zr$p < 0.05, na.rm = TRUE) / 40)
expect_error(permanova_power(dm), '`groups` is required')

# alpha_power(): an effect size given with x; no grid and no effect; a huge
# effect; no variation in x.
eg <- alpha_power(ab$shannon, ab$group, effect_size = 0.5, sizes = 10)
expect_identical(unname(A(eg, 'effect_size')), 0.5)
expect_identical(alpha_power(effect_size = 0)$size, as.integer(round(seq(2, 100, length.out = 10))))
expect_identical(unname(A(alpha_power(effect_size = 100, power = 0.5), 'size_required')), 2)
nv <- alpha_power(c(1, 1, 1, 1), c('a', 'a', 'b', 'b'), power = 0.8)
expect_true(is.na(A(nv, 'size_required')))
expect_true(all(is.na(nv$power)))
ph <- d5
attr(ph, 'display') <- NULL
attr(ph, 'alpha') <- NULL
attr(ph, 'effect_size') <- NULL
expect_identical(power_label(ph), 'Power')
expect_identical(power_label(no_display(d5)), 'Power (alpha = 0.05; d = 0.5)')

# A group of one sample adds no variance to the pooled SD: d = (5 - 2) / 1.
o1 <- alpha_power(c(1, 2, 3, 5), c('a', 'a', 'a', 'b'), sizes = 2)
expect_equal(unname(A(o1, 'effect_size')), 3)

# power_solve() steps from the root's ceiling to the smallest whole size
# that reaches the target, so a root that is off, low or high, still gives
# the answer (64 per group for d = 0.5 at 80% power).
off_root <- function (r) {
  f <- power_solve
  environment(f) <- list2env(list(power_root = function (...) r), parent = environment(power_solve))
  f
}
expect_identical(power_solve(0.5, 2, 0.05, 0.8, 'cohen_d'), 64)
for (r in c(3.5, 90))
  expect_identical(off_root(r)(0.5, 2, 0.05, 0.8, 'cohen_d'), 64)

# Several metrics: the subtitle gives each one's d (two groups) or f.
w2 <- alpha_power(
  cbind(shannon = c(1, 2, 3, 2, 4, 5, 6, 5), rich = c(10, 12, 11, 13, 20, 18, 22, 19)),
  rep(c('a', 'b'), each = 4), sizes = c(5, 10) )
expect_true('d: shannon 3.67, rich 5.45' %in% titles(w2))
expect_true(any(startsWith(titles(m3), 'f: shannon ')))

# composition_power(): taxa absent from a group's pi; a group with no reads.
pz0 <- composition_power(pi = rbind(c(0.5, 0.5, 0), c(0.3, 0.3, 0.4)), theta = 0.1, depths = 100, sizes = 3, n_draws = 20)
expect_true(pz0$power >= 0 && pz0$power <= 1)
z0 <- composition_xmcupo(rbind(c(1, 2, 3), c(2, 2, 2), c(0, 0, 0)), c('a', 'a', 'b'))
expect_true(is.na(z0$statistic) && is.na(z0$theta[[2]]) && all(is.na(z0$pi[, 2])))
