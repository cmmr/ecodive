# Writes tests/tinytests/expected/alpha_test.rds: inputs and reference
# results for test-alpha_test.r, so that the tests need no reference
# package. Base R's tests (wilcox.test(), t.test(), kruskal.test(), lm(),
# anova(), drop1(), cor.test()) are called by the tests themselves.
#
# Run from the package root, in three steps:
#
#     Rscript data-raw/expected/alpha_test.r inputs   # the data, as CSV
#     python  data-raw/expected/alpha_test.py         # Python's outputs
#     Rscript data-raw/expected/alpha_test.r          # R's, and the .rds
#
# The data (written to data-raw/expected/alpha_test/ by the first step,
# every real number a hexadecimal float, read back exactly):
#
#   groups.csv  36 samples in 4 groups of 8 to 10: Shannon diversity,
#               observed richness (whole numbers, many ties) and Simpson's
#               index (one value missing) of simulated counts, made with
#               ecodive's alpha_div(); and a numeric `age`.
#   rm.csv      Repeated measures: 15 subjects with 2 or 3 samples each,
#               a 3-level `trt` that varies within subjects, a numeric
#               `time`, and three metrics: `m1` with a subject effect, `m2`
#               without one (lme4's fit is singular), `m3` = `m1` with a
#               missing value.
#
# References (output only; GPL packages run, their code not read):
#
#   dunn.test 1.4.3 (dunn.test(altp = TRUE)) and FSA 0.10.2 (dunnTest(method
#   = 'none')): Dunn's z and two-sided p for each pair of groups.csv's
#   groups, per metric. Python (alpha_test.py): scikit-posthocs 0.18.0's
#   posthoc_dunn(), and q2-diversity's alpha-group-significance and
#   alpha-correlation calls replayed with SciPy (kruskalwallis, spearmanr,
#   pearsonr) and statsmodels (multipletests fdr_bh).
#
#   lme4 2.1.0 / lmerTest 3.2.1 / emmeans 2.0.5, for rm.csv's metrics with
#   `~ trt + time + (1 | subject)` and `~ trt * time + (1 | subject)`:
#   summary()'s coefficients (Satterthwaite df), drop1(), theta and sigma,
#   and pairs(emmeans(fit, ~ trt, lmer.df = 'satterthwaite'), adjust =
#   'none') with confint().

dir  <- file.path('data-raw', 'expected', 'alpha_test')
args <- commandArgs(TRUE)
hexw <- function (x) ifelse(is.na(x), 'NA', sprintf('%a', x))
hex  <- function (x) as.numeric(ifelse(x == 'NA', NA, x))


if (identical(args, 'inputs')) {

  library(ecodive)
  dir.create(dir, showWarnings = FALSE, recursive = TRUE)

  #--------------------------------------------------------
  # Groups.
  #--------------------------------------------------------
  set.seed(48)
  g  <- rep(c('ctrl', 'dietA', 'dietB', 'dietC'), c(9, 10, 8, 9))
  n  <- length(g)
  lam <- matrix(rgamma(40, 1, 0.2), n, 40, byrow = TRUE)
  lam[g == 'dietB', 1:12] <- lam[g == 'dietB', 1:12] * 0.1
  lam[g == 'dietC', 1:6]  <- lam[g == 'dietC', 1:6] * 0.3
  counts <- matrix(rpois(n * 40, lam), n, 40)
  shannon  <- alpha_div(counts, 'shannon')
  observed <- alpha_div(counts, 'observed')
  simpson  <- alpha_div(counts, 'simpson')
  simpson[[7]] <- NA
  age <- round(runif(n, 20, 70)) + (g == 'dietB') * 5
  write.csv(
    data.frame(
      sample = sprintf('S%02d', seq_len(n)), group = g, age = hexw(age),
      shannon = hexw(shannon), observed = hexw(observed), simpson = hexw(simpson) ),
    file.path(dir, 'groups.csv'), row.names = FALSE )


  #--------------------------------------------------------
  # Repeated measures.
  #--------------------------------------------------------
  set.seed(4801)
  visits  <- sample(2:3, 15, TRUE)
  subject <- rep(sprintf('P%02d', 1:15), visits)
  m   <- length(subject)
  trt <- sample(c('A', 'B', 'C'), m, TRUE)
  time <- unlist(lapply(visits, seq_len)) * 7 + round(runif(m, -2, 2))
  u   <- rnorm(15, 0, 0.8)[match(subject, sprintf('P%02d', 1:15))]
  m1  <- 3 + u + 0.5 * (trt == 'B') - 0.3 * (trt == 'C') + 0.02 * time + rnorm(m, 0, 0.5)
  m2  <- 10 + 0.4 * (trt == 'C') + rnorm(m, 0, 2)
  m3  <- m1
  m3[[4]] <- NA
  write.csv(
    data.frame(
      sample = sprintf('R%02d', seq_len(m)), subject = subject, trt = trt,
      time = hexw(time), m1 = hexw(m1), m2 = hexw(m2), m3 = hexw(m3) ),
    file.path(dir, 'rm.csv'), row.names = FALSE )

  quit(save = 'no')
}



#--------------------------------------------------------
# The references.
#--------------------------------------------------------
suppressPackageStartupMessages({
  library(dunn.test); library(FSA); library(lmerTest); library(emmeans) })

rd  <- function (f) read.csv(file.path(dir, f), colClasses = 'character')
gr  <- rd('groups.csv')
rm  <- rd('rm.csv')
for (k in c('age', 'shannon', 'observed', 'simpson')) gr[[k]] <- hex(gr[[k]])
for (k in c('time', 'm1', 'm2', 'm3'))                rm[[k]] <- hex(rm[[k]])

metrics <- c('shannon', 'observed', 'simpson')
x <- as.matrix(gr[metrics])
rownames(x) <- gr$sample
meta <- data.frame(row.names = gr$sample, group = gr$group, age = gr$age)


# Dunn: dunn.test and FSA, per metric, every pair in level order.
dunn <- do.call(rbind, lapply(metrics, function (k) {
  ok <- !is.na(x[, k])
  v  <- x[ok, k]
  g  <- factor(gr$group[ok])
  dt <- invisible(utils::capture.output(
    r1 <- dunn.test(v, g, method = 'none', altp = TRUE, table = FALSE, kw = FALSE) ))
  r2 <- dunnTest(v, g, method = 'none')$res
  lev <- levels(g)
  cb  <- utils::combn(length(lev), 2)
  do.call(rbind, lapply(seq_len(ncol(cb)), function (j) {
    a <- lev[cb[1, j]]; b <- lev[cb[2, j]]
    # Each labels a pair "a - b", its z for a minus b.
    i1 <- match(paste(a, '-', b), r1$comparisons)
    s1 <- 1
    if (is.na(i1)) { i1 <- match(paste(b, '-', a), r1$comparisons); s1 <- -1 }
    i2 <- match(paste(a, '-', b), r2$Comparison)
    data.frame(
      metric = k, group1 = a, group2 = b,
      z_dunntest = s1 * r1$Z[[i1]], p_dunntest = r1$altP[[i1]],
      z_fsa = r2$Z[[i2]], p_fsa = r2$P.unadj[[i2]], stringsAsFactors = FALSE )
  }))
}))


# Python's results.
py_dunn <- rd('py_dunn.csv')
py_kw   <- rd('py_kruskal.csv')
py_cor  <- rd('py_cor.csv')
for (k in c('p')) py_dunn[[k]] <- hex(py_dunn[[k]])
for (k in c('h', 'p', 'p_bh')) py_kw[[k]] <- hex(py_kw[[k]])
for (k in c('r', 'p')) py_cor[[k]] <- hex(py_cor[[k]])


# Mixed models.
rmeta <- data.frame(
  row.names = rm$sample, subject = rm$subject, trt = rm$trt, time = rm$time )
lmm <- list()
for (f in c('add', 'int')) for (k in c('m1', 'm2', 'm3')) {
  fm  <- if (f == 'add') y ~ trt + time + (1 | subject) else y ~ trt * time + (1 | subject)
  d   <- cbind(rmeta, y = rm[[k]])
  d   <- d[!is.na(d$y), ]
  fit <- suppressMessages(lmer(fm, d, REML = TRUE))
  co  <- summary(fit)$coefficients
  d1  <- drop1(fit)
  res <- list(
    theta = unname(getME(fit, 'theta')),
    sigma = sigma(fit),
    coef  = data.frame(
      covariate = rownames(co), estimate = co[, 1], se = co[, 2], dof = co[, 3],
      t = co[, 4], p_value = co[, 5], row.names = NULL, stringsAsFactors = FALSE ),
    drop1 = data.frame(
      term = rownames(d1), sum_sq = d1[['Sum Sq']], mean_sq = d1[['Mean Sq']],
      df = d1$NumDF, den_df = d1$DenDF, f = d1[['F value']], p_value = d1[['Pr(>F)']],
      row.names = NULL, stringsAsFactors = FALSE ) )
  if (f == 'add') {
    em <- pairs(emmeans(fit, ~ trt, lmer.df = 'satterthwaite'), adjust = 'none')
    ed <- as.data.frame(em)
    ci <- as.data.frame(confint(em, level = 0.9))
    res$pairs <- data.frame(
      contrast = as.character(ed$contrast), estimate = ed$estimate, se = ed$SE,
      dof = ed$df, t = ed$t.ratio, p_value = ed$p.value,
      ci_lower = ci$lower.CL, ci_upper = ci$upper.CL, stringsAsFactors = FALSE )
  }
  lmm[[paste(f, k, sep = '_')]] <- res
}


# Fai & Cornelius' rule where E <= q: lmerTest's drop1() for the first
# fits found (seed 12) whose two contrasts' Satterthwaite df are equal
# (a between-subject factor, balanced) and unequal, with all df below 2.
set.seed(12)
fc <- list()
for (it in 1:20000) {
  if (length(fc) == 2L) break
  J    <- sample(3:4, 1)
  subj <- rep(sprintf('s%d', 1:J), times = sample(2:4, J, TRUE))
  n    <- length(subj)
  if (it %% 2 == 0) {
    lev <- sample(rep(c('a', 'b', 'c'), length.out = J))
    g   <- lev[as.integer(factor(subj))]
  }
  else {
    g <- sample(c('a', 'b', 'c'), n, TRUE, prob = c(.45, .45, .1))
    if (runif(1) < 0.5) g[subj == 's1'] <- 'c' else g[g == 'c' & subj != 's1'] <- 'a'
  }
  if (length(unique(g)) < 3) next
  y   <- rnorm(J, 0, 2)[as.integer(factor(subj))] + rnorm(n)
  d   <- data.frame(y = y, g = g, subj = subj)
  fit <- tryCatch(suppressWarnings(suppressMessages(lmer(y ~ g + (1 | subj), d))), error = function (e) NULL)
  if (is.null(fit) || isSingular(fit)) next
  a   <- suppressWarnings(anova(fit, type = 3))
  key <- if (it %% 2 == 0) 'equal' else 'unequal'
  if (!is.null(fc[[key]]) || !(a$DenDF < 2.5)) next
  if (key == 'unequal' && abs(a$DenDF - 2) > 1e-6) next
  if (key == 'equal' && abs(a$DenDF - 1) > 1e-4) next
  fc[[key]] <- list(data = d, f = a[['F value']], den_df = a$DenDF, p_value = a[['Pr(>F)']])
}


ref <- list(
  groups   = list(x = x, meta = meta),
  rm       = list(x = as.matrix(data.frame(row.names = rm$sample, m1 = rm$m1, m2 = rm$m2, m3 = rm$m3)), meta = rmeta),
  dunn     = dunn,
  py_dunn  = py_dunn,
  py_kw    = py_kw,
  py_cor   = py_cor,
  lmm      = lmm,
  fc       = fc,
  versions = c(
    dunn.test = as.character(packageVersion('dunn.test')),
    FSA       = as.character(packageVersion('FSA')),
    lme4      = as.character(packageVersion('lme4')),
    lmerTest  = as.character(packageVersion('lmerTest')),
    emmeans   = as.character(packageVersion('emmeans')) ) )

saveRDS(ref, file.path('tests', 'tinytests', 'expected', 'alpha_test.rds'), version = 2)
