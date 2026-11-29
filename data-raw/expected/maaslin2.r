# Writes tests/full/expected/maaslin2.rds: inputs and reference results
# for test-maaslin2.r, so that the tests need no reference package.
#
# Run from the package root, with Maaslin2 1.28.0 (Bioconductor 3.24,
# MIT; installed from its source tarball on R 4.3.3 with its dependencies
# from Bioconductor 3.18 and CRAN), lme4, lmerTest, metagenomeSeq and edgeR
# (GPL or Artistic-2.0, run for their outputs only) installed:
#
#     Rscript data-raw/expected/maaslin2.r
#
# Every case runs Maaslin2() without plots, writing its files to a
# temporary directory, and stores `fit_data$results` (feature, metadata,
# value, name, coef, stderr, N, N.not.zero, pval, qval) and the features
# it kept after filtering. The CSS and TMM cases also store the
# normalized tables, metagenomeSeq's cumNormStat() and cumNormStatFast()
# percentiles, and edgeR's TMM factors, for when maaslin2() can use them.

stopifnot(packageVersion('Maaslin2') == '1.28.0')

out <- file.path('tests', 'full', 'expected', 'maaslin2.rds')


#--------------------------------------------------------
# Tables (samples x features) and metadata.
#--------------------------------------------------------
sim <- function (seed, n, D, prev = 0.65, mu = 6) {
  set.seed(seed)
  pr <- rep_len(prev, D)
  x  <- matrix(rpois(n * D, mu), n, D) * matrix(rbinom(n * D, 1, rep(pr, each = n)), n, D)
  dimnames(x) <- list(sprintf('s%02d', seq_len(n)), sprintf('f%02d', seq_len(D)))
  x
}

tables <- list()

# Two groups, with rare features that the default prevalence filter
# (10%: present in more than 3 of 30 samples) drops, and one constant one
# that the variance filter drops.
x <- sim(1, 30, 30, prev = c(rep(0.7, 24), 0.05, 0.08, 0.1, 0.12, 0.6, 0.6))
x[16:30, 1:4] <- x[16:30, 1:4] * 5
x[, 25] <- c(3, rep(0, 29))
x[, 26] <- c(0, 2, 0, 5, 0, 0, 7, rep(0, 23))        # 3 samples: filtered at 10%
x[, 27] <- c(rep(0, 26), 1, 2, 3, 4)                # 4 samples: kept
x[, 30] <- 5                                         # constant: variance filter
tables$two <- list(x = x, meta = data.frame(
  grp = rep(c('a', 'b'), each = 15), row.names = rownames(x) ))

# A three-level factor (reference 'ctl'), a numeric covariate, a 0/1
# numeric one and a two-level character one.
set.seed(2)
x <- sim(3, 36, 25, prev = 0.75)
x[1:12, 1:4] <- x[1:12, 1:4] * 6
x[, 5] <- c(rep(0, 12), rpois(24, 5) + 1)           # absent at the reference level
x[, 6] <- c(rep(0, 30), c(1, 2, 3, 4, 5, 6))         # rare
tables$three <- list(x = x, meta = data.frame(
  trt  = rep(c('ctl', 'lo', 'hi'), each = 12),
  age  = round(rnorm(36, 50, 10)),
  smk  = rep(c(0, 1, 1, 0), length.out = 36),
  sex  = rep(c('f', 'm'), length.out = 36),
  row.names = rownames(x) ))

# Proportions in (0, 1), for NONE + AST and NONE + LOGIT.
set.seed(4)
x <- sim(5, 30, 15, prev = 0.8, mu = 8)
x[16:30, 1:3] <- x[16:30, 1:3] * 4
p <- x / rowSums(x)
tables$prop <- list(x = p, meta = data.frame(
  grp = rep(c('a', 'b'), each = 15), age = rnorm(30), row.names = rownames(x) ))

# Repeated measures: 12 subjects x 4.
set.seed(6)
x <- sim(7, 48, 20, prev = 0.7, mu = 5)
x[25:48, 1:3] <- x[25:48, 1:3] * 4
tables$mixed <- list(x = x, meta = data.frame(
  grp = rep(c('a', 'b'), each = 24), age = rnorm(48),
  id  = rep(sprintf('p%02d', 1:12), 4), row.names = rownames(x) ))

# Empty samples: one with no counts at all (TSS divides it by
# .Machine$double.eps, as vegan's decostand() does).
x <- tables$two$x
x[3, ] <- 0
tables$empty <- list(x = x, meta = tables$two$meta)

# A covariate on a scale far from the others, unstandardized: lme4 warns
# ("Some predictor variables are on very different scales") for every
# feature, and Maaslin2 logs the warning and keeps the fits.
tables$scales <- tables$mixed
tables$scales$meta$big <- tables$scales$meta$age * 1e9

# For CSS and TMM. (A table where cumNormStat() and cumNormStatFast()
# choose different percentiles was searched for, over about 700 random
# tables of 6 to 40 samples and 8 to 400 features, without success: both
# gave metagenomeSeq's floor, 0.5, every time. Their percentiles are stored
# for the record.)
css_p <- function (x) {
  obj <- metagenomeSeq::newMRexperiment(t(x))
  c(slow = unname(metagenomeSeq::cumNormStat(obj)), fast = unname(metagenomeSeq::cumNormStatFast(obj)))
}
x <- sim(100, 30, 25, prev = c(rep(0.5, 10), rep(0.9, 15)), mu = 12)
x[16:30, 1:3] <- x[16:30, 1:3] * 3
tables$css <- list(x = x, meta = data.frame(
  grp = rep(c('a', 'b'), each = 15), row.names = rownames(x) ))

# A table whose CSS percentile, over the features MaAsLin 2 keeps, is above
# metagenomeSeq's floor (0.607; found with ecodive's port, item 76), with
# skewed counts and a group effect on the first five features.
x  <- sim(1095, 30, 40, prev = runif(40, 0.2, 0.95), mu = 100)  # (prev is drawn after sim()'s set.seed())
x  <- round(x * matrix(rexp(30 * 40) + 0.2, 30, 40))
x[16:30, 1:5] <- x[16:30, 1:5] * 2
tables$css_p <- list(x = x, meta = data.frame(
  grp = rep(c('a', 'b'), each = 15), age = seq(20, 78, by = 2), row.names = rownames(x) ))


#--------------------------------------------------------
# Cases: a table, Maaslin2's arguments, and the matching
# ecodive arguments.
#--------------------------------------------------------
cases <- list(
  default = list(table = 'two',
    ref = list(fixed_effects = 'grp', correction = 'BH', max_significance = 0.25),
    eco = list(formula = '~ grp', p_adjust = 'BH', alpha = 0.25)),
  three = list(table = 'three',
    ref = list(fixed_effects = 'trt,age,smk,sex', reference = 'trt,ctl', min_prevalence = 0,
               correction = 'holm'),
    eco = list(formula = '~ trt + age + smk + sex', min_prevalence = 0, p_adjust = 'holm')),
  clr = list(table = 'three',
    ref = list(fixed_effects = 'trt,age', reference = 'trt,ctl', normalization = 'CLR', transform = 'NONE'),
    eco = list(formula = '~ trt + age', norm = 'clr', transform = 'none', p_adjust = 'BH', alpha = 0.25)),
  tss_logit = list(table = 'two',
    ref = list(fixed_effects = 'grp', transform = 'LOGIT'),
    eco = list(formula = '~ grp', transform = 'logit', p_adjust = 'BH', alpha = 0.25)),
  tss_ast = list(table = 'two',
    ref = list(fixed_effects = 'grp', transform = 'AST', min_prevalence = 0.2),
    eco = list(formula = '~ grp', transform = 'ast', min_prevalence = 0.2, p_adjust = 'BH', alpha = 0.25)),
  tss_none = list(table = 'three',
    ref = list(fixed_effects = 'trt,age', reference = 'trt,ctl', transform = 'NONE'),
    eco = list(formula = '~ trt + age', transform = 'none', p_adjust = 'BH', alpha = 0.25)),
  none_log = list(table = 'three',
    ref = list(fixed_effects = 'trt,age', reference = 'trt,ctl', normalization = 'NONE'),
    eco = list(formula = '~ trt + age', norm = 'none', p_adjust = 'BH', alpha = 0.25)),
  none_ast = list(table = 'prop',
    ref = list(fixed_effects = 'grp,age', normalization = 'NONE', transform = 'AST'),
    eco = list(formula = '~ grp + age', norm = 'none', transform = 'ast', p_adjust = 'BH', alpha = 0.25)),
  none_logit = list(table = 'prop',
    ref = list(fixed_effects = 'grp,age', normalization = 'NONE', transform = 'LOGIT'),
    eco = list(formula = '~ grp + age', norm = 'none', transform = 'logit', p_adjust = 'BH', alpha = 0.25)),
  none_none = list(table = 'prop',
    ref = list(fixed_effects = 'grp,age', normalization = 'NONE', transform = 'NONE', standardize = FALSE),
    eco = list(formula = '~ grp + age', norm = 'none', transform = 'none', standardize = FALSE,
               p_adjust = 'BH', alpha = 0.25)),
  filters = list(table = 'two',
    ref = list(fixed_effects = 'grp', min_abundance = 2, min_prevalence = 0.3, min_variance = 4,
               standardize = FALSE, correction = 'holm', max_significance = 0.05),
    eco = list(formula = '~ grp', min_abundance = 2, min_prevalence = 0.3, min_variance = 4,
               standardize = FALSE)),
  mixed = list(table = 'mixed',
    ref = list(fixed_effects = 'grp,age', random_effects = 'id'),
    eco = list(formula = '~ grp + age + (1 | id)', p_adjust = 'BH', alpha = 0.25)),
  empty = list(table = 'empty',
    ref = list(fixed_effects = 'grp'),
    eco = list(formula = '~ grp', p_adjust = 'BH', alpha = 0.25)),
  scales = list(table = 'scales',
    ref = list(fixed_effects = 'grp,big', random_effects = 'id', standardize = FALSE),
    eco = list(formula = '~ grp + big + (1 | id)', standardize = FALSE, p_adjust = 'BH', alpha = 0.25)),
  css = list(table = 'css',
    ref = list(fixed_effects = 'grp', normalization = 'CSS'),
    eco = list(formula = '~ grp', norm = 'css', p_adjust = 'BH', alpha = 0.25)),
  tmm = list(table = 'css',
    ref = list(fixed_effects = 'grp', normalization = 'TMM'),
    eco = list(formula = '~ grp', norm = 'tmm', p_adjust = 'BH', alpha = 0.25)),
  css_p = list(table = 'css_p',
    ref = list(fixed_effects = 'grp,age', reference = 'grp,a', normalization = 'CSS'),
    eco = list(formula = '~ grp + age', norm = 'css', p_adjust = 'BH', alpha = 0.25)),
  tmm_p = list(table = 'css_p',
    ref = list(fixed_effects = 'grp,age', reference = 'grp,a', normalization = 'TMM',
               min_prevalence = 0.3),
    eco = list(formula = '~ grp + age', norm = 'tmm', min_prevalence = 0.3,
               p_adjust = 'BH', alpha = 0.25)) )


#--------------------------------------------------------
# Run.
#--------------------------------------------------------
cols <- c('feature', 'metadata', 'value', 'name', 'coef', 'stderr', 'N', 'N.not.zero', 'pval', 'qval')
res  <- list()
for (nm in names(cases)) {
  cs <- cases[[nm]]
  tb <- tables[[cs$table]]
  dir <- tempfile()
  fit <- suppressWarnings(suppressMessages(do.call(Maaslin2::Maaslin2, c(list(
    input_data = as.data.frame(tb$x), input_metadata = tb$meta, output = dir,
    plot_heatmap = FALSE, plot_scatter = FALSE), cs$ref))))
  r <- fit$results[, cols]
  rownames(r) <- NULL
  kept <- colnames(utils::read.delim(file.path(dir, 'features', 'filtered_data.tsv'), check.names = FALSE))[-1]
  res[[nm]] <- list(results = r, kept = kept)
  unlink(dir, recursive = TRUE)
}

# The normalizations alone (for the CSS and TMM steps).
x   <- tables$css$x
obj <- metagenomeSeq::newMRexperiment(t(x))
pp  <- suppressMessages(css_p(x))
obj <- metagenomeSeq::cumNorm(obj, p = pp[['slow']])
norms <- list(
  css_p_slow  = pp[['slow']],
  css_p_fast  = pp[['fast']],
  css_factors = metagenomeSeq::normFactors(obj),
  css         = t(metagenomeSeq::MRcounts(obj, norm = TRUE, log = FALSE)),
  tmm_factors = edgeR::calcNormFactors(t(x), method = 'TMM') )

# The same for css_p's table, over the features kept by the defaults.
x    <- tables$css_p$x
keep <- res$css_p$kept
obj  <- metagenomeSeq::newMRexperiment(t(x[, keep]))
pp   <- suppressMessages(css_p(x[, keep]))
obj  <- metagenomeSeq::cumNorm(obj, p = pp[['slow']])
norms$css_p <- list(
  kept        = keep,
  css_p_slow  = pp[['slow']],
  css_p_fast  = pp[['fast']],
  css_factors = metagenomeSeq::normFactors(obj),
  css         = t(metagenomeSeq::MRcounts(obj, norm = TRUE, log = FALSE)) )

saveRDS(
  list(tables = tables, cases = lapply(cases, `[[`, 'eco'), case_table = vapply(cases, `[[`, '', 'table'),
       results = res, norms = norms,
       versions = c(Maaslin2 = as.character(packageVersion('Maaslin2')),
                    lme4 = as.character(packageVersion('lme4')),
                    lmerTest = as.character(packageVersion('lmerTest')),
                    metagenomeSeq = as.character(packageVersion('metagenomeSeq')),
                    edgeR = as.character(packageVersion('edgeR')))),
  out, version = 2 )
