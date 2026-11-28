# Writes tests/full/expected/core_features.rds: inputs and reference
# results for test-core_features.r, so that the tests need no reference
# package.
#
# Run from the package root:
#
#     Rscript data-raw/expected/core_features.r     # writes the inputs
#     Q2FT_DIR=/path/to/q2-feature-table \
#       python -I data-raw/expected/core_features.py   # q2's outputs
#     R_LIBS=/path/to/lib/with/microbiome Rscript data-raw/expected/core_features.r
#
# The second R run computes microbiome's results and folds in q2's.
#
# References:
#
#   * microbiome 1.24.0 (Bioconductor 3.18; BSD-2), on phyloseq objects
#     made from the counts and transformed with
#     microbiome::transform(x, "compositional"): prevalence() at each of
#     ecodive's default detections; core_members() and core_abundance() at
#     pairs of detection and prevalence, strict (include.lowest = FALSE, at
#     prevalences that are not a whole number of samples, where strict and
#     inclusive prevalence agree) and with include.lowest = TRUE (at
#     prevalences that are, and at detections that equal no value in the
#     table, where strict and inclusive detection agree); and
#     plot_core(plot.type = "heatmap", detections = <ecodive's grid>)'s data
#     (the prevalence grid and microbiome's order of the taxa). Each for all
#     the samples and for each group's.
#   * q2-feature-table 2026.10.1 (BSD-3): _get_core_features() at
#     np.linspace(0.5, 1, 11), on all the samples and on group A's; see the
#     Python script.
#
# Inputs (simulated, written to data-raw/expected/core_features/):
#
#   counts.csv   60 samples (S01-S60; groups A and B alternate, 30 each) x
#                40 features (F01-F40), integer counts. Each feature is
#                present in a set number of samples (from 60 down to 0: F40
#                is absent everywhere), several of them at the boundaries of
#                q2's fractions (51 of 60 is fraction 0.85, which q2's
#                floating point rounds up to 52).
#
# Fields of the .rds:
#
#   counts       The 60 x 40 integer matrix.
#   groups       Each sample's group ("A" or "B").
#   microbiome   A list by subset ("all", "A", "B"), each with:
#                  detections   ecodive's default grid for the subset;
#                  prevalence   features x detections, microbiome's
#                               prevalence() at each;
#                  members      a list of list(detection, prevalence,
#                               include_lowest, members, abundance), from
#                               core_members() and core_abundance()
#                               (abundance NA when the core is empty: its
#                               warning is muffled);
#                  heatmap      list(taxa (microbiome's order: least at the
#                               bottom), prevalence (taxa x detections)).
#   q2           A list by subset ("all", "A"), each with:
#                  fractions    q2's fractions (exact doubles);
#                  min_count    fraction * n as q2 computes it;
#                  core         a list, per fraction, of the core features in
#                               q2's order (median, descending);
#                  summary      a features x 7 matrix (2, 9, 25, 50, 75, 91,
#                               98%) of every feature core at fraction 0.5.
#   versions     The reference packages' versions.

dir <- file.path('data-raw', 'expected', 'core_features')
dir.create(dir, showWarnings = FALSE)

unhex <- function (x) as.numeric(x)

if (!file.exists(file.path(dir, 'counts.csv'))) {

  set.seed(20261128)
  n  <- 60L
  k  <- c(60, 59, 55, 52, 51, 51, 50, 48, 45, 42, 39, 36, 33, 31, 30, 30, 29,
          27, 24, 21, 18, 15, 12, 9, 6, 3, 2, 1, 60, 57, 54, 51, 45, 40, 35,
          30, 25, 20, 10, 0)
  mu <- seq(6, 1, length.out = length(k))
  counts <- vapply(seq_along(k), function (j) {
    x <- numeric(n)
    if (k[[j]] > 0) x[sample.int(n, k[[j]])] <- ceiling(stats::rlnorm(k[[j]], mu[[j]], 1.5))
    x
  }, numeric(n))
  dimnames(counts) <- list(sprintf('S%02d', seq_len(n)), sprintf('F%02d', seq_along(k)))
  stopifnot(all(rowSums(counts) > 0))
  utils::write.csv(
    data.frame(sample = rownames(counts), group = rep(c('A', 'B'), n / 2), counts),
    file.path(dir, 'counts.csv'), row.names = FALSE )
  message('Wrote ', file.path(dir, 'counts.csv'), '; now run core_features.py.')
  quit(save = 'no')
}

tab    <- utils::read.csv(file.path(dir, 'counts.csv'), stringsAsFactors = FALSE)
counts <- as.matrix(tab[, -(1:2)])
storage.mode(counts) <- 'integer'
rownames(counts) <- tab$sample
groups <- tab$group


#--------------------------------------------------
# microbiome.
#--------------------------------------------------
suppressPackageStartupMessages({
  library(phyloseq)
  library(microbiome)
})
stopifnot(packageVersion('microbiome') == '1.24.0')

# ecodive's default detections, as core_features() makes them: 0, then 19
# values log-spaced from 0.001 to the largest relative abundance.
default_grid <- function (P) c(0, 10 ^ seq(log10(0.001), log10(max(P)), length.out = 19L))

mb_subset <- function (rows) {

  ps <- phyloseq(otu_table(t(counts[rows, , drop = FALSE]), taxa_are_rows = TRUE))
  x  <- microbiome::transform(ps, 'compositional')
  P  <- abundances(x)
  vals <- P[P > 0]

  det  <- default_grid(P)
  prev <- vapply(det, function (d) prevalence(x, detection = d), numeric(nrow(P)))
  rownames(prev) <- rownames(P)

  n <- ncol(P)
  pairs <- list()
  # Strict: prevalences that are no whole number of samples.
  for (d in c(0, 0.001, 0.01, 0.05))
    for (p in c(0.49, 0.81, 0.94, 0.999))
      pairs[[length(pairs) + 1]] <- list(detection = d, prevalence = p, include_lowest = FALSE)
  # include.lowest: whole numbers of samples, and detections equal to no
  # value in the table.
  for (d in c(0.001, 0.01, 0.05)) {
    stopifnot(!any(vals == d))
    for (p in c(0.5, 0.85, 1, 26 / n))
      pairs[[length(pairs) + 1]] <- list(detection = d, prevalence = p, include_lowest = TRUE)
  }
  for (i in seq_along(pairs)) {
    pr <- pairs[[i]]
    pr$members   <- core_members(x, detection = pr$detection, prevalence = pr$prevalence,
                                 include.lowest = pr$include_lowest)
    pr$abundance <- suppressWarnings(core_abundance(
      ps, detection = pr$detection, prevalence = pr$prevalence,
      include.lowest = pr$include_lowest ))
    pairs[[i]] <- pr
  }

  hm   <- plot_core(x, plot.type = 'heatmap', detections = det)$data
  taxa <- levels(hm$Taxa)
  hp   <- matrix(NA_real_, length(taxa), length(det), dimnames = list(taxa, NULL))
  hp[cbind(match(as.character(hm$Taxa), taxa), as.integer(hm$DetectionThreshold))] <- hm$Prevalence

  list(detections = det, prevalence = prev, members = pairs,
       heatmap = list(taxa = taxa, prevalence = hp))
}

mb <- list(
  all = mb_subset(seq_len(nrow(counts))),
  A   = mb_subset(which(groups == 'A')),
  B   = mb_subset(which(groups == 'B')) )


#--------------------------------------------------
# q2-feature-table (written by core_features.py).
#--------------------------------------------------
read_q2 <- function (case) {
  lines <- readLines(file.path(dir, paste0('q2-', case, '.txt')))
  kv    <- strsplit(lines, '\t', fixed = TRUE)
  key   <- vapply(kv, `[[`, '', 1L)
  val   <- lapply(kv, function (p) if (length(p) > 1 && nzchar(p[[2]])) strsplit(p[[2]], ' ', fixed = TRUE)[[1]] else character(0))
  names(val) <- key
  fr    <- unhex(val$fractions)
  core  <- lapply(seq_along(fr), function (i) val[[sprintf('core_%d', i)]])
  sk    <- grep('^summary_', key, value = TRUE)
  summ  <- t(vapply(sk, function (k) unhex(val[[k]]), numeric(7)))
  dimnames(summ) <- list(sub('^summary_', '', sk), c('2%', '9%', '25%', '50%', '75%', '91%', '98%'))
  list(fractions = fr, min_count = unhex(val$min_count), core = core, summary = summ)
}
q2 <- list(all = read_q2('all'), A = read_q2('A'))

pyv <- readLines(file.path(dir, 'versions.txt'))

saveRDS(
  list(
    counts = counts, groups = groups, microbiome = mb, q2 = q2,
    versions = c(
      microbiome = as.character(packageVersion('microbiome')),
      phyloseq   = as.character(packageVersion('phyloseq')),
      pyv ) ),
  file.path('tests', 'full', 'expected', 'core_features.rds'), version = 2 )
message('Wrote tests/full/expected/core_features.rds')
