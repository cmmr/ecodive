# Writes tests/full/expected/shared_features.rds: inputs and reference
# results for test-shared_features.r, so that the tests need no reference
# package.
#
# Run from the package root:
#
#     Rscript data-raw/expected/shared_features.r        # writes the lists
#     python -I data-raw/expected/shared_features.py     # UpSetPlot's counts
#     R_LIBS=/path/to/lib/with/references Rscript data-raw/expected/shared_features.r
#
# The second R run computes the R references' counts and folds in
# UpSetPlot's.
#
# Which features each group has is decided here by the rule written out
# directly (a feature is in a group of n samples when its relative abundance,
# or with norm "none" its count, is above `detection` in at least
# max(1, ceiling(prevalence * n)) of them), without ecodive. The references
# then count the exclusive (and inclusive) intersections of those membership
# lists:
#
#   * UpSetR 1.4.1 (MIT): fromList(), then the frequencies of its Counter()
#     with upset()'s defaults (order.by = "freq", group.by = "degree");
#   * ComplexHeatmap 2.18.0 (MIT): comb_size(make_comb_mat(lst, mode =
#     "distinct")) and mode = "intersect" (inclusive intersections);
#   * VennDiagram 1.8.2 (GPL-2, output only): calculate.overlap(), each
#     region's members (3 to 5 sets; for 2 sets it gives each set and their
#     intersection, inclusive counts);
#   * ggVennDiagram 1.5.7 (GPL-3, output only): process_region_data(Venn())
#     (2 to 5 sets);
#   * UpSetPlot 0.9.0 (BSD-3): from_contents() and query()'s subset_sizes,
#     and its order of the subsets with sort_by = "degree" and "cardinality"
#     (see the Python script).
#
#   * MicEco 0.10.0 (GPL >= 3, output only; from GitHub through jsDelivr,
#     with phyloseq 1.46.0): ps_venn() on the counts themselves, so it
#     tests the rule too (see below).
#
#   * ampvis2 2.8.11 (AGPL-3, output only; from GitHub through jsDelivr):
#     amp_venn() on the counts (see below).
#
# Inputs (simulated):
#
#   counts      30 samples (S01-S30) x 50 features (F01-F50), integer
#               counts; F49 is absent everywhere and F50 present everywhere.
#   groupings   For k = 2 to 5 groups, each sample's group (A, B, ...), of
#               unequal sizes: 12/18; 6/10/14; 4/6/8/12; 3/5/6/7/9.
#   rules       detection, prevalence, norm: any read; at least half of the
#               group's samples; above 1% in at least half; in every sample;
#               above 2% in any sample; above 5 reads (norm "none") in at
#               least a third.
#
# Fields of the .rds:
#
#   counts, groupings, rules  As above.
#   cases       A list, one per (k, rule), each with:
#                 k, rule      The grouping and the row of `rules`;
#                 presence     features x groups, logical: the rule above;
#                 upsetr       Named integer: UpSetR's frequency of each
#                              exclusive intersection, named by its pattern
#                              ("1010": in the first and third groups);
#                 distinct     ComplexHeatmap's comb_size(), mode "distinct";
#                 intersect    ComplexHeatmap's comb_size(), mode "intersect";
#                 venndiagram  VennDiagram's region sizes, by pattern (empty
#                              regions left out: their pattern can't be told
#                              from their members); for 2 sets,
#                              venndiagram_inclusive instead;
#                 ggvenn       ggVennDiagram's region counts, by pattern;
#                 upsetplot    UpSetPlot's subset sizes, by pattern;
#                 upsetplot_degree, upsetplot_cardinality
#                              UpSetPlot's patterns in its sorted order.
#   miceco      A list, one per grouping and fraction ("k3_f0.5"), each with
#                 k, fraction;
#                 members      ps_venn(plot = FALSE): the features of each
#                              non-empty region, named "A__C" (NULL where
#                              ps_venn() errors);
#                 weight_relative, weight_counts
#                              ps_venn(weight = TRUE, relative = TRUE or
#                              FALSE)'s region values, named "A&C" (only at
#                              fractions 0 and 0.5).
#   ampvis2     A list, one per grouping and cutoffs ("k3_a0.1_f80"), each
#               with k, cut_a, cut_f and shared: each OTU's region, named by
#               OTU ("Core", "A_B", "C", "Non-core").

root <- 'data-raw/expected/shared_features'
dir.create(root, showWarnings = FALSE, recursive = TRUE)


#--------------------------------------------------
# Inputs.
#--------------------------------------------------
set.seed(67)
n <- 30L
D <- 50L
counts <- matrix(0L, n, D, dimnames = list(sprintf('S%02d', 1:n), sprintf('F%02d', 1:D)))
for (j in seq_len(D - 2L)) {
  p    <- stats::runif(1, 0.03, 0.9)
  pres <- stats::rbinom(n, 1, p) == 1
  counts[pres, j] <- as.integer(stats::rgeom(sum(pres), 1 / (1 + stats::runif(1, 2, 200))) + 1L)
}
counts[, D] <- as.integer(stats::rpois(n, 50) + 1L)   # F50 everywhere; F49 nowhere

sizes <- list(c(12, 18), c(6, 10, 14), c(4, 6, 8, 12), c(3, 5, 6, 7, 9))
groupings <- lapply(sizes, function (s) sample(rep(LETTERS[seq_along(s)], s)))
names(groupings) <- as.character(2:5)

rules <- data.frame(
  detection  = c(0, 0,   0.01, 0, 0.02, 5),
  prevalence = c(0, 0.5, 0.5,  1, 0,    1/3),
  norm       = c('percent', 'percent', 'percent', 'percent', 'percent', 'none'),
  stringsAsFactors = FALSE )


# The rule, written out.
presence_of <- function (counts, groups, detection, prevalence, norm) {
  v   <- if (norm == 'percent') counts / rowSums(counts) else counts
  lev <- sort(unique(groups))
  m   <- vapply(lev, function (g) {
    s    <- groups == g
    k    <- colSums(v[s, , drop = FALSE] > detection)
    need <- max(1, ceiling(prevalence * sum(s) - 1e-9 * sum(s)))
    k >= need
  }, logical(ncol(counts)))
  dimnames(m) <- list(colnames(counts), lev)
  m
}

cases <- list()
for (k in names(groupings)) for (r in seq_len(nrow(rules))) {
  pr <- presence_of(counts, groupings[[k]], rules$detection[[r]], rules$prevalence[[r]], rules$norm[[r]])
  cases[[sprintf('k%s_r%d', k, r)]] <- list(k = as.integer(k), rule = r, presence = pr)
}

# The membership lists, for the Python script: one line per case and group,
# "case<TAB>group<TAB>feature,feature,...".
lines <- unlist(lapply(names(cases), function (cs) {
  pr <- cases[[cs]]$presence
  vapply(colnames(pr), function (g) paste(cs, g, paste(rownames(pr)[pr[, g]], collapse = ','), sep = '\t'), '')
}))
writeLines(lines, file.path(root, 'lists.tsv'))


#--------------------------------------------------
# The references.
#--------------------------------------------------
have <- function (p) requireNamespace(p, quietly = TRUE)
refs <- c('UpSetR', 'ComplexHeatmap', 'VennDiagram', 'ggVennDiagram')
if (!all(vapply(refs, have, logical(1)))) {
  message('Wrote ', file.path(root, 'lists.tsv'), '; install ', paste(refs, collapse = ', '),
          ' and run again for the references.')
  quit(save = 'no')
}
futile.logger::flog.threshold(futile.logger::ERROR, name = 'VennDiagramLogger')

pattern_of <- function (pr, items) {
  vapply(items, function (f) paste(as.integer(pr[f, ]), collapse = ''), '')
}

upsetplot <- utils::read.delim(file.path(root, 'upsetplot.tsv'), colClasses = 'character')

for (cs in names(cases)) {
  pr  <- cases[[cs]]$presence
  k   <- ncol(pr)
  lst <- lapply(colnames(pr), function (g) rownames(pr)[pr[, g]])
  names(lst) <- colnames(pr)
  lst <- lst[lengths(lst) > 0]          # the references drop empty sets
  out <- cases[[cs]]

  # Patterns over all k groups, from a reference's pattern over the groups
  # in `lst`.
  widen <- function (p) {
    vapply(p, function (s) {
      bits <- strsplit(s, '')[[1]]
      full <- rep('0', k)
      full[match(names(lst), colnames(pr))] <- bits
      paste(full, collapse = '')
    }, '', USE.NAMES = FALSE)
  }

  if (length(lst) >= 2) {
    # UpSetR: Counter() as upset() calls it with its defaults.
    fl <- UpSetR::fromList(lst)
    fr <- UpSetR:::Counter(
      fl, length(lst), 1, names(lst), NA, 'gray23', 'freq', 'degree', NULL, NULL, c(TRUE, FALSE) )
    pat <- apply(fr[, names(lst), drop = FALSE], 1, paste, collapse = '')
    out$upsetr <- stats::setNames(as.integer(fr$freq), widen(pat))

    # ComplexHeatmap.
    m <- ComplexHeatmap::make_comb_mat(lst, mode = 'distinct')
    out$distinct  <- stats::setNames(as.integer(ComplexHeatmap::comb_size(m)), widen(ComplexHeatmap::comb_name(m)))
    m <- ComplexHeatmap::make_comb_mat(lst, mode = 'intersect')
    out$intersect <- stats::setNames(as.integer(ComplexHeatmap::comb_size(m)), widen(ComplexHeatmap::comb_name(m)))

    # VennDiagram and ggVennDiagram (2 to 5 sets).
    if (length(lst) <= 5) {
      # For 2 sets, calculate.overlap() gives each set and their
      # intersection (inclusive): keyed by the groups all members share.
      ov  <- VennDiagram::calculate.overlap(lst)
      ov  <- ov[lengths(ov) > 0]
      key <- vapply(ov, function (it) {
        p <- unique(pattern_of(pr, it))
        if (length(lst) > 2) stopifnot(length(p) == 1)
        bits <- Reduce(`&`, lapply(strsplit(p, ''), `==`, '1'))
        paste(as.integer(bits), collapse = '')
      }, '', USE.NAMES = FALSE)
      if (length(lst) == 2) out$venndiagram_inclusive <- stats::setNames(as.integer(lengths(ov)), key)
      else out$venndiagram <- stats::setNames(as.integer(lengths(ov)), key)

      rd  <- ggVennDiagram::process_region_data(ggVennDiagram::Venn(lst))
      ids <- vapply(strsplit(rd$name, '/', fixed = TRUE), function (s) {
        full <- rep('0', k)
        full[match(s, colnames(pr))] <- '1'
        paste(full, collapse = '')
      }, '')
      out$ggvenn <- stats::setNames(as.integer(rd$count), ids)
    }
  }

  # UpSetPlot.
  up <- upsetplot[upsetplot$case == cs, , drop = FALSE]
  if (nrow(up)) {
    up <- up[up$what == 'size', , drop = FALSE]
    out$upsetplot <- stats::setNames(as.integer(up$value), up$pattern)
    od <- upsetplot[upsetplot$case == cs & upsetplot$what == 'degree', , drop = FALSE]
    oc <- upsetplot[upsetplot$case == cs & upsetplot$what == 'cardinality', , drop = FALSE]
    out$upsetplot_degree      <- od$pattern[order(as.integer(od$value))]
    out$upsetplot_cardinality <- oc$pattern[order(as.integer(oc$value))]
  }

  cases[[cs]] <- out
}


#--------------------------------------------------
# MicEco's ps_venn() (GPL >= 3, output only), on phyloseq objects of the
# counts: the members of each region (plot = FALSE) at fractions 0, 1/3, 0.5,
# 0.8 and 1, and the weighted regions (weight = TRUE, the eulerr fit's
# original.values) with relative = TRUE and FALSE at fractions 0 and 0.5.
# ps_venn() errors at fraction 1 with 2 groups ("second argument must be a
# list"); that case is NULL.
#--------------------------------------------------
miceco <- NULL
if (have('MicEco') && have('phyloseq')) {
  refs   <- c(refs, 'MicEco', 'phyloseq')
  miceco <- list()
  for (k in names(groupings)) {
    g  <- groupings[[k]]
    ps <- phyloseq::phyloseq(
      phyloseq::otu_table(counts, taxa_are_rows = FALSE),
      phyloseq::sample_data(data.frame(grp = g, row.names = rownames(counts))) )
    for (fr in c(0, 1/3, 0.5, 0.8, 1)) {
      nm <- sprintf('k%s_f%s', k, format(round(fr, 3)))
      m  <- tryCatch(MicEco::ps_venn(ps, 'grp', fraction = fr, plot = FALSE), error = function (e) NULL)
      out <- list(k = as.integer(k), fraction = fr, members = m)
      if (fr %in% c(0, 0.5)) {
        ov <- function (rel) {
          p <- MicEco::ps_venn(ps, 'grp', fraction = fr, weight = TRUE, relative = rel)
          p$data$original.values
        }
        out$weight_relative <- ov(TRUE)
        out$weight_counts   <- ov(FALSE)
      }
      miceco[[nm]] <- out
    }
  }
}


#--------------------------------------------------
# ampvis2's amp_venn() (AGPL-3, output only; at most 3 groups), on the
# counts: each OTU's region ("Shared": "Core", "A_B", ..., "Non-core") from
# detailed_output = TRUE, at cut_a 0, 0.1, 1 and 2 (%) and cut_f 25, 50, 80
# (its default) and 100 (%), for 2 and 3 groups. amp_load() drops OTUs with
# no reads, so they have no label.
#--------------------------------------------------
ampvis2 <- NULL
if (have('ampvis2')) {
  refs    <- c(refs, 'ampvis2')
  ampvis2 <- list()
  for (k in c('2', '3')) {
    g <- groupings[[k]]
    d <- suppressWarnings(suppressMessages(ampvis2::amp_load(
      otutable = as.data.frame(t(counts)),
      metadata = data.frame(SampleID = rownames(counts), grp = g) )))
    for (ca in c(0, 0.1, 1, 2)) for (cf in c(25, 50, 80, 100)) {
      v <- suppressWarnings(suppressMessages(ampvis2::amp_venn(
        d, group_by = 'grp', cut_a = ca, cut_f = cf, detailed_output = TRUE )))
      ampvis2[[sprintf('k%s_a%s_f%s', k, ca, cf)]] <- list(
        k = as.integer(k), cut_a = ca, cut_f = cf,
        shared = stats::setNames(v$Otutable$Shared, v$Otutable$OTU) )
    }
  }
}

versions <- vapply(refs, function (p) as.character(utils::packageVersion(p)), '')
print(versions)

saveRDS(
  list(counts = counts, groupings = groupings, rules = rules, cases = cases, miceco = miceco,
       ampvis2 = ampvis2, versions = versions),
  'tests/full/expected/shared_features.rds', version = 2 )
