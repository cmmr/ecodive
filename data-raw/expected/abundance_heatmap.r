# Expected results for tests/full/test-abundance_heatmap.r. Output-only
# references (nothing of them is copied into ecodive; this script only runs
# them):
#
#   * pheatmap 1.0.13 (CRAN, GPL-2): the row and column orders of
#     pheatmap() on abundance_heatmap()'s drawn matrix, with Euclidean
#     distances between the rows, ecodive's Bray-Curtis distances between
#     the columns, and average (and complete) linkage. pheatmap calls
#     hclust(), so this shows that the plots agree.
#   * ComplexHeatmap 2.18.0 (Bioconductor 3.18, MIT): the orders of
#     Heatmap() on the same matrix, with and without its default
#     row_dend_reorder / column_dend_reorder (which reorder each tree by the
#     means); abundance_heatmap() doesn't reorder.
#   * seaborn 0.13.2 / SciPy 1.18.1 clustermap (BSD-3), as q2-feature-table's
#     heatmap calls it: log10(count + 1), Euclidean distances, average
#     linkage, from data-raw/expected/abundance_heatmap.py, whose text
#     outputs are in data-raw/expected/abundance_heatmap/.
#
# Run from the package root, with ecodive, pheatmap and ComplexHeatmap
# installed:
#
#     Rscript data-raw/expected/abundance_heatmap.r     # writes counts.tsv
#     python3 data-raw/expected/abundance_heatmap.py    # writes the seaborn outputs
#     Rscript data-raw/expected/abundance_heatmap.r     # writes the fixture
#
# (run with R 4.3.3, pheatmap 1.0.13, ComplexHeatmap 2.18.0.)

library(ecodive)
out_dir <- 'data-raw/expected/abundance_heatmap'
dir.create(out_dir, showWarnings = FALSE)


# 16 samples (two groups of 8) x 25 features, about a third zeros, with
# continuous scales so that no two features' means tie.
set.seed(43)
n <- 16; p <- 25
scale  <- exp(stats::rnorm(p, sd = 1.2)) * 30
shift  <- stats::rnorm(p, sd = 1)
grp    <- rep(c('A', 'B'), each = n / 2)
counts <- matrix(0, n, p)
for (j in seq_len(p))
  counts[, j] <- stats::rpois(n, scale[[j]] * exp(shift[[j]] * (grp == 'B')) * stats::rgamma(n, 1.5, 1.5))
dimnames(counts) <- list(paste0('S', seq_len(n)), paste0('OTU', seq_len(p)))
storage.mode(counts) <- 'integer'

counts_file <- file.path(out_dir, 'counts.tsv')
if (!file.exists(file.path(out_dir, 'seaborn_cophenetic.txt'))) {
  utils::write.table(counts, counts_file, sep = '\t', quote = FALSE)
  message('Wrote ', counts_file, '; now run data-raw/expected/abundance_heatmap.py, then this script again.')
  quit(save = 'no')
}
stopifnot(identical(
  unname(as.matrix(utils::read.delim(counts_file, row.names = 1))), unname(counts) ))


# The drawn matrix of abundance_heatmap(counts, n_features = 12): log10
# percent, zeros at the scale's bottom; features in rank order, samples in
# input order.
drawn <- function () {
  r  <- abundance_heatmap(counts, n_features = 12, clust = 'none', cpus = 1L)
  z  <- log10(r$values)
  z[r$values == 0] <- r$breaks[[1]]
  z  <- pmax(z, r$breaks[[1]])
  z
}
pdf(NULL)
z  <- drawn()
bc <- bray(counts)

ph <- lapply(c(average = 'average', complete = 'complete'), function (cl) {
  h <- pheatmap::pheatmap(
    z, clustering_distance_rows = 'euclidean', clustering_distance_cols = bc,
    clustering_method = cl, silent = TRUE )
  list(features = rownames(z)[h$tree_row$order], samples = colnames(z)[h$tree_col$order])
})

ch <- lapply(c(no_reorder = FALSE, reorder = TRUE), function (re) {
  h <- ComplexHeatmap::Heatmap(
    z, clustering_distance_rows = 'euclidean', clustering_method_rows = 'average',
    cluster_columns = stats::hclust(bc, 'average'),
    row_dend_reorder = re, column_dend_reorder = re )
  h <- ComplexHeatmap::draw(h)
  list(
    features = rownames(z)[ComplexHeatmap::row_order(h)],
    samples  = colnames(z)[ComplexHeatmap::column_order(h)] )
})
dev.off()


# seaborn / SciPy (q2-feature-table's heatmap).
sb <- list(
  cophenetic_samples  = scan(file.path(out_dir, 'seaborn_cophenetic.txt'), quiet = TRUE),
  leaves_samples      = scan(file.path(out_dir, 'seaborn_leaves_samples.txt'), quiet = TRUE) + 1L,
  leaves_features     = scan(file.path(out_dir, 'seaborn_leaves_features.txt'), quiet = TRUE) + 1L )


saveRDS(
  list(counts = counts, groups = grp, pheatmap = ph, complexheatmap = ch, seaborn = sb),
  'tests/full/expected/abundance_heatmap.rds', version = 2 )
