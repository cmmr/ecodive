# Copyright (c) 2026 ecodive authors
# Licensed under the MIT License: https://opensource.org/license/mit



#' Normalize a Count Table
#'
#' Applies one of the transformations that [beta_div()], [pca()], and
#' [envfit()] offer through their `norm` argument, and returns the result.
#' The values are exactly those that these functions compute internally.
#'
#' @inheritParams documentation
#'
#' @param norm  The transformation:
#'
#'   * `'percent'`: Relative abundance: each sample's counts divided by
#'     their sum (so they sum to 1).
#'   * `'chord'`: Each sample's counts divided by their Euclidean norm
#'     (so their squares sum to 1).
#'   * `'hellinger'`: The square root of each count divided by the sample's
#'     sum (the Hellinger transformation). Euclidean distances between the
#'     results are Hellinger distances.
#'   * `'binary'`: Presence/absence: 1 for each non-zero count.
#'   * `'clr'`: Centered log ratio: \eqn{\log(x + pseudocount)} minus the
#'     sample's mean of those logs, over every feature. Zeros get a value
#'     too, so the result is dense. See **Pseudocount** below.
#'   * `'rclr'`: Robust centered log ratio: \eqn{\log(x)} minus the mean
#'     log of the sample's non-zero counts, for non-zero counts only; zeros
#'     stay 0.
#'   * `'log'`: Log relative abundance (log-TSS): \eqn{\log} of each
#'     sample's proportions after adding `pseudocount` to every value,
#'     \eqn{\log((x + pseudocount) / \sum (x + pseudocount))}. It is the
#'     clr shifted by one constant per sample. Zeros get a value too, so the
#'     result is dense. See **Pseudocount** below.
#'   * `'chisq'`: The chi-square transformation (Legendre & Gallagher
#'     2001; vegan's `decostand(x, "chi.square")`):
#'     \eqn{\sqrt{T} x_{ij} / (r_i \sqrt{c_j})}, with \eqn{r_i} the sample's
#'     total, \eqn{c_j} the feature's total over all samples, and \eqn{T}
#'     the grand total. Euclidean distances between the results are
#'     chi-square distances ([chisq_distance()]). It depends on the whole
#'     table: the same sample gets other values in another table. Features
#'     that are absent from every sample, and samples that are empty, stay
#'     zero (vegan gives `NaN` for them).
#'   * `'css'`: Cumulative-sum scaling (Paulson et al. 2013;
#'     \pkg{metagenomeSeq}'s `MRcounts(norm = TRUE)`): each sample's counts
#'     divided by its sum up to a data-chosen percentile, over 1000.
#'   * `'tmm'`: The trimmed mean of M-values (Robinson & Oshlack 2010):
#'     counts per million of each sample's TMM-normalized library size, as
#'     \pkg{edgeR}'s `cpm()`.
#'   * `'rle'`: Relative log expression (Anders & Huber 2010; \pkg{DESeq2}'s
#'     median-of-ratios size factors, `counts(dds, normalized = TRUE)`).
#'     Not run-length encoding (that is `base::rle()`).
#'   * `'rle_poscounts'`: RLE with \pkg{DESeq2}'s `type = "poscounts"`
#'     geometric means, for tables where every feature has a zero.
#'   * `'gmpr'`: The geometric mean of pairwise ratios (Chen et al. 2018;
#'     \pkg{GUniFrac}'s `GMPR()`).
#'   * `'none'`: No transformation.
#'
#'   The last five divide each sample by a size factor that depends on every
#'   sample in the table; [size_factors()] returns them, and describes the
#'   methods and when a factor is undefined.
#'
#' @return The normalized table, with the same orientation (samples in rows
#'   or columns, as given by `margin`) and dimnames as `counts`, and in the
#'   same form where zeros stay zero:
#'
#'   * A base `matrix` gives a numeric `matrix`.
#'   * A \pkg{Matrix} `dgCMatrix`, `dgTMatrix`, or `dgeMatrix` gives the
#'     same class, and a \pkg{slam} `simple_triplet_matrix` gives a
#'     `simple_triplet_matrix`. Zeros are not stored.
#'   * A `phyloseq`, `rbiom`, or `SummarizedExperiment` object gives its
#'     normalized count matrix (not the object), in that object's
#'     orientation.
#'
#'   `norm = 'clr'` (and `'log'`) always gives a dense base `matrix`, since every zero
#'   becomes a (usually negative) value, which can take far more memory than
#'   a sparse input. [beta_div()], [pca()], and [envfit()] accept `norm =
#'   'clr'` themselves and never make that dense copy, so prefer them where
#'   you can. `normalize()` warns when the result would have more than
#'   \eqn{10^8} values (800 MB).
#'
#' @inheritSection pseudocount_section Pseudocount
#' @inheritSection ml_section Machine learning
#'
#' @details
#' **Size factors.** With `'css'`, `'tmm'`, `'rle'`, `'rle_poscounts'`
#' and `'gmpr'`, a sample's values depend on the other samples in `counts`,
#' so adding or removing samples changes them, as with `'chisq'`. Zeros
#' stay zero, so sparse tables stay sparse. `normalize(counts, norm)` is
#' `identical()` to dividing each sample by `size_factors(counts, norm)`.
#'
#' Samples whose counts are already proportions (summing to 1, within
#' \eqn{10^{-6}}) are left as they are by `norm = 'percent'`, as in the
#' functions with a `norm` argument. Stored zeros in sparse input are
#' dropped, and repeated entries of a `dgTMatrix` are summed.
#'
#' **Masking**: \pkg{BiocGenerics}, which is attached along with
#' \pkg{phyloseq} or \pkg{SummarizedExperiment}, also has a `normalize()`.
#' Whichever package was attached last masks the other's, so call
#' `ecodive::normalize()` to be sure of getting this one.
#'
#' @references
#' Paulson, J. N., Stine, O. C., Bravo, H. C., & Pop, M. (2013).
#' Differential abundance analysis for microbial marker-gene surveys.
#' *Nature Methods*, 10, 1200--1202. \doi{10.1038/nmeth.2658}
#'
#' Robinson, M. D., & Oshlack, A. (2010). A scaling normalization method for
#' differential expression analysis of RNA-seq data. *Genome Biology*, 11,
#' R25. \doi{10.1186/gb-2010-11-3-r25}
#'
#' Anders, S., & Huber, W. (2010). Differential expression analysis for
#' sequence count data. *Genome Biology*, 11, R106.
#' \doi{10.1186/gb-2010-11-10-r106}
#'
#' Chen, L., Reeve, J., Zhang, L., Huang, S., Wang, X., & Chen, J. (2018).
#' GMPR: a robust normalization method for zero-inflated count data with
#' application to microbiome sequencing data. *PeerJ*, 6, e4600.
#' \doi{10.7717/peerj.4600}
#'
#' Yerke, A., Fry Brumit, D., & Fodor, A. A. (2024). Proportion-based
#' normalizations outperform compositional data transformations in machine
#' learning applications. *Microbiome*, 12, 45.
#' \doi{10.1186/s40168-023-01747-z}
#'
#' @seealso [size_factors()], [beta_div()], [pca()], [envfit()], [rarefy()], [qmp_scale()]
#'
#' @export
#' @examples
#'     # Relative abundances
#'     normalize(ex_counts, 'percent')[, 1:4]
#'
#'     # Centered log ratios, with a pseudocount of 1 for the zeros
#'     clr <- normalize(ex_counts, 'clr', pseudocount = 1)
#'     rowSums(clr)  # 0 for every sample
#'
#'     # The same values as pca()'s own normalization
#'     a <- pca(ex_counts, norm = 'clr', pseudocount = 1, n_axes = 2)
#'     b <- pca(clr, n_axes = 2)
#'     all.equal(a, b)
#'
normalize <- function (
    counts, norm, margin = 1L, pseudocount = NULL, cpus = n_cpus() ) {

  if (missing(norm))
    stop("`norm` is required: 'percent', 'chord', 'hellinger', 'binary', 'clr', 'rclr', 'log', 'chisq', 'css', 'tmm', 'rle', 'rle_poscounts', 'gmpr', or 'none'.",
         call. = FALSE)
  if (!is.character(norm) || length(norm) != 1 || is.na(norm))
    stop("`norm` must be one of 'percent', 'chord', 'hellinger', 'binary', 'clr', 'rclr', 'log', 'chisq', 'css', 'tmm', 'rle', 'rle_poscounts', 'gmpr', or 'none'.",
         call. = FALSE)

  validate_counts()

  # As pca() and envfit(): NA would pass through, or become a presence.
  vals <- switch(get_matrix_package(counts), base = counts, slam = counts$v, Matrix = counts@x)
  if (!all(is.finite(vals)))
    stop('`counts` must not contain NA, NaN, or infinite values.', call. = FALSE)
  remove('vals')

  validate_norm()
  validate_pseudocount()
  validate_margin()
  validate_cpus()

  pkg <- get_matrix_package(counts)
  switch(
    EXPR = pkg,
    'base'   = { dims <- dim(counts);                 dn <- dimnames(counts) },
    'slam'   = { dims <- c(counts$nrow, counts$ncol); dn <- counts$dimnames  },
    'Matrix' = { dims <- counts@Dim;                  dn <- counts@Dimnames  } )

  clr   <- identical(norm, NORM_CLR) || identical(norm, NORM_LOG)
  dense <- clr || pkg == 'base' || inherits(counts, 'dgeMatrix')

  if (clr && prod(as.double(dims)) > 1e8)
    warning(
      sprintf('normalize(norm = "%s") gives a dense %s x %s matrix (%.1f GB). ',
        if (identical(norm, NORM_CLR)) 'clr' else 'log',
        dims[[1]], dims[[2]], prod(as.double(dims)) * 8 / 1e9),
      'beta_div(), pca() and envfit() accept it as `norm` without the copy.', call. = FALSE )

  if (is.logical(counts) && is.matrix(counts)) storage.mode(counts) <- 'double'

  res <- .Call(
    C_normalize, counts, margin, norm, as.double(pseudocount), dense, cpus )

  table_output(res, counts, dims, dense, keep_class = !clr)
}



#------------------------------------------------------------------------------
# A table computed in C (C_normalize(), C_qmp_scale()) in the form of
# `counts`, for normalize(), qmp_scale() and qmp_rarefy().
#
#   res         dense: a double matrix in counts' orientation; otherwise
#               list(i, j, x), the 0-based rows and columns, and the values,
#               of the non-zero entries in column-major order.
#   counts      The input table (after validate_counts()).
#   dims        Its dimensions.
#   dense       Whether `res` is a dense matrix.
#   keep_class  For a dense `res` from a dgeMatrix: return a dgeMatrix
#               (FALSE: the base matrix, as for norm = 'clr').
#
# The result has counts' class, orientation and dimnames. Sparse classes are
# rebuilt from the non-zero entries, so zeros are not stored.
#------------------------------------------------------------------------------
table_output <- function (res, counts, dims, dense, keep_class = TRUE) {

  pkg <- get_matrix_package(counts)
  dn  <- switch(pkg, base = dimnames(counts), slam = counts$dimnames, Matrix = counts@Dimnames)

  if (dense) {
    attr(res, 'totals') <- NULL
    dimnames(res) <- if (is.null(dn) || all(vapply(dn, is.null, logical(1)))) NULL else dn
    if (keep_class && inherits(counts, 'dgeMatrix')) {
      counts@x <- as.vector(res)
      counts@factors <- list()
      return (counts)
    }
    return (res)
  }

  if (pkg == 'slam')
    return (structure(
      list(
        i = res$i + 1L, j = res$j + 1L, v = res$x,
        nrow = as.integer(dims[[1]]), ncol = as.integer(dims[[2]]),
        dimnames = counts$dimnames ),
      class = 'simple_triplet_matrix' ))

  # dgCMatrix or dgTMatrix: same object, new entries.
  if (inherits(counts, 'dgTMatrix')) {
    counts@i <- res$i
    counts@j <- res$j
  }
  else {
    counts@i <- res$i
    counts@p <- c(0L, cumsum(tabulate(res$j + 1L, nbins = dims[[2]])))
  }
  counts@x       <- res$x
  counts@factors <- list()
  counts
}
