# Copyright (c) 2026 ecodive authors
# Licensed under the MIT License: https://opensource.org/license/mit
#
# The CSS factors come from src/norm_css.c, a port of metagenomeSeq's
# cumNormStatFast() and calcNormFactors() (Artistic License 2.0; see that
# file and inst/COPYRIGHTS). TMM, RLE and GMPR are written clean room
# (src/size_factors.c).



#' Library Size Factors
#'
#' The per-sample divisors behind the library-size normalizations of
#' [normalize()] and every function with a `norm` argument: cumulative-sum
#' scaling (CSS, \pkg{metagenomeSeq}), the trimmed mean of M-values (TMM,
#' \pkg{edgeR}), relative log expression (RLE, \pkg{DESeq2}'s median of
#' ratios, and its `poscounts` variant), and the geometric mean of pairwise
#' ratios (GMPR, \pkg{GUniFrac}). `normalize(counts, norm)` divides each
#' sample by its factor.
#'
#' @inheritParams documentation
#'
#' @param counts  A count table (raw counts are best: these methods model
#'        sequencing depth). Non-integer values are allowed; negative, NA
#'        and infinite values are not.
#'
#' @param norm  Which size factors:
#'
#'   * `'css'`: Cumulative-sum scaling (Paulson et al. 2013), as
#'     \pkg{metagenomeSeq}'s `cumNorm()` with its default percentile
#'     (`cumNormStatFast()`).
#'   * `'tmm'`: The trimmed mean of M-values (Robinson & Oshlack 2010), as
#'     \pkg{edgeR}'s `normLibSizes(method = "TMM")` (formerly
#'     `calcNormFactors()`), with its default trims.
#'   * `'rle'`: Relative log expression (Anders & Huber 2010), the median
#'     of ratios to the features' geometric means, as \pkg{DESeq2}'s
#'     `estimateSizeFactors()`. Only features with a count in every sample
#'     are used, so a table where every feature has a zero can't be
#'     normalized this way: use `'rle_poscounts'` or `'gmpr'`.
#'   * `'rle_poscounts'`: \pkg{DESeq2}'s `estimateSizeFactors(type =
#'     "poscounts")`: each feature's geometric mean is the \eqn{n}-th root
#'     of the product of its non-zero counts, and each sample's median runs
#'     over its non-zero counts.
#'   * `'gmpr'`: The geometric mean of pairwise ratios (Chen et al. 2018),
#'     as \pkg{GUniFrac}'s `GMPR()` with its defaults (`min_ct = 2`,
#'     `intersect_no = 4`).
#'   * `'percent'`: Each sample's total (`normalize(norm = 'percent')`
#'     divides by it).
#'   * `'none'`: 1 for every sample.
#'
#'   Other `norm`s of [normalize()] are transformations, not scalings, and
#'   are an error here.
#'
#' @return A numeric vector of the samples' size factors, named by sample,
#'   with attribute `norm` (the method) and, for CSS and TMM, the values
#'   behind them:
#'
#'   | `norm` | Size factor \eqn{d_n} | `normalize()` then equals | Attributes |
#'   |:-------|:----------------------|:--------------------------|:-----------|
#'   | `'css'` | normFactor\eqn{_n} / 1000 | `metagenomeSeq::MRcounts(obj, norm = TRUE)` | `norm_factors` (metagenomeSeq's `normFactors()`), `quantile` (the percentile \eqn{p}) |
#'   | `'tmm'` | \eqn{N_n f_n / 10^6} | `edgeR::cpm()` with TMM-normalized library sizes | `norm_factors` (edgeR's `norm.factors` \eqn{f_n}, product 1), `lib_size` (\eqn{N_n}), `reference` (the reference sample's position) |
#'   | `'rle'`, `'rle_poscounts'` | DESeq2's size factor | `counts(dds, normalized = TRUE)` | |
#'   | `'gmpr'` | GMPR's size factor | the counts divided by `GMPR()` | |
#'
#'   So edgeR's effective library sizes are `attr(sf, 'lib_size') *
#'   attr(sf, 'norm_factors')`, which is `sf * 1e6`.
#'   `normalize(counts, norm)` is `identical()` to dividing each sample by
#'   its factor (for `'percent'`, unless every sample already sums to 1,
#'   which `normalize()` leaves as it is).
#'
#' @details
#' **Every sample counts.** Each sample's factor depends on the other
#' samples in the table (CSS's percentile, TMM's reference sample, RLE's
#' geometric means, GMPR's pairs), so adding or removing samples changes
#' it. [envfit()] and [pcoa_biplot()] compute the factors from the samples
#' they analyse; other functions use every sample of `counts`.
#'
#' **The methods**, with \eqn{x_{nf}} the count of feature \eqn{f} in
#' sample \eqn{n} and \eqn{N_n} the sample's total:
#'
#' * **CSS**: \eqn{p} is chosen from the data: each sample's non-zero
#'   values, sorted, are compared with their mean across samples at
#'   evenly spaced quantiles, and \eqn{p} is the first quantile where the
#'   median absolute difference jumps by more than 10% (at least 0.5).
#'   normFactor\eqn{_n} is the sum of the sample's counts up to its
#'   \eqn{p}-quantile of non-zero values.
#' * **TMM**: the reference is the sample whose upper quartile of
#'   \eqn{x_{nf}/N_n} is closest to their mean, or, when their median is
#'   below \eqn{10^{-20}} (in sparse tables, where most upper quartiles
#'   are 0), the sample with the largest \eqn{\sum_f \sqrt{x_{nf}}}, as
#'   in edgeR. For each other sample,
#'   over the features with counts in both, \eqn{M} is the log2 ratio of
#'   their proportions and \eqn{A} their mean log2 proportion; 30% of the
#'   \eqn{M} values and 5% of the \eqn{A} values are trimmed from each end,
#'   and \eqn{\log_2 f_n} is the mean of the rest, weighted by their
#'   inverse asymptotic variances. The \eqn{f_n} are scaled to a product of
#'   1.
#' * **RLE**: \eqn{d_n = \exp(\mathrm{median}_f(\log x_{nf} - \overline{\log
#'   x_{\cdot f}}))}.
#' * **GMPR**: for each pair of samples sharing at least 4 features that
#'   count at least 2 in both, \eqn{r_{ij}} is the median of
#'   \eqn{x_{if}/x_{jf}} over those features (\eqn{r_{ji} = 1 / r_{ij}});
#'   \eqn{d_i} is the geometric mean of \eqn{r_{ii} = 1} and the sample's
#'   \eqn{r_{ij}}.
#'
#' A sample's factor can be undefined: an empty sample (every method),
#' a sample with a single non-zero value (CSS), a sample with no qualifying
#' pair (GMPR), or, for `'rle'`, a table where every feature has a zero.
#' These are errors that name the sample; remove it or choose another
#' `norm`.
#'
#' **Matching the references.** The factors match metagenomeSeq 1.43.0's
#' `calcNormFactors()` (with the percentile of `cumNormStatFast()`
#' exactly), edgeR 4.0.16's `normLibSizes()`, DESeq2 1.42.1's
#' `estimateSizeFactors()` and GUniFrac 1.9's `GMPR()` to about
#' \eqn{10^{-15}}, relative. Two details:
#'
#' * `'rle_poscounts'` scales the factors to a geometric mean of 1, as
#'   `estimateSizeFactors(dds, type = "poscounts")` and PyDESeq2 do;
#'   `DESeq2::estimateSizeFactorsForMatrix(type = "poscounts")` doesn't, so
#'   its factors differ from these by one constant.
#' * `GMPR()` returns `NA` for a sample whose factor is exactly 1 (as when
#'   it shares features only with an identical sample); ecodive returns 1.
#'
#' @section Differences from metagenomeSeq:
#' The CSS code is a modified port of metagenomeSeq's (Artistic License
#' 2.0). It differs as follows:
#'
#' * An empty sample is an error that names it (`cumNormStatFast()` fails
#'   with another message).
#' * When no percentile qualifies (identical samples, or a single sample),
#'   0.5 is used; `cumNormStatFast()` fails.
#' * A sample whose factor isn't positive is an error. metagenomeSeq
#'   subtracts `.Machine$double.eps` from every value, zeros included, so
#'   values below about \eqn{10^{-15}} give it a negative factor, and
#'   negative normalized values.
#' * The "Default value being used." message isn't shown; the percentile
#'   is returned as the `quantile` attribute.
#' * Samples are threaded, and the matrices of sorted values and quantiles
#'   are never formed.
#'
#' @section Same names in other packages:
#' \pkg{BiocGenerics} (and so \pkg{DESeq2}) has `sizeFactors()`, an
#' accessor for the size factors stored in an object; edgeR's
#' `normLibSizes()` returns the TMM factors \eqn{f_n}, which are
#' `attr(size_factors(counts, 'tmm'), 'norm_factors')` here.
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
#' @seealso [normalize()], [qmp_scale()]
#'
#' @export
#' @examples
#'     # TMM size factors, and edgeR's normalization factors
#'     sf <- size_factors(ex_counts, 'tmm')
#'     sf
#'     attr(sf, 'norm_factors')
#'
#'     # normalize() divides each sample by its factor
#'     all.equal(normalize(ex_counts, 'tmm'), ex_counts / sf)
#'
#'     # The same normalization inside other functions
#'     d <- bray(ex_counts, norm = 'css')
#'
size_factors <- function (counts, norm, margin = 1L, cpus = n_cpus()) {

  if (missing(norm))
    stop("`norm` is required: 'css', 'tmm', 'rle', 'rle_poscounts', 'gmpr', 'percent', or 'none'.",
         call. = FALSE)
  if (!is.character(norm) || length(norm) != 1 || is.na(norm))
    stop("`norm` must be one of 'css', 'tmm', 'rle', 'rle_poscounts', 'gmpr', 'percent', or 'none'.",
         call. = FALSE)

  validate_counts()

  vals <- switch(get_matrix_package(counts), base = counts, slam = counts$v, Matrix = counts@x)
  if (!all(is.finite(vals)))
    stop('`counts` must not contain NA, NaN, or infinite values.', call. = FALSE)
  remove('vals')

  validate_norm()
  if (!norm %in% c(NORM_NONE, NORM_PERCENT, NORM_CSS:NORM_GMPR))
    stop("`norm = '", NORM_NAMES[[norm + 1L]], "'` is not a size-factor normalization: ",
         "use 'css', 'tmm', 'rle', 'rle_poscounts', 'gmpr', 'percent', or 'none'.",
         call. = FALSE)
  if (norm >= NORM_CSS && isTRUE(any(stored_values(counts) < 0)))
    stop('`counts` contains negative values; cannot perform ',
         SF_NORM_LABELS[[NORM_NAMES[[norm + 1L]]]], ' normalization.', call. = FALSE)
  validate_margin()
  validate_cpus()

  if (is.logical(counts) && is.matrix(counts)) storage.mode(counts) <- 'double'

  sf  <- .Call(C_size_factors, counts, margin, norm, cpus, 0L)
  att <- attributes(sf)
  attributes(sf) <- c(
    list(names = names(sf), norm = NORM_NAMES[[norm + 1L]]),
    att[setdiff(names(att), 'names')] )
  sf
}



#------------------------------------------------------------------------------
# CSS size factors with metagenomeSeq's cumNormStat(qFlag = TRUE) choosing the
# percentile, as MaAsLin 2's normalization = "CSS" does (item 71,
# maaslin2()), instead of cumNormStatFast(). For non-negative tables the two
# choose the same percentile; cumNormStat() also accepts a sample with a
# single non-zero value. Same result as size_factors(norm = 'css'): the
# factors normFactor / 1000, attributes norm_factors and quantile. In C, call
# css_factors(..., CSS_STAT, ...) (src/norm_css.h) directly.
#------------------------------------------------------------------------------
css_size_factors_stat <- function (counts, margin = 1L, cpus = n_cpus()) {
  validate_counts()
  vals <- switch(get_matrix_package(counts), base = counts, slam = counts$v, Matrix = counts@x)
  if (!all(is.finite(vals)))
    stop('`counts` must not contain NA, NaN, or infinite values.', call. = FALSE)
  if (any(vals < 0))
    stop('`counts` contains negative values; cannot perform CSS normalization.', call. = FALSE)
  remove('vals')
  validate_margin()
  validate_cpus()
  if (is.logical(counts) && is.matrix(counts)) storage.mode(counts) <- 'double'
  sf  <- .Call(C_size_factors, counts, margin, NORM_CSS, cpus, 1L)
  att <- attributes(sf)
  attributes(sf) <- c(list(names = names(sf), norm = 'css'), att[setdiff(names(att), 'names')])
  sf
}
