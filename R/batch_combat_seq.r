# Copyright (c) 2026 ecodive authors
# Licensed under the MIT License: https://opensource.org/license/mit
#
# batch_combat_seq(): an R and C port (with src/batch_combat_seq.c) of
# ComBat_seq() and its helpers from sva 3.60.0 (R/ComBat_seq.R,
# R/helper_seq.R; identical in sva 3.50.0), restructured for ecodive, see
# plans/batch_correction.md.
#
# sva's notice:
#
#   sva: Copyright (c) Jeffrey T. Leek, W. Evan Johnson, Hilary S. Parker,
#   Elana J. Fertig, Andrew E. Jaffe, Yuqing Zhang, John D. Storey and
#   Leonardo Collado Torres (the authors named in sva's DESCRIPTION, which
#   has no other copyright line). Licensed under the Artistic License 2.0,
#   below.
#
#   This file is a modified version of that code (Artistic License 2.0,
#   section 4), distributed as part of the package ecodive, which is not
#   sva and doesn't prevent sva from being installed. How it differs: the
#   computation is done in C (src/batch_combat_seq.c, which lists its own
#   differences), with ecodive's clean-room versions of the edgeR functions
#   ComBat_seq() calls; `counts` is samples x features by default
#   (`margin`) and may be any of ecodive's table types; `batch` and the
#   covariates (a `formula` over `data`, instead of `group`, `covar_mod` and
#   `full_mod`) follow ecodive's per-sample rules; the shrinkage weighs the
#   other features on the log scale; `gene.subset.n`'s subsets are drawn
#   with PCG from `seed`; non-integer counts and missing values are
#   refused; nothing is printed while it runs; and the result is the
#   corrected table with the estimates as attributes. The user-visible
#   differences are listed in ?batch_combat_seq ("Differences from sva").
#
#   Artistic License 2.0
#
#   Copyright (c) 2000-2006, The Perl Foundation.
#
#   Everyone is permitted to copy and distribute verbatim copies of this
#   license document, but changing it is not allowed.
#
#   Preamble
#   ********
#
#   This license establishes the terms under which a given free software
#   Package may be copied, modified, distributed, and/or redistributed.  The
#   intent is that the Copyright Holder maintains some artistic control over
#   the development of that Package while still keeping the Package
#   available as open source and free software.
#
#   You are always permitted to make arrangements wholly outside of this
#   license directly with the Copyright Holder of a given Package.  If the
#   terms of this license do not permit the full use that you propose to
#   make of the Package, you should contact the Copyright Holder and seek a
#   different licensing arrangement.
#
#   Definitions
#   ***********
#
#   "Copyright Holder" means the individual(s) or organization(s) named in
#   the copyright notice for the entire Package.
#
#   "Contributor" means any party that has contributed code or other
#   material to the Package, in accordance with the Copyright Holder's
#   procedures.
#
#   "You" and "your" means any person who would like to copy, distribute, or
#   modify the Package.
#
#   "Package" means the collection of files distributed by the Copyright
#   Holder, and derivatives of that collection and/or of those files.  A
#   given Package may consist of either the Standard Version, or a Modified
#   Version.
#
#   "Distribute" means providing a copy of the Package or making it
#   accessible to anyone else, or in the case of a company or organization,
#   to others outside of your company or organization.
#
#   "Distributor Fee" means any fee that you charge for Distributing this
#   Package or providing support for this Package to another party.  It does
#   not mean licensing fees.
#
#   "Standard Version" refers to the Package if it has not been modified, or
#   has been modified only in ways explicitly requested by the Copyright
#   Holder.
#
#   "Modified Version" means the Package, if it has been changed, and such
#   changes were not explicitly requested by the Copyright Holder.
#
#   "Original License" means this Artistic License as Distributed with the
#   Standard Version of the Package, in its current version or as it may be
#   modified by The Perl Foundation in the future.
#
#   "Source" form means the source code, documentation source, and
#   configuration files for the Package.
#
#   "Compiled" form means the compiled bytecode, object code, binary, or any
#   other form resulting from mechanical transformation or translation of
#   the Source form.
#
#   Permission for Use and Modification Without Distribution
#   ********************************************************
#
#   (1) You are permitted to use the Standard Version and create and use
#   Modified Versions for any purpose without restriction, provided that you
#   do not Distribute the Modified Version.
#
#   Permissions for Redistribution of the Standard Version
#   ******************************************************
#
#   (2) You may Distribute verbatim copies of the Source form of the
#   Standard Version of this Package in any medium without restriction,
#   either gratis or for a Distributor Fee, provided that you duplicate all
#   of the original copyright notices and associated disclaimers.  At your
#   discretion, such verbatim copies may or may not include a Compiled form
#   of the Package.
#
#   (3) You may apply any bug fixes, portability changes, and other
#   modifications made available from the Copyright Holder.  The resulting
#   Package will still be considered the Standard Version, and as such will
#   be subject to the Original License.
#
#   Distribution of Modified Versions of the Package as Source
#   **********************************************************
#
#   (4) You may Distribute your Modified Version as Source (either gratis or
#   for a Distributor Fee, and with or without a Compiled form of the
#   Modified Version) provided that you clearly document how it differs from
#   the Standard Version, including, but not limited to, documenting any
#   non-standard features, executables, or modules, and provided that you do
#   at least ONE of the following:
#
#   (a) make the Modified Version available to the Copyright Holder of the
#   Standard Version, under the Original License, so that the Copyright
#   Holder may include your modifications in the Standard Version.
#
#   (b) ensure that installation of your Modified Version does not prevent
#   the user installing or running the Standard Version.  In addition, the
#   Modified Version must bear a name that is different from the name of the
#   Standard Version.
#
#   (c) allow anyone who receives a copy of the Modified Version to make the
#   Source form of the Modified Version available to others under
#
#   (i) the Original License or
#
#   (ii) a license that permits the licensee to freely copy, modify and
#   redistribute the Modified Version using the same licensing terms that
#   apply to the copy that the licensee received, and requires that the
#   Source form of the Modified Version, and of any works derived from it,
#   be made freely available in that license fees are prohibited but
#   Distributor Fees are allowed.
#
#   Distribution of Compiled Forms of the Standard Version or Modified
#   ******************************************************************
#   Versions without the Source
#   ***************************
#
#   (5) You may Distribute Compiled forms of the Standard Version without
#   the Source, provided that you include complete instructions on how to
#   get the Source of the Standard Version.  Such instructions must be valid
#   at the time of your distribution.  If these instructions, at any time
#   while you are carrying out such distribution, become invalid, you must
#   provide new instructions on demand or cease further distribution.  If
#   you provide valid instructions or cease distribution within thirty days
#   after you become aware that the instructions are invalid, then you do
#   not forfeit any of your rights under this license.
#
#   (6) You may Distribute a Modified Version in Compiled form without the
#   Source, provided that you comply with Section 4 with respect to the
#   Source of the Modified Version.
#
#   Aggregating or Linking the Package
#   **********************************
#
#   (7) You may aggregate the Package (either the Standard Version or
#   Modified Version) with other packages and Distribute the resulting
#   aggregation provided that you do not charge a licensing fee for the
#   Package.  Distributor Fees are permitted, and licensing fees for other
#   components in the aggregation are permitted.  The terms of this license
#   apply to the use and Distribution of the Standard or Modified Versions
#   as included in the aggregation.
#
#   (8) You are permitted to link Modified and Standard Versions with other
#   works, to embed the Package in a larger work of your own, or to build
#   stand-alone binary or bytecode versions of applications that include the
#   Package, and Distribute the result without restriction, provided the
#   result does not expose a direct interface to the Package.
#
#   Items That are Not Considered Part of a Modified Version
#   ********************************************************
#
#   (9) Works (including, but not limited to, modules and scripts) that
#   merely extend or make use of the Package, do not, by themselves, cause
#   the Package to be a Modified Version.  In addition, such works are not
#   considered parts of the Package itself, and are not subject to the terms
#   of this license.
#
#   General Provisions
#   ******************
#
#   (10) Any use, modification, and distribution of the Standard or Modified
#   Versions is governed by this Artistic License.  By using, modifying or
#   distributing the Package, you accept this license.  Do not use, modify,
#   or distribute the Package, if you do not accept this license.
#
#   (11) If your Modified Version has been derived from a Modified Version
#   made by someone other than you, you are nevertheless required to ensure
#   that your Modified Version complies with the requirements of this
#   license.
#
#   (12) This license does not grant you the right to use any trademark,
#   service mark, tradename, or logo of the Copyright Holder.
#
#   (13) This license includes the non-exclusive, worldwide, free-of-charge
#   patent license to make, have made, use, offer to sell, sell, import and
#   otherwise transfer the Package with respect to any patent claims
#   licensable by the Copyright Holder that are necessarily infringed by the
#   Package.  If you institute patent litigation (including a cross-claim or
#   counterclaim) against any party alleging that the Package constitutes
#   direct or contributory patent infringement, then this Artistic License
#   to you shall terminate on the date that such litigation is filed.
#
#   (14) Disclaimer of Warranty: THE PACKAGE IS PROVIDED BY THE COPYRIGHT
#   HOLDER AND CONTRIBUTORS "AS IS' AND WITHOUT ANY EXPRESS OR IMPLIED
#   WARRANTIES.  THE IMPLIED WARRANTIES OF MERCHANTABILITY, FITNESS FOR A
#   PARTICULAR PURPOSE, OR NON-INFRINGEMENT ARE DISCLAIMED TO THE EXTENT
#   PERMITTED BY YOUR LOCAL LAW.  UNLESS REQUIRED BY LAW, NO COPYRIGHT
#   HOLDER OR CONTRIBUTOR WILL BE LIABLE FOR ANY DIRECT, INDIRECT,
#   INCIDENTAL, OR CONSEQUENTIAL DAMAGES ARISING IN ANY WAY OUT OF THE USE
#   OF THE PACKAGE, EVEN IF ADVISED OF THE POSSIBILITY OF SUCH DAMAGE.



#' ComBat-seq Batch Correction
#'
#' Removes batch effects from a count table, while keeping the effects of
#' named covariates: the negative binomial model of Zhang et al. (2020), a
#' port of `sva::ComBat_seq()`. The corrected table is still whole counts.
#'
#' @inheritParams batch_mmuphin
#'
#' @param counts  A table of counts (samples \eqn{\times} features: whole
#'        numbers, not negative), or any of the objects listed under
#'        **Input Types**.
#'
#' @param batch  The batch of each sample: one value per sample (matched to
#'        the samples by name when both are named), or the name of a column
#'        of `data`. At least two batches, each of at least two samples.
#'
#' @param shrink  Shrink each feature's batch effects towards those of the
#'        other features, weighted by how well they fit it (sva's
#'        empirical Bayes "Monte Carlo integration"). Default `FALSE`, as
#'        sva. Its time grows with the square of the number of features: see
#'        `n_shrink_features`.
#'
#' @param shrink_disp  With `shrink = TRUE`, also shrink the dispersions.
#'        Default `FALSE` (sva's `shrink.disp`).
#'
#' @param n_shrink_features  With `shrink = TRUE`: `NULL` (the default) to
#'        average over every other feature, or a number of features to draw
#'        at random for each feature (sva's `gene.subset.n`), which saves
#'        time on large tables.
#'
#' @param seed  Random seed for `n_shrink_features`'s draws (an integer;
#'        results are the same for any `cpus`). Default `0`.
#'
#' @return The corrected table: a dense numeric `matrix` of whole counts,
#'   of class `ecodive_batch`, in the orientation of `counts`, with its
#'   names. Attributes:
#'   \describe{
#'     \item{`method`}{`"combat_seq"`.}
#'     \item{`batch_effects`}{A data frame with a row per feature and batch:
#'       `feature`, `batch`, `gamma_hat` (the batch's effect on the
#'       feature's log mean count, from the negative binomial model),
#'       `gamma_star` (after shrinkage; equal to `gamma_hat` without
#'       `shrink`), `delta_hat` (the feature's dispersion in the batch) and
#'       `delta_star` (after shrinkage with `shrink_disp`; else equal).
#'       `NA` for features not adjusted.}
#'     \item{`adjusted`}{A logical per feature: `FALSE` for features with no
#'       counts in some batch, which are returned unchanged.}
#'     \item{`dispersion`}{Each adjusted feature's dispersion in the
#'       batch-free distribution: the mean of its batches' (shrunken)
#'       dispersions.}
#'     \item{`common_dispersion`}{Each batch's common dispersion, the
#'       starting point of its features' dispersions.}
#'     \item{`batch_means`, `batch_means_adjusted`}{Feature \eqn{\times}
#'       batch matrices of the mean counts, before and after.}
#'     \item{`overall_means`}{Each feature's mean count over all samples,
#'       before.}
#'   }
#'   See [batch_mmuphin()] for how the class behaves.
#'
#' @details
#' **The model.** Each feature's counts follow a negative binomial
#' distribution whose log mean is linear in the batch indicators and the
#' covariates, with the samples' library sizes (column sums of the adjusted
#' features) as offsets, and a dispersion per feature and batch. In each
#' batch, a common dispersion is estimated by Cox-Reid adjusted profile
#' likelihood over the features, then each feature's own (as edgeR's
#' `estimateGLMCommonDisp()` and `estimateGLMTagwiseDisp(prior.df = 0)`);
#' a batch with too few samples for its covariates uses the common value.
#' The model is fitted with a small prior count (1e-4, edgeR's `glmFit()`),
#' its batch coefficients are centred by their average weighted by batch
#' size, and \eqn{\hat\gamma} are the batch coefficients of the refitted
#' model, \eqn{\hat\mu} its fitted means.
#'
#' **The adjustment.** The batch-free mean of each count is \eqn{\mu^* =
#' \hat\mu e^{-\gamma^*}}, and the batch-free dispersion the mean of the
#' feature's batch dispersions. Each count above 1 is replaced by the count
#' at the same quantile of the batch-free distribution: \eqn{1 +
#' F^{-1}_{\mu^*, \phi^*}(F_{\hat\mu, \hat\phi}(y - 1))}; counts of 0 and 1
#' are kept, as are counts in the far upper tail (a probability within
#' \eqn{10^{-4}} of 1). Zeros stay zeros.
#'
#' **Which method.** ComBat-seq models counts, so its output is counts,
#' ready for count-based methods ([deseq2()], [edger()], [bray()],
#' rarefaction). It was designed for RNA-seq and does not model zero
#' inflation: for sparse microbiome tables, [batch_mmuphin()] and
#' [batch_conqur()] were designed for it. As with every batch correction,
#' covariates that differ between batches must be named in `formula`, and
#' corrected values are for exploration and pooled analyses rather than for
#' testing.
#'
#' @section Differences from sva:
#'
#' `batch_combat_seq()` ports sva 3.60.0's `ComBat_seq()` (identical in
#' 3.50.0; Artistic License 2.0; Yuqing Zhang, W. Evan Johnson and the other
#' sva authors). sva's code calls edgeR (GPL) for the dispersions and the
#' model fits; ecodive's versions of those steps are its own, written from
#' edgeR's documentation and papers and matched to edgeR's outputs. The
#' corrected counts agree with `ComBat_seq()`'s, except:
#'
#' * `counts` is samples \eqn{\times} features by default (`margin`); sva
#'   takes features \eqn{\times} samples.
#' * `formula` and `data` name the covariates, instead of `group`,
#'   `covar_mod` and `full_mod`; `batch` and `data` follow ecodive's
#'   per-sample rules. Batches are the levels of a factor, else the sorted
#'   values.
#' * The model fits run to convergence; edgeR's stop at a tolerance of
#'   1e-6 for designs with covariates, so the estimates agree to about that
#'   (and to about 1e-10 without covariates), and a count can differ by one
#'   where a probability falls on a quantile's boundary (see the plan's
#'   measured agreement).
#' * With `shrink = TRUE`, the other features are weighted by their
#'   likelihoods on the log scale. sva multiplies the densities, which
#'   underflow to zero for batches of more than a few dozen samples; when
#'   every product is zero, sva leaves that feature unshrunk. Where sva's
#'   products are finite, the two agree to rounding.
#' * `n_shrink_features` draws its subsets with ecodive's random number
#'   generator from `seed`, not R's `sample()`.
#' * Counts must be whole numbers; `NA` is refused. Nothing is printed.
#'
#' **Same names in other packages:** none. sva's own function is
#' `ComBat_seq()`.
#'
#' @inheritSection documentation Input Types
#'
#' @references
#' Zhang, Y., Parmigiani, G., & Johnson, W. E. (2020). ComBat-seq: batch
#' effect adjustment for RNA-seq count data. *NAR Genomics and
#' Bioinformatics*, 2, lqaa078. \doi{10.1093/nargab/lqaa078}
#'
#' McCarthy, D. J., Chen, Y., & Smyth, G. K. (2012). Differential
#' expression analysis of multifactor RNA-Seq experiments with respect to
#' biological variation. *Nucleic Acids Research*, 40, 4288–4297.
#' \doi{10.1093/nar/gks042}
#'
#' Cox, D. R., & Reid, N. (1987). Parameter orthogonality and approximate
#' conditional inference. *Journal of the Royal Statistical Society B*, 49,
#' 1–39. \doi{10.1111/j.2517-6161.1987.tb01422.x}
#'
#' @seealso [batch_correct()]; [batch_mmuphin()], [batch_conqur()];
#'   [plot.ecodive_batch()].
#'
#' @export
#' @examples
#'     # Two runs of ten samples; the second reads ten features 3x higher.
#'     set.seed(1)
#'     counts <- matrix(
#'       rpois(20 * 30, 20), 20, 30,
#'       dimnames = list(paste0('S', 1:20), paste0('F', 1:30)) )
#'     batch <- rep(c('run1', 'run2'), each = 10)
#'     counts[11:20, 1:10] <- counts[11:20, 1:10] * 3
#'
#'     x <- batch_combat_seq(counts, batch)
#'     x
#'
#'     # Batch's share of the variation, before and after.
#'     permanova(bray(counts), batch)$statistic
#'     permanova(bray(x), batch)$statistic
#'
#'     plot(x, type = 'means')
batch_combat_seq <- function (
    counts, batch, formula = NULL, data = NULL, margin = 1L, shrink = FALSE,
    shrink_disp = FALSE, n_shrink_features = NULL, seed = 0L,
    cpus = n_cpus() ) {

  if (missing(batch)) batch <- NULL

  info <- batch_input()
  if (any(info$vals != round(info$vals)))
    stop('`counts` must be whole numbers: ComBat-seq models counts.', call. = FALSE)

  shrink      <- batch_flag(shrink, 'shrink')
  shrink_disp <- batch_flag(shrink_disp, 'shrink_disp')
  validate_seed()

  n_sub <- 0L
  if (!is.null(n_shrink_features)) {
    if (!is.numeric(n_shrink_features) || length(n_shrink_features) != 1 ||
        is.na(n_shrink_features) || n_shrink_features < 1 ||
        n_shrink_features %% 1 != 0 || n_shrink_features > .Machine$integer.max)
      stop('`n_shrink_features` must be NULL or a single positive integer.', call. = FALSE)
    n_sub <- as.integer(n_shrink_features)
  }

  design <- batch_design(batch, formula, data, info, min_size = 2L)
  lev    <- design$levels
  B      <- length(lev)
  mod    <- design$mod
  q      <- ncol(mod)

  # Each batch's design for its dispersions: the covariates with an
  # intercept, or (too few residual df, or rank deficient there, as sva)
  # only the intercept.
  bdes  <- vector('list', B)
  bfull <- logical(B)
  for (b in seq_len(B)) {
    idx <- which(design$codes == b - 1L)
    mb  <- cbind(1, mod[idx, , drop = FALSE])
    ok  <- length(idx) > q + 1L && qr(mb)$rank == q + 1L
    bfull[[b]] <- ok
    bdes[[b]]  <- if (ok) unname(mb) else matrix(1, length(idx), 1L)
  }

  res <- .Call(
    C_batch_combat_seq, info$counts, info$margin, design$codes,
    unname(design$X), B, bdes, bfull, seq(-6, 6, length.out = 11),
    shrink, shrink_disp, n_sub, seed, FALSE, cpus )

  switch(
    as.character(res$status),
    '1' = stop(
      'No feature has a count above 0 in every batch, so none can be ',
      'adjusted: ComBat-seq leaves features absent from a batch unchanged.',
      call. = FALSE ),
    '2' = stop(
      'Batch ', name_list(lev[res$which]), ' has no feature with 5 or more ',
      'counts, so its dispersion can\'t be estimated.', call. = FALSE ),
    '3' = stop(
      '`n_shrink_features` must be less than the number of features adjusted (',
      sum(res$keep), ').', call. = FALSE ) )

  cd <- res$common
  names(cd) <- lev
  disp <- res$dispersion
  disp[is.nan(disp)] <- NA_real_
  names(disp) <- info$features

  batch_result(
    res, info, design, 'combat_seq', res$keep,
    attrs = list(dispersion = disp, common_dispersion = cd) )
}


# For tests: the C result with mu_hat.
batch_combat_seq_details <- function (counts, batch, formula = NULL, data = NULL, cpus = 1L) {
  margin <- 1L
  info   <- batch_input()
  design <- batch_design(batch, formula, data, info, min_size = 2L)
  B <- length(design$levels); mod <- design$mod; q <- ncol(mod)
  bdes <- vector('list', B); bfull <- logical(B)
  for (b in seq_len(B)) {
    idx <- which(design$codes == b - 1L)
    mb  <- cbind(1, mod[idx, , drop = FALSE])
    ok  <- length(idx) > q + 1L && qr(mb)$rank == q + 1L
    bfull[[b]] <- ok
    bdes[[b]]  <- if (ok) unname(mb) else matrix(1, length(idx), 1L)
  }
  .Call(
    C_batch_combat_seq, info$counts, info$margin, design$codes,
    unname(design$X), B, bdes, bfull, seq(-6, 6, length.out = 11),
    FALSE, FALSE, 0L, 0L, TRUE, cpus )
}
