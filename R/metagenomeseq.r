# metagenomeseq() and metagenomeseq_zig(): R side of a port of
# metagenomeSeq's fitFeatureModel() and fitZig() (src/metagenomeseq.c).
#
# Port of fitFeatureModel(), fitZeroLogNormal(), fitZig() and MRcoefs()
# from metagenomeSeq 1.56.0; restructured for ecodive (the limma, glmnet
# and glm.fit steps they call rewritten from documentation), see
# plans/metagenomeseq.md and "Differences from metagenomeSeq" below.
#
# metagenomeSeq's notice:
#
#   metagenomeSeq: Copyright (c) Joseph Nathaniel Paulson, Nathan D. Olson,
#   Domenick J. Braccia, Justin Wagner, Hisham Talukder, Mihai Pop and
#   Hector Corrada Bravo (the authors named in metagenomeSeq's DESCRIPTION,
#   which has no other copyright line). Licensed under the Artistic License
#   2.0, below.
#
#   This file is a modified version of that code (Artistic License 2.0,
#   section 4), distributed as part of the package ecodive, which is not
#   metagenomeSeq and doesn't prevent metagenomeSeq from being installed.
#   How it differs: the user-visible differences are listed in
#   ?metagenomeseq ("Differences from metagenomeSeq"). ecodive's own parts
#   are Copyright (c) 2026 ecodive authors, under the MIT License
#   (https://opensource.org/license/mit).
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



#' metagenomeSeq: Zero-Inflated Log-Normal and Gaussian Models
#'
#' The two differential abundance models of metagenomeSeq (Paulson et al.
#' 2013): `metagenomeseq()` is its `fitFeatureModel()`, a zero-inflated
#' log-normal model of two groups, which the authors recommend;
#' `metagenomeseq_zig()` is its `fitZig()`, the zero-inflated Gaussian
#' mixture model (ZIG) that most papers cite. Both use cumulative-sum
#' scaling (CSS) normalization.
#'
#' @inheritParams da_lm
#'
#' @param counts  A numeric matrix of counts (samples \eqn{\times}
#'        features), or any of the objects listed under **Input Types**.
#'        Whole numbers are not required, but values must not be negative.
#'
#' @param groups  For `metagenomeseq()`: the grouping to compare, the name
#'        of a column of `data` or one value per sample; two groups, or pick
#'        two with `contrast`. For `metagenomeseq_zig()`, the term of
#'        interest of `formula`, as [da_lm()].
#'
#' @param contrast  `NULL` (the default) when `groups` has exactly two
#'        groups: the first (sorted, or the first factor level) is the
#'        reference. Otherwise two groups, `c(treatment, reference)`: the
#'        other samples are left out before normalization, as
#'        metagenomeSeq on a subset of the samples.
#'
#' @param norm  The size factors \eqn{s_j} that scale each sample:
#'        `'css'` (the default: metagenomeSeq's `cumNorm()`, see
#'        [size_factors()]), or `'tmm'`, `'rle'`, `'rle_poscounts'`,
#'        `'gmpr'` or `'percent'` (the sample totals). Only their ratios
#'        enter the model.
#'
#' @param shrink_positive,shrink_zero  `fitFeatureModel()`'s `spos` and
#'        `szero`: whether to shrink the positive part's variances
#'        (limma's `squeezeVar()`) and group coefficients (a ridge
#'        regression), and the zero part's coefficients (a penalized
#'        logistic regression). Defaults `TRUE` and `FALSE`, as
#'        metagenomeSeq.
#'
#' @param css_offset  For `metagenomeseq_zig()`: `TRUE` (the default,
#'        metagenomeSeq's `useCSSoffset`) to add each sample's
#'        \eqn{\log_2(s_j / 1000 + 1)}, with \eqn{s_j} its CSS normalization
#'        factor, to the count model's design as a covariate
#'        (`"scalingFactor"`, not tested); `FALSE` to leave normalization to
#'        the user (put a factor in `data` and `formula`).
#'
#' @param df_method  The residual degrees of freedom given to the
#'        empirical Bayes step: `'modified'` (the default, `zigControl()`'s
#'        `dfMethod`), the effective samples \eqn{\sum_j (1 - z_{ij})}
#'        minus the number of design columns; or `'default'`, the samples
#'        minus the design's rank.
#'
#' @param max_iters,tol  The EM algorithm's cap on iterations (default
#'        10) and tolerance (default `1e-4`): a feature stops being refitted
#'        when its negative log likelihood improves by a smaller proportion
#'        (`zigControl()`'s `maxit` and `tol`).
#'
#' @param p_adjust  How to adjust the p-values for testing many features
#'        (within each covariate for `metagenomeseq_zig()`): any method of
#'        [stats::p.adjust()]. Default `'BH'`, as metagenomeSeq's
#'        `MRcoefs()` (`"fdr"`).
#'
#' @return
#' `metagenomeseq()`: a data frame of class `ecodive_metagenomeseq`, one
#' row per feature:
#'
#'   * `feature`.
#'   * `log_fc`: the natural log fold change of the treatment group over
#'     the reference (`fitFeatureModel()`'s `logFC`).
#'   * `se`, `z`: its standard error, and `log_fc / se`.
#'   * `adj_factor`: the part of `log_fc` from the zero model (0 for the
#'     features positive in nearly every sample; `NaN` for the fallback
#'     features).
#'   * `p_value`, `p_adjusted`, `reject` (`p_adjusted <= alpha`).
#'   * `n_positive`: the samples where the feature is positive.
#'   * `flag`: `NA`, or why the feature was treated differently:
#'     `"fallback"` (too few positive values in a group, or a positive
#'     variance of 0: fitted by the linear model of \eqn{\log(m + 1)},
#'     see **Details**), `"zero_exclude"` (positive in all but at most 3
#'     samples: no zero model), or `"singular"` (the information matrix
#'     of its standard error is singular: `se` and the p-values are `NaN`).
#'
#' Attributes: `method`, `contrast` (the two groups), `n` (their
#' sizes), `norm`, `size_factors` and `norm_factors` (metagenomeSeq's
#' `normFactors`: CSS's own, else the size factors) of the samples used,
#' `tau` (the ridge regressions' scales, positive and zero part), `df_prior`
#' and `s2_prior` (`squeezeVar()`'s prior of the positive variances),
#' `smode` (the modes of the positive and zero parts' variances), `alpha`,
#' `p_adjust`, `log_base` (`exp(1)`), and per feature `mean` (the mean log
#' normalized positive value, for MA plots).
#'
#' `metagenomeseq_zig()`: a data frame of class `ecodive_metagenomeseq_zig`
#' with a row per feature and covariate (each design column but the
#' intercept and `"scalingFactor"`):
#'
#'   * `feature`, `covariate`.
#'   * `log2_fc`: the coefficient, a log2 fold change for a factor's level.
#'   * `se`, `t`, `df_total`: its moderated standard error, t-statistic and
#'     degrees of freedom (limma's `eBayes()`).
#'   * `p_value`, `p_adjusted`, `reject`.
#'   * `n_effective`: the feature's effective samples, \eqn{\sum_j (1 -
#'     z_{ij})} (`calculateEffectiveSamples()`).
#'
#' Attributes: `method`, `formula`, `groups`, `design` (with the scaling
#' column), `norm_factors` (CSS's, `NULL` without `css_offset`),
#' `lib_size`, `zero_coef` (the zero model's coefficients), `n_iters`
#' (the EM iterations run), `converged` (per feature: `FALSE` when it was
#' still being refitted after `max_iters`), `df_prior`, `s2_prior`, per
#' feature `s2_post`, `df_residual` and `mean` (the mean log2 count, limma's
#' `Amean`), `alpha`, `p_adjust` and `log_base` (2).
#'
#' @details
#' **The zero-inflated log-normal model (`metagenomeseq()`).** With
#' \eqn{m_{ij}} the counts divided by their sample's scaling factor
#' \eqn{s_j / \mathrm{median}(s)}, each feature has two parts:
#'
#' * a *positive part*: the log of its positive values is fitted by least
#'   squares to the group; the residual variances are shrunk by limma's
#'   empirical Bayes (`squeezeVar()`, Smyth 2004), and the group effect by
#'   a ridge regression whose penalty is the feature's shrunk variance over
#'   the variance \eqn{\tau} of the group effects of all features;
#' * a *zero part*: a logistic regression of presence on the group and the
#'   log scaling factor.
#'
#' The log fold change is the positive part's group effect plus an
#' adjustment \eqn{\log(\bar p_1 / \bar p_0)}, the log ratio of the
#' average probabilities of presence in the two groups, so it compares mean
#' abundances counting the zeros. Its standard error comes from the delta
#' method (Mills; metagenomeSeq's `calcStandardError()`), and the p-value
#' from the normal distribution, \eqn{2 (1 - \Phi(|z|))}. Features positive
#' in at most one sample of a group, or whose positive values fit the group
#' exactly (variance 0), are refitted instead by a linear model of
#' \eqn{\log(m + 1)} on the group and the log scaling factor, with its own
#' empirical Bayes moderation (over those features only, as metagenomeSeq;
#' `flag` `"fallback"`). Features positive in all but at most three
#' samples get no adjustment, and the positive part's standard deviation as
#' their standard error.
#'
#' **The zero-inflated Gaussian model (`metagenomeseq_zig()`).** Each
#' feature's \eqn{y_{ij} = \log_2(c_{ij} + 1)} is a mixture: a zero is
#' either a technical zero, with a probability \eqn{\pi_j} that depends on
#' the sample's library size \eqn{N_j} (\eqn{\mathrm{logit}\,\pi_j} linear
#' in \eqn{\log N_j}, shared by all features), or a draw from the feature's
#' Gaussian linear model of `formula` (plus the CSS scaling with
#' `css_offset`). An EM algorithm alternates weighted least squares per
#' feature, with weights \eqn{1 - z_{ij}} (the posterior probability that a
#' zero is a count), the zero model, and the update of \eqn{z}. Limma's
#' moderated t-tests (`eBayes()`) on the last weighted fits give the
#' p-values. The vignette suggests keeping the features with at least the
#' median `n_effective`.
#'
#' **Benchmarks.** `metagenomeseq_zig()` has badly inflated false
#' discovery rates on real data: the only method with many false
#' positives on null data in Weiss et al. (2017), an observed FDR around
#' 80\% in Wirbel et al. (2024), "too liberal" in Mallick et al. (2021),
#' and uncontrolled FDR that grew with sample size in Hawinkel et al.
#' (2019). Prefer `metagenomeseq()`, the plain tests ([da_lm()],
#' [da_wilcoxon()]) and [da_sensitivity()]. `metagenomeseq()` does
#' better: it controlled the FDR under random labels in Nearing et al.
#' (2022) and was "overall the best" in the unbalanced setting of Yang &
#' Chen (2022), but compares two groups only, was among the least
#' sensitive methods in Pelto et al. (2025), and controlled the FDR only
#' with at least 200 samples per group in Wirbel et al. (2024). Wirbel et
#' al. call `fitZig()` "mgs" and `fitFeatureModel()` "mgs2"; papers that
#' say only "metagenomeSeq" ran `fitZig()` until about 2016, and either
#' since.
#'
#' **Differences from metagenomeSeq.** This is a modified port of
#' metagenomeSeq 1.56.0's `fitFeatureModel()` and `fitZig()`
#' (Artistic-2.0). Every feature is reported, with `flag` for the special
#' cases; `metagenomeseq_zig()` reports every covariate at once (as one
#' `MRcoefs(by = )` call each), and `n_effective` instead of applying
#' `MRcoefs()`'s `eff` filter (which has no effect in 1.56.0); `contrast`
#' picks two groups of a larger grouping; `norm` offers other size factors
#' than CSS. The steps metagenomeSeq delegates to limma (`lmFit()`,
#' `squeezeVar()`, `eBayes()`), glmnet (the ridge regressions) and R
#' (`glm.fit()`, `density()`) are reimplemented: the variance shrinkage
#' follows limma 4 (the prior of `metagenomeseq()`'s positive variances,
#' whose degrees of freedom differ, by `fitFDistUnequalDF1()`; the original
#' `fitFDist()` when they are all equal, and for `metagenomeseq_zig()`),
#' so `metagenomeseq()`'s results differ somewhat from metagenomeSeq's
#' with limma 3.58 or earlier (Bioconductor 3.18), which used `fitFDist()`
#' throughout; with `shrink_zero = TRUE` the penalized
#' logistic regression is solved to convergence, where glmnet stops about
#' \eqn{10^{-4}} away; the density mode `smode`, which only fills in the
#' variances of features refitted by the fallback, is evaluated exactly
#' rather than by R's binned approximation. `NA`s in `counts` are an
#' error. Not ported: `fitFeatureModel()`'s permutation p-values (`B`), a
#' user zero model and the mixed model of `fitZig()`, and
#' `fitTimeSeries()`.
#'
#' **Agreement with metagenomeSeq.** Matched to metagenomeSeq 1.56.0 with
#' limma 4.0.0 and glmnet 5.2 on the package's `lungData` example and
#' simulated tables: the scaling, the
#' exclusions, the positive and zero fits, the shrunk variances, the
#' adjustment factors, standard errors, log fold changes and p-values of
#' `fitFeatureModel()`, and `fitZig()`'s weights \eqn{z}, coefficients,
#' degrees of freedom, moderated t and p-values, agree to about
#' \eqn{10^{-10}}. The exceptions are fits that don't converge in
#' metagenomeSeq either: the zero part's logistic regression of a feature
#' present in every sample of a group, or in none (whose coefficients
#' diverge, and agree to about \eqn{10^{-5}}; they enter the results only
#' through `shrink_zero`'s \eqn{\tau}), and glmnet's penalized logistic
#' regressions with `shrink_zero = TRUE` (above).
#'
#' **Computation.** Each feature is fitted on its own, in parallel; the
#' steps that pool features (the variance shrinkage, \eqn{\tau}, the EM's
#' zero model) run once, in a fixed order. Results are identical for any
#' number of `cpus`.
#'
#' @inheritSection documentation Input Types
#'
#' @references
#' Paulson, J. N., Stine, O. C., Bravo, H. C., & Pop, M. (2013).
#' Differential abundance analysis for microbial marker-gene surveys.
#' *Nature Methods*, 10, 1200-1202. \doi{10.1038/nmeth.2658}
#'
#' Smyth, G. K. (2004). Linear models and empirical Bayes methods for
#' assessing differential expression in microarray experiments.
#' *Statistical Applications in Genetics and Molecular Biology*, 3(1),
#' Article 3. \doi{10.2202/1544-6115.1027}
#'
#' Friedman, J., Hastie, T., & Tibshirani, R. (2010). Regularization paths
#' for generalized linear models via coordinate descent. *Journal of
#' Statistical Software*, 33(1), 1-22. \doi{10.18637/jss.v033.i01}
#'
#' Weiss, S., Xu, Z. Z., Peddada, S., et al. (2017). Normalization and
#' microbial differential abundance strategies depend upon data
#' characteristics. *Microbiome*, 5, 27. \doi{10.1186/s40168-017-0237-y}
#'
#' Hawinkel, S., Mattiello, F., Bijnens, L., & Thas, O. (2019). A broken
#' promise: microbiome differential abundance methods do not control the
#' false discovery rate. *Briefings in Bioinformatics*, 20, 210-221.
#' \doi{10.1093/bib/bbx104}
#'
#' Mallick, H., Rahnavard, A., McIver, L. J., et al. (2021). Multivariable
#' association discovery in population-scale meta-omics studies. *PLoS
#' Computational Biology*, 17(11), e1009442.
#' \doi{10.1371/journal.pcbi.1009442}
#'
#' Nearing, J. T., Douglas, G. M., Hayes, M. G., et al. (2022). Microbiome
#' differential abundance methods produce different results across 38
#' datasets. *Nature Communications*, 13, 342.
#' \doi{10.1038/s41467-022-28034-z}
#'
#' Yang, L., & Chen, J. (2022). A comprehensive evaluation of microbial
#' differential abundance analysis methods: current status and potential
#' solutions. *Microbiome*, 10, 130. \doi{10.1186/s40168-022-01320-0}
#'
#' Wirbel, J., Essex, M., Forslund, S. K., & Zeller, G. (2024). A realistic
#' benchmark for differential abundance testing and confounder adjustment in
#' human microbiome studies. *Genome Biology*, 25, 247.
#' \doi{10.1186/s13059-024-03390-9}
#'
#' Pelto, J., Auranen, K., Kujala, J. V., & Lahti, L. (2025). Elementary
#' methods provide more replicable results in microbial differential
#' abundance analysis. *Briefings in Bioinformatics*, 26, bbaf130.
#' \doi{10.1093/bib/bbaf130}
#'
#' @seealso [da_test()], [size_factors()], [limma()], [deseq2()],
#'   [da_sensitivity()], [plot.ecodive_metagenomeseq()].
#'
#' @export
#' @examples
#'     set.seed(1)
#'     mu  <- exp(runif(60, 1, 5))
#'     x   <- matrix(rnbinom(20 * 60, mu = rep(mu, each = 20), size = 0.5), 20, 60)
#'     x[11:20, 1:6] <- x[11:20, 1:6] * 5
#'     colnames(x) <- paste0('f', 1:60)
#'     grp <- rep(c('control', 'case'), each = 10)
#'
#'     res <- metagenomeseq(x, grp, cpus = 1)
#'     res
#'     plot(res)
#'
#'     # The zero-inflated Gaussian model (fitZig()).
#'     zig <- metagenomeseq_zig(x, groups = grp, cpus = 1)
#'     zig
#'
metagenomeseq <- function (
    counts, groups, data = NULL, contrast = NULL, margin = 1L, norm = 'css',
    shrink_positive = TRUE, shrink_zero = FALSE, alpha = 0.05,
    p_adjust = 'BH', cpus = n_cpus() ) {

  if (missing(groups)) groups <- NULL
  mgs_ffm_fit(environment())
}


#' @rdname metagenomeseq
#' @export
metagenomeseq_zig <- function (
    counts, formula = NULL, data = NULL, groups = NULL, margin = 1L,
    css_offset = TRUE, df_method = 'modified', max_iters = 10L, tol = 1e-4,
    alpha = 0.05, p_adjust = 'BH', cpus = n_cpus() ) {

  mgs_zig_fit(environment())
}



#------------------------------------------------------------------------------
# Checks shared by the two: TRUE / FALSE flags, and the counts.
#------------------------------------------------------------------------------
mgs_flag <- function (env, arg) {
  v <- env[[arg]]
  if (!isTRUE(v) && !isFALSE(v)) stop('`', arg, '` must be TRUE or FALSE.', call. = FALSE)
  v
}

mgs_input <- function (env) {
  env$norm        <- 'none'
  env$pseudocount <- NULL
  info <- da_input(env)
  counts <- env$counts
  vals <- switch(get_matrix_package(counts), base = counts, slam = counts$v, Matrix = counts@x)
  if (any(vals < 0))
    stop('`counts` must not contain negative values.', call. = FALSE)
  info
}

# limma's warnings about zero variances (src/ebayes.c's flags), as
# ebayes_squeeze().
mgs_eb_warn <- function (flags) {
  if (bitwAnd(flags, 2L))
    warning(
      'More than half of the residual variances are exactly zero: the ',
      'empirical Bayes moderation is unreliable.', call. = FALSE )
  else if (bitwAnd(flags, 1L))
    warning(
      'Some residual variances are exactly zero; they were raised to ',
      '1e-5 times the median to estimate the prior (as limma does).', call. = FALSE )
}



#------------------------------------------------------------------------------
# metagenomeseq(): fitFeatureModel(). `v_post` (the tests): the positive
# variances to use instead of squeezeVar()'s. details = TRUE returns
# list(result, fit (C_metagenomeseq()'s list)).
#------------------------------------------------------------------------------
mgs_ffm_fit <- function (env, details = FALSE, v_post = NULL) {

  norms <- c('css', 'tmm', 'rle', 'rle_poscounts', 'gmpr', 'percent')
  norm  <- env$norm
  if (!is.character(norm) || length(norm) != 1L || is.na(norm) || !tolower(norm) %in% norms)
    stop(
      "`norm` must be one of 'css', 'tmm', 'rle', 'rle_poscounts', 'gmpr', ",
      "or 'percent'.", call. = FALSE )
  norm <- tolower(norm)
  spos <- mgs_flag(env, 'shrink_positive')
  szer <- mgs_flag(env, 'shrink_zero')

  info <- mgs_input(env)
  n    <- info$n

  des <- test_group_values(env$groups, env$data, n, info$samples, ref = '`counts`')
  val <- des$groups
  lev <- if (is.factor(val)) levels(val) else sort(unique(val), method = 'radix')
  lab <- as.character(lev)
  gi  <- if (is.factor(val)) as.integer(val) else match(val, lev)

  ct <- env$contrast
  if (is.null(ct)) {
    if (length(lab) != 2L)
      stop(
        'metagenomeseq() compares two groups, and `groups` has ', length(lab),
        ': choose two with `contrast = c(treatment, reference)`.', call. = FALSE )
    trt <- 2L
    ref <- 1L
  }
  else {
    if (is.factor(ct)) ct <- as.character(ct)
    if (!is.atomic(ct) || length(ct) != 2L || anyNA(ct))
      stop('`contrast` must be two groups, c(treatment, reference).', call. = FALSE)
    find <- function (v) {
      i <- match(as.character(v), lab)
      if (is.na(i))
        stop(
          '`contrast` group "', v, '" is not one of the groups in `groups`: ',
          paste0('"', lab, '"', collapse = ', '), '.', call. = FALSE )
      i
    }
    trt <- find(ct[[1]])
    ref <- find(ct[[2]])
    if (trt == ref)
      stop('The two groups in `contrast` must be different.', call. = FALSE)
  }

  use <- gi == trt | gi == ref
  x   <- as.double(gi[use] == trt)
  if (sum(use) < 4L)
    stop('metagenomeseq() needs at least 4 samples in the two groups.', call. = FALSE)

  if (!is.null(v_post)) v_post <- as.double(v_post)
  fit <- .Call(
    C_metagenomeseq, env$counts, env$margin, match(norm, NORM_NAMES) - 1L,
    if (all(use)) NULL else as.integer(use), x, spos, szer, v_post, env$cpus )
  mgs_eb_warn(fit$flags)

  D  <- info$D
  lf <- fit$log_fc
  se <- fit$se
  z  <- lf / se
  p  <- 2 * (1 - stats::pnorm(abs(z)))
  for (v in c('lf', 'se', 'z', 'p')) { w <- get(v); w[is.na(w)] <- NaN; assign(v, w) }
  adj <- da_adjust(p, env$p_adjust, env$alpha)

  af <- fit$adj_factor
  af[fit$fallback | is.na(af)] <- NaN

  flag <- rep(NA_character_, D)
  flag[fit$zero_exclude & !fit$fallback] <- 'zero_exclude'
  flag[!fit$fallback & !fit$zero_exclude & is.nan(se)] <- 'singular'
  flag[fit$fallback] <- 'fallback'

  out <- data.frame(
    feature    = info$features,
    log_fc     = lf,
    se         = se,
    z          = z,
    adj_factor = af,
    p_value    = p,
    p_adjusted = adj$p_adjusted,
    reject     = adj$reject,
    n_positive = fit$n_pos[, 1] + fit$n_pos[, 2],
    flag       = flag,
    stringsAsFactors = FALSE )

  samples <- info$samples[use]
  nm      <- function (v) if (is.null(samples)) v else stats::setNames(v, samples)
  ml      <- fit$mean_log
  ml[is.na(ml)] <- NaN

  attr(out, 'method')       <- 'metagenomeseq'
  attr(out, 'contrast')     <- c(treatment = lab[[trt]], reference = lab[[ref]])
  attr(out, 'n')            <- c(treatment = sum(gi == trt), reference = sum(gi == ref))
  attr(out, 'norm')         <- norm
  attr(out, 'size_factors') <- nm(fit$size_factors)
  attr(out, 'norm_factors') <- nm(fit$norm_factors)
  attr(out, 'tau')          <- c(positive = fit$tau_pos, zero = fit$tau_zero)
  attr(out, 'df_prior')     <- fit$df_prior
  attr(out, 's2_prior')     <- fit$s2_prior
  attr(out, 'smode')        <- c(positive = fit$smode_pos, zero = fit$smode_zero)
  attr(out, 'alpha')        <- env$alpha
  attr(out, 'p_adjust')     <- env$p_adjust
  attr(out, 'log_base')     <- exp(1)
  attr(out, 'mean')         <- stats::setNames(ml, info$features)
  class(out) <- c('ecodive_metagenomeseq', 'data.frame')

  if (details) return (list(result = out, fit = fit))
  out
}



#------------------------------------------------------------------------------
# metagenomeseq_zig(): fitZig() and MRcoefs(). details = TRUE returns
# list(result, fit (C_metagenomeseq_zig()'s list, with z), eb).
#------------------------------------------------------------------------------
mgs_zig_fit <- function (env, details = FALSE) {

  css <- mgs_flag(env, 'css_offset')
  dfm <- env$df_method
  if (!is.character(dfm) || length(dfm) != 1L || is.na(dfm) || !dfm %in% c('modified', 'default'))
    stop("`df_method` must be 'modified' or 'default'.", call. = FALSE)
  mi <- env$max_iters
  if (!is.numeric(mi) || length(mi) != 1L || is.na(mi) || mi < 1 || mi != round(mi))
    stop('`max_iters` must be a whole number, 1 or more.', call. = FALSE)
  tol <- env$tol
  if (!is.numeric(tol) || length(tol) != 1L || is.na(tol) || tol < 0)
    stop('`tol` must be a single number, 0 or more.', call. = FALSE)

  info <- mgs_input(env)
  n    <- info$n

  des <- da_design(env$formula, env$data, env$groups, info$samples, n, 'metagenomeseq_zig')
  X   <- des$X
  dX  <- X
  attributes(dX) <- list(dim = dim(X), dimnames = list(NULL, colnames(X)))
  storage.mode(dX) <- 'double'

  nf <- NULL
  if (css) {
    sf <- size_factors(env$counts, 'css', env$margin, env$cpus)
    nf <- attr(sf, 'norm_factors', exact = TRUE)
    dX <- cbind(dX, scalingFactor = log2(nf / 1000 + 1))
  }
  P <- ncol(dX)
  if (n <= P)
    stop(
      'metagenomeseq_zig() needs more samples than design columns (', P,
      if (css) ', with the scaling factor' , ').', call. = FALSE )

  fit <- .Call(
    C_metagenomeseq_zig, env$counts, env$margin, dX, dfm == 'modified',
    as.integer(mi), as.double(tol), env$cpus, details )

  eb  <- ebayes_squeeze(fit$sigma^2, fit$df)
  int <- des$intercept + 1L
  tst <- setdiff(seq_len(P), c(int, if (css) P))
  if (!length(tst))
    stop('`formula` must have at least one term besides the intercept.', call. = FALSE)

  coefM <- fit$coef[, tst, drop = FALSE]
  sduM  <- fit$stdev_unscaled[, tst, drop = FALSE]
  mod   <- .Call(
    C_ebayes_moderate, coefM, sduM, as.double(fit$df), eb$var_post,
    as.double(eb$df_prior), integer(0), matrix(0, 0, 0) )
  tstat <- mod$t
  dft   <- mod$df_total
  pval  <- 2 * stats::pt(-abs(tstat), dft)
  se    <- sduM * sqrt(eb$var_post)

  D <- info$D
  K <- length(tst)
  nan <- function (m) { m[is.na(m)] <- NaN; m }
  coefM <- nan(coefM); se <- nan(se); tstat <- nan(tstat); pval <- nan(pval)
  dft[is.na(dft)] <- NaN

  padj   <- pval
  reject <- matrix(FALSE, D, K)
  for (k in seq_len(K)) {
    adj <- da_adjust(pval[, k], env$p_adjust, env$alpha)
    padj[, k]   <- adj$p_adjusted
    reject[, k] <- adj$reject
  }

  byrow    <- function (m) as.vector(t(m))
  features <- info$features
  out <- data.frame(
    feature     = rep(features, each = K),
    covariate   = rep(colnames(dX)[tst], times = D),
    log2_fc     = byrow(coefM),
    se          = byrow(se),
    t           = byrow(tstat),
    df_total    = rep(dft, each = K),
    p_value     = byrow(pval),
    p_adjusted  = byrow(padj),
    reject      = byrow(reject),
    n_effective = rep(fit$n_effective, each = K),
    stringsAsFactors = FALSE )

  samples <- info$samples
  nm      <- function (v) if (is.null(samples)) v else stats::setNames(v, samples)
  by_feat <- function (v) { v[is.na(v)] <- NaN; stats::setNames(v, features) }
  design  <- dX
  attr(design, 'assign') <- c(attr(X, 'assign'), if (css) NA_integer_)
  rownames(design) <- samples

  attr(out, 'method')       <- 'metagenomeseq_zig'
  attr(out, 'formula')      <- des$formula
  attr(out, 'groups')       <- des$groups
  attr(out, 'design')       <- design
  attr(out, 'norm_factors') <- if (css) nm(nf)
  attr(out, 'lib_size')     <- nm(fit$lib_size)
  attr(out, 'zero_coef')    <- stats::setNames(fit$zero_coef, c('(Intercept)', 'log(lib_size)'))
  attr(out, 'n_iters')      <- fit$n_iters
  attr(out, 'converged')    <- stats::setNames(!fit$active, features)
  attr(out, 'df_prior')     <- eb$df_prior
  attr(out, 's2_prior')     <- eb$var_prior
  attr(out, 's2_post')      <- by_feat(eb$var_post)
  attr(out, 'df_residual')  <- by_feat(fit$df)
  attr(out, 'mean')         <- by_feat(fit$amean)
  attr(out, 'alpha')        <- env$alpha
  attr(out, 'p_adjust')     <- env$p_adjust
  attr(out, 'log_base')     <- 2
  class(out) <- c('ecodive_metagenomeseq_zig', 'data.frame')

  if (details) return (list(result = out, fit = fit, eb = eb))
  out
}


# For the tests: metagenomeseq() (zig = FALSE) or metagenomeseq_zig()
# returning their details lists; `squeeze` fixes metagenomeseq()'s positive
# variances (D values) in place of squeezeVar()'s.
metagenomeseq_details <- function (counts, ..., zig = FALSE, squeeze = NULL) {
  f    <- if (zig) metagenomeseq_zig else metagenomeseq
  fm   <- as.list(formals(f))[-1L]
  fm   <- fm[!vapply(fm, function (v) identical(v, quote(expr = )), logical(1))]
  args <- utils::modifyList(lapply(fm, eval), list(...))
  env  <- list2env(c(list(counts = counts), args))
  if (zig) mgs_zig_fit(env, details = TRUE) else mgs_ffm_fit(env, details = TRUE, v_post = squeeze)
}



#' Plot a metagenomeSeq Result
#'
#' Views of a [metagenomeseq()] or [metagenomeseq_zig()] result, as for the
#' other DA methods (see [plot.ecodive_da_ttest()]).
#'
#' * `"volcano"`: the log fold change against the adjusted p-value.
#' * `"ma"`: the log fold change against the feature's mean: the mean log
#'   normalized positive value for [metagenomeseq()], the mean log2 count
#'   for [metagenomeseq_zig()].
#' * `"forest"`: the log fold changes and their confidence intervals of
#'   the `n_features` most significant features: normal intervals,
#'   \eqn{\mathrm{log\_fc} \pm z\,\mathrm{se}}, for [metagenomeseq()];
#'   moderated t intervals for [metagenomeseq_zig()].
#' * `"rank"`: every feature's log fold change, sorted.
#'
#' @param x  The result of [metagenomeseq()] or [metagenomeseq_zig()].
#'
#' @param covariate  For [metagenomeseq_zig()]: which covariate's
#'        coefficients to plot, as named in the result's `covariate`
#'        column. Defaults to the first column of the term of interest
#'        (`groups`), or else to the first covariate.
#'
#' @param type  The plot: `"volcano"` (the default), `"ma"`, `"forest"` or
#'        `"rank"`.
#'
#' @param conf_level  For `"forest"`: the confidence level of the
#'        intervals. Default `0.95`.
#'
#' @inheritParams plot.ecodive_linda
#'
#' @inheritSection plot.ecodive_ancombc Rank plots
#'
#' @return `x`, invisibly.
#'
#' @export
#' @examples
#'     set.seed(1)
#'     mu  <- exp(runif(60, 1, 5))
#'     x   <- matrix(rnbinom(20 * 60, mu = rep(mu, each = 20), size = 0.5), 20, 60)
#'     x[11:20, 1:6] <- x[11:20, 1:6] * 5
#'     grp <- rep(c('control', 'case'), each = 10)
#'     res <- metagenomeseq(x, grp, cpus = 1)
#'     plot(res)
#'     plot(res, type = 'ma')
#'     plot(metagenomeseq_zig(x, groups = grp, cpus = 1), type = 'forest')
plot.ecodive_metagenomeseq <- function (
    x, type = c('volcano', 'ma', 'forest', 'rank'), labels = 10,
    n_features = 30, conf_level = 0.95, numerator = NULL, denominator = NULL, ... ) {

  type <- test_plot_type(type, c('volcano', 'ma', 'forest', 'rank'))
  q <- mgs_plot_q(conf_level, Inf)
  da_plot(
    x, type, labels, n_features, list(...),
    est = x$log_fc, p = x$p_adjusted, reject = x$reject, feature = x$feature,
    mean = attr(x, 'mean', exact = TRUE), lo = x$log_fc - q * x$se,
    hi = x$log_fc + q * x$se,
    est_lab  = lfc_label(x),
    mean_lab = 'Mean log normalized abundance (positive values)',
    interval = sprintf('%s normal confidence intervals', plot_pct(conf_level)),
    num = numerator, den = denominator )
  invisible(x)
}


#' @rdname plot.ecodive_metagenomeseq
#' @export
plot.ecodive_metagenomeseq_zig <- function (
    x, covariate = NULL, type = c('volcano', 'ma', 'forest', 'rank'),
    labels = 10, n_features = 30, conf_level = 0.95, numerator = NULL,
    denominator = NULL, ... ) {

  type <- test_plot_type(type, c('volcano', 'ma', 'forest', 'rank'))
  covariate <- da_rank_covariate(x, covariate)
  r <- x[x$covariate == covariate, , drop = FALSE]
  q <- mgs_plot_q(conf_level, r$df_total)
  da_plot(
    x, type, labels, n_features, list(...),
    est = r$log2_fc, p = r$p_adjusted, reject = r$reject, feature = r$feature,
    mean = attr(x, 'mean', exact = TRUE), lo = r$log2_fc - q * r$se,
    hi = r$log2_fc + q * r$se,
    what     = covariate,
    est_lab  = lfc_label(x),
    mean_lab = 'Mean log2(count + 1)',
    interval = sprintf('%s moderated t intervals', plot_pct(conf_level)),
    num = numerator, den = denominator )
  invisible(x)
}


# The intervals' quantile: normal (df Inf) or t.
mgs_plot_q <- function (conf_level, df) {
  if (!is.numeric(conf_level) || length(conf_level) != 1L || is.na(conf_level) ||
      !(conf_level > 0 && conf_level < 1))
    stop('`conf_level` must be a single number strictly between 0 and 1.', call. = FALSE)
  stats::qt((1 + conf_level) / 2, df)
}
