# Copyright (c) 2026 ecodive authors
# Licensed under the MIT License: https://opensource.org/license/mit


#' Beta Mean Pairwise and Mean Nearest Taxon Distance
#'
#' Phylogenetic dissimilarity between samples: how far apart, along a
#' phylogeny (or any dissimilarity among the taxa), the taxa of one sample
#' are from those of the other. **Beta MPD** (\eqn{\beta}MPD) is the mean
#' distance between a taxon of one sample and a taxon of the other; **beta
#' MNTD** (\eqn{\beta}MNTD) the mean distance from each taxon to its nearest
#' relative in the other sample (Webb et al. 2008; Fine & Kembel 2011;
#' Stegen et al. 2012). These are the between-sample forms of [mpd()] and
#' [mntd()], picante's `comdist()` and `comdistnt()`; the weighted forms
#' weight each taxon by its relative abundance. Beta MNTD is the
#' statistic behind [beta_nti()].
#'
#' @inherit documentation
#' @inheritParams mpd
#'
#' @param counts   A numeric matrix of non-negative abundances (samples
#'        \eqn{\times} taxa, see `margin`), or any of the other objects
#'        listed in "Input Types". Values need not be integers: the
#'        unweighted forms use only presence, and the weighted forms only
#'        relative abundances. The taxa must have names, to match them to
#'        the tips of `tree` or the labels of `taxa_dm`.
#'
#' @return A distance matrix: a `dist` object of class
#'   `c("ecodive_dist", "dist")`, as [beta_div()] returns. A pair with an
#'   empty sample is `NA`.
#'
#' @details
#'
#' For samples \eqn{k} and \eqn{l} with \eqn{S_k} and \eqn{S_l} taxa,
#' relative abundances \eqn{p_{ik}} (each sample's abundances divided by its
#' total), and distances \eqn{d_{ij}}:
#'
#' * **Beta MPD:** \eqn{\sum_{i \in k} \sum_{j \in l} d_{ij} / (S_k S_l)},
#'   the mean over every pair of a taxon of \eqn{k} and one of \eqn{l}.
#' * **Weighted beta MPD:** \eqn{\sum_{i \in k} \sum_{j \in l} p_{ik} p_{jl}
#'   d_{ij}}: the mean distance between an individual drawn from each
#'   sample.
#' * **Beta MNTD:** \eqn{\left[\sum_{i \in k} \min_{j \in l} d_{ij} +
#'   \sum_{j \in l} \min_{i \in k} d_{ij}\right] / (S_k + S_l)}: the mean,
#'   over the taxa of both samples, of the distance to the nearest taxon of
#'   the other sample.
#' * **Weighted beta MNTD:** \eqn{\frac{1}{2}\left[\sum_{i \in k} p_{ik}
#'   \min_{j \in l} d_{ij} + \sum_{j \in l} p_{jl} \min_{i \in k}
#'   d_{ij}\right]} (Stegen et al. 2012, eq. 1).
#'
#' A taxon found in both samples is its own nearest relative, at distance 0
#' (picante's `exclude.conspecifics = FALSE`). Note the different averages:
#' the unweighted beta MNTD averages over all \eqn{S_k + S_l} taxa (as
#' picante and phylocom do), the weighted one averages the two samples'
#' means.
#'
#' The four are also beta diversity metrics: `beta_div(counts, 'beta_mntd',
#' tree = tree)`, and likewise `'weighted_beta_mntd'`, `'beta_mpd'` and
#' `'weighted_beta_mpd'`. They are not true metrics: a sample's distance to
#' itself is 0 for beta MNTD, but beta MPD gives a sample with itself its
#' own [weighted_mpd()]-like mean distance, which is not 0.
#'
#'
#' **Speed and memory**
#'
#' With a tree, no taxa \eqn{\times} taxa matrix is formed. For beta MNTD,
#' the distance from every tip to the nearest taxon of a sample takes two
#' passes over the tree; then each pair needs one lookup per taxon. For
#' beta MPD, each pair's taxa are sorted into the tree's preorder and the
#' part of the tree that spans them (at most \eqn{2(S_k + S_l) - 1} nodes)
#' gives the sum over all pairs of taxa in one pass. With `taxa_dm`, each
#' pair reads its \eqn{S_k S_l} distances. Results are identical for any
#' number of `cpus`.
#'
#'
#' **Differences from picante**
#'
#' Values agree with picante 1.8.4's `comdist()` and `comdistnt()` (with
#' `dis = cophenetic(tree)` and `abundance.weighted` set to match) to about
#' \eqn{10^{-12}}, and with iCAMP's `bmpd()` and `bmntd()`. picante's
#' default is unweighted; Stegen et al. use the weighted beta MNTD. picante
#' sets the diagonal of its result to 0; a `dist` has no diagonal.
#'
#' @references
#' Webb, C. O., Ackerly, D. D., & Kembel, S. W. (2008). Phylocom: software
#' for the analysis of phylogenetic community structure and trait
#' evolution. *Bioinformatics*, 24(18), 2098-2100.
#' \doi{10.1093/bioinformatics/btn358}
#'
#' Fine, P. V. A., & Kembel, S. W. (2011). Phylogenetic community structure
#' and phylogenetic turnover across space and edaphic gradients in western
#' Amazonian tree communities. *Ecography*, 34(4), 552-565.
#' \doi{10.1111/j.1600-0587.2010.06548.x}
#'
#' Stegen, J. C., Lin, X., Konopka, A. E., & Fredrickson, J. K. (2012).
#' Stochastic and deterministic assembly processes in subsurface microbial
#' communities. *ISME Journal*, 6(9), 1653-1664.
#' \doi{10.1038/ismej.2012.22}
#'
#' @inheritSection documentation Input Types
#'
#' @family Phylogenetic metrics
#' @seealso [beta_nti()], [assembly_processes()]; [mpd()], [mntd()];
#'   [beta_div()].
#'
#' @export
#' @examples
#'     weighted_beta_mntd(ex_counts, ex_tree)
#'     beta_mntd(ex_counts, ex_tree)
#'     weighted_beta_mpd(ex_counts, ex_tree)
#'
#'     # The same through beta_div().
#'     beta_div(ex_counts, 'beta_mpd', tree = ex_tree)
#'
beta_mpd <- function (
    counts, tree = NULL, taxa_dm = NULL, margin = 1L, pairs = NULL,
    clust = NULL, cpus = n_cpus() ) {
  bphylo_metric(counts, tree, taxa_dm, 0L, FALSE, margin, pairs, clust, cpus, 'beta_mpd')
}

#' @rdname beta_mpd
#' @export
weighted_beta_mpd <- function (
    counts, tree = NULL, taxa_dm = NULL, margin = 1L, pairs = NULL,
    clust = NULL, cpus = n_cpus() ) {
  bphylo_metric(counts, tree, taxa_dm, 0L, TRUE, margin, pairs, clust, cpus, 'weighted_beta_mpd')
}

#' @rdname beta_mpd
#' @export
beta_mntd <- function (
    counts, tree = NULL, taxa_dm = NULL, margin = 1L, pairs = NULL,
    clust = NULL, cpus = n_cpus() ) {
  bphylo_metric(counts, tree, taxa_dm, 1L, FALSE, margin, pairs, clust, cpus, 'beta_mntd')
}

#' @rdname beta_mpd
#' @export
weighted_beta_mntd <- function (
    counts, tree = NULL, taxa_dm = NULL, margin = 1L, pairs = NULL,
    clust = NULL, cpus = n_cpus() ) {
  bphylo_metric(counts, tree, taxa_dm, 1L, TRUE, margin, pairs, clust, cpus, 'weighted_beta_mntd')
}



#' Beta Nearest Taxon Index
#'
#' Whether the phylogenetic turnover between two samples is greater or
#' less than chance: the standardized effect size of [weighted_beta_mntd()]
#' against randomly shuffled taxa (Stegen et al. 2012, 2013). Values above
#' +2 mean more turnover than expected (**heterogeneous selection**),
#' below -2 less (**homogeneous selection**); [assembly_processes()]
#' classifies the pairs.
#'
#' @inheritParams beta_mpd
#' @inheritParams documentation
#'
#' @param weighted   Use the abundance-weighted beta MNTD, as Stegen et al.
#'        and iCAMP do ([weighted_beta_mntd()]), or the unweighted one
#'        ([beta_mntd()]). Default: `TRUE`
#'
#' @param n_draws   The number of shuffles (null draws). Default: `999`
#'
#' @param seed   An integer seed for the shuffles. The same `seed` gives
#'        identical results, for any number of `cpus` and whichever `pairs`
#'        are computed. Default: `0`
#'
#' @return A distance matrix of the \eqn{\beta}NTI values (class
#'   `c("ecodive_dist", "dist")`, `method` `"beta_nti"`; negative values are
#'   normal), with attributes:
#'
#'   * `beta_mntd`, `null_mean`, `null_sd`: the observed beta MNTD, and the
#'     mean and standard deviation (divisor \eqn{n - 1}) of the null values,
#'     each one per element of the distance matrix, in the same order.
#'   * `n_draws`, `weighted`.
#'
#'   A pair with an empty sample is `NA`. When every null value equals the
#'   observed one (`null_sd` is 0), \eqn{\beta}NTI is 0, as in iCAMP.
#'
#' @details
#'
#' \deqn{\beta\textrm{NTI}_{kl} = \frac{\beta\textrm{MNTD}_{kl} -
#'   \overline{\beta\textrm{MNTD}}_{\textrm{null}}}{\textrm{sd}(\beta\textrm{MNTD}_{\textrm{null}})}}
#'
#' Each null draw shuffles the taxa across the tips of the tree (Kembel
#' 2009's "taxa shuffle", picante's `taxaShuffle()`), the same shuffle for
#' every pair of samples, and recomputes beta MNTD. The tree is first
#' pruned to the taxa of `counts` (as Stegen et al. did), so the taxa are
#' shuffled among themselves. Taxa that are absent from every sample stay
#' in the pool: remove them first if they should not. With `taxa_dm`, the
#' labels are shuffled in the same way.
#'
#' **Assumptions.** \eqn{\beta}NTI reads phylogenetic turnover as niche
#' turnover, which holds only if closely related taxa have similar
#' habitat preferences (phylogenetic signal), at least over short
#' phylogenetic distances. Check it first, for instance with a Mantel
#' correlogram ([mantel_correlogram()]) between differences in the taxa's
#' environmental optima and their phylogenetic distances (Stegen et al.
#' 2013, 2015). Stegen et al. used counts rarefied to an equal depth.
#'
#' **Speed and memory.** Each draw computes, for every sample, the
#' distance from every tip to the sample's nearest taxon (two passes over
#' the tree), then each pair's beta MNTD from lookups, so a draw costs
#' about \eqn{n T + n_{\textrm{pairs}} \bar{S}} steps for \eqn{n} samples,
#' \eqn{T} taxa and \eqn{\bar{S}} taxa per sample, with no taxa
#' \eqn{\times} taxa matrix. Draws run in parallel, each from its own
#' random-number stream, and are summed in a fixed order, so results are
#' identical for any number of `cpus`. Use `pairs` (for instance, only the
#' pairs within treatments) to save time with many samples.
#'
#'
#' **Differences from iCAMP and Stegen's scripts**
#'
#' Given the same shuffles, the null values equal picante's `comdistnt()`
#' on the shuffled distance matrices to about \eqn{10^{-12}}, and
#' \eqn{\beta}NTI is iCAMP's `bNTIn.p()` formula; the shuffles themselves
#' differ (ecodive's random numbers, PCG, rather than R's), so values differ
#' by Monte Carlo error. iCAMP (as picante's `taxaShuffle()`) shuffles the
#' taxa across every tip of the distance matrix it is given, where ecodive
#' first prunes the tree (or `taxa_dm`) to the taxa of `counts`: the same
#' when, as usual, the tree's tips are the table's taxa. iCAMP's default is
#' 1000 draws. Its `correct.special` option is not offered.
#'
#' @references
#' Stegen, J. C., Lin, X., Konopka, A. E., & Fredrickson, J. K. (2012).
#' Stochastic and deterministic assembly processes in subsurface microbial
#' communities. *ISME Journal*, 6(9), 1653-1664.
#' \doi{10.1038/ismej.2012.22}
#'
#' Stegen, J. C., Lin, X., Fredrickson, J. K., Chen, X., Kennedy, D. W.,
#' Murray, C. J., Rockhold, M. L., & Konopka, A. (2013). Quantifying
#' community assembly processes and identifying features that impose them.
#' *ISME Journal*, 7(11), 2069-2079. \doi{10.1038/ismej.2013.93}
#'
#' Kembel, S. W. (2009). Disentangling niche and neutral influences on
#' community assembly: assessing the performance of community phylogenetic
#' structure tests. *Ecology Letters*, 12(9), 949-960.
#' \doi{10.1111/j.1461-0248.2009.01354.x}
#'
#' Ning, D., Yuan, M., Wu, L., Zhang, Y., Guo, X., Zhou, X., Yang, Y.,
#' Arkin, A. P., Firestone, M. K., & Zhou, J. (2020). A quantitative
#' framework reveals ecological drivers of grassland microbial community
#' assembly in response to warming. *Nature Communications*, 11, 4717.
#' \doi{10.1038/s41467-020-18560-z}
#'
#' @inheritSection documentation Input Types
#'
#' @family Community assembly
#' @seealso [assembly_processes()], [raup_crick_bray()],
#'   [weighted_beta_mntd()]; [mntd_ses()] for the NTI of single samples.
#'
#' @export
#' @examples
#'     bnti <- beta_nti(ex_counts, ex_tree, n_draws = 99)
#'     bnti
#'     plot(bnti)
#'
beta_nti <- function (
    counts, tree = NULL, taxa_dm = NULL, weighted = TRUE, n_draws = 999L,
    margin = 1L, pairs = NULL, seed = 0L, cpus = n_cpus() ) {
  beta_nti_core(counts, tree, taxa_dm, weighted, n_draws, margin, pairs, seed, cpus)
}



#' Raup-Crick Dissimilarity from Null Communities
#'
#' Whether two samples share fewer (or more) individuals or taxa than
#' communities assembled at random from the regional pool. Removes the
#' effect of differences in richness from beta diversity (Chase et al.
#' 2011).
#'
#' * `raup_crick_bray()`: **RC\eqn{_{\textrm{bray}}}**, the abundance-based
#'   Raup-Crick of Stegen et al. (2013): where the observed Bray-Curtis
#'   dissimilarity falls among the Bray-Curtis dissimilarities of null
#'   communities, rescaled to -1 .. 1. Above +0.95: the samples share fewer
#'   individuals than chance (**dispersal limitation**, among pairs that
#'   [beta_nti()] doesn't put down to selection); below -0.95: more
#'   (**homogenizing dispersal**). Also called RCbray or RC_bray.
#' * `raup_crick_null()`: Chase et al.'s incidence-based Raup-Crick
#'   dissimilarity, vegan's `raupcrick()`: the probability that null
#'   communities share no more taxa than observed, from 0 (more similar
#'   than chance) to 1 (less).
#'
#' @inheritParams beta_nti
#' @inheritParams documentation
#'
#' @param counts   A numeric matrix of counts (samples \eqn{\times} taxa,
#'        see `margin`), or any of the other objects listed in "Input
#'        Types". For `raup_crick_bray()`, whole numbers (individuals are
#'        drawn): rarefy first (see [rarefy()]), as Stegen et al. did.
#'        `raup_crick_null()` uses only presence.
#'
#' @param n_draws   The number of null tables (one null community per sample).
#'        Default: `999`
#'
#' @return A distance matrix (class `c("ecodive_dist", "dist")`) with
#'   `method` `"raup_crick_bray"` or `"raup_crick_null"`, and attributes:
#'
#'   * `raup_crick_bray()`: `bray`, the observed Bray-Curtis
#'     dissimilarities, one per element of the distance matrix, in the same
#'     order; and `n_draws`. RC\eqn{_{\textrm{bray}}} is in -1 .. 1.
#'   * `raup_crick_null()`: `shared`, the observed numbers of shared taxa;
#'     and `n_draws`. Values are in \eqn{1/(n_{\textrm{draws}} + 1)} .. 1.
#'
#'   A pair with an empty sample is `NA`.
#'
#' @details
#'
#' **Null communities.** The regional pool is the taxa of `counts`. Each
#' taxon's occupancy is the number of samples it occurs in, and its
#' regional abundance its mean relative abundance over the samples (as
#' iCAMP's default `meta.ab`; for rarefied counts, proportional to its
#' total count). A null community for a sample with \eqn{S} taxa and
#' \eqn{N} individuals:
#'
#' 1. draws \eqn{S} distinct taxa, one at a time, each with probability
#'    proportional to its occupancy among those not yet drawn (vegan's
#'    `"r1"` null model);
#' 2. for `raup_crick_bray()`, gives each one individual and distributes
#'    the other \eqn{N - S} individuals among them at random, with
#'    probabilities proportional to their regional abundances.
#'
#' **RC\eqn{_{\textrm{bray}}}.** Each draw makes one null community per
#' sample, used for all its pairs (as iCAMP's `RC.pc()` does), and computes
#' the Bray-Curtis dissimilarity of every pair of null communities. With
#' \eqn{n_<} and \eqn{n_=} the numbers of null values below and equal to
#' the observed one, \eqn{\alpha = (n_< + n_=/2) / n_{\textrm{draws}}} and
#' RC\eqn{_{\textrm{bray}} = 2\alpha - 1} (iCAMP's `RC.pc()`).
#'
#' **Incidence-based Raup-Crick.** Each draw makes one null community per
#' sample (step 1 only), the same for all its pairs, as vegan's
#' `raupcrick()` does; with \eqn{n_\ge} the number of draws in which a pair
#' shares at least as many taxa as observed, the dissimilarity is
#' \eqn{(n_\ge + 1) / (n_{\textrm{draws}} + 1)} (vegan's default tie
#' handling, `chase = FALSE`). It differs from [raup_crick()], vegan's
#' `vegdist(method = "raup")`, which assumes every taxon is equally likely
#' and needs no draws.
#'
#' **Speed.** Drawing the taxa costs about \eqn{O(S)} per community
#' (taxa are drawn from the table's non-zero entries, or from a Fenwick
#' tree when the drawn taxa become common), and the other individuals
#' \eqn{O(N)} (an alias table) or, when there are many per taxon,
#' \eqn{O(S)} (conditional binomials). A draw costs \eqn{n} null
#' communities and one pass over the pairs. Draws run in parallel, each
#' sample's null community from its own random-number stream, so results
#' are identical for any number of `cpus`, and a pair's value doesn't
#' depend on which other `pairs` are computed.
#'
#'
#' **Differences from iCAMP, Stegen's script and vegan**
#'
#' The null model and the statistic follow iCAMP's `RC.pc()` (checked on
#' its outputs) and vegan's `raupcrick()`; ecodive draws with its own
#' random numbers (PCG), so values differ from theirs by Monte Carlo error
#' only. Given the same null communities, they agree exactly. Other
#' differences:
#'
#' * Stegen et al. (2013) describe drawing null communities afresh for each
#'   pair; iCAMP, and ecodive, draw one per sample in each draw and use it
#'   for all of that sample's pairs (iCAMP's outputs show it: the null
#'   values of two pairs that share a sample are correlated). Each pair's
#'   null distribution is the same either way; only the correlation
#'   between pairs differs, and drawing costs \eqn{n/2} times less.
#' * Stegen et al. (2013) weight the individuals by the taxa's regional
#'   abundance; ecodive, as iCAMP, uses their mean relative abundance,
#'   which is proportional to their total count when the counts are
#'   rarefied to one depth.
#' * Chase et al.'s script also offers other tie handling (vegan's
#'   `chase = TRUE`) and a rescaling to -1 .. 1 (`2 * x - 1`).
#'
#' @references
#' Chase, J. M., Kraft, N. J. B., Smith, K. G., Vellend, M., & Inouye, B.
#' D. (2011). Using null models to disentangle variation in community
#' dissimilarity from variation in alpha-diversity. *Ecosphere*, 2(2),
#' art24. \doi{10.1890/ES10-00117.1}
#'
#' Stegen, J. C., Lin, X., Fredrickson, J. K., Chen, X., Kennedy, D. W.,
#' Murray, C. J., Rockhold, M. L., & Konopka, A. (2013). Quantifying
#' community assembly processes and identifying features that impose them.
#' *ISME Journal*, 7(11), 2069-2079. \doi{10.1038/ismej.2013.93}
#'
#' Ning, D., Yuan, M., Wu, L., Zhang, Y., Guo, X., Zhou, X., Yang, Y.,
#' Arkin, A. P., Firestone, M. K., & Zhou, J. (2020). A quantitative
#' framework reveals ecological drivers of grassland microbial community
#' assembly in response to warming. *Nature Communications*, 11, 4717.
#' \doi{10.1038/s41467-020-18560-z}
#'
#' @inheritSection documentation Input Types
#'
#' @family Community assembly
#' @seealso [assembly_processes()], [beta_nti()], [raup_crick()], [bray()].
#'
#' @export
#' @examples
#'     rc <- raup_crick_bray(ex_counts, n_draws = 99)
#'     rc
#'     plot(rc)
#'
#'     raup_crick_null(ex_counts, n_draws = 99)
#'
raup_crick_bray <- function (
    counts, n_draws = 999L, margin = 1L, pairs = NULL, seed = 0L,
    cpus = n_cpus() ) {
  raup_crick_core(counts, 0L, n_draws, margin, pairs, seed, cpus)
}

#' @rdname raup_crick_bray
#' @export
raup_crick_null <- function (
    counts, n_draws = 999L, margin = 1L, pairs = NULL, seed = 0L,
    cpus = n_cpus() ) {
  raup_crick_core(counts, 1L, n_draws, margin, pairs, seed, cpus)
}



#' Community Assembly Processes (QPEN)
#'
#' Estimates which ecological process most shaped the difference between
#' each pair of samples, by Stegen et al.'s (2013, 2015) framework (iCAMP's
#' "quantitative process estimation", QPEN): **selection** where the
#' phylogenetic turnover differs from chance ([beta_nti()]), otherwise
#' **dispersal** where the turnover of individuals does
#' ([raup_crick_bray()]), and otherwise **drift** ("undominated"). The
#' proportions of pairs in each class summarize a study, or each group.
#'
#' @inheritParams beta_nti
#' @inheritParams documentation
#'
#' @param counts   A numeric matrix of counts (samples \eqn{\times} taxa),
#'        or any of the other objects listed in "Input Types"; whole
#'        numbers, for [raup_crick_bray()] (rarefy first). Can be `NULL`
#'        when `beta_nti` and `rc_bray` are both given.
#'
#' @param groups   Optional: the samples' groups (one value per sample, or
#'        the name of a column of `data`). Then only the pairs of samples
#'        in the same group are computed and classified, and proportions
#'        are given for each group. Default: `NULL` (all pairs, one group).
#'
#' @param data   A data frame with one row per sample, holding `groups`.
#'        Matched to the samples by row names when it has them. Default:
#'        `NULL`
#'
#' @param n_draws   The number of null draws for [beta_nti()] and
#'        [raup_crick_bray()]. Default: `999`
#'
#' @param nti_threshold   \eqn{|\beta\textrm{NTI}|} above this is
#'        selection. Default: `2` (Stegen et al.; iCAMP's default is 1.96).
#'
#' @param rc_threshold   \eqn{|\textrm{RC}_{\textrm{bray}}|} above this is
#'        dispersal. Default: `0.95`
#'
#' @param beta_nti,rc_bray   Optional: results of [beta_nti()] and
#'        [raup_crick_bray()] (or any `dist` or square matrix of the values)
#'        to classify, instead of computing them. Compute them once to try
#'        other thresholds.
#'
#' @return A data frame with one row per classified pair, of class
#'   `c("ecodive_assembly", "data.frame")`, with columns:
#'
#'   * `sample_1`, `sample_2`: The pair's samples.
#'   * `group`: Their group (with `groups` only).
#'   * `beta_nti`, `rc_bray`: The pair's \eqn{\beta}NTI and
#'     RC\eqn{_{\textrm{bray}}}.
#'   * `process`: A factor with levels `"homogeneous selection"`,
#'     `"heterogeneous selection"`, `"homogenizing dispersal"`,
#'     `"dispersal limitation"` and `"undominated"`.
#'
#'   Attributes: `proportions`, a data frame with one row for all the pairs
#'   (`group` `"all"`) and one per group, giving `n_pairs` and the
#'   proportion of pairs in each of the five classes; `nti_threshold`,
#'   `rc_threshold` and `n_draws` (`NA` when both were given).
#'
#' @details
#'
#' Each pair of samples is put in the first class that applies:
#'
#' | Class | When |
#' |:------|:-----|
#' | heterogeneous selection | \eqn{\beta}NTI > `nti_threshold` |
#' | homogeneous selection | \eqn{\beta}NTI < -`nti_threshold` |
#' | dispersal limitation | RC\eqn{_{\textrm{bray}}} > `rc_threshold` |
#' | homogenizing dispersal | RC\eqn{_{\textrm{bray}}} < -`rc_threshold` |
#' | undominated | otherwise |
#'
#' Inequalities are strict, as in the papers and iCAMP's `qpen()`. Pairs
#' whose \eqn{\beta}NTI is `NA` (an empty sample) are left out; a pair that
#' needs RC\eqn{_{\textrm{bray}}} when it is `NA` gets an `NA` process.
#'
#' The framework assumes phylogenetic signal in the taxa's niches (see
#' [beta_nti()]); Stegen et al. (2015) and Zhou & Ning (2017) discuss its
#' assumptions and limits, and iCAMP (Ning et al. 2020) refines it by
#' applying it within phylogenetic bins. With many samples, `groups` (or
#' fewer draws, for exploration) saves time: every pair needs
#' `n_draws` null values of both statistics.
#'
#' **Differences from iCAMP.** `qpen()`'s default `sig.bNTI` is 1.96; set
#' `nti_threshold = 1.96` to match. Its result has one row per pair with
#' both observed dissimilarities; ecodive's [beta_nti()] and
#' [raup_crick_bray()] results hold them as attributes.
#'
#' @references
#' Stegen, J. C., Lin, X., Fredrickson, J. K., Chen, X., Kennedy, D. W.,
#' Murray, C. J., Rockhold, M. L., & Konopka, A. (2013). Quantifying
#' community assembly processes and identifying features that impose them.
#' *ISME Journal*, 7(11), 2069-2079. \doi{10.1038/ismej.2013.93}
#'
#' Stegen, J. C., Lin, X., Fredrickson, J. K., & Konopka, A. E. (2015).
#' Estimating and mapping ecological processes influencing microbial
#' community assembly. *Frontiers in Microbiology*, 6, 370.
#' \doi{10.3389/fmicb.2015.00370}
#'
#' Zhou, J., & Ning, D. (2017). Stochastic community assembly: does it
#' matter in microbial ecology? *Microbiology and Molecular Biology
#' Reviews*, 81(4), e00002-17. \doi{10.1128/MMBR.00002-17}
#'
#' Ning, D., Yuan, M., Wu, L., Zhang, Y., Guo, X., Zhou, X., Yang, Y.,
#' Arkin, A. P., Firestone, M. K., & Zhou, J. (2020). A quantitative
#' framework reveals ecological drivers of grassland microbial community
#' assembly in response to warming. *Nature Communications*, 11, 4717.
#' \doi{10.1038/s41467-020-18560-z}
#'
#' @inheritSection documentation Input Types
#'
#' @family Community assembly
#' @seealso [beta_nti()], [raup_crick_bray()], [neutral_model()].
#'
#' @export
#' @examples
#'     res <- assembly_processes(ex_counts, ex_tree, n_draws = 99)
#'     res
#'     attr(res, 'proportions')
#'     plot(res)
#'
#'     # Classify again with other thresholds, without new draws.
#'     bnti <- beta_nti(ex_counts, ex_tree, n_draws = 99)
#'     rc   <- raup_crick_bray(ex_counts, n_draws = 99)
#'     assembly_processes(beta_nti = bnti, rc_bray = rc, nti_threshold = 1.96)
#'
assembly_processes <- function (
    counts = NULL, tree = NULL, taxa_dm = NULL, groups = NULL, data = NULL,
    n_draws = 999L, nti_threshold = 2, rc_threshold = 0.95,
    beta_nti = NULL, rc_bray = NULL, margin = 1L, seed = 0L,
    cpus = n_cpus() ) {
  assembly_core(
    counts, tree, taxa_dm, groups, data, n_draws, nti_threshold,
    rc_threshold, beta_nti, rc_bray, margin, seed, cpus )
}



#------------------------------------------------------------------------------
# Internals.
#------------------------------------------------------------------------------

# Distance matrices of this family that aren't METRICS: their titles, and
# the thresholds plot() marks on their diverging colour key.
ASSEMBLY_DISTS <- list(
  beta_nti        = list(title = 'Beta Nearest Taxon Index (betaNTI)', key = 'betaNTI',
                         diverging = TRUE, marks = c(-2, 2)),
  raup_crick_bray = list(title = 'Raup-Crick (Bray-Curtis)', key = 'RC (Bray)',
                         diverging = TRUE, marks = c(-0.95, 0.95), lim = 1),
  raup_crick_null = list(title = 'Raup-Crick Dissimilarity (Null Model)', key = 'Raup-Crick',
                         diverging = FALSE, marks = NULL, lim = 1) )

assembly_dist_info <- function (method) {
  if (is.character(method) && length(method) == 1 && method %in% names(ASSEMBLY_DISTS))
    ASSEMBLY_DISTS[[method]]
}

# The five classes, in order.
ASSEMBLY_PROCESSES <- c(
  'homogeneous selection', 'heterogeneous selection',
  'homogenizing dispersal', 'dispersal limitation', 'undominated' )


# A distance-matrix vector v (over the whole triangle) as an ecodive_dist.
assembly_dist <- function (v, n, samples) {
  attr(v, 'Size')   <- n
  attr(v, 'Labels') <- samples
  attr(v, 'Diag')   <- FALSE
  attr(v, 'Upper')  <- FALSE
  class(v) <- c('ecodive_dist', 'dist')
  v
}


# Checks a count, `n_draws`.
assembly_n_draws <- function (n_draws, min = 1) {
  if (!is.numeric(n_draws) || length(n_draws) != 1 || !is.finite(n_draws) ||
      n_draws < min || n_draws %% 1 != 0 || n_draws > 1e8)
    stop('`n_draws` must be a whole number from ', min, ' to 1e8.', call. = FALSE)
  as.integer(n_draws)
}


# The counts, tree or taxa_dm, and pairs, ready for C_beta_phylo().
# `env` holds counts, tree, taxa_dm, margin, pairs, seed (optional), cpus.
bphylo_inputs <- function (env = parent.frame()) {

  if (!is.null(env$tree) && !is.null(env$taxa_dm))
    stop('Give either `tree` or `taxa_dm`, not both.', call. = FALSE)
  use_dm <- !is.null(env$taxa_dm)

  validate_counts(env)
  validate_margin(env)
  validate_cpus(env)
  validate_pairs(env)
  if (exists('seed', envir = env, inherits = FALSE)) validate_seed(env)

  counts <- env$counts
  margin <- env$margin
  tree   <- if (use_dm) NULL else env$tree

  switch(
    EXPR = get_matrix_package(counts),
    'base'   = { dims <- dim(counts);                 dn <- dimnames(counts) },
    'slam'   = { dims <- c(counts$nrow, counts$ncol); dn <- counts$dimnames  },
    'Matrix' = { dims <- counts@Dim;                  dn <- counts@Dimnames  } )
  if (is.null(dn)) dn <- list(NULL, NULL)
  if (margin == 2L) { dims <- rev(dims); dn <- rev(dn) }

  if (is.logical(counts) && is.matrix(counts)) storage.mode(counts) <- 'double'
  vals <- switch(get_matrix_package(counts), base = counts, slam = counts$v, Matrix = counts@x)
  if (!is.numeric(vals)) stop('`counts` must be numeric.', call. = FALSE)

  n        <- as.integer(dims[[1]])
  D        <- as.integer(dims[[2]])
  samples  <- if (length(dn[[1]])) as.character(dn[[1]])
  features <- if (length(dn[[2]])) as.character(dn[[2]])

  epar <- echd <- elen <- NULL
  dm   <- numeric(0)
  if (use_dm) {
    dm <- phylo_taxa_dm(env$taxa_dm, features, D, FALSE)$dm
  }
  else {
    if (is.null(tree))
      stop(
        '`tree` or `taxa_dm` is required: a phylo object whose tips are the ',
        'taxa of `counts` (or a phyloseq, rbiom or TreeSummarizedExperiment ',
        'object that holds one), or the dissimilarities among the taxa.',
        call. = FALSE )
    if (!inherits(tree, 'phylo') || is.null(tree$tip.label))
      stop('`tree` is not a valid phylo object.', call. = FALSE)
    if (is.null(features))
      stop('`counts` must have taxa names, to match them to the tips of `tree`.', call. = FALSE)
    if (is.null(tree$edge.length) || anyNA(tree$edge.length))
      stop('`tree` must have branch lengths, with none missing.', call. = FALSE)
    if (!is.numeric(tree$edge.length) || any(tree$edge.length < 0))
      stop('`tree` must not have negative branch lengths.', call. = FALSE)
    if (D >= 2L) {
      tr   <- philr_tree(tree, features)
      epar <- tr$edge_par
      echd <- tr$edge_child
      elen <- tr$edge_len
    }
    else {
      if (length(setdiff(features, as.character(tree$tip.label))))
        philr_tree(tree, features) # for its error message
    }
  }

  pairs <- env$pairs
  if (!is.null(pairs)) pairs <- sort(unique(as.double(pairs)))

  list(
    counts = counts, margin = margin, n = n, D = D, samples = samples,
    features = features, epar = epar, echd = echd, elen = elen,
    dm = if (is.null(epar)) dm else NULL, pairs = pairs, cpus = env$cpus,
    seed = if (exists('seed', envir = env, inherits = FALSE)) env$seed else 0L )
}


bphylo_call <- function (inp, stat, weighted, n_draws = 0L, perms = NULL) {
  .Call(
    C_beta_phylo, inp$counts, inp$margin, inp$epar, inp$echd, inp$elen,
    inp$dm, as.integer(stat), as.logical(weighted), inp$pairs,
    as.integer(n_draws), as.double(inp$seed), as.integer(inp$cpus), perms )
}


bphylo_metric <- function (counts, tree, taxa_dm, stat, weighted, margin, pairs, clust, cpus, id) {
  validate_clust()
  inp <- bphylo_inputs()
  res <- bphylo_call(inp, stat, weighted)
  d   <- assembly_dist(res$obs, inp$n, inp$samples)
  dist_result(d, id)
}


# beta_nti(); `null_perms`, an internal hook for exact comparisons: an
# n_draws x D integer matrix, row r giving for each taxon (in the order of
# counts' columns) the 1-based position of the taxon whose tip it takes.
beta_nti_core <- function (
    counts, tree, taxa_dm, weighted, n_draws, margin, pairs, seed, cpus,
    null_perms = NULL ) {

  if (!is.logical(weighted) || length(weighted) != 1 || is.na(weighted))
    stop('`weighted` must be TRUE or FALSE.', call. = FALSE)
  n_draws <- assembly_n_draws(n_draws)
  inp     <- bphylo_inputs()

  perms <- NULL
  if (!is.null(null_perms)) {
    null_perms <- as.matrix(null_perms)
    if (ncol(null_perms) != inp$D)
      stop('`null_perms` must have one column per taxon.', call. = FALSE) # nocov
    n_draws <- nrow(null_perms)
    perms   <- as.integer(t(null_perms) - 1L)
  }

  res  <- bphylo_call(inp, 1L, weighted, n_draws, perms)
  z    <- (res$obs - res$mean) / res$sd
  same <- which(res$sd == 0 & res$n_used > 1)
  if (length(same)) {
    tol     <- 1e-12 * pmax(abs(res$obs[same]), abs(res$mean[same]))
    dev     <- res$obs[same] - res$mean[same]
    z[same] <- ifelse(abs(dev) <= tol, 0, sign(dev) * Inf)
  }

  d <- assembly_dist(z, inp$n, inp$samples)
  attr(d, 'method')    <- 'beta_nti'
  attr(d, 'beta_mntd') <- res$obs
  attr(d, 'null_mean') <- res$mean
  attr(d, 'null_sd')   <- res$sd
  attr(d, 'n_draws')   <- n_draws
  attr(d, 'weighted')  <- weighted
  set_display(d, title = ASSEMBLY_DISTS$beta_nti$title)
}


# raup_crick_bray() (mode 0) and raup_crick_null() (mode 1).
# `null_tables`, an internal hook for exact comparisons: a list of n_draws
# null tables, each a matrix of samples x taxa (columns in the order of
# counts'), used instead of drawing them.
raup_crick_core <- function (
    counts, mode, n_draws, margin, pairs, seed, cpus, null_tables = NULL ) {

  n_draws <- assembly_n_draws(n_draws)
  validate_counts()
  validate_margin()
  validate_cpus()
  validate_seed()
  validate_pairs()

  if (is.logical(counts) && is.matrix(counts)) storage.mode(counts) <- 'double'
  vals <- switch(get_matrix_package(counts), base = counts, slam = counts$v, Matrix = counts@x)
  if (!is.numeric(vals)) stop('`counts` must be numeric.', call. = FALSE)
  if (mode == 0L && any(vals %% 1 != 0, na.rm = TRUE))
    stop(
      '`counts` must be whole numbers (counts of individuals) for ',
      'raup_crick_bray(): rarefy them first, with rarefy().', call. = FALSE )
  remove('vals')

  switch(
    EXPR = get_matrix_package(counts),
    'base'   = { dims <- dim(counts);                 dn <- dimnames(counts) },
    'slam'   = { dims <- c(counts$nrow, counts$ncol); dn <- counts$dimnames  },
    'Matrix' = { dims <- counts@Dim;                  dn <- counts@Dimnames  } )
  if (is.null(dn)) dn <- list(NULL, NULL)
  if (margin == 2L) { dims <- rev(dims); dn <- rev(dn) }
  n       <- as.integer(dims[[1]])
  D       <- as.integer(dims[[2]])
  samples <- if (length(dn[[1]])) as.character(dn[[1]])
  if (!is.null(pairs)) pairs <- sort(unique(as.double(pairs)))

  sup <- NULL
  if (!is.null(null_tables)) {
    n_draws <- length(null_tables)
    sup <- do.call(rbind, lapply(null_tables, as.matrix))
    storage.mode(sup) <- 'double'
  }

  res <- .Call(
    C_raup_crick, counts, margin, as.integer(mode), pairs, n_draws,
    as.double(seed), as.integer(cpus), sup )

  if (mode == 0L) {
    alpha <- (res$lt + res$eq / 2) / n_draws
    d <- assembly_dist(2 * alpha - 1, n, samples)
    attr(d, 'method')  <- 'raup_crick_bray'
    attr(d, 'bray')    <- res$obs
    attr(d, 'n_draws') <- n_draws
    return (set_display(d, title = ASSEMBLY_DISTS$raup_crick_bray$title))
  }

  # A pair with an empty sample: NA.
  rich  <- if (n > 0) phylo_richness(counts, margin, n) else integer(0) # nocov (validate_counts() requires a sample)
  v     <- (res$eq + res$gt + 1) / (n_draws + 1)
  empty <- rich == 0
  if (any(empty) && n > 1) {
    ij <- which(lower.tri(matrix(0, n, n)), arr.ind = TRUE)
    v[empty[ij[, 1]] | empty[ij[, 2]]] <- NA_real_
  }
  d <- assembly_dist(v, n, samples)
  attr(d, 'method')  <- 'raup_crick_null'
  attr(d, 'shared')  <- as.integer(res$obs)
  attr(d, 'n_draws') <- n_draws
  set_display(d, title = ASSEMBLY_DISTS$raup_crick_null$title)
}


# A dist or square matrix of a statistic as a vector over the triangle,
# with its labels.
assembly_triangle <- function (x, what) {
  if (inherits(x, 'dist')) {
    n <- attr(x, 'Size', exact = TRUE)
    return (list(v = as.vector(unclass(x))[seq_len(n * (n - 1) / 2)], n = n,
                 labels = attr(x, 'Labels', exact = TRUE)))
  }
  if (is.matrix(x) && is.numeric(x) && nrow(x) == ncol(x)) {
    return (list(v = x[lower.tri(x)], n = nrow(x), labels = rownames(x)))
  }
  stop('`', what, '` must be a result of ', what, '(), a dist, or a square matrix.', call. = FALSE)
}


assembly_core <- function (
    counts, tree, taxa_dm, groups, data, n_draws, nti_threshold,
    rc_threshold, beta_nti, rc_bray, margin, seed, cpus ) {

  for (a in c('nti_threshold', 'rc_threshold')) {
    v <- get(a)
    if (!is.numeric(v) || length(v) != 1 || !is.finite(v) || v < 0)
      stop('`', a, '` must be a single non-negative number.', call. = FALSE)
  }
  given <- !is.null(beta_nti) && !is.null(rc_bray)
  if (!given) n_draws <- assembly_n_draws(n_draws)

  # The samples: from `counts`, or else from the given results.
  if (!is.null(counts)) {
    validate_counts()
    validate_margin()
    switch(
      EXPR = get_matrix_package(counts),
      'base'   = { dims <- dim(counts);                 dn <- dimnames(counts) },
      'slam'   = { dims <- c(counts$nrow, counts$ncol); dn <- counts$dimnames  },
      'Matrix' = { dims <- counts@Dim;                  dn <- counts@Dimnames  } )
    if (is.null(dn)) dn <- list(NULL, NULL)
    if (margin == 2L) { dims <- rev(dims); dn <- rev(dn) }
    n      <- as.integer(dims[[1]])
    labels <- if (length(dn[[1]])) as.character(dn[[1]])
  }
  else if (given) {
    t1     <- assembly_triangle(beta_nti, 'beta_nti')
    n      <- t1$n
    labels <- if (length(t1$labels)) as.character(t1$labels)
  }
  else {
    stop('`counts` is required, unless `beta_nti` and `rc_bray` are both given.', call. = FALSE)
  }
  if (n < 2) stop('`counts` must have at least two samples.', call. = FALSE)

  # Within-group pairs.
  g     <- NULL
  pairs <- NULL
  ij    <- which(lower.tri(matrix(0, n, n)), arr.ind = TRUE)  # (row j, col i), i < j
  if (!is.null(groups)) {
    g     <- test_group_values(groups, data, n, labels, ref = '`counts`')$groups
    gi    <- as.character(g)
    pairs <- which(gi[ij[, 2]] == gi[ij[, 1]])
    if (length(pairs) == 0)
      stop('No group has two or more samples.', call. = FALSE)
  }

  # The statistics.
  if (is.null(beta_nti)) {
    beta_nti <- beta_nti_core(counts, tree, taxa_dm, TRUE, n_draws, margin, pairs, seed, cpus)
  }
  if (is.null(rc_bray)) {
    rc_bray <- raup_crick_core(counts, 0L, n_draws, margin, pairs, seed, cpus)
  }
  t1 <- assembly_triangle(beta_nti, 'beta_nti')
  t2 <- assembly_triangle(rc_bray, 'rc_bray')
  if (t1$n != n || t2$n != n)
    stop('`beta_nti` and `rc_bray` must be over the same samples as `counts`.', call. = FALSE)
  if (!is.null(labels) && length(t1$labels) && !identical(as.character(t1$labels), labels))
    stop('`beta_nti` is not over the same samples as `counts`.', call. = FALSE)
  if (!is.null(labels) && length(t2$labels) && !identical(as.character(t2$labels), labels))
    stop('`rc_bray` is not over the same samples as `counts`.', call. = FALSE)

  keep <- if (is.null(pairs)) seq_len(nrow(ij)) else pairs
  keep <- keep[!is.na(t1$v[keep])]

  b  <- t1$v[keep]
  rc <- t2$v[keep]
  k  <- rep(NA_integer_, length(keep))
  k[b > nti_threshold]  <- 2L
  k[b < -nti_threshold] <- 1L
  rest <- is.na(k)
  k[rest & rc > rc_threshold]  <- 4L
  k[rest & rc < -rc_threshold] <- 3L
  k[rest & !is.na(rc) & abs(rc) <= rc_threshold] <- 5L
  process <- factor(ASSEMBLY_PROCESSES[k], levels = ASSEMBLY_PROCESSES)

  lab <- if (is.null(labels)) as.character(seq_len(n)) else labels
  df  <- data.frame(
    sample_1 = lab[ij[keep, 2]],
    sample_2 = lab[ij[keep, 1]],
    stringsAsFactors = FALSE )
  if (!is.null(g)) df$group <- g[ij[keep, 2]]
  df$beta_nti <- b
  df$rc_bray  <- rc
  df$process  <- process
  rownames(df) <- NULL

  # Proportions, overall and per group.
  prop_row <- function (p, name) {
    p  <- p[!is.na(p)]
    tb <- as.vector(table(p)) / max(length(p), 1)
    if (length(p) == 0) tb[] <- NA_real_
    out <- data.frame(group = name, n_pairs = length(p), stringsAsFactors = FALSE)
    for (i in seq_along(ASSEMBLY_PROCESSES))
      out[[gsub(' ', '_', ASSEMBLY_PROCESSES[[i]])]] <- tb[[i]]
    out
  }
  props <- prop_row(process, 'all')
  if (!is.null(g)) {
    gk  <- df$group
    lev <- if (is.factor(gk)) levels(droplevels(gk)) else sort(unique(as.character(gk)))
    for (l in lev) props <- rbind(props, prop_row(process[as.character(gk) == l], l))
  }
  rownames(props) <- NULL

  nd <- if (given) NA_integer_ else n_draws
  attr(df, 'proportions')   <- props
  attr(df, 'nti_threshold') <- nti_threshold
  attr(df, 'rc_threshold')  <- rc_threshold
  attr(df, 'n_draws')       <- nd
  class(df) <- c('ecodive_assembly', 'data.frame')
  set_display(df, title = 'Community Assembly Processes')
}



#------------------------------------------------------------------------------
# plot()
#------------------------------------------------------------------------------

#' @rdname assembly_processes
#' @param x   A result of `assembly_processes()`.
#' @param type   For `plot()`: `"bar"` (the default), a stacked bar of the
#'        five proportions for each group (or all pairs); or `"scatter"`,
#'        \eqn{\beta}NTI against RC\eqn{_{\textrm{bray}}} for every pair,
#'        coloured by process, with the thresholds.
#' @param ...   For `plot()`: graphical parameters, such as `main`.
#' @export
plot.ecodive_assembly <- function (x, type = c('bar', 'scatter'), ...) {

  type <- match.arg(type)
  args <- list(...)
  cols <- ASSEMBLY_COLOURS
  main <- plot_title(x, 'Community Assembly Processes')

  if (type == 'bar') {
    props <- attr(x, 'proportions', exact = TRUE)
    if (!is.data.frame(props) || nrow(props) == 0)
      stop('`x` has no proportions to plot.', call. = FALSE)
    if (nrow(props) > 1) props <- props[-1, , drop = FALSE]  # the groups
    m <- t(as.matrix(props[, gsub(' ', '_', ASSEMBLY_PROCESSES), drop = FALSE]))
    m[is.na(m)] <- 0
    colnames(m) <- props$group
    opar <- graphics::par('mar')
    on.exit(graphics::par(mar = opar))
    mar <- opar
    mar[4] <- max(mar[4], 11)
    graphics::par(mar = mar)
    plot_do(
      graphics::barplot, c(list(m), args),
      list(col = cols, border = NA, ylim = c(0, 1), las = 1,
           ylab = 'Proportion of pairs', main = main,
           names.arg = if (ncol(m) == 1) 'All pairs' else colnames(m)) )
    graphics::legend(
      'topleft', legend = rev(ASSEMBLY_PROCESSES), fill = rev(cols), border = NA,
      bty = 'n', cex = 0.8, inset = c(1.02, 0), xpd = TRUE )
    return (invisible(x))
  }

  if (!all(c('beta_nti', 'rc_bray', 'process') %in% names(x)) || nrow(x) == 0)
    stop('`x` has no pairs to plot.', call. = FALSE)
  t1 <- attr(x, 'nti_threshold', exact = TRUE)
  t2 <- attr(x, 'rc_threshold', exact = TRUE)
  k  <- as.integer(x$process)
  plot_do(
    graphics::plot, c(list(x$rc_bray, x$beta_nti), args),
    list(col = ifelse(is.na(k), PLOT_MUTED, cols[k]), pch = 19, las = 1,
         xlim = c(-1, 1), xlab = expression(RC[bray]), ylab = expression(beta * NTI),
         main = main) )
  if (is.numeric(t1)) graphics::abline(h = c(-t1, t1), lty = 2, col = PLOT_MUTED)
  if (is.numeric(t2)) graphics::abline(v = c(-t2, t2), lty = 2, col = PLOT_MUTED)
  plot_legend('topleft', ASSEMBLY_PROCESSES, cols, 19)
  invisible(x)
}

# The classes' colours, in ASSEMBLY_PROCESSES's order.
ASSEMBLY_COLOURS <- c('#2166AC', '#B2182B', '#67A9CF', '#EF8A62', 'grey70')
