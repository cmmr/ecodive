# Copyright (c) 2026 ecodive authors
# Licensed under the MIT License: https://opensource.org/license/mit
#
# niche_breadth(), niche_breadth_test() and niche_breadth_community():
# Levins' niche breadth and its relatives (Levins 1968; Hurlbert 1978;
# Feinsinger et al. 1981), the generalist / specialist classification by a
# null model (as EcolUtils' spec.gen() does it), and the community mean,
# with src/niche_breadth.c and the count null models of src/null_models.c.
#
# The indices (B, its standardized form B_A, Shannon breadth), states as
# groups of samples with their values averaged, and the abundance-weighted
# community mean follow EcoNiche 1.0.3's niche_width_calc(),
# levins_calc_binned() and levins_calc_group() (Shuotao Zhou; notice
# below), restructured for ecodive, see plans/niche_breadth.md: samples are
# normalized by `norm` (EcoNiche: none in niche_width_calc(), relative
# abundances in levins_calc_binned()), features are not filtered (EcoNiche
# drops those below min_occ and min_abund), and states come from `groups`
# rather than bins of an axis. spaa, MicroNiche, EcolUtils (no licence) and
# vegan were used only through their documentation and outputs.
#
# EcoNiche's notice (its LICENSE file, with the MIT licence it refers to):
#
#   YEAR: 202
#   COPYRIGHT HOLDER: Shuotao Zhou
#
#   Permission is hereby granted, free of charge, to any person obtaining a
#   copy of this software and associated documentation files (the
#   "Software"), to deal in the Software without restriction, including
#   without limitation the rights to use, copy, modify, merge, publish,
#   distribute, sublicense, and/or sell copies of the Software, and to
#   permit persons to whom the Software is furnished to do so, subject to
#   the following conditions:
#
#   The above copyright notice and this permission notice shall be included
#   in all copies or substantial portions of the Software.
#
#   THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS
#   OR IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF
#   MERCHANTABILITY, FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT.
#   IN NO EVENT SHALL THE AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY
#   CLAIM, DAMAGES OR OTHER LIABILITY, WHETHER IN AN ACTION OF CONTRACT,
#   TORT OR OTHERWISE, ARISING FROM, OUT OF OR IN CONNECTION WITH THE
#   SOFTWARE OR THE USE OR OTHER DEALINGS IN THE SOFTWARE.



# The indices, in the order of src/niche_breadth.c's codes, with display
# names.
NICHE_INDICES <- c(
  levins     = "Levins' B",
  levins_std = "Standardized Levins' B (B_A)",
  shannon    = 'Shannon breadth (H)',
  hurlbert   = "Hurlbert's B'",
  feinsinger = "Feinsinger's PS",
  occurrence = 'Occurrence' )

# Per-sample normalizations (src/niche_breadth.c's codes).
NICHE_NORMS <- c(none = 0L, percent = 1L, chord = 2L, hellinger = 3L, binary = 4L)

# Null models (src/null_models.c's codes), and accepted spellings.
NICHE_NULL_MODELS <- c(quasiswap_count = 1L, r2dtable = 0L)
NICHE_NULL_ALIASES <- c(quasiswap = 'quasiswap_count', quasiswapcount = 'quasiswap_count')

# The memory for the n_draws x features null values, in bytes, beyond which
# features are processed in blocks (each drawing the same null tables).
NICHE_MEM_LIMIT <- 256 * 2^20



#' Niche Breadth, and Generalists and Specialists
#'
#' How evenly each feature spreads over **states** (samples, or groups of
#' samples): Levins' niche breadth and its relatives (`niche_breadth()`);
#' each feature classed as a **habitat generalist**, **specialist** or
#' neither by comparing its breadth with null tables that keep the margins
#' (`niche_breadth_test()`, as EcolUtils' `spec.gen()`); and each sample's
#' community-level breadth, the mean breadth of its features
#' (`niche_breadth_community()`).
#'
#' @inheritParams documentation
#'
#' @param counts  A table of counts or other non-negative values (samples
#'        \eqn{\times} features), or any of the objects listed under
#'        **Input Types**. `niche_breadth_test()` needs whole numbers: its
#'        null tables move individual reads. Samples with no counts are left
#'        out, with a warning.
#'
#' @param index  Which index to compute: `"levins_std"` (the default),
#'        `"levins"`, `"shannon"`, `"hurlbert"`, `"feinsinger"` or
#'        `"occurrence"`; see Details. `niche_breadth()` takes several and
#'        returns a column for each; `niche_breadth_test()` and
#'        `niche_breadth_community()` take one.
#'
#' @param groups  Optional: states are groups of samples (habitats, sites,
#'        bins of a gradient) instead of single samples, and a feature's
#'        value in a state is the **mean** of its (normalized) values over
#'        the group's samples. One value per sample, matched to the samples
#'        by name when both are named, else in the samples' order; or, with
#'        `data`, the name of one of its columns. Samples whose group is
#'        `NA` are left out. Default: `NULL`, each sample is a state.
#'
#' @param data  Optional sample metadata: a data frame with one row per
#'        sample, holding `groups` as a column. Rows are matched to the
#'        samples in `counts` by row name; without row names, they must be
#'        in the same order as the samples. Default: `NULL`.
#'
#' @param resources  Optional: how much of the resource (or habitat) each
#'        state offers, \eqn{q_j}, for `"hurlbert"` and `"feinsinger"`. One
#'        positive number per state (per group with `groups`, else per
#'        sample), matched by name when named, else in order (the groups'
#'        levels, or the samples' order); rescaled to sum to 1. Default:
#'        `NULL`, every state offers the same, \eqn{q_j = 1/K}.
#'
#' @param norm  How each sample's values are normalized before states are
#'        compared: `"percent"` (the default: relative abundances, so that
#'        a deeply sequenced sample doesn't count for more than a shallow
#'        one), `"none"` (the values as given, as spaa, MicroNiche and
#'        EcolUtils use them), `"hellinger"` (square roots of relative
#'        abundances), `"chord"` (each sample scaled to unit length) or
#'        `"binary"` (presence / absence).
#'
#' @param null_model  How null tables are made: `"quasiswap_count"` (the
#'        default; also `"quasiswap"`, as EcolUtils' `perm.method` names it)
#'        keeps every sample's depth, every feature's total and the
#'        table's number of non-zero cells; `"r2dtable"` keeps the depths
#'        and totals only. See "The null models".
#'
#' @param n_draws  The number of null tables. Default: `1000`, as
#'        EcolUtils.
#'
#' @param conf_level  The central share of each feature's null values
#'        between `lower` and `upper`: a number strictly between 0 and 1.
#'        Default: `0.95`, EcolUtils' `probs = c(0.025, 0.975)`.
#'
#' @param seed   An integer seed for the null tables. The same `seed` gives
#'        identical results, for any number of `cpus`. Default: `0`
#'
#' @param breadth  For `niche_breadth_community()`: each feature's breadth,
#'        as a `niche_breadth()` result (its `index` column is used) or a
#'        numeric vector, matched to the features of `counts` by name when
#'        both are named, else in order. Features with an `NA` breadth (or
#'        missing from a named vector) are left out. Default: `NULL`,
#'        `niche_breadth(counts, index)`.
#'
#' @param weighted  For `niche_breadth_community()`: weight each feature's
#'        breadth by its relative abundance in the sample (`TRUE`, the
#'        default, as EcoNiche's `levins_calc_group()`) or average the
#'        breadths of the features present (`FALSE`).
#'
#' @return
#' `niche_breadth()`: a data frame of class
#' `c("ecodive_niche_breadth", "data.frame")`, one row per feature, with
#' columns `feature`, `total` (the sum of its state values: its normalized
#' values, averaged within groups), `occurrence` (the number of states it
#' is present in) and one column per `index`. A feature absent from every
#' state has `NA` indices. Attributes: `method` (`"niche_breadth"`),
#' `n_states` (\eqn{K}), `norm` (the units of `total`), and `resources`
#' (the \eqn{q_j} used, named by state) when `index` includes `"hurlbert"`
#' or `"feinsinger"`.
#'
#' `niche_breadth_test()`: a data frame of class
#' `c("ecodive_niche_breadth_test", "data.frame")`, one row per feature,
#' with columns:
#' \describe{
#'   \item{`feature`, `total`, `occurrence`}{As in `niche_breadth()`.}
#'   \item{`obs`}{The feature's `index`.}
#'   \item{`null_mean`, `null_sd`}{The mean and standard deviation of its
#'     null values.}
#'   \item{`lower`, `upper`}{The \eqn{(1 - }`conf_level`\eqn{)/2} and
#'     \eqn{(1 + }`conf_level`\eqn{)/2} quantiles of its null values
#'     ([stats::quantile()]'s default type 7, as EcolUtils).}
#'   \item{`z`}{\eqn{(}`obs`\eqn{ - }`null_mean`\eqn{) / }`null_sd`
#'     (`NA` when the null values are all equal, to within rounding).}
#'   \item{`p_value`}{The two-sided permutation p-value: twice the smaller of
#'     the shares of null values at or above `obs` and at or below it,
#'     counting `obs` itself among them, at most 1. A null value within a
#'     relative \eqn{10^{-12}} of `obs` counts as equal.}
#'   \item{`class`}{A factor: `"specialist"` (`obs < lower`), `"generalist"`
#'     (`obs > upper`) or `"neutral"`; a difference must exceed a relative
#'     \eqn{10^{-12}}, so that rounding doesn't decide at the interval's
#'     ends.}
#' }
#' Attributes: `method` (`"niche_breadth_test"`), `index`, `null_model`,
#' `n_draws`, `conf_level`, `n_states`, `norm`, and `resources` as above.
#'
#' `niche_breadth_community()`: a numeric vector, one value per sample
#' (named by sample): the mean breadth of the features present in it
#' (weighted by their relative abundances with `weighted = TRUE`). `NA` for
#' a sample with no feature that has a breadth.
#'
#' @details
#' **The indices.** With \eqn{p_{j}} the share of a feature's abundance
#' found in state \eqn{j} (\eqn{j = 1, \ldots, K}):
#' * `levins`: Levins' (1968) \eqn{B = 1 / \sum_j p_j^2}, the inverse
#'   Simpson index taken across states: from 1 (in one state only) to
#'   \eqn{K} (equally abundant in every state).
#' * `levins_std`: Hurlbert's (1978) standardized
#'   \eqn{B_A = (B - 1)/(K - 1)}, from 0 to 1 (EcoNiche's `levins_Bstd`,
#'   and the "B" of most microbiome papers' figures). `NA` when \eqn{K = 1}.
#'   MicroNiche's `levins.Bn()` reports \eqn{B / K} instead.
#' * `shannon`: \eqn{H = -\sum_j p_j \log p_j} (natural log), from 0 to
#'   \eqn{\log K} (spaa's and EcoNiche's Shannon breadth).
#' * `hurlbert`: Hurlbert's (1978) \eqn{B' = 1 / \sum_j (p_j^2 / q_j)},
#'   breadth relative to how much of each state is available (`resources`
#'   \eqn{q_j}): 1 when the feature tracks the resources exactly. With
#'   equal resources, \eqn{B' = B / K}.
#' * `feinsinger`: Feinsinger et al.'s (1981) proportional similarity
#'   \eqn{PS = 1 - \frac{1}{2}\sum_j |p_j - q_j| = \sum_j \min(p_j, q_j)},
#'   from \eqn{\min_j q_j} to 1.
#' * `occurrence`: the number of states the feature is present in
#'   (EcolUtils' third option).
#'
#' **Niche breadth across samples** is habitat breadth: how widely a feature
#' is spread over the sampled environments, not which resources it uses.
#' States should be comparable: with `norm = "none"`, a sample sequenced
#' ten times deeper weighs ten times more, so the default normalizes each
#' sample to relative abundances first (`groups` then averages them).
#'
#' **Generalists and specialists.** Microbial ecologists call features with
#' a broad niche habitat generalists and those with a narrow one
#' specialists (Pandit et al. 2009; Logares et al. 2013), usually by
#' comparing each feature's observed breadth with its breadth in tables
#' randomized by a null model (EcolUtils' `spec.gen()`, Salazar 2015):
#' above the null values' upper quantile, a generalist; below the lower
#' one, a specialist. The classes depend on the null model, and on rare
#' features: a feature seen in two samples can't be called a generalist,
#' and its null values hardly vary. Filtering rare features first (as
#' EcolUtils' example does) also makes the test faster. Classes are often
#' compared further, e.g. by subsetting `counts` to each class's features
#' and running [neutral_model()] or [assembly_processes()] on each.
#'
#' **The null models.** Null table \eqn{r} is drawn from PCG stream
#' \eqn{r} of `seed`, independently of the others.
#' * `"r2dtable"`: a random table with the same sample depths and feature
#'   totals, uniform over the ways of dealing the reads to the samples
#'   (the multiple hypergeometric distribution, as R's [stats::r2dtable()],
#'   Patefield 1981): each feature's reads are dealt in turn, by conditional
#'   hypergeometric draws (NumPy's sampler) or one read at a time.
#' * `"quasiswap_count"`: such a table, whose number of non-zero cells (the
#'   fill) is then brought back to the observed one by moves on random 2
#'   \eqn{\times} 2 submatrices that keep both margins (Miklós & Podani
#'   2004's quasiswap idea for counts; vegan's `quasiswap_count`, which
#'   EcolUtils uses): a move takes the smaller of the two values on one
#'   diagonal from both of them and adds it to the other diagonal, emptying
#'   a cell; it is made if it
#'   doesn't take the fill further from the observed one (so moves that
#'   keep the fill are made too), choosing at
#'   random when both diagonals qualify. A random table spreads each
#'   feature's reads far more evenly than real (aggregated) data do, so
#'   restoring the fill matters: with `"r2dtable"` most features look like
#'   specialists. The tables keep both margins and the fill, but are not
#'   uniform over such tables (nor are vegan's). Their cost grows with the
#'   number of cells and with how far the random table's fill is from the
#'   observed one: about 0.6 s per table for 500 samples \eqn{\times}
#'   3,700 features at 10\% fill on one thread.
#'
#' With `groups`, null tables are drawn over the samples that have a group,
#' and averaged within groups as the observed table is.
#'
#' @section Differences from EcolUtils, spaa, MicroNiche and EcoNiche:
#' * `norm = "percent"` by default; spaa, MicroNiche, EcolUtils and
#'   EcoNiche's `niche_width_calc()` use the values as given (`norm =
#'   "none"`).
#' * The null tables are drawn by ecodive's own code, from PCG streams
#'   instead of R's random numbers: the same in distribution as vegan's
#'   `quasiswap_count` (whose moves were settled on its outputs, as its
#'   documentation doesn't give them all), not the same draws. vegan's
#'   moves can't raise the fill of some tables (they can't fill a last
#'   empty cell), so vegan and EcolUtils never finish on tables with no
#'   zeros, or with very few; when the fill must rise and no move has
#'   changed it in a long run, ecodive moves one read at a time instead.
#' * Features absent from every state are kept, with `NA` indices
#'   (EcolUtils expects them removed first; EcoNiche drops features below
#'   `min_occ = 3` and `min_abund = 5`).
#' * EcolUtils' `sign` is the `class` column here, with levels
#'   `"specialist"`, `"neutral"` and `"generalist"`.
#' * MicroNiche sums each group's counts; `groups` averages each group's
#'   (normalized) values, as EcoNiche's `agg_fun = "mean"` does. They agree
#'   for groups of equal size with `norm = "none"`. MicroNiche's
#'   `levins.Bn()` is `levins` divided by \eqn{K}.
#'
#' @section Same names in other packages:
#' None known. spaa's `niche.width()`, EcolUtils' `spec.gen()`,
#' MicroNiche's `levins.Bn()`, `hurlberts.Bn()` and `feinsingers.PS()`, and
#' EcoNiche's `niche_width_calc()` and `levins_calc_group()` compute the
#' same quantities.
#'
#' @inheritSection documentation Input Types
#'
#' @references
#' Levins, R. (1968). *Evolution in Changing Environments*. Princeton
#' University Press.
#'
#' Hurlbert, S. H. (1978). The measurement of niche overlap and some
#' relatives. *Ecology*, 59, 67–77. \doi{10.2307/1936632}
#'
#' Feinsinger, P., Spears, E. E., & Poole, R. W. (1981). A simple measure
#' of niche breadth. *Ecology*, 62, 27–32. \doi{10.2307/1936664}
#'
#' Pandit, S. N., Kolasa, J., & Cottenie, K. (2009). Contrasts between
#' habitat generalists and specialists: an empirical extension to the basic
#' metacommunity framework. *Ecology*, 90, 2253–2262.
#' \doi{10.1890/08-0851.1}
#'
#' Logares, R., Lindström, E. S., Langenheder, S., et al. (2013).
#' Biogeography of bacterial communities exposed to progressive long-term
#' environmental change. *The ISME Journal*, 7, 937–948.
#' \doi{10.1038/ismej.2012.168}
#'
#' Miklós, I., & Podani, J. (2004). Randomization of presence-absence
#' matrices: comments and new algorithms. *Ecology*, 85, 86–92.
#' \doi{10.1890/03-0101}
#'
#' Patefield, W. M. (1981). Algorithm AS 159: an efficient method of
#' generating random R × C tables with given row and column totals.
#' *Applied Statistics*, 30, 91–97. \doi{10.2307/2346669}
#'
#' Finn, D. R., Yu, J., Ilhan, Z. E., et al. (2020). MicroNiche: an R
#' package for assessing microbial niche breadth and overlap from amplicon
#' sequencing data. *FEMS Microbiology Ecology*, 96, fiaa131.
#' \doi{10.1093/femsec/fiaa131}
#'
#' Salazar, G. (2015). EcolUtils: utilities for community ecology
#' analysis. R package, <https://github.com/GuillemSalazar/EcolUtils>.
#'
#' @seealso [plot.ecodive_niche_breadth()], [neutral_model()],
#'   [assembly_processes()]
#'
#' @export
#' @examples
#'     # 30 samples along a gradient: 20 features occur everywhere, 20 in
#'     # a few neighbouring samples each.
#'     set.seed(1)
#'     counts <- cbind(
#'       matrix(rpois(30 * 20, 20), 30, 20),
#'       sapply(1:20, function (j) rpois(30, 100 * (abs(1:30 - 1.5 * j) < 3))) )
#'     dimnames(counts) <- list(paste0('S', 1:30), paste0('F', 1:40))
#'
#'     niche_breadth(counts, index = c('levins', 'levins_std', 'shannon'))
#'
#'     # States as groups of samples
#'     niche_breadth(counts, groups = rep(1:5, each = 6))
#'
#'     res <- niche_breadth_test(counts, n_draws = 99)
#'     res
#'     plot(res)
#'
#'     # Each sample's community breadth
#'     niche_breadth_community(counts)
#'
niche_breadth <- function (
    counts, index = 'levins_std', groups = NULL, data = NULL, resources = NULL,
    norm = 'percent', margin = 1L, cpus = n_cpus() ) {

  index <- niche_match(index, names(NICHE_INDICES), '`index`', several = TRUE)
  info  <- niche_input(whole = FALSE)
  st    <- .Call(
    C_niche_breadth, info$counts, info$margin, info$norm, info$state,
    info$K, info$q, info$cpus )

  res <- data.frame(
    feature    = info$features,
    total      = st$total,
    occurrence = as.integer(st$occurrence),
    stringsAsFactors = FALSE )
  for (ix in setdiff(index, 'occurrence')) res[[ix]] <- st[[ix]]

  niche_attrs(res, 'niche_breadth', info, index, 'ecodive_niche_breadth')
}



#' @rdname niche_breadth
#' @export
niche_breadth_test <- function (
    counts, index = 'levins_std', groups = NULL, data = NULL, resources = NULL,
    norm = 'percent', null_model = 'quasiswap_count', n_draws = 1000L,
    conf_level = 0.95, margin = 1L, seed = 0L, cpus = n_cpus() ) {

  niche_test_core(
    counts, index, groups, data, resources, norm, null_model, n_draws,
    conf_level, margin, seed, cpus )
}


# niche_breadth_test(), with internal hooks:
#   null_tables  A list of null tables (samples x features, the dimensions
#                of `counts` after `margin`, every sample), used instead of
#                drawing; n_draws is then their number.
#   mem_limit    Bytes for the null values before features go in blocks.
#   keep         Also return the null values (n_draws x features), as
#                attribute `null`.
niche_test_core <- function (
    counts, index = 'levins_std', groups = NULL, data = NULL, resources = NULL,
    norm = 'percent', null_model = 'quasiswap_count', n_draws = 1000L,
    conf_level = 0.95, margin = 1L, seed = 0L, cpus = n_cpus(),
    null_tables = NULL, mem_limit = NICHE_MEM_LIMIT, keep = FALSE ) {

  index <- niche_match(index, names(NICHE_INDICES), '`index`')
  null_model <- niche_match(
    null_model, names(NICHE_NULL_MODELS), '`null_model`', aliases = NICHE_NULL_ALIASES )

  if (!is.numeric(conf_level) || length(conf_level) != 1L || is.na(conf_level) ||
      !(conf_level > 0 && conf_level < 1))
    stop('`conf_level` must be a single number strictly between 0 and 1.', call. = FALSE)
  conf_level <- as.double(conf_level)

  if (!is.null(null_tables)) n_draws <- length(null_tables)
  if (!is.numeric(n_draws) || length(n_draws) != 1L || is.na(n_draws) ||
      n_draws < 1 || n_draws > .Machine$integer.max || n_draws %% 1 != 0)
    stop('`n_draws` must be a whole number of at least 1.', call. = FALSE)
  n_draws <- as.integer(n_draws)
  validate_seed()

  info <- niche_input(whole = TRUE)
  if (as.double(info$n_used) * length(info$features) > .Machine$integer.max)  # nocov start
    stop('`counts` has too many cells (samples x features) for the null tables.', call. = FALSE)  # nocov end

  if (!is.null(null_tables)) {
    dims <- c(info$n_all, length(info$features))
    null_tables <- lapply(null_tables, function (m) {
      m <- as.matrix(m)
      if (!identical(as.integer(dim(m)), as.integer(dims)) || !is.numeric(m))
        stop('Each null table must be a numeric ', dims[[1]], ' x ', dims[[2]], ' matrix.', call. = FALSE)
      storage.mode(m) <- 'double'
      m
    })
  }

  probs <- c((1 - conf_level) / 2, (1 + conf_level) / 2)
  st <- .Call(
    C_niche_breadth_test, info$counts, info$margin, info$norm, info$state,
    info$K, info$q, match(index, names(NICHE_INDICES)) - 1L,
    NICHE_NULL_MODELS[[null_model]], n_draws, seed, null_tables, probs,
    as.double(mem_limit), isTRUE(keep), info$cpus )

  if (st$n_failed > 0)  # nocov start: no such table is known
    warning(
      'The fill of ', st$n_failed, ' of ', n_draws, ' null tables could not ',
      'be restored to the observed one (no 2 x 2 move changed it in ',
      'a long run); they are used as they are.', call. = FALSE )  # nocov end

  obs <- st$obs
  mu  <- st$null_mean
  sdv <- st$null_sd
  z   <- ifelse(!is.na(sdv) & sdv > 1e-12 * abs(mu), (obs - mu) / sdv, NA_real_)
  p   <- pmin(1, 2 * (pmin(st$n_ge, st$n_le) + 1) / (st$n_used + 1))

  tol <- function (b) 1e-12 * pmax(abs(obs), abs(b))
  cls <- ifelse(
    is.na(obs) | is.na(st$lower), NA_character_,
    ifelse(
      st$lower - obs > tol(st$lower), 'specialist',
      ifelse(obs - st$upper > tol(st$upper), 'generalist', 'neutral') ) )

  nb <- .Call(
    C_niche_breadth, info$counts, info$margin, info$norm, info$state,
    info$K, info$q, info$cpus )

  res <- data.frame(
    feature    = info$features,
    total      = nb$total,
    occurrence = as.integer(nb$occurrence),
    obs        = obs,
    null_mean  = mu,
    null_sd    = sdv,
    lower      = st$lower,
    upper      = st$upper,
    z          = z,
    p_value    = p,
    class      = factor(cls, levels = c('specialist', 'neutral', 'generalist')),
    stringsAsFactors = FALSE )

  res <- niche_attrs(res, 'niche_breadth_test', info, index, 'ecodive_niche_breadth_test')
  attr(res, 'index')      <- index
  attr(res, 'null_model') <- null_model
  attr(res, 'n_draws')    <- n_draws
  attr(res, 'conf_level') <- conf_level
  if (isTRUE(keep)) {
    nul <- st$null
    colnames(nul) <- info$features
    attr(res, 'null') <- nul
  }
  res
}



#' @rdname niche_breadth
#' @export
niche_breadth_community <- function (
    counts, breadth = NULL, weighted = TRUE, index = 'levins_std',
    margin = 1L, cpus = n_cpus() ) {

  index <- niche_match(index, names(NICHE_INDICES), '`index`')
  if (!is.logical(weighted) || length(weighted) != 1L || is.na(weighted))
    stop('`weighted` must be TRUE or FALSE.', call. = FALSE)

  validate_counts()
  validate_margin()
  validate_cpus()
  counts <- niche_values(counts, '`counts`', whole = FALSE)
  smp <- count_samples(counts, margin)
  fts <- count_samples(counts, 3L - margin)

  if (is.null(breadth))
    breadth <- niche_breadth(counts, index = index, margin = margin, cpus = cpus)

  if (inherits(breadth, 'ecodive_niche_breadth')) {
    if (!index %in% names(breadth))
      stop(
        '`breadth` has no column ', name_list(index), ': compute it with ',
        "niche_breadth(index = '", index, "'), or set `index` to one of its ",
        'columns.', call. = FALSE )
    b <- stats::setNames(as.double(breadth[[index]]), breadth$feature)
  }
  else if (is.numeric(breadth) && is.null(dim(breadth))) {
    b <- breadth
  }
  else {
    stop('`breadth` must be a niche_breadth() result or a numeric vector.', call. = FALSE)
  }

  if (!is.null(names(b)) && !is.null(fts$labels)) {
    b <- unname(b[match(fts$labels, names(b))])
  }
  else if (length(b) != fts$n) {
    stop(
      '`breadth` must have one value per feature of `counts` (', fts$n,
      ') or be named by feature.', call. = FALSE )
  }
  b <- as.double(b)
  b[!is.finite(b)] <- NA_real_

  res <- .Call(C_niche_breadth_community, counts, margin, b, weighted)
  names(res) <- smp$labels
  res
}



#------------------------------------------------------------------------------
# Matches `x` (lower-cased, with '.', '_' and spaces dropped) to `choices`
# (or `aliases`, a named vector of choices). `several`: more than one.
#------------------------------------------------------------------------------
niche_match <- function (x, choices, arg, several = FALSE, aliases = NULL) {

  if (!is.character(x) || length(x) == 0 || anyNA(x) || (!several && length(x) != 1L))
    stop(
      arg, ' must be ', if (several) 'one or more of ' else 'one of ',
      paste0('"', choices, '"', collapse = ', '), '.', call. = FALSE )

  key  <- function (s) gsub('[._ ]', '', tolower(s))
  keys <- c(stats::setNames(choices, key(choices)), aliases)
  out  <- unname(keys[key(x)])
  if (anyNA(out))
    stop(
      arg, ' must be ', if (several) 'one or more of ' else 'one of ',
      paste0('"', choices, '"', collapse = ', '), ', not ',
      name_list(x[is.na(out)]), '.', call. = FALSE )
  unique(out)
}


# Checks a table's values: numeric, finite, >= 0, and (whole) whole numbers.
niche_values <- function (counts, what, whole) {

  if (is.logical(counts) && is.matrix(counts)) storage.mode(counts) <- 'double'
  vals <- switch(get_matrix_package(counts), base = counts, slam = counts$v, Matrix = counts@x)
  if (!is.numeric(vals))
    stop(what, ' must be numeric.', call. = FALSE)
  if (!all(is.finite(vals)))
    stop(what, ' must not contain NA, NaN, or infinite values.', call. = FALSE)
  if (any(vals < 0))
    stop(what, ' must not contain negative values.', call. = FALSE)
  if (whole && any(vals != round(vals)))
    stop(
      what, ' must be counts (whole numbers), not proportions: the null ',
      'tables move individual reads.', call. = FALSE )
  counts
}


#------------------------------------------------------------------------------
# Checks the arguments of niche_breadth() and niche_breadth_test() (in the
# caller's environment, as validate_*() do). Returns list(counts, margin,
# cpus, norm (code), norm_name, state (per sample: 0 .. K - 1, or -1), K,
# states (their labels), q (NULL or K values), features, n_all, n_used).
#------------------------------------------------------------------------------
niche_input <- function (whole, env = parent.frame()) {

  validate_counts(env)
  validate_margin(env)
  validate_cpus(env)

  counts <- niche_values(env$counts, '`counts`', whole)
  margin <- env$margin

  norm <- env$norm
  if (!is.character(norm) || length(norm) != 1L || is.na(norm) ||
      !tolower(norm) %in% names(NICHE_NORMS))
    stop(
      '`norm` must be one of ', paste0('"', names(NICHE_NORMS), '"', collapse = ', '),
      '.', call. = FALSE )
  norm <- tolower(norm)

  smp <- count_samples(counts, margin)
  fts <- count_samples(counts, 3L - margin)
  n   <- smp$n
  features <- if (is.null(fts$labels)) as.character(seq_len(fts$n)) else fts$labels

  data <- env$data
  idx  <- NULL
  if (!is.null(data)) {
    if (!is.data.frame(data) && !is.matrix(data))
      stop('`data` must be a data.frame.', call. = FALSE)
    data <- as.data.frame(data, stringsAsFactors = FALSE)
    rn   <- if (.row_names_info(data) > 0) rownames(data) else NULL
    idx  <- match_rows(smp$labels, n, rn, nrow(data), ref = '`counts`')
  }

  # Samples with no counts are left out.
  depth <- sample_totals(counts, margin)
  keep  <- depth > 0
  if (!any(keep))
    stop('Every sample in `counts` is empty (no counts).', call. = FALSE)
  if (!all(keep))
    warning(
      'Left out ', sum(!keep), ' sample', if (sum(!keep) == 1) '' else 's',
      ' with no counts: ', name_list(if (is.null(smp$labels)) which(!keep) else smp$labels[!keep]),
      '.', call. = FALSE )

  groups <- env$groups
  if (is.null(groups)) {
    state  <- ifelse(keep, cumsum(keep) - 1L, -1L)
    labels <- if (is.null(smp$labels)) as.character(seq_len(n)) else smp$labels
    states <- labels[keep]
  }
  else {
    g <- per_sample(groups, 'groups', data, idx, smp$labels, n, ref = '`counts`')
    f <- if (is.factor(g)) g else factor(g)
    f[!keep] <- NA
    f <- droplevels(f)
    if (nlevels(f) == 0)
      stop('No sample with counts has a group: every value of `groups` is NA.', call. = FALSE)
    state  <- ifelse(is.na(f), -1L, as.integer(f) - 1L)
    states <- levels(f)
  }
  K <- length(states)

  q <- niche_resources(env$resources, states)

  list(
    counts = counts, margin = margin, cpus = env$cpus,
    norm = NICHE_NORMS[[norm]], norm_name = norm,
    state = as.integer(state), K = K, states = states, q = q,
    features = features, n_all = n, n_used = sum(state >= 0L) )
}


# `resources` as K values summing to 1, in the order of `states`; NULL for
# equal ones.
niche_resources <- function (resources, states) {

  if (is.null(resources)) return (NULL)
  K <- length(states)
  if (is.array(resources) && length(dim(resources)) == 1L)   # from tapply()
    resources <- stats::setNames(as.vector(resources), names(resources))
  if (!is.numeric(resources) || !is.null(dim(resources)) || anyNA(resources) ||
      !all(is.finite(resources)) || any(resources <= 0))
    stop('`resources` must be positive numbers, one per state.', call. = FALSE)

  if (!is.null(names(resources))) {
    i <- match(states, names(resources))
    if (anyNA(i))
      stop(
        '`resources` has no value for state', if (sum(is.na(i)) > 1) 's', ' ',
        name_list(states[is.na(i)]), '.', call. = FALSE )
    resources <- resources[i]
  }
  else if (length(resources) != K) {
    stop(
      '`resources` must have one value per state (', K, '), or be named by ',
      'state.', call. = FALSE )
  }
  as.double(resources) / sum(resources)
}


# Sets a result's attributes and class.
niche_attrs <- function (res, method, info, index, cls) {
  attr(res, 'method')   <- method
  attr(res, 'n_states') <- info$K
  attr(res, 'norm')     <- info$norm_name
  if (any(c('hurlbert', 'feinsinger') %in% index)) {
    q <- if (is.null(info$q)) rep(1 / info$K, info$K) else info$q
    attr(res, 'resources') <- stats::setNames(q, info$states)
  }
  class(res) <- c(cls, 'data.frame')
  res
}


# Null tables from `counts` (samples x features), for the tests: a list of
# n_draws integer matrices.
niche_null_tables <- function (counts, null_model = 'quasiswap_count', n_draws = 1L, seed = 0L) {
  null_model <- niche_match(
    null_model, names(NICHE_NULL_MODELS), '`null_model`', aliases = NICHE_NULL_ALIASES )
  storage.mode(counts) <- 'double'
  .Call(C_count_null_tables, counts, 1L, NICHE_NULL_MODELS[[null_model]],
        as.integer(n_draws), as.integer(seed))
}



#------------------------------------------------------------------------------
# print(): the header lines.
#------------------------------------------------------------------------------
niche_breadth_label <- function (x) {
  K <- attr(x, 'n_states', exact = TRUE)
  if (is.null(K)) return ('Niche breadth')
  sprintf('Niche breadth across %d states', K)
}

niche_breadth_test_label <- function (x) {
  ix <- attr(x, 'index', exact = TRUE)
  if (is.null(ix)) return ('Niche breadth null model test')
  tab <- table(factor(x$class, levels = c('generalist', 'neutral', 'specialist')))
  c(
    'Niche breadth null model test',
    sprintf(
      '%s; %s null model, %d draws, %s%% interval',
      NICHE_INDICES[[ix]], attr(x, 'null_model', exact = TRUE),
      attr(x, 'n_draws', exact = TRUE), format(100 * attr(x, 'conf_level', exact = TRUE)) ),
    sprintf(
      '%d generalist%s, %d neutral, %d specialist%s',
      tab[['generalist']], if (tab[['generalist']] == 1) '' else 's',
      tab[['neutral']], tab[['specialist']], if (tab[['specialist']] == 1) '' else 's' ) )
}



#' Plot Niche Breadth
#'
#' `plot()` of a [niche_breadth()] result draws each feature's breadth
#' against its mean abundance over the states (log scale). `plot()` of a
#' [niche_breadth_test()] result draws each feature's occurrence (the share
#' of states it is present in) or its breadth against its mean abundance,
#' coloured by class (generalist, neutral, specialist), as EcolUtils'
#' `spec.gen()` example does.
#'
#' @param x  A [niche_breadth()] or [niche_breadth_test()] result.
#'
#' @param index  For a [niche_breadth()] result with several indices,
#'        which one to draw. Default: `NULL`, the first.
#'
#' @param type  For a [niche_breadth_test()] result: `"occurrence"` (the
#'        default) or `"breadth"` (its `obs`) on the y axis.
#'
#' @param legend  Where the legend goes, as a [graphics::legend()] keyword
#'        (`"topleft"`, ...), or `NULL` for none.
#'
#' @param ...  Passed on to [graphics::plot()], such as `main`, `pch`,
#'        `cex` or `xlim`.
#'
#' @return `x`, invisibly.
#'
#' @seealso [niche_breadth()]
#'
#' @export
#' @examples
#'     set.seed(1)
#'     counts <- matrix(rnbinom(30 * 40, mu = 20, size = 0.3), 30, 40)
#'
#'     plot(niche_breadth(counts))
#'     plot(niche_breadth_test(counts, n_draws = 99))
#'
plot.ecodive_niche_breadth <- function (x, index = NULL, ...) {

  args <- list(...)
  K    <- attr(x, 'n_states', exact = TRUE)
  ixs  <- intersect(names(x), names(NICHE_INDICES))
  if (is.null(K) || length(ixs) == 0)
    stop(
      '`x` has lost its attributes (rows taken with `[` drop them): plot ',
      'the whole niche_breadth() result.', call. = FALSE )
  if (is.null(index)) {
    index <- setdiff(ixs, 'occurrence')[1]
    if (is.na(index)) index <- 'occurrence'
  }
  else if (!is.character(index) || length(index) != 1L || !index %in% ixs) {
    stop('`index` must be one of the columns ', name_list(ixs), '.', call. = FALSE)
  }

  ok <- !is.na(x[[index]]) & x$total > 0
  if (!any(ok)) stop('`x` has no features to plot.', call. = FALSE)
  plot_do(
    graphics::plot, c(list(x$total[ok] / K, x[[index]][ok]), args),
    list(
      main = 'Niche Breadth', log = 'x', las = 1, pch = 16,
      col = grDevices::adjustcolor('black', 0.6),
      xlab = niche_abundance_label(x), ylab = NICHE_INDICES[[index]] ))
  invisible(x)
}


#' @rdname plot.ecodive_niche_breadth
#' @export
plot.ecodive_niche_breadth_test <- function (
    x, type = c('occurrence', 'breadth'), legend = 'bottomright', ...) {

  type <- test_plot_type(type, c('occurrence', 'breadth'))
  pos  <- plot_legend_pos(legend)
  args <- list(...)
  K    <- attr(x, 'n_states', exact = TRUE)
  ix   <- attr(x, 'index', exact = TRUE)
  if (is.null(K) || is.null(ix))
    stop(
      '`x` has lost its attributes (rows taken with `[` drop them): plot ',
      'the whole niche_breadth_test() result.', call. = FALSE )

  ok <- !is.na(x$obs) & x$total > 0
  if (!any(ok)) stop('`x` has no features to plot.', call. = FALSE)
  res <- x
  x  <- x[ok, , drop = FALSE]
  y  <- if (type == 'occurrence') x$occurrence / K else x$obs
  cols <- c(specialist = plot_palette(2L)[[2]], neutral = PLOT_MUTED, generalist = plot_palette(2L)[[1]])
  cl  <- as.character(x$class)
  col <- ifelse(is.na(cl), 'grey80', cols[cl])

  sub <- sprintf(
    '%s; %s null model, %d draws', NICHE_INDICES[[ix]],
    attr(x, 'null_model', exact = TRUE), attr(x, 'n_draws', exact = TRUE) )
  plot_do(
    graphics::plot, c(list(x$total / K, y), args),
    list(
      main = 'Generalists and Specialists', sub = sub, log = 'x', las = 1,
      pch = 16, col = col, xlab = niche_abundance_label(x),
      ylab = if (type == 'occurrence') 'Occurrence (share of states)' else NICHE_INDICES[[ix]] ))

  if (!is.null(pos)) {
    tab <- table(factor(x$class, levels = names(cols)))
    graphics::legend(
      pos, legend = sprintf('%s (%d)', c('Specialist', 'Neutral', 'Generalist'), as.integer(tab)),
      col = cols, pch = 16, bg = 'white', cex = 0.8, inset = 0.01 )
  }
  invisible(res)
}


niche_abundance_label <- function (x) {
  norm <- attr(x, 'norm', exact = TRUE)
  if (identical(norm, 'percent')) 'Mean relative abundance'
  else if (identical(norm, 'none')) 'Mean abundance'
  else paste0('Mean abundance (', norm, ')')
}
