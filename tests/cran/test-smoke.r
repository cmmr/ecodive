#test_that("smoke", {

  # The CRAN suite: the only tests in the package tarball, so the only ones
  # CRAN runs (see tests/tinytest.r). Every exported function runs on small
  # inputs and returns results of the right shape, class and attributes,
  # with finite values. Nothing here compares numbers with stored results or
  # with references computed by R (whose BLAS/LAPACK and math library vary
  # between machines); those tests are in the full suite, tests/full/, which
  # runs from a source checkout and on GitHub CI.

  cpus <- 2L

  set.seed(1)
  counts <- matrix(rpois(20 * 12, 5) + 1L, 20, 12,
    dimnames = list(paste0('S', 1:20), paste0('F', 1:12)) )
  meta <- data.frame(
    row.names = rownames(counts),
    grp       = rep(c('a', 'b'), each = 10),
    x         = seq(0, 1, length.out = 20),
    stringsAsFactors = FALSE )   # R < 4.0 makes factors
  dm <- bray(counts, cpus = cpus)



  # Diversity metrics. ====

  for (m in list_metrics('alpha', 'id')) {
    a <- if (m %in% list_metrics('alpha', 'id', phylo = TRUE)) alpha_div(ecodive::ex_counts, m, tree = ecodive::ex_tree, cpus = cpus) else alpha_div(counts, m, cpus = cpus)
    expect_true(is.numeric(a) && length(a) > 0 && all(is.finite(a)), info = m)
  }

  # The alpha metrics ported from scikit-bio.
  expect_true(all(is.finite(dominance(counts, cpus = cpus))))
  expect_true(all(is.finite(gini(counts, cpus = cpus))))
  expect_true(all(is.finite(goods_coverage(counts, cpus = cpus))))
  expect_true(all(is.finite(heip(counts, cpus = cpus))))
  expect_true(all(is.finite(hill(counts, q = 1, cpus = cpus))))
  expect_true(all(is.finite(mcintosh_evenness(counts, cpus = cpus))))
  expect_true(all(is.finite(pielou(counts, cpus = cpus))))
  expect_true(all(is.finite(renyi(counts, q = Inf, cpus = cpus))))
  expect_true(all(is.finite(simpson_evenness(counts, cpus = cpus))))
  expect_true(all(is.finite(strong(counts, cpus = cpus))))
  expect_true(all(is.finite(tsallis(counts, q = 0.5, cpus = cpus))))

  for (m in list_metrics('beta', 'id')) {
    b <- if (m %in% list_metrics('beta', 'id', phylo = TRUE))
      beta_div(ecodive::ex_counts, m, tree = ecodive::ex_tree) else beta_div(counts, m, cpus = cpus)
    expect_inherits(b, 'dist', info = m)
    expect_true(all(is.finite(b)), info = m)  # morisita can be < 0
  }

  expect_identical(match_metric('bray')$id, 'bray')

  # The vegdist() metrics.
  for (f in c('kulczynski', 'mountford', 'raup_crick', 'binomial_deviance', 'chao_jaccard',
              'cao', 'alt_gower', 'chisq_distance', 'mahalanobis_distance')) {
    d <- do.call(f, list(counts, cpus = cpus))
    expect_true(inherits(d, 'ecodive_dist') && length(d) == 190L && all(is.finite(d)), info = f)
  }
  expect_true(all(is.finite(normalize(counts, 'chisq'))))

  # Partition of beta diversity.
  bp <- beta_partition(counts, 'bray', cpus = cpus)
  expect_inherits(bp, 'ecodive_beta_partition')
  expect_true(all(vapply(bp, function (d) inherits(d, 'dist') && all(is.finite(d)), TRUE)))
  bm <- beta_partition_multi(counts, 'sorensen', n_sites = 5, n_draws = 20, cpus = cpus)
  expect_inherits(bm, 'ecodive_beta_partition_multi')
  expect_true(all(is.finite(bm$value)) && identical(dim(bm$draws), c(20L, 3L)))

  r <- rarefy(counts, depth = 40, cpus = cpus)
  expect_equal(unname(rowSums(r)), rep(40, 20))
  r <- rarefy(counts, depth = 31:50, cpus = cpus)
  expect_equal(unname(rowSums(r)), 31:50)

  # Diversity over repeated rarefactions.
  z <- beta_div_rarefied(counts, 'bray', depth = 40, times = 3, cpus = cpus)
  expect_true(inherits(z, 'ecodive_dist') && attr(z, 'Size') == 20L && all(is.finite(z)))
  z <- alpha_div_rarefied(counts, 'shannon', depth = 40, times = 3, cpus = cpus)
  expect_true(is.numeric(z) && length(z) == 20L && all(is.finite(z)))
  z <- alpha_div_rarefied(counts, 'hill', q = 1, depth = 40, times = 3, cpus = cpus)
  expect_true(is.numeric(z) && length(z) == 20L && all(is.finite(z)))

  # Rarefaction curves, and rarefying to equal coverage.
  z <- rarefaction_curve(counts, c('observed', 'shannon'), n_depths = 5, times = 2, cpus = cpus)
  expect_true(inherits(z, 'ecodive_rarefaction_curve') && all(is.finite(as.matrix(z[, 3:6]))))
  r <- rarefy(counts, coverage = 0.9, cpus = cpus)
  expect_true(is.matrix(r) && ncol(r) == 12L && all(rowSums(r) <= rowSums(counts)[rownames(r)]))

  # Interpolated and extrapolated Hill numbers.
  z <- hill_extrapolation(counts, n_depths = 6, n_boot = 2, cpus = cpus)
  expect_true(inherits(z, 'ecodive_hill_extrapolation') && all(is.finite(z$size$estimate)) && nrow(z$asymptotic) == 60L)
  z <- hill_standardize(counts, n_boot = 2, cpus = cpus)
  expect_true(is.matrix(z) && identical(dim(z), c(20L, 3L)) && all(is.finite(z)) && is.matrix(attr(z, 'lower')))
  z <- hill_extrapolation(counts, incidence = TRUE, groups = 'grp', data = meta, n_depths = 6, n_boot = 2, cpus = cpus)
  expect_true(inherits(z, 'ecodive_hill_extrapolation') && nrow(z$info) == 2L && nrow(z$asymptotic) == 6L)
  z <- hill_standardize(counts, incidence = TRUE, groups = 'grp', data = meta, n_boot = 2, cpus = cpus)
  expect_true(is.matrix(z) && identical(dim(z), c(2L, 3L)))

  # Species accumulation and pool estimates.
  z <- species_accumulation(counts, 'random', permutations = 9, cpus = cpus)
  expect_true(inherits(z, 'ecodive_species_accumulation') && nrow(z) == 20L && all(is.finite(z$richness)))
  z <- species_pool(counts, groups = 'grp', data = meta, cpus = cpus)
  expect_true(inherits(z, 'ecodive_species_pool') && nrow(z) == 2L && all(is.finite(z$chao2)))
  z <- species_pool_accumulation(counts, permutations = 9, cpus = cpus)
  expect_true(inherits(z, 'ecodive_species_pool_accumulation') && nrow(z) == 6L * 18L && all(is.finite(z$mean)))

  # Absolute abundance.
  load <- seq(1, 2, length.out = 20) * 1e9
  z <- qmp_scale(counts, load, cpus = cpus)
  expect_identical(dim(z), dim(counts))
  expect_true(all(is.finite(z)) && all(z >= 0))
  z <- qmp_rarefy(counts, load, cpus = cpus)
  expect_identical(dim(z), dim(counts))
  expect_true(all(is.finite(z)) && all(z >= 0))
  expect_identical(length(attr(z, 'target')), 20L)
  expect_identical(length(attr(z, 'sampling_depth')), 20L)

  for (nm in c('percent', 'chord', 'binary', 'clr', 'rclr', 'css', 'gmpr')) {
    z <- normalize(counts, nm, cpus = cpus)
    expect_identical(dim(z), dim(counts), info = nm)
    expect_true(all(is.finite(as.matrix(z))), info = nm)
  }

  # Size factors.
  for (nm in c('css', 'tmm', 'rle', 'rle_poscounts', 'gmpr')) {
    sf <- size_factors(counts, nm, cpus = cpus)
    expect_true(is.numeric(sf) && length(sf) == 20L && all(is.finite(sf) & sf > 0), info = nm)
    expect_identical(names(sf), rownames(counts), info = nm)
  }
  d <- bray(counts, norm = 'tmm', cpus = cpus)
  expect_true(inherits(d, 'ecodive_dist') && length(d) == 190L && all(is.finite(d)))

  # Log-ratio transforms.
  z <- alr(counts, denominator = 'F1', cpus = cpus)
  expect_identical(dim(z), c(20L, 11L))
  expect_true(all(is.finite(z)) && identical(attr(z, 'method'), 'alr'))
  sbp <- t(vapply(1:11, function (j) c(rep(0, j - 1), 1, rep(-1, 12 - j)), numeric(12)))
  for (b in list(NULL, sbp)) {
    z <- ilr(counts, basis = b, cpus = cpus)
    expect_identical(dim(z), c(20L, 11L))
    expect_true(all(is.finite(z)) && identical(dim(attr(z, 'basis')), c(11L, 12L)))
  }
  z <- philr(ecodive::ex_counts, ecodive::ex_tree, pseudocount = 1,
             part_weights = 'enorm.x.gm.counts', ilr_weights = 'blw.sqrt', cpus = cpus)
  expect_identical(dim(z), c(4L, 5L))
  expect_true(all(is.finite(z)) && identical(attr(z, 'method'), 'philr'))
  z <- philr_distance(ecodive::ex_counts, ecodive::ex_tree, pseudocount = 1, cpus = cpus)
  expect_true(inherits(z, 'dist') && attr(z, 'Size') == 4L && all(is.finite(z)))

  # Log ratios.
  z <- log_ratio(counts, c('F1', 'F2'), 3:5)
  expect_true(is.numeric(z) && length(z) == 20 && all(is.finite(z)))
  expect_identical(names(z), rownames(counts))
  z <- balance(counts, c('F1', 'F2'), 3:5)
  expect_true(is.numeric(z) && length(z) == 20 && all(is.finite(z)))
  expect_identical(attr(z, 'method'), 'balance')
  expect_true(inherits(z, 'ecodive_log_ratio') && !inherits(z[1:2], 'ecodive_log_ratio'))
  z <- log_ratio_features(pca(counts, cpus = cpus), n = 2)
  expect_true(is.character(z$numerator) && length(z$numerator) == 2 && length(z$denominator) == 2)

  # Proportionality.
  for (f in c('vlr', 'rho_p', 'phi_s')) {
    z <- get(f)(counts, cpus = cpus)
    expect_true(inherits(z, 'dist') && attr(z, 'Size') == 12L && length(z) == 66L, info = f)
    expect_true(all(is.finite(z)) && identical(attr(z, 'method'), f), info = f)
    expect_identical(attr(z, 'Labels'), colnames(counts), info = f)
  }
  z <- rho_p(counts, denominator = 'F1', cpus = cpus)
  expect_true(attr(z, 'Size') == 11L && all(is.finite(z)) && all(abs(z) <= 1))

  # Compositional diagnostics.
  z <- variation_array(counts, cpus = cpus)
  expect_true(inherits(z, 'ecodive_variation_array') && identical(dim(z), c(12L, 12L)) &&
              all(is.finite(z[upper.tri(z)])) && all(is.na(diag(z))) &&
              abs(sum(attr(z, 'clr_var')) - attr(z, 'total_var')) < 1e-10)
  z <- zero_pattern(counts - 1L)
  expect_true(inherits(z, 'ecodive_zero_pattern') && length(z) == 20L &&
              sum(attr(z, 'n_samples')) == 20L && ncol(attr(z, 'patterns')) == 12L)

  # Associations between two tables.
  z <- cross_assoc(counts[1:10, 1:5], data.frame(a = 1:10, b = (1:10)^2, c = c(5:1, 1:5)), cpus = cpus)
  expect_true(inherits(z, 'ecodive_cross_assoc') && nrow(z) == 15L && all(abs(z$association) <= 1) && all(z$p_value >= 0 & z$p_value <= 1))

  # Contaminant identification.
  dc_conc <- exp(seq(0, 3, length.out = 20))
  dc_neg  <- rep(c(FALSE, TRUE), c(16, 4))
  dc <- decontam(counts, dc_conc, dc_neg, cpus = cpus)
  expect_true(inherits(dc, 'ecodive_decontam') && nrow(dc) == 12L && is.logical(dc$contaminant))
  expect_true(all(dc$p >= 0 & dc$p <= 1) && identical(attr(dc, 'test'), 'combined'))
  z <- decontam_not(counts, dc_neg, cpus = cpus)
  expect_true(inherits(z, 'ecodive_decontam_not') && nrow(z) == 12L && is.logical(z$not_contaminant))

  # Sloan's neutral community model: a sparse table of equal depths (the
  # last feature tops each sample up), with no random numbers.
  nc <- outer(1:20, 1:30, function (i, j) (i * 7L + j * 13L) %% 11L + j %/% 3L)
  nc[outer(1:20, 1:30, function (i, j) (i * 7L + j * 13L) %% 11L) < (30:1) %/% 3L] <- 0L
  nc[, 30] <- nc[, 30] + (max(rowSums(nc)) - rowSums(nc)) + 5L
  dimnames(nc) <- list(rownames(counts), paste0('F', 1:30))
  nmod <- neutral_model(nc, 'grp', meta, cpus = cpus)
  expect_true(inherits(nmod, 'ecodive_neutral_model') && nrow(nmod) == 60L && is.factor(nmod$partition))
  expect_true(all(is.finite(attr(nmod, 'm'))) && all(attr(nmod, 'm') > 0) && identical(names(attr(nmod, 'm')), c('a', 'b')))

  # Niche breadth, generalists and specialists, community breadth.
  nbr <- niche_breadth(counts, index = c('levins', 'levins_std', 'shannon'), cpus = cpus)
  expect_true(inherits(nbr, 'ecodive_niche_breadth') && nrow(nbr) == 12L && all(is.finite(nbr$levins_std)))
  nbt <- niche_breadth_test(counts, groups = 'grp', data = meta, n_draws = 9L, cpus = cpus)
  expect_true(inherits(nbt, 'ecodive_niche_breadth_test') && nrow(nbt) == 12L && is.factor(nbt$class))
  nbc <- niche_breadth_community(counts, cpus = cpus)
  expect_true(is.numeric(nbc) && length(nbc) == 20L && all(is.finite(nbc)))

  # Nestedness.
  nod <- nodf(counts)
  expect_true(inherits(nod, 'ecodive_nodf') && length(nod) == 3L && all(is.finite(nod)))
  wnod <- weighted_nodf(counts)
  expect_true(inherits(wnod, 'ecodive_nodf') && length(wnod) == 3L && all(is.finite(wnod)))
  ndt <- nodf_test(ecodive::ex_counts, n_draws = 9L, cpus = cpus)
  expect_true(inherits(ndt, 'ecodive_nodf_test') && ndt$n_perm == 9L && ndt$p_value > 0 && ndt$p_value <= 1)

  # The core microbiome.
  cf <- core_features(counts, 'grp', meta, cpus = cpus)
  expect_true(inherits(cf, 'ecodive_core_features') && nrow(cf) == 24L && is.logical(cf$core))
  cf1 <- core_features(ecodive::ex_counts, cpus = cpus)
  expect_true(inherits(cf1, 'ecodive_core_features') && nrow(cf1) == 6L && is.matrix(attr(cf1, 'core_sizes')))
  ca <- core_abundance(counts, detection = 0.05, cpus = cpus)
  expect_true(is.numeric(ca) && length(ca) == 20L && all(ca >= 0 & ca <= 1 + 1e-12))

  # Shared features of groups.
  sf <- shared_features(ecodive::ex_counts, c('oral', 'oral', 'skin', 'gut'), cpus = cpus)
  expect_true(inherits(sf, 'ecodive_shared_features') && nrow(sf) == 3L && sum(sf$n_features) == 6L)
  sf5 <- shared_features(counts, rep(c('a', 'b', 'c', 'd', 'e'), 4), cpus = cpus)
  expect_true(inherits(sf5, 'ecodive_shared_features') && is.matrix(attr(sf5, 'patterns')))

  # Phylogenetic structure: MPD, MNTD, NRI, NTI.
  for (f in list(mpd, mntd, weighted_mpd, weighted_mntd)) {
    v <- f(ecodive::ex_counts, ecodive::ex_tree, cpus = cpus)
    expect_true(is.numeric(v) && length(v) == 4L && all(is.finite(v)) && all(v > 0))
  }
  expect_true(is.numeric(v <- hill_phylo(ecodive::ex_counts, ecodive::ex_tree, q = 1, cpus = cpus)) && length(v) == 4L && all(is.finite(v)))
  expect_true(is.numeric(v <- shannon_phylo(ecodive::ex_counts, ecodive::ex_tree, cpus = cpus)) && length(v) == 4L && all(is.finite(v)))
  expect_true(is.numeric(v <- bwpd(ecodive::ex_counts, ecodive::ex_tree, cpus = cpus)) && length(v) == 4L && all(is.finite(v)))
  nri <- mpd_ses(ecodive::ex_counts, ecodive::ex_tree, n_draws = 9L, cpus = cpus)
  expect_true(inherits(nri, 'ecodive_mpd_ses') && nrow(nri) == 4L && all(is.finite(nri$obs)) && all(nri$p_value > 0 & nri$p_value <= 1))
  nti <- mntd_ses(ecodive::ex_counts, ecodive::ex_tree, weighted = TRUE, null_model = 'independent_swap', n_draws = 9L, n_swaps = 50L, cpus = cpus)
  expect_true(inherits(nti, 'ecodive_mntd_ses') && nrow(nti) == 4L && all(is.finite(nti$obs)) && identical(attr(nti, 'n_swaps'), 50L))
  nre <- mpd_ses(ecodive::ex_counts, ecodive::ex_tree, null_model = 'exact')
  expect_true(all(is.finite(nre$null_mean)) && all(nre$null_sd >= 0) && all(is.na(nre$p_value)))

  # Community assembly: beta MPD / MNTD, beta NTI, Raup-Crick, QPEN.
  for (f in list(beta_mpd, beta_mntd, weighted_beta_mpd, weighted_beta_mntd)) {
    v <- f(ecodive::ex_counts, ecodive::ex_tree, cpus = cpus)
    expect_true(inherits(v, 'ecodive_dist') && length(v) == 6L && all(is.finite(v)) && all(v >= 0))
  }
  bnt <- beta_nti(ecodive::ex_counts, ecodive::ex_tree, n_draws = 9L, cpus = cpus)
  expect_true(inherits(bnt, 'ecodive_dist') && length(bnt) == 6L && all(is.finite(attr(bnt, 'null_mean'))))
  rcb <- raup_crick_bray(ecodive::ex_counts, n_draws = 9L, cpus = cpus)
  expect_true(inherits(rcb, 'ecodive_dist') && all(rcb >= -1 & rcb <= 1))
  rcn <- raup_crick_null(ecodive::ex_counts, n_draws = 9L, cpus = cpus)
  expect_true(inherits(rcn, 'ecodive_dist') && all(rcn > 0 & rcn <= 1))
  asm <- assembly_processes(ecodive::ex_counts, ecodive::ex_tree, n_draws = 9L, cpus = cpus)
  expect_true(inherits(asm, 'ecodive_assembly') && nrow(asm) == 6L && is.factor(asm$process))

  # Longitudinal: 5 subjects at 4 states.
  lm_meta <- data.frame(
    row.names = rownames(counts), subj = rep(sprintf('m%d', 1:5), each = 4),
    day = rep(c(0, 3, 7, 14), 5), grp = rep(c('a', 'b'), each = 10) )
  shan <- shannon(counts)
  fdi <- first_differences(shan, 'subj', 'day', lm_meta)
  expect_true(inherits(fdi, 'ecodive_first_differences') && nrow(fdi) == 15L && all(is.finite(fdi$difference)))
  fdt <- first_distances(dm, 'subj', 'day', lm_meta, baseline = 0)
  expect_true(inherits(fdt, 'ecodive_first_distances') && nrow(fdt) == 15L && all(fdt$distance >= 0))
  vol <- volatility(shan, 'subj', 'day', 'grp', lm_meta, n_resamples = 50L)
  expect_true(inherits(vol, 'ecodive_volatility') && nrow(vol$means) == 8L && all(is.finite(vol$global)))
  fvo <- feature_volatility(counts, 'subj', 'day', 'grp', lm_meta, n_trees = 10L, n_resamples = 50L, cpus = cpus)
  expect_true(inherits(fvo, 'ecodive_feature_volatility') && nrow(fvo$predictions) == 4L &&
              all(is.finite(fvo$features$importance)) && nrow(fvo$means) == 8L * nrow(fvo$features))
  nm <- nmit(counts, 'subj', lm_meta, cpus = cpus)
  expect_true(inherits(nm, 'ecodive_dist') && attr(nm, 'Size') == 5L && all(is.finite(nm)) && all(nm >= 0))

  # Batch correction: MMUPHin, ComBat, ComBat-seq, ConQuR, the wrapper.
  bm <- batch_mmuphin(counts, 'grp', ~ x, meta, cpus = cpus)
  expect_true(inherits(bm, 'ecodive_batch') && identical(dim(bm), dim(counts)) && all(is.finite(bm)))
  expect_true(identical(dimnames(bm), dimnames(counts)) && all(bm == round(bm)) && nrow(attr(bm, 'batch_effects')) == 24L)
  bc <- batch_combat(counts, 'grp', ~ x, meta, norm = 'clr', cpus = cpus)
  expect_true(inherits(bc, 'ecodive_batch') && identical(dim(bc), dim(counts)) && all(is.finite(bc)))
  z <- batch_combat(counts, 'grp', data = meta, norm = 'log', parametric = FALSE, cpus = cpus)
  expect_true(inherits(z, 'ecodive_batch') && all(is.finite(z)) && is.logical(attr(z, 'adjusted')))
  bs <- batch_combat_seq(counts, 'grp', ~ x, meta, cpus = cpus)
  expect_true(inherits(bs, 'ecodive_batch') && identical(dim(bs), dim(counts)) && all(bs == round(bs)))
  z <- batch_combat_seq(counts, 'grp', data = meta, shrink = TRUE, n_shrink_features = 5L, cpus = cpus)
  expect_true(inherits(z, 'ecodive_batch') && nrow(attr(z, 'batch_effects')) == 24L)
  bq <- batch_conqur(counts, 'grp', ~ x, meta, taus = seq(0.1, 0.9, by = 0.1), cpus = cpus)
  expect_true(inherits(bq, 'ecodive_batch') && identical(dim(bq), dim(counts)) && all(bq == round(bq)))
  z <- batch_conqur(counts, 'grp', data = meta, quantile_type = 'composite', logistic_lasso = TRUE, taus = c(0.25, 0.5, 0.75), cpus = cpus)
  expect_true(inherits(z, 'ecodive_batch') && all(z >= 0) && is.logical(attr(z, 'adjusted')))
  z <- batch_conqur_tune(counts, 'grp', data = meta, prevalence = c(0, 1), quantile_type = 'standard', taus = c(0.25, 0.5, 0.75), cpus = cpus)
  expect_true(inherits(z, 'ecodive_batch') && is.data.frame(attr(z, 'strategies')))
  expect_identical(batch_correct(counts, 'combat_seq', 'grp', ~ x, meta, cpus = cpus), bs)
  expect_true(all(c('mmuphin', 'combat', 'combat_seq', 'conqur') %in% list_batch_corrections('id')))
  expect_identical(match_batch_correction('ConQuR')$id, 'conqur')

  # Associations: SparCC.
  z <- sparcc(counts[, 1:10], n_draws = 5L, permutations = 9L, cpus = cpus)
  expect_true(inherits(z, 'ecodive_dist') && attr(z, 'Size') == 10L && length(z) == 45L)
  expect_true(all(is.finite(z)) && identical(attr(z, 'method'), 'sparcc'))
  expect_identical(attr(z, 'Labels'), colnames(counts)[1:10])
  expect_identical(names(attr(z, 'variances')), colnames(counts)[1:10])
  expect_true(length(attr(z, 'p_value')) == 45L && all(attr(z, 'p_value') > 0 & attr(z, 'p_value') <= 1))
  a <- assoc_pairs(z, threshold = 0, alpha = 1)
  expect_true(inherits(a, 'ecodive_assoc_pairs') && nrow(a) == 45L)
  expect_identical(names(a), c('from', 'to', 'association', 'p_value', 'p_adjusted'))
  expect_true(all(a$from %in% colnames(counts)) && all(is.finite(a$association)))

  # Associations: SPIEC-EASI.
  for (fn in list(spiec_easi_mb, spiec_easi_glasso)) {
    se <- fn(counts, n_lambdas = 6L, n_subsamples = 4L, cpus = cpus)
    expect_true(inherits(se, 'ecodive_dist') && attr(se, 'Size') == 12L && all(is.finite(se)))
    expect_true(all(abs(se) <= 1) && attr(se, 'lambda_selected') %in% attr(se, 'lambda'))
    expect_identical(attr(se, 'Labels'), colnames(counts))
    expect_true(length(attr(se, 'stability')) == 66L && all(attr(se, 'stability') >= 0 & attr(se, 'stability') <= 1))
    expect_identical(nrow(assoc_pairs(se)), sum(se != 0))
    expect_identical(nrow(assoc_network(se, cpus = cpus)$edges), sum(se != 0))
  }

  # Associations: SECOM (12 features give a warning: the biases need more).
  for (id in c('secom_pearson', 'secom_spearman', 'secom_distance')) {
    sc <- suppressWarnings(
      if (id == 'secom_distance') secom_distance(counts, permutations = 9L, cpus = cpus)
      else feature_assoc(counts, id, n_splits = 2L, cpus = cpus) )
    expect_true(inherits(sc, 'ecodive_dist') && attr(sc, 'Size') == 12L && length(sc) == 66L, info = id)
    expect_true(all(is.finite(sc)) && all(abs(sc) <= 1) && identical(attr(sc, 'method'), id), info = id)
    expect_identical(attr(sc, 'Labels'), colnames(counts), info = id)
    expect_true(length(attr(sc, 'p_value')) == 66L && all(attr(sc, 'p_value') >= 0 & attr(sc, 'p_value') <= 1), info = id)
    expect_true(identical(attr(sc, 'n_pairs'), rep(20L, 66L)) && identical(names(attr(sc, 'bias')), rownames(counts)), info = id)
    expect_true(id == 'secom_distance' || (is.finite(attr(sc, 'threshold')) && length(attr(sc, 'cv_error')) == 100L), info = id)
  }

  # Associations by name, and networks.
  expect_identical(feature_assoc(counts, 'rho_p', cpus = cpus), rho_p(counts, cpus = cpus))
  expect_identical(list_feature_assocs('id'), c('vlr', 'rho_p', 'phi_s', 'sparcc', 'spiec_easi_mb', 'spiec_easi_glasso', 'secom_pearson', 'secom_spearman', 'secom_distance'))
  expect_identical(match_feature_assoc('FastSpar')$id, 'sparcc')
  an <- assoc_network(z, threshold = 0.2, cpus = cpus)
  expect_true(inherits(an, 'ecodive_network') && nrow(an$nodes) == 10L)
  expect_identical(an$nodes$feature, colnames(counts)[1:10])
  expect_true(all(is.finite(an$global[c('n_nodes', 'n_edges', 'density', 'modularity')])))
  expect_true(all(is.finite(as.matrix(an$nodes[2:5]))) && is.logical(an$nodes$hub))
  expect_true(is.factor(an$nodes$role) && is.numeric(an$nodes$within_module) && is.numeric(an$nodes$participation))
  expect_true(is.finite(an$global[['natural_connectivity']]))
  av <- assoc_network_vulnerability(an, cpus = cpus)
  expect_true(inherits(av, 'ecodive_network_vulnerability') && nrow(av) == 10L)
  expect_identical(names(av), c('feature', 'vulnerability'))
  ar <- assoc_network_robustness(an, counts, fractions = c(0.2, 0.5), n_draws = 5L, cpus = cpus)
  expect_true(inherits(ar, 'ecodive_network_robustness') && nrow(ar) == 2L)
  expect_true(all(ar$surviving >= 0 & ar$surviving <= 1) && is.finite(attr(ar, 'robustness')))
  ah <- assoc_cohesion(counts, n_draws = 5L, cpus = cpus)
  expect_true(inherits(ah, 'ecodive_cohesion') && nrow(ah) == 20L)
  expect_identical(names(ah), c('sample', 'positive', 'negative'))
  expect_true(all(ah$positive >= 0) && all(ah$negative <= 0))
  z2 <- sparcc(counts[, 1:10], n_draws = 5L, seed = 1L, cpus = cpus)
  ac <- assoc_network_compare(an, assoc_network(z2, threshold = 0.2), permutations = 9L, cpus = cpus)
  expect_true(inherits(ac, 'ecodive_network_compare') && nrow(ac$jaccard) == 5L)
  expect_true(nrow(ac$nodes) == 40L && all(ac$jaccard$p_less >= 0 & ac$jaccard$p_less <= 1))
  ad <- assoc_network_diff(z, z2)
  expect_true(inherits(ad, 'ecodive_network_diff') && nrow(ad) == 45L)
  expect_true(is.logical(ad$reject) && all(ad$p_value[!is.na(ad$p_value)] <= 1))

  # Differential abundance.
  z <- ancom(counts, 'grp', meta, cpus = cpus)
  expect_true(inherits(z, 'ecodive_ancom') && nrow(z) == 12L)
  expect_identical(z$feature, colnames(counts))
  expect_true(is.integer(z$W) && all(z$W >= 0L & z$W <= 11L) && is.logical(z$reject))
  z <- ancom(counts, meta$grp, sig_test = 'kruskal', p_adjust = 'BH', cpus = cpus)
  expect_true(nrow(z) == 12L && !anyNA(z$reject))
  z <- dirmult_ttest(counts, 'grp', meta, n_draws = 8L, cpus = cpus)
  expect_true(inherits(z, 'ecodive_dirmult_ttest') && nrow(z) == 12L)
  expect_identical(z$feature, colnames(counts))
  expect_true(all(is.finite(as.matrix(z[, 2:7]))) && is.logical(z$reject) && !anyNA(z$reject))
  expect_true(all(z$ci_lower <= z$log2_fc & z$log2_fc <= z$ci_upper))
  z <- dirmult_lm(counts, ~ grp + x, meta, n_draws = 8L, cpus = cpus)
  expect_true(inherits(z, 'ecodive_dirmult_lm') && nrow(z) == 36L && all(is.finite(z$estimate)) && !anyNA(z$reject))
  z <- ancombc(counts, ~ grp + x, meta, cpus = cpus)
  expect_true(inherits(z, 'ecodive_ancombc') && nrow(z) == 36L)
  expect_identical(z$feature, rep(colnames(counts), each = 3L))
  expect_identical(unique(z$covariate), c('(Intercept)', 'grpb', 'x'))
  expect_true(all(is.finite(as.matrix(z[, 3:7]))) && is.logical(z$reject) && !anyNA(z$reject))

  # Source tracking.
  st <- sourcetracker(counts, ifelse(meta$x < 0.8, meta$grp, NA), depth = 20L, n_restarts = 1L, n_burnin = 5L, cpus = cpus)
  expect_true(inherits(st, 'ecodive_source') && identical(dim(st), c(4L, 3L)) && all(is.finite(st)))
  expect_true(all(abs(rowSums(st) - 1) < 1e-12) && identical(colnames(st), c('a', 'b', 'Unknown')))
  cz <- counts; cz[cz < 3] <- 0L
  z <- ancombc2(cz, 'grp', meta, cpus = cpus)
  expect_true(inherits(z, 'ecodive_ancombc') && nrow(z) == 24L && identical(attr(z, 'method'), 'ancombc2'))
  expect_true(all(z$p_value >= 0 & z$p_value <= 1) && !anyNA(z$reject))
  expect_true(length(attr(z, 'sample_fractions')) == 20L && all(is.finite(attr(z, 'sample_fractions'))))
  meta$g3 <- rep(c('a', 'b', 'c', 'd'), 5)
  fit <- ancombc2(counts, ~ g3 + x, meta, groups = 'g3', cpus = cpus)
  z <- ancombc2(counts, ~ g3 + x, meta, groups = 'g3', sensitivity = c(0.5, 1), cpus = cpus)
  expect_true(is.logical(z$passed_ss) && identical(z$reject_robust, z$reject & z$passed_ss))
  z <- ancombc_global(fit, cpus = cpus)
  expect_true(inherits(z, 'ecodive_ancombc_global') && nrow(z) == 12L && all(z$p_value >= 0 & z$p_value <= 1))
  z <- ancombc_pairwise(fit, cpus = cpus)
  expect_true(inherits(z, 'ecodive_ancombc_pairwise') && nrow(z) == 72L && !anyNA(z$reject))
  z <- ancombc_dunnett(fit, n_bootstraps = 20L, cpus = cpus)
  expect_true(inherits(z, 'ecodive_ancombc_dunnett') && nrow(z) == 36L && !anyNA(z$reject))
  z <- ancombc_trend(fit, n_bootstraps = 20L, cpus = cpus)
  expect_true(inherits(z, 'ecodive_ancombc_trend') && nrow(z) == 12L && all(is.finite(z$w)))
  z <- structural_zeros(cz, 'grp', meta)
  expect_true(is.logical(z) && identical(dim(z), c(12L, 2L)))
  z <- da_wilcoxon(cz, 'grp', meta, pseudocount = 1, cpus = cpus)
  expect_true(inherits(z, 'ecodive_da_wilcoxon') && nrow(z) == 12L && identical(attr(z, 'method'), 'da_wilcoxon'))
  expect_true(all(z$p_value >= 0 & z$p_value <= 1) && is.logical(z$reject) && !anyNA(z$reject))
  z <- da_ttest(cz, 'grp', meta, norm = 'percent', cpus = cpus)
  expect_true(inherits(z, 'ecodive_da_ttest') && nrow(z) == 12L && all(is.finite(as.matrix(z[, 2:10]))))
  expect_true(all(z$ci_lower <= z$diff & z$diff <= z$ci_upper))
  z <- da_lm(cz, ~ grp + x, meta, norm = 'rclr', cpus = cpus)
  expect_true(inherits(z, 'ecodive_da_lm') && nrow(z) == 36L && !anyNA(z$reject))
  expect_identical(unique(z$covariate), c('(Intercept)', 'grpb', 'x'))
  z <- lefse(cz, 'grp', meta, n_boots = 5L, cpus = cpus)
  expect_true(inherits(z, 'ecodive_lefse') && nrow(z) == 12L && identical(attr(z, 'method'), 'lefse'))
  expect_true(all(z$p_value >= 0 & z$p_value <= 1) && is.logical(z$reject) && !anyNA(z$reject))
  expect_true(all(is.nan(z$lda_score) | z$lda_score >= 0))
  tax <- cbind(Phylum = rep(c('P1', 'P2'), each = 6), Genus = paste0('G', 1:12))
  zt  <- lefse(cz, 'grp', meta, taxonomy = tax, n_boots = 5L, cpus = cpus)
  expect_true(inherits(zt, 'ecodive_lefse') && nrow(zt) == 14L && inherits(attr(zt, 'tree'), 'phylo'))
  z <- da_test(counts, 'da_lm', 'grp', meta, cpus = cpus)
  expect_true(inherits(z, 'ecodive_da_lm') && nrow(z) == 24L)
  z <- suppressWarnings(linda(cz, ~ grp + x, meta, cpus = cpus))
  expect_true(inherits(z, 'ecodive_linda') && nrow(z) == 24L && !anyNA(z$reject))
  expect_true(all(is.finite(z$log2_fc)) && all(z$p_value >= 0 & z$p_value <= 1))
  z <- indicator_species(cz, 'grp', meta, permutations = 19, cpus = cpus)
  expect_true(inherits(z, 'ecodive_indicator_species') && nrow(z) == 12L && identical(attr(z, 'method'), 'indicator_species'))
  expect_true(all(is.na(z$p_value) | (z$p_value > 0 & z$p_value <= 1)) && is.logical(z$reject) && !anyNA(z$reject))
  z <- linda(counts, ~ grp + x + (1 | subj), data.frame(meta, subj = rep(sprintf('s%d', 1:5), 4)), cpus = cpus)
  expect_true(inherits(z, 'ecodive_linda') && nrow(z) == 24L && all(z$dof > 0) && !anyNA(z$reject))
  z <- maaslin3(cz, ~ grp + x, meta, n_sims = 200L, cpus = cpus)
  expect_true(inherits(z, 'ecodive_maaslin3') && nrow(z) == 24L && !anyNA(z$reject) && identical(attr(z, 'method'), 'maaslin3'))
  expect_true(all(z$p_value >= 0 & z$p_value <= 1, na.rm = TRUE) && any(is.finite(z$coef_abundance)))
  mu <- exp(seq(2, 6, length.out = 30))   # overdispersed, without the RNG
  xd <- matrix(round(rep(mu, each = 12) * exp(0.6 * sin(1:360 * 1.7))), 12, 30)
  xd[7:12, 1:3] <- xd[7:12, 1:3] * 4
  z <- deseq2(xd, groups = rep(c('a', 'b'), each = 6), fit_type = 'mean', shrink = 'apeglm', cpus = cpus)
  expect_true(inherits(z, 'ecodive_deseq2') && nrow(z) == 30L && identical(attr(z, 'method'), 'deseq2'))
  expect_true(all(is.finite(z$log2_fc_shrunk)) && all(z$p_value >= 0 & z$p_value <= 1) && !anyNA(z$reject))
  z <- limma_voom(xd * 3, groups = rep(c('a', 'b'), each = 6), cpus = cpus)
  expect_true(inherits(z, 'ecodive_limma_voom') && nrow(z) == 30L && identical(attr(z, 'method'), 'limma_voom'))
  expect_true(all(z$p_value >= 0 & z$p_value <= 1, na.rm = TRUE) && !anyNA(z$reject))
  z <- limma(xd, groups = rep(c('a', 'b'), each = 6), trend = TRUE, cpus = cpus)
  expect_true(inherits(z, 'ecodive_limma') && nrow(z) == 30L && all(z$p_value >= 0 & z$p_value <= 1) && !anyNA(z$reject))
  z <- edger(xd * 3, groups = rep(c('a', 'b'), each = 6), cpus = cpus)
  expect_true(inherits(z, 'ecodive_edger') && nrow(z) == 30L && identical(attr(z, 'method'), 'edger'))
  z <- edger(xd * 3, groups = rep(c('a', 'b'), each = 6), robust = TRUE, cpus = cpus)
  expect_true(inherits(z, 'ecodive_edger') && isTRUE(attr(z, 'robust')))
  z <- edger_lrt(xd * 3, groups = rep(c('a', 'b'), each = 6), cpus = cpus)
  expect_true(inherits(z, 'ecodive_edger_lrt') && nrow(z) == 30L && all(z$p_value >= 0 & z$p_value <= 1, na.rm = TRUE))
  z <- edger_exact(xd * 3, groups = rep(c('a', 'b'), each = 6), cpus = cpus)
  expect_true(inherits(z, 'ecodive_edger_exact') && nrow(z) == 30L && all(z$p_value >= 0 & z$p_value <= 1, na.rm = TRUE))
  xm <- xd; xm[xm < 20] <- 0
  z <- metagenomeseq(xm, rep(c('a', 'b'), each = 6), cpus = cpus)
  expect_true(inherits(z, 'ecodive_metagenomeseq') && nrow(z) == 30L && identical(attr(z, 'method'), 'metagenomeseq'))
  expect_true(all(z$p_value >= 0 & z$p_value <= 1, na.rm = TRUE) && !anyNA(z$reject))
  z <- metagenomeseq_zig(xm, groups = rep(c('a', 'b'), each = 6), cpus = cpus)
  expect_true(inherits(z, 'ecodive_metagenomeseq_zig') && nrow(z) == 30L && identical(attr(z, 'method'), 'metagenomeseq_zig'))
  expect_true(all(z$p_value >= 0 & z$p_value <= 1, na.rm = TRUE) && !anyNA(z$reject))
  z <- maaslin2(cz, ~ grp + x, meta, min_prevalence = 0, cpus = cpus)
  expect_true(inherits(z, 'ecodive_maaslin2') && nrow(z) == 24L && !anyNA(z$reject) && identical(attr(z, 'method'), 'maaslin2'))
  for (nm in c('css', 'tmm')) {
    z <- maaslin2(cz, ~ grp + x, meta, norm = nm, min_prevalence = 0, cpus = cpus)
    expect_true(inherits(z, 'ecodive_maaslin2') && nrow(z) == 24L && !anyNA(z$reject), info = nm)
  }
  expect_true(all(z$p_value >= 0 & z$p_value <= 1, na.rm = TRUE) && any(is.finite(z$coef)))
  z <- suppressWarnings(fastancom(cz, ~ grp + x, meta, groups = 'grp', cpus = cpus))
  expect_true(inherits(z, 'ecodive_fastancom') && nrow(z) == 12L && identical(attr(z, 'method'), 'fastancom'))
  expect_true(all(is.finite(z$log2_fc)) && all(z$w >= 0L & z$w <= 11L) && is.logical(z$reject) && !anyNA(z$reject))
  expect_true(is.data.frame(list_da_tests()) && 'da_ttest' %in% list_da_tests('id'))
  expect_identical(match_da_test('Mann-Whitney')$id, 'da_wilcoxon')
  z <- da_sensitivity(counts, 'da_ttest', 'grp', meta, pseudocounts = TRUE, cpus = cpus)
  expect_true(inherits(z, 'ecodive_da_sensitivity') && nrow(z) == 48L && identical(sort(unique(z$run)), 0:3))
  expect_true(is.data.frame(attr(z, 'summary')) && nrow(attr(z, 'summary')) == 12L && is.logical(attr(z, 'summary')$passed))

  # Alpha diversity tests.
  adiv <- cbind(shannon = alpha_div(counts, 'shannon', cpus = cpus), simpson = alpha_div(counts, 'simpson', cpus = cpus))
  ameta <- data.frame(
    row.names = rownames(counts), grp = meta$grp, x = meta$x,
    a3 = rep(c('u', 'v', 'w', 'u'), 5), subj = rep(sprintf('s%d', 1:5), 4) )
  z <- alpha_test(adiv, 'alpha_kruskal', 'a3', ameta, pairwise = TRUE, cpus = cpus)
  expect_true(inherits(z, 'ecodive_alpha_kruskal') && nrow(z) == 2L && nrow(attr(z, 'pairwise')) == 6L)
  expect_true(all(z$p_value >= 0 & z$p_value <= 1) && all(attr(z, 'pairwise')$p_adjusted <= 1))
  expect_true(is.data.frame(list_alpha_tests()) && 'alpha_cor' %in% list_alpha_tests('id'))
  expect_identical(match_alpha_test('Kruskal-Wallis')$id, 'alpha_kruskal')
  z <- alpha_wilcoxon(adiv, 'grp', meta, cpus = cpus)
  expect_true(inherits(z, 'ecodive_alpha_wilcoxon') && nrow(z) == 2L && all(z$ci_lower <= z$location_shift & z$location_shift <= z$ci_upper))
  z <- alpha_ttest(adiv, 'a3', ameta, pairwise = TRUE, cpus = cpus)
  expect_true(inherits(z, 'ecodive_alpha_ttest') && nrow(z) == 6L && all(is.finite(z$t)) && all(z$p_adjusted >= z$p_value))
  z <- alpha_kruskal(adiv, 'a3', ameta, cpus = cpus)
  expect_true(inherits(z, 'ecodive_alpha_kruskal') && all(z$h >= 0) && all(z$dof == 2))
  z <- alpha_lm(adiv, ~ grp + x, meta, by = 'onedf', cpus = cpus)
  expect_true(inherits(z, 'ecodive_alpha_lm') && nrow(z) == 6L && all(is.finite(z$se)))
  z <- suppressWarnings(alpha_lm(adiv, ~ a3 + x + (1 | subj), ameta, groups = 'a3', pairwise = TRUE, cpus = cpus))
  expect_true(inherits(z, 'ecodive_alpha_lm') && nrow(z) == 4L && all(z$den_df > 0) && nrow(attr(z, 'pairwise')) == 6L)
  z <- alpha_cor(adiv, 'x', meta, method = 'pearson', cpus = cpus)
  expect_true(inherits(z, 'ecodive_alpha_cor') && all(abs(z$estimate) <= 1) && all(z$ci_lower <= z$estimate))

  # Zero replacement.
  cz <- counts; cz[cz < 4] <- 0L
  for (m in list_zero_replacements('id')) {
    z <- replace_zeros(cz, m)
    expect_identical(dim(z), dim(cz), info = m)
    expect_true(all(is.finite(z)) && all(z > 0) && identical(attr(z, 'method'), m), info = m)
  }
  z <- replace_zeros_mult(cz)
  expect_true(all(is.finite(z)) && all(z > 0) && identical(dimnames(z), dimnames(cz)))
  expect_true(is.finite(sum(alr(z, 'F1', cpus = cpus))))
  expect_true(all(is.finite(balance(z, 1:3, 4:6))))
  expect_true(all(is.finite(phi_s(z, cpus = cpus))))
  expect_true('mult' %in% list_zero_replacements('id'))
  expect_identical(match_zero_replacement('multRepl')$id, 'mult')
  z <- replace_zeros_czm(cz)
  expect_true(all(is.finite(z)) && all(z > 0) && identical(attr(z, 'method'), 'czm'))
  z <- replace_zeros_gbm(cz)
  expect_true(all(is.finite(z)) && all(z > 0) && max(abs(rowSums(z) - 1)) < 1e-12)
  z <- replace_zeros_sq(cz, adjust = FALSE)
  expect_true(all(is.finite(z)) && all(z > 0) && identical(attr(z, 'n_adjusted'), 0))
  z <- replace_zeros_bl(t(cz), margin = 2L)
  expect_true(all(is.finite(z)) && all(z > 0) && identical(dim(z), rev(dim(cz))))
  expect_identical(match_zero_replacement('cmultRepl')$id, 'gbm')

  tr <- read_tree('((A:1,B:2):1,C:3);')
  expect_inherits(tr, 'phylo')
  expect_identical(sort(tr$tip.label), c('A', 'B', 'C'))
  tr <- root_midpoint(ecodive::ex_tree)
  expect_inherits(tr, 'phylo')
  expect_identical(length(tr$tip.label), 6L)



  # Ordinations. ====

  is_ord <- function (o, prefix, n = 20L) {
    is.matrix(o) && inherits(o, 'ecodive_ord') && nrow(o) == n &&
      ncol(o) >= 1 && startsWith(colnames(o)[[1]], prefix) &&
      identical(names(attributes(o))[3:5], c('method', 'eig', 'prop')) &&
      all(is.finite(unclass(o)))
  }

  expect_true(is_ord(pcoa(dm, cpus = cpus), 'PCoA'))
  expect_true(is_ord(pcoa(dm, correction = 'cailliez', cpus = cpus), 'PCoA'))
  expect_true(is_ord(mds(dm, n_starts = 1, max_iters = 50, cpus = cpus), 'MDS'))
  expect_true(is_ord(nmds(dm, n_starts = 1, max_iters = 50, cpus = cpus), 'NMDS'))
  expect_true(is_ord(tsne(dm, perplexity = 5, max_iters = 50, cpus = cpus), 'TSNE'))
  expect_true(is_ord(umap(dm, n_neighbors = 5, n_epochs = 20, cpus = cpus), 'UMAP'))
  expect_true(is_ord(pacmap(dm, n_neighbors = 5, n_iters = 20, cpus = cpus), 'PaCMAP'))
  expect_true(is_ord(isomap(dm, cpus = cpus), 'Isomap'))
  expect_true(is_ord(diffusion_map(dm, n_neighbors = 5, cpus = cpus), 'DC'))
  expect_true(is_ord(dbrda(dm, 'grp', meta, cpus = cpus), 'dbRDA'))
  expect_true(is_ord(capscale(dm, 'grp', meta, cpus = cpus), 'CAP'))
  expect_true(is_ord(capda(dm, 'grp', meta, permutations = 9, cpus = cpus), 'CAP'))
  expect_true(is_ord(pca(counts, cpus = cpus), 'PC'))
  expect_true(is_ord(rpca(counts, cpus = cpus), 'RPCA'))
  expect_true(is_ord(rpca_phylo(ecodive::ex_counts, ecodive::ex_tree, cpus = cpus), 'RPCA', n = 4L))
  expect_true(is_ord(dpcoa(ecodive::ex_counts, ecodive::ex_tree, cpus = cpus), 'DPCoA', n = 4L))
  expect_true(is_ord(rda(counts, 'grp', meta, norm = 'hellinger', cpus = cpus), 'RDA'))
  expect_true(is_ord(cca(counts, 'grp', meta, permutations = 9, cpus = cpus), 'CCA'))
  expect_true(is_ord(ca(counts, cpus = cpus), 'CA'))
  expect_true(is_ord(lda(counts, 'grp', meta, norm = 'hellinger', cpus = cpus), 'LD'))
  expect_true(is_ord(plsda(counts, 'grp', meta, norm = 'clr', pseudocount = 1, cpus = cpus), 'PLSDA'))
  expect_true(is_ord(oplsda(counts, 'grp', meta, norm = 'clr', pseudocount = 1, cpus = cpus), 'p1'))
  expect_true(is_ord(splsda(counts, 'grp', meta, n_features = 3, norm = 'clr', pseudocount = 1, cpus = cpus), 'sPLSDA'))
  sp_tune <- splsda_tune(counts, 'grp', meta, n_features = c(2, 4), n_axes = 2, n_folds = 2, n_repeats = 1, cpus = cpus)
  expect_identical(length(sp_tune$n_features), 2L)
  expect_true(is.factor(predict(splsda(counts, 'grp', meta, n_features = 3, cpus = cpus), counts, cpus = cpus)))
  dia <- diablo(list(a = counts, b = sqrt(counts)), 'grp', meta, n_features = 2, cpus = cpus)
  expect_inherits(dia, 'ecodive_diablo')
  expect_true(is_ord(dia$scores$a, 'DIABLO'))
  expect_true(is.factor(predict(dia, list(a = counts, b = sqrt(counts)), cpus = cpus)))
  dia_tune <- diablo_tune(list(a = counts, b = sqrt(counts)), 'grp', meta, n_features = c(1, 2), n_axes = 1, n_folds = 2, n_repeats = 1, cpus = cpus)
  expect_identical(length(dia_tune$n_features), 2L)
  expect_true(is_ord(dist_ord(dm, 'pcoa', cpus = cpus), 'PCoA'))
  expect_true(all(c('pcoa', 'nmds', 'umap') %in% list_dist_ords('id')))
  expect_identical(match_dist_ord('cmdscale')$id, 'pcoa')
  expect_true(is_ord(count_ord(counts, 'pca', cpus = cpus), 'PC'))
  expect_identical(list_count_ords('id'), c('ca', 'cca', 'dpcoa', 'lda', 'oplsda', 'pca', 'plsda', 'rda', 'rpca', 'rpca_phylo', 'splsda'))
  expect_identical(match_count_ord('prcomp')$id, 'pca')

  o  <- pcoa(dm, cpus = cpus)
  bp <- pcoa_biplot(o, counts, cpus = cpus)
  expect_identical(dim(bp), c(ncol(counts), ncol(o)))
  expect_true(all(is.finite(bp)))

  ef <- envfit(o, meta, permutations = 9, cpus = cpus)
  expect_inherits(ef, 'data.frame')
  expect_true(all(ef$p_value >= 0 & ef$p_value <= 1))

  pr <- procrustes(o, pcoa(dm, n_axes = 2, cpus = cpus), cpus = cpus)
  expect_true(is_ord(pr, 'PCoA'))
  expect_true(is.finite(attr(pr, 'ss')))

  expect_true(any(grepl('PCoA1', capture.output(print(o)))))

  sp <- simper(counts, 'grp', meta, permutations = 9, cpus = cpus)
  expect_inherits(sp, c('ecodive_simper', 'data.frame'))
  expect_identical(dim(sp), c(12L, 10L))
  expect_true(all(is.finite(sp$average)) && all(sp$p_value > 0 & sp$p_value <= 1))

  be <- bioenv(dm, cbind(meta, z = rep(1:4, 5)), cpus = cpus)
  expect_inherits(be, c('ecodive_bioenv', 'data.frame'))
  expect_identical(dim(be), c(2L, 3L))
  expect_true(all(is.finite(be$correlation)) && all(abs(be$correlation) <= 1))

  mc <- mantel_correlogram(dm, cbind(meta$x, rep(1:4, 5)), permutations = 9, cpus = cpus)
  expect_inherits(mc, c('ecodive_mantel_correlogram', 'data.frame'))
  expect_identical(ncol(mc), 7L)
  expect_true(any(is.finite(mc$r)) && all(abs(mc$r) <= 1, na.rm = TRUE))
  expect_true(all(mc$p_adjusted >= 0 & mc$p_adjusted <= 1, na.rm = TRUE))

  mr <- mantel_regression(dm ~ x + grp, data = meta, z = rep(1:4, 5), permutations = 9, cpus = cpus)
  expect_inherits(mr, 'ecodive_mantel_regression')
  expect_identical(dim(mr$coefficients), c(4L, 5L))
  expect_true(all(is.finite(mr$coefficients$estimate)) && is.finite(mr$r_squared))
  expect_true(all(mr$coefficients$p_value > 0 & mr$coefficients$p_value <= 1))

  et <- enterotype(counts, n_types = 2:3, cpus = cpus)
  expect_inherits(et, c('ecodive_enterotype', 'ecodive_types', 'data.frame'))
  expect_identical(dim(et), c(20L, 3L))
  expect_true(is.factor(et$type) && all(is.finite(et$silhouette)))
  expect_true(all(is.finite(attr(et, 'selection')$ch)))

  vl <- valencia(round(ecodive::valencia_centroids * 1000), cpus = cpus)
  expect_inherits(vl, c('ecodive_valencia', 'ecodive_types', 'data.frame'))
  expect_identical(dim(vl), c(13L, 5L))
  expect_true(is.factor(vl$type) && all(vl$score > 0 & vl$score <= 1))

  dmx <- dmm(counts, n_types = 1:2, cpus = cpus)
  expect_inherits(dmx, c('ecodive_dmm', 'ecodive_types', 'data.frame'))
  expect_identical(dim(dmx), c(20L, 3L))
  expect_true(is.factor(dmx$type) && all(dmx$probability > 0 & dmx$probability <= 1))
  expect_true(all(is.finite(as.matrix(attr(dmx, 'selection')[, c('laplace', 'aic', 'bic', 'nle')]))))

  vp <- varpart(counts, ~ grp, ~ x, data = meta, norm = 'hellinger', cpus = cpus)
  expect_inherits(vp, c('ecodive_varpart', 'data.frame'))
  expect_identical(dim(vp), c(4L, 5L))
  expect_true(all(is.finite(vp$adj_r_squared)))
  expect_true(any(grepl('[a]', capture.output(print(vp)), fixed = TRUE)))

  fs <- forward_select(counts, ~ grp + x, meta, norm = 'hellinger', permutations = 9, alpha = 1, cpus = cpus)
  expect_inherits(fs, c('ecodive_forward_select', 'data.frame'))
  expect_identical(ncol(fs), 8L)
  expect_true(is.finite(attr(fs, 'global')$adj_r_squared))
  expect_true(any(grepl('Forward selection', capture.output(print(fs)), fixed = TRUE)))

  prc <- principal_response_curves(
    counts, rep(c('c', 'd1', 'd2', 'c'), 5), rep(1:5, each = 4), norm = 'hellinger',
    n_axes = 2, permutations = 9, cpus = cpus )
  expect_inherits(prc, 'ecodive_prc')
  expect_identical(dim(prc$coefficients), c(15L, 4L))
  expect_true(all(is.finite(prc$coefficients$PRC1)) && all(is.finite(prc$weights)))
  expect_true(all(prc$test$p_value > 0 & prc$test$p_value <= 1))
  expect_true(any(grepl('Principal Response Curves', capture.output(print(prc)), fixed = TRUE)))



  # Distance-based tests. ====

  tests <- list(
    permanova = permanova(dm, 'grp', meta, pairwise = TRUE, permutations = 9, cpus = cpus),
    mrpp      = mrpp(dm, 'grp', meta, pairwise = TRUE, permutations = 9, cpus = cpus),
    anosim    = anosim(dm, 'grp', meta, pairwise = TRUE, permutations = 9, cpus = cpus),
    permdisp  = permdisp(dm, 'grp', meta, pairwise = TRUE, permutations = 9, cpus = cpus),
    mantel    = mantel(dm, 'x', meta, permutations = 9, cpus = cpus),
    mantel_partial = mantel_partial(dm, 'x', rep(1:4, 5), meta, permutations = 9, cpus = cpus),
    moran_i   = moran_i('x', dm, meta, permutations = 9, cpus = cpus),
    procrustes_test = procrustes_test(o, pcoa(dm, n_axes = 2, cpus = cpus), permutations = 9, cpus = cpus),
    dist_test = dist_test(dm, 'permanova', 'grp', meta, permutations = 9, cpus = cpus),
    mirkat    = mirkat(dm, 'x', meta, p_method = 'permutation', permutations = 9, cpus = cpus),
    mirkat_binary = mirkat(list(bc = dm, euc = dist(counts)), 'grp', meta, permutations = 9, cpus = cpus) )

  for (nm in names(tests)) {
    t <- tests[[nm]]
    expect_inherits(t, 'ecodive_test', info = nm)
    expect_true(is.finite(t$statistic), info = nm)
    expect_true(t$p_value >= 0 && t$p_value <= 1, info = nm)
    expect_identical(nrow(as.data.frame(t)), 1L, info = nm)
    expect_true(length(capture.output(print(t))) > 0, info = nm)
    if (!is.null(t$pairwise)) {
      expect_inherits(t$pairwise, 'data.frame', info = nm)
      expect_identical(rownames(t$pairwise), 'a-b', info = nm)
      expect_true(all(t$pairwise$p_adjusted >= 0 & t$pairwise$p_adjusted <= 1), info = nm)
    }
  }
  for (nm in c('permanova', 'mrpp', 'anosim', 'permdisp'))
    expect_identical(tests[[nm]]$p_adjust, 'holm', info = nm)
  expect_true(all(c('permanova', 'mantel') %in% list_dist_tests()$id))
  expect_identical(match_dist_test('adonis2')$id, 'permanova')
  mk <- mirkat(dm, 'x', meta, formula = ~ grp, cpus = cpus)
  expect_inherits(mk, 'ecodive_mirkat')
  expect_true(mk$p_value >= 0 && mk$p_value <= 1 && mk$n_perm == 0L)



  # Plots, on a null device: each returns its argument invisibly. ====

  drawn <- function (x, ...) {
    v <- withVisible(plot(x, ...))
    identical(v$value, x) && !v$visible
  }
  grDevices::pdf(NULL)
  expect_true(drawn(dm))
  expect_true(drawn(dm, 'grp', meta))
  expect_true(drawn(o))
  expect_true(drawn(o, 'grp', meta))
  expect_true(drawn(o, 'x', meta, axes = c(1, 3)))
  expect_true(drawn(rda(counts, 'grp', meta, norm = 'hellinger', cpus = cpus), 'grp', meta))
  expect_true(suppressWarnings(drawn(pca(counts, norm = 'clr', cpus = cpus), scaling = 'covariance', links = 1:3)))  # biplot scalings
  expect_true(drawn(rda(counts, norm = 'hellinger', cpus = cpus), scaling = 1))
  expect_true(drawn(o, 'grp', meta, ellipses = 'confidence', hulls = TRUE, spiders = TRUE))  # group overlays
  expect_true(drawn(o, 'grp', meta, ellipses = 'data_t', spiders = 'median', fill = TRUE))
  expect_true(drawn(cca(counts, cpus = cpus), 'grp', meta, ellipses = 'sd', conf_level = NULL, scaling = 1))
  expect_true(drawn(prc))
  expect_true(drawn(lda(counts, 'grp', meta, norm = 'hellinger', cpus = cpus)))  # one axis
  expect_true(drawn(lda(counts, 'grp', meta, norm = 'hellinger', cpus = cpus), ellipses = 'prediction', hulls = TRUE))
  expect_true(drawn(capda(dm, 'grp', meta, permutations = 0, cpus = cpus), 'grp', meta))  # one axis
  expect_true(drawn(pr))
  expect_true(drawn(ef))
  expect_true(drawn(ef, add = TRUE))
  expect_true(drawn(sp))
  expect_true(drawn(be))
  expect_true(drawn(an))
  expect_true(drawn(ac))
  expect_true(drawn(ad))
  expect_true(drawn(an, type = 'roles'))
  expect_true(drawn(av))
  expect_true(drawn(ar))
  expect_true(drawn(ah))
  expect_true(drawn(vp))
  expect_true(drawn(fs))
  expect_true(drawn(ancom(counts, 'grp', meta, cpus = cpus)))
  expect_true(drawn(dirmult_ttest(counts, 'grp', meta, n_draws = 8L, cpus = cpus)))
  expect_true(drawn(dirmult_lm(counts, ~ grp + x, meta, n_draws = 8L, cpus = cpus)))
  expect_true(drawn(sparcc(counts, n_draws = 5L, cpus = cpus)))
  expect_true(drawn(se))   # spiec_easi_glasso()
  expect_true(drawn(sc))   # secom_distance()
  expect_true(drawn(se, type = 'stability'))
  expect_true(drawn(st))   # sourcetracker()
  expect_true(drawn(dc))   # decontam()
  expect_true(drawn(dc, 'prevalence'))
  expect_true(drawn(nmod))   # neutral_model()
  expect_true(drawn(nbr))    # niche_breadth()
  expect_true(drawn(nbt))    # niche_breadth_test()
  expect_true(drawn(nod))    # nodf()
  expect_true(drawn(ndt))    # nodf_test()
  expect_true(drawn(cf))     # core_features()
  expect_true(drawn(cf1))
  expect_true(drawn(sf))     # shared_features()
  expect_true(drawn(sf5))
  expect_true(drawn(sf5, 'venn'))
  expect_true(drawn(nri))    # mpd_ses()
  expect_true(drawn(nti))    # mntd_ses()
  expect_true(drawn(bnt))    # beta_nti()
  expect_true(drawn(asm))    # assembly_processes()
  expect_true(drawn(asm, type = 'scatter'))
  expect_true(drawn(fdi))    # first_differences()
  expect_true(drawn(fdt))    # first_distances()
  expect_true(drawn(vol))    # volatility()
  expect_true(drawn(fvo))    # feature_volatility()
  expect_true(drawn(bm))   # batch_mmuphin()
  expect_true(drawn(bc, type = 'means'))   # batch_combat()
  expect_true(drawn(bs))   # batch_combat_seq()
  expect_true(drawn(bq))   # batch_conqur()
  expect_true(is.data.frame(decontam_frequency_plot(counts, 'F1', dc_conc, dc_neg)))
  expect_true(drawn(fit))   # ancombc2()
  expect_true(drawn(ancombc_global(fit, cpus = cpus)))
  expect_true(drawn(ancombc_pairwise(fit, cpus = cpus)))
  expect_true(drawn(ancombc_dunnett(fit, n_bootstraps = 20L, cpus = cpus)))
  expect_true(drawn(ancombc_trend(fit, n_bootstraps = 20L, cpus = cpus)))
  expect_true(drawn(da_wilcoxon(counts, 'grp', meta, cpus = cpus)))
  expect_true(drawn(da_ttest(counts, 'grp', meta, cpus = cpus)))
  expect_true(drawn(da_lm(counts, ~ grp + x, meta, cpus = cpus)))
  expect_true(drawn(linda(counts, ~ grp + x, meta, cpus = cpus)))
  expect_true(drawn(deseq2(xd, groups = rep(c('a', 'b'), each = 6), fit_type = 'mean', cpus = cpus), type = 'dispersion'))
  expect_true(drawn(limma_voom(xd * 3, groups = rep(c('a', 'b'), each = 6), cpus = cpus), type = 'voom'))
  expect_true(drawn(limma(xd, groups = rep(c('a', 'b'), each = 6), cpus = cpus)))
  expect_true(drawn(edger(xd * 3, groups = rep(c('a', 'b'), each = 6), cpus = cpus), type = 'ql_disp'))
  expect_true(drawn(edger_lrt(xd * 3, groups = rep(c('a', 'b'), each = 6), cpus = cpus), type = 'bcv'))
  expect_true(drawn(edger_exact(xd * 3, groups = rep(c('a', 'b'), each = 6), cpus = cpus)))
  expect_true(drawn(metagenomeseq(xm, rep(c('a', 'b'), each = 6), cpus = cpus)))
  expect_true(drawn(metagenomeseq_zig(xm, groups = rep(c('a', 'b'), each = 6), cpus = cpus), type = 'ma'))
  expect_true(drawn(fastancom(counts, ~ grp + x, meta, groups = 'grp', cpus = cpus)))
  expect_true(drawn(fastancom(counts, 'grp', meta, cpus = cpus), type = 'volcano'))
  expect_true(drawn(maaslin3(cz, ~ grp + x, meta, n_sims = 200L, cpus = cpus)))
  expect_true(drawn(maaslin2(cz, ~ grp + x, meta, min_prevalence = 0, cpus = cpus)))
  expect_true(drawn(alpha_kruskal(adiv, 'a3', ameta, pairwise = TRUE, cpus = cpus)))
  expect_true(drawn(alpha_wilcoxon(adiv, 'grp', meta, cpus = cpus), type = 'forest'))
  expect_true(drawn(alpha_ttest(adiv, 'grp', meta, cpus = cpus)))
  expect_true(drawn(alpha_lm(adiv, ~ grp + x, meta, groups = 'grp', pairwise = TRUE, cpus = cpus)))
  expect_true(drawn(alpha_cor(adiv, 'x', meta, cpus = cpus)))
  expect_true(drawn(mk))
  for (nm in names(tests)) {
    expect_true(drawn(tests[[nm]]), info = nm)
    expect_true(drawn(tests[[nm]], type = 'null'), info = nm)
  }
  z <- withVisible(composition_barplot(counts, 'grp', meta, n_features = 5, heatmap = TRUE, cpus = cpus))
  expect_true(!z$visible && identical(dim(z$value$proportions), c(6L, 20L)) &&
              all(abs(colSums(z$value$proportions) - 1) < 1e-12) && all(is.finite(z$value$clr)))
  z <- withVisible(ternary_plot(counts, parts = list(1, 2, NA), groups = 'grp', data = meta,
                                center = TRUE, ellipses = 'confidence'))
  expect_true(!z$visible && nrow(z$value) == 20L && all(abs(rowSums(z$value[, 1:3]) - 1) < 1e-12) &&
              length(attr(z$value, 'ellipses')) == 2L)
  z <- ternary_plot(counts, parts = list(1, 2, NA), groups = 'grp', data = meta,
                    ellipses = 'data', hulls = TRUE, spiders = TRUE, fill = 0.2)
  expect_true(length(attr(z, 'hulls')) == 2L && length(attr(z, 'spiders')) == 2L)
  z <- withVisible(tree_plot(ecodive::ex_tree, type = 'circular'))
  expect_true(!z$visible && nrow(z$value) == 11L && all(is.finite(z$value$x)))
  z <- withVisible(coda_dendrogram(counts, groups = 'grp', data = meta, cpus = cpus))
  expect_true(!z$visible && nrow(z$value) == 22L && all(is.finite(z$value$var)) &&
              identical(dim(attr(z$value, 'sbp')), c(11L, 12L)))
  z <- withVisible(plot(zt, type = 'cladogram'))
  expect_true(!z$visible && nrow(z$value) == 15L)
  z <- withVisible(abundance_heatmap(counts, 'grp', meta, n_features = 8, cpus = cpus))
  expect_true(!z$visible && identical(dim(z$value$values), c(8L, 20L)) && all(is.finite(z$value$values)))
  expect_true(drawn(variation_array(counts, cpus = cpus)))
  expect_true(drawn(zero_pattern(counts - 1L), n_patterns = 5, n_features = 8))
  grDevices::dev.off()



  # Prediction: random forests. ====

  rf <- random_forest(counts, 'grp', meta, n_trees = 25, n_folds = 2, cpus = cpus)
  expect_true(inherits(rf, 'ecodive_random_forest') && nrow(rf$predictions) == 20L &&
              nrow(rf$importance) == 12L && is.factor(predict(rf, counts, cpus = cpus)))
  rf <- random_forest(counts, 'x', meta, n_trees = 25, n_folds = 2, cpus = cpus)
  expect_true(identical(attr(rf, 'type'), 'regression') &&
              all(is.finite(predict(rf, counts, cpus = cpus))))



  # Prediction: compositional lasso. ====

  cl <- coda_lasso(counts, 'x', meta, n_folds = 3, cpus = cpus)
  expect_true(inherits(cl, 'ecodive_coda_lasso') && nrow(cl) == 12L &&
              abs(sum(cl$coefficient)) < 1e-8 && all(is.finite(predict(cl, counts))))
  cl <- coda_lasso_pairwise(counts, 'x', meta, n_folds = 3, cpus = cpus)
  expect_true(inherits(cl, 'ecodive_coda_lasso_pairwise') && nrow(cl) == 12L &&
              abs(sum(cl$coefficient)) < 1e-8 && all(is.finite(predict(cl, counts))))



  # Spatial: Moran's eigenvector maps. ====

  mem <- dbmem(data.frame(row.names = rownames(counts), x = meta$x, y = rep(0:1, 10)), cpus = cpus)
  expect_true(inherits(mem, 'ecodive_dbmem') && nrow(mem) == 20L && ncol(mem) >= 1L &&
              all(is.finite(mem)) && all(attr(mem, 'moran_i') > 0))



  # Power analysis. ====

  z <- permanova_power(dm, 'grp', meta, sizes = c(3, 5), n_draws = 20, permutations = 49, cpus = cpus)
  expect_true(inherits(z, 'ecodive_power') && nrow(z) == 2L && all(z$power >= 0 & z$power <= 1))
  z <- alpha_power(adiv, 'grp', meta, sizes = c(3, 5), cpus = cpus)
  expect_true(inherits(z, 'ecodive_power') && nrow(z) == 4L && all(is.finite(z$power)))
  z <- alpha_power(adiv[, 1], 'grp', meta, test = 'wilcoxon', sizes = c(3, 5), n_draws = 20, cpus = cpus)
  expect_true(inherits(z, 'ecodive_power') && nrow(z) == 2L && all(z$power >= 0 & z$power <= 1))
  z <- suppressWarnings(composition_power(counts, 'grp', meta, sizes = c(3, 5), n_draws = 20, cpus = cpus))  # Poisson: theta < 0
  expect_true(inherits(z, 'ecodive_power') && nrow(z) == 2L && all(z$power >= 0 & z$power <= 1))



  # Input checks. ====

  bad <- dm
  bad[1] <- -1
  expect_error(pcoa(bad), 'negative')
  bad[1] <- NA
  expect_error(permanova(bad, 'grp', meta), 'NA')
  expect_error(pcoa(dm, n_axes = 0), '`n_axes`')
  expect_error(dist_ord(dm, 'no_such_method'))
  expect_error(dist_test(dm, 'no_such_test', 'grp', meta))

  expect_true(n_cpus() >= 1)
  expect_true(n_cpus() <= max_cpus())
  bt <- blas_threads()
  expect_true(is.integer(bt) && length(bt) == 1)

#})
