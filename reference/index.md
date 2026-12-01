# Package index

## Alpha Diversity

Calculate within-sample diversity using various indices.

- [`alpha_div()`](https://cmmr.github.io/ecodive/reference/alpha_div.md)
  : Alpha Diversity Wrapper Function

### Richness metrics

Estimators focused on the number of species (richness).

- [`ace()`](https://cmmr.github.io/ecodive/reference/ace.md) :
  Abundance-based Coverage Estimator (ACE)
- [`chao1()`](https://cmmr.github.io/ecodive/reference/chao1.md) : Chao1
  Richness Estimator
- [`margalef()`](https://cmmr.github.io/ecodive/reference/margalef.md) :
  Margalef's Richness Index
- [`menhinick()`](https://cmmr.github.io/ecodive/reference/menhinick.md)
  : Menhinick's Richness Index
- [`observed()`](https://cmmr.github.io/ecodive/reference/observed.md) :
  Observed Features
- [`squares()`](https://cmmr.github.io/ecodive/reference/squares.md) :
  Squares Richness Estimator

### Diversity metrics

Indices accounting for both richness and evenness.

- [`brillouin()`](https://cmmr.github.io/ecodive/reference/brillouin.md)
  : Brillouin Index
- [`fisher()`](https://cmmr.github.io/ecodive/reference/fisher.md) :
  Fisher's Alpha
- [`hill()`](https://cmmr.github.io/ecodive/reference/hill.md) : Hill
  Numbers
- [`inv_simpson()`](https://cmmr.github.io/ecodive/reference/inv_simpson.md)
  : Inverse Simpson Index
- [`renyi()`](https://cmmr.github.io/ecodive/reference/renyi.md) : Rényi
  Entropy
- [`shannon()`](https://cmmr.github.io/ecodive/reference/shannon.md) :
  Shannon Diversity Index
- [`simpson()`](https://cmmr.github.io/ecodive/reference/simpson.md) :
  Gini-Simpson Index
- [`tsallis()`](https://cmmr.github.io/ecodive/reference/tsallis.md) :
  Tsallis Entropy

### Dominance metrics

Indices focused on the abundance of the most dominant species.

- [`berger()`](https://cmmr.github.io/ecodive/reference/berger.md) :
  Berger-Parker Index
- [`dominance()`](https://cmmr.github.io/ecodive/reference/dominance.md)
  : Simpson's Dominance Index
- [`gini()`](https://cmmr.github.io/ecodive/reference/gini.md) : Gini
  Index
- [`mcintosh()`](https://cmmr.github.io/ecodive/reference/mcintosh.md) :
  McIntosh Index
- [`strong()`](https://cmmr.github.io/ecodive/reference/strong.md) :
  Strong's Dominance Index

### Evenness metrics

Indices of how equally abundant the observed features are.

- [`heip()`](https://cmmr.github.io/ecodive/reference/heip.md) : Heip's
  Evenness
- [`mcintosh_evenness()`](https://cmmr.github.io/ecodive/reference/mcintosh_evenness.md)
  : McIntosh's Evenness
- [`pielou()`](https://cmmr.github.io/ecodive/reference/pielou.md) :
  Pielou's Evenness
- [`simpson_evenness()`](https://cmmr.github.io/ecodive/reference/simpson_evenness.md)
  : Simpson's Evenness

### Coverage metrics

Estimates of how completely a sample covers its community.

- [`goods_coverage()`](https://cmmr.github.io/ecodive/reference/goods_coverage.md)
  : Good's Coverage

### Phylogenetic metrics

Diversity based on phylogenetic branch lengths.

- [`faith()`](https://cmmr.github.io/ecodive/reference/faith.md) :
  Faith's Phylogenetic Diversity (PD)
- [`hill_phylo()`](https://cmmr.github.io/ecodive/reference/hill_phylo.md)
  : Phylogenetic Hill Numbers
- [`shannon_phylo()`](https://cmmr.github.io/ecodive/reference/shannon_phylo.md)
  : Phylogenetic Entropy
- [`bwpd()`](https://cmmr.github.io/ecodive/reference/bwpd.md) :
  Balance-Weighted Phylogenetic Diversity (BWPD)

### Depth and coverage

Diversity against sequencing depth and sample coverage. Rarefaction and
extrapolation of Hill numbers (iNEXT), and every sample’s Hill numbers
at one common depth or coverage, to compare or test. Species
accumulation curves over samples, and estimates of the richness of the
habitat the samples came from.

- [`hill_extrapolation()`](https://cmmr.github.io/ecodive/reference/hill_extrapolation.md)
  [`hill_standardize()`](https://cmmr.github.io/ecodive/reference/hill_extrapolation.md)
  : Interpolated and extrapolated Hill numbers
- [`plot(`*`<ecodive_hill_extrapolation>`*`)`](https://cmmr.github.io/ecodive/reference/plot.ecodive_hill_extrapolation.md)
  : Plot interpolated and extrapolated Hill numbers
- [`rarefaction_curve()`](https://cmmr.github.io/ecodive/reference/rarefaction_curve.md)
  : Rarefaction Curves
- [`species_accumulation()`](https://cmmr.github.io/ecodive/reference/species_accumulation.md)
  : Species Accumulation Curves
- [`species_pool()`](https://cmmr.github.io/ecodive/reference/species_pool.md)
  [`species_pool_accumulation()`](https://cmmr.github.io/ecodive/reference/species_pool.md)
  : Species Pool Estimates
- [`plot(`*`<ecodive_species_accumulation>`*`)`](https://cmmr.github.io/ecodive/reference/plot.ecodive_species_accumulation.md)
  [`plot(`*`<ecodive_species_pool_accumulation>`*`)`](https://cmmr.github.io/ecodive/reference/plot.ecodive_species_accumulation.md)
  : Plot species accumulation curves and pool estimates

## Beta Diversity

Calculate between-sample similarity or distance.

- [`beta_div()`](https://cmmr.github.io/ecodive/reference/beta_div.md) :
  Beta Diversity Wrapper Function

### Abundance metrics

Distance measures using quantitative abundance data.

- [`aitchison()`](https://cmmr.github.io/ecodive/reference/aitchison.md)
  : Aitchison distance
- [`alt_gower()`](https://cmmr.github.io/ecodive/reference/alt_gower.md)
  : Alternative Gower distance
- [`bhattacharyya()`](https://cmmr.github.io/ecodive/reference/bhattacharyya.md)
  : Bhattacharyya distance
- [`binomial_deviance()`](https://cmmr.github.io/ecodive/reference/binomial_deviance.md)
  : Binomial deviance dissimilarity
- [`bray()`](https://cmmr.github.io/ecodive/reference/bray.md) :
  Bray-Curtis dissimilarity
- [`canberra()`](https://cmmr.github.io/ecodive/reference/canberra.md) :
  Canberra distance
- [`cao()`](https://cmmr.github.io/ecodive/reference/cao.md) : Cao
  dissimilarity (CYd)
- [`chao_jaccard()`](https://cmmr.github.io/ecodive/reference/chao_jaccard.md)
  : Chao-Jaccard dissimilarity
- [`chebyshev()`](https://cmmr.github.io/ecodive/reference/chebyshev.md)
  : Chebyshev distance
- [`chisq_distance()`](https://cmmr.github.io/ecodive/reference/chisq_distance.md)
  : Chi-square distance
- [`chord()`](https://cmmr.github.io/ecodive/reference/chord.md) : Chord
  distance
- [`clark()`](https://cmmr.github.io/ecodive/reference/clark.md) :
  Clark's divergence distance
- [`divergence()`](https://cmmr.github.io/ecodive/reference/divergence.md)
  : Divergence
- [`euclidean()`](https://cmmr.github.io/ecodive/reference/euclidean.md)
  : Euclidean distance
- [`gower()`](https://cmmr.github.io/ecodive/reference/gower.md) : Gower
  distance
- [`hellinger()`](https://cmmr.github.io/ecodive/reference/hellinger.md)
  : Hellinger distance
- [`horn()`](https://cmmr.github.io/ecodive/reference/horn.md) :
  Horn-Morisita dissimilarity
- [`jensen()`](https://cmmr.github.io/ecodive/reference/jensen.md) :
  Jensen-Shannon distance
- [`jsd()`](https://cmmr.github.io/ecodive/reference/jsd.md) :
  Jensen-Shannon divergence (JSD)
- [`kulczynski()`](https://cmmr.github.io/ecodive/reference/kulczynski.md)
  : Kulczynski dissimilarity
- [`lorentzian()`](https://cmmr.github.io/ecodive/reference/lorentzian.md)
  : Lorentzian distance
- [`mahalanobis_distance()`](https://cmmr.github.io/ecodive/reference/mahalanobis_distance.md)
  : Mahalanobis distance
- [`manhattan()`](https://cmmr.github.io/ecodive/reference/manhattan.md)
  : Manhattan distance
- [`matusita()`](https://cmmr.github.io/ecodive/reference/matusita.md) :
  Matusita distance
- [`minkowski()`](https://cmmr.github.io/ecodive/reference/minkowski.md)
  : Minkowski distance
- [`morisita()`](https://cmmr.github.io/ecodive/reference/morisita.md) :
  Morisita dissimilarity
- [`motyka()`](https://cmmr.github.io/ecodive/reference/motyka.md) :
  Motyka dissimilarity
- [`psym_chisq()`](https://cmmr.github.io/ecodive/reference/psym_chisq.md)
  : Probabilistic Symmetric Chi-Squared distance
- [`robust_aitchison()`](https://cmmr.github.io/ecodive/reference/robust_aitchison.md)
  : Robust Aitchison distance
- [`soergel()`](https://cmmr.github.io/ecodive/reference/soergel.md) :
  Soergel distance
- [`squared_chisq()`](https://cmmr.github.io/ecodive/reference/squared_chisq.md)
  : Squared Chi-Squared distance
- [`squared_chord()`](https://cmmr.github.io/ecodive/reference/squared_chord.md)
  : Squared Chord distance
- [`squared_euclidean()`](https://cmmr.github.io/ecodive/reference/squared_euclidean.md)
  : Squared Euclidean distance
- [`topsoe()`](https://cmmr.github.io/ecodive/reference/topsoe.md) :
  Topsoe distance
- [`wave_hedges()`](https://cmmr.github.io/ecodive/reference/wave_hedges.md)
  : Wave Hedges distance

### Presence/Absence metrics

Distance measures using binary (presence/absence) data.

- [`hamming()`](https://cmmr.github.io/ecodive/reference/hamming.md) :
  Hamming distance
- [`jaccard()`](https://cmmr.github.io/ecodive/reference/jaccard.md) :
  Jaccard distance
- [`mountford()`](https://cmmr.github.io/ecodive/reference/mountford.md)
  : Mountford dissimilarity
- [`ochiai()`](https://cmmr.github.io/ecodive/reference/ochiai.md) :
  Otsuka-Ochiai dissimilarity
- [`raup_crick()`](https://cmmr.github.io/ecodive/reference/raup_crick.md)
  : Raup-Crick dissimilarity
- [`sorensen()`](https://cmmr.github.io/ecodive/reference/sorensen.md) :
  Dice-Sorensen dissimilarity

### Partitioned metrics

Baselga’s partition of beta diversity into turnover and nestedness, or
balanced variation and abundance gradients.

- [`beta_partition()`](https://cmmr.github.io/ecodive/reference/beta_partition.md)
  : Partition beta diversity into turnover and nestedness
- [`beta_partition_multi()`](https://cmmr.github.io/ecodive/reference/beta_partition_multi.md)
  : Multiple-site partition of beta diversity
- [`bray_balanced()`](https://cmmr.github.io/ecodive/reference/bray_balanced.md)
  [`bray_gradient()`](https://cmmr.github.io/ecodive/reference/bray_balanced.md)
  [`soergel_balanced()`](https://cmmr.github.io/ecodive/reference/bray_balanced.md)
  [`soergel_gradient()`](https://cmmr.github.io/ecodive/reference/bray_balanced.md)
  : Balanced variation and abundance gradients of abundance
  dissimilarity
- [`sorensen_turnover()`](https://cmmr.github.io/ecodive/reference/sorensen_turnover.md)
  [`sorensen_nestedness()`](https://cmmr.github.io/ecodive/reference/sorensen_turnover.md)
  [`jaccard_turnover()`](https://cmmr.github.io/ecodive/reference/sorensen_turnover.md)
  [`jaccard_nestedness()`](https://cmmr.github.io/ecodive/reference/sorensen_turnover.md)
  : Turnover and nestedness of presence/absence dissimilarity
- [`plot(`*`<ecodive_beta_partition>`*`)`](https://cmmr.github.io/ecodive/reference/plot.ecodive_beta_partition.md)
  [`plot(`*`<ecodive_beta_partition_multi>`*`)`](https://cmmr.github.io/ecodive/reference/plot.ecodive_beta_partition.md)
  : Plot a partition of beta diversity

### Phylogenetic metrics

Distance measures based on phylogenetic branch lengths (the UniFrac
family, and the compositional PhILR distance).

- [`unweighted_unifrac()`](https://cmmr.github.io/ecodive/reference/unweighted_unifrac.md)
  : Unweighted UniFrac
- [`weighted_unifrac()`](https://cmmr.github.io/ecodive/reference/weighted_unifrac.md)
  : Weighted UniFrac
- [`normalized_unifrac()`](https://cmmr.github.io/ecodive/reference/normalized_unifrac.md)
  : Normalized Weighted UniFrac
- [`generalized_unifrac()`](https://cmmr.github.io/ecodive/reference/generalized_unifrac.md)
  : Generalized UniFrac (GUniFrac)
- [`variance_adjusted_unifrac()`](https://cmmr.github.io/ecodive/reference/variance_adjusted_unifrac.md)
  : Variance-Adjusted Weighted UniFrac
- [`philr_distance()`](https://cmmr.github.io/ecodive/reference/philr_distance.md)
  : PhILR Distance

## Compositional Data

Log ratios for relative abundances. The centered log ratios (clr and
rclr) are norm choices; see normalize().

### Zeros

Replace zeros before taking log ratios, instead of adding a pseudocount.
replace_zeros() runs any method by name.

- [`replace_zeros()`](https://cmmr.github.io/ecodive/reference/replace_zeros.md)
  : Zero Replacement
- [`replace_zeros_mult()`](https://cmmr.github.io/ecodive/reference/replace_zeros_mult.md)
  : Multiplicative Zero Replacement
- [`replace_zeros_gbm()`](https://cmmr.github.io/ecodive/reference/replace_zeros_cmult.md)
  [`replace_zeros_sq()`](https://cmmr.github.io/ecodive/reference/replace_zeros_cmult.md)
  [`replace_zeros_bl()`](https://cmmr.github.io/ecodive/reference/replace_zeros_cmult.md)
  [`replace_zeros_czm()`](https://cmmr.github.io/ecodive/reference/replace_zeros_cmult.md)
  : Bayesian-Multiplicative and Count Zero Replacement
- [`list_zero_replacements()`](https://cmmr.github.io/ecodive/reference/zero_replacements.md)
  [`match_zero_replacement()`](https://cmmr.github.io/ecodive/reference/zero_replacements.md)
  : Find and Browse Zero Replacement Methods

### Log-ratio transforms

Coordinates for analyses of the transformed features themselves. For
distances, use aitchison().

- [`alr()`](https://cmmr.github.io/ecodive/reference/alr.md) : Additive
  Log-Ratio Transform
- [`ilr()`](https://cmmr.github.io/ecodive/reference/ilr.md) : Isometric
  Log-Ratio Transform
- [`philr()`](https://cmmr.github.io/ecodive/reference/philr.md) :
  Phylogenetic Isometric Log-Ratio Transform (PhILR)

### Log ratios

One log ratio per sample, between two groups of features, to use as a
variable in tests and models.

- [`log_ratio()`](https://cmmr.github.io/ecodive/reference/log_ratio.md)
  : Log Ratio of Summed Abundances
- [`balance()`](https://cmmr.github.io/ecodive/reference/balance.md) :
  Isometric Log-Ratio Balance
- [`log_ratio_features()`](https://cmmr.github.io/ecodive/reference/log_ratio_features.md)
  : Features for a Log Ratio from a Ranking

### Proportionality

Which features keep a constant ratio across samples, the compositionally
valid alternative to correlation. A dist over the features.

- [`vlr()`](https://cmmr.github.io/ecodive/reference/vlr.md) : Variance
  of Log Ratios
- [`rho_p()`](https://cmmr.github.io/ecodive/reference/rho_p.md) :
  Proportionality Correlation
- [`phi_s()`](https://cmmr.github.io/ecodive/reference/phi_s.md) :
  Symmetric Proportionality

### Diagnostics

First looks at a composition before analysing it. variation_array()
summarizes every pair of features’ log ratios and each feature’s share
of the total variance; zero_pattern() shows which features are zero
together, before choosing a pseudocount or replace_zeros() method.

- [`variation_array()`](https://cmmr.github.io/ecodive/reference/variation_array.md)
  : Variation Array
- [`zero_pattern()`](https://cmmr.github.io/ecodive/reference/zero_pattern.md)
  : Zero Patterns

### Associations and networks

Correlations between features’ absolute abundances, estimated from
relative abundances (a dist over the features) or after removing the
samples’ sequencing biases (SECOM), sparse networks of conditional
dependence (SPIEC-EASI), the pairs above a cutoff, the networks they
make (with Zi-Pi roles), their robustness and vulnerability, and
cohesion. feature_assoc() runs any association measure by name.

- [`sparcc()`](https://cmmr.github.io/ecodive/reference/sparcc.md) :
  SparCC Correlation
- [`spiec_easi_mb()`](https://cmmr.github.io/ecodive/reference/spiec_easi_mb.md)
  [`spiec_easi_glasso()`](https://cmmr.github.io/ecodive/reference/spiec_easi_mb.md)
  : SPIEC-EASI Networks
- [`secom_pearson()`](https://cmmr.github.io/ecodive/reference/secom_pearson.md)
  [`secom_spearman()`](https://cmmr.github.io/ecodive/reference/secom_pearson.md)
  [`secom_distance()`](https://cmmr.github.io/ecodive/reference/secom_pearson.md)
  : SECOM: Bias-Corrected Correlations
- [`feature_assoc()`](https://cmmr.github.io/ecodive/reference/feature_assoc.md)
  : Associations Between Features
- [`list_feature_assocs()`](https://cmmr.github.io/ecodive/reference/feature_assocs.md)
  [`match_feature_assoc()`](https://cmmr.github.io/ecodive/reference/feature_assocs.md)
  : Find and Browse Association Measures
- [`assoc_pairs()`](https://cmmr.github.io/ecodive/reference/assoc_pairs.md)
  : Strongly Associated Pairs of Features
- [`assoc_network()`](https://cmmr.github.io/ecodive/reference/assoc_network.md)
  : Association Network
- [`assoc_network_compare()`](https://cmmr.github.io/ecodive/reference/assoc_network_compare.md)
  : Compare Two Association Networks
- [`assoc_network_diff()`](https://cmmr.github.io/ecodive/reference/assoc_network_diff.md)
  : Differential Associations
- [`assoc_network_robustness()`](https://cmmr.github.io/ecodive/reference/assoc_network_robustness.md)
  : Network robustness
- [`assoc_network_vulnerability()`](https://cmmr.github.io/ecodive/reference/assoc_network_vulnerability.md)
  : Network vulnerability
- [`assoc_cohesion()`](https://cmmr.github.io/ecodive/reference/assoc_cohesion.md)
  : Cohesion

### Associations between tables

Correlations between the features of one table (taxa) and the variables
of another measured on the same samples (environmental factors,
metabolites), with adjusted p-values and a starred heatmap.

- [`cross_assoc()`](https://cmmr.github.io/ecodive/reference/cross_assoc.md)
  : Associations Between Two Tables
- [`plot(`*`<ecodive_cross_assoc>`*`)`](https://cmmr.github.io/ecodive/reference/plot.ecodive_cross_assoc.md)
  : Plot Associations Between Two Tables

### Differential abundance

Which features’ abundances differ between groups. da_test() runs any
method by name; the classical per-feature tests compare normalized
values, the others log ratios or clr values, so that the samples’ totals
don’t matter.

- [`da_test()`](https://cmmr.github.io/ecodive/reference/da_test.md) :
  Differential Abundance Testing
- [`list_da_tests()`](https://cmmr.github.io/ecodive/reference/da_tests.md)
  [`match_da_test()`](https://cmmr.github.io/ecodive/reference/da_tests.md)
  : Find and Browse Differential Abundance Methods
- [`da_sensitivity()`](https://cmmr.github.io/ecodive/reference/da_sensitivity.md)
  : Sensitivity of a Differential Abundance Analysis
- [`ancom()`](https://cmmr.github.io/ecodive/reference/ancom.md) :
  Analysis of Composition of Microbiomes (ANCOM)
- [`ancombc()`](https://cmmr.github.io/ecodive/reference/ancombc.md)
  [`ancombc2()`](https://cmmr.github.io/ecodive/reference/ancombc.md) :
  Analysis of Compositions of Microbiomes with Bias Correction
  (ANCOM-BC)
- [`ancombc_global()`](https://cmmr.github.io/ecodive/reference/ancombc_global.md)
  [`ancombc_pairwise()`](https://cmmr.github.io/ecodive/reference/ancombc_global.md)
  [`ancombc_dunnett()`](https://cmmr.github.io/ecodive/reference/ancombc_global.md)
  [`ancombc_trend()`](https://cmmr.github.io/ecodive/reference/ancombc_global.md)
  : Post-hoc tests for ANCOM-BC and ANCOM-BC2
- [`structural_zeros()`](https://cmmr.github.io/ecodive/reference/structural_zeros.md)
  : Structural zeros
- [`fastancom()`](https://cmmr.github.io/ecodive/reference/fastancom.md)
  : ANCOM from Marginal Models (fastANCOM)
- [`dirmult_ttest()`](https://cmmr.github.io/ecodive/reference/dirmult_ttest.md)
  : Dirichlet-multinomial Welch t-tests (ALDEx2-style)
- [`dirmult_lm()`](https://cmmr.github.io/ecodive/reference/dirmult_lm.md)
  : Dirichlet-multinomial linear models with scale models (ALDEx3)
- [`da_wilcoxon()`](https://cmmr.github.io/ecodive/reference/da_wilcoxon.md)
  [`da_ttest()`](https://cmmr.github.io/ecodive/reference/da_wilcoxon.md)
  [`da_lm()`](https://cmmr.github.io/ecodive/reference/da_wilcoxon.md) :
  Per-feature Wilcoxon, t and Linear Model Tests
- [`linda()`](https://cmmr.github.io/ecodive/reference/linda.md) :
  Linear Models for Differential Abundance (LinDA)
- [`deseq2()`](https://cmmr.github.io/ecodive/reference/deseq2.md) :
  Negative Binomial Models for Differential Abundance (DESeq2)
- [`limma_voom()`](https://cmmr.github.io/ecodive/reference/limma_voom.md)
  [`limma()`](https://cmmr.github.io/ecodive/reference/limma_voom.md) :
  limma and limma-voom: Moderated t-tests per Feature
- [`edger()`](https://cmmr.github.io/ecodive/reference/edger.md) :
  edgeR: Quasi-Likelihood F-tests per Feature
- [`edger_lrt()`](https://cmmr.github.io/ecodive/reference/edger_lrt.md)
  [`edger_exact()`](https://cmmr.github.io/ecodive/reference/edger_lrt.md)
  : edgeR: Likelihood-Ratio and Exact Tests per Feature
- [`metagenomeseq()`](https://cmmr.github.io/ecodive/reference/metagenomeseq.md)
  [`metagenomeseq_zig()`](https://cmmr.github.io/ecodive/reference/metagenomeseq.md)
  : metagenomeSeq: Zero-Inflated Log-Normal and Gaussian Models
- [`maaslin2()`](https://cmmr.github.io/ecodive/reference/maaslin2.md) :
  Multivariable Association with Linear Models (MaAsLin 2)
- [`maaslin3()`](https://cmmr.github.io/ecodive/reference/maaslin3.md) :
  Multivariable Association with Linear Models (MaAsLin 3)
- [`lefse()`](https://cmmr.github.io/ecodive/reference/lefse.md) :
  LEfSe: LDA Effect Size Biomarker Discovery
- [`indicator_species()`](https://cmmr.github.io/ecodive/reference/indicator_species.md)
  : Indicator Species Analysis

### Absolute abundance

With each sample’s total microbial load measured (cell counts, qPCR, a
spike-in), estimate absolute abundances instead of ratios. Without one,
size_factors() gives the library-size normalizations (CSS, TMM, RLE,
GMPR) that are also norm choices.

- [`qmp_scale()`](https://cmmr.github.io/ecodive/reference/qmp.md)
  [`qmp_rarefy()`](https://cmmr.github.io/ecodive/reference/qmp.md) :
  Quantitative Microbiome Profiling: Absolute Abundances from a Measured
  Load
- [`size_factors()`](https://cmmr.github.io/ecodive/reference/size_factors.md)
  : Library Size Factors

### Community types

Assign each sample to one of a few community types. The types come back
as a data frame whose `type` column can be used as `groups` in any test
or ordination plot.

- [`enterotype()`](https://cmmr.github.io/ecodive/reference/enterotype.md)
  : Enterotypes
- [`valencia()`](https://cmmr.github.io/ecodive/reference/valencia.md) :
  VALENCIA community state types
- [`valencia_centroids`](https://cmmr.github.io/ecodive/reference/valencia_centroids.md)
  : VALENCIA's reference centroids
- [`dmm()`](https://cmmr.github.io/ecodive/reference/dmm.md) :
  Dirichlet-multinomial mixtures
- [`ecodive_types`](https://cmmr.github.io/ecodive/reference/ecodive_types.md)
  : Community types

## Source Tracking

What share of each sink sample’s community came from each of several
source environments, and from an unknown source.

- [`sourcetracker()`](https://cmmr.github.io/ecodive/reference/sourcetracker.md)
  : Microbial source tracking (SourceTracker)

## Quality Control

Find the features that come from contaminating DNA, by their frequency
against each sample’s DNA concentration and their prevalence in negative
controls (decontam).

- [`decontam()`](https://cmmr.github.io/ecodive/reference/decontam.md)
  [`decontam_not()`](https://cmmr.github.io/ecodive/reference/decontam.md)
  : Contaminant Identification (decontam)
- [`plot(`*`<ecodive_decontam>`*`)`](https://cmmr.github.io/ecodive/reference/plot.ecodive_decontam.md)
  [`plot(`*`<ecodive_decontam_not>`*`)`](https://cmmr.github.io/ecodive/reference/plot.ecodive_decontam.md)
  : Plot decontam() results
- [`decontam_frequency_plot()`](https://cmmr.github.io/ecodive/reference/decontam_frequency_plot.md)
  : Plot Feature Frequency against DNA Concentration (decontam)

## Community Assembly

How far drift and dispersal alone explain a community’s composition
(Sloan’s neutral community model).

- [`neutral_model()`](https://cmmr.github.io/ecodive/reference/neutral_model.md)
  : Sloan's Neutral Community Model
- [`plot(`*`<ecodive_neutral_model>`*`)`](https://cmmr.github.io/ecodive/reference/plot.ecodive_neutral_model.md)
  : Plot a Neutral Community Model Fit

### Phylogenetic community structure

How closely related the taxa in each sample are along a phylogeny (mean
pairwise and nearest taxon distances), and whether more or less than in
random communities (NRI and NTI). See also Faith’s PD, faith().

- [`mpd()`](https://cmmr.github.io/ecodive/reference/mpd.md)
  [`weighted_mpd()`](https://cmmr.github.io/ecodive/reference/mpd.md)
  [`mntd()`](https://cmmr.github.io/ecodive/reference/mpd.md)
  [`weighted_mntd()`](https://cmmr.github.io/ecodive/reference/mpd.md) :
  Mean Pairwise and Mean Nearest Taxon Distance
- [`mpd_ses()`](https://cmmr.github.io/ecodive/reference/mpd_ses.md)
  [`mntd_ses()`](https://cmmr.github.io/ecodive/reference/mpd_ses.md)
  [`plot(`*`<ecodive_mpd_ses>`*`)`](https://cmmr.github.io/ecodive/reference/mpd_ses.md)
  [`plot(`*`<ecodive_mntd_ses>`*`)`](https://cmmr.github.io/ecodive/reference/mpd_ses.md)
  : Net Relatedness and Nearest Taxon Indices (SES of MPD and MNTD)

### Stegen’s framework

Which process (selection, dispersal or drift) most shaped the difference
between each pair of samples, from phylogenetic turnover against
shuffled taxa (beta NTI) and Bray-Curtis against null communities (RC
bray).

- [`assembly_processes()`](https://cmmr.github.io/ecodive/reference/assembly_processes.md)
  [`plot(`*`<ecodive_assembly>`*`)`](https://cmmr.github.io/ecodive/reference/assembly_processes.md)
  : Community Assembly Processes (QPEN)
- [`beta_nti()`](https://cmmr.github.io/ecodive/reference/beta_nti.md) :
  Beta Nearest Taxon Index
- [`beta_mpd()`](https://cmmr.github.io/ecodive/reference/beta_mpd.md)
  [`weighted_beta_mpd()`](https://cmmr.github.io/ecodive/reference/beta_mpd.md)
  [`beta_mntd()`](https://cmmr.github.io/ecodive/reference/beta_mpd.md)
  [`weighted_beta_mntd()`](https://cmmr.github.io/ecodive/reference/beta_mpd.md)
  : Beta Mean Pairwise and Mean Nearest Taxon Distance
- [`raup_crick_bray()`](https://cmmr.github.io/ecodive/reference/raup_crick_bray.md)
  [`raup_crick_null()`](https://cmmr.github.io/ecodive/reference/raup_crick_bray.md)
  : Raup-Crick Dissimilarity from Null Communities

### Niche breadth

How evenly each taxon spreads over samples or habitats (Levins’ niche
breadth and relatives), habitat generalists and specialists against null
tables, and each sample’s community-level breadth.

- [`niche_breadth()`](https://cmmr.github.io/ecodive/reference/niche_breadth.md)
  [`niche_breadth_test()`](https://cmmr.github.io/ecodive/reference/niche_breadth.md)
  [`niche_breadth_community()`](https://cmmr.github.io/ecodive/reference/niche_breadth.md)
  : Niche Breadth, and Generalists and Specialists
- [`plot(`*`<ecodive_niche_breadth>`*`)`](https://cmmr.github.io/ecodive/reference/plot.ecodive_niche_breadth.md)
  [`plot(`*`<ecodive_niche_breadth_test>`*`)`](https://cmmr.github.io/ecodive/reference/plot.ecodive_niche_breadth.md)
  : Plot Niche Breadth

### Nestedness

Whether poorer samples hold subsets of richer samples’ features (NODF
and weighted NODF), and whether more than in null tables. See also
Baselga’s partition of beta diversity, beta_partition().

- [`nodf()`](https://cmmr.github.io/ecodive/reference/nodf.md)
  [`weighted_nodf()`](https://cmmr.github.io/ecodive/reference/nodf.md)
  : Nestedness: NODF and WNODF
- [`nodf_test()`](https://cmmr.github.io/ecodive/reference/nodf_test.md)
  : Nestedness Against Null Models
- [`plot(`*`<ecodive_nodf>`*`)`](https://cmmr.github.io/ecodive/reference/plot.ecodive_nodf.md)
  : Plot a Nestedness Result

## Longitudinal

Repeated measures of the same subjects over time (q2-longitudinal). Each
subject’s change from one time point to the next or from a baseline, a
control chart of a variable over time, distances between subjects in how
their features vary together (NMIT, then tested with permanova()), and
the features that change most predictably over time (feature volatility,
with random_forest()).

- [`first_differences()`](https://cmmr.github.io/ecodive/reference/first_differences.md)
  : First Differences Within Subjects
- [`first_distances()`](https://cmmr.github.io/ecodive/reference/first_distances.md)
  : First Distances Within Subjects
- [`volatility()`](https://cmmr.github.io/ecodive/reference/volatility.md)
  : Volatility of a Variable Over Time
- [`nmit()`](https://cmmr.github.io/ecodive/reference/nmit.md) :
  Nonparametric Microbial Interdependence Test (NMIT) Distances
- [`plot(`*`<ecodive_first_differences>`*`)`](https://cmmr.github.io/ecodive/reference/plot_longitudinal.md)
  [`plot(`*`<ecodive_first_distances>`*`)`](https://cmmr.github.io/ecodive/reference/plot_longitudinal.md)
  [`plot(`*`<ecodive_volatility>`*`)`](https://cmmr.github.io/ecodive/reference/plot_longitudinal.md)
  : Plot Longitudinal Results
- [`feature_volatility()`](https://cmmr.github.io/ecodive/reference/feature_volatility.md)
  : Feature Volatility
- [`plot(`*`<ecodive_feature_volatility>`*`)`](https://cmmr.github.io/ecodive/reference/plot.ecodive_feature_volatility.md)
  : Plot a Feature Volatility Result

## Batch Correction

Remove batch effects (study, sequencing run, extraction kit) from a
table while keeping the effects of named covariates (MMUPHin, ComBat,
ComBat-seq, ConQuR).

- [`batch_correct()`](https://cmmr.github.io/ecodive/reference/batch_correct.md)
  : Batch Correction
- [`batch_mmuphin()`](https://cmmr.github.io/ecodive/reference/batch_mmuphin.md)
  : MMUPHin Batch Correction
- [`batch_combat()`](https://cmmr.github.io/ecodive/reference/batch_combat.md)
  : ComBat Batch Correction
- [`batch_combat_seq()`](https://cmmr.github.io/ecodive/reference/batch_combat_seq.md)
  : ComBat-seq Batch Correction
- [`batch_conqur()`](https://cmmr.github.io/ecodive/reference/batch_conqur.md)
  : ConQuR Batch Correction
- [`batch_conqur_tune()`](https://cmmr.github.io/ecodive/reference/batch_conqur_tune.md)
  : Tune ConQuR's Fitting Strategy
- [`plot(`*`<ecodive_batch>`*`)`](https://cmmr.github.io/ecodive/reference/plot.ecodive_batch.md)
  : Plot a batch correction
- [`list_batch_corrections()`](https://cmmr.github.io/ecodive/reference/batch_corrections.md)
  [`match_batch_correction()`](https://cmmr.github.io/ecodive/reference/batch_corrections.md)
  : Find and Browse Batch Correction Methods

## Prediction

Predict each sample’s class or a number from its features with a random
forest (q2-sample-classifier’s workflow on scikit-learn’s trees), with
cross-validated and out-of-bag accuracy, ROC curves and feature
importances; or with a compositional lasso (penalized log-contrast
regression, zeroSum’s and coda4microbiome’s), which picks out the
features whose log ratio predicts the outcome.

- [`random_forest()`](https://cmmr.github.io/ecodive/reference/random_forest.md)
  : Random forests
- [`predict(`*`<ecodive_random_forest>`*`)`](https://cmmr.github.io/ecodive/reference/predict.ecodive_random_forest.md)
  : Predict with a random forest
- [`plot(`*`<ecodive_random_forest>`*`)`](https://cmmr.github.io/ecodive/reference/plot.ecodive_random_forest.md)
  : Plot a random forest
- [`coda_lasso()`](https://cmmr.github.io/ecodive/reference/coda_lasso.md)
  [`coda_lasso_pairwise()`](https://cmmr.github.io/ecodive/reference/coda_lasso.md)
  : Compositional lasso: penalized log-contrast regression
- [`predict(`*`<ecodive_coda_lasso>`*`)`](https://cmmr.github.io/ecodive/reference/predict.ecodive_coda_lasso.md)
  [`predict(`*`<ecodive_coda_lasso_pairwise>`*`)`](https://cmmr.github.io/ecodive/reference/predict.ecodive_coda_lasso.md)
  : Predictions from a compositional lasso
- [`plot(`*`<ecodive_coda_lasso>`*`)`](https://cmmr.github.io/ecodive/reference/plot.ecodive_coda_lasso.md)
  [`plot(`*`<ecodive_coda_lasso_pairwise>`*`)`](https://cmmr.github.io/ecodive/reference/plot.ecodive_coda_lasso.md)
  : Plot a compositional lasso

## Ordination

Place samples on a few axes for plotting. dist_ord() runs the methods
that take beta diversity distances, and count_ord() the methods that
take the count table.

- [`dist_ord()`](https://cmmr.github.io/ecodive/reference/dist_ord.md) :
  Distance-based Ordination
- [`count_ord()`](https://cmmr.github.io/ecodive/reference/count_ord.md)
  : Count Table Ordination
- [`pcoa()`](https://cmmr.github.io/ecodive/reference/pcoa.md) :
  Principal Coordinates Analysis (PCoA)
- [`pcoa_biplot()`](https://cmmr.github.io/ecodive/reference/pcoa_biplot.md)
  : PCoA Biplot Scores
- [`mds()`](https://cmmr.github.io/ecodive/reference/mds.md) : Metric
  Multidimensional Scaling (MDS)
- [`nmds()`](https://cmmr.github.io/ecodive/reference/nmds.md) :
  Non-metric Multidimensional Scaling (NMDS)
- [`isomap()`](https://cmmr.github.io/ecodive/reference/isomap.md) :
  Isometric Feature Mapping (Isomap)
- [`tsne()`](https://cmmr.github.io/ecodive/reference/tsne.md) :
  t-distributed Stochastic Neighbor Embedding (t-SNE)
- [`umap()`](https://cmmr.github.io/ecodive/reference/umap.md) : Uniform
  Manifold Approximation and Projection (UMAP)
- [`pacmap()`](https://cmmr.github.io/ecodive/reference/pacmap.md) :
  Pairwise Controlled Manifold Approximation (PaCMAP)
- [`diffusion_map()`](https://cmmr.github.io/ecodive/reference/diffusion_map.md)
  : Diffusion Map
- [`dbrda()`](https://cmmr.github.io/ecodive/reference/dbrda.md) :
  Distance-based Redundancy Analysis (db-RDA)
- [`capscale()`](https://cmmr.github.io/ecodive/reference/capscale.md) :
  Constrained Analysis of Principal Coordinates (capscale)
- [`rda()`](https://cmmr.github.io/ecodive/reference/rda.md) :
  Redundancy Analysis (RDA)
- [`cca()`](https://cmmr.github.io/ecodive/reference/cca.md) : Canonical
  Correspondence Analysis (CCA)
- [`ca()`](https://cmmr.github.io/ecodive/reference/ca.md) :
  Correspondence Analysis (CA)
- [`pca()`](https://cmmr.github.io/ecodive/reference/pca.md) : Principal
  Component Analysis (PCA)
- [`rpca()`](https://cmmr.github.io/ecodive/reference/rpca.md) : Robust
  Aitchison PCA (RPCA)
- [`rpca_phylo()`](https://cmmr.github.io/ecodive/reference/rpca_phylo.md)
  : Phylogenetic Robust Aitchison PCA
- [`dpcoa()`](https://cmmr.github.io/ecodive/reference/dpcoa.md) :
  Double Principal Coordinate Analysis
- [`envfit()`](https://cmmr.github.io/ecodive/reference/envfit.md) : Fit
  Variables or Taxa onto an Ordination
- [`bioenv()`](https://cmmr.github.io/ecodive/reference/bioenv.md) :
  Best Subset of Environmental Variables (BIOENV)
- [`varpart()`](https://cmmr.github.io/ecodive/reference/varpart.md) :
  Variation Partitioning
- [`forward_select()`](https://cmmr.github.io/ecodive/reference/forward_select.md)
  : Forward Selection of Explanatory Variables
- [`principal_response_curves()`](https://cmmr.github.io/ecodive/reference/principal_response_curves.md)
  : Principal Response Curves (PRC)
- [`procrustes()`](https://cmmr.github.io/ecodive/reference/procrustes.md)
  : Procrustes Rotation of One Ordination onto Another
- [`procrustes_test()`](https://cmmr.github.io/ecodive/reference/procrustes_test.md)
  : Procrustes Randomization Test (PROTEST)
- [`list_dist_ords()`](https://cmmr.github.io/ecodive/reference/dist_ords.md)
  [`match_dist_ord()`](https://cmmr.github.io/ecodive/reference/dist_ords.md)
  : Find and Browse Distance-based Ordination Methods
- [`list_count_ords()`](https://cmmr.github.io/ecodive/reference/count_ords.md)
  [`match_count_ord()`](https://cmmr.github.io/ecodive/reference/count_ords.md)
  : Find and Browse Count Table Ordination Methods

### Supervised

Ordinations that look for the axes that separate known groups. They
always find some, so validate them with a permutation test such as
permanova().

- [`lda()`](https://cmmr.github.io/ecodive/reference/lda.md) : Linear
  Discriminant Analysis (LDA)
- [`capda()`](https://cmmr.github.io/ecodive/reference/capda.md) :
  Discriminant Canonical Analysis of Principal Coordinates (CAP)
- [`plsda()`](https://cmmr.github.io/ecodive/reference/plsda.md) :
  Partial Least Squares Discriminant Analysis (PLS-DA)
- [`oplsda()`](https://cmmr.github.io/ecodive/reference/oplsda.md) :
  Orthogonal Partial Least Squares Discriminant Analysis (OPLS-DA)
- [`splsda()`](https://cmmr.github.io/ecodive/reference/splsda.md) :
  Sparse Partial Least Squares Discriminant Analysis (sPLS-DA)
- [`splsda_tune()`](https://cmmr.github.io/ecodive/reference/splsda_tune.md)
  [`print(`*`<ecodive_splsda_tune>`*`)`](https://cmmr.github.io/ecodive/reference/splsda_tune.md)
  [`plot(`*`<ecodive_splsda_tune>`*`)`](https://cmmr.github.io/ecodive/reference/splsda_tune.md)
  : Choose sPLS-DA's Number of Features and Components by
  Cross-Validation
- [`predict(`*`<ecodive_splsda>`*`)`](https://cmmr.github.io/ecodive/reference/predict.ecodive_splsda.md)
  : Predict the Groups of New Samples from an sPLS-DA

### Multi-omics integration

Several tables measured on the same samples (a microbiome, a metabolome,
a host transcriptome), analysed together. DIABLO’s components separate
known groups and agree across tables; validate them by cross-validation
with diablo_tune().

- [`diablo()`](https://cmmr.github.io/ecodive/reference/diablo.md) :
  DIABLO: Multi-Block Sparse PLS Discriminant Analysis
- [`diablo_tune()`](https://cmmr.github.io/ecodive/reference/diablo_tune.md)
  [`print(`*`<ecodive_diablo_tune>`*`)`](https://cmmr.github.io/ecodive/reference/diablo_tune.md)
  [`plot(`*`<ecodive_diablo_tune>`*`)`](https://cmmr.github.io/ecodive/reference/diablo_tune.md)
  : Choose DIABLO's Numbers of Features and Components by
  Cross-Validation
- [`predict(`*`<ecodive_diablo>`*`)`](https://cmmr.github.io/ecodive/reference/predict.ecodive_diablo.md)
  : Predict the Groups of New Samples from a DIABLO Model
- [`print(`*`<ecodive_diablo>`*`)`](https://cmmr.github.io/ecodive/reference/plot.ecodive_diablo.md)
  [`as.data.frame(`*`<ecodive_diablo>`*`)`](https://cmmr.github.io/ecodive/reference/plot.ecodive_diablo.md)
  [`plot(`*`<ecodive_diablo>`*`)`](https://cmmr.github.io/ecodive/reference/plot.ecodive_diablo.md)
  : Plot a DIABLO Model

## Hypothesis Tests

Test whether sample metadata explain beta diversity distances, or alpha
diversity values. dist_test() runs any test of a distance matrix by
name, and alpha_test() any test of alpha diversity.

- [`dist_test()`](https://cmmr.github.io/ecodive/reference/dist_test.md)
  : Distance Test Wrapper Function
- [`permanova()`](https://cmmr.github.io/ecodive/reference/permanova.md)
  : Permutational Multivariate Analysis of Variance (PERMANOVA)
- [`mantel()`](https://cmmr.github.io/ecodive/reference/mantel.md) :
  Mantel Test
- [`mantel_partial()`](https://cmmr.github.io/ecodive/reference/mantel_partial.md)
  : Partial Mantel Test
- [`mantel_correlogram()`](https://cmmr.github.io/ecodive/reference/mantel_correlogram.md)
  : Mantel Correlogram
- [`mantel_regression()`](https://cmmr.github.io/ecodive/reference/mantel_regression.md)
  : Multiple Regression on Distance Matrices
- [`mirkat()`](https://cmmr.github.io/ecodive/reference/mirkat.md) :
  Microbiome Regression-based Kernel Association Test (MiRKAT)
- [`mrpp()`](https://cmmr.github.io/ecodive/reference/mrpp.md) :
  Multi-Response Permutation Procedure (MRPP)
- [`anosim()`](https://cmmr.github.io/ecodive/reference/anosim.md) :
  Analysis of Similarities (ANOSIM)
- [`permdisp()`](https://cmmr.github.io/ecodive/reference/permdisp.md) :
  Homogeneity of Multivariate Dispersions (PERMDISP)
- [`list_dist_tests()`](https://cmmr.github.io/ecodive/reference/dist_tests.md)
  [`match_dist_test()`](https://cmmr.github.io/ecodive/reference/dist_tests.md)
  : Find and Browse Distance Tests
- [`alpha_test()`](https://cmmr.github.io/ecodive/reference/alpha_test.md)
  : Alpha Diversity Testing
- [`alpha_wilcoxon()`](https://cmmr.github.io/ecodive/reference/alpha_wilcoxon.md)
  [`alpha_ttest()`](https://cmmr.github.io/ecodive/reference/alpha_wilcoxon.md)
  [`alpha_kruskal()`](https://cmmr.github.io/ecodive/reference/alpha_wilcoxon.md)
  [`alpha_lm()`](https://cmmr.github.io/ecodive/reference/alpha_wilcoxon.md)
  [`alpha_cor()`](https://cmmr.github.io/ecodive/reference/alpha_wilcoxon.md)
  : Tests of Alpha Diversity
- [`list_alpha_tests()`](https://cmmr.github.io/ecodive/reference/alpha_tests.md)
  [`match_alpha_test()`](https://cmmr.github.io/ecodive/reference/alpha_tests.md)
  : Find and Browse Alpha Diversity Tests

## Power Analysis

How many samples a study needs, from a pilot study or an effect size.
Power by subsampling a pilot distance matrix for PERMANOVA, in closed
form or by resampling for tests of alpha diversity, and by
Dirichlet-multinomial simulation for mean compositions.

- [`permanova_power()`](https://cmmr.github.io/ecodive/reference/permanova_power.md)
  : Power and Sample Size for PERMANOVA
- [`alpha_power()`](https://cmmr.github.io/ecodive/reference/alpha_power.md)
  : Power and Sample Size for Tests of Alpha Diversity
- [`composition_power()`](https://cmmr.github.io/ecodive/reference/composition_power.md)
  : Power and Sample Size for Comparing Mean Compositions
- [`plot(`*`<ecodive_power>`*`)`](https://cmmr.github.io/ecodive/reference/plot.ecodive_power.md)
  : Plot a Power Curve

## Spatial

Spatial structure among samples from their positions (coordinates,
geographic distances or spatial weights). Moran’s I tests whether a
variable is more alike at nearby sites; Moran’s eigenvector maps turn
positions into spatial variables for constrained ordination and
variation partitioning.

- [`moran_i()`](https://cmmr.github.io/ecodive/reference/moran_i.md) :
  Moran's I Test of Spatial Autocorrelation
- [`dbmem()`](https://cmmr.github.io/ecodive/reference/dbmem.md) :
  Distance-Based Moran's Eigenvector Maps
- [`plot(`*`<ecodive_dbmem>`*`)`](https://cmmr.github.io/ecodive/reference/plot.ecodive_dbmem.md)
  : Plot Moran's eigenvector maps

## Interpreting Differences

Which taxa drive the differences between groups.

- [`simper()`](https://cmmr.github.io/ecodive/reference/simper.md) :
  Similarity Percentages (SIMPER)

## Plotting and Printing

plot() and print() methods for ecodive’s results. They show what a
result already holds, with titles, labels and legends taken from its
attributes; plots use base graphics, and printing shows a preview rather
than every value.

- [`plot(`*`<ecodive_ord>`*`)`](https://cmmr.github.io/ecodive/reference/plot.ecodive_ord.md)
  : Plot an ordination
- [`plot(`*`<ecodive_dist>`*`)`](https://cmmr.github.io/ecodive/reference/plot.ecodive_dist.md)
  : Plot a distance matrix
- [`plot(`*`<ecodive_network>`*`)`](https://cmmr.github.io/ecodive/reference/plot.ecodive_network.md)
  [`plot(`*`<ecodive_network_compare>`*`)`](https://cmmr.github.io/ecodive/reference/plot.ecodive_network.md)
  [`plot(`*`<ecodive_network_diff>`*`)`](https://cmmr.github.io/ecodive/reference/plot.ecodive_network.md)
  : Plot an association network
- [`plot(`*`<ecodive_network_robustness>`*`)`](https://cmmr.github.io/ecodive/reference/plot.ecodive_network_robustness.md)
  [`plot(`*`<ecodive_network_vulnerability>`*`)`](https://cmmr.github.io/ecodive/reference/plot.ecodive_network_robustness.md)
  : Plot network robustness or vulnerability
- [`plot(`*`<ecodive_cohesion>`*`)`](https://cmmr.github.io/ecodive/reference/plot.ecodive_cohesion.md)
  : Plot cohesion
- [`plot(`*`<ecodive_envfit>`*`)`](https://cmmr.github.io/ecodive/reference/plot.ecodive_envfit.md)
  : Plot fitted variables
- [`plot(`*`<ecodive_mirkat>`*`)`](https://cmmr.github.io/ecodive/reference/plot.ecodive_test.md)
  [`plot(`*`<ecodive_nodf_test>`*`)`](https://cmmr.github.io/ecodive/reference/plot.ecodive_test.md)
  [`plot(`*`<ecodive_test>`*`)`](https://cmmr.github.io/ecodive/reference/plot.ecodive_test.md)
  [`plot(`*`<ecodive_mrpp>`*`)`](https://cmmr.github.io/ecodive/reference/plot.ecodive_test.md)
  [`plot(`*`<ecodive_permdisp>`*`)`](https://cmmr.github.io/ecodive/reference/plot.ecodive_test.md)
  [`plot(`*`<ecodive_procrustes_test>`*`)`](https://cmmr.github.io/ecodive/reference/plot.ecodive_test.md)
  : Plot a permutation test
- [`plot(`*`<ecodive_alpha_wilcoxon>`*`)`](https://cmmr.github.io/ecodive/reference/plot.ecodive_alpha_test.md)
  [`plot(`*`<ecodive_alpha_ttest>`*`)`](https://cmmr.github.io/ecodive/reference/plot.ecodive_alpha_test.md)
  [`plot(`*`<ecodive_alpha_kruskal>`*`)`](https://cmmr.github.io/ecodive/reference/plot.ecodive_alpha_test.md)
  [`plot(`*`<ecodive_alpha_lm>`*`)`](https://cmmr.github.io/ecodive/reference/plot.ecodive_alpha_test.md)
  [`plot(`*`<ecodive_alpha_cor>`*`)`](https://cmmr.github.io/ecodive/reference/plot.ecodive_alpha_test.md)
  : Plot an Alpha Diversity Test
- [`plot(`*`<ecodive_simper>`*`)`](https://cmmr.github.io/ecodive/reference/plot.ecodive_simper.md)
  : Plot a SIMPER result
- [`plot(`*`<ecodive_dirmult_ttest>`*`)`](https://cmmr.github.io/ecodive/reference/plot.ecodive_dirmult_ttest.md)
  : Plot a Dirichlet-multinomial t-test
- [`plot(`*`<ecodive_dirmult_lm>`*`)`](https://cmmr.github.io/ecodive/reference/plot.ecodive_dirmult_lm.md)
  : Plot a Dirichlet-multinomial Linear Model
- [`plot(`*`<ecodive_ancom>`*`)`](https://cmmr.github.io/ecodive/reference/plot.ecodive_ancom.md)
  : Plot an ANCOM result
- [`plot(`*`<ecodive_ancombc>`*`)`](https://cmmr.github.io/ecodive/reference/plot.ecodive_ancombc.md)
  [`plot(`*`<ecodive_ancombc_pairwise>`*`)`](https://cmmr.github.io/ecodive/reference/plot.ecodive_ancombc.md)
  [`plot(`*`<ecodive_ancombc_dunnett>`*`)`](https://cmmr.github.io/ecodive/reference/plot.ecodive_ancombc.md)
  [`plot(`*`<ecodive_ancombc_global>`*`)`](https://cmmr.github.io/ecodive/reference/plot.ecodive_ancombc.md)
  [`plot(`*`<ecodive_ancombc_trend>`*`)`](https://cmmr.github.io/ecodive/reference/plot.ecodive_ancombc.md)
  : Plot an ANCOM-BC result
- [`plot(`*`<ecodive_fastancom>`*`)`](https://cmmr.github.io/ecodive/reference/plot.ecodive_fastancom.md)
  : Plot a fastANCOM Result
- [`plot(`*`<ecodive_da_ttest>`*`)`](https://cmmr.github.io/ecodive/reference/plot.ecodive_da_ttest.md)
  [`plot(`*`<ecodive_da_wilcoxon>`*`)`](https://cmmr.github.io/ecodive/reference/plot.ecodive_da_ttest.md)
  [`plot(`*`<ecodive_da_lm>`*`)`](https://cmmr.github.io/ecodive/reference/plot.ecodive_da_ttest.md)
  : Plot a Per-feature Test Result
- [`plot(`*`<ecodive_linda>`*`)`](https://cmmr.github.io/ecodive/reference/plot.ecodive_linda.md)
  : Plot a LinDA Result
- [`plot(`*`<ecodive_deseq2>`*`)`](https://cmmr.github.io/ecodive/reference/plot.ecodive_deseq2.md)
  : Plot a DESeq2 Result
- [`plot(`*`<ecodive_limma_voom>`*`)`](https://cmmr.github.io/ecodive/reference/plot.ecodive_limma_voom.md)
  [`plot(`*`<ecodive_limma>`*`)`](https://cmmr.github.io/ecodive/reference/plot.ecodive_limma_voom.md)
  : Plot a limma or limma-voom Result
- [`plot(`*`<ecodive_edger>`*`)`](https://cmmr.github.io/ecodive/reference/plot.ecodive_edger.md)
  : Plot an edgeR Result
- [`plot(`*`<ecodive_edger_lrt>`*`)`](https://cmmr.github.io/ecodive/reference/plot.ecodive_edger_lrt.md)
  [`plot(`*`<ecodive_edger_exact>`*`)`](https://cmmr.github.io/ecodive/reference/plot.ecodive_edger_lrt.md)
  : Plot an edgeR Likelihood-Ratio or Exact Test Result
- [`plot(`*`<ecodive_metagenomeseq>`*`)`](https://cmmr.github.io/ecodive/reference/plot.ecodive_metagenomeseq.md)
  [`plot(`*`<ecodive_metagenomeseq_zig>`*`)`](https://cmmr.github.io/ecodive/reference/plot.ecodive_metagenomeseq.md)
  : Plot a metagenomeSeq Result
- [`plot(`*`<ecodive_maaslin2>`*`)`](https://cmmr.github.io/ecodive/reference/plot.ecodive_maaslin2.md)
  : Plot a MaAsLin 2 Result
- [`plot(`*`<ecodive_maaslin3>`*`)`](https://cmmr.github.io/ecodive/reference/plot.ecodive_maaslin3.md)
  : Plot a MaAsLin 3 Result
- [`plot(`*`<ecodive_lefse>`*`)`](https://cmmr.github.io/ecodive/reference/plot.ecodive_lefse.md)
  : Plot a LEfSe result
- [`plot(`*`<ecodive_indicator_species>`*`)`](https://cmmr.github.io/ecodive/reference/plot.ecodive_indicator_species.md)
  : Plot an Indicator Species Analysis
- [`plot(`*`<ecodive_da_sensitivity>`*`)`](https://cmmr.github.io/ecodive/reference/plot.ecodive_da_sensitivity.md)
  : Plot a Differential Abundance Sensitivity Analysis
- [`plot(`*`<ecodive_varpart>`*`)`](https://cmmr.github.io/ecodive/reference/plot.ecodive_varpart.md)
  : Plot a variation partitioning
- [`plot(`*`<ecodive_forward_select>`*`)`](https://cmmr.github.io/ecodive/reference/plot.ecodive_forward_select.md)
  : Plot a forward selection
- [`plot(`*`<ecodive_prc>`*`)`](https://cmmr.github.io/ecodive/reference/plot.ecodive_prc.md)
  : Plot principal response curves
- [`plot(`*`<ecodive_bioenv>`*`)`](https://cmmr.github.io/ecodive/reference/plot.ecodive_bioenv.md)
  : Plot a BIO-ENV result
- [`plot(`*`<ecodive_types>`*`)`](https://cmmr.github.io/ecodive/reference/plot.ecodive_types.md)
  : Plot community types
- [`plot(`*`<ecodive_source>`*`)`](https://cmmr.github.io/ecodive/reference/plot.ecodive_source.md)
  : Plot source contributions
- [`plot(`*`<ecodive_rarefaction_curve>`*`)`](https://cmmr.github.io/ecodive/reference/plot.ecodive_rarefaction_curve.md)
  : Plot rarefaction curves
- [`plot(`*`<ecodive_mantel_correlogram>`*`)`](https://cmmr.github.io/ecodive/reference/plot.ecodive_mantel_correlogram.md)
  : Plot a Mantel correlogram
- [`plot(`*`<ecodive_mantel_regression>`*`)`](https://cmmr.github.io/ecodive/reference/plot.ecodive_mantel_regression.md)
  : Plot a multiple regression on distance matrices
- [`plot(`*`<ecodive_log_ratio>`*`)`](https://cmmr.github.io/ecodive/reference/plot.ecodive_log_ratio.md)
  : Plot Log Ratios
- [`plot(`*`<ecodive_variation_array>`*`)`](https://cmmr.github.io/ecodive/reference/plot.ecodive_variation_array.md)
  : Plot a variation array
- [`plot(`*`<ecodive_zero_pattern>`*`)`](https://cmmr.github.io/ecodive/reference/plot.ecodive_zero_pattern.md)
  : Plot zero patterns
- [`ecodive_display`](https://cmmr.github.io/ecodive/reference/ecodive_display.md)
  : Titles of results
- [`print(`*`<ecodive_batch>`*`)`](https://cmmr.github.io/ecodive/reference/print_ecodive.md)
  [`print(`*`<ecodive_types>`*`)`](https://cmmr.github.io/ecodive/reference/print_ecodive.md)
  [`print(`*`<ecodive_dbmem>`*`)`](https://cmmr.github.io/ecodive/reference/print_ecodive.md)
  [`print(`*`<ecodive_hill_standardize>`*`)`](https://cmmr.github.io/ecodive/reference/print_ecodive.md)
  [`print(`*`<ecodive_ord>`*`)`](https://cmmr.github.io/ecodive/reference/print_ecodive.md)
  [`print(`*`<ecodive_dist>`*`)`](https://cmmr.github.io/ecodive/reference/print_ecodive.md)
  [`print(`*`<ecodive_source>`*`)`](https://cmmr.github.io/ecodive/reference/print_ecodive.md)
  : Print ecodive's results

### Compositional displays

Plots drawn straight from a count table, ordered and coloured to be
read; not compositional analyses themselves.

- [`composition_barplot()`](https://cmmr.github.io/ecodive/reference/composition_barplot.md)
  : Composition Barplot
- [`abundance_heatmap()`](https://cmmr.github.io/ecodive/reference/abundance_heatmap.md)
  : Abundance Heatmap
- [`ternary_plot()`](https://cmmr.github.io/ecodive/reference/ternary_plot.md)
  : Ternary Plot
- [`tree_plot()`](https://cmmr.github.io/ecodive/reference/tree_plot.md)
  : Draw a Phylogenetic or Taxonomic Tree with Values on Its Nodes
- [`coda_dendrogram()`](https://cmmr.github.io/ecodive/reference/coda_dendrogram.md)
  : CoDa-Dendrogram

### Shared and core features

Which features most samples, or each group of samples, have in common.

- [`core_features()`](https://cmmr.github.io/ecodive/reference/core_features.md)
  [`core_abundance()`](https://cmmr.github.io/ecodive/reference/core_features.md)
  : Core Features (the Core Microbiome)
- [`plot(`*`<ecodive_core_features>`*`)`](https://cmmr.github.io/ecodive/reference/plot.ecodive_core_features.md)
  : Plot core features
- [`shared_features()`](https://cmmr.github.io/ecodive/reference/shared_features.md)
  : Shared Features of Groups (Venn and UpSet)
- [`plot(`*`<ecodive_shared_features>`*`)`](https://cmmr.github.io/ecodive/reference/plot.ecodive_shared_features.md)
  : Plot shared features

## Utilities & Helpers

Tools for programmatic access, data manipulation, and configuration.

- [`list_metrics()`](https://cmmr.github.io/ecodive/reference/metrics.md)
  [`match_metric()`](https://cmmr.github.io/ecodive/reference/metrics.md)
  : Find and Browse Available Metrics
- [`read_tree()`](https://cmmr.github.io/ecodive/reference/read_tree.md)
  : Read a newick formatted phylogenetic tree.
- [`root_midpoint()`](https://cmmr.github.io/ecodive/reference/root_midpoint.md)
  : Root a phylogenetic tree at its midpoint
- [`rarefy()`](https://cmmr.github.io/ecodive/reference/rarefy.md) :
  Rarefy Observation Counts
- [`beta_div_rarefied()`](https://cmmr.github.io/ecodive/reference/rarefied_diversity.md)
  [`alpha_div_rarefied()`](https://cmmr.github.io/ecodive/reference/rarefied_diversity.md)
  : Diversity Averaged over Repeated Rarefactions
- [`rarefaction_curve()`](https://cmmr.github.io/ecodive/reference/rarefaction_curve.md)
  : Rarefaction Curves
- [`normalize()`](https://cmmr.github.io/ecodive/reference/normalize.md)
  : Normalize a Count Table
- [`n_cpus()`](https://cmmr.github.io/ecodive/reference/n_cpus.md) :
  Number of CPU Cores
- [`blas_threads()`](https://cmmr.github.io/ecodive/reference/blas_threads.md)
  : Threads of the BLAS Library

## Datasets

Example data provided with the package.

- [`ex_counts`](https://cmmr.github.io/ecodive/reference/ex_counts.md) :
  Example counts matrix
- [`ex_tree`](https://cmmr.github.io/ecodive/reference/ex_tree.md) :
  Example phylogenetic tree
