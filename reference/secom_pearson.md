# SECOM: Bias-Corrected Correlations

Estimates the correlations between the features of a count table after
removing the biases that sequencing puts into their abundances, with
SECOM (Lin, Eggesbø & Peddada 2022). `secom_pearson()` and
`secom_spearman()` estimate linear and rank correlations, sparsified by
a cross-validated threshold; `secom_distance()` estimates distance
correlations, which detect any kind of dependence, with permutation
p-values.

## Usage

``` r
secom_pearson(
  counts,
  margin = 1L,
  pseudocount = 0,
  bias_counts = NULL,
  winsorize = c(0.05, 0.95),
  max_bias_corr = 0.5,
  n_thresholds = 100L,
  n_splits = 10L,
  clust = NULL,
  seed = 0L,
  cpus = n_cpus()
)

secom_spearman(
  counts,
  margin = 1L,
  pseudocount = 0,
  bias_counts = NULL,
  winsorize = c(0.05, 0.95),
  max_bias_corr = 0.5,
  n_thresholds = 100L,
  n_splits = 10L,
  clust = NULL,
  seed = 0L,
  cpus = n_cpus()
)

secom_distance(
  counts,
  margin = 1L,
  pseudocount = 0,
  bias_counts = NULL,
  winsorize = c(0.05, 0.95),
  max_bias_corr = 0.5,
  permutations = 1000L,
  clust = NULL,
  seed = 0L,
  cpus = n_cpus()
)
```

## Arguments

- counts:

  A numeric matrix of counts (samples \\\times\\ features), or any of
  the objects listed under **Input Types**. Correlations are taken
  between the **features** (the columns when `margin = 1`), and need at
  least 2 features and 3 samples. Filter rare features and shallow
  samples first (see **Filtering**).

- margin:

  The margin containing samples. `1` if samples are rows, `2` if samples
  are columns. Ignored when `counts` is a special object class (e.g.
  `phyloseq`). Default: `1`

- pseudocount:

  Added to every count of `counts` before the logs are taken. The
  default, `0`, treats zeros as **missing values**, as SECOM does: each
  pair of features is then correlated over the samples where both are
  present. A positive value keeps every sample. The sample biases are
  always estimated with zeros as missing values.

- bias_counts:

  The table to estimate the sample biases from: `NULL` (the default) for
  `counts` itself, or a table of the same samples (matched by name when
  both have names, else in the same order) with other features, read
  with the same `margin`. SECOM's estimate is consistent only with many
  features (more than 50; fewer give a warning), so correlations
  between, say, genera are best corrected with biases estimated from the
  ASVs they were summed from (ANCOMBC's `data`, versus its
  `aggregate_data`).

- winsorize:

  The lower and upper quantiles at which each feature's bias-corrected
  values are clamped before the correlations are taken, to limit the
  influence of outliers. Default `c(0.05, 0.95)`; `c(0, 1)` clamps
  nothing.

- max_bias_corr:

  A pair of features whose values **both** correlate with the sample
  biases by more than this gets correlation 0 and p-value 1: such
  features have very small variances, and their correlation would be an
  artefact of the bias correction. Default `0.5`; `Inf` turns the filter
  off.

- n_thresholds:

  `secom_pearson()` and `secom_spearman()`: how many thresholds the
  cross-validation tries, evenly spaced from 0 to the largest absolute
  correlation below 1. Default `100L`.

- n_splits:

  `secom_pearson()` and `secom_spearman()`: how many random splits of
  the samples the cross-validation averages over. Default `10L`.

- clust:

  Whether and how to cluster the features (rows and columns) of the
  result, as for
  [`vlr()`](https://cmmr.github.io/ecodive/reference/vlr.md) (see
  [`beta_div()`](https://cmmr.github.io/ecodive/reference/beta_div.md)'s
  `clust`). The correlations are clustered as the dissimilarities \\1 -
  r\\.

- seed:

  An integer seed for the cross-validation splits and the permutations.
  The same `seed` gives the same results, for any number of `cpus`.

- cpus:

  How many parallel processing threads should be used. The default,
  [`n_cpus()`](https://cmmr.github.io/ecodive/reference/n_cpus.md), is
  the CPU cores this R process may use, within any limits set on it.
  Results are the same for any `cpus`.

- permutations:

  `secom_distance()`: how many permutations to test each pair's distance
  correlation with; `0L` for no p-values. Default `1000L`. See **Cost**.

## Value

A `dist` object **over the features** (the packed lower triangle, as
[`sparcc()`](https://cmmr.github.io/ecodive/reference/sparcc.md)
returns), labelled with the feature names, of class
`c("ecodive_dist", "dist")`. It holds every pair's correlation
(Pearson's \\r\\, Spearman's \\\rho\\, or the distance correlation, from
0 to 1), unthresholded, with the false-positive filter applied:
ANCOMBC's `corr` or `dcorr`. Pairs with fewer than 2 samples in common
are 0 (p-value 1), pairs with exactly 2 are \\\pm 1\\ (p-value 0, as
ANCOMBC: see the warning about pairs with few samples), and pairs where
a feature is constant on their common samples are `NA` (p-value 1;
distance correlation 0). Besides `dist`'s `Size`, `Labels`, `Diag` and
`Upper`, its attributes are:

- `method`: `"secom_pearson"`, `"secom_spearman"` or `"secom_distance"`.

- `n_samples`: the number of samples.

- `bias`: the estimated sample biases \\\hat{s}\_i\\, named by sample.

- `threshold`: `secom_pearson()` and `secom_spearman()`: the
  cross-validated threshold (ANCOMBC's `thresh_opt`). The sparse
  estimate keeps the correlations **above** it in absolute value, as
  [`assoc_network()`](https://cmmr.github.io/ecodive/reference/assoc_network.md)
  and
  [`assoc_pairs()`](https://cmmr.github.io/ecodive/reference/assoc_pairs.md)
  do by default.

- `thresholds`, `cv_error`: the thresholds tried, and each one's mean
  cross-validation error (ANCOMBC's `thresh_grid` and `cv_error`).

- `p_value`: one p-value per pair, **parallel to the triangle** (same
  length and order: `p_value[k]` belongs to `x[k]`); Pearson's and
  Spearman's from the \\t\\ distribution with \\n\_{ij} - 2\\ degrees of
  freedom, distance correlation's from permutations (absent with
  `permutations = 0`). Not adjusted for testing every pair.

- `n_pairs`: each pair's number of samples in common (where neither is
  missing), parallel to the triangle (ANCOMBC's `mat_cooccur`).
  [`assoc_network_diff()`](https://cmmr.github.io/ecodive/reference/assoc_network_diff.md)
  uses it for Fisher's \\z\\.

- `display`: the title for plots and printing, and the `clust` it was
  made with (see
  [ecodive_display](https://cmmr.github.io/ecodive/reference/ecodive_display.md)).

- `order`: with `clust`, each feature's position in the input.

The correlations are a **similarity** in a `dist` container: they must
not be given as `dm` to an ordination or test.

## Details

**Two biases.** The counts of feature \\j\\ in sample \\i\\ reflect its
absolute abundance \\a\_{ij}\\ times a sampling fraction \\c_i\\ that
differs between samples (the share of the ecosystem that ended up
sequenced), and a sequencing efficiency \\e_j\\ that differs between
features. On the log scale, \\\log O\_{ij} = \log a\_{ij} + \log c_i +
\log e_j\\: the sample bias \\\log c_i\\ is common to every feature of a
sample, so it makes every pair of features look positively correlated
(Lin et al. 2022, Fig. 1), however they are related in the ecosystem.
The feature bias is a constant per feature and drops out when each
feature is centred. SECOM estimates the sample biases, removes them, and
correlates what is left:

1.  Each feature's logs (zeros are missing values) are centred over the
    samples, and \\\hat{s}\_i\\ is a weighted mean of sample \\i\\'s
    centred logs, each feature weighted by the inverse of its variance
    (features with fewer than 2 values, or none that differ, are left
    out). This needs many features, from `bias_counts`.

2.  The bias-corrected abundances are \\\hat{y}\_{ij} = (o\_{ij} -
    \bar{o}\_{\cdot j}) - \hat{s}\_i\\, with \\o =
    \log(\\`counts + pseudocount`\\)\\.

3.  Each feature's \\\hat{y}\\ are winsorised at its `winsorize`
    quantiles (type 7, over its non-missing values).

4.  Each pair is correlated over the samples where both are present, and
    the false-positive filter (`max_bias_corr`, computed on the
    unwinsorised \\\hat{y}\\) is applied.

**Three estimators.** The paper names three; each is a result of these
functions with
[`assoc_network()`](https://cmmr.github.io/ecodive/reference/assoc_network.md)
(or
[`assoc_pairs()`](https://cmmr.github.io/ecodive/reference/assoc_pairs.md))
applied:

- **SECOM (Pearson1)**: `assoc_network(secom_pearson(x))`. Hard
  thresholding: the correlations whose absolute value is above the
  cross-validated `threshold`. The threshold minimises the Frobenius
  distance between the thresholded correlations of a random training set
  of \\n - \lfloor n/\log n \rfloor\\ samples and the correlations of
  the other samples, averaged over `n_splits` splits.

- **SECOM (Pearson2)**:
  `assoc_network(secom_pearson(x), threshold = 0, alpha = 0.005, p_adjust = "none")`.
  The correlations with p-values of at most 0.005 (ANCOMBC's `max_p`).

- **SECOM (Distance)**:
  `assoc_network(secom_distance(x), threshold = 0, alpha = 0.005, p_adjust = "none")`.
  Distance correlation detects any kind of dependence, not only a linear
  one, and is 0 only for independent features (in the population). It is
  never negative.

`secom_spearman()` is Pearson1 and Pearson2 on ranks (the paper's
Theorem 2): each pair's values are ranked over the samples they share.

**Filtering.** SECOM is meant for features that are present in many
samples, and samples with enough reads. ANCOMBC first keeps the features
present in at least half the samples (`prv_cut = 0.5`), then the samples
with at least 1,000 reads over those features (`lib_cut = 1000`); do the
same before calling these functions:

    x <- x[, colMeans(x > 0) >= 0.5, drop = FALSE]
    x <- x[rowSums(x) >= 1000, , drop = FALSE]

A warning is given when a pair of features has fewer than 10 samples in
common, or a feature fewer than 10 non-zero samples: their correlations
are unstable.

## Cost

`secom_pearson()` and `secom_spearman()` correlate every pair once on
all the samples, and twice for each of `n_splits` splits: about \\(2
\times\\ `n_splits` \\+ 1) D^2 n / 2\\ operations for \\D\\ features and
\\n\\ samples (Spearman's take about twice as long: each feature is
sorted once per split, and each pair's ranks are read from those
orders). `secom_distance()` computes each pair's distance covariance,
and again for each permutation, with Huo & Székely's (2016) \\O(m \log
m)\\ algorithm, for \\m\\ samples in common (directly, in \\O(m^2)\\,
when \\m \< 60\\, where that is faster): about \\D^2 / 2 \times\\
`permutations` \\\times\\ \\30 m \log_2 m\\ operations, half a minute on
one thread for 105 features and 188 samples with 1,000 permutations, and
\\O(n)\\ memory per thread. The pairs are spread over `cpus` threads.

## Differences from ANCOMBC

These functions are a port of ANCOMBC's `secom_linear()` and
`secom_dist()` (version 2.4.0), and give the same estimates. The
differences:

- **No filtering:** `prv_cut` and `lib_cut` are not offered; filter
  first (see **Filtering**). Nor are `tax_level` (aggregate the table
  yourself, and give the finer one as `bias_counts`), several ecosystems
  in one call, `soft` thresholding, or the hard threshold and p-value
  cut-off (`thresh_hard`, `max_p`), which are
  [`assoc_network()`](https://cmmr.github.io/ecodive/reference/assoc_network.md)'s
  `threshold` and `alpha`.

- **One function per estimator:** `secom_linear(method = "pearson")` is
  `secom_pearson()`, `method = "spearman"` is `secom_spearman()`, and
  `secom_dist()` is `secom_distance()`. The thresholded and filtered
  matrices (`corr_th`, `corr_fl`, `dcorr_fl`) come from
  [`assoc_network()`](https://cmmr.github.io/ecodive/reference/assoc_network.md)
  (see **Three estimators**).

- **Random draws:** the cross-validation splits and the permutations
  come from ecodive's own random number generator, not R's, so the
  threshold and the distance correlation p-values differ from ANCOMBC's
  by chance (they agree in distribution).

- **Feature order:** ANCOMBC sorts the features by name, and its
  false-positive filter then marks the pairs of the sorted table with
  the flags of the unsorted one, so it filters the wrong pairs when the
  names are not already sorted. ecodive keeps the features in input
  order and filters the right pairs.

- **Co-occurrence:** `n_pairs` counts the samples where neither value is
  missing; ANCOMBC's `mat_cooccur` also leaves out the (very rare)
  values that are exactly 0 after the bias correction and winsorisation.

- **Cross-validation error:** `cv_error` is ANCOMBC 2.4.0's, the
  Frobenius norm. Later versions report half of it; the threshold is the
  same.

- **Undefined values:** a sample with no counts in the features used for
  the biases gets a missing bias (with a warning), and so missing values
  for every feature. When no correlation is below 1 in absolute value,
  the thresholds are all 0 (ANCOMBC stops with an error).

## Same names in other packages

None.

## References

Lin, H., Eggesbø, M., & Peddada, S. D. (2022). Linear and nonlinear
correlation estimators unveil undescribed taxa interactions in
microbiome data. *Nature Communications*, 13, 4946.
[doi:10.1038/s41467-022-32243-x](https://doi.org/10.1038/s41467-022-32243-x)

Székely, G. J., Rizzo, M. L., & Bakirov, N. K. (2007). Measuring and
testing dependence by correlation of distances. *The Annals of
Statistics*, 35, 2769–2794.
[doi:10.1214/009053607000000505](https://doi.org/10.1214/009053607000000505)

Huo, X., & Székely, G. J. (2016). Fast computing for distance
covariance. *Technometrics*, 58, 435–447.
[doi:10.1080/00401706.2015.1054435](https://doi.org/10.1080/00401706.2015.1054435)

## See also

[`feature_assoc()`](https://cmmr.github.io/ecodive/reference/feature_assoc.md),
[`assoc_network()`](https://cmmr.github.io/ecodive/reference/assoc_network.md),
[`assoc_pairs()`](https://cmmr.github.io/ecodive/reference/assoc_pairs.md),
[`sparcc()`](https://cmmr.github.io/ecodive/reference/sparcc.md),
[`ancombc()`](https://cmmr.github.io/ecodive/reference/ancombc.md) (the
same authors' differential abundance test, with the same kind of bias
correction).

## Examples

``` r
    # 50 samples of 60 taxa, sequenced with different sampling fractions.
    # In the ecosystem, OTU1 and OTU2 are positively correlated, OTU3 and
    # OTU4 negatively, and the rest independent.
    set.seed(1)
    abund <- matrix(rnorm(50 * 60), 50, 60)
    abund[, 2] <- abund[, 1] + rnorm(50, sd = 0.5)
    abund[, 4] <- -abund[, 3] + rnorm(50, sd = 0.5)
    frac   <- rnorm(50, sd = 1.5)     # log sampling fractions
    counts <- matrix(
      rpois(3000, exp(abund + frac + 3)), 50, 60,
      dimnames = list(NULL, paste0('OTU', 1:60)) )

    # ANCOMBC's filters: taxa present in at least half the samples, then
    # samples with at least 1,000 reads.
    counts <- counts[, colMeans(counts > 0) >= 0.5]
    counts <- counts[rowSums(counts) >= 1000, ]

    # The sampling fractions make every pair look correlated ...
    raw <- cor(log(counts + 1))
    summary(raw[lower.tri(raw)])
#>    Min. 1st Qu.  Median    Mean 3rd Qu.    Max. 
#> 0.09578 0.42002 0.49486 0.49054 0.56683 0.88070 

    # ... until SECOM removes them.
    r <- secom_pearson(counts)
    r
#> # A dist: 60 features (lower triangle)
#> # SECOM (Pearson)
#>          OTU1      OTU2    OTU3      OTU4    OTU5    OTU6    OTU7   OTU8
#> OTU2   0.741
#> OTU3  -0.0285 -0.0244
#> OTU4  -0.0627 -0.0877   -0.764
#> OTU5  -0.0438  0.0845    0.09   -0.00938
#> OTU6  -0.0516 -0.000368  0.257  -0.342     0.216
#> OTU7   0.152   0.296    -0.0904  0.188     0.151  -0.0702
#> OTU8  -0.173  -0.303     0.142  -0.0959    0.227   0.0701  0.159
#> OTU9  -0.0766 -0.214     0.1     0.1       0.199  -0.22    0.0258 0.142
#> OTU10 -0.418  -0.379     0.155  -0.000486  0.0311 -0.2    -0.175  0.0417
#> OTU11 -0.357  -0.547    -0.0572  0.0217   -0.2     0.105  -0.3    0.222
#> # … 49 more features
#> # … 2 more columns: OTU9, OTU10
#> # Use print(x, n = ...) to see more features
#> # Attributes: method, n_samples, bias, threshold, thresholds, cv_error,
#> #   p_value, n_pairs
    summary(as.vector(r))
#>     Min.  1st Qu.   Median     Mean  3rd Qu.     Max. 
#> -0.76389 -0.12873 -0.01888 -0.01583  0.09797  0.74116 

    # SECOM (Pearson1): the pairs above the cross-validated threshold.
    attr(r, 'threshold')
#> [1] 0.6481467
    assoc_pairs(r)
#> # A data.frame: 2 × 5
#> # SECOM (Pearson): pairs with |r| > 0.6481467
#>   from  to    association  p_value p_adjusted
#>   <chr> <chr>       <dbl>    <dbl>      <dbl>
#> 1 OTU3  OTU4       -0.764 2.41e-08   4.27e-05
#> 2 OTU1  OTU2        0.741 1.03e-07   9.09e-05
#> # Attributes: method, threshold, strict, p_adjust

    # SECOM (Pearson2): the pairs with p <= 0.005.
    assoc_pairs(r, threshold = 0, alpha = 0.005, p_adjust = 'none')
#> # A data.frame: 7 × 5
#> # SECOM (Pearson): pairs with |r| >= 0 and none-adjusted p <= 0.005
#>   from  to    association  p_value p_adjusted
#>   <chr> <chr>       <dbl>    <dbl>      <dbl>
#> 1 OTU3  OTU4       -0.764 2.41e-08   2.41e-08
#> 2 OTU1  OTU2        0.741 1.03e-07   1.03e-07
#> 3 OTU2  OTU11      -0.547 0.000379   0.000379
#> 4 OTU27 OTU36       0.531 0.000605   0.000605
#> 5 OTU11 OTU51       0.5    0.00163    0.00163
#> 6 OTU3  OTU25       0.481  0.00259    0.00259
#> 7 OTU40 OTU50      -0.452  0.00442    0.00442
#> # Attributes: method, threshold, alpha, p_adjust

    # SECOM (Distance), with fewer permutations than the default.
    d <- secom_distance(counts, permutations = 199)
    assoc_pairs(d, threshold = 0, alpha = 0.005, p_adjust = 'none')
#> # A data.frame: 6 × 5
#> # SECOM (distance correlation): pairs with |r| >= 0 and none-adjusted p <= 0.005
#>   from  to    association p_value p_adjusted
#>   <chr> <chr>       <dbl>   <dbl>      <dbl>
#> 1 OTU3  OTU4        0.737   0.005      0.005
#> 2 OTU1  OTU2        0.69    0.005      0.005
#> 3 OTU25 OTU35       0.506   0.005      0.005
#> 4 OTU9  OTU53       0.479   0.005      0.005
#> 5 OTU26 OTU36       0.469   0.005      0.005
#> 6 OTU52 OTU54       0.454   0.005      0.005
#> # Attributes: method, threshold, alpha, p_adjust
```
