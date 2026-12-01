# Power and Sample Size for PERMANOVA

How many subjects per group does a study need for PERMANOVA to detect
the differences seen in a pilot study? `permanova_power()` draws studies
of each size from a pilot distance matrix with known groups, runs a
PERMANOVA on each, and reports the share of them that are significant:
the power at that size (Kelly et al. 2015). It does this in parallel C,
with
[`permanova()`](https://cmmr.github.io/ecodive/reference/permanova.md)'s
own kernel.

## Usage

``` r
permanova_power(
  dm,
  groups,
  data = NULL,
  sizes = NULL,
  n_draws = 500L,
  alpha = 0.05,
  permutations = 999L,
  replace = FALSE,
  conf_level = 0.95,
  seed = 0L,
  cpus = n_cpus()
)
```

## Arguments

- dm:

  A `dist` object, such as from
  [`beta_div()`](https://cmmr.github.io/ecodive/reference/beta_div.md)
  or [`bray()`](https://cmmr.github.io/ecodive/reference/bray.md), or a
  symmetric numeric matrix of distances. Must not contain `NA`s or
  negative values. Alternatively, as in
  [`vegan::adonis2()`](https://vegandevs.github.io/vegan/reference/adonis.html),
  a formula with the distances on its left-hand side and the terms to
  test on its right, such as `dm ~ treatment`, in place of `dm` and
  `formula`; the metadata may then be given second, as in
  `permanova(dm ~ treatment, meta)`.

- groups:

  The groups of the pilot study: a vector or factor with one value per
  sample, or the name of a column of `data`. Categories (factor,
  character, or logical).

- data:

  Sample metadata: a data frame with one row per sample, holding the
  columns named in `groups`, `formula`, or `strata`. Rows are matched to
  the samples in `dm` by row name, and rows for other samples are
  ignored; without row names, they must be in the same order as `dm`.
  Default: `NULL`.

- sizes:

  The study sizes to evaluate: the number of subjects drawn from
  **each** group. A vector of whole numbers gives the same number in
  every group; a matrix with one column per group (named by the groups'
  levels, or in their order) gives unequal designs, one row per study
  size. Default: 10 evenly spaced whole numbers from 3 to the size of
  the smallest group (twice that with `replace = TRUE`).

- n_draws:

  The number of studies drawn at each size. Default: `500`.

- alpha:

  The significance level: a study is significant when its PERMANOVA
  p-value is below `alpha`. Default: `0.05`.

- permutations:

  The number of permutations of each study's PERMANOVA. Default: `999`.
  199 are usually enough for `alpha = 0.05`, and five times faster.

- replace:

  How subjects are drawn from each pilot group:

  - `FALSE` (the default): without replacement, as scikit-bio's
    `subsample_power()`. A size can't exceed its group.

  - `TRUE`: with replacement, a bootstrap, as micropower's `bootDM()`. A
    subject drawn twice is at distance 0 from its copy, which makes
    groups look tighter than they are, so power is overestimated.

- conf_level:

  The confidence level of the interval around each power estimate.
  Default: `0.95`.

- seed:

  An integer seed for the draws and the permutations. Default: `0`.

- cpus:

  How many parallel processing threads should be used. The default,
  [`n_cpus()`](https://cmmr.github.io/ecodive/reference/n_cpus.md), is
  the CPU cores this R process may use, within any limits set on it.
  Results are the same for any `cpus`.

## Value

A data frame of class `c("ecodive_power", "data.frame")`, with one row
per study size:

- `size`: The subjects per group; with unequal sizes, one column
  `n_<group>` per group instead.

- `n_total`: The subjects in all.

- `power`: The share of the studies with a p-value below `alpha`.

- `lower`, `upper`: Wilson's interval for the power, at `conf_level`.

- `statistic`, `r_squared`, `omega_squared`: The mean pseudo-\\F\\,
  \\R^2\\ and \\\omega^2\\ of the studies.

Attributes: `method` (`"permanova_power"`); `alpha`, `n_draws`,
`permutations`, `replace` and `conf_level`, which qualify the power; and
the pilot's own `statistic` (pseudo-\\F\\), `r_squared` and
`omega_squared`.

## Details

**Method**

At each size, `n_draws` studies are drawn from the pilot: `sizes`
subjects from each group, without replacement (or with it, for
`replace = TRUE`). Each study's distances are those of its subjects in
`dm`. A one-way PERMANOVA of each study gives a p-value from
`permutations` permutations, \\(1 + \\\\F\_{perm} \ge F\\) / (1 +
permutations)\\, exactly as
[`permanova()`](https://cmmr.github.io/ecodive/reference/permanova.md)
computes it. The power is the share of the studies with \\p \< \alpha\\
(scikit-bio's strict inequality), with Wilson's score interval at
`conf_level`.

**The pilot's effect size**

The attributes give the effect the pilot shows: its pseudo-\\F\\, its
\\R^2\\ (the share of the total sum of squares between groups), and
Kelly et al.'s \\\omega^2\\, which corrects \\R^2\\ for the
between-group variation expected by chance: \$\$\omega^2 = \frac{SS_A -
(a - 1) SS_W / (N - a)}{SS_T + SS_W / (N - a)}\$\$ with \\SS_T =
\frac{1}{N}\sum\_{i\<j} d\_{ij}^2\\, \\SS_W = \sum_g
\frac{1}{n_g}\sum\_{i\<j \in g} d\_{ij}^2\\, \\SS_A = SS_T - SS_W\\,
\\a\\ groups and \\N\\ subjects. The mean \\\omega^2\\ of the drawn
studies, in the result, is close to the pilot's.

**Reading the curve**

Power rises with the study size, towards 1 when the groups differ and
staying at about `alpha` when they don't. The smallest size whose power
reaches the target (often 0.8) is the size to plan for. Power from a
pilot is optimistic: the pilot's effect is estimated with error, and a
pilot chosen because it looked promising overstates it. Planning for a
somewhat larger study than the curve suggests is prudent, all the more
when the pilot is small. Sizes larger than the pilot's groups need
`replace = TRUE`, whose power is inflated further by the duplicated
subjects (IMPACTT investigators 2022).

**Speed**

The work is about `n_draws * (permutations + 1) * n_total^2 / 2` for
each size: 10 sizes of up to 60 subjects, with 500 draws and 999
permutations, is about \\10^{10}\\ steps. Each study's PERMANOVA runs on
one thread; studies run in parallel.

**Reproducibility**

Each study draws its subjects and its permutations from a random number
stream of its own, seeded from `seed` and the study's number, so results
are identical from run to run and for any number of `cpus`, and
[`set.seed()`](https://rdrr.io/r/base/Random.html) has no effect.

**Differences from scikit-bio and micropower**

- scikit-bio's `subsample_power()` repeats `num_iter` draws `num_runs`
  times and reports the spread over the runs (`confidence_bound()`).
  `permanova_power()` makes one run of `n_draws` draws and gives
  Wilson's interval for it. The studies' p-values are not kept.

- scikit-bio's grid of sizes,
  `np.arange(min_counts, max_counts, counts_interval)`, leaves out its
  upper end; the default `sizes` includes it.

- micropower's `bootPower()` draws with replacement (`replace = TRUE`
  here) from simulated distance matrices; simulating distance matrices
  without a pilot is not offered (yet).

- The random draws differ from both packages', so the power agrees with
  theirs only up to Monte Carlo error.

## References

Kelly, B. J., Gross, R., Bittinger, K., Sherrill-Mix, S., Lewis, J. D.,
Collman, R. G., Bushman, F. D., & Li, H. (2015). Power and sample-size
estimation for microbiome studies using pairwise distances and
PERMANOVA. *Bioinformatics*, 31, 2461-2468.
[doi:10.1093/bioinformatics/btv183](https://doi.org/10.1093/bioinformatics/btv183)

IMPACTT investigators (2022). Beta-diversity distance matrices for
microbiome sample size and power calculations: how to obtain good
estimates. *Computational and Structural Biotechnology Journal*, 20,
2259-2267.
[doi:10.1016/j.csbj.2022.04.032](https://doi.org/10.1016/j.csbj.2022.04.032)

## See also

[`permanova()`](https://cmmr.github.io/ecodive/reference/permanova.md),
[`alpha_power()`](https://cmmr.github.io/ecodive/reference/alpha_power.md),
[`composition_power()`](https://cmmr.github.io/ecodive/reference/composition_power.md),
[`plot.ecodive_power()`](https://cmmr.github.io/ecodive/reference/plot.ecodive_power.md)

## Examples

``` r
    # A pilot study: 12 samples in each of two groups, with a modest
    # difference in their first five genera.
    set.seed(1)
    counts <- matrix(rpois(24 * 20, 10), 24, 20)
    counts[13:24, 1:5] <- counts[13:24, 1:5] + 4
    dm  <- bray(counts)
    grp <- rep(c('control', 'treated'), each = 12)

    # Power at 3 to 12 subjects per group (few draws, for speed).
    pwr <- permanova_power(dm, grp, n_draws = 50, permutations = 199)
    pwr
#> # A data.frame: 9 × 8
#> # PERMANOVA Power of Bray-Curtis Dissimilarity (alpha = 0.05; pilot omega^2 = 0.0702)
#>    size n_total power lower  upper statistic r_squared omega_squared
#>   <int>   <int> <dbl> <dbl>  <dbl>     <dbl>     <dbl>         <dbl>
#> 1     3       6  0    0     0.0713      1.45     0.259        0.0631
#> 2     4       8  0.24 0.143 0.374       1.53     0.201        0.0598
#> 3     5      10  0.28 0.175 0.417       1.75     0.178        0.0683
#> 4     6      12  0.44 0.312 0.577       1.85     0.155        0.0652
#> 5     7      14  0.62 0.482 0.741       1.92     0.137        0.0607
#> 6     8      16  0.9  0.786 0.957       2.24     0.137        0.0714
#> 7     9      18  0.92 0.812 0.968       2.25     0.123        0.0646
#> 8    10      20  1    0.929 1           2.51     0.122        0.07
#> 9    11      22  1    0.929 1           2.64     0.117        0.0694
#> # Attributes: method, alpha, n_draws, permutations, replace, conf_level,
#> #   statistic, r_squared, omega_squared
    plot(pwr)


    # Unequal groups: twice as many treated as control subjects.
    sizes <- cbind(control = 3:6, treated = 2 * (3:6))
    permanova_power(dm, grp, sizes = sizes, n_draws = 50, permutations = 199)
#> # A data.frame: 4 × 9
#> # PERMANOVA Power of Bray-Curtis Dissimilarity (alpha = 0.05; pilot omega^2 = 0.0702)
#>   n_control n_treated n_total power lower upper statistic r_squared
#>       <int>     <int>   <int> <dbl> <dbl> <dbl>     <dbl>     <dbl>
#> 1         3         6       9  0.36 0.241 0.499      1.73     0.195
#> 2         4         8      12  0.6  0.462 0.724      2.02     0.166
#> 3         5        10      15  0.84 0.715 0.917      2.21     0.144
#> 4         6        12      18  1    0.929 1          2.38     0.129
#> # … 1 more column: omega_squared <dbl>
#> # Attributes: method, alpha, n_draws, permutations, replace, conf_level,
#> #   statistic, r_squared, omega_squared
```
