# Power and Sample Size for Comparing Mean Compositions

How many samples per group does a study need to show that groups differ
in their mean taxa composition? `composition_power()` simulates studies
of read counts from a Dirichlet-multinomial distribution for each group,
with the mean proportions and overdispersion of a pilot study (or ones
you give), tests each with the generalized Wald-type statistic of La
Rosa et al. (2012), and reports the share that reject: the power. It
ports the power calculation of the HMP package
(`MC.Xmcupo.statistics()`), in parallel C.

## Usage

``` r
composition_power(
  counts = NULL,
  groups = NULL,
  data = NULL,
  pi = NULL,
  theta = NULL,
  depths = NULL,
  sizes = NULL,
  n_draws = 1000L,
  alpha = 0.05,
  df = "hmp",
  margin = 1L,
  conf_level = 0.95,
  seed = 0L,
  cpus = n_cpus()
)
```

## Arguments

- counts:

  The pilot study's counts: a matrix of samples (rows) by taxa, or a
  sparse matrix, phyloseq or rbiom object, as
  [`dirmult_ttest()`](https://cmmr.github.io/ecodive/reference/dirmult_ttest.md)
  takes (see `margin`). Or `NULL`, with `pi` and `theta`.

- groups:

  The pilot's groups: a vector with one value per sample, or the name of
  a column of `data`.

- data:

  Sample metadata, holding the column named in `groups`. Default:
  `NULL`.

- pi:

  Instead of `counts`: each group's mean proportions, a matrix with one
  row per group (row names are the groups' names) and one column per
  taxon. Each row is scaled to sum to 1.

- theta:

  With `pi`: each group's overdispersion, between 0 (a multinomial: no
  more variation between samples than sampling gives) and 1. One value
  for all groups, or one per group.

- depths:

  The number of reads of each simulated sample. One number, or a vector
  that each group's samples cycle through, or a list with such a vector
  per group. Default, with `counts`: each group's pilot depths, in turn.

- sizes:

  The study sizes to evaluate: the number of samples in **each** group
  (a vector), or a matrix with one column per group for unequal designs.
  Default, with `counts`: 10 evenly spaced whole numbers from 2 to twice
  the largest pilot group. Required with `pi`.

- n_draws:

  The number of studies simulated at each size. Default: `1000` (HMP
  suggests at least 1,000).

- alpha:

  The significance level of each simulated study's test. Default:
  `0.05`.

- df:

  The degrees of freedom of the \\\chi^2\\ critical value:

  - `'hmp'` (the default): \\K(J - 1)\\, for \\K\\ groups and \\J\\
    taxa, as HMP's `MC.Xmcupo.statistics()` uses. Conservative: its
    power is lower.

  - `'test'`: \\(K - 1)(J - 1)\\, the test's own (HMP's
    `Xmcupo.sevsample()`).

- margin:

  When `counts` is a matrix: `1` if samples are rows (the default), `2`
  if samples are columns.

- conf_level:

  The confidence level of the interval around each power estimate.
  Default: `0.95`.

- seed:

  An integer seed for the simulation. Default: `0`.

- cpus:

  How many parallel processing threads should be used. The default,
  [`n_cpus()`](https://cmmr.github.io/ecodive/reference/n_cpus.md), is
  the CPU cores this R process may use, within any limits set on it.
  Results are the same for any `cpus`.

## Value

A data frame of class `c("ecodive_power", "data.frame")`, with one row
per study size: `size` (or one `n_<group>` column per group, for unequal
sizes), `n_total`, `power` (the share of studies whose statistic exceeds
the critical value), and Wilson's interval `lower`, `upper`.

Attributes: `method` (`"composition_power"`); `alpha`, `n_draws`, `df`
(the degrees of freedom used) and `conf_level`; the parameters
simulated, `pi` (groups by taxa) and `theta`; and with `counts`, the
pilot's own `statistic` (its \\X\_{mcupo}\\) and `phi` (HMP's modified
Cramér's \\\phi\\, the pilot's effect size, from 0 to 1).

## Details

**Method**

Each group's mean proportions \\\pi_g\\ are its pooled proportions in
the pilot (the sum of each taxon's reads over all reads), and its
overdispersion \\\theta_g\\ is Weir & Hill's moment estimate, as HMP's
`DM.MoM()`. Taxa with no reads in the pilot are left out.

Each simulated sample draws its composition from a Dirichlet
distribution with shape \\\pi_g (1 - \theta_g) / \theta_g\\, then its
reads from a multinomial. For each study, \\\pi_g\\ and \\\theta_g\\ are
estimated again (taxa with no reads in a group get a share \\1 /
(2(N_g + 1))\\, taken evenly from the others, for \\N_g\\ the group's
reads), and \$\$X\_{mcupo} = \sum_g \sum_j \frac{(\hat\pi\_{gj} -
\hat\pi\_{0j})^2}{\hat\pi\_{0j}\\ x_g}\$\$ with \\x_g = (\hat\theta_g
(\sum_i N_i^2 - \sum_i N_i) + \sum_i N_i) / (\sum_i N_i)^2\\ over the
group's samples and \\\hat\pi_0\\ the \\1/x_g\\-weighted mean of the
\\\hat\pi_g\\. The power is the share of studies with \\X\_{mcupo}\\
above the \\1 - \alpha\\ quantile of \\\chi^2\_{df}\\, with Wilson's
interval at `conf_level`.

**Reading the result**

A pilot whose groups differ little has a small `phi`, and needs many
samples. Power from a pilot is optimistic, as its differences are
estimated with error. The simulation assumes each group's samples follow
one Dirichlet-multinomial: real communities that form clusters vary
more, which this power doesn't account for.

**Reproducibility**

Each simulated study has a random number stream of its own, seeded from
`seed` and the study's number, so results are identical from run to run
and for any number of `cpus`;
[`set.seed()`](https://rdrr.io/r/base/Random.html) has no effect.

**Differences from HMP**

- HMP returns \\(\\\\X \> q\\ + 1) / (numMC + 1)\\ and calls it a
  p-value; `composition_power()` returns the share \\\\\\X \> q\\ /
  n\\draws\\, with an interval, at each of `sizes`.

- HMP takes the parameters and the depths of every sample;
  `composition_power()` also estimates them from pilot counts.

- `df = 'test'` uses the test's own degrees of freedom, which HMP's
  power calculation doesn't.

- \\\theta = 0\\ simulates a multinomial (HMP divides by 0); a negative
  pilot estimate (less variation than a multinomial) is set to 0, with a
  warning.

- The random draws differ from HMP's (which uses R's generator), so the
  power agrees with HMP's only up to Monte Carlo error.

## References

La Rosa, P. S., Brooks, J. P., Deych, E., Boone, E. L., Edwards, D. J.,
Wang, Q., Sodergren, E., Weinstock, G., & Shannon, W. D. (2012).
Hypothesis testing and power calculations for taxonomic-based human
microbiome data. *PLoS ONE*, 7, e52078.
[doi:10.1371/journal.pone.0052078](https://doi.org/10.1371/journal.pone.0052078)

Weir, B. S., & Hill, W. G. (2002). Estimating F-statistics. *Annual
Review of Genetics*, 36, 721-750.
[doi:10.1146/annurev.genet.36.050802.090940](https://doi.org/10.1146/annurev.genet.36.050802.090940)

## See also

[`permanova_power()`](https://cmmr.github.io/ecodive/reference/permanova_power.md),
[`alpha_power()`](https://cmmr.github.io/ecodive/reference/alpha_power.md),
[`plot.ecodive_power()`](https://cmmr.github.io/ecodive/reference/plot.ecodive_power.md)

## Examples

``` r
    # A pilot study: 8 samples in each of two groups, 10 taxa.
    set.seed(1)
    counts <- matrix(rpois(16 * 10, 50), 16, 10)
    counts[9:16, 1:2] <- counts[9:16, 1:2] + 15
    grp <- rep(c('A', 'B'), each = 8)

    pwr <- composition_power(counts, grp, sizes = c(2, 4, 6, 8), n_draws = 200)
#> Warning: Groups 'A', 'B' vary less than a multinomial (theta estimated below 0): simulated with theta = 0.
    pwr
#> # A data.frame: 4 × 5
#> # Power of Dirichlet-Multinomial Mean Composition Test (alpha = 0.05; pilot modified Cramer's phi = 0.0387)
#>    size n_total power  lower  upper
#>   <int>   <int> <dbl>  <dbl>  <dbl>
#> 1     2       4 0.06  0.0347 0.102
#> 2     4       8 0.05  0.0274 0.0896
#> 3     6      12 0.095 0.0617 0.144
#> 4     8      16 0.23  0.177  0.293
#> # Attributes: method, alpha, n_draws, df, conf_level, pi, theta, statistic,
#> #   phi
    plot(pwr)


    # From given parameters, as HMP's MC.Xmcupo.statistics().
    pi <- rbind(A = c(0.4, 0.3, 0.2, 0.1), B = c(0.3, 0.3, 0.2, 0.2))
    composition_power(pi = pi, theta = 0.01, depths = 1000,
                      sizes = c(5, 10, 20), n_draws = 200)
#> # A data.frame: 3 × 5
#> # Power of Dirichlet-Multinomial Mean Composition Test (alpha = 0.05)
#>    size n_total power lower upper
#>   <int>   <int> <dbl> <dbl> <dbl>
#> 1     5      10  0.93 0.886 0.958
#> 2    10      20  1    0.981 1
#> 3    20      40  1    0.981 1
#> # Attributes: method, alpha, n_draws, df, conf_level, pi, theta
```
