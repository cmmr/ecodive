# Interpolated and extrapolated Hill numbers

Diversity grows with sequencing depth, so samples of unequal depth can't
be compared directly. `hill_extrapolation()` gives each sample's Hill
numbers of order \\q = 0, 1, 2\\ (richness, Shannon diversity and
Simpson diversity) at a range of depths, by **rarefaction**
(interpolation) below the sample's size and **extrapolation** above it,
with the **sample coverage** at each depth and the **asymptotic**
estimates (Chao et al. 2014), as `iNEXT::iNEXT()` does.
`hill_standardize()` gives the Hill numbers of every sample at one
common depth or, by default, one common coverage (as
`iNEXT::estimateD()`): values that can be compared, and tested with
[`alpha_test()`](https://cmmr.github.io/ecodive/reference/alpha_test.md).

## Usage

``` r
hill_extrapolation(
  counts,
  q = c(0, 1, 2),
  incidence = FALSE,
  groups = NULL,
  data = NULL,
  depths = NULL,
  max_depth = NULL,
  n_depths = 40L,
  n_boot = 50L,
  conf_level = 0.95,
  margin = 1L,
  seed = 0L,
  cpus = n_cpus()
)

hill_standardize(
  counts,
  q = c(0, 1, 2),
  incidence = FALSE,
  groups = NULL,
  data = NULL,
  coverage = NULL,
  depth = NULL,
  n_boot = 50L,
  conf_level = 0.95,
  margin = 1L,
  seed = 0L,
  cpus = n_cpus()
)
```

## Arguments

- counts:

  A count table (samples \\\times\\ features) of whole numbers; see
  **Input Types**. Each sample is one assemblage. With
  `incidence = TRUE`, any non-negative numbers: only whether a value is
  above 0 matters.

- q:

  The orders of the Hill numbers: any of `0` (richness), `1` (Shannon
  diversity) and `2` (Simpson diversity). Default: `c(0, 1, 2)`. Shannon
  diversity costs the most.

- incidence:

  `FALSE` (the default) for abundance data, each sample's observations;
  `TRUE` for incidence data, each group of samples one assemblage and
  its samples the sampling units (see "Incidence data").

- groups:

  With `incidence = TRUE`: each sample's group, the assemblages. The
  name of a column of `data`, or a vector with one value per sample
  (matched by name when both are named). Samples whose group is `NA` are
  left out. Default: `NULL`, all samples in one group (`"all"`).

- data:

  A data frame of sample metadata (matched to the samples by row name,
  else in order), when `groups` names one of its columns.

- depths:

  The depths to compute the curves at, for every sample: whole numbers
  of at least 1 (numbers of samples, with `incidence = TRUE`). Each
  sample's own size is added. Default: `NULL`, `n_depths` depths from 1
  to `max_depth` (see "The depths").

- max_depth:

  The largest depth: `NULL` (the default) for twice each sample's size,
  or a whole number for the same for all samples. With `depths`, larger
  depths are dropped.

- n_depths:

  The number of depths in the default grid, a whole number of at
  least 2. Default: `40`.

- n_boot:

  The number of bootstrap replicates for the standard errors and
  intervals, a whole number; `0` for none. Default: `50`.

- conf_level:

  The confidence level of the intervals, between 0 and 1. Default:
  `0.95`.

- margin:

  The margin containing samples. `1` if samples are rows, `2` if samples
  are columns. Ignored when `counts` is a special object class (e.g.
  `phyloseq`). Default: `1`

- seed:

  An integer seed for the bootstrap. Default: `0`.

- cpus:

  How many parallel processing threads should be used. The default,
  [`n_cpus()`](https://cmmr.github.io/ecodive/reference/n_cpus.md), is
  the CPU cores this R process may use, within any limits set on it.
  Results are the same for any `cpus`.

- coverage:

  The sample coverage to compare the samples at, a number in (0, 1\]. At
  most one of `coverage` and `depth`; with neither, the smallest
  coverage among the samples extrapolated to twice their size (iNEXT's
  default for `base = "coverage"`). A coverage of 1 gives the
  asymptotes.

- depth:

  The depth (number of observations; with `incidence = TRUE`, of
  samples) to compare the samples at instead, a whole number of at least
  1.

## Value

`hill_extrapolation()`: a list of class `ecodive_hill_extrapolation`, of
four data frames, with attributes `conf_level`, `n_boot` and `incidence`
(`TRUE` or `FALSE`):

- `size`: the curves by depth (iNEXT's `size_based`), with columns
  `sample`, `q`, `depth`, `method` (`"rarefaction"`, `"observed"` or
  `"extrapolation"`), `estimate`, `lower`, `upper`, `coverage`,
  `coverage_lower` and `coverage_upper`. Ordered by sample, `q` and
  depth.

- `coverage`: the same curves by coverage (iNEXT's `coverage_based`):
  columns `sample`, `q`, `coverage`, `depth`, `method`, `estimate`,
  `lower` and `upper`. Each row has a `size` row's coverage, at the
  smallest depth that reaches it (coverage can be flat over a range of
  depths, which then gives one row); its interval is at that fixed
  coverage.

- `asymptotic`: columns `sample`, `q`, `observed`, `estimate`, `se`,
  `lower` and `upper` (iNEXT's `AsyEst`).

- `info`: columns `sample`, `n` (the size), `s_obs` (the richness),
  `coverage` (at the sample's size), and `f1` to `f10`, the numbers of
  features seen once to ten times (iNEXT's `DataInfo`).

Without bootstrap (`n_boot` of 0 or 1), the interval and `se` columns
are `NA`. An empty sample has no rows in `size` and `coverage`, and
`NA`s in `asymptotic` and `info` (with a warning).

With `incidence = TRUE`, the rows are by group: column `sample` is
`group` and `depth` is `units` (the number of samples), and `info` has
columns `group`, `units` (\\T\\), `incidences` (\\U\\), `s_obs`,
`coverage` and `Q1` to `Q10`, the numbers of features found in one to
ten samples (iNEXT's `DataInfo` for incidence data).

`hill_standardize()`: a numeric matrix with one row per sample and one
column per order (`q0`, `q1`, `q2`), of class `ecodive_hill_standardize`
(it prints a preview; [`unclass()`](https://rdrr.io/r/base/class.html)
gives the plain matrix), with attributes:

- `lower`, `upper`: matrices of the interval limits (only with
  `n_boot > 1`).

- With `incidence = TRUE`, the rows are groups, and the attribute
  `units` (each group's number of samples there) replaces `depth`, and
  `base` is `"units"` instead of `"depth"`.

- `depth`, `coverage`: each sample's depth and coverage there (one of
  them is the common level; the depth can be fractional at a fixed
  coverage, and `Inf` at coverage 1).

- `method`: each sample's `"rarefaction"`, `"observed"` or
  `"extrapolation"`.

- `level` and `base` (`"coverage"` or `"depth"`): what was held equal.

- `conf_level`, and `incidence` (`TRUE` or `FALSE`).

## Details

With `incidence = TRUE`, the same is done for **incidence data**: each
group of samples (`groups`) is one assemblage, its samples are the
sampling units, and only which features each sample holds matters (see
"Incidence data").

## Rarefaction, extrapolation and coverage

For a sample of \\n\\ observations with \\f_k\\ features seen \\k\\
times:

- **Rarefaction** to \\m \< n\\: the expected Hill number of a random
  subsample of \\m\\ of the observations (Chao et al. 2014, Table 1):
  richness \\S\_{obs} - \sum_i \binom{n - X_i}{m} / \binom{n}{m}\\ (as
  [`rarefaction_curve()`](https://cmmr.github.io/ecodive/reference/rarefaction_curve.md)),
  Shannon diversity from the expected frequency counts of the subsample,
  and Simpson diversity \\1 / \[1/m + (m-1)/m \sum_i X_i (X_i - 1) / (n
  (n - 1))\]\\.

- **Extrapolation** to \\n + m^\*\\: richness \\S\_{obs} + \hat f_0
  \[1 - (1 - f_1 / (n \hat f_0 + f_1))^{m^\*}\]\\, with Chao1's \\\hat
  f_0\\; Shannon diversity \\D\_{obs} + (\hat D - D\_{obs}) \[1 - (1 -
  \hat\beta)^{m^\*}\]\\ (Chao et al. 2023, Table 2), from the observed
  and asymptotic \\\hat D\\, with \\\hat\beta = (D\_{obs} - D(n - 1)) /
  (\hat D - D(n - 1))\\, so that the curve passes through the rarefied
  value at \\n - 1\\ (for richness, this \\\hat\beta\\ is \\f_1 / (n
  \hat f_0 + f_1)\\); Simpson diversity as for rarefaction, with \\n +
  m^\*\\ for \\m\\.

- **Sample coverage**, the share of the community's individuals that
  belong to features seen in a sample of that depth (Chao & Jost 2012),
  by its rarefied and extrapolated estimates, with Chao et al.'s (2014,
  Eq. 12) estimate at \\n\\.

- **Asymptotes**, the estimates for a complete sample: Chao1 (bias
  corrected), \\\exp(\hat H)\\, and \\n (n - 1) / \sum_i X_i (X_i -
  1)\\.

Between two whole depths (when a coverage level falls between them),
every value is the straight line between its values at those depths, as
in iNEXT.

**Reliability:** richness can be extrapolated reliably to about twice
the sample's size; Shannon and Simpson diversity, if the data aren't too
sparse, to their asymptotes (Chao et al. 2014). `max_depth` beyond twice
a sample's size is allowed, but read richness there with care.

## Incidence data

With `incidence = TRUE`, each group of samples is one assemblage, and
its samples are **sampling units**, scored only for which features they
hold (iNEXT's `datatype = "incidence_raw"`; Chao et al. 2014, Colwell et
al. 2012). This estimates the **gamma diversity** of a body site,
treatment arm or habitat, and asks whether enough subjects were sampled:
how many features the group's population holds, compared between groups
at an equal number of samples or an equal coverage. Read depth enters
only through detection.

For a group of \\T\\ samples in which feature \\i\\ is found in \\Y_i\\
(its incidence frequency), with \\U = \sum_i Y_i\\ incidences and
\\Q_k\\ features found in \\k\\ samples, every estimate above holds with
\\T\\ for the number of observations \\n\\ and the \\Y_i\\ for the
counts, except that diversity is of the **relative incidences** \\Y_i /
U\\:

- Rarefaction to \\t \< T\\ samples: richness \\S\_{obs} - \sum_i
  \binom{T - Y_i}{t} / \binom{T}{t}\\ (as
  [`species_accumulation()`](https://cmmr.github.io/ecodive/reference/species_accumulation.md)'s
  exact curve), and Shannon and Simpson diversity of the expected
  incidence counts of \\t\\ samples, whose total is \\tU/T\\.

- Extrapolation to \\T + t^\*\\ samples: as above, with Chao2's \\\hat
  Q_0 = \frac{T - 1}{T} Q_1^2 / (2 Q_2)\\ for Chao1's \\\hat f_0\\.

- **Sample coverage** is the share of the assemblage's incidences that
  belong to features found in \\t\\ samples: \\1 - \frac{Q_1}{U}
  \frac{(T - 1) Q_1}{(T - 1) Q_1 + 2 Q_2}\\ at \\T\\.

- Asymptotes: Chao2 (as
  [`species_pool()`](https://cmmr.github.io/ecodive/reference/species_pool.md)'s),
  the entropy estimator of Chao et al. (2014, Appendix H) and \\(1 -
  1/T) U^2 / \sum_i Y_i (Y_i - 1)\\.

The bootstrap draws each feature's incidence frequency independently,
\\Y_i^\* \sim \text{Binomial}(T, \hat\pi_i)\\, from the observed
features' incidence probabilities, adjusted for coverage, and Chao2's
undetected ones (a replicate with no incidences at all counts as no
diversity and no coverage).

The depth arguments (`depths`, `max_depth`, `n_depths`, `depth`) count
samples here, and richness can be extrapolated reliably to about twice
the group's number of samples. An empty sample in a group is a sampling
unit with no incidences; a group of one sample gives only its observed
values, and a group with no incidences none (each with a warning).
Samples whose group is `NA` are left out.

## Equal depth or equal coverage

Comparing samples at an equal **depth** says how diverse equally large
samples would be; comparing them at an equal **coverage** compares
equally *complete* samples, which Chao & Jost (2012) recommend: a more
diverse community needs more observations to reach the same coverage,
and comparing at equal depth understates its difference from a less
diverse one. `hill_standardize()` uses coverage unless you give `depth`;
its default coverage, the smallest among the samples extrapolated to
twice their size, is as far as every sample can be extrapolated
reliably.

## Confidence intervals

With `n_boot > 0`, each estimate gets a bootstrap standard error and the
interval estimate \\\pm z\_{(1 + \text{conf\\level})/2}\\ SE (Chao et
al. 2014, Appendix G): `n_boot` times, a sample of the same size is
drawn from the estimated community (the observed features, with their
relative abundances adjusted for coverage, plus Chao1's undetected
ones), and every estimate is recomputed from it. At a fixed coverage,
each bootstrap sample's own depth for that coverage is used. Lower
limits stop at 0 (and the asymptotic richness's at the observed
richness), and coverage limits at 0 and 1, as in iNEXT.

Replicate \\b\\ of sample \\i\\ has its own random stream, from `seed`,
so the results are the same for any `cpus`. The cost grows with
`n_boot + 1` and with the number of depths (`n_depths`): set
`n_boot = 0` for estimates alone.

## Differences from iNEXT

- **The estimates** equal iNEXT 3.0.2's to rounding, including Shannon
  diversity beyond the sample's size, which iNEXT 3 (and ecodive) take
  from Chao et al. (2023) rather than Chao et al.'s (2014) Eq. 10c.

- **The bootstrap** draws from ecodive's own random streams, so standard
  errors and intervals agree with iNEXT's only within Monte Carlo error.
  The asymptotes' intervals use the same `n_boot` replicates as the
  curves; iNEXT's always use 100 (whatever `nboot`).

- **Coverage-based depths** are found exactly; iNEXT finds them by a
  numerical search, which leaves its depths (and its estimates there)
  off by about \\10^{-5}\\. Where coverage is flat over a range of
  depths, ecodive takes the smallest, and gives one row; iNEXT's search
  lands anywhere in the range, and repeats the row.

- With `depths`, each sample's own size is added (iNEXT also adds \\n -
  1\\ and \\n + 1\\). With `n_depths` below 4, iNEXT's grid differs.

- \\q \in \\0, 1, 2\\\\, and the results' shapes (below).
  `hill_standardize()` holds coverage equal by default; `estimateD()`
  holds depth equal (`base = "size"`).

- **Incidence data** come as the samples \\\times\\ features table and
  `groups`, not as iNEXT's `incidence_freq` vectors or `incidence_raw`
  matrices; the tables' columns are named `group` and `units`, where
  iNEXT has `Assemblage` and `t`. iNEXT's Simpson asymptote for
  incidence data comes from a numerical evaluation, up to about \\2
  \times 10^{-7}\\ off the closed form ecodive uses, and is a large
  finite number where ecodive's is `Inf` (every feature in one sample).
  iNEXT stops with an error for groups of one or two samples; ecodive
  gives the observed values of one sample, and every estimate for two.

## Same names in other packages

None. The same estimates: `iNEXT::iNEXT()`, `iNEXT::estimateD()`,
`iNEXT::DataInfo()`, `iNEXT::ChaoRichness()`, `iNEXT::ChaoShannon()` and
`iNEXT::ChaoSimpson()`.

## The depths

With `depths = NULL`, each sample of size \\n\\ with endpoint \\M\\
(`max_depth`, else \\2n\\) gets iNEXT's grid of \\K\\ = `n_depths`
knots: if \\M \> n\\, \\\lfloor K/2 \rfloor - 1\\ depths evenly from 1
to \\n - 1\\, then \\n\\, then \\\lfloor K/2 \rfloor\\ from \\n + 1\\ to
\\M\\; else \\K\\ from 1 to \\M\\. Each is rounded down, and duplicates
dropped.

## References

Chao, A., Gotelli, N. J., Hsieh, T. C., Sander, E. L., Ma, K. H.,
Colwell, R. K., & Ellison, A. M. (2014). Rarefaction and extrapolation
with Hill numbers: a framework for sampling and estimation in species
diversity studies. *Ecological Monographs*, 84, 45–67.
[doi:10.1890/13-0133.1](https://doi.org/10.1890/13-0133.1)

Chao, A., & Jost, L. (2012). Coverage-based rarefaction and
extrapolation: standardizing samples by completeness rather than size.
*Ecology*, 93, 2533–2547.
[doi:10.1890/11-1952.1](https://doi.org/10.1890/11-1952.1)

Chao, A., Wang, Y. T., & Jost, L. (2013). Entropy and the species
accumulation curve: a novel entropy estimator via discovery rates of new
species. *Methods in Ecology and Evolution*, 4, 1091–1100.
[doi:10.1111/2041-210X.12108](https://doi.org/10.1111/2041-210X.12108)

Hsieh, T. C., Ma, K. H., & Chao, A. (2016). iNEXT: an R package for
rarefaction and extrapolation of species diversity (Hill numbers).
*Methods in Ecology and Evolution*, 7, 1451–1456.
[doi:10.1111/2041-210X.12613](https://doi.org/10.1111/2041-210X.12613)

Chao, A., Thorn, S., Chiu, C.-H., Moyes, F., Hu, K.-H., Chazdon, R. L.,
Wu, J., Magnago, L. F. S., Dornelas, M., Zelený, D., Colwell, R. K., &
Magurran, A. E. (2023). Rarefaction and extrapolation with beta
diversity under a framework of Hill numbers: the iNEXT.beta3D
standardization. *Ecological Monographs*, 93, e1588.
[doi:10.1002/ecm.1588](https://doi.org/10.1002/ecm.1588)

Chao, A. (1984). Nonparametric estimation of the number of classes in a
population. *Scandinavian Journal of Statistics*, 11, 265–270.

Chao, A. (1987). Estimating the population size for capture-recapture
data with unequal catchability. *Biometrics*, 43, 783–791.
[doi:10.2307/2531532](https://doi.org/10.2307/2531532)

Colwell, R. K., Chao, A., Gotelli, N. J., Lin, S.-Y., Mao, C. X.,
Chazdon, R. L., & Longino, J. T. (2012). Models and estimators linking
individual-based and sample-based rarefaction, extrapolation and
comparison of assemblages. *Journal of Plant Ecology*, 5, 3–21.
[doi:10.1093/jpe/rtr044](https://doi.org/10.1093/jpe/rtr044)

## See also

[`plot.ecodive_hill_extrapolation()`](https://cmmr.github.io/ecodive/reference/plot.ecodive_hill_extrapolation.md),
[`rarefaction_curve()`](https://cmmr.github.io/ecodive/reference/rarefaction_curve.md),
[`species_accumulation()`](https://cmmr.github.io/ecodive/reference/species_accumulation.md),
[`species_pool()`](https://cmmr.github.io/ecodive/reference/species_pool.md),
[`hill()`](https://cmmr.github.io/ecodive/reference/hill.md),
[`rarefy()`](https://cmmr.github.io/ecodive/reference/rarefy.md)

## Examples

``` r
    # Richness, Shannon and Simpson diversity of each sample, by depth.
    he <- hill_extrapolation(ex_counts, n_boot = 10)
    he
#> Interpolated and extrapolated Hill numbers
#> 4 samples; q = 0, 1, 2; 480 depths by size; 95% intervals from 10 bootstrap replicates
#> 
#> Asymptotic estimates:
#>  sample q observed estimate lower upper
#>  Saliva 0    4.000    4.499 4.000 6.043
#>  Saliva 1    2.098    2.111 2.029 2.192
#>  Saliva 2    2.029    2.036 2.004 2.067
#>    Gums 0    5.000    5.999 5.000 7.947
#>    Gums 1    1.443    1.448 1.387 1.509
#>    Gums 2    1.233    1.234 1.187 1.281
#>    Nose 0    6.000    6.000 6.000 6.930
#>    Nose 1    3.134    3.142 3.019 3.264
#>    Nose 2    2.784    2.789 2.694 2.883
#> # ... 3 more rows
#> 
#> Tables: $size, $coverage, $asymptotic, $info
    head(he$asymptotic)
#>   sample q observed estimate         se    lower    upper
#> 1 Saliva 0 4.000000 4.498551 0.78795342 4.000000 6.042911
#> 2 Saliva 1 2.098450 2.110524 0.04163798 2.028915 2.192133
#> 3 Saliva 2 2.029446 2.035538 0.01626357 2.003662 2.067414
#> 4   Gums 0 5.000000 5.998871 0.99407587 5.000000 7.947224
#> 5   Gums 1 1.443173 1.447902 0.03132735 1.386502 1.509303
#> 6   Gums 2 1.233425 1.233750 0.02395071 1.186808 1.280693
    plot(he, q = 1)

    plot(he, type = 'coverage')


    # Every sample at an equal coverage, then at an equal depth.
    hill_standardize(ex_counts, n_boot = 10)
#> # A matrix: 4 samples × 3 orders
#> # Hill numbers at coverage 0.9967
#>          q0   q1   q2
#> Saliva 3.92 2.1  2.03
#> Gums   3.61 1.44 1.23
#> Nose   4.72 3.1  2.76
#> Stool  7.92 1.05 1.01
#> # Attributes: lower, upper, depth, coverage, method, level, base, conf_level,
#> #   incidence
    hill_standardize(ex_counts, depth = 1000, n_boot = 0)
#> # A matrix: 4 samples × 3 orders
#> # Hill numbers at depth 1000
#>          q0   q1   q2
#> Saliva 4.49 2.11 2.03
#> Gums   5.23 1.44 1.23
#> Nose   6    3.13 2.78
#> Stool  7.05 1.05 1.01
#> # Attributes: depth, coverage, method, level, base, conf_level, incidence

    # Incidence data: the gamma diversity of two groups of samples.
    set.seed(1)
    x   <- matrix(rpois(30 * 40, rep(rexp(40, 2), each = 30)), 30, 40)
    grp <- rep(c('A', 'B'), each = 15)
    hi  <- hill_extrapolation(x, incidence = TRUE, groups = grp, n_boot = 10)
    hi$info
#>   group units incidences s_obs  coverage Q1 Q2 Q3 Q4 Q5 Q6 Q7 Q8 Q9 Q10
#> 1     A    15        191    37 0.9654652  7  3  3  6  3  3  4  1  2   2
#> 2     B    15        193    35 0.9858076  3  2  5  4  5  6  3  1  2   1
    plot(hi)

    hill_standardize(x, incidence = TRUE, groups = grp, n_boot = 10)
#> # A matrix: 2 groups × 3 orders
#> # Hill numbers at coverage 0.9858
#>     q0   q1   q2
#> A 41.5 31.2 26.4
#> B 35   30   26.8
#> # Attributes: lower, upper, units, coverage, method, level, base, conf_level,
#> #   incidence
```
