# Abundance Heatmap

A heatmap of the most abundant features (rows) across samples (columns),
coloured by relative abundance on a log scale, with the samples
clustered by their community distances (Bray-Curtis by default, or any
distance matrix such as UniFrac through `dm`), the features clustered by
their drawn values, and colour bars for sample metadata above the
columns: the second most common microbiome figure, after stacked bars.

## Usage

``` r
abundance_heatmap(
  counts,
  groups = NULL,
  data = NULL,
  annotations = NULL,
  feature_groups = NULL,
  n_features = 30,
  rank = "mean",
  metric = "bray",
  dm = NULL,
  clust = "average",
  norm = "percent",
  col_scale = "log",
  dendrogram = TRUE,
  group_means = FALSE,
  cell_values = FALSE,
  other = FALSE,
  margin = 1L,
  pseudocount = NULL,
  legend = "right",
  col = NULL,
  key = TRUE,
  cpus = n_cpus(),
  ...
)
```

## Arguments

- counts:

  A count table (samples \\\times\\ features), or proportions; see
  **Input Types**. Samples whose counts are all zero are left out, with
  a warning.

- groups:

  Sorts the samples into panels, one per group, separated by a gap and
  labelled beneath, and draws the groups as the top annotation bar: the
  name of a column of `data`, or a vector with one value per sample
  (matched by name when both are named, as for
  [`permanova()`](https://cmmr.github.io/ecodive/reference/permanova.md)).
  Every distinct value is a group, in the order of a factor's levels or
  else sorted; `NA` is a group of its own. With `group_means = TRUE`,
  one column per group instead. Default: `NULL`, no panels.

- data:

  A data frame of sample metadata, with one row per sample, when
  `groups` or `annotations` names its columns.

- annotations:

  Colour bars above the columns, one per variable: the names of columns
  of `data`, or a data frame with one row per sample (matched by row
  name when both have names, else in order). Factor, character and
  logical columns take one colour per value; numeric ones a `"Viridis"`
  gradient. With `group_means = TRUE`, each must have one value per
  group. Default: `NULL`.

- feature_groups:

  Each feature's higher-level group, such as its phylum, drawn as a
  colour bar left of the rows: a vector with one value per feature,
  matched to the features by name when its values are named by every
  feature of `counts`, else by position. `NA` is the group
  `"Unassigned"`. Default: `NULL`.

- n_features:

  How many features to draw: the `n_features` ranked highest by `rank`
  (a whole number of at least 1, or `Inf` or `TRUE` for all), or a
  character vector of feature names to draw those. Default: `30`.

- rank:

  How the features are ranked, on each sample's proportions over the
  drawn samples: `"mean"` (the default), `"median"` or `"max"` relative
  abundance, or `"prevalence"` (the fraction of samples where it is
  present; ties broken by the mean). Ties go to the feature first in
  `counts`.

- metric:

  The
  [`beta_div()`](https://cmmr.github.io/ecodive/reference/beta_div.md)
  metric whose distances order the samples, computed over **all**
  features. Default: `"bray"` (Bray-Curtis). Ignored when `dm` is given.
  A metric that needs a `tree` needs `dm` instead.

- dm:

  Optional distances between the samples that order them, such as
  `unweighted_unifrac(counts, tree)`: any `dist`, matched to the samples
  by its labels when both have names, else by position. Default: `NULL`,
  from `metric`.

- clust:

  How to order the samples (within each group, with `groups`) and the
  features: one of
  [`stats::hclust()`](https://rdrr.io/r/stats/hclust.html)'s linkage
  methods (`"average"`, the default, `"complete"`, `"single"`,
  `"ward.D"`, `"ward.D2"`, `"mcquitty"`, `"median"` or `"centroid"`) for
  its leaf order; `"pcoa"` along the first axis of
  [`pcoa()`](https://cmmr.github.io/ecodive/reference/pcoa.md); or
  `"none"`, `FALSE` or `NULL` to keep the samples' input order and the
  features' rank order. The same values as
  [`beta_div()`](https://cmmr.github.io/ecodive/reference/beta_div.md)'s
  `clust`.

- norm:

  What the colours show: `"percent"` (the default), each sample's
  relative abundances in percent; or `"clr"`, the centred log ratios of
  [`composition_barplot()`](https://cmmr.github.io/ecodive/reference/composition_barplot.md)'s
  heatmap.

- col_scale:

  How percentages map to colours: `"log"` (the default, log10), `"sqrt"`
  or `"linear"`. Only for `norm = "percent"`.

- dendrogram:

  Draw the trees of the clustered axes (when `clust` is a linkage
  method). The samples' tree is not drawn when `groups` splits them into
  panels. Default: `TRUE`.

- group_means:

  With `groups`, draw one column per group, the mean of its samples'
  values (ampvis2's `group_by`), in the groups' order, instead of one
  column per sample. Default: `FALSE`.

- cell_values:

  Print each cell's value in it (ampvis2's `plot_values`), to 2
  significant digits. Default: `FALSE`.

- other:

  Add a row `"Other"` at the bottom: the total of the features not drawn
  (ampvis2's `showRemainingTaxa`). Only for `norm = "percent"`; left out
  when the other features are all zero. Default: `FALSE`.

- margin:

  The margin containing samples. `1` if samples are rows, `2` if samples
  are columns. Ignored when `counts` is a special object class (e.g.
  `phyloseq`). Default: `1`

- pseudocount:

  Added to every count before taking logs: for `norm = "clr"`, and for a
  log-ratio `metric` such as `"aitchison"`. Default: `NULL`, by the rule
  every log-ratio method in ecodive shares: none when `counts` has no
  zeros, else half its smallest non-zero value. For `norm = "clr"` no
  warning is given, as in
  [`composition_barplot()`](https://cmmr.github.io/ecodive/reference/composition_barplot.md).

- legend:

  Where to draw the annotation bars' legends: `"right"` (the default),
  `"bottom"`, or `NULL` (or `FALSE`) for none. The colour key is always
  on the right.

- col:

  The colour scale, from the smallest value to the largest. Default:
  [`grDevices::hcl.colors()`](https://rdrr.io/r/grDevices/palettes.html)'s
  `"YlOrRd"` palette (light for low, dark for high) for percentages, and
  its `"Blue-Red 3"` palette, symmetric about 0, for `norm = "clr"`.

- key:

  Draw the colour key on the right. Default: `TRUE`.

- cpus:

  How many parallel processing threads should be used. The default,
  [`n_cpus()`](https://cmmr.github.io/ecodive/reference/n_cpus.md), is
  the CPU cores this R process may use, within any limits set on it.
  Results are the same for any `cpus`.

- ...:

  Passed on to
  [`graphics::image()`](https://rdrr.io/r/graphics/image.html), such as
  `useRaster`. `main` and `sub` replace the title and subtitle; `zlim`,
  two values in the units drawn (percent, or clr), sets the colour
  scale's range: values outside it take the end colours (with
  `col_scale = "log"`, values below `zlim[1]` take the lowest colour, as
  ampvis2's `min_abundance`).

## Value

Invisibly, a list of what was drawn:

- `values`: the drawn values, features (and `"Other"`) by sample columns
  (or groups, with `group_means = TRUE`), in their drawn order: percent,
  or centred clr. Gaps are not included.

- `features`: the drawn features' names, from the top.

- `samples`: the drawn samples' positions in `counts` (counting those
  left out), in their drawn order.

- `breaks`: the colour scale's breaks, in the units mapped to colours:
  log10 percent for `col_scale = "log"`, the square root of percent for
  `"sqrt"`, percent for `"linear"`, or clr.

- `col`: the colours between the `breaks`.

- `hclust_samples`, `hclust_features`: the
  [`stats::hclust()`](https://rdrr.io/r/stats/hclust.html) trees that
  ordered the samples and the features, or `NULL`.

## Details

**Which features.** Each sample's counts are divided by their sum, and
the features are ranked by `rank` over the drawn samples (whatever
`norm`). Features whose proportion is zero in every sample are never
drawn unless named in `n_features`.

**What is drawn.** With `norm = "percent"`, each sample's relative
abundance in percent. On the log scale (`col_scale = "log"`), zeros have
no colour: they are left blank (white), and the key shows them as a
separate `"0"` box under the scale, which runs from the smallest
non-zero value drawn, rounded down to a power of 10, to the largest. A
log scale spreads out small differences among rare features and shrinks
large ones among abundant features; `"sqrt"` and `"linear"` do less of
that.

With `norm = "clr"`, the drawn features' centred log ratios: each
sample's clr (\\\log(x + c)\\ minus the sample's mean of those logs over
**every** feature, with \\c\\ the pseudocount), minus the feature's mean
clr over the drawn samples: exactly
[`composition_barplot()`](https://cmmr.github.io/ecodive/reference/composition_barplot.md)'s
heatmap. Red is above the feature's average, blue below. Relative
abundances are compositional (each sample is closed to 100%), so a
feature can look more abundant only because others dropped; the clr
compares each feature with the sample's geometric mean instead, which
closure doesn't change. The covariance biplot of
[`pca()`](https://cmmr.github.io/ecodive/reference/pca.md) with
`norm = "clr"` is the other compositional reading of a table.

**Order of the samples.** By `clust`, from the distances `dm` or else
`beta_div(counts, metric)` over all features (the community distances
that
[`permanova()`](https://cmmr.github.io/ecodive/reference/permanova.md)
tests): the same order as
`plot(beta_div(counts, metric, clust = clust))`. With `groups`, the
samples are then sorted by group, keeping that order within each group.
With `group_means = TRUE`, the columns are the groups, in their order.

**Order of the features.** By `clust`, on the Euclidean distances
between the features' drawn rows (log10 percentages with zeros at the
bottom of the scale, square roots, percentages, or centred log ratios),
or with `"pcoa"` along their first principal component. `"none"` keeps
the `rank` order, the highest at the top. The `"Other"` row is always
last. Neither tree is reordered after clustering, so its leaves are in
[`stats::hclust()`](https://rdrr.io/r/stats/hclust.html)'s order. Fewer
than 3 samples or features keep their order.

Up to 60 sample columns are labelled with their names; more are drawn
without names. The subtitle says how the features were chosen and how
the samples were ordered.

## Differences from pheatmap, phyloseq, ampvis2 and others

- pheatmap and ComplexHeatmap cluster both axes by complete linkage on
  Euclidean distances of the values shown, and ComplexHeatmap then
  reorders each tree by the rows' and columns' means;
  [`stats::heatmap()`](https://rdrr.io/r/stats/heatmap.html) also
  reorders by means, and scales the rows by default. Here the samples
  are clustered by average linkage on their community distances over all
  features, and the trees are not reordered. Give `dm = dist(...)` and
  `clust = "complete"` for pheatmap's sample order.

- phyloseq's `plot_heatmap()` orders both axes by an NMDS of Bray-Curtis
  distances and colours on a log-4 scale with zeros in black.

- ampvis2's `amp_heatmap()` shows the top 10 features by mean, on a
  log10 scale floored at 0.1% (here `zlim = c(0.1, 100)`), and averages
  groups (here `group_means = TRUE`); its values are printed by default
  (here `cell_values = TRUE`).

- microViz's `comp_heatmap()` orders by optimal leaf ordering of Ward's
  clustering.

- QIIME 2's `feature-table heatmap` colours \\\log\_{10}(count + 1)\\ of
  raw counts, and seaborn (which it uses) and SciPy order the leaves of
  tied merges differently from R's
  [`stats::hclust()`](https://rdrr.io/r/stats/hclust.html).

## References

Andersen, K. S., Kirkegaard, R. H., Karst, S. M., & Albertsen, M.
(2018). ampvis2: an R package to analyse and visualise 16S rRNA amplicon
data. *bioRxiv*, 299537.
[doi:10.1101/299537](https://doi.org/10.1101/299537)

Gu, Z., Eils, R., & Schlesner, M. (2016). Complex heatmaps reveal
patterns and correlations in multidimensional genomic data.
*Bioinformatics*, 32(18), 2847-2849.
[doi:10.1093/bioinformatics/btw313](https://doi.org/10.1093/bioinformatics/btw313)

McMurdie, P. J., & Holmes, S. (2013). phyloseq: an R package for
reproducible interactive analysis and graphics of microbiome census
data. *PLoS ONE*, 8(4), e61217.
[doi:10.1371/journal.pone.0061217](https://doi.org/10.1371/journal.pone.0061217)

Rajaram, S., & Oono, Y. (2010). NeatMap: non-clustering heat map
alternatives in R. *BMC Bioinformatics*, 11, 45.
[doi:10.1186/1471-2105-11-45](https://doi.org/10.1186/1471-2105-11-45)

## See also

[`composition_barplot()`](https://cmmr.github.io/ecodive/reference/composition_barplot.md),
[`beta_div()`](https://cmmr.github.io/ecodive/reference/beta_div.md),
[`plot.ecodive_dist()`](https://cmmr.github.io/ecodive/reference/plot.ecodive_dist.md)

## Examples

``` r
    # Four body sites (ex_counts has samples in rows).
    abundance_heatmap(ex_counts)


    # A larger table: 30 samples along a gradient, 40 features.
    n <- 30; p <- 40
    grad   <- seq(0, 1, length.out = n)
    counts <- round(outer(1 - grad, 2^(-(1:p) / 6)) * 400 +
                    outer(grad, 2^(-(p:1) / 6)) * 400)
    dimnames(counts) <- list(paste0('S', 1:n), paste0('Genus', 1:p))
    counts <- counts[order((1:n * 7) %% n), ]   # shuffled
    meta <- data.frame(
      row.names = rownames(counts),
      site      = ifelse(as.integer(sub('S', '', rownames(counts))) <= 15, 'A', 'B'),
      pH        = round(5 + 3 * grad[as.integer(sub('S', '', rownames(counts)))], 1) )
    phylum <- rep(c('Firmicutes', 'Bacteroidota', 'Proteobacteria',
                    'Actinobacteriota'), each = 10)

    abundance_heatmap(counts, annotations = 'pH', data = meta,
                      feature_groups = phylum, n_features = 20)


    # Panels by group, and group means with their values.
    abundance_heatmap(counts, groups = 'site', data = meta, n_features = 15)

    abundance_heatmap(counts, groups = 'site', data = meta, n_features = 15,
                      group_means = TRUE, cell_values = TRUE, other = TRUE)


    # Samples ordered by UniFrac distances; the compositional reading.
    abundance_heatmap(ex_counts, dm = unweighted_unifrac(ex_counts, ex_tree))

    res <- abundance_heatmap(ex_counts, norm = 'clr')

    round(res$values, 2)
#>                   Stool  Nose Saliva  Gums
#> Bacteroides        4.94 -3.03  -1.04 -0.88
#> Propionibacterium -1.14  2.61  -0.52 -0.95
#> Corynebacterium    0.06  3.40  -1.52 -1.94
#> Staphylococcus    -0.03  2.57  -1.61 -0.93
#> Streptococcus     -2.45 -2.21   1.75  2.91
#> Haemophilus       -1.38 -3.34   2.93  1.78
```
