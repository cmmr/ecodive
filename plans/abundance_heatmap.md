# `abundance_heatmap()`: the most abundant features across samples, clustered

**Priority:** 43 (added 2026-11-28). **Tier:** formula + ecodive's own
code (proportions, `beta_div()`, `stats::hclust()`); pheatmap, phyloseq,
ampvis2 and microViz are output-only, ComplexHeatmap and seaborn were read
for their defaults. References checked 2026-11-28:

| Reference | Licence (how verified) | Use |
|:----------|:-----------------------|:----|
| phyloseq 1.55.2 `plot_heatmap()` | AGPL-3 (`DESCRIPTION` on github.com/joey711/phyloseq) | **output-only**; `man/plot_heatmap.Rd` read: samples and taxa ordered by an ordination (`method = "NMDS"`, `distance = "bray"`; the NeatMap approach), `trans = log_trans(4)`, zeros in `na.value = "black"`, `low`/`high` colours |
| pheatmap 1.0.13 | GPL-2 (CRAN `DESCRIPTION`) | **output-only**; `man/pheatmap.Rd` read: `clustering_distance_rows/cols = "euclidean"`, `clustering_method = "complete"`, `scale = "none"`, `annotation_col` / `annotation_row` (data frames of colour bars), `gaps_col`, `cutree_cols`, dendrograms drawn (`treeheight_* = 50`) |
| **ComplexHeatmap** 2.25.3 (github.com/jokergoo/ComplexHeatmap) | **MIT** (`DESCRIPTION` "MIT + file LICENSE"; `LICENSE` "YEAR: 2020, COPYRIGHT HOLDER: Zuguang Gu") | defaults read in `R/Heatmap-class.R`: `clustering_distance_rows = "euclidean"`, `clustering_method_rows = "complete"`, and `row_dend_reorder = TRUE`, which reorders each dendrogram by `-rowMeans(mat)` with `stats::reorder()`; nothing ported |
| microViz 0.13.2 `comp_heatmap()` (github.com/david-barnett/microViz) | GPL (≥ 3) (`DESCRIPTION`) | output-only; `man/comp_heatmap.Rd` read: built on ComplexHeatmap; `sample_seriation = "OLO_ward"` and `tax_seriation = "OLO_ward"` on Euclidean distances (seriation's optimal leaf ordering), `sample_anno` / `tax_anno` |
| ampvis2 2.8.11 `amp_heatmap()` | AGPL-3 + file LICENSE (`DESCRIPTION`) | output-only; `man/amp_heatmap.Rd` read: `tax_show = 10` most abundant by `measure = mean`, `plot_colorscale = "log10"` (or `"sqrt"`), `min_abundance = 0.1` (%: values below share the lowest colour), `plot_values = TRUE`, `group_by` **averages** samples into one column per group, `order_x_by = "cluster"` (hclust) |
| **q2-feature-table** `heatmap` (`_heatmap/_visualizer.py`) | **BSD-3** (file header; `LICENSE`) | read: `log10(x + 1)` of counts (`normalize = True`), seaborn `clustermap(metric = 'euclidean', method = 'average')`, both axes clustered by default |
| **seaborn** `clustermap` | **BSD-3** (`LICENSE.md`: "Copyright (c) 2012-2023, Michael L. Waskom") | defaults only: `method = 'average'`, `metric = 'euclidean'`, `row_colors` / `col_colors` annotation bars, `standard_scale` / `z_score`; SciPy's leaf order (no reordering) |
| base R `stats::heatmap()` | R (GPL-2 \| 3), part of R | defaults only: `scale = "row"`, `hclust()` complete linkage on `dist()`, dendrograms reordered by row / column means |
| Existing ecodive code: `C_comp_bar_means()` and `C_comp_bar_segments()` (`src/composition_barplot.c`), `cb_groups()`, `cb_feature_groups()` and the heatmap panel of `composition_barplot()`; `plot.ecodive_dist()`'s `image()` conventions and `dist_plot_key()`; `plot.ecodive_cross_assoc()`'s row and column labels; `dist_clust_order()` and `DIST_CLUST`; `plot_groups()`, `ord_plot_look()`, `plot_palette()`, `plot_count()`; the kernel of [core_features.md](core_features.md) | MIT (ecodive) | **reuse** |

Read [README.md](README.md) first, then
[composition_barplot.md](composition_barplot.md) (the sister plot; its
ordering, panels, legend and "Decisions made while implementing" apply
here unless this plan says otherwise).


## What it is

The second most common microbiome figure after stacked bars: a heatmap of
the top 20–50 genera (or ASVs) across samples, colour for relative
abundance (usually on a log scale), samples clustered or grouped, with
colour bars for the metadata above the columns. Users make it with
pheatmap, phyloseq's `plot_heatmap()`, ComplexHeatmap, microViz or ampvis2;
each picks features, orders axes and scales colour differently. ecodive
draws heatmaps of distance matrices (`plot.ecodive_dist()`), of two-table
correlations (`plot.ecodive_cross_assoc()`) and of centred clr values under
`composition_barplot(heatmap = TRUE)`, but not this one.

What ecodive adds: samples clustered by any of its distances (Bray-Curtis
by default, UniFrac through `dm`), in the same order `plot(beta_div(...))`
shows them; panels and annotation bars by `groups` and metadata; a
CoDa-consistent alternative (`norm = 'clr'`); sparse tables read sparsely
and threaded.

**Demand** (retrieved 2026-11-28): Europe PMC `(heatmap OR "heat map") AND
("relative abundance" OR "relative abundances") AND (genera OR taxa OR ASVs
OR OTUs) AND (microbiome OR microbiota) AND PUB_YEAR:[2022 TO 2026]`:
23,251 (`heatmap AND "relative abundance" AND ...`: 22,040); `pheatmap AND
...`: 4,004; `(ComplexHeatmap OR pheatmap OR plot_heatmap OR amp_heatmap OR
comp_heatmap) AND ...`: 5,328; `("top 20" OR "top 30" OR "top 50") AND
(heatmap OR "heat map") AND (genera OR taxa OR ASVs OR OTUs) AND ...`:
6,712. OpenAlex citations 2022–26: ComplexHeatmap (Gu et al. 2016) 7,748
(W2406250479, all fields); ampvis2 565 (W2797966972); microViz 566
(W3179135189); pheatmap has no paper. **Demand 5** (over 7,000 mentions: a
default figure). **Effort 2** (R layout over existing pieces; no new C
beyond the shared kernel). **D − E = 3.**


## Names

- `abundance_heatmap()`: it **draws immediately** and returns what it drew
  invisibly, like `composition_barplot()` and `ternary_plot()` (the
  plot-type suffix says so; see [ternary_plot.md](ternary_plot.md)).
  "Abundance" says what is coloured. `composition_heatmap()` would sort
  beside `composition_barplot()`, but that function's `heatmap = TRUE`
  already means its centred-clr panel, so the name would mislead;
  `feature_heatmap()` doesn't say what the colour is.
- Same names elsewhere: `stats::heatmap()`, `phyloseq::plot_heatmap()`,
  `ampvis2::amp_heatmap()`, `microViz::comp_heatmap()`,
  `pheatmap::pheatmap()`. No masking.
- Arguments from the glossary: `counts`, `groups`, `data`,
  `feature_groups`, `n_features`, `metric`, `dm` (here an optional input,
  not the first argument), `clust`, `norm` (`'percent'` or `'clr'`),
  `margin`, `pseudocount`, `legend`, `col`, `key`, `cpus`. New:
  `annotations` (pheatmap's `annotation_col`, seaborn's `col_colors`),
  `rank` (how the top features are chosen; ampvis2's `measure`),
  `col_scale` (the colour mapping: not `scale`, which in ecodive means
  standardizing features, nor `transform`, which `maaslin3()` uses), and
  `dendrogram`. Add them to [parameter_names.md](parameter_names.md) §1.


## Design

### Signature

```r
abundance_heatmap(counts, groups = NULL, data = NULL, annotations = NULL,
                  feature_groups = NULL, n_features = 30, rank = 'mean',
                  metric = 'bray', dm = NULL, clust = 'average',
                  norm = 'percent', col_scale = 'log', dendrogram = TRUE,
                  margin = 1L, pseudocount = NULL, legend = 'right',
                  col = NULL, key = TRUE, cpus = n_cpus(), ...)
```

### Which features

- Proportions: each sample closed to 1; zero-total samples left out with a
  warning naming them (as `composition_barplot()`).
- `rank`: `'mean'` (mean relative abundance; the default, ampvis2's and
  most papers'), `'median'`, `'max'` (catches features that bloom in a few
  samples), or `'prevalence'` (fraction of samples present; ties broken by
  mean). Ties in input order. Always on proportions over the drawn samples,
  whatever `norm`.
- `n_features` (default 30, as `plot.ecodive_cross_assoc()`'s `n_x`): a
  whole number ≥ 1, `Inf` or `TRUE` (all), through `plot_count()`. A
  character vector of feature names instead picks those features (ampvis2's
  `tax_show` takes either).
- C: `'mean'` uses `C_comp_bar_means()` (exists; threaded, sparse);
  `'median'`, `'max'` and `'prevalence'` use `C_feature_prevalence()` from
  [core_features.md](core_features.md) with one detection, 0. The chosen
  features' values come from `C_comp_bar_segments()` with each chosen
  feature as its own segment and no "Other" (it returns the segment ×
  sample proportions, and the clr rows for `norm = 'clr'`).

### What is drawn

- `norm = 'percent'` (default): relative abundance in percent (0–100), the
  unit papers label. `col_scale`:
  - `'log'` (default; ampvis2, phyloseq and q2 all use a log scale):
    colour by log10 of the percentage. Zeros have no log: they are drawn in
    the background colour (white), with a "0" swatch at the foot of the
    key. The scale runs from the smallest non-zero drawn value (rounded down
    to a power of 10) to the largest; `zlim` in `...` (percent) overrides,
    values below its lower end taking the lowest colour, as ampvis2's
    `min_abundance` (0.1% there).
  - `'sqrt'` (ampvis2's other choice) and `'linear'`.
  - Palette: `hcl.colors(64, 'YlOrRd', rev = TRUE)` as `plot.ecodive_dist()`
    (light for low, dark for high); `col` replaces it.
- `norm = 'clr'`: the centred clr (each feature's clr minus its mean over
  the drawn samples), exactly `composition_barplot(heatmap = TRUE)`'s
  values, on `hcl.colors(65, 'Blue-Red 3')` symmetric about 0; `col_scale`
  is ignored (an error if given with `'clr'`). The clr uses all features and
  the shared pseudocount rule, silently, as `composition_barplot()` decided.
- Rows are features, columns samples (the microbiome convention; pheatmap
  and phyloseq agree). `image()` with rows reversed so the first row is at
  the top, raster above 100 columns, as `plot.ecodive_dist()`.

### Order of the samples

- `dm` (optional): distances between the drawn samples, any `dist` (an
  `ecodive_dist` from `unweighted_unifrac(counts, tree)`, say), matched by
  labels, else by position with a size check. Else `beta_div(counts,
  metric, cpus = cpus)` on **all** features (open question 2), the default
  metric Bray-Curtis. A metric that needs a `tree` errors with a hint to
  pass `dm`.
- `clust`: any `DIST_CLUST` value, through `dist_clust_order()`, so the
  order is exactly `plot(beta_div(counts, metric, clust = clust))`'s:
  `'average'` (UPGMA, the default, as `plot.ecodive_dist()` and q2 /
  seaborn), another `hclust()` linkage, `'pcoa'` (PCoA axis 1, the
  ordination-based order phyloseq's NMDS ordering approximates), or
  `'none'` / `FALSE` (input order). No dendrogram reordering, so trees and
  orders match `hclust()`'s (ComplexHeatmap and `stats::heatmap()` reorder
  by means; the docs say so).
- `groups`: samples sorted by group, keeping the `clust` order within each
  (the stable sort of `plot.ecodive_dist()` and `composition_barplot()`),
  with a one-cell gap of `NA` between groups and the group names beneath
  (`cb_groups()`: every value a category, `NA` a group of its own, last).
  The groups are also the first annotation bar.

### Order of the features

`clust` again, on Euclidean distances between the features' **drawn**
rows (log10 percent with zeros at the scale's floor, sqrt, linear, or
centred clr): the default of pheatmap, ComplexHeatmap, seaborn and q2
(open question 3). `'pcoa'` orders by the first principal component of the
rows; `'none'` keeps the `rank` order (most abundant at the top). Fewer
than 3 features or samples keep their order (`dist_clust_order()`'s rule).

### Annotation bars

- `annotations`: column names of `data`, or a data frame with one row per
  sample (matched by row name, else in order, as `data`). Each column is a
  strip of cells above the heatmap, aligned with the columns (gaps
  included), labelled at the left: a factor, character or logical column
  takes `plot_palette()` colours by level; a numeric one the `"Viridis"`
  gradient (`ord_plot_look()`'s code). `groups`, when given, is the top
  strip.
- `feature_groups` (each feature's phylum, say; `cb_feature_groups()`'s
  matching): a strip left of the rows, `plot_palette()` colours.
- Legends: the colour key (`dist_plot_key()`, titled "%" or "clr"; log ticks
  at 0.01, 0.1, 1, 10, 100 within range) and one block per annotation,
  stacked in the right margin (`legend = 'right'`), below the plot
  (`'bottom'`), or left out (`NULL`), as `composition_barplot()`'s legend.

### Dendrograms

`dendrogram = TRUE` draws the tree of each axis ordered by an `hclust()`
linkage: above the annotation strips for samples (not when `groups` splits
them, since the order is then not the tree's) and left of the feature strip
for features. Drawn with `plot(stats::as.dendrogram(hc), horiz = ..., leaflab
= "none", axes = FALSE, xaxs = "i")` in its own `layout()` panel with limits
`c(0.5, n + 0.5)`, so leaves fall on the cells; row labels go on the right
of the heatmap (pheatmap's and ComplexHeatmap's arrangement). `FALSE`, or
`clust = 'pcoa'` / `'none'`, draws none.

### Layout and labels

- `layout()` with panels for the dendrograms, strips, heatmap and right
  margin; panel sizes in inches from the label widths (`strwidth()`), as
  `plot.ecodive_dist()` sizes its margins. `par()` and `layout()` restored
  on exit.
- Sample names under the heatmap (`las = 2`) when there are at most 60
  samples (`composition_barplot()`'s rule), else none; feature names at
  `cex = 0.7`, shrunk to fit many rows.
- Title "Abundance Heatmap" (counts have no title). Subtitle: "30 of 412
  features, by mean relative abundance; samples clustered by Bray-Curtis
  (average linkage)" (or "ordered by PCoA axis 1", "within groups"),
  drawn at the top as `composition_barplot()` does. `main =` and `sub =`
  replace them.

### Value

Invisibly, as `composition_barplot()`: `list(values = ` the features ×
samples matrix as drawn (percent or centred clr, gaps not included),
`features = ` their names in drawn order, `samples = ` the drawn samples'
positions in the input (counting left-out ones), `breaks`, `col`,
`hclust_samples`, `hclust_features` (or `NULL`)`)`. No `display`
attribute; nothing plots the list again.


## Reference implementations

- **Values:** formulas (proportions × 100; the centred clr of
  `composition_barplot()`), tested directly.
- **Orders:** `stats::hclust()` through `dist_clust_order()`.
  Output-only parity fixture (`data-raw/expected/abundance_heatmap.r`):
  `pheatmap(mat, clustering_distance_rows = 'euclidean',
  clustering_distance_cols = <ecodive's Bray-Curtis as a dist>,
  clustering_method = 'average', silent = TRUE)` on the same drawn matrix:
  `$tree_row$order` and `$tree_col$order` must equal ecodive's. (pheatmap
  calls `hclust()`, so this shows the plots agree, not a new algorithm.)
- **Differences** to document, from the docs above: pheatmap and
  ComplexHeatmap default to complete linkage on Euclidean distances of the
  shown values (ComplexHeatmap also reorders dendrograms by means);
  `stats::heatmap()` scales rows by default; phyloseq orders both axes by
  NMDS on Bray-Curtis and uses a log-4 scale with zeros in black; microViz
  uses optimal leaf ordering of Ward's clustering; ampvis2 shows the top 10
  by mean with a log10 scale floored at 0.1% and averages groups into
  columns; q2 colours `log10(count + 1)` of raw counts; seaborn and SciPy
  order leaves differently from R's `hclust()` when merges tie.


## Tests (`test-abundance_heatmap.r`)

- The chosen features for each `rank` (ties in input order) against direct
  R on a dense proportion matrix; `n_features` as names.
- `values` equal `100 * proportions` (1e-15), and with `norm = 'clr'`
  `composition_barplot(heatmap = TRUE)`'s `clr` for the same features and
  samples (1e-12).
- Orders: samples equal `dist_clust_order(beta_div(counts, metric), clust)`
  for each `DIST_CLUST` value; with `dm` given; features equal
  `hclust(dist(drawn rows), clust)$order`; `groups` sorting is stable; the
  pheatmap fixture's orders.
- `cpus` 1, 2, 4 identical; dense, `dgCMatrix`, `dgTMatrix`, slam and both
  margins give identical `values` and orders.
- Under `pdf(NULL)`: every option (each `col_scale`, `norm = 'clr'`,
  `annotations` with factor and numeric columns, `feature_groups`,
  `groups`, `dendrogram = FALSE`, `legend = NULL`, 200 samples with no names
  drawn); `par('mfrow')` and margins restored; `.Random.seed` untouched.
- Errors: `n_features = 0`; unknown `rank`, `col_scale`, `clust`;
  `annotations` naming a missing column; `dm` of the wrong size;
  `metric = 'unweighted_unifrac'` without `dm` (the hint); `col_scale` with
  `norm = 'clr'`; an all-zero table.
- Smoke line: `pdf(NULL); abundance_heatmap(ex_counts); dev.off()`.


## Docs

Rd in pkgdown "Plotting and Printing" → "Compositional displays" (whose
description, "plots drawn straight from a count table, ordered and coloured
to be read", fits it), beside `composition_barplot()`. Explain the choices
and defaults, that a log scale exaggerates small differences among rare
features and hides zeros' meaning (zeros are drawn apart), that relative
abundances are compositional (`norm = 'clr'` and the covariance biplot are
the compositional readings), and "Differences from pheatmap, phyloseq and
ampvis2" as above. Examples: the default; with `groups` and `annotations`;
with `dm = unweighted_unifrac(ex_counts, ex_tree)`; `norm = 'clr'`. NEWS.

**Refactor while here:** an internal `heatmap_panel()` (the `image()` call
with reversed rows, `NA` gaps, raster switch and axis labels) used by
`abundance_heatmap()`; `plot.ecodive_dist()`, `plot.ecodive_cross_assoc()`
and `composition_barplot()` may adopt it later, without changing their
output.


## Open questions

1. **Ask the user:** the default colour scale: `'log'` (ampvis2, phyloseq,
   q2), `'sqrt'`, or `'linear'` (pheatmap)? And zeros: drawn white and apart
   (recommended), or in the lowest colour (ampvis2's `plot_na = TRUE`)?
2. **Ask the user:** cluster the samples on distances over **all**
   features (recommended: the community distance users test with
   `permanova()`, and the same order as `plot(beta_div(...))`), or over only
   the drawn top features (pheatmap, ComplexHeatmap, seaborn)?
3. **Ask the user:** cluster the features on Euclidean distances of the
   drawn values (recommended; every reference's default), on 1 − Spearman
   correlation (as `plot.ecodive_cross_assoc()`), or on Bray-Curtis between
   features?
4. **Ask the user:** offer group means as columns (ampvis2's `group_by`, a
   common published form)? `composition_barplot()` refuses to average
   samples; recommended: not now, keep one column per sample.
5. **Ask the user:** print values in the cells (ampvis2's default
   `plot_values = TRUE`) and an "Other" row (ampvis2's
   `showRemainingTaxa`)? Recommended: later, on request.


## Later

- Optimal leaf ordering of the dendrograms (Bar-Joseph et al. 2001), which
  microViz uses through seriation (GPL): a short algorithm from the paper.
- Cutting the trees into k clusters with gaps (pheatmap's `cutree_*`).
- ~~Group-mean columns and cell values (open questions 4 and 5).~~ Built
  (the user's answer; see "Decisions made while implementing").


## References

- Gu, Z., Eils, R., & Schlesner, M. (2016). Complex heatmaps reveal
  patterns and correlations in multidimensional genomic data.
  *Bioinformatics*, 32(18), 2847–2849. doi:10.1093/bioinformatics/btw313
- McMurdie, P. J., & Holmes, S. (2013). phyloseq: an R package for
  reproducible interactive analysis and graphics of microbiome census data.
  *PLoS ONE*, 8(4), e61217. doi:10.1371/journal.pone.0061217
- Rajaram, S., & Oono, Y. (2010). NeatMap: non-clustering heat map
  alternatives in R. *BMC Bioinformatics*, 11, 45.
  doi:10.1186/1471-2105-11-45 (phyloseq's ordination-ordered heatmap)
- Andersen, K. S., Kirkegaard, R. H., Karst, S. M., & Albertsen, M.
  (2018). ampvis2: an R package to analyse and visualise 16S rRNA amplicon
  data. *bioRxiv*, 299537. doi:10.1101/299537
- Barnett, D. J. M., Arts, I. C. W., & Penders, J. (2021). microViz: an R
  package for microbiome data visualization and statistics. *Journal of
  Open Source Software*, 6(63), 3201. doi:10.21105/joss.03201
- Kolde, R. (2025). *pheatmap: Pretty Heatmaps*, R package version 1.0.13.
- Waskom, M. L. (2021). seaborn: statistical data visualization. *Journal
  of Open Source Software*, 6(60), 3021. doi:10.21105/joss.03021
- Bar-Joseph, Z., Gifford, D. K., & Jaakkola, T. S. (2001). Fast optimal
  leaf ordering for hierarchical clustering. *Bioinformatics*, 17(suppl 1),
  S22–S29. doi:10.1093/bioinformatics/17.suppl_1.S22


## Decisions made while implementing

Asked up front (2026-11-28), the user's answers:

- **Colour scale:** `col_scale = 'log'` by default, zeros drawn white and
  apart (a "0" box under the key), as recommended.
- **Samples clustered over all features** (the community distance, the
  same order as `plot(beta_div(...))`), as recommended.
- **Features clustered on Euclidean distances of the drawn values**, as
  recommended.
- **All three of ampvis2's extras now** (not the recommendation):
  - `group_means = TRUE` (ampvis2's `group_by`): with `groups`, one column
    per group, the mean of its samples' values (percent, or centred clr),
    in the groups' order. The columns are never clustered (the groups keep
    a factor's level order, as panels do); `dm` with `group_means` is an
    error, and `metric` is unused. `annotations` must then have one value
    per group (an error otherwise); the groups' bar stays on top.
  - `cell_values = TRUE` (ampvis2's `plot_values`): each cell's value to 2
    significant digits (`formatC(format = "fg", flag = "#")`, a trailing
    "." dropped: "0.012", "2.0", "38", "100"), black on light cells and
    white on dark ones (luminance below 0.5). Text shrinks to fit the cells
    (at most `cex = 0.7`); below `cex = 0.4` nothing is printed and a
    warning says the cells are too small.
  - `other = TRUE` (ampvis2's `showRemainingTaxa`): a last row `"Other"`,
    100 minus the drawn features' percentages (`C_comp_bar_segments()`'s
    "Other" segment), never clustered, coloured on the same scale, and left
    out when the other features are all zero (as `composition_barplot()`).
    An error with `norm = 'clr'`. Its name is made unique if a feature is
    called "Other".

Made while implementing:

- **Shared kernel `C_feature_prevalence()`** (`src/feature_prevalence.c`):
  item 61 (`core_features()`) had not landed when this was written, so it
  is written here to `plans/core_features.md`'s spec: `da_table_init()`
  with norm 0 (none) or 1 (percent), one thread per feature, the non-zero
  values copied into per-group slices of an n-length per-thread scratch in
  sample order (sums in that order), `qsort()`ed, `n_present` by binary
  search per detection, R's `median()` with the implicit zeros (the mean of
  the two middle values in long double), `max` the last sorted value (0
  with no non-zero values). An empty group's `median` and `max` are `NaN`.
  `abundance_heatmap()` uses it for `rank = 'median'`, `'max'` and
  `'prevalence'` (one group, detection 0); `'mean'` uses
  `C_comp_bar_means()`. Tested against direct R (sums, medians, maxima,
  counts above 4 detections, an empty group, `norm` none and percent) and
  for identical output with 1 to 4 threads, either margin, dense,
  `dgCMatrix` and slam.
- **Values** come from `C_comp_bar_segments()` with each drawn feature as
  its own segment (and the rest as "Other"), on the drawn samples in input
  order, then reordered; the clr is `composition_barplot()`'s (same
  pseudocount rule, silent; centred over the drawn samples).
- **Ties** in `rank` go to the feature first in `counts`; `'prevalence'`
  ties are broken by the mean, then input order. Features whose proportion
  is zero in every drawn sample are never drawn unless named in
  `n_features`; a named feature that is all zero is drawn (blank on the log
  scale).
- **`n_features` as names** keeps the given order when `clust = 'none'`
  (the "rank order" of named features is the user's).
- **Distances:** `beta_div(counts, metric, margin, pseudocount)` over all
  samples, then the drawn samples' distances taken from the packed
  triangle when some were left out (`cb_dist_subset()`). `dm` is matched
  by labels when both have them (a `dm` with extra samples is fine; a
  sample missing from it is an error naming it), else by position (its
  size must equal the samples of `counts`); a new `ah_dist_subset()` takes
  distances in any order (`cb_dist_subset()` assumes increasing
  positions). `dm` with `NA`s is an error. A metric that needs a `tree` or
  `taxa_dm` (`match_metric()`'s `phylo`, or those parameters) errors with a
  hint to pass `dm`.
- **Clustering** calls `stats::hclust()` itself for a linkage, exactly as
  `dist_clust_order()` does (similarities as 1 − x), so that the tree is
  returned (`hclust_samples`, `hclust_features`) and drawn; `'pcoa'` goes
  through `dist_clust_order()` with `pcoa()`'s warning about identical
  elements muffled (as `composition_barplot()`). Tests check that every
  `DIST_CLUST` value gives `dist_clust_order()`'s order. With `groups`, the
  sample tree is still returned (it ordered the samples within groups) but
  not drawn.
- **The features' clustering** uses the drawn scale's values, clamped to
  the colour scale (log10 percent with zeros, and values below `zlim[1]`,
  at the scale's bottom; square roots; percent; or centred clr). The
  "Other" row is left out of it. `hclust_features` is labelled with the
  feature names.
- **Colour scale:** log: from `10^floor(log10(smallest non-zero))` to the
  largest value (one decade up when they are equal; 0.1 to 100 when all
  drawn values are 0); ticks at the powers of 10 in range, or 1, 2, 5
  times them when fewer than 2 fit. sqrt and linear: from 0 to the largest
  value, ticks from `pretty()` in percent (placed at their square roots for
  sqrt). clr: symmetric about 0. `zlim` (in `...`, percent or clr) sets the
  range; values outside take the end colours. `breaks` are returned in the
  mapped units (log10 percent, sqrt percent, percent, clr). The key is
  drawn by a small local function (`ah_draw_key()`), not
  `dist_plot_key()`, because its ticks are in percent on a transformed
  scale and it has the separate "0" box.
- **Layout:** one plot region (the cells), everything else drawn around it
  with `xpd = NA` from inch sizes computed from the figure (`strwidth()`,
  `par('csi')`): title and subtitle, the sample tree (0.6 in), the
  annotation bars (0.15 in each, 0.04 in apart, labelled at the left), the
  feature tree and feature-group bar at the left, feature names at the
  right (`cex` up to 0.7, shrunk to the row height), sample names beneath
  (up to 60 columns; `cex` shrunk to the column width) and group labels
  under them. The plan's `layout()` panels and `plot(as.dendrogram(...))`
  were not used: drawing the trees with `segments()` from `hclust()`'s
  `merge` matrix (each merge midway between its branches, at its height)
  in the same coordinates puts every leaf exactly on its cell, and only
  `par('mai')` changes (restored on exit; `mfrow` is never touched).
  Inversions (centroid, median linkage) are drawn as they come.
- **Legends:** the colour key always on the right (`key = FALSE` drops it);
  one block per bar (groups, each annotation, feature groups) on the right
  under the key, flowing into further columns when they don't fit the
  height (`legend = 'right'`), or in rows across the bottom (`'bottom'`),
  or none (`NULL`, `FALSE`, `NA`; `cb_legend()`). Factor, character and
  logical bars use `ord_plot_look()` (`plot_palette()` by level, unused
  factor levels keeping their colours; `NA` a level of its own), numeric
  ones its `"Viridis"` gradient with a few `pretty()` values in the legend
  and `NA` grey. The groups' bar is titled by `groups` when it names a
  column of `data`, else "Group"; the feature bar's legend "Feature
  group".
- **Gaps** between groups are one blank column (NA cells), in the bars too.
- **Subtitle:** "30 of 412 features, by mean relative abundance; samples
  clustered by Bray-Curtis (average linkage)" (the metric's display name
  without " Dissimilarity" / " Distance"; `dm`'s title, or "the given
  distances"); "ordered by ... PCoA axis 1"; "samples in input order"
  (also below 3 samples); " within groups"; "columns are group means";
  "4 named features of 412". Wrapped to the figure's width.
- **Value:** the plan's list. `values` has `"Other"` as its last row when
  drawn; `features` doesn't. With `group_means`, `values`' columns are the
  groups and `samples` lists the samples that were averaged, in group
  order.
- **`heatmap_panel()` and `heatmap_tree()`** are in the new `R/plot_heatmap.r`
  (the plan's refactor); only `abundance_heatmap()` uses them for now.
- **No `print()`/`display`:** the function draws and returns a plain list,
  as `composition_barplot()`.
- **References:** the pheatmap fixture (average and complete linkage) and
  ComplexHeatmap 2.18.0 (Bioconductor 3.18) with `row_dend_reorder =
  FALSE` give exactly ecodive's orders; with its default reordering they
  differ (as documented). seaborn 0.13.2 / SciPy 1.18.1 `clustermap` on
  `log10(count + 1)` (q2-feature-table's heatmap) gives the same tree
  (cophenetic distances to 4e-16) and, on this table, the same leaf order
  as `abundance_heatmap(dm = dist(log10(counts + 1)))`. ampvis2 2.8.11 was
  downloaded (jsDelivr) but its installation was refused by the session's
  permission classifier, so its group means and top-N were not compared
  with its output; `group_means` is tested against `rowMeans()` of the
  per-sample percentages, which is what its documentation describes.


## Outcome (from the implementing session's final report)

- **Commits:** 5c9a25f (`abundance_heatmap()`, `R/plot_heatmap.r`'s
  `heatmap_panel()` and `heatmap_tree()`, the shared kernel
  `C_feature_prevalence()` in `src/feature_prevalence.c`, tests, fixtures,
  docs), merged with main in 2d1e034 (no conflicts); this note and the
  ticks in a follow-up commit.
- **Tests:** CRAN suite 597 (596 + 1 smoke line), full suite 41,358
  (41,090 + 268 in `tests/full/test-abundance_heatmap.r`), all passing on
  an `-O2` install of the merged tree; `R CMD check --no-manual
  --ignore-vignettes` with `LANG=C.UTF-8`: 1 NOTE (installed size, as
  before). covr: 100% of `R/abundance_heatmap.r`, `R/plot_heatmap.r` and
  `src/feature_prevalence.c`.
- **References:** pheatmap 1.0.13 (average and complete linkage) and
  ComplexHeatmap 2.18.0 with `row_dend_reorder = FALSE` give exactly
  ecodive's orders (its default reordering differs, as documented);
  seaborn 0.13.2 / SciPy 1.18.1 on `log10(count + 1)` (q2-feature-table's
  heatmap) gives the same tree (cophenetic distances to 4e-16) and the same
  sample leaf order as `abundance_heatmap(dm = dist(log10(counts + 1)))`.
  ampvis2 was not run: installing the downloaded package was refused by the
  session's permission classifier.
- **Shared kernel:** item 61 had not landed, so this item wrote
  `C_feature_prevalence()` to `core_features.md`'s spec (norm code 0 or 1
  as its third argument, `n_samples` in its result), tested directly
  against R. `core_features()` and `shared_features()` should call it, not
  write another.
- **Open:** ampvis2's group means and top-N not compared with its output
  (see above); optimal leaf ordering and tree cutting remain under
  "Later".
