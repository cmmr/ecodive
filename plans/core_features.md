# `core_features()`: the core microbiome by prevalence and detection

**Priority:** 61 (added 2026-11-28). **Tier:** port (q2-feature-table
`core-features`, BSD-3; microbiome, BSD-2) + formula. References checked
2026-11-28:

| Reference | Licence (how verified) | Use |
|:----------|:-----------------------|:----|
| **q2-feature-table** (github.com/qiime2/q2-feature-table, branch `dev`), `q2_feature_table/_core_features/_visualizer.py` | **BSD-3**: the file header ("Distributed under the terms of the Modified BSD License") and `LICENSE` ("BSD 3-Clause License, Copyright (c) 2016-2026, QIIME 2 development team") | **port source** (read; 143 lines): a feature is core at fraction f if `np.count_nonzero(values) >= f * n`; fractions `np.linspace(min_fraction = 0.5, max_fraction = 1.0, steps = 11)`; each core feature's seven-number summary (2, 9, 25, 50, 75, 91, 98th percentiles of its counts, pandas' linear interpolation), sorted by the median, descending; a plot of core size against the fraction |
| **microbiome** 1.35.2 (github.com/microbiome/microbiome), `R/prevalence.R`, `R/core_members.R`, `R/core_abundance.R`, `R/plot_core.R` | **BSD-2**: `DESCRIPTION` "BSD_2_clause + file LICENSE"; `LICENSE` "YEAR: 2011-2017, COPYRIGHT HOLDER: Leo Lahti, Sudarshan Shetty, Jarkko Salojarvi" | **port source** (read): `prevalence()` counts `x > detection` (`>=` with `include.lowest = TRUE`) over samples; `core_members(detection = 1/100, prevalence = 50/100)` keeps `prevalence(...) > prevalence` (strict; `>=` with `include.lowest`); `core_abundance(detection = 0.1/100, ...)` sums the core's relative abundances per sample; `plot_core(type = "heatmap")` tiles prevalence over detection thresholds `10^seq(log10(0.001), log10(max), length = 20)`, taxa ordered by the sum of their prevalences |
| **mia** 1.23.1 (github.com/microbiome/mia, branch `devel`), `R/getPrevalence.R` | **Artistic-2.0**: `DESCRIPTION` "Artistic-2.0 \| file LICENSE"; `LICENSE` is the Artistic License 2.0 text | read only to confirm its rules (the same as microbiome's: `x > detection`, `prevalence > 50/100` unless `include.lowest`; prevalence divided by all samples, `NA`s counted in the denominator); nothing ported |
| ShadeLab `PAPER_Shade_CurrOpinMicro` (abundance-occupancy core, Shade & Stopnisek 2019) | **MIT** (`LICENSE`: "Copyright (c) 2019 ShadeLab"; GitHub reports MIT) | not now: see "Later" |
| Existing ecodive code: `da_table_init()` / `da_table_column()` in `src/da_tests.c`; `C_neutral_stats()` in `src/neutral_model.c`; `plot.ecodive_dist()`'s image and `dist_plot_key()` | MIT (ecodive) | **reuse** |

Read [README.md](README.md) first. The C kernel below is shared with
[shared_features.md](shared_features.md) and
[abundance_heatmap.md](abundance_heatmap.md): **whichever of the three
lands first writes it.**


## What it is

The **core microbiome** is the set of features found in most samples of a
habitat or host. Shade & Handelsman (2012) framed it, beyond the Venn
diagrams of shared OTUs, as membership, composition, phylogeny, persistence
and connectivity; in practice nearly every paper uses **occupancy**: a
feature is core if it is detected (above a relative-abundance threshold)
in at least a fraction of the samples.

Neu, Allen & Roy (2021) reviewed 224 core-microbiome studies. They sort
methods into occurrence only, abundance only, and abundance-occurrence;
"most commonly ... studies required a taxon be observed in 100% of samples";
abundance thresholds ranged from 0.001 to 4.5% and occurrence cutoffs from 50
to 100%. They recommend using **several cutoffs** rather than one and warn
that rarefying to very different depths changes the core. So the function
reports the core at one (`detection`, `prevalence`) pair, and the plot
shows how the core changes over a grid of both, which is what microbiome's
`plot_core()` heatmap and q2's core-feature counts draw.

| Package | Detection rule | Prevalence rule | Defaults |
|:--------|:---------------|:----------------|:---------|
| q2-feature-table `core-features` | count > 0 | ≥ fraction × n (**inclusive**) | fractions 0.5 to 1 in 11 steps |
| microbiome `core_members()` | value > detection (**strict**) | prevalence > p (**strict**) | detection 1/100, prevalence 50/100 (and 0.1/100 in `core_abundance()`) |
| mia `getPrevalent()` / `getCore()` | value > detection (strict) | prevalence > p (strict) | detection 0, prevalence 50/100 |

**Demand** (retrieved 2026-11-28): Europe PMC `("core microbiome" OR "core
microbiota") AND (microbiome OR microbiota) AND PUB_YEAR:[2022 TO 2026]`:
6,595; adding `OR "core taxa"`: 7,492; `("core microbiome" OR "core
microbiota") AND (prevalence) AND ...`: 2,905; `("microbiome R package" OR
core_members OR plot_core) AND ...`: 293. OpenAlex citations 2022–26: Shade &
Handelsman (2012) 609 (W1538298176); Neu et al. (2021) 684 (W3216873694);
Risely (2020) 343 (W3015079544); Shade & Stopnisek (2019) 227
(W2987837450). The microbiome package has no paper. **Demand 4** (just
under the ~7,000 band; a routine section of microbiome papers). **Effort
2** (one shared C kernel, a port of short rules, three small plots).
**D − E = 2.**


## Names

- `core_features()`: q2's action is `core-features`, and "features" is
  ecodive's word for taxa, ASVs or genes. Plain `core()` would read as
  generic and would mask `microbiome::core()` (which returns a pruned
  phyloseq object). The family prefix `core_` leaves room for
  `core_occupancy()` (Later), by rule 2.
- `shared_features()` ([shared_features.md](shared_features.md)) uses the
  same membership rule per group; the two share the `_features` suffix.
- Same names elsewhere: `microbiome::core_members()`, `core_abundance()`,
  `plot_core()`; `mia::getCore()`, `getPrevalence()`. No masking.
- Arguments from the glossary: `counts`, `groups`, `data`, `margin`, `norm`
  (only `'percent'` and `'none'` here), `n_features`, `cpus`. New:
  `detection` and `prevalence` (microbiome's and mia's names), and the
  grids `detections` and `prevalences` (plural for a grid, as `depths`
  beside `depth`). Add them to [parameter_names.md](parameter_names.md)
  §1.


## Design

### Signature

```r
core_features(counts, groups = NULL, data = NULL, detection = 0,
              prevalence = 0.5, norm = 'percent', detections = NULL,
              prevalences = NULL, margin = 1L, cpus = n_cpus())
```

- `norm = 'percent'`: `detection` is a relative abundance (each sample
  closed to 1), as microbiome's compositional use and mia's
  `as.relative = TRUE`. `norm = 'none'`: `detection` is in counts, as q2
  (which tests only `> 0`). Any other `norm` is an error.
- `detection`: a value ≥ 0 (below 1 with `'percent'`). A sample **has** a
  feature when its value is **above** `detection` (strict, as all three
  references), so `detection = 0` means "any read".
- `prevalence`: in [0, 1]. A feature is **core** when it is present in at
  least `prevalence × n` samples (inclusive, as q2; open question 1) and in
  at least one sample.
- `groups` / `data`: one core per group (`per_sample()`, `match_rows()`),
  as `neutral_model()` fits one model per group; `NA` samples are left out
  with a note in the subtitle.
- `detections`: the grid for the plots. `NULL`: 0, then 19 values
  log-spaced from 0.001 (0.1%, microbiome's start) to the largest relative
  abundance (with `'none'`: from 1 to the largest count); `detection` is
  added if missing. `prevalences`: `NULL` gives q2's grid, `seq(0.5, 1,
  length.out = 11)`, with `prevalence` added if missing.
- Samples whose total is 0 are left out with a warning (as
  `composition_barplot()`).

### The shared C kernel: `C_feature_prevalence()`

One pass over the stored values, threaded over blocks of features. For a
table read with `da_table_init()` (norm `'percent'` or `'none'`, no
pseudocount), a per-sample group index (0 .. G − 1, or −1 to leave the
sample out) and a sorted vector of T detections:

```
C_feature_prevalence(counts, margin, norm, group, G, detections, cpus)
  -> list(n_present = integer G x D x T,   # samples with value > detections[t]
          sum       = double  G x D,       # sum of values, in sample order
          median    = double  G x D,       # zeros included
          max       = double  G x D,
          n_samples = integer G)
```

Per feature (one thread owns it):

1. Walk its stored (non-zero) values in sample order, adding each to its
   group's `sum` and copying it to that group's slice of a per-thread
   scratch buffer (length n). Zeros are implicit; a dense table's zeros are
   skipped.
2. Sort each group's non-zero values (ascending; R's `R_rsort` or a local
   quicksort: ties don't matter, only values).
3. `n_present[g, j, t]` = the number of sorted values above
   `detections[t]`, by a binary search for each t (T log nnz).
4. `median`: with \eqn{z = n_g -} nnz zeros below the sorted values, R's
   `median()` of the full column (the mean of the two middle values when
   \eqn{n_g} is even). `max` is the last sorted value (0 if none).

Cost O(nnz log nnz + D G T log n); memory one n-length scratch per thread
plus the G × D × T counts (integers). Each feature's results depend only
on its own values, and sums run in sample order, so the output is
identical for any `cpus`, dense or sparse (`dgCMatrix`, `dgTMatrix`, slam),
either `margin`. `C_neutral_stats()` (totals and occupancy per group) is
the special case T = 1, detection 0, `norm = 'none'`; leave it as is.

### Algorithm

1. Read the table and groups; call the kernel once with the grid
   `detections` (which contains `detection`).
2. For each group g and feature j: `n_present` at `detection`;
   `prevalence` = n_present / n_g; `mean_abundance` = sum / n_g;
   `median_abundance`; `core` = n_present ≥ max(1, ⌈`prevalence` ×
   n_g − 1e-9⌉) (the small tolerance keeps 0.5 × 20 = 10 from
   becoming 11 through rounding; q2's `>= fraction * n` on doubles is the
   rule).
3. **Core abundance per sample:** the sum of the core features' relative
   abundances in that sample (microbiome's `core_abundance()`), always on
   proportions whatever `norm`; with groups, each sample's own group's core.
   A second, tiny kernel call is not needed: compute it in R from the core
   features' columns via `C_comp_bar_segments()` (each core feature as its
   own segment), or add an optional per-sample output to the kernel when
   writing it.
4. **Grids for the plots:** `n_present` over `detections` is already the
   prevalence grid; core sizes over `detections` × `prevalences` are counts
   of features passing each pair, in R.

### Result

`c('ecodive_core_features', 'data.frame')`, one row per feature (per group
and feature with `groups`) with a non-zero value in at least one of the
(group's) samples, ordered by group, then `core` first, then `prevalence`
descending, then `mean_abundance` descending, ties in input order
(`order(method = 'radix')`):

`group` (with `groups`), `feature`, `n_present`, `prevalence`,
`mean_abundance`, `median_abundance`, `core`.

Attributes (rule 1, results and the settings that qualify them):
`method = 'core_features'`, `detection`, `prevalence`, `norm`, `n_samples`
(named by group), `n_absent` (features absent from all samples, per group),
`core_abundance` (named per sample; `NA` for left-out samples),
`detections`, `prevalences`, `n_present_grid` (integer, rows as the table's
rows, one column per detection), `core_sizes` (detections × prevalences;
a list by group with `groups`). `display`: `title = "Core features"`. Print
with `print_table_result` and a header from `print_df_label()`: "Core
features: 23 of 412 in at least 50% of samples above 0" (per group with
`groups`).


## Reference implementations

- **Port:** q2-feature-table's rule and grid (the inclusive count and the
  0.5–1 fractions) and microbiome's per-sample core abundance and
  detection grid. Short rules restated, not code: no notice or
  `inst/COPYRIGHTS` stanza is needed unless code is copied; cite both in the
  docs. If q2's seven-number summary is added (open question 3), it is
  R's `quantile(type = 7)`, the same as pandas' default.
- **Fixtures** (`data-raw/expected/core_features.r`, `.py`):
  - microbiome 1.35.x (Bioconductor, scratch library) on a phyloseq object
    built from `ex_counts`-like data, with
    `microbiome::transform(x, 'compositional')`: `prevalence(detection =)`
    at several detections; `core_members()` and `core_abundance()` with
    `include.lowest = TRUE` (inclusive on both sides) and with prevalences
    that don't fall on a whole number of samples (where strict and
    inclusive agree); `plot_core(plot.type = 'heatmap',
    detections = <ecodive's grid>)$data` for the prevalence grid.
  - q2-feature-table's `_get_core_features()` logic in a short Python
    script on the same table (biom + pandas only; no QIIME 2 install
    needed for the rule): the core features at each of the 11 fractions,
    their counts, and (if kept) the seven-number summaries.
  - mia `getPrevalence()` / `getPrevalent()` only if microbiome's install
    fails (same rules).
- **Differences** to document: microbiome's strict `> 50%` (ecodive: at
  least 50%); microbiome's default detection differs between
  `core_members()` (1%) and `core_abundance()` (0.1%), ecodive has one;
  microbiome's `plot_core(plot.type = "lineplot")` multiplies `prevalences`
  by 0.01 (`p.seq <- 0.01 * prevalences * ncol(data)`), so with prevalences
  in [0, 1] as its docs ask, every line counts features present in about one
  sample; ecodive's size plot uses the fractions as given; q2 counts only
  non-zero counts (ecodive's `norm = 'none', detection = 0`).


## Plotting

Follows [README.md](README.md) § "Result attributes and plots". Title
"Core features" (counts have no title). `plot(x, type =, group =,
n_features = 30, ...)`:

- `type = 'detection'` (the default without groups): microbiome's
  `plot_core()` heatmap. Rows: the `n_features` features with the largest
  sum of prevalences over `detections` (microbiome's order), most at the
  top; columns: the detections, labelled in percent (`norm = 'percent'`) or
  counts; colour: prevalence from 0 to 1, `hcl.colors(64, 'YlGnBu', rev =
  TRUE)`, key by `dist_plot_key()`. A vertical line marks `detection`, and
  core features' names are bold. Reads `n_present_grid`, `n_samples`,
  `detections`. With groups, `group` picks one (default the first, named in
  the subtitle).
- `type = 'groups'` (the default with groups): features × groups heatmap of
  prevalence at `detection`, dots on the core cells; rows the union of the
  groups' core features (up to `n_features`, by largest prevalence).
- `type = 'size'`: core size (y) against the prevalence threshold (x, the
  `prevalences`), one line per detection for up to 5 of them (always
  including `detection`; q2's figure is the line for 0); with groups, one
  line per group at `detection`. Reads `core_sizes`.
- `type = 'abundance'`: the per-sample core abundance as a strip chart, one
  strip per group (as `plot.ecodive_ord()`'s one-axis case). Reads
  `core_abundance`.

All drawn with `image()` / `plot.default()` through `plot_do()`, margins
restored on exit, as `plot.ecodive_dist()`.


## Tests (`test-core_features.r`)

- Fixtures: prevalences and the prevalence grid at 1e-15 (they are ratios
  of integers); core members and core abundance (1e-12) against microbiome;
  core sets at q2's 11 fractions against the Python script.
- Direct formulas in the test: `rowSums(t(P) > d) / n` on a dense
  proportion matrix; medians against `apply(P, 2, median)`; the inclusive
  boundary (prevalence exactly k / n is core).
- `cpus` 1, 2, 4 identical; dense, `dgCMatrix`, `dgTMatrix`, slam and both
  margins identical (the kernel's whole output, not just the table).
- Edge cases: one sample; a feature in every sample; `prevalence = 0` (every
  present feature is core) and 1; `detection` at or above the largest value
  (empty core: the table has no core rows, `core_abundance` is 0, a note in
  the print header); a group of one sample; an `NA` group; zero-total
  samples (warning); `norm = 'clr'` (error); `detection = 1` with
  `'percent'` (error); proportions given as input with `norm = 'none'`
  (allowed: detection in their units).
- `plot()` of each type under `pdf(NULL)`; `display$title` used.
- Smoke line: `core_features(ex_counts)`.


## Docs

Rd in a new pkgdown subsection **"Shared and core features"** under
"Plotting and Printing" (with `shared_features()`), or under "Community
Assembly" if the user prefers (open question 4). Explain the rule (strict
detection, inclusive prevalence), what the defaults are and why they
differ from microbiome's, Neu et al.'s advice to look across thresholds
(the default plot), that prevalence depends on sequencing depth (compare
cores at equal depth or by relative abundance; `rarefy()`), and
"Differences from microbiome and q2-feature-table" as above. Cite Shade &
Handelsman (2012) for the concept. NEWS.


## Open questions

1. **Ask the user:** the prevalence boundary. q2 is inclusive (in at least
   50% of samples, as papers phrase it); microbiome and mia are strict
   (more than 50%) unless `include.lowest = TRUE`, which also makes their
   detection inclusive. Recommended: inclusive prevalence, strict detection
   (so `detection = 0` means present), with the difference documented. An
   `include_lowest` argument would match microbiome exactly in both modes.
2. **Ask the user:** defaults `detection = 0`, `prevalence = 0.5` (q2's and
   mia's), or microbiome's `detection = 0.01`? Neu et al. report 100%
   occupancy as the most common choice in papers.
3. **Ask the user:** add q2's seven-number summary (2–98th percentiles of
   each core feature's counts) as columns? The kernel's sorted values give
   any quantile cheaply; recommended only if users ask, since `median` is
   already there.
4. **Ask the user:** pkgdown placement and whether to also export
   `core_abundance()` as its own function (microbiome users know it), or keep
   it as the `core_abundance` attribute (recommended).


## Later

- **Abundance-occupancy core** (Shade & Stopnisek 2019): rank features by
  occupancy (or, for time series, by site-specific occupancy and
  replicate consistency), add them one at a time and measure the share of
  each sample pair's Bray-Curtis similarity the subset explains, stopping
  at the last increase of at least 2% (or the elbow); then compare the
  core's occupancy-abundance with Sloan's neutral model. It needs this
  plan's kernel, `bray()` on subsets and `neutral_model()` (item 51), and
  ports from ShadeLab's MIT script. It is a separate method with its own
  plot (`core_occupancy()`), so it waits for this one; uptake is modest
  (Europe PMC `("abundance-occupancy" OR "occupancy-abundance") AND
  (microbiome OR microbiota) AND PUB_YEAR:[2022 TO 2026]`: 129; Shade &
  Stopnisek 227 citations).
- Temporal (persistence) cores over `subjects` / `states`, as the
  longitudinal functions take them.


## References

- Shade, A., & Handelsman, J. (2012). Beyond the Venn diagram: the hunt for
  a core microbiome. *Environmental Microbiology*, 14(1), 4–12.
  doi:10.1111/j.1462-2920.2011.02585.x
- Neu, A. T., Allen, E. E., & Roy, K. (2021). Defining and quantifying the
  core microbiome: challenges and prospects. *PNAS*, 118(51), e2104429118.
  doi:10.1073/pnas.2104429118
- Risely, A. (2020). Applying the core microbiome to understand
  host–microbe systems. *Journal of Animal Ecology*, 89(7), 1549–1558.
  doi:10.1111/1365-2656.13229
- Shade, A., & Stopnisek, N. (2019). Abundance-occupancy distributions to
  prioritize plant core microbiome membership. *Current Opinion in
  Microbiology*, 49, 50–58. doi:10.1016/j.mib.2019.09.008
- Bolyen, E., Rideout, J. R., Dillon, M. R., et al. (2019). Reproducible,
  interactive, scalable and extensible microbiome data science using QIIME
  2. *Nature Biotechnology*, 37, 852–857. doi:10.1038/s41587-019-0209-9
- Lahti, L., & Shetty, S. (2017–). *microbiome R package*.
  https://github.com/microbiome/microbiome (no paper; cite the package)


## Decisions made while implementing

The user's answers to the open questions (2026-11-28):

1. **Boundary:** inclusive prevalence, strict detection (the
   recommendation): a feature is core when its value is above `detection` in
   at least `prevalence × n` samples. No `include_lowest` argument; the
   difference from microbiome is documented.
2. **Defaults:** `detection = 0`, `prevalence = 0.5` (q2's and mia's).
3. **Seven-number summary:** kept, as **one matrix attribute**,
   `quantiles`: one row per row of the result, columns `"2%"`, `"9%"`,
   `"25%"`, `"50%"`, `"75%"`, `"91%"`, `"98%"` (pandas' and
   `quantile()`'s labels), in the units of `norm`, zeros included. Like
   `n_present_grid`, it is not subset with the rows.
4. **Placement:** a new pkgdown subsection "Shared and core features" under
   "Plotting and Printing" (`core_features`, `plot.ecodive_core_features`;
   `shared_features()` joins it), and **`core_abundance()` is exported** too:
   `core_abundance(counts, groups, data, detection = 0, prevalence = 0.5,
   norm = 'percent', margin, cpus)`, documented on `core_features()`'s page,
   returning one value per sample in their order (named when they are),
   `NA` for samples left out, 0 when the core is empty (microbiome: `NA`).

Made while implementing:

5. **The shared kernel** is `C_feature_prevalence()` in
   `src/feature_prevalence.c`, with the plan's arguments plus `probs`
   (before `cpus`) and an extra `quantiles` output:

   ```
   .Call(C_feature_prevalence, counts, margin, norm, group, n_groups,
         detections, probs, cpus)
     -> list(n_present = integer G x D x T,  # samples with value > detections[t]
             sum       = double  G x D,      # in sample order
             median    = double  G x D,      # R's median(), zeros included
             max       = double  G x D,
             quantiles = double  G x D x Q,  # R's quantile(type = 7) at probs
             n_samples = integer G)
   ```

   `norm` is `NORM_NONE` or `NORM_PERCENT` (an error otherwise); `group` is
   0 .. G − 1 per sample, or −1 to leave it out; `detections` may be in any
   order (each is a binary search), and a negative detection also counts the
   zeros; `probs` may be empty (`numeric(0)`). Stored zeros count as zeros,
   negative values are handled (their order statistics are right), and a
   group with no samples gets `NaN` order statistics. The kernel is general
   enough for `abundance_heatmap()`'s ranks (`median`, `max`, prevalence at
   detection 0, with G = 1) and `shared_features()`'s presence per group
   (`n_present` at one detection, `sum` / `n_samples` for mean abundance).
   `C_neutral_stats()` is left as it is.
6. **Rounding of `prevalence × n`:** `core_needed(p, n) = max(1, ⌈p n −
   10⁻⁹ max(1, n)⌉)`. The plan's own example (0.5 × 20) doesn't round, nor
   does 0.55 × 20; where q2's floating point does push a product above a
   whole number (0.85 × 60 = 51.000000000000007, and at n = 100, 120, 140,
   180, 200 up to n = 200) q2 asks for one more sample. The fixture has 60
   samples to show it, and the test asserts that exact difference; it is
   listed under "Differences".
7. **Core abundance** comes from `C_comp_bar_segments()` (one call per
   group, the core features as one segment), not from the kernel: the core
   is known only after the kernel's pass.
8. **Attributes with groups:** `core_abundance` is a list by group (each
   group's samples, zero-total ones `NA`); a new attribute `n_left_out` (the
   samples left out: all zeros, or `NA` group) gives the plots' "k samples
   left out" note, which the result could not otherwise tell. `core_sizes`
   is a list by group, as planned.
9. **The default detection grid** needs the largest value, before the
   kernel's pass: it is read from `C_normalize()`'s triplets of the samples
   used (an O(nnz) copy, only when `detections = NULL`). When nothing is
   above 0.001 (or 1, with `'none'`) the grid is `0` (and `detection`). The
   kernel is always also run at detection 0, so that rows (features with a
   non-zero value) and `n_absent` don't depend on the grid.
10. **`norm`** accepts prefixes and any case (`'NONE'`, `'perc'`), as
    `validate_norm()` does.
11. **Printing:** `print_df_label()` asks `core_features_label()` first,
    whose header starts with the title (`display$title`, so a relabelled
    result keeps its name): "Core features: 6 of 6 features in at least 50%
    of samples above 0", and with groups one line per group ("  A: 5 of 6
    (2 samples)").
12. **Plots:** `type = 'detection'` outlines the column of `detection` with
    a box rather than drawing a line through it (which would hide its
    colours); its rows are ordered as microbiome's (by the sum of
    prevalences), with ties in the result's order rather than the table's
    (documented). `type = 'size'` draws up to 5 detections at
    `round(seq(1, T, length.out = 5))` of the grid, `detection` replacing
    the nearest. `type = 'abundance'` is a strip chart without jitter
    (jitter would use R's RNG). `col` in `...` replaces the heatmaps'
    palette.
13. **Licensing:** the supervising session asked for the full porting
    treatment even though only rules are restated: q2-feature-table's
    BSD-3 and microbiome's BSD-2 notices are in the headers of
    `R/core_features.r` and `src/feature_prevalence.c`, `inst/COPYRIGHTS`
    has a stanza for both files, the QIIME 2 team's `Authors@R` comment
    names `core_features()`, and Leo Lahti, Sudarshan Shetty and Jarkko
    Salojarvi are added as `cph`. mia was not read.
14. **References:** microbiome **1.24.0** (Bioconductor 3.18, the release
    for this container's R 4.3.3) made the fixtures; its `core_members()`,
    `plot_core()`, `core_heatmap()` and `core_matrix()` are identical to
    1.35.2's, and `prevalence()` and `core_abundance()` differ only in how
    they unwrap a phyloseq object. q2-feature-table 2026.10.1's
    `_visualizer.py` (identical to `dev`'s) was loaded on its own with
    biom-format 2.1.18, pandas 3.1.1 and numpy 2.5.5.
15. **One kernel, merged with item 43's.** Item 43 (`abundance_heatmap()`)
    landed its own 7-argument `C_feature_prevalence()` first. This item's
    is a superset of it (the same outputs, plus `probs` / `quantiles`,
    negative values and negative detections), so it is the one kept:
    `ah_rank_stat()` and `test-abundance_heatmap.r`'s `kp()` pass
    `numeric(0)` for `probs`, and an empty group's order statistics are
    `NaN`, as item 43's tests expect.


## Outcome (from the implementing session's final report)

- **Commits:** 612b8cc (`core_features()`, `core_abundance()`, the kernel,
  plots, tests, fixtures, docs) and dc64104 (merge with item 43's
  `abundance_heatmap()`: one kernel kept, see decision 15).
- **Tests:** CRAN suite 602 results, full suite 42,038, all OK on the
  merged tree (baseline before this item: 596 and 41,090). Coverage of
  `R/core_features.r` and `src/feature_prevalence.c` is 100%.
  `R CMD check --no-manual --ignore-vignettes`: 1 NOTE (installed size,
  as before).
- **References:** q2-feature-table 2026.10.1: all core sets at its 11
  fractions for 60 and 30 samples equal (apart from the documented 0.85 ×
  60 case, asserted), seven-number summaries to 2.1e-16 relative.
  microbiome 1.24.0: the prevalence grid exactly (3 subsets × 20
  detections × 40 features), core members in all 84 (detection,
  prevalence, include.lowest) cases, core abundance to 3.6e-16 relative,
  `plot_core()`'s row order to its sums.
- **Kernel interface** (for `shared_features()`, item 67):
  `.Call(C_feature_prevalence, counts, margin, norm, group, n_groups,
  detections, probs, cpus)` → `list(n_present` G × D × T, `sum`, `median`,
  `max` G × D, `quantiles` G × D × Q, `n_samples` G`)`; see decision 5.
  `shared_features()` needs one call with T = 1 and `probs = numeric(0)`;
  `core_needed()` in `R/core_features.r` gives the inclusive prevalence
  rule.
- **Open:** none known. `shared_features()` should reuse `core_input()`'s
  checks (or factor them out) so the two functions take `detection`,
  `prevalence` and `norm` the same way.
