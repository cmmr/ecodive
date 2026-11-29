# `shared_features()`: features shared by groups, with Venn and UpSet plots

**Priority:** 67 (added 2026-11-28). **Tier:** formula (set counting) +
port of layout ideas (UpSetR MIT, UpSetPlot BSD-3, ComplexUpset MIT);
MicEco, VennDiagram, ggVennDiagram and ampvis2 are output-only. References
checked 2026-11-28:

| Reference | Licence (how verified) | Use |
|:----------|:-----------------------|:----|
| MicEco 0.10.0 `ps_venn()` (github.com/Russel88/MicEco) | GPL (≥ 3) (`DESCRIPTION` "GPL (>= 3) \| file LICENSE"; `LICENSE` is the GPL-3 text) | **output-only**; only `man/ps_venn.Rd` read: `fraction = 0` ("the fraction (0 to 1) of samples in a group in which the taxa should be present"), `weight = FALSE` (overlaps weighted by abundance), `relative = TRUE`; draws with eulerr; `plot = FALSE` returns the shared and unique taxa |
| ampvis2 2.8.11 `amp_venn()` (github.com/KasperSkytte/ampvis2) | AGPL-3 + file LICENSE (`DESCRIPTION`) | output-only; Rd read: at most 3 groups; `cut_a = 0.1` (abundance cutoff, %), `cut_f = 80` (frequency cutoff, %) |
| VennDiagram 1.8.2 | GPL-2 (CRAN `DESCRIPTION`) | docs only (not needed) |
| ggVennDiagram 1.5.7 | GPL-3 (CRAN `DESCRIPTION`) | docs only (not needed) |
| eulerr 8.4.3 | **MIT** (CRAN `DESCRIPTION` "MIT + file LICENSE"; `LICENSE` "YEAR: 2026, COPYRIGHT HOLDER: Johan Larsson") | not now: area-proportional Euler diagrams are "Later" (a permissive port is possible then) |
| **UpSetR** 1.4.1 (github.com/hms-dbmi/UpSetR) | **MIT** (CRAN `DESCRIPTION` "MIT + file LICENSE"; `LICENSE` "YEAR: 2015, COPYRIGHT HOLDER: Jake Conway & Nils Gehlenborg, Harvard Medical School") | layout and defaults read in `R/upset.R`: `nintersects = 40`, `order.by = c("freq", "degree")`, `mb.ratio = c(0.70, 0.30)`, empty intersections hidden; fixture counts (`fromList()`) |
| **ComplexUpset** 1.3.3 (github.com/krassowski/complex-upset) | **MIT** (CRAN `DESCRIPTION`; `LICENSE` "YEAR: 2021, COPYRIGHT HOLDER: Michał Krassowski") | defaults read: `mode = 'distinct'` (exclusive intersections), `sort_intersections_by = 'cardinality'`, `sort_sets = 'descending'`; the four modes (exclusive / inclusive intersection / union) |
| **UpSetPlot** (github.com/jnothman/UpSetPlot) | **BSD-3** (`LICENSE`: "New BSD License, Copyright (c) 2018-2024 Joel Nothman") | defaults read in `upsetplot/plotting.py`: `sort_by = "degree"`, `sort_categories_by = "cardinality"`; Python fixture counts |
| ComplexHeatmap 2.25.3 `make_comb_mat()` | **MIT** (`DESCRIPTION` "MIT + file LICENSE"; `LICENSE` "YEAR: 2020, COPYRIGHT HOLDER: Zuguang Gu") | fixture counts in modes `"distinct"`, `"intersect"`, `"union"` |
| Existing ecodive code: `varpart_layout()` (`R/plot_varpart.r`) and `varpart_regions()` (`R/varpart.r`): Venn shapes and label positions for 2, 3 and 4 sets; the kernel of [core_features.md](core_features.md) | MIT (ecodive) | **reuse** |

Read [README.md](README.md) first, and [core_features.md](core_features.md):
"present in a group" here is its core rule applied per group, and its C
kernel (whichever of the three plans lands first writes it) does the only
pass over the table.


## What it is

"How many ASVs does each group have, and how many do they share?" is
answered in most microbiome papers with a Venn diagram, and increasingly
with an UpSet plot once there are more than three groups (Lex et al. 2014;
Conway et al. 2017). The computation is small: decide which features each
group has, then count the features in every exclusive combination of
groups. ecodive has no such function; users reach for MicEco, ampvis2,
VennDiagram or UpSetR, each with its own rule for "present".

**What "present in a group" means** varies, and the counts depend on it
heavily:

| Rule | Who uses it |
|:-----|:------------|
| any read in any of the group's samples | most papers; MicEco's default (`fraction = 0`) ✱ |
| present in at least a fraction of the group's samples (a per-group core) | MicEco `fraction`; the core-microbiome literature (50–100%, Neu et al. 2021) |
| above an abundance cutoff in a fraction of samples | ampvis2 (`cut_a = 0.1`%, `cut_f = 80`%) ✱ |

With "any read", a group's set grows with its number of samples and their
depth, so unequal groups give misleading Venns; Shade & Handelsman (2012)
make the same point about Venn-based cores. The function takes both a
`detection` and a `prevalence`, defaulting to "any read" (open question 1),
and the docs explain the bias and suggest equal depths (`rarefy()`) and a
prevalence above 0.

**Demand** (retrieved 2026-11-28): Europe PMC `("Venn diagram" OR "Venn
diagrams") AND (microbiome OR microbiota) AND PUB_YEAR:[2022 TO 2026]`:
20,134; restricted with `AND (OTUs OR ASVs OR taxa OR genera)`: 14,324;
`(UpSetR OR "UpSet plot" OR "UpSet plots" OR ComplexUpset) AND ...`: 1,936
(the bare word `UpSet` gives 3,392 but includes ordinary English);
`("shared OTUs" OR "shared ASVs" OR "unique OTUs" OR "unique ASVs") AND
...`: 6,625; `(ggVennDiagram OR VennDiagram OR eulerr OR ps_venn OR MicEco)
AND ...`: 1,295. OpenAlex citations 2022–26: UpSetR (Conway et al. 2017)
2,563 (W2952615074); UpSet (Lex et al. 2014) 1,623 (W1973012451);
VennDiagram (Chen & Boutros 2011) 2,062 (W2050345155); ggVennDiagram (Gao
et al. 2021) 511 (W3198684761). **Demand 5** (over 7,000 mentions: a
default figure). **Effort 2** (counting is trivial; the UpSet layout in
base graphics is the work). **D − E = 3.**


## Names

- `shared_features()`: says what is computed; "features" as in
  `core_features()`, whose per-group rule it applies. `venn()` or `upset()`
  would name the plot, not the result, and would collide with gplots'
  `venn()`, UpSetR's `upset()` and ComplexUpset's `upset()`. MicEco's is
  `ps_venn()`, ampvis2's `amp_venn()`: no masking.
- Arguments from the glossary: `counts`, `groups`, `data`, `margin`, `norm`
  (`'percent'` or `'none'`), `cpus`; `detection` and `prevalence` from
  [core_features.md](core_features.md). Plot arguments: `type`,
  `weighted` (the glossary's "weight by abundance", item 72),
  `n_intersections` (`n_<unit>` rule; UpSetR's `nintersects`), `order_by`
  (UpSetR's `order.by`), `col`. Add the new ones to
  [parameter_names.md](parameter_names.md) §1.


## Design

### Signature

```r
shared_features(counts, groups, data = NULL, detection = 0, prevalence = 0,
                norm = 'percent', margin = 1L, cpus = n_cpus())
```

- `groups` is required: at least 2 groups with samples (a factor's level
  order, else sorted; `NA` samples left out, counted in the subtitle).
- Feature j is **in** group g when \eqn{k_{gj} \ge \max(1, \lceil p\,
  n_g \rceil)}, with \eqn{k_{gj}} the number of the group's \eqn{n_g}
  samples whose value is above `detection` (strict) and \eqn{p} =
  `prevalence` (inclusive), exactly as `core_features(groups =)` decides
  `core`. `prevalence = 0` is "any read" (with `detection = 0`).
- `norm`: as in `core_features()` (`detection` as a relative abundance, or
  in counts).

### Algorithm

1. One call of `C_feature_prevalence()` (T = 1, the `detection`) gives
   \eqn{k_{gj}}, \eqn{n_g} and each feature's sum of proportions per group.
   (For `detection = 0` the existing `C_neutral_stats()` already gives
   \eqn{k_{gj}}; use the new kernel anyway so there is one code path.)
2. `presence`: a D × G logical matrix. Features in no group are counted
   (`n_absent`) and dropped.
3. Each remaining feature's pattern as an integer code \eqn{\sum_g 2^{g-1}
   [\text{in } g]} (exact in a double up to G = 52; beyond that, a
   character key of `0`/`1`), tabulated with `tabulate()` / `match()`. Each
   distinct code is an **exclusive** intersection (the features in exactly
   those groups): the regions of a Venn diagram, and the bars of UpSetR's
   and ComplexUpset's default (`"distinct"`) mode.
4. `mean_abundance` of a region: the sum over its features of each
   feature's mean relative abundance over all the grouped samples (each
   sample weighted equally); its `share` is that over the same sum for all
   present features. ✱ MicEco's `weight = TRUE` is settled from outputs;
   if it weights differently (per group, or by counts), match it with a
   documented note, or keep this definition and list the difference.

**Is threaded C worth it?** Only the one pass over the table, which the
shared kernel already threads (O(nnz)). Everything after it is O(D G) on a
logical matrix, vectorized in R; even D = 10⁶ and G = 20 is a fraction of a
second. No further C.

### Result

`c('ecodive_shared_features', 'data.frame')`, one row per non-empty
exclusive intersection, ordered by `n_features` (descending), then
`degree`, then the groups' order (deterministic):

`groups` (the member groups joined by " & "), `degree`, `n_features`,
`share_features` (of all present features), `mean_abundance`,
`share_abundance`.

Attributes: `method = 'shared_features'`, `detection`, `prevalence`, `norm`,
`n_samples` (per group), `set_sizes` (features in each group), `patterns`
(logical intersections × groups, rows as the table), `members` (a list of
feature names per row), `presence` (the D × G matrix, rows named by
feature), `n_absent`. `display`: `title = "Shared features"`. Print with
`print_table_result` and a header ("Shared features of 3 groups: 412
features in any group, 57 in all").

A helper `as.list()` method is not needed: `attr(x, 'members')` is the
list, as MicEco's `plot = FALSE` returns.


## Reference implementations

Fixtures in `data-raw/expected/shared_features.r` (and `.py`):

- **MicEco `ps_venn(plot = FALSE)`** on a phyloseq object of a small table
  with 2, 3 and 4 groups of unequal size: `fraction` 0, 0.5 and 1, `weight`
  `FALSE` / `TRUE`. Settles ✱: whether `fraction = 0` means "in at least
  one sample", whether `fraction` is inclusive, and what `weight` sums.
- **ampvis2 `amp_venn(detailed_output = TRUE)`** with its defaults and with
  `cut_a = 0, cut_f = 0`: settles ✱ what `cut_a` (per sample or mean) and
  `cut_f` mean, so the docs can say which `detection` / `prevalence`
  reproduce it (or that none does).
- **Counting cross-checks** (permissive, exact): UpSetR `fromList()` then
  the intersection sizes of the distinct mode; ComplexHeatmap
  `comb_size(make_comb_mat(lst, mode = "distinct"))` (and `"intersect"` /
  `"union"` for the "Later" modes); UpSetPlot `from_contents()` in Python.
  All take the membership lists ecodive computes, so they test step 3.
- The Venn and UpSet layouts are ecodive's own drawings: no reference
  output to match beyond the counts.


## Plotting

Follows [README.md](README.md) § "Result attributes and plots". Title from
`display$title`; subtitle states the rule ("present in any sample of the
group", or "in at least 50% of the group's samples above 0.1%") and the
left-out samples.

```r
plot(x, type = c('auto', 'venn', 'upset'), weighted = FALSE,
     n_intersections = 40, order_by = c('size', 'degree'), col = NULL, ...)
```

- `type = 'auto'`: a Venn diagram for 2 or 3 groups, an UpSet plot for 4 or
  more (open question 2). `'venn'` allows 2–4 groups (an error beyond).
- **Venn:** `varpart_layout(k)` gives the circles (ellipses for 4) and each
  region's label point, keyed by `varpart_regions(k)`'s sets; the same
  drawing code as `plot.ecodive_varpart()` (refactor its shape loop into a
  shared `plot_venn_shapes()` so both use it). Each region shows its count,
  with its share of all present features below in smaller type;
  `weighted = TRUE` shows the share of mean relative abundance instead
  (MicEco's `weight`). Empty regions show 0. "In no group: n" goes where
  varpart writes the residuals. Group names and colours from `col` (default
  `plot_palette(k)`), with the varpart fills (`adjustcolor(alpha.f =
  0.15)`). Regions are not to scale, as in varpart; the docs say so.
- **UpSet** (base `layout()` with two rows and two columns, heights
  `c(0.7, 0.3)` as UpSetR's `mb.ratio`, widths about `c(0.25, 0.75)`):
  - top right: one bar per intersection, its count above it; the
    `n_intersections` largest, ordered by `order_by = 'size'` (descending,
    UpSetR's `"freq"` and ComplexUpset's `"cardinality"`) or `'degree'`
    (UpSetPlot's default), ties by the other key then group order;
  - bottom right: the matrix, one row per group (in level order), a filled
    dot (`pch = 16`, dark grey) where the intersection includes the group and
    a light dot (`grey85`) where it doesn't, with a vertical segment joining
    the filled dots; alternate rows shaded lightly;
  - bottom left: each group's set size as a horizontal bar growing to the
    left, coloured by `col` (default dark grey), group names between it and
    the matrix;
  - `weighted = TRUE`: bar heights are `share_abundance` (in percent).
  - Empty intersections are not drawn (UpSetR's default).
- Margins and `layout()` restored on exit, as `composition_barplot()`.


## Tests (`test-shared_features.r`)

- Counts equal MicEco's (✱ settled), and UpSetR / ComplexHeatmap /
  UpSetPlot's on the same membership lists, exactly.
- Direct formulas: `presence` against `rowsum()` of a dense 0/1 matrix by
  group; the pattern counts sum to the number of present features; each
  group's `set_sizes` equals the sum of its regions.
- `cpus` 1, 2, 4 identical; dense / `dgCMatrix` / slam / either `margin`
  identical.
- Edge cases: a group whose features are all shared; a feature in every
  group; disjoint groups; a single-sample group with `prevalence = 0.5`;
  `prevalence = 1`; `detection` above every value (every feature absent:
  an empty table and a message, and `plot()` errors helpfully); one group
  (error: "needs at least 2 groups"); `NA` samples; more than 52 groups
  (character keys) in a synthetic test.
- `plot()` under `pdf(NULL)`: Venn for 2, 3, 4 groups; UpSet for 5 and 12;
  `weighted = TRUE`; `type = 'venn'` with 5 groups (error); `par()`
  restored.
- Smoke line: `shared_features(ex_counts, c('oral', 'oral', 'skin',
  'gut'))` (`ex_counts` has 4 samples in rows: Saliva, Gums, Nose,
  Stool).


## Docs

Rd in the pkgdown subsection "Shared and core features" (with
`core_features()`; see its open question 4). Explain the presence rule,
the sample-size and depth bias of "any read" (and what a prevalence above 0
does about it), exclusive regions (a Venn region and an UpSet bar count the
features in exactly those groups), that the Venn is not to scale, and how
to reproduce MicEco's and ampvis2's numbers (from the ✱ answers). Point to
`indicator_species()` for features associated with a group and to
`da_test()` for differences in abundance. NEWS.


## Open questions

1. **Ask the user:** the default rule: "any read" (`prevalence = 0`, what
   most papers and MicEco do) or a per-group core (`prevalence = 0.5`, less
   biased by group size)? Recommended: `0`, matching what users compare
   against, with the bias explained in the docs.
2. **Ask the user:** `type = 'auto'` switches to UpSet at 4 groups
   (UpSetR's advice that Venns stop being readable beyond 3) or at 5
   (varpart's layout draws 4)?
3. **Ask the user:** order the UpSet rows by group order (recommended: the
   user's factor levels, as everywhere in ecodive) or by set size (UpSetR,
   ComplexUpset, UpSetPlot)?


## Later

- Inclusive intersections and unions (ComplexUpset's and ComplexHeatmap's
  other modes) as a plot option, computed from the exclusive counts.
- Area-proportional Euler diagrams (eulerr's optimizer; MIT, so portable).
- Per-group abundance panels on the UpSet plot (UpSetR's attribute plots).


## References

- Lex, A., Gehlenborg, N., Strobelt, H., Vuillemot, R., & Pfister, H.
  (2014). UpSet: visualization of intersecting sets. *IEEE Transactions on
  Visualization and Computer Graphics*, 20(12), 1983–1992.
  doi:10.1109/TVCG.2014.2346248
- Conway, J. R., Lex, A., & Gehlenborg, N. (2017). UpSetR: an R package for
  the visualization of intersecting sets and their properties.
  *Bioinformatics*, 33(18), 2938–2940. doi:10.1093/bioinformatics/btx364
- Chen, H., & Boutros, P. C. (2011). VennDiagram: a package for the
  generation of highly-customizable Venn and Euler diagrams in R. *BMC
  Bioinformatics*, 12, 35. doi:10.1186/1471-2105-12-35
- Gao, C.-H., Yu, G., & Cai, P. (2021). ggVennDiagram: an intuitive,
  easy-to-use, and highly customizable R package to generate Venn diagram.
  *Frontiers in Genetics*, 12, 706907. doi:10.3389/fgene.2021.706907
- Shade, A., & Handelsman, J. (2012). Beyond the Venn diagram: the hunt for
  a core microbiome. *Environmental Microbiology*, 14(1), 4–12.
  doi:10.1111/j.1462-2920.2011.02585.x
- Neu, A. T., Allen, E. E., & Roy, K. (2021). Defining and quantifying the
  core microbiome: challenges and prospects. *PNAS*, 118(51), e2104429118.
  doi:10.1073/pnas.2104429118
- Andersen, K. S., Kirkegaard, R. H., Karst, S. M., & Albertsen, M.
  (2018). ampvis2: an R package to analyse and visualise 16S rRNA amplicon
  data. *bioRxiv*, 299537. doi:10.1101/299537


## Decisions made while implementing

The user's answers to the open questions (2026-11-29):

1. **Default rule:** `prevalence = 0` (the recommendation): any read in any
   of the group's samples, as MicEco and most papers. The docs explain the
   group-size and depth bias, and suggest rarefying or `prevalence = 0.5`.
2. **`type = 'auto'`:** a Venn diagram for 2 or 3 groups, an UpSet plot from
   4 (UpSetR's advice).
3. **UpSet rows:** the groups' order (factor levels, else sorted), not set
   size.
4. **(asked because the brief asked for Venn renders of 2–5 sets)** A
   **five-set Venn** was added: `type = 'venn'` takes 2 to 5 groups and
   errors from 6, pointing to `type = 'upset'`.

Made while implementing:

5. **Shared argument checks.** `core_input()` (R/core_features.r) gained
   `grids = FALSE`, which skips `detections` / `prevalences` (the grids are
   then `detection` and `prevalence`). `shared_features()` and
   `core_abundance()` use it, so all three functions read `counts`,
   `groups`, `data`, `detection`, `prevalence` and `norm` identically (the
   same messages, `NA` and all-zero samples left out the same way).
   `core_abundance()` used to set local `detections <- 0` to steer it; that
   hack is gone. `groups` is required in `shared_features()` (checked before
   `core_input()`, which takes `NULL` as "no groups").
6. **One kernel call:** `C_feature_prevalence()` with T = 1 (the
   `detection`), `probs = numeric(0)`; `presence` from `core_needed()`. No
   new C. Each feature's abundance is MicEco's (decision 21).
7. **Groups with no samples** (all their samples have zero totals) are kept,
   with set size 0, so the result still has every level; the error needs
   fewer than 2 groups **with samples** ("needs at least 2 groups with
   samples; `groups` has 1 ('C')").
8. **Pattern keys:** a double sum of `2^(g-1)` up to 52 groups (a loop, not
   `%*%`, so no BLAS), strings of 0/1 beyond (tested with 60 groups).
9. **Row order:** `n_features` descending, then `degree` ascending, then
   combinations of earlier groups first (lexicographic on the groups,
   `order(method = 'radix')`), as the plan said.
10. **New column `n_inclusive`** (not in the plan): the features in all of
    a row's groups, whatever else they are in (ComplexUpset's "inclusive
    intersection", ComplexHeatmap's `mode = 'intersect'`). The brief asked
    for inclusive counts to be matched, and "how many do A and B share" is
    often meant inclusively. Computed by a superset-sum (zeta) transform over
    the 2^G combinations when G ≤ 20 and R² > 2^G, else by comparing rows
    (`shared_inclusive()`; both paths tested equal). Only the rows of the
    table (non-empty exclusive intersections) get one; drawing inclusive
    intersections stays under "Later".
11. **Attributes:** as planned, plus `n_left_out` (as `core_features()`), and
    `members` named by the `groups` strings. `[` keeps a data frame's
    attributes, so the print header counts from `presence` (still whole),
    and `plot()` refuses a result whose rows no longer match `patterns`.
12. **Nothing present:** a 0-row table (all attributes, `patterns` 0 × G)
    and a `message()`; `plot()` errors ("no features in any group to plot:
    lower `detection` or `prevalence`").
13. **Print header:** "Shared features of 3 groups: 412 features in any
    group, 57 in all", then "Present: above 1% in at least 50% of the
    group's samples" (`shared_rule()`), the title from `display$title`.
14. **Venn plot:** the shape loop of `plot.ecodive_varpart()` became
    `plot_venn_shapes()`, and `varpart_layout()` became `venn_layout()` (used
    by both; `test-plot.r`'s layout checks now cover k = 2..5). Counts are
    drawn with their share below in smaller grey type, except for 5 groups,
    whose smallest regions only fit the count. The subtitle is the rule, then
    "% of N features" (or "% of mean abundance"), then left-out samples.
15. **The five-set layout:** five congruent ellipses (semi-axes 1 and
    0.545), centres 0.277 from the origin, each turned 72° from the last,
    clockwise from the top, tilted −73.3° for the first. The size, offset and
    tilt were found numerically (a grid, then Nelder–Mead from many starts)
    to maximise the smallest region's inscribed circle, using that the
    distance from a point to its region's edge is its distance to the nearest
    ellipse. All 31 regions exist; the smallest inscribed radius is 0.056
    (the five-way centre 0.43). Each label sits at its region's widest point
    (the pixel farthest from every ellipse on a 260 × 260 grid), coordinates
    rounded to 3 decimals; the test checks each label lies in exactly its
    sets' ellipses and each name in none. This is ecodive's own layout, not
    a copy of VennDiagram's (never read).
16. **UpSet plot:** base `layout()` with the empty top-left cell; the
    matrix's share of the height grows with the groups
    (`min(0.55, max(0.3, 0.05 G))`, so 0.3 = UpSetR's `mb.ratio` up to 6
    groups); the group names sit in the matrix's left margin, between the
    set-size bars and the dots; title and subtitle in the outer margins;
    `main`/`sub` from `...` replace them; the rest of `...` goes to the
    bars' `plot.default()`. Integer ticks only on the count axis. `col`
    colours the set-size bars (default dark grey). `par(mai, mfrow, oma,
    cex)` restored, which the tests check.
17. **`order_by = 'degree'`:** degree, then size, then the groups' order, as
    the plan said. **UpSetPlot's** `sort_by = 'degree'` breaks ties by the
    groups (first group as the lowest bit), not by size; the test checks the
    sequence of degrees only. With `'size'`, the sizes in turn equal
    UpSetPlot's `sort_by = 'cardinality'` (its ties differ too; UpSetR's and
    ComplexHeatmap's ties differ from both). `shared_upset_rows()` holds the
    order, so the test can check it without drawing.
18. **Licensing:** no code was copied from UpSetR, ComplexUpset or
    UpSetPlot (only the layout ideas the plan lists), so no notices,
    `inst/COPYRIGHTS` stanza or `Authors@R` entry; the file header credits
    them. The fixture script calls UpSetR's internal `Counter()` (MIT; read
    to see how `upset()` calls it) to get its counts. VennDiagram and
    ggVennDiagram were only run.
19. **MicEco and ampvis2.** The permission classifier first refused to
    install MicEco (`R CMD INSTALL` and `install.packages()` of the tarball
    built from jsDelivr's files). The user then allowed a retry, which worked:
    MicEco 0.10.0 (GitHub `master` as jsDelivr served it on 2026-11-29) with phyloseq 1.46.0. Only
    its `man/ps_venn.Rd` was read. ampvis2 2.8.11 (from jsDelivr, `main`)
    was refused at first (`R CMD INSTALL --library=<scratch>
    ampvis2.tar.gz`); the user then asked for it to be installed, which
    worked (decision 22). Only its `man/amp_venn.Rd` was read.
20. **Reference versions:** UpSetR 1.4.1, VennDiagram 1.8.2 and
    ggVennDiagram 1.5.7 from CRAN; ComplexHeatmap 2.18.0 (Bioconductor 3.18,
    Ubuntu's package, for this container's R 4.3.3, not 2.25.3); UpSetPlot
    0.9.0 with pandas 3.1.1. VennDiagram's `calculate.overlap()` gives
    inclusive counts for 2 sets (each set and their intersection) and
    exclusive regions for 3 to 5; the fixture keeps the 2-set case as
    `venndiagram_inclusive`.
21. **MicEco's ✱ answers, from its outputs** (all 4 groupings × fractions
    0, 1/3, 0.5, 0.8 and 1, on the counts themselves, so the rule is tested
    too):
    - `fraction = 0` is "in at least one sample", and `fraction` is
      **inclusive** (exact boundaries such as 0.5 × 6, 1/3 × 9 and 0.8 × 5
      agree): `ps_venn(fraction = p, plot = FALSE)`'s regions are exactly
      `shared_features(prevalence = p)`'s `members` in all 19 cases MicEco
      runs. (It errors at `fraction = 1` with 2 groups: "second argument
      must be a list".)
    - **`weight = TRUE`** gives each feature its mean value in each group
      **it is in**, summed over those groups and divided by the number of
      groups (each group counts equally; abundance in groups where the
      feature doesn't count as present is dropped), on relative abundances
      (`relative = TRUE`) or counts (`FALSE`). Matched to 2e-16 by probing
      candidates. The plan's sample-weighted mean over all grouped samples
      (which I first wrote) agreed only at `fraction = 0`, so
      `mean_abundance` now follows MicEco: the fixture's weighted values at
      fractions 0 and 0.5 equal `mean_abundance` (`norm = "percent"` for
      `relative = TRUE`, `"none"` for `FALSE`) to 1e-13. `share_abundance`
      is it over its sum over the rows (MicEco's diagram shows the raw
      values). Groups with no samples (all zero totals) are not counted in
      the divisor.
    - The docs gain a "MicEco" paragraph: `prevalence` is `fraction`, keep
      `detection = 0`, and the weighted values are `mean_abundance`.
22. **ampvis2's ✱ answers, from its outputs** (`amp_venn(detailed_output
    = TRUE)`'s `Otutable$Shared`, each OTU's region, on the counts, 2 and 3
    groups):
    - `cut_a` is **per sample** and strict, and `cut_f` is the share of the
      group's samples, inclusive: an OTU is in a group when its relative
      abundance is above `cut_a`% in at least `cut_f`% of the group's
      samples. That is ecodive's rule with `detection = cut_a / 100`,
      `prevalence = cut_f / 100`: the regions agree in all 32 fixture cases
      (`cut_a` 0, 0.1, 1, 2 × `cut_f` 25, 50, 80, 100) and in 40 probed
      ones. The exception is `cut_f = 0`, where ampvis2 puts every OTU in
      every group (its `>= 0` holds even for an OTU in no sample of the
      group); ecodive still needs one sample. `amp_load()` drops OTUs with no
      reads, so its "Non-core" count is `n_absent` less those.
    - Its plotted percentages are a **third abundance definition**: each
      region's share of the features' mean over **all** groups of their
      group means (MicEco's sums only the groups a feature is in), with the
      non-core features in the total (it labels "Non-core: 36 (63.9%)").
      Probed on one case (3 groups, the defaults) to the plot's one decimal.
      Not adopted: `mean_abundance` stays MicEco's (decision 21), which the
      two agree with when `prevalence = 0` and `detection = 0`. The docs say
      how ampvis2's percentages differ.


## Outcome (from the implementing session's final report)

- **Commits:** 0128a6d (`shared_features()`, its `plot()` and print, the
  five-set Venn layout, `plot_venn_shapes()` / `venn_layout()` shared with
  varpart, `core_input(grids =)`, fixtures, tests, docs), and this one
  (TODO, README tick, outcome).
- **Tests:** CRAN suite 612 results, full suite 44,273, all OK on an `-O2`
  install of the tree merged with `main` (baseline before this item: 607 and
  43,448, before `main`'s test-validate fix). Coverage of
  `R/shared_features.r`, `R/plot_varpart.r` and `R/core_features.r` is
  100%. `R CMD check --no-manual --ignore-vignettes` (LANG=C.UTF-8): 1
  NOTE (installed size, as before).
- **References:** in all 24 cases (2 to 5 groups × 6 rules), the presence
  matrix equals the fixture's direct rule, and the exclusive counts equal
  UpSetR's, ComplexHeatmap's (`distinct`), VennDiagram's (3 to 5 sets),
  ggVennDiagram's and UpSetPlot's; inclusive counts equal ComplexHeatmap's
  (`intersect`) and VennDiagram's 2-set output. MicEco 0.10.0 `ps_venn()`
  on the counts: regions identical in the 19 of 20 (grouping, fraction)
  cases it runs; weighted values to 1e-13 (decision 21). UpSetPlot's
  orders agree in sizes (cardinality) and degrees; ties differ
  (decision 17). `cpus` 1, 2, 3, 4, dense, `dgCMatrix`, `dgTMatrix`, slam and
  both margins give identical results.
- **Plots** were rendered to PNG and looked at: Venn for 2, 3, 4 and 5
  groups, weighted Venn, UpSet for 4, 5, 6 and 12 groups (by size and by
  degree, weighted), and varpart's Venn unchanged.
- **ampvis2** (added after the first push, at the user's request): each
  OTU's region equals ecodive's in all 32 fixture cases (decision 22).
- **Open:** none known.
