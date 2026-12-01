# `tree_plot()`: a base-R phylogenetic tree with values on nodes and tips

**Priority:** 92 (rescored 2026-11-28 for the LEfSe cladogram:
demand 4, effort 5). **Tier:** first principles (ape, ggtree, phytools,
philr and metacoder are GPL or LGPL: none of their code is read; the
rectangular layout is textbook). *Correction (2026-11-28): ggtree 4.5.0 is
`License: Artistic-2.0` (its `DESCRIPTION`), not GPL; its layouts build on
ape's and treeio's internals, so its provenance is unclear and it is still
not read.* The LEfSe cladogram (section "LEfSe cladogram" below) ports
from LEfSe 1.1.2 (**MIT**). Read [README.md](README.md) first, and
[philr.md](philr.md) and [rpca_phylo.md](rpca_phylo.md) for the trees they
return, and [lefse.md](lefse.md) for `lefse()`.


## What it is

ecodive reads trees (`read_tree()`) and computes per-node quantities, but
cannot draw a tree:

- `rpca_phylo()` returns **loadings for every node** (tips and clades,
  named `"n<id>"`) and the tree it used (`attr(x, 'tree')`, internal nodes
  labelled with those names);
- `philr()` returns **one balance per internal node** (columns named by
  node label) and its tree (`attr(x, 'tree')`), the PhILR / gneiss
  "balance tree" (Silverman et al. 2017; Morton et al. 2017).

`tree_plot()` draws a rooted tree as a rectangular **phylogram** (x =
distance from the root) or **cladogram** (tips aligned), and puts values on
nodes and tips as coloured, sized points. That is the figure PhILR and gneiss
papers show (balances, or their group differences, on the tree), and the
natural display of `rpca_phylo()`'s clade loadings. It is also the base
that a later heat-tree or tree + heatmap display would need.

**Uptake:** PhILR 359 citations (83 Europe PMC mentions 2022–26), gneiss 274
(27); both declining (0.45× and 0.43× normalised). Phylogenetic RPCA is
young. The demand is real but small; the cost (a tree drawer from scratch)
is the largest of the compositional displays, hence last.


## Names

- `tree_plot()`: draws immediately and returns the layout invisibly (the
  `_plot` rule in [ternary_plot.md](ternary_plot.md)). Not `plot.phylo()`:
  that is ape's S3 method, and registering ecodive's would mask ape's for
  every user who has both. Not `plot_tree()` (phyloseq's, GPL;
  `ggtree`-style) nor `treePlot()` (phylobase). No collisions in
  `NAMESPACE`.
- Arguments: `tree` (as `philr()`, `rpca_phylo()`, the UniFrac metrics),
  `groups`, `data`, `axes` (one axis of an ordination, as
  [log_ratio_plots.md](log_ratio_plots.md)'s `log_ratio_features()`),
  `labels` (a count), `legend`, `col`. New: `values`, `type`
  (`'phylogram'` / `'cladogram'`), `node_labels` (a count). Add to
  [parameter_names.md](parameter_names.md) §1.


## Design

### Signature

```r
tree_plot(tree, values = NULL, type = c('phylogram', 'cladogram'),
          groups = NULL, data = NULL, axes = 1L, labels = NULL,
          node_labels = 5L, legend = TRUE, col = NULL, ...)
```

(The LEfSe cladogram adds `layout` and `clade_labels`, a taxonomy table
and a `lefse()` result as inputs, and categorical `values`: see "LEfSe
cladogram" → "(c)" below.)

### Inputs

- `tree`, one of:
  - a `phylo` (`read_tree()`, ape, or the `tree` attribute of a result);
  - an `rpca_phylo()` ordination: tree = `attr(x, 'tree')`, values =
    `attr(x, 'loadings')[, axes]` (one axis; error if `length(axes) != 1`);
  - a `philr()` matrix (`attr(x, 'method') == 'philr'`): tree =
    `attr(x, 'tree')`; values = the column means of the coordinates, or,
    with `groups` of exactly two levels (`per_sample()` / `match_rows()`
    on the matrix's sample names), mean of the second level minus mean of
    the first (a balance "effect"; the subtitle says which). Respect the
    result's orientation (`margin = 2` results are transposed: coordinates
    are rows; detect from `attr(x, 'tree')$node.label` matching
    `rownames(x)`).
- `values`: a numeric vector named by tip labels and/or internal node labels
  (`tree$node.label`); `NA` for none. Names not in the tree → error listing
  up to 5. Unnamed of length `Ntip + Nnode` → by node number (ape order:
  tips 1..Ntip, then internal nodes).

### Validation (`tree_check()`, internal)

`inherits(tree, 'phylo')`; `edge` an integer two-column matrix; `Ntip =
length(tip.label)` ≥ 2; nodes numbered 1..(Ntip + Nnode); exactly one
**root** (a parent never a child; ape numbers it Ntip + 1 but don't assume
it); every other node a child exactly once; no cycles (the preorder walk
below visits every node exactly once, else "`tree` is not a valid rooted
tree"). Polytomies are allowed (unlike `philr()`).

### Layout (first principles; `tree_layout()`, internal, `R/plot_tree.r`)

1. **Children:** `split(edge[, 2], factor(edge[, 1], levels = 1:N))`, in
   edge-matrix order (that order sets the tips' vertical order, as ape's
   "cladewise" order does).
2. **Preorder** by an explicit stack (no recursion, so 100,000-tip trees
   don't overflow R's stack): push the root; pop a node, append it, push its
   children in reverse. **Postorder** = reverse of preorder with children
   reversed, or simply process preorder backwards (every child appears after
   its parent).
3. **y (vertical):** tips in preorder get \eqn{y = N_{tip}, N_{tip}-1,
   \dots, 1} (first tip at the top). Internal nodes, in reverse preorder:
   \eqn{y = (y_{\text{first child}} + y_{\text{last child}})/2}.
4. **x (horizontal):**
   - phylogram: \eqn{x_{\text{root}} = } `tree$root.edge` (or 0), then in
     preorder \eqn{x_c = x_p + \ell_{pc}} with \eqn{\ell} the branch length.
     Needs `edge.length` with no `NA` and none negative; if `edge.length` is
     `NULL` (as `read_tree()` leaves all-zero trees), fall back to the
     cladogram with the subtitle "no branch lengths: cladogram".
   - cladogram: in reverse preorder, \eqn{h = 0} for tips and \eqn{1 +
     \max h_{\text{children}}} for internal nodes; \eqn{x = h_{\text{root}} - h}
     (all tips at the right).
5. **Segments:** one horizontal per edge, \eqn{(x_p, y_c) \to (x_c, y_c)};
   one vertical per internal node, \eqn{(x_p, \min y_c) \to (x_p, \max y_c)};
   a root edge, if any, from \eqn{(0, y_{\text{root}})}. Each drawn with a
   **single vectorised `segments()` call**.

### Drawing

- `plot.new()`, `plot.window(xlim = c(0, max(x) * (1 + label room)), ylim =
  c(0.5, Ntip + 0.5))`, label room from `strwidth()` of the tip labels;
  branches in `'grey40'`, `lwd = 1`.
- **Values:** points at the nodes (and tips) that have one, `pch = 21`,
  fill on a diverging scale symmetric about 0 (`hcl.colors(65, 'Blue-Red
  3')`, or `col` as the colour ramp), size `cex` from 0.6 to 2.5 in
  proportion to |value| (sqrt-scaled). With `legend = TRUE`, a colour key
  in the right margin (`dist_plot_key()`), titled from the source
  ("Loading on RPCA1", "Mean balance", "Balance: B − A").
- **Tip labels:** `labels = NULL` → all when `Ntip` ≤ 60, none above; a
  number → that many, those with the largest |value| (or the first, without
  values); `TRUE` / `FALSE`. Drawn with `text(pos = 4, cex = 0.7)`.
- **Node labels:** the `node_labels` internal nodes with the largest
  |value| are named with `plot_label()` (their `node.label`).
- Title from the source: "Tree", "Phylogenetic RPCA loadings, RPCA1",
  "PhILR balances". `plot_do()` for `main`, `sub`, `cex` ... in `...`.
- Values of 20,000-tip trees draw in well under a second: no per-node R
  loops beyond the preorder walk (vectors indexed by node number).

### Value

Invisibly, a `data.frame` with one row per node, in node-number order:
`node`, `label` (tip label or node label), `parent` (`NA` at the root),
`is_tip`, `x`, `y`, `value`; so users can add to the plot (`text(lay$x,
lay$y, ...)`).

### Reuse

`coda_dendrogram()` (item 102) needs a preorder walk and child lists for
SBPs built from trees; whichever item is built first writes `tree_check()`
and the walk in `R/plot_tree.r`, and the other reuses them.
`coda_dendrogram()`'s variance-driven x positions are its own.


## Reference implementations

- **None read.** The rectangular layout (tips evenly spaced in traversal
  order, internal nodes at the midpoint of their children, x by cumulative
  branch length or by height) is the standard construction (see e.g.
  Felsenstein 2004 on drawing trees; chapter not checked). ape's `plot.phylo()`
  (GPL) may be **run** to compare pictures by eye; its node coordinates
  (`get("last_plot.phylo", envir = .PlotPhyloEnv)`) can be an output-only
  check that tip y and node x agree on `ex_tree` — optional, not a fixture.


## Plotting

Follows [README.md](README.md) § "Result attributes and plots".

- A plotting function, with no `display` attribute on what it returns.
  Title from what is drawn: for an `rpca_phylo()` result, its
  `display$title` (set by `ord_result()`) and the axis ("Phylogenetic
  Robust Aitchison PCA: loadings on axis 1"); for a `philr()` matrix, the
  display name the registry gives its `method` (`'philr'`); for a bare
  `phylo`, none.
- Return the layout (node coordinates) invisibly, so values can be
  overlaid by a later call.

## Tests (`test-tree_plot.r`)

- `tree_layout()` exactly, on `ex_tree` and on hand-written Newick strings
  via `read_tree()`: tip y in preorder; each internal y the midpoint of its
  first and last child; phylogram x equals the summed branch lengths from
  the root (`root.edge` added); cladogram tips all at `max(x)` and each
  internal x = its parent's + 1; a polytomy; a caterpillar tree of 5,000
  tips (no recursion error).
- Values: by tip and node name, by position; unknown names error;
  `rpca_phylo(ex_counts, ex_tree, n_axes = 2)` with `axes = 2` uses the
  second column; a `philr()` result with and without two-level `groups`
  (difference of means equals a hand computation; three levels → error).
- `pdf(NULL)`: returns the layout invisibly; `type = 'cladogram'`;
  `labels = FALSE`; no branch lengths (fallback note); `.Random.seed`
  untouched.
- Errors: not a `phylo`; two roots; a cycle; negative branch lengths in a
  phylogram; one tip.
- Smoke line.


## Docs

- Rd in "Plotting" → "Compositional displays" (with a pointer from
  `rpca_phylo()` and `philr()` Rd "See also"). Explain both layouts, how
  values are matched, the PhILR group-difference reading (which balances
  differ between groups; positive = numerator clade relatively more
  abundant in the second level), and that it is not ape's `plot.phylo()`.
  NEWS.


## LEfSe cladogram (added 2026-11-28)

### What it is, and the new demand and effort

The figure that accompanies nearly every LEfSe analysis is the
**cladogram** (Segata et al. 2011, Fig. 1; drawn by LEfSe's
`lefse_plot_cladogram.py`): a circular taxonomic tree, root at the centre
and one ring per rank (kingdom to genus or species), with each clade a
point sized by its abundance, the clades that `lefse()` reports filled in
the colour of the group they are enriched in, and the reported phyla to
families **shaded** as coloured wedges that reach out past the tree and
carry the clade's name (deeper ranks as letters keyed in a legend). It
needs three things ecodive lacks: (a) a tree built from a taxonomy table,
(b) LEfSe results for **every clade at every rank**, which LEfSe gets by
summing features into their parent clades before testing, and (c) a
circular layout with shading and labels.

**Demand** (retrieved 2026-11-28). Europe PMC microbiome full-text mentions
2022–26:

- `cladogram AND (LEfSe OR "LDA effect size") AND (microbiome OR microbiota) AND PUB_YEAR:[2022 TO 2026]`: **5,115**;
- LEfSe itself: 19,755 ([lefse.md](lefse.md), retrieved 2026-11-20); the
  same query today, `(LEfSe OR "LDA effect size") AND (microbiome OR microbiota) AND PUB_YEAR:[2022 TO 2026]`, gives 20,167. So about **a quarter of LEfSe papers show the cladogram**;
- `(cladogram) AND (microbiome OR microbiota) AND PUB_YEAR:[2022 TO 2026]`: 5,698 (nearly all of them LEfSe's);
- `(GraPhlAn) AND (microbiome OR microbiota) AND PUB_YEAR:[2022 TO 2026]`: 294; Asnicar et al. (2015, GraPhlAn) 362 OpenAlex citations 2022–26 (W1883997870);
- `(microbiomeMarker OR MicrobiotaProcess) AND PUB_YEAR:[2022 TO 2026]`: 690 (all fields; the R packages that draw LEfSe cladograms);
- the plan's original users: `(PhILR OR gneiss) AND (microbiome OR microbiota) AND PUB_YEAR:[2022 TO 2026]`: 127.

(Segata et al. 2011 shows 9,406 OpenAlex citations 2022–26 today,
W2133856765, against lefse.md's 10,514 on 2026-11-20: OpenAlex counts
move; the Europe PMC count is the stable one.)

**New demand score: 4** (was 2): over ~1,000 mentions, short of the
~7,000 of a 5. **New effort score: 5** (high; was 4): the base drawer
above, plus a taxonomy tree, the clade expansion in `lefse()` (a C
summation, and fixtures from LEfSe on hierarchical input), and a circular
layout with arcs, wedge shading, rotated labels with abbreviations, and
legends. D − E = −1 (was −2).

**Phases** (suggested; each is testable alone):

1. `lefse(taxonomy = )` and the internal `taxonomy_tree()` ((a) and (b)).
   Low-to-medium effort (about 2) and useful without any drawing: running
   LEfSe over every rank at once is how LEfSe is usually run. It could be
   its own TODO item ahead of 92 (**Ask the user**).
2. The rectangular `tree_plot()` as planned above.
3. The circular layout, categorical values, shading and clade labels ((c));
   needs 1 and 2.

### References for the cladogram

| Reference | Licence (how verified) | Use |
|:----------|:-----------------------|:----|
| **LEfSe 1.1.2** (github.com/SegataLab/lefse, master): `lefse/lefse_plot_cladogram.py`, `lefse/lefse_format_input.py` (`add_missing_levels()`, `numerical_values()`, `modify_feature_names()`) | **MIT**: `license.txt` "Copyright (c) 2012, Nicola Segata and Curtis Huttenhower" with the MIT text (re-checked 2026-11-28; the files carry no header of their own) | **port source**: the clade expansion rules, and the cladogram's radii, wedge spans, band widths, labelled and abbreviated ranks, label codes and legend layout (both files read) |
| **GraPhlAn** (github.com/biobakery/graphlan) | **MIT**: `license.txt` (the same copyright line; GitHub licence API "MIT") | ideas only (its circular annotation rings); not needed |
| microbiomeMarker 1.13.2 `plot_cladogram()`, `run_lefse(taxa_rank = "all")` | **GPL-3** (`DESCRIPTION`) | docs only (Rd pages read): ggtree-based; `only_marker`, `clade_label_level`, node size \eqn{a \log(\text{rel. abundance}) + b}; `taxa_rank = "all"` summarizes taxa at every rank, the same expansion |
| MicrobiotaProcess 1.23.1 `ggdiffclade()` | **GPL (≥ 3.0)** (`DESCRIPTION`) | docs only (Rd read): `layout = "radial"` by default, `taxlevel` for labels, `removeUnknown` |
| vegan `taxa2dist()` | GPL | not needed; the nearest R analogue of (a) (distances from a classification table), named in the docs |

### (a) A tree from a taxonomy table (`taxonomy_tree()`, internal)

ecodive doesn't parse taxonomy (data handling stays in rbiom, the user's
decision of 2026-11-28). It takes the **already-parsed table** the caller
has: phyloseq's `tax_table()`, rbiom's taxonomy, or any matrix or data
frame.

- **Input:** one row per feature, one column per rank, highest rank first
  (Kingdom, Phylum, ..., Genus[, Species]). Features are matched to the
  table's rows by row names, or, for a data frame whose first column is
  named `.otu` (rbiom's), by that column; by position only when the table
  has neither and as many rows as there are features (the
  `feature_groups` rule of `composition_barplot()`). Values are character
  or factor; `NA` and `""` are missing; nothing is parsed or stripped
  (`"g__"` prefixes stay as written).
- **Clades:** a clade is a lineage prefix, the tuple of a feature's names
  from rank 1 to rank \eqn{r}, so the same name under two parents (an
  "uncultured" genus in two families) is two clades. A feature's lineage
  **stops at its first missing rank** (**Ask the user**: the alternative
  is an "unclassified <parent>" clade per parent, which some tools draw);
  a feature with no rank-1 name belongs to no clade.
- **The `phylo`:** an unlabelled root above rank 1 (LEfSe's "root");
  internal nodes and tips are the clades, a tip being a clade with no child
  clade (at whatever rank its lineage stops); labels (`tip.label`,
  `node.label`) are the clade's names joined with `"|"` (the MetaPhlAn and
  LEfSe separator), e.g. `"Bacteria|Firmicutes|Clostridia"`; every edge
  has length 1, so a node's distance from the root is its rank's depth;
  children sorted by name in the C locale (`sort(method = 'radix')`), as
  LEfSe's `get_children()` sorts them; numbered as ape numbers trees (root
  `Ntip + 1`, preorder). One-child nodes (a phylum with one class) are kept:
  `phylo` allows them and `tree_layout()` handles them. The rank names go
  in `attr(tree, 'ranks')`. If two different lineages join to the same
  label (a name containing `"|"`), stop with an error naming them.
- **Lineage strings** (a character vector such as `"k__Bacteria;
  p__Firmicutes; c__Clostridia"`) are **not** accepted: splitting them is
  parsing taxonomy, which stays in rbiom. **Ask the user** whether they
  want an exception (a `strsplit()` on `";"` with prefixes kept), or
  whether users should parse with rbiom first (recommended).
- **Internal**, not exported (recommended; **Ask the user**): `lefse()`
  and `tree_plot()` call it, and `tree_plot()` accepts a taxonomy table
  wherever it accepts a tree. Exporting it would put a taxonomy utility in
  ecodive that rbiom is the natural home for.

### (b) LEfSe's clade expansion: `lefse(taxonomy = )`

**What LEfSe 1.1.2 does** (read from `lefse_format_input.py`). There is no
switch for it: `-a` is `lefse_run.py`'s Kruskal-Wallis alpha, and
`format_input()` always calls `add_missing_levels()` when feature names
contain `|` (renamed `.` by `modify_feature_names()`).

- For each feature with two or more levels, every proper prefix of its
  name that is **not already a feature** becomes a new feature whose
  values are the **sums of all input features under that prefix**.
  Quirks: a table that mixes levels without their parents (`A|B` and
  `A|B|C` but no `A`) double-counts (`A` = `A|B` + `A|B|C`); and a feature
  whose name equals a clade (a feature with a missing genus, named by its
  family) **blocks** that clade's sum, so the family's value is that
  feature alone. A complete MetaPhlAn table (every level present) adds
  nothing.
- `numerical_values()` then rescales each sample to `-o` using the sum of
  the **top-level** features only (names without `.`), falling back on all
  features when those sum to 0, and rounds features with relative sd below
  1e-10 to 6 decimals.
- Every clade, at every level, then goes through the Kruskal-Wallis,
  Wilcoxon and LDA steps like any feature; the LDA sees nested (exactly
  collinear) features, which MASS handles with its "variables are
  collinear" warning.
- `lefse_plot_cladogram.py` draws one node per row of LEfSe's result
  (adding any missing parents itself) and colours the rows with a class.
  So a cladogram needs results at every level.

**ecodive: a `taxonomy` argument of `lefse()`**, after `subgroups`:

```r
lefse(counts, groups, data = NULL, subgroups = NULL, taxonomy = NULL, ...)
```

- `taxonomy = NULL`: flat, exactly as now (results unchanged).
- A table as in (a): the clades of `taxonomy_tree()` are tested instead of
  the features.
- `taxonomy = TRUE`: the table embedded in a phyloseq (`tax_table`), rbiom
  or TreeSummarizedExperiment (`rowData`) input, read where
  `validate_counts()` already reads embedded trees (**Ask the user**; it is
  a convenience, not parsing).
- Wrapper check: `taxonomy` is not a prefix of `da_test()`'s `counts`,
  `method`, `groups`, `data` or `formula`, so `da_test(counts, 'lefse',
  groups, taxonomy = tax)` and `da_sensitivity()` pass it through `...`
  (`test-wrapper_args.r` checks).
- Not a separate exported "sum into every rank" helper: that is collapsing
  ranks, which stays in rbiom. Here the sums are internal to LEfSe's
  method, as in LEfSe.

Steps:

1. **Clade sums of the raw values.** A small C function,
   `C_lefse_clades()` in `src/lefse.c`: from a feature → clades index
   (at most one clade per rank per feature), one pass over each sample's
   non-zero values, adding each into its clades **in feature order**
   (LEfSe's order, so the sums round the same way), threaded over samples
   (each sample's sums are its own, so results are identical for any
   `cpus`). Output in the column-compressed form `C_lefse_kw()` already
   reads, columns in the clade tree's preorder.
2. **Rescale** as `numerical_values()` does for a hierarchical table: each
   sample's divisor is the sum of its **rank-1 clades** (plus features with
   no rank-1 name, which LEfSe would see as top-level features), in clade
   order; every clade value times `total / divisor`; the 6-decimal rounding
   rule per clade. `total = NULL` skips this, as now. (The flat path's
   rescaling, bit-identical to LEfSe's, is unchanged.)
3. **Test** the clade table with the existing three steps. The LDA's
   rank-deficient path (lefse.md, "Decisions made while implementing":
   rank cut \eqn{d > 10^{-10}}) handles the nesting.

Features themselves are not tested, only clades; a caller who wants each
feature tested adds a last column of feature names (then each feature is
its own deepest clade, as in LEfSe's usual leaf-level input).

**Result** (additions to `ecodive_lefse`): `feature` holds the clade label
(`"Bacteria|Firmicutes|Clostridia"`); new columns `rank` (a factor of the
taxonomy's column names, in order) and `clade` (the clade's own name);
rows in the clade tree's preorder; `means` is class × clade; attribute
`tree`, the clade tree of (a), whose labels are the `feature` values, and
`ranks`. `plot.ecodive_lefse()`'s bar chart labels bars with `clade` and
keeps the full label in the margin text if it fits.

**Differences from LEfSe** (for `lefse()`'s Rd): a clade is always the sum
of every feature in it (no double counting of mixed-level tables, and a
feature with a missing genus counts in its family rather than replacing
it); names are kept as given (no `modify_feature_names()` cleaning, no
`f_` prefixes); the clades come from a table, never from parsed names.

**Fixtures** (extend `data-raw/expected/lefse.py`): LEfSe 1.1.2 run on a
leaf-level table whose feature names are the lineages joined by `|` (six
ranks, about 60 leaves, two and three classes, one case with subgroups),
so `add_missing_levels()` builds the clades; record every clade's class
means, Kruskal-Wallis statistic and p-value, Wilcoxon decision, and LDA
values with the recorded jitter and bootstraps (injected through
`lefse_details()`). Give LEfSe unique leaf names (no feature named like a
clade) so that its clades and ecodive's are the same sums; the "blocked
clade" quirk is documented, not reproduced.

### (c) The circular layout, highlights and the cladogram

**Signature** (the base plan's, plus `layout` and `clade_labels`; both new
in [parameter_names.md](parameter_names.md) §1):

```r
tree_plot(tree, values = NULL, type = c('phylogram', 'cladogram'),
          layout = c('rectangular', 'circular'), groups = NULL,
          data = NULL, axes = 1L, labels = NULL, node_labels = 5L,
          clade_labels = NULL, legend = TRUE, col = NULL, ...)
```

**New inputs:**

- A **`lefse()` result with a `tree` attribute** (run with `taxonomy`):
  tree = `attr(x, 'tree')`; values = `enriched` on the rows with `reject`,
  `NA` elsewhere; point sizes from `log_max_mean`. Defaults change to
  LEfSe's look: `layout = 'circular'`, `type = 'phylogram'` (unit edges, so
  each ring is a rank), `clade_labels = 2:5` (LEfSe's `labeled_start_lev`
  and `labeled_stop_lev`: phylum to family when rank 1 is the kingdom),
  no tip labels. A flat `lefse()` result is an error ("run lefse() with
  `taxonomy` to draw a cladogram").
- **A taxonomy table** as `tree`: `taxonomy_tree()` (a).
- **Categorical `values`** (factor, character or logical, named by tip and
  node labels): colours from `plot_palette()` (or `col`, named by level),
  a legend of the levels, `NA` = not highlighted. Numeric values keep the
  diverging scale.
- `plot.ecodive_lefse(x, type = c('bar', 'cladogram'), ...)`: `type =
  'cladogram'` calls `tree_plot(x, ...)`; the bar chart stays the default.
  Both use `plot_palette()` in the order of `attr(x, 'groups')`, so a
  group has the same colour in both figures.

**Circular layout** (from the rectangular layout of "Layout" above, so the
tip order, the internal-node rule and the phylogram/cladogram choice are
shared):

- radius \eqn{r = x / x_{\max}} (root at the centre; a root edge moves it
  out, as in the rectangular layout);
- angle, clockwise from 12 o'clock, \eqn{\theta = 2\pi (N_{tip} - y) /
  N_{tip}} for every node: tips evenly spaced, the first at the top;
  internal nodes at the midpoint of their first and last child's angle,
  because the rectangular \eqn{y} rule maps linearly. (LEfSe centres a
  clade on its first and last **leaf** instead, and adds gaps between
  clades: see **Later**.)
- device coordinates \eqn{X = r \sin\theta}, \eqn{Y = r \cos\theta};
  `plot.window(asp = 1)`, limits wide enough for the label bands.
- **Branches:** per edge a radial segment from \eqn{(r_p, \theta_c)} to
  \eqn{(r_c, \theta_c)} (one `segments()` call); per internal node an arc
  at \eqn{r_p} from its first to its last child's angle, as a polyline with
  a point at least every degree, all arcs in **one `lines()` call** with
  `NA` separators. (LEfSe joins the outermost rank with straight lines;
  ecodive uses arcs throughout, as a "fan" tree does. Documented.)
- **Coloured connectors** (LEfSe's `colored_connectors`): an edge whose
  parent and child have the same category is drawn again in that colour,
  `lwd = 2`.
- **Points:** for a `lefse()` result, filled with the group colour where
  reported and white elsewhere (LEfSe uses yellow; **Ask the user**),
  border `'grey40'`, wider for reported clades (LEfSe triples it);
  `cex` from 0.5 to 2 in proportion to `log_max_mean` (LEfSe: marker size
  linear in it between `min_point_size` 1 and `max_point_size` 6).
- **Shading** (`clade_labels`: the depths whose highlighted clades get a
  wedge and a label). With \eqn{D} the tree's depth and \eqn{w = e / D},
  \eqn{e = 0.65} when \eqn{1/D > 0.1} else 1 (LEfSe's `perc_ext`), a clade
  at depth \eqn{d} gets an annular sector from its own radius out to
  \eqn{1 + w (\max(\text{clade\_labels}) - d + 1)}, so shallower clades
  reach farther and each labelled rank has its own band outside the tree
  (LEfSe's `clto`). Its angles run from midway between the clade's first
  tip and the tip before it to midway between its last tip and the tip
  after (LEfSe's `fr_0`, `fr_1`). Fill `adjustcolor(col, alpha.f = 0.2)`,
  border `col` (LEfSe's `alpha = 0.2`); all sectors in one `polygon()`
  call with `NA` separators, drawn before the branches. In the rectangular
  layout the same depths shade a rectangle from the clade's \eqn{x} to the
  right edge plus its band, over its tips' \eqn{y} range \eqn{\pm 0.5}.
- **Clade labels:** in the middle of each sector's band, rotated along the
  circle (`srt` \eqn{= -\theta} in degrees, turned 180° in the lower half
  so it reads upright; `text()`'s `srt` is a single value, so one call per
  label: tens of labels). The shallowest labelled depth is written in full
  (the `clade` name); deeper ones get a code from LEfSe's `uniqueid()`
  sequence (`a` to `z`, then `a0` to `z9`, then `0`, `1`, ...) and a legend
  on the right ("a: Clostridia"), in columns of at most 35 rows (LEfSe's
  rule). Labels in a darker shade of the group colour (LEfSe's
  `dark_colors`).
- **Tip labels** (`labels`) in the circular layout sit just outside the
  outer ring, rotated radially (`srt` \eqn{= 90 - \theta}, turned 180° with
  `adj = 1` on the left half).
- **Legends:** the groups (colours) top left; the label codes on the right;
  numeric values keep the colour key.
- **Title:** for a `lefse()` result "LEfSe cladogram", with the groups and
  the number of clades reported as subtitle; otherwise as in "Plotting".
- **Value:** the layout data frame gains `theta` and `r`; `x` and `y` are
  the device coordinates drawn, so overlays work in both layouts; a
  `shaded` column marks the wedged clades.

### Tests (additions to `test-tree_plot.r` and `test-lefse.r`)

- `taxonomy_tree()`: a hand-made table of three ranks: tips and internal
  nodes, `"|"`-joined labels, C-locale child order; a missing rank stops a
  lineage; one name under two parents gives two clades; a one-child node;
  a feature with no rank-1 name joins no clade; matching by row names, by
  an `.otu` column and by position; the `"|"` collision error.
- `lefse(taxonomy = )`: every clade's class means, Kruskal-Wallis
  statistic and p-value equal LEfSe's (1e-12), Wilcoxon decisions
  identical, LDA scores with injected draws at 1e-6 (rank-deficient by
  construction), the rescaled clade table bit-identical to LEfSe's;
  `taxonomy = NULL` gives the previous result `identical()`ly; a one-rank
  taxonomy of the feature names gives the flat result's rows; dense =
  sparse; `identical()` for `cpus` 1, 2, 4; through `da_test()`; the result
  has `rank`, `clade`, and a `tree` whose labels are `feature`.
- Circular layout: \eqn{r = x / x_{\max}}; tip angles evenly spaced from
  0; each internal angle the midpoint of its children's; arcs span the
  children; sector angles and band radii follow the rules above for a
  hand-made taxonomy; `pdf(NULL)` runs for a `lefse()` result (and through
  `plot(x, type = 'cladogram')`), a taxonomy table, numeric and
  categorical values in both layouts; the flat-`lefse()` error.
- Smoke line: `tree_plot(ex_tree, layout = 'circular')` under `pdf(NULL)`.

### Docs (additions)

- `tree_plot()`: a "LEfSe cladogram" section (what is drawn, how values,
  sizes, wedges and codes are chosen, the differences from LEfSe's
  script: arcs at every rank, no clade gaps, white rather than yellow
  points, ecodive's palette); the taxonomy-table input.
- `lefse()`: the `taxonomy` argument, how clades are formed, and the
  "Differences from LEfSe" above; an example with a small taxonomy table
  and `plot(res, type = 'cladogram')`.
- NEWS.

### Open questions (LEfSe cladogram)

1. **Ask the user:** accept a character vector of `";"`-separated
   lineages as `taxonomy`, or must that stay in rbiom? Recommended: stay in
   rbiom; ecodive takes only the parsed table.
2. **Ask the user:** `lefse(taxonomy = TRUE)` reading the table embedded
   in phyloseq / rbiom / TreeSummarizedExperiment input?
3. **Ask the user:** a missing rank stops the lineage (recommended) or
   becomes an "unclassified" clade under its parent?
4. **Ask the user:** keep `taxonomy_tree()` internal (recommended) or
   export it?
5. **Ask the user:** unreported clades white (recommended) or LEfSe's
   yellow?
6. **Ask the user:** split phase 1 (`lefse(taxonomy = )`) into its own TODO
   item, ranked by its own scores (demand 4, effort about 2)?

### Later

- LEfSe's clade gaps (`clade_sep`): extra angle between clades at each
  rank.
- GraPhlAn-style outer rings (per-clade heat strips of the class means).
- A per-feature abundance strip chart (lefse.md's "Later step").


## References

- Silverman, J. D., Washburne, A. D., Mukherjee, S., & David, L. A.
  (2017). A phylogenetic transform enhances analysis of compositional
  microbiota data. *eLife*, 6, e21887. \doi{10.7554/eLife.21887}
- Morton, J. T., Sanders, J., Quinn, R. A., et al. (2017). Balance trees
  reveal microbial niche differentiation. *mSystems*, 2, e00162-16.
  \doi{10.1128/mSystems.00162-16}
- Martino, C., McDonald, D., Cantrell, K., et al. (2022). Compositionally
  aware phylogenetic beta-diversity measures better resolve microbiomes
  associated with phenotype. *mSystems*, 7, e00050-22.
  \doi{10.1128/msystems.00050-22}
- Felsenstein, J. (2004). *Inferring Phylogenies*. Sinauer.
- Segata, N., Izard, J., Waldron, L., Gevers, D., Miropolsky, L., Garrett,
  W. S., & Huttenhower, C. (2011). Metagenomic biomarker discovery and
  explanation. *Genome Biology*, 12, R60. \doi{10.1186/gb-2011-12-6-r60}
- Asnicar, F., Weingart, G., Tickle, T. L., Huttenhower, C., & Segata, N.
  (2015). Compact graphical representation of phylogenetic data and
  metadata with GraPhlAn. *PeerJ*, 3, e1029. \doi{10.7717/peerj.1029}
- Cao, Y., Dong, Q., Wang, D., Zhang, P., Liu, Y., & Niu, C. (2022).
  microbiomeMarker: an R/Bioconductor package for microbiome marker
  identification and visualization. *Bioinformatics*, 38(16), 4027–4029.
  \doi{10.1093/bioinformatics/btac438}
- Xu, S., Zhan, L., Tang, W., et al. (2023). MicrobiotaProcess: a
  comprehensive R package for deep mining microbiome. *The Innovation*,
  4(2), 100388. \doi{10.1016/j.xinn.2023.100388}


## Decisions made while implementing (2026-11-30)

Asked of the user at the start:

1. **All three phases, as one TODO item** (the recommendation): phase 1
   was not split into its own item.
2. **Taxonomy input:** an already-parsed table (matrix or data frame, one
   column per rank; rows matched by row name, by rbiom's `.otu` column, or
   by position); **`taxonomy = TRUE`** for the table held in a phyloseq
   (`tax_table`), rbiom (`$taxonomy`) or (Tree)SummarizedExperiment
   (`rowData`) object; **and, the user's choice over the recommendation,
   `";"`-separated lineage strings**, split with `strsplit(";")`, each
   name trimmed of surrounding spaces, prefixes kept, nothing else parsed.
   A lineage **stops at its first missing rank** (`NA` or `""`), and
   `taxonomy_tree()` **stays internal** (both recommended).
3. **Unreported clades white, no clade gaps** (recommended); both are
   listed as differences from LEfSe's script in `?tree_plot`.
4. **`type`, with more layouts, and LEfSe's overlays on every one** (the
   user's choice, revised). First answer: `align_tips = TRUE/FALSE` plus
   `layout = c('rectangular', 'circular')`, so that "cladogram" meant only
   LEfSe's figure. On reviewing it, the user asked for **`type` back, with
   `'cladogram'`, `'phylogram'`, `'circular'`, `'unrooted'` and other
   layouts**, and for **LEfSe's overlays on any type of tree plot**. So:
   `type = c('phylogram', 'cladogram', 'slanted', 'dendrogram',
   'circular', 'radial', 'unrooted')` (no `layout`, no `align_tips`);
   `plot.ecodive_lefse(type =)` takes `'bar'` or any of them (LEfSe's own
   figure is `'circular'`, the default when a lefse() result is the
   tree); and `values` takes a lefse() result, so a flat result is drawn
   on the phylogenetic tree of its features.

Made while implementing:

- **Fixtures:** a separate generator pair,
  `data-raw/expected/lefse_taxonomy.{r,py}` (inputs and LEfSe outputs under
  `data-raw/expected/lefse_taxonomy/`, 528 kB, as `lefse/`), rather than
  extending `lefse.py`, so that the existing fixture (which also needs
  lefser) is not regenerated. Three cases on one 57-leaf, six-rank
  taxonomy (94 clades): two classes, three classes, two classes with
  subclasses; one leaf's lineage stops at its family (a family of its
  own, so no "blocked" clade). The Python script must run with `python
  -P`: `data-raw/expected/lefse.py` would otherwise shadow the `lefse`
  package. `tests/full/expected/lefse_taxonomy.rds` keeps the rescaled
  table for the `two` case only (80 kB).
- **The C clade sums** (`C_lefse_clades()` in `src/lefse.c`): two passes
  threaded over samples (count each sample's clades, then sum them into
  place), each clade's sum adding its features in table order; the result
  is a `simple_triplet_matrix`-shaped list (read by ecomatrix.c without the
  slam package) that the existing `C_lefse_kw()`, `C_lefse_columns()` and
  `C_lefse_wilcoxon()` read unchanged. `lf_init()` now takes `total` as
  one value or as one multiplier per sample (`total / divisor`, computed
  in R exactly as LEfSe's `float(norm) / m`).
- **The divisor** adds the features with no rank-1 name (feature order),
  then the rank-1 clades in the order of their first feature, which is the
  order of LEfSe's dict (original top-level features, then the clades
  `add_missing_levels()` appends). With integer counts every sum is exact;
  Python 3.12+'s `sum()` is compensated (Neumaier), so for non-integer
  tables the last bits could differ.
- **LEfSe's `hie` rule** (rescale by the top level only when the names
  hold more `.` than there are features, else by everything) is not
  copied: `taxonomy` always rescales by rank 1. Documented under
  "Differences from LEfSe", with the double-counting and blocked-clade
  quirks and `modify_feature_names()`.
- **Result:** `rank` and `clade` are inserted after `feature`; rows in the
  clade tree's preorder (children sorted by name, C locale); attributes
  `tree` and `ranks`. Rank names come from the table's column names, else
  `Rank1`, `Rank2`, ... (always for lineage strings). The bar chart labels
  bars by `clade` (by `feature` if two shown share a name), and its
  subtitle says "clades".
- **Matching:** by row name when every feature has a row (duplicated row
  names are then an error), else by position when the row count equals
  the feature count, else an error naming up to five features without a
  row. A taxonomy in which no feature has a rank-1 name is an error; two
  lineages joining to one label (a name containing `"|"`) is an error
  naming the labels.
- **`tree_check(tree, lengths = TRUE)`** (item 81's) gained `lengths =
  FALSE`: a tree without branch lengths passes, with `edge.length` NULL.
- **The walk is in C** (`src/plot_tree.c`, `C_tree_layout()`), not an R
  loop: one O(N) pass gives the preorder (explicit stack), parents, tip
  y, internal y, tip ranges (`lo`, `hi`), depths, heights, summed lengths
  and first / last children; a node the root doesn't reach (a cycle) is
  the error "not a valid rooted tree". R wrappers in `R/plot_tree.r` for
  item 102: `tree_walk()`, `tree_children()` (child lists in edge order),
  `tree_preorder()`, `tree_layout()`.
- **Aligned tips:** x = the root's height minus the node's (height: the
  most edges down to a tip), the plan's rule. The plan's test line "each
  internal x = its parent's + 1" contradicts that rule (a short sibling
  subtree sits further right), so the tests check x = h_root − h, tips at
  the maximum, and x ≥ parent's + 1. This is exactly ape's rectangular
  plot with `use.edge.length = FALSE, node.depth = 2`.
- A tree whose branch lengths are **all zero** (or none) is drawn with
  aligned tips (the note "no branch lengths: tips aligned"), and, unrooted,
  with branches of length 1 (its own note); negative lengths are an error
  except for `'cladogram'` and `'radial'`.
- **The types** share one pipeline (`tree_draw()`): a geometry per type
  (`tree_geometry()`), branches built from it (`tree_branches()`: each
  edge's segment plus the piece of its parent's connector that joins it,
  so coloured connectors are the same call on a subset), and shaded
  regions per type (`tree_regions()`). `'slanted'`: phylogram coordinates,
  straight branches. `'dendrogram'`: x = Ntip + 1 − y, y = max(x) − x,
  root at the top; shaded bands below the tips, labels horizontal.
  `'radial'`: the circular layout of the cladogram. `'unrooted'`: the
  equal-angle algorithm, each node's branch pointing to the middle of its
  tips' share of the circle (the same shares as the circular layout), the
  root at (0, 0); computed depth by depth. Its shading is a wedge from the
  clade's parent over the clade's share, out past its farthest node, with
  the bands beyond that. Window limits come from `tree_window()` (room for
  tip labels on the sides they need, and for the key or code legend on
  the right; one scale with `asp = 1` for the circular and unrooted types).
- **LEfSe as `values`** (`tree_lefse_values()`): features matched to tip
  and node labels (an error if none match); every matched feature gets a
  point (white if not reported); title "LEfSe: features reported" (or
  "clades"), subtitle "a vs b: k of n features reported" counting the
  matched ones; `clade_labels` stays `NULL` unless given (`2:5` only for a
  result's own clade tree).
- **No `par()` changes:** the colour key, the category legend and the
  code legend are placed inside the plot window, whose limits reserve room
  for them, so `par()` is left as it was and overlays use the returned
  coordinates.
- **Values:** logical values highlight `TRUE` only; `node_labels` applies
  to numeric values and `clade_labels` to categorical ones; numeric keys
  are titled "Value", "Loading, axis k", "Mean balance" or "Balance: B -
  A". `philr()` has no registry display name, so its title is "PhILR
  balances"; its orientation (`margin = 2`) is detected from the node
  labels.
- **Cladogram details** from `lefse_plot_cladogram.py`: radius = depth /
  D; wedges from the clade's radius to 1 + w (max(clade_labels) − d + 1),
  w = 0.65 / D (1 / D when D ≥ 10); labels mid-band, the shallowest
  labelled depth in full, deeper ones coded `a`..`z`, `a0`..`z9`, `0`, ...
  in LEfSe's order (a postorder walk: `plot_names()` recurses before
  labelling); the code legend in columns of at most 35; points sized
  linearly in `log_max_mean` (cex 0.5 to 2), borders 0.5 (unreported) and
  1.5 (reported); labels in a darker shade of the class colour (RGB ×
  0.55, for LEfSe's `dark_colors`). Wedge angles run half a tip spacing
  beyond the clade's first and last tips everywhere (LEfSe uses the tip's
  own angle at the circle's first and last leaf). Coloured connectors: an
  edge whose two ends share a class, with the piece of the parent's arc (or
  line) that joins it. LEfSe's `expand_void_lev` (extending a short
  lineage to the outer ring) is not done: a tip ends at its rank.
- **Tip labels** sit just outside each tip (outside the bands when clades
  are shaded): radial in the circular and unrooted types, vertical below a
  dendrogram; in the rectangular types, shaded clades get rectangles to
  the right of the tree, labelled vertically (`srt = 90`).
- **`plot.ecodive_lefse(x, type, n_features, ...)`**: `type` second, as
  the plan has it (lefse() is unreleased, in 2.4.0).
- **Tests** for phase 1 are a new file, `tests/full/test-lefse_taxonomy.r`,
  rather than additions to `test-lefse.r`. phyloseq and
  SummarizedExperiment are stood in for by S4 classes with the same
  slots, as `test-validate.r` does.
- **ape 5.8-1** (CRAN, output only): `plot.phylo()`'s
  `last_plot.phylo` coordinates equal `tree_layout()`'s exactly
  (difference 0; ape's y is `Ntip + 1 - y`) on `ex_tree`, random 50- and
  500-tip trees, a polytomy, a one-child node, a 200-tip caterpillar and a
  root edge; aligned tips equal ape's `use.edge.length = FALSE,
  node.depth = 2` exactly. (ape's `type = 'cladogram'` is a diagonal
  drawing and its default `node.depth = 1` spaces nodes by their tip
  counts; neither is what `type = 'cladogram'` draws.)
- **LEfSe 1.1.2** (PyPI, identical to the jsDelivr copy of
  `lefse_plot_cladogram.py`; `lefse_format_input.py` differs only in a
  `get_class_slices()` call) with rpy2 3.5.17, coin 1.4-6, MASS 7.3-60.0.1, R 4.3.3. lefser
  was not used for phase 1: lefser 1.12.1 (the newest on R 4.3.3) has no
  clade expansion.


## Outcome (from the implementing session's final report)

**Item 92, done 2026-12-01.** Commit `c729828c` (work), merged with
item 87's `origin/main` in `0b3d35f6`; this tick. All three phases
landed, and `tree_plot()` gained the slanted, dendrogram, radial and
unrooted types at the user's request.

- **Phase 1, `lefse(taxonomy =)`**, against LEfSe 1.1.2 on three 94-clade
  cases (two classes, three classes, subclasses), with LEfSe's jitter and
  subsamples injected: rescaled clade table bit-identical; class means
  ≤ 4.8e-16 and LDA scores ≤ 1.1e-15 relative; Kruskal-Wallis p ≤ 1.1e-13;
  Wilcoxon decisions, scored clades and `reject` identical.
- **Layouts:** phylogram coordinates equal ape 5.8-1's `plot.phylo()`
  (`last_plot.phylo`) exactly on `ex_tree`, random 50- and 500-tip trees,
  a polytomy, a one-child node, a caterpillar and a root edge; the
  cladogram equals ape's `use.edge.length = FALSE, node.depth = 2`
  exactly. 20,000 tips draw in ≤ 0.05 s in every type; a 100,000-tip
  caterpillar lays out in 0.07 s.
- **Tests:** CRAN suite 673 (baseline 670), full suite 54,070 before the
  merge (baseline 53,715); after the merge 678 and 54,367; all ok on an
  -O2 install with R 4.3.3; 100%
  coverage of `R/plot_tree.r`, `R/taxonomy_tree.r`, `src/plot_tree.c` and
  the changed `R/lefse.r`, `src/lefse.c`, `R/root_midpoint.r`; `R CMD
  check --no-manual --ignore-vignettes`: 1 NOTE (installed size, as
  before).
- **For item 102 (`coda_dendrogram()`):** `tree_check(tree, lengths =
  FALSE)`, `tree_walk()` (C: preorder, parents, tip order, midpoints, tip
  ranges, depths, heights, summed lengths, first and last children),
  `tree_children()`, `tree_preorder()` and `tree_layout()` in
  `R/plot_tree.r`; `type = 'dendrogram'` already draws root-at-top trees.
