# `root_midpoint()`: midpoint rooting of a phylogenetic tree

**Priority:** 81 (added 2026-11-28). **Tier:** port (scikit-bio
`TreeNode.root_at_midpoint()`, BSD-3). References checked 2026-11-28:

| Reference | Licence (how verified) | Use |
|:----------|:-----------------------|:----|
| **scikit-bio** `skbio/tree/_tree.py` (main branch, read 2026-11-28): `root_at_midpoint()`, `maxdist()`, `unroot()`, `unrooted_move()`, `insert()` | **BSD-3**: `LICENSE.txt` ("Copyright (c) 2013--, scikit-bio development team", modified BSD text); the file header says "Distributed under the terms of the Modified BSD License" | **port source** (read; about 60 lines matter) |
| **QIIME 2** q2-phylogeny `midpoint-root` (`q2_phylogeny/_util.py`, dev branch) | **BSD-3**: `LICENSE` ("Copyright (c) 2016-2026, QIIME 2 development team") | defines the call to match: `tree.root_at_midpoint(reset=True, branch_attrs=[], root_name=None)`; nothing else to port |
| **DendroPy** `Tree.reroot_at_midpoint()` (`src/dendropy/datamodel/treemodel/_tree.py`, main) | **BSD-3**: `LICENSE.rst` ("Copyright (c) 2010-2026, Jeet Sukumaran, Mark T Holder, and Matthew Andres Moreno") | read for comparison only: a patristic-distance matrix (O(n²) memory) and the same climb-from-the-farther-tip rule; not ported |
| **FastRoot** 1.5 (github.com/uym2/MinVar-Rooting: `fastroot/Tree_extend.py` `MPR_Tree`, `fastroot/MinVar.py`) | **MIT**: `LICENSE` ("Copyright (c) 2017 Uyen Mai"); `fastroot/__init__.py` `PROGRAM_LICENSE = "MIT License"` | not needed for midpoint rooting; the port source for MinVar under **Later** (not read beyond the class list) |
| phangorn 3.0.0.1 `midpoint()` | **GPL (≥ 2)** (`DESCRIPTION`) | **output-only** (docs read: `man/midpoint.Rd`); a cross-check fixture |
| ape 5.8-1 `root()`, `unroot()`, `is.rooted()` | **GPL-2 \| GPL-3** (`DESCRIPTION`) | **output-only** (docs read: `man/root.Rd`); ape has no midpoint function |
| ete3 `TreeNode.get_midpoint_outgroup()` + `set_outgroup()` | **GPL-3** (`LICENSE`) | docs only (reference guide and tutorial read); not run |
| phytools `midpoint.root()`, castor `root_at_midpoint()` | GPL | not needed; named under "Same names in other packages" |

Read [README.md](README.md) first, and [philr.md](philr.md),
[rpca_phylo.md](rpca_phylo.md) and [phylo_structure.md](phylo_structure.md)
for the tree code that already exists.


## What it is

Most microbiome trees are **unrooted**: FastTree, IQ-TREE and RAxML write
a Newick tree whose outermost node has three children (a "basal
trichotomy"), which only marks where the file starts. Faith's PD and most
of the UniFrac family need a root, so pipelines root the tree first.
**Midpoint rooting** (Farris 1972) puts the root halfway along the longest
tip-to-tip path (the tree's diameter), so that the two most distant tips
are equally far from it. It assumes roughly clock-like evolution, which
16S trees only approximate, but it needs no outgroup and is what QIIME 2
does: `qiime phylogeny align-to-tree-mafft-fasttree` ends with
`midpoint-root`, and QIIME 2's `core-metrics-phylogenetic`, `faith-pd`,
the UniFrac actions and gemelli's `phylogenetic-rpca` all require a
`Phylogeny[Rooted]` (q2-diversity and gemelli `plugin_setup.py`, checked
2026-11-28). R users call `phangorn::midpoint()` or `ape::root()` first, and
phyloseq's `UniFrac()` roots an unrooted tree at a **randomly chosen tip**
with the warning "Randomly assigning root as ..." (its documented output;
source not read), so its values change from run to run.

### What ecodive does today with an unrooted tree

Read from `R/` and `src/` on 2026-11-28 (nothing was run). `read_tree()`
keeps the Newick structure as written and discards a root edge. Every C
tree walk builds an `ecotree_t` with `new_ecotree()` (`src/ecotree.c`),
which **takes node `Ntip + 1` as the root** (the ape numbering, which
`read_tree()` produces) and gives every other node one parent. No function
checks whether the tree is rooted or warns.

| Function | Depends on the root? | What happens with an unrooted tree |
|:---------|:---------------------|:-----------------------------------|
| `faith()` (`src/alpha_div.c`) | **yes**: each present tip's path is summed up to node `Ntip + 1` | The basal trichotomy is the root, so PD includes the branches from each sample's taxa up to that arbitrary node; a one-taxon sample's PD is its distance to it. |
| `unweighted_unifrac()`, `normalized_unifrac()`, `generalized_unifrac()`, `variance_adjusted_unifrac()` (`src/unifrac.c`, `FOREACH_NODE_WEIGHT` walks each tip to the root) | **yes**: branch weights are "abundance below the branch", so rerooting flips which side counts as below; the root path enters the denominators | Distances computed as if the trichotomy were the root. |
| `weighted_unifrac()` (unnormalized) | **no**: \eqn{\sum_b L_b \lvert a_b - b_b \rvert} is unchanged when a branch is flipped (\eqn{\lvert (1-a) - (1-b) \rvert = \lvert a - b \rvert}) and root-path branches give 0 | Correct. |
| `philr()` | **yes**: each balance contrasts a node's two child clades | The trichotomy is resolved like `ape::multi2di(random = FALSE)`, **with a warning** (philr.r, "The tree"); balances depend on the root and on the child order. |
| `rpca_phylo()` | **yes**: every node's tip set is a feature, and rooting decides which tip sets are clades | The trichotomy is the root (with length 0, as gemelli's); no warning. gemelli itself requires a rooted tree. |
| `dpcoa()`, `mpd()`, `mntd()`, `weighted_mpd()`, `weighted_mntd()`, `mpd_ses()`, `mntd_ses()` | **no**: patristic distances | Correct (their docs already say so). |

So ecodive silently gives root-dependent values for an unrooted tree, as
`skbio.diversity` does when not stopped by QIIME 2's type system.
`root_midpoint()` gives users the standard fix inside ecodive.

**Demand** (retrieved 2026-11-28). There is no defining software paper;
Farris (1972), the citation scikit-bio's docs give for midpoint rooting, has
537 OpenAlex citations 2022–26 (W2088481129; all fields). Europe PMC
full-text mentions 2022–26:

- `("midpoint root" OR "midpoint rooted" OR "midpoint rooting") AND (microbiome OR microbiota) AND PUB_YEAR:[2022 TO 2026]`: **584** (adding `"midpoint-root"` and `"midpoint-rooted"`: also 584);
- the same without the microbiome terms: 2,274;
- `("midpoint root" OR "midpoint rooted" OR "midpoint rooting" OR "midpoint-root") AND UniFrac AND PUB_YEAR:[2022 TO 2026]`: 124;
- `("align-to-tree-mafft-fasttree") AND PUB_YEAR:[2022 TO 2026]`: 354 (QIIME 2's tree pipeline, whose output is midpoint-rooted, so its users root without mentioning it);
- baselines: `(UniFrac) AND (microbiome OR microbiota)`: 13,903; `("Faith PD" OR "Faith's PD" OR "Faith's phylogenetic diversity") AND (microbiome OR microbiota)`: 1,180.

Demand score **3** (~300–1,000 mentions; implicit in every QIIME 2
phylogenetic analysis). Effort score **2** (low-to-medium: a short port,
but rerooting an ape edge matrix and renumbering it, plus the edge cases
below, need care). D − E = 1.


## Names

- **`root_midpoint()`**. Rule 2 (`<base>_<modifier>`): the base is the
  operation "root", the modifier the criterion, so that later rooting
  methods sort with it (`root_minvar()` under **Later**; an outgroup
  version if asked). Not `midpoint()` (phangorn's, and too vague beside
  ecodive's statistics) and not `root()` (ape's generic). No collision in
  `NAMESPACE`.
- It is a tree utility, not a metric: it joins no registry, takes no
  `cpus` (one O(n) pass; `read_tree()` takes none either) and returns a
  `phylo`, not an ecodive result (no `display`).
- **Same names in other packages:** `phangorn::midpoint()`,
  `phytools::midpoint.root()`, `castor::root_at_midpoint()`; `ape::root()`
  roots on an outgroup or node. None is masked.
- **One route only.** A standalone function, **not** a `root = 'midpoint'`
  option on tree-taking functions. Reasons:
  - Rooting is a preparation step done once per tree, as in QIIME 2
    (`midpoint-root` is its own action) and in phyloseq workflows
    (`phy_tree(ps) <- phangorn::midpoint(phy_tree(ps))`).
  - An option would have to be added to `faith()`, five UniFrac
    functions, `philr()`, `rpca_phylo()`, `alpha_div()`, `beta_div()`,
    `alpha_div_rarefied()`, `beta_div_rarefied()`, `rarefaction_curve()`
    and the planned [phylo_hill.md](phylo_hill.md) metrics, and passed
    through the wrappers, and every call would reroot the same tree
    again.
  - Results (philr coordinates, rpca_phylo loadings) carry the tree they
    used; one rooted tree keeps them consistent with each other.
  The docs of every root-dependent function point to it (see **Docs**).


## Design

### Signature

```r
root_midpoint(tree)
```

- `tree`: a `phylo` with branch lengths. Not a phyloseq or rbiom object:
  users replace the embedded tree themselves (data handling stays in
  rbiom), e.g. `tree <- root_midpoint(read_tree(file))`.

Validation (an internal `tree_check()`, shared with
[tree_plot.md](tree_plot.md), whichever is built first; `validate_tree()`
can't be reused because it also matches `counts`):

- `inherits(tree, 'phylo')`; `edge` an integer two-column matrix;
  `Ntip >= 2`; nodes 1..(Ntip + Nnode); one root (a parent that is never
  a child); every other node a child exactly once; no cycles.
- `edge.length` present, finite and \eqn{\ge 0}. A tree without lengths
  (as `read_tree()` returns when every length is 0) is an error ("midpoint
  rooting needs branch lengths"). Negative lengths (neighbour joining can
  produce them) are an error listing how many; **Ask the user** whether to
  allow them (scikit-bio does, silently).
- The root need not be node `Ntip + 1` on input; the output always is.

### Algorithm (port of scikit-bio's `root_at_midpoint(reset = True)`)

Work on child lists built from the edge matrix, children in edge-matrix
order (the order scikit-bio would read them from the same Newick). All of
it is one C function, `C_root_midpoint()` in `src/root_midpoint.c`, with
explicit stacks (no recursion: 100,000-tip caterpillar trees must work).
O(n) time and memory; single-threaded, so trivially deterministic.

1. **Unroot a rooted input** (scikit-bio `unroot()`): if the root has
   exactly two children \eqn{c_0, c_1}, choose `side = 1` if \eqn{c_0} is
   a tip and \eqn{c_1} is not, else `side = 0`; the chosen child
   \eqn{c_s} absorbs the root: its children followed by the other child
   (`side = 0`), or the other child followed by its children (`side = 1`),
   become the root's children, the other child's length becomes
   \eqn{L_{c_0} + L_{c_1}}, and the root takes the chosen child's node
   label. A root with one child or three or more is left as it is.
   - **Two tips** (both root children are tips): scikit-bio's `unroot()`
     then drops a tip (`chosen.children` is empty), a reference bug. Don't
     port it: a two-tip tree keeps its single path, and step 4 puts the
     root at its middle.
   - A root edge (`tree$root.edge`) is dropped, as `read_tree()` does.
2. **Diameter** (scikit-bio `maxdist()`), in postorder. Each node keeps
   (up, up_tip, in, in_tip1, in_tip2): the longest path down to a tip,
   and the longest tip-to-tip path within its subtree. A tip is
   \eqn{(0, \text{self}, 0, -, -)}. An internal node with two or more
   children:
   - forms \eqn{u_c = \text{up}_c + L_c} for each child, then **sorts the
     children by \eqn{u_c} decreasing, stably** (Python's `sort(reverse =
     True)` keeps the original order among ties);
   - takes the largest `in` over the children (the **first** maximal one,
     as Python's `max()`);
   - crossing \eqn{x = u_{(1)} + u_{(2)}}: if \eqn{x >} that `in`
     (strictly), the node's best pair is (up_tip of the first, up_tip of
     the second sorted child) with length \eqn{x}; otherwise it inherits
     the child's best pair;
   - `up` = \eqn{u_{(1)}} with its tip.
   A node with one child inherits everything, adding \eqn{L_c} to `up`.
   The root's `in` is the diameter \eqn{D} between \eqn{t_1} (the first
   sorted tip) and \eqn{t_2}. **Ties** therefore go to the earlier child in
   the (unrooted) child order, exactly as in scikit-bio; port this order so
   that tied trees root at the same place.
3. **Zero diameter** (\eqn{D = 0}): every tip-to-tip path has length 0.
   scikit-bio returns the unrooted tree unchanged; ecodive stops with an
   error ("all tip-to-tip distances are 0") rather than return a tree that
   isn't midpoint-rooted. (With `read_tree()`, such a tree already has no
   `edge.length`.)
4. **Find the midpoint** (scikit-bio's climb). \eqn{h = D / 2}. Let
   \eqn{\ell} be the lowest common ancestor of \eqn{t_1, t_2}. Climb from
   \eqn{t_1} if its distance up to \eqn{\ell} exceeds \eqn{h}, else from
   \eqn{t_2}. Starting at the tip with \eqn{d = 0}, while
   \eqn{d + L_{\text{node}} < h}: \eqn{d \leftarrow d + L_{\text{node}}},
   move to the parent. Then:
   - if \eqn{d + L_{\text{node}} = h} **exactly** (floating-point `==`, as
     scikit-bio), the root is the node's parent (case 1);
   - otherwise a **new node** is inserted on the node's branch at distance
     \eqn{h - d} above the node: the lower piece has length \eqn{h - d}, the
     upper piece \eqn{L_{\text{node}} - (h - d)} (case 2).
   Sum in exactly this order (`d + L`), so that the case-1 test and the
   lengths are bit-identical to scikit-bio's.
   - **Zero-length branches:** the climb passes through them (\eqn{d}
     doesn't grow), so when the midpoint falls on a set of nodes joined by
     zero-length branches, case 1 picks the **lowest** of them on the
     climbing side.
   - The midpoint can't be a tip once \eqn{D > 0} (scikit-bio's docstring
     mentions a `TreeError` for that case, but no code path raises it).
5. **Reroot** (scikit-bio `unrooted_move()`): walk from the new root up to
   the old root, reversing each edge on the path: each old parent is
   appended **last** to its former child's children, and takes over the
   length of the edge it now hangs from (the branch keeps its length; only
   its direction changes). The new root gets no length. The old root keeps
   its other children (two or more after step 1), so no one-child node is
   created; one-child nodes already in the input are kept, as scikit-bio
   keeps them.
6. **Renumber** as ape and `read_tree()` do, which `new_ecotree()` needs:
   tips keep their numbers 1..Ntip (so `tip.label` is unchanged), the root
   is `Ntip + 1`, and internal nodes are numbered in preorder (children in
   the order of step 5); the edge matrix is in that preorder ("cladewise").
   The R wrapper assembles the `phylo`: `edge`, `edge.length`, `Nnode`,
   `tip.label`, `node.label` (permuted with the nodes; the inserted root
   gets `""`), `attr(, 'order') <- 'cladewise'`, no `root.edge`.

**Node labels stay with their nodes** (QIIME 2's call passes
`branch_attrs = []`; ape's `root(edgelabel = FALSE)` default). Trees from
FastTree or IQ-TREE often hold **support values** as node labels, and a
support value belongs to a branch, not a node (Czech et al. 2017), so after
rerooting the supports on the path to the old root sit on the wrong side.
The docs say so; `phangorn::midpoint()` instead assumes "support" by
default (its `node.labels` argument). **Ask the user** whether to offer a
switch (see **Open questions**).

**Result rootedness.** In case 2 the new root has two children. In case 1
the root is an existing node and keeps all its neighbours, so it may have
three or more children; `ape::is.rooted()` then says `FALSE`, as scikit-bio
leaves it. ecodive's functions use node `Ntip + 1` as the root regardless,
so they compute from the midpoint either way. The docs say this, and that
`ape::multi2di()` adds a zero-length branch if a binary root is wanted.

### Result

A `phylo` (class `'phylo'`, order `'cladewise'`): the same tips, the same
patristic distances, rooted at the midpoint. Not an ecodive result: no
`display`, no `method`, no print method (ape's `print.phylo()` applies when
ape is loaded).


## Reference implementations

- **Port:** scikit-bio, the methods named above. Header of
  `src/root_midpoint.c`: the BSD-3 text with "Copyright (c) 2013--,
  scikit-bio development team", and "C port of
  `TreeNode.root_at_midpoint()` (with `maxdist()`, `unroot()`,
  `unrooted_move()`) from scikit-bio <version>; restructured for ecodive's
  edge matrices, see plans/root_midpoint.md". scikit-bio is already credited
  in `inst/COPYRIGHTS` and `Authors@R` (alpha metrics, rpca_phylo); add
  this file to its `Files:` stanza.
- **Fixtures** (`data-raw/expected/root_midpoint.py`, text outputs under
  `data-raw/expected/root_midpoint/`): scikit-bio (pinned version, in a
  scratch virtual environment) running exactly QIIME 2's call,
  `TreeNode.read([newick]).root_at_midpoint(reset=True, branch_attrs=[],
  root_name=None)`. For each tree write a canonical form: one line per
  non-root node with its sorted tip set, its length (`repr()`, 17
  significant digits) and its parent's sorted tip set; plus the root's
  children. Trees:
  - scikit-bio's docstring example `((a:1,b:1)c:2,(d:3,e:4)f:5,g:1)h;`
    (expected `((d:3.0,e:4.0)f:2.0,((a:1.0,b:1.0)c:2.0,g:1.0)h:3.0);`);
  - `ex_tree` (rooted: exercises step 1);
  - random trees with continuous lengths (50, 500 and 10,000 tips;
    10,000 also times ecodive);
  - **ties:** all lengths 1 on a balanced and a caterpillar tree, and two
    equally long diameters in different clades;
  - **case 1:** a tree built so that the midpoint is exactly an internal
    node (dyadic lengths, so the sums are exact);
  - zero-length branches, including a zero-length tip and a zero-length
    branch at the midpoint;
  - polytomies; a one-child node; node labels (to check they move with
    their nodes);
  - three tips (a star).
  The two-tip tree is not run through scikit-bio (its `unroot()` drops a
  tip); its expected result is written by hand.
- **Cross-check** (`data-raw/expected/root_midpoint.r`): phangorn
  `midpoint()` (GPL, run as a black box from a scratch library) on the same
  trees, compared on root position (the tip sets on each side of the root
  and the two distances to it). Differences are expected only on ties;
  record them in "Decisions made while implementing".


## Tests (`test-root_midpoint.r`)

- **Fixtures:** canonical forms equal scikit-bio's (tip sets exactly,
  lengths at 1e-15 relative; they are the same sums in the same order).
- **Invariants** on random trees (written in the test, no reference
  package): patristic distances unchanged (an O(n²) helper over the edge
  matrix for small trees); the two diameter tips are at distance \eqn{D/2}
  from the new root; no tip is farther than \eqn{D/2} from it; tips keep
  their numbers and labels; the root is node `Ntip + 1`; the edge matrix is
  in preorder and `read_tree()`-compatible (so `faith()` and the UniFrac
  functions run on it); idempotence (rooting the result again gives the
  same canonical form).
- **Downstream:** `faith(counts, root_midpoint(tree))` equals
  `skbio.diversity.alpha.faith_pd` on the scikit-bio-rooted tree (added to
  the `.py` fixtures), and `unweighted_unifrac()` likewise against
  `skbio.diversity.beta.unweighted_unifrac` on two samples; and
  `weighted_unifrac()`, `mpd()`, `dpcoa()` give identical results before
  and after rooting (root-invariant).
- Edge cases: two tips (root at the middle, two children of length
  \eqn{D/2}); three tips; a rooted input (step 1, both `side` cases); a
  root with one child; node labels follow nodes and the new root's label is
  `""`; `root.edge` dropped.
- Errors: not a `phylo`; one tip; no `edge.length`; `NA` or negative
  lengths; all distances 0; two roots; a cycle.
- Speed: a 100,000-tip caterpillar tree (no stack overflow, well under a
  second).
- Smoke line: `root_midpoint(ex_tree)` returns a `phylo` with 6 tips.


## Docs

- Rd page in "Utilities & Helpers" next to `read_tree()`
  (`pkgdown/_pkgdown.yml`). Explain midpoint rooting and its assumption
  (roughly equal rates; Hess & De Moraes Russo 2007 tested how often it
  finds the true root), the table above of which ecodive functions depend
  on the root, the tie and zero-length rules, that node labels stay with
  their nodes (and what that means for support values), and that a case-1
  root may keep three children.
- **"Differences from scikit-bio":** a two-tip tree keeps both tips; a
  tree with all distances 0 is an error rather than returned unrooted;
  negative lengths are an error (if the user agrees); the output is
  numbered as ape numbers trees.
- **"Same names in other packages":** as in **Names**.
- One sentence in the `@param tree` docs (`R/documentation.r`) and in
  `faith()`, the UniFrac pages, `philr()`, `rpca_phylo()` and
  `read_tree()`: "the result depends on where the tree is rooted; an
  unrooted tree (for example from FastTree) should be rooted first, e.g.
  with [root_midpoint()]". The patristic-distance methods say the root
  doesn't matter (they already do).
- Example: `tree <- root_midpoint(ex_tree)` then `faith(ex_counts, tree =
  tree)`, left bare.
- NEWS.


## Open questions

1. **Ask the user:** warn when a root-dependent function (`faith()`, the
   root-dependent UniFrac variants, `philr()`, `rpca_phylo()`, and the
   [phylo_hill.md](phylo_hill.md) metrics) gets a tree whose root has three
   or more children? Recommended: yes, one warning per call naming
   `root_midpoint()`, because today the values silently depend on where the
   Newick file starts. The cost is a new warning for every user who passes
   a FastTree tree unrooted; `philr()` already warns.
2. **Ask the user:** negative branch lengths: error (recommended) or
   allowed as scikit-bio allows them?
3. **Ask the user:** a switch for support values, e.g. `edge_labels =
   FALSE` (ape's `edgelabel`; `TRUE` moves each node label with the branch
   above it, as phangorn's default `node.labels = "support"`)? Recommended:
   not now; document it, and add the switch if asked.


## Later

- **`root_minvar()`**: minimum-variance rooting (Mai, Sayyari & Mirarab
  2017; FastRoot, MIT, port source): the root is placed where the variance
  of the root-to-tip distances is smallest. On each branch that variance is
  a quadratic in the root's position, so two linear passes (bottom-up sums
  of tip counts, distances and squared distances, then top-down) find the
  optimum branch and position in closed form. Less sensitive than midpoint
  rooting to one long branch. Demand: Mai et al. (2017) 65 OpenAlex
  citations 2022–26 (W2743986353); Europe PMC `("minimum variance rooting"
  OR MinVar OR "MV rooting") AND PUB_YEAR:[2022 TO 2026]` 40, all fields.
  Low demand, so only if asked.
- An outgroup version (`ape::root(outgroup =)`) if asked.


## References

- Farris, J. S. (1972). Estimating phylogenetic trees from distance
  matrices. *American Naturalist*, 106(951), 645–668.
  doi:10.1086/282802
- Hess, P. N., & De Moraes Russo, C. A. (2007). An empirical test of the
  midpoint rooting method. *Biological Journal of the Linnean Society*,
  92(4), 669–674. doi:10.1111/j.1095-8312.2007.00864.x
- Mai, U., Sayyari, E., & Mirarab, S. (2017). Minimum variance rooting of
  phylogenetic trees and implications for species tree reconstruction.
  *PLoS ONE*, 12(8), e0182238. doi:10.1371/journal.pone.0182238
- Czech, L., Huerta-Cepas, J., & Stamatakis, A. (2017). A critical review
  on the use of support values in tree viewers and bioinformatics toolkits.
  *Molecular Biology and Evolution*, 34(6), 1535–1542.
  doi:10.1093/molbev/msx055
- Bolyen, E., Rideout, J. R., Dillon, M. R., et al. (2019). Reproducible,
  interactive, scalable and extensible microbiome data science using QIIME
  2. *Nature Biotechnology*, 37, 852–857. doi:10.1038/s41587-019-0209-9
- Price, M. N., Dehal, P. S., & Arkin, A. P. (2010). FastTree 2:
  approximately maximum-likelihood trees for large alignments. *PLoS ONE*,
  5(3), e9490. doi:10.1371/journal.pone.0009490
- Lozupone, C., & Knight, R. (2005). UniFrac: a new phylogenetic method for
  comparing microbial communities. *Applied and Environmental
  Microbiology*, 71(12), 8228–8235. doi:10.1128/AEM.71.12.8228-8235.2005
- Faith, D. P. (1992). Conservation evaluation and phylogenetic diversity.
  *Biological Conservation*, 61(1), 1–10.
  doi:10.1016/0006-3207(92)91201-3


## Decisions made while implementing

Asked of the user up front (2026-11-29):

1. **Warning: yes, but not for a root at the midpoint.** `faith()`,
   `unweighted_unifrac()`, `normalized_unifrac()`, `generalized_unifrac()`,
   `variance_adjusted_unifrac()`, `philr()` / `philr_distance()` and
   `rpca_phylo()` call `warn_unrooted()` (R/root_midpoint.r), which warns
   once per call when node `Ntip + 1` (the root the C tree walks use) has
   three or more children **and** the two largest root-to-tip distances
   through different children differ by more than 1e-8 relative
   (`C_root_balance()`, O(n)). The exception exists because a case-1 result
   of `root_midpoint()` can have a three-child root (scikit-bio's too), and
   must not be told to root itself. The warning reaches `alpha_div()`,
   `beta_div()` and the rarefied wrappers through the functions they call;
   `alpha_div_rarefied()`, `beta_div_rarefied()` and `rarefaction_curve()`
   already collect duplicate warnings into one. `weighted_unifrac()`
   (root-invariant), `dpcoa()`, the MPD/MNTD family and the Stegen
   functions don't warn. A tree without `edge.length` is not checked (only
   `philr()` accepts one; its polytomy warning still fires). `philr()` can
   now give two warnings for an unrooted tree: this one, and its existing
   one about resolving the basal trichotomy.
2. **Negative branch lengths are allowed**, as in scikit-bio (the user's
   choice; the plan recommended an error). They pass through the same
   algorithm; the fixture `negative` matches scikit-bio.
3. **`edge_labels = FALSE` was added** (the user's choice; the plan
   recommended "not now"). `TRUE` is scikit-bio's
   `branch_attrs = ["name"]`: labels move with their branches in
   `insert()` and `unrooted_move()`, both pieces of a split branch keep its
   label, the root's label is `""`. One difference: scikit-bio can copy a
   **tip's** name to the internal node above an inserted root; ecodive
   never moves tip labels (tips have no `node.label`), so that branch gets
   `""`. As in scikit-bio's `unroot()`, the merged branch of a two-child
   root keeps the label of the child not merged into the root; the merged
   child's label goes to the root and is then overwritten or blanked.

Made while implementing:

- **Reference versions:** scikit-bio **0.7.4** (current on PyPI) in a
  Python 3.13 venv; phangorn **2.12.1** and phytools 2.5.2 (CRAN's
  builds for this container's R 4.3.3, not phangorn 3.0.0.1).
- **Python's `sum()` is compensated** (Neumaier) from Python 3.12, and
  `TreeNode.depth()` uses it to choose the climbing tip, so
  `C_root_midpoint()` sums that one depth the same way
  (`neumaier_add()`); every other sum is sequential, as in scikit-bio.
- **Ties** follow scikit-bio exactly: the first two of a stable decreasing
  sort of `up + length`, the first maximal `in`, a strict `>` for the
  crossing path. All tie fixtures (balanced, caterpillar, two diameters in
  different clades, zero-length branches at the midpoint) match.
- **A root with one child** is dropped with its branch after rerooting,
  together with any one-child ancestors that are left childless; a
  one-child node left above them is kept. (scikit-bio leaves the old root
  as an unnamed tip; the fixture script removes it before comparing.)
- **Two tips**: step 1 is skipped (scikit-bio would drop a tip), and after
  rerooting the old root, left with one child, is spliced out: lengths
  `h - d` and `(L - (h - d)) + L_other`, the climbing tip first. Only
  two-tip trees are spliced; elsewhere one-child nodes are kept, as
  scikit-bio keeps them (e.g. `chosen_one_child`).
- **A guard on the climb:** if rounding carried the climb up to the
  diameter tips' common ancestor (scikit-bio would climb past it and
  fail), that ancestor becomes the root. Never reached in the tests
  (`# nocov`).
- **Validation** is an internal `tree_check()` (R/root_midpoint.r), not
  `validate_tree()` (which needs `counts`): a `phylo`; a two-column numeric
  edge matrix without `NA`; at least 2 tips; `Nnode`; node numbers in
  1..Ntip + Nnode; no node with two parents; exactly one root; every tip a
  child; no tip with children; no childless internal node; finite
  `edge.length`, one per edge (an all-zero tree from `read_tree()` has
  none: "needs branch lengths"); `node.label` NULL or one per internal
  node. A cycle (only possible off the root's component) is caught in C.
  `tree_plot()`, when built, can reuse `tree_check()`.
- **`read_tree()`'s class and `print()` are unchanged:** it returns a
  plain `phylo` (ape's `print.phylo()` applies when ape is loaded), and
  `root_midpoint()` returns one too. A "rooted" class would be lost by any
  ape operation and would add nothing the root's child count doesn't
  say. `read_tree()`'s docs gain a "Rooting" paragraph and a
  `@seealso [root_midpoint()]`.
- **Docs:** the `@param tree` sentence went into `R/documentation.r` (so
  `faith()` and the UniFrac pages inherit it, naming
  `weighted_unifrac()` as the exception), `beta_div()`'s `@param tree`,
  `rpca_phylo()`'s, `philr()`'s **The tree** section and `read_tree()`.
  `vignette("ecodive")` gains one paragraph.
- **Fixtures:** `data-raw/expected/root_midpoint.{r,py}`. The canonical
  form identifies each node by (smallest tip number below it, tips below
  it, nodes below it), which is unique even for one-child chains and much
  smaller than tip-set strings. The 10,000-tip tree's 40,000 canonical rows
  (2.4 MB) go to `rooted_large.tsv`, git-ignored and read only by the R
  script; its Newick uses 8 significant digits (17 for the others) to keep
  `trees.tsv` at 370 kB. `tests/full/expected/root_midpoint.rds` is 56 kB.
- **Idempotence** is tested on where the root is (every tip's depth), not
  on the edge matrix: rooting a rooted tree again unroots it first, which
  reorders the children.
- **COPYRIGHTS:** the scikit-bio stanza for `src/rpca_phylo.c`'s tree
  operations now also lists `src/root_midpoint.c` and `R/root_midpoint.r`;
  scikit-bio's `Authors@R` comment names midpoint rooting.
- **Speed:** 100,000 tips in about 0.1 s (0.01 s in C; the rest is
  `tree_check()`), against 1.4 s for `phangorn::midpoint()`. The
  10,000-tip fixture: 0.004 s (scikit-bio: 0.05 s).
- **phangorn / phytools cross-check** (output only): every tree's tip
  depths from the root agree with ecodive's to 1.4e-14, ties included.
  The root's child groupings differ only where expected: case-1 trees
  (`case1_node`, `case1_root`, `zero_tip`, `zero_mid`, `zero_mid2`,
  `rooted_side1`, `negative`), for which both packages make a binary root
  with a zero-length branch at the same point, and `one_child_root2`,
  which both reject ("trees have different labels"; with
  `node.labels = "label"` phangorn keeps the old root as a tip, as
  scikit-bio does).


## Outcome (from the implementing session's final report)

Committed as 8caa8be (2026-11-29).

- `root_midpoint(tree, edge_labels = FALSE)` in `R/root_midpoint.r`,
  `C_root_midpoint()` and `C_root_balance()` in `src/root_midpoint.c`;
  `warn_unrooted()` called from `faith()`, the four root-dependent UniFrac
  variants, `philr()` / `philr_distance()` and `rpca_phylo()`.
- **scikit-bio 0.7.4:** all 21 fixture trees (both label modes; 50, 500
  and 10,000 random tips, ties, case 1 and 2, zero-length and negative
  branches, polytomies, one-child nodes, rooted inputs on both sides)
  give identical structure and labels and bit-identical lengths (largest
  difference 0). On the rooted 50-tip tree, `faith()` matches `faith_pd`
  to 2.8e-16 relative, `unweighted_unifrac()` to 2.2e-16 and
  `weighted_unifrac()` to 1.8e-15 absolute.
- **phangorn 2.12.1 / phytools 2.5.2** (output only): the same root
  position on every tree (tip depths within 1.4e-14); groupings differ
  only on case-1 trees (their binary root with a zero-length branch) and
  the one-child root.
- **Tests:** CRAN suite 637 results (baseline 635), full suite 46,825
  (baseline 46,517), all ok on an -O2 install with R 4.3.3; 100% coverage
  of the new R and C code; `R CMD check --no-manual --ignore-vignettes`:
  1 NOTE (installed size, as before).
- **Speed:** 100,000 tips in about 0.1 s.
