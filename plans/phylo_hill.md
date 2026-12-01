# `hill_phylo()`, `shannon_phylo()`, `bwpd()`: phylogenetic diversity of order q, phylogenetic entropy, balance-weighted PD, and Rao's Q

**Priority:** 91 (added 2026-11-28). **Tier:** formula (Chao, Chiu &
Jost 2010; Allen et al. 2009) + port (scikit-bio `phydiv()`, BSD-3, for
BWPD and unrooted PD). The R references are GPL and output-only. Checked
2026-11-28:

| Reference | Licence (how verified) | Use |
|:----------|:-----------------------|:----|
| **scikit-bio** `skbio/diversity/alpha/_pd.py` (main branch, read 2026-11-28): `phydiv()`, `_phydiv()`, `faith_pd()` | **BSD-3**: `LICENSE.txt` ("Copyright (c) 2013--, scikit-bio development team"); file header "Distributed under the terms of the Modified BSD License" | **port source** for `bwpd()` (the rooted/unrooted branch sets and the balance weights); fixtures |
| entropart 1.6-16 `ChaoPD()`, `AllenH()`, `PhyloDiversity()` | "GNU General Public License" (`DESCRIPTION`) | **output-only** (Rd pages read): fixtures for `hill_phylo()` (`Normalize = FALSE`) and `shannon_phylo()` |
| iNEXT.3D 1.0.12 `ObsAsy3D(diversity = "PD", method = "Observed")` | GPL (≥ 3) (`DESCRIPTION`) | **output-only** (Rd read; the vignette is a PDF, not read): fixtures; it is how most ecologists get qPD now |
| hilldiv 1.5.1 `hill_div(count, qvalue, tree)` (Alberdi & Gilbert 2019); hilldiv2 2.0.5 | GPL-3 (`DESCRIPTION`; GitHub licence API for hilldiv2) | **output-only** (Rd read): fixtures on ultrametric trees (its docs require an ultrametric tree) |
| guppy `fpd` (pplacer; McCoy & Matsen 2013) | GPL-3 (`COPYING`) | docs only (`docs/details/guppy_fpd.rst` read): its columns are `phylo_entropy`, `quadratic`, `unrooted_pd`, `rooted_pd`, `bwpd`, `bwpd_<theta>` and Chao's qD(T); not run (it needs placement files) |
| picante 1.8.4 `raoD()` | GPL-2 (`DESCRIPTION`) | **output-only** (Rd read): Rao's Q convention check |
| ade4 `divc()`; FD 1.0-12.6 `dbFD()` (`RaoQ`, via `divc`) | GPL | **output-only** (Rd pages read): Rao's Q convention check |

Read [README.md](README.md) first, and [alpha_metrics.md](alpha_metrics.md)
(the alpha-metric pattern this follows), [phylo_structure.md](phylo_structure.md)
(`weighted_mpd()`, which is Rao's Q) and [root_midpoint.md](root_midpoint.md)
(two of these metrics depend on the root).


## What it is

ecodive has one phylogenetic alpha metric that counts abundance only
through presence, Faith's PD, and the pairwise-distance metrics
(`mpd()`, `weighted_mpd()`, ...). The standard abundance-sensitive
generalisations are missing:

- **Phylogenetic Hill numbers** (Chao, Chiu & Jost 2010), qPD: the
  effective total branch length of order \eqn{q}. \eqn{q = 0} is
  **Faith's PD**, \eqn{q = 1} is a transform of **Allen et al.'s (2009)
  phylogenetic entropy**, \eqn{q = 2} a transform of **Rao's quadratic
  entropy**. They are what Chao et al. (2014), Alberdi & Gilbert (2019,
  hilldiv) and iNEXT.3D recommend for DNA-based diversity, as Hill numbers
  are for taxonomic diversity (ecodive's `hill()`).
- **Phylogenetic entropy** \eqn{H_p} (Allen et al. 2009): the phylogenetic
  Shannon index.
- **Balance-weighted PD**, \eqn{\text{BWPD}_\theta} (McCoy & Matsen 2013):
  an unrooted PD in which each branch counts by how evenly the sample's
  abundance is split across it. scikit-bio's `phydiv()` and guppy `fpd`
  compute it. It does not depend on the root, which matters because most
  microbiome trees are unrooted (see [root_midpoint.md](root_midpoint.md)).
  \eqn{\theta = 0} gives the **unrooted PD** (Pardi & Goldman 2007).
- **Rao's quadratic entropy** \eqn{Q} (Rao 1982; Botta-Dukát 2005 for
  traits) is already in ecodive: it is exactly `weighted_mpd()`, with a
  tree or with `taxa_dm` (see **Rao's Q** below). It needs only aliases
  and docs.

**Demand** (retrieved 2026-11-28). OpenAlex citations 2022–26: Chao, Chiu
& Jost (2010) 176 (W2106651885; 31–38 a year, flat); Allen et al. (2009)
57 (W1986908574); McCoy & Matsen (2013) 21 (W2120878769); Rao (1982) 622
(W2129802470; 111 in 2022 → 146 in 2026, mostly functional ecology);
Botta-Dukát (2005) 567 (W4238601639); Alberdi & Gilbert (2019, hilldiv's
guide) 216 (W2933955417); Chao, Chiu & Jost (2014, the Annual Review that
unifies the framework) 834 (W2141034720). Europe PMC microbiome full-text
mentions 2022–26:

- `("phylogenetic Hill" OR hilldiv OR "phylogenetic diversity of order" OR "Rao's quadratic entropy" OR "Rao's Q") AND (microbiome OR microbiota) AND PUB_YEAR:[2022 TO 2026]`: **47**;
- `("phylogenetic Hill" OR hilldiv OR "phylogenetic diversity of order") AND (microbiome OR microbiota) AND PUB_YEAR:[2022 TO 2026]`: 41;
- `("phylogenetic diversity" AND "Hill numbers") AND (microbiome OR microbiota) AND PUB_YEAR:[2022 TO 2026]`: 54;
- `("quadratic entropy") AND (microbiome OR microbiota) AND PUB_YEAR:[2022 TO 2026]`: 42;
- `("phylogenetic entropy") AND (microbiome OR microbiota) AND PUB_YEAR:[2022 TO 2026]`: 11;
- `("balance-weighted phylogenetic diversity" OR BWPD) AND (microbiome OR microbiota) AND PUB_YEAR:[2022 TO 2026]`: 7;
- baseline: `("Faith PD" OR "Faith's PD" OR "Faith's phylogenetic diversity") AND (microbiome OR microbiota) AND PUB_YEAR:[2022 TO 2026]`: 1,180.

Demand score **2** (a few hundred citations; under 100 microbiome
mentions). Effort score **2** (low-to-medium: closed formulas plus a short
port, in the existing alpha C switch, with one new per-sample branch
accumulation that `src/unifrac.c` already does; fixtures from GPL packages
run as black boxes). D − E = 0.


## Names

They are alpha metrics, so they join `METRICS` (`div = alpha`, `phylo =
YES`, `weighted = YES`, `int_only = NO`) and run through `alpha_div()`,
`alpha_div_rarefied()`, `rarefaction_curve()` and `alpha_test()`, taking
`tree` exactly as `faith()` does (`tree = NULL` reads an embedded tree).

| id | Display name (`METRICS$name`) | alt_ids (letters only) | Extra argument |
|:---|:------------------------------|:-----------------------|:---------------|
| `hill_phylo` | Phylogenetic Hill Number | `qpd chaopd` | `q` (existing; default 2) |
| `shannon_phylo` | Phylogenetic Entropy (Allen) | `phyloentropy allenh allen` | none |
| `bwpd` | Balance-Weighted Phylogenetic Diversity (BWPD) | none | `theta` (new) |
| `weighted_mpd` (existing) | unchanged | add `raoq raosquadraticentropy quadraticentropy` | none |

- **Rule 2** (`<base>_<modifier>`), with `rpca_phylo()` as the precedent:
  the phylogenetic Hill number is `hill_phylo`, and Allen's phylogenetic
  Shannon entropy `shannon_phylo`, so each sorts beside its taxonomic
  base. Side effect: the prefixes `'hil'` and `'shan'` (today `hill` and
  `shannon`) become ambiguous and give the "matches multiple options" error,
  as `'gini'` did; exact names and aliases are unaffected. The alternative
  is guppy's names, `phylo_hill` / `phylo_entropy`, which change no
  existing prefix: **Ask the user**.
- `bwpd`: rule 1, McCoy & Matsen's acronym, which guppy and scikit-bio's
  docs use; nothing else in ecodive could be read into it.
- **`theta`** (new, parameter_names.md §1): BWPD's weighting exponent,
  \eqn{\theta \in [0, 1]} (McCoy & Matsen's \eqn{\theta}, guppy's
  `--theta`; scikit-bio calls it `weight`, which in ecodive would read as
  "weighted"). It is added to `alpha_div()`, `alpha_div_rarefied()` and
  `rarefaction_curve()` (as `q` and `bias_corrected` were) with a
  `validate_theta()`.
- Rao's Q is **not a new function** (recommended): `alpha_div(x, 'raoq',
  tree = tree)` and `alpha_div(x, "Rao's quadratic entropy", taxa_dm = d)`
  find `weighted_mpd()` through its aliases, and its Rd page gains a
  "Rao's quadratic entropy" section. **Ask the user** whether they want an
  exported `rao_q()` as well (a second name for one computation, against
  the one-function-per-method rule).
- Check every alias with README's snippet. `raoq` doesn't prefix or
  extend `raup` / `raupcrick` (beta). No alpha id starts with `bw`.
- **Same names in other packages:** entropart's `ChaoPD()` and `AllenH()`,
  hilldiv's `hill_div()`, picante's `raoD()` and `pd()`, scikit-bio's
  `phydiv()` and `faith_pd()`. None is masked.


## Design

### Signatures

```r
hill_phylo(counts, tree = NULL, q = 2, margin = 1L, cpus = n_cpus())
shannon_phylo(counts, tree = NULL, margin = 1L, cpus = n_cpus())
bwpd(counts, tree = NULL, theta = 1, margin = 1L, cpus = n_cpus())
```

`q`: one number \eqn{\ge 0}, `Inf` allowed (`validate_q()`, as `hill()`).
`theta`: one number in [0, 1]. Counts or proportions (each sample is
closed to proportions; no `norm`). `tree` as `faith()`: `validate_tree()`
adds zero columns for tips missing from `counts` and orders features as
`tree$tip.label`; branch lengths required.

### Definitions

For one sample: \eqn{x_j} the abundance of tip \eqn{j}, \eqn{N = \sum_j
x_j}. For each branch \eqn{b} (the edge above a node), \eqn{L_b} its
length, \eqn{c_b = \sum_{j \text{ below } b} x_j} and \eqn{a_b = c_b / N}.
\eqn{B = \{b : a_b > 0\}}, the branches from the sample's tips up to the
root (Faith's set). Natural logarithms throughout.

- **Mean base change** (Chao et al. 2010): \eqn{\bar{T} = \sum_{b \in B}
  L_b a_b = \sum_j (x_j/N)\, h_j}, with \eqn{h_j} tip \eqn{j}'s distance to
  the root. On an ultrametric tree \eqn{\bar{T} = T}, the root's age, for
  every sample.
- **`hill_phylo`**, \eqn{{}^qPD(\bar{T}) = \bar{T} \cdot {}^q\bar{D}(\bar{T})},
  with the effective number of lineages
  \deqn{{}^q\bar{D}(\bar{T}) = \Big(\sum_{b \in B} \frac{L_b}{\bar{T}}\, a_b^{\,q}\Big)^{1/(1-q)}, \quad q \ne 1,}
  \deqn{{}^1\bar{D}(\bar{T}) = \exp\Big(-\sum_{b \in B} \frac{L_b}{\bar{T}}\, a_b \ln a_b\Big),}
  and, as the limit \eqn{q \to \infty}, \eqn{{}^\infty\bar{D} = 1 / \max\{a_b
  : b \in B, L_b > 0\}} (1 whenever the root path has a branch of positive
  length). Special values: \eqn{q = 0} gives \eqn{\sum_{b \in B} L_b},
  **exactly `faith()`**; one taxon gives its root distance \eqn{h_j}; a star
  tree with all tips at length \eqn{L} gives \eqn{L \cdot} `hill(q)`.
- **`shannon_phylo`**, \eqn{H_p = -\sum_{b \in B} L_b\, a_b \ln a_b} (Allen
  et al. 2009). So \eqn{{}^1PD = \bar{T} \exp(H_p / \bar{T})}; a star tree
  gives \eqn{L \cdot} `shannon()`; one taxon gives 0.
- **`bwpd`** (McCoy & Matsen 2013; scikit-bio `phydiv(rooted = False,
  weight = theta)`):
  \deqn{\text{BWPD}_\theta = \sum_{b : 0 < c_b < N} L_b \big(2 \min(a_b, 1 - a_b)\big)^{\theta}.}
  Root-path branches (\eqn{c_b = N}) and absent branches (\eqn{c_b = 0})
  contribute nothing, so the value doesn't depend on the root.
  \eqn{\theta = 0} is the **unrooted PD** \eqn{\sum_{0 < c_b < N} L_b}
  (Pardi & Goldman 2007; guppy `unrooted_pd`); \eqn{\theta = 1} is fully
  weighted (guppy's `bwpd` column). One taxon gives 0.
- **Rao's Q** (Rao 1982): \eqn{Q = \sum_i \sum_j d_{ij}\, p_i p_j}, which is
  `weighted_mpd()`'s definition (\eqn{d} the patristic distance, or
  `taxa_dm`). Two identities, used in the tests and stated in the docs:
  \eqn{\sum_{b \in B} L_b a_b^2 = \bar{T} - Q/2}, so
  \eqn{{}^2PD(\bar{T}) = \bar{T}^2 / (\bar{T} - Q/2)}; and on an ultrametric
  tree Chao et al.'s \eqn{{}^2\bar{D}(T) = 1/(1 - Q'/T)} with \eqn{Q' =
  Q/2} computed from divergence times, which is picante's `raoD()` `Dkk`
  (its \eqn{t_{ij}} is "the phylogenetic distance to MRCA"). ade4's
  `divc()` (and so FD's `RaoQ`) uses a different scaling, ✱ confirmed from
  outputs (expected \eqn{\sum p_i p_j d_{ij}^2 / 2}); the docs give the
  conversion for each package.

**The root.** \eqn{\bar{T}}, `hill_phylo` and `shannon_phylo` use the path
to the root, as `faith()` does, so they depend on where the tree is rooted;
`bwpd` and Rao's Q don't. Their docs say so and point to `root_midpoint()`
([root_midpoint.md](root_midpoint.md)). A root edge is ignored (as by
`faith()`).

**Non-ultrametric trees** (the usual case for microbiome trees from
FastTree): Chao et al. (2010) replace \eqn{T} by each sample's \eqn{\bar{T}},
which keeps \eqn{q = 0} equal to Faith's PD and gives the identity with
Rao's Q above. iNEXT.3D instead uses a fixed reference time `PDreftime`
(default: "the age of the root of `PDtree`", the tree pruned to the pooled
assemblage's species), and entropart's `ChaoPD()` cites Chao et al. (2010)
for non-ultrametric trees. The two agree on ultrametric trees. ecodive uses
\eqn{\bar{T}} (**Ask the user**); the fixtures record what each reference
returns on a non-ultrametric tree, and a `reftime` argument stays under
**Later**.

**Edge cases** (one value per sample, `NA` as the existing metrics):
an empty sample is `NA` (`FOREACH_SAMPLE`); `hill_phylo` is `NA` when
\eqn{\bar{T} = 0} (every present tip at distance 0 from the root);
zero-length branches contribute 0 to every sum (and are left out of the
\eqn{q = \infty} maximum); `NA` branch lengths give `NA`, as in `faith()`.

### Algorithm (C, `src/alpha_div.c`)

Three new cases in the existing switch: `ADIV_HILL_PHYLO` (26),
`ADIV_SHANNON_PHYLO` (27), `ADIV_BWPD` (28), each with a setup function
like `faith_setup()` that builds the `ecotree_t` once (`new_ecotree()`),
and `sexp_extra` a list of the tree and `q` or `theta`.

1. **Branch counts per sample.** Per thread, a `double` buffer of length
   `n_edges` (zeroed once) and an `int` list of touched edges. For each
   present tip in feature order, walk up to the root adding \eqn{x_j} to
   each edge's buffer and recording first-touched edges: the walk of
   `FOREACH_NODE_WEIGHT` in `src/unifrac.c`. Accumulate **raw values, not
   proportions**, so that the test \eqn{c_b < N} is exact for integer
   counts (sums of integers below \eqn{2^{53}} are exact), as scikit-bio's
   `counts_by_node < counts_sum`. After the sample, zero only the touched
   entries. Cost O(S × depth) per sample. (If deep trees make this slow,
   the alternative is faith's marking walk, which stops at visited edges,
   then a pass over the marked edges in reverse preorder adding each child's
   count to its parent: O(m log m) for m spanning edges. Decide by
   benchmark; both are deterministic.)
2. **Per-sample sums** over the touched edges in **ascending edge index**
   (sort the touched list, so the summation order doesn't depend on the
   tips' walk order or the thread): \eqn{\bar{T}}, \eqn{\sum L a^q} (or
   \eqn{\sum L a \ln a}, or the max for \eqn{q = \infty}), or the BWPD sum.
   For `bwpd`, follow scikit-bio's arithmetic for 1e-15 agreement: `frac =
   c / N`; `bal = 2 * min(frac, 1 - frac)`; `bal^theta` only when
   \eqn{0 < \theta < 1} (scikit-bio skips the power at \eqn{\theta = 1}
   and uses the presence test at \eqn{\theta = 0}).
3. Threads over samples (`run_parallel()` with the existing per-sample
   split), so results are identical for any `cpus`. Sparse tables stay
   sparse (`ecomatrix_t` already iterates a sample's non-zeros).

### Result

As every alpha metric: a numeric vector, one value per sample, named by
sample. No attributes, no class.


## Reference implementations

- **Port:** scikit-bio's `_phydiv()` (BSD-3), for `bwpd`: the
  `included &= counts_by_node < counts_sum` rule, the balance
  \eqn{2\min(f, 1-f)} and the \eqn{\theta} power. Add `R/alpha_div.r` and
  `src/alpha_div.c` (already credited for scikit-bio's alpha metrics) to
  scikit-bio's `inst/COPYRIGHTS` stanza; the header note in
  `R/alpha_div.r` lists the new port. Note: `phydiv(rooted = None)`
  decides rootedness from the tree (two children at the root), so on a
  rooted tree its weighted result is the **rooted** RBWPD; fixtures must
  pass `rooted=False`.
- **Formulas:** Chao et al. (2010) and Allen et al. (2009), as written
  above; no code is ported for them.
- **Fixtures** (`data-raw/expected/phylo_hill.py` and `phylo_hill.r`; text
  outputs under `data-raw/expected/phylo_hill/`), on `ex_counts` /
  `ex_tree` (rooted, non-ultrametric), a random ultrametric tree (from
  `ape::rcoal()` in the generator) with a random count table, and the same
  table on a random non-ultrametric tree with a polytomy and a zero-length
  branch:
  - scikit-bio: `phydiv(counts, taxa, tree, rooted=False, weight=w)` for
    `w` in False, 0.25, 0.5, True; `phydiv(rooted=True, weight=False)`
    (= `faith()`); `faith_pd()`.
  - entropart (scratch library): `ChaoPD(Ps, q, tree, Normalize = FALSE)`
    for q in 0, 0.5, 1, 2, 3 (and `Normalize = TRUE` for \eqn{{}^q\bar{D}});
    `AllenH(Ps, q = 1, tree, Normalize = FALSE)`. Check `Prune = FALSE`
    keeps the full tree's root (it adds zero probabilities).
  - iNEXT.3D: `ObsAsy3D(data, diversity = "PD", q = c(0, 1, 2), method =
    "Observed", PDtree = tree, PDtype = "PD", nboot = 0)`, and with
    `PDtype = "meanPD"`.
  - hilldiv: `hill_div(count, qvalue, tree)` on the ultrametric tree only
    (what it returns, qPD or \eqn{{}^q\bar{D}}, is read from the outputs).
  - picante `raoD()` (ultrametric tree) and ade4 `divc()` with
    `cophenetic()` distances, against `weighted_mpd()`, for the Rao's Q
    docs.
  - Record in "Decisions made while implementing" how each reference
    treats the non-ultrametric tree and tips absent from the sample, and
    whether iNEXT.3D's pruning to the pooled species changes the root.


## Tests (`test-phylo_hill.r`)

- **Fixtures:** `bwpd()` equals scikit-bio's `phydiv(rooted=False)` at
  1e-14 for each \eqn{\theta}; `hill_phylo()` equals entropart's
  `ChaoPD(Normalize = FALSE)` (and iNEXT.3D / hilldiv where they apply) at
  1e-10; `shannon_phylo()` equals `AllenH(q = 1, Normalize = FALSE)` at
  1e-10.
- **Identities** (no reference needed): `hill_phylo(q = 0)` equals
  `faith()` exactly; `hill_phylo(q = 1)` equals \eqn{\bar{T}
  \exp(H_p/\bar{T})} from `shannon_phylo()` and \eqn{\bar{T}}; `hill_phylo(q
  = 2)` equals \eqn{\bar{T}^2 / (\bar{T} - Q/2)} with \eqn{Q} from
  `weighted_mpd()`; on a star tree with equal lengths \eqn{L},
  `hill_phylo()` equals \eqn{L \cdot} `hill()` for several q (Inf
  included) and `shannon_phylo()` equals \eqn{L \cdot} `shannon()`;
  `bwpd(theta = 0)` equals the unrooted PD computed by hand; `bwpd()` is
  unchanged by `root_midpoint()` (once that exists) and by rerooting by
  hand, while `hill_phylo()` changes.
- `hill_phylo()` decreases in q; counts and proportions give the same
  values; dense and sparse inputs agree; `margin = 2`; `identical()` for
  `cpus` 1, 2, 4.
- Through the wrappers: `alpha_div(x, 'hill_phylo', tree = t, q = 1)`,
  `alpha_div(x, 'bwpd', tree = t, theta = 0.5)`, `alpha_div(x, 'raoq', tree
  = t)` equal the direct calls; `alpha_div_rarefied()` and
  `rarefaction_curve()` accept `theta`.
- Edge cases: an empty sample (`NA`); one taxon (`hill_phylo` = its root
  distance, `shannon_phylo` = 0, `bwpd` = 0); every tip at distance 0
  (`NA`); zero-length branches; a polytomy; tips in the tree but not in
  `counts`; invalid `q` (negative, length 2) and `theta` (−0.1, 1.5, `NA`)
  with their messages.
- Smoke lines: one per new function.


## Docs

- One Rd page per function in the "Phylogenetic metrics" family
  (`@family Phylogenetic metrics`), listed under "Alpha Diversity" →
  "Phylogenetic metrics" in `pkgdown/_pkgdown.yml` next to `faith`; add the
  new ids to `alpha_div()`'s `metric` list and its "Can Use Proportional
  Data" list.
- `hill_phylo()`: the formulas, \eqn{\bar{T}} versus a reference time (and
  that qPD/\eqn{\bar{T}} is the "effective number of lineages", iNEXT.3D's
  `meanPD`, entropart's `Normalize = TRUE`), the special values (Faith at
  0, the Rao identity at 2), that it depends on the root.
- `shannon_phylo()`: Allen's index and its relation to \eqn{{}^1PD}.
- `bwpd()`: McCoy & Matsen's motivation (robust to sequencing depth,
  unrooted), \eqn{\theta}, and scikit-bio's names for the variants (uPD,
  \eqn{\text{uPD}_{w\theta}}).
- `weighted_mpd()`: a "Rao's quadratic entropy" section: the identity, the
  aliases, and the conversions to picante's `raoD()` (half, on an
  ultrametric tree), ade4's `divc()` and FD's `RaoQ` (✱ from outputs).
- "Differences from scikit-bio" (`bwpd()`): `theta` for `weight`; always
  unrooted (scikit-bio's default follows the tree's root); `NA` for an
  empty sample (scikit-bio returns 0).
- "Same names in other packages" as in **Names**. NEWS.


## Open questions

1. **Ask the user:** names `hill_phylo` / `shannon_phylo` (rule 2, like
   `rpca_phylo`; makes the prefixes `'hil'` and `'shan'` ambiguous) or
   `phylo_hill` / `phylo_entropy` (guppy's, no prefix change)?
2. **Ask the user:** `hill_phylo()` returns qPD (branch-length units, so
   \eqn{q = 0} is Faith's PD; the recommendation and this plan's brief) or
   \eqn{{}^q\bar{D}}, the effective number of lineages, which is the
   **default of both GPL references** (iNEXT.3D `PDtype = "meanPD"`,
   entropart `Normalize = TRUE`)? The other is one division away and
   documented.
3. **Ask the user:** non-ultrametric trees: each sample's \eqn{\bar{T}}
   (Chao et al. 2010; recommended) or one reference time for all samples
   (iNEXT.3D's `PDreftime`, the root's age)?
4. **Ask the user:** `bwpd()`'s default \eqn{\theta}: 1 (guppy's `bwpd`
   column; recommended), 0.5 (among the values McCoy & Matsen found best,
   0.25 and 0.5), or 0 (scikit-bio's default `weight = False`, the unrooted
   PD)?
5. **Ask the user:** Rao's Q as aliases of `weighted_mpd()` only
   (recommended) or also an exported `rao_q()`?


## Later

- **Phylogenetic beta diversity of order q** (Chiu, Jost & Chao 2014):
  the multiplicative partition of qPD into alpha and beta components and
  the derived similarity and differentiation measures (Sørensen-,
  Jaccard-type, for each q). These are beta metrics: they would join
  `beta_div()` with `q` and `tree`, computed from each pair's pooled branch
  abundances in the UniFrac kernel (`src/unifrac.c` already forms both
  samples' branch weights). Demand is low (Chiu et al. 2014: 58 OpenAlex
  citations 2022–26, W2115237387; Europe PMC `("phylogenetic beta
  diversity" AND "Hill") AND (microbiome OR microbiota) AND PUB_YEAR:[2022
  TO 2026]`: 15), so only if asked.
- A reference time `reftime` (iNEXT.3D's `PDreftime`): cut the tree at
  time \eqn{T} before the tips, or extend the root by \eqn{T} minus its age.
- Rarefaction and extrapolation of qPD (Chao et al. 2015), as
  `hill_extrapolation(tree = )` ([hill_extrapolation.md](hill_extrapolation.md)).
- Rooted weighted PD (scikit-bio's \eqn{\text{RBWPD}_\theta},
  \eqn{\sum_{b \in B} L_b a_b^\theta}; at \eqn{\theta = 1} this is
  \eqn{\bar{T}}) as `bwpd(rooted = TRUE)`, if asked.
- Phylogenetic entropies of order q (entropart's `AllenH(q)`, Pavoine et
  al. 2009) and functional Hill numbers from `taxa_dm` (Chao et al. 2019;
  iNEXT.3D's FD), if asked.


## References

- Chao, A., Chiu, C.-H., & Jost, L. (2010). Phylogenetic diversity measures
  based on Hill numbers. *Philosophical Transactions of the Royal Society
  B*, 365(1558), 3599–3609. doi:10.1098/rstb.2010.0272
- Allen, B., Kon, M., & Bar-Yam, Y. (2009). A new phylogenetic diversity
  measure generalizing the Shannon index and its application to
  phyllostomid bats. *American Naturalist*, 174(2), 236–243.
  doi:10.1086/600101
- McCoy, C. O., & Matsen, F. A. (2013). Abundance-weighted phylogenetic
  diversity measures distinguish microbial community states and are robust
  to sampling depth. *PeerJ*, 1, e157. doi:10.7717/peerj.157
- Rao, C. R. (1982). Diversity and dissimilarity coefficients: a unified
  approach. *Theoretical Population Biology*, 21(1), 24–43.
  doi:10.1016/0040-5809(82)90004-1
- Botta-Dukát, Z. (2005). Rao's quadratic entropy as a measure of
  functional diversity based on multiple traits. *Journal of Vegetation
  Science*, 16(5), 533–540. doi:10.1111/j.1654-1103.2005.tb02393.x
- Faith, D. P. (1992). Conservation evaluation and phylogenetic diversity.
  *Biological Conservation*, 61(1), 1–10.
  doi:10.1016/0006-3207(92)91201-3
- Pardi, F., & Goldman, N. (2007). Resource-aware taxon selection for
  maximizing phylogenetic diversity. *Systematic Biology*, 56(3), 431–444.
  doi:10.1080/10635150701411279
- Chao, A., Chiu, C.-H., & Jost, L. (2014). Unifying species diversity,
  phylogenetic diversity, functional diversity, and related similarity and
  differentiation measures through Hill numbers. *Annual Review of Ecology,
  Evolution, and Systematics*, 45, 297–324.
  doi:10.1146/annurev-ecolsys-120213-091540
- Chiu, C.-H., Jost, L., & Chao, A. (2014). Phylogenetic beta diversity,
  similarity, and differentiation measures based on Hill numbers.
  *Ecological Monographs*, 84(1), 21–44. doi:10.1890/12-0960.1
- Chao, A., Chiu, C.-H., Hsieh, T. C., Davis, T., Nipperess, D. A., &
  Faith, D. P. (2015). Rarefaction and extrapolation of phylogenetic
  diversity. *Methods in Ecology and Evolution*, 6(4), 380–388.
  doi:10.1111/2041-210X.12247
- Alberdi, A., & Gilbert, M. T. P. (2019). A guide to the application of
  Hill numbers to DNA-based diversity analyses. *Molecular Ecology
  Resources*, 19(4), 804–817. doi:10.1111/1755-0998.13014
- Leinster, T., & Cobbold, C. A. (2012). Measuring diversity: the
  importance of species similarity. *Ecology*, 93(3), 477–489.
  doi:10.1890/10-2402.1
- Pavoine, S., Love, M. S., & Bonsall, M. B. (2009). Hierarchical
  partitioning of evolutionary and ecological patterns in the organization
  of phylogenetically-structured species assemblages: application to
  rockfish (genus: *Sebastes*) in the Southern California Bight. *Ecology
  Letters*, 12(9), 898–908. doi:10.1111/j.1461-0248.2009.01344.x
- Chao, A., Chiu, C.-H., Villéger, S., Sun, I.-F., Thorn, S., Lin, Y.-C.,
  Chiang, J.-M., & Sherwin, W. B. (2019). An attribute-diversity approach
  to functional diversity, functional beta diversity, and related
  (dis)similarity measures. *Ecological Monographs*, 89(2), e01343.
  doi:10.1002/ecm.1343


## Decisions made while implementing

Asked of the user up front (2026-11-30):

1. **Names: `hill_phylo()` and `shannon_phylo()`** (rule 2, as
   `rpca_phylo()`). The prefixes `'hil'` and `'shan'` now give the
   "matches multiple options" error; exact names and aliases are unaffected.
2. **`hill_phylo()` returns qPD** (branch-length units, `q = 0` exactly
   `faith()`); the docs give the division by \eqn{\bar{T}} for the
   effective number of lineages.
3. **Each sample's \eqn{\bar{T}}** (Chao et al. 2010) on non-ultrametric
   trees; `reftime` stays under **Later**.
4. **`bwpd()`'s default `theta = 0.5`** (the user's choice; the plan
   recommended 1). `alpha_div()`, `alpha_div_rarefied()` and
   `rarefaction_curve()` default to 0.5 too.
5. **Rao's Q: aliases of `weighted_mpd()` only** (`raoq`,
   `raosquadraticentropy`, `quadraticentropy`), with a "Rao's quadratic
   entropy" section on the `mpd()` page. No `rao_q()`.

Made while implementing:

- **Rooting:** `hill_phylo()` and `shannon_phylo()` call `warn_unrooted()`,
  as `faith()` does (item 81's rule: the warning for a root with three or
  more children not at the midpoint); `bwpd()` doesn't, being
  root-invariant (tested against `root_midpoint()` and the trichotomous
  tree).
- **Algorithm** (`src/alpha_div.c`, `pw_*`): per thread, buffers of
  length `n_edges` for \eqn{c_b}, \eqn{n_b} (present tips below), the
  number of touched children, the touched list and a queue. Faith's
  marking walk records the touched branches in first-visit order and
  counts each node's touched children; the values then go up in Kahn's
  order (a node is passed up once all its touched children have been), so
  each sample costs O(m), m the spanning branches, with no sort and no
  per-tip walk to the root (the plan's two options). Only touched entries
  are cleared after each sample.
- **The root path is found by tip counts, not by \eqn{c_b < N}:** a
  branch with \eqn{n_b} equal to the sample's richness has \eqn{a_b = 1}
  exactly and is left out of BWPD. This is exact for any input, including
  proportions, where \eqn{c_b} and \eqn{N}, summed in different orders,
  could differ in the last bit (and \eqn{\theta = 0} would then count a
  root-path branch in full). For integer counts it is scikit-bio's
  `counts_by_node < counts_sum`.
- **Summation order:** the sums run over the branches in first-visit
  order (which depends only on the sample's features), not in ascending
  edge index as the plan suggested: equally deterministic, and the same
  order as `faith()`'s, so `hill_phylo(q = 0)` is `identical()` to
  `faith()` (it returns \eqn{\sum L_b} directly, not \eqn{\bar{T}
  (\sum L_b / \bar{T})}). Dense, sparse (`dgCMatrix`, `simple_triplet_matrix`)
  and `margin = 2` inputs give `identical()` results.
- **Edge cases:** `hill_phylo()` is `NA` for \eqn{q > 0} when \eqn{\bar{T}}
  is not positive (or `NA`); at \eqn{q = 0} it is Faith's value even then
  (0 when every present tip is at the root). \eqn{q = \infty} takes the
  largest \eqn{a_b} over branches of positive length. `NA` branch lengths
  give `NA`, as in `faith()`.
- **`theta` is the last argument** of `alpha_div()` (after `taxa_dm`),
  `alpha_div_rarefied()` and `rarefaction_curve()` (after `cpus`), so
  positional calls are unchanged; `validate_theta()` in `R/validate.r`.
  `parameter_names.md` notes that `composition_power()`'s `theta`
  (Dirichlet-multinomial overdispersion) is a different meaning.
- **The `chaopd` alias was dropped:** it made `alpha_div(x, 'c')` (the
  `alpha_div()` example, and a test) ambiguous between `chao1` and
  `hill_phylo`. The display names "Phylogenetic ..." and the Rao aliases
  also make the one-letter prefixes `'p'` and `'r'` (and `'ra'`)
  ambiguous; nothing in the package relied on them (NEWS says so). The
  alias check (README's snippet, over every registry including
  `FEATURE_ASSOCS`) found no clash with another registry.
- **Rao's Q for one taxon:** `weighted_mpd()` is `NA` for a sample with
  fewer than two taxa (picante's `mpd()` convention), while \eqn{Q = 0}
  (picante's `raoD()` and ade4's `divc()` give 0). The aliases keep
  `weighted_mpd()`'s `NA`; the docs say so.
- **Reference versions:** scikit-bio 0.7.4 (Python 3.13 venv); entropart
  1.6-16, iNEXT.3D 1.0.12, hilldiv 1.5.1 (archived from CRAN; installed from
  the CRAN archive tarball), picante 1.8.4, ade4 1.7-24 and FD 1.0-12.6, on
  R 4.3.3. No GPL source was read; only Rd pages and outputs.
- **How the references treat the trees** (from their outputs):
  - **entropart:** `ChaoPD(Normalize = FALSE)` and `AllenH(q = 1,
    Normalize = FALSE)` equal ecodive's on every tree, including the
    non-ultrametric ones (so entropart uses each sample's \eqn{\bar{T}}),
    both with `Prune = FALSE` and every tip given (zeros for absent ones)
    and with only the present species given (entropart's default). The two
    agree even for the two samples of the ultrametric tree whose features
    lie on one side of the root (root paths of 0.73), so entropart keeps
    the full tree's root. `Normalize = TRUE` is qPD / \eqn{\bar{T}}.
  - **iNEXT.3D:** `PDreftime` defaults to the age of the root of the tree
    pruned to the pooled species (here the full tree's root: 70 for
    ex_tree, the height for the ultrametric tree, 1.667152 for the
    non-ultrametric one). Its qPD lengthens each sample's root path until
    the sample's deepest feature reaches `PDreftime`: on ex_tree and the
    ultrametric tree it equals `hill_phylo()` (≤ 1.1e-15); on the
    non-ultrametric tree, for the 5 samples holding its deepest tip, too,
    and for the other 2, q = 0 exceeds Faith's PD by exactly `PDreftime`
    minus the sample's deepest feature (0.054), q = 1, 2 differing by
    2–8%. `meanPD` is qPD / `PDreftime` (not / \eqn{\bar{T}}). It needs
    two or more species per assemblage (the one-taxon sample is left out
    of its fixture).
  - **hilldiv:** `hill_div(count, q, tree)` is qPD / T (the effective
    number of lineages) and needs the table's OTUs to be exactly the
    tree's (absent tips padded with zero rows). Its q = 1 differs from the
    limit by 2.9e-6 (relative), apparently an approximation; q = 0 and 2
    match to 8e-16.
  - **picante `raoD()`:** `Dkk` = Q/2 on the ultrametric tree. **ade4
    `divc(df, d)`** = \eqn{\sum p_i p_j d_{ij}^2 / 2}, so
    `divc(df, sqrt(d))` = Q/2; **FD's `RaoQ`** (`dbFD()` on the cophenetic
    distances, checked interactively, not stored) equals `divc(df, d)`.
  - **scikit-bio:** `weight = 0.0` is falsy, so it is the unweighted
    branch (as `theta = 0`); `weight = 1.0` skips the power. An empty
    sample gives 0 (ecodive: `NA`, documented).
- **Fixtures:** `data-raw/expected/phylo_hill.r` (inputs, then fold-in)
  and `phylo_hill.py`; inputs and scikit-bio's hex-float outputs are
  committed under `data-raw/expected/phylo_hill/`. Four trees: ex_tree
  (rooted, not ultrametric), a 14-tip `ape::rcoal()` tree (full
  precision: rounding broke ultrametricity), a 14-tip `ape::rtree()` tree
  with a 3-way polytomy (away from the root) and a zero-length tip branch,
  and that tree unrooted (`ape::unroot()`, a basal trichotomy); 8 samples on
  12 of the 14 tips, including one with a single taxon and one with ties.
- **Speed:** 500 samples (about 1,000 features each, sparse) on a random
  20,000-tip tree: `hill_phylo()` 0.11 s, `shannon_phylo()` 0.09 s,
  `bwpd()` 0.13 s on one thread (`faith()`: 0.06 s), and about half that
  on four.


## Outcome (from the implementing session's final report)

- **Commits:** `1385e1e1` (the implementation), merged with origin/main
  (splsda, limma_voom/limma, tree_plot, edger, metagenomeseq and CI fixes)
  in `67e13978` without conflicts, then this bookkeeping commit.
- **Exports:** `hill_phylo()`, `shannon_phylo()`, `bwpd()` (METRICS rows;
  91 metrics, 32 alpha); Rao's Q as `weighted_mpd()`'s aliases `raoq`,
  `raosquadraticentropy`, `quadraticentropy`; `theta` added to
  `alpha_div()`, `alpha_div_rarefied()`, `rarefaction_curve()`. Files:
  `R/alpha_div.r`, `src/alpha_div.c` (the `pw_*` walk),
  `tests/full/test-phylo_hill.r` (237 results),
  `data-raw/expected/phylo_hill.r` and `.py`, and a 5 KB `.rds`.
- **Tests:** 53,953 full / 676 CRAN before the merge (baseline 53,715 /
  670); 55,801 / 700 on the merged tree, all OK. 100% line coverage of the
  new R and C code (covr, the new test file). `R CMD check --no-manual
  --ignore-vignettes` (LANG=C.UTF-8): 1 NOTE (installed size,
  pre-existing). `alpha_div.c` is clean under gcc 13 `-O2 -Wall -Wextra
  -pedantic -D_FORTIFY_SOURCE=3`.
- **References** (largest relative differences): scikit-bio 0.7.4
  `phydiv(rooted=False)` vs `bwpd()`, 4 trees x 4 theta: 3.8e-16 (tests
  1e-14); `faith_pd()` vs `faith()`: equal. entropart `ChaoPD()` vs
  `hill_phylo()`, q = 0, 0.5, 1, 2, 3: 9.9e-16; `AllenH()` vs
  `shannon_phylo()`: 3.0e-16. iNEXT.3D PD on ex_tree and the ultrametric
  tree: 1.1e-15 (and its meanPD = qPD / PDreftime); on the non-ultrametric
  tree it differs for 2 of 7 samples, explained (see Decisions). hilldiv:
  8e-16 at q = 0, 2; 2.9e-6 at q = 1 (its approximation). picante `raoD()`
  Dkk and ade4 `divc(sqrt(d))` = Q/2, `divc(d)` = sum p p d^2 / 2 (tests
  1e-12). Identities: `hill_phylo(q = 0)` identical to `faith()`; q = 1 and
  q = 2 identities with `shannon_phylo()` and `weighted_mpd()`; star trees;
  plain-R versions on a 300-tip tree.
- **Open:** none. Later items (a `reftime`, phylogenetic beta diversity of
  order q, rooted BWPD) stay under **Later**.
