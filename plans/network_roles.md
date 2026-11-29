# Network roles, cohesion and robustness: Zi–Pi roles in `assoc_network()`, `assoc_cohesion()`, `assoc_network_robustness()`, `assoc_network_vulnerability()`

**Priority:** 77 (added 2026-11-28). **Tier:** formula (Zi–Pi, natural
connectivity, global efficiency) + clean room (cohesion's null model,
robustness by extinction; every implementation is GPL or unlicensed).
Builds on item 33 ([assoc_network.md](assoc_network.md)), which is done.
Read [README.md](README.md) first, then assoc_network.md (its
"Decisions made while implementing" fix the conventions this plan reuses:
cluster 0, the LCC, NetCoMi 1.2.0 fixtures).

References checked 2026-11-28:

| Reference | Licence (how verified) | Use |
|:----------|:-----------------------|:----|
| Guimerà & Amaral (2005); Olesen et al. (2007); Deng et al. (2012, MENA, open access, PMC3428680) | papers | **the formulas** (Zi, Pi, the four roles and their cutoffs) |
| MENAP (web pipeline, ieg4.rccc.ou.edu/MENA) | no code distributed | docs and papers only |
| iNAP (web pipeline; Feng et al. 2022, iMeta) | no code distributed; the paper's full text was not reachable (Wiley 403) | docs only |
| ggClusterNet 2.00 (github.com/taowenmicro/ggClusterNet, pushed 2026-09-29) | **none**: `DESCRIPTION` keeps RStudio's template line `License: What license is it under?`, there is no LICENSE file, and GitHub detects none (API) | **output-only, and only if the user agrees** (as for Burns et al.'s script in neutral_model.md). Its Rd pages (`ZiPiPlot`, `module.roles`, `rand.remov.once`) were read; no R source |
| Herren & McMahon's cohesion script (github.com/cherren8/Cohesion, `CohesionScript_v1.1`, last push 2018-05-09) | **GPL-2.0** (GitHub licence API; LICENSE file in the repo listing) | **output-only**; only `README.md` was read |
| Yuan et al. (2021) code (github.com/Mengting-Maggie-Yuan/warming-network-complexity-stability, Zenodo 10.5281/zenodo.4383469) | **none** (GitHub API: no licence; no LICENSE file) | output-only if the user agrees; only `README.md` was read |
| NetCoMi 1.3.0 (`stefpeschel/NetCoMi`) | GPL-3 + file LICENSE (`DESCRIPTION`) | output-only: its `netAnalyze()` reports natural connectivity (normalised by default, through pulsar). The fixture set-up of item 33 already runs it |
| pulsar 0.3.14 `natural.connectivity()` | GPL (≥ 3) (crandb `DESCRIPTION`) | output-only; its Rd was read (it does not state the normalisation) |
| igraph | GPL (≥ 2) (checked for item 33) | output-only: `global_efficiency()`, `cohesion()` (a different measure: vertex connectivity) |
| bctpy (`aestrivex/bctpy`) and brainconn (`fiuneuro/brainconn`, the Brain Connectivity Toolbox in Python) | **GPL-3.0** both (GitHub licence API); BCT itself (MATLAB) is GPL | output-only: `participation_coef()` and `module_degree_zscore()` make good second fixtures for Pi and Zi |
| NetworkX 3.x | **BSD-3** (`LICENSE.txt`, "Copyright (c) 2004-2026, NetworkX Developers") | may be read: `estrada_index()` (`algorithms/centrality/subgraph_alg.py`; natural connectivity is ln(EE / N)) and `global_efficiency()`. Both are one-line formulas, so nothing needs porting. NetworkX has **no** participation coefficient (GitHub code search: 0 hits) |


## What it is

Microbial co-occurrence papers report three things on top of the network
that `assoc_network()` already builds:

1. **Node roles (Zi–Pi).** Guimerà & Amaral (2005) placed each node by its
   **within-module connectivity** Zi (how well it is linked inside its own
   module, as a z-score) and its **participation coefficient** Pi (how
   evenly its links spread over modules). Olesen et al. (2007) reduced
   their seven roles to four, with the cutoffs Zi = 2.5 and Pi = 0.62, and
   Deng et al.'s MENA pipeline (2012) made that the standard in microbial
   ecology:

   | | Pi ≤ 0.62 | Pi > 0.62 |
   |:--|:--|:--|
   | **Zi ≤ 2.5** | peripherals (specialists) | connectors |
   | **Zi > 2.5** | module hubs | network hubs |

   Module hubs, connectors and network hubs are called the network's
   "keystone taxa". The figure is the **Zi–Pi scatter plot** with these
   four quadrants.

2. **Cohesion** (Herren & McMahon 2017): two numbers **per sample**,
   positive and negative cohesion, which sum each taxon's relative
   abundance times its **connectedness** (its mean positive, or mean
   negative, null-corrected correlation with the other taxa). It is used as
   a predictor of community turnover and stability.

3. **Robustness and vulnerability** (Yuan et al. 2021, after
   Montesinos-Navarro et al. 2017; computed by MENAP, iNAP and
   ggClusterNet): remove nodes at random (or the most connected ones) and
   measure what is left. That is the fraction of nodes that survive an
   extinction rule, the largest component's share, or the natural
   connectivity. **Vulnerability** is the largest drop in global
   efficiency that removing one node causes.

**Demand** (retrieved 2026-11-28).

- OpenAlex citations 2022–26:
  - Guimerà & Amaral (2005), W2017987256: **1,402** (257, 232, 266, 277,
    370 a year).
  - Olesen et al. (2007), W2070304262: 1,465.
  - Deng et al. (2012, MENA), W2148663653: 2,289.
  - Yuan et al. (2021), W3130094023: **2,315**, rising (218 → 658 in
    2025).
  - Herren & McMahon (2017), W2951235179: **627**, rising (51 → 197 in
    2025).
  - ggClusterNet (Wen et al. 2022), W4282552290: 512.
  - iNAP (Feng et al. 2022), W4220704002: 452.
  - Xun et al. (2021, AVD), W3126773706: 819.
  - Query form:
    `https://api.openalex.org/works?filter=cites:<W>,publication_year:2022-2026&group_by=publication_year`.
- Europe PMC microbiome full-text mentions 2022–26 (`hitCount`; every
  query ends `AND (microbiome OR microbiota) AND PUB_YEAR:[2022 TO 2026]`):

  | Query (before that suffix) | Hits |
  |:---------------------------|-----:|
  | `("Zi-Pi" OR "within-module connectivity" OR "among-module connectivity")` | **606** |
  | the same `OR "participation coefficient"` | 629 |
  | `("module hubs" OR "network hubs") AND (connectors OR peripherals)` | 604 |
  | `"keystone taxa"` | 1,878 (wider than Zi–Pi) |
  | `("network robustness" OR "network vulnerability")` | **440** |
  | `(robustness AND vulnerability AND "co-occurrence network")` | 223 |
  | `"natural connectivity"` | 239 |
  | `("positive cohesion" OR "negative cohesion")` | **156** |
  | `("average variation degree")` | 87 |
  | `(MENAP OR "MENA pipeline" OR "molecular ecological network")` | 368 |
  | `ggClusterNet` | 226 |
  | `NetCoMi` | 327 |
  | `iNAP` | 116 |
  | `("co-occurrence network")` (the context) | 6,215 |

  Baseline: `"Bray-Curtis"` 28,978.

**Why ecodive helps.** These measures come from web pipelines (MENAP,
iNAP) that can't be scripted or reproduced, and from R code with no
licence (ggClusterNet, Yuan et al.'s scripts) or GPL code (the cohesion
script). The cohesion script's README says 500 taxa take "30-60 minutes";
its null model is p × 200 independent correlation runs, which threaded C
does in seconds. Robustness is 100 random removals per fraction. Both
null model and removals need seeded, thread-independent draws, which none
of the references offer (the cohesion README tells users to "manually set
a seed ... before each randomization").


## Names

Everything stays in the `assoc_*` family (rule 2), next to
`assoc_pairs()`, `assoc_network()`, `assoc_network_compare()` and
`assoc_network_diff()`:

- **Zi–Pi roles: new columns of `assoc_network()`'s `nodes` table**, not
  a new function. They need only the edges and the clusters that
  `assoc_network()` already has, they cost O(E), and NetCoMi users expect
  node properties in that table. MENAP, iNAP and ggClusterNet all report
  them per node next to degree and betweenness. The one new argument is
  `role_cutoffs` (below). **Ask the user** (alternative: a separate
  `network_roles(net)` that adds the columns).
- **Natural connectivity: a new entry of `global`**
  (`natural_connectivity`). NetCoMi reports it there, and
  assoc_network.md's decision 8 listed it as "not yet".
- **`assoc_cohesion()`**, not `cohesion()`:
  - `igraph::cohesion()` (vertex connectivity) means something else, and
    igraph is attached in most network sessions; rule 4 applies.
  - Cohesion is a sample summary computed from feature associations, so
    the `assoc_` prefix says what it is built from.
  - The docs' "Same names in other packages" names `igraph::cohesion()`
    and the cohesion script.
  - **Ask the user** (alternative: `community_cohesion()`).
- **`assoc_network_robustness()`** and **`assoc_network_vulnerability()`**:
  companions of a network (rule 2). They are two functions because the
  references treat them as two measures with different inputs: robustness
  needs abundances and removal draws; vulnerability needs neither.
- No wrapper: they return tables or lists (README). None of these names
  is in a registry; no alias is added (check `assoc*` and `net*` again
  when implementing, with README's snippet plus `FEATURE_ASSOCS`).


## Design

### Phases

1. **Zi–Pi roles and natural connectivity** in `assoc_network()`, and
   `plot(net, type = 'roles')`. Low effort.
2. **`assoc_network_vulnerability()`** and **`assoc_network_robustness()`**.
   Medium effort.
3. **`assoc_cohesion()`**. Medium effort, mostly the null model's C
   kernel and settling the script's details from its outputs.

Each phase is a separate commit and can be its own TODO item if the user
prefers.

### Phase 1: Zi–Pi in `assoc_network()`

```r
assoc_network(x, threshold = NULL, alpha = NULL, p_adjust = 'BH',
              sign = 'signed', clusters = 'greedy', hubs = 'eigenvector',
              hub_quantile = 0.95, weighted_degree = FALSE,
              role_cutoffs = c(2.5, 0.62), cpus = n_cpus())
```

**Modules.** The network's `cluster` column. Cluster 0 holds every
feature that is alone in its cluster (assoc_network.md decision 7). For
Zi–Pi, each cluster-0 feature is a **module of its own**, never one
pooled module.

**Links.** Every edge of `edges` counts once, whatever its sign: MENAP
and the Zi–Pi literature use the unsigned topology. With
`weighted_degree = TRUE` (the existing argument), a link counts by its
weight s, as ggClusterNet's `role_weights = "strength"`. The default is
counts, its recommended `"degree"`.

**Formulas** (Guimerà & Amaral 2005). For node i in module m_i:

- κ_i = the links from i to other nodes of m_i;
- k_i = all of i's links;
- κ_is = i's links to nodes of module s;
- κ̄_m and σ_m = the mean and SD of κ over the nodes of module m.

Then:

- **Zi** = (κ_i − κ̄_{m_i}) / σ_{m_i}
- **Pi** = 1 − Σ_s (κ_is / k_i)²

Conventions to settle from outputs (**Ask the user** where the
references disagree):

- **σ divisor:** n − 1 (R's `sd()`, as ggClusterNet's outputs are
  expected to show, and MATLAB's `std`, which BCT uses) or n. The choice
  decides which nodes can be hubs at all. The largest Zi in a module of m
  nodes is (m − 1)/√m with n − 1 and √(m − 1) with n, so Zi > 2.5 needs
  m ≥ 9 or m ≥ 8. The docs say so. Default n − 1 unless the fixtures say
  otherwise.
- **σ = 0** (a one-node module, or every node with the same κ): Zi = 0.
  NaN is the other option; check ggClusterNet and bctpy.
- **k_i = 0** (a feature without edges): Pi = 0 (BCT's documented
  convention) and role `NA`. Such a node has no role, and the plot leaves
  it out.
- **Cutoffs:** strict `>` for the hub and connector sides (Olesen's "z >
  2.5", "P > 0.62"). Check MENAP's and ggClusterNet's outputs at exact
  ties.

**Roles** (Olesen et al. 2007): a factor with levels `peripheral`,
`connector`, `module_hub`, `network_hub`, from `role_cutoffs = c(z, p)`.
Guimerà & Amaral's seven roles (ultra-peripheral, ..., kinless hubs) go
under "Later".

**Clusters `'none'`.** Every node is then its own module. Zi and Pi would
be meaningless (Pi = 1 − 1/k), so the three columns are `NA` and
`print()` says so.

**New `nodes` columns** (after `cluster`): `within_module` (Zi),
`participation` (Pi) and `role`. **New attribute:** `role_cutoffs`. It
qualifies the `role` column (README rule 1, as `hubs` and `hub_quantile`
qualify `hub`).

**Natural connectivity** (Wu et al. 2010): λ̄ = ln((1/N) Σ_i e^{λ_i}), the
λ_i being the eigenvalues of the network's adjacency matrix. Normalised,
it is λ̄ / (N − ln N), the complete graph's value being about N − ln N.
Settle the following from NetCoMi 1.2.0's outputs (pulsar underneath),
with `normNatConnect` TRUE and FALSE:

- the normalisation;
- binary or weighted (s) adjacency;
- whole network or LCC.

Report the normalised value as `global['natural_connectivity']` and
document the unnormalised formula.

- Compute it in C with `sym_eigen()` (`src/lanczos.c`: JAMA tred2/tql2,
  public domain, deterministic). Add an eigenvalues-only variant, so no
  eigenvectors are formed.
- Sum e^{λ − λ_max} and add λ_max back, to avoid overflow for dense
  networks.
- Dense N × N: O(N³). About 2 s at N = 1,000; document the cost.

### Phase 2: `assoc_network_vulnerability()`

```r
assoc_network_vulnerability(net, lengths = 'hops', cpus = n_cpus())
```

- **Global efficiency** (Latora & Marchiori 2001): E = 1/(N(N − 1))
  Σ_{i≠j} 1/d_ij, with disconnected pairs contributing 0.
- **Node vulnerability** (Gol'dshtein et al. 2004; Yuan et al. 2021):
  V_i = (E − E_{−i}) / E, where E_{−i} is the efficiency of the network
  without node i and its edges, over its own N − 1 nodes.
- **Network vulnerability** = max_i V_i.
- `lengths`: `'hops'` (every edge length 1, the usual choice) or
  `'distance'` (the edges' d, as `assoc_network()`'s shortest paths use).
  One open-access paper used weighted paths; **Ask the user** about the
  default.
- Nodes without edges contribute nothing.
- Settle these from igraph's `global_efficiency()` and Yuan et al.'s
  outputs (if the user agrees to run them): whether isolated nodes count
  in N, and whether E_{−i} uses N or N − 1.

**C:** one task per removed node i, each running BFS (or Dijkstra) from
every remaining source, serially; per-task sums in fixed source order;
tasks threaded through `run_parallel()`. O(N² (N + E)) in total: about 6e9
steps for 1,000 nodes and 5,000 edges. Document it. Reuse the CSR
adjacency of `src/assoc_network.c`.

**Result:** a data frame of class `c('ecodive_network_vulnerability',
'data.frame')`, one row per feature (`feature`, `vulnerability`), with
attributes `method = 'assoc_network_vulnerability'`, `efficiency` (E),
`vulnerability` (the network's: the maximum) and `lengths`. Print with
`print_table_result`; the header shows E and the maximum, naming the most
vulnerable feature.

### Phase 2: `assoc_network_robustness()`

```r
assoc_network_robustness(net, counts = NULL, removal = 'random',
                         fractions = seq(0.05, 1, by = 0.05),
                         n_draws = 100L, weighted = TRUE, margin = 1L,
                         seed = 0L, cpus = n_cpus())
```

- `counts`: the table the network was estimated from. It gives each
  feature's **mean relative abundance** b_j over samples, matched by
  feature name. It is required when `weighted = TRUE`. The network result
  has no abundances, and `plot()` and computations never go back to the
  data (README).
- `removal`: `'random'` (Yuan's random removal), `'degree'` or
  `'betweenness'` (targeted: highest first, from `nodes`; ties in input
  order), or `'keystone'` (targeted at module hubs, network hubs and
  connectors from phase 1, in decreasing Zi; Yuan's "targeted removal of
  module hubs"). **Ask the user:** recompute degrees after each removal
  (adaptive attack) or not (static, cheaper)? Default static.
- `fractions`: the shares of nodes removed (`round(f N)`; check floor or
  round against the references). Yuan's headline robustness is at
  `fractions = 0.5`.
- `n_draws`: random removals per fraction (Yuan: 100). Ignored for
  targeted removal, which is deterministic.
- **Nested removals (decision):** each draw takes one random order of
  the nodes, and every fraction removes a prefix of it, so a draw's
  curve is monotone and one pass serves all fractions. Yuan et al.'s
  scripts draw each fraction independently (ggClusterNet's
  `rand.remov.once`). The expected values are the same; only the
  dependence between fractions differs. Say so in the docs.
- `weighted`: abundance-weighted interaction strength (Yuan's
  `abundance.weighted = T`) or unweighted (b_j = 1).

**Measures after each removal** (all three are reported):

1. **Surviving fraction** (Yuan et al. 2021; Montesinos-Navarro et al.
   2017). For each remaining node i:

   wMIS_i = Σ_{j≠i, j remaining} b_j s_ij / Σ_{j≠i, j remaining} b_j,

   with s_ij = r_ij (the association) on edges and 0 elsewhere. Nodes with
   wMIS_i ≤ 0 go extinct, once, without cascading ("not consider the
   sequential effects of extinction", ggClusterNet's Rd title). The
   result is (remaining − extinct) / N.
   - Settle from outputs (Yuan's and ggClusterNet's, if the user agrees;
     otherwise from the papers' text alone):
     - ≤ 0 or < 0;
     - whether N counts only nodes with edges (Yuan's networks hold only
       networked OTUs; one open-access paper says "excluded isolated
       nodes");
     - whether the denominator runs over all remaining nodes or only
       over i's neighbours.
2. **Largest-component fraction**: the LCC of the remaining graph over N
   (the usual attack curve).
3. **Natural connectivity** of the remaining graph, as in phase 1 (iNAP's
   and ggClusterNet's attack curves). It is the expensive one, so it is
   computed only when `fractions` has at most 50 values; otherwise `NA`
   with a message.

**Summaries:** for each fraction, the mean and SD over draws of each
measure; and the **robustness index** = the area under the
surviving-fraction curve over [0, 1] (trapezoids, from (0, 1)), as one
open-access paper defines it.

**C and determinism:**

- One task per draw, threaded. Draw b gets PCG stream `pair_seed(seed, b)`
  (`C_pair_seed()`), and its node order comes from a Fisher–Yates shuffle
  on that stream.
- Inside a task, removals are applied incrementally:
  - wMIS numerators and denominators are updated per removed node in
    O(degree);
  - the LCC is found by union–find, in reverse order (adding nodes back),
    so all fractions cost O(E α(N)) per draw;
  - natural connectivity uses `sym_eigen()` on the remaining adjacency.
- Results are summed over draws in draw order after the threads finish,
  so they are identical for any `cpus`.

**Result:** a data frame of class `c('ecodive_network_robustness',
'data.frame')`, one row per fraction: `fraction`, `n_removed`,
`surviving`, `surviving_sd`, `lcc_fraction`, `lcc_fraction_sd`,
`natural_connectivity`, `natural_connectivity_sd`.

Attributes:

- `method = 'assoc_network_robustness'`;
- `removal`, `weighted`, `n_draws` (results-qualifying settings, rule 1);
- `robustness` (the area index), and `robustness_half` (the surviving
  fraction at `fractions = 0.5` when present, Yuan's number);
- `draws`: an n_fractions × n_draws matrix of surviving fractions, for
  the box plots in Yuan's Fig. 3;
- `display` (the title).

### Phase 3: `assoc_cohesion()`

```r
assoc_cohesion(counts, x = NULL, null_model = 'taxa_shuffle',
               n_draws = 200L, persistence = 0.05, min_abundance = 0,
               margin = 1L, seed = 0L, cpus = n_cpus())
```

Herren & McMahon (2017), as their paper and README describe it:

1. **Relative abundances:** each sample divided by its total (all
   features). The README advises against rarefying first; say so.
2. **Filter:** keep features present in at least `persistence` of samples
   (the paper's 5%; its README's example uses 10%, the script's
   `pers.cutoff`) and with mean relative abundance at least
   `min_abundance`. Dropped features are named in an attribute. **Ask
   the user** about the default (0.05 or 0.10).
3. **Observed correlations:** Pearson, over samples, between the kept
   features' relative abundances.
4. **Null model** (`null_model`), for each focal feature i, `n_draws`
   times (the paper: 200):
   - `'taxa_shuffle'` (the paper's default): every other feature's
     abundances are permuted across samples independently, and the
     focal's are kept;
   - `'row_shuffle'`: the abundances within each sample are permuted
     across features (row sums kept).

   Then compute the Pearson correlation of feature i with each other
   feature. The **expected** correlation e_ij is the **median** over the
   draws (the paper: the median, because the distributions are skewed).
   The corrected correlation is c_ij = r_ij − e_ij. The matrix is
   asymmetric: e_ij comes from focal i.
5. **Connectedness:** for feature i, positive connectedness = the mean of
   the positive c_ij over j ≠ i; negative = the mean of the negative ones.
6. **Cohesion** of sample k: positive = Σ_i a_ki · conn⁺_i and negative =
   Σ_i a_ki · conn⁻_i, with a_ki the relative abundances of step 1
   restricted to the kept features. The paper bounds them in [0, 1] and
   [−1, 0].

`x` instead of the null model: an association result (`sparcc()`,
`rho_p()`, any `FEATURE_ASSOCS` similarity, or a correlation matrix) over
the same features. Its values are used as c_ij directly, as the script's
custom correlation matrix ("This will bypass the null model"). Features
are matched by name, and those missing from `x` are dropped with a
warning.

**Black-box protocol** (run CohesionScript v1.1 as output-only on two
tables; record the answers here before writing the C):

- whether the abundances of step 1 are taken before or after filtering;
- whether connectedness averages over the positive values only, or over
  all j with zeros for the negative ones;
- what the row shuffle permutes (kept features only, or all);
- how features absent from all samples or with zero variance are handled;
- the median's tie rule (R's `median()`: the mean of the two middle
  values for an even `n_draws`);
- whether the observed correlation of a pair with too few co-occurrences
  is zeroed (the script's README mentions zero handling; check
  `BeginningsOfFAQ.md`, which is documentation).

**C (`src/assoc_cohesion.c`):**

- One task per focal feature with PCG stream `pair_seed(seed, i)`;
  `run_parallel()` over features.
- Per draw:
  - `'taxa_shuffle'` draws one permutation per other feature
    (Fisher–Yates) and computes its correlation with the focal from
    centred, scaled columns (precomputed once). That is O(p n) per draw.
    Because cor(x_i, π(x_j)) = cor(π⁻¹(x_i), x_j), the task may permute
    the focal column once per (draw, j) instead. Pick whichever reads
    memory better; the distribution is the same, the draws differ.
  - `'row_shuffle'` permutes each sample's kept abundances and then
    computes the correlations.
- Each task keeps an n_draws × (p − 1) buffer and takes medians with a
  selection algorithm, in fixed order.
- Total O(p² n · n_draws): 500 features × 100 samples × 200 draws is
  5e9 steps, a few seconds on 4 threads (the README's 30–60 minutes).

**Result:** a data frame of class `c('ecodive_cohesion', 'data.frame')`,
one row per sample (`sample`, `positive`, `negative`), with attributes:

- `method = 'assoc_cohesion'`;
- `connectedness`: a data frame of `feature`, `positive`, `negative`;
- `null_model` and `n_draws` (or `"custom"` when `x` was given);
- `dropped` (the filtered features).

Print with `print_table_result` and a header line giving the feature
counts kept and dropped. `as.data.frame()` gives the table.

### Sparse input

`counts` may be any table `validate_counts()` reads. Cohesion's
correlations need dense centred columns of the kept features (p × n
doubles), so it densifies only those. The persistence filter usually
leaves a few hundred features.


## Reference implementations

- **Zi–Pi:**
  - hand-computed values on hand-built graphs (exact);
  - bctpy `participation_coef(W, ci)` and `module_degree_zscore(W, ci)`
    (GPL, output-only, Python fixture `data-raw/expected/network_roles.py`)
    on the same adjacency and clusters, at 1e-12;
  - ggClusterNet `module.roles()` outputs, only if the user agrees (no
    licence), to confirm the σ divisor and the roles' cutoffs.
- **Natural connectivity:** NetCoMi 1.2.0's `natConnect` (normalised and
  not) through the item 33 fixture script, at 1e-10, and `eigen()` in
  the test at 1e-10.
- **Global efficiency:** igraph `global_efficiency()` (unweighted and
  weighted) and NetworkX `global_efficiency()` (unweighted), at 1e-12.
- **Robustness:** Yuan et al.'s scripts or ggClusterNet's
  `rand.remov.once` (if the user agrees), in distribution (they use R's
  RNG). An internal hook takes explicit removal orders, so a base-R
  implementation of the extinction rule in the test can match exactly.
- **Cohesion:**
  - CohesionScript v1.1 outputs. The custom-matrix route is
    deterministic, so connectedness and cohesion match exactly (1e-12).
  - The null route matches in distribution only (R's RNG). A hook takes
    explicit permutations, and the test computes medians of permuted
    correlations in base R to match exactly.


## Plotting

Follows [README.md](README.md) § "Result attributes and plots".

- **`plot(net, type = 'roles')`**: the Zi–Pi plot.
  - Pi on x in [0, 1], Zi on y.
  - Dashed lines at `role_cutoffs`, read from the attribute; quadrant
    labels.
  - Points coloured by `role`; labels for every non-peripheral feature.
  - Title: the network's `display$title` with " (Zi-Pi roles)" appended
    at plot time. The subtitle gives the role counts.
  - `type = 'network'` stays the default.
- **`plot()` of a robustness result**:
  - the surviving fraction, LCC fraction and natural connectivity
    against the fraction removed (three panels, `which =` picks);
  - mean lines with ±1 SD bands;
  - the robustness index in the subtitle.
  - Title from `display$title`: "Robustness of Association Network of
    SparCC Correlation", set with `title_of("Robustness", <the network's
    title>)`.
- **`plot()` of a vulnerability result**: the features' vulnerabilities
  as a sorted dot chart (top 30 by default); title `title_of("Vulnerability", ...)`.
- **`plot()` of a cohesion result**: negative against positive cohesion,
  one point per sample. It takes an optional `groups` vector for colours,
  used only for drawing. Title "Cohesion" (the input is a count table).


## Tests

- **Zi–Pi:**
  - two 5-cliques joined by one edge (known Zi, Pi);
  - a star (one module);
  - a ring split into modules;
  - cluster-0 nodes as their own modules;
  - `clusters = 'none'` → `NA`;
  - nodes without edges → role `NA`, Pi 0;
  - a module of 9 nodes where one node passes Zi = 2.5.
- Roles exactly at the cutoffs (strictness).
- The bctpy fixture at 1e-12; the NetCoMi natural connectivity at 1e-10.
- **Vulnerability:**
  - a path (the middle node is most vulnerable);
  - a star (its centre gives V = 1 when the rest disconnects; check the
    references' value);
  - a complete graph (every V equal);
  - igraph and NetworkX efficiencies.
- **Robustness:**
  - with explicit removal orders, against a base-R loop;
  - targeted removal is deterministic;
  - `fractions = 1` leaves nothing;
  - a network of only positive edges with uniform b never loses a
    connected node to extinction;
  - `counts` with missing features → error; `weighted = FALSE` needs no
    `counts`.
- **Cohesion:**
  - the custom route against the script's outputs (exact);
  - the null route against base R with injected permutations;
  - the persistence filter's boundary (≥ vs >);
  - one feature left → error;
  - zero-variance features;
  - sparse and dense inputs agree.
- `identical()` results for `cpus` 1, 2 and 4 (robustness, vulnerability,
  cohesion).
- `display$title` for one call of each, and that `plot()` uses it.
- Smoke-test lines: `assoc_network()` already has one (add a check that
  `role` exists); one each for `assoc_cohesion()`,
  `assoc_network_robustness()` and `assoc_network_vulnerability()`.


## Docs

- `assoc_network()`: a **Roles** paragraph in Details (formulas, Olesen's
  four roles, the module-size limit on Zi, cluster-0 modules); natural
  connectivity in **Global properties**; delete natural connectivity from
  "Differences from NetCoMi"; under **Names in other tools**, MENAP's
  "Zi" and "Pi", ggClusterNet's `ZiPiPlot()`, and "keystone taxa".
- One Rd page each for `assoc_cohesion()` (the README's caveats:
  high-frequency time series, sites sharing few OTUs, rarefying),
  `assoc_network_robustness()` and `assoc_network_vulnerability()`, each
  with "Differences from ..." (nested removals; exact medians; no
  cascade).
- pkgdown: "Compositional Data" → *Associations and networks*. NEWS.
- parameter_names.md: `role_cutoffs`, `lengths`, `removal`, `fractions`,
  `persistence`, `min_abundance`; extend `null_model` and `n_draws` to
  `assoc_cohesion` and `weighted` to `assoc_network_robustness`.


## Open questions (each **Ask the user**)

1. Zi–Pi as columns of `assoc_network()` (recommended), or a separate
   `network_roles()`?
2. Name `assoc_cohesion()` (recommended), `community_cohesion()`, or
   plain `cohesion()` (masks `igraph::cohesion()`)?
3. Zi's σ divisor: n − 1 (R's `sd()`, BCT) or n? And Zi when σ = 0: 0
   or `NA`?
4. Run the unlicensed references (ggClusterNet, Yuan et al.'s scripts)
   as black boxes for fixtures?
5. Cohesion's default `persistence`: 0.05 (the paper) or 0.10 (the
   README's example)?
6. Vulnerability's path lengths: hops (recommended) or the edges' d?
7. Targeted removal: static (recommended) or adaptive degrees?
8. Robustness draws: nested (recommended) or independent per fraction,
   as Yuan's scripts?
9. Should the phases be separate TODO items?


## Later

- **Average variation degree** (AVD; Xun et al. 2021): the mean over taxa
  and samples of |x − x̄|/σ of each taxon's abundance within a group, a
  community-stability index. It is **not a network measure** (no
  associations, no graph), so it doesn't belong here; it could become a
  small function of its own. 87 mentions; ask before planning.
- Guimerà & Amaral's seven roles (`role_scheme = 'guimera'`).
- Vertex and edge connectivity, graphlet measures (NetCoMi), and the LCC's
  own global properties.
- Roles in `assoc_network_compare()`: role counts per group and a
  permutation test of the difference.
- Cascading extinctions in robustness, and robustness of
  `assoc_network_compare()`'s two networks with a test of the difference.
- Yuan et al.'s "constancy" and module preservation.


## References

- Guimerà, R., & Amaral, L. A. N. (2005). Functional cartography of
  complex metabolic networks. *Nature*, 433, 895–900.
  doi:10.1038/nature03288
- Olesen, J. M., Bascompte, J., Dupont, Y. L., & Jordano, P. (2007). The
  modularity of pollination networks. *PNAS*, 104, 19891–19896.
  doi:10.1073/pnas.0706375104
- Deng, Y., Jiang, Y.-H., Yang, Y., He, Z., Luo, F., & Zhou, J. (2012).
  Molecular ecological network analyses. *BMC Bioinformatics*, 13, 113.
  doi:10.1186/1471-2105-13-113
- Herren, C. M., & McMahon, K. D. (2017). Cohesion: a method for
  quantifying the connectivity of microbial communities. *ISME Journal*,
  11, 2426–2438. doi:10.1038/ismej.2017.91
- Yuan, M. M., Guo, X., Wu, L., Zhang, Y., Xiao, N., Ning, D., et al.
  (2021). Climate warming enhances microbial network complexity and
  stability. *Nature Climate Change*, 11, 343–348.
  doi:10.1038/s41558-021-00989-9
- Montesinos-Navarro, A., Hiraldo, F., Tella, J. L., & Blanco, G. (2017).
  Network structure embracing mutualism–antagonism continuums increases
  community robustness. *Nature Ecology & Evolution*, 1, 1661–1669.
  doi:10.1038/s41559-017-0320-6
- Wu, J., Barahona, M., Tan, Y.-J., & Deng, H.-Z. (2010). Natural
  connectivity of complex networks. *Chinese Physics Letters*, 27,
  078902. doi:10.1088/0256-307X/27/7/078902
- Latora, V., & Marchiori, M. (2001). Efficient behavior of small-world
  networks. *Physical Review Letters*, 87, 198701.
  doi:10.1103/PhysRevLett.87.198701
- Gol'dshtein, V., Koganov, G. A., & Surdutovich, G. I. (2004).
  Vulnerability and hierarchy of complex networks. arXiv:cond-mat/0409298.
- Xun, W., Liu, Y., Li, W., Ren, Y., Xiong, W., Xu, Z., et al. (2021).
  Specialized metabolic functions of keystone taxa sustain soil
  microbiome stability. *Microbiome*, 9, 35.
  doi:10.1186/s40168-020-00985-9
- Wen, T., Xie, P., Yang, S., Niu, G., Liu, X., Ding, Z., et al. (2022).
  ggClusterNet: an R package for microbiome network analysis and
  modularity-based multiple network layouts. *iMeta*, 1, e32.
  doi:10.1002/imt2.32
- Feng, K., Peng, X., Zhang, Z., Gu, S., He, Q., Shen, W., et al. (2022).
  iNAP: an integrated network analysis pipeline for microbiome studies.
  *iMeta*, 1, e13. doi:10.1002/imt2.13
- Peschel, S., Müller, C. L., von Mutius, E., Boulesteix, A.-L., & Depner,
  M. (2021). NetCoMi: network construction and comparison for microbiome
  data in R. *Briefings in Bioinformatics*, 22, bbaa290.
  doi:10.1093/bib/bbaa290


## Decisions made while implementing (item 77, 2026-11-29)

Asked of the user at the start (all answered "as recommended"):

1. **Zi–Pi as columns of `assoc_network()`'s `nodes`** (`within_module`,
   `participation`, `role`, after `cluster`) with the new argument
   `role_cutoffs`; **`assoc_cohesion()`** is the name; all three phases
   stay in **one TODO item**.
2. **Zi's σ has divisor n − 1** (R's `sd()`), and **Zi = 0 when σ = 0**
   (or within a relative 1e-12 of 0, so weighted links that tie but for
   rounding don't give noise).
3. **ggClusterNet and Yuan et al.'s script were run as black boxes**
   (output-only; see the exposure record in 9).
4. **Defaults:** `persistence = 0.05`, `lengths = 'hops'`, static targeted
   removal, nested random removals (one order per draw).

Made while implementing:

5. **Natural connectivity (NetCoMi 1.2.0's outputs):** the eigenvalues of
   the *weighted* adjacency matrix (weights s) **with 1 on its diagonal**
   (so NetCoMi's λ̄ is Wu et al.'s + 1), of the **whole network** (isolated
   features included), normalised by N − ln N (its default
   `normNatConnect = TRUE`). `global['natural_connectivity']` is that
   normalised value; matched at 1.1e-15 on 6 networks (three signs, both
   degree kinds). It is computed per connected component with a new
   eigenvalues-only `lz_sym_eigenvalues()` in `src/lanczos.c` (the same
   tred2/tql2 code with the vector work skipped behind a flag, so its
   eigenvalues are bit-identical to `lz_sym_eigen()`'s), largest
   eigenvalue factored out of the exponential sum.
6. **Zi–Pi references:** bctpy 0.6.1's `participation_coef()` matches Pi
   exactly; its `module_degree_zscore()` uses numpy's `std` (divisor n),
   so the test rescales it by √((m−1)/m) (max difference 4.4e-16 on 6
   networks, binary and weighted). Zi > 2.5 then needs a module of at
   least 9 nodes (documented). **ggClusterNet 2.00's `module.roles()`
   differs** (its outputs show): it z-scores each node's *total* degree
   within its module, not its within-module degree, and uses Guimerà &
   Amaral's seven roles with `≥` at the cutoffs. ecodive follows the paper
   and MENA (strict `>`, Deng et al. 2012's table), and says so under
   "Names in other tools". A cluster-0 feature with edges is a module of
   its own (Zi 0, Pi from its neighbours' modules); without edges, Pi 0
   and role `NA`; `clusters = 'none'` gives `NA` columns.
7. **Vulnerability (igraph 2.3.4, ggClusterNet's
   `info.centrality.vertex()`, NetworkX 3.7):** E over the **features with
   edges only** (igraph's `global_efficiency()` counts every vertex in N;
   ggClusterNet's networks hold only linked nodes), E₋ᵢ over **N − 1**
   nodes (ggClusterNet's outputs), so a removal can give V < 0; V = 1 for
   a star's centre; isolated features get `NA`. `lengths = 'distance'`
   skips d = 0 edges, as `assoc_network()`'s paths. C: one task per
   removed node; only the removed node's component is searched again (the
   other sources' sums are reused, summed in fixed source order). Matched
   at 1.6e-15. 1,000 nodes / 5,000 edges: 9.7 s on 4 threads.
8. **Robustness (Yuan et al.'s and ggClusterNet's `rand.remov.once()`,
   identical outputs):** removes `round(N f)` nodes (R's `round()`); a
   remaining node goes extinct when Σⱼ bⱼ rᵢⱼ ≤ 0 over its remaining
   neighbours (`≤`, shown with an exact-0 case; the denominator of their
   mean doesn't affect the sign; the diagonal is 0); surviving = (remaining
   − extinct) / N. **N counts only the features with edges** (given the
   whole matrix, the scripts count isolated features as extinct from the
   start; documented). Their random removal sets were reproduced by
   `set.seed(s); sample(1:N, round(N f))` (checked on 1,600 calls), and the
   internal hook `orders` of `network_robustness_core()` matched all 216
   stored runs exactly (difference 0). **Natural connectivity of the
   remaining graph is Wu's, binary, unnormalised** (ggClusterNet's `nc()`
   outputs; matched at 2.7e-15), unlike the global property in 5, so that
   attack curves match ggClusterNet's; documented. `'keystone'` removal:
   the non-peripheral features by decreasing Zi, then the rest by
   decreasing degree (ties in network order). Targeted removal has one
   draw and `NA` SDs. The robustness index always adds the points for no
   and all nodes removed. **The plan's "natural connectivity only for ≤ 50
   fractions, else NA" became an argument, `natural_connectivity = TRUE`**:
   with the defaults a 1,000-node network takes 54 s on 4 threads (2,000
   dense eigendecompositions), and silently missing values were worse
   than an explicit switch. Surviving fractions are **not monotone** along
   a draw (removing a node's negative partner can save it); the LCC is.
   Draw b's order: Fisher–Yates on `rng_seed(seed, b + 1)`.
9. **Cohesion (CohesionScript v1.1 outputs):** run whole, with its four
   parameter assignments (top-level expressions 4–7) replaced and
   `read.csv()` intercepted to return our tables (the script reads a plain
   samples × taxa table and a plain p × p matrix). Settled:
   - relative abundances use **all features' totals** (before filtering);
     **samples with total 0 are dropped** (ecodive: `NA` cohesion, left out
     of the correlations);
   - **persistence: kept when present in more than ⌈pers · n⌉ samples**
     (strict; checked at integer and non-integer products);
   - connectedness: **the mean of the positive (negative) values only**,
     over the column of the focal feature, 0 when there are none; a
     zero-variance feature's correlations are `NA` there, i.e. contribute
     nothing (ecodive sets them to 0, which the means skip);
   - **the medians' matrix has the focal feature in its column**, and its
     diagonal is 1 (then 0 after correction);
   - **taxa shuffle:** each other feature permuted independently across
     samples, the focal kept (matched in distribution: script vs ecodive
     mean |Δe| 0.018 / 0.015 against script vs script 0.019 / 0.014);
   - **row shuffle: in each sample, the other features' non-zero values
     are permuted among the non-zero places; zeros and the focal stay.**
     The plan's "permute each sample's abundances across features" (and
     four other variants) were 3–7 times further from the script than its
     own runs are from each other; this one matched (0.013 / 0.010 against
     0.013 / 0.010);
   - with `x` (the script's custom matrix): the kept features' entries,
     matched by name, diagonal 0; exact (difference 0) on two tables.
   - `min_abundance` (mean relative abundance) is an addition (the script
     has no abundance filter; its README suggests one).
   C: one task per focal feature, draw d of focal i on stream
   `i · n_draws + d + 1`; medians by sorting each feature's draws; an
   internal `trace` returns one focal's permutations, and the test rebuilds
   its medians in base R exactly (1e-12). 500 features × 100 samples × 200
   draws: 9.2 s (taxa) and 15.5 s (row) on 4 threads.
10. **Exposure record:** read the Rd pages of ggClusterNet's
    `module.roles`, `rand.remov.once` and `ZiPiPlot`, the READMEs of Yuan
    et al.'s repository and of the cohesion repository, and its
    `BeginningsOfFAQ.md`. Listed (not printed) the names and formal
    arguments of the functions the ggClusterNet and Yuan et al. files
    define, and the cohesion script's top-level structure (each
    expression's kind, assigned name, outermost function, and the four
    parameter constants). Called for outputs: ggClusterNet's
    `module.roles()`, `assign_module_roles()`, `zscore()` (an error),
    `ZiPiPlot()` (an error), `natural.con.micro()` (errors),
    `info.centrality.vertex()`, `network.efficiency()`, `nc()`,
    `rand.remov.once()`; Yuan et al.'s `rand.remov.once()`; NetCoMi's
    `netConstruct()`/`netAnalyze()`; bctpy's two functions. No source line
    of any of them was printed or read; errors were reported by class only.
11. **Shared code:** `nw_graph_t` and `nw_build()` moved from
    `src/assoc_network.c` to `ecodive.h` (unchanged), for the new
    `src/network_robustness.c`; `src/assoc_cohesion.c` also holds
    `C_feature_rel_stats()` / `C_feature_rel_dense()` (relative abundances
    of any table type via `da_table_init()`), which robustness uses for
    `counts`. No null-model code is shared with item 82.
12. **Fixtures:** `data-raw/expected/network_roles.r` (+ `.py`, whose
    hex-float outputs are under `data-raw/expected/network_roles/`) →
    `tests/full/expected/network_roles.rds` (46 KB).


## Outcome (from the implementing session's final report)

**Item 77, done 2026-11-29.** Commit `ccdd72e` (all three phases, one
commit, with the fixtures), then this tick.

- Tests: CRAN suite 648 (635 before), full suite 47,703 (46,517 before),
  all passing on an `-O2` install; `R CMD check --no-manual
  --ignore-vignettes` gives one NOTE (installed size). The new test file has
  1,186 tests; new R code is 99–100 % covered, new C code 97–100 %.
- References (largest differences): Zi and Pi vs bctpy 4.4e-16; natural
  connectivity vs NetCoMi 1.1e-15; efficiency and vulnerability vs igraph,
  NetworkX and ggClusterNet 2.3e-15 / 1.6e-15; surviving fraction vs Yuan
  et al.'s and ggClusterNet's `rand.remov.once()` on the same removals 0
  (216 runs); natural connectivity after removals vs ggClusterNet's `nc()`
  2.7e-15; cohesion's custom route vs the script 0; its two null models
  within the script's own run-to-run differences.
- Identical results for `cpus` 1, 2 and 4 (vulnerability, robustness,
  cohesion).
- Timings (4 threads): cohesion, 500 features × 100 samples × 200 draws,
  9 s (row shuffle 15 s); vulnerability, 1,000 nodes / 5,000 edges, 10 s;
  robustness with natural connectivity on that network, 54 s.
- Open: robustness's natural connectivity (dense eigenvalues per fraction
  and draw) is the slow part for networks of 1,000 nodes; a faster exact
  method would need a blocked eigensolver.
