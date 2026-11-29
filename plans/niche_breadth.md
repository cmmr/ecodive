# `niche_breadth()`, `niche_breadth_test()`, `niche_breadth_community()`: Levins' niche breadth and generalist / specialist classification

**Priority:** 82 (added 2026-11-28). **Tier:** port (EcoNiche, MIT) +
formula (Levins 1968; Hurlbert 1978; Feinsinger et al. 1981) for the
indices; clean room for the null model (vegan's `permatswap(method =
'quasiswap')`, GPL-2, docs only; Patefield 1981 for the random table).
References checked 2026-11-28:

| Reference | Licence (how verified) | Use |
|:----------|:-----------------------|:----|
| **EcoNiche** 1.0.3 (CRAN, 2026-06-16; github.com/yedeng-lab/EcoNiche) `niche_width_calc()`, `levins_calc_binned()`, `levins_calc_group()` | **MIT + file LICENSE** (CRAN `DESCRIPTION`; the LICENSE file names Shuotao Zhou as copyright holder) | **port source** for Levins' B, its standardized form, Shannon breadth, binned (grouped) states and the community mean; formulas read from its reference manual. Plain R; imports vegan, mgcv, ggplot2 (none needed here). Check its R files for provenance notes before porting. |
| **EcolUtils** 0.1 `spec.gen()` (github.com/GuillemSalazar/EcolUtils, Salazar 2015) | **none**: `DESCRIPTION` has an empty `License:` field and the repository no LICENSE file (both checked): all rights reserved | docs only (`man/spec.gen.Rd`, read); outputs only if the user agrees to run it (Q5). It calls spaa's `niche.width()` and vegan's `permatswap()` |
| spaa 0.2.5 `niche.width(method = c('shannon', 'levins'))` | GPL-2 (CRAN `DESCRIPTION`) | output-only; its Rd gives no formulas (settle them on outputs, ✱1) |
| MicroNiche 1.0.0 `levins.Bn()`, `hurlberts.Bn()`, `feinsingers.PS()` (Finn et al. 2020) | GPL-2 (CRAN `DESCRIPTION`) | output-only; its Rd gives the formulas (read): Levins' Bn = (1/R)/Σ p², Hurlbert's Bn = 1/Σ(p²/r), PS = 1 − ½ Σ \|p − r\| |
| vegan 2.7-8 `permatswap()`, `r2dtable` and `quasiswap_count` models (`commsim`) | GPL-2 (CRAN) | docs only (`man/permatfull.Rd`, `man/commsim.Rd`, read); output-only for statistical checks |
| githubzgz/Levin-niche-breadth-permutation-parallel | no licence (GitHub API) | not opened |
| bipartite `specieslevel()` (d', ...) | GPL | not needed (network specialization, another family) |

Read [README.md](README.md) first, [nestedness.md](nestedness.md) (the
shared null-model C file) and [assembly_processes.md](assembly_processes.md)
(item 73, which these results are reported beside).


## What it is

**Niche breadth** measures how evenly a taxon spreads over environments
(here, samples or groups of samples). With p_ij the share of feature i's
abundance found in state j (j = 1..K):

- **Levins' B** (Levins 1968): B_i = 1 / Σ_j p_ij², from 1 (one state)
  to K (equal in all): the inverse Simpson index taken across states.
- **Standardized B_A** (Hurlbert 1978): (B_i − 1)/(K − 1), in 0..1 (the
  "B_std" of EcoNiche and of most microbiome papers). MicroNiche's
  `levins.Bn()` instead reports B_i / K.
- **Shannon breadth**: H_i = −Σ_j p_ij log p_ij (EcoNiche; spaa's
  `"shannon"`, ✱1).
- **Hurlbert's B'** (Hurlbert 1978) and **Feinsinger's PS** (Feinsinger et
  al. 1981): breadth relative to how much of each state is available
  (resource proportions q_j): B' = 1 / Σ_j (p_ij² / q_j), PS = 1 − ½ Σ_j
  |p_ij − q_j| = Σ_j min(p_ij, q_j).

Microbial ecologists use B to call taxa **habitat generalists** (broad)
or **specialists** (narrow), then compare how each group is assembled
(Pandit et al. 2009 framed this for metacommunities; Logares et al. 2013;
Wu et al. 2018; Jiao & Lu 2020a, b). The classification is usually by a
**permutation null model** (EcolUtils' `spec.gen()`): each feature's
observed B is compared with its B in 1,000 randomized tables that keep
every sample's depth, every feature's total and the table's number of
non-zero cells (vegan's `quasiswap` for counts); B above the null's 97.5%
quantile → generalist, below its 2.5% quantile → specialist, else
neutral. Papers also report a **community-level** breadth, the
(abundance-weighted) mean B of a sample's taxa, along gradients
(EcoNiche's `levins_calc_group()`; "B_com").

**Pairing with item 73.** Environmental microbiome papers report niche
breadth alongside βNTI and RC_bray (Stegen's framework,
[assembly_processes.md](assembly_processes.md)) and the neutral model
(item 51): broader community niche breadth is read as more stochastic
assembly, and generalists and specialists are often run through
`assembly_processes()` separately. Europe PMC finds 133 microbiome papers
2022–26 mentioning niche breadth together with βNTI or Raup-Crick (query
below). **There is no code dependency on item 73**: niche breadth needs
neither a tree nor βNTI, and users subset features by the classification
themselves (`counts[, cls == 'generalist']`). This plan can land before
or after item 73; the docs and vignette cross-link them, and an example
combining them waits for item 73.

**Demand** (retrieved 2026-11-28). Levins (1968) is a book, so the
counts use the papers that brought niche breadth into microbial ecology.
OpenAlex citations 2022–26: Jiao & Lu (2020a, *Global Change Biology*)
484 (W3019635262); Pandit et al. (2009) 407 (W2155334482); Jiao & Lu
(2020b, *Environmental Microbiology*) 371 (W2980208409); Logares et al.
(2013) 205 (W2130689678); Feinsinger et al. (1981) 106 (W1977849598);
MicroNiche (Finn et al. 2020) 67 (W3037827967). Europe PMC microbiome
full-text mentions 2022–26, each with `AND (microbiome OR microbiota) AND
PUB_YEAR:[2022 TO 2026]`:

| Query (before the AND) | Hits |
|:-----------------------|-----:|
| `("niche breadth" OR "niche width" OR Levins)` | 688 (91, 86, 136, 169, 206 in 2022–26: more than doubling) |
| `("niche breadth")` | 554 |
| `(("niche breadth" OR "niche width") AND (generalist OR specialist))` | 220 |
| `(("niche breadth" OR "niche width") AND ("beta NTI" OR βNTI OR betaNTI OR "RCbray" OR "Raup-Crick"))` | 133 |
| `("niche.width" OR spaa)` | 174 |
| `(MicroNiche)` | 98 |
| `(spec.gen OR EcolUtils)` | 78 |
| `(("niche breadth" OR "niche width") AND (quasiswap OR "spec.gen" OR EcolUtils))` (no microbiome term) | 58 |

**Scores:** demand **3** (about 690 mentions, rising fast); effort **2**
(low-to-medium: the indices are one pass over the table, ported; the null
model needs a random table with fixed margins and a fill-restoring swap,
written from the papers, and a hypergeometric sampler). D − E = **1**.

**Why ecodive helps.** `spec.gen()` builds 1,000 dense null tables in R
(`permatswap()`), each with `r2dtable()` and an R-level fill-restoring
loop, then recomputes B for every feature: users filter to a few hundred
abundant taxa to make it finish. Threaded C with per-draw PCG streams
runs the draws in parallel, deterministically for any `cpus`.


## Names

- **`niche_breadth()`**: the literature's term (Levins' "niche breadth";
  "niche width" in spaa and EcolUtils); the index is an argument, `index`
  (glossary: "which index to compute", as `beta_partition(index)`),
  because spaa, EcolUtils and EcoNiche all treat it as one (`method`,
  `niche.width.method`); only MicroNiche has one function per index.
- **`niche_breadth_test()`**: the null-model classification (EcolUtils'
  `spec.gen()`), rule 2. Rejected: `spec_gen()` (a cryptic contraction),
  `generalist_specialist()` (names the outcome, not the method). The docs
  name `spec.gen()` in "Same names in other packages".
- **`niche_breadth_community()`**: the per-sample mean breadth (Q4: is it
  wanted as a function?).
- Arguments: `groups`, `data` (states = groups of samples instead of
  single samples, as MicroNiche's `sampleInfo` and EcoNiche's bins),
  `norm`, `margin`, `index`, `resources` (new: q_j per state for Hurlbert
  and Feinsinger), `null_model`, `n_draws`, `conf_level` (the null
  interval: 0.95 = EcolUtils' `probs = c(0.025, 0.975)`), `seed`, `cpus`.
  New glossary rows: `resources`; the count `null_model` values.
- **Same names in other packages:** none known for these three.
  `spaa::niche.width()`, `EcolUtils::spec.gen()`, `MicroNiche::levins.Bn()`,
  `EcoNiche::niche_width_calc()` do the same.


## Design

### Signatures

```r
niche_breadth(counts, index = 'levins', groups = NULL, data = NULL,
              resources = NULL, norm = 'percent', margin = 1L,
              cpus = n_cpus())

niche_breadth_test(counts, index = 'levins', groups = NULL, data = NULL,
                   resources = NULL, norm = 'percent',
                   null_model = 'quasiswap_count', n_draws = 1000L,
                   conf_level = 0.95, margin = 1L, seed = 0L,
                   cpus = n_cpus())

niche_breadth_community(counts, breadth = NULL, weighted = TRUE,
                        index = 'levins_std', margin = 1L,
                        cpus = n_cpus())
```

- `index`: `'levins'` (B), `'levins_std'` (B_A), `'shannon'` (H),
  `'hurlbert'` (B'), `'feinsinger'` (PS), `'occurrence'` (the number of
  states the feature occurs in; EcolUtils' third option). `niche_breadth()`
  takes several and returns a column each; the test takes one.
- `groups` (+ `data`): states are groups; a feature's value in a group is
  the **mean** of its (normalized) values over the group's samples
  (EcoNiche's `agg_fun = 'mean'`, "recommended"; ✱2 what MicroNiche does).
  `NULL`: each sample is a state (K = number of samples).
- `norm`: applied per sample first, `normalize()`'s choices. **Ask the
  user** (Q1): `'percent'` (recommended, so a deep sample doesn't count
  more than a shallow one; EcoNiche normalizes counts before binning) or
  `'none'` (spaa's and EcolUtils' raw values; then p_ij follows read
  depth). The test's null tables are counts, so it normalizes each null
  table the same way.
- `resources`: one weight per state (named by group or sample), rescaled
  to sum 1; `NULL` = equal (q_j = 1/K). Only Hurlbert and Feinsinger use
  it. (MicroNiche's "proportion of the environmental parameter" in each
  state is one choice of q; ✱2.)

### Algorithm (`src/niche_breadth.c`)

1. One pass over the stored values (`da_table_init()`'s feature-major
   view, as `neutral_model()` uses): per feature, Σ_j y_ij, Σ_j y_ij²,
   Σ_j y_ij log y_ij, the occurrence count, and for Hurlbert / Feinsinger
   Σ_j y_ij² / q_j and Σ_j min(p_ij, q_j), where y_ij are the normalized
   (and group-averaged) values. Then with T_i = Σ_j y_ij: B = T_i² / Σ y²,
   H = log T_i − Σ y log y / T_i. Zeros contribute nothing, so sparse
   stays sparse (Feinsinger's Σ min needs only the non-zero states: the
   zero states' min is 0).
2. Threads over feature blocks; each feature's sums in state order:
   identical for any `cpus`.
3. A feature with T_i = 0 gets `NA` (EcolUtils drops such features
   before calling; ecodive keeps their rows as `NA` and says so). K = 1
   gives `NA` for `levins_std`.

### The test (`niche_breadth_test()`)

For draw r = 1..`n_draws`, a null count table from `null_model`, then the
index for every feature as above. Per feature: `null_mean`, `null_sd`,
`lower` / `upper` (the null's (1 − conf_level)/2 and (1 + conf_level)/2
quantiles; ✱3 R's `quantile()` type 7, as EcolUtils presumably uses),
`z`, `p_value` (two-sided, `perm_p()`), and `class`: `'specialist'` if
obs < lower, `'generalist'` if obs > upper, else `'neutral'` (✱3 strict
inequalities, EcolUtils' "lower / higher / within the CI"; its factor is
named `sign`).

**Null models** (written in `src/null_models.c`, shared with
[nestedness.md](nestedness.md); whichever lands first creates it):

| `null_model` | Keeps | Algorithm (source) |
|:-------------|:------|:-------------------|
| `quasiswap_count` (default: EcolUtils' `perm.method = 'quasiswap'` on counts) | every sample's depth, every feature's total, and the table's fill (number of non-zero cells) | vegan's Rd (`permatfull.Rd`, `commsim.Rd`): a random table with both margins fixed (`r2dtable`), then "the original matrix fill is reconstructed by sequential steps to increase or decrease matrix fill ... based on swapping 2 × 2 submatrices" so margins stay fixed (Miklós & Podani 2004's quasiswap idea for counts; Dormann's `swap.web` in bipartite). **Clean room**: the step rule below is written from those descriptions, not vegan's code |
| `r2dtable` | both margins (fill varies) | Patefield (1981, AS 159): uniform over tables with the given margins under the multiple hypergeometric distribution |

- **Random table with fixed margins.** The distribution Patefield samples
  is that of dealing every read to a column at random (a random
  permutation of the reads' column labels). Draw it row by row: row i's
  r_i reads are spread over the columns by successive conditional
  hypergeometric draws (column j gets x_ij ~ Hypergeometric(r_i
  remaining, c_j remaining, reads left in later columns)), stopping when
  the row is exhausted. It needs a PCG **hypergeometric sampler**: port
  NumPy's `random_hypergeometric()` (BSD-3, `numpy/random/src/distributions/`;
  check that file's header) beside the binomial port in
  `src/rng_binomial.c`, with the same notices (NumPy is already credited
  in `inst/COPYRIGHTS` and `Authors@R`). Same distribution as R's
  `r2dtable()`, different draws (seed-like: README allows it).
- **Fill restoration** (✱4: settle statistically on vegan's outputs;
  vegan's exact step rule is not documented): while the null's fill
  differs from the observed fill, pick two rows and two columns at random
  (PCG); let the 2 × 2 values be [a b; c d]. To **lower** fill, move the
  largest amount δ = min of one diagonal's cells in the direction that
  empties a cell (a, d −= δ; b, c += δ, or the reverse), accepted only if
  it lowers fill by at least one and doesn't create more non-zeros than it
  removes; to **raise** fill, move one read along the diagonal that turns
  a zero into a non-zero without emptying another cell. Margins are
  unchanged by construction. Then stop. (vegan: "This algorithm generates
  independent matrices in each step".) The docs say the null keeps
  margins and fill but is not uniform over such tables (neither is
  vegan's).
- **Cost.** A null table costs O(n × D) hypergeometric draws in the worst
  case (each row stops once its reads are dealt), plus the restoration
  swaps, whose number grows with how far `r2dtable`'s fill is from the
  observed one; for sparse microbiome tables at depth 10⁴–10⁵ the random
  table is far denser than the observed one, so restoration may dominate.
  ✱5 Measure on a 500 × 5,000 table; if it is too slow, ask the user
  before adding a faster null (e.g. `r0_samp`, each sample's non-zero
  values shuffled among features, keeping depths and richness). The docs
  suggest filtering rare features first, as EcolUtils' example does.
- **Threads and memory.** Draw r uses PCG stream `(seed, r)`; tasks are
  fixed blocks of draws; each thread holds one null table (dense n × D
  ints for the restoration's random 2 × 2 access: 500 × 5,000 × 4 B = 10
  MB; choose a sparse form beyond a size limit) and writes its draws'
  per-feature values into an `n_draws × D` buffer. That buffer is 1,000 ×
  20,000 × 8 B = 160 MB: when it would exceed a fixed limit (e.g. 256 MB),
  features are processed in blocks and each block **regenerates** the
  same null tables (same streams, so identical values) rather than
  storing them. Quantiles, means and sds are taken per feature in draw
  order afterwards: identical for any `cpus`.

### Community breadth (`niche_breadth_community()`)

B_com,s = Σ_i w_is b_i over the features present in sample s, where b
is a column of a `niche_breadth()` result (`breadth`, computed from
`counts` with `index` if `NULL`): `weighted = TRUE`, w = the features'
relative abundances in s (EcoNiche's `levins_calc_group()`, with B_A);
`FALSE`, the plain mean over the features present (✱6 the "B_com" of
microbiome papers; check Wu et al. 2018 and Jiao & Lu 2020a for which
they use and with B or B_A). One pass over the stored values; returns a
numeric vector named by sample.

### Results

- `niche_breadth()`: `c('ecodive_niche_breadth', 'data.frame')`, one row
  per feature: `feature`, `total` (Σ of the normalized values),
  `occurrence`, and one column per requested index. Attributes `n_states`
  (K), `norm`, `resources` (when used). `print_table_result`, header
  "Niche breadth".
- `niche_breadth_test()`: `c('ecodive_niche_breadth_test', 'data.frame')`,
  one row per feature: `feature`, `obs`, `null_mean`, `null_sd`, `lower`,
  `upper`, `z`, `p_value`, `class` (factor: specialist, neutral,
  generalist). Attributes `index`, `null_model`, `n_draws`, `conf_level`,
  `n_states`, and `counts` per class. Print with a header giving the
  class counts.
- `niche_breadth_community()`: a numeric vector named by sample.


## Reference implementations

- **Port:** EcoNiche 1.0.3 (MIT): `niche_width_calc()` (B, B_std,
  Shannon), `levins_calc_binned()` (states as bins, mean aggregation),
  `levins_calc_group()` (the weighted community mean). Credit Shuotao Zhou,
  Kai Feng and Ye Deng in the R file header and `inst/COPYRIGHTS` if code
  is followed closely (the formulas are textbook; decide when writing).
- **Output-only fixtures** (`data-raw/expected/niche_breadth.r`, scratch
  library): spaa `niche.width()` both methods; MicroNiche `levins.Bn()`,
  `hurlberts.Bn()`, `feinsingers.PS()` on its `df` data (its null-model p
  values only statistically, ✱2 its null of "R random proportions" is
  undocumented); EcoNiche's functions on `ex_counts` and its `plant_otu`
  example; vegan `permatswap(x, 'quasiswap', times = 999)` and
  `r2dtable()` for the null tables' statistics (each feature's mean B,
  fill, margins); EcolUtils `spec.gen()` only if the user agrees (Q5).
- **Black-box protocol (do first; record here):** ✱1 spaa's Shannon
  (natural log? H or exp(H)?) and whether it normalizes anything; ✱2
  MicroNiche's state aggregation (sum or mean) and resource proportions;
  ✱3 EcolUtils' quantile type and inequalities; ✱4 the null's per-feature
  B means against vegan's quasiswap_count (and fill and margins exact);
  ✱6 the B_com definition in the cited papers.


## Plotting

Follows [README.md](README.md) § "Result attributes and plots" (no
`display`: the input is a count table).

- `plot(niche_breadth(...))`: breadth against mean abundance (log x),
  one point per feature (the usual occupancy–abundance view).
- `plot(niche_breadth_test(...))`: occurrence (or B) against mean
  abundance coloured by `class`, with a legend of class counts (as
  `spec.gen()`'s example plot). Title "Generalists and Specialists";
  subtitle from `index`, `null_model`, `n_draws`.
- Base graphics through `plot_do()`; reads only columns and attributes.


## Tests (`tests/full/test-niche_breadth.r`)

- Indices against spaa, MicroNiche and EcoNiche fixtures at 1e-12 (with
  the matching `norm` and grouping); against a plain-R computation in the
  test; B = 1 for a feature in one state, K for an even feature;
  Feinsinger with equal resources equals 1 − ½ Σ |p − 1/K|.
- Groups: grouped breadth equals breadth on the group-mean table.
- Null models (internal hook returning tables): margins exact; fill exact
  for `quasiswap_count`; per-feature null mean B within 4 Monte Carlo SE
  of vegan's quasiswap_count over 999 tables on a small table (at home);
  the hypergeometric sampler's mean and variance over 10⁶ draws.
- Classification: a crafted table with one feature in every sample
  equally (generalist) and one in a single sample (specialist).
- `identical()` for `cpus` 1, 2, 4 and with the feature-block
  regeneration forced on (a tiny memory limit through an internal option);
  same seed identical, different seed different; dense = sparse.
- Edge cases: K = 1, 2; an all-zero feature (`NA` row); an empty sample
  (dropped from the states, with a warning); proportions with
  `norm = 'none'` in the test (error: null tables need counts);
  `resources` of the wrong length (error); unknown `index` or
  `null_model` (error listing them).
- Smoke: `niche_breadth()`, `niche_breadth_test(n_draws = 9)`,
  `niche_breadth_community()`.


## Docs

One Rd page for the three functions: what niche breadth across samples
means (habitat breadth, not resource use), why depth normalization
matters (`norm`), the generalist / specialist null model and what it
keeps fixed, B versus B_A versus MicroNiche's B/K, that classes depend on
the null model and on filtering rare taxa (a taxon seen in two samples
can't be called a generalist), and how to feed classes to
`neutral_model()` and `assembly_processes()` (item 73). "Differences
from EcolUtils / spaa" (`norm`, ecodive's null tables and RNG, NA rows).
pkgdown: Community Assembly, beside `neutral_model`. NEWS.
parameter_names.md: `resources`, and the count `null_model` values.


## Open questions

1. **Ask the user:** default `norm = 'percent'` (recommended) or `'none'`
   (spaa, EcolUtils)?
2. **Ask the user:** default `index = 'levins'` (B, spaa and EcolUtils)
   or `'levins_std'` (B_A, EcoNiche and most recent papers' figures)?
3. **Ask the user:** if `quasiswap_count` proves slow on microbiome
   tables (✱5), which faster null to add.
4. **Ask the user:** is `niche_breadth_community()` wanted as a function
   (it is one line given B), and weighted (EcoNiche) or unweighted by
   default?
5. **Ask the user:** may the implementing session run EcolUtils'
   `spec.gen()` (no licence: all rights reserved) as a black box for
   fixtures, as Burns et al.'s script was considered for
   `neutral_model()`?


## Later

- Niche **overlap** between taxa (Levins' and Pianka's overlap;
  MicroNiche's `levins.overlap()`, spaa's `niche.overlap()`): a feature ×
  feature similarity, a `feature_assoc()` candidate.
- Niche **position** along a gradient (abundance-weighted mean of an
  environmental variable, EcolUtils' `niche.val()`; EcoNiche's CCA and GAM
  workflows).
- Occupancy–abundance and other generalist definitions (multinomial
  species classification, CLAM; Chazdon et al. 2011), and the
  phylogenetic signal of niche breadth (needs item 72's tree code).


## References

- Feinsinger, P., Spears, E. E., & Poole, R. W. (1981). A simple measure
  of niche breadth. *Ecology*, 62, 27–32. doi:10.2307/1936664
- Feng, K., et al. (2020). *Molecular Ecology*. doi:10.1111/mec.15441
  (cited by EcoNiche for niche position and width along gradients)
- Finn, D. R., Yu, J., Ilhan, Z. E., et al. (2020). MicroNiche: an R
  package for assessing microbial niche breadth and overlap from amplicon
  sequencing data. *FEMS Microbiology Ecology*, 96, fiaa131.
  doi:10.1093/femsec/fiaa131
- Hurlbert, S. H. (1978). The measurement of niche overlap and some
  relatives. *Ecology*, 59, 67–77. doi:10.2307/1936632
- Jiao, S., & Lu, Y. (2020a). Abundant fungi adapt to broader
  environmental gradients than rare fungi in agricultural fields. *Global
  Change Biology*, 26, 4506–4520. doi:10.1111/gcb.15130
- Jiao, S., & Lu, Y. (2020b). Soil pH and temperature regulate assembly
  processes of abundant and rare bacterial communities in agricultural
  ecosystems. *Environmental Microbiology*, 22, 1052–1065.
  doi:10.1111/1462-2920.14815
- Levins, R. (1968). *Evolution in Changing Environments*. Princeton
  University Press.
- Logares, R., Lindström, E. S., Langenheder, S., et al. (2013).
  Biogeography of bacterial communities exposed to progressive long-term
  environmental change. *ISME Journal*, 7, 937–948.
  doi:10.1038/ismej.2012.168
- Miklós, I., & Podani, J. (2004). Randomization of presence-absence
  matrices: comments and new algorithms. *Ecology*, 85, 86–92.
  doi:10.1890/03-0101
- Pandit, S. N., Kolasa, J., & Cottenie, K. (2009). Contrasts between
  habitat generalists and specialists: an empirical extension to the basic
  metacommunity framework. *Ecology*, 90, 2253–2262. doi:10.1890/08-0851.1
- Patefield, W. M. (1981). Algorithm AS 159: an efficient method of
  generating random R × C tables with given row and column totals.
  *Applied Statistics*, 30, 91–97. doi:10.2307/2346669
- Salazar, G. (2015). EcolUtils: utilities for community ecology analysis.
  R package, github.com/GuillemSalazar/EcolUtils.
- Wu, W., Lu, H.-P., Sastri, A., et al. (2018). Contrasting the relative
  importance of species sorting and dispersal limitation in shaping marine
  bacterial versus protist communities. *ISME Journal*, 12, 485–494.
  doi:10.1038/ismej.2017.183


## Decisions made while implementing

Answers from the user (one round of questions, 2026-11-29):

- **Defaults:** `norm = 'percent'` and `index = 'levins_std'` (B_A) for
  `niche_breadth()` and `niche_breadth_test()`; `niche_breadth_community()`
  keeps `'levins_std'`.
- **Faster null:** add `r0_samp` only if `quasiswap_count` proves slow
  (✱5). Not added; see below.
- **`niche_breadth_community()`:** exported, `weighted = TRUE` by default
  (EcoNiche's `levins_calc_group()`).
- **EcolUtils:** run as a black box (outputs only, code never read). Its
  files were fetched from jsDelivr (master branch; `R/EcolUtils_functions.R`
  MD5 5f4cbe0de0bd4326e33b74dc7146a3af) and installed by path.

Black-box findings (outputs and documentation only):

- ✱1 **spaa** `niche.width()`: states are the matrix's rows, species its
  columns; the values as given (no normalization); Shannon is H with the
  natural log (not exp(H)). **microeco** `cal_niche_breadth('levins')`:
  the values as given, columns `Levins` (B) and `Levins_Standardized`
  (B_A).
- ✱2 **MicroNiche**: each environment's raw counts are **summed** (not
  averaged); `levins.Bn()` = B / R; Hurlbert's r_i and Feinsinger's r_i are
  each environment's share of the sum of `envInfo`. ecodive's `groups`
  average instead (EcoNiche's recommended `agg_fun = 'mean'`, as the plan
  said); they agree for groups of equal size with `norm = 'none'` (the
  fixture's case), and the docs say so.
- ✱3 **EcolUtils** `spec.gen()`: R's `quantile()` type 7 (difference 0;
  types 1–6, 8, 9 differ); strict inequalities (observed values equal to
  an interval end are "NON SIGNIFICANT"; seen on occurrences). Its null
  tables are those of `n` separate calls of `vegan::permatswap(x,
  'quasiswap', times = 1)` after the same `set.seed()` (null means equal to
  1e-14; one call with `times = n` gives different tables), so the fixture
  stores them and the tests feed them to `niche_test_core(null_tables =)`:
  observed values, null means, intervals and classes then equal
  `spec.gen()`'s (≤ 1e-12, classes identical) for Levins, Shannon and
  occurrence.
- ✱4 **vegan's `quasiswap_count` moves** (documented only as "steps to
  increase or decrease matrix fill ... based on swapping 2 × 2
  submatrices", "the same trick as Carsten Dormann's swap.web"). Settled by
  computing, for tiny tables (2 × 3, 3 × 3) whose every table with the
  margins can be enumerated, the **exact absorption probabilities** of
  candidate rules started from r2dtable's exact (multiple hypergeometric)
  distribution, and comparing them with the frequencies of vegan's final
  tables over 10^5 draws. Rejected: only strictly fill-lowering moves (χ²
  134 on 58 df in a first simulation, 284 on 2 df exactly); swap.web's
  documented "subtract the minimum, all four cells > 0" (χ² 6,362 on 2 df);
  choosing the diagonal first and then checking it; preferring the larger
  or the smaller d; raising the fill by one read or by min − 1 (a family
  of ~400 variants, best χ² 184 on 26 df). Accepted (χ² 22.4 on 26 df over
  both tables): pick a uniformly random 2 × 2 submatrix; for each diagonal
  whose two cells are non-zero, the move takes d = min of that diagonal
  from it and adds d to the other diagonal (in both directions of the
  fill); a move is acceptable when it doesn't take the fill further from
  the observed one (so fill-keeping moves are made, and an overshoot of the
  same distance too); a coin picks between two acceptable diagonals (a 2 ×
  2 probe: vegan 0.5362, coin 0.5357, "larger d" 0.476, "smaller d"
  0.595). ecodive's implementation then matches the exact probabilities as
  vegan does (χ² 1.5 on 2 df and 24.9 on 24 df; vegan 0.4 and 22.0), and
  each feature's null mean of B on two small tables is within 2.7 SE of
  vegan's (5,000 tables each; null sds within 1%).
- **vegan never finishes on some tables.** Raising the fill by min(P, Q)
  can't fill a last empty cell (it needs two empty cells on one diagonal),
  nor leave 2 × a permutation matrix of a binary table: vegan's
  `simulate(nullmodel(x, 'quasiswap_count'))` (and so EcolUtils) hangs on a
  20 × 12 table with no zeros and on the binary 3 × 3 table `matrix(c(1, 0,
  1, 1, 1, 0, 0, 1, 1), 3)`. ecodive follows vegan's rule, and only when
  the fill must rise and no move has changed it in 20 F² proposals (capped
  at half the give-up limit) moves one read at a time until the fill
  changes. Where vegan finishes, that threshold is far beyond the expected
  wait for any existing move, so the law is vegan's. The give-up path
  (10^6 + 50 n D proposals without a change of fill, then a warning) is
  left untested (`nocov`): no table reaching it is known.
- ✱6 **B_com:** the abundance-weighted mean of B_A (EcoNiche's
  `levins_calc_group()`, the user's default). EcoNiche's weights are the
  table's values among the features that have a width (relative
  abundances within each sample); `niche_breadth_community()` does the
  same and matches it to 1e-12. Wu et al. (2018) and Jiao & Lu (2020a)
  were not re-read; the docs describe both weightings.

My own calls:

- **One normalization path.** The indices are computed from raw values
  normalized in `src/niche_breadth.c` itself (none, percent, chord,
  hellinger, binary: per-sample transforms only; clr, rclr, log, chisq and
  the size-factor norms are refused, as they are negative or depend on the
  whole table), with each sample's divisor from exact integer sums, so the
  observed values and the null values go through the same arithmetic: a
  null table equal to the observed table gives exactly the observed
  values. `niche_breadth()` and the test's `obs` are identical.
- **Empty samples** are left out of the states with a warning (as
  `neutral_model()`); samples whose group is `NA` are left out silently
  (documented), and also out of the null tables (which are drawn over the
  used samples only). Groups with no used sample are dropped.
- **Features absent from every state** stay as rows with `NA` indices,
  `total` 0 and `occurrence` 0; in the test, `NA` statistics and class.
- **Columns.** `niche_breadth()`: `feature`, `total`, `occurrence`, then
  the indices (`occurrence` is always a column, so asking for it adds
  nothing). The test adds `total` and `occurrence` to the plan's columns,
  because its plot needs mean abundance and occurrence (rule: plots read
  stored per-feature quantities). Class counts are not stored (the plan's
  `counts` attribute): `print()` and `plot()` count the `class` column.
  Attributes: `method`, `n_states`, `norm` (the units of `total`, which
  the plot's x label reads), `resources` (the q used, named by state, when
  `hurlbert` or `feinsinger` is computed); the test adds `index`,
  `null_model`, `n_draws`, `conf_level`.
- **p-value:** two-sided, min(1, 2 (min(#null ≥ obs, #null ≤ obs) + 1) /
  (n + 1)); `perm_p(two.sided)` compares absolute values, which is wrong
  for a non-negative index. A null value within a relative 1e-12 of `obs`
  counts as equal (item 72's rule). **Classes** use EcolUtils' strict
  inequalities with a relative 1e-12 margin, so rounding doesn't decide at
  the interval's ends. **z** is `NA` when the null sd is within 1e-12 of
  the null mean (all null values equal).
- **Quantiles** in C (type 7, from Hyndman & Fan's definition: h = 1 + (n
  − 1) p, interpolating only when the two order statistics differ),
  matching R's `quantile()` to ≤ 1e-12.
- **r2dtable** deals features in decreasing order of total: features with
  c log2 n ≥ n by conditional hypergeometric draws over the samples, the
  rest one read at a time from a Fenwick tree of the samples' remaining
  capacities. Cell means and variances match the exact hypergeometric ones
  (tests: 20,000 tables).
- **Hypergeometric sampler:** NumPy 2.3.5's `random_hypergeometric()`
  (with HRUA and `logfactorial()`'s table) ported into
  `src/rng_binomial.c` beside the binomial port, under the same notice;
  `rng_below()` (Lemire's nearly divisionless bounded draw, now an inline
  in `src/ecodive.h`; `rng_below64()` above 2^32) replaces
  `random_interval()`. `C_rng_hypergeom` is a test hook, as item 64's
  `C_rng_binom`. Mean and variance over 10^6 draws, and the distribution
  against `dhyper()`, are tested for both algorithms and the complement.
- **The restoration's proposals** pick two cells from a list of the
  non-zero cells (stored as (feature << 32) | sample, so no division) and
  move along their diagonal, accepting it only half the time when the
  other diagonal is acceptable too: the same law as uniformly random
  submatrices, without proposing the many all-zero ones. 80% of the moves
  made keep the fill (they are part of vegan's law).
- **Streams and threads:** draw r uses PCG stream r of `seed`; threads
  claim draws one at a time (an atomic counter) in rounds of 8 × threads
  between interrupt checks; each draw writes its values into an
  n_draws × D buffer by feature; summaries per feature in draw order.
  When that buffer would pass 256 MB (`NICHE_MEM_LIMIT`), features go in
  blocks and each block draws the same tables again. Threads are limited
  so their null tables (16 bytes per cell for `quasiswap_count`) stay
  under 2 GB. Results are identical for any `cpus`, block size and input
  type (tests: cpus 1, 2, 4; blocks of 3 features and of 1; dense, sparse,
  slam).
- **`r0_samp` not added.** `quasiswap_count` costs about 0.6 s per table
  for 500 samples × 3,677 features at 10% fill (≈ 0.2 s of it r2dtable),
  so 1,000 draws take about 10.5 min on 1 thread and 3.2 min on 4
  (EcolUtils: 14 s per draw, ≈ 3.9 h); I judged that not too slow. Also,
  `r0_samp` (each sample's values dealt to random features) ignores the
  features' totals, so a rare feature's null breadth would be that of a
  typical feature and rare features would be called specialists wholesale;
  and shuffling each feature's values among samples leaves B unchanged. So
  no fast alternative suits this statistic; the docs suggest filtering rare
  features.
- **`null_model` matching** lower-cases and drops `.`, `_` and spaces;
  `'quasiswap'` (EcolUtils' `perm.method`) is an alias of
  `'quasiswap_count'` (for count data vegan's `permatswap('quasiswap')` is
  the count model).
- **Shared code for item 90:** `src/null_models.c` holds the count models
  (`cnull_t`, `cnull_ws_t`, `cnull_init()`, `cnull_ws_init()`,
  `cnull_draw()`, declared in `src/ecodive.h`). Item 72's binary swaps
  stay in `src/phylo_structure.c` (moving them is item 90's job, as its
  plan says).
- **Plots:** `plot()` of `niche_breadth()` draws the first index (or
  `index =`) against mean abundance (total / K, log x); of the test,
  occurrence share or `obs` against mean abundance, coloured by class with
  a legend of counts, title "Generalists and Specialists", subtitle index,
  null model and draws. No `display` (the input is a count table).
- **README:** the three functions in the Community assembly row; pkgdown:
  a "Niche breadth" subtitle under Community Assembly.


## Outcome (from the implementing session's final report)

- **Commits:** `2e67b587` (the implementation, on top of items 77 and 81;
  the only conflict while bringing the work onto `main` was in
  `plans/parameter_names.md`, both sides kept), then this bookkeeping
  commit.
- **Exports:** `niche_breadth()`, `niche_breadth_test()`,
  `niche_breadth_community()`, with `print()` and `plot()` for the first
  two. Files: `R/niche_breadth.r`, `src/niche_breadth.c`,
  `src/null_models.c` (count null models), the hypergeometric port in
  `src/rng_binomial.c`, `tests/full/test-niche_breadth.r` (267 results),
  `data-raw/expected/niche_breadth.r` and its 33 KB `.rds`.
- **Tests:** 655 in the CRAN suite and 48,278 in the full suite on the
  merged tree, all OK (baseline 635 / 46,517 before items 77, 81 and 82).
  `R CMD check --no-manual --ignore-vignettes`: 1 NOTE (installed size,
  pre-existing). New C 100% covered apart from `nocov` lines.
- **References** (largest relative differences): spaa 3.3e-16, microeco
  4.2e-16, MicroNiche 1.9e-15, EcoNiche (samples, bins, community mean)
  8.1e-16; EcolUtils `spec.gen()` given its own null tables: observed,
  null means and intervals ≤ 4.5e-16, classes identical (Levins, Shannon,
  occurrence, with ties at the interval ends). vegan's `quasiswap_count`:
  each feature's null mean of B within 4.5 SE (observed ≤ 2.7) and null sds
  within 10% (observed ≤ 1%) over 4,000 vs 5,000 tables; every final table
  of two tiny tables as frequent as vegan's (exact absorption
  probabilities: ecodive χ² 1.5 / 2 df and 24.9 / 24 df, vegan 0.4 and
  22.0).
- **Speed** (500 samples × 3,677 features, 10% fill, depth 10,000):
  `niche_breadth()` 0.03 s (spaa 0.07 s); `niche_breadth_test()` with
  1,000 `quasiswap_count` tables ≈ 10.5 min on 1 thread (extrapolated from
  100 draws), 3.2 min on 4; EcolUtils `spec.gen()` 14 s per draw, ≈ 3.9 h.
- **For item 90 (`nodf_test()`):** `src/null_models.c` has the shared file
  and the pattern: `cnull_t` (margins, model), per-thread `cnull_ws_t`
  (a dense feature-major table plus the non-zero-cell list with positions),
  `cnull_draw(cn, ws, seed, stream)` with stream = draw, and the fill-
  restoring 2 × 2 moves (`restore_fill()`), whose binary analogue is
  Miklós & Podani's quasiswap. Its r2dtable gives `quasiswap`'s start for
  binary tables too (counts > 1 then reduced). The test's driver in
  `src/niche_breadth.c` (atomic draw claiming, n_draws × D buffer with
  feature blocks under a memory limit, per-feature summaries in draw order,
  `null_tables` hook) carries over. Item 72's binary swaps are still in
  `src/phylo_structure.c`.
- **Open:** the give-up path of the fill restoration (no table known to
  reach it) is untested; Wu et al. (2018) and Jiao & Lu (2020a) were not
  re-read for B_com's weighting.
