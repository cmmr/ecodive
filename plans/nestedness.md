# `nodf()`, `weighted_nodf()`, `nodf_test()`: nestedness of a community table (NODF, WNODF) with null models

**Priority:** 90 (added 2026-11-28). **Tier:** port (FALCON, MIT; Mika
Straka's `nestedness_calculator`, MIT) for NODF, WNODF and the curveball
null model; clean room (vegan GPL-2, docs only) for vegan's conventions
and its named null models, which are written from the papers (Wright et
al. 1998; Jonsson 2001; Miklós & Podani 2004; Gotelli & Entsminger 2001);
phylocom's swaps (BSD-3) already ported in `src/phylo_structure.c`.
References checked 2026-11-28:

| Reference | Licence (how verified) | Use |
|:----------|:-----------------------|:----|
| **FALCON** (github.com/sjbeckett/FALCON; Beckett, Boulton & Williams 2014; last push 2022-09-07) | **MIT**: `LICENSE` reads "The MIT License (MIT) Copyright (c) 2013 Stephen Beckett" (read); GitHub API `mit` | **port source**: `R/MEASURES/NODF.R`, `WNODF.R` (read); `R/NULLS/CREATEBINNULL2.R` (curveball, read), `CREATEBINNULL1/3/4/5.R` and `CREATEQUANTNULL1–4.R` (headers read). **Provenance:** `NTC.R` (temperature) only calls `vegan::nestedtemp()`, so FALCON has no temperature code of its own: don't use it for temperature. |
| **nestedness_calculator** (github.com/tsakim/nestedness, Mika J. Straka 2017) | **MIT**: `LICENSE.md` "MIT License Copyright (c) 2017 Mika J. Straka" (read); GitHub API `MIT` | **port source** for the order-free NODF by matrix products (`get_paired_nestedness()`: overlaps M Mᵀ, pairs counted only where degrees differ, divided by the smaller degree; read) |
| **BiMat** (github.com/cesar7f/BiMat; Flores et al. 2016) | **BSD-2**: `license.txt`, "Copyright (c) 2014, Cesar Omar Flores Garcia" (read via the GitHub API) | possible port source for nestedness **temperature** (`nestedness/NestednessNTC.m`, header read: an NTC after Atmar & Patterson 1993 and Rodríguez-Gironés & Santamaría 2006; it doesn't say it was adapted from BINMATNEST's code) and for NODF (`NestednessNODF.m`); not read beyond headers |
| vegan 2.7-8 `nestednodf()`, `nestedtemp()`, `oecosimu()`, `nullmodel()`, `commsim` | GPL-2 (CRAN) | **output-only**; read `man/nestedtemp.Rd`, `man/oecosimu.Rd`, `man/commsim.Rd`, `man/permatfull.Rd`. Fixture source. |
| bipartite 2.24 `nested()` | GPL (CRAN `DESCRIPTION`) | docs only (its Rd, via rdrr.io): `NODF` (matrix as given) vs `NODF2` (sorted), `weighted NODF` (sorted), `binmatnest` (now vegan's `nestedtemp`), `wine`, C score |
| jladau/Nestedness (Ladau; the Earth Microbiome Project's nestedness software) | **no licence** (no LICENSE file; GitHub API `null`): all rights reserved | docs only (README and the calculator's argument docs, read): pairwise or ordered NODF with "fixedequiprobable" / "equiprobablefixed" null models |
| maxnodf (Hoeppke & Simmons; NODF normalized by its maximum) | MIT (CRAN listing); archived from CRAN | not needed now (Later) |
| pinheirorbp/nestedness (MIT) | GitHub API `MIT` | not needed (simulation scripts for a paper) |
| RInSp `NODF()`, metacom, nos | GPL | not needed |

Read [README.md](README.md) first, and
[phylo_structure.md](phylo_structure.md) for the null-draw threading,
PCG streams and swap code this reuses.


## What it is

A table is **nested** when poorer samples hold subsets of the features of
richer samples, and rarer features occur only in richer samples (Patterson
& Atmar 1986). Almeida-Neto et al.'s (2008) **NODF** ("nestedness metric
based on overlap and decreasing fill") is now the standard index: for
each pair of rows (and of columns), if the first has the larger marginal
total, the pair scores the percentage of the second's presences that it
shares with the first; otherwise it scores 0. NODF averages the pairs; 0
is not nested and 100 perfectly nested. **WNODF** (Almeida-Neto & Ulrich
2011) is its quantitative form: a pair scores the share of the second's
cells whose values are lower than the first's. Significance comes from a
**null model**: NODF of the observed table against NODF of many random
tables with some of its properties kept (vegan's `oecosimu()`).

**Nestedness temperature** (Atmar & Patterson 1993;
Rodríguez-Gironés & Santamaría 2006) is the older index: the summed
"surprise" of presences and absences far from an isocline, after packing
the matrix. It depends on a stochastic packing search (vegan:
"temperatures usually vary among runs ... results probably differ from
other implementations"), and Almeida-Neto et al. (2008) and Ulrich et al.
(2009) argue NODF is more consistent. Temperature is deferred (Later).

**Microbiome use is mostly NODF with a null model**, and the evidence
agrees: the Earth Microbiome Project (Thompson et al. 2017) reports NODF
with a null model at each taxonomic level ("All environments ... were
more nested than expected randomly"; NODF 0.841 on a 0–1 scale), computed
with Ladau's software whose null models fix either the samples' richness
or the features' frequencies; "nestedness temperature" / `nestedtemp` /
BINMATNEST appears in 14 microbiome papers against 42 for NODF (below).
Microbial ecologists also test nestedness of host–microbe and
phage–bacteria incidence tables (BiMat's motivating case).

**Demand** (retrieved 2026-11-28). OpenAlex citations 2022–26:
Almeida-Neto et al. (2008) 661 (W2149925941); Almeida-Neto & Ulrich (2011)
302 (W2163033649); Atmar & Patterson (1993) 127 (W2055488148);
Rodríguez-Gironés & Santamaría (2006) 64 (W2088157567); FALCON (Beckett
et al. 2014) 21 (W2159014105). Europe PMC microbiome full-text mentions
2022–26, each with `AND (microbiome OR microbiota) AND PUB_YEAR:[2022 TO
2026]`:

| Query (before the AND) | Hits |
|:-----------------------|-----:|
| `(nestedness OR NODF)` | 279 (53, 47, 42, 69, 68 in 2022–26) |
| `((nestedness OR NODF) AND NOT (turnover OR betapart))` | 115 (the rest are mostly Baselga's turnover/nestedness partition, item 52) |
| `(nestedness AND ("null model" OR oecosimu OR quasiswap))` | 64 |
| `(NODF OR nestednodf)` | 42 |
| `("nestedness temperature" OR nestedtemp OR BINMATNEST)` | 14 |
| `(WNODF OR "weighted NODF")` | 11 |

**Scores:** demand **2** (about 100 microbiome papers on nestedness as
such; 661 citations of NODF across fields); effort **2** (low-to-medium:
NODF is a pair sum over co-occurrences, ported from MIT code; the null
models are short, published algorithms; the draw loop exists). D − E =
**0**.

**Why ecodive helps.** vegan's `nestednodf()` loops in R over all row and
column pairs of a dense matrix, and `oecosimu()` repeats that for every
null table: for a 500-sample × 5,000-feature table, 12.5 million feature
pairs per evaluation, 999 times. ecodive enumerates only co-occurring
pairs from the sparse table, threads the null draws, and gives identical
results for any `cpus`.


## Names

- **`nodf()`**: the standard acronym (rule 1), as vegan's `nestednodf()`
  (its result is "NODF") and FALCON's `NODF()`. **`weighted_nodf()`**:
  WNODF, with ecodive's fixed-weighting prefix (`weighted_unifrac()`,
  `weighted_mpd()`), because WNODF is a separately named index (FALCON has
  a `WNODF()` function; vegan and bipartite treat it as an option, so not
  every reference does). Aliases in the docs: NODF, WNODF.
- **`nodf_test()`**: the null-model test, rule 2 (`procrustes_test()`
  is the precedent), with `weighted = FALSE` choosing WNODF, as
  `mpd_ses()` takes `weighted` while `mpd()` / `weighted_mpd()` are fixed
  (the user's choice for item 72). Rejected: `nestedness()` (vague, and
  `bipartite::nested()` takes several indices), `oecosimu()`-style generic
  simulation (not ecodive's style).
- Arguments: `order` (vegan's name), `null_model`, `n_draws`, `n_swaps`
  (glossary, item 72), `alternative` (glossary), `seed`, `margin`, `cpus`.
  `null_model` gains vegan's binary model names (below); add them to
  [parameter_names.md](parameter_names.md)'s `null_model` row.
- **Same names in other packages:** `RInSp::NODF()` (capital letters, a
  different package's individual-specialization index); none for
  `weighted_nodf` or `nodf_test`. `vegan::nestednodf()` and
  `bipartite::nested()` compute the same.
- No registry: plain functions. NODF is a whole-table statistic, not a
  per-sample or per-pair metric.


## Design

### Signatures

```r
nodf(counts, order = TRUE, margin = 1L, cpus = n_cpus())

weighted_nodf(counts, order = TRUE, margin = 1L, cpus = n_cpus())

nodf_test(counts, weighted = FALSE, order = TRUE,
          null_model = 'curveball', n_draws = 999L, n_swaps = NULL,
          alternative = 'greater', margin = 1L, seed = 0L,
          cpus = n_cpus())
```

- Rows are samples and columns features (with `margin = 1`), as vegan's
  `comm`. `nodf()` uses presence only; `weighted_nodf()` uses the values.
- `order = TRUE` (vegan's default; bipartite's `NODF2`): rows and columns
  sorted by decreasing marginal totals first, so the result doesn't depend
  on the table's order; `FALSE` (bipartite's `NODF`) uses the order given,
  to test a hypothesis about an ordering (Almeida-Neto et al. 2008), e.g.
  samples sorted by an environmental gradient.
- `null_model`: see "Null models". `n_swaps`: steps per null table for
  the sequential models (`NULL` = a default by model, below).
- `alternative`: `'greater'` (more nested than chance; the question users
  ask) by default; `'less'`, `'two.sided'` (vegan's default). **Ask the
  user** (Q2).

### NODF (Almeida-Neto et al. 2008; vegan's Rd; FALCON `NODF.R`)

For the binary table B (n rows, D columns), row totals R_i, column totals
K_j, and row overlaps O_ab = #{j : B_aj = B_bj = 1}:

- For rows a < b in the (sorted or given) order: N_ab = 100 O_ab / R_b if
  R_a > R_b (decreasing fill), else 0 (equal totals score 0).
- N_rows = Σ_{a<b} N_ab / (n (n − 1)/2); N_columns likewise over column
  pairs with column overlaps; NODF = (Σ row N + Σ column N) / (n(n − 1)/2
  + D(D − 1)/2).
- With `order = TRUE` the condition is just R_a ≠ R_b, and N_ab = 100
  O_ab / min(R_a, R_b): order-free, as `nestedness_calculator` computes it
  (port).
- Pairs with O_ab = 0 score 0, so only **co-occurring** pairs need visiting:
  - row (sample) pairs: per sample a, over its features, over the samples
    b holding each feature, counting O_ab in a per-thread length-n
    scratch array; O(Σ_j K_j²);
  - column (feature) pairs: per feature j, over its samples, over the
    features in each, counting overlaps in a length-D scratch (cleared
    entry by entry); O(Σ_i R_i²). 500 samples of 300 features: 4.5 × 10⁷
    visits, never a D × D matrix.
  - Each a (or j) sums its pairs in index order into its own slot; slots
    are summed in order afterwards: identical for any `cpus`.
- ✱1 Empty rows and columns: vegan's treatment (are they kept in the
  pair counts' denominators, or dropped?). `nestedness_calculator` refuses
  them. Match vegan, and say so.
- ✱2 Scale: vegan and the paper use 0–100 (followed here); EMP and
  `nestedness_calculator` report 0–1. Docs say so.

### WNODF (Almeida-Neto & Ulrich 2011; FALCON `WNODF.R`; vegan's Rd)

For columns a < b with fill F_a > F_b (fill = presence count, so the
decreasing-fill rule is binary): N_ab = 100 k_ab / F_b, where k_ab = #{rows
r : x_ra > x_rb > 0}, the cells of b that are lower than a's; likewise for
rows; averaged as NODF. Same co-occurrence enumeration, with a comparison.

- Ordering with `order = TRUE`: vegan sorts by fill and breaks ties by
  total abundance (its Rd). A pair with equal fills scores 0 whatever its
  order, and a pair with unequal fills is always taken larger-fill first,
  so the tie rule should not change the value. ✱3 Confirm on vegan's
  outputs that WNODF with `order = TRUE` is order-free, as NODF is.
- vegan's `wbinary = TRUE` (x_ra ≥ x_rb counts too, so binary data give
  NODF) is not offered in the first version (Almeida-Neto & Ulrich's
  definition is strict); **Ask the user** (Q4).

### Null models (`nodf_test()`)

Names follow vegan's `commsim` (the names users see in `oecosimu()`
calls) for the binary models, plus the two phylocom swaps ecodive already
has. Every model starts each null table afresh (non-sequential) or runs a
chain of its own from the observed table (sequential), so draws are
independent and can be threaded (as item 72's swaps):

| `null_model` | Keeps | Algorithm (source) |
|:-------------|:------|:-------------------|
| `r00` | fill | presences placed in uniformly random cells (Wright et al. 1998; vegan's Rd) |
| `r0` | each sample's richness | each row's presences placed in random columns (EMP's "fixedequiprobable") |
| `r1` | each sample's richness | columns drawn without replacement with probability ∝ column frequency (vegan's Rd) |
| `r2` | each sample's richness | ∝ squared column frequency |
| `c0` | each feature's frequency | each column's presences placed in random rows (Jonsson 2001; EMP's "equiprobablefixed") |
| `curveball` | both margins | Strona et al. (2014): pick two rows, pool the features found in only one of them, deal them back keeping each row's count. **Port** of FALCON's `CREATEBINNULL2.R` (MIT); default `n_swaps` = 5 × n trades per table, FALCON's |
| `quasiswap` | both margins | Miklós & Podani (2004): fill a table honouring both margins with integers that may exceed 1, then quasiswap 2 × 2 submatrices until all cells are 0/1; non-sequential. **Clean room** from the paper (vegan's Rd describes it) |
| `independent_swap`, `trial_swap` | both margins | phylocom's swaps (BSD-3), already in `src/phylo_structure.c` (`swap_attempt()`); `n_swaps` successful / attempted swaps (picante's default 1,000 is too few for large tables: default 2 × fill, ✱ measure mixing) |

- `r1`, `r2`: R's `sample(prob =)` without replacement is successive
  weighted sampling; Efraimidis-Spirakis keys (keep the k largest
  u^(1/w)) give the same distribution in O(D) per row. ✱4 Confirm
  vegan's r1 / r2 distribution statistically (each column's expected
  frequency).
- With `order = TRUE` and a model that fixes both margins, the
  decreasing-fill pattern is fixed, so only overlaps vary: the docs say
  fixed-margin nulls are conservative for NODF, and equiprobable ones
  liberal (Ulrich & Gotelli 2007; Ulrich et al. 2009).
- **Default: Ask the user** (Q1). Recommended: `curveball` (uniform over
  tables with both margins fixed, fast, MIT port; the conservative choice
  Ulrich & Gotelli (2007) recommend against type I errors). Alternatives:
  `r0` (what EMP used; tests nestedness given sample richness), `quasiswap`
  (used in vegan's `nestedtemp` examples with `oecosimu()`; the same
  space as curveball).
- **WNODF's null models** (phase 2; vegan: weighted analysis "requires
  quantitative null models"): positions from a binary model above, then
  the observed non-zero values shuffled onto the new presences, within
  rows for `r0`/`r1`/`r2`, within columns for `c0`, freely for `r00` and
  the margin-fixing models (vegan's `r0_samp`, `c0_samp`, `r00_samp`,
  `swsh_samp`; FALCON's `CREATEQUANTNULL1–3` are the same ideas with
  positions kept). `nodf_test(weighted = TRUE)` is an error until phase 2.

**Shared code.** These generators go in a new `src/null_models.c`
(binary models here; [niche_breadth.md](niche_breadth.md) adds count
models, `r2dtable` and `quasiswap_count`). Whichever plan lands first
writes the file. Item 72's `swap_attempt()` moves there (or is called
from there) so both item 72 and this plan use one copy; its results must
stay identical.

### Statistics (`oecosimu()`'s Value: statistic, simulated, means, z, pval)

For NODF and its two components: `null_mean`, `null_sd` (n − 1 divisor),
`z` = (obs − mean)/sd, and `p_value` by `perm_p()` ((hits + 1)/(n_draws +
1), with ecodive's tolerance for ties). ✱5 vegan's two-sided p ("about
two times" the one-sided one): if users need it matched, compute it as
vegan does and record how.

### Threads and determinism

Draw r uses PCG stream `(seed, r)` (one null table scored on all three
statistics). Tasks are fixed blocks of draws (8); each writes its values
into an `n_draws × 3` buffer; sums run in draw order after
`run_parallel()`. Per thread: one null table in CSR form (the table's nnz;
row and column views are both needed for the overlaps), the swap models'
presence map (n × D bits; item 72 uses an int map, 4 bytes per cell:
choose by size), and the two scratch arrays.
**Cost** (one thread, estimated): 500 × 5,000 with 150,000 presences,
999 draws × (curveball 2,500 trades + 9 × 10⁷ overlap visits) ≈ 10¹¹
steps: ~1–2 min; ÷ threads. The docs suggest fewer draws for
exploration.

### Results

- `nodf()`, `weighted_nodf()`: a named numeric vector `c(nodf =,
  nodf_samples =, nodf_features =)` (vegan prints "N columns", "N rows",
  "NODF"; ecodive names by what the rows and columns are), with attributes
  `method` (`'nodf'` / `'weighted_nodf'`), `order`, `fill` (vegan reports
  it). No class: three numbers print as they are.
  **Ask the user** (Q3) whether `plot()` of the sorted incidence matrix
  (vegan's `plot.nestednodf()`) is wanted; then the result needs a class
  `ecodive_nodf` and the permutation order as an attribute.
- `nodf_test()`: `new_ecodive_test()` with class `c('ecodive_nodf_test',
  'ecodive_test')`, `statistic = c(nodf = )`, `p_value`, `z`, `n_perm`
  (= `n_draws`), plus `nodf_samples` and `nodf_features` (each a list of
  observed, null mean, sd, z, p), `null_model`, `n_swaps`, `weighted`,
  `order`, `alternative`; `nodf_perm` attribute (the null NODF values),
  and the components' null values as an `n_draws × 2` attribute. Title
  "Nestedness (NODF)" / "Weighted Nestedness (WNODF)". `test_details()`
  method for printing.


## Reference implementations

- **Fixtures (output-only):** `data-raw/expected/nestedness.r`, vegan
  2.7-8 in a scratch library: `nestednodf(x, order = TRUE/FALSE,
  weighted = FALSE/TRUE)` on vegan's `sipoo` (the archipelago birds used
  in its nestedness examples) and `dune`, `ex_counts`, a perfectly nested
  table (NODF 100), a checkerboard (0), a table with ties in totals, an
  empty row and an empty column, and a 40 × 300 sparse random table.
  `oecosimu(x, nestednodf, method, nsimul = 999)` for `r00`, `r0`, `r1`,
  `r2`, `c0`, `curveball`, `quasiswap`, `swap`, `tswap`: null means and
  sds for statistical comparison, and the **simulated tables** themselves
  where vegan's `simulate(nullmodel(x, method), nsim)` can return them
  after `set.seed()`, fed to an internal `null_tables =` hook (item 72's
  pattern) so that z and p match vegan exactly given the same tables.
- **Permissive cross-checks:** FALCON's `NODF()` and `WNODF()` (MIT;
  they can also be ported directly, so run them in the fixture script on
  sorted tables); `nestedness_calculator` (Python, MIT) on the same
  tables for the order-free NODF on a 0–1 scale.
- **Black-box protocol (do first; record here):** ✱1 empty rows/columns;
  ✱3 WNODF's ordering; ✱4 r1/r2 distributions; ✱5 the two-sided p;
  and vegan's `fill` and `statistic` names in the result.


## Plotting

Follows [README.md](README.md) § "Result attributes and plots". The input
is a count table, so there is no `display` beyond the test's title.

- `nodf_test()`: `plot.ecodive_test()` as for every ecodive test (the
  null distribution with the observed value), title from `display`,
  subtitle from `null_model` and `n_draws`.
- `nodf()`: only if Q3 says yes: the incidence matrix with rows and
  columns sorted by totals, presences dark (vegan's `plot.nestednodf()`).


## Tests (`tests/full/test-nestedness.r`)

- `nodf()` and `weighted_nodf()` equal vegan's `nestednodf()` (both
  `order` settings) and FALCON's functions at 1e-12 on every fixture
  table; a perfectly nested table gives 100, a table with all totals equal
  gives 0.
- The co-occurrence enumeration equals a plain-R double loop over pairs
  (in the test) at 1e-12; dense = `dgCMatrix` = slam; `order = TRUE` is
  invariant to permuting rows and columns.
- Null models (through an internal hook that returns the tables): each
  keeps what its row of the table says (fill; row totals; column totals;
  both); curveball and quasiswap on a tiny table visit every table with
  the given margins with equal frequency (χ² over 10⁵ draws, at home);
  r1 / r2 column frequencies match their expectation.
- Given vegan's simulated tables (the hook), z and p equal `oecosimu()`'s
  at 1e-12; with ecodive's own draws, null means within 4 Monte Carlo SE
  of vegan's (at home).
- `identical()` for `cpus` 1, 2, 4 (all models); same `seed` identical,
  different seed different; item 72's `mpd_ses()` results unchanged after
  the swaps move to `src/null_models.c`.
- Edge cases: n = 2 or D = 2; one sample or one feature (error: no pairs
  in that dimension; ✱ or vegan's value); an all-ones table (no swap
  possible: warning and the observed table, as item 72's nested case);
  unknown `null_model` (error listing them); `weighted = TRUE` before
  phase 2 (error).
- Smoke: `nodf()` and `nodf_test(n_draws = 9)`.


## Docs

One Rd page for `nodf()` and `weighted_nodf()`, one for `nodf_test()`:
what nestedness means (and doesn't: a nested table is also explained by
sampling effort, so test with null models and compare with Baselga's
partition, `beta_partition()`); rows versus columns in a microbiome table
(sample nestedness = richer samples contain poorer ones; feature
nestedness = rare taxa occur where common ones do); `order`; which null
model answers which question (Ulrich & Gotelli 2007; Ulrich et al. 2009);
the 0–100 scale; "Differences from vegan" (independent chains, ecodive's
RNG, co-occurring pairs only). pkgdown: a "Nestedness" subtitle under
Community Assembly (or Beta Diversity, near `beta_partition`). NEWS.
parameter_names.md: `order`, and the new `null_model` values.


## Open questions

1. **Ask the user:** `nodf_test()`'s default `null_model`: `curveball`
   (recommended: both margins fixed, conservative, MIT port), `r0` (as
   EMP), or `quasiswap`?
2. **Ask the user:** default `alternative = 'greater'` (recommended) or
   vegan's `'two.sided'`?
3. **Ask the user:** a `plot()` of the sorted incidence matrix for
   `nodf()` (vegan has one)?
4. **Ask the user:** offer vegan's `wbinary` (ties count as nested in
   WNODF)?
5. **Ask the user:** build first only NODF + its test (recommended:
   that is what microbiome papers use), with WNODF's quantitative nulls as
   phase 2 and temperature later?


## Later

- **Nestedness temperature** (`nestedness_temperature()`): port BiMat's
  `NestednessNTC.m` (BSD-2; read it in full first and check it doesn't say
  it was adapted from BINMATNEST's code), with the packing search seeded
  by PCG so results are deterministic; compare with vegan's
  `nestedtemp()` statistically (vegan says implementations differ).
- **NODFc** (Song et al. 2017): NODF relative to the maximum for the
  table's size and fill (maxnodf, MIT, archived from CRAN).
- Other indices users meet in vegan: checkerboard units (C score;
  Stone & Roberts 1990), discrepancy (Brualdi & Sanderson 1999), N0.
- Per-pair nestedness (Ladau's pairwise NODF between two samples) as a
  beta metric, beside Baselga's components.


## References

- Almeida-Neto, M., Guimarães, P., Guimarães, P. R., Loyola, R. D., &
  Ulrich, W. (2008). A consistent metric for nestedness analysis in
  ecological systems: reconciling concept and measurement. *Oikos*, 117,
  1227–1239. doi:10.1111/j.0030-1299.2008.16644.x
- Almeida-Neto, M., & Ulrich, W. (2011). A straightforward computational
  approach for measuring nestedness using quantitative matrices.
  *Environmental Modelling & Software*, 26, 173–178.
  doi:10.1016/j.envsoft.2010.08.003
- Atmar, W., & Patterson, B. D. (1993). The measure of order and disorder
  in the distribution of species in fragmented habitat. *Oecologia*, 96,
  373–382. doi:10.1007/BF00317508
- Beckett, S. J., Boulton, C. A., & Williams, H. T. P. (2014). FALCON: a
  software package for analysis of nestedness in bipartite networks.
  *F1000Research*, 3, 185. doi:10.12688/f1000research.4831.1
- Brualdi, R. A., & Sanderson, J. G. (1999). Nested species subsets, gaps,
  and discrepancy. *Oecologia*, 119, 256–264. doi:10.1007/s004420050784
- Flores, C. O., Poisot, T., Valverde, S., & Weitz, J. S. (2016). BiMat: a
  MATLAB package to facilitate the analysis of bipartite networks.
  *Methods in Ecology and Evolution*, 7, 127–132.
  doi:10.1111/2041-210X.12458
- Gotelli, N. J., & Entsminger, G. L. (2001). Swap and fill algorithms in
  null model analysis: rethinking the knight's tour. *Oecologia*, 129,
  281–291. doi:10.1007/s004420100717
- Jonsson, B. G. (2001). A null model for randomization tests of
  nestedness in species assemblages. *Oecologia*, 127, 309–313.
- Miklós, I., & Podani, J. (2004). Randomization of presence-absence
  matrices: comments and new algorithms. *Ecology*, 85, 86–92.
  doi:10.1890/03-0101
- Patterson, B. D., & Atmar, W. (1986). Nested subsets and the structure
  of insular mammalian faunas and archipelagos. *Biological Journal of the
  Linnean Society*, 28, 65–82.
- Rodríguez-Gironés, M. A., & Santamaría, L. (2006). A new algorithm to
  calculate the nestedness temperature of presence-absence matrices.
  *Journal of Biogeography*, 33, 924–935.
  doi:10.1111/j.1365-2699.2006.01444.x
- Song, C., Rohr, R. P., & Saavedra, S. (2017). Why are some
  plant-pollinator networks more nested than others? *Journal of Animal
  Ecology*, 86, 1417–1424.
- Strona, G., Nappo, D., Boccacci, F., Fattorini, S., & San-Miguel-Ayanz,
  J. (2014). A fast and unbiased procedure to randomize ecological binary
  matrices with fixed row and column totals. *Nature Communications*, 5,
  4114. doi:10.1038/ncomms5114
- Thompson, L. R., Sanders, J. G., McDonald, D., et al. (2017). A
  communal catalogue reveals Earth's multiscale microbial diversity.
  *Nature*, 551, 457–463. doi:10.1038/nature24621
- Ulrich, W., & Gotelli, N. J. (2007). Null model analysis of species
  nestedness patterns. *Ecology*, 88, 1824–1831. doi:10.1890/06-1208.1
- Ulrich, W., Almeida-Neto, M., & Gotelli, N. J. (2009). A consumer's
  guide to nestedness analysis. *Oikos*, 118, 3–17.
  doi:10.1111/j.1600-0706.2008.17053.x
- Wright, D. H., Patterson, B. D., Mikkelson, G. M., Cutler, A., &
  Atmar, W. (1998). A comparative analysis of nested subset patterns of
  species composition. *Oecologia*, 113, 1–20. doi:10.1007/s004420050348


## Decisions made while implementing

Answers from the user (one round of questions, 2026-11-30):

- **Default `null_model`: `curveball`.** **Default `alternative`:
  `'greater'`.**
- **`plot()` of `nodf()`: yes.** The result is the named vector with class
  `ecodive_nodf`; `plot()` draws the packed table (`graphics::image()`,
  presences dark, WNODF shaded by log value).
- **`wbinary`: offered**, as `weighted_nodf(wbinary =)` and
  `nodf_test(wbinary =)` (vegan's meaning: x_a >= x_b counts).
- **Scope: WNODF's null models now too** (not phase 2): positions from the
  binary model, then the observed non-zero values dealt onto the presences
  freely (`r00`, `curveball`, `quasiswap`, the swaps), within samples (`r0`,
  `r1`, `r2`) or within features (`c0`). vegan's `r00_samp`, `r0_samp`,
  `c0_samp` and `swsh_samp` are accepted as names, and match vegan's given
  its tables.
- **Two-sided p: vegan's.** Found from `oecosimu()`'s outputs (40 seeds × 3
  statistics, difference 0): min(1, (2 min(n_ge, n_le) + 1) / (n + 1)), not
  twice the one-sided p. One-sided: (n_ge + 1) / (n + 1), (n_le + 1) /
  (n + 1).
- **One sample or one feature: vegan's formula.** vegan's `nestednodf()`
  errors ("incorrect number of dimensions") on a one-row table, so there is
  no value to match; ecodive gives `NA` for the part with no pairs and NODF
  from the other part (no warning), and `NA` for a 1 x 1 table.
- **pkgdown:** a "Nestedness" subtitle under Community Assembly; README's
  Community assembly row.

Black-box findings (vegan 2.7-8's outputs and Rd files only):

- ✱1 **Empty rows and columns** stay in the pair counts' denominators
  (n(n − 1)/2 over all rows) and score 0. FALCON gives NaN for them (0/0);
  `nestedness_calculator` refuses them.
- ✱2 Scale 0–100 (vegan, FALCON); `nestedness_calculator` 0–1 (checked:
  ecodive / 100 equals it to 1e-14).
- ✱3 **`order = TRUE` is order-free** for NODF and WNODF (vegan's results on
  a permuted table differ by 0), so ecodive scores every pair with unequal
  fills, larger fill first, without sorting; the sort (fill, then total for
  WNODF, ties in the table's order, as R's `order()`) is kept only for the
  plot.
- ✱4 **r1 / r2** keep each row's richness and draw columns one at a time
  with probability ∝ frequency (or its square), as `sample(prob =)`:
  implemented with a Fenwick tree of integer weights (exact), each draw
  O(log D). Each feature's mean frequency over 4,000 tables matches vegan's
  within 4.5 SE (tested).
- ✱5 two-sided p: above. Also: vegan's `z` is 0 when every null value is
  equal; ecodive's is `NA` (perm_z()'s rule), documented.
- `fill` is the share of non-zero cells (vegan's `fill`); `statistic` names
  `N.columns`, `N.rows`, `NODF` map to `nodf_features`, `nodf_samples`,
  `nodf`.
- **vegan's `quasiswap` rule**, which its docs only describe ("inspects
  random 2 by 2 matrices and performs a quasiswap on them ... can reduce
  numbers above one to ones"), settled as item 82 settled
  `quasiswap_count`: for 8 tiny tables (3 x 3 to 4 x 4) whose every
  integer table with the margins can be enumerated, the exact absorption
  probabilities of candidate rules, started from r2dtable's exact law,
  against the frequencies of vegan's final tables (10^5–2 × 10^5 each).
  Accepted: a uniformly random 2 x 2 submatrix; one unit moves from a
  diagonal (a, d) to the other when a + d − b − c ≥ 2 (the sum of squares
  doesn't rise, so ordinary swaps are made too); stop when every cell is 0
  or 1 (χ² 41.1 / 33 df and 13.5 / 7 on the two largest tables). Rejected:
  only strictly SS-lowering moves (χ² 134 / 23, 178 / 33; can also get
  stuck), "min(a, d) > max(b, c)" (45.3 / 33, 20.2 / 7), and any move with
  a, d ≥ 1 and a value above 1 (73.9 / 33). ecodive's implementation then
  matches the exact law (χ² 69.4 on 81 df over all 8 tables; tested on two).
  It isn't uniform over the tables with the margins (vegan's isn't either).
- **quasiswap's stalls and the greedy fallback.** On a realistic large table
  (500 x 4,670, 142,581 presences, a feature in 495 of 500 samples), the
  exact rule took about 6 s per table on average, and 9 of 99 tables ran
  past the give-up limit (1.17 × 10^8 proposals without progress): the last
  counts above 1 sit in nearly full features, where a lowering move needs
  one of a few rare cell pairs, while ordinary swaps go on. vegan's own
  `simulate(nullmodel(x, 'quasiswap'), 1)` on that table had not finished
  one table after about 13 min (it inspects random submatrices, almost all
  empty at 6% fill), when the benchmark was stopped.
  So after 100 × (presences) proposals in a row (at least 10^5) without
  lowering the excess, the rest of that table's proposals take P from the
  cells above 1 (vegan's `greedyqswap` idea), and `n_greedy` reports how
  many tables did. The law is untouched until then: it never triggers on
  the tests' tables (tested; the exact-law and vegan comparisons are made
  without it), and forced from the first step it still gives binary tables
  with both margins (tested). On the large table, 23 of 30 tables reached
  it, each table then took about 3.4 s, and the null mean of NODF (13.768,
  sd 0.041, 40 tables) agreed with curveball's (13.762, sd 0.030). The docs
  recommend curveball for large tables.
- The independent swap isn't uniform either (Miklós & Podani 2004; seen on
  a 3 x 3 table), but its null means match vegan's `swap`; the trial swap
  and curveball are uniform (tested by χ² on a tiny table).

My own calls:

- **Co-occurring pairs by dominance counts.** For each row b, S_b = Σ over
  its columns of #{rows a in the column that beat b} (larger fill; with
  `order = FALSE` also earlier; WNODF also a larger value, or not smaller
  with `wbinary`), so Σ_a k_ab = S_b and the rows' numerator is 100 Σ S_b /
  F_b. Per column: a sort and a sweep (NODF `order = TRUE`: a binary
  search over sorted fills; `order = FALSE`: a Fenwick tree over fills;
  WNODF `order = TRUE`: groups of equal fill and a Fenwick tree over value
  ranks), brute force for lines under 24 entries and for WNODF with
  `order = FALSE` (three conditions). O(nnz log n) per table instead of
  the plan's O(Σ K_j²); the counts are integers, so the sums are exact.
  Matches vegan to 7.3e-16 on 300 random tables × every setting.
- **`nodf()` and `weighted_nodf()` take no `cpus`**: one table costs
  0.06 s for 500 × 4,670 with 142,581 presences, single-threaded.
- **Defaults of `n_swaps`** (`NULL`), from a mixing study (null mean and sd
  of NODF over 999 tables against long runs, on 60 x 357, 200 x 278 and
  400 x 1,398 tables): curveball 20 n trades (FALCON's 5 n was 5–28 SE short
  of the converged mean), independent swap 10 × fill successful swaps (2 ×
  fill was 2.6–3.7 SE short), trial swap 1,000 × fill attempts (500 × was
  3.3 SE short), each at least 1,000.
- **Shared code** (`src/null_models.c`): `bnull_t`, `bnull_ws_t`,
  `bnull_init()`, `bnull_ws_init()`, `bnull_draw()` (presences into
  row / column arrays) for the nine models; `CNULL_QUASISWAP_BIN`, the
  binary quasiswap on item 82's r2dtable and non-zero-cell list; item 72's
  `swap_attempt()`, `draw_k()` and nested check moved there as
  `null_swap_attempt()` (values optional), `null_draw_k()` and
  `null_all_nested()`. `mpd_ses()`, `mntd_ses()`, `beta_nti()` and
  `niche_breadth_test()` give identical results before and after (30
  results compared with `identical()`), and their test files pass unchanged.
- **Streams:** draw r uses PCG stream r of `seed` for its positions and
  stream 2^62 + r for WNODF's value shuffle. Threads claim draws one at a
  time; each writes its three statistics into its own slot.
- **Nested tables:** when no other table has both margins (the plan's
  all-ones case, detected in O(nnz) by `null_all_nested()`), the four
  margin-keeping models warn and return the observed table; z is then `NA`
  and p 1.
- **Ties** with the observed value: within a relative 1e-12 (item 72's rule).
- **`null_tables` hook** (`nodf_test_core()`), item 72's pattern; vegan's
  tables are recorded in the fixture script through the statistic function
  `oecosimu()` calls (so sequential models' burnin and thinning need no
  re-implementation). Given them, z, null means and p for all three
  alternatives equal `oecosimu()`'s for all 13 models (and `order =
  FALSE`, `wbinary`).
- **Result names:** `statistic = c(nodf =)` for WNODF too (the title says
  "Weighted Nestedness (WNODF)"); `null_mean`, `null_sd` added beside the
  core fields; the parts' null values are attribute `parts_perm`.
  `permutation` reads "<model> null tables" for `print()`.
- **`vegan::nestednodf()`'s `dune` and `sipoo`** are stored in the fixture
  (as earlier fixtures store `dune`).


## Outcome (from the implementing session's final report)

- **Commits:** `d7c7cdb9` (the implementation, on top of items 84, 88 and
  89; the only conflict while bringing it onto `main` was `inst/COPYRIGHTS`,
  both stanzas kept), then this bookkeeping commit.
- **Exports:** `nodf()`, `weighted_nodf()` (class `ecodive_nodf`, with
  `print()` and `plot()` of the packed table), `nodf_test()` (an
  `ecodive_test` with `test_details()` and `plot()`). Files:
  `R/nestedness.r`, `src/nestedness.c`, the binary null models in
  `src/null_models.c`, `tests/full/test-nestedness.r` (1,669 results),
  `data-raw/expected/nestedness.r` and `.py`, and a 53 KB `.rds`.
- **Tests:** 670 in the CRAN suite and 53,713 in the full suite on the
  merged tree, all OK (baseline 659 / 48,533 before items 84, 88, 89 and
  90). `R CMD check --no-manual --ignore-vignettes`: 1 NOTE (installed size,
  pre-existing). `src/nestedness.c`, the new code of `src/null_models.c` and
  `R/nestedness.r` fully covered outside `nocov` lines; -O2 and
  `_FORTIFY_SOURCE` builds without warnings in the new code.
- **References** (largest differences): vegan's `nestednodf()` on seven
  tables × both orders × NODF / WNODF / `wbinary`, and on 300 random tables
  × every setting: 7.3e-16 relative (tests use 1e-12); FALCON's `NODF()` and
  `WNODF()` (given order) ≤ 1e-12; nestedness_calculator's NODF / 100 ≤
  1e-14. Given `oecosimu()`'s own null tables, ecodive's statistics, null
  means and z equal vegan's to 1e-12 and the p-values of all three
  alternatives exactly, for r00, r0, r1, r2, c0, curveball, quasiswap,
  swap, tswap (NODF), r00_samp, r0_samp, c0_samp, swsh_samp (WNODF, with
  and without `wbinary`) and `order = FALSE`. With ecodive's own draws, the
  null means of all three statistics are within 4.5 Monte Carlo SE of
  vegan's (999 tables each, sequential models thinned) and the sds within
  20%; r1 / r2 feature frequencies within 4.5 SE of vegan's over 4,000
  tables; quasiswap's final tables follow the exact law (χ² 69.4 / 81 df
  over 8 tables).
- **Speed:** `nodf()` of 500 × 4,670 (142,581 presences) 0.06 s, vegan's
  `nestednodf()` 59 s (WNODF: 124 s). 999 null tables of that table:
  curveball 78 s on 1 thread, 25 s on 4; r0 and r00 31 s / 9–10 s;
  quasiswap about 3.4 s per table with the greedy fallback (vegan had not
  finished one table in about 13 min). On 100 × 718 (5,488 presences), 999
  tables: curveball 2.8 s / 0.8 s (vegan's `oecosimu()`: about 11 min),
  quasiswap 14 s / 4 s (vegan about 93 min), r0 0.6 s / 0.2 s (vegan about
  11 min).
- **For later:** nestedness temperature and NODFc (the plan's "Later");
  WNODF with `order = FALSE` counts each feature's (sample's) pairs by brute
  force (three conditions), O(Σ fill²) rather than O(nnz log n);
  quasiswap's greedy fallback is reached on large tables with nearly full
  features (23 of 30 tables of the 500 × 4,670 example), where curveball is
  the better choice.
