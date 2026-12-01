# `edger()` (quasi-likelihood F-tests), later `edger_lrt()`, `edger_exact()`; `limma_voom()` and `limma()`

**Priority:** 87 (`limma_voom()`, `limma()`) and 93 (`edger()`) (added 2026-11-28). **Tier:** **clean room** throughout.
edgeR and limma are GPL, there is no permissively licensed port, and the
one piece of edgeR's pipeline already planned elsewhere (item 99's
dispersion estimation for ComBat-seq) is clean room too. Read
[README.md](README.md), [da_test.md](da_test.md),
[normalization_factors.md](normalization_factors.md) (item 76: TMM),
[batch_correction.md](batch_correction.md) (item 99: edgeR's dispersions
and `glmFit()` for `batch_combat_seq()`), [deseq2.md](deseq2.md) (item 84:
R's `lowess()`, NB GLMs) and [metagenomeseq.md](metagenomeseq.md) (shares
the empirical-Bayes code) first.

References checked 2026-11-28:

| Reference | Licence (how verified) | Use |
|:----------|:-----------------------|:----|
| **edgeR 5.0.0** (Bioconductor 3.24, released 2026-11-25) | **GPL (>= 2)** (`DESCRIPTION`) | **output-only.** Only `DESCRIPTION`, `man/*.Rd`, the User's Guide (`inst/doc/edgeRUsersGuide.pdf` / `.Rnw`) and NEWS were extracted from the tarball and read; never `R/` or `src/` |
| **limma 4.0.0** (Bioconductor 3.24) | **GPL (>= 2)** (`DESCRIPTION`) | output-only; `man/*.Rd`, the User's Guide and NEWS read (`squeezeVar.Rd`, `fitfdist.Rd`, `ebayes.Rd`, `voom.Rd`, `lmFit.Rd`, `chooseLowessSpan.Rd`, `trigammainverse.Rd`) |
| statmod (`logmdigamma()`, used by limma's `fitFDist()`; NEWS) | GPL-2 \| GPL-3 (CRAN) | output-only |
| QuasiSeq 1.0-11-0 (an alternative implementation of Lund et al. 2012, named in `glmQLFit.Rd`) | GPL (>= 2) (CRAN) | not used |
| inmoose 0.9.1 (Python: edgeR, limma, ComBat ports) | **GPL-3.0-or-later** (PyPI `license_expression`) | not used (batch_correction.md found the same) |
| pyedger 0.2.3 (Python, "pure-Python port of Bioconductor edgeR", omicverse) | **LGPL-3.0-or-later** (PyPI `license`), and a port of GPL code | not used |
| pylimma 0.3.0 (Python, "Python port of R limma") | **GPL-3.0-or-later** (PyPI classifier) | not used; its docs describe `fit_f_dist_unequal_df1` but are derived from limma's source, so don't rely on them |
| edgepy 0.1.33.dev0 (PyPI, 2019) | licence string "LICENSE.txt" but **no licence file** in the sdist (`PKG-INFO` "License: LICENSE.txt"): all rights reserved | not used |
| conorm 1.2.0 (PyPI; TMM, GeTMM) | no licence on PyPI; its GitLab repo's files could not be read | not used |
| rnanorm 2.3.0 (Python, Genialis; TMM, UQ) | **Apache-2.0** (`LICENSE`, PyPI classifier) | **provenance trap**: its TMM docstring says "This implementation is based on edgeR's" and a code comment says it follows what "edgeR implementation" does, so it was written from edgeR's GPL source. Not a port source without the user's OK (the same question deseq2.md asks about PyDESeq2); item 76's TMM stays clean room. **Tell the user** |
| R's `lowess()`, `approxfun()`, `pf()`, `pt()`, `optimize()` | R is GPL | output-only (`lowess()` written clean room by item 84); Rmath distribution functions called from R or on the main thread, as elsewhere in ecodive |

No permissive port exists, so every piece below is written from the Rd
pages, the User's Guides and the papers, then matched to edgeR's and
limma's outputs on designed inputs. Where those don't settle a detail, it
is marked ✱ and settled from outputs (recorded in this plan when
implemented).


## What it is

**edgeR** (Robinson, McCarthy & Smyth 2010) fits a negative binomial (NB)
GLM per feature with TMM-normalized library sizes as offsets and shares
information between features to estimate dispersions. Its authors now
recommend the **quasi-likelihood (QL) pipeline**, `glmQLFit()` +
`glmQLFTest()` (Lund et al. 2012; Lun, Chen & Smyth 2016; Chen, Lun &
Smyth 2016), over the exact test (`exactTest()`) and the likelihood-ratio
test (`glmLRT()`): a global NB dispersion captures the mean-variance
trend, and a per-feature **quasi-dispersion**, moderated by limma's
empirical Bayes (`squeezeVar()`), captures feature-specific variability;
tests are quasi-F tests on the posterior df. **edgeR v4** (Chen, Chen,
Lun, Baldoni & Smyth 2025; `legacy = FALSE`, the default since edgeR
4.2.0) changed the QL pipeline: the NB dispersion is one common value
estimated from the most highly expressed features (no `estimateDisp()`),
and the residual deviances and df are **bias-adjusted** per observation so
that quasi-dispersions stay unbiased for small counts, with limma's new
`fitFDistUnequalDF1()` estimating the prior from the resulting fractional,
unequal df.

**limma-voom** (Law, Chen, Shi & Smyth 2014) converts counts to log-CPM,
estimates the mean-variance trend with a lowess curve, turns it into a
precision weight per observation, and fits weighted linear models with
limma's empirical Bayes moderated t-tests (Smyth 2004). It shares TMM
library sizes and the empirical Bayes code with edgeR, and microbiome
benchmarks include it. Plain **limma** (moderated t on a normalized,
transformed table: Wirbel et al. 2024's "limma") is the same code without
the weights.

**Demand** (retrieved 2026-11-28). Most edgeR and limma citations are
RNA-seq, so the microbiome mentions decide:

| Paper | OpenAlex citations 2022–26 (all fields) | |
|:------|----------------------------------------:|:-|
| Robinson, McCarthy & Smyth (2010), edgeR | 20,973 (4,432 / 4,141 / 4,176 / 4,194 / 4,030) | `cites:W2114104545` |
| McCarthy, Chen & Smyth (2012), GLMs, Cox-Reid | 2,144 | `W2130116522` |
| Chen, Lun & Smyth (2016), F1000 QL pipeline | 1,221 | `W2466314544` |
| Lun, Chen & Smyth (2016), "It's DE-licious" | 208 | `W2429188508` |
| Lund et al. (2012), QL with shrunken dispersions | 116 | `W1490261451` |
| Chen et al. (2025), edgeR v4 | 1,132 (36 / 334 / 761 in 2024–26) | `W4406778273` |
| Law et al. (2014), voom | 3,304 | `W2137526110` |
| Ritchie et al. (2015), limma | 26,266 | `W2146512944` |
| Smyth (2004), empirical Bayes | 1,597 | `W2081098333` |

Europe PMC full-text mentions 2022–26:

- `(edgeR) AND (microbiome OR microbiota) AND PUB_YEAR:[2022 TO 2026]`:
  **2,790**; with `AND ("differential abundance" OR "differentially
  abundant")`: **894**; with `AND ("16S rRNA" OR metagenomic OR
  amplicon)`: 1,497. Many of the 2,790 are host RNA-seq in microbiome
  papers; 894 is the closer count of edgeR used for DA.
- `(glmQLFit OR "quasi-likelihood F-test" OR glmQLFTest) AND (microbiome
  OR microbiota) AND PUB_YEAR:[2022 TO 2026]`: 130 (most DA papers don't
  name the test).
- `(voom OR "limma-voom" OR "limma voom") AND (microbiome OR microbiota)
  AND PUB_YEAR:[2022 TO 2026]`: **543** (210 with the DA phrase).
- `(limma) AND (microbiome OR microbiota) AND PUB_YEAR:[2022 TO 2026]`:
  3,262 (dominated by host transcriptomics).
- For scale: DESeq2 10,375, MaAsLin 2 2,327, metagenomeSeq 816 (same
  query form).

**Benchmark standing (for the docs).** The benchmarks are unfavourable to
edgeR, and mixed for limma-voom:

- **edgeR.** Nearing et al. (2022; `exactTest()`, RLE): many significant
  features, high false positives under random labels on filtered data
  (0.7–27.9%), the least consistency across studies; they recommend
  avoiding it. Hawinkel et al. (2019): did not control FDR, worse with
  sample size. Weiss et al. (2017; `exactTest()`): an extremely large
  number of significant OTUs on real data, FDR above 0.05 for larger
  groups. Yang & Chen (2022; GMPR or TMM): could not control FDR
  (above 20%), among the worst on shuffled real data. **Pelto et al.
  (2025) ran the QL pipeline** (TMM, `glmQLFit()` + `glmQLFTest()`, per
  their code): the most sensitive method but among the most inconsistent,
  with 18.4% of raw p-values below 0.05 under permuted labels. Wirbel et
  al. (2024; `exactTest()`): among the RNA-seq methods that "perform
  poorly". So the QL test **does not fix** edgeR's FDR inflation on
  microbiome data.
- **limma-voom.** Nearing et al. (2022; TMM and TMMwsp): called the most
  significant features on unfiltered data (up to 99% of features in some
  datasets) and had high FDR under random labels in 5 of 8 unfiltered
  datasets, but behaved after a 10% prevalence filter; voom (TMM) was the
  second most consistent tool across studies. Hawinkel et al. (2019):
  controlled FDR in their non-parametric simulations, not in all
  parametric ones. Weiss et al. (2017): higher type I error than fitZIG
  with uneven library sizes. Pelto et al. (2025): tolerable conflict,
  70% replication. Mallick et al. (2021): good type I error in permutation
  tests.
- **Plain limma** (moderated t on a transformed table): Wirbel et al.
  (2024) found it among the few methods with proper FDR control, beside
  the classical tests (linear models, Wilcoxon, t-test) and fastANCOM.

The docs carry a warning as `lefse()`'s and `deseq2()`'s do (below), and
point to `da_sensitivity()` and the plain tests.


## Names

- **`edger()`**: the package's name in lowercase (rule 1), as
  `deseq2()`, `ancombc()`, `maaslin3()`; it runs edgeR's recommended QL
  pipeline. **`edger_lrt()`** and **`edger_exact()`** (rule 2:
  `<base>_<modifier>`) are the later phases: edgeR has a function per
  test (`glmQLFTest()`, `glmLRT()`, `exactTest()`), with different
  dispersion estimation behind each, so they are named variants, one
  function each (README), not a `test` argument. (deseq2.md uses
  `test = 'wald' / 'lrt'` because DESeq2 itself does: `DESeq(test = )`.)
- **`limma_voom()`**: the method as papers name it ("limma-voom"); a
  variant of `limma()` (rule 2). Not `voom()`: `limma::voom()` returns
  precision weights (an `EList`), not test results, so reusing its name for
  a different thing is what rule 6 warns against.
- **`limma()`**: lmFit + eBayes on a normalized table (rule 1: the
  package name lowercased; limma exports no `limma()`).
- **`DA_TESTS` rows:**

  | id | name | design | effect | base | zero_free_ok | signed | extra aliases (letters only) |
  |:---|:-----|:-------|:-------|:-----|:-------------|:-------|:-----------------------------|
  | `edger` | edgeR | formula | `log2_fc` | 2 | FALSE | TRUE | `edgerql`, `edgerquasilikelihood` |
  | `edger_lrt` (later) | edgeR likelihood-ratio test | formula | `log2_fc` | 2 | FALSE | TRUE | `glmlrt` |
  | `edger_exact` (later) | edgeR exact test | groups | `log2_fc` | 2 | FALSE | TRUE | `exacttest` |
  | `limma_voom` | limma-voom | formula | `log2_fc` | 2 | FALSE | TRUE | `voom` |
  | `limma` | limma | formula | `estimate` | norm | TRUE | TRUE | `moderatedttest` |

  `zero_free_ok = FALSE` for the count methods (they need counts and
  library sizes). Check every alias with README's snippet (`voom` and
  `glmlrt` are in no registry today). `match_da_test('edgeR')` is exact.
- Arguments clear `da_test()`'s rule (`filter`, `robust`,
  `abundance_trend`, `span`, `contrast` are not prefixes of `counts`,
  `method`, `groups`, `data`, `formula`).
- "Same names in other packages": none export `edger`, `limma_voom` or
  `limma` (limma is a package name, not a function).


## Design

### `edger()` signature

```r
edger(counts, formula = NULL, data = NULL, groups = NULL, contrast = NULL,
      margin = 1L, norm = 'tmm', filter = TRUE, robust = FALSE,
      abundance_trend = TRUE, alpha = 0.05, p_adjust = 'BH',
      cpus = n_cpus())
```

- Model convention of [da_test.md](da_test.md); design from
  `da_design()` (treatment contrasts, as `model.matrix()` gives edgeR).
  `contrast = NULL`: one row per feature × non-intercept design column,
  each its own 1-df quasi-F test (edgeR tests one `coef` per call; looping
  over them is what users do). `contrast = c(treatment, reference)`: one
  row per feature for that comparison of `groups`'s levels (edgeR's
  `contrast` vector).
- **`norm`**: the library-size normalization, by name: `'tmm'` (default:
  edgeR's `normLibSizes(method = "TMM")`, item 76's clean-room TMM:
  offsets \eqn{\log(N_i f_i)}), `'none'` (\eqn{\log N_i}), or another
  size-factor norm of `size_factors()` (`'rle'`, `'rle_poscounts'`,
  `'css'`, `'gmpr'`), whose factors become offsets \eqn{\log d_i} (the
  edgeR User's Guide shows external normalizations entering as offsets).
  edgeR's `TMMwsp` (what Nearing et al. ran for voom) is not planned (item
  76: the manual's description is too thin for clean-room work).
- **`filter`**: `TRUE` runs `filterByExpr()` with its defaults first
  (below); filtered features get `NA` rows with a flag. edgeR leaves
  filtering to the user, but every edgeR workflow (the User's Guide, Chen
  et al. 2016) calls it, and Nearing et al. show edgeR's and voom's
  results depend heavily on filtering. **Ask the user** (default `TRUE`
  proposed; it is "independent filtering", using the design only for the
  smallest group size).
- `robust`, `abundance_trend`: `glmQLFit()`'s `robust` and
  `abundance.trend` (snake case).
- `alpha`, `p_adjust`: edgeR's `topTags()` uses BH and `decideTests()`
  `p.value = 0.05`. ecodive's DA convention is `'holm'`; **ask the user**
  (BH proposed for the reference's defaults, as deseq2.md does).
- **Input:** non-negative counts; non-integers allowed (edgeR's continuous
  NB generalization handles fractional counts); NA an error.

### `edger()` algorithm: edgeR v4 QL pipeline (`legacy = FALSE`)

Notation: \eqn{y_{gi}} counts of feature \eqn{g} in sample \eqn{i}, design
\eqn{X} (\eqn{n \times p}), offsets \eqn{o_i}, NB variance \eqn{\mu +
\phi\mu^2}.

1. **Filter** (`filterByExpr()`, from its Rd; defaults `min.count = 10`,
   `min.total.count = 15`, `large.n = 10`, `min.prop = 0.7`,
   `max.n.samples = 40`): `CPM.cutoff = min.count / median(lib.size) *
   1e6`; `MinSampleSize` = the minimum inverse leverage, \eqn{\min_i
   1/h_{ii}} with \eqn{h} the hat values of \eqn{X} (the smallest group
   size for a one-way design); if it exceeds `large.n`, use \eqn{k =
   \min(\text{large.n} + (\text{MinSampleSize} - \text{large.n})
   \cdot \text{min.prop}, \text{max.n.samples})}; keep features with
   CPM \eqn{\ge} cutoff in at least \eqn{k} samples **and** a total count
   \eqn{\ge} `min.total.count`. ✱ Settle from outputs: the tolerance in
   both comparisons, any rounding of `MinSampleSize`, and which library
   sizes it uses before normalization (the Rd: `colSums(y)` for a matrix).
   As in the User's Guide (`keep.lib.sizes = FALSE`), library sizes are
   then recomputed over the kept features, and TMM runs on the kept
   features.
2. **Average log-CPM** (`aveLogCPM()`, Rd and `addPriorCount.Rd`): a
   prior count of 2 scaled by library size (\eqn{2 L_i / \bar L}) added to
   each count, library sizes augmented to match ✱, an NB one-group MLE of
   the mean with dispersion 0.05 (`mglmOneGroup`), returned as log2 CPM.
   Item 99's `glmFit()` one-group path does the fitting.
3. **Common NB dispersion** from the top features by AveLogCPM
   (`glmQLFit.Rd`): \eqn{m = \min(\lceil sG \rceil, 10000)} features,
   \eqn{s = } `chooseLowessSpan(G * sqrt(n - p), small.n = 20, min.span =
   0.02)` = \eqn{0.02 + 0.98 (20 / (G\sqrt{n-p}))^{1/3}} (1 when
   \eqn{G\sqrt{n-p} \le 20}; `chooseLowessSpan.Rd`); \eqn{\phi} = their
   common dispersion, **capped at 4**. ✱ Confirm from outputs that "common
   dispersion" means `estimateGLMCommonDisp()`'s Cox-Reid APL maximum over
   those features (item 99 writes it), and how ties in AveLogCPM at the
   cutoff are broken.
4. **NB GLM fit** (`glmFit()`, item 99): per feature, \eqn{\log\mu_{gi} =
   x_i^\top\beta_g + o_i}, Fisher scoring (one-way layouts) or
   Levenberg-damped Fisher scoring, `prior.count = 0.125` for the reported
   log fold changes (the shrunk `coefficients`; the test uses the
   unshrunk fit ✱). Leverages \eqn{h_{gi}} of the final working weights.
5. **Bias-adjusted deviances and df** (edgeR v4; NEWS 4.0.0, `glmQLFit.Rd`,
   Chen et al. 2025): each unit deviance \eqn{d_{gi} = 2[y\log(y/\mu) -
   (y + 1/\phi)\log((1 + \phi y)/(1 + \phi\mu))]} is treated as a scaled
   chi-square \eqn{s_{gi}\chi^2_{k_{gi}}} whose mean and variance match the
   exact first two moments of the NB unit deviance at \eqn{(\mu_{gi},
   \phi)}: \eqn{k = 2E[d]^2/\mathrm{Var}[d]}, \eqn{s = \mathrm{Var}[d] /
   (2E[d])}; the adjusted deviance is \eqn{D^{adj}_g = \sum_i d_{gi} /
   s_{gi}} ✱ and the adjusted residual df \eqn{\nu_g = \sum_i k_{gi}
   (\ldots h_{gi} \ldots)} ✱. **The published descriptions stop at this
   principle.** Settle the exact rules from outputs: `glmQLFit(...,
   keep.unit.mat = TRUE)` returns `unit.deviance.adj`, `unit.df.adj`,
   `leverage`, `deviance.adj`, `df.residual.adj` and
   `working.dispersion`, so each unit's adjustment can be tabulated over a
   grid of \eqn{(\mu, \phi, h)} from designed inputs (single features,
   chosen offsets, one-way and two-covariate designs, \eqn{\phi} preset)
   and compared with candidate formulas (exact moments by summing the NB
   series to 1e-15, with and without leverage scaling). **Risk:** if
   edgeR uses an approximation (tables, asymptotic series) that outputs
   can't pin down to 1e-8, stop and ask the user (fallback: the legacy
   pipeline, below, or documented approximate agreement).
6. **Quasi-dispersions:** \eqn{s^2_g = D^{adj}_g / \nu_g}.
7. **Empirical Bayes** (`squeezeVar(s2, df = nu, covariate = AveLogCPM,
   robust)`; with unequal df, limma uses `fitFDistUnequalDF1()`): prior
   \eqn{s_0^2} (a trend in AveLogCPM when `abundance_trend`) and \eqn{d_0};
   posterior \eqn{\tilde s^2_g = (d_0 s_0^2 + \nu_g s^2_g)/(d_0 +
   \nu_g)}. See "Shared empirical Bayes" below.
8. **`average.ql.dispersion`** "used to scale the NB dispersion after
   estimating the quasi-dispersions" (`glmQLFit.Rd`): ✱ settle from
   outputs how it enters (whether \eqn{\phi} is rescaled and the GLMs
   refitted before testing, and whether \eqn{\tilde s^2} is divided by it).
9. **Quasi-F test** (`glmQLFTest()`): for each tested coefficient (or the
   contrast, by reparametrizing the design so it is one coefficient), the
   reduced model is refitted at the same dispersion; \eqn{F_g = (D^{red}_g
   - D_g) / (q\,\tilde s^2_g)} with \eqn{q = 1}, on \eqn{q} and \eqn{d_0 +
   \nu_g} df (✱ whether the numerator uses the ordinary or the adjusted
   deviance difference). Two-sided p from `pf()`; then `p_adjust` over
   the tested features (filtered ones left out).

**Legacy pipeline (not planned unless asked).** `glmQLFit(legacy = TRUE)`
needs `estimateDisp()`'s trended NB dispersions (trend method `"locfit"`
by default: locfit is GPL and its local likelihood fit is hard to match
clean room), the Lun & Smyth (2017) df adjustment for all-zero groups, and
`fitFDist()` with a spline trend. It reproduces edgeR before Bioconductor
3.18. Only a fallback if step 5 can't be matched.

### `edger_lrt()` and `edger_exact()` (later phases, only if worthwhile)

- **`edger_lrt()`**: `estimateDisp()` (common, trended and tagwise
  dispersions by weighted likelihood empirical Bayes, WLEB: the tagwise
  dispersion maximizes the gene's Cox-Reid APL plus `prior.df` times the
  local average APL, McCarthy et al. 2012, Chen et al. 2014) then
  `glmFit()` + `glmLRT()`: \eqn{LR = D^{red} - D}, \eqn{\chi^2_q}.
- **`edger_exact()`**: the classic pipeline that Nearing, Weiss and
  Wirbel ran: `estimateCommonDisp()` (conditional ML on pseudo-counts
  from `equalizeLibSizes()` / `q2qnbinom()`) and `estimateTagwiseDisp()`
  (WLEB with a moving-average trend), then `exactTest()` (Robinson &
  Smyth 2008: the conditional NB test of two groups given their sum, with
  doubled tail probability, "doubletail"). Two groups only (`design =
  'groups'`).
- **Effort:** high. WLEB, the trend estimators (locfit, moving average,
  bins) and qCML are each a clean-room project; benchmarks recommend
  against the exact test. **Recommendation: don't build unless users
  ask.** **Ask the user.**

### `limma_voom()` and `limma()`

```r
limma_voom(counts, formula = NULL, data = NULL, groups = NULL,
           contrast = NULL, margin = 1L, norm = 'tmm', filter = TRUE,
           span = NULL, alpha = 0.05, p_adjust = 'BH', cpus = n_cpus())
limma(counts, formula = NULL, data = NULL, groups = NULL, contrast = NULL,
      margin = 1L, norm = 'log', pseudocount = NULL, trend = FALSE,
      robust = FALSE, alpha = 0.05, p_adjust = 'BH', cpus = n_cpus())
```

**voom** (Law et al. 2014; `voom.Rd`):

1. Library sizes \eqn{L_i} (TMM-effective, as `edger()`), filtering as
   `edger()`.
2. \eqn{y_{gi} = \log_2\{(x_{gi} + 0.5)/(L_i + 1) \times 10^6\}}.
3. OLS per feature (`lmFit()`): \eqn{\hat\beta_g}, residual SD
   \eqn{s_g}, mean \eqn{\bar y_g}.
4. Trend: \eqn{sx_g = \bar y_g + \overline{\log_2(L + 1)} - \log_2
   10^6} (average log count), \eqn{sy_g = \sqrt{s_g}}; `lowess(sx, sy, f =
   span)`; features with zero counts in every sample left out ✱;
   `span = NULL` means `chooseLowessSpan(G, small.n = 50, min.span = 0.3,
   power = 1/3)` (limma 4's `adaptive.span = TRUE` default; Nearing et al.
   ran the older fixed 0.5: pass `span = 0.5`).
5. Weights: fitted log-counts \eqn{\hat\lambda_{gi} = x_i^\top\hat\beta_g
   + \log_2(L_i + 1) - \log_2 10^6}, predicted \eqn{\sqrt{s}} by linear
   interpolation of the lowess curve (constant beyond its ends, `approxfun(
   rule = 2)` ✱ ties), \eqn{w_{gi} = 1/\widehat{\sqrt{s}}^{\,4}}.
6. Weighted least squares per feature with \eqn{w_{gi}} (`lmFit(weights
   = )`): coefficients, \eqn{s^2_g}, unscaled SDs \eqn{u_{gj} =
   \sqrt{[(X^\top W_g X)^{-1}]_{jj}}}; df \eqn{n - p}.
7. **eBayes** (equal df, so limma uses the legacy `fitFDist()`):
   moderated \eqn{t_{gj} = \hat\beta_{gj} / (u_{gj}\tilde s_g)} on
   \eqn{\min(d_0 + d_g, \sum_g d_g)} df (`ebayes.Rd`); two-sided p;
   `p_adjust` per coefficient over features (topTable's BH).

**limma():** steps 6–7 on the `norm`-transformed table (any
`validate_norm()` choice; default `'log'`, log-TSS with ecodive's
pseudocount rule, which Wirbel found best for the linear tests), without
weights. `trend = TRUE` is limma-trend (a prior trend in the mean), which
needs `fitFDist()` with a covariate (a spline trend ✱) or, for limma 4
when `span` is set, `fitFDistUnequalDF1()`'s lowess trend; `robust = TRUE`
needs `fitFDistRobustly()` (Phipson et al. 2016: Winsorized moments and
per-feature shrunk df). Phase 1 of `limma()`: `trend = FALSE`, `robust =
FALSE`; the others as later steps.

Both reuse `src/feature_lm.c`: one QR for `limma()` and voom's step 3; a
QR of \eqn{W_g^{1/2}X} per feature for step 6 (weights differ by feature).

### Shared empirical Bayes (`src/ebayes.c`)

Written by whichever of `limma_voom()` / `limma()` and
[metagenomeseq.md](metagenomeseq.md)'s functions lands first; `edger()`
adds `fitFDistUnequalDF1()`.

- **`fitFDist()` (legacy; Smyth 2004 §6.2):** for variances \eqn{s^2_g}
  on \eqn{d_g} df, \eqn{e_g = \log s^2_g - \psi(d_g/2) + \log(d_g/2)},
  \eqn{\bar e} = mean; \eqn{\psi'(d_0/2) = \mathrm{mean}\{(e_g - \bar e)^2
  G/(G-1) - \psi'(d_g/2)\}}; if positive, \eqn{d_0 = 2\psi'^{-1}(\cdot)}
  and \eqn{s_0^2 = \exp(\bar e + \psi(d_0/2) - \log(d_0/2))}, else
  \eqn{d_0 = \infty}, \eqn{s_0^2 = \exp(\bar e)}. \eqn{\psi'^{-1}} by
  Newton's method on \eqn{1/\psi'} (Smyth 2004 appendix,
  `trigammainverse.Rd`). ✱ From outputs: how zero or tiny variances and
  df \eqn{\le 0} are treated (excluded, floored at a fraction of the
  median), and \eqn{\log s^2 - \psi + \log} computed stably for large df
  (limma uses statmod's `logmdigamma()`).
- **`squeezeVar()`:** posterior \eqn{\tilde s^2_g = (d_0 s_0^2 + d_g
  s^2_g)/(d_0 + d_g)} (\eqn{s_0^2} when \eqn{d_0 = \infty}); `df.prior`
  and `var.prior` returned.
- **`fitFDistUnequalDF1()`** (limma ≥ 3.61.8; used by `squeezeVar()` /
  `eBayes()` whenever df are unequal, and always by edgeR v4's QL):
  `fitfdist.Rd` gives only an outline: weighted moment estimation of the
  scale, observations with lower df **downweighted**, \eqn{d_0} by
  **profile maximum likelihood**, an optional lowess trend in a covariate
  (span `chooseLowessSpan(G, small.n = 500)`), optional prior weights and
  robustness by downweighting outliers. **The weights, the profile
  likelihood's form and the trend fit must be settled from outputs** ✱ on
  designed inputs (equal df, which must agree closely with `fitFDist()`;
  two df classes; fractional df below 1; a known trend). Search first for
  a published description (Chen et al. 2025 cites none; check Lizhong
  Chen's PhD thesis, University of Melbourne, and limma's User's Guide).
  The same risk as step 5 above: if it can't be matched to about 1e-8,
  ask the user.
- **`lowess()`**: R's, written clean room by item 84
  ([deseq2.md](deseq2.md), step 12); whichever of items 84, this plan's
  voom, and `fitFDistUnequalDF1()` lands first writes it.
- digamma / trigamma: thread-safe versions exist in `src/dmm.c`
  (`dmm_digamma()`, `dmm_trigamma()`); move them to a shared header.

### What item 99 already plans, and what is new

| edgeR piece | Needed by | Planned in item 99 (batch_correction.md) |
|:------------|:----------|:------------------------------------------|
| Cox-Reid adjusted profile likelihood (`adjustedProfileLik`) | `edger()` step 3; `edger_lrt()` | **yes** |
| Common dispersion (`estimateGLMCommonDisp`) | `edger()` step 3 | **yes** |
| Tagwise dispersion with `prior.df = 0` (`estimateGLMTagwiseDisp`, `dispCoxReidInterpolateTagwise`, `maximizeInterpolant`: 11 grid points over ±6 log2, spline maximum) | `edger_lrt()` (with `prior.df > 0`) | **yes**, but only `prior.df = 0` (no shrinkage) |
| NB GLM fit (`glmFit`, `mglmOneGroup`, `mglmLevenberg`), `addPriorCount`, `getOffset` | `edger()` steps 2, 4, 9; voom no | **yes** (with `prior.count`) |
| NB unit deviance (`nbinomUnitDeviance`) | `edger()` steps 5, 9 | implicitly (GLM convergence); make it a shared helper |
| `aveLogCPM` | `edger()` steps 2–3, 7 | no (small, on `mglmOneGroup`) |
| `filterByExpr` | `edger()`, `limma_voom()` | no |
| Bias-adjusted unit deviances and df | `edger()` step 5 | no (the main unknown) |
| `squeezeVar` / `fitFDist` / `fitFDistUnequalDF1`, trend, robust | `edger()`, `limma_voom()`, `limma()`, metagenomeSeq | no (`src/ebayes.c`, above) |
| Trended dispersion and WLEB with `prior.df > 0` (`estimateDisp`) | `edger_lrt()`, legacy QL | no |
| `estimateCommonDisp` (qCML), `equalizeLibSizes`, `q2qnbinom`, `exactTest` | `edger_exact()` | no |
| TMM (`normLibSizes`) | all count methods here | item 76, not 81 |
| R's `lowess()` | voom, `fitFDistUnequalDF1()` trend | item 84, not 81 |

The shared NB GLM, APL and common-dispersion code goes in
`src/edger_glm.c`; **whichever of item 99 and `edger()` lands first
writes it** (item 99 for ComBat-seq, or this plan), and the other reuses
it. deseq2.md's IRLS (ridge-penalized, DESeq2's convergence rules) is a
different fit; share only the NB log-likelihood and deviance helpers.

### C, threads and determinism

- `src/edger.c` (QL pipeline and F-tests), `src/edger_glm.c` (shared),
  `src/ebayes.c` (shared), `src/limma.c` (voom and weighted fits).
- Threads over blocks of features for every per-feature pass (filtering
  counts, AveLogCPM, APL sums for the common dispersion, GLM fits,
  adjusted deviances, reduced fits, voom fits). Cross-feature reductions
  (the common dispersion's summed APL, eBayes moments, the lowess input)
  are summed in fixed feature blocks in block order, so results are
  `identical()` for any `cpus`. No random numbers.
- Tables read by feature through `da_table_init()` / `da_table_column()`;
  nothing \eqn{n \times G} is kept except what results need (voom's
  weights are recomputed per feature, not stored).
- `pf()`, `pt()` on the main thread.

### Results

- **`edger()`**: `c('ecodive_edger', 'data.frame')`, rows feature ×
  covariate (or feature, for a `contrast`): `feature, covariate, log2_fc,
  log_cpm, f, df_total, p_value, p_adjusted, reject, flag` (`log2_fc`:
  the shrunk coefficient / log 2, edgeR's `logFC`; `log_cpm`: AveLogCPM,
  edgeR's `logCPM`). Attributes: `method`, `formula`, `groups`,
  `contrast`, `design`, `norm`, `lib_size`, `norm_factors`, `dispersion`
  (the common NB dispersion), `df_prior`, `s2_prior` (per feature with a
  trend), per feature `s2` and `s2_post` (quasi-dispersions), `df_residual`
  (adjusted), `filtered`, `alpha`, `p_adjust`, `log_base = 2`, `mean`
  (= AveLogCPM, for MA plots, named as `da_lm()`'s).
- **`limma_voom()`** / **`limma()`**: `feature, covariate, log2_fc` (or
  `estimate`), `ci_lower, ci_upper` (moderated t intervals), `t,
  df_total, ave_expr, p_value, p_adjusted, reject`. Attributes: `method`,
  `formula`, `groups`, `contrast`, `design`, `norm`, `df_prior`,
  `s2_prior`, per feature `s2_post`, `span` (voom's chosen span), voom's
  trend (`voom_xy`, `voom_line` coordinates, for its plot), `alpha`,
  `p_adjust`, `log_base`.
- Printing: `print_table_result`, header from `da_method_name()`.


## Reference implementations

- **Output-only:** edgeR 5.0.0 and limma 4.0.0 (Bioconductor 3.24, R 4.6)
  installed into a scratch library under the scratchpad. Never open their
  `R/` or `src/`; only the Rd pages, User's Guides and NEWS.
- **Fixtures** (`data-raw/expected/edger.r`): (a) 12 samples, 2 groups,
  500 NB-simulated features with moderate counts; (b) a sparse 40 × 800
  microbiome-like table, three groups and a numeric covariate; (c) a
  table with many features averaging under one count (where the v4
  adjustment matters); (d) `robust = TRUE`; (e) `abundance.trend =
  FALSE`; (f) a contrast. Store `filterByExpr()` output, TMM factors,
  AveLogCPM, the common dispersion, `glmQLFit(keep.unit.mat = TRUE)`
  components (`unit.deviance.adj`, `unit.df.adj`, `leverage`,
  `deviance.adj`, `df.residual.adj`, `working.dispersion`,
  `average.ql.dispersion`, `s2.prior`, `df.prior`, `s2.post`),
  `glmQLFTest()` tables. For limma: `voom(save.plot = TRUE)` (weights,
  span, trend), `lmFit()`, `eBayes()` (`s2.prior`, `df.prior`, `t`,
  `p.value`), and `squeezeVar()` / `fitFDist()` / `fitFDistUnequalDF1()`
  on designed vectors.
- **Injection:** internal `edger_details(dispersion = , unit_adj = )` and
  `ebayes_details(s2_prior = , df_prior = )` fix those inputs, so the
  later steps compare at 1e-10 regardless of the earlier ones.


## Plotting

Follows [README.md](README.md) § "Result attributes and plots".

- `plot.ecodive_edger(x, type = c('volcano', 'ma', 'ql_disp'), covariate
  = NULL)`: volcano (default) and MA (x = `log_cpm`, edgeR's `plotMD()`)
  through [da_plots.md](da_plots.md)'s helpers; `'ql_disp'`: edgeR's
  `plotQLDisp()`, the raw and squeezed quasi-dispersions (square-root
  scale) against AveLogCPM with the prior trend, reading `s2`, `s2_post`,
  `s2_prior`, `mean`.
- `plot.ecodive_limma_voom(type = c('volcano', 'ma', 'forest',
  'voom'))`: `'voom'` is voom's mean-variance plot (\eqn{\sqrt{s}} against
  average log count, with the lowess line), reading `voom_xy` /
  `voom_line`. `plot.ecodive_limma()` as `da_lm()`'s.
- Titles "Volcano plot of edgeR", "Volcano plot of limma-voom", etc.
  (`da_plot_title()`); inputs are count tables, so no `display`.


## Tests

- TMM, filtering, AveLogCPM, common dispersion: identical / 1e-10 against
  the fixtures (the common dispersion at the optimiser's tolerance, with
  ecodive's APL never worse).
- With injected dispersion: GLM coefficients, deviances, leverages at
  1e-8; adjusted unit deviances and df at 1e-10 (once settled); with
  injected hyperparameters: F, p at 1e-10; end to end: p at 1e-6 relative,
  `reject` identical except features within 1e-6 of `alpha` (listed).
- eBayes: `fitFDist()`, `squeezeVar()`, moderated t and p against limma at
  1e-10; `fitFDistUnequalDF1()` at the agreed tolerance; voom weights at
  1e-10; `lowess()` against R's on random inputs at 1e-12 (item 84's test).
- `identical()` for `cpus` 1, 2, 4, 8; dense = `Matrix` = `slam`;
  `margin = 2`; `da_test(x, id, ...)` identical to the direct call.
- Edge cases: every feature filtered (error); a feature all zero in one
  group (the v4 adjustment's motivating case); n = p (error); non-integer
  counts (allowed); negative or NA counts (error); a single kept feature
  (eBayes undefined: error or \eqn{d_0 = 0}, as limma ✱).
- Smoke lines for each new export.


## Docs

- Rd pages in *Differential abundance*: `edger` (the QL model in a few
  paragraphs; offsets and TMM; filtering; that it is a relative analysis
  like the others; units log2), `limma_voom` / `limma` (one page).
- **Warning paragraph** in `edger`'s page: the benchmarks above, stating
  that Pelto et al. ran this very pipeline and still found inflated false
  positives; point to `da_sensitivity()`, `da_lm()`, `limma()` and
  `maaslin3()`. In `limma_voom`'s page: high FDR on unfiltered sparse
  tables (Nearing 2022), so keep `filter = TRUE` or prevalence-filter
  first.
- **"Differences from edgeR / limma"**: every covariate tested at once;
  every feature reported (filtered ones flagged); `filter = TRUE` by
  default (if the user agrees); `TMMwsp` and the legacy pipeline absent;
  and every ✱ settled from outputs, with the measured agreement.
- Glossary: `filter`, `robust`, `abundance_trend`, `span`, `trend` (new
  meanings: say that `span` is a lowess span and `trend` limma's).
- NEWS; pkgdown.


## Open questions

1. Order: `limma_voom()` and `limma()` first? They are cheaper (Smyth
   2004's eBayes is fully published; voom is fully described in Law et al.
   2014), benchmarks treat them better, and `src/ebayes.c` then also
   serves metagenomeSeq; `edger()` needs item 99's GLM code and two
   output-only reconstructions (step 5 and `fitFDistUnequalDF1()`).
   **Ask the user** (recommended: limma first).
2. If the v4 deviance adjustment or `fitFDistUnequalDF1()` can't be
   matched from outputs: build the legacy QL pipeline instead, or accept
   documented approximate agreement? **Ask the user.**
3. `filter = TRUE` by default? **Ask the user.**
4. `p_adjust = 'BH'` (edgeR's and limma's) or ecodive's `'holm'`?
   **Ask the user.**
5. Build `edger_lrt()` / `edger_exact()` at all? **Ask the user**
   (recommended: no, unless users ask).
6. rnanorm (Apache-2.0) says its TMM is "based on edgeR's": may it be
   used to settle item 76's TMM details (the same question as PyDESeq2 in
   deseq2.md)? **Ask the user.**


## Later

- `limma(trend = TRUE)` (limma-trend), `robust = TRUE`; `voomLmFit()`
  (limma 4's recommended voom: sample weights, block correlation, and
  variance estimation that drops structural zeros); `treat()` and edgeR's
  `glmTreat()` (tests relative to a fold-change threshold).
- `edger(robust = TRUE)` uses limma's robust hyperparameters
  (`fitFDistUnequalDF1(robust = TRUE)`: downweighting outliers).


## References

- Robinson, M. D., McCarthy, D. J., & Smyth, G. K. (2010). edgeR: a
  Bioconductor package for differential expression analysis of digital
  gene expression data. *Bioinformatics*, 26, 139–140.
  doi:10.1093/bioinformatics/btp616 (20,973 OpenAlex citations 2022–26,
  all fields; retrieved 2026-11-28).
- Chen, Y., Chen, L., Lun, A. T. L., Baldoni, P. L., & Smyth, G. K.
  (2025). edgeR v4: powerful differential analysis of sequencing data
  with expanded functionality and improved support for small counts and
  larger datasets. *Nucleic Acids Research*, 53(2), gkaf018.
  doi:10.1093/nar/gkaf018 (1,132 citations).
- Lun, A. T. L., Chen, Y., & Smyth, G. K. (2016). It's DE-licious: a
  recipe for differential expression analyses of RNA-seq experiments using
  quasi-likelihood methods in edgeR. *Methods in Molecular Biology*, 1418,
  391–416. doi:10.1007/978-1-4939-3578-9_19
- Chen, Y., Lun, A. T. L., & Smyth, G. K. (2016). From reads to genes to
  pathways: differential expression analysis of RNA-Seq experiments using
  Rsubread and the edgeR quasi-likelihood pipeline. *F1000Research*, 5,
  1438. doi:10.12688/f1000research.8987.2
- Lund, S. P., Nettleton, D., McCarthy, D. J., & Smyth, G. K. (2012).
  Detecting differential expression in RNA-sequence data using
  quasi-likelihood with shrunken dispersion estimates. *Statistical
  Applications in Genetics and Molecular Biology*, 11(5).
  doi:10.1515/1544-6115.1826
- Lun, A. T. L., & Smyth, G. K. (2017). No counts, no variance: allowing
  for loss of degrees of freedom when assessing biological variability
  from RNA-seq data. *Statistical Applications in Genetics and Molecular
  Biology*, 16(2), 83–93. doi:10.1515/sagmb-2017-0010
- McCarthy, D. J., Chen, Y., & Smyth, G. K. (2012). Differential
  expression analysis of multifactor RNA-Seq experiments with respect to
  biological variation. *Nucleic Acids Research*, 40, 4288–4297.
  doi:10.1093/nar/gks042
- Robinson, M. D., & Smyth, G. K. (2007). Moderated statistical tests for
  assessing differences in tag abundance. *Bioinformatics*, 23,
  2881–2887. doi:10.1093/bioinformatics/btm453
- Robinson, M. D., & Smyth, G. K. (2008). Small-sample estimation of
  negative binomial dispersion, with applications to SAGE data.
  *Biostatistics*, 9, 321–332. doi:10.1093/biostatistics/kxm030
- Robinson, M. D., & Oshlack, A. (2010). A scaling normalization method
  for differential expression analysis of RNA-seq data. *Genome Biology*,
  11, R25. doi:10.1186/gb-2010-11-3-r25
- Law, C. W., Chen, Y., Shi, W., & Smyth, G. K. (2014). voom: precision
  weights unlock linear model analysis tools for RNA-seq read counts.
  *Genome Biology*, 15, R29. doi:10.1186/gb-2014-15-2-r29 (3,304
  citations).
- Smyth, G. K. (2004). Linear models and empirical Bayes methods for
  assessing differential expression in microarray experiments.
  *Statistical Applications in Genetics and Molecular Biology*, 3(1),
  Article 3. doi:10.2202/1544-6115.1027
- Ritchie, M. E., Phipson, B., Wu, D., Hu, Y., Law, C. W., Shi, W., &
  Smyth, G. K. (2015). limma powers differential expression analyses for
  RNA-sequencing and microarray studies. *Nucleic Acids Research*, 43,
  e47. doi:10.1093/nar/gkv007
- Phipson, B., Lee, S., Majewski, I. J., Alexander, W. S., & Smyth, G. K.
  (2016). Robust hyperparameter estimation protects against hypervariable
  genes and improves power to detect differential expression. *Annals of
  Applied Statistics*, 10, 946–963. doi:10.1214/16-AOAS920
- Nearing, J. T., et al. (2022). *Nature Communications*, 13, 342.
  doi:10.1038/s41467-022-28034-z
- Hawinkel, S., Mattiello, F., Bijnens, L., & Thas, O. (2019). A broken
  promise: microbiome differential abundance methods do not control the
  false discovery rate. *Briefings in Bioinformatics*, 20, 210–221.
  doi:10.1093/bib/bbx104
- Weiss, S., et al. (2017). Normalization and microbial differential
  abundance strategies depend upon data characteristics. *Microbiome*, 5,
  27. doi:10.1186/s40168-017-0237-y
- Yang, L., & Chen, J. (2022). *Microbiome*, 10, 130.
  doi:10.1186/s40168-022-01320-0
- Pelto, J., et al. (2025). *Briefings in Bioinformatics*, 26(2),
  bbaf130. doi:10.1093/bib/bbaf130
- Wirbel, J., et al. (2024). *Genome Biology*, 25, 247.
  doi:10.1186/s13059-024-03390-9
- Mallick, H., et al. (2021). *PLoS Computational Biology*, 17(11),
  e1009442. doi:10.1371/journal.pcbi.1009442


## Decisions made while implementing (item 87)

`limma_voom()` and `limma()`, and the shared `src/ebayes.c` (2026-11-30).
`edger()` (item 93) is not built; its open questions stay open.

**The user's answers (one round, at the start):**

- `p_adjust = 'BH'` by default (limma's `topTable()`), as `deseq2()`.
- `limma_voom(filter = TRUE)` by default: edgeR's `filterByExpr()`.
- **References: limma 4.0.0 and edgeR 5.0.0** (Bioconductor 3.24), built
  from source on the container's R 4.3.3 (both depend on R >= 3.6.0;
  Bioconductor 3.18's limma is 3.58.1, which the task's "limma 4.x on
  Bioconductor 3.18" doesn't exist as). limma 4's defaults: voom's adaptive
  span (`span = NULL`); `span = 0.5` reproduces limma < 3.61 (in limma 4
  only with `adaptive.span = FALSE`).
- Built now: `limma(trend = TRUE)` (limma-trend), the moderated F-test of
  the term of interest, and unequal df (rclr's missing values) through the
  legacy `fitFDist()` (`eBayes(legacy = TRUE)`; limma 4's default there,
  `fitFDistUnequalDF1()`, is left to item 93). **Not built:** `robust =
  TRUE` (`fitFDistRobustly()`, Phipson et al. 2016): no `robust` argument
  yet.

**Clean room.** limma's and edgeR's Rd pages (voom, chooseLowessSpan,
fitfdist, squeezeVar, ebayes, classifytestsF, trigammainverse, lmFit,
filterByExpr, normLibSizes) were read; their `R/`, `src/` and `tests/`
never were (only `man/`, `DESCRIPTION` and `inst/NEWS.Rd` were extracted
from the tarballs). Everything else was settled from outputs on designed
inputs (`data-raw/expected/limma.r`), as below.

**Settled from outputs (all reproduced to about 1e-12 or better):**

- **`filterByExpr()`** (0 mismatches in 800 random tables and designs:
  one-way, numeric, two-term, intercept-only, interactions; integer and
  fractional counts): keep when `#{s: x * 1e6 / N_s >= 10 / median(N) *
  1e6} >= k - 1e-14` and the total `>= 15 - 1e-14`, `N` the column totals
  over all features, `k = 1 / max(hat values)` (from the design's QR),
  `k = min(10 + 0.7 (k - 10), 40)` when `k > 10`. The CPM must be computed
  as `x * 1e6 / N` (not `x / N * 1e6`, which flips features exactly at the
  cutoff), and without the 1e-14 slack 54 of 800 tables differ (hat values
  like 1/5 computed as 1.0000000000000002 / 5). Then, as the User's Guide,
  library sizes are recomputed over the kept features
  (`keep.lib.sizes = FALSE`) and TMM runs on them.
- **voom** exactly as `voom.Rd` and Law et al. describe, with these
  details: the curve leaves out features with no counts (`voom.xy` has
  them dropped); `sx = (Amean + mean(log2(L + 1))) - log2(1e6)` with R's
  `mean()` (refined sum) and `Amean = rowMeans()` (plain long double sum);
  `lowess(sx, sy, f = span)` with R's defaults (iter 3, delta 1% of the
  range), on x sorted stably; `approxfun(rule = 2, ties = mean)`; fitted
  log counts `log2(2^fitted * 1e-6 * (L + 1))` (the simpler `fitted +
  log2(L + 1) - log2(1e6)` is 1e-15 off); weights `1 / f^4`; adaptive span
  `0.3 + 0.7 (50 / G)^(1/3)` (1 for `G <= 50`), G the kept features
  including all-zero ones. Weights agree to 1e-10 (relative), the curve to
  4e-15.
- **`fitFDist()`**: values that are NA, negative or infinite, or whose df
  is NA or <= 0, are left out; none left: scale and df2 `NaN`; one left:
  scale = it, df2 = 0. Values below 1e-5 x their median are raised to it
  (limma's "Zero sample variances detected, have been offset away from
  zero"; a median of 0 counts as 1, with "More than half of residual
  variances are exactly zero"); ecodive warns with its own wording.
  `e = log(x) + logmdigamma(df / 2)`, `evar = sum((e - mean(e))^2) / (G -
  1) - mean(trigamma(df / 2))`; `evar > 0`: `d0 = 2 trigammaInverse(evar)`,
  `s0 = exp(mean(e) - logmdigamma(d0 / 2))`; otherwise `d0 = Inf` and **`s0
  = mean(x)` (the raised values, not `exp(mean(e))`)**. This last rule
  surfaced on case b (a sparse 40-sample table whose prior df is
  infinite).
- **The trend** (`covariate`; limma-trend): `e` regressed on a natural
  cubic spline in the covariate with `k = 0, 1, 2, 3` df for 1-2, 3-5,
  6-29 and >= 30 values, capped at the number of distinct covariate values
  minus 1; knots as `splines::ns(x, df = k)` (boundaries at the range,
  `k - 1` interior knots at type 7 quantiles); `evar` divides by `G - k -
  1`; with `d0 = Inf` the scale is `exp(trend)`. Left-out values (NA, df
  0) get the curve's prediction. ecodive builds the spline space with a
  truncated-power basis on the covariate scaled to [0, 1] (the space, not
  ns's basis, fixes the fit) and fits it with `feature_lm.c`'s QR.
- **`squeezeVar()`**: features with df 0 get the prior variance; with an
  infinite prior df every feature does; the posterior uses the original
  (not raised) variance.
- **`trigammaInverse()`**: Newton on `1 / trigamma` from `0.5 + 1/x` until
  the relative step is below 1e-8 (Smyth 2004's appendix); `1/x` for `x <
  1e-6`, `1/sqrt(x)` for `x > 1e7` (both strict: 1e-6 and 1e7 themselves
  go through Newton). Equal to limma's to 1e-12 on a grid.
- **`logmdigamma()`**: computed as the recurrence up to 10 and the
  asymptotic series; statmod's is less accurate at x = 5 (6e-13 absolute
  off `log(5) - digamma(5)`, ecodive 4e-16), so the test tolerance there
  is 1e-11.
- **eBayes**: `df_total = min(d0 + d_g, sum(d_g))` for t; **the F-test's
  df2 is `d0 + d_g` uncapped** (infinite when `d0` is: `topTable(coef =
  c(...))`'s F p-values on case b). F = `t' R^-1 t / q` with R the
  correlation of the design's (unweighted) coefficients, as limma's
  `cov.coefficients`, also for voom's weighted fits.
- **`contrast`**: `contrasts.fit()`'s approximation: the contrast's
  unscaled SD from each feature's SDs and the unweighted correlations
  (`sqrt(sum_jk c_j c_k u_j u_k R_jk)`), equal to limma's to 1e-10.
- **Normalization factors** for `norm` other than `'tmm'` / `'none'`:
  `size_factors()` / `N`, scaled to a geometric mean of 1 (edgeR's
  convention, `normLibSizes.Rd`). **`'rle'` differs from edgeR's `"RLE"`**
  when the number of all-positive features is even: ecodive's (DESeq2's)
  takes the median of log ratios (geometric mean of the two middle ratios),
  edgeR the median of ratios (their arithmetic mean): 4e-5 relative on a
  300-feature table; equal (1e-16) with an odd number (tested). Documented
  rather than adding a variant.

**Made while implementing:**

- **Results:** one row per feature x non-intercept design column (or per
  feature for a `contrast`, labelled as `deseq2()`'s, `"g: b vs c"`);
  columns `feature, covariate, log2_fc` (voom) or `estimate` (limma),
  `ci_lower, ci_upper, t, df_total, ave_expr, p_value, p_adjusted,
  reject` (`p_adjusted <= alpha`, as `da_lm()`). A `conf_level = 0.95`
  argument was added (as `da_lm()`) for the intervals (`topTable(confint =
  TRUE)`). Filtered features are kept as `NaN` rows, never rejected,
  flagged in `attr(, 'filtered')`. Attributes as the plan, plus
  `df_residual`, `mean` (= `ave_expr`, for MA plots), `lib_size`,
  `norm_factors`, `voom_xy` (with each point's feature), `voom_line`,
  `f_test` (a data frame: `feature, f, df1, df2, p_value, p_adjusted,
  reject`, attribute `covariates`; the columns of `groups`'s term, else of
  the first term; `NULL` with a contrast), `trend` and `pseudocount`
  (limma). No B-statistic (`lods`).
- **`limma()` norms:** any `normalize()` norm (`da_input()`'s checks);
  default `'log'`; `log_base` `exp(1)` for clr / rclr / log, else `NA`.
- **`limma_voom()` norms:** `'tmm'` (default), `'none'`, `'rle'`,
  `'rle_poscounts'`, `'css'`, `'gmpr'`; non-integer counts allowed (voom
  accepts them); negative values an error even with `'none'`. A sample
  with no counts in the kept features is an error naming it.
- **Errors:** `da_design()`'s "needs more samples than design columns"
  (so residual df >= 1); no feature passing the filter; no term besides
  the intercept (without a contrast).
- **Registry:** `DA_TESTS` rows `limma-voom` (`limma_voom`, formula,
  `log2_fc`, base 2, `zero_free_ok = FALSE`, aliases `voom limmavoom`) and
  `limma` (`limma`, formula, `estimate`, base `norm`, `zero_free_ok =
  TRUE`, aliases `moderatedttest limmatrend`). No collisions with any
  registry (`exact_names()` checked for all eight). `'lim'` / `'limm'` are
  now ambiguous between the two (an error naming both).
- **C layout:** `src/ebayes.c` (shared, below); `src/limma.c`
  (`C_limma()`: `da_table_init()` + one QR of the design, masked QRs for
  features with missing values; `C_limma_voom()`: filter, kept table,
  `sf_compute()` on a filtered `ecomatrix_t`, pass 1 unweighted fits, the
  curve on the main thread, pass 2 weighted QR of `W^1/2 X` per feature,
  weights never stored except for the tests). `special.h` gained
  `sp_tetragamma()` (for the inverse trigamma). Each feature is one task:
  identical results for any `cpus` (tested at 1, 2, 4 on a 40 x 3,000
  table; dense = `Matrix` = `slam` = `margin = 2`).
- **Internal for tests:** `limma_details()` (returns the C fits, with
  voom's weights, and the eBayes list), `ebayes_squeeze()` (R wrapper),
  `C_ebayes_fit_fdist`, `C_ebayes_special` (inverse trigamma,
  logmdigamma), `C_ebayes_moderate`.
- **Plots:** `plot.ecodive_limma_voom(type = c('volcano', 'ma', 'forest',
  'rank', 'voom'))`, `plot.ecodive_limma()` (the first four), through
  `da_plot()`; `'voom'` is "Mean-variance trend of limma-voom" with the
  lowess span in the subtitle. Print headers from `da_method_name()`.
- **Not offered:** `robust`, `voomLmFit()`, sample / array weights,
  blocking, `treat()`, TMMwsp, the B-statistic.

**`src/ebayes.c` interface (for items 93 and 94)**, declared in
`src/ecodive.h`:

```c
#define EB_FIT_LEGACY       0   // fitFDist(): moments of log(x) (Smyth 2004)
#define EB_FIT_UNEQUAL_DF1  1   // fitFDistUnequalDF1(): reserved for item 93
#define EB_WARN_ZERO        1   // zero variances were raised to 1e-5 * median
#define EB_WARN_HALF        2   // more than half of the variances are zero

double eb_logmdigamma(double x);        // log(x) - digamma(x), stable
double eb_trigamma_inverse(double x);
int    eb_fit_fdist(int G, const double *x, const double *df1,
                    const double *covariate,           // NULL or G values
                    double *scale,                     // 1, or G with covariate
                    double *df2);                      // returns EB_WARN_* flags
int    eb_squeeze_var(int G, const double *var, const double *df,
                      const double *covariate, int method,
                      double *var_post, double *var_prior, double *df_prior);
void   eb_moderated_t(int G, int P, const double *coef,
                      const double *stdev_unscaled, const double *df_residual,
                      const double *var_post, double df_prior,
                      double *t, double *df_total);
double eb_moderated_f(int q, const double *t, const double *L, double *work);
```

R side: `ebayes_squeeze(var, df, covariate = NULL)` (R/limma.r) returns
`list(var_post, var_prior, df_prior, flags)` and issues the warnings;
`.Call(C_ebayes_moderate, coef, sdu, df_res, var_post, df_prior, f_cols,
chol)` gives `t`, `df_total` and F. Everything runs once on the main
thread (cross-feature reductions in a fixed order); none of it calls R
beyond `R_alloc`, `error()` for the reserved method. **Item 93** adds
`eb_fit_fdist_unequal_df1()` and dispatches to it in `eb_squeeze_var()`
where `method == EB_FIT_UNEQUAL_DF1` now errors (and may want an
`EB_FIT_LEGACY`/`UNEQUAL` choice in `ebayes_squeeze()`); `robust` would
be a third method. **Item 94** (`metagenomeseq()`, `eBayes(legacy =
TRUE)` per its plan) can call `ebayes_squeeze()` and `C_ebayes_moderate`
as they are; with unequal df, legacy `fitFDist()` handles them already.


## Outcome (item 87, from the implementing session's final report)

- **Landed** in `62ca929b` (2026-11-30), merged with the CI fixes as
  the merge commit before the tick commit: `limma_voom()`, `limma()` (with
  `trend`), `src/ebayes.c` (shared), `src/limma.c`, `DA_TESTS` rows
  (`limma-voom` / `voom`, `limma` / `moderatedttest` / `limmatrend`; no
  collisions), plots (volcano, MA, forest, rank, voom), print labels.
  Clean room: no ported code, so no `inst/COPYRIGHTS` stanza or
  `Authors@R` entry.
- **Reference matches** (limma 4.0.0, edgeR 5.0.0, built from source on
  R 4.3.3): `filterByExpr()` identical (800 random designs while settling,
  16 in the fixture); TMM library sizes and factors to 1e-16; voom's span
  exact, its points and curve 4e-15, weights 1e-10 (relative); prior df
  and variance 4e-16 (with and without `trend`); coefficients, CIs and
  moderated t to 2e-12 (relative to values near 0), p-values and BH
  p-values 3e-14; moderated F and its p-values 4e-14; `contrasts.fit()`
  5e-13; rclr (unequal df, legacy `fitFDist()`) and `fitFDist()` /
  `squeezeVar()` on 26 designed vectors to 1e-10 or better;
  `trigammaInverse()` 1e-12. edgeR's `"RLE"` factors equal ecodive's
  `'rle'` only for an odd number of all-positive features (documented).
- **Speed** (200 samples x 20,000 features, 32% zeros, ~ g + x): voom
  pipeline 1.09 s on one core, 0.46 s on four; limma + edgeR 1.85 s.
  `limma()` 0.19 s (limma 0.27 s). 100 x 2,000: 0.04 s / 0.02 s, limma
  0.08 s. Identical for `cpus` 1, 2, 4; dense = `Matrix` = `slam` =
  `margin = 2`; `da_test()` identical to the direct calls.
- **Tests:** CRAN suite 675 (baseline 670), full suite 54,012 after the
  merge (53,997 before it; baseline 53,715; `test-limma.r` has 272).
  Coverage of the new code: `src/ebayes.c` 100%, `src/limma.c` 100% but
  three defensive lines marked `nocov`, `R/limma.r` 100% (one unreachable
  check removed). `R CMD check --no-manual --ignore-vignettes`: only the
  existing installed-size NOTE. Fixture `limma.rds` 300 KB.
- **For items 93 and 94:** the `src/ebayes.c` interface is listed at the
  end of "Decisions made while implementing (item 87)" above; item 93 adds
  `eb_fit_fdist_unequal_df1()` behind `EB_FIT_UNEQUAL_DF1`.
- **Open:** `robust = TRUE` (`fitFDistRobustly()`), `voomLmFit()`, the
  B-statistic, TMMwsp; `limma()` with unequal df uses the legacy estimator
  until item 93's `fitFDistUnequalDF1()` exists (limma 4 would use the
  new one by default there).


## Decisions made while implementing (item 93)

`edger()` (2026-12-01): edgeR's v4 QL pipeline, `fitFDistUnequalDF1()` in
`src/ebayes.c`, and the shared `src/edger_glm.c`.

**The user's answers (one round, at the start):**

- If the v4 adjustment or `fitFDistUnequalDF1()` can't be matched to about
  1e-8: ship the closest reconstruction, documented ("approximate,
  documented").
- Defaults as proposed: `filter = TRUE`, `p_adjust = 'BH'`; references
  **edgeR 5.0.0 and limma 4.0.0** (as item 87); `robust` only if it can be
  matched; `edger_lrt()` / `edger_exact()` not built.
- `limma()` with unequal df (`norm = 'rclr'`) switches to
  `fitFDistUnequalDF1()`, as limma 4's default `eBayes()` (done; all other
  `limma()` / `limma_voom()` results identical).
- Black-box tracing allowed: edgeR's and limma's calls to base R and to
  each other were traced (`trace()` on `optimize`, `lowess`, `loessFit`,
  `pmax`, ... and entry tracers on every function of both namespaces
  recording arguments), and values read from a captured optimizer
  closure's environment. Function bodies were never printed; `R/` and
  `src/` of both packages were never read (only `man/`, `DESCRIPTION`,
  `inst/NEWS.Rd`, the User's Guide). edgeR 4.10.7 (Bioconductor 3.23) was
  also installed, output-only, for its `keep.unit.mat = TRUE` (removed in
  5.0.0); its `deviance.adj`, `df.residual.adj` and `s2.post` equal 5.0.0's
  exactly on the cases tried.
- Sources also read: Chen et al. (2025, NAR, Europe PMC full text), Baldoni
  et al. (2024, NAR Genom Bioinform), statmod's `expectedDeviance.Rd`.

**Settled from outputs (edgeR's v4 QL, all reproduced to 1e-10 or better
unless stated):**

- **Unit adjustment.** With `a` = `average.ql.dispersion`, each unit's
  deviance is taken at the working dispersion `phi / a` and its moments
  `E`, `V` are those of the NB unit deviance at `(mu / a, phi)` (the model
  `Var = a mu + phi mu^2`): `unit.deviance.adj = d 2E / V`, `unit.df.adj =
  2E^2 / V (1 - h)`, h the leverage of the weights `mu / (1 + (phi / a)
  mu)`; units with `mu = 0` give 0 and 0. With statmod's moments this
  reproduces edgeR's matrices to 4e-16.
- **The moments.** edgeR's `E`, `V` are statmod's `expectedDeviance()`
  (its Rd: "Chebyshev polynomial approximations"; equal to edgeR's to the
  last digit except at a few large-dispersion points, where edgeR's are
  closer to exact). They differ from the exact moments by up to ~1e-3
  relative for most means and by up to 3% for means below 0.01 with
  dispersion 4. **Decision:** ecodive computes the exact moments (rather
  than fitting statmod's coefficient tables from outputs, which would copy
  GPL constants): a sum over the NB distribution, exact within 4096 of 0
  and 2048 of the mode, Gauss-Legendre quadrature with an Euler-Maclaurin
  correction beyond (or around the mode when its SD exceeds 16384); 1e-12
  against a brute-force sum. A per-fit Chebyshev table in `log m` (panels
  of width 0.5, degree 22; direct below 1e-5) gives them to ~4e-13.
- **`average.ql.dispersion`.** From the GLM fits at `phi` (one fit), twice
  `a <- max(1, q^4)` from `a = 1`, `q` the type-7 0.9 quantile of the
  values at each feature of `lowess(AveLogCPM, s2^(1/4), f = 0.5)` (R's
  defaults: `iter = 3`, `delta` 1% of the range), `s2` the adjusted QL
  dispersions at `a` (the leverages' weights at `phi / a`). Then all GLMs
  are refitted at `phi / a` (traced: `glmFit(dispersion = phi / a)`).
- **The NB dispersion** (`dispersion = NULL`): `estimateGLMCommonDisp()` on
  the top `min(ceiling(s G), 10000)` features by AveLogCPM (decreasing,
  ties in input order), `s = chooseLowessSpan(G sqrt(n - p), 20, 0.02)`,
  keeping rows with at least 5 counts (`min.row.sum`); `dispCoxReid()`'s
  `optimize(interval = c(0, 4^(1/4)), tol = 1e-5, maximum = TRUE)` over
  `t`, `phi = t^4`, of the summed Cox-Reid APL (`adjustedProfileLik()`:
  the NB log likelihood with `lgamma(y + 1)` minus half the log
  determinant of `X'WX`; a zero pivot (a group without counts) counts as
  1e-20). Equal to edgeR's to 1e-10 (it is an `optimize()` result:
  ecodive's Brent minimizer reproduces R's path).
- **AveLogCPM:** `aveLogCPM(prior.count = 2)` at dispersion 0.05 on the
  effective library sizes (prior counts `2 L_i / mean(L)`, library sizes
  `L_i + 2` of them, the one-group NB fit). It is both the trend's
  covariate and the table's `logCPM`.
- **`glmQLFTest()`:** the reduced model refitted at `phi / a`; `F =
  max(LR, 0) / q / s2.post`, LR the ordinary deviances' difference at `phi
  / a`; `df.total = min(df.prior + df.residual.adj, G (n - p))` (the
  ordinary residual df summed); `pf()`. A contrast: the reduced design is
  `X N`, N an orthonormal basis of the contrast's null space.
- **logFC:** `predFC()` with prior count 0.125 (scaled `L_i / mean(L)`,
  library sizes augmented by twice it), fitted at `phi / a`.
- **filterByExpr / TMM:** item 87's, now `lim_prepare()` in `src/limma.c`,
  shared (limma_voom's results unchanged: its 272 tests pass).

**`fitFDistUnequalDF1()` (limma 4.0.0; `robust = FALSE`, no prior
weights), all to ~1e-12 on 20 designed vectors:**

- informative: `x` finite and `>= 0`, `df1 >= 0.01` (exactly: 0.01 is
  informative), finite covariate; `x` raised to `1e-12 *
  median(informative positive x)`; `e = log(x) + logmdigamma(df1 / 2)`,
  weights `w = 1 / trigamma(df1 / 2)`.
- no covariate: location = weighted mean of `e` (informative only).
- covariate: `loessFit(e, covariate, weights = w / quantile(w, 0.75),
  span = chooseLowessSpan(n, small.n = 500, min.span = 0.3), iterations =
  1, min.weight = 1e-8, max.weight = 100)`: non-informative values get
  weight 0 (then 1e-8) and `e` as for `df1 = 1`, missing `x` as 0; `n`
  counts every value with a finite covariate; values with a missing `e`
  get the curve interpolated. When the fitted values' weights are all
  equal, `loessFit()` calls R's `lowess(iter = 0)` instead.
- `weightedLowess()` (limma's C, clean room from its Rd): anchors as
  documented; **`delta` from `npts`** is the fixed point of `delta =
  sum(gaps <= delta) / (npts - #(gaps > delta))` from `range / npts` (0
  for `n <= npts`); each anchor's window the nearest points (nearer side
  first, left on ties) until their weights reach `span` times the total;
  radius the farthest distance; plain tricube `(1 - u^3)^3` for `u < 1`.
  Equal to limma's to 4e-15.
- `df2 = 2 d2`, `d2 = p / (1 - p)`, `p` minimizing `-2 sum(log df(x / s0;
  df1, 2 d2) - log s0)` over informative values, `s0 = exp(location -
  logmdigamma(d2))`, by `optimize(c(0.5, 0.9998), tol = 2^-13)`. Fewer
  than 2 informative values: NaN.

**Made while implementing:**

- **Results:** one row per feature x non-intercept design column (or per
  feature for a contrast, labelled as `deseq2()`'s); columns `feature,
  covariate, log2_fc, log_cpm, f, df_total, p_value, p_adjusted, reject`
  (the plan's `flag` column became the `filtered` attribute, as
  `limma_voom()`). Attributes: `method, formula, groups, contrast, design,
  norm, filtered, lib_size` (effective), `norm_factors, dispersion,
  average_ql, df_prior, s2_prior, s2, s2_post, df_residual, mean`
  (AveLogCPM), `f_test` (the term of interest's columns together, when it
  has more than one; edgeR's `glmQLFTest(coef = 2:3)`), `abundance_trend,
  alpha, p_adjust, log_base = 2`.
- **Arguments:** as the plan, without `robust` (not attempted: its
  reverse-engineering was left for later, per the user's "if it can be
  matched"). Norms `'tmm'`, `'none'`, `'rle'`, `'rle_poscounts'`, `'css'`,
  `'gmpr'` (as `limma_voom()`). Non-integer counts allowed.
- **GLM fits:** one-way layouts (exactly `p` distinct design rows) per
  group by Newton (mu = 0 for a group without counts), else Fisher scoring
  with Levenberg damping to full convergence. edgeR stops at 1e-10
  (one-way; fitted values agree to 2e-9) and its Levenberg fits at 1e-6;
  on a sparse 40-sample `~ g + x` table 4 of 329 features have edgeR fits
  far from the maximum (one gives a **negative** likelihood ratio);
  ecodive's equal `optim()`'s maximum. Documented.
- **Speed:** the fits at `phi` are kept (when `G n <= 2e7`) for both aqd
  passes; the final table covers 4 times their range (means beyond get
  exact moments). Fits per feature: 3 + one per test.
- **Numerics found along the way:** `log(m) - log(m + r)` replaced by
  `-log1p(r / m)`; for `y, mu >> 1/phi` the unit deviance uses `-r log(y /
  mu) - (y + r) log1p(r (mu - y) / (y (mu + r)))` (the textbook form loses
  everything at `m ~ 1e14`).
- **Errors:** as `limma_voom()`'s, plus "Too few counts to estimate the
  dispersion" when no top feature has 5 counts.
- **Registry:** `DA_TESTS` row `edgeR` (`edger`, formula, `log2_fc`, base
  2, `zero_free_ok = FALSE`, aliases `edgerql edgerquasilikelihood`); no
  collisions in any registry (README's snippet).
- **Plots:** volcano, MA (x = AveLogCPM), rank, and `'ql_disp'` (edgeR's
  `plotQLDisp()`: quarter-root raw and squeezed quasi-dispersions, the
  prior); no forest plot (edgeR gives no intervals).
- **Internal for tests:** `edger_details()` (the C list with unit matrices,
  fitted values and leverages; an injected `dispersion`, capped at 4),
  `C_edger_moments`, `C_ebayes_wlowess`, `ebayes_squeeze(method =)`.

**`src/edger_glm.c` interface (for item 99, ComBat-seq)**, declared in
`src/ecodive.h`; all thread-safe given scratch memory except where noted:

```c
typedef struct { int n, p; const double *X; int oneway, ngrp; int *grp;
                 double *ginv, *xtx; } egl_design_t;
void   egl_design_init(egl_design_t *d, const double *X, int n, int p);  // main thread
size_t egl_work_doubles(int n, int p);
double egl_unit_dev(double y, double mu, double phi);   // NB unit deviance
int    egl_fit(const egl_design_t *d, const double *y, const double *off,
               double phi, double *beta /* or NULL */, double *mu, double *work);
void   egl_leverage(const egl_design_t *d, const double *mu, double phi,
                    double *h, double *work);
double egl_apl(const egl_design_t *d, const double *y, const double *off,
               double phi, double *work);          // Cox-Reid APL
double egl_common_disp(const egl_design_t *d, int G, const double *Y /* G x n */,
                       const double *off, int n_threads);   // main thread
double egl_ave_log_cpm(const double *y, int n, const double *L, double prior,
                       double phi);
void   egl_dev_moments(double m, double phi, double *E, double *V);
void   egl_mtab_init / egl_mtab_need / egl_mtab_get(...);   // the moments' table
```

Not there yet for item 99: per-feature (tagwise) dispersions with
`prior.df = 0` (`estimateGLMTagwiseDisp()`'s 11-point grid and spline
maximum), observation weights, and `prior.count = 1e-4` fits (`egl_fit()`
takes counts and offsets; add prior counts as `edger.c`'s coefficient fit
does).

**`src/ebayes.c` changes (for item 94):** `eb_fit_fdist_unequal_df1()`
behind `EB_FIT_UNEQUAL_DF1` (dispatched by `eb_squeeze_var()`), Brent's
`eb_fmin()` (R's `optimize()`) and `eb_wlowess()` (limma's
`weightedLowess()`, `iterations = 1`), declared in `ecodive.h`.
`C_ebayes_squeeze` takes a fourth argument (the method); the R wrapper
`ebayes_squeeze(var, df, covariate = NULL, method = 'legacy')` keeps its
old default, so item 94's planned `eBayes(legacy = TRUE)` calls are
unchanged.

## Outcome (item 93, from the implementing session's final report)

- **Landed** in `c44d7432` (2026-12-01), merged with items 85, 92 and 94
  in the merge commit before the tick commit: `edger()` (edgeR 4's
  `glmQLFit()` + `glmQLFTest()`), `src/edger_glm.c` (shared NB GLM, unit
  deviance, Cox-Reid APL, common dispersion, deviance moments),
  `src/edger.c`, `eb_fit_fdist_unequal_df1()` in `src/ebayes.c`, the
  `DA_TESTS` row `edgeR` (`edgerql`, `edgerquasilikelihood`), plots
  (volcano, MA, rank, `ql_disp`), the print label. Clean room: no ported
  code, so no `inst/COPYRIGHTS` stanza or `Authors@R` entry. `limma()` with
  unequal df (`norm = 'rclr'`) now uses `fitFDistUnequalDF1()` as limma 4's
  default `eBayes()` does (the user's choice); every other `limma()` and
  `limma_voom()` result is unchanged.
- **Reference matches** (edgeR 5.0.0, limma 4.0.0, from source on R
  4.3.3; edgeR 4.10.7 for the unit matrices that 5.0 no longer returns):
  filter, library sizes and TMM factors identical; common dispersion 3e-11;
  AveLogCPM 3e-13; fitted values 2e-9; log fold changes 2e-8; LR 1e-8
  (where edgeR's fits converged); `fitFDistUnequalDF1()` and
  `weightedLowess()` on 15 designed vectors and 4 scatterplots to 1e-10
  (relative) or better; on edgeR's own adjusted deviances and df the
  squeeze matches to 1e-12. Not to 1e-10: the adjusted deviances and df,
  hence `average.ql.dispersion`, s2, the prior and posterior, F and
  p-values, because edgeR's deviance moments are statmod's Chebyshev
  approximations (errors to 1e-3 relative) and ecodive's are exact (1e-12
  against brute-force sums). Largest differences: one-way (12 samples)
  s2/df 4e-4, F 4e-4, p median 2.5e-5, max 3e-3; `~ g + x` sparse (40
  samples) `average.ql.dispersion` 1.101375 vs 1.099709, p median 7e-5
  (4 of 329 features where edgeR's Levenberg fits had not converged, one
  with a negative LR, differ more; ecodive matches `optim()`'s MLE there);
  small counts (no filter) p max 1e-4. BH decisions identical in the one-way
  case. Documented in the help page ("Differences from edgeR").
- **Speed** (ecodive 1 / 4 cores vs edgeR): 100 x 2,000 `~ g` 0.19 / 0.11
  s vs 0.31 s, `~ g + x` 0.54 / 0.31 s vs 0.33 s; 200 x 20,000 `~ g` 2.41 /
  0.99 s vs 3.04 s, `~ g + x` 7.31 / 2.79 s vs 6.03 s (the exact moments
  cost most of the general-design time). Identical for `cpus` 1, 2, 4;
  dense = `Matrix` = `slam` = `margin = 2`; `da_test()` identical to the
  direct calls.
- **Tests:** CRAN suite 678 before the merge and 689 after it (675 at
  the start), full suite 54,208 before the merge and 55,343 after it
  (`test-edger.r` 179; `test-limma.r` gains the rclr-trend case).
  Coverage of the new code before the last gap-filling tests: `R/edger.r`
  99.5%, `src/edger.c` 100%, `src/edger_glm.c` 97.3%, `src/ebayes.c`
  99.8% (the gaps then got tests; one unreachable Levenberg branch marked
  `nocov`). `R CMD check --no-manual --ignore-vignettes`: only the existing
  installed-size NOTE; the `-O2` build is warning-free. Fixture
  `edger.rds` 275 KB.
- **For item 99:** the `src/edger_glm.c` interface and what it still lacks
  (tagwise dispersions, weights, prior counts in `egl_fit()`) are listed
  at the end of "Decisions made while implementing (item 93)" above.
- **Open:** `robust = TRUE` (`fitFDistRobustly()`-style for the unequal
  estimator), `edger_lrt()` / `edger_exact()`, observation weights,
  tagwise / trended NB dispersions (`estimateDisp()`), and edgeR's legacy
  (`legacy = TRUE`) QL method.


## Decisions made while implementing `robust = TRUE`, `edger_lrt()` and `edger_exact()` (item 93 follow-up)

Asked for by the user on 2026-12-01, after item 93 landed. Clean room as
item 93: edgeR, limma and locfit (GPL) were run for their outputs only;
black-box tracing recorded base-R call arguments, and the numeric values
of the functions' frames where a call was intercepted (data, never code).

**The user's answers (one round):** `edger_exact()` reproduces
`estimateDisp()` (classic mode) + `exactTest()`, edgeR's current
User's Guide (not the older `estimateCommonDisp()` +
`estimateTagwiseDisp()` of the benchmarks); if locfit's tree or the robust
estimator could not be matched to about 1e-8, stop and ask (both were
matched); `robust` only in `edger()`.

**Settled from outputs:**

- **`locfitByCol()`** (edgeR's own C locfit, equal to `locfit(y ~ x, deg =
  0, alpha = span)`, 5e-16): nearest-neighbour bandwidth h(v) = the
  floor(span n)-th smallest |x - v|; tricube weights; vertices of a
  bisection tree on [min x, max x], a cell split while its length exceeds
  0.8 min(h) at its two ends; the local constant fits at the vertices,
  *linear* in between (degree 0 needs no slopes). Matched to 2e-16 with
  ties and unsorted x.
- **`maximizeInterpolant()`**: R's FMM spline (Forsythe, Malcolm & Moler
  1977; coded from the book) through the grid; the maximum of the cubic
  pieces on either side of the largest value (1e-13).
- **`estimateDisp(design)`**: features with at least 5 counts; grid
  0.1 * 2^(-10:10); the Cox-Reid APL at each, with the observations fitted
  at zero (y = 0, mu < 1e-4 in a fit at dispersion 0.05) left out and the
  design cut to independent columns; common = maximum of the summed rows;
  AveLogCPM recomputed **at the common dispersion** (the trend's covariate
  and the result's logCPM); trend = locfit of each grid column, span
  chooseLowessSpan(n, 50, 0.3, 1/3), maximized per feature; prior df from
  `squeezeVar(deviance / df, df, covariate = AveLogCPM)` of the GLMs at the
  trended dispersions, df = observations not fitted at zero minus the rank
  of their rows (limma 4 picks `fitFDist()` with its spline trend when every
  df is equal, else `fitFDistUnequalDF1()`); prior.n = prior.df / (n - p);
  tagwise = maximum of l + prior.n m; features with fewer than 5 counts get
  the trended value of the used feature with the smallest AveLogCPM (not an
  interpolation).
- **Classic mode** (no design): pseudo-counts by `equalizeLibSizes()` —
  each group's `mglmOneGroup()` mean lambda, `q2qnbinom(y, lambda L_i,
  lambda Lbar, phi)` with Lbar the geometric mean of the library sizes,
  clipped at 0; `q2qnbinom()` = the mean of the normal and the gamma
  quantile maps (lower tails below the input mean, upper above; 1e-14). The
  common CML: `optimize()` over delta in [1e-4, 100/101], tol 1e-6, of the
  summed conditional log-likelihood of the pseudo-counts at 0.01; pseudo-
  counts again at that dispersion; the grid's rows are the conditional
  log-likelihoods (summed over groups) at delta = phi / (1 + phi); then as
  the design path, the GLM for the prior df being ~ group.
- **`exactTest()`**: pseudo-counts at the tagwise dispersion from the
  pair's pooled mean, **not** clipped; the rounded group sums and the
  beta-binomial(S, n1 / phi, n2 / phi) conditional, p = min(1, 2 min(tails))
  (1e-12); when both unrounded sums exceed 900, `pbeta` with shapes n_j mu
  / (1 + phi mu), mu = S / (n1 + n2), continuity correction 0.5 on the
  unrounded sum (exact). logFC: each group's mean with prior counts 0.125
  L_i / mean(L) and library sizes L_i + 2 of them; logCPM = AveLogCPM.
- **`glmLRT()`**: LR from the prior-count-free fits at the tagwise
  dispersions; logFC from the prior-count fit (as `edger()`).
- **edgeR's unit deviance** (`nbinomUnitDeviance()`): 1e-8 added to y and
  mu; below dispersion 1e-4 the Poisson deviance minus phi (y - mu)^2 plus
  phi^2 (y - mu)^2 (y + 2 mu) / 3. Used for these two functions' deviances
  (it brought the exact test from 8e-8 to 1e-11); `edger()` keeps the exact
  deviance (its differences from edgeR are dominated by the moments).
- **`fitFDistUnequalDF1(robust = TRUE)`** (limma 4.0.0): the plain fit; F
  = x / scale; right and left tails of F(df1, df2); FDR = BH of twice the
  smaller tail; none <= 0.3: the plain fit, no outliers; else prior
  weights = the FDR where <= 0.3, 1 elsewhere, and the weighted refit
  (non-informative values: df1 as 1, missing x as 0; prior weights multiply
  the trigamma weights *and* the likelihood terms); df2.outlier = df2 log
  0.5 / log(min right p), one step d log 0.5 / log pf(F_i, df1_i, d) at
  that value; per value, right p over (rank(-F) - 0.5) / n (ties averaged),
  at most 1, made increasing in the order of the right p by the first block
  of an isotonic regression (the smallest running mean) and a running
  maximum after it; df2.shrunk = df2.outlier + (df2 - df2.outlier) times
  that. Matched to 1e-12 with and without a covariate, NA x and tiny df1.
  (A missing covariate makes limma itself fail.)

**Made while implementing:**

- `src/edger_disp.c` (new): `C_edger_disp()` runs both pipelines; the
  per-feature passes (zero fits, grid, AveLogCPM, deviances, LRT) run in
  threads, the sums, the locfit trend and the squeeze in a fixed order;
  `q2qnbinom()` and the beta approximation (Rmath's gamma and beta
  functions) on the main thread. The grid's APL fits are warm-started from
  the previous grid point (`egl_fit_from()`, `egl_apl_from()` added to
  `src/edger_glm.c`; converged fits, so results do not depend on it).
  `dg_locfit0()` is exported in `ecodive.h` for other smoothers.
- `src/ebayes.c`: prior weights in `eb_fit_fdist_unequal_df1()` (a new
  argument), `eb_fit_fdist_unequal_df1_robust()`, `eb_squeeze_var_robust()`
  and `EB_FIT_UNEQUAL_DF1_ROBUST` (`C_ebayes_squeeze` method 2, returning
  df_prior per feature and df_outlier); `C_ebayes_fit_ud1()` for tests.
- R: `edger(robust = FALSE)`; `edger_lrt()` (as `edger()`'s design,
  contrast and term-of-interest test, now shared through `edger_tests()`:
  the `lr_test` attribute is the joint chi-square test) and
  `edger_exact()` (groups as `metagenomeseq()`: two groups, or pick two
  with `contrast`; every group's samples enter the dispersions, as
  `exactTest(pair = )`); `DA_TESTS` rows `edger_lrt` (`glmlrt`,
  `edgerlikelihoodratio`) and `edger_exact` (`exacttest`,
  `edgerexacttest`); plots volcano, MA, rank and `'bcv'` (edgeR's
  `plotBCV()`). `da_term_covariate()` now handles results without a
  formula (it failed for `edger_exact()`).
- Not offered: `estimateDisp(robust = TRUE)`, other trend methods
  (`movingave`, `loess`, `locfit.mixed`), weights, `glmTreat()`.
