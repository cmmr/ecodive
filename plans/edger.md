# `edger()` (quasi-likelihood F-tests), later `edger_lrt()`, `edger_exact()`; `limma_voom()` and `limma()`

**Priority:** 101 (`limma_voom()`, `limma()`) and 105 (`edger()`) (added 2026-11-28). **Tier:** **clean room** throughout.
edgeR and limma are GPL, there is no permissively licensed port, and the
one piece of edgeR's pipeline already planned elsewhere (item 81's
dispersion estimation for ComBat-seq) is clean room too. Read
[README.md](README.md), [da_test.md](da_test.md),
[normalization_factors.md](normalization_factors.md) (item 43: TMM),
[batch_correction.md](batch_correction.md) (item 81: edgeR's dispersions
and `glmFit()` for `batch_combat_seq()`), [deseq2.md](deseq2.md) (item 61:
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
| rnanorm 2.3.0 (Python, Genialis; TMM, UQ) | **Apache-2.0** (`LICENSE`, PyPI classifier) | **provenance trap**: its TMM docstring says "This implementation is based on edgeR's" and a code comment says it follows what "edgeR implementation" does, so it was written from edgeR's GPL source. Not a port source without the user's OK (the same question deseq2.md asks about PyDESeq2); item 43's TMM stays clean room. **Tell the user** |
| R's `lowess()`, `approxfun()`, `pf()`, `pt()`, `optimize()` | R is GPL | output-only (`lowess()` written clean room by item 61); Rmath distribution functions called from R or on the main thread, as elsewhere in ecodive |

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
  edgeR's `normLibSizes(method = "TMM")`, item 43's clean-room TMM:
  offsets \eqn{\log(N_i f_i)}), `'none'` (\eqn{\log N_i}), or another
  size-factor norm of `size_factors()` (`'rle'`, `'rle_poscounts'`,
  `'css'`, `'gmpr'`), whose factors become offsets \eqn{\log d_i} (the
  edgeR User's Guide shows external normalizations entering as offsets).
  edgeR's `TMMwsp` (what Nearing et al. ran for voom) is not planned (item
  43: the manual's description is too thin for clean-room work).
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
   Item 81's `glmFit()` one-group path does the fitting.
3. **Common NB dispersion** from the top features by AveLogCPM
   (`glmQLFit.Rd`): \eqn{m = \min(\lceil sG \rceil, 10000)} features,
   \eqn{s = } `chooseLowessSpan(G * sqrt(n - p), small.n = 20, min.span =
   0.02)` = \eqn{0.02 + 0.98 (20 / (G\sqrt{n-p}))^{1/3}} (1 when
   \eqn{G\sqrt{n-p} \le 20}; `chooseLowessSpan.Rd`); \eqn{\phi} = their
   common dispersion, **capped at 4**. ✱ Confirm from outputs that "common
   dispersion" means `estimateGLMCommonDisp()`'s Cox-Reid APL maximum over
   those features (item 81 writes it), and how ties in AveLogCPM at the
   cutoff are broken.
4. **NB GLM fit** (`glmFit()`, item 81): per feature, \eqn{\log\mu_{gi} =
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
- **`lowess()`**: R's, written clean room by item 61
  ([deseq2.md](deseq2.md), step 12); whichever of items 61, this plan's
  voom, and `fitFDistUnequalDF1()` lands first writes it.
- digamma / trigamma: thread-safe versions exist in `src/dmm.c`
  (`dmm_digamma()`, `dmm_trigamma()`); move them to a shared header.

### What item 81 already plans, and what is new

| edgeR piece | Needed by | Planned in item 81 (batch_correction.md) |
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
| TMM (`normLibSizes`) | all count methods here | item 43, not 81 |
| R's `lowess()` | voom, `fitFDistUnequalDF1()` trend | item 61, not 81 |

The shared NB GLM, APL and common-dispersion code goes in
`src/edger_glm.c`; **whichever of item 81 and `edger()` lands first
writes it** (item 81 for ComBat-seq, or this plan), and the other reuses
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
  1e-10; `lowess()` against R's on random inputs at 1e-12 (item 61's test).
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
   serves metagenomeSeq; `edger()` needs item 81's GLM code and two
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
   used to settle item 43's TMM details (the same question as PyDESeq2 in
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
