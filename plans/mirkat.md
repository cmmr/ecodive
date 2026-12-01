# `mirkat()`: microbiome regression-based kernel association test

**Priority:** 97. **Tier:** clean room. Write it from Zhao et al. (2015),
with p-values from Davies (1980) or Liu, Tang & Zhang (2009). MiRKAT (GPL)
and CompQuadForm (GPL) are output-only. Read [README.md](README.md) first.


## What it is

MiRKAT tests whether overall microbiome composition is associated with an
outcome (continuous or binary), adjusting for covariates.

- It turns each distance matrix into a kernel: K = −½ H D² H, made
  positive semi-definite.
- It computes a variance-component score statistic, Q = rᵀ K r, where r
  are the residuals of the covariate-only model (a linear model, or a
  logistic one for binary outcomes).
- Q is a mixture of χ² variables, so its p-value comes from Davies' method
  or moment matching. Permutation p-values are also possible.
- **Omnibus MiRKAT** combines several distance kernels (e.g. UniFrac
  variants and Bray-Curtis) by taking the minimum p-value, calibrated by
  permutation.

It's in demand in microbiome methods work.

**Scope:** only the original MiRKAT, for continuous and binary outcomes.
The rest of the family (MiRKAT-S for survival, MMiRKAT for multivariate
outcomes, GLMM-MiRKAT, MiRKAT-iQ and others) would be separate functions
named `mirkat_<variant>()`, later.


## Design

- **Signature:** `mirkat(dm, groups, data = NULL, formula = NULL, p_method = 'davies', permutations = 999L, seed = 0L, cpus = n_cpus())`.
  - `dm` is one dist, or a named list of dists for the omnibus test.
  - `groups` is the outcome: a vector, or a column name of `data`.
  - **The outcome type is inferred from `groups`,** not given by an
    argument (no other ecodive test asks for the variable's type, and
    `dist_test()` already checks it from the values):
    - numeric → continuous (a linear covariate model);
    - categorical with two categories → binary (a logistic model);
    - categorical with more than two categories → an error, saying that
      MiRKAT handles continuous and binary outcomes only.

    Document that a numeric 0/1 vector is treated as continuous, so a
    binary outcome should be a factor, character or logical vector. Record
    the inferred type in the result (`outcome`).
  - `formula` holds one-sided covariates (`~ age + sex`) over `data`.
  - `p_method` is `'davies'` (exact, as MiRKAT's default), `'liu'`
    (moment matching) or `'permutation'`.
- **Result:** an `ecodive_test` of class
  `c('ecodive_mirkat', 'ecodive_test')`: `statistic = c(Q = ...)`,
  `p_value`, `z` (`NA` unless permuted), `n_perm`, and `outcome`
  (`'continuous'` or `'binary'`, as inferred).
  - For several kernels: a `kernels` data frame of each kernel's Q and p,
    plus the omnibus p as the core `p_value`.
- **Wrapper:** joins `dist_test()` (it tests `dm` against one variable),
  with `groups` taking `numeric` or `categorical` (binary).
  - Add a `DIST_TESTS` row:
    `Microbiome Regression-based Kernel Association Test, mirkat, categorical numeric, kernelassociation`.
  - `dist_test()`'s group-type check must allow only two categories for
    `mirkat`. Add the same check in `mirkat()` itself, as part of
    inferring the outcome type.
- **Masking:** none (MiRKAT's is `MiRKAT`).


## Reference implementations: licensing traps

- **No permissive implementation of MiRKAT.**
- **Don't port `chi2comb` (limix, MIT) or `chiscore` (MIT).** Their READMEs
  say chi2comb repackages CompQuadForm's `davies`, which is GPL ≥ 2. The
  MIT label doesn't remove that.
- Davies' original `qfc.c` (AS 155) has no stated license, so it's
  unverified and should be treated as unavailable.
- **Write the p-value methods from the papers:**
  - Davies (1980): numerical inversion of the characteristic function.
    Write it from the paper's algorithm, not from any code.
  - Liu, Tang & Zhang (2009): four-moment matching to a scaled noncentral
    χ². Simple and robust, so a good first implementation.
  - Imhof (1961) as an alternative exact method.
- **Output-only fixtures:** MiRKAT 1.2.3 (GPL) `MiRKAT(y, X, Ks, out_type,
  method = 'davies' / 'liu' / 'permutation')`; CompQuadForm `davies()` and
  `liu()` for the mixture p-values themselves.


## Plotting

Follows [README.md](README.md) § "Result attributes and plots".

- The title is automatic: `new_ecodive_test(from = dv$title)` gives
  "Microbiome Regression-based Kernel Association Test of Bray-Curtis
  Dissimilarity" for one kernel.
- Store what the plot needs on the result (see Result).
- Omnibus over several kernels: no single input title, so the title is
  the method's name alone. The `kernels` table gets a `metric` column,
  each kernel's name in the `dm` list (else its `method`), for
  per-kernel labels.

## Tests

- Q equals the formula rᵀKr, computed in R in the test.
- The eigenvalues of the mixture are correct.
- Davies and Liu p-values match CompQuadForm's on fixed eigenvalue sets
  (stored as a fixture) at 1e-8.
- End-to-end p-values match MiRKAT for continuous and binary outcomes,
  with and without covariates, for one and several kernels. The outcome
  type comes from `groups` alone: a numeric `groups` matches MiRKAT's
  `out_type = 'C'`, and a two-category one its `out_type = 'D'`.
- Outcome inference: numeric → continuous; a two-level factor, character
  or logical → binary; three or more categories → a clear error; a
  numeric 0/1 vector → continuous (as documented).
- The permutation p-value agrees with Davies' statistically.
- Results are identical for any `cpus`; a smoke-test line.


## Docs

- An Rd page; a "Kernel tests" note in `vignettes/stat_tests.Rmd`; an
  entry in the reference index under Hypothesis Tests.
- NEWS.


## References

- Zhao, N., Chen, J., Carroll, I. M., Ringel-Kulka, T., Epstein, M. P.,
  Zhou, H., Zhou, J. J., Ringel, Y., Li, H., & Wu, M. C. (2015). Testing
  in microbiome-profiling studies with MiRKAT, the microbiome
  regression-based kernel association test. *American Journal of Human
  Genetics*, 96, 797–807.
- Davies, R. B. (1980). Algorithm AS 155: the distribution of a linear
  combination of χ² random variables. *Applied Statistics*, 29, 323–333.
- Liu, H., Tang, Y., & Zhang, H. H. (2009). A new chi-square approximation
  to the distribution of non-negative definite quadratic forms in
  non-central normal variables. *Computational Statistics & Data
  Analysis*, 53, 853–856.
- Imhof, J. P. (1961). Computing the distribution of quadratic forms in
  normal variables. *Biometrika*, 48, 419–426.


## Decisions made while implementing

1. **Two-session clean room for MiRKAT's p-values** (the repository
   owner's decision, 2026-12-01, as item 85's decision 21). Black-box
   tests identified `D2K()` (negative eigenvalues set to zero), the
   continuous `'davies'` test (Chen et al. 2016's small-sample exact ratio
   test, not Zhao 2015's asymptotic score test) and the Cauchy omnibus.
   They couldn't identify the binary `'davies'` rule with covariates
   (about 60 variants tried) or `'moment'`. So a separate session read
   MiRKAT 1.2.3's source and handed back only a mathematical specification
   (no code, identifiers or comments), verified against MiRKAT's outputs to
   ≤ 1.5e-15. This session, which never read the source, implemented it
   from that specification. No code was ported, so there is no
   `inst/COPYRIGHTS` entry. One slip to record: while checking whether
   MiRKAT uses R's RNG, this session printed one line of `MiRKAT`'s body,
   the `match.arg(method, choices = c("davies", "permutation", "moment"))`
   line, which says nothing beyond the documented argument choices.
2. **The binary `'davies'` test is MiRKAT's**, from the specification: c =
   Q/n (n, not n − d) subtracted from the n − d largest eigenvalues of
   P_w V^½ K V^½ P_w. With no covariates it equals the continuous test on
   the 0/1 outcome.
3. **`p_method`: `'davies'`, `'liu'`, `'moment'`, `'permutation'`.** The
   plan named `'liu'`, but MiRKAT 1.2.3 has `'moment'` instead. Once the
   specification pinned `'moment'` down (Satterthwaite with the efficient
   information for a continuous outcome; Lee et al. 2012's
   kurtosis-adjusted moments for a binary one), it was added. `'liu'` is
   kept, on the asymptotic score-test mixture (eigenvalues of PKP with
   Q = r'Kr/σ̂², or of P_w V^½KV^½ P_w with Q = r'Kr), matched to
   `CompQuadForm::liu()`.
4. **`omnibus = c('permutation', 'cauchy')`** was added, as in MiRKAT 1.2.3.
   As in MiRKAT, the permutation omnibus always uses permutation-rank
   p-values (ties averaged), whatever `p_method` is, so it matches MiRKAT
   exactly given the same permutations. The statistic is `c(min_p = ...)`
   (permutation) or `c(cauchy = ...)`.
5. **Exact p-values, not AS 155.** `'davies'` needs
   P(Σ wⱼ χ²_{hⱼ} > 0) for weights of both signs. ecodive computes it by
   Bromwich inversion of the moment generating function. The line runs
   through the saddle point on the side with the smaller tail, uses the
   substitution t = sinh(u), and the trapezoid rule is halved until two
   successive sums agree to 1e-14, with a rigorous bound on the truncated
   tail. That makes it exact to about 1e-12 relative, even in the far
   tail. MiRKAT calls `CompQuadForm::davies()` with acc = 1e-6, so
   `'davies'` p-values agree with MiRKAT to about 1e-7, not 1e-10. When
   AS 155 fails (low-rank kernels), MiRKAT reports p = 2; ecodive doesn't.
   The engine is tested against `imhof()` at 1e-14, `davies()` at
   acc = 1e-13 and closed forms (F distributions).
6. **Permutation p-values use MiRKAT's mid-rank rule**,
   (1 + #greater + ½#ties)/(B + 1), with ties within 1e-10 relative, not
   ecodive's usual (1 + #≥)/(B + 1). Then a permutation matrix drawn as
   MiRKAT draws its own (`t(replicate(B, sample(n)))` after `set.seed()`)
   reproduces its p-values exactly. `strata` and a supplied matrix work as
   in the other tests; `permutations = 0` gives NA.
7. **Thresholds relative to the largest eigenvalue** (1e-10 of it), where
   MiRKAT uses an absolute 1e-10, so that rescaling the distances doesn't
   change p-values. Upper-tail functions are used instead of 1 − F, so tiny
   p-values aren't rounded to 0. Both differ from MiRKAT only at the
   rounding level.
8. **MiRKAT quirks not reproduced:** p = 2 after a Davies fault; the
   sorted-position subtraction for indefinite kernels (ecodive's kernels
   are always made PSD, so it can't arise); and, for binary `'moment'`,
   dependence on the eigenvector basis when the kernel has repeated
   eigenvalues (e.g. Jaccard of samples with identical presence patterns,
   where mirkat() and MiRKAT can differ by ~1e-4). Fixtures avoid such
   kernels. `returnKRV` and `returnR2` are not offered.
9. **`kernels` is always present**, with one row for one distance matrix,
   so that `plot()` (`type = 'kernels'`: −log10 p per kernel, the omnibus
   line) works the same for one or several. For one distance matrix tested
   by permutation, the default plot is the null distribution (`q_perm`).
10. **`print()` and plot subtitles of every test now show a p-value when
    it isn't NA, even with no permutations** (mirkat's analytic p-values).
    For the other tests nothing changes, because their p-value is NA
    without permutations.
11. **Kernels as B Bᵀ.** Each kernel is kept as its factor B = U₊Λ₊^½ (n ×
    rank). The eigenvalues needed come from the rank × rank matrix
    (PB)ᵀ(PB), so no n × n projection is formed. Permuted statistics read
    each kernel's packed lower triangle in C, 16 permutations per pass.
12. **`groups` with more than two categories** is an error in `mirkat()`,
    and in `dist_test()`'s group-type check (`test_group_type()`).


## Outcome

Item 97, done 2026-12-01. Commit `86447ace` (work), then a merge and a
tick commit.

- **Reference comparisons** (fixtures from MiRKAT 1.2.3 and CompQuadForm
  1.4.4, `data-raw/expected/mirkat.r`). The cases cover continuous and
  binary outcomes, with no covariates, one, or two (one binary), and one
  kernel or three (Bray-Curtis, Jaccard, Euclidean). The largest |Δp|:
  - `'davies'`: 7e-8 (MiRKAT's `davies()` accuracy, acc = 1e-6);
  - `'moment'`: 2.5e-15;
  - `'permutation'` and the permutation omnibus: 0, given MiRKAT's own
    permutation matrix;
  - Cauchy omnibus: 7e-8 with `'davies'`, 8e-16 with `'moment'`;
  - `liu()`: 5e-15 relative;
  - the exact mixture tail vs `imhof()` at 1e-14: 1.7e-12 relative, on
    sets where CompQuadForm's `davies()` returns its p = 2 fault value
    too.
- **Speed:** 500 samples, three distance matrices, one covariate:
  - default (Davies + permutation omnibus, 999 permutations): 0.5 s, vs
    6.0 s for `MiRKAT()` plus 1.0 s for `D2K()`;
  - `p_method = 'permutation'`: 0.5 s, vs 5.0 s.
  - Identical for `cpus` 1, 2 and 4.
- **Tests:** CRAN suite 717 results (baseline 700); full suite 56,085
  (baseline 55,815), all passing on an -O2 install. `R CMD check
  --no-manual --ignore-vignettes` gave 0 errors, 0 warnings, and 3
  environment NOTEs. covr: `src/mirkat.c` 100%, `R/mirkat.r` 99%; the
  uncovered lines are Liu's noncentral branch, now `# nocov`.
