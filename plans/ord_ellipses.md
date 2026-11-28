# Group overlays on ordination plots: `plot(ord, ellipses =, hulls =, spiders =)`

**Priority:** 68 (added 2026-11-28). **Tier:** formula (textbook
normal-theory regions and convex hulls; no reference code is ported). R
plotting only, no C. References checked 2026-11-28:

| Reference | Licence (how verified) | Use |
|:----------|:-----------------------|:----|
| vegan 2.7-8 `ordiellipse()`, `ordihull()`, `ordispider()` | GPL-2 (CRAN `DESCRIPTION`) | **output-only**; only the Rd page was read (rdrr.io): `kind = "sd"`, `"se"`, `"ehull"`; `conf` scales by the χ² quantile on 2 df; `spiders = "centroid"` or `"median"`; weights `w` used automatically for `cca` results |
| ggplot2 4.0.4 `stat_ellipse()` | MIT + file LICENSE (CRAN `DESCRIPTION`; `LICENSE`: "YEAR: 2025, COPYRIGHT HOLDER: ggplot2 core developer team") | **output-only: provenance trap.** Its own roxygen says "The method for calculating the ellipses has been modified from `car::dataEllipse`", and car is GPL (≥ 2). `R/stat-ellipse.R` (125 lines) was read while checking this. The one thing taken from it is a fact to be confirmed from outputs (✱): the radius is \eqn{\sqrt{2 F_{2, m-1}(\text{level})}}, the covariance is `stats::cov.wt()`'s (divisor m − 1), the default `type = "t"` uses `MASS::cov.trob()`, and no ellipse is drawn for fewer than 4 points |
| car 3.1-5 `dataEllipse()` | GPL (≥ 2) (CRAN `DESCRIPTION`) | output-only; Rd read (`levels = c(0.5, 0.95)`, `robust = TRUE` uses `cov.trob`) |
| MASS 7.3-66 `cov.trob()` (behind ggplot2's default `type = "t"`) | GPL-2 \| GPL-3 (CRAN `DESCRIPTION`) | output-only, if the user wants the robust kind (open question 2) |
| ade4 `s.class()` | GPL | docs only (rdrr.io): spiders (`cstar = 1`) and 1.5-sd inertia ellipses (`cellipse = 1.5`); the figure of Arumugam et al.'s enterotypes |
| matplotlib gallery `confidence_ellipse()` (`galleries/examples/statistics/confidence_ellipse.py`) | matplotlib licence (PSF-based; `LICENSE/LICENSE`) | not needed: an sd ellipse times `n_std` (default 3), what Python users draw; named in the docs |
| scikit-bio, Emperor | BSD-3 | not needed: neither draws group regions (Emperor's ellipsoids show the spread of jackknife replicates of each sample) |
| Friendly, Monette & Fox (2013), arXiv:1302.4881 | paper | **formulas** (data ellipse, eq. 8–9; the F approximation) |
| Existing ecodive code: `tp_ellipse()`, `tp_radius2()` in `R/ternary_plot.r`; `spatial_median()` in `src/permdisp.c` | MIT (ecodive) | **reuse** |

Read [README.md](README.md) first, and [biplot_scaling.md](biplot_scaling.md)
(the plot's other arguments) and [ternary_plot.md](ternary_plot.md) (its
`ellipses`, whose formulas this plan shares).


## What it is

An ordination coloured by group is the most common microbiome figure, and
most of them outline each group: an ellipse ("95% confidence ellipses"), a
convex hull, or a "spider" joining each sample to its group's centre.
`plot.ecodive_ord()` colours by `groups` today but draws no outlines, so
users fall back on vegan's `ordiellipse()` (which needs a vegan object) or
ggplot2.

The outlines mean different things, and papers rarely say which they drew:

| Overlay | What it shows | Where users get it |
|:--------|:--------------|:-------------------|
| Confidence ellipse (for the mean) | where the group's centroid probably is | vegan `kind = "se"` with `conf`; Hotelling's \eqn{T^2} region |
| Data / prediction ellipse | where most of the group's samples lie | ggplot2 `stat_ellipse()` (called "95% confidence ellipse" in most papers), car `dataEllipse()`, vegan `kind = "sd"` |
| Convex hull | the smallest convex polygon holding every sample | vegan `ordihull()`, ggplot2 + `chull()` |
| Spider | each sample's line to the group centroid or spatial median | vegan `ordispider()`, ade4 `s.class()` |

**Demand** (retrieved 2026-11-28, Europe PMC full text, 2022–26):
`("confidence ellipse" OR "confidence ellipses" OR stat_ellipse OR
ordiellipse) AND (microbiome OR microbiota) AND PUB_YEAR:[2022 TO 2026]`:
1,441; `(PCoA OR NMDS OR PCA) AND (ellipse OR ellipses) AND (microbiome OR
microbiota) AND PUB_YEAR:[2022 TO 2026]`: 5,760; `(PCoA OR NMDS) AND
("confidence ellipse" OR "confidence ellipses") AND ...`: 875;
`(ordihull OR ordispider OR "convex hull" OR "convex hulls") AND ...`:
246. For scale, `(PCoA OR NMDS OR "principal coordinate") AND ...`:
38,713. There is no defining paper; Friendly et al. (2013) has 94 OpenAlex
citations 2022–26 (W2169628183). **Demand 4** (over ~1,000 mentions; an
element of the field's default figure, short of the 7,000 band).
**Effort 1** (R only, over helpers that exist). **D − E = 3.**


## Names

No new function. New arguments of `plot.ecodive_ord()`; this file is named
after the headline argument, as [biplot_scaling.md](biplot_scaling.md) is
named after `scaling`.

- `ellipses`: the glossary's name, from `ternary_plot()` (item 54), plural
  because there is one per group. Its kinds widen here (below); `ternary_plot()`
  keeps its two unless the user asks (open question 6).
- `conf_level`: the glossary's name for the level, as in `ternary_plot()`.
  For the data and sd kinds it is a coverage level, not a confidence level;
  the docs say so rather than adding a second name.
- `hulls`, `spiders`: new, plural like `ellipses`, vegan's words
  (`ordihull`, `ordispider`, `spiders = "centroid"`). Add all three to
  [parameter_names.md](parameter_names.md) §1 when implemented.
- No masking: no new exports.


## Design

### Signature

New arguments go after `denominator`, before `...`, so no existing
positional call changes:

```r
plot.ecodive_ord(x, groups = NULL, data = NULL, axes = c(1, 2),
                 loadings = 10, biplot = TRUE, centroids = TRUE,
                 target = TRUE, legend = 'topright', col = NULL, pch = NULL,
                 scaling = NULL, links = NULL, type = 'samples',
                 numerator = NULL, denominator = NULL,
                 ellipses = 'none', conf_level = 0.95, hulls = FALSE,
                 spiders = FALSE, ...)
```

- `ellipses`: `'none'`, `'confidence'`, `'prediction'`, `'data'`, `'sd'`
  or `'se'` (table below). Abbreviations by `match.arg()`-style prefix,
  with `'s'` ambiguous (an error naming both).
- `conf_level`: strictly between 0 and 1; `NULL` allowed only for `'sd'` and
  `'se'`, meaning one standard deviation or error (vegan without `conf`).
- `hulls`: `TRUE` or `FALSE`.
- `spiders`: `FALSE`, `TRUE` (= `'centroid'`), `'centroid'` or `'median'`.

### Which points, which groups

- **Coordinates:** the points as drawn, `pts` from `ord_plot_scaling()` on
  the plotted `axes`, so the overlays follow `scaling` (vegan computes them
  on the scores of the plotted display in the chosen scaling too).
- **Groups:** `ord_plot_groups()`'s factor. The `NA` group (samples with no
  group) gets no overlay, as in vegan, which works over
  `names(table(groups))`. Unused levels get none. Without `groups` (and no
  stored `groups` attribute), one overlay for all the samples, as
  `ternary_plot()` does. Numeric `groups` (a gradient) get none, with
  `ternary_plot()`'s warning ("Numeric `groups` are drawn as a gradient, so
  no ellipses are drawn. Give factor(groups) for one per value.").
- **Colours:** each group's colour, `look$pal` from `ord_plot_look()`;
  without groups, `par('fg')` (or a single `col`).
- **One axis** (the strip chart of a one-axis `lda()`): overlays need two
  axes; a warning says they were not drawn (open question 5).
- **Weights:** none. vegan weights `cca` and `ca` centroids by the sample
  totals unless `w = NULL`; ecodive's `cca()` / `ca()` results don't store
  the row weights, so the docs list it as a difference (open question 4).
  Fixtures are made with `w = NULL` or on unweighted ordinations.

### Ellipses

For a group of \eqn{m} points \eqn{z_i} in the plane, with mean \eqn{\bar
z} and covariance \eqn{S = \frac{1}{m-1}\sum (z_i - \bar z)(z_i - \bar
z)^\top}, each ellipse is \eqn{\{z : (z - \bar z)^\top S^{-1} (z - \bar z) =
r^2\}}, drawn at 200 points as `tp_ellipse()` does (\eqn{\bar z + r\,U R},
\eqn{U} the unit circle, \eqn{R} = `chol(S)`). With \eqn{\gamma} =
`conf_level`, \eqn{F_{a,b}} the \eqn{\gamma} quantile of the F distribution
and \eqn{\chi^2_2} that of the χ² distribution on 2 df:

| `ellipses` | \eqn{r^2} | Region | Matches |
|:-----------|:----------|:-------|:--------|
| `'confidence'` | \eqn{\frac{2(m-1)}{m(m-2)} F_{2,m-2}} | Hotelling's \eqn{T^2} region for the group's mean | `ternary_plot(ellipses = 'confidence')` (exact, finite-sample) |
| `'prediction'` | \eqn{\frac{2(m+1)(m-1)}{m(m-2)} F_{2,m-2}} | holds one new sample of the group with probability \eqn{\gamma} | `ternary_plot(ellipses = 'prediction')` |
| `'data'` | \eqn{2 F_{2,m-1}} ✱ | approximately \eqn{\gamma} of the group's samples | ggplot2 `stat_ellipse(type = "norm")`, `car::dataEllipse()` |
| `'sd'` | \eqn{\chi^2_2}, or 1 with `conf_level = NULL` | the same, large-sample form | vegan `ordiellipse(kind = "sd", conf =)` |
| `'se'` | \eqn{\chi^2_2 / m}, or \eqn{1/m} | the mean, large-sample form | vegan `ordiellipse(kind = "se", conf =)` |

(\eqn{S/m} is the covariance of the mean, so `'se'` is the `'sd'` ellipse
shrunk by \eqn{\sqrt m}, as vegan's docs describe.) Friendly et al. (2013,
§3) give a third finite-sample form of the data ellipse,
\eqn{\frac{2(m-1)}{m-2} F_{2,m-2}}; the docs mention it but no reference
draws it, so it isn't offered. All kinds assume the points are roughly
bivariate normal, which ordination scores often aren't; the docs say so,
and that overlapping ellipses are not a test (point to `permanova()` and
`permdisp()`).

✱ The `'data'` radius and divisor, and vegan's covariance divisor (m − 1 or
m) for `'sd'` / `'se'`, are confirmed from outputs (Tests). vegan's
`summary()` gives each ellipse's centre and area, \eqn{\pi r^2
\sqrt{\det S}}, which settles both.

**Small groups.** An ellipse needs \eqn{m \ge 3} points whose covariance is
not singular (`tp_ellipse()`'s test: smaller eigenvalue above \eqn{10^{-10}}
times the larger). Groups that fail get no ellipse and one warning naming
them, `ternary_plot()`'s message ("No ellipse for 2 groups with fewer than 3
samples or collinear points: A, B."). ggplot2 draws none below 4 points;
ecodive draws the `'data'` kind from 3 (\eqn{F_{2,2}} is finite), and the
docs list that.

**Refactor:** move `tp_ellipse()` and `tp_radius2()` from
`R/ternary_plot.r` to `R/plot.r` as `plot_ellipse(Z, kind, conf_level)` and
`plot_ellipse_r2(m, kind, conf_level)`, with the new kinds; `ternary_plot()`
calls them unchanged (its tests must still pass bit for bit).

### Hulls

`grDevices::chull()` (base R) on the group's points; drawn with
`polygon(border = colour, col = NA)`. A group of two points, or collinear
points (hull area 0), is drawn as the segment between its two extreme
points; one point draws nothing. No warning: something sensible is drawn.

### Spiders

A segment from each point to its group's centre: the mean (`'centroid'`) or
the spatial median (`'median'`), the point minimizing the sum of Euclidean
distances, computed in the plane. Reuse `spatial_median()` from
`src/permdisp.c` (exact to full precision, as `permdisp(type = 'median')`):
expose it through a small `.Call` entry, `C_spatial_median(Y)` for one
group's m × 2 matrix (no threads needed). vegan's median stops early
(betadisper's is accurate to about 1e-5), so fixtures compare at 1e-5 and
the docs say ecodive's is exact. A one-point group draws nothing. The
centre itself is not marked: `centroids` already marks constrained
ordinations' factor centroids, which are different points (fitted, not
averaged in the plane), and the docs say so.

### Drawing

1. Compute every overlay before `plot_do()` and add their coordinates to
   `all_xy`, so `xlim` / `ylim` include ellipses that reach beyond the
   points (prediction ellipses usually do).
2. Draw after the points and before the arrows, centroids and legend:
   spiders (`segments()`, the group colour, `lwd = 1`), then hulls, then
   ellipses (`lwd = 1.5`). Outlines only (open question 3).
3. Subtitle: append "95% confidence ellipses", "95% data ellipses", "1-sd
   ellipses", "convex hulls", "spiders to medians", joined by "; " with the
   existing parts (`plot_pct()` formats the level).
4. The return value stays `x`, invisibly. An internal `ord_overlays(pts,
   g, ellipses, conf_level, hulls, spiders)` returns the shapes (a list of
   matrices per group and kind) for the tests.

### Other plots

- **`procrustes()`** results are `ecodive_ord`, so they get the arguments
  for free; so does `plot.ecodive_procrustes_test(type = 'fit')`, which
  passes `...` to `plot.ecodive_ord()`.
- **`pcoa_biplot()`** returns a plain matrix of feature scores that users
  draw over `plot(ord)` (its example), so the overlays come with that
  `plot(ord)` call; nothing to add.
- **`plot.ecodive_types()`** draws profiles, the criterion and VALENCIA
  scores, not an ordination. Community-type figures (Arumugam et al.'s
  spiders and ellipses) are `plot(pcoa(jsd(x)), et$type, spiders = TRUE,
  ellipses = 'sd')`; add that to `enterotype()`'s examples.
- **`ternary_plot()`** shares the ellipse helper but keeps its own two kinds
  and gets no hulls or spiders unless the user asks (open question 6).
- `plot.ecodive_envfit(add = TRUE)` and the other plot methods are not
  ordinations of samples: nothing changes.


## Reference implementations

Output-only fixtures (`data-raw/expected/ord_ellipses.r`; saved to
`tests/tinytests/expected/ord_ellipses.rds`): on `pcoa(bray(iris[, 1:4]))`
axes 1–2, on `rda(iris[, 1:4])` in vegan's scaling 1 (scores from
`vegan::scores(scaling = 1)`), and on a small table with a 3-sample group
and a 2-sample group:

- vegan `summary(ordiellipse(..., kind = 'sd'))`, `kind = 'se'`, each with
  and without `conf = 0.95`, `w = NULL`: centres and areas.
- vegan `summary(ordihull(...))`: areas, and the hull vertices from the
  returned object.
- vegan `ordispider(..., spiders = 'centroid')` and `'median'`: the centres
  (from the returned object's segment ends).
- ggplot2 `layer_data(ggplot(...) + stat_ellipse(type = 'norm', level =
  0.95))`: the drawn points per group; and `car::dataEllipse(...,
  levels = 0.95, draw = FALSE)`'s coordinates.

Compare shapes, not point lists: every reference ellipse point \eqn{p} must
satisfy \eqn{(p - \bar z)^\top S^{-1}(p - \bar z) = r^2} under ecodive's
\eqn{\bar z}, \eqn{S}, \eqn{r^2} (1e-10), and areas must agree (1e-10). This
avoids depending on the references' angles and segment counts.

The `'confidence'` and `'prediction'` kinds have no R reference besides
ecodive's own `ternary_plot()` (Hotelling's region is in every multivariate
text); test them against a direct formula and by simulation (below).


## Tests (`test-ord_ellipses.r`)

- Fixtures as above: vegan's sd / se centres and areas (1e-10), the
  ✱ divisor; hull areas and vertex sets (1e-12); spider centroids (1e-12)
  and medians (1e-5 against vegan; 1e-10 against a high-precision
  `optim()` of the sum of distances in the test); ggplot2 / car data
  ellipses by the quadratic-form check (1e-10).
- `plot_ellipse()` returns `tp_ellipse()`'s old output bit for bit for
  `'confidence'` and `'prediction'` (so `ternary_plot()` is unchanged).
- Coverage, at home only: 2,000 simulated bivariate normal groups of m = 10;
  the confidence region holds the true mean, and the prediction region a new
  draw, in 95% ± 1.5% of them (data simulated in the test with
  `set.seed()`; the plotting code itself draws no random numbers).
- Edge cases: groups of 1, 2 and 3 points and collinear points (which
  overlays appear, and the one warning); an `NA` group (no overlay);
  unused factor levels; numeric `groups` (warning, nothing drawn); no
  `groups` (one overlay); one-axis `lda()` (warning); `conf_level = NULL`
  with `'confidence'` (error); bad `ellipses`, `hulls`, `spiders` values
  (errors with messages); `xlim` covers the ellipses.
- Under `pdf(NULL)`: every ordination class draws with all three overlays,
  including `procrustes()`, `rda(scaling = 1)`, `pca(scaling =
  'covariance')`, and `plot(procrustes_test(...), ellipses = 'sd')`.
- No C threads, so no `cpus` test; `C_spatial_median` is serial.
- Smoke line: `pdf(NULL); plot(pcoa(bray(iris[, 1:4])), 'Species', iris,
  ellipses = 'confidence', hulls = TRUE, spiders = TRUE); dev.off()`.


## Docs

- `@param ellipses`, `conf_level`, `hulls`, `spiders` in
  `R/plot_ord.r`, and a details section **"Ellipses, hulls and spiders"**
  with the table of kinds, the formulas, the small-group rule, and:
  - what most papers call "95% confidence ellipses" (ggplot2's
    `stat_ellipse()` default) are data ellipses of the samples, not
    confidence regions for a mean; `'data'` is the normal-theory one, and
    `'confidence'` is the region for the mean;
  - neither is a test: use `permanova()` for differences in centroids and
    `permdisp()` for differences in spread;
  - "Differences from vegan and ggplot2": no weights for `cca()` / `ca()`;
    exact spatial medians; `'data'` drawn from 3 points (ggplot2: 4);
    ggplot2's default robust `type = "t"` not offered (unless open question
    2 says otherwise); ade4's `cellipse = 1.5` is an sd ellipse of radius
    1.5 with a divisor of m.
- Examples: one line each for `ellipses = 'confidence'`, `hulls = TRUE`,
  `spiders = 'median'`; `enterotype()`'s example gains the spider plot.
- NEWS entry under the version being developed. No new pkgdown entry
  (`plot.ecodive_ord` is already listed).


## Open questions

1. **Ask the user:** ship all five kinds (`'confidence'`, `'prediction'`,
   `'data'`, `'sd'`, `'se'`)? Each matches a reference exactly and costs a
   line; the alternative is three (`'confidence'`, `'prediction'`,
   `'data'`), dropping vegan's χ² forms. Should `ellipses = TRUE` be
   allowed, and if so mean `'data'` (what papers draw) or `'confidence'`
   (what the name says)? Recommended: five kinds, no `TRUE`.
2. **Ask the user:** ggplot2's default `stat_ellipse()` is `type = "t"`: a
   data ellipse from `MASS::cov.trob()`, the multivariate-t (ν = 5) location
   and scatter by iterative reweighting (Kent, Tyler & Vardi 1994). MASS is
   GPL, so this would be clean room from the paper and its outputs; and
   `cov.trob()` stops at `tol = 0.01` within 25 iterations, so matching it
   to 1e-10 needs its stopping rule settled from outputs. Add a `'data_t'`
   kind (most published figures use it), or leave it out?
3. **Ask the user:** filled ellipses and hulls (vegan's `draw = "polygon"`,
   `alpha`; ggplot2's `geom = "polygon"`)? If yes, one argument (say
   `fill = FALSE`, or a transparency in [0, 1]) and draw fills before the
   points so they stay visible.
4. **Ask the user:** weight `cca()` and `ca()` centroids and covariances by
   the sample totals, as vegan does by default? It needs those results to
   keep their row weights as an attribute (rule 1: a result).
5. **Ask the user:** on a one-axis strip chart, draw nothing (recommended)
   or each group's interval of the same kind?
6. **Ask the user:** give `ternary_plot()` the new kinds and `hulls` /
   `spiders` too, for consistency?


## Later

- vegan's `kind = "ehull"`: the minimum-area ellipse enclosing a group
  (Titterington 1975; Khachiyan's algorithm); cluster's `ellipsoidhull()`
  is GPL, so clean room.
- An exported function returning the overlays' coordinates, centres and
  areas (vegan's `summary()`), and `ordiareatest()`'s permutation test of
  their areas.
- Group labels at the centres; `ordicluster()`-style tree overlays.


## References

- Friendly, M., Monette, G., & Fox, J. (2013). Elliptical insights:
  understanding statistical methods through elliptical geometry.
  *Statistical Science*, 28(1), 1–39. doi:10.1214/12-STS402
- Fox, J., & Weisberg, S. (2019). *An R Companion to Applied Regression*
  (3rd ed.). Sage. (car's `dataEllipse()`.)
- Hotelling, H. (1931). The generalization of Student's ratio. *Annals of
  Mathematical Statistics*, 2(3), 360–378. doi:10.1214/aoms/1177732979
- Kent, J. T., Tyler, D. E., & Vardi, Y. (1994). A curious likelihood
  identity for the multivariate t-distribution. *Communications in
  Statistics – Simulation and Computation*, 23(2), 441–453.
  doi:10.1080/03610919408813180 (the algorithm of `MASS::cov.trob()`)
- Vardi, Y., & Zhang, C.-H. (2000). The multivariate L1-median and
  associated data depth. *PNAS*, 97(4), 1423–1426.
  doi:10.1073/pnas.97.4.1423 (the spatial median, as in `permdisp()`)
- Arumugam, M., Raes, J., Pelletier, E., et al. (2011). Enterotypes of the
  human gut microbiome. *Nature*, 473, 174–180. doi:10.1038/nature09944
- Oksanen, J., et al. (2026). *vegan: Community Ecology Package*, R package
  version 2.7-8. (`ordiellipse()`, `ordihull()`, `ordispider()`.)
