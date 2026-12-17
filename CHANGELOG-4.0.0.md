# easyRasch2jmv 4.0.0, detailed record

Companion to the NEWS entry, which carries the summary. Work plan and open
decisions in `dev/PLAN-easyRasch2-next-release.md` (section letters below refer
to it). Previous released version: 3.3.1. Built against easyRasch2 1.5.0 (CRAN
2026-12-15), `Remotes:` pinned to `dc6a580`.

Status: in development. This file records what is built. Sections still open
in the plan are listed at the end.

## Release basics (A)

- `DESCRIPTION` and `jamovi/0000.yaml`: version 4.0.0, date 2026-12-14,
  `easyRasch2 (>= 1.5.0)`. The `0000.yaml` header now says "Built against
  easyRasch2 1.5.0".
- **`eRm` dropped from `Imports:`.** No module code calls it, and
  `RMdifLR()` no longer uses it. `iarm` lists `eRm` under `Depends:`, so
  `eRm` still reaches the `.jmo` bundle through `iarm`.
- `multcomp` is NOT added yet, but is needed: the default forward anchor of
  `RMdifAnchor()` calls `psychotools::anchor()`, which requires multcomp at
  run time (found 2026-12-15, the plan said otherwise). Added with the
  anchored DIF analysis (B2).
- The package description in `DESCRIPTION` and `0000.yaml` no longer names
  "eRm for Andersen's LR test" or "asymptotic partial-gamma tests" (both gone
  upstream). It now reads "iarm for conditional infit, the asymptotic
  item-restscore test and the partial gamma coefficients".
- `R/utils-imports.R`: `iarm`, `psychotree` and `psychotools` added to the
  documented bundling-only imports, with a reference in
  `ignore_unused_imports()`. Module 4.0.0 removed the last direct `iarm::`
  call, so without the reference `R CMD check` would report `iarm` as an
  unused import. All three are runtime requirements of easyRasch2 functions
  the module calls, and `iarm` and `psychotree` are only in easyRasch2's
  `Suggests:`, so the bundle gets them only through this declaration.

Not done yet: the `lrdif.a.yaml` description and the `0000.yaml` and README
entries for Andersen LR-test DIF still mention `eRm::LRtest()`. They are
rewritten with section B.

## Bootstrap p-value iteration notes (C)

easyRasch2 1.5.0 studentizes the observed and simulated statistics together,
so the Westfall-Young familywise error rate is nominal at any number of
iterations. The module notes said otherwise.

- **`pvalue_iteration_caveat()` rewritten** (`R/utils-validation.R`). It
  mirrors the package's `.iteration_note()`, `.error_rate_sentence()` and
  `.seed_flag_sentence()` (`easyRasch2/R/utils-multiplicity.R`):
  - below 400 iterations: "below the recommended 400", the error rate is
    controlled at any number of iterations, flags whose corrected p-value is
    close to .05 may change with the seed,
  - 400 to 999: the error rate is controlled at this many iterations, flags
    close to .05 can still change with the seed,
  - 1000 and above: silent.
  Under `fdr_bh` / `fdr_by` the sentence says the FDR is controlled once the
  correction can flag anything, and that flags may change with the seed even
  away from .05, since each adjusted p-value depends on all raw ones.
- **Signature change:** `floor` is gone (400 now applies to every analysis,
  so the Q3-only generic branch with "at least 1000" is gone too). New
  arguments `correction` and `unit` ("items" or "item pairs"). Call sites:
  Conditional Item Infit, Item-Restscore Correlations, Q3 (`unit = "item
  pairs"`), Partial Gamma DIF, and **new in Partial Gamma Local Dependence**,
  which had no caveat on the p-value path before. With p-values on, Partial
  Gamma LD now drops `iteration_note()` in favour of the caveat, as the other
  analyses already did.
- **No "liberal" wording** anywhere in these notes (house rule, and no longer
  true).
- `iteration_note(corrected = TRUE)` now says "at least 400, and 1000 to 2000
  for a final analysis, so that flags close to the cutoff do not change with
  the seed". Its roxygen no longer calls 400 an error-rate floor.
- **Westfall-Young attrition footnote in Partial Gamma LD.** The package
  messages when the step-down used fewer than 95% of the simulated datasets
  (those where every pair's gamma could be computed), which also raises the
  smallest attainable corrected p-value. The module now keeps that message
  and shows it as table footnote `wy` on both direction tables. The note is
  removed (`setNote("wy", NULL)`) on the interval path and when the message
  does not occur. Dynamic CFA Fit-Index Cutoffs does not use bootstrap
  p-values in the module, so the message cannot occur there. Partial Gamma
  DIF gets the same footnote with section G5.
- **New helper `quiet_keep_messages(expr, pattern)`** in
  `R/utils-validation.R`. It suppresses warnings and messages like the usual
  `suppressWarnings(suppressMessages(...))` wrapper, but collects messages
  matching `pattern` (rlang bullet lines joined into one string, bullet
  symbols stripped) and returns `list(value, messages)`.
- Tests: `test-helpers-notes.R` rewritten for the new tiers, the correction
  and the unit. Two expectations in `test-behavior.R` (infit and Q3 p-value
  notes) updated.

## Reliability (E, G3)

- **Curve table rows show the median.** "Average SEM (logits)" and "Average
  test information" become "Median SEM (logits)" (`sem_median`) and "Median
  test information" (`1 / sem_median²`). The package draws these medians as
  the flat reference lines in the figure since 1.5.0, so the table and the
  figure disagreed. The root mean error variance (`sem_average`) is dominated
  by respondents beyond the items. A new footnote `sem` says what the row is
  and that the earlier value differs. **Values change.**
- **`RMreliabilityCurve(output = "list")`** replaces the dataframe call whose
  summary was read from attributes. The table reads `curve_res$summary` and
  `curve_res$benchmark_range`. `curveCache` stores `curve_res` instead of
  `curve_df`. A cache saved by an earlier module version has no `curve_res`
  and is recomputed, never misread.
- **Dropped bootstrap resamples are reported.** easyRasch2 1.5.0 messages how
  many resamples were dropped and why (usually a lost lowest or middle
  category, naming the item). Kept with `quiet_keep_messages()` and shown as
  footnote `bootdrop` on the Reliability Estimates table, and as `banddrop`
  ("Bootstrap band: ...") on the curve table. Both are cached with the
  results they belong to (`relCache$boot_drop`, `curveCache$band_drop`).
  Checked on a 60 x 4 dataset with a rare lowest category in one item: "29 of
  100 bootstrap resamples were dropped. The interval uses the remaining 71.
  29 lacked a response category that the full data have (A in 29), ..."
- The comment on the all-NA pre-drop no longer says the bundled easyRasch2
  cannot fit such rows. The drop stays because the note reports n used.
- `RMreliabilityCurve()` now stops on fewer than 2, repeated or `NA` `items`.
  The module never passes `items`, so this cannot be reached from jamovi.

## Dynamic CFA Fit-Index Cutoffs (F, G4)

- **No unscaled fallback.** `extract_cfa_fit()` (the observed-fit helper used
  only when the simulation fails) returned the unscaled CFI/RMSEA when the
  scaled one was missing. It now returns `NA`, as the package does, so the
  module never shows an index on a different metric from the one the cutoffs
  use. **Values change only for data where lavaan cannot compute a scaled
  index.**
- **"not tested" in the Flagged column.** `RMdimCFA()`'s `Flagged` is logical
  from 1.5.0, with `NA` when the observed scaled index could not be computed.
  The module showed that as an empty cell, which reads as "not flagged". It
  now shows "not tested", as the package kable does, with a footnote
  `nottested` explaining it (removed when no index is affected).
- The module offers only WLSMV and ULSMV and already requires 4 items, so the
  package's new estimator and item-count checks need no module change.

## `Flagged` column rename (G4)

easyRasch2 renamed `flagged` to `Flagged` in `RMdifGamma()`,
`RMlocdepGamma()`, `RMdimMartinLofResiduals()` and `RMpersonFit()`. Reading
the old name returned `NULL`, so nothing was flagged and no error was raised.

- `personfit.b.R` (count and output variable), `locdepgamma.b.R` and
  `partgamdif.b.R` now read `Flagged`.
- Tests that compared with `pkg$flagged` updated (`test-behavior.R`). Those
  comparisons are what caught the rename: Person Fit failed with "replacement
  has length zero", Partial Gamma LD flagged nothing on the simulation path.

## Lists instead of attributes (G3)

- PCA of Standardized Rasch Residuals: `RMdimResidualPCA(output = "list")`,
  reading `$components` and `$variance`. Same values as the dataframe output
  (checked).
- Tree-Based DIF: effect-size type from `res$effect_size` (the list it
  already requested) instead of `attr(res$table, "effect_size")`.
- Person Parameters keeps `attr(res, "prior")`: the package added no list
  output there (user decision upstream).
- Person Change reads only `attr(res, "condition")` of a `try-error`, which is
  base R, not package output.

## Partial Gamma Local Dependence: iarm workaround removed (G)

The module joined SE and Wald CI columns from a direct `iarm::partgam_LD()`
call when the package dataframe lacked them (easyRasch2 1.0.0). Every
supported release has them, so the block is deleted. The module now calls no
`iarm::` function.

## Identical-items check (bug fix)

`identical_item_pairs()` tested `cor(x, y) == 1`. In the container
`cor(x, x)` returns 0.99999999999999989, so two identical items went
undetected: the two-item stop in `prepare_item_data()` did not fire and
`duplicate_items_note()` returned `NULL`. Now `cor > 1 - 1e-12`. Found
through two test failures (`test-helpers-sparse.R:35`,
`test-helpers-validation.R:41`) that were not caused by the package update.
Whether jamovi's own R build is affected depends on the platform's floating
point, so the fix matters for users even where the host tests passed.

## Conditional Item Infit (Multiple Imputation) (G7)

Files: `jamovi/iteminfitmi.{a,r,u}.yaml`, `R/iteminfitmi.b.R`,
`R/iteminfitmi.h.R` (edited by hand, see below), `jamovi/0000.yaml`,
`README.md`, tests in `test-smoke.R` and `test-behavior.R`. Decisions G7-a
to G7-g are recorded in the plan.

easyRasch2 1.5.0 rebuilt `RMitemInfitCutoffMI()`. Each iteration simulates
a dataset from one completed dataset, deletes the cells that are missing in
the real data, imputes it again with the settings stored in the `mids`
object (method, m, maxit, predictors) and pools. It refuses a `mids` that
records no mice iterations, which is what the module's `as.mids()` rebuild
produced, so the module's cutoffs failed against 1.5.0.

- **The `mids` from `mice()` is passed directly.** The `complete(long)` to
  `as.mids()` round trip is gone. The `polr` retry with doubled `maxit`
  still works: the `mids` records the retry's `maxit`, the simulation
  repeats it, and the retry note now says so.
- **`auxVars` removed** (a.yaml, u.yaml, every `clearWith`, description,
  code). `mice()` runs on the items only.
- **Bootstrap p-values**, as in Conditional Item Infit: `pValues` (default
  on) and `correction` (fwer, fdr_bh, fdr_by) nested under
  *Simulation-based cutoffs*, `pValue` / `pAdjusted` columns, `.init()`
  sets the adjusted-p title, `use_pvalues` gated on `computeCutoff`
  (stale nested option), `misfit` / `pvalues` / both-directions
  footnotes, `ferreira2024` and `westfallyoung1993` in the table refs.
- **Defaults:** method `pmm` (listed first), `maxit` 5, HDCI 95,
  iterations 400 with the title "Number of simulation iterations".
  The maximum stays 5000.
- **Caching:** only the simulation is cached, in the plot state with
  `run_cutoff_simulation(cached =, sig =, keys = list(df = df_items))`.
  The signature is method, m, maxit, seed, iterations and HDCI width.
  `mice()` and `RMitemInfitMI()` rerun on every run (deterministic, under
  a second), so `pValues`, `correction` and `sortByInfit` do not rerun the
  simulation. The hidden `simCache` element is removed. The `mids` is not
  stored, since it can exceed the 500 KB state limit. The state for 4
  items, 100 iterations and m = 3 is 27 KB.
- **Warnings from `RMitemInfitMI()`:** per-imputation fit failures are
  counted as before. The warning naming items whose response category was
  missing in some imputations is shown as footnote `catskip`. Both reduce
  the "successful imputations" count in the note.
- **Notes:** the HTML note says the expected ranges (and p-values) come
  from N simulated datasets "each imputed again with the same mice
  settings (m, maxit) and pooled, so they include the imputation". The
  word "stacked" is gone. Lost iterations are reported with their reasons
  from `cutoff_res$failures` (new private `.lostIterationsNote()`, used
  here instead of `iteration_attrition_note()`). With the simulation off,
  the note says it takes minutes (about 1.5 minutes for 9 items and 250
  respondents at the defaults, from the package documentation). The SE
  footnote ends with "base fit decisions on the simulation-based p-values
  rather than on the SE".
- **Plot:** still drawn by the module, since `RMitemInfitPlot(data =)`
  would overlay the complete-case infit (G7-g: no package change). The
  outer segment is `cutoff_res$item_cutoffs` (the table's interval), the
  inner 66% segment is `ggdist::hdci(.width = 0.66)`, and the dot shading
  uses `point_interval = "median_hdci"` with `.width = c(0.66,
  hdci_width)`, as in the package plot. Before, the plot drew fixed
  0.1/99.9% and 16.7/83.3% quantiles while the table used a 99% HDCI.
  Canvas 500 x 600, as Conditional Item Infit (was 400 x 500). Caption
  "Pooled infit of N simulated datasets, each imputed again ...", plus the
  package's interval sentence. Checked by rendering: the segment ends
  equal the table's Lower/Upper to all digits.
- **`iteminfitmi.h.R` was edited by hand.** `jmvtools::prepare()` cannot
  run in the container (its bundled node binary is x86-64, the container
  is aarch64). The edit follows `iteminfit.h.R` for the new options and
  columns. Run `jmvtools::prepare(".")` on the host from the module root
  before building, which regenerates it.
- **Tests:** smoke test with `polr`; smoke test with a successful
  simulation (the gap that let the 1.5.0 failure through); module ==
  `RMitemInfitMI()` / `RMitemInfitCutoffMI()` on the same `mids` and seed
  (pooled infit, SE, interval, p, adjusted p, flags, all `identical()`);
  p-value column visibility including a stale `pValues`; and a
  tampered-cache probe (display options reuse the cache, a changed
  `maxit` recomputes).

## Module-drawn figure captions (bug fix, found during G7)

`er2_caption()` (`R/utils-theme.R`) joined wrapped lines with a bare `\n`.
The caption element is `ggtext::element_markdown()` when ggtext is
installed (it is in `Imports:`), and markdown renders a bare `\n` as a
space, so every module-drawn caption came out as one long line running off
the canvas: Item Infit MI, Bootstrap Item-Restscore, Item Probability
Curves (dichotomous view), Partial Gamma DIF, Martin-Löf, Person Change,
Person Parameters and Residual PCA. Package-drawn figures were not
affected.

Now mirrors easyRasch2's `er2_caption()`: lines joined with `"  \n"` (a
CommonMark hard break, which `element_text()` also renders as a break),
italic "*Note.*" prefix under markdown. One addition over the package: a
`\n` inside `text` is kept as an intended break, with each line wrapped
separately (callers use it between sentences about different things, and
`strwrap()` alone would have merged them). The width check measures the
plain prefix. Checked by rendering the Item Infit MI figure on the 500 x
600 canvas and a caption containing "p < .05". Test added in
`test-helpers-notes.R`. No NEWS entry (cosmetic).

## DIF Tests (LR and Anchored) (B, B2)

Replaces *Andersen LR-test DIF*. Design agreed 2026-12-15 (plan, "B + B2
AGREED DESIGN"). The analysis keeps the `lrdif` ID, so saved analyses open
(jamovi drops the removed options `level`, `cutoff`, `sortByMaxDiff`,
`showFigure` and `confLevel`). Analysis version 1.0.0 -> 2.0.0.

Why: easyRasch2 1.5.0's `RMdifLR()` reports only Andersen's LR test. Its
old per-group table compared locations centred within each group, which
shows artificial DIF in items without DIF when the DIF is unbalanced
(rasch_book DIF chapter, Study 1). The per-item comparisons moved to
`RMdifAnchor()`.

- **Groups.** Reference and focal level pickers (`refLevel`, `focalLevel`,
  jamovi `Level` options, the first in the module). Unset or stale pickers
  fall back to the first group and the first other group. Respondents in
  other groups are set to `NA` before the `RMdifAnchor()` call, and a note
  names them. The same group in both pickers hides the anchored tables and
  says so.
- **Tests** (tick boxes, each its own table and correction family): item
  locations (on), threshold locations, threshold spacing, and Andersen's LR
  test over all groups (off). The LR test is never titled "Any DIF"; its
  footnote says it needs no anchor, does not say which items differ, that a
  non-significant result does not show that DIF is absent, and that it
  rejects for DIF of any size in large samples.
- **Settings:** anchor (forward consensus over 100 orderings, or the Gini
  anchor point), correction (single-step, Holm, BH; `padjusted_title()`
  gained `holm`), seed 20260113 (package default), sorting (|DIF|, or
  chi-square for spacing, as the package's internal sort).
- **Columns:** DIF, 95% CI, p, adjusted p, Flagged ("beyond cutoff", adjusted
  p < .05), Anchor role ("anchor", or "anchor, not tested" for the Gini
  anchor item), Inclusion (forward only, `visible: (anchor:forward)`). SE and
  z opt-in (`showSE`).
- **Footnotes:** direction and linking, the assumption that most items are
  free of DIF, anchor method and items, items with inclusion between .4 and
  .6 (same rule as the package message, restated without R argument names),
  the correction within the table, uncorrected CIs, n per group and who was
  left out. Missing responses are kept (CML), a change from the old
  analysis, which dropped incomplete rows.
- **References** set per option in `.init()` via `setRefs()`: Glas &
  Verhelst (1995), Kopf et al. (2015a, b) or Strobl et al. (2021), and
  Hothorn et al. (2008), Holm (1979) or Benjamini & Hochberg (1995). Andersen
  (1973) on the LR table. Eight entries added to `00refs.yaml`, checked
  against `rasch_book/references.bib`. glas1995 is chapter 18, "Tests of fit
  for polytomous Rasch models" (pp. 325-352), as supplied by the user; the
  rasch_book DIF chapter cites chapter 5, "Testing the Rasch model"
  (pp. 69-95). Holm's JSTOR URL confirmed by the user.

## Reference corrections (checked against rasch_book/references.bib)

- `henninger2025`: Sengewald, not Debelak; DOI `10.1007/s41237-024-00252-3`
  (bib and the article PDF). `henninger2024`, the OSF preprint of the same
  paper, removed; Partial Gamma DIF now cites `henninger2025`.
- `christensen2002`: DOI `BF02295131` (bib, easyRasch2 docs).
- `johansson2026_cutoffs`: preprint version `_v4`.
- `johansson2025_detecting`: volume and issue `3(18)` added.
- `R/00jmv.R` rebuilt from `00refs.yaml` (it lacked the eight new
  entries).
- **Errors** (empty category in a group, failed CML fit, no item with two
  thresholds) go into the affected table with `setError()`, not a stop, so
  the other tables and the tile plot still appear. Package text that names
  R functions or arguments (`RMplotTile(...)`, `level = "item"`) is
  restated for jamovi.
- **Figures:** the package's difference plots per ticked level, threshold
  distances by group, the Gini criterion plot (each via
  `RMdifAnchor(output = "ggplot")`), and the tile plot over all groups.
  Heights scale with the number of rows.
- **Caching:** hidden `difCache` element (Reliability pattern), keyed on the
  options the fits depend on and on the data. Sorting, SE columns and plot
  options do not refit (checked: zero `RMdifAnchor()` calls on a warm
  cache).
- **`multcomp`** added to `Imports:` and pinned in `R/utils-imports.R`: the
  forward anchor stops without it (`psychotools::anchor()`).
- Header `R/lrdif.h.R` generated in the container by a script that mimics
  jmvtools (scratchpad `gen_header.R`). **Regenerate on the host** with
  `jmvtools::prepare(".")`.
- Checked: all tables identical to `RMdifAnchor()` / `RMdifLR()` on the
  PHQ-9 data and the bundled DIF data, three groups with explicit picks,
  Gini with Holm, sorting, an empty category, dichotomous items. Five new
  behaviour tests, smoke test rewritten.

## Partial Gamma DIF: no asymptotic test (G5, G2 for this plot; analysis later removed, see below)

easyRasch2 1.5.0 removed `lower`, `upper`, `padj_bh` and `Significance` from
`RMdifGamma()` (without DIF, 15 dichotomous items had at least one BH flag
in 9-15% of datasets). The module read those columns, so the analysis
failed ("attempt to set an attribute on NULL"). Decisions 2026-12-15:

- **G5-a: simulation stays off by default** (as in the other six simulation
  analyses). Without it the table shows gamma (and SE), the Flagged column
  is hidden, and a footnote says partial gamma is an effect size, why no
  test is shown, and to enable *Simulation-based cutoffs*.
- **SE stays opt-in**, option retitled "SE" (was "SE and 95% confidence
  interval").
- **Plot: easyRasch2's `RMdifGammaPlot()`** replaces the module plot, whose
  intervals were percentiles (66% and 0.5-99.5%) rather than the table's
  HDCI, and which drew the removed Wald CI. The caption is replaced, since
  the package caption names `RMdifGamma()` and says flags use p-values
  (untrue with p-values off). Height scales with the item count. The plot
  state keeps `use_pvalues` for the caption.
- Columns `lower`, `upper` and `padjBH` removed (`partgamdif.r.yaml`, header
  hand-edited). The simulation-failure notice now says the table shows "the
  partial gamma coefficients without a test".
- Descriptions (`partgamdif.a.yaml`, `0000.yaml`, header) say there is no
  test without the simulation.
- New footnote, shown in every run, on artificial DIF (user-approved
  2026-12-15): the total score includes the DIF items and has no anchor, so
  DIF in one item shifts the others' coefficients the opposite way, the
  correction does not prevent it, and flagged items should be tested with
  DIF Tests (LR and Anchored). Before, only the `RMdifGamma()` help page
  said this.
- Conditional ICC: the panel gamma is described as "an effect size, not a
  test" (`cicc.a.yaml`, `cicc.b.R`, header). The package changed the panels
  itself.
- Checked on PHQ-9 (9 items, gender): gamma and flags identical to
  `RMdifGamma()` with p-values on and off. Tests updated: the three
  asserting the asymptotic columns now assert that there is no test
  without the simulation.

## Simulation-plot captions say what the table flags on (G2 follow-up)

The package captions of Item Infit, Item-Restscore, Q3 and Partial Gamma LD
end with "RMxxx() flags by adjusted p-values by default." In jamovi that
names an R function and is wrong when *Bootstrap p-values* is off (the table
then flags on the expected range). New helper `er2_flag_caption()`
(`R/utils-theme.R`) removes the sentence and adds "Items (Pairs) are flagged
in the table on the adjusted p-value." or "... when the observed value is
outside the expected range.", from the `pValues` option. User decision
2026-12-15: replace or remove the sentence, never hardcode it.

Checked at the same time: module defaults match the package (p-values on,
familywise correction, in every analysis with simulation p-values; Residual
PCA and CFA leave p-values off as the package does).

`er2_caption()` now wraps the body at the width minus the prefix, as the
package does. The earlier version wrapped prefix and body together at 90,
so lines ran up to 7 characters wider than the package's and the restated
captions were cut off at the right edge of the 500 px canvas. All
module-drawn captions are slightly narrower.

## Bootstrap Item-Restscore removed (D)

User decision 2026-12-15. `RMitemRestscoreBoot()` classifies items in each
bootstrap draw with the asymptotic `iarm::item_restscore()` test, which is
miscalibrated under the Rasch model (rasch_book chapter
`restscore-asymptotic-null`: with 20 dichotomous items at n = 150, at least
one BH flag in 13.5% of datasets that fit the model; underfit tail rejects
0.2-1.2% against a nominal 2.5%). The flag rates inherit that, so the
analysis is not a reliable test. Item-Restscore Correlations with
simulation-based cutoffs is the test to use.

Removed: `R/bootrestscore.b.R`, `R/bootrestscore.h.R`,
`jamovi/bootrestscore.{a,r,u}.yaml`, its `0000.yaml` entry, README entry
and smoke test. Archived in `dev/archive/bootrestscore-4.0.0/` (restored
from git commit 91e614b, unedited since; README with restore steps). Plan section D (iteration
denominators, D1 notice) is moot. NEWS links the chapter. jamovi shows
saved analyses of it as unavailable. The easyRasch2 function stays.

## Partial Gamma DIF removed (after G5)

User decision 2026-12-15, after the G5 update. Unpurified partial gamma
conditions on a total score that includes the DIF items and has no anchor,
so its flags can come from DIF in other items, and the correction does not
prevent that. DIF Tests (LR and Anchored) answers the per-item question
with an anchor, and Tree-Based DIF reports partial gamma with iterative
purification. The module need not include every package function.

- **Archived** in `dev/archive/partgamdif-4.0.0/` (excluded from the build):
  the five source files as updated under G5, its `0000.yaml` entry, README
  entry, the two test files at removal, and a README with restore steps.
- Removed from `R/`, `jamovi/`, `0000.yaml`, README, `NAMESPACE` (two
  exports), and the tests (two whole behaviour tests, one smoke test, and
  its parts of four shared tests).
- Tree-Based DIF's A/B/C footnote now points to DIF Tests (LR and Anchored)
  for a pre-specified grouping (`diftree.b.R`, `diftree.a.yaml`, header).
- `er2_wrap_labels()` (`R/utils-theme.R`), unused once its two callers
  were gone, was deleted (user-approved); a copy is in the partgamdif
  archive.
- Kept: Partial Gamma Local Dependence, the partial gamma label in
  Conditional ICC panels, and `iarm` (infit, item-restscore, LD).
- The G5 section above records the state of the archived code.

## Tree-Based DIF defaults (B4)

- `purification` default `false` -> `true`, `pAdj` default `none` -> `fdr`
  (`diftree.a.yaml`, `diftree.h.R` hand-edited in four places: options
  class and wrapper). Matches `RMdifTree()` in easyRasch2 1.5.0. jamovi
  stores option values in saved analyses, so only new analyses change.
- PHQ-9 by gender: old defaults q1 B, q2 C, q5 B; new defaults q1 B, q2 B,
  all else A, identical to `RMdifTree()` with its defaults.
- The partial gamma class footnote now says when p-values are not adjusted
  (as the package caption does) and why, citing Henninger et al. (2025),
  already in the analysis refs.
- No footnote on the calibration of the tree's tests (user decision
  2026-12-15). Henninger et al. (2023, 2025) simulated the trees without
  DIF: splits in about 5% of datasets for n >= 500, and the A/B/C
  classification acts only after a split. The Partial Gamma DIF removal
  NEWS entry was reworded so the tree is not offered as a test for a
  pre-specified grouping.
- New behaviour test: defaults equal the package formals, classes equal
  the package under both default sets on PHQ-9, and the footnotes. The
  existing comparison test calls the package with its defaults, so it now
  compares like with like.

## Input checks (G)

Probe of every analysis on altered copies of the test data (one item, an
`Inf`, an empty middle category, an empty lowest category in one item,
a highest category only in incomplete responses):

- **One item:** every analysis says how many items it needs (module
  checks, run before the package).
- **Empty middle or lowest category:** every model-based analysis stops
  with the package's message naming the item and category, prefixed by
  the module's "Error in ...". DIF Tests shows it in its table. Dynamic
  CFA and Partial Gamma LD show it as the simulation-failure notice (their
  observed statistics need no Rasch model). Conditional ICC fails when the
  plot is drawn, and jamovi shows the package message for the analysis.
  Tree-Based DIF and `RMlocdepGamma()` without cutoffs run, as the package
  functions do.
- **Highest category only in incomplete responses:** Conditional Item
  Infit and Item-Restscore stop with the package message (complete-case
  tests). Other analyses use all respondents and run. New NEWS bullet and
  behaviour test.
- **`Inf`, duplicated names, non-numeric columns:** cannot reach the
  module from jamovi (jmvcore rejects `Inf`, jamovi column names are
  unique, factors are converted by `to_numeric_responses()`).
- **Nothing removed.** The module's own checks (factor conversion,
  all-`NA` columns, codes above 20, 1-based shift, no variation, two
  identical items) run before the package and cover jamovi-specific
  inputs; none duplicates a package message the user would otherwise see.

## Person Change: critical values and description (G8, G9)

Decided 2026-12-15: one list for the critical values, three choices.

- `conditionalCrit` (Bool, default false) replaced by `critical` (List):
  `respondent` (default, as `crit_scope` in `RMpersonChange()`), `pooled`,
  `conditional` (`critical = "conditional"`, Fischer 2003, mid-P). The
  calls now pass `crit_scope`, so the deprecation warning for
  `conditional_crit` is gone. Saved analyses lose the old option and open
  with per-respondent values.
- The conditional test under the retest null shows a module message and
  stops, instead of the package error. The option stays selectable so the
  user sees why.
- The figure of per-respondent critical values is shown for `respondent`
  only, so it is now on by default. Its pooled reference line is still a
  separate enumeration on the cache's cold path.
- Conditional test: the summary rows give the median over respondents
  whose total allows a flag. A footnote and the note count those who
  cannot be flagged (both tested bounds infinite). The per-respondent
  table says why their bounds are empty.
- Description: "Why not 1.96" rewritten to match the package help (G8:
  standard errors overstate the variation, then the shared-score effect),
  plus a paragraph on the three choices and when to use each.
- References: `fischer2003` and `klauer1991` (later dropped, see the
  audit section) added to `00refs.yaml` and
  the change plot, checked against `rasch_book/references.bib`.
- Rows with no answers at one occasion: still dropped by the module so
  they can be counted. 1.5.0 would return `NA` for them (EAP too), so the
  EAP `NA` item needs no change. The stale comment about the bundled
  release failing on them is rewritten.
- `item_params`: the module never passes it (no supplied-parameter input
  in jamovi), so the new checks on supplied parameters cannot be reached.
- Tests: default equals the package formal, each of the three choices
  matches the package classification and p-values, no deprecation
  warning, the retest guard, the unflaggable count. The pairing test now
  compares p-values, since the flagged counts tied by chance under the
  new default.
- Hand-edited `personchange.h.R` and `R/00jmv.R`. Run `jmvtools::prepare()`
  on the host before building.
- `dev/mockup_conditional_crit.R` left as the historical prototype.

## eRm leftovers (plan line 62)

- DESCRIPTION and `lrdif.a.yaml` no longer mention eRm (removed in the
  B/B2 rewrite). `0000.yaml` mentions eRm only for the datasets and the
  Conditional ICC description ("cf. eRm::plotjointICC"), both kept.
- Residual PCA cited `mair2007`, but `RMpcaResiduals()` now uses the
  package's own CML/WLE engine. Its refs are now easyRasch2jmv,
  easyRasch2, chou2010, warm1989. `mair2007` is no longer used by any
  analysis and was dropped from `00refs.yaml` and `R/00jmv.R`
  (hand-edited, also in `residualpca.h.R`). The README keeps the Mair
  and Hatzinger reference, since the datasets come from eRm.
- README: the sample-data list now names all three datasets
  (`pcmdat2dif` was missing). Checked against eRm 2026-12-15: only
  `pcmdat2dif` is eRm data (`pcmdat2`, same rows, plus `dif`). The files
  named `eRm_pcmdat2.csv` (50 x 5, 0-3) and `eRm_raschdat3.csv` (50 x 8)
  match no eRm dataset (eRm's `pcmdat2` is 300 x 4, `raschdat3` 500 x 6),
  yet `0000.yaml` calls them "from eRm". Origin unknown (present since the
  first commit, 8e07e2f). README no longer says they come from eRm.
  Decided 2026-12-15: relabel only. `0000.yaml` descriptions now say
  "example dataset" with size and scoring, and credit eRm only for
  `pcmdat2dif`. File and dataset names kept. The README says the first
  two are not the eRm datasets of those names.

## README and rasch_book (G10)

Decided 2026-12-15: one reference for the whole book.

- `raschbook` added to `00refs.yaml` (book, Johansson 2026, Zenodo concept
  DOI 10.5281/zenodo.25189608) and to the refs of Conditional Item Infit,
  Item Infit MI, Item-Restscore Correlations, the DIF Tests item table and
  the Person Change plot. Headers and `R/00jmv.R` hand-edited.
- README: a paragraph after the intro links the book. Each of those five
  analyses links its chapter. Person Change describes the G9 choices.
  Citation versions now 4.0.0 (module) and 1.5.0 (easyRasch2). References:
  the book as Johansson 2026a, the cutoffs preprint as 2026b (now `_v4`,
  as in `00refs.yaml`; the README had `_v2`), Fischer 2003 added.
- Not linked: `ttest-protocol-exact-null` (the module has no t-test
  protocol), `dif-impact` and `category-fit` (B3 and G6 not built).
- Bignardi: key `bignardi2025` kept by decision. The reference (2026,
  PsyArXiv) matches the 2026 PDF in `articles/reliability/`.

## Headers regenerated on the host (2026-12-15, 11:33)

`jmvtools::prepare(".")` was run on the host: all `.h.R`, `0000.yaml` and
`R/00jmv.R` regenerated. Checked: 17 analyses, no Bootstrap Item-Restscore
or Partial Gamma DIF entry, 47 refs including the new ones, Tree-Based DIF
defaults kept. jmvtools writes `Level` options into the R wrapper without
a default, so `lrdif()` called from R needs `refLevel` and `focalLevel`
(`NULL` gives the first level and the first other level). jamovi always
passes them. The seven `lrdif` calls in the tests now pass them.

## Headers regenerated and module built on the host (2026-12-15, 14:09)

`jmvtools::prepare()` regenerated the headers after G8/G9, the eRm and
G10 edits. Checked: the `critical` option, `raschbook` and `fischer2003`
refs, the Residual PCA refs, and the dataset descriptions survived
(`pcmdat2dif` folded onto two lines). `jmvtools::install()` from radian
segfaulted in jamovi's R at startup. Run from a plain terminal with
`Rscript -e 'jmvtools::install()'` it built. Bundled easyRasch2: 1.5.0,
RemoteSha dc6a580. The user ran the anchored DIF analyses in jamovi
2.7.41 without problems.

## New analysis: Category Fit (G6, 2026-12-15)

Design and decisions in the plan (G6 design). Files: `jamovi/catfit.a.yaml`,
`.r.yaml`, `.u.yaml`, `R/catfit.b.R`, `R/catfit.h.R`, `0000.yaml` entry
(Item fit menu), NAMESPACE exports, `tests/testthat/test-catfit.R`.

- Table: step p-values (one column per step, added in `.init()` from the
  data), item p, corrected item p (title names the correction), Flagged
  "misfit" when the corrected p < .05. Notes: n used of n (complete
  cases, extreme totals left out), what the step p-values are, how the
  item p is computed, the group-plot note.
- Defaults: 400 iterations (user's choice), FWER, calibration plot on.
  Corrections offered: fwer, fdr_bh, fdr_by (no "none", as the other
  analyses).
- Cache: `catfitCache` holds the table and the built grobs of all four
  plots (about 100 KB compressed on 300 x 5 items). The `output = "list"`
  fit (about 2.7 MB) is not stored. Signature: iterations, seed,
  correction, residual grouping and intervals (the residual plot needs
  the fit, so these rerun the simulation). `groupCache` holds the group
  plots (permutations, package default 1000, about 1 s).
- Group variable: 2 to 4 groups, else a footnote and no group plots.
  Rows with a missing group are counted in the note.
- Image heights follow the number of items (140 px per item + 300).
- References added: `dimitriadis2021`, `ge2003`, `glas1988` (residual
  plot), `kreinerchristensen2011` (group plots), checked against
  `rasch_book/references.bib` and the package help.
- `R/catfit.h.R` was written by a scratch generator that reproduces
  `cicc.h.R`, `iteminfit.h.R` and `itemrestscore.h.R` byte for byte. Run
  `jmvtools::prepare()` on the host to replace it. While testing the
  generator, `cicc.h.R` was overwritten once and regenerated: it now
  matches the prepare output (differs from git only by the 4.0.0
  description change).
- Tests (9): agreement with `RMitemCatFit()` (p, padj, step p, flags),
  defaults, step columns, cache reuse on a plot toggle and rerun on a
  seed change, cache size below 500 KB, group plots shown only with a
  group variable, too many groups, one item, the iteration note.
- After the user's canvas check (2026-12-15): group plots moved above the
  whole-sample plots, the rest-score box moved last and is titled
  "Rest-score plot (no group version)". Captions naming easyRasch2
  functions are kept (user: they point to the docs).
- To check on the canvas: plot heights for 9+ items, and some panels drawn
  with a dark border in the built grob (seen in the PNG check, not in the
  package's own ggsave output). The package captions name
  `RMitemCatFit()` and `RMdifAnchor()`.

## NEWS review and audit checklist (H, 2026-12-15)

NEWS: one duplicated phrase fixed (Partial Gamma LD footnote bullet).
Function names checked against the easyRasch2 1.5.0 exports. No bullet
for the Martin-Löf heatmap: the module passes no threshold and the plot
change is cosmetic.

Checklist (`jamovi-audit-recurring-topics`):

- Headers: no `.yaml` newer than its `.h.R` after the 14:09 prepare.
- Versions: 4.0.0 in DESCRIPTION and `0000.yaml`. NEWS heading still says
  "(in development)", to drop at submission.
- `Remotes:` full 40-character SHA. Every `pkg::` is in Imports (the only
  exception, `eRm::plotjointICC`, is in a comment and the iccplot
  description). Every Import is used or documented.
- No HTML named entities. `.Rbuildignore` covers `dev/`, `CHANGELOG-*`,
  `*.jmo`, `Rplots.pdf`.
- Every iteration option has a `max:`. `requiresData` only on the tree
  plot.
- refs: every cited key is defined. Five keys are not in any `refs:` list
  (`benjamini1995`, `holm1979`, `hothorn2008`, `kopf2015a/b`): `lrdif.b.R`
  sets them by option, so they are cited. `klauer1991` had no URL and was
  dropped (decided 2026-12-15): removed from the Person Change plot refs,
  `00refs.yaml` and `R/00jmv.R`. The module text cites only Fischer 2003.
- Stale comments fixed: `iteminfit.b.R` and `itemrestscore.b.R` said the
  bundled release cannot fit all-`NA` rows (1.5.0 drops them with a
  message; the module still drops them first to count them).
  `utils-simulation.R` discard rules: "unchanged in 1.5.0" (no discard
  change in the 1.5.0 NEWS).
- Last audit (2026-10-08) LOW items: the restscore "Enable ..." sentence
  is gated on the option, and the Flagged columns are text. Both fixed
  before 4.0.0.
- `.run()` lengths: Person Change was ~475 lines after G9. Split
  (decided 2026-12-15): the summary table moved to `.fillSummary()`
  (returns the unflaggable count) and the note to `.fillNote()`. `.run()`
  is now 336 lines. Person Change and behaviour tests pass. Still long:
  Reliability ~471, Item Infit MI ~372, Q3 ~333.
- Headers hand-edited again (`personchange.h.R`, `R/00jmv.R`) for the
  Klauer removal: run `jmvtools::prepare()` before the next build.

## Changes in easyRasch2 1.5.0 that reach the module without code changes

- Corrected bootstrap p-values change slightly, mostly below 1000 iterations
  (joint studentization), in every analysis with bootstrap p-values.
- With missing simulated values, the Westfall-Young adjusted p-value is never
  below the raw one (Partial Gamma DIF, Partial Gamma LD).
- Simulation plots draw the interval the table uses (G2): Conditional Item
  Infit, Item-Restscore Correlations, Dynamic CFA Fit-Index Cutoffs
  (loadings), Q3 and Partial Gamma LD. Their captions are one line longer.
  Not yet looked at on the jamovi canvas.
- MML item-parameter SEs and CIs are 2 to 19% smaller (Targeting Plot
  threshold table on data with sparse categories).
- Martin-Löf residual heatmap: no threshold by default, new caption. Not yet
  looked at on the canvas.

## Test status

Run in the container (`devtools::load_all()` + `test_dir()`) against
easyRasch2 1.5.0. **All tests pass** (last run after G5, 2026-12-15).

The LR-test DIF smoke failures were fixed with B/B2 (DIF Tests (LR and
Anchored)).

Item Infit MI cutoffs failed against 1.5.0 until G7 (above). Its tests now
include a successful simulation.

## Plot text size and caption width rule (2026-12-15)

Measured with `ggplot2::calc_element()`: easyRasch2 plots use base 11
(axis text 8.8 pt, caption 9 pt). The module raised them all to base 15
(axis text 12 pt) with `er2_bump_text()`, module-drawn plots use
`base_size = 15`, Conditional ICC used 17 and the DIF Tests anchor plots 13.
Category Fit was at 15 and looked small in its panel grid.

Rule (user's choice, documented at `er2_bump_text()`): base 15 for every
plot, 17 for grids of many small panels (Conditional ICC, Category Fit).
Captions 10.5 pt, wrapped at about 80% of the canvas width.

- `R/utils-theme.R`: new `er2_caption_chars(width_px)` (4.6 px per
  character at 10.5 pt, 80% of the width, at least 60) and
  `er2_rewrap_caption()` (unwraps a package caption and wraps it again,
  on a ggplot, a patchwork annotation or a patchwork's last panel).
  `er2_bump_text()`, `er2_plot_grob()` and `er2_flag_caption()` take
  `width_px`. 500 px gives 86 characters (about the old 90), 650 px 113,
  700 px 121, 750 px 130.
- Every render function passes `image$width`. Stored grobs (Category Fit,
  Person Change, Person Fit, Reliability curve) pass the element's width
  at build time. Module-drawn captions (Item Infit MI, ICC dichotomous,
  Martin-Löf null, Person Change critical values, Person Parameters,
  Residual PCA) call `er2_caption(width = er2_caption_chars(image$width))`.
- DIF Tests anchor plots: 13 to 15. Category Fit: 15 to 17.
- Bug found on the way: on Conditional ICC the caption sits in
  `plot_annotation()`, which `+ theme()` does not reach, so it was drawn at
  the package's 9 pt. `er2_bump_text()` now also sets the annotation
  theme.
- No NEWS bullet (cosmetic). Full suite passes after fixing a wrong
  element name in Person Fit (`infitPlot`).

## New analysis: DIF Impact (B3, 2026-12-15)

Decisions in the plan (B3 decisions). Files: `jamovi/difimpact.a.yaml`,
`.r.yaml`, `.u.yaml`, `R/difimpact.b.R`, `R/difimpact.h.R` (scratch
generator), `0000.yaml` entry (DIF menu, after DIF Tests), NAMESPACE,
no new references (the claim that a significant DIF test does not show
that DIF matters is left uncited, to keep the results' reference list short),
`tests/testthat/test-difimpact.R`.

- Inputs: Items and Items with DIF (`persistentItems: true`, so an item
  can be in both; the analysis uses the union, Items first). DIF variable
  with reference/focal pickers and an optional compare variable with its
  own pickers, both handled as in DIF Tests (fallback to the first
  groups, other groups set to NA, a note names them). The compare
  variable cannot be the DIF variable.
- Tables: impact (always), DIF shifts (on), impact of each item (hidden
  with one DIF item), local bias, rates at a cut (cut value + theta/sum),
  projection (two target sizes, means and SDs from the data). SE columns
  opt-in (`showSE`). Rates pivoted to one row per population, group and
  rate with Keep, Split, Keep − Split and the CI of the difference. The
  rule (lowest raw score at or above the cut) goes in the rates note.
- Estimators: the package default (sum score, WLE mean), no choice.
- Notes mirror the package captions: direction, CI method, no threshold,
  "an interval that excludes zero adds nothing to the DIF test", the
  shares with a compare variable, n used of n, package warnings.
- Cache: the list result (54 KB, no kable or curve) keyed on the
  calculation options and the data. A table, SE or plot toggle does not
  refit. A full run with a compare variable, a cut and a target took 18 s
  on PHQ-9. The local bias curve is a second package call
  (`output = "ggplot"`, without the target), stored as a grob (32 KB).
- Found while testing: the sum-score impact does not flip exactly when
  the reference group is swapped (true-score equating to the reference
  group's items), the WLE impact and the shifts do. The test checks that.
- Header generator extended (Level options, key order as in the yaml,
  `\u` escapes, YAML "N" kept as text). It now reproduces 12 of the
  module's headers byte for byte. `catfit.h.R` regenerated with it (refs
  moved to the yaml position).

## Results references trimmed (2026-12-15)

Checked against the easyRasch2 help pages of the functions each analysis
calls. Aim: no more references than needed. Edited in each `.r.yaml` and the
matching `.h.R` (8 headers checked against the scratch generator).

- Multiplicity: `ferreira2024` kept, `westfallyoung1993` dropped everywhere
  and `ge2003` dropped from Category Fit.
- `kay2025` (ggdist, plot drawing only) dropped everywhere.
- Person Fit: `kreiner2011` dropped. It is the item-restscore note, not the
  paper the package cites for unbiased conditional MSQ.
- Conditional ICC: `kreiner2011` and `christensen2013` dropped (not cited by
  `RMitemICCPlot()`).
- Tree-Based DIF: `zeileis2026` dropped, `henninger2025` covers the trees
  and the partial gamma.
- CFA cutoff: `zeileis2026` and `warm1989` replaced by `rosseel2012`
  (lavaan fits the CFA), added to `00refs.yaml` and `R/00jmv.R`.
- `westfallyoung1993`, `ge2003` and `kay2025` removed from `00refs.yaml`
  and `R/00jmv.R` (no longer cited by any analysis).

## Code review fixes (2026-12-15)

From `/code-review medium` on the uncommitted 4.0.0 diff. Log and details in
`dev/code-review/2026-12-15-uncommitted-4.0.0.md`.

- DIF Tests: the LR test no longer stops with an error when every member of
  a group answered no item. The group sizes come from the `RMdifLR()`
  result, which drops that group.
- DIF Tests: with the same reference and focal group, the data notes
  (sparse, recode, duplicate items) go on the LR table instead of a hidden
  anchored table. A failure at the threshold or spacing level no longer
  blocks the Gini criterion plot.
- Category Fit: the "Group plots by ..." note is removed when the group
  variable is cleared.
- Reliability: the "Bootstrap band: ... dropped" note is removed when the
  band is off or no resample was dropped.
- Person Change: with the retest null and conditional critical values, the
  retest SD table is still filled and the empty change plot is hidden.
- `er2_caption()` returns "*Note.*" alone for an empty body instead of
  "*Note.* NA". The unused `.calcOptions` in DIF Impact is removed.
- Regression tests for the first three fixes (DIF Tests crash, Category
  Fit note, Reliability note), in `test-behavior.R` and `test-catfit.R`.

## Tree-Based DIF: save node and rule (2026-12-16)

easyRasch2 1.5.0 added `membership` to `RMdifTree(output = "list")`: one
row per data row with the terminal node and its rule, `NA` for rows the
tree left out. The module already fitted with `output = "list"`.

- Two Output options, *Terminal node* (`tree_node`, nominal integer) and
  *Node rule* (`tree_rule`, nominal text, e.g. `dif = B`), in a "Save to
  Dataset" box as in Person Parameters. Row numbers from the data's row
  names. `clearWith` the fit options.
- `diftree.a.yaml` (options, description), `.r.yaml`, `.u.yaml`,
  `diftree.b.R`, `diftree.h.R` hand-edited (the scratch generator does not
  reproduce this header).
- Test in `test-behavior.R`: DIF added to I1 for group B so the tree
  splits, two missing covariate values. Node and rule equal the package
  `membership`, the two rows are empty, the rules are `dif = A` and
  `dif = B`.
- NEWS bullet and README sentence.

## Category Fit group legends (2026-12-16)

With three or four groups, the group legend and the respondent-size legend
of the group plots sat side by side and ran past the 650 px canvas (phq9
`edu`: 805 px). The module now stacks them, groups first, and wraps the
group legend onto two rows if it alone is wider than 95% of the canvas. The
width is measured on the built plot by a new helper, `er2_legend_width_px()`
in `utils-theme.R`. Module-side only: `RMitemCatFitPlot()` is unchanged.
Checked by eye for `edu`, `gender` and four long made-up group labels.

## Conditional ICC band on by default (2026-12-16)

`errorBand` default `false` -> `true` (user request), in `cicc.a.yaml` and
both defaults in `cicc.h.R` (hand-edited, regenerate on host). The band also
draws with a DIF variable. NEWS updated.

## Q3 analysis renamed (2026-12-16)

Menu and analysis title "Q3 Residual Correlation Matrix" -> "Q3 Residual
Correlations" (user request: it gives both the matrix and the pairwise
results). Changed in `locdepq3.a.yaml`, `.u.yaml`, the top-level title of
`.r.yaml`, `0000.yaml` (title and menuTitle), `locdepq3.h.R` (results
title and roxygen title; hand-edited, regenerate on host), README and NEWS.
The analysis name `locdepq3` is unchanged, so saved analyses open. The
matrix table keeps its title "Q3 Residual Correlation Matrix".

## DIF Tests: Plots section always open (2026-12-16)

`lrdif.u.yaml`: the Plots `CollapseBox` (collapsed by default) is now a
`Label` inside a `LayoutBox`, like the sections above it and the Plots
heading in DIF Impact, so the plot options are always visible. The
sparse-category note's "(under Plots)" still holds. The compiled UI is
rebuilt by `jmvtools::prepare` on the host.

## Targeting Plot in-panel text (2026-12-16)

`targeting.b.R` render: `er2_scale_layers(p, text = 1.35)`, as Conditional
ICC does (1.3), so the centre/spread labels, the category numbers in the
bands and the disorder labels grow from 2.5-3.2 mm to 3.4-4.3 mm. The top
panel's margin goes from 5 to 24 pt, since the person label sits above the
panel (`y = Inf`, `vjust = -0.5`, `clip = "off"`) and was already partly
cut off at the image edge. Checked by eye for both bottom panels with
phq9, mean/SD and median/MAD labels.

Not fixed: the threshold label sits inside the top of the inverted
threshold histogram (`y = -Inf` under `scale_y_reverse()`, `vjust = 1.5`),
on the bars and the dashed line, at any text size. Only `RMtargeting()`
can move it.

## Reliability under jamovi's formula check (2026-12-16, GitHub issue #8)

Cause: jamovi replaces `stats::as.formula()` with `jmvcore::asFormula()` in
the analysis session (the original kept in option
`.__jmv.original_as.formula`), and `jmvcore::validateSafeFormula()` rejects
any formula function not on its allowlist. `RMreliability()` draws RMU
plausible values with `mirt::fscores(plausible.type = "MH")`; mirt's
`update_cand.var()` fits `lm(plogis(PAs) ~ CTVs)`, and `plogis` is not
allowed. The check is absent in jmvcore 2.7.7 (CRAN 2025-09-18) and present
in 2.7.35, 2.7.38 and 28.3. easyRasch2 has used `"MH"` since at least
v1.0.0, so the failure follows the jamovi update. With the check installed
in R, the module test suite failed only in Reliability (13 tests). The
earlier answer on issue #8 (endpoint security software) was wrong.

Change (route B, user-approved): new helper `er2_formula_blocks(fun)` in
`utils-validation.R` probes `stats::as.formula("y ~ plogis(x)")`, so it
tests the behaviour, not a version, and switches itself off once jamovi
fixes the check. `reliability.b.R` calls it at the start of `.run()` and,
when blocked, writes an explanation to `relNote` and returns, as the
fewer-than-3-items message does. Tests: one installs the hook as jamovi does
(restored with `on.exit`) and checks the message and empty table; one
checks the probe is FALSE outside jamovi.

Reported to jamovi by email 2026-12-16 (no GitHub issues). Drafts in
`dev/issue-drafts-plogis.md`. Not done: route A (an easyRasch2 option to
skip RMU, so alpha, PSI and marginal reliability still show), and a mirt
report (`plogis` could be computed outside the formula).

## Reliability: RMU optional, off by default (2026-12-17, route A)

Supersedes the early return above. easyRasch2 1.5.0.9001 adds
`RMreliability(statistics = )` (any of `"alpha"`, `"psi"`, `"marginal"`,
`"rmu"`, default all four). Without `"rmu"` no mirt model is fitted. The
other rows are `identical()` to 1.5.0 (checked on polytomous, polytomous
with bootstrap, dichotomous EAP and kable output; the bootstrap reseeds
from `seed + 1L`, independent of the RMU draws). Package tests added in
`test-reliability.R`.

Module:
- New option `rmu` (Bool, default false, title "RMU (plausible values)"),
  with `estim`, `draws` and `rmuIter` nested under it in the UI.
  `confInt`, the theta range and the seed stay outside: they also serve
  the bootstrap and the curve. `rmu` added to the clearWith of
  `relTable`, `relNote` and `relCache`, and to the cache signature.
- `private$.useRmu()` = ticked and `!er2_formula_blocks("plogis")`.
  `.init()` builds 3 rows, or 4 with RMU. When RMU is ticked but blocked
  the row is left out (an empty row would show "NaN") and the table note
  `rmublocked` explains. The early return is gone, so alpha, PSI,
  marginal and the curve run under the new jamovi.
- The context, HDCI and missing-data notes mention RMU only when it is
  reported.
- User decision 2026-12-17: DESCRIPTION keeps easyRasch2 (>= 1.5.0), to
  tie the module to the CRAN release; `Remotes:` pins the commit holding
  1.5.0.9001, which the module needs for `statistics`.
- `R/reliability.h.R` hand-edited (regenerate on the host).
- Tests: the jamovi-hook test now expects 3 finite rows by default, and
  with RMU ticked 3 rows plus the note and a filled curve table. A new test
  checks the default rows are `identical()` to
  `RMreliability(statistics = c("alpha", "psi", "marginal"))` and that RMU
  adds a fourth row without moving the others. Smoke test ticks RMU.
- Not changed: the fewer-than-3-items message still gives the mirt model
  behind RMU as one reason.

## Reliability: curve default and formula-change note (2026-12-17)

User request. `curveStatistic` defaults to `reliability` (was `sem`) in
`reliability.a.yaml` and the hand-edited `reliability.h.R` (options class
and wrapper). The `marginalchange` table note (marginal reliability
changed formula in 3.2.0) is removed; the Green row in the curve table
stays. The 3.2.0 test now checks the note is absent.

Y axis of the conditional reliability figure: major breaks every 0.2 from
0 to 1, minor breaks halfway between (user request). Added in the module
(`reliability.b.R`, before the grob is built) only when `curveStatistic`
is `reliability`. Test reads the left-axis labels from the cached grob.
The same breaks were then added to `easyRasch2::RMreliabilityCurve()`
(uncommitted, after 1.5.0.9001's `statistics`; no NEWS entry, cosmetic).
The module adds its scale only when the figure has none, so it works with
the current pin and the next; remove that block once `Remotes:` points at
the commit holding the package change.

## Person Change: empty retest SD cells instead of NaN (2026-12-16)

With a negative occasion variance, `RMretestSD()` returns `sd`, `lower` and
`upper` as `NA_real_`. jmvcore's `Cell$asProtoBuf()` sends a numeric NA as
a double, which jamovi shows as "NaN"; only a logical NA is sent as a
missing cell. `.fillRetest()` now passes every value through a local
`cell()` that turns NA into a logical NA, and the negative-variance note
ends "so no retest SD is reported", as in the package message. Test in
`test-personchange.R` (identical responses at both occasions give a
negative variance).

The same NaN display can occur in any module table filled with `NA_real_`
(about 100 setRow/addRow sites in 17 analyses), for example the anchor row
of DIF Tests. User decided 2026-12-16 to fix only this table for now.
Superseded 2026-12-17, see the next section. In jamovi a logical NA shows
as "." (user checked 2026-12-17: Reliability and DIF anchored tables),
while empty text cells such as Flagged show blank. User: the dot is fine,
better than NaN; `""` (blank) was considered and not adopted.

## Empty numeric cells blank instead of NaN, all analyses (2026-12-17)

User confirmed in jamovi: Reliability's HDCI lower/upper show "NaN" with
the bootstrap off (the default). Cause as above; jmvcore 2.7.7 has the
same `Cell$asProtoBuf()` order, so it is old, not part of the new jamovi.
A scan of the full test suite (hook on `Analysis$run`, every visible table
cell checked afterwards) found numeric NA cells in Reliability (relTable
lower/upper), Person Change (changeTable retestTip, critLower/critUpper;
summaryTable value), DIF Tests (anchor row of itemTable) and CFA Cutoffs
(placeholder rows of loadingsTable and cfaTable left from `.init()`).

Fix: `er2_blank_na()` in `utils-validation.R` walks the results tree and
sets every numeric-NA (or NaN) cell's `value` field to logical `NA`
directly, so footnotes and symbols stay (`setValue()` clears them). Each of
the 19 `.run()` methods starts with
`on.exit(er2_blank_na(self$results), add = TRUE)`, which covers early
returns and unfilled placeholder rows. No `on.exit()` in a `.run()` lacks
`add = TRUE`. Person Change's local `cell()` is now redundant and kept.
After the fix the same scan finds no such cell (724 expectations pass).
Test in `test-behavior.R`: Reliability default has none, and a blanked
cell keeps its footnote. Report draft for jamovi: `dev/issue-draft-nan.md`.

## Pre-submission audit fixes (2026-12-17)

Checked against the recurring audit topics (memory checklist): yaml vs
headers (defaults, clearWith), visible negation, cache clearWith, refs,
Imports, entities, bounds, versions, `.Rbuildignore`, checkbox wording all
pass. Fixed, user-approved:

- Group labels to title case (flagged as LOW on 2026-09-23 for other
  analyses): DIF Impact "DIF Groups", "Compared Groups (with a Compare
  Variable)"; DIF Tests "Anchored Tests (Two Groups)", "All Groups of the
  DIF Variable".
- Reliability: the curve section moved out of `.run()` into private
  `.runCurve(df, theta_range, conf_int, seed)`, called inside `.run()`'s
  tryCatch (the split the 2026-10-08 audit asked for). `.run()` 508 → 254
  lines. No behaviour change; a stale comment ("figure is redrawn in the
  render function") reworded.
- DIF Tests: the five anchored plots (item, threshold, spacing, spacing by
  group, criterion) are built once in `.run()` by `.storePlot()` and stored
  as grobs; `.anchorPlot()` only draws. Before, every resize and export
  reran `RMdifAnchor()` (about 0.9 s per figure, PHQ-9 9 items). A stored
  figure is reused while data, DIF variable and groups are identical (the
  plots' clearWith covers anchor, correction, seed). An error leaves the
  plot without state, as an error at render time left it empty. Compressed
  state 14-35 KB per plot at 9 and 20 items (jmvcore warns at 500 KB).
  Test added. States saved by earlier versions lack `grob` and are rebuilt.
- Category Fit moved to the end of the Item fit menu group (0000.yaml),
  user request.

Not changed: refs kopf2015a/b, hothorn2008, holm1979, benjamini1995 are
cited only at run time (`lrdif.b.R` sets them by option), so a static check
lists them as uncited. The two audit reports in the package root are not
in `.Rbuildignore` (harmless for jamovi).

## Still open

- Host: rerun `jmvtools::prepare()` (u.yaml labels and 0000.yaml menu
  order changed after the last run), then `jmvtools::install()`.

- The module follows the CRAN easyRasch2; the 1.5.0.9001 pin is a one-off
  for the RMU block. When `Remotes:` next moves to a CRAN release that
  holds the `RMreliabilityCurve()` y-axis breaks, drop the module's
  fallback y scale in `reliability.b.R`.

- Host: run `jmvtools::prepare()` and then `jmvtools::install()` with
  plain `Rscript` (headers hand-edited for the Klauer removal and for
  Reliability's `rmu` option and `curveStatistic` default, and
  `catfit.h.R` written by the scratch generator). Change the NEWS heading
  to "4.0.0" at submission. Check Person Change, Category Fit, DIF Impact and the
  plots with longer captions on the canvas, and caption widths on all
  plots (new rule above).
- Optional: a module test per analysis that a known misfitting case is
  flagged (plan G4).
