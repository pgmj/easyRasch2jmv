# easyRasch2jmv update for the next easyRasch2 release

Written 2026-11-12 against easyRasch2 1.4.0.9004 (HEAD `f3e6bdb`, clean
apart from the version bump in DESCRIPTION) and easyRasch2jmv 3.3.1
(`0407622`, plus the uncommitted Bignardi citation update). Recheck the
easyRasch2 NEWS once the CRAN version is final, and add anything new.

**Update 2026-11-15.** easyRasch2 reworked its DIF functions (uncommitted
in the package as of this date; log in `easyRasch2/dev/code-review/dif_lr.md`,
evidence in `easyRasch2/dev/dif_anchor_tests.qmd`). `RMdifLR()` is now the
LR test only, and the new `RMdifAnchor()` does the per-item and
per-threshold tests. Section B is rewritten for this, and a new section B2
covers a module analysis for `RMdifAnchor()`. The earlier B1 (missing
data) is settled by the package change, see B.

**Update 2026-11-19.** easyRasch2 1.4.0.9005 adds `RMdifImpact()` (new
section B3), changes the `RMdifTree()` defaults (new section B4), and
stops complete-case functions when an item's highest category occurs only
in incomplete responses (added to G). All uncommitted in the package as of
this date. Design and evidence: `easyRasch2/dev/dif-impact-design.md`,
`easyRasch2/dev/dif_impact.qmd`, the rasch_book chapter
`chapters/dif-impact.qmd` (draft) and the review log
`easyRasch2/dev/code-review/dif_impact.md`.

**Update 2026-12-04.** easyRasch2 rebuilds the MI infit pair (new section
G7). The module's Item Infit MI breaks against the new package until G7
is done, so G7 must be finished before the `Remotes:` SHA is bumped.

Decisions needed before coding: B-a, B2-a to B2-d, B3-a to B3-d (DIF
analyses), B4-a (tree defaults), D1 (how the RestscoreBoot warning
appears), G5-a (partial gamma DIF without a simulation) and G6-a
(a category fit analysis, possibly by group), G7-a to G7-g (Item
Infit MI). Per the
module work process, the B2 and B3 designs are presented to the user
before any code.

## A. Release basics

- [ ] `DESCRIPTION`: `easyRasch2 (>= x.y.z)`, `Remotes:` pinned to the SHA
  of the CRAN-release commit, Version (suggest 3.4.0) and Date.
- [ ] `multcomp` is not needed: `RMdifAnchor()` computes its single-step
  correction without it, and the Wald tests that used it in `RMdifLR()`
  were removed before release.
- [ ] Drop `eRm` from Imports. `RMdifLR()` no longer uses it and the
  module calls no `eRm::` function (only comments in `iccplot.b.R` and
  `utils-validation.R` mention it). Check `iarm`, `mirt`, `difR`,
  `psychotree` and `partykit` the same way against the new release.
- [ ] Remove "eRm for Andersen's LR test" from the `DESCRIPTION`
  Description, and `eRm::LRtest()` from `lrdif.a.yaml:13`. Check
  `0000.yaml`, the README and the `eRm` entry in `00refs.yaml` (drop it
  from `lrdif.r.yaml` refs if it is listed there).
- [ ] NEWS: the development section at the top has no version header,
  while DESCRIPTION says 3.3.1. Settle which release those bullets belong
  to before adding the new section.
- [ ] Bignardi citation: done apart from the internal key `bignardi2025`
  (optional rename to `bignardi2026` in `00refs.yaml` and
  `reliability.r.yaml`, then regenerate). `NEWS.md:802` keeps 2025 as
  history.

## B. Andersen LR-test DIF (`lrdif`)

The package `RMdifLR()` now returns one row: `Chisq`, `df`, `p`, `Model`,
`Items`, `Groups`, `N`, `N_excluded`, `N_incomplete` and one `n_<group>`
column per group. Nothing is attached as attributes, so the module reads
everything from the columns (`attr(, "lr_test")` is gone). The per-group
location table, `MaxDiff`, `cutoff`/`Flagged`, the plots and the arguments
`level`, `cutoff`, `conf`, `sort`, `p_value`, `correction`, `alpha`,
`plot_type` and `reference` are removed; passing one is an error that
points to `RMdifAnchor()`. Reason: locations centred within each group
show artificial DIF when DIF is unbalanced (Study 1 in the dev write-up).

- [ ] **B-a, decision: keep `lrdif` as its own analysis, or fold the LR
  test into the new anchored analysis (B2) as a summary table at the top.**
  Suggestion: keep `lrdif` (it is the only DIF test here for 3+ groups),
  and also show the LR test at the top of B2 when there are 2 groups.
- [ ] Options: remove `level`, `cutoff`, `sortByMaxDiff`, `showFigure`,
  `confLevel` (a.yaml, u.yaml, b.R). Keep `vars`, `difVar`, `showTileplot`,
  `tileCutoff`, `tilePercent`. Saved analyses with the removed options
  lose them: say so in NEWS.
- [ ] Results: `lrtTable` becomes a one-row test table (LR chi-square, df,
  p, then N, and n per group added at run time as the group count is data
  dependent, as the current code does for location columns). Drop
  `lrtPlot`. Keep `lrtNote` for the explanation: the test says whether any
  item parameters differ, not which; point to the anchored analysis. Keep
  the tileplot.
- [ ] Missing data (old B1, settled): the package keeps respondents with
  missing item responses and reports them in `N_incomplete`. Stop
  dropping incomplete rows in the module (around line 46) so "Results are
  identical to easyRasch2::RMdifLR()" holds; replace "n complete cases"
  with the package's N / N_excluded / N_incomplete. The "eRm::LRtest
  requires complete cases" clause goes.
- [ ] Upfront errors now in the package: a category unused in a group or
  used only by zero or perfect scorers there (names item, category,
  group), duplicated item names, a single item. The module's per-group
  variation loop (after line 58) duplicates the first one with a less
  specific message: drop it and let the package message through (it
  already names `RMplotTile()`). The "All"/empty level checks were removed
  with the wide table.
- [ ] The package informs once per session that RMdifLR() is LR-only. The
  module suppresses messages, so put the pointer in `lrtNote` instead.
- [ ] Descriptions: rewrite `lrdif.a.yaml` (no per-group locations, no
  eRm), the `0000.yaml` entry and the README line.

## B2. New analysis: anchored DIF tests (`RMdifAnchor()`)

Package function (two groups only):

```r
RMdifAnchor(data, dif_var, anchor = c("forward", "gini"),
            level = c("item", "spacing", "threshold"),
            output = c("kable", "dataframe", "ggplot"),
            plot_type = c("differences", "criterion"),
            correction = c("fwer", "holm", "fdr_bh", "none"),
            alpha = 0.05, conf = 0.95, reference = NULL, sort = FALSE,
            n_seeds = 100, seed = 20260113L)
```

Dataframe columns: item level `Item, DIF, SE, lower, upper, z, p, padj,
Flagged, Anchor, Inclusion` (Inclusion only for the forward anchor);
threshold level adds `Threshold` (c1, c2, ...); spacing level `Item,
Chisq, df, p, padj, Flagged, MaxSpacingDiff`. Nothing is in attributes:
call with `output = "list"` once and read `table`, `settings` (anchor
method and items, untested item, seeds, level, correction, alpha, conf,
comparison, reference, N, N_excluded, N_incomplete, `n_<group>`),
`distances` (spacing level: per adjacent-threshold difference with SE and
CI, for the spacing figure) and `criterion` (per-item location difference
and Gini value, for the criterion figure). One call then feeds the tables,
footnotes and figures. A message names items whose anchor
inclusion is between .4 and .6; the module suppresses messages, so that
becomes a footnote. Defaults are backed by the simulations in
`easyRasch2/dev/dif_anchor_tests.qmd` (forward consensus over 100
tie-break orderings, every item tested, single-step correction).

Proposed design, for the user to decide before any code:

- **Inputs:** `vars`, `difVar` (a friendly note when it has more than 2
  levels, pointing to the LR test and to selecting two groups),
  `reference` as a jamovi `Level` option tied to `difVar` (default: first
  level).
- **Options:** `anchor` dropdown (Forward (default), Gini); `correction`
  dropdown (FWER single-step default, Holm, FDR BH; "none" and alpha not
  exposed, as for the other p-value analyses); `seed` (default 20260113,
  the package default); `nSeeds` probably hidden at 100.
- **B2-a, decision:** levels as three checkboxes, each its own table:
  "Item locations" (default on), "Threshold spacing (DSF)" and
  "Thresholds" (off). Each table is its own correction family, as in the
  package.
- **B2-b, decision:** figures as checkboxes: difference plot per shown
  level, and "Anchor criterion (Gini)" plot (available with either
  anchor; Strobl et al. 2021 recommend reporting it). Tileplot as in
  `lrdif`.
- **B2-c, decision:** menu title, e.g. "Anchored DIF tests", in the DIF
  subgroup next to "Andersen LR-test DIF".
- **B2-d, decision:** show the LR test as a one-row table at the top (see
  B-a), or leave it to `lrdif`.
- **Footnotes:** the anchor sentence (method, anchor items; for Gini the
  untested item), direction of differences (`other` minus `reference`),
  correction, CIs not corrected, near-.5 inclusion items, the
  "assumes most items are free of DIF" caveat. Spacing table: no anchor
  needed.
- **Caching:** deterministic given the seed and fast (about 0.1-0.5 s for
  10 items, up to about 8 s for 40 items at 100 orderings), so a simCache
  is probably unnecessary; check with 40 items whether toggling a figure
  reruns noticeably.
- **References:** kopf2015a/b, strobl2021, hothorn2008, henninger2025,
  andrich2012, wang2004 in `00refs.yaml` (check which exist).
- **Tests:** module == `RMdifAnchor()` for all three levels, both anchors,
  each correction; a 3-group guard; reference swap flips signs.

## B3. New analysis: practical size of DIF (`RMdifImpact()`)

Package function (two groups, uniform DIF in given items):

```r
RMdifImpact(data, dif_var, items, reference = NULL, cut = NULL,
            cut_scale = c("theta", "sum"), target = NULL, conf = 0.95,
            table = c("impact", "dif", "items", "local", "rates",
                      "projection"),
            output = c("kable", "dataframe", "ggplot", "list"))
```

It compares keep (pooled parameters) with split (a focal-group shift for
the given items) and reports the bias in the group difference (latent
mean, WLE mean, sum score; in units, % of the difference, SMD and SE
units), the local bias of person scores, classification rates at a cut,
and a projection to a target population. Delta-method intervals. No
cutoff or verdict. Complete cases only (rows with missing responses are
dropped with a message). `output = "list"` returns every table plus
`settings`, so one call can fill all module tables.

- [ ] **B3-a, decision.** A separate analysis, or an optional part of the
  anchored DIF analysis (B2) that takes the flagged items? A separate
  analysis keeps the item choice with the user and matches the package.
  As part of B2, users would get the impact of the flagged items without
  a second step, but flags depend on the anchor and correction.
- [ ] **B3-b, decision.** Which tables by default: impact only, with
  checkboxes for DIF shifts, per-item impact (2+ items), local bias,
  rates (needs a cut) and projection (needs target sizes)?
- [ ] **B3-c, decision.** Cut and target in the UI: cut value plus a
  theta/sum-score choice, target group sizes (two numbers), and
  optionally target means/SDs (default the estimates).
- [ ] **B3-d.** Local bias curve (`output = "ggplot"`) as an optional
  figure, theme as the other module figures.
- **Footnotes, since messages and warnings are suppressed:** dropped rows
  (missing group, incomplete responses: `settings$N_excluded`,
  `N_incomplete`), non-convergence warnings, the NA latent-mean SE warning
  in the projection. The kable captions already hold the notes (no
  threshold implied, direction focal minus reference, rule reported with
  the rates), so mirror them.
- **Errors to pass through with their message:** a split item at its
  lowest or highest possible scores in a group (class
  `easyRasch2_category_error`), a category lost in the complete cases,
  fewer than 2 persons per group, all items split.
- **Caching:** about 0.5-2 s on phq9 (9 items, 569 persons), the rates
  part takes longest. Probably no cache needed. Check with 20+ items and
  two or three DIF items.
- **References:** meade2010, warm1989 (check `00refs.yaml`). Link the
  rasch_book chapter in the help text once it is published.
- **Tests:** module == `RMdifImpact()` for every table, reference swap
  flips signs, sum and theta cut.

## B4. Rasch tree defaults (`diftree`)

`RMdifTree()` now defaults to `purification = "iterative"` and, for
partial gamma, `p_adj = "fdr"` (Benjamini-Hochberg, as for the asymptotic
p-values of `RMdifGamma()`), following Henninger et al. (2025): without a
correction, the chance of flagging an item without DIF grows with the
number of items, and purification matters most in short tests. The
package caption now names the adjustment, or says the p-values are not
adjusted.

The module passes both options explicitly, with `purification` a Bool
defaulting to `false` (`diftree.a.yaml:65`) and `pAdj` defaulting to
`none` (`diftree.a.yaml:92`). Its output does not change with the new
package, but it no longer matches the package defaults.

- [ ] **B4-a, decision.** Change the module defaults to purification on
  and `pAdj = fdr`. Saved analyses keep their stored option values, so
  only new analyses change. On phq9 by gender: default before q1 B, q2 C,
  q5 B; new defaults q1 B, q2 B, all else A.
- [ ] Footnote: say when the partial-gamma p-values are not adjusted, as
  the package caption does, and cite henninger2025 for the advice.
- [ ] NEWS bullet if the defaults change.

## C. Bootstrap p-values and iteration notes

easyRasch2 now studentizes observed and simulated values together, so the
Westfall-Young FWER is nominal at any number of iterations, and the notice
below 400 concerns reproducibility only.

- [ ] `pvalue_iteration_caveat()` in `R/utils-validation.R` is now wrong
  in two places:
  - the floor branch says that below 400 the correction is "mildly
    liberal" and the FWER "above the nominal level",
  - the generic branch (`floor = NULL`) says that below 1000 the
    correction "is liberal and small p-values are imprecise".
  Rewrite both around reproducibility, mirroring the package wording in
  `easyRasch2/R/utils-multiplicity.R` (around lines 390-490). Also check
  `iteration_note()` and its roxygen header, which describes 400 as an
  error-rate floor.
- [ ] Corrected p-values change slightly, mostly below 1000 iterations
  (Item Infit, Item-Restscore, Partial Gamma DIF, Q3, Partial Gamma LD,
  CFA with Simulation-based cutoffs). One NEWS bullet.
- [ ] Missing simulated values used to make p-values too small
  (`RMdifGamma()`, `RMlocdepGamma()`, `RMdimCFA()`). The WY adjusted p is
  now never below the raw one, and the package messages when fewer than
  95% of the simulated datasets were used. The module suppresses
  messages, so add a footnote for that case in Partial Gamma DIF, Partial
  Gamma LD and CFA. A constant null now gives `NA`, so check the table
  cells show blank. **Results change only when simulated values are
  missing.**
- [ ] The corrected package messages (`"fdr_by"` c(m) factor, WY minimum
  20 iterations at .05, smallest possible p as a plain decimal). Check
  whether any module footnote restates these.

## D. Bootstrapped Item-Restscore (`bootrestscore.b.R`)

- [ ] **D1, decision.** The package warns that the flags come from the
  miscalibrated asymptotic test. The module suppresses all warnings, so
  jamovi users never see it. Notice at the top, or a footnote?
- [ ] An untestable item is now left out of a resample rather than
  dropping the resample. The per-item denominator (line 162) already
  handles this, but:
  - an item never testable gives 0/0 = `NaN`, show it blank,
  - the footnote says "Results based on N iterations" for every item.
    Show each item's count when it differs, as the package `n_tested`
    column and caption do. The `actual_iterations < 20` stop may also need
    to become per item.
- [ ] Percentages can change for data with a very sparse item. NEWS.

## E. Reliability curve (`reliability.b.R`)

- [ ] `RMreliabilityCurve()` now reports and draws the **median** SEM and
  median information, because the average is dominated by extreme
  respondents. The module's curve table still shows `sem_average` as
  "Average SEM (logits)" and `1 / (average SEM)²` (around lines 55 and
  415-425), so the table no longer matches the figure. Switch to
  `sem_median` (attribute name confirmed in `reliability_curve.R:408`)
  and its information counterpart, and update the row labels and notes.
  Check the help text in `reliability.a.yaml` and the README too.
- [ ] `RMreliabilityCurve()` stops when `items` selects fewer than 2,
  repeats one, or holds `NA`. Probably unreachable from the jamovi UI,
  but check.
- [ ] Bootstrap CIs now report how many resamples were dropped and why.
  Surface it as a footnote, since messages are suppressed.

## F. CFA cutoffs (`cfacutoff.b.R`, `R/utils-simulation.R`)

- [ ] `RMdimCFACutoff()` now always uses the scaled CFI and RMSEA, refuses
  estimators without a scaled test, and needs at least 4 items. The
  module offers only WLSMV and ULSMV and already requires 4 items, so no
  change is expected.
- [ ] `extract_cfa_fit()` falls back to the unscaled index when the
  scaled one is missing. The package now shows an observed index lavaan
  cannot compute as "not tested". Align the module, so the observed value
  is never an unscaled index compared with a scaled null.

## G. Smaller behaviour changes

- [ ] MML item-parameter SEs and CIs are 2-19% smaller. Item Parameters
  with MML. NEWS bullet.
- [ ] New input checks across easyRasch2 (single item, duplicated names,
  non-numeric columns, `Inf`, single or empty lowest/interior category).
  Compare with `prepare_item_data()` and the other checks in
  `utils-validation.R`. Remove module checks that now duplicate the
  package, or keep them where the module message is better.
- [ ] Infit and restscore stop, naming the item, when a category occurs
  only in incomplete responses (infit used to return 0).
- [ ] New 2026-11-19: they also stop when an item's **highest** category
  occurs only in incomplete responses (before, the complete cases quietly
  analysed the item with fewer categories). Affects Item Infit, the infit
  cutoff plot, Item-Restscore and Bootstrapped Item-Restscore. Check that
  the module shows the package message, and add a NEWS bullet: data that
  ran before can now give an error.
- [ ] `RMitemInfitMI()` skips an imputation lacking a lowest or middle
  category, with a warning. Surface as a footnote in Item Infit MI. (Now part of G7.)
- [ ] Person Parameters, Person Change and Retest SD with supplied item
  parameters: at least 2 items, pairing by name only, unknown or
  duplicated names stop. Check whether the module passes `item_params`.
- [ ] EAP gives `NA` for a respondent with no answered items (was the
  prior mean). Person Change.
- [ ] WLE boundary fix and normalised prior weights (at most 1e-4).
  Mention only if wanted.
- [ ] The reliability module's comment about "the bundled easyRasch2
  release" not fitting all-NA rows (around line 115), and the similar
  comment in `locdepgamma.b.R:206`. Check whether these workarounds can go.

## G2. Plot intervals follow the cutoff object (added 2026-11-20)

easyRasch2 is changing its simulation plots so the drawn interval is the
one the table uses (help-page review, findings group A, in
`easyRasch2/dev/doc-review/FINDINGS.md`). The outer segment comes from
the cutoff object's stored interval (`item_cutoffs`, `pair_cutoffs`,
`loading_cutoffs`), the inner 66% segment and the dot shading use the
same method (HDCI or quantile), and the caption says that the segment
is the per-item uncorrected interval while flags in the table use
adjusted p-values. Tables do not change. Before, the plots drew fixed
quantile intervals (Q3 and gamma: 99% with data against a 95% HDCI
table, CFA loadings 99.9% against `percentile`), so a flagged item
could sit inside the whisker.

Module analyses that call the package plots, all with `data`, get the
change with no module code change:

- [ ] Item Infit (`iteminfit.b.R`, `RMitemInfitPlot()`)
- [ ] Item-Restscore (`itemrestscore.b.R`, `RMitemRestscorePlot()`)
- [ ] CFA cutoffs (`cfacutoff.b.R`, `RMdimCFAPlot()$loadings`)
- [ ] Q3 (`locdepq3.b.R`, `RMlocdepQ3Plot()$pairs`)
- [ ] Partial gamma LD (`locdepgamma.b.R`, `RMlocdepGammaPlot()`)

Check for each: the new caption is longer (an extra line), so look at
it on the 500x600 canvas. The module re-applies only the theme, so the
package caption is shown as it is.

Module analyses that draw **their own copy** of the old plot and will
disagree with the package afterwards:

- [ ] Partial gamma DIF (`partgamdif.b.R`, around line 345): fixed
  0.5/99.5% and 16.7/83.3% quantiles, `.width = c(0.666, 0.99)`, while
  the table uses `hdciWidth`. Replace with `easyRasch2::RMdifGammaPlot()`
  (the Wald CI the module adds is dropped under G5), or copy the new
  interval code.
- [ ] Item Infit MI (`iteminfitmi.b.R`, around line 435): fixed
  0.1/99.9% and 16.7/83.3% quantiles, `.width = c(0.666, 0.999)`, while
  the table uses `hdciWidth`. easyRasch2 has no MI plot, so update the
  module copy to read the interval from `cutoff_res$item_cutoffs`. (Now part of G7.)

NEWS: the simulation plots in these seven analyses now show the
interval used by the table. No table values change.

## G3. Results as list outputs instead of attributes (added 2026-11-20)

easyRasch2 adds `output = "list"` to `RMdimResidualPCA()`,
`RMreliabilityCurve()` and `RMpersonChange()`, and extends the
`RMdifTree()` list. The attributes stay, so nothing breaks.

- [ ] `residualpca.b.R` reads `attr(result_df, "variance_partition")`.
  Optional: switch to `output = "list"` and `$variance`.
- [ ] `personparams.b.R` reads `attr(res, "prior")`. No list output was
  added there (user decision), so keep the attribute.
- [ ] Check whether `reliability.b.R`, the person change analysis and
  `diftree.b.R` read any of the attributes now available in the lists,
  and switch if it simplifies the code.

## G4. `Flagged` column rename and Martin-Löf residual captions (added 2026-11-23)

easyRasch2 renames the lowercase `flagged` column to `Flagged` in
`RMdifGamma()`, `RMlocdepGamma()`, `RMdimMartinLofResiduals()` and
`RMpersonFit()` (help-page review, F21 in
`easyRasch2/dev/doc-review/FINDINGS.md`). The module reads the old name
in four places. `fit$flagged` then returns `NULL`, so there is no error:
the counts are silently 0 and nothing is flagged.

- [ ] `personfit.b.R:155` and `:200`: `fit$flagged` to `fit$Flagged`.
- [ ] `locdepgamma.b.R:305`: `d$flagged` to `d$Flagged`.
- [ ] `partgamdif.b.R:191`: `pgam_df$flagged` to `pgam_df$Flagged`.
- [ ] Add a module test per analysis that a known misfitting case is
  flagged, so a future rename fails loudly.

The `RMdimCFA()` fit table's `Flagged` is now logical, with `NA` for
"not tested" (it was a character column). `cfacutoff.b.R:202` uses
`isTRUE(as.logical(...))`, so it works unchanged. Check that a
not-tested index still shows as intended.

`RMdimMartinLofResiduals()` now defaults to `flag_threshold = NULL`
(F18): no bold cells and no verdict in the caption. The caption reads
"Under unidimensionality the residuals are roughly N(0, 1) with no
pattern." `martinlof.b.R:257` passes no threshold, so the residual plot
shows the new caption with no code change. Look at it on the canvas.

NEWS: no module NEWS entry is needed for the rename. The person fit and
partial gamma analyses work as before once the four lines are changed.

## G5. No asymptotic partial gamma DIF test (added 2026-11-24)

easyRasch2 removed iarm's asymptotic p-values and 95% interval from
`RMdifGamma()`, in both the printed table and `output = "dataframe"`.
The columns `padj_bh`, `Significance`, `lower` and `upper` are gone;
`Item`, `gamma` and `se` remain, plus the cutoff and bootstrap columns as
before. Reason: without DIF, 15 dichotomous items had at least one item
flagged after BH in 9-15% of datasets (polytomous 5-6.5%), because
gamma/SE has heavier tails than the normal
(`easyRasch2/dev/dif_gamma_null_groups.qmd`, last section). Without a
cutoff the package table has no test, and its caption recommends
`RMdifGammaCutoff()`. `RMitemICCPlot()` with a DIF variable now
annotates each panel with the gamma estimate only (no interval, no p),
and its caption says "gamma is the partial gamma DIF coefficient, an
effect size. Test DIF with RMdifGamma()."

Partial gamma DIF (`partgamdif`). Reading the removed columns returns
`NULL`, so nothing errors: the CI and BH columns would be silently empty,
and without a cutoff nothing would be flagged.

- [ ] `partgamdif.b.R:178-179`: stop reading `pgam_df$lower` and
  `pgam_df$upper`. Remove the `lower` and `upper` columns (superTitle
  "95% CI") from `partgamdif.r.yaml`.
- [ ] `partgamdif.b.R:185` and `:193`: remove `padjBH` and the
  asymptotic flag rule (BH-adjusted p < .05) used without a cutoff.
  Remove the `padjBH` column from `partgamdif.r.yaml` and its visibility
  line at `partgamdif.b.R:149`, and the comment at `:7-9` about the
  asymptotic column's fixed title. Decision G5-a: without a simulation,
  should the analysis show gamma and SE only, with a note recommending
  the simulation (as the package does), or should the simulation be on
  by default?
- [ ] `partgamdif.b.R:280`: the simulation-failure notice says the
  analysis falls back to "the asymptotic p-values instead". There is no
  fallback test now. Reword (gamma and SE only, no test).
- [ ] `partgamdif.a.yaml:97-99`: the `showSE` option is titled "SE and
  95% confidence interval". Retitle to "SE", or drop it and always show
  the SE.
- [ ] `partgamdif.b.R:294-307, 365-366, 415`: the module's own gamma
  plot draws the observed gamma with its asymptotic interval
  (`observed_lower`, `observed_upper`, sienna segment). Remove the
  segment. This overlaps with G2, which already plans to replace the
  module plot with `easyRasch2::RMdifGammaPlot()` "if it can show the
  Wald CI the module adds": that condition no longer applies, so
  `RMdifGammaPlot()` can be used as it is.
- [ ] Module tests: a table test that no CI or BH column is filled, and
  one that the analysis without a cutoff flags nothing and says why.

Conditional ICC (`cicc`). No code change: the module calls
`RMitemICCPlot()` in the render function, so the panels and caption
change with the package.

- [ ] `cicc.b.R:64` and `cicc.a.yaml:24` say panels are "annotated with
  the partial-gamma DIF statistic". Still true. Optionally add "(an
  effect size, not a test)".
- [ ] Look at a DIF plot on the canvas.

NEWS: the partial gamma DIF table no longer shows the 95% interval or
the BH-adjusted p-values, and without the simulation no item is flagged.
Saved analyses lose those columns. The conditional ICC panels show only
the gamma estimate.

## G6. Category fit by group (added 2026-11-26)

easyRasch2 adds a `dif_var` argument to `RMitemCatFitPlot()` (uncommitted
in the package as of this date). With it, each group's curves are drawn
against the pooled model predictions, with a simultaneous consistency
band per curve from permuting group labels within total scores. Points or
bars outside their band are marked. It is a diagnostic plot with no test
and no p-values. Design, validation and log:
`easyRasch2/dev/catfit_dif/PLAN.md`. Review log:
`easyRasch2/dev/code-review/2026-11-26-high-R-uncommitted.md`.

The module has no category fit analysis yet (neither `RMitemCatFit()` nor
`RMitemCatFitPlot()`), so there is nothing to update. This is a note for a
possible new analysis, not part of this release unless decided.

- Decision G6-a: add a category fit analysis to the module (with or
  without the group option), now or in a later release? Present the
  design to the user before any code, as for B2 and B3.
- Points for the design if yes. Types `calibration`, `adjacent` and
  `residuals` take a group variable, `restscore` does not. A group
  variable cannot be combined with an `RMitemCatFit()` result. At most
  four groups. The permutations default to 1000 with a group variable,
  so check the run time on a large dataset and decide whether the plot
  needs a cache (with `clearWith`). Rows with a missing group are
  dropped with a message, which the module would show as a note.
- `RMitemICCPlot()` with a DIF variable now gives each group its own point
  shape and an Okabe-Ito colour (decision D3 in the catfit_dif plan), and its
  caption says "Points (one shape per group)" instead of "Diamonds". The
  module's conditional ICC (`cicc`) plot changes with it. No module code
  change, but look at the canvas (with the G5 check above).

## G7. Item Infit MI: a null that repeats the imputation (added 2026-12-04)

easyRasch2 1.4.0.9011 rebuilds `RMitemInfitCutoffMI()` (uncommitted in
the package as of this date). Each iteration simulates a dataset from one
completed dataset, deletes the cells missing in the `mids` object, imputes
it again with the stored `mice` settings and pools. `RMitemInfitMI()` then
gives Westfall-Young corrected p-values and flags on them. Evidence:
`easyRasch2/dev/infit_mi.qmd`, the rasch_book chapter
`chapters/infit-mi.qmd` (draft), the plan `easyRasch2/dev/infit_mi/PLAN.md`
and the review log `easyRasch2/dev/code-review/infit-mi-option-c.md` (IM3
is this section). This replaces the G item on skipped imputations and the
G2 item on the MI plot.

**The module breaks without these changes.** `iteminfitmi.b.R:194-198`
strips the auxiliary variables by `mice::complete(action = "long")` and
`mice::as.mids()`. The rebuilt object records 0 mice iterations and the
default methods, so the null would impute with a different model, and
`RMitemInfitCutoffMI()` now stops on it. Do not bump the `Remotes:` SHA
before this section is done.

### Required changes

- [ ] **Remove `auxVars`** (user decision 2026-12-04, same as the
  package). Drop it from the `.a.yaml`, `.u.yaml`, all `clearWith` lists
  in the `.r.yaml`, the `aux_vars` code (lines 37-39, 82-87, 103-105,
  320-325) and the description. Saved analyses that used it lose the
  auxiliary predictors on rerun, so the pooled infit changes. NEWS, bold.
- [ ] **Pass the `mids` object from `.runMice()` directly** and delete the
  long-format round trip (lines 171-198) and its comment. With the items
  only in `mi_input`, the object holds the items only.
- [ ] **p-values, as in Item Infit.** Add `pValues` (default true) and
  `correction` (fwer, fdr_bh, fdr_by, default fwer) with the same titles,
  nested under `computeCutoff` in the same order as `iteminfit.u.yaml`.
  Add the `pValue` and `pAdjusted` columns with the same visibility rules,
  the `.init()` that calls `padjusted_title()`, the `use_pvalues` gate
  (stale nested option) and `set_columns_visible()`. Pass `p_value` and
  `correction` to `RMitemInfitMI()`. Copy the `misfit` and `pvalues`
  footnotes from `iteminfit.b.R`, and the `bidirectional_flag_note()`.
  Add `ferreira2024` and `westfallyoung1993` to the table `refs`.
- [ ] **Defaults that follow the package.** `hdciWidth` 99 to 95, and
  `iterations` 500 to 400 with the title of Item Infit ("Number of
  simulation iterations"). The iteration notes use the floor 400
  (`iteration_note(sim_iterations, 400L, ...)` and
  `pvalue_iteration_caveat(..., floor = 400L)`, as in Item Infit).
  NEWS, bold: flagged items change.
- [ ] **Cache the simulation only.** One `mice()` call takes well under a
  second, and the simulation is minutes, so follow Item Infit: cache the
  cutoff object through `run_cutoff_simulation(cached =, sig =, keys =)`
  in the plot state, and rerun `mice()` and `RMitemInfitMI()` on every
  run (deterministic with the seed). Then `pValues`, `correction` and
  `sortByInfit` change nothing that is expensive. The signature holds
  method, m, maxit, seed, iterations and HDCI width, and the key holds
  the item data. Drop the hidden `simCache` element and its test in
  `test-behavior.R`, or keep the element and store the cutoff there.
  Size: a `mids` object for n = 1000 and 20 items is 484 KB serialised,
  over the 500 KB state threshold with anything else, so it is not
  cached. The cutoff object with 400 iterations and 20 items is about
  250 KB, as for Item Infit.
- [ ] **Notes.** The HTML note says "N simulated datasets, each imputed
  again with the same mice settings (m imputations) and pooled" instead
  of "total simulation iterations across m imputed datasets", and no
  longer says "stacked". Lost iterations are reported with their reasons
  from `cutoff_res$failures` (a category missing in the simulated data,
  failure in `mice()`, or fewer than two imputed datasets that could be
  fitted), extending `iteration_attrition_note()` or next to it. The SE
  footnote ends with "base fit decisions on the p-values" instead of the
  expected range. One sentence on run time, since a run takes minutes.
- [ ] **Warnings from `RMitemInfitMI()`.** The handler counts warnings
  matching `^Model fitting failed for imputation` and muffles the rest.
  Check the current texts (`conditional_infit_mi.R` around lines 412 and
  485-495): an imputation lacking a lowest or middle category now gives
  its own warning naming the items. Show it as a footnote (the old G
  item). The mismatch warning (cutoff from another imputation) cannot
  fire, since the module builds both from the same object.
- [ ] **Plot.** `RMitemInfitPlot(data =)` would draw the complete-case
  observed infit, not the pooled one, so the module keeps its own copy.
  Read the outer interval from `cutoff_res$item_cutoffs` and compute the
  inner 66% interval with the same method, as G2 plans. Caption: "Pooled
  infit of N simulated datasets, each imputed again (m imputations)"
  instead of "Stacked results ... across m imputations".
- [ ] **Description** (`.a.yaml` and the menu text): rewrite the cutoff
  paragraph (no stacking), drop the auxiliary-variable sentence, state
  that the expected range and p-values include the imputation, and that
  a run takes minutes.
- [ ] **Tests.** Update the smoke test in `test-smoke.R:127` (no
  `auxVars`, add a run with `computeCutoff = TRUE` and few iterations).
  Add: p-value columns shown and hidden by `pValues`, values equal to
  `easyRasch2::RMitemInfitMI()` on the same `mids` object and seed, and a
  `pValues` or `correction` change that does not rerun the simulation
  (tampered-cache probe as for locdepgamma).

### Decisions needed

- **G7-a, default imputation method.** The module defaults to `polr`, the
  package studies used `pmm`. Every method is calibrated by
  construction, since the null repeats it, but the familywise error was
  verified for `pmm` only, and `pmm` kept the most misfit with about the
  same power as the others (chapter, power section). `polr` also needs
  the factor conversion and the retry with doubled `maxit`.
  Recommendation: default `pmm`, keep `polr`. NEWS, bold.
- **G7-b, `maxit` default 15.** The run time grows in proportion to
  `maxit`, since every iteration repeats the imputation. The package
  studies used 5, the `mice` default. At 15 the measured times (1.6
  minutes for 9 four-category items at n = 250, 4.3 minutes for 20
  dichotomous items) roughly triple. Recommendation: default 5 (the
  current minimum).
- **G7-c, `cart`.** Not studied in any stage. It stays calibrated by
  construction, its power is unknown. Keep it, or drop it (saved analyses
  with `cart` would fall back to the default).
- **G7-d, `iterations` maximum 5000.** On one core 5000 iterations take
  about an hour for nine items. Keep 5000 as in Item Infit, or lower it
  (for example 2000).
- **G7-e, parallel.** The module runs `parallel = FALSE`, like every
  other analysis. Keep that, with the run-time sentence in the note.
- **G7-f, outfit.** The package offers `statistic = "outfit"`, Item
  Infit does not. Not added, for consistency with Item Infit.
- **G7-g, plot in the package.** A package argument for observed values
  (for example `observed =` in `RMitemInfitPlot()`) would let the module
  call the package plot as Item Infit does, and remove the module copy.
  That is a package change, so ask before touching easyRasch2.

NEWS for this analysis: auxiliary variables removed, the expected range
now includes the imputation, flagging on corrected p-values, new
defaults (HDCI 95%, 400 iterations, and G7-a, G7-b), longer run time.
**Flagged items change.**

## G8. Person Change description: why the critical value is below 1.96 (added 2026-12-06)

The package help for `RMpersonChange()`, the easyRasch2 dev note
`dev/rci_exact_null.qmd` and the rasch_book chapters were corrected on
2026-12-06 after a decomposition done for the paper in
`paper_writing/rasch_rci_exact` (Section 2 there). The main reason the
critical value is below 1.96 is that the information-based standard errors
overstate how much the estimates vary away from the scale centre, so the
index has a null SD below 1 (about 0.90 on six items with four categories).
The dependence of the denominator on the same scores as the numerator is a
smaller, short-scale effect, and discreteness can push the other way near
the centre of a short scale.

- [ ] **`jamovi/personchange.a.yaml`, description lines 28-36** ("Why not
  1.96: ... damps the ratio and pulls both tails of the null inward") still
  names only the second effect. Rewrite to match the `RMpersonChange()` help
  paragraph "Why 1.96 is the wrong cutoff". The other module files contain
  no copy of the old wording (checked 2026-12-06), but check the rendered
  help after regenerating.
- Text only, results do not move, no NEWS entry needed.

## G9. Person Change: per-respondent default, conditional test, tie fix (added 2026-12-06)

Upstream plan: `easyRasch2/dev/rci_change_update/PLAN.md`. Evidence:
`easyRasch2/dev/rci_exact_null.qmd`, section "Update 2026-12-06". Status:
package code and help done 2026-12-07 (uncommitted). Do this section once
the module pins an easyRasch2 SHA that includes it.

What changes upstream and why:

- **Default critical values become per-respondent.** The pooled critical
  value controls the Type I error rate only on average over the sample (six
  items: 5.4% of unchanged respondents at the centre of the items, 0.2% three
  logits away; twelve items: 6.7% at the centre). The per-respondent null
  stays at or below 5.2% at every location. Pooled remains the right choice
  for group summaries such as the proportion of respondents with a flagged
  change.
- **New option: the test conditional on the two-occasion total** (Fischer,
  2003), mid-P p-value. Measurement null only (errors under
  `null = "retest"`). Upstream interface: `critical = "conditional"`.
  `crit_lower`/`crit_upper` hold the most extreme RCI not flagged at that
  respondent's total, `-Inf`/`Inf` when nothing can be flagged. The caption
  counts those respondents.
- **`conditional_crit` renamed `crit_scope = c("respondent", "pooled")`.**
  The old name still works with a deprecation warning, so the module's
  current calls (`personchange.b.R` lines 254 and 525) keep running but
  warn. The attribute and the `settings` column are now `crit_scope`.
- **Tie fix.** Respondents whose |RCI| equals the critical value were
  classified inconsistently (one of two mirror-image score pairs flagged, the
  other not, with the same p-value). Results move for those respondents only.

Module changes:

- [ ] `jamovi/personchange.a.yaml`: `conditionalCrit` default `false` ->
  `true`, or replace it with a list option `critScope` (Per respondent /
  Pooled over the sample) to mirror `crit_scope`. Update `personchange.b.R`
  calls to `crit_scope =` (lines 254, 525) to avoid the deprecation
  warning.
- [ ] Add the conditional test as an option, with a short description: no
  latent distribution or person estimate needed, measurement null only,
  extreme totals cannot be flagged. Disable or hide it under the retest null.
- [ ] Description text (with G8): say when to use pooled and when
  per-respondent, matching the help section "Pooled or per-respondent
  critical values".
- [ ] `dev/mockup_conditional_crit.R`: the per-respondent critical-value plot
  becomes the default view's companion rather than an opt-in extra. Recheck
  that it is shown when per-respondent is the default.
- [ ] Captions: the caption builder upstream reports medians under
  per-respondent critical values; check the module's own caption text.
- [ ] Saved analyses: opening an old analysis that relied on the pooled
  default will now give per-respondent results. Name this in NEWS (H).
- [ ] Results move: per-respondent default and the tie fix. List Person
  Change in the H NEWS section among analyses whose values move.

## H. Before building

- [ ] Header sync: `.a.yaml`, `0000.yaml`, README.
- [ ] One NEWS section that names which analyses' values move (C, D,
  G MML, B4 if the tree defaults change), the reduced Andersen LR-test DIF
  analysis (removed options and outputs, saved analyses affected), the new
  anchored DIF analysis and the new DIF impact analysis (B3), and the
  partial gamma DIF table without the asymptotic test (G5).
  Item Infit MI (G7): results change, see the G7 NEWS paragraph.
- [ ] Regenerate `.h.R` files, run the module tests against the new
  easyRasch2, build the `.jmo`.
- [ ] Pre-submission audit checklist (header sync, NEWS honesty, `.run()`
  length, UI casing, caches with `clearWith`, Imports).
