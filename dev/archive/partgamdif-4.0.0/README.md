# Archived: Partial Gamma DIF (`partgamdif`)

Removed from the module on 2026-12-15, during work on 4.0.0 (built against
easyRasch2 1.5.0). This folder holds the analysis as it was at removal,
working and with all tests passing, so it can be reintroduced. `dev/` is in
`.Rbuildignore`, so nothing here is built or bundled.

## Why it was removed

Partial gamma conditions on the total score, which includes the items with
DIF and has no anchor. DIF in one item shifts the other items'
coefficients in the opposite direction, so an item can be flagged only
because another item has DIF, and the correction across items does not
prevent this (the simulation has no DIF in any item, so a flag shows DIF
somewhere, not in the flagged item). The module now covers the question
with better tools:

- *DIF Tests (LR and Anchored)* (`RMdifAnchor()`, `RMdifLR()`): per-item
  DIF in logits through an anchor, with a calibrated correction.
- *Tree-Based DIF* (`RMdifTree()`): the same partial gamma coefficient,
  with iterative purification.
- *Conditional ICC* with a DIF variable still labels each panel with the
  partial gamma coefficient, as an effect size.

The module does not have to include every easyRasch2 function
(user decision 2026-12-15).

## State at removal

Already updated to easyRasch2 1.5.0 (plan section G5, done the same day):

- No asymptotic test (the package removed it). Without the simulation the
  table shows gamma (and SE if ticked), flags nothing, and a note says to
  enable the simulation.
- With the simulation: expected range, bootstrap p-values with a
  familywise or FDR correction, flags identical to `RMdifGamma()`.
- Plot: `easyRasch2::RMdifGammaPlot()` with a module caption that says
  whether flags use the adjusted p-value or the expected range.
- Footnote on artificial DIF (text above, ending "Test flagged items with
  'DIF Tests (LR and Anchored)'").
- Simulation cached in the plot state (`run_cutoff_simulation()`).

## Files

| File | Restore to |
|---|---|
| `R/partgamdif.b.R` | `R/` |
| `R/partgamdif.h.R` | `R/` (hand-edited for 4.0.0; regenerate with `jmvtools::prepare(".")`) |
| `jamovi/partgamdif.{a,r,u}.yaml` | `jamovi/` |
| `jamovi/0000-entry.yaml` | paste into `jamovi/0000.yaml` under `analyses:` (DIF subgroup) |
| `README-entry.md` | README, "Differential item functioning" list |
| `tests/test-behavior.R`, `tests/test-smoke.R` | the full test files at removal; copy back the blocks that call `er2$partgamdif` |

## To restore

1. Copy the files back as in the table.
2. Add `export(partgamdifClass)` and `export(partgamdif)` to `NAMESPACE`
   (or rerun roxygen).
3. Tests that covered it: in `test-behavior.R`, "partgamdif reuses the
   cutoff simulation when only display options change", "partgamdif
   bootstrap p-values match easyRasch2 and flag on adjusted p", and the
   partgamdif parts of "asymptotic p-value columns are hidden ...", "a
   failed simulation shows ...", the simulation-failure notice test (its
   `runs` list and the `RMdifGammaCutoff` mock) and "Flagged columns say
   beyond cutoff ...". In `test-smoke.R`, "partial gamma DIF runs (and
   with cutoff)".
4. Tree-Based DIF's A/B/C footnote (`diftree.b.R`, `diftree.a.yaml`,
   header) pointed to this analysis before removal; it now points to DIF
   Tests (LR and Anchored).
5. `er2_wrap_labels()` was deleted from `R/utils-theme.R` once unused; a
   copy is in `R/er2_wrap_labels.R` here. The archived analysis does not
   call it.
6. Check against the easyRasch2 version current at the time.
