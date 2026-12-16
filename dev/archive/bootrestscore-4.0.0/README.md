# Archived: Bootstrap Item-Restscore (`bootrestscore`)

Removed from the module on 2026-12-15, during work on 4.0.0 (built against
easyRasch2 1.5.0). The files were restored from git commit 91e614b
(2026-12-07) after deletion; they had not been edited since. `dev/` is in
`.Rbuildignore`, so nothing here is built or bundled.

## Why it was removed

Each bootstrap draw classifies items with the asymptotic item-restscore
test (`iarm::item_restscore()`), whose p-values are not calibrated under
the Rasch model: too many overfit flags in small samples, and too few
underfit flags at any sample size. With 20 dichotomous items at n = 150, at
least one BH flag occurred in 13.5% of datasets that fitted the model. The
flag rates inherit this, so they do not show whether items misfit. See the
rasch_book chapter
<https://pgmj.github.io/rasch_book/chapters/restscore-asymptotic-null.html>.
Item-Restscore Correlations with simulation-based cutoffs is the test to
use.

## State at removal

Written against easyRasch2 before 1.5.0 and **not** updated for it. Open
plan items that applied (section D of `dev/PLAN-easyRasch2-next-release.md`):

- D1: the package warns that the flags come from the miscalibrated
  asymptotic test; the module suppressed all warnings.
- From 1.5.0 an untestable item is left out of a resample rather than
  dropping the resample: an item never testable would give 0/0 = `NaN`,
  and the footnote's single iteration count would need to become per item
  (the package's `n_tested` column).

## Files

| File | Restore to |
|---|---|
| `R/bootrestscore.b.R` | `R/` |
| `R/bootrestscore.h.R` | `R/` (regenerate with `jmvtools::prepare(".")`) |
| `jamovi/bootrestscore.{a,r,u}.yaml` | `jamovi/` |
| `jamovi/0000-entry.yaml` | paste into `jamovi/0000.yaml` under `analyses:` (Item fit subgroup) |
| `README-entry.md` | README, item fit list |
| `tests/smoke-test.R` | `tests/testthat/test-smoke.R` |

It had no export in `NAMESPACE`. It used `er2_caption()` from
`R/utils-theme.R`, which still exists.
