# Code review: easyRasch2jmv 4.0.0 (uncommitted)

Run 2026-12-15, `/code-review medium`, on `git diff HEAD` (base 91e614b, v3.3.1) plus the untracked catfit and difimpact files. No code was run. Findings come from reading the code. I checked I1 to I3 against the source after the review. N1 to N5 are as the reviewer reported them and have not been checked.

## Status

| # | Where | Finding | Severity | Checked | Status |
|---|---|---|---|---|---|
| I1 | R/lrdif.b.R:486 | LR test n per group: vapply crashes when a group has no responding members | important | yes | fixed |
| I2 | R/catfit.b.R:228 | "Group plots by ..." note stays after groupVar is cleared | important | yes | fixed |
| I3 | R/reliability.b.R:523 | "Bootstrap band: ... dropped" note never removed | important | yes | fixed |
| N1 | R/lrdif.b.R:83 | Shared notes lost when reference = focal hides the anchored tables | nit | no | fixed |
| N2 | R/lrdif.b.R:421 | Gini criterion plot blocked by a failure at an unrelated level | nit | no | fixed |
| N3 | R/personchange.b.R:214 | Retest null + conditional returns before the retest SD table is filled | nit | no | fixed |
| N4 | R/difimpact.b.R:10 | `.calcOptions` unused; cache keys come from `sig` | nit | no | fixed |
| N5 | R/utils-theme.R:101 | `er2_caption("")` gives "*Note.* NA" | nit | no | fixed |

## Important

**I1.** `.fillLR()` takes the group names from `levels(dif_all)`, where `dif_all` is built at lrdif.b.R:59 with `droplevels()` after only the NA levels are removed. `easyRasch2:::.prepare_dif_data()` (utils-dif.R) also drops respondents with no item responses, and then calls `droplevels()` again (lines 20 to 22 of the function). `RMdifLR()` writes `n_<g>` only for the groups that are left (dif_lr.R:218). Suppose every member of a group answered no item. The lookup returns NULL, `vapply(..., numeric(1L))` errors, and the call sits outside the `tryCatch`. Fix: take the group names from the `n_` columns of `res`.

**I2.** `.runGroups()` returns at `if (is.null(gv)) return()` without clearing the `groups` note. The clearWith of `catfitTable` is vars, iterations, seed and correction, without groupVar, so the note stays after a later run. Fix: `self$results$catfitTable$setNote("groups", NULL)` before the early return.

**I3.** `ct$setNote("banddrop", ...)` is set only when `length(band_drop) > 0`. The clearWith of `curveTable` (vars, showCurve, useBenchmark, benchmark, nNodes) leaves out the band options, so the note stays after the band is turned off or redrawn without drops. Fix: `ct$setNote("banddrop", if (length(band_drop)) ... else NULL)`.

## Nits (not checked)

- **N1.** `first_table` is chosen before the same-group check. Choose it after, falling back to `lrTable`.
- **N2.** `.setPlotStates()` checks every entry of `cache$res`. It should check only `item`.
- **N3.** With Null = retest and Critical values = Conditional, the analysis shows only a message, although "Estimate retest SD" is ticked. Run `.fillRetest()` first.
- **N4.** Remove `.calcOptions`, or build `sig` from it.
- **N5.** Return the bare prefix when `length(lines) == 0L`.

## Fixes (2026-12-15, uncommitted, user-approved)

- **I1** `.fillLR()` takes the group names from the `n_` columns of the `RMdifLR()` result. Scratch check: a third group whose 5 members answered no item now gives the LR table with "Groups: A (n = 146), B (n = 154). Left out: 5 without item responses." instead of an error.
- **I2** `.runGroups()` clears the `groups` note before returning when there is no group variable.
- **I3** The `banddrop` note is always set, to NULL when nothing was dropped.
- **N1** The reference and focal groups are chosen before the data notes, and `first_table` skips the anchored tables when they are hidden. Scratch check: with reference = focal, the sparse note is now on `lrTable`.
- **N2** The criterion plot is blocked only by a failure at the item level.
- **N3** With the retest null and conditional critical values, `.fillRetest()` runs before the message, and `changePlot` is hidden. The theta-range check moved before this branch, since `.fillRetest()` uses it.
- **N4** `.calcOptions` removed from `difimpact.b.R`.
- **N5** `er2_caption()` returns the bare "*Note.*" when the body is empty.

Tests (container): behavior 321 pass (1 skip), helpers-notes 97, smoke 76, catfit 28, difimpact 35, personchange 71, no failures. Regression tests added 2026-12-16:
- I1: `test-behavior.R`, "lrdif: LR test survives a group whose members answered no item".
- I2: `test-catfit.R`, "the group note is removed when the group variable is cleared".
- I3: `test-behavior.R`, "the bootstrap band note is removed when nothing was dropped".

The I2 and I3 tests place the stale note on the table after `init()` and before `run()`, standing in for the earlier run, since a wrapper call always starts with an empty table. Each test passes on the fixed code and fails on a scratch copy with its fix undone: I1 with an error, I2 and I3 with the note still present.
