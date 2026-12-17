# Draft: numeric NA cells are shown as "NaN" (jmvcore)

Not sent. For the jamovi developers.

`Cell$asProtoBuf()` (R/cell.R, same in jmvcore 2.7.7 and 28.3) checks
`inherits(v, "numeric")` before `is.na(v)`:

```r
else if (inherits(v, "numeric")) {
    cell$d <- v
}
else if (is.na(v)) {
    if (is.nan(v))
        cell$d <- NaN
    else
        cell$o <- jamovi.coms.ResultsCell.Other$MISSING
}
```

A double `NA` (`NA_real_`) therefore goes out as a double and is shown as
"NaN", while a logical, integer or character `NA` is shown as an empty
cell. Because doubles never reach the second branch, its `is.nan()` test
is unreachable, which suggests the intended order is the reverse: test
`is.na()` first, so `NA_real_` becomes MISSING and `NaN` stays NaN.

Reproduce: in any analysis, `table$setRow(rowNo = 1, values = list(x =
NA_real_))` on a `number` column; jamovi shows "NaN".

Workaround in easyRasch2jmv 4.0.0: `er2_blank_na()` sets such cells to a
logical `NA` at the end of `.run()`.
