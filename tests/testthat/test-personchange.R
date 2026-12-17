# Person Change, new in 3.2.0. These tests encode the decisions that the
# analysis would otherwise lose silently: that items are paired by position,
# that the critical value is enumerated rather than taken from a normal
# distribution, and that rows without data at one occasion are dropped
# before they reach a package call that cannot survive them.

test_that("the analysis runs and reports an exact critical value below 1.96", {
  d <- change_data()
  r <- suppressWarnings(er2$personchange(
    data = d, vars1 = change_t1(), vars2 = change_t2(), id = "pid"))

  sm <- r$summaryTable$asDF
  crit_hi <- sm$value[sm$statistic == "Critical value (upper)"]
  crit_lo <- sm$value[sm$statistic == "Critical value (lower)"]

  # The whole reason the module offers no 1.96 cutoff: on a
  # six-item scale the enumerated value sits well below the normal one.
  expect_lt(crit_hi, 1.96)
  expect_gt(crit_hi, 1.4)
  # Two-sided with equal missingness is exchangeable, so the bounds agree.
  expect_equal(crit_hi, -crit_lo, tolerance = 1e-8)
})

test_that("the pairing table lists every pair in box order", {
  d <- change_data()
  r <- suppressWarnings(er2$personchange(
    data = d, vars1 = change_t1(), vars2 = change_t2()))
  pt <- r$pairingTable$asDF
  expect_equal(nrow(pt), 6L)
  expect_equal(pt$item1, change_t1())
  expect_equal(pt$item2, change_t2())
  expect_true("pairing" %in% names(r$pairingTable$notes))
})

test_that("reversing one box changes the pairing, and the results with it", {
  d <- change_data()
  straight <- suppressWarnings(er2$personchange(
    data = d, vars1 = change_t1(), vars2 = change_t2(), showTable = TRUE))
  crossed <- suppressWarnings(er2$personchange(
    data = d, vars1 = change_t1(), vars2 = rev(change_t2()),
    showTable = TRUE))

  # Pairing by position is the analysis's main hazard: a reversed box is
  # accepted and produces a different, plausible-looking answer. The
  # pairing table is the only thing that shows it, which is why it sits
  # above the figure.
  expect_equal(crossed$pairingTable$asDF$item2, rev(change_t2()))
  # Compared on the per-respondent p-values. The flagged counts can tie by
  # chance (they did under per-respondent critical values).
  expect_false(isTRUE(all.equal(straight$changeTable$asDF$pValue,
                                crossed$changeTable$asDF$pValue)))
})

test_that("unequal box lengths give a note rather than an error", {
  d <- change_data()
  expect_no_error(suppressWarnings(
    r <- er2$personchange(data = d, vars1 = change_t1(),
                          vars2 = change_t2()[1:5])))
  expect_match(r$changeNote$content, "same number of items")
})

test_that("fewer than two items per occasion gives the guard note", {
  d <- change_data()
  expect_no_error(suppressWarnings(
    r <- er2$personchange(data = d, vars1 = change_t1()[1],
                          vars2 = change_t2()[1])))
  expect_match(r$changeNote$content, "at least")
})

test_that("rows with no data at one occasion are dropped, not passed on", {
  d <- change_data()
  d[1:5, change_t2()] <- NA
  # The bundled easyRasch2 fails its CML fit on an all-NA row ("subscript
  # out of bounds"), so this has to be handled module-side.
  expect_no_error(suppressWarnings(
    r <- er2$personchange(data = d, vars1 = change_t1(),
                          vars2 = change_t2())))
  sm <- r$summaryTable$asDF
  expect_equal(sm$value[sm$statistic == "Respondents tested"], 145)
  expect_match(sm$notes[sm$statistic == "Respondents tested"], "of 150")
})

test_that("partial missingness at one occasion is retained", {
  d <- change_data()
  d[1:20, change_t2()[5:6]] <- NA
  r <- suppressWarnings(er2$personchange(
    data = d, vars1 = change_t1(), vars2 = change_t2()))
  sm <- r$summaryTable$asDF
  expect_equal(sm$value[sm$statistic == "Respondents tested"], 150)
})

test_that("the class counts add up to the respondents tested", {
  d <- change_data()
  r <- suppressWarnings(er2$personchange(
    data = d, vars1 = change_t1(), vars2 = change_t2()))
  sm <- r$summaryTable$asDF
  n <- sm$value[sm$statistic == "Respondents tested"]
  parts <- sm$value[sm$statistic %in% c("Increase in theta",
                                        "No change detected",
                                        "Decrease in theta")]
  expect_equal(sum(parts), n)
})

test_that("a one-sided test leaves the untested bound empty", {
  d <- change_data()
  r <- suppressWarnings(er2$personchange(
    data = d, vars1 = change_t1(), vars2 = change_t2(),
    direction = "increase"))
  sm <- r$summaryTable$asDF
  expect_true(is.na(sm$value[sm$statistic == "Critical value (lower)"]))
  expect_match(sm$notes[sm$statistic == "Critical value (lower)"], "not tested")
  # One tail carries the whole alpha, so the bound is lower than two-sided.
  two <- suppressWarnings(er2$personchange(
    data = d, vars1 = change_t1(), vars2 = change_t2()))
  two_hi <- two$summaryTable$asDF
  expect_lt(sm$value[sm$statistic == "Critical value (upper)"],
            two_hi$value[two_hi$statistic == "Critical value (upper)"])
})

test_that("the retest null widens the critical band and detects less change", {
  d <- change_data()
  meas <- suppressWarnings(er2$personchange(
    data = d, vars1 = change_t1(), vars2 = change_t2()))
  ret <- suppressWarnings(er2$personchange(
    data = d, vars1 = change_t1(), vars2 = change_t2(),
    nullType = "retest", retestSd = 0.4))
  flagged <- function(x) {
    sm <- x$summaryTable$asDF
    sum(sm$value[sm$statistic %in% c("Increase in theta", "Decrease in theta")])
  }
  expect_lte(flagged(ret), flagged(meas))
  expect_match(ret$summaryTable$notes$null$note, "occasion")
})

test_that("per-respondent critical values vary and report a median", {
  d <- change_data()
  r <- suppressWarnings(er2$personchange(
    data = d, vars1 = change_t1(), vars2 = change_t2(),
    critical = "respondent", showTable = TRUE))
  ct <- r$changeTable$asDF
  expect_gt(length(unique(round(ct$critUpper, 6))), 1L)
  sm <- r$summaryTable$asDF
  expect_match(sm$notes[sm$statistic == "Critical value (upper)"], "Median")
})

test_that("the per-respondent table is off by default and filters when asked", {
  d <- change_data()
  off <- suppressWarnings(er2$personchange(
    data = d, vars1 = change_t1(), vars2 = change_t2()))
  expect_false(off$changeTable$visible)

  all_rows <- suppressWarnings(er2$personchange(
    data = d, vars1 = change_t1(), vars2 = change_t2(), showTable = TRUE))
  only_flagged <- suppressWarnings(er2$personchange(
    data = d, vars1 = change_t1(), vars2 = change_t2(),
    showTable = TRUE, flaggedOnly = TRUE))
  expect_equal(nrow(all_rows$changeTable$asDF), 150L)
  expect_lt(nrow(only_flagged$changeTable$asDF), 150L)
  expect_true(all(only_flagged$changeTable$asDF$changeClass != "none detected"))
})

test_that("the retest SD table reports the estimate without applying it", {
  d <- change_data()
  r <- suppressWarnings(er2$personchange(
    data = d, vars1 = change_t1(), vars2 = change_t2(),
    estimateRetestSd = TRUE, retestIter = 60, retestBootIter = 60))
  rt <- r$retestTable$asDF
  expect_equal(nrow(rt), 4L)
  expect_true(any(grepl("Retest SD", rt$quantity)))
  # Reported, never silently fed back into the test: the null in force
  # must still be the one shown in the options.
  expect_match(r$retestTable$notes$use$note, "not applied automatically")
  expect_match(r$retestTable$notes$valid$note, "stability study")
  expect_match(r$summaryTable$notes$null$note, "measurement error")
})

test_that("dropped rows keep their original row numbers", {
  # Output variables are written back to the spreadsheet by row number, so
  # the mapping from the analysed subset to the full data has to survive
  # the drop. jamovi drives Output options from the UI and they cannot be
  # set from R, so the mapping is asserted through the default IDs, which
  # are built from the same index.
  d <- change_data()
  d[1:5, change_t2()] <- NA
  r <- suppressWarnings(er2$personchange(
    data = d, vars1 = change_t1(), vars2 = change_t2(), showTable = TRUE))

  ids <- r$changeTable$asDF$id
  expect_equal(length(ids), 145L)
  expect_equal(ids[1], "6")
  expect_equal(ids[145], "150")
})

test_that("a supplied ID variable is carried through to the results", {
  d <- change_data()
  d[1:5, change_t2()] <- NA
  r <- suppressWarnings(er2$personchange(
    data = d, vars1 = change_t1(), vars2 = change_t2(), id = "pid",
    showTable = TRUE))
  ids <- r$changeTable$asDF$id
  expect_equal(ids[1], "P6")
  expect_equal(ids[145], "P150")
})

# 3.2.1 audit fixes. Both of these are about how often work runs, not what
# it produces, so they are pinned with the tampered-value probe used
# elsewhere: a tampered number can only reach the output if the cached
# object was reused instead of recomputed.

test_that("the pooled critical value is computed on the cache's cold path", {
  d <- change_data()
  run <- function(state, ...) {
    opts <- er2$personchangeOptions$new(vars1 = change_t1(),
                                        vars2 = change_t2(),
                                        critical = "respondent", ...)
    an <- er2$personchangeClass$new(options = opts, data = d)
    if (!is.null(state)) an$results$changeCache$setState(state)
    suppressWarnings(an$run())
    an$results
  }

  state <- run(NULL)$changeCache$state
  expect_true(is.finite(state$pooled))

  tampered <- state
  tampered$pooled <- 9.99
  # A table toggle is outside the signature, so the whole cold path,
  # the pooled enumeration included, must be skipped.
  expect_equal(run(tampered, showTable = TRUE)$critPlot$state$pooled, 9.99)
  # alpha is in the signature, so the cache misses and it is recomputed.
  expect_false(isTRUE(all.equal(
    run(tampered, alpha = 0.01)$critPlot$state$pooled, 9.99)))
})

test_that("the pooled enumeration is skipped when the figure is off", {
  # It used to run on every .run() whenever the conditional figure was on.
  # It must now run on a cold path, and only when that figure is on at all.
  d <- change_data()
  opts <- er2$personchangeOptions$new(vars1 = change_t1(),
                                      vars2 = change_t2(),
                                      critical = "pooled")
  an <- er2$personchangeClass$new(options = opts, data = d)
  suppressWarnings(an$run())
  expect_true(is.na(an$results$changeCache$state$pooled))
})

test_that("a negative occasion variance leaves the retest SD cells empty", {
  # Identical responses at both occasions: the change has no variance, so
  # the occasion variance is negative and RMretestSD() returns sd = NA_real_.
  # A numeric NA reaches jamovi as a number and shows as "NaN"; the cell
  # must be a logical NA, which jamovi shows as an empty (missing) cell.
  d <- change_data()
  d[change_t2()] <- d[change_t1()]
  r <- suppressWarnings(er2$personchange(
    data = d, vars1 = change_t1(), vars2 = change_t2(),
    estimateRetestSd = TRUE, retestIter = 60, retestBootIter = 60))
  rt <- r$retestTable
  expect_lt(rt$asDF$value[rt$asDF$quantity == "Occasion variance"], 0)
  for (col in c("value", "lower", "upper")) {
    v <- rt$getCell(rowKey = "sd", col)$value
    expect_true(is.logical(v) && is.na(v), info = col)
  }
  expect_match(rt$notes$negative$note, "no retest SD is reported")
})

test_that("the retest SD simulation is cached on its own signature", {
  d <- change_data()
  run <- function(state, iter = 60, ...) {
    opts <- er2$personchangeOptions$new(
      vars1 = change_t1(), vars2 = change_t2(),
      estimateRetestSd = TRUE, retestIter = iter, retestBootIter = 60, ...)
    an <- er2$personchangeClass$new(options = opts, data = d)
    if (!is.null(state)) an$results$retestCache$setState(state)
    suppressWarnings(an$run())
    an$results
  }
  sd_of <- function(r) {
    rt <- r$retestTable$asDF
    rt$value[rt$quantity == "Retest SD per occasion"]
  }

  state <- run(NULL)$retestCache$state
  expect_false(is.null(state$sig))

  tampered <- state
  tampered$res$sd[1L] <- 1.234
  # Toggling a table the simulation has nothing to do with must not rerun it.
  expect_equal(sd_of(run(tampered, showTable = TRUE)), 1.234)
  # The iteration count does change the simulation.
  expect_false(isTRUE(all.equal(sd_of(run(tampered, iter = 80)), 1.234)))
})

test_that("the interval width reruns the retest SD only with the bootstrap on", {
  # RMretestSD() reads conf_int only inside the bootstrap, so with the
  # bootstrap off the width cannot move any number and must not cost a
  # simulation. The clearWith half of this is asserted in test-behavior.R,
  # since setState() writes past it.
  d <- change_data()
  run <- function(state, boot, width) {
    opts <- er2$personchangeOptions$new(
      vars1 = change_t1(), vars2 = change_t2(),
      estimateRetestSd = TRUE, retestIter = 60, retestBootIter = 60,
      retestBoot = boot, confInt = width)
    an <- er2$personchangeClass$new(options = opts, data = d)
    if (!is.null(state)) an$results$retestCache$setState(state)
    suppressWarnings(an$run())
    an$results
  }
  sd_of <- function(r) {
    rt <- r$retestTable$asDF
    rt$value[rt$quantity == "Retest SD per occasion"]
  }

  off <- run(NULL, boot = FALSE, width = 95)$retestCache$state
  tampered <- off
  tampered$res$sd[1L] <- 1.234
  expect_equal(sd_of(run(tampered, boot = FALSE, width = 80)), 1.234)

  # With the bootstrap on, the width sizes the interval and is a miss.
  on <- run(NULL, boot = TRUE, width = 95)$retestCache$state
  tampered <- on
  tampered$res$sd[1L] <- 1.234
  expect_false(isTRUE(all.equal(
    sd_of(run(tampered, boot = TRUE, width = 80)), 1.234)))
})

test_that("both tables are structured and labelled before .run()", {
  # The pairing table exists to be read before the figure it validates, so
  # it must not wait on the enumeration. rows: (vars1) plus a prefill in
  # .init() means it is complete as soon as variables are dropped in.
  d <- change_data()
  opts <- er2$personchangeOptions$new(vars1 = change_t1(),
                                      vars2 = change_t2(),
                                      estimateRetestSd = TRUE)
  an <- er2$personchangeClass$new(options = opts, data = d)
  an$init()

  pt <- an$results$pairingTable$asDF
  expect_equal(nrow(pt), 6L)
  expect_equal(pt$item1, change_t1())
  expect_equal(pt$item2, change_t2())
  expect_true("pairing" %in% names(an$results$pairingTable$notes))

  rt <- an$results$retestTable$asDF
  expect_equal(nrow(rt), 4L)
  expect_equal(rt$quantity[4], "Retest SD per occasion")
  expect_true(all(is.na(rt$value)))
})

test_that("an unequal pairing is shown rather than left blank", {
  # .init() cannot pair what has no partner, but the Time 1 side is still
  # worth showing: the user is mid-drag, and the note explains the rule.
  d <- change_data()
  opts <- er2$personchangeOptions$new(vars1 = change_t1(),
                                      vars2 = change_t2()[1:3])
  an <- er2$personchangeClass$new(options = opts, data = d)
  an$init()
  pt <- an$results$pairingTable$asDF
  expect_equal(nrow(pt), 6L)
  expect_equal(pt$item1, change_t1())
  expect_true(all(is.na(pt$item2)))
})

# easyRasch2 1.5.0 (plan G9): per-respondent critical values by default, the
# test conditional on the two-occasion total, and crit_scope in place of the
# deprecated conditional_crit.

pc_package <- function(d, ...) {
  keep <- rowSums(!is.na(d[change_t1()])) > 0 & rowSums(!is.na(d[change_t2()])) > 0
  d1 <- d[keep, change_t1()]; d2 <- d[keep, change_t2()]
  names(d2) <- names(d1) <- change_t1()
  suppressWarnings(suppressMessages(easyRasch2::RMpersonChange(
    d1, d2, id = d$pid[keep], parallel = FALSE, ...)))
}

test_that("the critical-value default follows RMpersonChange()", {
  opts <- er2$personchangeOptions$new()
  expect_equal(opts$critical, "respondent")
  expect_equal(formals(easyRasch2::RMpersonChange)$crit_scope, "respondent")
})

test_that("each critical-value choice matches the package classification", {
  d <- change_data()
  for (choice in c("respondent", "pooled", "conditional")) {
    r <- suppressWarnings(er2$personchange(
      data = d, vars1 = change_t1(), vars2 = change_t2(), id = "pid",
      critical = choice, showTable = TRUE))
    pkg <- if (choice == "conditional") pc_package(d, critical = "conditional")
           else pc_package(d, crit_scope = choice)
    ct <- r$changeTable$asDF
    expect_equal(ct$changeClass, as.character(pkg$change_class), info = choice)
    expect_equal(ct$pValue, pkg$p_value, tolerance = 1e-10, info = choice)
  }
})

test_that("no deprecation warning reaches the package call", {
  d <- change_data()
  expect_no_warning(er2$personchange(
    data = d, vars1 = change_t1(), vars2 = change_t2(), critical = "pooled"))
})

test_that("the conditional test stops under the retest null with a message", {
  d <- change_data()
  r <- suppressWarnings(er2$personchange(
    data = d, vars1 = change_t1(), vars2 = change_t2(),
    critical = "conditional", nullType = "retest"))
  expect_match(r$changeNote$content, "measurement null only")
})

test_that("the conditional test counts respondents it cannot flag", {
  d <- change_data()
  r <- suppressWarnings(er2$personchange(
    data = d, vars1 = change_t1(), vars2 = change_t2(),
    critical = "conditional", showTable = TRUE))
  pkg <- pc_package(d, critical = "conditional")
  n_inf <- sum(!is.finite(pkg$crit_lower) & !is.finite(pkg$crit_upper))
  if (n_inf > 0L) {
    expect_match(r$summaryTable$notes$unflaggable$note,
                 paste0("^", n_inf, " of "))
  }
  expect_match(r$changeNote$content, "Fischer, 2003")
  # The figure is for per-respondent values only.
  expect_false(r$critPlot$visible)
})
