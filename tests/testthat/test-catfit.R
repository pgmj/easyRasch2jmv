# Category Fit, new in 4.0.0 (plan G6). The analysis delegates to
# easyRasch2::RMitemCatFit() and RMitemCatFitPlot(), so these tests pin the
# agreement with the package, the caching that keeps the simulation off the
# plot toggles, and the group plots.

catfit_items <- function() c("q1", "q2", "q3", "q4", "q5")
catfit_data  <- function() easyRasch2::phq9[1:300, ]

run_catfit <- function(..., state = NULL, group_state = NULL) {
  opts <- er2$catfitOptions$new(vars = catfit_items(), iterations = 60, ...)
  an <- er2$catfitClass$new(options = opts, data = catfit_data())
  if (!is.null(state)) an$results$catfitCache$setState(state)
  if (!is.null(group_state)) an$results$groupCache$setState(group_state)
  an$init()
  suppressWarnings(an$run())
  an$results
}

test_that("the table matches RMitemCatFit() with the same seed", {
  r <- run_catfit()
  pkg <- suppressWarnings(suppressMessages(easyRasch2::RMitemCatFit(
    catfit_data()[, catfit_items()], iterations = 60, parallel = FALSE,
    seed = 42L, output = "dataframe")))
  tb <- r$catfitTable$asDF
  expect_equal(tb$item, catfit_items())
  expect_equal(tb$pItem, pkg$p)
  expect_equal(tb$pAdjusted, pkg$padj)
  expect_equal(tb$p1, pkg$p_1)
  expect_equal(tb$p3, pkg$p_3)
  expect_equal(tb$flagged == "misfit" & !is.na(tb$flagged),
               pkg$padj < 0.05)
})

test_that("defaults: 400 iterations, FWER, calibration plot only", {
  o <- er2$catfitOptions$new()
  expect_equal(o$iterations, 400)
  expect_equal(o$correction, "fwer")
  expect_true(o$plotCalibration)
  expect_false(o$plotAdjacent || o$plotRestscore || o$plotResiduals)
})

test_that("one step column per step of the item with most categories", {
  r <- run_catfit()
  cols <- names(r$catfitTable$asDF)
  expect_true(all(c("p1", "p2", "p3") %in% cols))
  expect_false("p4" %in% cols)
})

test_that("ticking a plot reuses the simulation", {
  state <- run_catfit()$catfitCache$state
  expect_false(is.null(state$grobs$restscore))
  tampered <- state
  tampered$table$p[1L] <- 0.777
  # A plot toggle is outside the signature, so the cached table is reused.
  expect_equal(run_catfit(plotRestscore = TRUE,
                          state = tampered)$catfitTable$asDF$pItem[1L], 0.777)
  # The seed is in the signature, so the simulation reruns.
  expect_false(isTRUE(all.equal(
    run_catfit(seed = 7, state = tampered)$catfitTable$asDF$pItem[1L], 0.777)))
})

test_that("the cache holds built plots, not the 3 MB fit object", {
  state <- run_catfit()$catfitCache$state
  expect_null(state$sims)
  kb <- length(memCompress(serialize(state, NULL), "gzip")) / 1024
  expect_lt(kb, 500)
})

test_that("group plots appear only with a group variable", {
  r <- run_catfit()
  expect_false(r$calGroupPlot$visible)
  expect_null(r$groupCache$state)

  g <- run_catfit(groupVar = "gender", plotAdjacent = TRUE)
  expect_true(g$calGroupPlot$visible)
  expect_true(g$adjGroupPlot$visible)
  expect_false(is.null(g$groupCache$state$grobs$calibration))
  expect_match(g$catfitTable$notes$groups$note, "consistency band")
})

test_that("the group note is removed when the group variable is cleared", {
  # Regression (code review 2026-12-15, I2): catfitTable is not cleared by
  # groupVar, so the note from a run with a group variable stays unless the
  # run removes it. The stale note is planted before the run to stand in
  # for the earlier run.
  opts <- er2$catfitOptions$new(vars = catfit_items(), iterations = 60)
  an <- er2$catfitClass$new(options = opts, data = catfit_data())
  an$init()
  an$results$catfitTable$setNote("groups", "Group plots by 'gender': stale.")
  suppressWarnings(an$run())
  expect_null(an$results$catfitTable$notes$groups)
})

test_that("the group plots skip a group variable with too many groups", {
  d <- catfit_data()
  d$g5 <- factor(rep(letters[1:5], length.out = nrow(d)))
  opts <- er2$catfitOptions$new(vars = catfit_items(), iterations = 60,
                                groupVar = "g5")
  an <- er2$catfitClass$new(options = opts, data = d)
  an$init()
  suppressWarnings(an$run())
  expect_false(an$results$calGroupPlot$visible)
  expect_match(an$results$catfitTable$notes$groups$note, "2 to 4 groups")
})

test_that("a single item gives a message, not an error", {
  opts <- er2$catfitOptions$new(vars = "q1", iterations = 60)
  an <- er2$catfitClass$new(options = opts, data = catfit_data())
  an$init()
  an$run()
  expect_match(an$results$catfitNote$content, "at least <b>2 items</b>")
})

test_that("the note states the iteration count when it is below 400", {
  r <- run_catfit()
  expect_match(r$catfitNote$content, "based on 60 simulation iterations")
  expect_match(r$catfitNote$content, "Conditional Item Infit")
})
