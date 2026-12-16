# DIF Impact: the module tables against easyRasch2::RMdifImpact().

di_data <- function() {
  d <- easyRasch2::phq9
  d$uni <- factor(ifelse(d$edu == "University", "university", "other"))
  d
}

di_run <- function(d, ..., refLevel = NULL, focalLevel = NULL,
                   compareRef = NULL, compareFocal = NULL) {
  suppressWarnings(difimpact(
    data = d, vars = paste0("q", 1:9), difVar = "gender",
    refLevel = refLevel, focalLevel = focalLevel,
    compareRef = compareRef, compareFocal = compareFocal, ...
  ))
}

di_pkg <- function(d, ...) {
  suppressWarnings(suppressMessages(easyRasch2::RMdifImpact(
    d[, paste0("q", 1:9)], dif_var = d$gender, output = "list", ...
  )))
}

test_that("impact, DIF, per-item and local tables match RMdifImpact()", {
  d <- di_data()
  r <- di_run(d, difItems = c("q2", "q9"), showItems = TRUE,
              showLocal = TRUE)
  p <- di_pkg(d, items = c("q2", "q9"))

  imp <- r$impactTable$asDF
  expect_equal(imp$impact, p$impact$Impact, tolerance = 1e-10)
  expect_equal(imp$lower, p$impact$lower, tolerance = 1e-10)
  expect_equal(imp$deltaSplit, p$impact$Delta_split, tolerance = 1e-10)
  expect_equal(imp$smd, p$impact$SMD, tolerance = 1e-10)
  expect_equal(r$difTable$asDF$dif, p$dif$DIF, tolerance = 1e-10)
  expect_equal(r$itemsTable$asDF$impact, p$items$Impact, tolerance = 1e-10)
  expect_equal(r$localTable$asDF$estimate, p$local$Estimate,
               tolerance = 1e-10)
})

test_that("swapping the reference group flips the impact and the shifts", {
  d <- di_data()
  a <- di_run(d, difItems = "q9", refLevel = "Female", focalLevel = "Male")
  b <- di_run(d, difItems = "q9", refLevel = "Male", focalLevel = "Female")
  ia <- a$impactTable$asDF
  ib <- b$impactTable$asDF
  # The WLE impact flips exactly. The sum-score impact only changes sign:
  # under split the focal group's sum score is equated to the reference
  # group's items, so swapping the groups changes the equating.
  wle <- ia$estimator == "WLE mean"
  expect_equal(ia$impact[wle], -ib$impact[wle], tolerance = 1e-6)
  expect_equal(sign(ia$impact[!wle]), -sign(ib$impact[!wle]))
  expect_equal(a$difTable$asDF$dif, -b$difTable$asDF$dif, tolerance = 1e-6)
})

test_that("the rates table pivots the package rates, sum and theta cut", {
  d <- di_data()
  for (sc in c("sum", "theta")) {
    cut <- if (sc == "sum") 10 else 0.5
    r <- di_run(d, difItems = "q9", showRates = TRUE, cut = cut,
                cutScale = sc)
    p <- di_pkg(d, items = "q9", cut = cut, cut_scale = sc)
    pr <- p$rates
    tab <- r$ratesTable$asDF
    expect_equal(nrow(tab), nrow(pr) / 3)
    expect_equal(tab$keep, pr$Estimate[pr$Strategy == "keep"],
                 tolerance = 1e-10)
    expect_equal(tab$split, pr$Estimate[pr$Strategy == "split"],
                 tolerance = 1e-10)
    expect_equal(tab$diff, pr$Estimate[pr$Strategy == "keep - split"],
                 tolerance = 1e-10)
    note <- r$ratesTable$notes$what$note
    expect_match(note, if (sc == "sum") "by the raw score" else "by the WLE")
    expect_match(note, "Lowest raw score classified")
  }
})

test_that("a compare variable gives the package's comparison", {
  d <- di_data()
  r <- di_run(d, difItems = "q9", compareVar = "uni")
  uni <- d$uni
  p <- di_pkg(d, items = "q9", compare_var = uni)
  expect_equal(r$impactTable$asDF$impact, p$impact$Impact,
               tolerance = 1e-10)
  expect_match(r$impactTable$notes$what$note, "university minus other")
  expect_match(r$impactTable$notes$what$note, "The share of Male is")
})

test_that("the compare variable cannot be the DIF variable", {
  d <- di_data()
  r <- di_run(d, difItems = "q9", compareVar = "gender")
  expect_match(r$groupNote$content, "is the DIF variable")
  expect_equal(r$impactTable$rowCount, 0)
})

test_that("a third group is left out with a note", {
  d <- di_data()
  d$grp3 <- factor(rep(c("a", "b", "c"), length.out = nrow(d)))
  r <- suppressWarnings(difimpact(
    data = d, vars = paste0("q", 1:9), difItems = "q9", difVar = "grp3",
    refLevel = "a", focalLevel = "c", compareRef = NULL,
    compareFocal = NULL
  ))
  expect_match(r$groupNote$content, "<b>b</b> are left out")
  s <- suppressWarnings(suppressMessages(easyRasch2::RMdifImpact(
    d[, paste0("q", 1:9)],
    dif_var = factor(ifelse(d$grp3 == "b", NA, as.character(d$grp3))),
    items = "q9", reference = "a", output = "list"
  )))
  expect_equal(r$impactTable$asDF$impact, s$impact$Impact,
               tolerance = 1e-10)
})

test_that("the same group twice gives a message", {
  d <- di_data()
  r <- di_run(d, difItems = "q9", refLevel = "Male", focalLevel = "Male")
  expect_match(r$groupNote$content, "both <b>Male</b>")
})

test_that("no DIF items gives a message", {
  d <- di_data()
  r <- di_run(d, difItems = NULL)
  expect_match(r$groupNote$content, "Items with DIF")
})

test_that("the cache is reused on a table toggle and refit on a cut change", {
  d <- di_data()
  a <- difimpactClass$new(
    options = difimpactOptions$new(
      vars = paste0("q", 1:9), difItems = "q9", difVar = "gender",
      showRates = TRUE, cut = 10, cutScale = "sum"),
    data = d)
  suppressWarnings(a$run())
  state <- a$results$impactCache$state
  state$res$impact$Impact <- c(99, 99)
  b <- difimpactClass$new(
    options = difimpactOptions$new(
      vars = paste0("q", 1:9), difItems = "q9", difVar = "gender",
      showRates = TRUE, cut = 10, cutScale = "sum", showLocal = TRUE),
    data = d)
  b$results$impactCache$setState(state)
  suppressWarnings(b$run())
  expect_equal(b$results$impactTable$asDF$impact, c(99, 99))

  c2 <- difimpactClass$new(
    options = difimpactOptions$new(
      vars = paste0("q", 1:9), difItems = "q9", difVar = "gender",
      showRates = TRUE, cut = 11, cutScale = "sum"),
    data = d)
  c2$results$impactCache$setState(state)
  suppressWarnings(c2$run())
  expect_false(isTRUE(all.equal(c2$results$impactTable$asDF$impact,
                                c(99, 99))))
})

test_that("stored state stays small", {
  d <- di_data()
  r <- di_run(d, difItems = c("q2", "q9"), showLocal = TRUE,
              localPlot = TRUE)
  kb <- function(x) length(memCompress(serialize(x, NULL), "gzip")) / 1024
  expect_lt(kb(r$impactCache$state), 500)
  expect_lt(kb(r$plotCache$state), 500)
})
