test_that("bootstrap item-restscore runs", {
  d <- dich_data()
  expect_no_error(suppressWarnings(
    r <- er2$bootrestscore(data = d, vars = names(d),
                           iterations = 60, samplesize = 100)))
  expect_gt(r$bootstrapTable$rowCount, 0)
})
