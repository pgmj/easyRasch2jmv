# Unit tests for the iteration-guidance note helpers.

test_that("iteration_note is silent above the default and shown at/below it", {
  expect_identical(er2$iteration_note(300L, 250L), "")
  expect_match(er2$iteration_note(250L, 250L), "publication-ready")
  expect_match(er2$iteration_note(60L, 250L),  "publication-ready")
})

test_that("iteration_note corrected variant names the minimum and the final range", {
  # `corrected` covers every analysis that flags on the Westfall-Young
  # p-value: conditional infit and, from module 3.1.0, both local
  # dependence analyses.
  msg <- er2$iteration_note(100L, 200L, corrected = TRUE)
  expect_match(msg, "400")
  expect_match(msg, "1000 to 2000")
  expect_match(msg, "Johansson, 2026")
  # the withdrawn small-sample exception is gone
  expect_false(grepl("detection power", msg))
  # the generic variant carries neither
  expect_false(grepl("400", er2$iteration_note(100L, 200L)))
})

test_that("pvalue_iteration_caveat is about reproducibility, in two tiers", {
  # From easyRasch2 1.5.0 the Westfall-Young rate is nominal at any number
  # of iterations, so neither tier may call the correction liberal.
  low <- er2$pvalue_iteration_caveat(200L)
  expect_match(low, "based on 200 simulation iterations, below the recommended 400")
  expect_match(low, "controlled at any number of iterations")
  expect_match(low, "may change with the seed")
  expect_false(grepl("liberal", low))
  mid <- er2$pvalue_iteration_caveat(400L)
  expect_match(mid, "controlled at this many iterations")
  expect_match(mid, "can still change with the seed")
  expect_false(grepl("liberal|below the recommended", mid))
  # silent once high enough
  expect_identical(er2$pvalue_iteration_caveat(1000L), "")
  # count already stated: no repeat of the number
  expect_false(grepl("\\b200\\b", er2$pvalue_iteration_caveat(200L, count_stated = TRUE)))
  expect_match(er2$pvalue_iteration_caveat(200L, count_stated = TRUE),
               "^ This is below the recommended 400\\.")
})

test_that("pvalue_iteration_caveat follows the correction and the unit", {
  fdr <- er2$pvalue_iteration_caveat(200L, correction = "fdr_bh",
                                     unit = "item pairs")
  expect_match(fdr, "false discovery rate is controlled once")
  expect_match(fdr, "each of the item pairs")
  expect_match(er2$pvalue_iteration_caveat(500L, unit = "item pairs"),
               "Flags for item pairs")
})

test_that("iteration_attrition_note explains the shortfall and the remedy", {
  msg <- er2$iteration_attrition_note(391L, 400L)
  expect_match(msg, "9 of the 400 simulated datasets")
  expect_match(msg, "unused response category")
  expect_match(msg, "rest on 391 datasets")
  expect_match(msg, "Increase the number of simulation iterations")
  # no instability clause when the surviving count is still healthy
  expect_false(grepl("may be unstable", msg))
  # but there is one when it is not
  expect_match(er2$iteration_attrition_note(53L, 400L), "may be unstable")
  # silent when nothing was lost
  expect_identical(er2$iteration_attrition_note(400L, 400L), "")
  expect_identical(er2$iteration_attrition_note(400L, NULL), "")
})

test_that("interval_flagging_note reports the familywise rate it implies", {
  # 1 - .95^9 = 37%
  msg <- er2$interval_flagging_note(0.95, 9L)
  expect_match(msg, "familywise error rate of about 37%")
  expect_match(msg, "9 items")
  expect_match(msg, "Bootstrap p-values")
  # 1 - .99^20 = 18%
  expect_match(er2$interval_flagging_note(0.99, 20L), "about 18%")
  # unusable inputs stay silent rather than guessing
  expect_identical(er2$interval_flagging_note(NULL, 9L), "")
  expect_identical(er2$interval_flagging_note(1, 9L), "")
  expect_identical(er2$interval_flagging_note(NA_real_, 9L), "")
  expect_identical(er2$interval_flagging_note(0.95, 0L), "")
})

test_that("interval_flagging_note counts item pairs when asked to", {
  # Pairs grow quadratically in items, so the same width buys a far worse
  # rate: 1 - .95^36 = 84% over the 36 pairs of a nine-item scale.
  msg <- er2$interval_flagging_note(0.95, 36L, unit = "item pairs")
  expect_match(msg, "familywise error rate of about 84%")
  expect_match(msg, "36 item pairs")
  expect_match(msg, "^ Item pairs are flagged")
  # the default is still items, so existing callers are unaffected
  expect_match(er2$interval_flagging_note(0.95, 9L), "^ Items are flagged")
})

test_that("iteration_attrition_note also covers a short run that lost nothing", {
  # Absorbed from the former low_iteration_caveat(), so one helper now serves
  # every analysis and no call site has to branch between the two.
  expect_identical(er2$iteration_attrition_note(100L, 100L), "")
  expect_identical(er2$iteration_attrition_note(250L, 250L), "")
  msg <- er2$iteration_attrition_note(40L, 40L)
  expect_match(msg, "only 40 iterations")
  expect_match(msg, "may be unstable")
  # and without a requested count at all
  expect_match(er2$iteration_attrition_note(40L), "only 40 iterations")
  expect_identical(er2$iteration_attrition_note(250L), "")
  # a run that is both short and lossy reports the loss, with the caveat
  both <- er2$iteration_attrition_note(40L, 400L)
  expect_match(both, "360 of the 400 simulated datasets")
  expect_match(both, "may be unstable")
})

test_that("every reference key an analysis lists is defined in 00refs.yaml", {
  # A key with no entry is dropped silently at build time, so the citation in
  # the note has nothing to resolve against.
  root <- testthat::test_path("..", "..")
  if (!dir.exists(file.path(root, "jamovi"))) root <- "."
  skip_if_not(dir.exists(file.path(root, "jamovi")), "jamovi/ not found")

  defined <- names(yaml::read_yaml(file.path(root, "jamovi", "00refs.yaml"))$refs)
  for (f in list.files(file.path(root, "jamovi"), pattern = "[.]r[.]yaml$",
                       full.names = TRUE)) {
    y <- yaml::read_yaml(f)
    used <- unlist(lapply(y$items, function(it) it$refs))
    expect_true(all(used %in% defined),
                info = paste(basename(f), ":",
                             paste(setdiff(used, defined), collapse = ", ")))
  }
})

test_that("analyses that cite the 2026 preprint list it as a reference", {
  # The iteration and interval-flagging notes name Johansson (2026) in text,
  # so the analyses that can emit them have to carry the reference.
  root <- testthat::test_path("..", "..")
  if (!dir.exists(file.path(root, "jamovi"))) root <- "."
  skip_if_not(dir.exists(file.path(root, "jamovi")), "jamovi/ not found")

  for (a in c("iteminfit", "iteminfitmi", "locdepq3", "locdepgamma")) {
    y <- yaml::read_yaml(file.path(root, "jamovi", paste0(a, ".r.yaml")))
    used <- unlist(lapply(y$items, function(it) it$refs))
    expect_true("johansson2026_cutoffs" %in% used, info = a)
  }
})

test_that("bidirectional_flag_note appears only with flags in both directions", {
  both <- er2$bidirectional_flag_note(c("overfit", "", "underfit"))
  expect_match(both, "both directions")
  expect_match(both, "removing the clearest misfit")
  # NULL, not "", so setNote() removes a note left over from an earlier run
  expect_null(er2$bidirectional_flag_note(c("overfit", "", "")))
  expect_null(er2$bidirectional_flag_note(c("underfit", "underfit")))
  expect_null(er2$bidirectional_flag_note(c("", "")))
  expect_null(er2$bidirectional_flag_note(NULL))
})

test_that("pvalue_iteration_caveat with count_stated does not repeat the count", {
  low <- er2$pvalue_iteration_caveat(200L, count_stated = TRUE)
  expect_match(low, "below the recommended 400")
  expect_match(low, "1000 to 2000")
  expect_false(grepl("based on", low))
  mid <- er2$pvalue_iteration_caveat(400L, count_stated = TRUE)
  expect_match(mid, "can still change with the seed")
  expect_false(grepl("based on|recommended 400", mid))
  expect_identical(er2$pvalue_iteration_caveat(1000L, count_stated = TRUE), "")
})

test_that("er2_caption uses markdown hard breaks and keeps intended breaks", {
  # A bare "\n" renders as a space under ggtext::element_markdown(), so the
  # caption ran off the canvas as one line (fixed in module 4.0.0).
  cap <- er2$er2_caption(paste0(
    "First sentence about the data, long enough to need wrapping at the ",
    "default width of ninety characters.\nSecond line."))
  lines <- strsplit(cap, "  \n", fixed = TRUE)[[1]]
  expect_gt(length(lines), 2L)
  expect_false(grepl("[^ ] ?\n", gsub("  \n", "", cap, fixed = TRUE)))
  expect_identical(lines[length(lines)], "Second line.")
  expect_match(lines[1], "^\\*?Note\\.\\*? ")
  expect_true(all(nchar(sub("^\\*Note\\.\\*", "Note.", lines)) <= 90L))
})

test_that("er2_flag_caption replaces the package's flag sentence", {
  # The package caption names an R function and says flags use p-values,
  # which is wrong in the module when p-values are off.
  p <- ggplot2::ggplot() + ggplot2::labs(caption = paste0(
    "*Note.* Results from 99 simulated datasets. Intervals: 66% and 95% ",
    "HDCI of the  \nsimulated values per item, not corrected. RMitemInfit() ",
    "flags by adjusted  \np-values by default."))
  on  <- ggplot2::get_labs(er2$er2_flag_caption(p, TRUE, "items"))$caption
  off <- ggplot2::get_labs(er2$er2_flag_caption(p, FALSE, "pairs"))$caption
  for (cap in c(on, off)) {
    expect_false(grepl("RMitemInfit()", cap, fixed = TRUE))
    expect_false(grepl("by default", cap, fixed = TRUE))
    expect_match(cap, "^\\*?Note\\.\\*? Results from 99")
  }
  flat <- function(x) gsub("  \n", " ", x, fixed = TRUE)
  expect_match(flat(on), "Items are flagged in the table on the adjusted p-value.",
               fixed = TRUE)
  expect_match(flat(off), "Pairs are flagged in the table when the observed value is outside the expected range.",
               fixed = TRUE)
})
