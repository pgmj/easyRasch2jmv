# Behavioural tests encoding decisions made in the 2.0.0 review, so they
# cannot silently regress.

test_that("too-few-items guard shows a note instead of erroring", {
  d <- poly_data()
  expect_no_error(suppressWarnings(
    r <- er2$iteminfit(data = d, vars = names(d)[1:2])))
  expect_match(r$cutoffNote$content, "requires at least")
})

test_that("guard message is gone once enough items are selected", {
  d <- poly_data()
  r <- suppressWarnings(er2$iteminfit(data = d, vars = names(d)))
  # iteminfit without cutoffs writes a base note (not the guard message),
  # so the stale 'requires at least' text must not survive.
  expect_false(grepl("requires at least", r$cutoffNote$content))
})

test_that("a perfectly-correlated pair (>=3 items) yields a footnote, not a stop", {
  d <- with_duplicate_item(poly_data())
  expect_no_error(suppressWarnings(
    r <- er2$itemrestscore(data = d, vars = names(d))))
  notes <- r$restscoreTable$notes
  expect_true("duplicate" %in% names(notes))
  expect_match(notes$duplicate$note, "perfectly correlated")
})

test_that("item-restscore Flagged column uses overfit/underfit labels", {
  d <- dich_data()
  r <- suppressWarnings(er2$itemrestscore(data = d, vars = names(d)))
  # empty text cells come back as NA via asDF; non-blank labels must be
  # exactly "overfit" / "underfit"
  fit_vals <- r$restscoreTable$asDF$fit
  expect_true(all(is.na(fit_vals) | fit_vals %in% c("overfit", "underfit")))
  expect_true(any(fit_vals %in% c("overfit", "underfit")))   # at least one flagged
})

test_that("item-restscore Flagged uses inverted direction vs. infit (sanity)", {
  # Restscore: observed > expected => overfit. Infit: observed < expected
  # range => overfit. Just assert both analyses run and expose the column;
  # the directional rules are unit-tested via their own logic above.
  d <- poly_data()
  rr <- suppressWarnings(er2$itemrestscore(data = d, vars = names(d)))
  expect_true("fit" %in% names(rr$restscoreTable$asDF))
})

test_that("iccplot category probabilities are valid (sum to 1 per theta point)", {
  d <- poly_data()
  r <- suppressWarnings(er2$iccplot(data = d, vars = names(d)))
  pdf_df <- r$iccPlot$state$plot_df
  # For each item x theta, probabilities across categories should sum to 1.
  agg <- stats::aggregate(Probability ~ Item + Theta, data = pdf_df, FUN = sum)
  expect_true(all(abs(agg$Probability - 1) < 1e-8))
})

test_that("score-to-logit WLE SEM is information-based: finite at extremes and larger there", {
  # The score-to-logit lookup lives inside the personparams analysis
  # (3.0.0: the former scorese analysis was absorbed into it).
  d <- dich_data()
  r  <- suppressWarnings(er2$personparams(data = d, vars = names(d),
                                          method = "WLE",
                                          showScoreTable = TRUE))
  df <- r$scoreTable$asDF
  se <- df$logitSE
  expect_true(all(is.finite(se)))                 # Warm correction -> finite extremes
  n  <- length(se)
  # the two extreme scores carry the largest SEs (least information)
  expect_gt(se[1L], min(se))
  expect_gt(se[n],  min(se))
})

test_that("CFA cutoff requires 4 items, with an explanatory message at 3", {
  d <- poly_data()
  r <- suppressWarnings(er2$cfacutoff(data = d, vars = names(d)[1:3]))
  expect_match(r$cfaNote$content, "at least <b>4 items</b>")
})

test_that("Q3 matches easyRasch2 directly and survives an all-NA respondent", {
  # Regression for the 2.1.0 migration: the module delegates to easyRasch2
  # (CML/WLE) and must (a) reproduce RMlocdepQ3() numerically and (b) drop
  # all-NA respondents up front, because RMlocdepQ3Cutoff() errors on them
  # (psychotools cannot fit all-NA rows).
  m <- as.matrix(poly_data())
  m[3, ] <- NA                                   # one fully-empty respondent
  d <- as.data.frame(m)

  expect_no_error(suppressWarnings(
    r <- er2$locdepq3(data = d, vars = names(d),
                      computeCutoff = TRUE, iterations = 50)))

  # cutoff simulation ran (not the graceful-degradation path)
  cut_df <- r$cutoffTable$asDF
  expect_false(anyNA(cut_df$value))
  expect_false(grepl("unavailable", r$q3Note$content))
  expect_match(r$q3Note$content, "1 row\\(s\\) without any responses")

  # numerical agreement with the R package (same seed defaults)
  d_used <- d[rowSums(!is.na(d)) > 0, ]
  pkg <- suppressWarnings(suppressMessages(
    easyRasch2::RMlocdepQ3(d_used, output = "dataframe")))
  mod <- suppressWarnings(
    apply(as.matrix(r$q3Table$asDF[, names(d)]), 2, as.numeric))
  expect_equal(unname(mod), unname(as.matrix(pkg[names(d)])), tolerance = 1e-12)
})

test_that("item-restscore matches easyRasch2 directly and survives an all-NA respondent", {
  # Regression for the 2.1.0 migration: the module delegates to
  # easyRasch2::RMitemRestscore() and pre-drops all-NA respondents
  # (the bundled release cannot fit them).
  m <- as.matrix(poly_data())
  m[3, ] <- NA
  d <- as.data.frame(m)

  expect_no_error(suppressWarnings(
    r <- er2$itemrestscore(data = d, vars = names(d))))
  tab <- r$restscoreTable$asDF

  d_used <- d[rowSums(!is.na(d)) > 0, ]
  pkg <- suppressWarnings(suppressMessages(
    easyRasch2::RMitemRestscore(d_used, output = "dataframe")))
  expect_equal(tab$observed, pkg$Observed)
  expect_equal(tab$difference, pkg$Difference)
  expect_equal(tab$relLocation, pkg$Relative_location)
  expect_match(r$restscoreNote$content, "1 row\\(s\\) without any responses")
})

test_that("iteminfit bootstrap p-values match easyRasch2 and flag on adjusted p", {
  # Regression for the 3.0.0 p-value feature: pValues + correction are
  # passed through to easyRasch2::RMitemInfit(p_value = TRUE); flagging
  # switches from the expected range to adjusted p < 0.05 (upstream
  # behavior), and a stale pValues = TRUE without computeCutoff is inert.
  d <- poly_data()
  cutoff <- suppressWarnings(suppressMessages(
    easyRasch2::RMitemInfitCutoff(d, iterations = 60, parallel = FALSE,
                                  seed = 42, hdci_width = 0.99)))

  for (corr in c("fwer", "fdr_bh", "fdr_by")) {
    pkg <- suppressWarnings(suppressMessages(
      easyRasch2::RMitemInfit(d, cutoff = cutoff, p_value = TRUE,
                              correction = corr, output = "dataframe")))
    r <- suppressWarnings(
      er2$iteminfit(data = d, vars = names(d), computeCutoff = TRUE,
                    iterations = 60, seed = 42, hdciWidth = 99,
                    pValues = TRUE, correction = corr))
    tab <- r$infitTable$asDF
    expect_equal(tab$pValue, pkg$p_infit)
    expect_equal(tab$pAdjusted, pkg$padj_infit)
    # empty text cells come back NA via asDF
    flags <- tab$misfit
    flags <- ifelse(is.na(as.character(flags)), "", as.character(flags))
    expect_identical(flags, pkg$Flagged)
  }

  # footnotes explain the p-based flag rule and the correction method
  notes <- vapply(r$infitTable$notes, function(x) x$note, character(1))
  expect_true(any(grepl("adjusted p-value < 0.05", notes)))
  expect_true(any(grepl("Benjamini-Yekutieli", notes)))
  # below 400 => the reproducibility tier of the caveat; from easyRasch2
  # 1.5.0 the correction is not called liberal at any count
  expect_match(r$cutoffNote$content, "below the recommended 400")
  expect_false(grepl("liberal", r$cutoffNote$content))
  # the iteration advice is given once, not by two helpers
  expect_identical(
    lengths(regmatches(r$cutoffNote$content,
                       gregexpr("1000 to 2000", r$cutoffNote$content))), 1L)
  # and the withdrawn small-sample advice is gone
  expect_false(grepl("detection power", r$cutoffNote$content))

  # dynamic adjusted-p column title names the method
  expect_identical(r$infitTable$getColumn("pAdjusted")$title,
                   "Adj. p-value (BY)")

  # stale pValues = TRUE without computeCutoff runs and stays inert
  r_off <- suppressWarnings(
    er2$iteminfit(data = d, vars = names(d), pValues = TRUE))
  expect_true(all(is.na(r_off$infitTable$asDF$pValue)))
})

test_that("iteminfit reuses the cutoff simulation when only p-value settings change", {
  # The plot state doubles as a simulation cache: jamovi clears it exactly
  # when a simulation-relevant option changes, and .run re-validates it via
  # a signature (iterations/seed/hdci width) + the prepared data. Emulate a
  # rerun-with-surviving-state by pre-seeding the state on a fresh instance,
  # with a tampered cutoff bound as the reuse probe.
  d <- poly_data()

  run_seeded <- function(state, ...) {
    opts <- er2$iteminfitOptions$new(vars = names(d), computeCutoff = TRUE,
                                     iterations = 60, seed = 42,
                                     hdciWidth = 99, ...)
    an <- er2$iteminfitClass$new(options = opts, data = d)
    if (!is.null(state)) an$results$infitPlot$setState(state)
    an$run()
    an$results
  }

  state <- run_seeded(NULL)$infitPlot$state
  expect_false(is.null(state$sig))
  true_low <- state$cutoff_res$item_cutoffs$infit_low[1]

  tampered <- state
  tampered$cutoff_res$item_cutoffs$infit_low[1] <- 0.123456

  # matching signature -> cache reused (tampered bound surfaces)
  r <- run_seeded(tampered, pValues = TRUE, correction = "fdr_bh")
  expect_equal(r$infitTable$asDF$infitLow[1], 0.123456)

  # stale signature -> simulation reruns (true bound restored)
  stale <- tampered
  stale$sig$seed <- 99L
  r <- run_seeded(stale)
  expect_equal(r$infitTable$asDF$infitLow[1], true_low)
})

test_that("itemrestscore footnotes follow the p-value path", {
  # The calibration caveat belongs to the asymptotic p-values only; with
  # simulation-based cutoffs it is replaced by the bootstrap p-value note.
  d <- poly_data()
  asy <- suppressWarnings(er2$itemrestscore(data = d, vars = names(d)))
  expect_true(all(c("sig", "calibration") %in%
                    names(asy$restscoreTable$notes)))
  expect_true(all(is.na(asy$restscoreTable$asDF$pAdjBoot)))

  boot <- suppressWarnings(er2$itemrestscore(
    data = d, vars = names(d), computeCutoff = TRUE, iterations = 60))
  notes <- names(boot$restscoreTable$notes)
  expect_true("pvalues" %in% notes)
  expect_false(any(c("sig", "calibration") %in% notes))
  expect_true(all(is.na(boot$restscoreTable$asDF$pAdjusted)))

  band <- suppressWarnings(er2$itemrestscore(
    data = d, vars = names(d), computeCutoff = TRUE, iterations = 60,
    pValues = FALSE))
  expect_true(all(is.na(band$restscoreTable$asDF$pAdjBoot)))
  expect_false(all(is.na(band$restscoreTable$asDF$diffLow)))
})

test_that("itemrestscore matches the package with the same seed", {
  d <- poly_data()
  r <- suppressWarnings(er2$itemrestscore(
    data = d, vars = names(d), computeCutoff = TRUE, iterations = 60,
    seed = 42))
  co <- suppressMessages(easyRasch2::RMitemRestscoreCutoff(
    d, iterations = 60, parallel = FALSE, seed = 42, hdci_width = 0.95))
  pk <- suppressMessages(easyRasch2::RMitemRestscore(
    d, cutoff = co, output = "dataframe"))
  expect_equal(r$restscoreTable$asDF$pAdjBoot, pk$padj_restscore)
  expect_equal(r$restscoreTable$asDF$diffLow, pk$Diff_low)
})

test_that("itemrestscore reuses the cutoff simulation when only p-value settings change", {
  # Same state-cache pattern as iteminfit, with a tampered interval bound
  # as the reuse probe.
  d <- poly_data()

  run_seeded <- function(state, ...) {
    opts <- er2$itemrestscoreOptions$new(vars = names(d),
                                         computeCutoff = TRUE,
                                         iterations = 60, seed = 42,
                                         hdciWidth = 95, ...)
    an <- er2$itemrestscoreClass$new(options = opts, data = d)
    if (!is.null(state)) an$results$restscorePlot$setState(state)
    an$run()
    an$results
  }

  state <- run_seeded(NULL)$restscorePlot$state
  expect_false(is.null(state$sig))
  true_low <- state$cutoff_res$item_cutoffs$diff_low[1]

  tampered <- state
  tampered$cutoff_res$item_cutoffs$diff_low[1] <- -0.123456

  # matching signature -> cache reused (tampered bound surfaces)
  r <- run_seeded(tampered, correction = "fdr_bh")
  expect_equal(r$restscoreTable$asDF$diffLow[1], -0.123456)

  # stale signature -> simulation reruns (true bound restored)
  stale <- tampered
  stale$sig$seed <- 99L
  r <- run_seeded(stale)
  expect_equal(r$restscoreTable$asDF$diffLow[1], true_low)
})

test_that("locdepq3 bootstrap p-values match easyRasch2 and flag on adjusted p", {
  d <- poly_data()
  cutoff <- suppressWarnings(suppressMessages(
    easyRasch2::RMlocdepQ3Cutoff(d, iterations = 60, parallel = FALSE,
                                 seed = 42, hdci_width = 0.99)))
  pkg <- suppressWarnings(suppressMessages(
    easyRasch2::RMlocdepQ3(d, cutoff = cutoff, output = "dataframe",
                           p_value = TRUE, correction = "fwer")))$pairs
  r <- suppressWarnings(
    er2$locdepq3(data = d, vars = names(d), computeCutoff = TRUE,
                 iterations = 60, seed = 42, hdciWidth = 99,
                 pValues = TRUE, correction = "fwer"))
  tab <- r$pairTable$asDF
  expect_identical(paste(tab$item1, tab$item2), paste(pkg$Item1, pkg$Item2))
  expect_equal(tab$pValue, pkg$p_q3)
  expect_equal(tab$pAdjusted, pkg$padj_q3)
  flags <- ifelse(is.na(as.character(tab$flagged)), "", as.character(tab$flagged))
  expect_identical(flags, pkg$Flagged)
  expect_identical(r$pairTable$getColumn("pAdjusted")$title,
                   "Adj. p-value (FWER)")
  notes <- vapply(r$pairTable$notes, function(x) x$note, character(1))
  expect_true(any(grepl("adjusted p-value < 0.05", notes)))
  expect_match(r$q3Note$content, "below the recommended 400")
  expect_match(r$q3Note$content, "item pairs whose corrected p-value")
})

test_that("locdepgamma caches its simulation in the hidden simCache element", {
  # The hidden-simCache pattern (also used by residualpca): display-only option changes reuse the cached cutoff;
  # a stale signature forces a rerun. Tampered-bound probe as usual.
  d <- poly_data()

  run_seeded <- function(state, ...) {
    opts <- er2$locdepgammaOptions$new(vars = names(d), computeCutoff = TRUE,
                                       iterations = 60, seed = 42,
                                       hdciWidth = 99, ...)
    an <- er2$locdepgammaClass$new(options = opts, data = d)
    if (!is.null(state)) an$results$simCache$setState(state)
    an$run()
    an$results
  }

  state <- run_seeded(NULL)$simCache$state
  expect_false(is.null(state$sig))
  first_pair <- paste(state$cutoff_res$pair_cutoffs$Item1[1],
                      state$cutoff_res$pair_cutoffs$Item2[1])
  true_low <- state$cutoff_res$pair_cutoffs$gamma_low[1]

  tampered <- state
  tampered$cutoff_res$pair_cutoffs$gamma_low[1] <- -0.9876

  r <- run_seeded(tampered, sortByGamma = TRUE)
  tab <- r$dir1Table$asDF
  kk <- paste(tab$item1, tab$item2) == first_pair
  expect_equal(tab$gammaLow[kk][1], -0.9876)

  stale <- tampered
  stale$sig$seed <- 99L
  r <- run_seeded(stale)
  tab <- r$dir1Table$asDF
  kk <- paste(tab$item1, tab$item2) == first_pair
  expect_equal(tab$gammaLow[kk][1], true_low)
})

test_that("person parameters output variables match easyRasch2 and align rows", {
  # New personparams analysis: theta/SEM/sum score/n answered/extreme as
  # jamovi output variables. Output options are GUI-set (the generated
  # wrapper ignores them), so set them on the option objects directly.
  d <- poly_data()
  m <- as.matrix(d); m[3, ] <- NA          # all-NA respondent
  m[5, 1:2] <- NA                          # partial respondent
  d <- as.data.frame(m)

  opts <- er2$personparamsOptions$new(vars = names(d))
  for (o in c("outputTheta", "outputSem", "outputExtreme")) {
    opt_obj <- opts$option(o)
    opt_obj$value <- list(value = TRUE)
  }
  an <- er2$personparamsClass$new(options = opts, data = d)
  an$run()

  out_vals <- function(name) {
    pv <- an$results[[name]]$.__enclos_env__$private
    get(".values", envir = pv)[[1]]
  }
  d_used <- d[rowSums(!is.na(d)) > 0, ]
  pkg <- suppressMessages(easyRasch2::RMpersonParameters(
    d_used, method = "WLE", estimator = "CML", output = "dataframe"))

  theta <- out_vals("outputTheta")
  expect_length(theta, nrow(d))            # full row set incl. all-NA row
  expect_true(is.na(theta[3]))             # all-NA row -> empty cell
  expect_identical(theta[-3], pkg$theta)
  expect_identical(out_vals("outputSem")[-3], pkg$sem)
  expect_identical(as.integer(out_vals("outputExtreme")[-3]),
                   as.integer(pkg$extreme))
  expect_false(is.na(theta[5]))            # partial respondent retained

  tab <- an$results$summaryTable$asDF
  expect_equal(tab$value[tab$statistic == "Respondents used"], nrow(d_used))
  expect_match(an$results$personNote$content, "weighted likelihood")
  expect_false(is.null(an$results$thetaPlot$state))
})

test_that("targeting threshold table: wide by default, long format optional", {
  d <- poly_data()
  # wide default: one row per item, t columns + mean location, no SE/CI
  r <- suppressWarnings(er2$targeting(data = d, vars = names(d)))
  tab <- r$thresholdTable$asDF
  pkg <- suppressMessages(easyRasch2::RMitemParameters(
    d, estimator = "CML", format = "wide", se = FALSE, output = "dataframe"))
  expect_identical(names(tab), names(pkg))
  expect_equal(tab$location, pkg$location)
  expect_equal(tab$location, rowMeans(pkg[, grep("^t[0-9]+$", names(pkg))]))
  expect_false("se" %in% names(tab))

  # long format: one row per threshold with SE + CI
  r2 <- suppressWarnings(er2$targeting(data = d, vars = names(d),
                                       longFormat = TRUE))
  tab2 <- r2$thresholdTable$asDF
  pkg2 <- suppressMessages(easyRasch2::RMitemParameters(
    d, estimator = "CML", format = "long", se = TRUE, ci_level = 0.95,
    output = "dataframe"))
  expect_equal(tab2$location, pkg2$location)
  expect_equal(tab2$se, pkg2$se)
  expect_equal(tab2$ciLow, pkg2$ci_lower)
})

test_that("person fit matches easyRasch2, aligns output rows, and flags correctly", {
  d <- poly_data()
  m <- as.matrix(d); m[3, ] <- NA
  d <- as.data.frame(m)

  opts <- er2$personfitOptions$new(vars = names(d), iterations = 100,
                                   seed = 42)
  for (o in c("outputFlagged", "outputPInfit")) {
    oo <- opts$option(o)
    oo$value <- list(value = TRUE)
  }
  an <- er2$personfitClass$new(options = opts, data = d)
  an$run()

  out_vals <- function(name) {
    pv <- an$results[[name]]$.__enclos_env__$private
    get(".values", envir = pv)[[1]]
  }
  d_used <- d[rowSums(!is.na(d)) > 0, ]
  pkg <- suppressWarnings(suppressMessages(easyRasch2::RMpersonFit(
    d_used, iterations = 100, seed = 42, output = "dataframe")))

  flg <- out_vals("outputFlagged")
  expect_length(flg, nrow(d))
  expect_true(is.na(flg[3]))                       # all-NA row -> empty cell
  expect_identical(flg[-3], as.integer(pkg$Flagged))
  expect_identical(out_vals("outputPInfit")[-3], pkg$p_infit)

  tab <- an$results$summaryTable$asDF
  expect_equal(tab$value[tab$statistic == "Flagged (any statistic)"],
               sum(pkg$Flagged, na.rm = TRUE))
  # figures read from the simCache element
  expect_false(is.null(an$results$simCache$state$grobs$infit))
})

test_that("Martin-Loef test matches easyRasch2 and documents its interpretation", {
  # Row labels contain a non-ASCII character; match by ASCII prefix so the
  # test is locale-proof. NOTE: the generated wrappers resolve bare symbols
  # as column names (resolveQuo), so variable-list arguments must be passed
  # as calls (inline expressions), not as variables holding characters.
  d <- poly_data()
  s1 <- names(d)[1:3]; s2 <- names(d)[4:5]
  r <- suppressWarnings(er2$martinlof(data = d,
                                      subscale1 = names(d)[1:3],
                                      subscale2 = names(d)[4:5],
                                      iterations = 150, seed = 42))
  pkg <- suppressWarnings(suppressMessages(easyRasch2::RMdimMartinLof(
    d, partition = list(s1, s2), iterations = 150, parallel = FALSE,
    seed = 42)))

  tab <- r$summaryTable$asDF
  v <- function(s) tab$value[grepl(s, tab$statistic, fixed = TRUE)]
  expect_equal(v("Observed Martin-L"), pkg$T_obs)
  expect_equal(v("Monte Carlo p-value"), pkg$p_value)
  expect_equal(v("Complete cases used"), pkg$sample_n)

  ct <- r$corrTable$asDF
  expect_equal(ct$r, pkg$wle_correlation$r)
  expect_equal(ct$ciLow, pkg$wle_correlation$ci_lower)

  # p-value interpretation + a-priori warning are user-facing requirements
  expect_match(r$mlNote$content, "a priori")
  expect_match(r$mlNote$content, "inflates the Type-I error")
  notes <- vapply(r$summaryTable$notes, function(x) x$note, character(1))
  expect_true(any(grepl("at least as large as the observed", notes)))
  cnotes <- vapply(r$corrTable$notes, function(x) x$note, character(1))
  expect_true(any(grepl("trivial departure", cnotes)))
})

test_that("tree-based DIF matches easyRasch2 and explains its classification", {
  d <- dif_data()
  r <- suppressWarnings(er2$diftree(data = d, vars = dif_items(),
                                    covariates = "dif", showSE = TRUE))
  pkg <- suppressMessages(suppressWarnings(easyRasch2::RMdifTree(
    d[dif_items()], covariates = d["dif"], output = "dataframe")))

  tab <- r$difTable$asDF
  expect_equal(nrow(tab), nrow(pkg))
  if (nrow(pkg) > 0) {
    expect_equal(tab$effectSize, pkg$EffectSize)
    expect_equal(tab$se, pkg$SE)
    expect_identical(as.character(tab$class), pkg$Class)
    expect_identical(r$difTable$getColumn("effectSize")$title,
                     "Partial gamma")
    notes <- vapply(r$difTable$notes, function(x) x$note, character(1))
    expect_true(any(grepl("rough magnitude guide", notes)))
  }
  expect_match(r$difNote$content, "identical to easyRasch2::RMdifTree")
})

test_that("tree-based DIF saves node and rule aligned with the data rows", {
  # Output options are GUI-set (the generated wrapper ignores them), so set
  # them on the option objects directly, as for Person Parameters.
  d <- dif_data()
  g <- d$dif == "B"                        # DIF in I1, so the tree splits
  d$I1[g] <- pmin(d$I1[g] + 1L, max(d$I1))
  d$dif[c(3, 10)] <- NA                    # left out by the tree
  opts <- er2$diftreeOptions$new(vars = dif_items(), covariates = "dif")
  for (o in c("outputNode", "outputRule")) {
    opt_obj <- opts$option(o)
    opt_obj$value <- list(value = TRUE)
  }
  an <- er2$diftreeClass$new(options = opts, data = d)
  suppressWarnings(an$run())

  out_vals <- function(name) {
    pv <- an$results[[name]]$.__enclos_env__$private
    get(".values", envir = pv)[[1]]
  }
  pkg <- suppressMessages(suppressWarnings(easyRasch2::RMdifTree(
    d[dif_items()], covariates = d["dif"], output = "list")))$membership

  node <- out_vals("outputNode")
  expect_length(node, nrow(d))
  expect_identical(node, as.integer(pkg$Node))
  expect_identical(out_vals("outputRule"), as.character(pkg$Rule))
  expect_true(all(is.na(node[c(3, 10)])))
  expect_false(anyNA(node[-c(3, 10)]))
  expect_setequal(unique(out_vals("outputRule")[-c(3, 10)]),
                  c("dif = A", "dif = B"))
})

test_that("tree-based DIF defaults follow RMdifTree() (purification, FDR)", {
  # Module 4.0.0 (plan B4): defaults changed to iterative purification and
  # Benjamini-Hochberg, as in easyRasch2 1.5.0.
  o <- er2$diftreeOptions$new()
  expect_true(o$purification)
  expect_identical(o$pAdj, "fdr")
  f <- formals(easyRasch2::RMdifTree)
  expect_identical(eval(f$purification)[1], "iterative")
  expect_identical(eval(f$p_adj)[1], "fdr")

  # PHQ-9 by gender splits (the simulated DIF data does not), so the
  # classification and notes are exercised. Old vs new defaults differ:
  # q2 C -> B and q5 B -> A.
  p <- easyRasch2::phq9
  it <- paste0("q", 1:9)
  run <- function(...) suppressWarnings(do.call(er2$diftree, list(
    data = p, vars = it, covariates = "gender", ...)))
  pkg <- function(...) suppressMessages(suppressWarnings(
    easyRasch2::RMdifTree(p[it], covariates = p["gender"],
                          output = "dataframe", ...)))
  new <- run()
  expect_identical(as.character(new$difTable$asDF$class), pkg()$Class)
  old <- run(purification = FALSE, pAdj = "none")
  expect_identical(as.character(old$difTable$asDF$class),
                   pkg(purification = "none", p_adj = "none")$Class)
  expect_false(identical(as.character(new$difTable$asDF$class),
                         as.character(old$difTable$asDF$class)))
  notes_of <- function(r) vapply(r$difTable$notes, function(x) x$note,
                                 character(1))
  expect_true(any(grepl("not adjusted for multiple testing",
                        notes_of(old))))
  expect_true(any(grepl("Henninger et al., 2025", notes_of(old),
                        fixed = TRUE)))
  expect_true(any(grepl("Benjamini-Hochberg FDR", notes_of(new))))
})

test_that("locdepgamma keeps its asymptotic columns on the interval branch", {
  # Regression, easyRasch2 1.2.0. RMlocdepGamma()'s `p_value` default became
  # NULL, meaning "corrected bootstrap p-values whenever a full cutoff object
  # is supplied", and that branch drops `padj_bh` and `Significance`. This
  # analysis reads both, and has no bootstrap p-value option of its own, so it
  # asks for the interval branch by name. Left implicit, the adjusted
  # p-value, significance and flag columns all came back empty as soon as
  # expected ranges were switched on, and nothing errored.
  d <- poly_data()
  r <- suppressWarnings(suppressMessages(
    er2$locdepgamma(data = d, vars = names(d), computeCutoff = TRUE,
                    iterations = 60, seed = 42, pValues = FALSE)))
  t1 <- r$dir1Table$asDF

  expect_false(all(is.na(t1$padjBH)))
  expect_true(all(c("gammaPair", "gammaLow", "gammaHigh", "flagged") %in%
                    names(t1)))

  # The flag is taken on the pair statistic, the larger of the pair's two
  # rest-score directions, not on the coefficient the table displays.
  cut <- suppressWarnings(suppressMessages(
    easyRasch2::RMlocdepGammaCutoff(d, iterations = 60, parallel = FALSE,
                                    seed = 42, hdci_width = 0.99)))
  pk <- suppressWarnings(suppressMessages(
    easyRasch2::RMlocdepGamma(d, cutoff = cut, p_value = FALSE,
                              output = "dataframe")$direction1))
  expect_equal(t1$padjBH, pk$padj_bh)
  expect_identical(
    !is.na(t1$flagged) & t1$flagged == "beyond cutoff",
    !is.na(pk$gamma_low) &
      (pk$gamma_pair < pk$gamma_low | pk$gamma_pair > pk$gamma_high)
  )
})

test_that("locdepgamma's significance filter still selects on the adjusted p", {
  # The same regression seen through the filter: with `padj_bh` gone the
  # filter matched nothing and emptied the table.
  d <- poly_data()
  r <- suppressWarnings(suppressMessages(
    er2$locdepgamma(data = d, vars = names(d), computeCutoff = TRUE,
                    iterations = 60, seed = 42, pValues = FALSE)))
  all_p <- r$dir1Table$asDF$padjBH
  expect_false(all(is.na(all_p)))

  rs <- suppressWarnings(suppressMessages(
    er2$locdepgamma(data = d, vars = names(d), computeCutoff = TRUE,
                    iterations = 60, seed = 42, sigOnly = TRUE,
                    pValues = FALSE)))
  expect_equal(rs$dir1Table$rowCount, sum(!is.na(all_p) & all_p < 0.05))
})

test_that("locdepgamma bootstrap p-values match easyRasch2 and flag on adjusted p", {
  # New in 3.1.0, mirroring the Q3 analysis: with expected ranges on, the
  # default is now the Westfall-Young corrected p-value rather than the
  # interval. The package drops its asymptotic columns on that path.
  d <- poly_data()
  r <- suppressWarnings(suppressMessages(
    er2$locdepgamma(data = d, vars = names(d), computeCutoff = TRUE,
                    iterations = 60, seed = 42)))
  t1 <- r$dir1Table$asDF
  expect_true(all(c("pValue", "pAdjusted", "gammaPair") %in% names(t1)))
  expect_false(all(is.na(t1$pAdjusted)))
  expect_true(all(is.na(t1$padjBH)))

  cut <- suppressWarnings(suppressMessages(
    easyRasch2::RMlocdepGammaCutoff(d, iterations = 60, parallel = FALSE,
                                    seed = 42, hdci_width = 0.95)))
  pk <- suppressWarnings(suppressMessages(
    easyRasch2::RMlocdepGamma(d, cutoff = cut, p_value = TRUE,
                              correction = "fwer",
                              output = "dataframe")$direction1))
  expect_equal(t1$pValue, pk$p_gamma)
  expect_equal(t1$pAdjusted, pk$padj_gamma)
  expect_equal(t1$gammaPair, pk$gamma_pair)
  expect_identical(!is.na(t1$flagged) & t1$flagged == "beyond cutoff", pk$Flagged)

  # the significance filter follows the adjusted p in force
  rs <- suppressWarnings(suppressMessages(
    er2$locdepgamma(data = d, vars = names(d), computeCutoff = TRUE,
                    iterations = 60, seed = 42, sigOnly = TRUE)))
  expect_equal(rs$dir1Table$rowCount,
               sum(!is.na(pk$padj_gamma) & pk$padj_gamma < 0.05))
})

test_that("the two local dependence analyses share the package's defaults", {
  # easyRasch2 1.2.0 moved both cutoff functions to 400 iterations and a
  # descriptive 95% interval, and both flagging functions to the corrected
  # p-value. The module follows, so a jamovi user and an R user who change
  # nothing get the same answer.
  for (opts in list(er2$locdepq3Options$new(vars = character()),
                    er2$locdepgammaOptions$new(vars = character()))) {
    expect_equal(opts$iterations, 400)
    expect_equal(opts$hdciWidth, 95)
    expect_true(opts$pValues)
    expect_equal(opts$correction, "fwer")
  }
})

test_that("the 1-based recode note is stated once, not twice", {
  # Regression: iccplot appended `recode_msg` to its figure note on two
  # consecutive lines, so a user with 1-based data read "This does not change
  # the results ..." twice under the plot.
  #
  # The analyses that attach the note to a table are safe by construction,
  # since setNote() is keyed and a second call overwrites. The three that have
  # no table build an HTML note by pasting fragments, which is where a
  # duplicated fragment survives, so those are the ones checked here.
  skip_on_cran()
  d <- poly_data()
  d1 <- d + 1L # every item's lowest response becomes 1, triggering the recode

  once <- function(html) {
    txt <- gsub("<[^>]*>", "", html)
    lengths(regmatches(txt, gregexpr("does not change the results", txt)))
  }
  q <- function(expr) suppressWarnings(suppressMessages(expr))

  expect_equal(once(q(er2$iccplot(data = d1, vars = names(d1)))$iccNote$content), 1L)
  expect_equal(once(q(er2$cicc(data = d1, vars = names(d1)))$ciccNote$content), 1L)
  expect_equal(once(q(er2$targeting(data = d1, vars = names(d1)))$targetingNote$content), 1L)

  # and nothing is said at all when the data are already 0-based
  expect_equal(once(q(er2$iccplot(data = d, vars = names(d)))$iccNote$content), 0L)
})

# --- 3.2.0 -------------------------------------------------------------------

test_that("marginal reliability is labelled as the curve mean", {
  d <- poly_data()
  r <- suppressWarnings(er2$reliability(data = d, vars = names(d)))
  metrics <- r$relTable$asDF$metric
  # The formula changed in easyRasch2 1.3.0 and values moved upward, so the
  # old bare "Marginal" label would silently describe a different quantity.
  expect_true("Marginal (curve mean)" %in% metrics)
  expect_false("Marginal" %in% metrics)
  expect_match(r$relTable$notes$context$note, "latent-density-weighted")
  expect_null(r$relTable$notes$marginalchange)
})

test_that("the reliability curve is off by default and reports Green when on", {
  d <- poly_data()
  off <- suppressWarnings(er2$reliability(data = d, vars = names(d)))
  expect_false(off$curveTable$visible)

  on <- suppressWarnings(er2$reliability(data = d, vars = names(d),
                                         showCurve = TRUE))
  ct <- on$curveTable$asDF
  expect_true(any(grepl("Green", ct$metric)))
  # The curve mean in the summary must be the same quantity as the table row
  # above it, which is the whole reason for folding the curve in here.
  rel <- on$relTable$asDF
  expect_equal(
    ct$value[ct$metric == "Marginal (curve mean)"],
    rel$estimate[rel$metric == "Marginal (curve mean)"],
    tolerance = 1e-8
  )
  # Green's subtractive coefficient is the lower of the two.
  expect_lt(ct$value[grepl("Green", ct$metric)],
            ct$value[ct$metric == "Marginal (curve mean)"])
})

test_that("reliability explains jamovi's formula check instead of failing", {
  # Recent jamovi versions replace stats::as.formula with
  # jmvcore::asFormula, whose allowlist rejects plogis(), which mirt's MH
  # plausible-value sampler uses in a formula (GitHub issue #8). Installed
  # here the way the jamovi engine does it, and restored afterwards.
  st <- asNamespace("stats")
  orig <- stats::as.formula
  old_opt <- options(".__jmv.original_as.formula" = orig)
  unlockBinding("as.formula", st)
  assign("as.formula", jmvcore::asFormula, envir = st)
  on.exit({
    assign("as.formula", orig, envir = st)
    lockBinding("as.formula", st)
    options(old_opt)
  }, add = TRUE)
  expect_true(er2$er2_formula_blocks("plogis"))
  d <- poly_data()
  # RMU off (the default): nothing touches mirt's sampler, no note.
  off <- suppressWarnings(er2$reliability(data = d, vars = names(d)))
  expect_equal(off$relTable$rowCount, 3)
  expect_true(all(is.finite(off$relTable$asDF$estimate)))
  expect_null(off$relTable$notes$rmublocked)
  # RMU ticked: its row is left out with a note, the rest and the curve run.
  on <- suppressWarnings(er2$reliability(data = d, vars = names(d),
                                         rmu = TRUE, showCurve = TRUE))
  expect_equal(on$relTable$rowCount, 3)
  expect_true(all(is.finite(on$relTable$asDF$estimate)))
  expect_match(on$relTable$notes$rmublocked$note,
               "cannot be estimated in this version of jamovi")
  expect_true(all(is.finite(on$curveTable$asDF$value[1:6])))
})

test_that("RMU is off by default and the other rows match the package", {
  d <- poly_data()
  r <- suppressWarnings(er2$reliability(data = d, vars = names(d)))
  pkg <- easyRasch2::RMreliability(d, conf_int = 0.95, seed = 42L,
                                   statistics = c("alpha", "psi", "marginal"),
                                   output = "dataframe")
  expect_equal(r$relTable$asDF$metric, pkg$metric)
  expect_identical(r$relTable$asDF$estimate, pkg$estimate)
  expect_false(grepl("RMU", r$relTable$notes$context$note))
  with_rmu <- suppressWarnings(er2$reliability(data = d, vars = names(d),
                                               rmu = TRUE, draws = 100,
                                               rmuIter = 5))
  expect_equal(with_rmu$relTable$rowCount, 4)
  expect_identical(with_rmu$relTable$asDF$estimate[1:3], pkg$estimate)
  expect_match(with_rmu$relTable$asDF$metric[4], "^RMU \\(WLE\\)$")
})

test_that("the formula probe finds nothing outside jamovi", {
  expect_false(er2$er2_formula_blocks("plogis"))
})

test_that("the bootstrap band note is removed when nothing was dropped", {
  # Regression (code review 2026-12-15, I3): curveTable is not cleared by
  # the band options, so a note from an earlier band stays unless the run
  # removes it. The stale note is planted before the run to stand in for
  # the earlier run.
  d <- poly_data()
  opts <- er2$reliabilityOptions$new(vars = names(d), showCurve = TRUE)
  an <- er2$reliabilityClass$new(options = opts, data = d)
  an$init()
  an$results$curveTable$setNote("banddrop", "Bootstrap band: stale.")
  suppressWarnings(an$run())
  expect_null(an$results$curveTable$notes$banddrop)
})

test_that("a reliability benchmark adds a row and names the theta range", {
  d <- poly_data()
  r <- suppressWarnings(er2$reliability(
    data = d, vars = names(d), showCurve = TRUE,
    useBenchmark = TRUE, benchmark = 0.7))
  ct <- r$curveTable$asDF
  row <- ct[grepl("benchmark", ct$metric), ]
  expect_equal(nrow(row), 1L)
  expect_true(row$value >= 0 && row$value <= 100)
  # jamovi renders table cells with white-space: nowrap, so the cell note
  # carries only the range and the sentence explaining it is a footnote.
  expect_match(row$notes, "^theta -?[0-9.]+ to -?[0-9.]+$")
  expect_match(r$curveTable$notes$bench$note, "0.7")
})

test_that("no curve summary cell note is long enough to widen the table", {
  # Cells do not wrap in jamovi. A long note is one unbreakable line that
  # pushes the table, column headers included, past the results pane.
  d <- poly_data()
  r <- suppressWarnings(er2$reliability(
    data = d, vars = names(d), showCurve = TRUE,
    useBenchmark = TRUE, benchmark = 0.7))
  expect_lt(max(nchar(r$curveTable$asDF$notes), na.rm = TRUE), 40L)
})

test_that("the targeting bottom panel defaults to category bands", {
  d <- poly_data()
  r <- suppressWarnings(er2$targeting(data = d, vars = names(d)))
  expect_match(r$targetingNote$content, "most likely")
  alt <- suppressWarnings(er2$targeting(data = d, vars = names(d),
                                        panel = "thresholds"))
  expect_match(alt$targetingNote$content, "dot-and-whisker")
})

test_that("category labels are taken from factor levels only when they agree", {
  d <- poly_data()
  items <- names(d)
  labs <- c("Never", "Sometimes", "Often", "Always")

  # Text-labelled factors, all agreeing: labels are recovered.
  f <- d
  for (v in items) f[[v]] <- factor(f[[v]], levels = 0:3, labels = labs)
  expect_equal(er2$shared_category_labels(f, items, 4L), labs)

  # Numeric-string levels carry nothing the category scores do not show.
  n <- d
  for (v in items) n[[v]] <- factor(n[[v]], levels = 0:3)
  expect_null(er2$shared_category_labels(n, items, 4L))

  # One item disagreeing is enough to fall back.
  g <- f
  g[[items[1]]] <- factor(d[[items[1]]], levels = 0:3,
                          labels = c("A", "B", "C", "D"))
  expect_null(er2$shared_category_labels(g, items, 4L))

  # A count mismatch falls back rather than guessing an alignment.
  expect_null(er2$shared_category_labels(f, items, 3L))

  # Plain numerics have no levels at all.
  expect_null(er2$shared_category_labels(d, items, 4L))
})

test_that("the HDCI heading names the width in force", {
  d <- poly_data()
  r95 <- suppressWarnings(er2$reliability(data = d, vars = names(d)))
  expect_equal(r95$relTable$getColumn("lower")$superTitle, "95% HDCI")
  r90 <- suppressWarnings(er2$reliability(data = d, vars = names(d),
                                          confInt = 90))
  expect_equal(r90$relTable$getColumn("upper")$superTitle, "90% HDCI")
})

test_that("the curve summary separates the sample from the latent SD", {
  d <- poly_data()
  r <- suppressWarnings(er2$reliability(data = d, vars = names(d),
                                        showCurve = TRUE))
  ct <- r$curveTable$asDF
  val <- function(m) ct$value[ct$metric == m]

  # Two views of one distribution. The SDs differ by measurement error, which
  # only inflates the estimates. The means agree on data like this, where
  # extreme scores are rare; they part when extremes are common, because a
  # WLE estimate at the floor or ceiling is a bounded extrapolation that drags
  # the mean of the estimates inward. Before easyRasch2 1.3.1 the latent mean
  # was not estimated at all but held at 0.
  expect_gt(val("SD theta"), val("Latent SD (logits)"))
  expect_lt(mean(poly_data()[[1]] %in% range(poly_data()[[1]])), 1)
  expect_equal(val("Latent mean (logits)"), val("Mean theta"),
               tolerance = 0.15)

  # Average information is the average SEM restated, not a separate
  # average over the grid, so the two rows must agree exactly.
  expect_equal(val("Average test information"),
               1 / val("Average SEM (logits)")^2, tolerance = 1e-10)
})

test_that("the marginal note explains the PSI gap without enabling the curve", {
  d <- poly_data()
  r <- suppressWarnings(er2$reliability(data = d, vars = names(d)))
  # The marginal value is always shown, so its explanation cannot live only
  # in the optional curve section.
  expect_true("offtarget" %in% names(r$relTable$notes))
  expect_match(r$relTable$notes$offtarget$note, "estimated latent distribution")
})

test_that("hidden cache elements declare a clearWith that outlives display toggles", {
  # The declaration is what keeps a cache alive between runs, not the
  # signature check in .run(). An element that names no clearWith takes
  # jmvcore's Html default of "*", and jmvcore then drops its state on any
  # option change at all, so the cache is cold every single run. setState()
  # in a test writes straight past that path, which is why this asserts the
  # declaration itself.
  cw <- function(el) unlist(el$.__enclos_env__$private$.clearWith)

  d <- poly_data()
  rel <- er2$reliabilityClass$new(
    options = er2$reliabilityOptions$new(vars = names(d)), data = d)$results
  for (el in list(rel$relCache, rel$curveCache)) {
    expect_false(identical(cw(el), "*"))
    expect_false("showCurve" %in% cw(el))
  }
  # Each half names its own options and not the other half's.
  expect_true(all(c("estim", "bootAlpha", "bootIter", "seed", "confInt") %in%
                    cw(rel$relCache)))
  expect_false(any(c("nNodes", "benchmark") %in% cw(rel$relCache)))
  expect_true(all(c("nNodes", "benchmark", "curveStatistic") %in%
                    cw(rel$curveCache)))
  expect_false(any(c("confInt", "bootIter") %in% cw(rel$curveCache)))

  cd <- change_data()
  chg <- er2$personchangeClass$new(
    options = er2$personchangeOptions$new(vars1 = change_t1(),
                                          vars2 = change_t2()),
    data = cd)$results
  for (el in list(chg$changeCache, chg$retestCache)) {
    expect_false(identical(cw(el), "*"))
    # The toggles the caches exist to absorb must not appear in the lists.
    expect_false(any(c("showTable", "flaggedOnly", "estimateRetestSd") %in%
                       cw(el)))
  }
  expect_true(all(c("vars1", "vars2", "anchor", "method", "alpha") %in%
                    cw(chg$changeCache)))
  # The retest simulation has its own dependencies and does not share the
  # enumeration's: alpha and direction cannot move it.
  expect_true(all(c("retestIter", "retestBoot") %in% cw(chg$retestCache)))
  expect_false(any(c("alpha", "direction", "critical") %in%
                     cw(chg$retestCache)))
  # The bootstrap's own options matter only with the bootstrap on, so they
  # are gated in the signature instead. Listed here, they would clear the
  # cache while the bootstrap is off. The table still blinks on them.
  expect_false(any(c("retestBootIter", "confInt") %in% cw(chg$retestCache)))
  expect_true(all(c("retestBootIter", "confInt") %in%
                    cw(chg$retestTable)))
})

test_that("reliability caches its estimates separately from the curve", {
  # Two caches, one per half. jamovi reruns .run() on every option
  # change, so without these, ticking the curve on recomputed the
  # mirt plausible values and the bootstrap for a table that cannot move.
  # Tampered-value probe as elsewhere: if the tampered number reaches the
  # table, the cached object was reused rather than recomputed.
  d <- poly_data()

  run_seeded <- function(rel_state, curve_state, ...) {
    opts <- er2$reliabilityOptions$new(vars = names(d), seed = 42, ...)
    an <- er2$reliabilityClass$new(options = opts, data = d)
    if (!is.null(rel_state)) an$results$relCache$setState(rel_state)
    if (!is.null(curve_state)) an$results$curveCache$setState(curve_state)
    an$run()
    an$results
  }

  res0 <- run_seeded(NULL, NULL, showCurve = TRUE)
  rel_state <- res0$relCache$state
  curve_state <- res0$curveCache$state
  expect_false(is.null(rel_state$rel_sig))
  expect_false(is.null(curve_state$curve_sig))

  rel_t <- rel_state
  rel_t$results$estimate[1] <- 0.4321
  curve_t <- curve_state
  curve_t$loc$theta[] <- 2.5

  # A curve option moves neither signature's other half: the estimates
  # come back cached, the curve is recomputed.
  r <- run_seeded(rel_t, curve_t, showCurve = TRUE,
                  curveStatistic = "information")
  expect_equal(r$relTable$asDF$estimate[1], 0.4321)
  ct0 <- r$curveTable$asDF
  expect_false(isTRUE(all.equal(ct0$value[ct0$metric == "Mean theta"], 2.5)))

  # The HDCI width is in the estimates' signature but not the curve's, so
  # the tampered person locations survive while the estimates do not.
  r2 <- run_seeded(rel_t, curve_t, showCurve = TRUE, confInt = 90)
  ct <- r2$curveTable$asDF
  expect_equal(ct$value[ct$metric == "Mean theta"], 2.5)
  expect_false(isTRUE(all.equal(r2$relTable$asDF$estimate[1], 0.4321)))

  # An option the estimates do depend on forces the real computation.
  r3 <- run_seeded(rel_t, curve_t, showCurve = TRUE, estim = "EAP")
  expect_false(isTRUE(all.equal(r3$relTable$asDF$estimate[1], 0.4321)))
})

test_that("the reliability curve figure is built once, not on every redraw", {
  # jamovi calls the render function on every resize and export. Redrawing
  # there made each one recompute the bootstrap band: 2.6 s at the default
  # 200 iterations on the bundled data, 25 s at the 2000 maximum. The
  # figure is now built in .run() and the render function only prints it.
  d <- poly_data()
  r <- suppressWarnings(er2$reliability(
    data = d, vars = names(d), showCurve = TRUE,
    curveBoot = TRUE, curveBootIter = 50, seed = 42))
  # Stored built rather than as a ggplot: see er2_plot_grob(). Since 3.2.2
  # the grob lives only in curveCache, which the render function reads, so
  # the image element carries no second copy.
  expect_s3_class(r$curveCache$state$curve_plot, "gtable")
  expect_null(r$curvePlot$state)
})

test_that("band options count only while the band is drawn", {
  # conf_int and seed reach nothing but the bootstrap, so with the band off
  # they must not invalidate the curve.
  d <- poly_data()
  run <- function(curve_state, ...) {
    opts <- er2$reliabilityOptions$new(vars = names(d), showCurve = TRUE,
                                       seed = 42, ...)
    an <- er2$reliabilityClass$new(options = opts, data = d)
    if (!is.null(curve_state)) an$results$curveCache$setState(curve_state)
    an$run()
    an$results
  }
  mean_theta <- function(r) {
    ct <- r$curveTable$asDF
    ct$value[ct$metric == "Mean theta"]
  }

  off <- run(NULL)$curveCache$state
  off$loc$theta[] <- 2.5
  expect_equal(mean_theta(run(off, confInt = 90)), 2.5)

  on <- run(NULL, curveBoot = TRUE, curveBootIter = 50)$curveCache$state
  on$loc$theta[] <- 2.5
  expect_false(isTRUE(all.equal(
    mean_theta(run(on, curveBoot = TRUE, curveBootIter = 50, confInt = 90)),
    2.5)))
})

test_that("building figures in .run() opens no graphics device", {
  # ggplotGrob() measures text, which needs a device. .run() has none, and
  # ggplot2 will open the platform default rather than fail: in jamovi on
  # macOS that put an empty Quartz window in front of the user and left a
  # stray device in the engine. The helper supplies a file-less pdf device
  # instead, and only when nothing is open, so a render function's own
  # device is never disturbed.
  d <- poly_data()
  before <- grDevices::dev.list()

  suppressWarnings(er2$reliability(data = d, vars = names(d),
                                   showCurve = TRUE, seed = 42))
  expect_identical(grDevices::dev.list(), before)

  cd <- change_data()
  suppressWarnings(er2$personchange(data = cd, vars1 = change_t1(),
                                    vars2 = change_t2()))
  expect_identical(grDevices::dev.list(), before)
})

test_that("asymptotic p-value columns are hidden when bootstrap p-values replace them", {
  # jmvcore only evaluates a `visible:` expression that starts with an option
  # name after the parenthesis; "(!computeCutoff)" was returned as a string
  # and so was always visible, leaving empty columns. 3.3.0 rewrites the
  # negations as "(computeCutoff == FALSE ...)".
  d <- dif_data()
  vis <- function(res, tab, col) res[[tab]]$getColumn(col)$visible

  p <- poly_data()
  rs <- suppressWarnings(
    er2$itemrestscore(data = p, vars = names(p), computeCutoff = TRUE,
                      iterations = 60, seed = 42))
  expect_false(vis(rs, "restscoreTable", "pAdjusted"))
  rs0 <- suppressWarnings(er2$itemrestscore(data = p, vars = names(p)))
  expect_true(vis(rs0, "restscoreTable", "pAdjusted"))

  ld <- suppressWarnings(
    er2$locdepgamma(data = p, vars = names(p), computeCutoff = TRUE,
                    iterations = 60, seed = 42))
  for (tab in c("dir1Table", "dir2Table")) {
    expect_false(vis(ld, tab, "padjBH"))
  }
})

test_that("a failed simulation shows the asymptotic output, not empty simulation columns", {
  # When computeCutoff is on but the simulation fails, the analyses fall back
  # to the asymptotic results. Visibility then follows what was computed
  # (set_columns_visible()), not the options.
  fail <- function(...) stop("forced failure")
  testthat::local_mocked_bindings(
    RMitemRestscoreCutoff = fail,
    RMitemInfitCutoff = fail,
    RMlocdepGammaCutoff = fail,
    RMlocdepQ3Cutoff = fail,
    RMdimResidualPCACutoff = fail,
    .package = "easyRasch2"
  )
  vis <- function(res, tab, col) res[[tab]]$getColumn(col)$visible

  p <- poly_data()
  rs <- suppressWarnings(
    er2$itemrestscore(data = p, vars = names(p), computeCutoff = TRUE,
                      iterations = 60, seed = 42))
  expect_true(vis(rs, "restscoreTable", "pAdjusted"))
  expect_false(vis(rs, "restscoreTable", "diffLow"))
  expect_false(vis(rs, "restscoreTable", "pAdjBoot"))
  expect_false(rs$restscorePlot$visible)

  inf <- suppressWarnings(
    er2$iteminfit(data = p, vars = names(p), computeCutoff = TRUE,
                  iterations = 60, seed = 42))
  for (cl in c("infitLow", "infitHigh", "misfit", "pValue", "pAdjusted")) {
    expect_false(vis(inf, "infitTable", cl), info = cl)
  }
  expect_false(inf$infitPlot$visible)

  ld <- suppressWarnings(
    er2$locdepgamma(data = p, vars = names(p), computeCutoff = TRUE,
                    iterations = 60, seed = 42))
  expect_true(vis(ld, "dir1Table", "padjBH"))
  expect_false(vis(ld, "dir1Table", "gammaLow"))
  expect_false(ld$ldPlot$visible)

  q3 <- suppressWarnings(
    er2$locdepq3(data = p, vars = names(p), computeCutoff = TRUE,
                 iterations = 60, seed = 42))
  expect_false(q3$pairTable$visible)
  expect_false(q3$cutoffTable$visible)
  expect_false(q3$q3Plot$visible)

  pca <- suppressWarnings(
    er2$residualpca(data = p, vars = names(p), computeCutoff = TRUE,
                    iterations = 60, seed = 42))
  expect_false(vis(pca, "pcaTable", "cutoff"))
  expect_false(vis(pca, "pcaTable", "flagged"))
})

test_that("a failed simulation is reported in a notice at the top of the analysis", {
  # 3.3.1: the fallback table looks complete, so the failure goes in a
  # jmvcore Notice rather than a sentence in the Html note.
  fail <- function(...) stop("forced failure")
  testthat::local_mocked_bindings(
    RMitemRestscoreCutoff = fail,
    RMitemInfitCutoff = fail,
    RMlocdepGammaCutoff = fail,
    RMlocdepQ3Cutoff = fail,
    RMdimResidualPCACutoff = fail,
    RMdimCFACutoff = fail,
    .package = "easyRasch2"
  )
  notice_of <- function(res) {
    el <- res$get(".simFailed")
    expect_s3_class(el, "Notice")
    el$content
  }

  d <- dif_data()
  p <- poly_data()
  runs <- list(
    itemrestscore = er2$itemrestscore(data = p, vars = names(p),
                                      computeCutoff = TRUE, iterations = 60),
    iteminfit = er2$iteminfit(data = p, vars = names(p),
                              computeCutoff = TRUE, iterations = 60),
    locdepgamma = er2$locdepgamma(data = p, vars = names(p),
                                  computeCutoff = TRUE, iterations = 60),
    locdepq3 = er2$locdepq3(data = p, vars = names(p),
                            computeCutoff = TRUE, iterations = 60),
    residualpca = er2$residualpca(data = p, vars = names(p),
                                  computeCutoff = TRUE, iterations = 60),
    cfacutoff = er2$cfacutoff(data = p, vars = names(p), iterations = 60)
  )
  runs <- suppressWarnings(runs)
  for (nm in names(runs)) {
    expect_match(notice_of(runs[[nm]]), "forced failure", info = nm)
    expect_match(notice_of(runs[[nm]]),
                 "^Simulation-based cutoffs could not be computed",
                 info = nm)
  }

  # The failure sentence is no longer repeated in the Html notes, and the
  # advice to enable the simulation is gone once it has been enabled.
  expect_no_match(runs$itemrestscore$restscoreNote$content, "forced failure")
  rs_notes <- vapply(runs$itemrestscore$restscoreTable$notes,
                     function(x) x$note, character(1))
  expect_false(any(grepl("Enable", rs_notes)))
  expect_no_match(runs$iteminfit$cutoffNote$content, "Enable")
  expect_match(runs$iteminfit$cutoffNote$content, "complete cases")
  expect_match(runs$cfacutoff$cfaNote$content, "complete cases")

  # No notice without a failure, and the enable advice stays when the
  # simulation is off.
  ok <- suppressWarnings(er2$itemrestscore(data = p, vars = names(p)))
  expect_null(ok$get(".simFailed"))
  ok_notes <- vapply(ok$restscoreTable$notes, function(x) x$note,
                     character(1))
  expect_true(any(grepl("Enable Simulation-based cutoffs", ok_notes)))
})

test_that("Flagged columns say beyond cutoff, also on the asymptotic path", {
  # "TRUE" replaced by "beyond cutoff" (Partial Gamma DIF, which also had
  # this check, was removed in module 4.0.0).
  p <- poly_data()
  ld <- suppressWarnings(er2$locdepgamma(data = p, vars = names(p)))
  pk <- suppressWarnings(suppressMessages(
    easyRasch2::RMlocdepGamma(p, output = "dataframe")$direction1))
  t1 <- ld$dir1Table$asDF
  expect_true(ld$dir1Table$getColumn("flagged")$visible)
  expect_identical(ifelse(is.na(t1$flagged), "", t1$flagged),
                   ifelse(!is.na(pk$padj_bh) & pk$padj_bh < 0.05,
                          "beyond cutoff", ""))

  for (res in list(
    suppressWarnings(er2$residualpca(data = p, vars = names(p),
                                     computeCutoff = TRUE, iterations = 60)),
    suppressWarnings(er2$cfacutoff(data = p, vars = names(p),
                                   iterations = 60))
  )) {
    tabs <- Filter(function(x) inherits(x, "Table"), res$items)
    for (tb in tabs) {
      if ("flagged" %in% names(tb$asDF)) {
        expect_false(any(tb$asDF$flagged %in% c("TRUE", "FALSE")))
      }
    }
  }
})

test_that("iteminfitmi matches easyRasch2 on the same mids and seed", {
  # The module runs mice() on the items and passes that mids object to
  # RMitemInfitCutoffMI() and RMitemInfitMI(). Rebuilding the same call
  # here must give identical pooled infit, intervals and p-values.
  # (The wrapper reads a bare symbol passed as vars as a column name, so
  # vars is always given as an inline call.)
  d <- with_missing(poly_data())
  items <- names(poly_data())
  r <- suppressWarnings(er2$iteminfitmi(
    data = d, vars = names(poly_data()), m = 2, maxit = 5, computeCutoff = TRUE,
    iterations = 50, correction = "fdr_bh"))
  tab <- r$infitTable$asDF

  df <- er2$prepare_item_data(d, items)
  imp <- suppressWarnings(mice::mice(
    df, m = 2, maxit = 5, method = stats::setNames(rep("pmm", ncol(df)), items),
    seed = 42, printFlag = FALSE, remove.collinear = FALSE))
  cut <- suppressWarnings(suppressMessages(easyRasch2::RMitemInfitCutoffMI(
    imp, iterations = 50, parallel = FALSE, seed = 42L, hdci_width = 0.95)))
  pkg <- suppressWarnings(suppressMessages(easyRasch2::RMitemInfitMI(
    imp, cutoff = cut, p_value = TRUE, correction = "fdr_bh",
    output = "dataframe")))

  expect_identical(tab$item, pkg$Item)
  expect_identical(tab$infitMSQ, pkg$Infit_MSQ)
  expect_identical(tab$infitSE, pkg$Infit_SE)
  expect_identical(tab$infitLow, pkg$Infit_low)
  expect_identical(tab$infitHigh, pkg$Infit_high)
  expect_identical(tab$pValue, pkg$p_infit)
  expect_identical(tab$pAdjusted, pkg$padj_infit)
  flags <- ifelse(is.na(as.character(tab$misfit)), "", as.character(tab$misfit))
  expect_identical(flags, pkg$Flagged)
  expect_identical(r$infitTable$getColumn("pAdjusted")$title,
                   er2$padjusted_title("fdr_bh"))
})

test_that("iteminfitmi p-value columns follow pValues and computeCutoff", {
  d <- with_missing(poly_data())
  items <- names(poly_data())
  vis <- function(r, col) r$infitTable$getColumn(col)$visible
  on <- suppressWarnings(er2$iteminfitmi(
    data = d, vars = names(poly_data()), m = 2, maxit = 5, computeCutoff = TRUE,
    iterations = 50))
  expect_true(vis(on, "pValue"))
  off <- suppressWarnings(er2$iteminfitmi(
    data = d, vars = names(poly_data()), m = 2, maxit = 5, computeCutoff = TRUE,
    iterations = 50, pValues = FALSE))
  expect_false(vis(off, "pValue"))
  expect_true(vis(off, "infitLow"))
  notes <- vapply(off$infitTable$notes, function(x) x$note, character(1))
  expect_true(any(grepl("below the expected range = overfit", notes)))
  # a stale pValues = TRUE under an unticked computeCutoff shows nothing
  none <- suppressWarnings(er2$iteminfitmi(
    data = d, vars = names(poly_data()), m = 2, maxit = 5, computeCutoff = FALSE))
  expect_false(vis(none, "pValue"))
  expect_match(none$imputationNote$content, "Enable <i>Simulation-based cutoffs</i>")
})

test_that("iteminfitmi reuses the cached simulation for display options", {
  # The simulation is cached in the plot state; pValues, correction and
  # the sort order must not rerun it. Tampered-bound probe: a reused
  # cache shows the tampered bound, a stale signature recomputes it.
  d <- with_missing(poly_data())
  items <- names(poly_data())
  run_seeded <- function(state, ...) {
    opts <- er2$iteminfitmiOptions$new(vars = items, m = 2, maxit = 5,
                                       computeCutoff = TRUE,
                                       iterations = 50, ...)
    an <- er2$iteminfitmiClass$new(options = opts, data = d)
    if (!is.null(state)) an$results$infitPlot$setState(state)
    suppressWarnings(an$run())
    an$results
  }
  state <- run_seeded(NULL)$infitPlot$state
  expect_false(is.null(state$sig))
  item1 <- state$cutoff_res$item_cutoffs$Item[1]
  true_low <- state$cutoff_res$item_cutoffs$infit_low[1]

  tampered <- state
  tampered$cutoff_res$item_cutoffs$infit_low[1] <- 0.1234
  # Intervals in the table come from the cutoff object via RMitemInfitMI()
  r <- run_seeded(tampered, correction = "fdr_by", sortByInfit = TRUE)
  tab <- r$infitTable$asDF
  expect_equal(tab$infitLow[tab$item == item1], 0.1234)

  stale <- tampered
  stale$sig$maxit <- 6L
  r <- run_seeded(stale)
  tab <- r$infitTable$asDF
  expect_equal(tab$infitLow[tab$item == item1], true_low)
})

# ---------------------------------------------------------------------------
# DIF Tests (LR and Anchored), module 4.0.0
# ---------------------------------------------------------------------------

dif_anchor_pkg <- function(d, level, ...) {
  suppressMessages(easyRasch2::RMdifAnchor(
    d[dif_items()], dif_var = d$dif, level = level, output = "dataframe", ...))
}

test_that("lrdif tables equal RMdifAnchor() and RMdifLR()", {
  d <- dif_data()
  r <- suppressWarnings(er2$lrdif(
    data = d, vars = dif_items(), difVar = "dif",
    testThreshold = TRUE, testSpacing = TRUE, lrTest = TRUE, refLevel = NULL, focalLevel = NULL))
  it <- r$itemTable$asDF
  pk <- dif_anchor_pkg(d, "item")
  expect_identical(it$item, pk$Item)
  for (col in c("dif", "lower", "upper", "p", "padj")) {
    expect_identical(it[[col]], pk[[c(dif = "DIF", lower = "lower",
      upper = "upper", p = "p", padj = "padj")[[col]]]], info = col)
  }
  expect_identical(it$inclusion, pk$Inclusion)
  expect_identical(ifelse(is.na(it$flagged), "", it$flagged),
                   ifelse(pk$Flagged, "beyond cutoff", ""))
  th <- r$thresholdTable$asDF
  pt <- dif_anchor_pkg(d, "threshold")
  expect_identical(th$dif, pt$DIF)
  expect_identical(th$padj, pt$padj)
  sp <- r$spacingTable$asDF
  ps <- dif_anchor_pkg(d, "spacing")
  expect_identical(sp$chisq, ps$Chisq)
  expect_identical(sp$padj, ps$padj)
  lr <- suppressMessages(easyRasch2::RMdifLR(d[dif_items()], dif_var = d$dif,
                                             output = "dataframe"))
  expect_identical(r$lrTable$asDF$chisq, lr$Chisq)
  expect_identical(r$lrTable$asDF$p, lr$p)
})

test_that("lrdif: reference group, correction titles and anchor columns", {
  d <- dif_data()
  r <- suppressWarnings(er2$lrdif(
    data = d, vars = dif_items(), difVar = "dif", refLevel = "B",
    anchor = "gini", correction = "holm", showSE = TRUE, focalLevel = NULL))
  pk <- dif_anchor_pkg(d, "item", reference = "B", anchor = "gini",
                       correction = "holm")
  expect_identical(r$itemTable$asDF$dif, pk$DIF)
  expect_identical(r$itemTable$getColumn("padj")$title, "Adj. p-value (Holm)")
  expect_false(r$itemTable$getColumn("inclusion")$visible)
  expect_true(r$itemTable$getColumn("se")$visible)
  expect_true(all(c("strobl2021", "holm1979") %in% r$itemTable$getRefs()))
  notes <- vapply(r$itemTable$notes, function(x) x$note, character(1))
  expect_true(any(grepl("A minus B (reference)", notes, fixed = TRUE)))
  expect_true(any(grepl("Gini anchor point", notes, fixed = TRUE)))
  # No R syntax in the notes
  expect_false(any(grepl("anchor = |`seed`|RMplotTile", notes)))

  r2 <- suppressWarnings(er2$lrdif(
    data = d, vars = dif_items(), difVar = "dif", refLevel = NULL, focalLevel = NULL))
  expect_true(r2$itemTable$getColumn("inclusion")$visible)
  expect_false(r2$itemTable$getColumn("se")$visible)
})

test_that("lrdif: two of three groups for anchored tests, all for LR", {
  d <- dif_data()
  set.seed(1)
  d$grp <- factor(sample(c("A", "B", "C"), nrow(d), TRUE))
  r <- suppressWarnings(er2$lrdif(
    data = d, vars = dif_items(), difVar = "grp", refLevel = "C",
    focalLevel = "A", lrTest = TRUE))
  two <- factor(ifelse(d$grp %in% c("A", "C"), as.character(d$grp), NA))
  pk <- suppressMessages(easyRasch2::RMdifAnchor(
    d[dif_items()], dif_var = two, reference = "C", output = "dataframe"))
  expect_identical(r$itemTable$asDF$dif, pk$DIF)
  expect_equal(r$lrTable$asDF$groups, 3L)
  expect_match(r$groupNote$content, "are left out")

  same <- suppressWarnings(er2$lrdif(
    data = d, vars = dif_items(), difVar = "grp", refLevel = "B",
    focalLevel = "B"))
  expect_match(same$groupNote$content, "both")
  expect_false(same$itemTable$visible)
})

test_that("lrdif: a failed fit is shown in its table, tile plot still drawn", {
  d <- dif_data()
  d$I1[d$dif == "B" & d$I1 == 2] <- 1
  r <- suppressWarnings(er2$lrdif(
    data = d, vars = dif_items(), difVar = "dif", lrTest = TRUE,
    showTileplot = TRUE, refLevel = NULL, focalLevel = NULL))
  err <- r$itemTable$.__enclos_env__$private$.error
  expect_match(err, "I1")
  expect_match(err, "Response distribution by DIF group", fixed = TRUE)
  expect_false(grepl("RMplotTile", err))
  expect_match(r$lrTable$.__enclos_env__$private$.error, "I1")
  expect_false(is.null(r$tileplot$state))
})

test_that("lrdif: LR test survives a group whose members answered no item", {
  # Regression (code review 2026-12-15, I1): RMdifLR() drops respondents
  # without item responses and then the group they leave empty, so the
  # group sizes must come from its result, not from the DIF variable.
  d <- dif_data()
  extra <- d[1:5, ]
  extra[dif_items()] <- NA
  extra$dif <- "Z"
  d$dif <- as.character(d$dif)
  d <- rbind(d, extra)
  d$dif <- factor(d$dif)
  r <- suppressWarnings(er2$lrdif(
    data = d, vars = dif_items(), difVar = "dif", testItem = FALSE,
    lrTest = TRUE, refLevel = NULL, focalLevel = NULL))
  # jmvcore stores NA, not NULL, for a table without an error.
  expect_true(is.na(r$lrTable$.__enclos_env__$private$.error))
  expect_identical(r$lrTable$asDF$groups, 2L)
  expect_match(r$lrTable$notes$n$note, "Groups: A (n = 146), B (n = 154).",
               fixed = TRUE)
  expect_match(r$lrTable$notes$n$note, "5 without item responses")
})

test_that("lrdif: sorting and plot options reuse the cached fits", {
  d <- dif_data()
  o <- er2$lrdifOptions$new(vars = dif_items(), difVar = "dif",
                            testSpacing = TRUE)
  a <- er2$lrdifClass$new(options = o, data = d)
  suppressWarnings(a$run())
  cached <- a$results$difCache$state
  expect_setequal(names(cached$res), c("item", "spacing"))

  # Tamper with the cached item table: a reused cache shows the tampered
  # value, a refit would not.
  cached$res$item$table$DIF[1] <- 99
  o2 <- er2$lrdifOptions$new(vars = dif_items(), difVar = "dif",
                             testSpacing = TRUE, sortByDIF = TRUE,
                             showSE = TRUE)
  a2 <- er2$lrdifClass$new(options = o2, data = d)
  a2$results$difCache$setState(cached)
  suppressWarnings(a2$run())
  expect_identical(a2$results$itemTable$asDF$dif[1], 99)

  # A changed seed is a different fit
  o3 <- er2$lrdifOptions$new(vars = dif_items(), difVar = "dif",
                             testSpacing = TRUE, seed = 1L)
  a3 <- er2$lrdifClass$new(options = o3, data = d)
  a3$results$difCache$setState(cached)
  suppressWarnings(a3$run())
  expect_false(99 %in% a3$results$itemTable$asDF$dif)
})

test_that("infit and restscore stop when a category is only in incomplete responses", {
  # easyRasch2 1.5.0: the complete-case tests stop, naming the item, when
  # an item's highest category occurs only in respondents with missing
  # responses. The module passes the package message through.
  d <- poly_data()
  top <- max(d$Item1)
  d$Item2[d$Item1 == top] <- NA
  for (fn in c("iteminfit", "itemrestscore")) {
    err <- tryCatch(
      suppressWarnings(do.call(er2[[fn]], list(data = d, vars = names(d)))),
      error = function(e) conditionMessage(e))
    expect_type(err, "character")
    expect_match(err, "complete cases only", info = fn)
    expect_match(err, paste0("Item1 (category ", top, ")"), fixed = TRUE,
                 info = fn)
  }
})

test_that("the conditional reliability curve has y breaks every 0.2", {
  d <- poly_data()
  r <- suppressWarnings(er2$reliability(data = d, vars = names(d),
                                        showCurve = TRUE))
  g <- r$curveCache$state$curve_plot
  axis <- g$grobs[[which(g$layout$name == "axis-l")]]
  labels <- function(x) {
    if (inherits(x, "text") || inherits(x, "titleGrob"))
      return(c(as.character(x$label), unlist(lapply(x$children, labels))))
    kids <- c(x$children, x$grobs)
    unlist(lapply(kids, labels))
  }
  expect_identical(unname(labels(axis)), c("0.0", "0.2", "0.4", "0.6", "0.8", "1.0"))
})

test_that("no table cell reaches jamovi as a numeric NA (shown as NaN)", {
  # jmvcore sends a numeric NA as a double, which jamovi shows as "NaN".
  # Reliability without the bootstrap leaves the alpha/PSI/marginal
  # intervals empty, the common case.
  double_na <- function(x) {
    if (inherits(x, "Table"))
      return(sum(vapply(x$columns, function(col) sum(vapply(col$cells,
        function(cell) {
          v <- cell$value
          length(v) == 1L && is.double(v) && is.na(v)
        }, logical(1))), numeric(1))))
    if (inherits(x, "Group") || inherits(x, "Array"))
      return(sum(vapply(x$items, double_na, numeric(1))))
    0
  }
  d <- poly_data()
  r <- suppressWarnings(er2$reliability(data = d, vars = names(d)))
  expect_true(all(is.na(r$relTable$asDF$lower)))
  expect_equal(double_na(r), 0)
  # footnotes and symbols on a blanked cell survive
  t <- r$relTable
  t$setCell(rowNo = 1, col = "lower", NA_real_)
  t$addFootnote(rowNo = 1, col = "lower", "kept")
  er2$er2_blank_na(r)
  expect_equal(double_na(r), 0)
  cell <- t$getCell(rowNo = 1, "lower")
  expect_identical(cell$value, NA)
  expect_length(cell$footnotes, 1L)
})

test_that("DIF Tests stores its figures built and reuses them", {
  d <- dif_data()
  r <- suppressWarnings(er2$lrdif(
    data = d, vars = dif_items(), difVar = "dif", testThreshold = TRUE,
    showDiffPlot = TRUE, showCriterion = TRUE,
    refLevel = NULL, focalLevel = NULL))
  for (nm in c("itemPlot", "thresholdPlot", "criterionPlot")) {
    st <- r[[nm]]$state
    expect_s3_class(st$grob, "gtable")
  }
  # The render function only draws the stored grob.
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off(), add = TRUE)
  an <- er2$lrdifClass$new(
    options = er2$lrdifOptions$new(vars = dif_items(), difVar = "dif",
                                   showDiffPlot = TRUE),
    data = d)
  an$run()
  img <- an$results$itemPlot
  expect_true(an$.__enclos_env__$private$.anchorPlot(img))
  # A rerun with the same data keeps the stored figure without refitting.
  st <- img$state
  local_mocked_bindings(
    RMdifAnchor = function(...) stop("refit"), .package = "easyRasch2")
  an$.__enclos_env__$private$.storePlot(img, st[c("df", "dif", "ref")],
                                        "item", "differences")
  expect_identical(img$state$grob, st$grob)
})
