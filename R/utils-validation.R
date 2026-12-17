# Internal helpers for input validation

#' Validate response data for Rasch analysis
#'
#' Checks that the supplied object is a data.frame or matrix, that all values
#' are non-negative integers (or `NA`), and that the minimum non-missing value
#' is 0 (i.e., items are scored starting at 0).
#'
#' @param data A data.frame or matrix of item responses.
#'
#' @return Invisibly returns `TRUE` if validation passes; otherwise stops with
#'   an informative error message.
#'
#' @noRd
validate_response_data <- function(data) {
  if (!is.data.frame(data) && !is.matrix(data)) {
    stop("`data` must be a data.frame or matrix.", call. = FALSE)
  }

  vals <- as.vector(as.matrix(data))
  vals_nonmissing <- vals[!is.na(vals)]

  if (length(vals_nonmissing) == 0L) {
    stop("`data` contains no non-missing values.", call. = FALSE)
  }

  if (any(vals_nonmissing < 0)) {
    stop("`data` contains negative values. Item responses must be non-negative integers.",
         call. = FALSE)
  }

  if (!all(vals_nonmissing == floor(vals_nonmissing))) {
    stop("`data` contains non-integer values. Item responses must be integers.",
         call. = FALSE)
  }

  min_val <- min(vals_nonmissing)
  if (min_val != 0) {
    stop(
      paste0(
        "The minimum value in `data` is ", min_val, ", but Rasch analysis ",
        "requires items scored starting at 0. Please recode your data."
      ),
      call. = FALSE
    )
  }

  invisible(TRUE)
}

#' Convert a single item vector to numeric responses
#'
#' Robustly converts ordinal/nominal data — including factors with text value
#' labels (e.g., from SPSS imports) and `haven_labelled` vectors — back to the
#' underlying numeric response codes that Rasch analysis expects.
#'
#' Handling:
#' * **`haven_labelled`** (or any vector with a `labels` attribute): the
#'   underlying numeric values are used. SPSS user-defined missing values
#'   recorded in `na_values` / `na_range` attributes are converted to `NA`.
#' * **Factor with numeric-string levels** (e.g., levels `c("0","1","2","3")`,
#'   or `c("0","1","2","3","8888","999")` when the SPSS file declared
#'   missing-value codes): levels are parsed as numbers and the original
#'   numeric values are recovered. Levels not present in the data don't
#'   affect the result.
#' * **Factor with text-label levels** (e.g., `c("None","Mild","Moderate",
#'   "Severe")`): levels can't be parsed numerically, so 0-indexed factor
#'   positions are returned. This preserves the ordinal structure as long as
#'   levels are in the correct ordinal order — which is the case for ordinal
#'   variables in jamovi.
#' * **Numeric / integer**: returned via `as.numeric()`.
#'
#' Note: jamovi-side, the user should still flag values like 8888 or 999 as
#' missing in the data editor (or upstream in their SPSS file). This helper
#' picks them up automatically for `haven_labelled` inputs but cannot infer
#' which codes are "missing" from a plain factor.
#'
#' @param x A vector (factor, `haven_labelled`, or numeric).
#'
#' @return A numeric vector of the same length as `x`.
#'
#' @noRd
to_numeric_responses <- function(x) {

  # haven_labelled (haven / SPSS) — use underlying numeric values, drop
  # SPSS-flagged missing codes
  if (inherits(x, "haven_labelled") || !is.null(attr(x, "labels"))) {
    vals     <- as.numeric(unclass(x))
    na_vals  <- attr(x, "na_values")
    na_range <- attr(x, "na_range")
    if (!is.null(na_vals)) {
      vals[vals %in% na_vals] <- NA
    }
    if (!is.null(na_range) && length(na_range) == 2L) {
      vals[!is.na(vals) & vals >= na_range[1L] & vals <= na_range[2L]] <- NA
    }
    return(vals)
  }

  if (is.factor(x)) {
    levs     <- levels(x)
    num_levs <- suppressWarnings(as.numeric(levs))
    if (length(levs) > 0L && all(!is.na(num_levs))) {
      # Numeric-string levels — recover the actual numeric values
      return(num_levs[as.integer(x)])
    }
    # Text-label levels — fall back to 0-indexed factor position
    return(as.integer(x) - 1L)
  }

  as.numeric(x)
}

#' Convert a data.frame of items to numeric responses
#'
#' Applies [to_numeric_responses()] column-wise. Returns a data.frame with the
#' same column names and order, but every column coerced to numeric per the
#' rules in [to_numeric_responses()].
#'
#' @param df A data.frame of items.
#'
#' @return A data.frame with all columns numeric.
#'
#' @noRd
to_numeric_responses_df <- function(df) {
  for (col in names(df)) {
    df[[col]] <- to_numeric_responses(df[[col]])
  }
  df
}

#' Standard item-data preparation and validation
#'
#' Consolidates the validation block previously copy-pasted across all
#' analyses: numeric conversion, all-NA column check, sentinel-value
#' check (> 20 looks like an unmarked missing-value code), response
#' validation (non-negative integers starting at 0), per-item variation
#' check, and the identical-items check (correlation == 1). Complete-case
#' handling stays in each analysis because it legitimately varies
#' (retained by CML/MML, dropped for lavaan/prcomp/LRtest, joint with a
#' DIF variable, ...).
#'
#' @param data The jamovi data frame (`self$data`).
#' @param vars Character vector of selected item variable names.
#' @return The converted numeric data.frame of item responses.
#' @noRd
#' Is the data coded with 1, rather than 0, as the lowest category?
#'
#' Deliberately restrictive. `TRUE` only when *every* item's lowest observed
#' response is exactly 1, which is the one arrangement where 1-based coding
#' is the obvious reading. All items can then be shifted by the same -1, so
#' the shift cannot itself create an item whose minimum sits above zero.
#'
#' Everything else is left alone and behaves as before: ragged minima (some
#' items starting at 1, others higher), a minimum above 1, and gaps in the
#' codes all still reach `validate_response_data()` and produce its error,
#' or reach the model and are handled downstream as they are today.
#'
#' A uniform shift is lossless. Verified against the same data coded from 0,
#' the conditional fit statistics agree exactly.
#'
#' @param df data.frame of numeric item responses (already converted).
#' @return `TRUE` or `FALSE`.
#' @noRd
is_one_based <- function(df) {
  mins <- vapply(
    df,
    function(x) suppressWarnings(min(x, na.rm = TRUE)),
    numeric(1L)
  )
  all(is.finite(mins)) && all(mins == 1)
}

prepare_item_data <- function(data, vars) {
  # Robust conversion: handles factors with text labels (SPSS),
  # haven_labelled vectors, and numerics.
  df <- to_numeric_responses_df(data[, vars, drop = FALSE])

  # All-NA columns
  all_na_cols <- vapply(df, function(x) all(is.na(x)), logical(1L))
  if (any(all_na_cols)) {
    bad_vars <- names(df)[all_na_cols]
    stop(paste("The following variables contain no valid numeric data:",
               paste(bad_vars, collapse = ", ")))
  }

  # Sentinel-value sanity check (e.g., 999, 8888 unmarked as missing)
  max_obs <- max(as.matrix(df), na.rm = TRUE)
  if (is.finite(max_obs) && max_obs > 20) {
    bad_cols <- names(df)[
      vapply(df, function(x) {
        mx <- suppressWarnings(max(x, na.rm = TRUE))
        is.finite(mx) && mx > 20
      }, logical(1L))
    ]
    stop(paste0(
      "Item(s) ", paste(bad_cols, collapse = ", "),
      " contain values > 20, which look like missing-value codes ",
      "(e.g., 999, 8888) rather than ordinal responses. ",
      "Mark these codes as missing in the data editor, or recode your data."
    ))
  }

  # 1-based coding: shift every item by -1. See is_one_based() for why the
  # test is as restrictive as it is.
  if (is_one_based(df)) {
    df[] <- lapply(df, function(x) x - 1L)
  }

  validate_response_data(df)

  # Per-item variation
  for (col in names(df)) {
    if (length(unique(stats::na.omit(df[[col]]))) < 2L)
      stop(paste0("Item '", col, "' has no variation in responses. ",
                  "Each item needs at least two different response values."))
  }

  # Identical-items check. Two items are "identical" when they correlate
  # perfectly (r = 1). With exactly two items this is genuinely fatal --
  # there is effectively only one item to analyse -- so we stop. With
  # three or more items the analysis can still run on the remaining items
  # (verified: eRm/iarm/mirt all tolerate a perfectly-correlated pair), so
  # that case is handled as a non-fatal footnote via duplicate_items_note()
  # in each analysis, parallel to sparse_note().
  if (ncol(df) == 2L) {
    pairs <- identical_item_pairs(df)
    if (length(pairs) > 0L) {
      stop(paste("The two selected items are identical:", pairs,
                 "- please select different items."))
    }
  }

  df
}

#' Find perfectly-correlated (r = 1) item pairs
#'
#' @param df data.frame of numeric item responses.
#' @return Character scalar describing the pairs (e.g.
#'   "'A' and 'B'; 'C' and 'D'"), or character(0) if none.
#' @noRd
identical_item_pairs <- function(df) {
  n_vars <- ncol(df)
  if (n_vars < 2L) return(character(0))
  out <- character(0)
  for (i in 1:(n_vars - 1)) {
    for (j in (i + 1):n_vars) {
      cor_val <- suppressWarnings(
        stats::cor(df[[i]], df[[j]], use = "complete.obs")
      )
      # Tolerance, not == 1: cor() of two identical vectors can return
      # 0.9999999999999998, depending on the platform's floating point.
      if (!is.na(cor_val) && cor_val > 1 - 1e-12) {
        out <- c(out, paste0("'", names(df)[i], "' and '", names(df)[j], "'"))
      }
    }
  }
  if (length(out) == 0L) character(0) else paste(out, collapse = "; ")
}

#' Footnote text for perfectly-correlated item pairs, or NULL when none
#'
#' Non-fatal counterpart to the fatal two-item check in
#' [prepare_item_data()]: with three or more items a perfectly-correlated
#' pair is surfaced as a caveat rather than halting the analysis.
#' @param df data.frame of numeric item responses.
#' @noRd
duplicate_items_note <- function(df) {
  pairs <- identical_item_pairs(df)
  if (length(pairs) == 0L) return(NULL)
  paste0(
    "Some items are perfectly correlated (", pairs, "). They may be ",
    "duplicates or a re-entered item; this inflates apparent reliability ",
    "and can distort the results."
  )
}

#' Iteration-count advice for simulation notes
#'
#' Returns the "more iterations recommended" sentence when the user is
#' running at or below the analysis default (someone who lowered the
#' count needs the advice even more); returns "" when they raised it.
#' `default_iterations` must be kept in sync with the a.yaml default.
#' The corrected variant names the recommended minimum of 400 and the range
#' advisable for a final analysis (Johansson, 2026). From easyRasch2 1.5.0
#' the Westfall-Young error rate is nominal at any number of iterations, so
#' 400 is a reproducibility recommendation, not an error-rate floor: below
#' it, flags close to the cutoff change with the seed too often.
#'
#' @param iterations Current option value.
#' @param default_iterations The a.yaml default for this analysis.
#' @param corrected Logical; use the variant for analyses that flag on the
#'   Westfall-Young corrected p-value. True for conditional infit and for
#'   both local dependence analyses.
#' @return Character scalar (possibly "") with a leading space.
#' @noRd
iteration_note <- function(iterations, default_iterations, corrected = FALSE) {
  if (iterations > default_iterations) return("")
  if (corrected) {
    paste0(" More iterations are generally recommended for ",
           "publication-ready results: at least 400, and 1000 to 2000 for ",
           "a final analysis, so that flags close to the cutoff do not ",
           "change with the seed (Johansson, 2026).")
  } else {
    paste0(" More iterations are generally recommended for ",
           "publication-ready results.")
  }
}

#' Prose label for a bootstrap p-value multiplicity correction
#'
#' Used in table footnotes wherever bootstrap p-values are shown; mirrors
#' easyRasch2's internal .correction_label(). `correction` takes the same
#' values as the module's `correction` option (= the package argument).
#'
#' @param correction One of "fwer", "fdr_bh", "fdr_by".
#' @return Character scalar describing the procedure.
#' @noRd
correction_label <- function(correction) {
  switch(correction,
    fwer   = paste0("the Westfall-Young step-down procedure, which controls ",
                    "the familywise error rate"),
    fdr_bh = paste0("the Benjamini-Hochberg procedure, which controls the ",
                    "false discovery rate"),
    fdr_by = paste0("the Benjamini-Yekutieli procedure, which controls the ",
                    "false discovery rate under arbitrary dependence")
  )
}

#' Column title for the adjusted p-value
#'
#' @param correction One of "fwer", "holm" (anchored DIF tests only),
#'   "fdr_bh", "fdr_by".
#' @return Character scalar, e.g. "Adj. p-value (FWER)".
#' @noRd
padjusted_title <- function(correction) {
  switch(correction,
    fwer   = "Adj. p-value (FWER)",
    holm   = "Adj. p-value (Holm)",
    fdr_bh = "Adj. p-value (BH)",
    fdr_by = "Adj. p-value (BY)"
  )
}

#' Caveat for bootstrap p-values from a small simulation
#'
#' Mirrors easyRasch2's `.iteration_note()` (utils-multiplicity.R), whose
#' console notices the module suppresses along with everything else, so the
#' caveat has to be restated here. From easyRasch2 1.5.0 the observed and
#' simulated statistics are studentized together, which keeps the
#' Westfall-Young familywise error rate at the nominal level at any number
#' of iterations. The caveat is therefore about reproducibility: with few
#' iterations a flag whose corrected p-value is close to the alpha level can
#' change with the seed.
#'
#' Two tiers, as in the package: below 400 iterations ("below the
#' recommended 400 ... may change"), and from 400 to 999 ("can still
#' change"). Silent at 1000 and above. Under a false discovery rate
#' correction every adjusted p-value depends on all the raw ones, so the
#' sentence does not limit the change to flags close to alpha.
#'
#' Leading space so it appends cleanly to an existing note.
#'
#' @param actual Number of successful simulation iterations.
#' @param correction The correction option value: "fwer", "fdr_bh" or
#'   "fdr_by".
#' @param unit What is tested, in the plural ("items", "item pairs").
#' @param count_stated Logical. `TRUE` when the sentence before already
#'   gives the number of iterations, so the caveat does not repeat it. The
#'   calling note then also omits `iteration_note()`, whose advice the
#'   caveat covers.
#' @return Character scalar (possibly "") with a leading space.
#' @noRd
pvalue_iteration_caveat <- function(actual, correction = "fwer",
                                    unit = "items", count_stated = FALSE) {
  if (is.null(actual) || !is.finite(actual) || actual >= 1000L) return("")
  low <- actual < 400L
  fdr <- correction %in% c("fdr_bh", "fdr_by")
  change <- if (low) "may change" else "can still change"
  error_rate <- if (fdr) {
    paste0("The false discovery rate is controlled once there are enough ",
           "iterations for the correction to flag anything.")
  } else {
    paste0("The familywise error rate is controlled at ",
           if (low) "any number of iterations." else "this many iterations.")
  }
  seed_flags <- if (fdr) {
    paste0("Under a false discovery rate correction the flag for each of ",
           "the ", unit, " depends on all their p-values, so flags ", change,
           " with the seed even when a p-value is not close to .05")
  } else {
    paste0("Flags for ", unit, " whose corrected p-value is close to .05 ",
           change, " with the seed")
  }
  count <- if (count_stated) {
    if (low) " This is below the recommended 400." else ""
  } else {
    paste0(" The bootstrap p-values are based on ", actual, " simulation ",
           "iterations", if (low) ", below the recommended 400" else "", ".")
  }
  paste0(count, " ", error_rate, " ", seed_flags,
         ". Use 1000 to 2000 for a final analysis (Johansson, 2026).")
}

#' Note for simulated datasets that had to be discarded
#'
#' A parametric-bootstrap iteration is dropped when its simulated dataset
#' cannot be refitted: an item with an unused response category, an item
#' with almost no variation, or a refit that fails to converge. All get more
#' likely with small samples, extreme item locations and rarely used
#' categories.
#'
#' Everything downstream rests on the successful count, so that is what the
#' notes report. This is the single low-iteration caveat, covering two cases
#' that used to need two helpers and a branch at every call site.
#'
#' \itemize{
#'   \item Iterations were lost. The note explains the gap and names the
#'     remedy, which is simply to ask for more.
#'   \item Nothing was lost but few were asked for. The note says the
#'     results rest on a thin tail and may be unstable.
#' }
#'
#' Both fire together when a short run also loses iterations. Returns "" when
#' the run neither lost anything nor ended up thin, and `requested` may be
#' `NULL` where the caller does not track it. Leading space so it appends
#' cleanly to an existing note.
#'
#' @param actual Number of successful iterations.
#' @param requested Number of iterations asked for, or `NULL`.
#' @param recommended Count below which the surviving run counts as thin.
#' @return Character scalar (possibly "") with a leading space.
#' @noRd
iteration_attrition_note <- function(actual, requested = NULL,
                                     recommended = 100L) {
  if (is.null(actual) || !is.finite(actual)) return("")
  lost <- !is.null(requested) && is.finite(requested) && actual < requested
  thin <- actual < recommended
  if (!lost && !thin) return("")
  if (!lost) {
    return(paste0(
      " Note: only ", actual, " iterations succeeded, so the results rest on ",
      "a small number of simulated/resampled datasets and may be unstable -- ",
      "consider more iterations or checking for sparse response categories."
    ))
  }
  paste0(
    " Note: ", requested - actual, " of the ", requested, " simulated ",
    "datasets could not be refitted, usually because an item ended up with ",
    "an unused response category or almost no variation, so the results ",
    "rest on ", actual, " datasets. Increase the number of simulation ",
    "iterations to recover the intended number.",
    if (thin) {
      paste0(" With this few, the expected ranges rest on a thin tail and ",
             "may be unstable.")
    } else {
      ""
    }
  )
}

#' Caveat for flagging against the interval instead of a corrected p-value
#'
#' Flagging every item whose infit falls outside a width-`w` interval tests
#' all `k` items at once, so the familywise error rate is `1 - w^k` (Sidak).
#' At the module default of a 95% interval over nine items that is 37%, far
#' above the 5% most readers assume. The interval is a description of where
#' a fitting item's statistic is expected to fall; the corrected p-value is
#' the decision rule (Johansson, 2026).
#'
#' Adaptive: the rate is computed from the width and item count actually in
#' use. Returns "" when p-values are already in use, and when the width or
#' item count is unusable. Leading space so it appends cleanly to an
#' existing note.
#'
#' The comparisons are items for conditional infit and item pairs for the two
#' local dependence analyses. Pairs grow quadratically in items, so the same
#' width buys a far worse rate there: 37% over the nine items of a nine-item
#' scale, 84% over its 36 pairs.
#'
#' @param width Interval width as a proportion (e.g. `0.95`), or `NULL`.
#' @param n_comparisons Number of items or item pairs flagged.
#' @param unit Plural noun for what is compared, `"items"` or `"item pairs"`.
#' @return Character scalar (possibly "") with a leading space.
#' @noRd
interval_flagging_note <- function(width, n_comparisons, unit = "items") {
  if (is.null(width) || length(width) != 1L || is.na(width) ||
      width <= 0 || width >= 1) {
    return("")
  }
  if (is.null(n_comparisons) || length(n_comparisons) != 1L ||
      is.na(n_comparisons) || n_comparisons < 1L) {
    return("")
  }
  paste0(
    " ", sub("^(.)", "\\U\\1", unit, perl = TRUE), " are flagged against ",
    "the expected range, not against a corrected p-value. Because the range ",
    "is applied to all ", n_comparisons, " ", unit, " at once, its width ",
    "implies a familywise error rate of about ",
    format(round(100 * (1 - width^n_comparisons)), trim = TRUE), "%. Enable ",
    "<i>Bootstrap p-values</i> to flag on the Westfall-Young corrected ",
    "p-value, which targets 5% directly (Johansson, 2026)."
  )
}

#' Footnote for items flagged in both directions, or NULL
#'
#' Item infit and item-restscore judge each item against a model fitted to all
#' items, so misfit in one direction can produce flags in the other. In
#' simulation, two overfitting items among seven led to about 6% of the fitting
#' items being flagged as underfit (easyRasch2 `dev/restscore_power_conditional.qmd`).
#' Shown only when the Flagged column holds both labels, so the table stays
#' uncluttered otherwise. Returns `NULL` rather than "" so that
#' `Table$setNote(key, NULL)` removes a note left over from an earlier run.
#'
#' @param flags Character vector of the Flagged column (`"overfit"`,
#'   `"underfit"` or `""`), or `NULL` when nothing is flagged on.
#' @return Character scalar, or `NULL`.
#' @noRd
bidirectional_flag_note <- function(flags) {
  if (is.null(flags) ||
      !all(c("overfit", "underfit") %in% as.character(flags))) {
    return(NULL)
  }
  paste0(
    "Items are flagged in both directions. Misfit in one direction can ",
    "produce flags in the other, so consider removing the clearest misfit ",
    "and testing again before interpreting the rest."
  )
}

#' Response-category labels shared by every selected item, or NULL
#'
#' The `"categories"` panel of `easyRasch2::RMtargeting()` takes one label per
#' response category, shared across the whole scale. jamovi variables often
#' carry those labels already, as factor levels, which the R package cannot see
#' for its own users. This recovers them when it is safe to do so and returns
#' `NULL` otherwise, so the caller falls back to the category scores.
#'
#' Deliberately narrow. Labels are taken only from factors whose levels cannot
#' be parsed as numbers, which is the one case where [to_numeric_responses()]
#' maps responses to 0-based factor positions and the level order therefore
#' *is* the category order. Numeric-string levels (`"0"`, `"1"`, ...) carry no
#' information the category scores do not already show, and `haven_labelled`
#' vectors are keyed by value rather than position, so a shift applied by
#' [prepare_item_data()] would misalign them. Both return `NULL`.
#'
#' All selected items must agree on the labels, and there must be exactly one
#' per observed category. A scale whose items have different response options,
#' or an unused top category, falls back rather than guessing.
#'
#' @param data The raw analysis data.
#' @param vars Character vector of selected item variable names.
#' @param n_categories Number of response categories in the prepared data,
#'   i.e. the highest observed score plus one.
#' @return Character vector of length `n_categories`, or `NULL`.
#' @noRd
shared_category_labels <- function(data, vars, n_categories) {
  if (!is.finite(n_categories) || n_categories < 2L) return(NULL)

  labs <- NULL
  for (v in vars) {
    x <- data[[v]]
    if (inherits(x, "haven_labelled") || !is.null(attr(x, "labels")))
      return(NULL)
    if (!is.factor(x)) return(NULL)
    levs <- levels(x)
    if (length(levs) == 0L) return(NULL)
    # Numeric-string levels add nothing over the category scores
    if (all(!is.na(suppressWarnings(as.numeric(levs))))) return(NULL)
    if (is.null(labs)) labs <- levs else if (!identical(labs, levs)) return(NULL)
  }

  if (is.null(labs) || length(labs) != n_categories) return(NULL)
  labs
}

#' Show simulation-based output only when the simulation delivered it
#'
#' Result visibility is declared in the `.r.yaml` files from the options,
#' e.g. `visible: (computeCutoff)`. When simulation-based cutoffs are
#' requested but the simulation fails (an error, or fewer than 20
#' successful iterations), the analysis falls back to its asymptotic output.
#' Visibility read from the options would then show the simulation columns
#' and plots empty, and hide asymptotic columns that were filled. These two
#' helpers set visibility from what was computed instead, and are called
#' once the fallback is known. An unknown column name is an error, so a
#' renamed column fails in the tests rather than silently.
#'
#' @param table A jmvcore Table.
#' @param cols Character vector of column names.
#' @param elements List of jmvcore results elements (tables, images).
#' @param visible Logical scalar.
#' @return Invisibly `NULL`, called for its side effect.
#' @noRd
set_columns_visible <- function(table, cols, visible) {
  for (cl in cols) table$getColumn(cl)$setVisible(isTRUE(visible))
  invisible(NULL)
}

#' @rdname set_columns_visible
#' @noRd
set_elements_visible <- function(elements, visible) {
  for (el in elements) el$setVisible(isTRUE(visible))
  invisible(NULL)
}

#' Tell the user that a requested simulation did not run
#'
#' When simulation-based cutoffs are requested but the simulation fails,
#' the analysis falls back to output that looks complete (see
#' set_columns_visible()). A notice at the top of the analysis states that
#' the request was not met, so the fallback table is not mistaken for the
#' simulation-based one. It is inserted afresh on every run, since the
#' results tree is rebuilt from the `.r.yaml` and a later successful run
#' simply has no notice. Follows jmv's `conttables` weights notice.
#'
#' @param analysis The analysis object (`self`).
#' @param msg The failure reason (an error message or the iteration-floor
#'   explanation).
#' @param shown What the analysis shows instead, completing "so the table
#'   shows ...".
#' @return Invisibly `NULL`, called for its side effect.
#' @noRd
sim_failure_notice <- function(analysis, msg, shown) {
  notice <- jmvcore::Notice$new(
    analysis$options,
    name    = ".simFailed",
    type    = jmvcore::NoticeType$STRONG_WARNING,
    content = paste0(
      "Simulation-based cutoffs could not be computed, so the table shows ",
      shown, ". ", msg
    )
  )
  analysis$results$insert(1, notice)
  invisible(NULL)
}

#' Run a package call quietly, keeping selected messages
#'
#' jamovi does not show console output, so every easyRasch2 call is wrapped in
#' `suppressWarnings(suppressMessages(...))`. Some package messages carry
#' information a jamovi user needs, such as how many bootstrap resamples were
#' dropped and why. This helper silences warnings and messages like the usual
#' wrapper, but collects the messages that match `pattern` so the caller can
#' restate them as a footnote.
#'
#' rlang bullets come back as one message with lines prefixed by "i" or its
#' symbol; the lines are joined into one sentence-like string.
#'
#' @param expr Expression to evaluate.
#' @param pattern Regular expression a message must match to be kept.
#' @return A list with `value` (the result of `expr`) and `messages`
#'   (character vector, possibly empty).
#' @noRd
quiet_keep_messages <- function(expr, pattern) {
  kept <- character(0)
  value <- withCallingHandlers(
    suppressWarnings(expr),
    message = function(m) {
      msg <- conditionMessage(m)
      if (grepl(pattern, msg)) {
        lines <- trimws(strsplit(msg, "\n", fixed = TRUE)[[1]])
        lines <- sub("^(ℹ|i|\\*|!|x|v)\\s+", "", lines)
        kept <<- c(kept, paste(lines[nzchar(lines)], collapse = " "))
      }
      invokeRestart("muffleMessage")
    }
  )
  list(value = value, messages = kept)
}

#' Whether jamovi's formula check blocks a function
#'
#' Recent jamovi versions replace `stats::as.formula()` in the analysis
#' session with `jmvcore::asFormula()`, which stops on any function in a
#' formula that is not on jmvcore's allowlist. The check also reaches
#' formulas that R packages build internally. mirt's MH plausible-value
#' sampler, which `easyRasch2::RMreliability()` uses for RMU, fits
#' `lm(plogis(PAs) ~ CTVs)`, and `plogis` is not on the list (jmvcore 2.7.35
#' to 28.3 at least), so Reliability fails with "Security violation: Unsafe
#' function 'plogis'". Reported to the jamovi developers 2026-12-16.
#'
#' This tests the behaviour rather than a version number, so it switches
#' itself off when jamovi allows the function or limits the check to user
#' formulas. It takes well under a millisecond.
#'
#' @param fun Name of the function to test, a character string.
#' @return TRUE when a formula using `fun` is rejected, FALSE otherwise.
#' @noRd
er2_formula_blocks <- function(fun) {
  probe <- paste0("y ~ ", fun, "(x)")
  tryCatch({
    stats::as.formula(probe)
    FALSE
  }, error = function(e) grepl("Security violation", conditionMessage(e),
                               fixed = TRUE))
}

#' Blank empty numeric cells so jamovi does not show them as NaN
#'
#' jmvcore's `Cell$asProtoBuf()` tests for a number before it tests for a
#' missing value, so a numeric `NA` (or `NaN`) is sent to jamovi as a double
#' and shown as "NaN". Only a logical, integer or character `NA` is sent as
#' a missing cell. Present in jmvcore 2.7.7 and 28.3. This walks the
#' results tree and replaces every numeric `NA` cell with a logical `NA`.
#' The value field is set directly, because `Cell$setValue()` would also
#' clear the cell's footnotes and symbols.
#'
#' Called from `on.exit()` at the top of every `.run()`, so it also covers
#' early returns and placeholder rows from `.init()` that were never filled.
#'
#' @param x A results element (`Group`, `Array`, `Table`; others are skipped).
#' @return `NULL`, invisibly. Called for its side effect.
#' @noRd
er2_blank_na <- function(x) {
  if (inherits(x, "Table")) {
    for (col in x$columns) {
      for (cell in col$cells) {
        v <- cell$value
        if (length(v) == 1L && is.double(v) && is.na(v)) cell$value <- NA
      }
    }
  } else if (inherits(x, "Group") || inherits(x, "Array")) {
    for (item in x$items) er2_blank_na(item)
  }
  invisible(NULL)
}
