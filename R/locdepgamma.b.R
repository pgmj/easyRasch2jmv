#' @export
locdepgammaClass <- R6::R6Class(
  "locdepgammaClass",
  inherit = locdepgammaBase,
  private = list(
    # Westfall-Young attrition message from the last package call, or NULL.
    .wyNote = NULL,

    # ---------------------------------------------------------------------
    # .init -- pre-create the table rows so both tables render their full
    # structure immediately instead of flickering from a blank placeholder
    # once .run() finishes. This is only possible when no result-dependent
    # filter is active: without filters the row count is fully determined
    # by options (choose(k, 2) pairs per direction, capped by nPairs when
    # > 0). When the significance filter or the |gamma| threshold is on,
    # the row count depends on the computed results and rows must be added
    # in .run() instead (defensible Level 3 case -- cannot be moved here).
    # ---------------------------------------------------------------------
    .init = function() {
      vars <- self$options$vars
      if (is.null(vars) || length(vars) < 3)
        return()
      if (isTRUE(self$options$sigOnly) || self$options$gammaThreshold > 0)
        return()

      k           <- length(vars)
      total_pairs <- k * (k - 1L) / 2L
      n_pairs     <- self$options$nPairs
      n_rows      <- if (n_pairs > 0L) min(n_pairs, total_pairs) else total_pairs

      blank <- list(item1 = "", item2 = "", gamma = NA_real_,
                    se = NA_real_, lower = NA_real_, upper = NA_real_,
                    padjBH = NA_real_, flagged = "")
      for (tbl in list(self$results$dir1Table, self$results$dir2Table)) {
        for (i in seq_len(n_rows)) {
          tbl$addRow(rowKey = i, values = blank)
        }
      }
    },

    # ---------------------------------------------------------------------
    # .run
    # ---------------------------------------------------------------------
    .run = function() {
      # Empty numeric cells would show as NaN in jamovi (er2_blank_na()).
      on.exit(er2_blank_na(self$results), add = TRUE)


      # 1. Return early / reject if requirements not met.
      # Partial gamma LD conditions each item pair on the rest score (total
      # minus one of the items in the pair). With only 2 items the rest
      # score degenerates to the other item in the pair and iarm returns
      # all-NaN results, so at least 3 items are required.
      vars <- self$options$vars
      if (is.null(vars) || length(vars) == 0)
        return()
      if (length(vars) < 3) {
        self$results$ldNote$setContent(paste0(
          "<p>This analysis requires at least <b>3 items</b>. Partial gamma ",
          "conditions each item pair on the rest score (total score minus ",
          "one of the items in the pair); with only 2 items the rest score ",
          "reduces to the other item in the pair and the statistic is ",
          "undefined. Select at least 3 items.</p>"
        ))
        return()
      }

      # 2. Extract and validate data
      data <- self$data
      # Shared validation: conversion, all-NA / sentinel checks,
      # response validation, per-item variation, identical-items check
      df <- prepare_item_data(data, vars)

      sparse_msg <- sparse_note(df)
      if (!is.null(sparse_msg)) {
        self$results$dir1Table$setNote("sparse", sparse_msg)
        self$results$dir2Table$setNote("sparse", sparse_msg)
      }

      recode_msg <- recode_note(data, vars)
      if (!is.null(recode_msg)) {
        self$results$dir1Table$setNote("recode", recode_msg)
        self$results$dir2Table$setNote("recode", recode_msg)
      }

      dup_msg <- duplicate_items_note(df)
      if (!is.null(dup_msg)) {
        self$results$dir1Table$setNote("duplicate", dup_msg)
        self$results$dir2Table$setNote("duplicate", dup_msg)
      }

      n_complete <- sum(complete.cases(df))
      if (n_complete == 0)
        stop("No complete cases found in the data.")

      # rgl workaround (iarm depends on vcdExtra -> rgl)
      old_rgl <- getOption("rgl.useNULL")
      options(rgl.useNULL = TRUE)
      on.exit(options(rgl.useNULL = old_rgl), add = TRUE)

      tryCatch({
        # 3. Optional simulation-based expected ranges (computed first --
        # they feed RMlocdepGamma()). If the simulation cannot deliver
        # reliable ranges, degrade gracefully: the tables are shown
        # without the expected range and a notice (sim_failure_notice())
        # says why.
        compute_cutoff <- isTRUE(self$options$computeCutoff)
        # Cached in the hidden simCache element (see run_cutoff_simulation()),
        # so filters, sorting, plotPairs and showSE do not rerun the
        # simulation. The plot state cannot serve as the cache here: its
        # clearWith also includes plotPairs, which must keep forcing a
        # re-render.
        sim_sig <- list(
          iterations = self$options$iterations,
          seed       = as.integer(self$options$seed),
          hdci_width = self$options$hdciWidth / 100
        )
        sim <- run_cutoff_simulation(
          compute   = compute_cutoff,
          cached    = self$results$simCache$state,
          sig       = sim_sig,
          keys      = list(df = df),
          simulate  = function() easyRasch2::RMlocdepGammaCutoff(
            df,
            iterations = self$options$iterations,
            parallel   = FALSE,
            seed       = as.integer(self$options$seed),
            hdci_width = self$options$hdciWidth / 100
          ),
          requested = self$options$iterations,
          hint      = sim_rule_hint("positive")
        )
        cutoff_res   <- sim$cutoff_res
        sim_fail_msg <- sim$fail_msg

        # 4. Partial gamma LD via easyRasch2 (numerically identical to
        # RMlocdepGamma(); a wrapper around iarm::partgam_LD()). Missing
        # values are allowed -- iarm handles NA itself.
        #
        # `p_value` is passed explicitly rather than left to the package
        # default, which is NULL from easyRasch2 1.2.0 and resolves on the
        # presence of a cutoff object. The pValues option can hold a stale
        # TRUE while greyed out (jamovi disables but does not reset nested
        # options), hence the explicit computeCutoff gate, as in the Q3 and
        # conditional infit analyses. The two branches return different
        # columns: with p-values the asymptotic `padj_bh` is dropped in
        # favour of `p_gamma` and `padj_gamma`.
        use_pvalues <- compute_cutoff &&
          isTRUE(self$options$pValues) &&
          !is.null(cutoff_res)

        # Visibility follows what was computed, not the options: if the
        # simulation failed, the simulation columns would otherwise show
        # empty (see set_columns_visible()).
        sim_ok <- !is.null(cutoff_res)
        for (tbl in list(self$results$dir1Table, self$results$dir2Table)) {
          set_columns_visible(tbl, c("gammaPair", "gammaLow", "gammaHigh"),
                              sim_ok)
          set_columns_visible(tbl, c("pValue", "pAdjusted"), use_pvalues)
          set_columns_visible(tbl, "padjBH", !use_pvalues)
        }
        set_elements_visible(list(self$results$ldPlot), sim_ok)

        result_list <- private$.pairResults(df, cutoff_res, use_pvalues)
        total_pairs <- nrow(result_list[[1]])
        filtered    <- private$.filterPairs(result_list, use_pvalues)
        private$.fillTables(filtered$pairs, cutoff_res, use_pvalues,
                            total_pairs)

        # 5. Save the simulation cache. The per-pair plot reads the cutoff
        # object and data from here too (via .ldPlot), so nothing is
        # stored twice. On simulation failure the cache is cleared so the
        # plot cannot render from a stale cutoff object.
        if (!is.null(cutoff_res)) {
          self$results$simCache$setState(list(
            cutoff_res = cutoff_res, sig = sim_sig, df = df
          ))
        } else if (compute_cutoff) {
          self$results$simCache$setState(NULL)
        }

        if (!is.null(sim_fail_msg)) {
          sim_failure_notice(self, sim_fail_msg,
                             "the asymptotic p-values instead")
        }
        private$.writeNote(n_complete, cutoff_res, use_pvalues, total_pairs,
                           filtered$top_n_applied)

      }, error = function(e) {
        stop(paste("Error in partial gamma LD analysis:", e$message))
      })
    },

    # ---------------------------------------------------------------------
    # Partial gamma per pair and direction from easyRasch2::RMlocdepGamma()
    # (a wrapper around iarm::partgam_LD()). Returns the two directions as
    # a list of data.frames.
    # ---------------------------------------------------------------------
    .pairResults = function(df, cutoff_res, use_pvalues) {
      # The package says when the Westfall-Young step-down had to leave
      # out more than 5% of the simulated datasets (those in which some
      # pair's gamma could not be computed), which also raises the
      # smallest attainable corrected p-value. jamovi does not show messages,
      # so it is kept and restated as a footnote.
      run <- quiet_keep_messages(
        easyRasch2::RMlocdepGamma(
          df,
          cutoff = cutoff_res,
          p_value = use_pvalues,
          correction = self$options$correction,
          output = "dataframe"
        ),
        pattern = "^The Westfall-Young correction"
      )
      private$.wyNote <- if (length(run$messages) > 0L)
        paste(run$messages, collapse = " ") else NULL
      result_list <- list(run$value$direction1, run$value$direction2)

      # Non-finite gammas (degenerate pairs) display as empty cells
      for (idx in seq_along(result_list)) {
        d <- result_list[[idx]]
        d$gamma <- ifelse(is.finite(d$gamma), d$gamma, NA_real_)
        result_list[[idx]] <- d
      }
      result_list
    },

    # ---------------------------------------------------------------------
    # Filter / sort pipeline, applied per direction: significance filter ->
    # |gamma| threshold -> top-N by |gamma| (which sorts) -> otherwise sort
    # by |gamma| if requested. With filters active the two directions can
    # keep different numbers of rows (each has its own gammas / p-values).
    # ---------------------------------------------------------------------
    .filterPairs = function(result_list, use_pvalues) {
      sig_only    <- isTRUE(self$options$sigOnly)
      gamma_thr   <- self$options$gammaThreshold
      n_pairs     <- self$options$nPairs
      sort_gamma  <- isTRUE(self$options$sortByGamma)

      filter_applied <- FALSE
      for (idx in seq_along(result_list)) {
        d <- result_list[[idx]]
        if (sig_only) {
          padj <- if (use_pvalues) d$padj_gamma else d$padj_bh
          d <- d[!is.na(padj) & padj < 0.05, , drop = FALSE]
        }
        if (gamma_thr > 0) {
          d <- d[!is.na(d$gamma) & abs(d$gamma) >= gamma_thr, , drop = FALSE]
        }
        if (n_pairs > 0L && n_pairs < nrow(d)) {
          filter_applied <- TRUE
          ord <- order(abs(d$gamma), decreasing = TRUE)
          d   <- d[ord[seq_len(n_pairs)], , drop = FALSE]
        } else if (sort_gamma) {
          d <- d[order(abs(d$gamma), decreasing = TRUE), , drop = FALSE]
        }
        rownames(d) <- NULL
        result_list[[idx]] <- d
      }
      list(pairs = result_list, top_n_applied = filter_applied)
    },

    # ---------------------------------------------------------------------
    # Rows of both direction tables, then each table's footnotes.
    # ---------------------------------------------------------------------
    .fillTables = function(result_list, cutoff_res, use_pvalues,
                           total_pairs) {
      # Rows were pre-created in .init() only in the unfiltered case (same
      # condition as there); with filters active the row count is
      # result-dependent and rows are added here.
      rows_pre_created <- !isTRUE(self$options$sigOnly) &&
        self$options$gammaThreshold == 0
      tables <- list(self$results$dir1Table, self$results$dir2Table)
      for (idx in seq_along(tables)) {
        d <- result_list[[idx]]
        for (i in seq_len(nrow(d))) {
          vals <- list(
            item1  = d$Item1[i],
            item2  = d$Item2[i],
            gamma  = d$gamma[i],
            se     = d$se[i],
            lower  = d$lower[i],
            upper  = d$upper[i],
            # Absent on the bootstrap p-value path, where the package drops
            # it. NA keeps the row shape stable for the hidden column.
            padjBH = if (use_pvalues) NA_real_ else d$padj_bh[i]
          )
          # Without a cutoff object the package returns no flag, so the
          # asymptotic rule (BH-adjusted p < .05) is applied here, as in
          # the item-restscore analysis.
          flag <- if (!is.null(cutoff_res)) {
            isTRUE(d$Flagged[i])
          } else {
            isTRUE(d$padj_bh[i] < 0.05)
          }
          vals$flagged <- if (flag) "beyond cutoff" else ""
          if (!is.null(cutoff_res)) {
            vals$gammaPair <- d$gamma_pair[i]
            vals$gammaLow  <- d$gamma_low[i]
            vals$gammaHigh <- d$gamma_high[i]
          }
          if (use_pvalues) {
            vals$pValue     <- d$p_gamma[i]
            vals$pAdjusted  <- d$padj_gamma[i]
          }
          if (rows_pre_created) {
            tables[[idx]]$setRow(rowNo = i, values = vals)
          } else {
            tables[[idx]]$addRow(rowKey = i, values = vals)
          }
        }
        private$.setTableNotes(tables[[idx]], nrow(d), cutoff_res,
                               use_pvalues, total_pairs)
      }
    },

    .setTableNotes = function(table, n_rows, cutoff_res, use_pvalues,
                              total_pairs) {
      # Explains the asymptotic column, which the bootstrap p-value
      # branch hides, so the note goes with it.
      table$setNote(
        "bh",
        if (use_pvalues) {
          NULL
        } else {
          paste0(
            "BH = Benjamini-Hochberg false-discovery-rate correction ",
            "for multiple testing.",
            if (is.null(cutoff_res)) {
              paste0(" Flagged 'beyond cutoff' when the adjusted p-value ",
                     "< .05 (positive or negative local dependence; the ",
                     "asymptotic test is two-sided).")
            }
          )
        }
      )
      table$setNote(
        "direction",
        paste0(
          "Partial gamma between Item 1 and Item 2, controlling for ",
          "the rest score (total score minus Item 2). Each item pair ",
          "appears in both tables with the two items swapped, so each ",
          "table shows that pair's coefficient in one of the two ",
          "rest-score directions."
        )
      )
      if (!is.null(cutoff_res)) {
        pair_clause <- paste0(
          "Gamma pair (max) is the larger of the pair's two rest-score ",
          "directions and is the statistic tested, so each pair is ",
          "tested once and carries the same result in both tables. ",
          "Partial gamma is this table's direction alone, which is why ",
          "the two can differ. For a pair that is negative in both ",
          "directions the larger value is the one closer to zero, since ",
          "the test is one-sided and looks for excess positive ",
          "association."
        )
        if (use_pvalues) {
          table$setNote("flag", paste0(
            "Flagged 'beyond cutoff' when the adjusted p-value is below ",
            ".05, indicating stronger association than the model predicts ",
            "(positive local dependence; the test is one-sided, so only ",
            "pairs above the expected range are flagged). ",
            pair_clause,
            " The expected range remains as the effect-size reference."
          ))
          table$setNote("pvalues", paste0(
            "p-value: probability of a partial gamma at least as large ",
            "as observed under local independence, computed from the ",
            cutoff_res$actual_iterations, " simulated datasets ",
            "(Monte-Carlo, one-sided). Adj. p-value: corrected for ",
            "multiple comparisons across the ", total_pairs,
            " item pairs using ",
            correction_label(self$options$correction), "."
          ))
          # NULL removes a note left over from an earlier run.
          table$setNote("wy", private$.wyNote)
        } else {
          table$setNote("wy", NULL)
          table$setNote("flag", paste0(
            "Expected range = ", cutoff_res$hdci_width * 100, "% HDCI ",
            "of partial gamma values simulated under the fitted ",
            "unidimensional model (no true local dependence). ",
            "Flagged 'beyond cutoff' when Gamma pair (max) falls outside ",
            "that range. ",
            pair_clause
          ))
        }
      }
      if (n_rows == 0L) {
        table$setNote(
          "empty",
          "No item pairs met the filter criteria."
        )
      }
    },

    # ---------------------------------------------------------------------
    # Html note: sample size, CI level, simulation basis and active filters.
    # ---------------------------------------------------------------------
    .writeNote = function(n_complete, cutoff_res, use_pvalues, total_pairs,
                          top_n_applied) {
      sig_only  <- isTRUE(self$options$sigOnly)
      gamma_thr <- self$options$gammaThreshold
      filter_clauses <- character(0)
      if (sig_only) {
        filter_clauses <- c(filter_clauses, paste0(
          "Showing only pairs with BH-adjusted p &lt; .05; note that ",
          "statistical significance depends on sample size (large samples ",
          "flag trivially small gammas, small samples may miss ",
          "substantial LD)."
        ))
      }
      if (gamma_thr > 0) {
        filter_clauses <- c(filter_clauses, paste0(
          "Showing only pairs with |gamma| ≥ ", gamma_thr, "."
        ))
      }
      if (top_n_applied) {
        filter_clauses <- c(filter_clauses, paste0(
          "Showing the top ", self$options$nPairs, " of ", total_pairs,
          " pairs by |gamma| per direction."
        ))
      }
      se_clause <- if (isTRUE(self$options$showSE)) {
        " Confidence intervals are 95% Wald intervals (gamma ± 1.96 × SE)."
      } else ""
      cutoff_clause <- if (!is.null(cutoff_res)) {
        paste0(
          " Expected ranges based on ", cutoff_res$actual_iterations,
          " simulation iterations (", cutoff_res$hdci_width * 100,
          "% HDCI); results are identical to easyRasch2::RMlocdepGamma() ",
          "and RMlocdepGammaCutoff() with the same seed.",
          # With p-values the caveat carries the iteration advice, so the
          # general recommendation would repeat it.
          if (!use_pvalues) {
            iteration_note(self$options$iterations, 400L, corrected = TRUE)
          },
          iteration_attrition_note(cutoff_res$actual_iterations,
                                   self$options$iterations),
          if (!use_pvalues) {
            # Flagging falls back to the expected range, whose width sets a
            # familywise rate over pairs that the user has not chosen.
            interval_flagging_note(cutoff_res$hdci_width, total_pairs,
                                   unit = "item pairs")
          } else {
            pvalue_iteration_caveat(cutoff_res$actual_iterations,
                                    correction   = self$options$correction,
                                    unit         = "item pairs",
                                    count_stated = TRUE)
          }
        )
      } else ""
      self$results$ldNote$setContent(paste0(
        "<p>Partial gamma LD analysis (n = ", n_complete,
        " complete cases). Values near 0 indicate no local dependence; ",
        "large positive values suggest positive LD (items share variance ",
        "beyond the latent trait), large negative values suggest negative ",
        "LD. Because it matters which item of a pair is subtracted from ",
        "the total score, each pair is tested in both rest-score ",
        "directions.", se_clause, cutoff_clause,
        if (length(filter_clauses) > 0)
          paste0(" ", paste(filter_clauses, collapse = " "))
        else "",
        "</p>"
      ))
    },

    # ---------------------------------------------------------------------
    # Per-pair simulated-gamma dot plot — easyRasch2::RMlocdepGammaPlot()
    # (ggdist dot cloud + black per-pair median + orange diamonds for the
    # observed partial gamma), restyled to the module's plot conventions
    # (base size 15).
    # ---------------------------------------------------------------------
    .ldPlot = function(image, ggtheme, theme, ...) {
      # The cutoff object and data live in the hidden simCache element
      # (single storage; also serves as the simulation cache for .run).
      state <- self$results$simCache$state
      if (is.null(state) || is.null(state$cutoff_res)) return(FALSE)

      p <- suppressWarnings(suppressMessages(
        easyRasch2::RMlocdepGammaPlot(
          state$cutoff_res,
          data    = state$df,
          n_pairs = self$options$plotPairs
        )
      ))
      if (is.null(p)) return(FALSE)
      p <- er2_flag_caption(p, self$options$pValues, "pairs",
                             width_px = image$width)

      # Re-apply the module's theme on top of the package theme: base size
      # 15 for jamovi's 500x600 canvas, then restore the theme pieces that
      # theme_minimal() resets.
      p <- p +
        ggplot2::theme_minimal(base_size = 15) +
        ggplot2::theme(panel.spacing = ggplot2::unit(0.7, "cm")) +
        er2_axis_margins() +
        er2_plot_caption()

      print(p)
      TRUE
    }
  )
)
