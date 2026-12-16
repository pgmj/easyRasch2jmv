#' @export
partgamdifClass <- R6::R6Class(
  "partgamdifClass",
  inherit = partgamdifBase,
  private = list(
    .init = function() {
      # The bootstrap adjusted-p column names its correction method, as in
      # the infit and item-restscore analyses.
      self$results$pgdifTable$getColumn("pAdjBoot")$setTitle(
        padjusted_title(self$options$correction)
      )
    },

    .run = function() {
      # 1. Return early / explain if requirements not met. Partial gamma
      # conditions on the total score, and with 2 items the total score
      # fixes one item's response given the other, so partgam_DIF returns
      # mirror-duplicate rows (gamma_1 = -gamma_2, identical SE and p),
      # i.e. a single test shown twice -- so at least 3 items are required.
      if (is.null(self$options$vars) || length(self$options$vars) == 0)
        return()
      if (is.null(self$options$difVar))
        return()
      if (length(self$options$vars) < 3) {
        self$results$cutoffNote$setContent(paste0(
          "<p>This analysis requires at least <b>3 items</b>. With only 2 ",
          "items the total score fixes the response to one item given the ",
          "other, so the two rows of the table become mirror images of a ",
          "single test. Select at least 3 items.</p>"
        ))
        return()
      }

      # 2. Extract and validate data
      data <- self$data
      vars <- self$options$vars
      # Shared validation: conversion, all-NA / sentinel checks,
      # response validation, per-item variation, identical-items check
      df <- prepare_item_data(data, vars)

      # Extract DIF variable (kept in original class -- typically a factor)
      dif_raw <- data[[self$options$difVar]]

      # Check DIF variable levels
      dif_levels <- if (is.factor(dif_raw)) levels(dif_raw) else
        unique(stats::na.omit(dif_raw))
      if (length(dif_levels) < 2)
        stop("The DIF variable must have at least 2 distinct levels.")

      # Handle complete cases including DIF variable
      complete_mask <- complete.cases(df) & !is.na(dif_raw)
      n_complete <- sum(complete_mask)
      if (n_complete == 0)
        stop("No complete cases found in the data.")

      df <- df[complete_mask, , drop = FALSE]
      dif_vec <- dif_raw[complete_mask]

      for (col in names(df)) {
        unique_vals <- length(unique(stats::na.omit(df[[col]])))
        if (unique_vals < 2)
          stop(paste0("Item '", col, "' has no variation in responses."))
      }

      # Sparse-category warning per DIF group -- the relevant split for
      # this analysis. Shown even when the tileplot is off, pointing
      # users to it for visual inspection.
      sparse_msg <- sparse_note_grouped(df, dif_vec)
      if (!is.null(sparse_msg)) {
        self$results$pgdifTable$setNote("sparse", paste0(
          sparse_msg, " Enable 'Show response distribution by DIF group' ",
          "to inspect the counts."
        ))
      }

      recode_msg <- recode_note(data, vars)
      if (!is.null(recode_msg))
        self$results$pgdifTable$setNote("recode", recode_msg)

      dup_msg <- duplicate_items_note(df)
      if (!is.null(dup_msg))
        self$results$pgdifTable$setNote("duplicate", dup_msg)

      # rgl workaround
      old_rgl <- getOption("rgl.useNULL")
      options(rgl.useNULL = TRUE)
      on.exit(options(rgl.useNULL = old_rgl), add = TRUE)

      tryCatch({
        # All computation is delegated to the easyRasch2 package
        # (iarm::partgam_DIF() for the observed statistics; a conditional
        # parametric bootstrap that keeps each respondent's group and total
        # score for the expected ranges and p-values). Results are
        # numerically identical to RMdifGamma() / RMdifGammaCutoff() with
        # the same seed and iterations. Package warnings are suppressed --
        # the module surfaces its own footnotes.

        # Optionally compute cutoffs first (they feed RMdifGamma). If the
        # simulation cannot deliver reliable cutoffs, degrade gracefully:
        # show the observed gammas without the expected range and say why
        # in a notice (sim_failure_notice()).
        #
        # Cached in the plot state (see run_cutoff_simulation()), so changing
        # the tileplot options, sortByGamma or showSE does not rerun the
        # simulation. The DIF variable is part of the key.
        sim_sig <- list(
          iterations = self$options$iterations,
          seed       = as.integer(self$options$seed),
          hdci_width = self$options$hdciWidth / 100
        )
        sim <- run_cutoff_simulation(
          compute   = self$options$computeCutoff,
          cached    = self$results$pgdifPlot$state,
          sig       = sim_sig,
          keys      = list(df = df, dif = dif_vec),
          simulate  = function() easyRasch2::RMdifGammaCutoff(
            df,
            dif_var    = dif_vec,
            iterations = self$options$iterations,
            parallel   = FALSE,
            seed       = as.integer(self$options$seed),
            hdci_width = self$options$hdciWidth / 100
          ),
          requested = self$options$iterations
        )
        cutoff_res   <- sim$cutoff_res
        sim_fail_msg <- sim$fail_msg

        # `p_value` is passed explicitly rather than left to the package
        # default, which is NULL from easyRasch2 1.3.1.9001 and resolves on
        # the presence of a cutoff object. The pValues option can hold a
        # stale TRUE while greyed out (jamovi disables but does not reset
        # nested options), hence the explicit computeCutoff gate, as in the
        # other simulation analyses. From easyRasch2 1.5.0 there is no
        # asymptotic test: without a cutoff object the package returns
        # Item, gamma and se only, and nothing is flagged.
        use_pvalues <- isTRUE(self$options$computeCutoff) &&
          isTRUE(self$options$pValues) &&
          !is.null(cutoff_res)

        # Visibility follows what was computed, not the options: if the
        # simulation failed, the simulation columns would otherwise show
        # empty (see set_columns_visible()).
        sim_ok <- !is.null(cutoff_res)
        tbl <- self$results$pgdifTable
        set_columns_visible(tbl, c("gammaLow", "gammaHigh"), sim_ok)
        set_columns_visible(tbl, c("pValue", "pAdjBoot"), use_pvalues)
        set_columns_visible(tbl, "flagged", sim_ok)
        set_elements_visible(list(self$results$pgdifPlot), sim_ok)

        pgam_df <- suppressWarnings(suppressMessages(
          easyRasch2::RMdifGamma(
            df,
            dif_var    = dif_vec,
            cutoff     = cutoff_res,
            p_value    = use_pvalues,
            correction = self$options$correction,
            output     = "dataframe"
          )
        ))

        n_complete_used <- n_complete

        # Sort if requested
        if (isTRUE(self$options$sortByGamma)) {
          pgam_df <- pgam_df[order(abs(pgam_df$gamma), decreasing = TRUE), ]
          rownames(pgam_df) <- NULL
        }

        # Populate table
        table <- self$results$pgdifTable
        for (i in seq_len(nrow(pgam_df))) {
          vals <- list(
            item   = pgam_df$Item[i],
            gamma  = pgam_df$gamma[i],
            se     = pgam_df$se[i]
          )
          if (use_pvalues) {
            vals$pValue   <- pgam_df$p_gamma[i]
            vals$pAdjBoot <- pgam_df$padj_gamma[i]
          }
          if (!is.null(cutoff_res)) {
            vals$flagged   <- if (isTRUE(pgam_df$Flagged[i]))
              "beyond cutoff" else ""
            vals$gammaLow  <- pgam_df$gamma_low[i]
            vals$gammaHigh <- pgam_df$gamma_high[i]
          }
          table$setRow(rowNo = i, values = vals)
        }

        # Table footnotes. Artificial DIF applies with or without the
        # simulation (RMdifGamma() help, "Real and artificial DIF").
        table$setNote("artificial", paste0(
          "The total score includes every item, those with DIF among them, ",
          "and has no anchor. DIF in one item therefore shifts the other ",
          "items' coefficients in the opposite direction: an item can be ",
          "flagged only because another item has DIF, and an item with DIF ",
          "can be missed when other items have DIF in the same direction. ",
          "The correction across items does not prevent this. Test flagged ",
          "items with 'DIF Tests (LR and Anchored)'."
        ))
        if (is.null(cutoff_res)) {
          table$setNote("notest", paste0(
            "Partial gamma is an effect size: the association between ",
            "the item and the DIF variable within total-score groups. No ",
            "interval or p-value is shown and no item is flagged, since ",
            "the asymptotic test rejects too often when there is no DIF. ",
            "Enable 'Simulation-based cutoffs' to test DIF."
          ))
        }
        if (!is.null(cutoff_res)) {
          range_txt <- paste0(
            "Expected range = ", cutoff_res$hdci_width * 100, "% HDCI of ",
            "partial gamma values simulated under no DIF (each simulated ",
            "dataset keeps every respondent's group and total score and ",
            "redraws the responses from the fitted model given that score)."
          )
          if (use_pvalues) {
            table$setNote("flag", paste0(
              range_txt, " Flagged 'beyond cutoff' when the adjusted ",
              "p-value < .05; the expected range is shown as description."
            ))
            table$setNote("pvalues", paste0(
              "p-value: two-sided probability of a partial gamma at least ",
              "as far from its simulated mean as observed if there is no ",
              "DIF, computed from the ", cutoff_res$actual_iterations,
              " simulated datasets (Monte-Carlo). Adj. p-value: corrected ",
              "for multiple comparisons across the ", nrow(pgam_df),
              " items using ", correction_label(self$options$correction), "."
            ))
          } else {
            table$setNote("flag", paste0(
              range_txt, " Flagged 'beyond cutoff' when the observed ",
              "gamma falls outside the expected range."
            ))
          }
        }

        # HTML note: n reporting (always), CI level when shown, cutoff
        # basis or simulation-failure explanation.
        n_total    <- length(complete_mask)
        n_excluded <- n_total - n_complete_used
        excluded_clause <- if (n_excluded > 0L) {
          paste0(" (", n_excluded, " of ", n_total, " row(s) excluded ",
                 "due to missing item responses or a missing DIF value)")
        } else ""
        cutoff_clause <- if (!is.null(cutoff_res)) {
          paste0(" Expected ranges", if (use_pvalues) " and p-values",
                 " based on ", cutoff_res$actual_iterations,
                 " simulation iterations (", cutoff_res$hdci_width * 100,
                 "% HDCI). Results are identical to ",
                 "easyRasch2::RMdifGamma() and RMdifGammaCutoff() with ",
                 "the same seed.",
                 # With p-values the caveat carries the iteration advice,
                 # so the general recommendation would repeat it.
                 if (!use_pvalues) {
                   iteration_note(self$options$iterations, 400L)
                 },
                 iteration_attrition_note(cutoff_res$actual_iterations,
                                          self$options$iterations),
                 if (use_pvalues) {
                   pvalue_iteration_caveat(
                     cutoff_res$actual_iterations,
                     correction   = self$options$correction,
                     count_stated = TRUE)
                 } else {
                   # Flagging falls back to the expected range, whose
                   # width sets a familywise error rate the user has not
                   # chosen.
                   interval_flagging_note(cutoff_res$hdci_width,
                                          nrow(pgam_df))
                 })
        } else ""
        if (!is.null(sim_fail_msg)) {
          sim_failure_notice(self, sim_fail_msg,
                             "the partial gamma coefficients without a test")
        }
        self$results$cutoffNote$setContent(paste0(
          "<p>Partial gamma DIF analysis based on n = ", n_complete_used,
          " complete cases", excluded_clause, ".",
          cutoff_clause, "</p>"
        ))

        if (!is.null(cutoff_res)) {
          # Plot state. The cutoff object plus sig/df/dif also serve as
          # the simulation cache consulted above. use_pvalues is kept for
          # the caption, which says what the flags are based on.
          self$results$pgdifPlot$setSize(500, max(450, 150 + 50 * ncol(df)))
          self$results$pgdifPlot$setState(list(
            cutoff_res  = cutoff_res,
            sig         = sim_sig,
            df          = df,
            dif         = dif_vec,
            use_pvalues = use_pvalues
          ))
        }

        # Tileplot: per-item × category × DIF-group response counts,
        # drawn by easyRasch2::RMplotTile() in the render function.
        if (isTRUE(self$options$showTileplot)) {
          self$results$tileplot$setState(list(df = df, dif = dif_vec))
        }

      }, error = function(e) {
        stop(paste("Error in partial gamma DIF analysis:", e$message))
      })
    },

    # ------------------------------------------------------------------
    # Simulated-gamma dot plot, drawn by easyRasch2::RMdifGammaPlot() from
    # the cached simulation, so its intervals are the table's HDCI. The
    # caption is replaced: the package caption names RMdifGamma() and
    # says flags use p-values, which is not true when p-values are off.
    # ------------------------------------------------------------------
    .pgDIFplot = function(image, ggtheme, theme, ...) {
      if (is.null(image$state)) return(FALSE)
      state <- image$state
      cr <- state$cutoff_res

      p <- suppressWarnings(suppressMessages(
        easyRasch2::RMdifGammaPlot(cr, state$df, state$dif)
      ))
      flag_txt <- if (isTRUE(state$use_pvalues)) {
        "Items are flagged in the table on the adjusted p-value."
      } else {
        "Items are flagged in the table when the observed gamma is outside the expected range."
      }
      p <- p + ggplot2::labs(caption = er2_caption(paste0(
        "Results from ", cr$actual_iterations, " simulated datasets with ",
        cr$sample_n, " respondents each.\n",
        "Orange diamonds indicate the observed partial gamma. Black dots ",
        "indicate the median of the simulations. Intervals: 66% and ",
        cr$hdci_width * 100, "% HDCI of the simulated values per item, ",
        "not corrected for testing several items. ", flag_txt
      )))
      print(er2_bump_text(p))
      TRUE
    },

    # ------------------------------------------------------------------
    # Faceted tileplot of item × category response counts by DIF group,
    # drawn by easyRasch2::RMplotTile() (the function the module's
    # previous hand-rolled version was ported from).
    # ------------------------------------------------------------------
    .tileplot = function(image, ggtheme, theme, ...) {
      if (is.null(image$state)) return(FALSE)

      p <- suppressWarnings(suppressMessages(
        easyRasch2::RMplotTile(
          image$state$df,
          group   = image$state$dif,
          cutoff  = self$options$tileCutoff,
          percent = isTRUE(self$options$tilePercent)
        )
      ))
      p <- er2_bump_text(p)

      print(p)
      TRUE
    }
  )
)
