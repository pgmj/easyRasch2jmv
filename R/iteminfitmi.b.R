#' @export
iteminfitmiClass <- R6::R6Class(
  "iteminfitmiClass",
  inherit = iteminfitmiBase,
  private = list(
    .init = function() {
      # The adjusted-p column names its correction method, as in the
      # Conditional Item Infit analysis.
      self$results$infitTable$getColumn("pAdjusted")$setTitle(
        padjusted_title(self$options$correction)
      )
    },

    # ---------------------------------------------------------------------
    # .run
    # ---------------------------------------------------------------------
    .run = function() {
      # Empty numeric cells would show as NaN in jamovi (er2_blank_na()).
      on.exit(er2_blank_na(self$results), add = TRUE)


      # 1. Return early / explain if requirements not met. With 2 items
      # the conditional infit is ~1 for both items by construction (no
      # degrees of freedom left for misfit once the total score is
      # conditioned on), so at least 3 items are required.
      if (is.null(self$options$vars) || length(self$options$vars) == 0)
        return()
      if (length(self$options$vars) < 3) {
        self$results$imputationNote$setContent(paste0(
          "<p>This analysis requires at least <b>3 items</b>. With only 2 ",
          "items the conditional infit equals 1 for both items by ",
          "construction and carries no information about item fit. ",
          "Select at least 3 items.</p>"
        ))
        return()
      }

      # 2. Required packages
      if (!requireNamespace("mice", quietly = TRUE))
        stop("Package 'mice' is required. Install it with: install.packages(\"mice\")")

      # 3. Extract item data and convert to numeric
      data <- self$data
      vars <- self$options$vars

      # Shared validation: conversion, all-NA / sentinel checks,
      # response validation, per-item variation, identical-items check
      df_items <- prepare_item_data(data, vars)

      sparse_msg <- sparse_note(df_items)
      if (!is.null(sparse_msg))
        self$results$infitTable$setNote("sparse", sparse_msg)

      recode_msg <- recode_note(data, vars)
      if (!is.null(recode_msg))
        self$results$infitTable$setNote("recode", recode_msg)

      dup_msg <- duplicate_items_note(df_items)
      if (!is.null(dup_msg))
        self$results$infitTable$setNote("duplicate", dup_msg)

      # 4. Detect missingness
      n_missing_total <- sum(is.na(df_items))
      if (n_missing_total == 0L) {
        stop(paste(
          "No missing values detected in the selected items.",
          "Use the standard 'Conditional Item Infit' analysis instead",
          "(no imputation needed)."
        ))
      }

      # 5. Read options
      method_choice  <- self$options$method
      m              <- self$options$m
      maxit          <- self$options$maxit
      seed           <- self$options$seed
      compute_cutoff <- isTRUE(self$options$computeCutoff)
      hdci_width     <- self$options$hdciWidth / 100
      sim_iterations <- self$options$iterations
      correction     <- self$options$correction
      item_names     <- names(df_items)

      # 6. mice input: the items only. From easyRasch2 1.5.0 the
      # simulation repeats the imputation with the settings stored in the
      # mids object, so the mids must come from mice() itself. Auxiliary
      # variables were removed in module 4.0.0 for that reason: the
      # package re-imputes simulated item data, which has no auxiliary
      # columns to predict from.
      mi_input <- df_items

      # For polr, items must be ordered factors with the observed integer
      # levels. easyRasch2 converts imputed factors back to the integer
      # scores before fitting.
      if (method_choice == "polr") {
        for (col in item_names) {
          lvls <- sort(unique(stats::na.omit(mi_input[[col]])))
          mi_input[[col]] <- factor(mi_input[[col]],
                                    levels = as.character(lvls),
                                    ordered = TRUE)
        }
      }
      methods_vec <- stats::setNames(rep(method_choice, length(item_names)),
                                     item_names)

      # 7. Run mice with retry-on-failure logic. Not cached: one mice()
      # call takes well under a second and is deterministic given the
      # seed, and a mids object can exceed jamovi's state size limit.
      retry_note <- NULL
      attempt <- private$.runMice(mi_input, methods_vec, m, maxit, seed)

      if (!attempt$ok && method_choice == "polr") {
        retry_maxit <- min(maxit * 2L, 100L)
        attempt <- private$.runMice(mi_input, methods_vec, m, retry_maxit, seed)
        if (attempt$ok) {
          # The mids records retry_maxit, so the simulation repeats the
          # imputation that was actually analysed.
          retry_note <- paste0(
            "Initial imputation with maxit=", maxit, " failed to fully ",
            "impute the data. Succeeded after retrying with maxit=",
            retry_maxit, ", which the simulation also uses. Consider ",
            "increasing the iterations setting."
          )
        }
      }

      if (!attempt$ok) {
        msg <- paste0(
          "Imputation with method '", method_choice, "' failed",
          if (method_choice == "polr") " even after doubling maxit" else "",
          ". ",
          if (!is.null(attempt$message))
            paste0("Reason: ", attempt$message, ". ") else "",
          if (method_choice == "polr") {
            paste0("Try selecting method 'pmm' (recommended for difficult ",
                   "data) or 'cart'. Alternatively, check that all items ",
                   "have responses in all categories.")
          } else if (method_choice == "cart") {
            "Try selecting method 'pmm' or 'polr', or increase the iterations."
          } else {
            "Try increasing the iterations or selecting a different method."
          }
        )
        stop(msg)
      }
      mids_object <- attempt$imp

      # 8. Pooled infit via easyRasch2. Results are numerically identical
      # to easyRasch2::RMitemInfitMI() / RMitemInfitCutoffMI() on the same
      # mids object and seed.
      tryCatch({
        old_rgl <- getOption("rgl.useNULL")
        options(rgl.useNULL = TRUE)
        on.exit(options(rgl.useNULL = old_rgl), add = TRUE)

        n_rows <- nrow(df_items)

        # 9. Optional simulation-based cutoffs. Each iteration simulates a
        # dataset under the fitted model from one completed dataset,
        # deletes the cells missing in the real data, imputes it again
        # with the same mice settings and pools, so the expected range and
        # p-values include the imputation. This is the expensive step
        # (minutes), so it is cached in the plot state and validated on
        # the signature and the item data (run_cutoff_simulation()):
        # changing pValues, correction or the sort order does not rerun
        # it. mice() above and RMitemInfitMI() below rerun every time.
        sim_sig <- list(
          method     = method_choice,
          m          = m,
          maxit      = maxit,
          seed       = as.integer(seed),
          iterations = sim_iterations,
          hdci_width = hdci_width
        )
        sim <- run_cutoff_simulation(
          compute   = compute_cutoff,
          cached    = self$results$infitPlot$state,
          sig       = sim_sig,
          keys      = list(df = df_items),
          simulate  = function() easyRasch2::RMitemInfitCutoffMI(
            mids_object,
            iterations = sim_iterations,
            parallel   = FALSE,
            seed       = as.integer(seed),
            hdci_width = hdci_width
          ),
          requested = sim_iterations,
          hint      = sim_rule_hint("positive")
        )
        cutoff_res   <- sim$cutoff_res
        sim_fail_msg <- sim$fail_msg

        # The pValues option can hold a stale TRUE while greyed out
        # (jamovi disables but does not reset nested options), hence the
        # explicit computeCutoff gate, as in Conditional Item Infit.
        use_pvalues <- compute_cutoff && isTRUE(self$options$pValues) &&
          !is.null(cutoff_res)

        # Visibility follows what was computed, not the options: if the
        # simulation failed, the simulation columns would otherwise show
        # empty (see set_columns_visible()).
        sim_ok <- !is.null(cutoff_res)
        set_columns_visible(self$results$infitTable,
                            c("infitLow", "infitHigh", "misfit"), sim_ok)
        set_columns_visible(self$results$infitTable,
                            c("pValue", "pAdjusted"), use_pvalues)
        set_elements_visible(list(self$results$infitPlot), sim_ok)

        # 10. Per-imputation CML fits + Rubin pooling. Failed imputations
        # are tolerated upstream (at least 2 successes required). Two kinds
        # of warning are kept for the notes: one per imputation whose model
        # could not be fitted, and one naming the items whose response
        # category was missing in some imputations (those imputations are
        # skipped). The rest, including the low-iteration notice that the
        # module restates itself, are muffled.
        n_failed <- 0L
        cat_note <- NULL
        results <- withCallingHandlers(
          suppressMessages(
            easyRasch2::RMitemInfitMI(mids_object, cutoff = cutoff_res,
                                      p_value    = use_pvalues,
                                      correction = correction,
                                      output     = "dataframe")
          ),
          warning = function(w) {
            msg <- conditionMessage(w)
            if (grepl("^Model fitting failed for imputation", msg))
              n_failed <<- n_failed + 1L
            if (grepl("imputed datasets lacked a response category", msg))
              cat_note <<- msg
            invokeRestart("muffleWarning")
          }
        )
        n_cat <- if (is.null(cat_note)) 0L else
          as.integer(sub("^([0-9]+) of .*", "\\1", cat_note))
        m_ok <- m - n_failed - n_cat

        # Pooled observed infit per item in item order, for the plot
        # (taken before any sorting below).
        pooled_msq <- results$Infit_MSQ[match(item_names, results$Item)]

        # 11. Sort if requested
        if (isTRUE(self$options$sortByInfit)) {
          results <- results[order(results$Infit_MSQ, decreasing = TRUE), ]
          rownames(results) <- NULL
        }

        # 12. Populate table
        table <- self$results$infitTable
        for (i in seq_len(nrow(results))) {
          vals <- list(
            item        = results$Item[i],
            infitMSQ    = results$Infit_MSQ[i],
            infitSE     = results$Infit_SE[i],
            relLocation = results$Relative_location[i]
          )
          if (!is.null(cutoff_res)) {
            vals$infitLow  <- results$Infit_low[i]
            vals$infitHigh <- results$Infit_high[i]
            vals$misfit    <- results$Flagged[i]
          }
          if (use_pvalues) {
            vals$pValue    <- results$p_infit[i]
            vals$pAdjusted <- results$padj_infit[i]
          }
          table$setRow(rowNo = i, values = vals)
        }

        # Footnotes: pooled-SE caveat, misfit rule, location definition
        table$setNote("se", paste0(
          "Pooled SE combines within-imputation variance (iarm's ",
          "asymptotic infit SE) and between-imputation variance via ",
          "Rubin's rules. Mueller (2020) showed that the asymptotic infit ",
          "SE can be unreliable, so base fit decisions on the ",
          "simulation-based p-values rather than on the SE."
        ))
        table$setNote("loc", paste0(
          "Rel. location = pooled mean item (threshold) location ",
          "relative to the mean person location (weighted likelihood ",
          "estimates, WLE), in logits."
        ))
        if (use_pvalues) {
          table$setNote("misfit", paste0(
            "Flagged: adjusted p-value < 0.05; pooled infit below 1 = ",
            "overfit, above 1 = underfit. Note the direction is inverted ",
            "relative to the item-restscore analyses."
          ))
          table$setNote("pvalues", paste0(
            "p-value: probability of a pooled infit at least as extreme as ",
            "observed if the model fits, computed from the ",
            cutoff_res$actual_iterations, " simulated datasets, each ",
            "imputed again (Monte-Carlo). Adj. p-value: corrected for ",
            "multiple comparisons across the ", nrow(results), " items ",
            "using ", correction_label(correction), "."
          ))
        } else if (!is.null(cutoff_res)) {
          table$setNote("misfit", paste0(
            "Flagged: pooled infit below the expected range = overfit ",
            "(item is more predictable than the model expects); above = ",
            "underfit (noisier than expected). Note the direction is ",
            "inverted relative to the item-restscore analyses."
          ))
          table$setNote("pvalues", NULL)
        } else {
          table$setNote("misfit", NULL)
          table$setNote("pvalues", NULL)
        }
        table$setNote(
          "bidirectional",
          bidirectional_flag_note(if (!is.null(cutoff_res)) results$Flagged)
        )
        # NULL removes a note left over from an earlier run.
        table$setNote("catskip", cat_note)

        # 13. Caption note
        failed_msg <- if (n_failed > 0L) {
          paste0(" Note: ", n_failed, " of ", m,
                 " imputed datasets failed model fitting and were excluded.")
        } else {
          ""
        }
        retry_msg <- if (!is.null(retry_note)) {
          paste0(" <em>", retry_note, "</em>")
        } else {
          ""
        }
        cutoff_msg <- if (!is.null(cutoff_res)) {
          paste0(
            " Expected ranges (", round(hdci_width * 100, 1), "% HDCI)",
            if (use_pvalues) " and p-values" else "",
            " from ", cutoff_res$actual_iterations, " simulated datasets, ",
            "each imputed again with the same mice settings (m = ",
            cutoff_res$n_imputations, ", maxit = ", cutoff_res$maxit,
            ") and pooled, so they include the imputation.",
            # With p-values the caveat carries the iteration advice, so
            # the general recommendation would repeat it.
            if (!use_pvalues) {
              iteration_note(sim_iterations, 400L, corrected = TRUE)
            },
            private$.lostIterationsNote(cutoff_res, sim_iterations),
            if (use_pvalues) {
              pvalue_iteration_caveat(cutoff_res$actual_iterations,
                                      correction   = correction,
                                      count_stated = TRUE)
            } else {
              # Flagging falls back to the expected range, whose width
              # sets a familywise error rate the user has not chosen.
              interval_flagging_note(cutoff_res$hdci_width, nrow(results))
            }
          )
        } else if (!compute_cutoff) {
          paste0(
            " Enable <i>Simulation-based cutoffs</i> for expected ranges ",
            "and p-values. Each simulated dataset is imputed again, so the ",
            "simulation takes minutes (about 1.5 minutes for 9 items and ",
            "250 respondents with the default settings)."
          )
        } else {
          ""
        }
        if (!is.null(sim_fail_msg)) {
          sim_failure_notice(self, sim_fail_msg,
                             "the pooled infit without expected ranges")
        }

        note_html <- paste0(
          "<p>Pooled MSQ values from ", m_ok,
          " successful imputation(s) (Rubin's rules), n = ",
          n_rows, " per imputed dataset. ",
          "Imputation method: '", method_choice, "', m = ", m,
          ", maxit = ", maxit, ", seed = ", seed, ".",
          failed_msg, retry_msg, cutoff_msg, "</p>"
        )
        self$results$imputationNote$setContent(note_html)

        # 14. Save the plot state, which doubles as the simulation cache
        # (sig + df are the cache keys). The pooled observed infit depends
        # only on options in the signature, so it is stored with it.
        if (!is.null(cutoff_res)) {
          self$results$infitPlot$setState(list(
            cutoff_res = cutoff_res,
            sig        = sim_sig,
            df         = df_items,
            pooled_msq = pooled_msq,
            item_names = item_names
          ))
        }

      }, error = function(e) {
        stop(paste("Error in pooled infit analysis:", e$message))
      })
    },

    # ---------------------------------------------------------------------
    # Simulated datasets that were lost, with the reasons the package
    # records in cutoff_res$failures. Leading space; "" when none was lost.
    # ---------------------------------------------------------------------
    .lostIterationsNote = function(cutoff_res, requested) {
      lost <- requested - cutoff_res$actual_iterations
      if (lost <= 0L) return("")
      f <- cutoff_res$failures
      labels <- c(
        validation = "a simulated item lacked a response category",
        mice       = "the imputation failed",
        fit        = "fewer than two imputed datasets could be fitted"
      )
      parts <- vapply(names(labels), function(k) {
        n <- if (!is.null(f) && k %in% names(f)) f[[k]] else 0L
        if (n > 0L) paste0(n, " because ", labels[[k]]) else ""
      }, character(1))
      parts <- parts[nzchar(parts)]
      paste0(
        " ", lost, " of the ", requested, " simulated datasets could not ",
        "be used",
        if (length(parts) > 0L) paste0(" (", paste(parts, collapse = ", "),
                                       ")") else "",
        ", so the results rest on ", cutoff_res$actual_iterations,
        " datasets. Increase the number of simulation iterations to ",
        "recover the intended number."
      )
    },

    # ---------------------------------------------------------------------
    # .runMice — single mice attempt with diagnostic checks
    # ---------------------------------------------------------------------
    .runMice = function(mi_input, methods_vec, m, maxit, seed) {
      tryCatch({
        suppressWarnings({
          imp <- mice::mice(
            data             = mi_input,
            m                = m,
            maxit            = maxit,
            method           = methods_vec,
            seed             = seed,
            printFlag        = FALSE,
            remove.collinear = FALSE
          )
        })
        long <- mice::complete(imp, action = "long")
        if (any(is.na(long[, names(methods_vec), drop = FALSE]))) {
          return(list(
            ok = FALSE,
            imp = imp,
            message = "imputation left missing values in one or more items"
          ))
        }
        list(ok = TRUE, imp = imp, message = NULL)
      }, error = function(e) {
        list(ok = FALSE, imp = NULL, message = conditionMessage(e))
      })
    },

    # ---------------------------------------------------------------------
    # .infitPlot — the dot plot of Conditional Item Infit, drawn here
    # because easyRasch2::RMitemInfitPlot() can only overlay a
    # complete-case observed infit, not the pooled one. The outer segment
    # is the interval the table reports (cutoff_res$item_cutoffs), and the
    # inner 66% segment and the dot shading use the same method (HDCI), as
    # in the package plot.
    # ---------------------------------------------------------------------
    .infitPlot = function(image, ggtheme, theme, ...) {
      if (is.null(image$state)) return(FALSE)
      if (!requireNamespace("ggplot2", quietly = TRUE)) return(FALSE)
      if (!requireNamespace("ggdist", quietly = TRUE)) return(FALSE)

      state      <- image$state
      cutoff_res <- state$cutoff_res
      results_df <- cutoff_res$results
      item_names <- cutoff_res$item_names
      n_iter     <- cutoff_res$actual_iterations
      width      <- cutoff_res$hdci_width
      cuts       <- cutoff_res$item_cutoffs

      item_levels <- rev(item_names)

      lo_hi <- do.call(rbind, lapply(item_names, function(item) {
        v <- results_df$InfitMSQ[results_df$Item == item]
        v <- v[is.finite(v)]
        inner <- if (length(v) > 0L) {
          ggdist::hdci(v, .width = 0.66)[1L, ]
        } else {
          c(NA_real_, NA_real_)
        }
        k <- match(item, cuts$Item)
        data.frame(
          Item   = item,
          lo     = cuts$infit_low[k],
          hi     = cuts$infit_high[k],
          lo66   = as.numeric(inner[1L]),
          hi66   = as.numeric(inner[2L]),
          median = if (length(v) > 0L) stats::median(v) else NA_real_,
          stringsAsFactors = FALSE, row.names = NULL
        )
      }))
      lo_hi$Item_f <- factor(lo_hi$Item, levels = item_levels)

      infit_sim <- data.frame(
        Item  = factor(results_df$Item, levels = item_levels),
        Value = results_df$InfitMSQ
      )
      observed_df <- data.frame(
        Item_f   = factor(state$item_names, levels = item_levels),
        observed = state$pooled_msq
      )

      caption_text <- er2_caption(
        width = er2_caption_chars(image$width), paste0(
        "Pooled infit of ", n_iter, " simulated datasets, each imputed ",
        "again (m = ", cutoff_res$n_imputations, ", n = ",
        cutoff_res$sample_n, " per dataset).\n",
        "Orange diamonds indicate the pooled (Rubin's rules) observed ",
        "infit. Black dots indicate the median of the simulations.\n",
        "Intervals: 66% and ", format(100 * width), "% HDCI of the ",
        "simulated values per item, not corrected for testing several items."
      ))

      p <- ggplot2::ggplot(infit_sim,
                           ggplot2::aes(x = .data$Value, y = .data$Item)) +
        ggdist::stat_dots(
          ggplot2::aes(slab_fill = ggplot2::after_stat(.data$level)),
          quantiles      = n_iter,
          point_interval = "median_hdci",
          layout         = "weave",
          slab_color     = NA,
          .width         = c(0.66, width)
        ) +
        ggplot2::geom_segment(
          data = lo_hi,
          ggplot2::aes(x = .data$lo, xend = .data$hi,
                       y = .data$Item_f, yend = .data$Item_f),
          color = "black", linewidth = 0.7
        ) +
        ggplot2::geom_segment(
          data = lo_hi,
          ggplot2::aes(x = .data$lo66, xend = .data$hi66,
                       y = .data$Item_f, yend = .data$Item_f),
          color = "black", linewidth = 1.2
        ) +
        ggplot2::geom_point(
          data = lo_hi,
          ggplot2::aes(x = .data$median, y = .data$Item_f),
          size = 3.6
        ) +
        ggplot2::geom_point(
          data = observed_df,
          ggplot2::aes(x = .data$observed, y = .data$Item_f),
          color = "sienna2", shape = 18,
          position = ggplot2::position_nudge(y = -0.1),
          size = 7
        ) +
        ggplot2::labs(x = "Conditional Infit MSQ", y = "Item",
                      caption = caption_text) +
        ggplot2::scale_color_manual(
          values = scales::brewer_pal()(3)[-1],
          aesthetics = "slab_fill", guide = "none"
        ) +
        ggplot2::scale_x_continuous(minor_breaks = NULL) +
        ggplot2::theme_minimal(base_size = 15) +
        ggplot2::theme(panel.spacing = ggplot2::unit(0.7, "cm")) +
        er2_axis_margins() +
        er2_plot_caption()

      print(p)
      TRUE
    }
  )
)
