#' @importFrom R6 R6Class
#' @import jmvcore
difimpactClass <- if (requireNamespace("jmvcore", quietly = TRUE)) R6::R6Class(
  "difimpactClass",
  inherit = difimpactBase,
  private = list(

    .init = function() {
      if (length(self$options$difItems) < 2L)
        self$results$itemsTable$setVisible(FALSE)
      if (is.null(self$options$compareVar)) {
        self$results$ratesTable$getColumn("group")$setTitle("Group")
      }
    },

    .run = function() {
      # Empty numeric cells would show as NaN in jamovi (er2_blank_na()).
      on.exit(er2_blank_na(self$results), add = TRUE)

      vars      <- self$options$vars
      dif_items <- self$options$difItems
      difVar    <- self$options$difVar
      if (is.null(difVar) || length(c(vars, dif_items)) == 0L) return()
      if (length(dif_items) == 0L) {
        private$.groupMessage(paste0(
          "Add the items with DIF (usually those flagged by DIF Tests) to ",
          "<b>Items with DIF</b>."
        ))
        return()
      }

      # The DIF items need not also be entered under Items: the analysis
      # uses both lists together, Items first.
      items_all <- union(vars, dif_items)
      if (length(items_all) < 2L) {
        private$.groupMessage(paste0(
          "This analysis requires at least <b>2 items</b>, and at least one ",
          "of them without DIF to link the groups."
        ))
        return()
      }

      data <- self$data
      df <- prepare_item_data(data, items_all)
      n_total <- nrow(df)

      # 1. The DIF groups, picked as in DIF Tests. Other groups are left out.
      grp <- private$.pickGroups(data[[difVar]], self$options$refLevel,
                                 self$options$focalLevel, difVar, "DIF")
      if (is.null(grp)) return()

      # 2. The compared groups (optional).
      cmp <- NULL
      compareVar <- self$options$compareVar
      if (!is.null(compareVar)) {
        if (identical(compareVar, difVar)) {
          private$.groupMessage(paste0(
            "The compare variable is the DIF variable. Leave it empty to ",
            "compare the DIF groups, or choose another variable."
          ))
          return()
        }
        cmp <- private$.pickGroups(data[[compareVar]],
                                   self$options$compareRef,
                                   self$options$compareFocal, compareVar,
                                   "compared")
        if (is.null(cmp)) return()
      }
      private$.groupNotes(grp, cmp, difVar, compareVar)

      call_args <- list(
        data = df,
        dif_var = grp$x,
        items = dif_items,
        reference = grp$ref,
        compare_var = if (!is.null(cmp)) cmp$x,
        compare_reference = if (!is.null(cmp)) cmp$ref,
        cut = if (isTRUE(self$options$showRates)) self$options$cut,
        cut_scale = self$options$cutScale,
        target = if (isTRUE(self$options$showProjection))
          list(n = c(self$options$targetRef, self$options$targetFocal))
      )

      tryCatch({
        res <- private$.fitCached(call_args)
        private$.fillTables(res, n_total, grp, cmp)
        if (isTRUE(self$options$localPlot))
          private$.plotCached(call_args)
      }, error = function(e) {
        stop(paste("Error in DIF impact analysis:", conditionMessage(e)))
      })
    },

    # Reference and focal group of a grouping variable. An unset or stale
    # picker falls back to the first group (reference) and the first other
    # group (focal). Respondents in other groups are set to NA, which the
    # package drops.
    .pickGroups = function(v, ref_opt, focal_opt, var_name, what) {
      v_all <- droplevels(as.factor(v))
      groups <- levels(v_all)
      if (length(groups) < 2L) {
        private$.groupMessage(paste0(
          "The ", what, " variable <b>", var_name, "</b> has fewer than 2 ",
          "groups with data."
        ))
        return(NULL)
      }
      ref <- ref_opt
      if (is.null(ref) || !nzchar(ref) || !ref %in% groups) ref <- groups[1L]
      if (!is.null(focal_opt) && identical(focal_opt, ref)) {
        private$.groupMessage(paste0(
          "The ", what, " reference and focal groups are both <b>", ref,
          "</b>. Choose two different groups."
        ))
        return(NULL)
      }
      focal <- if (is.null(focal_opt) || !nzchar(focal_opt) ||
                     !focal_opt %in% groups) {
        setdiff(groups, ref)[1L]
      } else {
        focal_opt
      }
      x <- as.character(v_all)
      x[!x %in% c(ref, focal)] <- NA
      list(x = factor(x, levels = c(ref, focal)), ref = ref, focal = focal,
           others = setdiff(groups, c(ref, focal)),
           n_missing = sum(is.na(v_all)))
    },

    .groupNotes = function(grp, cmp, difVar, compareVar) {
      msgs <- character(0)
      if (length(grp$others) > 0L) {
        msgs <- c(msgs, paste0(
          "DIF is estimated between <b>", grp$focal, "</b> and <b>",
          grp$ref, "</b> (reference). Respondents in ",
          paste0("<b>", grp$others, "</b>", collapse = ", "),
          " are left out. Choose the groups under the variable lists."
        ))
      }
      if (!is.null(cmp) && length(cmp$others) > 0L) {
        msgs <- c(msgs, paste0(
          "The compared groups are <b>", cmp$focal, "</b> and <b>", cmp$ref,
          "</b> (reference). Respondents in ",
          paste0("<b>", cmp$others, "</b>", collapse = ", "),
          " are left out of the whole analysis, including the DIF ",
          "estimation."
        ))
      }
      if (length(msgs) > 0L)
        private$.groupMessage(paste(msgs, collapse = "<br>"))
    },

    .groupMessage = function(msg) {
      self$results$groupNote$setContent(paste0("<p>", msg, "</p>"))
    },

    # Runs the package once per set of calculation options and stores the
    # tables (all small data frames) with the warnings the package gave.
    .fitCached = function(call_args) {
      sig <- call_args[names(call_args) != "data"]
      cache <- self$results$impactCache
      cached <- cache$state
      if (!is.null(cached) && identical(cached$sig, sig) &&
          identical(cached$df, call_args$data))
        return(cached$res)

      run <- private$.quietly(do.call(
        easyRasch2::RMdifImpact, c(call_args, list(output = "list"))
      ))
      res <- run$value
      res$kable <- NULL
      res$curve <- NULL
      res$warnings <- run$warnings
      cache$setState(list(sig = sig, df = call_args$data, res = res))
      res
    },

    # The local bias curve, stored built (see er2_plot_grob()). The package
    # draws it in a second call, made only when the plot is ticked. The
    # target does not change the curve and is left out of that call, since
    # the projection is slow.
    .plotCached = function(call_args) {
      call_args$target <- NULL
      sig <- call_args[names(call_args) != "data"]
      cache <- self$results$plotCache
      cached <- cache$state
      if (!is.null(cached) && identical(cached$sig, sig) &&
          identical(cached$df, call_args$data))
        return(invisible(NULL))
      p <- private$.quietly(do.call(
        easyRasch2::RMdifImpact, c(call_args, list(output = "ggplot"))
      ))$value
      grob <- er2_plot_grob(p, width_px = self$results$localPlot$width)
      cache$setState(list(sig = sig, df = call_args$data, grob = grob))
      invisible(NULL)
    },

    # Messages are dropped (the notes report the rows left out), warnings
    # are kept for a footnote.
    .quietly = function(expr) {
      warns <- character(0)
      value <- withCallingHandlers(
        expr,
        warning = function(w) {
          warns <<- c(warns, conditionMessage(w))
          invokeRestart("muffleWarning")
        },
        message = function(m) invokeRestart("muffleMessage")
      )
      list(value = value, warnings = unique(warns))
    },

    .fillTables = function(res, n_total, grp, cmp) {
      s <- res$settings
      has_cmp <- !is.null(cmp)
      items_clause <- paste0("Split: ", s$Items_split, " (", s$Common_items,
                             " common items).")
      n_clause <- private$.nClause(s, n_total, has_cmp)
      dif_dir <- paste0(s$Focal, " minus ", s$Reference)
      comp <- if (has_cmp) {
        paste0(s$Compare_focal, " minus ", s$Compare_reference)
      } else {
        dif_dir
      }
      shares <- if (has_cmp) {
        paste0(" DIF is between ", s$Focal, " and ", s$Reference,
               ". The share of ", s$Focal, " is ",
               private$.f2(s$Share_focal_in_compare_ref), " in ",
               s$Compare_reference, " and ",
               private$.f2(s$Share_focal_in_compare_focal), " in ",
               s$Compare_focal, ". The impact grows with the difference ",
               "between these shares. With equal shares it nearly cancels, ",
               "but persons in the two DIF groups are still shifted ",
               "relative to each other (Local bias).")
      } else {
        ""
      }

      # Impact
      tab <- self$results$impactTable
      imp <- res$impact
      for (i in seq_len(nrow(imp))) {
        tab$addRow(rowKey = i, values = list(
          estimator = imp$Estimator[i], units = imp$Units[i],
          deltaKeep = imp$Delta_keep[i], deltaSplit = imp$Delta_split[i],
          seDelta = imp$SE_Delta[i], impact = imp$Impact[i], se = imp$SE[i],
          lower = imp$lower[i], upper = imp$upper[i],
          pct = imp$Pct_of_Delta[i], smd = imp$SMD[i],
          impactInSE = imp$Impact_in_SE[i]
        ))
      }
      tab$setNote("what", paste0(
        "Group difference: ", comp, ", when the DIF items are kept (one set ",
        "of item parameters) and when they are split (a uniform shift in ",
        "the focal group). Impact: keep minus split, the bias in the group ",
        "difference from keeping the items. 95% CI from per-person ",
        "influence values, not corrected for multiple comparisons. ",
        "% of difference: impact as a percentage of the absolute split ",
        "difference. SMD: impact divided by the SD (square root of the ",
        "average of the two group variances). Impact / SE: impact divided ",
        "by the SE of the split difference in these data. It grows with the ",
        "sample size and shows whether a confidence interval for the group ",
        "difference can be trusted, not whether the DIF matters. No ",
        "threshold is implied.", shares
      ))
      tab$setNote("flagged", paste0(
        "When the items were flagged in the same data, an impact interval ",
        "that excludes zero adds nothing to the DIF test. Its size is what ",
        "to judge."
      ))
      tab$setNote("n", paste(items_clause, n_clause))
      if (length(res$warnings) > 0L) {
        tab$setNote("warnings", paste0(
          "easyRasch2 warned: ", paste(res$warnings, collapse = " ")
        ))
      }

      # DIF shifts
      tab <- self$results$difTable
      d <- res$dif
      for (i in seq_len(nrow(d))) {
        tab$addRow(rowKey = i, values = list(
          item = d$Item[i], dif = d$DIF[i], se = d$SE[i],
          lower = d$lower[i], upper = d$upper[i]
        ))
      }
      tab$setNote("what", paste0(
        "Uniform shift of the item thresholds in the focal group (", dif_dir,
        "), in logits, with 95% CI. Positive: the item is harder for ",
        s$Focal, ". Estimated with the other items as the link. To test for ",
        "DIF, use DIF Tests."
      ))

      # Impact of each item
      if (isTRUE(self$options$showItems)) {
        tab <- self$results$itemsTable
        it <- res$items
        if (is.null(it) || nrow(it) == 0L) {
          tab$setVisible(FALSE)
        } else {
          for (i in seq_len(nrow(it))) {
            tab$addRow(rowKey = i, values = list(
              item = it$Item[i], estimator = it$Estimator[i],
              units = it$Units[i], impact = it$Impact[i], se = it$SE[i],
              lower = it$lower[i], upper = it$upper[i]
            ))
          }
          tab$setNote("what", paste0(
            "Change in the group difference (", comp, ") when this item ",
            "is kept and the other DIF items stay split, with 95% CI. The ",
            "impacts of the items need not add up to the joint impact."
          ))
        }
      }

      # Local bias
      if (isTRUE(self$options$showLocal)) {
        tab <- self$results$localTable
        lb <- res$local
        for (i in seq_len(nrow(lb))) {
          tab$addRow(rowKey = i, values = list(
            quantity = private$.localLabel(lb$Quantity[i]),
            estimate = lb$Estimate[i], se = lb$SE[i], lower = lb$lower[i],
            upper = lb$upper[i], theta = lb$Theta[i]
          ))
        }
        tab$setNote("what", paste0(
          "Local bias: how far a ", s$Focal, " respondent lands from a ",
          s$Reference, " respondent with the same latent value, when both ",
          "are scored with the reference group's parameters. Negative: the ",
          "DIF items are harder for ", s$Focal, ". Signed values where the ",
          "absolute value is largest over the central 95% of the latent ",
          "distribution (", private$.f2(s$Range_lo), " to ",
          private$.f2(s$Range_hi), " logits), with 95% CI. SEM: the ",
          "reference group's standard error of measurement. Latent values ",
          "are on the split model's scale, with the reference group's ",
          "thresholds centred to mean zero."
        ))
      }

      # Rates
      if (isTRUE(self$options$showRates) && !is.null(res$rates))
        private$.fillRates(res, s, has_cmp)

      # Projection
      if (isTRUE(self$options$showProjection) && !is.null(res$projection)) {
        tab <- self$results$projectionTable
        pr <- res$projection
        for (i in seq_len(nrow(pr))) {
          tab$addRow(rowKey = i, values = list(
            estimator = pr$Estimator[i], units = pr$Units[i],
            impact = pr$Impact[i], se = pr$SE[i], lower = pr$lower[i],
            upper = pr$upper[i], seDelta = pr$SE_Delta[i],
            impactInSE = pr$Impact_in_SE[i]
          ))
        }
        target <- if (has_cmp) {
          paste0(s$Target_n_ref, " ", s$Compare_reference, " (share of ",
                 s$Focal, " ", private$.f2(s$Target_share_ref), ") and ",
                 s$Target_n_focal, " ", s$Compare_focal, " (share ",
                 private$.f2(s$Target_share_focal), "), with the shares ",
                 "and latent distributions from these data")
        } else {
          paste0(s$Target_n_ref, " ", s$Reference, " (latent mean ",
                 private$.f2(s$Target_mean_ref), ", SD ",
                 private$.f2(s$Target_sd_ref), ") and ", s$Target_n_focal,
                 " ", s$Focal, " (latent mean ",
                 private$.f2(s$Target_mean_focal), ", SD ",
                 private$.f2(s$Target_sd_focal), "), the latent ",
                 "distributions estimated from these data")
        }
        tab$setNote("what", paste0(
          "Impact on the group difference (", comp, ") in a study of ",
          target, ". SE of difference: the SE of the group difference in a ",
          "study of that size. 95% CI from the present data, which does not ",
          "shrink with the target size. Assumes the item parameters and the ",
          "DIF are the same in the target population."
        ))
      }
    },

    # One row per population, group and rate, with keep, split and their
    # difference side by side. The package gives one row per strategy.
    .fillRates = function(res, s, has_cmp) {
      tab <- self$results$ratesTable
      r <- res$rates
      cut_text <- if (identical(s$Cut_scale, "theta")) {
        paste0("a latent value of ", s$Cut)
      } else {
        paste0("a raw score of ", s$Cut)
      }
      tab$setTitle(paste0("Classification at ", cut_text))
      key <- unique(r[, c("Population", "By", "Group", "Rate")])
      for (i in seq_len(nrow(key))) {
        k <- key[i, ]
        rows <- r[r$Population == k$Population & r$By == k$By &
                    r$Group == k$Group & r$Rate == k$Rate, , drop = FALSE]
        get <- function(strategy, col) {
          v <- rows[[col]][rows$Strategy == strategy]
          if (length(v)) v[1L] else NA_real_
        }
        group <- if (has_cmp) {
          paste0(k$Group, if (k$By == "dif_var") " (DIF group)" else
            " (compared)")
        } else {
          k$Group
        }
        tab$addRow(rowKey = i, values = list(
          population = if (k$Population == "sample") "Sample" else "Target",
          group = group,
          rate = switch(k$Rate, "at or above" = "At or above the cut",
                        "false negative" = "False negative",
                        "false positive" = "False positive", k$Rate),
          keep = get("keep", "Estimate"), split = get("split", "Estimate"),
          diff = get("keep - split", "Estimate"),
          se = get("keep - split", "SE"),
          lower = get("keep - split", "lower"),
          upper = get("keep - split", "upper")
        ))
      }
      rule <- res$rule
      rule_text <- if (!is.null(rule) && nrow(rule) > 0L) {
        parts <- vapply(seq_len(nrow(rule)), function(i) {
          paste0(rule$Group[i], " ", rule$Strategy[i], " ",
                 rule$Lowest_raw_score[i])
        }, "")
        paste0(" Lowest raw score classified at or above the cut: ",
               paste(parts, collapse = ", "), ".")
      } else {
        ""
      }
      tab$setNote("what", paste0(
        "Shares of each group. At or above the cut: classified at or above ",
        "it by the ", if (identical(s$Cut_scale, "sum")) "raw score" else
          "WLE", ". False negative: latent value at or ",
        "above the cut, classified below. False positive: the reverse. ",
        "Rates for the classification rule these data give, from the split ",
        "model and each group's estimated latent distribution. 95% CI ",
        "(delta method) for keep minus split. It is zero when the two ",
        "strategies classify the same raw scores.", rule_text,
        if (has_cmp) paste0(" Compared groups are mixtures of the DIF ",
                            "groups, each person classified by their DIF ",
                            "group's rule.") else ""
      ))
    },

    .localLabel = function(q) {
      switch(q,
        "b where absolute b is largest (logits)" = "Largest (logits)",
        "b / SEM where its absolute value is largest" = "Largest (SEM units)",
        "b at the cut (logits)" = "At the cut (logits)",
        "b / SEM at the cut" = "At the cut (SEM units)",
        q
      )
    },

    .nClause = function(s, n_total, has_cmp) {
      groups <- paste0(s$Reference, " ", s[[paste0("n_", s$Reference)]],
                       ", ", s$Focal, " ", s[[paste0("n_", s$Focal)]])
      if (has_cmp) {
        groups <- paste0(groups, "; ", s$Compare_reference, " ",
                         s[[paste0("n_compare_", s$Compare_reference)]],
                         ", ", s$Compare_focal, " ",
                         s[[paste0("n_compare_", s$Compare_focal)]])
      }
      paste0("n = ", s$N, " of ", n_total, " respondents (", groups, ").",
             if (s$N < n_total) paste0(
               " Left out: respondents with missing responses or outside ",
               "the chosen groups.") else "")
    },

    .f2 = function(x) sub("^0\\.", ".", formatC(x, format = "f", digits = 2)),

    .localPlot = function(image, ggtheme, theme, ...) {
      state <- self$results$plotCache$state
      if (is.null(state)) return(FALSE)
      er2_draw_grob(state$grob)
    }
  )
)
