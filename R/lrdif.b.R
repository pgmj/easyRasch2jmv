#' @export
lrdifClass <- R6::R6Class(
  "lrdifClass",
  inherit = lrdifBase,
  private = list(

    # ---------------------------------------------------------------------
    # .init -- column titles and references that depend only on options
    # ---------------------------------------------------------------------
    .init = function() {
      correction <- self$options$correction
      anchor_refs <- if (self$options$anchor == "forward") {
        c("kopf2015a", "kopf2015b")
      } else {
        "strobl2021"
      }
      correction_ref <- switch(correction,
        fwer   = "hothorn2008",
        holm   = "holm1979",
        fdr_bh = "benjamini1995"
      )
      for (nm in c("itemTable", "thresholdTable", "spacingTable")) {
        table <- self$results[[nm]]
        table$getColumn("padj")$setTitle(padjusted_title(correction))
        table$setRefs(c(
          "easyRasch2jmv", "easyRasch2", "glas1995",
          if (nm != "spacingTable") anchor_refs,
          correction_ref
        ))
      }
    },

    # ---------------------------------------------------------------------
    # .run
    # ---------------------------------------------------------------------
    .run = function() {
      # Empty numeric cells would show as NaN in jamovi (er2_blank_na()).
      on.exit(er2_blank_na(self$results), add = TRUE)

      vars   <- self$options$vars
      difVar <- self$options$difVar
      if (length(vars) == 0L || is.null(difVar))
        return()
      if (length(vars) < 2L) {
        private$.groupMessage(paste0(
          "This analysis requires at least <b>2 items</b>. Select at ",
          "least 2 items."
        ))
        return()
      }

      levels_on <- c(
        item      = isTRUE(self$options$testItem),
        threshold = isTRUE(self$options$testThreshold),
        spacing   = isTRUE(self$options$testSpacing)
      )

      # 1. Items and the DIF variable. Respondents with missing responses
      # are kept: the CML fits use the items each person answered.
      data <- self$data
      df <- prepare_item_data(data, vars)
      dif_all <- droplevels(as.factor(data[[difVar]]))
      groups_all <- levels(dif_all)
      if (length(groups_all) < 2L) {
        private$.groupMessage(paste0(
          "The DIF variable <b>", difVar, "</b> has fewer than 2 groups ",
          "with data. DIF tests compare groups, so at least 2 are needed."
        ))
        return()
      }

      # 2. The two groups of the anchored tests. An unset or stale level
      # picker falls back to the first group (reference) and the first
      # other group (focal). Chosen before the data notes, since a
      # reference equal to the focal group hides the anchored tables.
      ref <- self$options$refLevel
      if (is.null(ref) || !nzchar(ref) || !ref %in% groups_all)
        ref <- groups_all[1L]
      focal_opt <- self$options$focalLevel
      same_group <- !is.null(focal_opt) && identical(focal_opt, ref)
      focal <- if (is.null(focal_opt) || !nzchar(focal_opt) ||
                     !focal_opt %in% groups_all || same_group) {
        setdiff(groups_all, ref)[1L]
      } else {
        focal_opt
      }

      # Data notes go on the first table that is shown.
      data_notes <- list(
        recode    = recode_note(data, vars),
        duplicate = duplicate_items_note(df)
      )
      keep <- !is.na(dif_all)
      sparse_msg <- sparse_note_grouped(df[keep, , drop = FALSE],
                                        dif_all[keep])
      if (!is.null(sparse_msg)) {
        data_notes$sparse <- paste0(
          sparse_msg, " Enable 'Response distribution by DIF group' (under ",
          "Plots) to inspect the counts."
        )
      }
      first_table <- if (any(levels_on) && !same_group) {
        self$results[[paste0(names(levels_on)[levels_on][1L], "Table")]]
      } else if (isTRUE(self$options$lrTest)) {
        self$results$lrTable
      }
      if (!is.null(first_table)) {
        for (nm in names(data_notes)) {
          if (!is.null(data_notes[[nm]]))
            first_table$setNote(nm, data_notes[[nm]])
        }
      }

      # The tile plot shows every group with data, and is drawn even when
      # a test fails below, since it is where such a failure is inspected.
      if (isTRUE(self$options$showTileplot)) {
        self$results$tileplot$setState(list(
          df  = df[keep, , drop = FALSE],
          dif = droplevels(dif_all[keep])
        ))
      }

      cache <- NULL
      if (any(levels_on) || isTRUE(self$options$showCriterion)) {
        if (same_group) {
          private$.groupMessage(paste0(
            "The reference and focal groups are both <b>", ref, "</b>. ",
            "Choose two different groups for the anchored tests."
          ))
          for (nm in c("itemTable", "thresholdTable", "spacingTable"))
            self$results[[nm]]$setVisible(FALSE)
        } else {
          others <- setdiff(groups_all, c(ref, focal))
          if (length(others) > 0L) {
            private$.groupMessage(paste0(
              "The anchored tests compare two groups: <b>", focal,
              "</b> with <b>", ref, "</b> (reference). Respondents in ",
              paste0("<b>", others, "</b>", collapse = ", "),
              " are left out. Choose the groups under the variable lists.",
              if (isTRUE(self$options$lrTest))
                " The likelihood-ratio test uses all groups." else ""
            ))
          }

          dif2 <- factor(
            ifelse(as.character(dif_all) %in% c(ref, focal),
                   as.character(dif_all), NA_character_),
            levels = c(ref, focal)
          )
          cache <- private$.anchoredResults(df, dif2, ref,
                                            names(levels_on)[levels_on])
          n_info <- list(
            n_missing = sum(is.na(dif_all)),
            n_other   = sum(as.character(dif_all) %in% others),
            others    = others
          )
          for (lv in names(levels_on)[levels_on]) {
            private$.fillAnchored(lv, cache$res[[lv]], ref, focal, n_info)
          }
          private$.setPlotStates(df, dif2, ref, cache, levels_on)
        }
      }

      # 3. Andersen's LR test across all groups.
      if (isTRUE(self$options$lrTest)) {
        private$.fillLR(df, dif_all)
      }
    },

    # ---------------------------------------------------------------------
    # Package results for the ticked levels, cached in the hidden difCache
    # element so that sorting, the SE columns and the plot options do not
    # refit. A cached entry is used only when the options and data that
    # the fits depend on are unchanged.
    # ---------------------------------------------------------------------
    .anchoredResults = function(df, dif2, ref, levels_needed) {
      sig <- list(
        anchor     = self$options$anchor,
        correction = self$options$correction,
        seed       = as.integer(self$options$seed),
        reference  = ref
      )
      keys <- list(df = df, dif = dif2)
      cache <- self$results$difCache$state
      if (is.null(cache) || !identical(cache$sig, sig) ||
            !identical(cache$keys, keys)) {
        cache <- list(sig = sig, keys = keys, res = list())
      }
      changed <- FALSE
      for (lv in levels_needed) {
        if (is.null(cache$res[[lv]])) {
          cache$res[[lv]] <- private$.runAnchor(df, dif2, ref, lv)
          changed <- TRUE
        }
      }
      if (changed) self$results$difCache$setState(cache)
      cache
    },

    # One RMdifAnchor() call. Errors are returned, not thrown, so that the
    # other tables and the tile plot still appear. Package messages are not
    # shown: the module reports the dropped rows itself, and restates the
    # note on inclusion close to .5 without the R argument names.
    .runAnchor = function(df, dif2, ref, level) {
      tryCatch({
        out <- quiet_keep_messages(
          easyRasch2::RMdifAnchor(
            df,
            dif_var    = dif2,
            anchor     = self$options$anchor,
            level      = level,
            correction = self$options$correction,
            reference  = ref,
            seed       = as.integer(self$options$seed),
            output     = "list"
          ),
          pattern = "^$"
        )
        list(table = out$value$table, settings = out$value$settings,
             error = NULL)
      }, error = function(e) {
        list(error = conditionMessage(e))
      })
    },

    # ---------------------------------------------------------------------
    # Fill one anchored table (item, threshold or spacing level)
    # ---------------------------------------------------------------------
    .fillAnchored = function(level, r, ref, focal, n_info) {
      table <- self$results[[paste0(level, "Table")]]
      if (!is.null(r$error)) {
        table$setError(private$.errorText(r$error))
        return(invisible(NULL))
      }
      tab <- r$table
      st  <- r$settings
      if (isTRUE(self$options$sortByDIF)) {
        key <- if (level == "spacing") -tab$Chisq else -abs(tab$DIF)
        tab <- tab[order(key, na.last = TRUE), , drop = FALSE]
      }

      for (i in seq_len(nrow(tab))) {
        flag <- if (isTRUE(tab$Flagged[i])) "beyond cutoff" else ""
        vals <- if (level == "spacing") {
          list(
            item           = tab$Item[i],
            chisq          = tab$Chisq[i],
            df             = tab$df[i],
            p              = tab$p[i],
            padj           = tab$padj[i],
            flagged        = flag,
            maxSpacingDiff = tab$MaxSpacingDiff[i]
          )
        } else {
          v <- list(
            item       = tab$Item[i],
            dif        = tab$DIF[i],
            se         = tab$SE[i],
            lower      = tab$lower[i],
            upper      = tab$upper[i],
            z          = tab$z[i],
            p          = tab$p[i],
            padj       = tab$padj[i],
            flagged    = flag,
            anchorRole = if (!isTRUE(tab$Anchor[i])) {
              ""
            } else if (is.na(tab$DIF[i])) {
              "anchor, not tested"
            } else {
              "anchor"
            },
            inclusion  = if ("Inclusion" %in% names(tab))
              tab$Inclusion[i] else NA_real_
          )
          if (level == "threshold") v$threshold <- tab$Threshold[i]
          v
        }
        table$addRow(rowKey = i, values = vals)
      }

      # Footnotes
      if (level == "spacing") {
        table$setNote("what", paste0(
          "Joint Wald test per item of the differences in the distances ",
          "between adjacent thresholds, ", focal, " minus ", ref,
          " (reference). The distances need no anchor. Items with one ",
          "threshold have no spacing to test. Largest spacing difference: ",
          "the largest absolute difference in one distance, in logits."
        ))
      } else {
        table$setNote("what", paste0(
          "DIF = ", if (level == "threshold") "threshold" else "item",
          " location in ", focal, " minus ", ref, " (reference), in ",
          "logits, after the two groups' scales are linked through the ",
          "anchor items. The anchored tests assume that most items are ",
          "free of DIF."
        ))
        table$setNote("anchor", private$.anchorSentence(st, tab))
        near <- private$.nearSentence(r$table)
        if (!is.null(near)) table$setNote("near", near)
      }
      table$setNote("flag", paste0(
        "Flagged 'beyond cutoff' when the adjusted p-value < .05 (",
        private$.correctionPhrase(level), " over the ",
        if (level == "threshold") "thresholds" else "items",
        " in this table).",
        if (level != "spacing")
          " The 95% confidence intervals are not corrected." else ""
      ))
      table$setNote("n", private$.sampleSentence(st, ref, focal, n_info))
      invisible(NULL)
    },

    .anchorSentence = function(st, tab) {
      items <- st$Anchor_items
      if (self$options$anchor == "forward") {
        paste0(
          "Anchor: iterative forward method (MTT), the items in the anchor ",
          "under at least half of ", st$N_seeds, " tie-break orderings: ",
          items, ". Inclusion = share of the orderings whose anchor ",
          "contains the item."
        )
      } else {
        untested <- !is.na(st$Untested) &&
          any(is.na(tab$DIF[tab$Item == st$Untested]))
        paste0(
          "Anchor: Gini anchor point, item ", items, ".",
          if (untested)
            " Its location fixes the scale, so it is not tested." else ""
        )
      }
    },

    # Same rule as RMdifAnchor()'s message: forward anchor, inclusion
    # strictly between .4 and .6.
    .nearSentence = function(tab) {
      if (!"Inclusion" %in% names(tab)) return(NULL)
      inc <- tab$Inclusion[!duplicated(tab$Item)]
      items <- unique(tab$Item)[inc > 0.4 & inc < 0.6]
      if (length(items) == 0L) return(NULL)
      one <- length(items) == 1L
      paste0(
        "Inclusion is between .4 and .6 for ", paste(items, collapse = ", "),
        ". ", if (one) "This item is" else "These items are",
        " in the anchor under about half of the tie-break orderings, so ",
        "the anchor and some flags can depend on how ties are broken. ",
        "Compare with the Gini anchor point, or rerun with another random ",
        "seed."
      )
    },

    .correctionPhrase = function(level) {
      switch(self$options$correction,
        fwer   = paste0("single-step familywise correction, ",
                        if (level == "spacing") "min-p" else "max-|z|"),
        holm   = "Holm familywise correction",
        fdr_bh = "Benjamini-Hochberg false discovery rate correction"
      )
    },

    .sampleSentence = function(st, ref, focal, n_info) {
      n_ref   <- st[[paste0("n_", ref)]]
      n_focal <- st[[paste0("n_", focal)]]
      # N_excluded counts rows outside the two groups as missing groups,
      # since the module sets them to NA before the call.
      n_noresp <- st$N_excluded - n_info$n_missing - n_info$n_other
      left_out <- c(
        if (n_info$n_missing > 0L)
          paste0(n_info$n_missing, " with a missing group"),
        if (n_info$n_other > 0L)
          paste0(n_info$n_other, " in other groups"),
        if (n_noresp > 0L)
          paste0(n_noresp, " without item responses")
      )
      paste0(
        "n = ", st$N, " respondents (", ref, ": ", n_ref, ", ", focal, ": ",
        n_focal, ").",
        if (length(left_out) > 0L)
          paste0(" Left out: ", paste(left_out, collapse = ", "), ".")
        else "",
        if (st$N_incomplete > 0L)
          paste0(" ", st$N_incomplete, " respondents with missing ",
                 "responses are kept, since CML uses the items they ",
                 "answered.")
        else ""
      )
    },

    # ---------------------------------------------------------------------
    # Plot states. A plot gets state only when its level ran without error.
    # Each figure is built here and stored as a grob (.storePlot()), so the
    # render functions only draw it: jamovi calls them on every resize and
    # export, and RMdifAnchor() takes about a second per figure.
    # ---------------------------------------------------------------------
    .setPlotStates = function(df, dif2, ref, cache, levels_on) {
      ok <- function(lv) {
        !is.null(cache$res[[lv]]) && is.null(cache$res[[lv]]$error)
      }
      st <- list(df = df, dif = dif2, ref = ref)
      n_items <- ncol(df)
      if (isTRUE(self$options$showDiffPlot)) {
        if (levels_on[["item"]] && ok("item")) {
          self$results$itemPlot$setSize(600, max(400, 180 + 35 * n_items))
          private$.storePlot(self$results$itemPlot, st, "item",
                             "differences")
        }
        if (levels_on[["threshold"]] && ok("threshold")) {
          n_rows <- nrow(cache$res$threshold$table)
          self$results$thresholdPlot$setSize(
            600, max(500, 200 + 18 * n_rows))
          private$.storePlot(self$results$thresholdPlot, st, "threshold",
                             "differences")
        }
        if (levels_on[["spacing"]] && ok("spacing")) {
          n_rows <- sum(cache$res$spacing$table$df)
          self$results$spacingPlot$setSize(
            600, max(500, 200 + 26 * n_rows))
          private$.storePlot(self$results$spacingPlot, st, "spacing",
                             "differences")
        }
      }
      if (isTRUE(self$options$showSpacingGroups) && levels_on[["spacing"]] &&
            ok("spacing")) {
        n_rows <- sum(cache$res$spacing$table$df)
        self$results$spacingGroupsPlot$setSize(
          600, max(550, 200 + 30 * n_rows))
        private$.storePlot(self$results$spacingGroupsPlot, st, "spacing",
                           "groups")
      }
      if (isTRUE(self$options$showCriterion)) {
        # The criterion plot shows the item-level anchor search only, so
        # only a failure at that level blocks it.
        if (is.null(cache$res$item$error))
          private$.storePlot(self$results$criterionPlot, st, "item",
                             "criterion")
      }
    },

    # Build one figure and store it with the data it was drawn from. The
    # plots' clearWith covers the anchor, correction and seed, so a state
    # that survives a rerun with the same data, DIF variable and groups is
    # still current and is kept. A failure leaves the plot without state,
    # as a failure at render time used to leave it empty.
    .storePlot = function(image, st, level, plot_type) {
      old <- image$state
      if (!is.null(old) && !is.null(old$grob) &&
          identical(old$df, st$df) && identical(old$dif, st$dif) &&
          identical(old$ref, st$ref))
        return(invisible(NULL))
      grob <- tryCatch({
        p <- suppressWarnings(suppressMessages(
          easyRasch2::RMdifAnchor(
            st$df,
            dif_var    = st$dif,
            anchor     = self$options$anchor,
            level      = level,
            correction = self$options$correction,
            reference  = st$ref,
            seed       = as.integer(self$options$seed),
            output     = "ggplot",
            plot_type  = plot_type
          )
        ))
        er2_plot_grob(p, width_px = image$width)
      }, error = function(e) NULL)
      if (!is.null(grob))
        image$setState(c(st, list(grob = grob)))
      invisible(NULL)
    },

    .anchorPlot = function(image) {
      if (is.null(image$state) || is.null(image$state$grob)) return(FALSE)
      er2_draw_grob(image$state$grob)
    },

    .itemPlot = function(image, ggtheme, theme, ...) {
      private$.anchorPlot(image)
    },
    .thresholdPlot = function(image, ggtheme, theme, ...) {
      private$.anchorPlot(image)
    },
    .spacingPlot = function(image, ggtheme, theme, ...) {
      private$.anchorPlot(image)
    },
    .spacingGroupsPlot = function(image, ggtheme, theme, ...) {
      private$.anchorPlot(image)
    },
    .criterionPlot = function(image, ggtheme, theme, ...) {
      private$.anchorPlot(image)
    },

    # ---------------------------------------------------------------------
    # Andersen's LR test over all groups of the DIF variable
    # ---------------------------------------------------------------------
    .fillLR = function(df, dif_all) {
      table <- self$results$lrTable
      res <- tryCatch(
        quiet_keep_messages(
          easyRasch2::RMdifLR(df, dif_var = dif_all, output = "dataframe"),
          pattern = "^$"
        )$value,
        error = function(e) e
      )
      if (inherits(res, "error")) {
        table$setError(private$.errorText(conditionMessage(res)))
        return(invisible(NULL))
      }
      table$setRow(rowNo = 1, values = list(
        chisq  = res$Chisq,
        df     = res$df,
        p      = res$p,
        nTotal = res$N,
        groups = res$Groups
      ))
      # Group names from the result, not from dif_all: RMdifLR() drops
      # respondents without item responses and then any group left empty.
      groups <- sub("^n_", "", grep("^n_", names(res), value = TRUE))
      n_g <- vapply(groups, function(g) as.numeric(res[[paste0("n_", g)]]),
                    numeric(1L))
      n_missing <- sum(is.na(dif_all))
      n_noresp  <- res$N_excluded - n_missing
      table$setNote("what", paste0(
        "Tests whether the item parameters are the same in all groups, ",
        "apart from a shift common to all items, so it needs no anchor. ",
        "It does not say which items differ. A non-significant result ",
        "does not show that there is no DIF, and in large samples the ",
        "test rejects for DIF of any size."
      ))
      table$setNote("n", paste0(
        if (res$Model == "PCM") "Partial credit model" else "Rasch model",
        ", CML. Groups: ",
        paste0(groups, " (n = ", n_g, ")", collapse = ", "), ".",
        if (n_missing > 0L)
          paste0(" Left out: ", n_missing, " with a missing group",
                 if (n_noresp > 0L)
                   paste0(", ", n_noresp, " without item responses")
                 else "", ".")
        else if (n_noresp > 0L)
          paste0(" Left out: ", n_noresp, " without item responses.")
        else "",
        if (res$N_incomplete > 0L)
          paste0(" ", res$N_incomplete, " respondents with missing ",
                 "responses are kept.")
        else ""
      ))
      invisible(NULL)
    },

    # Package errors name R functions and arguments. Restate those parts
    # in terms of this analysis, and point to the tile plot when the
    # problem is in the response counts.
    .errorText = function(msg) {
      msg <- gsub("RMplotTile(data, group = dif_var) shows the counts.", "",
                  msg, fixed = TRUE)
      msg <- gsub("inspect the counts with RMplotTile(data, group = dif_var)",
                  "inspect the counts", msg, fixed = TRUE)
      msg <- gsub("Use level = \"item\".", "Use the item-location test.",
                  msg, fixed = TRUE)
      msg <- trimws(gsub("\\s+", " ", msg))
      if (grepl("categor|CML estimation failed|sparse", msg)) {
        msg <- paste0(
          msg, " Enable 'Response distribution by DIF group' (under ",
          "Plots) to inspect the response counts per group."
        )
      }
      msg
    },

    .groupMessage = function(html) {
      self$results$groupNote$setContent(paste0("<p>", html, "</p>"))
    },

    # ---------------------------------------------------------------------
    # Response distribution by DIF group, drawn by easyRasch2::RMplotTile()
    # ---------------------------------------------------------------------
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
      p <- er2_bump_text(p, width_px = image$width)

      print(p)
      TRUE
    }
  )
)
