#' @export
catfitClass <- R6::R6Class(
  "catfitClass",
  inherit = catfitBase,
  private = list(

    # ---------------------------------------------------------------------
    # .init: the step p-value columns depend on the number of response
    # categories, so they are added here from the data. Image sizes follow
    # the number of items (one row of panels per item), and the group
    # plots exist only with a group variable.
    # ---------------------------------------------------------------------
    .init = function() {
      table <- self$results$catfitTable
      table$getColumn("pAdjusted")$setTitle(
        padjusted_title(self$options$correction)
      )

      vars <- self$options$vars
      if (length(vars) > 0L) {
        m <- private$.nEvents(vars)
        for (k in seq_len(m)) {
          table$addColumn(
            name = paste0("p", k), index = 1L + k,
            title = paste0("≥ ", k), superTitle = "Step p-value",
            type = "number", format = "zto,pvalue"
          )
        }

        h <- 140L * length(vars) + 300L
        for (nm in c("calPlot", "adjPlot", "restPlot", "calGroupPlot",
                     "adjGroupPlot"))
          self$results[[nm]]$setSize(private$.plotWidth("calibration"), h)
        for (nm in c("resPlot", "resGroupPlot"))
          self$results[[nm]]$setSize(private$.plotWidth("residuals"), h)
      }

      if (is.null(self$options$groupVar)) {
        for (nm in c("calGroupPlot", "adjGroupPlot", "resGroupPlot"))
          self$results[[nm]]$setVisible(FALSE)
      }
    },

    # ---------------------------------------------------------------------
    # .run
    # ---------------------------------------------------------------------
    .run = function() {
      # Empty numeric cells would show as NaN in jamovi (er2_blank_na()).
      on.exit(er2_blank_na(self$results), add = TRUE)

      vars <- self$options$vars
      if (is.null(vars) || length(vars) == 0L)
        return()
      if (length(vars) < 2L) {
        self$results$catfitNote$setContent(paste0(
          "<p>This analysis requires at least <b>2 items</b>. The test ",
          "conditions on the total score over the items. Select at least ",
          "2 items.</p>"
        ))
        return()
      }

      data <- self$data
      df <- prepare_item_data(data, vars)
      df <- as.data.frame(
        matrix(as.numeric(as.matrix(df)), nrow = nrow(df), ncol = ncol(df),
               dimnames = list(NULL, names(df)))
      )

      table <- self$results$catfitTable
      sparse_msg <- sparse_note(df)
      if (!is.null(sparse_msg)) table$setNote("sparse", sparse_msg)
      recode_msg <- recode_note(data, vars)
      if (!is.null(recode_msg)) table$setNote("recode", recode_msg)
      dup_msg <- duplicate_items_note(df)
      if (!is.null(dup_msg)) table$setNote("duplicate", dup_msg)

      if (sum(stats::complete.cases(df)) == 0L)
        stop("No complete cases found in the data. The category fit test ",
             "uses respondents with responses to all selected items.")

      tryCatch({
        res <- private$.fitCached(df)
        private$.fillTable(res, vars)
        private$.fillNote(res, df)
        private$.runGroups(df, data)
      }, error = function(e) {
        stop(paste("Error in category fit analysis:", conditionMessage(e)))
      })
    },

    # ---------------------------------------------------------------------
    # The test and every plot built from it, cached. RMitemCatFit() with
    # output = "list" keeps its simulations (about 3 MB), too much for the
    # saved analysis, so the table and the built plots are stored instead.
    # All four plots are built on the cold path (about a second on top of
    # the simulation), so ticking a plot never reruns the simulation.
    # ---------------------------------------------------------------------
    # Canvas width per plot type, used for the image size and for the
    # caption width of the stored grobs (built before any render).
    .plotWidth = function(type) {
      if (identical(type, "residuals")) 750L else 650L
    },

    .fitCached = function(df) {
      sig <- list(
        iterations = self$options$iterations,
        seed       = as.integer(self$options$seed),
        correction = self$options$correction,
        grouping   = self$options$grouping,
        intervals  = self$options$classIntervals
      )
      cache <- self$results$catfitCache
      cached <- cache$state
      if (!is.null(cached) && identical(cached$sig, sig) &&
          identical(cached$df, df))
        return(cached)

      fit <- suppressWarnings(suppressMessages(
        easyRasch2::RMitemCatFit(
          df,
          iterations = self$options$iterations,
          correction = self$options$correction,
          parallel   = FALSE,
          seed       = as.integer(self$options$seed),
          output     = "list"
        )
      ))
      plot_of <- function(type, ...) {
        er2_plot_grob(suppressWarnings(suppressMessages(
          easyRasch2::RMitemCatFitPlot(df, type = type, fit = fit, ...)
        )), size = 17, width_px = private$.plotWidth(type))
      }
      res <- list(
        sig             = sig,
        df              = df,
        table           = fit$table,
        iterations_used = fit$iterations_used,
        n_used          = fit$n_used,
        n_total         = fit$n_total,
        grobs = list(
          calibration = plot_of("calibration"),
          adjacent    = plot_of("adjacent"),
          restscore   = plot_of("restscore"),
          residuals   = plot_of("residuals",
                                grouping = self$options$grouping,
                                class_intervals = self$options$classIntervals)
        )
      )
      cache$setState(res)
      res
    },

    # ---------------------------------------------------------------------
    # One row per item: step p-values, item p, corrected item p, flag.
    # ---------------------------------------------------------------------
    .fillTable = function(res, vars) {
      table <- self$results$catfitTable
      tb <- res$table
      step_cols <- grep("^p_[0-9]+$", names(tb), value = TRUE)
      for (i in seq_len(nrow(tb))) {
        vals <- list(
          item      = as.character(tb$item[i]),
          pItem     = tb$p[i],
          pAdjusted = tb$padj[i],
          flagged   = if (isTRUE(tb$padj[i] < 0.05)) "misfit" else ""
        )
        for (sc in step_cols) {
          k <- sub("^p_", "", sc)
          if (paste0("p", k) %in% names(table$columns))
            vals[[paste0("p", k)]] <- tb[[sc]][i]
        }
        table$setRow(rowNo = i, values = vals)
      }

      table$setNote("n", paste0(
        "n = ", res$n_used, " of ", res$n_total, " respondents: complete ",
        "cases, without the lowest and highest possible total score, ",
        "since their responses are fixed by the score."
      ))
      table$setNote("steps", paste0(
        "Step p-value: for each step, a response in category k or higher ",
        "(≥ k), uncorrected. It shows which step departs and is not ",
        "the test of the item."
      ))
      table$setNote("pvalues", paste0(
        "Item p-value: the test of the item, from ", res$iterations_used,
        " datasets simulated given the total scores, with the item ",
        "parameters re-estimated in each. Adj. p-value: corrected across ",
        "the ", nrow(tb), " items using ",
        correction_label(self$options$correction), ". Flagged: adjusted ",
        "p-value < 0.05."
      ))
    },

    # ---------------------------------------------------------------------
    # The note below the table: what a flag means, the iteration caveat
    # and, for dichotomous items, what the test is then about.
    # ---------------------------------------------------------------------
    .fillNote = function(res, df) {
      dich <- all(vapply(df, function(x) max(x, na.rm = TRUE) <= 1, logical(1)))
      self$results$catfitNote$setContent(paste0(
        "<p>The test compares each item's category probabilities given the ",
        "total score with the partial credit model. A flag is not specific ",
        "to the categories: an item that underfits as a whole can be ",
        "flagged too. Read a flag together with Conditional Item Infit. On ",
        "an item that fits, a flag points to the categories. On an ",
        "underfitting item, a single departing step points to the ",
        "categories, and several departing steps to the item as a whole.",
        if (dich) paste0(
          " With dichotomous items there is one step per item, so the test ",
          "checks the fit of each item as a whole."
        ),
        iteration_attrition_note(res$iterations_used,
                                 self$options$iterations),
        pvalue_iteration_caveat(res$iterations_used,
                                correction   = self$options$correction,
                                count_stated = FALSE),
        " Results are identical to easyRasch2::RMitemCatFit() with the ",
        "same seed and iterations.</p>"
      ))
    },

    # ---------------------------------------------------------------------
    # Group plots, on their own cache: they come from permutations of the
    # group labels within total scores, not from the simulation, and do not
    # depend on the iterations or the correction.
    # ---------------------------------------------------------------------
    .runGroups = function(df, data) {
      gv <- self$options$groupVar
      if (is.null(gv)) {
        # catfitTable is not cleared by groupVar, so a note from a run
        # with a group variable would otherwise stay.
        self$results$catfitTable$setNote("groups", NULL)
        return()
      }
      grp <- droplevels(as.factor(data[[gv]]))
      if (nlevels(grp) < 2L || nlevels(grp) > 4L) {
        for (nm in c("calGroupPlot", "adjGroupPlot", "resGroupPlot"))
          self$results[[nm]]$setVisible(FALSE)
        self$results$catfitTable$setNote("groups", paste0(
          "The group plots need 2 to 4 groups, and '", gv, "' has ",
          nlevels(grp), ". They are not shown."
        ))
        return()
      }

      sig <- list(
        seed      = as.integer(self$options$seed),
        grouping  = self$options$grouping,
        intervals = self$options$classIntervals
      )
      cache <- self$results$groupCache
      cached <- cache$state
      if (is.null(cached) || !identical(cached$sig, sig) ||
          !identical(cached$df, df) || !identical(cached$grp, grp)) {
        # The group legend and the respondent-size legend are stacked, not
        # side by side, since together they are wider than the canvas at
        # module text size, with the groups first in every plot. If the
        # group legend alone is still too wide (long labels, four groups),
        # it wraps onto two rows. The residual plot keys the groups by fill
        # only and has no size legend: its colour scale has no legend, and
        # a colour guide here would bring one back.
        plot_of <- function(type, ...) {
          w <- private$.plotWidth(type)
          p <- suppressWarnings(suppressMessages(
            easyRasch2::RMitemCatFitPlot(df, type = type, dif_var = grp,
                                         seed = as.integer(self$options$seed),
                                         parallel = FALSE, ...)
          )) + ggplot2::theme(legend.box = "vertical")
          group_aes <- if (identical(type, "residuals")) "fill"
                       else c("colour", "fill", "linetype", "shape")
          with_guides <- function(nrow) {
            gd <- stats::setNames(
              rep(list(ggplot2::guide_legend(order = 1L, nrow = nrow)),
                  length(group_aes)), group_aes)
            if (!identical(type, "residuals"))
              gd$size <- ggplot2::guide_legend(order = 2L)
            p + do.call(ggplot2::guides, gd)
          }
          g <- er2_plot_grob(with_guides(NULL), size = 17, width_px = w)
          if (er2_legend_width_px(g) > 0.95 * w)
            g <- er2_plot_grob(with_guides(2L), size = 17, width_px = w)
          g
        }
        cached <- list(
          sig = sig, df = df, grp = grp,
          grobs = list(
            calibration = plot_of("calibration"),
            adjacent    = plot_of("adjacent"),
            residuals   = plot_of("residuals",
                                  grouping = self$options$grouping,
                                  class_intervals = self$options$classIntervals)
          )
        )
        cache$setState(cached)
      }

      n_missing <- sum(is.na(grp))
      self$results$catfitTable$setNote("groups", paste0(
        "Group plots by '", gv, "' (", paste(levels(grp), collapse = ", "),
        "): each group's curves against predictions from one fit to all ",
        "respondents, with a simultaneous 95% consistency band from ",
        "permuting the group labels within total scores. Curves that ",
        "separate between groups point to differential item functioning. ",
        "No test is made. The rest-score plot has no group version.",
        if (n_missing > 0L)
          paste0(" ", n_missing, " row(s) with a missing group are left out ",
                 "of the group plots.")
      ))
    },

    # ---------------------------------------------------------------------
    # Number of steps of the item with the most categories, for the step
    # p-value columns. 0 when the data cannot be read yet; .run() then
    # reports the problem.
    # ---------------------------------------------------------------------
    .nEvents = function(vars) {
      df <- try(prepare_item_data(self$data, vars), silent = TRUE)
      if (inherits(df, "try-error") || nrow(df) == 0L) return(0L)
      m <- suppressWarnings(max(as.matrix(df), na.rm = TRUE))
      if (is.finite(m)) as.integer(m) else 0L
    },

    # ---------------------------------------------------------------------
    # Render functions: each draws its stored grob, see er2_plot_grob().
    # ---------------------------------------------------------------------
    .calPlot = function(image, ...) {
      er2_draw_grob(self$results$catfitCache$state$grobs$calibration)
    },
    .adjPlot = function(image, ...) {
      er2_draw_grob(self$results$catfitCache$state$grobs$adjacent)
    },
    .restPlot = function(image, ...) {
      er2_draw_grob(self$results$catfitCache$state$grobs$restscore)
    },
    .resPlot = function(image, ...) {
      er2_draw_grob(self$results$catfitCache$state$grobs$residuals)
    },
    .calGroupPlot = function(image, ...) {
      er2_draw_grob(self$results$groupCache$state$grobs$calibration)
    },
    .adjGroupPlot = function(image, ...) {
      er2_draw_grob(self$results$groupCache$state$grobs$adjacent)
    },
    .resGroupPlot = function(image, ...) {
      er2_draw_grob(self$results$groupCache$state$grobs$residuals)
    }
  )
)
