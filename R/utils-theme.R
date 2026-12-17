# Internal theme helpers shared across easyRasch2jmv plotting backends.
# Mirrors the helpers in the easyRasch2 R package so jamovi-rendered
# plots look the same as the R-package plots.

#' Standard easyRasch2jmv axis-title margins
#'
#' Adds a little breathing room around the x and y axis titles. Apply
#' to any ggplot via `p + er2_axis_margins()`.
#'
#' @return A `ggplot2::theme()` object.
#' @noRd
er2_axis_margins <- function() {
  ggplot2::theme(
    axis.title.x = ggplot2::element_text(margin = ggplot2::margin(t = 12)),
    axis.title.y = ggplot2::element_text(margin = ggplot2::margin(r = 12))
  )
}

#' Left-aligned plot.caption theme element
#'
#' Returns a `ggplot2::theme()` setting `plot.caption` to render
#' left-aligned at `er2_caption_size()`. Pair with
#' \code{\link{er2_caption}} when building the caption text so it
#' starts with a "Note. " prefix and wraps at a reasonable line width.
#'
#' @return A `ggplot2::theme()` object.
#' @noRd
er2_plot_caption <- function() {
  ggplot2::theme(plot.caption = er2_caption_element())
}

#' Caption text size, in points
#'
#' One place, so module-drawn captions and the captions on package-drawn
#' figures come out the same size. Raised in 3.2.0 for readability on
#' jamovi's fixed-size canvases: module-drawn captions were 10 pt and
#' package-drawn ones 9 pt, and both are now 10.5.
#'
#' @return Numeric scalar.
#' @noRd
er2_caption_size <- function() 10.5

#' Caption theme element, matching the class easyRasch2 uses
#'
#' ggplot2 refuses to merge two theme elements of different classes, so a
#' caption element handed to a package-drawn figure has to be the same class
#' as the one already there. easyRasch2 uses `ggtext::element_markdown()` when
#' `ggtext` is installed, so that its italic "*Note.*" prefix can sit beside
#' roman body text, and a plain `element_text()` otherwise. This follows the
#' same test, which is why `ggtext` is declared in `Imports:`: without it in
#' the bundle the two would disagree and the size change would not apply.
#'
#' @return A ggplot2 theme element.
#' @noRd
er2_caption_element <- function() {
  if (requireNamespace("ggtext", quietly = TRUE)) {
    ggtext::element_markdown(hjust = 0, size = er2_caption_size())
  } else {
    ggplot2::element_text(hjust = 0, size = er2_caption_size())
  }
}

#' "Note." caption-text prefix with line wrapping
#'
#' Build a plot caption with the standard "Note." prefix and wrap it at
#' `width` characters so long captions don't run off the right edge of the
#' plot. Mirrors easyRasch2's own `er2_caption()`, so module-drawn and
#' package-drawn captions look the same.
#'
#' Lines are joined with `"  \n"`, a CommonMark hard line break. The
#' caption element is `ggtext::element_markdown()` when ggtext is installed
#' (see `er2_caption_element()`), and markdown renders a bare `"\n"` as a
#' space, so before module 4.0.0 every module-drawn caption came out as one
#' line running off the canvas. `element_text()` also breaks on the `"\n"`
#' and shows the two trailing spaces as nothing.
#'
#' A `"\n"` in `text` marks an intended break (between sentences about
#' different things) and is kept: each such line is wrapped on its own.
#' The prefix is italic "*Note.*" under markdown, and the body is wrapped
#' at `width` minus the prefix, as in the package.
#'
#' @param text Character. The caption body text (everything after the
#'   prefix).
#' @param width Integer. Maximum characters per line, prefix included;
#'   passed to [strwrap()]. Default `90`.
#' @return A character string ready to pass to
#'   `ggplot2::labs(caption = ...)`.
#' @noRd
er2_caption <- function(text, width = 90L) {
  markdown <- requireNamespace("ggtext", quietly = TRUE)
  prefix <- if (markdown) "*Note.* " else "Note. "
  # As in the package: the body is wrapped at the width minus the prefix,
  # and the prefix goes in front of the first line.
  body_width <- max(20L, width - nchar(prefix))
  paragraphs <- strsplit(text, "\n", perl = TRUE)[[1]]
  lines <- unlist(lapply(paragraphs, function(p) {
    p <- trimws(p)
    if (!nzchar(p)) character(0) else strwrap(p, width = body_width)
  }))
  if (length(lines) == 0L) return(trimws(prefix))
  lines[1L] <- paste0(prefix, lines[1L])
  paste(lines, collapse = "  \n")
}

#' Caption line width, in characters, for a canvas width
#'
#' Captions wrap at about 80% of the canvas width (decided 2026-12-15).
#' easyRasch2 wraps at a fixed 90 characters, which left a wide empty strip
#' beside the captions on the module's wider canvases. At the module's
#' caption size (10.5 pt, `er2_caption_size()`) a character is about 4.6 px
#' wide, so a 500 px canvas gives 86 characters (about the old 90) and a
#' 650 px canvas 113.
#'
#' @param width_px Canvas width in pixels, as in the `.r.yaml` `width:` or
#'   `image$width` in a render function.
#' @return Integer number of characters, at least 60.
#' @noRd
er2_caption_chars <- function(width_px) {
  max(60L, as.integer(floor(0.8 * width_px / 4.6)))
}

#' Re-wrap a package-drawn caption to the canvas width
#'
#' easyRasch2 wraps its captions at 90 characters and marks no intended
#' line breaks, so the caption can be unwrapped and wrapped again with
#' `er2_caption()` at `er2_caption_chars(width_px)`. Works on a ggplot and
#' on a patchwork.
#'
#' @param p A `ggplot` or `patchwork` object.
#' @param width_px Canvas width in pixels, or `NULL` to leave the caption.
#' @return The plot with the re-wrapped caption.
#' @noRd
er2_rewrap_caption <- function(p, width_px = NULL) {
  if (is.null(width_px)) return(p)
  rewrap <- function(cap) {
    if (is.null(cap) || !is.character(cap) || !nzchar(cap)) return(cap)
    body <- sub("^(\\*Note\\.\\*|Note\\.)\\s*", "", cap)
    body <- gsub("\\s*\n\\s*", " ", body)
    er2_caption(body, width = er2_caption_chars(width_px))
  }
  # A patchwork holds its caption either in plot_annotation() (Conditional
  # ICC) or on its last panel (Targeting), which `+ labs()` reaches.
  if (inherits(p, "patchwork")) {
    cap <- p$patches$annotation$caption
    if (length(cap) == 1L && is.character(cap)) {
      p$patches$annotation$caption <- rewrap(cap)
      return(p)
    }
    cap <- p$labels$caption
  } else {
    cap <- tryCatch(ggplot2::get_labs(p)$caption,
                    error = function(e) p$labels$caption)
  }
  if (length(cap) != 1L || !is.character(cap)) return(p)
  p + ggplot2::labs(caption = rewrap(cap))
}

#' Enlarge text on a package-drawn plot to the module's base size
#'
#' Plots returned by easyRasch2 use the package's default text sizes
#' (ggplot2 base size 11-13), which are too small on jamovi's fixed-size
#' canvases; module-drawn plots use base size 15. This bumps the theme's
#' root `text` element additively, so every rel()-sized element (axis
#' text, titles, strips, legends) scales along while each plot's own
#' specific theme settings -- rotated axis labels, blanked grids, the
#' 10 pt caption from `er2_plot_caption()` -- survive untouched.
#' patchwork objects get the theme applied to every panel via `&`.
#'
#' The caption is the exception: package figures set `plot.caption` to their
#' own absolute size, which an additive bump to the root `text` element does
#' not reach, so it is restated here at `er2_caption_size()`. Without that a
#' package-drawn figure and a module-drawn one would disagree about caption
#' size on the same results panel.
#'
#' @param p A `ggplot` or `patchwork` object.
#' Size rule (decided 2026-12-15): base 15 for every plot, which raises
#' easyRasch2's base 11 (axis text 8.8 to 12 pt). Plots with a grid of many
#' small panels (Conditional ICC, Category Fit) use 17. Conditional ICC
#' also enlarges its points and error bars with `er2_scale_layers()`.
#' Module-drawn plots follow the same rule with `theme_*(base_size = 15)`.
#' Captions are 10.5 pt everywhere (`er2_caption_size()`) and wrap to the
#' canvas (`er2_caption_chars()`).
#'
#' @param size Base text size in points. Default 15, 17 for dense panel
#'   grids.
#' @param width_px Canvas width in pixels. When given, the caption is
#'   re-wrapped to it, see `er2_rewrap_caption()`.
#' @return The re-themed plot object.
#' @noRd
er2_bump_text <- function(p, size = 15, width_px = NULL) {
  p <- er2_rewrap_caption(p, width_px)
  th <- ggplot2::theme(
    text = ggplot2::element_text(size = size),
    plot.caption = er2_caption_element()
  )
  if (inherits(p, "patchwork")) {
    # Panels that deliberately blank their caption cannot take a text
    # element, so the caption size is applied to the assembled plot and the
    # per-panel pass carries the text bump alone.
    out <- p & ggplot2::theme(text = ggplot2::element_text(size = size))
    out <- out + ggplot2::theme(plot.caption = er2_caption_element())
    # A caption set with plot_annotation() (Conditional ICC) takes its size
    # from the annotation theme, which `+ theme()` does not reach. Before
    # 4.0.0 it was drawn at the package's 9 pt.
    if (!is.null(p$patches$annotation$caption)) {
      out <- out + patchwork::plot_annotation(
        theme = ggplot2::theme(plot.caption = er2_caption_element())
      )
    }
    return(out)
  }
  p + th
}

#' Enlarge points, error bars and in-panel text on a package-drawn plot
#'
#' easyRasch2 sets these as fixed layer parameters, which a theme cannot
#' reach. This multiplies them on every panel, recursing into patchwork.
#' Layers are updated in place, so call it once on a freshly drawn plot,
#' never on one that is kept and redrawn.
#'
#' @param p A `ggplot` or `patchwork` object.
#' @param point,line,text Multipliers for `geom_point()` size, error-bar
#'   linewidth and `annotate("text")` size.
#' @return The plot, with its layers resized.
#' @noRd
er2_scale_layers <- function(p, point = 1, line = 1, text = 1) {
  if (inherits(p, "patchwork")) {
    p$patches$plots <- lapply(p$patches$plots, er2_scale_layers,
                              point = point, line = line, text = text)
  }
  p$layers <- lapply(p$layers, function(l) {
    geom <- class(l$geom)[1L]
    ap <- l$aes_params
    if (geom == "GeomPoint" && !is.null(ap$size)) {
      ap$size <- ap$size * point
    } else if (geom %in% c("GeomErrorbar", "GeomLinerange") &&
               !is.null(ap$linewidth)) {
      ap$linewidth <- ap$linewidth * line
    } else if (geom == "GeomText" && !is.null(ap$size)) {
      ap$size <- ap$size * text
    } else {
      return(l)
    }
    l$aes_params <- ap
    l
  })
  p
}

#' Build a figure into a grob for storage in results state
#'
#' A `ggplot` object is far larger than the figure it describes. In ggplot2
#' 4.0.3 an empty one serialises to 102 KB compressed, and the module's real
#' figures run from 287 KB to 752 KB each, because the object carries the
#' whole ggproto scaffolding rather than the drawn result. jmvcore warns
#' above 500 KB of compressed element state, and everything stored goes into
#' the saved `.omv`.
#'
#' Building the plot first collapses that: the same figures come out at 12 to
#' 16 KB, a factor of about 25, and draw identically. Most analyses in the
#' module already store the data and draw in the render function, which is
#' cheaper still; this is for the analyses whose figure comes from an
#' expensive package call (a refit or a bootstrap), which jamovi would
#' otherwise repeat on every resize and export.
#'
#' The theme bump has to be applied before building, since a built grob can
#' no longer take a theme. That is fine: `er2_bump_text()` uses fixed sizes
#' and does not depend on the render context.
#'
#' @param p A `ggplot` or `patchwork` object.
#' @param size Text size passed to [er2_bump_text()].
#' @param width_px Canvas width, passed to [er2_bump_text()] to re-wrap the
#'   caption.
#' @return A `gtable` / grob, drawn with [er2_draw_grob()].
#' @noRd
er2_plot_grob <- function(p, size = 15, width_px = NULL) {
  if (is.null(p)) return(NULL)
  p <- er2_bump_text(p, size = size, width_px = width_px)
  # Building a plot measures text, which needs a graphics device. .run()
  # has none, and without this ggplot2 opens the default one: on macOS an
  # empty Quartz window in front of the user, and a stray device left open
  # in the engine. A file-less pdf device stands in and is closed again.
  # Only when nothing is open, so a render function's own device is never
  # touched.
  if (is.null(grDevices::dev.list())) {
    grDevices::pdf(NULL)
    on.exit(grDevices::dev.off(), add = TRUE)
  }
  if (inherits(p, "patchwork")) patchwork::patchworkGrob(p)
  else ggplot2::ggplotGrob(p)
}

#' Width of the bottom legend of a built plot, in pixels
#'
#' At 72 pixels per inch, the unit of the jamovi image sizes. Used to check
#' whether a legend fits the canvas before the plot is stored.
#'
#' @param gt A gtable from er2_plot_grob(), or NULL.
#' @return The width in pixels, 0 when there is no bottom legend.
#' @noRd
er2_legend_width_px <- function(gt) {
  if (is.null(gt) || is.null(gt$layout)) return(0)
  i <- which(gt$layout$name %in% c("guide-box-bottom", "guide-box"))
  if (length(i) == 0L) return(0)
  # Measuring text needs a device, as in er2_plot_grob().
  if (is.null(grDevices::dev.list())) {
    grDevices::pdf(NULL)
    on.exit(grDevices::dev.off(), add = TRUE)
  }
  max(vapply(i, function(k) grid::convertWidth(
    grid::grobWidth(gt$grobs[[k]]), "in", valueOnly = TRUE),
    numeric(1L))) * 72
}

#' Draw a grob stored by er2_plot_grob()
#'
#' @param gt A grob, or NULL.
#' @return TRUE when something was drawn, FALSE otherwise, matching what a
#'   jamovi render function is expected to return.
#' @noRd
er2_draw_grob <- function(gt) {
  if (is.null(gt)) return(FALSE)
  grid::grid.newpage()
  grid::grid.draw(gt)
  TRUE
}

#' Restate the flag sentence of a package simulation-plot caption
#'
#' easyRasch2's simulation plots end their caption with a sentence such as
#' "RMitemInfit() flags by adjusted p-values by default." In jamovi this
#' names an R function, and it is wrong when the user has turned the
#' bootstrap p-values off, since the table then flags on the expected
#' range. This removes that sentence and adds one that says what the
#' module's table flags on.
#'
#' The package caption is plain text wrapped by easyRasch2's
#' `er2_caption()` (no intended breaks), so it is unwrapped, edited and
#' wrapped again with the module's `er2_caption()`.
#'
#' @param p A ggplot from an easyRasch2 simulation plot.
#' @param use_pvalues Logical. Whether the table flags on the adjusted
#'   bootstrap p-value (`TRUE`) or on the expected range (`FALSE`).
#' @param unit Character. What the table's rows are ("items" or "pairs").
#' @param width_px Canvas width in pixels, for the caption width (see
#'   `er2_caption_chars()`). `NULL` keeps 90 characters.
#' @return The plot with the new caption.
#' @noRd
er2_flag_caption <- function(p, use_pvalues, unit = "items",
                             width_px = NULL) {
  cap <- ggplot2::get_labs(p)$caption
  if (is.null(cap)) return(p)
  txt <- gsub("  \n", " ", cap, fixed = TRUE)
  txt <- gsub("\n", " ", txt, fixed = TRUE)
  txt <- sub("^\\*?Note\\.\\*? ", "", txt)
  txt <- sub("\\s*RM[A-Za-z0-9]+\\(\\) flags by adjusted p-values by default\\.\\s*$",
             "", txt)
  Unit <- paste0(toupper(substr(unit, 1L, 1L)), substring(unit, 2L))
  flag <- if (isTRUE(use_pvalues)) {
    paste0(Unit, " are flagged in the table on the adjusted p-value.")
  } else {
    paste0(Unit, " are flagged in the table when the observed value is ",
           "outside the expected range.")
  }
  width <- if (is.null(width_px)) 90L else er2_caption_chars(width_px)
  p + ggplot2::labs(caption = er2_caption(paste(trimws(txt), flag),
                                          width = width))
}
