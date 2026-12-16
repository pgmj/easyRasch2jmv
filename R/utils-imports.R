# Deliberate Imports: entries that carry no `pkg::` call of their own

#' Bundling pins for packages reached through easyRasch2
#'
#' The packages listed below are declared in `DESCRIPTION`'s `Imports:` but
#' never called from this package. They are not leftovers: jmvtools
#' bundles a module's `Imports:` and their recursive dependencies into the
#' `.jmo`, and ignores `Suggests:`. Every one of these is a hard runtime
#' requirement of an easyRasch2 function this module calls, so a jamovi user
#' with no personal R library must get them from the bundle.
#'
#' - `difR` and `partykit`: `easyRasch2::RMdifTree()` stops on entry without
#'   either (Mantel-Haenszel effect size and the tree itself). Both sit in
#'   easyRasch2's `Suggests:`, so `difR` reaches the bundle *only* through
#'   this declaration. Used by the Tree-Based DIF analysis.
#' - `mirt`: the MML fallback for sparse response categories in the Targeting
#'   plot, the RMU reliability estimate, and EAPsum person parameters.
#' - `iarm`, `psychotree`: in easyRasch2's `Suggests:` but required at run
#'   time, `iarm` by conditional infit, item-restscore and partial gamma (DIF
#'   and LD), `psychotree` by `RMdifTree()`. Module 4.0.0 removed the last
#'   direct `iarm::` call (a column workaround in Partial Gamma LD). `iarm`
#'   also brings `eRm` into the bundle, which is why `eRm` itself is no
#'   longer declared.
#' - `psychotools`: the CML engine of every easyRasch2 fit. In easyRasch2's
#'   `Imports:` already; declared here with its minimum version.
#' - `multcomp`: in the `Suggests:` of both easyRasch2 and psychotools, but
#'   required at run time by the default forward anchor of
#'   `easyRasch2::RMdifAnchor()`, through `psychotools::anchor()`, which
#'   stops without it. Used by DIF Tests (LR and Anchored).
#' - `ggtext`: easyRasch2 draws every figure caption with
#'   `ggtext::element_markdown()` when `ggtext` is installed and a plain
#'   `element_text()` otherwise, so without it in the bundle a jamovi user's
#'   captions would lose the italic "*Note.*" prefix and the module could not
#'   restyle them (ggplot2 refuses to merge theme elements of different
#'   classes). Declared here so the appearance is the same for everyone.
#'
#' This function exists only so `R CMD check` sees the references and does not
#' report "All declared Imports should be used". It is never called.
#'
#' @noRd
ignore_unused_imports <- function() {
  difR::mantelHaenszel
  mirt::mirt
  partykit::ctree
  ggtext::element_markdown
  iarm::partgam_DIF
  psychotree::raschtree
  psychotools::pcmodel
  multcomp::glht
}
