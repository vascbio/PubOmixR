#' PubOmixR: Publication-Quality Omics Visualization and Enrichment
#'
#' PubOmixR parses and visualizes HOMER motif results, creates differential-
#' expression plots, and runs and visualizes ORA and GSEA enrichment analyses.
#'
#' @section Main functions:
#' \describe{
#'   \item{\code{\link{readHomerDir}}}{Parse a HOMER output directory and
#'     return a \code{HomerData} object.}
#'   \item{\code{\link{vizHomer}}}{Create a ComplexHeatmap visualization
#'     of known motif enrichment results.}
#'   \item{\code{\link{vizVolcano}}}{Create a volcano plot from DESeq2
#'     differential expression results.}
#'   \item{\code{\link{runEnrichment}}}{Run ORA or GSEA enrichment analysis.}
#'   \item{\code{\link{vizEnrichment}}}{Visualize enrichment results.}
#' }
#'
#' @section Class:
#' \describe{
#'   \item{\code{\link{HomerData-class}}}{S4 class to store parsed HOMER
#'     known motif results.}
#' }
#'
#' @keywords internal
"_PACKAGE"
NULL

# Data-mask variables used by ggplot2 and dplyr expressions. Declaring them
# keeps R CMD check focused on actual unresolved symbols.
utils::globalVariables(c(
  ".data", ".pv", "LFC", "NES", "count", "direction", "gene", "hjust",
  "label", "label_left", "label_right", "layer_idx", "log10_baseMean",
  "log10_baseMean_ring", "nlog_padj", "nlog_pv", "nudge", "padj", "pathway",
  "plot_label", "ratio", "score", "sig", "size", "term_name", "text_x",
  "x", "y", "y_pos"
))
