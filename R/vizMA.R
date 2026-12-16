#' Plot fold change against average expression
#'
#' The four fold-change bands use the same colours as the volcano plot.
#' Point size shows negative log10 of the adjusted p-value. Zero adjusted
#' p-values are shown at the largest finite significance, or at 300 when
#' all adjusted p-values are zero.
#'
#' @param res Data frame with numeric `average`, `lfc` and `padj` columns
#'   and an optional `gene` column for labels.
#' @param lfc_threshold, padj_cutoff Absolute log2 fold change and adjusted
#'   p-value cutoffs. A change must be strictly beyond both cutoffs.
#' @param group_up, group_down Name shown in the upper and lower right
#'   corners, respectively. The names use 1.2 times `base_size` in points,
#'   as in [vizVolcano()].
#' @param mean_log Whether average expression is already log-transformed.
#' @param top_n_labels Maximum automatic labels in each direction.
#' @param label_beyond_threshold Limit automatic labels to genes beyond
#'   the fold-change cutoff.
#' @param label_genes Additional gene names to label anywhere on the plot.
#' @param label_rows Optional input row indices to label in place of
#'   automatic selection and `label_genes`.
#' @param colours Named change colours from [pubomixr_palette()].
#' @param base_size Base text size in points.
#' @param point_size Controls the upper end of the point size scale.
#' @param xlab The average expression axis title.
#' @param y_limit Optional absolute fold-change display limit. Points beyond
#'   it are drawn at the edge.
#' @return A ggplot object.
#' @export
vizMA <- function(res, lfc_threshold = 1, padj_cutoff = 0.05,
                  group_up = NULL, group_down = NULL, mean_log = FALSE,
                  top_n_labels = 10, label_beyond_threshold = TRUE,
                  label_genes = NULL, label_rows = NULL,
                  colours = pubomixr_palette("change"), base_size = 13,
                  point_size = 1.2, xlab = "Average expression", y_limit = NULL) {
  keep <- which(is.finite(res$average) & is.finite(res$lfc) &
                  is.finite(res$padj) & (mean_log | res$average > 0))
  if (!length(keep)) stop("No tested genes have usable average expression.")
  d <- res[keep, , drop = FALSE]
  if (!mean_log) d$average <- log10(d$average)
  significant <- d$padj < padj_cutoff
  d$change <- ifelse(!significant, "unchanged",
                     ifelse(d$lfc > lfc_threshold, "up",
                            ifelse(d$lfc < -lfc_threshold, "down",
                                   ifelse(d$lfc >= 0, "up_low", "down_low"))))
  d$significance <- -log10(d$padj)
  finite <- is.finite(d$significance)
  largest <- max(c(0, d$significance[finite]))
  d$significance[!finite] <- if (largest > 0) largest else 300

  labelled <- keep %in% label_rows
  if (is.null(label_rows) && "gene" %in% names(d)) {
    ranked <- which(significant & !is.na(d$gene) & nzchar(d$gene))
    ranked <- ranked[order(d$padj[ranked])]
    minimum <- if (label_beyond_threshold) lfc_threshold else 0
    for (direction in c(1, -1)) {
      hits <- ranked[direction * d$lfc[ranked] > minimum]
      labelled[utils::head(hits[!duplicated(d$gene[hits])], top_n_labels)] <- TRUE
    }
    labelled <- labelled | d$gene %in% label_genes
  }

  edges <- c(-Inf, -lfc_threshold, 0, lfc_threshold, Inf)
  fills <- .change_fills(colours[c("down", "down_low", "up_low", "up")], 0.04)
  if (!is.null(y_limit)) d$lfc <- pmax(pmin(d$lfc, y_limit), -y_limit)
  p <- ggplot2::ggplot(d, ggplot2::aes(x = .data$average, y = .data$lfc,
                                       colour = .data$change)) +
    ggplot2::annotate("rect", xmin = -Inf, xmax = Inf, ymin = utils::head(edges, -1),
                      ymax = utils::tail(edges, -1), fill = fills, colour = NA) +
    ggplot2::geom_hline(yintercept = unique(c(-lfc_threshold, 0, lfc_threshold)),
                       linetype = "dashed", colour = "grey40", linewidth = 0.5) +
    ggplot2::geom_point(ggplot2::aes(size = .data$significance), alpha = 0.7) +
    ggplot2::scale_colour_manual(values = colours, guide = "none") +
    ggplot2::scale_size_continuous(name = expression(-log[10] ~ italic(FDR)),
                                  range = c(0.25, 2 * point_size), breaks = function(x) pretty(x, n = 3),
                                  labels = .decimal_labels,
                                  guide = ggplot2::guide_legend(override.aes = list(alpha = 1, colour = "grey35"))) +
    ggplot2::scale_y_continuous(labels = .decimal_labels) +
    (if (mean_log) ggplot2::scale_x_continuous(labels = .decimal_labels)
     else ggplot2::scale_x_continuous(breaks = function(limits) log10(.log_breaks(10^limits)),
                                     labels = function(x) .sci_label_expr(10^x))) +
    ggplot2::labs(x = xlab, y = expression(log[2] ~ "fold change")) +
    theme_pubomixr(base_size = base_size) +
    ggplot2::theme(legend.position = "bottom")
  if (!is.null(y_limit)) p <- p + ggplot2::coord_cartesian(ylim = c(-y_limit, y_limit))
  if (any(labelled) && "gene" %in% names(d)) {
    genes <- d[labelled, , drop = FALSE]
    ink <- .darken_change(colours[genes$change])
    ink[genes$change == "unchanged"] <- "grey10"
    label_layer <- if (requireNamespace("ggrepel", quietly = TRUE)) {
      ggrepel::geom_text_repel(data = genes, ggplot2::aes(label = .data$gene),
                              colour = ink, size = 4 * base_size / 13, seed = 42,
                              max.overlaps = Inf, box.padding = 0.5, point.padding = 0.3)
    } else {
      ggplot2::geom_text(data = genes, ggplot2::aes(label = .data$gene),
                         colour = ink, size = 4 * base_size / 13, vjust = -0.8)
    }
    p <- p + label_layer
  }
  group_title <- function(name, side, height, vjust) {
    if (is.null(name) || !nzchar(name)) return(NULL)
    ggplot2::annotate("label", x = Inf, y = height,
                      label = paste(strwrap(name, width = 26), collapse = "\n"),
                      size = .group_title_size(base_size) / ggplot2::.pt,
                      hjust = 1.06, vjust = vjust,
                      colour = .darken_change(colours[side]), fill = "#FFFFFFE6",
                      linewidth = 0, fontface = "plain")
  }
  p + group_title(group_up, "up", Inf, 1.18) +
    group_title(group_down, "down", -Inf, -0.18)
}
