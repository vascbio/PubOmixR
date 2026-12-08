#' Create a Volcano Plot from Differential Expression Results
#'
#' Generates a publication-quality volcano plot from differential expression
#' results. Works with DESeq2, edgeR, limma, or any table containing a log2
#' fold-change column and an adjusted p-value column. Genes are colored by
#' significance and fold-change magnitude:
#' \itemize{
#'   \item \strong{Red}: significant (adjusted p < \code{padj_cutoff}) and
#'     \code{|log2FoldChange| > lfc_threshold} (large change)
#'   \item \strong{Light blue}: significant but
#'     \code{|log2FoldChange| <= lfc_threshold} (small change)
#'   \item \strong{Grey}: not significant
#' }
#'
#' Gene counts for four significant zones are annotated directly on the
#' plot near the top of each zone.
#'
#' @param res A \code{data.frame} (or tibble) of differential expression
#'   results. Must contain columns for log2 fold-change and adjusted p-value
#'   (see \code{lfc_col} and \code{padj_col}). Typically produced by
#'   \code{DESeq2::results()}, \code{edgeR::topTags()},
#'   \code{limma::topTable()}, or read from a saved CSV.
#' @param lfc_col Character. Column name in \code{res} containing log2
#'   fold-change values. Default is \code{"log2FoldChange"} (DESeq2
#'   convention). Common alternatives: \code{"logFC"} (edgeR/limma).
#' @param padj_col Character. Column name in \code{res} containing adjusted
#'   p-values. Default is \code{"padj"} (DESeq2 convention). Common
#'   alternatives: \code{"FDR"} (edgeR), \code{"adj.P.Val"} (limma).
#' @param lfc_threshold Numeric. The log2 fold-change threshold used to
#'   separate "large" from "small" significant changes. Default is \code{1}.
#' @param padj_cutoff Numeric. Adjusted p-value cutoff for significance.
#'   Default is \code{0.05}.
#' @param baseMean_col Character. Column name in \code{res} containing mean
#'   expression values (e.g., baseMean). Default is \code{"baseMean"}. If present,
#'   point size will reflect \code{log10(baseMean)}.
#' @param col_up_high Character. Color for significant genes with
#'   \code{log2FoldChange > lfc_threshold}. Default is \code{"#E41A1C"} (red).
#' @param col_up_low Character. Color for significant genes with
#'   \code{0 <= log2FoldChange <= lfc_threshold}. Default is \code{"#FB9A99"}
#'   (light red).
#' @param col_down_high Character. Color for significant genes with
#'   \code{log2FoldChange < -lfc_threshold}. Default is \code{"#1F78B4"} (blue).
#' @param col_down_low Character. Color for significant genes with
#'   \code{-lfc_threshold <= log2FoldChange < 0}. Default is \code{"#A6CEE3"}
#'   (light blue).
#' @param col_ns Character. Color for non-significant genes.
#'   Default is \code{"grey70"}.
#' @param point_size Numeric. Size of the points. Default is \code{1.2}.
#' @param point_alpha Numeric. Transparency of the points (0--1).
#'   Default is \code{0.7}.
#' @param border_width Numeric. Line width for axis lines and ticks.
#'   Default is \code{0.4}.
#' @param count_y_position Numeric between 0 and 1. Vertical position of the
#'   zone count labels as a fraction of the y-axis range (0 = bottom,
#'   1 = top). Default is \code{0.95}.
#' @param shade_alpha Numeric. Alpha transparency for the zone background
#'   shading (0 = invisible, 1 = opaque). Default is \code{0.04}.
#' @param label_size Numeric or \code{NULL}. Size of the gene labels (in
#'   millimetres, as for \code{ggplot2::geom_text()}) when \code{label_genes}
#'   is used, or when \code{top_n_labels > 0}. Default \code{NULL} sizes them
#'   with the rest of the text: \code{4 * base_size / 13}, that is \code{4}
#'   at the default \code{base_size}.
#' @param full_border Logical. If \code{TRUE}, use a fully closed box border.
#'   If \code{FALSE}, use half open (L-shaped) border. Default is \code{TRUE}.
#' @param top_n_labels Integer. Number of most significant genes (by padj) to
#'   label. Default is \code{10}. If 0, no top genes are labeled.
#' @param show_low_counts Logical. Whether to display the count of significant
#'   genes that fall below the \code{lfc_threshold}. Default is \code{FALSE}.
#' @param label_arrows Logical. Whether to use arrows to connect gene labels to
#'   their points. Default is \code{FALSE}.
#' @param title Character. Plot title. Default is \code{"Volcano Plot"}.
#' @param title_up,title_down Character or \code{NULL}. Titles centred above
#'   the right and left shaded regions beyond \code{lfc_threshold}, for
#'   example the group names \code{"GBM"} and \code{"control"}. When a
#'   region is outside the x-axis range (no gene passes the threshold on
#'   that side, or \code{xlim} stops short of it), its title is centred
#'   above that half of the plot instead. A title too long for its place
#'   wraps at spaces, underscores, dots, slashes or hyphens (see
#'   \code{title_wrap}). Default is \code{NULL} (no titles).
#' @param title_wrap Number of title characters that fit across the whole
#'   panel, or \code{NULL} not to wrap. Each title wraps to the share of
#'   this width taken by its shaded region (at least 12 characters).
#'   Default is \code{50}, about right for a plot 7 to 8 inches wide at the
#'   default \code{base_size}; larger text wraps sooner (the width is divided
#'   by \code{base_size / 13}).
#' @param size_title Character or expression. Title of the point-size
#'   legend, shown when \code{baseMean_col} is present: for example
#'   \code{"Mean normalized count"}. Its keys are the means themselves
#'   (10, 100, 1,000), while point sizes follow \code{log10(baseMean + 1)}.
#'   Default is \code{"Mean expression"}.
#' @param base_size Numeric. Size in points of the axis numbers and axis
#'   titles. Every other text of the figure is sized with it: the plot
#'   title, the group titles (\code{title_up}, \code{title_down}), the zone
#'   counts and, unless \code{label_size} is given, the gene labels all grow
#'   or shrink by \code{base_size / 13}. Default is \code{13}.
#' @param xlab Character or expression. X-axis label. Default is
#'   \code{"log2(Fold Change)"}.
#' @param ylab Expression or character. Y-axis label. Default uses
#'   \code{expression(-log[10]~italic(FDR))}.
#' @param xlim Numeric vector of length 2 giving the x-axis limits
#'   (e.g. \code{c(-5, 5)}), or \code{NULL} (the default) for symmetric
#'   limits about zero. The automatic limits use the largest finite absolute
#'   log2 fold change.
#'   Both automatic and supplied limits have the usual axis padding.
#' @param ylim Numeric vector of length 2 giving the y-axis limits
#'   (e.g. \code{c(0, 50)}), or \code{NULL} for automatic limits.
#'   Default is \code{NULL}.
#' @param label_genes Character vector of gene symbols to label on the plot,
#'   or \code{NULL} (no labels). Default is \code{NULL}.
#' @param gene_col Character. Column name in \code{res} that holds gene
#'   symbols, used when \code{label_genes} is not NULL.
#'   Default is \code{"symbol"}.
#'
#' @return A \code{ggplot} object (invisibly). The plot is drawn as a side
#'   effect.
#'
#' @examples
#' \dontrun{
#' # DESeq2 results (default column names)
#' res <- read.csv("EUC021_LFC_AL.csv")
#' vizVolcano(res, lfc_threshold = 1)
#' vizVolcano(res, lfc_threshold = 0.5, padj_cutoff = 0.01)
#' vizVolcano(res, title_up = "GBM", title_down = "control")
#' vizVolcano(res, lfc_threshold = 1, xlim = c(-6, 6), ylim = c(0, 40))
#'
#' # edgeR results (different column names)
#' edger_res <- read.csv("edgeR_results.csv")
#' vizVolcano(edger_res, lfc_col = "logFC", padj_col = "FDR",
#'            gene_col = "gene_name")
#'
#' # limma results
#' limma_res <- read.csv("limma_results.csv")
#' vizVolcano(limma_res, lfc_col = "logFC", padj_col = "adj.P.Val",
#'            gene_col = "Gene.symbol")
#' }
#'
#' @importFrom stats complete.cases
#' @export
vizVolcano <- function(
  res,
  lfc_col = "log2FoldChange",
  padj_col = "padj",
  lfc_threshold = 1,
  padj_cutoff = 0.05,
  baseMean_col = "baseMean",
  col_up_high = pubomixr_palette("change")[["up"]],
  col_up_low = pubomixr_palette("change")[["up_low"]],
  col_down_high = pubomixr_palette("change")[["down"]],
  col_down_low = pubomixr_palette("change")[["down_low"]],
  col_ns = pubomixr_palette("change")[["unchanged"]],
  point_size = 1.2,
  point_alpha = 0.7,
  border_width = 0.2,
  count_y_position = 0.95,
  shade_alpha = 0.04,
  label_size = NULL,
  full_border = TRUE,
  top_n_labels = 10,
  show_low_counts = FALSE,
  label_arrows = FALSE,
  title = "Volcano Plot",
  xlab = bquote(log[2] * "(Fold Change)"),
  ylab = expression(-log[10] ~ italic(FDR)),
  xlim = NULL,
  ylim = NULL,
  label_genes = NULL,
  gene_col = "symbol",
  title_up = NULL,
  title_down = NULL,
  title_wrap = 50,
  base_size = 13,
  size_title = "Mean expression"
) {
  # ── Check that ggplot2 is available ────────────────────────────────────────
  if (!requireNamespace("ggplot2", quietly = TRUE)) {
    stop(
      "Package 'ggplot2' is required for vizVolcano(). ",
      "Install it with: install.packages('ggplot2')"
    )
  }

  # ── Validate input ────────────────────────────────────────────────────────
  if (!is.data.frame(res)) {
    stop("'res' must be a data.frame of differential expression results.")
  }

  required_cols <- c(lfc_col, padj_col)
  missing_cols <- setdiff(required_cols, colnames(res))
  if (length(missing_cols) > 0) {
    stop(
      "Missing required column(s) in 'res': ",
      paste(missing_cols, collapse = ", "),
      ". Specify the correct column names via 'lfc_col' and 'padj_col'."
    )
  }

  # Every text of the figure grows or shrinks with base_size.
  text_scale <- .text_scale(base_size)
  if (is.null(label_size)) {
    label_size <- 4 * text_scale
  }

  # ── Prepare data ──────────────────────────────────────────────────────────
  # Remove rows with NA in key columns
  df <- res[complete.cases(res[, c(lfc_col, padj_col)]), ]

  # Create internal working columns from user-specified column names
  df$.lfc <- df[[lfc_col]]
  df$.padj <- df[[padj_col]]

  # Compute -log10(padj)
  df$neg_log10_padj <- -log10(df$.padj)

  # Check for baseMean
  has_basemean <- baseMean_col %in% colnames(df)
  if (has_basemean) {
    df[[baseMean_col]][is.na(df[[baseMean_col]])] <- 0
    df$log10_baseMean <- log10(df[[baseMean_col]] + 1)
  }

  # Cap Inf values (from padj == 0) to the largest finite value
  finite_vals <- df$neg_log10_padj[is.finite(df$neg_log10_padj)]
  if (length(finite_vals) > 0 && any(is.infinite(df$neg_log10_padj))) {
    max_finite <- max(finite_vals, na.rm = TRUE)
    df$neg_log10_padj[is.infinite(df$neg_log10_padj)] <- max_finite * 1.05
  }

  # ── Classify genes into 5 color categories ────────────────────────────────
  df$category <- ifelse(
    df$.padj >= padj_cutoff,
    "NS",
    ifelse(
      df$.lfc > lfc_threshold,
      "Up_High",
      ifelse(
        df$.lfc >= 0 & df$.lfc <= lfc_threshold,
        "Up_Low",
        ifelse(
          df$.lfc < -lfc_threshold,
          "Down_High",
          "Down_Low"
        )
      )
    )
  )

  df$category <- factor(
    df$category,
    levels = c("Up_High", "Up_Low", "Down_High", "Down_Low", "NS")
  )

  # Named colour vector for scale_color_manual
  color_map <- c(
    "Up_High" = col_up_high,
    "Up_Low" = col_up_low,
    "Down_High" = col_down_high,
    "Down_Low" = col_down_low,
    "NS" = col_ns
  )

  # ── Count significant genes in 4 zones ────────────────────────────────────
  sig <- df[df$.padj < padj_cutoff, ]
  n_down_high <- sum(sig$.lfc < -lfc_threshold)
  n_down_low <- sum(
    sig$.lfc >= -lfc_threshold & sig$.lfc < 0
  )
  n_up_low <- sum(sig$.lfc >= 0 & sig$.lfc <= lfc_threshold)
  n_up_high <- sum(sig$.lfc > lfc_threshold)
  n_ns <- sum(df$category == "NS")

  # ── Determine axis limits for annotation placement ────────────────────────
  # Use user-supplied limits if given, otherwise compute from data
  if (!is.null(xlim)) {
    x_lo <- xlim[1]
    x_hi <- xlim[2]
  } else {
    extent <- max(0, abs(df$.lfc[is.finite(df$.lfc)]))
    x_lo <- -extent
    x_hi <- extent
  }
  if (!is.null(ylim)) {
    y_lo <- ylim[1]
    y_hi <- ylim[2]
  } else {
    y_lo <- 0
    y_hi <- max(df$neg_log10_padj, na.rm = TRUE)
  }

  # ── Clamp data to axis limits so out-of-range points appear at edges ──────
  if (!is.null(xlim)) {
    df$.lfc <- pmax(pmin(df$.lfc, x_hi), x_lo)
  }
  if (!is.null(ylim)) {
    df$neg_log10_padj <- pmax(pmin(df$neg_log10_padj, y_hi), y_lo)
  }

  # Retain ggplot2's usual 5% x padding and use the visible panel edges
  # to centre the labels over the shaded regions.
  x_padding <- 0.05 * if (x_lo == x_hi) 1 else x_hi - x_lo
  x_left <- x_lo - x_padding
  x_right <- x_hi + x_padding
  zone_edges <- c(-Inf, -lfc_threshold, 0, lfc_threshold, Inf)
  zone_left <- pmax(x_left, zone_edges[-5L])
  zone_right <- pmin(x_right, zone_edges[-1L])
  visible_zones <- zone_left < zone_right
  zone_centres <- (zone_left + zone_right) / 2

  # Y position for count labels
  # Account for expansion(mult = c(0.02, 0.10)) so count_y_position = 1
  # maps to the top of the visible plot area, not just the data max
  y_range <- y_hi - y_lo
  y_expanded_hi <- y_hi + y_range * 0.10
  y_expanded_lo <- y_lo - y_range * 0.02
  y_label <- y_expanded_lo + (y_expanded_hi - y_expanded_lo) * count_y_position

  # Helper function to darken colors for text labels
  darken_color <- function(col, factor = 0.7) {
    rgb_val <- grDevices::col2rgb(col)
    dark_rgb <- rgb_val * factor
    grDevices::rgb(
      dark_rgb[1, ],
      dark_rgb[2, ],
      dark_rgb[3, ],
      maxColorValue = 255
    )
  }

  # Build annotation data.frame
  count_labels <- data.frame(
    x = zone_centres,
    y = rep(y_label, 4),
    label = as.character(c(n_down_high, n_down_low, n_up_low, n_up_high)),
    col = sapply(
      c(col_down_high, col_down_low, col_up_low, col_up_high),
      darken_color
    ),
    stringsAsFactors = FALSE
  )
  count_labels <- count_labels[
    visible_zones & c(TRUE, show_low_counts, show_low_counts, TRUE), ]

  # ── Zone shading rectangles ───────────────────────────────────────────────
  # Significance threshold on y-axis
  sig_y <- -log10(padj_cutoff)

  # Lighter fills for the significant zones, from left to right.
  zone_fills <- vapply(
    c(col_down_high, col_down_low, col_up_low, col_up_high),
    grDevices::adjustcolor, character(1), alpha.f = shade_alpha
  )
  fill_ns <- grDevices::adjustcolor(col_ns, alpha.f = shade_alpha)

  # ── Build the plot ────────────────────────────────────────────────────────
  p <- ggplot2::ggplot(
    df,
    ggplot2::aes(
      x = .data$.lfc,
      y = .data$neg_log10_padj,
      color = .data$category
    )
  ) +
    # Zone shading: significant zones above the padj line
    # Clip each region to the panel even though clipping is off for titles.
    ggplot2::annotate(
      "rect",
      xmin = zone_left[visible_zones],
      xmax = zone_right[visible_zones],
      ymin = sig_y,
      ymax = Inf,
      fill = zone_fills[visible_zones],
      color = NA
    ) +
    ggplot2::annotate(
      "rect",
      xmin = -Inf,
      xmax = Inf,
      ymin = -Inf,
      ymax = sig_y,
      fill = fill_ns,
      color = NA
    ) +
    (if (has_basemean) {
      ggplot2::geom_point(
        ggplot2::aes(size = .data$log10_baseMean),
        alpha = point_alpha
      )
    } else {
      ggplot2::geom_point(
        size = point_size,
        alpha = point_alpha
      )
    }) +
    ggplot2::scale_color_manual(values = color_map, guide = "none") +
    (if (has_basemean) {
      ggplot2::scale_size_continuous(
        name = size_title,
        range = c(0.15, 3),
        breaks = .count_breaks,
        labels = .count_labels
      )
    } else {
      NULL
    }) +
    ggplot2::scale_x_continuous(expand = ggplot2::expansion(add = x_padding)) +
    # Expand y-axis so count labels at top are fully visible
    ggplot2::scale_y_continuous(
      expand = ggplot2::expansion(mult = c(0.02, 0.10))
    ) +
    # Draw only the threshold and centre lines in the visible panel.
    ggplot2::geom_vline(
      xintercept = zone_edges[zone_edges >= x_left & zone_edges <= x_right],
      linetype = "dashed",
      color = "grey40",
      linewidth = 0.5
    ) +
    # Horizontal significance line
    ggplot2::geom_hline(
      yintercept = -log10(padj_cutoff),
      linetype = "dashed",
      color = "grey40",
      linewidth = 0.5
    ) +
    # Zone count annotations, in plain type
    ggplot2::annotate(
      "text",
      x = count_labels$x,
      y = count_labels$y,
      label = count_labels$label,
      color = count_labels$col,
      size = 4.5 * text_scale,
      fontface = "plain"
    ) +
    ggplot2::labs(
      title = title,
      x = xlab,
      y = ylab
    ) +
    .pubomixr_theme(base_size = base_size, border_width = border_width,
                    full_border = full_border)

  # Titles over the visible high-change regions, not over whole halves,
  # wrapped to the width of their region so they don't run into each other.
  # A region off the x axis puts its title over its half of the plot.
  titles <- list(title_down, title_up)
  high_zones <- c(1L, 4L)
  high <- visible_zones[high_zones]
  side_left <- ifelse(high, zone_left[high_zones], c(x_left, max(0, x_left)))
  side_right <- ifelse(high, zone_right[high_zones], c(min(0, x_right), x_right))
  visible <- lengths(titles) > 0L & side_left < side_right
  if (any(visible)) {
    centres <- ((side_left + side_right) / 2)[visible]
    labels <- unlist(titles[visible], use.names = FALSE)
    if (!is.null(title_wrap)) {
      share <- ((side_right - side_left) / (x_right - x_left))[visible]
      labels <- mapply(.wrap_title, labels,
                       pmax(12L, floor(title_wrap / text_scale * share)),
                       USE.NAMES = FALSE)
    }
    lines <- lengths(strsplit(labels, "\n", fixed = TRUE))
    # The size of a plot title. Grid sets lines 1.2 font sizes apart and
    # a line of Helvetica rises about 0.72 of one.
    title_size <- base_size * 1.2
    line_gap <- title_size * 1.2
    heights <- 0.72 * title_size + (lines - 1L) * line_gap
    extra <- (max(lines) - 1L) * line_gap
    # Above the panel, the same gap under every title whatever its lines
    # (vjust is a share of the title's height); the top margin makes room.
    p <- p +
      ggplot2::annotate(
        "text",
        x = centres,
        y = Inf,
        label = labels,
        vjust = -0.8 * 0.72 * title_size / heights,
        lineheight = 1,
        size = title_size / ggplot2::.pt
      ) +
      ggplot2::theme(
        plot.title = ggplot2::element_text(
          hjust = 0.5, margin = ggplot2::margin(b = 26 * text_scale + extra)
        ),
        plot.margin = ggplot2::margin(
          t = if (is.null(title)) 30 * text_scale + extra else 6, r = 6, b = 6, l = 6
        )
      )
  }

  # ── Apply coord_cartesian with clip off so labels are never clipped ────────
  p <- p + ggplot2::coord_cartesian(xlim = c(x_lo, x_hi), ylim = ylim, clip = "off")

  # ── Optional gene labels ─────────────────────────────────────────────────
  genes_to_label <- c()
  if (!is.null(label_genes)) {
    genes_to_label <- label_genes
  }
  if (top_n_labels > 0) {
    sig_df <- df[df$.padj < padj_cutoff, ]

    # Top N up-regulated
    sig_up <- sig_df[sig_df$.lfc > 0, ]
    if (nrow(sig_up) > 0) {
      top_up <- sig_up[order(sig_up$.padj, decreasing = FALSE), ]
      top_genes_up <- utils::head(top_up[[gene_col]], top_n_labels)
      genes_to_label <- unique(c(genes_to_label, top_genes_up))
    }

    # Top N down-regulated
    sig_down <- sig_df[sig_df$.lfc < 0, ]
    if (nrow(sig_down) > 0) {
      top_down <- sig_down[order(sig_down$.padj, decreasing = FALSE), ]
      top_genes_down <- utils::head(top_down[[gene_col]], top_n_labels)
      genes_to_label <- unique(c(genes_to_label, top_genes_down))
    }
  }

  if (length(genes_to_label) > 0 && gene_col %in% colnames(df)) {
    if (!requireNamespace("ggrepel", quietly = TRUE)) {
      warning(
        "Package 'ggrepel' is needed for gene labels. ",
        "Install it with: install.packages('ggrepel'). ",
        "Falling back to geom_text()."
      )
      label_df <- df[df[[gene_col]] %in% genes_to_label, ]

      # Map category to darkened color
      label_df$label_color <- sapply(
        as.character(label_df$category),
        function(cat) {
          if (cat == "NS") {
            "grey10"
          } else if (cat %in% names(color_map)) {
            darken_color(color_map[[cat]])
          } else {
            "black"
          }
        }
      )

      p <- p +
        ggplot2::geom_text(
          data = label_df,
          ggplot2::aes(label = .data[[gene_col]]),
          color = label_df$label_color,
          size = label_size,
          vjust = -0.8,
          show.legend = FALSE
        )
    } else {
      label_df <- df[df[[gene_col]] %in% genes_to_label, ]

      # Map category to darkened color
      label_df$label_color <- sapply(
        as.character(label_df$category),
        function(cat) {
          if (cat == "NS") {
            "grey10"
          } else if (cat %in% names(color_map)) {
            darken_color(color_map[[cat]])
          } else {
            "black"
          }
        }
      )

      arrow_opt <- if (label_arrows) {
        grid::arrow(length = grid::unit(0.015, "npc"), type = "closed")
      } else {
        NULL
      }
      seg_color <- if (label_arrows) "grey30" else NULL

      # Prevent gene labels from overlapping with count numbers at the top
      label_y_max <- y_label - (y_range * 0.04)

      p <- p +
        ggrepel::geom_text_repel(
          data = label_df,
          ggplot2::aes(label = .data[[gene_col]]),
          color = label_df$label_color,
          size = label_size,
          max.overlaps = Inf,
          arrow = arrow_opt,
          segment.color = seg_color,
          box.padding = 0.5,
          point.padding = 0.3,
          ylim = c(NA, label_y_max),
          show.legend = FALSE
        )
    }
  }

  # ── Print summary to console ──────────────────────────────────────────────
  message(
    sprintf(
      "vizVolcano summary (padj < %g, |LFC| threshold = %g):",
      padj_cutoff,
      lfc_threshold
    ),
    sprintf("\n  Down & |LFC| > %g : %d genes", lfc_threshold, n_down_high),
    sprintf("\n  Down & |LFC| <= %g: %d genes", lfc_threshold, n_down_low),
    sprintf("\n  Up   & |LFC| <= %g: %d genes", lfc_threshold, n_up_low),
    sprintf("\n  Up   & |LFC| > %g : %d genes", lfc_threshold, n_up_high),
    sprintf("\n  Non-significant    : %d genes", n_ns),
    sprintf("\n  Total plotted      : %d genes", nrow(df))
  )

  print(p)
  invisible(p)
}

#' Wrap a title to `width` characters, breaking after spaces, underscores,
#' dots, slashes and hyphens, and inside a word only when the word alone
#' is longer than a line.
#' @noRd
.wrap_title <- function(label, width) {
  tokens <- regmatches(label, gregexpr("[^ _./-]+[ _./-]*|[ _./-]+", label))[[1]]
  tokens <- unlist(lapply(tokens, function(token) {
    if (nchar(trimws(token, "right")) <= width) {
      return(token)
    }
    starts <- seq(1L, nchar(token), by = width)
    substring(token, starts, pmin(starts + width - 1L, nchar(token)))
  }))
  lines <- character()
  line <- ""
  for (token in tokens) {
    joined <- paste0(line, token)
    if (nzchar(line) && nchar(trimws(joined, "right")) > width) {
      lines <- c(lines, trimws(line, "right"))
      line <- token
    } else {
      line <- joined
    }
  }
  paste(c(lines, trimws(line, "right")), collapse = "\n")
}
