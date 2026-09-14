#' Visualize Enrichment Results
#'
#' Generates publication-quality \code{ggplot2} visualizations for enrichment
#' results obtained from \code{runEnrichment()}. Supports distinct plotting
#' methods tailored for ORA and GSEA outputs.
#'
#' @section ORA Plotting:
#' When the input represents ORA results (e.g., from \code{method = "gost"} or
#' \code{"clusterProfiler"} with \code{split_by_direction = TRUE}), the function
#' expects a list with \code{up} and \code{down} elements.
#' \describe{
#'   \item{\code{"dot"} (default)}{Creates two separate dot plots for up- and
#'   down-regulated terms, combined side-by-side using the \code{patchwork}
#'   package. The x-axis is Gene Ratio, y-axis is the term name (ranked by
#'   gene ratio), dot size is mapped to gene count, and color is mapped to FDR.}
#'   \item{\code{"bar"}}{Creates a single divergent bar plot. Up-regulated terms
#'   are plotted with positive \code{-log10(FDR)} values, while
#'   down-regulated terms are mirrored with negative values. Shared terms
#'   between up and down are plotted separately. Term names are placed next
#'   to their bars inside the plot area.}
#' }
#'
#' @section GSEA Plotting:
#' When the input represents GSEA results (e.g., from \code{method = "fgsea"}),
#' the function expects a list containing \code{result} and \code{ranks}.
#' \describe{
#'   \item{\code{"volcano"} (default)}{Creates a volcano plot mapping Normalized
#'   Enrichment Score on the x-axis and \code{-log10(FDR)} on the y-axis.
#'   Points are sized by gene count and colored by significance and direction.
#'   The top 5 most significant terms in each direction are labelled.}
#'   \item{\code{"ridge"}}{Creates a density ridge plot using the \code{ggridges}
#'   package. Displays the distribution of log2 fold-changes for the "leading
#'   edge" genes for the top 10 positive and top 10 negative NES pathways.}
#'   \item{\code{"bar"}}{Creates a divergent bar plot of the top 10 positive
#'   and top 10 negative NES terms, colored by FDR using a unified colormap.}
#' }
#'
#' @param res The enrichment results object returned by \code{runEnrichment()}.
#' @param type Character. The type of plot to generate. For ORA: \code{"dot"}
#'   (default) or \code{"bar"}. For GSEA: \code{"volcano"} (default),
#'   \code{"ridge"}, or \code{"bar"}.
#' @param showCategory Integer. The number of top significant terms to display
#'   per direction. Default \code{10}.
#' @param geneset_label Character or \code{NULL}. Label for the y-axis of bar
#'   plots, indicating the gene set database used (e.g. \code{"GO:BP"},
#'   \code{"KEGG:pathway"}). If \code{NULL} (default), auto-detected from the
#'   \code{source} column when available.
#' @param top_n_labels Integer. Number of top significant terms to label per
#'   direction in the GSEA volcano plot. Default \code{5}.
#' @param label_terms Character vector or \code{NULL}. Specific term names to
#'   label in the GSEA volcano plot. If provided, these are labelled in
#'   addition to the top N terms. Default \code{NULL}.
#' @param pvalue_type Character. Which p-value to use for coloring and axis
#'   labels: \code{"padj"} (default) uses the adjusted p-value (FDR), while
#'   \code{"pvalue"} uses the raw (unadjusted) p-value.
#' @param label_wrap Integer. The maximum line length for term labels. Longer
#'   labels will be wrapped to multiple lines. Default \code{40}.
#' @param border_width Numeric. Line width for axes and panel borders. Default \code{0.2}.
#' @param full_border Logical. Whether to draw a complete rectangular box border
#'   (\code{TRUE}, default) or an open L-shaped axis line (\code{FALSE}).
#' @param xlim Numeric vector of length 2 or \code{NULL}. Custom x-axis limits.
#' @param ylim Numeric vector of length 2 or \code{NULL}. Custom y-axis limits.
#' @param ... Additional graphical arguments passed to underlying geoms.
#'
#' @return A \code{ggplot} object (or a \code{patchwork} object for ORA dot
#'   plots).
#'
#' @examples
#' \dontrun{
#' # Assuming `res_ora` is a split_by_direction ORA result:
#' vizEnrichment(res_ora, type = "dot", showCategory = 10)
#' vizEnrichment(res_ora, type = "bar", showCategory = 10)
#'
#' # Assuming `res_gsea` is an fgsea result:
#' vizEnrichment(res_gsea, type = "volcano")
#' vizEnrichment(res_gsea, type = "volcano", top_n_labels = 3,
#'               label_terms = c("Immune response"))
#' vizEnrichment(res_gsea, type = "ridge", showCategory = 10)
#' vizEnrichment(res_gsea, type = "bar", showCategory = 10)
#' }
#'
#' @export
vizEnrichment <- function(
  res,
  type = NULL,
  showCategory = 10,
  geneset_label = NULL,
  top_n_labels = 5,
  label_terms = NULL,
  pvalue_type = c("padj", "pvalue"),
  label_wrap = 40,
  border_width = 0.2,
  full_border = TRUE,
  xlim = NULL,
  ylim = NULL,
  ...
) {
  pvalue_type <- match.arg(pvalue_type)
  # ── Determine if input is ORA or GSEA ──────────────────────────────────────
  is_gsea <- is.list(res) && "ranks" %in% names(res) && "result" %in% names(res)
  is_ora_split <- is.list(res) && "up" %in% names(res) && "down" %in% names(res)

  if (!is_gsea && !is_ora_split) {
    stop(
      "Input 'res' must be the list output from runEnrichment(). ",
      "Ensure ORA results were run with split_by_direction = TRUE."
    )
  }

  # ── Dispatch GSEA ──────────────────────────────────────────────────────────
  if (is_gsea) {
    if (is.null(type)) {
      type <- "volcano"
    }
    type <- match.arg(tolower(type), c("volcano", "ridge", "bar"))

    # Auto-detect geneset_label from source column if available
    if (is.null(geneset_label) && "source" %in% colnames(res$result)) {
      geneset_label <- res$result$source[1]
    }

    if (type == "volcano") {
      return(.viz_gsea_volcano(
        res$result,
        top_n_labels = top_n_labels,
        label_terms = label_terms,
        pvalue_type = pvalue_type,
        label_wrap = label_wrap,
        border_width = border_width,
        full_border = full_border,
        xlim = xlim,
        ylim = ylim,
        ...
      ))
    } else if (type == "ridge") {
      return(.viz_gsea_ridge(
        res$result,
        res$ranks,
        showCategory,
        pvalue_type = pvalue_type,
        label_wrap = label_wrap,
        border_width = border_width,
        full_border = full_border,
        xlim = xlim,
        ylim = ylim,
        ...
      ))
    } else if (type == "bar") {
      return(.viz_gsea_bar(
        res$result,
        showCategory,
        geneset_label = geneset_label,
        pvalue_type = pvalue_type,
        label_wrap = label_wrap,
        border_width = border_width,
        full_border = full_border,
        xlim = xlim,
        ylim = ylim,
        ...
      ))
    }
  }

  # ── Dispatch ORA ───────────────────────────────────────────────────────────
  if (is_ora_split) {
    if (is.null(type)) {
      type <- "dot"
    }
    type <- match.arg(tolower(type), c("dot", "bar"))

    # Parse and standardize ORA data structures
    up_data <- .parse_ora_data(res$up)
    dn_data <- .parse_ora_data(res$down)

    # Auto-detect geneset_label from source column if available
    if (is.null(geneset_label)) {
      src <- NULL
      if (!is.null(up_data) && "source" %in% colnames(up_data)) {
        src <- up_data$source[1]
      } else if (!is.null(dn_data) && "source" %in% colnames(dn_data)) {
        src <- dn_data$source[1]
      } else {
        src <- .extract_source_label(res$up)
        if (is.null(src)) src <- .extract_source_label(res$down)
      }
      geneset_label <- src
    }

    if (is.null(up_data) && is.null(dn_data)) {
      stop("No significant terms found in either 'up' or 'down' results.")
    }

    if (type == "bar") {
      return(.viz_ora_bar(
        up_data,
        dn_data,
        showCategory,
        geneset_label = geneset_label,
        pvalue_type = pvalue_type,
        label_wrap = label_wrap,
        border_width = border_width,
        full_border = full_border,
        xlim = xlim,
        ylim = ylim,
        ...
      ))
    } else if (type == "dot") {
      return(.viz_ora_dot(
        up_data,
        dn_data,
        showCategory,
        pvalue_type = pvalue_type,
        label_wrap = label_wrap,
        border_width = border_width,
        full_border = full_border,
        xlim = xlim,
        ylim = ylim,
        ...
      ))
    }
  }
}


# ============================================================================
# Helpers: Parse ORA results to standard format
# ============================================================================

.parse_ora_data <- function(ora_res) {
  if (is.null(ora_res)) {
    return(NULL)
  }

  if (is.list(ora_res) && "result" %in% names(ora_res)) {
    df <- ora_res$result
    if (is.null(df) || nrow(df) == 0) {
      return(NULL)
    }

    # gost results: p_value is already corrected; no separate raw p-value
    std_df <- data.frame(
      term_name = df$term_name,
      padj = df$p_value,
      pval = df$p_value,
      count = df$intersection_size,
      ratio = df$intersection_size / df$query_size,
      stringsAsFactors = FALSE
    )
  } else if (is.data.frame(ora_res)) {
    df <- ora_res
    if (nrow(df) == 0) {
      return(NULL)
    }

    ratio_num <- sapply(df$GeneRatio, function(x) {
      parts <- as.numeric(strsplit(x, "/", fixed = TRUE)[[1]])
      if (length(parts) == 2 && parts[2] != 0) parts[1] / parts[2] else 0
    })

    std_df <- data.frame(
      term_name = df$term_name,
      padj = df$p.adjust,
      pval = if ("pvalue" %in% colnames(df)) df$pvalue else df$p.adjust,
      count = df$Count,
      ratio = unname(ratio_num),
      stringsAsFactors = FALSE
    )
  } else {
    stop("Unrecognized ORA result format.")
  }

  return(std_df)
}

.filter_top_ora <- function(df, n) {
  if (is.null(df) || nrow(df) == 0) {
    return(NULL)
  }
  df <- df[order(df$padj), ]
  if (nrow(df) > n) {
    df <- df[1:n, ]
  }
  return(df)
}

.extract_source_label <- function(ora_res) {
  if (is.null(ora_res)) {
    return(NULL)
  }
  if (is.list(ora_res) && "result" %in% names(ora_res)) {
    df <- ora_res$result
    if (!is.null(df) && "source" %in% colnames(df) && nrow(df) > 0) {
      return(df$source[1])
    }
  } else if (
    is.data.frame(ora_res) &&
      "source" %in% colnames(ora_res) &&
      nrow(ora_res) > 0
  ) {
    return(ora_res$source[1])
  }
  return(NULL)
}

# Helper: scientific notation label formatter (plain text, e.g. "1.0e-69")
.sci_label <- function(x) {
  ifelse(is.na(x), NA_character_, formatC(x, format = "e", digits = 1))
}

# Helper: superscript-style scientific notation labels (e.g. 10^-69)
.sci_label_expr <- function(x) {
  parse(
    text = ifelse(
      is.na(x) | x <= 0,
      "NA",
      paste0("10^{", floor(log10(x)), "}")
    )
  )
}

# Helper: wrap long text to a target width
.wrap_text <- function(x, width = 40) {
  vapply(
    x,
    function(s) {
      paste(strwrap(s, width = width), collapse = "\n")
    },
    character(1),
    USE.NAMES = FALSE
  )
}

# Helper: Add alternating background stripes for discrete y-axes
.add_stripes <- function(n_levels) {
  if (n_levels <= 1) return(NULL)
  idx <- seq(1, n_levels, by = 2)
  lapply(idx, function(i) {
    ggplot2::annotate(
      "rect",
      xmin = -Inf,
      xmax = Inf,
      ymin = i - 0.5,
      ymax = i + 0.5,
      fill = "grey93",
      color = NA,
      alpha = 0.5
    )
  })
}

# Standard cowplot-style theme matching vizVolcano.R used across all plots
.theme_enrichment <- function(border_width = 0.2, full_border = TRUE) {
  ggplot2::theme_classic(base_size = 13) +
    ggplot2::theme(
      # Title
      plot.title = ggplot2::element_text(hjust = 0.5),
      # Axes
      axis.line = if (full_border) {
        ggplot2::element_blank()
      } else {
        ggplot2::element_line(
          color = "black",
          linewidth = border_width
        )
      },
      panel.border = if (full_border) {
        ggplot2::element_rect(
          color = "black",
          fill = NA,
          linewidth = border_width
        )
      } else {
        ggplot2::element_blank()
      },
      # Match tick label size to axis title size
      axis.text = ggplot2::element_text(size = 13, color = "black"),
      axis.title = ggplot2::element_text(size = 13, color = "black"),
      axis.ticks = ggplot2::element_line(
        color = "black",
        linewidth = border_width
      ),
      axis.ticks.length = ggplot2::unit(4, "pt"),
      # No grid at all
      panel.grid.major = ggplot2::element_blank(),
      panel.grid.minor = ggplot2::element_blank()
    )
}


# ============================================================================
# Plotting functions: ORA
# ============================================================================

.viz_ora_bar <- function(
  up_data,
  dn_data,
  n,
  geneset_label = NULL,
  pvalue_type = "padj",
  label_wrap = 40,
  border_width = 0.2,
  full_border = TRUE,
  xlim = NULL,
  ylim = NULL,
  ...
) {
  pv_col <- if (pvalue_type == "pvalue") "pval" else "padj"
  pv_label <- if (pvalue_type == "pvalue") expression(italic("P-value")) else expression(italic("FDR"))
  up_top <- .filter_top_ora(up_data, n)
  dn_top <- .filter_top_ora(dn_data, n)

  if (!is.null(up_top)) {
    up_top$direction <- "Up"
    up_top$score <- -log10(up_top[[pv_col]])
    up_top$term_name <- .wrap_text(up_top$term_name, width = label_wrap)
    up_top$plot_label <- up_top$term_name
  }
  if (!is.null(dn_top)) {
    dn_top$direction <- "Down"
    dn_top$score <- log10(dn_top[[pv_col]])
    dn_top$term_name <- .wrap_text(dn_top$term_name, width = label_wrap)
    dn_top$plot_label <- dn_top$term_name
  }

  # Handle shared terms: make labels unique so they plot separately
  if (!is.null(up_top) && !is.null(dn_top)) {
    shared <- intersect(up_top$term_name, dn_top$term_name)
    if (length(shared) > 0) {
      up_top$plot_label[up_top$term_name %in% shared] <-
        paste0(up_top$term_name[up_top$term_name %in% shared], "\u200B")
      dn_top$plot_label[dn_top$term_name %in% shared] <-
        paste0(dn_top$term_name[dn_top$term_name %in% shared], "\u200C")
    }
  }

  plot_data <- rbind(up_top, dn_top)
  if (is.null(plot_data) || nrow(plot_data) == 0) {
    stop("No data to plot.")
  }

  plot_data <- plot_data[order(plot_data$score), ]
  plot_data$plot_label <- factor(
    plot_data$plot_label,
    levels = unique(plot_data$plot_label)
  )

  max_score <- max(abs(plot_data$score), na.rm = TRUE)

  ylab <- geneset_label

  # Build text nudge for labels next to bars
  plot_data$hjust <- ifelse(plot_data$direction == "Up", 1, 0)
  plot_data$nudge <- ifelse(plot_data$direction == "Up", -0.3, 0.3)

  if (is.null(xlim)) {
    limits_x <- c(-max_score * 1.05, max_score * 1.05)
  } else {
    limits_x <- xlim
  }

  p <- ggplot2::ggplot(
    plot_data,
    ggplot2::aes(x = score, y = plot_label, fill = direction)
  ) +
    .add_stripes(length(levels(plot_data$plot_label))) +
    ggplot2::geom_col(width = 0.7) +
    ggplot2::geom_text(
      ggplot2::aes(x = nudge, label = term_name, hjust = hjust),
      size = 3.5,
      color = "black"
    ) +
    ggplot2::scale_fill_manual(
      values = c("Up" = "#E41A1C", "Down" = "#1F78B4"),
      guide = "none"
    ) +
    ggplot2::labs(
      x = bquote("-log"[10] ~ .(pv_label)),
      y = ylab
    ) +
    ggplot2::scale_x_continuous(
      limits = limits_x,
      labels = function(x) abs(round(x, 1))
    ) +
    .theme_enrichment(border_width = border_width, full_border = full_border) +
    ggplot2::theme(
      axis.text.y = ggplot2::element_blank(),
      axis.ticks.y = ggplot2::element_blank()
    )

  if (!is.null(ylim)) {
    p <- p + ggplot2::coord_cartesian(ylim = ylim)
  }
  p
}


.viz_ora_dot <- function(
  up_data,
  dn_data,
  n,
  pvalue_type = "padj",
  label_wrap = 40,
  border_width = 0.2,
  full_border = TRUE,
  xlim = NULL,
  ylim = NULL,
  ...
) {
  pv_col <- if (pvalue_type == "pvalue") "pval" else "padj"
  pv_label <- if (pvalue_type == "pvalue") expression(italic("P-value")) else expression(italic("FDR"))
  if (!requireNamespace("patchwork", quietly = TRUE)) {
    stop(
      "Package 'patchwork' is required to combine dot plots. ",
      "Install it with: install.packages('patchwork')"
    )
  }

  up_top <- .filter_top_ora(up_data, n)
  dn_top <- .filter_top_ora(dn_data, n)

  .make_panel <- function(df, title, color) {
    if (is.null(df) || nrow(df) == 0) {
      return(
        ggplot2::ggplot() + ggplot2::theme_void() + ggplot2::ggtitle(title)
      )
    }

    # Wrap term names
    df$term_name <- .wrap_text(df$term_name, width = label_wrap)

    # Order by gene ratio (ascending so highest ratio at the top)
    df <- df[order(df$ratio), ]
    df$term_name <- factor(df$term_name, levels = unique(df$term_name))

    pv_vals <- df[[pv_col]]
    p <- ggplot2::ggplot(df, ggplot2::aes(x = ratio, y = term_name)) +
      .add_stripes(length(levels(df$term_name))) +
      ggplot2::geom_point(
        ggplot2::aes(size = count, fill = pv_vals),
        shape = 21,
        color = "black",
        stroke = 0.5
      ) +
      ggplot2::scale_fill_gradientn(
        colors = c(color, "#FFFFFF"),
        name = pv_label,
        trans = "log10",
        labels = .sci_label_expr,
        guide = ggplot2::guide_colorbar(reverse = TRUE, order = 1)
      ) +
      ggplot2::scale_size_continuous(
        range = c(3, 8),
        name = "Gene Count",
        guide = ggplot2::guide_legend(order = 2)
      ) +
      ggplot2::labs(x = "Gene Ratio", y = NULL, title = title) +
      .theme_enrichment(border_width = border_width, full_border = full_border) +
      ggplot2::theme(
        plot.title = ggplot2::element_text(hjust = 0.5, face = "bold")
      )

    if (!is.null(xlim) || !is.null(ylim)) {
      p <- p + ggplot2::coord_cartesian(xlim = xlim, ylim = ylim)
    }
    p
  }

  p_up <- .make_panel(up_top, "Up-regulated", "#E41A1C")
  p_dn <- .make_panel(dn_top, "Down-regulated", "#1F78B4")

  # Combine using patchwork
  p_combined <- p_up + p_dn + patchwork::plot_layout(ncol = 2)
  p_combined
}


# ============================================================================
# Plotting functions: GSEA (fgsea)
# ============================================================================

.viz_gsea_volcano <- function(
  df,
  top_n_labels = 5,
  label_terms = NULL,
  pvalue_type = "padj",
  label_wrap = 40,
  border_width = 0.2,
  full_border = TRUE,
  xlim = NULL,
  ylim = NULL,
  ...
) {
  pv_col <- if (pvalue_type == "pvalue") "pval" else "padj"
  pv_label <- if (pvalue_type == "pvalue") expression(italic("P-value")) else expression(italic("FDR"))
  if (is.null(df) || nrow(df) == 0) {
    stop("No fgsea results to plot.")
  }

  if (!requireNamespace("ggrepel", quietly = TRUE)) {
    stop(
      "Package 'ggrepel' is required for labelling terms. ",
      "Install it with: install.packages('ggrepel')"
    )
  }

  plot_data <- df
  plot_data$nlog_pv <- -log10(plot_data[[pv_col]])

  # Cap infinite values
  max_val <- max(
    plot_data$nlog_pv[is.finite(plot_data$nlog_pv)],
    na.rm = TRUE
  )
  plot_data$nlog_pv[is.infinite(plot_data$nlog_pv)] <- max_val * 1.1

  # Determine significance categories (always use padj for significance call)
  plot_data$sig <- "Not Significant"
  sig_pos <- plot_data$padj < 0.05 & plot_data$NES > 0
  sig_neg <- plot_data$padj < 0.05 & plot_data$NES < 0
  plot_data$sig[sig_pos] <- "Significant (Positive)"
  plot_data$sig[sig_neg] <- "Significant (Negative)"
  plot_data$sig <- factor(
    plot_data$sig,
    levels = c(
      "Significant (Positive)",
      "Significant (Negative)",
      "Not Significant"
    )
  )

  sig_colors <- c(
    "Significant (Positive)" = "#E41A1C",
    "Significant (Negative)" = "#1F78B4",
    "Not Significant" = "grey70"
  )

  # Identify terms to label (rank by the selected p-value type)
  pos_df <- plot_data[sig_pos, ]
  pos_df <- pos_df[order(pos_df[[pv_col]]), ]
  top_pos_terms <- utils::head(pos_df$term_name, top_n_labels)

  neg_df <- plot_data[sig_neg, ]
  neg_df <- neg_df[order(neg_df[[pv_col]]), ]
  top_neg_terms <- utils::head(neg_df$term_name, top_n_labels)

  all_label_terms <- unique(c(top_pos_terms, top_neg_terms, label_terms))
  plot_data$label <- ifelse(
    plot_data$term_name %in% all_label_terms,
    .wrap_text(plot_data$term_name, width = label_wrap),
    NA_character_
  )

  y_range <- diff(range(plot_data$nlog_pv[is.finite(plot_data$nlog_pv)], na.rm = TRUE))
  if (is.na(y_range) || y_range == 0) y_range <- 1
  nudge_val <- y_range * 0.08

  p <- ggplot2::ggplot(plot_data, ggplot2::aes(x = NES, y = nlog_pv)) +
    ggplot2::geom_hline(
      yintercept = -log10(0.05),
      linetype = "dashed",
      color = "grey40",
      linewidth = 0.5
    ) +
    ggplot2::geom_vline(
      xintercept = 0,
      linetype = "dashed",
      color = "grey40",
      linewidth = 0.5
    ) +
    ggplot2::geom_point(
      ggplot2::aes(size = size, fill = sig),
      shape = 21,
      color = "black",
      stroke = 0.3,
      alpha = 0.8
    ) +
    ggplot2::scale_fill_manual(values = sig_colors, guide = "none") +
    ggplot2::scale_color_manual(values = sig_colors, guide = "none") +
    ggplot2::scale_size_continuous(range = c(1, 5), name = "Gene count") +
    ggplot2::scale_y_continuous(
      expand = ggplot2::expansion(mult = c(0.02, 0.12))
    ) +
    ggrepel::geom_text_repel(
      ggplot2::aes(label = label, color = sig),
      size = 3.5,
      nudge_y = nudge_val,
      vjust = 0,
      max.overlaps = 20,
      box.padding = 0.4,
      point.padding = 0.2,
      segment.size = 0.3,
      show.legend = FALSE,
      na.rm = TRUE
    ) +
    ggplot2::labs(
      x = "Normalized Enrichment Score",
      y = bquote("-log"[10] ~ .(pv_label))
    ) +
    .theme_enrichment(border_width = border_width, full_border = full_border) +
    ggplot2::theme(
      legend.position = "bottom",
      legend.title = ggplot2::element_text(size = 12),
      legend.text = ggplot2::element_text(size = 11)
    )

  if (!is.null(xlim)) {
    p <- p + ggplot2::coord_cartesian(xlim = xlim)
  }
  if (!is.null(ylim)) {
    p <- p + ggplot2::coord_cartesian(ylim = ylim)
  }
  p
}


.viz_gsea_bar <- function(
  df,
  n,
  geneset_label = NULL,
  pvalue_type = "padj",
  label_wrap = 40,
  border_width = 0.2,
  full_border = TRUE,
  xlim = NULL,
  ylim = NULL,
  ...
) {
  pv_col <- if (pvalue_type == "pvalue") "pval" else "padj"
  pv_label <- if (pvalue_type == "pvalue") expression(italic("P-value")) else expression(italic("FDR"))
  if (is.null(df) || nrow(df) == 0) {
    stop("No fgsea results to plot.")
  }

  # Filter significant (always use padj for filtering)
  sig_df <- df[df$padj < 0.05, , drop = FALSE]
  if (nrow(sig_df) == 0) {
    stop("No significant terms (padj < 0.05) to plot.")
  }
  # Select p-value column for color mapping
  sig_df$.pv <- sig_df[[pv_col]]

  # Top N most significant with positive NES
  pos_df <- sig_df[sig_df$NES > 0, , drop = FALSE]
  pos_df <- pos_df[order(pos_df[[pv_col]]), ]
  if (nrow(pos_df) > n) {
    pos_df <- pos_df[1:n, ]
  }

  # Top N most significant with negative NES
  neg_df <- sig_df[sig_df$NES < 0, , drop = FALSE]
  neg_df <- neg_df[order(neg_df[[pv_col]]), ]
  if (nrow(neg_df) > n) {
    neg_df <- neg_df[1:n, ]
  }

  bar_df <- rbind(pos_df, neg_df)
  if (nrow(bar_df) == 0) {
    stop("No terms to plot.")
  }

  bar_df$term_name <- .wrap_text(bar_df$term_name, width = label_wrap)

  # Order by NES for aesthetic divergent bar plotting
  bar_df <- bar_df[order(bar_df$NES), ]
  bar_df$y_pos <- factor(seq_len(nrow(bar_df)))

  # Symmetric x-axis
  max_nes <- max(abs(bar_df$NES), na.rm = TRUE)

  # Text labels next to bars (like ORA bar)
  bar_df$hjust <- ifelse(bar_df$NES > 0, 1, 0)
  bar_df$text_x <- ifelse(bar_df$NES > 0, -0.02 * max_nes, 0.02 * max_nes)

  ylab <- geneset_label

  if (is.null(xlim)) {
    limits_x <- c(-max_nes * 1.05, max_nes * 1.05)
  } else {
    limits_x <- xlim
  }

  p <- ggplot2::ggplot(bar_df, ggplot2::aes(x = NES, y = y_pos, fill = .pv)) +
    .add_stripes(length(levels(bar_df$y_pos))) +
    ggplot2::geom_col(width = 0.7, color = "black", linewidth = 0.2) +
    ggplot2::geom_text(
      ggplot2::aes(x = text_x, label = term_name, hjust = hjust),
      size = 3.5,
      color = "black"
    ) +
    ggplot2::scale_fill_gradientn(
      colors = c("#E41A1C", "#FB9A99", "#A6CEE3", "#1F78B4"),
      name = pv_label,
      trans = "log10",
      labels = .sci_label_expr,
      guide = ggplot2::guide_colorbar(reverse = TRUE)
    ) +
    ggplot2::labs(
      x = "Normalized Enrichment Score",
      y = ylab
    ) +
    ggplot2::scale_x_continuous(
      limits = limits_x
    ) +
    .theme_enrichment(border_width = border_width, full_border = full_border) +
    ggplot2::theme(
      axis.text.y = ggplot2::element_blank(),
      axis.ticks.y = ggplot2::element_blank(),
      legend.position = "right"
    )

  if (!is.null(ylim)) {
    p <- p + ggplot2::coord_cartesian(ylim = ylim)
  }

  p
}


.viz_gsea_ridge <- function(
  df,
  ranks,
  n,
  pvalue_type = "padj",
  label_wrap = 40,
  border_width = 0.2,
  full_border = TRUE,
  xlim = NULL,
  ylim = NULL,
  ...
) {
  pv_col <- if (pvalue_type == "pvalue") "pval" else "padj"
  pv_label <- if (pvalue_type == "pvalue") expression(italic("P-value")) else expression(italic("FDR"))
  if (!requireNamespace("ggridges", quietly = TRUE)) {
    stop(
      "Package 'ggridges' is required for ridge plots. ",
      "Install it with: install.packages('ggridges')"
    )
  }

  if (is.null(df) || nrow(df) == 0) {
    stop("No fgsea results to plot.")
  }
  # Filter significant (always use padj for filtering)
  sig_df <- df[df$padj < 0.05, , drop = FALSE]
  if (nrow(sig_df) == 0) {
    stop("No significant terms (padj < 0.05) to plot.")
  }

  # Top N most significant with positive NES
  pos_df <- sig_df[sig_df$NES > 0, , drop = FALSE]
  pos_df <- pos_df[order(pos_df[[pv_col]]), ]
  if (nrow(pos_df) > n) {
    pos_df <- pos_df[1:n, ]
  }

  # Top N most significant with negative NES
  neg_df <- sig_df[sig_df$NES < 0, , drop = FALSE]
  neg_df <- neg_df[order(neg_df[[pv_col]]), ]
  if (nrow(neg_df) > n) {
    neg_df <- neg_df[1:n, ]
  }

  ridge_df <- rbind(pos_df, neg_df)
  if (nrow(ridge_df) == 0) {
    stop("No terms to plot.")
  }

  ridge_df$term_name <- .wrap_text(ridge_df$term_name, width = label_wrap)

  # Explode leadingEdge list into long format
  long_list <- lapply(seq_len(nrow(ridge_df)), function(i) {
    genes <- ridge_df$leadingEdge[[i]]
    data.frame(
      term_name = rep(ridge_df$term_name[i], length(genes)),
      .pv = rep(ridge_df[[pv_col]][i], length(genes)),
      NES = rep(ridge_df$NES[i], length(genes)),
      gene = genes,
      stringsAsFactors = FALSE
    )
  })
  long_df <- do.call(rbind, long_list)

  # Identify gene and LFC columns in ranks dynamically
  if (is.vector(ranks) && !is.list(ranks)) {
    lfc_map <- stats::setNames(unname(ranks), names(ranks))
  } else if (is.data.frame(ranks)) {
    # Find gene column
    gene_candidates <- c("symbol", "Symbol", "gene", "Gene", "gene_name", "Gene_Name", "gene_symbol")
    gene_col <- intersect(gene_candidates, colnames(ranks))
    if (length(gene_col) == 0) {
      sample_genes <- unlist(ridge_df$leadingEdge)
      overlaps <- sapply(colnames(ranks), function(col) sum(as.character(ranks[[col]]) %in% sample_genes))
      gene_col <- names(which.max(overlaps))
    } else {
      gene_col <- gene_col[1]
    }

    # Find lfc column
    lfc_candidates <- c("log2FoldChange", "logFC", "logfc", "lfc", "LFC", "rank")
    lfc_col <- intersect(lfc_candidates, colnames(ranks))
    if (length(lfc_col) == 0) {
      num_cols <- names(which(sapply(ranks, is.numeric)))
      lfc_col <- if (length(num_cols) > 0) num_cols[1] else colnames(ranks)[1]
    } else {
      lfc_col <- lfc_col[1]
    }

    lfc_map <- stats::setNames(ranks[[lfc_col]], as.character(ranks[[gene_col]]))
  } else {
    stop("'ranks' must be a named vector or data.frame.")
  }

  long_df$LFC <- lfc_map[long_df$gene]

  # Remove NAs in case of mismatches
  long_df <- long_df[!is.na(long_df$LFC), ]

  # Order by NES (positive at top, negative at bottom)
  ridge_df <- ridge_df[order(ridge_df$NES), ]

  # Use integer y positions; factor for ordering
  ridge_df$y_pos <- seq_len(nrow(ridge_df))
  y_map <- stats::setNames(ridge_df$y_pos, ridge_df$term_name)
  long_df$y_pos <- y_map[long_df$term_name]
  long_df$y_pos <- factor(long_df$y_pos, levels = as.character(ridge_df$y_pos))

  # Build label data frame for geom_text
  lfc_range <- range(long_df$LFC, na.rm = TRUE)
  label_df <- data.frame(
    y_pos = factor(ridge_df$y_pos, levels = as.character(ridge_df$y_pos)),
    term_name = ridge_df$term_name,
    NES = ridge_df$NES,
    stringsAsFactors = FALSE
  )
  label_df$hjust <- ifelse(label_df$NES > 0, 1, 0)
  nudge_amount <- diff(lfc_range) * 0.01
  label_df$text_x <- ifelse(label_df$NES > 0, -nudge_amount, nudge_amount)

  p <- ggplot2::ggplot(long_df, ggplot2::aes(x = LFC, y = y_pos, fill = .pv)) +
    .add_stripes(length(levels(long_df$y_pos))) +
    ggridges::geom_density_ridges(
      ggplot2::aes(point_color = .pv),
      jittered_points = TRUE,
      position = ggridges::position_points_jitter(width = 0.05, height = 0),
      point_shape = '|',
      point_size = 3,
      point_alpha = 1,
      alpha = 0.7,
      rel_min_height = 0.01
    ) +
    ggplot2::geom_text(
      data = label_df,
      ggplot2::aes(x = text_x, y = y_pos, label = term_name, hjust = hjust),
      size = 3.5,
      color = "black",
      inherit.aes = FALSE
    ) +
    ggplot2::scale_fill_gradientn(
      colors = c("#E41A1C", "#FB9A99", "white", "#A6CEE3", "#1F78B4"),
      name = pv_label,
      trans = "log10",
      labels = .sci_label_expr,
      guide = ggplot2::guide_colorbar(reverse = TRUE),
      aesthetics = c("fill", "point_color")
    ) +
    ggplot2::geom_vline(xintercept = 0, linetype = "dashed", color = "black") +
    ggplot2::labs(
      x = bquote(log[2] * "(Fold Change)"),
      y = NULL
    ) +
    .theme_enrichment(border_width = border_width, full_border = full_border) +
    ggplot2::theme(
      axis.text.y = ggplot2::element_blank(),
      axis.ticks.y = ggplot2::element_blank(),
      legend.position = "right"
    )

  if (!is.null(xlim)) {
    p <- p + ggplot2::coord_cartesian(xlim = xlim)
  }
  if (!is.null(ylim)) {
    p <- p + ggplot2::coord_cartesian(ylim = ylim)
  }
  p
}
