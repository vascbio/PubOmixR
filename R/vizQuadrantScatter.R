#' Create a Quadrant Scatter Plot Comparing Two DESeq2 Results
#'
#' Generates a scatter plot comparing the log2FoldChanges of two differential
#' expression result tables (e.g., from DESeq2). Genes are categorized into 9
#' groups based on their significance and direction of change in both datasets.
#'
#' @param df1 A \code{data.frame} of the first DESeq2 results.
#' @param df2 A \code{data.frame} of the second DESeq2 results.
#' @param name1 Character. Name for the first dataset (used for x-axis).
#'   Default is \code{"Dataset 1"}.
#' @param name2 Character. Name for the second dataset (used for y-axis).
#'   Default is \code{"Dataset 2"}.
#' @param merge_by Character. Column name to merge the two datasets on
#'   (e.g., \code{"Symbol"} or \code{"gene_id"}). Default is \code{"Symbol"}.
#' @param padj_col Character. Column name for adjusted p-values.
#'   Default is \code{"padj"}.
#' @param logfc_col Character. Column name for log2 fold changes.
#'   Default is \code{"log2FoldChange"}.
#' @param baseMean_col Character. Column name for base mean expression.
#'   Default is \code{"baseMean"}.
#' @param baseMean_cutoff Numeric. Minimum \code{baseMean} value to include a
#'   gene in the plot. Default is \code{0} (no filtering).
#' @param padj_cutoff Numeric. Adjusted p-value cutoff for significance.
#'   Default is \code{0.05}.
#' @param logfc_cutoff Numeric. Absolute log2 fold change cutoff for
#'   significance. Default is \code{1}.
#' @param palette Character string or character vector. Predefined palettes
#'   include \code{"default"} (matching \code{vizVolcano}), \code{"npg"} (Nature
#'   Publishing Group), \code{"aaas"} (Science/AAAS), and \code{"d3"} (D3 Category10).
#'   Alternatively, a vector of 9 colors (named or in standard category order)
#'   can be provided. Default is \code{"default"}.
#' @param features_to_label Character vector. Specific genes to label.
#'   If provided, overrides \code{top_n_labels}. Default is \code{NULL}.
#' @param top_n_labels Integer. Number of top significant genes to label in
#'   each quadrant. Default is \code{5}.
#' @param show_counts Logical. Whether to append gene counts to the legend labels.
#'   Default is \code{TRUE}.
#' @param point_size Numeric. Size of the scatter points. Default is \code{1.2}.
#' @param point_alpha Numeric. Transparency of the points. Default is \code{0.7}.
#' @param label_size Numeric. Font size for feature labels. Default is \code{3}.
#' @param border_width Numeric. Line width for axis lines and ticks.
#'   Default is \code{0.4}.
#' @param full_border Logical. If \code{TRUE}, use a fully closed box border.
#'   If \code{FALSE}, use half open (L-shaped) border. Default is \code{TRUE}.
#' @param title Character. Plot title. Default is \code{"Quadrant Scatter Plot"}.
#' @param return_df Logical. If \code{TRUE}, returns the merged \code{data.frame}
#'   used for plotting instead of the ggplot object. Default is \code{FALSE}.
#'
#' @return A \code{ggplot} object (invisibly), or a \code{data.frame} if
#'   \code{return_df = TRUE}.
#'
#' @export
vizQuadrantScatter <- function(
  df1,
  df2,
  name1 = "Dataset 1",
  name2 = "Dataset 2",
  merge_by = "Symbol",
  padj_col = "padj",
  logfc_col = "log2FoldChange",
  baseMean_col = "baseMean",
  baseMean_cutoff = 0,
  padj_cutoff = 0.05,
  logfc_cutoff = 1,
  palette = "default",
  features_to_label = NULL,
  top_n_labels = 5,
  show_counts = TRUE,
  point_size = 1.2,
  point_alpha = 0.7,
  label_size = 3,
  border_width = 0.4,
  full_border = TRUE,
  title = "Quadrant Scatter Plot",
  return_df = FALSE
) {
  # ── Check required packages ───────────────────────────────────────────────
  if (!requireNamespace("ggplot2", quietly = TRUE)) {
    stop("Package 'ggplot2' is required.")
  }
  if (!requireNamespace("ggrepel", quietly = TRUE)) {
    stop("Package 'ggrepel' is required for labeling.")
  }

  # ── Validate inputs ─────────────────────────────────────────────────────
  if (!merge_by %in% colnames(df1) || !merge_by %in% colnames(df2)) {
    stop("Merge column '", merge_by, "' must exist in both dataframes.")
  }
  has_basemean <- baseMean_col %in% colnames(df1) && baseMean_col %in% colnames(df2)
  cols_needed <- c(padj_col, logfc_col)
  if (baseMean_cutoff > 0) {
    if (!has_basemean) stop("Column '", baseMean_col, "' not found for baseMean_cutoff filtering.")
    cols_needed <- c(cols_needed, baseMean_col)
  }
  for (col in cols_needed) {
    if (!col %in% colnames(df1)) stop("Column '", col, "' not found in df1.")
    if (!col %in% colnames(df2)) stop("Column '", col, "' not found in df2.")
  }

  # ── Filter by baseMean if requested ─────────────────────────────────────
  if (baseMean_cutoff > 0) {
    df1 <- df1[!is.na(df1[[baseMean_col]]) & df1[[baseMean_col]] > baseMean_cutoff, ]
    df2 <- df2[!is.na(df2[[baseMean_col]]) & df2[[baseMean_col]] > baseMean_cutoff, ]
  }

  # ── Merge datasets ──────────────────────────────────────────────────────
  cols1 <- c(merge_by, padj_col, logfc_col)
  cols2 <- c(merge_by, padj_col, logfc_col)
  if (has_basemean) {
    cols1 <- c(cols1, baseMean_col)
    cols2 <- c(cols2, baseMean_col)
  }
  
  df1_sub <- df1[, cols1, drop = FALSE]
  df2_sub <- df2[, cols2, drop = FALSE]
  
  if (has_basemean) {
    colnames(df1_sub) <- c(merge_by, "padj_1", "logfc_1", "baseMean_1")
    colnames(df2_sub) <- c(merge_by, "padj_2", "logfc_2", "baseMean_2")
  } else {
    colnames(df1_sub) <- c(merge_by, "padj_1", "logfc_1")
    colnames(df2_sub) <- c(merge_by, "padj_2", "logfc_2")
  }

  merged <- merge(df1_sub, df2_sub, by = merge_by, all = FALSE)
  merged <- merged[complete.cases(merged[, c("padj_1", "logfc_1", "padj_2", "logfc_2")]), ]

  if (has_basemean) {
    merged$baseMean_1[is.na(merged$baseMean_1)] <- 0
    merged$baseMean_2[is.na(merged$baseMean_2)] <- 0
    merged$avg_baseMean <- (merged$baseMean_1 + merged$baseMean_2) / 2
    merged$log10_baseMean <- log10(merged$avg_baseMean + 1)
  }

  # ── Classify genes ──────────────────────────────────────────────────────
  # Helper to define direction in one dataset
  get_dir <- function(padj, logfc) {
    res <- rep("NS", length(padj))
    sig <- padj < padj_cutoff
    res[sig & logfc > logfc_cutoff] <- "Up"
    res[sig & logfc < -logfc_cutoff] <- "Down"
    res
  }

  merged$dir1 <- get_dir(merged$padj_1, merged$logfc_1)
  merged$dir2 <- get_dir(merged$padj_2, merged$logfc_2)

  merged$Category <- factor(paste(merged$dir1, merged$dir2, sep = "_"),
    levels = c(
      "Up_Up", "Down_Down", "Up_Down", "Down_Up",
      "Up_NS", "Down_NS", "NS_Up", "NS_Down", "NS_NS"
    )
  )

  # Define readable labels
  cat_labels <- c(
    "Up_Up" = "Up in both",
    "Down_Down" = "Down in both",
    "Up_Down" = sprintf("Up %s, Down %s", name1, name2),
    "Down_Up" = sprintf("Down %s, Up %s", name1, name2),
    "Up_NS" = sprintf("Up %s only", name1),
    "Down_NS" = sprintf("Down %s only", name1),
    "NS_Up" = sprintf("Up %s only", name2),
    "NS_Down" = sprintf("Down %s only", name2),
    "NS_NS" = "Not Significant"
  )
  
  merged$Group <- factor(cat_labels[as.character(merged$Category)], levels = cat_labels)

  if (show_counts) {
    counts <- as.numeric(table(merged$Group))
    new_labels <- sprintf("%s (%d)", cat_labels, counts)
    names(new_labels) <- names(cat_labels)
    levels(merged$Group) <- new_labels
    cat_labels <- new_labels
  }

  # ── Define Color Map ────────────────────────────────────────────────────
  if (is.character(palette) && length(palette) == 1) {
    pal_choice <- tolower(palette)
    if (pal_choice %in% c("default", "volcano", "paired")) {
      color_map <- c(
        "#E41A1C", # Up in both (Volcano Red)
        "#1F78B4", # Down in both (Volcano Blue)
        "#FF7F00", # Up 1, Down 2 (Orange)
        "#6A3D9A", # Down 1, Up 2 (Purple)
        "#FB9A99", # Up 1 only (Volcano Light Red)
        "#A6CEE3", # Down 1 only (Volcano Light Blue)
        "#33A02C", # Up 2 only (Green)
        "#B2DF8A", # Down 2 only (Light Green)
        "grey85"   # NS (Grey)
      )
    } else if (pal_choice == "npg") {
      color_map <- c(
        "#E64B35", # Up in both (NPG Red)
        "#4DBBD5", # Down in both (NPG Light Blue)
        "#F39B7F", # Up 1, Down 2 (NPG Peach)
        "#B09C85", # Down 1, Up 2 (NPG Tan)
        "#00A087", # Up 1 only (NPG Teal)
        "#91D1C2", # Down 1 only (NPG Light Teal)
        "#7E6148", # Up 2 only (NPG Brown)
        "#8491B4", # Down 2 only (NPG Blue Grey)
        "grey85"   # NS (Grey)
      )
    } else if (pal_choice == "aaas") {
      color_map <- c(
        "#EE0000", # Up in both (AAAS Red)
        "#3B4992", # Down in both (AAAS Blue)
        "#631879", # Up 1, Down 2 (AAAS Purple)
        "#A20056", # Down 1, Up 2 (AAAS Magenta)
        "#008B45", # Up 1 only (AAAS Green)
        "#008280", # Down 1 only (AAAS Teal)
        "#5F559B", # Up 2 only (AAAS Slate)
        "#BB0021", # Down 2 only (AAAS Dark Red)
        "grey85"   # NS (Grey)
      )
    } else if (pal_choice == "d3") {
      color_map <- c(
        "#D62728", # Up in both (D3 Red)
        "#1F77B4", # Down in both (D3 Blue)
        "#9467BD", # Up 1, Down 2 (D3 Purple)
        "#E377C2", # Down 1, Up 2 (D3 Pink)
        "#2CA02C", # Up 1 only (D3 Green)
        "#17BECF", # Down 1 only (D3 Cyan)
        "#FF7F0E", # Up 2 only (D3 Orange)
        "#8C564B", # Down 2 only (D3 Brown)
        "grey85"   # NS (Grey)
      )
    } else {
      stop(
        "Unknown palette '", palette, "'. Choose from 'default', 'npg', 'aaas', 'd3', ",
        "or provide a vector of ", length(cat_labels), " colors."
      )
    }
    names(color_map) <- cat_labels
  } else if (is.character(palette) && length(palette) >= length(cat_labels)) {
    color_map <- palette
    if (is.null(names(color_map))) {
      names(color_map) <- cat_labels
    }
  } else {
    stop(
      "'palette' must be one of 'default', 'npg', 'aaas', 'd3', ",
      "or a vector of at least ", length(cat_labels), " colors."
    )
  }

  # ── Labeling ────────────────────────────────────────────────────────────
  merged$label <- ""
  if (!is.null(features_to_label)) {
    idx <- merged[[merge_by]] %in% features_to_label
    merged$label[idx] <- as.character(merged[[merge_by]][idx])
  } else if (top_n_labels > 0) {
    # Label top N by euclidean distance from origin in logFC space
    merged$dist <- sqrt(merged$logfc_1^2 + merged$logfc_2^2)
    to_label <- c()
    for (cat in levels(merged$Category)) {
      if (cat == "NS_NS") next
      sub_df <- merged[merged$Category == cat, ]
      if (nrow(sub_df) > 0) {
        sub_df <- sub_df[order(sub_df$dist, decreasing = TRUE), ]
        n_take <- min(nrow(sub_df), top_n_labels)
        to_label <- c(to_label, sub_df[[merge_by]][1:n_take])
      }
    }
    idx <- merged[[merge_by]] %in% to_label
    merged$label[idx] <- as.character(merged[[merge_by]][idx])
  }

  # Plot NS behind significant ones, and "Up/Down in both" on top of all others
  merged <- merged[order(merged$Category != "NS_NS", merged$Category %in% c("Up_Up", "Down_Down")), ]

  # ── Plot ────────────────────────────────────────────────────────────────
  xlab_val <- if (!is.null(name1) && nzchar(name1)) {
    bquote(log[2]*"(Fold Change)" ~ "(" * .(name1) * ")")
  } else {
    bquote(log[2]*"(Fold Change)")
  }

  ylab_val <- if (!is.null(name2) && nzchar(name2)) {
    bquote(log[2]*"(Fold Change)" ~ "(" * .(name2) * ")")
  } else {
    bquote(log[2]*"(Fold Change)")
  }

  p <- ggplot2::ggplot(merged, ggplot2::aes(x = .data$logfc_1, y = .data$logfc_2, color = .data$Group)) +
    ggplot2::geom_hline(yintercept = 0, linetype = "dashed", color = "grey40", linewidth = 0.5) +
    ggplot2::geom_vline(xintercept = 0, linetype = "dashed", color = "grey40", linewidth = 0.5) +
    ggplot2::geom_hline(yintercept = c(-logfc_cutoff, logfc_cutoff), linetype = "dotted", color = "grey60", linewidth = 0.5) +
    ggplot2::geom_vline(xintercept = c(-logfc_cutoff, logfc_cutoff), linetype = "dotted", color = "grey60", linewidth = 0.5) +
    (if (has_basemean) {
      ggplot2::geom_point(ggplot2::aes(size = .data$log10_baseMean), alpha = point_alpha)
    } else {
      ggplot2::geom_point(alpha = point_alpha, size = point_size)
    }) +
    ggplot2::scale_color_manual(values = color_map, drop = TRUE) +
    (if (has_basemean) ggplot2::scale_size_continuous(name = bquote(log[10]("MeanExpression")), range = c(0.15, 3)) else NULL) +
    ggplot2::labs(
      title = title,
      x = xlab_val,
      y = ylab_val,
      color = NULL
    ) +
    ggplot2::theme_classic(base_size = 13) +
    ggplot2::theme(
      plot.title = ggplot2::element_text(hjust = 0.5),
      axis.line = if (full_border) {
        ggplot2::element_blank()
      } else {
        ggplot2::element_line(color = "black", linewidth = border_width)
      },
      panel.border = if (full_border) {
        ggplot2::element_rect(color = "black", fill = NA, linewidth = border_width)
      } else {
        ggplot2::element_blank()
      },
      axis.text = ggplot2::element_text(size = 13, color = "black"),
      axis.ticks = ggplot2::element_line(color = "black", linewidth = border_width),
      axis.ticks.length = ggplot2::unit(4, "pt"),
      panel.grid.major = ggplot2::element_blank(),
      panel.grid.minor = ggplot2::element_blank(),
      legend.position = "right"
    )

  # Add labels
  if (any(merged$label != "")) {
    p <- p + ggrepel::geom_text_repel(
      ggplot2::aes(label = .data$label),
      size = label_size,
      max.overlaps = 50,
      show.legend = FALSE,
      box.padding = 0.5,
      point.padding = 0.3
    )
  }

  if (isTRUE(return_df)) {
    return(merged)
  }

  return(p)
}
