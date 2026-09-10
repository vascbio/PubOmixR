#' Create a Rank Scatter Plot from Up- and Down-Regulated Results
#'
#' Generates a publication-quality scatter plot that visualizes both up- and
#' down-regulated genes (or motifs) by their significance rank and adjusted
#' p-value. Each dataframe is ranked separately by \code{p.adjust} in
#' ascending order (rank 1 = most significant). The x-axis shows rank
#' (rank 1 at the far right/left edges, increasing inward) and the
#' y-axis shows \code{-log10(p.adjust)} (positive for up, negated for
#' down). This produces a characteristic curve where the most significant
#' features appear at the top-right / bottom-left with high
#' \code{|-log10(p.adjust)|} and curve inward toward the center.
#' Only features passing the significance cutoff
#' are colored; non-significant features are shown in grey.
#'
#' @param up_df A \code{data.frame} of up-regulated results. Must contain
#'   columns specified by \code{padj_col} and \code{label_col}.
#' @param down_df A \code{data.frame} of down-regulated results. Must
#'   contain the same columns as \code{up_df}.
#' @param padj_col Character. Column name for adjusted p-values.
#'   Default is \code{"p.adjust"}.
#' @param label_col Character. Column name used to label points on the
#'   plot. Default is \code{"motif.name"}.
#' @param padj_cutoff Numeric. Adjusted p-value cutoff for significance
#'   coloring. Default is \code{0.05}.
#' @param features_to_label Character vector. Specific genes or motifs to
#'   label. If provided, overrides \code{top_n_labels}. Default is \code{NULL}.
#' @param ymax_up Numeric. Maximum y-axis limit for up-regulated features.
#'   Default is \code{NULL} (automatic).
#' @param ymax_down Numeric. Maximum y-axis limit for down-regulated features.
#'   Default is \code{NULL} (automatic).
#' @param top_n_labels Integer. Number of most significant features to
#'   label in each direction (up and down). Default is \code{10}.
#' @param col_up Character. Color for significant up-regulated points.
#'   Default is \code{"#E41A1C"} (red).
#' @param col_down Character. Color for significant down-regulated points.
#'   Default is \code{"#1F78B4"} (blue).
#' @param col_ns Character. Color for non-significant points.
#'   Default is \code{"grey70"}.
#' @param point_size Numeric. Size of the scatter points.
#'   Default is \code{2}.
#' @param point_alpha Numeric. Transparency of the points (0--1).
#'   Default is \code{0.7}.
#' @param label_size Numeric. Font size for feature labels.
#'   Default is \code{3.5}.
#' @param label_arrows Logical. Whether to draw line segments connecting
#'   labels to their points. Default is \code{TRUE}.
#' @param segment_width Numeric. Line width for connecting segments between
#'   labels and points. Default is \code{0.25}.
#' @param shade_alpha Numeric. Alpha transparency for the significance
#'   region shading (0 = invisible, 1 = opaque). Default is \code{0.06}.
#' @param border_width Numeric. Line width for axis lines and panel
#'   border. Default is \code{0.2}.
#' @param full_border Logical. If \code{TRUE}, use a fully closed box
#'   border. If \code{FALSE}, use an L-shaped border.
#'   Default is \code{TRUE}.
#' @param title Character. Plot title.
#'   Default is \code{"Rank Scatter Plot"}.
#' @param xlab Character. X-axis label.
#'   Default is \code{"Rank"}.
#' @param ylab Expression or character. Y-axis label.
#'   Default uses \code{expression(-log[10]~italic(FDR))}.
#'
#' @return A \code{ggplot} object (invisibly). The plot is drawn as a
#'   side effect.
#'
#' @examples
#' \dontrun{
#' up <- read.csv("path/to/up_motifs.csv")
#' down <- read.csv("path/to/down_motifs.csv")
#' vizRankScatter(up, down)
#' vizRankScatter(up, down, top_n_labels = 5, col_up = "firebrick")
#' }
#'
#' @export
vizRankScatter <- function(
  up_df,
  down_df,
  padj_col = "p.adjust",
  label_col = "motif.name",
  padj_cutoff = 0.05,
  features_to_label = NULL,
  ymax_up = NULL,
  ymax_down = NULL,
  top_n_labels = 10,
  col_up = "#E41A1C",
  col_down = "#1F78B4",
  col_ns = "grey70",
  point_size = 2,
  point_alpha = 0.7,
  label_size = 3.5,
  label_arrows = TRUE,
  segment_width = 0.25,
  shade_alpha = 0.06,
  border_width = 0.2,
  full_border = TRUE,
  title = "Rank Scatter Plot",
  xlab = "Rank",
  ylab = expression(-log[10] ~ italic(FDR))
) {
  # ── Check that ggplot2 is available ──────────────────────────────────────
  if (!requireNamespace("ggplot2", quietly = TRUE)) {
    stop(
      "Package 'ggplot2' is required for vizRankScatter(). ",
      "Install it with: install.packages('ggplot2')"
    )
  }

  # ── Validate inputs ─────────────────────────────────────────────────────
  if (!is.data.frame(up_df)) {
    stop("'up_df' must be a data.frame.")
  }
  if (!is.data.frame(down_df)) {
    stop("'down_df' must be a data.frame.")
  }

  for (col in c(padj_col, label_col)) {
    if (!col %in% colnames(up_df)) {
      stop("Column '", col, "' not found in 'up_df'.")
    }
    if (!col %in% colnames(down_df)) {
      stop("Column '", col, "' not found in 'down_df'.")
    }
  }

  # ── Prepare up-regulated data ───────────────────────────────────────────
  # Rank 1 = most significant (smallest p.adjust), plotted near center
  up <- up_df[complete.cases(up_df[[padj_col]]), ]
  up <- up[order(up[[padj_col]], decreasing = FALSE), ]
  # Reverse rank so rank 1 is at the far right (x = n_up)
  n_up <- nrow(up)
  up$rank <- (n_up + 1L) - seq_len(n_up)
  up$neg_log10_padj <- -log10(up[[padj_col]])
  up$direction <- "Up"
  up$color_group <- ifelse(up[[padj_col]] < padj_cutoff, "Up", "NS")
  n_sig_up <- sum(up$color_group == "Up")

  # ── Prepare down-regulated data ─────────────────────────────────────────
  # Rank 1 = most significant, plotted near center (negative x)
  # Negate both rank and -log10(p.adjust)
  down <- down_df[complete.cases(down_df[[padj_col]]), ]
  down <- down[order(down[[padj_col]], decreasing = FALSE), ]
  # Reverse rank so rank 1 is at the far left (x = -n_down)
  n_down <- nrow(down)
  down$rank <- -((n_down + 1L) - seq_len(n_down))
  down$neg_log10_padj <- -(-log10(down[[padj_col]]))
  down$direction <- "Down"
  down$color_group <- ifelse(down[[padj_col]] < padj_cutoff, "Down", "NS")
  n_sig_down <- sum(down$color_group == "Down")

  # ── Combine ─────────────────────────────────────────────────────────────
  combined <- rbind(up, down)
  combined$color_group <- factor(
    combined$color_group,
    levels = c("Up", "Down", "NS")
  )

  # Cap Inf values (from padj == 0) to the largest finite absolute value
  finite_vals <- combined$neg_log10_padj[is.finite(combined$neg_log10_padj)]
  if (length(finite_vals) > 0 && any(is.infinite(combined$neg_log10_padj))) {
    max_abs_finite <- max(abs(finite_vals), na.rm = TRUE)
    combined$neg_log10_padj[combined$neg_log10_padj == Inf] <-
      max_abs_finite * 1.05
    combined$neg_log10_padj[combined$neg_log10_padj == -Inf] <-
      -max_abs_finite * 1.05
  }

  if (!is.null(ymax_up)) {
    combined$neg_log10_padj[combined$direction == "Up" & combined$neg_log10_padj > ymax_up] <- ymax_up
  }
  if (!is.null(ymax_down)) {
    combined$neg_log10_padj[combined$direction == "Down" & combined$neg_log10_padj < -ymax_down] <- -ymax_down
  }

  # Plot non-significant points behind significant ones
  combined <- combined[order(combined$color_group == "NS", decreasing = TRUE), ]

  # Named colour vector
  color_map <- c("Up" = col_up, "Down" = col_down, "NS" = col_ns)

  # ── Significance shading ────────────────────────────────────────────────
  sig_y <- -log10(padj_cutoff)
  fill_up <- grDevices::adjustcolor(col_up, alpha.f = shade_alpha)
  fill_down <- grDevices::adjustcolor(col_down, alpha.f = shade_alpha)

  # ── X-axis breaks and labels ────────────────────────────────────────────
  x_breaks <- c(-n_down, 0, n_up)
  x_labels <- c("1", "", "1")

  unique_idx <- !duplicated(x_breaks)
  x_breaks <- x_breaks[unique_idx]
  x_labels <- x_labels[unique_idx]

  mid_down <- -round(n_down / 2)
  if (mid_down > -n_down && mid_down < 0) {
    x_breaks <- c(x_breaks, mid_down)
    x_labels <- c(x_labels, as.character(n_down + 1L + mid_down))
  }

  mid_up <- round(n_up / 2)
  if (mid_up < n_up && mid_up > 0) {
    x_breaks <- c(x_breaks, mid_up)
    x_labels <- c(x_labels, as.character(n_up + 1L - mid_up))
  }

  # ── Build the plot ──────────────────────────────────────────────────────
  # x = rank (positive right for up, negative left for down)
  # y = -log10(p.adjust) (positive up, negated down)
  p <- ggplot2::ggplot(
    combined,
    ggplot2::aes(
      x = .data$rank,
      y = .data$neg_log10_padj,
      color = .data$color_group
    )
  ) +
    # Shade significant regions behind points
    ggplot2::annotate(
      "rect",
      xmin = 0,
      xmax = Inf,
      ymin = sig_y,
      ymax = Inf,
      fill = fill_up,
      color = NA
    ) +
    ggplot2::annotate(
      "rect",
      xmin = -Inf,
      xmax = 0,
      ymin = -Inf,
      ymax = -sig_y,
      fill = fill_down,
      color = NA
    ) +
    ggplot2::geom_point(
      size = point_size,
      alpha = point_alpha
    ) +
    ggplot2::scale_color_manual(values = color_map) +
    # X-axis: show "1" at the far left and right edges, midpoints, and 0
    ggplot2::scale_x_continuous(
      breaks = x_breaks,
      labels = x_labels
    ) +
    ggplot2::scale_y_continuous(
      labels = function(y) abs(y),
      breaks = function(limits) {
        brks <- pretty(limits)
        if (max(brks) <= 0 && limits[2] > 0) brks <- c(brks, limits[2])
        if (min(brks) >= 0 && limits[1] < 0) brks <- c(brks, limits[1])
        if (!is.null(ymax_up)) brks <- c(brks, ymax_up)
        if (!is.null(ymax_down)) brks <- c(brks, -ymax_down)
        sort(unique(brks))
      }
    ) +
    # Reference lines at origin
    ggplot2::geom_hline(
      yintercept = 0,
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
    ggplot2::labs(
      title = title,
      x = xlab,
      y = ylab
    ) +
    # ── cowplot-style theme ──────────────────────────────────────────────
    ggplot2::theme_classic(base_size = 13) +
    ggplot2::theme(
      plot.title = ggplot2::element_text(hjust = 0.5),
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
      axis.text = ggplot2::element_text(size = 13, color = "black"),
      axis.ticks = ggplot2::element_line(
        color = "black",
        linewidth = border_width
      ),
      axis.ticks.length = ggplot2::unit(4, "pt"),
      panel.grid.major = ggplot2::element_blank(),
      panel.grid.minor = ggplot2::element_blank(),
      legend.position = "none"
    ) +
    # "Up" label in upper-left of up shade area
    ggplot2::annotate(
      "text",
      x = 0,
      y = Inf,
      label = sprintf("Up (%d)", n_sig_up),
      color = col_up,
      hjust = -0.2,
      vjust = 1.5,
      size = 5,
      fontface = "bold"
    ) +
    # "Down" label in bottom-right of down shade area
    ggplot2::annotate(
      "text",
      x = 0,
      y = -Inf,
      label = sprintf("Down (%d)", n_sig_down),
      color = col_down,
      hjust = 1.2,
      vjust = -0.5,
      size = 5,
      fontface = "bold"
    )

  if (!is.null(ymax_up)) p <- p + ggplot2::expand_limits(y = ymax_up)
  if (!is.null(ymax_down)) p <- p + ggplot2::expand_limits(y = -ymax_down)

  # ── Optional labels ────────────────────────────────────────────────────
  if (label_col %in% colnames(combined)) {
    label_df <- data.frame()

    if (!is.null(features_to_label)) {
      # Label designated features
      label_df <- combined[combined[[label_col]] %in% features_to_label, ]
    } else if (top_n_labels > 0) {
      # Top N significant up-regulated (smallest padj)
      sig_up <- combined[combined$color_group == "Up", ]
      sig_up <- sig_up[order(sig_up[[padj_col]]), ]
      label_up <- utils::head(sig_up, top_n_labels)

      # Top N significant down-regulated (smallest padj)
      sig_down <- combined[combined$color_group == "Down", ]
      sig_down <- sig_down[order(sig_down[[padj_col]]), ]
      label_down <- utils::head(sig_down, top_n_labels)

      label_df <- rbind(label_up, label_down)
    }

    if (nrow(label_df) > 0) {
      # Helper to darken colours for labels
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

      label_df$label_color <- ifelse(
        label_df$direction == "Up",
        darken_color(col_up),
        darken_color(col_down)
      )

      if (requireNamespace("ggrepel", quietly = TRUE)) {
        seg_color_up <- if (label_arrows) darken_color(col_up) else NA
        seg_color_down <- if (label_arrows) darken_color(col_down) else NA

        # Split labels by direction so each set can be nudged into
        # the opposing blank quadrant (upper-left for Up, lower-right
        # for Down), keeping text away from the dense point cloud.
        label_up_df <- label_df[label_df$direction == "Up", ]
        label_down_df <- label_df[label_df$direction == "Down", ]

        if (nrow(label_up_df) > 0) {
          p <- p +
            ggrepel::geom_text_repel(
              data = label_up_df,
              ggplot2::aes(label = .data[[label_col]]),
              color = label_up_df$label_color,
              size = label_size,
              max.overlaps = Inf,
              arrow = NULL,
              segment.color = seg_color_up,
              segment.curvature = -0.2,
              segment.size = segment_width,
              segment.ncp = 3,
              xlim = c(NA, 0),
              direction = "y",
              hjust = 1,
              show.legend = FALSE
            )
        }

        if (nrow(label_down_df) > 0) {
          p <- p +
            ggrepel::geom_text_repel(
              data = label_down_df,
              ggplot2::aes(label = .data[[label_col]]),
              color = label_down_df$label_color,
              size = label_size,
              max.overlaps = Inf,
              arrow = NULL,
              segment.color = seg_color_down,
              segment.curvature = -0.2,
              segment.ncp = 3,
              xlim = c(0, NA),
              segment.size = segment_width,
              direction = "y",
              hjust = 0,
              show.legend = FALSE
            )
        }
      } else {
        warning(
          "Package 'ggrepel' is needed for labels. ",
          "Install it with: install.packages('ggrepel'). ",
          "Falling back to geom_text()."
        )
        p <- p +
          ggplot2::geom_text(
            data = label_df,
            ggplot2::aes(label = .data[[label_col]]),
            color = label_df$label_color,
            size = label_size,
            vjust = -0.8,
            show.legend = FALSE
          )
      }
    }
  }

  # ── Print summary ──────────────────────────────────────────────────────
  n_ns <- sum(combined$color_group == "NS")

  message(
    sprintf("vizRankScatter summary (padj < %g):", padj_cutoff),
    sprintf("\n  Significant up-regulated  : %d", n_sig_up),
    sprintf("\n  Significant down-regulated: %d", n_sig_down),
    sprintf("\n  Non-significant           : %d", n_ns),
    sprintf("\n  Total plotted             : %d", nrow(combined))
  )

  print(p)
  invisible(p)
}
