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
#' are colored; non-significant features are shown in grey. Scatter dot size
#' scales with \code{-log10(p.adjust)} so rank 1 is largest within each direction. Selected features
#' are indexed by numbered dots beside their names in the opposing blank
#' quadrants. Rank 1 on each side and sparse selected ranks appear next to
#' their scatter dots, outside the nearby point cloud, connected by thin lines. Lists longer than twelve
#' rows split into two columns with uniform line spacing.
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
#'   label. If provided, overrides \code{top_n_labels_up} and
#'   \code{top_n_labels_down}. Default is \code{NULL}.
#' @param ymax_up Numeric. Maximum y-axis limit for up-regulated features.
#'   Default is \code{NULL} (automatic).
#' @param ymax_down Numeric. Maximum y-axis limit for down-regulated features.
#'   Default is \code{NULL} (automatic).
#' @param top_n_labels_up Integer. Number of most significant up-regulated
#'   features to label. Default is \code{10}; \code{0} disables up labels.
#' @param top_n_labels_down Integer. Number of most significant down-regulated
#'   features to label. Default is \code{10}; \code{0} disables down labels.
#' @param col_up Character. Color for significant up-regulated points.
#'   Default is \code{"#E41A1C"} (red).
#' @param col_down Character. Color for significant down-regulated points.
#'   Default is \code{"#1F78B4"} (blue).
#' @param col_ns Character. Color for non-significant points.
#'   Default is \code{"grey70"}.
#' @param point_size Numeric. Base scatter point size. The smallest and
#'   largest dots are 0.5 and 4 times this size, mapped by
#'   \code{-log10(p.adjust)}. Default is \code{1}.
#' @param point_alpha Numeric. Transparency of the points (0--1).
#'   Default is \code{0.7}.
#' @param label_size Numeric. Font size for feature labels.
#'   Default is \code{3.5}.
#' @param rank_number_every Positive integer. Show rank 1 on each side
#'   and every Nth selected dot (ranks N, 2N, etc.) in each direction. Default is \code{5}.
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
#' @param filename Optional file path for saving the figure. When \code{NULL}
#'   (default), the plot is only drawn and returned.
#' @param width,height Figure width and height in inches when \code{filename}
#'   is supplied. Defaults are \code{4.5} and \code{9}, respectively.
#'   Either dimension may be changed independently.
#'
#' @return A \code{ggplot} object (invisibly). The plot is drawn as a
#'   side effect.
#'
#' @examples
#' \dontrun{
#' up <- read.csv("path/to/up_motifs.csv")
#' down <- read.csv("path/to/down_motifs.csv")
#' vizRankScatter(up, down)
#' vizRankScatter(up, down, top_n_labels_up = 5, top_n_labels_down = 3)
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
  top_n_labels_up = 10,
  top_n_labels_down = 10,
  col_up = "#E41A1C",
  col_down = "#1F78B4",
  col_ns = "grey70",
  point_size = 1,
  point_alpha = 0.7,
  label_size = 3.5,
  rank_number_every = 5L,
  shade_alpha = 0.06,
  border_width = 0.2,
  full_border = TRUE,
  title = "Rank Scatter Plot",
  xlab = "Rank",
  ylab = expression(-log[10] ~ italic(FDR)),
  filename = NULL,
  width = 4.5,
  height = 9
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

  if (length(rank_number_every) != 1L || is.na(rank_number_every) ||
      !is.numeric(rank_number_every) || !is.finite(rank_number_every) ||
      rank_number_every < 1 || rank_number_every != floor(rank_number_every)) {
    stop("'rank_number_every' must be a positive integer.")
  }

  for (dimension in c("width", "height")) {
    value <- get(dimension)
    if (!is.null(value) && (!is.numeric(value) || length(value) != 1L ||
                            is.na(value) || !is.finite(value) || value <= 0)) {
      stop("'", dimension, "' must be a positive finite number or NULL.")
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

  # Preserve the uncapped significance for point sizes when the y-axis is clipped.
  combined$significance <- abs(combined$neg_log10_padj)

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
  )
  # Pad the occupied rank interval to cover the full diameter of edge dots.
  shade_x_pad <- max(0.5, 0.02 * (n_up + n_down))
  sig_up_ranks <- up$rank[up$color_group == "Up"]
  sig_down_ranks <- down$rank[down$color_group == "Down"]
  if (length(sig_up_ranks) > 0) {
    p <- p + ggplot2::annotate(
      "rect",
      xmin = min(sig_up_ranks) - shade_x_pad,
      xmax = max(sig_up_ranks) + shade_x_pad,
      ymin = sig_y,
      ymax = Inf,
      fill = fill_up,
      color = NA
    )
  }
  if (length(sig_down_ranks) > 0) {
    p <- p + ggplot2::annotate(
      "rect",
      xmin = min(sig_down_ranks) - shade_x_pad,
      xmax = max(sig_down_ranks) + shade_x_pad,
      ymin = -Inf,
      ymax = -sig_y,
      fill = fill_down,
      color = NA
    )
  }
  p <- p +
    ggplot2::geom_point(
      ggplot2::aes(size = .data$significance),
      alpha = point_alpha
    ) +
    ggplot2::scale_size_continuous(
      range = c(point_size / 2, point_size * 4), guide = "none"
    ) +
    ggplot2::scale_color_manual(values = color_map) +
    # X-axis: show "1" at the far left and right edges, midpoints, and 0
    ggplot2::scale_x_continuous(
      breaks = x_breaks,
      labels = x_labels,
      expand = ggplot2::expansion(mult = 0.02)
    ) +
    ggplot2::scale_y_continuous(
      expand = ggplot2::expansion(mult = 0.02),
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
    # Significant count at the top center of the upper-right quadrant
    ggplot2::annotate(
      "text",
      x = n_up / 2,
      y = Inf,
      label = as.character(n_sig_up),
      color = col_up,
      hjust = 0.5,
      vjust = 2.2,
      size = 5,
      fontface = "plain"
    ) +
    # Significant count at the bottom center of the lower-left quadrant
    ggplot2::annotate(
      "text",
      x = -n_down / 2,
      y = -Inf,
      label = as.character(n_sig_down),
      color = col_down,
      hjust = 0.5,
      vjust = -1.2,
      size = 5,
      fontface = "plain"
    )

  if (!is.null(ymax_up)) p <- p + ggplot2::expand_limits(y = ymax_up)
  if (!is.null(ymax_down)) p <- p + ggplot2::expand_limits(y = -ymax_down)

  # ── Sparse dot ranks and evenly spaced quadrant indexes ──────────────
  label_df <- combined[FALSE, , drop = FALSE]
  if (!is.null(features_to_label)) {
    label_df <- combined[combined[[label_col]] %in% features_to_label, , drop = FALSE]
  } else {
    sig_up <- combined[combined$color_group == "Up", , drop = FALSE]
    sig_down <- combined[combined$color_group == "Down", , drop = FALSE]
    sig_up <- sig_up[order(sig_up[[padj_col]]), , drop = FALSE]
    sig_down <- sig_down[order(sig_down[[padj_col]]), , drop = FALSE]
    label_df <- rbind(utils::head(sig_up, top_n_labels_up),
                      utils::head(sig_down, top_n_labels_down))
  }

  y_extent <- max(abs(combined$neg_log10_padj), 0, na.rm = TRUE)
  if (nrow(label_df) > 0) {
    label_df$rank_number <- ifelse(label_df$direction == "Up",
                                   n_up + 1L - label_df$rank,
                                   n_down + 1L + label_df$rank)
    label_df <- label_df[order(label_df$direction, label_df$rank_number), , drop = FALSE]
    label_df$rank_text <- as.character(label_df$rank_number)
    up_labels <- label_df[label_df$direction == "Up", , drop = FALSE]
    down_labels <- label_df[label_df$direction == "Down", , drop = FALSE]

    # Use one line pitch for both directions and columns. The scale stays
    # linear; reserve enough blank vertical extent for the index on each side.
    p <- p + ggplot2::expand_limits(y = c(-y_extent, y_extent))
    rows_per_col <- function(n) if (n > 12L) ceiling(n / 2) else n
    max_rows <- max(rows_per_col(nrow(up_labels)), rows_per_col(nrow(down_labels)))
    line_pitch <- min(0.06, 0.84 / max(1L, max_rows - 1L)) * y_extent
    layout_index <- function(rows, x_first, x_second, y_first) {
      count <- nrow(rows)
      per_col <- rows_per_col(count)
      position <- seq_len(count) - 1L
      rows$list_x <- ifelse(position < per_col, x_first, x_second)
      rows$list_y <- y_first - (position %% per_col) * line_pitch
      rows$list_name <- as.character(rows[[label_col]])
      rows
    }
    left_limit <- -n_down - if (length(sig_down_ranks) > 0) shade_x_pad else 0
    right_limit <- n_up + if (length(sig_up_ranks) > 0) shade_x_pad else 0
    axis_pad <- 0.02 * (right_limit - left_limit)
    # A filled, numbered marker keys each name to the corresponding dot.
    add_index <- function(plot, rows, fill, name_offset) {
      rows$name_x <- rows$list_x + name_offset
      plot +
        ggplot2::geom_point(
          data = rows,
          ggplot2::aes(x = .data$list_x, y = .data$list_y),
          inherit.aes = FALSE, shape = 21, fill = fill, color = "white",
          size = 4.8, stroke = 0.25, show.legend = FALSE
        ) +
        ggplot2::geom_text(
          data = rows,
          ggplot2::aes(x = .data$list_x, y = .data$list_y,
                       label = .data$rank_text),
          inherit.aes = FALSE, color = "white", size = 2.2,
          fontface = "plain", show.legend = FALSE
        ) +
        ggplot2::geom_text(
          data = rows,
          ggplot2::aes(x = .data$name_x, y = .data$list_y,
                       label = .data$list_name),
          inherit.aes = FALSE, hjust = 0, size = label_size,
          color = fill, show.legend = FALSE
        )
    }
    if (nrow(up_labels) > 0) {
      up_labels <- layout_index(up_labels,
                                -0.95 * (-left_limit + axis_pad),
                                -0.46 * n_down, 0.96 * y_extent)
      p <- add_index(p, up_labels, col_up, 0.05 * n_down)
    }
    if (nrow(down_labels) > 0) {
      down_labels <- layout_index(down_labels,
                                  0.05 * (right_limit + axis_pad),
                                  0.53 * n_up,
                                  -0.08 * y_extent)
      p <- add_index(p, down_labels, col_down, 0.05 * n_up)
    }

  }
  # Rank 1 is always identified, even if it is not in the gene index.
  first <- combined[(combined$direction == "Up" & combined$rank == n_up) |
                    (combined$direction == "Down" & combined$rank == -n_down), , drop = FALSE]
  first$rank_number <- rep(1L, nrow(first))
  first$rank_text <- rep("1", nrow(first))
  numbered <- label_df[label_df$rank_number %% rank_number_every == 0, , drop = FALSE]
  numbered <- rbind(first, numbered[!numbered$direction %in% first$direction |
                                   numbered$rank_number != 1L, , drop = FALSE])
    if (nrow(numbered) > 0) {
      # Shift crowded numbers, then keep their text clear of nearby dots.
      for (direction in c("Up", "Down")) {
        marks <- numbered[numbered$direction == direction, , drop = FALSE]
        if (nrow(marks) == 0) next
        marks <- marks[order(marks$neg_log10_padj), , drop = FALSE]
        original_y <- marks$neg_log10_padj
        number_y <- original_y
        gap <- 0.03 * y_extent
        if (length(number_y) > 1L) {
          for (i in 2:length(number_y)) {
            number_y[i] <- max(number_y[i], number_y[i - 1L] + gap)
          }
          number_y <- number_y - mean(number_y - original_y)
        }
        marks$number_y <- number_y
        cloud <- combined[combined$direction == direction,
                          c("rank", "neg_log10_padj"), drop = FALSE]
        x_margin <- max(1, 0.09 * if (direction == "Up") n_up else n_down)
        marks$number_x <- vapply(seq_along(number_y), function(i) {
          distance <- abs(cloud$neg_log10_padj - number_y[i])
          near <- cloud$rank[distance <= max(0.02 * y_extent, min(distance))]
          if (direction == "Up") {
            min(c(near, marks$rank[i])) - x_margin
          } else {
            max(c(near, marks$rank[i])) + x_margin
          }
        }, numeric(1))
        p <- p +
          ggplot2::geom_segment(
            data = marks,
            ggplot2::aes(
              x = .data$rank,
              y = .data$neg_log10_padj,
              xend = .data$number_x,
              yend = .data$number_y
            ),
            inherit.aes = FALSE,
            color = if (direction == "Up") col_up else col_down,
            linewidth = 0.35,
            show.legend = FALSE
          ) +
          ggplot2::geom_text(
            data = marks,
            ggplot2::aes(x = .data$number_x, y = .data$number_y,
                         label = .data$rank_text),
            inherit.aes = FALSE,
            color = if (direction == "Up") col_up else col_down,
            size = label_size, fontface = "plain",
            hjust = if (direction == "Up") 1 else 0,
            show.legend = FALSE
          )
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

  if (!is.null(filename)) {
    ggplot2::ggsave(filename, plot = p, width = width, height = height,
                    units = "in")
  }

  print(p)
  invisible(p)
}
