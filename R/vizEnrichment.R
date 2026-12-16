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
#' @param showCategory Integer or numeric vector of length 1 or 2 (or named list/vector).
#'   The number of top significant terms to display. For plots with two directions
#'   (ORA dot, ORA bar, GSEA bar, GSEA ridge), can be a single number (applied to
#'   both directions, default \code{10}) or separate numbers for up- and down-regulated
#'   (or positive and negative NES) pathways (e.g., \code{c(10, 5)} or \code{c(up = 10, down = 5)}).
#' @param geneset_label Character or \code{NULL}. Label for the y-axis of bar
#'   plots, indicating the gene set database used (e.g. \code{"GO:BP"},
#'   \code{"KEGG:pathway"}). If \code{NULL} (default), auto-detected from the
#'   \code{source} column when available.
#' @param top_n_labels Integer or numeric vector of length 1 or 2 (or named list/vector).
#'   Number of top significant terms to label per direction in the GSEA volcano
#'   plot. Can be a single number (applied to both directions, default \code{10})
#'   or separate numbers for positive and negative NES terms (e.g., \code{c(10, 5)}
#'   or \code{c(pos = 10, neg = 5)}).
#' @param label_terms Character vector or \code{NULL}. Specific term names to
#'   label in the GSEA volcano plot. If provided, these are labelled in
#'   addition to the top N terms. Default \code{NULL}.
#' @param pvalue_type Character. Which p-value to use for coloring and axis
#'   labels: \code{"padj"} (default) uses the adjusted p-value (FDR), while
#'   \code{"pvalue"} uses the raw (unadjusted) p-value.
#' @param p_cutoff Numeric or \code{NULL}. GSEA plots: gene sets with
#'   \code{pvalue_type} below this are significant (coloured in the volcano
#'   plot, drawn in the ridge and bar plots). Default \code{NULL} uses the
#'   cutoff \code{runEnrichment()} used (\code{res$p_cutoff}), else 0.05.
#' @param label_wrap Integer. The maximum line length for term labels. Longer
#'   labels will be wrapped to multiple lines. Default \code{40}.
#' @param border_width Numeric. Line width for axes and panel borders. Default \code{0.2}.
#' @param full_border Logical. Whether to draw a complete rectangular box border
#'   (\code{TRUE}, default) or an open L-shaped axis line (\code{FALSE}).
#' @param width Numeric. Width (in inches) of the side-by-side ORA dot plot.
#'   Stored as an attribute on the returned \code{patchwork} object for use with
#'   \code{ggsave()}. Default \code{6}. Ignored for other plot types.
#' @param height Numeric. Height (in inches) of the side-by-side ORA dot plot.
#'   Stored as an attribute on the returned \code{patchwork} object for use with
#'   \code{ggsave()}. Default \code{4}. Ignored for other plot types.
#' @param xlim Numeric vector of length 2 or \code{NULL}. Custom x-axis limits.
#' @param ylim Numeric vector of length 2 or \code{NULL}. Custom y-axis limits.
#' @param title Character or \code{NULL}. Overall plot title, or a character
#'   vector of length 2 specifying \code{c(title_up, title_down)}. Default \code{NULL}.
#' @param title_up Character. Title for the up-regulated dot plot panel, and
#'   the up side's name in the ORA bar plot's key (0.3.9).
#'   Default \code{"Up"}.
#' @param title_down Character. Title for the down-regulated dot plot panel,
#'   and the down side's name in the ORA bar plot's key (0.3.9).
#'   Default \code{"Down"}.
#' @param showCategory_up Integer or \code{NULL}. Specific number of top
#'   up-regulated (or positive NES) terms to display. If provided, overrides the up
#'   value in \code{showCategory}. Default \code{NULL}.
#' @param showCategory_down Integer or \code{NULL}. Specific number of top
#'   down-regulated (or negative NES) terms to display. If provided, overrides the
#'   down value in \code{showCategory}. Default \code{NULL}.
#' @param top_n_labels_up Integer or \code{NULL}. Specific number of top
#'   positive NES terms to label in the GSEA volcano plot. If provided, overrides
#'   the positive/up value in \code{top_n_labels}. Default \code{NULL}.
#' @param top_n_labels_down Integer or \code{NULL}. Specific number of top
#'   negative NES terms to label in the GSEA volcano plot. If provided, overrides
#'   the negative/down value in \code{top_n_labels}. Default \code{NULL}.
#' @param base_size Numeric. Size in points of the axis numbers and axis
#'   titles. Every other text of the figure is sized with it: titles,
#'   legends and the term names and labels next to the bars, ridges and
#'   points all grow or shrink by \code{base_size / 13}. Default \code{13}.
#' @param col_up,col_down Character. Colours for up-regulated (positive NES)
#'   and down-regulated (negative NES) terms: the ORA dot plot panels, the
#'   ORA bar plot's bars and the GSEA volcano plot's significant points. In
#'   the GSEA bar and ridge plots they are the ends of the p-value gradient,
#'   with \code{col_up} for the most significant terms; the gradient passes
#'   through a light shade of each colour (the colour mixed with 45% white,
#'   or the package's own light shade for its default colours). Defaults are
#'   \code{pubomixr_palette("change")[["up"]]} (\code{"#E41A1C"}) and
#'   \code{pubomixr_palette("change")[["down"]]} (\code{"#1F78B4"}).
#' @param col_ns Character. Colour for terms that are not significant in
#'   the GSEA volcano plot. Default
#'   \code{pubomixr_palette("change")[["unchanged"]]} (\code{"grey70"}).
#' @param ... Additional graphical arguments passed to underlying geoms.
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
#'
#' # Larger text and other colours for up and down
#' vizEnrichment(res_ora, type = "dot", base_size = 18,
#'               col_up = "#D55E00", col_down = "#0072B2")
#' }
#'
#' @export
vizEnrichment <- function(
  res,
  type = NULL,
  showCategory = 10,
  geneset_label = NULL,
  top_n_labels = 10,
  label_terms = NULL,
  pvalue_type = c("padj", "pvalue"),
  label_wrap = 40,
  border_width = 0.2,
  full_border = TRUE,
  width = 6,
  height = 4,
  xlim = NULL,
  ylim = NULL,
  title = NULL,
  title_up = "Up",
  title_down = "Down",
  showCategory_up = NULL,
  showCategory_down = NULL,
  top_n_labels_up = NULL,
  top_n_labels_down = NULL,
  p_cutoff = NULL,
  base_size = 13,
  col_up = pubomixr_palette("change")[["up"]],
  col_down = pubomixr_palette("change")[["down"]],
  col_ns = pubomixr_palette("change")[["unchanged"]],
  ...
) {
  pvalue_type <- match.arg(pvalue_type)
  .text_scale(base_size)
  if (is.null(p_cutoff)) {
    p_cutoff <- if (is.list(res) && is.numeric(res$p_cutoff)) res$p_cutoff else 0.05
  }
  if (!is.numeric(p_cutoff) || length(p_cutoff) != 1 || is.na(p_cutoff) ||
      p_cutoff <= 0 || p_cutoff > 1) {
    stop("'p_cutoff' must be a number above 0 and at most 1.")
  }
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
        top_n_labels_up = top_n_labels_up,
        top_n_labels_down = top_n_labels_down,
        label_terms = label_terms,
        pvalue_type = pvalue_type,
        p_cutoff = p_cutoff,
        label_wrap = label_wrap,
        border_width = border_width,
        full_border = full_border,
        xlim = xlim,
        ylim = ylim,
        title = title,
        base_size = base_size,
        col_up = col_up,
        col_down = col_down,
        col_ns = col_ns,
        ...
      ))
    } else if (type == "ridge") {
      return(.viz_gsea_ridge(
        res$result,
        res$ranks,
        showCategory,
        showCategory_up = showCategory_up,
        showCategory_down = showCategory_down,
        pvalue_type = pvalue_type,
        p_cutoff = p_cutoff,
        label_wrap = label_wrap,
        border_width = border_width,
        full_border = full_border,
        xlim = xlim,
        ylim = ylim,
        title = title,
        base_size = base_size,
        col_up = col_up,
        col_down = col_down,
        ...
      ))
    } else if (type == "bar") {
      return(.viz_gsea_bar(
        res$result,
        showCategory,
        showCategory_up = showCategory_up,
        showCategory_down = showCategory_down,
        geneset_label = geneset_label,
        pvalue_type = pvalue_type,
        p_cutoff = p_cutoff,
        label_wrap = label_wrap,
        border_width = border_width,
        full_border = full_border,
        xlim = xlim,
        ylim = ylim,
        title = title,
        base_size = base_size,
        col_up = col_up,
        col_down = col_down,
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
        showCategory_up = showCategory_up,
        showCategory_down = showCategory_down,
        side_labels = c(up = title_up, down = title_down),
        geneset_label = geneset_label,
        pvalue_type = pvalue_type,
        label_wrap = label_wrap,
        border_width = border_width,
        full_border = full_border,
        xlim = xlim,
        ylim = ylim,
        title = title,
        base_size = base_size,
        col_up = col_up,
        col_down = col_down,
        ...
      ))
    } else if (type == "dot") {
      return(.viz_ora_dot(
        up_data,
        dn_data,
        showCategory,
        title_up = title_up,
        title_down = title_down,
        title = title,
        showCategory_up = showCategory_up,
        showCategory_down = showCategory_down,
        pvalue_type = pvalue_type,
        label_wrap = label_wrap,
        border_width = border_width,
        full_border = full_border,
        width = width,
        height = height,
        xlim = xlim,
        ylim = ylim,
        base_size = base_size,
        col_up = col_up,
        col_down = col_down,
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

.parse_show_category <- function(showCategory = 10, showCategory_up = NULL, showCategory_down = NULL) {
  n_up <- 10
  n_down <- 10

  if (!is.null(showCategory)) {
    if (is.list(showCategory)) {
      if (!is.null(names(showCategory)) && any(nzchar(names(showCategory)))) {
        nm <- tolower(names(showCategory))
        up_idx <- which(nm %in% c("up", "pos", "positive"))
        down_idx <- which(nm %in% c("down", "neg", "negative"))
        if (length(up_idx) > 0) n_up <- as.integer(showCategory[[up_idx[1]]])
        if (length(down_idx) > 0) n_down <- as.integer(showCategory[[down_idx[1]]])
        if (length(up_idx) == 0 && length(down_idx) == 0) {
          if (length(showCategory) >= 2) {
            n_up <- as.integer(showCategory[[1]])
            n_down <- as.integer(showCategory[[2]])
          } else if (length(showCategory) == 1) {
            n_up <- as.integer(showCategory[[1]])
            n_down <- as.integer(showCategory[[1]])
          }
        }
      } else if (length(showCategory) >= 2) {
        n_up <- as.integer(showCategory[[1]])
        n_down <- as.integer(showCategory[[2]])
      } else if (length(showCategory) == 1) {
        n_up <- as.integer(showCategory[[1]])
        n_down <- as.integer(showCategory[[1]])
      }
    } else if (is.numeric(showCategory)) {
      if (!is.null(names(showCategory)) && any(nzchar(names(showCategory)))) {
        nm <- tolower(names(showCategory))
        up_idx <- which(nm %in% c("up", "pos", "positive"))
        down_idx <- which(nm %in% c("down", "neg", "negative"))
        if (length(up_idx) > 0) n_up <- as.integer(showCategory[up_idx[1]])
        if (length(down_idx) > 0) n_down <- as.integer(showCategory[down_idx[1]])
        if (length(up_idx) == 0 && length(down_idx) == 0) {
          if (length(showCategory) >= 2) {
            n_up <- as.integer(showCategory[1])
            n_down <- as.integer(showCategory[2])
          } else {
            n_up <- as.integer(showCategory[1])
            n_down <- as.integer(showCategory[1])
          }
        }
      } else if (length(showCategory) >= 2) {
        n_up <- as.integer(showCategory[1])
        n_down <- as.integer(showCategory[2])
      } else if (length(showCategory) == 1) {
        n_up <- as.integer(showCategory[1])
        n_down <- as.integer(showCategory[1])
      }
    }
  }

  if (!is.null(showCategory_up)) {
    n_up <- as.integer(showCategory_up)
  }
  if (!is.null(showCategory_down)) {
    n_down <- as.integer(showCategory_down)
  }

  list(up = n_up, down = n_down)
}

.parse_top_n_labels <- function(top_n_labels = 10, top_n_labels_up = NULL, top_n_labels_down = NULL) {
  .parse_show_category(showCategory = top_n_labels, showCategory_up = top_n_labels_up, showCategory_down = top_n_labels_down)
}

.filter_top_ora <- function(df, n) {
  if (is.null(df) || nrow(df) == 0 || is.null(n) || n <= 0) {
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

# Superscript-style labels for log colour bars: .sci_label_expr() and
# .log_breaks() in labels.R, never two the same.

# Helper: wrap long text to a target width
.wrap_text <- function(x, width = 40) {
  vapply(
    x,
    function(s) {
      # A line may also break after an underscore, as MSigDB's names
      # ("Hallmark_epithelial_mesenchymal_transition") have no spaces (0.3.4).
      lines <- strwrap(gsub("_", "_\u00a0 ", s, fixed = TRUE), width = width)
      paste(gsub("_\u00a0 ?", "_", lines), collapse = "\n")
    },
    character(1),
    USE.NAMES = FALSE
  )
}

# GSEA bars and ridges take their direction's colour, positive NES col_up
# and negative NES col_down as the volcano does, and its shade shows the
# FDR: the most significant shown in the full colour, the least in a pale
# tint of it, on one log scale for both directions (Juanjose, 2026-12-07,
# Q930). Before, one red-to-blue scale showed FDR alone, so sets with
# positive NES could be blue.
.pale_shade <- function(colour) {
  rgb <- grDevices::col2rgb(colour)[, 1]
  mixed <- round(rgb + 0.8 * (255 - rgb))
  grDevices::rgb(mixed[1], mixed[2], mixed[3], maxColorValue = 255)
}

# The FDRs the shades span: those shown, or when they are all the same
# (fgsea often ties them), that one and a power of ten weaker, so it is
# the full colour in the bars and in the legend alike.
.fdr_limits <- function(pv) {
  limits <- range(pv)
  if (!(limits[2L] > limits[1L])) limits <- c(limits[1L], limits[1L] * 10)
  limits
}

# The shade of `colour` for each p-value in `pv`, on the scale from the
# smallest to the largest of `limits`: the legend's own mapping.
.fdr_shades <- function(pv, colour, limits) {
  if (!is.finite(diff(log10(limits))) || diff(log10(limits)) <= 0) {
    return(rep(colour, length(pv)))
  }
  scale <- ggplot2::scale_colour_gradientn(colours = c(colour, .pale_shade(colour)),
                                          limits = log10(limits))
  scale$map(log10(pv))
}

# Each term's colour: its direction's, shaded by its p-value.
.direction_shades <- function(pv, nes, limits, col_up, col_down) {
  out <- character(length(pv))
  up <- nes > 0
  out[up] <- .fdr_shades(pv[up], col_up, limits)
  out[!up] <- .fdr_shades(pv[!up], col_down, limits)
  out
}

# The legend: an FDR shade bar for each direction shown, positive NES in
# col_up first, then negative in col_down. Drawn by invisible points at
# (`x`, `y`), so the bars and ridges keep their own colours.
.direction_legends <- function(x, y, pv, nes, limits, col_up, col_down, pvalue_type, base_size) {
  word <- if (identical(pvalue_type, "pvalue")) "P-value" else "FDR"
  side <- function(aesthetic, keep, colour, sign, order) {
    if (!any(keep)) {
      return(list())
    }
    points <- data.frame(x = x[keep], y = y[keep], .pv = pv[keep])
    mapping <- if (aesthetic == "colour") {
      ggplot2::aes(x = x, y = y, colour = .pv)
    } else {
      ggplot2::aes(x = x, y = y, fill = .pv)
    }
    list(
      ggplot2::geom_point(data = points, mapping = mapping, shape = 21, alpha = 0,
                          inherit.aes = FALSE, show.legend = TRUE),
      ggplot2::scale_colour_gradientn(
        aesthetics = aesthetic,
        colours = c(colour, .pale_shade(colour)),
        limits = limits,
        name = bquote(italic(.(word)) ~ "(NES" ~ .(sign) ~ "0)"),
        trans = "log10",
        breaks = .bar_breaks(base_size),
        labels = .sci_label_expr,
        guide = ggplot2::guide_colorbar(reverse = TRUE, order = order)
      )
    )
  }
  c(side("colour", nes > 0, col_up, ">", 1L), side("fill", nes < 0, col_down, "<", 2L))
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

.theme_enrichment <- function(border_width = 0.2, full_border = TRUE, base_size = 13) {
  .pubomixr_theme(base_size = base_size, border_width = border_width,
                  full_border = full_border, legend_position = "right") +
    ggplot2::theme(axis.title = ggplot2::element_text(size = base_size, colour = "black"))
}


# ============================================================================
# Plotting functions: ORA
# ============================================================================

.viz_ora_bar <- function(
  up_data,
  dn_data,
  n = 10,
  showCategory_up = NULL,
  showCategory_down = NULL,
  geneset_label = NULL,
  pvalue_type = "padj",
  label_wrap = 40,
  border_width = 0.2,
  full_border = TRUE,
  xlim = NULL,
  ylim = NULL,
  title = NULL,
  base_size = 13,
  col_up = .change_colours[["up"]],
  col_down = .change_colours[["down"]],
  side_labels = c(up = "Up", down = "Down"),
  ...
) {
  text_scale <- .text_scale(base_size)
  pv_col <- if (pvalue_type == "pvalue") "pval" else "padj"
  pv_axis_label <- if (pvalue_type == "pvalue") expression(-log[10] ~ italic("P-value")) else expression(-log[10] ~ italic(FDR))
  n_cats <- .parse_show_category(n, showCategory_up = showCategory_up, showCategory_down = showCategory_down)
  up_top <- .filter_top_ora(up_data, n_cats$up)
  dn_top <- .filter_top_ora(dn_data, n_cats$down)
  # The key names each side (0.3.9): before, nothing said which side was
  # which. With one side only, its bars start at zero and its names sit
  # beside them, with no empty half.
  keys <- c(Up = unname(side_labels[["up"]]), Down = unname(side_labels[["down"]]))
  if (is.null(up_top) != is.null(dn_top)) {
    return(.viz_ora_bar_one_side(
      if (is.null(up_top)) dn_top else up_top,
      if (is.null(up_top)) "Down" else "Up",
      keys = keys, pv_col = pv_col, pv_axis_label = pv_axis_label,
      geneset_label = geneset_label, label_wrap = label_wrap,
      border_width = border_width, full_border = full_border,
      xlim = xlim, ylim = ylim, title = title, base_size = base_size,
      col = if (is.null(up_top)) col_down else col_up
    ))
  }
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
      size = 3.5 * text_scale,
      color = "black"
    ) +
    ggplot2::scale_fill_manual(values = c(Up = col_up, Down = col_down), labels = keys,
                               breaks = c("Up", "Down"), name = NULL) +
    ggplot2::labs(
      title = title,
      x = pv_axis_label,
      y = ylab
    ) +
    ggplot2::scale_x_continuous(
      limits = limits_x,
      labels = function(x) .decimal_labels(abs(round(x, 1)))
    ) +
    .theme_enrichment(border_width = border_width, full_border = full_border,
                      base_size = base_size) +
    ggplot2::theme(
      axis.text.y = ggplot2::element_blank(),
      axis.ticks.y = ggplot2::element_blank(),
      legend.position = "top"
    )

  if (!is.null(ylim)) {
    p <- p + ggplot2::coord_cartesian(ylim = ylim)
  }
  p
}


# One side of an ORA bar plot (0.3.9): the bars from zero, the most
# significant at the top, the names as the y axis's labels, and the key
# naming the side.
.viz_ora_bar_one_side <- function(df, side, keys, pv_col, pv_axis_label,
                                  geneset_label, label_wrap, border_width,
                                  full_border, xlim, ylim, title, base_size, col) {
  df$score <- -log10(df[[pv_col]])
  df$direction <- side
  df$term_name <- .wrap_text(df$term_name, width = label_wrap)
  df <- df[order(df$score), ]
  df$term_name <- factor(df$term_name, levels = unique(df$term_name))
  limits_x <- if (is.null(xlim)) c(0, max(df$score, na.rm = TRUE) * 1.05) else xlim
  p <- ggplot2::ggplot(df, ggplot2::aes(x = score, y = term_name, fill = direction)) +
    .add_stripes(length(levels(df$term_name))) +
    ggplot2::geom_col(width = 0.7) +
    ggplot2::scale_fill_manual(values = stats::setNames(col, side), labels = keys[side],
                               breaks = side, name = NULL) +
    ggplot2::labs(title = title, x = pv_axis_label, y = geneset_label) +
    ggplot2::scale_x_continuous(limits = limits_x, expand = ggplot2::expansion(mult = c(0, 0.02)),
                                labels = .decimal_labels) +
    .theme_enrichment(border_width = border_width, full_border = full_border,
                      base_size = base_size) +
    ggplot2::theme(axis.ticks.y = ggplot2::element_blank(), legend.position = "top")
  if (!is.null(ylim)) {
    p <- p + ggplot2::coord_cartesian(ylim = ylim)
  }
  p
}


.viz_ora_dot <- function(
  up_data,
  dn_data,
  n = 10,
  title_up = "Up",
  title_down = "Down",
  title = NULL,
  showCategory_up = NULL,
  showCategory_down = NULL,
  pvalue_type = "padj",
  label_wrap = 40,
  border_width = 0.2,
  full_border = TRUE,
  width = 6,
  height = 4,
  xlim = NULL,
  ylim = NULL,
  base_size = 13,
  col_up = .change_colours[["up"]],
  col_down = .change_colours[["down"]],
  ...
) {
  text_scale <- .text_scale(base_size)
  pv_col <- if (pvalue_type == "pvalue") "pval" else "padj"
  pv_label <- if (pvalue_type == "pvalue") expression(italic("P-value")) else expression(italic("FDR"))
  if (!requireNamespace("patchwork", quietly = TRUE)) {
    stop(
      "Package 'patchwork' is required to combine dot plots. ",
      "Install it with: install.packages('patchwork')"
    )
  }

  n_cats <- .parse_show_category(n, showCategory_up = showCategory_up, showCategory_down = showCategory_down)
  up_top <- .filter_top_ora(up_data, n_cats$up)
  dn_top <- .filter_top_ora(dn_data, n_cats$down)

  if (!is.null(title)) {
    if (length(title) >= 2) {
      if (!is.null(names(title)) && any(tolower(names(title)) %in% c("up", "down"))) {
        nm <- tolower(names(title))
        if ("up" %in% nm) title_up <- title[[which(nm == "up")[1]]]
        if ("down" %in% nm) title_down <- title[[which(nm == "down")[1]]]
      } else {
        title_up <- title[1]
        title_down <- title[2]
      }
    }
  }
  .make_panel <- function(df, panel_title, color) {
    if (is.null(df) || nrow(df) == 0) {
      return(
        ggplot2::ggplot() + ggplot2::theme_void(base_size = 11 * text_scale) +
          ggplot2::ggtitle(panel_title)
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
        breaks = .bar_breaks(base_size),
        labels = .sci_label_expr,
        guide = ggplot2::guide_colorbar(reverse = TRUE, order = 1)
      ) +
      ggplot2::scale_size_continuous(
        range = c(3, 8),
        name = "Gene Count",
        guide = ggplot2::guide_legend(order = 2)
      ) +
      ggplot2::labs(x = "Gene Ratio", y = NULL, title = panel_title) +
      ggplot2::scale_x_continuous(labels = .decimal_labels, expand = ggplot2::expansion(mult = c(0.12, 0.15))) +
      .theme_enrichment(border_width = border_width, full_border = full_border,
                        base_size = base_size) +
      ggplot2::theme(
        plot.title = ggplot2::element_text(hjust = 0.5)
      )
    if (!is.null(xlim) || !is.null(ylim)) {
      p <- p + ggplot2::coord_cartesian(xlim = xlim, ylim = ylim)
    }
    p
  }

  # A side with no terms takes no room (0.3.9): the other side's panel is
  # drawn alone, at the full width, so its axis keeps its numbers apart.
  # Before, an empty half kept only its title.
  if (is.null(up_top) != is.null(dn_top)) {
    p <- if (is.null(up_top)) .make_panel(dn_top, title_down, col_down) else .make_panel(up_top, title_up, col_up)
    if (!is.null(title) && length(title) == 1) {
      p <- p + ggplot2::labs(subtitle = p$labels$title, title = title) +
        ggplot2::theme(plot.subtitle = ggplot2::element_text(hjust = 0.5))
    }
    attr(p, "width") <- width
    attr(p, "height") <- height
    return(p)
  }
  p_up <- .make_panel(up_top, title_up, col_up)
  p_dn <- .make_panel(dn_top, title_down, col_down)

  # Combine using patchwork; store intended dimensions as attributes
  p_combined <- p_up + p_dn + patchwork::plot_layout(ncol = 2)
  if (!is.null(title) && length(title) == 1) {
    # patchwork draws this title with the current default theme, whose
    # titles are 1.2 times its text size.
    p_combined <- p_combined + patchwork::plot_annotation(
      title = title,
      theme = ggplot2::theme(
        plot.title = ggplot2::element_text(hjust = 0.5, size = ggplot2::rel(1.2 * text_scale))
      )
    )
  }
  attr(p_combined, "width") <- width
  attr(p_combined, "height") <- height
  p_combined
}


# ============================================================================
# Plotting functions: GSEA (fgsea)
# ============================================================================

.viz_gsea_volcano <- function(
  df,
  top_n_labels = 10,
  top_n_labels_up = NULL,
  top_n_labels_down = NULL,
  label_terms = NULL,
  pvalue_type = "padj",
  p_cutoff = 0.05,
  label_wrap = 40,
  border_width = 0.2,
  full_border = TRUE,
  xlim = NULL,
  ylim = NULL,
  title = NULL,
  base_size = 13,
  col_up = .change_colours[["up"]],
  col_down = .change_colours[["down"]],
  col_ns = .change_colours[["unchanged"]],
  ...
) {
  text_scale <- .text_scale(base_size)
  pv_col <- if (pvalue_type == "pvalue") "pval" else "padj"
  pv_axis_label <- if (pvalue_type == "pvalue") expression(-log[10] ~ italic("P-value")) else expression(-log[10] ~ italic(FDR))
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

  # Determine significance categories
  plot_data$sig <- "Not Significant"
  sig_pos <- plot_data[[pv_col]] < p_cutoff & plot_data$NES > 0
  sig_neg <- plot_data[[pv_col]] < p_cutoff & plot_data$NES < 0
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
    "Significant (Positive)" = col_up,
    "Significant (Negative)" = col_down,
    "Not Significant" = col_ns
  )

  # Identify terms to label (rank by the selected p-value type)
  n_labels <- .parse_top_n_labels(top_n_labels, top_n_labels_up = top_n_labels_up, top_n_labels_down = top_n_labels_down)
  if (is.null(n_labels$up) || n_labels$up <= 0) {
    top_pos_terms <- character(0)
  } else {
    pos_df <- plot_data[sig_pos, ]
    pos_df <- pos_df[order(pos_df[[pv_col]]), ]
    top_pos_terms <- utils::head(pos_df$term_name, n_labels$up)
  }

  if (is.null(n_labels$down) || n_labels$down <= 0) {
    top_neg_terms <- character(0)
  } else {
    neg_df <- plot_data[sig_neg, ]
    neg_df <- neg_df[order(neg_df[[pv_col]]), ]
    top_neg_terms <- utils::head(neg_df$term_name, n_labels$down)
  }

  all_label_terms <- unique(c(top_pos_terms, top_neg_terms, label_terms))
  all_label_terms <- all_label_terms[!is.na(all_label_terms)]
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
      yintercept = -log10(p_cutoff),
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
    ggplot2::scale_x_continuous(labels = .decimal_labels) +
    ggplot2::scale_y_continuous(
      labels = .decimal_labels, expand = ggplot2::expansion(mult = c(0.02, 0.12))
    ) +
    ggrepel::geom_text_repel(
      ggplot2::aes(label = label, color = sig),
      size = 3.5 * text_scale,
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
      title = title,
      x = "Normalized Enrichment Score",
      y = pv_axis_label
    ) +
    .theme_enrichment(border_width = border_width, full_border = full_border,
                      base_size = base_size) +
    ggplot2::theme(
      legend.position = "bottom",
      legend.title = ggplot2::element_text(size = 12 * text_scale),
      legend.text = ggplot2::element_text(size = 11 * text_scale)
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
  n = 10,
  showCategory_up = NULL,
  showCategory_down = NULL,
  geneset_label = NULL,
  pvalue_type = "padj",
  p_cutoff = 0.05,
  label_wrap = 40,
  border_width = 0.2,
  full_border = TRUE,
  xlim = NULL,
  ylim = NULL,
  title = NULL,
  base_size = 13,
  col_up = .change_colours[["up"]],
  col_down = .change_colours[["down"]],
  ...
) {
  text_scale <- .text_scale(base_size)
  pv_col <- if (pvalue_type == "pvalue") "pval" else "padj"
  if (is.null(df) || nrow(df) == 0) {
    stop("No fgsea results to plot.")
  }
  n_cats <- .parse_show_category(n, showCategory_up = showCategory_up, showCategory_down = showCategory_down)

  # Filter significant
  sig_df <- df[df[[pv_col]] < p_cutoff, , drop = FALSE]
  if (nrow(sig_df) == 0) {
    stop(paste0("No significant terms (", pv_col, " < ", p_cutoff, ") to plot."))
  }
  # Select p-value column for color mapping
  sig_df$.pv <- sig_df[[pv_col]]

  # Top N most significant with positive NES
  pos_df <- sig_df[sig_df$NES > 0, , drop = FALSE]
  pos_df <- pos_df[order(pos_df[[pv_col]]), ]
  if (is.null(n_cats$up) || n_cats$up <= 0) {
    pos_df <- pos_df[0, , drop = FALSE]
  } else if (nrow(pos_df) > n_cats$up) {
    pos_df <- pos_df[1:n_cats$up, , drop = FALSE]
  }

  # Top N most significant with negative NES
  neg_df <- sig_df[sig_df$NES < 0, , drop = FALSE]
  neg_df <- neg_df[order(neg_df[[pv_col]]), ]
  if (is.null(n_cats$down) || n_cats$down <= 0) {
    neg_df <- neg_df[0, , drop = FALSE]
  } else if (nrow(neg_df) > n_cats$down) {
    neg_df <- neg_df[1:n_cats$down, , drop = FALSE]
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

  # Each bar in its direction's colour, shaded by its p-value (Q930).
  limits <- .fdr_limits(bar_df$.pv)
  bar_df$.colour <- .direction_shades(bar_df$.pv, bar_df$NES, limits, col_up, col_down)

  p <- ggplot2::ggplot(bar_df, ggplot2::aes(x = NES, y = y_pos)) +
    .add_stripes(length(levels(bar_df$y_pos))) +
    ggplot2::geom_col(width = 0.7, color = "black", linewidth = 0.2, fill = bar_df$.colour) +
    ggplot2::geom_text(
      ggplot2::aes(x = text_x, label = term_name, hjust = hjust),
      size = 3.5 * text_scale,
      color = "black"
    ) +
    .direction_legends(bar_df$NES, bar_df$y_pos, bar_df$.pv, bar_df$NES, limits,
                       col_up, col_down, pvalue_type, base_size) +
    ggplot2::labs(
      title = title,
      x = "Normalized Enrichment Score",
      y = ylab
    ) +
    ggplot2::scale_x_continuous(
      labels = .decimal_labels, limits = limits_x
    ) +
    .theme_enrichment(border_width = border_width, full_border = full_border,
                      base_size = base_size) +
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
  n = 10,
  showCategory_up = NULL,
  showCategory_down = NULL,
  pvalue_type = "padj",
  p_cutoff = 0.05,
  label_wrap = 40,
  border_width = 0.2,
  full_border = TRUE,
  xlim = NULL,
  ylim = NULL,
  title = NULL,
  base_size = 13,
  col_up = .change_colours[["up"]],
  col_down = .change_colours[["down"]],
  ...
) {
  text_scale <- .text_scale(base_size)
  pv_col <- if (pvalue_type == "pvalue") "pval" else "padj"
  if (!requireNamespace("ggridges", quietly = TRUE)) {
    stop(
      "Package 'ggridges' is required for ridge plots. ",
      "Install it with: install.packages('ggridges')"
    )
  }
  if (is.null(df) || nrow(df) == 0) {
    stop("No fgsea results to plot.")
  }

  n_cats <- .parse_show_category(n, showCategory_up = showCategory_up, showCategory_down = showCategory_down)
  sig_df <- df[df[[pv_col]] < p_cutoff, , drop = FALSE]
  if (nrow(sig_df) == 0) {
    stop(paste0("No significant terms (", pv_col, " < ", p_cutoff, ") to plot."))
  }

  # Top N most significant with positive NES
  pos_df <- sig_df[sig_df$NES > 0, , drop = FALSE]
  pos_df <- pos_df[order(pos_df[[pv_col]]), ]
  if (is.null(n_cats$up) || n_cats$up <= 0) {
    pos_df <- pos_df[0, , drop = FALSE]
  } else if (nrow(pos_df) > n_cats$up) {
    pos_df <- pos_df[1:n_cats$up, , drop = FALSE]
  }

  # Top N most significant with negative NES
  neg_df <- sig_df[sig_df$NES < 0, , drop = FALSE]
  neg_df <- neg_df[order(neg_df[[pv_col]]), ]
  if (is.null(n_cats$down) || n_cats$down <= 0) {
    neg_df <- neg_df[0, , drop = FALSE]
  } else if (nrow(neg_df) > n_cats$down) {
    neg_df <- neg_df[1:n_cats$down, , drop = FALSE]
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

  # The sets' names at the left, as the axis's labels: ggplot2 makes room
  # for them beside the panel, so none is cut off and none runs over a
  # ridge (0.3.4). Before, they sat inside the panel by the zero line, and
  # long ones ran out of its left edge. `label_wrap` sets their width.
  names <- stats::setNames(ridge_df$term_name, as.character(ridge_df$y_pos))

  # Each ridge and its genes' ticks in its direction's colour, shaded by
  # its p-value (Q930), looked up by the ridge's row after scaling, so no
  # colour scale is spent on them and the legend has one per direction.
  limits <- .fdr_limits(ridge_df[[pv_col]])
  ridge_colours <- .direction_shades(ridge_df[[pv_col]], ridge_df$NES, limits, col_up, col_down)
  shade_of <- function(y) ridge_colours[pmin(pmax(round(y), 1L), length(ridge_colours))]

  p <- ggplot2::ggplot(long_df, ggplot2::aes(x = LFC, y = y_pos)) +
    .add_stripes(length(levels(long_df$y_pos))) +
    ggridges::geom_density_ridges(
      ggplot2::aes(fill = ggplot2::after_scale(shade_of(y)),
                   point_color = ggplot2::after_scale(shade_of(y))),
      jittered_points = TRUE,
      position = ggridges::position_points_jitter(width = 0.05, height = 0),
      point_shape = '|',
      point_size = 3,
      point_alpha = 1,
      alpha = 0.7,
      rel_min_height = 0.01
    ) +
    ggplot2::scale_x_continuous(labels = .decimal_labels) +
    ggplot2::scale_y_discrete(labels = names) +
    .direction_legends(rep(0, nrow(ridge_df)), factor(ridge_df$y_pos, levels = levels(long_df$y_pos)),
                       ridge_df[[pv_col]], ridge_df$NES, limits, col_up, col_down, pvalue_type,
                       base_size) +
    ggplot2::geom_vline(xintercept = 0, linetype = "dashed", color = "black") +
    ggplot2::labs(
      title = title,
      x = bquote(log[2] * "(Fold Change)"),
      y = NULL
    ) +
    .theme_enrichment(border_width = border_width, full_border = full_border,
                      base_size = base_size) +
    ggplot2::theme(
      # The names at the size they had inside the panel.
      axis.text.y = ggplot2::element_text(size = 3.5 * ggplot2::.pt * text_scale, colour = "black",
                                          lineheight = 0.9),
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
