#' Create a Combined Volcano and GSEA Running Score Plot
#'
#' Generates a combined plot containing a volcano plot and a GSEA running score
#' and barcode plot underneath. Genes belonging to the selected pathways are
#' highlighted with specific colors in the volcano plot, and overlapping genes
#' (belonging to multiple pathways) are drawn with multiple colored rings.
#'
#' @param gsea_res A list containing \code{result} and \code{ranks}, as returned
#'   by \code{runEnrichment(..., method = "fgsea")}.
#' @param pathways Character vector of pathway names to plot. If \code{NULL} (default),
#'   the most significant upregulated and downregulated pathways will be selected.
#' @param colors Character vector of colors for the selected pathways. If \code{NULL},
#'   a default distinct palette (from \code{vizQuadrantScatter}) is used.
#' @param label_genes Character vector of specific gene symbols to label in the
#'   volcano plot regardless of either cutoff, or \code{NULL}.
#' @param top_n_genes_per_pathway Integer. Number of top up- and down-regulated
#'   member genes to label per pathway, ranked by adjusted p-value. Default
#'   is \code{5}.
#' @param label_beyond_threshold Logical. By default (\code{TRUE}), automatic
#'   labels require both \code{padj < padj_cutoff} and
#'   \code{|log2FoldChange| > lfc_threshold}. Set to \code{FALSE} to rank
#'   significant member genes regardless of fold-change magnitude.
#' @param species Character. \code{"human"} or \code{"mouse"}. Used to fetch
#'   pathway gene lists. Default is \code{"human"}.
#' @param lfc_col Character. Column name in \code{gsea_res$ranks} containing
#'   log2 fold-change values. Default is \code{"log2FoldChange"}.
#' @param padj_col Character. Column name in \code{gsea_res$ranks} containing
#'   adjusted p-values. Default is \code{"padj"}.
#' @param gene_col Character. Column name in \code{gsea_res$ranks} containing
#'   gene symbols. Default is \code{"symbol"} (note: \code{runEnrichment} renames
#'   the gene column dynamically, often to \code{"symbol"}).
#' @param lfc_threshold Numeric. The log2 fold-change threshold used for
#'   significance filtering when labeling genes. Default is \code{1}.
#' @param padj_cutoff Numeric. Adjusted p-value cutoff for significance when
#'   labeling genes. Default is \code{0.05}.
#' @param baseMean_col Character. Column containing mean expression values.
#'   When present, point size is scaled by \code{log10(baseMean + 1)}.
#' @param shade_alpha Numeric. Alpha transparency for significance-region
#'   shading. Default is \code{0.04}.
#' @param barcode_alpha Numeric. Alpha transparency for the preranked list barcode lines. Default is \code{0.35}.
#' @param highlight_alpha Numeric. Alpha transparency for the highlighted pathway points. Default is \code{0.75}.
#' @param full_border Logical. Draw a complete panel border when \code{TRUE}
#'   or an L-shaped axis border when \code{FALSE}. Default is \code{TRUE}.
#' @param point_size Numeric. Base point size for the volcano plot. Default is \code{1.2}.
#' @param point_alpha Numeric. Alpha transparency for the volcano points. Default is \code{0.7}.
#' @param label_size Numeric. Text size for gene labels. Default is \code{4}.
#' @param title Character. Plot title for the volcano plot. Default is \code{"GSEA Volcano Plot"}.
#' @param size_title Character or expression. Title of the point-size
#'   legend, shown when \code{baseMean_col} is present. Its keys are the
#'   means themselves (10, 100, 1,000), while point sizes follow
#'   \code{log10(baseMean + 1)}. Default is \code{"Mean expression"}.
#'
#' @return A \code{ggplot} object containing the combined plot.
#'
#' @importFrom stats complete.cases setNames
#' @export
vizGSEAVolcano <- function(
  gsea_res,
  pathways = NULL,
  colors = NULL,
  label_genes = NULL,
  top_n_genes_per_pathway = 5,
  species = "human",
  lfc_col = "log2FoldChange",
  padj_col = "padj",
  gene_col = "symbol",
  lfc_threshold = 1,
  padj_cutoff = 0.05,
  baseMean_col = "baseMean",
  shade_alpha = 0.04,
  barcode_alpha = 0.35,
  highlight_alpha = 0.75,
  full_border = TRUE,
  point_size = 1.2,
  point_alpha = 0.7,
  label_size = 4,
  title = "GSEA Volcano Plot",
  size_title = "Mean expression",
  label_beyond_threshold = TRUE
) {
  # ── Check required packages ──────────────────────────────────────────────────
  if (!requireNamespace("ggplot2", quietly = TRUE)) {
    stop("Package 'ggplot2' is required.")
  }
  if (!requireNamespace("dplyr", quietly = TRUE)) {
    stop("Package 'dplyr' is required.")
  }

  # ── Validate Input ──────────────────────────────────────────────────────────
  if (
    !is.list(gsea_res) || is.null(gsea_res$result) || is.null(gsea_res$ranks)
  ) {
    stop(
      "'gsea_res' must be the list output of runEnrichment(..., method = 'fgsea')."
    )
  }

  res_tbl <- gsea_res$result
  ranks_tbl <- gsea_res$ranks

  # Handle dynamic gene_col name from runEnrichment if the user provided one
  if (!gene_col %in% colnames(ranks_tbl)) {
    # Try to fallback to the first column if it looks like a gene column
    if (colnames(ranks_tbl)[1] != "rank") {
      gene_col <- colnames(ranks_tbl)[1]
    } else {
      stop(sprintf("Gene column '%s' not found in gsea_res$ranks.", gene_col))
    }
  }

  # ── Select Pathways ────────────────────────────────────────────────────────
  if (is.null(pathways)) {
    # Default: top 1 UP and top 1 DOWN by padj
    top_up <- dplyr::filter(res_tbl, NES > 0)
    top_up <- dplyr::arrange(top_up, padj)
    top_up <- utils::head(top_up, 1)
    top_up <- dplyr::pull(top_up, pathway)
    top_down <- dplyr::filter(res_tbl, NES < 0)
    top_down <- dplyr::arrange(top_down, padj)
    top_down <- utils::head(top_down, 1)
    top_down <- dplyr::pull(top_down, pathway)
    pathways <- unique(c(top_up, top_down))
    if (length(pathways) == 0) {
      stop(
        "No significant pathways found in gsea_res$result to plot automatically."
      )
    }
    message("Auto-selected pathways: ", paste(pathways, collapse = ", "))
  } else {
    missing_pw <- setdiff(pathways, res_tbl$pathway)
    if (length(missing_pw) > 0) {
      stop(
        "The following pathways are not present in gsea_res$result:\n  ",
        paste(missing_pw, collapse = ", ")
      )
    }
  }

  # ── Fetch Pathway Gene Lists ───────────────────────────────────────────────
  src <- res_tbl$source[1]
  if (grepl(":", src)) {
    parts <- strsplit(src, ":")[[1]]
    geneset <- parts[1]
    subcategory <- parts[2]
  } else {
    geneset <- src
    subcategory <- NULL
  }

  if (!is.null(gsea_res$pathways)) {
    all_pathways <- gsea_res$pathways
  } else if (geneset == "custom") {
    stop(
      "This legacy custom-GMT result does not contain pathway definitions. Re-run runEnrichment() with the current PubOmixR version."
    )
  } else if (geneset == "TRANSFAC") {
    all_pathways <- .get_msigdbr_pathways(species)
  } else {
    pw_data <- .get_geneset_fgsea_pathways(geneset, subcategory, species)
    all_pathways <- pw_data$pathways
  }

  # ── Calculate GSEA Running Scores ──────────────────────────────────────────
  stats <- ranks_tbl$rank
  names(stats) <- ranks_tbl[[gene_col]]
  stats <- sort(stats, decreasing = TRUE)
  n_genes <- length(stats)

  calculate_gsea_res <- function(st, pw_genes) {
    in_pw <- names(st) %in% pw_genes
    weights <- abs(st)
    weights[!in_pw] <- 0
    sum_weights <- sum(weights)
    if (sum_weights == 0) {
      return(data.frame(
        rank = 1:n_genes,
        res = 0,
        in_pw = in_pw,
        gene = names(st)
      ))
    }
    P_hit <- cumsum(weights) / sum_weights
    P_miss <- cumsum(!in_pw) / sum(!in_pw)
    data.frame(
      rank = 1:n_genes,
      res = P_hit - P_miss,
      in_pw = in_pw,
      gene = names(st)
    )
  }

  gsea_dfs <- list()
  for (pw in pathways) {
    pw_genes <- all_pathways[[pw]]
    df_pw <- calculate_gsea_res(stats, pw_genes)
    df_pw$pathway <- pw
    gsea_dfs[[pw]] <- df_pw
  }
  gsea_df <- do.call(rbind, gsea_dfs)
  gsea_df$pathway <- factor(gsea_df$pathway, levels = pathways)

  # ── Prepare Volcano Plot Data and Y-axis Shifting ──────────────────────────
  df_volcano <- ranks_tbl
  df_volcano$neg_log10_padj <- -log10(df_volcano[[padj_col]])
  finite_vals <- df_volcano$neg_log10_padj[is.finite(df_volcano$neg_log10_padj)]
  if (length(finite_vals) > 0 && any(is.infinite(df_volcano$neg_log10_padj))) {
    max_finite <- max(finite_vals, na.rm = TRUE)
    df_volcano$neg_log10_padj[is.infinite(df_volcano$neg_log10_padj)] <- max_finite * 1.05
  }

  max_y <- suppressWarnings(max(df_volcano$neg_log10_padj, na.rm = TRUE))
  if (is.infinite(max_y) || is.na(max_y)) max_y <- 10
  if (max_y <= 0) max_y <- 1

  # The barcode plot takes up 15% of the volcano plot's height
  shift_y <- max_y * 0.15
  
  # Check for baseMean
  has_basemean <- baseMean_col %in% colnames(df_volcano)
  if (has_basemean) {
    df_volcano[[baseMean_col]][is.na(df_volcano[[baseMean_col]])] <- 0
    df_volcano$log10_baseMean <- log10(df_volcano[[baseMean_col]] + 1)
    
    # Calculate mapped sizes between 0.15 and 3
    min_bm <- min(df_volcano$log10_baseMean, na.rm = TRUE)
    max_bm <- max(df_volcano$log10_baseMean, na.rm = TRUE)
    if (max_bm == min_bm) max_bm <- min_bm + 1
    df_volcano$mapped_size <- 0.15 + (df_volcano$log10_baseMean - min_bm) / (max_bm - min_bm) * (3 - 0.15)
  } else {
    df_volcano$mapped_size <- point_size
  }
  
  df_volcano$y_pos <- df_volcano$neg_log10_padj + shift_y

  # Determine layers for genes overlapping in multiple pathways
  pw_genes_df <- data.frame(gene = character(), pathway = character(), stringsAsFactors = FALSE)
  for (pw in pathways) {
    pw_genes_df <- rbind(pw_genes_df, data.frame(gene = all_pathways[[pw]], pathway = pw, stringsAsFactors = FALSE))
  }
  pw_genes_df <- pw_genes_df[pw_genes_df$gene %in% df_volcano[[gene_col]], ]
  
  # Assign a layer index to each occurrence of a gene (1st pathway = layer 1, 2nd = layer 2, etc.)
  pw_genes_df <- dplyr::group_by(pw_genes_df, gene)
  pw_genes_df <- dplyr::mutate(pw_genes_df, layer_idx = dplyr::row_number())
  pw_genes_df <- dplyr::ungroup(pw_genes_df)
  
  pw_genes_df <- dplyr::left_join(
    pw_genes_df,
    df_volcano,
    by = stats::setNames(gene_col, "gene")
  )
  pw_genes_df$pathway <- factor(pw_genes_df$pathway, levels = pathways)

  df_grey <- df_volcano[!df_volcano[[gene_col]] %in% pw_genes_df$gene, ]
  
  # Colors for significant quadrants shading
  fill_up_high <- grDevices::adjustcolor(.change_colours[["up"]], alpha.f = shade_alpha)
  fill_down_high <- grDevices::adjustcolor(.change_colours[["down"]], alpha.f = shade_alpha)
  sig_y <- -log10(padj_cutoff) + shift_y

  # ── Assign Colors ──────────────────────────────────────────────────────────
  if (is.null(colors)) {
    # Default palette from vizQuadrantScatter
    default_colors <- c(
      .change_colours[["up"]], .change_colours[["down"]], "#FF7F00", "#6A3D9A",
      "#33A02C", .change_colours[["up_low"]], .change_colours[["down_low"]], "#B2DF8A"
    )
    colors <- default_colors[1:min(length(pathways), length(default_colors))]
    if (length(pathways) > length(default_colors)) {
      # Fallback if too many pathways
      if (requireNamespace("scales", quietly = TRUE)) {
        colors <- c(colors, scales::hue_pal()(length(pathways) - length(default_colors)))
      } else {
        colors <- c(colors, grDevices::rainbow(length(pathways) - length(default_colors)))
      }
    }
  }
  names(colors) <- pathways

  # ── Set up Barcode area parameters ─────────────────────────────────────────
  # Barcode area: starts with padding above x-axis, height = 65% of shift_y
  barcode_start_y <- shift_y * 0.20
  barcode_h <- shift_y * 0.65
  barcode_step <- barcode_h / max(1, length(pathways))

  # ── 1. Build Single Combined Plot ──────────────────────────────────────────
  p_volc <- ggplot2::ggplot() +
    # Zone shading for significant regions (lfc < -lfc_threshold or lfc > lfc_threshold)
    ggplot2::annotate("rect", xmin = -Inf, xmax = -lfc_threshold, 
                      ymin = sig_y, ymax = Inf, 
                      fill = fill_down_high, 
                      color = NA) +
    ggplot2::annotate("rect", xmin = lfc_threshold, xmax = Inf, 
                      ymin = sig_y, ymax = Inf, 
                      fill = fill_up_high, 
                      color = NA) +
    
    # Volcano cutoffs (drawn only in the volcano region)
    ggplot2::geom_segment(ggplot2::aes(x = -lfc_threshold, xend = -lfc_threshold, y = shift_y, yend = Inf), linetype = "dashed", color = "grey40") +
    ggplot2::geom_segment(ggplot2::aes(x = lfc_threshold, xend = lfc_threshold, y = shift_y, yend = Inf), linetype = "dashed", color = "grey40") +
    ggplot2::geom_hline(yintercept = -log10(padj_cutoff) + shift_y, linetype = "dashed", color = "grey40")

  # Barcodes inside Volcano plot (preranked list plot using LFC)
  # Plotted before points to ensure they are visually below the dots
  p_volc <- p_volc +
    ggplot2::geom_segment(data = pw_genes_df,
                          ggplot2::aes(x = .data[[lfc_col]], xend = .data[[lfc_col]],
                                       y = barcode_start_y + (as.numeric(pathway) - 1) * barcode_step,
                                       yend = barcode_start_y + as.numeric(pathway) * barcode_step,
                                       color = pathway),
                          alpha = barcode_alpha)

  # Grey dots (NS or not in pathway)
  if (has_basemean) {
    p_volc <- p_volc +
      ggplot2::geom_point(data = df_grey, 
                          ggplot2::aes(x = .data[[lfc_col]], y = y_pos, size = log10_baseMean), 
                          color = "grey85", alpha = point_alpha)
  } else {
    p_volc <- p_volc +
      ggplot2::geom_point(data = df_grey, 
                          ggplot2::aes(x = .data[[lfc_col]], y = y_pos), 
                          size = point_size, color = "grey85", alpha = point_alpha)
  }
  
  # Layer 1: Solid colored points
  if (has_basemean) {
    p_volc <- p_volc +
      ggplot2::geom_point(data = dplyr::filter(pw_genes_df, layer_idx == 1),
                          ggplot2::aes(x = .data[[lfc_col]], y = y_pos, color = pathway, size = log10_baseMean),
                          alpha = highlight_alpha)
  } else {
    p_volc <- p_volc +
      ggplot2::geom_point(data = dplyr::filter(pw_genes_df, layer_idx == 1),
                          ggplot2::aes(x = .data[[lfc_col]], y = y_pos, color = pathway),
                          size = point_size, alpha = highlight_alpha)
  }
  
  # Layers > 1: Hollow outer rings for overlapping genes
  max_layer <- suppressWarnings(max(pw_genes_df$layer_idx, na.rm = TRUE))
  if (max_layer > 1 && !is.infinite(max_layer)) {
    for (l in 2:max_layer) {
      df_l <- dplyr::filter(pw_genes_df, layer_idx == l)
      if (has_basemean) {
        df_l$log10_baseMean_ring <- df_l$log10_baseMean + (l - 1) * 0.8
        p_volc <- p_volc +
          ggplot2::geom_point(data = df_l,
                              ggplot2::aes(x = .data[[lfc_col]], y = y_pos, color = pathway, size = log10_baseMean_ring),
                              shape = 1, stroke = 1.2, alpha = highlight_alpha, show.legend = FALSE)
      } else {
        p_volc <- p_volc +
          ggplot2::geom_point(data = df_l,
                              ggplot2::aes(x = .data[[lfc_col]], y = y_pos, color = pathway),
                              size = point_size + (l - 1) * 1.5,
                              shape = 1, stroke = 1.2, alpha = highlight_alpha, show.legend = FALSE)
      }
    }
  }
  
  p_volc <- p_volc + ggplot2::scale_color_manual(values = colors, guide = "none")

  if (has_basemean) {
    p_volc <- p_volc +
      ggplot2::scale_size_continuous(
        name = size_title,
        range = c(0.15, 3),
        breaks = .count_breaks,
        labels = .count_labels
      ) +
      ggplot2::guides(
        size = ggplot2::guide_legend(
          override.aes = list(color = "grey30", alpha = 0.8)
        )
      )
  }

  # Labeling
  y_top <- max_y + shift_y + max_y * 0.08
  label_y_max <- y_top - (max_y * 0.04)

  automatic_labels <- character()
  minimum_change <- if (label_beyond_threshold) lfc_threshold else 0
  if (top_n_genes_per_pathway > 0) {
    for (pw in pathways) {
      sub_up <- dplyr::filter(
        pw_genes_df,
        pathway == pw,
        .data[[lfc_col]] > minimum_change,
        .data[[padj_col]] < padj_cutoff
      )
      sub_up <- dplyr::arrange(sub_up, .data[[padj_col]])
      sub_up <- utils::head(sub_up, top_n_genes_per_pathway)
      sub_down <- dplyr::filter(
        pw_genes_df,
        pathway == pw,
        .data[[lfc_col]] < -minimum_change,
        .data[[padj_col]] < padj_cutoff
      )
      sub_down <- dplyr::arrange(sub_down, .data[[padj_col]])
      sub_down <- utils::head(sub_down, top_n_genes_per_pathway)
      automatic_labels <- unique(c(automatic_labels, sub_up$gene, sub_down$gene))
    }
  }
  if (length(automatic_labels) > 0 || length(label_genes) > 0) {
    if (!requireNamespace("ggrepel", quietly = TRUE)) {
      warning("Package 'ggrepel' is needed for labels.")
    } else {
      eligible <- pw_genes_df$gene %in% automatic_labels
      if (label_beyond_threshold) {
        eligible <- eligible & pw_genes_df[[padj_col]] < padj_cutoff &
          abs(pw_genes_df[[lfc_col]]) > lfc_threshold
      }
      label_rows <- which(pw_genes_df$layer_idx == 1 &
                            (eligible | pw_genes_df$gene %in% label_genes))
      label_df <- pw_genes_df[label_rows, ]
      other_labels <- df_grey[df_grey[[gene_col]] %in% label_genes, ]
      if (nrow(other_labels)) {
        other_labels$gene <- other_labels[[gene_col]]
        label_df <- dplyr::bind_rows(label_df, other_labels)
      }
      p_volc <- p_volc + ggrepel::geom_text_repel(
        data = label_df,
        ggplot2::aes(x = .data[[lfc_col]], y = y_pos, label = gene, color = pathway),
        size = label_size, show.legend = FALSE, max.overlaps = Inf,
        box.padding = 0.5, point.padding = 0.3,
        ylim = c(shift_y, label_y_max)
      )
    }
  }

  # Custom y-axis breaks and labels
  volc_breaks <- pretty(c(0, max_y), n = 5)
  y_breaks <- volc_breaks + shift_y
  y_labels <- volc_breaks
  
  # Add pathway labels over barcodes (NES and padj only)
  pw_res <- dplyr::filter(gsea_res$result, pathway %in% pathways)
  annot_df <- data.frame(pathway = pathways)
  annot_df$y_pos <- barcode_start_y + (as.numeric(factor(annot_df$pathway, levels = pathways)) - 1) * barcode_step + (barcode_step / 2)
  idx <- match(annot_df$pathway, pw_res$pathway)
  annot_df$NES <- pw_res$NES[idx]
  annot_df$padj <- pw_res$padj[idx]
  
  # Calculate significant up/down member genes for each pathway
  counts_df <- dplyr::group_by(pw_genes_df, pathway)
  counts_df <- dplyr::summarise(
    counts_df,
    n_up = sum(.data[[padj_col]] < padj_cutoff & .data[[lfc_col]] > lfc_threshold, na.rm = TRUE),
    n_down = sum(.data[[padj_col]] < padj_cutoff & .data[[lfc_col]] < -lfc_threshold, na.rm = TRUE),
    .groups = "drop"
  )
  annot_df <- dplyr::left_join(annot_df, counts_df, by = "pathway")
  annot_df$n_up[is.na(annot_df$n_up)] <- 0
  annot_df$n_down[is.na(annot_df$n_down)] <- 0
  
  annot_df$label_left <- .to_sentence_case(annot_df$pathway)
  
  # Format padj using plotmath for scientific notation and italics; no
  # text in a figure is bold (0.3.3).
  format_padj_plotmath <- function(x) {
    if (is.na(x)) return("italic('NA')")
    if (x == 0) return("italic('0')")
    if (x >= 0.001 & x <= 1) {
      return(sprintf("italic('%g')", signif(x, 2)))
    }
    s <- sprintf("%e", x)
    parts <- strsplit(s, "e")[[1]]
    base <- as.character(signif(as.numeric(parts[1]), 2))
    exp <- as.character(as.integer(parts[2]))
    return(sprintf("italic('%s') %%*%% italic('10')^italic('%s')", base, exp))
  }
  
  annot_df$padj_math <- sapply(annot_df$padj, format_padj_plotmath)
  annot_df$label_right <- sprintf("'NES: %.2f | ' ~ italic('FDR: ') ~ %s", 
                                  annot_df$NES, annot_df$padj_math)
                                  
  min_lfc <- min(df_volcano[[lfc_col]], na.rm = TRUE)
  max_lfc <- max(df_volcano[[lfc_col]], na.rm = TRUE)
  
  p_volc <- p_volc +
    ggplot2::geom_text(data = annot_df,
                       ggplot2::aes(x = min_lfc, y = y_pos, label = label_left, color = pathway),
                       hjust = 0, vjust = 0.5, size = 4, fontface = "plain", show.legend = FALSE) +
    ggplot2::geom_text(data = annot_df,
                       ggplot2::aes(x = max_lfc, y = y_pos, label = label_right, color = pathway),
                       hjust = 1, vjust = 0.5, size = 4, fontface = "plain", show.legend = FALSE, parse = TRUE)
  
  # Add up/down counts at the top of the volcano plot in one line (e.g. "65 | 12")
  x_mid_down_high <- (min_lfc + (-lfc_threshold)) / 2
  x_mid_up_high <- (lfc_threshold + max_lfc) / 2
  
  dx <- (max_lfc - min_lfc) * 0.035
  n_pw <- length(pathways)
  
  build_tokens_df <- function(counts, x_center, y_pos) {
    tokens_list <- list()
    offsets <- (seq_len(2 * n_pw - 1) - n_pw) * dx
    for (i in seq_len(n_pw)) {
      idx_num <- 2 * i - 1
      tokens_list[[idx_num]] <- data.frame(
        x = x_center + offsets[idx_num],
        y = y_pos,
        label = as.character(counts[i]),
        color = unname(colors[pathways[i]]),
        stringsAsFactors = FALSE
      )
      if (i < n_pw) {
        idx_sep <- 2 * i
        tokens_list[[idx_sep]] <- data.frame(
          x = x_center + offsets[idx_sep],
          y = y_pos,
          label = "|",
          color = "grey40",
          stringsAsFactors = FALSE
        )
      }
    }
    do.call(rbind, tokens_list)
  }
  
  down_counts <- annot_df$n_down[match(pathways, annot_df$pathway)]
  up_counts   <- annot_df$n_up[match(pathways, annot_df$pathway)]
  
  tokens_down <- build_tokens_df(down_counts, x_mid_down_high, y_top)
  tokens_up   <- build_tokens_df(up_counts, x_mid_up_high, y_top)
  all_top_tokens <- rbind(tokens_down, tokens_up)
  
  p_volc <- p_volc +
    ggplot2::geom_text(data = all_top_tokens,
                       ggplot2::aes(x = x, y = y, label = label),
                       color = all_top_tokens$color,
                       hjust = 0.5, vjust = 1, size = 4.8, fontface = "plain", show.legend = FALSE)
  
  p_volc <- p_volc + 
    ggplot2::scale_x_continuous(labels = .decimal_labels) +
    ggplot2::scale_y_continuous(
      breaks = y_breaks, 
      labels = .decimal_labels(y_labels),
      expand = ggplot2::expansion(mult = c(0.015, 0.05))
    ) +
    ggplot2::labs(title = title, x = bquote(log[2] * "(Fold Change)"), y = expression(-log[10] ~ italic(FDR))) +
    .pubomixr_theme(border_width = 0.4, full_border = full_border,
                    legend_position = if (has_basemean) "bottom" else "none") +
    ggplot2::theme(
      legend.title = ggplot2::element_text(size = 12),
      legend.text = ggplot2::element_text(size = 11),
      axis.title = ggplot2::element_text(size = 13, color = "black")
    )

  return(p_volc)
}
