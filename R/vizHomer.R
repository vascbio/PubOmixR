#' HomerData Class
#'
#' An S4 class to store parsed HOMER known motif discovery results.
#'
#' @slot motif_data A data.frame containing the parsed known motif results with
#'   columns: rank, motif_name, consensus, p_value, log_p_value, fdr,
#'   target_num, target_pct, bg_num, bg_pct.
#' @slot logo_files A character vector of file paths to motif logo PNG images,
#'   ordered by rank.
#' @slot homer_dir A character string of the original HOMER output directory.
#'
#' @export
#' @importFrom methods setClass new validObject
setClass("HomerData",
  representation(
    motif_data = "data.frame",
    logo_files = "character",
    homer_dir  = "character"
  ),
  validity = function(object) {
    errors <- character()

    # Check motif_data is not empty
    if (nrow(object@motif_data) == 0) {
      errors <- c(errors, "motif_data must have at least one row")
    }

    # Check required columns exist
    required_cols <- c("rank", "motif_name", "consensus", "log_p_value",
                       "target_pct")
    missing_cols <- setdiff(required_cols, colnames(object@motif_data))
    if (length(missing_cols) > 0) {
      errors <- c(errors,
        paste("motif_data is missing columns:", paste(missing_cols, collapse = ", ")))
    }

    # Check logo_files length matches motif_data rows
    if (length(object@logo_files) != nrow(object@motif_data)) {
      errors <- c(errors,
        "Length of logo_files must match the number of rows in motif_data")
    }

    if (length(errors) == 0) TRUE else errors
  }
)


#' Constructor for HomerData
#'
#' @param motif_data A data.frame of parsed HOMER results.
#' @param logo_files A character vector of paths to motif logo PNG files.
#' @param homer_dir The path to the HOMER output directory.
#'
#' @return A \code{HomerData} object.
#' @rdname HomerData-class
#' @export
HomerData <- function(motif_data, logo_files, homer_dir) {
  new("HomerData",
    motif_data = motif_data,
    logo_files = logo_files,
    homer_dir  = homer_dir
  )
}


#' Show method for HomerData
#'
#' @param object A HomerData object.
#' @importFrom methods setMethod
setMethod("show", "HomerData", function(object) {
  cat("HomerData object\n")
  cat("  HOMER directory:", object@homer_dir, "\n")
  cat("  Number of motifs:", nrow(object@motif_data), "\n")
  cat("  Top motifs:\n")
  n_show <- min(5, nrow(object@motif_data))
  for (i in seq_len(n_show)) {
    cat(sprintf("    %2d. %s (logP = %.1f, target = %.1f%%)\n",
      object@motif_data$rank[i],
      object@motif_data$motif_name[i],
      object@motif_data$log_p_value[i],
      object@motif_data$target_pct[i]
    ))
  }
  if (nrow(object@motif_data) > 5) {
    cat(sprintf("    ... and %d more motifs\n", nrow(object@motif_data) - 5))
  }
})


#' Read HOMER Known Motif Results Directory
#'
#' Parses a HOMER output directory containing \code{knownResults.txt} and
#' the \code{knownResults/} subdirectory with motif logo images. Returns a
#' \code{HomerData} object.
#'
#' @param homer_dir Character string. Path to the HOMER output directory
#'   (the directory containing \code{knownResults.txt} or \code{homerMotifs.all.motifs}).
#' @param motif_type Character string. Type of motifs to read: "known" or "de novo".
#'   Default is "known".
#' @param p_threshold Numeric. Only include motifs with a raw p-value below
#'   this threshold. Default is \code{0.05}.
#' @param top_n Integer or NULL. If specified, only return the top N most
#'   significant motifs. Default is NULL (return all).
#'
#' @return A \code{\link{HomerData}} object containing the parsed results.
#'
#' @details
#' The function expects the HOMER output directory to contain:
#' \itemize{
#'   \item \code{knownResults.txt}: Tab-delimited file with known motif
#'     enrichment statistics.
#'   \item \code{knownResults/}: Subdirectory containing motif logo images
#'     named as \code{known<N>.logo.png} (e.g., \code{known1.logo.png}).
#' }
#'
#' The \code{knownResults.txt} file is expected to have the following columns
#' (tab-separated):
#' \enumerate{
#'   \item Motif Name
#'   \item Consensus
#'   \item P-value
#'   \item Log P-value
#'   \item q-value (Benjamini)
#'   \item Number of Target Sequences with Motif(of total)
#'   \item \% of Target Sequences with Motif
#'   \item Number of Background Sequences with Motif(of total)
#'   \item \% of Background Sequences with Motif
#' }
#'
#' @examples
#' \dontrun{
#' # Read HOMER results from a directory
#' homer_data <- readHomerDir("/path/to/homer/output")
#'
#' # Read only top 20 motifs
#' homer_data <- readHomerDir("/path/to/homer/output", top_n = 20)
#' }
#'
#' @export
readHomerDir <- function(homer_dir, motif_type = c("known", "de novo"), p_threshold = 0.05, top_n = NULL) {
  motif_type <- match.arg(motif_type)
  
  # --- Validate inputs ---
  homer_dir <- normalizePath(homer_dir, mustWork = TRUE)
  if (length(p_threshold) != 1L || !is.numeric(p_threshold) ||
      is.na(p_threshold) || p_threshold <= 0 || p_threshold > 1) {
    stop("'p_threshold' must be one numeric value in (0, 1].")
  }
  if (!is.null(top_n) &&
      (length(top_n) != 1L || !is.numeric(top_n) || is.na(top_n) ||
       top_n < 1 || top_n != as.integer(top_n))) {
    stop("'top_n' must be NULL or a positive integer.")
  }

  if (motif_type == "known") {
    results_file <- file.path(homer_dir, "knownResults.txt")
    if (!file.exists(results_file)) {
      stop(
        "Cannot find 'knownResults.txt' in: ",
        homer_dir,
        "\nMake sure this is a valid HOMER output directory."
      )
    }

    logo_dir <- file.path(homer_dir, "knownResults")
    if (!dir.exists(logo_dir)) {
      stop(
        "Cannot find 'knownResults/' subdirectory in: ",
        homer_dir,
        "\nMake sure this is a valid HOMER output directory."
      )
    }

    # --- Parse knownResults.txt ---
    # Read the data (skip header)
    raw_data <- utils::read.delim(
      results_file,
      header = TRUE,
      sep = "\t",
      stringsAsFactors = FALSE,
      check.names = FALSE,
      comment.char = ""
    )

    if (ncol(raw_data) < 9) {
      stop(
        "knownResults.txt has fewer than 9 columns. ",
        "Expected HOMER known motif results format."
      )
    }

    # Extract and rename the key columns
    motif_data <- data.frame(
      rank = seq_len(nrow(raw_data)),
      motif_name = .extract_tf_name(raw_data[[1]]),
      motif_full = raw_data[[1]],
      consensus = raw_data[[2]],
      p_value = as.numeric(raw_data[[3]]),
      log_p_value = as.numeric(raw_data[[4]]),
      fdr = as.numeric(raw_data[[5]]),
      target_num = .parse_count_column(raw_data[[6]]),
      target_pct = .parse_pct_column(raw_data[[7]]),
      bg_num = .parse_count_column(raw_data[[8]]),
      bg_pct = .parse_pct_column(raw_data[[9]]),
      stringsAsFactors = FALSE
    )
  } else {
    # motif_type == "de novo"
    results_file <- file.path(homer_dir, "homerMotifs.all.motifs")
    if (!file.exists(results_file)) {
      stop(
        "Cannot find 'homerMotifs.all.motifs' in: ",
        homer_dir,
        "\nMake sure this is a valid HOMER output directory."
      )
    }

    logo_dir <- file.path(homer_dir, "homerResults")
    if (!dir.exists(logo_dir)) {
      stop(
        "Cannot find 'homerResults/' subdirectory in: ",
        homer_dir,
        "\nMake sure this is a valid HOMER output directory."
      )
    }

    lines <- readLines(results_file)
    header_lines <- lines[grepl("^>", lines)]

    if (length(header_lines) == 0) {
      stop("No motifs found in homerMotifs.all.motifs")
    }

    parsed <- lapply(header_lines, function(x) {
      parts <- strsplit(x, "\t")[[1]]
      consensus <- gsub(">", "", parts[1])
      motif_name <- parts[2]
      log_p_value <- as.numeric(parts[4])
      stats <- parts[6]
      target_num <- as.numeric(sub(".*T:([0-9.]+)\\(.*", "\\1", stats))
      target_pct <- as.numeric(sub(".*T:[0-9.]+\\(([0-9.]+)%\\).*", "\\1", stats))
      bg_num <- as.numeric(sub(".*B:([0-9.]+)\\(.*", "\\1", stats))
      bg_pct <- as.numeric(sub(".*B:[0-9.]+\\(([0-9.]+)%\\).*", "\\1", stats))
      p_value <- as.numeric(sub(".*P:([0-9eE.+-]+).*", "\\1", stats))

      data.frame(
        motif_name = motif_name,
        motif_full = motif_name,
        consensus = consensus,
        p_value = p_value,
        log_p_value = log_p_value,
        fdr = NA,
        target_num = target_num,
        target_pct = target_pct,
        bg_num = bg_num,
        bg_pct = bg_pct,
        stringsAsFactors = FALSE
      )
    })

    motif_data <- do.call(rbind, parsed)
    motif_data$rank <- seq_len(nrow(motif_data))
  }

  # Make log_p_value negative (HOMER stores as negative log p-value)
  # Ensure it's the absolute value for plotting
  motif_data$neg_log_p_value <- abs(motif_data$log_p_value)

  # --- Apply filters ---
  # Only keep motifs with p-value below threshold (default 0.05)
  motif_data <- motif_data[motif_data$p_value < p_threshold, ]

  if (nrow(motif_data) == 0L) {
    stop("No motifs have a raw p-value below 'p_threshold' (", p_threshold, ").")
  }

  if (!is.null(top_n)) {
    top_n <- min(top_n, nrow(motif_data))
    motif_data <- motif_data[seq_len(top_n), ]
  }

  # Reset rank after filtering
  motif_data$rank <- seq_len(nrow(motif_data))

  # --- Locate logo files ---
  # Logo files are named known1.logo.png, known2.logo.png, etc.
  # The original rank (before filtering) determines the file name
  # We use the original row index from raw_data
  original_indices <- as.integer(rownames(motif_data))
  if (any(is.na(original_indices))) {
    # If row names were reset, use the original rank order
    original_indices <- seq_len(nrow(motif_data))
  }

  logo_files <- character(nrow(motif_data))
  for (i in seq_len(nrow(motif_data))) {
    idx <- original_indices[i]
    if (motif_type == "known") {
      png_file <- file.path(logo_dir, paste0("known", idx, ".logo.png"))
      svg_file <- file.path(logo_dir, paste0("known", idx, ".logo.svg"))
      missing_msg <- sprintf("Logo file not found for motif rank %d (known%d.logo.png)", i, idx)
    } else {
      png_file <- file.path(logo_dir, paste0("motif", idx, ".logo.png"))
      svg_file <- file.path(logo_dir, paste0("motif", idx, ".logo.svg"))
      missing_msg <- sprintf("Logo file not found for motif rank %d (motif%d.logo.png)", i, idx)
    }

    if (file.exists(png_file)) {
      logo_files[i] <- png_file
    } else if (file.exists(svg_file)) {
      logo_files[i] <- svg_file
    } else {
      warning(missing_msg)
      logo_files[i] <- NA_character_
    }
  }

  # Reset rownames
  rownames(motif_data) <- NULL

  # --- Create and return HomerData object ---
  homer_obj <- HomerData(
    motif_data = motif_data,
    logo_files = logo_files,
    homer_dir = homer_dir
  )

  message(sprintf(
    "Successfully parsed %d %s motifs from: %s",
    nrow(motif_data),
    motif_type,
    homer_dir
  ))

  return(homer_obj)
}


# ---- Internal helper functions ----

#' Extract transcription factor name from HOMER motif name
#'
#' HOMER motif names have the format:
#' "TF_Name(Family)/Cell-ChIP-Seq(Accession)/homer" or similar.
#' This function extracts just the TF name (before the first parenthesis).
#'
#' @param motif_names Character vector of HOMER motif names.
#' @return Character vector of TF names.
#' @keywords internal
.extract_tf_name <- function(motif_names) {
  # Extract text before the first "(" or "/"
  tf_names <- sub("\\(.*", "", motif_names)
  tf_names <- trimws(tf_names)
  return(tf_names)
}


#' Parse count column from HOMER results
#'
#' HOMER count columns may contain values like "123.0" or "123".
#'
#' @param x Character vector of count values.
#' @return Numeric vector.
#' @keywords internal
.parse_count_column <- function(x) {
  as.numeric(x)
}


#' Parse percentage column from HOMER results
#'
#' HOMER percentage columns contain values like "12.34%" or "12.34".
#'
#' @param x Character vector of percentage values.
#' @return Numeric vector of percentages (without the % sign).
#' @keywords internal
.parse_pct_column <- function(x) {
  as.numeric(gsub("%", "", x))
}


#' Visualize HOMER Known Motif Results as a ComplexHeatmap Bar Plot
#'
#' Creates a publication-quality visualization of HOMER known motif discovery
#' results using \pkg{ComplexHeatmap}. The plot contains five columns:
#' \enumerate{
#'   \item Rank of the motifs
#'   \item Transcription factor names
#'   \item Motif logos (PNG images)
#'   \item Horizontal bar plot of -log(P-value)
#'   \item Horizontal bar plot of percent of targets
#' }
#'
#' @param homer_data A \code{\link{HomerData}} object.
#' @param top_n Integer or NULL. Number of top motifs to display. If NULL,
#'   all motifs are shown. Default is \code{NULL}.
#' @param type Character. \code{"dot"} (default) combines significance and
#'   target percentage in one point annotation; \code{"bar"} draws separate
#'   significance and target-percentage bars.
#' @param pvalue_col Character. Color for the -log(P-value) bar plot.
#'   Default is \code{"#2166AC"} (blue).
#' @param target_col Character. Color for the target percentage bar plot.
#'   Default is \code{"#B2182B"} (red).
#' @param title Character. Title for the plot. Default is
#'   \code{"HOMER Known Motif Enrichment"}.
#' @param logo_width Numeric. Width of the motif logo column in cm.
#'   Default is 3.
#' @param bar_width Numeric. Width of each bar plot column in cm.
#'   Default is 3.
#' @param row_height Numeric. Height of each row in mm.
#'   Default is 6.
#' @param ... Additional arguments passed to \code{ComplexHeatmap::draw()}.
#'
#' @return A \code{ComplexHeatmap::Heatmap} object (invisibly). The plot is
#'   drawn as a side effect.
#'
#' @examples
#' \dontrun{
#' homer_data <- readHomerDir("/path/to/homer/output")
#' vizHomer(homer_data, top_n = 15, type = "bar")
#' vizHomer(homer_data, top_n = 15, type = "dot")
#' }
#'
#' @import ComplexHeatmap
#' @import grid
#' @importFrom png readPNG
#' @importFrom circlize colorRamp2
#' @export
vizHomer <- function(
  homer_data,
  top_n = NULL,
  type = c("dot", "bar"),
  pvalue_col = "#2166AC",
  target_col = "#B2182B",
  title = "HOMER Known Motif Enrichment",
  logo_width = 3,
  bar_width = 3,
  row_height = 6,
  ...
) {
  type <- match.arg(type)
  # Convert numeric parameters to grid units
  logo_width <- grid::unit(logo_width, "cm")
  bar_width <- grid::unit(bar_width, "cm")
  row_height <- grid::unit(row_height, "mm")

  # --- Validate input ---
  if (!methods::is(homer_data, "HomerData")) {
    stop(
      "homer_data must be a HomerData object. ",
      "Use readHomerDir() to create one."
    )
  }

  md <- homer_data@motif_data
  logos <- homer_data@logo_files

  # Subset to top_n
  if (!is.null(top_n) && top_n < nrow(md)) {
    md <- md[seq_len(top_n), ]
    logos <- logos[seq_len(top_n)]
  }

  n_motifs <- nrow(md)

  # --- Prepare data ---
  ranks <- md$rank
  tf_names <- md$motif_name
  neg_log_pval <- md$neg_log_p_value
  target_pct <- md$target_pct

  # --- Column 1: Rank annotation (text) ---
  anno_rank <- anno_text(
    x = as.character(ranks),
    which = "row",
    gp = gpar(fontsize = 9, fontface = "plain"),
    width = unit(1, "cm")
  )

  # --- Column 2: TF name annotation (text) ---
  # Calculate width based on max string length
  max_name_len <- max(nchar(tf_names))
  name_width <- unit(min(max_name_len * 2.2, 80), "mm")

  anno_tf <- anno_text(
    x = tf_names,
    which = "row",
    gp = gpar(fontsize = 12),
    width = name_width
  )

  # --- Column 3: Motif logos ---
  # Check which logo files exist
  logo_exists <- file.exists(logos) & !is.na(logos)

  if (any(logo_exists)) {
    # Use anno_image for logos that exist; NA for missing ones
    logo_paths <- ifelse(logo_exists, logos, NA_character_)
    # Convert SVG files to temporary PNGs to avoid grImport2 warnings
    logo_paths <- .convert_svg_to_png(logo_paths)
    anno_logo <- anno_image(
      logo_paths,
      which = "row",
      border = FALSE,
      width = logo_width,
      space = unit(1, "mm")
    )
  } else {
    warning("No motif logo files found. Logo column will be empty.")
    anno_logo <- anno_empty(which = "row", width = logo_width)
  }

  if (type == "bar") {
    # --- Column 4: -log(P-value) bar plot ---
    anno_pval <- anno_barplot(
      x = neg_log_pval,
      which = "row",
      bar_width = 0.8,
      width = bar_width,
      gp = gpar(fill = pvalue_col, col = NA),
      axis_param = list(
        side = "top",
        at = pretty(c(0, neg_log_pval)),
        labels = .decimal_labels(pretty(c(0, neg_log_pval))),
        gp = gpar(fontsize = 7)
      )
    )

    # --- Column 5: Percent of targets bar plot ---
    anno_target <- anno_barplot(
      x = target_pct,
      which = "row",
      bar_width = 0.8,
      width = bar_width,
      gp = gpar(fill = target_col, col = NA),
      axis_param = list(
        side = "top",
        at = pretty(c(0, target_pct)),
        labels = .decimal_labels(pretty(c(0, target_pct))),
        gp = gpar(fontsize = 7)
      )
    )

    # --- Assemble row annotations ---
    ha <- rowAnnotation(
      Rank = anno_rank,
      TF = anno_tf,
      Motif = anno_logo,
      `−log(P-value)` = anno_pval,
      `% Targets` = anno_target,
      annotation_name_rot = 0,
      annotation_name_gp = gpar(fontsize = 9, fontface = "plain"),
      gap = unit(2, "mm")
    )
  } else if (type == "dot") {
    # For dot plot, use -log10(p_value) as specified
    neg_log10_pval <- -log10(md$p_value)
    
    # Size logic for dot plot based on % Targets
    s_min <- 2
    s_max <- 6
    if (max(target_pct) > min(target_pct)) {
      size_mm <- s_min + (target_pct - min(target_pct)) / (max(target_pct) - min(target_pct)) * (s_max - s_min)
    } else {
      size_mm <- rep(s_max, length(target_pct))
    }

    # Create the dot annotation with no border and slight padding on X-axis
    anno_dot <- anno_points(
      x = neg_log10_pval,
      which = "row",
      pch = 16,
      size = unit(size_mm, "mm"),
      gp = gpar(col = pvalue_col),
      width = bar_width,
      border = TRUE,
      ylim = c(0, max(neg_log10_pval, na.rm = TRUE) * 1.1),
      axis_param = list(
        side = "top",
        at = pretty(c(0, neg_log10_pval)),
        labels = .decimal_labels(pretty(c(0, neg_log10_pval))),
        gp = gpar(fontsize = 7)
      )
    )

    # --- Assemble row annotations ---
    ha <- rowAnnotation(
      Rank = anno_rank,
      TF = anno_tf,
      Motif = anno_logo,
      `−log₁₀(P-value)` = anno_dot,
      annotation_name_rot = 0,
      annotation_name_gp = gpar(fontsize = 9, fontface = "plain"),
      gap = unit(2, "mm")
    )
  }

  # --- Create a minimal dummy heatmap matrix ---
  # ComplexHeatmap requires a matrix; we use a 1-column invisible matrix
  mat <- matrix(NA, nrow = n_motifs, ncol = 1)
  rownames(mat) <- tf_names

  # --- Draw the heatmap ---
  ht <- Heatmap(
    mat,
    name = "dummy",
    show_heatmap_legend = FALSE,
    width = unit(0, "mm"),
    right_annotation = ha,
    row_names_side = NULL,
    show_row_names = FALSE,
    show_column_names = FALSE,
    cluster_rows = FALSE,
    cluster_columns = FALSE,
    row_title = NULL,
    height = row_height * n_motifs
  )

  # Create a legend for the dot plot size if applicable
  lgd_list <- list()
  if (type == "dot") {
    # Choose representative values for legend (min, median, max)
    target_vals <- c(min(target_pct), stats::median(target_pct), max(target_pct))
    s_min <- 2
    s_max <- 6
    if (max(target_pct) > min(target_pct)) {
      lgd_sizes <- s_min + (target_vals - min(target_pct)) / (max(target_pct) - min(target_pct)) * (s_max - s_min)
    } else {
      lgd_sizes <- rep(s_max, length(target_vals))
    }
    lgd <- Legend(
      labels = paste0(round(target_vals), "%"),
      title = "% Targets",
      type = "points",
      pch = 16,
      legend_gp = gpar(col = pvalue_col),
      size = unit(lgd_sizes, "mm"),
      background = "transparent",
      # ComplexHeatmap's legend titles are bold unless told otherwise.
      title_gp = gpar(fontsize = 10, fontface = "plain")
    )
    lgd_list <- list(lgd)
  }

  # Draw the heatmap
  if (length(lgd_list) > 0) {
    draw(ht, annotation_legend_list = lgd_list, column_title = title, column_title_gp = gpar(fontsize = 14, fontface = "plain"), padding = unit(c(2, 2, 8, 2), "mm"), ...)
  } else {
    draw(ht, column_title = title, column_title_gp = gpar(fontsize = 14, fontface = "plain"), padding = unit(c(2, 2, 8, 2), "mm"), ...)
  }

  # --- Shade alternating rows ---
  # Determine annotation names based on type
  if (type == "bar") {
    anno_names <- c("Rank", "TF", "Motif", "−log(P-value)", "% Targets")
  } else {
    anno_names <- c("Rank", "TF", "Motif", "−log₁₀(P-value)")
  }
  
  # Fill colors: alternating semi-transparent grey and NA
  # Use 5% black for subtle shading
  fill_cols <- c("#0000000D", NA)[1 + seq_len(n_motifs) %% 2] 
  y_centers <- seq(1 - 0.5/n_motifs, 0 + 0.5/n_motifs, length.out = n_motifs)
  
  for (an in anno_names) {
    tryCatch({
      decorate_annotation(an, {
        grid.rect(y = y_centers, height = 1/n_motifs, 
                  gp = gpar(fill = fill_cols, col = NA))
      }, slice = 1)
    }, error = function(e) NULL)
  }

  invisible(ht)
}


#' Convert SVG logo files to temporary PNG files
#'
#' Avoids grImport2 \code{checkValidSVG} warnings by converting SVG files
#' to raster PNG using the \pkg{rsvg} package. If \pkg{rsvg} is not
#' installed, PNG files in the HOMER directory are used as fallback.
#'
#' @param logo_paths Character vector of logo file paths (may include
#'   PNG, SVG, or NA values).
#' @return Character vector of file paths with SVGs replaced by temp PNGs.
#' @keywords internal
.convert_svg_to_png <- function(logo_paths) {
  svg_idx <- which(
    grepl("\\.svg$", logo_paths, ignore.case = TRUE) &
      !is.na(logo_paths)
  )
  if (length(svg_idx) == 0) {
    return(logo_paths)
  }

  # Try to find matching .logo.png files first (HOMER often generates both)
  for (i in svg_idx) {
    png_alt <- sub("\\.svg$", ".png", logo_paths[i], ignore.case = TRUE)
    if (file.exists(png_alt)) {
      logo_paths[i] <- png_alt
    }
  }

  # Re-check which are still SVGs
  svg_idx <- which(
    grepl("\\.svg$", logo_paths, ignore.case = TRUE) &
      !is.na(logo_paths)
  )
  if (length(svg_idx) == 0) {
    return(logo_paths)
  }

  # Convert remaining SVGs to temp PNGs using rsvg
  if (requireNamespace("rsvg", quietly = TRUE)) {
    for (i in svg_idx) {
      tmp_png <- tempfile(fileext = ".png")
      tryCatch(
        {
          rsvg::rsvg_png(logo_paths[i], file = tmp_png, width = 400)
          logo_paths[i] <- tmp_png
        },
        error = function(e) {
          warning(sprintf("Failed to convert SVG to PNG: %s", logo_paths[i]))
        }
      )
    }
  } else {
    message(
      "Tip: install the 'rsvg' package to avoid SVG rendering warnings: ",
      "install.packages('rsvg')"
    )
  }

  return(logo_paths)
}
