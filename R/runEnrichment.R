#' Run Enrichment Analysis on Differential Expression Results
#'
#' Performs over-representation analysis (ORA) via \code{gprofiler2::gost()}
#' or \code{clusterProfiler}, or gene set enrichment analysis via
#' \code{fgsea::fgsea()} on differential expression results.
#'
#' @section Methods:
#' \describe{
#'   \item{\code{"gost"}}{ORA using \code{gprofiler2::gost()}. Accepts gene
#'     symbols directly. Supports all gene set databases natively.}
#'   \item{\code{"clusterProfiler"}}{ORA using
#'     \code{clusterProfiler::enrichGO()} for GO terms (with optional
#'     \code{simplify()} to remove redundant terms) or
#'     \code{clusterProfiler::enricher()} for KEGG, Reactome, WikiPathways,
#'     and TRANSFAC (using gene sets from the \code{geneset} or \code{msigdbr}
#'     packages).}
#'   \item{\code{"fgsea"}}{GSEA using \code{fgsea::fgsea()} with gene sets
#'     retrieved from the \code{geneset} package (or \code{msigdbr} for
#'     TRANSFAC). Genes are ranked by
#'     \code{sign(LFC) * -log10(p-value)}.}
#' }
#'
#' @section Gene set filtering (ORA only):
#' For ORA methods (\code{"gost"} and \code{"clusterProfiler"}), genes are
#' first filtered by \code{DEG_padj_threshold}, \code{DEG_lfc_threshold}, and optionally
#' \code{basemean_cutoff}. When \code{split_by_direction = TRUE}, up-regulated
#' (\code{LFC > 0}) and down-regulated (\code{LFC < 0}) genes are analysed
#' separately. The background is \code{universe}: by default the genes
#' tested, not every gene the database knows, which would make terms look
#' more significant than they are.
#'
#' @section GSEA ranking:
#' For \code{"fgsea"}, all genes (optionally filtered by
#' \code{basemean_cutoff}) are ranked by
#' \code{sign(LFC) * -log10(p-value)}. The \code{DEG_lfc_threshold},
#' \code{DEG_padj_threshold}, and \code{split_by_direction} arguments are ignored.
#'
#' @param res A \code{data.frame} (or tibble) of differential expression
#'   results. Must contain columns for log2 fold-change, adjusted p-value,
#'   and gene symbols.
#' @param method Character. \code{"gost"} (default, ORA via gprofiler2),
#'   \code{"clusterProfiler"} (ORA via clusterProfiler), or \code{"fgsea"}
#'   (GSEA via fgsea).
#' @param species Character. \code{"human"} or \code{"mouse"}. Default
#'   \code{"human"}.
#' @param geneset Character. Gene set database: \code{"GO"} (default),
#'   \code{"KEGG"}, \code{"Reactome"}, \code{"WikiPathways"}, or
#'   \code{"TRANSFAC"}.
#' @param subcategory Character or \code{NULL}. Sub-selection within a gene
#'   set database. For GO: \code{"BP"} (default), \code{"CC"}, \code{"MF"},
#'   or \code{"all"}. For KEGG: \code{"pathway"} (default), \code{"module"},
#'   \code{"enzyme"}, \code{"disease"}, \code{"drug"}, \code{"network"}, or
#'   \code{"all"}. Ignored for Reactome, WikiPathways, and TRANSFAC.
#' @param split_by_direction Logical. If \code{TRUE} (default), ORA is run
#'   separately on up- and down-regulated genes. Ignored for fgsea.
#' @param simplify Logical. If \code{TRUE}, removes redundant GO terms from
#'   enrichment results using semantic similarity. Applies when
#'   \code{geneset = "GO"} for either \code{method = "clusterProfiler"} or
#'   \code{method = "fgsea"}. Default \code{FALSE}.
#' @param simplify_cutoff Numeric. Semantic similarity cutoff for
#'   \code{simplify()}. Default \code{0.7}.
#' @param lfc_col Character. Column name for log2 fold-change values.
#'   Default \code{"log2FoldChange"}.
#' @param padj_col Character. Column name for adjusted p-values. Default
#'   \code{"padj"}.
#' @param pvalue_col Character. Column name for raw p-values (used for GSEA
#'   ranking). Default \code{"pvalue"}.
#' @param gene_col Character. Column name for gene symbols. Default
#'   \code{"symbol"}.
#' @param basemean_col Character. Column name for base mean expression.
#'   Default \code{"baseMean"}.
#' @param DEG_lfc_threshold Numeric. \code{|LFC|} cutoff for ORA gene filtering.
#'   Default \code{1}.
#' @param DEG_padj_threshold Numeric. Adjusted p-value cutoff for ORA. Default
#'   \code{0.05}.
#' @param basemean_cutoff Numeric or \code{NULL}. Minimum baseMean filter.
#'   Applied to both ORA and GSEA. Default \code{NULL}.
#' @param correction_method Character or \code{NULL}. Multiple testing
#'   correction method. Default \code{NULL} (uses each backend's default).
#' @param enrichment_p Character. Which p-value type to use for enrichment
#'   significance filtering: \code{"padj"} (default) for adjusted p-values, or
#'   \code{"p"} for original (unadjusted) p-values.
#' @param enrichment_p_cutoff Numeric. Significance threshold for enrichment
#'   results. Default \code{0.05}.
#' @param minGSSize Integer. Minimum gene set size. Default \code{10}.
#' @param maxGSSize Integer. Maximum gene set size. Default \code{500}.
#' @param gmt_file Character or \code{NULL}. Path to a custom GMT file.
#'   Overrides \code{geneset}. Default \code{NULL}.
#' @param universe Character vector or \code{NULL}. The background for ORA:
#'   the genes that could have been found, in the same identifiers as
#'   \code{gene_col}. Default \code{NULL} uses every gene in \code{res} that
#'   remains after the NA, \code{basemean_cutoff} and duplicate filters,
#'   that is, the genes tested. Passed to \code{enrichGO()} and
#'   \code{enricher()} as \code{universe} and to \code{gost()} as
#'   \code{custom_bg}. Ignored for \code{"fgsea"}, which ranks every gene.
#' @param ... Additional arguments passed to the enrichment backend.
#'
#' @return For ORA methods, a tibble of enrichment results, or a named list
#'   of tibbles when \code{split_by_direction = TRUE} or
#'   \code{subcategory = "all"}. For \code{"fgsea"}, a list containing
#'   \code{result} (a tibble of enrichment results), \code{ranks} (the ranked
#'   input table), \code{pathways} (the exact gene-set definitions used by
#'   fgsea), and \code{p_cutoff} (\code{enrichment_p_cutoff}, which
#'   \code{vizEnrichment()} colours by).
#' @examples
#' \dontrun{
#' res <- read.csv("differential_expression.csv")
#'
#' # gost ORA with GO BP
#' r1 <- runEnrichment(res, method = "gost", geneset = "GO")
#'
#' # clusterProfiler ORA with GO BP + simplify
#' r2 <- runEnrichment(res, method = "clusterProfiler", geneset = "GO",
#'                     simplify = TRUE)
#'
#' # clusterProfiler ORA with KEGG pathway
#' r3 <- runEnrichment(res, method = "clusterProfiler", geneset = "KEGG")
#'
#' # fgsea with GO BP
#' r4 <- runEnrichment(res, method = "fgsea", geneset = "GO")
#'
#' # fgsea with KEGG module
#' r5 <- runEnrichment(res, method = "fgsea", geneset = "KEGG",
#'                     subcategory = "module")
#'
#' # GO all subcategories
#' r6 <- runEnrichment(res, method = "gost", geneset = "GO",
#'                     subcategory = "all")
#' }
#'
#' @export
runEnrichment <- function(
  res,
  method             = "gost",
  species            = "human",
  geneset            = "GO",
  subcategory        = NULL,
  split_by_direction = TRUE,
  simplify           = FALSE,
  simplify_cutoff    = 0.7,
  lfc_col            = "log2FoldChange",
  padj_col           = "padj",
  pvalue_col         = "pvalue",
  gene_col           = "symbol",
  basemean_col       = "baseMean",
  DEG_lfc_threshold      = 1,
  DEG_padj_threshold        = 0.05,
  basemean_cutoff    = NULL,
  correction_method  = NULL,
  enrichment_p       = c("padj", "p"),
  enrichment_p_cutoff = 0.05,
  minGSSize          = 10,
  maxGSSize          = 500,
  gmt_file           = NULL,
  universe           = NULL,
  ...
) {

  # ── Validate inputs ──────────────────────────────────────────────────────────
  method <- match.arg(tolower(method),
                      choices = c("gost", "clusterprofiler", "fgsea"))
  species <- match.arg(tolower(species), choices = c("human", "mouse"))

  valid_genesets <- c("GO", "KEGG", "Reactome", "WikiPathways", "TRANSFAC")
  if (is.null(gmt_file)) {
    geneset <- match.arg(geneset, choices = valid_genesets)
  }
  if (is.character(enrichment_p)) {
    enrichment_p_val <- tolower(enrichment_p[1])
  } else {
    stop("'enrichment_p' must be either 'padj' or 'p'.")
  }
  if (enrichment_p_val %in% c("padj", "p.adj", "p_adj", "padjust", "p.adjust", "fdr", "adjusted")) {
    enrichment_p <- "padj"
  } else if (enrichment_p_val %in% c("p", "pval", "pvalue", "p-value", "raw")) {
    enrichment_p <- "p"
  } else {
    stop("'enrichment_p' must be either 'padj' or 'p'.")
  }

  dots <- list(...)
  if ("enrichment_padj_cutoff" %in% names(dots) && missing(enrichment_p_cutoff)) {
    enrichment_p_cutoff <- dots$enrichment_padj_cutoff
    enrichment_p <- "padj"
  }

  if (!is.numeric(enrichment_p_cutoff) || length(enrichment_p_cutoff) != 1 ||
      is.na(enrichment_p_cutoff) || enrichment_p_cutoff < 0 || enrichment_p_cutoff > 1) {
    stop("'enrichment_p_cutoff' must be a numeric value between 0 and 1.")
  }
  if (!is.data.frame(res)) {
    stop("'res' must be a data.frame or tibble of differential expression ",
         "results.")
  }

  # ── Resolve subcategory defaults and validate ──────────────────────────────
  # A custom GMT file completely replaces the built-in gene-set selection.
  # In particular, do not expand subcategory = "all" into repeated analyses.
  if (!is.null(gmt_file)) {
    subcategory <- NULL
  } else {
    subcategory <- .resolve_subcategory(geneset, subcategory, method)
  }

  # ── Handle "all" subcategory by recursion ──────────────────────────────────
  if (!is.null(subcategory) && subcategory == "all") {
    all_subcats <- switch(geneset,
      GO   = c("BP", "CC", "MF"),
      KEGG = c("pathway", "module", "enzyme", "disease", "drug", "network")
    )
    results <- lapply(all_subcats, function(sc) {
      message("\n\u2500\u2500 Running ", geneset, " (", sc, ") \u2500\u2500")
      tryCatch(
        runEnrichment(
          res = res, method = method, species = species, geneset = geneset,
          subcategory = sc, split_by_direction = split_by_direction,
          simplify = simplify, simplify_cutoff = simplify_cutoff,
          lfc_col = lfc_col, padj_col = padj_col, pvalue_col = pvalue_col,
          gene_col = gene_col, basemean_col = basemean_col,
          DEG_lfc_threshold = DEG_lfc_threshold, DEG_padj_threshold = DEG_padj_threshold,
          basemean_cutoff = basemean_cutoff,
          correction_method = correction_method,
          enrichment_p = enrichment_p,
          enrichment_p_cutoff = enrichment_p_cutoff, minGSSize = minGSSize,
          maxGSSize = maxGSSize, gmt_file = gmt_file, universe = universe, ...
        ),
        error = function(e) {
          warning("Failed for ", geneset, " (", sc, "): ",
                  conditionMessage(e))
          NULL
        }
      )
    })
    names(results) <- all_subcats
    return(results)
  }

  # ── Check required columns ────────────────────────────────────────────────
  required_cols <- c(lfc_col, padj_col, gene_col)
  if (method == "fgsea") {
    required_cols <- c(required_cols, pvalue_col)
  }
  if (!is.null(basemean_cutoff)) {
    required_cols <- c(required_cols, basemean_col)
  }
  missing_cols <- setdiff(required_cols, colnames(res))
  if (length(missing_cols) > 0) {
    stop(
      "Missing required column(s) in 'res': ",
      paste(missing_cols, collapse = ", "),
      "\nAvailable columns: ", paste(colnames(res), collapse = ", ")
    )
  }

  # ── Validate correction_method ─────────────────────────────────────────────
  if (!is.null(correction_method)) {
    if (method == "gost") {
      valid_corrections <- c("g_SCS", "gSCS", "analytical", "fdr",
                             "false_discovery_rate", "bonferroni")
      if (!correction_method %in% valid_corrections) {
        stop("'correction_method' for gost must be one of: ",
             paste(valid_corrections, collapse = ", "))
      }
      if (correction_method %in% c("gSCS", "analytical")) {
        correction_method <- "g_SCS"
      }
      if (correction_method == "false_discovery_rate") {
        correction_method <- "fdr"
      }
    } else {
      valid_padjust <- c("holm", "hochberg", "hommel", "bonferroni",
                         "BH", "BY", "fdr", "none")
      if (!correction_method %in% valid_padjust) {
        stop("'correction_method' must be a valid p.adjust method: ",
             paste(valid_padjust, collapse = ", "))
      }
    }
  }

  # ── Remove rows with NA in key columns ───────────────────────────────────
  key_cols <- c(lfc_col, padj_col, gene_col)
  if (method == "fgsea") key_cols <- c(key_cols, pvalue_col)

  complete_mask <- complete.cases(res[, key_cols, drop = FALSE])
  n_removed <- sum(!complete_mask)
  if (n_removed > 0) {
    message("Removed ", n_removed, " rows with NA values in key columns (",
            paste(key_cols, collapse = ", "), ").")
  }
  res <- res[complete_mask, , drop = FALSE]

  # ── Apply baseMean filter ────────────────────────────────────────────────
  if (!is.null(basemean_cutoff)) {
    n_before <- nrow(res)
    res <- res[res[[basemean_col]] >= basemean_cutoff, , drop = FALSE]
    n_filtered <- n_before - nrow(res)
    if (n_filtered > 0) {
      message("Filtered out ", n_filtered, " genes with ", basemean_col,
              " < ", basemean_cutoff, ".")
    }
  }

  # ── Remove duplicate gene symbols ─────────────────────────────────────────
  res <- res[order(res[[padj_col]]), , drop = FALSE]
  dup_mask <- duplicated(res[[gene_col]])
  if (any(dup_mask)) {
    message("Removed ", sum(dup_mask),
            " duplicate gene symbols (kept entry with smallest ",
            padj_col, ").")
    res <- res[!dup_mask, , drop = FALSE]
  }

  # ── Background for ORA: the genes tested, unless given ──────────────────────
  if (is.null(universe)) {
    universe <- unique(as.character(res[[gene_col]]))
  } else {
    if (!is.character(universe)) {
      stop("'universe' must be a character vector of gene identifiers.")
    }
    universe <- unique(universe[!is.na(universe) & nzchar(universe)])
  }

  # ── Dispatch ──────────────────────────────────────────────────────────────
  if (method == "gost") {
    .run_ora(
      res = res, species = species, geneset = geneset,
      subcategory = subcategory, split_by_direction = split_by_direction,
      lfc_col = lfc_col, padj_col = padj_col, gene_col = gene_col,
      DEG_lfc_threshold = DEG_lfc_threshold, DEG_padj_threshold = DEG_padj_threshold,
      correction_method = correction_method,
      enrichment_p = enrichment_p, enrichment_p_cutoff = enrichment_p_cutoff,
      gmt_file = gmt_file, universe = universe, ...
    )
  } else if (method == "clusterprofiler") {
    .run_clusterProfiler(
      res = res, species = species, geneset = geneset,
      subcategory = subcategory, split_by_direction = split_by_direction,
      simplify_go = simplify, simplify_cutoff = simplify_cutoff,
      lfc_col = lfc_col, padj_col = padj_col, gene_col = gene_col,
      DEG_lfc_threshold = DEG_lfc_threshold, DEG_padj_threshold = DEG_padj_threshold,
      correction_method = correction_method,
      enrichment_p = enrichment_p, enrichment_p_cutoff = enrichment_p_cutoff,
      minGSSize = minGSSize, maxGSSize = maxGSSize,
      gmt_file = gmt_file, universe = universe, ...
    )
  } else {
    .run_gsea(
      res = res, species = species, geneset = geneset,
      subcategory = subcategory, lfc_col = lfc_col,
      padj_col = padj_col, pvalue_col = pvalue_col, gene_col = gene_col,
      correction_method = correction_method,
      enrichment_p = enrichment_p, enrichment_p_cutoff = enrichment_p_cutoff,
      minGSSize = minGSSize, maxGSSize = maxGSSize,
      simplify_go = simplify, simplify_cutoff = simplify_cutoff,
      gmt_file = gmt_file, ...
    )
  }
}


# ============================================================================
# Helper: resolve subcategory defaults and validate
# ============================================================================

.resolve_subcategory <- function(geneset, subcategory, method) {
  if (is.null(subcategory)) {
    # Apply defaults based on geneset
    subcategory <- switch(geneset,
      GO   = "BP",
      KEGG = "pathway",
      NULL
    )
  } else {
    # Validate against allowed values
    if (geneset == "GO") {
      subcategory <- match.arg(toupper(subcategory),
                               choices = c("BP", "CC", "MF", "ALL"))
      if (subcategory == "ALL") subcategory <- "all"
    } else if (geneset == "KEGG") {
      subcategory <- match.arg(tolower(subcategory),
                               choices = c("pathway", "module", "enzyme",
                                           "disease", "drug", "network",
                                           "all"))
    } else {
      message("'subcategory' is ignored for geneset = '", geneset, "'.")
      subcategory <- NULL
    }
  }

  # gost only supports KEGG pathways
  if (method == "gost" && geneset == "KEGG" &&
      !is.null(subcategory) && subcategory != "pathway" &&
      subcategory != "all") {
    warning("gost (gprofiler2) only supports KEGG pathways. ",
            "Subcategory '", subcategory, "' is not available with gost. ",
            "Using 'pathway'. Consider using method = 'clusterProfiler' ",
            "or 'fgsea' for KEGG subcategories.")
    subcategory <- "pathway"
  }

  return(subcategory)
}


# ============================================================================
# Internal: ORA via gprofiler2 (gost)
# ============================================================================

.run_ora <- function(res, species, geneset, subcategory, split_by_direction,
                     lfc_col, padj_col, gene_col, DEG_lfc_threshold, DEG_padj_threshold,
                     correction_method, enrichment_p, enrichment_p_cutoff, gmt_file,
                     universe, ...) {

  if (!requireNamespace("gprofiler2", quietly = TRUE)) {
    stop("Package 'gprofiler2' is required for gost ORA. ",
         "Install it with: install.packages('gprofiler2')")
  }
  if (enrichment_p == "p") {
    warning("gost (gprofiler2) only supports adjusted p-values. ",
            "Using 'enrichment_p_cutoff' on the corrected p-value.")
  }

  # ── Filter significant genes ─────────────────────────────────────────────
  sig <- res[abs(res[[lfc_col]]) > DEG_lfc_threshold &
               res[[padj_col]] < DEG_padj_threshold, , drop = FALSE]
  if (nrow(sig) == 0) {
    warning("No genes pass the significance filters (",
            "|", lfc_col, "| > ", DEG_lfc_threshold,
            " and ", padj_col, " < ", DEG_padj_threshold, ").")
    return(NULL)
  }
  message("ORA: ", nrow(sig), " significant genes (|", lfc_col, "| > ",
          DEG_lfc_threshold, ", ", padj_col, " < ", DEG_padj_threshold, ").")

  # ── Map species ─────────────────────────────────────────────────────────
  organism <- switch(species, human = "hsapiens", mouse = "mmusculus")

  # ── Map geneset to gprofiler2 source ─────────────────────────────────────
  if (!is.null(gmt_file)) {
    if (!file.exists(gmt_file)) stop("GMT file not found: ", gmt_file)
    message("Uploading custom GMT file: ", gmt_file)
    custom_id <- gprofiler2::upload_GMT_file(gmt_file)
    gp_source <- "gp__custom"
    organism <- custom_id
  } else {
    source_map <- c(
      KEGG = "KEGG", Reactome = "REAC",
      WikiPathways = "WP", TRANSFAC = "TF"
    )
    if (geneset == "GO") {
      gp_source <- paste0("GO:", subcategory)
    } else {
      gp_source <- unname(source_map[geneset])
    }
  }

  # ── Build gost arguments ────────────────────────────────────────────────
  extra_args <- list(...)
  extra_args$enrichment_padj_cutoff <- NULL
  gost_args <- c(
    list(
      organism = organism, sources = gp_source,
      user_threshold = enrichment_p_cutoff,
      significant = if (enrichment_p_cutoff >= 1) FALSE else TRUE
    ),
    extra_args
  )
  if (!is.null(correction_method)) {
    gost_args$correction_method <- correction_method
  }
  # The background: custom_bg given through `...` wins.
  if (!"custom_bg" %in% names(gost_args)) {
    gost_args$custom_bg <- universe
    message("Background: ", length(universe), " genes.")
  }

  # ── Run gost (with or without split) ─────────────────────────────────────
  if (split_by_direction) {
    genes_up   <- sig[[gene_col]][sig[[lfc_col]] > 0]
    genes_down <- sig[[gene_col]][sig[[lfc_col]] < 0]

    result_up <- NULL
    result_down <- NULL

    if (length(genes_up) > 0) {
      message("Running gost on ", length(genes_up),
              " up-regulated genes...")
      args_up <- gost_args
      args_up$query <- genes_up
      result_up <- do.call(gprofiler2::gost, args_up)
    } else {
      message("No up-regulated genes pass the filter.")
    }

    if (length(genes_down) > 0) {
      message("Running gost on ", length(genes_down),
              " down-regulated genes...")
      args_down <- gost_args
      args_down$query <- genes_down
      result_down <- do.call(gprofiler2::gost, args_down)
    } else {
      message("No down-regulated genes pass the filter.")
    }

    # Sentence case and tibble conversion
    if (!is.null(result_up$result)) {
      result_up$result$term_name <- .to_sentence_case(
        result_up$result$term_name)
      result_up$result <- tibble::as_tibble(result_up$result)
    }
    if (!is.null(result_down$result)) {
      result_down$result$term_name <- .to_sentence_case(
        result_down$result$term_name)
      result_down$result <- tibble::as_tibble(result_down$result)
    }

    return(list(up = result_up, down = result_down))

  } else {
    genes_all <- sig[[gene_col]]
    message("Running gost on ", length(genes_all),
            " genes (both directions)...")
    gost_args$query <- genes_all
    result <- do.call(gprofiler2::gost, gost_args)

    if (!is.null(result$result)) {
      result$result$term_name <- .to_sentence_case(result$result$term_name)
      result$result <- tibble::as_tibble(result$result)
    }

    return(result)
  }
}


# ============================================================================
# Internal: ORA via clusterProfiler
# ============================================================================

.run_clusterProfiler <- function(
  res, species, geneset, subcategory, split_by_direction,
  simplify_go, simplify_cutoff,
  lfc_col, padj_col, gene_col, DEG_lfc_threshold, DEG_padj_threshold,
  correction_method, enrichment_p, enrichment_p_cutoff, minGSSize, maxGSSize,
  gmt_file, universe, ...
) {

  if (!requireNamespace("clusterProfiler", quietly = TRUE)) {
    stop("Package 'clusterProfiler' is required. ",
         "Install it with: BiocManager::install('clusterProfiler')")
  }

  # ── Filter significant genes ─────────────────────────────────────────────
  sig <- res[abs(res[[lfc_col]]) > DEG_lfc_threshold &
               res[[padj_col]] < DEG_padj_threshold, , drop = FALSE]
  if (nrow(sig) == 0) {
    warning("No genes pass the significance filters.")
    return(NULL)
  }
  message("ORA (clusterProfiler): ", nrow(sig), " significant genes.")

  padj_method <- if (!is.null(correction_method)) correction_method else "BH"

  # ── Define the single-run enrichment function ───────────────────────────
  extra_args <- list(...)
  extra_args$enrichment_padj_cutoff <- NULL
  # The background, passed on to enrichGO() or enricher().
  extra_args$universe <- universe
  message("Background: ", length(universe), " genes.")
  backend <- .cp_backend(geneset, gmt_file)
  run_single <- function(gene_symbols) {
    if (backend == "gmt") {
      result <- do.call(.cp_enrich_gmt, c(
        list(gene_symbols = gene_symbols, gmt_file = gmt_file,
             enrichment_p = enrichment_p, enrichment_p_cutoff = enrichment_p_cutoff,
             padj_method = padj_method, minGSSize = minGSSize, maxGSSize = maxGSSize),
        extra_args
      ))
    } else if (backend == "go") {
      result <- do.call(.cp_enrich_go, c(
        list(gene_symbols = gene_symbols, species = species, subcategory = subcategory,
             enrichment_p = enrichment_p, enrichment_p_cutoff = enrichment_p_cutoff,
             padj_method = padj_method, minGSSize = minGSSize, maxGSSize = maxGSSize,
             simplify_go = simplify_go, simplify_cutoff = simplify_cutoff),
        extra_args
      ))
    } else {
      result <- do.call(.cp_enrich_geneset, c(
        list(gene_symbols = gene_symbols, geneset = geneset, subcategory = subcategory,
             species = species, enrichment_p = enrichment_p,
             enrichment_p_cutoff = enrichment_p_cutoff, padj_method = padj_method,
             minGSSize = minGSSize, maxGSSize = maxGSSize),
        extra_args
      ))
    }
    result
  }

  # ── Run with or without split ────────────────────────────────────────────
  if (split_by_direction) {
    genes_up   <- sig[[gene_col]][sig[[lfc_col]] > 0]
    genes_down <- sig[[gene_col]][sig[[lfc_col]] < 0]

    result_up <- NULL
    result_down <- NULL

    if (length(genes_up) > 0) {
      message("Running clusterProfiler on ", length(genes_up),
              " up-regulated genes...")
      result_up <- run_single(genes_up)
    } else {
      message("No up-regulated genes pass the filter.")
    }

    if (length(genes_down) > 0) {
      message("Running clusterProfiler on ", length(genes_down),
              " down-regulated genes...")
      result_down <- run_single(genes_down)
    } else {
      message("No down-regulated genes pass the filter.")
    }

    return(list(up = result_up, down = result_down))

  } else {
    genes_all <- sig[[gene_col]]
    message("Running clusterProfiler on ", length(genes_all),
            " genes (both directions)...")
    return(run_single(genes_all))
  }
}


# -- clusterProfiler sub-helpers --

.cp_backend <- function(geneset, gmt_file) {
  if (!is.null(gmt_file)) {
    "gmt"
  } else if (identical(geneset, "GO")) {
    "go"
  } else {
    "geneset"
  }
}

.cp_enrich_go <- function(gene_symbols, species, subcategory,
                          enrichment_p, enrichment_p_cutoff, padj_method, minGSSize, maxGSSize,
                          simplify_go, simplify_cutoff, ...) {
  orgdb <- .get_orgdb(species)

  extra_args <- list(...)
  extra_args$enrichment_padj_cutoff <- NULL
  go_args <- c(
    list(
      gene          = gene_symbols,
      OrgDb         = orgdb,
      keyType       = "SYMBOL",
      ont           = subcategory,
      pvalueCutoff  = 1,
      qvalueCutoff  = 1,
      pAdjustMethod = padj_method,
      minGSSize     = minGSSize,
      maxGSSize     = maxGSSize
    ),
    extra_args
  )
  enrich_result <- do.call(clusterProfiler::enrichGO, go_args)

  if (is.null(enrich_result) || nrow(as.data.frame(enrich_result)) == 0) {
    message("No significant GO terms found.")
    return(NULL)
  }

  res_df <- as.data.frame(enrich_result)
  p_col <- if (enrichment_p == "p") "pvalue" else "p.adjust"
  res_df <- res_df[res_df[[p_col]] < enrichment_p_cutoff, , drop = FALSE]

  if (nrow(res_df) == 0) {
    message("No significant GO terms found (", p_col, " < ", enrichment_p_cutoff, ").")
    return(NULL)
  }

  enrich_result@result <- res_df

  if (simplify_go) {
    message("Simplifying redundant GO terms (cutoff = ",
            simplify_cutoff, ")...")
    enrich_result <- clusterProfiler::simplify(
      enrich_result, cutoff = simplify_cutoff,
      by = if (enrichment_p == "p") "pvalue" else "p.adjust"
    )
  }

  .format_cp_result(enrich_result, paste0("GO:", subcategory))
}


.cp_enrich_geneset <- function(gene_symbols, geneset, subcategory, species,
                               enrichment_p, enrichment_p_cutoff, padj_method, minGSSize,
                               maxGSSize, ...) {
  if (geneset == "TRANSFAC") {
    gs <- .get_msigdbr_term2gene(species)
  } else {
    gs <- .get_geneset_term2gene(geneset, subcategory, species)
  }

  extra_args <- list(...)
  extra_args$enrichment_padj_cutoff <- NULL
  enricher_args <- c(
    list(
      gene          = gene_symbols,
      TERM2GENE     = gs$term2gene,
      TERM2NAME     = gs$term2name,
      pvalueCutoff  = 1,
      qvalueCutoff  = 1,
      pAdjustMethod = padj_method,
      minGSSize     = minGSSize,
      maxGSSize     = maxGSSize
    ),
    extra_args
  )
  enrich_result <- do.call(clusterProfiler::enricher, enricher_args)

  if (is.null(enrich_result) || nrow(as.data.frame(enrich_result)) == 0) {
    message("No significant terms found.")
    return(NULL)
  }

  res_df <- as.data.frame(enrich_result)
  p_col <- if (enrichment_p == "p") "pvalue" else "p.adjust"
  res_df <- res_df[res_df[[p_col]] < enrichment_p_cutoff, , drop = FALSE]

  if (nrow(res_df) == 0) {
    message("No significant terms found (", p_col, " < ", enrichment_p_cutoff, ").")
    return(NULL)
  }

  enrich_result@result <- res_df

  source_label <- geneset
  if (!is.null(subcategory)) {
    source_label <- paste0(geneset, ":", subcategory)
  }
  .format_cp_result(enrich_result, source_label)
}


.cp_enrich_gmt <- function(gene_symbols, gmt_file, enrichment_p, enrichment_p_cutoff,
                           padj_method, minGSSize, maxGSSize, ...) {
  if (!file.exists(gmt_file)) stop("GMT file not found: ", gmt_file)
  message("Reading custom GMT file: ", gmt_file)

  if (!requireNamespace("fgsea", quietly = TRUE)) {
    stop("Package 'fgsea' is required to read GMT files. ",
         "Install it with: BiocManager::install('fgsea')")
  }

  pathways <- fgsea::gmtPathways(gmt_file)

  # Convert to TERM2GENE format
  term2gene <- do.call(rbind, lapply(names(pathways), function(pw) {
    data.frame(term = pw, gene = pathways[[pw]], stringsAsFactors = FALSE)
  }))

  extra_args <- list(...)
  extra_args$enrichment_padj_cutoff <- NULL
  enricher_args <- c(
    list(
      gene          = gene_symbols,
      TERM2GENE     = term2gene,
      pvalueCutoff  = 1,
      qvalueCutoff  = 1,
      pAdjustMethod = padj_method,
      minGSSize     = minGSSize,
      maxGSSize     = maxGSSize
    ),
    extra_args
  )
  enrich_result <- do.call(clusterProfiler::enricher, enricher_args)

  if (is.null(enrich_result) || nrow(as.data.frame(enrich_result)) == 0) {
    message("No significant terms found.")
    return(NULL)
  }

  res_df <- as.data.frame(enrich_result)
  p_col <- if (enrichment_p == "p") "pvalue" else "p.adjust"
  res_df <- res_df[res_df[[p_col]] < enrichment_p_cutoff, , drop = FALSE]

  if (nrow(res_df) == 0) {
    message("No significant terms found (", p_col, " < ", enrichment_p_cutoff, ").")
    return(NULL)
  }

  enrich_result@result <- res_df

  .format_cp_result(enrich_result, "custom")
}


.format_cp_result <- function(enrich_result, source_label) {
  result_df <- as.data.frame(enrich_result)
  # Rename for consistency
  names(result_df)[names(result_df) == "ID"] <- "term_id"
  names(result_df)[names(result_df) == "Description"] <- "term_name"
  result_df$source <- source_label
  result_df$term_name <- .to_sentence_case(result_df$term_name)

  n_sig <- nrow(result_df)
  message("clusterProfiler: ", n_sig, " significant terms.")
  tibble::as_tibble(result_df)
}


# ============================================================================
# Internal: GSEA via fgsea
# ============================================================================

.run_gsea <- function(res, species, geneset, subcategory,
                      lfc_col, padj_col, pvalue_col, gene_col,
                      correction_method, enrichment_p, enrichment_p_cutoff,
                      minGSSize, maxGSSize, simplify_go, simplify_cutoff,
                      gmt_file, ...) {

  if (!requireNamespace("fgsea", quietly = TRUE)) {
    stop("Package 'fgsea' is required for GSEA. ",
         "Install it with: BiocManager::install('fgsea')")
  }

  # ── Build ranked gene list ──────────────────────────────────────────────
  lfc_vals <- res[[lfc_col]]
  pvals    <- res[[pvalue_col]]

  if (!is.numeric(lfc_vals) || !is.numeric(pvals)) {
    stop("GSEA fold-change and p-value columns must be numeric.")
  }
  if (any(!is.finite(lfc_vals)) ||
      any(!is.finite(pvals)) ||
      any(pvals < 0 | pvals > 1)) {
    stop("GSEA fold changes must be finite and p-values must be finite values between 0 and 1.")
  }

  # Replace p-value of 0 with smallest non-zero to avoid Inf
  positive_p <- pvals[pvals > 0]
  min_nonzero_p <- if (length(positive_p) > 0) {
    min(positive_p)
  } else {
    .Machine$double.xmin
  }
  pvals[pvals == 0] <- min_nonzero_p

  ranks <- sign(lfc_vals) * (-log10(pvals))
  names(ranks) <- res[[gene_col]]
  ranks <- sort(ranks, decreasing = TRUE)

  message("GSEA: ranked ", length(ranks), " genes.")

  # ── Get pathways ────────────────────────────────────────────────────────
  if (!is.null(gmt_file)) {
    if (!file.exists(gmt_file)) stop("GMT file not found: ", gmt_file)
    message("Reading gene sets from GMT file: ", gmt_file)
    pathways <- fgsea::gmtPathways(gmt_file)
    id_mapping <- NULL
  } else if (geneset == "TRANSFAC") {
    pathways <- .get_msigdbr_pathways(species)
    id_mapping <- NULL
  } else {
    pw_data <- .get_geneset_fgsea_pathways(geneset, subcategory, species)
    pathways   <- pw_data$pathways
    id_mapping <- pw_data$id_mapping
  }

  message("Loaded ", length(pathways), " gene sets.")

  if (length(pathways) == 0) {
    warning("No gene sets found.")
    return(NULL)
  }

  # ── Run fgsea ──────────────────────────────────────────────────────────
  message("Running fgsea...")
  extra_args <- list(...)
  extra_args$enrichment_padj_cutoff <- NULL
  fgsea_args <- c(
    list(
      pathways = pathways,
      stats    = ranks,
      minSize  = minGSSize,
      maxSize  = maxGSSize
    ),
    extra_args
  )
  fgsea_result <- do.call(fgsea::fgsea, fgsea_args)
  fgsea_result <- tibble::as_tibble(fgsea_result)

  # ── Apply correction method if specified ────────────────────────────────
  if (!is.null(correction_method)) {
    fgsea_result$padj <- stats::p.adjust(fgsea_result$pval,
                                         method = correction_method)
  }

  # ── Filter by significance ─────────────────────────────────────────────
  n_total <- nrow(fgsea_result)
  p_col <- if (enrichment_p == "p") "pval" else "padj"
  fgsea_result <- fgsea_result[fgsea_result[[p_col]] < enrichment_p_cutoff, ,
                               drop = FALSE]
  message("fgsea: ", nrow(fgsea_result), " / ", n_total,
          " gene sets significant (", p_col, " < ", enrichment_p_cutoff, ").")
  # ── Simplify GO Terms (if requested) ──────────────────────────────────
  if (geneset == "GO" && simplify_go && is.null(gmt_file)) {
    if (!requireNamespace("clusterProfiler", quietly = TRUE)) {
      warning("Package 'clusterProfiler' is required for simplify. Skipping simplify.")
    } else if (nrow(fgsea_result) > 0) {
      message("Simplifying redundant GO terms (cutoff = ", simplify_cutoff, ")...")
      
      # Prepare dummy gseaResult object for clusterProfiler::simplify
      fgsea_cp <- as.data.frame(fgsea_result)
      term2id <- stats::setNames(id_mapping$id, id_mapping$pathway_name)
      fgsea_cp$ID <- unname(term2id[fgsea_cp$pathway])
      fgsea_cp$Description <- fgsea_cp$pathway
      fgsea_cp$p.adjust <- fgsea_cp$padj
      fgsea_cp$pvalue <- fgsea_cp$pval
      fgsea_cp$qvalue <- fgsea_cp$padj
      fgsea_cp$enrichmentScore <- fgsea_cp$ES
      fgsea_cp$core_enrichment <- sapply(fgsea_cp$leadingEdge, paste, collapse="/")
      fgsea_cp$setSize <- fgsea_cp$size
      
      org_id <- switch(species, human = "human", mouse = "mouse")
      
      gsea_res_obj <- methods::new("gseaResult", 
                          result = fgsea_cp, 
                          organism = org_id, 
                          setType = subcategory,
                          geneSets = pathways,
                          geneList = ranks,
                          keytype = "SYMBOL",
                          readable = FALSE)
                          
      sim_col <- if (enrichment_p == "p") "pvalue" else "p.adjust"
      sim_res <- clusterProfiler::simplify(gsea_res_obj, cutoff = simplify_cutoff, by = sim_col, select_fun = min)
      
      kept_ids <- sim_res@result$ID
      fgsea_result <- fgsea_result[fgsea_cp$ID %in% kept_ids, , drop = FALSE]
      message("After simplify: ", nrow(fgsea_result), " significant gene sets remain.")
    }
  }

  # ── Sort by NES ────────────────────────────────────────────────────────
  fgsea_result <- fgsea_result[order(fgsea_result$NES, decreasing = TRUE), ]

  # ── Add metadata columns ───────────────────────────────────────────────
  source_label <- if (!is.null(gmt_file)) "custom" else geneset
  if (is.null(gmt_file) && !is.null(subcategory)) {
    source_label <- paste0(geneset, ":", subcategory)
  }
  fgsea_result$source <- source_label
  fgsea_result$term_name <- .to_sentence_case(fgsea_result$pathway)

  # Add term_id if we have the mapping
  if (!is.null(id_mapping)) {
    name_to_id <- stats::setNames(id_mapping$id, id_mapping$pathway_name)
    fgsea_result$term_id <- unname(name_to_id[fgsea_result$pathway])
  } else {
    fgsea_result$term_id <- NA_character_
  }

  # Reorder columns
  col_order <- c("pathway", "term_id", "source", "term_name")
  other_cols <- setdiff(names(fgsea_result), col_order)
  fgsea_result <- fgsea_result[, c(col_order, other_cols), drop = FALSE]

  # Create a ranked table tibble for the user containing all original columns
  idx <- match(names(ranks), res[[gene_col]])
  ranked_tbl <- res[idx, , drop = FALSE]
  ranked_tbl$rank <- unname(ranks)
  ranked_tbl <- tibble::as_tibble(ranked_tbl)

  list(
    result = tibble::as_tibble(fgsea_result),
    ranks  = ranked_tbl,
    pathways = pathways,
    p_cutoff = enrichment_p_cutoff
  )
}


# ============================================================================
# Gene set retrieval: geneset package
# ============================================================================

.get_geneset_data <- function(geneset, subcategory, species) {
  if (!requireNamespace("geneset", quietly = TRUE)) {
    stop(
      "Package 'geneset' is required. Install it with:\n",
      "install.packages('geneset', ",
      "repos = c('https://ganglilab.r-universe.dev', ",
      "'https://cloud.r-project.org'))"
    )
  }

  switch(geneset,
    GO = {
      org <- switch(species, human = "human", mouse = "mouse")
      ont <- tolower(subcategory)
      message("Fetching GO (", toupper(ont), ") gene sets for ", org, "...")
      geneset::getGO(org = org, ont = ont)
    },
    KEGG = {
      org <- switch(species, human = "hsa", mouse = "mmu")
      message("Fetching KEGG (", subcategory, ") gene sets for ", org, "...")
      geneset::getKEGG(org = org, category = subcategory)
    },
    Reactome = {
      org <- switch(species, human = "human", mouse = "mouse")
      message("Fetching Reactome gene sets for ", org, "...")
      geneset::getReactome(org = org)
    },
    WikiPathways = {
      org <- switch(species, human = "human", mouse = "mouse")
      message("Fetching WikiPathways gene sets for ", org, "...")
      geneset::getWiki(org = org)
    },
    stop("geneset package does not support '", geneset, "'. ",
         "Use msigdbr or gmt_file instead.")
  )
}


.get_geneset_fgsea_pathways <- function(geneset, subcategory, species) {
  gs_data <- .get_geneset_data(geneset, subcategory, species)
  term2gene <- gs_data$geneset      # data.frame: id, gene
  term2name <- gs_data$geneset_name # data.frame: id, name

  # KEGG/Reactome/WikiPathways return Entrez IDs; GO returns symbols
  needs_conversion <- geneset %in% c("KEGG", "Reactome", "WikiPathways")

  if (needs_conversion) {
    message("Converting Entrez IDs to gene symbols...")
    mapping <- .convert_entrez_to_symbol(unique(term2gene$gene), species)
    term2gene$gene <- unname(mapping[term2gene$gene])
    term2gene <- term2gene[!is.na(term2gene$gene), , drop = FALSE]
  }

  # Map term IDs to descriptive names
  id_to_name <- stats::setNames(term2name$name, term2name$id)
  term2gene$pathway_name <- id_to_name[term2gene$id]
  term2gene <- term2gene[!is.na(term2gene$pathway_name), , drop = FALSE]

  # Build named list of gene vectors (fgsea format)
  pathways <- split(term2gene$gene, term2gene$pathway_name)

  # Build ID mapping for later
  id_mapping <- unique(term2gene[, c("id", "pathway_name"), drop = FALSE])

  list(pathways = pathways, id_mapping = id_mapping)
}


.get_geneset_term2gene <- function(geneset, subcategory, species) {
  gs_data <- .get_geneset_data(geneset, subcategory, species)
  term2gene <- gs_data$geneset      # id, gene
  term2name <- gs_data$geneset_name # id, name

  # KEGG/Reactome/WikiPathways return Entrez IDs → convert to symbols
  needs_conversion <- geneset %in% c("KEGG", "Reactome", "WikiPathways")

  if (needs_conversion) {
    message("Converting Entrez IDs to gene symbols...")
    mapping <- .convert_entrez_to_symbol(unique(term2gene$gene), species)
    term2gene$gene <- unname(mapping[term2gene$gene])
    term2gene <- term2gene[!is.na(term2gene$gene), , drop = FALSE]
  }

  list(term2gene = term2gene, term2name = term2name)
}


# ============================================================================
# Gene set retrieval: msigdbr (TRANSFAC only)
# ============================================================================

.get_msigdbr_pathways <- function(species) {
  if (!requireNamespace("msigdbr", quietly = TRUE)) {
    stop("Package 'msigdbr' is required for TRANSFAC gene sets. ",
         "Install it with: install.packages('msigdbr')")
  }

  msigdbr_species <- switch(species,
    human = "Homo sapiens",
    mouse = "Mus musculus"
  )

  message("Fetching TRANSFAC gene sets from msigdbr...")
  gene_sets <- msigdbr::msigdbr(
    species       = msigdbr_species,
    collection    = "C3",
    subcollection = "TFT:GTRD"
  )

  if (nrow(gene_sets) == 0) return(list())

  split(gene_sets$gene_symbol, gene_sets$gs_name)
}


.get_msigdbr_term2gene <- function(species) {
  if (!requireNamespace("msigdbr", quietly = TRUE)) {
    stop("Package 'msigdbr' is required for TRANSFAC gene sets. ",
         "Install it with: install.packages('msigdbr')")
  }

  msigdbr_species <- switch(species,
    human = "Homo sapiens",
    mouse = "Mus musculus"
  )

  message("Fetching TRANSFAC gene sets from msigdbr...")
  gene_sets <- msigdbr::msigdbr(
    species       = msigdbr_species,
    collection    = "C3",
    subcollection = "TFT:GTRD"
  )

  term2gene <- data.frame(
    id   = gene_sets$gs_name,
    gene = gene_sets$gene_symbol,
    stringsAsFactors = FALSE
  )
  term2name <- unique(data.frame(
    id   = gene_sets$gs_name,
    name = gene_sets$gs_name,
    stringsAsFactors = FALSE
  ))

  list(term2gene = term2gene, term2name = term2name)
}


# ============================================================================
# Utilities
# ============================================================================

.convert_entrez_to_symbol <- function(entrez_ids, species) {
  orgdb_pkg <- switch(species,
    human = "org.Hs.eg.db",
    mouse = "org.Mm.eg.db"
  )

  if (!requireNamespace("AnnotationDbi", quietly = TRUE)) {
    stop("Package 'AnnotationDbi' is required for gene ID conversion. ",
         "Install it with: BiocManager::install('AnnotationDbi')")
  }
  if (!requireNamespace(orgdb_pkg, quietly = TRUE)) {
    stop("Package '", orgdb_pkg, "' is required for gene ID conversion. ",
         "Install it with: BiocManager::install('", orgdb_pkg, "')")
  }

  orgdb <- get(orgdb_pkg, envir = asNamespace(orgdb_pkg))

  mapping <- AnnotationDbi::mapIds(
    orgdb,
    keys     = as.character(entrez_ids),
    keytype  = "ENTREZID",
    column   = "SYMBOL",
    multiVals = "first"
  )

  n_mapped <- sum(!is.na(mapping))
  n_total  <- length(entrez_ids)
  if (n_mapped < n_total) {
    message("Mapped ", n_mapped, " / ", n_total, " Entrez IDs to symbols (",
            n_total - n_mapped, " unmapped).")
  }

  return(mapping)
}


.get_orgdb <- function(species) {
  orgdb_pkg <- switch(species,
    human = "org.Hs.eg.db",
    mouse = "org.Mm.eg.db"
  )

  if (!requireNamespace(orgdb_pkg, quietly = TRUE)) {
    stop("Package '", orgdb_pkg, "' is required. ",
         "Install it with: BiocManager::install('", orgdb_pkg, "')")
  }

  get(orgdb_pkg, envir = asNamespace(orgdb_pkg))
}


# Capitalises the first letter of each name, as a sentence. Names written
# all in capitals (MSigDB style) are lowered first; otherwise acronyms,
# Roman numerals and gene names keep their capitals ("Type I interferon"),
# and a name starting with a mixed-case word ("mRNA splicing") is left as is.
.to_sentence_case <- function(x) {
  x <- as.character(x)
  shouted <- !is.na(x) & x == toupper(x)
  x[shouted] <- tolower(x[shouted])
  first_word <- sub("[^[:alnum:]].*$", "", x)
  raise <- !is.na(x) & first_word == tolower(first_word)
  x[raise] <- paste0(toupper(substr(x[raise], 1, 1)), substr(x[raise], 2, nchar(x[raise])))
  x
}
