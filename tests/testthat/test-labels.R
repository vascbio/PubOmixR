# Labels that never repeat (0.3.1): log colour bars, the volcano's group
# titles when no gene passes the threshold on a side, and the size legend.

# Made-up human results, as test-figure-options.R's.
.de_human <- function() {
  data.frame(
    symbol = c("TMPRSS2", "KLK3", "AR", "FKBP5", "NKX3-1", "KLK2", "PMEPA1",
               "MYC", "TP53", "CDKN1A", "EGR1", "FOS", "GAPDH", "ACTB"),
    log2FoldChange = c(4.2, 3.6, 2.8, 2.1, 1.6, 0.6, 0.4,
                       -0.5, -0.8, -1.7, -2.6, -3.4, 0.1, -0.1),
    padj = c(1e-30, 1e-24, 1e-18, 1e-12, 1e-8, 1e-3, 0.02,
             0.03, 1e-4, 1e-9, 1e-15, 1e-20, 0.6, 0.8),
    baseMean = c(820, 4300, 1500, 640, 980, 2100, 450,
                 3100, 1200, 760, 540, 690, 25000, 31000),
    stringsAsFactors = FALSE
  )
}

.said <- function(labels) {
  vapply(labels, function(e) gsub("[[:space:]]+", "", paste(deparse(e), collapse = "")), "")
}

test_that("a log colour bar's ticks never share a label, over many ranges", {
  set.seed(31)
  for (i in seq_len(3000L)) {
    lo <- 10^stats::runif(1L, -300, 0)
    hi <- min(1, lo * 10^stats::runif(1L, 0, 14))
    b <- PubOmixR:::.log_breaks(c(lo, hi))
    labels <- .said(PubOmixR:::.sci_label_expr(b))
    expect_true(length(b) >= 1L && all(b >= lo * (1 - 1e-9)) && all(b <= hi * (1 + 1e-9)))
    expect_false(anyDuplicated(labels) > 0)
    expect_true(hi == lo || length(b) >= 2L)
  }
  # The case that read 10^-4, 10^-3, 10^-3: its powers of ten, once each.
  expect_identical(unname(.said(PubOmixR:::.sci_label_expr(PubOmixR:::.log_breaks(c(5e-5, 8e-3))))),
                   c("10^{-4}", "10^{-3}"))
  # Within one power of ten, the steps written out.
  expect_identical(unname(.said(PubOmixR:::.sci_label_expr(PubOmixR:::.log_breaks(c(2e-3, 8e-3))))),
                   c("2%*%10^{-3}", "3%*%10^{-3}", "5%*%10^{-3}", "7%*%10^{-3}"))
})

test_that("a dot plot with FDRs less than two powers of ten apart labels its bar once per tick", {
  skip_if_not_installed("patchwork")
  narrow <- function(n) {
    data.frame(term_name = paste("Term", seq_len(n)), p.adjust = 10^-seq(4, 2.1, length.out = n),
               pvalue = 10^-seq(5, 3, length.out = n), GeneRatio = paste0(n:1 + 4, "/120"),
               Count = n:1 + 4, stringsAsFactors = FALSE)
  }
  p <- vizEnrichment(list(up = narrow(6), down = narrow(5)), type = "dot")
  for (i in 1:2) {
    fill <- ggplot2::ggplot_build(p[[i]])$plot$scales$get_scales("fill")
    labels <- .said(fill$get_labels())
    expect_true(length(labels) >= 2L)
    expect_false(anyDuplicated(labels) > 0)
  }
})

.titles <- function(p) {
  layers <- Filter(function(l) inherits(l$geom, "GeomText") && is.data.frame(l$data) &&
                     length(l$data$y) && all(l$data$y == Inf), p$layers)
  if (!length(layers)) return(data.frame(label = character(), x = numeric()))
  data.frame(label = unlist(lapply(layers, function(l) l$aes_params$label)),
             x = unlist(lapply(layers, function(l) l$data$x)))
}

test_that("vizVolcano names each group over its half when no gene passes the threshold there", {
  res <- .de_human()
  small <- res
  small$log2FoldChange <- small$log2FoldChange / 5
  expect_true(max(abs(small$log2FoldChange)) < 1)
  p <- suppressWarnings(vizVolcano(small, title_up = "R1881", title_down = "Vehicle", top_n_labels = 0))
  t <- .titles(p)
  expect_identical(t$label[order(t$x)], c("Vehicle", "R1881"))
  expect_true(all(t$x[t$label == "Vehicle"] < 0) && all(t$x[t$label == "R1881"] > 0))
  # With the threshold's regions on the axis, each name once, over its region.
  p <- suppressWarnings(vizVolcano(res, title_up = "R1881", title_down = "Vehicle", top_n_labels = 0))
  t <- .titles(p)
  expect_identical(t$label[order(t$x)], c("Vehicle", "R1881"))
  expect_true(all(abs(t$x) > 1))
  # An axis that stops short of a side's region names that side over its half.
  p <- suppressWarnings(vizVolcano(res, title_up = "R1881", title_down = "Vehicle", top_n_labels = 0,
                                   xlim = c(-0.8, 5)))
  t <- .titles(p)
  expect_identical(t$label[order(t$x)], c("Vehicle", "R1881"))
})

test_that("the size legend takes its title and keys in real counts", {
  res <- .de_human()
  p <- suppressWarnings(vizVolcano(res, top_n_labels = 0, size_title = "Mean normalized count"))
  size <- ggplot2::ggplot_build(p)$plot$scales$get_scales("size")
  expect_identical(size$name, "Mean normalized count")
  labels <- size$get_labels()
  expect_true(all(c("1,000", "10,000") %in% labels))
  expect_false(anyDuplicated(labels) > 0)
  # Sizes stay on log10(mean + 1).
  expect_equal(size$get_breaks()[labels == "1,000"], log10(1001))
  # Its default title says what the keys are.
  p <- suppressWarnings(vizVolcano(res, top_n_labels = 0))
  expect_identical(ggplot2::ggplot_build(p)$plot$scales$get_scales("size")$name, "Mean expression")
  # Without means, no size legend.
  res$baseMean <- NULL
  p <- suppressWarnings(vizVolcano(res, top_n_labels = 0))
  expect_null(ggplot2::ggplot_build(p)$plot$scales$get_scales("size"))
  expect_true("size_title" %in% names(formals(vizGSEAVolcano)))
})

test_that("size keys never repeat, over many ranges of means", {
  set.seed(33)
  for (i in seq_len(3000L)) {
    low <- stats::runif(1L, 0, 6)
    limits <- c(low, low + stats::runif(1L, 0, 4))
    b <- PubOmixR:::.count_breaks(limits)
    labels <- PubOmixR:::.count_labels(b)
    expect_true(length(b) >= 1L && all(b >= limits[1L] - 1e-9) && all(b <= limits[2L] + 1e-9))
    expect_false(anyDuplicated(labels) > 0)
  }
  expect_identical(PubOmixR:::.count_labels(PubOmixR:::.count_breaks(log10(c(2, 2001)))),
                   c("1", "10", "100", "1,000"))
})

.volcano_label_fixture <- function() {
  data.frame(
    symbol = c("SMALL_UP", "SMALL_DOWN", "EDGE_UP", "EDGE_DOWN",
               "LARGE_UP", "LARGE_DOWN", "MANUAL", "LARGE_UP", "P_EDGE"),
    log2FoldChange = c(0.4, -0.5, 1, -1, 2.1, -2.2, 0.2, 0.3, 2.8),
    padj = c(0.0001, 0.0002, 0.001, 0.002, 0.01, 0.02, 0.2, 0.005, 0.05)
  )
}

.volcano_gene_layers <- function(p) {
  layers <- Filter(function(layer) inherits(layer$geom, "GeomTextRepel"), p$layers)
  expect_length(layers, 1)
  layers[[1L]]$data
}

test_that("volcano automatic labels pass both cutoffs and named labels bypass them", {
  skip_if_not_installed("ggrepel")
  de <- .volcano_label_fixture()
  draw <- function(...) {
    suppressMessages(vizVolcano(de, label_genes = "MANUAL", ...))
  }
  labelled <- .volcano_gene_layers(draw(top_n_labels = 10))
  expect_setequal(labelled$symbol, c("LARGE_UP", "LARGE_DOWN", "MANUAL"))
  expect_equal(labelled$.lfc[labelled$symbol == "LARGE_UP"], 2.1)
  expect_setequal(.volcano_gene_layers(draw(top_n_labels = 1))$symbol,
                  labelled$symbol)
  expect_setequal(.volcano_gene_layers(draw(top_n_labels = 1,
                                            label_beyond_threshold = FALSE))$symbol,
                  c("SMALL_UP", "SMALL_DOWN", "MANUAL"))
  expect_identical(.volcano_gene_layers(draw(top_n_labels = 0))$symbol, "MANUAL")
})

test_that("GSEA volcano filters automatic labels within each pathway", {
  skip_if_not_installed("dplyr")
  skip_if_not_installed("ggrepel")
  ranks <- .volcano_label_fixture()
  ranks <- ranks[!duplicated(ranks$symbol), ]
  ranks$rank <- ranks$log2FoldChange
  gsea <- list(
    result = data.frame(pathway = c("Up pathway", "Down pathway"), source = "custom",
                        NES = c(2, -2), padj = c(0.01, 0.02)),
    ranks = ranks,
    pathways = list(
      "Up pathway" = c("SMALL_UP", "EDGE_UP", "LARGE_UP", "P_EDGE"),
      "Down pathway" = c("SMALL_DOWN", "EDGE_DOWN", "LARGE_DOWN")
    )
  )
  draw <- function(...) {
    vizGSEAVolcano(gsea, pathways = names(gsea$pathways),
                   label_genes = "MANUAL", ...)
  }
  expect_setequal(.volcano_gene_layers(draw(top_n_genes_per_pathway = 5))$gene,
                  c("LARGE_UP", "LARGE_DOWN", "MANUAL"))
  expect_setequal(.volcano_gene_layers(draw(top_n_genes_per_pathway = 1,
                                            label_beyond_threshold = FALSE))$gene,
                  c("SMALL_UP", "SMALL_DOWN", "MANUAL"))
})
