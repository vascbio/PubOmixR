# No text in any figure is bold (0.3.3): bold is hard to place in a
# paper. Every figure function is drawn into a PDF, whose fonts must not
# include a bold one, and no function's code asks for bold type.

# The fonts a drawing used, as the PDF names them (Helvetica,
# Helvetica-Bold, ...).
.fonts_drawn <- function(draw) {
  file <- tempfile(fileext = ".pdf")
  on.exit(unlink(file))
  grDevices::pdf(file, width = 9, height = 7)
  tryCatch(suppressMessages(suppressWarnings(draw())), finally = grDevices::dev.off())
  raw <- readBin(file, "raw", file.size(file))
  text <- rawToChar(raw[raw != as.raw(0)])
  Encoding(text) <- "bytes"
  unique(regmatches(text, gregexpr("/BaseFont /[A-Za-z-]+", text, useBytes = TRUE))[[1L]])
}

.expect_plain <- function(draw, what) {
  fonts <- .fonts_drawn(draw)
  expect_true(length(fonts) > 0L, info = paste(what, "drew no text"))
  expect_false(any(grepl("Bold", fonts)),
               info = paste0(what, " drew ", paste(fonts, collapse = ", ")))
}

test_that("no function asks for bold type", {
  ns <- asNamespace("PubOmixR")
  asked <- character()
  for (name in ls(ns, all.names = TRUE)) {
    f <- get(name, envir = ns)
    if (!is.function(f)) next
    code <- paste(deparse(f), collapse = "\n")
    if (grepl("[\"']bold|bold(italic)?\\(|bold\\.italic|(font|face|fontface) *= *[24]L?\\b", code)) {
      asked <- c(asked, name)
    }
  }
  expect_identical(asked, character())
})

test_that("every figure function draws without bold text", {
  skip_if_not_installed("ggrepel")
  skip_if_not_installed("patchwork")
  skip_if_not_installed("ggridges")
  skip_if_not_installed("dplyr")
  skip_if_not_installed("ComplexHeatmap")
  drawn <- character()
  check <- function(name, draw, what = name) {
    .expect_plain(draw, what)
    drawn <<- c(drawn, name)
  }
  de <- .de_human()
  check("vizVolcano", function() print(vizVolcano(de, top_n_labels = 3, title = "Prostate tumour",
                                                   title_up = "Tumour", title_down = "Normal")))
  check("vizMA", function() print(vizMA(
    data.frame(average = de$baseMean, lfc = de$log2FoldChange, padj = de$padj, gene = de$symbol),
    group_up = "Tumour", group_down = "Normal", top_n_labels = 3
  )))
  ora <- .ora_human()
  for (type in c("dot", "bar")) {
    check("vizEnrichment", function() print(vizEnrichment(ora, type = type, title = "Prostate tumour")),
          paste("vizEnrichment ORA", type))
  }
  gsea <- .gsea_human()
  for (type in c("volcano", "bar", "ridge")) {
    check("vizEnrichment", function() print(vizEnrichment(gsea, type = type, title = "Prostate tumour")),
          paste("vizEnrichment GSEA", type))
  }
  # The GSEA volcano of genes, its pathways named with their NES and FDR.
  ranks <- data.frame(symbol = c("TMPRSS2", "KLK3", "AR", "FKBP5", "MYC", "E2F1", "MCM2", "PCNA"),
                      rank = c(8, 6, 4, 2, -2, -4, -6, -8),
                      log2FoldChange = c(3, 2, 1.5, 0.5, -0.5, -1.5, -2, -3),
                      padj = c(0.001, 0.01, 0.02, 0.2, 0.2, 0.02, 0.01, 0.001),
                      baseMean = seq(100, 800, by = 100))
  pathways <- list("Androgen response" = c("TMPRSS2", "KLK3", "AR"),
                   "E2F targets" = c("E2F1", "MCM2", "PCNA"))
  gsea_genes <- list(result = data.frame(pathway = names(pathways), source = "custom",
                                         NES = c(2, -2), padj = c(1e-5, 0.02)),
                     ranks = ranks, pathways = pathways)
  check("vizGSEAVolcano", function() print(vizGSEAVolcano(gsea_genes, pathways = names(pathways),
                                                           top_n_genes_per_pathway = 2)))
  check("vizQuadrantScatter", function() print(vizQuadrantScatter(cbind(de, Symbol = de$symbol),
                                                                   cbind(de, Symbol = de$symbol),
                                                                   name1 = "Tumour", name2 = "Organoid",
                                                                   top_n_labels = 3)))
  up <- data.frame(motif.name = c("FOXA1", "AR", "GRHL2"), p.adjust = c(0.001, 0.02, 0.1))
  down <- data.frame(motif.name = c("CTCF", "SP1", "NRF1"), p.adjust = c(0.0001, 0.03, 0.2))
  check("vizRankScatter", function() print(vizRankScatter(up, down, top_n_labels_up = 2,
                                                           top_n_labels_down = 2)))
  # HOMER's known motifs, drawn with ComplexHeatmap, whose legend titles
  # are bold unless told otherwise.
  homer <- testthat::test_path("..", "..", "inst", "extdata", "res_homer")
  expect_true(dir.exists(homer))
  parsed <- suppressMessages(readHomerDir(normalizePath(homer), top_n = 5))
  for (type in c("dot", "bar")) {
    check("vizHomer", function() vizHomer(parsed, type = type), paste("vizHomer", type))
  }
  # The theme and scales with every kind of text a plot has.
  check("theme_pubomixr", function() {
    d <- data.frame(x = 1:6, y = c(2, 4, 3, 6, 5, 7), g = rep(c("Tumour", "Normal"), 3))
    print(ggplot2::ggplot(d, ggplot2::aes(x, y, colour = g)) + ggplot2::geom_point() +
            ggplot2::facet_wrap(~g) + scale_colour_pubomixr() +
            ggplot2::labs(title = "Title", subtitle = "Subtitle", caption = "Caption", tag = "A",
                          colour = "Group") +
            theme_pubomixr())
  })
  # A new figure function needs drawing here.
  figures <- grep("^viz", getNamespaceExports("PubOmixR"), value = TRUE)
  expect_setequal(intersect(unique(drawn), figures), figures)
})
