# The up and down gene counts on the volcano plots are plain, not bold
# (0.3.2), in their own colours and sizes.

# Made-up human results.
.de_counts <- function() {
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

# The text layers whose every label is a whole number.
.count_layers <- function(p) {
  Filter(function(l) {
    if (!inherits(l$geom, "GeomText")) return(FALSE)
    label <- if (length(l$aes_params$label)) l$aes_params$label else l$data$label
    length(label) > 0L && all(grepl("^[0-9]+$", label))
  }, p$layers)
}

test_that("vizVolcano writes its zone counts in plain type, in their colours and size", {
  res <- .de_counts()
  p <- suppressWarnings(vizVolcano(res, top_n_labels = 0, col_up_high = "#E41A1C",
                                   col_down_high = "#1F78B4"))
  counts <- .count_layers(p)
  expect_length(counts, 1L)
  params <- counts[[1L]]$aes_params
  expect_identical(params$fontface, "plain")
  # Five up and three down past the thresholds, each in its side's
  # colour, darkened as before.
  labels <- params$label
  x <- counts[[1L]]$data$x
  expect_identical(labels[which.max(x)], "5")
  expect_identical(labels[which.min(x)], "3")
  expect_false(identical(params$colour[which.max(x)], params$colour[which.min(x)]))
  expect_equal(params$size, 4.5)
  # The size still follows base_size.
  p <- suppressWarnings(vizVolcano(res, top_n_labels = 0, base_size = 26))
  params <- .count_layers(p)[[1L]]$aes_params
  expect_identical(params$fontface, "plain")
  expect_equal(params$size, 9)
})

test_that("vizGSEAVolcano writes its up and down counts in plain type", {
  skip_if_not_installed("dplyr")
  ranks <- data.frame(
    symbol = LETTERS[1:8],
    rank = c(8, 6, 4, 2, -2, -4, -6, -8),
    log2FoldChange = c(3, 2, 1, 0.5, -0.5, -1, -2, -3),
    padj = c(0.001, 0.01, 0.04, 0.2, 0.2, 0.04, 0.01, 0.001),
    baseMean = seq(10, 80, by = 10)
  )
  gsea <- list(
    result = data.frame(pathway = c("Up pathway", "Down pathway"), source = "custom",
                        NES = c(2, -2), padj = c(0.01, 0.02)),
    ranks = ranks,
    pathways = list("Up pathway" = LETTERS[1:3], "Down pathway" = LETTERS[6:8])
  )
  p <- suppressWarnings(vizGSEAVolcano(gsea, pathways = names(gsea$pathways),
                                       top_n_genes_per_pathway = 0))
  # The counts share their layer with the grey "|" between them.
  tops <- Filter(function(l) inherits(l$geom, "GeomText") && is.data.frame(l$data) &&
                   "label" %in% names(l$data) && "|" %in% l$data$label, p$layers)
  expect_length(tops, 1L)
  expect_identical(tops[[1L]]$aes_params$fontface, "plain")
  expect_equal(tops[[1L]]$aes_params$size, 4.8)
  numbers <- tops[[1L]]$data$label[tops[[1L]]$data$label != "|"]
  expect_true(length(numbers) > 0L && all(grepl("^[0-9]+$", numbers)))
})
