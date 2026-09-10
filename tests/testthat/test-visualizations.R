test_that("core differential-expression plots return ggplot objects", {
  de <- data.frame(
    symbol = LETTERS[1:8],
    log2FoldChange = c(-3, -2, -1, -0.2, 0.2, 1, 2, 3),
    padj = c(0.001, 0.01, 0.2, 0.8, 0.7, 0.2, 0.01, 0.001),
    baseMean = seq(10, 80, by = 10)
  )

  volcano <- suppressMessages(vizVolcano(de, top_n_labels = 0))
  expect_s3_class(volcano, "ggplot")

  quadrant <- vizQuadrantScatter(
    de, de,
    merge_by = "symbol",
    top_n_labels = 0
  )
  expect_s3_class(quadrant, "ggplot")
})

test_that("advanced GSEA plot uses embedded custom pathway definitions", {
  skip_if_not_installed("dplyr")

  ranks <- data.frame(
    symbol = LETTERS[1:8],
    rank = c(8, 6, 4, 2, -2, -4, -6, -8),
    log2FoldChange = c(3, 2, 1, 0.5, -0.5, -1, -2, -3),
    padj = c(0.001, 0.01, 0.04, 0.2, 0.2, 0.04, 0.01, 0.001),
    baseMean = seq(10, 80, by = 10)
  )
  gsea <- list(
    result = data.frame(
      pathway = c("Up pathway", "Down pathway"),
      source = c("custom", "custom"),
      NES = c(2, -2),
      padj = c(0.01, 0.02)
    ),
    ranks = ranks,
    pathways = list(
      "Up pathway" = LETTERS[1:3],
      "Down pathway" = LETTERS[6:8]
    )
  )

  plot <- vizGSEAVolcano(
    gsea,
    pathways = names(gsea$pathways),
    top_n_genes_per_pathway = 0
  )
  expect_s3_class(plot, "ggplot")
})

test_that("vizRankScatter returns a ggplot object and validates inputs", {
  df_up <- data.frame(
    motif.name = c("TF1", "TF2", "TF3"),
    p.adjust = c(0.001, 0.02, 0.1)
  )
  df_down <- data.frame(
    motif.name = c("TF4", "TF5", "TF6"),
    p.adjust = c(0.0001, 0.03, 0.2)
  )

  # Input validation
  expect_error(vizRankScatter("not_a_df", df_down))
  expect_error(vizRankScatter(df_up, "not_a_df"))
  expect_error(vizRankScatter(df_up[, "motif.name", drop = FALSE], df_down))

  # Successful plot generation
  p <- suppressMessages(vizRankScatter(df_up, df_down, top_n_labels = 2))
  expect_s3_class(p, "ggplot")

  # Custom features to label
  p_custom <- suppressMessages(
    vizRankScatter(df_up, df_down, features_to_label = c("TF1", "TF4"), full_border = FALSE)
  )
  expect_s3_class(p_custom, "ggplot")
})
