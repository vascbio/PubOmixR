test_that("custom GMT takes precedence over built-in clusterProfiler sets", {
  expect_identical(PubOmixR:::.cp_backend("GO", "custom.gmt"), "gmt")
  expect_identical(PubOmixR:::.cp_backend("GO", NULL), "go")
  expect_identical(PubOmixR:::.cp_backend("Reactome", NULL), "geneset")
})

test_that("GSEA validates ranking columns before retrieving pathways", {
  skip_if_not_installed("fgsea")

  bad <- data.frame(
    symbol = c("A", "B"),
    log2FoldChange = c(1, -1),
    padj = c(0.01, 0.02),
    pvalue = c(-0.1, 0.2)
  )

  expect_error(
    runEnrichment(bad, method = "fgsea", gmt_file = "unused.gmt"),
    "between 0 and 1"
  )
})

test_that("custom GMT GSEA retains its source and pathway definitions", {
  skip_if_not_installed("fgsea")

  genes <- paste0("G", seq_len(100))
  de <- data.frame(
    symbol = genes,
    log2FoldChange = c(
      seq(4, 0.1, length.out = 50),
      seq(-0.1, -4, length.out = 50)
    ),
    padj = seq(0.001, 0.1, length.out = 100),
    pvalue = 10^seq(-12, -1, length.out = 100)
  )
  gmt <- tempfile(fileext = ".gmt")
  writeLines(
    c(
      paste(c("UP_SET", "up", genes[1:20]), collapse = "\t"),
      paste(c("DOWN_SET", "down", genes[81:100]), collapse = "\t")
    ),
    gmt
  )

  result <- suppressMessages(
    runEnrichment(
      de,
      method = "fgsea",
      gmt_file = gmt,
      minGSSize = 5,
      maxGSSize = 50,
      enrichment_p_cutoff = 1
    )
  )

  expect_identical(unique(result$result$source), "custom")
  expect_setequal(names(result$pathways), c("UP_SET", "DOWN_SET"))
})

test_that("runEnrichment supports enrichment_p and enrichment_p_cutoff", {
  skip_if_not_installed("fgsea")

  genes <- paste0("G", seq_len(100))
  de <- data.frame(
    symbol = genes,
    log2FoldChange = c(
      seq(4, 0.1, length.out = 50),
      seq(-0.1, -4, length.out = 50)
    ),
    padj = seq(0.001, 0.1, length.out = 100),
    pvalue = 10^seq(-12, -1, length.out = 100)
  )
  gmt <- tempfile(fileext = ".gmt")
  writeLines(
    c(
      paste(c("UP_SET", "up", genes[1:20]), collapse = "\t"),
      paste(c("DOWN_SET", "down", genes[81:100]), collapse = "\t")
    ),
    gmt
  )

  # 1. Default enrichment_p is 'padj' with cutoff
  res_padj <- suppressMessages(
    runEnrichment(
      de, method = "fgsea", gmt_file = gmt,
      minGSSize = 5, maxGSSize = 50,
      enrichment_p = "padj", enrichment_p_cutoff = 0.05
    )
  )
  expect_true(all(res_padj$result$padj < 0.05))

  # 2. enrichment_p = 'p' filters by raw pvalue (pval in fgsea)
  res_pval <- suppressMessages(
    runEnrichment(
      de, method = "fgsea", gmt_file = gmt,
      minGSSize = 5, maxGSSize = 50,
      enrichment_p = "p", enrichment_p_cutoff = 0.05
    )
  )
  expect_true(all(res_pval$result$pval < 0.05))

  # 3. Backward compatibility with enrichment_padj_cutoff
  res_legacy <- suppressMessages(
    runEnrichment(
      de, method = "fgsea", gmt_file = gmt,
      minGSSize = 5, maxGSSize = 50,
      enrichment_padj_cutoff = 0.05
    )
  )
  expect_true(all(res_legacy$result$padj < 0.05))

  # 4. Input validation
  expect_error(
    runEnrichment(de, method = "fgsea", gmt_file = gmt, enrichment_p = "invalid"),
    "enrichment_p"
  )
  expect_error(
    runEnrichment(de, method = "fgsea", gmt_file = gmt, enrichment_p_cutoff = -0.5),
    "enrichment_p_cutoff"
  )
  expect_error(
    runEnrichment(de, method = "fgsea", gmt_file = gmt, enrichment_p_cutoff = 1.5),
    "enrichment_p_cutoff"
  )
})
