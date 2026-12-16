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

test_that("ORA tests against the genes tested unless given a universe", {
  skip_if_not_installed("clusterProfiler")
  skip_if_not_installed("fgsea")

  genes <- paste0("G", seq_len(100))
  de <- data.frame(
    symbol = genes,
    log2FoldChange = c(rep(3, 20), rep(0.1, 60), rep(-3, 20)),
    padj = c(rep(0.001, 20), rep(0.5, 60), rep(0.001, 20))
  )
  # Each set also holds genes that were never tested; counting them in
  # the background would make the tested genes look rarer than they are.
  untested <- paste0("X", seq_len(200))
  gmt <- tempfile(fileext = ".gmt")
  writeLines(
    c(
      paste(c("UP_SET", "up", genes[1:30], untested[1:100]), collapse = "\t"),
      paste(c("DOWN_SET", "down", genes[71:100], untested[101:200]), collapse = "\t")
    ),
    gmt
  )
  run <- function(...) {
    suppressMessages(runEnrichment(
      de, method = "clusterProfiler", gmt_file = gmt, minGSSize = 5,
      maxGSSize = 500, enrichment_p_cutoff = 1, ...
    ))
  }
  background <- function(result) {
    as.integer(sub(".*/", "", result$up$BgRatio[1]))
  }

  # The 60 tested genes the sets hold, not the 260 genes in the sets.
  expect_identical(background(run()), 60L)
  # Given: 30 of UP_SET's genes and 20 of DOWN_SET's.
  expect_identical(background(run(universe = genes[c(1:50, 71:90)])), 50L)
  expect_error(run(universe = 1:10), "character vector")
})

test_that("GSEA plots colour by the cutoff the enrichment used", {
  skip_if_not_installed("fgsea")
  skip_if_not_installed("ggrepel")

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
  set.seed(1)
  result <- suppressMessages(runEnrichment(
    de, method = "fgsea", gmt_file = gmt, minGSSize = 5, maxGSSize = 50,
    enrichment_p_cutoff = 1
  ))
  expect_identical(result$p_cutoff, 1)

  significant <- function(...) {
    plot <- vizEnrichment(result, type = "volcano", top_n_labels = 0, ...)
    as.character(plot$data$sig) != "Not Significant"
  }
  expect_true(all(significant()))
  expect_false(any(significant(p_cutoff = 1e-300)))
  expect_error(significant(p_cutoff = 0), "above 0")
})

test_that("sentence case keeps acronyms and mixed-case names", {
  expect_identical(
    PubOmixR:::.to_sentence_case(c(
      "type I interferon signaling pathway",
      "mRNA splicing, via spliceosome",
      "HALLMARK_INTERFERON_ALPHA_RESPONSE",
      "NF-kappaB signaling",
      NA
    )),
    c(
      "Type I interferon signaling pathway",
      "mRNA splicing, via spliceosome",
      "Hallmark_interferon_alpha_response",
      "NF-kappaB signaling",
      NA
    )
  )
})

test_that("a side with no terms takes no room in the ORA dot plot (0.3.9)", {
  both <- .ora_human()
  plot <- vizEnrichment(both, type = "dot", title_up = "Higher in R1881", title_down = "Higher in Vehicle")
  expect_s3_class(plot, "patchwork")
  up_only <- both
  up_only$down <- up_only$down[0, ]
  one <- vizEnrichment(up_only, type = "dot", title_up = "Higher in R1881", title_down = "Higher in Vehicle")
  expect_false(inherits(one, "patchwork"))
  expect_s3_class(one, "ggplot")
  expect_identical(one$labels$title, "Higher in R1881")
  expect_setequal(as.character(one$data$term_name), .wrap_text(both$up$term_name))
  titled <- vizEnrichment(up_only, type = "dot", title = "R1881 vs Vehicle", title_up = "Higher in R1881")
  expect_identical(titled$labels$title, "R1881 vs Vehicle")
  expect_identical(titled$labels$subtitle, "Higher in R1881")
})

test_that("the ORA bar plot names its sides, and one side has no empty half (0.3.9)", {
  both <- .ora_human()
  plot <- vizEnrichment(both, type = "bar", title_up = "Higher in R1881", title_down = "Higher in Vehicle")
  built <- ggplot2::ggplot_build(plot)
  fill <- plot$scales$get_scales("fill")
  expect_identical(unname(fill$get_labels(c("Up", "Down"))), c("Higher in R1881", "Higher in Vehicle"))
  expect_identical(plot$theme$legend.position, "top")
  down_only <- both
  down_only$up <- down_only$up[0, ]
  one <- vizEnrichment(down_only, type = "bar", title_up = "Higher in R1881", title_down = "Higher in Vehicle")
  built <- ggplot2::ggplot_build(one)
  x <- built$layout$panel_params[[1]]$x.range
  expect_gte(x[[1]], 0)
  expect_true(all(one$data$score > 0))
  expect_identical(levels(one$data$term_name)[nlevels(one$data$term_name)], "Cell cycle")
  expect_false(inherits(one$theme$axis.text.y, "element_blank"))
  fill <- one$scales$get_scales("fill")
  expect_identical(unname(fill$get_labels("Down")), "Higher in Vehicle")
})
