# Made-up human results for the base_size and colour tests.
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

.ora_human <- function() {
  list(
    up = data.frame(
      term_name = c("Androgen receptor signaling pathway",
                    "Response to steroid hormone",
                    "Prostate gland development",
                    "Regulation of epithelial cell proliferation"),
      p.adjust = c(1e-8, 1e-6, 1e-4, 1e-2),
      pvalue = c(1e-9, 1e-7, 1e-5, 1e-3),
      GeneRatio = c("14/120", "11/120", "7/120", "5/120"),
      Count = c(14, 11, 7, 5),
      stringsAsFactors = FALSE
    ),
    down = data.frame(
      term_name = c("Cell cycle", "DNA replication", "Mitotic spindle assembly"),
      p.adjust = c(1e-7, 1e-5, 1e-3),
      pvalue = c(1e-8, 1e-6, 1e-4),
      GeneRatio = c("18/150", "9/150", "6/150"),
      Count = c(18, 9, 6),
      stringsAsFactors = FALSE
    )
  )
}

.gsea_human <- function() {
  genes <- c("TMPRSS2", "KLK3", "AR", "FKBP5", "NKX3-1", "KLK2", "PMEPA1",
             "STEAP2", "HOXB13", "FOXA1", "MYC", "E2F1", "MCM2", "PCNA",
             "CCNB1", "CDK1", "TOP2A", "MKI67", "AURKA", "BUB1")
  result <- data.frame(
    term_name = c("HALLMARK_ANDROGEN_RESPONSE", "HALLMARK_CHOLESTEROL_HOMEOSTASIS",
                  "HALLMARK_PROTEIN_SECRETION", "HALLMARK_E2F_TARGETS",
                  "HALLMARK_G2M_CHECKPOINT", "HALLMARK_MYC_TARGETS_V1",
                  "HALLMARK_HYPOXIA", "HALLMARK_APOPTOSIS"),
    NES = c(2.6, 1.9, 1.5, -2.4, -2.1, -1.6, 0.6, -0.5),
    padj = c(1e-6, 1e-4, 0.01, 1e-5, 1e-4, 0.02, 0.6, 0.7),
    pval = c(1e-7, 1e-5, 1e-3, 1e-6, 1e-5, 1e-3, 0.4, 0.5),
    size = c(100, 70, 90, 200, 190, 150, 180, 160),
    source = "HALLMARK",
    stringsAsFactors = FALSE
  )
  result$leadingEdge <- list(genes[1:6], genes[4:9], genes[7:10], genes[11:16],
                             genes[14:20], genes[11:14], genes[1:3], genes[18:20])
  ranks <- data.frame(
    symbol = genes,
    log2FoldChange = c(seq(4, 0.5, length.out = 10), seq(-0.5, -4, length.out = 10)),
    rank = 20:1,
    stringsAsFactors = FALSE
  )
  list(result = result, ranks = ranks)
}

# The size given to the one layer that `keep` picks.
.layer_size <- function(plot, keep) {
  layers <- Filter(keep, plot$layers)
  expect_length(layers, 1)
  layers[[1]]$aes_params$size
}

.is_geom <- function(class) function(layer) inherits(layer$geom, class)

test_that("the light shade is the package's own for its defaults, else 45% white", {
  expect_identical(PubOmixR:::.light_shade("#E41A1C", "up"), "#FB9A99")
  expect_identical(PubOmixR:::.light_shade("#1F78B4", "down"), "#A6CEE3")
  expect_identical(PubOmixR:::.light_shade("#e41a1c", "up"), "#FB9A99")
  expect_identical(PubOmixR:::.light_shade("#D55E00", "up"), "#E8A673")
  expect_identical(PubOmixR:::.light_shade("#0072B2", "down"), "#73B1D5")
  expect_identical(PubOmixR:::.light_shade("black", "down"), "#737373")
  # The up default is not the down default.
  expect_identical(PubOmixR:::.light_shade("#E41A1C", "down"), "#F08182")
})

test_that("vizVolcano sizes every text with base_size", {
  skip_if_not_installed("ggrepel")
  pdf(NULL)
  on.exit(dev.off(), add = TRUE)
  # Arrows give the label segments a colour; without one ggplot2 warns.
  draw <- function(..., title_up = "Tumour", title_down = "Normal") {
    suppressMessages(vizVolcano(.de_human(), top_n_labels = 3, label_arrows = TRUE,
                                title_up = title_up, title_down = title_down, ...))
  }
  # The zone counts: the text layer whose labels are all whole numbers.
  is_count <- function(layer) {
    inherits(layer$geom, "GeomText") && length(layer$aes_params$label) > 0L &&
      all(grepl("^[0-9]+$", layer$aes_params$label))
  }
  is_heading <- function(layer) {
    inherits(layer$geom, "GeomText") && !is.null(layer$aes_params$lineheight)
  }
  is_label <- .is_geom("GeomTextRepel")

  for (base_size in c(13, 18)) {
    scale <- base_size / 13
    plot <- draw(base_size = base_size)
    expect_equal(plot$theme$text$size, base_size)
    expect_equal(plot$theme$axis.text$size, base_size)
    expect_equal(.layer_size(plot, is_count), 4.5 * scale)
    expect_equal(.layer_size(plot, is_label), 4 * scale)
    expect_equal(.layer_size(plot, is_heading), 13 * 1.2 * scale / ggplot2::.pt)
    expect_equal(as.numeric(plot$theme$plot.title$margin)[3], 26 * scale)
    untitled <- draw(base_size = base_size, title = NULL)
    expect_equal(as.numeric(untitled$theme$plot.margin)[1], 30 * scale)
  }

  # The defaults are 0.2.0's sizes.
  plot <- draw()
  expect_equal(plot$theme$axis.text$size, 13)
  expect_equal(.layer_size(plot, is_count), 4.5)
  expect_equal(.layer_size(plot, is_label), 4)
  expect_equal(.layer_size(plot, is_heading), 13 * 1.2 / ggplot2::.pt)

  # A given label_size wins over base_size.
  expect_equal(.layer_size(draw(base_size = 18, label_size = 2), is_label), 2)

  # Larger text wraps the group titles sooner.
  heading <- function(plot) Filter(is_heading, plot$layers)[[1]]$aes_params$label
  expect_identical(heading(draw(xlim = c(-4, 4), title_up = "Prostate tumour")),
                   c("Normal", "Prostate tumour"))
  expect_identical(heading(draw(xlim = c(-4, 4), title_up = "Prostate tumour",
                                base_size = 26)),
                   c("Normal", "Prostate\ntumour"))

  expect_error(draw(base_size = 0), "positive number")
  expect_error(draw(base_size = "large"), "positive number")
})

test_that("vizEnrichment ORA dot plots size text with base_size and use col_up/col_down", {
  skip_if_not_installed("patchwork")
  for (base_size in c(13, 18)) {
    scale <- base_size / 13
    plot <- vizEnrichment(.ora_human(), type = "dot", title = "Prostate tumour",
                          base_size = base_size)
    for (panel in list(plot[[1]], plot[[2]])) {
      expect_equal(panel$theme$axis.text$size, base_size)
      expect_equal(panel$theme$axis.title$size, base_size)
      expect_equal(panel$theme$text$size, base_size)
    }
    expect_equal(as.numeric(plot$patches$annotation$theme$plot.title$size), 1.2 * scale)
  }

  # An empty direction keeps its title, sized with the rest.
  ora <- .ora_human()
  ora$down <- ora$down[0, ]
  one_sided <- vizEnrichment(ora, type = "dot", base_size = 26)
  expect_equal(one_sided[[2]]$theme$text$size, 22)

  gradient_start <- function(panel) panel$scales$get_scales("fill")$palette(0)
  plot <- vizEnrichment(.ora_human(), type = "dot")
  expect_identical(gradient_start(plot[[1]]), "#E41A1C")
  expect_identical(gradient_start(plot[[2]]), "#1F78B4")
  plot <- vizEnrichment(.ora_human(), type = "dot", col_up = "#D55E00", col_down = "#0072B2")
  expect_identical(gradient_start(plot[[1]]), "#D55E00")
  expect_identical(gradient_start(plot[[2]]), "#0072B2")
})

test_that("vizEnrichment ORA bar plots size text with base_size and use col_up/col_down", {
  # Up bars point right and down bars left.
  fills <- function(plot) {
    built <- ggplot2::ggplot_build(plot)
    bars <- built$data[[which(vapply(plot$layers, .is_geom("GeomCol"), logical(1)))]]
    list(Down = unique(bars$fill[bars$x < 0]), Up = unique(bars$fill[bars$x > 0]))
  }
  for (base_size in c(13, 18)) {
    plot <- vizEnrichment(.ora_human(), type = "bar", base_size = base_size)
    expect_equal(plot$theme$axis.text$size, base_size)
    expect_equal(plot$theme$axis.title$size, base_size)
    expect_equal(.layer_size(plot, .is_geom("GeomText")), 3.5 * base_size / 13)
  }
  expect_identical(fills(vizEnrichment(.ora_human(), type = "bar")),
                   list(Down = "#1F78B4", Up = "#E41A1C"))
  expect_identical(
    fills(vizEnrichment(.ora_human(), type = "bar",
                        col_up = "#D55E00", col_down = "#0072B2")),
    list(Down = "#0072B2", Up = "#D55E00")
  )
})

test_that("vizEnrichment GSEA volcano plots size text with base_size and use the colours", {
  skip_if_not_installed("ggrepel")
  for (base_size in c(13, 18)) {
    scale <- base_size / 13
    plot <- vizEnrichment(.gsea_human(), type = "volcano", base_size = base_size)
    expect_equal(plot$theme$axis.text$size, base_size)
    expect_equal(plot$theme$axis.title$size, base_size)
    expect_equal(plot$theme$legend.title$size, 12 * scale)
    expect_equal(plot$theme$legend.text$size, 11 * scale)
    expect_equal(.layer_size(plot, .is_geom("GeomTextRepel")), 3.5 * scale)
  }

  # Significant terms are above the dashed line at -log10(0.05).
  point_fills <- function(plot) {
    built <- ggplot2::ggplot_build(plot)
    points <- built$data[[which(vapply(plot$layers, .is_geom("GeomPoint"), logical(1)))]]
    significant <- points$y > -log10(0.05)
    c(up = unique(points$fill[significant & points$x > 0]),
      down = unique(points$fill[significant & points$x < 0]),
      ns = unique(points$fill[!significant]))
  }
  expect_identical(point_fills(vizEnrichment(.gsea_human(), type = "volcano")),
                   c(up = "#E41A1C", down = "#1F78B4", ns = "grey70"))
  expect_identical(
    point_fills(vizEnrichment(.gsea_human(), type = "volcano", col_up = "#D55E00",
                              col_down = "#0072B2", col_ns = "grey85")),
    c(up = "#D55E00", down = "#0072B2", ns = "grey85")
  )
})

test_that("vizEnrichment GSEA bar and ridge plots size text with base_size and use the colours", {
  skip_if_not_installed("ggridges")
  stops <- function(plot, n) {
    plot$scales$get_scales("fill")$palette(seq(0, 1, length.out = n))
  }
  for (type in c("bar", "ridge")) {
    for (base_size in c(13, 18)) {
      plot <- vizEnrichment(.gsea_human(), type = type, base_size = base_size)
      expect_equal(plot$theme$axis.text$size, base_size)
      expect_equal(plot$theme$axis.title$size, base_size)
      expect_equal(.layer_size(plot, .is_geom("GeomText")), 3.5 * base_size / 13)
    }
  }

  # The defaults are 0.2.0's gradients.
  expect_identical(stops(vizEnrichment(.gsea_human(), type = "bar"), 4),
                   rev(pubomixr_palette("continuous"))[-3L])
  expect_identical(stops(vizEnrichment(.gsea_human(), type = "ridge"), 5),
                   sub("white", "#FFFFFF", rev(pubomixr_palette("continuous"))))

  custom <- function(type) {
    vizEnrichment(.gsea_human(), type = type, col_up = "#D55E00", col_down = "#0072B2")
  }
  expect_identical(stops(custom("bar"), 4), c("#D55E00", "#E8A673", "#73B1D5", "#0072B2"))
  expect_identical(stops(custom("ridge"), 5),
                   c("#D55E00", "#E8A673", "#FFFFFF", "#73B1D5", "#0072B2"))
  expect_error(vizEnrichment(.gsea_human(), type = "bar", base_size = -1),
               "positive number")
})
