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

test_that("MA and volcano group names share the same size at each base_size", {
  pdf(NULL)
  on.exit(dev.off(), add = TRUE)
  de <- .de_human()
  ma_data <- data.frame(average = de$baseMean, lfc = de$log2FoldChange, padj = de$padj)
  groups <- c("Control", "Treated")
  is_heading <- function(layer) {
    inherits(layer$geom, "GeomText") && all(groups %in% layer$aes_params$label)
  }
  for (base_size in c(13, 18)) {
    volcano <- suppressMessages(vizVolcano(de, title_up = "Treated", title_down = "Control",
                                           top_n_labels = 0, base_size = base_size))
    ma <- vizMA(ma_data, group_up = "Treated", group_down = "Control", base_size = base_size)
    ma_headings <- Filter(.is_geom("GeomLabel"), ma$layers)
    expect_setequal(vapply(ma_headings, function(layer) layer$aes_params$label, ""), groups)
    sizes <- vapply(ma_headings, function(layer) layer$aes_params$size, numeric(1))
    expect_equal(unname(sizes), rep(.layer_size(volcano, is_heading), 2))
  }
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

  # An empty direction takes no room (0.3.9): the other panel alone,
  # sized as the rest.
  ora <- .ora_human()
  ora$down <- ora$down[0, ]
  one_sided <- vizEnrichment(ora, type = "dot", base_size = 26)
  expect_false(inherits(one_sided, "patchwork"))
  expect_equal(one_sided$theme$text$size, 26)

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
  for (type in c("bar", "ridge")) {
    for (base_size in c(13, 18)) {
      plot <- vizEnrichment(.gsea_human(), type = type, base_size = base_size)
      expect_equal(plot$theme$axis.text$size, base_size)
      expect_equal(plot$theme$axis.title$size, base_size)
      if (type == "bar") {
        expect_equal(.layer_size(plot, .is_geom("GeomText")), 3.5 * base_size / 13)
      } else {
        # The ridge plot's names are its axis's labels, at the same size.
        expect_equal(plot$theme$axis.text.y$size, 3.5 * ggplot2::.pt * base_size / 13)
      }
    }
  }

  expect_error(vizEnrichment(.gsea_human(), type = "bar", base_size = -1),
               "positive number")
})

# GSEA bars and ridges in their direction's colour, shaded by FDR, as the
# volcano colours its genes (Juanjose, 2026-12-07, Q930): positive NES in
# col_up and negative in col_down, the most significant in the full
# colour; each direction's legend bar has the shades its bars have.
test_that("GSEA bars and ridges take their direction's colour, shaded by FDR", {
  skip_if_not_installed("ggridges")
  pdf(NULL)
  on.exit(dev.off(), add = TRUE)
  gsea <- .gsea_human()
  shown <- gsea$result[gsea$result$padj < 0.05, ]
  for (colours in list(c(up = "#E41A1C", down = "#1F78B4"), c(up = "#D55E00", down = "#0072B2"))) {
    for (type in c("bar", "ridge")) {
      plot <- suppressMessages(vizEnrichment(gsea, type = type, col_up = colours[["up"]],
                                             col_down = colours[["down"]]))
      built <- ggplot2::ggplot_build(plot)
      up <- built$plot$scales$get_scales("colour")
      down <- built$plot$scales$get_scales("fill")
      # Each direction's legend: its colour at the most significant end, a
      # pale tint of it at the other, on the FDRs shown.
      expect_identical(toupper(up$palette(0)), colours[["up"]])
      expect_identical(toupper(down$palette(0)), colours[["down"]])
      expect_equal(10^up$get_limits(), range(shown$padj))
      expect_equal(10^down$get_limits(), range(shown$padj))
      # Each term's colour: its legend's colour for its FDR.
      geom <- if (type == "bar") "GeomCol" else "GeomDensityRidges"
      at <- which(vapply(plot$layers, function(l) inherits(l$geom, geom), TRUE))
      drawn <- built$data[[at]]
      drawn <- drawn[!duplicated(drawn$y), c("y", "fill")]
      terms <- shown[order(shown$NES), ]
      expected <- ifelse(terms$NES > 0, up$map(log10(terms$padj)), down$map(log10(terms$padj)))
      expect_identical(toupper(drawn$fill[order(drawn$y)]), toupper(expected), info = paste(type, colours[["up"]]))
      # The most significant term shows its direction's full colour.
      strongest <- which.min(terms$padj)
      expect_identical(toupper(drawn$fill[order(drawn$y)][strongest]),
                       colours[[if (terms$NES[strongest] > 0) "up" else "down"]])
    }
  }
  # One direction only: one legend.
  one_way <- gsea
  one_way$result <- one_way$result[one_way$result$NES > 0, ]
  plot <- suppressMessages(vizEnrichment(one_way, type = "bar"))
  expect_null(ggplot2::ggplot_build(plot)$plot$scales$get_scales("fill"))
  # Tied FDRs (one set, or several with the same FDR): the full colour,
  # in the bars and in the legend alike.
  for (rows in list(1L, 1:3)) {
    tied <- gsea
    tied$result <- tied$result[rows, ]
    tied$result$padj <- 1e-4
    tied$result$NES <- c(2.1, -1.8, 1.5)[seq_along(rows)]
    for (type in c("bar", "ridge")) {
      plot <- suppressMessages(vizEnrichment(tied, type = type))
      built <- ggplot2::ggplot_build(plot)
      geom <- if (type == "bar") "GeomCol" else "GeomDensityRidges"
      drawn <- built$data[[which(vapply(plot$layers, function(l) inherits(l$geom, geom), TRUE))]]
      drawn <- drawn[!duplicated(drawn$y), ]
      nes <- sort(tied$result$NES)
      expect_identical(toupper(drawn$fill[order(drawn$y)]), ifelse(nes > 0, "#E41A1C", "#1F78B4"))
      expect_identical(toupper(built$plot$scales$get_scales("colour")$map(log10(1e-4))), "#E41A1C")
    }
  }
})
