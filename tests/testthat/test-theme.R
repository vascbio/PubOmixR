test_that("the classic frame, text, title and legend have PubOmixR defaults", {
  theme <- theme_pubomixr()
  expect_equal(theme$text$size, 13)
  expect_identical(theme$text$family, "")
  expect_equal(theme$axis.text$size, 13)
  expect_identical(theme$axis.text$colour, "black")
  expect_identical(theme$panel.border$colour, "black")
  expect_true(is.na(theme$panel.border$fill))
  expect_equal(theme$panel.border$linewidth, 0.2)
  expect_equal(theme$axis.ticks$linewidth, 0.2)
  expect_equal(theme$axis.ticks.length, grid::unit(4, "pt"))
  expect_s3_class(theme$axis.line, "element_blank")
  expect_s3_class(theme$panel.grid.major, "element_blank")
  expect_s3_class(theme$panel.grid.minor, "element_blank")
  expect_equal(theme$plot.title$hjust, 0.5)
  expect_identical(theme$legend.position, "bottom")

  large <- theme_pubomixr(base_size = 18, base_family = "serif")
  expect_equal(large$text$size, 18)
  expect_equal(large$axis.text$size, 18)
  expect_identical(large$text$family, "serif")
})

test_that("group palettes switch at 11 and extend at 21 on colour and fill", {
  npg <- ggsci::pal_npg("nrc")(10)
  expect_identical(substr(npg, 1, 7), c("#E64B35", "#4DBBD5", "#00A087", "#3C5488", "#F39B7F",
           "#8491B4", "#91D1C2", "#DC0000", "#7E6148", "#B09C85"))
  category20 <- ggsci::pal_d3("category20")(20)
  expected <- list(npg[1:2], npg[1:6], npg, category20[1:11], category20,
                   c(category20, grDevices::hcl.colors(1, "Dark 3")))
  for (colours in expected) {
    n <- length(colours)
    groups <- sprintf("Group %02d", seq_len(n))
    expect_identical(pubomixr_palette(n = n), colours)
    for (scale in list(scale_colour_pubomixr(), scale_fill_pubomixr())) {
      scale$train(rev(groups))
      expect_identical(scale$map(groups), colours)
    }
  }
  expect_identical(pubomixr_palette(n = 0), character())
  expect_error(pubomixr_palette(n = -1), "whole number")
  expect_error(pubomixr_palette(n = 1.5), "whole number")
})

test_that("change colours follow names despite reordered factor levels and rows", {
  colours <- c(up = "#E41A1C", down = "#1F78B4", unchanged = "grey70",
               up_low = "#FB9A99", down_low = "#A6CEE3")
  expect_identical(pubomixr_palette("change"), colours)
  labels <- names(colours)[c(3, 1, 5, 2, 4)]
  volcano <- c("Up_High", "Down_High", "NS", "Up_Low", "Down_Low")
  for (make_scale in list(scale_colour_pubomixr, scale_fill_pubomixr)) {
    scale <- make_scale("change")
    scale$train(factor(labels, levels = rev(labels)))
    expect_identical(scale$map(labels), unname(colours[labels]))
    scale <- make_scale("change")
    scale$train(rev(volcano))
    expect_identical(scale$map(volcano), unname(colours))
  }
  expect_identical(scale_color_pubomixr, scale_colour_pubomixr)
})

test_that("continuous colour and fill map the supplied range through white", {
  stops <- c("#1F78B4", "#A6CEE3", "white", "#FB9A99", "#E41A1C")
  expect_identical(pubomixr_palette("continuous"), stops)
  for (make_scale in list(scale_colour_pubomixr, scale_fill_pubomixr)) {
    scale <- make_scale("continuous", limits = c(0.6, 1))
    scale$train(c(0.72, 0.93))
    expect_equal(grDevices::col2rgb(scale$map(seq(0.6, 1, length.out = 5))),
                 grDevices::col2rgb(stops))
  }
})
