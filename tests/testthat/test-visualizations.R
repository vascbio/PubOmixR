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
  p <- suppressMessages(vizRankScatter(df_up, df_down, top_n_labels_up = 2, top_n_labels_down = 2))
  expect_s3_class(p, "ggplot")

  # Custom features to label
  p_custom <- suppressMessages(
    vizRankScatter(df_up, df_down, features_to_label = c("TF1", "TF4"), full_border = FALSE)
  )
  expect_s3_class(p_custom, "ggplot")
})
test_that("vizRankScatter keeps a uniform quadrant index and sparse dot ranks", {
  up <- data.frame(motif.name = c("U3", "U1", "U2", "U4"),
                   p.adjust = c(0.03, 0.001, 0.01, 0.2))
  down <- data.frame(motif.name = paste0("D", seq_len(30)),
                     p.adjust = seq_len(30) / 1000)
  plot <- suppressMessages(vizRankScatter(up, down,
                         top_n_labels_up = 2, top_n_labels_down = 25))
  expect_s3_class(plot, "ggplot")
  expect_false(inherits(plot, "patchwork"))
  layers <- lapply(plot$layers, function(layer) layer$data)
  index_layers <- Filter(function(layer) "list_name" %in% names(layer$data) &&
                           inherits(layer$geom, "GeomPoint"), plot$layers)
  index <- lapply(index_layers, function(layer) layer$data)
  expect_setequal(index[[1]]$list_name, c("U1", "U2"))
  expect_true(all(index[[1]]$list_x < 0 & index[[1]]$list_y > 0))
  expect_equal(index[[2]]$list_name, paste0("D", seq_len(25)))
  expect_equal(index[[2]]$rank_text, as.character(seq_len(25)))
  expect_true(all(vapply(index_layers, function(layer)
    layer$aes_params$shape == 21 && layer$aes_params$size == 4.8,
    logical(1))))
  expect_true(all(index[[2]]$list_x > 0 & index[[2]]$list_y < 0))
  expect_equal(length(unique(index[[2]]$list_x)), 2)
  expect_equal(-diff(index[[2]]$list_y[1:13]),
               rep(index[[1]]$list_y[1] - index[[1]]$list_y[2], 12))
  expect_equal(-diff(index[[2]]$list_y[14:25]),
               rep(index[[1]]$list_y[1] - index[[1]]$list_y[2], 11))
  built <- ggplot2::ggplot_build(plot)
  x_range <- built$layout$panel_params[[1]]$x.range
  y_range <- built$layout$panel_params[[1]]$y.range
  expect_equal((index[[1]]$list_x[1] - x_range[1]) / -x_range[1],
               index[[2]]$list_x[1] / x_range[2], tolerance = 0.01)
  expect_equal(y_range[2] - index[[1]]$list_y[1],
               -index[[2]]$list_y[1], tolerance = 0.01)

  rank_text_layers <- Filter(function(layer) "number_y" %in% names(layer$data) &&
                               inherits(layer$geom, "GeomText"), plot$layers)
  rank_segment_layers <- Filter(function(layer) "number_y" %in% names(layer$data) &&
                                  inherits(layer$geom, "GeomSegment"), plot$layers)
  expect_length(rank_segment_layers, 2)
  for (seg_l in rank_segment_layers) {
    expect_equal(seg_l$data$rank, seg_l$data$rank)
    expect_equal(seg_l$data$neg_log10_padj, seg_l$data$neg_log10_padj)
  }

  gene_text_layers <- Filter(function(layer) "list_name" %in% names(layer$data) &&
                               inherits(layer$geom, "GeomText") &&
                               !is.null(layer$aes_params$hjust), plot$layers)
  expect_true(all(vapply(rank_text_layers, function(layer)
    layer$aes_params$size == gene_text_layers[[1]]$aes_params$size, logical(1))))

  # Ensure no bold fontface is used anywhere in the plot
  built_text <- Filter(function(d) "label" %in% names(d), ggplot2::ggplot_build(plot)$data)
  expect_false(any(vapply(built_text, function(d) any(d$fontface == "bold" | d$fontface == 2), logical(1))))
  numbered <- lapply(rank_text_layers, function(l) l$data)
  expect_equal(numbered[[1]]$rank_number, 1)
  expect_setequal(numbered[[2]]$rank_number, c(1, 5, 10, 15, 20, 25))
  expect_true(all(numbered[[2]]$number_x > numbered[[2]]$rank))
  expect_true(all(abs(numbered[[2]]$number_y - numbered[[2]]$neg_log10_padj) < 0.2))
  for (marks in numbered) {
    direction <- marks$direction[1]
    cloud <- plot$data[plot$data$direction == direction, ]
    for (i in seq_len(nrow(marks))) {
      distances <- abs(cloud$neg_log10_padj - marks$number_y[i])
      near <- cloud$rank[distances <= max(0.02 * max(abs(plot$data$neg_log10_padj)),
                                          min(distances))]
      if (direction == "Up") {
        expect_lt(marks$number_x[i] + 0.08 * nrow(cloud),
                  min(c(near, marks$rank[i])))
      } else {
        expect_gt(marks$number_x[i] - 0.08 * nrow(cloud),
                  max(c(near, marks$rank[i])))
      }
    }
  }

  custom <- suppressMessages(vizRankScatter(up, down,
                          top_n_labels_up = 2, top_n_labels_down = 6,
                          rank_number_every = 3))
  marks_layers <- Filter(function(layer) inherits(layer$geom, "GeomText") &&
                                 "number_y" %in% names(layer$data), custom$layers)
  marks <- lapply(marks_layers, function(layer) layer$data)
  expect_equal(marks[[1]]$rank_number, 1)
  expect_setequal(marks[[2]]$rank_number, c(1, 3, 6))
  chosen <- suppressMessages(vizRankScatter(up, down,
                 top_n_labels_up = 0, top_n_labels_down = 0,
                 features_to_label = c("U2", "D20")))
  selected <- Filter(function(layer) "list_name" %in% names(layer$data) &&
                       inherits(layer$geom, "GeomPoint"), chosen$layers)
  expect_setequal(unlist(lapply(selected, function(layer) layer$data$list_name)),
                  c("U2", "D20"))
  expect_setequal(unlist(lapply(selected, function(layer) layer$data$rank_text)),
                  c("2", "20"))
  none <- suppressMessages(vizRankScatter(up, down,
                          top_n_labels_up = 0, top_n_labels_down = 0))
  expect_false(any(vapply(none$layers, function(layer)
                    "list_name" %in% names(layer$data), logical(1))))
  first_only_layers <- Filter(function(layer) inherits(layer$geom, "GeomText") &&
                                      "number_y" %in% names(layer$data), none$layers)
  first_only <- lapply(first_only_layers, function(layer) layer$data)
  expect_length(first_only, 2)
  expect_true(all(vapply(first_only, function(data)
    identical(data$rank_text, "1"), logical(1))))
  expect_error(vizRankScatter(up, down, rank_number_every = 0),
               "positive integer")
  expect_error(vizRankScatter(up, down, rank_number_every = 1.5),
               "positive integer")
})
test_that("vizRankScatter sizes scatter dots by untruncated -log10 FDR", {
  up <- data.frame(motif.name = paste0("U", 1:4),
                   p.adjust = c(0.0001, 0.001, 0.02, 0.2))
  down <- data.frame(motif.name = paste0("D", 1:4),
                     p.adjust = c(0.0002, 0.005, 0.04, 0.3))
  plot <- suppressMessages(vizRankScatter(up, down, ymax_up = 1,
                       ymax_down = 1, top_n_labels_up = 0,
                       top_n_labels_down = 0))
  scatter_idx <- which(vapply(plot$layers, function(layer)
    inherits(layer$geom, "GeomPoint") && isTRUE(layer$inherit.aes), logical(1)))
  dots <- ggplot2::ggplot_build(plot)$data[[scatter_idx]]
  expect_equal(dots$size[order(plot$data$significance)],
               sort(dots$size))
  for (direction in c("Up", "Down")) {
    side <- plot$data$direction == direction
    first <- which(side & abs(plot$data$rank) == sum(side))
    expect_equal(dots$size[first], max(dots$size[side]))
    expect_gt(dots$size[first], min(dots$size[side]))
  }
  expect_equal(plot$data$significance[plot$data$direction == "Up" &
                                       plot$data$rank == 4], 4)
  expect_equal(dots$y[plot$data$direction == "Up" & plot$data$rank == 4], 1)
})
test_that("vizRankScatter shades only ranks containing significant dots", {
  up <- data.frame(motif.name = LETTERS[1:4],
                   p.adjust = c(0.001, 0.01, 0.03, 0.2))
  down <- data.frame(motif.name = letters[1:3],
                     p.adjust = c(0.002, 0.04, 0.2))
  rects <- function(plot) Filter(function(data) all(c("xmin", "xmax") %in% names(data)),
                                  ggplot2::ggplot_build(plot)$data)
  plot <- suppressMessages(vizRankScatter(up, down, top_n_labels_up = 0,
                                           top_n_labels_down = 0))
  shade <- rects(plot)
  expect_length(shade, 2)
  expect_equal(shade[[1]]$xmin, 1.5)
  expect_equal(shade[[1]]$xmax, 4.5)
  expect_equal(shade[[2]]$xmin, -3.5)
  expect_equal(shade[[2]]$xmax, -1.5)

  down$p.adjust <- rep(0.2, 3)
  no_down <- suppressMessages(vizRankScatter(up, down, top_n_labels_up = 0,
                                              top_n_labels_down = 0))
  expect_length(rects(no_down), 1)
  up$p.adjust <- c(0.001, rep(0.2, 3))
  one_up <- suppressMessages(vizRankScatter(up, down, top_n_labels_up = 0,
                                             top_n_labels_down = 0))
  expect_equal(rects(one_up)[[1]]$xmax - rects(one_up)[[1]]$xmin, 1)
})
test_that("vizRankScatter centers counts at opposing quadrant edges without Up/Down text", {
  up <- data.frame(motif.name = c("U1", "U2"), p.adjust = c(0.01, 0.01))
  down <- data.frame(motif.name = "D", p.adjust = 0.02)
  plot <- suppressMessages(vizRankScatter(up, down, top_n_labels_up = 0,
                                           top_n_labels_down = 0))
  text_layers <- Filter(function(data) "label" %in% names(data),
                        ggplot2::ggplot_build(plot)$data)
  up_count <- Filter(function(data) identical(data$label, "2"), text_layers)[[1]]
  down_count <- Filter(function(data) identical(data$label, "1"), text_layers)[[1]]

  expect_equal(up_count$x, 1)
  expect_true(is.infinite(up_count$y) && up_count$y > 0)
  expect_equal(up_count$hjust, 0.5)
  expect_true(up_count$vjust > 2)
  expect_equal(up_count$fontface, "plain")
  expect_false(grepl("Up", up_count$label))

  expect_equal(down_count$x, -0.5)
  expect_true(is.infinite(down_count$y) && down_count$y < 0)
  expect_equal(down_count$hjust, 0.5)
  expect_true(down_count$vjust < -1)
  expect_equal(down_count$fontface, "plain")
  expect_false(grepl("Down", down_count$label))
})
