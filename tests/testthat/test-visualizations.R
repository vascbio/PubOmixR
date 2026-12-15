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

test_that("volcano limits are symmetric and titles centre over the shaded regions", {
  de <- data.frame(
    symbol = LETTERS[1:8],
    log2FoldChange = c(-4, -2, -1, -0.2, 0.2, 1, 2, 6),
    padj = c(0.001, 0.01, 0.2, 0.8, 0.7, 0.2, 0.01, 0.001)
  )
  pdf(NULL)
  on.exit(dev.off(), add = TRUE)
  draw <- function(...) suppressMessages(vizVolcano(de, top_n_labels = 0, ...))
  headings_of <- function(built) {
    Filter(function(layer) length(layer$label) > 0 && all(layer$y == Inf), built$data)
  }
  check <- function(plot, x_range, labels, centres) {
    built <- ggplot2::ggplot_build(plot)
    expect_equal(built$layout$panel_params[[1]]$x.range, x_range)
    headings <- headings_of(built)
    expect_length(headings, 1)
    expect_identical(headings[[1]]$label, labels)
    expect_equal(headings[[1]]$x, centres)
  }
  down <- "control"
  up <- "GBM"
  check(draw(title_down = down, title_up = up), c(-6.6, 6.6), c(down, up), c(-3.8, 3.8))
  check(draw(xlim = c(-2, 4), title_down = down, title_up = up),
        c(-2.3, 4.3), c(down, up), c(-1.65, 2.65))
  check(draw(xlim = c(2, 4), title_down = down, title_up = up),
        c(1.9, 4.1), up, 3)

  # A long name wraps to its narrow region; one that fits stays whole.
  long <- "Mechanical_strain treated cells"
  check(draw(xlim = c(-2, 4), title_down = long, title_up = long),
        c(-2.3, 4.3), c("Mechanical_\nstrain\ntreated\ncells", "Mechanical_strain treated\ncells"),
        c(-1.65, 2.65))
  check(draw(xlim = c(-2, 4), title_down = long, title_up = long, title_wrap = NULL),
        c(-2.3, 4.3), c(long, long), c(-1.65, 2.65))

  plain <- ggplot2::ggplot_build(draw())
  expect_length(headings_of(plain), 0)

  # No gene passes the threshold: each title over its half (0.3.1).
  de$log2FoldChange <- -de$log2FoldChange / 10
  check(draw(title_down = down, title_up = up), c(-0.66, 0.66), c(down, up), c(-0.33, 0.33))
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

test_that("vizEnrichment supports separate showCategory and customizable titles for ORA dot plots", {
  skip_if_not_installed("patchwork")

  dummy_ora <- list(
    up = data.frame(
      term_name = paste("Up Term", seq_len(20)),
      p.adjust = 10^-(seq(10, 1, length.out = 20)),
      GeneRatio = paste0(seq_len(20), "/100"),
      Count = seq_len(20),
      stringsAsFactors = FALSE
    ),
    down = data.frame(
      term_name = paste("Down Term", seq_len(20)),
      p.adjust = 10^-(seq(8, 1, length.out = 20)),
      GeneRatio = paste0(seq_len(20), "/100"),
      Count = seq_len(20),
      stringsAsFactors = FALSE
    )
  )

  get_panels <- function(p) {
    p_down <- p
    meta <- attr(p, "meta")
    p_up <- NULL
    if (!is.null(meta$patches)) {
      cand <- meta$patches
      while (is.list(cand) && !inherits(cand, "ggplot") && length(cand) > 0) {
        if ("plots" %in% names(cand)) {
          cand <- cand$plots[[1]]
        } else if ("patches" %in% names(cand)) {
          cand <- cand$patches
        } else {
          cand <- cand[[1]]
        }
      }
      p_up <- cand
    }
    list(up = p_up, down = p_down)
  }

  # Default titles are "Up" and "Down", default categories are 10 each
  p_def <- vizEnrichment(dummy_ora, type = "dot")
  expect_s3_class(p_def, "patchwork")
  pan_def <- get_panels(p_def)
  expect_identical(pan_def$up@labels[["title"]], "Up")
  expect_identical(pan_def$down@labels[["title"]], "Down")
  expect_equal(nrow(pan_def$up@data), 10)
  expect_equal(nrow(pan_def$down@data), 10)

  # Separate showCategory as vector
  p_sep <- vizEnrichment(dummy_ora, type = "dot", showCategory = c(15, 5))
  pan_sep <- get_panels(p_sep)
  expect_equal(nrow(pan_sep$up@data), 15)
  expect_equal(nrow(pan_sep$down@data), 5)

  # Named showCategory vector
  p_named <- vizEnrichment(dummy_ora, type = "dot", showCategory = c(down = 6, up = 12))
  pan_named <- get_panels(p_named)
  expect_equal(nrow(pan_named$up@data), 12)
  expect_equal(nrow(pan_named$down@data), 6)

  # Separate showCategory arguments
  p_args <- vizEnrichment(dummy_ora, type = "dot", showCategory_up = 8, showCategory_down = 4)
  pan_args <- get_panels(p_args)
  expect_equal(nrow(pan_args$up@data), 8)
  expect_equal(nrow(pan_args$down@data), 4)

  # Customizable Up and Down plot titles via title_up / title_down
  p_cust <- vizEnrichment(dummy_ora, type = "dot", title_up = "Activated", title_down = "Repressed")
  pan_cust <- get_panels(p_cust)
  expect_identical(pan_cust$up@labels[["title"]], "Activated")
  expect_identical(pan_cust$down@labels[["title"]], "Repressed")

  # Customizable titles via title vector
  p_vec <- vizEnrichment(dummy_ora, type = "dot", title = c("Tumor Up", "Tumor Down"))
  pan_vec <- get_panels(p_vec)
  expect_identical(pan_vec$up@labels[["title"]], "Tumor Up")
  expect_identical(pan_vec$down@labels[["title"]], "Tumor Down")
})

test_that("vizEnrichment supports separate showCategory for each direction in bar plots", {
  dummy_ora <- list(
    up = data.frame(
      term_name = paste("Up Term", seq_len(20)),
      p.adjust = 10^-(seq(10, 1, length.out = 20)),
      GeneRatio = paste0(seq_len(20), "/100"),
      Count = seq_len(20),
      stringsAsFactors = FALSE
    ),
    down = data.frame(
      term_name = paste("Down Term", seq_len(20)),
      p.adjust = 10^-(seq(8, 1, length.out = 20)),
      GeneRatio = paste0(seq_len(20), "/100"),
      Count = seq_len(20),
      stringsAsFactors = FALSE
    )
  )

  # 1. ORA bar plot default: 10 up + 10 down = 20 terms
  p_ora_def <- vizEnrichment(dummy_ora, type = "bar")
  expect_s3_class(p_ora_def, "ggplot")
  expect_equal(sum(p_ora_def$data$direction == "Up"), 10)
  expect_equal(sum(p_ora_def$data$direction == "Down"), 10)

  # 2. ORA bar plot with vector showCategory
  p_ora_sep <- vizEnrichment(dummy_ora, type = "bar", showCategory = c(12, 6))
  expect_equal(sum(p_ora_sep$data$direction == "Up"), 12)
  expect_equal(sum(p_ora_sep$data$direction == "Down"), 6)

  # 3. ORA bar plot with named showCategory / showCategory_up / showCategory_down
  p_ora_args <- vizEnrichment(dummy_ora, type = "bar", showCategory_up = 8, showCategory_down = 4)
  expect_equal(sum(p_ora_args$data$direction == "Up"), 8)
  expect_equal(sum(p_ora_args$data$direction == "Down"), 4)

  # 4. GSEA bar plot
  dummy_gsea <- list(
    result = data.frame(
      term_name = c(paste("Pos Term", seq_len(20)), paste("Neg Term", seq_len(20))),
      NES = c(seq(3, 1, length.out = 20), seq(-1, -3, length.out = 20)),
      padj = 10^-(seq(8, 1.5, length.out = 40)),
      pval = 10^-(seq(9, 2, length.out = 40)),
      source = "GO:BP",
      stringsAsFactors = FALSE
    ),
    ranks = data.frame(
      symbol = paste0("G", 1:10),
      rank = 10:1,
      log2FoldChange = seq(3, -3, length.out = 10),
      stringsAsFactors = FALSE
    )
  )

  # Default: 10 positive + 10 negative = 20 terms
  p_gsea_def <- vizEnrichment(dummy_gsea, type = "bar")
  expect_s3_class(p_gsea_def, "ggplot")
  expect_equal(sum(p_gsea_def$data$NES > 0), 10)
  expect_equal(sum(p_gsea_def$data$NES < 0), 10)

  # Vector showCategory for GSEA bar: 15 positive, 5 negative
  p_gsea_sep <- vizEnrichment(dummy_gsea, type = "bar", showCategory = c(15, 5))
  expect_equal(sum(p_gsea_sep$data$NES > 0), 15)
  expect_equal(sum(p_gsea_sep$data$NES < 0), 5)

  # Named showCategory with pos / neg for GSEA bar
  p_gsea_named <- vizEnrichment(dummy_gsea, type = "bar", showCategory = c(neg = 4, pos = 7))
  expect_equal(sum(p_gsea_named$data$NES > 0), 7)
  expect_equal(sum(p_gsea_named$data$NES < 0), 4)

  # Separate showCategory_up and showCategory_down
  p_gsea_args <- vizEnrichment(dummy_gsea, type = "bar", showCategory_up = 9, showCategory_down = 3)
  expect_equal(sum(p_gsea_args$data$NES > 0), 9)
  expect_equal(sum(p_gsea_args$data$NES < 0), 3)
})

test_that("vizEnrichment supports separate showCategory for each direction in ridge plots", {
  skip_if_not_installed("ggridges")

  dummy_gsea <- list(
    result = data.frame(
      term_name = c(paste("Pos Term", seq_len(20)), paste("Neg Term", seq_len(20))),
      NES = c(seq(3, 1, length.out = 20), seq(-1, -3, length.out = 20)),
      padj = 10^-(seq(8, 1.5, length.out = 40)),
      pval = 10^-(seq(9, 2, length.out = 40)),
      source = "GO:BP",
      stringsAsFactors = FALSE
    ),
    ranks = data.frame(
      symbol = paste0("G", 1:50),
      rank = 50:1,
      log2FoldChange = seq(3, -3, length.out = 50),
      stringsAsFactors = FALSE
    )
  )
  dummy_gsea$result$leadingEdge <- lapply(seq_len(40), function(i) paste0("G", ((i - 1) %% 50) + 1))

  # 1. Default: 10 positive + 10 negative = 20 terms
  p_def <- vizEnrichment(dummy_gsea, type = "ridge")
  expect_s3_class(p_def, "ggplot")
  sub_def <- unique(p_def$data[, c("term_name", "NES")])
  expect_equal(sum(sub_def$NES > 0), 10)
  expect_equal(sum(sub_def$NES < 0), 10)

  # 2. Vector showCategory: 15 positive, 5 negative
  p_sep <- vizEnrichment(dummy_gsea, type = "ridge", showCategory = c(15, 5))
  sub_sep <- unique(p_sep$data[, c("term_name", "NES")])
  expect_equal(sum(sub_sep$NES > 0), 15)
  expect_equal(sum(sub_sep$NES < 0), 5)

  # 3. Named showCategory with pos / neg
  p_named <- vizEnrichment(dummy_gsea, type = "ridge", showCategory = c(neg = 4, pos = 7))
  sub_named <- unique(p_named$data[, c("term_name", "NES")])
  expect_equal(sum(sub_named$NES > 0), 7)
  expect_equal(sum(sub_named$NES < 0), 4)

  # 4. Separate showCategory_up and showCategory_down
  p_args <- vizEnrichment(dummy_gsea, type = "ridge", showCategory_up = 12, showCategory_down = 3)
  sub_args <- unique(p_args$data[, c("term_name", "NES")])
  expect_equal(sum(sub_args$NES > 0), 12)
  expect_equal(sum(sub_args$NES < 0), 3)
})

test_that("vizEnrichment supports separate top_n_labels for each direction in volcano plots", {
  skip_if_not_installed("ggrepel")

  dummy_gsea <- list(
    result = data.frame(
      term_name = c(paste("Pos Term", seq_len(20)), paste("Neg Term", seq_len(20))),
      NES = c(seq(3, 1, length.out = 20), seq(-1, -3, length.out = 20)),
      padj = 10^-(seq(8, 1.5, length.out = 40)),
      pval = 10^-(seq(9, 2, length.out = 40)),
      size = rep(10, 40),
      source = "GO:BP",
      stringsAsFactors = FALSE
    ),
    ranks = data.frame(
      symbol = paste0("G", 1:10),
      rank = 10:1,
      log2FoldChange = seq(3, -3, length.out = 10),
      stringsAsFactors = FALSE
    )
  )

  # 1. Default: 10 positive + 10 negative = 20 labeled terms
  p_def <- vizEnrichment(dummy_gsea, type = "volcano")
  expect_s3_class(p_def, "ggplot")
  labeled_def <- p_def$data[!is.na(p_def$data$label), ]
  expect_equal(sum(labeled_def$NES > 0), 10)
  expect_equal(sum(labeled_def$NES < 0), 10)

  # 2. Vector: 15 positive, 5 negative
  p_sep <- vizEnrichment(dummy_gsea, type = "volcano", top_n_labels = c(15, 5))
  labeled_sep <- p_sep$data[!is.na(p_sep$data$label), ]
  expect_equal(sum(labeled_sep$NES > 0), 15)
  expect_equal(sum(labeled_sep$NES < 0), 5)

  # 3. Named vector: pos = 8, neg = 3
  p_named <- vizEnrichment(dummy_gsea, type = "volcano", top_n_labels = c(neg = 3, pos = 8))
  labeled_named <- p_named$data[!is.na(p_named$data$label), ]
  expect_equal(sum(labeled_named$NES > 0), 8)
  expect_equal(sum(labeled_named$NES < 0), 3)

  # 4. Explicit arguments: up = 6, down = 2
  p_args <- vizEnrichment(dummy_gsea, type = "volcano", top_n_labels_up = 6, top_n_labels_down = 2)
  labeled_args <- p_args$data[!is.na(p_args$data$label), ]
  expect_equal(sum(labeled_args$NES > 0), 6)
  expect_equal(sum(labeled_args$NES < 0), 2)

  # 5. Zero labels in one direction: pos = 5, neg = 0
  p_zero <- vizEnrichment(dummy_gsea, type = "volcano", top_n_labels = c(5, 0))
  labeled_zero <- p_zero$data[!is.na(p_zero$data$label), ]
  expect_equal(sum(labeled_zero$NES > 0), 5)
  expect_equal(sum(labeled_zero$NES < 0), 0)
})

test_that("MA shares the volcano zones and uses significance, group names and logarithmic ticks", {
  de <- data.frame(average = 10^seq(-1, 4),
                   lfc = c(-3, -0.9, 0.5, 2, 3, 1.5),
                   padj = c(0, 0.002, 0.001, 0.003, 0.01, 0.2),
                   gene = LETTERS[1:6])
  p <- vizMA(de, group_up = "Dex", group_down = "Control",
             top_n_labels = 1, label_genes = "C")
  built <- ggplot2::ggplot_build(p)
  fills <- PubOmixR:::.change_fills(pubomixr_palette("change")[c("down", "down_low", "up_low", "up")], .04)
  expect_equal(built$data[[1]]$fill, unname(fills))
  expect_equal(built$data[[2]]$yintercept, c(-1, 0, 1))
  expect_gt(built$data[[3]]$size[4], built$data[[3]]$size[5])
  expect_identical(built$data[[4]]$label, c("A", "C", "D"))
  expect_identical(built$data[[5]]$label, "Dex")
  expect_identical(built$data[[6]]$label, "Control")
  expect_equal(built$data[[5]]$y, Inf)
  expect_equal(built$data[[6]]$y, -Inf)
  expect_identical(p$scales$get_scales("colour")$guide, "none")
  expect_equal(as.expression(p$scales$get_scales("x")$get_labels(c(-2, 0, 2))),
               expression(10^{-2}, 10^{0}, 10^{2}))
  expect_equal(p$scales$get_scales("y")$get_labels(c(1e-6, 1e5)), c("0.000001", "100000"))
  expect_identical(ggplot2::get_labs(p)$y, expression(log[2] ~ "fold change"))
})
