# The ridge plot's names stand beside its panel as the axis's labels, so a
# long one is never cut off at the figure's edge nor drawn over a ridge
# (0.3.4). Before, they sat inside the panel by the zero line, and the
# start of a long one ran out of the panel's left edge.

.long_name <- "Negative regulation of viral genome replication and of the primary alcohol metabolic process"

test_that("the ridge plot names every set whole, beside its panel, at any width", {
  skip_if_not_installed("ggridges")
  gsea <- .gsea_human()
  gsea$result$term_name[1L] <- .long_name
  # MSigDB's names have underscores, no spaces: they wrap there.
  gsea$result$term_name[2L] <- "Hallmark_epithelial_mesenchymal_transition_and_cholesterol_homeostasis"
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off(), add = TRUE)
  # Wraps for widths from a single column to the Guide's 8 inches.
  for (case in list(c(width = 8, wrap = 40), c(width = 5, wrap = 24), c(width = 3.5, wrap = 12))) {
    plot <- suppressMessages(vizEnrichment(gsea, type = "ridge", label_wrap = case[["wrap"]]))
    # No name drawn inside the panel.
    expect_false(any(vapply(plot$layers, function(l) inherits(l$geom, "GeomText"), TRUE)))
    # The long name whole among the axis's labels, wrapped.
    labels <- ggplot2::ggplot_build(plot)$layout$panel_params[[1L]]$y$get_labels()
    whole <- gsub("\\n", " ", labels)
    expect_true(.long_name %in% whole, info = paste(case[["width"]], "in"))
    lines <- unlist(strsplit(labels[whole == .long_name], "\\n"))
    expect_true(length(lines) >= 2L && all(nchar(lines) <= case[["wrap"]] + 15L))
    underscored <- unname(labels[startsWith(gsub("\\n", "", labels), "Hallmark_epithelial")])
    expect_identical(gsub("\\n", "", underscored), "Hallmark_epithelial_mesenchymal_transition_and_cholesterol_homeostasis")
    expect_true(all(nchar(unlist(strsplit(underscored, "\\n"))) <= case[["wrap"]] + 1L))
    # At that width the names, the legend and a panel all fit: the columns
    # beside the panel leave it half an inch or more.
    grDevices::pdf(NULL, width = case[["width"]], height = 6)
    grob <- ggplot2::ggplotGrob(plot)
    panel <- grob$layout[grob$layout$name == "panel", ]
    beside <- setdiff(seq_along(grob$widths), panel$l:panel$r)
    room <- case[["width"]] * 72 - sum(grid::convertWidth(grob$widths[beside], "pt", valueOnly = TRUE))
    grDevices::dev.off()
    expect_true(room >= 36, info = sprintf("%g in: %.0f pt for the panel", case[["width"]], room))
  }
})
