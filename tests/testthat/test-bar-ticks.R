# A colour bar's tick labels never touch (0.3.4): neighbouring ticks stay
# at least .bar_gap(base_size) of the bar apart, the powers of ten that fit
# are still marked, and a bar keeps two labels.

.labels_of <- function(breaks) {
  vapply(PubOmixR:::.sci_label_expr(breaks),
         function(e) gsub("[[:space:]]+", "", paste(deparse(e), collapse = "")), "")
}

# 0.3.3's rule, which the size legend's keys keep.
.old_log_breaks <- function(limits) {
  limits <- limits[is.finite(limits) & limits > 0]
  if (!length(limits)) return(numeric())
  lo <- min(limits)
  hi <- max(limits)
  if (lo == hi) return(lo)
  inside <- function(x) unique(x[x >= lo * (1 - 1e-9) & x <= hi * (1 + 1e-9)])
  first <- ceiling(log10(lo) - 1e-9)
  last <- floor(log10(hi) + 1e-9)
  if (last - first >= 1) {
    exponents <- seq(last, first, by = -ceiling((last - first + 1) / 6))
    return(sort(10^exponents))
  }
  powers <- 10^seq(floor(log10(lo)) - 1, ceiling(log10(hi)) + 1)
  breaks <- inside(sort(as.vector(outer(c(1, 2, 3, 5, 7), powers))))
  if (length(breaks) > 6) breaks <- inside(sort(as.vector(outer(c(1, 2, 5), powers))))
  if (length(breaks) < 2) breaks <- inside(pretty(c(lo, hi), n = 3))
  if (length(breaks) < 2) breaks <- c(lo, hi)
  sort(breaks)
}

test_that("a colour bar's ticks keep their labels apart, over many ranges and text sizes", {
  set.seed(934)
  broken <- character()
  for (i in seq_len(5000L)) {
    lo <- 10^stats::runif(1L, -300, 0)
    hi <- min(1, lo * 10^stats::runif(1L, 0, 14))
    base <- stats::runif(1L, 8, 30)
    gap <- PubOmixR:::.bar_gap(base)
    breaks <- PubOmixR:::.bar_breaks(base)(c(lo, hi))
    span <- log10(hi) - log10(lo)
    at <- if (span > 0) (log10(breaks) - log10(lo)) / span else 0
    # The powers of ten inside: all marked when they fit, one at least.
    powers <- 10^seq(ceiling(log10(lo) - 1e-9), floor(log10(hi) + 1e-9))
    powers <- powers[powers >= lo * (1 - 1e-9) & powers <= hi * (1 + 1e-9)]
    marked <- vapply(powers, function(p) any(abs(breaks / p - 1) < 1e-9), TRUE)
    fits <- length(powers) >= 2L && length(powers) <= 6L && span > 0 && 1 / span >= gap - 1e-9
    # As many powers as fit: the step between those marked is 1, or one
    # less would put them under `gap` apart or make more than six labels.
    step_ok <- TRUE
    if (length(powers) >= 2L && span > 0) {
      e <- round(log10(powers[marked]))
      n <- length(powers)
      step <- if (length(e) >= 2L) min(diff(e)) else n
      smaller <- step - 1L
      step_ok <- step == 1L || (smaller / span < gap - 1e-9) || (floor((n - 1) / smaller) + 1 > 6)
    }
    ok <- all(breaks >= lo * (1 - 1e-9) & breaks <= hi * (1 + 1e-9)) &&
      !anyDuplicated(.labels_of(breaks)) &&
      (span <= 0 || (length(breaks) >= 2L && all(diff(at) >= gap - 1e-9))) &&
      (!length(powers) || any(marked)) && (!fits || all(marked)) && step_ok
    if (!ok) {
      broken <- c(broken, sprintf("lo %g, hi %g, base %.1f: %s", lo, hi, base,
                                  paste(signif(breaks, 3), collapse = " ")))
    }
  }
  expect_identical(utils::head(broken, 5L), character())
  # Round 5's GO dot plot, its right panel: 2, 5, 10 and 20 x 10^-5, none
  # touching; before, 2, 3, 5 and 7 x 10^-5, 10^-4 and 2 x 10^-4.
  expect_equal(PubOmixR:::.bar_breaks(13)(c(1.5e-5, 2.3e-4)), c(2e-5, 5e-5, 1e-4, 2e-4))
  # Round 6's GSEA bar, sixteen powers of ten: every fourth fits at 13
  # points (before, every sixth: 10^-5, 10^-11, 10^-17).
  expect_equal(PubOmixR:::.bar_breaks(13)(c(10^-20.6, 10^-4.6)), 10^-c(17, 13, 9, 5))
  # Larger text, fewer ticks; 10^-4 still marked.
  big <- PubOmixR:::.bar_breaks(24)(c(1.5e-5, 2.3e-4))
  expect_true(length(big) >= 2L && length(big) < 4L && 1e-4 %in% big)
})

test_that("the size legend's keys keep the old rule", {
  set.seed(911)
  differ <- 0L
  for (i in seq_len(2000L)) {
    lo <- 10^stats::runif(1L, -6, 6)
    limits <- c(lo, lo * 10^stats::runif(1L, 0, 8))
    if (!identical(PubOmixR:::.log_breaks(limits), .old_log_breaks(limits))) differ <- differ + 1L
  }
  expect_identical(differ, 0L)
})

# The bar of a drawn figure, in points, and its legend text's size.
.bar_of <- function(plot) {
  find <- function(g) {
    if (!inherits(g, "gtable")) return(NULL)
    hit <- which(g$layout$name == "bar")
    if (length(hit)) {
      row <- g$layout[hit[1L], ]
      return(sum(grid::convertHeight(g$heights[row$t:row$b], "pt", valueOnly = TRUE)))
    }
    for (child in g$grobs) {
      found <- find(child)
      if (!is.null(found)) return(found)
    }
    NULL
  }
  grob <- ggplot2::ggplotGrob(plot)
  boxes <- grob$grobs[grepl("guide-box", grob$layout$name)]
  length <- unlist(lapply(boxes, find))[1L]
  size <- ggplot2::calc_element("legend.text", ggplot2::complete_theme(plot$theme))$size
  list(length = length, size = size)
}

test_that("drawn colour bars keep 1.5 text heights between tick labels", {
  skip_if_not_installed("patchwork")
  skip_if_not_installed("ggridges")
  grDevices::pdf(NULL, width = 14, height = 7)
  on.exit(grDevices::dev.off(), add = TRUE)
  check <- function(plot, what) {
    scales <- ggplot2::ggplot_build(plot)$plot$scales
    checked <- 0L
    for (aesthetic in c("colour", "fill")) {
      scale <- scales$get_scales(aesthetic)
      if (is.null(scale) || !identical(scale$get_transformation()$name, "log-10")) next
      limits <- scale$get_limits()
      at <- scale$get_breaks()
      at <- sort(at[is.finite(at)])
      bar <- .bar_of(plot)
      apart <- diff((at - limits[1L]) / diff(limits)) * bar$length
      expect_true(length(at) >= 2L, info = what)
      expect_true(all(apart >= 1.5 * bar$size), info = paste(what, paste(round(apart, 1), collapse = " ")))
      checked <- checked + 1L
    }
    expect_true(checked >= 1L, info = what)
  }
  ora <- function(p) data.frame(term_name = paste("Term", seq_along(p)), p.adjust = p, pvalue = p / 10,
                               GeneRatio = paste0(seq_along(p) + 5, "/120"), Count = seq_along(p) + 5)
  for (base in c(10, 13, 18, 24)) {
    for (range in list(c(7.4, 6.2), c(4.82, 3.64), c(9, 2.1), c(2.6, 2.05))) {
      res <- list(up = ora(10^-seq(range[1L], range[2L], length.out = 8)),
                  down = ora(10^-seq(range[1L], range[2L], length.out = 8)))
      p <- suppressMessages(vizEnrichment(res, type = "dot", base_size = base))
      check(p[[1L]], sprintf("dot plot at %d points, 10^-%g to 10^-%g", base, range[1L], range[2L]))
    }
  }
  gsea <- .gsea_human()
  gsea$result$padj <- 10^-seq(4.82, 3.64, length.out = nrow(gsea$result))
  for (type in c("bar", "ridge")) {
    check(suppressMessages(vizEnrichment(gsea, type = type)), paste("GSEA", type))
  }
})
