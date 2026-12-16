#' PubOmixR theme for ggplot2
#'
#' A classic plot with black axis labels, a thin black frame, no grid,
#' a centred title and the legend below the panel.
#'
#' @param base_size Base text size in points, including axis tick labels.
#' @param base_family Font family. The default uses the graphics device's font.
#' @return A complete ggplot2 theme.
#' @examples
#' ggplot2::ggplot(iris, ggplot2::aes(Petal.Length, Petal.Width)) +
#'   ggplot2::geom_point() + theme_pubomixr()
#' @export
theme_pubomixr <- function(base_size = 13, base_family = "") {
  .pubomixr_theme(base_size = base_size, base_family = base_family)
}

# How many times larger than the default 13 points the text of a figure is.
.text_scale <- function(base_size) {
  if (!is.numeric(base_size) || length(base_size) != 1L || !is.finite(base_size) ||
      base_size <= 0) {
    stop("'base_size' must be a positive number.", call. = FALSE)
  }
  base_size / 13
}

# Group names use the plot title's size in points.
.group_title_size <- function(base_size) 1.2 * base_size

.pubomixr_theme <- function(base_size = 13, base_family = "", border_width = 0.2,
                            full_border = TRUE, legend_position = "bottom") {
  line <- ggplot2::element_line(colour = "black", linewidth = border_width)
  frame <- ggplot2::element_rect(colour = "black", fill = NA, linewidth = border_width)
  ggplot2::theme_classic(base_size = base_size, base_family = base_family) +
    ggplot2::theme(
      plot.title = ggplot2::element_text(hjust = 0.5),
      axis.line = if (full_border) ggplot2::element_blank() else line,
      panel.border = if (full_border) frame else ggplot2::element_blank(),
      axis.text = ggplot2::element_text(size = base_size, colour = "black"),
      axis.ticks = line,
      axis.ticks.length = grid::unit(4, "pt"),
      panel.grid.major = ggplot2::element_blank(),
      panel.grid.minor = ggplot2::element_blank(),
      legend.position = legend_position
    )
}
