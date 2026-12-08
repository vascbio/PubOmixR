.change_colours <- c(up = "#E41A1C", down = "#1F78B4", unchanged = "grey70",
                     up_low = "#FB9A99", down_low = "#A6CEE3")

# The light shade of an up or down colour, for gradients: the package's own
# light shade when the colour is the package's default for that side,
# otherwise the colour mixed with 45% white.
.light_shade <- function(colour, side = c("up", "down")) {
  side <- match.arg(side)
  rgb <- grDevices::col2rgb(colour, alpha = TRUE)[, 1]
  if (all(rgb == grDevices::col2rgb(.change_colours[[side]], alpha = TRUE)[, 1])) {
    return(.change_colours[[paste0(side, "_low")]])
  }
  mixed <- round(rgb[1:3] + 0.45 * (255 - rgb[1:3]))
  grDevices::rgb(mixed[1], mixed[2], mixed[3], maxColorValue = 255)
}

#' PubOmixR colours for groups, changes or a gradient
#'
#' @param type One of `"groups"`, `"change"` or `"continuous"`.
#' @param n Number of group colours. Up to ten groups use the NPG palette
#'   (ggsci's NRC palette), 11 to 20 use D3 category20, and additional groups
#'   use Dark 3.
#'   Only used for `"groups"`.
#' @return A character vector of colours. The change colours are named
#'   `up`, `down`, `unchanged`, `up_low` and `down_low`. The continuous
#'   palette gives five stops from blue through white to red.
#' @examples
#' pubomixr_palette("groups", n = 3)
#' pubomixr_palette("change")[["down"]]
#' grDevices::colorRampPalette(pubomixr_palette("continuous"))(9)
#' @export
pubomixr_palette <- function(type = c("groups", "change", "continuous"), n = 10L) {
  type <- match.arg(type)
  if (type == "change") return(.change_colours)
  if (type == "continuous") {
    return(unname(c(.change_colours[c("down", "down_low")], "white",
                    .change_colours[c("up_low", "up")])))
  }
  if (!is.numeric(n) || length(n) != 1L || !is.finite(n) || n < 0 || n != floor(n)) {
    stop("'n' must be a non-negative whole number.")
  }
  if (n == 0) return(character())
  if (n <= 10) return(ggsci::pal_npg("nrc")(n))
  colours <- ggsci::pal_d3("category20")(min(n, 20))
  if (n > 20) colours <- c(colours, grDevices::hcl.colors(n - 20, "Dark 3"))
  colours
}

#' PubOmixR colour and fill scales for ggplot2
#'
#' Use `"groups"` for categories in scale order. Use `"change"` for named
#' changes: `up`, `down`, `unchanged`, `up_low` and `down_low`. This scale
#' also recognises the package's labels `Up`, `Down`, `Up_High`, `Down_High`,
#' `Up_Low`, `Down_Low` and `NS`. Use `"continuous"` for numeric values.
#'
#' @inheritParams pubomixr_palette
#' @param ... Arguments passed to the ggplot2 scale, such as `name`, `breaks`,
#'   `labels` or `limits`. For a continuous scale, `limits` sets the range
#'   from blue to red with white halfway between.
#' @return A ggplot2 colour or fill scale.
#' @examples
#' p <- ggplot2::ggplot(iris, ggplot2::aes(Petal.Length, Petal.Width, colour = Species))
#' p + ggplot2::geom_point() + scale_colour_pubomixr()
#' p + ggplot2::geom_point() + scale_color_pubomixr()
#' ggplot2::ggplot(iris, ggplot2::aes(Species, fill = Species)) +
#'   ggplot2::geom_bar() + scale_fill_pubomixr()
#' @export
scale_colour_pubomixr <- function(type = c("groups", "change", "continuous"), ...) {
  .pubomixr_scale("colour", match.arg(type), ...)
}

#' @rdname scale_colour_pubomixr
#' @export
scale_color_pubomixr <- scale_colour_pubomixr

#' @rdname scale_colour_pubomixr
#' @export
scale_fill_pubomixr <- function(type = c("groups", "change", "continuous"), ...) {
  .pubomixr_scale("fill", match.arg(type), ...)
}

.pubomixr_scale <- function(aesthetic, type, ..., na.value = "grey50") {
  switch(type,
    groups = ggplot2::discrete_scale(aesthetic, palette = function(n) pubomixr_palette(n = n),
                                     na.value = na.value, ...),
    change = {
      colours <- pubomixr_palette("change")
      aliases <- c(Up = "up", Down = "down", Up_High = "up", Down_High = "down",
                   Up_Low = "up_low", Down_Low = "down_low", NS = "unchanged")
      values <- c(colours, stats::setNames(unname(colours[aliases]), names(aliases)))
      ggplot2::scale_colour_manual(aesthetics = aesthetic, values = values, na.value = na.value, ...)
    },
    continuous = ggplot2::scale_colour_gradientn(aesthetics = aesthetic,
      colours = pubomixr_palette("continuous"), na.value = na.value, ...)
  )
}
