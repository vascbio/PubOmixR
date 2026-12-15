# Labels for log-scaled colour bars and size legends that never repeat.

# The ticks of a colour bar on a log scale between `limits`: the powers of
# ten inside when two or more are (at most six), else steps of 1, 2, 3, 5
# and 7 times a power of ten, else ordinary steps; never two the same.
# With `gap` (a share of the bar), only as many as keep each pair of
# neighbours at least that far apart (see .thin_breaks).
.log_breaks <- function(limits, gap = 0) {
  limits <- limits[is.finite(limits) & limits > 0]
  if (!length(limits)) {
    return(numeric())
  }
  lo <- min(limits)
  hi <- max(limits)
  if (lo == hi) {
    return(lo)
  }
  inside <- function(x) unique(x[x >= lo * (1 - 1e-9) & x <= hi * (1 + 1e-9)])
  first <- ceiling(log10(lo) - 1e-9)
  last <- floor(log10(hi) + 1e-9)
  if (last - first >= 1) {
    # Every power inside, or every second, third...: at most six, and with
    # `gap` the smallest step that keeps them that far apart.
    step <- ceiling((last - first + 1) / 6)
    if (gap > 0) step <- max(step, ceiling(gap * (log10(hi) - log10(lo)) - 1e-9))
    exponents <- seq(last, first, by = -step)
    return(.thin_breaks(sort(10^exponents), lo, hi, gap))
  }
  powers <- 10^seq(floor(log10(lo)) - 1, ceiling(log10(hi)) + 1)
  breaks <- inside(sort(as.vector(outer(c(1, 2, 3, 5, 7), powers))))
  if (length(breaks) > 6) {
    breaks <- inside(sort(as.vector(outer(c(1, 2, 5), powers))))
  }
  if (length(breaks) < 2) {
    breaks <- inside(pretty(c(lo, hi), n = 3))
  }
  if (length(breaks) < 2) {
    breaks <- c(lo, hi)
  }
  .thin_breaks(sort(breaks), lo, hi, gap)
}

# Of `breaks` on a log scale from `lo` to `hi`, as many as keep every two
# neighbours at least `gap` of the bar apart, so their labels never touch:
# the powers of ten first (every one that fits, else every second or
# third, the largest kept), then the others, roundest first (5, 2, 3 and
# 7 times a power of ten). None is added, except when only one fits:
# then the roundest step of 1, 2, 3, 5 or 7 that fits beside it, or else
# the end of the bar farther from it, so a bar has two labels.
.thin_breaks <- function(breaks, lo, hi, gap) {
  span <- log10(hi) - log10(lo)
  if (gap <= 0 || !length(breaks) || !is.finite(span) || span <= 0) {
    return(breaks)
  }
  position <- function(x) (log10(x) - log10(lo)) / span
  mantissa <- function(x) round(x / 10^floor(log10(x) + 1e-9), 6)
  at <- position(breaks)
  apart <- function(x, kept) !length(kept) || all(abs(position(x) - position(kept)) >= gap - 1e-9)
  m <- mantissa(breaks)
  powers <- rev(which(m == 1))
  kept <- integer()
  if (length(powers)) {
    for (step in seq_along(powers)) {
      kept <- powers[seq(1L, length(powers), by = step)]
      if (length(kept) < 2L || all(abs(diff(at[kept])) >= gap - 1e-9)) break
    }
  }
  others <- setdiff(seq_along(breaks), kept)
  roundness <- match(m[others], c(5, 2, 3, 7))
  for (i in others[order(is.na(roundness), roundness, -abs(at[others] - 0.5))]) {
    if (apart(breaks[i], breaks[kept])) kept <- c(kept, i)
  }
  out <- sort(breaks[kept])
  if (length(out) == 1L) {
    decades <- 10^seq(floor(log10(lo)) - 1, ceiling(log10(hi)) + 1)
    steps <- as.vector(outer(c(5, 2, 3, 7, 1), decades))
    steps <- steps[steps >= lo * (1 - 1e-9) & steps <= hi * (1 + 1e-9)]
    steps <- steps[order(match(mantissa(steps), c(5, 2, 3, 7, 1)))]
    for (x in c(steps, if (position(out) >= 0.5) lo else hi)) {
      if (apart(x, out)) {
        out <- sort(c(out, x))
        break
      }
    }
  }
  out
}

# The share of a colour bar two tick labels need between them at a
# figure's text size: legends write at 0.8 of `base_size`, and a label
# 1.6 times that tall clears its neighbours, superscript and all, on
# ggplot2's bar of five legend keys (5 x 1.2 lines of 14.45 points).
.bar_gap <- function(base_size = 13) {
  1.6 * 0.8 * base_size / (5 * 1.2 * 14.454)
}

# A colour bar's breaks function at a figure's text size.
.bar_breaks <- function(base_size = 13) {
  gap <- .bar_gap(base_size)
  function(limits) .log_breaks(limits, gap = gap)
}

# Labels for such ticks as plotmath: 10^e, or m x 10^e with as many digits
# as keep every label apart.
.sci_label_expr <- function(x) {
  ok <- is.finite(x) & x > 0
  text <- rep("NA", length(x))
  if (any(ok)) {
    for (digits in seq_len(15L)) {
      value <- signif(x[ok], digits)
      e <- floor(log10(value) + 1e-9)
      m <- signif(value / 10^e, digits)
      over <- m >= 10
      m[over] <- m[over] / 10
      e[over] <- e[over] + 1
      label <- ifelse(m == 1, paste0("10^{", e, "}"), paste0(m, " %*% 10^{", e, "}"))
      if (!anyDuplicated(label)) {
        break
      }
    }
    text[ok] <- label
  }
  parse(text = text)
}

# Keys for a size legend on log10(count + 1) between `limits` (in logs):
# counts as .log_breaks picks them; a mean of 0 starts them at 1, or at a
# tenth of the largest when that is under 1.
.count_breaks <- function(limits) {
  counts <- 10^limits[is.finite(limits)] - 1
  if (!length(counts) || max(counts) <= 0) {
    return(numeric())
  }
  high <- max(counts)
  low <- if (min(counts) > 0) min(counts) else min(1, high / 10)
  log10(.log_breaks(c(low, high)) + 1)
}

# Their labels: the counts with thousands marked, as many digits as keep
# every label apart.
.count_labels <- function(x) {
  counts <- 10^x - 1
  out <- character(length(counts))
  ok <- is.finite(counts)
  if (any(ok)) {
    for (digits in seq_len(15L)) {
      label <- format(signif(counts[ok], digits), big.mark = ",", scientific = FALSE,
                      trim = TRUE, drop0trailing = TRUE)
      if (!anyDuplicated(label)) {
        break
      }
    }
    out[ok] <- label
  }
  out
}

.decimal_labels <- function(x) {
  format(x, scientific = FALSE, trim = TRUE, drop0trailing = TRUE)
}

.change_fills <- function(colours, alpha) {
  vapply(colours, grDevices::adjustcolor, character(1), alpha.f = alpha)
}

.darken_change <- function(colour) {
  rgb <- grDevices::col2rgb(colour) * 0.7
  grDevices::rgb(rgb[1L, ], rgb[2L, ], rgb[3L, ], maxColorValue = 255)
}
