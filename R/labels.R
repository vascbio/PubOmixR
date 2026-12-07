# Labels for log-scaled colour bars and size legends that never repeat.

# The ticks of a colour bar on a log scale between `limits`: the powers of
# ten inside when two or more are (at most six), else steps of 1, 2, 3, 5
# and 7 times a power of ten, else ordinary steps; never two the same.
.log_breaks <- function(limits) {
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
    exponents <- seq(last, first, by = -ceiling((last - first + 1) / 6))
    return(sort(10^exponents))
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
  sort(breaks)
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
