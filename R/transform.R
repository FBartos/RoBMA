.effect_transform <- function(x, measure, output_measure = NULL, transform = NULL,
                              derivative = FALSE) {
  key <- function(value, default, argument) {
    if (is.null(value)) return(default)
    if (!is.character(value) || length(value) != 1L || is.na(value) || !nzchar(value)) {
      .invalid(paste("Supply one name for", argument))
    }
    toupper(value)
  }
  to <- key(output_measure, measure, "output_measure")
  link <- key(transform, "IDENTITY", "transform")
  slope <- if (derivative) 1 + x * 0
  if (!identical(measure, to)) {
    allowed <- c("SMD", "ZCOR", "COR", "OR")
    if (!measure %in% allowed || !to %in% allowed) .invalid("These measures cannot be converted.")
    if (measure == "COR" && any(!is.finite(x) | abs(x) >= 1)) {
      .invalid("A converted correlation must lie strictly inside (-1, 1).")
    }
    # Fisher z parametrizes all four scales. The derivative ratio gives
    # d(output)/d(input), so the density divides by this same ratio.
    z <- switch(measure, SMD = asinh(x / 2), OR = asinh(x * sqrt(3) / (2 * pi)),
                ZCOR = x, COR = atanh(x))
    if (derivative) {
      rate <- function(unit) {
        switch(unit, COR = 1 / cosh(z)^2, ZCOR = 1,
               SMD = 2 * cosh(z), OR = (2 * pi / sqrt(3)) * cosh(z))
      }
      slope <- rate(to) / rate(measure)
    }
    x <- switch(to, COR = tanh(z), ZCOR = z, SMD = 2 * sinh(z), OR = 2 * sinh(z) * pi / sqrt(3))
  }
  if (link == "LOG" && to == "sd") {
    if (any(x <= 0)) .invalid("Taking a logarithm requires positive heterogeneity.")
    if (derivative) slope <- slope / x
    x <- log(x)
  } else if (link != "IDENTITY") {
    if (link != "EXP" || !to %in% c("OR", "HR", "RR", "IRR", "log_sd_ratio")) {
      .invalid("Use EXP only for a log-ratio measure.")
    }
    x <- exp(x)
    if (any(x == 0)) .invalid("The positive ratio underflows at this value.")
    if (derivative) slope <- slope * x
  }
  if (any(!is.finite(x))) .invalid("The converted effect is outside the available range.")
  if (!derivative) return(x)
  if (any(!is.finite(slope) | slope <= 0)) .invalid("The density Jacobian cannot be resolved.")
  list(value = x, derivative = slope)
}
