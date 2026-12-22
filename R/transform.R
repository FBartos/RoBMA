# Normalize public output aliases once. The internal SD and log-SD ratio
# scales used for density Jacobians are never input effect measures.
.effect_key <- function(value, argument) {
  if (!is.character(value) || length(value) != 1L || is.na(value) || !nzchar(value)) {
    .invalid(paste("Supply one name for", argument))
  }
  toupper(gsub("[^A-Za-z0-9]", "", value))
}

.normalize_effect_measure <- function(value, argument = "output_measure") {
  key <- .effect_key(value, argument)
  switch(key,
    D = , COHENSD = "SMD", R = , CORRELATION = "COR",
    FISHERSZ = , FISHERZ = , Z = "ZCOR",
    LOGOR = "OR", LOGRR = "RR", LOGHR = "HR", LOGIRR = "IRR", NONE = "GEN",
    if (key %in% c("SMD", "COR", "ZCOR", "OR", "RR", "HR", "IRR", "RD", "GEN")) key else
      .invalid(paste("Unknown effect-size measure in", argument))
  )
}

.normalize_effect_transform <- function(value) {
  if (is.null(value)) return("IDENTITY")
  switch(EXPR = .effect_key(value, "transform"),
    ID = , NONE = , IDENTITY = "IDENTITY", EXP = "EXP", LOG = "LOG",
    .invalid("Unknown effect transformation.")
  )
}

.measure_display_name <- function(measure) {
  if (is.null(measure) || !is.character(measure) || length(measure) != 1L || is.na(measure)) {
    return(NULL)
  }
  switch(measure,
    SMD = "SMD",
    ZCOR = "Fisher's z",
    COR = "correlation",
    RR = "log RR",
    OR = "log OR",
    IRR = "log IRR",
    HR = "log HR",
    RD = "RD",
    NULL
  )
}

# Keep output units in the printed title as well as in transformed draws.
.effect_title <- function(title, measure, output_measure = NULL, transform = NULL) {
  title <- sub(":$", "", title)
  to <- if (is.null(output_measure)) measure else .normalize_effect_measure(output_measure)
  link <- .normalize_effect_transform(transform)
  if (to == measure && link == "IDENTITY") return(title)
  label <- if (link == "EXP") {
    switch(to, OR = "odds ratio", RR = "risk ratio", HR = "hazard ratio", IRR = "incidence rate ratio")
  } else {
    switch(to, SMD = "standardized mean difference", COR = "correlation", ZCOR = "Fisher's z",
           OR = "log odds ratio", RR = "log risk ratio", HR = "log hazard ratio",
           IRR = "log incidence rate ratio", RD = "risk difference", GEN = "effect size")
  }
  paste0(title, " (", label, ")")
}

.effect_transform <- function(x, measure, output_measure = NULL, transform = NULL,
                              derivative = FALSE) {
  to <- if (is.null(output_measure)) measure else .normalize_effect_measure(output_measure)
  link <- .normalize_effect_transform(transform)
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
