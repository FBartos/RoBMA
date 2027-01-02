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
  if (to == measure && .normalize_effect_transform(transform) == "IDENTITY") return(title)
  paste0(title, " (", .effect_label(measure, output_measure, transform), ")")
}

.effect_label <- function(measure, output_measure = NULL, transform = NULL) {
  to <- if (is.null(output_measure)) measure else .normalize_effect_measure(output_measure)
  if (.normalize_effect_transform(transform) == "EXP") {
    switch(to, OR = "odds ratio", RR = "risk ratio", HR = "hazard ratio", IRR = "incidence rate ratio")
  } else {
    switch(to, SMD = "standardized mean difference", COR = "correlation", ZCOR = "Fisher's z",
           OR = "log odds ratio", RR = "log risk ratio", HR = "log hazard ratio",
           IRR = "log incidence rate ratio", RD = "risk difference", GEN = "effect size")
  }
}

# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Effect measures and their density Jacobians
#'
#' Converts a location draw or a point on a density curve to display units.
#'
#' @section Model and estimand of the displayed effect:
#' For a prior or posterior draw \eqn{X}, display \eqn{Y=g(X)}.
#' The conversion convention relates the standardized difference \eqn{d},
#' correlation \eqn{r}, Fisher value \eqn{z} and log odds ratio \eqn{\ell} by
#' \deqn{r=\frac{d}{\sqrt{d^2+4}},\qquad z=\operatorname{atanh}(r),\qquad \ell=\frac{\pi}{\sqrt{3}}d.}
#' These are fixed display conversions. They use no study-specific group sizes.
#' For a log ratio, `EXP` displays the ratio. For a positive scale, `LOG`
#' displays its natural logarithm. The fitted law stays in its original units.
#'
#' @section Derivation:
#' 1. Substitute \eqn{r=\tanh z} into \eqn{d=2r/\sqrt{1-r^2}}. Since
#'    \eqn{1-\tanh^2 z=1/\cosh^2 z}, the four coordinates and their
#'    derivatives with respect to \eqn{z} are
#' \deqn{h(z)=(2\sinh z,\tanh z,z,2\pi\sinh z/\sqrt{3}),}
#' \deqn{h'(z)=(2\cosh z,1/\cosh^2 z,1,2\pi\cosh z/\sqrt{3}).}
#' 2. Invert the source coordinate to get `z` from `x`. For SMD and OR
#'    use \eqn{\operatorname{asinh}(x/2)} and
#'    \eqn{\operatorname{asinh}(x\sqrt{3}/(2\pi))}, respectively.
#'    A converted correlation must satisfy \eqn{|x|<1}. With `measure`
#'    indexed by \eqn{i} and `to` by \eqn{j}, set \eqn{u=h_j(z)}.
#'    The ratio of `rate` values gives \eqn{du/dx=h'_j(z)/h'_i(z)}.
#'    Without conversion, \eqn{u=x} and the derivative is one.
#' 3. Multiply `slope` by \eqn{\exp u} for `EXP` on log OR, RR, HR,
#'    IRR or an internal log SD ratio, or by \eqn{1/u} for `LOG`.
#'    Each map is increasing, so differentiating
#'    \eqn{F_Y(g(x))=F_X(x)} gives
#' \deqn{f_Y(g(x))=f_X(x)/g'(x),\qquad P(Y=g(x))=P(X=x).}
#'
#' @section What must not change:
#' Return the forward derivative. Divide continuous heights by it once.
#' Move atoms without rescaling their probabilities. For plot limits,
#' `.invert_display_xlim()` undoes the link first and swaps the coordinates.
#' Its endpoint offsets and `.safe_transform_source_bounds()` only select
#' a plotting range for `.prior_cover_range()`.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' * `maths/checks/effect-transform.wl`
#' * `tests/testthat/test-maths-marginal-means.R`
#' * `tests/testthat/test-density.R`
#' @noRd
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

.invert_display_xlim <- function(xlim, measure, output_measure = NULL, transform = NULL, log_sd = FALSE) {
  if (is.null(xlim) || !is.numeric(xlim) || length(xlim) != 2L || any(!is.finite(xlim))) return(NULL)
  xr <- sort(as.numeric(xlim))
  if (xr[1L] >= xr[2L]) return(NULL)
  to <- tryCatch(
    if (is.null(output_measure)) measure else .normalize_effect_measure(output_measure),
    error = function(e) NULL
  )
  link <- tryCatch(.normalize_effect_transform(transform), error = function(e) NULL)
  if (is.null(to) || is.null(link)) return(NULL)
  vals <- xr
  if (log_sd && link == "LOG") {
    vals <- exp(vals)
  } else if (link == "EXP") {
    if (vals[2L] <= 0) return(NULL)
    eps <- min(1e-3, max(1e-6 * vals[2L], 1e-8))
    vals <- c(if (vals[1L] <= 0) eps else vals[1L], vals[2L])
    vals <- log(vals)
  }
  if (!identical(measure, to)) {
    allowed <- c("SMD", "ZCOR", "COR", "OR")
    if (!measure %in% allowed || !to %in% allowed) return(NULL)
    if (to == "COR") {
      if (vals[2L] <= -1 || vals[1L] >= 1) return(NULL)
      eps_cor <- 1e-6
      lo_c <- if (vals[1L] <= -1) -1 + eps_cor else vals[1L]
      hi_c <- if (vals[2L] >=  1)  1 - eps_cor else vals[2L]
      if (lo_c >= hi_c) return(NULL)
      vals <- c(lo_c, hi_c)
    }
    z <- switch(to, SMD = asinh(vals / 2), OR = asinh(vals * sqrt(3) / (2 * pi)),
                ZCOR = vals, COR = atanh(vals))
    vals <- switch(measure, COR = tanh(z), ZCOR = z, SMD = 2 * sinh(z), OR = 2 * sinh(z) * pi / sqrt(3))
  }
  vals <- sort(vals[is.finite(vals)])
  if (length(vals) == 2L && vals[1L] < vals[2L]) vals else NULL
}

.safe_transform_source_bounds <- function(measure, output_measure = NULL, transform = NULL, log_sd = FALSE) {
  to <- tryCatch(
    if (is.null(output_measure)) measure else .normalize_effect_measure(output_measure),
    error = function(e) NULL
  )
  link <- tryCatch(.normalize_effect_transform(transform), error = function(e) NULL)
  if (is.null(to) || is.null(link)) return(NULL)
  if (isTRUE(log_sd) && link == "LOG") return(NULL)
  lo <- -Inf
  hi <- Inf
  if (link == "EXP") {
    max_log <- 650
    if (identical(measure, to)) {
      lo <- -max_log
      hi <- max_log
    } else if (to == "OR") {
      z_lim <- asinh(max_log * sqrt(3) / (2 * pi))
      lim <- switch(measure,
        ZCOR = z_lim,
        SMD  = 2 * sinh(z_lim),
        COR  = tanh(z_lim),
        Inf
      )
      lo <- -lim
      hi <- lim
    }
  }
  if (!identical(measure, to) && identical(measure, "COR")) {
    lo <- max(lo, -1 + 1e-6)
    hi <- min(hi,  1 - 1e-6)
  }
  if (is.finite(lo) || is.finite(hi)) c(lo, hi) else NULL
}

.prior_cover_range <- function(measure, output_measure = NULL, transform = NULL,
                               log_sd = FALSE, post_xs = numeric(0), post_qs = numeric(0),
                               prior_xlim = NULL, standalone_overlay = FALSE) {
  to <- tryCatch(
    if (is.null(output_measure)) measure else .normalize_effect_measure(output_measure),
    error = function(e) measure
  )
  link <- tryCatch(.normalize_effect_transform(transform), error = function(e) "IDENTITY")
  has_display_transform <- !identical(to, measure) || !identical(link, "IDENTITY") || isTRUE(log_sd)
  safe_bounds <- if (has_display_transform) {
    .safe_transform_source_bounds(measure, output_measure, transform, log_sd = log_sd)
  } else NULL
  src_xlim <- if (!is.null(prior_xlim)) {
    .invert_display_xlim(prior_xlim, measure, output_measure, transform, log_sd = log_sd)
  } else NULL
  extra_focus <- NULL
  extra_cov <- numeric(0)
  if (isTRUE(standalone_overlay) && is.null(src_xlim)) {
    if (identical(to, "COR") && !identical(measure, "COR") && identical(link, "IDENTITY")) {
      extra_cov <- .invert_display_xlim(c(-1, 1), measure, output_measure, transform, log_sd = FALSE)
    } else if (isTRUE(log_sd) && identical(link, "LOG")) {
      extra_focus <- exp(c(-10, 0))
    }
  }
  cov_xs <- c(post_xs, src_xlim, extra_cov)
  cov_xs <- cov_xs[is.finite(cov_xs)]
  post_cov <- if (length(cov_xs) && length(post_qs)) {
    c(range(cov_xs), range(c(post_qs, src_xlim, extra_cov)))
  } else if (length(cov_xs)) {
    range(cov_xs)
  } else if (has_display_transform || !is.null(safe_bounds) || !is.null(extra_focus)) {
    numeric(0)
  } else NULL
  if (!is.null(post_cov)) {
    if (!is.null(safe_bounds)) attr(post_cov, "safe_bounds") <- safe_bounds
    if (!is.null(src_xlim)) {
      attr(post_cov, "focus_xlim") <- src_xlim
      attr(post_cov, "focus_log") <- isTRUE(log_sd)
    } else if (!is.null(extra_focus)) {
      attr(post_cov, "focus_xlim") <- extra_focus
      attr(post_cov, "focus_log") <- TRUE
    }
    if (has_display_transform) {
      attr(post_cov, "target_transform") <- list(
        source = measure, to = to, link = link, log_sd = isTRUE(log_sd)
      )
    }
  }
  post_cov
}
