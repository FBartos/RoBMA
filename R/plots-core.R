# Numerical preparation. Public methods translate to the same requests used by
# prepare_plot(). The only work left for the renderers is layout and styling.
.forward_metafor <- function(fn, x, ...) {
  if (inherits(x, "rma") && requireNamespace("metafor", quietly = TRUE)) {
    return(do.call(getExportedValue(asNamespace("metafor"), fn),
                   c(list(x), list(...)), envir = asNamespace("metafor")))
  }
  .unsupported(paste0(fn, "() for objects of class '", paste(class(x), collapse = "', '"), "'"))
}

radial <- function(x, ...) UseMethod("radial")
galbraith <- function(x, ...) UseMethod("galbraith")
regplot <- function(x, ...) UseMethod("regplot")
funnel <- function(x, ...) UseMethod("funnel")
bfunnel <- function(x, ...) UseMethod("bfunnel")
as_metafor_forest <- function(x, ...) UseMethod("as_metafor_forest")
radial.default <- function(x, ...) .forward_metafor("radial", x, ...)
galbraith.default <- function(x, ...) .forward_metafor("radial", x, ...)
regplot.default <- function(x, ...) .forward_metafor("regplot", x, ...)
funnel.default <- function(x, ...) {
  if (is.numeric(x) && isNamespaceLoaded("metafor")) {
    return(do.call(getExportedValue(asNamespace("metafor"), "funnel"),
                   c(list(x), list(...)), envir = asNamespace("metafor")))
  }
  .forward_metafor("funnel", x, ...)
}
bfunnel.default <- function(x, ...) .unsupported("A Bayesian funnel for this object")
galbraith.brma <- function(x, ...) radial(x, ...)

.chart_kinds <- c("qqnorm", "radial", "funnel", "bfunnel", "regplot", "forest",
                  "zplot", "zplot_hist", "zplot_lines")

.chart_or <- function(x, default) if (is.null(x)) default else x

.chart_number <- function(value, name, min = -Inf, max = Inf) {
  .plot_require(is.numeric(value) && length(value) == 1L && is.finite(value) &&
                  value >= min && value <= max, paste("Invalid", name))
  value
}

# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Equal-tail interval probabilities
#'
#' @section Model and estimand of central interval coverage:
#' For coverage `level` of \eqn{L} percent, the lower and upper quantile
#' probabilities are \eqn{(100-L)/200} and \eqn{(100+L)/200}.
#'
#' @section Derivation:
#' Split the excluded mass equally between the tails. Evaluating
#' \eqn{1/2\pm L/200} can round the lower probability above an empirical
#' jump, skipping its atom in a forest prediction interval.
#'
#' @section What must not change:
#' At a jump use the first value whose cumulative mass reaches the target.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' * `tests/testthat/test-plots.R` (ordinary study limits)
#' @noRd
.chart_probs <- function(level) {
  .chart_number(level, "confidence level")
  .plot_require(level > 0 && level < 100, "Use a confidence level between 0 and 100.")
  .5 + c(-1, 1) * (level / 200)
}

.chart_range <- function(x, limits = NULL) {
  if (!is.null(limits)) {
    .plot_require(is.numeric(limits) && length(limits) == 2L && all(is.finite(limits)) &&
                    limits[1] != limits[2], "Supply two distinct finite axis limits.")
    return(limits)
  }
  .plot_require(is.numeric(x) && length(x) && all(is.finite(x)), "The displayed values must be finite.")
  range(pretty(range(x)))
}

# Model and estimand in `.chart_hd()`.
.chart_rows <- function(n, max_samples) {
  .plot_require(is.numeric(max_samples) && length(max_samples) == 1L &&
                  !is.na(max_samples) && max_samples >= 1 && max_samples == floor(max_samples),
                "Use a positive integer or Inf for max_samples.")
  if (max_samples >= n) return(seq_len(n))
  if (max_samples == 1L) return(ceiling(n / 2))
  round(seq(1, n, length.out = max_samples))
}

# Model and estimand in `.chart_hd()`.
.chart_hd_weights <- function(n, probs) {
  fractions <- seq.int(0L, n) / n
  matrix(vapply(probs, function(p) {
    diff(stats::pbeta(fractions, (n + 1) * p, (n + 1) * (1 - p)))
  }, numeric(n)), nrow = n)
}

# Model and estimand in `.chart_hd()`.
.chart_hd_vector <- function(y, weights) {
  sorted <- sort(y)
  anchor <- sorted[ceiling(length(sorted) / 2)]
  as.numeric(anchor + crossprod(sorted - anchor, weights))
}

# MODEL AND ESTIMAND: ask the maintainer before changing them, and record the decision in
# BayesToolsVerse (.agents/decisions/). The computation may change if it still returns the
# same quantities.
#' Pointwise posterior bands
#'
#' Computes Harrell-Davis limits for continuous regression and z density curves.
#'
#' @section Model and estimand of curve quantiles:
#' For each grid column let \eqn{x_{(i)}} be the sorted values of a function
#' of \eqn{n} posterior draws. The Harrell-Davis estimate at \eqn{0<p<1}
#' averages the empirical quantile at a random probability
#' \eqn{U\sim\mathrm{Beta}((n+1)p,(n+1)(1-p))}.
#'
#' @section Derivation:
#' 1. With a draw budget, `.chart_rows()` takes evenly spaced rounded
#'    row indices, or the central row for a budget of one.
#' 2. The empirical quantile is \eqn{x_{(i)}} on \eqn{((i-1)/n,i/n]}.
#'    Difference the beta CDF at `fractions` to obtain `weights` \eqn{w_i}.
#' 3. Since \eqn{\sum_i w_i=1}, the weighted quantile equals
#'    \eqn{a+\sum_i w_i(x_{(i)}-a)} for the middle order statistic `anchor`.
#'
#' @section What must not change:
#' Sort each grid column separately. These are pointwise posterior
#' quantiles. Predictive intervals invert a predictive mixture.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' * `tests/testthat/test-plots.R`
#' * `tests/testthat/test-zplot.R`
#'
#' @param x Draw by grid matrix.
#' @param probs Interior probabilities.
#' @return A probability by grid matrix.
#' @noRd
.chart_hd <- function(x, probs) {
  n <- nrow(x)
  .plot_require(n > 0 && ncol(x) > 0 && all(is.finite(x)), "Nonfinite or missing posterior band.")
  w <- .chart_hd_weights(n, probs)
  matrix(vapply(seq_len(ncol(x)), function(j) {
    .chart_hd_vector(x[, j], w)
  }, numeric(length(probs))), nrow = length(probs))
}

.chart_styles <- c("col", "color", "colour", "pch", "shape", "bg", "fill", "cex", "size",
                   "las", "bty", "main", "lwd", "linewidth", "lty", "linetype", "alpha", "shade",
                   "colref", "back", "col.line", "col.refline", "col.envelope", "lcol", "col.ci",
                   "col.pi", "col.si", "alpha.ci", "alpha.pi", "alpha.si", "jitter", "box.width",
                   "cex.axis", "cex.lab", "cex.main", "theme", .robma_base_plot_params)

.chart_live <- function(object, kind, matched, frame, dots) {
  names <- setdiff(names(as.list(matched)[-1L]), c("x", "y", "plot_type", "...", "as_data"))
  supplied <- mget(names, envir = frame, inherits = FALSE)
  data_only <- if ("as_data" %in% names(as.list(matched))) frame$as_data else dots$as_data
  if (is.null(data_only)) data_only <- FALSE
  .plot_flag(data_only, "as_data")
  dots$as_data <- NULL
  plot_type <- frame$plot_type
  .plot_choice(plot_type, c("base","ggplot"), "plot_type")
  style <- dots[intersect(names(dots), .chart_styles)]
  other <- dots[setdiff(names(dots), .chart_styles)]
  if (length(dots) && (is.null(names(dots)) || any(!nzchar(names(dots))) || anyDuplicated(names(dots)))) {
    .plot_error("Supply each plotting argument once by name.")
  }
  panel <- do.call(prepare_plot, c(list(object, kind), supplied, other), quote = TRUE)
  if (data_only) return(panel$payload)
  do.call(draw_plot, c(list(panel, plot_type), style), quote = TRUE)
}

.chart_prepare <- function(object, kind, parameter, dots) {
  .plot_require(is.null(parameter), "Use the plot family's own selector instead of parameter.")
  compute <- switch(kind,
    qqnorm = .chart_qq, radial = .chart_radial,
    funnel = , bfunnel = .chart_funnel, regplot = .chart_regplot,
    forest = .chart_forest, zplot = .chart_zplot, zplot_hist = .chart_hist,
    zplot_lines = .chart_zlines)
  if (length(dots) && (is.null(names(dots)) || anyDuplicated(names(dots)) ||
      !all(names(dots) %in% setdiff(names(formals(compute)), c("object", "predictive"))))) {
    .plot_error(paste("Unsupported or duplicate option for", kind), "RoBMA_unsupported_plot")
  }
  if (kind %in% c("funnel", "bfunnel")) dots$predictive <- kind == "bfunnel"
  do.call(compute, c(list(object), dots), quote = TRUE)
}

.chart_valid <- function(kind, p) {
  .plot_require(!anyDuplicated(names(p)), "Duplicated data fields.")
  if (kind %in% c("zplot", "zplot_hist", "zplot_lines")) return(.validate_zchart(kind, p))
  if (kind == "forest") return(.validate_forest(p))
  tab <- function(x, cols = c("x", "y")) {
    is.data.frame(x) && nrow(x) > 0L && all(cols %in% names(x)) &&
      all(vapply(x[cols], function(z) is.numeric(z) && all(is.finite(z)), logical(1)))
  }
  .plot_require(!is.null(p$xlim), "Missing horizontal limits.")
  .chart_range(NULL, p$xlim)
  if (kind == "radial") {
    .chart_range(NULL, p$zlim)
    .plot_require(all(vapply(p[c("points","band","refline","arc","ci_arc","arc_ticks","ci_ticks")],
                             tab, logical(1), cols = c("x", "z"))) &&
                    tab(p$arc_ticks, c("x_end","z_end")) && tab(p$ci_ticks, c("x_end","z_end")) &&
                    is.character(p$arc_ticks$label) && length(p$aty_labels) == nrow(p$arc_ticks) &&
                    all(p$points$x > 0), "Invalid radial coordinates.")
  } else {
    .chart_range(NULL, p$ylim)
    .plot_require(tab(p$points), "Invalid observed points.")
    if (kind == "qqnorm") {
      .plot_require(identical(p$x, p$points$x) && identical(p$y, p$points$y) &&
                      tab(p$refline) && !anyDuplicated(p$rows) && length(p$rows) == p$K &&
                      all(p$rows %in% seq_len(p$n_rows)), "Invalid ordered quantiles.")
      if (!is.null(p$envelope)) {
        .plot_require(tab(p$envelope, c("x","lower","upper")) && identical(p$envelope$x, p$x) &&
                        all(p$envelope$lower <= p$envelope$upper), "Invalid QQ envelope.")
      }
    } else if (kind == "regplot") {
      grouped <- function(z) {
        all(c("group", "group_id") %in% names(z)) && is.character(z$group) &&
          is.numeric(z$group_id) && all(z$group_id %in% seq_along(p$groups)) &&
          all(z$group == p$groups[z$group_id])
      }
      .plot_require(is.character(p$groups) && !anyNA(p$groups) && !anyDuplicated(p$groups) &&
                    tab(p$points, c("x", "y", "size")) && all(p$points$size >= 0) && grouped(p$points),
                    "Invalid regression point sizes or groups.")
      for (band in c("ci", "pi", "si")) {
        b <- p[[band]]
        if (!is.null(b)) .plot_require(tab(b, c("x","y","lower","upper")) && grouped(b) &&
          all(b$lower <= b$upper), "Invalid regression interval.")
      }
      if (!is.null(p$pred)) .plot_require(tab(p$pred) && grouped(p$pred), "Invalid regression predictions.")
    } else {
      .plot_require(tab(p$funnel) && tab(p$funnel_edge1) && tab(p$funnel_edge2) &&
                      tab(p$refline) && identical(p$funnel_edge1$y, p$funnel_edge2$y) &&
                      all(p$funnel_edge1$x <= p$funnel_edge2$x) &&
                      identical(p$funnel$x, c(rev(p$funnel_edge1$x), p$funnel_edge2$x)) &&
                      identical(p$funnel$y, c(rev(p$funnel_edge1$y), p$funnel_edge2$y)) &&
                      !is.unsorted(p$funnel_edge1$y) && all(p$points$y >= 0),
                    "Invalid funnel contours.")
    }
  }
  invisible(NULL)
}

