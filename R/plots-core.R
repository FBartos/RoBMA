# Numerical preparation. Public methods translate to the same requests used by
# prepare_plot(). The only work left for the renderers is layout and styling.
.forward_metafor <- function(fn, x, ...) {
  if (inherits(x, "rma") && requireNamespace("metafor", quietly = TRUE)) {
    return(do.call(getExportedValue(asNamespace("metafor"), fn),
                   c(list(x), list(...)), envir = asNamespace("metafor")))
  }
  .unsupported(paste0(fn, "() for objects of class '", paste(class(x), collapse = "', '"), "'"))
}

#' @title Radial (Galbraith) plot
#'
#' @description \code{radial.brma} creates a radial (Galbraith) plot for a
#' fitted brma object. The plot displays each retained estimate as a point with
#' precision on the x-axis and the standardized effect size on the z-axis.
#' Without centering, a line from the origin through any point has slope equal
#' to the observed effect size. With centering, slopes are relative to the
#' pooled estimate. An arc on the right side maps standardized values back to
#' the effect size scale.
#'
#' @details Use a fit without moderators, scale predictors or observation
#' weights. Precision is the reciprocal of the square root of the sampling
#' variance plus the squared posterior mean heterogeneity SD. Random slopes can
#' give observation-specific values. The slope of the reference line uses the
#' posterior mean fixed location without a PET or PEESE shift. Centering
#' subtracts that value from every observed estimate before multiplication by
#' precision. The parallel limits use standard normal quantiles at the
#' requested level. `galbraith()` calls `radial()`. Use [prepare_plot()] and
#' [draw_plot()] to save and redraw a plot without the fit.
#'
#' @param x A fitted meta-analysis. The default method forwards `rma` objects to
#' metafor.
#'
#' @param ... Named graphical arguments. Use `arc.res` for arc resolution, `back`
#' for the band background and `as_data = TRUE` to return plot data.
#'
#' @param center Subtract the pooled posterior mean before computing slopes.
#'
#' @param xlim,zlim,xlab,zlab Plot limits and labels.
#'
#' @param atz Tick positions on the standardized axis.
#'
#' @param aty Effect-size ticks in original units.
#'
#' @param steps Target number of effect ticks, at least two.
#'
#' @param level Interval level as a percentage strictly between zero and 100.
#'
#' @param digits Decimal places for labels.
#'
#' @param transf Optional function transforming arc labels.
#'
#' @param targs List passed as the second argument of `transf`.
#'
#' @param plot_type Graphics backend, `"base"` or `"ggplot"`.
#'
#' @return An invisible base graphics result or a ggplot. With `as_data = TRUE`,
#' a list of the computed plot data. Arc coordinates are adjusted for aspect
#' ratio at drawing time.
#'
#' @seealso [funnel()]
#'
#' @examples
#' \dontrun{
#' if (requireNamespace("metadat", quietly = TRUE) &&
#'     requireNamespace("metafor", quietly = TRUE)) {
#'   data(dat.bcg, package = "metadat")
#'   dat <- metafor::escalc(
#'     measure = "RR",
#'     ai      = tpos,
#'     bi      = tneg,
#'     ci      = cpos,
#'     di      = cneg,
#'     data    = dat.bcg
#'   )
#'
#'   fit <- brma(yi = yi, vi = vi, data = dat, measure = "RR")
#'   radial(fit)
#'   radial(fit, center = TRUE)
#'   radial(fit, plot_type = "ggplot")
#'   galbraith(fit)
#' }
#' }
#' @order 1
#' @rdname radial
radial <- function(x, ...) UseMethod("radial")

#' @rdname radial
#' @order 2
galbraith <- function(x, ...) UseMethod("galbraith")

#' @title Meta-regression plot
#'
#' @description Plot observed estimates and fitted means against a location or
#' scale moderator. Point sizes default to inverse sampling variances rescaled
#' to `plim`. The fitted line uses the posterior mean location at each grid
#' point, even for a moderator that enters only the scale formula.
#'
#' @details The grid holds other continuous predictors at their means and other
#' factors at their first levels. A continuous grouping moderator gives curves
#' at its mean and one SD on either side when it varies. The default continuous
#' grid spans the observed range at 101 points. With continuous grouping, the
#' observed points are divided at the mean plus or minus half a standard
#' deviation. Curve locations use the specified group values. The same
#' posterior rows contribute to the mean and bands. Transformations apply to
#' the resulting center and endpoints.
#'
#' Continuous credible bands use pointwise Harrell-Davis quantiles. Categorical
#' bands use ordinary sample quantiles. Predictive intervals integrate new
#' effects, and sampling intervals add sampling uncertainty. Both require a
#' supported random-effect design. For count models they are descriptive Gaussian
#' approximations on the effect scale. Use [prepare_plot()] and [draw_plot()] to
#' save and redraw a plot without the fit.
#'
#' @param x A fitted meta-analysis. The default method forwards `rma` objects to
#' metafor.
#'
#' @param ... Graphical arguments include `lcol`, `lwd`, `shade`, `col.ci`,
#' `col.pi`, `col.si` and corresponding `alpha.*` settings. Use `box.width` for
#' categorical bands and `jitter` for deterministic point spread.
#'
#' @param mod Moderator name or index. Specify one when several are available.
#'
#' @param pred Show predicted means.
#'
#' @param ci Show credible intervals.
#'
#' @param pi Show prediction intervals for new true effects.
#'
#' @param si Show sampling intervals for new observations.
#'
#' @param level Interval level as a percentage strictly between zero and 100.
#'
#' @param at Grid values or distinct factor levels. Continuous values are sorted
#' with duplicates retained.
#'
#' @param digits Decimal places for labels.
#'
#' @param transf Function transforming plotted effects and intervals.
#'
#' @param atransf Function transforming axis labels only. Choose either this or
#' `transf`.
#'
#' @param targs List of additional transformation arguments.
#'
#' @param refline Horizontal reference value.
#'
#' @param psize Nonnegative point size or one per estimate.
#'
#' @param plim Two increasing nonnegative point-size limits.
#'
#' @param by Grouping moderator. A unique two-way interaction partner supplies
#' the default. Choose among multiple partners by name.
#'
#' @param legend Show a group legend.
#'
#' @param xlab,ylab,xlim,ylim Plot limits and labels.
#'
#' @param sampling_bias Include the PET or PEESE shift at the reference
#' standard error in the fitted location and all bands. Selection weighting
#' applies only to the sampling interval. A selected sampling interval needs
#' positive standard errors and a reporting rule that a single observation
#' determines. For joint selection with best-result groups, retained sources or
#' correlated sampling errors, use `sampling_bias = FALSE`, which shows the
#' interval without selection and without the PET or PEESE shift.
#'
#' @param sei Reference standard error. When \code{sei} or \code{vi} is plotted
#' or used for grouping, the grid sets the pointwise precision. Supply no
#' override in this case. When the model includes a precision predictor, its
#' representative value supplies the precision. Otherwise the median observed
#' standard error is used.
#'
#' @param max_samples Maximum posterior draws for the line and bands. Use a
#' positive integer or `Inf`. A smaller budget selects evenly spaced draws, or
#' the middle draw for a budget of one.
#'
#' @param plot_type Graphics backend, `"base"` or `"ggplot"`.
#'
#' @param as_data Return the calculated plot tables without drawing.
#'
#' @return An invisible base graphics result or a ggplot. With `as_data = TRUE`,
#' a list of the computed plot data.
#'
#' @seealso [funnel()], [predict.brma()]
#'
#' @examples
#' \dontrun{
#' if (requireNamespace("metadat", quietly = TRUE) &&
#'     requireNamespace("metafor", quietly = TRUE)) {
#'   data(dat.bcg, package = "metadat")
#'   dat <- metafor::escalc(
#'     measure = "RR",
#'     ai      = tpos,
#'     bi      = tneg,
#'     ci      = cpos,
#'     di      = cneg,
#'     data    = dat.bcg
#'   )
#'
#'   fit <- brma(
#'     yi      = yi,
#'     vi      = vi,
#'     mods    = ~ ablat + year,
#'     data    = dat,
#'     measure = "RR"
#'   )
#'   regplot(fit, mod = "ablat")
#'   regplot(fit, mod = "year", pi = TRUE, si = TRUE)
#'   regplot(fit, mod = "ablat", plot_type = "ggplot")
#'
#'   fit_cat <- brma(yi = yi, vi = vi, mods = ~ alloc, data = dat, measure = "RR")
#'   regplot(fit_cat)
#' }
#' }
#' @order 1
#' @rdname regplot
regplot <- function(x, ...) UseMethod("regplot")

#' @title Funnel plots for outcomes or residuals
#'
#' @description Plot effect sizes or residuals against standard errors.
#' `funnel()` uses plug-in contours in outcome mode. `bfunnel()` averages the
#' sampling distribution over posterior draws for Gaussian outcomes.
#'
#' @details The plug-in funnel first estimates location and root mean square
#' heterogeneity within each occupied joint model. Within a model, the plug-in
#' calculation averages the location, PET or PEESE coefficients and selection
#' weights. It takes separate root mean squares for integrated and conditioned
#' SDs. Posterior predictive funnels instead use individual posterior draws.
#' Both invert the mixture of sampling distributions. In conditional product
#' selection, Gaussian quadrature averages the normalized reporting law over
#' newly drawn cluster effects. A product-rule contour describes one new
#' independent observation, even if the fitted sampling errors are correlated.
#' Conditioned sampling error changes the distribution of candidate locations.
#' The selection cutoff always uses the reported standard error. Each
#' integrated and conditioned variance must be common across the design. Joint
#' publication events without a scalar design require \code{sampling_bias =
#' FALSE}.
#'
#' Outcome contours require a common location and heterogeneity distribution. For
#' count models the outcome funnel uses a descriptive normal approximation on the
#' effect scale. The predictive method requires normal outcomes. The residual
#' funnel shows standard normal limits scaled by the residual SE. LOO-PIT points
#' use the normal score times its SE, internally standardized diagnostics supply
#' their projection residuals, and outcome residuals use the reported sampling
#' SE. Use [prepare_plot()] and [draw_plot()] to save and redraw a plot without
#' the fit.
#'
#' The central curve is the median. It and the 2.5 and 97.5 percent limits are
#' quantiles of the sampling distribution at each standard error. Plug-in
#' contours use all retained draws for the within-model summaries and weight
#' each occupied model by its posterior frequency. The predictive method uses
#' `max_samples` to limit the number of draws.
#'
#' @param x A fitted analysis. The default `funnel()` method forwards `rma`
#' objects and, with metafor loaded, numeric data. `bfunnel()` requires a fitted
#' Gaussian analysis.
#'
#' @param ... Named settings such as `xlim`, `ylim`, `refline`, `pch`, `col`,
#' `bg` and `back`, or `as_data = TRUE` to return plot data.
#'
#' @param residual Plot residuals. By default `funnel()` selects residuals for
#' moderators, scale predictors or varying heterogeneity.
#'
#' @param type Residual type. Choose `"LOO-PIT"` (also `"rstudent"`),
#' `"rstandard"` or `"outcome"`. LOO-PIT requires stored estimate-level LOO
#' scores.
#'
#' @param unit Use `"estimate"` for residuals. Outcome plots always display
#' estimates and warn with `RoBMA_funnel_unit` if given `"cluster"`.
#'
#' @param conditioning_depth Use `"marginal"` for the fixed part, `"cluster"` for
#' the dedicated cluster effect, or `"estimate"` for fitted estimate effects.
#' Omit for LOO-PIT. Outcome mode requires marginal depth.
#'
#' @param sampling_heterogeneity Include heterogeneity in outcome contours.
#'
#' @param sampling_bias Include the fitted bias mechanism in outcome contours.
#'
#' @param max_samples Maximum posterior draws for `bfunnel()`. Plug-in
#' calculations use all draws.
#'
#' @param plot_type Graphics backend, `"base"` or `"ggplot"`.
#'
#' @return An invisible base graphics result or a ggplot. With `as_data = TRUE`,
#' a list of the computed plot data.
#'
#' @seealso [residuals.brma()], [add_loo()], [regplot()]
#'
#' @examples
#' \dontrun{
#' if (requireNamespace("metadat", quietly = TRUE) &&
#'     requireNamespace("metafor", quietly = TRUE)) {
#'   data(dat.bcg, package = "metadat")
#'   dat <- metafor::escalc(
#'     measure = "RR",
#'     ai      = tpos,
#'     bi      = tneg,
#'     ci      = cpos,
#'     di      = cneg,
#'     data    = dat.bcg
#'   )
#'
#'   fit <- brma(yi = yi, vi = vi, data = dat, measure = "RR")
#'   funnel(fit)
#'   bfunnel(fit)
#'   funnel(fit, pch = 19, col = "blue", bg = "lightblue")
#'
#'   fit_reg <- brma(
#'     yi      = yi,
#'     vi      = vi,
#'     mods    = ~ ablat + year,
#'     data    = dat,
#'     measure = "RR"
#'   )
#'   fit_reg <- add_loo(fit_reg)
#'   funnel(fit_reg)
#'   funnel(fit_reg, type = "outcome")
#'
#'   funnel_data <- funnel(fit, as_data = TRUE)
#'   funnel(fit, plot_type = "ggplot")
#' }
#' }
#' @order 1
#' @rdname funnel
funnel <- function(x, ...) UseMethod("funnel")

#' @rdname funnel
#' @order 2
bfunnel <- function(x, ...) UseMethod("bfunnel")

#' @title Prepare a forest plot for metafor
#'
#' @description \code{as_metafor_forest} extracts observed effect sizes, standard
#' errors, study labels, and RoBMA posterior summary intervals in a structure
#' that can be passed to \pkg{metafor}'s forest plotting functions.
#'
#' @details The adapter keeps R transformation callbacks for metafor. For a
#' portable record use `prepare_plot(fit, "forest")`. With `addpred = TRUE`, the
#' adapter defaults to the bar style. A forest prediction density smooths the
#' mixture of Gaussian components with a common normal kernel, including point
#' components. The numerical interval endpoints come from the unsmoothed mixture.
#' Both pooled and one-row predictions use this deterministic display procedure.
#'
#' Use `addpred = TRUE` for a single `newdata` row. The displayed center and
#' both intervals then refer to that row. Without `newdata`, the center and
#' credible interval come from [pooled_effect()]. Study intervals use the
#' original sampling SEs and normal quantiles. The center is the posterior mean
#' and the credible limits are equal-tailed posterior quantiles. The prediction
#' interval adds heterogeneity without adding sampling error. Likelihood
#' weights are recorded separately from the study variances.
#'
#' @param x A fitted meta-analysis.
#'
#' @param ... Named forest arguments include `rows`, `top`, `ilab`, `ilab.lab`,
#' `ilab.xpos`, `ilab.pos`, `header`, `at`, `alim` and `cex`.
#'
#' @param level Interval level. Values between zero and one are proportions, values from one
#' to below 100 are percentages, so `0.95` and `95` both give 95% intervals.
#'
#' @param addpred Include a prediction interval for a new true effect.
#'
#' @param newdata Optional single prediction row. The default uses the pooled
#' effect.
#'
#' @param bias_adjusted Remove PET or PEESE shifts from the summary.
#'
#' @param conditional Condition the summary on effect inclusion in a model
#' average.
#'
#' @return A list of class \code{metafor_forest.brma} with study-level data,
#' pooled posterior summaries, and ready-to-use argument lists for
#' \code{\link[metafor]{forest.default}} and
#' \code{\link[metafor]{addpoly.default}}. The \code{forest_args} include enough
#' vertical space for the default summary row. The returned object can also be
#' plotted directly with \code{\link[metafor]{forest}}.
#'
#' @seealso [forest.brma()], [prepare_plot()]
#'
#' @examples
#' \dontrun{
#' if (requireNamespace("metadat", quietly = TRUE) &&
#'     requireNamespace("metafor", quietly = TRUE)) {
#'   data(dat.bcg, package = "metadat")
#'   dat <- metafor::escalc(
#'     measure = "RR",
#'     ai      = tpos,
#'     bi      = tneg,
#'     ci      = cpos,
#'     di      = cneg,
#'     data    = dat.bcg
#'   )
#'
#'   fit <- brma(yi = yi, vi = vi, data = dat, measure = "RR")
#'   count_columns <- as.matrix(dat[, c("tpos", "tneg", "cpos", "cneg")])
#'   forest_data <- as_metafor_forest(
#'     fit,
#'     addpred   = TRUE,
#'     slab      = paste(dat$author, dat$year),
#'     ilab      = count_columns,
#'     ilab.lab  = c("T+", "T-", "C+", "C-"),
#'     ilab.xpos = c(-7, -6, -5, -4),
#'     xlim      = c(-10, 4),
#'     atransf   = exp
#'   )
#'   metafor::forest(forest_data, predstyle = "bar")
#'
#'   # Draw the metafor calls directly.
#'   do.call(metafor::forest.default, forest_data$forest_args)
#'   do.call(metafor::addpoly.default, forest_data$addpoly_args)
#' }
#' }
#' @order 1
#' @rdname as_metafor_forest
as_metafor_forest <- function(x, ...) UseMethod("as_metafor_forest")

#' @rdname radial
#' @method radial default
#' @order 2
radial.default <- function(x, ...) .forward_metafor("radial", x, ...)

#' @rdname radial
#' @method galbraith default
#' @order 2
galbraith.default <- function(x, ...) .forward_metafor("radial", x, ...)

#' @rdname regplot
#' @method regplot default
#' @order 2
regplot.default <- function(x, ...) .forward_metafor("regplot", x, ...)

#' @rdname funnel
#' @method funnel default
#' @order 2
funnel.default <- function(x, ...) {
  if (is.numeric(x) && isNamespaceLoaded("metafor")) {
    return(do.call(getExportedValue(asNamespace("metafor"), "funnel"),
                   c(list(x), list(...)), envir = asNamespace("metafor")))
  }
  .forward_metafor("funnel", x, ...)
}

#' @rdname funnel
#' @method bfunnel default
#' @order 2
bfunnel.default <- function(x, ...) .unsupported("A Bayesian funnel for this object")

#' @rdname radial
#' @method galbraith brma
#' @order 2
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

# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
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

