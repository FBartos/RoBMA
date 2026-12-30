# Quantile diagnostics retain the identity of the source study through sorting.
#' @title Normal quantile plot for residuals
#'
#' @description \code{qqnorm.brma} creates a normal QQ plot for a fitted brma
#' object. The plot displays sorted standardized residuals on the vertical axis
#' against the theoretical quantiles of a standard normal distribution on the
#' horizontal axis. Under a correctly specified model, the points should fall
#' approximately along the diagonal reference line.
#'
#' @details The default LOO-PIT residuals require estimate-level scores stored
#' with [add_loo()]. For count models these use a descriptive normal
#' approximation. The envelope uses beta quantiles for normal order statistics.
#' Exactly fitted rows with missing internally standardized residuals are
#' omitted. Use [prepare_plot()] and [draw_plot()] to save and redraw a plot
#' without the fit.
#'
#' @param y A fitted meta-analysis.
#'
#' @param type Use `"rstudent"` or `"LOO-PIT"` for deletion residuals, or
#' `"rstandard"` for internally standardized residuals.
#'
#' @param unit Use `"estimate"`.
#'
#' @param conditioning_depth Use `"marginal"` for the fixed part, `"cluster"` for
#' the dedicated cluster effect, or `"estimate"` for fitted estimate effects.
#' Omit for LOO-PIT.
#'
#' @param envelope Show an analytic normal order-statistic envelope.
#'
#' @param conf_level Interval level as a percentage strictly between zero and
#' 100. A `level` setting in `...` overrides `conf_level`.
#'
#' @param bonferroni Divide the tail probability by the number of points.
#'
#' @param reps Compatibility argument of at least one. The envelope uses no
#' simulations.
#'
#' @param smooth Smooth the envelope for at least four points.
#'
#' @param xlim,ylim,xlab,ylab Plot limits and labels.
#'
#' @param plot_type Either base or ggplot.
#'
#' @param max_samples Limit known-covariance draws for internally standardized
#' residuals.
#'
#' @param ... Graphical settings such as `pch`, `col` and `shade`, or `as_data =
#' TRUE` to return plot data.
#'
#' @return For \code{plot_type = "base"}, returns an invisible list with
#' components \code{x} (theoretical quantiles) and \code{y} (sorted residuals).
#' For \code{plot_type = "ggplot"}, returns a ggplot object.
#'
#' If \code{as_data = TRUE}, returns a list with all computed plot data
#' including: \code{x}, \code{y}, \code{points}, \code{refline},
#' \code{envelope}, \code{xlim}, \code{ylim}, \code{xlab}, and \code{ylab}. Use
#' `rows` to map sorted points back to the retained estimates. `K` counts
#' plotted points and `n_rows` includes omitted rows.
#'
#' @seealso [rstudent.brma()], [rstandard.brma()]
#'
#' @examples
#' \dontrun{
#' if (requireNamespace("metadat", quietly = TRUE)) {
#'   data(dat.lehmann2018, package = "metadat")
#'   fit <- brma(
#'     yi      = yi,
#'     vi      = vi,
#'     data    = dat.lehmann2018,
#'     measure = "SMD",
#'     seed    = 1,
#'     silent  = TRUE
#'   )
#'   fit <- add_loo(fit)
#'
#'   qqnorm(fit)
#'   qqnorm(fit, type = "rstandard")
#'   qqnorm(fit, envelope = FALSE)
#'   qqnorm(fit, plot_type = "ggplot")
#'   qqnorm(fit, pch = 19, col = "blue", shade = "lightblue")
#' }
#' }
#' @method qqnorm brma
qqnorm.brma <- function(y, type = "rstudent", unit = "estimate", conditioning_depth = "marginal",
                        envelope = TRUE, conf_level = 95, bonferroni = FALSE, reps = 1000,
                        smooth = TRUE, xlim, ylim, xlab, ylab, plot_type = "base",
                        max_samples = Inf, ...) {
  .chart_live(y, "qqnorm", match.call(expand.dots = FALSE), environment(), list(...))
}

# MODEL AND ESTIMAND: ask the maintainer before changing them, and record the decision in
# BayesToolsVerse (.agents/decisions/). The computation may change if it still returns the
# same quantities.
#' Normal order-statistic reference
#'
#' Computes QQ points and envelopes for `qqnorm.brma()`.
#'
#' @section Model and estimand of residual quantiles:
#' Compare sorted residual scores with the order statistics of \eqn{k}
#' independent standard normals. Use deletion scores from `rstudent`
#' or standardized residuals at the specified depth from `rstandard`.
#' This reference does not assert independence of fitted residuals.
#'
#' @section Derivation:
#' 1. Omit undefined exactly fitted standardized residuals and sort with
#'    their row identities. Use \eqn{\Phi^{-1}(p_i)} for `x` with `ppoints`
#'    \eqn{p_i=(i-a)/(k+1-2a)}, \eqn{a=3/8} for \eqn{k\le10} and \eqn{1/2} otherwise.
#' 2. Under the reference \eqn{\Phi(Z)} is uniform. At least \eqn{i} out of
#'    \eqn{k} uniforms are below \eqn{u} with probability
#'    \eqn{\sum_{j=i}^k {k\choose j}u^j(1-u)^{k-j}}, the
#'    \eqn{\mathrm{Beta}(i,k+1-i)} CDF. Map its lower quantile through
#'    the inverse normal CDF. Bonferroni divides `tail` by \eqn{k}.
#' 3. Optionally smooth `lower` for at least four points. Symmetry gives
#'    the upper curve by reversing and negating the lower one.
#'
#' @section What must not change:
#' The reference is analytic. `reps` does not set a simulation budget.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' * `tests/testthat/test-plots.R`
#'
#' @param object Fitted analysis.
#' @param type,unit,conditioning_depth Residual definition.
#' @param envelope,conf_level,bonferroni,reps,smooth,level Reference controls.
#' @param xlim,ylim,xlab,ylab Plot settings.
#' @param max_samples Standardization draw budget.
#' @return Ordered scores, source rows and reference limits.
#' @noRd
.chart_qq <- function(object, type = "rstudent", unit = "estimate", conditioning_depth = "marginal",
                      envelope = TRUE, conf_level = 95, bonferroni = FALSE, reps = 1000,
                      smooth = TRUE, xlim = NULL, ylim = NULL, xlab = "Theoretical Quantiles",
                      ylab = NULL, max_samples = Inf, level = NULL) {
  a <- .analysis(object)
  .plot_choice(type, c("rstandard", "rstudent", "LOO-PIT"), "type")
  .plot_flag(envelope, "envelope")
  .plot_flag(smooth, "smooth")
  .plot_flag(bonferroni, "bonferroni")
  .chart_number(reps, "reps", 1)
  if (!is.null(level)) conf_level <- level
  tail <- .chart_probs(conf_level)[1L]
  deletion <- type != "rstandard"
  if (deletion && !missing(conditioning_depth)) .unsupported("LOO-PIT with an explicit conditioning depth")
  values <- if (deletion) {
    stats::rstudent(object, unit = unit)
  } else {
    stats::rstandard(object, unit = unit, conditioning_depth = conditioning_depth, max_samples = max_samples)
  }
  k0 <- nrow(values)
  rows <- seq_len(k0)
  if (!deletion && anyNA(values$z)) {
    remove <- is.na(values$z) & !is.nan(values$z)
    if (any(remove)) message("Omitting exactly fitted observations with undefined standardized residuals.")
    rows <- rows[!remove]
  }
  k <- length(rows)
  .plot_require(k > 0L && all(is.finite(values$z[rows])), "QQ residuals must be finite.")
  rows <- rows[order(values$z[rows])]
  x <- stats::qnorm(stats::ppoints(k))
  y <- unname(values$z[rows])
  if (bonferroni) tail <- tail / k
  bounds <- if (envelope) {
    i <- seq_len(k)
    lower <- stats::qnorm(stats::qbeta(tail, i, k + 1L - i))
    if (smooth && k >= 4L) lower <- stats::supsmu(x, lower)$y
    data.frame(x = x, lower = lower, upper = -rev(lower))
  }
  if (is.null(ylab)) ylab <- if (deletion && !identical(a$family, "normal")) {
    "Sample Quantiles (Descriptive Normal Approximation)"
  } else "Sample Quantiles"
  points <- data.frame(x = x, y = y, unit = unit)
  if (!deletion) points$conditioning_depth <- conditioning_depth else
    points$retained_context <- attr(a$results[["loo"]], "RoBMA_target")$retained_context
  for (field in intersect(c("cluster", "n_estimates"), names(values))) {
    points[[field]] <- as.vector(values[[field]][rows])
  }
  list(x = x, y = y, points = points, refline = data.frame(x = range(x), y = range(x)),
       envelope = bounds, xlim = .chart_range(x, xlim),
       ylim = .chart_range(c(y, bounds$lower, bounds$upper), ylim),
       xlim_explicit = !is.null(xlim), ylim_explicit = !is.null(ylim), xlab = xlab, ylab = ylab,
       type = type, level = conf_level, unit = unit, conditioning_depth = conditioning_depth,
       K = k, rows = rows, n_rows = k0)
}

#' @rdname radial
#' @method radial brma
#' @order 2
radial.brma <- function(x, center = FALSE, xlim, zlim, xlab, zlab, atz, aty, steps = 7,
                        level = 95, digits = 2, transf, targs, plot_type = "base", ...) {
  .chart_live(x, "radial", match.call(expand.dots = FALSE), environment(), list(...))
}

# Model and estimand in `.chart_radial()`.
.radial_arc_coords <- function(radius, slopes, asp_rat = 1) {
  s_adj <- slopes / asp_rat
  scale <- pmax(1, abs(s_adj))
  x <- (radius / scale) / sqrt((1 / scale)^2 + (s_adj / scale)^2)
  z <- x * slopes
  if (any(!is.finite(x) | x <= 0 | !is.finite(z))) {
    .plot_error("The requested arc coordinates exceed the representable range.", "RoBMA_radial_range_unavailable")
  }
  list(x = x, z = z)
}

# MODEL AND ESTIMAND: ask the maintainer before changing them, and record the decision in
# BayesToolsVerse (.agents/decisions/). The computation may change if it still returns the
# same quantities.
#' Radial precision and effect slopes
#'
#' Computes radial and Galbraith plot coordinates.
#'
#' @section Model and estimand of radial effects:
#' Use the marginal reference \eqn{Y_i\sim N(\mu,s_i^2+\hat t_i^2)}
#' with posterior mean row SD \eqn{\hat t_i} and adjusted posterior mean
#' location \eqn{\hat\mu}. The slope of each point is the observed effect
#' minus \eqn{c}, either zero or \eqn{\hat\mu}.
#'
#' @section Derivation:
#' 1. Set `tau` to column means of the marginal SDs. With
#'    \eqn{x_i=(s_i^2+\hat t_i^2)^{-1/2}} plot `z` \eqn{=x_i(y_i-c)}.
#' 2. The standardized deviation \eqn{z_i-x_i(\hat\mu-c)} has unit variance
#'    under the plug-in reference. Offset the fitted line vertically by
#'    the two normal critical values. Posterior location quantiles minus
#'    `shift` give the interval slopes.
#' 3. Intersect the ray \eqn{z=bx} with \eqn{x^2+(z/a)^2=r^2} for aspect
#'    \eqn{a} and radius \eqn{r}. This gives \eqn{x=r/\sqrt{1+(b/a)^2}}.
#'
#' @section What must not change:
#' Use the square of the mean SD here. The band is descriptive for counts,
#' selection and model averaging. Known sampling covariance can link points.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' * `tests/testthat/test-plots.R`
#'
#' @param object Fitted analysis.
#' @param center Center slopes.
#' @param xlim,zlim,xlab,zlab,atz,aty,steps Plot controls.
#' @param level Interval coverage.
#' @param digits,transf,targs,arc.res Arc display.
#' @return Points, lines and effect scale.
#' @noRd
.chart_radial <- function(object, center = FALSE, xlim = NULL, zlim = NULL, xlab = NULL,
                          zlab = NULL, atz = NULL, aty = NULL, steps = 7, level = 95,
                          digits = 2, transf = NULL, targs = NULL, arc.res = 100L) {
  a <- .analysis(object)
  if (a$has_mods || !is.null(a$scale) || length(.chart_scale_variables(a)) > 0L || !is.null(a$weights)) .unsupported("A radial plot for this design")
  .plot_flag(center, "center")
  .chart_number(steps, "steps", 2)
  .chart_number(digits, "digits", 0, 15)
  .chart_number(arc.res, "arc.res", 2)
  .plot_require(all(c(steps, digits, arc.res) == floor(c(steps, digits, arc.res))),
                "Use integer steps, digits and arc.res.")
  if (!is.null(targs)) .plot_require(is.list(targs) && is.function(transf), "Supply targs with a transformation.")
  probs <- .chart_probs(level)
  tau <- colMeans(.row_scale(a))
  row_specific_tau <- !is.null(a$mv) && length(unique(tau)) > 1L
  x <- 1 / sqrt(a$se^2 + tau^2)
  pooled <- .location(a)[, 1L]
  mu <- mean(pooled)
  shift <- if (center) mu else 0
  y_shifted <- a$y - shift
  z <- x * y_shifted
  xlim_explicit <- !is.null(xlim)
  xlim <- .chart_range(x, .chart_or(xlim, c(0, 1.3 * max(x))))
  end <- max(xlim)
  span <- diff(range(xlim))
  beta <- mu - shift
  crit <- -stats::qnorm(probs[1L])
  line <- data.frame(x = c(0, end), z = c(0, beta * end))
  top <- transform(line, z = line$z + crit)
  bottom <- transform(line, z = line$z - crit)
  if (is.null(aty)) {
    aty <- unique(pretty(range(y_shifted), n = steps))
    original <- aty + shift
  } else {
    original <- aty
    aty <- original - shift
  }
  ci <- unname(c(stats::quantile(pooled, probs[1L]), mu, stats::quantile(pooled, probs[2L]))) - shift
  lab <- if (is.null(transf)) original else if (is.null(targs)) transf(original) else transf(original, targs)
  .plot_require(length(lab) == length(aty) && all(is.finite(lab)), "Invalid radial label transform.")
  outer <- end + .14 * span
  inner <- end + .12 * span
  zlim_explicit <- !is.null(zlim)
  if (is.null(zlim)) {
    zlim <- c(
      min(-5, 1.1 * min(z), 1.1 * ci[1L] * inner, 1.1 * min(aty) * outer,
          1.1 * min(y_shifted) * outer, -1.1 * crit + end * beta),
      max(5, 1.1 * max(z), 1.1 * ci[3L] * inner, 1.1 * max(aty) * outer,
          1.1 * max(y_shifted) * outer,  1.1 * crit + end * beta)
    )
  } else {
    zlim <- .chart_range(z, zlim)
  }
  if (any(!is.finite(c(xlim, zlim, inner, outer, end * beta)))) {
    .plot_error("The requested arc coordinates exceed the representable range.", "RoBMA_radial_range_unavailable")
  }
  asp_rat <- diff(range(zlim)) / max(span, 1e-12)
  tick_len <- 0.015 * span
  ci_tick_len <- 0.007 * span
  tick_text <- formatC(lab, digits = digits, format = "f")
  arc_pts <- .radial_arc_coords(outer, seq(min(aty), max(aty), length.out = arc.res + 1L), asp_rat)
  t_lo <- .radial_arc_coords(outer, aty, asp_rat)
  t_hi <- .radial_arc_coords(outer + tick_len, aty, asp_rat)
  ticks <- data.frame(x = t_lo$x, z = t_lo$z, x_end = t_hi$x, z_end = t_hi$z,
                      value = aty, label = tick_text, stringsAsFactors = FALSE)
  ci_pts <- .radial_arc_coords(inner, seq(ci[1L], ci[3L], length.out = max(2L, ceiling(arc.res / 4L))), asp_rat)
  ct_lo <- .radial_arc_coords(inner - ci_tick_len, ci, asp_rat)
  ct_hi <- .radial_arc_coords(inner + ci_tick_len, ci, asp_rat)
  ci_ticks <- data.frame(x = ct_lo$x, z = ct_lo$z, x_end = ct_hi$x, z_end = ct_hi$z,
                         value = ci, type = c("ci.lb", "beta", "ci.ub"), stringsAsFactors = FALSE)
  xlab_auto <- is.null(xlab)
  if (xlab_auto) {
    xlab <- if (row_specific_tau) {
      "x[i] == 1 / sqrt(v[i] + tau[i]^2)"
    } else {
      "x[i] == 1 / sqrt(v[i] + tau^2)"
    }
  }
  zlab_auto <- is.null(zlab)
  if (zlab_auto) {
    zlab <- if (center) {
      if (row_specific_tau) {
        "z[i] == frac(y[i] - hat(mu), sqrt(v[i] + tau[i]^2))"
      } else {
        "z[i] == frac(y[i] - hat(mu), sqrt(v[i] + tau^2))"
      }
    } else {
      if (row_specific_tau) {
        "z[i] == frac(y[i], sqrt(v[i] + tau[i]^2))"
      } else {
        "z[i] == frac(y[i], sqrt(v[i] + tau^2))"
      }
    }
  }
  atz_explicit <- !is.null(atz)
  atz_use <- if (atz_explicit) atz else BayesTools::bt_pretty_axes(zlim, enclose = FALSE)$ticks
  list(points = data.frame(x = x, z = z), refline = line,
       band = rbind(top, bottom[2:1, ]), band_upper = top, band_lower = bottom,
       arc = data.frame(x = arc_pts$x, z = arc_pts$z), arc_ticks = ticks,
       ci_arc = data.frame(x = ci_pts$x, z = ci_pts$z), ci_ticks = ci_ticks,
       xlim = xlim, zlim = zlim, xlim_explicit = xlim_explicit, zlim_explicit = zlim_explicit,
       xlab = xlab, zlab = zlab, xlab_auto = xlab_auto, zlab_auto = zlab_auto,
       row_specific_tau = row_specific_tau,
       atz = atz_use, atz_explicit = atz_explicit, aty = aty, aty_labels = tick_text,
       ci_values = ci, beta_plot = beta, z_crit = crit, xaxismax = end,
       ci.xpos = inner, ya.xpos = outer, arc_res = arc.res, level = level, center = center)
}

