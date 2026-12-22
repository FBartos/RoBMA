# Quantile diagnostics retain the identity of the source study through sorting.
qqnorm.brma <- function(y, type = "rstudent", unit = "estimate", conditioning_depth = "marginal",
                        envelope = TRUE, conf_level = 95, bonferroni = FALSE, reps = 1000,
                        smooth = TRUE, xlim, ylim, xlab, ylab, plot_type = "base",
                        max_samples = Inf, ...) {
  .chart_live(y, "qqnorm", match.call(expand.dots = FALSE), environment(), list(...))
}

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

radial.brma <- function(x, center = FALSE, xlim, zlim, xlab, zlab, atz, aty, steps = 7,
                        level = 95, digits = 2, transf, targs, plot_type = "base", ...) {
  .chart_live(x, "radial", match.call(expand.dots = FALSE), environment(), list(...))
}

.chart_radial <- function(object, center = FALSE, xlim = NULL, zlim = NULL, xlab = "Precision",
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
  x <- 1 / sqrt(a$se^2 + tau^2)
  pooled <- .location(a)[, 1L]
  mu <- mean(pooled)
  shift <- if (center) mu else 0
  z <- x * (a$y - shift)
  xlim_explicit <- !is.null(xlim)
  xlim <- .chart_range(x, .chart_or(xlim, c(0, 1.3 * max(x))))
  end <- max(xlim)
  beta <- mu - shift
  crit <- -stats::qnorm(probs[1L])
  line <- data.frame(x = c(0, end), z = c(0, beta * end))
  top <- transform(line, z = line$z + crit)
  bottom <- transform(line, z = line$z - crit)
  original <- .chart_or(aty, pretty(a$y, n = steps))
  aty <- original - shift
  ci <- unname(c(stats::quantile(pooled, probs[1L]), mu, stats::quantile(pooled, probs[2L]))) - shift
  lab <- if (is.null(transf)) original else if (is.null(targs)) transf(original) else transf(original, targs)
  .plot_require(length(lab) == length(aty) && all(is.finite(lab)), "Invalid radial label transform.")
  span <- diff(range(xlim))
  tick <- function(value, radius) {
    scale <- pmax(1, abs(value))
    x <- (radius / scale) / sqrt((1 / scale)^2 + (value / scale)^2)
    z <- x * value
    if (any(!is.finite(x) | x <= 0 | !is.finite(z))) {
      .plot_error("The requested arc coordinates exceed the representable range.", "RoBMA_radial_range_unavailable")
    }
    data.frame(x = x, z = z, x_end = x * 1.012, z_end = z * 1.012, value = value)
  }
  arc <- function(values, radius) tick(seq(min(values), max(values), length.out = arc.res + 1L), radius)[c("x","z")]
  outer <- end + .14 * span
  inner <- end + .12 * span
  tick_text <- formatC(lab, digits = digits, format = "f")
  ticks <- tick(aty, outer)
  ticks$label <- tick_text
  ci_ticks <- tick(ci, inner)
  ci_ticks$type <- c("ci.lb","beta","ci.ub")
  zlim_explicit <- !is.null(zlim)
  zlim <- .chart_range(c(z, top$z, bottom$z, aty * outer, ci * inner), zlim)
  list(points = data.frame(x = x, z = z), refline = line,
       band = rbind(top, bottom[2:1, ]), band_upper = top, band_lower = bottom,
       arc = arc(aty, outer), arc_ticks = ticks, ci_arc = arc(ci, inner), ci_ticks = ci_ticks,
       xlim = xlim, zlim = zlim, xlim_explicit = xlim_explicit, zlim_explicit = zlim_explicit,
       xlab = xlab, zlab = .chart_or(zlab, "Standardized effect"),
       zlab_auto = is.null(zlab), atz = .chart_or(atz, pretty(zlim)), aty = aty, aty_labels = tick_text,
       ci_values = ci, beta_plot = beta, z_crit = crit, xaxismax = end,
       ci.xpos = inner, ya.xpos = outer, arc_res = arc.res, level = level, center = center)
}

