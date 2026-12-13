# The observed and extrapolated z curves use one selected observation model.
# Extrapolation suppresses the PET/PEESE offset and the numerator's selection
# weight. For independent product selection its integral is the inverse
# reporting weight. Only the EDR normalizes that extrapolation to unit mass.
as_zplot <- function(object, ...) UseMethod("as_zplot")
zplot <- function(object, ...) UseMethod("zplot")

.z_design <- function(object, threshold, depth, control) {
  a <- .analysis(object)
  .plot_require(identical(a$family, "normal"), "Zplot requires normal outcomes.")
  if (depth != "marginal") .unsupported("A non-marginal zplot")
  if (!identical(control, set_selection_likelihood_control())) .unsupported("A custom zplot integration budget")
  .chart_number(threshold, "significance threshold", 0)
  alpha <- 2 * stats::pnorm(-threshold)
  .plot_require(alpha > 0 && alpha < 1, "Use a threshold with a two-sided probability between zero and one.")
  observed <- a$y / a$se
  .plot_require(all(is.finite(observed)), "The observed z-statistics are not finite.")
  if (isTRUE(a$multilevel) && "selection" %in% a$bias$kind) {
    .unsupported("A zplot with dependent selection events")
  }
  list(significance_level = threshold, conditioning_depth = depth, integration_control = control,
       z = observed, N_significant = sum(abs(observed) > threshold), N_observed = length(observed))
}

.z_thresholds <- function(a) {
  if (!"selection" %in% a$bias$kind) return(numeric())
  sort(a$bias$sign * a$bias$z[is.finite(a$bias$z)])
}

.z_population <- function(a, max_samples, reference) {
  rows <- .chart_rows(nrow(a$draws), max_samples)
  mu <- .location(a)
  if (!reference) mu <- .observed_location(a, mu)
  mu <- sweep(mu[rows, , drop = FALSE], 2L, a$se, "/")
  tau <- sweep(.tau_draws(a)[rows, , drop = FALSE], 2L, a$se, "/")
  sd <- sqrt(1 + tau^2)
  .plot_require(all(is.finite(mu)) && all(is.finite(sd)), "The predictive z law is not finite.")
  selection <- .chart_weights(a, rows, TRUE)
  inverse <- matrix(1, nrow(mu), ncol(mu))
  if (!is.null(selection)) {
    for (j in which(!a$bias$exempt)) {
      dist <- .chart_selection(mu[, j], sd[, j], 1, selection$cuts, selection$weights)
      inverse[, j] <- 1 / dist$norm
    }
  }
  list(mu = mu, sd = sd, inverse = inverse, selection = selection)
}

as_zplot.brma <- function(object, significance_level = stats::qnorm(.975), max_samples = 10000,
                          conditioning_depth = "marginal",
                          integration_control = set_selection_likelihood_control(), ...) {
  .no_dots(...)
  a <- .analysis(object)
  data <- .z_design(object, significance_level, conditioning_depth, integration_control)
  pop <- .z_population(a, max_samples, TRUE)
  discovery <- stats::pnorm(-significance_level, pop$mu, pop$sd) +
    stats::pnorm(significance_level, pop$mu, pop$sd, lower.tail = FALSE)
  weight <- rowMeans(pop$inverse)
  edr <- rowMeans(pop$inverse * discovery) / weight
  .plot_require(all(is.finite(weight)) && all(is.finite(edr)), "Invalid extrapolation probabilities.")
  target <- list(fitted = NULL, reference = "univariate_extrapolation",
                 conditioning_depth = conditioning_depth, publication_groups = NULL,
                 source_roles = NULL, sampling_structure = NULL, row_index = NULL,
                 missing_count = "univariate_convention", missing_count_reason = NULL)
  z <- list(source = a$source, max_samples = max_samples,
            estimates = list(EDR = edr, weights = weight), data = data, target = target)
  result <- BayesTools::bt_record("zplot_brma", list(schema = object$schema, analysis = a, zplot = z))
  class(result) <- unique(c("zplot_brma", class(object)))
  result
}

.z_record <- function(object) {
  a <- .analysis(object)
  if (!inherits(object, "zplot_brma") || !identical(object$zplot$source, a$source)) {
    .plot_error("Recreate the zplot from the fitted analysis.", "RoBMA_refit_required")
  }
  object$zplot
}

.refresh_zplot <- function(object, fresh) {
  old <- .z_record(object)
  as_zplot(fresh, significance_level = old$data$significance_level,
           max_samples = old$max_samples, conditioning_depth = old$data$conditioning_depth,
           integration_control = old$data$integration_control)
}

summary.zplot_brma <- function(object, probs = c(.025, .975), ...) {
  .no_dots(...)
  z <- .z_record(object)
  .plot_require(is.numeric(probs) && length(probs) > 0 && !anyDuplicated(probs) &&
                  all(is.finite(probs) & probs >= 0 & probs <= 1), "Invalid zplot summary probabilities.")
  edr <- z$estimates$EDR
  .plot_require(all(edr > 0), "Cannot estimate Soric FDR with zero discovery probability.")
  alpha <- 2 * stats::pnorm(-z$data$significance_level)
  fdr <- ((1 - edr) / edr) * alpha / (1 - alpha)
  parameters <- list(EDR = edr, "Soric FDR" = fdr)
  if (!is.null(z$estimates$weights)) {
    parameters[["Missing N"]] <- z$data$N_observed * (z$estimates$weights - 1)
  }
  estimates <- as.data.frame(do.call(rbind, lapply(parameters, function(x) {
    c(Mean = mean(x), SD = stats::sd(x), stats::setNames(
      stats::quantile(x, probs, names = FALSE), as.character(probs)))
  })))
  attr(estimates, "observed") <- c(observed = z$data$N_observed, significant = z$data$N_significant)
  structure(list(estimates = estimates, target = z$target), class = "summary.zplot_brma")
}

print.summary.zplot_brma <- function(x, ...) {
  observed <- attr(x$estimates, "observed")
  cat("Zplot estimates\n", observed[["significant"]], " of ", observed[["observed"]],
      " observed estimates are significant.\n", sep = "")
  print(x$estimates, ...)
  invisible(x)
}
print.zplot_brma <- function(x, ...) {
  print(summary(x), ...)
  invisible(x)
}
as.data.frame.zplot_brma <- function(x, row.names = NULL, optional = FALSE, stringsAsFactors = FALSE, ...) {
  as.data.frame(summary(x, ...), row.names = row.names, optional = optional,
                stringsAsFactors = stringsAsFactors)
}
as.data.frame.summary.zplot_brma <- function(x, row.names = NULL, optional = FALSE,
                                            stringsAsFactors = FALSE, ...) {
  .no_dots(...)
  out <- x$estimates
  idx <- seq_along(out) > 2L
  colnames(out)[idx] <- paste0("CI_", colnames(out)[idx])
  data.frame(component = "zplot", parameter = rownames(out), out, row.names = row.names,
             check.names = FALSE, stringsAsFactors = stringsAsFactors)
}

.z_axis <- function(from, to, by, length.out) {
  .chart_number(from, "from")
  .chart_number(to, "to")
  .plot_require(from < to, "Supply increasing z limits.")
  if (!is.null(length.out)) {
    .chart_number(length.out, "length.out", 2)
    .plot_require(length.out == floor(length.out), "Use integer length.out.")
    return(seq(from, to, length.out = length.out))
  }
  .chart_number(by, "by")
  .plot_require(by > 0, "Supply a positive step.")
  grid <- seq(from, to, by = by)
  unique(c(grid[grid < to], to))
}

.chart_hist <- function(object, from = -6, to = 6, by = .5, length.out = NULL,
                        plot_thresholds = TRUE, dots_thresholds = NULL, dots_hist = NULL,
                        dots_all = NULL) {
  a <- .analysis(object)
  .plot_flag(plot_thresholds, "plot_thresholds")
  grid <- .z_axis(from, to, by, length.out)
  threshold <- .z_thresholds(a)
  interior <- threshold[threshold > from & threshold < to]
  taken <- integer()
  for (v in interior) {
    i <- which.min(abs(grid - v))
    if (i %in% c(1L, length(grid), taken)) {
      grid <- c(grid, v)
    } else {
      grid[i] <- v
    }
    taken <- c(taken, i)
  }
  grid <- sort(unique(grid))
  z <- a$y / a$se
  ids <- findInterval(z[z >= from & z <= to], grid, left.open = TRUE, all.inside = TRUE)
  counts <- tabulate(ids, length(grid) - 1L)
  bars <- data.frame(x = grid[-1L] - diff(grid) / 2, density = counts / (length(z) * diff(grid)),
                     breaks = diff(grid))
  list(histogram = bars, thresholds = if (plot_thresholds) interior else numeric(),
       style = list(histogram = dots_hist, thresholds = dots_thresholds, all = dots_all))
}

.chart_zlines <- function(object, probs = c(.025, .975), max_samples = 10000, plot_ci = TRUE,
                          extrapolate = FALSE, from = -6, to = 6, by = .05, length.out = NULL,
                          col = "black", integration_control = set_selection_likelihood_control(),
                          parallel = FALSE, cores = 1L) {
  a <- .analysis(object)
  .plot_flag(plot_ci, "plot_ci")
  .plot_flag(extrapolate, "extrapolate")
  if (parallel) .unsupported("Parallel zplot evaluation")
  if (!identical(integration_control, set_selection_likelihood_control())) .unsupported("Custom integration controls")
  .plot_require(is.numeric(probs) && length(probs) == 2L && all(is.finite(probs)) &&
                  probs[1L] > 0 && probs[2L] < 1 && diff(probs) > 0, "Use two ordered interval probabilities.")
  pop <- .z_population(a, max_samples, extrapolate)
  grid <- .z_axis(from, to, by, length.out)
  if (!extrapolate && !is.null(pop$selection)) {
    edges <- pop$selection$cuts
    edges <- edges[edges > from & edges < to]
    # Two evaluations at each endpoint give the distinct left and right
    # limiting densities, without interpolating across a selection jump.
    grid <- sort(c(setdiff(grid, edges), edges, edges))
    interval <- findInterval(grid, pop$selection$cuts)
    bin <- 1L + interval - as.integer(duplicated(grid, fromLast = TRUE))
  }
  slices <- vapply(seq_along(grid), function(j) {
    values <- stats::dnorm(grid[j], pop$mu, pop$sd) * pop$inverse
    if (!extrapolate && !is.null(pop$selection)) {
      studies <- which(!a$bias$exempt)
      if (length(studies)) {
        values[, studies] <- values[, studies, drop = FALSE] * pop$selection$weights[, bin[j]]
      }
    }
    rowMeans(values)
  }, numeric(nrow(pop$mu)))
  dim(slices) <- c(nrow(pop$mu), length(grid))
  bound <- .chart_hd(slices, probs)
  line <- data.frame(x = grid, y = colMeans(slices), y_lCI = bound[1L, ], y_uCI = bound[2L, ])
  list(curve = line, plot_ci = plot_ci, col = col, extrapolate = extrapolate)
}

.chart_zplot <- function(object, probs = c(.025, .975), max_samples = 10000,
                         plot_fit = TRUE, plot_extrapolation = FALSE, plot_ci = TRUE,
                         plot_thresholds = TRUE, from = -6, to = 6, by.hist = .5,
                         length.out.hist = NULL, by.lines = .05, length.out.lines = NULL,
                         dots_hist = NULL, dots_fit = NULL, dots_extrapolation = NULL,
                         dots_thresholds = NULL, integration_control = set_selection_likelihood_control(),
                         parallel = FALSE, cores = 1L, significance_level = stats::qnorm(.975),
                         summary_max_samples = 10000, conditioning_depth = "marginal") {
  .plot_flag(plot_fit, "plot_fit")
  .plot_flag(plot_extrapolation, "plot_extrapolation")
  .plot_flag(plot_ci, "plot_ci")
  if (inherits(object, "zplot_brma")) {
    record <- .z_record(object)
    conditioning_depth <- record$data$conditioning_depth
    significance_level <- record$data$significance_level
  }
  .z_design(object, significance_level, conditioning_depth, integration_control)
  resolve <- function(extrapolate) {
    .chart_zlines(object, probs, max_samples, plot_ci, extrapolate, from, to, by.lines,
                  length.out.lines, "black", integration_control, parallel, cores)$curve
  }
  panel <- .chart_hist(object, from, to, by.hist, length.out.hist, plot_thresholds, dots_thresholds, dots_hist)
  panel$fitted <- if (plot_fit) resolve(FALSE)
  panel$extrapolated <- if (plot_extrapolation) resolve(TRUE)
  panel$plot_ci <- plot_ci
  panel$style$fit <- dots_fit
  panel$style$extrapolation <- dots_extrapolation
  panel
}

.validate_zchart <- function(kind, p) {
  finite <- function(tab, keys) {
    is.data.frame(tab) && nrow(tab) > 0L && identical(names(tab), keys) &&
      all(vapply(tab, function(x) is.numeric(x) && all(is.finite(x)), logical(1))) &&
      !is.unsorted(tab$x)
  }
  if (kind != "zplot_lines") {
    .plot_require(finite(p$histogram, c("x", "density", "breaks")) &&
                    all(p$histogram$breaks > 0 & p$histogram$density >= 0) &&
                    is.numeric(p$thresholds) && all(is.finite(p$thresholds)), "Invalid z histogram.")
  }
  if (kind == "zplot_lines") .plot_require(!is.null(p$curve), "Missing z density.")
  if (kind != "zplot_hist") .plot_flag(p$plot_ci, "plot_ci")
  for (curve in list(p$fitted, p$extrapolated, p$curve)) {
    if (is.null(curve)) next
    .plot_require(finite(curve, c("x","y","y_lCI","y_uCI")) &&
                    all(curve$y_lCI >= 0 & curve$y >= 0 & curve$y_uCI >= curve$y_lCI),
                  "Invalid z density coordinates.")
  }
  invisible(NULL)
}

zplot.brma <- function(object, significance_level = stats::qnorm(.975),
                       summary_max_samples = 10000, conditioning_depth = "marginal",
                       integration_control = set_selection_likelihood_control(), ...) {
  .z_design(object, significance_level, conditioning_depth, integration_control)
  .z_live(object, "zplot", list(significance_level = significance_level,
    summary_max_samples = summary_max_samples, conditioning_depth = conditioning_depth,
    integration_control = integration_control), list(...))
}

zplot.zplot_brma <- function(object, ...) plot.zplot_brma(object, ...)

.z_live <- function(object, kind, supplied, dots, plot_type = "base", add = FALSE) {
  if ("plot_type" %in% names(dots)) plot_type <- dots$plot_type
  dots$plot_type <- NULL
  data_only <- .chart_or(dots$as_data, FALSE)
  .plot_flag(data_only, "as_data")
  dots$as_data <- NULL
  style <- c("main","xlab","ylab","xlim","ylim","lty","lwd","col.fill","col")
  options <- dots[setdiff(names(dots), style)]
  args <- c(list(object, kind), supplied, options)
  panel <- do.call(prepare_plot, args, quote = TRUE)
  if (data_only) return(switch(kind, zplot_hist = panel$payload$histogram,
                               zplot_lines = panel$payload$curve, panel$payload))
  do.call(draw_plot, c(list(panel, plot_type, add = add), dots[intersect(names(dots), style)]),
          quote = TRUE)
}

plot.zplot_brma <- function(x, plot_type = "base", probs = c(.025, .975),
                            max_samples = if (inherits(x, "brma.mv")) 1000 else 10000,
                            plot_fit = TRUE, plot_extrapolation = FALSE, plot_ci = TRUE,
                            plot_thresholds = TRUE, from = -6, to = 6, by.hist = .5,
                            length.out.hist = NULL, by.lines = .05, length.out.lines = NULL,
                            dots_hist = NULL, dots_fit = NULL, dots_extrapolation = NULL,
                            dots_thresholds = NULL, integration_control = x[["zplot"]][["data"]][["integration_control"]],
                            parallel = FALSE, cores = min(4, RoBMA.get_option("max_cores")), ...) {
  .z_record(x)
  options <- mget(setdiff(names(formals(plot.zplot_brma)), c("x","plot_type","...")), envir = environment(), inherits = FALSE)
  .z_live(x, "zplot", options, list(...), plot_type)
}

hist.zplot_brma <- function(x, plot_type = "base", from = -6, to = 6, by = .5, length.out = NULL,
                            add = FALSE, plot_thresholds = TRUE, dots_thresholds = NULL,
                            dots_hist = NULL, dots_all = NULL, ...) {
  .z_record(x)
  .z_live(x, "zplot_hist", list(from = from, to = to, by = by, length.out = length.out,
    plot_thresholds = plot_thresholds, dots_thresholds = dots_thresholds,
    dots_hist = dots_hist, dots_all = dots_all), list(...), plot_type, add)
}

lines.zplot_brma <- function(x, plot_type = "base", probs = c(.025, .975),
                             max_samples = if (inherits(x, "brma.mv")) 1000 else 10000,
                             plot_ci = TRUE, extrapolate = FALSE, from = -6, to = 6,
                             by = .05, length.out = NULL, col = "black", as_data = FALSE,
                             integration_control = x[["zplot"]][["data"]][["integration_control"]],
                             parallel = FALSE, cores = min(4, RoBMA.get_option("max_cores")), ...) {
  .z_record(x)
  panel <- prepare_plot(x, "zplot_lines", probs = probs, max_samples = max_samples,
                        plot_ci = plot_ci, extrapolate = extrapolate, from = from, to = to,
                        by = by, length.out = length.out, col = col,
                        integration_control = integration_control, parallel = parallel, cores = cores)
  .plot_flag(as_data, "as_data")
  if (as_data) return(panel$payload$curve)
  draw_plot(panel, plot_type, ..., add = TRUE)
}

.z_layers <- function(values, gg, interval, style, default) {
  .data <- NULL
  ink <- .chart_or(style$col, default)
  fill <- .chart_or(style$col.fill, grDevices::adjustcolor(ink, alpha.f = .18))
  type <- .chart_or(style$lty, 1)
  width <- .chart_or(style$lwd, 1)
  if (gg) {
    ribbon <- if (interval) ggplot2::geom_ribbon(data = values,
      mapping = ggplot2::aes(x = .data$x, ymin = .data$y_lCI, ymax = .data$y_uCI),
      fill = fill, inherit.aes = FALSE)
    line <- ggplot2::geom_path(data = values, mapping = ggplot2::aes(x = .data$x, y = .data$y),
                              colour = ink, linewidth = width/2, linetype = type, inherit.aes = FALSE)
    return(Filter(Negate(is.null), list(ribbon, line)))
  }
  if (interval) graphics::polygon(c(values$x, rev(values$x)), c(values$y_lCI, rev(values$y_uCI)),
                                  col = fill, border = NA)
  graphics::lines(values$x, values$y, lwd = width, lty = type, col = ink)
  invisible(NULL)
}

.draw_zchart <- function(kind, p, gg, main, xlab, ylab, col, xlim, ylim, dots) {
  .plot_require(!length(dots) || all(names(dots) %in% c("add","lty","lwd","col.fill")),
                "Unsupported zplot drawing option.")
  add <- .chart_or(dots$add, FALSE)
  .plot_flag(add, "add")
  if (kind == "zplot_lines") {
    dots$col <- .chart_or(col, p$col)
    return(.z_layers(p$curve, gg, p$plot_ci, dots, "#245A87"))
  }
  bars <- p$histogram
  if (is.null(xlim)) xlim <- range(bars$x - bars$breaks/2, bars$x + bars$breaks/2)
  if (is.null(xlab)) xlab <- "Z statistic"
  if (is.null(ylab)) ylab <- "Density"
  boundary <- .chart_or(p$style$histogram$col, "white")
  fill <- .chart_or(p$style$histogram$fill, .chart_or(col, "#ADC5D3"))
  limits <- .chart_or(p$style$thresholds$col, "#A24537")
  if (gg) {
    .data <- NULL
    chart <- ggplot2::ggplot() +
      ggplot2::geom_rect(data = bars, ggplot2::aes(xmin = .data$x - .data$breaks/2,
        xmax = .data$x + .data$breaks/2, ymax = .data$density), ymin = 0,
        colour = boundary, fill = fill) +
      ggplot2::coord_cartesian(xlim = xlim, ylim = ylim) +
      ggplot2::labs(x = xlab, y = ylab, title = main) + ggplot2::theme_minimal()
    if (length(p$thresholds)) chart <- chart +
      ggplot2::geom_vline(xintercept = p$thresholds, colour = limits, linetype = 2)
  } else {
    if (!add) {
      if (is.null(ylim)) ylim <- c(0, 1.05 * max(c(bars$density, p$fitted$y, p$extrapolated$y,
        if (isTRUE(p$plot_ci)) c(p$fitted$y_uCI, p$extrapolated$y_uCI))))
      graphics::plot(xlim, ylim, type = "n", xlab = xlab, ylab = ylab, main = main, yaxs = "i")
    }
    graphics::rect(bars$x - bars$breaks/2, 0, bars$x + bars$breaks/2, bars$density,
                   border = boundary, col = fill)
    if (length(p$thresholds)) graphics::abline(v = p$thresholds, col = limits, lty = 2)
  }
  if (!is.null(p$fitted)) {
    layers <- .z_layers(p$fitted, gg, p$plot_ci, p$style$fit, "#245A87")
    if (gg) chart <- chart + layers
  }
  if (!is.null(p$extrapolated)) {
    layers <- .z_layers(p$extrapolated, gg, p$plot_ci, p$style$extrapolation, "#B75030")
    if (gg) chart <- chart + layers
  }
  if (gg) return(chart)
  invisible(NULL)
}
