# A plot record is a numerical result. Only the preparation functions may
# inspect an analysis. Both graphics backends consume the same coordinates.
.plot_error <- function(message, class = "RoBMA_plot_data_error") {
  stop(errorCondition(message, class = unique(c(class, "RoBMA_plot_error")), call = NULL))
}

.plot_require <- function(ok, message) {
  if (!isTRUE(ok)) .plot_error(message)
}

.plot_choice <- function(x, choices, name) {
  if (!is.character(x) || length(x) != 1L || !x %in% choices) {
    .plot_error(paste0("Supported ", name, " values are ", paste(choices, collapse = ", "), "."),
                "RoBMA_unsupported_plot")
  }
}

.plot_flag <- function(x, name) {
  .plot_require(is.logical(x) && length(x) == 1L && !is.na(x),
                paste0("Supply TRUE or FALSE for '", name, "'."))
}

.plot_term <- function(parameter) {
  switch(parameter, mu = "intercept", effect = "intercept", heterogeneity = "tau", parameter)
}

# Group before choosing any display rows. Even visually identical columns
# can represent different joint models through a hidden indicator.
.model_panel <- function(object, fit, parameter, options) {
  .plot_require(fit$averaged, "Model probabilities require a model-averaged fit.")
  .plot_choice(options$predictor_view, c("levels", "terms"), "predictor_view")
  .plot_flag(options$decreasing, "decreasing")
  events <- fit$events
  terms <- colnames(events)
  if (is.null(parameter)) parameter <- terms
  selected <- vapply(parameter, .plot_term, "", USE.NAMES = FALSE)
  .plot_require(!anyDuplicated(selected) && all(selected %in% terms),
                "Select distinct fitted model terms.")
  groups <- .model_groups(fit)
  if (!options$decreasing) groups <- groups[order(lengths(groups), method = "radix")]
  first <- vapply(groups, function(i) i[1L], integer(1))
  occupied <- events[first, , drop = FALSE]
  rownames(occupied) <- names(groups)
  probability <- unname(lengths(groups)) / nrow(events)
  right <- cumsum(probability)
  left <- c(0, right[-length(right)])
  models <- data.frame(id = names(groups), count = unname(lengths(groups)),
                       probability = probability, left = left, right = right)

  rows <- list()
  for (term in selected) {
    display <- if (term != "bias") .display(object, term)
    whole <- term == "bias" || (options$predictor_view == "terms" && ncol(display$values) > 1L)
    labels <- if (whole) term else display$labels
    for (j in seq_along(labels)) {
      state <- ifelse(occupied[, term], "included", "excluded")
      if (!whole && term != "tau") {
        med <- vapply(groups, function(i) stats::median(display$values[i, j]), numeric(1))
        state[occupied[, term] & med > 0] <- "positive"
        state[occupied[, term] & med < 0] <- "negative"
      }
      label <- switch(term, intercept = "Effect", tau = "Heterogeneity",
                      bias = "Publication bias", labels[j])
      rows[[length(rows) + 1L]] <- data.frame(term = term, label = label,
                                             model = names(groups), state = unname(state))
    }
  }
  cells <- do.call(rbind, rows)
  cells$row <- rep(rev(seq_along(rows)), each = nrow(models))
  cells$left <- rep(left, length(rows))
  cells$right <- rep(right, length(rows))
  list(models = models, events = occupied, cells = cells,
       labels = rev(vapply(rows, function(row) row$label[1L], "")))
}

# Reflect at the support of the requested continuous law. Discrete mass
# has its own layer. A constant null branch must not expand the slab range.
.kernel_grid <- function(x, bounds) {
  lo <- bounds[1L]
  hi <- bounds[2L]
  .plot_require(all(is.finite(x) & x >= lo & x <= hi), "Draws outside declared support.")
  bw <- stats::bw.nrd0(x)
  from <- max(lo, min(x) - 4 * bw)
  to <- min(hi, max(x) + 4 * bw)
  left <- is.finite(lo) && min(x) - lo <= 8 * bw
  right <- is.finite(hi) && hi - max(x) <= 8 * bw
  images <- x
  if (left) images <- c(images, 2 * lo - x)
  if (right) images <- c(images, 2 * hi - x)
  grid <- stats::density(images, bw = bw, n = 1000L, from = from, to = to)
  grid$y <- grid$y * (length(images) / length(x))
  grid
}

# Mix a conditional density with the declared atomic probabilities. A
# continuous observation tied with a spike stays in the KDE.
.density_panel <- function(object, fit, parameter, conditional) {
  # These layers are summaries of separate populations. Never force
  # heterogeneous conditional rows into the same rectangular projection.
  display <- .display(object, parameter, conditional = FALSE)
  retained <- integer(length(display$labels))
  lines <- spikes <- list()
  for (j in seq_along(display$labels)) {
    keep <- if (conditional) display$included[, j] else rep(TRUE, nrow(display$values))
    n <- retained[j] <- sum(keep)
    .plot_require(n > 0, "No valid posterior rows for this condition.")
    values <- display$values[keep, j]
    is_point <- display$atom[keep, j]
    .plot_require(is.logical(is_point) && !anyNA(is_point) && all(is.finite(values)),
                  "A density needs finite values and declared atom membership.")
    label <- display$labels[j]
    if (any(is_point)) {
      x <- unique(values[is_point])
      mass <- tabulate(match(values[is_point], x), length(x)) / n
      spikes[[length(spikes) + 1L]] <- data.frame(x = x, mass = mass, group = label)
    }
    continuous <- values[!is_point]
    if (!length(continuous)) next
    .plot_require(length(unique(continuous)) > 1L,
                  "A continuous density requires at least two distinct continuous draws.")
    bounds <- BayesTools::bt_continuous_support(fit$fit$model,
      .contrast_row(display$weights, j), conditional, display$gate)
    grid <- .kernel_grid(continuous, bounds)
    lines[[length(lines) + 1L]] <- data.frame(x = grid$x, y = grid$y * (length(continuous) / n),
                                             group = label)
  }
  curves <- do.call(rbind, lines)
  points <- do.call(rbind, spikes)
  ratio <- if (length(lines) && length(spikes)) max(curves$y) / max(points$mass) else 1
  if (length(spikes)) points$y <- ratio * points$mass
  list(labels = display$labels, curves = curves, spikes = points, ratio = ratio,
       conditional = conditional, retained = if (length(unique(retained)) == 1L) retained[1L] else retained,
       total = nrow(fit$draws))
}

# Inclusion probabilities are within-chain batch means. An explicit width
# leaves the last, possibly shorter batch in the trace.
.trace_panel <- function(object, fit, parameter, options) {
  .plot_choice(options$type, "trace", "type")
  .plot_choice(options$statistic, c("inclusion", "value"), "statistic")
  chains <- split(seq_along(fit$chain), fit$chain)
  if (options$statistic == "inclusion") {
    term <- .plot_term(parameter)
    .plot_require(fit$averaged && term %in% colnames(fit$events),
                  "An inclusion trace needs a model-averaged term.")
    width <- options$batch_size
    if (!is.null(width)) {
      .plot_require(is.numeric(width) && length(width) == 1L && is.finite(width) &&
                    width >= 1 && width == floor(width), "Supply a positive integer batch_size.")
    }
    shortest <- min(lengths(chains))
    target <- shortest / min(shortest, max(2, round(sqrt(shortest))))
    traces <- lapply(chains, function(rows) {
      n <- length(rows)
      index <- seq_len(n) - 1L
      batch <- if (is.null(width)) floor(index * round(n / target) / n) else index %/% width
      data.frame(x = as.numeric(tapply(fit$iteration[rows], batch, mean)),
                 y = as.numeric(tapply(fit$events[rows, term], batch, mean)),
                 group = paste("Chain", fit$chain[rows[1L]]))
    })
    values <- do.call(rbind, traces)
  } else {
    .plot_require(is.null(options$batch_size), "batch_size applies only to inclusion traces.")
    display <- .display(object, parameter)
    values <- do.call(rbind, lapply(seq_along(display$labels), function(j) {
      data.frame(x = fit$iteration, y = display$values[, j],
                 group = paste(display$labels[j], "chain", fit$chain))
    }))
  }
  rownames(values) <- NULL
  list(labels = unique(values$group), values = values, statistic = options$statistic)
}

# Only named preparation options are accepted. Graphical options are supplied
# at draw time and never become part of a saved result.
prepare_plot <- function(object, kind, parameter = NULL, ...) {
  fit <- .analysis(object)
  .plot_choice(kind, c("models", "posterior", "diagnostic", "marginal_means", "weightfunction", "pet_peese"), "kind")
  marginal <- kind == "marginal_means"
  .plot_require(identical(marginal, inherits(object, "marginal_means.brma")),
                "Use a marginal_means result for marginal plots and a fitted analysis otherwise.")
  if (kind %in% c("weightfunction", "pet_peese")) {
    .plot_require(is.null(parameter), "The bias panel displays all branches. Omit parameter.")
  } else if (is.null(parameter) && kind != "models") {
    parameter <- if (marginal) object$terms[1L] else "mu"
  }
  if (!is.null(parameter)) {
    .plot_require(is.character(parameter) && length(parameter) > 0L && !anyNA(parameter) &&
                  all(nzchar(parameter)) && (kind == "models" || length(parameter) == 1L),
                  "Select one named parameter or a set of model terms.")
  }
  options <- switch(kind,
    weightfunction = list(prior = FALSE, show_data = TRUE, rescale_p_values = TRUE),
    pet_peese = list(prior = FALSE, show_data = TRUE, transformation = NULL, xlim = c(0, 1)),
    models = list(predictor_view = "levels", decreasing = TRUE),
    diagnostic = list(type = "trace", statistic = "value", batch_size = NULL),
    posterior = list(conditional = FALSE, density_method = "KDE", prior = FALSE),
    marginal_means = list(type = NULL, density_method = "KDE", prior = FALSE)
  )
  supplied <- list(...)
  if (length(supplied)) {
    if (is.null(names(supplied)) || anyDuplicated(names(supplied)) ||
        any(!names(supplied) %in% names(options))) {
      .plot_error(paste("Unsupported or duplicate preparation option for", kind), "RoBMA_unsupported_plot")
    }
    options[names(supplied)] <- supplied
  }
  payload <- switch(kind,
    weightfunction = .bias_panel(fit, TRUE, options),
    pet_peese = .bias_panel(fit, FALSE, options),
    models = .model_panel(object, fit, parameter, options),
    diagnostic = .trace_panel(object, fit, parameter, options),
    {
      .plot_choice(options$density_method, "KDE", "density_method")
      .plot_flag(options$prior, "prior")
      if (options$prior) .plot_error("Prior overlays are unavailable.", "RoBMA_unsupported_plot")
      if (marginal) {
        if (!is.null(options$type)) .plot_choice(options$type, c("averaged", "conditional"), "type")
        conditional <- identical(if (is.null(options$type)) object$type else options$type, "conditional")
      } else {
        conditional <- options$conditional
        .plot_flag(conditional, "conditional")
      }
      .plot_require(!conditional || fit$averaged, "Conditional densities require a model-averaged fit.")
      .density_panel(object, fit, parameter, conditional)
    }
  )
  data <- structure(list(version = 1L, source = fit$source, kind = kind,
                         parameter = parameter, payload = payload), class = "RoBMA_plot_data")
  .validate_panel(data)
  data
}

.plot_plain <- function(x) {
  if (is.null(x)) return(TRUE)
  if (!typeof(x) %in% c("list", "character", "integer", "double", "logical") ||
      (is.object(x) && !identical(attr(x, "class"), "data.frame"))) return(FALSE)
  (!is.list(x) || all(vapply(x, .plot_plain, logical(1)))) &&
    all(vapply(attributes(x), .plot_plain, logical(1)))
}

.validate_panel <- function(data) {
  .plot_require(identical(class(data), "RoBMA_plot_data") && is.list(data) &&
                identical(names(data), c("version", "source", "kind", "parameter", "payload")) &&
                identical(data$version, 1L) && .plot_plain(unclass(data)) &&
                is.character(data$source) && length(data$source) == 1L &&
                !is.na(data$source) && nzchar(data$source) && is.list(data$payload),
                "Expected a supported plain RoBMA plot record.")
  .plot_choice(data$kind, c("models", "posterior", "diagnostic", "marginal_means", "weightfunction", "pet_peese"), "kind")
  p <- data$payload
  finite <- function(x) is.numeric(x) && length(x) > 0L && all(is.finite(x))
  valid_xy <- function(x) is.data.frame(x) && finite(x$x) && finite(x$y) &&
    is.character(x$group) && all(x$group %in% p$labels)
  if (data$kind %in% c("weightfunction", "pet_peese")) {
    line <- p$line
    .plot_require(is.data.frame(line) && identical(names(line), c("x", "low", "y", "high")) &&
                  all(vapply(line, finite, logical(1))) && !is.unsorted(line$x) &&
                  all(line$low <= line$high), "Invalid bias curve.")
    if (data$kind == "weightfunction") {
      .plot_require(finite(p$cuts) && finite(p$ticks) && length(p$cuts) == length(p$ticks) &&
                    all(diff(p$cuts) > 0) && all(diff(p$ticks) > 0) &&
                    nrow(line) == 2L * (length(p$cuts) - 1L), "Invalid weight intervals.")
    }
    if (!is.null(p$studies)) {
      fields <- if (data$kind == "weightfunction") c("p", "x") else c("yi", "sei")
      .plot_require(is.data.frame(p$studies) && identical(names(p$studies), fields) &&
                    all(vapply(p$studies, finite, logical(1))), "Invalid bias study coordinates.")
    }
    return(invisible(NULL))
  }
  .plot_require(is.character(p$labels) && length(p$labels) && !anyNA(p$labels) &&
                !anyDuplicated(names(p)), "Invalid plot labels or fields.")
  if (data$kind == "models") {
    m <- p$models
    z <- p$cells
    .plot_require(is.data.frame(m) && identical(names(m), c("id", "count", "probability", "left", "right")) &&
                  finite(m$count) && all(m$count > 0) && all(m$count == floor(m$count)) &&
                  finite(m$probability) && all(m$probability > 0) &&
                  all(m$probability == m$count / sum(m$count)) &&
                  finite(m$left) && finite(m$right) && m$left[1L] == 0 &&
                  abs(m$right[nrow(m)] - 1) < 1e-12 &&
                  all(abs(m$right - m$left - m$probability) < 1e-12) &&
                  identical(m$right[-nrow(m)], m$left[-1L]) &&
                  is.matrix(p$events) && is.logical(p$events) && !anyNA(p$events) &&
                  identical(rownames(p$events), m$id) && !anyDuplicated(m$id) &&
                  is.data.frame(z) && !anyNA(z) &&
                  identical(names(z), c("term", "label", "model", "state", "row", "left", "right")) &&
                  nrow(z) == nrow(m) * length(p$labels) &&
                  identical(z$model, rep(m$id, length(p$labels))) &&
                  identical(z$left, rep(m$left, length(p$labels))) &&
                  identical(z$right, rep(m$right, length(p$labels))) &&
                  identical(z$row, rep(rev(seq_along(p$labels)), each = nrow(m))) &&
                  all(z$label == p$labels[z$row]) && all(z$term %in% colnames(p$events)) &&
                  all((z$state != "excluded") == p$events[cbind(z$model, z$term)]) &&
                  all(z$state %in% names(.model_colours)), "Invalid model cells or probabilities.")
    return(invisible(NULL))
  }
  .plot_require(is.character(data$parameter) && length(data$parameter) == 1L &&
                !is.na(data$parameter), "Missing plot parameter.")
  if (data$kind == "diagnostic") {
    .plot_choice(p$statistic, c("value", "inclusion"), "statistic")
    .plot_require(valid_xy(p$values) &&
                  (p$statistic == "value" || all(p$values$y >= 0 & p$values$y <= 1)),
                  "Invalid diagnostic trace.")
  } else {
    .plot_flag(p$conditional, "conditional")
    .plot_require(finite(p$total) && finite(p$retained) &&
                  length(p$retained) %in% c(1L, length(p$labels)) &&
                  all(p$retained > 0 & p$retained <= p$total) && (p$conditional || all(p$retained == p$total)) &&
                  finite(p$ratio) && length(p$ratio) == 1L && p$ratio > 0 &&
                  (!is.null(p$curves) || !is.null(p$spikes)) &&
                  (is.null(p$curves) || (valid_xy(p$curves) && all(p$curves$y >= 0))) &&
                  (is.null(p$spikes) || (valid_xy(p$spikes) && finite(p$spikes$mass) &&
                    all(p$spikes$mass > 0 & p$spikes$mass <= 1) &&
                    all(p$spikes$y == p$ratio * p$spikes$mass))), "Invalid density or atom data.")
  }
  invisible(NULL)
}

.model_colours <- c(positive = "#3173A2", negative = "#C44932",
                    included = "#303D49", excluded = "#F2F4F6")

.draw_models <- function(p, gg, legend, col, main, xlab, ylab) {
  palette <- .model_colours
  if (!is.null(col)) {
    .plot_require(!is.null(names(col)) && !anyDuplicated(names(col)) &&
                  all(names(col) %in% names(palette)), "Name model colours by inclusion state.")
    palette[names(col)] <- col
  }
  z <- p$cells
  n <- length(p$labels)
  if (gg) {
    .data <- NULL
    chart <- ggplot2::ggplot(z) +
      ggplot2::geom_rect(ggplot2::aes(xmin = .data$left, xmax = .data$right,
        ymin = .data$row - .47, ymax = .data$row + .47, fill = .data$state)) +
      ggplot2::scale_fill_manual(values = palette, name = NULL) +
      ggplot2::scale_y_continuous(breaks = seq_len(n), labels = p$labels) +
      ggplot2::labs(title = main, x = xlab, y = ylab) +
      ggplot2::theme_minimal() +
      ggplot2::theme(legend.position = if (legend) "bottom" else "none")
    attr(chart, "n_rows") <- n
    return(chart)
  }
  graphics::plot(c(0, 1), c(.5, n + .5 + if (legend) .6 else 0), type = "n", yaxt = "n", xaxs = "i",
                 main = main, xlab = xlab, ylab = ylab)
  graphics::rect(z$left, z$row - .47, z$right, z$row + .47, col = palette[z$state], border = NA)
  graphics::axis(2, at = seq_len(n), labels = p$labels, las = 1, tick = FALSE, cex.axis = .8)
  if (legend) graphics::legend("top", legend = names(palette), fill = palette, cex = .8,
                               horiz = TRUE, bty = "n")
  invisible(NULL)
}

.draw_series <- function(p, trace, gg, legend, col, main, xlab, ylab, xlim, ylim) {
  xy <- if (trace) p$values else p$curves
  points <- p$spikes
  dual <- !is.null(points) && !is.null(xy)
  if (is.null(col)) col <- if (length(p$labels) == 1L) "#3173A2" else
    grDevices::hcl.colors(length(p$labels), "Dark 3")
  .plot_require(length(col) %in% c(1L, length(p$labels)), "Supply one colour or one per series.")
  colours <- stats::setNames(rep_len(col, length(p$labels)), p$labels)
  if (is.null(xlim)) xlim <- range(xy$x, points$x)
  if (is.null(ylim)) ylim <- if (trace) {
    if (p$statistic == "inclusion") c(0, 1) else range(xy$y)
  } else c(0, max(1.05 * c(xy$y, points$y)))
  if (gg) {
    .data <- NULL
    chart <- ggplot2::ggplot() +
      ggplot2::scale_colour_manual(values = colours, breaks = p$labels, name = NULL) +
      ggplot2::labs(title = main, x = xlab, y = ylab) +
      ggplot2::coord_cartesian(xlim = xlim, ylim = ylim) +
      ggplot2::theme_minimal() +
      ggplot2::theme(legend.position = if (legend) "bottom" else "none")
    if (!is.null(xy)) {
      layer <- if (trace && !anyDuplicated(xy$group)) ggplot2::geom_point else ggplot2::geom_line
      chart <- chart + layer(data = xy, mapping = ggplot2::aes(x = .data$x, y = .data$y,
        group = .data$group, colour = .data$group))
    }
    if (!is.null(points)) {
      chart <- chart + ggplot2::geom_segment(data = points,
        mapping = ggplot2::aes(x = .data$x, xend = .data$x, y = 0, yend = .data$y, colour = .data$group),
        arrow = grid::arrow(length = grid::unit(2, "mm")))
    }
    if (dual) chart <- chart + ggplot2::scale_y_continuous(
      sec.axis = ggplot2::sec_axis(~ . / p$ratio, name = "Probability"))
    return(chart)
  }
  graphics::plot(xlim, ylim, type = "n", main = main, xlab = xlab, ylab = ylab)
  if (!is.null(xy)) {
    for (group in unique(xy$group)) {
      i <- which(xy$group == group)
      graphics::lines(xy$x[i], xy$y[i], col = colours[group], type = if (length(i) == 1L) "p" else "l")
    }
  }
  if (!is.null(points)) {
    graphics::arrows(points$x, 0, points$x, points$y, col = colours[points$group], length = .08)
  }
  if (dual) {
    ticks <- pretty(ylim / p$ratio)
    graphics::axis(4, at = ticks * p$ratio, labels = ticks)
    graphics::mtext("Probability", side = 4, line = 2)
  }
  if (legend) graphics::legend("topright", legend = p$labels, col = colours, lty = 1, bty = "n")
  invisible(NULL)
}

draw_plot <- function(data, plot_type = "base", ..., main = NULL, xlab = NULL, ylab = NULL,
                      col = NULL, legend = NULL, xlim = NULL, ylim = NULL) {
  .validate_panel(data)
  .plot_choice(plot_type, c("base", "ggplot"), "plot_type")
  if (...length()) .plot_error("Unsupported drawing option.", "RoBMA_unsupported_plot")
  p <- data$payload
  gg <- plot_type == "ggplot"
  if (data$kind %in% c("weightfunction", "pet_peese")) {
    .plot_require(is.null(legend), "Bias plots have no legend option.")
    return(.draw_bias_panel(p, data$kind == "weightfunction", gg, col, main, xlab, ylab, xlim, ylim))
  }
  models <- data$kind == "models"
  trace <- data$kind == "diagnostic"
  if (is.null(legend)) legend <- !models && length(p$labels) > 1L
  .plot_flag(legend, "legend")
  if (models) {
    .plot_require(is.null(xlim) && is.null(ylim), "The model panel has fixed limits.")
    if (is.null(xlab)) xlab <- "Posterior probability"
    return(.draw_models(p, gg, legend, col, main, xlab, ylab))
  }
  if (is.null(xlab)) xlab <- if (trace) "Iteration" else data$parameter
  if (is.null(ylab)) ylab <- if (trace) {
    if (p$statistic == "inclusion") "Inclusion probability" else data$parameter
  } else if (is.null(p$curves)) "Probability" else "Density"
  .draw_series(p, trace, gg, legend, col, main, xlab, ylab, xlim, ylim)
}

plot.brma <- function(x, parameter, parameter_mods, parameter_scale, prior = FALSE,
                      standardized_coefficients = FALSE, conditional = FALSE, output_measure = NULL,
                      transform = NULL, plot_type = "base", dots_prior = NULL,
                      density_method = c("KDE", "qCMDE", "IWMDE"), density_control = NULL,
                      component = "auto", ..., level = NULL, individual = FALSE) {
  .analysis(x)
  if (missing(parameter)) parameter <- NULL
  if (missing(parameter_mods)) parameter_mods <- NULL
  if (missing(parameter_scale)) parameter_scale <- NULL
  if (!is.null(parameter_scale) || standardized_coefficients || !is.null(output_measure) ||
      !is.null(transform) || !is.null(dots_prior) || !is.null(density_control) ||
      !component %in% c("auto","mods") || !is.null(level) || individual) .unsupported("This density display")
  if (!is.null(parameter_mods)) {
    if (!is.null(parameter)) .invalid("Select a moderator only once.")
    parameter <- parameter_mods
  } else if (is.null(parameter)) parameter <- "mu"
  data <- prepare_plot(x, "posterior", parameter, conditional = conditional,
                       prior = prior, density_method = match.arg(density_method))
  draw_plot(data, plot_type, ...)
}

plot.marginal_means.brma <- function(x, parameter, type = NULL, prior = FALSE, plot_type = "base",
                                     dots_prior = NULL, output_measure = NULL, transform = NULL,
                                     density_method = NULL, density_control = NULL, add = FALSE, ...) {
  .analysis(x)
  if (missing(parameter)) parameter <- x$terms[1L]
  if (is.null(density_method)) density_method <- "KDE"
  if (!is.null(dots_prior) || !is.null(output_measure) || !is.null(transform) ||
      !is.null(density_control) || add) .unsupported("This marginal display")
  data <- prepare_plot(x, "marginal_means", parameter, type = type,
                       prior = prior, density_method = density_method)
  draw_plot(data, plot_type, ...)
}

plot_models.brma <- function(x, parameter = NULL, ..., predictor_view = "levels",
                             decreasing = TRUE, plot_type = "base") {
  data <- prepare_plot(x, "models", parameter, predictor_view = predictor_view, decreasing = decreasing)
  draw_plot(data, plot_type, ...)
}

plot_diagnostic.brma <- function(x, parameter = NULL, parameter_mods = NULL, parameter_scale = NULL,
                                 type, plot_type = "base", lags = 30, component = "auto", ...,
                                 statistic = "value", batch_size = NULL) {
  .analysis(x)
  if (!is.null(parameter_scale) || !component %in% c("auto", "mods") || !isTRUE(lags == 30)) {
    .unsupported("This diagnostic display")
  }
  if (!is.null(parameter) && !is.null(parameter_mods)) .invalid("Select a moderator only once.")
  if (is.null(parameter)) parameter <- parameter_mods
  if (missing(type)) .invalid("Supply a diagnostic type.")
  data <- prepare_plot(x, "diagnostic", parameter, type = type, statistic = statistic, batch_size = batch_size)
  draw_plot(data, plot_type, ...)
}

.bias_panel <- function(fit, weights, options) {
  .plot_flag(options$prior, "prior")
  .plot_flag(options$show_data, "show_data")
  if (options$prior) .plot_error("Prior overlays are unavailable.", "RoBMA_unsupported_plot")
  bias <- fit$bias
  accepted <- if (weights) "selection" else c("PET", "PEESE")
  if (!any(bias$kind %in% accepted)) {
    .plot_error("The requested bias component is absent from the model.", "RoBMA_unsupported_plot")
  }
  draws <- fit$draws
  observed <- NULL
  if (weights) {
    .plot_flag(options$rescale_p_values, "rescale_p_values")
    local <- !fit$averaged && length(bias$branches) == 1L
    two <- local && identical(bias$branches[[1L]]$side, "two-sided")
    cuts <- if (two) c(0, bias$branches[[1L]]$steps, 1) else bias$cuts
    ticks <- if (options$rescale_p_values) seq(0, 1, length.out = length(cuts)) else cuts
    columns <- paste0("omega[", seq_len(length(cuts) - 1L), "]")
    .plot_require(all(columns %in% colnames(draws)) && all(diff(cuts) > 0),
                  "The fitted weights do not match the declared bins.")
    omega <- draws[, columns, drop = FALSE]
    limits <- apply(omega, 2L, stats::quantile, probs = c(.025, .975), type = 7L)
    bins <- cbind(low = limits[1L, ], y = colMeans(omega), high = limits[2L, ])
    # The repeated boundaries give a vertical jump at every cut.
    line <- data.frame(x = as.vector(rbind(ticks[-length(ticks)], ticks[-1L])),
                       bins[rep(seq_len(nrow(bins)), each = 2L), , drop = FALSE], row.names = NULL)
    if (options$show_data) {
      z <- fit$y / fit$se
      p <- if (two) 2 * stats::pnorm(-abs(z)) else stats::pnorm(-bias$sign * z)
      observed <- data.frame(p = p, x = stats::approx(cuts, ticks, xout = p)$y)
    }
    return(list(line = line, studies = observed, cuts = cuts, ticks = ticks,
                side = if (two) "two-sided" else "one-sided"))
  }

  .plot_require(!fit$has_mods, "A PET-PEESE plot requires a model without moderators.")
  .plot_require(is.numeric(options$xlim) && length(options$xlim) == 2L &&
                all(is.finite(options$xlim)) && options$xlim[1L] >= 0 && diff(options$xlim) > 0,
                "Use two increasing nonnegative standard errors for xlim.")
  transform <- options$transformation
  if (!is.null(transform)) .plot_choice(transform, "exp", "transformation")
  scale <- if (is.null(transform)) identity else exp
  # Each draw contributes its own line. The inactive bias coefficients are
  # already zero in the fitted coordinates. Compute the order-statistic
  # weights once for all grid points.
  n <- nrow(draws)
  fractions <- seq.int(0L, n) / n
  hd <- vapply(c(.025, .5, .975), function(q) {
    diff(stats::pbeta(fractions, (n + 1) * q, (n + 1) * (1 - q)))
  }, numeric(n))
  hd <- matrix(hd, nrow = n)
  coefficient <- function(name) {
    if (name %in% bias$kind) bias$sign * draws[, name] else 0
  }
  intercept <- draws[, "mu_intercept"]
  pet <- coefficient("PET")
  peese <- coefficient("PEESE")
  x <- seq(options$xlim[1L], options$xlim[2L], length.out = 1000L)
  bands <- vapply(x, function(se) {
    y <- scale(intercept + se * pet + se^2 * peese)
    .plot_require(all(is.finite(y)), "The requested PET-PEESE scale is not finite.")
    as.numeric(crossprod(sort(y), hd))
  }, numeric(3L))
  if (options$show_data) observed <- data.frame(yi = scale(fit$y), sei = fit$se)
  list(line = data.frame(x = x, low = bands[1L, ], y = bands[2L, ], high = bands[3L, ]),
       studies = observed, transformation = transform)
}

.draw_bias_panel <- function(p, weights, gg, col, main, xlab, ylab, xlim, ylim) {
  line <- p$line
  studies <- p$studies
  if (is.null(col)) col <- "#245A87"
  .plot_require(length(col) == 1L, "Choose one line colour.")
  if (is.null(xlab)) xlab <- if (weights) "p-value" else "Standard error"
  if (is.null(ylab)) ylab <- if (weights) "Weight" else if (is.null(p$transformation)) {
    "Effect size"
  } else "Exponentiated effect size"
  if (is.null(xlim)) xlim <- range(line$x)
  if (is.null(ylim)) ylim <- range(c(line$low, line$high, line$y, studies$yi, if (weights) 0))
  if (gg) {
    .data <- NULL
    chart <- ggplot2::ggplot(line) +
      ggplot2::geom_ribbon(ggplot2::aes(x = .data$x, ymin = .data$low, ymax = .data$high),
                           fill = col, alpha = .18) +
      ggplot2::geom_path(ggplot2::aes(x = .data$x, y = .data$y), colour = col) +
      ggplot2::coord_cartesian(xlim = xlim, ylim = ylim) +
      ggplot2::labs(x = xlab, y = ylab, title = main) + ggplot2::theme_minimal()
    if (weights) chart <- chart + ggplot2::scale_x_continuous(breaks = p$ticks, labels = p$cuts)
    if (!is.null(studies)) chart <- chart + if (weights) {
      ggplot2::geom_rug(data = studies, mapping = ggplot2::aes(x = .data$x), sides = "b")
    } else ggplot2::geom_point(data = studies, mapping = ggplot2::aes(x = .data$sei, y = .data$yi))
    return(chart)
  }
  graphics::plot(xlim, ylim, type = "n", main = main, xlab = xlab, ylab = ylab,
                 xaxt = if (weights) "n" else "s")
  graphics::polygon(c(line$x, rev(line$x)), c(line$low, rev(line$high)),
                    col = grDevices::adjustcolor(col, alpha.f = .18), border = NA)
  graphics::lines(line$x, line$y, col = col, lwd = 2)
  if (weights) graphics::axis(1, at = p$ticks, labels = p$cuts)
  if (!is.null(studies)) {
    if (weights) graphics::rug(studies$x) else graphics::points(studies$sei, studies$yi, pch = 16)
  }
  invisible(NULL)
}

plot_weightfunction <- function(x, ...) UseMethod("plot_weightfunction")
plot_pet_peese <- function(x, ...) UseMethod("plot_pet_peese")

plot_weightfunction.brma <- function(x, rescale_p_values = TRUE, prior = FALSE, plot_type = "base",
                                    show_data = TRUE, dots_data = NULL, dots_prior = NULL, ...) {
  .analysis(x)
  if (!is.null(dots_data) || !is.null(dots_prior)) .unsupported("Custom publication weight layers")
  data <- prepare_plot(x, "weightfunction", rescale_p_values = rescale_p_values,
                       prior = prior, show_data = show_data)
  draw_plot(data, plot_type, ...)
}

plot_pet_peese.brma <- function(x, show_data = TRUE, prior = FALSE, plot_type = "base",
                                dots_prior = NULL, ...) {
  .analysis(x)
  if (!is.null(dots_prior)) .unsupported("A custom prior layer")
  .regression_plot(x, show_data, prior, plot_type, ...)
}

.regression_plot <- function(x, show_data, prior, plot_type, ..., transformation = NULL, xlim = c(0, 1)) {
  data <- prepare_plot(x, "pet_peese", show_data = show_data, prior = prior,
                       transformation = transformation, xlim = xlim)
  draw_plot(data, plot_type, ...)
}
