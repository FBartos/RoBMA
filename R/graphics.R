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

# Resolve the location and scale namespaces before selecting a gate. The
# component prefix is meaningful even when both designs contain the term.
.plot_selector <- function(a, parameter, mods = NULL, scale = NULL, component = "auto") {
  .plot_choice(component, c("auto", "location", "mods", "scale", "random", "bias"), "component")
  .plot_require(sum(c(!is.null(parameter), !is.null(mods), !is.null(scale))) <= 1L,
                "Select a parameter only once.")
  if (!is.null(scale)) {
    .plot_require(component %in% c("auto","scale"), "Inconsistent scale selection.")
    parameter <- scale
    component <- "scale"
  }
  if (!is.null(mods)) {
    .plot_require(component %in% c("auto","location","mods"), "Inconsistent moderator selection.")
    parameter <- mods
    component <- "mods"
  }
  if (is.null(parameter)) parameter <- if (component == "scale") "tau" else "mu"
  .plot_require(is.character(parameter) && length(parameter) == 1L && !is.na(parameter),
                "Specify one named plot parameter.")
  if (startsWith(parameter, "log_tau_") || startsWith(parameter, "scale:")) {
    .plot_require(component %in% c("auto","scale"), "Inconsistent scale selection.")
    parameter <- sub("^(log_tau_|scale:)", "", parameter)
    component <- "scale"
  } else if (startsWith(parameter, "mu_")) {
    .plot_require(component %in% c("auto","location","mods"), "Inconsistent location selection.")
    parameter <- substring(parameter, 4L)
    component <- "mods"
  }
  parameter <- gsub("__xXx__", ":", parameter, fixed = TRUE)
  if (component == "scale") {
    if (parameter %in% c("intercept","tau","heterogeneity")) return("tau")
    .plot_require(parameter %in% a$scale$terms, "Unknown scale term.")
    return(paste0("scale:", parameter))
  }
  if (component == "auto" && parameter %in% setdiff(a$scale$terms, "intercept")) {
    .plot_require(!parameter %in% a$design$terms,
                  "Ambiguous term. Select parameter_mods or parameter_scale.")
    return(paste0("scale:", parameter))
  }
  .plot_term(parameter)
}

.plot_values <- function(object, fit, parameter, standardized = FALSE) {
  if (parameter == "rho" && "rho" %in% names(fit$priors)) {
    W <- matrix(1, 1, 1, dimnames = list("rho","rho"))
    out <- bt_project(fit$fit, W, event = "rho")
    out$weights <- W
    out$gate <- out$labels <- "rho"
    return(out)
  }
  shifted <- parameter == "tau" && !is.null(fit$scale) && !standardized &&
    any(bt_basis(fit$scale)[1L, -1L] != 0)
  result <- .display(object, parameter, standardized = standardized || shifted)
  if (shifted) {
    # On the original basis the SD is exp(log(tau) + a weighted slope
    # shift). A continuous active shift can turn a point intercept into a
    # continuous quantity, even when its realized value equals the atom.
    result$values <- .scale_display(fit, FALSE)$tau$values
    coefficients <- bt_basis(fit$scale)[1L, , drop = FALSE]
    colnames(coefficients)[1L] <- "tau"
    result$atom <- bt_project(fit$fit, coefficients)$atom
    result$bounds <- c(0, Inf)
  }
  result
}

.plot_prior_overlay <- function(object, parameter, conditional, standardized) {
  scale <- startsWith(parameter, "scale:")
  if (scale) parameter <- substring(parameter, 7L)
  .prior_panel(object, parameter, list(conditional = conditional, standardized_coefficients = standardized,
                                      component = if (scale) "scale" else if (parameter == "rho") "random" else if (parameter == "tau") "auto" else "mods"))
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
  selected <- vapply(parameter, function(key) {
    if (key %in% terms) key else .plot_selector(fit, key)
  }, "", USE.NAMES = FALSE)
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

  .plot_choice(options$component_view, c("inclusion","individual","type"), "component_view")
  member_labels <- character()
  if ("bias" %in% selected && options$component_view != "inclusion") {
    mechanism <- fit$bias$kind
    member <- fit$draws[first, "bias_indicator"]
    categories <- if (options$component_view == "individual") .model_axes(fit)$bias$labels else mechanism
    targets <- unique(categories)
    ids <- paste0("bias:", seq_along(targets))
    member_labels <- setNames(targets, ids)
    active <- outer(categories[member], targets, "==")
    colnames(active) <- ids
    occupied <- cbind(occupied, active)
    selected <- c(selected[selected != "bias"], ids)
  }
  rows <- list()
  for (term in selected) {
    branch <- term == "bias" || term %in% names(member_labels)
    display <- if (!branch) .plot_values(object, fit, term)
    whole <- branch || (options$predictor_view == "terms" && ncol(display$values) > 1L)
    labels <- if (whole) term else display$labels
    for (j in seq_along(labels)) {
      state <- ifelse(occupied[, term], "included", "excluded")
      if (!whole && term != "tau") {
        med <- vapply(groups, function(i) stats::median(display$values[i, j]), numeric(1))
        state[occupied[, term] & med > 0] <- "positive"
        state[occupied[, term] & med < 0] <- "negative"
      }
      label <- if (term %in% names(member_labels)) member_labels[[term]] else switch(term,
        intercept = "Effect", tau = "Heterogeneity", bias = "Publication bias",
        if (startsWith(term, "scale:")) paste0("Scale: ", labels[j]) else labels[j])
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
.density_panel <- function(object, fit, parameter, conditional, standardized = FALSE) {
  # These layers are summaries of separate populations. Never force
  # heterogeneous conditional rows into the same rectangular projection.
  display <- .plot_values(object, fit, parameter, standardized)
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
    bounds <- if (!is.null(display$bounds)) display$bounds else BayesTools::bt_continuous_support(fit$fit$model,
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
  .plot_choice(options$type, c("trace","density","autocorrelation"), "type")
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
    display <- .plot_values(object, fit, parameter)
    values <- do.call(rbind, lapply(seq_along(display$labels), function(j) {
      data.frame(x = fit$iteration, y = display$values[, j],
                 group = paste(display$labels[j], "chain", fit$chain))
    }))
  }
  if (options$type != "trace") {
    .plot_require(options$statistic == "value", "Only traces support the inclusion statistic.")
    values <- do.call(rbind, lapply(split(values, values$group), function(series) {
      y <- series$y
      .plot_require(length(y) >= 2L && length(unique(y)) > 1L,
                    "Chain densities and autocorrelations require nonconstant draws.")
      if (options$type == "density") {
        curve <- stats::density(y)
        return(data.frame(x = curve$x, y = curve$y, group = series$group[1L]))
      }
      .chart_number(options$lags, "lags", 1)
      .plot_require(options$lags == floor(options$lags), "Use an integer lag count.")
      ac <- stats::acf(y, lag.max = min(options$lags, length(y) - 1L), plot = FALSE)
      data.frame(x = as.numeric(ac$lag), y = as.numeric(ac$acf), group = series$group[1L])
    }))
  }
  rownames(values) <- NULL
  list(labels = unique(values$group), values = values, statistic = options$statistic, type = options$type)
}

# Only named preparation options are accepted. Graphical options are supplied
# at draw time and never become part of a saved result.
prepare_plot <- function(object, kind, parameter = NULL, ...) {
  .plot_choice(kind, c("models", "posterior", "diagnostic", "marginal_means", "weightfunction", "pet_peese", "prior", .chart_kinds), "kind")
  if (kind == "prior") {
    source <- if (inherits(object, "brma")) .analysis(object, allow_prior = TRUE)$source else "prior"
    return(.plot_record(.chart_or(source, "prior"), kind, parameter, .prior_panel(object, parameter, list(...))))
  }
  fit <- .analysis(object)
  if (kind %in% .chart_kinds) {
    return(.plot_record(fit$source, kind, parameter, .chart_prepare(object, kind, parameter, list(...))))
  }
  marginal <- kind == "marginal_means"
  .plot_require(identical(marginal, inherits(object, "marginal_means.brma")),
                "Use a marginal_means result for marginal plots and a fitted analysis otherwise.")
  if (kind %in% c("weightfunction", "pet_peese")) {
    .plot_require(is.null(parameter), "The bias panel displays all branches. Omit parameter.")
  } else if (is.null(parameter) && marginal) parameter <- object$terms[1L]
  if (!is.null(parameter)) {
    .plot_require(is.character(parameter) && length(parameter) > 0L && !anyNA(parameter) &&
                  all(nzchar(parameter)) && (kind == "models" || length(parameter) == 1L),
                  "Select one named parameter or a set of model terms.")
  }
  options <- switch(kind,
    weightfunction = list(prior = FALSE, show_data = TRUE, rescale_p_values = TRUE),
    pet_peese = list(prior = FALSE, show_data = TRUE, transformation = NULL, xlim = c(0, 1)),
    models = list(predictor_view = "levels", decreasing = TRUE, component_view = "inclusion"),
    diagnostic = list(type = "trace", statistic = "value", batch_size = NULL, lags = 30, component = "auto",
                      parameter_mods = NULL, parameter_scale = NULL),
    posterior = list(conditional = FALSE, density_method = "KDE", prior = FALSE, density_control = NULL,
                     component = "auto", parameter_mods = NULL, parameter_scale = NULL, standardized_coefficients = FALSE),
    marginal_means = list(type = NULL, density_method = "KDE", prior = FALSE, density_control = NULL)
  )
  supplied <- list(...)
  if (length(supplied)) {
    if (is.null(names(supplied)) || anyDuplicated(names(supplied)) ||
        any(!names(supplied) %in% names(options))) {
      .plot_error(paste("Unsupported or duplicate preparation option for", kind), "RoBMA_unsupported_plot")
    }
    options[names(supplied)] <- supplied
  }
  if (kind %in% c("diagnostic", "posterior")) {
    parameter <- .plot_selector(fit, parameter, options$parameter_mods, options$parameter_scale, options$component)
  }
  payload <- switch(kind,
    weightfunction = {
      display <- .bias_panel(fit, TRUE, options)
      if (options$prior) {
        display$prior <- .prior_panel(object, "omega",
                                      list(component = "bias", rescale_p_values = options$rescale_p_values))
      }
      display
    },
    pet_peese = .bias_panel(fit, FALSE, options),
    models = .model_panel(object, fit, parameter, options),
    diagnostic = .trace_panel(object, fit, parameter, options),
    {
      .plot_choice(options$density_method, c("KDE", "qCMDE", "IWMDE"), "density_method")
      .plot_flag(options$prior, "prior")

      if (marginal) {
        if (!is.null(options$type)) .plot_choice(options$type, c("averaged", "conditional"), "type")
        conditional <- identical(if (is.null(options$type)) object$type else options$type, "conditional")
      } else {
        conditional <- options$conditional
        .plot_flag(conditional, "conditional")
      }
      .plot_require(!conditional || fit$averaged, "Conditional densities require a model-averaged fit.")
      standardized <- isTRUE(options$standardized_coefficients)
      if (!marginal) .plot_flag(options$standardized_coefficients, "standardized_coefficients")
      result <- if (options$density_method == "KDE") {
        if (!is.null(options$density_control)) .unsupported("Controls for kernel density estimation")
        .density_panel(object, fit, parameter, conditional, standardized)
      } else {
        if ((standardized && parameter != "tau") ||
            (!standardized && parameter == "tau" && !is.null(fit$scale) &&
             any(bt_basis(fit$scale)[1L, -1L] != 0))) {
          .unsupported("A conditional-density estimator on this predictor basis")
        }
        id <- if (!marginal && parameter %in% fit$design$terms &&
                  parameter %in% fit$scale$terms && parameter != "intercept") paste0("mu_", parameter) else parameter
        .posterior_density(object, id, conditional, options$density_method, options$density_control)
      }
      if (options$prior) {
        prior <- .plot_prior_overlay(object, parameter, conditional, standardized)
        result <- .overlay_prior(result, prior)
      }
      result
    }
  )
  .plot_record(fit$source, kind, parameter, payload)
}

.plot_record <- function(source, kind, parameter, payload) {
  data <- structure(list(version = 1L, source = source, kind = kind,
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
  .plot_choice(data$kind, c("models", "posterior", "diagnostic", "marginal_means", "weightfunction", "pet_peese", "prior", .chart_kinds), "kind")
  p <- data$payload
  if (data$kind %in% .chart_kinds) return(.chart_valid(data$kind, p))
  if (data$kind == "prior") return(.validate_prior_panel(p))
  finite <- function(x) is.numeric(x) && length(x) > 0L && all(is.finite(x))
  valid_xy <- function(x) is.data.frame(x) && finite(x$x) && finite(x$y) &&
    is.character(x$group) && all(x$group %in% p$labels)
  if (data$kind %in% c("weightfunction", "pet_peese")) {
    line <- p$line
    .plot_require(is.data.frame(line) && identical(names(line), c("x", "low", "y", "high")) &&
                  all(vapply(line, finite, logical(1))) && !is.unsorted(line$x) &&
                  all(line$low <= line$high), "Invalid bias curve.")
    if (data$kind == "weightfunction") {
      if (!is.null(p$prior)) {
        .validate_prior_panel(p$prior)
        .plot_require(identical(p$prior$cuts, p$cuts) && identical(p$prior$ticks, p$ticks),
                      "Prior and posterior must use the same weight intervals.")
      }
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
    if (!is.null(p$prior)) .validate_prior_panel(p$prior)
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
  dual <- (!is.null(points) || !is.null(p$prior$spikes)) && (!is.null(xy) || !is.null(p$prior$curves))
  if (is.null(col)) col <- if (length(p$labels) == 1L) "#3173A2" else
    grDevices::hcl.colors(length(p$labels), "Dark 3")
  .plot_require(length(col) %in% c(1L, length(p$labels)), "Supply one colour or one per series.")
  colours <- stats::setNames(rep_len(col, length(p$labels)), p$labels)
  if (is.null(xlim)) xlim <- range(xy$x, points$x, p$prior$curves$x, p$prior$spikes$x)
  if (is.null(ylim)) ylim <- if (trace) {
    if (p$statistic == "inclusion") c(0, 1) else range(xy$y)
  } else c(0, max(1.05 * c(xy$y, points$y, p$prior$curves$y, p$prior$spikes$y)))
  if (gg) {
    .data <- NULL
    chart <- ggplot2::ggplot() +
      ggplot2::scale_colour_manual(values = colours, breaks = p$labels, name = NULL) +
      ggplot2::labs(title = main, x = xlab, y = ylab) +
      ggplot2::coord_cartesian(xlim = xlim, ylim = ylim) +
      ggplot2::theme_minimal() +
      ggplot2::theme(legend.position = if (legend) "bottom" else "none")
    if (!is.null(p$prior)) chart <- chart + .series_layers(p$prior, TRUE, "grey55", 2)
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
  if (!is.null(p$prior)) .series_layers(p$prior, FALSE, "grey55", 2)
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
  if (data$kind %in% .chart_kinds) {
    return(.chart_draw(data$kind, data$payload, plot_type, main, xlab, ylab, col, legend, xlim, ylim, list(...)))
  }
  if (data$kind == "prior") {
    return(.draw_prior_panel(data$payload, plot_type, main = main, xlab = xlab, ylab = ylab,
      col = col, legend = legend, xlim = xlim, ylim = ylim, ...))
  }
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
  if (is.null(xlab)) xlab <- if (trace) {
    switch(p$type, density = data$parameter, autocorrelation = "Lag", "Iteration")
  } else data$parameter
  if (is.null(ylab)) ylab <- if (trace) {
    switch(p$type, density = "Density", autocorrelation = "Autocorrelation",
           if (p$statistic == "inclusion") "Inclusion probability" else data$parameter)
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
  if (!is.null(output_measure) || !is.null(transform) || !is.null(dots_prior) ||
      !is.null(level) || individual) .unsupported("This density display")
  data <- prepare_plot(x, "posterior", parameter, conditional = conditional, component = component,
                       parameter_mods = parameter_mods, parameter_scale = parameter_scale,
                       standardized_coefficients = standardized_coefficients,
                       prior = prior, density_method = match.arg(density_method), density_control = density_control)
  draw_plot(data, plot_type, ...)
}

plot.marginal_means.brma <- function(x, parameter, type = NULL, prior = FALSE, plot_type = "base",
                                     dots_prior = NULL, output_measure = NULL, transform = NULL,
                                     density_method = NULL, density_control = NULL, add = FALSE, ...) {
  .analysis(x)
  if (missing(parameter)) parameter <- x$terms[1L]
  if (is.null(density_method)) density_method <- "KDE"
  if (!is.null(dots_prior) || !is.null(output_measure) || !is.null(transform) ||
      add) .unsupported("This marginal display")
  data <- prepare_plot(x, "marginal_means", parameter, type = type,
                       prior = prior, density_method = density_method, density_control = density_control)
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
  if (missing(type)) .invalid("Supply a diagnostic type.")
  data <- prepare_plot(x, "diagnostic", parameter, type = type, statistic = statistic,
                       component = component, parameter_mods = parameter_mods, parameter_scale = parameter_scale,
                       batch_size = batch_size, lags = lags)
  draw_plot(data, plot_type, ...)
}

.bias_panel <- function(fit, weights, options) {
  .plot_flag(options$prior, "prior")
  .plot_flag(options$show_data, "show_data")
  if (options$prior && !weights) .unsupported("A PET-PEESE prior overlay")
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
  if (is.null(ylim)) {
    values <- c(line$low, line$high, line$y, p$prior$line$low, p$prior$line$high, p$prior$line$y,
                studies$yi, if (weights) 0)
    ylim <- range(values[is.finite(values)])
  }
  if (gg) {
    .data <- NULL
    chart <- ggplot2::ggplot(line)
    if (!is.null(p$prior)) chart <- chart +
      ggplot2::geom_ribbon(data = p$prior$line, ggplot2::aes(x = .data$x, ymin = .data$low, ymax = .data$high),
                           fill = "grey65", alpha = .18) +
      ggplot2::geom_path(data = p$prior$line, ggplot2::aes(x = .data$x, y = .data$y), colour = "grey50", linetype = 2)
    chart <- chart +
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
  if (!is.null(p$prior)) {
    ref <- p$prior$line
    graphics::polygon(c(ref$x, rev(ref$x)), c(ref$low, rev(ref$high)),
                      col = grDevices::adjustcolor("grey65", alpha.f = .18), border = NA)
    graphics::lines(ref$x, ref$y, col = "grey50", lty = 2)
  }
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

.overlay_prior <- function(p, prior) {
  .validate_prior_panel(prior)
  .plot_require(!is.null(prior$curves) || !is.null(prior$spikes),
                "A prior overlay requires a coefficient distribution.")
  peaks <- c(p$curves$y, prior$curves$y)
  atoms <- c(p$spikes$mass, prior$spikes$mass)
  ratio <- if (length(peaks) && length(atoms)) max(peaks) / max(atoms) else 1
  p$ratio <- prior$ratio <- ratio
  if (!is.null(p$spikes)) p$spikes$y <- p$spikes$mass * ratio
  if (!is.null(prior$spikes)) prior$spikes$y <- prior$spikes$mass * ratio
  p$prior <- prior
  p
}

.series_layers <- function(p, gg, col, lty = 1, lwd = 1) {
  xy <- p$curves
  pt <- p$spikes
  if (gg) {
    .data <- NULL
    line <- if (!is.null(xy)) ggplot2::geom_line(data = xy, mapping = ggplot2::aes(
      x = .data$x, y = .data$y, group = .data$group), colour = col, linetype = lty,
      linewidth = lwd / 2, inherit.aes = FALSE)
    dots <- if (!is.null(pt)) ggplot2::geom_segment(data = pt, mapping = ggplot2::aes(
      x = .data$x, xend = .data$x, yend = .data$y), y = 0, colour = col, linetype = lty,
      linewidth = lwd / 2, inherit.aes = FALSE, arrow = grid::arrow(length = grid::unit(2, "mm")))
    return(Filter(Negate(is.null), list(line, dots)))
  }
  for (label in unique(xy$group)) {
    i <- xy$group == label
    graphics::lines(xy$x[i], xy$y[i], col = col, lty = lty, lwd = lwd)
  }
  if (!is.null(pt)) graphics::arrows(pt$x, 0, pt$x, pt$y, col = col, lty = lty, lwd = lwd, length = .08)
  invisible(NULL)
}

.overlay_series <- function(record, plot_type = "base", col = "black", lty = 1, lwd = 1, ...) {
  .no_dots(...)
  .plot_choice(plot_type, c("base","ggplot"), "plot_type")
  p <- record$payload
  if (!is.null(p$spikes) && !is.null(p$curves)) {
    .unsupported("A mixed-density overlay without a shared secondary probability scale")
  }
  .series_layers(p, plot_type == "ggplot", col, lty, lwd)
}

lines.brma <- function(x, parameter = NULL, parameter_mods = NULL, parameter_scale = NULL, prior = FALSE,
                       standardized_coefficients = FALSE, conditional = FALSE, output_measure = NULL,
                       transform = NULL, plot_type = "base", dots_prior = NULL,
                       density_method = c("KDE","qCMDE","IWMDE"), density_control = NULL,
                       component = "auto", ..., level = NULL) {
  .analysis(x)
  if (!is.null(output_measure) ||
      !is.null(transform) || !is.null(dots_prior) || !is.null(level)) {
    .unsupported("This overlay selection")
  }
  parameter <- .plot_selector(.analysis(x), parameter, parameter_mods, parameter_scale, component)
  if (!is.null(parameter_mods)) component <- "mods"
  record <- if (prior) {
    list(payload = .plot_prior_overlay(x, parameter, conditional, standardized_coefficients))
  } else prepare_plot(x, "posterior", parameter, conditional = conditional,
                      component = if (startsWith(parameter, "scale:")) "scale" else component,
                      standardized_coefficients = standardized_coefficients,
                      density_method = match.arg(density_method), density_control = density_control)
  .overlay_series(record, plot_type, ...)
}

lines.marginal_means.brma <- function(x, parameter, prior = FALSE, ...) {
  .analysis(x)
  if (missing(parameter)) parameter <- x$terms[1L]
  .overlay_series(prepare_plot(x, if (prior) "prior" else "marginal_means", parameter), ...)
}

plot_diagnostic_trace <- function(x, ...) UseMethod("plot_diagnostic_trace")
plot_diagnostic_density <- function(x, ...) UseMethod("plot_diagnostic_density")
plot_diagnostic_autocorrelation <- function(x, ...) UseMethod("plot_diagnostic_autocorrelation")

plot_diagnostic_trace.brma <- function(x, parameter = NULL, parameter_mods = NULL, parameter_scale = NULL,
                                       type = "trace", plot_type = "base", lags = 30, component = "auto", ...,
                                       statistic = "value", batch_size = NULL) {
  plot_diagnostic(x, parameter, parameter_mods, parameter_scale, type, plot_type, lags, component, ...,
                  statistic = statistic, batch_size = batch_size)
}

plot_diagnostic_density.brma <- function(x, parameter = NULL, parameter_mods = NULL, parameter_scale = NULL,
                                         type = "density", plot_type = "base", lags = 30, component = "auto", ...) {
  plot_diagnostic(x, parameter, parameter_mods, parameter_scale, type, plot_type, lags, component, ...)
}

plot_diagnostic_autocorrelation.brma <- function(x, parameter = NULL, parameter_mods = NULL,
                                                 parameter_scale = NULL, type = "autocorrelation",
                                                 plot_type = "base", lags = 30, component = "auto", ...) {
  plot_diagnostic(x, parameter, parameter_mods, parameter_scale, type, plot_type, lags, component, ...)
}

plot_models.default <- function(x, ...) .unsupported("Model probabilities for this object")
plot_models.RoBMA <- function(x, parameter = NULL, component = "auto", predictor_view = "levels",
                              component_view = "inclusion", group_labels = FALSE, labels = NULL,
                              decreasing = TRUE, separator_probability, model_ticks = TRUE,
                              col = NULL, col_bias = NULL, legend = FALSE, legend_position = "bottom",
                              plot_type = "base", ...) {
  .analysis(x)
  if (group_labels || !is.null(labels) ||
      !missing(separator_probability) || !model_ticks || !is.null(col_bias) || legend_position != "bottom") {
    .unsupported("This model panel layout")
  }
  if (component != "auto" && !is.null(parameter)) {
    fit <- .analysis(x)
    parameter <- vapply(parameter, function(key) .plot_selector(fit, key, component = component), "")
  }
  panel <- prepare_plot(x, "models", parameter, component_view = component_view,
                        predictor_view = predictor_view, decreasing = decreasing)
  draw_plot(panel, plot_type, ..., legend = legend, col = col)
}
