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
  if (is.null(parameter)) {
    parameter <- switch(component, scale = , random = "tau", bias = "bias", a$design$terms[1L])
    if (component == "auto") component <- "mods"
  }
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
  if (parameter == "weightfunction") parameter <- "omega"
  if (length(a$mv$switches) && parameter == "tau_total") parameter <- "tau"
  if (component == "bias" || parameter %in% c("PET","PEESE","omega","bias")) {
    .plot_require(component %in% c("auto", "bias") && !is.null(a$bias) &&
                  (parameter == "bias" || parameter %in% a$bias$kind ||
                   (parameter == "omega" && "selection" %in% a$bias$kind)),
                  "Choose a declared bias coefficient or the bias indicator.")
    return(parameter)
  }
  if (component == "random") {
    .plot_require(.random_coordinate(parameter) || !is.null(.random_id(a, parameter)) ||
                  parameter %in% c("tau", "heterogeneity"),
                  "Unknown random-effect target.")
  }
  if (component %in% c("mods", "location")) {
    .plot_require(.plot_term(parameter) %in% a$design$terms, "Unknown moderator term.")
  }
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

.bias_values <- function(fit, parameter) {
  block <- .bias_blocks(fit)[[parameter]]
  .plot_require(!is.null(block), "This bias parameter is not present.")
  branch <- fit$draws[, "bias_indicator"]
  support <- lapply(colnames(block$values), function(key) .bias_support(fit$bias, key))
  atom <- vapply(support, function(s) !is.na(s[branch, "point"]), logical(length(branch)))
  bounds <- lapply(support, function(s) {
    intervals <- s[is.na(s[, "point"]), c("lower", "upper"), drop = FALSE]
    if (!nrow(intervals)) return(NULL)
    ordered <- intervals[order(intervals[, 1L]), , drop = FALSE]
    .plot_require(all(ordered[-1L, 1L] <= cummax(ordered[, 2L])[-nrow(ordered)]),
                  "A kernel cannot span gaps in a bias coefficient's continuous support.")
    range(ordered)
  })
  list(labels = block$labels, values = block$values, atom = matrix(atom, nrow(block$values)),
       bounds = bounds, included = matrix(block$event, nrow(block$values), ncol(block$values)))
}

.plot_values <- function(object, fit, parameter, standardized = FALSE) {
  if (parameter == "tau" && length(fit$mv$switches)) {
    events <- fit$events[, fit$mv$switches, drop = FALSE]
    n <- rowSums(events)
    values <- .total_sd(fit, fit$draws[, "tau"])
    law <- fit$priors$tau
    # A fixed slab remains an atom when both terms are included. With
    # just one term the allocation is continuous.
    atom <- n == 0L | (n == 2L & law$distribution == "point")
    return(list(labels = "tau_total", values = matrix(values, ncol = 1L), atom = matrix(atom, ncol = 1L),
                bounds = list(c(0, law$upper)), included = matrix(n > 0L, ncol = 1L)))
  }
  if (!is.null(.random_id(fit, parameter))) {
    target <- .target(object, parameter, standardized)
    result <- bt_project(fit$fit, target$weights, event = target$gate)
    result$labels <- rownames(target$weights)
    result$weights <- target$weights
    result$gate <- target$gate
    result$defined <- target$defined
    return(result)
  }
  if (parameter %in% c("PET","PEESE","omega")) return(.bias_values(fit, parameter))
  if (parameter == "bias") .plot_error("Select a bias coefficient or use a bias indicator trace.")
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
    result$bounds <- list(c(0, Inf))
  }
  result
}

.plot_prior_overlay <- function(object, parameter, conditional, standardized) {
  if (parameter == "tau" && length(.analysis(object, allow_prior = TRUE)$mv$switches)) {
    .unsupported("A prior overlay on the independently gated total SD")
  }
  scale <- startsWith(parameter, "scale:")
  if (scale) parameter <- substring(parameter, 7L)
  .prior_panel(object, parameter, list(conditional = conditional, standardized_coefficients = standardized,
                                      component = if (scale) "scale" else if (parameter %in% c("PET","PEESE","omega")) "bias" else
                                        if (parameter == "rho") "random" else if (parameter == "tau") "auto" else "mods"))
}

# Group before choosing any display rows. Even visually identical columns
# can represent different joint models through a hidden indicator.
.model_views <- function(fit, selected, choice, allowed, name) {
  .plot_require(is.character(choice) && length(choice) > 0L && all(choice %in% allowed),
                paste("Invalid", name))
  if (is.null(names(choice))) {
    .plot_require(length(choice) == 1L, paste("Name each", name, "override."))
    return(setNames(rep(choice, length(selected)), selected))
  }
  keys <- vapply(names(choice), function(key) .plot_selector(fit, key), "", USE.NAMES = FALSE)
  .plot_require(all(keys %in% selected) && !anyDuplicated(keys),
                paste("Specify", name, "once per selected component."))
  result <- setNames(rep(allowed[1L], length(selected)), selected)
  result[keys] <- choice
  result
}

.model_panel <- function(object, fit, parameter, options) {
  .plot_require(fit$averaged, "Model probabilities require a model-averaged fit.")
  .plot_flag(options$decreasing, "decreasing")
  .plot_choice(options$component, c("auto","mods","location","scale","random","bias"), "component")
  events <- fit$events
  terms <- colnames(events)
  switches <- fit$mv$switches
  if (is.null(parameter) && length(fit$mv$structure$laws)) {
    terms <- setdiff(terms, names(fit$mv$structure$laws))
  }
  if (length(switches)) events[, "tau"] <- .heterogeneity_event(fit)
  selected <- if (is.null(parameter)) {
    switch(options$component,
      auto = terms, scale = intersect(terms, c("tau", paste0("scale:", fit$scale$terms))),
      mods = , location = intersect(terms, fit$design$terms),
      random = intersect(terms, c("rho", switches)), bias = intersect(terms, "bias"))
  } else vapply(parameter, function(key) {
    .plot_selector(fit, key, component = options$component)
  }, "", USE.NAMES = FALSE)
  .plot_require(length(selected) > 0L && !anyDuplicated(selected) && all(selected %in% terms),
                "Select distinct fitted model terms.")
  components <- intersect(selected, c("intercept","tau","rho","bias", switches))
  component_view <- .model_views(fit, components, options$component_view,
                                 c("inclusion","individual","type"), "component_view")
  predictor_view <- .model_views(fit, setdiff(selected, components), options$predictor_view,
                                 c("levels", "terms"), "predictor_view")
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

  member_labels <- character()
  axes <- .model_axes(fit)
  states <- .model_states(fit)[first, , drop = FALSE]
  ordered <- character()
  for (term in selected) {
    individual <- term %in% components && component_view[[term]] == "individual" && !(term == "tau" && length(switches))
    grouped <- term == "bias" && component_view[[term]] == "type"
    if (!individual && !grouped) {
      ordered <- c(ordered, term)
      next
    }
    categories <- if (grouped) {
      ifelse(fit$bias$kind %in% c("PET","PEESE"), "PET/PEESE", fit$bias$kind)
    } else axes[[term]]$labels
    targets <- unique(categories)
    ids <- paste0(term, ":", seq_along(targets))
    current <- match(states[, term], axes[[term]]$states)
    active <- outer(categories[current], targets, "==")
    colnames(active) <- ids
    occupied <- cbind(occupied, active)
    label <- switch(term, intercept = "Effect", tau = "Heterogeneity", rho = "Allocation", "Bias")
    member_labels <- c(member_labels, setNames(paste0(label, ": ", targets), ids))
    ordered <- c(ordered, ids)
  }
  rows <- list()
  for (term in ordered) {
    branch <- term == "bias" || term %in% c(names(member_labels), switches) || (term == "tau" && length(switches) > 0)
    display <- if (!branch) .plot_values(object, fit, term, standardized = TRUE)
    whole <- branch || (term %in% names(predictor_view) && predictor_view[[term]] == "terms" &&
                        ncol(display$values) > 1L)
    labels <- if (whole) term else display$labels
    for (j in seq_along(labels)) {
      state <- ifelse(occupied[, term], "included", "excluded")
      if (!whole && !term %in% c("tau", "rho") && !(term %in% components && component_view[[term]] == "type")) {
        med <- vapply(groups, function(i) stats::median(display$values[i, j]), numeric(1))
        state[occupied[, term] & med > 0] <- "positive"
        state[occupied[, term] & med < 0] <- "negative"
      }
      label <- if (term %in% names(member_labels)) member_labels[[term]] else switch(term,
        intercept = "Effect", tau = "Heterogeneity", bias = "Publication bias",
        if (startsWith(term, "scale:")) paste0("Scale: ", labels[j]) else labels[j])
      if (term %in% switches) label <- paste0("tau(", names(switches)[match(term, switches)], ")")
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
    if (!is.null(display$defined)) keep <- keep & display$defined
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
    bounds <- if (!is.null(display$bounds)) display$bounds[[j]] else BayesTools::bt_continuous_support(
      fit$fit$model, .contrast_row(display$weights, j), conditional, display$gate)
    grid <- .kernel_grid(continuous, bounds)
    lines[[length(lines) + 1L]] <- data.frame(x = grid$x, y = grid$y * (length(continuous) / n),
                                             group = label)
  }
  curves <- do.call(rbind, lines)
  points <- do.call(rbind, spikes)
  ratio <- if (length(lines) && length(spikes)) max(curves$y) / max(points$mass) else 1
  if (length(spikes)) points$y <- ratio * points$mass
  list(labels = display$labels, curves = curves, spikes = points, ratio = ratio,
       conditional = conditional || (!is.null(display$defined) && !all(display$defined)),
       retained = if (length(unique(retained)) == 1L) retained[1L] else retained,
       total = nrow(fit$draws))
}

# Indicators describe joint model states. A switch is a change between
# consecutive rows of the same chain and batch, including switches between
# two mechanisms in the same inclusion class.
.indicator_traces <- function(fit, term, statistic, width) {
  .plot_require(fit$averaged && term %in% colnames(fit$events),
                "Indicator traces require a model-averaged term.")
  axis <- .model_axes(fit)[[term]]
  .plot_require(length(axis$states) > 1L, "This term has no sampled indicator.")
  state <- .model_states(fit)[, term]
  switching <- statistic == "switching"
  minimum <- if (switching) 2L else 1L
  if (!is.null(width)) {
    .plot_require(is.numeric(width) && length(width) == 1L && is.finite(width) &&
                  width >= minimum && width == floor(width),
                  paste("Supply an integer batch_size of at least", minimum))
  }
  chains <- split(seq_along(fit$chain), fit$chain)
  shortest <- min(lengths(chains))
  .plot_require(shortest >= minimum, "At least two draws per chain are needed to measure switches.")
  target <- shortest / min(shortest %/% minimum, max(2, round(sqrt(shortest))))
  binary <- length(axis$states) == 2L && (term != "bias" || sum(fit$bias$alternative) == 1L)
  individual <- statistic == "component" && !binary
  traces <- lapply(chains, function(rows) {
    n <- length(rows)
    index <- seq_len(n) - 1L
    count <- max(1L, min(n %/% minimum, round(n / target)))
    batch <- if (is.null(width)) floor(index * count / n) else index %/% width
    sets <- split(rows, batch)
    sets <- sets[lengths(sets) >= minimum]
    x <- vapply(sets, function(i) mean(fit$iteration[i]), 0)
    label <- paste("Chain", fit$chain[rows[1L]])
    series <- function(event, group) {
      y <- vapply(sets, function(i) {
        if (switching) mean(diff(state[i]) != 0L) else mean(event[i])
      }, 0)
      data.frame(x = unname(x), y = unname(y), group = group)
    }
    if (!individual) return(series(fit$events[, term], label))
    do.call(rbind, lapply(seq_along(axis$states), function(j) {
      series(state == axis$states[j], paste(axis$labels[j], label))
    }))
  })
  do.call(rbind, traces)
}

.random_coordinate <- function(parameter) {
  startsWith(parameter, "tau(") || startsWith(parameter, "rho(")
}

.diagnostic_values <- function(object, fit, parameter) {
  id <- .random_id(fit, parameter)
  if (!.random_coordinate(parameter) && is.null(id)) return(.plot_values(object, fit, parameter))
  coordinates <- .random_quantities(fit)
  label <- if (is.null(id) || is.null(fit$mv$structure$cor_label)) parameter else fit$mv$structure$cor_label
  .plot_require(label %in% colnames(coordinates), "Select a fitted random coordinate by its summary label.")
  value <- coordinates[, label, drop = FALSE]
  if (anyNA(value)) .unsupported("A trace with undefined correlations outside the positive-SD branches")
  list(labels = label, values = value)
}

.trace_panel <- function(object, fit, parameter, options) {
  .plot_choice(options$type, c("trace","density","autocorrelation"), "type")
  .plot_choice(options$statistic, c("inclusion", "component", "switching", "value"), "statistic")
  if (options$statistic != "value") {
    .plot_require(options$type == "trace", "Only traces support indicator statistics.")
    values <- .indicator_traces(fit, .plot_term(parameter), options$statistic, options$batch_size)
  } else {
    .plot_require(is.null(options$batch_size), "batch_size applies only to indicator traces.")
    display <- .diagnostic_values(object, fit, parameter)
    coordinates <- seq_along(display$labels)
    if (parameter == "omega" && options$type != "trace") {
      fixed <- vapply(colnames(display$values), function(id) .fixed_coordinate(fit, id), logical(1))
      coordinates <- coordinates[!fixed]
      .plot_require(length(coordinates) > 0L, "All selection weights are fixed.")
    }
    values <- do.call(rbind, lapply(coordinates, function(j) {
      data.frame(x = fit$iteration, y = display$values[, j],
                 group = paste(display$labels[j], "chain", fit$chain))
    }))
  }
  if (options$type != "trace") {
    values <- do.call(rbind, lapply(split(values, values$group), function(series) {
      y <- series$y
      .plot_require(length(y) >= 2L && length(unique(y)) > 1L,
                    "Chain densities and autocorrelations require nonconstant draws.")
      if (options$type == "density") {
        curve <- stats::density(y)
        return(data.frame(x = curve$x, y = curve$y, group = series$group[1L]))
      }
      .chart_number(options$lags, "lags", 0)
      .plot_require(options$lags == floor(options$lags) && options$lags < length(y),
                    "Use a nonnegative integer lag count shorter than each retained chain.")
      ac <- stats::acf(y, lag.max = options$lags, plot = FALSE)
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
    models = list(predictor_view = "levels", decreasing = TRUE, component_view = "inclusion", component = "auto"),
    diagnostic = list(type = "trace", statistic = "value", batch_size = NULL, lags = 30, component = "auto",
                      parameter_mods = NULL, parameter_scale = NULL),
    posterior = list(conditional = FALSE, density_method = "KDE", prior = FALSE, density_control = NULL,
                     output_measure = NULL, transform = NULL, level = NULL, individual = FALSE,
                     component = "auto", parameter_mods = NULL, parameter_scale = NULL, standardized_coefficients = FALSE),
    marginal_means = list(type = NULL, density_method = "KDE", prior = FALSE, density_control = NULL,
                          output_measure = NULL, transform = NULL)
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
        if (standardized || parameter %in% c("PET","PEESE","omega","bias") ||
            (parameter == "tau" && length(fit$mv$switches) > 0L) ||
          (parameter == "tau" && !is.null(fit$scale) &&
             any(bt_basis(fit$scale)[1L, -1L] != 0))) {
          .unsupported("A conditional-density estimator on this predictor basis")
        }
        id <- if (!marginal && parameter %in% fit$design$terms &&
                  parameter %in% fit$scale$terms && parameter != "intercept") paste0("mu_", parameter) else parameter
        .posterior_density(object, id, conditional, options$density_method, options$density_control)
      }
      if (options$prior) {
        if (parameter == "omega") .unsupported("A prior on the weight density. Use plot_weightfunction(prior = TRUE)")
        prior <- .plot_prior_overlay(object, parameter, conditional, standardized)
        result <- .overlay_prior(result, prior)
      }
      if (!marginal) result <- .factor_series(result, fit, parameter, options$level, options$individual)
      .transform_posterior(result, object, parameter, options$output_measure, options$transform)
    }
  )
  .plot_record(fit$source, kind, parameter, payload)
}

.density_subset <- function(panel, index) {
  if (length(panel$retained) > 1L) panel$retained <- panel$retained[index]
  panel$labels <- panel$labels[index]
  if (!is.null(panel$levels)) panel$levels <- panel$levels[index]
  for (field in c("curves", "spikes")) {
    block <- panel[[field]]
    if (is.null(block)) next
    block <- block[block$group %in% panel$labels, , drop = FALSE]
    panel[[field]] <- if (nrow(block)) block
  }
  if (!is.null(panel$prior)) panel$prior <- .density_subset(panel$prior, index)
  panel
}

.factor_series <- function(panel, fit, parameter, level, individual) {
  .plot_flag(individual, "individual")
  if (is.null(level) && !individual) return(panel)
  scale <- startsWith(parameter, "scale:")
  design <- if (scale) fit$scale else fit$design
  term <- if (scale) substring(parameter, 7L) else parameter
  available <- design$levels[[term]]
  .plot_require(length(available) > 0L, "Use a factor term to select levels or separate figures.")
  panel$levels <- available[rowSums(abs(design$contrasts[[term]])) > 0]
  .plot_require(length(panel$levels) == length(panel$labels), "The factor display needs a single factor term.")
  panel$individual <- individual
  if (is.null(level)) return(panel)
  .plot_require(is.character(level) && length(level) > 0L && !anyDuplicated(level) &&
                all(level %in% panel$levels), "Select distinct, estimable factor levels.")
  .density_subset(panel, match(level, panel$levels))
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
    .plot_choice(p$statistic, c("value", "inclusion", "component", "switching"), "statistic")
    .plot_choice(p$type, c("trace", "density", "autocorrelation"), "type")
    .plot_require(valid_xy(p$values) && (p$type == "trace" || p$statistic == "value") &&
                  (p$type != "density" || all(p$values$y >= 0)) &&
                  (p$statistic == "value" || all(p$values$y >= 0 & p$values$y <= 1)),
                  "Invalid diagnostic trace.")
  } else {
    .plot_flag(p$conditional, "conditional")
    if (!is.null(p$prior)) {
      .validate_prior_panel(p$prior)
      .plot_require(identical(p$ratio, p$prior$ratio), "The prior and posterior must share an atom scale.")
    }
    if (!is.null(p$levels)) {
      .plot_flag(p$individual, "individual")
      .plot_require(is.character(p$levels) && !anyNA(p$levels) && !anyDuplicated(p$levels) &&
                    length(p$levels) == length(p$labels), "Invalid factor levels.")
    }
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
                 main = main, xlab = xlab, ylab = .chart_or(ylab, ""))
  graphics::rect(z$left, z$row - .47, z$right, z$row + .47, col = palette[z$state], border = NA)
  available <- graphics::par("mai")[2L] - if (is.null(ylab)) .12 else .32
  width <- max(graphics::strwidth(p$labels, units = "inches"))
  size <- min(.8, max(.35, available / width))
  graphics::axis(2, at = seq_len(n), labels = p$labels, las = 1, tick = FALSE,
                 mgp = c(2, .4, 0), cex.axis = size)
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
    if (p$statistic != "value") c(0, 1) else range(xy$y)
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
    graphics::axis(4, at = ticks * p$ratio, labels = ticks, mgp = c(2, .5, 0), cex.axis = .85)
    graphics::mtext("Probability", side = 4, line = 1.25, cex = .85)
  }
  if (legend) graphics::legend("topright", legend = p$labels, col = colours, lty = 1, bty = "n")
  invisible(NULL)
}

# Explicit axis limits let independently prepared overlays use the same
# probability scale without reading or mutating the active graphics device.
.shared_scale <- function(panel, ylim, ylim2) {
  valid <- function(x) is.numeric(x) && length(x) == 2L && all(is.finite(x)) && x[1L] == 0 && x[2L] > 0
  .plot_require(valid(ylim) && valid(ylim2),
                "Supply matching ylim and ylim2 starting at zero for mixed-density overlays.")
  panel$ratio <- ylim[2L] / ylim2[2L]
  .plot_require(is.finite(panel$ratio) && panel$ratio > 0, "Invalid secondary probability scale.")
  if (!is.null(panel$spikes)) panel$spikes$y <- panel$spikes$mass * panel$ratio
  if (!is.null(panel$prior)) panel$prior <- .shared_scale(panel$prior, ylim, ylim2)
  panel
}

draw_plot <- function(data, plot_type = "base", ..., main = NULL, xlab = NULL, ylab = NULL,
                      col = NULL, legend = NULL, xlim = NULL, ylim = NULL, add = FALSE) {
  .validate_panel(data)
  .plot_choice(plot_type, c("base", "ggplot"), "plot_type")
  .plot_flag(add, "add")
  if (data$kind %in% c("zplot", "zplot_hist", "zplot_lines")) {
    return(.chart_draw(data$kind, data$payload, plot_type, main, xlab, ylab, col, legend,
                       xlim, ylim, list(add = add, ...)))
  }
  if (add) {
    .plot_require(data$kind %in% c("posterior", "prior", "marginal_means") &&
                  !isTRUE(data$payload$individual), "Only a single coefficient display can be overlaid.")
    .plot_require(is.null(main) && is.null(xlab) && is.null(ylab) && is.null(xlim) && is.null(legend),
                  "Apply titles, labels, horizontal limits and legends to the main plot.")
    return(.overlay_series(data, plot_type, col = .chart_or(col, "black"), ylim = ylim, ...))
  }
  if (data$kind %in% .chart_kinds) {
    return(.chart_draw(data$kind, data$payload, plot_type, main, xlab, ylab, col, legend, xlim, ylim, list(...)))
  }
  if (data$kind == "prior") {
    return(.draw_prior_panel(data$payload, plot_type, main = main, xlab = xlab, ylab = ylab,
      col = col, legend = legend, xlim = xlim, ylim = ylim, ...))
  }
  p <- data$payload
  gg <- plot_type == "ggplot"
  if (...length()) {
    extra <- list(...)
    if (!data$kind %in% c("posterior","marginal_means") || !identical(names(extra), "ylim2")) {
      .plot_error("Unsupported drawing option.", "RoBMA_unsupported_plot")
    }
    p <- .shared_scale(p, ylim, extra$ylim2)
  }
  if (isTRUE(p$individual)) {
    .plot_require(is.null(col) || length(col) %in% c(1L, length(p$levels)), "Supply one colour or one per level.")
    charts <- lapply(seq_along(p$levels), function(i) {
      selected <- data
      selected$payload <- .density_subset(p, i)
      selected$payload$individual <- FALSE
      draw_plot(selected, plot_type, main = .chart_or(main, p$levels[i]), xlab = xlab, ylab = ylab,
                col = if (length(col) > 1L) col[i] else col, legend = legend, xlim = xlim, ylim = ylim)
    })
    if (gg) return(setNames(charts, p$levels))
    return(invisible(NULL))
  }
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
           switch(p$statistic, inclusion = "Inclusion probability", component = "Component probability",
                  switching = "Fraction switching", data$parameter))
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
  if (!is.null(dots_prior)) .unsupported("Custom prior styles")
  data <- prepare_plot(x, "posterior", parameter, conditional = conditional, component = component,
                       output_measure = output_measure, transform = transform,
                       level = level, individual = individual, parameter_mods = parameter_mods, parameter_scale = parameter_scale,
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
  .plot_flag(add, "add")
  if (!is.null(dots_prior) || (add && prior)) .unsupported("This marginal display")
  data <- prepare_plot(x, "marginal_means", parameter, type = type,
                       output_measure = output_measure, transform = transform,
                       prior = prior, density_method = density_method, density_control = density_control)
  draw_plot(data, plot_type, ..., add = add)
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

.overlay_series <- function(record, plot_type = "base", col = "black", lty = 1, lwd = 1, ...,
                            ylim = NULL, ylim2 = NULL) {
  .no_dots(...)
  .plot_choice(plot_type, c("base","ggplot"), "plot_type")
  p <- record$payload
  .plot_require(!is.null(p$spikes) || !is.null(p$curves), "Select a coefficient distribution to overlay.")
  mixed <- (!is.null(p$spikes) || !is.null(p$prior$spikes)) &&
    (!is.null(p$curves) || !is.null(p$prior$curves))
  if (mixed || !is.null(ylim2)) p <- .shared_scale(p, ylim, ylim2)
  gg <- plot_type == "ggplot"
  before <- if (!is.null(p$prior)) .series_layers(p$prior, gg, "grey55", 2)
  after <- .series_layers(p, gg, col, lty, lwd)
  if (gg) return(c(before, after))
  invisible(NULL)
}

lines.brma <- function(x, parameter = NULL, parameter_mods = NULL, parameter_scale = NULL, prior = FALSE,
                       standardized_coefficients = FALSE, conditional = FALSE, output_measure = NULL,
                       transform = NULL, plot_type = "base", dots_prior = NULL,
                       density_method = c("KDE","qCMDE","IWMDE"), density_control = NULL,
                       component = "auto", ..., level = NULL) {
  .analysis(x)
  if (!is.null(dots_prior)) {
    .unsupported("This overlay selection")
  }
  parameter <- .plot_selector(.analysis(x), parameter, parameter_mods, parameter_scale, component)
  if (!is.null(parameter_mods)) component <- "mods"
  record <- if (prior) {
    prior_panel <- .plot_prior_overlay(x, parameter, conditional, standardized_coefficients)
    prior_panel <- .factor_series(prior_panel, .analysis(x), parameter, level, FALSE)
    prior_panel <- .transform_posterior(prior_panel, x, parameter, output_measure, transform)
    .plot_record(.analysis(x)$source, "prior", parameter, prior_panel)
  } else prepare_plot(x, "posterior", parameter, conditional = conditional, level = level,
                      output_measure = output_measure, transform = transform,
                      component = if (startsWith(parameter, "scale:")) "scale" else component,
                      standardized_coefficients = standardized_coefficients,
                      density_method = match.arg(density_method), density_control = density_control)
  draw_plot(record, plot_type, ..., add = TRUE)
}

lines.marginal_means.brma <- function(x, parameter, prior = FALSE, ...) {
  .analysis(x)
  if (missing(parameter)) parameter <- x$terms[1L]
  record <- prepare_plot(x, if (prior) "prior" else "marginal_means", parameter)
  if (prior) record$payload <- .transform_posterior(record$payload, x, parameter)
  draw_plot(record, ..., add = TRUE)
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
  panel <- prepare_plot(x, "models", parameter, component = component, component_view = component_view,
                        predictor_view = predictor_view, decreasing = decreasing)
  draw_plot(panel, plot_type, ..., legend = legend, col = col)
}
