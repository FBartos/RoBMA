# Every reported law is a mixture of scaled scalar components. An exact
# point is always separate from the continuous density of the same term.
.prior_component <- function(law, mass = 1, multiplier = 1) {
  list(law = law, mass = unname(mass), multiplier = unname(multiplier))
}

.coordinate_prior <- function(a, key, conditional = FALSE, multiplier = 1) {
  alt <- a$priors[[key]]
  null <- a$nulls[[key]]
  if (!inherits(alt, "bt_law")) .invalid(paste("Unknown prior coordinate", key))
  if (is.null(null) || conditional) return(list(.prior_component(alt, 1, multiplier)))
  probability <- a$model$inclusion[[a$model$groups[[key]]]]
  list(.prior_component(null, 1 - probability, multiplier),
       .prior_component(alt, probability, multiplier))
}

.linear_prior <- function(a, W, event, conditional) {
  result <- lapply(seq_len(nrow(W)), function(i) {
    weights <- .contrast_row(W, i)
    active <- weights[weights != 0]
    if (!length(active)) return(list(.prior_component(prior("point", list(0)))))
    structured <- vapply(a$priors[names(active)], inherits, logical(1), "structured_law")
    if (any(structured)) {
      if (!all(structured)) .unsupported("A mixed structured and scalar prior projection")
      owners <- unique(a$model$groups[names(active)])
      if (length(owners) != 1L) .unsupported("A projection over several structured priors")
      law <- a$priors[[names(active)[1L]]]
      if (law$distribution == "regularized" && law$family == "ridge" && is.numeric(law$scale)) {
        total <- prior("normal", list(0, law$scale * sqrt(sum(active^2))))
      } else if (law$distribution == "ordered") {
        units <- Filter(function(unit) unit$term == owners && any(unit$ids %in% names(active)), a$model$structured$units)
        if (length(units) != 1L) .unsupported("A contrast across ordered slices")
        unit <- units[[1L]]
        w <- weights[unit$ids]
        w[!unit$ids %in% names(weights)] <- 0
        if (is.null(unit$fixed) && length(unique(w)) != 1L) {
          .unsupported("Intermediate ordered levels with a random allocation")
        }
        multiplier <- if (is.null(unit$fixed)) w[[1L]] else sum(w * unit$fixed)
        if (multiplier == 0) return(list(.prior_component(prior("point", list(0)))))
        total <- law$total
      } else .unsupported("This structured marginal density")
      parts <- .coordinate_prior(a, names(active)[1L], conditional)
      parts[[length(parts)]] <- .prior_component(total, parts[[length(parts)]]$mass,
        if (law$distribution == "ordered") multiplier else 1)
      return(parts)
    }
    if (length(active) == 1L) {
      return(.coordinate_prior(a, names(active), conditional, active[[1L]]))
    }
    law <- BayesTools::bt_linear_law(a$model, active, conditional = conditional, event = event)
    lapply(seq_len(nrow(law)), function(j) {
      component <- if (law$sd[j] == 0) prior("point", list(law$mean[j])) else
        prior("normal", list(law$mean[j], law$sd[j]))
      .prior_component(component, law$probability[j])
    })
  })
  setNames(result, rownames(W))
}

.prior_selector <- function(parameter, parameter_mods, parameter_scale, component) {
  if (!is.character(component) || length(component) != 1L ||
      !component %in% c("auto", "mods", "location", "scale", "bias", "random")) {
    .invalid("Choose a prior component.")
  }
  if (component == "location") component <- "mods"
  if (!is.null(parameter_mods) || !is.null(parameter_scale)) {
    if (!is.null(parameter) || (!is.null(parameter_mods) && !is.null(parameter_scale))) {
      .invalid("Select a prior only once.")
    }
    target <- if (!is.null(parameter_mods)) "mods" else "scale"
    if (!component %in% c("auto", target)) {
      stop(errorCondition("The selected parameter and component do not agree.",
                          class = "RoBMA_component_mismatch", call = NULL))
    }
    component <- target
    parameter <- if (target == "mods") parameter_mods else parameter_scale
  }
  if (!is.null(parameter) && (!is.character(parameter) || !length(parameter) ||
                             anyNA(parameter) || any(!nzchar(parameter)) || anyDuplicated(parameter))) {
    .invalid("Supply distinct nonempty parameter names.")
  }
  list(parameter = parameter, component = component)
}

.prior_request <- function(object, parameter, component, standardized, conditional) {
  if (inherits(object, "bt_law")) {
    if (inherits(object, "structured_law")) .unsupported("An unbound structured prior display")
    return(list(prior = list(.prior_component(object))))
  }
  if (inherits(object, "bias_mechanism")) {
    if (object$kind == "selection") {
      return(.prior_weights(list(branches = list(object), kind = "selection",
                                 prior = 1, map = list(seq_len(length(object$steps) + 1L))),
                            local = TRUE))
    }
    if (object$kind == "none") .unsupported("A standalone null mechanism density")
    return(setNames(list(list(.prior_component(object$law))), object$kind))
  }
  a <- .analysis(object, allow_prior = TRUE)
  if (is.null(parameter)) parameter <- if (component == "scale") "tau" else "mu"
  if (length(parameter) != 1L) .invalid("Select one prior for a single panel.")

  # Intercepts on the scale predictor have a positive SD law. They are
  # distinct from the Normal laws on its log-scale slopes.
  if (parameter == "weightfunction") parameter <- "omega"
  if (parameter %in% c("tau", "heterogeneity", "log_tau_intercept")) {
    if (!component %in% c("auto", "scale", "random")) .invalid("Heterogeneity is not a location term.")
    if (!standardized && !is.null(a$scale) && any(a$scale$center != 0)) {
      .unsupported("A shifted scale intercept law")
    }
    return(list(tau = .coordinate_prior(a, "tau", conditional)))
  }
  if (component == "auto") {
    in_scale <- parameter %in% a$scale$terms
    in_location <- parameter %in% a$design$terms
    if (in_scale && in_location) .invalid("The prior belongs to both location and scale. Set component explicitly.")
    component <- if (in_scale || parameter %in% a$scale$ids) "scale" else
      if (parameter %in% c("PET","PEESE","omega","bias")) "bias" else "auto"
  }
  if (component == "bias") {
    b <- a$bias
    if (is.null(b)) .invalid("The model has no publication bias component.")
    if (parameter == "omega") return(.prior_weights(b, !a$averaged, conditional))
    if (parameter == "bias") return(b$branches)
    if (!parameter %in% c("PET","PEESE") || !parameter %in% b$kind) {
      .invalid("The requested publication bias mechanism is absent.")
    }
    keep <- if (conditional) which(b$kind == parameter) else seq_along(b$kind)
    masses <- b$prior[keep] / sum(b$prior[keep])
    laws <- lapply(seq_along(keep), function(i) {
      j <- keep[i]
      law <- if (b$kind[j] == parameter) b$branches[[j]]$law else prior("point", list(0))
      .prior_component(law, masses[i])
    })
    return(setNames(list(laws), parameter))
  }
  if (component == "scale") {
    if (is.null(a$scale)) .invalid("This model has no scale regression.")
    term <- if (parameter %in% a$scale$ids) a$scale$terms[match(parameter, a$scale$ids)] else parameter
    if (!term %in% a$scale$terms) .invalid("Unknown scale prior term.")
    if (term == "intercept") return(.prior_request(object, "tau", component, standardized, conditional))
    W <- .term_matrix(list(design = a$scale, has_mods = TRUE), term, standardized)
    W <- W[, colnames(W) != "log_tau_intercept", drop = FALSE]
    return(.linear_prior(a, W, paste0("scale:", term), conditional))
  }
  if (parameter %in% c("pi", "phi") && !is.null(a$midpoint) && component == "auto" &&
      identical(parameter, if (a$family == "binomial") "pi" else "phi")) {
    return(setNames(list(list(.prior_component(a$midpoint))), parameter))
  }
  if (component != "mods" && parameter %in% names(a$priors) && !parameter %in% a$design$ids) {
    return(setNames(list(.coordinate_prior(a, parameter, conditional)), parameter))
  }
  if (component == "random") .invalid("Unknown random-effect prior.")
  if (parameter %in% a$design$ids) parameter <- a$design$terms[match(parameter, a$design$ids)]
  if (inherits(object, "marginal_means.brma")) {
    target <- .target(object, parameter, standardized)
    return(.linear_prior(a, target$weights, target$gate, conditional))
  }
  term <- .term(a, parameter)
  .linear_prior(a, .term_matrix(a, term, standardized), term, conditional)
}

# A tail sum of Dirichlet probabilities has a beta marginal. Quantile
# inversion includes the unit-weight branches of the full prior mixture.
.prior_weights <- function(bias, local, conditional = FALSE) {
  if (!"selection" %in% bias$kind) .invalid("The model has no selection branch.")
  one <- local && length(bias$branches) == 1L
  cuts <- if (one) c(0, bias$branches[[1L]]$steps, 1) else bias$cuts
  keep <- if (conditional) which(bias$kind == "selection") else seq_along(bias$kind)
  mass <- bias$prior[keep] / sum(bias$prior[keep])
  rows <- lapply(seq_len(length(cuts) - 1L), function(i) {
    laws <- lapply(seq_along(keep), function(j) {
      k <- keep[j]
      branch <- bias$branches[[k]]
      bin <- if (branch$kind != "selection") 1L else if (one) i else bias$map[[k]][i]
      if (bin == 1L || branch$weights$type == "fixed") {
        value <- if (bin == 1L) 1 else branch$weights$omega[bin]
        return(prior("point", list(value)))
      }
      if (branch$weights$type != "cumulative") .unsupported("This selection-weight law")
      alpha <- branch$weights$alpha
      left <- sum(alpha[seq_len(bin - 1L)])
      right <- sum(alpha[bin:length(alpha)])
      prior("beta", list(right, left))
    })
    means <- vapply(laws, function(law) {
      if (law$distribution == "point") law$lower else
        law$parameters$alpha / (law$parameters$alpha + law$parameters$beta)
    }, numeric(1))
    q <- function(p) {
      left <- 0
      right <- max(vapply(laws, function(law) law$upper, 0))
      for (iteration in seq_len(65L)) {
        mid <- left + (right-left) / 2
        if (sum(mass * vapply(laws, BayesTools::bt_cdf, 0, x = mid)) >= p) right <- mid else left <- mid
      }
      right
    }
    c(low = q(.025), y = sum(mass * means), high = q(.975))
  })
  structure(list(cuts = cuts, bins = do.call(rbind, rows)), class = "bias_prior_band")
}

.prior_density_parts <- function(components, label, n, transform, window) {
  point <- vapply(components, function(part) part$law$distribution == "point", logical(1))
  spikes <- curves <- NULL
  apply_transform <- switch(transform, identity = identity, exp = exp, tanh = tanh)
  if (any(point)) {
    x <- vapply(components[point], function(p) p$multiplier * p$law$lower, 0)
    mass <- vapply(components[point], function(p) p$mass, 0)
    support <- unique(x)
    probability <- vapply(support, function(at) sum(mass[x == at]), 0)
    spikes <- data.frame(x = apply_transform(support), mass = probability, group = label)
  }
  if (any(!point)) {
    smooth <- components[!point]
    grid <- lapply(smooth, function(p) {
      limits <- BayesTools::bt_quantile(p$law, c(.001, .999))
      for (i in 1:2) {
        bound <- c(p$law$lower, p$law$upper)[i]
        if (is.finite(bound) && is.finite(BayesTools::bt_log_density(p$law, bound))) limits[i] <- bound
      }
      p$multiplier * seq(limits[1L], limits[2L], length.out = n)
    })
    x <- if (is.null(window)) sort(unique(unlist(grid, use.names = FALSE))) else
      seq(window[1L], window[2L], length.out = n)
    y <- numeric(length(x))
    for (p in smooth) {
      y <- y + p$mass * exp(BayesTools::bt_log_density(p$law, x / p$multiplier)) / abs(p$multiplier)
    }
    image <- apply_transform(x)
    jacobian <- switch(transform, identity = 1, exp = image, tanh = 1 - image^2)
    if (any(!is.finite(image)) || any(!is.finite(y)) || any(jacobian <= 0)) {
      .plot_error("The requested prior grid is not finite. Supply a narrower prior_range.")
    }
    curves <- data.frame(x = image, y = y / jacobian, group = label)
  }
  list(curves = curves, spikes = spikes)
}

.prior_panel <- function(object, parameter, options) {
  defaults <- list(conditional = FALSE, standardized_coefficients = TRUE, component = "auto",
                   n_points = 1000L, prior_range = NULL, transform = NULL, output_measure = NULL,
                   transformation = NULL, rescale_p_values = TRUE, par_name = NULL)
  if (length(options)) {
    if (is.null(names(options)) || anyDuplicated(names(options)) ||
        !all(names(options) %in% names(defaults))) .plot_error("Unknown or duplicate prior option.")
    defaults[names(options)] <- options
  }
  opts <- defaults
  .plot_flag(opts$conditional, "conditional")
  .plot_flag(opts$standardized_coefficients, "standardized_coefficients")
  .plot_flag(opts$rescale_p_values, "rescale_p_values")
  if (!is.null(opts$output_measure)) .unsupported("Changing the prior measurement scale")
  if (!is.null(opts$transform) && !is.null(opts$transformation)) .invalid("Select a single transformation.")
  transform <- if (is.null(opts$transform)) opts$transformation else opts$transform
  if (is.null(transform)) transform <- "identity"
  .plot_choice(transform, c("identity", "exp", "tanh"), "transform")
  n <- opts$n_points
  .plot_require(.positive(n) && n == floor(n) && n >= 2L, "Supply at least two prior grid points.")
  limits <- opts$prior_range
  if (!is.null(limits)) {
    .plot_require(is.numeric(limits) && length(limits) == 2L && all(is.finite(limits)) &&
                  diff(limits) > 0, "Use an increasing, finite prior display range.")
  }
  selected <- .prior_selector(parameter, NULL, NULL, opts$component)
  parts <- .prior_request(object, selected$parameter, selected$component,
                          opts$standardized_coefficients, opts$conditional)
  if (inherits(parts, "bias_prior_band")) {
    if (transform != "identity" || !is.null(limits)) .unsupported("Transforming a weightfunction")
    cuts <- parts$cuts
    ticks <- if (opts$rescale_p_values) seq(0, 1, length.out = length(cuts)) else cuts
    line <- data.frame(x = as.vector(rbind(ticks[-length(ticks)], ticks[-1L])),
                       parts$bins[rep(seq_len(nrow(parts$bins)), each = 2L), , drop = FALSE])
    return(list(cuts = cuts, ticks = ticks, line = line, studies = NULL))
  }
  if (is.null(names(parts))) .unsupported("An aggregate bias prior density. Select omega, PET or PEESE")
  labels <- names(parts)
  if (!is.null(opts$par_name)) {
    .plot_require(is.character(opts$par_name) && length(opts$par_name) == length(parts) &&
                  !anyNA(opts$par_name) && all(nzchar(opts$par_name)) && !anyDuplicated(opts$par_name),
                  "Supply one unique label per prior curve.")
    labels <- opts$par_name
  }
  layers <- lapply(seq_along(parts), function(i) {
    .prior_density_parts(parts[[i]], labels[i], n, transform, limits)
  })
  curves <- do.call(rbind, lapply(layers, "[[", "curves"))
  spikes <- do.call(rbind, lapply(layers, "[[", "spikes"))
  ratio <- if (!is.null(curves) && !is.null(spikes) && any(curves$y > 0)) {
    max(curves$y) / max(spikes$mass)
  } else 1
  if (!is.null(spikes)) spikes$y <- ratio * spikes$mass
  list(labels = labels, curves = curves, spikes = spikes, ratio = ratio, conditional = opts$conditional)
}

.validate_prior_panel <- function(payload) {
  finite <- function(x) is.numeric(x) && !is.object(x) && is.null(dim(x)) && all(is.finite(x))
  if (!is.null(payload$line)) {
    line <- payload$line
    .plot_require(is.data.frame(line) && identical(names(line), c("x", "low", "y", "high")) &&
                  all(vapply(line, finite, logical(1))) && all(line$low >= 0 & line$high >= line$low) &&
                  all(line$y >= 0) && finite(payload$cuts) && finite(payload$ticks) &&
                  length(payload$cuts) == length(payload$ticks) && length(payload$cuts) > 1L &&
                  all(diff(payload$cuts) > 0) && all(diff(payload$ticks) > 0) &&
                  identical(line$x, as.vector(rbind(payload$ticks[-length(payload$ticks)], payload$ticks[-1L]))),
                  "Invalid prior weightfunction band.")
    return(invisible(NULL))
  }
  .plot_require(is.character(payload$labels) && length(payload$labels) > 0L &&
                !anyNA(payload$labels) && !anyDuplicated(payload$labels) &&
                .positive(payload$ratio) && (!is.null(payload$curves) || !is.null(payload$spikes)),
                "Invalid prior groups or mass scale.")
  for (field in c("curves", "spikes")) {
    block <- payload[[field]]
    if (is.null(block)) next
    .plot_require(is.data.frame(block) && nrow(block) > 0L && finite(block$x) &&
                  finite(block$y) && all(block$y >= 0) && is.character(block$group) &&
                  all(block$group %in% payload$labels), "Invalid prior display coordinates.")
    if (field == "spikes") {
      .plot_require(finite(block$mass) && all(block$mass > 0) &&
                    all(tapply(block$mass, block$group, sum) <= 1 + 1e-12) &&
                    all(block$y == payload$ratio * block$mass), "Invalid prior point masses.")
    }
  }
  invisible(NULL)
}

.draw_prior_panel <- function(payload, plot_type, ..., main = NULL, xlab = NULL, ylab = NULL,
                              col = NULL, legend = NULL, xlim = NULL, ylim = NULL) {
  .no_dots(...)
  gg <- identical(plot_type, "ggplot")
  if (!is.null(payload$line)) return(.draw_bias_panel(payload, TRUE, gg, col, main, xlab, ylab, xlim, ylim))
  if (is.null(xlab)) xlab <- if (length(payload$labels) == 1L) payload$labels else "Value"
  if (is.null(ylab)) ylab <- if (is.null(payload$curves)) "Probability" else "Density"
  if (is.null(legend)) legend <- length(payload$labels) > 1L
  .plot_flag(legend, "legend")
  .draw_series(payload, FALSE, gg, legend, col, main, xlab, ylab, xlim, ylim)
}

print_prior <- function(x, ...) UseMethod("print_prior")
plot_prior <- function(x, ...) UseMethod("plot_prior")

.prior_label <- function(x) {
  if (inherits(x, "bias_mechanism")) {
    if (x$kind == "selection") {
      return(paste(x$side, "weights", paste(x$steps, collapse = ", ")))
    }
    return(if (x$kind == "none") "None" else paste(x$kind, .law_label(x$law)))
  }
  if (inherits(x, "structured_law")) {
    if (x$distribution == "ordered") {
      allocation <- if (is.null(x$allocation)) "flat Dirichlet" else if (is.numeric(x$allocation)) {
        paste("fixed shares", paste(x$allocation, collapse = ", "))
      } else paste("Dirichlet", paste(x$allocation$alpha, collapse = ", "))
      return(paste(x$contrast, "total", .law_label(x$total), allocation))
    }
    scale <- if (is.numeric(x$scale)) x$scale else .law_label(x$scale)
    return(paste(x$family, "global scale", scale,
                 if (!is.null(x$slab_scale)) paste("slab scale", x$slab_scale, "df", x$slab_df) else ""))
  }
  .law_label(x, x$contrast)
}

print_prior.bt_law <- function(x, ...) {
  options <- list(...)
  if (length(options) && !identical(names(options), "silent")) .unsupported("This prior display setting")
  if (is.null(options$silent) || !.flag(options$silent, "silent")) cat(.prior_label(x), "\n")
  invisible(x)
}

print_prior.bias_mechanism <- print_prior.bt_law

.print_measure <- function(parts, silent) {
  if (inherits(parts, "bias_prior_band")) {
    if (!silent) print(data.frame(from = parts$cuts[-length(parts$cuts)],
                                  to = parts$cuts[-1L], parts$bins), row.names = FALSE)
    return(parts)
  }
  if (is.null(names(parts))) {
    if (!silent) for (x in parts) cat(.prior_label(x), "\n")
    return(parts)
  }
  out <- lapply(names(parts), function(label) {
    terms <- parts[[label]]
    if (!silent) {
      text <- vapply(terms, function(p) {
        factor <- if (p$multiplier != 1) paste0(p$multiplier, " * ") else ""
        mass <- if (p$mass != 1) paste0("(", signif(p$mass, 6), ") ") else ""
        paste0(mass, factor, .prior_label(p$law))
      }, "")
      cat(label, paste(text, collapse = " + "), "\n")
    }
    if (length(terms) == 1L && terms[[1L]]$multiplier == 1) return(terms[[1L]]$law)
    terms
  })
  if (length(out) == 1L) out[[1L]] else setNames(out, names(parts))
}

print_prior.brma <- function(x, parameter, parameter_mods, parameter_scale, component = "auto",
                             ..., standardized_coefficients = TRUE) {
  a <- .analysis(x, allow_prior = TRUE)
  options <- list(...)
  if (length(options) && !identical(names(options), "silent")) .unsupported("This prior display setting")
  silent <- if (is.null(options$silent)) FALSE else .flag(options$silent, "silent")
  .flag(standardized_coefficients, "standardized_coefficients")
  select <- .prior_selector(if (!missing(parameter)) parameter, if (!missing(parameter_mods)) parameter_mods,
                            if (!missing(parameter_scale)) parameter_scale, component)
  if (is.null(select$parameter)) {
    location <- unique(a$design$terms)
    location[location == "intercept"] <- "mu"
    scales <- setdiff(unique(a$scale$terms), "intercept")
    requests <- c(setNames(as.list(location), location),
                  setNames(list("tau"), "tau"))
    if (length(scales)) {
      requests <- c(requests, setNames(as.list(scales), paste0("scale:", scales)))
    }
    for (id in setdiff(names(a$priors), c(a$design$ids, a$scale$ids, "tau"))) requests[[id]] <- id
    if (!is.null(a$midpoint)) {
      id <- if (a$family == "binomial") "pi" else "phi"
      requests[[id]] <- id
    }
    if (!is.null(a$bias)) requests$bias <- "bias"
    fields <- names(requests)
    owner <- ifelse(startsWith(fields, "scale:") | fields == "tau", "scale",
                    ifelse(fields %in% location, "mods", ifelse(fields == "bias", "bias", "auto")))
    if (select$component != "auto") {
      use <- owner == select$component
      requests <- requests[use]
      owner <- owner[use]
      if (!length(requests)) .invalid("No priors in this component.")
    }
  } else {
    requests <- setNames(as.list(select$parameter), select$parameter)
    owner <- rep(select$component, length(requests))
  }
  out <- lapply(seq_along(requests), function(i) {
    term <- requests[[i]]
    if (owner[i] %in% c("mods", "auto") && term %in% a$design$terms) {
      id <- a$design$ids[match(term, a$design$terms)]
      if (inherits(a$priors[[id]], "structured_law")) {
        if (!standardized_coefficients) .unsupported("Re-expressing a structured prior on another basis")
        return(.print_measure(setNames(list(.coordinate_prior(a, id)), term), silent))
      }
    }
    parts <- .prior_request(x, term, owner[i], standardized_coefficients, FALSE)
    .print_measure(parts, silent)
  })
  if (length(out) == 1L && !is.null(select$parameter)) return(invisible(out[[1L]]))
  invisible(setNames(out, names(requests)))
}

print.only_priors.brma <- function(x, ...) {
  print_prior(x, ...)
  invisible(x)
}

plot.only_priors.brma <- function(x, ...) plot_prior(x, ...)

.plot_prior_request <- function(x, parameter, plot_type, ..., component = "auto",
                                standardized_coefficients = TRUE, output_measure = NULL, transform = NULL,
                                transformation = NULL, n_points = 1000L, prior_range = NULL, par_name = NULL,
                                rescale_p_values = TRUE) {
  data <- prepare_plot(x, "prior", parameter = parameter, component = component,
                       standardized_coefficients = standardized_coefficients, output_measure = output_measure,
                       transform = transform, transformation = transformation,
                       n_points = n_points, prior_range = prior_range, par_name = par_name,
                       rescale_p_values = rescale_p_values)
  draw_plot(data, plot_type, ...)
}

plot_prior.bt_law <- function(x, plot_type = "base", ...) .plot_prior_request(x, NULL, plot_type, ...)
plot_prior.bias_mechanism <- plot_prior.bt_law

plot_prior.brma <- function(x, parameter = "mu", parameter_mods, parameter_scale,
                            standardized_coefficients = TRUE, output_measure = NULL, transform = NULL,
                            plot_type = "base", component = "auto", ...) {
  .analysis(x, allow_prior = TRUE)
  select <- .prior_selector(if (!missing(parameter)) parameter, if (!missing(parameter_mods)) parameter_mods,
                            if (!missing(parameter_scale)) parameter_scale, component)
  ids <- select$parameter
  if (is.null(ids)) ids <- if (select$component == "scale") "tau" else "mu"
  render <- function(id) .plot_prior_request(x, id, plot_type, ..., component = select$component,
    standardized_coefficients = standardized_coefficients, output_measure = output_measure, transform = transform)
  if (length(ids) == 1L) return(render(ids))
  result <- setNames(lapply(ids, render), ids)
  if (plot_type == "base") invisible(result) else result
}

plot.bt_law <- function(x, ...) plot_prior(x, ...)
plot.bias_mechanism <- plot.bt_law

print.bt_law <- function(x, ...) {
  print_prior(x, ...)
  invisible(x)
}
print.bias_mechanism <- print.bt_law
