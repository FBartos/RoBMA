# Resolve by ID. The plotted level is a coefficient cell, not a marginal mean:
# an excluded factor is a point even when the intercept remains active.
.density_plot_targets <- function(object, entry, standardized_coefficients, level, individual) {

  unsupported <- function() stop(errorCondition(
    "Detached density data are unavailable for this target.",
    class = "RoBMA_detached_density_unavailable", call = NULL
  ))
  if (is.null(object[["fit"]]) || entry[["component"]] == "bias" ||
      entry[["parameter"]] %in% c("bias", "PET", "PEESE", "omega")) unsupported()
  random <- identical(entry[["component"]], "random")
  group <- identical(entry[["role"]], "formula_coefficient_group")
  if (!group && (individual || !is.null(level))) {
    if (!is.null(entry[["parent_parameter"]])) {
      stop("Select the whole factor term in 'parameter' to use 'level' or 'individual'.", call. = FALSE)
    }
    if (individual) stop("'individual = TRUE' requires a whole factor term.", call. = FALSE)
    stop("'level' requires a factor-valued posterior.", call. = FALSE)
  }
  cat <- BayesTools::parameter_catalog(object[["fit"]], transform_scaled = !standardized_coefficients,
                                       apply_modifiers = FALSE)
  ids <- if (group) entry[["member_quantity_ids"]][[1L]] else entry[["quantity_id"]]
  q <- cat[["quantities"]]
  rows <- match(ids, q[["quantity_id"]])
  if (!length(rows) || anyNA(rows) || anyDuplicated(rows)) unsupported()
  if (group) {
    # Centered projections include every joint cell, including structural
    # zeros from a treatment-coded axis of a crossed interaction.
    reference <- vapply(q[["extraction_key"]][rows], function(key) {
      identical(key$type, "factor_level") && !length(key$dependencies)
    }, logical(1))
    if (any(reference)) {
      prior <- attr(object[["fit"]], "prior_list", exact = TRUE)[[entry[["parameter"]]]]
      if (is.null(prior)) unsupported()
      if (is.null(BayesTools::factor_display_contrast(prior))) rows <- rows[!reference]
    }
    if (!length(rows)) unsupported()
  }
  levels <- NULL
  if (group) {
    levels <- vapply(q[["label_parts"]][rows], function(parts) {
      paste(unname(parts[["levels"]]), collapse = ", ")
    }, character(1), USE.NAMES = FALSE)
    if (anyDuplicated(levels) || any(!nzchar(levels))) unsupported()
  }
  indices <- seq_along(rows)
  if (!is.null(level)) {
    if (!is.character(level) || !length(level) || anyNA(level) || anyDuplicated(level) ||
        !all(level %in% levels)) {
      stop("'level' must name distinct fitted levels.", call. = FALSE)
    }
    indices <- match(level, levels)
  }
  selections <- lapply(rows[indices], function(i) {
    selection <- BayesTools::parameter_catalog_resolve(cat, q[["canonical_name"]][i],
      namespace = q[["namespace"]][i], component = q[["component"]][i])
    if (!identical(selection[["quantity_id"]], q[["quantity_id"]][i]) ||
        (!random && !selection[["quantities"]][["extraction_key"]][[1L]][["type"]] %in% c("coordinate", "factor_level"))) {
      unsupported()
    }
    selection
  })
  list(selections = selections, levels = levels, selected = indices)
}

# Only a fully numeric, unmodified prior can be drawn directly. A prior
# attached to a term may instead describe just one input to its law.
.density_literal_prior <- function(prior, allow_atoms = FALSE) {
  BayesTools::is.prior.simple(prior) && !BayesTools::is.prior.improper(prior) &&
    (allow_atoms || (!BayesTools::is.prior.point(prior) && !BayesTools::is.prior.discrete(prior))) &&
    .density_unmodified_prior(prior) &&
    all(vapply(prior[["parameters"]], is.numeric, logical(1)))
}

.density_unmodified_prior <- function(prior) {
  !BayesTools::is.prior.mixture(prior) && !BayesTools::is.prior.spike_and_slab(prior) &&
    !BayesTools::is.prior.regularized(prior) && !BayesTools::is.prior.regularized_term(prior) &&
    is.null(attr(prior, "multiply_by", exact = TRUE)) &&
    is.null(attr(prior, "formula_inclusion", exact = TRUE)) &&
    all(vapply(prior[["truncation"]], is.numeric, logical(1)))
}

# On unchanged coordinates a spherical factor can have one marginal for
# every level. BayesTools checks the fitted axes, including structural zero
# cells in crossed interactions. Equal-looking grids do not establish this.
.density_shared_factor_prior <- function(fit, owner, prior_range) {

  declared <- attr(fit, "prior_list", exact = TRUE)[[owner]]
  if (!BayesTools::is.prior.factor(declared) || !.density_unmodified_prior(declared) ||
      !declared$distribution %in% c("mnormal", "mt") ||
      is.null(BayesTools::factor_display_contrast(declared))) return(NULL)
  # K may be unspecified. The compiled design owns the dimension.
  parameters <- declared$parameters
  parameters$K <- NULL
  if (!all(vapply(parameters, is.numeric, logical(1)))) return(NULL)
  projected <- BayesTools::transformed_prior_density(
    stats::setNames(list(declared), owner), BayesTools::parameter_coordinates(fit)$coordinate_name,
    parameter = owner, factor_levels = TRUE, omit_identity = TRUE
  )
  if (!is.null(projected)) return(NULL)
  BayesTools::posterior_curve(density = stats::density(declared, x_range = prior_range, n_points = 1000L))
}

.density_prior_curve <- function(fit, selection, conditional, transformation, prior_range, owner, prior_only) {

  # An unmixed scalar coordinate has an analytic prior. Evaluate that law on
  # the requested window, including vertical segments at truncation points.
  q <- selection[["quantities"]]
  key <- q[["extraction_key"]][[1L]]
  direct_level <- identical(key$type, "factor_level") && length(key$weights) == 1L &&
    isTRUE(key$weights == 1)
  random <- identical(key$type, "random_summary")
  declared <- if (prior_only && random) {
    BayesTools::parameter_declared_prior(fit, selection)
  } else if ((identical(key$type, "coordinate") || direct_level) && length(key$dependencies) == 1L) {
    attr(fit, "prior_list", exact = TRUE)[[if (direct_level) owner else key$dependencies]]
  }
  if (!is.null(declared)) {
    direct <- !BayesTools::is.prior.factor(declared) ||
      (direct_level && (BayesTools::is.prior.independent(declared) || BayesTools::is.prior.treatment(declared)))
    if (direct && is.null(key[["modifier"]]) && .density_literal_prior(declared)) {
      if (prior_only && is.null(prior_range) && is.null(transformation)) {
        prior_range <- range(pretty(range(declared)))
      }
      line <- stats::density(declared, x_range = prior_range, n_points = 1000L,
                             transformation = transformation, transformation_settings = TRUE)
      return(BayesTools::posterior_curve(density = line))
    }
  }
  law <- BayesTools::parameter_prior_density(fit, selection, conditional = conditional)
  if (prior_only && random && !is.null(law) && is.null(prior_range) && is.null(transformation)) {
    support <- range(c(law$density$x, law$points$x))
    if (all(is.finite(support)) && diff(support) > 0) prior_range <- range(pretty(support))
  }
  .density_prior_law_curve(law, transformation, prior_range,
    display_prior = if (!conditional && is.null(key[["modifier"]]) && !random) declared,
    prior_only = prior_only)
}

.density_prior_law_curve <- function(law, transformation, prior_range = NULL, n_points = 1000L,
                                     transformation_arguments = NULL, transformation_settings = TRUE,
                                     display_prior = NULL, prior_only = FALSE) {

  if (is.null(law)) {
    stop(errorCondition("A prior curve is unavailable for this quantity.",
      class = "RoBMA_detached_density_unavailable", call = NULL))
  }
  # A model's scalar mixture overlay uses the component window. Standalone
  # prior panels use the rounded window and grid of plot_prior_list(). The
  # law always supplies the weights, including atoms outside the curve.
  if (is.null(prior_range) && is.null(transformation) && !is.null(display_prior) &&
      BayesTools::is.prior.mixture(display_prior) &&
      !BayesTools::is.prior.spike_and_slab(display_prior) &&
      .standalone_prior_scalar(display_prior)) {
    window <- .density_declared_window(display_prior, prior_only)
    if (diff(window) > 0) prior_range <- window
    if (prior_only) n_points <- 500L
  }
  tryCatch(
    BayesTools::posterior_curve(density = law, transformation = transformation, prior_range = prior_range,
                                n_points = n_points, transformation_arguments = transformation_arguments,
                                transformation_settings = transformation_settings),
    BayesTools_prior_display_unavailable = function(e) .density_target_unavailable(conditionMessage(e))
  )
}

.density_estimated_curve <- function(object, selection, event, method, control, spec = NULL,
                                     target = NULL, level = NULL, diagnostic_parameter) {

  q <- selection[["quantities"]]
  key <- q[["extraction_key"]][[1L]]
  parameter <- if (is.null(target)) q[["canonical_name"]] else target[["parameter"]]
  if (!is.null(target)) spec <- target[["parameter_spec"]]
  if (is.null(spec)) spec <- if (key[["type"]] == "factor_level") {
    list(type = "linear", weights = stats::setNames(key[["weights"]], key[["dependencies"]]))
  } else list(type = "primitive")
  spec[["conditional"]] <- event
  spec[["conditional_rule"]] <- "AND"
  result <- .iwmde_estimate_density(
    context = .iwmde_context(object, control[["integration_control"]]), parameter = parameter,
    density_method = method, density_control = control, outputs = "density", parameter_spec = spec,
    metadata = list(parameter = parameter, level = level)
  )
  diagnostic <- result[["diagnostics"]][["density"]]
  if (!identical(diagnostic[["status"]], "ok") || is.null(result[["posterior_density"]])) {
    diagnostic <- .plot_brma_display_iwmde_diagnostic(diagnostic, target$display_transform)
    # The estimator may operate on a different coordinate from the plotted
    # quantity. Keep that coordinate inside the diagnostic for inspection.
    key <- if (is.null(level)) "parameter" else parameter
    details <- structure(list(), iwmde_diagnostics = stats::setNames(list(diagnostic), key))
    stop(.plot_brma_iwmde_unavailable_error(details, method, diagnostic_parameter))
  }
  density <- result[["posterior_density"]]
  atoms <- diagnostic[["point_masses"]]
  if (!is.null(target$display_transform)) {
    density <- .plot_brma_transform_iwmde_density(density, target$display_transform)
    atoms <- .plot_brma_transform_iwmde_point_masses(atoms, target$display_transform)
  }
  list(density = density, atoms = atoms,
       warning = .iwmde_diagnostics_density_warning(diagnostic[["diagnostics"]]))
}

# A correlation can be undefined at a zero SD even without an atom or an
# inclusion event. Only the selected quantity's declared NAs are eligible.
.density_defined_draws <- function(fit, quantity, samples, values) {

  if (all(is.finite(values))) return(rep(TRUE, length(values)))
  name <- quantity[["canonical_name"]]
  reason <- quantity[["definedness"]]
  declared <- BayesTools::posterior_metadata(samples, "undefined_draws")
  if (any(is.nan(values) | is.infinite(values)) || identical(reason, "always") ||
      !identical(declared, stats::setNames(reason, name))) {
    .prepared_plot_error(paste0("Unexpected missing or nonfinite posterior draws for '", name, "'."))
  }

  # Missing primitives can propagate to a derived NA, including on rows
  # with both SDs positive. Never discard such a row as a structural zero.
  dependencies <- quantity[["extraction_key"]][[1L]][["dependencies"]]
  for (chain in coda::as.mcmc.list(fit)) {
    for (column in intersect(dependencies, colnames(chain))) {
      if (any(!is.finite(chain[, column]))) {
        .prepared_plot_error(paste0("Nonfinite source draws of '", column, "' for '", name, "'."))
      }
    }
  }
  if (all(is.na(values))) {
    .density_target_unavailable(paste0("No posterior draw defines '", name, "'."))
  }
  .brma_random_parameter_defined_draws(values, samples, name)
}

.density_posterior_curve <- function(object, selection, conditional, owner, transformation,
                                     method, control, diagnostic_parameter, target = NULL, level = NULL) {

  fit <- object[["fit"]]
  q <- selection[["quantities"]]
  samples <- BayesTools::parameter_draws(fit, selection)
  draws <- as.numeric(as.matrix(samples))
  defined <- .density_defined_draws(fit, q, samples, draws)
  state <- BayesTools::parameter_gate_states(fit, selection)
  if (is.null(state)) {
    fixed <- identical(q[["status"]], "structural") && is.finite(q[["fixed_value"]])
    if (!fixed && length(q[["support"]][[1L]][["points"]])) {
      stop(errorCondition("Posterior atom membership is unavailable.",
        class = "RoBMA_detached_density_unavailable", call = NULL))
    }
    state <- list(known = TRUE, defined = rep(TRUE, length(draws)),
                  atom = rep(if (fixed) q[["fixed_value"]] else NA_real_, length(draws)))
  }
  if (!isTRUE(state[["known"]]) || length(state[["atom"]]) != length(draws) ||
      length(state[["defined"]]) != length(draws) || anyNA(state[["defined"]])) {
    stop(errorCondition("Posterior component membership is unavailable.",
      class = "RoBMA_detached_density_unavailable", call = NULL))
  }
  event <- if (conditional) state[["event"]]
  if (conditional && is.null(event) && identical(q[["extraction_key"]][[1L]][["type"]], "random_summary")) {
    # Ask the provider for its structural refusal (e.g. no inclusion gate).
    BayesTools::parameter_support(fit, selection, conditional = TRUE)
    .density_target_unavailable("The requested random-effect inclusion event is unavailable on these draws.")
  }
  keep <- defined & state[["defined"]]
  if (!is.null(event)) {
    if (length(event) != length(draws) || anyNA(event)) stop("Invalid inclusion event.", call. = FALSE)
    keep <- keep & event
  }
  if (!any(keep)) stop("No posterior draws satisfy the requested condition.", call. = FALSE)
  continuous <- keep & is.na(state[["atom"]])
  points <- state[["atom"]][keep & !continuous]
  locations <- sort(unique(points))
  atoms <- data.frame(x = locations, mass = vapply(locations, function(x) {
    sum(points == x) / sum(keep)
  }, numeric(1)))
  # A null spike can be separated from a bounded alternative. Conditioning
  # changes both the selected rows and the boundaries used for reflection.
  support <- if (!is.null(event) && any(continuous) && !.density_method_uses_precomputed(method)) {
    BayesTools::parameter_support(fit, selection, conditional = TRUE)
  } else {
    q[["support"]][[1L]]
  }
  bounds <- if (isTRUE(support[["exact"]])) support[["bounds"]] else c(-Inf, Inf)
  density <- NULL
  warnings <- character()
  if (any(continuous) && .density_method_uses_precomputed(method)) {
    estimate <- .density_estimated_curve(object, selection, if (!is.null(event)) owner, method, control,
                                          target = target, level = level, diagnostic_parameter = diagnostic_parameter)
    density <- estimate[["density"]]
    atoms <- estimate[["atoms"]][, c("x", "mass"), drop = FALSE]
    warnings <- estimate[["warning"]]
  }
  # An inexact support hull constrains display only. In particular, do not
  # reflect an original-scale correlation at either end of the plot.
  range_bounds <- if (is.null(density) && any(continuous) && !isTRUE(support[["exact"]]) &&
                      isTRUE(support[["type"]] %in% c("interval", "mixed"))) support[["bounds"]]
  curve <- BayesTools::posterior_curve(draws = draws[continuous], atoms = atoms, bounds = bounds,
    density = density, transformation = transformation, range_bounds = range_bounds)
  list(curve = curve, source_rows = length(draws), retained_rows = sum(keep),
       event = if (is.null(event)) NULL else owner,
       event_probability = if (is.null(event)) 1 else mean(event), warnings = warnings)
}

.prepare_density_plot <- function(object, parameter, parameter_mods, parameter_scale,
                                  component, standardized_coefficients, conditional, prior,
                                  posterior, output_measure, transform, level, individual,
                                  density_method, density_control, prior_range = NULL) {

  for (arg in c("standardized_coefficients", "conditional", "prior", "individual")) {
    BayesTools::check_bool(get(arg), arg, allow_NA = FALSE)
  }
  if (conditional && !.is_RoBMA(object)) stop("'conditional' plots are available only for RoBMA objects.", call. = FALSE)
  method <- .density_method_normalize(density_method)
  precomputed <- .density_method_uses_precomputed(method)
  if (precomputed) .iwmde_check_density_method_supported(object, method)
  control <- if (precomputed || !is.null(density_control)) {
    .density_control_normalize(method, density_control)
  }
  entry <- .check_and_select_plot_parameter(parameter, parameter_mods, parameter_scale,
                                            object = object, component = component)
  target <- NULL
  random <- identical(entry[["component"]], "random")
  if (precomputed) {
    if (random) {
      if (conditional) .iwmde_stop_unavailable(.iwmde_unavailable(
        reason = "Conditional random-effect plots support 'density_method = \"KDE\"' only.",
        type = "conditional_random"))
      target <- .brma_random_parameter_density_target(object, entry$parameter,
        operation = "plots", standardized_coefficients = standardized_coefficients)
      if (is.null(target$parameter)) .iwmde_stop_unavailable(target)
    } else if (.plot_brma_ordered_target(object, entry)) {
      .density_target_unavailable("This density method requires the dedicated ordered estimator.")
    }
  }
  prior_style <- .plot_brma_prior_style(object, entry, posterior && prior && !random && !precomputed)
  targets <- .density_plot_targets(object, entry, standardized_coefficients, level, individual)
  original <- .density_original_basis(object, entry, targets, standardized_coefficients, posterior)
  if (original && !posterior) {
    return(.prepare_declared_prior(object, parameter, parameter_mods, parameter_scale, standardized_coefficients,
                                   output_measure, transform, component, level, individual, prior_range))
  }
  effect <- .plot_output_setup(object, entry[["parameter"]], entry, output_measure, transform)
  if (!posterior) .check_plot_prior_output(effect, entry[["parameter"]])
  transformation <- .effect_plot_transformation(effect)
  owner <- if (is.null(entry[["parent_parameter"]])) entry[["parameter"]] else entry[["parent_parameter"]]
  diagnostic_parameter <- if (random) {
    .brma_random_parameter_io_labels(targets$selections[[1L]]$quantities, "label")
  } else entry[["parameter"]]
  shared_prior <- if (posterior && prior && !conditional && !original &&
                      !is.null(targets$levels) && is.null(transformation)) {
    .density_shared_factor_prior(object[["fit"]], owner, prior_range)
  }
  layers <- if (original) {
    .density_original_layers(object, entry, targets, owner, conditional, prior, transformation, method, control, prior_range)
  } else lapply(seq_along(targets$selections), function(i) {
    sel <- targets$selections[[i]]
    q <- sel[["quantities"]]
    post <- if (posterior) .density_posterior_curve(object, sel, conditional, owner, transformation, method,
      control, diagnostic_parameter, target = target, level = targets$levels[targets$selected[i]])
    prior_curve <- if (!is.null(shared_prior)) shared_prior else if (prior) {
      .density_prior_curve(object[["fit"]], sel, conditional, transformation,
                           prior_range, owner, prior_only = !posterior)
    }
    list(id = q[["quantity_id"]], name = q[["canonical_name"]], scale = q[["display_scale"]],
         posterior = post, prior = prior_curve)
  })
  label <- if (random) {
    label <- diagnostic_parameter
    if (.effect_output_active(effect)) paste0(label, " (", effect[["label"]], ")") else label
  } else if (is.null(entry[["parent_parameter"]])) {
    .plot_parameter_label(entry[["parameter"]], effect, entry, object)
  } else {
    label <- entry[["selection"]][["quantities"]][["display_label"]]
    if (.effect_output_active(effect)) paste0(label, " (", effect[["label"]], ")") else label
  }
  list(parameter = entry[["parameter"]], component = entry[["component"]], label = label,
       conditional = conditional, method = if (posterior) method else "prior",
       transform = effect[["transform"]], input_measure = effect[["input_measure"]],
       output_measure = effect[["output_measure"]], prior_style = prior_style, levels = targets$levels,
       selected = targets$selected, individual = individual, layers = layers)
}

.prepare_plot_posterior <- function(object, parameter = NULL, parameter_mods = NULL, parameter_scale = NULL,
                                    prior = FALSE, standardized_coefficients = FALSE, conditional = FALSE,
                                    output_measure = NULL, transform = NULL, density_method = "KDE",
                                    density_control = NULL, component = "auto", level = NULL, individual = FALSE,
                                    prior_range = NULL) {
  .plot_brma_original_scale(object, standardized_coefficients, function(standardized_coefficients) {
    .prepare_density_plot(object, parameter, parameter_mods, parameter_scale, component, standardized_coefficients,
      conditional, prior, TRUE, output_measure, transform, level, individual, density_method, density_control, prior_range)
  })
}

.prepare_plot_prior <- function(object, parameter = NULL, parameter_mods = NULL, parameter_scale = NULL,
                                standardized_coefficients = TRUE, output_measure = NULL, transform = NULL,
                                component = "auto", level = NULL, individual = FALSE, prior_range = NULL) {
  if (is.null(object[["fit"]])) {
    return(.prepare_declared_prior(object, parameter, parameter_mods, parameter_scale, standardized_coefficients,
                                   output_measure, transform, component, level, individual, prior_range))
  }
  .prepare_density_plot(object, parameter, parameter_mods, parameter_scale, component, standardized_coefficients,
    FALSE, TRUE, FALSE, output_measure, transform, level, individual, "KDE", NULL, prior_range)
}
