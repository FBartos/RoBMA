.density_target_unavailable <- function(message) {
  stop(errorCondition(message, class = "RoBMA_detached_density_unavailable", call = NULL))
}

# A standalone prior has no analysis, fitted labels or effect-size measure.
# Keep the declared distribution distinct from a prior-only model object.
.standalone_prior_scalar <- function(x) {
  if (!is.null(attr(x, "multiply_by", exact = TRUE))) return(FALSE)
  if (BayesTools::is.prior.mixture(x)) {
    return(all(vapply(seq_along(x), function(i) .standalone_prior_scalar(x[[i]]), logical(1))))
  }
  .density_literal_prior(x, allow_atoms = TRUE) && !BayesTools::is.prior.factor(x) &&
    !BayesTools::is.prior.PET(x) && !BayesTools::is.prior.PEESE(x)
}

.density_declared_window <- function(prior, prior_only) {

  members <- if (BayesTools::is.prior.mixture(prior)) unclass(prior) else list(prior)
  bounds <- range(unlist(lapply(members, range), use.names = FALSE))
  if (prior_only) range(pretty(bounds)) else bounds
}

.prepare_standalone_prior <- function(object, ..., par_name = "Prior", prior_range = NULL, xlim = NULL,
                                      n_points = 1000L, transformation = NULL, transformation_arguments = NULL,
                                      transformation_settings = !is.null(prior_range)) {
  if (...length()) {
    .prepared_plot_error("Use named prior preparation arguments. Supply graphical styles to draw_plot().")
  }
  if (!is.null(prior_range) && !is.null(xlim)) {
    .prepared_plot_error("Supply either 'prior_range' or 'xlim'.")
  }
  if (!.density_plot_string(par_name) || !.density_plot_flag(transformation_settings)) {
    .prepared_plot_error("Supply a text 'par_name' and a logical 'transformation_settings'.")
  }
  if (is.null(prior_range)) prior_range <- xlim
  if (!is.null(prior_range) && (!is.numeric(prior_range) || length(prior_range) != 2L ||
                                any(!is.finite(prior_range)) || prior_range[1L] >= prior_range[2L])) {
    .prepared_plot_error("Supply two finite increasing limits for the prior window.")
  }
  if (!is.null(transformation) && (!.density_plot_string(transformation) ||
      !transformation %in% c("lin", "exp", "tanh"))) {
    .density_target_unavailable("Detached priors support the named transformations 'lin', 'exp' and 'tanh'.")
  }
  if (!is.null(transformation_arguments)) {
    args <- transformation_arguments
    if (!identical(transformation, "lin") || !is.list(args) || is.null(names(args)) ||
        anyDuplicated(names(args)) || any(!names(args) %in% c("a", "b")) ||
        !all(vapply(args, .density_plot_number, logical(1))) || isTRUE(args$b == 0)) {
      .prepared_plot_error("Only 'lin' accepts transformation arguments. Supply finite 'a' and nonzero 'b'.")
    }
  }

  if (inherits(object, "prior_linear_density")) {
    law <- object
  } else {
    if (!.standalone_prior_scalar(object)) {
      .density_target_unavailable("Supply a numeric scalar prior, a mixture of scalar priors or a prior_linear_density.")
    }
    # The law owns both the continuous weight and all point probabilities,
    # including the inclusion probability of a spike-and-slab prior.
    law <- tryCatch(
      BayesTools::transformed_prior_density(list(value = object), "value", parameter = "value"),
      BayesTools_formula_measure_unavailable = function(e) .density_target_unavailable(conditionMessage(e))
    )
    if (is.null(prior_range)) {
      # Automatic windows, including finite truncation edges, are always in
      # source units. Never derive them from the law's numerical grid.
      prior_range <- .density_declared_window(object, prior_only = TRUE)
      transformation_settings <- FALSE
    }
  }
  curve <- .density_prior_law_curve(law, transformation, prior_range, n_points,
                                    transformation_arguments, transformation_settings)
  scale <- if (is.null(transformation)) "declared" else transformation
  layer <- list(id = "prior", name = par_name, scale = scale, posterior = NULL, prior = curve)
  list(parameter = par_name, component = "standalone", label = par_name,
       conditional = FALSE, method = "prior", transform = if (is.null(transformation)) "identity" else transformation,
       input_measure = "declared", output_measure = scale, prior_style = "ordinary", levels = NULL, selected = 1L,
       individual = FALSE, layers = list(layer))
}

# A prior-only analysis has a design and priors but no chain or source ID.
# Resolve the declared term through the same design used for prior printing.
.prepare_declared_prior <- function(object, parameter, parameter_mods, parameter_scale,
                                    standardized_coefficients, output_measure, transform,
                                    component, level, individual, prior_range = NULL) {

  BayesTools::check_bool(standardized_coefficients, "standardized_coefficients", allow_NA = FALSE)
  BayesTools::check_bool(individual, "individual", allow_NA = FALSE)
  selected <- .select_plot_prior_parameter(object, parameter, parameter_mods, parameter_scale,
    component = component, standardized_coefficients = standardized_coefficients)
  target <- selected[["label"]]
  owner <- selected[["source"]]
  effect <- .effect_output_setup(object, output_measure, transform)
  .check_plot_prior_output(effect, target)
  if (owner %in% c("mods", "location", "scale")) {
    info <- .plot_prior_formula_info(object, selected, include_unscaled = TRUE)
    parameter <- BayesTools::JAGS_parameter_names(target)
    if (!parameter %in% info$column_names && !standardized_coefficients) {
      .plot_prior_check_coordinates_unchanged(info, parameter, selected)
    }
    factor <- .plot_prior_factor_term(selected)
    if (factor && !any(c("prior.meandif", "prior.orthonormal") %in% class(selected$prior))) {
      .density_target_unavailable("This factor requires the design-specific prior renderer.")
    }
    law <- BayesTools::transformed_prior_density(info$prior_list, info$column_names,
      formula_scale = if (!standardized_coefficients) info$formula_scale,
      parameter = parameter, factor_levels = factor)
  } else if (inherits(selected$prior, "prior_linear_density")) {
    law <- selected$prior
  } else if (identical(owner, "outcome") && target %in% c("mu", "tau", "rho")) {
    law <- BayesTools::transformed_prior_density(stats::setNames(list(selected$prior), target),
      target, parameter = target)
  } else {
    .density_target_unavailable("This quantity requires a specialized prior renderer.")
  }
  levels <- if (inherits(law, "factor_prior_densities")) names(law)
  laws <- if (is.null(levels)) list(law) else law
  if (is.null(levels) && (!is.null(level) || individual)) {
    stop("'level' and 'individual' require a whole factor term.", call. = FALSE)
  }
  indices <- if (is.null(level)) seq_along(laws) else match(level, levels)
  if (!length(indices) || anyNA(indices) || anyDuplicated(indices)) {
    stop("'level' must name distinct declared levels.", call. = FALSE)
  }
  layers <- lapply(indices, function(i) {
    id <- if (is.null(levels)) target else paste0(target, "[", levels[i], "]")
    list(id = id, name = id, scale = if (standardized_coefficients) "declared" else "original",
         posterior = NULL, prior = .density_prior_law_curve(
           laws[[i]], .effect_plot_transformation(effect), prior_range,
           display_prior = if (standardized_coefficients || identical(owner, "outcome")) selected$prior,
           prior_only = TRUE))
  })
  list(parameter = target, component = owner,
       label = if (.effect_output_active(effect)) effect$label else target,
       conditional = FALSE, method = "prior", transform = effect$transform,
       input_measure = effect$input_measure, output_measure = effect$output_measure,
       prior_style = "ordinary", levels = levels, selected = indices, individual = individual, layers = layers)
}
