.density_target_unavailable <- function(message) {
  stop(errorCondition(message, class = "RoBMA_detached_density_unavailable", call = NULL))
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
  if (.effect_output_requested(effect) && !.is_effect_location_parameter(target)) {
    stop("'output_measure' and 'transform' are only available for effect-size location priors.", call. = FALSE)
  }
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
         posterior = NULL, prior = .density_prior_law_curve(laws[[i]], .effect_plot_transformation(effect), prior_range))
  })
  list(parameter = target, component = owner,
       label = if (.effect_output_active(effect)) effect$label else target,
       conditional = FALSE, method = "prior", transform = effect$transform,
       input_measure = effect$input_measure, output_measure = effect$output_measure,
       levels = levels, selected = indices, individual = individual, layers = layers)
}
