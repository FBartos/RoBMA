# ============================================================================ #
# jags-formula-args.R
# ============================================================================ #
#
# Shared construction of BayesTools formula arguments for JAGS fitting and
# bridge sampling.
#
# ============================================================================ #


.create_fit_scale_formula_prior_list <- function(priors, parameter) {

  if (inherits(priors[["scale"]], "RoBMA_scale_priors")) {
    return(priors[["scale"]][[parameter]])
  }

  priors[["scale"]]
}


# Resolve each predictor as one declaration. The bridge's exact zero-variance
# reduction uses the same location declaration as the sampling model.
.model_predictors <- function(data, priors) {
  predictors <- list()
  standardize <- .data_standardize_continuous_predictors(data)
  if (.is_data_mods(data) || .is_data_random(data)) {
    random <- .is_data_random(data)
    location <- if (random) "location" else "mods"
    predictors$mu <- BayesTools::bt_predictor(
      formula = .create_fit_formula_list(data, location),
      data = .create_fit_formula_data_list(data, location),
      priors = .create_fit_formula_prior_list(priors, location),
      scale = standardize,
      random = if (random) priors[["random"]],
      compile = if (random) .data_random_effects_compile(data)
    )
  }
  if (.is_data_scale(data)) {
    for (spec in .data_scale_component_specs(data)) {
      id <- spec[["parameter"]]
      predictors[[id]] <- BayesTools::bt_predictor(
        formula = .create_fit_scale_formula(spec[["formula"]], data),
        data = spec[["data"]],
        priors = .create_fit_scale_formula_prior_list(priors, id),
        scale = standardize
      )
    }
  }
  predictors
}

.optional_jags_value <- function(x) {

  if (length(x) > 0L) {
    return(x)
  }

  NULL
}
