### check specified prior distributions whether they follow basic requirements
.check_prior.effect                   <- function(prior) {

  prior <- .check_prior.simple_or_point(prior, prior_name = "prior_effect")

  return(prior)
}
.check_prior.heterogeneity            <- function(prior, prior_name = "prior_heterogeneity") {

  prior <- .check_prior.simple_or_point(prior, prior_name = prior_name)

  # check range restriction
  if (BayesTools::is.prior.point(prior) && mean(prior) < 0) {
    stop("Point prior distribution for '", prior_name, "' must be at least 0.", call. = FALSE)
  }
  prior <- .restrict_prior_support(prior, prior_name, lower = 0)

  if (!BayesTools::is.prior.point(prior) &&
      prior[["truncation"]][["lower"]] >= prior[["truncation"]][["upper"]]) {
    stop("The '", prior_name,
         "' prior has an empty truncation interval after support restriction.",
         call. = FALSE)
  }

  return(prior)
}
# Completes an unbounded truncation to the parameter support with a warning
# (e.g., the default (-Inf, Inf) of prior("normal")), but refuses a finite
# truncation point outside the support instead of silently rewriting it.
.restrict_prior_support               <- function(prior, prior_name, lower = -Inf, upper = Inf) {

  truncation <- prior[["truncation"]]
  if (truncation[["lower"]] < lower) {
    if (is.finite(truncation[["lower"]])) {
      stop(sprintf(
        "The lower truncation point of the '%s' prior distribution (%s) is below %s, outside the parameter support. Specify a truncation within [%s, %s].",
        prior_name, format(truncation[["lower"]]), format(lower), format(lower), format(upper)
      ), call. = FALSE)
    }
    warning(sprintf("Lower truncation point for '%s' prior distribution must be at least %s. The prior distribution was modified.", prior_name, format(lower)),
            immediate. = TRUE, call. = FALSE)
    prior[["truncation"]][["lower"]] <- lower
  }
  if (truncation[["upper"]] > upper) {
    if (is.finite(truncation[["upper"]])) {
      stop(sprintf(
        "The upper truncation point of the '%s' prior distribution (%s) is above %s, outside the parameter support. Specify a truncation within [%s, %s].",
        prior_name, format(truncation[["upper"]]), format(upper), format(lower), format(upper)
      ), call. = FALSE)
    }
    warning(sprintf("Upper truncation point for '%s' prior distribution must be at most %s. The prior distribution was modified.", prior_name, format(upper)),
            immediate. = TRUE, call. = FALSE)
    prior[["truncation"]][["upper"]] <- upper
  }

  return(prior)
}
.is_prior_random                      <- function(prior) {

  inherits(prior, "prior_random")
}
.check_prior.simple_or_point          <- function(prior, prior_name) {

  # check object type
  if (!BayesTools::is.prior(prior))
    stop(sprintf("The '%s' argument must be a prior distribution.", prior_name), call. = FALSE)
  if (!(BayesTools::is.prior.simple(prior) || BayesTools::is.prior.point(prior)))
    stop(sprintf("The '%s' argument must be a either a simple or point prior distribution.", prior_name), call. = FALSE)
  .check_prior.not_bias(prior, prior_name)
  .check_prior.not_discrete(prior, prior_name)

  return(prior)
}
.check_prior.not_bias                 <- function(prior, prior_name) {

  # PET and PEESE priors carry the simple-prior class but define bias terms
  if (BayesTools::is.prior.PET(prior) || BayesTools::is.prior.PEESE(prior))
    stop(sprintf("The '%s' argument must not be a PET or PEESE prior distribution; these specify publication bias adjustments.", prior_name), call. = FALSE)

  return(invisible(TRUE))
}
.check_prior.not_discrete             <- function(prior, prior_name) {

  # non-point discrete priors (e.g., Bernoulli) carry the simple-prior class
  # but do not define a continuous model parameter
  if (BayesTools::is.prior.discrete(prior) && !BayesTools::is.prior.point(prior))
    stop(sprintf("Non-point discrete priors are not supported for '%s'; use a point or continuous prior.", prior_name), call. = FALSE)

  return(invisible(TRUE))
}
.check_prior.restricted_01            <- function(prior, prior_name) {

  prior <- .check_prior.simple_or_point(prior, prior_name)

  # check range restriction
  if (BayesTools::is.prior.point(prior) && (mean(prior) < 0 || mean(prior) > 1)) {
    stop(sprintf("Point prior distribution for '%s' must be within [0, 1].", prior_name), call. = FALSE)
  }
  prior <- .restrict_prior_support(prior, prior_name, lower = 0, upper = 1)

  if (!BayesTools::is.prior.point(prior) &&
      prior[["truncation"]][["lower"]] >= prior[["truncation"]][["upper"]]) {
    stop("The '", prior_name,
         "' prior has an empty truncation interval after support restriction.",
         call. = FALSE)
  }

  return(prior)
}
.check_prior.term                     <- function(prior) {

  # check object type
  if (!BayesTools::is.prior(prior))
    stop("The 'prior_mods' / 'prior_scale' arguments must be a prior distribution.", call. = FALSE)
  if (BayesTools::is.prior.regularized(prior))
    return(invisible(TRUE))
  if (!(BayesTools::is.prior.simple(prior) || BayesTools::is.prior.point(prior) || BayesTools::is.prior.factor(prior)))
    stop("The 'prior_mods' / 'prior_scale' arguments for predictors must be a either a simple, factor, or point prior distribution.", call. = FALSE)
  .check_prior.not_bias(prior, "prior_mods' / 'prior_scale")
  .check_prior.not_discrete(prior, "prior_mods' / 'prior_scale")

  return()
}

.check_prior.formula_intercept <- function(prior, parameter) {

  argument <- paste0("prior_", parameter)
  tryCatch({
    if (parameter == "scale") {
      if (BayesTools::is.prior.point(prior) && mean(prior) <= 0) {
        stop("The 'intercept' prior in '", argument,
          "' must be strictly positive because scale regression uses log(intercept).", call. = FALSE)
      }
      prior <- .check_prior.heterogeneity(prior, prior_name = argument)
    } else {
      prior <- .check_prior.simple_or_point(prior, prior_name = argument)
    }
    prior
  }, error = function(error) {
    stop(structure(list(message = conditionMessage(error), call = NULL),
      class = c("RoBMA_prior_error", "error", "condition")))
  })
}

.prior_intercept_conflict <- function(argument, competing = NULL, invalid = FALSE) {

  message <- if (!is.null(competing)) {
    paste0("The 'intercept' entry in '", argument,
      "' overrides the complete intercept prior and leaves the explicitly supplied '",
      competing, "' without a consumer. Specify the complete intercept in one place: ",
      "use '", argument, "', or use the global prior arguments without a formula-list intercept.")
  } else if (invalid) {
    paste0("The 'intercept' entry in '", argument,
      "' must be a complete prior distribution. Supply it in '", argument,
      "', or use the global prior arguments without a formula-list intercept.")
  } else {
    alternative <- sub("_null$", "", argument)
    paste0("The 'intercept' entry in '", argument,
      "' is unavailable. Supply the complete intercept prior in '", alternative,
      "', or use the global prior arguments without a formula-list intercept.")
  }
  stop(structure(list(message = message, call = NULL),
    class = c("RoBMA_prior_intercept_conflict", "RoBMA_prior_error", "error", "condition")))
}

.resolve_prior_intercepts <- function(
    data, prior_mods, prior_mods_null, prior_scale, prior_scale_null,
    effect_supplied, effect_null_supplied = FALSE, heterogeneity_supplied,
    heterogeneity_null_supplied = FALSE, model_average = FALSE,
    random_prior = FALSE) {

  has_intercept <- function(prior) {
    is.list(prior) && !BayesTools::is.prior(prior) && "intercept" %in% names(prior)
  }
  whole_override <- function(alternative, null, argument) {
    if (!missing(null) && has_intercept(null)) {
      .prior_intercept_conflict(paste0(argument, "_null"))
    }
    supplied <- !missing(alternative) && has_intercept(alternative)
    if (supplied && !BayesTools::is.prior(alternative[["intercept"]])) {
      .prior_intercept_conflict(argument, invalid = TRUE)
    }
    supplied
  }
  structural_zero <- .is_data_mods(data) &&
    attr(stats::terms(attr(data[["mods"]], "formula")), "intercept") == 0L
  effect_override <- .is_data_mods(data) && whole_override(prior_mods, prior_mods_null, "prior_mods")
  if (effect_override && !structural_zero) {
    if (effect_supplied) .prior_intercept_conflict("prior_mods", "prior_effect")
    if (effect_null_supplied) .prior_intercept_conflict("prior_mods", "prior_effect_null")
  }

  scale_overrides <- logical()
  global_sd_consumed <- TRUE
  if (.is_data_scale(data)) {
    specs <- .data_scale_component_specs(data)
    component_scale <- inherits(data[["scale"]], "RoBMA_scale_components")
    alt <- if (!missing(prior_scale)) prior_scale else NULL
    null <- if (!missing(prior_scale_null)) prior_scale_null else NULL
    if (component_scale) {
      if (!is.null(alt) && !isFALSE(alt)) {
        alt <- .assign_prior_list.scale_match_components(alt, specs, "prior_scale")
      }
      if (!is.null(null) && !isFALSE(null)) {
        null <- .assign_prior_list.scale_match_components(null, specs, "prior_scale_null")
      }
    }
    scale_overrides <- vapply(names(specs), function(component) {
      alternative <- if (component_scale && is.list(alt)) alt[[component]] else alt
      null_component <- if (component_scale && is.list(null)) null[[component]] else null
      whole_override(alternative, null_component, "prior_scale")
    }, logical(1))
    unscaled_blocks <- FALSE
    if (.is_data_random(data)) {
      terms <- attr(data[["location"]], "random_effects")[["terms"]]
      block_names <- vapply(terms, `[[`, character(1), "block_name")
      components <- .assign_prior.random_component_labels(terms, block_names)
      sources <- .assign_prior.random_scale_sources(data)
      unscaled_blocks <- any(!block_names %in% names(sources) & !components %in% names(sources))
    }
    global_sd_consumed <- any(!scale_overrides) || unscaled_blocks
    gate_consumed <- model_average && .is_data_random(data)
    if (any(scale_overrides) && !global_sd_consumed && !gate_consumed && !random_prior) {
      if (heterogeneity_supplied) .prior_intercept_conflict("prior_scale", "prior_heterogeneity")
      if (heterogeneity_null_supplied) .prior_intercept_conflict("prior_scale", "prior_heterogeneity_null")
    }
  }
  list(effect_override = effect_override, structural_zero = structural_zero,
    scale_overrides = scale_overrides, global_sd_consumed = global_sd_consumed)
}
.check_prior_specification_conflict   <- function(prior_unit_information_sd, prior_informed_field) {

  # check that both UISD and informed priors are not specified simultaneously
  if (!missing(prior_unit_information_sd) && !missing(prior_informed_field)) {
    stop(paste0(
      "Both 'prior_unit_information_sd' and 'prior_informed_field' were specified. ",
      "These arguments are mutually exclusive: 'prior_unit_information_sd' is used to scale default priors, ",
      "while 'prior_informed_field' uses pre-specified informed prior distributions that do not rely on UISD scaling."
    ), call. = FALSE)
  }

  return()
}
.check_prior_informed_subfield        <- function(prior_informed_field, prior_informed_subfield) {

  if (missing(prior_informed_field) && !missing(prior_informed_subfield)) {
    stop(
      "'prior_informed_subfield' can only be specified together with 'prior_informed_field'.",
      call. = FALSE
    )
  }

  return()
}
.check_glmm_nuisance_prior_match      <- function(data, prior_baserate, prior_lograte) {

  if (.data_outcome_type(data) == "bin" && !missing(prior_lograte)) {
    stop(
      "'prior_lograte' is only used for Poisson GLMM models with measure = 'IRR'. ",
      "Use 'prior_baserate' for binomial GLMM models with measure = 'OR'.",
      call. = FALSE
    )
  }
  if (.data_outcome_type(data) == "pois" && !missing(prior_baserate)) {
    stop(
      "'prior_baserate' is only used for binomial GLMM models with measure = 'OR'. ",
      "Use 'prior_lograte' for Poisson GLMM models with measure = 'IRR'.",
      call. = FALSE
    )
  }

  return()
}
.get_prior_bias_type                  <- function(prior) {
  if (BayesTools::is.prior.none(prior)) {
    bias_type <- "none"
  } else if (.prior_is_selection_kernel(prior)) {
    bias_type <- "selmodel"
  } else if (BayesTools::is.prior.PET(prior)) {
    bias_type <- "PET"
  } else if (BayesTools::is.prior.PEESE(prior)) {
    bias_type <- "PEESE"
  } else {
    stop("The publication bias prior was not recognized", call. = FALSE)
  }
  return(bias_type)
}

# helper function for defining the default lograte prior for IRR models
.get_default_lograte_prior            <- function(x1i, x2i, t1i, t2i) {

  if (anyNA(x1i) || anyNA(x2i) || anyNA(t1i) || anyNA(t2i)) {
    stop("Default 'prior_lograte' requires complete Poisson event counts and person-times.", call. = FALSE)
  }

  total_events <- sum(as.numeric(x1i) + as.numeric(x2i))
  total_time   <- sum(t1i + t2i)
  if (!is.finite(total_events) || total_events <= 0) {
    stop("Default 'prior_lograte' requires at least one observed Poisson event. Specify 'prior_lograte' manually for all-zero event counts.", call. = FALSE)
  }
  if (!is.finite(total_time) || total_time <= 0) {
    stop("Default 'prior_lograte' requires positive finite total person-time.", call. = FALSE)
  }

  # compute the pooled crude log-rate for the mean
  mu_prior <- log(total_events / total_time)
  if (!is.finite(mu_prior)) {
    stop("Default 'prior_lograte' could not be computed from the supplied Poisson data.", call. = FALSE)
  }

  # define the prior object
  prior <- BayesTools::prior_factor("normal", parameters = list(mean = mu_prior, sd = RoBMA.get_option("default_lograte.sd")), contrast = "independent")

  return(prior)
}

# priors rescaling function
.rescale_prior_object <- function(prior, rescale_priors) {
  # re-scaling prior distributions

  # no need if re-scaling is not specified
  if (missing(rescale_priors) || rescale_priors == 1)
    return(prior)

  # no need for point / no prior distributions
  if (BayesTools::is.prior.point(prior) || BayesTools::is.prior.none(prior))
    return(prior)

  # Rescaling a group applies to its coefficient after all its scale draws.
  # This preserves the declared global prior, including finite truncation.
  if (BayesTools::is.prior.regularized(prior) && !BayesTools::is.prior.simple(prior)) {
    attr(prior, "regularized_scale_multiplier") <- rescale_priors
    return(prior)
  }

  # only specific prior distributions can be rescaled
  # (UPGRADE: once BayesTools incorporates direct scaling, extend to all kinds of priors)
  can_be_rescaled <- c("normal", "mnormal", "laplace", "cauchy", "mcauchy", "t", "mt", "invgamma")
  if (!is.element(prior[["distribution"]], can_be_rescaled))
    stop(sprintf(
      paste0("The '%1$s' prior distribution cannot be rescaled using the 'rescale_priors' argument. ",
             "Only one of the following distributions can be rescaled: %2$s"),
      prior[["distribution"]],
      paste0("'", can_be_rescaled, "'", collapse = ", ")
    ), call. = FALSE)

  if (prior[["distribution"]] %in% c("normal", "mnormal")) {
    prior[["parameters"]][["sd"]] <- prior[["parameters"]][["sd"]] * rescale_priors
  } else if (prior[["distribution"]] %in% c("laplace", "cauchy", "mcauchy", "t", "mt", "invgamma")) {
    prior[["parameters"]][["scale"]] <- prior[["parameters"]][["scale"]] * rescale_priors
  }

  # A fixed ridge/lasso can also be the unnamed-term default of a named group.
  spec <- attr(prior, "regularized_spec", exact = TRUE)
  if (!is.null(spec)) {
    spec[["scale"]] <- spec[["scale"]] * rescale_priors
    attr(prior, "regularized_spec") <- spec
  }

  return(prior)
}

### prior specification functions
.check_component_prior_presence <- function(supplied, present, argument, component) {

  if (isTRUE(supplied) && !isTRUE(present)) {
    stop(
      gettextf(
        "The '%1$s' argument can be used only when '%2$s' is specified.",
        argument,
        component
      ),
      call. = FALSE
    )
  }

  invisible(TRUE)
}

.check_and_list_priors.brma <- function(
    prior_effect, prior_heterogeneity,
    prior_mods, prior_scale,
    prior_heterogeneity_allocation, prior_bias,
    prior_baserate, prior_lograte,
    rescale_priors,
    prior_unit_information_sd,
    prior_informed_field, prior_informed_subfield,
    data, measure,
    bias_type, steps, weightfunction_model = BayesTools::selection_model()) {

  prior_supplied <- c(effect = !missing(prior_effect),
    heterogeneity = !missing(prior_heterogeneity))
  ### check input
  if (!missing(rescale_priors))
    BayesTools::check_real(rescale_priors, "rescale_priors", lower = 0, allow_bound = FALSE, allow_NA = FALSE)
  if (!missing(prior_unit_information_sd))
    BayesTools::check_real(prior_unit_information_sd, "prior_unit_information_sd", lower = 0, allow_bound = FALSE, allow_NA = FALSE)
  if (!missing(prior_informed_field))
    BayesTools::check_char(prior_informed_field, "prior_informed_field", allow_values = c("medicine"), allow_NA = FALSE)
  if (!missing(prior_informed_subfield))
    BayesTools::check_char(prior_informed_subfield, "prior_informed_subfield", allow_NA = FALSE)
  .check_prior_informed_subfield(prior_informed_field, prior_informed_subfield)
  .check_prior_specification_conflict(prior_unit_information_sd, prior_informed_field)
  .check_glmm_nuisance_prior_match(data, prior_baserate, prior_lograte)
  .check_component_prior_presence(
    supplied  = !missing(prior_mods),
    present   = .is_data_mods(data),
    argument  = "prior_mods",
    component = "mods"
  )
  .check_component_prior_presence(
    supplied  = !missing(prior_scale),
    present   = .is_data_scale(data),
    argument  = "prior_scale",
    component = "scale"
  )
  .check_component_prior_presence(
    supplied  = !missing(prior_heterogeneity_allocation),
    present   = .is_data_multilevel(data),
    argument  = "prior_heterogeneity_allocation",
    component = "cluster"
  )
  if (!missing(steps))
    BayesTools::check_real(steps, "steps", lower = 0, upper = 1, allow_bound = FALSE, check_length = FALSE, allow_NA = FALSE)

  ### set prior distributions
  measure       <- .data_measure(data)
  prior_outcome <- list()
  is_random     <- .is_data_random(data)
  is_fixed_mv   <- .is_data_known_v(data) && !is_random
  if (is_fixed_mv) {
    .check_component_prior_presence(
      supplied  = !missing(prior_heterogeneity),
      present   = FALSE,
      argument  = "prior_heterogeneity",
      component = "random"
    )
  }
  is_random_prior_heterogeneity <- prior_supplied[["heterogeneity"]] &&
    .is_prior_random(prior_heterogeneity)
  if (is_random_prior_heterogeneity) {
    .check_prior.random_gate_action(prior_heterogeneity)
  }
  if (is_random_prior_heterogeneity || (is_random && prior_supplied[["heterogeneity"]])) {
    .check_prior.random_multiply_by(prior_heterogeneity, "prior_heterogeneity")
  }
  random_prior_needs_default_scale <- is_random_prior_heterogeneity &&
    !.assign_prior.random_has_scale(prior_heterogeneity)

  intercepts <- .resolve_prior_intercepts(
    data = data, prior_mods = prior_mods, prior_scale = prior_scale,
    effect_supplied = prior_supplied[["effect"]],
    heterogeneity_supplied = prior_supplied[["heterogeneity"]],
    random_prior = is_random_prior_heterogeneity
  )

  if (is_random_prior_heterogeneity && !is_random) {
    stop(
      "'prior_heterogeneity = BayesTools::prior_random(...)' can be used only when 'random' is specified.",
      call. = FALSE
    )
  }

  prior_outcome[["mu"]] <- if (missing(prior_effect) &&
      (intercepts[["effect_override"]] || intercepts[["structural_zero"]])) {
    NULL
  } else {
    .assign_prior.simple(
      prior = prior_effect, parameter = "effect", measure = measure,
      data = data, prior_unit_information_sd = prior_unit_information_sd,
      prior_informed_field = prior_informed_field, prior_informed_subfield = prior_informed_subfield,
      rescale_priors = rescale_priors
    )
  }
  if (is_fixed_mv) {
    prior_outcome[["tau"]] <- BayesTools::prior("spike", parameters = list(0))
  } else if (.is_data_scale(data) && !intercepts[["global_sd_consumed"]]) {
    prior_outcome[["tau"]] <- NULL
  } else if (is_random_prior_heterogeneity &&
      (.is_data_scale(data) || random_prior_needs_default_scale)) {
    prior_outcome[["tau"]] <- .assign_prior.simple(
      parameter = "heterogeneity", measure = measure,
      data = data, prior_unit_information_sd = prior_unit_information_sd,
      prior_informed_field = prior_informed_field, prior_informed_subfield = prior_informed_subfield,
      rescale_priors = rescale_priors
    )
  } else if (!is_random_prior_heterogeneity) {
    prior_outcome[["tau"]] <- .assign_prior.simple(
      prior = prior_heterogeneity, parameter = "heterogeneity", measure = measure,
      data = data, prior_unit_information_sd = prior_unit_information_sd,
      prior_informed_field = prior_informed_field, prior_informed_subfield = prior_informed_subfield,
      rescale_priors = rescale_priors
    )
  }

  # only for multilevel models
  if (.is_data_multilevel(data)) {
    prior_outcome[["rho"]]   <- .assign_prior.heterogeneity_allocation(prior = prior_heterogeneity_allocation)
    # gamma is an auxiliary parameter for non-centered random-effects parameterization (cluster-level)
    prior_outcome[["gamma"]] <- BayesTools::prior_factor("normal", parameters = list("mean" = 0, "sd" = 1), contrast = "independent")
  }
  # only for glmm models of OR
  if (.data_outcome_type(data) == "bin") {
    prior_outcome[["pi"]]    <- .assign_prior.baserate(prior = prior_baserate)
    # theta is an auxiliary parameter for non-centered random-effects parameterization (for estimate-level)
    # (these are marginalized in the normal model)
    prior_outcome[["theta"]] <- BayesTools::prior_factor("normal", parameters = list("mean" = 0, "sd" = 1), contrast = "independent")
  }
  # only for glmm models of IRR
  if (.data_outcome_type(data) == "pois") {
    prior_outcome[["phi"]] <- .assign_prior.lograte(prior = prior_lograte, data)
    # theta is an auxiliary parameter for non-centered random-effects parameterization (for estimate-level)
    # (these are marginalized in the normal model)
    prior_outcome[["theta"]] <- BayesTools::prior_factor("normal", parameters = list("mean" = 0, "sd" = 1), contrast = "independent")
  }
  # only for selection / PET / PEESE models
  if (!missing(bias_type)) {
    prior_outcome[["bias"]] <- .assign_prior.bias(
      prior = prior_bias, measure = measure, data = data, prior_unit_information_sd = prior_unit_information_sd,
      bias_type = bias_type, steps = steps, weightfunction_model = weightfunction_model)
  }


  if (.is_data_mods(data)) {
    prior_mods <- .assign_prior_list.terms(
      prior_list = prior_mods, prior_intercept = prior_outcome[["mu"]], parameter = "mods",
      measure = measure, data = data,  prior_unit_information_sd = prior_unit_information_sd,
      prior_informed_field = prior_informed_field, prior_informed_subfield = prior_informed_subfield,
      rescale_priors = rescale_priors)
    prior_outcome[["mu"]] <- NULL # the prior is forwarded through "mods" to the intercept
  } else {
    prior_mods <- NULL
  }

  prior_random_sd <- prior_outcome[["tau"]]
  if (.is_data_scale(data)) {
    prior_scale <- .assign_prior_list.scale(
      prior_list = prior_scale, prior_intercept = prior_outcome[["tau"]],
      measure = measure, data = data,  prior_unit_information_sd = prior_unit_information_sd,
      prior_informed_field = prior_informed_field, prior_informed_subfield = prior_informed_subfield,
      rescale_priors = rescale_priors)
    prior_outcome[["tau"]] <- NULL # the prior is forwarded through "scale" to the log(intercept)
  } else {
    prior_scale <- NULL
  }

  prior_location <- .assign_prior.location(
    prior_effect = prior_outcome[["mu"]],
    prior_mods   = prior_mods,
    data         = data
  )

  if (is_random) {
    if (!is_random_prior_heterogeneity || random_prior_needs_default_scale) {
      preview_defaults <- .assign_prior.random_preview_defaults(data, prior_random_sd)
      preview_prior <- if (is_random_prior_heterogeneity) {
        .assign_prior.random_complete(
          prior    = prior_heterogeneity,
          defaults = preview_defaults
        )
      } else {
        preview_defaults
      }
      random_formula_design <- .compile_prior_random_formula_design(
        data           = data,
        prior_location = prior_location,
        prior_random   = preview_prior
      )
    }
    prior_random <- if (is_random_prior_heterogeneity) {
      if (random_prior_needs_default_scale) {
        random_defaults <- .assign_prior.random(
          prior          = prior_random_sd,
          formula_design = random_formula_design,
          sd_sources     = if (.is_data_scale(data)) {
            .assign_prior.random_scale_sources(data)
          } else {
            NULL
          }
        )
        .assign_prior.random_complete(
          prior    = prior_heterogeneity,
          defaults = random_defaults
        )
      } else {
        prior_heterogeneity
      }
    } else {
      .assign_prior.random(
        prior          = prior_random_sd,
        formula_design = random_formula_design,
        sd_sources     = if (.is_data_scale(data)) {
          .assign_prior.random_scale_sources(data)
        } else {
          NULL
        }
      )
    }
    prior_outcome[["tau"]] <- NULL
  } else {
    prior_random <- NULL
  }

  if (is_random) {
    prior_outcome[["mu"]] <- NULL
    .validate_prior_random(
      data           = data,
      prior_location = prior_location,
      prior_random   = prior_random
    )
    if (is_random_prior_heterogeneity && .is_data_scale(data)) {
      prior_random <- .bind_positive_scale_sources(prior_random, data)
    }
  }

  priors <- list(
    outcome  = prior_outcome,
    mods     = prior_mods,
    scale    = prior_scale,
    random   = prior_random,
    location = prior_location
  )
  .check_glmm_no_bias_priors(data, priors)

  return(priors)
}


.check_and_list_priors.RoBMA <- function(
    prior_effect, prior_heterogeneity,
    prior_mods, prior_scale,
    prior_heterogeneity_allocation, prior_bias,
    prior_effect_null, prior_heterogeneity_null,
    prior_mods_null, prior_scale_null,
    prior_heterogeneity_allocation_null, prior_bias_null,
    prior_baserate, prior_lograte,
    rescale_priors,
    prior_unit_information_sd,
    prior_informed_field, prior_informed_subfield,
    data, model_type, random_component_averaging = FALSE,
    weightfunction_model = BayesTools::selection_model()) {

  prior_supplied <- c(effect = !missing(prior_effect), effect_null = !missing(prior_effect_null),
    heterogeneity = !missing(prior_heterogeneity), heterogeneity_null = !missing(prior_heterogeneity_null))
  ### check input
  if (!missing(rescale_priors))
    BayesTools::check_real(rescale_priors, "rescale_priors", lower = 0, allow_bound = FALSE, allow_NA = FALSE)
  if (!missing(prior_unit_information_sd))
    BayesTools::check_real(prior_unit_information_sd, "prior_unit_information_sd", lower = 0, allow_bound = FALSE, allow_NA = FALSE)
  if (!missing(prior_informed_field))
    BayesTools::check_char(prior_informed_field, "prior_informed_field", allow_values = c("medicine"), allow_NA = FALSE)
  if (!missing(prior_informed_subfield))
    BayesTools::check_char(prior_informed_subfield, "prior_informed_subfield", allow_NA = FALSE)
  .check_prior_informed_subfield(prior_informed_field, prior_informed_subfield)
  .check_prior_specification_conflict(prior_unit_information_sd, prior_informed_field)
  .check_glmm_nuisance_prior_match(data, prior_baserate, prior_lograte)
  .check_component_prior_presence(
    supplied  = !missing(prior_mods),
    present   = .is_data_mods(data),
    argument  = "prior_mods",
    component = "mods"
  )
  .check_component_prior_presence(
    supplied  = !missing(prior_mods_null),
    present   = .is_data_mods(data),
    argument  = "prior_mods_null",
    component = "mods"
  )
  .check_component_prior_presence(
    supplied  = !missing(prior_scale),
    present   = .is_data_scale(data),
    argument  = "prior_scale",
    component = "scale"
  )
  .check_component_prior_presence(
    supplied  = !missing(prior_scale_null),
    present   = .is_data_scale(data),
    argument  = "prior_scale_null",
    component = "scale"
  )
  .check_component_prior_presence(
    supplied  = !missing(prior_heterogeneity_allocation),
    present   = .is_data_multilevel(data),
    argument  = "prior_heterogeneity_allocation",
    component = "cluster"
  )
  .check_component_prior_presence(
    supplied  = !missing(prior_heterogeneity_allocation_null),
    present   = .is_data_multilevel(data),
    argument  = "prior_heterogeneity_allocation_null",
    component = "cluster"
  )
  if (!missing(model_type))
    BayesTools::check_char(model_type, "model_type", allow_values = c("2w", "6w", "PP", "PSMA"))
  BayesTools::check_bool(
    random_component_averaging,
    "random_component_averaging"
  )

  ### set prior distributions
  measure       <- .data_measure(data)
  prior_outcome <- list()
  is_random     <- .is_data_random(data)
  is_fixed_mv   <- .is_data_known_v(data) && !is_random
  if (is_fixed_mv) {
    .check_component_prior_presence(
      supplied  = !missing(prior_heterogeneity),
      present   = FALSE,
      argument  = "prior_heterogeneity",
      component = "random"
    )
    .check_component_prior_presence(
      supplied  = !missing(prior_heterogeneity_null),
      present   = FALSE,
      argument  = "prior_heterogeneity_null",
      component = "random"
    )
  }
  if (is_random && !random_component_averaging) {
    stop(
      "Random-component model averaging must be enabled explicitly.",
      call. = FALSE
    )
  }
  is_random_prior_heterogeneity <- prior_supplied[["heterogeneity"]] &&
    .is_prior_random(prior_heterogeneity)
  if (is_random_prior_heterogeneity) {
    .check_prior.random_gate_action(prior_heterogeneity)
  }
  if (is_random_prior_heterogeneity || (is_random && prior_supplied[["heterogeneity"]])) {
    .check_prior.random_multiply_by(prior_heterogeneity, "prior_heterogeneity")
  }
  if (is_random && prior_supplied[["heterogeneity_null"]]) {
    .check_prior.random_multiply_by(prior_heterogeneity_null, "prior_heterogeneity_null")
  }
  if (is_random_prior_heterogeneity && !is_random) {
    stop(
      "'prior_heterogeneity = BayesTools::prior_random(...)' can be used only when 'random' is specified.",
      call. = FALSE
    )
  }

  intercepts <- .resolve_prior_intercepts(
    data = data, prior_mods = prior_mods, prior_mods_null = prior_mods_null,
    prior_scale = prior_scale, prior_scale_null = prior_scale_null,
    effect_supplied = prior_supplied[["effect"]], effect_null_supplied = prior_supplied[["effect_null"]],
    heterogeneity_supplied = prior_supplied[["heterogeneity"]],
    heterogeneity_null_supplied = prior_supplied[["heterogeneity_null"]],
    model_average = TRUE, random_prior = is_random_prior_heterogeneity
  )

  prior_outcome[["mu"]] <- if (missing(prior_effect) &&
      (intercepts[["effect_override"]] || intercepts[["structural_zero"]])) {
    .assign_prior.simple_mixture(
      prior = prior_effect, prior_null = prior_effect_null, parameter = "effect", measure = measure,
      data = data, prior_unit_information_sd = prior_unit_information_sd,
      prior_informed_field = prior_informed_field, prior_informed_subfield = prior_informed_subfield,
      rescale_priors = rescale_priors, components_only = TRUE, default_required = FALSE
    )
    NULL
  } else {
    .assign_prior.simple_mixture(
      prior = prior_effect, prior_null = prior_effect_null, parameter = "effect", measure = measure,
      data = data, prior_unit_information_sd = prior_unit_information_sd,
      prior_informed_field = prior_informed_field, prior_informed_subfield = prior_informed_subfield,
      rescale_priors = rescale_priors
    )
  }
  heterogeneity_args <- list(
    parameter      = "heterogeneity",
    measure        = measure,
    data           = data,
    rescale_priors = rescale_priors
  )
  if (!is_random_prior_heterogeneity && !missing(prior_heterogeneity)) {
    heterogeneity_args["prior"] <- list(prior_heterogeneity)
  }
  if (!missing(prior_heterogeneity_null)) {
    heterogeneity_args["prior_null"] <- list(prior_heterogeneity_null)
  }
  if (!missing(prior_unit_information_sd)) {
    heterogeneity_args[["prior_unit_information_sd"]] <- prior_unit_information_sd
  }
  if (!missing(prior_informed_field)) {
    heterogeneity_args[["prior_informed_field"]] <- prior_informed_field
  }
  if (!missing(prior_informed_subfield)) {
    heterogeneity_args[["prior_informed_subfield"]] <- prior_informed_subfield
  }
  random_mixture <- NULL
  prior_outcome[["tau"]] <- if (is_fixed_mv) {
    BayesTools::prior("spike", parameters = list(0))
  } else if (.is_data_scale(data) && !intercepts[["global_sd_consumed"]]) {
    if (is_random) {
      components <- do.call(.assign_prior.simple_mixture, c(heterogeneity_args,
        list(components_only = TRUE, default_required = FALSE)))
      random_mixture <- .assign_prior.random_mixture_parts(
        default_slab = NULL, components = components)
      random_mixture[["slab"]]
    } else {
      NULL
    }
  } else {
    do.call(.assign_prior.simple_mixture, heterogeneity_args)
  }
  if (is_random && is.null(random_mixture)) {
    default_slab_args <- heterogeneity_args[
      !names(heterogeneity_args) %in% c("prior", "prior_null")
    ]
    random_mixture <- .assign_prior.random_mixture_parts(
      prior         = prior_outcome[["tau"]],
      default_slab  = do.call(.assign_prior.simple, default_slab_args)
    )
    prior_outcome[["tau"]] <- random_mixture[["slab"]]
  }
  # only for multilevel models
  if (.is_data_multilevel(data)) {
    prior_outcome[["rho"]]   <- .assign_prior.heterogeneity_allocation_mixture(
      prior = prior_heterogeneity_allocation, prior_null = prior_heterogeneity_allocation_null)
    # gamma is an auxiliary parameter for non-centered random-effects parameterization (cluster-level)
    prior_outcome[["gamma"]] <- BayesTools::prior_factor("normal", parameters = list("mean" = 0, "sd" = 1), contrast = "independent")
  }
  # only for glmm models of OR
  if (.data_outcome_type(data) == "bin") {
    prior_outcome[["pi"]]    <- .assign_prior.baserate(prior = prior_baserate)
    # theta is an auxiliary parameter for non-centered random-effects parameterization (for estimate-level)
    # (these are marginalized in the normal model)
    prior_outcome[["theta"]] <- BayesTools::prior_factor("normal", parameters = list("mean" = 0, "sd" = 1), contrast = "independent")
  }
  # only for glmm models of IRR
  if (.data_outcome_type(data) == "pois") {
    prior_outcome[["phi"]] <- .assign_prior.lograte(prior = prior_lograte, data)
    # theta is an auxiliary parameter for non-centered random-effects parameterization (for estimate-level)
    # (these are marginalized in the normal model)
    prior_outcome[["theta"]] <- BayesTools::prior_factor("normal", parameters = list("mean" = 0, "sd" = 1), contrast = "independent")
  }
  # only for RoBMA
  if (!missing(model_type)) {
    prior_outcome[["bias"]] <- .assign_prior.bias_mixture(
      prior = prior_bias, prior_null = prior_bias_null, measure = measure,
      data = data, prior_unit_information_sd = prior_unit_information_sd, model_type = model_type,
      weightfunction_model = weightfunction_model
    )
  }


  if (.is_data_mods(data)) {
    prior_mods <- .assign_prior_list.terms_mixture(
      prior_list = prior_mods, prior_list_null = prior_mods_null, prior_intercept = prior_outcome[["mu"]], parameter = "mods",
      measure = measure, data = data,  prior_unit_information_sd = prior_unit_information_sd,
      prior_informed_field = prior_informed_field, prior_informed_subfield = prior_informed_subfield,
      rescale_priors = rescale_priors)
    prior_outcome[["mu"]] <- NULL # the prior is forwarded through "mods" to the intercept
  } else {
    prior_mods <- NULL
  }

  if (.is_data_scale(data)) {
    prior_scale_args <- list(
      prior_intercept = prior_outcome[["tau"]],
      measure         = measure,
      data            = data,
      rescale_priors  = rescale_priors
    )
    if (!missing(prior_scale)) {
      prior_scale_args["prior_list"] <- list(prior_scale)
    }
    if (!missing(prior_scale_null)) {
      prior_scale_args["prior_list_null"] <- list(prior_scale_null)
    }
    if (!missing(prior_unit_information_sd)) {
      prior_scale_args[["prior_unit_information_sd"]] <- prior_unit_information_sd
    }
    if (!missing(prior_informed_field)) {
      prior_scale_args[["prior_informed_field"]] <- prior_informed_field
    }
    if (!missing(prior_informed_subfield)) {
      prior_scale_args[["prior_informed_subfield"]] <- prior_informed_subfield
    }
    prior_scale <- do.call(
      .assign_prior_list.scale_mixture,
      prior_scale_args
    )
    prior_outcome[["tau"]] <- NULL # the prior is forwarded through "scale" to the log(intercept)
  } else {
    prior_scale <- NULL
  }

  prior_location <- .assign_prior.location(
    prior_effect = prior_outcome[["mu"]],
    prior_mods   = prior_mods,
    data         = data
  )

  if (is_random) {
    prior_random <- .assign_prior.random_model_average(
      data           = data,
      prior_location = prior_location,
      slab           = random_mixture[["slab"]],
      inclusion      = random_mixture[["inclusion"]],
      prior_override = if (is_random_prior_heterogeneity) {
        prior_heterogeneity
      } else {
        NULL
      }
    )
    prior_outcome[["tau"]] <- NULL
    prior_outcome[["mu"]] <- NULL
  } else {
    prior_random <- NULL
  }

  priors <- list(
    outcome  = prior_outcome,
    mods     = prior_mods,
    scale    = prior_scale,
    random   = prior_random,
    location = prior_location
  )
  .check_glmm_no_bias_priors(data, priors)

  return(priors)
}
