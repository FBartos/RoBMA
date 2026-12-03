.term_default_continuous_prior         <- function(prior, parameter = "mods") {

  if (!BayesTools::is.prior.factor(prior)) {
    return(prior)
  }
  if (BayesTools::is.prior.ordered(prior)) {
    stop(structure(
      list(message = paste0(
        "An ordered default in 'prior_", parameter,
        "' cannot supply a continuous term. Use a named 'prior_", parameter,
        "' list with a separate scalar prior for each continuous term."
      ), call = NULL),
      class = c("RoBMA_prior_error", "error", "condition")
    ))
  }

  distribution <- prior[["distribution"]]
  parameters <- prior[["parameters"]]
  if (distribution %in% c("mnormal", "mcauchy", "mt", "mpoint")) {
    distribution <- switch(distribution,
      mnormal = "normal", mcauchy = "cauchy", mt = "t", mpoint = "point")
    parameters[["K"]] <- NULL
  }

  return(BayesTools::prior(
    distribution = distribution,
    parameters   = parameters,
    truncation   = prior[["truncation"]],
    prior_weights = prior[["prior_weights"]]
  ))
}
.term_default_factor_prior             <- function(prior, contrast) {

  if (BayesTools::is.prior.factor(prior)) {
    return(prior)
  }

  distribution <- prior[["distribution"]]
  if (identical(distribution, "laplace") && !contrast %in% c("treatment", "independent")) {
    stop("A scalar Laplace prior for factor coefficients requires treatment or independent contrasts. ",
         "For a centered factor, use prior_regularized(\"lasso\", scale = ...). ",
         "To shrink individual coefficients, set 'set_contrast_factor_predictors' to 'treatment' or 'independent'.",
         call. = FALSE)
  }
  if (!contrast %in% c("treatment", "independent") &&
      !distribution %in% c("spike", "mnormal", "mcauchy", "mt")) {
    distribution <- paste0("m", distribution)
  }

  return(BayesTools::prior_factor(
    distribution = distribution,
    parameters   = prior[["parameters"]],
    truncation   = prior[["truncation"]],
    contrast     = contrast
  ))
}
.term_default_prior_sd                 <- function(parameter, measure, data, prior_unit_information_sd) {

  if (parameter == "mods") {
    if (is.null(prior_unit_information_sd)) {
      prior_unit_information_sd <- .get_unit_information_sd(data = data, measure = measure)
    }
    return(prior_unit_information_sd * RoBMA.get_option("default_UISD.mods"))
  }

  if (parameter == "scale") {
    return(RoBMA.get_option("default_UISD.scale"))
  }
}
.term_default_continuous_normal_prior  <- function(prior_sd, rescale_priors) {

  prior <- BayesTools::prior("normal", parameters = list("mean" = 0, "sd" = prior_sd))
  return(.rescale_prior_object(prior, rescale_priors))
}
.term_default_factor_normal_prior      <- function(prior_sd, contrast, rescale_priors) {

  if (contrast %in% c("treatment", "independent")) {
    prior <- BayesTools::prior_factor(
      distribution = "normal",
      parameters   = list("mean" = 0, "sd" = prior_sd),
      contrast     = contrast
    )
  } else {
    prior <- BayesTools::prior_factor(
      distribution = "mnormal",
      parameters   = list("mean" = 0, "sd" = prior_sd),
      contrast     = contrast
    )
  }

  return(.rescale_prior_object(prior, rescale_priors))
}
.warn_default_independent_fixed_overspecification <- function(
    formula_design, formula, explicit_prior_names, parameter, contrast,
    indicator_terms = character()) {

  # the default factor terms with independent coding: all of them with the
  # independent default contrast, and under formula_parsing = "R" those that
  # R's coding codes by level indicators ('indicator_terms')
  indicator_only <- !identical(contrast, "independent")
  if (indicator_only && length(indicator_terms) == 0L) {
    return(invisible(FALSE))
  }

  model_terms      <- formula_design[["model_terms"]]
  model_terms_type <- formula_design[["model_terms_type"]]
  term_labels      <- .formula_design_term_labels(formula_design)
  default_factor_terms <- model_terms[
    model_terms_type == "factor" &
      !term_labels %in% explicit_prior_names &
      (!indicator_only | term_labels %in% indicator_terms)
  ]
  if (length(default_factor_terms) == 0L) {
    return(invisible(FALSE))
  }

  has_compiled_intercept <- "intercept" %in% model_terms
  term_positions <- match(default_factor_terms, model_terms)
  term_assign <- term_positions - as.integer(has_compiled_intercept)
  selected_assign <- term_assign
  has_formula_intercept <- has_compiled_intercept &&
    (parameter == "scale" || attr(stats::terms(formula), "intercept") == 1L)
  if (has_formula_intercept) {
    selected_assign <- c(0L, selected_assign)
  }

  model_matrix <- formula_design[["model_matrix"]]
  selected <- formula_design[["assign"]] %in% selected_assign
  affected_matrix <- model_matrix[, selected, drop = FALSE]
  affected_rank <- qr(affected_matrix)[["rank"]]
  if (affected_rank == ncol(affected_matrix)) {
    return(invisible(FALSE))
  }

  if (indicator_only) {
    # R's own overparameterized design (such as '~ g:h' with an intercept):
    # the terms that R codes by level indicators and that take the default
    # prior, with the intercept; explicit priors are the user's choice
    checked <- term_labels[match(default_factor_terms, model_terms)]
    warning(
      "The '", parameter, "' formula is overspecified by R's coding (formula_parsing = \"R\"): ",
      "the term", if (length(checked) > 1L) "s", " ", paste0("'", checked, "'", collapse = ", "),
      " with default priors, which R codes by level indicators",
      if (has_formula_intercept) ", and the intercept", " have ",
      ncol(affected_matrix), " design columns but rank ", affected_rank, ". ",
      "Add the lower-order terms that the formula omits, or use formula_parsing = \"declared\".",
      call. = FALSE
    )
    return(invisible(TRUE))
  }
  remedy <- if (parameter == "scale") {
    "Set identifiable contrasts with 'prior_scale'; scale regression retains an intercept."
  } else if (has_formula_intercept) {
    paste0(
      "Suppress the intercept with '", parameter,
      " = ~ 0 + ...', use independent coding for at most one factor term, "
    )
  } else {
    "Use independent coding for at most one factor term "
  }
  warning(
    "The '", parameter,
    "' formula is overspecified by default independent factor contrasts: ",
    "the affected design has ", ncol(affected_matrix),
    " columns but rank ", affected_rank, ". ",
    remedy,
    if (parameter != "scale") paste0("or set identifiable contrasts with 'prior_", parameter, "'."),
    call. = FALSE
  )

  invisible(TRUE)
}
# BayesTools refuses a term of two or more factors whose prior depends on the
# basis of a mean-difference or orthonormal factor of three or more levels, which
# the univariate (t) informed default does. A default term refused that way
# gets the multivariate version of the informed prior, with the orthonormal
# contrast when every coded factor of the term has an explicit orthonormal
# prior and the mean-difference contrast otherwise. Refusals of terms with a
# prior that the user specified, and all other refusals, propagate unchanged.
.JAGS_formula_informed_default         <- function(
    jags_formula, prior_list, informed_factor_analog, n_terms) {

  # every refusal that is not rethrown gives one more term its own prior
  for (attempt in seq_len(n_terms + 1L)) {
    formula_result <- tryCatch(
      jags_formula(prior_list),
      BayesTools_formula_transform_unavailable = function(condition) condition
    )
    if (!inherits(formula_result, "BayesTools_formula_transform_unavailable")) {
      return(formula_result)
    }
    refused_term <- formula_result[["terms"]]
    if (attempt > n_terms ||
        !identical(formula_result[["reason"]], "basis_dependent_factor_prior") ||
        refused_term %in% names(prior_list)) {
      stop(formula_result)
    }
    orthonormal <- all(vapply(formula_result[["predictors"]], function(predictor) {
      identical(.prior_factor_contrast(prior_list[[predictor]]), "orthonormal")
    }, logical(1)))
    prior_list[[refused_term]] <- informed_factor_analog(
      if (orthonormal) "orthonormal" else "meandif")
  }
}
# The terms among 'remaining' that the regularization groups of a named
# formula prior list supply (BayesTools binds them): the group's 'terms', or
# every remaining term for a group without 'terms'. Entries named by a term
# are that term's own prior, not a group.
.regularized_group_members <- function(prior_list, remaining, terms) {

  key <- function(labels) vapply(strsplit(labels, ":", fixed = TRUE), function(parts) {
    paste(sort(parts), collapse = ":")
  }, character(1))
  members <- lapply(names(prior_list), function(name) {
    prior <- prior_list[[name]]
    spec  <- if (BayesTools::is.prior.regularized(prior)) prior else attr(prior, "regularized_spec", exact = TRUE)
    if (is.null(spec) || name %in% c("intercept", terms)) {
      return(character())
    }
    if (is.null(spec[["terms"]])) remaining else remaining[key(remaining) %in% key(spec[["terms"]])]
  })

  return(unique(unlist(members, use.names = FALSE)))
}
.assign_prior_list.terms               <- function(
    prior_list, prior_intercept, parameter, measure, data, prior_unit_information_sd,
    prior_informed_field, prior_informed_subfield, rescale_priors,
    set_default_spike = FALSE, formula_parameter = NULL, component = NULL,
    mixture = FALSE) {

  # set_default_spike argument is used when calling from .assign_prior_list.terms_mixture
  # to set-up prior distributions under the null hypotheses
  # component names the scale component whose prior list this is, when 'scale'
  # is a named list of formulas (for messages); mixture tells that the term
  # priors have null and alternative counterparts (for messages)
  if (is.null(formula_parameter)) {
    formula_parameter <- switch(parameter, "mods" = "mu", "scale" = "log_tau")
  }

  structural_zero_intercept <- parameter == "mods" &&
    attr(stats::terms(attr(data[[parameter]], "formula")), "intercept") == 0
  if (structural_zero_intercept) {
    prior_intercept <- BayesTools::prior("spike", parameters = list(0))
  }

  ### check the user-specified priors
  user_default_prior <- NULL
  if (!missing(prior_list) && (BayesTools::is.prior.regularized(prior_list) ||
      !is.null(attr(prior_list, "regularized_spec", exact = TRUE)))) {
    # A bare group supplies all slopes. The null side names its group apart,
    # so that both sides of a term's mixture keep their own scales.
    term_labels <- attr(stats::terms(attr(data[[parameter]], "formula")), "term.labels")
    group_name <- if (set_default_spike) "shrinkage_null" else "shrinkage"
    group_name <- utils::tail(make.unique(c(term_labels, group_name), sep = "_"), 1L)
    prior_list <- stats::setNames(list(prior_list), group_name)
  }
  if (!missing(prior_list) && BayesTools::is.prior(prior_list)) {
    .check_prior.term(prior_list)
    user_default_prior <- prior_list
    prior_list         <- list()
  } else if (!missing(prior_list) && is.null(prior_list)) {
    prior_list <- list()
  } else if (!missing(prior_list)) {
    # check the priors and apply rescaling if specified
    factor_terms <- .formula_factor_terms(data[[parameter]])
    for (i in seq_along(prior_list)) {
      if (!is.null(names(prior_list)) && identical(names(prior_list)[[i]], "intercept")) {
        prior_list[[i]] <- .check_prior.formula_intercept(prior_list[[i]], parameter)
      } else {
        .check_prior.term(prior_list[[i]])
        if (!is.null(names(prior_list)) && names(prior_list)[[i]] %in% factor_terms) {
          .check_prior.factor_term_point(
            prior     = prior_list[[i]],
            term      = names(prior_list)[[i]],
            argument  = paste0("prior_", parameter, if (set_default_spike) "_null"),
            component = component
          )
        }
      }
      if (BayesTools::is.prior.regularized(prior_list[[i]]) ||
          !is.null(attr(prior_list[[i]], "regularized_spec", exact = TRUE))) {
        attr(prior_list[[i]], "regularized_contrast") <- attr(data, "set_contrast_factor_predictors")
      }
      prior_list[[i]] <- .rescale_prior_object(prior_list[[i]], rescale_priors)
    }
  } else {
    # create an empty placeholder instead
    prior_list <- list()
  }

  if ("intercept" %in% names(prior_list)) {
    if (structural_zero_intercept) {
      # the formula declares the intercept as zero: only a point prior at zero
      # repeats that declaration, any other prior would contradict it
      explicit_intercept <- prior_list[["intercept"]]
      if (!BayesTools::is.prior.point(explicit_intercept) ||
          !isTRUE(mean(explicit_intercept) == 0)) {
        stop(structure(
          class = c("RoBMA_prior_intercept_conflict", "RoBMA_prior_error",
                    "error", "condition"),
          list(message = paste0(
            "The 'intercept' prior in 'prior_", parameter, "' contradicts the ",
            "formula '", paste(deparse(attr(data[[parameter]], "formula")), collapse = " "),
            "', which has no intercept. Drop the 'intercept' prior or add an ",
            "intercept to the formula."
          ), call = NULL)
        ))
      }
    } else {
      prior_intercept <- prior_list[["intercept"]]
    }
    prior_list[["intercept"]] <- NULL
  }

  ### for scale regression, the intercept cannot be spike(0) since it's used as log(intercept)
  # in exp( log(intercept) + sum(beta_i * x_i) )
  if (parameter == "scale") {
    if (BayesTools::is.prior.point(prior_intercept) && mean(prior_intercept) == 0) {
      stop("Intercept prior distribution for scale regression cannot be set to 0 since the model is parameterized as tau = exp( log(intercept) + sum(beta_i * x_i) ).", call. = FALSE)
    }
  }

  ### add intercept to be beginning of the list (parsed previously)
  prior_list <- c(list(intercept = prior_intercept), prior_list)

  ### add default priors for remaining terms if left unspecified
  # the assignment of missing priors is performed within BayesTools::JAGS_formula
  # (it's easier to check and fill in the formula on assignment when it's being parsed)

  # the multivariate informed prior for interactions, set with the informed defaults
  informed_factor_analog <- NULL

  # use user-specified default priors when available; otherwise construct defaults
  if (!is.null(user_default_prior)) {

    default_prior_continuous <- function() {
      .rescale_prior_object(
        .term_default_continuous_prior(user_default_prior, parameter), rescale_priors)
    }
    default_prior_factor <- function() {
      .rescale_prior_object(.term_default_factor_prior(
        prior = user_default_prior,
        contrast = attr(data, "set_contrast_factor_predictors")
      ), rescale_priors)
    }

  } else if (set_default_spike) {

    # set_default_spike argument is used when calling from .assign_prior_list.terms_mixture
    # to set-up prior distributions under the null hypotheses
    default_prior_continuous <- BayesTools::prior("spike", parameters = list(0))
    default_prior_factor     <- BayesTools::prior_factor("spike", parameters = list(0), contrast = attr(data, "set_contrast_factor_predictors"))

  } else if (!missing(prior_informed_field)) {

    if (prior_informed_field == "medicine") {

      # input translation for BayesTools::prior_informed
      if (missing(prior_informed_subfield)) {
        prior_name <- "Cochrane"
      } else {
        prior_name <- prior_informed_subfield
      }

      type <- switch(
        tolower(measure),
        "smd"   = "smd",
        "or"    = "logOR",
        "rr"    = "logRR",
        "rd"    = "RD",
        "hr"    = "logHR"
      )
      if (is.null(type)) {
        stop("Informed medicine priors are only available for measures 'SMD', 'OR', 'RR', 'RD', and 'HR'.", call. = FALSE)
      }

      if (parameter == "mods") {
        # treat moderators by scaling them according to 1/2 of the effect
        default_prior_continuous <- BayesTools::prior_informed(prior_name, parameter = "effect", type = type)
        default_prior_continuous <- .rescale_prior_object(default_prior_continuous, RoBMA.get_option("default_informed_priors.mods"))
      } else if (parameter == "scale") {
        # scale parameters use the default scaling (no informed priors exist)
        default_prior_continuous <- BayesTools::prior("normal", parameters = list("mean" = 0, "sd" = RoBMA.get_option("default_informed_priors.scale")))
      }

      # transform the continuous prior distributions into prior distributions for factors
      if (attr(data, "set_contrast_factor_predictors") %in%
          c("treatment", "independent")) {
        default_prior_factor <- BayesTools::prior_factor(
          distribution = default_prior_continuous[["distribution"]],
          parameters   = default_prior_continuous[["parameters"]],
          contrast     = attr(data, "set_contrast_factor_predictors")
        )
      } else {
        default_prior_factor <- BayesTools::prior_factor(
          distribution = paste0("m", default_prior_continuous[["distribution"]]),
          parameters   = default_prior_continuous[["parameters"]],
          contrast     = attr(data, "set_contrast_factor_predictors")
        )
      }

      # the multivariate version of the informed prior for the interactions that
      # BayesTools refuses the default for (see .JAGS_formula_informed_default)
      informed_factor_analog <- local({
        distribution <- paste0("m", default_prior_continuous[["distribution"]])
        parameters   <- default_prior_continuous[["parameters"]]
        function(contrast) {
          .rescale_prior_object(BayesTools::prior_factor(
            distribution = distribution,
            parameters   = parameters,
            contrast     = contrast
          ), rescale_priors)
        }
      })

    }

  } else {

    ### use prior_unit_information_sd otherwise
    if (!missing(prior_unit_information_sd)) {
      default_prior_unit_information_sd <- prior_unit_information_sd
    } else {
      default_prior_unit_information_sd <- NULL
    }

    default_prior_sd <- local({
      prior_sd <- NULL
      function() {
        if (is.null(prior_sd)) {
          prior_sd <<- .term_default_prior_sd(
            parameter                 = parameter,
            measure                   = measure,
            data                      = data,
            prior_unit_information_sd = default_prior_unit_information_sd
          )
        }
        return(prior_sd)
      }
    })

    default_prior_continuous <- function() {

      return(.term_default_continuous_normal_prior(
        prior_sd       = default_prior_sd(),
        rescale_priors = rescale_priors
      ))
    }
    default_prior_factor <- function() {

      return(.term_default_factor_normal_prior(
        prior_sd       = default_prior_sd(),
        contrast       = attr(data, "set_contrast_factor_predictors"),
        rescale_priors = rescale_priors
      ))
    }
  }

  # apply rescaling if specified
  if (!is.function(default_prior_continuous)) {
    default_prior_continuous <- .rescale_prior_object(default_prior_continuous, rescale_priors)
  }
  if (!is.function(default_prior_factor)) {
    default_prior_factor <- .rescale_prior_object(default_prior_factor, rescale_priors)
  }

  # list the priors into the default positions
  explicit_prior_names <- names(prior_list)
  prior_list[["__default_continuous"]] <- default_prior_continuous
  prior_list[["__default_factor"]]     <- default_prior_factor

  ### use BayesTools::JAGS_formula to obtain the assigned list of priors
  formula         <- attr(data[[parameter]], "formula")
  compile_formula <- .formula_with_parsing(formula, data)
  # R's coding codes the factors of some terms by level indicators: their
  # priors are checked, not replaced (the default terms among them are
  # checked for R's own overparameterization below)
  indicator_terms <- character()
  if (identical(.data_formula_parsing(data), "R")) {
    if (parameter == "scale") {
      # the scale model keeps its intercept (.create_fit_scale_formula())
      compile_formula <- .formula_with_parsing(BayesTools::formula_add_intercept(formula), data)
    }
    indicator_terms <- .check_prior_list.formula_parsing_R(
      prior_list           = prior_list,
      explicit_prior_names = explicit_prior_names,
      default_factor       = default_prior_factor,
      user_default_prior   = user_default_prior,
      formula              = compile_formula,
      formula_parameter    = formula_parameter,
      prior_intercept      = prior_intercept,
      parameter            = parameter,
      data                 = data,
      set_default_spike    = set_default_spike,
      mixture              = mixture,
      component            = component
    )
  }
  jags_formula <- function(prior_list) {
    .formula_parsing_prior_compile(
      parameter         = parameter,
      data              = data,
      set_default_spike = set_default_spike,
      mixture           = mixture,
      component         = component,
      .formula_reference_zero_compile(data = data, BayesTools::JAGS_formula(
        parameter     = formula_parameter,
        data          = data[[parameter]],
        formula       = compile_formula,
        prior_list    = prior_list,
        # the standardization of the fit (.create_jags_formula_args()), which
        # decides whether a logical predictor is numeric
        formula_scale = .data_standardize_continuous_predictors(data)
      ))
    )
  }
  formula_result <- if (is.null(informed_factor_analog)) {
    jags_formula(prior_list)
  } else {
    .JAGS_formula_informed_default(
      jags_formula           = jags_formula,
      prior_list             = prior_list,
      informed_factor_analog = informed_factor_analog,
      n_terms                = length(attr(stats::terms(formula), "term.labels"))
    )
  }
  if (!set_default_spike) {
    .warn_default_independent_fixed_overspecification(
      formula_design       = formula_result[["formula_design"]],
      formula              = formula,
      explicit_prior_names = explicit_prior_names,
      parameter            = parameter,
      contrast             = attr(data, "set_contrast_factor_predictors"),
      indicator_terms      = indicator_terms
    )
  }
  # The assigned priors are named by their formula terms (the name map of the
  # formula relates the coefficient names to the terms).
  prior_list <- formula_result[["prior_list"]]
  name_map   <- formula_result[["formula_design"]][["name_map"]]
  terms      <- name_map[["term"]][
    match(names(prior_list), name_map[["jags_name"]])
  ]
  if (anyNA(terms) || !all(name_map[["kind"]][
    match(names(prior_list), name_map[["jags_name"]])
  ] == "fixed")) {
    stop(
      "The priors assigned to the '", parameter, "' formula do not all ",
      "belong to its formula terms.",
      call. = FALSE
    )
  }
  names(prior_list) <- terms

  return(prior_list)
}


# Priors under formula_parsing = "R". R's coding codes a factor by level
# indicators in a term whose lower-order term the formula omits ('g' in 'g:x'
# of '~ g + g:x') and the first factor of a formula without an intercept
# ('~ 0 + g'); such a term has one coefficient per level (per cell of its
# indicator-coded factors). RoBMA passes the priors of the declared coding to
# BayesTools unchanged: BayesTools applies a treatment prior of such a term to
# each level coefficient (and codes the term's other factors by their
# contrasts, as R does), and an independent prior codes every factor of the
# term by level indicators. A mean-difference, orthonormal or ordered prior
# that is not a point at zero describes coefficients the term does not have:
# the explicit prior of such a term, and the default prior that it would
# take, are refused (.stop_formula_parsing_prior()). Terms that a
# regularization group supplies are left to BayesTools, whose refusals
# .formula_parsing_prior_compile() restates. Returns the terms R codes by
# level indicators that take the default prior.
.check_prior_list.formula_parsing_R <- function(
    prior_list, explicit_prior_names, default_factor, user_default_prior, formula,
    formula_parameter, prior_intercept, parameter, data, set_default_spike, mixture,
    component) {

  coding <- .formula_parsing_prior_compile(
    parameter         = parameter,
    data              = data,
    set_default_spike = set_default_spike,
    mixture           = mixture,
    component         = component,
    .formula_parsing_indicator_terms(
      formula         = formula,
      parameter       = formula_parameter,
      data_frame      = data[[parameter]],
      formula_scale   = .data_standardize_continuous_predictors(data),
      prior_intercept = prior_intercept
    )
  )
  indicator <- coding[["indicator"]]
  if (length(indicator) == 0L) {
    return(character())
  }

  key <- function(labels) vapply(strsplit(labels, ":", fixed = TRUE), function(parts) {
    paste(sort(parts), collapse = ":")
  }, character(1))
  indicator_terms <- names(indicator)
  explicit        <- setdiff(explicit_prior_names, "intercept")
  refuse <- function(term, prior, source) {
    position <- match(key(term), key(indicator_terms))
    .stop_formula_parsing_prior(
      term       = term,
      predictors = indicator[[position]],
      factors    = coding[["factors"]][[indicator_terms[[position]]]],
      contrast   = .formula_parsing_prior_contrast(prior),
      source     = source,
      parameter  = parameter,
      data       = data,
      null       = set_default_spike,
      mixture    = mixture,
      component  = component
    )
  }

  for (term in explicit[key(explicit) %in% key(indicator_terms)]) {
    if (!.formula_parsing_prior_available(prior_list[[term]])) {
      refuse(term, prior_list[[term]], "term")
    }
  }

  default_terms <- indicator_terms[!key(indicator_terms) %in% key(explicit)]
  default_terms <- setdiff(default_terms, .regularized_group_members(
    prior_list[explicit], default_terms, attr(stats::terms(formula), "term.labels")))
  if (length(default_terms) > 0L) {
    default_prior <- if (is.function(default_factor)) default_factor() else default_factor
    if (!.formula_parsing_prior_available(default_prior)) {
      refuse(default_terms[[1L]], default_prior, source = if (is.null(user_default_prior)) {
        "default"
      } else if (BayesTools::is.prior.factor(user_default_prior)) {
        "global_factor"
      } else {
        "global"
      })
    }
  }

  return(default_terms)
}


# The terms of 'formula' in which R's coding codes a factor by level
# indicators, each with those factors ('indicator'), and the factors of each
# term ('factors'), from the codes BayesTools records in the compiled design
# ('factor_codes': 2 for a variable coded by level indicators in a term, 1 for
# one coded by its contrast). The codes of R's coding depend only on the
# formula and the data, so the formula is compiled with point priors at zero,
# which any coding admits, and with the standardization of the fit
# ('formula_scale'), which makes a logical predictor numeric.
.formula_parsing_indicator_terms <- function(formula, parameter, data_frame, formula_scale, prior_intercept) {

  compiled <- BayesTools::JAGS_formula(
    formula       = formula,
    parameter     = parameter,
    data          = data_frame,
    formula_scale = formula_scale,
    prior_list    = list(
      "intercept"            = prior_intercept,
      "__default_continuous" = BayesTools::prior("spike", parameters = list(0)),
      "__default_factor"     = BayesTools::prior_factor("spike", parameters = list(0), contrast = "independent")
    )
  )
  codes <- compiled[["formula_design"]][["factor_codes"]]
  if (!is.matrix(codes) || length(codes) == 0L) {
    return(list(indicator = list(), factors = list()))
  }
  factors <- rownames(codes)[vapply(rownames(codes), function(variable) {
    is.factor(data_frame[[variable]])
  }, logical(1))]

  term_factors <- lapply(stats::setNames(nm = colnames(codes)), function(term) {
    factors[codes[factors, term] > 0L]
  })
  indicator <- lapply(stats::setNames(nm = colnames(codes)), function(term) {
    factors[codes[factors, term] == 2L]
  })

  return(list(
    indicator = indicator[lengths(indicator) > 0L],
    factors   = term_factors
  ))
}


# The component priors of a prior (of a mixture, or a spike-and-slab prior).
.formula_parsing_prior_components <- function(prior) {

  if (BayesTools::is.prior.mixture(prior)) {
    return(unlist(lapply(unclass(prior), .formula_parsing_prior_components), recursive = FALSE))
  }

  return(list(prior))
}


# Whether a prior is a point at zero in every component.
.formula_parsing_prior_is_zero <- function(prior) {

  all(vapply(.formula_parsing_prior_components(prior), function(component) {
    location <- component[["parameters"]][["location"]]
    BayesTools::is.prior.point(component) && is.numeric(location) && isTRUE(all(location == 0))
  }, logical(1)))
}


# Whether a prior of a term that R's coding codes by level indicators has a
# meaning there: every component is a point at zero, a prior that declares no
# factor contrast (BayesTools and RoBMA check those on factor terms), or a
# treatment or independent factor prior (an ordered prior declares neither).
.formula_parsing_prior_available <- function(prior) {

  all(vapply(.formula_parsing_prior_components(prior), function(component) {
    !BayesTools::is.prior.factor(component) ||
      .formula_parsing_prior_is_zero(component) ||
      .prior_factor_contrast(component) %in% c("treatment", "independent")
  }, logical(1)))
}


# The contrast a refused prior declares, for the message ("ordered" for an
# ordered prior, NA when it cannot be named).
.formula_parsing_prior_contrast <- function(prior) {

  for (component in .formula_parsing_prior_components(prior)) {
    if (BayesTools::is.prior.ordered(component)) {
      return("ordered")
    }
    contrast <- .prior_factor_contrast(component)
    if (!is.na(contrast) && !contrast %in% c("treatment", "independent") &&
        !.formula_parsing_prior_is_zero(component)) {
      return(contrast)
    }
  }

  return(NA_character_)
}


# Evaluates 'expr', a BayesTools compilation of a formula in prior assignment,
# restating with RoBMA's arguments BayesTools' refusals under R's coding
# whose remedies name the formula attribute "coding", which RoBMA refuses:
# a contrast prior on a term that R's coding codes by level indicators
# (reason "indicator_coded_factor_prior", e.g. a mean-difference
# regularization group on '~ 0 + g'), and a logical predictor that R's coding
# codes by one indicator per level (reason "logical_indicator_coding",
# .stop_formula_parsing_logical()).
.formula_parsing_prior_compile <- function(parameter, data, set_default_spike, mixture, component, expr) {

  withCallingHandlers(
    expr,
    BayesTools_formula_transform_unavailable = function(condition) {
      if (identical(condition[["reason"]], "logical_indicator_coding") &&
          identical(.data_formula_parsing(data), "R")) {
        .stop_formula_parsing_logical(condition, parameter = parameter, data = data, component = component)
      }
      if (identical(condition[["reason"]], "indicator_coded_factor_prior") &&
          identical(.data_formula_parsing(data), "R")) {
        .stop_formula_parsing_prior(
          term       = condition[["terms"]][[1L]],
          predictors = condition[["predictors"]],
          factors    = NULL,
          contrast   = NA_character_,
          source     = "group",
          parameter  = parameter,
          data       = data,
          null       = set_default_spike,
          mixture    = mixture,
          component  = component
        )
      }
    }
  )
}


# The refusal of a prior that has no meaning on a term that R's coding codes
# by level indicators (see .check_prior_list.formula_parsing_R()). 'source'
# tells where the prior comes from: the term's own prior ("term"), a factor
# prior given for all terms ("global_factor"), another prior given for all
# terms, which factor terms take with the contrast of
# set_contrast_factor_predictors ("global"), the default of
# set_contrast_factor_predictors ("default"), or a regularization group
# ("group"). An independent prior is a remedy only when R codes every factor
# of the term by level indicators ('factors' are the term's factors): it
# codes all of them so.
.stop_formula_parsing_prior <- function(term, predictors, factors, contrast, source, parameter,
                                        data, null, mixture, component) {

  argument    <- paste0("prior_", parameter, if (null) "_null")
  counterpart <- paste0("prior_", parameter, if (!null) "_null")
  where       <- .prior_term_location(argument, component)
  formula     <- .formula_parsing_formula_label(parameter, data, component)
  quoted   <- function(names) paste0("'", names, "'", collapse = " and ")
  contrast <- if (is.na(contrast)) "" else paste0("'", contrast, "' ")
  prior    <- switch(source,
    term          = paste0("the ", contrast, "prior in ", where),
    global_factor = paste0("the ", contrast, "prior given in ", where, " for all terms"),
    global        = paste0(
      "the prior given in ", where, " for all terms, which factor terms take with the ",
      contrast, "contrast of 'set_contrast_factor_predictors',"
    ),
    default       = paste0(
      "its default ", contrast, "prior (set_contrast_factor_predictors = \"",
      attr(data, "set_contrast_factor_predictors"), "\")"
    ),
    group         = paste0("the prior of its regularization group in ", where)
  )
  independent <- is.null(factors) || all(factors %in% predictors)
  remedy <- paste0(
    "Give '", term, "' a treatment prior", if (source != "term") " of its own",
    " in ", where, ", which applies to each level coefficient ",
    "(prior_factor(..., contrast = \"treatment\"))",
    if (independent) ", or an independent prior (contrast = \"independent\")",
    if (mixture) paste0(
      ", with a ", if (null) "alternative" else "null",
      " of the same contrast if ", .prior_term_location(counterpart, component), " gives it one"
    ),
    if (source %in% c("default", "group")) paste0(
      ", or use the treatment default of all factor terms ",
      "(set_contrast_factor_predictors = \"treatment\")"
    ),
    "; or use formula_parsing = \"declared\", which codes ", quoted(predictors), " by the contrast."
  )

  stop(structure(
    list(
      message = paste0(
        "With formula_parsing = \"R\", the term '", term, "' of ", formula,
        " codes ", quoted(predictors), " by level indicators (one coefficient per level), so ",
        prior, " is unavailable for it. ", remedy
      ),
      call       = NULL,
      term       = term,
      predictors = predictors,
      argument   = argument
    ),
    class = c("RoBMA_formula_parsing_prior", "RoBMA_prior_error", "error", "condition")
  ))
}


# The formula of a prior list, for messages: 'mods', the 'yi' formula,
# 'scale', or a component formula of a named list of scale formulas.
.formula_parsing_formula_label <- function(parameter, data, component) {

  if (identical(parameter, "mods")) {
    if (is.null(attr(data[["mods"]], "formula_yi", exact = TRUE))) "'mods'" else "the 'yi' formula"
  } else if (!is.null(component)) {
    paste0("the '", component, "' formula of 'scale'")
  } else {
    "'scale'"
  }
}


# BayesTools' refusal of a logical predictor that R's coding codes by one
# indicator per level (reason "logical_indicator_coding": '~ 0 + flag', or
# 'flag:x' without 'x'), restated with RoBMA's arguments. The condition keeps
# BayesTools' classes and fields after RoBMA's class.
.stop_formula_parsing_logical <- function(condition, parameter, data, component) {

  quoted <- function(names) paste0("'", names, "'", collapse = " and ")
  # Standardizing the predictor is no remedy: centering it shifts the
  # omitted term, which .check_formula_parsing_scale() then refuses.
  condition[["message"]] <- paste0(
    "With formula_parsing = \"R\", R's coding codes the logical predictor",
    if (length(condition[["predictors"]]) > 1L) "s", " ", quoted(condition[["predictors"]]),
    " of ", .formula_parsing_formula_label(parameter, data, component),
    " by one indicator per level (FALSE and TRUE) in ", quoted(condition[["terms"]]),
    ", whose lower-order term or intercept the formula omits, which is unavailable. ",
    "Add the omitted term or the intercept, ",
    "convert it to a factor with a factor prior ",
    "or to numeric 0/1 in the data, or use formula_parsing = \"declared\"."
  )
  condition[["call"]] <- NULL
  class(condition)    <- c("RoBMA_formula_parsing_logical", class(condition))

  stop(condition)
}


# formula_parsing = "R" with standardized continuous predictors refuses,
# before fitting and for every constructor (.fit_and_finalize_object()), a
# location or scale formula whose coefficients BayesTools cannot return to the
# original predictor scale, or returns with an intercept the formula does not
# have (.formula_parsing_scale_offence()).
.check_formula_parsing_scale <- function(object) {

  data <- object[["data"]]
  if (!identical(.data_formula_parsing(data), "R") ||
      !isTRUE(.data_standardize_continuous_predictors(data))) {
    return(invisible(NULL))
  }
  for (formula in .formula_parsing_scale_formulas(data, object[["priors"]])) {
    offence <- .formula_parsing_scale_offence(formula)
    if (!is.null(offence)) {
      .stop_formula_parsing_scale(offence, formula, data)
    }
  }

  invisible(NULL)
}


# The fixed formulas whose coefficients BayesTools returns to the original
# predictor scale, each as fitting compiles it (.create_jags_formula_args(),
# with R's coding): the location formula ('mods' or the 'yi' formula, without
# its random-effect blocks) and each scale formula or component, with its
# data, priors, formula argument and scale component.
.formula_parsing_scale_formulas <- function(data, priors) {

  out <- list()
  if (.is_data_mods(data)) {
    source  <- .fitted_formula_source("mu", data)
    formula <- .formula_with_parsing(attr(data[["mods"]], "formula"), data)
    environment(formula) <- environment(.create_fit_formula_list(data = data, parameter = source))
    out[["mu"]] <- list(
      parameter  = "mu",
      formula    = formula,
      data       = .create_fit_formula_data_list(data = data, parameter = source),
      prior_list = .create_fit_formula_prior_list(priors = priors, parameter = source),
      argument   = if (is.null(attr(data[["mods"]], "formula_yi", exact = TRUE))) "mods" else "yi",
      component  = NULL
    )
  }
  scale_specs <- .data_scale_component_specs(data)
  for (component in names(scale_specs)) {
    parameter <- scale_specs[[component]][["parameter"]]
    out[[parameter]] <- list(
      parameter  = parameter,
      formula    = .create_fit_scale_formula(scale_specs[[component]][["formula"]], data, warn = FALSE),
      data       = scale_specs[[component]][["data"]],
      prior_list = .create_fit_scale_formula_prior_list(priors = priors, parameter = parameter),
      argument   = "scale",
      component  = if (!identical(parameter, "log_tau")) component
    )
  }

  out
}


# BayesTools returns the coefficients of a formula with standardized
# predictors to the original predictor scale by a linear map of the fitted
# coefficients that it derives from the fitted design
# (BayesTools::transform_scale_samples(), which needs a fitted object).
# Before fitting, BayesTools::transformed_prior_density() derives the same
# map from the compiled design and returns it with the prior law of a
# coefficient (.formula_parsing_coefficient_transform()). For 'formula' (an
# element of .formula_parsing_scale_formulas()), compiled with the
# standardization of the fit, the map must (a) exist and (b) give
# original-scale coefficients that reproduce the linear predictor on the
# data: for three coefficient vectors (a coefficient with a point prior at its
# point, the others at fixed nonzero values), R's design of the formula on the
# original predictor values times the original-scale coefficients of its
# columns must equal the fitted design times the fitted coefficients. The
# design of a formula without an intercept has no intercept column, so (b)
# fails when the map reports a nonzero intercept for it. Returns NULL when
# both hold (or nothing is standardized); otherwise the 'reason' (BayesTools'
# reason where the map does not exist, "original_scale_intercept" for a
# nonzero intercept of a formula without one, "original_scale_mismatch"
# otherwise), the 'terms' and standardized 'predictors' it involves where they
# can be named, whether the formula has an 'intercept', and the lower-order
# terms of the terms with standardized predictors that the formula lacks
# ('missing').
.formula_parsing_scale_offence <- function(formula) {

  parameter <- formula[["parameter"]]
  compile   <- function(data_frame, formula_scale) {
    BayesTools::JAGS_formula(
      formula       = formula[["formula"]],
      parameter     = parameter,
      data          = data_frame,
      prior_list    = formula[["prior_list"]],
      formula_scale = formula_scale
    )
  }
  fitted <- compile(formula[["data"]], TRUE)
  if (length(fitted[["formula_scale"]]) == 0L) {
    return(NULL)
  }
  design       <- fitted[["formula_design"]]
  standardized <- substring(names(fitted[["formula_scale"]]), nchar(parameter) + 2L)
  intercept    <- attr(stats::terms(formula[["formula"]]), "intercept") != 0L
  labels       <- attr(stats::terms(formula[["formula"]]), "term.labels")
  variables    <- strsplit(labels, ":", fixed = TRUE)
  missing      <- character()
  for (term in variables) {
    scaled <- intersect(term, standardized)
    for (size in seq_along(scaled)) {
      for (dropped in utils::combn(scaled, size, simplify = FALSE)) {
        lower <- setdiff(term, dropped)
        if (length(lower) > 0L && !any(vapply(variables, setequal, logical(1), lower))) {
          missing <- union(missing, paste(lower, collapse = ":"))
        }
      }
    }
  }
  offence <- function(reason, terms) {
    list(
      reason     = reason,
      terms      = terms,
      predictors = if (length(terms) > 0L) {
        intersect(standardized, unlist(strsplit(terms, ":", fixed = TRUE)))
      } else {
        standardized
      },
      intercept  = intercept,
      missing    = missing
    )
  }

  # (a)
  transform <- tryCatch(
    .formula_parsing_coefficient_transform(fitted, parameter),
    BayesTools_formula_transform_unavailable = identity
  )
  if (inherits(transform, "error")) {
    reason <- transform[["reason"]]
    return(offence(if (is.character(reason) && length(reason) == 1L) reason else "unavailable",
                   as.character(transform[["terms"]])))
  }
  # no coefficient with a prior density, or a map that needs fitted
  # multipliers (RoBMA compiles none): not decided before fitting
  if (is.null(transform) || any(!is.finite(transform[["matrix"]]))) {
    return(NULL)
  }

  # (b)
  coefficients <- .formula_design_coefficients(design)
  sources      <- transform[["source_names"]]
  if (!all(coefficients %in% sources) || !all(coefficients %in% transform[["target_names"]])) {
    stop("Internal error: the coefficients of the '", parameter, "' formula do not match ",
         "BayesTools' map to the original predictor scale.", call. = FALSE)
  }
  values <- outer(seq_along(sources), seq_len(3L), function(j, r) sin(1.618034 * j + 2.399963 * r))
  rownames(values) <- sources
  for (source in sources) {
    prior <- fitted[["prior_list"]][[sub("\\[[0-9]+\\]$", "", source)]]
    if (!is.null(prior) && BayesTools::is.prior.point(prior)) {
      location <- prior[["parameters"]][["location"]]
      if (!is.numeric(location)) {
        return(NULL)
      }
      # the coefficients enter the linear predictor on the scale of the map
      # (the log of a log-intercept)
      values[source, ] <- if (identical(unname(transform[["source_transforms"]][source]), "log")) log(location) else location
    }
  }
  original <- transform[["matrix"]][, sources, drop = FALSE] %*% values

  # R's design of the formula on the original predictor values
  original_data <- formula[["data"]]
  for (variable in intersect(standardized, names(original_data))) {
    original_data[[variable]] <- as.numeric(original_data[[variable]])
  }
  original_design <- compile(original_data, NULL)[["formula_design"]]
  if (!identical(original_design[["raw_column_names"]], design[["raw_column_names"]])) {
    stop("Internal error: the '", parameter, "' formula on the original predictor values ",
         "does not have the columns of its fitted design.", call. = FALSE)
  }
  own       <- intercept | design[["assign"]] != 0L
  fitted_lp <- as.matrix(design[["model_matrix"]]) %*% values[coefficients, , drop = FALSE]
  original_lp <- as.matrix(original_design[["model_matrix"]])[, own, drop = FALSE] %*%
    original[coefficients[own], , drop = FALSE]
  tolerance <- sqrt(.Machine[["double.eps"]]) * max(1, abs(fitted_lp))
  if (max(abs(original_lp - fitted_lp)) <= tolerance) {
    return(NULL)
  }

  reported <- coefficients[!own][
    apply(abs(original[coefficients[!own], , drop = FALSE]) > tolerance, 1L, any)
  ]
  if (length(reported) > 0L) {
    shifting <- sources[colSums(abs(transform[["matrix"]][reported, sources, drop = FALSE])) > 0]
    columns  <- match(shifting, coefficients)
    columns  <- columns[!is.na(columns) & design[["assign"]][columns] > 0L]
    return(offence(
      "original_scale_intercept",
      unique(attr(design[["terms"]], "term.labels")[design[["assign"]][columns]])
    ))
  }

  offence("original_scale_mismatch", character())
}


# The map of the fixed coefficients of the compiled formula 'fitted' of
# 'parameter' to the original predictor scale, as
# BayesTools::transformed_prior_density() derives it for the prior law of a
# coefficient (the attribute 'formula_coefficient_transform'), requested for
# the coefficients whose prior is not a point, from the last design column on,
# until one has a prior density; NULL when none has. Where the map does not
# exist, BayesTools' condition (class BayesTools_formula_transform_unavailable)
# is signalled.
.formula_parsing_coefficient_transform <- function(fitted, parameter) {

  formula_scale <- stats::setNames(list(fitted[["formula_scale"]]), parameter)
  for (target in rev(.formula_design_sampled_coefficients(fitted[["formula_design"]]))) {
    law <- tryCatch(
      BayesTools::transformed_prior_density(
        prior_list    = fitted[["prior_list"]],
        column_names  = target,
        formula_scale = formula_scale,
        parameter     = target
      ),
      BayesTools_formula_prior_density_unavailable = function(condition) NULL,
      BayesTools_formula_measure_unavailable       = function(condition) NULL
    )
    transform <- attr(law, "formula_coefficient_transform", exact = TRUE)
    if (!is.null(transform)) {
      return(transform)
    }
  }

  NULL
}


# The refusal of .check_formula_parsing_scale() for 'formula' (an element of
# .formula_parsing_scale_formulas()) and its offence
# (.formula_parsing_scale_offence()).
.stop_formula_parsing_scale <- function(offence, formula, data) {

  quoted     <- function(names) paste0("'", names, "'", collapse = " and ")
  plural     <- function(word, names) paste0(word, if (length(names) > 1L) "s")
  label      <- .formula_parsing_formula_label(
    if (identical(formula[["argument"]], "scale")) "scale" else "mods", data, formula[["component"]]
  )
  reason     <- offence[["reason"]]
  terms      <- offence[["terms"]]
  missing    <- offence[["missing"]]
  predictors <- offence[["predictors"]]
  centering  <- paste0("centering the standardized ", plural("predictor", predictors), " ", quoted(predictors))
  in_terms   <- if (length(terms) > 0L) paste0(" in the ", plural("term", terms), " ", quoted(terms))
  cause      <- switch(
    reason,
    original_scale_intercept = paste0(
      label, " has no intercept, but ", centering, in_terms, " shifts the intercept, which the ",
      "coefficients of ", label, " cannot hold (the summary would report an intercept that ",
      label, " does not have)"
    ),
    original_scale_not_identified = paste0(
      "BayesTools' transformation stops (reason 'original_scale_not_identified'): after ", centering,
      ", the columns that R's coding gives ", label, " are linearly dependent, so the ",
      "original-scale coefficients are not uniquely determined"
    ),
    original_scale_not_representable = paste0(
      "BayesTools' transformation stops (reason 'original_scale_not_representable'): ", centering,
      in_terms, " induces lower-order effects that ", label, " does not contain"
    ),
    original_scale_mismatch = paste0(
      "the original-scale coefficients that BayesTools' transformation gives ", label,
      " do not reproduce its linear predictor"
    ),
    paste0("BayesTools' transformation stops (reason '", reason, "')")
  )
  additions <- c(
    if (!offence[["intercept"]]) "the intercept",
    if (length(missing) > 0L) paste0("the lower-order ", plural("term", missing), " ", quoted(missing))
  )

  stop(structure(
    list(
      message = paste0(
        "With formula_parsing = \"R\" and standardized continuous predictors, the original-scale ",
        "coefficients of ", label, " are unavailable: ", cause, ". Use ",
        "standardize_continuous_predictors = FALSE",
        if (length(additions) > 0L) paste0(", or add ", paste(additions, collapse = " and "), " to ", label),
        "."
      ),
      call       = NULL,
      argument   = formula[["argument"]],
      component  = formula[["component"]],
      reason     = reason,
      terms      = terms,
      predictors = predictors,
      missing    = missing
    ),
    class = c("RoBMA_formula_parsing_scale", "RoBMA_data_error", "error", "condition")
  ))
}

.assign_prior_list.scale <- function(
    prior_list, prior_intercept, measure, data, prior_unit_information_sd,
    prior_informed_field, prior_informed_subfield, rescale_priors) {

  has_prior_list <- !missing(prior_list) && !is.null(prior_list)
  if (!has_prior_list) {
    prior_list <- list()
  }

  scale_specs <- .data_scale_component_specs(data)
  if (length(scale_specs) == 0L) {
    return(NULL)
  }
  has_prior_unit_information_sd <- !missing(prior_unit_information_sd)
  has_prior_informed_field      <- !missing(prior_informed_field)
  has_prior_informed_subfield   <- !missing(prior_informed_subfield)

  is_component_scale <- inherits(data[["scale"]], "RoBMA_scale_components")
  if (is_component_scale && has_prior_list) {
    prior_list <- .assign_prior_list.scale_match_components(
      prior_list   = prior_list,
      scale_specs  = scale_specs
    )
  }

  assign_one <- function(scale_data, formula_parameter, component) {
    component_prior_list <- if (is_component_scale && has_prior_list) {
      prior_list[[component]]
    } else {
      prior_list
    }
    args <- list(
      prior_list        = component_prior_list,
      prior_intercept   = prior_intercept,
      parameter         = "scale",
      measure           = measure,
      data              = scale_data,
      rescale_priors    = rescale_priors,
      formula_parameter = formula_parameter
    )
    if (has_prior_unit_information_sd) {
      args[["prior_unit_information_sd"]] <- prior_unit_information_sd
    }
    if (has_prior_informed_field) {
      args[["prior_informed_field"]] <- prior_informed_field
    }
    if (has_prior_informed_subfield) {
      args[["prior_informed_subfield"]] <- prior_informed_subfield
    }
    if (is_component_scale) {
      args[["component"]] <- .scale_component_label(scale_specs[[component]])
    }

    do.call(.assign_prior_list.terms, args)
  }

  .assign_prior_list.scale_apply(
    data        = data,
    scale_specs = scale_specs,
    assign_one  = assign_one
  )
}

.assign_prior_list.scale_mixture <- function(
    prior_list, prior_list_null, prior_intercept, measure, data,
    prior_unit_information_sd, prior_informed_field,
    prior_informed_subfield, rescale_priors) {

  has_prior_list      <- !missing(prior_list)
  has_prior_list_null <- !missing(prior_list_null)
  has_prior_unit_information_sd <- !missing(prior_unit_information_sd)
  has_prior_informed_field      <- !missing(prior_informed_field)
  has_prior_informed_subfield   <- !missing(prior_informed_subfield)
  scale_specs         <- .data_scale_component_specs(data)
  if (length(scale_specs) == 0L) {
    return(NULL)
  }

  is_component_scale <- inherits(data[["scale"]], "RoBMA_scale_components")
  component_prior_list <- if (has_prior_list) prior_list else NULL
  component_prior_null <- if (has_prior_list_null) prior_list_null else NULL
  if (is_component_scale && has_prior_list &&
      !is.null(prior_list) && !isFALSE(prior_list)) {
    component_prior_list <- .assign_prior_list.scale_match_components(
      prior_list  = prior_list,
      scale_specs = scale_specs,
      argument    = "prior_scale"
    )
  }
  if (is_component_scale && has_prior_list_null &&
      !is.null(prior_list_null) && !isFALSE(prior_list_null)) {
    component_prior_null <- .assign_prior_list.scale_match_components(
      prior_list  = prior_list_null,
      scale_specs = scale_specs,
      argument    = "prior_scale_null"
    )
  }

  assign_one <- function(scale_data, formula_parameter, component) {
    alternative <- if (is_component_scale && has_prior_list &&
                       !is.null(component_prior_list) &&
                       !isFALSE(component_prior_list)) {
      component_prior_list[[component]]
    } else {
      component_prior_list
    }
    null <- if (is_component_scale && has_prior_list_null &&
                !is.null(component_prior_null) &&
                !isFALSE(component_prior_null)) {
      component_prior_null[[component]]
    } else {
      component_prior_null
    }
    args <- list(
      prior_intercept   = prior_intercept,
      parameter         = "scale",
      measure           = measure,
      data              = scale_data,
      rescale_priors    = rescale_priors,
      formula_parameter = formula_parameter
    )
    if (has_prior_list) {
      args["prior_list"] <- list(alternative)
    }
    if (has_prior_list_null) {
      args["prior_list_null"] <- list(null)
    }
    if (has_prior_unit_information_sd) {
      args[["prior_unit_information_sd"]] <- prior_unit_information_sd
    }
    if (has_prior_informed_field) {
      args[["prior_informed_field"]] <- prior_informed_field
    }
    if (has_prior_informed_subfield) {
      args[["prior_informed_subfield"]] <- prior_informed_subfield
    }
    if (is_component_scale) {
      args[["component"]] <- .scale_component_label(scale_specs[[component]])
    }

    do.call(.assign_prior_list.terms_mixture, args)
  }

  .assign_prior_list.scale_apply(
    data        = data,
    scale_specs = scale_specs,
    assign_one  = assign_one
  )
}

.assign_prior_list.scale_apply <- function(data, scale_specs, assign_one) {

  if (length(scale_specs) == 1L &&
      identical(scale_specs[[1L]][["parameter"]], "log_tau")) {
    return(assign_one(
      scale_data        = data,
      formula_parameter = "log_tau",
      component         = names(scale_specs)[[1L]]
    ))
  }

  out <- lapply(names(scale_specs), function(component) {
    scale_spec            <- scale_specs[[component]]
    scale_data            <- data
    scale_data[["scale"]] <- scale_spec[["data"]]

    assign_one(
      scale_data        = scale_data,
      formula_parameter = scale_spec[["parameter"]],
      component         = component
    )
  })
  names(out) <- vapply(scale_specs, `[[`, character(1), "parameter")
  class(out) <- c("RoBMA_scale_priors", "list")

  out
}

# The name of a component of a named list of scale formulas in messages: its
# name in 'scale', which also names its prior list in 'prior_scale' and
# 'prior_scale_null'.
.scale_component_label <- function(scale_spec) {

  label <- scale_spec[["scale_name"]]
  if (is.null(label) || length(label) != 1L || is.na(label) || !nzchar(label)) {
    label <- scale_spec[["display_name"]]
  }

  label
}

.assign_prior_list.scale_match_components <- function(prior_list, scale_specs,
                                                       argument = "prior_scale") {

  if (!is.list(prior_list) || BayesTools::is.prior(prior_list)) {
    stop(
      "When 'scale' is a named list of formulas, '", argument, "' must either ",
      "be omitted or be a named list with one prior list per scale component.",
      call. = FALSE
    )
  }
  if (is.null(names(prior_list)) || any(!nzchar(names(prior_list)))) {
    stop(
      "When 'scale' is a named list of formulas, '", argument, "' component ",
      "lists must be named.",
      call. = FALSE
    )
  }

  expected <- names(scale_specs)
  supplied <- names(prior_list)
  component_map <- .assign_prior_list.scale_component_map(scale_specs)
  mapped_components <- unname(component_map[supplied])
  unknown_components <- supplied[is.na(mapped_components)]
  missing_components <- setdiff(
    expected,
    mapped_components[!is.na(mapped_components)]
  )
  if (length(missing_components) > 0L || length(unknown_components) > 0L) {
    stop(
      "When 'scale' is a named list of formulas, '", argument, "' names must ",
      "exactly match the scale components. Missing: ",
      .check_and_list_data.collapse_or_none(missing_components),
      "; unknown: ",
      .check_and_list_data.collapse_or_none(unknown_components),
      ".",
      call. = FALSE
    )
  }
  if (anyDuplicated(supplied) || anyDuplicated(mapped_components)) {
    stop(
      "'", argument, "' component names must uniquely match scale components.",
      call. = FALSE
    )
  }

  prior_list <- prior_list[match(expected, mapped_components)]
  names(prior_list) <- expected
  for (component in expected) {
    if (is.null(prior_list[[component]])) {
      prior_list[[component]] <- list()
    }
    if (!is.list(prior_list[[component]]) ||
        BayesTools::is.prior(prior_list[[component]])) {
      stop(
        "Each '", argument, "' component must be a list of priors for that ",
        "component's scale formula.",
        call. = FALSE
      )
    }
  }

  prior_list
}

.assign_prior_list.scale_component_map <- function(scale_specs) {

  aliases <- unlist(lapply(scale_specs, function(scale_spec) {
    scale_spec[["aliases"]]
  }), use.names = FALSE)
  components <- rep(names(scale_specs), vapply(scale_specs, function(scale_spec) {
    length(scale_spec[["aliases"]])
  }, integer(1)))

  keep <- !is.na(aliases) & nzchar(aliases)
  aliases    <- aliases[keep]
  components <- components[keep]

  duplicated_aliases <- unique(aliases[duplicated(aliases)])
  if (length(duplicated_aliases) > 0L) {
    components <- components[!aliases %in% duplicated_aliases]
    aliases    <- aliases[!aliases %in% duplicated_aliases]
  }

  stats::setNames(components, aliases)
}

# Remove invalid fixed-effect heterogeneity components for scale regression.
.remove_zero_scale_intercept_prior <- function(prior_intercept) {

  is_zero_point <- function(prior) {
    BayesTools::is.prior.point(prior) && mean(prior) == 0
  }

  if (!BayesTools::is.prior.mixture(prior_intercept)) {
    if (is_zero_point(prior_intercept)) {
      stop(
        "At least one non-zero between-study heterogeneity prior must be defined for scale regression.",
        call. = FALSE
      )
    }
    return(prior_intercept)
  }

  keep <- !vapply(prior_intercept, is_zero_point, logical(1))

  if (all(keep))
    return(prior_intercept)

  warning(
    "Spike(0) prior distribution for between-study heterogeneity tau was removed since scale regression requires non-zero between-study heterogeneity.",
    immediate. = TRUE
  )

  if (!any(keep)) {
    stop(
      "At least one non-zero between-study heterogeneity prior must be defined for scale regression.",
      call. = FALSE
    )
  }

  components <- attr(prior_intercept, "components")
  prior_list <- prior_intercept[keep]
  attributes(prior_list) <- NULL

  return(BayesTools::prior_mixture(
    prior_list = prior_list,
    components = components[keep]
  ))
}

.assign_prior_list.terms_mixture               <- function(
    prior_list, prior_list_null, prior_intercept, parameter, measure, data, prior_unit_information_sd,
    prior_informed_field, prior_informed_subfield, rescale_priors,
    formula_parameter = NULL, component = NULL) {

  if (is.null(formula_parameter)) {
    formula_parameter <- switch(parameter, "mods" = "mu", "scale" = "log_tau")
  }

  # where the null of a term comes from: its own entry in a named null list or
  # an explicit global factor prior keep their declared contrast (a plain point
  # prior at zero follows the alternative), while a global null of another kind
  # and the default null are built with the default contrast
  term_null_entries  <- if (!missing(prior_list_null) && is.list(prior_list_null) &&
                            !BayesTools::is.prior(prior_list_null)) names(prior_list_null)
  global_factor_null <- !missing(prior_list_null) && BayesTools::is.prior.factor(prior_list_null)

  # in contrast to effect/heterogeneity prior list settings terms currently only allow a single prior for alternative
  # and a single prior for the null hypothesis for each term

  # one issue when re-using .assign_prior_list.terms is that we need to forward prior for the intercept which is
  # an already parsed mixture prior - when merging mixture priors for terms, we ought to not duplicate the intercept

  # we want to allow NULL/FALSE to omit prior distribution for a given component, .assign_prior_list.terms
  # fills all missing prior distributions with default priors
  # as such, we store names of parameters that should be omited and remove them manually
  if (!missing(prior_list) && !BayesTools::is.prior(prior_list) && length(prior_list) > 0 && is.list(prior_list)) {
    par_alt_omit <- names(prior_list)[sapply(prior_list, function(x) is.null(x) || isFALSE(x))]
    # filter out NULL/FALSE values before passing to .assign_prior_list.terms
    prior_list <- prior_list[!sapply(prior_list, function(x) is.null(x) || isFALSE(x))]
  } else {
    par_alt_omit <- NULL
  }
  if (!missing(prior_list_null) && !BayesTools::is.prior(prior_list_null) && length(prior_list_null) > 0 && is.list(prior_list_null)) {
    par_null_omit <- names(prior_list_null)[sapply(prior_list_null, function(x) is.null(x) || isFALSE(x))]
    # filter out NULL/FALSE values before passing to .assign_prior_list.terms
    prior_list_null <- prior_list_null[!sapply(prior_list_null, function(x) is.null(x) || isFALSE(x))]
  } else {
    par_null_omit <- NULL
  }

  # A bare shrinkage group supplies the slopes of its side. Name it apart from
  # the formula terms and from the entries named on both sides, so that both
  # sides of a term mixture keep their own groups.
  bare_group <- function(prior) {
    BayesTools::is.prior(prior) && (BayesTools::is.prior.regularized(prior) ||
      !is.null(attr(prior, "regularized_spec", exact = TRUE)))
  }
  named <- function(prior) if (is.list(prior) && !BayesTools::is.prior(prior)) names(prior)
  taken <- c(attr(stats::terms(attr(data[[parameter]], "formula")), "term.labels"),
             if (!missing(prior_list)) named(prior_list),
             if (!missing(prior_list_null)) named(prior_list_null))
  if (!missing(prior_list) && bare_group(prior_list)) {
    group    <- utils::tail(make.unique(c(taken, "shrinkage"), sep = "_"), 1L)
    taken    <- c(taken, group)
    prior_list <- stats::setNames(list(prior_list), group)
  }
  if (!missing(prior_list_null) && bare_group(prior_list_null)) {
    group <- utils::tail(make.unique(c(taken, "shrinkage_null"), sep = "_"), 1L)
    prior_list_null <- stats::setNames(list(prior_list_null), group)
  }


  if (parameter == "scale") {
    # in the case of scale moderation, spike at zero prior (i.e., fixed-effect model) is not possible since the intercept
    # is on a log scale
    # remove spike(0) priors and rebuild mixture metadata
    prior_intercept <- .remove_zero_scale_intercept_prior(prior_intercept)
  }
  if (parameter == "mods" &&
      attr(stats::terms(attr(data[[parameter]], "formula")), "intercept") == 0) {
    prior_intercept <- BayesTools::prior("spike", parameters = list(0))
  }

  prior_list_alt <- .assign_prior_list.terms(
    prior_list = prior_list, prior_intercept = prior_intercept, parameter = parameter,
    measure = measure, data = data,  prior_unit_information_sd = prior_unit_information_sd,
    prior_informed_field = prior_informed_field, prior_informed_subfield = prior_informed_subfield,
    rescale_priors = rescale_priors, formula_parameter = formula_parameter,
    component = component, mixture = TRUE)

  refuse_ordered_mixture <- function(term, omit_null) {
    argument <- paste0("prior_", parameter, if (!omit_null) "_null" else "")
    omission <- paste0("prior_", parameter, if (omit_null) "_null" else "")
    stop(structure(
      list(message = paste0(
        "The ordered prior for term '", term, "' in '", argument,
        "' cannot be combined with a separate term prior. Put the complete ",
        "mixture in 'prior_ordered(total = ...)' and omit the separate ",
        "component with '", omission, " = list(",
        deparse(as.name(term), backtick = TRUE), " = NULL)'."
      ), call = NULL),
      class = c("RoBMA_prior_error", "error", "condition")
    ))
  }
  ordered_alt <- setdiff(names(prior_list_alt)[vapply(
    prior_list_alt, BayesTools::is.prior.ordered, logical(1))], c("intercept", par_alt_omit))
  for (term in setdiff(ordered_alt, par_null_omit)) {
    refuse_ordered_mixture(term, omit_null = TRUE)
  }
  # Unspecified factor nulls use the retained alternative's declared contrast.
  # So does a plain point prior at zero, which declares no contrast: named for
  # a factor term, it becomes the zero spike in the contrast of the term's
  # alternative with its weight; given for all terms, it is named for each.
  # Other explicit defaults, factor nulls, and term omissions keep their
  # existing meaning.
  if (missing(prior_list_null) || is.null(prior_list_null)) {
    prior_list_null <- list()
  }
  if (.is_plain_zero_prior(prior_list_null)) {
    terms           <- setdiff(names(prior_list_alt), "intercept")
    prior_list_null <- stats::setNames(rep(list(prior_list_null), length(terms)), terms)
  }
  if (is.list(prior_list_null) && !BayesTools::is.prior(prior_list_null) &&
      (length(prior_list_null) == 0L || !is.null(names(prior_list_null)))) {
    retained_null <- setdiff(names(prior_list_alt), c("intercept", par_null_omit, par_alt_omit))
    plain_zero    <- intersect(retained_null, names(prior_list_null)[
      vapply(prior_list_null, .is_plain_zero_prior, logical(1))])
    unspecified_null <- setdiff(retained_null, names(prior_list_null))
    # Terms that a regularization group of the null list supplies are specified.
    unspecified_null <- setdiff(unspecified_null,
      .regularized_group_members(prior_list_null, unspecified_null, names(prior_list_alt)))
    for (term in c(unspecified_null, plain_zero)) {
      contrast <- .prior_factor_contrast(prior_list_alt[[term]])
      if (!is.na(contrast)) {
        prior_list_null[[term]] <- BayesTools::prior_factor(
          "spike", parameters = list(0), contrast = contrast,
          prior_weights = if (term %in% plain_zero) prior_list_null[[term]][["prior_weights"]] else 1
        )
      }
    }
    # A declared factor null is compared with its alternative before the null
    # formula is compiled: there, a factor whose terms mix contrasts stops
    # BayesTools first with an error that names neither term nor argument.
    for (term in intersect(retained_null, names(prior_list_null))) {
      .check_prior_null_contrast(
        term, parameter, prior_list_null[[term]], prior_list_alt[[term]],
        null_source = "term", component = component
      )
    }
  }

  # The alternative intercept is the complete prior; the null-side builder
  # needs the same effective intercept even when its unused global default is absent.
  prior_intercept <- prior_list_alt[["intercept"]]

  prior_list_null <- .assign_prior_list.terms(
    prior_list = prior_list_null, prior_intercept = prior_intercept, parameter = parameter,
    measure = measure, data = data,  prior_unit_information_sd = prior_unit_information_sd,
    prior_informed_field = prior_informed_field, prior_informed_subfield = prior_informed_subfield,
    rescale_priors = rescale_priors, set_default_spike = TRUE,
    formula_parameter = formula_parameter, component = component, mixture = TRUE)
  ordered_null <- setdiff(names(prior_list_null)[vapply(
    prior_list_null, BayesTools::is.prior.ordered, logical(1))], c("intercept", par_null_omit))
  for (term in setdiff(ordered_null, par_alt_omit)) {
    refuse_ordered_mixture(term, omit_null = FALSE)
  }

  available_terms <- names(prior_list_alt)
  .warn_unmatched_prior_omissions(
    omitted   = par_alt_omit,
    available = available_terms,
    argument  = paste0("prior_", parameter)
  )
  .warn_unmatched_prior_omissions(
    omitted   = par_null_omit,
    available = available_terms,
    argument  = paste0("prior_", parameter, "_null")
  )

  prior_intercept <- prior_list_alt[["intercept"]]

  ### initiate the list of prior mixtures with the intercept
  prior_list <- list(intercept = prior_intercept)
  for (par in names(prior_list_alt)) {

    # skip the already assigned intercept
    if (par == "intercept") {
      next
    }

    # create temporal holder for the parameter
    temp_prior_list  <- list()
    temp_is_null     <- NULL

    if (!par %in% par_null_omit) {
      temp_prior_list <- c(temp_prior_list, list(prior_list_null[[par]]))
      temp_is_null    <- c(temp_is_null, TRUE)
    }

    if (!par %in% par_alt_omit) {
      temp_prior_list <- c(temp_prior_list, list(prior_list_alt[[par]]))
      temp_is_null    <- c(temp_is_null, FALSE)
    }

    if (length(temp_prior_list) == 0) {
      stop(sprintf("At least one prior distribution needs to be defined for '%1$s' parameter in the '%2$s' model.", par, parameter))
    }

    # the null and the alternative of a term share one factor contrast
    if (length(temp_prior_list) == 2L) {
      .check_prior_null_contrast(
        par, parameter, temp_prior_list[[1L]], temp_prior_list[[2L]],
        null_source = if (par %in% term_null_entries) {
          "term"
        } else if (global_factor_null) {
          "global_factor"
        } else {
          "default"
        },
        component = component
      )
    }

    prior_list[[par]] <- if (length(temp_prior_list) == 1L &&
        BayesTools::is.prior.ordered(temp_prior_list[[1L]])) {
      temp_prior_list[[1L]]
    } else {
      BayesTools::prior_mixture(
        prior_list = temp_prior_list,
        is_null    = temp_is_null
      )
    }
  }

  prior_list <- .repair_formula_prior_list(
    prior_list = prior_list,
    parameter  = formula_parameter
  )

  return(prior_list)
}


# The contrast ("treatment", "independent", "meandif" or "orthonormal") declared
# by a factor prior, NA for any other prior, an ordered one included.
.prior_factor_contrast <- function(prior) {

  if (!BayesTools::is.prior.factor(prior) || BayesTools::is.prior.ordered(prior)) {
    return(NA_character_)
  }
  contrasts <- c(
    treatment   = BayesTools::is.prior.treatment(prior),
    independent = BayesTools::is.prior.independent(prior),
    meandif     = BayesTools::is.prior.meandif(prior),
    orthonormal = BayesTools::is.prior.orthonormal(prior)
  )
  if (sum(contrasts) != 1L) {
    return(NA_character_)
  }

  names(contrasts)[contrasts]
}


# Whether a prior is a point prior at zero that declares no factor contrast,
# BayesTools' condition for a plain zero prior on a factor term (apart from
# prior_none(), which RoBMA refuses for formula terms): it fixes all
# coefficients of the term at zero in any contrast.
.is_plain_zero_prior <- function(prior) {

  if (!BayesTools::is.prior.point(prior) || BayesTools::is.prior.factor(prior) ||
      BayesTools::is.prior.mixture(prior) || BayesTools::is.prior.spike_and_slab(prior)) {
    return(FALSE)
  }
  location <- prior[["parameters"]][["location"]]

  is.numeric(location) && length(location) >= 1L && isTRUE(all(location == 0))
}


# The terms of a formula that contain a factor (or character) predictor, the
# terms BayesTools types as factor terms.
.formula_factor_terms <- function(data) {

  term_labels <- attr(stats::terms(attr(data, "formula")), "term.labels")
  is_factor_term <- vapply(strsplit(term_labels, ":", fixed = TRUE), function(variables) {
    any(vapply(variables, function(variable) {
      is.factor(data[[variable]]) || is.character(data[[variable]])
    }, logical(1)))
  }, logical(1))

  term_labels[is_factor_term]
}


# Where a term prior is given, for messages: the argument and, when 'scale' is
# a named list of formulas, the component whose prior list holds the term.
.prior_term_location <- function(argument, component = NULL) {

  if (is.null(component)) {
    return(paste0("'", argument, "'"))
  }

  paste0("the '", component, "' component of '", argument, "'")
}


# A point prior on a factor term is a value in a coding: a plain point prior is
# accepted only at zero, which fixes the term at zero in any contrast; another
# value needs a prior_factor() point prior, which declares its contrast.
# BayesTools' refusal recommends prior_none(), which RoBMA refuses on terms.
# The message gives the prior object for the term, not a list for the argument,
# whose form depends on the call (a named list of term priors, nested under the
# component's name for a named list of scale formulas), and states the contrast
# rules instead of one contrast: a non-zero point can be treatment or
# independent (mean-difference and orthonormal priors are centered at zero), a
# term's null and alternative share a contrast, and the terms of a factor share
# one unless their prior is independent.
.check_prior.factor_term_point <- function(prior, term, argument, component = NULL) {

  if (!BayesTools::is.prior.point(prior) || BayesTools::is.prior.factor(prior) ||
      BayesTools::is.prior.mixture(prior) || BayesTools::is.prior.spike_and_slab(prior) ||
      .is_plain_zero_prior(prior)) {
    return(invisible(TRUE))
  }

  location <- paste(deparse(prior[["parameters"]][["location"]]), collapse = "")
  where    <- .prior_term_location(argument, component)
  point    <- function(contrast) {
    paste0("prior_factor(\"point\", list(", location, "), contrast = \"", contrast, "\")")
  }
  stop(structure(
    list(message = paste0(
      "The factor term '", term, "' has a point prior at ", location, " in ", where,
      ". A point prior on a factor term must be a point prior at zero, ",
      "prior(\"point\", list(0)), which fixes the term at zero in any contrast, or a ",
      "prior_factor() point prior, whose value is defined in its contrast: give '", term,
      "' in ", where, " the prior ", point("treatment"), " when the other priors of ",
      "its factors use the treatment contrast, and otherwise ", point("independent"),
      ". The null and alternative priors of a term need the same contrast, and ",
      "mean-difference and orthonormal priors are centered at zero."
    ), call = NULL),
    class = c("RoBMA_prior_error", "error", "condition")
  ))
}


# The null and the alternative prior of a factor term need the same contrast.
.check_prior_null_contrast <- function(term, parameter, null, alternative,
                                       null_source = c("default", "term", "global_factor"),
                                       component = NULL) {

  null_contrast <- .prior_factor_contrast(null)
  alt_contrast  <- .prior_factor_contrast(alternative)
  if (!is.na(null_contrast) && !is.na(alt_contrast) && null_contrast != alt_contrast) {
    .stop_prior_contrast_conflict(term, parameter, alt_contrast, null_contrast,
                                  null_source = null_source, component = component)
  }

  invisible(TRUE)
}


# BayesTools refuses a mixture of factor priors with different contrasts without
# naming the term or the arguments, so the conflict is reported before the
# mixture is built. The remedies give the prior object for the term in the
# contrast of the alternative, which the factor's other terms already accept
# (the alternative formula compiled), or a plain point prior at zero, which
# follows the alternative and never conflicts. A null built from a global null
# of another kind takes the contrast of `set_contrast_factor_predictors`, which
# then is a remedy; a factor prior given as the null of the term or as a global
# null keeps its declared contrast, and the term can be left out of the null
# list. A named list of scale formulas admits only term nulls, so the component
# appears only in the remedies of a term null.
.stop_prior_contrast_conflict <- function(term, parameter, alt_contrast, null_contrast,
                                          null_source = c("default", "term", "global_factor"),
                                          component = NULL) {

  null_source   <- match.arg(null_source)

  argument      <- paste0("prior_", parameter)
  null_argument <- paste0(argument, "_null")
  where_alt     <- .prior_term_location(argument, component)
  where_null    <- .prior_term_location(null_argument, component)
  spike <- paste0("prior_factor(\"spike\", list(0), contrast = \"", alt_contrast, "\")")
  own_null <- paste0(
    "Give '", term, "' its own null in a named list of term priors in '", null_argument,
    "', with the '", alt_contrast, "' contrast of the alternative, such as ", spike
  )
  remedies <- switch(null_source,
    term = paste0(
      "Give '", term, "' in ", where_null, " a null with the '", alt_contrast,
      "' contrast of the alternative, such as ", spike, ", or the point prior at zero ",
      "prior(\"point\", list(0)), which follows the contrast of the alternative; or ",
      "leave '", term, "' out of ", where_null, " so that its null follows the alternative."
    ),
    global_factor = paste0(
      own_null, "; give '", null_argument, "' the point prior at zero prior(\"point\", ",
      "list(0)), which follows the contrast of each term's alternative; or leave '",
      null_argument, "' unspecified so that the null follows the alternative."
    ),
    default = paste0(
      own_null, "; set 'set_contrast_factor_predictors' to '", alt_contrast, "'; or ",
      "leave '", null_argument, "' unspecified so that the null follows the alternative."
    )
  )
  stop(structure(
    list(message = paste0(
      "The factor term '", term, "' uses the '", alt_contrast, "' contrast in ",
      where_alt, " but the '", null_contrast, "' contrast in ", where_null,
      ", and its null and alternative priors need the same contrast. ", remedies
    ), call = NULL),
    class = c("RoBMA_prior_contrast_conflict", "RoBMA_prior_error", "error", "condition")
  ))
}


.warn_unmatched_prior_omissions <- function(omitted, available, argument) {

  if (is.null(omitted) || length(omitted) == 0L) {
    return(invisible(NULL))
  }

  omitted <- omitted[!is.na(omitted) & nzchar(omitted)]
  unknown <- setdiff(omitted, available)
  if (length(unknown) == 0L) {
    return(invisible(NULL))
  }

  warning(
    "Unknown term(s) in '", argument, "' were ignored: ",
    paste0("'", unknown, "'", collapse = ", "),
    ". Available terms are: ",
    paste0("'", available, "'", collapse = ", "),
    ".",
    call. = FALSE
  )

  invisible(NULL)
}


# Restore BayesTools formula metadata lost when formula prior mixtures are rebuilt.
.repair_formula_prior_list <- function(prior_list, parameter) {

  if (is.null(prior_list)) {
    return(prior_list)
  }

  for (i in seq_along(prior_list)) {
    prior_list[[i]] <- .repair_formula_prior(
      prior    = prior_list[[i]],
      parameter = parameter
    )
  }

  return(prior_list)
}
.repair_formula_prior <- function(prior, parameter) {

  attr(prior, "parameter") <- parameter

  formula_attributes <- c(
    "interaction", "interaction_terms", "levels", "level_names",
    "term_components", "factor_terms", "factor_contrasts",
    "factor_design", "factor_cell_names", "multiply_by"
  )

  if (.has_formula_prior_components(prior)) {
    source_attributes <- NULL
    for (i in seq_along(prior)) {
      if (!is.null(attr(prior[[i]], "parameter"))) {
        source_attributes <- attributes(prior[[i]])
        break
      }
    }

    if (!is.null(source_attributes)) {
      for (attribute in formula_attributes) {
        if (is.null(attr(prior, attribute)) && !is.null(source_attributes[[attribute]])) {
          attr(prior, attribute) <- source_attributes[[attribute]]
        }
      }
    }

    for (i in seq_along(prior)) {
      attr(prior[[i]], "parameter") <- parameter
      for (attribute in formula_attributes) {
        if (is.null(attr(prior[[i]], attribute)) && !is.null(attr(prior, attribute))) {
          attr(prior[[i]], attribute) <- attr(prior, attribute)
        }
      }
    }
  }

  return(prior)
}
.has_formula_prior_components <- function(prior) {

  return(BayesTools::is.prior.mixture(prior) ||
    BayesTools::is.prior.spike_and_slab(prior))
}
