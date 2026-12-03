.assign_prior.simple                   <- function(
    prior, parameter, measure, data, prior_unit_information_sd,
    prior_informed_field, prior_informed_subfield, rescale_priors) {


  ### always use the user-specified prior if possible
  if (!missing(prior)) {

    # allow using FALSE/NULL arguments to set spike(0) prior distributions
    if (is.null(prior) || isFALSE(prior)) {
      return(BayesTools::prior("spike", parameters = list(0)))
    }

    # check the specified prior distribution before rescaling it
    prior <- switch(
      parameter,
      "effect"        = .check_prior.effect(prior),
      "heterogeneity" = .check_prior.heterogeneity(prior)
    )

    # apply rescaling if specified
    prior <- .rescale_prior_object(prior, rescale_priors)

    return(prior)
  }

  ### use informed prior distributions if specified
  if (!missing(prior_informed_field)) {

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

      # simple informed priors from BayesTools package
      prior <- BayesTools::prior_informed(prior_name, parameter = parameter, type = type)
    }

    # apply rescaling if specified
    prior <- .rescale_prior_object(prior, rescale_priors)
    return(prior)
  }

  ### use prior_unit_information_sd otherwise
  if (missing(prior_unit_information_sd)) {
    # if not passed directly, obtain from data
    prior_unit_information_sd <- .get_unit_information_sd(data = data, measure = measure)
  }

  # get the prior standard deviation based on unit information
  prior_sd <- switch(
    parameter,
    "effect"        = prior_unit_information_sd * RoBMA.get_option("default_UISD.effect"),
    "heterogeneity" = prior_unit_information_sd * RoBMA.get_option("default_UISD.heterogeneity")
  )

  # create to corresponding prior
  prior <- switch(
    parameter,
    "effect"        = BayesTools::prior("normal", parameters = list("mean" = 0, "sd" = prior_sd)),
    "heterogeneity" = BayesTools::prior("normal", parameters = list("mean" = 0, "sd" = prior_sd), truncation = list(0, Inf))
  )

  # apply rescaling if specified
  prior <- .rescale_prior_object(prior, rescale_priors)

  return(prior)
}

.assign_prior.location                 <- function(prior_effect, prior_mods, data) {

  if (!.is_data_random(data)) {
    return(NULL)
  }
  if (!is.null(prior_mods)) {
    return(prior_mods)
  }

  return(list(intercept = prior_effect))
}

.assign_prior.random                   <- function(prior, formula_design,
                                                   sd_sources = NULL,
                                                   inclusion = NULL) {

  if (!inherits(formula_design, "BayesTools_formula_design") ||
      length(formula_design[["random_effects"]]) == 0L) {
    stop("Internal error: missing compiled random-effect design.", call. = FALSE)
  }

  terms      <- formula_design[["random_effects"]]
  block_info <- .assign_prior.random_block_info(terms)
  allocation <- .assign_prior.random_allocation(
    terms           = terms,
    block_info      = block_info,
    sd              = prior,
    sd_sources      = sd_sources,
    inclusion       = inclusion,
    allocation_name = "heterogeneity"
  )
  direct_scales <- .assign_prior.random_direct_block_scales(
    terms       = terms,
    block_info  = block_info,
    sd          = prior,
    sd_sources  = sd_sources,
    inclusion   = inclusion,
    allocation  = allocation
  )
  block_args <- .assign_prior.random_block_args(
    block_info = block_info,
    sds        = direct_scales[["sds"]],
    sd_sources = direct_scales[["sd_sources"]]
  )

  args <- c(
    block_args,
    list(
      allocation = allocation
    )
  )
  args <- args[!vapply(args, is.null, logical(1))]

  do.call(BayesTools::prior_random, args)
}

.assign_prior.random_direct_block_scales <- function(
    terms, block_info, sd, sd_sources, inclusion, allocation) {

  block_names <- vapply(block_info, `[[`, character(1), "block")
  heterogeneous <- stats::setNames(
    vapply(block_info, `[[`, logical(1), "heterogeneous"),
    block_names
  )
  out <- list(sds = list(), sd_sources = list())

  if (!is.null(inclusion)) {
    return(out)
  }
  if (is.null(sd_sources)) {
    if (is.null(allocation)) {
      out[["sds"]][[block_names[[1L]]]] <- sd
    }
    return(out)
  }

  groups <- .assign_prior.random_component_groups(terms, block_names)
  for (group in groups) {
    group_source <- sd_sources[[group[["label"]]]]
    block_sources <- sd_sources[group[["blocks"]]]
    has_block_sources <- is.null(group_source) &&
      any(!vapply(block_sources, is.null, logical(1)))

    if (!has_block_sources) {
      if (length(group[["blocks"]]) == 1L) {
        block <- group[["blocks"]][[1L]]
        if (!isTRUE(heterogeneous[[block]])) {
          if (is.null(group_source)) {
            out[["sds"]][[block]] <- sd
          } else {
            out[["sd_sources"]][[block]] <- group_source
          }
        }
      }
      next
    }

    for (block in group[["blocks"]]) {
      if (isTRUE(heterogeneous[[block]])) {
        next
      }
      source <- sd_sources[[block]]
      if (is.null(source)) {
        out[["sds"]][[block]] <- sd
      } else {
        out[["sd_sources"]][[block]] <- source
      }
    }
  }

  out
}

.assign_prior.random_has_scale         <- function(prior) {

  if (!inherits(prior, "prior_random")) {
    stop("Internal error: 'prior' must be a prior_random object.", call. = FALSE)
  }

  if (!is.null(prior[["sd"]]) ||
      !is.null(prior[["allocation"]]) ||
      (!is.null(prior[["covariance"]]) &&
       !is.null(prior[["covariance"]][["sd"]]))) {
    return(TRUE)
  }

  block_has_scale <- vapply(prior[["blocks"]], function(block) {
    !is.null(block[["sd"]]) ||
      !is.null(block[["sd_source"]]) ||
      !is.null(block[["terms"]]) ||
      (!is.null(block[["covariance"]]) &&
       !is.null(block[["covariance"]][["sd"]]))
  }, logical(1))

  any(block_has_scale)
}

# RoBMA's own derivations of allocated SDs (allocation factor samples, pooled
# and marginalized SDs, their qCMDE/IWMDE targets and the print_prior()
# formulas) compute the multiplier of gate_action = "remove", so an allocation
# that redistributes the variance of closed components is refused, also when
# it is a child connected through allocation_ref(). 'fitted = TRUE' checks the
# stored prior of a fitted object before update() extends its chains; that
# refusal asks for a refit, so it is raised through the shared refit helper and
# also carries its classes.
.check_prior.random_gate_action        <- function(prior, fitted = FALSE) {

  allocations <- prior[["allocation"]]
  if (inherits(allocations, "random_variance_allocation")) {
    allocations <- list(allocations)
  }
  for (allocation in allocations) {
    gate_action <- allocation[["gate_action"]]
    if (is.null(gate_action) || identical(gate_action, "remove")) {
      next
    }
    if (fitted) {
      tryCatch(
        .stop_refit_required(
          "The fitted model's random-effect variance allocation '", allocation[["name"]],
          "' uses 'gate_action = \"", gate_action, "\"', which is unavailable in ",
          "RoBMA, so the fit cannot be extended. Refit the model with ",
          "'gate_action = \"remove\"' in 'random_variance_allocation()'."
        ),
        RoBMA_refit_required = function(error) {
          class(error) <- c("RoBMA_prior_gate_action", "RoBMA_prior_error", class(error))
          stop(error)
        }
      )
    }
    stop(structure(
      class = c("RoBMA_prior_gate_action", "RoBMA_prior_error", "error", "condition"),
      list(message = paste0(
        "The random-effect variance allocation '", allocation[["name"]],
        "' in 'prior_heterogeneity' uses 'gate_action = \"", gate_action,
        "\"', which is unavailable in RoBMA. RoBMA supports only ",
        "'gate_action = \"remove\"' in 'random_variance_allocation()'."
      ), call = NULL)
    ))
  }

  invisible(TRUE)
}

# RoBMA reads the random-effect SD parameters as the SDs of the effects (its
# heterogeneity summaries, derived and pooled SDs, predictions, marginal and
# selection kernels, IWMDE/qCMDE targets and prior displays). BayesTools
# applies a 'multiply_by' attribute m on a random-effect SD prior as the
# effective SD m * sd, which these results would miss, so RoBMA refuses the
# attribute on every prior of a random-effect specification: any prior inside
# a user-supplied prior_random() (its shared, block, term and covariance SDs
# and correlations, the totals, weights and gates of its variance allocations,
# also of children connected through allocation_ref(), and the components and
# inclusion priors of mixture, spike-and-slab and ordered priors) and a plain
# heterogeneity prior, which is the SD prior of the model's random effects
# (BayesTools ignores the attribute on the heterogeneity of a model without a
# random-effect formula). 'argument' names the constructor argument that holds
# 'prior'.
.check_prior.random_multiply_by        <- function(prior, argument) {

  place <- .random_multiply_by_place(prior)
  if (is.null(place)) {
    return(invisible(TRUE))
  }
  stop(structure(
    class = c("RoBMA_prior_multiply_by", "RoBMA_prior_error", "error", "condition"),
    list(message = paste0(
      "The heterogeneity prior ", place, "'", argument, "' has a 'multiply_by' ",
      "attribute. RoBMA does not support 'multiply_by' on heterogeneity priors; ",
      "state the scale in the prior's parameters instead."
    ), call = NULL)
  ))
}

# Where the first 'multiply_by' attribute of a random-effect prior is, as the
# start of a phrase that ends with the argument name ("'sd' of block 'id' in
# "), "" for the prior itself, or NULL when there is none.
.random_multiply_by_place              <- function(prior) {

  if (!.is_prior_random(prior)) {
    return(.prior_multiply_by_part(prior))
  }

  places <- list(
    list(label = "'sd'",             prior = prior[["sd"]]),
    list(label = "'covariance$sd'",  prior = prior[["covariance"]][["sd"]]),
    list(label = "'covariance$cor'", prior = prior[["covariance"]][["cor"]])
  )
  for (block_name in names(prior[["blocks"]])) {
    block <- prior[["blocks"]][[block_name]]
    of_block <- paste0(" of block '", block_name, "'")
    places <- c(places, list(
      list(label = paste0("'sd'", of_block),             prior = block[["sd"]]),
      list(label = paste0("'covariance$sd'", of_block),  prior = block[["covariance"]][["sd"]]),
      list(label = paste0("'covariance$cor'", of_block), prior = block[["covariance"]][["cor"]])
    ))
    for (term in names(block[["terms"]])) {
      term_prior <- block[["terms"]][[term]]
      if (inherits(term_prior, "random_block")) {
        term_prior <- term_prior[["sd"]]
      }
      places <- c(places, list(list(
        label = paste0("'terms$", term, "'", of_block), prior = term_prior)))
    }
  }
  allocations <- prior[["allocation"]]
  if (inherits(allocations, "random_variance_allocation")) {
    allocations <- list(allocations)
  }
  for (allocation in allocations) {
    of_allocation <- paste0(" of variance allocation '", allocation[["name"]], "'")
    places <- c(places, list(
      list(label = paste0("'sd'", of_allocation),      prior = allocation[["sd"]]),
      list(label = paste0("'weights'", of_allocation), prior = allocation[["weights"]])
    ))
    for (gate in names(allocation[["inclusion"]])) {
      places <- c(places, list(list(
        label = paste0("'inclusion$", gate, "'", of_allocation),
        prior = allocation[["inclusion"]][[gate]])))
    }
  }

  for (place in places) {
    part <- .prior_multiply_by_part(place[["prior"]])
    if (!is.null(part)) {
      return(paste0(part, place[["label"]], " in "))
    }
  }
  # any other prior inside the object
  if (.has_multiply_by(unclass(prior))) {
    return("a prior in ")
  }

  NULL
}

# "" when 'prior' itself carries a 'multiply_by' attribute, "a component of "
# when a part of it does (a component of a mixture or spike-and-slab prior, its
# inclusion prior, or a part of an ordered prior), and NULL otherwise.
.prior_multiply_by_part                <- function(prior) {

  if (is.null(prior)) {
    return(NULL)
  }
  if (!is.null(attr(prior, "multiply_by", exact = TRUE))) {
    return("")
  }
  if (.has_multiply_by(prior)) {
    return("a component of ")
  }

  NULL
}

# Whether 'x', a list element of it, or the inclusion prior and ordered
# metadata that BayesTools keeps as attributes carry a 'multiply_by' attribute.
.has_multiply_by                       <- function(x) {

  if (!is.null(attr(x, "multiply_by", exact = TRUE))) {
    return(TRUE)
  }
  parts <- c(
    if (is.list(x)) unclass(x),
    list(attr(x, "inclusion_prior", exact = TRUE), attr(x, "ordered_metadata", exact = TRUE))
  )
  for (part in parts) {
    if (!is.null(part) && .has_multiply_by(part)) {
      return(TRUE)
    }
  }

  FALSE
}

.assign_prior.random_complete          <- function(prior, defaults) {

  if (.assign_prior.random_has_scale(prior)) {
    return(prior)
  }

  block_names <- union(names(defaults[["blocks"]]), names(prior[["blocks"]]))
  blocks <- stats::setNames(vector("list", length(block_names)), block_names)
  for (block_name in block_names) {
    default_block <- defaults[["blocks"]][[block_name]]
    prior_block   <- prior[["blocks"]][[block_name]]
    if (is.null(default_block)) {
      blocks[[block_name]] <- prior_block
      next
    }
    if (is.null(prior_block)) {
      blocks[[block_name]] <- default_block
      next
    }

    blocks[[block_name]] <- BayesTools::random_block(
      sd               = default_block[["sd"]],
      covariance       = if (!is.null(prior_block[["covariance"]])) {
        prior_block[["covariance"]]
      } else {
        default_block[["covariance"]]
      },
      monitor          = if (!is.null(prior_block[["monitor"]])) {
        prior_block[["monitor"]]
      } else {
        default_block[["monitor"]]
      },
      new_levels       = if (!is.null(prior_block[["new_levels"]])) {
        prior_block[["new_levels"]]
      } else {
        default_block[["new_levels"]]
      },
      terms            = default_block[["terms"]],
      contrasts        = if (!is.null(prior_block[["contrasts"]])) {
        prior_block[["contrasts"]]
      } else {
        default_block[["contrasts"]]
      },
      sd_source        = default_block[["sd_source"]],
      parameterization = if (!is.null(prior_block[["parameterization"]])) {
        prior_block[["parameterization"]]
      } else {
        default_block[["parameterization"]]
      }
    )
  }

  args <- c(
    blocks,
    list(
      sd               = defaults[["sd"]],
      covariance       = prior[["covariance"]],
      monitor          = prior[["monitor"]],
      new_levels       = prior[["new_levels"]],
      allocation       = defaults[["allocation"]],
      parameterization = prior[["parameterization"]]
    )
  )

  do.call(BayesTools::prior_random, args)
}

.assign_prior.random_scale_sources     <- function(data) {

  random_effects <- attr(data[["location"]], "random_effects")
  terms          <- random_effects[["terms"]]
  block_names    <- vapply(terms, `[[`, character(1), "block_name")
  components     <- unique(.assign_prior.random_component_labels(
    terms       = terms,
    block_names = block_names
  ))
  scale_specs    <- .data_scale_component_specs(data)

  if (length(scale_specs) == 1L &&
      identical(scale_specs[[1L]][["source"]], "tau")) {
    sources <- list(BayesTools::random_sd_source("tau", shape = "row", positive = TRUE))
    names(sources) <- components
    return(sources)
  }

  sources <- lapply(scale_specs, function(scale_spec) {
    BayesTools::random_sd_source(scale_spec[["source"]], shape = "row", positive = TRUE)
  })
  names(sources) <- vapply(scale_specs, function(scale_spec) {
    target <- scale_spec[["random_target"]]
    if (is.null(target) || length(target) != 1L || is.na(target) ||
        !nzchar(target)) {
      return(scale_spec[["name"]])
    }
    target
  }, character(1))

  sources
}

.assign_prior.random_preview_defaults <- function(data, sd) {

  if (!is.null(sd)) return(BayesTools::prior_random(sd = sd))
  sources <- .assign_prior.random_scale_sources(data)
  terms <- attr(data[["location"]], "random_effects")[["terms"]]
  blocks <- vapply(terms, `[[`, character(1), "block_name")
  components <- .assign_prior.random_component_labels(terms, blocks)
  block_priors <- lapply(seq_along(blocks), function(i) {
    key <- if (blocks[[i]] %in% names(sources)) blocks[[i]] else components[[i]]
    BayesTools::random_block(sd_source = sources[[key]])
  })
  names(block_priors) <- blocks
  do.call(BayesTools::prior_random, block_priors)
}

# The variables of each model term of a compiled random-effect term (none for
# the intercept), from the term's formula.
.random_term_model_term_variables <- function(term) {

  formula_terms <- stats::terms(term[["term_formula"]])
  factors       <- attr(formula_terms, "factors")
  variables     <- lapply(attr(formula_terms, "term.labels"), function(label) {
    rownames(factors)[factors[, label] > 0L]
  })
  if ("intercept" %in% term[["model_terms"]]) {
    variables <- c(list(character()), variables)
  }
  if (length(variables) != length(term[["model_terms"]])) {
    stop(
      "Random-effect term metadata of '", term[["block_name"]], "' do not ",
      "match its formula.",
      call. = FALSE
    )
  }

  return(variables)
}


.warn_inherited_independent_random_overspecification <- function(
    formula_design, prior_random) {

  blocks <- prior_random[["blocks"]]
  for (term in formula_design[["random_effects"]]) {
    if (!term[["structure"]] %in% c("id", "diag", "us")) {
      next
    }

    contrasts <- term[["contrasts"]]
    if (is.null(contrasts)) {
      next
    }
    contrasts <- unlist(contrasts, use.names = TRUE)
    block <- blocks[[term[["block_name"]]]]
    contrast_overrides <- if (is.null(block)) {
      character()
    } else {
      block[["contrasts"]]
    }
    inherited_independent <- names(contrasts)[
      contrasts == "contr.independent" &
        !names(contrasts) %in% names(contrast_overrides)
    ]
    if (length(inherited_independent) == 0L) {
      next
    }

    model_terms      <- term[["model_terms"]]
    model_terms_type <- term[["model_terms_type"]]
    affected_terms <- model_terms[
      model_terms_type == "factor" &
        vapply(.random_term_model_term_variables(term), function(variables) {
          any(variables %in% inherited_independent)
        }, logical(1))
    ]
    if (length(affected_terms) == 0L) {
      next
    }

    has_intercept <- "intercept" %in% model_terms
    term_positions <- match(affected_terms, model_terms)
    selected_assign <- term_positions - as.integer(has_intercept)
    if (has_intercept) {
      selected_assign <- c(0L, selected_assign)
    }
    selected <- term[["assign"]] %in% selected_assign
    affected_matrix <- term[["model_matrix"]][, selected, drop = FALSE]
    affected_rank <- qr(affected_matrix)[["rank"]]
    if (affected_rank == ncol(affected_matrix)) {
      next
    }

    remedy <- if (has_intercept) {
      paste0(
        "Suppress that block's intercept with '0 +' in 'random', ",
        "inherit independent coding for at most one factor term, "
      )
    } else {
      "Inherit independent coding for at most one factor term "
    }
    warning(
      "Random-effect block '", term[["block_name"]],
      "' is overspecified by inherited independent factor contrasts: ",
      "the affected design has ", ncol(affected_matrix),
      " columns but rank ", affected_rank, ". ",
      remedy,
      "or set identifiable block contrasts in 'prior_heterogeneity' with ",
      "'random_block(contrasts = ...)'.",
      call. = FALSE
    )
  }

  invisible(TRUE)
}

.validate_prior_random                 <- function(data, prior_location,
                                                   prior_random) {

  if (!.is_data_random(data)) {
    return(invisible(TRUE))
  }

  formula_design <- .compile_prior_random_formula_design(
    data           = data,
    prior_location = prior_location,
    prior_random   = prior_random
  )

  .warn_inherited_independent_random_overspecification(
    formula_design = formula_design,
    prior_random   = prior_random
  )
  .validate_prior_random_row_sources(
    data           = data,
    formula_design = formula_design
  )
  .validate_prior_random_scale_sources(
    data           = data,
    formula_design = formula_design
  )

  invisible(TRUE)
}

.compile_prior_random_formula_design   <- function(data, prior_location,
                                                   prior_random) {

  .formula_reference_zero_compile(data = data, BayesTools::JAGS_formula(
    formula       = .create_fit_formula_list(data = data, parameter = "location"),
    parameter     = "mu",
    data          = data[["location"]],
    prior_list    = prior_location,
    formula_scale = .data_standardize_continuous_predictors(data),
    prior_random  = prior_random
  ))[["formula_design"]]
}

.validate_prior_random_scale_sources   <- function(data, formula_design) {

  if (!.is_data_scale(data)) {
    return(invisible(TRUE))
  }

  random_effects <- attr(data[["location"]], "random_effects")
  terms          <- random_effects[["terms"]]
  block_names    <- vapply(terms, `[[`, character(1), "block_name")
  components     <- .assign_prior.random_component_labels(
    terms       = terms,
    block_names = block_names
  )
  component_by_block <- stats::setNames(components, block_names)
  expected_sources   <- .assign_prior.random_scale_source_names(data)

  # The source of a block is the one keyed by the block itself (a scale model
  # with a random target) and otherwise the one keyed by its component label.
  expected_by_block  <- lapply(stats::setNames(nm = names(component_by_block)), function(block) {
    if (block %in% names(expected_sources)) {
      return(expected_sources[[block]])
    }
    component <- component_by_block[[block]]
    if (component %in% names(expected_sources)) {
      return(expected_sources[[component]])
    }
    NULL
  })

  # a source expected by another block cannot be bound to this one
  for (term in formula_design[["random_effects"]]) {
    block <- term[["block_name"]]
    if (is.null(block) || !block %in% names(component_by_block)) {
      stop("Random-effect scale metadata contain an unknown block.", call. = FALSE)
    }
    source <- term[["sd_binding"]][["source"]]
    if (!inherits(source, "random_sd_source") ||
        identical(source[["name"]], expected_by_block[[block]])) {
      next
    }
    owners <- setdiff(names(expected_by_block)[vapply(
      expected_by_block, function(owner_source) {
        isTRUE(owner_source == source[["name"]])
      }, logical(1)
    )], block)
    if (length(owners) > 0L) {
      stop(structure(
        class = c("RoBMA_prior_scale_source_target", "RoBMA_prior_error",
                  "error", "condition"),
        list(message = paste0(
          "Row-shaped SD source '", source[["name"]], "' belongs to the ",
          "random block '", owners[[1L]], "' targeted by 'scale' but is ",
          "bound to the random block '", block, "' in ",
          "'prior_heterogeneity = BayesTools::prior_random(...)'. Bind it ",
          "to '", owners[[1L]], "'."
        ), call = NULL)
      ))
    }
  }

  for (term in formula_design[["random_effects"]]) {
    block     <- term[["block_name"]]
    component <- component_by_block[[block]]
    expected  <- expected_by_block[[block]]
    if (is.null(expected)) {
      next
    }
    if (!.validate_prior_random_scale_binding(term[["sd_binding"]], expected)) {
      stop(
        "'prior_heterogeneity = BayesTools::prior_random(...)' with 'scale' ",
        "must bind random component '", component, "' to row-shaped SD source ",
        "'", expected, "' via BayesTools::random_sd_source('", expected,
        "', shape = 'row').",
        call. = FALSE
      )
    }
  }

  invisible(TRUE)
}

.validate_prior_random_row_sources     <- function(data, formula_design) {

  expected_sources <- if (.is_data_scale(data)) {
    .assign_prior.random_scale_source_names(data)
  } else {
    character(0)
  }

  for (term in formula_design[["random_effects"]]) {
    binding <- term[["sd_binding"]]
    if (is.null(binding) || is.null(binding[["source"]])) {
      next
    }
    source <- binding[["source"]]
    if (!inherits(source, "random_sd_source") ||
        !identical(source[["shape"]], "row")) {
      next
    }
    if (source[["name"]] %in% expected_sources) {
      next
    }

    stop(
      "Row-shaped SD source '", source[["name"]],
      "' in 'prior_heterogeneity = BayesTools::prior_random(...)' ",
      "is available only for random components targeted by 'scale'.",
      call. = FALSE
    )
  }

  invisible(TRUE)
}

.assign_prior.random_scale_source_names <- function(data) {

  sources <- .assign_prior.random_scale_sources(data)
  vapply(sources, `[[`, character(1), "name")
}

# A user-specified binding to one of this model's exp(log-scale) row nodes
# inherits that producer's strict positivity. A user-supplied values function
# defines its own source and retains its own declaration.
.bind_positive_scale_sources <- function(prior, data) {

  producers <- .assign_prior.random_scale_source_names(data)
  bind <- function(record) {
    source <- record[["sd_source"]]
    if (inherits(source, "random_sd_source") && identical(source[["shape"]], "row") &&
        source[["name"]] %in% producers && is.null(source[["source"]][["values"]])) {
      record[["sd_source"]] <- BayesTools::random_sd_source(source[["source"]], positive = TRUE)
    }
    record
  }
  if (length(prior[["blocks"]])) prior[["blocks"]] <- lapply(prior[["blocks"]], bind)
  if (inherits(prior[["allocation"]], "random_variance_allocation")) {
    prior[["allocation"]] <- bind(prior[["allocation"]])
  } else if (length(prior[["allocation"]])) {
    prior[["allocation"]] <- lapply(prior[["allocation"]], bind)
  }
  prior
}

.validate_prior_random_scale_binding   <- function(binding, expected) {

  if (is.null(binding) || is.null(binding[["source"]])) {
    return(FALSE)
  }
  source <- binding[["source"]]

  inherits(source, "random_sd_source") &&
    identical(source[["name"]], expected) &&
    identical(source[["shape"]], "row") &&
    identical(source[["kind"]], "external") &&
    identical(source[["owned"]], FALSE)
}

.assign_prior.random_block_info        <- function(terms) {

  lapply(terms, function(term) {
    structure   <- .assign_prior.random_structure(term)
    n_columns   <- term[["n_columns"]]
    if (!is.numeric(n_columns) || length(n_columns) != 1L ||
        is.na(n_columns) || n_columns < 1L || n_columns %% 1 != 0) {
      stop(
        "Internal error: compiled random-effect term is missing its column count.",
        call. = FALSE
      )
    }
    homogeneous <- .assign_prior.random_homogeneous_sd(term, structure)
    # The SD components of the block are its SD leaves: a mean-difference or
    # orthonormal factor term is one exchangeable unit with one SD.
    n_components <- term[["sd_leaves"]][["n_leaves"]]
    if (!is.numeric(n_components) || length(n_components) != 1L ||
        is.na(n_components) || n_components < 1L || n_components > n_columns) {
      stop(
        "Internal error: compiled random-effect term is missing its SD components.",
        call. = FALSE
      )
    }

    list(
      block         = term[["block_name"]],
      structure     = structure,
      n_columns     = as.integer(n_columns),
      n_components  = as.integer(n_components),
      heterogeneous = !homogeneous && n_components > 1L
    )
  })
}

.assign_prior.random_structure         <- function(term) {

  structure <- term[["structure"]]
  if (!is.character(structure) || length(structure) != 1L ||
      is.na(structure) || !nzchar(structure)) {
    stop("Internal error: parsed random-effect term is missing structure.", call. = FALSE)
  }

  tolower(structure)
}

.assign_prior.random_homogeneous_sd    <- function(term, structure) {

  switch(
    structure,
    id   = TRUE,
    diag = identical(term[["hom"]], TRUE),
    cs   = TRUE,
    hcs  = FALSE,
    ar1  = TRUE,
    car  = TRUE,
    har  = FALSE,
    us   = FALSE,
    FALSE
  )
}

.assign_prior.random_block_args        <- function(block_info, sds = list(),
                                                   sd_sources = list()) {

  args <- list()
  for (info in block_info) {
    sd        <- sds[[info[["block"]]]]
    sd_source <- sd_sources[[info[["block"]]]]
    if (!is.null(sd) || !is.null(sd_source)) {
      args[[info[["block"]]]] <- BayesTools::random_block(
        sd        = sd,
        sd_source = sd_source
      )
    }
  }

  args
}

.assign_prior.random_allocation        <- function(terms, block_info, sd,
                                                   sd_sources = NULL,
                                                   inclusion = NULL,
                                                   allocation_name) {

  block_names   <- vapply(block_info, `[[`, character(1), "block")
  heterogeneous <- vapply(block_info, `[[`, logical(1), "heterogeneous")
  n_components  <- vapply(block_info, `[[`, integer(1), "n_components")
  groups        <- .assign_prior.random_component_groups(terms, block_names)
  allocate_name <- .assign_prior.random_allocation_names(
    block_names, groups, allocation_name
  )

  if (!is.null(inclusion)) {
    return(.assign_prior.random_gated_allocation(
      terms           = terms,
      block_info      = block_info,
      sd              = sd,
      sd_sources      = sd_sources,
      inclusion       = inclusion,
      allocation_name = allocation_name,
      allocate_name   = allocate_name
    ))
  }

  if (!is.null(sd_sources)) {
    return(.assign_prior.random_component_allocations(
      terms      = terms,
      block_info = block_info,
      sd_sources = sd_sources,
      sd         = sd,
      allocate_name = allocate_name
    ))
  }

  if (length(block_names) == 1L) {
    if (isTRUE(heterogeneous[[1L]])) {
      return(BayesTools::random_variance_allocation(
        name       = allocate_name(allocation_name),
        display_name = "",
        terms      = block_names,
        sd         = sd,
        weights    = .assign_prior.random_dirichlet(n_components[[1L]]),
        target     = "sd_component",
        scale      = "mean_variance"
      ))
    }
    return(NULL)
  }

  if (length(groups) == 1L) {
    group <- groups[[1L]]
    allocation_name <- allocate_name(allocation_name)
    allocation <- BayesTools::random_variance_allocation(
      name      = allocation_name,
      display_name = "",
      terms     = stats::setNames(group[["blocks"]], group[["child_labels"]]),
      component_names = group[["child_names"]],
      sd        = sd,
      weights   = .assign_prior.random_dirichlet(length(group[["blocks"]]))
    )
    allocations <- list(allocation)
    parent_for_block <- list()
    for (i in seq_along(group[["blocks"]])) {
      parent_for_block[[group[["blocks"]][[i]]]] <- list(
        allocation = allocation_name,
        component  = group[["child_labels"]][[i]]
      )
    }
    for (i in seq_along(block_names)) {
      if (!isTRUE(heterogeneous[[i]])) {
        next
      }
      parent <- parent_for_block[[block_names[[i]]]]
      allocations[[length(allocations) + 1L]] <- BayesTools::random_variance_allocation(
        name       = allocate_name(paste0(block_names[[i]], "_components")),
        display_name = group[["child_names"]][
          match(block_names[[i]], group[["blocks"]])
        ],
        terms      = block_names[[i]],
        parent     = BayesTools::allocation_ref(
          parent[["allocation"]],
          parent[["component"]]
        ),
        weights    = .assign_prior.random_dirichlet(n_components[[i]]),
        target     = "sd_component",
        scale      = "mean_variance"
      )
    }
    return(allocations)
  }

  root_terms <- .assign_prior.random_root_terms(groups, allocate_name)
  allocation_name <- allocate_name(allocation_name)
  root_allocation <- BayesTools::random_variance_allocation(
    name      = allocation_name,
    display_name = "",
    terms     = root_terms,
    component_names = vapply(groups, `[[`, character(1), "name"),
    sd        = sd,
    weights   = .assign_prior.random_dirichlet(length(root_terms))
  )
  allocations <- list(root_allocation)
  descendants <- list()
  for (group in groups) {
    group_descendants <- .assign_prior.random_group_descendants(
      group      = group,
      groups     = groups,
      block_info = block_info,
      allocate_name = allocate_name,
      parent     = BayesTools::allocation_ref(
        allocation_name,
        group[["label"]]
      )
    )
    descendants <- c(descendants, group_descendants)
  }
  descendant_targets <- vapply(descendants, `[[`, character(1), "target")
  component_descendants <- descendants[
    descendant_targets == "sd_component"
  ]
  component_blocks <- vapply(
    component_descendants,
    function(allocation) allocation[["terms"]][[1L]],
    character(1)
  )
  component_descendants <- component_descendants[
    order(match(component_blocks, block_names))
  ]
  allocations <- c(
    allocations,
    descendants[descendant_targets == "block"],
    component_descendants
  )

  allocations
}

.assign_prior.random_gated_allocation <- function(
    terms, block_info, sd, sd_sources = NULL, inclusion, allocation_name,
    allocate_name) {

  block_names   <- vapply(block_info, `[[`, character(1), "block")
  groups        <- .assign_prior.random_component_groups(terms, block_names)
  allocations   <- list()

  multi_block_names <- unlist(lapply(groups, function(group) {
    if (length(group[["blocks"]]) > 1L) group[["blocks"]] else character()
  }), use.names = FALSE)
  block_scale_sources <- intersect(
    setdiff(names(sd_sources), vapply(groups, `[[`, character(1), "label")),
    multi_block_names
  )
  if (length(block_scale_sources) > 0L) {
    stop(
      "Random-effect inclusion cannot be combined with a block-specific ",
      "'scale' target inside a multi-block random component. Supply the ",
      "random blocks as separately named entries in 'random'.",
      call. = FALSE
    )
  }

  if (is.null(sd_sources)) {
    allocation_name <- allocate_name(allocation_name)
    root_allocation <- BayesTools::random_variance_allocation(
      name            = allocation_name,
      display_name    = "",
      terms           = .assign_prior.random_root_terms(groups, allocate_name),
      component_names = vapply(groups, `[[`, character(1), "name"),
      sd              = sd,
      weights         = if (length(groups) > 1L) {
        .assign_prior.random_dirichlet(length(groups))
      } else {
        NULL
      },
      inclusion       = .assign_prior.random_group_inclusion(groups, inclusion)
    )
    allocations[[1L]] <- root_allocation
    for (group in groups) {
      descendants <- .assign_prior.random_group_descendants(
        group      = group,
        groups     = groups,
        block_info = block_info,
        allocate_name = allocate_name,
        parent     = BayesTools::allocation_ref(
          allocation_name,
          group[["label"]]
        )
      )
      allocations <- c(allocations, descendants)
    }
    return(unname(allocations))
  }

  for (group in groups) {
    source <- sd_sources[[group[["label"]]]]
    if (is.null(source) && length(group[["blocks"]]) == 1L) {
      source <- sd_sources[[group[["blocks"]][[1L]]]]
    }
    group_allocation_name <- allocate_name(.assign_prior.random_component_allocation_name(
      group  = group,
      groups = groups
    ))
    root_args <- list(
      name            = group_allocation_name,
      display_name    = if (length(groups) == 1L) "" else group[["name"]],
      terms           = if (length(group[["blocks"]]) == 1L) {
        stats::setNames(group[["blocks"]], group[["label"]])
      } else {
        stats::setNames(
          allocate_name(paste0(group[["label"]], "_gated"), allocation = FALSE),
          group[["label"]]
        )
      },
      component_names = group[["name"]],
      weights         = NULL,
      inclusion       = stats::setNames(list(inclusion), group[["label"]])
    )
    if (is.null(source)) {
      root_args[["sd"]] <- sd
    } else {
      root_args[["sd_source"]] <- source
    }
    allocations[[length(allocations) + 1L]] <- do.call(
      BayesTools::random_variance_allocation,
      root_args
    )
    descendants <- .assign_prior.random_group_descendants(
      group      = group,
      groups     = groups,
      block_info = block_info,
      allocate_name = allocate_name,
      parent     = BayesTools::allocation_ref(
        group_allocation_name,
        group[["label"]]
      )
    )
    allocations <- c(allocations, descendants)
  }

  unname(allocations)
}

.assign_prior.random_group_descendants <- function(
    group, groups, block_info, parent, allocate_name) {

  block_names   <- vapply(block_info, `[[`, character(1), "block")
  heterogeneous <- vapply(block_info, `[[`, logical(1), "heterogeneous")
  n_components  <- vapply(block_info, `[[`, integer(1), "n_components")
  allocations   <- list()
  parent_for_block <- stats::setNames(
    vector("list", length(group[["blocks"]])),
    group[["blocks"]]
  )

  if (length(group[["blocks"]]) > 1L) {
    split_name <- allocate_name(paste0(group[["label"]], "_split"))
    allocations[[1L]] <- BayesTools::random_variance_allocation(
      name            = split_name,
      display_name    = group[["name"]],
      terms           = stats::setNames(
        group[["blocks"]],
        group[["child_labels"]]
      ),
      component_names = group[["child_names"]],
      parent          = parent,
      weights         = .assign_prior.random_dirichlet(length(group[["blocks"]]))
    )
    for (i in seq_along(group[["blocks"]])) {
      parent_for_block[[group[["blocks"]][[i]]]] <- BayesTools::allocation_ref(
        split_name,
        group[["child_labels"]][[i]]
      )
    }
  } else {
    parent_for_block[[group[["blocks"]][[1L]]]] <- parent
  }

  for (block in group[["blocks"]]) {
    index <- match(block, block_names)
    if (!isTRUE(heterogeneous[[index]])) {
      next
    }
    allocations[[length(allocations) + 1L]] <- BayesTools::random_variance_allocation(
      name         = allocate_name(paste0(block, "_components")),
      display_name = .assign_prior.random_block_display_name(
        block  = block,
        groups = groups
      ),
      terms        = block,
      parent       = parent_for_block[[block]],
      weights      = .assign_prior.random_dirichlet(n_components[[index]]),
      target       = "sd_component",
      scale        = "mean_variance"
    )
  }

  allocations
}

.assign_prior.random_component_allocations <- function(terms, block_info,
                                                       sd_sources, sd,
                                                       allocate_name) {

  block_names   <- vapply(block_info, `[[`, character(1), "block")
  heterogeneous <- vapply(block_info, `[[`, logical(1), "heterogeneous")
  n_components  <- vapply(block_info, `[[`, integer(1), "n_components")
  groups        <- .assign_prior.random_component_groups(terms, block_names)
  allocations   <- list()

  for (group in groups) {
    source        <- sd_sources[[group[["label"]]]]
    block_sources <- sd_sources[group[["blocks"]]]
    has_block_sources <- is.null(source) &&
      any(!vapply(block_sources, is.null, logical(1)))

    if (has_block_sources) {
      for (block in group[["blocks"]]) {
        index <- match(block, block_names)
        if (!isTRUE(heterogeneous[[index]])) {
          next
        }
        block_source <- sd_sources[[block]]
        allocation_args <- list(
          name         = allocate_name(paste0(block, "_components")),
          display_name = .assign_prior.random_block_display_name(
            block  = block,
            groups = groups
          ),
          terms        = block,
          weights      = .assign_prior.random_dirichlet(n_components[[index]]),
          target       = "sd_component",
          scale        = "mean_variance"
        )
        if (is.null(block_source)) {
          allocation_args[["sd"]] <- sd
        } else {
          allocation_args[["sd_source"]] <- block_source
        }
        allocations[[length(allocations) + 1L]] <- do.call(
          BayesTools::random_variance_allocation,
          allocation_args
        )
      }
      next
    }

    if (length(group[["blocks"]]) > 1L) {
      allocation_name <- allocate_name(.assign_prior.random_component_allocation_name(
        group  = group,
        groups = groups
      ))
      allocation_args <- list(
        name            = allocation_name,
        display_name    = if (length(groups) == 1L) "" else group[["name"]],
        terms           = stats::setNames(group[["blocks"]], group[["child_labels"]]),
        component_names = group[["child_names"]],
        weights         = .assign_prior.random_dirichlet(length(group[["blocks"]]))
      )
      if (is.null(source)) {
        allocation_args[["sd"]] <- sd
      } else {
        allocation_args[["sd_source"]] <- source
      }
      allocations[[allocation_name]] <- do.call(
        BayesTools::random_variance_allocation,
        allocation_args
      )
      descendants <- list()
      parent_for_block <- stats::setNames(
        lapply(group[["child_labels"]], function(component) {
          BayesTools::allocation_ref(allocation_name, component)
        }),
        group[["blocks"]]
      )
      for (block in group[["blocks"]]) {
        index <- match(block, block_names)
        if (!isTRUE(heterogeneous[[index]])) {
          next
        }
        descendants[[length(descendants) + 1L]] <-
          BayesTools::random_variance_allocation(
            name         = allocate_name(paste0(block, "_components")),
            display_name = .assign_prior.random_block_display_name(
              block  = block,
              groups = groups
            ),
            terms        = block,
            parent       = parent_for_block[[block]],
            weights      = .assign_prior.random_dirichlet(n_components[[index]]),
            target       = "sd_component",
            scale        = "mean_variance"
          )
      }
      allocations <- c(allocations, descendants)
      next
    }

    block <- group[["blocks"]][[1L]]
    index <- match(block, block_names)
    if (isTRUE(heterogeneous[[index]])) {
      allocation_args <- list(
        name         = allocate_name(paste0(block, "_components")),
        display_name = if (length(groups) == 1L) "" else group[["name"]],
        terms        = block,
        weights      = .assign_prior.random_dirichlet(n_components[[index]]),
        target       = "sd_component",
        scale        = "mean_variance"
      )
      if (is.null(source)) {
        allocation_args[["sd"]] <- sd
      } else {
        allocation_args[["sd_source"]] <- source
      }
      allocations[[length(allocations) + 1L]] <- do.call(
        BayesTools::random_variance_allocation,
        allocation_args
      )
    }
  }

  if (length(allocations) == 0L) {
    return(NULL)
  }

  unname(allocations)
}

.assign_prior.random_component_allocation_name <- function(group, groups) {

  if (length(groups) == 1L) {
    return("heterogeneity")
  }

  group[["label"]]
}

.assign_prior.random_dirichlet         <- function(n) {

  BayesTools::prior("dirichlet", parameters = list(alpha = rep(1, n)))
}

.assign_prior.random_group_inclusion   <- function(groups, inclusion) {

  stats::setNames(
    rep(list(inclusion), length(groups)),
    vapply(groups, `[[`, character(1), "label")
  )
}

.assign_prior.random_component_groups  <- function(terms, block_names) {

  component_labels <- .assign_prior.random_component_labels(
    terms       = terms,
    block_names = block_names
  )
  child_labels <- vapply(seq_along(terms), function(i) {
    label <- terms[[i]][["component_child_label"]]
    if (is.null(label) || length(label) != 1L ||
        is.na(label) || !nzchar(label)) {
      return(block_names[[i]])
    }
    label
  }, character(1))
  component_names <- vapply(seq_along(terms), function(i) {
    name <- terms[[i]][["component"]]
    if (is.null(name) || length(name) != 1L || is.na(name) || !nzchar(name)) {
      return(component_labels[[i]])
    }
    name
  }, character(1))
  component_visible <- vapply(terms, function(term) {
    visible <- term[["component_visible"]]
    if (is.null(visible) || length(visible) != 1L || is.na(visible)) {
      return(TRUE)
    }
    isTRUE(visible)
  }, logical(1))
  child_names <- vapply(seq_along(terms), function(i) {
    name <- terms[[i]][["component_child_name"]]
    if (is.null(name) || length(name) != 1L || is.na(name) || !nzchar(name)) {
      return(child_labels[[i]])
    }
    name
  }, character(1))

  unique_components <- unique(component_labels)
  lapply(unique_components, function(component) {
    index <- which(component_labels == component)
    list(
      label        = component,
      name         = if (any(component_visible[index])) {
        component_names[index][[1L]]
      } else {
        ""
      },
      blocks       = block_names[index],
      child_labels = child_labels[index],
      child_names  = child_names[index]
    )
  })
}

.assign_prior.random_block_display_name <- function(block, groups) {

  for (group in groups) {
    index <- match(block, group[["blocks"]])
    if (is.na(index)) {
      next
    }
    if (length(group[["blocks"]]) == 1L) {
      return(group[["name"]])
    }
    return(group[["child_names"]][[index]])
  }

  block
}

.assign_prior.random_component_labels  <- function(terms, block_names) {

  vapply(seq_along(terms), function(i) {
    label <- terms[[i]][["component_label"]]
    if (is.null(label) || length(label) != 1L ||
        is.na(label) || !nzchar(label)) {
      return(block_names[[i]])
    }
    label
  }, character(1))
}

.assign_prior.random_allocation_names  <- function(block_names, groups, root) {

  group_labels <- vapply(groups, `[[`, character(1), "label")
  reserved <- unique(c(
    block_names, group_labels,
    unlist(lapply(groups, `[[`, "child_labels"), use.names = FALSE),
    root, paste0(group_labels, "_split"), paste0(group_labels, "_gated"),
    paste0(block_names, "_components")
  ))
  allocated <- character()
  generated <- character()

  function(preferred, allocation = TRUE) {

    # IDs collide only with other IDs. A consumed symbolic term is ambiguous
    # only when its value names an actual block; its public key stays intact.
    occupied <- if (allocation) allocated else block_names
    selected <- preferred
    if (selected %in% occupied) {
      suffix <- 1L
      repeat {
        selected <- paste0(preferred, "_", suffix)
        if (!selected %in% c(reserved, generated)) break
        suffix <- suffix + 1L
      }
    }
    if (allocation) allocated <<- c(allocated, selected)
    generated <<- unique(c(generated, selected))
    selected
  }
}

.assign_prior.random_root_terms        <- function(groups, allocate_name) {

  terms <- vapply(groups, function(group) {
    if (length(group[["blocks"]]) == 1L) {
      return(group[["blocks"]][[1L]])
    }
    allocate_name(group[["label"]], allocation = FALSE)
  }, character(1))
  stats::setNames(terms, vapply(groups, `[[`, character(1), "label"))
}

.assign_prior.baserate                 <- function(prior) {

  # use default settings if prior distribution is not specified
  if (missing(prior) || is.null(prior)) {
    prior <- BayesTools::prior_factor("beta", parameters = list("alpha" = 1, "beta" = 1), contrast = "independent")
    return(prior)
  }

  # check the user specified prior distribution
  prior <- .check_prior.simple_or_point(
    prior,
    prior_name = "prior_baserate"
  )

  prior <- .check_prior.restricted_01(
    prior,
    prior_name = "prior_baserate"
  )
  if (BayesTools::is.prior.point(prior) &&
      (mean(prior) <= 0 || mean(prior) >= 1)) {
    stop(
      "Point prior distribution for 'prior_baserate' must be strictly within (0, 1).",
      call. = FALSE
    )
  }

  # transform the prior into independent factor prior
  prior <- BayesTools::prior_factor(prior[["distribution"]], parameters = prior[["parameters"]], truncation = prior[["truncation"]], contrast = "independent")

  return(prior)
}
.assign_prior.lograte                  <- function(prior, data) {
  # the log-rate is unbounded, so use a proper pooled-rate-centered default
  # rather than an improper flat nuisance-parameter prior

  if (missing(prior) || is.null(prior)) {
    return(.get_default_lograte_prior(
      x1i = data[["outcome"]][["x1i"]],
      x2i = data[["outcome"]][["x2i"]],
      t1i = data[["outcome"]][["t1i"]],
      t2i = data[["outcome"]][["t2i"]])
    )
  }

  # check the user specified prior distribution
  prior <- .check_prior.simple_or_point(prior, prior_name = "prior_lograte")

  # transform the prior into independent factor prior
  prior <- BayesTools::prior_factor(prior[["distribution"]], parameters = prior[["parameters"]], truncation = prior[["truncation"]], contrast = "independent")

  return(prior)
}
.get_PEESE_UISD_ratio                  <- function(measure, data, prior_unit_information_sd) {

  UISD_SMD <- .get_unit_information_sd.known("SMD")
  if (missing(prior_unit_information_sd)) {
    UISD_measure <- .get_unit_information_sd(data = data, measure = measure)
  } else {
    UISD_measure <- prior_unit_information_sd
  }

  return(UISD_SMD / UISD_measure)
}
.assign_prior.bias                     <- function(prior, measure, data, prior_unit_information_sd, bias_type, steps,
                                                   weightfunction_model = BayesTools::selection_model()) {

  # assigns either a weight function or PET/PEESE model based on bias_type
  # there is no scaling of the publication bias priors based on rescale_priors
  # (only PEESE prior is rescaled to the match the UISD of the measure)

  if (bias_type == "selmodel") {

    # specify default settings / check the prior distribution
    if (missing(prior) || is.null(prior)) {
      if (missing(steps)) {
        steps <- c(0.025)
      }
      prior <- BayesTools::prior_weightfunction(
        "one-sided",
        steps   = steps,
        model   = weightfunction_model,
        weights = BayesTools::wf_cumulative(
          alpha = rep(RoBMA.get_option("default_bias_weightfunction.alpha"), length(steps) + 1)
        )
      )
    } else if (!.prior_is_selection_kernel(prior)) {
      stop(
        "'prior_bias' must be a `prior_weightfunction` or `prior_bias` object",
        call. = FALSE
      )
    } else if (.prior_has_phacking(prior)) {
      .selection_stop_phacking_deferred()
    }

    return(prior)
  }

  if (bias_type == "PET") {

    # specify default settings / check the prior distribution
    if (missing(prior) || is.null(prior)) {
      # PET prior is invariant to different effect size types
      prior <- BayesTools::prior_PET("cauchy", parameters = list("location" = 0, "scale" = RoBMA.get_option("default_bias_PET.scale")), truncation = list(0, Inf))
    } else if (!BayesTools::is.prior.PET(prior)) {
      stop("'prior_bias' must be a `prior_PET` object", call. = FALSE)
    }
    .check_prior.not_discrete(prior, "prior_bias")

    return(prior)
  }

  if (bias_type == "PEESE") {

    # specify default settings / check the prior distribution
    if (missing(prior) || is.null(prior)) {
      ### PEESE prior is inversely related to the specified effect size
      # for SMD we use Cauchy with scale 1
      # for other effect sizes, we re-scale by the corresponding UISD
      UISD_ratio <- .get_PEESE_UISD_ratio(
        measure = measure, data = data, prior_unit_information_sd = prior_unit_information_sd)
      prior <- BayesTools::prior_PEESE("cauchy", parameters = list("location" = 0, "scale" = RoBMA.get_option("default_bias_PEESE.scale") * UISD_ratio), truncation = list(0, Inf))
    } else if (!BayesTools::is.prior.PEESE(prior)) {
      stop("'prior_bias' must be a `prior_PEESE` object", call. = FALSE)
    }
    .check_prior.not_discrete(prior, "prior_bias")

    return(prior)
  }

  if (bias_type == "none") {
    # for simplified handling in RoBMA
    return(prior)
  }
}

### assign mixture prior distributions
.assign_prior.simple_mixture                   <- function(
    prior, prior_null, parameter, measure, data, prior_unit_information_sd,
    prior_informed_field, prior_informed_subfield, rescale_priors,
    components_only = FALSE, default_required = TRUE) {

  ### check the alternative prior input
  # prior can be either
  # - unspecified (set default as in brma)
  # - NULL/FALSE (omit prior distribution)
  # - single prior distribution
  # - list of prior distributions
  # each of these prior distributions needs to satisfy the same properties as in brma
  # if only a single distribution is specified, place it in a list for a simpler treatment
  default_alternative_weight <- 0
  if (missing(prior) && !default_required) {
    priors_alt <- list()
    default_alternative_weight <- 1
  } else if (missing(prior) || BayesTools::is.prior(prior)) {
    priors_alt <- list(.assign_prior.simple(
      prior = prior, parameter = parameter, measure = measure,
      data = data, prior_unit_information_sd = prior_unit_information_sd,
      prior_informed_field = prior_informed_field, prior_informed_subfield = prior_informed_subfield,
      rescale_priors = rescale_priors
    ))
  } else if (is.null(prior) || isFALSE(prior)) {
    priors_alt <- list()
  } else if (is.list(prior) && all(sapply(prior, BayesTools::is.prior))) {
    priors_alt <- prior
    for (i in seq_along(priors_alt)) {
      priors_alt[[i]] <- .assign_prior.simple(
        prior = priors_alt[[i]], parameter = parameter, measure = measure,
        data = data, prior_unit_information_sd = prior_unit_information_sd,
        prior_informed_field = prior_informed_field, prior_informed_subfield = prior_informed_subfield,
        rescale_priors = rescale_priors
      )
    }
  } else {
    stop(gettextf("The 'prior_%1$s' must be either prior distribution or a list of prior distributions.", parameter), call. = FALSE)
  }

  ### check the null prior input
  # prior can be either
  # - empty (set point prior as default)
  # - NULL/FALSE (omit prior distribution)
  # - single prior distribution
  # - list of prior distributions
  # each of these prior distributions needs to satisfy the same properties as in brma
  # if only a single distribution is specified, place it in a list for a simpler treatment
  if (missing(prior_null)) {
    priors_null <- list(BayesTools::prior("spike", parameters = list(0)))
  } else if (is.null(prior_null) || isFALSE(prior_null)) {
    priors_null <- list()
  } else if (BayesTools::is.prior(prior_null)) {
    priors_null <- list(.assign_prior.simple(
      prior = prior_null, parameter = parameter, measure = measure,
      data = data, prior_unit_information_sd = prior_unit_information_sd,
      prior_informed_field = prior_informed_field, prior_informed_subfield = prior_informed_subfield,
      rescale_priors = rescale_priors
    ))
  } else if (is.list(prior_null) && all(sapply(prior_null, BayesTools::is.prior))) {
    priors_null <- prior_null
    for (i in seq_along(priors_null)) {
      priors_null[[i]] <- .assign_prior.simple(
        prior = priors_null[[i]], parameter = parameter, measure = measure,
        data = data, prior_unit_information_sd = prior_unit_information_sd,
        prior_informed_field = prior_informed_field, prior_informed_subfield = prior_informed_subfield,
        rescale_priors = rescale_priors
      )
    }
  } else {
    stop(gettextf("The 'prior_%1$s_null' must be either prior distribution or a list of prior distributions.", parameter), call. = FALSE)
  }

  if (length(priors_null) + length(priors_alt) == 0 && default_alternative_weight == 0) {
    stop(gettextf("At least one prior distribution needs to be defined for '%1$s'.", parameter), call. = FALSE)
  }
  if (components_only) {
    return(list(alternative = priors_alt, null = priors_null,
      default_alternative_weight = default_alternative_weight))
  }

  ### specify the corresponding mixture prior
  prior <- BayesTools::prior_mixture(
    prior_list = c(priors_null, priors_alt),
    is_null    = c(rep(TRUE, length(priors_null)), rep(FALSE, length(priors_alt)))
  )

  return(prior)
}

.assign_prior.random_mixture_parts            <- function(prior = NULL,
                                                           default_slab,
                                                           components = NULL) {

  default_alternative_weight <- 0
  if (is.null(components)) {
    if (!BayesTools::is.prior.mixture(prior)) {
      stop("Internal error: random-effect model averaging requires a mixture prior.", call. = FALSE)
    }
    labels <- attr(prior, "components", exact = TRUE)
    weights <- attr(prior, "prior_weights", exact = TRUE)
  } else {
    default_alternative_weight <- components[["default_alternative_weight"]]
    prior <- c(components[["null"]], components[["alternative"]])
    labels <- c(rep("null", length(components[["null"]])), rep("alternative", length(components[["alternative"]])))
    weights <- vapply(prior, `[[`, numeric(1), "prior_weights")
  }
  if (!is.character(labels) || length(labels) != length(prior) ||
      !is.numeric(weights) || length(weights) != length(prior) ||
      anyNA(weights) || any(!is.finite(weights)) || any(weights <= 0)) {
    stop("Internal error: malformed heterogeneity mixture prior.", call. = FALSE)
  }

  is_null <- labels == "null"
  for (i in which(is_null)) {
    if (!BayesTools::is.prior.point(prior[[i]]) || mean(prior[[i]]) != 0) {
      stop(
        "Every 'prior_heterogeneity_null' component for multivariate ",
        "random-component model averaging must be a point prior at exactly zero.",
        call. = FALSE
      )
    }
  }
  for (i in which(!is_null)) {
    if (BayesTools::is.prior.point(prior[[i]]) && mean(prior[[i]]) == 0) {
      stop(
        "A point prior at zero belongs in 'prior_heterogeneity_null', not ",
        "'prior_heterogeneity', for multivariate random-component model averaging.",
        call. = FALSE
      )
    }
  }

  prior_inclusion <- (sum(weights[!is_null]) + default_alternative_weight) /
    (sum(weights) + default_alternative_weight)
  alternatives    <- prior[!is_null]
  attributes(alternatives) <- NULL
  slab <- if (length(alternatives) == 0L) {
    default_slab
  } else if (length(alternatives) == 1L) {
    alternatives[[1L]]
  } else {
    BayesTools::prior_mixture(
      prior_list = alternatives,
      components = rep("alternative", length(alternatives))
    )
  }

  list(
    slab      = slab,
    inclusion = BayesTools::prior(
      "spike",
      parameters = list(location = prior_inclusion)
    )
  )
}


.assign_prior.random_model_average            <- function(
    data, prior_location, slab, inclusion, prior_override = NULL) {

  if (!is.null(prior_override) &&
      .assign_prior.random_has_scale(prior_override)) {
    stop(
      "Multivariate model averaging cannot add component gates to a ",
      "user-supplied random-effect ",
      "scale architecture. Supply correlation, contrast, monitoring, or ",
      "parameterization overrides without 'sd', 'sd_source', term-specific ",
      "SDs, or 'allocation'.",
      call. = FALSE
    )
  }

  preview_defaults <- .assign_prior.random_preview_defaults(data, slab)
  preview_prior <- if (is.null(prior_override)) {
    preview_defaults
  } else {
    .assign_prior.random_complete(
      prior    = prior_override,
      defaults = preview_defaults
    )
  }
  formula_design <- .compile_prior_random_formula_design(
    data           = data,
    prior_location = prior_location,
    prior_random   = preview_prior
  )
  defaults <- .assign_prior.random(
    prior          = slab,
    formula_design = formula_design,
    sd_sources     = if (.is_data_scale(data)) {
      .assign_prior.random_scale_sources(data)
    } else {
      NULL
    },
    inclusion      = inclusion
  )
  prior_random <- if (is.null(prior_override)) {
    defaults
  } else {
    .assign_prior.random_complete(
      prior    = prior_override,
      defaults = defaults
    )
  }
  .validate_prior_random(
    data           = data,
    prior_location = prior_location,
    prior_random   = prior_random
  )

  prior_random
}
.default_prior.bias_alt                         <- function(model_type, measure, data, prior_unit_information_sd,
                                                           weightfunction_model = BayesTools::selection_model()) {

  if (model_type == "2w") {
    return(list(
      BayesTools::prior_weightfunction("two-sided", c(0.05),       BayesTools::wf_cumulative(c(1, 1)),    model = weightfunction_model, prior_weights = 1/2),
      BayesTools::prior_weightfunction("two-sided", c(0.05, 0.10), BayesTools::wf_cumulative(c(1, 1, 1)), model = weightfunction_model, prior_weights = 1/2)
    ))
  }

  if (model_type == "6w") {
    return(list(
      BayesTools::prior_weightfunction("two-sided", c(0.05),             BayesTools::wf_cumulative(c(1, 1)),       model = weightfunction_model, prior_weights = 1/6),
      BayesTools::prior_weightfunction("two-sided", c(0.05, 0.10),       BayesTools::wf_cumulative(c(1, 1, 1)),    model = weightfunction_model, prior_weights = 1/6),
      BayesTools::prior_weightfunction("one-sided", c(0.05),             BayesTools::wf_cumulative(c(1, 1)),       model = weightfunction_model, prior_weights = 1/6),
      BayesTools::prior_weightfunction("one-sided", c(0.025, 0.05),      BayesTools::wf_cumulative(c(1, 1, 1)),    model = weightfunction_model, prior_weights = 1/6),
      BayesTools::prior_weightfunction("one-sided", c(0.05, 0.5),        BayesTools::wf_cumulative(c(1, 1, 1)),    model = weightfunction_model, prior_weights = 1/6),
      BayesTools::prior_weightfunction("one-sided", c(0.025, 0.05, 0.5), BayesTools::wf_cumulative(c(1, 1, 1, 1)), model = weightfunction_model, prior_weights = 1/6)
    ))
  }

  UISD_ratio <- .get_PEESE_UISD_ratio(
    measure = measure, data = data, prior_unit_information_sd = prior_unit_information_sd)

  if (model_type == "PP") {
    return(list(
      BayesTools::prior_PET(distribution = "Cauchy",   parameters = list(0, RoBMA.get_option("default_bias_PET.scale")),                truncation = list(0, Inf), prior_weights = 1/2),
      BayesTools::prior_PEESE(distribution = "Cauchy", parameters = list(0, RoBMA.get_option("default_bias_PEESE.scale") * UISD_ratio), truncation = list(0, Inf), prior_weights = 1/2)
    ))
  }

  return(list(
    BayesTools::prior_weightfunction("two-sided", c(0.05),             BayesTools::wf_cumulative(c(1, 1)),       model = weightfunction_model, prior_weights = 1/12),
    BayesTools::prior_weightfunction("two-sided", c(0.05, 0.10),       BayesTools::wf_cumulative(c(1, 1, 1)),    model = weightfunction_model, prior_weights = 1/12),
    BayesTools::prior_weightfunction("one-sided", c(0.05),             BayesTools::wf_cumulative(c(1, 1)),       model = weightfunction_model, prior_weights = 1/12),
    BayesTools::prior_weightfunction("one-sided", c(0.025, 0.05),      BayesTools::wf_cumulative(c(1, 1, 1)),    model = weightfunction_model, prior_weights = 1/12),
    BayesTools::prior_weightfunction("one-sided", c(0.05, 0.5),        BayesTools::wf_cumulative(c(1, 1, 1)),    model = weightfunction_model, prior_weights = 1/12),
    BayesTools::prior_weightfunction("one-sided", c(0.025, 0.05, 0.5), BayesTools::wf_cumulative(c(1, 1, 1, 1)), model = weightfunction_model, prior_weights = 1/12),
    BayesTools::prior_PET(distribution = "Cauchy",   parameters = list(0, RoBMA.get_option("default_bias_PET.scale")),                truncation = list(0, Inf), prior_weights = 1/4),
    BayesTools::prior_PEESE(distribution = "Cauchy", parameters = list(0, RoBMA.get_option("default_bias_PEESE.scale") * UISD_ratio), truncation = list(0, Inf), prior_weights = 1/4)
  ))
}
.assign_prior.bias_mixture                     <- function(
    prior, prior_null, measure, data, prior_unit_information_sd, model_type,
    weightfunction_model = BayesTools::selection_model()) {

  ### use precanned publication bias adjustment models
  # if neither `prior` or `prior_null` input is specified use the `model_type`
  # there is no scaling of the publication bias priors based on rescale_priors
  # (only PEESE prior is rescaled to the match the UISD of the measure)

  if (missing(prior) && missing(prior_null)) {
    priors_null <- list(BayesTools::prior_none(prior_weights = 1))
    priors_alt  <- .default_prior.bias_alt(
      model_type = model_type, measure = measure, data = data,
      prior_unit_information_sd = prior_unit_information_sd,
      weightfunction_model = weightfunction_model)
    prior <- BayesTools::prior_mixture(
      prior_list = c(priors_null, priors_alt),
      is_null    = c(TRUE, rep(FALSE, length(priors_alt)))
    )

    return(prior)
  }


  ### use the user specified prior distributions if specified

  ### check the alternative prior input
  # prior can be either
  # - unspecified (set alternative part of PSMA)
  # - NULL/FALSE (omit prior distribution)
  # - single prior distribution
  # - list of prior distributions
  # each of these prior distributions needs to satisfy the same properties as in brma
  # if only a single distribution is specified, place it in a list for a simpler treatment
  if (missing(prior)) {
    priors_alt <- .default_prior.bias_alt(
      model_type = model_type, measure = measure, data = data,
      prior_unit_information_sd = prior_unit_information_sd,
      weightfunction_model = weightfunction_model)
  } else if (is.null(prior) || isFALSE(prior)) {
    priors_alt <- list()
  } else if (BayesTools::is.prior(prior)) {
    priors_alt <- list(.assign_prior.bias(
      prior = prior, measure = measure, data = data,
      prior_unit_information_sd = prior_unit_information_sd, bias_type = .get_prior_bias_type(prior)))
  } else if (is.list(prior) && all(sapply(prior, BayesTools::is.prior))) {
    priors_alt <- prior
    for (i in seq_along(priors_alt)) {
      priors_alt[[i]] <- .assign_prior.bias(
        prior = priors_alt[[i]], measure = measure, data = data,
        prior_unit_information_sd = prior_unit_information_sd, bias_type = .get_prior_bias_type(priors_alt[[i]]))
    }
  } else {
    stop("The 'prior_bias' must be either prior distribution or a list of prior distributions.", call. = FALSE)
  }

  ### check the null prior input
  # prior can be either
  # - empty (set point prior as default)
  # - NULL/FALSE (omit prior distribution)
  # - single prior distribution
  # - list of prior distributions
  # each of these prior distributions needs to satisfy the same properties as in brma
  # if only a single distribution is specified, place it in a list for a simpler treatment
  if (missing(prior_null)) {
    priors_null <- list(BayesTools::prior_none(prior_weights = 1))
  } else if (is.null(prior_null) || isFALSE(prior_null)) {
    priors_null <- list()
  } else if (BayesTools::is.prior(prior_null)) {
    priors_null <- list(.assign_prior.bias(
      prior = prior_null, measure = measure, data = data,
      prior_unit_information_sd = prior_unit_information_sd, bias_type = .get_prior_bias_type(prior_null)))
  } else if (is.list(prior_null) && all(sapply(prior_null, BayesTools::is.prior))) {
    priors_null <- prior_null
    for (i in seq_along(priors_null)) {
      priors_null[[i]] <- .assign_prior.bias(
        prior = priors_null[[i]], measure = measure, data = data,
        prior_unit_information_sd = prior_unit_information_sd, bias_type = .get_prior_bias_type(priors_null[[i]]))
    }
  } else {
    stop("The 'prior_bias_null' must be either prior distribution or a list of prior distributions.", call. = FALSE)
  }

  if (length(priors_null) + length(priors_alt) == 0) {
    stop("At least one prior distribution needs to be defined for 'bias'.", call. = FALSE)
  }

  if (length(priors_alt) == 0 &&
      length(priors_null) == 1 &&
      BayesTools::is.prior.none(priors_null[[1]])) {
    return(priors_null[[1]])
  }

  ### specify the corresponding mixture prior
  prior <- BayesTools::prior_mixture(
    prior_list = c(priors_null, priors_alt),
    is_null    = c(rep(TRUE, length(priors_null)), rep(FALSE, length(priors_alt)))
  )

  return(prior)
}
