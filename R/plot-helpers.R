.check_and_select_plot_parameter <- function(parameter, parameter_mods,
                                             parameter_scale, object,
                                             component = "auto",
                                             allow_factor_cells = TRUE) {

  component           <- .parameter_component_normalize(component)
  has_parameter       <- !missing(parameter)       && !is.null(parameter)
  has_parameter_mods  <- !missing(parameter_mods)  && !is.null(parameter_mods)
  has_parameter_scale <- !missing(parameter_scale) && !is.null(parameter_scale)

  n_specified <- sum(c(has_parameter, has_parameter_mods, has_parameter_scale))
  if (n_specified > 1) {
    stop("Only one of 'parameter', 'parameter_mods', or 'parameter_scale' can be specified.", call. = FALSE)
  }

  if (has_parameter_mods) {
    .parameter_component_check_compatible(component, "mods", "parameter_mods")
    return(.brma_parameter_select_entry(
      object    = object,
      parameter = parameter_mods,
      component = "mods",
      argument  = "parameter_mods",
      allow_factor_cells = allow_factor_cells,
      context   = "plot"
    ))
  }

  if (has_parameter_scale) {
    .parameter_component_check_compatible(component, "scale", "parameter_scale")
    return(.brma_parameter_select_entry(
      object    = object,
      parameter = parameter_scale,
      component = "scale",
      argument  = "parameter_scale",
      allow_factor_cells = allow_factor_cells,
      context   = "plot"
    ))
  }

  if (!has_parameter) {
    if (identical(component, "auto") &&
        (.is_mods(object) || .is_random(object))) {
      component <- "mods"
    }
    parameter <- .brma_parameter_default(component, object)
  }

  return(.brma_parameter_select_entry(
    object    = object,
    parameter = parameter,
    component = component,
    argument  = "parameter",
    allow_factor_cells = allow_factor_cells,
    context   = "plot"
  ))
}

.component_values <- function(allow_auto = FALSE, allow_all = FALSE,
                              allow_outcome = FALSE, allow_bias = FALSE,
                              allow_random = FALSE) {

  values <- c("mods", "location", "scale")
  if (allow_outcome) {
    values <- c("outcome", values)
  }
  if (allow_bias) {
    values <- c(values, "bias")
  }
  if (allow_random) {
    values <- c(values, "random")
  }
  if (allow_all) {
    values <- c(values, "all")
  }
  if (allow_auto) {
    values <- c("auto", values)
  }

  return(values)
}

.component_normalize <- function(component, argument = "component",
                                 allow_auto = FALSE, allow_all = FALSE,
                                 allow_outcome = FALSE, allow_bias = FALSE,
                                 allow_random = FALSE,
                                 null = "auto",
                                 location_value = c("mods", "location")) {

  location_value <- match.arg(location_value)
  if (is.null(component)) {
    component <- null
  }

  BayesTools::check_char(component, argument, check_length = 1, allow_NA = FALSE)
  component <- match.arg(
    component,
    .component_values(
      allow_auto    = allow_auto,
      allow_all     = allow_all,
      allow_outcome = allow_outcome,
      allow_bias    = allow_bias,
      allow_random  = allow_random
    )
  )

  if (component %in% c("mods", "location")) {
    return(location_value)
  }

  return(component)
}

.parameter_component_normalize <- function(component) {

  .component_normalize(
    component      = component,
    allow_auto     = TRUE,
    allow_bias     = TRUE,
    allow_random   = TRUE,
    location_value = "mods"
  )
}

.fitted_component_normalize <- function(component) {

  .component_normalize(
    component      = component,
    allow_all      = TRUE,
    null           = "location",
    location_value = "location"
  )
}

.parameter_component_check_compatible <- function(component, selected_component,
                                                  argument, class = NULL) {

  if (!identical(component, "auto") &&
      !identical(component, selected_component)) {
    .stop_component_mismatch(
      paste0(
        "The '", argument, "' argument selects component = '",
        selected_component, "' but 'component' was set to '", component, "'."
      ),
      class = class
    )
  }

  return(invisible(TRUE))
}


# A selection whose component differs from the requested 'component': the
# error of class "RoBMA_component_mismatch" at every entry point (plot(),
# the prior functions, hypothesis()); 'class' prefixes the classes of the
# entry point (hypothesis() adds "RoBMA_hypothesis_statement").
.stop_component_mismatch <- function(message, class = NULL) {

  stop(structure(
    class = c(class, "RoBMA_component_mismatch", "error", "condition"),
    list(message = message, call = NULL)
  ))
}
.brma_parameter_default <- function(component, object) {

  if (identical(component, "mods")) {
    if (.is_mods(object) || .is_random(object)) {
      return(.brma_parameter_default_formula(object, "mods"))
    }
    return("mu")
  }
  if (identical(component, "scale")) {
    if (.is_scale(object)) {
      scale_specs <- .data_scale_component_specs(object[["data"]])
      if (length(scale_specs) > 1L) {
        stop(
          "Specify 'parameter' when component = 'scale' for component-specific scale models.",
          call. = FALSE
        )
      }
      return(.brma_parameter_default_formula(object, "scale"))
    }
    if (!is.null(object[["priors"]][["outcome"]][["tau"]])) {
      return("tau")
    }
    stop("The object does not contain scale priors.", call. = FALSE)
  }
  if (identical(component, "bias")) {
    stop("Specify 'parameter' when component = 'bias'.", call. = FALSE)
  }
  if (identical(component, "random")) {
    stop("Specify 'parameter' when component = 'random'.", call. = FALSE)
  }

  if (.is_mods(object) || .is_random(object)) {
    return(.brma_parameter_default_formula(object, "mods"))
  }

  return("mu")
}

.brma_parameter_default_formula <- function(object, component) {

  catalog <- .brma_parameter_catalog(object)
  rows    <- catalog[catalog[["component"]] == component, , drop = FALSE]
  if (any(rows[["alias"]] == "intercept")) {
    return("intercept")
  }

  parameters <- unique(rows[["parameter"]])
  if (length(parameters) == 1L) {
    return(parameters)
  }

  stop(
    "Specify 'parameter' when component = '", component,
    "' because the fitted formula has no intercept.",
    call. = FALSE
  )
}

.brma_parameter_select_entry <- function(object, parameter,
                                         component = "auto",
                                         argument = "parameter",
                                         allow_factor_cells = FALSE,
                                         context = NULL) {

  component <- .parameter_component_normalize(component)
  BayesTools::check_char(parameter, argument, check_length = 1, allow_NA = FALSE)

  if (is.null(object[["fit"]])) {
    catalog <- .brma_parameter_catalog_unfitted(object)
    matches <- catalog[catalog[["alias"]] == parameter, , drop = FALSE]
    if (!identical(component, "auto")) {
      matches <- matches[matches[["component"]] == component, , drop = FALSE]
    }
    if (nrow(matches) == 0L) {
      release <- .brma_parameter_release_message(
        object, parameter, argument, component, context
      )
      if (!is.null(release)) stop(release, call. = FALSE)
      stop(
        "The specified ", argument, " '", parameter, "' is not available. ",
        "Available quantities are: ",
        .brma_parameter_available(catalog, component), ".",
        if (.has_print_prior_random(object)) paste0(
          " The random-effect priors of the object are printed by ",
          "print_prior(object, parameter = \"random\")."
        ),
        call. = FALSE
      )
    }
    selected <- unique(matches[["parameter"]])
    if (length(selected) == 1L) {
      return(as.list(matches[1L, , drop = FALSE]))
    }
    release <- .brma_parameter_release_message(
      object, parameter, argument, component, context, ambiguous = TRUE
    )
    if (!is.null(release)) stop(release, call. = FALSE)
    quantities <- unique(paste0(
      "'", matches[["parameter"]], "' (", matches[["component"]], ")"
    ))
    stop(
      "Parameter '", parameter, "' is ambiguous across quantities: ",
      paste(quantities, collapse = ", "),
      ". Set 'component' or use the full parameter name.",
      call. = FALSE
    )
  }

  metadata <- .brma_parameter_catalog_metadata(object)
  selection <- .brma_parameter_release_wording(
    object = object, parameter = parameter, argument = argument,
    component = component, context = context,
    tryCatch(
      BayesTools::parameter_catalog_resolve(
        catalog   = metadata[["catalog"]],
        alias     = parameter,
        component = if (identical(component, "auto")) NULL else component,
        simplify_names = TRUE
      ),
      BayesTools_parameter_not_found = function(error) {
        if (identical(component, "auto")) stop(error)
        parents <- metadata[["entries"]]
        parents <- parents[parents[["component"]] == component, , drop = FALSE]
        allowed <- unique(c(parents[["quantity_id"]],
          unlist(parents[["member_quantity_ids"]], use.names = FALSE)))
        catalog <- metadata[["catalog"]]
        quantities <- catalog[["quantities"]]
        aliases <- catalog[["aliases"]]
        candidates <- unique(c(
          quantities[["quantity_id"]][quantities[["canonical_name"]] == parameter],
          aliases[["quantity_id"]][aliases[["alias"]] == parameter]
        ))
        candidates <- intersect(candidates, allowed)
        if (length(candidates) != 1L) stop(error)
        quantity <- quantities[quantities[["quantity_id"]] == candidates, , drop = FALSE]
        BayesTools::parameter_catalog_resolve(catalog,
          alias = quantity[["canonical_name"]], namespace = quantity[["namespace"]],
          component = quantity[["component"]], simplify_names = TRUE)
      },
      BayesTools_parameter_ambiguous = function(error) {
        ambiguity <- .brma_parameter_catalog_group_ambiguity(
          entries      = metadata[["entries"]],
          quantity_ids = error[["candidates"]][["quantity_id"]],
          component    = component
        )
        if (!is.null(ambiguity[["component"]])) {
          return(BayesTools::parameter_catalog_resolve(
            catalog   = metadata[["catalog"]],
            alias     = parameter,
            component = ambiguity[["component"]],
            simplify_names = TRUE
          ))
        }
        stop(error)
      }
    )
  )
  entry <- metadata[["entries"]][
    metadata[["entries"]][["quantity_id"]] == selection[["quantity_id"]],
    ,
    drop = FALSE
  ]
  if (nrow(entry) == 0L) {
    parent <- .brma_parameter_catalog_entries_for_quantities(
      metadata[["entries"]], selection[["quantity_id"]]
    )
    if (nrow(parent) == 1L &&
        identical(parent[["role"]], "formula_coefficient_group")) {
      if (!allow_factor_cells) {
        stop("Individual factor-cell selection is unavailable for this method. ",
          "Use 'parameter = \"", parent[["term"]], "\"' to select the whole factor term.",
          call. = FALSE)
      }
      out <- as.list(parent[1L, setdiff(names(parent), "aliases"), drop = FALSE])
      quantity <- selection[["quantities"]]
      out[["parent_parameter"]] <- out[["parameter"]]
      out[["parameter"]] <- quantity[["canonical_name"]]
      for (field in c("quantity_id", "role", "status", "fixed_value")) {
        out[[field]] <- quantity[[field]]
      }
      out[["selection"]] <- selection
      return(out)
    }
  }
  if (nrow(entry) != 1L) {
    # A parameter catalog without RoBMA entries is metadata of an older build.
    if (NROW(metadata[["entries"]]) == 0L) {
      .stop_refit_required(
        "Resolved parameter metadata are unavailable. Refit the model with the ",
        "current RoBMA/BayesTools build."
      )
    }
    if (nrow(entry) > 1L) {
      stop("Internal error: several RoBMA parameters cover the catalog ",
           "quantity '", parameter, "'.", call. = FALSE)
    }
    .brma_stop_uncovered_quantity(
      object       = object,
      metadata     = metadata,
      quantity_ids = selection[["quantity_id"]],
      symbol       = parameter,
      argument     = argument,
      hypothesis   = FALSE
    )
  }
  out <- as.list(entry[1L, setdiff(names(entry), "aliases"), drop = FALSE])
  out[["selection"]] <- selection
  return(out)
}

# Re-signal the catalog errors of a plot(), plot_prior(), or print_prior()
# lookup with the wording of the 4.0.0 release. The classes of the catalog
# conditions are kept, so that handlers keyed on them continue to work.
.brma_parameter_release_wording <- function(expr, object, parameter, argument,
                                            component, context) {

  tryCatch(
    expr,
    BayesTools_parameter_not_found = function(error) {
      message <- .brma_parameter_release_message(
        object, parameter, argument, component, context
      )
      if (!is.null(message)) {
        error[["message"]] <- message
        error[["call"]]    <- NULL
      }
      stop(error)
    },
    BayesTools_parameter_ambiguous = function(error) {
      message <- .brma_parameter_release_message(
        object, parameter, argument, component, context, ambiguous = TRUE
      )
      if (!is.null(message)) {
        error[["message"]] <- message
        error[["call"]]    <- NULL
      }
      stop(error)
    }
  )
}

# The 4.0.0 wording of a parameter lookup that fails, or NULL to keep the
# message of the catalog (selections that did not exist at the release: the
# 'component' argument, the hidden auxiliary priors, and the ambiguity of a
# term of a fitted object; objects of a class without a 4.0.0 counterpart, such
# as the multivariate models, whose location prior is not in the layout that
# the wording lists; and a lookup with nothing to list). plot() describes a
# fitted object by its fitted structure, the prior functions (and any unfitted
# object) by the stored priors.
.brma_parameter_release_message <- function(object, parameter, argument,
                                            component, context,
                                            ambiguous = FALSE) {

  if (is.null(context) || inherits(object, "brma.mv") || .is_random(object)) {
    return(NULL)
  }

  priors   <- object[["priors"]]
  from_fit <- !is.null(object[["fit"]]) && identical(context, "plot")

  if (argument %in% c("parameter_mods", "parameter_scale")) {
    is_mods <- identical(argument, "parameter_mods")
    if (from_fit) {
      if (!(if (is_mods) .is_mods(object) else .is_scale(object))) {
        return(paste0(
          "The '", argument, "' argument can only be used for ",
          if (is_mods) "models with moderators." else "location-scale models."
        ))
      }
      terms <- .fitted_formula_terms(
        object, if (is_mods) "mu" else "log_tau",
        include_intercept = TRUE, display = TRUE
      )
    } else {
      stored <- if (is_mods) priors[["mods"]] else priors[["scale"]]
      if (is.null(stored)) {
        return(paste0(
          "The '", argument, "' argument can only be used when the object ",
          "contains the corresponding priors."
        ))
      }
      terms <- .plot_prior_term_names(stored)
    }
    return(sprintf(
      "The specified '%s' term '%s' is not available. Available terms are: %s.",
      argument, parameter, paste0("'", terms, "'", collapse = ", ")
    ))
  }

  if (!identical(component, "auto")) {
    return(NULL)
  }

  if (from_fit) {
    if (ambiguous) {
      return(NULL)
    }
    if (parameter == "rho") {
      return("The 'rho' parameter is only available for multilevel models.")
    }
    if (parameter == "PET") {
      return("The 'PET' parameter is only available for PET models.")
    }
    if (parameter == "PEESE") {
      return("The 'PEESE' parameter is only available for PEESE models.")
    }
    if (parameter %in% c("omega", "weightfunction")) {
      return("The 'omega'/'weightfunction' parameter is only available for selection models.")
    }
    valid <- c("'mu'", "'tau'")
    if (.is_multilevel(object))     valid <- c(valid, "'rho'")
    if (.is_PET(object))            valid <- c(valid, "'PET'")
    if (.is_PEESE(object))          valid <- c(valid, "'PEESE'")
    if (.is_weightfunction(object)) valid <- c(valid, "'omega'/'weightfunction'")
    return(sprintf(
      "Unknown parameter '%s'. Valid base parameters are: %s.",
      parameter, paste(valid, collapse = ", ")
    ))
  }

  parameter <- switch(
    parameter,
    "effect"         = "mu",
    "heterogeneity"  = "tau",
    "weightfunction" = "omega",
    parameter
  )
  outcome <- priors[["outcome"]]
  if (parameter %in% .plot_prior_auxiliary_outcome_priors() &&
      !is.null(outcome[[parameter]])) {
    return(NULL)
  }

  if (ambiguous) {
    if (!(parameter %in% names(priors[["mods"]]) &&
          parameter %in% .plot_prior_term_names(priors[["scale"]]))) {
      return(NULL)
    }
    return(sprintf(paste0(
      "The term '%s' is available in both moderator and scale priors. ",
      "Use 'parameter_mods' or 'parameter_scale'."
    ), parameter))
  }

  if (parameter %in% c("omega", "PET", "PEESE", "bias") &&
      !is.null(outcome[["bias"]])) {
    return(sprintf(
      "The publication-bias prior does not contain a '%s' component.", parameter
    ))
  }

  available <- setdiff(names(outcome), .plot_prior_auxiliary_outcome_priors())
  if (!is.null(outcome[["bias"]])) {
    available <- unique(c(available, "omega", "PET", "PEESE"))
  }
  if (!is.null(priors[["mods"]])) {
    available <- c(available,
      paste0("parameter_mods = '", names(priors[["mods"]]), "'"))
  }
  if (!is.null(priors[["scale"]])) {
    available <- c(available, paste0(
      "parameter_scale = '", .plot_prior_term_names(priors[["scale"]]), "'"))
  }

  if (length(available) == 0L) {
    return(NULL)
  }

  return(sprintf(
    "Unknown prior parameter '%s'. Available parameters are: %s.",
    parameter, paste0("'", available, "'", collapse = ", ")
  ))
}

# Term names of a stored moderator or scale prior list (the scale priors of
# component-specific scale models are one list per formula parameter).
.plot_prior_term_names <- function(prior_list) {

  if (inherits(prior_list, "RoBMA_scale_priors")) {
    return(unique(unlist(lapply(prior_list, names), use.names = FALSE)))
  }

  return(names(prior_list))
}

# Catalog quantities that are factor contrast coefficients ('g{1}'): their
# label parts name a contrast coefficient rather than a level cell.
.brma_catalog_contrast_coefficient <- function(quantities) {

  vapply(quantities[["label_parts"]], function(parts) {
    !is.null(parts) && !is.na(parts[["coefficient"]])
  }, logical(1))
}

# Contrast coefficients '<term>{j}' of mean-difference, orthonormal, and
# ordered factors are catalog quantities that no RoBMA entry covers: RoBMA
# addresses factor terms through their level labels. Only coefficients of
# formula factor terms (with a formula parameter) are contrast coefficients;
# latent cluster effects such as 'gamma[1]' are none.
.brma_contrast_coefficient_quantities <- function(metadata, quantity_ids) {

  quantities <- metadata[["catalog"]][["quantities"]]
  if (!is.data.frame(quantities) || length(quantity_ids) == 0L) {
    return(data.frame())
  }
  rows <- quantities[
    quantities[["quantity_id"]] %in% quantity_ids,
    ,
    drop = FALSE
  ]
  entries <- metadata[["entries"]]
  covered <- rows[["quantity_id"]] %in% c(
    entries[["quantity_id"]],
    unlist(entries[["member_quantity_ids"]], use.names = FALSE)
  )
  factor_level <- vapply(rows[["extraction_key"]], function(key) {
    is.list(key) && identical(key[["type"]], "factor_level")
  }, logical(1))
  coefficient <- .brma_catalog_contrast_coefficient(rows)
  formula     <- nzchar(rows[["formula_parameter"]])

  return(rows[(factor_level | coefficient) & formula & !covered, , drop = FALSE])
}

# The public label of a factor term and the labels of its non-structural
# levels (the treatment reference level is structural).
.brma_factor_term_selectors <- function(metadata, entry) {

  aliases <- as.list(rep(entry[["parameter"]], length(entry[["aliases"]][[1L]])))
  names(aliases) <- entry[["aliases"]][[1L]]
  quantities <- metadata[["catalog"]][["quantities"]]
  levels     <- quantities[
    quantities[["quantity_id"]] %in%
      unlist(entry[["member_quantity_ids"]], use.names = FALSE) &
      quantities[["status"]] != "structural",
    ,
    drop = FALSE
  ]

  return(list(
    label  = BayesTools::hypothesis_alias_label(aliases, entry[["parameter"]]),
    levels = levels[["component"]]
  ))
}

# Stop for a selector of a factor contrast coefficient ('g{1}' or, for terms
# without coefficient quantities, any '{j}' selector), naming the level-label
# form that RoBMA supports. 'term_alias' identifies the term by one of its
# aliases when the selector did not resolve to a catalog quantity.
.brma_stop_contrast_coefficient <- function(metadata, selector,
                                            coefficient = NULL,
                                            term_alias = NULL,
                                            hypothesis = TRUE) {

  entries <- metadata[["entries"]]
  groups  <- entries[
    entries[["role"]] == "formula_coefficient_group",
    ,
    drop = FALSE
  ]
  group <- if (!is.null(coefficient)) {
    groups[
      groups[["term"]] == coefficient[["term"]] &
        groups[["formula_parameter"]] == coefficient[["formula_parameter"]],
      ,
      drop = FALSE
    ]
  } else {
    groups[groups[["parameter"]] %in% term_alias |
      vapply(groups[["aliases"]], function(aliases) {
        term_alias %in% aliases
      }, logical(1)), , drop = FALSE]
  }
  example <- NULL
  label   <- NULL
  if (nrow(group) == 1L) {
    selectors <- .brma_factor_term_selectors(metadata, group)
    label     <- selectors[["label"]]
    if (!is.null(coefficient)) {
      selector <- paste0(label, coefficient[["component"]])
    }
    if (length(selectors[["levels"]]) > 0L) {
      example <- paste0(label, "[", selectors[["levels"]][[1L]], "]")
    }
  }
  example <- if (is.null(example)) {
    "their labels"
  } else {
    paste0("their labels, such as '", example, "'")
  }

  # hypothesis(): a statement to restate on factor levels
  # ("BayesTools_hypothesis_statement").
  if (hypothesis) {
    BayesTools::hypothesis_stop(
      paste0(
        "Hypotheses on factor contrast coefficients such as '", selector,
        "' are not supported. State them on factor levels by ", example, "."
      ),
      type = "statement"
    )
  }
  stop(
    "Factor contrast coefficients such as '", selector, "' cannot be ",
    "selected. Select factor levels by ", example,
    if (!is.null(label)) paste0(", or the whole term '", label, "'"), ".",
    call. = FALSE
  )
}

# Stop for catalog quantities of a current fit that no RoBMA parameter entry
# covers ('quantity_ids'; 'symbol' names the first as the request wrote it),
# so that a refit cannot help: contrast coefficients of formula factor terms
# have the contrast-coefficient stop (.brma_stop_contrast_coefficient());
# other quantities (e.g. inclusion indicators, 'inclusion(<component>)' of
# variance allocations, latent cluster effects, and the publication-bias
# quantities 'omega[1]' and 'bias_indicator') are refused as targets, with a
# message naming the quantity and, for one cause the same classes at every
# entry point, the classes "BayesTools_hypothesis_target" and
# "BayesTools_hypothesis_unavailable". hypothesis() refuses publication-bias
# quantities by its publication-bias refusal; the parameter selection of
# plot() and the prior functions refuses every quantity by the selecting
# 'argument'.
.brma_stop_uncovered_quantity <- function(object, metadata, quantity_ids,
                                          symbol, argument = "parameter",
                                          hypothesis = TRUE) {

  coefficients <- .brma_contrast_coefficient_quantities(metadata, quantity_ids)
  if (nrow(coefficients) > 0L) {
    .brma_stop_contrast_coefficient(
      metadata    = metadata,
      selector    = if (hypothesis) coefficients[["canonical_name"]][[1L]] else symbol,
      coefficient = coefficients[1L, , drop = FALSE],
      hypothesis  = hypothesis
    )
  }
  if (hypothesis) {
    bias <- .hypothesis_brma_bias_quantity_ids(object, metadata, quantity_ids)
    if (length(bias) > 0L) {
      .hypothesis_brma_check_supported_component("bias")
    }
    reason <- paste0(
      "Hypothesis tests are unavailable for '", symbol, "'. Use ",
      "hypothesis_quantities() to list the quantities that hypothesis() tests."
    )
  } else {
    reason <- paste0(
      "The specified ", argument, " '", symbol, "' is unavailable: it is a ",
      "quantity of the fitted model, not a model parameter."
    )
  }

  BayesTools::hypothesis_stop(reason, "target")
}

# The reason with which hypothesis() refuses publication-bias parameters.
.hypothesis_brma_bias_reason <- function() {

  "Hypothesis tests for publication-bias parameters are not supported."
}

# Publication-bias parameters are no hypothesis targets
# ("BayesTools_hypothesis_target").
.hypothesis_brma_check_supported_component <- function(component) {

  if (identical(component, "bias")) {
    BayesTools::hypothesis_stop(.hypothesis_brma_bias_reason(), "target")
  }

  invisible(TRUE)
}

# The catalog quantities among 'quantity_ids' of the publication-bias prior:
# those whose fitted coordinates are all nodes that BayesTools monitors for
# that prior (BayesTools::JAGS_to_monitor(), e.g. 'omega', 'bias_indicator',
# 'PET', and 'PEESE').
.hypothesis_brma_bias_quantity_ids <- function(object, metadata,
                                               quantity_ids) {

  prior <- object[["priors"]][["outcome"]][["bias"]]
  if (is.null(prior) || length(quantity_ids) == 0L) {
    return(character())
  }
  monitors    <- BayesTools::JAGS_to_monitor(list(bias = prior))
  coordinates <- BayesTools::parameter_coordinates(object[["fit"]])
  bias_coordinates <- coordinates[["coordinate_name"]][
    coordinates[["monitor_name"]] %in% monitors
  ]
  quantities  <- metadata[["catalog"]][["quantities"]]
  rows        <- quantities[
    quantities[["quantity_id"]] %in% quantity_ids,
    ,
    drop = FALSE
  ]
  bias <- vapply(rows[["extraction_key"]], function(key) {
    dependencies <- if (is.list(key)) key[["dependencies"]]
    length(dependencies) > 0L && all(dependencies %in% bias_coordinates)
  }, logical(1))

  rows[["quantity_id"]][bias]
}

.brma_parameter_catalog <- function(object) {

  if (is.null(object[["fit"]])) {
    return(.brma_parameter_catalog_unfitted(object))
  }

  entries <- .brma_parameter_catalog_metadata(object)[["entries"]]
  rows <- lapply(seq_len(nrow(entries)), function(i) {
    aliases <- entries[["aliases"]][[i]]
    data.frame(
      alias             = aliases,
      parameter         = entries[["parameter"]][[i]],
      component         = entries[["component"]][[i]],
      term              = entries[["term"]][[i]],
      source            = entries[["source"]][[i]],
      formula_parameter = entries[["formula_parameter"]][[i]],
      quantity_id       = entries[["quantity_id"]][[i]],
      stringsAsFactors  = FALSE,
      check.names       = FALSE
    )
  })
  out <- do.call(rbind, rows)
  out <- unique(out)
  rownames(out) <- NULL
  return(out)
}


.brma_parameter_catalog_metadata <- function(object) {

  .brma_validate_fit_contract(
    object,
    requires = c(
      "name_encoding",
      "formula_name_map",
      "formula_design",
      "parameter_map"
    )
  )

  # The metadata is derived from the fitted map, but also from the object's
  # data and priors, so those have to be part of the cache key: the map alone
  # would let a differently specified object read back another one's entries.
  BayesTools::parameter_map_cache(
    map      = BayesTools::parameter_map(object[["fit"]]),
    provider = "RoBMA",
    key      = list(
      data   = object[["data"]],
      priors = object[["priors"]]
    ),
    compute  = function() .brma_parameter_catalog_metadata_compute(object)
  )
}

.brma_parameter_catalog_metadata_compute <- function(object) {

  catalog    <- BayesTools::parameter_catalog(object[["fit"]], apply_modifiers = FALSE)
  quantities <- catalog[["quantities"]]
  entries    <- list()
  aliases    <- list()
  extension_quantities <- list()

  add_entry <- function(quantity, parameter, component, term, source,
                        formula_parameter, entry_aliases,
                        entry_alias_simplified = rep(FALSE,
                          length(entry_aliases)),
                        member_quantity_ids = character()) {
    keep_aliases <- !is.na(entry_aliases) & nzchar(entry_aliases)
    alias_metadata <- unique(data.frame(
      alias      = entry_aliases[keep_aliases],
      simplified = entry_alias_simplified[keep_aliases],
      stringsAsFactors = FALSE
    ))
    entry_aliases <- unique(alias_metadata[["alias"]])
    entry <- data.frame(
      quantity_id       = quantity[["quantity_id"]],
      parameter         = parameter,
      component         = component,
      term              = term,
      source            = source,
      formula_parameter = formula_parameter,
      role              = quantity[["role"]],
      quantity          = quantity[["quantity"]],
      status            = quantity[["status"]],
      fixed_value       = quantity[["fixed_value"]],
      stringsAsFactors  = FALSE,
      check.names       = FALSE
    )
    entry[["aliases"]] <- I(list(entry_aliases))
    entry[["member_quantity_ids"]] <- I(list(unique(member_quantity_ids)))
    entries[[length(entries) + 1L]] <<- entry
    alias_rows <- data.frame(
      alias       = alias_metadata[["alias"]],
      quantity_id = rep(quantity[["quantity_id"]], nrow(alias_metadata)),
      namespace   = rep(component, nrow(alias_metadata)),
      component   = rep(component, nrow(alias_metadata)),
      simplified  = alias_metadata[["simplified"]],
      stringsAsFactors = FALSE
    )
    aliases[[length(aliases) + 1L]] <<- alias_rows[
      , c("alias", "quantity_id", "namespace", "component", "simplified"),
      drop = FALSE
    ]
    invisible(NULL)
  }

  public <- !quantities[["internal"]]
  add_ordinary <- function(parameter, component, term, source, entry_aliases) {
    rows <- which(public & quantities[["canonical_name"]] == parameter)
    if (length(rows) == 1L) {
      add_entry(
        quantity          = as.list(quantities[rows, , drop = FALSE]),
        parameter         = parameter,
        component         = component,
        term              = term,
        source            = source,
        formula_parameter = NA_character_,
        entry_aliases     = entry_aliases
      )
    }
  }
  if (!.is_mods(object) && !.is_random(object)) {
    add_ordinary("mu", "mods", "mu", "outcome", c("mu", "effect"))
  }
  if (!.is_scale(object)) {
    add_ordinary(
      "tau", "scale", "tau", "outcome", c("tau", "heterogeneity")
    )
  }
  if (.is_multilevel(object)) {
    add_ordinary("rho", "scale", "rho", "outcome", "rho")
  }

  formula_specs <- list()
  if (.is_mods(object) || .is_random(object)) {
    formula_specs[["mu"]] <- list(
      component = "mods",
      source    = if (.is_random(object)) "location" else "mods"
    )
  }
  if (.is_scale(object)) {
    scale_specs <- .data_scale_component_specs(object[["data"]])
    for (scale_spec in scale_specs) {
      formula_specs[[scale_spec[["parameter"]]]] <- list(
        component  = "scale",
        source     = "scale",
        scale_spec = scale_spec,
        single     = length(scale_specs) == 1L
      )
    }
  }
  for (formula_parameter in names(formula_specs)) {
    spec     <- formula_specs[[formula_parameter]]
    name_map <- .fitted_formula_name_map(
      object    = object,
      parameter = formula_parameter,
      required  = TRUE
    )
    fixed_rows <- name_map[
      name_map[["kind"]] == "fixed" &
        name_map[["role"]] == "coefficient",
      ,
      drop = FALSE
    ]
    formula_design <- BayesTools::JAGS_formula_design(
      object[["fit"]], formula_parameter
    )
    has_intercept <- function() {
      if (identical(formula_parameter, "mu")) {
        .location_intercept_available(object)
      } else {
        .fitted_formula_has_intercept(object, formula_parameter, required = TRUE)
      }
    }
    if (!is.null(formula_design) && !has_intercept()) {
      fixed_rows <- fixed_rows[
        fixed_rows[["term"]] != "intercept",
        ,
        drop = FALSE
      ]
    }
    for (row in seq_len(nrow(fixed_rows))) {
      map_row <- fixed_rows[row, , drop = FALSE]
      term    <- map_row[["term"]]
      entry_aliases <- c(map_row[["jags_name"]], term)
      if (identical(formula_parameter, "mu") && identical(term, "intercept")) {
        entry_aliases <- c(entry_aliases, "mu", "effect", "intercept")
      }
      if (identical(spec[["component"]], "scale") &&
          identical(term, "intercept")) {
        scale_spec <- spec[["scale_spec"]]
        if (isTRUE(spec[["single"]]) &&
            identical(formula_parameter, "log_tau")) {
          entry_aliases <- c(
            entry_aliases, "log_tau_intercept", "tau", "heterogeneity",
            "intercept"
          )
        } else {
          entry_aliases <- c(
            entry_aliases,
            scale_spec[["display_name"]],
            scale_spec[["aliases"]],
            paste0(scale_spec[["aliases"]], "_intercept")
          )
        }
      }
      entry_aliases <- unique(entry_aliases)
      # The term's coefficients, or the level cells of a factor term (its
      # contrast coefficients are no level cells).
      coordinate_rows <- which(
        public &
          quantities[["formula_parameter"]] == formula_parameter &
          quantities[["role"]] == "fixed_coefficient" &
          quantities[["term"]] == term &
          !.brma_catalog_contrast_coefficient(quantities)
      )
      if (length(coordinate_rows) == 0L) {
        .stop_refit_required(
          "Fitted coefficient metadata for formula parameter '",
          formula_parameter, "' and term '", term,
          "' are incomplete. Refit the model with the current ",
          "RoBMA/BayesTools build."
        )
      }
      if (length(coordinate_rows) == 1L) {
        quantity <- quantities[coordinate_rows, , drop = FALSE]
        member_quantity_ids <- character()
      } else {
        quantity <- .brma_parameter_catalog_formula_quantity(
          catalog            = catalog,
          map_row            = map_row,
          coordinates        = quantities[coordinate_rows, , drop = FALSE],
          semantic_component = spec[["component"]]
        )
        extension_quantities[[length(extension_quantities) + 1L]] <- quantity
        member_quantity_ids <- quantities[["quantity_id"]][coordinate_rows]
      }
      quantity <- as.list(quantity)
      add_entry(
        quantity          = quantity,
        parameter         = map_row[["jags_name"]],
        component         = spec[["component"]],
        term              = term,
        source            = spec[["source"]],
        formula_parameter = formula_parameter,
        entry_aliases     = entry_aliases,
        member_quantity_ids = member_quantity_ids
      )
    }
  }

  if (.is_random(object)) {
    rows <- which(
      public & quantities[["status"]] != "unavailable" &
        startsWith(quantities[["role"]], "random_") &
        quantities[["quantity"]] %in%
          .brma_random_parameter_supported_quantities()
    )
    for (row in rows) {
      quantity <- as.list(quantities[row, , drop = FALSE])
      # RoBMA selects random-effect quantities by its own quantity names,
      # rendered from the catalog label parts.
      parameter  <- .brma_random_parameter_io_labels(
        quantities[row, , drop = FALSE],
        "selector"
      )
      io_aliases <- .brma_random_parameter_io_aliases(
        catalog     = catalog,
        quantity_id = quantity[["quantity_id"]]
      )
      add_entry(
        quantity          = quantity,
        parameter         = parameter,
        component         = "random",
        term              = parameter,
        source            = "random",
        formula_parameter = quantity[["formula_parameter"]],
        entry_aliases     = c(parameter, io_aliases[["alias"]]),
        entry_alias_simplified = c(FALSE, io_aliases[["simplified"]])
      )
    }
  }

  bias_parameters <- .brma_parameter_catalog_bias_parameters(object)
  for (parameter in bias_parameters) {
    quantity_rows <- which(
      public & quantities[["canonical_name"]] == parameter
    )
    if (length(quantity_rows) > 1L) {
      .stop_refit_required(
        "Fitted publication-bias metadata for '", parameter,
        "' are ambiguous. Refit the model with the current ",
        "RoBMA/BayesTools build."
      )
    }
    if (length(quantity_rows) == 1L) {
      quantity <- quantities[quantity_rows, , drop = FALSE]
    } else {
      quantity <- .brma_parameter_catalog_bias_quantity(
        catalog   = catalog,
        parameter = parameter
      )
      extension_quantities[[length(extension_quantities) + 1L]] <- quantity
    }
    add_entry(
      quantity          = as.list(quantity),
      parameter         = parameter,
      component         = "bias",
      term              = parameter,
      source            = "bias",
      formula_parameter = NA_character_,
      entry_aliases     = switch(
        parameter,
        omega = c("omega", "weightfunction"),
        parameter
      )
    )
  }

  entries <- do.call(rbind, entries)
  rownames(entries) <- NULL
  extension_aliases <- do.call(rbind, aliases)
  extension_quantities <- if (length(extension_quantities) == 0L) {
    catalog[["quantities"]][FALSE, , drop = FALSE]
  } else {
    do.call(rbind, extension_quantities)
  }
  random_quantity_ids <- entries[["quantity_id"]][
    entries[["component"]] == "random"
  ]
  catalog[["aliases"]] <- catalog[["aliases"]][
    !catalog[["aliases"]][["quantity_id"]] %in% random_quantity_ids,
    ,
    drop = FALSE
  ]
  catalog <- BayesTools::parameter_catalog_extend(
    catalog    = catalog,
    quantities = extension_quantities,
    aliases    = extension_aliases,
    provider   = "RoBMA"
  )

  return(list(catalog = catalog, entries = entries))
}


.brma_parameter_catalog_entries_for_quantities <- function(entries,
                                                            quantity_ids) {

  direct <- entries[["quantity_id"]] %in% quantity_ids
  grouped <- vapply(
    entries[["member_quantity_ids"]],
    function(members) any(members %in% quantity_ids),
    logical(1)
  )
  return(entries[direct | grouped, , drop = FALSE])
}


.brma_parameter_catalog_group_ambiguity <- function(entries, quantity_ids,
                                                     component) {

  candidates <- .brma_parameter_catalog_entries_for_quantities(
    entries      = entries,
    quantity_ids = quantity_ids
  )
  grouped <- candidates[
    candidates[["role"]] == "formula_coefficient_group",
    ,
    drop = FALSE
  ]
  retry_component <- if (identical(component, "auto") &&
                         nrow(candidates) == 1L && nrow(grouped) == 1L) {
    grouped[["component"]]
  } else {
    NULL
  }

  return(list(candidates = candidates, component = retry_component))
}


.brma_parameter_catalog_formula_quantity <- function(
    catalog, map_row, coordinates, semantic_component) {

  fitted_scale  <- unique(coordinates[["fitted_scale"]])
  display_scale <- unique(coordinates[["display_scale"]])
  if (length(fitted_scale) != 1L || length(display_scale) != 1L) {
    .stop_refit_required(
      "Grouped formula coefficient coordinates have inconsistent scale ",
      "metadata. Refit the model with the current RoBMA/BayesTools build."
    )
  }
  dependencies <- unique(unlist(lapply(
    coordinates[["extraction_key"]],
    function(key) key[["dependencies"]]
  ), use.names = FALSE))
  if (!is.character(dependencies) || length(dependencies) == 0L ||
      anyNA(dependencies) || any(!nzchar(dependencies))) {
    .stop_refit_required(
      "Grouped formula coefficient cells have invalid BayesTools extraction ",
      "metadata. Refit the model with the current RoBMA/BayesTools build."
    )
  }

  out <- data.frame(
    quantity_id       = paste0("RoBMA::formula_", map_row[["encoded_name"]]),
    canonical_name    = map_row[["jags_name"]],
    provider          = "RoBMA",
    namespace         = map_row[["formula_parameter"]],
    role              = "formula_coefficient_group",
    formula_parameter = map_row[["formula_parameter"]],
    owner_type        = "",
    owner_name        = "",
    quantity          = "",
    scale_role        = "",
    parent_quantity_id = "",
    term              = map_row[["term"]],
    component         = semantic_component,
    display_label     = map_row[["term"]],
    fitted_scale      = fitted_scale,
    display_scale     = display_scale,
    status            = "derived",
    fixed_value       = NA_real_,
    internal          = FALSE,
    source_type       = "composite",
    stringsAsFactors  = FALSE,
    check.names       = FALSE
  )
  out[["arguments"]] <- I(list(character()))
  out[["extraction_key"]] <- I(list(list(
    type              = "robma_formula_group",
    dependencies      = dependencies,
    formula_parameter = map_row[["formula_parameter"]],
    term              = map_row[["term"]]
  )))
  # A coefficient group has no scalar support of its own; its display label
  # is RoBMA's term label.
  out[["support"]]     <- I(list(NULL))
  out[["definedness"]] <- "always"
  out[["label_parts"]] <- I(list(NULL))
  out <- out[, names(catalog[["quantities"]]), drop = FALSE]
  return(out)
}


.brma_parameter_catalog_bias_parameters <- function(object) {

  prior <- object[["priors"]][["outcome"]][["bias"]]
  if (is.null(prior)) {
    return(character())
  }
  priors <- if (BayesTools::is.prior.mixture(prior)) unclass(prior) else list(prior)
  out <- "bias"
  if (any(vapply(priors, .prior_has_selection, logical(1)))) {
    out <- c(out, "omega")
  }
  if (any(vapply(priors, BayesTools::is.prior.PET, logical(1)))) {
    out <- c(out, "PET")
  }
  if (any(vapply(priors, BayesTools::is.prior.PEESE, logical(1)))) {
    out <- c(out, "PEESE")
  }
  return(out)
}


.brma_parameter_catalog_bias_quantity <- function(catalog, parameter) {

  out <- data.frame(
    quantity_id       = paste0("RoBMA::bias_", tolower(parameter)),
    canonical_name    = parameter,
    provider          = "RoBMA",
    namespace         = "bias",
    role              = "publication_bias_component",
    formula_parameter = "",
    owner_type        = "",
    owner_name        = "",
    quantity          = "",
    scale_role        = "",
    parent_quantity_id = "",
    term              = parameter,
    component         = "bias",
    display_label     = parameter,
    fitted_scale      = "fitted_original",
    display_scale     = "original",
    status            = "derived",
    fixed_value       = NA_real_,
    internal          = FALSE,
    source_type       = "composite",
    stringsAsFactors  = FALSE,
    check.names       = FALSE
  )
  out[["arguments"]] <- I(list(character()))
  out[["extraction_key"]] <- I(list(list(
    type         = "robma_bias_component",
    dependencies = "bias",
    parameter    = parameter
  )))
  # The publication-bias component mixes several priors; its support is not
  # declared here, and its display label is the component name.
  out[["support"]]     <- I(list(NULL))
  out[["definedness"]] <- "always"
  out[["label_parts"]] <- I(list(NULL))
  out <- out[, names(catalog[["quantities"]]), drop = FALSE]
  return(out)
}


.brma_parameter_catalog_unfitted <- function(object) {

  rows <- list()
  outcome_priors <- object[["priors"]][["outcome"]]
  if (is.null(outcome_priors)) {
    outcome_priors <- list()
  }
  add <- function(parameter, component, term, aliases,
                 source, formula_parameter = NA_character_) {
    aliases <- unique(aliases[!is.na(aliases) & nzchar(aliases)])
    if (length(aliases) == 0L) {
      return(invisible(NULL))
    }
    for (alias in aliases) {
      rows[[length(rows) + 1L]] <<- data.frame(
        alias             = alias,
        parameter         = parameter,
        component         = component,
        term              = term,
        source            = source,
        formula_parameter = formula_parameter,
        stringsAsFactors = FALSE,
        check.names = FALSE
      )
    }
    return(invisible(NULL))
  }

  if (.is_mods(object) || .is_random(object)) {
    location_source <- if (.is_random(object)) "location" else "mods"
    if (.location_intercept_available(object, required = FALSE)) {
      add("mu_intercept", "mods", "intercept",
          c("mu_intercept", "mu", "effect", "intercept"),
          source = location_source, formula_parameter = "mu")
    }
    .brma_parameter_catalog_terms(
      object            = object,
      model_parameter   = "mu",
      component         = "mods",
      formula_parameter = "mu",
      source            = location_source,
      add               = add
    )
  } else {
    add("mu", "mods", "mu", c("mu", "effect"), source = "outcome")
  }

  if (.is_scale(object)) {
    scale_specs <- .data_scale_component_specs(object[["data"]])
    single_scale <- length(scale_specs) == 1L
    for (scale_spec in scale_specs) {
      formula_parameter <- scale_spec[["parameter"]]
      if (single_scale && identical(formula_parameter, "log_tau")) {
        intercept_parameter <- "log_tau_intercept"
        intercept_aliases   <- c("log_tau_intercept", "tau", "heterogeneity", "intercept")
      } else {
        component_aliases <- scale_spec[["aliases"]]
        intercept_parameter <- paste0(formula_parameter, "_intercept")
        intercept_aliases   <- c(
          intercept_parameter,
          scale_spec[["display_name"]],
          component_aliases,
          paste0(component_aliases, "_intercept")
        )
      }
      if (.fitted_formula_has_intercept(
          object, formula_parameter, required = FALSE)) {
        add(intercept_parameter, "scale", "intercept",
            intercept_aliases, source = "scale",
            formula_parameter = formula_parameter)
      }
      .brma_parameter_catalog_terms(
        object            = object,
        model_parameter   = formula_parameter,
        component         = "scale",
        formula_parameter = formula_parameter,
        source            = "scale",
        add               = add
      )
    }
  } else {
    if (!is.null(outcome_priors[["tau"]])) {
      add("tau", "scale", "tau", c("tau", "heterogeneity"), source = "outcome")
    }
  }

  if (.is_multilevel(object) && !is.null(outcome_priors[["rho"]])) {
    add("rho", "scale", "rho", "rho", source = "outcome")
  }
  if (.is_PET(object)) {
    add("PET", "bias", "PET", "PET", source = "bias")
  }
  if (.is_PEESE(object)) {
    add("PEESE", "bias", "PEESE", "PEESE", source = "bias")
  }
  if (.is_weightfunction(object)) {
    add("omega", "bias", "omega", c("omega", "weightfunction"), source = "bias")
  }

  if (!is.null(outcome_priors[["bias"]])) {
    add("bias", "bias", "bias", "bias", source = "bias")
  }

  if (.is_random(object)) {
    random_specs <- .brma_random_parameter_bundle(object)[["specs"]]
    if (nrow(random_specs) > 0L) {
      for (i in seq_len(nrow(random_specs))) {
        spec <- random_specs[i, , drop = FALSE]
        add(
          parameter         = spec[["parameter"]],
          component         = "random",
          term              = spec[["label"]],
          aliases           = c(
            spec[["parameter"]],
            spec[["label"]]
          ),
          source            = "random",
          formula_parameter = spec[["formula_parameter"]]
        )
      }
    }
  }

  out <- do.call(rbind, rows)
  out <- unique(out)
  rownames(out) <- NULL
  return(out)
}

.brma_parameter_catalog_terms <- function(object, model_parameter, component,
                                          formula_parameter, source, add) {

  if (!is.null(object[["fit"]])) {
    name_map <- .fitted_formula_name_map(
      object    = object,
      parameter = model_parameter,
      required  = TRUE
    )
    rows <- name_map[
      name_map[["kind"]] == "fixed" &
        name_map[["role"]] == "coefficient" &
        name_map[["term"]] != "intercept",
      ,
      drop = FALSE
    ]
    for (i in seq_len(nrow(rows))) {
      add(
        parameter         = rows[["jags_name"]][[i]],
        component         = component,
        term              = rows[["term"]][[i]],
        aliases           = c(rows[["jags_name"]][[i]], rows[["term"]][[i]]),
        source            = source,
        formula_parameter = formula_parameter
      )
    }
    return(invisible(NULL))
  }

  terms <- .fitted_formula_terms(
    object            = object,
    parameter         = model_parameter,
    include_intercept = FALSE,
    display           = TRUE,
    required          = FALSE
  )
  if (is.null(terms) || length(terms) == 0L) {
    return(invisible(NULL))
  }

  for (term in terms) {
    parameter <- BayesTools::JAGS_parameter_names(
      parameters        = term,
      formula_parameter = formula_parameter
    )
    add(parameter, component, term, c(parameter, term),
        source = source, formula_parameter = formula_parameter)
  }

  return(invisible(NULL))
}

.brma_parameter_available <- function(catalog, component = "auto") {

  component <- .parameter_component_normalize(component)
  if (!identical(component, "auto")) {
    catalog <- catalog[catalog[["component"]] == component, , drop = FALSE]
  }

  available <- unique(catalog[["alias"]])
  available <- sort(available[nzchar(available)])

  paste0("'", available, "'", collapse = ", ")
}

# Fold the `color` and `colour` aliases into `col`; an explicit `col` wins.
.normalize_color_alias <- function(dots) {

  if (is.null(dots[["col"]])) {
    dots[["col"]] <- if (!is.null(dots[["color"]])) dots[["color"]] else dots[["colour"]]
  }
  dots[c("color", "colour")] <- NULL

  return(dots)
}

.set_dots_plot        <- function(..., n_levels = 1) {

  dots <- .normalize_color_alias(list(...))
  if (is.null(dots[["col"]]) & n_levels == 1) {
    dots[["col"]]      <- "black"
  }else if (is.null(dots[["col"]]) & n_levels > 1) {
    dots[["col"]]      <- .plot_level_palette(n_levels)
  }
  if (is.null(dots[["col.fill"]])) {
    dots[["col.fill"]] <- "#4D4D4D4C" # scales::alpha("grey30", .30)
  }

  return(dots)
}

.plot_dots_allowed <- function() {

  return(c(
    "lwd", "lty", "col", "col.fill", "xlab", "ylab", "ylab2", "main",
    "xlim", "ylim", "ylim2", "par_name", "legend", "legend_title",
    "legend_labels", "legend_position", "cex", "cex.axis",
    "cex.lab", "cex.main", "col.axis", "col.lab", "col.main",
    "las", "bty", "xaxs", "yaxs", "axes", "xaxt", "yaxt",
    "pch", "bg", "border", "width", "scale_y2", "color",
    "colour", "fill", "alpha", "size", "linewidth", "linetype"
  ))
}

.plot_level_palette   <- function(n_levels) {

  if (n_levels <= 0L) {
    return(character())
  }
  if (n_levels == 1L) {
    return("black")
  }

  okabe_levels <- min(n_levels + 1L, 9L)
  colors       <- grDevices::palette.colors(
    n       = okabe_levels,
    palette = "Okabe-Ito"
  )[-1L]

  if (length(colors) < n_levels) {
    colors <- c(
      colors,
      grDevices::hcl.colors(
        n       = n_levels - length(colors),
        palette = "Dark 3"
      )
    )
  }

  return(colors[seq_len(n_levels)])
}
.plot_brma_ordered_target <- function(object, entry) {

  quantities <- entry[["selection"]][["quantities"]]
  if (length(unlist(entry[["member_quantity_ids"]], use.names = FALSE)) > 0L) {
    catalog <- .brma_parameter_catalog_metadata(object)[["catalog"]][["quantities"]]
    quantities <- rbind(quantities, catalog[
      catalog[["quantity_id"]] %in% unlist(entry[["member_quantity_ids"]], use.names = FALSE),
      , drop = FALSE
    ])
  }
  if (!all(c("term", "formula_parameter") %in% names(quantities))) {
    return(FALSE)
  }
  owners <- unique(unlist(lapply(seq_len(nrow(quantities)), function(i) {
    term <- quantities[["term"]][[i]]
    formula_parameter <- quantities[["formula_parameter"]][[i]]
    if (is.null(term) || is.na(term) || !nzchar(term) ||
        is.null(formula_parameter) || is.na(formula_parameter) || !nzchar(formula_parameter)) {
      return(character())
    }
    BayesTools::JAGS_parameter_names(term, formula_parameter = formula_parameter)
  }), use.names = FALSE))
  prior_list <- attr(object[["fit"]], "prior_list", exact = TRUE)
  ordered_parameters <- names(prior_list)[vapply(prior_list, BayesTools::is.prior.ordered, logical(1))]
  owners <- intersect(owners, ordered_parameters)
  if (length(owners) == 0L) {
    return(FALSE)
  }
  specs <- BayesTools::JAGS_ordered_parameter_spec(object[["fit"]], parameters = owners)
  dependencies <- unique(unlist(lapply(quantities[["extraction_key"]], function(key) {
    key[["dependencies"]]
  }), use.names = FALSE))
  coefficients <- unlist(lapply(specs, `[[`, "coefficient_names"), use.names = FALSE)
  return(any(dependencies %in% coefficients))
}

.plot_brma_prior_style <- function(object, entry, prior) {

  if (!isTRUE(prior) || !.plot_brma_ordered_target(object, entry)) return("ordinary")
  if (is.null(entry[["parent_parameter"]])) "ordered_term" else "ordered_cell"
}

# Resolve scalar colours at drawing time. A whole ordered term delegates
# matching level colours to BayesTools, even if a single level was selected.
.plot_density_styles <- function(dots, dots_prior, n_levels, prior_style) {

  cell <- identical(prior_style, "ordered_cell")
  if (cell && !is.null(dots[["linetype"]])) dots[["lty"]] <- dots[["linetype"]]
  posterior <- do.call(.set_dots_plot, c(dots, list(n_levels = n_levels)), quote = TRUE)
  prior <- .set_dots_prior(
    dots_prior,
    ordered = !identical(prior_style, "ordinary"),
    posterior_col = if (cell) posterior[["col"]]
  )
  list(posterior = posterior, prior = prior)
}

.set_dots_prior       <- function(dots_prior, ordered = FALSE, posterior_col = NULL) {

  if (is.null(dots_prior)) {
    dots_prior <- list()
  }

  dots_prior <- .normalize_color_alias(dots_prior)

  if (ordered && !is.null(posterior_col)) {
    if (is.null(dots_prior[["col"]])) {
      dots_prior[["col"]] <- posterior_col
    }
    if (!is.null(dots_prior[["linetype"]])) {
      dots_prior[["lty"]] <- dots_prior[["linetype"]]
    } else if (is.null(dots_prior[["lty"]])) {
      dots_prior[["lty"]] <- 2
    }
  }

  if (!ordered && is.null(dots_prior[["col"]])) {
    dots_prior[["col"]]      <- "grey60"
  }
  if (!ordered && is.null(dots_prior[["lty"]])) {
    dots_prior[["lty"]]      <- 1
  }
  if (is.null(dots_prior[["col.fill"]])) {
    dots_prior[["col.fill"]] <- "#B3B3B34C" # scales::alpha("grey70", .30)
  }

  return(dots_prior)
}
.set_dots_diagnostics <- function(..., type, chains) {

  dots <- .normalize_color_alias(list(...))
  if (is.null(dots[["col"]])) {
    dots[["col"]] <- if(type == "autocorrelation") "black" else rev(scales::viridis_pal()(chains))
  }

  return(dots)
}
.get_samples_n_levels <- function(samples, parameter) {

  if (inherits(samples[[parameter]], "mixed_posteriors.factor")) {
    level_names <- attr(samples[[parameter]], "level_names", exact = TRUE)
    if (is.list(level_names)) {
      # Interaction palettes index plotted joint cells in fitted contrast order.
      return(length(BayesTools::posterior_factor_columns(samples, parameter)))
    }
    if (isTRUE(attr(samples[[parameter]], "orthonormal")) ||
        isTRUE(attr(samples[[parameter]], "meandif")) ||
        isTRUE(attr(samples[[parameter]], "independent"))) {
      n_levels <- length(level_names)
    } else if (isTRUE(attr(samples[[parameter]], "treatment"))) {
      n_levels <- length(level_names) - 1
    } else if (isTRUE(attr(samples[[parameter]], "ordered"))) {
      # ordered terms are plotted as their level effects, without the levels
      # that the contrast design fixes at zero
      design   <- attr(samples[[parameter]], "factor_design")
      n_levels <- if (is.null(design)) 1 else sum(rowSums(as.matrix(design) != 0) > 0)
    } else {
      n_levels <- 1
    }
  } else {
    n_levels <- 1
  }

  return(n_levels)
}

.as_mixed_posteriors_parameters <- function(object, parameters) {

  fit_priors <- attr(object[["fit"]], "prior_list")

  if (!is.null(fit_priors[["bias"]])) {
    parameters[parameters %in% c("omega", "PET", "PEESE")] <- "bias"
    parameters <- unique(parameters)
  }

  return(parameters)
}

.brma_as_mixed_posteriors <- function(object, parameters, conditional = NULL,
                                      ...) {

  BayesTools::bt_coefficients(object[["fit"]], parameters, conditional, ...)
}

# Axis label of a plotted parameter. Formula coefficients are labelled by the
# formula term of their catalog entry.
.plot_parameter_label <- function(parameter, effect_transform = NULL,
                                  entry = NULL, object = NULL) {

  if (.is_effect_location_parameter(parameter)) {
    if (.effect_output_active(effect_transform)) {
      return(paste0("Effect Size (", effect_transform[["label"]], ")"))
    }

    return("Effect Size")
  }

  formula_parameter <- entry[["formula_parameter"]]
  if (!is.character(formula_parameter) || length(formula_parameter) != 1L ||
      is.na(formula_parameter)) {
    formula_parameter <- ""
  }

  if (identical(formula_parameter, "mu")) {
    label <- paste0("Effect Size: ", entry[["term"]])
    if (.effect_output_active(effect_transform)) {
      label <- paste0(label, " (", effect_transform[["label"]], ")")
    }
    return(label)
  }

  if (parameter %in% c("tau", "log_tau_intercept")) {
    label <- "Heterogeneity"
    if (.effect_output_active(effect_transform)) {
      label <- paste0(label, " (", effect_transform[["label"]], ")")
    }
    return(label)
  }

  if (nzchar(formula_parameter) && !is.null(object) &&
      formula_parameter %in% .summary_scale_formula_parameters(object)) {
    label <- paste0(
      "Heterogeneity: ",
      .summary_formula_term_label(object, formula_parameter, entry[["term"]])
    )
    if (.effect_output_active(effect_transform)) {
      label <- paste0(label, " (", effect_transform[["label"]], ")")
    }
    return(label)
  }

  label <- switch(
    parameter,
    "rho"   = "Heterogeneity Allocation",
    "PET"   = "PET",
    "PEESE" = "PEESE",
    "omega" = "Publication Bias",
    "bias"  = "Publication Bias",
    parameter
  )

  return(label)
}

# Outcome priors that are not declared by the model: the fixed N(0, 1) priors of
# the non-centred cluster (`gamma`) and estimate-level GLMM (`theta`) effects.
# They are stored with every such model but are neither printed nor plotted.
.plot_prior_auxiliary_outcome_priors <- function() {

  c("gamma", "theta")
}

.select_plot_prior_parameter <- function(
    object, parameter, parameter_mods, parameter_scale,
    component = "auto", allow_mixed_bias = FALSE,
    standardized_coefficients = TRUE) {

  component <- .parameter_component_normalize(component)
  n_specified <- sum(!vapply(
    list(parameter, parameter_mods, parameter_scale),
    is.null,
    logical(1)
  ))

  if (n_specified == 0 && identical(component, "auto")) {
    parameter <- "mu"
  }

  if (!is.null(parameter_mods)) {
    .parameter_component_check_compatible(component, "mods", "parameter_mods")
    .check_plot_prior_name(parameter_mods, "parameter_mods")
    entry <- .brma_parameter_select_entry(
      object    = object,
      parameter = parameter_mods,
      component = "mods",
      argument  = "parameter_mods",
      context   = "prior"
    )
    return(.select_plot_prior_entry(
      object, entry, allow_mixed_bias, standardized_coefficients
    ))
  }

  if (!is.null(parameter_scale)) {
    .parameter_component_check_compatible(component, "scale", "parameter_scale")
    .check_plot_prior_name(parameter_scale, "parameter_scale")
    entry <- .brma_parameter_select_entry(
      object    = object,
      parameter = parameter_scale,
      component = "scale",
      argument  = "parameter_scale",
      context   = "prior"
    )
    return(.select_plot_prior_entry(
      object, entry, allow_mixed_bias, standardized_coefficients
    ))
  }

  if (is.null(parameter)) {
    parameter <- .brma_parameter_default(component, object)
  }

  .check_plot_prior_name(parameter, "parameter")

  if (identical(component, "auto") && parameter != "bias" &&
      !parameter %in% .plot_prior_auxiliary_outcome_priors() &&
      BayesTools::is.prior(object[["priors"]][["outcome"]][[parameter]])) {
    return(.select_plot_prior_entry(
      object,
      list(parameter = parameter, source = "outcome", term = parameter,
           formula_parameter = NA_character_),
      allow_mixed_bias, standardized_coefficients
    ))
  }

  entry <- .brma_parameter_select_entry(
    object    = object,
    parameter = parameter,
    component = component,
    argument  = "parameter",
    context   = "prior"
  )

  return(.select_plot_prior_entry(
    object, entry, allow_mixed_bias, standardized_coefficients
  ))
}

.select_print_prior_parameter <- function(
    object, parameter, parameter_mods, parameter_scale,
    component = "auto", allow_mixed_bias = FALSE, standardized_coefficients = TRUE) {

  component <- .parameter_component_normalize(component)
  if (is.null(parameter_mods) && is.null(parameter_scale) &&
      !is.null(parameter) && identical(parameter, "random")) {
    catalog <- .brma_parameter_catalog(object)
    matches <- catalog[catalog[["alias"]] == parameter, , drop = FALSE]
    if (!identical(component, "auto")) {
      matches <- matches[matches[["component"]] == component, , drop = FALSE]
    }
    if (nrow(matches) == 0L && identical(component, "auto")) {
      return(.select_print_prior_random(object, standardized_coefficients))
    }
  }

  selected <- .select_plot_prior_parameter(
    object           = object,
    parameter        = parameter,
    parameter_mods   = parameter_mods,
    parameter_scale  = parameter_scale,
    component        = component,
    allow_mixed_bias = allow_mixed_bias,
    standardized_coefficients = standardized_coefficients
  )
  .print_prior_formula(object, selected, standardized_coefficients)
}

.select_plot_prior_entry <- function(object, entry, allow_mixed_bias = FALSE,
                                     standardized_coefficients = TRUE) {

  priors            <- object[["priors"]]
  parameter         <- entry[["parameter"]]
  source            <- entry[["source"]]
  term              <- entry[["term"]]
  formula_parameter <- entry[["formula_parameter"]]

  if (identical(source, "outcome")) {
    prior <- priors[["outcome"]][[parameter]]
    if (is.null(prior)) {
      stop(sprintf("Unknown outcome prior parameter '%s'.", parameter), call. = FALSE)
    }
    return(list(
      prior             = prior,
      label             = parameter,
      source            = source,
      term              = term,
      formula_parameter = formula_parameter
    ))
  }

  if (source %in% c("mods", "location")) {
    return(.select_plot_prior_term(
      prior_list        = priors[[source]],
      term              = term,
      argument          = "parameter",
      source            = source,
      label             = parameter,
      formula_parameter = formula_parameter
    ))
  }

  if (identical(source, "scale")) {
    scale_priors <- priors[["scale"]]
    if (inherits(scale_priors, "RoBMA_scale_priors")) {
      prior_list <- scale_priors[[formula_parameter]]
    } else {
      prior_list <- scale_priors
    }
    return(.select_plot_prior_term(
      prior_list        = prior_list,
      term              = term,
      argument          = "parameter",
      source            = source,
      label             = parameter,
      formula_parameter = formula_parameter
    ))
  }

  if (identical(source, "bias")) {
    prior <- .select_plot_prior_bias(
      prior            = priors[["outcome"]][["bias"]],
      parameter        = parameter,
      allow_mixed_bias = allow_mixed_bias
    )
    return(list(
      prior             = prior,
      label             = parameter,
      source            = source,
      term              = term,
      formula_parameter = formula_parameter
    ))
  }

  if (identical(source, "random")) {
    return(.select_plot_prior_random(
      object, entry, standardized_coefficients
    ))
  }

  stop(sprintf("Unknown prior source '%s'.", source), call. = FALSE)
}

.select_plot_prior_term <- function(prior_list, term, argument, source,
                                    label,
                                    formula_parameter = NA_character_) {

  if (is.null(prior_list)) {
    stop(sprintf("The '%s' argument can only be used when the object contains the corresponding priors.", argument), call. = FALSE)
  }

  if (!term %in% names(prior_list)) {
    stop(sprintf(
      "The specified '%s' term '%s' is not available. Available terms are: %s.",
      argument,
      term,
      paste0("'", names(prior_list), "'", collapse = ", ")
    ), call. = FALSE)
  }

  return(list(
    prior             = prior_list[[term]],
    label             = label,
    source            = source,
    term              = term,
    formula_parameter = formula_parameter
  ))
}

.select_plot_prior_bias <- function(prior, parameter, allow_mixed_bias = FALSE) {

  if (.prior_has_phacking(prior)) {
    .selection_stop_phacking_deferred()
  }

  if (!BayesTools::is.prior.mixture(prior)) {
    if (parameter == "bias" ||
        (parameter == "omega" && .prior_has_selection(prior)) ||
        (parameter == "PET" && BayesTools::is.prior.PET(prior)) ||
        (parameter == "PEESE" && BayesTools::is.prior.PEESE(prior))) {
      return(prior)
    }

    stop(sprintf("The publication-bias prior does not contain a '%s' component.", parameter), call. = FALSE)
  }

  has_weightfunction <- any(vapply(prior, .prior_has_selection, logical(1)))
  has_petpeese       <- any(vapply(prior, function(x) BayesTools::is.prior.PET(x) || BayesTools::is.prior.PEESE(x), logical(1)))

  if (parameter == "bias") {
    if (has_weightfunction && has_petpeese) {
      if (!allow_mixed_bias) {
        stop(
          "The publication-bias prior mixes weight-function and PET-PEESE components. ",
          "Use parameter = 'omega', 'PET', or 'PEESE' to plot one component type.",
          call. = FALSE
        )
      }
    }
    return(prior)
  }

  keep <- switch(
    parameter,
    "omega" = vapply(prior, .prior_has_selection, logical(1)),
    "PET"   = vapply(prior, BayesTools::is.prior.PET, logical(1)),
    "PEESE" = vapply(prior, BayesTools::is.prior.PEESE, logical(1))
  )

  if (!any(keep)) {
    stop(sprintf("The publication-bias prior does not contain a '%s' component.", parameter), call. = FALSE)
  }

  selected <- unclass(prior)[keep]
  if (length(selected) == 1) {
    return(selected[[1]])
  }

  class(selected) <- c("prior", "prior.mixture")
  attr(selected, "components")    <- rep("alternative", length(selected))
  attr(selected, "prior_weights") <- rep(1, length(selected))

  return(selected)
}

.select_print_prior_all <- function(object, standardized_coefficients = TRUE) {

  catalog  <- .brma_parameter_catalog(object)
  catalog  <- catalog[catalog[["source"]] != "random", , drop = FALSE]
  catalog  <- catalog[!duplicated(catalog[["parameter"]]), , drop = FALSE]
  if (any(catalog[["source"]] == "bias" & catalog[["parameter"]] == "bias")) {
    catalog <- catalog[
      !(catalog[["source"]] == "bias" & catalog[["parameter"]] != "bias"),
      ,
      drop = FALSE
    ]
  }
  selected <- list()

  for (i in seq_len(nrow(catalog))) {
    entry          <- as.list(catalog[i, , drop = FALSE])
    selected_entry <- .select_plot_prior_entry(
      object           = object,
      entry            = entry,
      allow_mixed_bias = TRUE
    )
    if (is.null(selected_entry[["prior"]])) {
      next
    }
    selected[[selected_entry[["label"]]]] <- selected_entry
  }

  outcome <- object[["priors"]][["outcome"]]
  for (parameter in setdiff(names(outcome), c(names(selected),
                                              .plot_prior_auxiliary_outcome_priors()))) {
    if (BayesTools::is.prior(outcome[[parameter]])) {
      selected[[parameter]] <- .select_plot_prior_entry(
        object,
        list(parameter = parameter, source = "outcome", term = parameter,
             formula_parameter = NA_character_)
      )
    }
  }

  # the location priors (mu, or the intercept and terms of the moderator
  # formula) come first, then tau, then the scale formula priors, then the other
  # parameters, as in 4.0.0 (a stable reorder of the catalog order)
  block <- vapply(selected, function(entry) {
    if (identical(entry[["label"]], "mu") ||
        entry[["source"]] %in% c("mods", "location")) {
      1L
    } else if (identical(entry[["label"]], "tau")) {
      2L
    } else if (identical(entry[["source"]], "scale")) {
      3L
    } else {
      4L
    }
  }, integer(1))
  selected <- selected[order(block, seq_along(selected))]

  if (.has_print_prior_random(object)) {
    selected[["random"]] <- .select_print_prior_random(object, standardized_coefficients)
  }
  selected <- lapply(selected, function(entry) .print_prior_formula(object, entry, standardized_coefficients))

  return(selected)
}

.has_print_prior_random <- function(object) {

  inherits(object[["priors"]][["random"]], "prior_random")
}

.select_print_prior_random <- function(object, standardized_coefficients = TRUE) {

  if (!.has_print_prior_random(object)) {
    stop(
      "The specified parameter 'random' is not available. ",
      "The object does not contain random-effect priors.",
      call. = FALSE
    )
  }
  if (!standardized_coefficients) {
    design <- .fitted_formula_design(object, "mu")
    scaled <- names(.prior_formula_scale(object, design))
    # Index structures (e.g. HAR) keep their index, even when the same column
    # is a scaled fixed moderator. Only coefficient blocks transform.
    scaled_block <- vapply(design[["random_effects"]], function(term) {
      if (!term[["structure"]] %in% c("id", "diag", "us")) return(FALSE)
      variables <- unlist(.random_term_model_term_variables(term), use.names = FALSE)
      any(paste0(design[["parameter"]], "_", variables) %in% scaled)
    }, logical(1))
    if (any(scaled_block)) {
      stop("The random-effect specification records priors on the fitted predictor scale. ",
           "Select an individual random-effect quantity for its original-scale prior, ",
           "or use 'standardized_coefficients = TRUE' for the specification.", call. = FALSE)
    }
  }

  list(
    prior             = object[["priors"]][["random"]],
    label             = "random",
    source            = "random",
    term              = "random",
    formula_parameter = NA_character_
  )
}

# Print the same law that plot_transformed_prior() renders, including for
# prior-only objects. Unchanged coordinates keep their declared priors.
.print_prior_formula <- function(object, selected, standardized_coefficients) {

  project <- .plot_prior_factor_term(selected)
  if (!selected[["source"]] %in% c("mods", "location", "scale") ||
      (!project && (standardized_coefficients || !isTRUE(.standardize_continuous_predictors(object))))) {
    return(selected)
  }
  info <- .plot_prior_formula_info(object, selected, include_unscaled = project)
  if (is.null(info)) {
    return(selected)
  }
  target <- BayesTools::JAGS_parameter_names(selected[["label"]])
  if (!target %in% info[["column_names"]]) {
    if (!standardized_coefficients) {
      .plot_prior_check_coordinates_unchanged(info, target, selected, operation = "print")
    }
    if (!project) return(selected)
  }
  law <- BayesTools::transformed_prior_density(
    prior_list = info[["prior_list"]], column_names = info[["column_names"]],
    formula_scale = if (!standardized_coefficients) info[["formula_scale"]],
    parameter = target, omit_identity = TRUE,
    factor_levels = project
  )
  if (is.null(law)) {
    return(selected)
  }
  selected[["prior"]] <- law
  if (inherits(law, "factor_prior_densities")) {
    if (any(lengths(info[["formula_scale"]]) > 0L)) {
      selected[["factor_scale"]] <- if (standardized_coefficients) "fitted" else "original"
    }
  } else {
    selected[["derivation"]] <- .print_prior_formula_derivation(law, selected[["label"]], info[["prior_list"]])
  }
  selected
}

.print_prior_formula_derivation <- function(law, label, prior_list) {

  label <- BayesTools::format_parameter_names(label)
  transform <- attr(law, "formula_coefficient_transform", exact = TRUE)
  target    <- attr(law, "formula_coefficient_target", exact = TRUE)
  row       <- match(target, transform[["targets"]][["target"]])
  map       <- transform[["targets"]][["map_type"]][row]
  if (length(map) == 1L && map %in% c("affine", "exp_affine")) {
    weights <- transform[["matrix"]][target, ]
    weights <- weights[weights != 0]
    sources <- names(weights)
    if (length(sources) && all(sources %in% names(prior_list))) {
      source_labels <- paste0(BayesTools::format_parameter_names(sources), " [fitted]")
      terms <- source_labels
      logged <- transform[["source_transforms"]][sources] == "log"
      terms[logged] <- paste0("log(", terms[logged], ")")
      scaled <- abs(weights) != 1
      terms[scaled] <- paste(format(abs(weights[scaled]), digits = 8, trim = TRUE), "*", terms[scaled])
      signs <- ifelse(weights < 0, " - ", " + ")
      signs[1L] <- if (weights[1L] < 0) "-" else ""
      expression <- paste0(signs, terms, collapse = "")
      if (identical(transform[["output_transforms"]][[target]], "exp")) {
        expression <- paste0("exp(", expression, ")")
      }
      return(list(
        header  = paste0(label, " [original] = ", expression),
        sources = stats::setNames(prior_list[sources], source_labels)
      ))
    }
  }
  # For a state-dependent transform or an indexed projection, the law
  # already contains the resulting measure. Print it without assigning
  # a scalar source prior or an affine formula to that quantity.
  list(header = paste0(label, " [original]"), show_measure = TRUE, sources = list())
}

.print_prior_object <- function(x, label = NULL, indent = "", ...) {

  dots <- list(...)
  silent <- isTRUE(dots[["silent"]])
  dots[["silent"]] <- TRUE

  output <- do.call(print, c(list(x = x), dots))

  if (!silent) {
    # a prior under its label is indented below it (and below `indent`); a
    # prior without a label is printed as the text BayesTools gives it
    if (!is.null(label)) {
      output <- paste(output, collapse = "\n")
      output <- unlist(strsplit(output, "\n", fixed = TRUE), use.names = FALSE)
      output <- paste(paste0(indent, "  ", output), collapse = "\n")
      cat(indent, label, ":\n", sep = "")
    }
    cat(output, "\n", sep = "")
  }

  return(invisible(x))
}

.plot_prior_factor_term <- function(selected) {

  prior <- selected[["prior"]]
  BayesTools::is.prior.factor(prior) ||
    inherits(prior, c("prior.factor_mixture", "prior.factor_spike_and_slab"))
}

.plot_prior_formula <- function(object, selected, plot_type, dots, standardized_coefficients) {

  if (!(selected[["source"]] %in% c("mods", "location", "scale"))) {
    return(NULL)
  }

  project <- .plot_prior_factor_term(selected)
  if (!project && !isTRUE(.standardize_continuous_predictors(object))) {
    return(NULL)
  }

  formula_info <- .plot_prior_formula_info(
    object   = object,
    selected = selected,
    include_unscaled = project
  )

  if (is.null(formula_info)) {
    return(NULL)
  }

  # The formula columns are named as BayesTools names formula terms.
  parameter <- BayesTools::JAGS_parameter_names(selected[["label"]])
  if (!parameter %in% formula_info[["column_names"]]) {
    # A multi-coordinate term can use its fitted design on unchanged units.
    if (!standardized_coefficients) {
      .plot_prior_check_coordinates_unchanged(formula_info, parameter, selected)
    }
    if (!project) return(NULL)
  }

  n_points <- if (!is.null(dots[["n_points"]])) dots[["n_points"]] else 1000
  BayesTools::check_int(n_points, "n_points", lower = 2)

  par_name <- dots[["par_name"]]
  plot_dots <- dots
  plot_dots[c(
    "par_name", "n_points", "n_samples", "force_samples", "x_range_quant",
    "individual", "show_figures", "rescale_x", "transformation",
    "transformation_arguments", "transformation_settings"
  )] <- NULL

  plot <- do.call(
    BayesTools::plot_transformed_prior,
    c(
      list(
        prior_list               = formula_info[["prior_list"]],
        column_names             = formula_info[["column_names"]],
        formula_scale            = if (!standardized_coefficients) formula_info[["formula_scale"]],
        parameter                = parameter,
        factor_levels            = project,
        n_points                 = n_points,
        x_range                  = dots[["xlim"]],
        transformation           = dots[["transformation"]],
        transformation_arguments = dots[["transformation_arguments"]],
        transformation_settings  = if (!is.null(dots[["transformation_settings"]])) {
          dots[["transformation_settings"]]
        } else {
          FALSE
        },
        plot_type                = plot_type,
        par_name                 = par_name
      ),
      plot_dots
    )
  )

  return(plot)
}

# A term with several fitted coordinates ('<coefficient>[k]', e.g., a factor
# with three or more levels) is plotted as its fitted prior. That is its
# original-scale prior only when the standardization leaves every coordinate
# unchanged (transformed_prior_density(omit_identity = TRUE) returns NULL for an identity
# transform): a factor next to its interaction with a standardized predictor
# is shifted by the interaction coordinates, and an interaction with a
# standardized predictor is rescaled, so the original-scale coordinates are
# not the fitted prior. Those requests stop with the original-scale
# refusal of qCMDE/IWMDE requests (class "RoBMA_density_method_original_scale"
# and its parent) instead of showing the standardized prior.
.plot_prior_check_coordinates_unchanged <- function(
    formula_info, parameter, selected, operation = "plot") {

  column_names <- formula_info[["column_names"]]
  prefix       <- paste0(parameter, "[")
  coordinates  <- column_names[
    startsWith(column_names, prefix) &
      grepl("^[0-9]+\\]$", substring(column_names, nchar(prefix) + 1L))
  ]
  if (!length(coordinates)) {
    stop("The formula design has no coordinates for prior term '",
         selected[["term"]], "'.", call. = FALSE)
  }

  for (coordinate in coordinates) {
    transformed <- BayesTools::transformed_prior_density(
      prior_list    = formula_info[["prior_list"]],
      column_names  = column_names,
      formula_scale = formula_info[["formula_scale"]],
      parameter     = coordinate,
      omit_identity = TRUE
    )
    if (!is.null(transformed)) {
      .iwmde_stop_unavailable(.iwmde_unavailable(
        reason = paste0(
          "The original-scale prior of '", selected[["term"]], "' is ",
          "unavailable: the standardization of continuous predictors changes ",
          "its fitted coordinates (for a factor, through its interaction ",
          "with a standardized predictor). Use ",
          "'standardized_coefficients = TRUE' to ", operation, " the prior on the ",
          "standardized scale."
        ),
        type   = "original_scale"
      ))
    }
  }

  return(invisible(NULL))
}

.plot_prior_formula_info <- function(object, selected, include_unscaled = FALSE) {

  source    <- selected[["source"]]
  parameter <- selected[["formula_parameter"]]
  if (is.null(parameter) || is.na(parameter) || !nzchar(parameter)) {
    parameter <- .fitted_formula_parameter(source)
  }
  design    <- .fitted_formula_design(
    object    = object,
    parameter = parameter,
    required  = TRUE
  )

  formula_scale <- .prior_formula_scale(object, design)
  if (is.null(formula_scale) && !include_unscaled) {
    return(NULL)
  }

  # The formula scaling that carries the fitted design transforms the
  # coefficients to the original predictor scale; BayesTools transforms the
  # fitted coefficient coordinates of that design.
  return(list(
    prior_list    = if(!is.null(object[["fit"]])) attr(object[["fit"]], "prior_list", exact = TRUE) else
      c(design[["prior_list"]], .create_fit_priors(object[["data"]], object[["priors"]])),
    column_names  = .plot_prior_formula_coordinates(design),
    formula_scale = if (!is.null(formula_scale)) stats::setNames(list(formula_scale), parameter)
  ))
}

.prior_formula_scale <- function(object, design) {

  scales <- design[["formula_scale"]]
  if (!is.null(object[["fit"]])) {
    fitted <- attr(object[["fit"]], "formula_scale", exact = TRUE)[[design[["parameter"]]]]
    if (!identical(fitted, scales)) {
      .stop_refit_required("The fitted predictor scales disagree with the formula design. ",
        "Refit the model with the current RoBMA/BayesTools build.")
    }
  }
  scales
}

# The fitted coefficient coordinates of the fixed coefficients of a formula
# design (point priors included): a term with one design column is its
# coefficient, a term with several columns (e.g., a factor with three or
# more levels) the coordinates '<coefficient>[k]'.
.plot_prior_formula_coordinates <- function(design) {

  model_terms   <- design[["model_terms"]]
  has_intercept <- attr(design[["terms"]], "intercept") == 1
  n_columns     <- tabulate(
    design[["assign"]] + as.integer(has_intercept),
    nbins = length(model_terms)
  )
  names(n_columns) <- BayesTools::JAGS_parameter_names(
    model_terms,
    formula_parameter = design[["parameter"]]
  )

  coordinates <- lapply(names(design[["prior_list"]]), function(coefficient) {
    columns <- n_columns[coefficient]
    if (!is.na(columns) && columns > 1L) {
      return(paste0(coefficient, "[", seq_len(columns), "]"))
    }
    coefficient
  })

  return(unlist(coordinates, use.names = FALSE))
}

.use_plot_prior_list_dispatch <- function(prior) {

  if (.is_prior_phacking(prior) || .prior_has_phacking(prior)) {
    .selection_stop_phacking_deferred()
  }

  return(
    (
      BayesTools::is.prior.factor(prior) &&
        !BayesTools::is.prior.mixture(prior) &&
        (BayesTools::is.prior.meandif(prior) || BayesTools::is.prior.orthonormal(prior))
    ) ||
      .is_prior_bias_kernel(prior)
  )
}

.prior_mixture_plot_list <- function(prior) {

  prior_list  <- unclass(prior)
  prior_names <- names(prior_list)

  attributes(prior_list) <- NULL
  names(prior_list)     <- prior_names

  return(prior_list)
}

.check_plot_prior_name <- function(x, argument) {

  if (!is.character(x) || length(x) != 1 || is.na(x) || !nzchar(x)) {
    stop(sprintf("The '%s' argument must be a single non-empty character string.", argument), call. = FALSE)
  }

  return(invisible(TRUE))
}
