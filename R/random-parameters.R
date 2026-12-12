# Internal semantic random-parameter extraction.

.brma_random_parameter_io_quantity_map <- function() {

  c(
    sd         = "tau",
    var        = "tau2",
    sd_total   = "tau_total",
    var_total  = "tau2_total",
    sd_common  = "tau_common",
    var_common = "tau2_common",
    cor        = "rho",
    cor_total  = "rho_total",
    var_prop   = "tau2_prop",
    sd_mult    = "tau_mult",
    var_mult   = "tau2_mult"
  )
}


.brma_random_parameter_io_quantity <- function(quantity) {

  map <- .brma_random_parameter_io_quantity_map()
  out <- unname(map[quantity])
  out[is.na(out)] <- quantity[is.na(out)]
  out
}


# Label parts of random-effect catalog quantities under RoBMA's quantity names
# (tau for sd, rho for cor, ...).
.brma_random_parameter_io_parts <- function(label_parts) {

  lapply(label_parts, function(parts) {
    if (is.null(parts) || is.null(parts[["random"]])) {
      .stop_refit_required(
        "Random-effect catalog quantities have no random-effect label parts. ",
        "Refit the model with the current RoBMA/BayesTools build."
      )
    }
    parts[["random"]][["quantity"]] <- .brma_random_parameter_io_quantity(
      parts[["random"]][["quantity"]]
    )
    parts
  })
}


# RoBMA names of random-effect catalog quantities, rendered from their label
# parts: the selector ('(mu) study: tau(intercept)') or the label, displayed
# without the formula prefix ('study: tau').
.brma_random_parameter_io_labels <- function(quantities,
                                             type = c("selector", "label")) {

  type <- match.arg(type)
  if (nrow(quantities) == 0L) {
    return(character())
  }

  BayesTools::parameter_labels(
    .brma_random_parameter_io_parts(quantities[["label_parts"]]),
    style          = "table",
    formula_prefix = identical(type, "selector"),
    simplify       = identical(type, "label")
  )
}


# Aliases of one random-effect catalog quantity under RoBMA's quantity names:
# the quantity's catalog aliases rendered from their label parts under RoBMA's
# vocabulary (including the pairwise aliases of the shared correlation of cs()
# and hcs() blocks), with their simplification flags.
.brma_random_parameter_io_aliases <- function(catalog, quantity_id) {

  aliases <- catalog[["aliases"]]
  aliases <- aliases[aliases[["quantity_id"]] == quantity_id, , drop = FALSE]

  data.frame(
    alias      = BayesTools::parameter_labels(
      aliases,
      style      = "table",
      vocabulary = .brma_random_parameter_io_quantity_map()
    ),
    simplified = aliases[["simplified"]],
    stringsAsFactors = FALSE
  )
}

.brma_random_parameter_supported_quantities <- function() {

  quantities <- names(.brma_random_parameter_io_quantity_map())
  # Keep the existing supported-quantity order, with the SD multiplier last.
  quantities[order(quantities == "sd_mult")]
}

.brma_random_parameter_bundle <- function(
    object, standardized_coefficients = FALSE, chains = FALSE,
    prior = FALSE, n_prior_samples = 10000L, seed = NULL,
    selections = NULL) {

  fit <- object[["fit"]]
  if (!.is_random(object) || is.null(fit)) {
    return(list(
      samples = matrix(numeric(), nrow = 0L, ncol = 0L),
      specs   = .brma_random_parameter_empty_specs(),
      priors  = list()
    ))
  }

  if (prior) {
    raw_samples <- BayesTools::transform_prior_samples(
      fit           = fit,
      n_samples     = n_prior_samples,
      seed          = seed,
      formula_scale = list()
    )
    extracted <- .brma_random_parameter_extract_fit(
      fit                       = .brma_random_parameter_fit_with_samples(
        fit,
        coda::mcmc.list(coda::mcmc(raw_samples))
      ),
      standardized_coefficients = standardized_coefficients,
      selections                = selections
    )
    extracted[["raw_samples"]] <- raw_samples
    return(extracted)
  }

  if (!chains) {
    return(.brma_random_parameter_extract_fit(
      fit                       = fit,
      standardized_coefficients = standardized_coefficients,
      selections                = selections
    ))
  }

  raw_chains <- coda::as.mcmc.list(fit)
  extracted  <- lapply(raw_chains, function(chain) {
    .brma_random_parameter_extract_fit(
      fit = .brma_random_parameter_fit_with_samples(
        fit,
        coda::mcmc.list(chain)
      ),
      standardized_coefficients = standardized_coefficients,
      selections                = selections
    )
  })
  specs <- extracted[[1L]][["specs"]]
  if (any(vapply(extracted, function(x) {
      !identical(x[["specs"]][["parameter"]], specs[["parameter"]])
    }, logical(1)))) {
    stop("Random-parameter columns differ across MCMC chains.", call. = FALSE)
  }

  semantic_chains <- lapply(seq_along(raw_chains), function(i) {
    chain <- raw_chains[[i]]
    coda::mcmc(
      extracted[[i]][["samples"]],
      start = stats::start(chain),
      end   = stats::end(chain),
      thin  = coda::thin(chain)
    )
  })

  samples <- coda::mcmc.list(semantic_chains)
  BayesTools::posterior_metadata(samples, "undefined_draws") <-
    BayesTools::posterior_metadata(extracted[[1L]][["samples"]], "undefined_draws")

  list(
    samples = samples,
    specs   = specs,
    priors  = extracted[[1L]][["priors"]]
  )
}

# Draws of a quantity declared as possibly undefined (an original-scale
# correlation with a zero SD; 'undefined_draws' metadata of the extracted
# samples) are left out where the quantity is undefined. Any other missing
# draw is an error. Returns the mask of defined draws.
.brma_random_parameter_defined_draws <- function(values, samples, label) {

  defined <- !is.na(values)
  if (all(defined)) {
    return(defined)
  }
  if (is.null(BayesTools::posterior_metadata(samples, "undefined_draws"))) {
    stop(
      "The draws of random-effect quantity '", label, "' contain missing ",
      "values. Missing draws are accepted only for quantities declared as ",
      "possibly undefined (original-scale random-effect correlations).",
      call. = FALSE
    )
  }
  if (!any(defined)) {
    stop(
      "Random-effect quantity '", label, "' is undefined in every draw.",
      call. = FALSE
    )
  }

  return(defined)
}

# Footnote for results computed over the defined draws only.
.brma_random_parameter_defined_footnote <- function(label, samples,
                                                    posterior_defined,
                                                    prior_defined = NULL) {

  counts <- function(defined, what) {
    if (is.null(defined)) return(NULL)
    if (is.list(defined)) {
      if (defined[["defined"]] == defined[["eligible"]]) return(NULL)
      return(paste(defined[["defined"]], "of", defined[["eligible"]], what, "draws"))
    }
    if (all(defined)) return(NULL)
    paste(sum(defined), "of", length(defined), what, "draws")
  }
  parts <- c(
    counts(posterior_defined, "posterior"),
    counts(prior_defined, "prior")
  )
  if (length(parts) == 0L) {
    return(NULL)
  }
  reason <- BayesTools::posterior_metadata(samples, "undefined_draws")
  condition <- switch(unname(reason[[1L]]),
    correlation = "where the correlation is defined, i.e. both SDs are positive.",
    positive_block_variance = "where the block variance is positive.",
    "where the quantity is defined.")

  paste0(
    label, ": computed from ", paste(parts, collapse = " and "), " ",
    condition
  )
}

.brma_random_parameter_extract_fit <- function(
    fit, standardized_coefficients = FALSE, selections = NULL) {

  if (is.null(selections)) {
    # Standardized coefficients are the fitted scale: the catalog of the
    # fitted scale describes the fitted coordinates of the blocks with scaled
    # predictors, the catalog of the fit their original scale.
    catalog    <- BayesTools::parameter_catalog(
      fit, transform_scaled = !standardized_coefficients, apply_modifiers = FALSE
    )
    quantities <- catalog[["quantities"]]
    supported  <- .brma_random_parameter_supported_quantities()
    keep <- startsWith(quantities[["role"]], "random_") &
      !quantities[["internal"]] &
      quantities[["status"]] != "unavailable" &
      quantities[["quantity"]] %in% supported
    quantities <- quantities[keep, , drop = FALSE]
    selections <- lapply(seq_len(nrow(quantities)), function(i) {
      BayesTools::parameter_catalog_resolve(
        catalog,
        alias     = quantities[["canonical_name"]][i],
        namespace = quantities[["namespace"]][i]
      )
    })
  } else {
    valid <- is.list(selections) && length(selections) > 0L &&
      all(vapply(
        selections,
        inherits,
        logical(1),
        what = "BayesTools_parameter_selection"
      ))
    if (!valid) {
      stop("Random-parameter selections are invalid.", call. = FALSE)
    }
    quantities <- do.call(rbind, lapply(
      selections,
      `[[`,
      "quantities"
    ))
  }
  n_draws <- sum(vapply(coda::as.mcmc.list(fit), nrow, integer(1)))
  if (nrow(quantities) == 0L) {
    return(list(
      samples = matrix(numeric(), nrow = n_draws, ncol = 0L),
      specs   = .brma_random_parameter_empty_specs(),
      priors  = list()
    ))
  }

  model_samples <- NULL
  # A positive-variance share lets the catalogue inspect the actual draw
  # carrier for optional SD monitors. Its stored dependencies alone cannot
  # decide which coordinates a replay supplies.
  fixed_dependencies <- quantities[["definedness"]] != "positive_block_variance"
  if (sum(fixed_dependencies) > 1L) {
    dependencies <- unique(unlist(lapply(
      quantities[["extraction_key"]][fixed_dependencies],
      `[[`,
      "dependencies"
    ), use.names = FALSE))
    model_samples <- if (length(dependencies) > 0L) {
      as.matrix(BayesTools::JAGS_materialize_draws(
        fit,
        parameters       = dependencies,
        include_internal = TRUE
      ))
    } else {
      matrix(
        numeric(),
        nrow = n_draws,
        ncol = 0L,
        dimnames = list(NULL, character())
      )
    }
  }
  draws <- lapply(selections, function(selection) {
    BayesTools::parameter_draws(
      fit,
      selection,
      model_samples = if (all(selection[["quantities"]][["definedness"]] != "positive_block_variance")) model_samples
    )
  })
  samples <- do.call(cbind, lapply(draws, as.matrix))
  parameter_names <- .brma_random_parameter_io_labels(quantities, "selector")
  colnames(samples) <- parameter_names
  # Quantities that can be undefined in some draws (original-scale
  # correlations with a zero SD) keep parameter_draws()' declaration, by
  # column, so that consumers accept only these missing draws.
  undefined <- unlist(lapply(seq_along(draws), function(i) {
    declared <- BayesTools::posterior_metadata(draws[[i]], "undefined_draws")
    if (is.null(declared)) {
      return(NULL)
    }
    stats::setNames(unname(declared[[1L]]), parameter_names[[i]])
  }))
  if (length(undefined) > 0L) {
    BayesTools::posterior_metadata(samples, "undefined_draws") <- undefined
  }
  specs  <- .brma_random_parameter_specs(quantities)
  specs[["display_transform"]] <- I(lapply(selections, function(selection) {
    BayesTools::parameter_transform(fit, selection)
  }))
  priors <- stats::setNames(
    rep(list(NULL), nrow(quantities)),
    parameter_names
  )

  list(samples = samples, specs = specs, priors = priors)
}

.brma_random_parameter_specs <- function(quantities) {

  keys <- quantities[["extraction_key"]]
  key_string <- function(key, field) {
    value <- key[[field]]
    if (is.null(value) || length(value) != 1L || is.na(value)) "" else
      as.character(value)
  }
  key_number <- function(key, field) {
    value <- key[[field]]
    if (is.null(value) || length(value) != 1L || is.na(value)) NA_real_ else
      as.numeric(value)
  }
  key_logical <- function(key, field) {
    value <- key[[field]]
    is.logical(value) && length(value) == 1L && !is.na(value) && value
  }
  specs <- data.frame(
    parameter          = .brma_random_parameter_io_labels(quantities, "selector"),
    standard           = BayesTools::random_effects_standard_quantities(quantities),
    label              = .brma_random_parameter_io_labels(quantities, "label"),
    formula_parameter  = quantities[["formula_parameter"]],
    block              = vapply(keys, key_string, character(1), field = "random_block"),
    grouping           = "",
    structure          = "",
    allocation         = vapply(
      keys,
      key_string,
      character(1),
      field = "allocation_label"
    ),
    random_component   = quantities[["component"]],
    owner_type         = quantities[["owner_type"]],
    owner_name         = quantities[["owner_name"]],
    quantity           = quantities[["quantity"]],
    scale_role         = quantities[["scale_role"]],
    parent_quantity_id = quantities[["parent_quantity_id"]],
    status             = quantities[["status"]],
    allocation_index   = vapply(keys, key_number, numeric(1), field = "index"),
    evaluator          = vapply(keys, key_string, character(1), field = "evaluator"),
    allocation_derived = vapply(
      keys,
      key_logical,
      logical(1),
      field = "allocation_derived"
    ),
    source_type        = quantities[["source_type"]],
    stringsAsFactors  = FALSE,
    check.names       = FALSE
  )
  specs[["arguments"]]         <- I(quantities[["arguments"]])
  specs[["source_parameter"]]  <- vapply(
    keys, key_string, character(1), field = "source_parameter"
  )
  specs[["source_prior_name"]] <- vapply(
    keys, key_string, character(1), field = "source_prior"
  )
  specs[["source_transform"]]  <- vapply(
    keys, key_string, character(1), field = "source_transform"
  )
  specs[["source_scale"]]      <- vapply(
    keys, key_number, numeric(1), field = "source_scale"
  )
  specs
}

.brma_random_parameter_empty_specs <- function() {

  data.frame(
    parameter         = character(),
    standard          = logical(),
    label             = character(),
    formula_parameter = character(),
    block             = character(),
    grouping          = character(),
    structure         = character(),
    allocation        = character(),
    random_component  = character(),
    owner_type        = character(),
    owner_name        = character(),
    quantity          = character(),
    scale_role        = character(),
    parent_quantity_id = character(),
    status            = character(),
    allocation_index  = numeric(),
    evaluator         = character(),
    allocation_derived = logical(),
    arguments         = I(list()),
    source_type       = character(),
    source_parameter  = character(),
    source_prior_name = character(),
    source_transform  = character(),
    source_scale      = numeric(),
    display_transform = I(list()),
    stringsAsFactors  = FALSE,
    check.names       = FALSE
  )
}

# The constant c of an original-scale random-effect SD (variance) that is c
# times the fitted SD (c^2 times the fitted variance), as its catalog key
# declares it: the finite positive 'source_scale' of a composite SD or
# variance of a block with a scaled predictor ('random_sd'/'random_var'),
# allocation-derived or gate-only. NA for other quantities, including the
# composite quantities of fits whose stored key predates this declaration.
.brma_random_parameter_rescaled_scale <- function(spec) {

  scale    <- spec[["source_scale"]]
  rescaled <- identical(spec[["source_type"]], "composite") &&
    (identical(spec[["quantity"]], "sd") &&
       identical(spec[["source_transform"]], "random_sd") ||
     identical(spec[["quantity"]], "var") &&
       identical(spec[["source_transform"]], "random_var")) &&
    is.numeric(scale) && length(scale) == 1L && is.finite(scale) && scale > 0

  if (rescaled) scale else NA_real_
}

.brma_random_parameter_design_term <- function(formula_design, spec) {

  if (!is.list(formula_design)) {
    return(NULL)
  }
  designs <- Filter(function(design) {
    .brma_random_parameter_metadata_matches(
      design[["parameter"]],
      spec[["formula_parameter"]]
    )
  }, formula_design)
  terms <- unlist(lapply(designs, `[[`, "random_effects"), recursive = FALSE)
  terms <- Filter(function(term) {
    block_match <- .brma_random_parameter_metadata_matches(
      term[["block_name"]],
      spec[["block"]]
    )
    grouping <- spec[["grouping"]]
    grouping_match <- !is.character(grouping) || length(grouping) != 1L ||
      is.na(grouping) || !nzchar(grouping) ||
      .brma_random_parameter_metadata_matches(term[["group_label"]], grouping)
    block_match && grouping_match
  }, terms)

  if (length(terms) == 1L) terms[[1L]] else NULL
}


.brma_random_parameter_design_allocation <- function(formula_design, spec) {

  allocation_name <- spec[["allocation"]]
  if (!is.list(formula_design) || !is.character(allocation_name) ||
      length(allocation_name) != 1L || is.na(allocation_name) ||
      !nzchar(allocation_name)) {
    return(NULL)
  }
  designs <- Filter(function(design) {
    .brma_random_parameter_metadata_matches(
      design[["parameter"]],
      spec[["formula_parameter"]]
    )
  }, formula_design)
  design_allocations <- unlist(
    lapply(designs, `[[`, "random_allocations"),
    recursive = FALSE
  )
  terms <- unlist(lapply(designs, `[[`, "random_effects"), recursive = FALSE)
  term_allocations <- unlist(lapply(terms, function(random_term) {
    binding <- random_term[["sd_binding"]]
    if (is.null(binding)) list() else binding[["allocations"]]
  }), recursive = FALSE)
  allocations <- c(term_allocations, design_allocations)
  if (length(allocations) == 0L) {
    return(NULL)
  }
  keys <- vapply(allocations, function(allocation) {
    value <- allocation[["label"]]
    if (is.null(value)) "" else value
  }, character(1))
  allocations <- allocations[!duplicated(keys)]
  matches <- vapply(allocations, function(allocation) {
    identical(allocation[["label"]], allocation_name)
  }, logical(1))

  if (sum(matches) == 1L) allocations[[which(matches)]] else NULL
}


.brma_random_parameter_allocation_index <- function(spec, allocation) {

  index <- spec[["allocation_index"]]
  if (!is.numeric(index) || length(index) != 1L || is.na(index) ||
      is.null(allocation)) {
    return(NA_integer_)
  }
  n_targets <- allocation[["n_targets"]]
  if (!is.numeric(n_targets) || length(n_targets) != 1L ||
      is.na(n_targets) || n_targets < 1L) {
    return(NA_integer_)
  }
  if (identical(spec[["quantity"]], "sd_mult") && index > n_targets) {
    index <- index - n_targets
  }
  if (index < 1L || index > n_targets) {
    return(NA_integer_)
  }

  as.integer(index)
}


.brma_random_parameter_normalize_components <- function(components, term) {

  components[components == "sd"]          <- "shared"
  components[components == "(Intercept)"] <- "intercept"

  index <- term[["structured_index"]]
  if (is.list(index) && length(index[["name"]]) == 1L &&
      length(index[["label"]]) == 1L &&
      !identical(index[["name"]], index[["label"]])) {
    replace <- components == index[["name"]] |
      startsWith(components, paste0(index[["name"]], "["))
    components[replace] <- paste0(
      index[["label"]],
      substr(
        components[replace],
        nchar(index[["name"]]) + 1L,
        nchar(components[replace])
      )
    )
  }

  components
}


.brma_random_parameter_metadata_matches <- function(value, target) {

  missing_value  <- is.null(value) || length(value) != 1L || is.na(value)
  missing_target <- is.null(target) || length(target) != 1L || is.na(target)
  if (missing_value || missing_target) {
    return(missing_value && missing_target)
  }
  identical(as.character(value), as.character(target))
}


.brma_random_parameter_fit_with_samples <- function(fit, samples) {

  BayesTools::JAGS_with_draws(fit, samples)
}

# The original fit retains the indicator and its declaring prior. The
# derived-draw view used for ordinary SD traces contains only the SD draws.
.brma_random_trace_prior_parameter <- function(object, entry) {

  priors   <- attr(object[["fit"]], "prior_list", exact = TRUE)
  owners   <- BayesTools::parameter_diagnostic_owner(object[["fit"]], entry[["selection"]])
  gates <- .random_inclusion_sd_names(object, quantity_ids = TRUE)
  gate_indicators <- names(gates)[gates == entry[["quantity_id"]]]
  probabilities <- .random_allocation_inclusion_indicators(priors)
  slab <- .random_slab_sd_names(object, quantity_ids = TRUE)
  slab_indicators <- names(slab)[slab == entry[["quantity_id"]]]
  owners <- unique(c(owners, names(probabilities)[probabilities %in% gate_indicators],
                     sub("_indicator$", "", slab_indicators)))
  if (length(owners) != 1L) {
    stop(structure(list(
      message = paste0("Random-effect parameter '", entry[["parameter"]],
                       "' has no unique sampled model indicator."),
      call = NULL, parameter = entry[["parameter"]]
    ), class = c("RoBMA_indicator_unavailable", "BayesTools_plot_condition",
                 "error", "condition")))
  }
  owners
}

.brma_random_parameter_diagnostic_fit <- function(
    object, parameter, standardized_coefficients = FALSE) {

  selected <- .brma_random_parameter_select(
    object                    = object,
    parameter                 = parameter,
    standardized_coefficients = standardized_coefficients,
    chains                    = TRUE
  )
  # The diagnostic density is bounded by the catalog's plotting limits.
  support <- .brma_random_parameter_support(selected, limits = TRUE)
  diagnostic_prior <- BayesTools::prior(
    distribution = "normal",
    parameters   = list(mean = 0, sd = 1),
    truncation   = list(lower = support[1L], upper = support[2L])
  )
  fit <- .brma_random_parameter_fit_with_samples(
    object[["fit"]],
    selected[["samples"]]
  )
  attr(fit, "prior_list") <- stats::setNames(
    list(diagnostic_prior),
    selected[["entry"]][["parameter"]]
  )

  list(
    fit       = fit,
    parameter = selected[["entry"]][["parameter"]],
    label     = selected[["spec"]][["label"]]
  )
}

# The catalog selection of the scale of the draws of a random-effect quantity.
# The catalog of a fit with scaled predictors describes the original scale of
# the SDs, variances, and correlations of their random effects (support,
# status, extraction); standardized coefficients are the fitted scale, whose
# catalog BayesTools builds from the same coordinates. The quantity identifiers
# do not depend on the scale.
.brma_random_parameter_scale_selection <- function(
    object, selection, standardized_coefficients = FALSE) {

  if (!standardized_coefficients) {
    return(selection)
  }
  quantity <- selection[["quantities"]]
  fitted   <- BayesTools::parameter_catalog_resolve(
    BayesTools::parameter_catalog(object[["fit"]], transform_scaled = FALSE, apply_modifiers = FALSE),
    alias     = quantity[["canonical_name"]],
    namespace = quantity[["namespace"]]
  )
  if (!identical(fitted[["quantity_id"]], selection[["quantity_id"]])) {
    stop(
      "Random-effect quantity '", quantity[["canonical_name"]],
      "' is not the same quantity on the fitted scale.",
      call. = FALSE
    )
  }

  fitted
}

.brma_random_parameter_select <- function(
    object, parameter, standardized_coefficients = FALSE,
    chains = FALSE, prior = FALSE, n_prior_samples = 10000L,
    seed = NULL, draws = TRUE) {

  entry <- .brma_parameter_select_entry(
    object    = object,
    parameter = parameter,
    component = "random"
  )
  # The quantity of the scale of the draws: the selection of the entry is that
  # of the original scale.
  entry[["selection"]] <- .brma_random_parameter_scale_selection(
    object, entry[["selection"]], standardized_coefficients
  )
  # Without draws ('draws = FALSE'), the spec of the quantity comes from its
  # resolved catalog entry alone, as the draws would carry it.
  if (!draws) {
    spec <- as.list(.brma_random_parameter_specs(
      entry[["selection"]][["quantities"]]
    )[1L, , drop = FALSE])
    if (!identical(spec[["parameter"]], entry[["parameter"]])) {
      stop(
        "Random-effect quantity '", entry[["parameter"]],
        "' is no longer available in the fitted draws.",
        call. = FALSE
      )
    }
    spec[["display_transform"]] <- BayesTools::parameter_transform(
      object[["fit"]], entry[["selection"]]
    )
    design <- .brma_random_parameter_design_spec(object, spec)
    return(list(
      entry                     = entry,
      spec                      = design[["spec"]],
      samples                   = NULL,
      prior                     = NULL,
      allocation_definition     = design[["allocation_definition"]],
      raw_samples               = NULL,
      standardized_coefficients = standardized_coefficients
    ))
  }
  bundle <- .brma_random_parameter_bundle(
    object                    = object,
    standardized_coefficients = standardized_coefficients,
    chains                    = chains,
    prior                     = prior,
    n_prior_samples           = n_prior_samples,
    seed                      = seed,
    selections                = list(entry[["selection"]])
  )
  index <- match(entry[["parameter"]], bundle[["specs"]][["parameter"]])
  if (is.na(index)) {
    stop(
      "Random-effect quantity '", entry[["parameter"]],
      "' is no longer available in the fitted draws.",
      call. = FALSE
    )
  }
  spec <- as.list(bundle[["specs"]][index, , drop = FALSE])
  spec[["display_transform"]] <-
    bundle[["specs"]][["display_transform"]][[index]]
  design <- .brma_random_parameter_design_spec(object, spec)
  spec <- design[["spec"]]
  allocation_definition <- design[["allocation_definition"]]

  samples <- bundle[["samples"]][, entry[["parameter"]], drop = FALSE]
  undefined <- BayesTools::posterior_metadata(bundle[["samples"]], "undefined_draws")
  if (entry[["parameter"]] %in% names(undefined)) {
    BayesTools::posterior_metadata(samples, "undefined_draws") <-
      undefined[entry[["parameter"]]]
  }

  list(
    entry        = entry,
    spec         = spec,
    samples      = samples,
    prior        = NULL,
    allocation_definition = allocation_definition,
    raw_samples            = bundle[["raw_samples"]],
    standardized_coefficients = standardized_coefficients
  )
}

# The design metadata of a random-effect quantity ('spec' as a list): the
# grouping and structure of its term, and the definition of its variance
# allocation with the index of the quantity's component in it.
.brma_random_parameter_design_spec <- function(object, spec) {

  formula_design <- attr(object[["fit"]], "formula_design", exact = TRUE)
  term <- .brma_random_parameter_design_term(formula_design, spec)
  if (!is.null(term)) {
    spec[["grouping"]] <- term[["group_label"]]
    spec[["structure"]] <- term[["structure"]]
  }
  allocation_definition <- .brma_random_parameter_design_allocation(
    formula_design,
    spec
  )
  spec[["allocation_index"]] <- .brma_random_parameter_allocation_index(
    spec,
    allocation_definition
  )

  list(
    spec                  = spec,
    term                  = term,
    allocation_definition = allocation_definition
  )
}

# The catalog selection of a random-effect quantity whose variance-allocation
# inclusion gates put it on atoms, as BayesTools::parameter_gate_states()
# declares them (IWMDE targets read the per-draw states through
# .iwmde_gate_states()); NULL for quantities without allocation gates. The
# point components of mixture and spike-and-slab priors, whose states carry
# prior atoms, are no allocation gates.
.brma_random_parameter_gate_selection <- function(object, selected) {

  selection <- selected[["entry"]][["selection"]]
  states    <- BayesTools::parameter_gate_states(object[["fit"]], selection)
  if (is.null(states) || !is.null(states[["prior_atoms"]])) {
    return(NULL)
  }

  selection
}


# 'operation' names what the target is for in the reason returned when there
# is none (e.g. "plots", "point hypotheses").
.brma_random_parameter_density_target <- function(object, parameter,
                                                  operation = "densities",
                                                  standardized_coefficients = FALSE) {

  # A target is built from the quantity's resolved catalog entry and design;
  # it reads no draws of the quantity.
  selected  <- .brma_random_parameter_select(
    object, parameter, standardized_coefficients = standardized_coefficients,
    draws = FALSE
  )
  # An original-scale SD that its catalog key declares c times the fitted SD
  # is the fitted SD in other units: the target of the fitted-scale quantity
  # (its selection, covariance-update plan and gate selection) with the
  # display transform y = c * x. Its density at y is the fitted density at
  # y / c divided by c; atoms at zero stay at zero.
  rescale <- .brma_random_parameter_rescaled_scale(selected[["spec"]])
  if (!standardized_coefficients && identical(selected[["spec"]][["quantity"]], "sd") &&
      !is.na(rescale)) {
    target <- .brma_random_parameter_density_target(
      object, parameter,
      operation                 = operation,
      standardized_coefficients = TRUE
    )
    if (!is.null(target[["parameter"]]) && rescale != 1) {
      transform <- target[["display_transform"]]
      if (!is.null(transform) && !identical(transform[["type"]], "identity")) {
        stop(
          "Internal error: the fitted-scale density target of random-effect ",
          "quantity '", selected[["spec"]][["label"]], "' already has a display transform.",
          call. = FALSE
        )
      }
      target[["display_transform"]] <- list(type = "affine", offset = 0, scale = rescale)
      # The fitted-scale prior law classifies the point ordinates of the
      # evaluated SD, as the fitted-scale posterior supplies it there.
      if (is.null(target[["parameter_spec"]][["prior_density"]])) {
        target[["parameter_spec"]][["prior_density"]] <- BayesTools::parameter_prior_density(
          object[["fit"]],
          .brma_random_parameter_scale_selection(object, selected[["entry"]][["selection"]], TRUE)
        )
      }
    }
    return(target)
  }
  covariance_update <- BayesTools::random_effects_marginal_update_plan(
    object[["fit"]],
    selected[["entry"]][["selection"]]
  )
  source    <- selected[["spec"]][["source_parameter"]]
  source_type <- selected[["spec"]][["source_type"]]
  type      <- selected[["spec"]][["quantity"]]
  posterior <- as.matrix(.get_posterior_samples(object[["fit"]]))
  conditioning_exclude <- .brma_random_parameter_simplex_exclusions(
    object,
    posterior
  )
  display_transform <- selected[["spec"]][["display_transform"]]
  allocation <- selected[["allocation_definition"]]
  shared_gate_candidate <- identical(type, "var_prop") &&
    length(allocation[["inclusion"]]) == 0L &&
    is.character(allocation[["weight_name"]]) &&
    length(allocation[["weight_name"]]) == 1L &&
    !is.na(allocation[["weight_name"]]) && nzchar(allocation[["weight_name"]])
  shared_gate_selection <- if (shared_gate_candidate) {
    .brma_random_parameter_gate_selection(object, selected)
  }
  shared_gate_proportion <- shared_gate_candidate && !is.null(shared_gate_selection)
  if (shared_gate_proportion) {
    source            <- allocation[["weight_name"]]
    source_type       <- "identity"
    display_transform <- list(type = "identity")
  }
  if (source_type %in% c("identity", "one_to_one_transform") &&
      !is.na(source) && nzchar(source) &&
      source %in% colnames(posterior) &&
      !is.null(display_transform)) {
    return(list(
      parameter      = source,
      parameter_spec = list(
        type                 = "primitive",
        target_columns       = source,
        conditioning_exclude = conditioning_exclude,
        covariance_update    = covariance_update
      ),
      display_transform = display_transform
    ))
  }

  if (type %in% c("var_prop", "var_mult", "sd_mult") &&
      identical(selected[["spec"]][["evaluator"]], "allocation") &&
      identical(selected[["spec"]][["source_transform"]], type) &&
      source_type %in% c("identity", "one_to_one_transform") &&
      !is.na(source) && nzchar(source)) {
    metadata  <- selected[["allocation_definition"]]
    index     <- selected[["spec"]][["allocation_index"]]
    n_targets <- metadata[["n_targets"]]
    if (is.numeric(n_targets) && length(n_targets) == 1L &&
        !is.na(n_targets) && n_targets >= 2L && is.numeric(index) &&
        length(index) == 1L && !is.na(index) &&
        index >= 1L && index <= n_targets) {
      n_targets        <- as.integer(n_targets)
      index            <- as.integer(index)
      columns          <- paste0(source, "[", seq_len(n_targets), "]")
      auxiliary_columns <- .iwmde_simplex_auxiliary_columns(
        source,
        n_targets
      )
      allocation_transform <- display_transform
      weight_prior <- attr(object[["fit"]], "prior_list", exact = TRUE)[[source]]
      if (inherits(weight_prior, "prior.simplex") &&
          identical(weight_prior[["distribution"]], "dirichlet") &&
          !is.null(allocation_transform) &&
          all(c(columns, auxiliary_columns) %in% colnames(posterior))) {
        return(list(
          parameter      = columns[[index]],
          parameter_spec = list(
            type                 = "simplex_pair",
            parameter            = source,
            index                = index,
            n_targets            = n_targets,
            target_columns       = columns,
            auxiliary_columns    = auxiliary_columns,
            conditioning_exclude = columns,
            covariance_update    = covariance_update,
            # Among the simplex targets only variance proportions have
            # allocation gates (multipliers of mean-variance allocations
            # have none).
            gate_selection       = if (identical(type, "var_prop")) {
              if (shared_gate_candidate) shared_gate_selection else
                .brma_random_parameter_gate_selection(object, selected)
            }
          ),
          display_transform = allocation_transform
        ))
      }
    }
  }

  if (type %in% c("sd", "sd_total", "sd_common")) {
    target <- .brma_random_parameter_component_density_target(
      object               = object,
      selected             = selected,
      posterior            = posterior,
      conditioning_exclude = conditioning_exclude,
      covariance_update    = covariance_update,
      standardized_coefficients = standardized_coefficients,
      operation            = operation
    )
    if (!is.null(target)) {
      return(target)
    }
  }

  # No target: the qCMDE/IWMDE refusal ("RoBMA_density_method_random_target")
  # that plot() stops with and hypothesis() appends to its own refusal.
  return(.iwmde_unavailable(
    reason = paste0(
      "qCMDE/IWMDE ", operation, " are not available for random-effect ",
      "quantity '",
      selected[["spec"]][["label"]],
      "' because it has no supported scalar random-component coordinate. ",
      "Use density_method = 'KDE'."
    ),
    type   = "random_target"
  ))
}


.brma_random_parameter_component_density_target <- function(
    object, selected, posterior, conditioning_exclude, covariance_update,
    standardized_coefficients = FALSE, operation = "densities") {

  formula_design <- attr(object[["fit"]], "formula_design", exact = TRUE)
  spec <- selected[["spec"]]
  if (!identical(spec[["source_type"]], "composite")) {
    return(NULL)
  }
  if (!standardized_coefficients &&
      identical(covariance_update[["family"]], "unsupported") &&
      identical(covariance_update[["reason"]], "scaled_component_sd")) {
    return(.iwmde_unavailable(
      reason = paste0(
        "qCMDE/IWMDE ", operation, " are unavailable for original-scale ",
        "random-effect quantity '", spec[["label"]],
        "' because predictor scaling changes its allocated component SD. ",
        "Use standardized_coefficients = TRUE or density_method = 'KDE'."
      ),
      type = "original_scale"
    ))
  }
  if (identical(spec[["evaluator"]], "allocation_sd")) {
    allocation <- selected[["allocation_definition"]]
    if (is.null(allocation) || length(allocation[["inclusion"]]) > 0L) {
      return(NULL)
    }
    factors <- allocation[["parent_factors"]]
    # The allocation's source: the consumed parent component it splits.
    node    <- allocation[["source_node"]]
  } else if (identical(spec[["evaluator"]], "sd") &&
             isTRUE(spec[["allocation_derived"]])) {
    term <- .brma_random_parameter_design_term(formula_design, spec)
    if (is.null(term) || !.marginalized_random_effect_has_allocation(term)) {
      return(NULL)
    }
    allocation <- term[["sd_binding"]][["allocations"]][[1L]]
    column <- .brma_random_parameter_component_column(term, spec)
    if (is.na(column)) {
      return(NULL)
    }
    factors <- .marginalized_random_effect_allocation_factors(term, column = column)
    nodes   <- tryCatch(
      .marginalized_random_effect_allocated_sd_nodes(term),
      error = function(error) NULL
    )
    node    <- if (length(nodes) == 1L) nodes else nodes[column]
  } else {
    return(NULL)
  }
  source <- allocation[["source"]]
  if (!is.list(source) || !identical(source[["shape"]], "scalar") ||
      length(factors) == 0L) {
    return(NULL)
  }

  indicators <- unique(unlist(lapply(factors, `[[`, "inclusion_name")))
  gate_selection <- if (length(indicators) > 0L) {
    .brma_random_parameter_gate_selection(object, selected)
  }
  # Inclusion gates determine atoms; continuous rows retain the fitted weights.
  factors <- lapply(factors, function(factor) {

    factor[["inclusion_name"]] <- NULL
    factor
  })
  gate_only <- vapply(factors, function(factor) {

    is.null(factor[["weight_name"]]) && identical(factor[["n_targets"]], 1L)
  }, logical(1))
  factors <- factors[!gate_only]
  source_parameter <- source[["name"]]
  factors          <- lapply(factors, .brma_random_parameter_density_factor)
  if (!is.character(source_parameter) || length(source_parameter) != 1L ||
      is.na(source_parameter) || !nzchar(source_parameter) ||
      !source_parameter %in% colnames(posterior) ||
      any(vapply(factors, is.null, logical(1)))) {
    return(NULL)
  }

  factor_columns <- vapply(factors, function(factor) {
    paste0(factor[["weight_name"]], "[", factor[["index"]], "]")
  }, character(1))
  if (!all(factor_columns %in% colnames(posterior))) {
    return(NULL)
  }

  if (any(!is.finite(posterior[, source_parameter]) |
          posterior[, source_parameter] < 0)) {
    return(NULL)
  }

  if (length(factors) == 0L) {
    return(list(
      parameter      = source_parameter,
      parameter_spec = list(
        type                 = "primitive",
        target_columns       = source_parameter,
        conditioning_exclude = conditioning_exclude,
        covariance_update    = covariance_update,
        gate_selection       = gate_selection
      )
    ))
  }

  priors <- attr(object[["fit"]], "prior_list", exact = TRUE)
  stochastic <- vapply(factors, function(factor) {
    prior <- priors[[factor[["weight_name"]]]]
    inherits(prior, "prior.simplex") && identical(prior[["distribution"]], "dirichlet")
  }, logical(1))
  if (!all(stochastic) || is.null(priors[[source_parameter]])) {
    return(NULL)
  }
  context <- .iwmde_context_ensure_caches(list(
    object = object,
    posterior_samples = posterior,
    flat_prior_list = priors,
    indicator_names = .iwmde_indicator_names(
      posterior, prior_list = priors,
      coordinates = .iwmde_parameter_coordinates(object[["fit"]])
    )
  ))
  states <- .iwmde_focal_prior_states(context, source_parameter)
  live <- rep(TRUE, nrow(posterior))
  for (indicator in indicators) {
    if (!indicator %in% colnames(posterior)) {
      .stop_refit_required("Allocated random-component inclusion monitors are missing.")
    }
    live <- live & .as_exact_model_indicator(posterior[, indicator], indicator) != 0L
  }
  if (any(live & states[["status"]] == "point" &
          is.finite(states[["location"]]) & states[["location"]] > 0)) {
    return(.iwmde_unavailable(
      reason = paste0(
        "qCMDE/IWMDE ", operation, " are unavailable for random-effect quantity '",
        spec[["label"]], "' because its positive point source is multiplied by ",
        "stochastic allocation weights and cannot be swept by the scalar source chart. ",
        "Use density_method = 'KDE'."
      ),
      type = "random_target"
    ))
  }

  auxiliary_columns <- unique(unlist(lapply(factors, function(factor) {
    .iwmde_simplex_auxiliary_columns(
      factor[["weight_name"]],
      factor[["n_targets"]]
    )
  }), use.names = FALSE))
  if (!is.character(node) || length(node) != 1L || is.na(node) ||
      !nzchar(node)) {
    return(NULL)
  }

  # 'node' is the BayesTools node of the component SD and 'gate_columns' the
  # inclusion gates of its allocation chain; they define the multiplier of
  # the source (.iwmde_random_component_sd_multiplier()).
  return(list(
    parameter      = source_parameter,
    parameter_spec = list(
      type                 = "random_component_sd",
      source_parameter     = source_parameter,
      node                 = node,
      gate_columns         = indicators,
      factors              = factors,
      target_columns       = source_parameter,
      factor_columns       = factor_columns,
      auxiliary_columns    = auxiliary_columns,
      conditioning_exclude = conditioning_exclude,
      covariance_update    = covariance_update,
      gate_selection       = gate_selection
    )
  ))
}


# The first design column of the SD leaf of a random-effect SD quantity (the
# leaf components are unique; a leaf such as an exchangeable unit or the
# indicator columns of a logical predictor's interaction spans several
# columns, whose allocation factors and SD nodes are the same).
.brma_random_parameter_component_column <- function(term, spec) {

  components <- term[["sd_component_terms"]]
  if (is.null(components)) {
    leaves     <- term[["sd_leaves"]]
    components <- leaves[["leaf_terms"]]
  }
  if (is.null(components)) {
    return(NA_integer_)
  }
  # The SD leaf components are named as BayesTools names formula terms.
  components <- .brma_random_parameter_normalize_components(
    unname(components),
    term
  )
  leaf <- which(
    !is.na(components) &
      components == BayesTools::JAGS_parameter_names(spec[["random_component"]])
  )
  leaf_index_by_column <- term[["sd_leaves"]][["leaf_index_by_column"]]
  if (length(leaf) != 1L || is.null(leaf_index_by_column)) {
    return(NA_integer_)
  }
  column <- which(leaf_index_by_column == leaf)

  if (length(column) >= 1L) as.integer(column[[1L]]) else NA_integer_
}


.brma_random_parameter_density_factor <- function(factor) {

  fields <- c("weight_name", "index", "scale", "n_targets")
  if (!is.list(factor) || !all(fields %in% names(factor))) {
    return(NULL)
  }

  out <- factor[fields]
  out[["index"]]     <- as.integer(out[["index"]])
  out[["n_targets"]] <- as.integer(out[["n_targets"]])
  valid <- is.character(out[["weight_name"]]) &&
    length(out[["weight_name"]]) == 1L &&
    !is.na(out[["weight_name"]]) && nzchar(out[["weight_name"]]) &&
    length(out[["index"]]) == 1L && !is.na(out[["index"]]) &&
    length(out[["n_targets"]]) == 1L && !is.na(out[["n_targets"]]) &&
    out[["n_targets"]] >= 2L && out[["index"]] >= 1L &&
    out[["index"]] <= out[["n_targets"]] &&
    out[["scale"]] %in% c("mean_variance", "total_variance")

  if (isTRUE(valid)) out else NULL
}


.brma_random_parameter_simplex_exclusions <- function(object, posterior) {

  prior_list <- attr(object[["fit"]], "prior_list", exact = TRUE)
  if (!is.list(prior_list) || length(prior_list) == 0L) {
    return(character())
  }

  exclusions <- unlist(lapply(names(prior_list), function(parameter) {
    prior <- prior_list[[parameter]]
    if (!inherits(prior, "prior.simplex") ||
        !identical(prior[["distribution"]], "dirichlet")) {
      return(character())
    }
    n_targets <- length(prior[["parameters"]][["alpha"]])
    columns   <- paste0(parameter, "[", seq_len(n_targets), "]")
    if (n_targets < 2L || !all(columns %in% colnames(posterior))) {
      return(character())
    }

    columns[[n_targets]]
  }), use.names = FALSE)

  unique(exclusions)
}

# Exact support of a selected random-effect quantity as declared by the
# parameter catalog (derived by BayesTools from prior provenance), or NULL
# when the catalog cannot derive it. The selection is that of the scale of the
# draws (.brma_random_parameter_scale_selection()).
.brma_random_parameter_catalog_support <- function(selected) {

  quantities <- selected[["entry"]][["selection"]][["quantities"]]
  if (!is.data.frame(quantities) || nrow(quantities) != 1L ||
      !"support" %in% names(quantities)) {
    .stop_refit_required(
      "Random-effect quantity '", selected[["entry"]][["parameter"]],
      "' has no catalog support metadata. Refit the model with the current ",
      "BayesTools version."
    )
  }

  quantities[["support"]][[1L]]
}

# Bounds of the exact catalog support of a selected random-effect quantity;
# unbounded when the catalog declares no exact support. With 'limits', the
# bounds of a support declared only as plotting limits (not exact) are
# returned as well: they bound plotted densities but exclude no hypothesis.
.brma_random_parameter_support <- function(selected, limits = FALSE) {

  support <- .brma_random_parameter_catalog_support(selected)
  if (is.null(support) || !(isTRUE(support[["exact"]]) || isTRUE(limits))) {
    return(c(-Inf, Inf))
  }

  as.numeric(support[["bounds"]])
}

# Counts for the defined-draw footnote. Conditioning exclusions are outside
# the eligible population; this record is never a positional draw mask.
.brma_random_parameter_defined_share <- function(object, values, selected,
                                                  conditional = FALSE) {

  if (is.null(BayesTools::posterior_metadata(values, "undefined_draws"))) {
    return(NULL)
  }
  n_draws <- sum(vapply(
    coda::as.mcmc.list(object[["fit"]]),
    nrow,
    integer(1)
  ))
  if (isTRUE(conditional)) {
    states <- BayesTools::parameter_gate_states(
      object[["fit"]], selected[["entry"]][["selection"]]
    )
    n_draws <- sum(states[["event"]])
  }
  if (length(values) >= n_draws) return(NULL)

  list(defined = length(values), eligible = n_draws)
}


# The standard deviation whose square is the selected variance quantity (the
# catalog quantity with the same owner and component, and the standard
# deviation evaluator of the variance's extraction key), or NULL.
.brma_random_parameter_sd_pair <- function(object, selected) {

  quantity <- selected[["entry"]][["selection"]][["quantities"]]
  key      <- quantity[["extraction_key"]][[1L]]
  sd_evaluator <- switch(
    as.character(key[["evaluator"]]),
    sd_variance    = "sd",
    allocation_var = "allocation_sd",
    NULL
  )
  if (is.null(sd_evaluator)) {
    return(NULL)
  }
  # The catalog of the scale of the selected quantity (its extraction key is
  # compared with the keys of that catalog).
  quantities <- BayesTools::parameter_catalog(
    object[["fit"]],
    transform_scaled = !isTRUE(selected[["standardized_coefficients"]]),
    apply_modifiers  = FALSE
  )[["quantities"]]
  same <- function(field) {
    vapply(quantities[[field]], identical, logical(1), y = quantity[[field]][[1L]])
  }
  candidates <- which(
    !quantities[["internal"]] &
      same("formula_parameter") & same("owner_type") & same("owner_name") &
      same("component") &
      vapply(quantities[["extraction_key"]], function(other) {
        is.list(other) && identical(other[["type"]], key[["type"]]) &&
          identical(other[["evaluator"]], sd_evaluator) &&
          identical(other[["random_block"]], key[["random_block"]]) &&
          identical(other[["dependencies"]], key[["dependencies"]])
      }, logical(1))
  )
  if (length(candidates) != 1L) {
    return(NULL)
  }

  .brma_random_parameter_io_labels(quantities[candidates, , drop = FALSE], "selector")
}


.brma_random_parameter_zero_boundary <- function(object, selected) {

  spec <- selected[["spec"]]
  if (!identical(spec[["quantity"]], "sd") ||
      !isTRUE(spec[["allocation_derived"]])) {
    return(NULL)
  }
  formula_design <- attr(object[["fit"]], "formula_design", exact = TRUE)
  term <- .brma_random_parameter_design_term(formula_design, spec)
  binding <- if (is.null(term)) NULL else term[["sd_binding"]]
  if (is.null(binding) || !isTRUE(binding[["true_allocation"]]) ||
      length(binding[["allocations"]]) != 1L) {
    return(NULL)
  }
  allocation <- binding[["allocations"]][[1L]]
  scale  <- allocation[["scale"]]
  target <- allocation[["target"]]
  if (length(scale) != 1L || is.na(scale) ||
      !scale %in% c("total_variance", "mean_variance") ||
      length(target) != 1L || is.na(target) ||
      !target %in% c("block", "sd_component")) {
    return(NULL)
  }

  component <- if (identical(target, "sd_component")) {
    spec[["random_component"]]
  } else {
    index <- allocation[["index"]]
    component_names <- allocation[["component_names"]]
    if (is.numeric(index) && length(index) == 1L && !is.na(index) &&
        is.character(component_names) && length(component_names) >= index &&
        !is.na(component_names[[index]]) &&
        nzchar(component_names[[index]])) {
      component_names[[index]]
    } else {
      spec[["block"]]
    }
  }
  if (!is.character(component) || length(component) != 1L ||
      is.na(component) || !nzchar(component)) {
    return(NULL)
  }
  quantity <- if (identical(scale, "total_variance")) {
    "var_prop"
  } else {
    "var_mult"
  }

  boundary <- list(alternative = NULL)
  metadata <- .brma_parameter_catalog_metadata(object)
  index <- if (identical(target, "sd_component")) {
    column <- .brma_random_parameter_component_column(term, spec)
    if (is.na(column)) return(boundary)
    allocation[["leaf_index_by_column"]][column]
  } else {
    allocation[["index"]]
  }
  if (!is.numeric(index) || length(index) != 1L || !is.finite(index) ||
      index != as.integer(index) || index < 1L ||
      !is.character(allocation[["label"]]) ||
      length(allocation[["label"]]) != 1L || is.na(allocation[["label"]]) ||
      !nzchar(allocation[["label"]])) {
    return(boundary)
  }

  quantities <- metadata[["catalog"]][["quantities"]]
  entries <- metadata[["entries"]]
  public_ids <- entries[["quantity_id"]][entries[["component"]] == "random"]
  same_formula <- vapply(quantities[["formula_parameter"]], function(parameter) {
    .brma_random_parameter_metadata_matches(parameter, spec[["formula_parameter"]])
  }, logical(1))
  same_allocation <- vapply(quantities[["extraction_key"]], function(key) {
    identical(key[["allocation_label"]], allocation[["label"]]) &&
      is.numeric(key[["index"]]) && length(key[["index"]]) == 1L &&
      !is.na(key[["index"]]) && key[["index"]] == index
  }, logical(1))
  rows <- which(
    quantities[["quantity_id"]] %in% public_ids &
      quantities[["quantity"]] == quantity & same_formula & same_allocation
  )
  if (length(rows) != 1L) return(boundary)

  quantity <- quantities[rows, , drop = FALSE]
  selector <- .brma_random_parameter_io_labels(quantity, "selector")
  resolved <- tryCatch(
    .brma_parameter_select_entry(object, selector, component = "random"),
    BayesTools_parameter_not_found = function(error) NULL,
    BayesTools_parameter_ambiguous = function(error) NULL
  )
  if (is.null(resolved) ||
      !identical(resolved[["quantity_id"]], quantity[["quantity_id"]])) {
    return(boundary)
  }

  boundary[["alternative"]] <- paste0(
    deparse1(as.name(selector), backtick = TRUE), " = 0"
  )
  boundary
}


# The mixed posterior of one random-effect quantity with the draw metadata
# of BayesTools::parameter_mixed_posterior(): the catalog support, the
# canonical prior density, the declared atoms (inclusion-gate and
# allocation-gate point masses with masses from the gate states), undefined
# draws and conditioning. 'conditional' conditions on the quantity's
# inclusion event. Returned as the one-element list of as_mixed_posteriors()
# named by the RoBMA parameter name.
.brma_random_parameter_mixed_posterior <- function(
    object, parameter, standardized_coefficients = FALSE,
    conditional = FALSE, selected = NULL) {

  if (is.null(selected)) {
    selected <- .brma_random_parameter_select(
      object                    = object,
      parameter                 = parameter,
      standardized_coefficients = standardized_coefficients
    )
  }
  # The draws, their support, atoms, and prior density are those of the scale
  # of the request: standardized coefficients are the fitted scale.
  values <- BayesTools::parameter_mixed_posterior(
    fit              = object[["fit"]],
    apply_modifiers  = FALSE,
    selection        = selected[["entry"]][["selection"]],
    conditional      = conditional,
    transform_scaled = !standardized_coefficients
  )
  attr(values, "parameter") <- selected[["entry"]][["parameter"]]

  out <- list(values)
  names(out) <- selected[["entry"]][["parameter"]]
  attr(out, "prior_list") <- stats::setNames(
    list(BayesTools::prior_none()),
    selected[["entry"]][["parameter"]]
  )
  attr(out, "random_parameter_label") <- selected[["spec"]][["label"]]
  class(out) <- c("as_mixed_posteriors", "mixed_posteriors", "list")
  out
}
