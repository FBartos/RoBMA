# ============================================================================ #
# IWMDE Density Methods, Metadata, and Attribute Adapters
# ============================================================================ #

.density_method_normalize <- function(density_method, allow_normal = FALSE) {

  allowed <- c("KDE", "qCMDE", "IWMDE")
  if (isTRUE(allow_normal)) {
    allowed <- c("KDE", "normal", "qCMDE", "IWMDE")
  }

  return(.density_method_match(density_method, allowed))
}


.density_method_normalize_precomputed <- function(density_method) {

  density_method <- .density_method_match(density_method, c("qCMDE", "IWMDE"))

  return(density_method)
}


.density_method_match <- function(density_method, allowed) {

  if (is.null(density_method)) {
    density_method <- allowed[[1L]]
  }

  if (is.character(density_method) &&
      length(density_method) > 0L &&
      !anyNA(density_method)) {
    density_method_lower <- tolower(density_method)
    allowed_lower        <- tolower(allowed)

    if (length(density_method) > 1L) {
      if (identical(density_method_lower, allowed_lower)) {
        density_method <- allowed
      }
    } else {
      index <- pmatch(density_method_lower, allowed_lower, duplicates.ok = TRUE)
      if (!is.na(index)) {
        density_method <- allowed[[index]]
      }
    }
  }

  return(BayesTools::posterior_density_method_match(
    method  = density_method,
    allowed = allowed,
    name    = "density_method"
  ))
}


.iwmde_posterior_metadata <- function(samples, parameter, level = NULL) {

  metadata <- c(
    list(
      parameter = parameter,
      level     = level
    ),
    .iwmde_sample_condition_metadata(samples)
  )
  metadata <- metadata[!vapply(metadata, is.null, logical(1))]

  return(metadata)
}


.iwmde_sample_condition_metadata <- function(samples,
                                            include_prior_density_context = FALSE,
                                            require_child_condition = FALSE) {

  condition   <- BayesTools::posterior_metadata(samples, "condition")
  conditional <- .iwmde_first_nonempty_condition(
    condition,
    c("effective_conditional", "conditional")
  )
  conditional_rule <- .iwmde_first_nonempty_condition(
    condition,
    c("effective_conditional_rule", "conditional_rule")
  )
  condition_key <- condition[["condition_key"]]

  declared_empty <- isTRUE(condition[["averaged"]]) &&
    any(vapply(c("effective_conditional", "conditional"), function(field) {
      !is.null(condition[[field]]) && length(condition[[field]]) == 0L
    }, logical(1)))
  if (declared_empty && is.null(conditional)) conditional <- character()
  child_valid <- !is.null(conditional) && !is.null(conditional_rule) &&
    !is.null(condition_key)
  if (isTRUE(require_child_condition) && child_valid) {
    events <- condition[c("condition_event", "resolved_condition_event")]
    child_valid <- length(events) == 2L && all(vapply(events, function(event) {
      inherits(event, "BayesTools_condition_event") &&
        setequal(event[["conditional"]], conditional) &&
        identical(event[["conditional_rule"]], conditional_rule) &&
        identical(event[["condition_key"]], condition_key)
    }, logical(1))) &&
      ((length(conditional) > 0L && !isTRUE(condition[["averaged"]])) ||
        (declared_empty && identical(condition_key, "<averaged>")))
  }
  if (isTRUE(require_child_condition) &&
      !child_valid) {
    stop(
      "Conditional marginal-means qCMDE/IWMDE metadata is incomplete; recompute the marginal_means object with current BayesTools.",
      call. = FALSE
    )
  }

  metadata <- list(
    conditional              = conditional,
    conditional_rule         = conditional_rule,
    condition_key            = condition_key,
    condition_event          = condition[["condition_event"]],
    resolved_condition_event = condition[["resolved_condition_event"]]
  )
  if (isTRUE(include_prior_density_context)) {
    metadata[["prior_density_context"]] <- BayesTools::posterior_metadata(
      samples,
      "prior_context"
    )
  }
  metadata <- metadata[!vapply(metadata, is.null, logical(1))]

  return(metadata)
}


# The first non-empty element of the 'condition' draw metadata among 'names'.
.iwmde_first_nonempty_condition <- function(condition, names) {

  for (name in names) {
    value <- condition[[name]]
    if (!is.null(value) && length(value) > 0L) {
      return(value)
    }
  }

  return(NULL)
}


# qCMDE and IWMDE are RoBMA's precomputed posterior-density methods: their
# densities and ordinates reach BayesTools as its 'precomputed' method.
.density_method_uses_precomputed <- function(density_method, allow_normal = FALSE) {

  density_method <- .density_method_normalize(
    density_method = density_method,
    allow_normal   = allow_normal
  )

  return(density_method %in% c("qCMDE", "IWMDE"))
}


.density_method_iwmde_estimator <- function(density_method) {

  density_method <- .density_method_normalize(density_method)
  if (identical(density_method, "KDE")) {
    return(NULL)
  }
  if (identical(density_method, "qCMDE")) {
    return("q_grid_cmde")
  }

  return("iwmde")
}


# Attaches a qCMDE/IWMDE posterior density to scalar posterior draws. The
# density is the continuous part of the estimated measure; its point masses
# ('point_masses', the density diagnostic's table, on the scale of the
# density; NULL when the estimate declares none) are declared as the draws'
# 'atoms' metadata, the only source of posterior point masses.
.iwmde_attach_posterior_density <- function(samples, posterior_density,
                                            point_masses = NULL) {

  BayesTools::posterior_metadata(samples, "posterior_density") <-
    posterior_density
  if (is.null(posterior_density) || is.null(point_masses)) {
    return(samples)
  }
  atoms <- BayesTools::posterior_atom_attribute(
    point_masses = if (NROW(point_masses) > 0L) point_masses else NULL,
    source       = "RoBMA qCMDE/IWMDE density"
  )
  # Keep a projection's certified membership for subsequent KDEs when the
  # estimator declares the same scalar atoms. Equal draw values cannot tell
  # us whether a row belongs to an atom or to the continuous component.
  declared <- BayesTools::posterior_metadata(samples, "atoms")
  if (!is.null(declared$continuous_rows) && isTRUE(declared$joint_declared) &&
      ncol(declared$locations) == 1L && length(declared$mass) == length(atoms$mass)) {
    index <- match(as.numeric(atoms$locations), as.numeric(declared$locations))
    if (!anyNA(index) && identical(atoms$mass, declared$mass[index])) {
      return(samples)
    }
  }
  BayesTools::posterior_metadata(samples, "atoms") <- atoms

  return(samples)
}


.iwmde_posterior_density_attribute <- function(diagnostic, density_method,
                                               metadata = NULL,
                                               density_control = NULL) {

  if (!identical(diagnostic[["status"]], "ok") ||
      is.null(diagnostic[["iwmde"]])) {
    return(NULL)
  }

  density <- diagnostic[["iwmde"]]
  diagnostics <- diagnostic[["diagnostics"]]
  density_failure <- .iwmde_diagnostics_density_failure_reason(diagnostics)
  if (!is.null(density_failure)) {
    return(NULL)
  }
  density_warning <- .iwmde_diagnostics_density_warning(diagnostics)
  if (length(density_warning) > 0L) {
    diagnostics[["warning"]] <- density_warning
  }
  provenance <- .iwmde_result_provenance(
    diagnostic      = diagnostic,
    density_method  = density_method,
    metadata        = metadata,
    density_control = density_control,
    attribute       = "density"
  )
  args <- c(
    list(
      x              = density[["x"]],
      y              = density[["y"]],
      method         = density[["estimator"]],
      density_method = .density_method_normalize(density_method),
      diagnostics    = diagnostics,
      iwmde_provenance = provenance
    ),
    metadata
  )
  out <- do.call(
    BayesTools::posterior_density_attribute,
    args
  )

  return(out)
}


.iwmde_posterior_ordinate_attribute <- function(diagnostic, density_method,
                                                metadata = NULL,
                                                density_control = NULL,
                                                allow_rejected = FALSE) {

  if (!identical(diagnostic[["status"]], "ok") ||
      is.null(diagnostic[["diagnostics"]])) {
    return(NULL)
  }

  diagnostics <- diagnostic[["diagnostics"]]
  if (!isTRUE(diagnostics[["bf_included"]]) ||
      !is.finite(diagnostics[["bf_ordinate"]]) ||
      diagnostics[["bf_ordinate"]] <= 0) {
    return(NULL)
  }

  ordinate_diagnostics <- list(
    internal_method = diagnostics[["internal_method"]],
    working_distribution = diagnostics[["working_distribution"]],
    normalization_basis = diagnostics[["normalization_basis"]],
    ordered_error_status = diagnostics[["ordered_error_status"]],
    block_numerator_relative_error = diagnostics[["block_numerator_relative_error"]],
    block_denominator_relative_error = diagnostics[["block_denominator_relative_error"]],
    block_max_order = diagnostics[["block_max_order"]], block_max_panels = diagnostics[["block_max_panels"]],
    block_native_nodes = diagnostics[["block_native_nodes"]],
    ordered_proofs = diagnostics[["ordered_proofs"]],
    ordered_source_subplan = diagnostics[["ordered_source_subplan"]],
    ordered_block_subplan = diagnostics[["ordered_block_subplan"]],
    ordered_point_plan = diagnostics[["ordered_point_plan"]],
    ordered_point_certificate = diagnostics[["ordered_point_certificate"]],
    omitted_ordered_points = diagnostics[["omitted_ordered_points"]],
    log_ordinate                      = diagnostics[["bf_log_ordinate"]],
    evaluation_value                  = diagnostics[["bf_evaluation_value"]],
    mcse                              = diagnostics[["bf_mcse"]],
    relative_mcse                     = diagnostics[["bf_relative_mcse"]],
    active_branch_mcse                =
      diagnostics[["bf_active_branch_mcse"]],
    active_branch_relative_mcse       =
      diagnostics[["bf_active_branch_relative_mcse"]],
    active_mass_mcse                  = diagnostics[["active_mass_mcse"]],
    active_mass_relative_mcse         =
      diagnostics[["active_mass_relative_mcse"]],
    active_mass_component_mcse        =
      diagnostics[["bf_active_mass_component_mcse"]],
    mixture_mcse_type                 = diagnostics[["mixture_mcse_type"]],
    sampling_mcse                     = diagnostics[["bf_sampling_mcse"]],
    sampling_relative_mcse            =
      diagnostics[["bf_sampling_relative_mcse"]],
    sampling_fraction                 = diagnostics[["sampling_fraction"]],
    sampling_uncertainty_type         =
      diagnostics[["sampling_uncertainty_type"]],
    mcmc_uncertainty_scope            =
      diagnostics[["mcmc_uncertainty_scope"]],
    mcmc_uncertainty_status           =
      diagnostics[["mcmc_uncertainty_status"]],
    mcmc_uncertainty_reason           =
      diagnostics[["mcmc_uncertainty_reason"]],
    BF_error_percent                  = diagnostics[["bf_error_percent"]],
    finite_terms                      = diagnostics[["bf_finite_terms"]],
    ess                               = diagnostics[["bf_ess"]],
    max_weight_share                  = diagnostics[["bf_max_weight_share"]],
    max_log_ratio                     = diagnostics[["bf_max_log_ratio"]],
    active_mass                       = diagnostics[["active_mass"]],
    n_candidate_rows                  = diagnostics[["n_candidate_rows"]],
    n_denominator_rows                = diagnostics[["n_denominator_rows"]],
    n_estimator_rows                  = diagnostics[["n_estimator_rows"]],
    n_evaluated_rows                  = diagnostics[["n_evaluated_rows"]],
    weight_partitions                 = diagnostics[["weight_partitions"]],
    n_weight_fallbacks                = diagnostics[["n_weight_fallbacks"]],
    n_weight_fallback_rows            = diagnostics[["n_weight_fallback_rows"]],
    weight_fallback_from              = diagnostics[["weight_fallback_from"]],
    weight_fallback_reasons           = diagnostics[["weight_fallback_reasons"]],
    pilot_gate_stopped                = diagnostics[["pilot_gate_stopped"]],
    pilot_bulk_ess                    = diagnostics[["pilot_bulk_ess"]],
    pilot_ordinate                    = diagnostics[["bf_pilot_ordinate"]],
    validation_ordinate               = diagnostics[["bf_validation_ordinate"]],
    ordinate_relative_change          = diagnostics[["bf_ordinate_relative_change"]],
    lattice_resolution_relative_error = diagnostics[["bf_lattice_resolution_relative_error"]],
    ordinate_log_change               = diagnostics[["bf_ordinate_log_change"]],
    pilot_ordinate_relative_change    =
      diagnostics[["bf_pilot_ordinate_relative_change"]],
    pilot_ordinate_log_change         =
      diagnostics[["bf_pilot_ordinate_log_change"]],
    pilot_normalization_integral      =
      diagnostics[["pilot_normalization_integral"]],
    final_normalization_integral      =
      diagnostics[["final_normalization_integral"]],
    support_grid_normalization_integral =
      diagnostics[["support_grid_normalization_integral"]],
    normalization_relative_error      =
      diagnostics[["normalization_relative_error"]],
    normalization_mass_ratio          = diagnostics[["normalization_mass_ratio"]],
    normalization_truncation          = diagnostics[["normalization_truncation"]],
    normalization_truncation_status   =
      diagnostics[["normalization_truncation_status"]],
    truncation_ordinate_bound         = diagnostics[["truncation_ordinate_bound"]],
    normalization_range               = diagnostics[["normalization_range"]],
    normalization_initial_points      = diagnostics[["normalization_initial_points"]],
    normalization_initial_range       = diagnostics[["normalization_initial_range"]],
    max_normalizer_relative_change    = diagnostics[["max_normalizer_relative_change"]],
    p95_normalizer_relative_change    = diagnostics[["p95_normalizer_relative_change"]],
    median_normalizer_relative_change = diagnostics[["median_normalizer_relative_change"]],
    max_quadrature_relative_change    =
      diagnostics[["max_quadrature_relative_change"]],
    normalizer_interpolation = diagnostics[["normalizer_interpolation"]],
    normalization_refined_points      = diagnostics[["normalization_refined_points"]],
    normalization_refined_range       = diagnostics[["normalization_refined_range"]],
    n_refinement_steps                = diagnostics[["n_refinement_steps"]],
    estimator                         = diagnostics[["estimator"]],
    weight_method                     = diagnostics[["weight_method"]],
    prior_ordinates                   = diagnostics[["prior_ordinates"]],
    ordinate_warnings                 = diagnostics[["ordinate_warnings"]]
  )
  ordinate_diagnostics <- .iwmde_compact_nulls(ordinate_diagnostics)
  ordinate_warning <- .iwmde_diagnostics_bf_warning(ordinate_diagnostics)
  if (length(ordinate_warning) > 0L) {
    ordinate_diagnostics[["warning"]] <- ordinate_warning
  }
  provenance <- .iwmde_result_provenance(
    diagnostic       = diagnostic,
    density_method   = density_method,
    metadata         = metadata,
    density_control  = density_control,
    value            = diagnostics[["bf_value"]],
    evaluation_value = diagnostics[["bf_evaluation_value"]],
    attribute        = "ordinate"
  )

  args <- c(
    list(
      value            = diagnostics[["bf_value"]],
      ordinate         = diagnostics[["bf_ordinate"]],
      method           = diagnostics[["estimator"]],
      density_method   = .density_method_normalize(density_method),
      diagnostics      = ordinate_diagnostics,
      evaluation_value = diagnostics[["bf_evaluation_value"]],
      iwmde_provenance = provenance
    ),
    metadata
  )
  out <- do.call(
    BayesTools::posterior_ordinate_attribute,
    args
  )

  if (!allow_rejected && !.iwmde_posterior_ordinate_supports_bf(out)) {
    return(NULL)
  }

  return(out)
}


.iwmde_posterior_ordinate_attributes <- function(
    diagnostic, density_method, metadata = NULL, density_control = NULL) {

  if (!identical(diagnostic[["status"]], "ok") ||
      is.null(diagnostic[["iwmde"]])) {
    return(list(accepted = NULL, rejected = NULL))
  }
  values <- .iwmde_sorted_ordinate_values(
    diagnostic[["iwmde"]][["x"]]
  )
  entries <- lapply(values, function(value) {

    selected <- .iwmde_select_ordinate_diagnostic(
      diagnostic = diagnostic,
      value      = value
    )
    .iwmde_posterior_ordinate_attribute(
      diagnostic      = selected,
      density_method  = density_method,
      metadata        = metadata,
      density_control = density_control,
      allow_rejected  = TRUE
    )
  })
  entries <- entries[!vapply(entries, is.null, logical(1))]
  supported <- vapply(
    entries,
    .iwmde_posterior_ordinate_supports_bf,
    logical(1)
  )
  accepted <- entries[supported]
  rejected <- entries[!supported]

  return(list(
    accepted = .iwmde_posterior_ordinate_combine(accepted),
    rejected = .iwmde_posterior_ordinate_combine(rejected)
  ))
}


.iwmde_select_ordinate_diagnostic <- function(diagnostic, value) {

  out <- diagnostic
  bf_diagnostics <- .iwmde_density_bf_diagnostics(
    density = diagnostic[["iwmde"]],
    values  = value
  )
  out[["diagnostics"]][names(bf_diagnostics)] <- bf_diagnostics
  prior_ordinates <- .iwmde_prior_ordinates_select(
    prior_ordinates = diagnostic[["diagnostics"]][["prior_ordinates"]],
    values          = value
  )
  out[["diagnostics"]][["prior_ordinates"]] <- prior_ordinates
  out[["diagnostics"]][["ordinate_warnings"]] <-
    .iwmde_ordinate_prior_warnings(
      parameter       = diagnostic[["parameter"]],
      prior_ordinates = prior_ordinates
    )

  return(out)
}
