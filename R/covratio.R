# ============================================================================ #
# brma.covratio.R
# ============================================================================ #
#
# This file contains the covratio method for brma model fits. COVRATIO
# measures the impact of an observation on the precision of the estimates.
#
# ============================================================================ #


#' @export
covratio <- function(model, ...) UseMethod("covratio")

#' @title COVRATIO for brma Objects
#'
#' @description Computes COVRATIO for a fitted brma object. COVRATIO measures
#' the change in the determinant of the covariance matrix of the estimates
#' when observation \eqn{i} is removed.
#'
#' @param model a fitted brma object.
#' @param type type of parameters to be summarized. Defaults to \code{"mods"}
#' (for the effect size and meta-regression coefficients). Use \code{"scale"}
#' for heterogeneity and scale-regression coefficients.
#' @param component optional parameter namespace. Use \code{"random"} with one
#'   explicitly selected semantic random-effect quantity.
#' @param parameter semantic random-effect quantity used when
#'   \code{component = "random"}.
#' @param ... additional arguments. The internal \code{.weights} argument can
#' supply precomputed PSIS weights for callers that already extracted them.
#'
#' @details
#' COVRATIO is computed using importance sampling weights to approximate the
#' leave-one-out covariance matrices without refitting the model.
#' Estimate-unit LOO must first be computed with
#' \code{model <- add_loo(model, unit = "estimate")}, unless internal weights
#' are supplied.
#'
#' \deqn{COVRATIO_i = \frac{\det(Cov(\beta)_{-i})}{\det(Cov(\beta))}}
#'
#' Values > 1 indicate that the observation improves precision (decreases
#' variance), while values < 1 indicate that the observation decreases precision
#' (increases variance).
#' For \code{brma.mv()} objects, COVRATIO uses estimate-unit PSIS weights. With
#' correlated known-\code{V} data, this is influence under conditional estimate
#' deletion, not independent-study deletion.
#' A requested random-effect correlation must be defined in every posterior
#' draw. If either SD is zero in some draws, the complete influence request is
#' unavailable; explicitly select an everywhere-defined quantity with
#' \code{component = "random"} and \code{parameter} instead.
#' An explicitly selected allocation variance share must also be defined
#' in every draw. A between-block share is undefined when no component
#' is active, and a within-block share is undefined at zero block variance.
#' A partial or empty share raises
#' \code{RoBMA_influence_undefined_quantity} with the defined draw count.
#' Parameters with zero posterior variance are excluded from the covariance
#' determinant and reported in a printed note when available. Ordered terms
#' retain their fitted totals and omit one share per metadata-declared Dirichlet
#' simplex. Aliases of a shared allocation source contribute its independent
#' coordinates only once. If no estimable
#' parameters remain, or if a full or LOO covariance determinant is zero or
#' non-finite after exclusion, COVRATIO is undefined and values are reported as
#' \code{NaN}.
#'
#' @return A named numeric vector of COVRATIO values, one for each observation.
#'
#' @examples \dontrun{
#' if (requireNamespace("metadat", quietly = TRUE)) {
#'   data(dat.lehmann2018, package = "metadat")
#'   fit <- bPET(yi = yi, vi = vi, data = dat.lehmann2018, measure = "SMD")
#'   fit <- add_loo(fit)
#'
#'   covratio(fit)
#' }
#' }
#'
#' @seealso \code{\link{influence.brma}}, \code{\link{dffits.brma}}, \code{\link{cooks.distance.brma}}
#' @aliases covratio
#' @exportS3Method
covratio.brma <- function(model, type = "mods", component = NULL,
                          parameter = NULL, ...) {
  .require_analysis(model)

  dots <- list(...)
  .weights <- dots[[".weights"]]
  BayesTools::check_char(type, "type", allow_values = c("mods", "scale"))
  BayesTools::check_char(component, "component", check_length = 1,
                         allow_NULL = TRUE)
  BayesTools::check_char(parameter, "parameter", check_length = 1,
                         allow_NULL = TRUE)
  component <- .diagnostic_parameter_component(
    type          = type,
    component     = component,
    type_supplied = !missing(type),
    allow_bias    = FALSE
  )
  if (identical(component, "random") && is.null(parameter)) {
    stop(
      "COVRATIO for random-effect quantities requires one explicit 'parameter'.",
      call. = FALSE
    )
  }
  if (!identical(component, "random") && !is.null(parameter)) {
    stop("'parameter' is currently available only with component = 'random'.",
         call. = FALSE)
  }

  if (is.null(.weights)) {
    psis_context <- .diagnostic_psis_context(model)
    .diagnostic_check_loo(model, context = psis_context, unit = "estimate")
    weights <- psis_context[["psis_weights"]]
  } else {
    weights <- .weights
  }

  # determine whether to extract formula (for meta-regression) or parameter (for intercept-only)
  is_scale <- .is_scale(model)

  # We follow dfbetas logic here:
  if (component == "mods") {
    # factor levels can be linearly dependent (e.g., mean-difference coding)
    # and so can the original-scale intercept and slopes of a standardized
    # predictor; the fitted coordinates (standardized, uncontrasted) are the
    # independent parameters of the posterior
    samples_table <- .diagnostic_location_parameter_samples(
      model,
      standardized_coefficients = TRUE,
      transform_factors         = FALSE
    )
  } else if (component == "scale") {
    if (is_scale) {
      # scale-regression: tau is modeled via log_tau formula
      samples_table <- BayesTools::JAGS_estimates_table(
        fit                    = model[["fit"]],
        apply_modifiers        = FALSE,
        keep_formulas          = "log_tau",
        remove_inclusion       = TRUE,
        random_effects_summary = "none",
        remove_diagnostics     = TRUE,
        return_samples         = TRUE
      )
    } else {
      # random/fixed effects: tau is a parameter (intercept)
      samples_table <- BayesTools::JAGS_estimates_table(
        fit                    = model[["fit"]],
        apply_modifiers        = FALSE,
        keep_parameters        = "tau",
        remove_inclusion       = TRUE,
        random_effects_summary = "none",
        remove_diagnostics     = TRUE,
        return_samples         = TRUE
      )
    }
  } else if (component == "random") {
    samples_table <- .diagnostic_random_parameter_samples(
      model     = model,
      parameter = parameter
    )
  }

  if (identical(component, "random")) {
    .diagnostic_check_random_defined(samples_table, "COVRATIO")
  }

  # Ensure matrix (S x P)
  beta_samples <- as.matrix(samples_table)
  if (component %in% c("mods", "scale")) {
    beta_samples <- .covratio_ordered_coordinates(model, beta_samples,
      if (component == "mods") "mu" else "log_tau")
  }

  # A declared ordinary fixed heterogeneity can have a valid empty table:
  # no stochastic scale coefficient exists. Do not accept empty selections
  # for random-formula/scale models or zero-row/malformed posterior carriers.
  if (identical(component, "scale") && !is_scale && !.is_random(model) &&
      !is.null(.fixed_tau_prior_value(model[["priors"]])) &&
      nrow(beta_samples) > 0L && ncol(beta_samples) == 0L) {
    posterior_samples <- as.matrix(.get_posterior_samples(model[["fit"]]))
    if (nrow(posterior_samples) != nrow(beta_samples) ||
        any(!is.finite(posterior_samples))) {
      stop("COVRATIO requires finite posterior draws with matching row counts.",
           call. = FALSE)
    }
    weights <- .influence_normalize_weights(weights, nrow(beta_samples))
    out <- .diagnostic_with_note(
      .diagnostic_set_names(rep(NaN, ncol(weights)), model),
      class = "covratio.brma",
      note = paste0("COVRATIO could not be computed because no parameters with ",
        "non-zero posterior variance remain; values are reported as NaN.")
    )
    if (inherits(model, "brma.mv")) {
      out <- .brma_mv_attach_target_metadata(out, "covratio()")
    }
    return(out)
  }

  result <- .covratio_internal(beta_samples, weights)
  K      <- length(result[["values"]])
  note   <- NULL

  if (any(result[["excluded"]])) {
    zero_note <- .diagnostic_excluded_zero_variance_note(
      diagnostic = "COVRATIO",
      parameters = colnames(beta_samples)[result[["excluded"]]],
      variance   = "posterior"
    )
    if (all(result[["excluded"]])) {
      note <- .diagnostic_collect_notes(
        zero_note,
        "COVRATIO could not be computed because no parameters with non-zero posterior variance remain; values are reported as NaN."
      )
      out <- .diagnostic_with_note(
        .diagnostic_set_names(rep(NaN, K), model),
        class = "covratio.brma",
        note  = note
      )
      if (inherits(model, "brma.mv")) {
        out <- .brma_mv_attach_target_metadata(out, "covratio()")
      }
      return(out)
    }
    note <- .diagnostic_collect_notes(note, zero_note)
  }

  if (!result[["full_defined"]]) {
    note <- .diagnostic_collect_notes(
      note,
      "COVRATIO could not be computed because the full posterior covariance determinant is zero or non-finite; values are reported as NaN."
    )
    out <- .diagnostic_with_note(
      .diagnostic_set_names(rep(NaN, K), model),
      class = "covratio.brma",
      note  = note
    )
    if (inherits(model, "brma.mv")) {
      out <- .brma_mv_attach_target_metadata(out, "covratio()")
    }
    return(out)
  }

  out <- result[["values"]]
  out <- .diagnostic_set_names(out, model)
  if (any(!result[["loo_defined"]])) {
    note <- .diagnostic_collect_notes(
      note,
      "COVRATIO could not be computed for one or more observations because the LOO covariance determinant is zero or non-finite; affected values are reported as NaN."
    )
  }
  out <- .diagnostic_with_note(
    out,
    class = "covratio.brma",
    note  = note
  )

  if (inherits(model, "brma.mv")) {
    out <- .brma_mv_attach_target_metadata(out, "covratio()")
  }

  return(out)
}


# Ordered total/share targets retain fitted totals. A declared Dirichlet source
# contributes dim - 1 coordinates once, independently of how many terms display
# aliases of its shares. The public source metadata owns dimensions and order.
.covratio_ordered_coordinates <- function(model, samples, formula_parameter) {

  specs <- BayesTools::JAGS_ordered_parameter_spec(model[["fit"]])
  relevant <- vapply(specs, function(spec) {
    identical(spec[["label_parts"]][["formula_parameter"]], formula_parameter)
  }, logical(1))
  if (!any(relevant)) return(samples)
  specs <- BayesTools::JAGS_ordered_parameter_spec(model[["fit"]],
    parameters = names(specs)[relevant], draws = .get_posterior_samples(model[["fit"]]))
  omit <- character()
  seen <- list()
  for (spec in specs) {
    sampled <- spec[["sampled_parameters"]]
    share_names <- sampled[["allocation_names"]]
    labels <- BayesTools::parameter_labels(sampled[["label_parts"]][share_names],
      style = "table", formula_prefix = TRUE)
    offset <- 0L
    for (allocation in spec[["allocations"]]) {
      if (!identical(allocation[["spec"]][["type"]], "dirichlet")) next
      dimension <- allocation[["dim"]]
      positions <- offset + seq_len(dimension)
      if (max(positions) > length(labels) ||
          length(allocation[["coordinates"]]) != dimension ||
          any(!labels[positions] %in% colnames(samples))) {
        .stop_refit_required("Ordered COVRATIO coordinates are unavailable. Refit the model with the current RoBMA/BayesTools build.")
      }
      for (j in seq_len(dimension)) {
        source <- list(key = allocation[["key"]], coordinate = allocation[["coordinates"]][j])
        duplicate <- any(vapply(seen, identical, logical(1), y = source))
        if (j == dimension || duplicate) omit <- c(omit, labels[positions[j]])
        seen[[length(seen) + 1L]] <- source
      }
      offset <- offset + dimension
    }
    if (offset != length(share_names)) {
      .stop_refit_required("Ordered COVRATIO source dimensions are unavailable. Refit the model with the current RoBMA/BayesTools build.")
    }
  }
  samples[, !colnames(samples) %in% omit, drop = FALSE]
}


# ---------------------------------------------------------------------------- #
# .covratio_internal
# ---------------------------------------------------------------------------- #
#
# Compute covariance determinant ratios in affine-standardized coordinates.
#
# ---------------------------------------------------------------------------- #
.covratio_internal <- function(samples, weights) {

  coordinates <- .influence_sample_coordinates(samples)
  weights     <- .influence_normalize_weights(weights, nrow(samples))
  excluded    <- !coordinates[["variable"]]
  K           <- ncol(weights)
  values      <- rep(NaN, K)
  loo_defined <- rep(FALSE, K)

  if (all(excluded)) {
    return(list(
      values       = values,
      excluded     = excluded,
      full_defined = FALSE,
      loo_defined  = loo_defined
    ))
  }

  samples  <- coordinates[["samples"]][, !excluded, drop = FALSE]
  full_cov <- stats::cov.wt(
    samples,
    wt     = rep(1 / nrow(samples), nrow(samples)),
    method = "ML"
  )[["cov"]]
  full_log_det <- .positive_log_determinant(full_cov)
  if (!is.finite(full_log_det)) {
    return(list(
      values       = values,
      excluded     = excluded,
      full_defined = FALSE,
      loo_defined  = loo_defined
    ))
  }

  for (i in seq_len(K)) {
    loo_cov     <- stats::cov.wt(
      samples,
      wt     = weights[, i],
      method = "ML"
    )[["cov"]]
    loo_log_det <- .positive_log_determinant(loo_cov)
    if (is.finite(loo_log_det)) {
      values[[i]]      <- exp(loo_log_det - full_log_det)
      loo_defined[[i]] <- TRUE
    }
  }

  return(list(
    values       = values,
    excluded     = excluded,
    full_defined = TRUE,
    loo_defined  = loo_defined
  ))
}


# ---------------------------------------------------------------------------- #
# .positive_log_determinant
# ---------------------------------------------------------------------------- #
#
# Return a finite log determinant only for positive-definite matrices.
#
# ---------------------------------------------------------------------------- #
.positive_log_determinant <- function(x) {

  value <- determinant(x, logarithm = TRUE)
  if (value[["sign"]] != 1 || !is.finite(value[["modulus"]])) {
    return(NA_real_)
  }

  return(as.numeric(value[["modulus"]]))
}


#' @exportS3Method
print.covratio.brma <- function(x, ...) {

  note    <- attr(x, "note")
  printed <- x
  attr(printed, "note") <- NULL
  attr(printed, "RoBMA_target") <- NULL
  class(printed) <- NULL
  print(printed, ...)
  .print_diagnostic_note(note)

  return(invisible(x))
}


#' @title Convert COVRATIO Results to a Data Frame
#'
#' @description Converts a \code{covratio.brma} vector to a component-aware
#' long data frame.
#'
#' @param x a \code{covratio.brma} object.
#' @param row.names \code{NULL} or a character vector giving the row names.
#' @param optional logical; passed to the final data-frame coercion.
#' @param stringsAsFactors accepted for compatibility with \code{data.frame()}.
#' @param ... unused additional arguments.
#'
#' @return A plain \code{data.frame} with leading \code{component} and
#' \code{parameter} columns and a numeric \code{value} column.
#'
#' @export
as.data.frame.covratio.brma <- function(
    x, row.names = NULL, optional = FALSE, stringsAsFactors = FALSE, ...) {

  table <- data.frame(
    value       = as.numeric(x),
    row.names   = names(x),
    check.names = FALSE
  )
  output <- .output_table_as_long_data_frame(
    table            = table,
    component        = "covratio",
    row.names        = row.names,
    optional         = optional,
    stringsAsFactors = stringsAsFactors
  )

  return(output)
}
