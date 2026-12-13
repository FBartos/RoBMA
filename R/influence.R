# ============================================================================ #
# brma.influence.R
# ============================================================================ #
#
# This file contains the influence method for brma model fits. It computes
# various diagnostics (DFFITS, Cook's distance, COVRATIO, etc.) to identify
# influential observations.
#
# ============================================================================ #


#' @title Measure Influence for brma Objects
#'
#' @description Computes DFFITS, Cook's distance, COVRATIO, and other
#' influence diagnostics for a fitted brma object.
#'
#' @param model a fitted brma object.
#' @param ... additional arguments (currently ignored).
#'
#' @return An object of class \code{"infl.brma"}, which corresponds to the
#' structure of \code{metafor::influence} objects. It is a list containing:
#' \item{inf}{A data frame with columns: \code{rstudent}, \code{dffits},
#' \code{cook.d}, \code{cov.r}, \code{tau.del}, and \code{hat}, where available.
#' The \code{tau.del} column is the PSIS leave-one-out posterior mean of the
#' root mean square of total row-level heterogeneity over the remaining
#' scale-model rows after each deletion, the root mean square over the observed
#' design that \code{\link{summary_heterogeneity}} reports. It differs from the
#' arithmetic mean of the observation-specific tau that 4.0.0 used, which is never
#' larger. It is not a pooled log-scale design prediction.}
#' \item{dfbs}{A data frame with DFBETAS values for the model coefficients.}
#' Undefined COVRATIO and coefficient DFBETAS values are reported as
#' \code{NaN} with an explanatory note. DFFITS returns \code{NA} when its
#' leave-one-out posterior fitted-value SD is zero, without a separate note.
#' For binomial and Poisson GLMMs the \code{rstudent} component is the
#' descriptive normal approximation of \code{\link{rstudent.brma}} (and the
#' DFFITS, Cook's distance, and hat columns are not available).
#' For \code{brma.mv()} objects, influence returns only components with
#' implemented estimate-unit targets. DFFITS and Cook's distance report
#' influence on fixed-location fitted values \eqn{\mu = X\beta}; \code{tau.del}
#' is currently deferred.
#' With correlated known-\code{V} data, the returned PSIS influence components
#' use conditional estimate deletion rather than independent-study deletion.
#'
#' @details
#' The \code{hat} column uses the design of each draw's member for ensembles
#' whose members differ in their PET and PEESE terms, as described in
#' \code{\link{hatvalues.brma}}.
#'
#' Selection \code{brma.mv()} models are currently unavailable through this
#' aggregate diagnostic. Standalone DFFITS and Cook's distance are available
#' for normal outcomes without a weightfunction component.
#'
#' For known-\code{V} models, the hat values require applying the inverse of
#' the marginal covariance. DFFITS and Cook's distance use PSIS fixed-location
#' moments and do not apply this inverse. A covariance that is too
#' ill-conditioned for that (a reciprocal condition number of about \code{2e-10}
#' or less in any posterior draw used) is unavailable: the call stops with an
#' error of class \code{RoBMA_known_v_precision_unavailable}, whose parent class
#' is \code{RoBMA_numerical_unavailable}, instead of returning a rounded number.
#' The condition carries the draw positions (\code{rows}) and their
#' \code{reciprocal_condition}.
#'
#' @examples \dontrun{
#' if (requireNamespace("metadat", quietly = TRUE)) {
#'   data(dat.lehmann2018, package = "metadat")
#'   fit <- brma(
#'     yi      = yi,
#'     vi      = vi,
#'     data    = dat.lehmann2018,
#'     measure = "SMD",
#'     seed    = 1,
#'     silent  = TRUE
#'   )
#'   fit <- add_loo(fit)
#'
#'   inf <- influence(fit)
#'   print(inf)
#' }
#' }
#'
#' @seealso \code{\link{dffits.brma}}, \code{\link{cooks.distance.brma}},
#' \code{\link{covratio.brma}}, \code{\link{dfbetas.brma}}, \code{\link{hatvalues.brma}}
#' @exportS3Method
influence.brma <- function(model, ...) {
  .require_analysis(model)

  # object information
  # hatvalues, dffit, and cooks distance are possible only for normal-normal models
  outcome_type       <- .outcome_type(model)
  is_weightfunction  <- .is_weightfunction(model)
  .check_residual_type_availability(
    type              = "rstudent",
    outcome_type      = outcome_type,
    is_weightfunction = is_weightfunction
  )
  if (inherits(model, "brma.mv")) {
    .check_fixed_location_influence_available(model, "influence")
  }
  psis_context       <- .diagnostic_psis_context(model)
  loo_wts            <- psis_context[["psis_weights"]]


  ### Precomputed Shared Components
  # rstudent (LOO-PIT residuals)
  rstud_df     <- rstudent.brma(model, .psis_context = psis_context)
  rstudent_val <- rstud_df[["z"]]

  if (inherits(model, "brma.mv")) {
    fit_samples <- .influence_fit_samples(model)
    fit_summary <- .psis_influence_summary(
      samples     = fit_samples,
      weights     = loo_wts,
      fit_moments = "all",
      variance    = "matching"
    )
    dffits_val  <- .dffits_internal(fit_samples, loo_wts, fit_summary)
    cook_val    <- .cooks.distance_internal(
      fit_samples, loo_wts, fit_summary
    )
    cov_val     <- covratio.brma(model, .weights = loo_wts)
    cov_note    <- attr(cov_val, "note")
    cov_val     <- as.numeric(cov_val)
    dfb_val     <- dfbetas.brma(model, .weights = loo_wts)
    dfb_note    <- attr(dfb_val, "note")

    inf_df <- data.frame(
      rstudent = rstudent_val,
      dffits   = dffits_val,
      cook.d   = cook_val,
      cov.r    = cov_val,
      hat      = hatvalues.brma(model)
    )
    inf_df <- .diagnostic_set_rownames(inf_df, model)

    res <- list(
      inf  = inf_df,
      dfbs = dfb_val
    )
    note <- .diagnostic_collect_notes(cov_note, dfb_note)
    if (!is.null(note)) {
      attr(res, "note") <- note
    }
    class(res) <- "infl.brma"
    return(res)
  }

  # Hat Matrix Samples (S x K)
  if (outcome_type == "norm" && !is_weightfunction) {
    hat_res <- .compute_hat_matrix_samples(
      object             = model,
      conditioning_depth = "marginal",
      return_full_H      = FALSE,
      return_se          = FALSE
    )
    hat_samples <- hat_res[["H_diag"]]

    # Hat Values (Posterior Means)
    hat_val <- colMeans(hat_samples)

    fit_samples <- .influence_fit_samples(model)
  }

  ### Compute Individual Diagnostics using Shared Components
  # DFFITS
  if (outcome_type == "norm" && !is_weightfunction) {
    fit_summary <- .psis_influence_summary(
      samples     = fit_samples,
      weights     = loo_wts,
      fit_moments = "all",
      variance    = "matching"
    )
    dffits_val <- .dffits_internal(fit_samples, loo_wts, fit_summary)
  }

  # Cook's Distance
  if (outcome_type == "norm" && !is_weightfunction) {
    cook_val <- .cooks.distance_internal(
      fit_samples, loo_wts, fit_summary
    )
  }

  # COVRATIO
  # covratio uses weights and beta samples, not hat_samples directly.
  cov_val  <- covratio.brma(model, .weights = loo_wts)
  cov_note <- attr(cov_val, "note")
  cov_val <- as.numeric(cov_val)

  # DFBETAS
  # dfbetas uses weights and beta samples.
  dfb_val  <- dfbetas.brma(model, .weights = loo_wts)
  dfb_note <- attr(dfb_val, "note")

  # Compute tau.del (LOO aggregate heterogeneity estimate)
  tau_del_val <- .influence_tau_del(model, weights = loo_wts)

  # Construct 'inf' data frame
  if (outcome_type == "norm" && !is_weightfunction) {
    inf_df <- data.frame(
      rstudent = rstudent_val,
      dffits   = dffits_val,
      cook.d   = cook_val,
      cov.r    = cov_val,
      tau.del  = tau_del_val,
      hat      = hat_val
    )
  } else {
    inf_df <- data.frame(
      rstudent = rstudent_val,
      cov.r    = cov_val,
      tau.del  = tau_del_val
    )
  }
  inf_df <- .diagnostic_set_rownames(inf_df, model)


  ### Return list structure matching metafor
  res <- list(
    inf  = inf_df,
    dfbs = dfb_val
  )
  note <- .diagnostic_collect_notes(cov_note, dfb_note)
  if (!is.null(note)) {
    attr(res, "note") <- note
  }

  class(res) <- "infl.brma"
  return(res)
}


# ---------------------------------------------------------------------------- #
# .influence_tau_del
# ---------------------------------------------------------------------------- #
#
# PSIS leave-one-out remaining-row RMS heterogeneity for influence diagnostics.
#
.influence_tau_del <- function(model, weights) {

  is_scale          <- .is_scale(model)
  is_multilevel     <- .is_multilevel(model)
  K                 <- ncol(weights)
  posterior_samples <- .get_posterior_samples(model[["fit"]])

  tau_result <- .evaluate.brma.tau(
    fit               = model[["fit"]],
    scale_data        = model[["data"]][["scale"]],
    scale_formula     = if (is_scale) .create_fit_formula_list(data = model[["data"]], "scale") else NULL,
    scale_priors      = model[["priors"]][["scale"]],
    is_scale          = is_scale,
    is_multilevel     = is_multilevel,
    is_random         = .is_random(model),
    K                 = K,
    posterior_samples = posterior_samples,
    fixed_tau         = .fixed_tau_prior_value(model[["priors"]]),
    fixed_rho         = .fixed_rho_prior_value(model[["priors"]])
  )
  tau_total <- .root_sum_squares(
    tau_result[["tau_within"]],
    tau_result[["tau_between"]]
  )

  return(.influence_tau_del_from_samples(tau_total, weights))
}


# ---------------------------------------------------------------------------- #
# .influence_tau_del_from_samples
# ---------------------------------------------------------------------------- #
#
# @param tau_samples S x K matrix of observation-level total tau samples.
# @param weights S x K matrix of normalized PSIS weights.
#
.influence_tau_del_from_samples <- function(tau_samples, weights) {

  if (!is.matrix(tau_samples)) {
    tau_samples <- as.matrix(tau_samples)
  }
  if (!is.matrix(weights)) {
    weights <- as.matrix(weights)
  }
  if (!identical(dim(tau_samples), dim(weights))) {
    stop("'tau_samples' and 'weights' must have the same dimensions.",
         call. = FALSE)
  }

  K <- ncol(tau_samples)
  if (K > 1L) {
    # Accumulate each side of a deletion separately. Subtracting its square
    # from the total loses smaller remaining scales when one row dominates.
    # Scaling before the stable norm also avoids squaring finite large SDs.
    divisor     <- sqrt(K - 1L)
    tau_deleted <- matrix(0, nrow(tau_samples), K)
    left        <- numeric(nrow(tau_samples))
    for (i in seq_len(K)) {
      tau_deleted[, i] <- left
      if (i < K) {
        left <- .root_sum_squares(left, tau_samples[, i] / divisor)
      }
    }
    right <- numeric(nrow(tau_samples))
    for (i in rev(seq_len(K))) {
      tau_deleted[, i] <- .root_sum_squares(tau_deleted[, i], right)
      if (i > 1L) {
        right <- .root_sum_squares(right, tau_samples[, i] / divisor)
      }
    }
  } else {
    tau_deleted <- tau_samples
  }

  return(unname(colSums(weights * tau_deleted)))
}

#' @exportS3Method
print.infl.brma <- function(x, digits = 3, ...) {
  cat("Influence diagnostics:\n")
  print(x$inf, digits = digits, ...)
  cat("\nDFBETAS:\n")
  # the notes of the DFBETAS are among those of the result, printed once
  dfbs <- x$dfbs
  attr(dfbs, "note") <- NULL
  print(dfbs, digits = digits, ...)
  .print_diagnostic_note(attr(x, "note"))
  invisible(x)
}


#' @title Convert Influence Results to a Data Frame
#'
#' @description Converts the influence and DFBETAS tables displayed by an
#' \code{infl.brma} object to one component-aware long data frame.
#'
#' @param x an \code{infl.brma} object.
#' @param row.names \code{NULL} or a character vector giving the row names.
#' @param optional logical; passed to the final data-frame coercion.
#' @param stringsAsFactors accepted for compatibility with \code{data.frame()}.
#' @param ... unused additional arguments.
#'
#' @return A plain \code{data.frame} with leading \code{component} and
#' \code{parameter} columns. The note of DFBETAS reported for the coefficients
#' of the standardized predictors because their original-scale transformation
#' is unavailable is kept in the attribute \code{original_scale_unavailable}
#' and signalled once with a warning of class
#' \code{RoBMA_original_scale_unavailable}.
#'
#' @export
as.data.frame.infl.brma <- function(
    x, row.names = NULL, optional = FALSE, stringsAsFactors = FALSE, ...) {

  tables <- list(
    .output_table_as_long_data_frame(
      table            = x[["inf"]],
      component        = "influence",
      stringsAsFactors = stringsAsFactors
    ),
    .output_table_as_long_data_frame(
      table            = x[["dfbs"]],
      component        = "dfbetas",
      stringsAsFactors = stringsAsFactors
    )
  )
  output <- .output_bind_long_data_frames(
    tables    = tables,
    row.names = row.names,
    optional  = optional
  )
  output <- .export_original_scale_note(
    output, list(dfbetas = attr(x[["dfbs"]], "original_scale_unavailable", exact = TRUE))
  )

  return(output)
}
