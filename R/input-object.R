#' @title Fitting specification
#' @name fitting_specification
#'
#' @description
#' The `brma` family of functions uses the following arguments to specify the
#' MCMC sampling and fitting settings.
#'
#' @param sample numeric. Number of MCMC samples to save per chain; each
#' chain runs `sample * thin` sampling iterations. Defaults to `5000`.
#' @param burnin numeric. Length of burn-in in samples per chain at the
#' thinning `thin`, like `sample`: each chain runs `burnin * thin` burn-in
#' iterations. Defaults to `2000`. With at least two chains, the chains are
#' checked for agreement over the last `min(burnin_extend, burnin)` samples
#' of burn-in, taken every `thin` iterations (at least 100 samples), before
#' sampling starts, and with `autofit` burn-in is extended until they agree
#' (see `burnin_max_Rhat` in [set_autofit_control()] for when the check
#' runs). With `burnin` below 100 the check does not run, and with `burnin`
#' at most `burnin_extend` it checks the whole burn-in. The fitted JAGS
#' object (`BayesTools::bt_execution(object$fit)$burnin`) reports the burn-in that was run, in
#' samples; the fitting settings (`object$fit_control$burnin`) keep the
#' requested value.
#' @param adapt numeric. Length of the adaptation phase in samples per chain
#' at the thinning `thin`: where a sampler adapts, each chain runs
#' `adapt * thin` adaptation iterations. Defaults to `500`.
#' @param chains numeric. Number of MCMC chains. Defaults to `3`.
#' @param thin numeric. Thinning interval: one sample is retained every
#' `thin` iterations. Defaults to `1`. `adapt`, `burnin` and `sample` count
#' samples at this thinning, so a fit requests `(adapt + burnin + sample) * thin`
#' iterations per chain before any automatic extensions of burn-in or sampling
#' (without the adaptation iterations when no sampler adapts); see `thin` in
#' [BayesTools::JAGS_fit()] for the largest settings.
#' @param parallel logical. Whether to run MCMC chains in parallel. Defaults to `FALSE`.
#' @param autofit logical. Whether to automatically extend the MCMC chains if convergence is not met.
#' Defaults to `FALSE`.
#' @param autofit_control list of autofit control settings. See [set_autofit_control()] for details.
#' @param convergence_checks list of convergence check settings. See [set_convergence_checks()] for details.
#' @param seed numeric. Random seed for reproducibility. Defaults to `NULL`.
#' @param silent logical. Whether to suppress fitting progress and some
#' diagnostic warnings. Defaults to `RoBMA.get_option("silent")`.
#' @param ... additional advanced arguments. Fitting functions reject unused
#' arguments; currently recognized internal arguments include `only_data`,
#' `only_priors`, `is_JASP`, and `is_JASP_prefix`.
#'
#' @seealso \code{\link{brma}}, \code{\link{set_autofit_control}}, \code{\link{set_convergence_checks}}
#' @keywords internal
#' @aliases fitting_specification
NULL

### creates basic RoBMA object with
# - fit_control
# - autofit_control
# - convergence_checks
#
# @param dots additional arguments originally passed as ...
# @param chains Number of MCMC chains
# @param adapt Adaptation, in samples per chain at the thinning 'thin'
# @param burnin Burn-in, in samples per chain at the thinning 'thin'
# @param sample Number of samples per chain
# @param thin Thinning interval (iterations per sample)
# @param autofit Whether to use autofit
# @param parallel Whether to run chains in parallel
# @param silent Whether to suppress output
# @param seed Random seed
# @param autofit_control Autofit control settings
# @param convergence_checks Convergence check settings
#
# @return A list containing fit_control, autofit_control, convergence_checks
.createObject <- function(
    dots, class,
    chains, adapt, burnin, sample, thin,
    autofit, parallel, silent, seed,
    autofit_control, convergence_checks) {

  object       <- NULL

  ### input global settings if unspecified
  if (missing(silent)) {
    silent <- RoBMA.get_option("silent")
  }

  ### check and store MCMC settings
  object$fit_control <- BayesTools::JAGS_check_and_list_fit_settings(
    chains = chains, adapt = adapt, burnin = burnin, sample = sample,
    thin = thin, autofit = autofit, parallel = parallel, cores = chains,
    silent = silent, seed = seed
  )
  .check_control_named(autofit_control, "autofit_control")
  object$autofit_control    <- BayesTools::JAGS_check_and_list_autofit_settings(autofit_control = autofit_control)
  object$convergence_checks <- .check_and_list_convergence_checks(convergence_checks = convergence_checks)


  ### include JASP indicators for progress bars
  if (!is.null(dots[["is_JASP"]])) {
    object[["is_JASP"]]        <- dots[["is_JASP"]]
    object[["is_JASP_prefix"]] <- dots[["is_JASP_prefix"]]
  }


  ### add class
  class(object) <- class

  .bind_analysis(object, "data")
}

.set_only_priors_class <- function(object) {

  class(object) <- unique(c("only_priors.brma", class(object)))

  .bind_analysis(object, "priors")
}

.validate_constructor_dots <- function(dots, caller) {

  allowed <- c(
    "only_data", "only_priors", "is_JASP", "is_JASP_prefix"
  )
  .check_unused_dots(
    dots    = dots,
    allowed = allowed,
    caller  = caller
  )

  bool_arguments <- intersect(
    c("only_data", "only_priors", "is_JASP"),
    names(dots)
  )
  for (argument in bool_arguments) {
    BayesTools::check_bool(
      dots[[argument]],
      argument,
      allow_NA = FALSE
    )
  }

  if ("is_JASP_prefix" %in% names(dots)) {
    BayesTools::check_char(
      dots[["is_JASP_prefix"]],
      "is_JASP_prefix",
      check_length = 1,
      allow_NA     = FALSE
    )
  }

  return(dots)
}

.check_unused_dots <- function(dots, allowed, caller) {

  if (length(dots) == 0L) {
    return(invisible(TRUE))
  }

  dot_names <- names(dots)
  if (is.null(dot_names)) {
    dot_names <- rep("", length(dots))
  }

  unused <- dot_names[!nzchar(dot_names) | !dot_names %in% allowed]
  if (length(unused) == 0L) {
    return(invisible(TRUE))
  }

  unused[!nzchar(unused)] <- "<unnamed>"
  stop(
    "Unused argument", if (length(unused) > 1L) "s" else "",
    " in ", caller, ": ",
    paste0("'", unused, "'", collapse = ", "),
    call. = FALSE
  )
}

.warn_unused_dots <- function(dots, allowed, caller) {

  if (length(dots) == 0L) {
    return(invisible(TRUE))
  }

  dot_names <- names(dots)
  if (is.null(dot_names)) {
    dot_names <- rep("", length(dots))
  }

  unused <- dot_names[!nzchar(dot_names) | !dot_names %in% allowed]
  if (length(unused) == 0L) {
    return(invisible(TRUE))
  }

  unused[!nzchar(unused)] <- "<unnamed>"
  warning(
    "Unused argument", if (length(unused) > 1L) "s" else "",
    " in ", caller, ": ",
    paste0("'", unused, "'", collapse = ", "),
    call. = FALSE
  )

  return(invisible(TRUE))
}

.keep_allowed_dots <- function(dots, allowed) {

  if (length(dots) == 0L) {
    return(list())
  }

  dot_names <- names(dots)
  if (is.null(dot_names)) {
    return(list())
  }

  keep <- nzchar(dot_names) & dot_names %in% allowed

  return(dots[keep])
}

.autocompute_brma <- function(object) {

  marglik <- !inherits(object, "RoBMA")

  # A GLMM nuisance prior that the quadrature cannot certify
  # (RoBMA_glmm_numerical_error, including the unavailable-prior condition)
  # must not lose the sampled fit: the fit is valid, so it is returned with a
  # warning and add_loo() or add_waic() later gives the same error. LOO and
  # WAIC share the log-likelihood, so a failure of the first skips the second.
  skipped <- NULL
  for (criterion in c("loo", "waic")) {
    if (!RoBMA.get_option(paste0("autocompute.", criterion)) || !is.null(skipped)) {
      next
    }
    computed <- tryCatch(
      if (criterion == "loo") add_loo(object) else add_waic(object),
      RoBMA_glmm_numerical_error = function(condition) condition
    )
    if (inherits(computed, "RoBMA_glmm_numerical_error")) {
      skipped <- computed
    } else {
      object <- computed
    }
  }
  if (!is.null(skipped)) {
    warning(conditionMessage(skipped), " The fit is returned without LOO/WAIC.",
            call. = FALSE)
  }
  if (marglik && RoBMA.get_option("autocompute.marglik")) {
    object <- add_marglik(object)
  }

  return(object)
}


# Validate model indicators without changing their represented values.
.as_exact_model_indicator <- function(value, name, scalar = FALSE) {

  if ((!is.numeric(value) && !is.integer(value)) ||
      (scalar && length(value) != 1L) ||
      any(!is.finite(value))) {
    stop("'", name, "' must contain finite model indicators.", call. = FALSE)
  }
  if (any(value != trunc(value))) {
    stop("'", name, "' must be integer-valued.", call. = FALSE)
  }
  if (any(abs(value) > .Machine$integer.max)) {
    stop("'", name, "' exceeds R's supported integer range.", call. = FALSE)
  }

  return(as.integer(value))
}


.extract_posterior_indicator <- function(posterior_samples, parameter,
                                         prior = NULL, column = NULL) {

  if (is.null(column)) {
    column <- paste0(parameter, "_indicator")
  }
  if (!column %in% colnames(posterior_samples)) {
    stop("Missing posterior model indicator: '", column, "'.",
         call. = FALSE)
  }

  indicator <- tryCatch(
    .as_exact_model_indicator(posterior_samples[, column], column),
    error = function(error) {
      stop(
        "Invalid posterior model indicator: '", column, "'. ",
        conditionMessage(error),
        call. = FALSE
      )
    }
  )
  if (!is.null(prior)) {
    valid_values <- seq_len(length(prior))
    if (any(!indicator %in% valid_values)) {
      stop("Invalid posterior model indicator range: '", column, "'.",
           call. = FALSE)
    }
  }

  return(indicator)
}


### object tools options
# add simple summary and model coefficients to the object
# (this differ from more customizable user facing summary function)
# The summary is on the original predictor scale; formula parameters without
# BayesTools' transformation to it are reported on the standardized scale with
# a note (.with_original_scale_fallback()).
.object_summary      <- function(object) {

  summary_table <- function(object, transform_scaled) {
    remove_parameters <- c(
      "theta",      # remove random-effects (estimate-level)
      "gamma",      # remove random-effects (cluster-level)
      "sampling_z", # remove known-V sampling dependency factors
      "pi",         # remove baserate for OR models
      "phi"          # remove lograte for IRR models
    )
    if (.location_omit_fixed_zero_intercept(object, transform_scaled = transform_scaled)) {
      remove_parameters <- c(remove_parameters, "mu_intercept")
    }

    # provide a simple summary
    BayesTools::JAGS_estimates_table(
      fit               = object[["fit"]],
      apply_modifiers   = FALSE,
      transform_factors = TRUE,
      transform_scaled  = transform_scaled,
      remove_spike_0    = FALSE,
      remove_parameters = remove_parameters,
      random_effects_summary = "standard"
    )
  }
  fallback  <- .with_original_scale_fallback(object, summary_table, per_formula = TRUE)
  estimates <- fallback[["value"]]
  rownames(estimates) <- .location_repair_intercept_labels(
    labels = rownames(estimates),
    object = object
  )
  estimates <- .summary_translate_scale_advice(estimates)
  estimates <- .attach_original_scale_note(estimates, .original_scale_output_note(
    object, fallback,
    shown = if (length(.original_scale_random_parameters(object)) > 0L) {
      "coefficients and random-effect quantities are reported for the standardized predictors"
    } else {
      "coefficients are reported for the standardized predictors"
    }
  ))

  return(estimates)
}
# The posterior means of the stored summary, with its note of the
# original-scale fallback (attribute 'warnings') where it has one.
.object_coefficients <- function(object) {

  estimates        <- object[["summary"]][,"Mean"]
  names(estimates) <- rownames(object[["summary"]])
  note <- attr(object[["summary"]], "original_scale_unavailable", exact = TRUE)
  if (!is.null(note)) {
    attr(estimates, "warnings") <- attr(object[["summary"]], "warnings", exact = TRUE)
  }

  return(estimates)
}
