#' @title Update a brma Fit
#'
#' @description
#' Extends an existing fitted \code{brma} object by additional MCMC samples,
#' updates study labels, and optionally recomputes cached fit-dependent
#' quantities.
#'
#' @param object a fitted \code{brma} object.
#' @param formula. unsupported; included for compatibility with
#'   \code{\link[stats]{update}}.
#' @param ... unsupported additional arguments.
#' @param sample_extend number of additional samples per chain, or
#'   \code{"auto"} to size this one extension from the convergence check of
#'   \code{object} against its stored autofit criteria, as
#'   \code{set_autofit_control(sample_extend = "auto")} sizes automatic
#'   extensions (at most twice the current samples per chain, but at least
#'   1000; \code{max_time} does not shorten it, as no draws of the call have
#'   been timed). Defaults to \code{NULL},
#'   which does not extend the chains; the \code{sample_extend} stored in the
#'   autofit control, including its default \code{"auto"}, is not used then.
#' @param adapt integer. Length of the adaptation run when JAGS rebuilds the
#'   sampler for this extension, in samples at the fit's thinning
#'   (\code{adapt * thin} iterations), as in the fitting functions. Defaults
#'   to \code{NULL}, which uses the \code{adapt} of the initial fit. A supplied value applies to this
#'   extension only and does not replace the initial setting that later
#'   extensions without \code{adapt} use. Requires \code{sample_extend}.
#' @param slab optional character vector of study labels. Updating labels does
#'   not refit or extend the model.
#' @param autofit_control list of autofit control settings. Values are merged
#'   with the existing settings before extending.
#' @param convergence_checks list of convergence check settings. Values are
#'   merged with the existing settings and used to re-check the fit.
#' @param recompute whether cached \code{loo}, \code{waic}, and
#'   \code{marglik} values already stored in \code{object} should be recomputed
#'   after extension (\code{"all"}) or dropped with a warning (\code{"drop"}).
#'   For a z-curve object, \code{"all"} also recomputes its estimates using
#'   the original settings. With \code{"drop"}, the result is the updated
#'   analysis without the z-curve estimates.
#' @param parallel logical. Whether to extend chains in parallel.
#' @param cores integer. Number of cores to use when \code{parallel = TRUE}.
#' @param silent logical. Whether to suppress progress and some diagnostic
#'   warnings during extension. Defaults to the setting stored with the fit.
#' @param evaluate unsupported; included for compatibility with
#'   \code{\link[stats]{update}}.
#'
#' @return The updated \code{brma} object.
#'
#' @details
#' Extending a fit preserves the fitted model and its posterior samples and
#' adds new samples. No additional burn-in is requested. The extension
#' rebuilds the compiled JAGS model from the stored chain states, which resets
#' the sampler tuning, so JAGS adapts again for \code{adapt * thin} iterations
#' (with the initial fit's \code{adapt} unless supplied) before collecting
#' those samples.
#' Warnings that adaptation was incomplete are kept with the fit's warnings.
#' Retained selection caches store normalizer calculations, not JAGS
#' model pointers or sampler tuning. Prior, data, and model-structure updates are intentionally not
#' supported by this method. For \code{brma.mv()} objects, the stored \code{V},
#' \code{R}, known-\code{V} backend, and marginalized random-effect metadata are
#' preserved because the fitted model structure is reused.
#'
#' Extensions continue the random-number generator state stored by JAGS. They
#' cannot be restarted from a new seed without changing the meaning of chain
#' continuation, so \code{update()} has no \code{seed} argument.
#' Extending a JAGS 4 fit requires refitting the original model under JAGS 5.
#'
#' Retained selection-normalizer caches are restored when compatible. Set
#' \code{RoBMA.options(selection.cache_retain = TRUE)} to retain the cache after
#' extension, or use [remove_selection_cache()] to remove saved cache entries.
#'
#' Only explicitly stored selection-sensitivity diagnostics are refreshed after
#' chain extension, silently and using their stored simulation settings,
#' independently of \code{recompute}. Models without a stored comparison do not
#' compute one. Label-only updates retain the stored diagnostic. Use
#' [selection_sensitivity_diagnostics()] to inspect the refreshed result or error.
#'
#' Named \code{NULL} elements in \code{autofit_control} and
#' \code{convergence_checks} explicitly disable or clear the corresponding
#' nullable setting. Omitted elements, a top-level \code{NULL}, and an empty
#' \code{list()} inherit the setting stored in \code{object}.
#'
#' @examples \dontrun{
#' fit <- update(fit, sample_extend = 1000)
#' fit <- update(fit, sample_extend = "auto")
#' fit <- update(fit, slab = paste("Study", seq_len(nobs(fit))))
#' }
#'
#' @export
update.brma <- function(
    object, formula. = NULL, ...,
    sample_extend = NULL, adapt = NULL, slab = NULL,
    autofit_control = NULL, convergence_checks = NULL,
    recompute = c("all", "drop"),
    parallel = NULL, cores = NULL, silent = NULL,
    evaluate = TRUE) {
  .require_analysis(object)

  if (!inherits(object, "brma")) {
    stop("'object' must be a 'brma' object.", call. = FALSE)
  }
  if (!is.null(formula.)) {
    stop("Updating formulas is not supported by update.brma().", call. = FALSE)
  }
  if (!isTRUE(evaluate)) {
    stop("update.brma() does not support 'evaluate = FALSE'.", call. = FALSE)
  }

  dots <- list(...)
  .check_unused_dots(
    dots    = dots,
    allowed = character(0),
    caller  = "update.brma()"
  )

  recompute <- match.arg(recompute)

  # a positive whole number of samples, or "auto" (sized by BayesTools)
  if (is.character(sample_extend)) {
    BayesTools::check_char(
      sample_extend,
      "sample_extend",
      allow_values = "auto",
      allow_NA     = FALSE
    )
  } else if (!is.null(sample_extend)) {
    BayesTools::check_int(
      sample_extend,
      "sample_extend",
      lower     = 1,
      allow_NA  = FALSE
    )
  }

  if (!is.null(adapt) && is.null(sample_extend)) {
    stop("The 'adapt' argument applies only to an extension; supply 'sample_extend'.", call. = FALSE)
  }

  # A fit whose allocation redistributes closed gates (possible only with
  # development builds before the constructors refused it) would sample on
  # while RoBMA derives the SDs of gate_action = "remove".
  if (!is.null(sample_extend) && .is_prior_random(object[["priors"]][["random"]])) {
    .check_prior.random_gate_action(object[["priors"]][["random"]], fitted = TRUE)
  }

  if (!is.null(slab)) {
    object <- .update_brma_slab(object = object, slab = slab)
  }

  # Validates an 'adapt' override as at fitting time.
  fit_control <- .update_fit_control(
    old_fit_control = object[["fit_control"]],
    chains          = NULL,
    adapt           = adapt,
    burnin          = NULL,
    sample          = NULL,
    thin            = NULL,
    autofit         = NULL,
    parallel        = parallel,
    cores           = cores,
    silent          = silent,
    seed            = NULL
  )
  # The override applies to this extension only; the object keeps the
  # adaptation of the initial fit for later extensions.
  extension_adapt <- fit_control[["adapt"]]
  fit_control[["adapt"]] <- object[["fit_control"]][["adapt"]]
  object[["fit_control"]] <- fit_control
  object[["autofit_control"]] <- .update_autofit_control(
    old_autofit_control = object[["autofit_control"]],
    autofit_control     = .update_brma_autofit_input(
      autofit_control = autofit_control,
      sample_extend   = sample_extend
    )
  )
  object[["convergence_checks"]] <- .update_convergence_checks(
    old_convergence_checks = object[["convergence_checks"]],
    convergence_checks     = convergence_checks
  )

  fit_extended <- !is.null(sample_extend)
  cached       <- .collect_brma_fit_cache(object)

  if (fit_extended) {
    # Z-curve estimates depend on every draw. Discard them before extension,
    # including during calls made by the cache refresh itself.
    z_request <- NULL
    if (inherits(object, "zplot_brma")) {
      z_request <- object[["zplot"]]
      object[["zplot"]] <- NULL
      class(object) <- setdiff(class(object), "zplot_brma")
    }
    object <- .extend_brma_fit_once(object, adapt = extension_adapt)
    object[["summary"]]      <- .object_summary(object)
    object[["coefficients"]] <- .object_coefficients(object)
    object <- .refresh_selection_sensitivity_diagnostics(object)
    object <- .refresh_brma_fit_cache(
      object    = object,
      cached    = cached,
      recompute = recompute
    )
    if (!is.null(z_request) && identical(recompute, "all")) {
      object <- as_zplot(object,
        significance_level = z_request$data$significance_level,
        max_samples = z_request$max_samples,
        conditioning_depth = z_request$data$conditioning_depth,
        integration_control = z_request$data$integration_control)
    }
  } else if (!is.null(convergence_checks)) {
    object[["fit"]] <- .recheck_brma_fit(object)
  }

  object <- .brma_store_print_summary(object)

  return(object)
}


# Update study labels without touching the posterior fit.
.update_brma_slab <- function(object, slab) {

  outcome <- object[["data"]][["outcome"]]

  if (length(slab) != nrow(outcome)) {
    stop(
      "The 'slab' argument must have length ",
      nrow(outcome),
      " (same as the fitted data).",
      call. = FALSE
    )
  }

  object[["data"]][["outcome"]][["slab"]] <- as.character(slab)
  attr(object[["data"]], "slab")          <- TRUE

  return(object)
}


# Merge update-time autofit settings before validation.
.update_brma_autofit_input <- function(autofit_control, sample_extend) {

  if (is.null(autofit_control)) {
    autofit_control <- list()
  }
  if (!is.null(sample_extend)) {
    autofit_control[["sample_extend"]] <- sample_extend
  }

  return(autofit_control)
}


# Extend exactly one sample_extend chunk (sized by BayesTools from the check of
# the stored fit for "auto"), even when stored max_extend is larger.
.extend_brma_fit_once <- function(object, adapt) {

  if (is.null(object[["fit"]]) || length(object[["fit"]]) == 0L) {
    stop("'object' does not contain a fitted model to extend.", call. = FALSE)
  }

  stored_autofit_control <- object[["autofit_control"]]
  extend_autofit_control <- stored_autofit_control
  extend_autofit_control[["max_extend"]] <- 1
  extend_autofit_control <- BayesTools::JAGS_check_and_list_autofit_settings(
    autofit_control = extend_autofit_control
  )

  object[["autofit_control"]] <- extend_autofit_control
  object[["fit"]]             <- .fit(object, extend = TRUE, adapt = adapt)
  object[["autofit_control"]] <- stored_autofit_control
  .stop_fit_errors(object[["fit"]])
  object <- .bind_analysis(object, "fitted")

  return(object)
}


# Re-run convergence checks on the current posterior samples.
.recheck_brma_fit <- function(object) {

  fit <- object[["fit"]]

  if (is.null(fit) || length(fit) == 0L) {
    stop("'object' does not contain a fitted model to check.", call. = FALSE)
  }

  # BayesTools classifies parameters by the fit's coordinate roles.
  check_fit <- BayesTools::JAGS_check_convergence(
    fit                  = fit,
    max_Rhat             = object[["convergence_checks"]][["max_Rhat"]],
    min_ESS              = object[["convergence_checks"]][["min_ESS"]],
    max_error            = object[["convergence_checks"]][["max_error"]],
    max_SD_error         = object[["convergence_checks"]][["max_SD_error"]],
    check_indicators     = isTRUE(object[["convergence_checks"]][["check_indicators"]]),
    monitor              = object[["convergence_checks"]][["monitor"]],
    allow_not_assessable = isTRUE(object[["convergence_checks"]][["allow_not_assessable"]])
  )

  fit[["converged"]]     <- check_fit
  fit[["has_posterior"]] <- TRUE
  fit[["warnings"]]      <- c(attr(fit, "warnings"), attr(check_fit, "errors"))

  return(fit)
}


# Record which fit-dependent quantities need cache handling after extension.
.collect_brma_fit_cache <- function(object) {

  cached <- list(
    loo     = object[["loo"]],
    waic    = object[["waic"]],
    marglik = object[["marglik"]]
  )

  return(cached)
}


# Recompute or drop fit-dependent cached quantities after extension.
.refresh_brma_fit_cache <- function(object, cached, recompute) {

  cached_names <- .brma_cached_names(cached)

  if (length(cached_names) == 0L) {
    return(object)
  }

  object <- .drop_brma_fit_cache(object)

  if (recompute == "drop") {
    warning(
      "Dropping cached ",
      paste(cached_names, collapse = ", "),
      " because the fit was extended.",
      call. = FALSE
    )
    return(object)
  }

  object <- .recompute_brma_fit_cache(
    object = object,
    cached = cached
  )

  return(object)
}


# Names of cached fit-dependent quantities present in the original object.
.brma_cached_names <- function(cached) {

  cached_names <- character(0)

  if (!is.null(cached[["loo"]])) {
    cached_names <- c(cached_names, "loo")
  }
  if (!is.null(cached[["waic"]])) {
    cached_names <- c(cached_names, "waic")
  }
  if (!is.null(cached[["marglik"]])) {
    cached_names <- c(cached_names, "marglik")
  }

  return(cached_names)
}


# Remove cached fit-dependent quantities.
.drop_brma_fit_cache <- function(object) {

  object[["loo"]]     <- NULL
  object[["waic"]]    <- NULL
  object[["marglik"]] <- NULL

  return(object)
}


# Recompute the same cached quantities and units that existed before extension.
.recompute_brma_fit_cache <- function(object, cached) {

  loo_units <- .brma_cache_units(cached[["loo"]])
  for (unit in loo_units) {
    object <- add_loo(object, unit = unit)
  }

  waic_units <- .brma_cache_units(cached[["waic"]])
  for (unit in waic_units) {
    object <- add_waic(object, unit = unit)
  }

  if (!is.null(cached[["marglik"]]) && !inherits(object, "RoBMA")) {
    object <- add_marglik(object)
  }

  return(object)
}


# Extract cached LOO/WAIC unit names, accepting a single unnamed legacy cache.
.brma_cache_units <- function(cache) {

  if (is.null(cache)) {
    return(character(0))
  }

  units <- names(cache)
  if (is.null(units)) {
    if (length(cache) == 1L) {
      return("estimate")
    }
    stop("Cached LOO/WAIC objects must be named by unit.", call. = FALSE)
  }

  units <- units[nzchar(units)]

  return(units)
}
