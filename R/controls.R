#' @title Control numerical integration of selection likelihoods
#'
#' @description Set the integration budgets and acceptance tolerance for product
#' and best-p-value selection. Grouped selection uses the same controls for
#' fitting and subsequent likelihood evaluation.
#'
#' @details The point budget limits numerical refinement. Increasing it allows
#' more work on difficult blocks. The tolerance controls numerical diagnostics
#' and does not guarantee a bound on the error. An unresolved block raises an
#' error.
#'
#' Pass the list as `selection_control` when fitting, or as `integration_control`
#' when evaluating [as_zplot()] or [selection_sensitivity_diagnostics()].
#'
#' For a dense normalizer, each scramble uses a shifted Halton sequence.
#' Refinement doubles the count up to the maximum, reusing earlier points. The
#' method checks 2.36 times the relative standard error across scrambles and,
#' when available, the relative change from the preceding estimate. Increase
#' `max_points_per_scramble` if the dense calculation exhausts its budget.
#' Changing the budget leaves the publication rule and conditioning choices
#' intact.
#'
#' @param points_per_scramble Positive integer giving the initial number of
#' points per scramble.
#'
#' @param max_points_per_scramble Integer upper limit per scramble, at least the
#' initial count and at most ten million.
#'
#' @param scrambles Number of randomized replicates, an integer from 2 to 1024.
#'
#' @param relative_tolerance Positive relative error tolerance, at most .005.
#'
#' @param seed Positive integer seed for integration, at most
#' `.Machine$integer.max`.
#'
#' @return A named list of integration settings.
#'
#' @seealso [selection_model()], [bselmodel.mv()]
set_selection_likelihood_control <- function(points_per_scramble = 512L, max_points_per_scramble = 8192L,
                                              scrambles = 8L, relative_tolerance = .005, seed = 1L) {
  counts <- c(points_per_scramble, max_points_per_scramble, scrambles)
  if (length(counts) != 3L || !is.numeric(counts) || any(!is.finite(counts)) ||
      any(counts != floor(counts) | counts < 1) || points_per_scramble > max_points_per_scramble ||
      scrambles < 2 || scrambles > 1024 || max_points_per_scramble > 1e7 ||
      !.positive(relative_tolerance) || !.positive(seed) || seed != floor(seed) ||
      seed > .Machine$integer.max) .invalid("Invalid integration controls.")
  if (relative_tolerance > .005) .invalid("Use a 'relative_tolerance' of at most .005, the default. A looser one can change the estimates.")
  list(points_per_scramble = points_per_scramble, max_points_per_scramble = max_points_per_scramble,
       scrambles = scrambles, relative_tolerance = relative_tolerance, seed = seed)
}

#' @name RoBMA_control
#' @title Control automatic MCMC fitting
#'
#' @description Set criteria for extending chains and limits on warm-up, sampling
#' time, retries and extensions. Supply the result as `autofit_control` with
#' `autofit = TRUE`.
#'
#' @details With `sample_extend = "auto"`, the largest diagnostic shortfall
#' determines the requested increase. The growth factor for effective sample
#' size is the target divided by the observed value. For either Monte Carlo
#' error it is the squared ratio of the observed error to its limit. A failed
#' R-hat check or an unavailable required diagnostic requests at least the
#' current number of draws again. The increase includes a 10 percent margin,
#' rounded up to hundreds and capped at twice the retained chain length rounded
#' down to hundreds. A minimum of 1000 draws takes precedence over that cap.
#'
#' With `autofit = TRUE`, a non-null `burnin_max_Rhat`, at least two chains and
#' at least four burn-in draws, the first screen uses the entire requested
#' burn-in. A later screen uses just the most recent additional warm-up block.
#' With `autofit = FALSE` the fit skips this screen. Each screened block is
#' discarded. Sampling continues from its terminal state with the requested
#' adaptation count. If screening still fails at the limit, a warning precedes
#' sampling. Use [set_convergence_checks()] for the checks on the returned fit.
#'
#' The time limit includes adaptation and burn-in. A block that has started can
#' finish after the limit. The automatic extension size uses the diagnostics and
#' chain length without estimating how many draws fit into the time left. Set
#' `sample_extend` to a positive integer to use fixed blocks. The warm-up check
#' uses R-hat alone and does not request indicator checks. It compares
#' the chains as supplied, without splitting each chain into halves.
#' A similar drift in every chain can therefore escape this check.
#'
#' @param max_Rhat Maximum R-hat. Use `NULL` to omit a convergence threshold.
#'
#' @param min_ESS Minimum effective sample size.
#'
#' @param max_error Maximum Monte Carlo standard error, in parameter units. For
#' PEESE the slope can have a much larger scale than the other parameters.
#'
#' @param max_SD_error Maximum Monte Carlo error as a fraction of the posterior
#' standard deviation.
#'
#' @param max_time Elapsed time limit for the initial fit and extensions, checked
#' between blocks. Supply `NULL` for no time limit or a list with `time` and
#' `unit` (`"secs"`, `"mins"`, `"hours"`, `"days"`, `"weeks"` or `"years"`).
#'
#' @param sample_extend Additional draws per chain or `"auto"` to use the
#' convergence diagnostics.
#'
#' @param restarts Maximum retries after a failed initialization.
#'
#' @param max_extend Maximum number of sampling extensions.
#'
#' @param check_indicators Include component indicators in post-warm-up
#' convergence checks, even with a narrower `monitor` selection.
#'
#' @param monitor Character vector of parameter or group names. A base name
#' selects its indexed elements. The name `mu` also selects `mu_intercept`. The
#' default checks eligible coordinates, excluding latent effects, auxiliary
#' random monitors and parameters fixed in every branch. The monitor selection
#' applies to warm-up and sampling. A missing R-hat alone does not trigger a
#' warm-up extension. Indicator checks add the gate indicators and state
#' indicators for scalar mixtures and competing publication mechanisms.
#'
#' @param burnin_max_Rhat Warm-up R-hat threshold. Use a number, `"auto"` for
#' `1.7 + 0.9 / chains`, or `NULL` to disable screening.
#'
#' @param burnin_extend Draws per additional warm-up block. Values below four
#' prevent additional blocks.
#'
#' @param burnin_max_extend Maximum additional warm-up blocks.
#'
#' @return A named list of fitting controls.
#'
#' @seealso [brma()], [RoBMA()]
#'
#' @examples
#' # Set custom autofit control with shorter time limit
#' autofit_ctrl <- set_autofit_control(
#'   max_time = list(time = 30, unit = "mins"),
#'   sample_extend = 2000
#' )
#'
#' # Set custom convergence checks with stricter criteria
#' conv_checks <- set_convergence_checks(
#'   max_Rhat = 1.01,
#'   min_ESS = 1000
#' )
#'
#' \dontrun{
#' if (requireNamespace("metadat", quietly = TRUE)) {
#'   data(dat.lehmann2018, package = "metadat")
#'
#'   fit <- RoBMA(
#'     yi                 = yi,
#'     vi                 = vi,
#'     data               = dat.lehmann2018,
#'     measure            = "SMD",
#'     autofit            = TRUE,
#'     autofit_control    = autofit_ctrl,
#'     convergence_checks = conv_checks
#'   )
#' }
#' }
#' @rdname RoBMA_control
set_autofit_control <- function(max_Rhat = 1.05, min_ESS = 500, max_error = NULL, max_SD_error = NULL,
                                max_time = list(time = 60, unit = "mins"), sample_extend = "auto",
                                restarts = 10, max_extend = 10, check_indicators = FALSE, monitor = NULL,
                                burnin_max_Rhat = "auto", burnin_extend = 500, burnin_max_extend = 10) {
  c(.limits(BayesTools::bt_autofit_control(max_Rhat, min_ESS, max_error, max_SD_error, max_time, sample_extend,
                                           restarts, max_extend, burnin_max_Rhat, burnin_extend, burnin_max_extend)),
    list(check_indicators = .flag(check_indicators, "check_indicators"), monitor = monitor))
}

.autofit_settings <- function(settings) {
  if (!is.list(settings) || (length(settings) && (is.null(names(settings)) || anyDuplicated(names(settings)) ||
      !all(names(settings) %in% c(names(formals(set_autofit_control)), "allow_not_assessable"))))) {
    .invalid("Supply named settings from set_autofit_control().")
  }
  if ("allow_not_assessable" %in% names(settings)) settings$allow_not_assessable <- NULL
  do.call(set_autofit_control, settings)
}

# The assessment of bt_autofit() for the fits of one specification
.fit_assessment <- function(spec) {
  function(fit, checks, required) {
    checks$monitor <- spec$autofit_control$monitor
    .assess_chains(.new_analysis(spec, fit)$analysis, checks, required)
  }
}
