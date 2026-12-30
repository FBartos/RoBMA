set_selection_likelihood_control <- function(points_per_scramble = 512L, max_points_per_scramble = 8192L,
                                              scrambles = 8L, relative_tolerance = .005, seed = 1L) {
  counts <- c(points_per_scramble, max_points_per_scramble, scrambles)
  if (length(counts) != 3L || !is.numeric(counts) || any(!is.finite(counts)) ||
      any(counts != floor(counts) | counts < 1) || points_per_scramble > max_points_per_scramble ||
      scrambles < 2 || scrambles > 1024 || max_points_per_scramble > 1e7 ||
      !.positive(relative_tolerance) || !.positive(seed) || seed != floor(seed) ||
      seed > .Machine$integer.max) .invalid("Invalid integration controls.")
  list(points_per_scramble = points_per_scramble, max_points_per_scramble = max_points_per_scramble,
       scrambles = scrambles, relative_tolerance = relative_tolerance, seed = seed)
}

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
