set_selection_likelihood_control <- function(points_per_scramble = 512L, max_points_per_scramble = 8192L,
                                              scrambles = 8L, relative_tolerance = .005, seed = 1L) {
  counts <- c(points_per_scramble, max_points_per_scramble, scrambles)
  if (length(counts) != 3L || !is.numeric(counts) || any(!is.finite(counts)) ||
      any(counts != floor(counts) | counts < 1) || points_per_scramble > max_points_per_scramble ||
      !.positive(relative_tolerance) || !.positive(seed)) .invalid("Invalid integration controls.")
  list(points_per_scramble = points_per_scramble, max_points_per_scramble = max_points_per_scramble,
       scrambles = scrambles, relative_tolerance = relative_tolerance, seed = seed)
}

set_autofit_control <- function(max_Rhat = 1.05, min_ESS = 500, max_error = NULL, max_SD_error = NULL,
                                max_time = list(time = 60, unit = "mins"), sample_extend = "auto",
                                restarts = 10, max_extend = 10, check_indicators = FALSE, monitor = NULL,
                                burnin_max_Rhat = "auto", burnin_extend = 500, burnin_max_extend = 10) {
  thresholds <- set_convergence_checks(max_Rhat, min_ESS, max_error, max_SD_error,
                                       check_indicators, monitor)
  if (!is.list(max_time) || !.positive(max_time$time) || !is.character(max_time$unit) ||
      !max_time$unit %in% c("secs","mins","hours","days") ||
      !(identical(sample_extend, "auto") || .positive(sample_extend)) ||
      !(identical(burnin_max_Rhat, "auto") || .positive(burnin_max_Rhat))) {
    .invalid("Invalid extension settings.")
  }
  counts <- c(restarts, max_extend, burnin_extend, burnin_max_extend)
  if (!is.numeric(counts) || length(counts) != 4L || any(!is.finite(counts)) ||
      any(counts != floor(counts) | counts < 0)) .invalid("Expected nonnegative integer extension counts.")
  c(thresholds, list(max_time = max_time, sample_extend = sample_extend, restarts = restarts,
                     max_extend = max_extend, burnin_max_Rhat = burnin_max_Rhat,
                     burnin_extend = burnin_extend, burnin_max_extend = burnin_max_extend))
}
