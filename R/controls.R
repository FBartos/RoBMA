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
  thresholds <- set_convergence_checks(max_Rhat, min_ESS, max_error, max_SD_error,
                                       check_indicators, monitor)
  if (!is.list(max_time) || !.positive(max_time$time) || !is.character(max_time$unit) ||
      !max_time$unit %in% c("secs","mins","hours","days") ||
      !(identical(sample_extend, "auto") || .positive(sample_extend)) ||
      !(is.null(burnin_max_Rhat) || identical(burnin_max_Rhat, "auto") ||
        (.positive(burnin_max_Rhat) && burnin_max_Rhat >= 1))) {
    .invalid("Invalid extension settings.")
  }
  if (is.numeric(sample_extend) && (sample_extend != floor(sample_extend) ||
      sample_extend > .Machine$integer.max)) .invalid("Use a whole sample extension count.")
  counts <- c(restarts, max_extend, burnin_extend, burnin_max_extend)
  if (!is.numeric(counts) || length(counts) != 4L || any(!is.finite(counts)) ||
      any(counts != floor(counts) | counts < 0 | counts > .Machine$integer.max)) .invalid("Expected nonnegative integer extension counts.")
  c(thresholds, list(max_time = max_time, sample_extend = sample_extend, restarts = restarts,
                     max_extend = max_extend, burnin_max_Rhat = burnin_max_Rhat,
                     burnin_extend = burnin_extend, burnin_max_extend = burnin_max_extend))
}


.autofit_settings <- function(settings) {
  if (!is.list(settings) || (length(settings) && (is.null(names(settings)) || anyDuplicated(names(settings)) ||
      !all(names(settings) %in% c(names(formals(set_autofit_control)), "allow_not_assessable"))))) {
    .invalid("Supply named settings from set_autofit_control().")
  }
  if ("allow_not_assessable" %in% names(settings)) settings$allow_not_assessable <- NULL
  do.call(set_autofit_control, settings)
}

.time_exhausted <- function(start, controls) {
  as.numeric(difftime(Sys.time(), start, units = controls$max_time$unit)) >= controls$max_time$time
}

# Screen the most recent warm-up block. Failed blocks advance the chain,
# but can never leak into retained samples or evidence calculations.
.autofit_initial <- function(spec, controls, start) {
  settings <- spec$autofit_control
  target <- settings$burnin_max_Rhat
  if (identical(target, "auto")) target <- (17 * controls$chains + 9) / (10 * controls$chains)
  pilot <- !is.null(target) && controls$chains > 1L && controls$burnin >= 4L
  initial <- controls
  if (pilot) {
    initial$sample <- controls$burnin
    initial$burnin <- 0L
  }
  for (attempt in seq_len(max(1L, settings$restarts))) {
    fit <- tryCatch(do.call(bt_fit, c(list(model = spec$model), initial)),
                    bt_engine_backend_error = identity)
    if (!inherits(fit, "error")) break
    if (attempt >= settings$restarts || .time_exhausted(start, settings)) stop(fit)
    warning(paste("JAGS initialization failed. Retrying.", conditionMessage(fit)), call. = FALSE)
    if (!is.null(controls$seed)) initial$seed <- (as.double(controls$seed) + attempt) %% .Machine$integer.max
  }
  if (!pilot) return(fit)
  screen <- set_convergence_checks(max_Rhat = target, min_ESS = NULL,
                                   monitor = settings$monitor, allow_not_assessable = TRUE)
  advance <- function(n) bt_refit(fit, n, controls$adapt, cores = controls$cores, discard_previous = TRUE,
                                    worker_output=controls$worker_output, module_control=controls$module_control)
  for (i in seq_len(settings$burnin_max_extend + 1)) {
    failed <- suppressWarnings(.check_chains(.new_analysis(spec, fit)$analysis, screen))
    if (!length(failed)) break
    if (i > settings$burnin_max_extend || settings$burnin_extend < 4L || .time_exhausted(start, settings)) {
      warning(paste("Warm-up R-hat exceeded the threshold for", paste(names(failed), collapse = ", ")),
              call. = FALSE)
      break
    }
    fit <- advance(settings$burnin_extend)
  }
  advance(controls$sample)
}
