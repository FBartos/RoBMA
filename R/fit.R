# Only the compiler knows JAGS identifiers. All downstream operations use
# design coordinates and branch metadata in the fitted record.
.compile <- function(spec) {
  bias <- .bias_code(spec$bias)
  obs <- .observation_code(spec$bias, spec$y, spec$se)
  data <- c(list(se = spec$se), bias$data, obs$data)
  program <- c(bias$code, "for(i in 1:N){ prec[i] <- 1 / (se[i]^2 + tau^2) }", obs$code)
  BayesTools::bt_regression(spec$design, program, data, spec$priors, spec$nulls, bias$monitor)
}

.new_analysis <- function(spec, fit, results = list()) {
  draws <- as.matrix(fit$population)
  info <- bt_sample_info(fit$population)
  events <- fit$events
  if (!is.null(spec$bias)) {
    branch <- draws[, "bias_indicator"]
    if (!all(branch %in% seq_along(spec$bias$kind))) .invalid("Invalid fitted bias indicator.")
    events <- cbind(events, bias = spec$bias$alternative[branch])
  }
  record <- bt_record("analysis_record", c(spec, list(fit = fit, draws = draws, events = events,
    source = fit$source, chain = info$chain, iteration = info$iteration, results = results)))
  classes <- unique(c(if (spec$kind == "BMA") "BMA.norm" else if (spec$kind == "brma") "brma.norm" else spec$kind,
                      if (spec$averaged) "RoBMA", "brma"))
  out <- bt_record(classes[1L], list(schema = 1L, analysis = record))
  class(out) <- classes
  out
}

.analysis <- function(object) {
  if (!is.environment(object) || !environmentIsLocked(object) || !identical(object$schema, 1L) ||
      !inherits(object$analysis, "analysis_record") || !environmentIsLocked(object$analysis) ||
      is.null(object$analysis$layout) ||
      !identical(object$analysis$source, object$analysis$fit$source)) {
    stop(errorCondition("Refit this analysis with the matched BayesTools and RoBMA builds.",
                        class = "RoBMA_refit_required", call = NULL))
  }
  object$analysis
}

.fit_request <- function(kind, call, env) {
  spec <- .resolve(kind, call, env)
  model <- .compile(spec)
  spec$layout <- .draw_layout(spec$design, spec$has_mods, model)
  fit <- do.call(bt_fit, c(list(model = model), spec$controls))
  object <- .new_analysis(spec, fit)
  .check_chains(.analysis(object), spec$checks)
  object
}

.spec <- function(record) {
  keys <- c("y","se","measure","slab","design","group","priors","nulls","bias",
            "kind","averaged","has_mods","checks","controls","layout")
  mget(keys, envir = record, inherits = FALSE)
}

.with_result <- function(object, name, value) {
  a <- .analysis(object)
  results <- a$results
  results[[name]] <- value
  .new_analysis(.spec(a), a$fit, results)
}

update.brma <- function(object, formula. = NULL, ..., sample_extend = NULL, adapt = NULL,
                        slab = NULL, autofit_control = NULL, convergence_checks = NULL,
                        recompute = c("all", "drop"), parallel = NULL, cores = NULL,
                        silent = NULL, evaluate = TRUE) {
  a <- .analysis(object)
  .no_dots(...)
  recompute <- match.arg(recompute)
  if (!is.null(formula.) || !is.null(autofit_control) || !is.null(slab) ||
      isTRUE(parallel) || !isTRUE(evaluate)) .unsupported("Changing the fitted model in update()")
  if (is.null(sample_extend)) .invalid("Specify sample_extend.")
  next_fit <- bt_refit(a$fit, sample_extend, if (is.null(adapt)) 0L else adapt)
  spec <- .spec(a)
  if (!is.null(convergence_checks)) spec$checks <- convergence_checks
  fresh <- .new_analysis(spec, next_fit)
  .check_chains(.analysis(fresh), spec$checks)
  if (recompute == "all") {
    if (!is.null(a$results[["logml"]])) fresh <- add_marglik(fresh)
    if (!is.null(a$results[["loo"]])) fresh <- add_loo(fresh)
  }
  fresh
}

plot_models <- function(x, ...) UseMethod("plot_models")
plot_diagnostic <- function(x, ...) UseMethod("plot_diagnostic")
