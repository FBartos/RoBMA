#' Prepare and redraw plot data
#'
#' @description Prepare a plot without drawing it, then render the saved values
#' with `draw_plot()` in a new R session without the original fitted model.
#' @param object A RoBMA analysis or its marginal means result.
#' @param kind One of `"models"`, `"posterior"`, `"prior"`, `"qqnorm"`,
#'   `"radial"`, `"funnel"`, `"bfunnel"`, `"regplot"`, `"forest"`,
#'   `"zplot"`, `"diagnostic"`, `"weightfunction"`, `"pet_peese"` or `"marginal_means"`.
#' @param ... During preparation, arguments of the corresponding plot method,
#'   excluding `as_data` and `plot_type`. During drawing, named style overrides.
#' @return `prepare_plot()` returns a versioned `RoBMA_plot_data` list.
#'   `draw_plot()` returns the backend's usual plot or invisible result.
#' @details Use `saveRDS()` and `readRDS()` to transfer the result. All
#'   statistical choices, including the deterministic Q-Q envelope, belong to
#'   preparation. Models retain the full joint probabilities when rows are hidden.
#'   The forest plot uses metafor's base graphics. The portable forest adapter
#'   accepts `atransf = exp` but refuses arbitrary callbacks. Use plain text
#'   for custom axis labels. For `"zplot"`, use the arguments of [zplot.brma()]
#'   or supply an [as_zplot.brma()] result to reuse its target. Set
#'   `plot_fit = FALSE` to prepare just the histogram and thresholds.
#'   For `"diagnostic"`, select `type = "trace"`, `"density"` or
#'   `"autocorrelation"`. Indicator traces accept the `statistic` and
#'   `batch_size` arguments of [plot_diagnostic()]. Use plain text for title
#'   overrides. A point prior has no diagnostic panels and drawing returns
#'   `NULL`. The two publication bias views use [plot_weightfunction()] and
#'   [plot_pet_peese()] arguments. Prepare a `"marginal_means"` plot from a
#'   [marginal_means()] result.
#'   Density diagnostics can produce a `RoBMA_density_plot_warning`, which
#'   inherits from `RoBMA_density_warning`. A live drawing call may supply
#'   plotmath labels. Store plain values in the prepared result.
#' @examples
#' \dontrun{
#' fit <- RoBMA(yi = d, sei = se, data = Bem2011, measure = "SMD", seed = 1)
#' p <- prepare_plot(fit, "models", parameter = "bias", component_view = "type")
#' draw_plot(p, plot_type = "ggplot", legend = TRUE)
#' }
#' @md
#' @export
prepare_plot <- function(object, kind, ...) {

  .prepared_kind(kind)
  stamp <- .require_analysis(object)
  if (any(c("plot_type", "as_data") %in% names(list(...)))) {
    .prepared_plot_error("Choose 'plot_type' when drawing and omit 'as_data' when preparing.")
  }
  payload <- switch(kind,
    models    = .prepare_plot_models(object, ...),
    posterior = .prepare_plot_posterior(object, ...),
    prior     = .prepare_plot_prior(object, ...),
    diagnostic = .prepare_plot_diagnostic(object, ...),
    weightfunction = ,
    pet_peese = .prepare_plot_bias(object, kind, ...),
    zplot     = .prepare_plot_zplot(object, ...),
    marginal_means = .prepare_plot_marginal_means(object, ...),
    forest    = .prepare_plot_forest(object, ...),
    .prepare_plot_points(object, kind, list(...))
  )
  result <- structure(list(version = 1L, kind = kind, source = stamp[["source"]], payload = payload), class = "RoBMA_plot_data")
  .validate_prepared_plot(result)
  result
}

#' @rdname prepare_plot
#' @param data A plot prepared by [prepare_plot()].
#' @param plot_type `"base"` or `"ggplot"`.
#' @export
draw_plot <- function(data, plot_type = "base", ...) {

  .validate_prepared_plot(data)
  BayesTools::check_char(plot_type, "plot_type", allow_values = c("base", "ggplot"), allow_NA = FALSE)
  payload <- data[["payload"]]
  # Only the stored payload crosses sessions. Live graphics arguments can
  # include plotmath labels, which are validated by the chosen renderer.
  switch(data[["kind"]],
    models    = .draw_plot_models(payload, plot_type, ...),
    posterior = .draw_plot_posterior(payload, plot_type, ...),
    prior     = .draw_plot_prior(payload, plot_type, ...),
    diagnostic = .draw_plot_diagnostic(payload, plot_type, ...),
    weightfunction = ,
    pet_peese = .draw_plot_bias(payload, plot_type, ...),
    zplot     = .draw_plot_zplot(payload, plot_type, ...),
    marginal_means = .draw_plot_marginal_means(payload, plot_type, ...),
    forest    = .draw_plot_forest(payload, plot_type, ...),
    .draw_plot_points(payload, data[["kind"]], plot_type, list(...))
  )
}

.prepared_plot_error <- function(message) {
  stop(errorCondition(message, class = "RoBMA_plot_data_error", call = NULL))
}

.prepared_kind <- function(kind) {
  kinds <- c("models", "posterior", "prior", "qqnorm", "radial", "funnel", "bfunnel", "regplot", "forest",
             "zplot", "diagnostic", "weightfunction", "pet_peese", "marginal_means")
  if (!is.character(kind) || length(kind) != 1L || !kind %in% kinds) {
    .prepared_plot_error("Unknown plot kind.")
  }
}

# Check attributes too. A column can retain a closure even when its values are numeric.
.prepared_plain <- function(x) {
  if (is.null(x)) return(invisible(NULL))
  cls <- attr(x, "class", exact = TRUE)
  if (!typeof(x) %in% c("double", "integer", "character", "logical", "list") ||
      (!is.null(cls) && !identical(cls, "data.frame") && !identical(cls, "factor") &&
       !identical(cls, c("ordered", "factor")))) {
    .prepared_plot_error("Prepared plots require plain data. Functions, expressions and fitted objects cannot be stored.")
  }
  if (is.list(x)) for (value in x) .prepared_plain(value)
  for (value in attributes(x)) .prepared_plain(value)
  invisible(NULL)
}

.validate_prepared_plot <- function(data) {
  if (!identical(attr(data, "class", exact = TRUE), "RoBMA_plot_data") ||
      typeof(data) != "list" || !identical(names(data), c("version", "kind", "source", "payload")) ||
      !identical(data[["version"]], 1L)) {
    .prepared_plot_error("Unsupported plot data. Prepare the plot again with this version of RoBMA.")
  }
  .prepared_plain(unclass(data))
  id <- data[["source"]]
  if (!is.null(id) && (!is.character(id) || length(id) != 1L || is.na(id) || !nzchar(id))) {
    .prepared_plot_error("Invalid plot source identifier.")
  }
  kind <- data[["kind"]]
  .prepared_kind(kind)
  payload <- data[["payload"]]
  if (!is.list(payload) || !length(payload) || anyDuplicated(names(payload))) {
    .prepared_plot_error("Invalid prepared plot payload.")
  }
  switch(kind,
    models    = .validate_plot_models(payload),
    posterior = .validate_plot_posterior(payload),
    prior     = .validate_plot_prior(payload),
    diagnostic = .validate_plot_diagnostic(payload),
    weightfunction = ,
    pet_peese = .validate_plot_bias(payload, kind),
    zplot     = .validate_plot_zplot(payload),
    marginal_means = .validate_plot_marginal_means(payload),
    forest    = .validate_plot_forest(payload),
    .validate_plot_points(payload, kind)
  )
  invisible(NULL)
}

.prepared_styles <- function(style, overrides, allowed) {
  if (length(overrides) && (is.null(names(overrides)) || anyDuplicated(names(overrides)) ||
                            any(!names(overrides) %in% allowed))) {
    .prepared_plot_error("Drawing accepts named style options only. Prepare a new plot to change its target.")
  }
  if (length(overrides)) style[names(overrides)] <- overrides
  style
}
