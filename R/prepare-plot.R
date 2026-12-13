#' Prepare and redraw plot data
#'
#' @description Prepare a plot without drawing it, then render the saved values
#' with `draw_plot()` in a new R session without the original fitted model.
#' @param object A RoBMA analysis, its marginal means result or a standalone prior.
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
#'
#'   For `"prior"`, an analysis is optional. Supply a numeric scalar prior,
#'   a point mass, a scalar mixture (including spike-and-slab), or a
#'   `prior_linear_density` from BayesTools. The plot uses the declared units
#'   and component probabilities. Use `par_name` for a text label and
#'   `n_points` for the grid size. A standalone prior accepts the named
#'   transformations `"exp"`, `"tanh"` and `"lin"`. For `"lin"`, specify
#'   `transformation_arguments = list(a = 0, b = 1)` for `a + b*x` with
#'   nonzero slope. To select a grid window, supply `prior_range` in displayed
#'   units or `xlim` in source units. Set `transformation_settings` explicitly
#'   to `TRUE` for displayed units or `FALSE` for source units. The window
#'   leaves point probabilities unchanged. Supply graphical styles at drawing.
#'   Priors requiring a fitted design, unresolved expressions, specialized
#'   selection plots and custom transformation callbacks are unavailable
#'   for standalone preparation (`RoBMA_detached_density_unavailable`).
#'   Use `plot_prior()` for specialized live plots.
#' @examples
#' p <- prepare_plot(prior("normal", list(0, 1)), "prior", par_name = "Effect")
#' draw_plot(p, col = "navy")
#' \dontrun{
#' fit <- RoBMA(yi = d, sei = se, data = Bem2011, measure = "SMD", seed = 1)
#' p <- prepare_plot(fit, "models", parameter = "bias", component_view = "type")
#' draw_plot(p, plot_type = "ggplot", legend = TRUE)
#' }
#' @md
#' @export
prepare_plot <- function(object, kind, ...) {

  family <- .plot_family(kind)
  standalone <- inherits(object, c("prior", "prior_linear_density"))
  if (standalone && kind != "prior") .prepared_plot_error("Use 'prior' for a standalone prior.")
  stamp <- .require_analysis(object)
  if (kind == "prior" && !standalone && !inherits(object, "brma")) {
    .density_target_unavailable("Supply a scalar prior, a prior_linear_density or an analysis with priors.")
  }
  if (any(c("plot_type", "as_data") %in% names(list(...)))) {
    .prepared_plot_error("Choose 'plot_type' when drawing and omit 'as_data' when preparing.")
  }
  payload <- family$prepare(object, ...)
  result <- structure(list(version = 1L, kind = kind, source = stamp[["source"]], payload = payload), class = "RoBMA_plot_data")
  .validate_prepared_plot(result)
  result
}

#' @rdname prepare_plot
#' @md
#' @param data A plot prepared by [prepare_plot()].
#' @param plot_type `"base"` or `"ggplot"`.
#' @export
draw_plot <- function(data, plot_type = "base", ...) {

  family <- .validate_prepared_plot(data)
  BayesTools::check_char(plot_type, "plot_type", allow_values = c("base", "ggplot"), allow_NA = FALSE)
  payload <- data[["payload"]]
  # Only the stored payload crosses sessions. Live graphics arguments can
  # include plotmath labels, which are validated by the chosen renderer.
  family$draw(payload, plot_type, ...)
}

.prepared_plot_error <- function(message) {
  stop(errorCondition(message, class = "RoBMA_plot_data_error", call = NULL))
}

# A family declares its preparer, validator and renderer together. The
# functions stay in the package. Only their checked result is serialized.
.plot_family <- function(kind) {
  if (!is.character(kind) || length(kind) != 1L || is.na(kind) || !nzchar(kind)) {
    .prepared_plot_error("Supply one plot kind.")
  }
  family <- function(prepare, validate, draw) {
    list(prepare = prepare, validate = validate, draw = draw)
  }
  switch(kind,
    models = family(.prepare_plot_models, .validate_plot_models, .draw_plot_models),
    posterior = family(.prepare_plot_posterior, .validate_plot_posterior, .draw_plot_posterior),
    prior = family(function(object, ...) {
      if (inherits(object, c("prior", "prior_linear_density"))) {
        .prepare_standalone_prior(object, ...)
      } else {
        .prepare_plot_prior(object, ...)
      }
    }, .validate_plot_prior, .draw_plot_prior),
    diagnostic = family(.prepare_plot_diagnostic, .validate_plot_diagnostic, .draw_plot_diagnostic),
    weightfunction = family(.weightfunction_plot_data,
      function(payload) .validate_plot_bias(payload, kind), .draw_plot_bias),
    pet_peese = family(.pet_peese_plot_data,
      function(payload) .validate_plot_bias(payload, kind), .draw_plot_bias),
    zplot = family(.prepare_plot_zplot, .validate_plot_zplot, .draw_plot_zplot),
    marginal_means = family(.prepare_plot_marginal_means, .validate_plot_marginal_means,
                            .draw_plot_marginal_means),
    forest = family(.prepare_plot_forest, .validate_plot_forest, .draw_plot_forest),
    qqnorm = , radial = , funnel = , bfunnel = ,
    regplot = family(function(object, ...) .prepare_plot_points(object, kind, list(...)),
      function(payload) .validate_plot_points(payload, kind),
      function(payload, plot_type, ...) .draw_plot_points(payload, kind, plot_type, list(...))),
    .prepared_plot_error("Unknown plot kind.")
  )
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
  family <- .plot_family(kind)
  payload <- data[["payload"]]
  if (!is.list(payload) || !length(payload) || anyDuplicated(names(payload))) {
    .prepared_plot_error("Invalid prepared plot payload.")
  }
  family$validate(payload)
  invisible(family)
}

.prepared_styles <- function(style, overrides, allowed) {
  if (length(overrides) && (is.null(names(overrides)) || anyDuplicated(names(overrides)) ||
                            any(!names(overrides) %in% allowed))) {
    .prepared_plot_error("Drawing accepts named style options only. Prepare a new plot to change its target.")
  }
  if (length(overrides)) style[names(overrides)] <- overrides
  style
}
