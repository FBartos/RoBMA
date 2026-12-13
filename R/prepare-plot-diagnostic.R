# The BayesTools diagnostic payload already stores separate coordinate
# panels, batch midpoints, chain values and lag availability.
.prepare_plot_diagnostic <- function(object, ...) {
  args <- list(...)
  # Transformations run only during preparation. All other inputs are data.
  args[["transformations"]] <- NULL
  .prepared_plain(args)
  .diagnostic_plot(object, ..., plot_type = NULL)
}

.validate_plot_diagnostic <- function(payload) {
  # BayesTools validates each panel on creation and before rendering.
  if (!identical(payload[["version"]], 1L) || !is.list(payload[["panels"]]) ||
      !is.list(payload[["style"]])) {
    .prepared_plot_error("Invalid diagnostic plot data.")
  }
}

.draw_plot_diagnostic <- function(payload, plot_type, ...) {
  overrides <- .normalize_color_alias(list(...))
  if (any(names(overrides) %in% c("data", "plot_type"))) {
    .prepared_plot_error("Drawing accepts named diagnostic styles only.")
  }
  tryCatch(
    do.call(BayesTools::bt_draw_diagnostic, c(list(data = payload, plot_type = plot_type), overrides)),
    BayesTools_plot_condition = function(e) .prepared_plot_error(conditionMessage(e))
  )
}
