.prepare_plot_forest <- function(object, ...) {
  data <- unclass(forest.brma(object, as_data = TRUE, ...))
  axis <- "identity"
  # A closed display transform may be restored by name. Do not retain user
  # functions or attempt to serialize their lexical environments.
  if (identical(data[["forest_args"]][["atransf"]], base::exp)) {
    axis <- "exp"
    data[["forest_args"]][["atransf"]] <- NULL
    data[["addpoly_args"]][["atransf"]] <- NULL
  }
  # The study confidence limits were resolved during preparation.
  data[["forest_args"]][["sei"]] <- NULL
  data[["forest_args"]][["ci.lb"]] <- data[["studies"]][["ci.lb"]]
  data[["forest_args"]][["ci.ub"]] <- data[["studies"]][["ci.ub"]]
  list(target = "forest", axis = axis, values = data)
}

.validate_plot_forest <- function(payload) {
  data <- payload[["values"]]
  studies <- data[["studies"]]
  args <- data[["forest_args"]]
  if (!identical(payload[["target"]], "forest") ||
      !(identical(payload[["axis"]], "identity") || identical(payload[["axis"]], "exp")) ||
      !is.data.frame(studies) || !nrow(studies) ||
      !all(c("yi", "ci.lb", "ci.ub", "slab") %in% names(studies)) ||
      !identical(args[["ci.lb"]], studies[["ci.lb"]]) ||
      !identical(args[["ci.ub"]], studies[["ci.ub"]]) ||
      !identical(as.numeric(args[["x"]]), as.numeric(studies[["yi"]])) ||
      !is.list(data[["addpoly_args"]]) || !is.logical(data[["plot_defaults"]][["addfit"]]) ||
      any(c("atransf", "transf") %in% c(names(args), names(data[["addpoly_args"]])))) {
    .prepared_plot_error("Invalid forest data or unsupported forest transformation.")
  }
}

.draw_plot_forest <- function(payload, plot_type, ...) {
  if (plot_type != "base") .prepared_plot_error("Forest plots require 'plot_type = \"base\"'.")
  values <- payload[["values"]]
  options <- .prepared_styles(list(), list(...), c("col", "pch", "cex", "lwd", "lty", "main", "fonts", "border"))
  if (payload[["axis"]] == "exp") values[["forest_args"]][["atransf"]] <- base::exp
  do.call(forest.metafor_forest.brma, c(list(x = values), options))
}
