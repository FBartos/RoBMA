.prepare_plot_models <- function(object, parameter = NULL, component = "auto",
                                 predictor_view = "levels", component_view = "inclusion",
                                 group_labels = FALSE, labels = NULL, decreasing = TRUE,
                                 separator_probability, model_ticks = TRUE,
                                 col = NULL, col_bias = NULL, legend = FALSE,
                                 legend_position = "bottom") {

  BayesTools::check_bool(group_labels, "group_labels", allow_NA = FALSE)
  BayesTools::check_bool(decreasing, "decreasing", allow_NA = FALSE)
  BayesTools::check_bool(model_ticks, "model_ticks", allow_NA = FALSE)
  BayesTools::check_bool(legend, "legend", allow_NA = FALSE)
  BayesTools::check_char(legend_position, "legend_position",
    allow_values = c("bottom", "top", "left", "right"), allow_NA = FALSE)
  if (!is.null(col)) {
    .plot_models_check_named(col, "col")
    .plot_models_check_keys(col, c("positive", "negative", "included", "excluded"), "col")
  }
  part <- .plot_models_data(object, parameter, component, predictor_view, component_view,
                            group_labels, labels, col_bias, col["excluded"])
  probabilities <- sort(part[["probabilities"]], decreasing = decreasing, method = "radix")
  models <- data.frame(model = names(probabilities), probability = unname(probabilities))
  rows <- unique(part[["cells"]][c("row", "label", "group")])
  rownames(rows) <- NULL
  style <- list(group_labels = group_labels, model_ticks = model_ticks, col = col, legend = legend,
                legend_position = legend_position)
  if (!missing(separator_probability)) {
    BayesTools::check_real(separator_probability, "separator_probability", lower = 0, upper = 1, allow_NA = FALSE)
    style[["separator_probability"]] <- separator_probability
  }
  list(target = "occupied_joint_models", models = models, rows = rows,
       cells = part[["cells"]], colors = part[["colors"]], state_labels = part[["state_labels"]],
       decreasing = decreasing, style = style)
}

.validate_plot_models <- function(payload) {
  models <- payload[["models"]]
  rows <- payload[["rows"]]
  cells <- payload[["cells"]]
  decreasing <- payload[["decreasing"]]
  allowed <- c("group_labels", "model_ticks", "col", "legend", "legend_position", "separator_probability")
  if (!identical(names(payload), c("target", "models", "rows", "cells", "colors", "state_labels",
                                  "decreasing", "style")) ||
      !identical(payload[["target"]], "occupied_joint_models") ||
      !is.data.frame(models) || !identical(names(models), c("model", "probability")) ||
      !is.data.frame(rows) || !identical(names(rows), c("row", "label", "group")) ||
      !is.data.frame(cells) || !identical(names(cells), c("model", "row", "label", "group", "state")) ||
      !is.list(payload[["style"]]) || !all(allowed[1:5] %in% names(payload[["style"]])) ||
      any(!names(payload[["style"]]) %in% allowed) || anyDuplicated(names(payload[["style"]])) ||
      !is.logical(decreasing) || length(decreasing) != 1L || is.na(decreasing)) {
    .prepared_plot_error("Invalid model probability plot schema.")
  }
  p <- models[["probability"]]
  ids <- models[["model"]]
  if (!is.character(ids) || !length(ids) || anyNA(ids) || any(!nzchar(ids)) || anyDuplicated(ids) ||
      !is.numeric(p) || any(!is.finite(p)) || any(p <= 0) || abs(sum(p) - 1) > sqrt(.Machine$double.eps) ||
      is.unsorted(if (decreasing) -p else p)) {
    .prepared_plot_error("Invalid probabilities for occupied models.")
  }
  key <- match(cells$row, rows$row)
  states <- c("positive", "negative", "included", "excluded", names(payload[["colors"]]))
  if (!nrow(rows) || anyDuplicated(rows$row) || !all(vapply(rows, is.character, logical(1))) ||
      !all(vapply(cells, is.character, logical(1))) || anyNA(rows) || anyNA(cells) ||
      anyNA(key) || !identical(unique(cells$row), rows$row) ||
      nrow(cells) != as.double(nrow(models)) * nrow(rows) || anyDuplicated(cells[c("row", "model")]) ||
      any(!cells$model %in% ids) || any(!cells$state %in% states) ||
      any(cells$label != rows$label[key]) || any(cells$group != rows$group[key])) {
    .prepared_plot_error("Model plot cells must cover every model and displayed row exactly once.")
  }
}

.draw_plot_models <- function(payload, plot_type, ...) {
  style <- .prepared_styles(payload[["style"]], list(...),
    c("separator_probability", "model_ticks", "col", "legend", "legend_position"))
  if (!is.null(style[["col"]])) {
    .plot_models_check_named(style[["col"]], "col")
    .plot_models_check_keys(style[["col"]], c("positive", "negative", "included", "excluded"), "col")
  }
  style[["col"]] <- c(style[["col"]], payload[["colors"]])
  models <- payload[["models"]]
  do.call(BayesTools::plot_model_probabilities, c(list(
    model_probabilities = stats::setNames(models$probability, models$model),
    cells = payload[["cells"]], decreasing = payload[["decreasing"]],
    state_labels = payload[["state_labels"]], plot_type = plot_type
  ), style))
}
