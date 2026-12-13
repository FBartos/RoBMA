# Live calls and prepare_plot() resolve the same statistical request. The
# plot type is a rendering choice. Only numeric results cross the boundary.
.weightfunction_plot_data <- function(x, rescale_p_values = TRUE, prior = FALSE,
                                      show_data = TRUE, dots_data = NULL, dots_prior = NULL,
                                      ..., par_name = NULL) {

  BayesTools::check_bool(show_data, "show_data", allow_NA = FALSE)
  BayesTools::check_list(dots_data, "dots_data", allow_NULL = TRUE)
  if (!.is_weightfunction(x)) {
    stop("'plot_weightfunction' is available only for models with a weightfunction component.", call. = FALSE)
  }
  dots <- .set_dots_plot(...)
  if (!is.null(dots[["transformation"]]) || !is.null(dots[["transformation_arguments"]]) ||
      isTRUE(dots[["transformation_settings"]])) {
    .prepared_plot_error("A weightfunction uses the declared p-value and weight scales.")
  }
  # The public rescale_p_values argument controls the axis. Keep the
  # renderer argument out of styles even when forwarded via ellipsis.
  dots[c("transformation", "transformation_arguments", "transformation_settings", "rescale_x")] <- NULL
  result <- BayesTools::bt_bias_plot_data(
    x[["fit"]], "weightfunction", prior = prior, rescale_x = rescale_p_values,
    data_p = if (show_data) .weightfunction_observed_p_values(x)
  )
  result$curves["par_name"] <- list(par_name)
  result$curves$dots_data <- if (is.null(dots_data)) list() else dots_data
  result$curves$dots_prior <- .set_dots_prior(dots_prior)
  result$curves$style <- dots
  result
}

.pet_peese_plot_data <- function(x, show_data = TRUE, prior = FALSE, dots_prior = NULL,
                                 ..., par_name = NULL, transformation = NULL,
                                 transformation_arguments = NULL, transformation_settings = FALSE) {

  BayesTools::check_bool(show_data, "show_data", allow_NA = FALSE)
  if (!(.is_PET(x) || .is_PEESE(x))) {
    stop("'plot_pet_peese' is available only for models with a PET or PEESE component.", call. = FALSE)
  }
  if (.is_mods(x)) {
    stop("'plot_pet_peese' is not available for models with moderators.", call. = FALSE)
  }
  location <- .check_and_select_plot_parameter(
    parameter = "mu", parameter_mods = NULL, parameter_scale = NULL, object = x
  )[["parameter"]]
  dots <- .set_dots_plot(...)
  result <- BayesTools::bt_bias_plot_data(
    x[["fit"]], "pet_peese", prior = prior, location = location,
    effect_direction = .effect_direction(x),
    xlim = if (is.null(dots$xlim)) c(0, 1) else dots$xlim,
    transformation = transformation, transformation_arguments = transformation_arguments,
    transformation_settings = transformation_settings,
    studies = if (show_data || is.null(dots$ylim)) {
      data.frame(yi = .outcome_data_yi(x), sei = .outcome_data_sei(x))
    }
  )
  # Calculate limits in displayed units, even if the caller hides the points.
  if (is.null(dots$ylim)) {
    dots$ylim <- range(pretty(c(0, result$studies$yi)))
  }
  if (!show_data) result["studies"] <- list(NULL)
  result$curves["par_name"] <- list(par_name)
  result$curves$dots_prior <- .set_dots_prior(dots_prior)
  result$curves$style <- dots
  result
}

.pet_peese_points <- function(plot, plot_type, data_outcome, dots) {

  # include data
  if (!is.null(data_outcome)) {
    data_dots <- .plot_point_style_defaults(dots)

    if (plot_type == "ggplot") {
      plot <- plot + ggplot2::geom_point(
        ggplot2::aes(
          x  = data_outcome$sei,
          y  = data_outcome$yi),
        size   = data_dots[["size"]],
        shape  = data_dots[["pch"]],
        colour = data_dots[["col"]],
        fill   = data_dots[["bg"]]
      )
    } else if (plot_type == "base") {
      graphics::points(
        data_outcome$sei, data_outcome$yi,
        cex = data_dots[["cex"]],
        pch = data_dots[["pch"]],
        col = data_dots[["col"]],
        bg  = data_dots[["bg"]]
      )
    }
  }

  # return the plots
  if (plot_type == "base") {
    return(invisible(plot))
  } else if (plot_type == "ggplot") {
    return(plot)
  }
}


.draw_plot_bias <- function(payload, plot_type, ...) {

  curves <- payload$curves
  overrides <- .normalize_color_alias(list(...))
  style <- .prepared_styles(curves$style, overrides, .plot_dots_allowed())
  if (!is.null(style$par_name)) curves$par_name <- style$par_name
  style$par_name <- NULL
  # Forward live plotmath labels as values, outside portable data validation.
  live <- vapply(style, function(value) is.language(value) || is.expression(value), logical(1))
  curves$style <- style[!live]
  labels <- style[live]
  if (is.language(curves$par_name) || is.expression(curves$par_name)) {
    labels$par_name <- curves$par_name
    curves["par_name"] <- list(NULL)
  }
  plot <- do.call(BayesTools::draw_bias_plot,
                  c(list(data = curves, plot_type = plot_type), labels), quote = TRUE)
  .pet_peese_points(plot, plot_type, payload$studies, style)
}


.validate_plot_bias <- function(payload, kind) {

  curves <- payload$curves
  if (!identical(names(payload), c("curves", "studies")) || !is.list(curves) ||
      !identical(curves$kind, kind)) {
    .prepared_plot_error("Invalid prepared publication bias plot.")
  }
  tryCatch(BayesTools::validate_bias_plot_data(curves),
           BayesTools_plot_condition = function(e) .prepared_plot_error(conditionMessage(e)))
  if (!is.null(payload$studies) &&
      (kind != "pet_peese" || !is.data.frame(payload$studies) ||
       !identical(names(payload$studies), c("yi", "sei")) ||
       !all(vapply(payload$studies, function(x) is.numeric(x) && is.null(dim(x)) &&
         all(is.finite(x)), logical(1))) || any(payload$studies$sei < 0))) {
    .prepared_plot_error("Invalid PET-PEESE study points.")
  }
}
