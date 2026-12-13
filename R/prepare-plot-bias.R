.weightfunction_plot_args <- function(x, rescale_p_values = TRUE, prior = FALSE, plot_type = "base",
                                       show_data = TRUE, dots_data = NULL, dots_prior = NULL, ...) {

  ### check user input
  BayesTools::check_char(plot_type, "plot_type", allow_values = c("base", "ggplot"))
  BayesTools::check_bool(prior, "prior")
  BayesTools::check_bool(rescale_p_values, "rescale_p_values")
  BayesTools::check_bool(show_data, "show_data")
  BayesTools::check_list(dots_data, "dots_data", allow_NULL = TRUE)
  dots_raw <- list(...)
  if (is.null(dots_data)) {
    dots_data <- list()
  }

  if (!.is_weightfunction(x)) {
    stop("'plot_weightfunction' is available only for models with a weightfunction component.", call. = FALSE)
  }

  ### obtain posterior samples in the plotting format
  samples <- BayesTools::bt_coefficients(
    fit = x[["fit"]],
    parameters = .as_mixed_posteriors_parameters(x, "omega")
  )

  ### set up plotting arguments
  dots       <- do.call(.set_dots_plot, dots_raw)
  dots_prior <- .set_dots_prior(dots_prior)
  data_p     <- if (show_data) .weightfunction_observed_p_values(x) else NULL

  # prepare the argument call
  args                          <- dots
  args$samples                  <- samples
  args$parameter                <- "weightfunction"
  args$plot_type                <- plot_type
  args$prior                    <- prior
  args$n_points                 <- 1000
  args$n_samples                <- 10000
  args$force_samples            <- FALSE
  args$dots_prior               <- dots_prior
  args$individual               <- FALSE
  args$rescale_x                <- rescale_p_values
  args$show_data                <- show_data
  args$data                     <- data_p
  args$dots_data                <- dots_data

  args
}


.pet_peese_plot_args <- function(x, show_data = TRUE, prior = FALSE, plot_type = "base",
                                 dots_prior = NULL, ...) {

  ### check user input
  BayesTools::check_char(plot_type, "plot_type", allow_values = c("base", "ggplot"))
  BayesTools::check_bool(prior, "prior")
  BayesTools::check_bool(show_data, "show_data")

  if (!(.is_PET(x) || .is_PEESE(x))) {
    stop("'plot_pet_peese' is available only for models with a PET or PEESE component.", call. = FALSE)
  }
  if (.is_mods(x)) {
    stop("'plot_pet_peese' is not available for models with moderators.", call. = FALSE)
  }

  ### obtain posterior samples in the plotting format
  location_parameter <- .check_and_select_plot_parameter(
    parameter       = "mu",
    parameter_mods  = NULL,
    parameter_scale = NULL,
    object          = x
  )[["parameter"]]
  samples <- BayesTools::bt_coefficients(
    fit = x[["fit"]],
    parameters = .as_mixed_posteriors_parameters(
      x,
      c(location_parameter, if (.is_PET(x)) "PET", if (.is_PEESE(x)) "PEESE")
    )
  )

  ### set up plotting arguments
  dots       <- .set_dots_plot(...)
  dots_prior <- .set_dots_prior(dots_prior)

  # set plotting range (make sure all effect sizes are within the plotting range)
  data_outcome <- data.frame(yi = .outcome_data_yi(x), sei = .outcome_data_sei(x))
  if (is.null(dots[["ylim"]])) {
    dots[["ylim"]] <- range(pretty(c(0, range(data_outcome$yi))))
  }

  # prepare the argument call
  args                          <- dots
  args$samples                  <- samples
  args$parameter                <- "PETPEESE"
  args$plot_type                <- plot_type
  args$prior                    <- prior
  args$n_points                 <- 1000
  args$n_samples                <- 10000
  args$force_samples            <- FALSE
  args$dots_prior               <- dots_prior
  args$individual               <- FALSE
  args$effect_direction         <- .effect_direction(x)

  list(args = args, studies = if (show_data) data_outcome else NULL, dots = dots)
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


.prepare_plot_bias <- function(object, kind, ...) {

  if (kind == "weightfunction") {
    args <- .weightfunction_plot_args(object, ...)
    studies <- NULL
  } else {
    info <- .pet_peese_plot_args(object, ...)
    args <- info$args
    studies <- info$studies
  }
  args$as_data <- TRUE
  curves <- suppressMessages(do.call(BayesTools::plot_posterior, args))
  list(curves = curves, studies = studies)
}


.draw_plot_bias <- function(payload, plot_type, ...) {

  curves <- payload$curves
  overrides <- .normalize_color_alias(list(...))
  curves$style <- .prepared_styles(curves$style, overrides, .plot_dots_allowed())
  plot <- BayesTools::draw_bias_plot(curves, plot_type = plot_type)
  .pet_peese_points(plot, plot_type, payload$studies, curves$style)
}


.validate_plot_bias <- function(payload, kind) {

  curves <- payload$curves
  if (!identical(names(payload), c("curves", "studies")) || !is.list(curves) ||
      !identical(curves$kind, kind) || !identical(curves$version, 1L) ||
      !is.list(curves$style) || is.null(curves$posterior)) {
    .prepared_plot_error("Invalid prepared publication bias plot.")
  }
  for (curve in list(curves$posterior, curves$prior)) {
    if (is.null(curve)) next
    if (!is.list(curve) || !identical(names(curve), c("x", "y", "y_lCI", "y_uCI")) ||
        !all(vapply(curve, is.numeric, logical(1L))) ||
        !length(curve$x) || any(lengths(curve) != length(curve$x)) ||
        any(!is.finite(curve$x)) || any(diff(curve$x) < 0)) {
      .prepared_plot_error("Invalid prepared publication bias curve.")
    }
  }
  if (!is.null(payload$studies) &&
      (kind != "pet_peese" || !is.data.frame(payload$studies) ||
       !identical(names(payload$studies), c("yi", "sei")))) {
    .prepared_plot_error("Invalid PET-PEESE study points.")
  }
  if (!is.null(curves$data_p) &&
      (kind != "weightfunction" || !is.numeric(curves$data_p) ||
       any(!is.finite(curves$data_p) | curves$data_p < 0 | curves$data_p > 1))) {
    .prepared_plot_error("Invalid observed p-values for a weightfunction plot.")
  }
}
