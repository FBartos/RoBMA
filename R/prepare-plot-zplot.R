# zplot and as_zplot analyses share the same grid and density calculation.
# Keep the signed thresholds in the payload even if their display is disabled.
.prepare_plot_zplot <- function(object, significance_level = stats::qnorm(0.975),
                                summary_max_samples = 10000,
                                conditioning_depth = "marginal",
                                integration_control = set_selection_likelihood_control(), ...) {
  args <- list(...)
  for (component in c("dots_hist", "dots_fit", "dots_extrapolation", "dots_thresholds")) {
    if (any(c("x", "as_data", "plot_type") %in% names(args[[component]]))) {
      .prepared_plot_error("A zplot component cannot override the analysis or rendering mode.")
    }
  }
  if (inherits(object, "zplot_brma")) {
    if (!missing(conditioning_depth) || !missing(significance_level) || !missing(summary_max_samples)) {
      .prepared_plot_error("Prepare from the original analysis to change the stored zplot target.")
    }
    if (!missing(integration_control)) args$integration_control <- integration_control
  } else {
    prepared <- .zplot_prepare(object, significance_level, summary_max_samples,
                                conditioning_depth, integration_control)
    object[["zplot"]] <- prepared[c("data", "target")]
  }
  panel <- do.call(.zplot_panel, c(list(x = object), args))
  grid <- panel$grid
  panel$histogram <- unclass(.zplot_histogram(
    object[["zplot"]][["data"]][["z"]], grid$from, grid$to, grid$by,
    grid$length.out, panel$thresholds
  ))
  panel$grid <- NULL
  panel
}


.zplot_panel <- function(x, plot_type = "base",
                             probs = c(.025, .975),
                             max_samples = if (inherits(x, "brma.mv")) 1000 else 10000,
                             plot_fit = TRUE, plot_extrapolation = FALSE,
                             plot_ci = TRUE, plot_thresholds = TRUE,
                             from = -6, to = 6,
                             by.hist = 0.5, length.out.hist = NULL,
                             by.lines = 0.05, length.out.lines = NULL,
                             dots_hist = NULL, dots_fit = NULL,
                             dots_extrapolation = NULL, dots_thresholds = NULL,
                             integration_control = x[["zplot"]][["data"]][["integration_control"]],
                             parallel = FALSE, cores = min(4, RoBMA.get_option("max_cores")), ...,
                             has_integration_control = !missing(integration_control) ||
                               "integration_control" %in% names(x[["zplot"]][["data"]])) {

  BayesTools::check_char(plot_type, "plot_type", allow_values = c("base", "ggplot"))
  BayesTools::check_bool(plot_fit, "plot_fit")
  BayesTools::check_bool(plot_extrapolation, "plot_extrapolation")
  BayesTools::check_bool(plot_ci, "plot_ci")
  BayesTools::check_bool(plot_thresholds, "plot_thresholds")
  BayesTools::check_real(probs, "probs", lower = 0, upper = 1, check_length = 2)
  max_samples <- .normalize_max_samples(max_samples, "max_samples")
  BayesTools::check_bool(parallel, "parallel", allow_NA = FALSE)
  BayesTools::check_int(cores, "cores", lower = 1L, allow_NA = FALSE)
  .zplot_check_grid(from, to, by.hist, length.out.hist,
                    names = c("by.hist", "length.out.hist"))
  .zplot_check_grid(from, to, by.lines, length.out.lines,
                    names = c("by.lines", "length.out.lines"))
  if (has_integration_control) {
    integration_control <- .check_selection_likelihood_control(
      integration_control, argument = "integration_control"
    )
  }

  integration_args <- if (has_integration_control) {
    list(integration_control = integration_control)
  } else {
    list()
  }
  dots <- list(...)

  # get line values first so we can set ylim
  thresholds <- .zplot_threshold(x[["priors"]], .effect_direction(x))
  ymax                <- 0
  lines_fit           <- NULL
  lines_extrapolation <- NULL

  computational_args <- c(
    "x", "probs", "max_samples", "parallel", "cores", "plot_ci", "extrapolate", "from", "to",
    "by", "length.out", "as_data", "integration_control"
  )
  pair_overrides <- any(c(
    names(dots), names(dots_fit), names(dots_extrapolation)
  ) %in% computational_args)
  if (plot_fit && plot_extrapolation && !pair_overrides) {
    if (!has_integration_control) {
      .zplot_check_legacy_integration_control(x)
    }
    z_sequence <- .zplot_bins(
      from       = from,
      to         = to,
      by         = by.lines,
      length.out = length.out.lines,
      type       = "dens",
      thresholds = thresholds
    )
    paired_density <- .zplot_density_pair(
      object             = x,
      z_sequence         = z_sequence,
      max_samples        = max_samples,
      conditioning_depth = .zplot_stored_conditioning_depth(x),
      integration_control = integration_control,
      parallel = parallel, cores = cores
    )
    lines_fit <- .zplot_density_data(
      z_sequence = z_sequence,
      z_density  = paired_density[["fitted"]],
      probs      = probs
    )
    lines_extrapolation <- .zplot_density_data(
      z_sequence = z_sequence,
      z_density  = paired_density[["extrapolated"]],
      probs      = probs
    )
  }

  # 1. Fit lines (Fitted model - with bias)
  if (plot_fit && is.null(lines_fit)) {
    dots_fit <- if(!is.null(dots_fit)) dots_fit else list()
    lines_fit <- do.call(lines.zplot_brma, .zplot_deduplicate_call_args(c(
      list(x = x, plot_type = plot_type, probs = probs, max_samples = max_samples,
           parallel = parallel, cores = cores, extrapolate = FALSE, plot_ci = plot_ci, from = from, to = to,
           by = by.lines, length.out = length.out.lines, as_data = TRUE,
           .zplot_thresholds = thresholds),
      integration_args, dots, dots_fit
    )))
  }

  # 2. Extrapolation lines (unbiased zplot density)
  if (plot_extrapolation && is.null(lines_extrapolation)) {
    # prepare extrapolation dots with default blue color
    dots_extrapolation <- if(!is.null(dots_extrapolation)) dots_extrapolation else list()
    lines_extrapolation <- do.call(lines.zplot_brma, .zplot_deduplicate_call_args(c(
      list(x = x, plot_type = plot_type, probs = probs, max_samples = max_samples,
           parallel = parallel, cores = cores, extrapolate = TRUE, plot_ci = plot_ci, from = from, to = to,
           by = by.lines, length.out = length.out.lines, as_data = TRUE,
           .zplot_thresholds = thresholds,
           col = "blue"), # default color if not in dots
      integration_args, dots, dots_extrapolation
    )))
  }
  if (plot_fit) {
    ymax <- max(c(ymax, lines_fit$y, if (plot_ci) lines_fit$y_uCI))
  }
  if (plot_extrapolation) {
    ymax <- max(c(
      ymax,
      lines_extrapolation$y,
      if (plot_ci) lines_extrapolation$y_uCI
    ))
  }

  list(
    grid = list(from = from, to = to, by = by.hist, length.out = length.out.hist),
    thresholds = thresholds, plot_thresholds = plot_thresholds,
    fitted = lines_fit, extrapolated = lines_extrapolation, plot_ci = plot_ci,
    ymax = if (ymax != 0) ymax * 1.05 else NULL,
    style = list(hist = dots_hist, thresholds = dots_thresholds, fit = dots_fit,
                 extrapolation = dots_extrapolation, shared = dots)
  )
}


.draw_zplot_curves <- function(panel, plot, plot_type) {
  style <- panel$style
  for (component in c("fitted", "extrapolated")) {
    values <- panel[[component]]
    if (is.null(values)) next
    specific <- if (component == "fitted") style$fit else style$extrapolation
    dots <- .get_dots_lines_zplot(c(
      .get_dots_lines_zplot(specific, plot_type, defaults = FALSE),
      .get_dots_lines_zplot(style$shared, plot_type, defaults = FALSE)
    ), plot_type = plot_type, col = if (component == "fitted") "black" else "blue")
    layer <- .draw_zplot_curve(values, plot_type, panel$plot_ci, dots)
    if (plot_type == "ggplot") plot <- plot + layer
  }
  if (plot_type == "base") return(invisible())
  plot
}


.draw_plot_zplot <- function(payload, plot_type, ...) {
  overrides <- list(...)
  allowed <- c("col", "color", "fill", "border", "alpha", "lty", "lwd", "linewidth",
               "linetype", "xlab", "ylab", "main", "xlim", "ylim", "xaxt", "yaxt", "las")
  for (component in c("hist", "fit", "extrapolation", "thresholds")) {
    name <- paste0("dots_", component)
    payload$style[[component]] <- .prepared_styles(
      payload$style[[component]], overrides[[name]], allowed
    )
    overrides[[name]] <- NULL
  }
  payload$style$shared <- .prepared_styles(payload$style$shared, overrides, allowed)
  hist <- structure(payload$histogram, class = "histogram")
  plot <- .draw_zplot_histogram(
    hist, payload$thresholds, plot_type, FALSE, payload$plot_thresholds,
    payload$style$thresholds, payload$style$hist,
    c(list(.zplot_auto_ymax = payload$ymax), payload$style$shared)
  )
  .draw_zplot_curves(payload, plot, plot_type)
}


.validate_plot_zplot <- function(payload) {
  valid <- function(x) is.numeric(x) && all(is.finite(x))
  flag <- function(x) identical(x, TRUE) || identical(x, FALSE)
  hist <- payload$histogram
  if (!identical(names(payload), c("thresholds", "plot_thresholds", "fitted", "extrapolated",
                                   "plot_ci", "ymax", "style", "histogram")) ||
      !is.list(payload$style) || !is.list(hist) || !valid(payload$thresholds) ||
      !flag(payload$plot_ci) || !flag(payload$plot_thresholds) ||
      !valid(hist$breaks) || length(hist$breaks) < 2L || any(diff(hist$breaks) <= 0) ||
      !valid(hist$density) || any(hist$density < 0) || !valid(hist$mids) ||
      length(hist$density) + 1L != length(hist$breaks) ||
      length(hist$mids) != length(hist$density) ||
      !isTRUE(all.equal(hist$mids, hist$breaks[-1L] - diff(hist$breaks) / 2))) {
    .prepared_plot_error("Invalid prepared zplot histogram.")
  }
  for (values in list(payload$fitted, payload$extrapolated)) {
    if (is.null(values)) next
    if (!is.data.frame(values) || !nrow(values) ||
        !identical(names(values), c("x", "y", "y_lCI", "y_uCI")) ||
        !all(vapply(values, valid, logical(1L)))) {
      .prepared_plot_error("Invalid prepared zplot curve.")
    }
  }
}
