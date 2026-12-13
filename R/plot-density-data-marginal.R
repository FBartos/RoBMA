# A projected scalar has its own atom assignment. Conditioning can select
# different occurrences at different grid points, so keep each level separate.
.density_projected_curve <- function(leaf, values, n_source, transformation,
                                     density = NULL, warnings = character(), reflect = FALSE,
                                     estimated_atoms = NULL) {

  if (!is.null(estimated_atoms)) {
    if (is.null(density)) .density_target_unavailable("Estimated atoms require their density grid.")
    points <- estimated_atoms[, c("x", "mass"), drop = FALSE]
  } else {
    BayesTools::posterior_formula_measure_check(leaf, "atoms")
    atoms <- BayesTools::posterior_metadata(leaf, "atoms")
    if (!isTRUE(atoms$declared) || !isTRUE(atoms$joint_declared) || ncol(atoms$locations) != 1L) {
      .density_target_unavailable("Scalar posterior atom assignments are required for this projection.")
    }
    points <- data.frame(x = as.numeric(atoms$locations), mass = as.numeric(atoms$mass))
    points <- points[points$mass > 0, , drop = FALSE]
  }
  # An accepted qCMDE or IWMDE grid already contains the continuous mass.
  # Only a KDE needs the assignment of individual draws to that component.
  if (!is.null(density)) {
    curve <- BayesTools::posterior_curve(density = density, atoms = points,
                                         transformation = transformation)
  } else {
    continuous <- atoms$continuous_rows
    if (is.null(continuous) && !nrow(points)) continuous <- rep(TRUE, length(values))
    if (is.null(continuous) && sum(points$mass) == 1) continuous <- rep(FALSE, length(values))
    if (!is.logical(continuous) || length(continuous) != length(values) || anyNA(continuous)) {
      .density_target_unavailable("Continuous and atomic posterior rows must be identified by the fitted model.")
    }
    support <- BayesTools::posterior_metadata(leaf, "support")
    bounds <- if (reflect && isTRUE(support$exact)) support$bounds else c(-Inf, Inf)
    curve <- BayesTools::posterior_curve(values[continuous], atoms = points, bounds = bounds,
                                         transformation = transformation)
  }
  condition <- BayesTools::posterior_metadata(leaf, "condition")
  event <- if (length(condition$conditional)) condition$condition_key
  if (is.null(event) && length(values) != n_source) {
    .density_target_unavailable("The projected sample has no inclusion-event record.")
  }
  list(curve = curve, source_rows = n_source, retained_rows = length(values), event = event,
       event_probability = length(values) / n_source, warnings = warnings)
}

.prepare_plot_marginal_means <- function(object, parameter = NULL, type = NULL, prior = FALSE,
                                         output_measure = NULL, transform = NULL,
                                         density_method = NULL, density_control = NULL,
                                         prior_range = NULL) {

  if (!inherits(object, "marginal_means.brma")) {
    .prepared_plot_error("Supply a RoBMA marginal means result for this plot.")
  }
  BayesTools::check_bool(prior, "prior", allow_NA = FALSE)
  input <- .marginal_plot_inputs(object, parameter, type, output_measure, transform,
    missing(output_measure) && missing(transform), density_method, density_control)
  target <- input$selected$parameter
  leaves <- input$samples[[target]]
  fit <- object[["source_object"]][["fit"]]
  values <- BayesTools::bt_marginal_values(fit, leaves)
  n_source <- nrow(coda::as.mcmc(fit))
  effect <- input$effect
  transformation <- .effect_plot_transformation(effect)
  layers <- lapply(names(values), function(level) {
    leaf <- leaves[[level]]
    density <- if (.density_method_uses_precomputed(input$method)) {
      stored <- BayesTools::posterior_metadata(leaf, "posterior_density")
      if (is.null(stored)) .density_target_unavailable("A requested marginal density is unavailable.")
      stored
    }
    post <- .density_projected_curve(leaf, values[[level]], n_source, transformation, density,
      warnings = .iwmde_diagnostics_density_warning(density[["diagnostics"]]))
    prior_curve <- if (prior) {
      BayesTools::posterior_formula_measure_check(leaf, "prior_density")
      .density_prior_law_curve(BayesTools::posterior_metadata(leaf, "prior_density"),
                               transformation, prior_range)
    }
    list(id = paste0(target, "[", level, "]"), name = level, scale = "formula_contribution",
         posterior = post, prior = prior_curve)
  })
  list(parameter = target, component = input$selected$label, label = .plot_parameter_label("mu", effect),
       conditional = input$type == "conditional", method = input$method,
       transform = effect$transform, input_measure = effect$input_measure, output_measure = effect$output_measure,
       prior_style = "ordinary", levels = names(values), selected = seq_along(values), individual = FALSE, layers = layers)
}

.validate_plot_marginal_means <- function(payload) {
  .validate_density_plot(payload, TRUE)
  if (is.null(payload$levels) || !identical(payload$levels, vapply(payload$layers, "[[", "", "name"))) {
    .prepared_plot_error("Invalid marginal means levels.")
  }
  invisible(NULL)
}

.draw_plot_marginal_means <- function(payload, plot_type, ..., dots_prior = NULL) {

  dots <- list(...)
  if (is.null(dots$xlab)) dots$xlab <- payload$label
  if (is.null(dots[["legend"]])) dots$legend <- TRUE
  if (is.null(dots$legend_title)) dots$legend_title <- payload$component
  count <- length(payload$levels)
  styles <- .set_dots_prior_marginal_means(dots_prior, count, rep(1L, count))
  # Marginal means are distinct projections, including when their spikes
  # happen to have identical locations and masses.
  .draw_density_layers(payload, plot_type, dots, styles, share_atoms = FALSE)
}
