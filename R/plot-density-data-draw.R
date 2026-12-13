.density_plot_flag <- function(x) is.logical(x) && length(x) == 1L && !is.na(x)
.density_plot_string <- function(x) is.character(x) && length(x) == 1L && !is.na(x) && nzchar(x)
.density_plot_number <- function(x) is.numeric(x) && length(x) == 1L && is.finite(x)

# A prior evaluated on a requested display window can be zero throughout
# that window. Its continuous mass still describes the full distribution.
.validate_density_curve <- function(curve, prior = FALSE) {

  if (!is.list(curve) || !identical(names(curve), c("x", "y", "atoms", "continuous_mass", "reflected"))) {
    .prepared_plot_error("Missing or malformed density curve.")
  }
  atoms <- curve$atoms
  mass <- curve$continuous_mass
  if (!.density_plot_number(mass) || mass < 0 || mass > 1 || !.density_plot_flag(curve$reflected) ||
      !is.data.frame(atoms) || !identical(names(atoms), c("x", "mass")) ||
      !is.numeric(atoms$x) || !is.numeric(atoms$mass) || any(!is.finite(atoms$x)) ||
      anyDuplicated(atoms$x) || any(!is.finite(atoms$mass)) || any(atoms$mass <= 0) ||
      abs(sum(atoms$mass) + mass - 1) > 1e-12) {
    .prepared_plot_error("Invalid density probability masses.")
  }
  if (!is.numeric(curve$x) || !is.numeric(curve$y) || !is.null(dim(curve$x)) || !is.null(dim(curve$y)) ||
      length(curve$x) != length(curve$y) || any(!is.finite(curve$x)) || any(!is.finite(curve$y)) ||
      is.unsorted(curve$x) || any(curve$y < 0) ||
      (mass == 0 && length(curve$x)) || (mass > 0 && (length(curve$x) < 2L || (!prior && !any(curve$y > 0))))) {
    .prepared_plot_error("Invalid density coordinates.")
  }
}

.validate_density_plot <- function(payload, posterior) {

  keys <- c("parameter", "component", "label", "conditional", "method", "transform", "input_measure",
            "output_measure", "prior_style", "levels", "selected", "individual", "layers")
  methods <- if (posterior) c("KDE", "qCMDE", "IWMDE") else "prior"
  if (!is.list(payload) || !identical(names(payload), keys) ||
      !all(vapply(payload[c("parameter", "component", "label", "method", "transform",
                           "input_measure", "output_measure")], .density_plot_string, logical(1))) ||
      !.density_plot_string(payload$prior_style) ||
      !payload$prior_style %in% c("ordinary", "ordered_cell", "ordered_term") ||
      !payload$method %in% methods || !.density_plot_flag(payload$conditional) ||
      (!posterior && payload$conditional) || !.density_plot_flag(payload$individual)) {
    .prepared_plot_error("Invalid density plot specification.")
  }
  levels <- payload$levels
  indices <- payload$selected
  layers <- payload$layers
  if (!is.list(layers) || !length(layers) || length(layers) != length(indices) ||
      !is.integer(indices) || anyDuplicated(indices) ||
      (is.null(levels) && (!identical(indices, 1L) || payload$individual)) ||
      (!is.null(levels) && (!is.character(levels) || anyNA(levels) || any(!nzchar(levels)) ||
        anyDuplicated(levels) || !all(indices %in% seq_along(levels))))) {
    .prepared_plot_error("Invalid density level selection.")
  }
  ids <- character()
  for (layer in layers) {
    if (!is.list(layer) || !identical(names(layer), c("id", "name", "scale", "posterior", "prior")) ||
        !all(vapply(layer[1:3], .density_plot_string, logical(1))) || layer$id %in% ids ||
        is.null(layer$posterior) == posterior || (!posterior && is.null(layer$prior)) ||
        (payload$prior_style != "ordinary" && (!posterior || is.null(layer$prior))) ||
        (payload$prior_style == "ordered_cell" && !is.null(levels)) ||
        is.null(layer$prior) != is.null(layers[[1]]$prior)) {
      .prepared_plot_error("Invalid density layer.")
    }
    ids <- c(ids, layer$id)
    if (!is.null(layer$prior)) .validate_density_curve(layer$prior, prior = TRUE)
    if (posterior) {
      p <- layer$posterior
      if (!is.list(p) || !identical(names(p), c("curve", "source_rows", "retained_rows",
                                              "event", "event_probability", "warnings")) ||
          !.density_plot_number(p$source_rows) || !.density_plot_number(p$retained_rows) ||
          p$retained_rows < 1 || p$retained_rows > p$source_rows ||
          p$retained_rows %% 1 != 0 || p$source_rows %% 1 != 0 ||
          !.density_plot_number(p$event_probability) || p$event_probability <= 0 || p$event_probability > 1 ||
          (is.null(p$event) && p$event_probability != 1) ||
          (!is.null(p$event) && (!payload$conditional || !.density_plot_string(p$event))) ||
          (!is.null(p$warnings) && (!is.character(p$warnings) || anyNA(p$warnings) || any(!nzchar(p$warnings))))) {
        .prepared_plot_error("Invalid posterior conditioning record.")
      }
      .validate_density_curve(p$curve)
    }
  }
  invisible(NULL)
}

.validate_plot_posterior <- function(payload) .validate_density_plot(payload, TRUE)
.validate_plot_prior <- function(payload) .validate_density_plot(payload, FALSE)

# The same diagnostic may apply to several levels. Signal it once per
# rendered plot and keep all affected layers available to the caller.
.warn_density_plot <- function(payload) {
  messages <- lapply(payload$layers, function(layer) layer$posterior$warnings)
  for (message in unique(unlist(messages, use.names = FALSE))) {
    affected <- vapply(messages, function(x) message %in% x, logical(1))
    warning(warningCondition(
      message, class = c("RoBMA_density_plot_warning", "RoBMA_density_warning"), call = NULL,
      method = payload$method, parameter = payload$parameter,
      layers = vapply(payload$layers[affected], "[[", character(1), "name", USE.NAMES = FALSE)
    ))
  }
}

.draw_plot_posterior <- function(payload, plot_type, ..., dots_prior = NULL) {

  .draw_density_layers(payload, plot_type, list(...), dots_prior, share_atoms = TRUE)
}

.draw_density_layers <- function(payload, plot_type, dots, dots_prior, share_atoms) {

  .prepared_styles(list(), dots, .plot_dots_allowed())
  if (!is.null(dots_prior)) {
    if (!is.list(dots_prior)) .prepared_plot_error("Prior styles must be a named list.")
    .prepared_styles(list(), dots_prior, .plot_dots_allowed())
  }
  styles <- .plot_density_styles(dots, dots_prior, max(1L, length(payload$levels)), payload$prior_style)
  dots <- styles$posterior
  if (is.null(dots$par_name)) dots$par_name <- payload$label
  prior_only <- identical(payload$method, "prior")
  if (!prior_only) .warn_density_plot(payload)
  priors <- if (!is.null(payload$layers[[1L]]$prior)) lapply(payload$layers, "[[", "prior")
  curves <- if (prior_only) priors else lapply(payload$layers, function(x) x$posterior$curve)
  args <- list(curves = curves, priors = if (!prior_only) priors, levels = payload$levels,
               selected = payload$selected, individual = payload$individual, plot_type = plot_type,
               dots_prior = styles$prior, share_atoms = share_atoms,
               ordered = identical(payload$prior_style, "ordered_term") && !is.null(payload$levels))
  do.call(BayesTools::draw_density_curves, c(args, dots), quote = TRUE)
}

.draw_plot_prior <- .draw_plot_posterior
