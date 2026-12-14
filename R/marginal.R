# Reporting, marginal grids and hypothesis tests share the same linear map.
.term <- function(a, parameter) {
  if (!is.character(parameter) || length(parameter) != 1L || is.na(parameter)) .invalid("Select a single term.")
  if (parameter %in% c("mu", "mu_intercept", "effect")) parameter <- "intercept"
  if (parameter == "heterogeneity") parameter <- "tau"
  if (!parameter %in% c(a$design$terms, "tau")) .invalid(paste("Unknown term", parameter))
  parameter
}

# A coefficient may enter the formula multiplied by another quantity.
# Constant factors can be folded into the projection once. A stochastic
# factor must remain paired with its own posterior row.
.map_contributions <- function(a, weights, term = NULL) {
  modifiers <- a$model$modifiers
  if (!length(modifiers)) return(list(weights = weights))
  dynamic <- character()
  own <- if (!is.null(term)) a$design$ids[a$design$terms == term]
  if (length(intersect(own, names(modifiers)))) {
    incoming <- colnames(weights)[colSums(abs(weights)) > 0]
    factor <- modifiers[[own[1L]]]
    if (!all(vapply(incoming, function(id) identical(modifiers[[id]], factor), logical(1)))) {
      .density_stop("The centering shift combines different multipliers. Request standardized coefficients.",
                    kind = "method")
    }
    return(list(weights = weights))
  }
  for (id in intersect(colnames(weights), names(modifiers))) {
    multiplier <- modifiers[[id]]
    if (!any(weights[, id] != 0)) next
    if (is.character(multiplier)) dynamic[id] <- multiplier else weights[, id] <- weights[, id] * multiplier
  }
  list(weights = weights, dynamic = dynamic)
}

.mapped_projection <- function(a, weights, conditional = FALSE, event = NULL, dynamic = NULL) {
  z <- bt_project(a$fit, weights, conditional = conditional, event = event)
  if (!length(dynamic)) return(z)
  selected <- a$draws[z$event, , drop = FALSE]
  adjusted <- selected[, colnames(weights), drop = FALSE]
  for (id in names(dynamic)) adjusted[, id] <- adjusted[, id] * selected[, dynamic[[id]]]
  z$values <- adjusted %*% t(weights)
  ids <- unique(c(colnames(weights), unname(dynamic)))
  raw <- diag(length(ids))
  colnames(raw) <- ids
  mask <- bt_project(a$fit, raw)$atom[z$event, , drop = FALSE]
  colnames(mask) <- ids
  for (id in names(dynamic)) {
    source <- dynamic[[id]]
    mask[, id] <- (mask[, id] & mask[, source]) | (mask[, id] & selected[, id] == 0) |
      (mask[, source] & selected[, source] == 0)
  }
  z$atom <- (!mask[, colnames(weights), drop = FALSE]) %*% t(weights != 0) == 0
  z
}

.require_affine <- function(target) {
  if (length(target$dynamic)) {
    .density_stop("This product needs the joint prior of the coefficient and its multiplier. Test the fitted coefficient or request marginal draws without Bayes factors.", kind = "method")
  }
}

.grid <- function(a, term) {
  term <- .term(a, term)
  design <- a$design
  if (term == "tau") .invalid("Heterogeneity has no moderator grid.")
  data <- bt_grid(design, term)
  # Average nuisance categorical predictors over their declared levels.
  nuisance <- setdiff(names(design$levels), strsplit(term, ":", fixed = TRUE)[[1L]])
  X <- bt_design_at(design, data, average = nuisance)
  labels <- term
  if (term != "intercept") {
    variables <- strsplit(term, ":", fixed = TRUE)[[1L]]
    labels <- paste0(term, "[", do.call(paste, c(as.list(data[variables]), sep = ",")), "]")
  }
  rownames(X) <- labels
  list(data = data, matrix = X, labels = labels)
}

# One cell declaration drives coefficient, prior, plot and point-density
# projections. Treatment reference levels are structural zero contributions
# in an interaction with an exchangeable factor. They still have labels,
# assigned mass and a place in the complete grid.
.term_cells <- function(d, term, keep_reference = FALSE) {
  axes <- strsplit(term, ":", fixed = TRUE)[[1L]]
  factors <- intersect(axes, names(d$levels))
  if (!length(factors)) return(NULL)
  index <- which(d$terms == term)
  cells <- expand.grid(d$levels[factors], stringsAsFactors = FALSE, KEEP.OUT.ATTRS = FALSE)
  labels <- rep("", nrow(cells))
  block <- matrix(1, nrow(cells), length(index))
  contrast <- d$term_contrast[[term]]
  for (v in axes) {
    label <- v
    if (v %in% factors) {
      row <- match(cells[[v]], d$levels[[v]])
      block <- block * d$contrasts[[v]][row, d$columns[index, v], drop = FALSE]
      prefix <- if (contrast[[v]] == "meandif") "dif: " else ""
      label <- paste0(v, "[", prefix, cells[[v]], "]")
    }
    labels <- paste0(labels, if (v == axes[1L]) "" else ":", label)
  }
  full <- keep_reference || any(contrast %in% c("orthonormal","meandif"))
  keep <- full | rowSums(abs(block)) > 0
  levels <- do.call(paste, c(as.list(cells[factors]), sep = ","))
  if (keep_reference) labels <- paste0(term, "[", levels, "]")
  list(block = block[keep,,drop=FALSE], labels = labels[keep], level = levels[keep])
}

.term_matrix <- function(a, term, standardized = FALSE, d = a$design, keep_reference = FALSE) {
  if (term == "tau") return(matrix(1, 1L, 1L, dimnames = list("tau", "tau")))
  index <- which(d$terms == term)
  basis <- if (standardized) {
    I <- diag(length(d$ids))
    dimnames(I) <- list(d$ids, d$ids)
    I
  } else bt_basis(d)
  W <- basis[index, , drop = FALSE]
  cells <- .term_cells(d, term, keep_reference)
  if (!is.null(cells)) {
    W <- cells$block %*% W
    rownames(W) <- cells$labels
  } else if (nrow(W) == 1L) {
    rownames(W) <- if (!a$has_mods && term == "intercept") "mu" else term
  }
  W
}

.random_id <- function(a, label) {
  key <- a$mv$structure$cor_id
  if (!is.null(key) && label %in% c(key, a$mv$structure$cor_label, "rho") &&
      key %in% names(a$fit$model$priors)) return(key)
  if (label == "rho" && "rho" %in% names(a$fit$model$priors)) return("rho")
  NULL
}

.transformed_correlation <- function(a, id) {
  plan <- a$mv$structure
  if (is.null(id) || is.null(plan$cor_id) || !identical(plan$type, "us") ||
      is.null(plan$design) || !identical(.random_id(a, id), plan$cor_id)) return(FALSE)
  basis <- .random_basis(plan$design)
  # A derived intercept is a distinct quantity, not a rotation of the slopes.
  coordinates <- seq_len(ncol(basis))
  principal <- basis[coordinates, coordinates, drop = FALSE]
  any(principal[row(principal) != col(principal)] != 0)
}

.correlation_defined <- function(a, id) {
  if (identical(id, "rho") && length(a$mv$blocks) == 2L) {
    if (length(a$mv$switches)) {
      return(rowSums(a$events[, a$mv$switches, drop = FALSE]) == length(a$mv$switches))
    }
    return(.heterogeneity_event(a))
  }
  if (is.null(a$mv$structure$cor_id) || !identical(id, a$mv$structure$cor_id)) return(NULL)
  if (!is.null(a$component_scale)) return(.heterogeneity_event(a))
  zero <- function(law) !is.null(law) && law$distribution == "point" && law$parameters$location == 0
  model <- a$fit$model
  on <- a$fit$events[, model$groups[["tau"]]]
  defined <- ifelse(on, !zero(model$priors$tau), !zero(model$nulls$tau))
  defined
}

.target <- function(object, parameter, standardized = FALSE, level = FALSE,
                    component = "auto", keep_reference = FALSE) {
  a <- .analysis(object)
  marginal <- inherits(object, "marginal_means.brma")
  if (is.null(parameter)) parameter <- if (marginal) object$terms[1L] else a$design$terms[1L]
  if (!is.character(parameter) || length(parameter) != 1L || is.na(parameter)) .invalid("Select a single term.")
  if (!marginal && !is.null(a$component_scale)) {
    reference <- .scale_reference(a, parameter)
    if (!is.null(reference) && reference$term != "intercept") {
      if (!component %in% c("scale", "auto")) .invalid("Use the scale component for a scale predictor.")
      d <- reference$root$design
      map <- .term_matrix(a, reference$term, standardized, d, keep_reference)
      return(list(weights = map[, reference$root$ids, drop = FALSE], gate = reference$key,
                  term = reference$term, component = "scale", design = d))
    }
    if (parameter %in% c("tau", "tau_total", "heterogeneity", "log_tau_intercept")) {
      .density_stop("The model has separate scale roots. Choose a named SD or log-SD intercept.", kind = "method")
    }
  }
  id <- .random_id(a, parameter)
  if (!marginal && !is.null(id)) {
    if (!component %in% c("random", "auto")) .invalid("This parameter belongs to the random component.")
    if (!standardized && .transformed_correlation(a, id)) {
      .density_stop("The original-scale correlation depends on other covariance parameters. Use standardized_coefficients = TRUE to test the fitted correlation.",
                    kind = "method")
    }
    gate <- a$fit$model$groups[[id]]
    return(list(weights = matrix(1, 1, 1, dimnames = list(parameter, id)),
                gate = gate, term = parameter, component = "random",
                defined = .correlation_defined(a, id)))
  }
  if (component == "random") .invalid("Select a declared random-effect target.")
  if (parameter == "log_tau_intercept") .unsupported("A logarithmic intercept test. Use tau on the fitted SD scale")
  if (startsWith(parameter, "log_tau_") || startsWith(parameter, "scale:")) {
    if (!component %in% c("auto","scale")) .invalid("The requested term belongs to the scale model.")
    parameter <- sub("^(log_tau_|scale:)", "", parameter)
    component <- "scale"
  } else if (startsWith(parameter, "mu_")) {
    if (component == "scale") .invalid("The requested term belongs to the location model.")
    parameter <- substring(parameter, 4L)
    component <- "mods"
  }
  parameter <- gsub("__xXx__", ":", parameter, fixed = TRUE)
  scale <- !marginal && parameter %in% setdiff(a$scale$terms, "intercept")
  if (scale && parameter %in% a$design$terms && component == "auto") {
    stop(errorCondition(paste0("Ambiguous term '", parameter, "'. Specify 'mu_", parameter,
      "' or 'log_tau_", parameter, "' or select component."), call = NULL,
      class = c("BayesTools_hypothesis_ambiguous", "BayesTools_hypothesis_statement")))
  }
  if ((scale && component == "auto") || (component == "scale" && !parameter %in% c("tau", "heterogeneity"))) {
    if (!scale) .invalid("Specify a slope in the scale model or use tau for the SD.")
    map <- .term_matrix(a, parameter, standardized, a$scale, keep_reference)
    map <- map[, a$scale$terms != "intercept", drop = FALSE]
    return(list(weights = map, gate = paste0("scale:", parameter), term = parameter, component = "scale"))
  }
  term <- .term(a, parameter)
  if (term == "tau" && !standardized && !is.null(a$scale) && any(bt_basis(a$scale)[1L, -1L] != 0)) {
    .density_stop("The original-scale SD intercept depends on varying scale slopes. Use standardized_coefficients = TRUE to test fitted tau.",
                  kind = "method")
  }
  if (marginal && !term %in% object$terms) .invalid("This term is absent from the marginal result.")
  if (marginal || level) {
    grid <- .grid(a, term)
    if (marginal && !is.null(object$levels)) {
      selected <- match(object$levels, grid$labels)
      if (anyNA(selected)) .invalid("A requested level is absent from the marginal result.")
      grid$data <- grid$data[selected, , drop = FALSE]
      grid$matrix <- grid$matrix[selected, , drop = FALSE]
    }
    map <- .map_contributions(a, grid$matrix)
    return(c(map, list(data = grid$data, gate = NULL, term = term, component = "location")))
  }
  map <- list(weights = .term_matrix(a, term, standardized, keep_reference = keep_reference))
  if (!standardized && term != "tau") map <- .map_contributions(a, map$weights, term)
  c(map, list(gate = term, term = term, component = if (term == "tau") "heterogeneity" else "location"))
}

.display <- function(object, parameter, conditional = FALSE, standardized = FALSE) {
  a <- .analysis(object)
  # Internal callers pass resolved location terms, never ambiguous formula names.
  component <- if (parameter %in% a$design$terms) "mods" else "auto"
  target <- .target(object, parameter, standardized, component = component)
  projection <- .mapped_projection(a, target$weights, conditional, target$gate, target$dynamic)
  if (!is.null(target$defined) && !all(target$defined)) {
    .density_stop("The correlation is undefined outside its positive-SD branches. Request its conditional hypothesis.",
                  kind = "method")
  }
  projection$labels <- rownames(target$weights)
  if (inherits(object, "marginal_means.brma")) {
    fixed <- rowSums(abs(target$weights)) == 0
    projection$included[, fixed] <- TRUE
  }
  projection$weights <- target$weights
  projection$gate <- target$gate
  projection
}

marginal_means <- function(object, ...) UseMethod("marginal_means")
marginal_means.brma <- function(object, null_hypothesis = 0, normal_approximation = FALSE,
                                n_samples = 10000, output_measure = NULL, transform = NULL,
                                bf = NULL, parameter = NULL, type = NULL, levels = NULL,
                                density_method = c("KDE","qCMDE","IWMDE"), density_control = NULL, ...) {
  a <- .analysis(object)
  .no_dots(...)
  if (!.positive(n_samples) || !is.null(dim(n_samples)) || n_samples < 2 ||
      n_samples != floor(n_samples) || n_samples > .Machine$integer.max) {
    .invalid("Use a whole number of at least two for 'n_samples'.")
  }
  .effect_transform(0, a$measure, output_measure, transform)
  if (!is.numeric(null_hypothesis) || length(null_hypothesis) != 1L || !is.finite(null_hypothesis)) {
    .invalid("Supply a finite marginal null value.")
  }
  method <- if (missing(density_method)) "KDE" else .density_method(density_method)
  if (.flag(normal_approximation, "normal_approximation")) {
    if (method != "KDE") .invalid("Choose either normal approximation or a density method.")
    method <- "normal"
  }
  control <- .density_controls(method, density_control)
  if (is.null(parameter)) parameter <- unique(a$design$terms)
  if (is.null(bf)) bf <- a$averaged
  if (is.null(type)) type <- "averaged"
  if (length(type) != 1L || !type %in% c("averaged","conditional") ||
      !length(parameter) || anyDuplicated(parameter) || !all(parameter %in% a$design$terms)) {
    .invalid("Unknown marginal term or conditioning type.")
  }
  if (!is.null(levels)) {
    if (length(parameter) != 1L || !length(levels) || anyNA(levels) || anyDuplicated(levels)) {
      .invalid("Select distinct levels of one marginal term.")
    }
    grid <- .grid(a, parameter)
    if (is.numeric(levels)) {
      if (!all(levels %in% seq_along(grid$labels))) .invalid("Unknown marginal level index.")
      levels <- grid$labels[levels]
    } else {
      levels <- ifelse(levels %in% grid$labels, levels, paste0(parameter, "[", levels, "]"))
      if (!all(levels %in% grid$labels)) .invalid("Unknown marginal level.")
    }
  }
  bt_record("marginal_means.brma", list(schema = 2L, analysis = a, terms = parameter,
    null = null_hypothesis, type = type, bf = .flag(bf, "bf"),
    density_method = method, density_control = control, levels = levels,
    output_measure = output_measure, transform = transform))
}

marginal_grid <- function(object, parameter) {
  a <- .analysis(object)
  grid <- .target(object, parameter, level = TRUE, component = "mods")
  if (length(setdiff(names(a$design$levels), strsplit(parameter, ":", fixed = TRUE)[[1L]]))) {
    .unsupported("A single prediction row for an average over nuisance levels")
  }
  list(data = grid$data, draws = .mapped_projection(a, grid$weights, dynamic = grid$dynamic)$values)
}

summary.marginal_means.brma <- function(object, type = NULL, probs = c(.025,.5,.975), logBF = FALSE,
                                        BF01 = FALSE, bf = NULL, output_measure = NULL, transform = NULL, ...) {
  a <- .analysis(object)
  .no_dots(...)
  if (is.null(output_measure) && is.null(transform)) {
    output_measure <- object$output_measure
    transform <- object$transform
  }
  if (!is.numeric(probs) || !length(probs) || any(!is.finite(probs) | probs < 0 | probs > 1) ||
      anyDuplicated(probs)) .invalid("Use distinct finite quantile probabilities in [0,1].")
  if (is.null(type)) type <- object$type
  if (is.null(bf)) bf <- object$bf
  if (length(type) != 1L || !type %in% c("conditional","averaged")) .invalid("Unknown marginal conditioning type.")
  .flag(logBF, "logBF")
  .flag(BF01, "BF01")
  .flag(bf, "bf")
  out <- lapply(object$terms, function(term) {
    target_grid <- .target(object, term)
    X <- target_grid$weights
    do.call(rbind, lapply(seq_len(nrow(X)), function(i) {
      reference <- !any(X[i, ] != 0)
      # A zero design row has no contributing gate. Its value is fixed by
      # the design, and there is no continuous null density to compare.
      x <- if (reference) rep(0, nrow(a$draws)) else {
        z <- .mapped_projection(a, X[i, , drop = FALSE], conditional = type == "conditional", dynamic = target_grid$dynamic)
        as.numeric(z$values)
      }
      # The displayed summaries change scale, the evidence below uses the fitted link.
      x <- .effect_transform(x, a$measure, output_measure, transform)
      ci <- setNames(as.list(unname(stats::quantile(x, probs))), paste0("CI_", probs))
      row <- data.frame(component = "marginal means", parameter = rownames(X)[i],
                        Mean = mean(x), SD = stats::sd(x), ci, check.names = FALSE)
      active <- colnames(X)[X[i, ] != 0]
      fixed <- all(vapply(active, function(id) .fixed_coordinate(a, id), logical(1)))
      if (bf && any(active %in% names(target_grid$dynamic))) .require_affine(target_grid)
      if (bf && fixed) {
        row[[paste0(if (logBF) "log_", if (BF01) "BF01" else "BF10")]] <- NA_real_
        if (object$density_method %in% c("qCMDE", "IWMDE")) row$BF_error <- NA_real_
      } else if (bf) {
        target <- list(weights = .contrast_row(X, i), gate = NULL, term = term)
        result <- .point_evidence(a, target, object$null, TRUE, object$density_method,
                                  object$density_control, rownames(X)[i])
        effect <- if (BF01) -result$log_bf else result$log_bf
        row[[paste0(if (logBF) "log_", if (BF01) "BF01" else "BF10")]] <- if (logBF) effect else exp(effect)
        if (!is.null(result$diagnostics)) row$BF_error <- 100 * result$diagnostics$relative_mcse
      }
      row
    }))
  })
  result <- do.call(rbind, out)
  class(result) <- c("summary.marginal_means.brma", "data.frame")
  result
}

as.data.frame.summary.marginal_means.brma <- function(x, row.names = NULL, optional = FALSE,
                                                      stringsAsFactors = FALSE, ...) {
  .no_dots(...)
  class(x) <- "data.frame"
  if (!is.null(row.names)) rownames(x) <- row.names
  x
}
as.data.frame.marginal_means.brma <- function(x, row.names = NULL, optional = FALSE,
                                              stringsAsFactors = FALSE, ...) {
  as.data.frame(summary(x, ...), row.names = row.names, optional = optional, stringsAsFactors = stringsAsFactors)
}
print.summary.marginal_means.brma <- function(x, ...) {
  print(as.data.frame(x), ...)
  invisible(x)
}
print.marginal_means.brma <- function(x, ...) {
  print(summary(x, ...), row.names = FALSE)
  invisible(x)
}

.contrast_row <- function(map, i) setNames(as.numeric(map[i, , drop = FALSE]), colnames(map))
