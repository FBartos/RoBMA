# The adjusted effect, the intercept at the origin of the fitted design. The
# name 'intercept' is the row of summary(), in the requested units.
.is_mean_effect <- function(parameter) parameter %in% c("mu", "effect")

# The units in which a coefficient exists that the requested ones do not have
# Model and estimand in `.declared_operand()`.
.other_units <- function(a, label) {
  key <- .axis_key(sub("^(\\((mu|log_tau)\\) |mu_|log_tau_)", "", label))
  designs <- lapply(.coefficient_sides(a), `[[`, "design")
  known <- vapply(c(FALSE, TRUE), function(standardized) any(vapply(designs, function(design) key %in% .axis_keys(.side_names(a, design, standardized)), NA)), NA)
  if (known[1L] != known[2L]) paste0(". It is a coefficient in ", if (known[1L]) "original" else "standardized", " units, with standardized_coefficients = ", known[2L])
}

.term <- function(a, parameter) {
  if (!is.character(parameter) || length(parameter) != 1L || is.na(parameter)) .invalid("Select a single term.")
  if (parameter %in% c("mu", "mu_intercept", "effect")) parameter <- "intercept"
  if (parameter == "heterogeneity") parameter <- "tau"
  if (!parameter %in% c(.term_names(a), "tau")) {
    .check_columns(a, parameter)
    .invalid(paste0("Unknown term ", parameter, .other_units(a, parameter)))
  }
  parameter
}

# A coefficient may enter the formula multiplied by another quantity.
# Constant factors can be folded into the projection once. A stochastic
# factor must remain paired with its own posterior row.
# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Coefficient products in a location projection
#'
#' Distinguishes a reported coefficient from its contribution to the predictor.
#'
#' @section Model and estimand of a projected contribution:
#' Let \eqn{\beta_{sj}} be fitted coefficient \eqn{j} at joint draw \eqn{s},
#' with declared multiplier \eqn{m_{sj}} (one by default). For a location
#' row \eqn{W_i} the target is
#' \deqn{L_{si}=\sum_j W_{ij}m_{sj}\beta_{sj}.}
#' A coefficient reported in the units of its own multiplier omits that
#' common factor. See `.term_matrix()` for the change of basis.
#'
#' @section Derivation:
#' 1. For a modified `term`, every incoming coordinate must carry the
#'    same multiplier to factor it out of the sum. Otherwise refuse the
#'    centering shift. In contribution units fold each fixed multiplier
#'    into `weights` and record each variable multiplier's ID in `dynamic`.
#' 2. `.mapped_projection()` passes the weights, `conditional` and optional
#'    `event` to `BayesTools::bt_project()` for projected draws, membership
#'    and structural atoms. For variable multipliers, take `selected` rows
#'    under that event, multiply each coefficient by its own row's multiplier
#'    in `adjusted` and apply the weight matrix.
#' 3. For such products get coordinate atom masks by projecting the identity.
#'    A product is fixed when both factors are fixed or one is fixed at zero.
#'    Mark the sum as an atom if all its nonzero terms are fixed.
#'
#' @section What must not change:
#' Keep the pairing of draws. `.require_affine()` refuses an uncancelled
#' stochastic product for inference without a joint prior.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' `tests/testthat/test-joint-priors.R`
#' @noRd
.map_contributions <- function(a, weights, term = NULL) {
  if (is.null(term) || term == "intercept") weights <- .clean_weights(a, weights)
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

# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Location at a marginal grid cell
#'
#' Forms one common design for all draws, including the intercept grid.
#'
#' @section Model and estimand of a marginal location:
#' In a location regression with contributions \eqn{\gamma_j=m_j\beta_j},
#' hold the term's inputs at setting \eqn{u}, which also determines all
#' functions of these inputs, such as `cut(x, breaks)` for a term `x`.
#' Set other continuous inputs
#' to training means and cross the other factors' declared levels in
#' \eqn{\mathcal L}. With fitted design row \eqn{x(u,l)}, the bias-adjusted
#' mean of true effects at this setting is
#' \deqn{\mu(u)=W(u)\gamma,\qquad W(u)=\frac{1}{|\mathcal L|}\sum_{l\in\mathcal L}x(u,l).}
#' The empty product gives one setting. The intercept averages all factors.
#' There is no random deviation or sampling error in this location.
#'
#' @section Derivation:
#' 1. `BayesTools::bt_grid()` takes the design of `.reference_design()` and `term` and returns the
#'    settings in input units. Ordinary numeric settings are the training
#'    mean and one SD either side. For a column that a function in the location, scale or
#'    random formula reads, they are within the training range, or
#'    at one value for each level if a factor of this column has no level at one of these settings.
#' 2. Pass `data` and the factors of `.averaged_factors()` to `.marginal_design_matrix()`.
#'    Linearity lets each draw use the same averaged design `X` even with
#'    interactions. `BayesTools::bt_grid_cells()` identifies the resulting rows.
#' 3. `.target()` selects rows and calls `.map_contributions()`. The selected
#'    levels change which means are returned, leaving the averaging weights
#'    of each mean intact. `marginal_grid()` returns the data and joint
#'    draws only where no nuisance factor average needs a fictitious row.
#'
#' @section What must not change:
#' Give levels equal weight regardless of their observed frequencies.
#' Use the complete predictor for a marginal mean and the named term alone
#' for a coefficient.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' `tests/testthat/test-marginal-pi.R` and `tests/testthat/test-maths-marginal-means.R`
#' @noRd
.grid <- function(a, term) {
  term <- .term(a, term)
  if (term == "tau") .invalid("Heterogeneity has no moderator grid.")
  design <- .reference_design(a, term)
  data <- bt_grid(design, term)
  logical_values <- list()
  for (v in setdiff(design$inputs, design$sources[[term]])) {
    # The factors of such a column are averaged, so that it can have its mean.
    center <- .training_mean(design, v)
    if (is.null(center)) next
    data[[v]] <- center
    if (is.logical(design$references[[v]]$values)) logical_values[[v]] <- center
  }
  X <- .marginal_design_matrix(design, data, .averaged_factors(design, design$sources[[term]]), logical_values)
  gc <- BayesTools::bt_grid_cells(design, term, data)
  labels <- gc$labels
  rownames(X) <- labels
  list(data = data, matrix = X, labels = labels, cells = gc$cells)
}

# The factors of a design that a row averages: all but those that follow from the given columns
# Model and estimand in .grid().
.averaged_factors <- function(design, columns) {
  as.character(Filter(function(v) {
    transform <- design$transforms[[v]]
    !all((if (is.null(transform)) v else transform$sources) %in% columns)
  }, names(design$levels)))
}

# The mean of a numeric data column, also of a logical one that is not a factor
# Model and estimand in .grid().
.training_mean <- function(design, v) {
  if (!is.null(design$levels[[v]])) return(NULL)
  if (v %in% design$variables) design$means[[v]] else design$references[[v]]$mean
}

# The location design with reference settings of the columns of a term at which the
# scale and random designs can be evaluated as well
# Model and estimand in .grid().
.reference_design <- function(a, term) {
  design <- a$design
  columns <- design$sources[[term]]
  others <- Filter(Negate(is.null), c(list(a$scale), lapply(a$component_scale$roots, `[[`, "design"),
                                      lapply(seq_along(a$mv$blocks), function(j) .effect_plan(a, j)$design)))
  references <- design$references
  with_references <- function() {
    if (identical(references, design$references)) return(design)
    fields <- as.list.environment(design)
    fields$references <- references
    bt_record("bt_design", fields)
  }
  for (v in columns) {
    needed <- Filter(Negate(is.null), lapply(others, function(d) d$references[[v]]))
    if (!length(needed)) next
    if (is.null(references[[v]])) references[[v]] <- needed[[1L]][setdiff(names(needed[[1L]]), "examples")]
    values <- Filter(Negate(is.null), lapply(needed, `[[`, "values"))
    if (is.null(references[[v]]$values) && length(values)) references[[v]]$values <- values[[1L]]
  }
  result <- with_references()
  # A function such as factor(floor(x / 10)) can lack a level at the mean or one SD from it.
  # The settings are then one value for each of its levels.
  data <- bt_grid(result, term)
  observed <- list()
  for (d in c(list(design), others)) for (label in setdiff(names(d$levels), .averaged_factors(d, columns))) {
    read <- d$transforms[[label]]$sources
    if (!any(vapply(read, function(v) is.null(references[[v]]$values), NA))) next
    has_levels <- tryCatch({
      settings <- unique(data[read])
      for (i in seq_len(nrow(settings))) {
        row <- .marginal_design_spec(d, settings[i, , drop = FALSE], read)
        bt_design_at(row$design, row$data, average = setdiff(names(row$design$levels), label))
      }
      TRUE
    }, BayesTools_design_level = function(e) FALSE)
    if (!has_levels) for (v in read) if (is.null(references[[v]]$values)) {
      observed[[v]] <- sort(unique(c(observed[[v]], d$references[[v]]$examples[[label]])))
    }
  }
  for (v in names(observed)) references[[v]]$values <- observed[[v]]
  with_references()
}

# One cell declaration drives coefficient, prior, plot and point-density
# projections. Treatment reference levels are structural zero contributions
# in an interaction with an exchangeable factor. They still have labels,
# assigned mass and a place in the complete grid.
.term_cells <- function(d, term, keep_reference = FALSE) {
  axes <- strsplit(term, ":", fixed = TRUE)[[1L]]
  factors <- intersect(axes, names(d$levels))
  if (!length(factors)) {
    # poly(x, 2) has the coefficients poly(x, 2)[1] and poly(x, 2)[2]
    if (sum(d$terms == term) < 2L) return(NULL)
    tc <- BayesTools::bt_term_cells(d, term, keep_reference = keep_reference)
    return(list(block = tc$block, labels = tc$labels, level = tc$labels, cells = tc$cells, rows = tc$rows))
  }
  tc <- BayesTools::bt_term_cells(d, term, keep_reference = keep_reference)
  n_rows <- nrow(tc$rows)
  lv_per_row <- vapply(seq_len(n_rows), function(r) {
    sub <- tc$cells[tc$cells$row == r & tc$cells$predictor %in% factors, , drop = FALSE]
    sub <- sub[order(sub$axis), , drop = FALSE]
    paste(sub$level, collapse = ",")
  }, character(1L))
  # f[b]:poly(x, 2)[1] and f[b]:poly(x, 2)[2] have the same level
  if (anyDuplicated(lv_per_row)) lv_per_row <- tc$labels
  list(block = tc$block, labels = tc$labels, level = lv_per_row, cells = tc$cells, rows = tc$rows)
}

# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' A coefficient or factor cell in the requested basis
#'
#' Builds the linear contrasts used for tables, plots and hypotheses.
#'
#' @section Model and estimand of a reported term:
#' Let \eqn{B\beta} be the coefficients in the requested predictor units,
#' so that \eqn{X_{\rm requested} B\beta=X_{\rm fit}\beta}.
#' For term \eqn{t}, let \eqn{S_t} select its rows and \eqn{C_t} map its
#' contrast coordinates to named cells. The reported vector is
#' \eqn{C_t S_t B\beta} before any contribution multipliers.
#'
#' @section Derivation:
#' 1. Use `basis` equal to the identity for fitted coordinates, otherwise
#'    `.reporting()` has the map to original units, also with rows of terms that the formula leaves out.
#'    Selecting `index` gives \eqn{S_t B}. A standalone SD uses weight one.
#' 2. `.term_cells()` obtains `block` from `BayesTools::bt_term_cells()`
#'    for the design and term, retaining references when requested or
#'    needed for centered contrasts. Left multiplication expands cells.
#'    An absent block leaves the selected coordinates unchanged.
#' 3. `.target()` uses the appropriate location or log-SD design and its
#'    coefficient IDs, or selects a direct random coordinate with unit
#'    weight. `.display()` projects the resulting rows with
#'    `.mapped_projection()` and marks fixed zero marginal rows included.
#'
#' @section What must not change:
#' A treatment reference may be a structural zero. Keep its label when
#' testing a whole factor. An interaction can move a lower-order coefficient
#' on changing the origin.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' `tests/testthat/test-restored-behaviour.R`
#' @noRd
.term_matrix <- function(a, term, standardized = FALSE, d = a$design, keep_reference = FALSE) {
  if (term == "tau" && identical(d, a$design) && !"tau" %in% d$terms) {
    return(matrix(1, 1L, 1L, dimnames = list("tau", "tau")))
  }
  if (standardized && !term %in% d$terms) {
    .invalid(if (term == "intercept") "The formula has no intercept. Select 'intercept' with standardized_coefficients = FALSE for its value in original units." else
      paste0("The formula leaves out ", term, ". Select it with standardized_coefficients = FALSE for its value in original units."))
  }
  reporting <- .reporting(a, d, standardized)
  W <- reporting$basis[reporting$design$terms == term, , drop = FALSE]
  cells <- .term_cells(reporting$design, term, keep_reference)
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

# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Correlation coordinates and defined draws
#'
#' Checks whether a fitted correlation represents the requested axes.
#'
#' @section Model and estimand of a random coefficient correlation:
#' For random coefficients with covariance \eqn{G}, a change of basis
#' \eqn{B} gives covariance \eqn{H=BGB^\top}. The correlation of axes
#' \eqn{i,j} is \eqn{H_{ij}/\sqrt{H_{ii}H_{jj}}} where both variances
#' are positive. A variance allocation called `rho` instead describes a
#' fraction of a positive total.
#'
#' @section Derivation:
#' 1. In a two-axis unrestricted block, positive diagonal rescalings cancel
#'    in the ratio. An off-diagonal entry in the principal part of
#'    the map to original units mixes coordinates. Flag this case for `.target()`.
#'    A separate derived intercept does not change the original slope axes.
#' 2. `.axis_correlation_event()` intersects `.root_positive_event()`
#'    masks for the two axes of an unrestricted pair, following `sd_index`
#'    for shared SDs. With no identified pair it checks all axes.
#'    For a shared structured parameter it uses the union of positive axes.
#' 3. `.structured_correlation_event()` otherwise checks the component
#'    root or `.tau_positive_event()`. For a two-block allocation,
#'    `.correlation_defined()` requires positive total SD and all declared
#'    switches on. The cluster inclusion condition is supplied separately
#'    by `.cluster_allocation_event()`.
#'
#' @section What must not change:
#' Use declared zero branches. A correlation outside its domain has no
#' value. Nonlinear tests in original units go through `.scalar_target()`.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' `tests/testthat/test-hypothesis-allocations.R`
#' @noRd
.transformed_correlation <- function(a, id) {
  plan <- a$mv$structure
  !is.null(id) && identical(.random_id(a, id), plan$cor_id) && !is.null(plan$cor_id) &&
    .pair_label(plan, plan$cor_label) %in% .projected_labels(plan, FALSE)
}

.axis_correlation_event <- function(a, plan, field = NULL) {
  ids <- plan$axis_ids
  quantity <- if (!is.null(field)) .any_quantities(plan, field %in% names(.any_quantities(plan)))[[.pair_label(plan, field)]]
  if (!is.null(quantity) && quantity$type != "sd") {
    # Both effects vary, each through at least one of the SDs behind it
    return(Reduce("&", lapply(list(quantity$left, quantity$right), function(weights) {
      own <- unique(plan$sd_index[colSums(weights != 0) > 0])
      Reduce("|", lapply(ids[own], function(id) .root_positive_event(a, id)))
    })))
  }
  if (identical(plan$type, "us")) {
    if (is.null(plan$cor_id)) {
      idx <- if (!is.null(field)) .cpc_labels(plan)[field] else NA_integer_
      pair <- if (!is.na(idx)) plan$pairs[idx, ] else seq_along(ids)
    } else {
      pair <- c(1L, 2L)
    }
    ax_ids <- if (length(plan$units)) unique(ids[plan$sd_index[pair]]) else ids[pair]
    return(Reduce("&", lapply(ax_ids, function(id) .root_positive_event(a, id))))
  }
  Reduce("|", lapply(ids, function(id) .root_positive_event(a, id)))
}

.structured_correlation_event <- function(a, field = NULL) {
  if (is.null(a$events)) return(logical())
  if (length(a$mv$structure$axis_ids)) return(.axis_correlation_event(a, a$mv$structure, field))
  if (!is.null(a$component_scale)) {
    return(.root_positive_event(a, a$component_scale$roots[[1L]]$id))
  }
  .tau_positive_event(a)
}

.correlation_defined <- function(a, id) {
  # the allocation between and within clusters has no value without heterogeneity
  if (identical(id, "rho") && is.null(a$mv) && !is.null(a$cluster) && !is.null(a$events)) return(.tau_positive_event(a))
  if (identical(id, "rho") && length(a$mv$blocks) == 2L) {
    if (length(a$mv$switches)) {
      return(.tau_positive_event(a) &
             rowSums(a$events[, a$mv$switches, drop = FALSE]) == length(a$mv$switches))
    }
    return(.tau_positive_event(a))
  }
  if (is.null(a$mv$structure$cor_id) || !identical(id, a$mv$structure$cor_id)) return(NULL)
  .structured_correlation_event(a)
}

.target <- function(object, parameter, standardized = FALSE, level = FALSE,
                    component = "auto", keep_reference = FALSE, allow_prior = FALSE) {
  a <- .analysis(object, allow_prior)
  marginal <- inherits(object, "marginal_means.brma")
  if (is.null(parameter)) parameter <- if (marginal) object$terms[1L] else a$design$terms[1L]
  if (!is.character(parameter) || length(parameter) != 1L || is.na(parameter)) .invalid("Select a single term.")
  column <- if (!marginal) .find_column(a, parameter, standardized, component)
  if (!is.null(column)) return(.column_target(object, parameter, column, standardized, allow_prior))
  if (!marginal && !is.null(a$component_scale)) {
    reference <- .scale_reference(a, parameter)
    if (!is.null(reference) && reference$term != "intercept") {
      if (!component %in% c("scale", "auto")) .invalid("Use the scale component for a scale predictor.")
      d <- reference$root$design
      map <- .term_matrix(a, reference$term, standardized, d, keep_reference)
      tc <- .term_cells(.reporting(a, d, standardized)$design, reference$term, keep_reference)
      return(list(weights = map[, reference$root$ids, drop = FALSE], gate = if (reference$term %in% d$terms) reference$key,
                  term = reference$term, component = "scale", design = d, defined = .partial_rows(.scale_rows(a, reference$root)),
                  condition_text = if (!is.null(.partial_rows(.scale_rows(a, reference$root)))) {
                    .scale_condition(a, paste0("tau(", .scale_root_label(a, reference$root), ")"), if (reference$term %in% d$terms) reference$key, parameter)
                  },
                  cells = if (!is.null(tc)) tc$cells else NULL))
    }
    if (parameter %in% c("tau", "tau2", "tau_total", "tau2_total", "heterogeneity", "log_tau_intercept")) {
      .density_stop("The model has separate scale roots. Choose a named SD or log-SD intercept.", kind = "method")
    }
  }
  id <- if (!marginal && component %in% c("auto", "random")) .random_id(a, parameter)
  if (!marginal && !is.null(id)) {
    if (component == "auto" && parameter %in% .term_names(a)) {
      stop(errorCondition(paste0("Ambiguous term '", parameter, "'. Specify component = 'mods' or component = 'random'."),
                          call = NULL, class = c("BayesTools_hypothesis_ambiguous", "BayesTools_hypothesis_statement", "RoBMA_error")))
    }
    if (!standardized && .transformed_correlation(a, id)) {
      .density_stop("The original-scale correlation depends on other covariance parameters. Use standardized_coefficients = TRUE to test the fitted correlation.",
                    kind = "method")
    }
    gate <- a$fit$model$groups[[id]]
    target <- list(weights = matrix(1, 1, 1, dimnames = list(parameter, id)),
                   gate = gate, term = parameter, component = "random",
                   defined = .correlation_defined(a, id))
    if (is.null(a$mv)) {
      target$given <- .cluster_allocation_event(a)
      text <- .tau_positive_text(a)
      if (!is.null(text) && !is.null(a$nulls$rho)) text <- paste(text, "and inclusion of rho")
      target$condition_text <- text
    }
    return(target)
  }
  if (component == "random") .invalid("Select a declared random-effect target.")
  if (parameter == "log_tau_intercept") .unsupported("A logarithmic intercept test", "Use tau on the fitted SD scale.")
  explicit_scale <- FALSE
  exact_loc <- if (marginal) parameter %in% object$terms else parameter %in% .term_names(a)
  exact_scale <- !marginal && parameter %in% setdiff(.term_names(a, a$scale), "intercept")
  if (startsWith(parameter, "scale:")) {
    if (!component %in% c("auto", "scale")) .invalid("The requested term belongs to the scale model.")
    parameter <- substring(parameter, 7L)
    component <- "scale"
    explicit_scale <- TRUE
  } else if (startsWith(parameter, "log_tau_") &&
             !(component == "scale" && exact_scale) &&
             !(component %in% c("mods", "location") && exact_loc) &&
             !(component == "auto" && (exact_loc || exact_scale))) {
    if (!component %in% c("auto", "scale")) .invalid("The requested term belongs to the scale model.")
    parameter <- substring(parameter, 9L)
    component <- "scale"
    explicit_scale <- TRUE
  } else if (startsWith(parameter, "mu_") &&
             !(component == "scale" && exact_scale) &&
             !(component %in% c("mods", "location") && exact_loc) &&
             !(component == "auto" && (exact_loc || exact_scale))) {
    if (component == "scale") .invalid("The requested term belongs to the location model.")
    parameter <- substring(parameter, 4L)
    component <- "mods"
  }
  parameter <- BayesTools::bt_term_label(parameter)
  scale <- !marginal && parameter %in% setdiff(.term_names(a, a$scale), "intercept")
  if (scale && parameter %in% .term_names(a) && component == "auto") {
    stop(errorCondition(paste0("Ambiguous term '", parameter, "'. Specify 'mu_", parameter,
      "' or 'log_tau_", parameter, "' or select component."), call = NULL,
      class = c("BayesTools_hypothesis_ambiguous", "BayesTools_hypothesis_statement", "RoBMA_error")))
  }
  if ((scale && component == "auto" && !parameter %in% c("tau", "heterogeneity")) ||
      (component == "scale" && (explicit_scale || !parameter %in% c("tau", "heterogeneity")))) {
    if (!scale) .invalid("Specify a slope in the scale model or use tau for the SD.")
    map <- .term_matrix(a, parameter, standardized, a$scale, keep_reference)
    map <- map[, a$scale$terms != "intercept", drop = FALSE]
    tc <- .term_cells(.reporting(a, a$scale, standardized)$design, parameter, keep_reference)
    return(list(weights = map, gate = if (parameter %in% a$scale$terms) paste0("scale:", parameter), term = parameter,
                component = "scale", defined = .partial_rows(.scale_rows(a)),
                condition_text = if (!is.null(.partial_rows(.scale_rows(a)))) {
                  .scale_condition(a, "tau", if (parameter %in% a$scale$terms) paste0("scale:", parameter), paste0("scale:", parameter))
                }, cells = if (!is.null(tc)) tc$cells else NULL))
  }
  term <- .term(a, parameter)
  scalar_tau <- term == "tau" && !(component == "mods" && "tau" %in% .term_names(a))
  if (marginal && !term %in% object$terms) .invalid("This term is absent from the marginal result.")
  if (marginal || level) {
    grid <- .grid(a, term)
    cells_meta <- grid$cells
    if (marginal && !is.null(object$levels)) {
      selected <- match(object$levels, grid$labels)
      if (anyNA(selected)) .invalid("A requested level is absent from the marginal result.")
      grid$data <- grid$data[selected, , drop = FALSE]
      grid$matrix <- grid$matrix[selected, , drop = FALSE]
      if (!is.null(cells_meta)) {
        sub_c <- cells_meta[cells_meta$row %in% selected, , drop = FALSE]
        sub_c$row <- match(sub_c$row, selected)
        cells_meta <- sub_c[order(sub_c$row, sub_c$axis), , drop = FALSE]
      }
    }
    map <- .map_contributions(a, grid$matrix)
    return(c(map, list(data = grid$data, cells = cells_meta,
                       gate = NULL, term = term, component = "location")))
  }
  map <- list(weights = .term_matrix(a, term, standardized, keep_reference = keep_reference))
  added <- !scalar_tau && !term %in% a$design$terms
  if (added) map <- .map_contributions(a, map$weights) else
    if (!standardized && !scalar_tau) map <- .map_contributions(a, map$weights, term)
  tc <- if (!scalar_tau && term != "intercept") .term_cells(.reporting(a, a$design, standardized)$design, term, keep_reference)
  c(map, list(gate = if (!added) term, term = term, component = if (scalar_tau) "heterogeneity" else "location",
              cells = if (!is.null(tc)) tc$cells else NULL))
}

# The draws with a value, or NULL if all have one
# Model and estimand in `.inclusion_scope()`.
.partial_rows <- function(rows) if (length(rows) && !all(rows)) rows

# Model and estimand in `.inclusion_scope()`.
.scale_condition <- function(a, sd, gate, label) {
  paste0("positive ", sd, if (!is.null(gate) && gate %in% names(a$fit$model$gates)) paste0(" and inclusion of ", label))
}

.display <- function(object, parameter, conditional = FALSE, standardized = FALSE, component = NULL) {
  a <- .analysis(object)
  # Internal callers pass resolved location terms, never ambiguous formula names.
  if (is.null(component)) component <- if (parameter %in% .term_names(a)) "mods" else "auto"
  target <- .target(object, parameter, standardized, component = component)
  projection <- .mapped_projection(a, target$weights, conditional, target$gate, target$dynamic)
  if (identical(target$component, "scale")) {
    projection$defined <- target$defined
    if (!is.null(target$defined)) projection$values[!target$defined, ] <- NA_real_
  } else if (!is.null(target$defined) && !all(target$defined)) {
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

# The test of every marginal mean, which "." refers to in the statement
.marginal_test <- function(options) {
  known <- c("hypothesis", "conditional", "density_method", "density_control")
  if (!is.list(options) || length(options) && (is.null(names(options)) || anyDuplicated(names(options)) || !all(names(options) %in% known))) {
    .invalid(paste0("Use a list of ", paste0("'", known, "'", collapse = ", "), " for 'hypothesis_control'."))
  }
  statement <- .chart_or(options$hypothesis, ". = 0")
  if (!is.character(statement) || length(statement) != 1L || is.na(statement) || !nzchar(trimws(statement))) {
    .invalid("Use one hypothesis string, such as '. = 0', for the marginal means. Test more hypotheses with hypothesis().")
  }
  tokens <- function(pattern) {
    tryCatch(BayesTools::bt_tokens(statement, pattern)$op, BayesTools_hypothesis_statement = function(e) .invalid(conditionMessage(e)))
  }
  if (length(tokens("\\s+vs\\s+")) > 1L) .invalid("Compare at most two hypotheses about the marginal means.")
  if (!length(tokens("(?<![[:alnum:]_.\\]])[.](?![[:alnum:]_.\\[(])"))) {
    .invalid("Refer to the marginal mean with '.' in the hypothesis, such as '. = 0'.")
  }
  method <- .density_method(.chart_or(options$density_method, RoBMA.get_option("default_density_method.hypothesis")))
  list(hypothesis = trimws(statement), conditional = .flag(.chart_or(options$conditional, TRUE), "conditional"),
       density_method = method, density_control = .density_controls(method, options$density_control))
}

# Former arguments of marginal_means(), of which the null value could be unnamed
.removed_marginal_arguments <- function(...) {
  if (!...length()) return(invisible(NULL))
  names <- names(substitute(list(...)))[-1L]
  if (is.null(names)) names <- ""
  removed <- intersect(c("null_hypothesis", "normal_approximation", "density_method", "density_control"), names)
  if (!length(removed) && !"" %in% names) return(invisible(NULL))
  method <- if ("density_control" %in% removed) "\"qCMDE\"" else if ("normal_approximation" %in% removed) "\"normal\"" else if ("density_method" %in% removed) "\"KDE\""
  example <- c(if ("null_hypothesis" %in% removed || !length(removed)) "hypothesis = \". = 0\"", if (length(method)) paste("density_method =", method),
               if ("density_control" %in% removed) "density_control = list(samples = 1000)")
  .invalid(paste0(if (!length(removed)) "Name the arguments of marginal_means()" else paste0("marginal_means() no longer has the argument", if (length(removed) > 1L) "s",
                                                                                      " ", paste0("'", removed, "'", collapse = ", ")),
                  ". Specify the test in 'hypothesis_control', such as hypothesis_control = list(", paste(example, collapse = ", "), ").",
                  if (any(c("density_method", "density_control") %in% removed)) " Select the density estimator of a plot in plot()."))
}

marginal_means.brma <- function(object, hypothesis_control = list(), ..., n_samples = 10000, output_measure = NULL, transform = NULL,
                                bf = NULL, parameter = NULL, type = NULL, levels = NULL) {
  a <- .analysis(object)
  .removed_marginal_arguments(...)
  .no_dots(...)
  if (!.positive(n_samples) || !is.null(dim(n_samples)) || n_samples < 2 ||
      n_samples != floor(n_samples) || n_samples > .Machine$integer.max) {
    .invalid("Use a whole number of at least two for 'n_samples'.")
  }
  .effect_transform(0, a$measure, output_measure, transform)
  test <- .marginal_test(hypothesis_control)
  if (is.null(parameter)) parameter <- unique(a$design$terms)
  if (is.null(bf)) bf <- a$averaged
  if (is.null(type)) type <- "averaged"
  if (length(type) != 1L || !type %in% c("averaged","conditional") ||
      !length(parameter) || anyDuplicated(parameter) || !all(parameter %in% a$design$terms)) {
    .invalid("Unknown marginal term or conditioning type.")
  }
  if (.averages_spikes(a)) type <- "averaged"
  if (!is.null(levels)) {
    if (length(parameter) != 1L || !length(levels) || anyNA(levels) || anyDuplicated(levels)) {
      .invalid("Select distinct levels of one marginal term.")
    }
    grid <- .grid(a, parameter)
    if (is.numeric(levels)) {
      if (!all(levels %in% seq_along(grid$labels))) .invalid("Unknown marginal level index.")
      levels <- grid$labels[levels]
    } else {
      if (is.factor(levels) || is.logical(levels)) levels <- as.character(levels)
      if (!is.character(levels)) .invalid("Unknown marginal level.")
      idx <- vapply(levels, function(lv) {
        hit <- match(lv, grid$labels)
        if (!is.na(hit)) return(hit)
        own <- grid$cells$role != "marginal_mean"
        key <- vapply(split(grid$cells$level[own], grid$cells$row[own]), paste, "", collapse = ",")
        hit <- which(key == lv)
        if (length(hit) == 1L) return(hit)
        tryCatch(as.integer(BayesTools::bt_resolve_cell(if (grepl("[", lv, fixed = TRUE)) lv else paste0(parameter, "[", lv, "]"), grid$cells)),
                 BayesTools_cell_error = function(e) NA_integer_)
      }, integer(1L))
      if (anyNA(idx)) .invalid("Unknown marginal level.")
      levels <- grid$labels[idx]
      if (anyDuplicated(levels)) .invalid("Select distinct levels of one marginal term.")
    }
  }
  bt_record("marginal_means.brma", list(schema = 2L, analysis = a, terms = parameter,
    test = test, type = type, bf = .flag(bf, "bf"),
    levels = levels,
    output_measure = output_measure, transform = transform))
}

marginal_grid <- function(object, parameter) {
  a <- .analysis(object)
  grid <- .target(object, parameter, level = TRUE, component = "mods")
  if (length(.averaged_factors(a$design, a$design$sources[[parameter]]))) {
    .unsupported("A single prediction row for an average over nuisance levels")
  }
  list(data = grid$data, draws = .mapped_projection(a, grid$weights, dynamic = grid$dynamic)$values)
}

# 'columns' are those of the term, whose values determine the factors made from them.
# Model and estimand in .marginal_design_matrix().
.marginal_design_spec <- function(d, row_data, columns) {
  if (!length(d$variables)) {
    return(list(design = d, data = data.frame(row.names = 1L), average = character(), logical_values = list()))
  }
  cols <- list()
  average <- character()
  logical_values <- list()
  levels_only <- character()
  averaged <- .averaged_factors(d, columns)
  for (v in names(d$levels)) {
    if (!is.null(d$transforms[[v]])) {
      # A factor made from predictors, such as cut(x, 3), follows from their values.
      if (!v %in% averaged) next
      levels_only <- c(levels_only, v)
    } else {
      value <- if (v %in% names(row_data)) row_data[[v]][1L]
      if (!v %in% averaged && !is.numeric(value) && as.character(value) %in% d$levels[[v]]) {
        cols[[v]] <- factor(as.character(value), levels = d$levels[[v]])
        next
      }
    }
    cols[[v]] <- factor(d$levels[[v]][1L], levels = d$levels[[v]])
    average <- c(average, v)
  }
  for (v in setdiff(d$inputs, names(cols))) {
    default <- .training_mean(d, v)
    values <- d$references[[v]]$values
    if (is.null(default)) default <- values[1L]
    value <- if (v %in% names(row_data) && v %in% columns) row_data[[v]][1L]
    if (is.logical(values) && (is.null(value) || is.numeric(value))) {
      # I(z * flag) needs a logical flag, and the row its mean or a number of the location.
      cols[[v]] <- FALSE
      logical_values[[v]] <- if (is.null(value)) default else as.double(value)
      next
    }
    if (is.logical(values)) {
      cols[[v]] <- as.logical(as.character(value))
      next
    }
    if (is.numeric(default)) {
      if (!is.numeric(value) || !is.finite(value)) value <- NULL else value <- as.double(value)
    }
    cols[[v]] <- if (is.null(value)) default else value
  }
  if (length(levels_only)) {
    # The averages need rows with given levels of such a factor.
    fields <- as.list.environment(d)
    fields$transforms <- fields$transforms[setdiff(names(fields$transforms), levels_only)]
    fields$inputs <- c(fields$inputs, levels_only)
    d <- bt_record("bt_design", fields)
  }
  list(design = d, data = as.data.frame(cols, stringsAsFactors = FALSE, optional = TRUE), average = average,
       logical_values = logical_values)
}

# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Scale and random design rows at a location setting
#'
#' Constructs a row for a model whose coding can differ from the location model.
#'
#' @section Model and estimand of a matched design row:
#' For a location grid setting, retain its active predictors, hold other
#' numeric inputs at training means and give other factor levels equal weight.
#' A logical column that only functions read, such as `I(z * flag)`, has its training mean \eqn{x} and the row
#' \eqn{(1-x)X_{\rm FALSE}+xX_{\rm TRUE}}.
#'
#' @section Derivation:
#' 1. `columns` are the data columns that the term reads, such as `x` for `log(x)`.
#'    `.marginal_design_spec()` sets them to the values in `row_data` and evaluates the
#'    predictors of `d` from them. Other numeric columns are at their training means.
#'    `.averaged_factors()` selects the other factors for `average`, by the same rule as in
#'    `.grid()`, and the means of logical columns are in `logical_values`.
#' 2. A factor of `average` that a function also reads, as in `flag + I(z * flag)`, needs the rows of
#'    all levels with equal weight. The function has no contrast that `bt_design_at()` could average.
#' 3. Expand one logical column at a time. Distributivity gives products
#'    of the interpolation weights for interactions. At each leaf,
#'    `BayesTools::bt_design_at()` evaluates `d` at `df` with `average`.
#'    For an SD regression `.marginal_design_sd()` enumerates nuisance
#'    levels itself to apply the exponential before averaging.
#'
#' @section What must not change:
#' The location and the heterogeneity of a row use the same values of the data columns,
#' whatever functions of them each formula has. Outside of its own term, a logical
#' predictor that is a factor in one formula and only part of a function such as
#' `I(z * flag)` in the other one is an exception: the first gives its levels equal weight,
#' the second uses its training mean.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' `tests/testthat/test-marginal-pi.R`
#' @noRd
.marginal_design_matrix <- function(d, df, average = character(), logical_values = list()) {
  read <- .function_factors(d, average)
  if (length(read)) {
    levels <- d$levels[[read[1L]]]
    rows <- lapply(levels, function(level) {
      df[[read[1L]]] <- factor(level, levels = levels)
      .marginal_design_matrix(d, df, setdiff(average, read[1L]), logical_values)
    })
    return(Reduce(`+`, rows) / length(levels))
  }
  if (!length(logical_values)) return(bt_design_at(d, df, average = average))
  v <- names(logical_values)[1L]
  rest <- logical_values[-1L]
  df0 <- df; df0[[v]] <- FALSE
  df1 <- df; df1[[v]] <- TRUE
  x <- logical_values[[v]]
  (1 - x) * .marginal_design_matrix(d, df0, average, rest) +
    x * .marginal_design_matrix(d, df1, average, rest)
}

# The factors that functions of the formula also read
# Model and estimand in `.marginal_design_matrix()`.
.function_factors <- function(d, factors) {
  factors[factors %in% unlist(lapply(d$transforms, `[[`, "sources")) & !factors %in% names(d$transforms)]
}

.marginal_avg_components <- function(col_mat, avg) {
  m <- length(avg)
  if (m <= 1L) return(as.list(avg))
  present <- col_mat[, avg, drop = FALSE] > 0L
  adj <- crossprod(present) > 0L
  seen <- logical(m)
  comps <- list()
  for (start in seq_len(m)) {
    if (seen[start]) next
    queue <- start
    seen[start] <- TRUE
    head <- 1L
    while (head <= length(queue)) {
      u <- queue[head]
      head <- head + 1L
      nbrs <- which(adj[u, ] & !seen)
      if (length(nbrs)) {
        seen[nbrs] <- TRUE
        queue <- c(queue, nbrs)
      }
    }
    comps[[length(comps) + 1L]] <- avg[sort(queue)]
  }
  comps
}

# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Mean heterogeneity SD over nuisance levels
#'
#' Evaluates one scale root per posterior draw at the marginal setting.
#'
#' @section Model and estimand of a marginal scale regression:
#' For base SD \eqn{b\ge 0}, log-scale slopes \eqn{\alpha} and design
#' row \eqn{z_l} at nuisance cell \eqn{l}, the conditional SD is
#' \eqn{b\exp(z_l^\top\alpha)}. Over the Cartesian product of declared
#' levels, each cell has weight \eqn{1/N}. The SD used for prediction is
#' \deqn{\bar\tau=\frac{b}{N}\sum_{l=1}^N \exp(z_l^\top\alpha).}
#'
#' @section Derivation:
#' 1. `.marginal_design_spec()` supplies `avg`. With no averaged factors,
#'    `.marginal_design_matrix()` gives the single row and `eta` its dot
#'    product with `draws` in columns `ids`. No slopes leaves `base`.
#' 2. For factors in `avg`, `.marginal_avg_components()` connects two
#'    factors if both appear in a column of the predictor. Each column
#'    is therefore constant over the grid (`fixed_ids`) or belongs to
#'    one connected component. Write the predictor as
#'    \eqn{\eta_0+\sum_c\eta_c(l_c)} with \eqn{N=\prod_c N_c}.
#'    Expanding a product of sums gives
#' \deqn{\bar\tau=b\exp(\eta_0)\prod_c\left[\frac{1}{N_c}\sum_{l_c}\exp\{\eta_c(l_c)\}\right].}
#' 3. `strides` enumerates every level tuple once per component.
#'    For each chunk and draw, subtract the maximum \eqn{m} before
#'    exponentiating. Then `chunk_lse` is
#'    \eqn{m+\log\sum_{l_c\ {\rm in\ chunk}}\exp(\eta_c(l_c)-m)}.
#'    Combine chunk sums on the log scale in `acc_lse`. Subtract
#'    \eqn{\log N_c} (`log(total_c)`) and add to `log_scale`.
#' 4. Multiply `base` by the exponential of `log_scale`. Set log shifts
#'    to zero where the base is structurally zero.
#'
#' @section What must not change:
#' Average SDs after exponentiation. Keep interacting factors together
#' and preserve zeros. The factorization uses uniform grid weights and
#' requires no independence assumption on the posterior slopes.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' * `maths/checks/marginal-variance.wl`
#' * `tests/testthat/test-maths-marginal-means.R`
#' * `tests/testthat/test-marginal-pi.R`
#' @noRd
.marginal_design_sd <- function(draws, d, base, ids, row_data, columns) {
  if (!length(ids)) return(as.numeric(base))
  spec <- .marginal_design_spec(d, row_data, columns)
  d <- spec$design
  n_draws <- nrow(draws)
  avg <- spec$average
  if (!length(avg)) {
    X <- .marginal_design_matrix(d, spec$data, logical_values = spec$logical_values)
    eta <- as.numeric(draws[, ids, drop = FALSE] %*% X[1L, ids])
    eta[base == 0] <- 0
    values <- base * exp(eta)
    if (any(!is.finite(values) | values < 0 | (values == 0 & base > 0))) {
      .invalid("The fitted SD is outside representable range.")
    }
    return(values)
  }
  col_mat <- d$columns[ids, , drop = FALSE]
  for (v in .function_factors(d, avg)) for (label in names(d$transforms)) {
    if (v %in% d$transforms[[label]]$sources && label %in% colnames(col_mat)) col_mat[, v] <- pmax(col_mat[, v], col_mat[, label])
  }
  dep_any <- rowSums(col_mat[, avg, drop = FALSE] > 0L) > 0L
  fixed_ids <- ids[!dep_any]
  log_scale <- numeric(n_draws)
  if (length(fixed_ids)) {
    X_base <- .marginal_design_matrix(d, spec$data, logical_values = spec$logical_values)
    log_scale <- as.numeric(draws[, fixed_ids, drop = FALSE] %*% X_base[1L, fixed_ids])
  }
  comps <- .marginal_avg_components(col_mat, avg)
  chunk_size <- 2048L
  for (vars_c in comps) {
    ids_c <- ids[rowSums(col_mat[, vars_c, drop = FALSE] > 0L) > 0L]
    if (!length(ids_c)) next
    dims <- lengths(d$levels[vars_c])
    total_c <- prod(as.numeric(dims))
    strides <- c(1, cumprod(as.numeric(dims[-length(dims)])))
    acc_lse <- rep(-Inf, n_draws)
    pos <- 0
    while (pos < total_c) {
      n_chunk <- as.integer(min(chunk_size, total_c - pos))
      idx <- pos + seq_len(n_chunk) - 1
      grid_c <- spec$data[rep(1L, n_chunk), , drop = FALSE]
      for (k in seq_along(vars_c)) {
        v <- vars_c[k]
        lv_idx <- as.integer(floor(idx / strides[k]) %% dims[k]) + 1L
        grid_c[[v]] <- factor(d$levels[[v]][lv_idx], levels = d$levels[[v]])
      }
      rownames(grid_c) <- NULL
      X_c <- .marginal_design_matrix(d, grid_c, logical_values = spec$logical_values)
      eta_c <- draws[, ids_c, drop = FALSE] %*% t(X_c[, ids_c, drop = FALSE])
      eta_c[base == 0, ] <- 0
      if (any(!is.finite(eta_c))) .invalid("The fitted SD is outside representable range.")
      row_max <- eta_c[cbind(seq_len(n_draws), max.col(eta_c, ties.method = "first"))]
      chunk_lse <- row_max + log(rowSums(exp(eta_c - row_max)))
      if (pos == 0) {
        acc_lse <- chunk_lse
      } else {
        hi <- pmax(acc_lse, chunk_lse)
        acc_lse <- hi + log(exp(acc_lse - hi) + exp(chunk_lse - hi))
      }
      pos <- pos + n_chunk
    }
    log_scale <- log_scale + (acc_lse - log(total_c))
  }
  log_scale[base == 0] <- 0
  values <- base * exp(log_scale)
  if (any(!is.finite(values) | values < 0 | (values == 0 & base > 0))) {
    .invalid("The fitted SD is outside representable range.")
  }
  values
}

.marginal_group_scale <- function(spec, row_data, active_vars) {
  if (is.null(spec) || is.null(spec$R)) return(1)
  if (!length(spec$columns) || !all(spec$columns %in% active_vars) || !all(spec$columns %in% names(row_data))) {
    return(1)
  }
  group <- .prediction_group(spec, row_data)
  if (!is.na(.covariance_rows(group, rownames(spec$R))[as.integer(group)[1L]])) {
    return(as.numeric(.group_kernel(group, spec$R, spec$scaling)[1L, 1L]))
  }
  sc <- spec$scaling
  if (is.logical(sc)) sc <- as.integer(sc)
  if (is.numeric(sc) && length(sc) == 1L && !is.na(sc) && sc %in% 0:3) {
    sc <- c("none", "cor", "cor0", "cov0")[sc + 1L]
  }
  if (identical(sc, "cor") || identical(sc, "cor0")) {
    return(1)
  }
  NULL
}

# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Random coefficient weights for a marginal setting
#'
#' Selects the random design to use in the predictive variance.
#'
#' @section Model and estimand of the marginal random design:
#' For a new random vector \eqn{b} with covariance \eqn{G}, the random
#' contribution at the averaged design is \eqn{q^\top b}. For a formula
#' design \eqn{q} is the average design row. For indexed coefficients it
#' averages the coordinates compatible with the active indices.
#' Not stated for a partially specified multi-axis index with missing
#' combinations. The implementation weights only matching fitted cells.
#'
#' @section Derivation:
#' 1. For a formula use `.marginal_design_spec()` and
#'    `.marginal_design_matrix()` with the averaged factors. For an index
#'    take the set \eqn{A} of fitted cells matching every active axis,
#'    or all cells if none is active. Average their unit vectors to obtain
#' \deqn{q_i=\frac{\mathbf{1}\{i\in A\}}{|A|}.}
#' 2. For a single matched index this selects one coordinate.
#'    With no match and all axes specified, homogeneous CS, AR and CAR
#'    have a common diagonal variance, so the first coordinate suffices.
#'    Other unmatched designs return `NULL`.
#'
#' @section What must not change:
#' The same vector \eqn{b} contributes across the averaged levels.
#' Their covariances enter `.marginal_scale()`.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' `tests/testthat/test-marginal-pi.R`
#' @noRd
.marginal_plan_q <- function(plan, spec, row_data, columns) {
  if (!is.null(plan$design)) {
    dspec <- .marginal_design_spec(plan$design, row_data, columns)
    return(as.numeric(.marginal_design_matrix(dspec$design, dspec$data,
                                              average = dspec$average,
                                              logical_values = dspec$logical_values)))
  }
  axes <- spec$axis
  n_levels <- length(spec$levels)
  active <- intersect(axes, intersect(columns, names(row_data)))
  if (!length(active)) return(rep(1 / n_levels, n_levels))
  if (length(axes) == 1L) {
    val <- row_data[[axes]][1L]
    if (is.numeric(spec$levels) && is.numeric(val) && is.finite(val)) {
      tol <- 1e-12 * max(1, abs(val), max(abs(spec$levels)))
      hits <- which(abs(spec$levels - val) <= tol)
      hit <- if (length(hits)) hits[1L] else NA_integer_
    } else {
      hit <- match(as.character(val), as.character(spec$levels))
    }
    if (!is.na(hit)) {
      q <- numeric(n_levels)
      q[hit] <- 1
      return(q)
    }
    if (plan$type %in% c("cs", "ar", "car")) {
      q <- numeric(n_levels)
      q[1L] <- 1
      return(q)
    }
    return(NULL)
  }
  keep <- rep(TRUE, n_levels)
  for (v in active) {
    col <- spec$cells[[v]]
    val <- row_data[[v]][1L]
    if (is.numeric(col) && is.numeric(val) && is.finite(val)) {
      tol <- 1e-12 * max(1, abs(val), max(abs(col)))
      keep <- keep & (abs(col - val) <= tol)
    } else {
      keep <- keep & (as.character(col) == as.character(val))
    }
  }
  if (any(keep)) return(as.numeric(keep) / sum(keep))
  if (plan$type %in% c("cs", "ar", "car") && length(active) == length(axes)) {
    q <- numeric(n_levels)
    q[1L] <- 1
    return(q)
  }
  NULL
}

# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Heterogeneity of one new true effect
#'
#' Combines the random blocks for one marginal row, draw by draw.
#'
#' @section Model and estimand of the marginal predictive SD:
#' Given a posterior draw and a grid row, a new true effect has mean
#' \eqn{\mu} and independent centered Gaussian block contributions
#' \eqn{q_j^\top b_j}, with
#' \eqn{\operatorname{Cov}(b_j)=r_j t_j^2 G_j}.
#' Here \eqn{r_j} is the group kernel diagonal, \eqn{t_j} the block
#' scale and \eqn{G_j} the remaining covariance shape. Its SD is
#' \deqn{\tau_*=\sqrt{\sum_j r_j t_j^2 q_j^\top G_j q_j}.}
#' Without explicit blocks use the common SD at the grid setting.
#'
#' @section Derivation:
#' 1. `.marginal_design_sd()` averages each scale regression. A common
#'    root supplies `common_sd` and `.mv_weights()` carries the allocation.
#'    For component roots, use the root SD or, for separate axis SDs,
#'    \eqn{b=(\sum_{i=1}^k b_i^2/k)^{1/2}}. Multiply the resulting
#'    `root_sds` by the square root of the block's `.mv_shares()` entry.
#'    Keep the corresponding shape weights from `.mv_weights()`.
#' 2. `.marginal_group_scale()` uses one without an active known group.
#'    For an active fitted group it takes the diagonal of `.group_kernel()`.
#'    An unseen group has unit diagonal under correlation scaling.
#'    An unknown diagonal or missing random design leaves the interval
#'    unavailable.
#' 3. For each `owner` multiply `shape` by `r_diag` times `block_sd`
#'    squared. An intercept has unit loading. For a structured block
#'    use `.marginal_plan_q()` and expand the quadratic form over
#'    `plan$pairs`, which stores each symmetric pair once.
#' \deqn{q^\top Gq=\sum_i q_i^2G_{ii}+2\sum_{i<k}q_iq_kG_{ik}.}
#' 4. Sum columns for each draw. Check negative totals against
#'    \eqn{10^{-12}\max(1,\sum |\mathrm{shape}|)} before taking the
#'    square root with negative roundoff set to zero.
#'
#' @section What must not change:
#' Use the covariance of the averaged random design. Omit sampling
#' variance and retain the draw order for the location's event mask.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' * `maths/checks/marginal-variance.wl`
#' * `tests/testthat/test-maths-marginal-means.R`
#' * `tests/testthat/test-marginal-pi.R`
#' @noRd
.marginal_scale <- function(a, term, row_data, mv_weights = NULL, mv_shares = NULL) {
  columns <- a$design$sources[[term]]
  if (!length(a$mv$blocks)) {
    base <- as.numeric(a$draws[, "tau"])
    if (is.null(a$scale)) return(base)
    ids <- a$scale$ids[a$scale$terms != "intercept"]
    return(.marginal_design_sd(a$draws, a$scale, base, ids, row_data, columns))
  }
  shape <- if (is.null(mv_weights)) .mv_weights(a, a$draws) else mv_weights
  owner <- .block_owner(a)
  if (!is.null(a$component_scale)) {
    shares <- if (is.null(mv_shares)) .mv_shares(a, a$draws) else mv_shares
    root_sds <- lapply(a$component_scale$roots, function(root) {
      base <- if (length(root$axis_ids)) {
        sqrt(rowMeans(a$draws[, root$axis_ids, drop = FALSE]^2))
      } else as.numeric(a$draws[, root$id])
      .marginal_design_sd(a$draws, root$design, base, root$ids, row_data, columns)
    })
  } else {
    base <- as.numeric(a$draws[, "tau"])
    common_sd <- if (is.null(a$scale)) base else {
      ids <- a$scale$ids[a$scale$terms != "intercept"]
      .marginal_design_sd(a$draws, a$scale, base, ids, row_data, columns)
    }
  }
  for (j in seq_along(a$mv$blocks)) {
    block_sd <- if (!is.null(a$component_scale)) {
      root_sds[[a$component_scale$block_root[j]]] * sqrt(shares[, j])
    } else common_sd
    spec <- a$mv$prediction_groups[[names(a$mv$blocks)[j]]]
    r_diag <- .marginal_group_scale(spec, row_data, columns)
    if (is.null(r_diag)) return(NULL)
    shape[, owner == j] <- shape[, owner == j, drop = FALSE] * (r_diag * block_sd^2)
    plan <- .effect_plan(a, j)
    if (is.null(plan)) next
    q <- .marginal_plan_q(plan, spec, row_data, columns)
    if (is.null(q)) return(NULL)
    i <- plan$pairs[, 1L]
    k <- plan$pairs[, 2L]
    shape[, owner == j] <- sweep(shape[, owner == j, drop = FALSE], 2L,
                                 q[i] * q[k] * (1 + (i != k)), "*")
  }
  variance <- rowSums(shape)
  scale_ref <- rowSums(abs(shape))
  if (any(!is.finite(variance) | variance < -1e-12 * pmax(1, scale_ref))) {
    .unsupported("Negative variance at the marginal random design")
  }
  sqrt(pmax(0, variance))
}

# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Marginal estimates, predictive limits and row hypotheses
#'
#' Summarizes the settings and test stored by `marginal_means.brma()`.
#'
#' @section Model and estimand of a marginal summary:
#' For one row let \eqn{\mu_s} be the location from `.grid()` and
#' \eqn{\tau_s} its SD from `.marginal_scale()` at joint draw \eqn{s}.
#' Estimates use all draws by default. For conditional estimates retain
#' draws including at least one contributor to this row. An always included
#' contributor keeps all draws.
#' For \eqn{n} retained draws, the displayed location has empirical law
#' \eqn{n^{-1}\sum_s\delta_{g(\mu_s)}} under display conversion \eqn{g}.
#' The fitted-scale predictive law for one new true effect is
#' \deqn{P_*=\frac{1}{n}\sum_s \mathrm N(\mu_s,\tau_s^2),\qquad \mathrm N(\mu,0)=\delta_\mu.}
#' Bayes factors default on for model-averaged fits. The default row test
#' compares the unrestricted fitted-scale mean with \eqn{\mu=0}, conditional
#' on inclusion of the final contrast. Both estimates and tests average
#' over single-model spikes.
#'
#' @section Derivation:
#' 1. `.target()` supplies `X`. For each row `.mapped_projection()`
#'    gives `x_raw` and `keep`. An all-zero row gives zero on every draw.
#'    Convert draws with `.effect_transform()`. Pass the resulting `x`
#'    and `probs` to `BayesTools::bt_summary()` for the arithmetic mean,
#'    sample SD and R's type-7 interpolated quantiles (`CI`).
#' 2. Pass `x_raw`, `tau_row[keep]`, `probs` and `conversion` to
#'    `.mixture_intervals()`. For interior probability \eqn{p}, the
#'    predictive limit is \eqn{g(\inf\{y:P_*((-\infty,y])\ge p\})}.
#'    At zero and one use the transformed support limits where defined.
#'    A missing SD (`NULL`) gives missing `PI` entries.
#' 3. When `bf` is requested, `.hypothesis_source()` binds the dot to
#'    the current weight row. `.run_hypothesis()` tests `test$hypothesis`
#'    under `test$conditional`, independently of the summary's `type`.
#'    For a comparison with another level, subtract that row before
#'    selecting the inclusion event.
#' 4. Keep `raw_log_bf10` and the reported percentage error. Negate the
#'    log ratio for `BF01` and exponentiate unless `logBF` is requested.
#'    A fixed mean or self-comparison may have no test. Handled ordinate
#'    failures leave the estimates and a missing Bayes factor. Attempting
#'    to estimate a GLMM ordinate with IWMDE stops the summary.
#'
#' @section What must not change:
#' Pair each SD with its own location. Transform draws before summarizing
#' and transform predictive quantiles after inversion. Test in fitted units.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' `tests/testthat/test-marginal-method.R` and `tests/testthat/test-marginal-pi.R`
#' @noRd
summary.marginal_means.brma <- function(object, type = NULL, probs = c(.025,.5,.975), logBF = FALSE,
                                        BF01 = FALSE, bf = NULL, output_measure = NULL, transform = NULL, ...) {
  a <- .analysis(object)
  .no_dots(...)
  if (is.null(output_measure) && is.null(transform)) {
    output_measure <- object$output_measure
    transform <- object$transform
  }
  if (!is.numeric(probs) || !length(probs) || any(!is.finite(probs) | probs < 0 | probs > 1) ||
      anyDuplicated(probs) || anyDuplicated(as.character(probs))) {
    .invalid("Use distinct finite quantile probabilities in [0,1].")
  }
  if (is.null(type)) type <- object$type
  if (is.null(bf)) bf <- object$bf
  if (length(type) != 1L || !type %in% c("conditional","averaged")) .invalid("Unknown marginal conditioning type.")
  if (.averages_spikes(a)) type <- "averaged"
  .flag(logBF, "logBF")
  .flag(BF01, "BF01")
  .flag(bf, "bf")
  conversion <- if (!is.null(output_measure) || !is.null(transform)) {
    list(measure = a$measure, output_measure = output_measure, transform = transform)
  }
  mv_weights <- if (length(a$mv$blocks)) .mv_weights(a, a$draws)
  mv_shares <- if (!is.null(a$component_scale)) .mv_shares(a, a$draws)
  prob_chr <- as.character(probs)
  bf_col_name <- paste0(if (logBF) "log_", if (BF01) "BF01" else "BF10")
  bf_col_title <- if (logBF) paste0("log(", if (BF01) "BF01" else "BF10", ")") else if (BF01) "BF01" else "BF10"
  test <- object$test
  conditional <- test$conditional && !.averages_spikes(a)
  # does the hypothesis refer only to the mean of the row?
  own <- !grepl("[[:alpha:]]", gsub("\\bvs\\b|(?<=[0-9.])[eE][-+]?[0-9]+", "", test$hypothesis, perl = TRUE))
  unconditional <- isTRUE(a$averaged) && !test$conditional
  converted <- .effect_label(a$measure, output_measure, transform) != .effect_label(a$measure)
  compared <- NULL
  has_density <- FALSE
  row_records <- list()
  axes_list <- list()
  param_names <- character(0)
  terms_v <- character(0)
  raw_log_bf10 <- numeric(0)
  warn_list <- list()
  failed <- character()
  row_counter <- 0L

  for (term in object$terms) {
    target_grid <- .target(object, term)
    X <- target_grid$weights
    if (!is.null(target_grid$cells) && nrow(target_grid$cells)) {
      ax <- target_grid$cells
      ax$row <- ax$row + row_counter
      axes_list[[length(axes_list) + 1L]] <- ax
    }
    for (i in seq_len(nrow(X))) {
      row_counter <- row_counter + 1L
      rid <- paste0("mm:", row_counter)
      p_lbl <- rownames(X)[i]
      param_names <- c(param_names, p_lbl)
      terms_v <- c(terms_v, term)
      reference <- !any(X[i, ] != 0)
      if (reference) {
        x_raw <- rep(0, nrow(a$draws))
        keep <- rep(TRUE, nrow(a$draws))
      } else {
        z <- .mapped_projection(a, X[i, , drop = FALSE], conditional = type == "conditional", dynamic = target_grid$dynamic)
        x_raw <- as.numeric(z$values)
        keep <- z$event
      }
      x <- .effect_transform(x_raw, a$measure, output_measure, transform)
      moments <- setNames(as.list(BayesTools::bt_summary(cbind(x = x), probs)[-1L]), c("Mean", "SD", paste0("CI_", prob_chr)))
      tau_row <- .marginal_scale(a, term, target_grid$data[i, , drop = FALSE], mv_weights, mv_shares)
      pi_values <- if (is.null(tau_row)) rep(NA_real_, length(probs)) else {
        as.numeric(.mixture_intervals(matrix(x_raw, ncol = 1L), matrix(tau_row[keep], ncol = 1L),
                                      probs, transform = conversion))
      }
      pi <- setNames(as.list(pi_values), paste0("PI_", prob_chr))
      row <- c(list(parameter = p_lbl), moments, pi)
      active <- colnames(X)[X[i, ] != 0]
      fixed <- all(vapply(active, function(id) .fixed_coordinate(a, id), logical(1)))
      if (bf) {
        target <- list(weights = .contrast_row(X, i), gate = NULL, term = term, component = "location",
                       dynamic = target_grid$dynamic, offset = 0)
        source <- .hypothesis_source(object, FALSE, conditional, test$density_method, test$density_control, "mods", NULL, target)
        # an unavailable Bayes factor does not affect the estimates
        unavailable <- function(e) {
          if (inherits(e, "RoBMA_density_method_glmm")) stop(e)
          # nothing to test for a mean without a prior, or for f[a] in '. = f[a]'
          if (fixed && own || inherits(e, "BayesTools_linear_target_unavailable") && !inherits(e, "BayesTools_point_mass_at_null")) {
            return(list(log_bf = NA_real_, error = NA_real_))
          }
          reason <- if ("underflow" %in% e$diagnostics$numerical_status) {
            "The estimated posterior density at the null hypothesis is too small to represent."
          } else conditionMessage(e)
          list(log_bf = NA_real_, error = NA_real_, warning = paste(c(if (!startsWith(reason, "The Bayes factor is not")) "The Bayes factor is not available.", reason), collapse = " "))
        }
        result <- tryCatch(.run_hypothesis(test$hypothesis, source)$tests[[1L]],
                           RoBMA_density_error = unavailable, RoBMA_total_heterogeneity_point = unavailable, BayesTools_hypothesis_unavailable = unavailable,
                           BayesTools_prior_improper = unavailable, RoBMA_improper_prior = unavailable, bt_empty_event = unavailable)
        if (is.na(result$log_bf) && !is.null(result$warning)) failed <- c(failed, rid)
        if (is.null(compared) && !is.null(result$alternative)) compared <- c(result$alternative, result$null)
        has_density <- has_density || !is.null(result$diagnostics)
        raw_log_bf10 <- c(raw_log_bf10, result$log_bf)
        effect <- if (BF01) -result$log_bf else result$log_bf
        row[[bf_col_name]] <- if (logBF) effect else exp(effect)
        row$BF_error <- result$error
        row_notes <- if (length(result$warning) && !is.na(result$warning)) strsplit(result$warning, " / ", fixed = TRUE)[[1L]]
        # the estimators of a density report their precision themselves
        if (isTRUE(result$error >= 5) && !any(grepl("error%(BF)", row_notes, fixed = TRUE))) row_notes <- c(row_notes, "high error%(BF)")
        for (nt in row_notes) {
          warn_list[[length(warn_list) + 1L]] <- list(text = paste0(p_lbl, ": ", nt),
                                                      row_ids = rid, columns = bf_col_name)
        }
      }
      row_records[[row_counter]] <- as.data.frame(row, stringsAsFactors = FALSE, check.names = FALSE)
    }
  }
  df <- do.call(rbind, row_records)
  rownames(df) <- NULL
  has_bf_err <- bf && any(!is.na(df$BF_error))
  if (!has_bf_err) df$BF_error <- NULL

  col_specs <- list(
    BayesTools::bt_column_spec("parameter", "parameter", type = "string", export_name = "parameter", visible = FALSE),
    BayesTools::bt_column_spec("Mean", "Mean", type = "number"),
    BayesTools::bt_column_spec("SD", "SD", type = "number")
  )
  for (k in seq_along(probs)) {
    p_nm <- prob_chr[k]
    col_specs[[length(col_specs) + 1L]] <- BayesTools::bt_column_spec(
      name = paste0("CI_", p_nm), title = p_nm, type = "number",
      overtitle = if (length(probs) >= 2L) paste0(round(100 * (max(probs) - min(probs))), "% CI") else NULL,
      interval = list(kind = "CI", probability = probs[k]),
      export_name = paste0("CI_", p_nm)
    )
  }
  for (k in seq_along(probs)) {
    p_nm <- prob_chr[k]
    col_specs[[length(col_specs) + 1L]] <- BayesTools::bt_column_spec(
      name = paste0("PI_", p_nm), title = paste0("PI ", p_nm), type = "number",
      overtitle = if (length(probs) >= 2L) paste0(round(100 * (max(probs) - min(probs))), "% PI") else NULL,
      interval = list(kind = "PI", probability = probs[k]),
      export_name = paste0("PI_", p_nm)
    )
  }
  if (bf) {
    col_specs[[length(col_specs) + 1L]] <- BayesTools::bt_column_spec(
      name = bf_col_name, title = bf_col_title, type = "bf",
      bf = list(kind = "hypothesis", direction = if (BF01) "01" else "10",
                scale = if (logBF) "log" else "linear"),
      export_name = bf_col_name
    )
    if (has_bf_err) {
      col_specs[[length(col_specs) + 1L]] <- BayesTools::bt_column_spec(
        name = "BF_error", title = "error%(BF)", type = "percent"
      )
    }
  }

  row_ids <- paste0("mm:", seq_len(row_counter))
  rows_df <- data.frame(
    id = row_ids,
    component = rep("marginal means", row_counter),
    parameter = param_names,
    label = param_names,
    role = rep("estimate", row_counter),
    term = terms_v,
    stringsAsFactors = FALSE
  )
  axes_df <- if (length(axes_list)) do.call(rbind, axes_list) else NULL
  cells_df <- if (bf && row_counter) {
    data.frame(
      row_id = row_ids,
      column = rep(bf_col_name, row_counter),
      bound_operator = rep(NA_character_, row_counter),
      status = ifelse(!is.na(df[[bf_col_name]]), "ok", ifelse(row_ids %in% failed, "unavailable", "not_applicable")),
      reason = rep(NA_character_, row_counter),
      log_bf10 = raw_log_bf10,
      stringsAsFactors = FALSE
    )
  } else NULL

  if (length(warn_list)) {
    w_texts <- vapply(warn_list, `[[`, character(1L), "text")
    if (any(grepl("high error%\\(BF\\)|low ESS|fewer than 100|largest contribution", w_texts))) {
      warn_list[[length(warn_list) + 1L]] <- list(
        text = if (has_density) "Increase 'samples' of 'density_control' in 'hypothesis_control' or draw more MCMC samples." else "Draw more MCMC samples.",
        columns = bf_col_name
      )
    }
  }

  tbl <- BayesTools::bt_table(
    id = "marginal means",
    data = df,
    columns = col_specs,
    rows = rows_df,
    title = .effect_title(
      if (isTRUE(a$averaged)) "Model-Averaged Marginal Means" else "Marginal Means",
      a$measure, output_measure, transform
    ),
    component = "marginal means",
    axes = axes_df,
    cells = cells_df,
    footnotes = if (length(compared) && (test$hypothesis != ". = 0" || unconditional || converted)) {
      list(list(text = paste0(
        sprintf("The Bayes factors compare '%s' with '%s', where '.' is the marginal mean of the row",
                if (BF01) compared[2L] else compared[1L], if (BF01) compared[1L] else compared[2L]),
        if (converted) paste0(" on the ", .effect_label(a$measure), " scale"), ".",
        if (unconditional) " They do not condition on the inclusion of the term."), columns = bf_col_name))
    } else list(),
    warnings = warn_list,
    metadata = list(averaged = isTRUE(a$averaged))
  )
  class(tbl) <- c("summary.marginal_means.brma", class(tbl))
  tbl
}

#' @rdname as.data.frame.marginal_means.brma
#' @method [ summary.marginal_means.brma
#' @order 2
`[.summary.marginal_means.brma` <- function(x, i, j, ..., drop = TRUE) {
  n_args <- nargs() - !missing(drop)
  if (n_args == 2L && !missing(i)) {
    sub <- tryCatch(BayesTools::bt_table_subset(x, j = i), BayesTools_table_error = function(e) NULL)
    if (!is.null(sub)) {
      class(sub) <- c("summary.marginal_means.brma", "bt_table")
      return(sub)
    }
    return(NextMethod("["))
  }
  row_arg <- if (missing(i)) NULL else i
  col_arg <- if (missing(j)) NULL else j
  if (is.null(col_arg) || !isTRUE(drop) || length(col_arg) > 1L) {
    sub <- tryCatch(BayesTools::bt_table_subset(x, i = row_arg, j = col_arg),
                    BayesTools_table_error = function(e) NULL)
    if (!is.null(sub)) {
      class(sub) <- c("summary.marginal_means.brma", "bt_table")
      return(sub)
    }
  }
  NextMethod("[")
}

as.data.frame.summary.marginal_means.brma <- function(x, row.names = NULL, optional = FALSE,
                                                      stringsAsFactors = FALSE, ...) {
  .no_dots(...)
  .flag(stringsAsFactors, "stringsAsFactors")
  df <- NextMethod("as.data.frame")
  if (stringsAsFactors) {
    for (id in names(df)) if (is.character(df[[id]])) df[[id]] <- factor(df[[id]])
  }
  df
}

#' @title Convert Marginal Means to a Data Frame
#'
#' @description Summarize marginal means and convert the result to a data
#' frame. Subsetting a summary preserves its table metadata when the selected
#' rows and columns form a table. Use `drop = FALSE` to retain a single column
#' as a table. Conversion summarizes the requested terms using the stored
#' conditioning and effect transformation unless overridden in `...`.
#'
#' @param x Marginal means for conversion or their summary for indexing.
#'
#' @param row.names Optional row names.
#'
#' @param optional Logical flag for compatibility with the generic.
#'
#' @param stringsAsFactors Convert character columns to factors.
#'
#' @param ... Summary arguments for conversion or extra indexing arguments.
#'
#' @param i Row index, or column selection for one-index subsetting.
#'
#' @param j Column index.
#'
#' @param drop Allow simplification for one column.
#'
#' @return A long data frame with `component` and `parameter` identifiers,
#' `Mean`, `SD`, posterior quantiles (`CI_`) and predictive quantiles (`PI_`).
#' Missing predictive scales give missing predictive quantiles. If requested,
#' the Bayes factor column reflects the chosen direction and log scale.
#' Indexing returns the selected table or subset.
#'
#' @seealso [marginal_means()]
#' @order 1
#' @rdname as.data.frame.marginal_means.brma
#' @method as.data.frame marginal_means.brma
as.data.frame.marginal_means.brma <- function(x, row.names = NULL, optional = FALSE,
                                              stringsAsFactors = FALSE, ...) {
  as.data.frame(summary(x, ...), row.names = row.names, optional = optional, stringsAsFactors = stringsAsFactors)
}
print.summary.marginal_means.brma <- function(x, digits = NULL, scientific = TRUE, ...) {
  digits <- .validate_digits(digits, allow_null = TRUE)
  .flag(scientific, "scientific")
  sum_keys <- setdiff(names(formals(summary.marginal_means.brma)), c("object", "..."))
  dots <- .check_print_dots(list(...), summary_args = sum_keys)
  na_str <- if (is.null(dots$na.print)) "-" else dots$na.print
  dots$na.print <- NULL
  cat("\n")
  printer <- utils::getS3method("print", "bt_table")
  do.call(printer, c(list(x, digits = digits, scientific = scientific, na.print = na_str), dots))
  invisible(x)
}
print.marginal_means.brma <- function(x, ..., digits = NULL, scientific = TRUE) {
  digits <- .validate_digits(digits, allow_null = TRUE)
  .flag(scientific, "scientific")
  dots <- list(...)
  sum_keys <- setdiff(names(formals(summary.marginal_means.brma)), c("object", "..."))
  sum_dots <- list()
  print_dots <- list()
  keys <- names(dots)
  if (is.null(keys)) keys <- rep("", length(dots))
  for (i in seq_along(dots)) {
    k <- keys[i]
    if (!nzchar(k)) {
      sum_dots[length(sum_dots) + 1L] <- list(dots[[i]])
      next
    }
    sm <- pmatch(k, sum_keys)
    dm <- pmatch(k, .print_display_args)
    if (!is.na(sm) && !is.na(dm)) .invalid(paste0("Ambiguous argument '", k, "'."))
    if (!is.na(sm)) {
      canon <- sum_keys[sm]
      if (canon %in% names(sum_dots)) .invalid(paste0("Specify '", canon, "' once."))
      sum_dots[canon] <- list(dots[[i]])
    } else if (!is.na(dm)) {
      canon <- .print_display_args[dm]
      if (canon %in% names(print_dots)) .invalid(paste0("Specify '", canon, "' once."))
      print_dots[canon] <- list(dots[[i]])
    } else {
      .invalid(paste0("Unsupported argument '", k, "'."))
    }
  }
  sm <- do.call(summary, c(list(x), sum_dots))
  do.call(print, c(list(sm, digits = digits, scientific = scientific), print_dots))
  invisible(x)
}

# The mean of a centered predictor is zero apart from rounding, which is small
# in comparison with the predictor.
.clean_weights <- function(a, rows) {
  size <- apply(abs(a$design$matrix), 2L, max)[colnames(rows)]
  size[is.na(size)] <- 0
  replace(rows, abs(rows) < rep(1e-12 * size, each = nrow(rows)), 0)
}

.contrast_row <- function(map, i) setNames(as.numeric(map[i, , drop = FALSE]), colnames(map))
