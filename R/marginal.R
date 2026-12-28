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
  aliases <- term
  if (term != "intercept") {
    variables <- strsplit(term, ":", fixed = TRUE)[[1L]]
    parts <- lapply(variables, function(v) {
      if (!is.null(design$levels[[v]])) return(as.character(data[[v]]))
      ref <- design$means[[v]]
      sdv <- design$sds[[v]]
      if (!is.finite(sdv) || sdv <= 0) return(.fmt_prior_num(data[[v]], 2L))
      z <- (data[[v]] - ref) / sdv
      sd_labels <- c("-1SD", "0SD", "1SD")
      idx <- match(round(z), c(-1, 0, 1))
      ifelse(!is.na(idx) & abs(z - c(-1, 0, 1)[idx]) < 1e-8, sd_labels[idx],
             .fmt_prior_num(data[[v]], 2L))
    })
    labels <- paste0(term, "[", do.call(paste, c(unname(parts), sep = ",")), "]")
    aliases <- paste0(term, "[", do.call(paste, c(unname(as.list(data[variables])), sep = ",")), "]")
  }
  rownames(X) <- labels
  list(data = data, matrix = X, labels = labels, aliases = aliases)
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
  levels <- do.call(paste, c(unname(as.list(cells[factors])), sep = ","))
  if (keep_reference) labels <- paste0(term, "[", levels, "]")
  list(block = block[keep,,drop=FALSE], labels = labels[keep], level = levels[keep])
}

.term_matrix <- function(a, term, standardized = FALSE, d = a$design, keep_reference = FALSE) {
  if (term == "tau" && identical(d, a$design) && !"tau" %in% d$terms) {
    return(matrix(1, 1L, 1L, dimnames = list("tau", "tau")))
  }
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
  id <- if (!marginal && component %in% c("auto", "random")) .random_id(a, parameter)
  if (!marginal && !is.null(id)) {
    if (component == "auto" && parameter %in% a$design$terms) {
      stop(errorCondition(paste0("Ambiguous term '", parameter, "'. Specify component = 'mods' or component = 'random'."),
                          call = NULL, class = c("BayesTools_hypothesis_ambiguous", "BayesTools_hypothesis_statement", "RoBMA_error")))
    }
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
  explicit_scale <- FALSE
  exact_loc <- if (marginal) parameter %in% object$terms else parameter %in% a$design$terms
  exact_scale <- !marginal && !is.null(a$scale) && parameter %in% setdiff(a$scale$terms, "intercept")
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
  scale <- !marginal && parameter %in% setdiff(a$scale$terms, "intercept")
  if (scale && parameter %in% a$design$terms && component == "auto") {
    stop(errorCondition(paste0("Ambiguous term '", parameter, "'. Specify 'mu_", parameter,
      "' or 'log_tau_", parameter, "' or select component."), call = NULL,
      class = c("BayesTools_hypothesis_ambiguous", "BayesTools_hypothesis_statement", "RoBMA_error")))
  }
  if ((scale && component == "auto" && !parameter %in% c("tau", "heterogeneity")) ||
      (component == "scale" && (explicit_scale || !parameter %in% c("tau", "heterogeneity")))) {
    if (!scale) .invalid("Specify a slope in the scale model or use tau for the SD.")
    map <- .term_matrix(a, parameter, standardized, a$scale, keep_reference)
    map <- map[, a$scale$terms != "intercept", drop = FALSE]
    return(list(weights = map, gate = paste0("scale:", parameter), term = parameter, component = "scale"))
  }
  term <- .term(a, parameter)
  scalar_tau <- term == "tau" && !(component == "mods" && "tau" %in% a$design$terms)
  if (scalar_tau && !standardized && !is.null(a$scale) && any(bt_basis(a$scale)[1L, -1L] != 0)) {
    .density_stop("The original-scale SD intercept depends on varying scale slopes. Use standardized_coefficients = TRUE to test fitted tau.",
                  kind = "method")
  }
  if (marginal && !term %in% object$terms) .invalid("This term is absent from the marginal result.")
  if (marginal || level) {
    grid <- .grid(a, term)
    aliases <- grid$aliases
    if (marginal && !is.null(object$levels)) {
      selected <- match(object$levels, grid$labels)
      if (anyNA(selected)) .invalid("A requested level is absent from the marginal result.")
      grid$data <- grid$data[selected, , drop = FALSE]
      grid$matrix <- grid$matrix[selected, , drop = FALSE]
      aliases <- aliases[selected]
    }
    map <- .map_contributions(a, grid$matrix)
    return(c(map, list(data = grid$data, aliases = aliases, gate = NULL, term = term, component = "location")))
  }
  map <- list(weights = .term_matrix(a, term, standardized, keep_reference = keep_reference))
  if (!standardized && !scalar_tau) map <- .map_contributions(a, map$weights, term)
  c(map, list(gate = term, term = term, component = if (scalar_tau) "heterogeneity" else "location"))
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
      candidates <- ifelse(levels %in% c(grid$labels, grid$aliases), levels,
                           paste0(parameter, "[", levels, "]"))
      idx <- match(candidates, grid$labels)
      miss <- is.na(idx)
      if (any(miss) && !is.null(grid$aliases)) {
        idx[miss] <- match(candidates[miss], grid$aliases)
      }
      if (anyNA(idx)) .invalid("Unknown marginal level.")
      levels <- grid$labels[idx]
      if (anyDuplicated(levels)) .invalid("Select distinct levels of one marginal term.")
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

.marginal_design_spec <- function(d, row_data, active_vars, logical_numeric = character()) {
  if (!length(d$variables)) {
    return(list(data = data.frame(row.names = 1L), average = character(), logical_values = list()))
  }
  cols <- list()
  average <- character()
  logical_values <- list()
  for (v in d$variables) {
    levels <- d$levels[[v]]
    active <- v %in% active_vars && v %in% names(row_data)
    if (!is.null(levels)) {
      if (v %in% logical_numeric && v %in% names(row_data) &&
          identical(levels, c("FALSE", "TRUE"))) {
        raw <- row_data[[v]][1L]
        if (is.numeric(raw) && is.finite(raw)) {
          cols[[v]] <- factor("FALSE", levels = levels)
          logical_values[[v]] <- as.double(raw)
          next
        }
      }
      if (active) {
        val <- row_data[[v]]
        if ((is.factor(val) || is.character(val) || is.logical(val)) &&
            as.character(val)[1L] %in% levels) {
          cols[[v]] <- factor(as.character(val)[1L], levels = levels)
          next
        }
      }
      cols[[v]] <- factor(levels[1L], levels = levels)
      average <- c(average, v)
    } else {
      val <- d$means[[v]]
      if (active) {
        raw <- row_data[[v]][1L]
        if (v %in% d$logical_numeric && is.logical(raw)) raw <- as.numeric(raw)
        if (is.numeric(raw) && is.finite(raw)) {
          val <- as.double(raw)
        } else if (v %in% d$logical_numeric && (is.character(raw) || is.factor(raw)) &&
                   as.character(raw) %in% c("FALSE", "TRUE")) {
          val <- as.numeric(as.logical(as.character(raw)))
        }
      }
      cols[[v]] <- val
    }
  }
  list(data = as.data.frame(cols, stringsAsFactors = FALSE), average = average,
       logical_values = logical_values)
}

.marginal_design_matrix <- function(d, df, average = character(), logical_values = list()) {
  if (!length(logical_values)) return(bt_design_at(d, df, average = average))
  v <- names(logical_values)[1L]
  rest <- logical_values[-1L]
  df0 <- df; df0[[v]] <- factor("FALSE", levels = d$levels[[v]])
  df1 <- df; df1[[v]] <- factor("TRUE", levels = d$levels[[v]])
  x <- logical_values[[v]]
  (1 - x) * .marginal_design_matrix(d, df0, average, rest) +
    x * .marginal_design_matrix(d, df1, average, rest)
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

.marginal_design_sd <- function(draws, d, base, ids, row_data, active_vars, logical_numeric = character()) {
  if (!length(ids)) return(as.numeric(base))
  spec <- .marginal_design_spec(d, row_data, active_vars, logical_numeric)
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
  if (as.character(group)[1L] %in% rownames(spec$R)) {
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

.marginal_plan_q <- function(plan, spec, row_data, active_vars, logical_numeric = character()) {
  if (!is.null(plan$design)) {
    dspec <- .marginal_design_spec(plan$design, row_data, active_vars, logical_numeric)
    return(as.numeric(.marginal_design_matrix(plan$design, dspec$data,
                                              average = dspec$average,
                                              logical_values = dspec$logical_values)))
  }
  axes <- spec$axis
  n_levels <- length(spec$levels)
  active <- intersect(axes, intersect(active_vars, names(row_data)))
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

.marginal_scale <- function(a, term, row_data, mv_weights = NULL, mv_shares = NULL) {
  active_vars <- if (term == "intercept") character() else strsplit(term, ":", fixed = TRUE)[[1L]]
  logical_numeric <- if (!is.null(a$design$logical_numeric)) a$design$logical_numeric else character()
  if (!length(a$mv$blocks)) {
    base <- as.numeric(a$draws[, "tau"])
    if (is.null(a$scale)) return(base)
    ids <- a$scale$ids[a$scale$terms != "intercept"]
    return(.marginal_design_sd(a$draws, a$scale, base, ids, row_data, active_vars, logical_numeric))
  }
  shape <- if (is.null(mv_weights)) .mv_weights(a, a$draws) else mv_weights
  owner <- .block_owner(a)
  if (!is.null(a$component_scale)) {
    shares <- if (is.null(mv_shares)) .mv_shares(a, a$draws) else mv_shares
    root_sds <- lapply(a$component_scale$roots, function(root) {
      base <- if (length(root$axis_ids)) {
        sqrt(rowMeans(a$draws[, root$axis_ids, drop = FALSE]^2))
      } else as.numeric(a$draws[, root$id])
      .marginal_design_sd(a$draws, root$design, base, root$ids, row_data, active_vars, logical_numeric)
    })
  } else {
    base <- as.numeric(a$draws[, "tau"])
    common_sd <- if (is.null(a$scale)) base else {
      ids <- a$scale$ids[a$scale$terms != "intercept"]
      .marginal_design_sd(a$draws, a$scale, base, ids, row_data, active_vars, logical_numeric)
    }
  }
  for (j in seq_along(a$mv$blocks)) {
    block_sd <- if (!is.null(a$component_scale)) {
      root_sds[[a$component_scale$block_root[j]]] * sqrt(shares[, j])
    } else common_sd
    spec <- a$mv$prediction_groups[[names(a$mv$blocks)[j]]]
    r_diag <- .marginal_group_scale(spec, row_data, active_vars)
    if (is.null(r_diag)) return(NULL)
    shape[, owner == j] <- shape[, owner == j, drop = FALSE] * (r_diag * block_sd^2)
    plan <- .effect_plan(a, j)
    if (is.null(plan)) next
    q <- .marginal_plan_q(plan, spec, row_data, active_vars, logical_numeric)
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
  warning_rows <- list()
  out <- lapply(object$terms, function(term) {
    target_grid <- .target(object, term)
    X <- target_grid$weights
    do.call(rbind, lapply(seq_len(nrow(X)), function(i) {
      reference <- !any(X[i, ] != 0)
      # A zero design row has no contributing gate. Its value is fixed by
      # the design, and there is no continuous null density to compare.
      if (reference) {
        x_raw <- rep(0, nrow(a$draws))
        keep <- rep(TRUE, nrow(a$draws))
      } else {
        z <- .mapped_projection(a, X[i, , drop = FALSE], conditional = type == "conditional", dynamic = target_grid$dynamic)
        x_raw <- as.numeric(z$values)
        keep <- z$event
      }
      # The displayed summaries change scale, the evidence below uses the fitted link.
      x <- .effect_transform(x_raw, a$measure, output_measure, transform)
      ci <- setNames(as.list(unname(stats::quantile(x, probs))), paste0("CI_", probs))
      tau_row <- .marginal_scale(a, term, target_grid$data[i, , drop = FALSE], mv_weights, mv_shares)
      pi_values <- if (is.null(tau_row)) rep(NA_real_, length(probs)) else {
        as.numeric(.mixture_intervals(matrix(x_raw, ncol = 1L), matrix(tau_row[keep], ncol = 1L),
                                      probs, transform = conversion))
      }
      pi <- setNames(as.list(pi_values), paste0("PI_", probs))
      row <- data.frame(component = "marginal means", parameter = rownames(X)[i],
                        Mean = mean(x), SD = stats::sd(x), ci, pi, check.names = FALSE)
      active <- colnames(X)[X[i, ] != 0]
      fixed <- all(vapply(active, function(id) .fixed_coordinate(a, id), logical(1)))
      if (bf && any(active %in% names(target_grid$dynamic))) .require_affine(target_grid)
      row_warn <- character()
      if (bf && fixed) {
        row[[paste0(if (logBF) "log_", if (BF01) "BF01" else "BF10")]] <- NA_real_
        if (object$density_method %in% c("qCMDE", "IWMDE")) row$BF_error <- NA_real_
      } else if (bf) {
        target <- list(weights = .contrast_row(X, i), gate = NULL, term = term)
        result <- .point_evidence(a, target, object$null, !.averages_spikes(a), object$density_method,
                                  object$density_control, rownames(X)[i])
        effect <- if (BF01) -result$log_bf else result$log_bf
        row[[paste0(if (logBF) "log_", if (BF01) "BF01" else "BF10")]] <- if (logBF) effect else exp(effect)
        if (!is.null(result$diagnostics)) row$BF_error <- 100 * result$diagnostics$relative_mcse
        row_notes <- unique(c(
          result$warnings[nzchar(result$warnings)],
          if (!is.null(result$diagnostics)) result$diagnostics$warnings[nzchar(result$diagnostics$warnings)]
        ))
        if (length(row_notes)) {
          row_warn <- paste0(rownames(X)[i], ": ", row_notes)
        }
      }
      warning_rows[[length(warning_rows) + 1L]] <<- row_warn
      row
    }))
  })
  result <- do.call(rbind, out)
  notes <- unique(unlist(warning_rows, use.names = FALSE))
  if (length(notes)) {
    attr(result, "warning_rows") <- warning_rows
    attr(result, "warnings") <- notes
  }
  attr(result, "averaged") <- isTRUE(a$averaged)
  class(result) <- c("summary.marginal_means.brma", "data.frame")
  result
}

`[.summary.marginal_means.brma` <- function(x, i, j, ..., drop) {
  count <- nargs() - !missing(drop)
  result <- NextMethod("[")
  if (!is.data.frame(result)) return(result)
  rows <- seq_len(nrow(x))
  if (count > 2L && !missing(i)) {
    if (is.character(i)) {
      rows <- pmatch(i, rownames(x), duplicates.ok = TRUE)
    } else {
      rows <- unname(rows[i])
    }
  }
  wrows <- attr(x, "warning_rows", exact = TRUE)
  has_bf <- any(c("BF10", "BF01", "log_BF10", "log_BF01", "BF_error") %in% names(result))
  if (!is.null(wrows) && has_bf) {
    sub_wrows <- wrows[rows]
    notes <- unique(unlist(sub_wrows, use.names = FALSE))
    attr(result, "warning_rows") <- if (length(notes)) sub_wrows else NULL
    attr(result, "warnings") <- if (length(notes)) notes else NULL
  } else {
    attr(result, "warning_rows") <- NULL
    attr(result, "warnings") <- NULL
  }
  attr(result, "averaged") <- attr(x, "averaged", exact = TRUE)
  class(result) <- unique(c("summary.marginal_means.brma", class(result)))
  result
}

as.data.frame.summary.marginal_means.brma <- function(x, row.names = NULL, optional = FALSE,
                                                      stringsAsFactors = FALSE, ...) {
  .no_dots(...)
  attr(x, "warning_rows") <- NULL
  attr(x, "warnings") <- NULL
  attr(x, "averaged") <- NULL
  class(x) <- "data.frame"
  if (!is.null(row.names)) rownames(x) <- row.names
  x
}
as.data.frame.marginal_means.brma <- function(x, row.names = NULL, optional = FALSE,
                                              stringsAsFactors = FALSE, ...) {
  as.data.frame(summary(x, ...), row.names = row.names, optional = optional, stringsAsFactors = stringsAsFactors)
}
print.summary.marginal_means.brma <- function(x, digits = 3L, scientific = TRUE, ...) {
  digits <- .validate_digits(digits)
  .flag(scientific, "scientific")
  sum_keys <- setdiff(names(formals(summary.marginal_means.brma)), c("object", "..."))
  dots <- .check_print_dots(list(...), summary_args = sum_keys)
  na_str <- if (is.null(dots$na.print)) "-" else dots$na.print
  averaged <- isTRUE(attr(x, "averaged", exact = TRUE))
  tab <- as.data.frame(x)
  remaining <- setdiff(names(tab), c("component", "parameter"))
  use_rownames <- !is.null(tab$parameter) && !anyNA(tab$parameter) && !anyDuplicated(tab$parameter) &&
    !identical(dots$row.names, FALSE) && length(remaining) > 0L
  if (use_rownames) {
    rownames(tab) <- tab$parameter
    tab <- tab[remaining]
  }
  names(tab) <- sub("^PI_", "PI ", sub("^CI_", "", names(tab)))
  display <- .format_robma_table(tab, digits = digits, rename = TRUE, bf_inclusion = FALSE,
                                 scientific = scientific, na = na_str)
  cat("\n", if (averaged) "Model-Averaged Marginal Means" else "Marginal Means", "\n", sep = "")
  .print_formatted_table(display, default_row_names = use_rownames, dots = dots)
  notes <- attr(x, "warnings", exact = TRUE)
  if (length(notes)) cat(notes, sep = "\n")
  invisible(x)
}
print.marginal_means.brma <- function(x, ..., digits = 3L, scientific = TRUE) {
  digits <- .validate_digits(digits)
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

.contrast_row <- function(map, i) setNames(as.numeric(map[i, , drop = FALSE]), colnames(map))
