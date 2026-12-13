# Reporting, marginal grids and hypothesis tests share the same linear map.
.term <- function(a, parameter) {
  if (!is.character(parameter) || length(parameter) != 1L || is.na(parameter)) .invalid("Select a single term.")
  if (parameter %in% c("mu", "mu_intercept", "effect")) parameter <- "intercept"
  if (parameter == "heterogeneity") parameter <- "tau"
  if (!parameter %in% c(a$design$terms, "tau")) .invalid(paste("Unknown term", parameter))
  parameter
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

.term_matrix <- function(a, term, standardized = FALSE, d = a$design, keep_reference = FALSE) {
  if (term == "tau") return(matrix(1, 1L, 1L, dimnames = list("tau", "tau")))
  index <- which(d$terms == term)
  basis <- if (standardized) {
    I <- diag(length(d$ids))
    dimnames(I) <- list(d$ids, d$ids)
    I
  } else bt_basis(d)
  W <- basis[index, , drop = FALSE]
  axes <- strsplit(term, ":", fixed = TRUE)[[1L]]
  factors <- intersect(axes, names(d$levels))
  if (length(factors)) {
    cells <- expand.grid(d$levels[factors], stringsAsFactors = FALSE, KEEP.OUT.ATTRS = FALSE)
    labels <- rep("", nrow(cells))
    block <- matrix(1, nrow(cells), nrow(W))
    for (v in axes) {
      label <- v
      if (v %in% factors) {
        row <- match(cells[[v]], d$levels[[v]])
        block <- block * d$contrasts[[v]][row, d$columns[index, v], drop = FALSE]
        prefix <- if (d$contrast[[v]] == "meandif") "dif: " else ""
        label <- paste0(v, "[", prefix, cells[[v]], "]")
      }
      labels <- paste0(labels, if (v == axes[1L]) "" else ":", label)
    }
    if (keep_reference) {
      labels <- paste0(term, "[", do.call(paste, c(as.list(cells[factors]), sep = ",")), "]")
    }
    keep <- keep_reference | rowSums(abs(block)) > 0
    W <- block[keep, , drop = FALSE] %*% W
    rownames(W) <- labels[keep]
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
    return(list(weights = grid$matrix, data = grid$data, gate = NULL, term = term, component = "location"))
  }
  list(weights = .term_matrix(a, term, standardized, keep_reference = keep_reference), gate = term, term = term,
       component = if (term == "tau") "heterogeneity" else "location")
}

.display <- function(object, parameter, conditional = FALSE, standardized = FALSE) {
  a <- .analysis(object)
  # Internal callers pass resolved location terms, never ambiguous formula names.
  component <- if (parameter %in% a$design$terms) "mods" else "auto"
  target <- .target(object, parameter, standardized, component = component)
  projection <- bt_project(a$fit, target$weights, conditional = conditional, event = target$gate)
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
  list(data = grid$data, draws = bt_project(a$fit, grid$weights)$values)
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
    X <- .target(object, term)$weights
    do.call(rbind, lapply(seq_len(nrow(X)), function(i) {
      reference <- !any(X[i, ] != 0)
      # A zero design row has no contributing gate. Its value is fixed by
      # the design, and there is no continuous null density to compare.
      x <- if (reference) rep(0, nrow(a$draws)) else {
        z <- bt_project(a$fit, X[i, , drop = FALSE], conditional = type == "conditional")
        as.numeric(z$values)
      }
      # The displayed summaries change scale, the evidence below uses the fitted link.
      x <- .effect_transform(x, a$measure, output_measure, transform)
      ci <- setNames(as.list(unname(stats::quantile(x, probs))), paste0("CI_", probs))
      row <- data.frame(component = "marginal means", parameter = rownames(X)[i],
                        Mean = mean(x), SD = stats::sd(x), ci, check.names = FALSE)
      active <- colnames(X)[X[i, ] != 0]
      fixed <- all(vapply(active, function(id) .fixed_coordinate(a, id), logical(1)))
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


.operand <- function(object, label, standardized, component) {
  id <- .random_id(.analysis(object), label)
  if (!is.null(id)) {
    target <- .target(object, label, standardized, component = component)
    target$weights <- .contrast_row(target$weights, 1L)
    target$offset <- 0
    return(target)
  }
  level <- grepl("^[^][]+\\[[^][]+\\]$", label)
  name <- if (level) sub("\\[.*$", "", label) else label
  target <- .target(object, name, standardized, component = component, keep_reference = level)
  map <- target$weights
  if (level) {
    level_name <- sub("^[^[]+\\[([^]]+)\\]$", "\\1", label)
    matcher <- if (inherits(object, "marginal_means.brma")) {
      paste0(target$term, "[", level_name, "]")
    } else {
      normalized <- gsub("[dif: ", "[", rownames(map), fixed = TRUE)
      rownames(map) <- normalized
      paste0(target$term, "[", level_name, "]")
    }
    if (!matcher %in% rownames(map)) .invalid(paste("Unknown or ambiguous level", label))
    target$weights <- .contrast_row(map, matcher)
  } else {
    if (nrow(map) != 1L) .invalid("Use a named factor level.")
    target$weights <- .contrast_row(map, 1L)
  }
  target$offset <- 0
  target
}

# Accumulate the coefficient vector separately for each reported term.
# Centering can make an interaction contribute to a slope without making
# the interaction's gate part of the hypothesis on that slope.
.affine_scale <- function(x, multiple) {
  x$weights <- x$weights * multiple
  x$parts <- lapply(x$parts, function(w) w * multiple)
  x$offset <- x$offset * multiple
  x
}

# Drop only arithmetic cancellation at the precision of the operands.
# An isolated small coefficient remains a contributor on its own scale.
.add_coordinates <- function(x, y) {
  z <- x + y
  cancel <- sign(x) != sign(y) & abs(z) <= 4 * .Machine$double.eps * pmax(abs(x), abs(y))
  z[cancel] <- 0
  z
}

.affine_sum <- function(a, b) {
  if (!length(a$weights)) {
    b$offset <- b$offset + a$offset
    return(b)
  }
  if (!length(b$weights)) {
    a$offset <- a$offset + b$offset
    return(a)
  }
  if (!identical(names(a$weights), names(b$weights))) .invalid("These targets use different coordinate systems.")
  a$offset <- a$offset + b$offset
  if (!length(a$parts) || !length(b$parts)) {
    # Marginal levels use inclusion of the final projected coefficients.
    a$weights <- .add_coordinates(a$weights, b$weights)
    return(a)
  }
  for (key in names(b$parts)) {
    old <- a$parts[[key]]
    a$parts[[key]] <- if (is.null(old)) b$parts[[key]] else .add_coordinates(old, b$parts[[key]])
  }
  a$weights <- Reduce(.add_coordinates, a$parts)
  used <- names(a$parts)[vapply(a$parts, function(w) any(w != 0), logical(1))]
  a$gate <- if (length(used) == 1L) used else NULL
  a
}

# Parse the expression but never evaluate it in R. Only affine arithmetic
# and literal scalar references can become target coordinates.
.affine <- function(text, object, standardized, component) {
  scalar <- function(value) list(weights = numeric(), offset = value)
  label <- function(name) {
    item <- .operand(object, name, standardized, component)
    if (!is.null(item$gate)) item$parts <- setNames(list(item$weights), item$gate)
    item
  }
  visit <- function(node) {
    if (is.numeric(node) && length(node) == 1L && is.finite(node)) return(scalar(node))
    if (is.symbol(node)) return(label(as.character(node)))
    if (!is.call(node) || !is.symbol(node[[1L]])) .invalid("Use a parameter or an affine expression.")
    operator <- as.character(node[[1L]])
    if (operator == "(" && length(node) == 2L) return(visit(node[[2L]]))
    if (operator == ":" && length(node) == 3L) return(label(deparse1(node)))
    if (operator == "[" && length(node) == 3L && is.symbol(node[[2L]]) &&
        (is.symbol(node[[3L]]) || is.character(node[[3L]]) || is.numeric(node[[3L]]))) {
      return(label(paste0(node[[2L]], "[", node[[3L]], "]")))
    }
    if (!operator %in% c("+", "-", "*", "/") || !length(node) %in% 2:3) {
      .invalid("Only affine expressions are supported in this comparison.")
    }
    a <- visit(node[[2L]])
    if (length(node) == 2L) return(.affine_scale(a, if (operator == "-") -1 else 1))
    b <- visit(node[[3L]])
    if (operator == "+") return(.affine_sum(a, b))
    if (operator == "-") return(.affine_sum(a, .affine_scale(b, -1)))
    if (!length(b$weights)) {
      if (operator == "/" && b$offset == 0) .invalid("Cannot divide by zero.")
      return(.affine_scale(a, if (operator == "/") 1 / b$offset else b$offset))
    }
    if (!length(a$weights) && operator == "*") return(.affine_scale(b, a$offset))
    .invalid("One factor must be a scalar constant.")
  }
  text <- trimws(text)
  if (grepl("^[[:alnum:]_.:]+\\[[^][]+\\]$", text) && !grepl("[\"']", text)) return(label(text))
  if (!is.null(.random_id(.analysis(object), text))) return(label(text))
  expr <- tryCatch(parse(text = text, keep.source = FALSE), error = function(e) .invalid("Invalid hypothesis expression."))
  if (length(expr) != 1L || grepl("#", text, fixed = TRUE)) .invalid("Specify a single expression on each side.")
  visit(expr[[1L]])
}

.project_target <- function(a, target, conditional) {
  w <- target$weights
  result <- bt_project(a$fit, matrix(w, nrow = 1L, dimnames = list(NULL, names(w))),
                       conditional = conditional, event = target$gate)
  if (!is.null(target$defined) && !all(target$defined)) {
    keep <- target$defined[result$event]
    if (!any(keep)) .density_stop("No defined conditional correlation rows.", kind = "method")
    result$event <- result$event & target$defined
    result$atom <- result$atom[keep, , drop = FALSE]
    result$values <- result$values[keep, , drop = FALSE]
  }
  result
}

.prior_at <- function(a, target, threshold, conditional) {
  BayesTools::bt_linear_probability(a$fit$model, target$weights, threshold, conditional, target$gate)
}

.point_evidence <- function(a, target, threshold, conditional, method, control, label) {
  prior <- .prior_at(a, target, threshold, conditional)
  if (prior$atom > 0) {
    stop(errorCondition("A point mass at this null precludes a Savage-Dickey comparison. Resolve inclusion first.",
      class = c("BayesTools_point_mass_at_null", "BayesTools_linear_target_unavailable",
                "BayesTools_hypothesis_unavailable"), call = NULL))
  }
  if (!is.finite(prior$density) || prior$density <= 0) {
    .density_stop("The prior density must be finite and positive at this point.", kind = "method")
  }
  z <- .project_target(a, target, conditional)
  active <- !as.logical(z$atom)
  x <- as.numeric(z$values)[active]
  if (!length(x)) .density_stop("No continuous draws under the requested event.")
  diagnostics <- NULL
  if (method %in% c("qCMDE", "IWMDE")) {
    estimate <- .ordinate_result(a, target, z, threshold, method, control, label)
    density <- estimate$density
    diagnostics <- estimate$diagnostics
  } else {
    if (length(x) < 2L || !is.finite(stats::sd(x)) || stats::sd(x) == 0) {
      .density_stop("Continuous density estimation requires varying draws.")
    }
    if (method == "normal") {
      density <- mean(active) * stats::dnorm(threshold, mean(x), stats::sd(x))
    } else {
      bounds <- BayesTools::bt_continuous_support(a$fit$model, target$weights, conditional, target$gate)
      bw <- stats::bw.nrd0(x)
      reflected <- x
      if (is.finite(bounds[1L])) reflected <- c(reflected, 2 * bounds[1L] - x)
      if (is.finite(bounds[2L])) reflected <- c(reflected, 2 * bounds[2L] - x)
      density <- sum(stats::dnorm(threshold, reflected, bw)) / length(z$values)
    }
    if (!is.finite(density) || density <= 0) .density_stop("The posterior density is unavailable at the point.")
  }
  list(log_bf = log(prior$density) - log(density), prior_density = prior$density,
       posterior_density = density, diagnostics = diagnostics, event = z$event,
       contributors = z$contributors[[1L]])
}

.test_piece <- function(object, lhs, standardized, conditional, method, control, component, parameter) {
  a <- .analysis(object)
  if (identical(lhs, "unconstrained")) return(list(label = lhs, score = 0, kind = "full", p = 1, q = 1))
  inequality <- "(<=|>=|==|!=|=|<|>)"
  op <- regmatches(lhs, gregexpr(inequality, lhs, perl = TRUE))[[1L]]
  terms <- trimws(strsplit(lhs, inequality, perl = TRUE)[[1L]])
  if (!length(op) || length(op) > 2L || length(terms) != length(op) + 1L || any(!nzchar(terms))) {
    .invalid("Use a point, direction or interval comparison.")
  }
  parse_side <- function(x) {
    if (length(a$mv$switches)) x <- gsub("\\btau_total\\b", "tau", x)
    .affine(x, object, standardized, component)
  }
  if (length(op) == 2L) {
    target <- parse_side(terms[2L])
    lower <- parse_side(terms[1L])
    upper <- parse_side(terms[3L])
    if (length(lower$weights) || length(upper$weights) || !all(op %in% c("<", "<=")) ||
        lower$offset >= upper$offset) .invalid("Specify an increasing interval with numeric endpoints.")
    label <- terms[2L]
    bounds <- c(lower$offset, upper$offset) - target$offset
  } else {
    target <- parse_side(terms[1L])
    right <- parse_side(terms[2L])
    label <- terms[1L]
    if (!length(target$weights) && length(right$weights)) label <- terms[2L]
    target <- .affine_sum(target, .affine_scale(right, -1))
    bounds <- -target$offset
  }
  if (!length(target$weights) || !any(target$weights != 0)) {
    stop(errorCondition("The statement must test a nonconstant target.",
                        class = c("BayesTools_linear_target_unavailable", "BayesTools_hypothesis_unavailable"), call = NULL))
  }
  if (!is.null(parameter) && !identical(parameter, target$term)) .invalid("The hypothesis does not refer to the selected parameter.")
  point <- op[1L] %in% c("=", "==", "!=")
  kind <- if (point) "point" else "region"
  if (point) {
    range <- rep(bounds, 2L)
    inclusive <- c(TRUE, TRUE)
  } else if (length(op) == 2L) {
    range <- bounds
    inclusive <- op == "<="
  } else {
    lower <- startsWith(op, ">")
    range <- if (lower) c(bounds, Inf) else c(-Inf, bounds)
    inclusive <- rep(endsWith(op, "="), 2L)
  }
  # Express the set on a canonical axis before comparing several statements.
  pivot <- unname(target$weights[which.max(abs(target$weights))])
  range <- range / pivot
  if (pivot < 0) {
    range <- rev(range)
    inclusive <- rev(inclusive)
  }
  groups <- if (!is.null(target$gate)) target$gate else {
    unique(unname(a$fit$model$groups[names(target$weights)[target$weights != 0]]))
  }
  piece <- list(label = lhs, kind = kind, parameter = label, component = target$component,
                direction = target$weights / pivot, groups = groups,
                range = range, inclusive = inclusive)
  if (length(a$mv$switches) && "tau" %in% names(target$weights)[target$weights != 0]) {
    if (point || sum(target$weights != 0) != 1L) {
      .unsupported("A point or mixed-coordinate hypothesis on a gated total SD")
    }
    return(.total_region(a, piece, conditional, op, terms))
  }
  if (point) {
    result <- .point_evidence(a, target, bounds, conditional, method, control, label)
    if (is.null(target$gate)) piece$groups <- result$contributors
    piece$event <- result$event
    piece$score <- -result$log_bf
    piece$diagnostics <- result$diagnostics
    piece$prior_density <- result$prior_density
    piece$posterior_density <- result$posterior_density
    piece$method <- method
    piece$label <- sub("(!=|==|=)", "=", lhs)
    piece$complement <- sub("(!=|==|=)", "!=", lhs)
    piece$negated <- op[1L] == "!="
  } else {
    z <- .project_target(a, target, conditional)
    x <- as.numeric(z$values)
    if (length(op) == 2L) {
      low <- .prior_at(a, target, bounds[1L], conditional)
      high <- .prior_at(a, target, bounds[2L], conditional)
      excluded <- low$below + high$above + (op[1L] == "<") * low$atom + (op[2L] == "<") * high$atom
      p <- 1 - excluded
      q <- mean((x > bounds[1L] | op[1L] == "<=" & x == bounds[1L]) &
                (x < bounds[2L] | op[2L] == "<=" & x == bounds[2L]))
      other <- paste0("not (", lhs, ")")
    } else {
      prior <- .prior_at(a, target, bounds, conditional)
      p <- if (startsWith(op, ">")) prior$above else prior$below
      if (endsWith(op, "=")) p <- p + prior$atom
      q <- mean(switch(op, ">" = x > bounds, ">=" = x >= bounds,
                           "<" = x < bounds, "<=" = x <= bounds))
      inverse <- switch(op, ">" = "<=", ">=" = "<", "<" = ">=", "<=" = ">")
      other <- paste(terms[1L], inverse, terms[2L])
    }
    if (!is.finite(p) || p <= 0 || p > 1 || q <= 0) {
      .invalid("The region needs positive prior and sampled posterior support.")
    }
    if (is.null(target$gate)) piece$groups <- z$contributors[[1L]]
    piece$event <- z$event
    piece$score <- log(q) - log(p)
    piece$method <- "region"
    piece$p <- p
    piece$q <- q
    piece$complement <- other
  }
  piece
}

.hypothesis_invalid <- function(message) {
  stop(errorCondition(message, class = "BayesTools_hypothesis_statement", call = NULL))
}

.test_partition <- function(pieces, pairwise) {
  ref <- pieces[[1L]]
  for (i in seq_along(pieces)) {
    a <- pieces[[i]]
    if (a$kind == "full" || isTRUE(a$negated)) .hypothesis_invalid("Use disjoint points and regions.")
    if (!identical(a$direction, ref$direction) || !setequal(a$groups, ref$groups)) {
      .hypothesis_invalid("Compare hypotheses on the same target and inclusion event.")
    }
    for (j in seq_len(i - 1L)) {
      b <- pieces[[j]]
      separated <- function(left, right) {
        left$range[2L] < right$range[1L] ||
          (left$range[2L] == right$range[1L] && !(left$inclusive[2L] && right$inclusive[1L]))
      }
      if (!separated(a,b) && !separated(b,a)) .hypothesis_invalid("The specified hypotheses overlap.")
    }
  }
  score <- vapply(pieces, function(x) x$score, numeric(1L))
  contrasts <- lapply(seq_along(pieces), function(i) {
    others <- score[-i]
    peak <- max(others)
    .test_ratio(pieces[[i]], list(kind = "others", label = "others",
                                 score = peak + log(mean(exp(others - peak)))))
  })
  pairs <- list()
  if (pairwise) {
    for (i in seq_along(pieces)) {
      for (j in which(seq_along(pieces) > i)) {
        pairs[[length(pairs) + 1L]] <- .test_ratio(pieces[[i]], pieces[[j]])
      }
    }
  }
  list(tests = contrasts, pairs = pairs)
}

.test_ratio <- function(left, right) {
  if (left$kind == "full" && right$kind == "full") .hypothesis_invalid("Both sides are unconstrained.")
  if (left$kind != "full" && !right$kind %in% c("full", "others") &&
      (!identical(left$direction, right$direction) || !setequal(left$groups, right$groups))) {
    .hypothesis_invalid("Compare the same target and inclusion event.")
  }
  target <- if (left$kind == "full") right else left
  point <- if (left$kind == "point") left else right
  list(log_bf = left$score - right$score, parameter = target$parameter, component = target$component,
       method = if (point$kind == "point") point$method else "region",
       groups = target$groups, event = target$event, alternative = left$label, null = right$label,
       prior_prob_alt = left[["p"]], posterior_prob_alt = left[["q"]],
       prior_prob_null = right[["p"]], posterior_prob_null = right[["q"]],
       prior_density = point$prior_density, posterior_density = point$posterior_density,
       diagnostics = rbind(left$diagnostics, right$diagnostics))
}

.test_statement <- function(object, statement, standardized, conditional, method, control,
                            component, parameter, pairwise) {
  parts <- trimws(strsplit(statement, "\\s+vs\\s+", perl = TRUE)[[1L]])
  if (length(parts) == 2L && grepl("!=", parts[1L], fixed = TRUE) &&
      identical(gsub("\\s", "", sub("!=", "=", parts[1L], fixed = TRUE)), gsub("\\s", "", parts[2L]))) {
    parts <- parts[2L]
  }
  pieces <- lapply(parts, function(x) {
    .test_piece(object, x, standardized, conditional, method, control, component, parameter)
  })
  if (length(pieces) > 2L) return(.test_partition(pieces, pairwise))
  first <- pieces[[1L]]
  if (length(pieces) == 1L) {
    if (first$kind == "full") .hypothesis_invalid("Supply a point or region.")
    if (first$kind == "point") {
      test <- .test_ratio(list(kind = "full", score = 0, label = first$complement), first)
    } else {
      if (first$p >= 1 || first$q >= 1) .invalid("The complement needs positive prior and posterior support.")
      other <- list(kind = "full", label = first$complement, score = log1p(-first$q) - log1p(-first$p),
                    p = 1 - first$p, q = 1 - first$q)
      test <- .test_ratio(first, other)
    }
  } else {
    for (i in seq_along(pieces)) {
      if (isTRUE(pieces[[i]]$negated)) pieces[[i]] <- list(kind = "full", score = 0, label = parts[i])
    }
    test <- .test_ratio(pieces[[1L]], pieces[[2L]])
  }
  list(tests = list(test), pairs = list())
}

.hypothesis_table <- function(object, statements, standardized, conditional, logBF, BF01, method,
                              control, component, parameter, densities, probabilities, methods, pairwise) {
  .analysis(object)
  .flag(standardized, "standardized_coefficients")
  .flag(conditional, "conditional")
  .flag(logBF, "logBF")
  .flag(BF01, "BF01")
  .flag(densities, "include_densities")
  .flag(probabilities, "include_probabilities")
  .flag(methods, "include_method")
  .flag(pairwise, "include_pairwise")
  if (!is.character(statements) || !length(statements) || anyNA(statements) || any(!nzchar(statements))) {
    .invalid("Use one or more hypothesis strings.")
  }
  if (!is.character(component) || length(component) != 1L || !component %in% c("auto", "mods", "location", "scale", "random")) {
    .unsupported("This hypothesis component")
  }
  method <- .density_method(method)
  control <- .density_controls(method, control)
  batches <- lapply(statements, function(statement) {
    .test_statement(object, statement, standardized, conditional, method, control, component, parameter, pairwise)
  })
  format_rows <- function(tests) {
    .format_tests(tests, conditional, logBF, BF01, densities, probabilities, methods)
  }
  main <- format_rows(do.call(c, unname(lapply(batches, "[[", "tests"))))
  pairs <- do.call(c, unname(lapply(batches, "[[", "pairs")))
  if (length(pairs)) attr(main, "pairwise") <- format_rows(pairs)
  main
}

.format_tests <- function(tests, conditional, logBF, BF01, densities, probabilities, methods) {
  column <- function(id, fallback = NA_real_) {
    vapply(tests, function(result) if (is.null(result[[id]])) fallback else result[[id]],
           fallback, USE.NAMES = FALSE)
  }
  table <- data.frame(component = column("component", ""), parameter = column("parameter", ""),
                      warning = NA_character_, Alternative = column("alternative", ""), Null = column("null", ""))
  log_values <- column("log_bf") * if (BF01) -1 else 1
  label <- paste0(if (logBF) "log_", if (BF01) "BF01" else "BF10")
  table[[label]] <- if (logBF) log_values else exp(log_values)
  table$BF <- table[[label]]
  table$BF_error <- vapply(tests, function(test) {
    if (is.null(test$diagnostics) || nrow(test$diagnostics) != 1L) NA_real_ else 100 * test$diagnostics$relative_mcse
  }, numeric(1L), USE.NAMES = FALSE)
  if (densities) {
    table$prior_density <- column("prior_density")
    table$posterior_density <- column("posterior_density")
  }
  if (probabilities) {
    for (field in c("prior_prob_alt", "posterior_prob_alt", "prior_prob_null", "posterior_prob_null")) {
      table[[field]] <- column(field)
    }
  }
  if (methods) table$method <- column("method", "")
  attr(table, "raw_log_BF") <- column("log_bf")
  attr(table, "raw_BF") <- exp(column("log_bf"))
  attr(table, "density_diagnostics") <- do.call(rbind, unname(lapply(tests, function(x) x$diagnostics)))
  if (conditional) {
    attr(table, "footnotes") <- vapply(tests, function(test) {
      text <- if (length(test$groups) == 1L) "its inclusion" else "inclusion of at least one of the contributing terms"
      sprintf("%s: conditional on %s (posterior probability %.3f).",
              paste(test$groups, collapse = ", "), text, mean(test$event))
    }, "", USE.NAMES = FALSE)
  }
  class(table) <- c("BayesTools_hypothesis_BF","data.frame")
  table
}

as.data.frame.BayesTools_hypothesis_BF <- function(x, row.names = NULL, optional = FALSE, ...) {
  .no_dots(...)
  # Preserve the short BF selector on the hypothesis object. A plain frame
  # exports only the oriented column and includes requested pairwise rows.
  frame <- function(table, component) {
    n <- nrow(table)
    columns <- unclass(table)
    attributes(columns) <- list(names = names(columns))
    columns[["BF"]] <- NULL
    names(columns) <- sub("^log_BF", "logBF", names(columns))
    columns$component <- rep(component, n)
    as.data.frame(columns, optional = optional, stringsAsFactors = FALSE)
  }
  out <- frame(x, "hypothesis")
  pairwise <- attr(x, "pairwise", exact = TRUE)
  if (!is.null(pairwise)) out <- rbind(out, frame(pairwise, "hypothesis/pairwise"))
  rownames(out) <- row.names
  out
}

hypothesis <- function(object, ...) UseMethod("hypothesis")
hypothesis.default <- function(object, hypothesis, ...) {
  .unsupported("A hypothesis without a fitted prior declaration")
}
bf_hypothesis <- function(object, ...) hypothesis(object, ...)
BF_hypothesis <- function(object, ...) hypothesis(object, ...)

hypothesis.brma <- function(object, hypothesis, component = "auto", standardized_coefficients = FALSE,
                            conditional = TRUE, logBF = FALSE, BF01 = FALSE, seed = NULL,
                            density_method = "qCMDE", density_control = NULL, n_samples = 10000,
                            include_densities = FALSE, include_probabilities = FALSE, include_method = FALSE,
                            include_pairwise = FALSE, ...) {
  .no_dots(...)
  .hypothesis_table(object, hypothesis, standardized_coefficients, conditional, logBF, BF01,
                    density_method, density_control, component, NULL, include_densities,
                    include_probabilities, include_method, include_pairwise)
}

hypothesis.marginal_means.brma <- function(object, hypothesis, parameter = NULL, conditional = TRUE,
                                             logBF = FALSE, BF01 = FALSE, seed = NULL, density_method = NULL,
                                             density_control = NULL, include_densities = FALSE,
                                             include_probabilities = FALSE, include_method = FALSE,
                                             include_pairwise = FALSE, ...) {
  .analysis(object)
  .no_dots(...)
  if (is.null(density_method)) {
    density_method <- object$density_method
    if (is.null(density_control)) density_control <- object$density_control
  }
  .hypothesis_table(object, hypothesis, FALSE, conditional, logBF, BF01, density_method,
                    density_control, "mods", parameter, include_densities, include_probabilities,
                    include_method, include_pairwise)
}

hypothesis_quantities <- function(object, ...) UseMethod("hypothesis_quantities")
hypothesis_quantities.brma <- function(object, transform_scaled = NULL, ...) {
  a <- .analysis(object)
  .no_dots(...)
  if (is.null(transform_scaled)) transform_scaled <- TRUE
  standardized <- !.flag(transform_scaled, "transform_scaled")
  nonlinear <- !standardized && !is.null(a$scale) && any(bt_basis(a$scale)[1L, -1L] != 0)
  random <- intersect(c("rho", a$mv$structure$cor_id), names(a$fit$model$priors))
  if (!standardized) random <- random[!vapply(random, function(id) .transformed_correlation(a, id), logical(1))]
  terms <- unique(c(a$design$terms, if (!nonlinear) "tau", random,
                    if (length(setdiff(a$scale$terms, "intercept"))) {
    paste0("log_tau_", setdiff(unique(a$scale$terms), "intercept"))
  }))
  result <- lapply(terms, function(term) {
    alias <- if (term == "intercept") {
      if (a$has_mods) "intercept" else "mu"
    } else term
    scale <- startsWith(term, "log_tau_")
    target <- .target(object, term, standardized, component = if (scale) "scale" else if (term %in% random) "random" else "mods")
    design <- if (scale) a$scale else a$design
    factors <- intersect(strsplit(target$term, ":", fixed = TRUE)[[1L]], names(design$levels))
    bracket <- length(factors) > 0L
    methods <- c("KDE", "normal", "qCMDE", if (identical(a$family, "normal")) "IWMDE")
    map <- target$weights
    available <- vapply(seq_len(nrow(map)), function(i) {
      w <- .contrast_row(map, i)
      tryCatch({
        law <- BayesTools::bt_linear_probability(a$fit$model, w, 0, TRUE, target$gate)
        bounds <- BayesTools::bt_continuous_support(a$fit$model, w, TRUE, target$gate)
        all(!is.na(bounds)) && law$atom == 0
      }, error = function(e) FALSE)
    }, logical(1))
    point <- any(available) && (is.null(target$defined) || any(target$defined))
    names <- paste(methods, collapse = ", ")
    data.frame(alias = alias, parameter = if (term %in% c("tau", random)) term else {
      if (term == "intercept" && !a$has_mods) "mu" else paste0(design$prefix, "_", gsub(":", "__xXx__", target$term))
    }, component = target$component, term = target$term, bracket = bracket, point_test = point,
    direction_test = point, contrast_test = if (bracket) point else NA,
    point_test_methods = if (point) names else "",
    contrast_test_methods = if (!bracket) NA_character_ else if (point) names else "",
    reason = if (point && !all(available)) {
      paste("Only available levels:", paste(rownames(map)[available], collapse = ", "))
    } else if (point) "" else if (!is.null(target$defined) && !any(target$defined)) {
      "The correlation is undefined in every retained state."
    } else "No supported atom-free conditional law.")
  })
  do.call(rbind, result)
}

# With two separately gated components the physical total is tau on the
# joint slab, zero off both gates and tau * sqrt(U) on a single gate.
# Both orientations of U have the declared uniform allocation law.
.total_region <- function(a, piece, conditional, op, terms) {
  law <- a$priors$tau
  gate <- a$mv$switches
  p <- a$fit$model$inclusion[gate]
  both <- prod(p)
  off <- prod(1 - p)
  one <- p[1] * (1 - p[2]) + (1 - p[1]) * p[2]
  if (conditional) {
    both <- both / (1 - off)
    one <- one / (1 - off)
    off <- 0
  }
  inside <- function(x) {
    (x > piece$range[1L] | (piece$inclusive[1L] & x == piece$range[1L])) &
      (x < piece$range[2L] | (piece$inclusive[2L] & x == piece$range[2L]))
  }
  cdf <- function(x) {
    if (x <= 0) return(0)
    if (x >= law$upper) return(1)
    if (law$distribution == "point") return((x/law$upper)^2)
    # Integrate over the allocation, splitting where the slab's support
    # begins or ends. The integral is continuous for a positive slab.
    low <- (x/law$upper)^2
    high <- if (law$lower > x) (x/law$lower)^2 else 1
    low + stats::integrate(function(u) BayesTools::bt_cdf(law, x / sqrt(u)), low, high,
                           rel.tol = 1e-7, abs.tol = 1e-10)$value
  }
  slab <- if (law$distribution == "point") inside(law$lower) else diff(BayesTools::bt_cdf(law, piece$range))
  partial <- cdf(piece$range[2L]) - cdf(piece$range[1L])
  piece$p <- unname(both * slab + one * partial + off * inside(0))
  values <- .total_sd(a, a$draws[, "tau"])
  piece$event <- if (conditional) .heterogeneity_event(a) else rep(TRUE, nrow(a$draws))
  piece$q <- mean(inside(values[piece$event]))
  if (!is.finite(piece$p) || piece$p <= 0 || piece$p > 1 || !is.finite(piece$q) || piece$q <= 0) {
    .invalid("The region needs positive prior and sampled posterior support.")
  }
  piece$complement <- if (length(op) == 2L) paste0("not (", piece$label, ")") else
    paste(terms[1L], switch(op, ">" = "<=", ">=" = "<", "<" = ">=", "<=" = ">"), terms[2L])
  piece$parameter <- "tau_total"
  piece$groups <- unname(gate)
  piece$score <- log(piece$q) - log(piece$p)
  piece$method <- "region"
  piece
}
