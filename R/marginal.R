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

.term_matrix <- function(a, term, standardized = FALSE) {
  d <- a$design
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
    keep <- rowSums(abs(block)) > 0
    W <- block[keep, , drop = FALSE] %*% W
    rownames(W) <- labels[keep]
  } else if (nrow(W) == 1L) {
    rownames(W) <- if (!a$has_mods && term == "intercept") "mu" else term
  }
  W
}

.target <- function(object, parameter, standardized = FALSE, level = FALSE) {
  a <- .analysis(object)
  marginal <- inherits(object, "marginal_means.brma")
  if (is.null(parameter)) parameter <- if (marginal) object$terms[1L] else "mu"
  term <- .term(a, parameter)
  if (marginal && !term %in% object$terms) .invalid("This term is absent from the marginal result.")
  if (marginal || level) {
    grid <- .grid(a, term)
    return(list(weights = grid$matrix, data = grid$data, gate = NULL, term = term))
  }
  list(weights = .term_matrix(a, term, standardized), gate = term, term = term)
}

.display <- function(object, parameter, conditional = FALSE, standardized = FALSE) {
  a <- .analysis(object)
  target <- .target(object, parameter, standardized)
  projection <- bt_project(a$fit, target$weights, conditional = conditional, event = target$gate)
  projection$labels <- rownames(target$weights)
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
  if (match.arg(density_method) != "KDE" || normal_approximation || !is.null(density_control) ||
      !is.null(output_measure) || !is.null(transform) || !is.null(levels)) .unsupported("This marginal method")
  if (is.null(parameter)) parameter <- unique(a$design$terms)
  if (is.null(bf)) bf <- a$averaged
  if (is.null(type)) type <- "averaged"
  if (!type %in% c("averaged","conditional") || !all(parameter %in% a$design$terms)) {
    .invalid("Unknown marginal term or conditioning type.")
  }
  bt_record("marginal_means.brma", list(schema = 1L, analysis = a, terms = parameter,
    null = null_hypothesis, type = type, bf = .flag(bf, "bf")))
}

marginal_grid <- function(object, parameter) {
  a <- .analysis(object)
  grid <- .target(object, parameter, level = TRUE)
  if (length(setdiff(names(a$design$levels), strsplit(parameter, ":", fixed = TRUE)[[1L]]))) {
    .unsupported("A single prediction row for an average over nuisance levels")
  }
  list(data = grid$data, draws = bt_project(a$fit, grid$weights)$values)
}

summary.marginal_means.brma <- function(object, type = NULL, probs = c(.025,.5,.975), logBF = FALSE,
                                        BF01 = FALSE, bf = NULL, output_measure = NULL, transform = NULL, ...) {
  a <- .analysis(object)
  .no_dots(...)
  if (!is.null(output_measure) || !is.null(transform)) .unsupported("Marginal output transformations")
  if (is.null(type)) type <- object$type
  if (is.null(bf)) bf <- object$bf
  if (!type %in% c("conditional","averaged")) .invalid("Unknown marginal conditioning type.")
  out <- lapply(object$terms, function(term) {
    X <- .target(object, term)$weights
    do.call(rbind, lapply(seq_len(nrow(X)), function(i) {
      z <- bt_project(a$fit, X[i, , drop = FALSE], conditional = type == "conditional")
      x <- as.numeric(z$values)
      ci <- setNames(as.list(unname(stats::quantile(x, probs))), paste0("CI_", probs))
      row <- data.frame(component = "marginal means", parameter = rownames(X)[i],
                        Mean = mean(x), SD = stats::sd(x), ci, check.names = FALSE)
      if (bf) {
        result <- bt_test(a$fit, .contrast_row(X, i), "=", object$null, TRUE)
        effect <- if (BF01) -result$log_bf else result$log_bf
        row[[paste0(if (logBF) "log_", if (BF01) "BF01" else "BF10")]] <- if (logBF) effect else exp(effect)
      }
      row
    }))
  })
  do.call(rbind, out)
}

as.data.frame.marginal_means.brma <- function(x, row.names = NULL, optional = FALSE,
                                              stringsAsFactors = FALSE, ...) {
  result <- summary(x, ...)
  if (!is.null(row.names)) rownames(result) <- row.names
  result
}
print.marginal_means.brma <- function(x, ...) {
  print(summary(x, ...), row.names = FALSE)
  invisible(x)
}

.contrast_row <- function(map, i) setNames(as.numeric(map[i, , drop = FALSE]), colnames(map))

# Parse only the intentionally supported language, without evaluating text.
.operand <- function(object, label, standardized) {
  level <- grepl("^[^][]+\\[[^][]+\\]$", label)
  name <- if (level) sub("\\[.*$", "", label) else label
  target <- .target(object, name, standardized, level)
  map <- target$weights
  if (level && !label %in% rownames(map)) .invalid(paste("Unknown marginal level", label))
  if (!level && nrow(map) != 1L) .invalid("Use a named factor level.")
  list(weights = .contrast_row(map, if (level) label else 1L), gate = target$gate)
}

hypothesis <- function(object, ...) UseMethod("hypothesis")

.test_statement <- function(object, statement, standardized, conditional, logBF, BF01, method) {
  a <- .analysis(object)
  if (!is.character(method) || length(method) != 1L || !method %in% c("KDE","qCMDE","IWMDE")) {
    .invalid("Unknown density method.")
  }
  if (!is.character(statement) || length(statement) != 1L || is.na(statement)) .invalid("Supply a scalar hypothesis.")
  match <- regmatches(statement, regexec("^\\s*([^<>=!]+?)\\s*([=<>])\\s*([^<>=!]+?)\\s*$", statement, perl = TRUE))[[1L]]
  if (!length(match)) .invalid("Use a single =, < or > comparison.")
  if (match[3L] == "=" && method != "KDE") .unsupported(paste("Density method", method))
  target <- .operand(object, match[2L], standardized)
  rhs <- suppressWarnings(as.numeric(match[4L]))
  if (!is.finite(rhs)) {
    right <- .operand(object, match[4L], standardized)
    if (!identical(names(target$weights), names(right$weights))) .invalid("These targets use different coordinates.")
    target$weights <- target$weights - right$weights
    target$gate <- NULL
    rhs <- 0
  }
  test <- bt_test(a$fit, target$weights, match[3L], rhs, conditional, event = target$gate)
  log_value <- if (BF01) -test$log_bf else test$log_bf
  label <- paste0(if (logBF) "log_", if (BF01) "BF01" else "BF10")
  complement <- switch(match[3L], "=" = "!=", ">" = "<=", "<" = ">=")
  pair <- c(statement, paste(match[2L], complement, match[4L]))
  null <- if (match[3L] == "=") 1L else 2L
  result <- data.frame(component = "location", parameter = match[2L], warning = NA_character_,
                       Alternative = pair[3L - null], Null = pair[null])
  result[[label]] <- if (logBF) log_value else exp(log_value)
  result$BF_error <- NA_real_
  attr(result, "raw_log_BF") <- log_value
  attr(result, "raw_BF") <- exp(log_value)
  if (conditional) {
    text <- if (length(test$groups) == 1L) "its inclusion" else "inclusion of at least one of the contributing terms"
    attr(result, "footnotes") <- sprintf("%s: conditional on %s (posterior probability %.3f).",
      paste(test$groups, collapse = ", "), text, mean(test$event))
  }
  class(result) <- c("BayesTools_hypothesis_BF","data.frame")
  result
}

hypothesis.brma <- function(object, hypothesis, component = "auto", standardized_coefficients = FALSE,
                            conditional = TRUE, logBF = FALSE, BF01 = FALSE, seed = NULL,
                            density_method = "qCMDE", density_control = NULL, n_samples = 10000,
                            include_densities = FALSE, include_probabilities = FALSE, include_method = FALSE,
                            include_pairwise = FALSE, ...) {
  .analysis(object)
  .no_dots(...)
  if (!component %in% c("auto","mods") || !is.null(density_control) || include_densities ||
      include_probabilities || include_method || include_pairwise) .unsupported("This hypothesis option")
  .test_statement(object, hypothesis, standardized_coefficients, conditional, logBF, BF01, density_method)
}

hypothesis.marginal_means.brma <- function(object, hypothesis, parameter = NULL, conditional = TRUE,
                                             logBF = FALSE, BF01 = FALSE, seed = NULL, density_method = NULL,
                                             density_control = NULL, include_densities = FALSE,
                                             include_probabilities = FALSE, include_method = FALSE,
                                             include_pairwise = FALSE, ...) {
  .analysis(object)
  .no_dots(...)
  if (!is.null(parameter) || !is.null(density_control) || include_densities ||
      include_probabilities || include_method || include_pairwise) .unsupported("This marginal hypothesis option")
  .test_statement(object, hypothesis, FALSE, conditional, logBF, BF01, if (is.null(density_method)) "KDE" else density_method)
}
