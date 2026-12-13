# Predictions and scores read the same physical rows used in fitting.
.location <- function(a, matrix = a$design$matrix) {
  if (missing(matrix)) return(BayesTools::bt_formula_at(a$fit))
  as.matrix(bt_samples(a$fit$population, a$design$ids)) %*% t(matrix)
}

.observed_location <- function(a, mu) {
  b <- a$bias
  if (is.null(b)) return(mu)
  for (term in intersect(c("PET", "PEESE"), b$kind)) {
    offset <- if (term == "PET") a$se else a$se^2
    mu <- mu + b$sign * outer(a$draws[, term], offset * !b$exempt)
  }
  mu
}

log_lik <- function(object, ...) UseMethod("log_lik")

log_lik.brma <- function(object, unit = "estimate", ...) {
  a <- .analysis(object)
  .no_dots(...)
  if (!identical(unit, "estimate")) .unsupported("A grouped score")
  mu <- .observed_location(a, .location(a))
  sigma <- sqrt(outer(a$draws[, "tau"]^2, a$se^2, "+"))
  ll <- stats::dnorm(rep(a$y, each = nrow(mu)), mu, sigma, log = TRUE)
  dim(ll) <- dim(mu)
  b <- a$bias
  if (!is.null(b) && length(b$cuts) > 2L) {
    weights <- a$draws[, sprintf("omega[%d]", seq_len(length(b$cuts) - 1L)), drop = FALSE]
    for (i in which(!b$exempt)) {
      z <- outer(b$sign * mu[, i], b$z * a$se[i], function(m, c) c - m) / sigma[, i]
      upper <- z[, -ncol(z), drop = FALSE]
      lower <- z[, -1L, drop = FALSE]
      prob <- stats::pnorm(upper) - stats::pnorm(lower)
      right <- lower > 0
      prob[right] <- stats::pnorm(-lower[right]) - stats::pnorm(-upper[right])
      denominator <- rowSums(weights * prob)
      if (any(denominator <= 0)) .unsupported("A selection normalizer beyond the numerical range")
      ll[, i] <- ll[, i] + log(weights[, b$region[i]]) - log(denominator)
    }
  }
  colnames(ll) <- paste0("yi[", seq_len(ncol(ll)), "]")
  ll
}

.prediction <- function(values, chains, probs) {
  colnames(values) <- sprintf("mu[%d]", seq_len(ncol(values)))
  rownames(values) <- NULL
  structure(values, class = c("brma_samples", "matrix", "array"), chains = chains, probs = probs)
}

predict.brma <- function(object, newdata = NULL, type = "terms", as_measure = TRUE,
                         output_measure = NULL, transform = NULL, probs = c(.025, .975),
                         bias_adjusted = TRUE, quiet = FALSE, conditional = FALSE, V_new = NULL,
                         conditioning_depth = "marginal", ...) {
  a <- .analysis(object)
  .no_dots(...)
  if (!is.null(V_new) || !is.null(output_measure) || !is.null(transform) ||
      !identical(conditioning_depth, "marginal") || !identical(as_measure, TRUE)) {
    .unsupported("That prediction scale or conditioning target")
  }
  if (!identical(type, "terms")) .unsupported(paste("Prediction type", type))
  if (!.flag(bias_adjusted, "bias_adjusted") && !is.null(newdata) && !is.null(a$bias)) {
    .unsupported("New-data predictions with sampling bias")
  }
  value <- if (isTRUE(newdata)) {
    .location(a, matrix(colMeans(a$design$matrix), nrow = 1L))
  } else BayesTools::bt_formula_at(a$fit, newdata)
  if (!bias_adjusted) value <- .observed_location(a, value)
  keep <- if (.flag(conditional, "conditional")) a$events[, "intercept"] else rep(TRUE, nrow(value))
  if (!any(keep)) .invalid("No sampled model satisfies this condition.")
  .prediction(value[keep, , drop = FALSE], if (conditional) rep(1L, sum(keep)) else a$chain, probs)
}

as.data.frame.brma_samples <- function(x, row.names = NULL, optional = FALSE, ...) {
  as.data.frame.matrix(unclass(x), row.names = row.names, optional = optional, ...)
}

summary.brma_samples <- function(object, probs = NULL, ...) {
  .no_dots(...)
  if (is.null(probs)) probs <- attr(object, "probs", exact = TRUE)
  values <- unclass(object)
  if (!is.numeric(probs) || !length(probs) || any(!is.finite(probs) | probs < 0 | probs > 1)) {
    .invalid("Supply quantile probabilities in [0,1].")
  }
  ci <- vapply(seq_len(ncol(values)), function(i) {
    unname(stats::quantile(values[, i], probs))
  }, numeric(length(probs)))
  ci <- t(matrix(ci, nrow = length(probs), ncol = ncol(values)))
  colnames(ci) <- paste0("CI_", probs)
  data.frame(component = "prediction", parameter = colnames(values),
             Mean = colMeans(values), Median = apply(values, 2L, stats::median),
             ci, row.names = NULL, check.names = FALSE)
}

# Allocate public names once, before the sampler runs. A moderator must
# never overwrite a model indicator, even if its own values are binary.
.draw_layout <- function(design, has_mods, model) {
  layout <- list()
  keys <- c(design$terms, "tau")
  ids <- c(design$ids, "tau")
  for (j in seq_along(ids)) {
    label <- if (has_mods || ids[j] != "mu_intercept") ids[j] else "mu"
    if (keys[j] %in% names(model$gates) && !duplicated(keys)[j]) {
      name <- paste0(sub("\\[[0-9]+\\]$", "", label), "_indicator")
      layout[[length(layout) + 1L]] <- list(name = name, key = keys[j], gate = TRUE)
    }
    layout[[length(layout) + 1L]] <- list(name = label, key = ids[j], gate = FALSE)
  }
  for (id in setdiff(names(model$bindings), ids)) {
    layout[[length(layout) + 1L]] <- list(name = id, key = id, gate = FALSE)
  }
  labels <- vapply(layout, function(row) row$name, "")
  if (anyDuplicated(labels)) {
    .invalid(paste("Rename the moderator that collides with", labels[anyDuplicated(labels)]))
  }
  setNames(layout, labels)
}

.public_draws <- function(a) {
  do.call(cbind, lapply(a$layout, function(row) {
    if (row$gate) 1 + a$events[, row$key] else a$draws[, row$key]
  }))
}

.draw_array <- function(x, chains) {
  size <- table(chains)
  if (!length(size) || length(unique(size)) != 1L || length(chains) != nrow(x)) {
    .invalid("The retained rows do not form complete chains.")
  }
  posterior::as_draws_array(array(as.numeric(x), c(as.integer(size[1L]), length(size), ncol(x)),
    dimnames = list(NULL, NULL, colnames(x))))
}
as_draws_array.brma <- function(x, include_auxiliary = FALSE, ...) {
  a <- .analysis(x)
  .no_dots(...)
  .draw_array(.public_draws(a), a$chain)
}
as_draws_matrix.brma <- function(x, include_auxiliary = FALSE, ...) {
  posterior::as_draws_matrix(as_draws_array.brma(x, include_auxiliary, ...))
}
as_draws_array.brma_samples <- function(x, ...) .draw_array(x, attr(x, "chains", exact = TRUE))
as_draws_matrix.brma_samples <- function(x, ...) posterior::as_draws_matrix(as_draws_array.brma_samples(x))
