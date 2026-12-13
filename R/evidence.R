logml <- function(x, ...) UseMethod("logml")
add_marglik <- function(object, ...) UseMethod("add_marglik")
add_loo <- function(object, ...) UseMethod("add_loo")

.evidence_error <- function(message) {
  stop(errorCondition(message, class = "RoBMA_evidence_error", call = NULL))
}

# Write beta = m + S z with independent standard normals z. A point
# coefficient shifts the mean but contributes no column to the Gaussian
# integral. The factorization below has dimension equal to the number of
# uncertain coefficients, irrespective of the number of studies.
.gaussian_evidence <- function(y, se, design, coefficients) {
  normal <- vapply(coefficients, function(law) {
    if (law$distribution == "point") return(FALSE)
    if (law$distribution != "normal" || is.finite(law$lower) || is.finite(law$upper)) {
      .unsupported("Marginal likelihood with a truncated or non-Gaussian coefficient")
    }
    TRUE
  }, logical(1))
  means <- vapply(coefficients, function(law) {
    if (law$distribution == "point") law$parameters$location else law$parameters$mean
  }, numeric(1))
  residual <- y - as.numeric(design %*% means)
  scales <- vapply(coefficients[normal], function(law) law$parameters$sd, numeric(1))
  k <- length(scales)
  if (k) loading <- sweep(design[, normal, drop = FALSE], 2L, scales, "*")

  function(tau) {
    # Stable hypot(se, tau), including exactly tau = 0.
    largest <- pmax(se, tau)
    sd <- largest * sqrt((se / largest)^2 + (tau / largest)^2)
    if (!k) return(sum(stats::dnorm(residual, 0, sd, log = TRUE)))
    u <- loading / sd
    b <- residual / sd
    factor <- tryCatch(chol(diag(k) + crossprod(u)), error = function(e) {
      .evidence_error("The Gaussian prior integral is ill-conditioned. Rescale the response or predictors.")
    })
    center <- backsolve(factor, forwardsolve(t(factor), crossprod(u, b)))
    # Evaluate the residual sum of squares without subtracting nearly
    # equal quadratic forms. The determinant lemma gives the normalizer.
    rss <- sum((b - u %*% center)^2) + sum(center^2)
    -.5 * (length(y) * log(2 * pi) + rss) - sum(log(sd)) - sum(log(diag(factor)))
  }
}

.integrate_heterogeneity <- function(likelihood, law, y, se) {
  if (law$lower < 0) .unsupported("Marginal likelihood with negative heterogeneity support")
  if (law$distribution == "point") return(likelihood(law$parameters$location))

  # Partition at prior and observation scales. The full support, including
  # an infinite upper tail, enters the integral. The pilot maximum is only
  # a common scaling constant for the numerical integration.
  quantiles <- BayesTools::bt_quantile(law, c(.001, .5, .999))
  # Integrate in prior-median units. Otherwise the first evaluation of
  # an infinite tail can miss it entirely after changing response units.
  unit <- quantiles[2L]
  if (!.positive(unit)) .evidence_error("The heterogeneity median cannot be represented.")
  lo <- law$lower / unit
  hi <- law$upper / unit
  pilot <- c(quantiles, min(se), stats::median(se), max(abs(y))) / unit
  interior <- pilot[pilot > lo & pilot < hi]
  if (!length(interior) || any(!is.finite(pilot)) || (is.finite(law$upper) && !is.finite(hi))) {
    .evidence_error("The heterogeneity interval cannot be resolved.")
  }
  kernel <- function(x) {
    tau <- x * unit
    if (any(!is.finite(tau))) .evidence_error("Rescale the heterogeneity prior and study effects.")
    BayesTools::bt_log_density(law, tau) + vapply(tau, likelihood, numeric(1)) + log(unit)
  }
  mode <- stats::optimize(kernel, c(lo, max(interior)), maximum = TRUE)$maximum
  cuts <- sort(unique(c(lo, interior, mode, hi)))
  heights <- kernel(cuts[is.finite(cuts)])
  if (!any(is.finite(heights))) .evidence_error("The marginal likelihood cannot be scaled.")
  shift <- max(heights[is.finite(heights)])
  integrand <- function(x) exp(kernel(x) - shift)
  total <- error <- 0
  for (i in seq_len(length(cuts) - 1L)) {
    part <- tryCatch(stats::integrate(integrand, cuts[i], cuts[i + 1L],
                                     rel.tol = 1e-8, abs.tol = 1e-12, subdivisions = 500L),
      error = function(e) .evidence_error(paste("Heterogeneity integration failed.", conditionMessage(e))))
    total <- total + part$value
    error <- error + part$abs.error
  }
  if (!is.finite(total) || total <= 0 || !is.finite(error) || error > total * 1e-6) {
    .evidence_error("The heterogeneity integral did not achieve the required precision.")
  }
  shift + log(total)
}

.log_evidence <- function(analysis) {
  if (!is.null(analysis$bias)) .unsupported("Marginal likelihood for publication-bias models")
  model <- analysis$fit$model
  ids <- analysis$design$ids
  if (!identical(names(model$priors), c(ids, "tau"))) {
    .unsupported("Marginal likelihood for this parameter layout")
  }
  # Each shared gate contributes its prior probability once. Integrate the
  # conditional likelihood even for branches absent from the stored draws.
  gates <- names(model$gates)
  if (length(gates) > 8L) .unsupported("Marginal likelihood with more than eight inclusion gates")
  probabilities <- model$inclusion[gates]
  terms <- vapply(seq_len(2^length(gates)) - 1L, function(index) {
    on <- as.logical(intToBits(index)[seq_along(gates)])
    inactive <- names(model$groups)[model$groups %in% gates[!on]]
    laws <- model$priors
    if (length(inactive)) laws[inactive] <- model$nulls[inactive]
    likelihood <- .gaussian_evidence(analysis$y, analysis$se, analysis$design$matrix, laws[ids])
    value <- .integrate_heterogeneity(likelihood, laws[["tau"]], analysis$y, analysis$se)
    value + sum(log(probabilities[on])) + sum(log1p(-probabilities[!on]))
  }, numeric(1))
  if (any(!is.finite(terms))) .evidence_error("A model's log marginal likelihood is not finite.")
  peak <- max(terms)
  peak + log(sum(exp(terms - peak)))
}

logml.brma <- function(x, ...) {
  analysis <- .analysis(x)
  .no_dots(...)
  cached <- analysis$results[["logml"]]
  if (!is.null(cached)) return(cached)
  .log_evidence(analysis)
}

add_marglik.brma <- function(object, parallel = NULL, cores = NULL, repetitions = 1L,
                             method = "quadrature", maxiter = NULL, silent = TRUE, ...) {
  analysis <- .analysis(object)
  .no_dots(...)
  .flag(silent, "silent")
  if ((!is.null(parallel) && .flag(parallel, "parallel")) || !is.null(cores) ||
      !identical(method, "quadrature") || !.positive(repetitions) || repetitions != 1L ||
      !is.null(maxiter)) .unsupported("Parallel or bridge-sampling controls")
  .with_result(object, "logml", .log_evidence(analysis))
}

.evidence_likelihood <- function(object, unit) {
  if (!identical(unit, "estimate")) .unsupported("A predictive comparison unit other than 'estimate'")
  values <- log_lik(object)
  if (!is.matrix(values) || !is.numeric(values) || any(!is.finite(values)) ||
      ncol(values) != length(.analysis(object)$y)) {
    .evidence_error("Predictive comparison requires a finite log likelihood per draw and estimate.")
  }
  values
}

.compute_loo <- function(object, unit, r_eff = NULL, parallel = FALSE, ...) {
  .no_dots(...)
  if (.flag(parallel, "parallel")) .unsupported("Parallel leave-one-out evaluation")
  values <- .evidence_likelihood(object, unit)
  if (is.null(r_eff)) {
    chain <- .analysis(object)$chain
    if (length(chain) != nrow(values)) .evidence_error("Chain labels and likelihood draws do not align.")
    # Relative efficiency is invariant to a per-study scale factor. An
    # exactly constant likelihood has no Monte Carlo variation.
    variable <- apply(values, 2L, function(x) any(x != x[1L]))
    r_eff <- rep(1, ncol(values))
    if (any(variable)) {
      block <- values[, variable, drop = FALSE]
      centered <- sweep(block, 2L, apply(block, 2L, max), "-")
      r_eff[variable] <- loo::relative_eff(exp(centered), chain_id = chain, cores = 1L)
    }
  }
  if (!is.numeric(r_eff) || !is.null(dim(r_eff)) || !length(r_eff) %in% c(1L, ncol(values)) ||
      any(!is.finite(r_eff) | r_eff <= 0)) {
    .invalid("Use one positive finite relative efficiency or one per estimate.")
  }
  loo::loo(values, r_eff = r_eff, save_psis = TRUE, cores = 1L)
}

add_loo.brma <- function(object, unit = "estimate", r_eff = NULL, parallel = FALSE, ...) {
  .analysis(object)
  .with_result(object, "loo", .compute_loo(object, unit, r_eff, parallel, ...))
}

loo.brma <- function(x, unit = "estimate", ...) {
  analysis <- .analysis(x)
  if (!identical(unit, "estimate")) .unsupported("A predictive comparison unit other than 'estimate'")
  cached <- analysis$results[["loo"]]
  if (!is.null(cached) && ...length() == 0L) return(cached)
  .compute_loo(x, unit, ...)
}

waic.brma <- function(x, unit = "estimate", ...) {
  .analysis(x)
  .no_dots(...)
  loo::waic(.evidence_likelihood(x, unit))
}
