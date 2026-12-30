add_marglik <- function(object, ...) UseMethod("add_marglik")
add_loo <- function(object, ...) UseMethod("add_loo")

.evidence_error <- function(message) {
  stop(errorCondition(message, class = c("RoBMA_evidence_error", "RoBMA_error"), call = NULL))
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

.heterogeneity_grid <- function(lo, hi, interior, quantiles) {
  # A wide finite interval beyond the last prior quantile can contain
  # most of the posterior. All initial integration nodes may miss the
  # peak and report exactly zero error. Keep adjacent positive pilot
  # scales within a factor of four, including the final finite endpoint.
  # A narrow prior away from zero needs local cuts around its median as
  # well. Continue from each outer quantile up to one prior-median unit.
  for (edge in quantiles[c(1L, 3L)]) {
    step <- edge - 1
    while (step != 0 && abs(step) < .25) {
      step <- 4 * step
      next_cut <- 1 + step
      if (next_cut > lo && next_cut < hi) interior <- c(interior, next_cut)
    }
  }
  cuts <- sort(unique(c(lo, interior, hi)))
  positive <- log(cuts[is.finite(cuts) & cuts > 0])
  for (j in which(diff(positive) > log(4))) {
    gap <- positive[c(j, j + 1L)]
    n <- max(2L, ceiling(diff(gap) / log(4)))
    cuts <- c(cuts, exp(seq(gap[1L], gap[2L], length.out = n + 1L)[2:n]))
  }
  sort(unique(cuts))
}

.integrate_heterogeneity <- function(likelihood, law, y, se) {
  if (law$lower < 0) .unsupported("Marginal likelihood with negative heterogeneity support")
  if (law$distribution == "point") return(likelihood(law$parameters$location))
  if (.improper_law(law)) .unsupported("Deterministic quadrature with an improper prior of the heterogeneity. Use the bridge of add_marglik()")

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
  cuts <- .heterogeneity_grid(lo, hi, interior, quantiles / unit)
  finite <- cuts[is.finite(cuts)]
  heights <- kernel(finite)
  heights[!is.finite(heights)] <- -Inf
  if (!any(is.finite(heights))) .evidence_error("The marginal likelihood cannot be scaled.")
  peak <- which.max(heights)
  bounds <- finite[c(max(1L, peak - 1L), min(length(finite), peak + 1L))]
  mode <- stats::optimize(kernel, bounds, maximum = TRUE)
  shift <- max(heights, mode$objective)
  cuts <- sort(unique(c(cuts, mode$maximum)))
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

.can_gaussian_evidence <- function(analysis, allow_none_bias = FALSE) {
  if ((!is.null(analysis$family) && analysis$family != "normal") ||
      !is.null(analysis$scale) || !is.null(analysis$V) || !is.null(analysis$weights) ||
      isTRUE(analysis$multilevel) || !is.null(analysis$cluster) || !is.null(analysis$budget)) {
    return(FALSE)
  }
  if (!is.null(analysis$bias) && (!allow_none_bias || !any(analysis$bias$kind == "none"))) {
    return(FALSE)
  }
  model <- analysis$fit$model
  ids <- analysis$design$ids
  identical(names(model$priors), c(ids, "tau"))
}

.gaussian_state_log_evidence <- function(analysis, gate_on, mix_choice = NULL) {
  model <- analysis$fit$model
  ids <- analysis$design$ids
  gates <- names(model$gates)
  laws <- model$priors
  if (length(gates)) {
    on <- unname(as.logical(gate_on[gates]))
    inactive <- names(model$groups)[model$groups %in% gates[!on]]
    if (length(inactive)) laws[inactive] <- model$nulls[inactive]
  }
  if (length(mix_choice)) {
    for (id in names(mix_choice)) {
      ch <- mix_choice[[id]]
      if (!is.na(ch) && ch > 0L && inherits(laws[[id]], "bt_mixture")) {
        laws[[id]] <- laws[[id]]$laws[[ch]]
      }
    }
  }
  design <- analysis$design$matrix
  for (id in names(model$modifiers)) {
    multiplier <- model$modifiers[[id]]
    if (is.character(multiplier)) {
      source <- laws[[multiplier]]
      if (source$distribution != "point") {
        .unsupported("Deterministic quadrature with stochastic coefficient multipliers. Use add_marglik()")
      }
      multiplier <- source$lower
    }
    design[, id] <- multiplier * design[, id]
  }
  component <- vapply(BayesTools::bt_components(laws), function(branch) {
    likelihood <- .gaussian_evidence(analysis$y, analysis$se, design, branch$laws[ids])
    log(branch$probability) + .integrate_heterogeneity(likelihood, branch$laws[["tau"]], analysis$y, analysis$se)
  }, 0)
  max(component) + log(sum(exp(component - max(component))))
}

.log_evidence <- function(analysis) {
  if ((!is.null(analysis$family) && analysis$family != "normal") || !is.null(analysis$bias) ||
      !is.null(analysis$scale) || !is.null(analysis$V) || !is.null(analysis$weights) ||
      isTRUE(analysis$multilevel) || !is.null(analysis$cluster)) {
    .unsupported("Gaussian quadrature for this model. Use add_marglik() where a joint bridge is available")
  }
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
    names(on) <- gates
    value <- .gaussian_state_log_evidence(analysis, on)
    value + sum(log(probabilities[on])) + sum(log1p(-probabilities[!on]))
  }, numeric(1))
  if (any(!is.finite(terms))) .evidence_error("A model's log marginal likelihood is not finite.")
  peak <- max(terms)
  peak + log(sum(exp(terms - peak)))
}

# BayesTools binds the model and auxiliary priors. Publication models add
# coordinates on the original prior scale. By Dirichlet neutrality the
# successive ratios of tail masses are independent Betas, even when two
# observed intervals share the same local publication weight or when a
# coarse/fine pair uses the nested weight parameterization.
.bias_branch_spec <- function(a, j) {
  b <- a$bias
  mechanism <- b$branches[[j]]
  slope_terms <- intersect(c("PET", "PEESE"), b$kind)
  n_bins <- length(b$cuts) - 1L
  omega_names <- if (n_bins > 1L) sprintf("omega[%d]", seq_len(n_bins)) else character()

  zero_slopes <- function(active = character()) {
    inactive <- setdiff(slope_terms, active)
    if (length(inactive)) stats::setNames(rep(0, length(inactive)), inactive) else numeric(0)
  }

  if (mechanism$kind == "none") {
    return(list(type = "none", branch = j, laws = list(), omega = omega_names,
                fixed = if (length(omega_names)) rep(1, length(omega_names)) else NULL,
                map = if (length(omega_names)) seq_along(omega_names) else NULL,
                constants = c(bias_indicator = as.numeric(j), zero_slopes())))
  }
  if (mechanism$kind %in% c("PET", "PEESE")) {
    return(list(type = "coefficient", branch = j,
                laws = stats::setNames(list(mechanism$law), mechanism$kind),
                omega = omega_names,
                fixed = if (length(omega_names)) rep(1, length(omega_names)) else NULL,
                map = if (length(omega_names)) seq_along(omega_names) else NULL,
                constants = c(bias_indicator = as.numeric(j), zero_slopes(mechanism$kind))))
  }
  if (mechanism$kind != "selection") .unsupported("This publication mechanism in a joint bridge")
  bins <- b$map[[j]]
  local <- seq_len(length(mechanism$steps) + 1L)
  omega <- sprintf("omega[%d]", seq_along(bins))
  if (anyNA(match(local, bins)) || !all(omega %in% colnames(a$draws))) {
    .evidence_error("Selection coordinates do not cover the declared weight intervals.")
  }
  weights <- mechanism$weights
  plan <- list(type = weights$type, branch = j, map = bins, omega = omega,
               local = omega[match(local, bins)],
               constants = c(bias_indicator = as.numeric(j), zero_slopes()))
  if (weights$type == "fixed") {
    plan$fixed <- weights$omega
    plan$laws <- list()
  } else if (weights$type == "cumulative") {
    alpha <- weights$alpha
    plan$laws <- lapply(local[-length(local)], function(k) {
      BayesTools::prior("beta", list(sum(alpha[-seq_len(k)]), alpha[k]))
    })
    names(plan$laws) <- paste0("weight_ratio", local[-1L])
    branch_odds <- if (length(b$odds_by_branch) >= j) b$odds_by_branch[[j]] else NULL
    if (is.null(branch_odds) && length(b$branches) == 1L) branch_odds <- b$odds
    if (min(alpha) < 0.5 && is.null(branch_odds)) {
      .evidence_error("Sparse cumulative selection weights require monitored raw logit coordinates.")
    }
    plan$odds <- branch_odds
  } else if (weights$type == "independent") {
    law <- weights$prior
    plan$log_scale <- identical(weights$scale, "log_omega")
    if (!plan$log_scale && law$lower < 0) .evidence_error("A weight prior requires nonnegative support.")
    if (law$distribution == "point") {
      value <- if (plan$log_scale) exp(law$parameters$location) else law$parameters$location
      if (!is.finite(value) || (plan$log_scale && value == 0)) .evidence_error("Invalid fixed selection weight.")
      plan$fixed <- c(1, rep(value, length(local) - 1L))
      plan$laws <- list()
    } else {
      plan$laws <- stats::setNames(rep(list(law), length(local) - 1L), paste0("weight_coordinate", local[-1L]))
    }
  } else .unsupported("This selection prior in a joint bridge")
  plan
}

.bias_bridge_spec <- function(a) {
  b <- a$bias
  if (is.null(b)) return(NULL)
  plans <- lapply(seq_along(b$branches), function(j) .bias_branch_spec(a, j))
  names(plans) <- as.character(seq_along(b$branches))
  if (length(plans) == 1L) {
    return(c(plans[[1L]], list(branches = plans, prior = b$prior, multi = FALSE)))
  }
  list(branches = plans, prior = b$prior, multi = TRUE)
}

.bias_bridge_coordinates <- function(draws, plan, chains_raw = NULL, rows = NULL) {
  if (!length(plan$laws)) {
    return(list(laws = list(), values = matrix(numeric(0), nrow(draws), 0L),
                constants = plan$constants))
  }
  if (!nrow(draws)) {
    empty <- matrix(numeric(0), 0L, length(plan$laws), dimnames = list(NULL, names(plan$laws)))
    return(list(values = empty, laws = plan$laws,
                logits = if (length(plan$odds)) names(plan$laws) else character(),
                constants = plan$constants))
  }
  if (length(plan$odds)) {
    z <- chains_raw[rows, plan$odds, drop = FALSE]
    colnames(z) <- names(plan$laws)
    return(list(values = z, laws = plan$laws, logits = names(plan$laws), constants = plan$constants))
  }
  if (plan$type == "coefficient") {
    block <- draws[, names(plan$laws), drop = FALSE]
  } else if (plan$type == "cumulative") {
    active <- draws[, plan$local, drop = FALSE]
    if (any(!is.finite(active) | active <= 0)) {
      .evidence_error("Cumulative weights must be positive to identify the bridge ratios.")
    }
    block <- active[, -1L, drop = FALSE] / active[, -ncol(active), drop = FALSE]
  } else {
    block <- draws[, plan$local[-1L], drop = FALSE]
    if (plan$log_scale) {
      if (any(block <= 0)) .evidence_error("A log weight cannot be recovered from zero.")
      block <- log(block)
    }
  }
  colnames(block) <- names(plan$laws)
  list(values = block, laws = plan$laws, constants = plan$constants)
}

.integrated_cluster <- function(a) {
  isTRUE(a$multilevel) && a$family == "normal" && !.selected(a) && is.null(a$V)
}

# Every proposal, including the scalar path for fixed models, passes
# through the same map from bridge coordinates to the fitted target.
.bridge_callback <- function(batch) {
  force(batch)
  scalar <- function(theta) {
    draws <- matrix(theta, nrow = 1L, dimnames = list(NULL, names(theta)))
    batch(draws)[[1L]]
  }
  structure(scalar, bt_batch = batch)
}

# Resolve the caller policy once for a bridge. A separately serialized
# callback can also land in a fresh process outside bt_bridge's own pool.
.selection_threads <- function(a) {
  policy <- a$bridge_execution
  if (!is.null(policy)) {
    if (!identical(policy$controller, Sys.getpid())) return(1L)
    return(policy$threads)
  }
  threads <- RoBMA.get_option("native_threads")
  if (!is.na(threads)) return(threads)
  if (isTRUE(a$parallel)) RoBMA.get_option("max_cores") else 1L
}

.bridge_likelihood <- function(a, spec, workers = 1L) {
  force(spec)
  threads <- if (workers > 1L) 1L else .selection_threads(a)
  # Only the declaration and supplied proposal rows define this evaluation.
  # Keep the chains, previous estimates and sampler state off the socket.
  a <- a$spec
  a$bridge_execution <- list(controller = Sys.getpid(), threads = threads)
  .bridge_callback(function(draws) {
    if (!is.null(spec)) {
      if (!"bias_indicator" %in% colnames(draws)) {
        draws <- cbind(draws, bias_indicator = 1)
      }
      branch_id <- unique(as.integer(draws[, "bias_indicator"]))
      if (length(branch_id) != 1L) .evidence_error("Bridge likelihood batch must share one bias branch.")
      plan <- spec$branches[[as.character(branch_id)]]
      if (length(plan$omega)) {
        if (is.null(plan$fixed)) {
          free <- draws[, names(plan$laws), drop = FALSE]
          if (isTRUE(plan$log_scale)) {
            free <- exp(free)
            if (any(!is.finite(free) | free == 0)) .evidence_error("A proposed log weight cannot be represented.")
          }
          if (plan$type == "cumulative") {
            for (j in seq_len(ncol(free))[-1L]) free[, j] <- free[, j - 1L] * free[, j]
          }
          weights <- cbind(1, free)
        } else {
          weights <- matrix(plan$fixed, nrow(draws), length(plan$fixed), byrow = TRUE)
        }
        omega <- weights[, plan$map, drop = FALSE]
        colnames(omega) <- plan$omega
        draws <- cbind(draws, omega)
      }
    }
    # The bridge knows only the part 1 / tau of a Jeffreys prior.
    prior <- if (.jeffreys_tau(a)) .jeffreys_factor(a, draws) else 0
    if (.integrated_cluster(a)) return(rowSums(.cluster_terms(a, "cluster", TRUE, draws)) + prior)
    .joint_log_lik(a, draws) + prior
  })
}

.bridge_count <- function(x, name) {
  if (!.positive(x) || !is.null(dim(x)) || x != floor(x) || x > .Machine$integer.max) {
    .invalid(paste("Supply a positive integer for", name))
  }
  as.integer(x)
}

.bridge_estimate <- function(a, parallel, cores, repetitions, method, maxiter, silent) {
  spec <- .bias_bridge_spec(a)
  is_product <- length(a$fit$model$gates) > 0L || length(a$fit$model$mixtures) > 0L ||
    (!is.null(spec) && isTRUE(spec$multi))
  chains_raw <- if (!is.null(spec) && any(vapply(spec$branches, function(bp) length(bp$odds) > 0L, logical(1)))) {
    do.call(rbind, lapply(a$fit$execution$chains, as.matrix))
  } else NULL

  extra <- NULL
  discrete <- NULL
  if (is_product && !is.null(spec)) {
    discrete <- list(
      state = as.character(as.integer(a$draws[, "bias_indicator"])),
      log_prior = stats::setNames(log(spec$prior), names(spec$branches)),
      extra = function(state_key, rows, physical) {
        bp <- spec$branches[[state_key]]
        .bias_bridge_coordinates(physical[rows, , drop = FALSE], bp, chains_raw = chains_raw, rows = rows)
      }
    )
  } else if (!is.null(spec)) {
    bp <- spec$branches[[1L]]
    if (length(bp$laws)) {
      extra <- function(draws) {
        res <- .bias_bridge_coordinates(draws, bp, chains_raw = chains_raw, rows = seq_len(nrow(draws)))
        res$constants <- NULL
        res
      }
    }
  }
  integrated <- if (.integrated_cluster(a)) .auxiliary_names(a, "gamma") else character()
  state_log_evidence <- if (.can_gaussian_evidence(a, allow_none_bias = TRUE)) {
    function(desc) {
      if (!is.null(a$bias)) {
        b_idx <- suppressWarnings(as.integer(desc$domain_key))
        if (is.na(b_idx) || b_idx < 1L || b_idx > length(a$bias$kind) ||
            !identical(a$bias$kind[b_idx], "none")) {
          return(NA_real_)
        }
      }
      tryCatch(.gaussian_state_log_evidence(a, desc$gate_on, desc$mix_choice),
               error = function(e) NA_real_)
    }
  } else NULL
  workers <- if (parallel) cores else 1L
  result <- tryCatch(
    BayesTools::bt_bridge(a$fit, .bridge_likelihood(a, spec, workers), extra = extra,
      integrated_auxiliary = integrated, discrete = discrete,
      state_log_evidence = state_log_evidence, seed = a$controls$seed,
      method = method, repetitions = repetitions, maxiter = maxiter,
      cores = workers, silent = silent),
    bt_bridge_repetition_failure = function(e) {
      stop(errorCondition(conditionMessage(e),
        class = c("RoBMA_marglik_repetition_failure", "RoBMA_marglik_error"), parent = e, call = NULL))
    },
    BayesTools_marglik_rank_deficiency = function(e) {
      stop(errorCondition(conditionMessage(e),
        class = c("RoBMA_marglik_rank_deficiency", "RoBMA_marglik_error"), parent = e, call = NULL,
        reason = e$reason, rank = e$rank, n_coordinates = e$n_coordinates, n_draws = e$n_draws,
        dependent_coordinates = e$dependent_coordinates))
    },
    bt_bridge_error = function(e) .evidence_error(conditionMessage(e))
  )
  # The constant of a flat prior depends on the units and the coding of its
  # columns, so that comparisons need the same ones.
  flat <- sort(intersect(names(Filter(.improper_law, a$model$priors)), a$design$ids))
  if (length(flat)) attr(result$bridge$improper_priors, "units") <- unname(a$design$matrix[, flat, drop = FALSE])
  list(value = result$logml, bridge = result$bridge,
       diagnostics = result[setdiff(names(result), c("bridge", "logml"))])
}

logml.brma <- function(x, ...) {
  analysis <- .analysis(x)
  .no_dots(...)
  bridge <- analysis$results[["bridge"]]
  if (!is.null(bridge)) return(BayesTools::logml(bridge))
  cached <- analysis$results[["logml"]]
  if (!is.null(cached)) return(cached)
  .log_evidence(analysis)
}

add_marglik.brma <- function(object, parallel = NULL, cores = NULL, repetitions = 1L,
                             method = c("normal", "warp3"), maxiter = 10000L,
                             silent = TRUE, ...) {
  a <- .analysis(object)
  .no_dots(...)
  method <- if (missing(method)) "normal" else match.arg(method, c("normal", "warp3", "quadrature"))
  if (is.null(parallel)) parallel <- isTRUE(a$parallel)
  if (is.null(cores)) cores <- a$cores
  .flag(parallel, "parallel")
  .flag(silent, "silent")
  cores <- .cores(cores, RoBMA.get_option("max_cores"))
  repetitions <- .bridge_count(repetitions, "repetitions")
  maxiter <- .bridge_count(maxiter, "maxiter")
  settings <- list(parallel = parallel, cores = cores, repetitions = repetitions,
                   method = method, maxiter = maxiter, silent = silent)
  result <- if (method == "quadrature") {
    if (parallel || repetitions != 1L) .unsupported("Parallel or repeated deterministic quadrature")
    list(value = .log_evidence(a), bridge = NULL)
  } else do.call(.bridge_estimate, c(list(a = a), settings))
  updated <- .with_result(object, "logml", result$value)
  updated <- .with_result(updated, "bridge", result$bridge)
  updated <- .with_result(updated, "marglik_diagnostics", result$diagnostics)
  .with_result(updated, "evidence_control", settings)
}

bridge_sampler.brma <- function(samples, ...) {
  a <- .analysis(samples)
  .no_dots(...)
  result <- a$results[["bridge"]]
  if (is.null(result)) {
    if (is.null(a$results[["logml"]])) .evidence_error("Call add_marglik() to compute a bridge first.")
    .evidence_error("No bridge object exists for deterministic integration or a fully fixed model.")
  }
  result
}

.refresh_evidence <- function(fresh, results) {
  for (key in intersect(c("loo", "waic", "loo_cluster", "waic_cluster"), names(results))) {
    method <- if (startsWith(key, "loo")) add_loo else add_waic
    unit <- if (endsWith(key, "_cluster")) "cluster" else "estimate"
    controls <- attr(results[[key]], "RoBMA_controls", exact = TRUE)
    fresh <- do.call(method, c(list(object = fresh, unit = unit), controls))
  }
  if (!is.null(results[["logml"]])) {
    fresh <- do.call(add_marglik, c(list(object = fresh), results[["evidence_control"]]))
  }
  stored <- results[["selection_sensitivity"]]
  if (!is.null(stored)) fresh <- .refresh_sensitivity(fresh, stored)
  fresh
}
