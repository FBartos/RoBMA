# Density requests use one scalar chart per active row. The line direction
# satisfies t(v) = 1 for the requested linear functional t. Conditional draws
# hold the complementary coordinate beta - v * t(beta) fixed.
.density_method <- function(method) {
  choices <- c("KDE", "normal", "qCMDE", "IWMDE")
  if (!is.character(method) || length(method) != 1L || is.na(method) ||
      !tolower(method) %in% tolower(choices)) .invalid("Unknown density method.")
  choices[match(tolower(method), tolower(choices))]
}

.density_controls <- function(method, control) {
  if (method %in% c("KDE", "normal")) {
    if (length(control)) .invalid("Density controls require qCMDE or IWMDE.")
    return(NULL)
  }
  BayesTools::bt_density_control(method, control)
}

.density_stop <- function(message, diagnostic = NULL, kind = "ordinate") {
  classes <- switch(kind,
    ordinate = c("RoBMA_density_ordinate_error", "BayesTools_hypothesis_unavailable"),
    plot = "RoBMA_density_plot_error",
    method = c("RoBMA_density_method_unavailable", "BayesTools_hypothesis_method",
               "BayesTools_hypothesis_unavailable"),
    diagnostics = "RoBMA_density_diagnostics_unavailable")
  stop(errorCondition(message, class = c(classes, "RoBMA_density_error"),
                      diagnostics = diagnostic, call = NULL))
}

.density_check_family <- function(a, method) {
  if (method == "IWMDE" && !identical(a$family, "normal")) {
    stop(errorCondition("IWMDE is unavailable for GLMMs. Use qCMDE.",
      class = c("RoBMA_density_method_glmm", "RoBMA_density_method_unavailable",
                "BayesTools_hypothesis_method", "RoBMA_density_error"), call = NULL))
  }
}

.ordinate_plan <- function(a, weights, rows, method) {
  .density_check_family(a, method)
  model <- a$fit$model
  chart <- BayesTools::bt_linear_coordinates(model, weights)
  weights <- chart$weights
  ids <- names(weights)
  z <- a$draws[rows, ids, drop = FALSE]
  n <- length(rows)
  x <- drop(z %*% weights)
  active <- a$fit$events[rows, chart$groups[ids], drop = FALSE]
  moving <- matrix(FALSE, n, length(ids))
  laws <- list()
  for (j in seq_along(ids)) {
    for (state in c(TRUE, FALSE)) {
      use <- active[, j] == state
      if (!any(use)) next
      law <- if (state) chart$priors[[ids[j]]] else chart$nulls[[ids[j]]]
      if (law$distribution != "point") {
        moving[use, j] <- TRUE
        laws[[length(laws) + 1L]] <- list(column = j, use = use, law = law)
      }
    }
  }
  coefficients <- sweep(moving, 2L, weights, "*")
  divisor <- rowSums(coefficients^2)
  if (any(divisor <= 0 | !is.finite(divisor))) .density_stop("Invalid continuous projection.")
  direction <- coefficients / divisor
  left <- rep(-Inf, n)
  right <- rep(Inf, n)
  gradient <- precision <- numeric(n)
  normal <- rep(TRUE, n)
  for (component in laws) {
    use <- component$use
    law <- component$law
    j <- component$column
    v <- direction[use, j]
    from <- z[use, j]
    low <- x[use] + (law$lower - from) / v
    high <- x[use] + (law$upper - from) / v
    left[use] <- pmax(left[use], pmin(low, high))
    right[use] <- pmin(right[use], pmax(low, high))
    if (law$distribution == "normal") {
      p <- law$parameters
      gradient[use] <- gradient[use] + (p$mean - from) * v / p$sd^2
      precision[use] <- precision[use] + (v / p$sd)^2
    } else normal[use] <- FALSE
  }
  # For one moving coordinate the endpoints are fixed exactly, avoiding a
  # tiny numerical displacement of a tested boundary such as tau = 0.
  if (length(ids) == 1L) {
    for (component in laws) {
      bounds <- sort(c(component$law$lower, component$law$upper) * weights[1L])
      left[component$use] <- bounds[1L]
      right[component$use] <- bounds[2L]
    }
  }
  theta <- time <- NULL
  change_tau <- identical(ids, "tau")
  random <- length(ids) == 1L && ids %in% c("rho", a$mv$structure$cor_id)
  ordinary <- setdiff(ids, names(chart$ordered))
  if (all(ordinary %in% a$design$ids)) {
    X <- a$design$matrix
    theta <- direction[, match(ordinary, ids), drop = FALSE] %*% t(X[, ordinary, drop = FALSE])
    # A total changes every increment in its slice in the retained share
    # proportions. Shared allocation coordinates are never re-sampled.
    for (unit in chart$ordered) {
      shares <- if (is.null(unit$fixed)) a$draws[rows, unit$shares, drop = FALSE] else {
        matrix(unit$fixed, n, length(unit$ids), byrow = TRUE)
      }
      effect <- shares %*% t(X[, unit$ids, drop = FALSE])
      theta <- theta + direction[, match(unit$total, ids)] * effect
    }
  } else if (!change_tau && !is.null(a$scale) && all(ids %in% a$scale$ids)) {
    time <- direction %*% t(a$scale$matrix[, ids, drop = FALSE])
  } else if (!change_tau && !random) {
    .density_stop("Unsupported replacement coordinate.", kind = "method")
  }

  mu_all <- .location(a)
  location <- mu_all[rows, , drop = FALSE]
  tau <- .tau_draws(a)[rows, , drop = FALSE]
  gaussian <- matrix(NA_real_, n, 2L)
  if (identical(a$family, "normal") && !is.null(theta)) {
    if (!is.null(a$bias)) {
      mechanism <- a$bias$kind[a$draws[rows, "bias_indicator"]]
      normal <- normal & mechanism != "selection"
    }
    # Complete the square in the focal coordinate using the realized
    # regression slope, response variance and declared prior precision.
    draws <- a$draws[rows, , drop = FALSE]
    mean_y <- .bias_shift(a, draws, .cluster_location(a, draws, location, tau))
    residual <- -sweep(mean_y, 2L, a$y, "-")
    if (is.null(a$V) || .selected(a)) {
      inv <- 1 / sweep(.within(a, draws, tau)^2, 2L, a$se^2, "+")
      if (!is.null(a$weights)) inv <- sweep(inv, 2L, a$weights, "*")
      precision <- precision + rowSums(theta^2 * inv)
      gradient <- gradient + rowSums(residual * theta * inv)
    } else if (!is.null(a$mv$rank_one)) {
      # Solve against the same one-factor covariance as the joint likelihood.
      slope <- t(.rank_one_solve(a$mv$rank_one, t(tau), t(theta)))
      precision <- precision + rowSums(theta * slope)
      gradient <- gradient + rowSums(residual * slope)
    } else {
      # The full response covariance changes by draw. Keep the cross terms
      # by whitening the residual and the replacement slope together.
      for (i in which(normal)) {
        covariance <- a$V + .latent_cov(a, rows[i])
        whitened <- forwardsolve(t(chol(covariance)), cbind(theta[i, ], residual[i, ]))
        precision[i] <- precision[i] + sum(whitened[, 1L]^2)
        gradient[i] <- gradient[i] + sum(whitened[, 1L] * whitened[, 2L])
      }
    }
    gaussian[normal, 1L] <- x[normal] + gradient[normal] / precision[normal]
    gaussian[normal, 2L] <- 1 / sqrt(precision[normal])
  }

  log_kernel <- function(i, candidate) {
    delta <- candidate - x[i]
    eta <- location[i, , drop = FALSE]
    scale <- tau[i, , drop = FALSE]
    if (change_tau) {
      if (is.null(a$scale)) {
        scale[] <- candidate / weights[1L]
      } else {
        scale <- scale * (candidate / (weights[1L] * z[i, 1L]))
      }
    } else if (!is.null(time)) {
      scale <- scale * exp(delta * time[i, , drop = FALSE])
    } else if (!random) {
      eta <- eta + delta * theta[i, , drop = FALSE]
    }
    if (random) {
      changed <- a$draws[rows[i], , drop = FALSE]
      changed[, ids] <- candidate / weights[1L]
      value <- .conditional_loglik(a, rows[i], eta, scale, draws = changed)
    } else {
      value <- .conditional_loglik(a, rows[i], eta, scale)
    }
    for (component in laws) {
      use <- component$use[i]
      if (!any(use)) next
      j <- component$column
      changed <- if (length(ids) == 1L) candidate[use] / weights[1L] else {
        z[i[use], j] + delta[use] * direction[i[use], j]
      }
      value[use] <- value[use] + BayesTools::bt_log_density(component$law, changed)
    }
    value
  }

  nuisance <- NULL
  if (method == "IWMDE") {
    # Never fit a weight against any column that contains the focal draw.
    # Multi-term residuals may have deficient rank, handled by QR.
    moving_ids <- unlist(lapply(chart$ordered, function(u) u$ids), use.names = FALSE)
    stable <- setdiff(names(model$priors), c(ids, moving_ids))
    stable <- intersect(stable, colnames(a$draws))
    nuisance <- a$draws[rows, stable, drop = FALSE]
    if (length(ids) > 1L) nuisance <- cbind(nuisance, (z - x * direction)[, -1L, drop = FALSE])
    if (!is.null(a$bias)) {
      bias <- intersect(c("PET", "PEESE", "bias_indicator"), colnames(a$draws))
      nuisance <- cbind(nuisance, a$draws[rows, bias, drop = FALSE])
    }
  }
  list(x = x, log_kernel = log_kernel, gaussian = gaussian,
       lower = left, upper = right, nuisance = nuisance)
}

.ordinate_result <- function(a, target, projected, at, method, control, label, plot = FALSE) {
  .density_check_family(a, method)
  keep <- projected$event
  active <- !as.numeric(projected$atom)
  rows <- which(keep)[active]
  tag <- if (plot) "plot" else "ordinate"
  result <- tryCatch({
    plan <- .ordinate_plan(a, target$weights, rows, method)
    BayesTools::bt_ordinate(
      x = plan$x, at = at, log_kernel = plan$log_kernel,
      lower = plan$lower, upper = plan$upper, gaussian = plan$gaussian, nuisance = plan$nuisance,
      ids = rows, chain = a$chain[rows], method = method, control = control,
      population = list(chain = a$chain[keep], active = active)
    )
  }, error = function(e) {
    reason <- conditionMessage(e)
    failure <- .density_diagnostics_row(a, method, label, at[1L], control, length(rows), reason = reason)
    .density_stop(reason, failure, tag)
  })
  diagnostic <- .density_diagnostics_row(a, method, label, at, control, length(rows), result)
  if (plot) {
    .density_check_curve(diagnostic, plan$x, a$events[rows, , drop = FALSE])
  } else {
    if (diagnostic$status != "ok") .density_stop(diagnostic$failure_reason, diagnostic, tag)
    if (nzchar(diagnostic$warnings)) {
      warning(warningCondition(diagnostic$warnings, class = c("RoBMA_density_ordinate_warning",
        "RoBMA_density_warning"), call = NULL, diagnostics = diagnostic))
    }
  }
  list(density = result$values, diagnostics = diagnostic)
}

.density_check_curve <- function(d, x, events) {
  quantiles <- stats::quantile(x, c(.05, .95))
  bulk <- d$evaluation_value >= quantiles[1L] & d$evaluation_value <= quantiles[2L]
  n <- d$evaluated_rows[1L]
  ess_min <- min(50, max(4, .25 * n))
  errors <- d$relative_mcse * d$ordinate / max(d$ordinate)
  sample_errors <- d$sampling_relative_mcse * d$ordinate / max(d$ordinate)
  if (!any(bulk) || any(!is.finite(d$ordinate)) || any(d$status[bulk] != "ok") ||
      any(d$stability_relative_error >= d$stability_rejection_threshold) ||
      any(d$quadrature_relative_change >= .05) ||
      (n < 300L && nrow(unique(events)) > 1L) ||
      any(!is.finite(d$relative_mcse[bulk]) | d$relative_mcse[bulk] >= .25 |
          !is.finite(d$ess[bulk]) | d$ess[bulk] < ess_min | d$max_weight_share[bulk] >= .25) ||
      any(errors >= .25 | sample_errors >= .25, na.rm = TRUE)) {
    .density_stop("The posterior density failed its numerical or precision checks.",
                  d, "plot")
  }
  if (n < 500L || any(d$relative_mcse[bulk] >= .1 | d$ess[bulk] < min(100, max(20, .5 * n)) |
                      d$max_weight_share[bulk] >= .10)) {
    warning(warningCondition(paste0("Check posterior curve precision (", n, " estimator rows)."),
      class = c("RoBMA_density_plot_warning","RoBMA_density_warning"), call = NULL))
  }
  invisible(NULL)
}

.density_diagnostics_row <- function(a, method, label, at, control, eligible, result = NULL,
                                     reason = NA_character_) {
  q <- method == "qCMDE"
  warning_limit <- if (q) .025 else .05
  reject <- if (q) .05 else .10
  success <- !is.null(result)
  value <- function(name, default = NA_real_) if (success) result[[name]] else default
  ordinate <- value("values")
  log_ordinate <- value("log_values")
  error <- value("relative_mcse")
  sampling <- value("sampling_relative_mcse")
  stable <- value("normalization_relative_error")
  quadrature <- value("quadrature_relative_change")
  evaluated <- length(result$ids)
  closed <- isTRUE(result$exact)
  if (success) {
    status <- rep("ok", length(at))
    numerical <- ifelse(!is.finite(ordinate), "overflow", ifelse(ordinate > 0, "finite",
      ifelse(is.finite(log_ordinate), "underflow", "zero_without_log_evidence")))
    reason <- rep(NA_character_, length(status))
    if (stable >= reject || quadrature >= .05) {
      status[] <- "rejected"
      reason[] <- "Posterior normalization did not pass its stability check."
    }
    bad <- numerical != "finite"
    reason[bad] <- "The requested ordinate is not finite and positive."
    status[bad] <- "unavailable"
  } else {
    status <- "unavailable"
    numerical <- "not_computed"
  }
  target <- is.finite(error) & error <= control$target_relative_mcse
  sample_target <- is.finite(sampling) & sampling <= control$target_relative_mcse
  grade <- status == "ok" & target & sample_target &
    value("uncertainty_scope", "") != "selected_active_rows_with_mass_bound"
  warnings <- if (!success) "" else vapply(seq_along(at), function(i) {
    notes <- character()
    if (!target[i]) notes <- c(notes, "relative MCSE target not reached")
    if (!sample_target[i]) notes <- c(notes, "finite-sampling precision target not reached")
    if (isTRUE(error[i] >= .05)) notes <- c(notes, "relative MCSE at least 5%")
    if (isTRUE(result$ess[i] < 100)) notes <- c(notes, "ESS below 100")
    if (isTRUE(result$max_weight_share[i] >= .2)) notes <- c(notes, "largest contribution at least 20%")
    if (result$finite_terms[i] < 100) notes <- c(notes, "fewer than 100 finite contributions")
    if (stable >= warning_limit || quadrature >= .025) notes <- c(notes, "check normalization stability")
    if (result$n_weight_fallbacks) notes <- c(notes, "marginal proposal used for an unidentified conditional fit")
    if (length(notes)) paste("Posterior ordinate:", paste(notes, collapse = ", ")) else ""
  }, "")
  data.frame(
    schema_version = 1L, algorithm_version = "rewrite-1", source_fingerprint = a$source,
    estimator = if (q) "q_grid_cmde" else "iwmde",
    internal_method = if (q) "conditional_density" else "chen_ratio",
    working_distribution = if (q) NA_character_ else "conditional_normal",
    normalization_basis = if (closed) "exact_gaussian" else "transformed_quadrature",
    ordered_error_status = NA_character_, block_numerator_relative_error = NA_real_,
    block_denominator_relative_error = NA_real_, block_max_order = NA_integer_,
    block_max_panels = NA_integer_, block_native_nodes = NA_integer_,
    density_method = method, parameter = label, level = NA_character_, requested_value = at,
    evaluation_value = at, requested_samples = control$samples, achieved_row_budget = evaluated,
    eligible_rows = eligible, evaluated_rows = evaluated, finite_terms = value("finite_terms"),
    active_mass = value("active_mass"), relative_mcse = error,
    active_branch_relative_mcse = value("active_branch_relative_mcse"),
    active_mass_relative_mcse = value("active_mass_relative_mcse"),
    mixture_mcse_type = value("uncertainty_scope", NA_character_),
    sampling_relative_mcse = sampling, sampling_fraction = if (eligible) evaluated / eligible else NA_real_,
    mcmc_uncertainty_scope = value("uncertainty_scope", NA_character_),
    sampling_uncertainty_type = "finite_population_srswor",
    ess = value("ess"), max_weight_share = value("max_weight_share"),
    normalization_relative_error = stable,
    stability_metric = if (q) "ordinate_error_estimate" else "normalization_mass",
    stability_relative_error = stable, ordinate_relative_change = if (q) quadrature else NA_real_,
    lattice_resolution_relative_error = if (closed) 0 else NA_real_,
    normalization_truncation = if (q && success) 0 else NA_real_,
    normalization_truncation_status = if (closed) "exact" else "full_support",
    truncation_ordinate_bound = if (q && success) 0 else NA_real_,
    quadrature_relative_change = quadrature, pilot_gate_stopped = FALSE,
    pilot_bulk_ess = NA_real_, target_relative_mcse = control$target_relative_mcse,
    stability_warning_threshold = warning_limit, stability_rejection_threshold = reject,
    quadrature_warning_threshold = .025, quadrature_rejection_threshold = .05,
    warning_relative_mcse = .05, warning_min_finite_terms = 100L, warning_min_ess = 100L,
    warning_max_weight_share = .20, all_rows_used = success && eligible == evaluated,
    target_met = target, precision_target_met = target, sampling_target_met = sample_target,
    bf_grade_met = grade, n_weight_fallbacks = value("n_weight_fallbacks", NA_integer_),
    weight_fallback_reasons = if (isTRUE(result$n_weight_fallbacks > 0)) "conditional fit unavailable" else "",
    status = status, ordinate = ordinate, log_ordinate = log_ordinate, numerical_status = numerical,
    failure_reason = reason, warnings = warnings, row.names = NULL
  )
}

density_diagnostics <- function(object, ...) UseMethod("density_diagnostics")
density_diagnostics.default <- function(object, ...) {
  .no_dots(...)
  .density_stop("No stored likelihood-aware density diagnostics.", kind = "diagnostics")
}
density_diagnostics.BayesTools_hypothesis_BF <- function(object, ...) {
  .no_dots(...)
  .density_table(attr(object, "density_diagnostics", exact = TRUE))
}
density_diagnostics.RoBMA_density_ordinate_error <- function(object, ...) {
  .no_dots(...)
  .density_table(object$diagnostics)
}
.density_table <- function(x) {
  if (!is.data.frame(x) || !nrow(x)) .density_stop("No likelihood-aware point ordinate was computed.", kind = "diagnostics")
  class(x) <- c("RoBMA_density_diagnostics", "data.frame")
  x
}

.posterior_density <- function(object, parameter, conditional, method, control = NULL) {
  a <- .analysis(object)
  method <- .density_method(method)
  control <- .density_controls(method, control)
  .density_check_family(a, method)
  target <- .target(object, parameter)
  if (!is.null(target$defined) && !all(target$defined)) conditional <- TRUE
  labels <- rownames(target$weights)
  curves <- spikes <- list()
  retained <- integer(length(labels))
  for (j in seq_along(labels)) {
    t <- target
    t$weights <- .contrast_row(target$weights, j)
    z <- .project_target(a, t, conditional && any(t$weights != 0))
    retained[j] <- nrow(z$values)
    x <- as.numeric(z$values)
    atoms <- as.logical(z$atom)
    if (any(atoms)) {
      points <- unique(x[atoms])
      mass <- tabulate(match(x[atoms], points), nbins = length(points)) / length(x)
      spikes[[length(spikes) + 1L]] <- data.frame(x = points, mass = mass, group = labels[j])
    }
    if (all(atoms)) next
    active <- x[!atoms]
    bounds <- BayesTools::bt_continuous_support(a$fit$model, t$weights, conditional, t$gate)
    spread <- stats::sd(active)
    if (!is.finite(spread) || spread <= 0) .density_stop("Insufficient variation for a curve.", kind = "plot")
    lo <- max(bounds[1L], min(active) - spread)
    hi <- min(bounds[2L], max(active) + spread)
    if (control$display_grid == "uniform") {
      at <- seq(lo, hi, length.out = control$n_points)
    } else {
      center <- stats::median(active)
      outer <- asinh((c(lo, hi) - center) / spread)
      at <- center + spread * sinh(seq(outer[1L], outer[2L], length.out = control$n_points))
      at[c(1L, length(at))] <- c(lo, hi)
    }
    estimate <- .ordinate_result(a, t, z, at, method, control, labels[j], plot = TRUE)
    curves[[length(curves) + 1L]] <- data.frame(x = at, y = estimate$density, group = labels[j])
  }
  lines <- do.call(rbind, curves)
  points <- do.call(rbind, spikes)
  ratio <- if (length(curves) && length(spikes)) max(lines$y) / max(points$mass) else 1
  if (length(spikes)) points$y <- ratio * points$mass
  list(labels = labels, curves = lines, spikes = points, ratio = ratio, conditional = conditional,
       retained = if (length(unique(retained)) == 1L) retained[1L] else retained,
       total = nrow(a$draws))
}

.transform_posterior <- function(result, object, parameter, output_measure = NULL, transform = NULL) {
  marginal <- inherits(object, "marginal_means.brma")
  if (marginal && is.null(output_measure) && is.null(transform)) {
    output_measure <- object$output_measure
    transform <- object$transform
  }
  if (is.null(output_measure) && is.null(transform)) return(result)
  measure <- .analysis(object)$measure
  if (!marginal && grepl("^(scale:|log_tau[._])", parameter)) {
    if (!is.null(output_measure) || length(transform) != 1L || !identical(toupper(transform), "EXP")) {
      .invalid("A log-scale slope can only be exponentiated.")
    }
    measure <- "log_sd_ratio"
  } else if (!marginal && !parameter %in% c("mu", "effect", "intercept", "mu_intercept")) {
    .invalid("Conversion requires a location intercept or marginal effect.")
  }
  convert <- function(panel) {
    curves <- panel$curves
    spikes <- panel$spikes
    if (!is.null(curves)) {
      map <- .effect_transform(curves$x, measure, output_measure, transform, derivative = TRUE)
      curves$x <- map$value
      curves$y <- curves$y / map$derivative
      if (any(!is.finite(curves$y)) || anyDuplicated(curves[c("group", "x")])) {
        .density_stop("The transformed grid is numerically unresolved.", kind = "plot")
      }
    }
    if (!is.null(spikes)) {
      spikes$x <- .effect_transform(spikes$x, measure, output_measure, transform)
      if (anyDuplicated(spikes[c("group", "x")])) {
        .density_stop("The transformed point masses are numerically unresolved.", kind = "plot")
      }
    }
    ratio <- if (!is.null(curves) && !is.null(spikes) && any(curves$y > 0)) {
      max(curves$y) / max(spikes$mass)
    } else 1
    if (!is.null(spikes)) spikes$y <- ratio * spikes$mass
    panel[c("curves", "spikes", "ratio")] <- list(curves, spikes, ratio)
    panel
  }
  result <- convert(result)
  if (!is.null(result$prior)) result <- .overlay_prior(result, convert(result$prior))
  result
}
