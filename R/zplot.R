# The observed and extrapolated z curves use one selected observation model.
# Extrapolation suppresses the PET/PEESE offset and the numerator's selection
# weight. For independent product selection its integral is the inverse
# reporting weight. Only the EDR normalizes that extrapolation to unit mass.
as_zplot <- function(object, ...) UseMethod("as_zplot")
zplot <- function(object, ...) UseMethod("zplot")

.z_control <- function(control) {
  .plot_require(is.list(control) && !anyDuplicated(names(control)) &&
                setequal(names(control), names(formals(set_selection_likelihood_control))),
                "Use integration_control from set_selection_likelihood_control().")
  do.call(set_selection_likelihood_control, control)
}

.z_vector_target <- function(a) {
  if (!is.null(a$selection)) return(.selection_z_target(a))
  if (!.selected(a) || is.null(a$mv)) return(NULL)
  # A multivariate selection fit retains the pre-selection Gaussian
  # reference even for a diagonal sampling covariance and product weights.
  source <- if (is.null(a$mv$between)) rep("integrate", length(a$mv$terms)) else
    ifelse(seq_along(a$mv$terms) == a$mv$between, "condition", "integrate")
  list(fitted = "product", publication_groups = NULL, row_index = seq_along(a$y),
       sampling_structure = "diagonal", source_roles = setNames(source, names(a$mv$terms)))
}

.z_design <- function(object, threshold, depth, control) {
  a <- .analysis(object)
  .plot_require(identical(a$family, "normal"), "Zplot requires normal outcomes.")
  .plot_choice(depth, c("marginal", "cluster", "estimate"), "conditioning_depth")
  if (depth == "cluster" && (!a$multilevel || !is.null(a$mv))) {
    .invalid("Cluster conditioning requires a model fitted with cluster.")
  }
  control <- .z_control(control)
  .chart_number(threshold, "significance threshold", 0)
  alpha <- 2 * stats::pnorm(-threshold)
  .plot_require(alpha > 0 && alpha < 1, "Use a threshold with a two-sided probability between zero and one.")
  observed <- a$y / a$se
  .plot_require(all(is.finite(observed)), "The observed z-statistics are not finite.")
  list(significance_level = threshold, conditioning_depth = depth, integration_control = control,
       z = observed, N_significant = sum(abs(observed) > threshold), N_observed = length(observed))
}

.z_thresholds <- function(a) {
  if (!"selection" %in% a$bias$kind) return(numeric())
  sort(a$bias$sign * a$bias$z[is.finite(a$bias$z)])
}

# Cluster replication fixes the fitted cluster location and generates
# a new within-cluster deviation. For the fitted estimate, conditioning
# first on the shared deviation leaves independent scalar updates. The
# variance of their conditional means supplies the remaining uncertainty.
.z_cluster_variance <- function(a, depth) {
  tau <- .tau_draws(a)
  within <- .within(a, a$draws, tau)^2
  if (depth == "cluster") return(within)
  sampling <- a$se^2 / .case_power(a)
  total <- sweep(within, 2L, sampling, "+")
  if (any(!is.finite(total) | total <= 0)) .unsupported("Unresolved cluster predictive variance")
  fraction <- rep(sampling, each = nrow(total)) / total
  between <- tau^2 * .between_share(a, a$draws)
  information <- between / total
  variance <- within * fraction
  for (group in split(seq_along(a$cluster), a$cluster)) {
    precision <- 1 + rowSums(information[, group, drop = FALSE])
    variance[, group] <- variance[, group, drop = FALSE] +
      between[, group, drop = FALSE] * fraction[, group, drop = FALSE]^2 / precision
  }
  variance
}

.z_bin <- function(grid, side, bias, branch = NULL) {
  cuts <- bias$z[is.finite(bias$z)]
  k <- length(cuts)
  sign <- bias$sign
  reflected <- if (!is.null(branch) && !is.null(bias$reflected_by_branch)) {
    bias$reflected_by_branch[branch, ]
  } else {
    bias$reflected_flags
  }
  if (is.null(reflected)) reflected <- numeric(k)
  raw <- 1L + vapply(seq_along(grid), function(j) {
    score <- sign * grid[j]
    eq <- score == cuts
    tie <- if (side[j] != 0L) (sign * side[j] < 0L) else (reflected != 0)
    sum(score < cuts | (eq & tie))
  }, 0L)
  if (sign > 0) (k + 2L) - raw else raw
}

# Build per-draw grid weight multipliers, preserving branch-specific reflected
# cutoff ownership when multiple selection branches share a boundary with
# different inclusion conventions.
.z_grid_weights <- function(grid, side, bias, draws_branch, weights_mat) {
  m <- nrow(weights_mat)
  k <- length(grid)
  rbb <- bias$reflected_by_branch
  if (is.null(rbb) || is.null(draws_branch) || !any(side == 0L) || nrow(rbb) <= 1L ||
      nrow(unique(rbb)) <= 1L) {
    bin <- .z_bin(grid, side, bias)
    return(weights_mat[, bin, drop = FALSE])
  }
  out <- matrix(1, m, k)
  for (br in unique(draws_branch)) {
    idx <- which(draws_branch == br)
    bin_br <- .z_bin(grid, side, bias, branch = br)
    out[idx, ] <- weights_mat[idx, bin_br, drop = FALSE]
  }
  out
}

.z_population <- function(a, rows, reference, depth, pre_selection) {
  if (depth == "marginal") {
    mu <- .location(a)
    if (!reference) mu <- .observed_location(a, mu)
    variance <- .row_scale(a)^2
  } else if (a$multilevel && !.selected(a)) {
    component <- if (depth == "cluster") "cluster" else "all"
    mu <- .blup_draws(a, bias_adjusted = reference, component = component)
    variance <- .z_cluster_variance(a, depth)
  } else {
    moments <- .conditional_effect_moments(a, bias_adjusted = reference, depth = depth)
    mu <- moments$mean
    variance <- moments$variance
  }
  mu <- sweep(mu[rows, , drop = FALSE], 2L, a$se, "/")
  sd <- sqrt(1 + sweep(variance[rows, , drop = FALSE], 2L, a$se^2, "/"))
  .plot_require(all(is.finite(mu)) && all(is.finite(sd) & sd >= 1), "The predictive z law is not finite.")
  selection <- if (!pre_selection) .chart_weights(a, rows, TRUE)
  inverse <- matrix(1, nrow(mu), ncol(mu))
  if (!is.null(selection)) {
    for (j in which(!a$bias$exempt)) {
      dist <- .chart_selection(mu[, j], sd[, j], 1, selection$cuts, selection$weights)
      inverse[, j] <- 1 / dist$norm
    }
  }
  list(mu = mu, sd = sd, inverse = inverse, selection = selection)
}

# For conditional product selection the cluster effect is outside the
# reporting normalizer. A new cluster must be integrated after weighting.
# This projection is univariate even when many estimates share a cluster:
# the other normalized conditional laws integrate to one for every context.
.z_retained <- function(a) {
  is.null(a$selection) && .selected(a) && isTRUE(a$multilevel)
}

.z_cluster_rule <- function(mu, outer_sd, inner_sd, cuts, weights, rule, grid, w_grid, threshold) {
  m <- length(mu)
  u <- rule[, 1L]
  probability <- exp(rule[, 2L] + stats::dnorm(u, log = TRUE))
  scale <- rep(inner_sd, length(u))
  omega <- weights[rep(seq_len(m), length(u)), , drop = FALSE]
  weighted <- function(location) {
    norm <- .chart_selection(location, scale, 1, cuts, omega)$norm
    rep(probability, each = m) / norm
  }
  collapse <- function(values) rowSums(matrix(values, nrow = m))
  if (is.null(grid)) {
    center <- as.numeric(mu + outer(outer_sd, u))
    w <- weighted(center)
    detected <- stats::pnorm(-threshold, center, scale) +
      stats::pnorm(threshold, center, scale, lower.tail = FALSE)
    return(cbind(collapse(w), collapse(w * detected)))
  }
  if (all(outer_sd <= inner_sd)) {
    # Here even the outer prior resolves the conditional Gaussian peak.
    center <- as.numeric(mu + outer(outer_sd, u))
    w <- weighted(center)
    band <- vapply(seq_along(grid), function(j) {
      y <- collapse(w * stats::dnorm(grid[j], center, scale))
      if (is.null(w_grid)) y else y * w_grid[, j]
    }, numeric(m))
  } else {
    # When a cluster dominates the variance, condition its Gaussian
    # coordinate on the displayed z. Only the reciprocal normalizer
    # remains inside the integral, with no narrow Gaussian peak.
    sd <- sqrt(inner_sd^2 + outer_sd^2)
    gain <- (outer_sd / sd)^2
    offsets <- outer(outer_sd * inner_sd / sd, u)
    band <- vapply(seq_along(grid), function(j) {
      center <- mu + gain * (grid[j] - mu)
      inverse <- collapse(weighted(as.numeric(center + offsets)))
      y <- stats::dnorm(grid[j], mu, sd) * inverse
      if (is.null(w_grid)) y else y * w_grid[, j]
    }, numeric(m))
  }
  matrix(band, nrow = m)
}

.z_cluster <- function(a, rows, reference, control, grid = NULL, side = NULL, threshold = NULL) {
  selection <- .chart_weights(a, rows, TRUE)
  mu <- .location(a)
  if (!reference) mu <- .observed_location(a, mu)
  tau <- .tau_draws(a)
  outer_sd <- tau * sqrt(.between_share(a, a$draws))
  inner_sd <- .within(a, a$draws, tau)
  br <- if ("bias_indicator" %in% colnames(a$draws)) as.integer(a$draws[rows, "bias_indicator"]) else NULL
  w_grid <- if (!reference) .z_grid_weights(grid, side, a$bias, br, selection$weights)
  result <- matrix(0, length(rows), if (is.null(grid)) 2L else length(grid))
  affected <- rowSums(selection$weights != 1) != 0
  for (j in seq_along(a$y)) {
    center <- mu[rows, j] / a$se[j]
    outer <- outer_sd[rows, j] / a$se[j]
    inner <- sqrt(1 + (inner_sd[rows, j] / a$se[j])^2)
    sd <- sqrt(inner^2 + outer^2)
    plain <- if (is.null(grid)) cbind(1, stats::pnorm(-threshold, center, sd) +
      stats::pnorm(threshold, center, sd, lower.tail = FALSE)) else
      matrix(stats::dnorm(rep(grid, each = length(rows)), center, sd), nrow = length(rows))
    pending <- if (a$bias$exempt[j]) integer() else which(affected)
    previous <- NULL
    for (rule in .paired_rules) {
      if (!length(pending)) break
      current <- .z_cluster_rule(center[pending], outer[pending], inner[pending], selection$cuts,
        selection$weights[pending, , drop = FALSE], rule, grid,
        if (is.null(w_grid)) NULL else w_grid[pending, , drop = FALSE], threshold)
      if (!is.null(previous)) {
        error <- abs(current - previous)
        scale <- if (is.null(grid)) current else apply(current, 1L, max)
        ok <- rowSums(error > control$relative_tolerance * scale) == 0L
        plain[pending[ok], ] <- current[ok, , drop = FALSE]
        pending <- pending[!ok]
        current <- current[!ok, , drop = FALSE]
      }
      previous <- current
    }
    if (length(pending)) {
      .plot_error(sprintf("The cluster selection integral did not converge for study %d, draw %d.",
                          j, rows[pending[1L]]), "RoBMA_zplot_integration_error")
    }
    result <- result + plain
  }
  result / length(a$y)
}

# For conditional depth on an independent-product selection model, any retained
# cluster effect is already sampled from its selected posterior (no extra 1/A),
# while an integrated within-cluster or study effect has an exact Gaussian
# conditional posterior whose uncertainty is integrated through the fresh
# replicate's selection normalizer.
.z_conditional_selected <- function(a, rows, depth, control, grid, side) {
  selection <- .chart_weights(a, rows, TRUE)
  draws <- a$draws[rows, , drop = FALSE]
  tau <- .study_scales(a, draws)
  mu_loc <- BayesTools::bt_contributions(a$model, draws) %*% t(a$design$matrix)
  observed <- .bias_shift(a, draws, mu_loc)
  center_cluster <- .cluster_location(a, draws, observed, tau)
  within <- .within(a, draws, tau)
  br <- if ("bias_indicator" %in% colnames(draws)) as.integer(draws[, "bias_indicator"]) else NULL
  w_grid <- .z_grid_weights(grid, side, a$bias, br, selection$weights)
  affected <- rowSums(selection$weights != 1) != 0
  m <- length(rows)
  k <- length(grid)
  result <- matrix(0, m, k)
  if (depth == "cluster") {
    for (j in seq_along(a$y)) {
      center <- center_cluster[, j] / a$se[j]
      sd <- sqrt(1 + (within[, j] / a$se[j])^2)
      plain <- matrix(stats::dnorm(rep(grid, each = m), center, sd), nrow = m, ncol = k)
      if (!a$bias$exempt[j] && any(affected)) {
        norm <- .chart_selection(center[affected], sd[affected], 1, selection$cuts,
                                 selection$weights[affected, , drop = FALSE])$norm
        plain[affected, ] <- plain[affected, , drop = FALSE] * w_grid[affected, , drop = FALSE] / norm
      }
      result <- result + plain
    }
    return(result / length(a$y))
  }
  sampling_obs <- a$se^2 / .case_power(a)
  if (any(sampling_obs <= 0 | !is.finite(sampling_obs))) .unsupported("Unrepresentable powered sampling variance")
  inner_all <- rep(1, m)
  for (j in seq_along(a$y)) {
    w2 <- within[, j]^2
    gain <- w2 / (w2 + sampling_obs[j])
    mu_post <- center_cluster[, j] + gain * (a$y[j] - center_cluster[, j])
    v_post <- gain * sampling_obs[j]
    center <- mu_post / a$se[j]
    outer <- sqrt(v_post) / a$se[j]
    sd <- sqrt(1 + outer^2)
    plain <- matrix(stats::dnorm(rep(grid, each = m), center, sd), nrow = m, ncol = k)
    if (!a$bias$exempt[j] && any(affected)) {
      zero_outer <- which(affected & outer == 0)
      if (length(zero_outer)) {
        norm <- .chart_selection(center[zero_outer], inner_all[zero_outer], 1, selection$cuts,
                                 selection$weights[zero_outer, , drop = FALSE])$norm
        plain[zero_outer, ] <- plain[zero_outer, , drop = FALSE] * w_grid[zero_outer, , drop = FALSE] / norm
      }
      pending <- which(affected & outer > 0)
      previous <- NULL
      for (rule in .paired_rules) {
        if (!length(pending)) break
        current <- .z_cluster_rule(center[pending], outer[pending], inner_all[pending], selection$cuts,
          selection$weights[pending, , drop = FALSE], rule, grid,
          w_grid[pending, , drop = FALSE], NULL)
        if (!is.null(previous)) {
          error <- abs(current - previous)
          scale <- apply(current, 1L, max)
          ok <- rowSums(error > control$relative_tolerance * scale) == 0L
          plain[pending[ok], ] <- current[ok, , drop = FALSE]
          pending <- pending[!ok]
          current <- current[!ok, , drop = FALSE]
        }
        previous <- current
      }
      if (length(pending)) {
        .plot_error(sprintf("The conditional selection integral did not converge for study %d, draw %d.",
                            j, rows[pending[1L]]), "RoBMA_zplot_integration_error")
      }
    }
    result <- result + plain
  }
  result / length(a$y)
}

as_zplot.brma <- function(object, significance_level = stats::qnorm(.975), max_samples = 10000,
                          conditioning_depth = "marginal",
                          integration_control = set_selection_likelihood_control(), ...) {
  .no_dots(...)
  a <- .analysis(object)
  data <- .z_design(object, significance_level, conditioning_depth, integration_control)
  projection <- .z_vector_target(a)
  rows <- .chart_rows(nrow(a$draws), max_samples)
  conditional_selected <- conditioning_depth != "marginal" && .selected(a)
  if (.z_retained(a) && is.null(projection) && conditioning_depth == "marginal") {
    terms <- .z_cluster(a, rows, TRUE, data$integration_control, threshold = significance_level)
    weight <- terms[, 1L]
    edr <- terms[, 2L] / weight
  } else {
    pop <- .z_population(a, rows, TRUE, conditioning_depth, !is.null(projection) || conditional_selected)
    discovery <- stats::pnorm(-significance_level, pop$mu, pop$sd) +
      stats::pnorm(significance_level, pop$mu, pop$sd, lower.tail = FALSE)
    weight <- rowMeans(pop$inverse)
    edr <- rowMeans(pop$inverse * discovery) / weight
  }
  .plot_require(all(is.finite(weight)) && all(is.finite(edr)), "Invalid extrapolation probabilities.")
  target <- list(fitted = NULL, reference = "univariate_extrapolation",
                 conditioning_depth = conditioning_depth, publication_groups = NULL,
                 source_roles = NULL, sampling_structure = NULL, row_index = NULL,
                 missing_count = "univariate_convention", missing_count_reason = NULL)
  if (!is.null(projection)) {
    target[names(projection)] <- projection
    target$reference <- if (conditional_selected) "conditional_pre_selection_gaussian" else "pre_selection_gaussian"
    target$missing_count <- "unavailable"
    target$missing_count_reason <- if (conditional_selected) {
      "Relative selection weights and conditional selection targets do not identify an absolute missing-study count."
    } else {
      "Relative selection weights do not identify an absolute publication probability."
    }
    weight <- NULL
  } else if (conditional_selected) {
    target$fitted <- "product"
    target$reference <- "conditional_pre_selection_gaussian"
    target$missing_count <- "unavailable"
    target$missing_count_reason <- "Conditional selection targets do not identify an absolute missing-study count."
    weight <- NULL
  }
  z <- list(source = a$source, max_samples = max_samples,
            estimates = list(EDR = edr, weights = weight), data = data, target = target)
  result <- BayesTools::bt_record("zplot_brma", list(schema = object$schema, analysis = a, zplot = z))
  class(result) <- unique(c("zplot_brma", class(object)))
  result
}

.z_record <- function(object) {
  a <- .analysis(object)
  if (!inherits(object, "zplot_brma") || !identical(object$zplot$source, a$source)) {
    .plot_error("Recreate the zplot from the fitted analysis.", "RoBMA_refit_required")
  }
  object$zplot
}

.refresh_zplot <- function(object, fresh) {
  old <- .z_record(object)
  as_zplot(fresh, significance_level = old$data$significance_level,
           max_samples = old$max_samples, conditioning_depth = old$data$conditioning_depth,
           integration_control = old$data$integration_control)
}

summary.zplot_brma <- function(object, probs = c(.025, .975), ...) {
  .no_dots(...)
  z <- .z_record(object)
  .plot_require(is.numeric(probs) && length(probs) > 0 && !anyDuplicated(probs) &&
                  all(is.finite(probs) & probs >= 0 & probs <= 1), "Invalid zplot summary probabilities.")
  edr <- z$estimates$EDR
  .plot_require(all(edr > 0), "Cannot estimate Soric FDR with zero discovery probability.")
  alpha <- 2 * stats::pnorm(-z$data$significance_level)
  fdr <- ((1 - edr) / edr) * alpha / (1 - alpha)
  parameters <- list(EDR = edr, "Soric FDR" = fdr)
  if (!is.null(z$estimates$weights)) {
    parameters[["Missing N"]] <- z$data$N_observed * (z$estimates$weights - 1)
  }
  estimates <- as.data.frame(do.call(rbind, lapply(parameters, function(x) {
    c(Mean = mean(x), SD = stats::sd(x), stats::setNames(
      stats::quantile(x, probs, names = FALSE), as.character(probs)))
  })))
  attr(estimates, "observed") <- c(observed = z$data$N_observed, significant = z$data$N_significant)
  structure(list(estimates = estimates, target = z$target), class = "summary.zplot_brma")
}

print.summary.zplot_brma <- function(x, ...) {
  observed <- attr(x$estimates, "observed")
  cat("Zplot estimates\n", observed[["significant"]], " of ", observed[["observed"]],
      " observed estimates are significant.\n", sep = "")
  if (!is.null(x$target$missing_count_reason)) cat(x$target$missing_count_reason, "\n")
  cat("Predictive conditioning depth: ", x$target$conditioning_depth, ".\n", sep = "")
  print(x$estimates, ...)
  invisible(x)
}
print.zplot_brma <- function(x, ...) {
  print(summary(x), ...)
}
as.data.frame.zplot_brma <- function(x, row.names = NULL, optional = FALSE, stringsAsFactors = FALSE, ...) {
  as.data.frame(summary(x, ...), row.names = row.names, optional = optional,
                stringsAsFactors = stringsAsFactors)
}
as.data.frame.summary.zplot_brma <- function(x, row.names = NULL, optional = FALSE,
                                            stringsAsFactors = FALSE, ...) {
  .no_dots(...)
  out <- x$estimates
  idx <- seq_along(out) > 2L
  colnames(out)[idx] <- paste0("CI_", colnames(out)[idx])
  data.frame(component = "zplot", parameter = rownames(out), out, row.names = row.names,
             check.names = FALSE, stringsAsFactors = stringsAsFactors)
}

.z_axis <- function(from, to, by, length.out) {
  .chart_number(from, "from")
  .chart_number(to, "to")
  .plot_require(from < to, "Supply increasing z limits.")
  if (!is.null(length.out)) {
    .chart_number(length.out, "length.out", 2)
    .plot_require(length.out == floor(length.out), "Use integer length.out.")
    return(seq(from, to, length.out = length.out))
  }
  .chart_number(by, "by")
  .plot_require(by > 0, "Supply a positive step.")
  grid <- seq(from, to, by = by)
  unique(c(grid[grid < to], to))
}

.chart_hist <- function(object, from = -6, to = 6, by = .5, length.out = NULL,
                        plot_thresholds = TRUE, dots_thresholds = NULL, dots_hist = NULL,
                        dots_all = NULL) {
  a <- .analysis(object)
  .plot_require(identical(a$family, "normal") && all(is.finite(a$y/a$se)),
                "Z histograms require normal outcomes with finite z-statistics.")
  .plot_flag(plot_thresholds, "plot_thresholds")
  grid <- .z_axis(from, to, by, length.out)
  threshold <- .z_thresholds(a)
  interior <- threshold[threshold > from & threshold < to]
  taken <- integer()
  for (v in interior) {
    i <- which.min(abs(grid - v))
    if (i %in% c(1L, length(grid), taken)) {
      grid <- c(grid, v)
    } else {
      grid[i] <- v
    }
    taken <- c(taken, i)
  }
  grid <- sort(unique(grid))
  z <- a$y / a$se
  ids <- findInterval(z[z >= from & z <= to], grid, left.open = TRUE, all.inside = TRUE)
  counts <- tabulate(ids, length(grid) - 1L)
  bars <- data.frame(x = grid[-1L] - diff(grid) / 2, density = counts / (length(z) * diff(grid)),
                     breaks = diff(grid))
  list(histogram = bars, thresholds = if (plot_thresholds) interior else numeric(),
       counts = counts, n_observed = length(z), n_outside = length(z) - sum(counts),
       style = list(histogram = dots_hist, thresholds = dots_thresholds, all = dots_all))
}

.z_slices <- function(rows, a, grid, side, control, depth, extrapolate, vector) {
  conditional_selected <- depth != "marginal" && .selected(a)
  if (!extrapolate && !is.null(a$selection)) {
    values <- .selection_z_density(a, rows, grid, side, control, depth = depth)
    .plot_require(is.matrix(values) && nrow(values) == length(rows) && ncol(values) == length(grid) &&
                  all(is.finite(values) & values >= 0), "Invalid joint-selection projection.")
    return(values)
  }
  if (!extrapolate && conditional_selected) {
    return(.z_conditional_selected(a, rows, depth, control, grid, side))
  }
  if (.z_retained(a) && depth == "marginal" && (!extrapolate || !vector)) {
    return(.z_cluster(a, rows, extrapolate, control, grid, side))
  }
  pop <- .z_population(a, rows, extrapolate, depth, (vector || conditional_selected) && extrapolate)
  selected <- !extrapolate && !is.null(pop$selection)
  if (selected) {
    br <- if ("bias_indicator" %in% colnames(a$draws)) as.integer(a$draws[rows, "bias_indicator"]) else NULL
    w_grid <- .z_grid_weights(grid, side, a$bias, br, pop$selection$weights)
    studies <- which(!a$bias$exempt)
  }
  slices <- vapply(seq_along(grid), function(j) {
    values <- stats::dnorm(grid[j], pop$mu, pop$sd) * pop$inverse
    if (selected && length(studies)) {
      values[, studies] <- values[, studies, drop = FALSE] * w_grid[, j]
    }
    rowMeans(values)
  }, numeric(length(rows)))
  matrix(slices, nrow = length(rows))
}

.chart_zlines <- function(object, probs = c(.025, .975),
                          max_samples = if (inherits(object, "brma.mv")) 1000 else 10000, plot_ci = TRUE,
                          extrapolate = FALSE, from = -6, to = 6, by = .05, length.out = NULL,
                          col = "black", integration_control = set_selection_likelihood_control(),
                          parallel = FALSE, cores = min(4, RoBMA.get_option("max_cores")), conditioning_depth = "marginal") {
  a <- .analysis(object)
  .plot_flag(plot_ci, "plot_ci")
  .plot_flag(extrapolate, "extrapolate")
  .plot_flag(parallel, "parallel")
  .chart_number(cores, "cores", 1, RoBMA.get_option("max_cores"))
  .plot_require(cores == floor(cores), "Use a whole number of cores.")
  if (inherits(object, "zplot_brma")) {
    record <- .z_record(object)
    conditioning_depth <- record$data$conditioning_depth
    if (missing(integration_control)) integration_control <- record$data$integration_control
  }
  design <- .z_design(object, stats::qnorm(.975), conditioning_depth, integration_control)
  .plot_require(is.numeric(probs) && length(probs) == 2L && all(is.finite(probs)) &&
                  probs[1L] > 0 && probs[2L] < 1 && diff(probs) > 0, "Use two ordered interval probabilities.")
  rows <- .chart_rows(nrow(a$draws), max_samples)
  grid <- .z_axis(from, to, by, length.out)
  if (!extrapolate) {
    edges <- .z_thresholds(a)
    edges <- edges[edges > from & edges < to]
    grid <- sort(c(setdiff(grid, edges), edges, edges))
  }
  # Keep both one-sided limits even if a cut lies exactly on a requested tick.
  side <- as.integer(duplicated(grid)) - as.integer(duplicated(grid, fromLast = TRUE))
  vector <- !is.null(.z_vector_target(a))
  workers <- if (parallel) min(length(rows), cores) else 1L
  if (workers > 1L) {
    pool <- parallel::makePSOCKcluster(workers)
    on.exit(parallel::stopCluster(pool), add = TRUE)
    parallel::clusterCall(pool, .libPaths, .libPaths())
    jobs <- lapply(parallel::splitIndices(length(rows), workers), function(i) rows[i])
    parts <- parallel::parLapply(pool, jobs, .z_slices, a, grid, side, design$integration_control,
                                 conditioning_depth, extrapolate, vector)
    slices <- do.call(rbind, parts)
  } else {
    slices <- .z_slices(rows, a, grid, side, design$integration_control,
                        conditioning_depth, extrapolate, vector)
  }
  bound <- .chart_hd(slices, probs)
  line <- data.frame(x = grid, y = colMeans(slices), y_lCI = bound[1L, ], y_uCI = bound[2L, ])
  list(curve = line, plot_ci = plot_ci, col = col, extrapolate = extrapolate,
       target = list(probs = probs, depth = conditioning_depth, draws = length(rows),
                     reference = if (!extrapolate) "fitted" else if (conditioning_depth != "marginal" && .selected(a))
                       "conditional_pre_selection_gaussian" else if (vector) "pre_selection_gaussian"
                       else "univariate_extrapolation"))
}

.chart_zplot <- function(object, probs = c(.025, .975),
                         max_samples = if (inherits(object, "brma.mv")) 1000 else 10000,
                         plot_fit = TRUE, plot_extrapolation = FALSE, plot_ci = TRUE,
                         plot_thresholds = TRUE, from = -6, to = 6, by.hist = .5,
                         length.out.hist = NULL, by.lines = .05, length.out.lines = NULL,
                         dots_hist = NULL, dots_fit = NULL, dots_extrapolation = NULL,
                         dots_thresholds = NULL, integration_control = set_selection_likelihood_control(),
                         parallel = FALSE, cores = min(4, RoBMA.get_option("max_cores")), significance_level = stats::qnorm(.975),
                         summary_max_samples = 10000, conditioning_depth = "marginal") {
  .plot_flag(plot_fit, "plot_fit")
  .plot_flag(plot_extrapolation, "plot_extrapolation")
  .plot_flag(plot_ci, "plot_ci")
  if (inherits(object, "zplot_brma")) {
    record <- .z_record(object)
    conditioning_depth <- record$data$conditioning_depth
    significance_level <- record$data$significance_level
    if (missing(integration_control)) integration_control <- record$data$integration_control
  }
  .z_design(object, significance_level, conditioning_depth, integration_control)
  .chart_rows(nrow(.analysis(object)$draws), summary_max_samples)
  panel <- .chart_hist(object, from, to, by.hist, length.out.hist, plot_thresholds, dots_thresholds, dots_hist)
  panel$plot_ci <- plot_ci
  panel$target <- list(significance_level = significance_level, depth = conditioning_depth)
  defaults <- list(probs = probs, max_samples = max_samples, plot_ci = plot_ci,
                   from = from, to = to, by = by.lines, length.out = length.out.lines,
                   integration_control = integration_control, parallel = parallel, cores = cores)
  # Resolve numerical layer overrides before rendering. Keep the two
  # estimands explicit even when their grid and draw budget coincide.
  for (key in c("fitted", "extrapolated")) {
    reference <- key == "extrapolated"
    if (if (reference) !plot_extrapolation else !plot_fit) next
    layer <- if (reference) dots_extrapolation else dots_fit
    if (length(layer)) {
      .plot_require(is.list(layer) && !is.null(names(layer)) && all(nzchar(names(layer))) &&
                    !anyDuplicated(names(layer)), "Name each z-curve setting once.")
    }
    names_for_values <- intersect(names(layer), names(defaults))
    args <- defaults
    args[names_for_values] <- layer[names_for_values]
    result <- do.call(.chart_zlines, c(list(object, extrapolate = reference,
      conditioning_depth = conditioning_depth), args), quote = TRUE)
    panel[[key]] <- result$curve
    panel$target[[key]] <- c(result$target, list(plot_ci = result$plot_ci))
    style <- layer[setdiff(names(layer), names_for_values)]
    panel$style[[if (reference) "extrapolation" else "fit"]] <- .layer_style(style)
  }
  panel
}


.validate_zchart <- function(kind, p) {
  finite <- function(tab, keys) {
    is.data.frame(tab) && nrow(tab) > 0L && identical(names(tab), keys) &&
      all(vapply(tab, function(x) is.numeric(x) && all(is.finite(x)), logical(1))) &&
      !is.unsorted(tab$x)
  }
  if (kind != "zplot_lines") {
    .plot_require(finite(p$histogram, c("x", "density", "breaks")) &&
                    all(p$histogram$breaks > 0 & p$histogram$density >= 0) &&
                    is.numeric(p$thresholds) && all(is.finite(p$thresholds)), "Invalid z histogram.")
    counts <- p$counts
    .plot_require(is.numeric(counts) && length(counts) == nrow(p$histogram) &&
                  all(is.finite(counts) & counts >= 0 & counts == floor(counts)) &&
                  .positive(p$n_observed) && p$n_observed == floor(p$n_observed) &&
                  is.numeric(p$n_outside) && length(p$n_outside) == 1L && p$n_outside >= 0 &&
                  sum(counts) + p$n_outside == p$n_observed &&
                  all(p$histogram$density == counts / (p$n_observed * p$histogram$breaks)),
                  "Invalid z histogram counts.")
  }
  if (kind == "zplot_lines") {
    .plot_require(!is.null(p$curve), "Missing z density.")
    .plot_flag(p$extrapolate, "extrapolate")
  }
  if (kind == "zplot") {
    for (key in c("fitted","extrapolated")) {
      if (is.null(p[[key]])) next
      layer <- p$target[[key]]
      .plot_require(is.list(layer) && .positive(layer$draws) && is.numeric(layer$probs) &&
                    length(layer$probs) == 2L && all(layer$probs > 0 & layer$probs < 1) &&
                    diff(layer$probs) > 0 && identical(layer$depth, p$target$depth),
                    "Invalid z-curve target.")
      .plot_flag(layer$plot_ci, "plot_ci")
    }
  }
  if (kind != "zplot_hist") .plot_flag(p$plot_ci, "plot_ci")
  for (curve in list(p$fitted, p$extrapolated, p$curve)) {
    if (is.null(curve)) next
    .plot_require(finite(curve, c("x","y","y_lCI","y_uCI")) &&
                    all(curve$y_lCI >= 0 & curve$y >= 0 & curve$y_uCI >= curve$y_lCI),
                  "Invalid z density coordinates.")
  }
  invisible(NULL)
}

zplot.brma <- function(object, significance_level = stats::qnorm(.975),
                       summary_max_samples = 10000, conditioning_depth = "marginal",
                       integration_control = set_selection_likelihood_control(), ...) {
  .z_design(object, significance_level, conditioning_depth, integration_control)
  .z_live(object, "zplot", list(significance_level = significance_level,
    summary_max_samples = summary_max_samples, conditioning_depth = conditioning_depth,
    integration_control = integration_control), list(...))
}

zplot.zplot_brma <- function(object, ...) plot.zplot_brma(object, ...)

.z_live <- function(object, kind, supplied, dots, plot_type = "base", add = FALSE) {
  .plot_flag(add, "add")
  if (length(dots)) {
    .plot_require(!is.null(names(dots)) && all(nzchar(names(dots))) && !anyDuplicated(names(dots)),
                  "Supply each zplot argument once by name.")
  }
  if ("plot_type" %in% names(dots)) plot_type <- dots$plot_type
  .plot_choice(plot_type, c("base", "ggplot"), "plot_type")
  dots$plot_type <- NULL
  data_only <- .chart_or(dots$as_data, FALSE)
  .plot_flag(data_only, "as_data")
  dots$as_data <- NULL
  style <- c("main","xlab","ylab","xlim","ylim","lty","lwd","col.fill","col","color","colour",
             "linewidth","linetype","fill","alpha")
  options <- dots[setdiff(names(dots), style)]
  args <- c(list(object, kind), supplied, options)
  panel <- do.call(prepare_plot, args, quote = TRUE)
  if (data_only) return(switch(kind, zplot_hist = panel$payload$histogram,
                               zplot_lines = panel$payload$curve, panel$payload))
  do.call(draw_plot, c(list(panel, plot_type, add = add), dots[intersect(names(dots), style)]),
          quote = TRUE)
}

plot.zplot_brma <- function(x, plot_type = "base", probs = c(.025, .975),
                            max_samples = if (inherits(x, "brma.mv")) 1000 else 10000,
                            plot_fit = TRUE, plot_extrapolation = FALSE, plot_ci = TRUE,
                            plot_thresholds = TRUE, from = -6, to = 6, by.hist = .5,
                            length.out.hist = NULL, by.lines = .05, length.out.lines = NULL,
                            dots_hist = NULL, dots_fit = NULL, dots_extrapolation = NULL,
                            dots_thresholds = NULL, integration_control = x[["zplot"]][["data"]][["integration_control"]],
                            parallel = FALSE, cores = min(4, RoBMA.get_option("max_cores")), ...) {
  .z_record(x)
  options <- mget(setdiff(names(formals(plot.zplot_brma)), c("x","plot_type","...")), envir = environment(), inherits = FALSE)
  .z_live(x, "zplot", options, list(...), plot_type)
}

hist.zplot_brma <- function(x, plot_type = "base", from = -6, to = 6, by = .5, length.out = NULL,
                            add = FALSE, plot_thresholds = TRUE, dots_thresholds = NULL,
                            dots_hist = NULL, dots_all = NULL, ...) {
  .z_record(x)
  .z_live(x, "zplot_hist", list(from = from, to = to, by = by, length.out = length.out,
    plot_thresholds = plot_thresholds, dots_thresholds = dots_thresholds,
    dots_hist = dots_hist, dots_all = dots_all), list(...), plot_type, add)
}

lines.zplot_brma <- function(x, plot_type = "base", probs = c(.025, .975),
                             max_samples = if (inherits(x, "brma.mv")) 1000 else 10000,
                             plot_ci = TRUE, extrapolate = FALSE, from = -6, to = 6,
                             by = .05, length.out = NULL, col = "black", as_data = FALSE,
                             integration_control = x[["zplot"]][["data"]][["integration_control"]],
                             parallel = FALSE, cores = min(4, RoBMA.get_option("max_cores")), ...) {
  .z_record(x)
  panel <- prepare_plot(x, "zplot_lines", probs = probs, max_samples = max_samples,
                        plot_ci = plot_ci, extrapolate = extrapolate, from = from, to = to,
                        by = by, length.out = length.out, col = col,
                        integration_control = integration_control, parallel = parallel, cores = cores)
  .plot_flag(as_data, "as_data")
  if (as_data) return(panel$payload$curve)
  draw_plot(panel, plot_type, ..., add = TRUE)
}

.z_layers <- function(values, gg, interval, style, default) {
  .data <- NULL
  ink <- .chart_or(style[["col"]], default)
  fill <- .chart_or(style$col.fill, grDevices::adjustcolor(ink, alpha.f = .chart_or(style$alpha, .18)))
  type <- .chart_or(style$lty, 1)
  width <- .chart_or(style$lwd, if (gg) .5 else 1)
  if (gg) {
    ribbon <- if (interval) ggplot2::geom_ribbon(data = values,
      mapping = ggplot2::aes(x = .data$x, ymin = .data$y_lCI, ymax = .data$y_uCI),
      fill = fill, inherit.aes = FALSE)
    line <- ggplot2::geom_line(data = values, mapping = ggplot2::aes(x = .data$x, y = .data$y),
                              colour = ink, linewidth = width, linetype = type, inherit.aes = FALSE)
    return(Filter(Negate(is.null), list(ribbon, line)))
  }
  if (interval) graphics::polygon(c(values$x, rev(values$x)), c(values$y_lCI, rev(values$y_uCI)),
                                  col = fill, border = NA)
  graphics::lines(values$x, values$y, lwd = width, lty = type, col = ink)
  invisible(NULL)
}

.draw_zchart <- function(kind, p, gg, main, xlab, ylab, col, xlim, ylim, dots) {
  add <- .chart_or(dots$add, FALSE)
  .plot_flag(add, "add")
  if (add && gg && kind == "zplot_hist") .plot_error("Combine ggplot histogram and line layers with '+'.")
  dots$add <- NULL
  if (!is.null(col)) dots$col <- col
  global <- .layer_style(dots, .layer_style(p$style$all))
  if (kind == "zplot_lines") {
    return(.z_layers(p$curve, gg, p$plot_ci, global, p$col))
  }
  bars <- p$histogram
  fitted_ci <- isTRUE(p$target$fitted$plot_ci)
  extrapolated_ci <- isTRUE(p$target$extrapolated$plot_ci)
  if (is.null(xlim)) xlim <- range(bars$x - bars$breaks/2, bars$x + bars$breaks/2)
  if (is.null(xlab)) xlab <- "Z statistic"
  if (is.null(ylab)) ylab <- "Density"
  hist <- .layer_style(p$style$histogram, global)
  boundary <- .chart_or(hist[["col"]], "white")
  fill <- .chart_or(hist$col.fill, "#ADC5D3")
  if (!is.null(hist$alpha)) fill <- grDevices::adjustcolor(fill, alpha.f = hist$alpha)
  style <- .layer_style(p$style$thresholds, global)
  limits <- .chart_or(style[["col"]], "#A24537")
  type <- .chart_or(style$lty, 2)
  width <- .chart_or(style$lwd, if (gg) .5 else 1)
  if (gg) {
    .data <- NULL
    chart <- ggplot2::ggplot() +
      ggplot2::geom_rect(data = bars, ggplot2::aes(xmin = .data$x - .data$breaks/2,
        xmax = .data$x + .data$breaks/2, ymax = .data$density), ymin = 0,
        colour = boundary, fill = fill, linewidth = .chart_or(hist$lwd, .5),
        linetype = .chart_or(hist$lty, 1)) +
      ggplot2::coord_cartesian(xlim = xlim, ylim = ylim) +
      ggplot2::labs(x = xlab, y = ylab, title = main) + ggplot2::theme_minimal()
    if (length(p$thresholds)) chart <- chart +
      ggplot2::geom_vline(xintercept = p$thresholds, colour = limits, linetype = type, linewidth = width)
  } else {
    if (!add) {
      if (is.null(ylim)) ylim <- c(0, 1.05 * max(c(bars$density, p$fitted$y, p$extrapolated$y,
        if (fitted_ci) p$fitted$y_uCI, if (extrapolated_ci) p$extrapolated$y_uCI)))
      graphics::plot(xlim, ylim, type = "n", xlab = xlab, ylab = ylab, main = main, yaxs = "i")
    }
    graphics::rect(bars$x - bars$breaks/2, 0, bars$x + bars$breaks/2, bars$density,
                   border = boundary, col = fill, lty = .chart_or(hist$lty, 1), lwd = .chart_or(hist$lwd, 1))
    if (length(p$thresholds)) graphics::abline(v = p$thresholds, col = limits, lty = type, lwd = width)
  }
  if (!is.null(p$fitted)) {
    layers <- .z_layers(p$fitted, gg, fitted_ci, .layer_style(p$style$fit, global), "#245A87")
    if (gg) chart <- chart + layers
  }
  if (!is.null(p$extrapolated)) {
    layers <- .z_layers(p$extrapolated, gg, extrapolated_ci, .layer_style(p$style$extrapolation, global), "#B75030")
    if (gg) chart <- chart + layers
  }
  if (gg) return(chart)
  invisible(NULL)
}
