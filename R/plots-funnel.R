# Invert the posterior mixture, retaining deterministic outcomes as atoms.
# For selection models normalize each conditional law before averaging.
.chart_normal_mass <- function(lower, upper, mean, sd) {
  l <- (lower - mean) / sd
  h <- (upper - mean) / sd
  right <- l > 0
  l[right] <- -l[right]
  h[right] <- -h[right]
  abs(stats::pnorm(h) - stats::pnorm(l))
}

.chart_selection <- function(location, sigma, se, cuts, omega) {
  k <- ncol(omega)
  limit <- c(-Inf, cuts * se, Inf)
  mass <- vapply(seq_len(k), function(j) {
    .chart_normal_mass(limit[j], limit[j + 1L], location, sigma)
  }, numeric(length(location)))
  dim(mass) <- c(length(location), k)
  norm <- rowSums(omega * mass)
  .plot_require(all(is.finite(norm) & norm > 0), "Cannot normalize a selected prediction.")
  list(mass = mass, limit = limit, norm = norm)
}

.chart_quantile <- function(probs, mu, tau, se = 0, mass = NULL, omega = NULL, cuts = NULL,
                            cutoff_se = se, counts = NULL) {
  n <- length(mu)
  equal <- is.null(mass)
  if (equal) mass <- rep(1 / n, n)
  .plot_require(length(tau) == n && length(mass) == n && n > 0 && all(is.finite(mu)) &&
                  all(is.finite(tau) & tau >= 0) && all(is.finite(mass) & mass >= 0) &&
                  abs(sum(mass) - 1) < 1e-8 &&
                  (is.null(counts) || (length(counts) == n && all(is.finite(counts) & counts >= 0) && sum(counts) > 0)),
                "Invalid predictive mixture.")
  sd <- sqrt(tau^2 + se^2)
  selected <- !is.null(omega) && any(omega != 1)
  if (n == 1L && !selected) return(stats::qnorm(probs, mu, sd))
  if (equal && !selected) {
    return(as.numeric(.mixture_intervals(matrix(mu), matrix(sd), probs)))
  }
  continuous <- sd > 0
  atom_x <- mu[!continuous]
  atom_w <- mass[!continuous]
  if (!any(continuous)) {
    if (all(atom_w == atom_w[1L])) {
      return(as.numeric(.mixture_intervals(matrix(atom_x), matrix(0, length(atom_x), 1L), probs)))
    }
    if (!is.null(counts)) {
      atom_c <- counts[!continuous]
      nz <- atom_c > 0
      atom_x <- atom_x[nz]
      atom_c <- atom_c[nz]
      total_c <- sum(atom_c)
      idx <- order(atom_x)
      cum_c <- cumsum(atom_c[idx])
      cum_c[length(cum_c)] <- total_c
      frac <- cum_c / total_c
      return(vapply(probs, function(q) {
        hit <- which(frac >= q)[1L]
        if (is.na(hit)) hit <- length(idx)
        atom_x[idx[hit]]
      }, numeric(1)))
    }
    nz <- atom_w > 0
    atom_x <- atom_x[nz]
    atom_w <- atom_w[nz]
    idx <- order(atom_x)
    prob <- cumsum(atom_w[idx])
    prob[length(prob)] <- max(prob[length(prob)], 1)
    return(vapply(probs, function(q) atom_x[idx[which(prob >= q)[1L]]], numeric(1)))
  }
  mu <- mu[continuous]
  sd <- sd[continuous]
  mass <- mass[continuous]
  if (selected) {
    omega <- omega[continuous, , drop = FALSE]
    storage.mode(omega) <- "double"
    limits <- c(-Inf, cuts * cutoff_se, Inf)
    res <- .Call(
      C_rm_selected_chart_quantiles,
      as.double(probs), as.double(mu), as.double(sd),
      as.double(mass), omega, as.double(limits),
      as.double(atom_x), as.double(atom_w)
    )
    .plot_require(res$status != 1L, "Cannot normalize a selected prediction.")
    .plot_require(res$status != 2L, "Predictive quantiles lie outside the available bracket.")
    .plot_require(res$status != 3L, "Cannot bracket a predictive quantile.")
    return(res$values)
  }
  cdf <- function(x) {
    sum(atom_w[atom_x <= x]) + sum(mass * stats::pnorm(x, mu, sd))
  }
  lo <- min(mu - 12 * sd, atom_x)
  hi <- max(mu + 12 * sd, atom_x)
  .plot_require(is.finite(lo) && is.finite(hi) && cdf(hi) >= max(probs),
                "Predictive quantiles lie outside the available bracket.")
  minimum <- cdf(lo)
  if (any(minimum >= probs) && !any(atom_x == lo)) {
    .plot_require(FALSE, "Cannot bracket a predictive quantile.")
  }
  vapply(probs, function(q) {
    if (minimum >= q) {
      .plot_require(any(atom_x == lo), "Cannot bracket a predictive quantile.")
      return(lo)
    }
    lower <- lo
    upper <- hi
    for (iter in seq_len(80L)) {
      mid <- lower / 2 + upper / 2
      if (cdf(mid) < q) lower <- mid else upper <- mid
      if (upper - lower <= 1e-9 * max(1, abs(mid))) break
    }
    # Keep exact jumps in the generalized inverse.
    ties <- atom_x[atom_x >= lower & atom_x <= upper]
    if (length(ties)) return(min(ties))
    upper
  }, numeric(1))
}

.chart_weights <- function(a, rows, sampling_bias) {
  plan <- a$bias
  if (!sampling_bias || is.null(plan) || !"selection" %in% plan$kind) return(NULL)
  cuts <- plan$z[is.finite(plan$z)]
  ids <- sprintf("omega[%d]", seq_len(length(cuts) + 1L))
  if (plan$sign > 0) ids <- rev(ids)
  list(cuts = sort(plan$sign * cuts), weights = a$draws[rows, ids, drop = FALSE])
}

.chart_slope <- function(a, rows, name, sampling_bias) {
  if (sampling_bias && name %in% a$bias$kind) return(a$bias$sign * a$draws[rows, name])
  numeric(length(rows))
}

.chart_new_scale <- function(a, newdata) {
  .new_random_scale(a, newdata, .prediction_scales(a, newdata))
}

.chart_scale_variables <- function(a) {
  unique(c(a$scale$variables, unlist(lapply(a$component_scale$roots, function(root) {
    root$design$variables
  }), use.names = FALSE)))
}

# A product-rule funnel is for a new independent estimate. Observations
# sharing sampling error in the original fit do not become siblings of
# this new estimate. A best-result publication still requires its members.
.chart_event <- function(a, rows, sampling_bias, funnel = FALSE) {
  selection <- .chart_weights(a, rows, sampling_bias)
  if (is.null(selection) || all(selection$weights == 1)) return(NULL)
  plan <- a$selection
  if (is.null(plan)) return(selection)
  if (plan$sampling && !length(plan$integrated) && all(selection$weights > 0)) return(NULL)
  if (funnel) {
    active <- rowSums(selection$weights != 1) > 0
    best <- plan$best[a$draws[rows, "bias_indicator"]]
    if (!any(best & active) || (!anyDuplicated(plan$publication_groups) &&
        all(lengths(plan$partition) == 1L))) return(selection)
    .unsupported("A funnel for a best-result publication with dependent members. Use sampling_bias = FALSE")
  }
  if (any(plan$best) || plan$sampling || length(plan$retained) ||
      any(plan$known[row(plan$known) != col(plan$known)] != 0)) {
    .unsupported("A scalar contour for this joint publication event. Use sampling_bias = FALSE")
  }
  selection
}

# The ordinary and selected components stay in one mixture. An outer
# Gaussian source is realized before the reporting law is normalized.
.chart_conditioned <- function(probs, mu, tau, se, mass, selection, context = NULL,
                               sampling_retained = FALSE, counts = NULL) {
  # The physical selection cut depends on the reported SE even when
  # sampling error is a conditioned source outside the reporting law.
  cutoff_se <- se
  if (sampling_retained) {
    context <- if (is.null(context)) rep(se, length(mu)) else sqrt(context^2 + se^2)
    se <- 0
  }
  omega <- selection$weights
  if (!is.null(omega) && se == 0 && any(tau == 0 & rowSums(omega == 0) > 0)) {
    .unsupported("A zero-variance outcome with zero reporting weight")
  }
  if (is.null(selection) || is.null(context) || !any(context > 0)) {
    return(.chart_quantile(probs, mu, tau, se, mass, omega, selection$cuts, cutoff_se, counts = counts))
  }
  if (is.null(mass)) mass <- rep(1 / length(mu), length(mu))
  deterministic <- tau == 0 & se == 0
  integrate <- context > 0 & !deterministic & rowSums(omega != 1) != 0
  plain <- !integrate
  total <- sqrt(tau^2 + context^2)
  omega[deterministic, ] <- 1
  if (!any(integrate)) return(.chart_quantile(probs, mu, total, se, mass, omega, selection$cuts, cutoff_se, counts = counts))
  last <- NULL
  for (rule in .contour_rules) {
    nodes <- rule[, 1L]
    probability <- exp(rule[, 2L] + stats::dnorm(nodes, log = TRUE))
    index <- c(which(plain), rep(which(integrate), length(nodes)))
    centers <- c(mu[plain], mu[integrate] + outer(context[integrate], nodes))
    spread <- c(total[plain], rep(tau[integrate], length(nodes)))
    weights <- c(mass[plain], outer(mass[integrate], probability))
    value <- .chart_quantile(probs, centers, spread, se, weights, omega[index, , drop = FALSE],
                             selection$cuts, cutoff_se)
    if (!is.null(last) && all(abs(value - last) <= 1e-5 * pmax(1, abs(value)))) return(value)
    last <- value
  }
  .plot_error("The conditioned publication quantiles did not converge. Use sampling_bias = FALSE for the unselected law.",
              c("RoBMA_funnel_quadrature_rejected", "RoBMA_plot_integration_error"))
}

# Retained contexts can be much wider than the conditional outcome.
# Keep the longer rules for such cases, leaving the early stopping check intact.
.contour_rules <- c(.paired_rules, lapply(c(171L, 257L, 401L), .hermite_rule))

.funnel_sources <- function(a, rows, tau) {
  s <- a$selection
  if (is.null(a$mv)) {
    parts <- list(estimate = tau^2)
    if (!is.null(a$cluster)) {
      share <- a$draws[,"rho"]
      parts <- list(estimate = (1 - share)*tau^2, cluster = share*tau^2)
    }
  } else {
    parts <- .prediction_variances(a, NULL, .prediction_scales(a))
  }
  # Sum by declared owner before reducing to a common row. A shared
  # total alone does not ensure a shared conditional distribution.
  .plot_require(setequal(names(parts), names(s$source_roles)),
                "The fitted variance sources and publication roles do not match.")
  spread <- function(role) {
    keys <- names(s$source_roles)[s$source_roles == role]
    if (!length(keys)) return(numeric(length(rows)))
    value <- Reduce("+", parts[keys])[rows,,drop=FALSE]
    first <- value[,1L]
    same <- abs(value-first) <= 64 * .Machine$double.eps * pmax(value, first)
    if (!all(same)) .unsupported("A funnel with study-specific publication variances")
    sqrt(first)
  }
  list(inside = spread("integrate"), outside = spread("condition"))
}

.chart_funnel_bands <- function(a, grid, predictive, heterogeneity, sampling_bias, max_samples) {
  tau <- .row_scale(a)
  if (a$has_mods || !is.null(a$scale) || length(.chart_scale_variables(a)) > 0L || any(tau != tau[, 1L])) {
    .unsupported("An outcome funnel with study-specific location or heterogeneity")
  }
  n <- nrow(a$draws)
  rows <- if (predictive) .chart_rows(n, max_samples) else seq_len(n)
  mu <- .location(a)[rows, 1L]
  sd <- if (heterogeneity) tau[rows, 1L] else numeric(length(rows))
  pet <- .chart_slope(a, rows, "PET", sampling_bias)
  peese <- .chart_slope(a, rows, "PEESE", sampling_bias)
  selection <- .chart_event(a, rows, sampling_bias, funnel = TRUE)
  omega <- selection$weights
  context <- NULL
  sampling_retained <- !is.null(selection) && isTRUE(a$selection$sampling)
  if (!is.null(selection) && heterogeneity && length(a$selection$retained)) {
    source <- .funnel_sources(a, rows, tau)
    sd <- source$inside
    context <- source$outside
  } else if (!is.null(selection) && heterogeneity && .z_retained(a)) {
    root <- .tau_draws(a)[, 1L]
    context <- (root * sqrt(.between_share(a, a$draws)))[rows]
    sd <- (root * sqrt(.within_share(a, a$draws)))[rows]
  }
  mass <- NULL
  counts <- NULL
  if (!predictive) {
    groups <- .model_groups(a)
    combine <- function(x) unname(vapply(groups, function(i) mean(x[i]), numeric(1)))
    mu <- combine(mu)
    sd <- sqrt(combine(sd^2))
    if (!is.null(context)) context <- sqrt(combine(context^2))
    pet <- combine(pet)
    peese <- combine(peese)
    counts <- as.numeric(unname(lengths(groups)))
    mass <- counts / n
    if (!is.null(omega)) {
      selection$weights <- matrix(vapply(seq_len(ncol(omega)), function(j) combine(omega[, j]),
                             numeric(length(groups))), nrow = length(groups))
    }
  }
  vapply(grid, function(se) {
    .chart_conditioned(c(.025,.5,.975), mu + se * pet + se^2 * peese, sd, se, mass,
                       selection, context, sampling_retained, counts = counts)
  }, numeric(3L))
}

funnel.brma <- function(x, residual, type = "LOO-PIT", unit = "estimate", conditioning_depth = "marginal",
                        sampling_heterogeneity = TRUE, sampling_bias = TRUE, max_samples = 10000,
                        plot_type = "base", ...) {
  .chart_live(x, "funnel", match.call(expand.dots = FALSE), environment(), list(...))
}

bfunnel.brma <- function(x, sampling_heterogeneity = TRUE, sampling_bias = TRUE,
                         max_samples = 10000, plot_type = "base", ...) {
  .chart_live(x, "bfunnel", match.call(expand.dots = FALSE), environment(), list(...))
}

.chart_funnel <- function(object, predictive, residual = NULL, type = "LOO-PIT", unit = "estimate",
                          conditioning_depth = "marginal", sampling_heterogeneity = TRUE,
                          sampling_bias = TRUE, max_samples = 10000, xlim = NULL, ylim = NULL,
                          xlab = NULL, ylab = "Standard Error", refline = NULL) {
  a <- .analysis(object)
  .plot_flag(sampling_heterogeneity, "sampling_heterogeneity")
  .plot_flag(sampling_bias, "sampling_bias")
  if (predictive && (!missing(residual) || !missing(type) || !missing(unit) || !missing(conditioning_depth))) {
    .unsupported("Residual adjustments in bfunnel")
  }
  normal <- identical(a$family, "normal")
  if (predictive && !normal) .unsupported("Posterior predictive funnels for discrete outcomes")
  if (is.null(residual)) {
    tau <- .row_scale(a)
    residual <- !predictive && (a$has_mods || !is.null(a$scale) || length(.chart_scale_variables(a)) > 0L || any(tau != tau[, 1L]))
  }
  .plot_flag(residual, "residual")
  if (residual) {
    .plot_choice(type, c("LOO-PIT", "rstudent", "rstandard", "outcome"), "type")
    if (type %in% c("rstudent", "LOO-PIT")) {
      if (!missing(conditioning_depth)) .unsupported("A conditioning depth for LOO-PIT")
      res <- stats::rstudent(object, unit = unit)
      se <- res$se
      value <- res$z * se
    } else if (type == "rstandard") {
      res <- stats::rstandard(object, unit = unit, conditioning_depth = conditioning_depth)
      se <- res$se
      value <- res$resid
    } else {
      res <- stats::residuals(object, type = type, unit = unit, conditioning_depth = conditioning_depth)
      se <- if (is.data.frame(res)) res$se else a$se
      value <- if (is.data.frame(res)) res$resid else res
    }
    label <- "Residual"
  } else {
    .plot_choice(unit, c("estimate","cluster"), "unit")
    if (conditioning_depth != "marginal") .unsupported("Non-marginal outcome funnel")
    if (unit == "cluster") {
      warning(warningCondition("An outcome funnel displays observed estimates. 'unit' applies only to residuals.",
                               class="RoBMA_funnel_unit", call=NULL))
    }
    value <- a$y
    se <- a$se
    label <- if (normal) "Observed Effect Size" else "Observed Effect Size (Descriptive Normal Approximation)"
  }
  .plot_require(length(se) > 0L && length(value) == length(se) && all(is.finite(value)) &&
                  all(is.finite(se) & se >= 0), "Invalid funnel observations.")
  ylim <- .chart_range(c(0, se), ylim)
  .plot_require(min(ylim) >= 0, "Funnel limits must represent nonnegative standard errors.")
  grid <- seq(min(ylim), max(ylim), length.out = 100L)
  band <- if (residual) outer(stats::qnorm(c(.025,.5,.975)), grid) else {
    .chart_funnel_bands(a, grid, predictive, sampling_heterogeneity, sampling_bias, max_samples)
  }
  if (!is.null(refline)) .chart_number(refline, "refline")
  xlim <- .chart_range(c(value, band), xlim)
  xy <- function(x, y = grid) data.frame(x = unname(x), y = y)
  out <- list(points = xy(value, se), funnel = xy(c(rev(band[1, ]), band[3, ]), c(rev(grid), grid)),
              funnel_edge1 = xy(band[1, ]), funnel_edge2 = xy(band[3, ]),
              background = xy(xlim[c(1,2,2,1)], ylim[c(1,1,2,2)]),
              x_range = pretty(xlim), y_range = pretty(ylim), xlim = xlim, ylim = ylim,
              xlab = .chart_or(xlab, label), ylab = ylab, refline = if (is.null(refline)) xy(band[2, ]) else xy(rep(refline, 2L), ylim))
  if (residual) {
    out$points$unit <- unit
    if (type %in% c("rstudent", "LOO-PIT")) {
      out$points$retained_context <- attr(a$results[["loo"]], "RoBMA_target")$retained_context
    } else out$points$conditioning_depth <- conditioning_depth
    for (key in intersect(c("cluster","n_estimates"), names(res))) out$points[[key]] <- as.vector(res[[key]])
  } else {
    out$estimand <- if (predictive) "posterior_predictive" else "plugin"
    attr(out, "RoBMA_target") <- list(method = if (predictive) "bfunnel()" else "funnel()",
      reported_target = "marginal new-estimate outcome distribution",
      reference_law = "independently_published_new_estimate_product_rule",
      bias_adjusted = !sampling_bias, sampling_heterogeneity = sampling_heterogeneity)
    if (!normal) {
      warning("The GLMM funnel shows a descriptive Normal approximation on the effect-size scale.", call. = FALSE)
      out$approximation <- list(method = "normal_effect_size_approximation",
        descriptive = TRUE, fitted_discrete_likelihood_coverage = FALSE)
    }
  }
  out
}

