# Quantity views and study labels are resolved before any summaries.
blup <- function(object, ...) UseMethod("blup")
ranef <- function(object, ...) UseMethod("ranef")
true_effects <- function(object, ...) UseMethod("true_effects")
pooled_effect <- function(object, ...) UseMethod("pooled_effect")
pooled_heterogeneity <- function(object, ...) UseMethod("pooled_heterogeneity")
summary_heterogeneity <- function(object, ...) UseMethod("summary_heterogeneity")

.study_names <- function(a) {
  ids <- as.character(a$slab)
  if (!length(ids)) ids <- as.character(seq_along(a$y))
  blank <- is.na(ids) | !nzchar(ids)
  ids[blank] <- as.character(which(blank))
  make.unique(ids)
}

.estimate_family <- function(a) is.null(a$family) || identical(a$family, "normal")
.estimate_rows <- function(a, conditional, term = "intercept") {
  if (!.flag(conditional, "conditional")) return(rep(TRUE, nrow(a$draws)))
  if (!a$averaged) .invalid("Conditional estimates require a model-averaged analysis.")
  if (!term %in% colnames(a$events)) .unsupported(paste("Conditional estimates for", term))
  keep <- a$events[, term]
  if (!any(keep)) .invalid("No sampled model satisfies this condition.")
  keep
}

.estimate_probs <- function(probs) {
  if (is.null(probs)) return(numeric())
  if (!is.numeric(probs) || !is.null(dim(probs)) || any(!is.finite(probs) | probs < 0 | probs > 1) ||
      anyDuplicated(probs)) .invalid("Supply distinct, finite probabilities between zero and one.")
  probs
}

.estimate_result <- function(a, values, names, component, title, probs, conditional,
                             term = "intercept", mixture = NULL) {
  keep <- .estimate_rows(a, conditional, term)
  probs <- .estimate_probs(probs)
  values <- values[keep, , drop = FALSE]
  colnames(values) <- names
  if (!is.null(mixture)) {
    mixture[c("location", "scale")] <- lapply(mixture[c("location", "scale")], function(x) {
      selected <- x[keep, , drop = FALSE]
      colnames(selected) <- names
      selected
    })
  }
  .new_brma_samples(samples = values, chains = if (conditional) rep(1L, sum(keep)) else a$chain,
                    probs = probs, component = component, title = title, prediction_mixture = mixture)
}

# Invert the equally weighted mixture CDF, including draws with tau = 0.
# Each component quantile brackets its mixture quantile. The infimum is
# taken on the right-continuous CDF, including jumps at structural atoms.
.mixture_intervals <- function(location, scale, probs, transform = NULL) {
  .estimate_probs(probs)
  if (!is.matrix(location) || !is.matrix(scale) || !identical(dim(location), dim(scale)) ||
      !nrow(location) || any(!is.finite(location)) || any(!is.finite(scale) | scale < 0)) {
    .invalid("A predictive mixture requires aligned finite locations and nonnegative scales.")
  }
  out <- matrix(NA_real_, ncol(location), length(probs),
                dimnames = list(colnames(location), if (length(probs)) paste0("PI_", probs)))
  for (j in seq_len(ncol(location))) {
    mu <- location[, j]
    tau <- scale[, j]
    normal <- tau > 0
    for (i in seq_along(probs)) {
      p <- probs[i]
      quantiles <- mu
      quantiles[normal] <- stats::qnorm(p, mu[normal], tau[normal])
      left <- min(quantiles)
      right <- max(quantiles)
      if (p == 0 || p == 1 || left == right) {
        out[j, i] <- if (p == 0) left else right
        next
      }
      if (!any(normal)) {
        out[j, i] <- stats::quantile(mu, p, type = 1L, names = FALSE)
        next
      }
      for (step in seq_len(90L)) {
        mid <- left / 2 + right / 2
        if (mid == left || mid == right) break
        if (p <= .5) {
          above <- sum(stats::pnorm(mid, mu[normal], tau[normal])) +
            sum(mu[!normal] <= mid) >= p * length(mu)
        } else {
          above <- sum(stats::pnorm(mid, mu[normal], tau[normal], lower.tail = FALSE)) +
            sum(mu[!normal] > mid) <= (1 - p) * length(mu)
        }
        if (above) right <- mid else left <- mid
      }
      out[j, i] <- right
    }
  }
  if (!is.null(transform)) {
    out <- .effect_transform(out, transform$measure, transform$output_measure, transform$transform)
  }
  out
}

.est_effect <- function(x, a, output_measure = NULL, transform = NULL) {
  if (is.null(output_measure) && is.null(transform)) return(x)
  .effect_transform(x, a$measure, output_measure, transform)
}

.sd_components <- function(a, component) {
  if (is.null(component)) component <- "all"
  if (!is.character(component) || length(component) != 1L || is.na(component)) {
    .invalid("Select a single heterogeneity component.")
  }
  tau <- .tau_draws(a)
  blocks <- a$mv$blocks
  if (!length(blocks)) {
    if (!component %in% c("tau", "total", "all")) .invalid("Unknown heterogeneity component.")
    return(list(heterogeneity = tau))
  }
  shares <- if (length(blocks) == 1L) list(1) else {
    rho <- a$draws[, "rho"]
    list(1 - rho, rho)
  }
  parts <- stats::setNames(lapply(shares, function(s) tau * sqrt(s)), names(blocks))
  if (component == "total") return(list(total = tau))
  if (component == "all") return(parts)
  if (component == "tau" && length(parts) == 1L) return(parts)
  if (!component %in% names(parts)) .invalid("Unknown heterogeneity component.")
  parts[component]
}

.pooled_scale <- function(a) {
  matrix(rowMeans(.tau_draws(a)), ncol = 1L, dimnames = list(NULL, "tau"))
}

pooled_effect.brma <- function(object, bias_adjusted = TRUE, output_measure = NULL,
                               transform = NULL, probs = c(.025, .975), conditional = FALSE, ...) {
  a <- .analysis(object)
  .no_dots(...)
  mu <- .location(a)
  if (!.flag(bias_adjusted, "bias_adjusted")) mu <- .observed_location(a, mu)
  pooled <- matrix(rowMeans(mu), ncol = 1L, dimnames = list(NULL, "mu"))
  conversion <- if (!is.null(output_measure) || !is.null(transform)) {
    list(measure = a$measure, output_measure = output_measure, transform = transform)
  }
  .estimate_result(a, .est_effect(pooled, a, output_measure, transform),
                   "mu", "location", "Pooled Effect Size", probs, conditional,
                   mixture = list(location = pooled, scale = .pooled_scale(a), transform = conversion))
}

pooled_heterogeneity.brma <- function(object, probs = c(.025, .975), conditional = FALSE,
                                      component = "all", ...) {
  a <- .analysis(object)
  .no_dots(...)
  scales <- .sd_components(a, component)
  result <- lapply(names(scales), function(id) {
    label <- if (id == "total" && length(a$mv$blocks) > 1L) "tau_total" else "tau"
    .estimate_result(a, matrix(rowMeans(scales[[id]]), ncol = 1L), label, "heterogeneity",
                     "Pooled Heterogeneity", probs, conditional, "tau")
  })
  names(result) <- names(scales)
  if (length(result) == 1L) result[[1L]] else .new_brma_samples_list(result)
}

.precision_unavailable <- function(i, value) {
  stop(errorCondition("A draw has insufficient precision to solve its marginal covariance.",
                      class = c("RoBMA_known_v_precision_unavailable", "RoBMA_numerical_unavailable"),
                      rows = i, reciprocal_condition = value, call = NULL))
}

.precision <- function(M, i) {
  rc <- rcond(M)
  if (!is.finite(rc) || rc <= 2e-10) .precision_unavailable(i, rc)
  tryCatch(chol2inv(chol(M)), error = function(e) .precision_unavailable(i, rc))
}

.case_power <- function(a) {
  if (is.null(a$weights)) rep(1, length(a$se)) else a$weights
}

# One conditional normal system serves BLUPs and GLS diagnostics. The
# observation law remains unpowered even when the precision is weighted.
.covariance_frame <- function(a, i, tau, V) {
  k <- length(a$se)
  w <- .case_power(a)
  if (!is.null(a$V)) {
    if (any(w != 1)) .unsupported("Weighted known-covariance diagnostics")
    G <- .latent_cov(a, i)
    return(list(M = V + G, P = .precision(V + G, i), V = V, between = NULL))
  }
  within <- tau[i, ]^2
  between <- matrix(0, k, k)
  if (!is.null(a$cluster)) {
    rho <- a$draws[i, "rho"]
    between <- tcrossprod(tau[i, ]) * rho * outer(a$cluster, a$cluster, "==")
    within <- within * (1 - rho)
  }
  variance <- a$se^2 + within
  M <- between + diag(variance, k)
  precision <- .precision(between + diag(variance / w, k), i)
  list(M = M, P = precision, V = diag(a$se^2 / w, k), between = between)
}

.blup_draws <- function(a, bias_adjusted = FALSE, component = "all") {
  mu <- .location(a)
  observed <- .observed_location(a, mu)
  base <- if (.flag(bias_adjusted, "bias_adjusted")) mu else observed
  if (component == "fixed") return(base)
  if (component == "cluster" && is.null(a$cluster)) .unsupported("Cluster BLUPs without a cluster")
  if (!.estimate_family(a)) {
    if (component == "cluster") return(.cluster_location(a, a$draws, base, .tau_draws(a)))
    return(.true_draws(a, bias_adjusted = bias_adjusted))
  }
  delta <- sweep(-observed, 2L, a$y, "+")
  tau <- .tau_draws(a)
  if (is.null(a$V)) {
    within <- .within(a, a$draws, tau)^2
    variance <- sweep(within, 2L, a$se^2 / .case_power(a), "+")
    between <- matrix(0, nrow(delta), ncol(delta))
    if (a$multilevel && .selected(a)) {
      between <- .cluster_location(a, a$draws, between, tau)
    } else if (a$multilevel) {
      loading <- sqrt(a$draws[, "rho"]) * tau
      for (j in split(seq_along(a$y), a$cluster)) {
        load <- loading[, j, drop = FALSE]
        cross <- load / variance[, j, drop = FALSE]
        score <- rowSums(cross * delta[, j, drop = FALSE])
        between[, j] <- load * (score / (1 + rowSums(cross * load)))
      }
    }
    if (component == "cluster") return(base + between)
    return(base + between + (within / variance) * (delta - between))
  }
  V <- .sampling_cov(a)
  for (i in seq_len(nrow(delta))) {
    latent <- .latent_cov(a, i)
    innovation <- .precision(latent + V, i) %*% delta[i, ]
    delta[i, ] <- as.numeric(latent %*% innovation)
  }
  base + delta
}

fitted.brma <- function(object, unit = "estimate", conditioning_depth = "marginal",
                        component = "location", bias_adjusted = FALSE, output_measure = NULL,
                        transform = NULL, conditional = FALSE, ...) {
  a <- .analysis(object)
  dots <- list(...)
  if (length(dots) && !identical(names(dots), "quiet")) .unsupported("Additional fitted settings")
  if (!identical(unit, "estimate")) .unsupported("Cluster-level fitted summaries")
  if (identical(component, "scale") && (!is.null(output_measure) || !is.null(transform))) {
    .invalid("Effect transformations are not available for a heterogeneity scale.")
  }
  if (is.null(component)) component <- "location"
  if (component == "mods") component <- "location"
  if (!component %in% c("location", "scale", "all")) .invalid("Unknown fitted component.")
  depth <- switch(conditioning_depth, marginal = "fixed", cluster = "cluster", estimate = "all",
                  .invalid("Unknown conditioning depth."))
  average <- function(x, term) {
    keep <- .estimate_rows(a, conditional, term)
    stats::setNames(colMeans(x[keep, , drop = FALSE]), .study_names(a))
  }
  if (component == "scale" && depth != "fixed") .invalid("Use marginal depth for heterogeneity.")
  out <- list()
  if (component != "scale") {
    transformed <- .est_effect(.blup_draws(a, bias_adjusted, depth), a, output_measure, transform)
    out$location <- average(transformed, "intercept")
  }
  if (component != "location") out$scale <- average(.tau_draws(a), "tau")
  if (component == "all") out else out[[1L]]
}

blup.brma <- function(object, bias_adjusted = FALSE, output_measure = NULL, transform = NULL,
                      probs = c(.025, .975), ...) {
  a <- .analysis(object)
  dots <- list(...)
  if (length(dots) && !identical(names(dots), "conditional")) .unsupported("Additional BLUP settings")
  values <- .est_effect(.blup_draws(a, bias_adjusted), a, output_measure, transform)
  .estimate_result(a, values, paste0("theta[", seq_along(a$se), "]"), "estimate",
                   "True Effects (BLUP Means)", probs, if (length(dots)) dots$conditional else FALSE)
}

true_effects.brma <- function(object, bias_adjusted = FALSE, output_measure = NULL, transform = NULL,
                              probs = c(.025, .975), ...) {
  blup(object, bias_adjusted = bias_adjusted, output_measure = output_measure,
       transform = transform, probs = probs, ...)
}

ranef.brma <- function(object, bias_adjusted = FALSE, probs = c(.025, .975),
                       component = "all", simplify = TRUE, expand = TRUE, ...) {
  a <- .analysis(object)
  dots <- list(...)
  if (length(dots) && !identical(names(dots), "conditional")) .unsupported("Additional random-effect settings")
  conditional <- if (length(dots)) dots$conditional else FALSE
  .flag(expand, "expand")
  .flag(simplify, "simplify")
  fixed <- .blup_draws(a, bias_adjusted, "fixed")
  total <- .blup_draws(a, bias_adjusted) - fixed
  component_draws <- function(x, prefix, labels = .study_names(a)) {
    .estimate_result(a, x, paste0(prefix, "[", labels, "]"), "random", "Random Effects", probs, conditional)
  }
  if (length(a$mv$blocks)) {
    names <- names(a$mv$blocks)
    tau <- .tau_draws(a)
    shifts <- stats::setNames(lapply(names, function(key) total * 0), names)
    residual <- sweep(-.observed_location(a, .location(a)), 2L, a$y, "+")
    for (i in seq_len(nrow(total))) {
      score <- .precision(a$V + .latent_cov(a, i), i) %*% residual[i, ]
      shares <- if (length(names) == 1L) 1 else c(1 - a$draws[i, "rho"], a$draws[i, "rho"])
      for (j in seq_along(names)) {
        shifts[[j]][i, ] <- as.numeric(shares[j] * tau[i, ] * (a$mv$blocks[[j]] %*% (tau[i, ] * score)))
      }
    }
    if (!expand && !is.null(a$scale)) .unsupported("Unexpanded scale-dependent random components")
    if (!expand && component == "total" && length(names) > 1L) {
      .unsupported("An unexpanded total with multiple grouping levels")
    }
    parts <- lapply(names, function(key) {
      group <- a$mv$terms[[key]]
      ids <- if (expand) seq_along(group) else which(!duplicated(group))
      labels <- if (expand) .study_names(a) else as.character(group[ids])
      component_draws(shifts[[key]][, ids, drop = FALSE], paste0("u_", key), labels)
    })
    names(parts) <- names
    if (!expand && component == "total") return(parts[[1L]])
  } else if (is.null(a$cluster)) {
    parts <- list(estimate = component_draws(total, "u"))
  } else {
    between <- .blup_draws(a, bias_adjusted, "cluster") - fixed
    if (!expand && component == "total") .unsupported("An unexpanded total with clustered effects")
    ids <- if (expand) seq_along(a$y) else which(!duplicated(a$cluster))
    names <- if (expand) .study_names(a) else as.character(a$cluster[ids])
    if (!expand && any(vapply(split(seq_along(a$y), a$cluster), function(rows) {
      any(vapply(rows, function(i) !isTRUE(all.equal(between[, i], between[, rows[1L]], tolerance = 1e-10)), logical(1)))
    }, logical(1)))) .unsupported("Distinct within-cluster conditional means without expansion")
    parts <- list(cluster = component_draws(between[, ids, drop = FALSE], "u_cluster", names),
                  estimate = component_draws(total - between, "u_estimate"))
  }
  if (component == "total") return(component_draws(total, "u"))
  if (component != "all") {
    if (!component %in% names(parts)) .invalid("Unknown random-effect component.")
    return(parts[[component]])
  }
  if (simplify && length(parts) == 1L) parts[[1L]] else .new_brma_samples_list(parts)
}

# Members retain all fitted location terms and only their own bias column.
.design_classes <- function(a, rows, omit_fixed_intercept = FALSE) {
  key <- rep("location", length(rows))
  if (!is.null(a$bias)) {
    mechanism <- a$bias$kind[a$draws[rows, "bias_indicator"]]
    regression <- mechanism %in% c("PET", "PEESE")
    key[regression] <- mechanism[regression]
  }
  design <- a$design$matrix
  terms <- a$design$terms
  intercept <- a$priors[["mu_intercept"]]
  if (omit_fixed_intercept && !is.null(intercept) && intercept$distribution == "point" &&
      intercept$parameters$location == 0 && is.null(a$nulls[["mu_intercept"]])) {
    design <- design[, terms != "intercept", drop = FALSE]
    terms <- terms[terms != "intercept"]
  }
  lapply(split(seq_along(rows), key), function(positions) {
    id <- key[positions[1L]]
    if (id != "location") {
      column <- a$bias$sign * !a$bias$exempt * (if (id == "PET") a$se else a$se^2)
      design <- cbind(design, column)
      terms <- c(terms, id)
      colnames(design)[ncol(design)] <- id
    }
    list(index = positions, X = design, terms = terms)
  })
}

.reference_variance <- function(a, rows) {
  reference <- rep(NA_real_, length(rows))
  if (!is.null(a$V) || any(!is.finite(a$se) | a$se <= 0)) return(reference)
  for (group in .design_classes(a, rows)) {
    basis <- qr(group$X / a$se)
    df <- length(a$se) - basis$rank
    if (!df) return(rep(NA_real_, length(rows)))
    residual_space <- qr.Q(basis, complete = TRUE)[, basis$rank + seq_len(df), drop = FALSE]
    reference[group$index] <- df / sum((residual_space / a$se)^2)
  }
  reference
}

summary_heterogeneity.brma <- function(object, probs = c(.025, .975), component = "all", ...) {
  a <- .analysis(object)
  .no_dots(...)
  probs <- .estimate_probs(probs)
  scales <- .sd_components(a, component)
  if (!is.null(a$V)) {
    result <- lapply(names(scales), function(id) {
      tau2 <- rowMeans(scales[[id]]^2)
      measures <- if (id == "total" && length(a$mv$blocks) > 1L) {
        list(tau_total = sqrt(tau2), tau2_total = tau2)
      } else list(tau = sqrt(tau2), tau2 = tau2)
      .heterogeneity_table(measures, probs, id)
    })
    names(result) <- names(scales)
    if (length(result) == 1L) return(result[[1L]])
    return(structure(result, class = c("summary_heterogeneity.brma_list", "list")))
  }
  variance <- scales[[1L]]^2
  total <- rowMeans(variance)
  measures <- list(tau = sqrt(total), tau2 = total)
  if (!is.null(a$cluster)) {
    rho <- a$draws[, "rho"]
    measures <- list(tau = sqrt(total), rho = rho,
                     "tau [within]" = sqrt(total * (1 - rho)), "tau [between]" = sqrt(total * rho),
                     tau2 = total, "tau2 [within]" = total * (1 - rho), "tau2 [between]" = total * rho)
  }
  reference <- .reference_variance(a, seq_len(nrow(variance)))
  if (!anyNA(reference)) {
    measures$I2 <- 100 * rowMeans(variance / (variance + reference))
    if (!is.null(a$cluster)) {
      measures[["I2 [within]"]] <- measures$I2 * (1 - rho)
      measures[["I2 [between]"]] <- measures$I2 * rho
    }
    measures$H2 <- 1 + total / reference
  }
  .heterogeneity_table(measures, probs, "heterogeneity")
}

.heterogeneity_table <- function(measures, probs, component) {
  result <- do.call(rbind, lapply(measures, function(x) {
    values <- c(Mean = mean(x), SD = stats::sd(x))
    if (length(probs)) values <- c(values, stats::setNames(stats::quantile(x, probs, names = FALSE),
                                                          as.character(probs)))
    values
  }))
  estimates <- as.data.frame(result, optional = TRUE)
  attr(estimates, "intervals") <- as.character(probs)
  structure(list(estimates = estimates, component = component),
            class = "summary_heterogeneity.brma")
}

print.summary_heterogeneity.brma <- function(x, ...) {
  print(x$estimates, ...)
  invisible(x)
}

print.summary_heterogeneity.brma_list <- function(x, ...) {
  for (id in names(x)) {
    cat(id, "\n")
    print(x[[id]], ...)
  }
  invisible(x)
}

as.data.frame.summary_heterogeneity.brma <- function(x, row.names = NULL, optional = FALSE,
                                                      stringsAsFactors = FALSE, ...) {
  .no_dots(...)
  tab <- x$estimates
  interval <- names(tab) %in% attr(tab, "intervals", exact = TRUE)
  if (any(interval)) names(tab)[interval] <- paste0("CI_", names(tab)[interval])
  data.frame(component = x$component, parameter = rownames(tab), tab, row.names = row.names,
             check.names = !optional, stringsAsFactors = stringsAsFactors)
}

as.data.frame.summary_heterogeneity.brma_list <- function(x, row.names = NULL, optional = FALSE,
                                                           format = c("long", "list"),
                                                           stringsAsFactors = FALSE, ...) {
  .no_dots(...)
  tables <- lapply(names(x), function(id) {
    tab <- as.data.frame(x[[id]], optional = optional, stringsAsFactors = stringsAsFactors)
    tab$component <- id
    tab
  })
  names(tables) <- names(x)
  if (match.arg(format) == "list") return(tables)
  .stack_diagnostic_frames(tables, row.names)
}
