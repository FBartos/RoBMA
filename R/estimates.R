# Quantity views and study labels are resolved before any summaries.
blup <- function(object, ...) UseMethod("blup")
ranef <- function(object, ...) UseMethod("ranef")

blup.default <- function(object, ...) .forward_metafor("blup", object, ...)

ranef.default <- function(object, ...) {
  if (inherits(object, "rma") && requireNamespace("metafor", quietly = TRUE)) {
    return(do.call(getExportedValue(asNamespace("metafor"), "ranef"),
                   c(list(object), list(...)), envir = asNamespace("metafor")))
  }
  if (inherits(object, c("merMod", "glmerMod", "lmerMod")) && isNamespaceLoaded("lme4")) {
    return(do.call(getExportedValue(asNamespace("lme4"), "ranef"),
                   c(list(object), list(...)), envir = asNamespace("lme4")))
  }
  if (isNamespaceLoaded("nlme")) {
    return(do.call(getExportedValue(asNamespace("nlme"), "ranef"),
                   c(list(object), list(...)), envir = asNamespace("nlme")))
  }
  if (isNamespaceLoaded("lme4")) {
    return(do.call(getExportedValue(asNamespace("lme4"), "ranef"),
                   c(list(object), list(...)), envir = asNamespace("lme4")))
  }
  .unsupported(paste0("ranef() for objects of class '", paste(class(object), collapse = "', '"), "'"))
}
true_effects <- function(object, ...) UseMethod("true_effects")
pooled_effect <- function(object, ...) UseMethod("pooled_effect")
pooled_heterogeneity <- function(object, ...) UseMethod("pooled_heterogeneity")
summary_heterogeneity <- function(object, ...) UseMethod("summary_heterogeneity")

# Accept the same unique abbreviations as the public match.arg selectors
# and keep failures in the package condition hierarchy.
.postfit_choice <- function(value, allowed, argument) {
  if (is.character(value) && length(value) == 1L && !is.na(value)) {
    i <- pmatch(value, allowed)
    if (!is.na(i)) return(allowed[i])
  }
  .invalid(paste("Select a unique", argument, "from", paste(allowed, collapse = ", ")))
}

# Fitted values, random effects and pooled effects specialize predict().
# Accept their forwarded settings once and warn about unused public dots.
.postfit_dots <- function(dots, caller, allowed, depth = NULL, fixed = FALSE) {
  if (!length(dots)) return(list())
  keys <- names(dots)
  if (is.null(keys)) keys <- rep("", length(dots))
  if (anyDuplicated(keys[nzchar(keys)])) .invalid("Specify each argument once.")
  if (fixed && any(keys %in% c("newdata", "type", "quiet"))) {
    .invalid(paste(caller, "sets its own prediction rows, type and verbosity."))
  }
  if (!is.null(depth)) allowed <- c(allowed, "as_measure", "V_new", "conditioning_depth")
  unused <- !keys %in% allowed
  if (any(unused)) {
    labels <- ifelse(nzchar(keys), keys, "<unnamed>")
    warning(warningCondition(
      paste(caller, "ignored unused arguments", paste(sQuote(labels[unused]), collapse = ", ")),
      class = "RoBMA_unused_argument", call = NULL))
  }
  dots <- dots[!unused]
  if ("as_measure" %in% names(dots)) .flag(dots$as_measure, "as_measure")
  if (!is.null(dots$V_new)) .invalid("V_new requires explicit, sampling-dependent predictions.")
  if ("conditioning_depth" %in% names(dots)) {
    requested <- .postfit_choice(dots$conditioning_depth, c("marginal", "cluster", "estimate"), "conditioning_depth")
    if (requested != depth) .invalid(paste(caller, "requires conditioning_depth =", depth))
  }
  dots
}

.study_names <- function(a) {
  ids <- as.character(a$slab)
  if (!length(ids)) ids <- paste("Study", seq_along(a$y))
  blank <- is.na(ids) | !nzchar(ids)
  ids[blank] <- as.character(which(blank))
  make.unique(ids)
}

.estimate_family <- function(a) identical(a$family, "normal")
.estimate_rows <- function(a, conditional, term = "intercept") {
  if (!.flag(conditional, "conditional")) return(rep(TRUE, nrow(a$draws)))
  if (!a$averaged) .invalid("Conditional estimates require a model-averaged analysis.")
  if (is.logical(term)) {
    if (length(term) != nrow(a$draws) || anyNA(term) || !any(term)) .invalid("No sampled model satisfies this condition.")
    return(term)
  }
  if (identical(term, "intercept") && !term %in% colnames(a$events)) term <- unique(a$design$terms)
  if (identical(term, "tau")) {
    keep <- .heterogeneity_event(a)
    if (!any(keep)) .invalid("No sampled model includes heterogeneity.")
    return(keep)
  }
  if (!all(term %in% colnames(a$events))) .unsupported(paste("Conditional estimates for", term))
  events <- a$events[, term, drop = FALSE]
  if (!is.null(a$component_scale)) {
    ids <- vapply(a$component_scale$roots, function(root) root$id, "")
    for (id in intersect(ids, term)) {
      if (a$priors[[id]]$upper == 0) events[, id] <- FALSE
    }
  }
  keep <- rowSums(events) > 0L
  if (!any(keep)) .invalid("No sampled model satisfies this condition.")
  keep
}

.estimate_probs <- function(probs, allow_repeated = FALSE) {
  if (is.null(probs)) return(numeric())
  if (!is.numeric(probs) || !is.null(dim(probs)) || any(!is.finite(probs) | probs < 0 | probs > 1) ||
      (!allow_repeated && anyDuplicated(probs))) .invalid("Supply distinct, finite probabilities between zero and one.")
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
  if (conditional) title <- paste("Conditional", title)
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
  storage.mode(location) <- "double"
  storage.mode(scale) <- "double"
  out <- .Call(C_rm_mixture_intervals, location, scale, as.double(probs))
  dimnames(out) <- list(colnames(location), if (length(probs)) paste0("PI_", probs))
  if (!is.null(transform)) {
    to <- if (is.null(transform$output_measure)) transform$measure else .normalize_effect_measure(transform$output_measure)
    link <- .normalize_effect_transform(transform$transform)
    if (!identical(transform$measure, to) || link != "IDENTITY") {
      fin <- is.finite(out)
      if (any(fin)) {
        out[fin] <- .effect_transform(out[fin], transform$measure, transform$output_measure, transform$transform)
      }
      if (any(!fin)) {
        if (transform$measure == "COR" && !identical(transform$measure, to)) {
          .invalid("A converted correlation must lie strictly inside (-1, 1).")
        }
        .effect_transform(0, transform$measure, transform$output_measure, transform$transform)
        neg <- out == -Inf
        pos <- out == Inf
        if (link == "EXP") {
          out[neg] <- 0
          out[pos] <- Inf
        } else if (to == "COR") {
          out[neg] <- -1
          out[pos] <- 1
        } else {
          out[neg] <- -Inf
          out[pos] <- Inf
        }
      }
    }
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
  blocks <- a$mv$blocks
  if (!length(blocks)) {
    if (!is.null(a$V) && component %in% c("all", "estimate", "tau", "total")) {
      key <- if (component == "total") "total" else "estimate"
      return(setNames(list(.tau_draws(a)), key))
    }
    if (!component %in% c("tau", "total", "all")) .invalid("Unknown heterogeneity component.")
    return(list(heterogeneity = .tau_draws(a)))
  }
  sd <- .prediction_scales(a)
  if (is.list(sd)) {
    if (component == "total") return(list(total = sqrt(Reduce("+", lapply(sd, function(x) x^2)))))
    parts <- lapply(.scale_groups(a), function(keys) {
      sqrt(Reduce("+", lapply(sd[keys], function(x) x^2)))
    })
  } else {
    if (component == "total") return(list(total = .total_sd(a, sd)))
    shares <- .mv_shares(a, a$draws)
    parts <- lapply(.scale_groups(a), function(keys) {
      sd * sqrt(rowSums(shares[, match(keys, names(blocks)), drop = FALSE]))
    })
  }
  if (component == "all") return(parts)
  if (component == "tau" && length(parts) == 1L) return(parts)
  if (!component %in% names(parts)) component <- .component_key(a$mv, component)
  if (!component %in% names(parts)) .invalid("Unknown heterogeneity component.")
  parts[component]
}

.pooled_scale <- function(a) {
  sd <- .prediction_scales(a)
  if (length(a$mv$blocks)) {
    # Average each coefficient design before taking the quadratic form.
    # Known group covariance multiplies observed rows only.
    shape <- .mv_weights(a, a$draws)
    owner <- .block_owner(a)
    for (j in seq_along(a$mv$blocks)) {
      scale <- rowMeans(.block_sd(sd, j))
      shape[, owner == j] <- shape[, owner == j, drop = FALSE] * scale^2
      plan <- .effect_plan(a, j)
      if (is.null(plan)) next
      q <- colMeans(plan$Z)
      i <- plan$pairs[, 1L]
      k <- plan$pairs[, 2L]
      shape[, owner == j] <- sweep(shape[, owner == j, drop = FALSE], 2L,
                                   q[i] * q[k] * (1 + (i != k)), "*")
    }
    variance <- rowSums(shape)
    if (any(variance < 0)) .numeric_error("Negative variance at the pooled random design.")
    scale <- sqrt(variance)
  } else scale <- rowMeans(sd)
  matrix(scale, ncol = 1L, dimnames = list(NULL, "tau"))
}

.row_scale <- function(a) .new_random_scale(a, NULL, .tau_draws(a))

.mean_variance_anchor <- function(a, j = 1L) {
  if (is.na(j)) return(FALSE)
  plan <- .effect_plan(a, j)
  !is.null(plan) && length(.sd_labels(plan)) > 1L && plan$type %in% c("us", "diag", "hcs", "har")
}

pooled_effect.brma <- function(object, bias_adjusted = TRUE, output_measure = NULL,
                               transform = NULL, probs = c(.025, .5, .975), conditional = FALSE, ...) {
  a <- .analysis(object)
  .postfit_dots(list(...), "pooled_effect.brma()", character(), depth = "marginal", fixed = TRUE)
  mu <- .location(a)
  if (!.flag(bias_adjusted, "bias_adjusted")) mu <- .observed_location(a, mu)
  pooled <- matrix(rowMeans(mu), ncol = 1L, dimnames = list(NULL, "mu"))
  conversion <- if (!is.null(output_measure) || !is.null(transform)) {
    list(measure = a$measure, output_measure = output_measure, transform = transform)
  }
  .estimate_result(a, .est_effect(pooled, a, output_measure, transform),
                   "mu", "location", .effect_title("Pooled Effect Size", a$measure, output_measure, transform),
                   probs, conditional,
                   mixture = list(location = pooled, scale = .pooled_scale(a), transform = conversion))
}

pooled_heterogeneity.brma <- function(object, probs = c(.025, .5, .975), conditional = FALSE,
                                      component = "all", ...) {
  a <- .analysis(object)
  .postfit_dots(list(...), "pooled_heterogeneity.brma()", character(), depth = "marginal", fixed = TRUE)
  scales <- .sd_components(a, component)
  result <- lapply(names(scales), function(id) {
    explicit <- id == "total"
    label <- if (explicit && length(a$mv$blocks) > 1L) "tau_total" else if (!explicit &&
      .mean_variance_anchor(a, match(id, names(a$mv$blocks)))) "tau_common" else "tau"
    values <- if (explicit) .pooled_scale(a) else matrix(rowMeans(scales[[id]]), ncol = 1L)
    event <- if (explicit) "tau" else .block_active(a, .scale_groups(a)[[id]])
    public <- .component_labels(a$mv, id, "id")
    title <- switch(public, heterogeneity = "Pooled Heterogeneity", total = "Total Pooled Heterogeneity",
                    paste0("Pooled Heterogeneity (", public, ")"))
    .estimate_result(a, values, label, public, title, probs, conditional, event)
  })
  names(result) <- .component_labels(a$mv, names(scales), "id")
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
.covariance_frame <- function(a, i, tau, V, weights) {
  k <- length(a$se)
  w <- .case_power(a)
  if (!is.null(a$V)) {
    if (any(w != 1)) .unsupported("Weighted known-covariance diagnostics")
    M <- V
    R <- matrix(0, k, k)
    for (rows in a$mv$partition) {
      block <- .mv_covariance(a, .mv_row_scales(tau, i), weights[i, ], rows)
      M[rows, rows] <- block
      R[rows, rows] <- chol(.precision(block, i))
    }
    return(list(M = M, R = R, V = V))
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
  list(M = M, P = precision, R = chol(precision), V = diag(a$se^2 / w, k), between = between)
}

# D + l l' is the marginal covariance, with D including the diagonal
# random-effect kernel. A matrix tau provides one SD vector per RHS.
.rank_one_solve <- function(plan, tau, rhs) {
  loading <- plan$loading
  if (!is.matrix(rhs) || nrow(rhs) != length(loading) ||
      (is.matrix(tau) && !identical(dim(tau), dim(rhs))) ||
      (!is.matrix(tau) && length(tau) != length(loading))) .invalid("Incompatible shared-error solve.")
  noise <- plan$diagonal + plan$kernel * tau^2
  if (any(!is.finite(noise) | noise <= 0)) .precision_unavailable(seq_len(ncol(rhs)), 0)
  bound <- max(noise) + sum(loading^2)
  if (min(noise) <= 2e-10 * bound) {
    # The simple eigenvalue bound can be conservative. Check the actual
    # condition of those columns, retaining the identical covariance.
    check <- if (is.matrix(noise)) which(colSums(noise <= 2e-10 * bound) > 0) else 1L
    for (j in check) {
      d <- if (is.matrix(noise)) noise[, j] else noise
      .precision(diag(d, length(d)) + tcrossprod(loading), j)
    }
  }
  scaled <- loading / noise
  denominator <- if (is.matrix(noise)) 1 + colSums(loading * scaled) else 1 + sum(loading * scaled)
  center <- colSums(scaled * rhs) / denominator
  (rhs - tcrossprod(loading, center)) / noise
}

# Condition on each connected covariance block. For a paired design, solve
# all posterior systems together and guard their reciprocal condition numbers.
.mv_block_score <- function(a, delta, tau, weights, rows) {
  k <- length(rows)
  n <- nrow(delta)
  residual <- delta[, rows, drop = FALSE]
  if (k <= 2L) {
    entry <- function(i, j) {
      x <- rows[i]
      y <- rows[j]
      g <- vapply(a$mv$kernel, function(kernel) kernel[x, y], numeric(1L))
      if (!is.list(tau)) return(a$V[x, y] + tau[, x] * tau[, y] * drop(weights %*% g))
      value <- a$V[x, y]
      owner <- .block_owner(a)
      for (m in seq_along(g)) {
        sd <- tau[[owner[m]]]
        value <- value + weights[, m] * g[m] * sd[, x] * sd[, y]
      }
      value
    }
    v <- entry(1L, 1L)
    if (k == 1L) {
      if (any(v <= 0)) .precision_unavailable(which(v <= 0), 0)
      return(residual / v)
    }
    u <- entry(2L, 2L)
    b <- entry(2L, 1L)
    det <- u * v - b^2
    rc <- det / (pmax(u, v) + abs(b))^2
    bad <- which(!is.finite(rc) | rc <= 2e-10)
    if (length(bad)) .precision_unavailable(bad, rc[bad])
    return(cbind((u * residual[, 1L] - b * residual[, 2L]) / det,
                 (v * residual[, 2L] - b * residual[, 1L]) / det))
  }
  storage.mode(residual) <- "double"
  storage.mode(weights) <- "double"
  owner <- if (is.list(tau)) as.integer(.block_owner(a)) else NULL
  res_cpp <- .Call(
    C_rm_mv_block_score,
    residual, a$V, a$mv$kernel, weights, tau, owner, as.integer(rows)
  )
  if (is.list(res_cpp) && identical(res_cpp$error, "precision")) {
    .precision_unavailable(res_cpp$draw, res_cpp$value)
  }
  res_cpp
}

.mv_random_shifts <- function(a, delta, tau) {
  blocks <- a$mv$blocks
  plan <- a$mv$rank_one
  if (!is.null(plan)) {
    tau <- .block_sd(tau, 1L)
    score <- .rank_one_solve(plan, t(tau), t(delta))
    shift <- t((plan$kernel * t(tau)^2) * score)
    return(stats::setNames(list(shift), names(blocks)))
  }
  out <- lapply(blocks, function(block) matrix(0, nrow(delta), ncol(delta)))
  weights <- .mv_weights(a, a$draws)
  owner <- .block_owner(a)
  for (rows in a$mv$partition) {
    score <- .mv_block_score(a, delta, tau, weights, rows)
    for (j in seq_along(a$mv$kernel)) {
      index <- owner[j]
      shape <- a$mv$kernel[[j]][rows, rows, drop = FALSE]
      sd <- .block_sd(tau, index)[, rows, drop = FALSE]
      shift <- sd * weights[, j] * ((sd * score) %*% shape)
      out[[index]][, rows] <- out[[index]][, rows, drop = FALSE] + shift
    }
  }
  out
}

.blup_draws <- function(a, bias_adjusted = FALSE, component = "all") {
  mu <- .location(a)
  observed <- .observed_location(a, mu)
  base <- if (.flag(bias_adjusted, "bias_adjusted")) mu else observed
  if (component == "fixed") return(base)
  if (!is.null(a$selection)) {
    if (component == "all") return(.fitted_selection(a, bias_adjusted)$mean)
    if (component == "cluster") return(.selection_cluster(a, bias_adjusted)$mean)
  }
  if (component == "cluster" && is.null(a$cluster)) .unsupported("Cluster BLUPs without a cluster")
  if (!.estimate_family(a)) {
    if (component == "cluster") return(.cluster_location(a, a$draws, base, .tau_draws(a)))
    return(.true_draws(a, bias_adjusted = bias_adjusted))
  }
  delta <- sweep(-observed, 2L, a$y, "+")
  tau <- .prediction_scales(a)
  if (is.null(a$V) || .selected(a)) {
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
  if (!length(a$mv$blocks)) return(base)
  base + Reduce("+", .mv_random_shifts(a, delta, tau))
}

fitted.brma <- function(object, unit = "estimate", conditioning_depth = "marginal",
                        component = "location", bias_adjusted = FALSE, output_measure = NULL,
                        transform = NULL, conditional = FALSE, ...) {
  a <- .analysis(object)
  dots <- .postfit_dots(list(...), "fitted()", "quiet")
  if (.postfit_choice(unit, c("estimate", "cluster"), "unit") != "estimate") .unsupported("Cluster-level fitted summaries")
  if (!is.null(dots$quiet)) .flag(dots$quiet, "quiet")
  .flag(bias_adjusted, "bias_adjusted")
  conditioning_depth <- .postfit_choice(conditioning_depth, c("marginal", "cluster", "estimate"), "conditioning_depth")
  if (conditioning_depth == "cluster" && (!a$multilevel || !is.null(a$mv))) {
    .invalid("Cluster depth requires a model fitted with cluster.")
  }
  component <- if (is.null(component)) "location" else
    .postfit_choice(component, c("location", "mods", "scale", "all"), "component")
  if (identical(component, "scale") && (!is.null(output_measure) || !is.null(transform))) {
    .invalid("Effect transformations are not available for a heterogeneity scale.")
  }
  if (component == "mods") component <- "location"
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
  if (component != "location") {
    if (length(a$mv$blocks)) {
      components <- .scale_predictions(a, NULL, c(.025, .975), conditional)
      out$scale <- lapply(components, function(x) stats::setNames(colMeans(x), .study_names(a)))
    } else out$scale <- average(.row_scale(a), "tau")
  }
  if (component == "all") out else out[[1L]]
}

blup.brma <- function(object, bias_adjusted = FALSE, output_measure = NULL, transform = NULL,
                      probs = c(.025, .5, .975), ...) {
  a <- .analysis(object)
  dots <- .postfit_dots(list(...), "blup()", "conditional", depth = "estimate", fixed = TRUE)
  values <- .est_effect(.blup_draws(a, bias_adjusted), a, output_measure, transform)
  .estimate_result(a, values, paste0("theta[", seq_along(a$se), "]"), "location",
                   .effect_title("True Effects (BLUP Means)", a$measure, output_measure, transform),
                   probs, if ("conditional" %in% names(dots)) dots$conditional else FALSE)
}

true_effects.brma <- function(object, bias_adjusted = FALSE, output_measure = NULL, transform = NULL,
                              probs = c(.025, .5, .975), ...) {
  blup(object, bias_adjusted = bias_adjusted, output_measure = output_measure,
       transform = transform, probs = probs, ...)
}

.require_expansion <- function() {
  stop(errorCondition("A grouping level has several contributions. Use expand = TRUE.",
                      class = c("RoBMA_ranef_expand_required", "RoBMA_unsupported_request"), call = NULL))
}

.group_output <- function(a, group, expand, block = NULL) {
  plan <- if (!is.null(block)) .effect_plan(a, block)
  scale <- if (is.null(a$component_scale)) a$scale else {
    a$component_scale$roots[[a$component_scale$block_root[block]]]$design
  }
  labels <- as.character(group)
  if (!is.null(block)) {
    columns <- a$mv$prediction_groups[[block]]$columns
    if (length(columns) > 1L && all(columns %in% names(a$raw_data))) {
      labels <- do.call(paste, c(unname(as.list(a$raw_data[columns])), sep = ":"))
    }
  }
  if (expand) {
    labels <- if (is.null(a$cluster)) .study_names(a) else paste(labels, .study_names(a), sep = "|")
    return(list(rows = seq_along(group), labels = labels))
  }
  group_id <- as.integer(group)
  if (!is.null(plan)) {
    Z <- plan$Z
    if (ncol(Z) > 1L && all(Z %in% c(0, 1)) && all(rowSums(Z) == 1)) {
      id <- max.col(Z, ties.method = "first")
      cells <- (group_id - 1L) * ncol(Z) + id
      group_id <- match(cells, unique(cells))
      descriptor <- a$mv$prediction_groups[[block]]
      coefficient <- if (length(descriptor$axis)) {
        variable <- paste(descriptor$axis, collapse = "_")
        paste0(variable, if (plan$type == "car") "_" else "", descriptor$levels[id])
      } else plan$labels[id]
      labels <- paste(coefficient, labels, sep = " | ")
    }
  }
  rows <- match(sort(unique(group_id)), group_id)
  reference <- rows[match(group_id, group_id[rows])]
  for (X in list(plan$Z, scale$matrix)) {
    if (!is.null(X) && any(X != X[reference, , drop = FALSE])) .require_expansion()
  }
  list(rows = rows, labels = labels[rows])
}

ranef.brma <- function(object, bias_adjusted = FALSE, probs = c(.025, .5, .975),
                       component = "all", simplify = TRUE, expand = TRUE, ...) {
  a <- .analysis(object)
  dots <- .postfit_dots(list(...), "ranef()", "conditional")
  conditional <- if ("conditional" %in% names(dots)) dots$conditional else FALSE
  if (missing(expand)) expand <- !length(a$mv$blocks)
  .flag(expand, "expand")
  .flag(simplify, "simplify")
  .flag(bias_adjusted, "bias_adjusted")
  if (!is.character(component) || length(component) != 1L || is.na(component)) {
    .invalid("Select a single random-effect component.")
  }
  component_draws <- function(x, prefix, labels = .study_names(a), key = NULL) {
    component <- if (is.null(key)) "random" else paste0("random/", key)
    title <- if (is.null(key)) "Random Effects" else if (is.null(a$mv)) {
      if (key == "cluster") "Cluster-Level Random Effects" else "Estimate-Level Random Effects"
    } else paste0("Random Effects (", key, ")")
    .estimate_result(a, x, paste0(prefix, "[", labels, "]"), component, title, probs, conditional)
  }
  if (length(a$mv$blocks)) {
    keys <- names(a$mv$blocks)
    component <- .component_key(a$mv, component)
    if (!component %in% c("all", "total", keys)) .invalid("Unknown random-effect component.")
    if (!expand && component == "total" && length(keys) > 1L) .require_expansion()
    residual <- sweep(-.observed_location(a, .location(a)), 2L, a$y, "+")
    if (!is.null(a$selection)) {
      shifts <- .fitted_selection(a, bias_adjusted, decompose = TRUE)
    } else if (.selected(a)) {
      fixed <- .blup_draws(a, bias_adjusted, "fixed")
      total <- .blup_draws(a, bias_adjusted) - fixed
      shifts <- setNames(list(total), keys[1L])
      if (length(keys) > 1L) {
        between <- .blup_draws(a, bias_adjusted, "cluster") - fixed
        shifts <- setNames(vector("list", 2L), keys)
        shifts[[a$mv$between]] <- between
        shifts[[3L - a$mv$between]] <- total - between
      }
    } else shifts <- .mv_random_shifts(a, residual, .prediction_scales(a))
    if (component == "total") {
      if (expand) return(component_draws(Reduce("+", shifts), "u"))
      index <- .group_output(a, a$mv$terms[[1L]], FALSE, 1L)
      return(component_draws(shifts[[1L]][, index$rows, drop = FALSE], "u", index$labels))
    }
    if (component != "all") keys <- component
    parts <- lapply(keys, function(key) {
      index <- .group_output(a, a$mv$terms[[key]], expand, match(key, names(a$mv$terms)))
      id <- .component_labels(a$mv, key, "id")
      component_draws(shifts[[key]][, index$rows, drop = FALSE], paste0("u_", id), index$labels, id)
    })
    names(parts) <- .component_labels(a$mv, keys, "id")
    if (component != "all") return(parts[[1L]])
  } else {
    fixed <- .blup_draws(a, bias_adjusted, "fixed")
    total <- .blup_draws(a, bias_adjusted) - fixed
    if (component == "total") {
      if (!expand && !is.null(a$cluster)) .require_expansion()
      return(component_draws(total, "u"))
    }
    if (is.null(a$cluster)) {
      parts <- list(estimate = component_draws(total, "u"))
    } else {
      between <- .blup_draws(a, bias_adjusted, "cluster") - fixed
      if (component == "estimate") return(component_draws(total - between, "u_estimate", key = "estimate"))
      labels <- if (is.null(a$cluster_label)) a$cluster else a$cluster_label
      index <- .group_output(a, factor(labels, levels = unique(labels)), expand)
      parts <- list(cluster = component_draws(between[, index$rows, drop = FALSE], "u_cluster", index$labels, "cluster"),
                    estimate = component_draws(total - between, "u_estimate", key = "estimate"))
    }
  }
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
      column <- a$bias$sign * (!a$bias$exempt) * (if (id == "PET") a$se else a$se^2)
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

# Covariance entries are indexed by (i,j), including diagonal entries
# exactly once. Bilinear forms recover the original basis after centering.
.covariance_product <- function(weights, pairs, left, right = left) {
  i <- pairs[, 1L]
  j <- pairs[, 2L]
  coefficient <- left[i] * right[j] + (i != j) * left[j] * right[i]
  drop(weights %*% coefficient)
}

.random_measures <- function(a, tau, standardized = FALSE, all_coordinates = FALSE, block = 1L) {
  plan <- .effect_plan(a, block)
  draws <- if (is.null(a$mv$components)) a$draws else .mv_block_draws(a, a$draws, block)
  law <- BayesTools::bt_covariance_at(plan, draws)
  heterogeneous <- .mean_variance_anchor(a, block)
  common <- rowMeans(tau^2)
  result <- if (heterogeneous) {
    list(tau_common = sqrt(common), tau2_common = common)
  } else list(tau = sqrt(common), tau2 = common)
  p <- length(plan$labels)
  basis <- if (standardized || is.null(plan$design)) diag(p) else .random_basis(plan$design)
  if (nrow(basis) > p && all_coordinates) {
    derived <- .covariance_product(law$weights, plan$pairs, basis[p + 1L, ])
    if (any(derived < 0)) .numeric_error("Negative variance of a derived random intercept.")
    result[["tau(intercept)"]] <- sqrt(common * derived)
    result[["tau2(intercept)"]] <- common * derived
  }
  indicator <- all(plan$Z %in% c(0, 1)) && all(rowSums(plan$Z) == 1)
  label <- function(name, j) paste0(name, "(", .sd_labels(plan)[j], ")")
  marginal <- matrix(0, nrow(tau), p)
  for (j in seq_len(p)) {
    variance <- .covariance_product(law$weights, plan$pairs, basis[j, ])
    if (any(variance < 0)) .numeric_error("Negative random coefficient variance on the original scale.")
    marginal[, j] <- sqrt(variance)
  }
  exchangeable <- plan$type == "id" && length(unique(plan$design$terms)) == 1L &&
    any(plan$design$contrast %in% c("meandif", "orthonormal"))
  if (exchangeable) {
    # Rotations of this subspace represent the same SD parameter.
    key <- unique(plan$design$terms)
    result[[paste0("tau(", key, ")")]] <- sqrt(common)
    result[[paste0("tau2(", key, ")")]] <- common
    return(result)
  }
  # Project the coefficient covariance onto one reported SD per
  # exchangeable unit. A change of continuous predictor units must
  # preserve that common scale across the whole subspace.
  columns <- .sd_columns(plan)
  for (unit in plan$units) {
    values <- marginal[,unit$columns,drop=FALSE]
    if (any(abs(values - values[,1L]) > 1e-8 * pmax(1,abs(values)))) {
      .unsupported("A change of basis giving distinct SDs to one exchangeable factor")
    }
  }
  if (heterogeneous || all_coordinates || length(plan$units)) {
    variances <- lapply(columns, function(j) {
      rows <- if (indicator) which(plan$Z[, j] == 1) else seq_len(ncol(tau))
      if (!length(rows)) .unsupported("A random coefficient with no observed design rows")
      rowMeans(tau[, rows, drop = FALSE]^2) * marginal[, j]^2
    })
    for (j in seq_along(columns)) result[[label("tau", j)]] <- sqrt(variances[[j]])
    for (j in seq_along(columns)) result[[label("tau2", j)]] <- variances[[j]]
  }
  defined <- if (is.null(plan$cor_id) || !is.null(a$mv$components) || !is.null(a$component_scale)) {
    common > 0
  } else .correlation_defined(a, plan$cor_id)
  if (length(plan$units)) {
    correlations <- .exchangeable_pairs(plan)
    for (field in names(correlations)) {
      rho <- .unit_correlation(plan, law$weights, basis, correlations[[field]])
      rho[!defined] <- NA_real_
      result[[field]] <- rho
    }
  } else if (!is.null(plan$cor_id) && plan$type != "us") {
    rho <- draws[, plan$cor_id]
    rho[!defined] <- NA_real_
    result[[plan$cor_label]] <- rho
  } else if (plan$type == "us" && p > 1L) {
    for (i in 2:p) for (j in seq_len(i - 1L)) {
      covariance <- .covariance_product(law$weights, plan$pairs, basis[i, ], basis[j, ])
      rho <- covariance / (marginal[, i] * marginal[, j])
      rho[!defined | marginal[, i] == 0 | marginal[, j] == 0] <- NA_real_
      result[[paste0("rho(", plan$labels[j], ",", plan$labels[i], ")")]] <- rho
    }
  }
  if (!all_coordinates && length(plan$units)) {
    if (length(plan$axis_ids)) {
      # Independent SDs define no allocation. Report the RMS for this
      # block and only its invariant correlations in this summary.
      result <- c(list(tau=sqrt(common), tau2=common), result[.exchangeable_labels(plan)])
      return(result)
    }
    if (!heterogeneous) return(result[c("tau","tau2")])
  }
  if (heterogeneous && (indicator || all_coordinates)) {
    for (j in seq_along(columns)) result[[label("tau_mult", j)]] <- law$sd[,columns[j]]
    for (j in seq_along(columns)) result[[label("tau2_mult", j)]] <- law$sd[,columns[j]]^2
  }
  if (heterogeneous && (!indicator || all_coordinates)) {
    for (j in seq_along(columns)) {
      share <- law$sd[,columns[j]]^2 / plan$variance_multiplier
      share[common == 0] <- NA_real_
      result[[label("tau2_prop", j)]] <- share
    }
  }
  result
}

.block_variances <- function(a, tau) {
  if (is.list(tau)) return(do.call(cbind, lapply(tau, function(x) rowMeans(x^2))))
  .mv_shares(a, a$draws) * rowMeans(tau^2)
}

.allocation_measures <- function(a, variances, keys = names(a$mv$blocks)) {
  tau2 <- rowSums(variances)
  result <- list(tau_total = sqrt(tau2), tau2_total = tau2)
  shares <- variances / tau2
  for (j in seq_along(keys)) {
    share <- shares[, j]
    share[tau2 == 0] <- NA_real_
    result[[paste0("tau2_prop(", keys[j], ")")]] <- share
  }
  result
}

# One sample matrix exposes the coordinate names used by influence,
# plotting and posterior views. Undefined shares and correlations remain
# missing in the original rows. The caller chooses its conditioning event.
.random_quantities <- function(a, standardized = FALSE, public = FALSE) {
  tau <- .prediction_scales(a)
  keys <- names(a$mv$blocks)
  if (public) keys <- .component_labels(a$mv, keys)
  if (!is.null(a$mv$structure)) {
    result <- .random_measures(a, .block_sd(tau, 1L), standardized, all_coordinates = TRUE)
  } else if (length(keys) > 1L) {
    variances <- .block_variances(a, tau)
    result <- .allocation_measures(a, variances, keys)
    shares <- if (!is.list(tau)) .mv_shares(a, a$draws)
    for (j in seq_along(keys)) {
      variance <- variances[, j]
      result[[paste0("tau(", keys[j], ")")]] <- sqrt(variance)
      result[[paste0("tau2(", keys[j], ")")]] <- variance
      if (!is.null(.effect_plan(a, j))) {
        sd <- if (is.list(tau)) tau[[j]] else tau * sqrt(shares[, j])
        block <- .random_measures(a, sd, standardized, all_coordinates = TRUE, block = j)
        names(block) <- paste0(keys[j], ": ", names(block))
        result <- c(result, block)
      }
    }
    if (.is_auto_nested_multiform(a)) {
      owners <- a$mv$component_plan$owners
      top_labels <- a$mv$component_names
      if (length(top_labels) == max(owners)) {
        form_var <- do.call(cbind, lapply(seq_along(top_labels), function(f) {
          rowSums(variances[, owners == f, drop = FALSE])
        }))
        alloc_top <- .allocation_measures(a, form_var, top_labels)
        for (f in seq_along(top_labels)) {
          sub_idx <- which(owners == f)
          if (length(sub_idx) <= 1L) next
          lbl <- top_labels[f]
          if (!lbl %in% keys) {
            result[[paste0("tau2_prop(", lbl, ")")]] <- alloc_top[[paste0("tau2_prop(", lbl, ")")]]
            result[[paste0("tau(", lbl, ")")]] <- sqrt(form_var[, f])
            result[[paste0("tau2(", lbl, ")")]] <- form_var[, f]
          }
          sub_keys <- names(a$mv$blocks)[sub_idx]
          sub_alloc <- .allocation_measures(a, variances[, sub_idx, drop = FALSE], sub_keys)
          names(sub_alloc) <- paste0(lbl, ": ", names(sub_alloc))
          result <- c(result, sub_alloc)
        }
      }
    }
  } else {
    common <- rowMeans(.block_sd(tau, 1L)^2)
    result <- list(tau = sqrt(common), tau2 = common)
    if (!is.null(a$cluster) && is.null(a$mv)) {
      rho <- a$draws[, "rho"]
      result[["tau(within)"]] <- sqrt(common * (1 - rho))
      result[["tau(between)"]] <- sqrt(common * rho)
      result$rho <- rho
    }
  }
  do.call(cbind, result)
}

summary_heterogeneity.brma <- function(object, probs = c(.025, .5, .975), component = "all", ...) {
  a <- .analysis(object)
  .no_dots(...)
  probs <- .estimate_probs(probs, allow_repeated=TRUE)
  scales <- .sd_components(a, component)
  if (!is.null(a$V)) {
    result <- lapply(names(scales), function(id) {
      j <- match(id, names(a$mv$blocks))
      public <- .component_labels(a$mv, id, "id")
      if (id != "total" && !is.na(j) && !is.null(.effect_plan(a, j))) {
        return(.heterogeneity_table(.random_measures(a, scales[[id]], block = j), probs, public))
      }
      projected <- !is.null(a$mv$structure) || any(!vapply(a$mv$components, is.null, logical(1)))
      variance <- if (id == "total" && projected) .row_scale(a)^2 else scales[[id]]^2
      tau2 <- rowMeans(variance)
      measures <- if (id == "total" && length(a$mv$blocks) > 1L) {
        list(tau_total = sqrt(tau2), tau2_total = tau2)
      } else list(tau = sqrt(tau2), tau2 = tau2)
      # A total for one structured block retains its identifiable
      # correlations. A sum of independent components has no single rho.
      if (id == "total" && length(a$mv$blocks) == 1L && !is.null(a$mv$structure)) {
        block <- .random_measures(a, scales[[id]])
        measures <- c(measures, block[startsWith(names(block), "rho")])
      }
      .heterogeneity_table(measures, probs, public)
    })
    names(result) <- .component_labels(a$mv, names(scales), "id")
    if (length(result) == 1L) return(result[[1L]])
    labels <- .component_labels(a$mv, names(a$mv$blocks))
    allocation <- .allocation_measures(a, .block_variances(a, .prediction_scales(a)), labels)
    name <- if (!a$mv$independent && length(a$mv$prediction_groups[[1L]]$columns) > 1L) {
      paste(a$mv$prediction_groups[[1L]]$columns, collapse = "/")
    } else paste(names(result), collapse = "+")
    result <- c(setNames(list(.heterogeneity_table(allocation, probs, name)), name), result)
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
    x <- x[!is.na(x)]
    values <- c(Mean = if (length(x)) mean(x) else NA_real_,
                SD = if (length(x)) stats::sd(x) else NA_real_)
    if (length(probs)) values <- c(values, stats::setNames(stats::quantile(x, probs, names = FALSE),
                                                          as.character(probs)))
    values
  }))
  estimates <- as.data.frame(result, optional = TRUE)
  attr(estimates, "intervals") <- as.character(probs)
  undefined <- vapply(measures, function(x) sum(is.na(x)), integer(1L))
  if (any(undefined > 0L)) {
    ids <- names(undefined)[undefined > 0L]
    attr(estimates, "footnotes") <- stats::setNames(paste(
      ids, "omits", undefined[ids], "draws with zero variance."), ids)
  }
  structure(list(estimates = estimates, component = component),
            class = "summary_heterogeneity.brma")
}

print.summary_heterogeneity.brma <- function(x, digits = 3L, ...) {
  digits <- .validate_digits(digits)
  dots <- .check_print_dots(list(...), summary_args = c("probs", "component"), extra_display = "scientific")
  na_str <- if (is.null(dots$na.print)) "-" else dots$na.print
  hdr <- if (!is.null(x$component) && !identical(x$component, "heterogeneity")) {
    paste0("Heterogeneity Estimates (", x$component, ")")
  } else {
    "Heterogeneity Estimates"
  }
  cat("\n", hdr, "\n", sep = "")
  display <- .format_robma_table(x$estimates, digits = digits, rename = FALSE, na = na_str)
  .print_formatted_table(display, default_row_names = TRUE, dots = dots)
  notes <- attr(x$estimates, "footnotes", exact = TRUE)
  if (length(notes)) cat(notes, sep = "\n")
  invisible(x)
}

print.summary_heterogeneity.brma_list <- function(x, digits = 3L, ...) {
  digits <- .validate_digits(digits)
  for (id in names(x)) {
    item <- x[[id]]
    if (is.null(item$component) || identical(item$component, "heterogeneity")) item$component <- id
    print(item, digits = digits, ...)
  }
  invisible(x)
}

as.data.frame.summary_heterogeneity.brma <- function(x, row.names = NULL, optional = FALSE,
                                                      stringsAsFactors = FALSE, ...) {
  .postfit_dots(list(...), "as.data.frame.summary_heterogeneity.brma()", character())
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
  format <- match.arg(format)
  if (format == "list" && !is.null(row.names)) .invalid("Row names require a single data frame.")
  tables <- lapply(names(x), function(id) {
    tab <- as.data.frame(x[[id]], optional = optional, stringsAsFactors = stringsAsFactors)
    tab$component <- id
    tab
  })
  names(tables) <- names(x)
  if (format == "list") return(tables)
  .stack_diagnostic_frames(tables, row.names)
}

.heterogeneity_event <- function(a) {
  if (!is.null(a$component_scale)) {
    ids <- vapply(a$component_scale$roots, function(root) root$id, "")
    active <- ids[vapply(ids, function(id) a$priors[[id]]$upper > 0, logical(1L))]
    return(rowSums(a$events[, active, drop = FALSE]) > 0)
  }
  if (length(a$mv$switches)) return(.block_active(a,names(a$mv$blocks)))
  if (a$priors$tau$distribution == "point" && a$priors$tau$lower == 0 && is.null(a$nulls$tau)) {
    return(rep(FALSE, nrow(a$draws)))
  }
  a$events[, "tau"]
}

# For an incomplete interaction hierarchy the full original-scale model
# requires extra lower-order terms. Retain the coefficients of the declared
# monomials by expanding each product directly. No missing row is treated as
# an intercept, and fitted predictions always use the full training design.
.random_basis <- function(design) {
  tryCatch(bt_basis(design), BayesTools_design_basis_unavailable = function(e) {
    columns <- design$columns
    n <- nrow(columns)
    result <- matrix(1, n, n)
    for (v in design$variables) {
      ranks <- columns[, v]
      if (!v %in% names(design$center)) {
        result <- result * outer(ranks, ranks, "==")
      } else {
        H <- rbind(c(1, -design$center[[v]] / design$scale[[v]]), c(0, 1 / design$scale[[v]]))
        result <- result * H[ranks + 1L, ranks + 1L, drop = FALSE]
      }
    }
    result
  })
}
