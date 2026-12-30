# Jeffreys priors of the effect and of the heterogeneity, given the other
# parameters. A normal model has the flat prior of its coefficients. The one of
# the heterogeneity SD follows from the marginal model y ~ N(X b, V + tau^2 S):
#   sqrt(tr[(M^-1 tau^2 S)^2]) / tau, M = V + tau^2 S.
# The declared law holds 1 / tau. The factor h, scaled to approach one for a
# large tau, is in the JAGS distribution and in .jeffreys_factor().

.improper_law <- function(law) {
  if (inherits(law, "bt_mixture")) return(any(vapply(law$laws, .improper_law, NA)))
  inherits(law, "bt_law") && isTRUE(law$distribution %in% c("flat", "reciprocal", "gammashape"))
}

.jeffreys_tau <- function(a) .improper_law(a$priors[["tau"]])

.improper_prior <- function(message) {
  stop(errorCondition(message, class = c("RoBMA_improper_prior", "RoBMA_input_error", "RoBMA_error"), call = NULL))
}

# The values with a positive prior probability
.atoms <- function(law) {
  if (inherits(law, "bt_mixture")) return(unlist(lapply(law$laws, .atoms)))
  if (inherits(law, "bt_law") && identical(law$distribution, "point")) law$lower
}

.law_limits <- function(law) {
  if (inherits(law, "bt_mixture")) unlist(lapply(law$laws, .law_limits)) else c(law$lower, law$upper)
}

# The order below which the absolute moments of a law are finite
.tail_index <- function(law) {
  if (is.null(law) || inherits(law, "structured_law")) Inf else BayesTools::bt_tail_index(law)
}

# Is a prior normal or bounded, in all of its components?
.light_tails <- function(law) {
  if (is.null(law)) return(TRUE)
  if (inherits(law, "bt_mixture")) return(all(vapply(law$laws, .light_tails, NA)))
  if (inherits(law, "structured_law")) {
    if (identical(law$distribution, "regularized")) return(law$family == "ridge" && is.numeric(law$scale))
    parts <- Filter(function(part) inherits(part, "bt_law"), unclass(law))
    return(identical(law$distribution, "ordered") && all(vapply(parts, .light_tails, NA)))
  }
  law$distribution %in% c("point", "normal") || (is.finite(law$lower) && is.finite(law$upper))
}

# Refuse improper priors that are not the Jeffreys prior of the parameter in
# this model or that can give an improper posterior. The conditions are simple
# and sufficient: they also refuse some unusual models with a proper posterior.
.check_improper <- function(spec) {
  improper <- names(Filter(.improper_law, c(spec$priors, spec$nulls)))
  branches <- if (is.null(spec$bias)) list() else spec$bias$branches
  if (any(vapply(branches, function(b) .improper_law(b$law) || .improper_law(b$weights$prior), NA))) {
    .improper_prior("Publication bias parameters need proper priors.")
  }
  if (!length(improper)) return(invisible(NULL))
  kind <- function(id) spec$priors[[id]]$distribution
  effects <- intersect(improper, spec$design$ids)
  other <- setdiff(improper, c(effects, "tau"))
  if (length(other)) {
    .improper_prior(paste0("prior_jeffreys() is available for the effect, the moderators and the heterogeneity. Use a proper prior for '", other[1L], "'."))
  }
  if (any(improper %in% names(spec$nulls))) {
    .improper_prior("A parameter that can be excluded needs a proper prior, because its Bayes factor depends on the constant of an improper one. Remove its null prior or use a proper prior.")
  }
  if (spec$family != "normal") {
    .improper_prior("The Jeffreys priors of binomial and Poisson models are not available. Use proper priors.")
  }
  if (!all(vapply(effects, kind, "") == "flat")) .improper_prior("Use prior_jeffreys(\"location\") for the effect and the moderators.")
  if (any(vapply(effects, function(id) !is.null(attr(spec$priors[[id]], "multiply_by", exact = TRUE)), NA))) {
    .improper_prior("prior_jeffreys() does not support 'multiply_by'.")
  }
  # An unbounded publication weight, or a weight of zero for one side, can
  # explain the estimates for any size of the effect or the heterogeneity.
  for (branch in branches[vapply(branches, function(b) b$kind == "selection", NA)]) {
    w <- branch$weights
    if (identical(w$type, "independent") || (identical(w$type, "fixed") && branch$side == "one-sided" && any(w$omega == 0))) {
      .improper_prior("With prior_jeffreys(), publication weights need wf_cumulative() or positive values in wf_fixed(), because the posterior can be improper otherwise.")
    }
  }
  X <- spec$design$matrix[, effects, drop = FALSE]
  moderated <- any(apply(X, 2L, function(z) diff(range(z)) > 0))
  slopes <- spec$scale$ids[-1L]
  light <- all(vapply(c(spec$priors[names(spec$priors) %in% slopes], spec$nulls[names(spec$nulls) %in% slopes]), .light_tails, NA))
  if (!light && ((moderated && "tau" %in% improper) || (length(effects) && !is.null(spec$weights)))) {
    .improper_prior("With prior_jeffreys(), the slopes of the scale need normal or bounded priors, because the posterior can be improper otherwise.")
  }
  if (!is.null(spec$weights)) {
    scales <- c(spec$priors[names(spec$priors) %in% spec$group], spec$nulls[names(spec$nulls) %in% spec$group])
    if (sum(spec$weights) <= length(effects) - min(Inf, vapply(scales, .tail_index, 0))) {
      .improper_prior("The posterior can be improper, because the likelihood weights are too small for the number of flat effects and the prior of the heterogeneity. Use proper priors of the effects.")
    }
  }
  if (isTRUE(spec$mv$singular)) .improper_prior("prior_jeffreys() needs a nonsingular sampling covariance.")
  if (!"tau" %in% improper) return(invisible(NULL))
  if (kind("tau") != "reciprocal") .improper_prior("Use prior_jeffreys(\"scale\") for the heterogeneity.")
  if (!is.null(spec$weights)) .improper_prior("The Jeffreys prior of the heterogeneity is not defined with likelihood weights. Use a proper prior.")
  if (!is.null(spec$component_scale) || !is.null(spec$mv$shared_sd)) {
    .improper_prior("The Jeffreys prior is available for one total heterogeneity, not for separate SDs of random effects. Use proper priors.")
  }
  if (length(spec$mv$switches) || length(spec$mv$component_plan$gates)) {
    .improper_prior("The Jeffreys prior of the heterogeneity is not available if random effects can be excluded. Use a proper prior.")
  }
  mixed <- function(id) {
    (!is.null(spec$nulls[[id]]) || inherits(spec$priors[[id]], "bt_mixture")) && any(c(.atoms(spec$priors[[id]]), .atoms(spec$nulls[[id]])) != 0)
  }
  if (length(effects) && any(vapply(slopes, mixed, NA))) {
    .improper_prior("With prior_jeffreys(), a slope of the scale cannot combine a fixed value other than zero with another prior, because the posterior can be improper otherwise.")
  }
  if (!.informs_tau(spec, .fixed_slopes(spec))) {
    .improper_prior("The posterior can be improper, because the estimates do not inform the heterogeneity with flat priors of the effects. Use proper priors.")
  }
  invisible(NULL)
}

# The slopes of the scale at zero, unless they are fixed
.fixed_slopes <- function(spec) {
  vapply(spec$scale$ids[-1L], function(id) if (identical(spec$priors[[id]]$distribution, "point")) spec$priors[[id]]$lower else 0, 0)
}

# Does the likelihood decrease in tau after integrating the flat effects, with
# these slopes of the scale and all shares that have a prior probability? If it
# does, it also does with almost all other slopes.
.informs_tau <- function(spec, slopes) {
  effects <- names(Filter(.improper_law, spec$priors[spec$design$ids]))
  Q <- if (length(effects)) qr.Q(qr(spec$design$matrix[, effects, drop = FALSE])) else matrix(0, length(spec$y), 0L)
  all(vapply(.jeffreys_shares(spec), function(share) {
    loadings <- .jeffreys_loadings(spec, share, slopes)
    max(abs(loadings - Q %*% crossprod(Q, loadings))) >= 1e-8
  }, NA))
}

# The shares of the clusters with different spaces of the random effects: one
# inside the range, and 0 and 1 if they have a prior probability
.jeffreys_shares <- function(spec) {
  laws <- Filter(Negate(is.null), list(spec$priors[["rho"]], spec$nulls[["rho"]]))
  if (!length(laws)) return(.5)
  ends <- lapply(laws, function(law) intersect(.atoms(law), c(0, 1)))
  inside <- vapply(laws, function(law) !identical(law$distribution, "point") || !law$lower %in% c(0, 1), NA)
  unique(c(if (any(inside)) .5, unlist(ends)))
}

# Columns that span the random effects at this share and these slopes
.jeffreys_loadings <- function(spec, share, slopes = numeric()) {
  n <- length(spec$y)
  loadings <- if (!is.null(spec$V)) {
    kernel <- spec$mv$kernel
    if (length(kernel) == 2L && !is.null(spec$priors[["rho"]])) kernel <- kernel[c(share < 1, share > 0)]
    kernel <- Filter(function(K) any(K != 0), kernel)
    do.call(cbind, lapply(kernel, function(K) K / max(abs(K))))
  } else if (share == 1) outer(spec$cluster, unique(spec$cluster), "==") * 1 else diag(n)
  if (!length(slopes)) return(loadings)
  size <- drop(spec$scale$matrix[, -1L, drop = FALSE] %*% slopes)
  exp(size - max(size)) * loadings
}

# The rank of the covariance of the random effects of correlated estimates at
# a share of 0, inside the range, and at 1
.jeffreys_rank <- function(spec) {
  own <- !is.null(spec$priors[["rho"]]) && length(spec$mv$kernel) == 2L
  spec$scale <- NULL
  vapply(c(0, .5, 1), function(share) {
    loadings <- .jeffreys_loadings(spec, if (own) share else .5)
    sum(vapply(spec$mv$partition, function(rows) {
      block <- loadings[rows, , drop = FALSE]
      block <- block[, colSums(abs(block)) > 0, drop = FALSE]
      if (ncol(block)) qr(block, tol = 1e-9)$rank else 0
    }, 0))
  }, 0)
}

# The JAGS distribution of tau with the data and statements it needs. The
# relative SDs 'relative' of a scale regression come from bt_regression().
.jeffreys_code <- function(spec) {
  if (!.jeffreys_tau(spec)) return(NULL)
  n <- length(spec$y)
  scaled <- !is.null(spec$scale)
  if (is.null(spec$V)) {
    clusters <- isTRUE(spec$multilevel)
    data <- list(jeffreysVariance = spec$se^2, jeffreysGroup = if (clusters) as.integer(spec$cluster) else rep(1, n))
    if (!scaled) data$jeffreysAmount <- rep(1, n)
    return(list(data = data, code = if (scaled) "for(i in 1:N){ jeffreysAmount[i] <- relative[i]^2 }",
                prior = sprintf("drmjeffreys(jeffreysVariance[], jeffreysAmount[], %s, jeffreysGroup[])", if (clusters) "rho" else "0")))
  }
  blocks <- spec$mv$partition
  rank <- spec$mv$jeffreys_rank
  stack <- function(M, rows) as.numeric(M[rows, rows, drop = FALSE])
  data <- list(
    jeffreysV = unlist(lapply(blocks, stack, M = spec$V)),
    jeffreysK = unlist(lapply(blocks, function(rows) lapply(spec$mv$kernel, stack, rows = rows))),
    jeffreysSize = lengths(blocks))
  code <- c(if (all(rank == rank[2L])) sprintf("jeffreysRank <- %d", rank[2L]) else {
    sprintf("jeffreysRank <- %d + (%d) * equals(rho, 0) + (%d) * equals(rho, 1)", rank[2L], rank[1L] - rank[2L], rank[3L] - rank[2L])
  }, sprintf("jeffreysWeight[%d] <- %s", seq_along(spec$mv$expr), spec$mv$expr))
  if (scaled) {
    data$jeffreysRow <- unlist(blocks)
    code <- c(code, "for(i in 1:N){ jeffreysRelative[i] <- relative[jeffreysRow[i]] }")
  } else data$jeffreysRelative <- rep(1, n)
  list(data = data, code = code, prior =
    "drmjeffreyscov(jeffreysV[], jeffreysK[], jeffreysWeight[], jeffreysRelative[], jeffreysSize[], jeffreysRank)")
}

# log(h) for every draw. The prior density of tau is h / tau.
.jeffreys_factor <- function(a, draws, tau = .study_scales(a, draws)) {
  storage.mode(tau) <- "double"
  if (is.null(a$V)) {
    share <- if (isTRUE(a$multilevel)) as.numeric(.between_share(a, draws)) else numeric(nrow(draws))
    group <- if (isTRUE(a$multilevel)) as.numeric(a$cluster) else rep(1, length(a$y))
    return(.Call(C_rm_jeffreys, tau, as.numeric(a$se^2), share, group))
  }
  rank <- a$mv$jeffreys_rank
  rank <- if (all(rank == rank[2L])) rep(rank[2L], nrow(draws)) else rank[2L - (draws[, "rho"] == 0) + (draws[, "rho"] == 1)]
  weights <- .mv_weights(a, draws)
  storage.mode(weights) <- "double"
  .Call(C_rm_jeffreys_cov, a$V, a$mv$kernel, weights, tau, lapply(a$mv$partition, as.integer), as.numeric(rank))
}

# The change of log(h) from the retained draws 'rows' to a proposal
.jeffreys_change <- function(a, rows, draws, tau) {
  own <- unique(rows)
  .jeffreys_factor(a, draws, tau) - .jeffreys_factor(a, a$draws[own, , drop = FALSE])[match(rows, own)]
}

# The density of tau^2 at zero is the limit of h / tau times 1 / tau, whose
# factors are zero and infinite there. Use a value next to zero instead.
.positive_scale <- function(a, value, power = 1) {
  zero <- value == 0
  if (any(zero)) {
    tau <- a$draws[, "tau"]
    value[zero] <- (1e-4 * min(tau[tau > 0], sqrt(if (is.null(a$V)) a$se^2 else diag(a$V))))^power
  }
  value
}

# A null hypothesis at a limit of an allocation or a correlation can lower the
# rank of the random effects. The prior of the heterogeneity then has another
# constant, and the posterior can be improper. The rank is known at the limits
# of the share of two random intercepts. Other limits are refused, except for a zero
# correlation. 'value' is on the scale of the projection 'z'.
.check_point_null <- function(a, target, z, value) {
  if (!.jeffreys_tau(a)) return(invisible(NULL))
  weights <- target$weights[target$weights != 0]
  if (identical(target$component, "scale") && all(names(weights) %in% a$scale$ids[-1L])) {
    # The point of the null hypothesis that is closest to zero slopes
    slopes <- .fixed_slopes(a)
    fixed <- vapply(names(weights), function(id) identical(a$priors[[id]]$distribution, "point"), NA)
    free <- weights[!fixed]
    slopes[names(free)] <- free * (value - sum(weights[fixed] * slopes[names(weights)[fixed]])) / sum(free^2)
    if (!.informs_tau(a, slopes)) {
      .improper_prior("The posterior of the null hypothesis can be improper, because the estimates do not inform the heterogeneity with flat priors of the effects.")
    }
  }
  if (!identical(target$component, "random")) return(invisible(NULL))
  case <- target$cases[[1L]]
  if (is.null(case)) value <- value / target$weights[[1L]]
  id <- if (is.null(case)) names(target$weights) else case$id
  if (identical(id, "rho")) {
    share <- if (is.null(case)) value else (value - case$shift[1L]) / case$slope[1L]
    end <- which(abs(share - c(0, 1)) < 1e-10)
    rank <- if (is.null(a$V)) c(length(a$y), length(a$y), length(unique(a$cluster))) else a$mv$jeffreys_rank
    if (!length(end) || rank[c(1L, 3L)][end] == rank[2L]) return(invisible(NULL))
  } else {
    laws <- c(a$priors[id], a$nulls[id])
    bounds <- if (is.null(case)) unlist(lapply(Filter(Negate(is.null), laws), .law_limits)) else .scalar_bounds(z)
    if (all(abs(value - bounds) > 1e-10)) return(invisible(NULL))
    field <- .parse_parameter_ref(target$term, .random_owners(a))$key
    if (value == 0 && field %in% c("rho", "rho_total", "correlation")) return(invisible(NULL))
  }
  .improper_prior("With a Jeffreys prior of the heterogeneity, this limit of an allocation or a correlation cannot be tested. Fit the model without this part of the random effects and compare the models with bf().")
}
