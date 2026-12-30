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

# The order below which the absolute moments of a law are finite
.tail_index <- function(law) {
  if (!inherits(law, "structured_law")) return(BayesTools::bt_tail_index(law))
  parts <- Filter(function(part) inherits(part, "bt_law"), unclass(law))
  min(Inf, vapply(parts, .tail_index, 0))
}

# Refuse improper priors that are not the Jeffreys prior of the parameter in
# this model or that can give an improper posterior.
.check_improper <- function(spec) {
  improper <- names(Filter(.improper_law, c(spec$priors, spec$nulls)))
  branches <- if (is.null(spec$bias)) list() else spec$bias$branches
  if (.improper_law(spec$midpoint) || any(vapply(branches, function(b) .improper_law(b$law) || .improper_law(b$weights$prior), NA))) {
    .improper_prior("Baseline rates and publication bias parameters need proper priors.")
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
  if (length(effects)) {
    # A large negative effect with a large tau explains significant estimates
    # if the weight of the other ones can be negligible.
    without <- vapply(branches, function(b) {
      w <- b$weights
      if (identical(w$type, "fixed")) return(any(w$omega == 0))
      identical(w$type, "independent") && (if (identical(w$scale, "omega")) any(.atoms(w$prior) == 0) else
        "tau" %in% improper && .tail_index(w$prior) <= 1)
    }, NA)
    if (any(without)) {
      .improper_prior("The posterior of a flat effect can be improper with a publication weight of zero or a Cauchy prior of its logarithm. Use another prior.")
    }
    if (!is.null(spec$weights) && sum(spec$weights) < length(effects)) {
      .improper_prior("The posterior can be improper, because the likelihood weights sum to less than the number of flat effects. Use proper priors.")
    }
  }
  if (!"tau" %in% improper) return(invisible(NULL))
  if (kind("tau") != "reciprocal") .improper_prior("Use prior_jeffreys(\"scale\") for the heterogeneity.")
  if (!is.null(spec$weights)) .improper_prior("The Jeffreys prior of the heterogeneity is not defined with likelihood weights. Use a proper prior.")
  if (!is.null(spec$component_scale) || !is.null(spec$mv$shared_sd)) {
    .improper_prior("The Jeffreys prior is available for one total heterogeneity, not for separate SDs of random effects. Use proper priors.")
  }
  if (length(spec$mv$switches) || length(spec$mv$component_plan$gates)) {
    .improper_prior("The Jeffreys prior of the heterogeneity is not available if random effects can be excluded. Use a proper prior.")
  }
  if (isTRUE(spec$mv$singular)) .improper_prior("The Jeffreys prior of the heterogeneity needs a nonsingular sampling covariance.")
  Q <- if (length(effects)) qr.Q(qr(spec$design$matrix[, effects, drop = FALSE])) else matrix(0, length(spec$y), 0L)
  # The likelihood must decrease in tau after integrating the flat effects.
  for (share in .jeffreys_shares(spec)) {
    loadings <- .jeffreys_loadings(spec, share)
    if (max(abs(loadings - Q %*% crossprod(Q, loadings))) < 1e-8) {
      .improper_prior("The posterior is improper. The estimates do not inform the heterogeneity with flat priors of the effects. Use proper priors.")
    }
  }
  # An estimate that a flat effect fits exactly has no information about its own
  # SD. The integral over tau then grows linearly in the slopes of the scale.
  slopes <- c(spec$priors, spec$nulls)[c(names(spec$priors), names(spec$nulls)) %in% spec$scale$ids[-1L]]
  if (length(slopes) && max(rowSums(Q^2)) > 1 - 1e-8 && min(vapply(slopes, .tail_index, 0)) <= 1) {
    .improper_prior("The posterior is improper. A flat effect belongs to a single estimate and a slope of the scale has a heavy-tailed prior. Use a normal prior of the scale.")
  }
  invisible(NULL)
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

# Columns that span the random effects at this share. Slopes of the scale that
# are not fixed have values without a special relation.
.jeffreys_loadings <- function(spec, share) {
  n <- length(spec$y)
  loadings <- if (!is.null(spec$V)) {
    kernel <- spec$mv$kernel
    if (length(kernel) == 2L && !is.null(spec$priors[["rho"]])) kernel <- kernel[c(share < 1, share > 0)]
    kernel <- Filter(function(K) any(K != 0), kernel)
    do.call(cbind, lapply(kernel, function(K) K / max(abs(K))))
  } else if (share == 1) outer(spec$cluster, unique(spec$cluster), "==") * 1 else diag(n)
  if (is.null(spec$scale)) return(loadings)
  Z <- spec$scale$matrix[, -1L, drop = FALSE]
  slopes <- vapply(seq_len(ncol(Z)), function(j) {
    law <- spec$priors[[spec$scale$ids[j + 1L]]]
    if (identical(law$distribution, "point")) law$lower else ((j * (sqrt(5) - 1) / 2) %% 1) / max(1, abs(Z[, j]))
  }, 0)
  size <- drop(Z %*% slopes)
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
# factors are zero and infinite there. Move a zero to a negligible value.
.positive_scale <- function(a, value, power = 1) {
  smallest <- (1e-6 * sqrt(min(if (is.null(a$V)) a$se^2 else diag(a$V))))^power
  pmax(value, smallest)
}
