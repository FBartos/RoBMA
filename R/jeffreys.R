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

# The order below which the absolute moments of a law are finite. A side of -1
# or 1 counts one tail only.
.tail_index <- function(law, side = 0) {
  if (is.null(law)) return(Inf)
  if (inherits(law, "bt_mixture")) return(min(vapply(law$laws, .tail_index, 0, side = side)))
  if (inherits(law, "structured_law")) {
    own <- if (!identical(law$family, "horseshoe")) Inf else if (is.null(law$slab_scale)) 1 else law$slab_df
    parts <- Filter(function(part) inherits(part, "bt_law"), unclass(law))
    # prior_g() declares the variance of the coefficients
    return(min(own, vapply(names(parts), function(name) (1 + (name == "g")) * .tail_index(parts[[name]]), 0)))
  }
  if ((side < 0 && law$lower > -Inf) || (side > 0 && law$upper < Inf)) return(Inf)
  BayesTools::bt_tail_index(law)
}

# Refuse improper priors that are not the Jeffreys prior of the parameter in
# this model or that can give an improper posterior.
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
  scales <- c(spec$priors[names(spec$priors) %in% spec$group], spec$nulls[names(spec$nulls) %in% spec$group])
  tau_tail <- min(Inf, vapply(scales, .tail_index, 0))
  for (j in seq_along(branches)) {
    if (.unbounded_selection(spec$bias, j, length(effects), tau_tail)) {
      .improper_prior("The posterior is improper with this prior of the publication weights. They can explain the estimates for any size of the effect or the heterogeneity. Use wf_cumulative() or a prior with lighter tails.")
    }
  }
  Q <- if (length(effects)) qr.Q(qr(spec$design$matrix[, effects, drop = FALSE])) else matrix(0, length(spec$y), 0L)
  if (length(effects) && !is.null(spec$weights) && (sum(spec$weights) <= length(effects) - tau_tail || .weights_expand(spec, Q))) {
    .improper_prior("The posterior is improper. The likelihood weights are too small for the number of flat effects and the prior of the heterogeneity. Use priors with lighter tails or proper priors of the effects.")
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
  # The likelihood must decrease in tau after integrating the flat effects.
  absorbed <- function(loadings) any(loadings != 0) && max(abs(loadings - Q %*% crossprod(Q, loadings))) < 1e-8
  slopes <- .scale_slopes(spec)
  for (share in .jeffreys_shares(spec)) {
    for (slope in slopes) if (absorbed(.jeffreys_loadings(spec, share, slope))) {
      .improper_prior("The posterior is improper. The estimates do not inform the heterogeneity with flat priors of the effects. Use proper priors.")
    }
    # If the flat effects fit the estimates with the largest heterogeneity, the
    # integral over tau grows linearly in the slope of the scale.
    for (tail in .scale_tails(spec, 1)) {
      slope <- slopes[[1L]]
      slope[tail$slope] <- 0
      if (absorbed(tail$rows * .jeffreys_loadings(spec, share, slope))) {
        .improper_prior("The posterior is improper. Flat effects fit the estimates with the largest heterogeneity and a slope of the scale has a heavy-tailed prior. Use a normal prior of the scale.")
      }
    }
  }
  invisible(NULL)
}

# Can weights of a branch explain the estimates for any size of 'effects' flat
# coefficients and a heterogeneity with this tail index? An effect of order
# tau^2 makes one side of a one-sided rule improbable, with a probability of
# order exp(-tau^2). A weight that can be as small leaves the likelihood
# constant if all estimates are on that side. A bounded interval has the same
# property for a large weight, with a probability of order 1 / tau.
.unbounded_selection <- function(plan, j, effects, tau_tail) {
  branch <- plan$branches[[j]]
  weights <- branch$weights
  if (branch$kind != "selection" || identical(weights$type, "cumulative")) return(FALSE)
  size <- length(branch$steps) + 1L
  bins <- plan$map[[j]][plan$region[!plan$exempt]]
  if (!length(bins)) return(FALSE)
  first <- any(bins == 1L)
  last <- any(bins == size)
  one_sided <- branch$side == "one-sided"
  # An estimate without selection bounds one coefficient.
  effects <- effects - sum(plan$exempt)
  logged <- identical(weights$scale, "log_omega")
  fixed <- identical(weights$type, "fixed")
  small <- if (fixed) { if (weights$omega[size] == 0) 0 else Inf } else if (logged) .tail_index(weights$prior, -1) else
    if (any(.atoms(weights$prior) == 0)) 0 else Inf
  large <- if (fixed) Inf else .tail_index(weights$prior, 1)
  ends <- min(if (!last) small else Inf, if (!first && logged) large else Inf)
  if (one_sided && effects > 0 && ends <= effects - tau_tail / 2) return(TRUE)
  if (first || (one_sided && last) || effects < 0 || !is.finite(large)) return(FALSE)
  if (logged) tau_tail < effects || (tau_tail == effects && large <= 1) else large + tau_tail <= effects
}

# The slopes of the scale whose prior has a tail index of at most 'order',
# with the estimates that have the largest heterogeneity in that tail
.scale_tails <- function(spec, order) {
  ids <- spec$scale$ids[-1L]
  tails <- list()
  for (j in seq_along(ids)) for (side in c(-1, 1)) {
    if (min(.tail_index(spec$priors[[ids[j]]], side), .tail_index(spec$nulls[[ids[j]]], side)) > order) next
    z <- side * spec$scale$matrix[, j + 1L]
    rows <- max(z) - z < 1e-10 * max(1, abs(z))
    if (!all(rows)) tails <- c(tails, list(list(slope = j, rows = rows)))
  }
  tails
}

# Integrating the flat effects of estimates with a large SD s and small
# likelihood weights gives a positive power of s.
.weights_expand <- function(spec, Q) {
  any(vapply(.scale_tails(spec, .Machine$double.xmax), function(tail) {
    ncol(Q) - qr(Q[!tail$rows, , drop = FALSE])$rank > sum(spec$weights[tail$rows])
  }, NA))
}

# The slopes of the scale with different spaces of the random effects: values
# without a special relation, and the ones with a prior probability
.scale_slopes <- function(spec) {
  ids <- spec$scale$ids[-1L]
  if (!length(ids)) return(list(numeric()))
  values <- lapply(seq_along(ids), function(j) {
    laws <- Filter(Negate(is.null), list(spec$priors[[ids[j]]], spec$nulls[[ids[j]]]))
    generic <- ((j * (sqrt(5) - 1) / 2) %% 1) / max(1, abs(spec$scale$matrix[, j + 1L]))
    c(if (!all(vapply(laws, function(law) identical(law$distribution, "point"), NA))) generic, unlist(lapply(laws, .atoms)))
  })
  size <- max(lengths(values))
  states <- if (prod(lengths(values)) <= 256) expand.grid(values) else vapply(values, rep_len, numeric(size), length.out = size)
  unname(lapply(split(as.matrix(states), seq_len(nrow(states))), as.numeric))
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

# A point null must have a proper posterior. Draws of an allocation do not show
# that the prior of the heterogeneity has another rank at its limits.
.check_point_null <- function(a, target, value, method) {
  id <- names(target$weights)
  if (!.jeffreys_tau(a) || length(id) != 1L || !id %in% c("rho", a$scale$ids[-1L])) return(invisible(NULL))
  value <- value / target$weights[[1L]]
  null <- mget(c("priors", "nulls", "group", "design", "scale", "bias", "family", "weights", "component_scale", "mv", "V", "y", "cluster"),
               envir = a, ifnotfound = list(NULL), inherits = TRUE)
  null$priors[[id]] <- prior("point", list(value))
  null$nulls <- null$nulls[setdiff(names(null$nulls), id)]
  tryCatch(.check_improper(null), RoBMA_improper_prior = function(e) {
    .improper_prior(paste("The null hypothesis cannot be tested.", conditionMessage(e)))
  })
  if (id == "rho" && value %in% c(0, 1) && !method %in% c("qCMDE", "IWMDE")) {
    .density_stop("With a Jeffreys prior of the heterogeneity, test an allocation of zero or one with density_method = \"qCMDE\".", kind = "method")
  }
  invisible(NULL)
}
