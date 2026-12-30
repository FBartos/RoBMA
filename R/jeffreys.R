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
  if (any(vapply(branches, function(b) identical(b$weights$type, "fixed") && any(b$weights$omega == 0), NA))) {
    .improper_prior("The posterior can be improper with a selection weight fixed at zero. Use proper priors.")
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
  # The integral over tau grows linearly in the slopes of the scale if the
  # effects are flat, so that the slopes need a prior with a mean.
  if (!is.null(spec$scale) && length(effects) && any(vapply(spec$priors, .without_mean, NA))) {
    .improper_prior("The posterior is improper with a Cauchy prior in a scale model with flat effects. Use a normal prior.")
  }
  # The likelihood must decrease in tau after integrating the flat effects.
  S <- if (!is.null(spec$V)) .jeffreys_shape(spec) else if (.between_only(spec)) {
    outer(spec$cluster, spec$cluster, "==") * 1
  } else diag(length(spec$y))
  if (length(effects)) {
    X <- qr.Q(qr(spec$design$matrix[, effects, drop = FALSE]))
    S <- S - X %*% crossprod(X, S)
    S <- S - tcrossprod(S %*% X, X)
  }
  if (max(abs(S)) < 1e-10) {
    .improper_prior("The posterior is improper. The estimates do not inform the heterogeneity with flat priors of the effects. Use proper priors.")
  }
  invisible(NULL)
}

.without_mean <- function(law) {
  if (inherits(law, "bt_mixture")) return(any(vapply(law$laws, .without_mean, NA)))
  infinite <- is.infinite(law$lower) || is.infinite(law$upper)
  isTRUE(any(infinite)) && (identical(law$distribution, "cauchy") ||
    (identical(law$distribution, "t") && isTRUE(law$parameters$df <= 1)))
}

.between_only <- function(spec) {
  law <- spec$priors[["rho"]]
  isTRUE(spec$multilevel) && identical(law$distribution, "point") && law$lower == 1
}

# S at weights of the kernels without a special relation, which has the rank
# of S for all shares and correlations inside their ranges
.jeffreys_shape <- function(spec) {
  kernel <- spec$mv$kernel
  weights <- 1 / (1 + (seq_along(kernel) * (sqrt(5) - 1) / 2) %% 1)
  if (length(kernel) == 2L && is.null(spec$mv$structure) && identical(spec$priors[["rho"]]$distribution, "point")) {
    weights <- c(1 - spec$priors$rho$lower, spec$priors$rho$lower)
  }
  Reduce(`+`, Map(`*`, kernel, weights))
}

# The rows by block and the rank of S
.jeffreys_blocks <- function(spec) {
  rows <- spec$mv$partition
  values <- abs(eigen(.jeffreys_shape(spec), symmetric = TRUE, only.values = TRUE)$values)
  list(rows = rows, rank = sum(values > max(values) * length(values) * 1e-12))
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
  blocks <- .jeffreys_blocks(spec)
  stack <- function(M, rows) as.numeric(M[rows, rows, drop = FALSE])
  data <- list(
    jeffreysV = unlist(lapply(blocks$rows, stack, M = spec$V)),
    jeffreysK = unlist(lapply(blocks$rows, function(rows) lapply(spec$mv$kernel, stack, rows = rows))),
    jeffreysSize = lengths(blocks$rows), jeffreysRank = blocks$rank)
  code <- sprintf("jeffreysWeight[%d] <- %s", seq_along(spec$mv$expr), spec$mv$expr)
  if (scaled) {
    data$jeffreysRow <- unlist(blocks$rows)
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
  blocks <- .jeffreys_blocks(a)
  weights <- .mv_weights(a, draws)
  storage.mode(weights) <- "double"
  .Call(C_rm_jeffreys_cov, a$V, a$mv$kernel, weights, tau, lapply(blocks$rows, as.integer), as.numeric(blocks$rank))
}
