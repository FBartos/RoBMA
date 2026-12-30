# Model comparison uses the observed data as the identity of the fitted
# experiment. For predictive scores it additionally needs the deletion unit,
# partition and any latent effects retained by that particular target.
#' @name add_waic.brma
#' @title Add WAIC to brma Objects
#'
#' @description Compute the Widely Applicable Information Criterion (WAIC) for
#' brma model objects and store the result in the object.
#'
#' @details Scores use the deletion targets of [log_lik()]. Updating the analysis
#' recomputes the stored results or drops them according to `recompute`.
#'
#' The calculation passes a draw-by-unit log-score matrix to [loo::waic()]. Each
#' count pair contributes one estimate. For a model fitted with `cluster`, use
#' `unit = "cluster"` for joint cluster contributions. Compare WAIC scores
#' separately from LOO scores.
#'
#' @param object A fitted analysis.
#'
#' @param ... Unused.
#'
#' @param unit Use \code{"estimate"} for one effect or pair of counts at a time,
#' or \code{"cluster"} to delete a declared cluster.
#'
#' @return The analysis with WAIC scores and settings attached. Retrieve the
#' stored result with `waic()` on the returned fit using the same unit.
#' Estimate and cluster scores occupy separate entries.
#'
#' @seealso [waic.brma()], [loo_compare.brma()]
#' @order 1
#' @rdname add_waic.brma
add_waic <- function(object, ...) UseMethod("add_waic")

#' @name check_loo.brma
#' @title Check LOO Diagnostics for brma Objects
#'
#' @description Warn when a Pareto k diagnostic is high or unavailable.
#'
#' @details The cutoff is `min(1 - 1 / log10(S), 0.7)`, where `S` is the number
#' of posterior draws. The method calls [loo.brma()] for the requested unit.
#'
#' @param object A fitted analysis.
#'
#' @param ... Unused.
#'
#' @param unit Use \code{"estimate"} for one effect or pair of counts at a time,
#' or \code{"cluster"} to delete a declared cluster.
#'
#' @return Invisible `NULL`. A `RoBMA_loo_warning` identifies problematic indices
#' and the threshold.
#'
#' @seealso [loo_weights()], [add_loo()]
#' @order 1
#' @rdname check_loo.brma
check_loo <- function(object, ...) UseMethod("check_loo")

#' @name loo_weights.brma
#' @title Extract Normalized PSIS Weights from brma Object
#'
#' @description Extract the normalized Pareto smoothed importance sampling (PSIS)
#' weights from a brma model object.
#'
#' @details The method calls [loo.brma()] and normalizes the PSIS weights on the
#' probability scale. Constant likelihood columns have uniform weights. For
#' predictive weights across models, use [loo_model_weights()].
#'
#' When deletion scores integrate out local effects, the weights apply to global
#' parameter draws. To recover local effects for the reduced data, reconstruct
#' their distribution conditional on the retained observations. Reweighting the
#' full-data local effects directly would still use the deleted observation.
#'
#' @param object A fitted analysis.
#'
#' @param ... Unused.
#'
#' @param unit Use \code{"estimate"} for one effect or pair of counts at a time,
#' or \code{"cluster"} to delete a declared cluster.
#'
#' @return A numeric matrix with draws in rows and deletion units in columns.
#' Each column sums to one.
#'
#' @seealso [check_loo()], [add_loo()]
#' @order 1
#' @rdname loo_weights.brma
loo_weights <- function(object, ...) UseMethod("loo_weights")

.outcome_id <- function(a) {
  observed <- if (is.null(a$counts)) {
    list(y = as.numeric(a$y), se = as.numeric(a$se))
  } else {
    lapply(a$counts[c("x1", "x2", "n1", "n2")], as.numeric)
  }
  covariance <- a$V
  if (!is.null(covariance) && all(covariance[row(covariance) != col(covariance)] == 0) &&
      identical(sqrt(unname(diag(covariance))), observed$se)) covariance <- NULL
  digest::digest(list(family = a$family, measure = a$measure, observed = observed,
                      powers = if (any(a$weights != 1)) as.numeric(a$weights), covariance = unname(covariance)),
                 algo = "xxhash64", serializeVersion = 2L)
}

.score_key <- function(a, unit, method) {
  if (identical(unit, "estimate")) return(method)
  if (identical(unit, "cluster") && !is.null(a$cluster)) return(paste0(method, "_cluster"))
  .unsupported(paste("Predictive comparison unit", unit))
}

# Record the declared source and its grouping in observation order. The
# independent product kernel and a joint event can retain the same source
# even though one of them does not require an explicit selection plan.
.retained_memberships <- function(a, context) {
  if (!is.null(a$selection)) {
    roles <- a$selection$source_roles
    keys <- sort(names(roles)[roles == "condition"])
  } else if (identical(context, "fitted_cluster") && isTRUE(a$multilevel)) {
    keys <- if (is.null(a$mv$between)) "cluster" else names(a$mv$terms)[a$mv$between]
  } else return(list())
  setNames(lapply(keys, function(key) {
    labels <- if (!is.null(a$mv)) a$mv$terms[[key]] else
      if (key == "cluster") a$cluster else seq_along(a$y)
    if (length(labels) != length(a$y)) .invalid("Incomplete retained random-effect membership.")
    match(labels, unique(labels))
  }), keys)
}

.score_target <- function(a, values, unit) {
  group <- if (unit == "cluster") as.integer(a$cluster)
  labels <- if (unit == "cluster") .cluster_labels(a) else seq_len(.observation_count(a))
  if (ncol(values) != length(labels) || nrow(values) != length(a$chain)) {
    .evidence_error("Scores must align with the fitted chains and deletion units.")
  }
  # Independent and analytically integrated Gaussian scores both predict
  # deleted observations conditional on the remaining data. A sampled
  # cluster effect imposes an additional conditioning context.
  context <- attr(values, "retained_context", exact = TRUE)
  identity <- .retained_memberships(a, context)
  plan <- a$selection
  if (unit == "estimate" && length(identity) == 1L) group <- identity[[1L]]
  if (is.null(context) || context %in% c("independent", "new_cluster", "other_estimates",
                                       "fitted_cluster", "retained_random", "sampling_conditioned")) {
    context <- "remaining_data"
  }
  if (isTRUE(plan$sampling)) {
    crossing <- if (unit == "estimate") any(lengths(plan$partition) > 1L) else
      any(vapply(plan$partition, function(rows) length(unique(group[rows])) > 1L, logical(1)))
    if (crossing) context <- "remaining_data_and_remaining_sampling_errors"
  }
  target <- list(version = 1L, data_hash = .outcome_id(a), unit = unit, partition = group,
    retained_context = context, target = if (unit == "cluster") "cluster_joint" else "estimate_log_score",
    retained_random_context = if (length(identity)) digest::digest(identity, algo = "xxhash64") else "none",
    n = length(labels), targets = labels)
  if (unit == "cluster") {
    target$cluster_partition <- unname(split(seq_along(group), group))
  } else if (isTRUE(plan$sampling)) {
    target$sampling_deletion_policy <- "declared_retained_context"
  }
  target
}

# Uniform importance weights are exact for a constant likelihood. Only
# variable columns need tail fitting. Restore the centering offset in the
# reported scores, but keep the importance ratios on a relative scale.
.psis_result <- function(values, chain, r_eff, cores) {
  n <- nrow(values)
  k <- ncol(values)
  shift <- apply(values, 2L, max)
  varying <- which(apply(values, 2L, function(x) any(x != x[1L])))
  centered <- sweep(values[, varying, drop = FALSE], 2L, shift[varying], "-")
  if (any(!is.finite(centered))) .evidence_error("The range of the log likelihood is too wide for PSIS.")
  if (is.null(r_eff)) {
    r_eff <- rep(1, k)
    if (length(varying)) {
      r_eff[varying] <- loo::relative_eff(exp(centered), chain_id = chain, cores = cores)
    }
  }
  if (!is.numeric(r_eff) || !is.null(dim(r_eff)) || !length(r_eff) %in% c(1L, k)) {
    .invalid("Use one positive finite relative efficiency or one per deletion unit.")
  }
  r_eff <- rep_len(r_eff, k)
  exact <- setdiff(seq_len(k), varying)
  r_eff[exact] <- 1
  if (any(!is.finite(r_eff) | r_eff <= 0)) .invalid("Use a positive relative efficiency for each varying score.")
  point <- matrix(0, k, 5L, dimnames = list(colnames(values),
    c("elpd_loo", "mcse_elpd_loo", "p_loo", "looic", "influence_pareto_k")))
  diagnostics <- list(pareto_k = numeric(k), n_eff = rep(as.numeric(n), k), r_eff = r_eff)
  weights <- matrix(0, n, k, dimnames = dimnames(values))
  normalizer <- rep(log(n), k)
  tails <- integer(k)
  if (length(varying)) {
    result <- loo::loo(centered, r_eff = r_eff[varying], save_psis = TRUE, cores = cores)
    point[varying, ] <- result$pointwise[, colnames(point), drop = FALSE]
    for (name in c("pareto_k", "n_eff")) {
      diagnostics[[name]][varying] <- result$diagnostics[[name]]
    }
    importance <- result$psis_object
    weights[, varying] <- importance$log_weights
    normalizer[varying] <- attr(importance, "norm_const_log")
    tails[varying] <- attr(importance, "tail_len")
  }
  point[, "elpd_loo"] <- point[, "elpd_loo"] + shift
  point[, "looic"] <- -2 * point[, "elpd_loo"]
  totals <- point[, c("elpd_loo", "p_loo", "looic"), drop = FALSE]
  estimates <- cbind(Estimate = colSums(totals), SE = sqrt(k) * apply(totals, 2L, stats::sd))
  psis <- structure(list(log_weights = weights, diagnostics = diagnostics),
    norm_const_log = normalizer, tail_len = tails, r_eff = r_eff, dims = dim(values), method = "psis",
    class = c("psis", "importance_sampling", "list"))
  result <- list(estimates = estimates, pointwise = point, diagnostics = diagnostics, psis_object = psis)
  for (metric in rownames(estimates)) {
    result[[metric]] <- unname(estimates[metric, 1L])
    result[[paste0("se_", metric)]] <- unname(estimates[metric, 2L])
  }
  structure(result, dims = dim(values), class = c("psis_loo", "importance_sampling_loo", "loo"))
}

.score <- function(object, unit, method, controls = list(), cache = FALSE) {
  a <- .analysis(object)
  unit <- .postfit_choice(unit, c("estimate", "cluster"), "unit")
  name <- .score_key(a, unit, method)
  if (!cache && !length(controls) && !is.null(a$results[[name]])) return(a$results[[name]])
  values <- log_lik(object, unit = unit)
  if (!is.matrix(values) || !is.numeric(values) || any(!is.finite(values))) {
    .evidence_error("Predictive comparison requires a finite score for every draw and deletion unit.")
  }
  target <- attr(values, "RoBMA_target", exact = TRUE)
  if (is.null(target)) target <- .score_target(a, values, unit)
  if (method == "loo") {
    unknown <- setdiff(names(controls), c("r_eff", "parallel"))
    if (length(unknown) || length(names(controls)) != length(controls) || anyDuplicated(names(controls))) {
      .invalid("Supply only r_eff and parallel when recomputing LOO.")
    }
    cores <- if (!is.null(controls$parallel) && .flag(controls$parallel, "parallel")) {
      .cores(NULL, ncol(values))
    } else 1L
    result <- .psis_result(values, a$chain, controls$r_eff, cores)
  } else {
    result <- loo::waic(values)
  }
  attr(result, "RoBMA_target") <- target
  attr(result, "yhash") <- paste(
    method, target$unit, target$data_hash, target$retained_context,
    target$retained_random_context, paste(target$partition, collapse = ","),
    sep = "|"
  )
  class(result) <- unique(c("RoBMA_loo", class(result)))
  if (!cache) return(result)
  attr(result, "RoBMA_controls") <- controls
  .with_result(object, name, result)
}

#' @rdname add_loo.brma
#' @method add_loo brma
#' @order 2
add_loo.brma <- function(object, unit = "estimate", r_eff = NULL, parallel = FALSE, ...) {
  .analysis(object)
  .no_dots(...)
  .score(object, unit, "loo", list(r_eff = r_eff, parallel = parallel), cache = TRUE)
}

#' @rdname add_waic.brma
#' @method add_waic brma
#' @order 2
add_waic.brma <- function(object, unit = "estimate", ...) {
  .analysis(object)
  .no_dots(...)
  .score(object, unit, "waic", cache = TRUE)
}

#' @title LOO-PSIS for brma Objects
#'
#' @description Compute PSIS-LOO from the pointwise log scores of [log_lik()] or
#' retrieve the stored result for the requested unit.
#'
#' @details For cluster deletion in a selection model, random effects declared as
#' conditions remain fixed at each draw. In particular, the default product rule
#' retains the shared cluster effect and sums normalized row scores with their
#' observation powers. Random effects declared for integration enter the joint
#' covariance before publication. A best-rule event crossing the deletion
#' boundary retains the observed ranks outside the cluster. For conditioned
#' sampling errors, deletion removes those belonging to the deleted cluster. The
#' calculation averages reciprocal normalizers under the Gaussian error law given
#' the outcomes. For partial events it also integrates the retained event
#' probability over fresh deleted errors. For partial best-rule events, the
#' integration intervals split around each publication threshold. Scalar and
#' bivariate integrals use adaptive and product quadrature, respectively.
#' Higher-dimensional or unresolved integrals use shifted Halton points under the
#' fitted selection budget, with exact probability corrections for extra sampling
#' near transitions. The score checks relative error across shifts and successive
#' estimates against \code{relative_tolerance}. This diagnostic estimates
#' numerical uncertainty. Unresolved scores raise a
#' \code{RoBMA_cluster_integration_error} or
#' \code{RoBMA_selection_integration_error}.
#'
#' For count-model deletion scores, both arms share one midpoint. Point
#' midpoints, untruncated binomial beta laws and untruncated Poisson normal
#' log-rate laws use adaptive quadrature. Other midpoint laws use Gauss-Legendre
#' integration on their normalized prior-CDF scale, with a second
#' endpoint-focused rule for gamma, lognormal and inverse-gamma priors if needed.
#' The last two refinements must each change the log score by at most
#' \code{1e-6}. An unresolved grid raises \code{RoBMA_glmm_grid_nonconvergence},
#' also a \code{RoBMA_glmm_numerical_error}. Automatic predictive checks can
#' leave these results unavailable while retaining the fitted model.
#'
#' @param x A fitted analysis.
#'
#' @param unit Use \code{"estimate"} for one effect or pair of counts at a time,
#' or \code{"cluster"} to delete a declared cluster.
#'
#' @param ... Supply `r_eff` or `parallel` as in [add_loo()] to request a fresh
#' computation.
#'
#' @return A `RoBMA_loo` result inheriting from `psis_loo` with `pointwise`
#' scores, `diagnostics` and a `psis_object` for [loo_weights()]. The
#' `RoBMA_target` attribute records the outcome hash, unit, targets, partition
#' and retained context. Stored scores also carry the `RoBMA_controls`
#' attribute.
#'
#' @seealso [add_loo()], [loo_compare.brma()]
#'
#' @examples
#' \dontrun{
#' if (requireNamespace("metadat", quietly = TRUE)) {
#'   data(dat.lehmann2018, package = "metadat")
#'   fit <- bPET(yi = yi, vi = vi, data = dat.lehmann2018, measure = "SMD")
#'   fit <- add_loo(fit)
#'
#'   loo_fit <- loo(fit)
#'   print(loo_fit)
#' }
#' }
#'
#' @aliases loo
#' @method loo brma
loo.brma <- function(x, unit = "estimate", ...) {
  .score(x, unit, "loo", list(...))
}

#' @title WAIC for brma Objects
#'
#' @description Compute WAIC from the pointwise log scores of [log_lik()] or
#' retrieve the stored result for the requested unit.
#'
#' @details The columns use the same deletion units and conditioning choices as
#' [loo.brma()]. Use [add_waic()] to store the result on a fit.
#'
#' @param x A fitted analysis.
#'
#' @param unit Use \code{"estimate"} for one effect or pair of counts at a time,
#' or \code{"cluster"} to delete a declared cluster.
#'
#' @param ... Unused.
#'
#' @return A `RoBMA_loo` result inheriting from `waic`. Its `RoBMA_target`
#' attribute describes the deletion units and retained context, as for
#' [loo.brma()]. WAIC does not supply PSIS weights.
#'
#' @seealso [add_waic()], [loo_compare.brma()]
#'
#' @aliases waic
#' @method waic brma
waic.brma <- function(x, unit = "estimate", ...) {
  .analysis(x)
  .no_dots(...)
  .score(x, unit, "waic")
}

#' @rdname loo_weights.brma
#' @method loo_weights brma
#' @order 2
loo_weights.brma <- function(object, unit = "estimate", ...) {
  .analysis(object)
  .no_dots(...)
  if (inherits(unit, c("brma", "loo"))) {
    .invalid("Use loo_model_weights() for predictive weights across models.")
  }
  psis <- loo.brma(object, unit)$psis_object
  stats::weights(psis, log = FALSE, normalize = TRUE)
}

#' @rdname check_loo.brma
#' @method check_loo brma
#' @order 2
check_loo.brma <- function(object, unit = "estimate", ...) {
  .analysis(object)
  .no_dots(...)
  result <- loo.brma(object, unit)
  threshold <- min(1 - 1 / log10(dim(result)[1L]), .7)
  k <- result$diagnostics$pareto_k
  high <- which(!is.finite(k) | k > threshold)
  if (length(high)) {
    warning(warningCondition(
      paste0("Some Pareto k values are high (> ", format(threshold, digits = 3),
             ") or unavailable. Inspect LOO for ", unit, "s ", paste(high, collapse = ", "), "."),
      class = "RoBMA_loo_warning", call = NULL, indices = high, threshold = threshold))
  }
  invisible(NULL)
}

.comparable_scores <- function(models, unit) {
  unit <- .postfit_choice(unit, c("estimate", "cluster"), "unit")
  if (length(models) < 2L) .invalid("Supply at least two models for comparison.")
  scores <- lapply(models, function(model) {
    if (inherits(model, "brma")) return(loo.brma(model, unit))
    if (inherits(model, "loo")) return(model)
    .invalid("Supply analyses or predictive scores from RoBMA.")
  })
  targets <- lapply(scores, function(x) attr(x, "RoBMA_target", exact = TRUE))
  targets <- lapply(targets, function(target) {
    # Policy metadata is descriptive. Only actual extra conditioning
    # changes a deletion target, for example retained sampling neighbors.
    target$sampling_deletion_policy <- NULL
    target
  })
  first <- targets[[1L]]
  if (!identical(first$version, 1L) || is.null(first$data_hash) || is.null(first$retained_context) ||
      !identical(first$unit, unit) || is.null(first$targets) ||
      is.null(first$target) || is.null(first$n) || first$n != length(first$targets) ||
      is.null(first$retained_random_context) ||
      (unit == "cluster" && (is.null(first$partition) || is.null(first$cluster_partition))) ||
      !all(vapply(targets, identical, logical(1), first)) ||
      !all(vapply(scores, function(x) nrow(x$pointwise) == length(first$targets), logical(1)))) {
    .invalid("Compare scores on the same outcome data, deletion unit, partition and retained context.")
  }
  if (length(unique(vapply(scores, inherits, logical(1), "waic"))) > 1L) {
    .invalid("LOO and WAIC scores require separate comparisons.")
  }
  scores
}

#' @title Compare models by predictive performance
#'
#' @description Compare at least two fitted models by PSIS-LOO.
#'
#' @details Use the same outcome family, measure, observations in the same
#' order, likelihood powers and sampling covariance. For predictive comparisons
#' the deletion units and retained conditioning context must agree. Cluster
#' deletion additionally requires matching cluster partitions and labels.
#' Estimate-level scores that integrate Gaussian effects analytically and those
#' of independent Gaussian fits both condition on the remaining data. Scores
#' retaining latent effects additionally require the same declared conditioning
#' context. Do not mix LOO and WAIC scores. Pass fitted analyses or
#' \code{RoBMA_loo} objects directly to \code{loo_compare()} to enforce strict
#' RoBMA target-compatibility validation. Passing a plain \code{list}
#' dispatches to \pkg{loo}'s default method, which checks observation counts
#' and RoBMA's \code{yhash} attribute.
#'
#' @param x A fitted meta-analysis.
#'
#' @param ... Additional analyses or compatible RoBMA LOO scores.
#'
#' @param unit The predictive deletion unit, \code{"estimate"} or
#' \code{"cluster"}.
#'
#' @return A `compare.loo` table ordered by expected predictive performance.
#'
#' @seealso [loo.brma()], [loo_compare.RoBMA_loo()], [loo_model_weights.brma()]
#'
#' @examples
#' \dontrun{
#' if (requireNamespace("metadat", quietly = TRUE)) {
#'   data(dat.lehmann2018, package = "metadat")
#'
#'   fit_bias <- RoBMA(yi = yi, vi = vi, data = dat.lehmann2018, measure = "SMD")
#'   fit_nobias <- BMA(yi = yi, vi = vi, data = dat.lehmann2018, measure = "SMD")
#'
#'   fit_bias <- add_loo(fit_bias)
#'   fit_nobias <- add_loo(fit_nobias)
#'
#'   loo_compare(fit_bias, fit_nobias)
#'   loo_compare(loo(fit_bias), loo(fit_nobias))
#' }
#' }
#'
#' @aliases loo_compare
#' @method loo_compare brma
loo_compare.brma <- function(x, ..., unit = "estimate") {
  .analysis(x)
  loo::loo_compare(.comparable_scores(c(list(x), list(...)), unit))
}

#' @title Compare RoBMA predictive scores
#'
#' @description Compare PSIS-LOO results or WAIC results directly.
#'
#' @details Use the same outcome family, measure, observations in the same
#' order, likelihood powers and sampling covariance. For predictive comparisons
#' the deletion units and retained conditioning context must agree. Cluster
#' deletion additionally requires matching cluster partitions and labels.
#' Estimate-level scores that integrate Gaussian effects analytically and those
#' of independent Gaussian fits both condition on the remaining data. Scores
#' retaining latent effects additionally require the same declared conditioning
#' context. Do not mix LOO and WAIC scores. Pass fitted analyses or
#' \code{RoBMA_loo} objects directly to \code{loo_compare()} to enforce strict
#' RoBMA target-compatibility validation. Passing a plain \code{list}
#' dispatches to \pkg{loo}'s default method, which checks observation counts
#' and RoBMA's \code{yhash} attribute.
#'
#' @param x A RoBMA LOO or WAIC result.
#'
#' @param ... Further scores of the same kind or, for LOO, fitted analyses.
#'
#' @param unit Deletion unit for all models. If omitted, use the unit recorded on
#' `x`.
#'
#' @return The comparison table returned by [loo::loo_compare()].
#'
#' @seealso [loo_compare.brma()], [waic.brma()]
#' @method loo_compare RoBMA_loo
loo_compare.RoBMA_loo <- function(x, ..., unit = "estimate") {
  target <- attr(x, "RoBMA_target", exact = TRUE)
  if (missing(unit) && !is.null(target)) {
    if (is.null(target$unit)) .invalid("Compare scores on the same outcome data with declared targets.")
    unit <- target$unit
  }
  loo::loo_compare(.comparable_scores(c(list(x), list(...)), unit))
}

#' @title Predictive model weights
#'
#' @description Compute stacking or pseudo-BMA weights from aligned pointwise
#' PSIS-LOO scores. The fitted models may have different numbers of draws.
#'
#' @details Use the same outcome family, measure, observations in the same
#' order, likelihood powers and sampling covariance. The partition and retained
#' conditioning context must agree. Set relative efficiency and parallelism
#' when computing the scores with [add_loo()]. Missing scores are computed on
#' demand. The optimization uses one pointwise expected log predictive density
#' per unit and model, so models can have different numbers of draws. These
#' predictive weights differ from both the draw weights in [loo_weights()] and
#' the posterior probabilities in [post_prob.brma()].
#'
#' @param x A fitted meta-analysis.
#'
#' @param ... Other fitted models or compatible PSIS-LOO results.
#'
#' @param unit The predictive deletion unit, \code{"estimate"} or
#' \code{"cluster"}.
#'
#' @param method Predictive stacking or pseudo-Bayesian model averaging.
#'
#' @param optim_method Optimization method for stacking.
#'
#' @param optim_control List of optimizer controls for stacking.
#'
#' @param BB Use a Bayesian bootstrap for pseudo-BMA.
#'
#' @param BB_n Number of bootstrap replicates.
#'
#' @param alpha Dirichlet concentration for the bootstrap.
#'
#' @param r_eff_list,cores Retained for compatibility with \pkg{loo}. The
#' optimizer ignores these when using stored scores.\cr Set relative efficiencies
#' and parallel execution in \code{\link{add_loo}()}.
#'
#' @return A named numeric vector containing one predictive weight per model.
#'
#' @seealso [loo_compare.brma()], [loo_weights()]
#'
#' @examples
#' \dontrun{
#' if (requireNamespace("metadat", quietly = TRUE)) {
#'   data(dat.lehmann2018, package = "metadat")
#'
#'   fit_bias <- RoBMA(yi = yi, vi = vi, data = dat.lehmann2018, measure = "SMD")
#'   fit_nobias <- BMA(yi = yi, vi = vi, data = dat.lehmann2018, measure = "SMD")
#'
#'   fit_bias   <- add_loo(fit_bias)
#'   fit_nobias <- add_loo(fit_nobias)
#'
#'   loo_model_weights(fit_bias, fit_nobias)
#' }
#' }
#' @method loo_model_weights brma
loo_model_weights.brma <- function(
    x, ..., unit = "estimate", method = c("stacking", "pseudobma"),
    optim_method = "BFGS", optim_control = list(), BB = TRUE, BB_n = 1000,
    alpha = 1, r_eff_list = NULL, cores = getOption("mc.cores", 1)) {
  .analysis(x)
  # Input efficiencies already entered the individual PSIS calculations.
  # The optimizer uses the stored scores, including for unequal draw counts.
  models <- c(list(x), list(...))
  names(models)[1L] <- if ("x" %in% names(sys.call())) "x" else ""
  scores <- .comparable_scores(models, unit)
  if (!all(vapply(scores, inherits, logical(1), "psis_loo"))) {
    .invalid("Predictive model weights require PSIS-LOO scores.")
  }
  expressions <- as.list(substitute(list(x, ...)))[-1L]
  labels <- names(scores)
  if (is.null(labels)) labels <- rep("", length(scores))
  for (i in which(is.na(labels) | !nzchar(labels))) {
    expr <- expressions[[i]]
    labels[i] <- if (is.symbol(expr)) as.character(expr) else paste0("model", i)
  }
  # The fitted samples need not have the same number of iterations. The
  # optimizer only requires the aligned pointwise predictive scores.
  elpd <- do.call(cbind, lapply(scores, function(z) z$pointwise[, "elpd_loo"]))
  weights <- if (match.arg(method) == "stacking") {
    # Subtracting a row constant leaves the objective's maximizer unchanged.
    # This avoids zero predictive densities when all models fit a row poorly.
    if (any(elpd < log(.Machine$double.xmin) | elpd > log(.Machine$double.xmax) - log(ncol(elpd)))) {
      elpd <- elpd - apply(elpd, 1L, max)
    }
    loo::stacking_weights(elpd, optim_method = optim_method, optim_control = optim_control)
  } else loo::pseudobma_weights(elpd, BB = BB, BB_n = BB_n, alpha = alpha)
  setNames(weights, make.unique(labels))
}

.observation_count <- function(a) {
  if (is.null(a$counts)) length(a$y) else nrow(a$counts)
}

#' @title Count retained observations
#'
#' @description Count estimates or paired count rows used in a fit.
#'
#' @param object A fitted meta-analysis.
#'
#' @param ... Unused.
#'
#' @return An integer. Each retained row counts once, including rows within the
#' same cluster.
#' @method nobs brma
nobs.brma <- function(object, ...) {
  a <- .analysis(object)
  .no_dots(...)
  .observation_count(a)
}

#' @title Extract posterior pointwise log likelihoods
#'
#' @description Return the scores of [log_lik()] through the stats generic.
#'
#' @param object A fitted meta-analysis.
#'
#' @param unit The predictive deletion unit, \code{"estimate"} or
#' \code{"cluster"}.
#'
#' @param ... Passed to [log_lik()].
#'
#' @return A `logLik.brma` matrix with one row per posterior draw and one column
#' per deletion unit. Printing shows its dimensions and returns the matrix
#' invisibly.
#'
#' @seealso [loo.brma()], [waic.brma()]
#' @method logLik brma
logLik.brma <- function(object, unit = "estimate", ...) {
  values <- log_lik(object, unit = unit, ...)
  class(values) <- c("logLik.brma", class(values))
  values
}

#' @name model_comparison
#' @title Display log likelihoods and repeated Bayes factors
#'
#' @description Print the dimensions of a pointwise log-likelihood matrix or the
#' median-based comparison and dispersion of repeated Bayes factors.
#'
#' @param x A log-likelihood matrix or repeated Bayes factor result.
#'
#' @param ... Table display or data frame options, including `stringsAsFactors`
#' for conversion. Ignored when printing dimensions.
#'
#' @param digits Number of decimal places for the printed Bayes factor summary.
#' By default, three, and Bayes factors use adaptive precision.
#'
#' @param scientific Use \code{1.234 x 10^6} notation for large or very small
#' Bayes factors.
#'
#' @param row.names,optional Data-frame coercion settings. The
#' \code{stringsAsFactors} option can be supplied through \code{...}.
#'
#' @return Printing returns the input invisibly. Data frame conversion includes
#' each repetition and summary statistics in `component`, `parameter` and `value`
#' columns.
#'
#' @seealso [bf.brma()], [logLik.brma()]
#' @order 1
#' @rdname comparison
#' @method print logLik.brma
print.logLik.brma <- function(x, ...) {
  cat(sprintf("%d*%d pointwise log-likelihood matrix\n", nrow(x), ncol(x)))
  invisible(x)
}

#' @name information_criteria_brma
#' @title AIC and BIC for Bayesian meta-analysis
#'
#' @description Both methods stop with an error. AIC and BIC require a maximized
#' scalar likelihood. [logLik.brma()] supplies posterior pointwise log
#' likelihoods.
#'
#' @param object A fitted meta-analysis.
#'
#' @param ... Unused.
#'
#' @param k Penalty parameter of the AIC generic. AIC is unavailable.
#'
#' @return Neither method returns a value.
#'
#' @seealso [loo.brma()], [waic.brma()]
#' @order 1
#' @rdname information_criteria_brma
#' @method AIC brma
AIC.brma <- function(object, ..., k = 2) {
  .analysis(object)
  .invalid("AIC() is not defined for brma objects. Use loo() or waic() for predictive assessment.")
}

#' @rdname information_criteria_brma
#' @method BIC brma
#' @order 2
BIC.brma <- function(object, ...) {
  .analysis(object)
  .invalid("BIC() is not defined for brma objects. Use loo() or waic() for predictive assessment.")
}

# Model odds compare the same observations under independent model fits.
# A repeated bridge retains every paired estimate, separate from the
# difference of the two per-model medians.
#' @name reexports
#' @aliases NULL reexports bf bayes_factor post_prob logml bridge_sampler loo_model_weights
#' @title Model comparison generics
#' @description RoBMA re-exports `bf`, `bayes_factor`, `post_prob`, `logml`
#' and `bridge_sampler` from BayesTools and `loo_model_weights` from loo.
#' @seealso [bf.brma()], [post_prob.brma()], [logml.brma()],
#'   [bridge_sampler.brma()], [loo_model_weights.brma()]
#' @usage
#' bf(x1, x2, log = FALSE, ...)
#' bayes_factor(x1, x2, log = FALSE, ...)
#' post_prob(x, ..., prior_prob = NULL, model_names = NULL)
#' logml(x, ...)
#' bridge_sampler(samples, ...)
#' loo_model_weights(x, ...)
#' @param x,x1,x2,samples A fitted analysis.
#' @param prior_prob Optional prior model weights.
#' @param model_names Optional model labels.
#' @param log Report the log Bayes factor.
#' @param ... Further arguments to the selected method.
#' @return A Bayes factor, posterior model probabilities, log evidence, a
#'   bridge record or predictive weights, depending on the generic.

.evidence_values <- function(models) {
  analyses <- lapply(models, .analysis)
  if (length(unique(vapply(analyses, .outcome_id, ""))) != 1L) {
    .invalid("Compare models fitted to the same outcome data.")
  }
  lapply(analyses, function(a) {
    evidence <- a$results[["bridge"]]
    if (is.null(evidence)) evidence <- a$results[["logml"]]
    if (is.null(evidence)) .evidence_error("Call add_marglik() on each model before comparing evidence.")
    evidence
  })
}

#' @title Compare marginal likelihoods
#'
#' @description Compute a Bayes factor for the first model over the second using
#' the BayesTools generics.
#'
#' @details Use the same outcome family, measure, observations in the same order,
#' likelihood powers and sampling covariance. Call [add_marglik()] on both models
#' first. Repeated estimates give paired log differences and a separate
#' difference of the per-model medians, exponentiated unless `log = TRUE`. A
#' shorter series is recycled with a warning.
#'
#' @param x1 Fitted numerator model.
#'
#' @param x2 Fitted denominator model.
#'
#' @param log Whether to express the Bayes factor in natural logarithms.
#'
#' @param ... Unused.
#'
#' @return A Bayes factor object with fields `bf` and `log`. The `model_names`
#' attribute records the numerator and denominator expressions. Repeated
#' estimates also provide `bf_median_based` and have class `bf.brma`.
#'
#' @seealso [post_prob.brma()], [print.bf.brma()]
#'
#' @examples
#' \dontrun{
#' if (requireNamespace("metadat", quietly = TRUE)) {
#'   data(dat.lehmann2018, package = "metadat")
#'   fit1 <- brma(yi = yi, vi = vi, data = dat.lehmann2018, measure = "SMD")
#'   fit2 <- brma(
#'     yi           = yi,
#'     vi           = vi,
#'     data         = dat.lehmann2018,
#'     measure      = "SMD",
#'     prior_effect = FALSE
#'   )
#'
#'   fit1 <- add_marglik(fit1)
#'   fit2 <- add_marglik(fit2)
#'
#'   bf(fit1, fit2)
#' }
#' }
#' @order 1
#' @rdname bf.brma
#' @method bf brma
bf.brma <- function(x1, x2, log = FALSE, ...) {
  .analysis(x1)
  .no_dots(...)
  if (!inherits(x2, "brma")) .invalid("The second model must be a brma analysis.")
  values <- .evidence_values(list(x1, x2))
  result <- BayesTools::bf(values[[1L]], values[[2L]], log = log)
  attr(result, "model_names") <- c(deparse1(substitute(x1)), deparse1(substitute(x2)))
  if (inherits(result, "bf_bridge_list")) {
    class(result) <- c("bf.brma", class(result))
  }
  result
}

#' @rdname bf.brma
#' @method bayes_factor brma
#' @order 2
bayes_factor.brma <- bf.brma

#' @rdname comparison
#' @method print bf.brma
#' @order 2
print.bf.brma <- function(x, digits = NULL, scientific = TRUE, ...) {
  digits <- .validate_digits(digits, allow_null = TRUE)
  .flag(scientific, "scientific")
  dots <- .check_print_dots(list(...), extra_display = c("big.mark", "decimal.mark"))
  na_str <- if (is.null(dots$na.print)) "-" else dots$na.print
  big_mark <- if (is.null(dots$big.mark)) "" else dots$big.mark
  dec_mark <- if (is.null(dots$decimal.mark)) getOption("OutDec") else dots$decimal.mark
  dots$big.mark <- NULL
  dots$decimal.mark <- NULL
  labels <- attr(x, "model_names", exact = TRUE)
  if (is.character(labels) && length(labels) == 2L && !anyNA(labels)) {
    cat(if (x$log) "Log Bayes factor" else "Bayes factor", " for ", labels[1L], " over ", labels[2L],
        " from ", length(x$bf), " repetitions\n", sep = "")
  } else {
    cat(if (x$log) "Log Bayes factor" else "Bayes factor", " from ", length(x$bf), " repetitions\n", sep = "")
  }
  values <- as.data.frame(x)
  tab <- values[values$component == "summary", c("parameter", "value"), drop = FALSE]
  tab$value <- BayesTools::bt_format_bf(tab$value, digits = digits, scientific = scientific,
                                        log = isTRUE(x$log), na = na_str,
                                        big.mark = big_mark, decimal.mark = dec_mark)
  .print_formatted_table(tab, default_row_names = FALSE, dots = dots)
  invisible(x)
}

#' @rdname comparison
#' @method as.data.frame bf.brma
#' @order 2
as.data.frame.bf.brma <- function(x, row.names = NULL, optional = FALSE, ...) {
  NextMethod("as.data.frame")
}

#' @title Posterior model probabilities
#'
#' @description Combine prior model weights with marginal likelihoods stored by
#' [add_marglik()].
#'
#' @details Use the same outcome family, measure, observations in the same order,
#' likelihood powers and sampling covariance. Compare at least two models.
#' Additional objects of other classes are ignored with a warning. Repeated
#' estimates are compared within each repetition.
#'
#' @param x A fitted meta-analysis.
#'
#' @param ... Additional fitted models with stored marginal evidence.
#'
#' @param prior_prob Nonnegative prior model weights in model order. Omitting
#' them assigns equal prior mass to each model.
#'
#' @param model_names Optional names in model order.
#'
#' @return A named numeric vector with posterior model probabilities for single
#' estimates, or a repetition-by-model numeric matrix when any model has repeated
#' estimates. Each successfully evaluated comparison sums to one.
#'
#' @seealso [bf.brma()]
#'
#' @examples
#' \dontrun{
#' if (requireNamespace("metadat", quietly = TRUE)) {
#'   data(dat.lehmann2018, package = "metadat")
#'   fit1 <- brma(yi = yi, vi = vi, data = dat.lehmann2018, measure = "SMD")
#'   fit2 <- brma(
#'     yi           = yi,
#'     vi           = vi,
#'     data         = dat.lehmann2018,
#'     measure      = "SMD",
#'     prior_effect = FALSE
#'   )
#'
#'   fit1 <- add_marglik(fit1)
#'   fit2 <- add_marglik(fit2)
#'
#'   post_prob(fit1, fit2)
#' }
#' }
#' @method post_prob brma
post_prob.brma <- function(x, ..., prior_prob = NULL, model_names = NULL) {
  .analysis(x)
  models <- c(list(x), list(...))
  keep <- vapply(models, inherits, logical(1), "brma")
  if (sum(keep) < 2L) .invalid("Supply at least two fitted brma models.")
  if (any(!keep)) warning("Objects not of class 'brma' are ignored.", call. = FALSE)
  values <- .evidence_values(models[keep])
  if (is.null(model_names)) {
    expressions <- as.list(substitute(list(x, ...)))[-1L][keep]
    model_names <- vapply(expressions, deparse1, "", USE.NAMES = FALSE)
  }
  do.call(BayesTools::post_prob, c(unname(values), list(prior_prob = prior_prob, model_names = model_names)))
}
