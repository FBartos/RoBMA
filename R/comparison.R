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
#' or \code{"cluster"} to delete a declared cluster. Models with \code{random}
#' delete the levels of one of its grouping factors by name, such as
#' \code{"study"}.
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
#' or \code{"cluster"} to delete a declared cluster. Models with \code{random}
#' delete the levels of one of its grouping factors by name, such as
#' \code{"study"}.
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
#' or \code{"cluster"} to delete a declared cluster. Models with \code{random}
#' delete the levels of one of its grouping factors by name, such as
#' \code{"study"}.
#'
#' @return A numeric matrix with draws in rows and deletion units in columns.
#' Each column sums to one.
#'
#' @seealso [check_loo()], [add_loo()]
#' @order 1
#' @rdname loo_weights.brma
loo_weights <- function(object, ...) UseMethod("loo_weights")

# See `.score_target()` for observation identity.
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

.score_key <- function(unit, method) if (is.null(unit$group)) method else paste0(method, "_", unit$name)

# Estimates that are deleted together. `unit` is "estimate", "cluster" in models with a cluster argument, or a
# grouping factor of the random effects, by its name or, if nested, by its path such as "study/lab".
# `group` numbers the sets in order of appearance and is NULL for single estimates. `names` are all names of
# the same sets. See `.score_target()`.
.deletion_unit <- function(a, unit) {
  single <- list(name = "estimate", group = NULL, names = "estimate")
  if (is.null(a$mv)) {
    unit <- .postfit_choice(unit, c("estimate", "cluster"), "unit")
    if (unit == "estimate") return(single)
    if (!a$multilevel) .unsupported("Cluster deletion without an explicit cluster argument")
    return(list(name = unit, group = match(a$cluster, unique(a$cluster)), labels = .cluster_labels(a), names = unit))
  }
  columns <- lapply(a$mv$terms, attr, "group_columns")
  paths <- vapply(columns, paste, "", collapse = "/")
  factors <- vapply(columns, function(x) x[length(x)], "")
  unit <- .postfit_choice(unit, unique(c("estimate", factors, paths)), "unit")
  chosen <- paths == unit | factors == unit
  sets <- lapply(a$mv$terms[chosen], as.character)
  groups <- unique(lapply(sets, function(x) match(x, unique(x))))
  if (length(groups) > 1L) {
    .invalid(paste0("Several grouping factors have the name '", unit, "'. Select a unit from ",
                    paste(unique(paths[factors == unit]), collapse = ", "), "."))
  }
  each <- vapply(a$mv$terms, function(x) !anyDuplicated(as.character(x)), TRUE)
  single$names <- unique(c(single$names, factors[each], paths[each]))
  if (!length(groups) || !anyDuplicated(groups[[1L]])) return(single)
  if (unit == "estimate") .invalid("The grouping factor 'estimate' has several estimates per level. Rename it to delete its levels.")
  list(name = unit, group = groups[[1L]], labels = unique(sets[[1L]]), names = unique(c(factors[chosen], paths[chosen])))
}

# The random terms on which publication is conditioned: their groups in observation order and the kernels of their covariances
# in any order of the terms and coefficients.
# See `.score_target()` for retained source membership.
.retained_terms <- function(a, keys) {
  keys <- sort(keys)
  groups <- setNames(lapply(keys, function(key) {
    labels <- if (!is.null(a$mv)) a$mv$terms[[key]] else
      if (key == "cluster") a$cluster else seq_along(a$y)
    if (length(labels) != length(a$y)) .invalid("Incomplete retained random-effect membership.")
    match(labels, unique(labels))
  }), keys)
  kernels <- if (is.null(a$mv)) list(a$cluster_kernel) else a$mv$kernel[a$selection$owner %in% match(keys, a$selection$keys)]
  list(groups = groups, kernels = sort(vapply(kernels, function(K) digest::digest(if (!is.null(K)) signif(unname(K) + 0, 10), algo = "xxhash64"), "")))
}

# The other estimates on which the publication of an estimate depends: events that cross the deleted sets, whether the
# best result decides, the estimates without selection, and whether publication depends on the results in any draw
.publication_context <- function(a, events) {
  events <- lapply(events, sort)
  list(active = .selection_tilt(a)$active, events = events[order(vapply(events, `[`, 1, 1L))], best = sort(unique(a$selection$best[a$bias$kind == "selection"])), exempt = which(a$bias$exempt))
}

# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Deletion units and conditioning for predictive comparisons
#'
#' `.score()` labels the columns consumed by `.psis_result()` and WAIC.
#'
#' @section Model and estimand of predictive score identity:
#' For parameters \eqn{\theta} and retained context \eqn{c}, a deletion set \eqn{D}
#' has log score \eqn{\log p(y_D\mid y_{-D},\theta,c)} under the declared
#' observation law. Normalize each observation law before applying its
#' power. For powered fits use the log ratio of full to retained likelihoods,
#' removing each deleted power entirely. This ratio need not integrate to
#' one over the deleted observations. An estimate is one row, including
#' both arms of a count pair. A cluster deletion removes all its rows.
#'
#' For an ordinary Gaussian cluster `.cluster_terms()` uses
#' \eqn{f_i(z)=N(y_i;m_i+b_i z,v_i)} with \eqn{b_i=\tau_i\sqrt{\rho}},
#' \eqn{v_i=se_i^2+(1-\rho)\tau_i^2} and shared \eqn{Z\sim N(0,1)}.
#' Define \eqn{L(A)=E_Z[\prod_{i\in A}f_i(Z)^{w_i}]}. The cluster
#' score is \eqn{\log L(g)} and an estimate score is
#' \eqn{\log L(g)-\log L(g\setminus i)}. Equivalently, average the
#' powered focal density over the distribution of \eqn{Z} updated by
#' the other rows. Matching the normal exponents gives
#' \deqn{f_i(z)^{w_i}=\frac{(2\pi v_i)^{(1-w_i)/2}}{\sqrt{w_i}} N(y_i;m_i+b_i z,v_i/w_i).}
#' Keep this constant in the score and use \eqn{v_i} for a fresh observation.
#'
#' @section Derivation:
#' 1. `.outcome_id()` identifies the ordered observations, sampling
#'    uncertainties, measure, family and powers. A diagonal matrix and
#'    the same independent SEs describe the same experiment.
#' 2. Scores use the remaining data. The attribute `sampled` of the scores lists the
#'    random effects that each of them conditions on, separately for the effects of the deleted
#'    set and for those of other estimates (`.sampled_sources()`). If there are any, the identity has all
#'    random terms on which publication is conditioned (`.retained_terms()`) and the
#'    dependence between estimates (`.publication_context()`), so that only models with the same terms agree. Some branches of a mixture can average while others condition.
#'    The identity has this fact, but not the draws, which differ between chains.
#'    `.compared_target()` ignores them for LOO, whose scores at sampled and at
#'    averaged effects and sampling errors estimate the same quantity. Those of WAIC do not.
#'    A sampling-conditioned event crossing the boundary also retains
#'    the other sampling errors. `sampling_events` has these events.
#' 3. Store the partition and column identities. `.comparable_scores()`
#'    requires matching targets and criteria. `loo::loo_compare()` compares
#'    aligned pointwise scores by summing paired differences.
#'
#' @section What must not change:
#' An estimate conditional can depend on retained neighbors. Its sum
#' over rows generally differs from a joint log likelihood.
#'
#' @section Decisions:
#' `2026-10-26-weighted-cluster-loo`, `2027-01-01-loo-averages-over-effects`
#'
#' @section Checks:
#' * `tests/testthat/test-comparison.R`
#' * `tests/testthat/test-cluster.R`
#'
#' @param a Prepared analysis.
#' @param values Draw by deletion matrix with retained context.
#' @param unit Deleted sets from `.deletion_unit()`.
#' @return Data and conditioning identifiers for the predictive target.
#' @noRd
.score_target <- function(a, values, unit) {
  group <- unit$group
  labels <- if (is.null(group)) seq_len(.observation_count(a)) else unit$labels
  unit <- if (is.null(group)) "estimate" else "cluster"
  if (ncol(values) != length(labels) || nrow(values) != length(a$chain)) {
    .evidence_error("Scores must align with the fitted chains and deletion units.")
  }
  # All scores predict the deleted observations from the remaining data. Random effects at their
  # sampled values add to what WAIC conditions on.
  context <- "remaining_data"
  sampled <- attr(values, "sampled", exact = TRUE)
  # Scores with conditioned sampling errors use the sampled effects of all their `sources`.
  sources <- attr(values, "sources", exact = TRUE)
  plan <- a$selection
  identity <- if (if (is.null(sampled)) length(sources) else length(unlist(sampled))) .retained_terms(a, sources)
  if (unit == "estimate" && length(identity$groups) == 1L) group <- identity$groups[[1L]]
  if (length(identity)) {
    if (!is.null(plan)) identity$publication <- .publication_context(a, plan$partition[lengths(plan$partition) > 1L])
    identity$conditioned <- unique(vapply(if (is.list(sampled)) sampled else list(sampled), function(x) paste(sort(x), collapse = " "), ""))
    if (length(identity$conditioned) > 1L) identity$sets <- vapply(sampled, function(x) paste(sort(x), collapse = " "), "")
    identity$mixed <- isTRUE(attr(values, "averaged_branches", exact = TRUE))
  }
  if (isTRUE(plan$sampling)) {
    crossing <- if (unit == "estimate") lengths(plan$partition) > 1L else
      vapply(plan$partition, function(rows) length(unique(group[rows])) > 1L, logical(1))
    if (any(crossing)) context <- "remaining_data_and_remaining_sampling_errors"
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
  if (isTRUE(plan$sampling) && any(crossing)) target$sampling_events <- .publication_context(a, plan$partition[crossing])
  target
}

# Uniform importance weights are exact for a constant likelihood. Only
# variable columns need tail fitting. Restore the centering offset in the
# reported scores, but keep the importance ratios on a relative scale.
# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Predictive criteria from posterior log scores
#'
#' `.score()` passes the columns defined by `.score_target()` to PSIS-LOO
#' or WAIC. `loo_weights.brma()` returns normalized deletion weights.
#'
#' @section Model and estimand of pointwise predictive accuracy:
#' Let \eqn{l_{si}} be the log score for deletion \eqn{i} at full posterior
#' draw \eqn{s}. Write \eqn{L_i=\log[S^{-1}\sum_s\exp(l_{si})]}.
#' LOO targets the log mean of the deleted factor under the posterior
#' excluding \eqn{i}. For powered fits this factor includes the full power.
#' WAIC uses the same log scores in
#' \eqn{\sum_i[L_i-\widehat{\mathrm{Var}}_s(l_{si})]} using the sample variance.
#'
#' @section Derivation:
#' 1. Dividing the full posterior by the deleted factor gives raw ratios
#'    proportional to \eqn{\exp(-l_{si})}. `loo::loo()` smooths these ratios
#'    for varying columns. With normalized weights \eqn{w_{si}} the estimate
#'    is \eqn{e_i=\log\sum_s w_{si}\exp(l_{si})} and \eqn{p_i=L_i-e_i}.
#' 2. Subtract each column maximum `shift` first. This leaves relative
#'    ratios and \eqn{p_i} unchanged. Unless supplied, `loo::relative_eff()`
#'    gets the exponentiated centered scores and chain IDs. Restore the
#'    shift to `elpd_loo` and form `looic` as \eqn{-2e_i}.
#' 3. Constant columns have \eqn{w_{si}=1/S}, \eqn{p_i=0} and effective size \eqn{S}.
#'    Store zero log weights with log normalizer \eqn{\log S}. `check_loo.brma()`
#'    flags unavailable Pareto shape estimates and values above
#'    \eqn{\min(1-1/\log_{10} S,0.7)}.
#' 4. Sum each pointwise metric over \eqn{k} units. The reported SE is
#'    \eqn{\sqrt{k}} times its across-unit sample SD. For WAIC `.score()`
#'    sends the original log scores to `loo::waic()`.
#'
#' @section What must not change:
#' Restore all location constants to the predictive scores. The normalized
#' weights sum to one over draws separately for every deletion.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' * `tests/testthat/test-comparison.R`
#' * `tests/testthat/test-influence.R`
#'
#' @param values Matrix of pointwise log scores.
#' @param chain Chain IDs in draw order.
#' @param r_eff Optional relative efficiencies.
#' @param cores Worker count.
#' @return LOO scores, diagnostics and the corresponding PSIS object.
#' @noRd
.psis_result <- function(values, chain, r_eff, cores) {
  n <- nrow(values)
  k <- ncol(values)
  shift <- apply(values, 2L, max)
  # Scores that are constant up to rounding need no importance sampling.
  varying <- which(apply(values, 2L, function(x) any(x != x[1L] & abs(x - x[1L]) > 1e-10)))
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

# See `.psis_result()` for LOO and WAIC.
.score <- function(object, unit, method, controls = list(), cache = FALSE) {
  a <- .analysis(object)
  unit <- .deletion_unit(a, unit)
  name <- .score_key(unit, method)
  if (!cache && !length(controls) && !is.null(a$results[[name]])) return(a$results[[name]])
  values <- log_lik(object, unit = unit$name)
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
  attr(result, "RoBMA_unit") <- unit$name
  attr(result, "RoBMA_unit_names") <- unit$names
  compared <- .compared_target(target, method == "loo")
  attr(result, "yhash") <- paste(
    method, compared$unit, compared$data_hash, compared$retained_context,
    compared$retained_random_context, paste(compared$partition, collapse = ","),
    if (compared$unit == "cluster") paste(compared$targets, collapse = ","),
    sep = "|"
  )
  class(result) <- unique(c("RoBMA_loo", class(result)))
  if (!cache) return(result)
  attr(result, "RoBMA_controls") <- controls
  .with_result(object, name, result)
}

# See `.psis_result()`.
#' @rdname add_loo.brma
#' @method add_loo brma
#' @order 2
add_loo.brma <- function(object, unit = "estimate", r_eff = NULL, parallel = FALSE, ...) {
  .analysis(object)
  .no_dots(...)
  .score(object, unit, "loo", list(r_eff = r_eff, parallel = parallel), cache = TRUE)
}

# See `.psis_result()` for WAIC.
#' @rdname add_waic.brma
#' @method add_waic brma
#' @order 2
add_waic.brma <- function(object, unit = "estimate", ...) {
  .analysis(object)
  .no_dots(...)
  .score(object, unit, "waic", cache = TRUE)
}

# See `.psis_result()`.
#' @title LOO-PSIS for brma Objects
#'
#' @description Compute PSIS-LOO from the pointwise log scores of [log_lik()] or
#' retrieve the stored result for the requested unit.
#'
#' @details The scores average over the random effects of the deleted estimates given the
#' remaining estimates. With \code{unit = "cluster"}, or a grouping factor of \code{random}, all effects that belong
#' only to the deleted estimates have their distribution in the population.
#'
#' Selection models use some fitted values of the random effects that \code{selection_model()} conditions on. With crossed
#' grouping factors, or with effects of studies and of estimates, the part of the other effects that does not depend on those of
#' the deleted estimates keeps its fitted values. Scores average jointly over at most five dimensions of the effects of the deleted
#' estimates. Nested effects, such as those of labs within a study, need one dimension each. If more are necessary, only the
#' effects that all deleted estimates share are averaged, and their other effects keep the fitted values, for example the effects
#' of the estimates in a study with six estimates that is published by its best result.
#' If publication is also conditioned on the sampling errors, the conditioned effects keep their fitted values, and a grouping
#' factor of \code{random} cannot be left out. Scores of a deleted cluster average over all its effects at draws without
#' publication bias, and if the effects on which publication is not conditioned have no variance.
#'
#' LOO estimates the same quantity in both cases, but large Pareto k values are more frequent.
#' WAIC depends on the fitted values. A best-rule event crossing the deletion
#' boundary retains the observed ranks outside the deleted set. For conditioned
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
#' or \code{"cluster"} to delete a declared cluster. Models with \code{random}
#' delete the levels of one of its grouping factors by name, such as
#' \code{"study"}.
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

# See `.psis_result()` for WAIC.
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
#' or \code{"cluster"} to delete a declared cluster. Models with \code{random}
#' delete the levels of one of its grouping factors by name, such as
#' \code{"study"}.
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

# See `.psis_result()` for normalized draw weights.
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

# See `.psis_result()` for the Pareto threshold.
#' @rdname check_loo.brma
#' @method check_loo brma
#' @order 2
check_loo.brma <- function(object, unit = "estimate", ...) {
  .analysis(object)
  .no_dots(...)
  result <- loo.brma(object, unit)
  unit <- attr(result, "RoBMA_unit")
  threshold <- min(1 - 1 / log10(dim(result)[1L]), .7)
  k <- result$diagnostics$pareto_k
  high <- which(!is.finite(k) | k > threshold)
  if (length(high)) {
    warning(warningCondition(
      paste0("Some Pareto k values are high (> ", format(threshold, digits = 3), ") or unavailable. Inspect LOO for ",
             switch(unit, estimate = "estimates ", cluster = "clusters ", paste0("the levels of '", unit, "' ")),
             paste(if (unit %in% c("estimate", "cluster")) high else attr(result, "RoBMA_target")$targets[high], collapse = ", "), "."),
      class = "RoBMA_loo_warning", call = NULL, indices = high, threshold = threshold))
  }
  invisible(NULL)
}

# The parts of a predictive target that must agree in a comparison. Leave-one-out
# scores at sampled and averaged random effects or sampling errors estimate the
# same quantity, and those of WAIC do not. See `.score_target()`.
.compared_target <- function(target, loo) {
  # Policy metadata is descriptive. Only actual extra conditioning
  # changes a deletion target, for example retained sampling neighbors in WAIC.
  target$sampling_deletion_policy <- NULL
  if (loo) {
    target$retained_random_context <- "none"
    target$sampling_events <- NULL
    if (identical(target$retained_context, "remaining_data_and_remaining_sampling_errors")) target$retained_context <- "remaining_data"
    if (identical(target$unit, "estimate")) target["partition"] <- list(NULL)
  }
  target
}

# See `.score_target()` for comparability. `unit` applies to fitted analyses and has to name the unit of a saved score.
# Saved scores of other models can have other names for the same sets. NULL takes the unit of the first score.
.comparable_scores <- function(models, unit) {
  if (length(models) < 2L) .invalid("Supply at least two models for comparison.")
  if (!is.null(unit) && (!is.character(unit) || length(unit) != 1L || is.na(unit))) .invalid("Supply 'unit' as one name.")
  names <- function(x) {
    public <- c(attr(x, "RoBMA_unit", exact = TRUE), attr(x, "RoBMA_unit_names", exact = TRUE))
    # The target of a grouping factor has the unit "cluster", which can also be the name of another factor.
    if (length(public)) public else attr(x, "RoBMA_target", exact = TRUE)$unit
  }
  fitted <- vapply(models, inherits, TRUE, "brma")
  saved <- lapply(models[!fitted], names)
  if (!is.null(unit) && !any(fitted) && all(lengths(saved) > 0L) && !unit %in% unlist(saved)) {
    .invalid(paste0("The supplied scores have the unit '", saved[[1L]][1L], "' instead of '", unit, "'."))
  }
  if (is.null(unit)) unit <- c(names(models[[1L]]), "estimate")[1L]
  scores <- lapply(models, function(model) {
    if (inherits(model, "brma")) return(loo.brma(model, unit))
    if (inherits(model, "loo")) return(model)
    .invalid("Supply analyses or predictive scores from RoBMA.")
  })
  targets <- lapply(scores, function(x) attr(x, "RoBMA_target", exact = TRUE))
  valid <- vapply(targets, function(target) !is.null(target$retained_random_context), logical(1))
  if (all(valid)) targets <- Map(.compared_target, targets, !vapply(scores, inherits, logical(1), "waic"))
  first <- targets[[1L]]
  if (!identical(first$version, 1L) || is.null(first$data_hash) || is.null(first$retained_context) ||
      is.null(first$unit) || is.null(first$targets) ||
      is.null(first$target) || is.null(first$n) || first$n != length(first$targets) ||
      is.null(first$retained_random_context) ||
      (first$unit == "cluster" && (is.null(first$partition) || is.null(first$cluster_partition))) ||
      !all(vapply(targets, identical, logical(1), first)) ||
      !all(vapply(scores, function(x) nrow(x$pointwise) == length(first$targets), logical(1)))) {
    .invalid("Compare scores on the same outcome data, deletion unit, partition and retained context.")
  }
  if (length(unique(vapply(scores, inherits, logical(1), "waic"))) > 1L) {
    .invalid("LOO and WAIC scores require separate comparisons.")
  }
  scores
}

# See `.score_target()` for paired score comparisons.
#' @title Compare models by predictive performance
#'
#' @description Compare at least two fitted models by PSIS-LOO.
#'
#' @details Use the same outcome family, measure, observations in the same
#' order, likelihood powers and sampling covariance. For predictive comparisons
#' the deletion units must agree. Deletion of clusters or of the levels of a
#' grouping factor requires the same groups and labels, whatever the name of the unit.
#' LOO can be compared between models that average over the random effects and models
#' that use some of their fitted values, see [loo.brma()]. WAIC
#' at fitted values is a different quantity and can only be compared between models with
#' the same random effects, coded in the same way, and the same dependence of publication on other estimates. Do not mix LOO and WAIC scores. Pass fitted analyses or
#' \code{RoBMA_loo} objects directly to \code{loo_compare()} to enforce strict
#' RoBMA target-compatibility validation. Passing a plain \code{list}
#' dispatches to \pkg{loo}'s default method, which checks observation counts
#' and RoBMA's \code{yhash} attribute.
#'
#' @param x A fitted meta-analysis.
#'
#' @param ... Additional analyses or compatible RoBMA LOO scores.
#'
#' @param unit The predictive deletion unit, \code{"estimate"},
#' \code{"cluster"}, or a grouping factor of \code{random} such as \code{"study"}.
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

# See `.score_target()` for paired score comparisons.
#' @title Compare RoBMA predictive scores
#'
#' @description Compare PSIS-LOO results or WAIC results directly.
#'
#' @details Use the same outcome family, measure, observations in the same
#' order, likelihood powers and sampling covariance. For predictive comparisons
#' the deletion units must agree. Deletion of clusters or of the levels of a
#' grouping factor requires the same groups and labels, whatever the name of the unit.
#' LOO can be compared between models that average over the random effects and models
#' that use some of their fitted values, see [loo.brma()]. WAIC
#' at fitted values is a different quantity and can only be compared between models with
#' the same random effects, coded in the same way, and the same dependence of publication on other estimates. Do not mix LOO and WAIC scores. Pass fitted analyses or
#' \code{RoBMA_loo} objects directly to \code{loo_compare()} to enforce strict
#' RoBMA target-compatibility validation. Passing a plain \code{list}
#' dispatches to \pkg{loo}'s default method, which checks observation counts
#' and RoBMA's \code{yhash} attribute.
#'
#' @param x A RoBMA LOO or WAIC result.
#'
#' @param ... Further scores of the same kind or, for LOO, fitted analyses.
#'
#' @param unit Deletion unit, by default that of `x`. Fitted analyses use it, and saved scores must
#' have the same sets.
#'
#' @return The comparison table returned by [loo::loo_compare()].
#'
#' @seealso [loo_compare.brma()], [waic.brma()]
#' @method loo_compare RoBMA_loo
loo_compare.RoBMA_loo <- function(x, ..., unit = NULL) {
  loo::loo_compare(.comparable_scores(c(list(x), list(...)), unit))
}

# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Predictive weights across models
#'
#' Combines comparable pointwise LOO results from `.psis_result()`.
#'
#' @section Model and estimand of stacking and pseudo-BMA:
#' Given `elpd` entries \eqn{e_{im}} for unit \eqn{i} and model \eqn{m}, stacking
#' chooses nonnegative weights summing to one to maximize
#' \deqn{\sum_i\log\sum_m w_m\exp(e_{im}).}
#' Pseudo-BMA normalizes \eqn{\exp(\sum_i e_{im})} over models.
#'
#' @section Derivation:
#' 1. Align deletion units via `.comparable_scores()`. The number of
#'    posterior draws may vary by model.
#' 2. When necessary subtract a common row maximum from `elpd`. This
#'    subtracts a constant from the objective of `loo::stacking_weights()`.
#' 3. Pass original scores to `loo::pseudobma_weights()` for pseudo-BMA.
#'    With `BB` average normalized weights over `BB_n` bootstrap draws
#'    replacing the sum by \eqn{k\sum_i b_i e_{im}} with
#'    \eqn{b\sim\mathrm{Dirichlet}(\alpha,\ldots,\alpha)} on \eqn{k} units.
#'
#' @section What must not change:
#' These weights combine models. PSIS weights combine posterior draws.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' * `tests/testthat/test-comparison.R`
#' * `tests/testthat/test-maths-likelihood-reference.R`
#'
#' @param x,... Fitted models or compatible scores after the first fit.
#' @param unit Deletion unit.
#' @param method Weight criterion.
#' @param optim_method,optim_control Optimizer settings.
#' @param BB,BB_n,alpha Bootstrap switch, repetitions and concentration.
#' @param r_eff_list,cores Compatibility inputs that are always ignored.
#' @return Named predictive weights.
#' @name loo_model_weights.brma
#' @noRd
NULL

#' @title Predictive model weights
#'
#' @description Compute stacking or pseudo-BMA weights from aligned pointwise
#' PSIS-LOO scores. The fitted models may have different numbers of draws.
#'
#' @details Use the same outcome family, measure, observations in the same
#' order, likelihood powers and sampling covariance. Deletion units other than
#' single estimates must have the same groups and labels. Set relative efficiency and parallelism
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
#' @param unit The predictive deletion unit, \code{"estimate"},
#' \code{"cluster"}, or a grouping factor of \code{random} such as \code{"study"}.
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
#' @param r_eff_list,cores Retained for compatibility with \pkg{loo} and always
#' ignored, also when missing scores are computed on demand.\cr Set relative
#' efficiencies and parallel execution in \code{\link{add_loo}()}.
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

# See `.score_target()` for the retained observation count.
.observation_count <- function(a) {
  if (is.null(a$counts)) length(a$y) else nrow(a$counts)
}

# See `.score_target()` for the retained observation count.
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

# See `.score_target()` for the pointwise matrix.
#' @title Extract posterior pointwise log likelihoods
#'
#' @description Return the scores of [log_lik()] through the stats generic.
#'
#' @param object A fitted meta-analysis.
#'
#' @param unit The predictive deletion unit, \code{"estimate"},
#' \code{"cluster"}, or a grouping factor of \code{random} such as \code{"study"}.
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
# See `bf.brma()` for joint evidence inputs.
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
NULL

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

# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Bayes factors and posterior probabilities of fitted models
#'
#' `bf.brma()` and `post_prob.brma()` combine evidence from separate fits.
#'
#' @section Model and estimand of model evidence ratios:
#' For model \eqn{m} with prior \eqn{\pi_m}, let \eqn{L_m} be the full joint
#' likelihood, including all constants and any observation powers.
#' Evidence is \eqn{Z_m=\int L_m(y;\theta)\,d\pi_m(\theta)} even when the
#' powered likelihood is unnormalized in \eqn{y}.
#' The Bayes factor is \eqn{Z_1/Z_2}. With prior masses \eqn{p_m},
#' posterior model probabilities are \eqn{p_m Z_m/\sum_j p_j Z_j}.
#'
#' @section Derivation:
#' 1. `.evidence_values()` checks observation identity and retrieves each
#'    stored bridge or log marginal likelihood.
#' 2. `BayesTools::bf()` receives both results in numerator order and
#'    the log flag. In logs the ratio is \eqn{\log Z_1-\log Z_2}. Repeated
#'    bridges preserve paired differences and the difference of medians.
#' 3. `BayesTools::post_prob()` receives the evidence objects, prior
#'    weights and names. It normalizes within each repetition, using
#'    equal prior masses when omitted.
#'
#' @section What must not change:
#' Keep joint evidence separate from estimate or cluster predictive scores.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' * `tests/testthat/test-comparison.R`
#'
#' @param x1,x2 First and second fitted models.
#' @param log Whether to return log ratios.
#' @param ... Unused.
#' @return A Bayes factor or repeated bridge comparison.
#' @name bf.brma
#' @noRd
NULL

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
#' With an improper prior the marginal likelihood is defined only up to a
#' constant. Comparisons need the same improper priors on the same parameters.
#' Moderators with flat priors need the same units and coding.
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

# See `bf.brma()` for normalization of model probabilities.
#' @title Posterior model probabilities
#'
#' @description Combine prior model weights with marginal likelihoods stored by
#' [add_marglik()].
#'
#' @details Use the same outcome family, measure, observations in the same order,
#' likelihood powers and sampling covariance. Compare at least two models.
#' Additional objects of other classes are ignored with a warning. Repeated
#' estimates are compared within each repetition.
#' With an improper prior the marginal likelihood is defined only up to a
#' constant. Comparisons need the same improper priors on the same parameters.
#' Moderators with flat priors need the same units and coding.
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
