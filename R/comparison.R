# Model comparison uses the observed data as the identity of the fitted
# experiment. For predictive scores it additionally needs the deletion unit,
# partition and any latent effects retained by that particular target.
add_waic <- function(object, ...) UseMethod("add_waic")
check_loo <- function(object, ...) UseMethod("check_loo")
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

.score_key <- function(a, unit, method) {
  if (identical(unit, "estimate")) return(method)
  if (identical(unit, "cluster") && !is.null(a$cluster)) return(paste0(method, "_cluster"))
  .unsupported(paste("Predictive comparison unit", unit))
}

# Record the declared source and its grouping in observation order. The
# independent product kernel and a joint event can retain the same source
# even though one of them does not require an explicit selection plan.
# See `.score_target()` for retained source membership.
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

# MODEL AND ESTIMAND: ask the maintainer before changing them, and record the decision in
# BayesToolsVerse (.agents/decisions/). The computation may change if it still returns the
# same quantities.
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
#' 2. Independent rows and Gaussian conditionals integrating random
#'    effects both use remaining data. `.retained_memberships()` records
#'    any additional held random sources by name and membership partition.
#'    A sampling-conditioned event crossing the boundary also retains
#'    the other sampling errors.
#' 3. Store the partition and column identities. `.comparable_scores()`
#'    requires matching targets and criteria. `loo::loo_compare()` compares
#'    aligned pointwise scores by summing paired differences.
#'
#' @section What must not change:
#' An estimate conditional can depend on retained neighbors. Its sum
#' over rows generally differs from a joint log likelihood.
#'
#' @section Decisions:
#' `decision-rationale.md`
#'
#' @section Checks:
#' * `tests/testthat/test-comparison.R`
#' * `tests/testthat/test-cluster.R`
#'
#' @param a Prepared analysis.
#' @param values Draw by deletion matrix with retained context.
#' @param unit Estimate or cluster.
#' @return Data and conditioning identifiers for the predictive target.
#' @noRd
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
# MODEL AND ESTIMAND: ask the maintainer before changing them, and record the decision in
# BayesToolsVerse (.agents/decisions/). The computation may change if it still returns the
# same quantities.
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

# See `.psis_result()` for LOO and WAIC.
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

# See `.psis_result()`.
add_loo.brma <- function(object, unit = "estimate", r_eff = NULL, parallel = FALSE, ...) {
  .analysis(object)
  .no_dots(...)
  .score(object, unit, "loo", list(r_eff = r_eff, parallel = parallel), cache = TRUE)
}

# See `.psis_result()` for WAIC.
add_waic.brma <- function(object, unit = "estimate", ...) {
  .analysis(object)
  .no_dots(...)
  .score(object, unit, "waic", cache = TRUE)
}

# See `.psis_result()`.
loo.brma <- function(x, unit = "estimate", ...) {
  .score(x, unit, "loo", list(...))
}

# See `.psis_result()` for WAIC.
waic.brma <- function(x, unit = "estimate", ...) {
  .analysis(x)
  .no_dots(...)
  .score(x, unit, "waic")
}

# See `.psis_result()` for normalized draw weights.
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

# See `.score_target()` for comparability.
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

# See `.score_target()` for paired score comparisons.
loo_compare.brma <- function(x, ..., unit = "estimate") {
  .analysis(x)
  loo::loo_compare(.comparable_scores(c(list(x), list(...)), unit))
}

# See `.score_target()` for paired score comparisons.
loo_compare.RoBMA_loo <- function(x, ..., unit = "estimate") {
  target <- attr(x, "RoBMA_target", exact = TRUE)
  if (missing(unit) && !is.null(target)) {
    if (is.null(target$unit)) .invalid("Compare scores on the same outcome data with declared targets.")
    unit <- target$unit
  }
  loo::loo_compare(.comparable_scores(c(list(x), list(...)), unit))
}

# MODEL AND ESTIMAND: ask the maintainer before changing them, and record the decision in
# BayesToolsVerse (.agents/decisions/). The computation may change if it still returns the
# same quantities.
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
#' * `tests/testthat/test-maths-m1-reference.R`
#'
#' @param x,... Fitted models or compatible scores after the first fit.
#' @param unit Deletion unit.
#' @param method Weight criterion.
#' @param optim_method,optim_control Optimizer settings.
#' @param BB,BB_n,alpha Bootstrap switch, repetitions and concentration.
#' @param r_eff_list,cores Compatibility inputs unused for stored scores.
#' @return Named predictive weights.
#' @noRd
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
nobs.brma <- function(object, ...) {
  a <- .analysis(object)
  .no_dots(...)
  .observation_count(a)
}

# See `.score_target()` for the pointwise matrix.
logLik.brma <- function(object, unit = "estimate", ...) {
  values <- log_lik(object, unit = unit, ...)
  class(values) <- c("logLik.brma", class(values))
  values
}

print.logLik.brma <- function(x, ...) {
  cat(sprintf("%d*%d pointwise log-likelihood matrix\n", nrow(x), ncol(x)))
  invisible(x)
}

AIC.brma <- function(object, ..., k = 2) {
  .analysis(object)
  .invalid("AIC() is not defined for brma objects. Use loo() or waic() for predictive assessment.")
}

BIC.brma <- function(object, ...) {
  .analysis(object)
  .invalid("BIC() is not defined for brma objects. Use loo() or waic() for predictive assessment.")
}

# Model odds compare the same observations under independent model fits.
# A repeated bridge retains every paired estimate, separate from the
# difference of the two per-model medians.
# See `bf.brma()` for joint evidence inputs.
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

# MODEL AND ESTIMAND: ask the maintainer before changing them, and record the decision in
# BayesToolsVerse (.agents/decisions/). The computation may change if it still returns the
# same quantities.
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
#' @noRd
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

bayes_factor.brma <- bf.brma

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

as.data.frame.bf.brma <- function(x, row.names = NULL, optional = FALSE, ...) {
  NextMethod("as.data.frame")
}

# See `bf.brma()` for normalization of model probabilities.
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
