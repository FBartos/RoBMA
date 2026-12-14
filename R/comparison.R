# Model comparison uses the observed data as the identity of the fitted
# experiment. For predictive scores it additionally needs the deletion unit,
# partition and any latent effects retained by that particular target.
add_waic <- function(object, ...) UseMethod("add_waic")
check_loo <- function(object, ...) UseMethod("check_loo")
loo_compare <- function(x, ...) UseMethod("loo_compare")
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
  labels <- if (unit == "cluster") unique(group) else seq_len(.observation_count(a))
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
  if (!cache) return(result)
  attr(result, "RoBMA_controls") <- controls
  .with_result(object, name, result)
}

add_loo.brma <- function(object, unit = "estimate", r_eff = NULL, parallel = FALSE, ...) {
  .analysis(object)
  .no_dots(...)
  .score(object, unit, "loo", list(r_eff = r_eff, parallel = parallel), cache = TRUE)
}

add_waic.brma <- function(object, unit = "estimate", ...) {
  .analysis(object)
  .no_dots(...)
  .score(object, unit, "waic", cache = TRUE)
}

loo.brma <- function(x, unit = "estimate", ...) {
  .score(x, unit, "loo", list(...))
}

waic.brma <- function(x, unit = "estimate", ...) {
  .analysis(x)
  .no_dots(...)
  .score(x, unit, "waic")
}

loo_weights.brma <- function(object, unit = "estimate", ...) {
  .analysis(object)
  .no_dots(...)
  if (inherits(unit, c("brma", "loo"))) {
    .invalid("Use loo_model_weights() for predictive weights across models.")
  }
  psis <- loo.brma(object, unit)$psis_object
  stats::weights(psis, log = FALSE, normalize = TRUE)
}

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

loo_compare.brma <- function(x, ..., unit = "estimate") {
  .analysis(x)
  loo::loo_compare(.comparable_scores(c(list(x), list(...)), unit))
}

loo_compare.loo <- function(x, ..., unit = "estimate") {
  if (missing(unit)) unit <- attr(x, "RoBMA_target", exact = TRUE)$unit
  loo::loo_compare(.comparable_scores(c(list(x), list(...)), unit))
}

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

nobs.brma <- function(object, ...) {
  a <- .analysis(object)
  .no_dots(...)
  .observation_count(a)
}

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
.evidence_matrix <- function(models) {
  if (length(models) < 2L) .invalid("Supply at least two fitted models.")
  analyses <- lapply(models, .analysis)
  if (length(unique(vapply(analyses, .outcome_id, ""))) != 1L) {
    .invalid("Compare models fitted to the same outcome data.")
  }
  values <- lapply(analyses, function(a) {
    logml <- a$results[["bridge"]]$logml
    if (is.null(logml)) logml <- a$results[["logml"]]
    if (!length(logml)) .evidence_error("Call add_marglik() on each model before comparing evidence.")
    if (!is.numeric(logml) || any(!is.finite(logml))) .evidence_error("Invalid stored marginal likelihood.")
    logml
  })
  n <- max(lengths(values))
  if (any(lengths(values) != n)) {
    warning("Unequal numbers of marginal likelihoods. Shorter sets of repetitions are recycled.", call. = FALSE)
  }
  list(values = matrix(unlist(lapply(values, rep_len, length.out = n), use.names = FALSE),
                       nrow = n, ncol = length(models)),
       medians = vapply(values, stats::median, numeric(1)))
}

.compare_bf <- function(x1, x2, logarithm, labels) {
  .flag(logarithm, "log")
  if (!inherits(x2, "brma")) .invalid("The second model must be a brma analysis.")
  logml <- .evidence_matrix(list(x1, x2))
  report <- if (logarithm) identity else exp
  value <- report(logml$values[, 1L] - logml$values[, 2L])
  if (length(value) == 1L) return(structure(list(bf = value, log = logarithm), class = "bf_default"))
  structure(list(bf = value, bf_median_based = report(logml$medians[1L] - logml$medians[2L]),
                 log = logarithm), class = c("bf.brma", "bf_bridge_list"), model_names = labels)
}

bf.brma <- function(x1, x2, log = FALSE, ...) {
  .analysis(x1)
  .no_dots(...)
  .compare_bf(x1, x2, log, c(deparse1(substitute(x1)), deparse1(substitute(x2))))
}

bayes_factor.brma <- bf.brma

as.data.frame.bf.brma <- function(x, row.names = NULL, optional = FALSE, ...) {
  .no_dots(...)
  n <- length(x$bf)
  key <- if (x$log) "log_BF" else "BF"
  data.frame(component = rep(c("repetitions", "summary"), c(n, 4L)),
    parameter = c(sprintf("%s[%d]", key, seq_len(n)),
                  paste0(key, c("_median_based", "_minimum", "_maximum", "_IQR"))),
    value = c(x$bf, x$bf_median_based, range(x$bf), stats::IQR(x$bf)),
    row.names = row.names, stringsAsFactors = FALSE)
}

post_prob.brma <- function(x, ..., prior_prob = NULL, model_names = NULL) {
  .analysis(x)
  models <- c(list(x), list(...))
  keep <- vapply(models, inherits, logical(1), "brma")
  if (sum(keep) < 2L) .invalid("Supply at least two fitted brma models.")
  if (any(!keep)) warning("Objects not of class 'brma' are ignored.", call. = FALSE)
  n <- sum(keep)
  logml <- .evidence_matrix(models[keep])$values
  if (is.null(model_names)) {
    expressions <- as.list(substitute(list(x, ...)))[-1L][keep]
    model_names <- vapply(expressions, deparse1, "", USE.NAMES = FALSE)
  }
  if (!is.character(model_names) || anyNA(model_names) || !is.null(dim(model_names)) ||
      length(model_names) != n || any(!nzchar(model_names))) .invalid("Supply one name per model.")
  if (is.null(prior_prob)) prior_prob <- rep(1, n)
  if (!is.numeric(prior_prob) || length(prior_prob) != n || !is.null(dim(prior_prob)) ||
      any(!is.finite(prior_prob) | prior_prob < 0) || !any(prior_prob > 0)) {
    .invalid("Supply one nonnegative finite weight per model, with positive total mass.")
  }
  active <- prior_prob > 0
  probability <- matrix(0, nrow(logml), n, dimnames = list(NULL, make.unique(model_names)))
  for (i in seq_len(nrow(logml))) {
    z <- logml[i, active]
    z <- (z - max(z)) + log(prior_prob[active])
    mass <- exp(z - max(z))
    probability[i, active] <- mass / sum(mass)
  }
  if (nrow(probability) == 1L) probability[1L, ] else probability
}
