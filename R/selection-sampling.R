# Deletion scores of selection models that condition on the sampling errors, averaged over the random effects of the deleted estimates

# The analysis at some of its draws
.at_rows <- function(a, draws) {
  view <- if (is.environment(a)) as.list.environment(a, all.names = TRUE) else a
  view$draws <- a$draws[draws, , drop = FALSE]
  view
}

# The random effects on which publication is conditioned: those that estimates share, and the sums over the `alone` effects of single estimates
# See `.sampling_scores()` for the model and derivation.
.sampling_sources <- function(a, frame) {
  n <- nrow(a$draws)
  k <- length(a$y)
  sources <- .retained_sources(a$selection, frame)
  sources <- sources[colSums(.active_sources(sources, n)$use) > 0]
  alone <- vapply(sources, function(x) all(vapply(x$kernels, function(K) all(K[row(K) != col(K)] == 0), TRUE)), TRUE)
  variance <- effect <- matrix(0, n, k)
  for (x in sources[alone]) {
    variance <- variance + tcrossprod(x$weights, matrix(vapply(x$kernels, diag, numeric(k)), k)) * x$root^2
    effect <- effect + x$effect
  }
  list(shared = sources[!alone], variance = variance, effect = effect)
}

# The likelihood of the estimates given the shared effects, in the form of `.effect_law()`. The errors include the effects of single estimates.
# An uncorrelated error of an estimate that is selected alone is part of its law. The others keep their sampled values.
# See `.sampling_scores()` for the model and derivation.
.sampling_law <- function(a, frame, sources) {
  s <- a$selection
  n <- nrow(a$draws)
  k <- length(a$y)
  G <- frame$G
  variance <- matrix(0, n, k)
  for (l in seq_along(G$kernels)) variance <- variance + G$weights[, l] * G$roots[[G$index[l]]]^2 * rep(diag(G$kernels[[l]]), each = n)
  alone <- replace(logical(k), unlist(s$partition[lengths(s$partition) == 1L]), TRUE) & colSums(s$known != 0) <= 1
  error <- frame$sampled_error + sources$effect
  own <- matrix(0, n, k)
  own[, alone] <- sweep(sources$variance, 2L, diag(s$known), "+")[, alone]
  location <- frame$location
  location[, alone] <- location[, alone] - error[, alone]
  list(a = a, n = n, k = k, y = a$y, power = rep(1, k), location = location, within = sqrt(variance), own = sqrt(own), error = numeric(k),
       sources = sources$shared, variance = variance + own, omega = a$draws[, sprintf("omega[%d]", seq_len(ncol(s$ranks))), drop = FALSE] + 0,
       selected = TRUE, events = s$partition, event_of = rep(seq_along(s$partition), lengths(s$partition))[order(unlist(s$partition))],
       covariance = G, conditioned = list(rows = which(!alone), known = s$known, sampled = frame$sampled_error, error = error, extra = sources$variance),
       cache = new.env(parent = emptyenv()))
}

# The law for a deleted set without the sampled errors of its estimates, which have a normal law given the other errors: `joint` has its Cholesky factors
# See `.sampling_scores()` for the model and derivation.
.without_errors <- function(law, deleted) {
  given <- law$conditioned
  rows <- intersect(deleted, given$rows)
  if (!length(rows)) return(law)
  others <- setdiff(given$rows, rows)
  part <- .regression(given$known[c(rows, others), c(rows, others), drop = FALSE], seq_along(rows))
  law$location[, rows] <- law$location[, rows] - given$error[, rows] + tcrossprod(given$sampled[, others, drop = FALSE], part$coefficient)
  root <- array(0, c(law$n, length(rows), length(rows)))
  for (j in seq_along(rows)) for (i in j:length(rows)) {
    v <- part$variance[i, j] + if (i == j) given$extra[, rows[i]] else numeric(law$n)
    for (l in seq_len(j - 1L)) v <- v - root[, i, l] * root[, j, l]
    root[, i, j] <- if (i == j) sqrt(pmax(v, 0)) else ifelse(root[, j, j] > 0, v / root[, j, j], 0)
  }
  law$joint <- list(rows = rows, root = root, variance = part$variance)
  law
}

# Average of `evaluate(draw, location)` over the effects of estimate i given the other `rows`. Each of its columns has their likelihood as a factor.
# See `.effect_scores()` for the model and derivation.
.average_rest <- function(law, directions, rows, i, evaluate, draws) {
  rest <- setdiff(rows, i)
  size <- dim(directions$loadings)
  if (!size[3L]) return(evaluate(draws, directions$base))
  columns <- function(weights) if (is.matrix(weights)) weights[, c(rep(1L, 6L), seq_len(ncol(weights))[-1L]), drop = FALSE] else weights
  sites <- if (!length(rest)) {
    list(residual = matrix(0, size[1L], 1L), loadings = array(0, c(size[1L], 1L, size[3L])), weights = 0)
  } else if (size[3L] > 1L) .effect_sites(law, directions, rows, rest, draws) else
    c(.standardized_rows(law, directions, rows, rest, draws), list(weights = law$power[rows] * (rows %in% rest)))
  used <- apply(directions$loadings != 0, 2:3, any)
  out <- BayesTools::bt_averaged_loglik(function(z, draw) {
    evaluate(draws[draw], .Call(C_rm_effect_locations, directions$base, directions$loadings, used, draw, z))
  }, sites$residual, sites$loadings, columns(sites$weights), isTRUE(sites$search) | .partial_gain(law, i, draws) > if (size[3L] > 1L) 0 else 10)
  law$cache$unresolved <- max(law$cache$unresolved, mean(rowSums(out$error > .1) > 0))
  out$values
}

# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Deletion of estimates given sampled errors
#'
#' Computes the density, tails and moments used by `.selection_deletion()` if publication conditions on the sampling errors.
#'
#' @section Model and estimand of sampling-conditioned scores:
#' At fixed parameters write \eqn{Y=m+x+e+u} with independent normal sources: effects \eqn{x} on which publication is conditioned,
#' sampling errors \eqn{e\sim N(0,V)} and effects \eqn{u\sim N(0,G)}. Given \eqn{x} and \eqn{e} the law of \eqn{Y} has the publication
#' weight \eqn{W(Y)/A(x+e)}, \eqn{A(x+e)=E_uW(m+x+e+u)}. The target for a deleted set \eqn{D} is
#' \eqn{p(y_D|y_{-D},c)}, averaged over \eqn{u}, over \eqn{e_D} and over all effects \eqn{x_D} of the deleted estimates. The context
#' \eqn{c} has the part of the other effects that is independent of \eqn{x_D}, and the errors of other estimates as in step 2.
#'
#' @section Derivation:
#' 1. If no estimates share an effect \eqn{x}, `.sampling_deletion()` integrates the errors, which include the effects of single estimates.
#'    The other steps are for shared effects. At draws with equal weights, or with \eqn{G=0} for the eligible estimates, so that
#'    \eqn{W(Y)=A(x+e)}, the normal law \eqn{Y\sim N(m,X+V+G)} without \eqn{x} and \eqn{e} gives the score.
#' 2. Effects of single estimates belong to their errors: \eqn{V} gets their variance on its diagonal. An error that is uncorrelated with the
#'    others, of an estimate that is selected alone, appears in one factor of the likelihood only. `.sampling_law()` averages that factor over it:
#'    \deqn{L_i(x)=\int N(e;0,V_{ii})\,N(y_i;m_i+x_i+e,G_{ii})\,\frac{w(y_i)}{A_i(x_i+e)}\,de.}
#'    The errors of other estimates in joint events or with correlated errors keep their sampled values.
#' 3. Given \eqn{e_R} of the other estimates, \eqn{e_D\sim N(V_{DR}V_{RR}^+e_R,\,V_{DD}-V_{DR}V_{RR}^+V_{RD})}. `.without_errors()` replaces
#'    the sampled \eqn{e_D} by this mean and adds the columns of the Cholesky factor to the loadings of the effects.
#' 4. The likelihood is then that of `.effect_scores()` with \eqn{G} as the covariance of an event, and its integrals apply.
#'
#' @section What must not change:
#' All effects of the deleted estimates are averaged, on which publication is conditioned or not. The normalizer depends on the errors, so its
#' reciprocal is inside the averages.
#'
#' @section Decisions:
#' `2027-01-01-loo-averages-over-effects`
#'
#' @section Checks:
#' * `tests/testthat/test-loo-random-effects.R`
#' * `tests/testthat/test-cluster.R`
#'
#' @param a Prepared analysis with conditioned sampling errors.
#' @param values Values of the deleted estimates for the tails.
#' @param score_only Skip moments and tails.
#' @return Per-draw log scores with predictive summaries by estimate.
#' @noRd
.sampling_scores <- function(a, values = a$y, score_only = FALSE) {
  frame <- .selection_frame(a, a$draws, .location(a), .tau_draws(a))
  sources <- .sampling_sources(a, frame)
  if (!length(sources$shared)) return(.sampling_deletion(a, frame, values, score_only, sources))
  tilted <- .selection_tilt(a, frame)
  fields <- c("mean", "variance", "log_score", "cdf", "log_lower", "log_upper")
  out <- lapply(stats::setNames(nm = fields), function(field) matrix(NA_real_, nrow(a$draws), length(a$y)))
  if (any(!tilted)) {
    view <- .at_rows(a, !tilted)
    part <- if (is.null(a$mv)) .cluster_terms(view, "estimate", FALSE) else .mv_terms(view, view$draws, .location(view), .tau_draws(view), "estimate")
    sd <- sqrt(part$variance)
    z <- (rep(values, each = nrow(sd)) - part$mean) / sd
    part <- c(part[c("mean", "variance")], list(log_score = stats::dnorm(z, log = TRUE) - log(sd), cdf = stats::pnorm(z),
              log_lower = stats::pnorm(z, log.p = TRUE), log_upper = stats::pnorm(-z, log.p = TRUE)))
    for (field in fields) out[[field]][!tilted, ] <- part[[field]]
  }
  if (any(tilted)) {
    view <- .at_rows(a, tilted)
    frame <- .selection_frame(view, view$draws, .location(view), .tau_draws(view))
    law <- .sampling_law(view, frame, .sampling_sources(view, frame))
    part <- .estimate_scores(law, if (!score_only) values)
    # The scores are those of the observed estimates.
    part <- c(part$moments, list(log_score = if (identical(values, a$y)) part$score))
    for (field in intersect(fields, names(part))) out[[field]][tilted, ] <- part[[field]]
  }
  c(out, list(integrated = TRUE))
}
