# The shared normal effect of a cluster is integrated out of products of row
# densities. Each set of rows has its own integral and its own nodes.
# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Averaging over the effect of a cluster
#'
#' `log_lik.brma()` uses these integrals to delete clusters and estimates of count models and of selection models whose
#' publication depends on each estimate alone. `.cluster_terms()` has the closed form without selection.
#'
#' @section Model and estimand of scores averaged over the cluster effect:
#' Given global parameters, draw \eqn{Z_g\sim N(0,1)} independently per cluster. The mean of row \eqn{i} is
#' \eqn{m_i+b_i Z_g} with \eqn{b_i=\tau_i\sqrt\rho} and its within SD is \eqn{\tau_i\sqrt{1-\rho}}. Other selection models
#' with one random intercept on which publication is conditioned have their own SDs of this effect and of the remaining
#' effects, and its groups instead of the clusters.
#' Let \eqn{l_i(z)} be the log likelihood of the row at this mean, including its weight \eqn{w_i} as a power.
#' For counts it is `.pair_marginal()`, which integrates the pair's midpoint and deviation. For normal outcomes with
#' density \eqn{f_i=N(m_i+b_i z,v_i)} and reporting weight \eqn{h_i} (one for exempt rows),
#' \deqn{l_i(z)=w_i[\log f_i(y_i)+\log h_i(y_i)-\log E_{f_i}h_i(Y_i)].}
#' For a set \eqn{A} of rows of one cluster define
#' \deqn{I(A)=\log\int\varphi(z)\exp\left[\sum_{i\in A}l_i(z)\right]\,dz,\qquad I(\emptyset)=0.}
#' Deleting cluster \eqn{g} has the score \eqn{\log p(y_g\mid\theta)=I(g)}. Deleting estimate \eqn{i} has the score
#' \eqn{\log p(y_i\mid y_{g\setminus i},\theta)=I(g)-I(g\setminus i)}.
#'
#' @section Derivation:
#' 1. To choose nodes, approximate the effect summaries `y` by independent normals given \eqn{z}, with `variance`
#'    \eqn{v_i=(1-\rho)\tau_i^2+se_i^2}. The quadratic in \eqn{z} is \eqn{z^2+\sum_{i\in A} w_i(y_i-m_i-b_i z)^2/v_i}.
#'    Equating coefficients with \eqn{q(z-c)^2} gives `precision` and `mode`
#'    \deqn{q=1+\sum_{i\in A}w_i b_i^2/v_i,\qquad c=q^{-1}\sum_{i\in A}w_i b_i(y_i-m_i)/v_i.}
#' 2. With `width` \eqn{d=1/\sqrt q}, substitute \eqn{z=c+dt}. At each node add the log likelihoods of the rows and
#'    \eqn{\log\varphi(z)}. Add the `.hermite_rule()` log offset, sum on the probability scale and add \eqn{\log d} for
#'    the Jacobian.
#' 3. Accept when successive rules agree within \eqn{10^{-5}} log units for every draw and set. Otherwise signal
#'    integration failure.
#' 4. The effect given the other rows has a density proportional to \eqn{\varphi(z)\exp[\sum_{j\in g\setminus i}l_j(z)]}.
#'    `summary` averages the predictive law of row \eqn{i} over it: means, second moments and both tails. These
#'    averages come from the nodes of \eqn{I(g\setminus i)} and have to agree within \eqn{10^{-4}}.
#'
#' @section What must not change:
#' A single node applies to all rows of a set. The approximate effect summaries only locate the nodes. Each set has its
#' own nodes, because one precise estimate can determine the effect and its deletion then leaves a much wider law.
#' The weight is a power of the normalized row likelihood. The predictive law of a new row has no power.
#'
#' @section Decisions:
#' `2027-01-01-loo-averages-over-effects`, `2026-10-26-weighted-cluster-loo`
#'
#' @section Checks:
#' * `tests/testthat/test-cluster.R`
#' * `tests/testthat/test-loo-effects.R`
#'
#' @param a Prepared analysis with cluster indices.
#' @param deleted Number of the deleted set of each estimate. `NULL` deletes single estimates.
#' @return Log scores by draw and deleted set.
#' @noRd
.effect_scores <- function(a, deleted = NULL) {
  clusters <- .cluster_rows(a)
  source <- .effect_source(a)
  whole <- .effect_integral(source, clusters)$value
  if (is.null(deleted)) deleted <- seq_along(a$y)
  # A set can have estimates of several clusters, and a cluster those of several sets.
  parts <- do.call(rbind, lapply(seq_along(clusters), function(g) cbind(g, unique(deleted[clusters[[g]]]))))
  others <- Map(function(g, d) clusters[[g]][deleted[clusters[[g]]] != d], parts[, 1L], parts[, 2L])
  score <- whole[, parts[, 1L], drop = FALSE]
  some <- lengths(others) > 0L
  if (any(some)) score[, some] <- score[, some] - .effect_integral(source, others[some])$value
  unname(t(rowsum(t(score), parts[, 2L])))
}

.cluster_rows <- function(a) {
  group <- .averaged_group(a)
  unname(split(seq_along(group), factor(group, unique(group))))
}

.cluster_others <- function(a, clusters = .cluster_rows(a)) {
  group <- .averaged_group(a)
  group <- match(group, unique(group))
  lapply(seq_along(group), function(i) setdiff(clusters[[group[i]]], i))
}

# Predictive moments and tails of each estimate given the other estimates of
# its cluster. See `.effect_scores()` for the model and derivation.
.effect_moments <- function(a, values = a$y) {
  source <- .effect_source(a)
  # Moments are in units of the SD without the other estimates.
  unit <- sqrt(source$variance + source$between^2)
  law <- function(i, location) {
    sd <- sqrt(source$variance[, i])
    if (!.selected(a) || a$bias$exempt[i]) {
      z <- (values[i] - location) / sd
      moments <- cbind(location, sd^2)
      tails <- cbind(stats::pnorm(z), stats::pnorm(-z))
    } else {
      sign <- a$bias$sign
      step <- .selection_step(sign * location, sd, a$se[i] * a$bias$z, source$omega, sign * values[i])
      moments <- cbind(sign * step$mean, step$variance)
      tails <- exp(cbind(step$lower, step$upper) - step$log_mass)
      if (sign == -1) tails <- tails[, 2:1, drop = FALSE]
    }
    center <- (moments[, 1L] - source$location[, i]) / unit[, i]
    cbind(center, center^2 + moments[, 2L] / unit[, i]^2, tails)
  }
  part <- .effect_integral(source, .cluster_others(a), law)$summary
  part <- lapply(1:4, function(j) matrix(part[, , j], nrow(unit)))
  list(mean = source$location + unit * part[[1L]], variance = unit^2 * (part[[2L]] - part[[1L]]^2), integrated = TRUE,
       cdf = part[[3L]], log_lower = log(part[[3L]]), log_upper = log(part[[4L]]))
}

# Row likelihoods as a function of the location.
# See `.effect_scores()` for the model and derivation.
.effect_source <- function(a) {
  tau <- .tau_draws(a)
  if (is.null(a$selection)) {
    within <- .within(a, a$draws, tau)
    between <- tau * sqrt(.between_share(a, a$draws))
  } else {
    frame <- .selection_frame(a, a$draws, .location(a), tau)
    # SDs of the random effects of each row
    sds <- function(source) {
      total <- matrix(0, nrow(tau), ncol(tau))
      for (l in seq_along(source$kernels)) {
        total <- total + source$weights[, l] * source$roots[[source$index[l]]]^2 * rep(diag(source$kernels[[l]]), each = nrow(tau))
      }
      sqrt(total)
    }
    within <- sds(frame$cov)
    between <- sds(frame$retained_cov)
  }
  storage.mode(within) <- "double"
  power <- .case_power(a)
  out <- list(y = a$y, location = .observed_location(a, .location(a)), within = within, power = power,
              between = between, variance = sweep(within^2, 2L, a$se^2, "+"))
  if (a$family != "normal") {
    profiles <- lapply(seq_along(a$y), function(i) .pair_profile(a, i))
    out$rows <- function(i, location, within) {
      sweep(.Call(C_rm_pair_profile_scores, location, within, profiles[i]), 2L, power[i], "*")
    }
    return(out)
  }
  b <- a$bias
  out$omega <- a$draws[, sprintf("omega[%d]", seq_len(length(b$cuts) - 1L)), drop = FALSE] + 0
  out$rows <- function(i, location, within) {
    part <- list(y = a$y[i], se = a$se[i], weights = if (!is.null(a$weights)) a$weights[i], bias = b)
    part$bias$exempt <- b$exempt[i]
    part$bias$region <- b$region[i]
    .normal_conditional(part, out$omega, location, within)
  }
  out
}

# `sets` lists rows of one cluster each. `law` gives the predictive law of row
# i at a location, for sets that leave out row i.
# See `.effect_scores()` for the model and derivation.
.effect_integral <- function(source, sets, law = NULL) {
  n <- nrow(source$location)
  value <- matrix(0, n, length(sets))
  summary <- if (!is.null(law)) array(0, c(n, length(sets), 4L))
  # Parts of the sets bound the draws x rows matrices.
  size <- pmax(lengths(sets), 1L)
  for (use in split(seq_along(sets), ceiling(cumsum(size) * n / 2e6))) {
    row <- unlist(sets[use])
    set <- rep(seq_along(use), lengths(sets[use]))
    total <- function(x) {
      out <- matrix(0, n, length(use))
      if (length(row)) out[, unique(set)] <- t(rowsum(t(x), set, reorder = FALSE))
      out
    }
    center <- source$location[, row, drop = FALSE]
    within <- source$within[, row, drop = FALSE]
    between <- source$between[, row, drop = FALSE]
    # The Gaussian working model only places the nodes.
    loading <- sweep(between / source$variance[, row, drop = FALSE], 2L, source$power[row], "*")
    precision <- 1 + total(loading * between)
    mode <- total(loading * (rep(source$y[row], each = n) - center)) / precision
    width <- 1 / sqrt(precision)
    integrate <- function(rule) {
      sum <- NULL
      for (t in seq_len(nrow(rule))) {
        z <- mode + width * rule[t, 1L]
        rows <- if (length(row)) source$rows(row, center + between * z[, set, drop = FALSE], within) else center
        term <- total(rows) + stats::dnorm(z, log = TRUE) + rule[t, 2L]
        if (is.null(sum)) {
          sum <- term
          if (!is.null(law)) average <- array(0, c(dim(z), 4L))
        } else sum <- .log_pair_sum(sum, term)
        if (is.null(law)) next
        share <- exp(term - sum)
        for (j in seq_along(use)) {
          i <- use[j]
          at <- law(i, source$location[, i] + source$between[, i] * z[, j])
          average[, j, ] <- average[, j, ] + share[, j] * (at - average[, j, ])
        }
      }
      list(value = sum + log(width), average = if (!is.null(law)) average)
    }
    last <- NULL
    for (rule in .paired_rules[-1L]) {
      now <- integrate(rule)
      if (!is.null(last)) {
        poor <- !(abs(now$value - last$value) <= 1e-5)
        if (!is.null(law)) poor <- poor | rowSums(!(abs(now$average - last$average) <= 1e-4), dims = 2L) > 0
        if (!any(poor)) break
      }
      last <- now
    }
    if (any(poor)) {
      bad <- which(poor, arr.ind = TRUE)[1L, ]
      stop(errorCondition(sprintf("The integral over the effect of a cluster did not converge for draw %d and integral %d.",
                                  bad[1L], use[bad[2L]]), class = "RoBMA_cluster_integration_error", call = NULL))
    }
    value[, use] <- now$value
    if (!is.null(law)) summary[, use, ] <- now$average
  }
  list(value = value, summary = summary)
}
