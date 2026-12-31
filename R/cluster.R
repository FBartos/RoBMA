# Each cluster contributes a product conditional on one new standard Normal
# deviate. All its members share that deviate even when the row SDs differ.
# Across clusters each univariate integral is independent. A column per
# cluster lets a single native call evaluate every pair at a given node.
# MODEL AND ESTIMAND: ask the maintainer before changing them, and record the decision in
# BayesToolsVerse (.agents/decisions/). The computation may change if it still returns the
# same quantities.
#' Deleting a count cluster
#'
#' `log_lik.brma()` uses this integral for a new cluster of pairs.
#'
#' @section Model and estimand of the cluster score:
#' Given global parameters, draw \eqn{Z_g\sim N(0,1)} independently per cluster.
#' For total SD \eqn{\tau_i} and between share \eqn{\rho}, the mean of pair \eqn{i} is
#' \eqn{m_i+b_i Z_g} with \eqn{b_i=\tau_i\sqrt\rho} and its within SD is
#' \eqn{\tau_i\sqrt{1-\rho}}. Let \eqn{l_i(z)} be `.pair_marginal()` at this
#' mean, integrating the pair's midpoint and deviation. The target is
#' \deqn{\ell_g=\log\int\varphi(z)\exp\left[\sum_{i\in g}l_i(z)\right]\,dz.}
#'
#' A direct Gaussian call instead uses `.normal_conditional()`. Given
#' \eqn{z}, write \eqn{f_i=N(m_i+b_i z,v_i)} for the observation law
#' and \eqn{h_i} for its reporting weight (one for exempt or unselected
#' rows). Normalizing before raising to the power gives
#' \deqn{l_i(z)=w_i[\log f_i(y_i)+\log h_i(y_i)-\log E_{f_i}h_i(Y_i)].}
#' The integral averages products of powered factors over a fresh effect.
#' Public selection scores use `.selection_cluster_score()`. The default
#' product rule holds the fitted cluster effect fixed and sums the powered
#' row log scores. Other plans condition on or integrate random sources
#' as declared. Crossing best-rule events retain outside ranks, and
#' sampling-conditioned deletion integrates the deleted sampling errors.
#'
#' @section Derivation:
#' 1. To choose nodes, approximate the effect summaries `y` by independent
#'    normals given \eqn{z}, with `variance` \eqn{v_i=(1-\rho)\tau_i^2+se_i^2}.
#'    The quadratic in \eqn{z} is \eqn{z^2+\sum_i w_i(y_i-m_i-b_i z)^2/v_i}.
#'    Equating coefficients with \eqn{q(z-c)^2} gives `precision` and `mode`
#'    \deqn{q=1+\sum_{i\in g}w_i b_i^2/v_i,\qquad c=q^{-1}\sum_{i\in g}w_i b_i(y_i-m_i)/v_i.}
#' 2. With `width` \eqn{d=1/\sqrt q}, substitute \eqn{z=c+dt}. At each node
#'    `score` adds the true conditional log scores and \eqn{\log\varphi(z)}.
#'    Add the `.hermite_rule()` log offset, sum on the probability scale
#'    and add \eqn{\log d} to the log sum for the Jacobian.
#' 3. Accept when successive rules agree within \eqn{10^{-5}} log units for
#'    every draw and cluster. Otherwise signal integration failure.
#'
#' @section What must not change:
#' A single node applies to all members. The approximate effect summaries
#' only locate the nodes. Selection and ordinary Gaussian scores have separate dispatch.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' * `tests/testthat/test-cluster.R`
#'
#' @param a Prepared analysis with cluster indices.
#' @return Log scores by draw and cluster in order of first appearance.
#' @noRd
.new_cluster_scores <- function(a) {
  group <- a$cluster
  accumulate <- function(x) t(rowsum(t(x), group, reorder = FALSE))
  tau <- .tau_draws(a)
  within <- .within(a, a$draws, tau)
  between <- tau * sqrt(.between_share(a, a$draws))
  mu <- .observed_location(a, .location(a))
  # A Gaussian working model only chooses integration locations. In
  # particular, descriptive count corrections never enter the likelihood.
  variance <- sweep(within^2, 2L, a$se^2, "+")
  loading <- sweep(between / variance, 2L, .case_power(a), "*")
  precision <- 1 + accumulate(loading * between)
  mode <- accumulate(loading * sweep(-mu, 2L, a$y, "+")) / precision
  width <- 1 / sqrt(precision)
  score <- function(z) {
    location <- mu + between * z[, group, drop = FALSE]
    rows <- if (a$family == "normal") .normal_conditional(a, a$draws, location, within) else
      .pair_marginal(a, location, within)
    accumulate(rows) + stats::dnorm(z, log = TRUE)
  }
  integrate <- function(rule) {
    value <- NULL
    for (i in seq_len(nrow(rule))) {
      z <- mode + width * rule[i, 1L]
      next_value <- score(z) + rule[i, 2L]
      if (is.null(value)) value <- next_value else {
        value <- pmax(value, next_value) + log1p(exp(-abs(value - next_value)))
      }
    }
    value + log(width)
  }
  last <- NULL
  for (rule in .paired_rules[-1L]) {
    current <- integrate(rule)
    if (!is.null(last)) {
      delta <- abs(current - last)
      if (all(is.finite(delta) & delta <= 1e-5)) return(unname(current))
    }
    last <- current
  }
  bad <- which(!is.finite(delta) | delta > 1e-5, arr.ind = TRUE)[1L, ]
  stop(errorCondition(sprintf("Cluster integration did not converge for cluster %d, draw %d.",
                              bad[2L], bad[1L]), class = "RoBMA_cluster_integration_error", call = NULL))
}
