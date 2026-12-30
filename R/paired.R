# Probability-normalized Gauss-Hermite rules for a standard Normal.
# The Jacobi recurrence gives the log weights without squaring tiny
# first components of numerically computed eigenvectors.
# MODEL AND ESTIMAND: ask the maintainer before changing them, and record the decision in
# BayesToolsVerse (.agents/decisions/). The computation may change if it still returns the
# same quantities.
#' Standard normal integration nodes and log offsets
#'
#' Used by `.pair_marginal()` and `.new_cluster_scores()`.
#'
#' @section Model and estimand of Gaussian quadrature:
#' For \eqn{Z\sim N(0,1)} with density \eqn{\varphi}, choose nodes and probabilities
#' integrating \eqn{E[f(Z)]} exactly through polynomial degree \eqn{2n-1}.
#' For Lebesgue integrals the required weights are \eqn{w_j/\varphi(x_j)}.
#'
#' @section Derivation:
#' 1. The orthonormal probabilists' Hermite polynomials have \eqn{p_0=1}, \eqn{p_1=x} and
#'    \deqn{\sqrt{i}p_i=xp_{i-1}-\sqrt{i-1}p_{i-2}.}
#'    Thus the zeros `x` of \eqn{p_n} are the eigenvalues of `J+t(J)`.
#' 2. At a zero the eigenvector consists of the first \eqn{n} polynomials.
#'    Its squared normalized first component gives the probability. Telescoping
#'    the differentiated recurrence and using \eqn{p'_n=\sqrt n p_{n-1}} gives
#'    \deqn{w_j^{-1}=\sum_{i=0}^{n-1}p_i(x_j)^2=n p_{n-1}(x_j)^2.}
#' 3. `b` ends at \eqn{p_{n-1}}. Add \eqn{(\log(2\pi)+x_j^2)/2} to `log_weight`.
#'
#' @section What must not change:
#' The tables in `src/hermite.h` store probabilities before this correction.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' * `tests/testthat/test-maths-m1.R`
#'
#' @param n Rule order, at least three.
#' @return Nodes and log offsets in two columns.
#' @noRd
.hermite_rule <- function(n) {
  J <- matrix(0, n, n)
  J[cbind(seq_len(n-1L),2:n)] <- sqrt(seq_len(n-1L))
  x <- eigen(J+t(J), symmetric=TRUE, only.values=TRUE)$values
  a <- rep(1,n)
  b <- x
  for (i in 2:(n-1L)) {
    next_b <- (x*b - sqrt(i-1)*a)/sqrt(i)
    a <- b
    b <- next_b
  }
  log_weight <- -log(n) - 2*log(abs(b))
  cbind(x, log_weight + .5*(log(2*pi) + x^2))
}
.paired_rules <- lapply(c(9L, 15L, 25L, 41L, 67L, 105L), .hermite_rule)

# See `.pair_marginal()` for estimate deletion.
.count_scores <- function(a) {
  tau <- .tau_draws(a)
  location <- .cluster_location(a,a$draws,.location(a),tau)
  .pair_marginal(a, location, .within(a, a$draws, tau))
}

# Gauss-Legendre on (0,1). Integrating in prior probability, rather than
# density times dx, includes the normalization of every truncated law.
# MODEL AND ESTIMAND: ask the maintainer before changing them, and record the decision in
# BayesToolsVerse (.agents/decisions/). The computation may change if it still returns the
# same quantities.
#' Integration over the midpoint prior
#'
#' Builds the grid used by `.midpoint_grid()` for `.pair_marginal()`.
#'
#' @section Model and estimand of the midpoint average:
#' For a shared midpoint \eqn{M} with normalized prior CDF \eqn{F} and powered pair
#' likelihood \eqn{L} integrated over its normal deviation, the score is
#' \eqn{\log E_F[L(M)]}. The probability transform gives
#' \deqn{E_F[L(M)]=\int_0^1 L(F^{-1}(u))\,du.}
#'
#' @section Derivation:
#' 1. `current` is the Legendre polynomial \eqn{P_n} from the three-term recurrence.
#'    Newton steps `change` locate its roots \eqn{x_j} using
#'    \deqn{P'_n(x)=n[P_{n-1}(x)-xP_n(x)]/(1-x^2).}
#'    Mapping \eqn{[-1,1]} to \eqn{[0,1]} halves each Gauss weight, giving
#'    \deqn{u_j=(1+x_j)/2,\qquad w_j=1/[(1-x_j^2)P'_n(x_j)^2].}
#' 2. Only gamma, lognormal and inverse-gamma priors retry unresolved
#'    integrals with \eqn{v=\sin^2(\pi u/2)} and weights multiplied by
#'    \eqn{dv/du=(\pi/2)\sin(\pi u)}. `BayesTools::bt_quantile()` gets
#'    `law` and the resulting probabilities. Binomial nodes then take the
#'    logit for evaluation. Both transformations after quadrature simply
#'    evaluate the integrand at the mapped point.
#' 3. `.midpoint_average()` accumulates \eqn{\log\sum_j w_j L(M_j)} in log space.
#'    `.midpoint_grid()` requires two successive absolute log changes at most
#'    \eqn{10^{-6}} per draw and estimate, or reports failure.
#'
#' @section What must not change:
#' The quantiles already include truncation. Never multiply by a second prior density.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' * `tests/testthat/test-midpoint-grid.R`
#'
#' @param n Number of Legendre nodes.
#' @return Prior probabilities and normalized weights.
#' @noRd
.midpoint_rule <- function(n) {
  x <- cos(pi * (seq_len(n) - .25) / (n + .5))
  for (iteration in 1:10) {
    previous <- rep(1, n)
    current <- x
    for (j in 2:n) {
      next_value <- ((2*j - 1) * x * current - (j - 1) * previous) / j
      previous <- current
      current <- next_value
    }
    derivative <- n * (previous - x * current) / (1 - x^2)
    change <- current / derivative
    if (max(abs(change)) < 1e-15) break
    x <- x - change
  }
  weight <- 1 / ((1 - x^2) * derivative^2)
  if (max(abs(change)) >= 1e-15 || abs(sum(weight)-1) > 1e-10) {
    stop("Unable to construct the midpoint quadrature rule.", call. = FALSE)
  }
  list(probability = (1 + x)/2, weight = weight)
}
.midpoint_rules <- lapply(c(30L, 50L, 75L, 100L, 150L, 200L, 300L, 450L,
                            600L, 800L, 1000L, 1200L), .midpoint_rule)

.midpoint_failure <- function(bin, j, draw, changes, reason = "grid_nonconvergence") {
  message <- if (reason == "grid_nonconvergence") {
    sprintf("The midpoint grid did not converge for estimate %d, draw %d. Inspect the midpoint prior and arm counts.", j, draw)
  } else sprintf("Count integration did not converge for estimate %d, draw %d.", j, draw)
  stop(errorCondition(message, call = NULL,
    class = c(if (reason == "grid_nonconvergence") "RoBMA_glmm_grid_nonconvergence",
              "RoBMA_count_integration_error", "RoBMA_glmm_numerical_error"),
    outcome_type = if (bin) "bin" else "pois", method = if (reason == "grid_nonconvergence") "grid" else "adaptive",
    reason = reason, observation = j, draw = draw, nuisance_changes = changes))
}

# See `.midpoint_rule()` for the probability transform.
.midpoint_nodes <- function(law, rule, bin, endpoints) {
  u <- rule$probability
  w <- rule$weight
  if (endpoints) {
    w <- w * (pi/2) * sin(pi*u)
    u <- sin((pi/2)*u)^2
  }
  x <- BayesTools::bt_quantile(law, u)
  if (bin) x <- stats::qlogis(x)
  list(node = x, log_weight = log(w))
}

# The native one-dimensional rule integrates the shared Normal effect
# conditionally at every midpoint. Integrate both powered arm likelihoods
# together before averaging over the (unpowered) midpoint prior.
# See `.midpoint_rule()` for the weighted sum.
.midpoint_average <- function(mu, sigma, row, nodes, bin) {
  total <- matrix(-Inf, length(mu), 1L)
  for (i in seq_along(nodes$node)) {
    x <- nodes$node[i]
    if (!is.finite(x)) return(rep(NA_real_, length(mu)))
    # In a Poisson pair the sum of rates is at least twice the geometric
    # mean. An unrepresentable geometric mean gives zero representable
    # likelihood at every value of the shared effect.
    if (!bin && x + mean(log(row[1L, 3:4])) + log(row[1L,5]) > log(.Machine$double.xmax)) next
    current <- .Call(C_rm_pair_scores, mu, sigma, row, c(as.numeric(bin), 1, x, 0, 0), .paired_rules)
    value <- current + nodes$log_weight[i]
    total <- pmax(total, value) + log1p(exp(-abs(total - value)))
  }
  as.numeric(total)
}

# See `.midpoint_rule()` for refinement.
.midpoint_grid <- function(law, bin, location, within, input, rules = .midpoint_rules) {
  result <- matrix(NA_real_, nrow(location), ncol(location))
  rows <- seq_len(nrow(location))
  # Reuse prior quantiles across observations. Focus subsequent refinements
  # on rows whose own last two log scores have yet to stabilize.
  grids <- vector("list", length(rules))
  endpoint_grids <- vector("list", length(rules))
  retry <- law$distribution %in% c("gamma", "lognormal", "invgamma")
  for (j in seq_len(ncol(location))) {
    constant <- all(location[,j] == location[1L,j]) && all(within[,j] == within[1L,j])
    active <- if (constant) 1L else rows
    for (endpoints in if (retry) c(FALSE, TRUE) else FALSE) {
      previous <- rep(NA_real_, nrow(location))
      delta <- rep(Inf, nrow(location))
      for (k in seq_along(rules)) {
        if (endpoints) {
          if (is.null(endpoint_grids[[k]])) endpoint_grids[[k]] <- .midpoint_nodes(law, rules[[k]], bin, TRUE)
          nodes <- endpoint_grids[[k]]
        } else {
          if (is.null(grids[[k]])) grids[[k]] <- .midpoint_nodes(law, rules[[k]], bin, FALSE)
          nodes <- grids[[k]]
        }
        value <- .midpoint_average(location[active,j,drop=FALSE], within[active,j,drop=FALSE],
                                   input[j,,drop=FALSE], nodes, bin)
        change <- abs(value - previous[active])
        change[!is.finite(change)] <- Inf
        changes <- cbind(change, delta[active])
        accepted <- change <= 1e-6 & delta[active] <= 1e-6
        result[active[accepted],j] <- value[accepted]
        delta[active] <- change
        previous[active] <- value
        active <- active[!accepted]
        if (!length(active)) break
      }
      if (!length(active)) break
    }
    if (length(active)) .midpoint_failure(bin, j, active[1L], changes[which(!accepted)[1L], ])
    if (constant) result[,j] <- result[1L,j]
  }
  result
}

# MODEL AND ESTIMAND: ask the maintainer before changing them, and record the decision in
# BayesToolsVerse (.agents/decisions/). The computation may change if it still returns the
# same quantities.
#' Deletion score for a pair of counts
#'
#' `.count_scores()` retains the fitted cluster shift when present.
#' `.new_cluster_scores()` supplies a fresh shared shift instead.
#'
#' @section Model and estimand of the powered pair:
#' At a given draw let \eqn{\theta=m+sZ}, \eqn{Z\sim N(0,1)}, with `location`
#' \eqn{m} and `within` SD \eqn{s}. Independently draw one midpoint \eqn{M} from
#' `midpoint`. Write \eqn{x=\mathrm{logit}(M)} for binomial data and \eqn{x=M}
#' for Poisson log rates. Given these variables the arms are independent,
#' with \eqn{\eta_1=x+\theta/2}, \eqn{\eta_2=x-\theta/2}. For totals or exposures
#' \eqn{n_j} their masses are respectively
#' \deqn{f_j={n_j\choose y_j}\frac{\exp(y_j\eta_j)}{(1+\exp\eta_j)^{n_j}},\qquad f_j=\frac{\exp[-n_j e^{\eta_j}](n_j e^{\eta_j})^{y_j}}{y_j!}.}
#' The row contributes \eqn{\log E_{M,Z}[(f_1 f_2)^w]} with likelihood power \eqn{w}.
#'
#' @section Derivation:
#' 1. `input` passes counts, totals or exposures and `weight` to
#'    `rm_pair_scores()`. Add \eqn{w\sum_j\log f_j} including the factorials
#'    to the log prior. A point prior fixes the midpoint. For an untruncated
#'    binomial beta prior with shapes \eqn{a,b}, the Jacobian
#'    \eqn{dM/dx=M(1-M)} gives the log density
#'    \deqn{a\log M+b\log(1-M)-\log B(a,b).}
#'    An untruncated normal prior on the Poisson log rate contributes
#'    \eqn{-(x-a)^2/(2b^2)-\log b-\log(2\pi)/2} for mean \eqn{a} and SD \eqn{b}.
#'    Other laws, including truncated beta and normal priors, use normalized
#'    prior quantiles in `.midpoint_grid()` with the midpoint fixed at each node.
#' 2. Add \eqn{-(Z^2+\log(2\pi))/2} if \eqn{s>0}. Omit fixed dimensions.
#'    For the resulting log integrand \eqn{h}, center at its numerical mode \eqn{c}.
#'    Factor the negative Hessian there as \eqn{R^\top R} with upper triangular
#'    \eqn{R} (diagonal `rx`, `rz` and off-diagonal `cross`).
#' 3. At nodes \eqn{t} of the product rule evaluate \eqn{h(c+R^{-1}t)}.
#'    Add the `.hermite_rule()` offsets for each free coordinate, take the
#'    log of the sum of exponentials and subtract \eqn{\log|\det R|} for the
#'    change of variables. Require successive adaptive log scores to differ
#'    by less than \eqn{2\times10^{-6}}. With no free coordinates return the
#'    powered log mass.
#'
#' @section What must not change:
#' The arms share both latent variables. Only the likelihood takes the power.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' * `tests/testthat/test-cluster.R`
#' * `tests/testthat/test-midpoint-grid.R`
#' * `tests/testthat/test-maths-m1.R`
#' * `tests/testthat/test-maths-m1-reference.R`
#'
#' @param a Prepared paired analysis.
#' @param location,within Draw by estimate matrices of means and conditional SDs.
#' @return Log scores in the same layout.
#' @noRd
.pair_marginal <- function(a, location, within) {
  bin <- identical(a$family, "binomial")
  law <- a$midpoint
  p <- law$parameters
  weight <- if (is.null(a$weights)) rep(1,length(a$y)) else a$weights
  input <- cbind(as.matrix(a$counts[c("x1", "x2", "n1", "n2")]), weight)
  storage.mode(input) <- "double"
  fixed <- law$distribution == "point"
  parameters <- if (fixed) {
    c(if (bin) stats::qlogis(p$location) else p$location, 0, 0)
  } else if (bin && law$distribution == "beta" && law$lower == 0 && law$upper == 1) {
    c(p$alpha, p$beta, -lbeta(p$alpha,p$beta))
  } else if (!bin && law$distribution == "normal" && law$lower == -Inf && law$upper == Inf) {
    c(p$mean, p$sd, -log(p$sd) - .5*log(2*pi))
  } else return(.midpoint_grid(law, bin, location, within, input))
  scores <- .Call(C_rm_pair_scores, location, within, input, c(as.numeric(bin),as.numeric(fixed),parameters),
                  .paired_rules)
  if (any(!is.finite(scores))) {
    index <- which(!is.finite(scores),arr.ind=TRUE)[1L,]
    .midpoint_failure(bin, index[2L], index[1L], NULL, "adaptive_nonconvergence")
  }
  scores
}
