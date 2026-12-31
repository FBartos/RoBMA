# Probability-normalized Gauss-Hermite rules for a standard Normal.
# The Jacobi recurrence gives the log weights without squaring tiny
# first components of numerically computed eigenvectors.
# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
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
#' * `tests/testthat/test-maths-likelihood.R`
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
# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Integration over the midpoint prior
#'
#' Builds the grid used by `.midpoint_grid()` for `.pair_marginal()`.
#'
#' @section Model and estimand of the midpoint average:
#' For a shared midpoint \eqn{M} with normalized prior CDF \eqn{F} and pair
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
# conditionally at every midpoint. Integrate both arm likelihoods
# together before averaging over the midpoint prior.
# See `.midpoint_rule()` for the weighted sum.
.midpoint_average <- function(mu, sigma, row, nodes, bin) {
  total <- matrix(-Inf, length(mu), 1L)
  for (i in seq_along(nodes$node)) {
    x <- nodes$node[i]
    if (!is.finite(x)) return(rep(NA_real_, length(mu)))
    # In a Poisson pair the sum of rates is at least twice the geometric
    # mean. An unrepresentable geometric mean gives zero representable
    # likelihood at every value of the shared effect.
    if (!bin && x + mean(log(row[1L, 3:4])) > log(.Machine$double.xmax)) next
    current <- .Call(C_rm_pair_scores, mu, sigma, row, c(as.numeric(bin), 1, x, 0, 0), .paired_rules)
    value <- current + nodes$log_weight[i]
    total <- pmax(total, value) + log1p(exp(-abs(total - value)))
  }
  as.numeric(total)
}

# See `.midpoint_rule()` for refinement.
.midpoint_grid <- function(law, bin, location, within, input, rules = .midpoint_rules,
                           failed = function(j, draws, changes) .midpoint_failure(bin, j, draws[1L], changes[1L, ])) {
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
    if (length(active)) result[active, j] <- failed(j, active, changes[!accepted, , drop = FALSE])
    if (constant) result[,j] <- result[1L,j]
  }
  result
}

# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Deletion score for a pair of counts
#'
#' `.count_scores()` retains the fitted cluster shift when present.
#' `.new_cluster_scores()` supplies a fresh shared shift instead.
#'
#' @section Model and estimand of the weighted pair:
#' At a given draw let \eqn{\theta=m+sZ}, \eqn{Z\sim N(0,1)}, with `location`
#' \eqn{m} and `within` SD \eqn{s}. Independently draw one midpoint \eqn{M} from
#' `midpoint`. Write \eqn{x=\mathrm{logit}(M)} for binomial data and \eqn{x=M}
#' for Poisson log rates. Given these variables the arms are independent,
#' with \eqn{\eta_1=x+\theta/2}, \eqn{\eta_2=x-\theta/2}. For totals or exposures
#' \eqn{n_j} their masses are respectively
#' \deqn{f_j={n_j\choose y_j}\frac{\exp(y_j\eta_j)}{(1+\exp\eta_j)^{n_j}},\qquad f_j=\frac{\exp[-n_j e^{\eta_j}](n_j e^{\eta_j})^{y_j}}{y_j!}.}
#' With likelihood weight \eqn{w} the pair counts as \eqn{w} repetitions, each with
#' its own \eqn{(M,Z)}. The row contributes \eqn{w\log E_{M,Z}[f_1 f_2]}.
#'
#' @section Derivation:
#' 1. `input` passes counts, totals or exposures to
#'    `rm_pair_scores()`. Add \eqn{\sum_j\log f_j} including the factorials
#'    to the log prior. A point prior fixes the midpoint. For an untruncated
#'    binomial beta prior with shapes \eqn{a,b}, the Jacobian
#'    \eqn{dM/dx=M(1-M)} gives the log density
#'    \deqn{a\log M+b\log(1-M)-\log B(a,b).}
#'    An untruncated normal prior on the Poisson log rate contributes
#'    \eqn{-(x-a)^2/(2b^2)-\log b-\log(2\pi)/2} for mean \eqn{a} and SD \eqn{b}.
#'    Other laws, including truncated beta and normal priors, use normalized
#'    prior quantiles in `.midpoint_grid()` with the midpoint fixed at each node.
#'    Draws at which that grid does not converge use `.pair_profile()`.
#' 2. Add \eqn{-(Z^2+\log(2\pi))/2} if \eqn{s>0}. Omit fixed dimensions.
#'    For the resulting log integrand \eqn{h}, center at its numerical mode \eqn{c}.
#'    Factor the negative Hessian there as \eqn{R^\top R} with upper triangular
#'    \eqn{R} (diagonal `rx`, `rz` and off-diagonal `cross`).
#' 3. At nodes \eqn{t} of the product rule evaluate \eqn{h(c+R^{-1}t)}.
#'    Add the `.hermite_rule()` offsets for each free coordinate, take the
#'    log of the sum of exponentials and subtract \eqn{\log|\det R|} for the
#'    change of variables. Require successive adaptive log scores to differ
#'    by less than \eqn{2\times10^{-6}}. With no free coordinates return the
#'    log mass. Draws at which this fails use `.pair_profile()`.
#' 4. `.weight_rows()` multiplies the log score of each row by \eqn{w}.
#'
#' @section What must not change:
#' The arms share both latent variables. The weight applies after both
#' integrals, never to the likelihood given them.
#'
#' @section Decisions:
#' `2026-12-31-weights-repeat-estimate-effects`
#'
#' @section Checks:
#' * `tests/testthat/test-count-weights.R`
#' * `tests/testthat/test-cluster.R`
#' * `tests/testthat/test-midpoint-grid.R`
#' * `tests/testthat/test-maths-likelihood.R`
#' * `tests/testthat/test-maths-likelihood-reference.R`
#'
#' @param a Prepared paired analysis.
#' @param location,within Draw by estimate matrices of means and conditional SDs.
#' @return Log scores in the same layout.
#' @noRd
.pair_marginal <- function(a, location, within) {
  bin <- identical(a$family, "binomial")
  law <- a$midpoint
  input <- as.matrix(a$counts[c("x1", "x2", "n1", "n2")])
  storage.mode(input) <- "double"
  parameters <- .midpoint_parameters(law, bin)
  profile <- function(j, draws, changes = NULL) {
    .Call(C_rm_pair_profile_scores, location[draws, j, drop = FALSE], within[draws, j, drop = FALSE], list(.pair_profile(a, j)))
  }
  # The product of a midpoint far from the counts and a wide prior may not converge at a node.
  if (is.null(parameters)) return(.weight_rows(a, .midpoint_grid(law, bin, location, within, input, failed = profile)))
  scores <- .Call(C_rm_pair_scores, location, within, input, parameters, .paired_rules)
  # The adaptive rule may not converge if both arms have only events or none and the prior is infinite there.
  for (j in which(colSums(!is.finite(scores)) > 0)) {
    draws <- which(!is.finite(scores[, j]))
    scores[draws, j] <- profile(j, draws)
  }
  if (any(!is.finite(scores))) {
    index <- which(!is.finite(scores),arr.ind=TRUE)[1L,]
    .midpoint_failure(bin, index[2L], index[1L], NULL, "adaptive_nonconvergence")
  }
  .weight_rows(a, scores)
}

.weight_rows <- function(a, ll) if (is.null(a$weights)) ll else sweep(ll, 2L, a$weights, "*")

# Family, fixed flag and prior of the midpoint for `rm_pair_scores()`, or NULL
# for a law that needs the nodes of `.midpoint_nodes()`.
.midpoint_parameters <- function(law, bin) {
  p <- law$parameters
  if (law$distribution == "point") {
    c(bin, TRUE, if (bin) stats::qlogis(p$location) else p$location, 0, 0)
  } else if (bin && law$distribution == "beta" && law$lower == 0 && law$upper == 1) {
    c(bin, FALSE, p$alpha, p$beta, -lbeta(p$alpha, p$beta))
  } else if (!bin && law$distribution == "normal" && law$lower == -Inf && law$upper == Inf) {
    c(bin, FALSE, p$mean, p$sd, -log(p$sd) - .5*log(2*pi))
  }
}

# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Likelihood of a pair of counts as a function of the log ratio
#'
#' Supplies the `drmpairs` factor of `.compile()` with the pair's likelihood
#' at a fixed log ratio, averaged over the midpoint prior.
#'
#' @section Model and estimand of the likelihood profile:
#' For the arm masses of `.pair_marginal()` at log ratio \eqn{d} the target is
#' \deqn{l(d)=\log E_M[f_1f_2\mid d].}
#' It depends on the counts and the midpoint prior and on no sampled parameter.
#'
#' @section Derivation:
#' 1. `rm_pair_scores()` at mean \eqn{d} and SD zero gives \eqn{l(d)} for a fixed
#'    midpoint, a beta prior of the probability and a normal prior of the log
#'    rate. `.midpoint_integral()` integrates the other priors, and the few ratios
#'    at which that rule does not converge, over \eqn{x} of `.pair_marginal()`.
#'    Beyond the ends of that integral the likelihood is constant and multiplies
#'    the prior mass.
#'    Start from knots around the observed log ratio that become wider with the
#'    distance, up to \eqn{10^5} from it or until \eqn{l} is \eqn{10^6} below its maximum.
#' 2. A cubic spline through the knots gives values and slopes. Halve every
#'    interval whose midpoint it misses by more than \eqn{10^{-5}}, relaxed in
#'    proportion to the distance of \eqn{l} from its maximum.
#' 3. Beyond the last knot the native factor continues \eqn{l} with the
#'    logarithm of the distance, or as a constant if \eqn{l} still rises there. It
#'    rises to a finite limit if one arm has only events and the other none. A prior
#'    with polynomial tails gives \eqn{l(d)\approx A-k\log|d|}, and any other
#'    decline is faster. For weights below one the factor therefore grows more slowly
#'    than the likelihood of the sampled repetition falls.
#'
#' @section What must not change:
#' The midpoint is averaged on the likelihood scale before the log.
#'
#' @section Decisions:
#' `2026-12-31-weights-repeat-estimate-effects`
#'
#' @section Checks:
#' `tests/testthat/test-count-weights.R`
#'
#' @param a Prepared paired analysis.
#' @param i Row of the pair.
#' @return Knots, values and slopes in one vector.
#' @noRd
.pair_profile <- function(a, i) {
  bin <- a$family == "binomial"
  row <- as.double(a$counts[i, c("x1", "x2", "n1", "n2")])
  parameters <- .midpoint_parameters(a$midpoint, bin)
  value <- function(d) {
    y <- if (is.null(parameters)) rep(NA_real_, length(d)) else
      as.numeric(.Call(C_rm_pair_scores, matrix(d), matrix(0, length(d)), matrix(row, 1L), parameters, .paired_rules))
    for (j in which(!is.finite(y))) y[j] <- .midpoint_integral(a$midpoint, bin, row, d[j])
    if (any(is.na(y) | y == Inf)) .midpoint_failure(bin, i, 1L, NULL, "adaptive_nonconvergence")
    y
  }
  x <- row[1:2] + .5
  other <- if (bin) row[3:4] - x + 1 else row[3:4]
  center <- log(x[1L] / other[1L]) - log(x[2L] / other[2L])
  step <- sqrt(sum(1 / x) + if (bin) sum(1 / other) else 0) / 2
  offset <- step * sinh(seq(0, asinh(1e5 / step), length.out = 45L))
  knot <- center + c(-rev(offset[-1L]), offset)
  y <- value(knot)
  near <- y > max(y) - 1e6
  knot <- knot[near]
  y <- y[near]
  check <- seq_len(length(knot) - 1L)
  for (iteration in 1:12) {
    middle <- (knot[check] + knot[check + 1L]) / 2
    exact <- value(middle)
    poor <- abs(stats::splinefun(knot, y, method = "fmm")(middle) - exact) > 1e-5 * (1 + max(y) - exact)
    order <- order(c(knot, middle))
    knot <- c(knot, middle)[order]
    y <- c(y, exact)[order]
    if (!any(poor)) break
    at <- match(middle[poor], knot)
    check <- sort(c(at - 1L, at))
  }
  c(knot, y, stats::splinefun(knot, y, method = "fmm")(knot, deriv = 1L))
}

# The likelihood of one pair at log ratio d, averaged over any proper midpoint
# prior on the logit or log-rate scale. See `.pair_profile()`.
.midpoint_integral <- function(law, bin, row, d) {
  log_likelihood <- function(x) {
    if (bin) {
      sum(lchoose(row[3:4], row[1:2])) +
        row[1L] * stats::plogis(x + d/2, log.p = TRUE) + (row[3L] - row[1L]) * stats::plogis(-x - d/2, log.p = TRUE) +
        row[2L] * stats::plogis(x - d/2, log.p = TRUE) + (row[4L] - row[2L]) * stats::plogis(d/2 - x, log.p = TRUE)
    } else {
      arm <- function(y, eta) y * eta - exp(eta) - lgamma(y + 1)
      arm(row[1L], log(row[3L]) + x + d/2) + arm(row[2L], log(row[4L]) + x - d/2)
    }
  }
  # A beta density needs the logarithm of 1 - p, which rounds to zero near one.
  beta <- bin && law$distribution == "beta"
  if (beta) {
    a <- law$parameters$alpha
    b <- law$parameters$beta
    truncation <- -log(diff(stats::pbeta(c(law$lower, law$upper), a, b)))
  }
  log_integrand <- function(x) {
    out <- log_likelihood(x) + if (beta) {
      truncation - lbeta(a, b) + a * stats::plogis(x, log.p = TRUE) + b * stats::plogis(-x, log.p = TRUE)
    } else if (bin) {
      BayesTools::bt_log_density(law, stats::plogis(x)) + stats::plogis(x, log.p = TRUE) + stats::plogis(-x, log.p = TRUE)
    } else BayesTools::bt_log_density(law, x)
    out[is.nan(out)] <- -Inf
    out
  }
  limits <- if (bin) stats::qlogis(c(law$lower, law$upper)) else c(law$lower, law$upper)
  center <- if (bin) 0 else log(sum(row[1:2]) + 1) - log(sum(row[3:4]))
  # The likelihood of each arm changes around its observed log odds or log rate.
  arms <- log(row[1:2] + .5) - log(if (bin) row[3:4] - row[1:2] + .5 else row[3:4]) + c(-d, d) / 2
  x <- sort(unique(as.numeric(outer(sinh(seq(-7, 7, length.out = 281L)) / 5, c(center, arms), "+"))))
  # The likelihood is constant beyond these ends, so the prior mass there suffices.
  # It covers heavy tails and densities that are infinite at a bound.
  ends <- limits + c(1, -1) * 1e-10 * min(1, diff(limits))
  ends <- ifelse(is.finite(limits), ends, range(x, ends[is.finite(ends)] + c(-1, 1)))
  outside <- BayesTools::bt_cdf(law, if (bin) stats::plogis(ends) else ends)
  outside[2L] <- if (beta && law$upper == 1) exp(truncation) * stats::pbeta(stats::plogis(-ends[2L]), b, a) else 1 - outside[2L]
  x <- c(ends[1L], x[x > ends[1L] & x < ends[2L]], ends[2L])
  h <- log_integrand(x)
  best <- which.max(h)
  # A bounded prior can exclude every rate that the counts allow at this ratio.
  if (h[best] == -Inf) return(-Inf)
  if (!is.finite(h[best])) return(NA_real_)
  mode <- stats::optimize(function(x) max(log_integrand(x), -1e300), x[c(max(1L, best - 1L), min(length(x), best + 1L))], maximum = TRUE, tol = 1e-8)
  range <- range(x[h >= h[best] - 45])
  range <- c(max(c(x[x < range[1L]], x[1L])), min(c(x[x > range[2L]], x[length(x)])))
  best <- if (mode$objective > h[best]) list(x = mode$maximum, h = mode$objective) else list(x = x[best], h = h[best])
  # The mode can lie on a bound with any rate of decay, and the density can be infinite at a bound.
  breaks <- outer(c(-10^(5:-13), 0, 10^(-13:5)), c(best$x, limits[is.finite(limits)]), "+")
  breaks <- c(breaks, outer(c(-10^(5:0), 0, 10^(0:5)), c(center, arms), "+"))
  breaks <- c(range[1L], sort(unique(breaks[breaks > range[1L] & breaks < range[2L]])), range[2L])
  # The smallest rule of `.midpoint_rules` on every part.
  rule <- .midpoint_rules[[1L]]
  width <- diff(breaks)
  x <- outer(rule$probability, width) + rep(breaks[-length(breaks)], each = length(rule$weight))
  best$h + log(sum(outer(rule$weight, width) * exp(log_integrand(as.numeric(x)) - best$h)) +
                 sum(exp(log(outside) + log_likelihood(ends) - best$h)))
}
