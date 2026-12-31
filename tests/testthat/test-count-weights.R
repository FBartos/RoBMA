# A likelihood weight counts a pair of arms as that many pairs, each with its own
# estimate-level effect and midpoint. The cluster effect is shared.
.weighted_counts <- data.frame(a = c(4, 9, 15), b = c(8, 10, 9), n1 = c(30, 40, 60), n2 = c(32, 38, 61),
                               g = c(1, 1, 2), w = c(3, 1, 2))

.count_weight_fit <- function(kind, d, weights = NULL, midpoint = NULL, ...) {
  arms <- if (kind == "OR") list(ai = d$a, ci = d$b, n1i = d$n1, n2i = d$n2, prior_baserate = midpoint) else
    list(x1i = d$a, x2i = d$b, t1i = d$n1, t2i = d$n2, prior_lograte = if (is.null(midpoint)) prior("normal", list(-1.5, 1)) else midpoint)
  if (!is.null(weights)) arms$weights <- weights
  do.call(brma.glmm, c(Filter(Negate(is.null), arms), list(measure = kind, convergence_checks = NULL, silent = TRUE), list(...)))
}

test_that("a weighted pair of counts scores as repeated pairs", {
  point <- function(x) prior("point", list(x))
  copies <- rep(1:3, .weighted_counts$w)
  for (kind in c("OR", "IRR")) {
    fit <- function(d, ...) .count_weight_fit(kind, d, prior_effect = point(.2), prior_heterogeneity = point(.6),
      chains = 1L, sample = 5L, burnin = 0L, adapt = 0L, seed = 1L, ...)
    weighted <- log_lik(fit(.weighted_counts, .weighted_counts$w))
    repeated <- log_lik(fit(.weighted_counts[copies, ]))
    expect_lt(max(abs(weighted - t(rowsum(t(repeated), copies)))), 1e-5)
  }
})

test_that("the density of a weighted graph integrates to the weighted score", {
  # Integrate the sampled deviation and midpoint of one repetition.
  for (w in c(.4, 2.5)) {
    a <- list(family = "binomial", midpoint = prior("beta", list(1, 1)), weights = w, multilevel = FALSE,
              counts = data.frame(x1 = 4, x2 = 8, n1 = 30, n2 = 32),
              latent = list(indices = list(theta = 1L, pi = 2L), laws = list(z = NULL, p = NULL)))
    inner <- function(p) vapply(p, function(p) stats::integrate(function(z) {
      draws <- cbind(z, p)
      stats::dnorm(z) * exp(.pair_log_rows(a, draws, matrix(.2, length(z)), matrix(.6, length(z))))
    }, -8, 8, rel.tol = 1e-8)$value, 0)
    total <- log(stats::integrate(inner, 0, 1, rel.tol = 1e-8)$value)
    expect_lt(abs(total - .pair_marginal(a, matrix(.2), matrix(.6))[1L]), 1e-5)
  }
})

test_that("the likelihood profile matches direct integration for any midpoint prior", {
  d <- c(-3, -.7, .1, 1.3, 4)
  counts <- data.frame(x1 = c(0, 4), x2 = c(0, 8), n1 = c(10, 30), n2 = c(12, 32))
  laws <- list(binomial = prior("beta", list(1, 1)), binomial = prior("beta", list(.8, 2.7), list(.02, .9)),
               poisson = prior("normal", list(-2, 1)), poisson = prior("normal", list(-2, 1), list(-6, 0)))
  for (k in seq_along(laws)) for (i in 1:2) {
    law <- laws[[k]]
    bin <- names(laws)[k] == "binomial"
    profile <- matrix(.pair_profile(list(family = names(laws)[k], midpoint = law, counts = counts), i), ncol = 3L)
    value <- stats::splinefunH(profile[, 1L], profile[, 2L], profile[, 3L])(d)
    y <- as.numeric(counts[i, ])
    mass <- if (bin) stats::pbeta(law$upper, law$parameters$alpha, law$parameters$beta) - stats::pbeta(law$lower, law$parameters$alpha, law$parameters$beta) else
      stats::pnorm(law$upper, -2, 1) - stats::pnorm(law$lower, -2, 1)
    exact <- vapply(d, function(d) log(stats::integrate(function(m) {
      if (bin) stats::dbinom(y[1L], y[3L], stats::plogis(stats::qlogis(m) + d/2)) * stats::dbinom(y[2L], y[4L], stats::plogis(stats::qlogis(m) - d/2)) *
        stats::dbeta(m, law$parameters$alpha, law$parameters$beta) / mass else
        stats::dpois(y[1L], y[3L] * exp(m + d/2)) * stats::dpois(y[2L], y[4L] * exp(m - d/2)) * stats::dnorm(m, -2, 1) / mass
    }, max(law$lower, -12), min(law$upper, 6), rel.tol = 1e-10, abs.tol = 0, subdivisions = 500L)$value), 0)
    expect_lt(max(abs(value - exact)), 5e-5)
  }
})

test_that("weighted count fits sample the posterior of repeated pairs", {
  # With a fixed heterogeneity the effect is the only shared parameter, and a
  # grid gives its posterior. The weights include values below one.
  w <- c(3, .4, 1.6)
  tau <- .6
  for (kind in c("OR", "IRR")) {
    fit <- .count_weight_fit(kind, .weighted_counts, w, prior_effect = prior("normal", list(0, 1)),
      prior_heterogeneity = prior("point", list(tau)), chains = 2L, sample = 4000L, burnin = 500L, adapt = 500L, seed = 5L)
    a <- .analysis(fit)
    grid <- seq(-3, 3, length.out = 301L)
    unit <- list(family = a$family, midpoint = a$midpoint, counts = a$counts)
    ll <- .pair_marginal(unit, matrix(grid, 301L, 3L), matrix(tau, 301L, 3L))
    density <- exp(drop(ll %*% w) + stats::dnorm(grid, log = TRUE) - max(ll %*% w))
    density <- density / sum(density)
    mean <- sum(grid * density)
    sd <- sqrt(sum((grid - mean)^2 * density))
    draws <- .location(a)[, 1L]
    ess <- coda::effectiveSize(coda::mcmc(draws))
    expect_lt(abs(mean(draws) - mean), 4 * sd / sqrt(ess))
    expect_lt(abs(stats::sd(draws) / sd - 1), 4 / sqrt(2 * ess))
    # the evidence integrates the same posterior
    expect_lt(abs(logml(add_marglik(fit)) - log(sum(exp(drop(ll %*% w)) * stats::dnorm(grid)) * diff(grid[1:2]))), .03)
  }
})

test_that("a hypothesis test of weighted counts agrees with the evidence", {
  # The density of qCMDE is evaluated far from the posterior.
  fit <- function(effect) .count_weight_fit("OR", .weighted_counts, .weighted_counts$w, prior_effect = effect,
    prior_heterogeneity = prior("normal", list(0, .5), list(0, Inf)), chains = 2L, sample = 4000L, burnin = 500L, adapt = 500L, seed = 5L)
  free <- fit(prior("normal", list(0, 1)))
  null <- logml(add_marglik(fit(prior("point", list(0)))))
  test <- hypothesis(free, "mu = 0", density_method = "qCMDE")
  expect_lt(abs(log(as.data.frame(test)$BF10[1L]) - logml(add_marglik(free)) + null), .15)
})
