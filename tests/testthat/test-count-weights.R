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

test_that("the likelihood profile covers heavy tails and densities that are infinite at a bound", {
  mass <- function(law, bin, y, d) {
    likelihood <- function(u) {
      m <- BayesTools::bt_quantile(law, u)
      if (bin) stats::dbinom(y[1L], y[3L], stats::plogis(stats::qlogis(m) + d/2)) * stats::dbinom(y[2L], y[4L], stats::plogis(stats::qlogis(m) - d/2)) else
        stats::dpois(y[1L], y[3L] * exp(m + d/2)) * stats::dpois(y[2L], y[4L] * exp(m - d/2))
    }
    at <- c(0, 10^(-10:-2), seq(.05, .95, .05), 1 - 10^(-2:-10), 1)
    log(sum(vapply(seq_along(at)[-1L], function(i) stats::integrate(likelihood, at[i - 1L], at[i], rel.tol = 1e-8, abs.tol = 1e-300, stop.on.error = FALSE)$value, 0)))
  }
  cases <- list(
    list(prior("cauchy", list(-2, 1)), c(0, 0, 50, 50)),
    list(prior("gamma", list(.5, 2)), c(12, 9, 10, 8)),
    list(prior("beta", list(.5, .5)), c(10, 8, 10, 10)),
    list(prior("beta", list(.5, .5)), c(0, 2, 10, 10)),
    list(prior("beta", list(.5, .5)), c(0, 0, 10, 10)),
    list(prior("beta", list(.5, .5), list(.1, 1)), c(10, 8, 10, 12)),
    list(prior("normal", list(-2, .5), list(-Inf, 0)), c(3, 3, 50, 50)))
  for (case in cases) {
    law <- case[[1L]]
    bin <- law$distribution == "beta"
    y <- case[[2L]]
    a <- list(family = if (bin) "binomial" else "poisson", midpoint = law, counts = data.frame(x1 = y[1L], x2 = y[2L], n1 = y[3L], n2 = y[4L]))
    profile <- matrix(.pair_profile(a, 1L), ncol = 3L)
    d <- c(-1, 0, .8)
    exact <- vapply(d, function(d) mass(law, bin, y, d), 0)
    expect_lt(max(abs(stats::splinefunH(profile[, 1L], profile[, 2L], profile[, 3L])(d) - exact)), 3e-5)
    expect_lt(max(abs(.pair_marginal(a, matrix(d), matrix(0, 3L)) - exact)), 3e-5)
  }
})

test_that("the likelihood of separated arms stays below its limit and finite scores are kept", {
  a <- list(family = "binomial", midpoint = prior("beta", list(.1, .1)), counts = data.frame(x1 = 5, x2 = 0, n1 = 5, n2 = 5))
  d <- c(2, 60, 100, 500, 5000)
  profile <- .Call(C_rm_pair_profile_scores, matrix(d), matrix(0, 5L), list(.pair_profile(a, 1L)))
  exact <- vapply(d, function(d) .midpoint_integral(a$midpoint, TRUE, c(5, 0, 5, 5), d), 0)
  expect_true(all(profile < 0) && all(diff(profile) >= 0))
  expect_lt(max(abs(profile - exact)), 5e-5)
  # a draw without an adaptive result does not change the others
  scores <- .pair_marginal(a, matrix(d), matrix(0, 5L))
  alone <- vapply(d, function(d) .pair_marginal(a, matrix(d), matrix(0))[1L], 0)
  expect_identical(as.numeric(scores), alone)
})

test_that("the tails of the likelihood profile keep the posterior of any weight proper", {
  # Integrate the log mean of the first arm or the log odds of both arms on fine grids.
  exact <- list(
    poisson = function(d, y) log(stats::integrate(function(t) stats::dpois(y, exp(t)) * exp(-exp(t - d)) * stats::dcauchy(t - log(50) - d/2, -2, 1),
                                                  if (y) -40 else -Inf, 8, rel.tol = 1e-9, abs.tol = 0, subdivisions = 500L)$value),
    binomial = function(d) {
      f <- function(x) exp(5 * (stats::plogis(x + d/2, log.p = TRUE) + stats::plogis(d/2 - x, log.p = TRUE)) +
        .1 * (stats::plogis(x, log.p = TRUE) + stats::plogis(-x, log.p = TRUE)) - lbeta(.1, .1))
      at <- sort(unique(c(-d/2 + c(-300, -20, 0, 20), 0, d/2 + c(-20, 0, 20, 300))))
      log(sum(vapply(seq_along(at)[-1L], function(i) stats::integrate(f, at[i - 1L], at[i], rel.tol = 1e-9, abs.tol = 0, subdivisions = 500L)$value, 0)))
    })
  score <- function(a, d) drop(.Call(C_rm_pair_profile_scores, matrix(d), matrix(0, length(d)), list(.pair_profile(a, 1L))))
  d <- c(10, 60, 300, 1000, 6000)
  far <- c(1e5, 1e7, 1e9)
  for (y in c(0, 3)) {
    a <- list(family = "poisson", midpoint = prior("cauchy", list(-2, 1)), counts = data.frame(x1 = y, x2 = 0, n1 = 50, n2 = 50))
    expect_lt(max(abs(score(a, d) - vapply(d, exact$poisson, 0, y = y))), 2e-4)
    # The prior density falls with the squared distance, and its tail mass with the distance.
    expect_lt(max(abs(diff(score(a, far)) + (if (y) 2 else 1) * diff(log(far)))), .01)
  }
  a <- list(family = "binomial", midpoint = prior("beta", list(.1, .1)), counts = data.frame(x1 = 5, x2 = 0, n1 = 5, n2 = 5))
  expect_lt(max(abs(score(a, d) - vapply(d, exact$binomial, 0))), 5e-5)
})

test_that("the repetitions of a weighted pair share the cluster effect", {
  # Given the other parameters, integrate each cluster effect on a grid.
  point <- function(x) prior("point", list(x))
  w <- c(3, .4, 2.5)
  g <- seq(-6, 6, length.out = 241L)
  for (kind in c("OR", "IRR")) {
    fit <- .count_weight_fit(kind, .weighted_counts, w, cluster = .weighted_counts$g, prior_effect = point(.2),
      prior_heterogeneity = point(.6), prior_heterogeneity_allocation = point(.45), chains = 2L, sample = 4000L, burnin = 500L, adapt = 500L, seed = 7L)
    a <- .analysis(fit)
    unit <- list(family = a$family, midpoint = a$midpoint, counts = a$counts)
    ll <- .pair_marginal(unit, matrix(.2 + .6 * sqrt(.45) * g, 241L, 3L), matrix(.6 * sqrt(.55), 241L, 3L))
    for (cluster in 1:2) {
      rows <- .weighted_counts$g == cluster
      density <- drop(ll[, rows, drop = FALSE] %*% w[rows]) + stats::dnorm(g, log = TRUE)
      density <- exp(density - max(density)) / sum(exp(density - max(density)))
      mean <- sum(g * density)
      draws <- a$draws[, sprintf("gamma[%d]", cluster)]
      expect_lt(abs(mean(draws) - mean), 4 * stats::sd(draws) / sqrt(coda::effectiveSize(coda::mcmc(draws))))
    }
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
  # The null is far enough from the posterior mean to detect a shared estimate-level effect.
  fit <- function(effect) .count_weight_fit("OR", .weighted_counts, .weighted_counts$w, prior_effect = effect,
    prior_heterogeneity = prior("normal", list(0, .5), list(0, Inf)), chains = 2L, sample = 4000L, burnin = 500L, adapt = 500L, seed = 5L)
  free <- fit(prior("normal", list(0, 1)))
  null <- logml(add_marglik(fit(prior("point", list(.45)))))
  test <- hypothesis(free, "mu = 0.45", density_method = "qCMDE")
  expect_lt(abs(log(as.data.frame(test)$BF10[1L]) - logml(add_marglik(free)) + null), .15)
})

test_that("the normal average finds every mode of a likelihood with a heavy-tailed midpoint prior", {
  # Sum over the log mean of the first arm and the log ratio on fine grids.
  exact <- function(row, location, scale, mu, sd) {
    t <- seq(log(row[1L]) - 14 / sqrt(row[1L]), log(row[1L]) + 8 / sqrt(row[1L]), length.out = 401L)
    d <- seq(mu - 9 * sd, mu + 9 * sd, by = .004)
    terms <- function(t) stats::dpois(row[1L], exp(t)) * stats::dpois(row[2L], row[4L] / row[3L] * exp(t - d)) *
      stats::dcauchy(t - log(row[3L]) - d / 2, location, scale) * stats::dnorm(d, mu, sd)
    log(sum(vapply(t, function(t) sum(terms(t)), 0)) * (t[2L] - t[1L]) * .004)
  }
  cases <- list(list(row = c(1000, 0, 10000, 50), location = log(.1), scale = .05, sd = 1.5, mu = c(-1, 0, 1, 2)),
                # a node of the midpoint grid far from the counts fails for the second draw
                list(row = c(3, 0, 50, 50), location = -2, scale = 1, sd = .5, mu = c(0, .98386390867, 3)))
  for (case in cases) {
    a <- list(family = "poisson", midpoint = prior("cauchy", list(case$location, case$scale)),
              counts = as.data.frame(as.list(stats::setNames(case$row, c("x1", "x2", "n1", "n2")))))
    mu <- matrix(case$mu)
    reference <- vapply(case$mu, function(mu) exact(case$row, case$location, case$scale, mu, case$sd), 0)
    expect_lt(max(abs(.Call(C_rm_pair_profile_scores, mu, 0 * mu + case$sd, list(.pair_profile(a, 1L))) - reference)), 1e-4)
    expect_lt(max(abs(.pair_marginal(a, mu, 0 * mu + case$sd) - reference)), 1e-4)
  }
})
