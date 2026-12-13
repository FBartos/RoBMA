# Direct observation-space normal density, independent of the coefficient
# factorization used for evidence. The test matrices are small and well scaled.
.reference_normal <- function(y, mean, covariance) {
  centered <- y - mean
  logdet <- as.numeric(determinant(covariance, logarithm = TRUE)$modulus)
  -.5 * (length(y) * log(2 * pi) + logdet + sum(centered * solve(covariance, centered)))
}

test_that("a normal effect and half-normal heterogeneity integrate on the fitted scale", {
  y <- c(-.22, .08, .11, -.04, .20, .15, -.15, .12)
  se <- c(.21, .22, .18, .24, .20, .19, .23, .16)
  model <- brma(yi = y, sei = se, measure = "GEN",
                prior_effect = BayesTools::prior("normal", list(.1, .6)),
                prior_heterogeneity = BayesTools::prior("normal", list(0, .35), list(0, Inf)),
                seed = 12L, sample = 1000L, burnin = 200L, adapt = 500L, chains = 2L,
                convergence_checks = set_convergence_checks(max_Rhat = NULL, min_ESS = NULL))
  reference <- stats::integrate(function(tau) {
    vapply(tau, function(t) {
      cov <- diag(se^2 + t^2) + .6^2
      exp(.reference_normal(y, .1, cov)) * 2 * stats::dnorm(t, 0, .35)
    }, numeric(1))
  }, 0, Inf, rel.tol = 1e-10)
  expect_equal(logml(model), log(reference$value), tolerance = 1e-8)
  scored <- add_loo(model)
  completed <- add_marglik(scored)
  expect_null(.analysis(model)$results$loo)
  expect_null(.analysis(scored)$results$logml)
  expect_identical(logml(completed), .analysis(completed)$results$logml)
  expect_identical(loo(completed), .analysis(completed)$results$loo)
  expect_identical(.analysis(completed)$fit, .analysis(model)$fit)
  ll <- log_lik(model)
  efficiency <- loo::relative_eff(exp(ll), chain_id = .analysis(model)$chain, cores = 1L)
  expect_equal(loo(completed)$estimates,
               loo::loo(ll, r_eff = efficiency, cores = 1L)$estimates, tolerance = 1e-8)
  expect_equal(waic(model)$estimates, loo::waic(ll)$estimates)
  expect_equal(logml(unserialize(serialize(completed, NULL))), logml(completed))
  expect_error(loo(completed, unit = "cluster"), class = "RoBMA_unavailable")
  expect_error(add_marglik(model, method = "warp3"), class = "RoBMA_unavailable")
})

test_that("the marginal density carries the response-unit Jacobian", {
  score <- function(unit) {
    y <- c(.1, -.2, .3) * unit
    se <- rep(.7 * unit, 3L)
    normal <- BayesTools::prior("normal", list(.2 * unit, .6 * unit))
    law <- BayesTools::prior("normal", list(0, .35 * unit), list(0, Inf))
    likelihood <- .gaussian_evidence(y, se, matrix(1, 3L, 1L), list(normal))
    .integrate_heterogeneity(likelihood, law, y, se) + length(y) * log(unit)
  }
  expect_equal(score(1e-6), score(1), tolerance = 1e-8)
  expect_equal(score(1e6), score(1), tolerance = 1e-8)
})

test_that("a shared factor gate contributes its prior probability once", {
  d <- data.frame(y = c(.2, -.4, .1, .3, -.25, -.1), se = c(.2, .3, .15, .2, .22, .2),
                  g = factor(rep(letters[1:3], 2)))
  model <- BMA(yi = y, sei = se, data = d, mods = ~ g, measure = "GEN",
    prior_effect = BayesTools::prior("normal", list(.1, .4)), prior_effect_null = NULL,
    prior_mods = BayesTools::prior_factor("mnormal", list(0, .5), prior_weights = 3),
    prior_mods_null = BayesTools::prior_factor("point", list(0)),
    prior_heterogeneity = BayesTools::prior("point", list(.25)),
    prior_heterogeneity_null = BayesTools::prior("point", list(0), prior_weights = 4),
    chains = 1L, sample = 200L, burnin = 100L, adapt = 100L, seed = 3L,
    convergence_checks = set_convergence_checks(max_Rhat = NULL, min_ESS = NULL))
  x <- .analysis(model)$design$matrix[, -1L, drop = FALSE]
  expect_identical(ncol(x), 2L)
  terms <- numeric()
  for (active in c(FALSE, TRUE)) {
    for (heterogeneous in c(FALSE, TRUE)) {
      covariance <- diag(d$se^2 + heterogeneous * .25^2) + .4^2 + active * .5^2 * tcrossprod(x)
      weight <- (if (active) .75 else .25) * (if (heterogeneous) .2 else .8)
      terms <- c(terms, weight * exp(.reference_normal(d$y, .1, covariance)))
    }
  }
  expect_equal(logml(model), log(sum(terms)), tolerance = 1e-10)
})

test_that("fixed models use their exact likelihood and unsupported laws fail closed", {
  y <- c(-.2, .1, .3)
  se <- c(.1, .2, .1)
  fit <- function(effect) {
    brma(yi = y, sei = se, measure = "GEN",
         prior_effect = effect, prior_heterogeneity = BayesTools::prior("point", list(0)),
         chains = 1L, sample = 100L, burnin = 50L, adapt = 100L, seed = 23L,
         convergence_checks = set_convergence_checks(max_Rhat = NULL, min_ESS = NULL))
  }
  fixed <- fit(BayesTools::prior("point", list(.15)))
  expect_equal(logml(fixed), sum(stats::dnorm(y, .15, se, log = TRUE)), tolerance = 1e-12)
  truncated <- fit(BayesTools::prior("normal", list(0, .5), list(0, Inf)))
  expect_error(logml(truncated), class = "RoBMA_unavailable")
})
