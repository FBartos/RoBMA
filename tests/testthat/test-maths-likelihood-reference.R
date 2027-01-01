test_that("a weighted binomial score agrees with tight midpoint-first integration", {
  pair <- list(family = "binomial", midpoint = prior("beta", list(2, 3)),
               counts = data.frame(x1 = 3, x2 = 2, n1 = 7, n2 = 9), weights = .7)
  # Integrate the midpoint first on its probability scale for each deviation.
  at_z <- function(z) {
    half <- (.34 + .29 * z) / 2
    integrand <- function(p) {
      arm1 <- dbinom(3, 7, plogis(qlogis(p) + half))
      arm2 <- dbinom(2, 9, plogis(qlogis(p) - half))
      dbeta(p, 2, 3) * arm1 * arm2
    }
    dnorm(z) * integrate(integrand, 0, 1, rel.tol = 1e-10, abs.tol = 1e-12)$value
  }
  reference <- integrate(function(z) vapply(z, at_z, 0), -10, 10,
                         rel.tol = 1e-10, abs.tol = 1e-12)$value
  score <- .pair_marginal(pair, matrix(.34), matrix(.29))
  expect_lt(abs(score[1, 1] - .7 * log(reference)), 3e-6)
})

test_that("reflected Gaussian models split predictive weight equally", {
  fit <- function(mu) {
    model <- brma(yi = c(-.2, .2), sei = c(.2, .2), measure = "GEN",
                  prior_effect = prior("point", list(mu)),
                  prior_heterogeneity = prior("point", list(0)),
                  chains = 1L, sample = 20L, adapt = 0L, burnin = 5L,
                  parallel = FALSE, convergence_checks = NULL, seed = 41L, silent = TRUE)
    add_loo(model, r_eff = 1)
  }
  left <- fit(-.2)
  right <- fit(.2)
  # Reflection swaps distinct densities a and b. The product of mixtures
  # is ab + w(1-w)(a-b)^2, and the two total log scores are identical.
  stacking <- loo_model_weights(left, right, method = "stacking")
  pseudo <- loo_model_weights(left, right, method = "pseudobma", BB = FALSE)
  expect_equal(as.numeric(stacking), c(.5, .5), tolerance = 1e-6)
  expect_equal(as.numeric(pseudo), c(.5, .5), tolerance = 1e-12)
})
