test_that("conditional and marginal intercept parameterizations have the same location law", {
  d <- data.frame(y = c(.2,-.12,.08,.23,.35,.01), g = rep(1:3,each=2))
  M <- .09 * diag(6) + .04 * outer(d$g,d$g,"==")
  variance <- 1/(sum(solve(M)) + 1/.5^2)
  mean <- variance * sum(solve(M,d$y))
  for (mode in c("auto","centered","mean_centered","noncentered")) {
    law <- prior_random(sd = prior("point", list(.2)), parameterization = mode,
                        monitor = random_monitor(coefficients = TRUE))
    fit <- brma.mv(yi = y, vi = rep(.09,6), data = d, measure = "GEN", random = ~1 | g,
      prior_effect = prior("normal", list(0,.5)), prior_heterogeneity = law, sample = 1200L,
      chains = 2L, burnin = 500L, adapt = 500L, seed = 113L, convergence_checks = NULL, silent = TRUE)
    draws <- as_draws_matrix(fit, include_auxiliary = TRUE)
    expect_equal(sum(grepl("_xRE_coefx", colnames(draws))), 3L)
    mu <- as.numeric(draws[, "mu_intercept"])
    ess <- coda::effectiveSize(mu)
    expect_lt(abs(mean(mu)-mean), 6 * sqrt(variance/ess))
    expect_lt(abs(stats::sd(mu)-sqrt(variance)), 6 * sqrt(variance/(2*ess)))
    expect_true(all(is.finite(log_lik(fit))))
  }
})

test_that("group covariance scaling follows named axes and metafor aliases", {
  d <- data.frame(y = c(.2,-.12,.08,.23,.35,.01), g = rep(letters[1:3],each=2))
  K <- diag(c(.8,1,1.3)) + .2
  dimnames(K) <- list(letters[1:3],letters[1:3])
  C <- cov2cor(K)
  expected <- list(K, C, (C - min(C)) / (1 - min(C)), K - min(K))
  for (i in 0:3) {
    a <- brma.mv(yi = y, vi = rep(.09,6), data = d, measure = "SMD", random = ~1 | g,
                 R = K[, c(3,1,2)], Rscale = i, only_priors = TRUE)$analysis
    expect_equal(a$mv$blocks$g, unname(expected[[i+1]][d$g,d$g]))
  }
})
