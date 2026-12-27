test_that("chain statistics equal those of coda", {
  set.seed(1)
  chain <- rep(1:3, each = 200L)
  draws <- list(stats::rnorm(600L), cumsum(stats::rnorm(600L)), stats::rbinom(600L, 1L, .05))
  for (x in draws) for (chains in list(1L, 1:3)) {
    use <- chain %in% chains
    series <- coda::mcmc.list(lapply(split(as.numeric(x[use]), chain[use]), coda::mcmc))
    error <- summary(series)$statistics[["Time-series SE"]]
    r_hat <- if (length(chains) > 1L) coda::gelman.diag(series, autoburnin = FALSE)$psrf[[1L, 1L]] else NA_real_
    expect_equal(
      .chain_stats(x[use], chain[use]),
      c(MCMC_error = error, MCMC_SD_error = error / stats::sd(x[use]), ESS = coda::effectiveSize(series)[[1L]], R_hat = r_hat),
      tolerance = 1e-12
    )
  }
  expect_true(all(is.na(.chain_stats(numeric(600L), chain))))
})
