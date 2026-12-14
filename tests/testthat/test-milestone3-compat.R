test_that("external bridgesampling generics dispatch on brma and bt_bridge_result in both load orders (P2.10)", {
  skip_if_not_installed("bridgesampling")
  d <- data.frame(y = c(0.1, 0.3, -0.1, 0.25), se = rep(0.2, 4))
  no_check <- set_convergence_checks(max_Rhat = NULL, min_ESS = NULL, max_error = NULL, max_SD_error = NULL)
  fit1 <- brma(
    yi = y, sei = se, measure = "GEN", data = d,
    prior_effect = prior("normal", list(0, 1)),
    prior_heterogeneity = prior("normal", list(0, 0.5), list(0, Inf)),
    chains = 2L, adapt = 200L, burnin = 100L, sample = 400L, seed = 101L,
    convergence_checks = no_check, silent = TRUE
  )
  fit2 <- brma(
    yi = y, sei = se, measure = "GEN", data = d,
    prior_effect = prior("point", list(0)),
    prior_heterogeneity = prior("normal", list(0, 0.5), list(0, Inf)),
    chains = 2L, adapt = 200L, burnin = 100L, sample = 400L, seed = 102L,
    convergence_checks = no_check, silent = TRUE
  )
  fit1 <- add_marglik(fit1)
  fit2 <- add_marglik(fit2)

  # Direct calls via bridgesampling namespace
  expect_equal(bridgesampling::logml(fit1), RoBMA::logml(fit1), tolerance = 1e-12)
  expect_s3_class(bridgesampling::bridge_sampler(fit1), "bt_bridge_result")
  expect_equal(bridgesampling::bf(fit1, fit2, log = TRUE)$bf,
               RoBMA::bf(fit1, fit2, log = TRUE)$bf, tolerance = 1e-12)
  expect_equal(bridgesampling::bayes_factor(fit1, fit2, log = TRUE)$bf,
               RoBMA::bayes_factor(fit1, fit2, log = TRUE)$bf, tolerance = 1e-12)
  expect_equal(bridgesampling::post_prob(fit1, fit2),
               RoBMA::post_prob(fit1, fit2), tolerance = 1e-12)
  expect_equal(bridgesampling::logml(bridge_sampler(fit1)),
               RoBMA::logml(fit1), tolerance = 1e-12)
})

test_that("density, hypothesis, and marginal_means accept selection integration_control (P2.11a)", {
  d <- data.frame(
    y = c(0.45, 0.12, 0.55, -0.05, 0.35),
    se = c(0.2, 0.2, 0.2, 0.2, 0.2),
    grp = factor(c("A", "A", "B", "B", "B"))
  )
  no_check <- set_convergence_checks(max_Rhat = NULL, min_ESS = NULL, max_error = NULL, max_SD_error = NULL)
  fit <- bselmodel(
    yi = y, sei = se, measure = "GEN", mods = ~ grp, data = d,
    prior_effect = prior("normal", list(0, 1)),
    prior_heterogeneity = prior("normal", list(0, 0.5), list(0, Inf)),
    prior_mods = list(grp = prior_factor("mnormal", list(0, 0.5), contrast = "meandif")),
    prior_bias = prior_weightfunction(side = "one-sided", steps = 0.05, weights = wf_fixed(c(1, 0.2))),
    chains = 2L, adapt = 300L, burnin = 100L, sample = 400L, seed = 201L,
    convergence_checks = no_check, silent = TRUE
  )
  ic <- set_selection_likelihood_control(points_per_scramble = 64L, max_points_per_scramble = 256L)
  h_q <- hypothesis(fit, "intercept = 0", density_method = "qCMDE",
                    density_control = list(integration_control = ic))
  expect_true(is.finite(h_q$BF))
  h_i <- hypothesis(fit, "intercept = 0", density_method = "IWMDE",
                    density_control = list(integration_control = ic))
  expect_true(is.finite(h_i$BF))
  mm <- marginal_means(fit, parameter = "grp", density_method = "qCMDE",
                       density_control = list(integration_control = ic))
  expect_s3_class(mm, "marginal_means.brma")
  expect_error(
    hypothesis(fit, "intercept = 0", density_method = "qCMDE",
               density_control = list(integration_control = list(bad_key = 1))),
    class = "RoBMA_input_error"
  )
})

test_that("partial mean-centering absorbs matched columns and leaves unmatched slopes zero-centered (P2.11b)", {
  set.seed(301)
  d <- data.frame(
    y = rnorm(12, 0.2, 0.4),
    se = rep(0.2, 12),
    x = rep(c(-1, 0, 1), times = 4),
    gcov = rep(c(-1, 1), each = 6),
    study = factor(rep(paste0("s", 1:4), each = 3))
  )
  no_check <- set_convergence_checks(max_Rhat = NULL, min_ESS = NULL, max_error = NULL, max_SD_error = NULL)

  # Partial match: fixed intercept only, random intercept + random slope x
  fit_mc <- brma.mv(
    yi = y, sei = se, measure = "GEN",
    random = ~ 1 + x | study,
    data = d,
    prior_effect = prior("normal", list(0, 1)),
    prior_heterogeneity = prior_random(
      sd = prior("normal", list(0, 0.5), list(0, Inf)),
      parameterization = "mean_centered"
    ),
    chains = 2L, adapt = 300L, burnin = 100L, sample = 300L, seed = 302L,
    convergence_checks = no_check, silent = TRUE
  )
  expect_s3_class(fit_mc, "brma")
  # Verify hierarchical absorption happened in JAGS program (absorbed intercept dropped from sampledMean)
  prog <- .analysis(fit_mc)$fit$model$program
  expect_true(grepl("block1Mean\\[1\\] <- coefficient1", prog))
  expect_true(grepl("block1Mean\\[2\\] <- 0", prog))

  # Group-constant fixed covariate absorbed into random intercept location
  fit_gc <- brma.mv(
    yi = y, sei = se, measure = "GEN",
    mods = ~ gcov,
    random = ~ 1 + x | study,
    data = d,
    prior_effect = prior("normal", list(0, 1)),
    prior_mods = list(gcov = prior("normal", list(0, 1))),
    prior_heterogeneity = prior_random(
      sd = prior("normal", list(0, 0.5), list(0, Inf)),
      parameterization = "mean_centered"
    ),
    chains = 2L, adapt = 300L, burnin = 100L, sample = 300L, seed = 303L,
    convergence_checks = no_check, silent = TRUE
  )
  expect_s3_class(fit_gc, "brma")
  # Verify posterior mean of intercept matches noncentered within Monte Carlo tolerance
  fit_nc <- brma.mv(
    yi = y, sei = se, measure = "GEN",
    mods = ~ gcov,
    random = ~ 1 + x | study,
    data = d,
    prior_effect = prior("normal", list(0, 1)),
    prior_mods = list(gcov = prior("normal", list(0, 1))),
    prior_heterogeneity = prior_random(
      sd = prior("normal", list(0, 0.5), list(0, Inf)),
      parameterization = "noncentered"
    ),
    chains = 2L, adapt = 300L, burnin = 100L, sample = 300L, seed = 303L,
    convergence_checks = no_check, silent = TRUE
  )
  expect_lt(abs(mean(.analysis(fit_gc)$draws[, "mu_intercept"]) -
                mean(.analysis(fit_nc)$draws[, "mu_intercept"])), 0.15)
})
