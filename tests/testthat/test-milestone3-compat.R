test_that("in-house bridge generics work and onLoad hooks stay registered for masking safety", {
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

  expect_true(is.finite(RoBMA::logml(fit1)))
  expect_s3_class(RoBMA::bridge_sampler(fit1), "bt_bridge_result")
  expect_equal(RoBMA::logml(RoBMA::bridge_sampler(fit1)), RoBMA::logml(fit1), tolerance = 1e-12)
  expect_equal(RoBMA::bf(fit1, fit2, log = TRUE)$bf,
               RoBMA::logml(fit1) - RoBMA::logml(fit2), tolerance = 1e-12)
  expect_equal(RoBMA::bayes_factor(fit1, fit2, log = TRUE)$bf,
               RoBMA::bf(fit1, fit2, log = TRUE)$bf, tolerance = 1e-12)
  pp <- RoBMA::post_prob(fit1, fit2)
  expect_equal(sum(pp), 1, tolerance = 1e-12)

  # Dormant onLoad hooks remain registered so attaching a masking package
  # still dispatches brma and bt_bridge_result objects to our own methods.
  hooks <- getHook(packageEvent("bridgesampling", "onLoad"))
  expect_gte(length(hooks), 11L)
  expect_false(isNamespaceLoaded("bridgesampling"))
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
  mm <- marginal_means(fit, parameter = "grp",
                       hypothesis_control = list(density_method = "qCMDE", density_control = list(integration_control = ic)))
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

test_that("post-fit integration_control works on non-null best-rule selection fits (Astra CP1 P2)", {
  d <- data.frame(
    y = c(0.45, 0.12, 0.55, -0.05, 0.35, 0.22),
    se = rep(0.2, 6),
    grp = factor(c("A", "A", "A", "B", "B", "B")),
    pub = c(1, 1, 2, 2, 3, 3)
  )
  nc <- set_convergence_checks(max_Rhat = NULL, min_ESS = NULL, max_error = NULL, max_SD_error = NULL)
  fit <- bselmodel.mv(
    yi = y, sei = se, random = ~ 1 | pub, measure = "GEN", mods = ~ grp, data = d,
    prior_effect = prior("normal", list(0, 1)),
    prior_heterogeneity = prior("point", list(0.2)),
    prior_mods = list(grp = prior_factor("mnormal", list(0, 0.5), contrast = "meandif")),
    prior_bias = prior_weightfunction(
      side = "one-sided", steps = 0.05, weights = wf_fixed(c(1, 0.6)),
      model = selection_model(weight_rule = "best", group = "pub")
    ),
    chains = 2L, adapt = 300L, burnin = 100L, sample = 400L, seed = 610L,
    convergence_checks = nc, silent = TRUE
  )
  expect_false(is.null(.analysis(fit)$selection))
  ic <- set_selection_likelihood_control(points_per_scramble = 256L, max_points_per_scramble = 4096L,
                                         relative_tolerance = 2e-3)
  orig_pts <- .analysis(fit)$selection$control$points_per_scramble

  dc <- list(samples = 400L, target_relative_mcse = 0.5, integration_control = ic)
  h_q <- suppressWarnings(hypothesis(fit, "intercept = 0", density_method = "qCMDE", density_control = dc))
  expect_true(is.finite(h_q$BF))
  h_i <- suppressWarnings(hypothesis(fit, "intercept = 0", density_method = "IWMDE", density_control = dc))
  expect_true(is.finite(h_i$BF))
  mm <- suppressWarnings(marginal_means(fit, parameter = "grp", bf = TRUE, hypothesis_control = list(density_method = "qCMDE", density_control = dc)))
  expect_s3_class(suppressWarnings(summary(mm)), "summary.marginal_means.brma")
  p_q <- suppressWarnings(prepare_plot(fit, kind = "posterior", parameter = "grp", density_method = "qCMDE",
                                       density_control = list(samples = 400L, n_points = 25L,
                                                              integration_control = ic)))
  expect_s3_class(p_q, "RoBMA_plot_data")
  # Verify stored analysis control was not mutated
  expect_identical(.analysis(fit)$selection$control$points_per_scramble, orig_pts)
})

test_that("hierarchical mean_centered random = ~ 1 | id/obs compiles and preserves parent variance across scales (Astra CP1 P2)", {
  set.seed(611)
  d <- data.frame(
    id = factor(rep(1:4, each = 3)),
    obs = factor(1:12),
    x = rep(c(-1, 0, 1), times = 4),
    se = rep(0.2, 12)
  )
  d$y <- 0.25 + rep(c(-0.4, 0.3, -0.2, 0.4), each = 3) + rnorm(12, 0, 0.2)
  nc <- set_convergence_checks(max_Rhat = NULL, min_ESS = NULL, max_error = NULL, max_SD_error = NULL)
  ph_mc <- prior_random(parameterization = "mean_centered")
  ph_nc <- prior_random(parameterization = "noncentered")

  # 1. Constant scale
  f1_mc <- brma.mv(yi = y, sei = se, random = ~ 1 | id/obs, data = d, measure = "SMD",
                   prior_heterogeneity = ph_mc, chains = 2L, adapt = 200L, burnin = 100L,
                   sample = 300L, seed = 612L, convergence_checks = nc, silent = TRUE)
  expect_s3_class(f1_mc, "brma")

  # 2. Shared varying scale = ~ x: must retain BOTH parent id and child obs contributions
  f2_mc <- brma.mv(yi = y, sei = se, random = ~ 1 | id/obs, scale = ~ x, data = d, measure = "SMD",
                   prior_heterogeneity = ph_mc, prior_scale = list(x = prior("point", list(0.2))),
                   chains = 2L, adapt = 300L, burnin = 100L, sample = 400L, seed = 613L,
                   convergence_checks = nc, silent = TRUE)
  f2_nc <- brma.mv(yi = y, sei = se, random = ~ 1 | id/obs, scale = ~ x, data = d, measure = "SMD",
                   prior_heterogeneity = ph_nc, prior_scale = list(x = prior("point", list(0.2))),
                   chains = 2L, adapt = 300L, burnin = 100L, sample = 400L, seed = 613L,
                   convergence_checks = nc, silent = TRUE)
  expect_lt(abs(mean(.analysis(f2_mc)$draws[, "tau"]) - mean(.analysis(f2_nc)$draws[, "tau"])), 0.12)
  expect_lt(abs(mean(.analysis(f2_mc)$draws[, "mu_intercept"]) - mean(.analysis(f2_nc)$draws[, "mu_intercept"])), 0.12)

  # 3. Component-specific varying scale
  f3_mc <- brma.mv(yi = y, sei = se, random = ~ 1 | id/obs, scale = list("component 1" = ~ x),
                   data = d, measure = "SMD", prior_heterogeneity = ph_mc,
                   chains = 2L, adapt = 200L, burnin = 100L, sample = 200L, seed = 614L,
                   convergence_checks = nc, silent = TRUE)
  expect_s3_class(f3_mc, "brma")
})
