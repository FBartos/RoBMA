test_that("Stage B2 RoBMA models contain no synthetic marker nodes and handle singleton clustered selection", {
  d <- data.frame(
    y = c(0.45, 0.12, 0.55, -0.05, 0.35, 0.22, 0.18, 0.41),
    se = c(0.20, 0.21, 0.19, 0.22, 0.18, 0.20, 0.17, 0.21),
    x = c(-1, 1, -0.5, 0.5, -0.8, 0.8, -0.2, 0.2),
    cl = factor(c(1, 1, 2, 2, 3, 3, 4, 4)),
    obs = factor(1:8)
  )
  nc <- set_convergence_checks(max_Rhat = NULL, min_ESS = NULL, max_error = NULL, max_SD_error = NULL)

  # Singleton clustered selection hits WorkingChartKind::kClusterBlock1x1 (kind == 4L)
  fit <- RoBMA.mv(
    yi = y, sei = se, mods = ~ x, random = list(~ 1 | cl, ~ 1 | obs), data = d, measure = "GEN",
    prior_effect = prior("normal", list(0, 1)),
    prior_heterogeneity = prior("normal", list(0, 0.5), list(0, Inf)),
    prior_mods = list(x = prior("normal", list(0, 1))),
    prior_bias = list(
      prior_weightfunction("one-sided", steps = c(0.05), weights = wf_cumulative(c(1, 1)),
        model = selection_model(estimate_random_effects = "integrate", other_random_effects = "condition",
                                weight_rule = "best", group = "obs"))
    ),
    chains = 2L, adapt = 60L, burnin = 30L, sample = 80L, seed = 712L,
    convergence_checks = nc, autofit = FALSE, silent = TRUE
  )

  expect_false(grepl("dbtplan|rmMark|rmControl", fit$analysis$model$program))
  expect_false(any(grepl("^rm(Mark|Control)", names(fit$analysis$model$data))))
  expect_identical(fit$analysis$model$sampler_plan_spec$version, 2L)
  kinds <- unlist(lapply(fit$analysis$model$sampler_plan_spec$groups, function(g) {
    lapply(g$entries, function(e) if (!is.null(e$working)) e$working$kind)
  }))
  expect_true(4L %in% kinds)
  expect_true("RoBMA::LocationBlock" %in% names(fit$analysis$fit$execution$samplers))
  expect_true(all(is.finite(as.matrix(fit$analysis$draws))))
})

test_that("Stage B2 handles all-exempt bias including selection-only prior-only FiniteReadout", {
  d <- data.frame(
    y = c(0.45, 0.12, 0.55, -0.05, 0.35, 0.22, 0.18, 0.41),
    se = c(0.20, 0.21, 0.19, 0.22, 0.18, 0.20, 0.17, 0.21)
  )
  nc <- set_convergence_checks(max_Rhat = NULL, min_ESS = NULL, max_error = NULL, max_SD_error = NULL)

  # All-exempt with PET + selection: branch is informative via PET, weights are prior-only
  f_pet <- RoBMA(
    yi = y, sei = se, data = d, measure = "GEN",
    bias_exempt = rep(TRUE, nrow(d)),
    prior_effect = prior("normal", list(0, 1)),
    prior_heterogeneity = prior("normal", list(0, 0.5), list(0, Inf)),
    prior_bias = list(
      prior_PET("normal", list(0, 1), list(0, Inf)),
      prior_weightfunction("one-sided", steps = c(0.05), weights = wf_cumulative(c(1, 1)))
    ),
    chains = 2L, adapt = 60L, burnin = 30L, sample = 80L, seed = 709L,
    convergence_checks = nc, autofit = FALSE, silent = TRUE
  )
  expect_true(all(is.finite(as.matrix(f_pet$analysis$draws))))

  # All-exempt selection-only: branch is prior-only and FiniteReadout returns exact prior probabilities
  old_prob <- RoBMA.get_option("sampler.probabilities")
  on.exit(RoBMA.options(sampler.probabilities = old_prob), add = TRUE)
  RoBMA.options(sampler.probabilities = "bias_indicator")
  f_sel_only <- RoBMA(
    yi = y, sei = se, data = d, measure = "GEN",
    bias_exempt = rep(TRUE, nrow(d)),
    prior_effect = prior("normal", list(0, 1)),
    prior_heterogeneity = prior("normal", list(0, 0.5), list(0, Inf)),
    prior_bias = list(
      prior_weightfunction("one-sided", steps = c(0.05), weights = wf_cumulative(c(1, 1)))
    ),
    chains = 2L, adapt = 60L, burnin = 30L, sample = 80L, seed = 710L,
    convergence_checks = nc, autofit = FALSE, silent = TRUE
  )
  info <- selection_sampler_info(fit = f_sel_only)
  probs <- attr(info, "probabilities")$bias_indicator
  expect_identical(dim(probs), c(160L, 2L))
  expect_equal(unname(probs), matrix(0.5, 160L, 2L), tolerance = 1e-12)
})

test_that("Stage B2 preserves sampler reports and FiniteReadout across uneven PSOCK cores and update()", {
  d <- data.frame(
    y = c(0.45, 0.12, 0.55, -0.05, 0.35, 0.22, 0.18, 0.41),
    se = c(0.20, 0.21, 0.19, 0.22, 0.18, 0.20, 0.17, 0.21)
  )
  nc <- set_convergence_checks(max_Rhat = NULL, min_ESS = NULL, max_error = NULL, max_SD_error = NULL)
  old_prob <- RoBMA.get_option("sampler.probabilities")
  on.exit(RoBMA.options(sampler.probabilities = old_prob), add = TRUE)
  RoBMA.options(sampler.probabilities = "bias_indicator")

  fit <- RoBMA(
    yi = y, sei = se, data = d, measure = "GEN",
    prior_effect = prior("normal", list(0, 1)),
    prior_heterogeneity = prior("normal", list(0, 0.5), list(0, Inf)),
    prior_bias = list(
      prior_PET("normal", list(0, 1), list(0, Inf)),
      prior_weightfunction("one-sided", steps = c(0.05), weights = wf_cumulative(c(1, 1)))
    ),
    chains = 3L, parallel = TRUE, cores = 2L,
    adapt = 60L, burnin = 30L, sample = 80L, seed = 711L,
    convergence_checks = nc, autofit = FALSE, silent = TRUE
  )
  info <- selection_sampler_info(fit = fit)
  probs <- attr(info, "probabilities")$bias_indicator
  expect_true(isTRUE(info$complete))
  expect_identical(dim(probs), c(240L, 3L))
  expect_true(all(abs(rowSums(probs) - 1) < 1e-8))

  ext <- update(fit, sample_extend = 40L)
  info_ext <- selection_sampler_info(fit = ext)
  probs_ext <- attr(info_ext, "probabilities")$bias_indicator
  expect_true(isTRUE(info_ext$complete))
  expect_identical(dim(probs_ext), c(360L, 3L))
  expect_true(all(abs(rowSums(probs_ext) - 1) < 1e-8))
})

test_that("Stage B2 handles single-model all-exempt bselmodel() under both sampler policies", {
  d <- data.frame(
    y = c(0.45, 0.12, 0.55, -0.05, 0.35, 0.22, 0.18, 0.41),
    se = c(0.20, 0.21, 0.19, 0.22, 0.18, 0.20, 0.17, 0.21),
    x = c(-1, 1, -0.5, 0.5, -0.8, 0.8, -0.2, 0.2),
    cl = factor(c(1, 1, 2, 2, 3, 3, 4, 4))
  )
  nc <- set_convergence_checks(max_Rhat = NULL, min_ESS = NULL, max_error = NULL, max_SD_error = NULL)
  old_sel <- RoBMA.get_option("selection.sampler")
  on.exit(RoBMA.options(selection.sampler = old_sel), add = TRUE)

  for (pol in c("slice.coarse", "slice")) {
    RoBMA.options(selection.sampler = pol)
    f1 <- bselmodel(
      yi = y, sei = se, data = d, measure = "GEN",
      bias_exempt = rep(TRUE, nrow(d)),
      prior_effect = prior("normal", list(0, 1)),
      prior_heterogeneity = prior("normal", list(0, 0.5), list(0, Inf)),
      prior_bias = prior_weightfunction("one-sided", steps = c(0.05, 0.10), weights = wf_cumulative(c(1, 1, 1))),
      chains = 2L, adapt = 50L, burnin = 25L, sample = 60L, seed = 720L,
      convergence_checks = nc, silent = TRUE
    )
    expect_true(isTRUE(selection_sampler_info(fit = f1)$complete))
    expect_true(all(is.finite(as.matrix(f1$analysis$draws))))
  }
  RoBMA.options(selection.sampler = "slice.coarse")
  f_mod_cl <- bselmodel(
    yi = y, sei = se, mods = ~ x, cluster = cl, data = d, measure = "GEN",
    bias_exempt = rep(TRUE, nrow(d)),
    prior_effect = prior("normal", list(0, 1)),
    prior_heterogeneity = prior("normal", list(0, 0.5), list(0, Inf)),
    prior_mods = list(x = prior("normal", list(0, 1))),
    prior_bias = prior_weightfunction("one-sided", steps = c(0.05), weights = wf_cumulative(c(1, 1))),
    chains = 2L, adapt = 50L, burnin = 25L, sample = 60L, seed = 721L,
    convergence_checks = nc, silent = TRUE
  )
  expect_true(isTRUE(selection_sampler_info(fit = f_mod_cl)$complete))
  expect_true(all(is.finite(as.matrix(f_mod_cl$analysis$draws))))
})

test_that("Stage B2 handles mean-centered models with identically zero interaction columns", {
  d <- data.frame(
    y = c(0.45, 0.12, 0.55, -0.05, 0.35, 0.22, 0.18, 0.41),
    se = c(0.20, 0.21, 0.19, 0.22, 0.18, 0.20, 0.17, 0.21),
    x = c(1, 2, 1, 2, 0, 0, 0, 0),
    z = c(0, 0, 0, 0, 1, 2, 1, 2),
    cl = factor(c(1, 1, 2, 2, 3, 3, 4, 4))
  )
  nc <- set_convergence_checks(max_Rhat = NULL, min_ESS = NULL, max_error = NULL, max_SD_error = NULL)
  fit <- BMA.mv(
    yi = y, sei = se, mods = ~ x * z, random = ~ 1 | cl, data = d, measure = "SMD",
    standardize_continuous_predictors = FALSE,
    prior_effect = prior("normal", list(0, 1)),
    prior_mods = list(x = prior("normal", list(0, 1)), z = prior("normal", list(0, 1)),
                      "x:z" = prior("normal", list(0, 1))),
    prior_heterogeneity = prior_random(cl = random_block(parameterization = "mean_centered")),
    prior_heterogeneity_null = NULL,
    chains = 2L, adapt = 60L, burnin = 30L, sample = 80L, seed = 722L,
    convergence_checks = nc, autofit = FALSE, silent = TRUE
  )
  expect_true("RoBMA::LocationBlock" %in% names(fit$analysis$fit$execution$samplers))
  expect_true(all(is.finite(as.matrix(fit$analysis$draws))))
})
