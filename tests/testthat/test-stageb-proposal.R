test_that("Stage B typed proposal protocol is reproducible across interleaved exact, screened, and multi-chain fits", {
  d <- data.frame(y = c(.38, .12, -.05, .44, .21, .02), se = rep(.2, 6), id = factor(1:6), pub = rep(1:3, each = 2L))
  V <- diag(.036, 6L) + .004 * outer(d$pub, d$pub, "==")

  fit_mv_a <- bselmodel.mv(
    yi = y, V = V, random = ~1 | pub / id, data = d, measure = "SMD",
    effect_direction = "positive",
    prior_effect = prior("normal", list(0, 1)),
    prior_heterogeneity = prior("normal", list(0, .5), list(0, Inf)),
    prior_bias = prior_weightfunction("one-sided", .05, wf_cumulative(c(1, 1))),
    chains = 2L, adapt = 200L, burnin = 50L, sample = 60L, seed = 91L,
    silent = TRUE, convergence_checks = NULL
  )

  # Interleave a different exact-only best-rule fit and a univariate fit in the same session
  fit_best <- bselmodel(
    yi = y, sei = se, data = d, measure = "SMD", effect_direction = "positive",
    prior_effect = prior("normal", list(0, 1)),
    prior_heterogeneity = prior("normal", list(0, .5), list(0, Inf)),
    prior_bias = prior_weightfunction("one-sided", .05, wf_fixed(c(1, .3)),
      model = selection_model(weight_rule = "best", group = "pub")),
    chains = 2L, adapt = 200L, burnin = 50L, sample = 60L, seed = 92L,
    silent = TRUE, convergence_checks = NULL
  )
  fit_plain <- brma(
    yi = y, sei = se, data = d, measure = "SMD",
    chains = 2L, adapt = 200L, burnin = 50L, sample = 60L, seed = 93L,
    silent = TRUE, convergence_checks = NULL
  )

  # Re-run the first screened MV fit with the same seed: must match bit-for-bit (zero proposal leak)
  fit_mv_b <- bselmodel.mv(
    yi = y, V = V, random = ~1 | pub / id, data = d, measure = "SMD",
    effect_direction = "positive",
    prior_effect = prior("normal", list(0, 1)),
    prior_heterogeneity = prior("normal", list(0, .5), list(0, Inf)),
    prior_bias = prior_weightfunction("one-sided", .05, wf_cumulative(c(1, 1))),
    chains = 2L, adapt = 200L, burnin = 50L, sample = 60L, seed = 91L,
    silent = TRUE, convergence_checks = NULL
  )

  expect_equal(.analysis(fit_mv_a)$draws, .analysis(fit_mv_b)$draws, tolerance = 1e-12)
  expect_true(all(is.finite(.analysis(fit_best)$draws)))
  expect_true(all(is.finite(.analysis(fit_plain)$draws)))

  # Round-trip saveRDS / readRDS + update + conditional zplot
  tf <- tempfile(fileext = ".rds")
  on.exit(unlink(tf), add = TRUE)
  saveRDS(fit_mv_a, tf)
  restored <- readRDS(tf)
  extended <- stats::update(restored, sample_extend = 20L, adapt = 100L)
  expect_equal(nrow(.analysis(extended)$draws), nrow(.analysis(fit_mv_a)$draws) + 40L)
  z_rest <- as_zplot(restored, conditioning_depth = "estimate", max_samples = 20L)
  expect_true(all(is.finite(z_rest$zplot$estimates$EDR)))
})

test_that("BayesTools C ABI v1 and native kernel exports are active", {
  expect_true(is.function(BayesTools::bt_model_add_monitors))
  expect_true(is.function(BayesTools::bt_reflect_kde))
  expect_true(is.function(BayesTools::bt_beta_product_log_pdf))
  expect_true(is.finite(BayesTools::bt_beta_product_log_pdf(c(1, 2), c(1, 1), 0.5)))
})
