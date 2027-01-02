test_that("product-space bridge on gated BMA ensemble matches exact quadrature and flags unvisited rare null", {
  # Adequately explored gated BMA where all 4 discrete states mix across chains
  dat_ok <- data.frame(
    y = c(0.05, 0.22, -0.04, 0.31, 0.08, 0.19),
    se = c(0.19, 0.21, 0.16, 0.22, 0.18, 0.20)
  )
  fit_ok <- BMA(
    yi = y, sei = se, data = dat_ok, measure = "SMD",
    prior_effect = prior("normal", list(0, 1)),
    prior_heterogeneity = prior("normal", list(0, 0.5), truncation = list(0, Inf)),
    prior_effect_null = prior("point", list(0)),
    prior_heterogeneity_null = prior("point", list(0)),
    chains = 2L, sample = 1500L, burnin = 300L, adapt = 300L,
    seed = 201L, silent = TRUE, autofit = FALSE, convergence_checks = NULL
  )
  quad_ok <- add_marglik(fit_ok, method = "quadrature")
  br_n <- add_marglik(fit_ok, method = "normal")
  br_w <- add_marglik(fit_ok, method = "warp3")

  expect_true(isTRUE(br_n$analysis$results$bridge$product_space))
  expect_true(isTRUE(br_n$analysis$results$bridge$usable_evidence))
  expect_lt(abs(logml(br_n) - logml(quad_ok)), max(0.05, 4 * br_n$analysis$results$bridge$mcse_logml))
  expect_lt(abs(logml(br_w) - logml(quad_ok)), max(0.05, 4 * br_w$analysis$results$bridge$mcse_logml))

  # Rejection regression: stronger signal where the 0-D (0, 0) null carries
  # ~0.007% exact mass (> 1e-6) but receives 0 MCMC visits -> flagged unusable.
  dat_rare <- data.frame(
    y = c(0.18, 0.42, 0.31, 0.55, 0.22, 0.37) + 0.05,
    se = c(0.19, 0.21, 0.16, 0.22, 0.18, 0.20)
  )
  fit_rare <- BMA(
    yi = y, sei = se, data = dat_rare, measure = "SMD",
    prior_effect = prior("normal", list(0, 1)),
    prior_heterogeneity = prior("normal", list(0, 0.5), truncation = list(0, Inf)),
    prior_effect_null = prior("point", list(0)),
    prior_heterogeneity_null = prior("point", list(0)),
    chains = 2L, sample = 1200L, burnin = 300L, adapt = 300L,
    seed = 201L, silent = TRUE, autofit = FALSE, convergence_checks = NULL
  )
  expect_warning(br_rare <- add_marglik(fit_rare, method = "normal"),
                 class = "BayesTools_marglik_unexplored_states")
  expect_false(isTRUE(br_rare$analysis$results$bridge$usable_evidence))
  expect_error(logml(br_rare), class = "BayesTools_marglik_unusable")
})

test_that("product-space bridge on multi-branch RoBMA (none + PET + coarse/fine nested selection) matches exact branch enumeration", {
  dat <- data.frame(
    y = c(0.18, 0.42, 0.31, 0.55, 0.22, 0.49, 0.15, 0.38),
    se = c(0.19, 0.21, 0.16, 0.22, 0.18, 0.20, 0.17, 0.21)
  )
  p_eff <- prior("normal", list(0, 1))
  p_het <- prior("normal", list(0, 0.5), truncation = list(0, Inf))
  p_pet <- prior_PET("normal", list(0, 1), list(0, Inf))
  p_coarse <- prior_weightfunction("one-sided", steps = c(0.05, 0.10), weights = wf_cumulative(c(1, 1, 1)))
  p_fine <- prior_weightfunction("one-sided", steps = c(0.025, 0.05, 0.10), weights = wf_cumulative(c(1, 1, 1, 1)))

  # Fit joint multi-branch ensemble (activates coarse/fine nested weight parameterization!)
  fit_joint <- RoBMA(
    yi = y, sei = se, data = dat, measure = "SMD",
    prior_effect = p_eff, prior_heterogeneity = p_het,
    prior_bias = list(p_pet, p_coarse, p_fine),
    prior_effect_null = NULL, prior_heterogeneity_null = NULL,
    prior_bias_null = prior_none(),
    chains = 2L, sample = 1500L, burnin = 400L, adapt = 400L,
    seed = 202L, silent = TRUE, autofit = FALSE, convergence_checks = NULL
  )
  expect_true(isTRUE(fit_joint$analysis$nested_weights$realized))
  fit_joint <- add_marglik(fit_joint, method = "normal")
  br <- fit_joint$analysis$results$bridge
  expect_true(isTRUE(br$product_space))
  expect_true(is.finite(logml(fit_joint)))

  # Independent reference: fit each of the 4 bias branches individually & combine via logsumexp
  branches <- list(
    list(b = NULL, b0 = prior_none()),
    list(b = p_pet, b0 = NULL),
    list(b = p_coarse, b0 = NULL),
    list(b = p_fine, b0 = NULL)
  )
  branch_logml <- vapply(seq_along(branches), function(j) {
    fj <- RoBMA(
      yi = y, sei = se, data = dat, measure = "SMD",
      prior_effect = p_eff, prior_heterogeneity = p_het,
      prior_bias = branches[[j]]$b,
      prior_effect_null = NULL, prior_heterogeneity_null = NULL,
      prior_bias_null = branches[[j]]$b0,
      chains = 2L, sample = 1200L, burnin = 300L, adapt = 300L,
      seed = 210L + j, silent = TRUE, autofit = FALSE, convergence_checks = NULL
    )
    fj <- add_marglik(fj, method = "normal")
    logml(fj)
  }, numeric(1))
  w_prior <- fit_joint$analysis$bias$prior
  terms <- log(w_prior) + branch_logml
  exact_enum <- max(terms) + log(sum(exp(terms - max(terms))))

  expect_lt(abs(logml(fit_joint) - exact_enum), max(0.12, 5 * br$mcse_logml))
})

test_that("product-space bridge supports sparse cumulative selection weights in a multi-branch mixture", {
  dat <- data.frame(
    y = c(0.18, 0.42, 0.31, 0.55, 0.22, 0.49),
    se = c(0.19, 0.21, 0.16, 0.22, 0.18, 0.20)
  )
  p_sparse <- prior_weightfunction("one-sided", steps = c(0.05), weights = wf_cumulative(c(0.25, 0.25)))
  fit <- RoBMA(
    yi = y, sei = se, data = dat, measure = "SMD",
    prior_effect = prior("normal", list(0, 1)),
    prior_heterogeneity = prior("point", list(0.2)),
    prior_bias = p_sparse,
    prior_effect_null = NULL, prior_heterogeneity_null = NULL,
    prior_bias_null = prior_none(),
    chains = 2L, sample = 800L, burnin = 200L, adapt = 200L,
    seed = 205L, silent = TRUE, autofit = FALSE, convergence_checks = NULL
  )
  expect_true(length(fit$analysis$bias$odds_by_branch[[2L]]) == 1L)
  fit <- add_marglik(fit, method = "normal")
  expect_true(is.finite(logml(fit)))
  expect_true(isTRUE(fit$analysis$results$bridge$product_space))
})

test_that("Fable P2-1: add_marglik certifies negligible unvisited Gaussian states on BCG without poisoning logml()", {
  bcg <- data.frame(
    tpos = c(4, 6, 3, 62, 33, 180, 8, 505, 29, 17, 186, 5, 27),
    tneg = c(119, 300, 228, 13536, 5036, 1361, 2537, 87886, 7470, 1699, 50448, 2493, 16886),
    cpos = c(11, 29, 11, 248, 47, 372, 10, 499, 45, 65, 141, 3, 29),
    cneg = c(128, 274, 209, 12619, 5761, 1079, 619, 87892, 7232, 1600, 27197, 2338, 17825)
  )
  bcg$yi <- with(bcg, log((tpos / (tpos + tneg)) / (cpos / (cpos + cneg))))
  bcg$sei <- with(bcg, sqrt(1 / tpos - 1 / (tpos + tneg) + 1 / cpos - 1 / (cpos + cneg)))
  fit <- BMA(
    yi = yi, sei = sei, data = bcg, measure = "GEN",
    prior_effect = prior("normal", list(0, 1)),
    prior_heterogeneity = prior("normal", list(0, 0.5), truncation = list(0, Inf)),
    chains = 3L, sample = 2000L, burnin = 500L, adapt = 400L,
    seed = 1L, silent = TRUE, autofit = FALSE, convergence_checks = NULL
  )
  lm_exact <- logml(fit)
  expect_true(is.finite(lm_exact))
  fit_b <- add_marglik(fit)
  br <- fit_b$analysis$results$bridge
  expect_true(isTRUE(br$product_space))
  expect_true(isTRUE(br$usable_evidence))
  expect_lt(br$n_states_visited, br$n_states_declared)
  expect_lt(abs(logml(fit_b) - lm_exact), max(0.05, 5 * br$mcse_logml))
  expect_equal(bf(fit_b, fit_b)$bf, 1, tolerance = 1e-12)
})
