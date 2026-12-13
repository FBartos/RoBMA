source(testthat::test_path("common-functions.R"))

test_that("the joint factor contrast is resolved before inclusion and survives reload", {
  skip_if_not_certification("Fresh analyses run in the analysis-record case.")
  skip_if_not_installed("rjags")
  dat <- data.frame(yi = c(.21, -.19, .25, .49, -.13, .14, .42, -.01, .26, .4, -.14, .02),
                    sei = rep(c(.15, .21, .24), 4), g1 = factor(rep(c("a", "b"), 6)))
  fit <- BMA(yi = yi, sei = sei, data = dat, mods = ~g1, measure = "GEN",
             prior_unit_information_sd = 1, chains = 2L, sample = 500L,
             burnin = 250L, adapt = 350L, seed = 35L, parallel = FALSE,
             silent = TRUE, convergence_checks = set_convergence_checks(max_Rhat = NULL, min_ESS = NULL))
  first <- BayesTools::bt_source_id(fit$fit)
  raw <- posterior::as_draws_matrix(fit, include_auxiliary = TRUE)
  view <- BayesTools::bt_samples(BayesTools::bt_draws(fit$fit),
    c("mu_intercept", "mu_g1", "mu_intercept_indicator", "mu_g1_indicator"))
  intercept <- BayesTools::quantity_source("mu_intercept", gate = list(id = "mu_intercept_indicator", domain = 1:2, open = 2))
  slope <- BayesTools::quantity_source("mu_g1", gate = list(id = "mu_g1_indicator", domain = 1:2, open = 2))
  a <- BayesTools::quantity_linear(list(intercept, slope), c(1, -1))
  b <- BayesTools::quantity_linear(list(intercept, slope), c(1, 1))
  difference <- BayesTools::quantity_linear(list(a, b), c(1, -1))
  result <- BayesTools::quantity_evaluate(difference, view)
  expect_equal(result$included, as.numeric(raw[, "mu_g1_indicator"]) == 2, ignore_attr = TRUE)
  means <- marginal_means(fit, bf = FALSE, density_method = "KDE")
  grid <- marginal_grid(means, "g1")
  expect_lt(max(abs(result$values - (grid$draws[, 1L] - grid$draws[, 2L]))), 1e-5)
  log_bf <- function(x) attr(hypothesis(x, "g1[a] = g1[b]", density_method = "KDE", seed = 1), "raw_log_BF")
  expect_lt(abs(log_bf(fit) - log_bf(means)), 1e-5)

  # Swapping intact marginal values can preserve the entire univariate
  # posterior. The source binding must still reject the changed pairing.
  block <- means$inference$averaged$mu_g1
  changed <- block
  changed[[2L]][] <- rev(as.numeric(block[[2L]]))
  expect_error(BayesTools::hypothesis_linear_target(changed, "mu_g1[a] - mu_g1[b] = 0", "mu_g1"),
               class = "BayesTools_incompatible_population")
  stale <- fit
  attr(stale, "analysis") <- NULL
  for (method in list(summary, coef, print, log_lik, predict, posterior::as_draws_array,
                      logml, marginal_means, function(x) prepare_plot(x, "models"),
                      function(x) update(x, sample_extend = 50L))) {
    expect_error(method(stale), class = "RoBMA_refit_required")
  }
  expect_error(post_prob(fit, stale), class = "RoBMA_refit_required")
  expect_error(remove_selection_cache(stale), class = "RoBMA_refit_required")
  label <- expression(mu[1])
  prepared <- prepare_plot(fit, "posterior", parameter = "mu")
  expect_s3_class(draw_plot(prepared, "ggplot", xlab = label), "ggplot")
  expect_s3_class(plot(fit, "mu", plot_type = "ggplot", xlab = label), "ggplot")
  old_means <- means
  old_means$source_object <- stale
  expect_error(summary(old_means, bf = FALSE), class = "RoBMA_refit_required")
  old_z <- stale
  class(old_z) <- c("zplot_brma", class(stale))
  expect_error(summary(old_z), class = "RoBMA_refit_required")
  restored <- unserialize(serialize(fit, NULL))
  extended <- update(restored, sample_extend = 50L, adapt = 100L)
  expect_identical(first, BayesTools::bt_source_id(fit$fit))
  expect_false(identical(first, BayesTools::bt_source_id(extended$fit)))
  expect_equal(dim(posterior::as_draws_array(extended))[1:2], c(550, 2), ignore_attr = TRUE)
  expect_error(BayesTools::bt_marginal_grid(extended$fit, block), class = "BayesTools_population_error")
  substituted <- means
  substituted$source_object <- extended
  expect_error(summary(substituted, bf = FALSE), class = "RoBMA_refit_required")
  expect_error(log_bf(substituted), class = "RoBMA_refit_required")
  expect_error(marginal_grid(substituted, "g1"), class = "RoBMA_refit_required")
  z <- as_zplot(fit, max_samples = Inf, significance_level = 1.8)
  fresh <- update(z, sample_extend = 50L, adapt = 100L)
  expect_length(fresh$zplot$estimates$EDR, 1100L)
  expect_equal(fresh$zplot$estimates, as_zplot(extended, max_samples = Inf,
                                             significance_level = 1.8)$zplot$estimates)
  dropped <- update(z, sample_extend = 50L, adapt = 100L, recompute = "drop")
  expect_null(dropped$zplot)
  expect_false(inherits(dropped, "zplot_brma"))
})
