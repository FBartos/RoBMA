test_that("public factor operations share one fitted population", {
  d <- data.frame(yi = c(.21, -.19, .25, .49, -.13, .14, .42, -.01, .26, .4, -.14, .02),
                  sei = rep(c(.15, .21, .24), 4), g1 = factor(rep(c("a", "b"), 6)))
  fit <- BMA(yi = yi, sei = sei, data = d, mods = ~g1, measure = "GEN",
             prior_unit_information_sd = 1, chains = 2L, sample = 500L, burnin = 250L,
             adapt = 500L, seed = 35L, silent = TRUE,
             convergence_checks = set_convergence_checks(max_Rhat = NULL, min_ESS = NULL))
  means <- marginal_means(fit, bf = FALSE)
  grid <- marginal_grid(means, "g1")
  x <- posterior::as_draws_matrix(fit, include_auxiliary = TRUE, coefficient_coding = "raw")
  mu <- as.numeric(x[, "mu_intercept"])
  g <- as.numeric(x[, "mu_g1{1}"])
  expect_lt(max(abs(grid$draws - cbind(mu-g, mu+g))), 1e-5)
  expect_lt(max(abs(grid$draws - predict(fit, newdata = grid$data))), 1e-5)
  conditional <- predict(fit, conditional = TRUE)
  expect_equal(nrow(conditional), sum(x[, "mu_intercept_indicator"] == 2))
  test <- function(object) hypothesis(object, "g1[a] = g1[b]", density_method = "KDE")
  expect_equal(attr(test(fit), "raw_log_BF"), attr(test(means), "raw_log_BF"), tolerance = 1e-5)
  expect_error(hypothesis(fit, "g1[a] = g1[b]", density_method = "KDE", conditional = FALSE),
               class = "BayesTools_linear_target_unavailable")
  expect_error(predict(fit, newdata = data.frame(g1 = "unknown")), class = "BayesTools_design_level")
  fresh <- update(unserialize(serialize(fit, NULL)), sample_extend = 50L, adapt = 100L)
  expect_identical(as_draws_array(fresh), as_draws_array(update(fit, sample_extend = 50L, adapt = 100L)))
  expect_equal(nrow(as_draws_matrix(fit)), 1000L)
  expect_equal(nrow(as_draws_matrix(fresh)), 1100L)
  # This is deliberately a short run. Keep the low-information diagnostic
  # and verify that both public calls request the same target.
  small <- function(object) {
    withCallingHandlers(hypothesis(object, "g1[a] = g1[b]", density_method = "qCMDE"),
      RoBMA_density_ordinate_warning = function(w) {
        expect_true(nzchar(conditionMessage(w)))
        invokeRestart("muffleWarning")
      })
  }
  expect_equal(attr(small(fit), "raw_log_BF"), attr(small(means), "raw_log_BF"), tolerance = 1e-5)
})

test_that("unimplemented scientific choices cannot fall through to simpler models", {
  for (call in list(quote(brma(1:4, sei = rep(.2, 4), scale = 0, measure = "SMD")),
                    quote(BMA(1:4, sei = rep(.2, 4), cluster = c(1,2,3,NA), measure = "SMD")),
                    quote(brma(1:4, sei = rep(.2, 4), weights = c(1,2,-1,1), measure = "SMD")))) {
    expect_error(eval(call), class = "RoBMA_input_error")
  }
  old <- structure(list(fit = list()), class = "brma")
  for (method in list(summary, coef, predict, log_lik, marginal_means, add_loo, update)) {
    expect_error(method(old), class = "RoBMA_refit_required")
  }
})
