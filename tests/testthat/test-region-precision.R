test_that("sorting posterior observations affects precision and leaves odds intact", {
  values <- rep(c(-1, 1), 200)
  run <- function(x) .scalar_hypothesis(x, "x > 0", parameter = "x", prior = prior("normal", list(0, 1)),
                               density_method = "normal")
  alternate <- run(values)
  clustered <- run(sort(values))
  expect_equal(alternate$BF, 1)
  expect_equal(clustered$BF, alternate$BF)
  expect_equal(alternate$BF_error, 200 / sqrt(399))
  expect_gt(clustered$BF_error, 5 * alternate$BF_error)
})

test_that("a reported Bayes factor retains warnings from either side", {
  fit <- brma(yi = c(-.2,.1,.25,.35), sei = rep(.4, 4), measure = "GEN",
              prior_effect = prior("normal", list(0, .8)),
              prior_heterogeneity = prior("point", list(0)), chains = 2L,
              sample = 300L, burnin = 200L, adapt = 500L, seed = 6L,
              silent = TRUE, convergence_checks = NULL)
  run <- function(n) hypothesis(fit, "mu < 0 vs mu = 0 vs mu > 0",
                               density_control = list(samples = n), include_pairwise = FALSE)
  expect_warning(h <- run(50L), class = "RoBMA_density_ordinate_warning")
  d <- density_diagnostics(h)
  expect_equal(nrow(d), 3L)
  expect_true(all(d$target_met & !d$bf_grade_met))
  expect_true(all(grepl("fewer than 100", h$warning)))
  expect_identical(h$warning, d$warnings)
  expect_equal(nrow(density_diagnostics(h[3L, , drop = FALSE])), 1L)
  full <- run(500L)
  expect_true(all(density_diagnostics(full)$bf_grade_met))
  expect_true(all(is.na(full$warning)))
  expect_equal(full$BF10, h$BF10, tolerance = 1e-5)
})

test_that("a resolver ambiguity survives parsing with its public condition classes", {
  d <- data.frame(y = c(.21, -.19, .25, .49, -.13, .14, .42, -.01, .26, .4, -.14, .02),
                  x = seq(-1, 1, length.out = 12))
  fit <- brma(yi = y, sei = rep(.2, 12), data = d, mods = ~ x, scale = ~ x, measure = "GEN",
              prior_unit_information_sd = 1, chains = 1L, sample = 120L, burnin = 100L,
              adapt = 500L, seed = 35L, silent = TRUE, convergence_checks = NULL)
  for (statement in c("x > 0", "2 * x > 0")) {
    issue <- tryCatch(hypothesis(fit, statement), error = identity)
    expect_s3_class(issue, "BayesTools_hypothesis_ambiguous")
    expect_s3_class(issue, "BayesTools_hypothesis_statement")
    expect_match(conditionMessage(issue), "mu_x.*log_tau_x")
  }
  expect_error(hypothesis(fit, "mu_x * mu_x > 0"), class = "RoBMA_input_error")
})
