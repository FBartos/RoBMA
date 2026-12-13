test_that("a shifted main effect keeps its own gate while a level difference cancels its intercept", {
  d <- expand.grid(x = 1:4, z = c(-1, 1), instance = 1:2)
  d$y <- (.12 * (d$x - 2.5) + .06) * d$z
  d$se <- .25
  fit <- BMA(yi = y, sei = se, mods = ~ x * z, data = d, measure = "SMD",
             prior_heterogeneity = prior("point", list(0)), prior_heterogeneity_null = NULL,
             seed = 35, chains = 2L, sample = 500L, burnin = 150L, adapt = 250L, convergence_checks = NULL)
  x <- as.matrix(as_draws_matrix(fit))
  on <- x[, "mu_z_indicator"] == 2
  original <- (x[, "mu_z"] - mean(d$x) / sd(d$x) * x[, "mu_x__xXx__z"]) / sd(d$z)
  expect_true(any(!on & x[, "mu_x__xXx__z_indicator"] == 2))
  p <- mean(original[on] > 0)
  expect_equal(hypothesis(fit, "z > 0", density_method = "KDE")$BF10, p / (1 - p), tolerance = 1e-5)
  expect_equal(prepare_plot(fit, "posterior", "z", conditional = TRUE)$payload$retained, sum(on))
})

test_that("averaging a centered five-level nuisance factor cancels it structurally", {
  d <- data.frame(y = rep(c(-.35, -.2, 0, .2, .4), 2), se = .25, g = factor(rep(letters[1:5], 2)))
  f <- BMA(yi = y, sei = se, mods = ~g, data = d, measure = "SMD", seed = 35, chains = 2L,
           sample = 300L, burnin = 100L, adapt = 300L, convergence_checks = NULL)
  m <- marginal_means(f, type = "conditional", parameter = "intercept")
  x <- as.matrix(as_draws_matrix(f))
  active <- x[, "mu_intercept_indicator"] == 2
  expect_identical(unname(.grid(.analysis(f), "intercept")$matrix[1, ]), c(1, rep(0, 4)))
  expect_equal(summary(m)$Mean, mean(x[active, "mu_intercept"]))
  expect_equal(summary(m)$BF10, hypothesis(f, "intercept = 0", density_method = "KDE")$BF10)
})

test_that("a declared null mechanism is independent of its name", {
  f <- RoBMA(yi = c(0, .1, .2, .3), sei = rep(.2, 4), measure = "SMD",
             prior_bias_null = prior_PET("point", list(.2)),
             prior_bias = prior_PEESE("point", list(.3)),
             chains = 2L, sample = 400L, seed = 1L, convergence_checks = NULL)
  inclusion <- mean(as_draws_matrix(f)[, "bias_indicator"] == 2)
  expect_equal(unname(coef(f)["bias (inclusion)"]), inclusion)
  table <- summary_models(f, include_mcmc_diagnostics = FALSE)$marginal[["Publication Bias"]]
  expect_identical(table$Hypothesis, c("Null", "Alternative"))
})

test_that("name collisions refuse before invoking JAGS", {
  d <- data.frame(y = c(.2,.3,.1), se = .1, bias = 1:3, effect = 3:1)
  for (formula in list(~bias, ~effect)) {
    expect_error(BMA(yi = y, sei = se, data = d, mods = formula, measure = "SMD"),
                 class = "RoBMA_input_error")
  }
})

test_that("both sides of a selection threshold include the endpoint", {
  zero <- prior("point", list(0))
  for (cut in c(.025, .05)) {
    se <- rep(.1, 2)
    y <- qnorm(1 - cut / 2) * se * c(-1, 1)
    fit <- bselmodel(yi = y, sei = se, measure = "SMD", effect_direction = "positive",
                     prior_effect = zero, prior_heterogeneity = zero,
                     prior_bias = prior_weightfunction("two-sided", cut, wf_fixed(c(1, .4))),
                     chains = 1L, sample = 10L, burnin = 0, adapt = 0, seed = 13, convergence_checks = NULL)
    target <- dnorm(y, 0, se, log = TRUE) - log(.4 + .6 * cut)
    expect_lt(max(abs(log_lik(fit)[1, ] - target)), 1e-5)
  }
})

test_that("single cell shapes survive quantiles and slab boundaries", {
  f <- BMA(yi = c(.1,.2,.3,.4), sei = rep(.3,4), measure = "SMD",
           prior_effect = prior("normal", list(0, .5), list(.1, Inf)),
           chains = 2L, sample = 500L, seed = 7L, convergence_checks = NULL)
  curve <- prepare_plot(f, "posterior", "mu", conditional = TRUE)$payload$curves
  expect_gte(min(curve$x), .1)
  expect_equal(nrow(summary(predict(f, probs = .5))), 4L)
  expect_equal(summary(predict(f, probs = .5))$CI_0.5, summary(predict(f))$Median)
})

test_that("a marginal plot keeps each level's event and stable calibrated scales", {
  d <- data.frame(g = factor(rep(c("A", "B"), 6)), x = 1:12,
                  y = rep(c(-.1,.2),6), se = .2)
  f <- BMA(yi = y, sei = se, data = d, mods = ~g, measure = "GEN",
           prior_unit_information_sd = 1, set_contrast_factor_predictors = "treatment",
           prior_effect = prior("normal", list(0, .3)), rescale_priors = 2,
           prior_mods_null = NULL, chains = 2L, sample = 500L, burnin = 150L,
           adapt = 500L, seed = 41L, convergence_checks = NULL)
  a <- .analysis(f)
  expect_equal(a$priors$mu_intercept$parameters$sd, .6)
  expect_equal(a$priors$mu_g$parameters$sd, .5)
  expect_equal(a$priors$tau$parameters$sd, .5)
  expect_equal(a$fit$model$inclusion[["g"]], .5)
  m <- marginal_means(f, type = "conditional", bf = FALSE)
  panel <- prepare_plot(m, "marginal_means", "g")
  expect_true(panel$payload$conditional)
  expect_equal(panel$payload$retained, c(sum(a$events[, "intercept"]),
                                         sum(a$events[, "intercept"] | a$events[, "g"])))
  expect_s3_class(draw_plot(panel, "ggplot"), "ggplot")
  expect_equal(hypothesis(f, "g[B] > 0")$BF10,
               hypothesis(f, "g[B] > 0", density_method = "KDE")$BF10)
  expect_s3_class(prepare_plot(f, "posterior", "heterogeneity"), "RoBMA_plot_data")
})

test_that("factor interaction reporting uses levels rather than internal columns", {
  d <- expand.grid(g = factor(letters[1:3]), x = 1:5)
  d$y <- d$x / 20
  d$se <- .3
  f <- BMA(yi = y, sei = se, data = d, mods = ~ x * g, measure = "SMD",
           chains = 2L, sample = 300L, burnin = 150L, adapt = 500L, seed = 31L, convergence_checks = NULL)
  block <- .display(f, "x:g")
  expect_equal(block$labels, paste0("x:g[dif: ", letters[1:3], "]"))
  expect_lt(max(abs(rowSums(block$values))), 1e-5)
  expect_false(any(grepl("__xXx__", names(coef(f)), fixed = TRUE)))
})
