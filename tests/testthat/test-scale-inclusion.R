test_that("zero heterogeneity with a scale formula has the Bayes factors of the marginal likelihoods", {
  set.seed(1)
  n <- 20L
  d <- data.frame(se = runif(n, .1, .3), x = rnorm(n))
  d$y <- rnorm(n, .1, sqrt(d$se^2 + (.12 * exp(.4 * d$x))^2))
  fit <- BMA(yi = y, sei = se, data = d, measure = "SMD", scale = ~ x, prior_effect = prior("normal", list(0, .7)),
             prior_heterogeneity = prior("normal", list(0, .35), list(0, Inf)), prior_scale = list(x = prior("normal", list(0, .5))),
             chains = 4L, sample = 6000L, burnin = 500L, adapt = 1000L, seed = 1L, silent = TRUE, convergence_checks = NULL)
  x <- as.numeric(scale(d$x))
  # the effect is integrated analytically, and the SD and the slope on a grid
  likelihood <- function(effect, tau, slope) {
    weight <- 1 / (d$se^2 + (tau * exp(slope * x))^2)
    log_density <- .5 * sum(log(weight / (2 * pi))) - .5 * sum(weight * d$y^2)
    if (effect) {
      precision <- sum(weight) + 1 / .7^2
      log_density <- log_density - .5 * log(precision * .7^2) + .5 * sum(weight * d$y)^2 / precision
    }
    exp(log_density)
  }
  average <- function(slopes, weights) {
    tau <- seq(.01, 1.99, .02)
    mean(vapply(c(FALSE, TRUE), function(effect) {
      sum(.02 * 2 * stats::dnorm(tau, 0, .35) * vapply(tau, function(t) sum(weights * vapply(slopes, function(b) likelihood(effect, t, b), 0)), 0))
    }, 0))
  }
  slopes <- seq(-2, 2, .1)
  absent <- mean(c(likelihood(FALSE, 0, 0), likelihood(TRUE, 0, 0)))
  constant <- average(0, 1)
  varying <- average(slopes, .1 * stats::dnorm(slopes, 0, .5))
  tables <- summary(fit)$tables
  bayes_factor <- function(table, row) {
    table <- as.data.frame(table)
    table$inclusion_BF[table$parameter == row]
  }
  expect_lt(abs(bayes_factor(tables[["inclusion"]], "Heterogeneity") / ((constant + varying) / 2 / absent) - 1), .1)
  expect_lt(abs(bayes_factor(tables[["inclusion scale"]], "x") / (varying / constant) - 1), .1)

  # the scale predictor has an effect only in models with heterogeneity
  draws <- unclass(as_draws_matrix(fit))
  on <- .analysis(fit)$events[, "tau"]
  included <- .draw_events(.analysis(fit))[["log_tau_x"]]
  expect_identical(unname(is.na(draws[, "log_tau_x"])), unname(!on))
  expect_equal(as.data.frame(tables[["inclusion scale"]])$post_prob, mean(included[on]))
  expect_equal(unname(coef(fit)["(log_tau) x (inclusion)"]), mean(included[on]))
  expect_equal(unname(coef(fit)["(log_tau) x"]), mean(draws[on, "log_tau_x"]))
  text <- capture.output(print(summary(fit)))
  expect_match(text, "The inclusion of a scale predictor is counted only in the models with heterogeneity.", fixed = TRUE, all = FALSE)
  expect_match(text, sprintf("Scale predictors are defined for %d of %d draws with positive heterogeneity.", sum(on), length(on)), fixed = TRUE, all = FALSE)

  # one model without heterogeneity for each prior of the effect
  models <- as.data.frame(summary_models(fit, type = "individual")$individual)
  expect_identical(nrow(models), 6L)
  expect_equal(sort(models$prior_prob), c(rep(.125, 4L), rep(.25, 2L)))
  expect_equal(sum(models$post_prob[models$prior_prob == .25]), mean(!on))
})

test_that("the alternatives of zero heterogeneity follow the stated priors", {
  set.seed(1)
  d <- data.frame(y = rnorm(20L, .1, .2), se = .2, x = rnorm(20L), g = rep(1:10, 2L), f = factor(rep(c("a", "b"), 10L)))
  run <- function(...) {
    suppressWarnings(BMA(yi = y, sei = se, data = d, measure = "SMD", ..., chains = 1L, sample = 400L, burnin = 100L, adapt = 300L, seed = 1L,
                         silent = TRUE, convergence_checks = NULL))
  }
  # a stated prior of the intercept of the scale formula has no zero added
  stated <- run(scale = ~ x, prior_scale = list(intercept = prior("lognormal", list(-1, .5))))
  expect_true(all(.analysis(stated)$draws[, "tau"] > 0))
  expect_false(anyNA(as_draws_matrix(stated)))
  default <- run(scale = ~ x)
  expect_true(any(.analysis(default)$draws[, "tau"] == 0))

  # the allocation of clusters also counts only the models with heterogeneity
  cluster <- run(cluster = d$g, prior_heterogeneity_allocation_null = prior("point", list(.5)))
  events <- .analysis(cluster)$events
  table <- as.data.frame(summary(cluster)$tables[["inclusion"]])
  expect_equal(table$post_prob[table$parameter == "Heterogeneity Allocation"], mean(events[events[, "tau"], "rho"]))
  expect_output(print(summary(cluster)), "The allocation of the heterogeneity is counted only in the models with heterogeneity.", fixed = TRUE)

  # the scale formula keeps its intercept
  for (scale in list(~ 0 + f, ~ x - 1)) expect_error(run(scale = scale), "The scale formula needs its intercept.*diag[(]f [|] study[)]", class = "RoBMA_input_error")
})

test_that("several scale formulas count the heterogeneity of their own random effect", {
  set.seed(1)
  d <- data.frame(y = rnorm(36L, .1, .2), x = rnorm(36L), z = rnorm(36L), study = rep(1:12, each = 3L), obs = 1:36)
  fit <- suppressWarnings(BMA.mv(yi = y, V = rep(.04, 36L), data = d, measure = "SMD", random = list(study = ~ 1 | study, obs = ~ 1 | obs),
    scale = list(study = ~ x, obs = ~ z), chains = 1L, sample = 600L, burnin = 100L, adapt = 500L, seed = 1L, silent = TRUE, convergence_checks = NULL))
  a <- .analysis(fit)
  tables <- summary(fit)$tables
  for (root in a$component_scale$roots) {
    on <- a$events[, root$id]
    expect_true(any(on) && any(!on))
    slope <- root$ids[1L]
    table <- as.data.frame(tables[["inclusion scale"]])
    expect_equal(table$post_prob[table$parameter == sub("log_tau_study_", "study: ", sub("log_tau_obs_", "obs: ", slope))], mean(.draw_events(a)[[slope]][on]))
    expect_identical(unname(is.na(unclass(as_draws_matrix(fit, standardized_coefficients = TRUE))[, slope])), unname(!on))
  }
})
