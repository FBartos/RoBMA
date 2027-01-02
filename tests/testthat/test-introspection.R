introspection_fit <- function(model = brma, ...) {
  model(yi = c(-.22, .08, .11, -.04, .20, .15, -.15, .12),
        sei = c(.21, .22, .18, .24, .20, .19, .23, .16), measure = "SMD",
        chains = 2L, sample = 350L, burnin = 150L, adapt = 1000L,
        seed = 12L, silent = TRUE, convergence_checks = NULL, ...)
}

test_that("interpretation keeps numerical records independent of display precision", {
  fit <- introspection_fit(BMA)
  report <- interpret(fit, digits = 2L, priors = TRUE)
  records <- attr(report, "records")
  expect_s3_class(report, "interpret.brma")
  expect_s3_class(records, "BayesTools_interpret_records")
  expect_identical(attr(report, "scope"), c("components", "estimates"))
  expect_identical(records, attr(interpret(fit, digits = 5L), "records"))
  expect_true(length(attr(report, "priors")) > 1L)
  expect_equal(records$central_value[records$section == "estimates" & records$item_id == "effect"],
               mean(as.numeric(pooled_effect(fit))))
  table <- summary(fit, include_mcmc_diagnostics = FALSE)$inclusion_components
  expect_equal(records$BF_value[records$kind == "evidence"], as.numeric(table$inclusion_BF))
  conditional <- interpret(fit, conditional = TRUE, central = "median", probs = c(.9, .1))
  effect <- subset(attr(conditional, "records"), section == "estimates" & item_id == "effect")
  expected <- as.numeric(pooled_effect(fit, conditional = TRUE))
  expect_equal(effect$central_value, median(expected))
  expect_equal(effect$lower_value, quantile(expected, .1, names = FALSE))
  expect_equal(effect$upper_value, quantile(expected, .9, names = FALSE))
  expect_error(interpret(fit, scope = "other"), "Choose")
  expect_error(interpret(fit, probs = .2))
  expect_error(interpret(fit, digits = -1L))
  expect_error(interpret(1), "fitted")
})

test_that("unavailable native counters are distinguished from measured performance", {
  previous <- RoBMA.options()["sampler.joint"]
  on.exit(do.call(RoBMA.options, previous), add = TRUE)
  RoBMA.options(sampler.joint = "off")
  object <- introspection_fit()
  cache <- selection_cache_info()
  expect_true(attr(cache, "available"))
  expect_identical(cache$component, c("total", "exact", "coarse"))
  expect_gte(cache$capacity_bytes[1L], 0)
  expect_true(is.finite(cache$hits[3]))
  expect_true(all(is.finite(cache$hits[1:2])))
  expect_identical(selection_cache_info(clear = TRUE, component = "coarse")$component, "coarse")
  expect_false(selection_sampler_info(fit = object)$complete)
  expect_equal(selection_sampler_info(clear=TRUE)$proposed,0)
  expect_error(selection_sampler_info(clear = TRUE, fit = object), "cannot be cleared")
  expect_identical(remove_selection_cache(object), object)
  expect_error(selection_sensitivity_diagnostics(object), "selection model")
})

test_that("independent selection has constant context weights and updates preserve settings", {
  fit <- introspection_fit(bselmodel, prior_bias = prior_weightfunction("one-sided", .025, wf_fixed(c(1, .7))))
  result <- selection_sensitivity_diagnostics(fit, max_posterior_samples = 12, latent_samples = 4L)
  expect_s3_class(result, "selection_sensitivity_diagnostics")
  expect_false(attr(result, "target")$applicable)
  expect_equal(result$ess_fraction_median, rep(1, 8))
  expect_equal(result$total_variation_median, rep(0, 8))
  stored <- add_selection_sensitivity_diagnostics(fit, max_posterior_samples = 12, latent_samples = 4L)
  expect_identical(selection_sensitivity_diagnostics(stored), result)
  extended <- update(stored, sample_extend = 20L, adapt = 1000L)
  after <- selection_sensitivity_diagnostics(extended)
  expect_identical(attr(after, "settings"), attr(result, "settings"))
  expect_true(all(after$total_posterior_samples == 740L))
  expect_identical(selection_sensitivity_diagnostics(stored), result)
  expect_error(selection_sensitivity_diagnostics(stored, latent_samples = 1L))
  expect_error(selection_sensitivity_diagnostics(stored, max_posterior_samples = 9L))
})

test_that("the context weight is the product of selection normalizers within a cluster", {
  cluster <- rep(1:4, each = 2L)
  object <- introspection_fit(bselmodel, cluster = cluster,
    prior_effect = prior("point", list(.05)), prior_heterogeneity = prior("point", list(.15)),
    prior_heterogeneity_allocation = prior("point", list(.4)),
    prior_bias = prior_weightfunction("one-sided", .025, wf_fixed(c(1, .8))),
    effect_direction = "positive")
  a <- .analysis(object)
  groups <- unname(split(seq_along(cluster), cluster))
  settings <- .sensitivity_settings(10L, 300L, 37L)
  set.seed(37L)
  shock <- rnorm(300L) * .15 * sqrt(.4)
  mass <- vapply(a$se[1:2], function(s) {
    .8 + .2 * pnorm(qnorm(.975) * s, .05 + shock, sqrt(s^2 + .15^2 * .6), lower.tail = FALSE)
  }, numeric(length(shock)))
  expected <- mass[, 1L] * mass[, 2L]
  set.seed(97L)
  before <- .Random.seed
  values <- .context_draws(a, 1:10, groups, settings)
  expect_identical(before, .Random.seed)
  expect_equal(unname(values["ess_fraction", 1L, 1L]), mean(expected)^2 / mean(expected^2))
  expect_equal(unname(values["total_variation", 1L, 1L]), mean(abs(expected/mean(expected) - 1)) / 2)
  result <- selection_sensitivity_diagnostics(object, 10L, 300L, 37L)
  expect_identical(before, .Random.seed)
  expect_true(attr(result, "target")$applicable)
  expect_equal(result$rows, c("1,2", "3,4", "5,6", "7,8"))
  expect_true(all(result$ess_fraction_median < 1))
})

test_that("deprecated interpretation aliases request the same transformed estimates", {
  fit <- introspection_fit()
  expect_warning(old <- interpret(fit, output_scale = "Cohen's d"), "deprecated")
  expect_equal(attr(old, "records"), attr(interpret(fit, output_measure = "SMD"), "records"))
  expect_equal(attr(interpret(fit, output_measure = "cor"), "records"),
               attr(interpret(fit, output_measure = "COR"), "records"))
})

test_that("a retained random intercept in a multivariate fit contributes to sensitivity", {
  d <- data.frame(y = c(.1, -.2, .15, .12, -.04, .09), group = rep(1:3, each = 2))
  fit <- bselmodel.mv(yi = y, V = diag(.2^2, 6), random = ~ 1 | group, data = d, measure = "SMD",
    prior_heterogeneity = prior("point", list(.12)), prior_effect = prior("point", list(.05)),
    prior_bias = prior_weightfunction("one-sided", .025, wf_fixed(c(1, .9))),
    chains = 1L, sample = 50L, burnin = 150L, adapt = 500L, seed = 43L,
    silent = TRUE, convergence_checks = NULL)
  diagnostic <- selection_sensitivity_diagnostics(fit, 10L, 500L)
  expect_true(attr(diagnostic, "target")$applicable)
  expect_identical(diagnostic$rows, c("1,2", "3,4", "5,6"))
  expect_true(all(diagnostic$total_variation_median > 0))
  expect_error(selection_sensitivity_diagnostics(fit, integration_control = list(12L)), "settings")
})

test_that("a best rule contributes one publication normalizer per group", {
  d <- data.frame(y = c(.45, .05, -.13, .12), se = rep(.2, 4L), block = c(1,1,2,2))
  fit <- bselmodel(yi = y, sei = se, data = d, measure = "SMD", effect_direction = "positive",
    prior_effect = prior("point", list(.05)), prior_heterogeneity = prior("point", list(0)),
    prior_bias = prior_weightfunction("one-sided", .025, wf_fixed(c(1, .7)),
      model = selection_model(weight_rule = "best", group = "block")),
    chains = 1L, sample = 50L, burnin = 100L, adapt = 200L, seed = 43L,
    convergence_checks = NULL, silent = TRUE)
  p <- pnorm(qnorm(.975)*.2, .05, .2)
  joint <- sum(dnorm(d$y, .05, .2, log = TRUE)) + log(.7) - 2*log(1 - .3*p^2)
  expect_equal(logml(add_marglik(fit)), joint, tolerance = 1e-5)
  result <- selection_sensitivity_diagnostics(fit, 10L, 300L)
  expect_false(attr(result, "target")$applicable)
  expect_equal(result$rows, c("1,2", "3,4"))
  expect_equal(result$ess_fraction_median, c(1,1))
})

test_that("a conditioned estimate effect is redrawn from its pre-selection law", {
  fit <- bselmodel(yi = c(.4, -.1), sei = rep(.2, 2L), measure = "SMD", effect_direction = "positive",
    prior_effect = prior("point", list(.05)), prior_heterogeneity = prior("point", list(.15)),
    prior_bias = prior_weightfunction("one-sided", .025, wf_fixed(c(1, .8)),
      model = selection_model(estimate_random_effects = "condition")),
    chains = 1L, sample = 100L, burnin = 100L, adapt = 400L, seed = 43L, convergence_checks = NULL, silent = TRUE)
  mass <- function(z) .8 + .2 * pnorm(qnorm(.975)*.2, .05+.15*z, .2, lower.tail=FALSE)
  mean_mass <- integrate(function(z) dnorm(z)*mass(z), -Inf, Inf)$value
  tv <- integrate(function(z) dnorm(z)*abs(mass(z)/mean_mass-1)/2, -Inf, Inf, rel.tol=1e-8)$value
  settings <- set_selection_likelihood_control(relative_tolerance = .005)
  set.seed(87L)
  before <- .Random.seed
  result <- selection_sensitivity_diagnostics(fit, 10L, 300L, integration_control = settings)
  expect_identical(before, .Random.seed)
  expect_true(attr(result, "target")$applicable)
  expect_identical(attr(result, "target")$integration_control, settings)
  expect_lt(max(abs(result$total_variation_median - tv)), .003)
  expect_true(all(is.na(result$integration_relative_mcse_max)))
  expect_true(is.finite(logml(add_marglik(fit))))
})

test_that("a conditioned sampling error is drawn once and has the declared variance", {
  y <- c(.4, -.1)
  se <- c(.2, .2)
  fit <- bselmodel(yi = y, sei = se, measure = "SMD", effect_direction = "positive",
    prior_effect = prior("point", list(.05)), prior_heterogeneity = prior("point", list(0)),
    prior_bias = prior_weightfunction("one-sided", .025, wf_fixed(c(1, .8)),
      model = selection_model(known_sampling_variance = "condition")),
    chains = 2L, sample = 600L, burnin = 150L, adapt = 500L, seed = 43L,
    convergence_checks = NULL, silent = TRUE)
  # No integrated random variance remains here. The conditional selection
  # probability for an observed value then cancels its own weight exactly.
  truth <- sum(dnorm(y, .05, se, log = TRUE))
  expect_lt(abs(logml(add_marglik(fit)) - truth), .06)
  eligible <- pnorm(qnorm(.975)*.2, .05, .2, lower.tail = FALSE)
  tv <- .2 * eligible * (1-eligible)/(.8 + .2*eligible)
  diagnostic <- selection_sensitivity_diagnostics(fit, 10L, 500L)
  expect_true(attr(diagnostic, "target")$applicable)
  expect_true(attr(diagnostic, "target")$source_roles$sampling$retained)
  expect_lt(max(abs(diagnostic$total_variation_median - tv)), .003)
})
