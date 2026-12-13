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
  object <- introspection_fit()
  cache <- selection_cache_info()
  expect_false(attr(cache, "available"))
  expect_identical(cache$component, c("total", "exact", "coarse"))
  expect_equal(cache$capacity_bytes[1L], 0)
  expect_true(all(is.na(cache$hits)))
  expect_identical(selection_cache_info(clear = TRUE, component = "coarse")$component, "coarse")
  expect_false(selection_sampler_info(fit = object)$complete)
  expect_true(is.na(selection_sampler_info()$proposed))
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
