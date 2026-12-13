test_that("formula prior arguments keep named NULL slots", {

  object <- brma(yi = c(.1, .2, .3), sei = rep(.1, 3),
                  mods = ~ x, scale = ~ x, data = data.frame(x = 1:3),
                  measure = "SMD", only_priors = TRUE, silent = TRUE)
  priors <- object[["priors"]]
  priors[["mods"]] <- NULL
  priors[["scale"]] <- NULL
  predictors <- .model_predictors(object[["data"]], priors)
  expect_identical(names(predictors), c("mu", "log_tau"))
  for (spec in predictors) {
    expect_true("priors" %in% names(spec))
    expect_null(spec$priors)
  }
})


test_that("formula compilation emits actual sampled parameter monitors", {

  object <- brma(yi = c(.1, .2, .3), sei = rep(.2, 3), mods = ~ x,
    data = data.frame(x = 1:3), measure = "SMD", only_priors = TRUE)
  predictors <- .model_predictors(object[["data"]], object[["priors"]])
  compiled <- .compile_test_predictor(predictors, "mu")
  monitors <- BayesTools::JAGS_to_monitor(compiled[["prior_list"]])
  expect_true(all(c("mu_intercept", "mu_x") %in% monitors))
  expect_match(compiled[["formula_syntax"]], "mu_x", fixed = TRUE)
})
