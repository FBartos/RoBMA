# These tests replace the scoring method with a stored LOO result.
.loo_weights_object <- function(result = NULL) {
  object <- structure(list(priors = list(), stored_loo = result), class = "brma")
  .test_bind_synthetic_fit(object, .synthetic_constant_fit())
}

test_that("loo_weights rejects additional models with an actionable error", {

  fit_1 <- .loo_weights_object()
  fit_2 <- .loo_weights_object()

  expect_error(
    loo_weights(fit_1, fit_2),
    "loo_model_weights",
    fixed = TRUE
  )
})


.make_loo_model_weights_fixture <- function(shift, data_hash = "same-data",
                                            n_draws = 200L) {

  draws <- seq(-1.5, 1.5, length.out = n_draws)
  y     <- c(-0.5, 0, 0.75, 1)
  log_lik <- vapply(y, function(observation) {
    stats::dnorm(observation, mean = draws + shift, sd = 1, log = TRUE)
  }, numeric(length(draws)))
  loo_result <- suppressWarnings(loo::loo(log_lik))
  attr(loo_result, "RoBMA_target") <- list(
    unit             = "estimate",
    retained_context = "remaining_data",
    target           = "estimate_log_score",
    data_hash        = data_hash
  )

  return(loo_result)
}


test_that("loo_model_weights delegates stored brma LOO results", {

  loo_1 <- .make_loo_model_weights_fixture(0)
  loo_2 <- .make_loo_model_weights_fixture(0.3)
  fit_1 <- .loo_weights_object(loo_1)
  fit_2 <- .loo_weights_object(loo_2)

  testthat::local_mocked_bindings(
    loo.brma = function(x, unit = "estimate", ...) {
      expect_identical(unit, "estimate")
      x[["stored_loo"]]
    },
    .package = "RoBMA"
  )

  expected_pseudobma <- loo::loo_model_weights(
    list(fit_1 = loo_1, fit_2 = loo_2),
    method = "pseudobma",
    BB     = FALSE
  )
  expect_equal(
    loo_model_weights(fit_1, fit_2, method = "pseudobma", BB = FALSE),
    expected_pseudobma
  )

  expected_stacking <- loo::loo_model_weights(
    list(fit_1 = loo_1, fit_2 = loo_2),
    method = "stacking"
  )
  expect_equal(
    loo::loo_model_weights(fit_1, fit_2, method = "stacking"),
    expected_stacking
  )
})


test_that("loo_model_weights accepts unequal posterior draw counts", {

  loo_1 <- .make_loo_model_weights_fixture(0, n_draws = 200L)
  loo_2 <- .make_loo_model_weights_fixture(0.3, n_draws = 300L)
  fit_1 <- .loo_weights_object(loo_1)
  fit_2 <- .loo_weights_object(loo_2)

  testthat::local_mocked_bindings(
    loo.brma = function(x, unit = "estimate", ...) x[["stored_loo"]],
    .package = "RoBMA"
  )

  lpd_point <- cbind(
    fit_1 = loo_1[["pointwise"]][, "elpd_loo"],
    fit_2 = loo_2[["pointwise"]][, "elpd_loo"]
  )
  expected_stacking <- loo::stacking_weights(lpd_point)
  names(expected_stacking) <- colnames(lpd_point)
  expect_equal(
    loo_model_weights(fit_1, fit_2, method = "stacking"),
    expected_stacking
  )

  expected_pseudobma <- loo::pseudobma_weights(lpd_point, BB = FALSE)
  names(expected_pseudobma) <- colnames(lpd_point)
  expect_equal(
    loo_model_weights(fit_1, fit_2, method = "pseudobma", BB = FALSE),
    expected_pseudobma
  )
})


test_that("loo_model_weights rejects incompatible stored targets", {

  fit_1 <- .loo_weights_object(.make_loo_model_weights_fixture(0))
  fit_2 <- .loo_weights_object(.make_loo_model_weights_fixture(0.3, "other-data"))

  testthat::local_mocked_bindings(
    loo.brma = function(x, unit = "estimate", ...) x[["stored_loo"]],
    .package = "RoBMA"
  )

  expect_error(
    loo_model_weights(fit_1, fit_2),
    "different data",
    fixed = TRUE
  )
})

test_that("predictive weights use bounded unique labels for argument values", {

  low <- .make_loo_model_weights_fixture(0)
  high <- .make_loo_model_weights_fixture(.3)
  expect_identical(names(do.call(loo_model_weights.brma,
    c(list(low, high), list(method = "pseudobma", BB = FALSE)))), c("model1", "model2"))
  expect_identical(names(do.call(loo_model_weights.brma,
    c(list(low, model1 = high), list(method = "pseudobma", BB = FALSE)))), c("model1", "model1.1"))
  expect_identical(names(loo_model_weights.brma(low, low = high,
    method = "pseudobma", BB = FALSE)), c("low", "low.1"))
  expect_identical(names(loo_model_weights.brma(identity(low), identity(high),
    method = "pseudobma", BB = FALSE)), c("model1", "model2"))
})

test_that("predictive weights label the first model by its expression unless x is named", {

  low <- .make_loo_model_weights_fixture(0)
  high <- .make_loo_model_weights_fixture(.3)
  expect_identical(names(loo_model_weights.brma(a = low, high,
    method = "pseudobma", BB = FALSE)), c("high", "a"))
  expect_identical(names(loo_model_weights.brma(method = "pseudobma", BB = FALSE,
    low, high)), c("low", "high"))
  expect_identical(names(loo_model_weights.brma(x = low, second = high,
    method = "pseudobma", BB = FALSE)), c("x", "second"))
})
