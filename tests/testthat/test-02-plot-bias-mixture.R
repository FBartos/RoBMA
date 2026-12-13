context("Publication-bias mixture plots")

mock_bias_mixture_fit <- function() {

  bias <- BayesTools::prior_mixture(
    prior_list = list(
      BayesTools::prior_none(),
      BayesTools::prior_weightfunction(
        side    = "two-sided",
        steps   = c(0.05),
        weights = BayesTools::wf_cumulative(c(1, 1))
      ),
      BayesTools::prior_PET("normal", list(mean = 0, sd = 1)),
      BayesTools::prior_PEESE("normal", list(mean = 0, sd = 1))
    ),
    is_null = c(TRUE, FALSE, FALSE, FALSE)
  )

  data <- list(outcome = data.frame(
    yi  = c(0.1, 0.2),
    sei = c(0.1, 0.2)
  ))
  attr(data, "measure")          <- "SMD"
  attr(data, "outcome_type")     <- "norm"
  attr(data, "effect_direction") <- "positive"
  indicator <- rep(1:4, 25L)
  draws <- cbind(
    mu = seq(-.2, .2, length.out = length(indicator)),
    bias_indicator = indicator,
    "omega[1]" = 1,
    "omega[2]" = ifelse(indicator == 2, seq(.1, .4, length.out = length(indicator)), 1),
    "omega[3]" = 1,
    PET = ifelse(indicator == 3, .4, 0),
    PEESE = ifelse(indicator == 4, .8, 0)
  )
  chains <- coda::mcmc.list(coda::mcmc(draws))
  attr(chains, "prior_list") <- list(
    mu   = BayesTools::prior("normal", list(mean = 0, sd = 1)),
    bias = bias
  )
  object <- structure(list(data = data, priors = list(outcome = attr(chains, "prior_list"))),
                      class = c("RoBMA", "brma"))
  .test_bind_synthetic_fit(object, as_bayestools_fit(chains))
}

test_that("weightfunction plots use all mixture branches and the declared bins", {

  fit <- mock_bias_mixture_fit()
  args <- .weightfunction_plot_args(fit, show_data = FALSE)
  expect_identical(names(args$samples), "bias")
  expect_identical(args$parameter, "weightfunction")
  data <- prepare_plot(fit, "weightfunction", show_data = FALSE)
  curve <- data$payload$curves$posterior
  draws <- coda::as.mcmc(fit$fit)
  weight <- as.numeric(draws[, "omega[2]"])
  expect_equal(curve$x, c(0, .025, .025, .975, .975, 1))
  expect_equal(curve$y, c(1, 1, rep(mean(weight), 2), 1, 1))
  expect_equal(curve$y_lCI[3:4], rep(unname(stats::quantile(weight, .025)), 2))
  expect_equal(curve$y_uCI[3:4], rep(unname(stats::quantile(weight, .975)), 2))
  out <- plot_weightfunction(fit, show_data = FALSE, plot_type = "ggplot")
  expect_s3_class(out, "ggplot")
  expect_identical(ggplot2::ggplot_build(out)$data, ggplot2::ggplot_build(draw_plot(data, "ggplot"))$data)
})

test_that("PET-PEESE plots use paired location and bias draws from the entire mixture", {

  fit <- mock_bias_mixture_fit()
  args <- .pet_peese_plot_args(fit, show_data = FALSE)$args
  expect_identical(names(args$samples), c("mu", "bias"))
  expect_identical(args$parameter, "PETPEESE")
  data <- prepare_plot(fit, "pet_peese", show_data = FALSE)
  curve <- data$payload$curves$posterior
  draws <- as.matrix(coda::as.mcmc(fit$fit))
  n <- nrow(draws)
  # Harrell-Davis quantiles of the pointwise regression lines.
  for (i in c(1L, 500L, 1000L)) {
    se <- curve$x[i]
    values <- sort(draws[, "mu"] + se * draws[, "PET"] + se^2 * draws[, "PEESE"])
    reference <- vapply(c(.025, .5, .975), function(p) {
      sum(values * diff(stats::pbeta((0:n) / n, (n + 1) * p, (n + 1) * (1 - p))))
    }, numeric(1))
    expect_equal(c(curve$y_lCI[i], curve$y[i], curve$y_uCI[i]), reference, tolerance = 1e-12)
  }
  out <- plot_pet_peese(fit, show_data = FALSE, plot_type = "ggplot")
  expect_s3_class(out, "ggplot")
  expect_identical(ggplot2::ggplot_build(out)$data, ggplot2::ggplot_build(draw_plot(data, "ggplot"))$data)
})

test_that("PET-PEESE plot rejects moderator-dependent curves", {

  fit <- mock_bias_mixture_fit()
  attr(fit[["data"]], "mods") <- TRUE

  expect_error(
    plot_pet_peese(fit, show_data = FALSE),
    "not available for models with moderators",
    fixed = TRUE
  )
})

test_that("generic weight aliases draw the same unconditional mixture", {

  fit <- mock_bias_mixture_fit()
  request <- NULL
  coefficients <- BayesTools::bt_coefficients
  testthat::local_mocked_bindings(
    bt_coefficients = function(fit, parameters, conditional = NULL, ...) {
      request <<- list(parameters = parameters, conditional = conditional)
      coefficients(fit, parameters, conditional = conditional, ...)
    },
    .package = "BayesTools"
  )
  plotted <- lapply(c("omega", "weightfunction"), function(parameter) {
    request <<- NULL
    out <- plot(fit, parameter = parameter, plot_type = "ggplot")
    expect_identical(request, list(parameters = "bias", conditional = NULL))
    expect_length(out, 3L)
    expect_true(all(vapply(out, inherits, logical(1), "ggplot")))
    lapply(out, function(panel) ggplot2::ggplot_build(panel)$data)
  })
  expect_identical(plotted[[1L]], plotted[[2L]])
})
