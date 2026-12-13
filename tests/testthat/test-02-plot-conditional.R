context("Conditional posterior plots")

mock_plot_fit <- function(averaged = TRUE) {

  constructor <- if (averaged) BMA.norm else brma.norm
  object <- constructor(yi = c(.1, -.2, .4), sei = rep(.2, 3), measure = "SMD",
                        only_priors = TRUE, silent = TRUE)
  draws <- cbind(mu = c(0, -.2, 0, 0, 0, .4), tau = rep(.1, 6L))
  if (averaged) draws <- cbind(draws, mu_indicator = rep(1:2, 3L), tau_indicator = 2)
  review_attach_replay(review_compile_object(object), draws)
}

test_that("conditional plots use the declared effect component, including its zero draw", {

  fit <- mock_plot_fit()
  data <- prepare_plot(fit, "posterior", parameter = "mu", conditional = TRUE)
  layer <- data$payload$layers[[1L]]
  expect_identical(data$payload$parameter, "mu")
  expect_identical(layer$posterior$event, "mu")
  expect_equal(layer$posterior$retained_rows, 3L)
  expect_equal(layer$posterior$event_probability, .5)
  expect_equal(layer$posterior$curve$continuous_mass, 1)
  expected <- stats::density(c(-.2, 0, .4), n = 1000L)
  expect_equal(layer$posterior$curve$x, expected$x)
  expect_equal(layer$posterior$curve$y, expected$y)

  out <- plot(fit, parameter = "mu", conditional = TRUE, plot_type = "ggplot")
  expect_s3_class(out, "ggplot")
  expect_identical(ggplot2::ggplot_build(out)$data, ggplot2::ggplot_build(draw_plot(data, "ggplot"))$data)
})

test_that("plot.brma rejects conditional parameter for non-RoBMA objects", {

  expect_error(
    plot(
      mock_plot_fit(averaged = FALSE),
      parameter   = "mu",
      conditional = TRUE
    ),
    "RoBMA objects"
  )
})
