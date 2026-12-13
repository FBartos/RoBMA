source(testthat::test_path("common-functions.R"))

# Small fresh analyses. No stored fit or graphics device is needed to prepare.
.prepared_fixture <- function(model) {
  d <- data.frame(yi = c(.21, -.19, .25, .49, -.13, .14, .42, -.01, .26, .4, -.14, .02),
                  sei = rep(c(.15, .21, .24), 4), g1 = factor(rep(c("a", "b"), 6)), x = 1:12)
  args <- list(yi = d$yi, sei = d$sei, data = d, measure = "GEN", prior_unit_information_sd = 1,
               chains = 2L, sample = 250L, burnin = 200L, adapt = 350L, seed = 35L,
               parallel = FALSE, silent = TRUE,
               convergence_checks = set_convergence_checks(max_Rhat = NULL, min_ESS = NULL))
  switch(model,
    factor = do.call(BMA, c(args, list(mods = ~ g1))),
    bias = do.call(RoBMA, args),
    simple = do.call(brma, args)
  )
}

test_that("a detached model plot keeps hidden indicators and rejects stale or executable data", {
  skip_if_not_certification("Fresh analyses run in the analysis-record case.")
  skip_if_not_installed("rjags")
  fit <- .prepared_fixture("factor")
  before <- grDevices::dev.cur()
  data <- prepare_plot(fit, "models", parameter = "g1")
  expect_identical(grDevices::dev.cur(), before)
  expect_s3_class(data, "RoBMA_plot_data")
  payload <- data$payload
  expect_identical(payload$rows$row, c("mu_g1[a]", "mu_g1[b]"))
  draws <- as.matrix(BayesTools::bt_execution(fit$fit)$mcmc)
  keys <- paste(draws[, "mu_intercept_indicator"], draws[, "mu_g1_indicator"],
                draws[, "tau_indicator"], sep = ":")
  freq <- table(keys)
  expect_setequal(names(freq), payload$models$model)
  expect_equal(payload$models$probability, as.numeric(freq[payload$models$model]) / nrow(draws))
  cells <- payload$cells
  expect_identical(cells$state != "excluded", unname(draws[match(cells$model, keys), "mu_g1_indicator"] == 2))
  terms <- prepare_plot(fit, "models", parameter = "g1", predictor_view = "terms")
  expect_identical(terms$payload$models, payload$models)
  expect_equal(nrow(terms$payload$rows), 1L)
  for (case in c("schema", "cell", "mass", "code", "environment")) {
    bad <- data
    switch(case,
      schema = {bad$version <- 2L},
      cell = {bad$payload$cells <- cells[-1L, ]},
      mass = {bad$payload$models$probability[1] <- 0},
      code = {attr(bad$payload$cells$state, "callback") <- function() 1},
      environment = {attr(bad$payload$cells, "cache") <- new.env()}
    )
    expect_error(draw_plot(bad), class = "RoBMA_plot_data_error")
  }
  expect_error(draw_plot(data, parameter = "mu"), class = "RoBMA_plot_data_error")
  stored <- unserialize(serialize(data, NULL))
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off(), add = TRUE)
  expect_invisible(draw_plot(stored))
  expect_identical(attr(draw_plot(stored, "ggplot"), "n_rows"), 2L)
})

test_that("bias mechanism and mixture displays are separate views of the same models", {
  skip_if_not_certification("Fresh analyses run in the analysis-record case.")
  skip_if_not_installed("rjags")
  fit <- .prepared_fixture("bias")
  types <- prepare_plot(fit, "models", parameter = "bias", component_view = "type")
  members <- prepare_plot(fit, "models", parameter = "bias", component_view = "individual")
  expect_identical(types$payload$models, members$payload$models)
  expect_equal(nrow(types$payload$rows), 1L)
  cells <- members$payload$cells
  expect_true(all(tapply(cells$state != "excluded", cells$model, sum) == 1L))
  p <- draw_plot(members, "ggplot", legend = TRUE)
  expect_identical(attr(p, "n_rows"), nrow(members$payload$rows))
})

test_that("Q-Q styles follow observations and redraws reuse computed values", {
  skip_if_not_certification("Fresh analyses run in the analysis-record case.")
  skip_if_not_installed("rjags")
  fit <- .prepared_fixture("simple")
  cols <- rep(c("blue", "red"), 6L)
  qq <- prepare_plot(fit, "qqnorm", type = "rstandard", col = cols)
  expect_identical(qq$payload$values, stats::qqnorm(fit, type = "rstandard", col = cols, as_data = TRUE))
  bad <- qq
  bad$payload$values$rows[1L] <- bad$payload$values$rows[2L]
  expect_error(draw_plot(bad), class = "RoBMA_plot_data_error")
  points <- list(qq, prepare_plot(fit, "radial", transf = exp), prepare_plot(fit, "funnel"),
                 prepare_plot(fit, "bfunnel"))
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off(), add = TRUE)
  reference <- stats::qqnorm(fit, type = "rstandard", col = cols, plot_type = "ggplot")
  expect_equal(ggplot2::ggplot_build(draw_plot(qq, "ggplot"))$data,
               ggplot2::ggplot_build(reference)$data, tolerance = 1e-12)
  set.seed(101)
  before <- .Random.seed
  for (item in points) {
    stored <- unserialize(serialize(item, NULL))
    expect_false(withVisible(draw_plot(stored))$visible)
    expect_true(length(ggplot2::ggplot_build(draw_plot(stored, "ggplot"))$data) > 0L)
  }
  expect_identical(before, .Random.seed)
  expect_identical(draw_plot(qq), qq$payload$values[c("x", "y")])
})

test_that("forest replay stores intervals and a closed tick transform", {
  skip_if_not_certification("Fresh analyses run in the analysis-record case.")
  skip_if_not_installed("rjags")
  skip_if_not_installed("metafor")
  fit <- .prepared_fixture("simple")
  x <- prepare_plot(fit, "forest", addpred = TRUE, atransf = exp)
  expect_identical(x$payload$axis, "exp")
  expect_null(x$payload$values$forest_args$atransf)
  expect_identical(x$payload$values$forest_args$ci.lb, x$payload$values$studies$ci.lb)
  expect_error(prepare_plot(fit, "forest", atransf = function(z) z), class = "RoBMA_plot_data_error")
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off(), add = TRUE)
  expect_false(withVisible(draw_plot(unserialize(serialize(x, NULL))))$visible)
})

test_that("zplot stores signed thresholds, histogram and both curves without the fit", {
  skip_if_not_certification("Fresh analyses run in the analysis-record case.")
  skip_if_not_installed("rjags")
  fit <- .prepared_fixture("bias")
  z <- as_zplot(fit, max_samples = 100L)
  before <- grDevices::dev.cur()
  data <- prepare_plot(fit, "zplot", plot_extrapolation = TRUE, by.lines = .4,
                       dots_fit = list(col = "orange"), max_samples = Inf)
  expect_identical(before, grDevices::dev.cur())
  payload <- data$payload
  hist <- graphics::hist(z, as_data = TRUE)
  expect_equal(payload$histogram$density, hist$density)
  expect_true(length(payload$thresholds) > 0L)
  expect_true(all(payload$thresholds %in% payload$histogram$breaks))
  for (extrapolate in c(FALSE, TRUE)) {
    expected <- graphics::lines(z, by = .4, extrapolate = extrapolate,
                                max_samples = Inf, as_data = TRUE)
    layer <- if (extrapolate) payload$extrapolated else payload$fitted
    expect_equal(layer, expected, tolerance = 1e-12)
  }
  bare <- prepare_plot(z, "zplot", plot_fit = FALSE)
  expect_null(bare$payload$fitted)
  expect_identical(bare$payload$histogram, payload$histogram)
  bad <- data
  bad$payload$fitted$x[1L] <- NA_real_
  expect_error(draw_plot(bad), class = "RoBMA_plot_data_error")
  expect_error(draw_plot(data, by.lines = .3), class = "RoBMA_plot_data_error")
  rm(fit, z)
  stored <- unserialize(serialize(data, NULL))
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off(), add = TRUE)
  set.seed(105)
  rng <- .Random.seed
  expect_invisible(draw_plot(stored))
  layers <- ggplot2::ggplot_build(draw_plot(stored, "ggplot"))$data
  expect_identical(unique(layers[[4L]]$colour), "orange")
  expect_equal(layers[[4L]]$y, payload$fitted$y)
  expect_equal(layers[[6L]]$y, payload$extrapolated$y)
  expect_identical(.Random.seed, rng)
})

test_that("publication bias replays keep interval curves and observed studies", {
  skip_if_not_certification("Fresh analyses run in the analysis-record case.")
  skip_if_not_installed("rjags")
  fit <- .prepared_fixture("bias")
  reject <- function(...) stop("Unexpected mixed posterior reconstruction.")
  testthat::local_mocked_bindings(
    bt_coefficients = reject, plot_posterior = reject, .package = "BayesTools"
  )
  weight <- prepare_plot(fit, "weightfunction", prior = TRUE, rescale_p_values = FALSE)
  pet <- prepare_plot(fit, "pet_peese")
  studies <- pet$payload$studies
  expected <- stats::pnorm(studies$yi / studies$sei, lower.tail = FALSE)
  expect_equal(weight$payload$curves$data_p, expected)
  expect_false(weight$payload$curves$rescale_x)
  expect_true(length(weight$payload$curves$prior$x) > 0L)
  for (data in list(weight, pet)) {
    expect_identical(names(data$payload$curves$posterior), c("x", "y", "y_lCI", "y_uCI"))
    bad <- data
    bad$payload$curves$posterior$x <- numeric()
    expect_error(draw_plot(bad), class = "RoBMA_plot_data_error")
  }
  for (kind in c("pet_peese", "weightfunction")) {
    direct <- if (kind == "pet_peese") plot_pet_peese else plot_weightfunction
    args <- list(prior = TRUE, show_data = FALSE, col = "blue", dots_prior = list(lty = 3))
    data <- do.call(prepare_plot, c(list(fit, kind), args))
    live <- do.call(direct, c(list(fit, plot_type = "ggplot"), args))
    expect_equal(ggplot2::ggplot_build(live)$data,
                 ggplot2::ggplot_build(draw_plot(data, "ggplot"))$data)
    bad <- data
    bad$payload$curves$prior$y[1L] <- NaN
    expect_error(draw_plot(bad), class = "RoBMA_plot_data_error")
    bad <- data
    bad$payload$curves$posterior$y_lCI[1L] <- bad$payload$curves$posterior$y_uCI[1L] + 1
    expect_error(draw_plot(bad), class = "RoBMA_plot_data_error")
  }
  rm(fit)
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off(), add = TRUE)
  set.seed(106)
  rng <- .Random.seed
  for (data in list(weight, pet)) {
    stored <- unserialize(serialize(data, NULL))
    expect_invisible(draw_plot(stored))
    layers <- ggplot2::ggplot_build(draw_plot(stored, "ggplot"))$data
    expect_equal(layers[[length(layers) - 1L]]$y, data$payload$curves$posterior$y)
    if (data$kind == "weightfunction") {
      expect_equal(layers[[length(layers)]]$x, expected)
    } else {
      expect_equal(layers[[length(layers)]]$x, studies$sei)
      expect_equal(layers[[length(layers)]]$y, studies$yi)
    }
  }
  expect_identical(.Random.seed, rng)
})


test_that("a single selection branch needs no indicator and keeps its one-sided grid", {
  skip_if_not_certification("Fresh analyses run in the analysis-record case.")
  skip_if_not_installed("rjags")
  fit <- RoBMA(
    yi = c(.1, .2, .3), sei = c(.1, .15, .2), measure = "GEN", prior_unit_information_sd = 1,
    prior_bias = prior_weightfunction("two-sided", c(.05, .1), wf_fixed(c(1, .5, .25))),
    prior_bias_null = NULL, effect_direction = "positive", parallel = FALSE,
    chains = 2L, sample = 150L, adapt = 100L, burnin = 100L, seed = 37L,
    autofit = FALSE, silent = TRUE
  )
  expect_false("bias_indicator" %in% BayesTools::parameter_coordinates(fit$fit)$coordinate_name)
  data <- prepare_plot(fit, "weightfunction", prior = TRUE)
  for (layer in c("posterior", "prior")) {
    curve <- data$payload$curves[[layer]]
    expect_equal(unique(curve$x), c(0, .025, .05, .95, .975, 1))
    expect_equal(curve$y, rep(c(1, .5, .25, .5, 1), each = 2L))
  }
  expect_s3_class(plot_weightfunction(fit, plot_type = "ggplot"), "ggplot")
})
