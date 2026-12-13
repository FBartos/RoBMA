context("Publication-bias mixture plots")

mock_bias_mixture_fit <- function(edit = identity) {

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
  chains <- coda::mcmc.list(coda::mcmc(edit(draws)))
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
  reject <- function(...) stop("Unexpected mixed posterior reconstruction.")
  testthat::local_mocked_bindings(
    bt_coefficients = reject, plot_posterior = reject, .package = "BayesTools"
  )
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
  reject <- function(...) stop("Unexpected mixed posterior reconstruction.")
  testthat::local_mocked_bindings(
    bt_coefficients = reject, plot_posterior = reject, .package = "BayesTools"
  )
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

test_that("a transformed negative PET-PEESE display keeps the study and fitted units aligned", {
  fit <- mock_bias_mixture_fit()
  attr(fit$data, "effect_direction") <- "negative"
  data <- prepare_plot(fit, "pet_peese", transformation = "exp")
  expect_equal(data$payload$studies$yi, exp(fit$data$outcome$yi))
  expect_equal(data$payload$studies$sei, fit$data$outcome$sei)
  expect_false("transformation" %in% names(data$payload$curves$style))
  draws <- as.matrix(coda::as.mcmc(fit$fit))
  line <- data$payload$curves$posterior
  i <- 591L
  se <- line$x[i]
  observations <- exp(draws[, "mu"] - se * draws[, "PET"] - se^2 * draws[, "PEESE"])
  n <- length(observations)
  expected <- sum(sort(observations) * diff(stats::pbeta((0:n) / n, (n + 1) / 2, (n + 1) / 2)))
  expect_lt(abs(line$y[i] - expected), 1e-5)
  live <- plot_pet_peese(fit, transformation = "exp", plot_type = "ggplot")
  expect_equal(ggplot2::ggplot_build(live)$data,
               ggplot2::ggplot_build(draw_plot(data, "ggplot"))$data)
  bad <- data
  bad$payload$studies$sei[1L] <- -1
  expect_error(draw_plot(bad), class = "RoBMA_plot_data_error")
})

test_that("a mixture needs its declared indicators even for unconditional bias bands", {
  fit <- mock_bias_mixture_fit(edit = function(x) {
    x[1L, "bias_indicator"] <- 5
    x
  })
  for (kind in c("pet_peese", "weightfunction")) {
    expect_error(prepare_plot(fit, kind), "indicator")
  }
  inconsistent <- mock_bias_mixture_fit(edit = function(x) {
    x[1L, "PET"] <- 1
    x[1L, "omega[2]"] <- .3
    x
  })
  for (kind in c("pet_peese", "weightfunction")) {
    expect_error(prepare_plot(inconsistent, kind), class = "BayesTools_invalid_request")
  }
  missing <- mock_bias_mixture_fit(edit = function(x) x[, colnames(x) != "PEESE"])
  expect_error(prepare_plot(missing, "pet_peese"), "PEESE")
})

test_that("posterior bands do not infer a mechanism from its sampled value", {
  fit <- mock_bias_mixture_fit(edit = function(x) {
    x[, "PET"] <- 0
    x
  })
  pet <- prepare_plot(fit, "pet_peese", prior = TRUE)
  expect_equal(pet$payload$curves$prior, prepare_plot(mock_bias_mixture_fit(), "pet_peese", prior = TRUE)$payload$curves$prior)
  for (kind in c("pet_peese", "weightfunction")) {
    direct <- if (kind == "pet_peese") plot_pet_peese else plot_weightfunction
    g <- direct(fit, plot_type = "ggplot", main = bquote(mu[1]), par_name = expression(mu))
    expect_s3_class(g, "ggplot")
    expect_error(prepare_plot(fit, kind, main = bquote(mu[1])), class = "RoBMA_plot_data_error")
  }
})


test_that("a reversed axis preserves the regression grid and honors hidden study limits", {
  fit <- mock_bias_mixture_fit(edit = function(x) {
    x[, "mu"] <- .5
    x
  })
  fit$data$outcome$yi[1L] <- -.1
  transform <- list(fun = log, inv = exp, jac = function(x) 1 / x)
  data <- prepare_plot(fit, "pet_peese", show_data = FALSE, xlim = c(.6, 0),
                       ylim = c(-1, 1), transformation = transform)
  expect_null(data$payload$studies)
  expect_identical(data$payload$curves$style$xlim, c(.6, 0))
  expect_equal(range(data$payload$curves$posterior$x), c(0, .6))
  expect_equal(data$payload$curves$posterior$y[1L], log(.5))
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off(), add = TRUE)
  expect_invisible(draw_plot(data))
  expect_gt(graphics::par("usr")[1L], graphics::par("usr")[2L])
})

test_that("prior overlays cannot silently substitute a different p-value grid", {
  data <- prepare_plot(mock_bias_mixture_fit(), "weightfunction", prior = TRUE)
  data$payload$curves$prior$x[2:3] <- .01
  expect_error(draw_plot(data), class = "RoBMA_plot_data_error")
})


test_that("live bias labels are separate from stored graphical settings", {
  fit <- mock_bias_mixture_fit()
  p <- prepare_plot(fit, "weightfunction", transformation = NULL, rescale_x = FALSE)
  expect_true(p$payload$curves$rescale_x)
  expect_null(p$payload$curves$style$rescale_x)
  for(kind in c("weightfunction", "pet_peese")){
    for(prior in c(FALSE, TRUE)){
      d <- prepare_plot(fit, kind, prior = prior)
      expect_s3_class(draw_plot(d, "ggplot", par_name = expression(mu[1])), "ggplot")
      expect_s3_class(draw_plot(d, "ggplot", par_name = "Custom"), "ggplot")
      d$payload$curves$style$par_name <- "Wrong place"
      expect_error(draw_plot(d), class = "RoBMA_plot_data_error")
    }
  }
})

test_that("a decreasing display transformation acts on observations and the entire interval", {
  fit <- mock_bias_mixture_fit()
  a <- prepare_plot(fit, "pet_peese", prior = TRUE)
  b <- prepare_plot(fit, "pet_peese", prior = TRUE, transformation = "lin",
                    transformation_arguments = list(a = 1, b = -2))
  expect_equal(b$payload$studies$yi, 1 - 2 * a$payload$studies$yi)
  for(layer in c("prior", "posterior")){
    original <- a$payload$curves[[layer]]
    displayed <- b$payload$curves[[layer]]
    expect_equal(displayed$x, original$x)
    expect_equal(displayed$y, 1 - 2 * original$y, tolerance = 1e-5)
    expect_equal(displayed$y_lCI, 1 - 2 * original$y_uCI, tolerance = 1e-5)
    expect_equal(displayed$y_uCI, 1 - 2 * original$y_lCI, tolerance = 1e-5)
  }
})
