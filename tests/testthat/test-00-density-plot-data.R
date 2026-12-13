source(testthat::test_path("common-functions.R"))

test_that("prepared factor curves use declared gates and separate prior and posterior masses", {
  skip_if_not_certification("Fresh analyses run in the analysis-record case.")
  skip_on_cran()
  d <- data.frame(yi = c(.21, -.19, .25, .49, -.13, .14, .42, -.01, .26, .4, -.14, .02),
                  sei = rep(c(.15, .21, .24), 4), g1 = factor(rep(c("a", "b"), 6)))
  object <- BMA(yi = yi, sei = sei, mods = ~g1, data = d, measure = "GEN",
                prior_unit_information_sd = 1, chains = 2L, sample = 500L,
                burnin = 250L, adapt = 350L, seed = 35L, parallel = FALSE,
                silent = TRUE, convergence_checks = set_convergence_checks(max_Rhat = NULL, min_ESS = NULL))
  x <- coda::as.mcmc(object$fit)
  active <- x[, "mu_g1_indicator"] == 2
  device <- grDevices::dev.cur()
  full <- prepare_plot(object, "posterior", "g1", prior = TRUE)
  cond <- prepare_plot(object, "posterior", "g1", conditional = TRUE, prior = TRUE)
  cell <- prepare_plot(object, "posterior", "g1[a]", conditional = TRUE)
  single <- prepare_plot(object, "posterior", "g1", level = "b", individual = TRUE)
  prior <- prepare_plot(object, "prior", "g1")
  expect_identical(grDevices::dev.cur(), device)
  expect_identical(full$payload$levels, c("a", "b"))
  a <- full$payload$layers[[1]]
  b <- cond$payload$layers[[1]]
  expect_equal(a$posterior$curve$atoms, data.frame(x = 0, mass = mean(!active)))
  expect_equal(a$prior$atoms, data.frame(x = 0, mass = .5))
  expect_equal(a$prior, prior$payload$layers[[1]]$prior)
  expect_equal(b$posterior$event_probability, mean(active))
  expect_equal(b$posterior$retained_rows, sum(active))
  expect_equal(b$posterior$curve$continuous_mass, 1)
  expect_equal(b$prior$continuous_mass, 1)
  expect_identical(cell$payload$layers[[1]]$posterior, b$posterior)
  reference <- stats::density(-x[active, "mu_g1"], n = 1000L)
  expect_equal(b$posterior$curve$x, reference$x)
  expect_equal(b$posterior$curve$y, reference$y)
  expect_equal(a$posterior$curve$y, reference$y * mean(active))
  expect_error(prepare_plot(object, "posterior", "g1[a]", conditional = TRUE,
                            density_method = "qCMDE", density_control = list(samples = 20L)),
               class = "RoBMA_density_plot_error")
  expect_s3_class(plot(object, "g1", conditional = TRUE, prior = TRUE, plot_type = "ggplot"), "ggplot")
  expect_s3_class(plot_prior(object, "g1", plot_type = "ggplot"), "ggplot")
  marginal <- marginal_means(object)
  means <- prepare_plot(marginal, "marginal_means", "g1", prior = TRUE)
  means_cond <- prepare_plot(marginal, "marginal_means", "g1", type = "conditional", prior = TRUE)
  any_active <- x[, "mu_intercept_indicator"] == 2 | active
  expect_equal(means$payload$layers[[1]]$posterior$curve$atoms$mass, mean(!any_active))
  expect_equal(means$payload$layers[[1]]$prior$atoms$mass, .25)
  expect_equal(means_cond$payload$layers[[1]]$posterior$retained_rows, sum(any_active))
  expect_equal(means_cond$payload$layers[[1]]$posterior$curve$continuous_mass, 1)
  expect_equal(means_cond$payload$layers[[1]]$prior$continuous_mass, 1)
  marginal$inference$averaged$mu_g1[[1]][1] <- 999
  expect_error(prepare_plot(marginal, "marginal_means", "g1"))
  rm(object, marginal)
  expect_s3_class(draw_plot(unserialize(serialize(means_cond, NULL)), "ggplot"), "ggplot")
  saved <- unserialize(serialize(full, NULL))
  expect_s3_class(draw_plot(saved, "ggplot"), "ggplot")
  expect_named(draw_plot(single, "ggplot"), "b")
  expect_s3_class(draw_plot(prior, "ggplot"), "ggplot")
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off(), add = TRUE)
  expect_null(draw_plot(saved))
  saved$payload$layers[[1]]$posterior$curve$atoms$mass <- 1
  expect_error(draw_plot(saved), class = "RoBMA_plot_data_error")
  expect_error(draw_plot(full, conditional = TRUE), class = "RoBMA_plot_data_error")
})

test_that("a standardized predictor shifts the original intercept and leaves an additive factor intact", {
  skip_if_not_certification("Fresh analyses run in the analysis-record case.")
  skip_on_cran()
  d <- data.frame(yi = c(.21, -.19, .25, .49, -.13, .14, .42, -.01, .26, .4, -.14, .02),
                  sei = rep(c(.15, .21, .24), 4), g1 = factor(rep(c("a", "b"), 6)), z = 1:12)
  fit <- function(only_priors) {
    BMA(yi = yi, sei = sei, mods = ~g1 + z, data = d, measure = "GEN",
        prior_unit_information_sd = 1, chains = 2L, sample = 500L,
        burnin = 250L, adapt = 350L, seed = 35L, parallel = FALSE,
        silent = TRUE, only_priors = only_priors,
        convergence_checks = set_convergence_checks(max_Rhat = NULL, min_ESS = NULL))
  }
  priors <- fit(TRUE)
  object <- fit(FALSE)
  x <- coda::as.mcmc(object$fit)
  active <- x[, "mu_intercept_indicator"] == 2 | x[, "mu_z_indicator"] == 2
  y <- x[, "mu_intercept"] - mean(d$z) * x[, "mu_z"] / stats::sd(d$z)
  intercept <- prepare_plot(object, "posterior", "mu", prior = TRUE)$payload$layers[[1]]
  expect_equal(intercept$posterior$curve$x, stats::density(y[active], n = 1000L)$x)
  expect_equal(intercept$posterior$curve$atoms$mass, mean(!active))
  expect_equal(intercept$prior$atoms$mass, .25)
  law <- prepare_plot(priors, "prior", "mu", standardized_coefficients = FALSE)
  expect_equal(law$payload$layers[[1]]$prior$atoms$mass, .25)
  expect_equal(prepare_plot(priors, "prior", "g1")$payload$levels, c("a", "b"))
  expect_equal(prepare_plot(object, "posterior", "g1")$payload$levels, c("a", "b"))
})
