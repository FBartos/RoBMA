source(testthat::test_path("common-functions.R"))

test_that("a conditional KDE reflects at the alternative support after excluding the null spike", {
  skip_if_not_certification("Fresh analyses run in the analysis-record case.")
  d <- data.frame(yi = c(.21, -.19, .25, .49, -.13, .14, .42, -.01, .26, .4, -.14, .02),
                  sei = rep(c(.15, .21, .24), 4))
  object <- BMA(yi = yi, sei = sei, data = d, measure = "GEN",
                prior_effect = prior("normal", list(.1, .2), truncation = list(.1, Inf)),
                prior_unit_information_sd = 1, chains = 2L, sample = 250L,
                burnin = 200L, adapt = 350L, seed = 35L, parallel = FALSE,
                silent = TRUE, convergence_checks = set_convergence_checks(max_Rhat = NULL, min_ESS = NULL))
  fit <- object[["fit"]]
  selection <- BayesTools::parameter_catalog_resolve(BayesTools::parameter_catalog(fit), "mu")
  full_support <- BayesTools::parameter_support(fit, selection)
  expect_false(full_support$exact)
  expect_equal(full_support$points, 0)
  included <- BayesTools::parameter_support(fit, selection, conditional = TRUE)
  expect_s3_class(included, "BayesTools_posterior_support")
  expect_true(included$exact)
  expect_equal(included$bounds, c(.1, Inf))
  expect_length(included$points, 0L)
  expect_identical(BayesTools::parameter_support(fit, selection), full_support)

  # Select the actual indicator rows independently of the plotting code.
  x <- as.matrix(coda::as.mcmc(fit))
  components <- attr(attr(fit, "prior_list")$mu, "components")
  active <- components[x[, "mu_indicator"]] == "alternative"
  expect_true(any(active) && any(!active))
  values <- x[active, "mu"]
  expect_lt(min(stats::density(values)$x), .1)
  expected <- BayesTools::posterior_curve(draws = values, bounds = c(.1, Inf))
  prepared <- prepare_plot(object, "posterior", "mu", conditional = TRUE)
  post <- prepared$payload$layers[[1L]]$posterior
  expect_true(post$curve$reflected)
  expect_equal(min(post$curve$x), .1)
  expect_equal(post$curve, expected)
  expect_equal(post$retained_rows, sum(active))
  expect_equal(post$event_probability, mean(active))
  overlay <- prepare_plot(object, "posterior", "mu", conditional = TRUE, prior = TRUE)
  expect_identical(overlay$payload$layers[[1L]]$posterior, post)
  averaged <- prepare_plot(object, "posterior", "mu")
  expect_equal(averaged$payload$layers[[1L]]$posterior$curve$atoms, data.frame(x = 0, mass = mean(!active)))
  shown <- plot(object, "mu", conditional = TRUE, plot_type = "ggplot")
  expect_identical(ggplot2::ggplot_build(shown)$data, ggplot2::ggplot_build(draw_plot(prepared, "ggplot"))$data)
})

test_that("detached posterior plots keep the typed original-scale warning and standardized values", {
  skip_if_not_certification("Fresh analyses run in the analysis-record case.")
  d <- data.frame(yi = c(.21, -.19, .25, .49, -.13, .14, .42, -.01, .26, .4, -.14, .02),
                  sei = rep(c(.15, .21, .24), 4), g = factor(rep(c("a", "b"), 6)), x = 1:12)
  object <- suppressMessages(classes = "RoBMA_formula_reference_zero",
    brma(yi = yi, sei = sei, data = d, mods = ~g:x, measure = "GEN",
         prior_unit_information_sd = 1, chains = 1L, sample = 150L,
         burnin = 200L, adapt = 350L, seed = 35L, parallel = FALSE,
         silent = TRUE, convergence_checks = set_convergence_checks(max_Rhat = NULL, min_ESS = NULL)))
  warning_once <- function(expr) {
    warnings <- list()
    value <- withCallingHandlers(expr, RoBMA_original_scale_unavailable = function(w) {
      warnings[[length(warnings) + 1L]] <<- w
      invokeRestart("muffleWarning")
    })
    expect_length(warnings, 1L)
    w <- warnings[[1L]]
    expect_s3_class(w, "RoBMA_original_scale_unavailable")
    expect_identical(w$reason, "original_scale_not_representable")
    expect_identical(w$parameter, "mu")
    expect_identical(w$terms, "g:x")
    expect_match(conditionMessage(w), "the posterior is plotted for the standardized predictors", fixed = TRUE)
    value
  }

  # The posterior reports one predictor scale, including when a plot only
  # shows a parameter outside the formula that needs the fallback.
  for (parameter in c("mu", "tau")) {
    standardized <- prepare_plot(object, "posterior", parameter, standardized_coefficients = TRUE)
    fallback <- warning_once(prepare_plot(object, "posterior", parameter))
    expect_identical(fallback, standardized)
    shown <- warning_once(plot(object, parameter, plot_type = "ggplot"))
    expect_s3_class(shown, "ggplot")
    expect_identical(ggplot2::ggplot_build(shown)$data,
                     ggplot2::ggplot_build(draw_plot(fallback, "ggplot"))$data)
  }
  expect_error(prepare_plot(object, "prior", "mu", standardized_coefficients = FALSE),
               class = "BayesTools_formula_transform_unavailable")
  selection <- BayesTools::parameter_catalog_resolve(BayesTools::parameter_catalog(object$fit), "tau")
  expect_error(BayesTools::parameter_support(object$fit, selection, conditional = TRUE),
               class = "BayesTools_no_inclusion_event")
})

test_that("only unmodified numeric scalar priors use the direct density shortcut", {
  plain <- prior("normal", list(0, .4))
  modified <- plain
  attr(modified, "multiply_by") <- "sigma"
  bound <- BayesTools::JAGS_formula(
    ~ x, "mu", data.frame(x = 1:4),
    list(intercept = plain, group = BayesTools::prior_regularized("horseshoe", .5, terms = "x"))
  )
  regularized <- bound$prior_list$mu_x
  expect_true(BayesTools::is.prior.simple(regularized))
  expect_true(BayesTools::is.prior.regularized_term(regularized))
  expect_true(.density_literal_prior(plain))
  expect_false(.density_literal_prior(regularized))
  expect_false(.density_literal_prior(modified))
  expect_false(.density_literal_prior(prior("normal", list(expression(m), .4))))
})

test_that("mixture display windows retain all component weights without normalizing visible tails", {

  spike <- prior("point", list(-2), prior_weights = 1)
  normal <- prior("normal", list(.2, .35), prior_weights = 3)
  mixture <- BayesTools::prior_mixture(list(spike, normal), is_null = c(TRUE, FALSE))
  law <- BayesTools::transformed_prior_density(list(x = mixture), "x", parameter = "x")
  window <- range(c(range(spike), range(normal)))
  overlay <- .density_prior_law_curve(law, NULL, display_prior = mixture)
  panel <- .density_prior_law_curve(law, NULL, display_prior = mixture, prior_only = TRUE)
  clipped <- .density_prior_law_curve(law, NULL, c(-.1, .5), display_prior = mixture)
  expect_equal(range(overlay$x), window)
  expect_equal(range(panel$x), range(pretty(window)))
  expect_length(panel$x, 500L)
  expect_equal(range(clipped$x), c(-.1, .5))
  for (curve in list(overlay, panel, clipped)) {
    expect_equal(curve$atoms, data.frame(x = -2, mass = .25))
    expect_equal(curve$continuous_mass, .75)
    expect_equal(curve$y, .75 * stats::dnorm(curve$x, .2, .35), tolerance = 1e-8)
  }
})

test_that("density plots retain requested prior windows and replay accepted diagnostics", {
  skip_if_not_certification("Fresh analyses run in the analysis-record case.")
  d <- data.frame(yi = c(.21, -.19, .25, .49, -.13, .14, .42, -.01, .26, .4, -.14, .02),
                  sei = rep(c(.15, .21, .24), 4))
  model <- function(priors) {
    brma(yi = yi, sei = sei, data = d, measure = "GEN", prior_unit_information_sd = 1,
         prior_effect = prior("normal", list(.1, .4)), prior_heterogeneity = prior("uniform", list(0, 1)),
         chains = 1L, sample = 150L, burnin = 150L, adapt = 250L, silent = TRUE, seed = 35L,
         only_priors = priors, convergence_checks = set_convergence_checks(max_Rhat = NULL, min_ESS = NULL))
  }
  fitted <- model(FALSE)
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off(), add = TRUE)
  for (object in list(fitted, model(TRUE))) {
    p <- plot_prior(object, "mu", plot_type = "ggplot", xlim = c(-4, 4))
    curve <- p$layers[[1L]]$data
    expect_equal(range(curve$x), c(-4, 4))
    expect_equal(curve$y, stats::dnorm(curve$x, .1, .4))
    outside <- c(1.1, 2.1)
    empty <- prepare_plot(object, "prior", "tau", prior_range = outside)
    grid <- empty$payload$layers[[1L]]$prior
    expect_equal(range(grid$x), outside)
    expect_true(all(grid$y == 0))
    expect_equal(grid$continuous_mass, 1)
    expect_invisible(plot_prior(object, "tau", xlim = outside))
    expect_s3_class(draw_plot(empty, "ggplot"), "ggplot")
  }
  capture <- function(expr) {
    warnings <- list()
    value <- withCallingHandlers(expr, RoBMA_density_plot_warning = function(w) {
      warnings[[length(warnings) + 1L]] <<- w
      invokeRestart("muffleWarning")
    })
    list(value = value, warnings = warnings)
  }
  for (method in c("qCMDE", "IWMDE")) {
    prepared <- prepare_plot(fitted, "posterior", "mu", density_method = method,
                             density_control = list(samples = 100L))
    messages <- prepared$payload$layers[[1L]]$posterior$warnings
    expect_true("Density uses only 100 estimator rows (warning threshold 500; recommended minimum 300)." %in% messages)
    for (result in list(
      capture(plot(fitted, "mu", plot_type = "ggplot", density_method = method,
                   density_control = list(samples = 100L))),
      capture(draw_plot(unserialize(serialize(prepared, NULL)), "ggplot"))
    )) {
      expect_s3_class(result$value, "ggplot")
      expect_identical(vapply(result$warnings, conditionMessage, character(1)), messages)
      w <- result$warnings[[1L]]
      expect_s3_class(w, "RoBMA_density_warning")
      expect_identical(w$method, method)
      expect_identical(w$parameter, "mu")
      expect_identical(w$layers, "mu")
    }
    bad <- prepared
    bad$payload$layers[[1L]]$posterior$curve$y[] <- 0
    expect_error(draw_plot(bad), class = "RoBMA_plot_data_error")
    bad <- prepared
    bad$payload$layers[[1L]]$posterior$warnings <- NA_character_
    expect_error(draw_plot(bad), class = "RoBMA_plot_data_error")
  }
})

test_that("the original-scale projection keeps the accepted density and its corresponding atoms", {
  skip_if_not_certification("Fresh analyses run in the analysis-record case.")
  d <- data.frame(yi = c(.21, -.19, .25, .49, -.13, .14, .42, -.01, .26, .4, -.14, .02),
                  sei = rep(c(.15, .21, .24), 4), x = 1:12)
  object <- BMA(yi = yi, sei = sei, data = d, mods = ~ x, measure = "GEN",
                prior_unit_information_sd = 1, chains = 2L, sample = 500L,
                burnin = 250L, adapt = 350L, seed = 35L, parallel = FALSE,
                silent = TRUE, convergence_checks = set_convergence_checks(max_Rhat = NULL, min_ESS = NULL))
  result <- prepare_plot(object, "posterior", "mu", density_method = "qCMDE",
                         density_control = list(samples = 400L))
  layer <- result$payload$layers[[1L]]
  expect_identical(layer$scale, "original")
  draws <- as.matrix(coda::as.mcmc(object$fit))
  off <- draws[, "mu_intercept_indicator"] == 1 & draws[, "mu_x_indicator"] == 1
  expect_equal(layer$posterior$curve$atoms, data.frame(x = 0, mass = mean(off)))

  # A deliberately different valid pair detects a renderer that substitutes
  # the sample atom mass for the mass accompanying the estimator's grid.
  estimate <- list(density = list(x = c(-1, 0, 1), y = c(0, .63, 0)),
                   atoms = data.frame(x = 0, mass = .37), warning = character())
  testthat::local_mocked_bindings(.density_estimated_curve = function(...) estimate, .package = "RoBMA")
  stored <- prepare_plot(object, "posterior", "mu", density_method = "qCMDE")
  curve <- stored$payload$layers[[1L]]$posterior$curve
  expect_identical(curve$atoms, estimate$atoms)
  expect_identical(curve$x, estimate$density$x)
  expect_identical(curve$y, estimate$density$y)
  expect_equal(curve$continuous_mass, .63)
})
