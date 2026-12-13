# Independent one-coordinate Normal priors with an orthonormal factor and a
# treatment factor. The latter adds structural zero cells to their interaction.
.level_prior_replay <- function(h_levels = c("p", "q"), treatment_owner = FALSE, standardize = TRUE) {

  data <- expand.grid(x = 1:3, f = factor(c("A", "B")), h = factor(h_levels))
  data$x <- 2 * data$x / stats::sd(data$x)
  data$yi <- seq(-.2, .2, length.out = nrow(data))
  orth <- prior_factor("mnormal", list(0, .35), contrast = "orthonormal")
  treatment <- prior_factor("normal", list(1, .4), contrast = "treatment")
  interaction <- if (treatment_owner) prior_factor("normal", list(0, .35), contrast = "treatment") else orth
  object <- brma(yi = yi, sei = rep(.5, nrow(data)), mods = ~ x * f * h,
    data = data, measure = "GEN", prior_unit_information_sd = 1,
    prior_mods = list(f = orth, h = treatment, `x:f` = orth, `x:h` = treatment,
      `f:h` = interaction, `x:f:h` = interaction), prior_heterogeneity = prior("point", list(0)),
    standardize_continuous_predictors = standardize,
    only_priors = TRUE, silent = TRUE)
  setup <- review_compile_object(object)
  cols <- review_prior_columns(c(setup$compiled$mu$prior_list, .create_fit_priors(object$data, object$priors)))
  withr::local_seed(163L)
  samples <- matrix(stats::rnorm(200 * length(cols)), 200, dimnames = list(NULL, cols))
  samples[, "tau"] <- 0
  fit <- review_attach_replay(setup, samples)
  class(fit) <- setdiff(class(fit), "only_priors.brma")
  list(priors = object, fit = fit, x = data$x)
}

# The default replay, built once for the tests that only read it.
.level_prior_replay_cache <- new.env(parent = emptyenv())

.default_level_prior_replay <- function() {

  if (is.null(.level_prior_replay_cache[["default"]])) {
    .level_prior_replay_cache[["default"]] <- .level_prior_replay()
  }

  return(.level_prior_replay_cache[["default"]])
}

test_that("a mean-difference factor overlays one declared marginal on the requested window", {

  dat <- data.frame(group = factor(rep(c("a", "b", "c"), 4)), yi = seq(-.2, .2, length.out = 12))
  withr::local_seed(173L)
  for (normal in c(TRUE, FALSE)) {
    prior_group <- if (normal) {
      prior_factor("mnormal", list(0, .35), contrast = "meandif")
    } else {
      prior_factor("mt", list(0, .35, 4), contrast = "meandif")
    }
    object <- brma(yi = yi, sei = rep(.5, nrow(dat)), mods = ~ group,
      data = dat, measure = "GEN", prior_unit_information_sd = 1,
      prior_mods = list(group = prior_group), prior_heterogeneity = prior("point", list(0)),
      only_priors = TRUE, silent = TRUE)
    setup <- review_compile_object(object)
    cols <- review_prior_columns(c(setup$compiled$mu$prior_list, .create_fit_priors(object$data, object$priors)))
    samples <- matrix(stats::rnorm(80 * length(cols)), 80, dimnames = list(NULL, cols))
    samples[, "tau"] <- 0
    fit <- review_attach_replay(setup, samples)

    # The rows of this mean-difference design have unit norm. Each marginal
    # retains the declared scale, independently of the posterior draws.
    limits <- if (normal) stats::qnorm(c(.005, .995), sd = .35) else .35 * stats::qt(c(.01, .99), df = 4)
    for (window in list(NULL, c(-.1, .2))) {
      plot <- prepare_plot(fit, "posterior", parameter_mods = "group", prior = TRUE, prior_range = window)
      layers <- plot$payload$layers
      expect_length(layers, 3L)
      common <- layers[[1L]]$prior
      for (layer in layers) expect_identical(layer$prior, common)
      expect_length(common$x, 1000L)
      expect_equal(range(common$x), if (is.null(window)) limits else window, tolerance = 1e-12)
      y <- if (normal) stats::dnorm(common$x, sd = .35) else stats::dt(common$x / .35, df = 4) / .35
      expect_equal(common$y, y, tolerance = 1e-12)
      expect_identical(common$continuous_mass, 1)
    }
  }
})

test_that("scaled whole-factor priors use the same level marginals as posterior overlays", {

  model <- .default_level_prior_replay()
  ratio <- mean(model$x) / stats::sd(model$x)
  for (term in c("f", "x:f")) {
    # The fitted level loading is +/- 1/sqrt(2). Centering shifts the
    # main effect by -mean(x)/sd(x) times its independent interaction.
    sd <- .35 / sqrt(2) * if (term == "f") sqrt(1 + ratio^2) else 1 / stats::sd(model$x)
    for (object in list(model$priors, model$fit)) {
      display <- capture.output(laws <- print_prior(object, term, standardized_coefficients = FALSE))
      expect_named(laws, c("A", "B"))
      expect_true(all(c("  A:", "  B:") %in% display))
      for (law in laws) {
        expect_equal(BayesTools::prior_density_ordinate(law, .1)$log_density,
          stats::dnorm(.1, sd = sd, log = TRUE), tolerance = 1e-9)
      }
      graph <- plot_prior(object, term, standardized_coefficients = FALSE, plot_type = "ggplot")
      curve <- ggplot2::layer_data(graph, 1L)
      expect_setequal(unique(curve$group), 1:2)
      expect_equal(curve$y, stats::dnorm(curve$x, sd = sd), tolerance = 1e-5)
    }
    posterior <- plot(model$fit, term, standardized_coefficients = FALSE, prior = TRUE, plot_type = "ggplot")
    for (i in 1:2) {
      curve <- ggplot2::layer_data(posterior, i)
      expect_equal(curve$y, stats::dnorm(curve$x, sd = sd), tolerance = 1e-5)
    }
    .with_temp_plot_device({
      plot_prior(model$fit, term, standardized_coefficients = FALSE)
      lines(model$fit, term, standardized_coefficients = FALSE)
    })
  }
  both <- print_prior(model$fit, c("x:f", "x:h"), standardized_coefficients = FALSE, silent = TRUE)
  expect_named(both[[1L]], c("A", "B"))
  # The treatment-coded term retains its directional, nonreference coefficient.
  expect_equal(BayesTools::prior_density_ordinate(both[[2L]], .3)$log_density,
    stats::dnorm(.3, mean = 1 / stats::sd(model$x), sd = .4 / stats::sd(model$x), log = TRUE),
    tolerance = 1e-9)
})

test_that("whole terms follow the compiled interaction design at every contrast dimension", {

  for (treatment_owner in c(FALSE, TRUE)) {
    model <- .level_prior_replay(h_levels = c("p", "q", "r"), treatment_owner = treatment_owner,
      standardize = FALSE)
    term <- "f:h"
    for (object in list(model$priors, model$fit)) {
      laws <- print_prior(object, term, standardized_coefficients = FALSE, silent = TRUE)
      expect_named(laws, c("f=A, h=p", "f=B, h=p", "f=A, h=q", "f=B, h=q", "f=A, h=r", "f=B, h=r"))
      text <- capture.output(fitted_laws <- print_prior(object, term))
      expect_named(fitted_laws, names(laws))
      expect_true(all(paste0("  ", names(laws), ":") %in% text))
      expect_lt(length(text), 25L)
      summary <- capture.output(print(fitted_laws))
      expect_length(summary, length(laws))
      expect_match(summary[1], "P(X = 0) = 1", fixed = TRUE)
      expect_match(summary[3], "continuous mass 1", fixed = TRUE)
      for (i in 1:2) expect_equal(BayesTools::prior_density_ordinate(laws[[i]], 0)$point_mass, 1)
      for (i in 3:6) expect_equal(BayesTools::prior_density_ordinate(laws[[i]], .1)$log_density,
        stats::dnorm(.1, sd = .35 / sqrt(2), log = TRUE), tolerance = 1e-9)
      prior_layers <- .random_prior_layers(plot_prior(object, term, plot_type = "ggplot"))
      expect_length(prior_layers$arrows, 2L)
      expect_length(unique(prior_layers$curve$group), 4L)
    }
    no_prior <- plot(model$fit, term, prior = FALSE, plot_type = "ggplot")
    with_prior <- plot(model$fit, term, prior = TRUE, plot_type = "ggplot")
    expect_length(.random_prior_layers(no_prior)$arrows, 2L)
    expect_length(.random_prior_layers(with_prior)$arrows, 4L)
    for (i in 3:6) {
      curve <- ggplot2::layer_data(with_prior, i)
      expect_equal(curve$y, stats::dnorm(curve$x, sd = .35 / sqrt(2)), tolerance = 1e-5)
    }
    .with_temp_plot_device({
      plot_prior(model$fit, term)
      lines(model$fit, term)
    })
  }

  binary <- .level_prior_replay(treatment_owner = TRUE)
  laws <- print_prior(binary$fit, "x:f:h", standardized_coefficients = FALSE, silent = TRUE)
  expect_named(laws, c("f=A, h=p", "f=B, h=p", "f=A, h=q", "f=B, h=q"))
  expect_equal(BayesTools::prior_density_ordinate(laws[[1L]], 0)$point_mass, 1)
  expect_equal(BayesTools::prior_density_ordinate(laws[[3L]], .1)$log_density,
    stats::dnorm(.1, sd = .35 / sqrt(2) / 2, log = TRUE), tolerance = 1e-9)
  # Pure treatment contrasts still select the nonreference coefficient.
  expect_identical(print_prior(binary$fit, "h", silent = TRUE), binary$fit$priors$mods$h)

  changed <- .level_prior_replay(h_levels = c("p", "q", "r"), treatment_owner = TRUE)
  for (object in list(changed$priors, changed$fit)) {
    expect_error(plot_prior(object, "f:h", standardized_coefficients = FALSE),
      class = "RoBMA_density_method_original_scale")
    expect_error(print_prior(object, "x:f:h", standardized_coefficients = FALSE, silent = TRUE),
      class = "RoBMA_density_method_original_scale")
  }
})

test_that("a mixed-contrast term retains its reference-level atoms on both predictor scales", {

  model <- .default_level_prior_replay()
  term <- "x:f:h"
  laws <- print_prior(model$fit, term, standardized_coefficients = FALSE, silent = TRUE)
  expect_named(laws, c("f=A, h=p", "f=B, h=p", "f=A, h=q", "f=B, h=q"))
  for (i in 1:2) expect_equal(BayesTools::prior_density_ordinate(laws[[i]], 0)$point_mass, 1)
  for (std in c(FALSE, TRUE)) {
    sd <- .35 / sqrt(2) / if (std) 1 else stats::sd(model$x)
    for (object in list(model$priors, model$fit)) {
      graph <- plot_prior(object, term, standardized_coefficients = std, plot_type = "ggplot")
      layers <- .random_prior_layers(graph)
      expect_length(layers$arrows, 2L)
      for (arrow in layers$arrows) {
        expect_equal(arrow$x, 0)
        expect_equal(arrow$yend / graph$bt_scale_y2_state$scale_y2, 1)
      }
      expect_equal(layers$curve$y, stats::dnorm(layers$curve$x, sd = sd), tolerance = 1e-5)
    }
    posterior <- plot(model$fit, term, standardized_coefficients = std, prior = TRUE, plot_type = "ggplot")
    # Two prior atoms followed by the two nonreference prior level curves.
    for (i in 1:2) {
      arrow <- ggplot2::layer_data(posterior, i)
      expect_equal(arrow$x, 0)
      expect_equal(arrow$yend / posterior$bt_scale_y2_state$scale_y2, 1)
      curve <- ggplot2::layer_data(posterior, i + 2L)
      expect_equal(curve$y, stats::dnorm(curve$x, sd = sd), tolerance = 1e-5)
    }
    .with_temp_plot_device({
      plot_prior(model$fit, term, standardized_coefficients = std)
      lines(model$fit, term, standardized_coefficients = std)
    })
  }
})

test_that("unchanged non-centered multi-coordinate priors keep their output transformation", {

  dat <- expand.grid(f = factor(c("A", "B")), h = factor(c("p", "q", "r")),
    g = factor(c("u", "v")), o = ordered(c("lo", "mid", "hi"), c("lo", "mid", "hi")))
  dat$yi <- seq(-.2, .2, length.out = nrow(dat))
  dat$x <- seq_len(nrow(dat))
  orth <- prior_factor("mnormal", list(0, .35), contrast = "orthonormal")
  priors <- list(f = orth, h = prior_factor("normal", list(0, .4), contrast = "treatment"),
    g = prior_factor("normal", list(0, .4), contrast = "independent"),
    o = prior_ordered(prior("normal", list(0, .4), list(0, Inf)), allocation = c(.25, .75)), `f:h` = orth)
  layer_data <- function(plot) {
    if (is.null(plot)) return(NULL)
    if (inherits(plot, "ggplot")) return(ggplot2::ggplot_build(plot)$data)
    lapply(plot, layer_data)
  }
  for (with_x in c(FALSE, TRUE)) {
    mods <- if (with_x) ~ x + f*h + g + o else ~ f*h + g + o
    obj <- brma(yi = yi, sei = rep(.5, nrow(dat)), mods = mods, data = dat, measure = "GEN",
      prior_unit_information_sd = 1, prior_mods = priors, prior_heterogeneity = prior("point", list(0)),
      only_priors = TRUE, silent = TRUE)
    setup <- review_compile_object(obj)
    full_priors <- c(setup$compiled$mu$prior_list, .create_fit_priors(obj$data, obj$priors))
    fit <- review_attach_replay(setup, BayesTools:::.generate_prior_sample_matrix(full_priors, 12, seed = 4))
    for (object in list(obj, fit)) {
      # The released plotting path uses the declared factor prior's renderer,
      # which does not depend on the predictor scale.
      expected <- lapply(stats::setNames(nm = c("h", "g", "o")), function(term) {
        declared <- print_prior(object, term, silent = TRUE)
        layer_data(withr::with_seed(8, plot(declared, plot_type = "ggplot", transformation = "exp")))
      })
      # Without a continuous predictor the header and the plots of the two
      # scales are identical objects, so the original scale represents both.
      for (std in if (with_x) c(TRUE, FALSE) else FALSE) {
        header <- capture.output(print_prior(object, "f:h", standardized_coefficients = std))[1L]
        suffix <- if (!with_x) "" else if (std) " [fitted]" else " [original]"
        expect_identical(header, paste0("mu_f:h", suffix))
        for (term in c("h", "g", "o")) {
          actual <- withr::with_seed(8, plot_prior(object, term, plot_type = "ggplot",
            standardized_coefficients = std, transformation = "exp"))
          expect_equal(layer_data(actual), expected[[term]], info = paste(term, std, with_x))
        }
      }
    }
  }
  changed <- .level_prior_replay(h_levels = c("p", "q", "r"))
  for (object in list(changed$priors, changed$fit)) {
    expect_error(plot_prior(object, "h", standardized_coefficients = FALSE, transformation = "exp"),
      class = "RoBMA_density_method_original_scale")
  }
})
