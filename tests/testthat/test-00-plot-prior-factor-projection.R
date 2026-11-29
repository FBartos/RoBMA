# Independent one-coordinate Normal priors with an orthonormal factor and a
# treatment factor. The latter adds structural zero cells to their interaction.
.level_prior_replay <- function() {

  data <- expand.grid(x = 1:3, f = factor(c("A", "B")), h = factor(c("p", "q")))
  data$x <- 2 * data$x / stats::sd(data$x)
  data$yi <- seq(-.2, .2, length.out = nrow(data))
  orth <- prior_factor("mnormal", list(0, .35), contrast = "orthonormal")
  treatment <- prior_factor("normal", list(1, .4), contrast = "treatment")
  object <- brma(yi = yi, sei = rep(.5, nrow(data)), mods = ~ x * f * h,
    data = data, measure = "GEN", prior_unit_information_sd = 1,
    prior_mods = list(f = orth, h = treatment, `x:f` = orth, `x:h` = treatment,
      `f:h` = orth, `x:f:h` = orth), prior_heterogeneity = prior("point", list(0)),
    only_priors = TRUE, silent = TRUE)
  setup <- review_compile_object(object)
  cols <- names(c(setup$compiled$mu$prior_list, .create_fit_priors(object$data, object$priors)))
  withr::local_seed(163L)
  samples <- matrix(stats::rnorm(200 * length(cols)), 200, dimnames = list(NULL, cols))
  samples[, "tau"] <- 0
  fit <- review_attach_replay(setup, samples)
  class(fit) <- setdiff(class(fit), "only_priors.brma")
  list(priors = object, fit = fit, x = data$x)
}

test_that("scaled whole-factor priors use the same level marginals as posterior overlays", {

  model <- .level_prior_replay()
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

test_that("a mixed-contrast term retains its reference-level atoms on both predictor scales", {

  model <- .level_prior_replay()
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
