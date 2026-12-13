test_that("a standalone prior renders without a fitted model or a retained prior object", {
  original <- prior("normal", list(.25, .6), truncation = list(-.75, 1))
  before <- grDevices::dev.cur()
  prepared <- prepare_plot(original, "prior", par_name = "Effect", prior_range = c(-2, 2))
  expect_identical(grDevices::dev.cur(), before)
  expect_s3_class(prepared, "RoBMA_plot_data")
  expect_null(prepared$source)
  expect_identical(prepared$payload$label, "Effect")
  grid <- prepared$payload$layers[[1L]]$prior
  inside <- grid$x > -.75 & grid$x < 1
  normalizer <- diff(stats::pnorm(c(-.75, 1), .25, .6))
  expect_equal(grid$y[inside], stats::dnorm(grid$x[inside], .25, .6) / normalizer)
  expect_true(all(grid$y[grid$x < -.75 | grid$x > 1] == 0))
  expect_true(all(c(-.75, 1) %in% grid$x))
  expect_identical(grid$continuous_mass, 1)
  expect_s3_class(plot_prior(original, plot_type = "ggplot"), "ggplot")
  rm(original)
  stored <- unserialize(serialize(prepared, NULL))
  shown <- draw_plot(stored, "ggplot", col = "navy")
  expect_s3_class(shown, "ggplot")
  expect_identical(shown$layers[[1L]]$data$x, grid$x)
  expect_identical(shown$layers[[1L]]$data$y, grid$y)
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off(), add = TRUE)
  expect_invisible(draw_plot(stored))
})

test_that("standalone prior curves preserve mixed measures and transformed units", {
  point <- prior("point", list(.25))
  spike <- prepare_plot(point, "prior", transformation = "exp")
  curve <- spike$payload$layers[[1L]]$prior
  expect_length(curve$x, 0L)
  expect_identical(curve$continuous_mass, 0)
  expect_equal(curve$atoms, data.frame(x = exp(.25), mass = 1))
  expect_s3_class(draw_plot(spike, "ggplot"), "ggplot")

  mixture <- BayesTools::prior_mixture(list(
    prior("point", list(0), prior_weights = 1),
    prior("uniform", list(1, 2), prior_weights = 3)
  ), is_null = c(TRUE, FALSE))
  law <- BayesTools::transformed_prior_density(list(theta = mixture), "theta", parameter = "theta")
  for (input in list(mixture, law)) {
    display <- prepare_plot(input, "prior", xlim = c(-1, 4), transformation = "lin",
                            transformation_arguments = list(a = 1, b = -2))
    curve <- display$payload$layers[[1L]]$prior
    expect_equal(range(curve$x), c(-7, 3))
    expect_false(is.unsorted(curve$x))
    expect_equal(curve$atoms, data.frame(x = 1, mass = .25))
    expect_equal(curve$continuous_mass, .75)
    expect_equal(max(curve$y), .75 / 2)
    expect_true(all(curve$y[curve$x < -3 | curve$x > -1] == 0))
    transformed <- prepare_plot(input, "prior", prior_range = c(-7, 3), transformation = "lin",
                                transformation_arguments = list(a = 1, b = -2))
    expect_equal(range(transformed$payload$layers[[1L]]$prior$x), c(-7, 3))
    expect_s3_class(draw_plot(unserialize(serialize(display, NULL)), "ggplot"), "ggplot")
  }
  slab <- BayesTools::prior_spike_and_slab(prior("normal", list(0, 1)),
                                           prior_inclusion = prior("point", list(.25)))
  # The spike is outside this evaluation window but still has its full mass.
  saved <- prepare_plot(slab, "prior", prior_range = c(2, 4), transformation = "exp")
  curve <- saved$payload$layers[[1L]]$prior
  expect_equal(curve$atoms, data.frame(x = 1, mass = .75))
  expect_equal(curve$y, .25 * stats::dlnorm(curve$x))
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off(), add = TRUE)
  expect_invisible(draw_plot(spike))
  expect_invisible(draw_plot(saved))
})

test_that("standalone prior requests refuse unavailable laws and ambiguous arguments", {
  normal <- prior("normal", list(0, 1))
  modified <- normal
  attr(modified, "multiply_by") <- "sigma"
  for (value in list(BayesTools::prior_none(), modified, prior("normal", list(expression(m), 1)),
                     prior_factor("normal", list(0, 1), contrast = "treatment"),
                     structure(list(), class = "prior_linear_density"))) {
    expect_error(prepare_plot(value, "prior"), class = "RoBMA_detached_density_unavailable")
  }
  expect_error(prepare_plot(normal, "prior", transformation = list(fun = exp, inv = log, jac = exp)),
               class = "RoBMA_detached_density_unavailable")
  expect_error(prepare_plot(normal, "posterior"), class = "RoBMA_plot_data_error")
  expect_error(prepare_plot(normal, "prior", xlim = c(1, 2), prior_range = c(1, 2)),
               class = "RoBMA_plot_data_error")
  expect_error(prepare_plot(normal, "prior", transformation = "lin", transformation_arguments = list(b = 0)),
               class = "RoBMA_plot_data_error")
  expect_error(prepare_plot(normal, "prior", force_samples = TRUE), class = "RoBMA_plot_data_error")
  expect_error(draw_plot(prepare_plot(normal, "prior"), transformation = "exp"),
               class = "RoBMA_plot_data_error")
})
