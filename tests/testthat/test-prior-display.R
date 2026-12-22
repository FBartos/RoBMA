test_that("standalone prior curves transform both coordinates and densities", {
  law <- prior("normal", list(.3, .7))
  expect_identical(print_prior(law, silent = TRUE), law)
  expect_output(print_prior(law), "Normal")
  before <- grDevices::dev.cur()
  data <- prepare_plot(law, "prior", transformation = "exp")
  expect_identical(grDevices::dev.cur(), before)
  curve <- data$payload$curves
  expect_lt(max(abs(curve$y - stats::dnorm(log(curve$x), .3, .7) / curve$x)), 1e-5)
  spike <- prepare_plot(prior("point", list(1)), "prior")
  expect_null(spike$payload$curves)
  expect_equal(spike$payload$spikes$mass, 1)
  expect_s3_class(plot_prior(law, plot_type = "ggplot"), "ggplot")
  stored <- unserialize(serialize(data, NULL))
  expect_equal(ggplot2::ggplot_build(draw_plot(stored, "ggplot"))$data,
               ggplot2::ggplot_build(plot_prior(law, plot_type = "ggplot", transformation = "exp"))$data)
  bad <- stored
  bad$payload$curves$y[1L] <- NA_real_
  expect_error(draw_plot(bad), class = "RoBMA_plot_data_error")
})

test_that("prior-only terms use declared cells and conditional laws without sampling", {
  d <- data.frame(y = c(.1,.2,-.12,.15,.4,.1), se = .2, g = factor(rep(c("a","b"), 3)), x = 1:6)
  spec <- BMA(yi = y, sei = se, data = d, mods = ~g + x, measure = "GEN",
              prior_unit_information_sd = 1, only_priors = TRUE)
  expect_s3_class(spec, "only_priors.brma")
  expect_output(print(spec), "intercept")
  expect_error(predict(spec), class = "RoBMA_input_error")
  expect_equal(print_prior(spec, "mu", silent = TRUE), print_prior(spec, "effect", silent = TRUE))
  expect_error(print_prior(spec, parameter_scale = "x", component = "mods"),
               class = "RoBMA_component_mismatch")
  m <- prepare_plot(spec, "prior", "g")
  expect_equal(m$payload$spikes$mass, rep(.5, 2))
  expect_equal(m$payload$spikes$x, c(0, 0))
  expect_length(m$payload$labels, 2L)
  layer <- m$payload$curves
  expect_lt(max(abs(layer$y - .5 * stats::dnorm(layer$x, sd = .25))), 1e-5)
  given <- prepare_plot(spec, "prior", "g", conditional = TRUE)
  expect_null(given$payload$spikes)
  expect_lt(max(abs(given$payload$curves$y - stats::dnorm(given$payload$curves$x, sd = .25))), 1e-5)

  # An original-scale intercept contains the product of the fitted slope
  # and the shift. Both coefficients must be off to create the atom at zero.
  shifted <- prepare_plot(spec, "prior", "mu", standardized_coefficients = FALSE)
  expect_equal(shifted$payload$spikes$mass, .25)
  ratio <- mean(d$x) / stats::sd(d$x)
  expected <- function(x) {
    (stats::dnorm(x, sd = .5) + stats::dnorm(x, sd = .25 * ratio) +
       stats::dnorm(x, sd = sqrt(.5^2 + (.25 * ratio)^2))) / 4
  }
  expect_lt(max(abs(shifted$payload$curves$y - expected(shifted$payload$curves$x))), 1e-5)
  set.seed(81L)
  rng <- .Random.seed
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off(), add = TRUE)
  expect_invisible(plot(spec, "tau"))
  expect_s3_class(plot_prior(spec, parameter_mods = "g", plot_type = "ggplot"), "ggplot")
  expect_identical(.Random.seed, rng)
})

test_that("weight priors use the fixed steps and Dirichlet tail law", {
  fixed <- prior_weightfunction("two-sided", c(.05, .1), wf_fixed(c(1, .7, .35)))
  panel <- prepare_plot(fixed, "prior", rescale_p_values = FALSE)$payload
  expect_equal(panel$line$x, c(0, .05, .05, .1, .1, 1))
  expect_equal(panel$line$y, rep(c(1, .7, .35), each = 2L))
  expect_equal(panel$line$low, panel$line$y)
  expect_equal(panel$line$high, panel$line$y)
  random <- prior_weightfunction("one-sided", .025, wf_cumulative(c(2, 1)))
  line <- prepare_plot(random, "prior")$payload$line
  expect_equal(line$y, c(1, 1, 1/3, 1/3))
  expect_equal(c(line$low[3L], line$high[3L]), stats::qbeta(c(.025,.975), 1, 2))
  expect_s3_class(plot_prior(random, plot_type = "ggplot"), "ggplot")
})

test_that("standalone prior overlays share the serializable data path", {
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off(),add=TRUE)
  for (law in list(prior("normal",list(0,1)),prior_PET("normal",list(0,1)),
                   prior_weightfunction(steps=.025,weights=wf_fixed(c(1,.3))))) {
    p <- prepare_plot(law,"prior")
    expect_equal(plot_prior(law,as_data=TRUE),p$payload)
    if (inherits(law, "bt_law")) {
      expect_s3_class(plot(law, as_data = TRUE), "bt_plot_spec")
      expect_s3_class(lines(law, as_data = TRUE), "bt_plot_spec")
    } else {
      expect_equal(lines(law,as_data=TRUE),p$payload)
      expect_equal(plot(law,as_data=TRUE),p$payload)
    }
    plot(law)
    expect_silent(lines(law,col="red"))
    overlay <- lines(law,plot_type="ggplot")
    expect_true(length(overlay)>0L)
    expect_silent(ggplot2::ggplot_build(plot(law,plot_type="ggplot")+overlay))
  }
})
