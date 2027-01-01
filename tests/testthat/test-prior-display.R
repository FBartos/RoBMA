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
  shifted <- prepare_plot(spec, "prior", "intercept", standardized_coefficients = FALSE)
  expect_equal(shifted$payload$spikes$mass, .25)
  ratio <- mean(d$x) / stats::sd(d$x)
  expected <- function(x) {
    (stats::dnorm(x, sd = .5) + stats::dnorm(x, sd = .25 * ratio) +
       stats::dnorm(x, sd = sqrt(.5^2 + (.25 * ratio)^2))) / 4
  }
  expect_lt(max(abs(shifted$payload$curves$y - expected(shifted$payload$curves$x))), 1e-5)
  # the adjusted effect has the declared prior
  adjusted <- prepare_plot(spec, "prior", "mu", standardized_coefficients = FALSE)$payload
  expect_equal(adjusted$spikes$mass, .5)
  expect_lt(max(abs(adjusted$curves$y - .5 * stats::dnorm(adjusted$curves$x, sd = .5))), 1e-5)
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

test_that("standalone PET and PEESE priors default to implied mechanism bands with type = 'density' opt-in", {
  p_pet <- prior_PET("normal", list(1, 1))
  p_peese <- prior_PEESE("cauchy", list(0, 0.1))

  # Default mechanism view: Effect size vs Standard error on [0, 1]
  d_pet <- prepare_plot(p_pet, "prior")$payload
  expect_identical(d_pet$curve_type, "pet_peese")
  expect_true(isTRUE(d_pet$standalone_bias))
  expect_equal(range(d_pet$line$x), c(0, 1))
  q_pet <- BayesTools::bt_quantile(p_pet$law, c(0.025, 0.5, 0.975))
  expect_equal(c(d_pet$line$low[nrow(d_pet$line)], d_pet$line$y[nrow(d_pet$line)], d_pet$line$high[nrow(d_pet$line)]),
               q_pet, tolerance = 1e-10)

  d_peese <- prepare_plot(p_peese, "prior")$payload
  expect_identical(d_peese$curve_type, "pet_peese")
  q_peese <- BayesTools::bt_quantile(p_peese$law, c(0.025, 0.5, 0.975))
  mid_idx <- which.min(abs(d_peese$line$x - 0.5))
  expect_equal(d_peese$line$y[mid_idx], q_peese[2L] * (d_peese$line$x[mid_idx]^2), tolerance = 1e-10)

  g_pet <- plot(p_pet, plot_type = "ggplot")
  g_peese <- plot(p_peese, plot_type = "ggplot")
  expect_identical(g_pet$labels$x, "Standard error")
  expect_identical(g_pet$labels$y, "Effect size")
  expect_identical(g_peese$labels$x, "Standard error")
  expect_identical(g_peese$labels$y, "Effect size")
  expect_false(is.null(g_pet$labels$title))
  expect_silent(ggplot2::ggplot_build(g_pet))
  expect_silent(ggplot2::ggplot_build(g_peese))

  # Serializable bt_plot_spec coercion preserves mechanism band
  sp_pet <- BayesTools::as_bt_plot_spec(prepare_plot(p_pet, "prior"))
  expect_s3_class(sp_pet, "bt_plot_spec")
  expect_identical(sp_pet$kind, "band")

  # Explicit type = "density" returns the 1D slope density
  d_dens <- prepare_plot(p_pet, "prior", type = "density")$payload
  expect_null(d_dens$line)
  expect_true(is.data.frame(d_dens$curves) && nrow(d_dens$curves) > 10L)
  g_dens <- plot(p_pet, type = "density", plot_type = "ggplot")
  expect_identical(g_dens$labels$y, "Density")
  expect_silent(ggplot2::ggplot_build(g_dens))

  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off(), add = TRUE)
  expect_invisible(plot(p_pet))
  expect_invisible(plot(p_peese))
  expect_invisible(plot(p_pet, type = "density"))

  # Standalone PET/PEESE mechanism plot handles negative xlim start, rejects nonpositive upper limit,
  # and propagates transformation to ylab
  d_pet_neg <- plot(p_pet, xlim = c(-0.1, 2), as_data = TRUE)
  expect_equal(range(d_pet_neg$line$x), c(0, 2))
  expect_error(plot(p_pet, xlim = c(-2, -0.5)), class = "RoBMA_plot_error")
  expect_error(plot(p_pet, xlim = c(-1, -0.1), prior_range = c(0, 1), as_data = TRUE), class = "RoBMA_plot_error")
  g_pet_exp <- plot(p_pet, transformation = "exp", plot_type = "ggplot")
  expect_identical(g_pet_exp$labels$y, "Exponentiated effect size")
  g_pet_tanh <- plot(p_pet, transformation = "tanh", plot_type = "ggplot")
  expect_identical(g_pet_tanh$labels$y, "Effect size (tanh)")
  sp_pet_exp <- BayesTools::as_bt_plot_spec(prepare_plot(p_pet, "prior", transformation = "exp"))
  expect_identical(sp_pet_exp$axes$y$title, "Exponentiated effect size")
})

test_that("the prior of tau includes the inclusion of the random terms", {
  d <- data.frame(y = c(.1, .3, -.1, .2, .4, 0), v = .04, study = rep(1:3, 2), obs = 1:6)
  f <- suppressWarnings(BMA.mv(yi = y, V = v, random = list(~ 1 | study, ~ 1 | obs), data = d, measure = "SMD", sample = 100L,
                               burnin = 50L, adapt = 100L, chains = 1L, seed = 1L, convergence_checks = NULL, silent = TRUE))
  for (parameter in c("tau", "tau2")) {
    parts <- .prior_request(f, parameter, "auto", TRUE, FALSE)
    total <- .prior_request(f, paste0(parameter, "_total"), "random", TRUE, FALSE)
    expect_identical(names(parts), parameter)
    expect_equal(unname(parts), unname(total))
  }
  # Without either of the terms, tau is zero with probability 1/4
  exclusion <- hypothesis(f, "tau > 0", conditional = FALSE, include_probabilities = TRUE)$prior_prob_alt
  masses <- vapply(.prior_request(f, "tau", "auto", TRUE, FALSE)$tau, function(part) part$mass, numeric(1L))
  expect_equal(exclusion, .75)
  expect_equal(masses, rep(.25, 4))
})

test_that("the prior curve of tau2 starts at its finite density at zero", {
  fit <- brma(yi = c(.1, .3, .2, .5), sei = rep(.2, 4), scale = ~ x, data = data.frame(x = 1:4), measure = "SMD",
    prior_heterogeneity = prior("gamma", list(2, 6)), prior_scale = prior("normal", list(.1, .25)), only_priors = TRUE)
  curve <- plot_prior(fit, "tau2", standardized_coefficients = FALSE, prior_range = c(0, .1), n_points = 3L, as_data = TRUE)$curves
  expect_equal(curve$x, c(0, .05, .1))
  # f(tau2 = 0) is 36 / 2 at the mean of x
  expect_true(is.finite(curve$y[1L]) && curve$y[1L] > curve$y[2L])
  expect_equal(curve$y[1L], 18, tolerance = 1e-5)
  expect_identical(.square_zero_density(prior("gamma", list(3, 6))), 0)
})

test_that("the prior of tau includes the inclusion of the random terms", {
  d <- data.frame(y = c(.1, .3, -.1, .2, .4, 0), v = .04, study = rep(1:3, 2), obs = 1:6)
  f <- suppressWarnings(BMA.mv(yi = y, V = v, random = list(~ 1 | study, ~ 1 | obs), data = d, measure = "SMD", sample = 100L,
                               burnin = 50L, adapt = 100L, chains = 1L, seed = 1L, convergence_checks = NULL, silent = TRUE))
  for (parameter in c("tau", "tau2")) {
    parts <- .prior_request(f, parameter, "auto", TRUE, FALSE)
    total <- .prior_request(f, paste0(parameter, "_total"), "random", TRUE, FALSE)
    expect_identical(names(parts), parameter)
    expect_equal(unname(parts), unname(total))
  }
  # Without either of the terms, tau is zero with probability 1/4
  exclusion <- hypothesis(f, "tau > 0", conditional = FALSE, include_probabilities = TRUE)$prior_prob_alt
  masses <- vapply(.prior_request(f, "tau", "auto", TRUE, FALSE)$tau, function(part) part$mass, numeric(1L))
  expect_equal(exclusion, .75)
  expect_equal(masses, rep(.25, 4))
})
