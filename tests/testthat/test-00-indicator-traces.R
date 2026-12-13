test_that("bias component plots and switching use the categorical monitor", {
  dat <- data.frame(yi = c(.2, .4, .1, .3), sei = rep(.1, 4))
  setup <- review_compile_object(RoBMA(
    yi = yi, sei = sei, data = dat, measure = "SMD",
    prior_bias = list(prior_PET("normal", list(0, 1)), prior_PEESE("normal", list(0, 1))),
    only_priors = TRUE
  ))
  samples <- cbind(mu = .1, mu_indicator = 2, tau = .2, tau_indicator = 2,
                   PET = 0, PEESE = 0, bias_indicator = c(1, 2, 2, 3, 1, 1))
  fit <- review_attach_replay(setup, samples)
  frequency <- plot_diagnostic_trace(fit, parameter = "bias", statistic = "component",
                                     batch_size = 3, plot_type = "ggplot")
  expect_length(frequency, 3L)
  y <- function(plot) ggplot2::ggplot_build(plot)$data[[1L]]$y
  expect_equal(lapply(unname(frequency), y),
               list(c(1/3, 2/3), c(2/3, 0), c(0, 1/3)))
  inclusion <- plot_diagnostic(fit, parameter = "bias", type = "trace",
                               statistic = "inclusion", batch_size = 3, plot_type = "ggplot")
  switching <- plot_diagnostic_trace(fit, parameter = "bias", statistic = "switching",
                                     batch_size = 3, plot_type = "ggplot")
  expect_equal(y(inclusion), c(2/3, 1/3))
  expect_equal(y(switching), c(.5, .5))
})

test_that("random SD traces select the gate of the requested component", {
  fit <- review_bma_gate_replay()$object
  trace <- function(parameter) plot_diagnostic_trace(
    fit, parameter = parameter, component = "random", statistic = "switching",
    batch_size = 2, plot_type = "ggplot"
  )
  expect_equal(ggplot2::ggplot_build(trace("study: tau"))$data[[1L]]$y, c(1, 1))
  expect_equal(ggplot2::ggplot_build(trace("other: tau"))$data[[1L]]$y, c(0, 0))
  # The aggregate SD has a continuous prior and depends on both block gates.
  expect_error(trace("tau_total"), class = "RoBMA_indicator_unavailable")
})

test_that("an ordered random SD and its variance trace the total's monitored indicator", {

  dat <- expand.grid(f = ordered(c("low", "high"), levels = c("low", "high")),
                     study = factor(1:4))
  dat$yi <- seq(-.2, .2, length.out = nrow(dat))
  mixture <- BayesTools::prior_mixture(list(
    null = prior("point", list(0)), small = prior("uniform", list(.1, .6)),
    large = prior("uniform", list(.9, 1.4))
  ), is_null = c(TRUE, FALSE, FALSE))
  setup <- review_compile_object(brma.mv(yi = yi, V = diag(.16, nrow(dat)),
    data = dat, random = ~ diag(0 + f | study), measure = "GEN",
    prior_heterogeneity = prior_random(study = random_block(sd = prior_ordered(mixture, allocation = 1))),
    prior_unit_information_sd = 1, only_priors = TRUE, silent = TRUE))
  compiled <- setup$compiled$mu
  owner <- compiled$formula_design$random_effects[[1L]]$sd_parameter_names
  prior_draws <- BayesTools:::.generate_prior_sample_matrix(compiled$prior_list, 100L, seed = 42)
  indicator <- paste0(BayesTools:::.prior_ordered_total_name(owner), "_indicator")
  # Replay complete draws of each component, with known within-batch transitions.
  rows <- match(c(1, 2, 2, 3, 1, 1), prior_draws[, indicator])
  expect_false(anyNA(rows))
  draws <- prior_draws[rows, , drop = FALSE]
  fit <- review_attach_replay(setup, draws)
  y <- function(plot) ggplot2::ggplot_build(plot)$data[[1L]]$y
  trace <- function(parameter, statistic, object = fit) plot_diagnostic_trace(
    object, parameter = parameter, statistic = statistic, batch_size = 3, plot_type = "ggplot")
  for(parameter in c("tau(f)", "tau2(f)")){
    expect_equal(y(trace(parameter, "inclusion")), c(2/3, 1/3))
    expect_equal(y(trace(parameter, "switching")), c(.5, .5))
    components <- trace(parameter, "component")
    expect_named(components, names(mixture))
    expect_equal(lapply(unname(components), y), list(c(1/3, 2/3), c(2/3, 0), c(0, 1/3)))
  }
  # A restricted view cannot stand in for its source. Use it only to
  # exercise the refusal, then create a new incomplete synthetic source.
  missing <- fit
  incomplete <- draws[, colnames(draws) != indicator, drop = FALSE]
  missing$fit <- BayesTools::JAGS_with_draws(fit$fit, coda::mcmc.list(coda::mcmc(incomplete)))
  expect_error(trace("tau(f)", "inclusion", missing), class = "RoBMA_refit_required")
  missing <- .test_replay_rows(fit, incomplete)
  expect_error(trace("tau(f)", "inclusion", missing), indicator, fixed = TRUE,
               class = "BayesTools_plot_condition")
})
