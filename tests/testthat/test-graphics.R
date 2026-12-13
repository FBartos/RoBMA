test_that("model widths and trace batches use the full joint event record", {
  d <- data.frame(
    yi = c(.21, -.19, .25, .49, -.13, .14, .42, -.01, .26, .4, -.14, .02),
    sei = rep(c(.15, .21, .24), 4), g1 = factor(rep(c("a", "b"), 6))
  )
  fit <- BMA(yi = yi, sei = sei, mods = ~ g1, data = d, measure = "GEN",
             prior_unit_information_sd = 1, chains = 2L, sample = 500L,
             burnin = 250L, adapt = 350L, seed = 35L, parallel = FALSE,
             silent = TRUE, convergence_checks = set_convergence_checks(max_Rhat = NULL, min_ESS = NULL))
  record <- .analysis(fit)
  means <- marginal_means(fit, bf = FALSE, density_method = "KDE")
  device <- grDevices::dev.cur()
  panels <- list(
    prepare_plot(fit, "models", "g1"),
    prepare_plot(fit, "diagnostic", "g1", type = "trace", statistic = "inclusion", batch_size = 100L),
    prepare_plot(fit, "posterior", "g1", conditional = TRUE),
    prepare_plot(means, "marginal_means", "g1")
  )
  expect_identical(grDevices::dev.cur(), device)

  panel <- panels[[1L]]$payload
  expect_identical(colnames(panel$events), colnames(record$events))
  expect_length(panel$labels, 2L)
  expect_identical(panel$models, prepare_plot(fit, "models")$payload$models)
  expected <- apply(panel$events, 1L, function(state) {
    mean(apply(record$events, 1L, function(row) all(row == state)))
  })
  expect_equal(panel$models$probability, unname(expected))
  included <- rep(panel$events[, "g1"], 2L)
  expect_identical(panel$cells$state != "excluded", unname(included))

  trace <- panels[[2L]]$payload$values
  active <- record$events[, "g1"]
  batch_means <- function(x) unlist(lapply(split(x, record$chain), function(y) {
    colMeans(matrix(y, nrow = 100L))
  }), use.names = FALSE)
  expect_equal(trace$y, batch_means(active))
  expect_equal(trace$x, batch_means(record$iteration))
  expect_equal(length(unique(trace$group)), 2L)
  expect_equal(panels[[3L]]$payload$retained, sum(active))
  expect_null(panels[[3L]]$payload$spikes)
  both_off <- !active & !record$events[, "intercept"]
  expect_equal(panels[[4L]]$payload$spikes$mass, rep(mean(both_off), 2L))

  expect_error(prepare_plot(fit, "models", unknown = TRUE), class = "RoBMA_unsupported_plot")
  overlay <- prepare_plot(fit, "posterior", "g1", prior = TRUE)
  expect_true(nrow(overlay$payload$prior$curves) > 0L)
  expect_identical(overlay$payload$ratio, overlay$payload$prior$ratio)
  density <- prepare_plot(fit, "diagnostic", "g1", type = "density")
  expect_equal(length(unique(density$payload$values$group)), 4L)
  expect_true(all(density$payload$values$y >= 0))
  expect_error(prepare_plot(fit, "diagnostic", "g1", type = "unknown"), class = "RoBMA_unsupported_plot")
  expect_error(draw_plot(panels[[1L]], parameter = "tau"), class = "RoBMA_unsupported_plot")
  bad <- panels[[1L]]
  bad$version <- 0L
  expect_error(draw_plot(bad), class = "RoBMA_plot_data_error")
  bad <- panels[[1L]]
  bad$payload$events[1L, "g1"] <- !bad$payload$events[1L, "g1"]
  expect_error(draw_plot(bad), class = "RoBMA_plot_data_error")
  bad <- panels[[1L]]
  attr(bad$payload$cells, "extra") <- function() fit
  expect_error(draw_plot(bad), class = "RoBMA_plot_data_error")

  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off(), add = TRUE)
  expect_identical(attr(plot_models(fit, "g1", plot_type = "ggplot"), "n_rows"), 2L)
  expect_invisible(plot_diagnostic(fit, "g1", type = "trace", statistic = "inclusion"))
  expect_invisible(graphics::plot(fit, "g1", conditional = TRUE))
  expect_invisible(graphics::plot(means, "g1"))

  saved <- serialize(panels, NULL)
  rm(fit, means, record, panels)
  set.seed(204L)
  before <- .Random.seed
  for (item in unserialize(saved)) {
    expect_invisible(draw_plot(item))
    chart <- draw_plot(item, plot_type = "ggplot")
    expect_s3_class(chart, "ggplot")
    expect_true(length(ggplot2::ggplot_build(chart)$data) > 0L)
  }
  expect_identical(.Random.seed, before)
})

test_that("bias bands use the complete posterior on the declared side", {
  draws <- cbind(mu_intercept = c(0, 1, 2, 3), PET = c(0, 0, 1, 0),
                 PEESE = c(0, 0, 0, 3), bias_indicator = 1:4,
                 "omega[1]" = 1, "omega[2]" = c(1, .2, 1, 1), "omega[3]" = 1)
  fit <- list(draws = draws, y = c(.4, -.1), se = c(.2, .1),
              averaged = TRUE, has_mods = FALSE,
              bias = list(kind = c("none", "selection", "PET", "PEESE"),
                          sign = -1, cuts = c(0, .05, .95, 1)))
  options <- list(prior = FALSE, show_data = TRUE, rescale_p_values = TRUE, xlim = c(0, 1))
  weights <- .bias_panel(fit, TRUE, options)
  expect_equal(weights$line$y, c(1, 1, .8, .8, 1, 1))
  expect_equal(weights$line$low[3], .26)
  expect_equal(weights$studies$p, stats::pnorm(fit$y / fit$se))
  options$transformation <- "exp"
  effect <- .bias_panel(fit, FALSE, options)
  expect_equal(effect$studies$yi, exp(fit$y))
  # At SE = 1 the signed draw values are 0, 1, 1, 0.
  expect_equal(effect$line$y[1000L], (1 + exp(1)) / 2)
  fit$averaged <- FALSE
  fit$bias$branches <- list(list(side = "two-sided", steps = .1))
  fit$bias$kind <- "selection"
  fit$draws[, "bias_indicator"] <- 1
  two <- .bias_panel(fit, TRUE, options)
  expect_equal(two$studies$p, 2 * stats::pnorm(-abs(fit$y / fit$se)))
  expect_equal(two$cuts, c(0, .1, 1))
})

test_that("similarly named location and scale terms retain separate populations", {
  d <- data.frame(yi = c(.21,-.19,.25,.49,-.13,.14,.42,-.01,.26,.4,-.14,.02),
                  sei = rep(c(.15,.21,.24), 4), g = factor(rep(c("a","b"), 6)), x = 1:12)
  fit <- BMA(yi = yi, sei = sei, data = d, mods = ~ x * g, scale = ~ x + g,
             measure = "GEN", prior_unit_information_sd = 1, prior_heterogeneity_null = NULL,
             chains = 2L, sample = 300L, seed = 35L, burnin = 250L, adapt = 1000L,
             silent = TRUE, convergence_checks = NULL)
  a <- .analysis(fit)
  expect_error(prepare_plot(fit, "posterior", "x"), class = "RoBMA_plot_data_error")
  loc <- prepare_plot(fit, "posterior", parameter_mods = "x", conditional = TRUE)
  scale <- prepare_plot(fit, "posterior", parameter_scale = "x", conditional = TRUE)
  expect_equal(loc$payload$retained, sum(a$events[, "x"]))
  expect_equal(scale$payload$retained, sum(a$events[, "scale:x"]))
  expect_equal(scale, prepare_plot(fit, "posterior", "log_tau_x", conditional = TRUE))
  trace <- prepare_plot(fit, "diagnostic", parameter_scale = "x", statistic = "inclusion", batch_size = 100L)
  expect_equal(trace$payload$values$y, colMeans(matrix(a$events[, "scale:x"], nrow = 100L)))
  expect_s3_class(plot_diagnostic_trace(fit, parameter_scale = "g", plot_type = "ggplot"), "ggplot")
  expect_s3_class(plot(fit, parameter_scale = "g", prior = TRUE, plot_type = "ggplot"), "ggplot")
  expect_s3_class(plot_models(fit, "scale:g", plot_type = "ggplot"), "ggplot")
  expect_equal(prepare_plot(fit, "models")$payload$models,
               prepare_plot(fit, "models", parameter = "scale:g")$payload$models)
})
