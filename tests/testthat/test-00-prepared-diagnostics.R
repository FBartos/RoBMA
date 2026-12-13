source(testthat::test_path("common-functions.R"))

test_that("detached diagnostic panels keep coordinates, chain geometry and lag availability", {
  skip_if_not_certification("Fresh analyses run in the analysis-record case.")
  dat <- data.frame(yi = c(.21, -.19, .25, .49, -.13, .14, .42, -.01, .26, .4, -.14, .02),
                    sei = rep(c(.15, .21, .24), 4), g1 = factor(rep(c("a", "b"), 6)))
  fit <- BMA(yi = yi, sei = sei, mods = ~g1, data = dat, measure = "GEN",
             prior_unit_information_sd = 1, chains = 2L, sample = 250L,
             burnin = 200L, adapt = 350L, seed = 35L, parallel = FALSE,
             silent = TRUE, convergence_checks = set_convergence_checks(max_Rhat = NULL, min_ESS = NULL))
  before <- grDevices::dev.cur()
  prepared <- lapply(c("trace", "density", "autocorrelation"), function(type) {
    prepare_plot(fit, "diagnostic", parameter = "g1", type = type, lags = 4L, n_points = 64L)
  })
  expect_identical(before, grDevices::dev.cur())
  for (data in prepared) {
    expect_length(data$payload$panels, 2L)
    direct <- plot_diagnostic(fit, parameter = "g1", type = data$payload$type, plot_type = "ggplot",
                              lags = 4L, n_points = 64L)
    plots <- draw_plot(unserialize(serialize(data, NULL)), "ggplot")
    expect_length(plots, 2L)
    for (i in seq_along(plots)) {
      expect_identical(plots[[i]]$labels$title, direct[[i]]$labels$title)
      expect_identical(ggplot2::ggplot_build(plots[[i]])$data,
                       ggplot2::ggplot_build(direct[[i]])$data)
    }
  }
  chains <- coda::as.mcmc.list(fit$fit)
  for (j in 1:2) {
    trace <- prepared[[1L]]$payload$panels[[1L]]$chains[[j]]
    expect_equal(trace$x, as.numeric(stats::time(chains[[j]])))
    density <- prepared[[2L]]$payload$panels[[1L]]$chains[[j]]
    expect_length(density$x, 64L)
    ac <- prepared[[3L]]$payload$panels[[1L]]$chains[[j]]
    expect_equal(ac$x, 0:4)
    expect_equal(ac$y, as.numeric(stats::acf(trace$y, lag.max = 4L, plot = FALSE)$acf))
  }
  n <- nrow(chains[[1L]])
  expect_warning(long <- prepare_plot(fit, "diagnostic", "mu", type = "autocorrelation", lags = n),
                 class = "BayesTools_autocorrelation_unavailable")
  curve <- long$payload$panels[[1L]]$chains[[1L]]
  expect_identical(curve$reason[n + 1L], "chain_too_short")
  expect_true(is.na(curve$y[n + 1L]))
  expect_equal(curve$pair_count[n + 1L], 0L)
  expect_error(prepare_plot(fit, "diagnostic", "mu_g1_indicator", type = "trace"),
               class = "BayesTools_hypothesis_target")
  expect_error(prepare_plot(fit, "diagnostic", "unknown_parameter", type = "density"),
               "unknown_parameter", fixed = TRUE)
  expect_error(prepare_plot(fit, "diagnostic", "g1", type = "density", statistic = "switching"),
               class = "BayesTools_plot_condition")
  rm(fit)
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off(), add = TRUE)
  for (data in prepared) expect_invisible(draw_plot(data, color = "navy"))
  expect_error(draw_plot(long, lags = 1L), class = "RoBMA_plot_data_error")
  for (what in c("schema", "operator", "missing", "function")) {
    bad <- long
    switch(what,
      schema = {bad$payload$version <- 0L},
      operator = {bad$payload$style$main$op <- "eval"},
      missing = {bad$payload$panels[[1L]]$chains[[1L]]$reason[n + 1L] <- NA_character_},
      'function' = {attr(bad$payload$style, "custom") <- function() 1}
    )
    expect_error(draw_plot(bad), class = "RoBMA_plot_data_error")
  }
})

test_that("detached diagnostic gates use within-chain batches and distinct allocation owners", {
  skip_if_not_certification("Fresh analyses run in the analysis-record case.")
  dat <- data.frame(yi = c(.08, .13, .18, .20, .01, .05, .11, .16),
                    study = factor(rep(1:4, each = 2)), obs = factor(1:8))
  fit <- BMA.mv(yi = yi, V = diag(.04, 8), data = dat, measure = "GEN",
                random = list(study = ~ 1 | study, observation = ~ 1 | obs),
                prior_heterogeneity = list(prior("normal", list(0, .25), truncation = list(0, Inf)),
                                           prior("normal", list(0, .75), truncation = list(0, Inf))),
                prior_unit_information_sd = 1, chains = 2L, sample = 100L, burnin = 150L,
                adapt = 500L, parallel = FALSE, seed = 193L, silent = TRUE,
                convergence_checks = set_convergence_checks(max_Rhat = NULL, min_ESS = NULL))
  chains <- coda::as.mcmc.list(fit$fit)
  gates <- RoBMA:::.random_inclusion_sd_names(fit)
  expect_length(gates, 2L)
  diagnostic <- function(parameter, statistic, width = 33L) {
    prepare_plot(fit, "diagnostic", parameter, type = "trace", component = "random",
                 statistic = statistic, batch_size = width)
  }
  for (owner in names(gates)) {
    inclusion <- diagnostic(gates[[owner]], "inclusion")
    switching <- diagnostic(gates[[owner]], "switching")
    display <- draw_plot(switching, "ggplot", colour = "purple")
    for (j in 1:2) {
      chain <- chains[[j]]
      batch <- (seq_len(nrow(chain)) - 1L) %/% 33L
      states <- split(as.numeric(chain[, owner]), batch)
      iterations <- as.numeric(stats::time(chain))
      rates <- inclusion$payload$panels[[1L]]$chains[[j]]
      expect_equal(rates$x, as.numeric(tapply(iterations, batch, mean)))
      expect_equal(rates$y, vapply(states, mean, numeric(1)))
      changes <- switching$payload$panels[[1L]]$chains[[j]]
      expected <- vapply(states, function(z) {
        if (length(z) == 1L) NA_real_ else mean(diff(z) != 0)
      }, numeric(1))
      expect_equal(changes$y, expected)
      expect_equal(display$layers[[j]]$data$y, unname(expected[1:3]))
    }
    point <- draw_plot(diagnostic(gates[[owner]], "switching", 99L), "ggplot")
    expect_s3_class(point$layers[[1L]]$geom, "GeomPoint")
  }
  components <- diagnostic("tau_total", "component")
  expect_length(components$payload$panels, 2L)
  expect_identical(names(draw_plot(components, "ggplot")), names(components$payload$panels))
  expect_error(diagnostic("tau_total", "inclusion"), class = "BayesTools_plot_condition")
  bad <- components
  bad$payload$panels[[1L]]$chains[[1L]]$y[[1L]] <- 1.1
  expect_error(draw_plot(bad), class = "RoBMA_plot_data_error")
})
