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
  component <- prepare_plot(fit, "diagnostic", "g1", statistic = "component", batch_size = 100L)
  expect_equal(component$payload$values, trace)
  switching <- prepare_plot(fit, "diagnostic", "g1", statistic = "switching", batch_size = 100L)
  changes <- apply(matrix(active, 100L), 2L, function(v) mean(diff(v) != 0))
  expect_equal(switching$payload$values$y, changes)
  expect_error(prepare_plot(fit, "diagnostic", "g1", statistic = "switching", batch_size = 1L),
               class = "RoBMA_plot_data_error")
  expect_equal(panels[[3L]]$payload$retained, sum(active))
  expect_null(panels[[3L]]$payload$spikes)
  both_off <- !active & !record$events[, "intercept"]
  expect_equal(panels[[4L]]$payload$spikes$mass, rep(mean(both_off), 2L))

  expect_error(prepare_plot(fit, "models", unknown = TRUE), class = "RoBMA_unsupported_plot")
  overlay <- prepare_plot(fit, "posterior", "g1", prior = TRUE)
  expect_true(nrow(overlay$payload$prior$curves) > 0L)
  expect_identical(overlay$payload$ratio, overlay$payload$prior$ratio)
  separate <- prepare_plot(fit, "posterior", "g1", prior = TRUE, level = c("b", "a"), individual = TRUE)
  figures <- draw_plot(unserialize(serialize(separate, NULL)), "ggplot")
  expect_named(figures, c("b","a"))
  expect_true(all(vapply(figures, inherits, logical(1), what = "ggplot")))
  one <- prepare_plot(fit, "posterior", "g1", level = "b", prior = TRUE)
  expect_length(unique(one$payload$curves$group), 1L)
  expect_identical(one$payload$prior$labels, one$payload$labels)
  expect_error(prepare_plot(fit, "posterior", "g1", level = "c"), class = "RoBMA_plot_data_error")
  axes <- draw_plot(one, "ggplot", ylim = c(0, 7), ylim2 = c(0, 1))
  scatter <- ggplot2::ggplot_build(axes)$data
  spikes <- Filter(function(layer) "yend" %in% names(layer), scatter)
  expect_equal(spikes[[length(spikes)]]$yend, one$payload$spikes$mass * 7)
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
  expect_invisible(draw_plot(one, ylim = c(0, 7), ylim2 = c(0, 1)))
  expect_invisible(draw_plot(one, add = TRUE, ylim = c(0, 7), ylim2 = c(0, 1)))
  expect_error(draw_plot(one, add = TRUE), class = "RoBMA_plot_data_error")
  layers <- draw_plot(unserialize(serialize(one, NULL)), "ggplot", add = TRUE,
                      col = "blue", ylim = c(0, 7), ylim2 = c(0, 1))
  expect_length(ggplot2::ggplot_build(axes + layers)$data, 2L * length(scatter))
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
  slopes <- prepare_plot(fit, "posterior", "scale:x", transform = "EXP")$payload
  log_slopes <- prepare_plot(fit, "posterior", "scale:x")$payload
  expect_equal(slopes$curves$x, exp(log_slopes$curves$x))
  expect_equal(slopes$curves$y, log_slopes$curves$y / slopes$curves$x)
  expect_equal(slopes$spikes$x, 1)
  expect_error(prepare_plot(fit, "models", "x"), class = "RoBMA_plot_data_error")
  model_data <- prepare_plot(fit, "models", component = "scale",
                             predictor_view = c(log_tau_g = "terms"))$payload
  expect_setequal(model_data$cells$term, c("tau", "scale:g", "scale:x"))
  expect_length(model_data$labels, 3L)
  tau <- prepare_plot(fit, "diagnostic", "tau")$payload$values
  expected <- a$draws[, "tau"] * exp(-mean(d$x) / stats::sd(d$x) * a$draws[, "log_tau_x"])
  expect_equal(tau$y, unname(expected))
  expect_error(prepare_plot(fit, "posterior", "tau", density_method = "qCMDE"),
               class = "RoBMA_unavailable")
  expect_equal(prepare_plot(fit, "models")$payload$models,
               prepare_plot(fit, "models", parameter = "scale:g")$payload$models)
})

test_that("a reported density transforms with its Jacobian and its atomic mass", {
  fit <- RoBMA(yi = c(.12, -.18, .2, .4, -.1, .2, .1, .15), sei = rep(c(.1, .2), 4L),
               measure = "SMD", model_type = "PP", chains = 2L, sample = 300L, seed = 47L,
               adapt = 500L, burnin = 250L, silent = TRUE, convergence_checks = NULL)
  a <- .analysis(fit)
  original <- prepare_plot(fit, "posterior", "mu", prior = TRUE)$payload
  converted <- prepare_plot(fit, "posterior", "mu", prior = TRUE,
                            output_measure = "OR", transform = "EXP")$payload
  k <- pi / sqrt(3)
  for (i in 1:2) {
    before <- if (i == 1L) original else original$prior
    after <- if (i == 1L) converted else converted$prior
    expect_equal(after$curves$x, exp(k * before$curves$x))
    expect_equal(after$curves$y, before$curves$y / (k * after$curves$x))
    expect_equal(after$spikes$x, 1)
    expect_equal(after$spikes$mass, before$spikes$mass)
  }
  expect_equal(converted$ratio, converted$prior$ratio)
  members <- prepare_plot(fit, "models", c("effect", "bias"),
                          component_view = c(effect = "individual", bias = "type"))$payload
  expect_length(members$labels, 4L)
  expect_equal(rowSums(members$events[,grepl("^(intercept|bias):", colnames(members$events))]),
               setNames(rep(2L, nrow(members$models)), members$models$id))
  expect_equal(members$models, prepare_plot(fit, "models")$payload$models)
  traces <- prepare_plot(fit, "diagnostic", "bias", statistic = "component", batch_size = 100L)
  z <- traces$payload$values
  expect_length(unique(z$group), 2L * length(a$bias$kind))
  expect_equal(as.numeric(tapply(z$y, z$x, sum)), rep(2, 3L))
  state <- a$draws[, "bias_indicator"]
  for (term in c("PET","PEESE")) {
    included <- a$bias$kind[state] == term
    density <- prepare_plot(fit, "posterior", term, prior = TRUE)$payload
    expect_equal(density$spikes$mass, mean(!included))
    expect_equal(density$spikes$x, 0)
    conditional <- prepare_plot(fit, "posterior", term, conditional = TRUE)$payload
    expect_equal(conditional$retained, sum(included))
    expect_null(conditional$spikes)
    expect_true(all(conditional$curves$x >= 0))
    traced <- prepare_plot(fit, "diagnostic", term, component = "bias")
    expect_equal(traced$payload$values$y, unname(a$draws[, term]))
  }
  rate <- prepare_plot(fit, "diagnostic", "bias", statistic = "switching", batch_size = 100L)
  expect_equal(rate$payload$values$y, apply(matrix(state, 100L), 2L, function(v) mean(diff(v) != 0)))
})

test_that("a selection diagnostic uses the fitted scale and declared fixed coordinates", {
  fit <- bselmodel(yi = c(.12, -.18, .2, .4, -.1, .2, .1, .15), sei = rep(c(.1, .2), 4L),
                   measure = "SMD", prior_bias = prior_weightfunction("two-sided", .05),
                   chains = 2L, sample = 300L, seed = 43L, adapt = 500L, burnin = 250L,
                   silent = TRUE, convergence_checks = NULL)
  a <- .analysis(fit)
  trace <- prepare_plot(fit, "diagnostic", "weightfunction")
  expect_equal(trace$payload$values$y, as.numeric(a$draws[, c("omega[1]", "omega[2]")]))
  density <- prepare_plot(fit, "diagnostic", "omega", type = "density")
  expect_length(density$payload$labels, 2L)
  result <- prepare_plot(fit, "posterior", "omega")$payload
  expect_equal(result$spikes$x, 1)
  expect_equal(result$spikes$mass, 1)
  expect_equal(result$spikes$group, "omega[0,0.05]")
  expect_true(all(result$curves$x >= 0 & result$curves$x <= 1))
})

test_that("model direction refers to the fitted intercept before back transformation", {
  d <- data.frame(y = c(.21,-.19,.25,.06,-.12,.15,.08,-.06,.22), se = .25, x = 1:9)
  fit <- BMA(yi = y, sei = se, data = d, measure = "SMD", mods = ~ x,
             prior_effect = prior("point", list(.1)), prior_effect_null = NULL,
             prior_mods = prior("point", list(.25)), prior_mods_null = list(x = NULL),
             prior_heterogeneity = prior("point", list(.3)), prior_heterogeneity_null = NULL,
             chains = 1L, sample = 300L, burnin = 100L, adapt = 500L, silent = TRUE,
             seed = 35L, convergence_checks = NULL)
  expect_lt(.1 - mean(d$x) / stats::sd(d$x) * .25, 0)
  cells <- prepare_plot(fit, "models")$payload$cells
  expect_identical(cells$state[cells$term == "intercept"], "positive")
})

test_that("a correlation density excludes states where its SD is zero", {
  d <- data.frame(y = c(.21,-.19,.25,.06,-.12,.15,.08,-.06,.22), se = .25,
                  g = ordered(rep(letters[1:3], 3)), id = rep(1:3, each = 3))
  fit <- BMA.mv(yi = y, V = diag(d$se^2), data = d, measure = "SMD", random = ~cs(g | id),
                prior_heterogeneity = prior("point", list(.3)),
                chains = 1L, sample = 300L, burnin = 100L, adapt = 500L, silent = TRUE,
                seed = 35L, convergence_checks = NULL)
  positive <- .analysis(fit)$events[, "tau"]
  expect_true(any(positive) && !all(positive))
  panel <- prepare_plot(fit, "posterior", "rho", component = "random")$payload
  expect_true(panel$conditional)
  expect_equal(panel$retained, sum(positive))
  expect_null(panel$spikes)
  expect_error(prepare_plot(fit, "diagnostic", "rho", component = "random"),
               class = "RoBMA_unavailable")
})
