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
  means <- marginal_means(fit, bf = FALSE)
  device <- grDevices::dev.cur()
  panels <- list(
    prepare_plot(fit, "models", "g1"),
    prepare_plot(fit, "diagnostic", "g1", type = "trace", statistic = "inclusion", batch_size = 100L),
    prepare_plot(fit, "posterior", "g1", conditional = TRUE),
    prepare_plot(means, "marginal_means", "g1")
  )
  expect_equal(graphics::plot(fit, "g1", conditional = TRUE, as_data = TRUE), panels[[3L]]$payload)
  expect_equal(graphics::lines(fit, "g1", conditional = TRUE, as_data = TRUE), panels[[3L]]$payload)
  expect_equal(graphics::lines(means, "g1", density_method = "KDE", as_data = TRUE), panels[[4L]]$payload)
  expect_equal(plot_models(fit, "g1", as_data = TRUE), panels[[1L]]$payload)
  expect_identical(grDevices::dev.cur(), device)

  panel <- panels[[1L]]$payload
  expect_identical(colnames(panel$events), colnames(record$events))
  expect_length(panel$labels, 2L)
  specific <- prepare_plot(fit, "models", c("mu_g1[b]", "mu"), labels = c("mu_g1[b]" = "Group B"))
  expect_equal(specific$payload$labels, c("Effect", "Group B"))
  expect_equal(specific$payload$models, panel$models)
  expect_error(prepare_plot(fit, "models", "mu_g1[missing]"), class = "RoBMA_plot_data_error")
  chart <- draw_plot(specific, "ggplot", group_labels = TRUE, model_ticks = FALSE,
                     separator_probability = 0, legend = TRUE, legend_position = "left")
  expect_identical(attr(chart, "n_rows"), 2L)
  expect_equal(length(ggplot2::ggplot_build(chart)$data), 2L)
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
  chain_iter <- as.numeric(stats::ave(seq_along(record$chain), record$chain, FUN = seq_along))
  expect_equal(trace$x, batch_means(chain_iter))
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
  expect_equal(one, prepare_plot(fit, "posterior", "mu_g1[b]", prior = TRUE))
  diagnostic <- prepare_plot(fit, "diagnostic", "g1[b]")
  expect_length(diagnostic$payload$labels, 2L)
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
  expect_invisible(graphics::plot(fit, "g1", prior = TRUE, level = "b", individual = TRUE, col = "blue",
                                  lwd = 2, dots_prior = list(col = "grey55", lty = 2, lwd = 1)))
  expect_invisible(graphics::lines(fit, "g1", level = "b", col = "red", lty = 2, legend = FALSE))
  customised <- draw_plot(one, "ggplot", color = "blue", lty = 3, lwd = 2,
                          dots_prior = list(colour = "red", linetype = 2, linewidth = 1),
                          legend_title = "Level", ylab2 = "Point mass")
  layers <- ggplot2::ggplot_build(customised)$data
  expect_identical(unique(layers[[1L]]$colour), "red")
  expect_equal(unique(layers[[1L]]$linetype), 2)
  expect_identical(unique(layers[[3L]]$colour), "blue")
  expect_equal(unique(layers[[3L]]$linewidth), 2)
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
  expect_s3_class(plot_diagnostic_trace(fit, parameter_scale = "g", plot_type = "ggplot"), "bt_plot_collection")
  expect_s3_class(plot_diagnostic_trace(fit, parameter_scale = "g", individual = FALSE, plot_type = "ggplot"), "ggplot")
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
  expect_equal(prepare_plot(fit, "diagnostic", "tau")$payload$values$y, unname(a$draws[, "tau"]))
  tau <- prepare_plot(fit, "diagnostic", "exp(intercept)")$payload$values
  expected <- a$draws[, "tau"] * exp(-mean(d$x) / stats::sd(d$x) * a$draws[, "log_tau_x"])
  expect_equal(tau$y, unname(expected))
  log_trace <- prepare_plot(fit, "diagnostic", "log_tau_intercept")$payload$values
  expect_equal(log_trace$y, log(tau$y))
  expect_warning(original <- prepare_plot(fit, "posterior", "exp(intercept)", density_method = "qCMDE",
                                          density_control = list(samples = 400L)),
                 class = "RoBMA_density_plot_warning")
  expect_true(all(original$payload$curves$x >= 0))
  expect_identical(original$payload$labels, "exp(intercept)")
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
  expect_length(members$labels, 3L)
  expect_identical(members$labels[1L], "Publication bias")
  expect_setequal(members$bias$category, c("no_bias", "pet_peese"))
  expect_equal(rowSums(members$events[,grepl("^(intercept|bias):", colnames(members$events))]),
               setNames(rep(2L, nrow(members$models)), members$models$id))
  expect_equal(members$models, prepare_plot(fit, "models")$payload$models)
  typed <- prepare_plot(fit, "models", "bias", component_view = "type")
  chart <- draw_plot(typed, "ggplot", col_bias = c(no_bias = "grey90", pet_peese = "orange"))
  expect_setequal(ggplot2::layer_data(chart)$fill, c("grey90", "orange"))
  individual <- prepare_plot(fit, "models", "bias", component_view = "individual",
                             labels = c("bias[PET]" = "PET fitted"))
  expect_true("PET fitted" %in% individual$payload$labels)
  expect_s3_class(draw_plot(individual, "ggplot", col_bias = c(PET = "blue")), "ggplot")
  expect_error(draw_plot(individual, "ggplot", col_bias = c(PETT = "green")), class = "RoBMA_plot_data_error")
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
  overlay <- prepare_plot(fit, "posterior", "omega", prior = TRUE)$payload
  expect_identical(overlay$labels, overlay$prior$labels)
  expect_equal(overlay$prior$spikes$x, 1)
  expect_equal(overlay$prior$spikes$mass, 1)
  expect_equal(overlay$prior$curves$y, rep(1, nrow(overlay$prior$curves)))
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
  trace <- prepare_plot(fit, "diagnostic", "rho", component = "random")$payload$values
  expect_equal(trace$x, which(positive))
  expect_equal(trace$y, unname(unclass(as_draws_matrix(fit))[positive, "rho"]))
})

test_that("declared random-effect aliases preserve gate ownership, spike masses and undefined shares", {
  d <- data.frame(y = c(.2, -.1, .05, .3, -.25, .02), study = rep(1:3, each = 2), obs = 1:6)
  fit <- BMA.mv(yi = y, vi = rep(.04,6), data = d, measure = "SMD",
                random = list(study = ~1 | study, obs = ~1 | obs), prior_heterogeneity = prior("point", list(.2)),
                chains = 2L, sample = 500L, burnin = 100L, adapt = 1000L,
                seed = 41L, convergence_checks = NULL, silent = TRUE)
  a <- .analysis(fit)
  on <- a$events[, a$mv$switches]
  total <- prepare_plot(fit, "posterior", "tau_total")$payload
  expect_equal(sum(total$spikes$mass), mean(rowSums(on) != 1L))
  expect_equal(total, prepare_plot(fit, "posterior", "tau")$payload)
  component <- prepare_plot(fit, "posterior", "study: tau", component = "random")$payload
  expect_equal(component$spikes$x, 0)
  expect_equal(component$spikes$mass, mean(!on[, 1L]))
  expect_null(prepare_plot(fit, "posterior", "tau(study)", conditional = TRUE)$payload$spikes)
  share <- prepare_plot(fit, "posterior", "tau2_prop(study)")$payload
  expect_equal(share$retained, sum(rowSums(on) > 0L))
  expect_equal(sum(share$spikes$mass), sum(rowSums(on) == 1L) / share$retained)
  conditional <- prepare_plot(fit, "posterior", "tau2_prop(study)", conditional = TRUE, prior = TRUE)$payload
  expect_equal(conditional$retained, sum(rowSums(on) == 2L))
  expect_null(conditional$spikes)
  expect_null(conditional$prior$spikes)
  expect_equal(conditional$prior$curves$y, rep(1, nrow(conditional$prior$curves)))
  trace <- prepare_plot(fit, "diagnostic", "study: tau", statistic = "inclusion", batch_size = 100L)
  expect_equal(trace$payload$values$y, colMeans(matrix(on[,1L], nrow = 100L)))
  expect_identical(prepare_plot(fit, "models", "study: tau")$payload$labels, "tau(study)")
})

test_that("publication bias overlays retain prior directions and custom layer styles", {
  y <- c(.3, .15, -.2, .4, .21, -.1)
  common <- list(yi = y, sei = rep(.2, 6), measure = "SMD", effect_direction = "negative",
                 prior_effect = prior("point", list(.1)), prior_heterogeneity = prior("point", list(0)),
                 sample = 25L, chains = 1L, adapt = 0L, burnin = 0L,
                 silent = TRUE, seed = 12L, convergence_checks = NULL)
  pet <- do.call(bPET, c(common, list(prior_bias = prior_PET("point", list(.2)))))
  sel <- do.call(bselmodel, c(common, list(prior_bias = prior_weightfunction(
    "one-sided", .025, wf_fixed(c(1, .4))))))
  panel <- prepare_plot(pet, "pet_peese", prior = TRUE)
  line <- panel$payload$prior$line
  expect_equal(line$low, .1 - line$x * .2)
  expect_equal(line$high, line$low)
  expect_equal(line$y, panel$payload$line$y)
  prior <- list(lty = 2, lwd = 2, col = "red", col.fill = "pink")
  chart <- draw_plot(panel, "ggplot", lwd = 3, lty = 3, col = "blue", dots_prior = prior)
  layers <- ggplot2::ggplot_build(chart)$data
  expect_equal(unique(layers[[2L]]$colour), "red")
  expect_equal(unique(layers[[4L]]$linewidth), 3)
  rug <- list(rug_side = "top", color = "purple", alpha = .5, linewidth = .4)
  chart <- plot_weightfunction(sel, plot_type = "ggplot", prior = TRUE, dots_data = rug)
  layers <- ggplot2::ggplot_build(chart)$data
  expect_identical(unique(layers[[5L]]$colour), "purple")
  expect_equal(unique(layers[[5L]]$linewidth), .4)
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off(), add = TRUE)
  expect_invisible(plot_weightfunction(sel, prior = TRUE, dots_prior = prior, dots_data = rug))
  expect_invisible(plot_pet_peese(pet, prior = TRUE, dots_prior = prior, pch = 21, bg = "grey90"))
})

test_that("a reported multiplicative SD and log-ratio moderator use change of variables", {
  d <- data.frame(y = c(.21,-.19,.25,.06,-.12,.15,.08,-.06,.22), id = rep(1:3, each = 3), x = 1:9)
  fit <- brma.mv(yi = y, vi = rep(.25^2, 9L), data = d, measure = "OR", random = ~1 + x | id,
                 mods = ~ x, prior_heterogeneity = prior("point", list(.3)),
                 chains = 1L, sample = 350L, burnin = 150L, adapt = 1000L,
                 silent = TRUE, seed = 35L, convergence_checks = NULL)
  effect <- prepare_plot(fit, "posterior", "mu_x")$payload$curves
  ratio <- prepare_plot(fit, "posterior", "mu_x", transform = "EXP")$payload$curves
  expect_equal(ratio$x, exp(effect$x))
  expect_equal(ratio$y, effect$y / ratio$x)
  raw <- prepare_plot(fit, "posterior", "tau_mult(x)", prior = TRUE)$payload
  logsd <- prepare_plot(fit, "posterior", "tau_mult(x)", prior = TRUE, transform = "LOG")$payload
  keep <- raw$curves$x > 0
  expect_equal(logsd$curves$x, log(raw$curves$x[keep]))
  expect_equal(logsd$curves$y, raw$curves$y[keep] * raw$curves$x[keep])
  expect_true(all(is.finite(logsd$prior$curves$y)))
  for (standardized in c(TRUE,FALSE)) {
    rho <- prepare_plot(fit, "posterior", "rho(intercept,x)", standardized_coefficients = standardized)
    expect_true(all(abs(rho$payload$curves$x) <= 1))
    expect_equal(rho$payload$retained, 350L)
  }
})

test_that("model displays index the switched components of a declared split", {
  d <- data.frame(y = c(.21,-.19,.25,.06,-.12,.15), group = rep(1:2,each = 3),
                  visit = rep(1:3,2), obs = 1:6)
  gate <- prior("point", list(.5))
  split <- random_variance_allocation("split", terms = c("visit", "obs", "group"), weights = c(1,2,3),
                                      inclusion = list(visit = gate, obs = gate, group = gate))
  fit <- brma.mv(yi = y, V = diag(.25^2, 6), data = d, measure = "SMD",
                random = list(group = ~1 | group, visit = ~1 | visit, obs = ~1 | obs),
                prior_heterogeneity = prior_random(sd = prior("point", list(.3)), allocation = split),
                prior_effect = prior("point", list(.1)), seed = 35L, chains = 2L,
                sample = 250L, burnin = 100L, adapt = 500L, silent = TRUE, convergence_checks = NULL)
  panel <- prepare_plot(fit, "models")$payload
  expect_true(all(c("tau(group)","tau(obs)","tau(visit)") %in% panel$labels))
  expect_false(any(grepl("share[12]", panel$labels)))
  selected <- prepare_plot(fit, "models", "group: tau")$payload
  expect_identical(selected$labels, "tau(group)")
  expect_equal(selected$models, panel$models)
  on <- .analysis(fit)$events[, .analysis(fit)$mv$switches]
  share <- prepare_plot(fit, "posterior", "tau2_prop(group)")$payload
  keep <- rowSums(on) > 0L
  expect_equal(share$retained, sum(keep))
  expect_equal(sum(share$spikes$mass), mean(!on[keep, 1L] | rowSums(on[keep, ]) == 1L))
  nondeg <- on[, 1L] & rowSums(on) >= 2L
  given <- prepare_plot(fit, "posterior", "tau2_prop(group)", conditional = TRUE, prior = TRUE)$payload
  expect_equal(given$retained, sum(nondeg))
  expect_null(given$spikes)
  expect_null(given$prior$spikes)
  expected_prior <- (stats::dbeta(given$prior$curves$x, 3, 1) +
                     stats::dbeta(given$prior$curves$x, 3, 2) +
                     stats::dbeta(given$prior$curves$x, 3, 3)) / 3
  expect_equal(given$prior$curves$y, expected_prior, tolerance = 1e-5)
  target <- hypothesis(fit, "tau2_prop(group) > .3", conditional = TRUE, include_probabilities = TRUE)
  observed <- .random_quantities(.analysis(fit))[nondeg, "tau2_prop(group)"]
  expect_equal(target$posterior_prob_alt, mean(observed > .3))
  expect_equal(target$prior_prob_alt, mean(stats::pbeta(.3, 3, 1:3, lower.tail = FALSE)))
})

test_that("a named scale formula retains its own gate and design on all plot paths", {
  d <- data.frame(y = c(.21,-.19,.25,.06,-.12,.15), x = 1:6,
                  group = rep(1:2, each = 3), obs = 1:6)
  fit <- BMA.mv(yi = y, V = diag(.25^2, 6), data = d, measure = "SMD",
                random = list(group = ~1 | group, obs = ~1 | obs), scale = list(group = ~x, obs = ~1),
                prior_scale = list(group = list(intercept = prior("point", list(.3)),
                                                x = prior("normal", list(0, .1))),
                                   obs = list(intercept = prior("point", list(.2)))),
                seed = 35L, chains = 2L, sample = 250L, burnin = 100L, adapt = 500L,
                silent = TRUE, convergence_checks = NULL)
  a <- .analysis(fit)
  slope <- a$draws[, "log_tau_group_x"] / stats::sd(d$x)
  intercept <- a$draws[, "tau_group"] * exp(-mean(d$x) * slope)
  # a scale predictor has values in the draws with heterogeneity
  on <- a$events[, "tau_group"]
  trace <- prepare_plot(fit, "diagnostic", "group: x")$payload$values
  expect_equal(trace$y, unname(slope[on]))
  expect_equal(trace$x, rep(seq_len(nrow(a$draws) / 2), 2L)[on])
  expect_gt(nrow(prepare_plot(fit, "diagnostic", "group: x", type = "density")$payload$values), 0L)
  acf <- prepare_plot(fit, "diagnostic", "group: x", type = "autocorrelation", lags = 5L)$payload$values
  series <- ifelse(on, slope, NA)[a$chain == 1]
  expect_equal(acf$y[acf$chain == 1], as.numeric(stats::acf(series, lag.max = 5L, plot = FALSE, na.action = stats::na.pass)$acf))
  expect_equal(prepare_plot(fit, "diagnostic", "group: exp(intercept)")$payload$values$y, unname(intercept))
  expect_equal(prepare_plot(fit, "diagnostic", "tau_group")$payload$values$y, unname(a$draws[, "tau_group"]))
  fitted <- prepare_plot(fit, "posterior", "tau_group", prior = TRUE, conditional = TRUE)$payload$prior
  expect_equal(c(fitted$spikes$x, fitted$spikes$mass), c(.3, 1))
  origin <- prepare_plot(fit, "posterior", "group: exp(intercept)", prior = TRUE, conditional = TRUE)$payload$prior
  shift <- .1 * mean(d$x) / stats::sd(d$x)
  expect_equal(origin$spikes$x, .3)
  expect_equal(origin$spikes$mass, .5)
  expect_equal(origin$curves$y, .5 * stats::dlnorm(origin$curves$x, log(.3), shift), tolerance = 1e-5)
  logged <- prepare_plot(fit, "posterior", "log_tau_group_intercept", prior = TRUE)$payload$prior
  expect_equal(logged$spikes$x, log(.3))
  expect_equal(logged$spikes$mass, .5)
  expect_equal(logged$curves$y, .5 * stats::dnorm(logged$curves$x, log(.3), shift), tolerance = 1e-5)
  expect_equal(prepare_plot(fit, "posterior", "log_tau_group_intercept")$payload$retained,
               sum(a$events[, "tau_group"]))
  reported <- prepare_plot(fit, "posterior", "scale:group:x", conditional = TRUE)
  expect_equal(reported$payload$retained, sum(a$events[, "scale:group:x"] & on))
  expect_equal(reported, prepare_plot(fit, "posterior", "log_tau_group_x", conditional = TRUE))
  expect_equal(prepare_plot(fit, "posterior", "tau_total")$payload$total, nrow(a$draws))
  labels <- prepare_plot(fit, "models")$payload$labels
  expect_true(all(c("tau(group)", "tau(obs)") %in% labels))
  panel <- prepare_plot(fit, "regplot", mod = "x", at = c(1,4,6), pi = TRUE, max_samples = Inf)
  at <- panel$payload$pi$xpred[2L]
  sd <- sqrt((intercept * exp(slope * at))^2 + a$draws[, "tau_obs"]^2)
  mu <- a$draws[, "mu_intercept"]
  upper <- panel$payload$pi$upper[2L]
  cdf <- mean(ifelse(sd == 0, mu <= upper, stats::pnorm(upper, mu, sd)))
  expect_gte(cdf, .975 - 1e-5)
  lower <- mean(ifelse(sd == 0, mu < upper, stats::pnorm(upper, mu, sd)))
  expect_lte(lower, .975 + 1e-5)
})

test_that("qualified random slopes keep their own scale and gate in every plot", {
  d <- data.frame(lab = factor(rep(1:3,each = 4)), study = factor(rep(1:6,each = 2)),
                  x = seq(-1,1,length.out = 12), yi = c(.4,.2,.6,.3,-.1,.1,.2,0,.5,.7,.3,.4),
                  sei = seq(.15,.28,length.out = 12))
  V <- diag(d$sei^2)
  for (i in seq(1,11,2)) V[i,i+1] <- V[i+1,i] <- .3 * d$sei[i] * d$sei[i+1]
  fit <- RoBMA.mv(yi = yi, V = V, random = list(~1 + x | lab, ~1 + x | study),
                  data = d, measure = "SMD", prior_bias = prior_none(), prior_bias_null = NULL,
                  chains = 1L, adapt = 1000L, burnin = 100L, sample = 300L, seed = 31L,
                  parallel = FALSE, silent = TRUE, convergence_checks = NULL)
  a <- .analysis(fit)
  for (j in 1:2) {
    owner <- c("lab","study")[j]
    label <- paste0(owner, ": tau(x)")
    active <- a$events[, a$mv$switches[j]]
    split <- a$draws[, "topshare1"]
    if (j == 2L) split <- 1 - split
    local <- 1 - a$draws[, paste0("block", j, "_share1")]
    sd <- a$draws[, "tau"] * active * sqrt(2 * split * local) / stats::sd(d$x)
    trace <- prepare_plot(fit, "diagnostic", label, component = "random")$payload
    expect_equal(trace$values$y, unname(sd), tolerance = 1e-5)
    on <- prepare_plot(fit, "diagnostic", label, statistic = "inclusion", batch_size = 100L)
    expect_equal(on$payload$values$y, colMeans(matrix(active, 100L)))
    data <- prepare_plot(fit, "posterior", label, prior = TRUE)
    expect_identical(data$payload$labels, label)
    expect_equal(data$payload$spikes$mass, mean(!active))
    expect_equal(data$payload$prior$spikes$mass, .5)
    given <- prepare_plot(fit, "posterior", label, conditional = TRUE)$payload
    expect_equal(given$retained, sum(active))
    expect_null(given$spikes)
    expect_s3_class(draw_plot(unserialize(serialize(data, NULL)), "ggplot"), "ggplot")
  }
  expect_error(prepare_plot(fit, "posterior", "missing: tau(x)"), class = "RoBMA_plot_data_error")
})

test_that("a shifted intercept includes the covariance and both variance fractions", {
  d <- data.frame(y = 1:9/10, x = c(0,0,0,0,1,2,2,2,2), id = rep(1:3,each = 3))
  build <- function(law) brma.mv(yi = y, V = diag(.04,9), data = d, measure = "SMD",
    random = ~1 + x | id, prior_heterogeneity = law, only_priors = TRUE)
  curve <- function(fit) prepare_plot(fit, "prior", "tau(intercept)", standardized_coefficients = FALSE,
                                      n_points = 9L, prior_range = c(.04,.58))$payload$curves
  # The design has mean and sample SD one. For uniform correlation
  # and variance share, q = (1 - 2*r*sqrt(u*(1-u)))/2 has arc density.
  density <- function(q) acos(abs(2*q - 1))
  fixed <- curve(build(prior("point", list(.3))))
  expect_lt(max(abs(fixed$y - fixed$x / (2*.3^2) * density(fixed$x^2 / (4*.3^2)))), .005)
  spread <- curve(build(prior("normal", list(0,.3), list(0,Inf))))
  expected <- vapply(spread$x, function(x) stats::integrate(function(q) {
    density(q) * stats::dnorm(x / (2*sqrt(q)), sd = .3) / sqrt(q)
  }, 0, 1, rel.tol = 1e-8)$value, 0)
  expect_lt(max(abs(spread$y - expected)), .005)
  # For independent equal-scale half-normal SDs and zero correlation,
  # the transformed intercept SD is Rayleigh with the original scale.
  iid <- brma.mv(yi = y, V = diag(.04,9), data = d, measure = "SMD", random = ~diag(1 + x | id),
                 prior_heterogeneity = prior_random(sd = prior("normal", list(0,.3), list(0,Inf))),
                 only_priors = TRUE)
  rayleigh <- curve(iid)
  expect_lt(max(abs(rayleigh$y - rayleigh$x/.3^2 * exp(-rayleigh$x^2/(2*.3^2)))), .005)
  fit <- brma.mv(yi = y, V = diag(.04,9), data = d, measure = "SMD", random = ~diag(1 + x | id),
                 prior_heterogeneity = prior_random(sd = prior("normal", list(0,.3), list(0,Inf))),
                 sample = 150L, burnin = 100L, adapt = 500L, chains = 1L, silent = TRUE,
                 seed = 113L, convergence_checks = NULL)
  panel <- prepare_plot(fit, "posterior", "tau(intercept)", prior = TRUE)$payload
  expect_equal(panel$retained, 150L)
  expect_null(panel$spikes)
  expect_lt(max(abs(panel$prior$curves$y - panel$prior$curves$x / .3^2 *
                 exp(-panel$prior$curves$x^2 / (2*.3^2)))), .005)
})

test_that("a partly gated allocation keeps every ungated child in both distributions", {
  d <- data.frame(y = c(.21,-.19,.25,.06,-.12,.15), study = rep(1:3,each = 2L), obs = 1:6)
  point <- function(x) prior("point", list(x))
  for (target in c("study", "obs")) {
    law <- prior_random(allocation = random_variance_allocation(name = "split", terms = c("study","obs"),
      sd = point(.3), inclusion = setNames(list(point(.5)), target), gate_action = "remove"))
    fit <- brma.mv(yi = y, V = diag(.04,6L), data = d, measure = "SMD",
      random = list(study = ~1 | study, obs = ~1 | obs), prior_heterogeneity = law,
      sample = 150L, adapt = 1000L, burnin = 100L, chains = 1L,
      convergence_checks = NULL, seed = 35L, silent = TRUE)
    gate <- .analysis(fit)$events[, "allocationGate1"]
    key <- paste0("tau2_prop(", target, ")")
    share <- prepare_plot(fit, "posterior", key, prior = TRUE)$payload
    expect_equal(share$spikes$mass, mean(!gate))
    expect_equal(share$prior$spikes$x, 0)
    expect_equal(share$prior$spikes$mass, .5)
    active <- prepare_plot(fit, "posterior", key, prior = TRUE, conditional = TRUE)$payload
    expect_equal(active$retained, sum(gate))
    expect_null(active$prior$spikes)
    expect_equal(active$prior$curves$y, rep(1, nrow(active$prior$curves)))
    other <- prepare_plot(fit, "posterior", if (target == "study") "tau(obs)" else "tau(study)",
                          prior = TRUE)$payload
    total <- prepare_plot(fit, "posterior", "tau_total", prior = TRUE)$payload
    expect_null(other$prior$spikes)
    expect_equal(other$prior$curves$y, 2 * other$prior$curves$x / .3^2)
    expect_equal(total$prior$spikes$mass, .5)
    expect_equal(total$spikes$mass, mean(gate))
  }
})

test_that("a qualified coefficient prior retains the declared variance convention", {
  d <- data.frame(y = 1:6/20, x = c(-1,0,1,-1,0,1), study = rep(1:2,each = 3), drug = rep(1:3,2))
  for (scale in c("total_variance","mean_variance")) {
    law <- prior_random(
      root = random_variance_allocation("root", terms = c(study = "study", drug = "drug"),
                                        sd = prior("point", list(.3))),
      split = random_variance_allocation("split", terms = "study", target = "sd_component", scale = scale,
                                         parent = allocation_ref("root", "study")))
    fit <- brma.mv(yi = y, V = diag(.04,6), random = list(~diag(1+x|study), ~1|drug),
                   measure = "SMD", data = d, prior_heterogeneity = law, only_priors = TRUE)
    k <- if (scale == "total_variance") 1 else 2
    multiplier <- prepare_plot(fit, "prior", "study: tau2_mult(x)")$payload$curves
    expect_equal(multiplier$y, rep(1/k, nrow(multiplier)), tolerance = 1e-5)
    expect_equal(range(multiplier$x), c(0, k))
    # Two independent uniform splits have product density -log(u).
    variance <- prepare_plot(fit, "prior", "study: tau2(x)", n_points = 9L,
                             prior_range = c(.01,.08))$payload$curves
    expect_equal(variance$y, -log(variance$x / (.09*k)) / (.09*k), tolerance = 1e-5)
  }
})

test_that("a single random-slope block accepts both summary and qualified labels", {
  d <- data.frame(y = c(.21,-.19,.25,.06,-.12,.15), x = 1:6, study = rep(1:3,each = 2))
  for (explicit in c(TRUE,FALSE)) {
    law <- if (explicit) prior_random(sd = prior("normal",list(0,.3),list(0,Inf))) else prior("point",list(.2))
    fit <- brma.mv(y,diag(.04,6),data = d,random = list(study = ~1+x | study),measure = "SMD",
                    prior_effect = prior("point",list(.1)), prior_heterogeneity = law,
                    scale = if (!explicit) list(study = ~x), chains = 1L, sample = 120L, burnin = 100L,
                    adapt = 500L, seed = 35L, silent = TRUE, convergence_checks = NULL)
    for (field in c("tau(x)", "tau(intercept)")) {
      unqualified <- prepare_plot(fit, "posterior", field, component = "random",
                                  standardized_coefficients = TRUE)$payload
      qualified <- prepare_plot(fit, "posterior", paste0("study: ", field), component = "random",
                                standardized_coefficients = TRUE)$payload
      expect_equal(qualified, unqualified)
      expect_equal(qualified$retained, 120L)
      expect_true(all(qualified$curves$x >= 0))
    }
  }
})

test_that("coefficient multipliers remain defined when the SD gate is closed", {
  d <- data.frame(y = rep(c(.1,-.12,.11,-.1), each = 3L), x = rep(-1:1,4L),
                  study = rep(1:4,each = 3L), obs = 1:12)
  fit <- BMA.mv(y, diag(.1^2,12), data = d, measure = "SMD",
                random = list(study = ~1 + x | study, obs = ~1 | obs),
                prior_heterogeneity = prior("point", list(.3)),
                sample = 700L, adapt = 500L, burnin = 100L, chains = 1L,
                convergence_checks = NULL, seed = 35L, silent = TRUE)
  a <- .analysis(fit)
  active <- a$events[, a$mv$switches[["study"]]]
  expect_true(any(active) && !all(active))
  for (field in c("tau_mult(x)","tau2_mult(x)")) {
    name <- paste0("study: ", field)
    panel <- prepare_plot(fit, "posterior", name, standardized_coefficients = TRUE,
                          conditional = FALSE, prior = TRUE)$payload
    expect_equal(panel$retained, nrow(a$draws))
    expect_false(panel$conditional)
    expect_null(panel$spikes)
    given <- prepare_plot(fit, "posterior", name, conditional = TRUE)$payload
    expect_equal(given$retained, sum(active))
    expected <- 2*(1-a$draws[, "block1_share1"])
    if (field == "tau_mult(x)") expected <- sqrt(expected)
    trace <- prepare_plot(fit, "diagnostic", name)$payload$values
    expect_equal(trace$y, unname(expected))
  }
  fraction <- prepare_plot(fit, "posterior", "study: tau2_prop(x)")$payload
  expect_equal(fraction$retained, sum(active))
})
