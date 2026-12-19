test_that("prior printing uses colons, readable decimal rounding, and consistent factor cell labels", {
  expect_identical(.law_label(prior("normal", list(0, 25.814)), digits = 2L), "Normal(0, 25.81)")
  expect_identical(.law_label(prior("normal", list(0, 12.904), list(0, Inf)), digits = 2L), "Normal(0, 12.9)[0, Inf]")
  expect_identical(.law_label(prior("invgamma", list(1.509, 0.231)), digits = 2L), "InvGamma(1.51, 0.23)")
  expect_identical(.law_label(prior("invgamma", list(1.5, 0.2), list(0.1, 2)), digits = 2L), "InvGamma(1.5, 0.2)[0.1, 2]")
  expect_identical(.law_label(prior("t", list(0, 0.324, 3)), digits = 2L), "Student-t(0, 0.32, 3)")
  expect_identical(.law_label(prior("beta", list(1, 1)), digits = 2L), "Beta(1, 1)")
  expect_identical(.law_label(prior("normal", list(0, 0.00251)), digits = 2L), "Normal(0, 0.0025)")

  d <- data.frame(
    y = c(-0.2, 0.1, 0.4, -0.1, 0.3, 0.2, 0.0, 0.5, -0.3),
    se = rep(c(0.15, 0.2, 0.25), 3L),
    g = factor(rep(c("Direct", "No", "Some"), 3L)),
    x = seq(10, 50, length.out = 9L)
  )
  spec <- brma(
    yi = y, sei = se, data = d, measure = "SMD", mods = ~ g + x,
    prior_effect = prior("normal", list(0, 25.81)),
    prior_heterogeneity = prior("normal", list(0, 12.9), list(0, Inf)),
    prior_mods = list(
      g = prior_factor("normal", list(0, 5), contrast = "meandif"),
      x = prior("normal", list(0, 1))
    ),
    only_priors = TRUE, silent = TRUE
  )
  out_mu <- capture.output(print_prior(spec, "mu"))
  expect_true(any(grepl("^intercept: Normal\\(0, 25\\.81\\)$", out_mu)))
  spec_nomod <- brma(
    yi = y, sei = se, data = d, measure = "SMD",
    prior_effect = prior("normal", list(0, 25.81)),
    only_priors = TRUE, silent = TRUE
  )
  out_mu0 <- capture.output(print_prior(spec_nomod, "mu"))
  expect_true(any(grepl("^mu: Normal\\(0, 25\\.81\\)$", out_mu0)))
  out_tau <- capture.output(print_prior(spec, "tau"))
  expect_true(any(grepl("^tau: Normal\\(0, 12\\.9\\)\\[0, Inf\\]$", out_tau)))
  out_g <- capture.output(print_prior(spec, "g"))
  expect_length(out_g, 3L)
  expect_false(any(grepl("mean difference contrast", out_g, fixed = TRUE)))
  expect_true(all(grepl("^g\\[dif: (Direct|No|Some)\\]: Normal\\(0, 5\\)$", out_g)))
  expect_identical(.prior_label(prior_PET("cauchy", list(0, 1))), "PET: Cauchy(0, 1)[0, Inf]")
})

test_that("truncated priors and posteriors drop to zero at finite bounds without mutating payload y", {
  p_untrunc <- prepare_plot(prior("normal", list(0, 1)), "prior")
  p_trunc <- prepare_plot(prior("normal", list(0, 0.5), list(0, Inf)), "prior")
  p_cauchy <- prepare_plot(prior("cauchy", list(0, 1), list(0, Inf)), "prior")

  expect_true(all(p_trunc$payload$curves$y > 0))
  expect_equal(p_trunc$payload$bounds$lower, 0)
  expect_equal(p_trunc$payload$bounds$upper, Inf)
  expect_gte(sum(p_cauchy$payload$curves$x >= 0 & p_cauchy$payload$curves$x <= 4), 50L)

  gg_trunc <- ggplot2::ggplot_build(draw_plot(p_trunc, "ggplot"))$data[[1L]]
  expect_equal(gg_trunc$x[1L], 0)
  expect_equal(gg_trunc$y[1L], 0)
  expect_gt(gg_trunc$y[2L], 1)

  gg_untrunc <- ggplot2::ggplot_build(draw_plot(p_untrunc, "ggplot"))$data[[1L]]
  expect_gt(gg_untrunc$y[1L], 0)

  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off(), add = TRUE)
  expect_invisible(draw_plot(p_trunc, "base"))
  expect_invisible(draw_plot(p_cauchy, "base", xlim = c(0, 4)))
})

test_that("omega multi-bin plots, PET-PEESE ylim, traceplots, and formatted tables render cleanly", {
  d <- data.frame(
    y = c(0.12, -0.18, 0.25, 0.42, -0.08, 0.22, 0.14, 0.31),
    se = c(0.10, 0.18, 0.14, 0.22, 0.16, 0.12, 0.20, 0.15),
    g = factor(rep(c("alpha", "beta"), 4L)),
    x = c(10, 15, 20, 25, 30, 35, 40, 45)
  )
  fit_sel <- bselmodel(
    yi = y, sei = se, data = d, measure = "SMD",
    prior_bias = prior_weightfunction("one-sided", 0.025),
    chains = 2L, sample = 250L, adapt = 400L, burnin = 150L,
    seed = 71L, silent = TRUE, convergence_checks = NULL
  )
  omega_gg <- plot(fit_sel, "omega", prior = TRUE, plot_type = "ggplot")
  expect_true(is.list(omega_gg))
  expect_length(omega_gg, 2L)
  expect_s3_class(omega_gg[[1L]], "ggplot")
  expect_s3_class(omega_gg[[2L]], "ggplot")
  expect_identical(omega_gg[[1L]]$labels$y, "Probability")
  expect_identical(omega_gg[[2L]]$labels$y, "Density")
  bin2_layers <- ggplot2::ggplot_build(omega_gg[[2L]])$data
  post_bin2 <- bin2_layers[[length(bin2_layers)]]
  expect_equal(post_bin2$y[nrow(post_bin2)], 0)

  fit_pet <- bPET(
    yi = y, sei = se, data = d, measure = "SMD",
    prior_bias = prior_PET("cauchy", list(0, 1)),
    chains = 2L, sample = 250L, adapt = 400L, burnin = 150L,
    seed = 72L, silent = TRUE, convergence_checks = NULL
  )
  pet_gg <- plot_pet_peese(fit_pet, prior = TRUE, plot_type = "ggplot")
  expect_s3_class(pet_gg, "ggplot")
  expect_lt(diff(pet_gg$coordinates$limits$y), 10)

  trace_gg <- plot_diagnostic_trace(fit_pet, "mu", plot_type = "ggplot")
  expect_identical(trace_gg$labels$y, "mu")
  expect_identical(trace_gg$theme$legend.position, "none")
  expect_true(nzchar(trace_gg$labels$title))

  fit_mod <- brma(
    yi = y, sei = se, data = d, measure = "SMD", mods = ~ g + x,
    chains = 2L, sample = 500L, adapt = 400L, burnin = 200L,
    seed = 73L, silent = TRUE, convergence_checks = NULL
  )
  mm <- marginal_means(fit_mod, bf = FALSE)
  expect_true(all(c("x[-1SD]", "x[0SD]", "x[1SD]") %in% summary(mm)$parameter))
  mm_gg <- plot(mm, "g", plot_type = "ggplot")
  expect_identical(mm_gg$labels$x, "Effect Size")
  sc <- mm_gg$scales$get_scales("colour")
  expect_identical(sc$name, "g")
  expect_identical(unname(sc$labels), c("alpha", "beta"))

  hyp <- suppressWarnings(hypothesis(fit_mod, "mu = 0"))
  hyp_txt <- capture.output(print(hyp))
  expect_true(any(grepl("Alternative:", hyp_txt, fixed = TRUE)))
  expect_true(any(grepl("Null:", hyp_txt, fixed = TRUE)))
  expect_false(any(grepl("density_diagnostics", hyp_txt, fixed = TRUE)))

  interp_txt <- capture.output(print(interpret(fit_mod)))
  expect_true(any(grepl(": ", interp_txt, fixed = TRUE)))

  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off(), add = TRUE)
  expect_invisible(plot(fit_sel, "omega", prior = TRUE))
  expect_invisible(plot_pet_peese(fit_pet, prior = TRUE))
  expect_invisible(plot_diagnostic_trace(fit_pet, "mu"))
  expect_invisible(plot(mm, "g"))
})

test_that("Astra review regressions stay fixed across print methods, zplot vector fills, pure spikes, transforms, and overlays", {
  d <- data.frame(
    y = c(0.12, -0.18, 0.25, 0.42, -0.08, 0.22, 0.14, 0.31),
    se = c(0.10, 0.18, 0.14, 0.22, 0.16, 0.12, 0.20, 0.15),
    g = factor(rep(c("alpha", "beta"), 4L)),
    x = c(10, 15, 20, 25, 30, 35, 40, 45)
  )
  fit_single <- brma(
    yi = y, sei = se, data = d, measure = "SMD", mods = ~ g + x,
    chains = 2L, sample = 400L, adapt = 400L, burnin = 150L,
    seed = 81L, silent = TRUE, convergence_checks = NULL
  )
  fit_bma <- BMA(
    yi = y, sei = se, data = d, measure = "SMD",
    chains = 2L, sample = 400L, adapt = 400L, burnin = 150L,
    seed = 82L, silent = TRUE, convergence_checks = NULL
  )

  # 1. Optional hypothesis columns & print dots forwarding
  h <- suppressWarnings(hypothesis(
    fit_single, c("mu = 0", "mu > 0"), density_method = "KDE",
    include_densities = TRUE, include_probabilities = TRUE, include_method = TRUE
  ))
  h_txt <- capture.output(print(h, row.names = TRUE, quote = TRUE))
  expect_true(any(grepl("posterior_density", h_txt, fixed = TRUE)))
  expect_true(any(grepl("posterior_prob_alt", h_txt, fixed = TRUE)))
  expect_true(any(grepl("method", h_txt, fixed = TRUE)))

  # 2. Single-model vs model-averaged marginal_means heading, NA rowname safety, and print dots forwarding
  mm_single <- suppressWarnings(marginal_means(fit_single, density_method = "KDE"))
  sm_single <- summary(mm_single)
  sm_txt <- capture.output(print(sm_single, row.names = FALSE, quote = FALSE))
  expect_true(any(grepl("^Marginal Means:$", sm_txt)))
  expect_false(any(grepl("Model-Averaged Marginal Means:", sm_txt, fixed = TRUE)))
  expect_no_error(capture.output(print(sm_single[c(1L, 999L), ])))
  expect_no_error(capture.output(print(summary(pooled_effect(fit_bma)), quote = FALSE)))
  expect_no_error(capture.output(print(summary_heterogeneity(fit_bma), row.names = FALSE)))

  # 3. Vector per-bar fill + alpha in zplot histogram (base & ggplot)
  z <- as_zplot(fit_bma)
  expect_no_error(capture.output(print(summary(z), row.names = FALSE)))
  bars <- hist(z, as_data = TRUE)
  cols <- ifelse(abs(bars$x) < 1.96, "gray", "red")
  p_hist <- prepare_plot(z, "hist", dots_hist = list(fill = cols, alpha = 0.5))
  expect_s3_class(draw_plot(p_hist, "ggplot"), "ggplot")

  # 4. Transformed prior bounds & xlab + n_points cap on heavy-tailed priors
  p_tanh <- prepare_plot(prior("normal", list(0, 0.5), list(0, Inf)), "prior", transformation = "tanh")
  expect_equal(p_tanh$payload$bounds$lower, 0)
  expect_equal(p_tanh$payload$bounds$upper, 1)
  expect_false(grepl("Normal", draw_plot(p_tanh, "ggplot")$labels$x, fixed = TRUE))
  p_c100 <- prepare_plot(prior("cauchy", list(0, 1), list(0, Inf)), "prior", n_points = 100L)
  expect_lte(nrow(p_c100$payload$curves), 100L)

  # 5. Pure-spike subset from mixed panel resets y to mass on [0, 1]
  mixed_panel <- prepare_plot(fit_bma, "posterior", "mu")
  pure_sub <- mixed_panel
  pure_sub$payload$curves <- NULL
  pure_sub$payload$bounds <- NULL
  pure_sub$payload$ratio <- 2.5
  pure_sub$payload$spikes$mass <- 1
  pure_sub$payload$spikes$y <- 2.5
  gg_spike <- ggplot2::ggplot_build(draw_plot(pure_sub, "ggplot"))$data[[1L]]
  expect_equal(gg_spike$yend, 1)

  # 6. Traceplot title matches original-unit slope prior
  tr_x <- prepare_plot(fit_single, "diagnostic", "x")
  expect_true(grepl("\\* Normal", tr_x$payload$main_default))

  # 7. Per-device state & par(yaxs = "i") live overlay
  grDevices::pdf(NULL)
  dev1 <- grDevices::dev.cur()
  on.exit(while (grDevices::dev.cur() > 1L) grDevices::dev.off(), add = TRUE)
  expect_invisible(draw_plot(p_hist, "base"))
  graphics::par(yaxs = "i")
  plot(fit_bma, "mu")
  expect_invisible(graphics::lines(fit_bma, "mu"))
  grDevices::pdf(NULL)
  plot(fit_bma, "tau")
  grDevices::dev.off()
  grDevices::dev.set(dev1)
  expect_invisible(graphics::lines(fit_bma, "mu"))
})

