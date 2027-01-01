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
      g = prior_factor("mnormal", list(0, 5), contrast = "meandif"),
      x = prior("normal", list(0, 1))
    ),
    only_priors = TRUE, silent = TRUE
  )
  out_mu <- capture.output(print_prior(spec, "mu"))
  expect_true(any(grepl("^mu: Normal\\(0, 25\\.81\\)$", out_mu)))
  expect_true(any(grepl("^intercept: Normal\\(0, 25\\.81\\)$", capture.output(print_prior(spec, "intercept")))))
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
  mm_single <- suppressWarnings(marginal_means(fit_single, hypothesis_control = list(density_method = "KDE")))
  sm_single <- summary(mm_single)
  sm_txt <- capture.output(print(sm_single, row.names = FALSE, quote = FALSE))
  expect_true(any(grepl("^Marginal Means$", sm_txt)))
  expect_false(any(grepl("Model-Averaged Marginal Means", sm_txt, fixed = TRUE)))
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

  # 6. Traceplot title uses coefficient name (not prior distribution formula)
  tr_x <- prepare_plot(fit_single, "diagnostic", "x")
  expect_identical(tr_x$payload$main_default, "x")
  expect_equal(min(tr_x$payload$values$x), 1)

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

test_that("Astra Round-2 regressions stay fixed across BFs, selectors, uniform/exp priors, omega/pure-spike overlays, weights, and rho", {
  d <- data.frame(
    y = c(0.12, -0.18, 0.25, 0.42, -0.08, 0.22, 0.14, 0.31),
    se = c(0.10, 0.18, 0.14, 0.22, 0.16, 0.12, 0.20, 0.15),
    g = factor(rep(c("alpha", "beta"), 4L)),
    h = factor(rep(c("a", "b"), each = 4L)),
    x = c(10, 15, 20, 25, 30, 35, 40, 45)
  )
  fit_bma <- BMA(
    yi = y, sei = se, data = d, measure = "SMD",
    chains = 2L, sample = 300L, adapt = 400L, burnin = 150L,
    seed = 91L, silent = TRUE, convergence_checks = NULL
  )
  fit_mod <- brma(
    yi = y, sei = se, data = d, measure = "SMD", mods = ~ g + x,
    chains = 2L, sample = 300L, adapt = 400L, burnin = 150L,
    seed = 92L, silent = TRUE, convergence_checks = NULL
  )

  # P2-1: Model-averaged marginal means print point-null BF10/BF01/log(BF*), not Inclusion BF
  mm_bma <- suppressWarnings(marginal_means(fit_bma, hypothesis_control = list(hypothesis = ". = 0.2", density_method = "KDE")))
  mm_txt <- capture.output(print(summary(mm_bma)))
  expect_true(any(grepl("^Model-Averaged Marginal Means$", mm_txt)))
  expect_true(any(grepl("\\bBF10\\b", mm_txt)))
  expect_false(any(grepl("Inclusion BF", mm_txt, fixed = TRUE)))
  mm_txt_01 <- capture.output(print(summary(mm_bma, BF01 = TRUE, logBF = TRUE)))
  expect_true(any(grepl("log\\(BF01\\)", mm_txt_01)))
  expect_false(any(grepl("Exclusion BF", mm_txt_01, fixed = TRUE)))

  # P2-2: Hypothesis column-only subsets preserve oriented BF columns in all 4 orientations
  for (cfg in list(
    list(BF01 = FALSE, logBF = FALSE, col = "BF10", hdr = "BF10"),
    list(BF01 = TRUE,  logBF = FALSE, col = "BF01", hdr = "BF01"),
    list(BF01 = FALSE, logBF = TRUE,  col = "logBF10", hdr = "log(BF10)"),
    list(BF01 = TRUE,  logBF = TRUE,  col = "logBF01", hdr = "log(BF01)")
  )) {
    hq <- hypothesis(fit_mod, "mu > 0", BF01 = cfg$BF01, logBF = cfg$logBF)
    sub_txt <- capture.output(print(hq[cfg$col]))
    expect_false(any(grepl("0 columns", sub_txt, fixed = TRUE)))
    expect_true(any(grepl(cfg$hdr, sub_txt, fixed = TRUE)))
    alt_txt <- capture.output(print(hq[c("Alternative", cfg$col)]))
    expect_true(any(grepl("Alternative:", alt_txt, fixed = TRUE)))
    expect_true(any(grepl(cfg$hdr, alt_txt, fixed = TRUE)))
  }

  # P2-3: Numeric marginal-level selectors remain accepted aliases alongside -1SD/0SD/1SD
  mm_num <- marginal_means(fit_mod, parameter = "x", levels = "27.5", bf = FALSE)
  expect_identical(summary(mm_num)$parameter, "x[0SD]")
  h_num <- suppressWarnings(hypothesis(mm_num, "x[27.5] = 0"))
  h_sd <- suppressWarnings(hypothesis(mm_num, "x[0SD] = 0"))
  expect_equal(h_num$BF, h_sd$BF, tolerance = 1e-12)
  expect_error(marginal_means(fit_mod, parameter = "x", levels = c("27.5", "0SD"), bf = FALSE),
               class = "RoBMA_input_error")

  # P2-4: Truncated uniform priors (and untruncated exponential priors) print exact bounds
  u_trunc <- prior("uniform", list(0, 10), list(2, 3))
  expect_output(print_prior(u_trunc), "Uniform\\(0, 10\\)\\[2, 3\\]")
  u_disp <- prepare_plot(u_trunc, "prior")$payload$display
  expect_true(isTRUE(u_disp$truncated))
  expect_identical(c(u_disp$lower, u_disp$upper), c("2", "3"))
  expect_true(grepl('"2".*"3"', paste(deparse(plot_prior(u_trunc, plot_type = "ggplot")$labels$x), collapse = " ")))
  u_full <- prior("uniform", list(0, 10))
  expect_false(grepl("\\[", paste(capture.output(print_prior(u_full)), collapse = " ")))
  expect_false(isTRUE(prepare_plot(u_full, "prior")$payload$display$truncated))
  e_full <- prior("exp", list(2))
  expect_output(print_prior(e_full), "Exponential\\(2\\)")
  expect_false(grepl("\\[", paste(capture.output(print_prior(e_full)), collapse = " ")))
  expect_identical(prepare_plot(e_full, "prior")$payload$display$family, "Exponential")
  expect_false(isTRUE(prepare_plot(e_full, "prior")$payload$display$truncated))

  # P2-5: Pure-spike overlays of a fixed coefficient match unit probability scale in both base and ggplot
  fit_int <- brma(
    yi = y, sei = se, data = d, measure = "SMD", mods = ~ g * h,
    prior_mods = list(g = prior_factor("mnormal", list(0, 0.5), contrast = "orthonormal"),
                      h = prior_factor("normal", list(0, 0.5), contrast = "treatment"),
                      "g:h" = prior("point", list(0))),
    chains = 1L, sample = 200L, adapt = 300L, burnin = 100L,
    seed = 93L, silent = TRUE, convergence_checks = NULL
  )
  g_cell <- plot(fit_int, "g:h", level = "alpha,b", plot_type = "ggplot")
  e_post <- lines(fit_int, "g:h", level = "alpha,b", plot_type = "ggplot")
  e_prior <- lines(fit_int, "g:h", level = "alpha,b", prior = TRUE, plot_type = "ggplot")
  b_all <- ggplot2::ggplot_build(g_cell + e_post + e_prior)$data
  expect_equal(b_all[[1L]]$yend, 1)
  expect_equal(b_all[[2L]]$yend, 1)
  expect_equal(b_all[[3L]]$yend, 1)
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off(), add = TRUE)
  expect_invisible(plot(fit_int, "g:h", level = "alpha,b"))
  expect_invisible(graphics::lines(fit_int, "g:h", level = "alpha,b"))
  expect_invisible(graphics::lines(fit_int, "g:h", level = "alpha,b", prior = TRUE))

  # P2-6 & P2-7: Omega bin selection, multi-bin overlay error, and explicit dual-axis limits on pure-spike bin
  fit_sel <- bselmodel(
    yi = y, sei = se, data = d, measure = "SMD",
    prior_bias = prior_weightfunction("one-sided", c(0.025, 0.05)),
    chains = 2L, sample = 200L, adapt = 300L, burnin = 100L,
    seed = 94L, silent = TRUE, convergence_checks = NULL
  )
  p_om <- prepare_plot(fit_sel, "posterior", "omega")
  g_om <- draw_plot(p_om, "ggplot", ylim = c(0, 4), ylim2 = c(0, 1))
  expect_identical(g_om[[1L]]$labels$y, "Probability")
  expect_equal(g_om[[1L]]$coordinates$limits$y, c(0, 1))
  expect_equal(ggplot2::ggplot_build(g_om[[1L]])$data[[1L]]$yend, 1)
  expect_error(lines(fit_sel, "omega", prior = TRUE, plot_type = "ggplot"), class = "RoBMA_plot_data_error")
  g_bin3 <- plot(fit_sel, "omega", level = "omega[0.05,1]", plot_type = "ggplot")
  e_bin3 <- lines(fit_sel, "omega", level = "0.05,1", prior = TRUE, plot_type = "ggplot")
  expect_s3_class(g_bin3, "ggplot")
  expect_identical(g_bin3$labels$x, "omega[0.05,1]")
  expect_identical(unique(ggplot2::ggplot_build(g_bin3 + e_bin3)$data[[2L]]$group), 1L)
  g_bin1 <- plot(fit_sel, "omega[0,0.025]", plot_type = "ggplot")
  e_bin1 <- lines(fit_sel, "omega[0,0.025]", prior = TRUE, plot_type = "ggplot")
  b_bin1 <- ggplot2::ggplot_build(g_bin1 + e_bin1)$data
  expect_equal(b_bin1[[1L]]$yend, 1)
  expect_equal(b_bin1[[2L]]$yend, 1)

  # P2-8: Weight-function y-label uses "Weight" when weights exceed 1, "Probability" on [0, 1]
  w_gt1 <- prior_weightfunction("one-sided", 0.025, wf_fixed(c(1, 2)))
  expect_identical(plot_prior(w_gt1, plot_type = "ggplot")$labels$y, "Weight")
  w_prob <- prior_weightfunction("one-sided", 0.025)
  expect_identical(plot_prior(w_prob, plot_type = "ggplot")$labels$y, "Probability")

  # P2-9: Multivariate random-effects correlation rho is not labelled Heterogeneity Allocation
  dm <- data.frame(
    y = c(0.1, -0.2, 0.3, 0.0, 0.2, -0.1, 0.4, 0.1, -0.3, 0.2, 0.1, 0.0),
    x = rep(c(-1, 0, 1), 4L),
    id = rep(1:4, each = 3L)
  )
  fit_us <- brma.mv(
    yi = y, V = diag(0.09, 12L), data = dm, measure = "SMD",
    random = ~ us(1 + x | id),
    chains = 1L, sample = 200L, adapt = 300L, burnin = 100L,
    seed = 95L, silent = TRUE, convergence_checks = NULL
  )
  g_rho <- plot(fit_us, "rho", plot_type = "ggplot")
  expect_identical(g_rho$labels$x, "rho(intercept,x)")

  # P3-1: row.names = FALSE and parameter-only subsets retain the parameter column
  sm_mod <- summary(marginal_means(fit_mod, bf = FALSE))
  txt_rn <- capture.output(print(sm_mod[c("parameter", "Mean")], row.names = FALSE))
  expect_true(any(grepl("parameter", txt_rn, fixed = TRUE)))
  expect_true(any(grepl("x\\[0SD\\]", txt_rn)))
  txt_p <- capture.output(print(sm_mod["parameter"]))
  expect_false(any(grepl("0 columns", txt_p, fixed = TRUE)))
  expect_true(any(grepl("x\\[0SD\\]", txt_p)))
  ps_mod <- summary(pooled_effect(fit_bma))
  expect_false(any(grepl("0 columns", capture.output(print(ps_mod["parameter"])), fixed = TRUE)))

  # P3-2: Multi-component heavy-tailed mixture respects global n_points budget
  mix_c <- BayesTools::bt_mixture(list(prior("cauchy", list(0, 1)), prior("cauchy", list(0, 2))))
  expect_lte(nrow(prepare_plot(mix_c, "prior", n_points = 100L)$payload$curves), 100L)

  # P3-3: Exclusion BF table aligns error heading as error%(Exclusion BF)
  excl_txt <- capture.output(print(summary(fit_bma, BF01 = TRUE)))
  expect_true(any(grepl("Exclusion BF", excl_txt, fixed = TRUE)))
  expect_true(any(grepl("error%\\(Exclusion BF\\)", excl_txt)))
  expect_false(any(grepl("error%\\(Inclusion BF\\)", excl_txt)))

  # Round-3 regression 1: a mixed panel keeps prior & posterior spikes on the same scale
  fit_mix <- BMA(
    yi = y, sei = se, data = d, measure = "SMD", mods = ~ h,
    chains = 1L, sample = 200L, adapt = 300L, burnin = 100L,
    seed = 93L, silent = TRUE, convergence_checks = NULL
  )
  excluded <- mean(as_draws_matrix(fit_mix)[, "mu_h_indicator"] == 1)
  g_mix_int <- plot(fit_mix, "h[b]", prior = TRUE,
                    ylim = c(0, 4), ylim2 = c(0, 1), plot_type = "ggplot")
  mix_built <- ggplot2::ggplot_build(g_mix_int)$data
  mix_yends <- unlist(lapply(mix_built, function(df) if ("yend" %in% names(df)) df$yend))
  expect_equal(sort(mix_yends), sort(4 * c(excluded, .5)))

  # Round-3 regression 2: pure-spike overlays respect receiving panel scale with repeated ylim/ylim2
  g_om_exp <- plot(fit_sel, "omega[0,0.025]", ylim = c(0, 4), ylim2 = c(0, 1), plot_type = "ggplot") +
    lines(fit_sel, "omega[0,0.025]", ylim = c(0, 4), ylim2 = c(0, 1), plot_type = "ggplot") +
    lines(fit_sel, "omega[0,0.025]", prior = TRUE, ylim = c(0, 4), ylim2 = c(0, 1), plot_type = "ggplot")
  om_yends <- unlist(lapply(ggplot2::ggplot_build(g_om_exp)$data, function(df) if ("yend" %in% names(df)) df$yend))
  expect_equal(om_yends, c(1, 1, 1))
  g_mix_add <- plot(fit_mix, "h[b]", ylim = c(0, 4), ylim2 = c(0, 1), plot_type = "ggplot") +
    lines(fit_int, "g:h", level = "alpha,b", ylim = c(0, 4), ylim2 = c(0, 1), plot_type = "ggplot")
  mix_add_yends <- unlist(lapply(ggplot2::ggplot_build(g_mix_add)$data, function(df) if ("yend" %in% names(df)) df$yend))
  expect_equal(mix_add_yends, 4 * c(excluded, 1))

  # Round-3 regression 3 & 4: moderator named 'sep' / 'collapse' and factor-valued level selectors
  d_sep <- d
  d_sep$sep <- d$x
  fit_sep <- brma(
    yi = y, sei = se, data = d_sep, measure = "SMD", mods = ~ sep,
    chains = 1L, sample = 150L, adapt = 200L, burnin = 50L,
    seed = 96L, silent = TRUE, convergence_checks = NULL
  )
  expect_identical(summary(marginal_means(fit_sep, parameter = "sep", bf = FALSE))$parameter,
                   c("sep[-1SD]", "sep[0SD]", "sep[1SD]"))
  mm_fac <- marginal_means(fit_mod, parameter = "g", levels = d$g[1L], bf = FALSE)
  expect_identical(summary(mm_fac)$parameter, "g[alpha]")

  # Round-3 regression 5 + Round-4 mixed-scale + P3-2 singular cap
  mix6 <- BayesTools::bt_mixture(lapply(1:6, function(s) prior("cauchy", list(0, s))))
  xy6 <- prepare_plot(mix6, "prior", n_points = 100L)$payload$curves
  expect_lte(nrow(xy6), 100L)
  expect_equal(stats::approx(xy6$x, xy6$y, xout = 0)$y, mean(stats::dcauchy(0, 0, 1:6)), tolerance = 1e-3)
  expect_lte(nrow(prepare_plot(mix6, "prior", n_points = 10L)$payload$curves), 10L)
  expect_lte(nrow(prepare_plot(mix_c, "prior", n_points = 3L)$payload$curves), 3L)

  mix_het <- BayesTools::bt_mixture(list(
    prior("normal", list(0, 0.05), list(0, Inf)),
    prior("invgamma", list(1, 1))
  ))
  truth_het <- stats::dnorm(0.1, 0, 0.05) + 0.5 * exp(-1 / 0.1) / 0.1^2
  xy_het_def <- prepare_plot(mix_het, "prior")$payload$curves
  expect_lte(nrow(xy_het_def), 1000L)
  expect_equal(stats::approx(xy_het_def$x, xy_het_def$y, xout = 0.1)$y, truth_het, tolerance = 5e-3)
  xy_het_100 <- prepare_plot(mix_het, "prior", n_points = 100L)$payload$curves
  expect_lte(nrow(xy_het_100), 100L)
  expect_equal(stats::approx(xy_het_100$x, xy_het_100$y, xout = 0.1)$y, truth_het, tolerance = 2e-2)

  mix_norm <- BayesTools::bt_mixture(list(prior("normal", list(0, 0.05)), prior("normal", list(0, 2.5))))
  xy_norm <- prepare_plot(mix_norm, "prior", n_points = 100L)$payload$curves
  expect_lte(nrow(xy_norm), 100L)
  expect_equal(stats::approx(xy_norm$x, xy_norm$y, xout = 0.1)$y,
               0.5 * (stats::dnorm(0.1, 0, 0.05) + stats::dnorm(0.1, 0, 2.5)), tolerance = 2e-2)

  d_sing <- data.frame(y = c(0.1, 0.2, -0.1, 0.3), se = 0.2, id = factor(c("a", "a", "b", "b")))
  m_sing <- brma(yi = y, sei = se, data = d_sing, measure = "SMD", cluster = id,
                 prior_heterogeneity = prior("uniform", list(0, 1)),
                 prior_heterogeneity_allocation = prior("beta", list(0.5, 1)),
                 only_priors = TRUE)
  expect_lte(nrow(prepare_plot(m_sing, "prior", "tau(between)", n_points = 3L)$payload$curves), 3L)
  expect_lte(nrow(prepare_plot(m_sing, "prior", "tau(between)", n_points = 9L)$payload$curves), 9L)

  # Round-5 P2-1 & P2-2: disjoint supports stay zero in gaps; shared finite bounds preserve narrow peaks
  mix_disj <- BayesTools::bt_mixture(list(prior("uniform", list(-1, -0.5)), prior("uniform", list(0.5, 1))))
  xy_disj <- prepare_plot(mix_disj, "prior", n_points = 100L)$payload$curves
  expect_lte(nrow(xy_disj), 100L)
  expect_equal(stats::approx(xy_disj$x, xy_disj$y, xout = 0)$y, 0, tolerance = 1e-12)
  area_disj <- sum(diff(xy_disj$x) * 0.5 * (xy_disj$y[-nrow(xy_disj)] + xy_disj$y[-1L]))
  expect_equal(area_disj, 1, tolerance = 1e-3)

  mix_shared <- BayesTools::bt_mixture(list(
    prior("normal", list(0, 0.005), list(-2, 2)),
    prior("normal", list(0, 0.5), list(-2, 2))
  ))
  xy_sh <- prepare_plot(mix_shared, "prior", n_points = 1000L)$payload$curves
  expect_lte(nrow(xy_sh), 1000L)
  expect_equal(stats::approx(xy_sh$x, xy_sh$y, xout = 0)$y,
               exp(BayesTools::bt_log_density(mix_shared, 0)), tolerance = 1e-6)

  mix5 <- BayesTools::bt_mixture(lapply(c(0.1, 0.2, 0.3, 0.4, 0.5), function(s) prior("normal", list(0, s))))
  xy5 <- prepare_plot(mix5, "prior", n_points = 10L)$payload$curves
  expect_lte(nrow(xy5), 10L)
  expect_equal(stats::approx(xy5$x, xy5$y, xout = 0)$y,
               exp(BayesTools::bt_log_density(mix5, 0)), tolerance = 1e-6)

  # Round-3 P3 note: single-bin omega density & autocorrelation diagnostics work cleanly
  expect_s3_class(plot_diagnostic_density(fit_sel, "omega[0.05,1]", plot_type = "ggplot"), "ggplot")
  expect_s3_class(plot_diagnostic_autocorrelation(fit_sel, "omega[0.05,1]", plot_type = "ggplot"), "ggplot")
})

test_that("printing standardizes digits, scientific BFs, '-' for NA, measure header, no-colon titles, and aligned summary columns", {
  d <- data.frame(
    y = c(0.12, -0.18, 0.25, 0.42, -0.08, 0.22, 0.14, 0.31),
    se = c(0.10, 0.18, 0.14, 0.22, 0.16, 0.12, 0.20, 0.15),
    g = factor(rep(c("alpha", "beta"), 4L))
  )
  fit_rr <- brma(
    yi = y, sei = se, data = d, measure = "RR", mods = ~ g,
    chains = 2L, sample = 200L, adapt = 300L, burnin = 100L,
    seed = 101L, silent = TRUE, convergence_checks = NULL
  )
  fit_gen <- brma(
    yi = y, sei = se, data = d, measure = "GEN", prior_unit_information_sd = 1,
    chains = 2L, sample = 200L, adapt = 300L, burnin = 100L,
    seed = 102L, silent = TRUE, convergence_checks = NULL
  )
  fit_robma <- RoBMA(
    yi = y, sei = se, data = d, measure = "ZCOR",
    prior_bias = list(prior_weightfunction("one-sided", 0.025)),
    chains = 2L, sample = 200L, adapt = 300L, burnin = 100L,
    seed = 103L, silent = TRUE, convergence_checks = NULL
  )

  # 1. Summary header omits Effect-size measure line and keeps leading/trailing blank padding
  rr_txt <- capture.output(print(summary(fit_rr)))
  expect_identical(rr_txt[1L], "")
  expect_identical(rr_txt[length(rr_txt)], "")
  expect_false(any(grepl("^Effect-size measure:", rr_txt)))
  z_txt <- capture.output(print(summary(fit_robma, conditional = TRUE)))
  expect_identical(z_txt[1L], "")
  expect_identical(z_txt[length(z_txt)], "")
  expect_false(any(grepl("^Effect-size measure:", z_txt)))
  gen_txt <- capture.output(print(summary(fit_gen)))
  expect_identical(gen_txt[1L], "")
  expect_identical(gen_txt[length(gen_txt)], "")
  expect_false(any(grepl("^Effect-size measure:", gen_txt)))

  # 2. Keep omega footnote on both Publication Bias and Conditional Publication Bias
  expect_equal(sum(grepl("P-value intervals for publication bias weights omega", z_txt, fixed = TRUE)), 2L)

  # 3. Structural NA cells print '-' while as.data.frame() keeps numeric NA
  expect_true(any(grepl("omega\\[0,0\\.025\\].*\\s-\\s+-\\s+-", z_txt)))
  expect_false(any(grepl("\\bNA\\b", z_txt)))
  df_robma <- as.data.frame(summary(fit_robma))
  omega1 <- df_robma[df_robma$parameter == "omega[0,0.025]", , drop = FALSE]
  expect_true(is.na(omega1$ESS) && is.na(omega1$R_hat))

  # 4. Consistent digits & scientific forwarding across all print methods
  rr_d4 <- capture.output(print(summary(fit_rr), digits = 4L))
  expect_true(any(grepl("-?[0-9]+\\.[0-9]{4}", rr_d4)))
  fit_d2 <- capture.output(print(fit_rr, digits = 2L))
  expect_true(any(grepl("-?[0-9]+\\.[0-9]{2}\\b", fit_d2)))
  sm_mod_d4 <- capture.output(print(summary_models(fit_robma), digits = 4L, scientific = FALSE))
  expect_true(any(grepl("[0-9]+\\.[0-9]{4}", sm_mod_d4)))

  # 5. Adaptive Mode B @ 0.1 + scientific BF formatting & scientific = FALSE toggle on bt_table
  s_mock <- summary(fit_robma)
  inc_tbl <- s_mock$tables[["inclusion"]]
  inc_data <- inc_tbl$data
  inc_data$inclusion_BF[1L] <- 1523000
  inc_data$inclusion_BF[2L] <- 0.0001523
  inc_cells <- inc_tbl$cells
  r1_id <- inc_tbl$rows$id[1L]
  r2_id <- inc_tbl$rows$id[2L]
  inc_cells <- inc_cells[!inc_cells$row_id %in% c(r1_id, r2_id), , drop = FALSE]
  inc_cells <- rbind(inc_cells, data.frame(
    row_id = c(r1_id, r2_id), column = c("inclusion_BF", "inclusion_BF"),
    bound_operator = c(">", NA_character_), status = c("bounded", "ok"),
    reason = c(NA_character_, NA_character_),
    log_bf10 = c(log(1523000), log(0.0001523)),
    prov_num = c(NA_real_, NA_real_), prov_den = c(NA_real_, NA_real_),
    stringsAsFactors = FALSE
  ))
  s_mock$tables[["inclusion"]] <- BayesTools::bt_table(
    id = inc_tbl$id, data = inc_data, columns = inc_tbl$columns, rows = inc_tbl$rows,
    title = inc_tbl$title, component = inc_tbl$component, cells = inc_cells,
    metadata = inc_tbl$metadata
  )
  s_sci <- capture.output(print(s_mock, scientific = TRUE))
  expect_true(any(grepl(">1\\.523 x 10\\^6", s_sci)))
  expect_true(any(grepl("1/6566", s_sci, fixed = TRUE)))
  s_d2 <- capture.output(print(s_mock, digits = 2L, scientific = TRUE))
  expect_true(any(grepl(">1\\.52 x 10\\^6", s_d2)))
  s_fix <- capture.output(print(s_mock, digits = 3L, scientific = FALSE))
  expect_true(any(grepl(">1523000\\.000", s_fix)))

  # bf() on single-repetition brma models prints BF10 (m1 vs m2) = ... with scientific notation
  m1 <- add_marglik(fit_gen, method = "quadrature")
  m2 <- add_marglik(fit_gen, method = "quadrature")
  bf_txt <- capture.output(print(bf(m1, m2)))
  expect_identical(bf_txt, "BF10 (m1 vs m2) = 1.000")
  bf_log_txt <- capture.output(print(bf(m1, m2, log = TRUE), digits = 4L))
  expect_identical(bf_log_txt, "log(BF10) (m1 vs m2) = 0.0000")

  # 6. print.marginal_means.brma splits summary vs print args cleanly
  mm <- suppressWarnings(marginal_means(fit_rr, bf = TRUE, hypothesis_control = list(density_method = "KDE")))
  mm_out <- capture.output(print(mm, digits = 4L, scientific = FALSE, logBF = TRUE))
  expect_true(any(grepl("^Marginal Means$", mm_out)))
  expect_true(any(grepl("log\\(BF10\\)", mm_out)))
  expect_true(any(grepl("-?[0-9]+\\.[0-9]{4}", mm_out)))

  # 7. Aligned Mean / SD / 0.025 / 0.5 / 0.975 format & no trailing colons across post-fit summaries
  pe <- pooled_effect(fit_rr)
  pe_txt <- capture.output(print(pe, digits = 4L))
  expect_true(any(grepl("^Pooled Effect Size$", pe_txt)))
  expect_true(any(grepl("\\bMean\\b.*\\bSD\\b.*0\\.025.*0\\.5.*0\\.975", pe_txt)))
  expect_false(any(grepl("\\bMedian\\b", pe_txt)))

  pr_txt <- capture.output(print(predict(fit_rr), digits = 2L))
  expect_true(any(grepl("^Location Term Posterior Prediction$", pr_txt)))
  expect_true(any(grepl("\\bMean\\b.*\\bSD\\b.*0\\.025.*0\\.5.*0\\.975", pr_txt)))

  het_txt <- capture.output(print(summary_heterogeneity(fit_rr), digits = 4L))
  expect_true(any(grepl("^Heterogeneity Estimates$", het_txt)))
  expect_true(any(grepl("\\bMean\\b.*\\bSD\\b.*0\\.025.*0\\.5.*0\\.975", het_txt)))

  re_txt <- capture.output(print(ranef(fit_rr)))
  expect_true(any(grepl("^Random Effects$", re_txt)))

  zp <- as_zplot(fit_gen)
  zp_txt <- capture.output(print(zp, digits = 4L))
  expect_true(any(grepl("\\bMean\\b.*\\bSD\\b.*0\\.025.*0\\.5.*0\\.975", zp_txt)))

  h_pw <- suppressWarnings(hypothesis(fit_rr, "mu < 0 vs mu = 0 vs mu > 0",
                                      density_method = "KDE", include_pairwise = TRUE))
  h_pw_txt <- capture.output(print(h_pw, digits = 4L, scientific = FALSE))
  expect_true(any(grepl("^Pairwise comparisons$", h_pw_txt)))
  expect_false(any(grepl("^Pairwise comparisons:$", h_pw_txt)))

  # 8. Astra Phase-1 review fixes:
  # P2 #2: partial matching & positional args on print.marginal_means.brma
  mm_plain <- marginal_means(fit_rr, bf = FALSE)
  expect_identical(
    capture.output(print(mm_plain, transf = "EXP", probs = 0.5)),
    capture.output(print(mm_plain, transform = "EXP", probs = 0.5))
  )
  expect_identical(
    capture.output(print(mm_plain, "averaged", probs = 0.5)),
    capture.output(print(mm_plain, type = "averaged", probs = 0.5))
  )
  expect_error(print(mm_plain, bogus_arg = 1), class = "RoBMA_input_error")

  # P2 #3: single-repetition bf(m1, m2) accepts standard print dots
  expect_output(print(bf(m1, m2), quote = FALSE, na.print = "M"), "^BF10 \\(m1 vs m2\\) = 1\\.000$")

  # P2 #4: print.brma and print.summary.brma reject summary-only statistical arguments
  expect_error(print(fit_robma, BF01 = TRUE), class = "RoBMA_input_error")
  expect_error(print(summary(fit_robma), logBF = TRUE), class = "RoBMA_input_error")
  expect_error(print(summary(fit_robma), conditional = TRUE), class = "RoBMA_input_error")

  # P2 #5: influence printers support digits = 0, decimal-place rounding, and '-' / na.print for NaN
  fit_loo <- suppressWarnings(add_loo(fit_rr))
  expect_no_error(capture.output(print(stats::dfbetas(fit_loo), digits = 0L)))
  expect_no_error(capture.output(print(covratio(fit_loo), digits = 0L)))
  expect_no_error(capture.output(print(stats::influence(fit_loo), digits = 0L)))
  expect_no_error(capture.output(print(vif(fit_rr), digits = 0L)))
  fit_fe <- suppressWarnings(add_loo(brma(yi = y, sei = se, data = d, measure = "SMD",
                                          prior_heterogeneity = prior("point", list(0)),
                                          chains = 1L, sample = 150L, adapt = 200L, burnin = 50L,
                                          seed = 104L, silent = TRUE, convergence_checks = NULL)))
  dfbs_sc <- capture.output(print(stats::dfbetas(fit_fe, type = "scale"), na.print = "M"))
  covr_sc <- capture.output(print(covratio(fit_fe, type = "scale"), na.print = "M"))
  expect_false(any(grepl("NaN", dfbs_sc, fixed = TRUE)))
  expect_false(any(grepl("NaN", covr_sc, fixed = TRUE)))
  expect_true(any(grepl("\\bM\\b", dfbs_sc)))
  expect_true(any(grepl("\\bM\\b", covr_sc)))

  # P2 #6: print.brma_samples_list forwards standard print options cleanly
  d_cl <- d
  d_cl$cl <- factor(rep(c("c1", "c2"), each = 4L))
  fit_cl <- brma(yi = y, sei = se, cluster = cl, data = d_cl, measure = "SMD",
                 chains = 1L, sample = 150L, adapt = 200L, burnin = 50L,
                 seed = 105L, silent = TRUE, convergence_checks = NULL)
  expect_no_error(capture.output(print(ranef(fit_cl), probs = 0.5, width = 120, max = 12)))
  expect_no_error(capture.output(print(ranef(fit_cl), print.gap = 2, scientific = FALSE)))

  # P2 #7: print.interpret.brma supports digits and scientific overrides
  interp_robma <- interpret(fit_robma)
  expect_identical(
    capture.output(print(interp_robma, digits = 2L, scientific = FALSE)),
    capture.output(print(interpret(fit_robma, digits = 2L, scientific = FALSE)))
  )

  # P2 #8: print.zplot_brma honors probs and returns summary.zplot_brma invisibly
  zp_80 <- capture.output(res_zp <- withVisible(print(zp, probs = c(0.1, 0.9), digits = 4L)))
  expect_false(res_zp$visible)
  expect_s3_class(res_zp$value, "summary.zplot_brma")
  expect_true(any(grepl("\\b0\\.1\\b.*\\b0\\.9\\b", zp_80)))
  expect_false(any(grepl("\\b0\\.025\\b", zp_80)))

  # 9. Astra Round-2 regression fixes:
  # R2 P2-1: double moderator named 'df' keeps decimal formatting in dfbetas()
  d_df <- d
  d_df$df <- seq_len(nrow(d))
  fit_df <- suppressWarnings(add_loo(brma(
    yi = y, sei = se, data = d_df, mods = ~ df, measure = "SMD",
    chains = 1L, sample = 150L, adapt = 200L, burnin = 50L,
    seed = 106L, silent = TRUE, convergence_checks = NULL
  )))
  df_out <- capture.output(print(stats::dfbetas(fit_df), digits = 3L))
  expect_true(any(grepl("-?[0-9]+\\.[0-9]{3}\\s+-?[0-9]+\\.[0-9]{3}", df_out)))

  # R2 P2-3: positional NULL and named type = NULL placeholders on print.marginal_means.brma
  expect_identical(
    capture.output(print(mm_plain, NULL, c(0.1, 0.9))),
    capture.output(print(summary(mm_plain, NULL, c(0.1, 0.9))))
  )
  expect_identical(
    capture.output(print(mm_plain, type = NULL, c(0.1, 0.9))),
    capture.output(print(summary(mm_plain, type = NULL, c(0.1, 0.9))))
  )

  # R2 P2-4: decimal.mark works on bf()
  expect_output(print(bf(m1, m2), decimal.mark = ","), "^BF10 \\(m1 vs m2\\) = 1,000$")

  # R2 P2-5: ambiguous prefix 'pr' (probs vs print.gap) errors instead of silently selecting print.gap
  expect_error(print(summary(fit_robma), pr = c(0.1, 0.9)), class = "RoBMA_input_error")
  expect_error(print(summary(zp), pr = c(0.1, 0.9)), class = "RoBMA_input_error")

  # R2 P2-7: print.brma_samples_list(format = "list") honors digits
  re_cl <- ranef(fit_cl)
  expect_false(identical(
    capture.output(print(re_cl, format = "list", probs = 0.5, digits = 0L)),
    capture.output(print(re_cl, format = "list", probs = 0.5, digits = 4L))
  ))
})


