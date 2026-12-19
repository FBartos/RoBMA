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
  mm_bma <- suppressWarnings(marginal_means(fit_bma, null_hypothesis = 0.2, density_method = "KDE"))
  mm_txt <- capture.output(print(summary(mm_bma)))
  expect_true(any(grepl("^Model-Averaged Marginal Means:$", mm_txt)))
  expect_true(any(grepl("\\bBF10\\b", mm_txt)))
  expect_false(any(grepl("Inclusion BF", mm_txt, fixed = TRUE)))
  mm_txt_01 <- capture.output(print(summary(mm_bma, BF01 = TRUE, logBF = TRUE)))
  expect_true(any(grepl("log\\(BF01\\)", mm_txt_01)))
  expect_false(any(grepl("Exclusion BF", mm_txt_01, fixed = TRUE)))

  # P2-2: Hypothesis column-only subsets preserve oriented BF columns in all 4 orientations
  for (cfg in list(
    list(BF01 = FALSE, logBF = FALSE, col = "BF10", hdr = "BF10"),
    list(BF01 = TRUE,  logBF = FALSE, col = "BF01", hdr = "BF01"),
    list(BF01 = FALSE, logBF = TRUE,  col = "log_BF10", hdr = "log(BF10)"),
    list(BF01 = TRUE,  logBF = TRUE,  col = "log_BF01", hdr = "log(BF01)")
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
  expect_equal(h_num$BF10, h_sd$BF10, tolerance = 1e-12)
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
  expect_output(print_prior(e_full), "Exp\\(2\\)")
  expect_false(grepl("\\[", paste(capture.output(print_prior(e_full)), collapse = " ")))
  expect_identical(prepare_plot(e_full, "prior")$payload$display$family, "Exp")
  expect_false(isTRUE(prepare_plot(e_full, "prior")$payload$display$truncated))

  # P2-5: Pure-spike structural cell overlays match unit probability scale in both base and ggplot
  fit_int <- brma(
    yi = y, sei = se, data = d, measure = "SMD", mods = ~ g * h,
    prior_mods = list(g = prior_factor("mnormal", list(0, 0.5), contrast = "orthonormal"),
                      h = prior_factor("normal", list(0, 0.5), contrast = "treatment"),
                      "g:h" = prior_factor("mnormal", list(0, 0.5), contrast = "orthonormal")),
    chains = 1L, sample = 200L, adapt = 300L, burnin = 100L,
    seed = 93L, silent = TRUE, convergence_checks = NULL
  )
  g_cell <- plot(fit_int, "g:h", level = "alpha,a", plot_type = "ggplot")
  e_post <- lines(fit_int, "g:h", level = "alpha,a", plot_type = "ggplot")
  e_prior <- lines(fit_int, "g:h", level = "alpha,a", prior = TRUE, plot_type = "ggplot")
  b_all <- ggplot2::ggplot_build(g_cell + e_post + e_prior)$data
  expect_equal(b_all[[1L]]$yend, 1)
  expect_equal(b_all[[2L]]$yend, 1)
  expect_equal(b_all[[3L]]$yend, 1)
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off(), add = TRUE)
  expect_invisible(plot(fit_int, "g:h", level = "alpha,a"))
  expect_invisible(graphics::lines(fit_int, "g:h", level = "alpha,a"))
  expect_invisible(graphics::lines(fit_int, "g:h", level = "alpha,a", prior = TRUE))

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

  # Round-3 regression 1: mixed-panel multi-level plot keeps prior & posterior spikes on the same scale
  g_mix_int <- plot(fit_int, "g:h", level = c("alpha,a", "alpha,b"), prior = TRUE,
                    ylim = c(0, 4), ylim2 = c(0, 1), plot_type = "ggplot")
  mix_built <- ggplot2::ggplot_build(g_mix_int)$data
  mix_yends <- unlist(lapply(mix_built, function(df) if ("yend" %in% names(df)) df$yend))
  expect_true(length(mix_yends) >= 2L && all(abs(mix_yends - 4) < 1e-8))

  # Round-3 regression 2: pure-spike overlays respect receiving panel scale with repeated ylim/ylim2
  g_om_exp <- plot(fit_sel, "omega[0,0.025]", ylim = c(0, 4), ylim2 = c(0, 1), plot_type = "ggplot") +
    lines(fit_sel, "omega[0,0.025]", ylim = c(0, 4), ylim2 = c(0, 1), plot_type = "ggplot") +
    lines(fit_sel, "omega[0,0.025]", prior = TRUE, ylim = c(0, 4), ylim2 = c(0, 1), plot_type = "ggplot")
  om_yends <- unlist(lapply(ggplot2::ggplot_build(g_om_exp)$data, function(df) if ("yend" %in% names(df)) df$yend))
  expect_equal(om_yends, c(1, 1, 1))
  g_mix_add <- plot(fit_int, "g:h", level = c("alpha,a", "alpha,b"), ylim = c(0, 4), ylim2 = c(0, 1), plot_type = "ggplot") +
    lines(fit_int, "g:h", level = "alpha,a", ylim = c(0, 4), ylim2 = c(0, 1), plot_type = "ggplot")
  mix_add_yends <- unlist(lapply(ggplot2::ggplot_build(g_mix_add)$data, function(df) if ("yend" %in% names(df)) df$yend))
  expect_true(all(abs(mix_add_yends - 4) < 1e-8))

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

