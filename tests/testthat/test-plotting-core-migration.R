test_that("transformed support bounds, calibrated ranges, and JASP sec_axis metadata work across RoBMA", {
  d <- data.frame(y = c(0.1, 0.2, -0.12, 0.15, 0.4, 0.1), se = rep(0.2, 6), x = 1:6)
  checks <- set_convergence_checks(min_ESS = 10, max_Rhat = 10)
  f <- BMA(y, sei = se, data = d, mods = ~x, measure = "OR",
           sample = 300, burnin = 150, adapt = 100, chains = 2, seed = 19,
           silent = TRUE, convergence_checks = checks)

  # Transformed support analytically resolves exp(-Inf) = 0 on both posterior and prior
  p_exp <- prepare_plot(f, "posterior", "mu", transform = "exp", prior = TRUE)
  expect_equal(p_exp$payload$bounds$lower, 0)
  expect_equal(p_exp$payload$bounds$upper, Inf)
  expect_equal(p_exp$payload$prior$bounds$lower, 0)
  expect_equal(p_exp$payload$prior$bounds$upper, Inf)

  # Posterior-plus-prior renders cleanly in both backends with JASP sec_axis attribute
  g_mu <- draw_plot(p_exp, "ggplot")
  expect_true(inherits(g_mu, "ggplot"))
  expect_true(is.logical(attr(g_mu, "sec_axis")))
  expect_silent(ggplot2::ggplot_build(g_mu))

  # Custom theme hook works (JASP handoff)
  g_jasp <- draw_plot(p_exp, "ggplot", theme = ggplot2::theme_bw())
  expect_silent(ggplot2::ggplot_build(g_jasp))

  # autoplot() delegates cleanly to ggplot2::autoplot
  g_auto <- ggplot2::autoplot(f, "mu", prior = TRUE)
  expect_true(inherits(g_auto, "ggplot"))
  expect_silent(ggplot2::ggplot_build(g_auto))

  # Mixed posterior with high structural zero mass (>75%) keeps continuous slab visible
  p_x <- prepare_plot(f, "posterior", "x", standardized_coefficients = TRUE)
  spec_x <- BayesTools::as_bt_plot_spec(p_x)
  expect_true(diff(spec_x$axes$x$limits) > 0)
  expect_lte(spec_x$axes$x$limits[1L], 0)
  expect_gte(spec_x$axes$x$limits[2L], 0)
  g_x <- draw_plot(p_x, "ggplot")
  expect_identical(attr(g_x, "sec_axis"), TRUE)
  expect_silent(ggplot2::ggplot_build(g_x))

  # ggplot mixed lines() overlay succeeds without requiring explicit ylim/ylim2
  g_ov <- plot(f, "x", plot_type = "ggplot") + lines(f, "x", plot_type = "ggplot", col = "blue")
  expect_true(inherits(g_ov, "ggplot"))
  expect_silent(ggplot2::ggplot_build(g_ov))

  # combine_plots() combines two RoBMA prepared panels cleanly
  p_mu <- prepare_plot(f, "posterior", "mu")
  comb <- combine_plots(p_mu, p_x, labels = c("Intercept", "Slope"))
  expect_s3_class(comb, "bt_plot_spec")
  expect_true(comb$legend$show)
  g_comb <- BayesTools::bt_draw_plot(comb, "ggplot")
  expect_silent(ggplot2::ggplot_build(g_comb))
})

test_that("base device state does not leak across unrelated plots with matching y-limits", {
  d <- data.frame(y = c(0.1, 0.2, -0.12, 0.15, 0.4, 0.1), se = rep(0.2, 6), x = 1:6)
  checks <- set_convergence_checks(min_ESS = 10, max_Rhat = 10)
  f <- BMA(y, sei = se, data = d, mods = ~x, measure = "OR",
           sample = 200, burnin = 100, adapt = 100, chains = 2, seed = 19,
           silent = TRUE, convergence_checks = checks)
  p <- prepare_plot(f, "posterior", "mu", prior = TRUE)

  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off(), add = TRUE)
  draw_plot(p, ylim = c(0, 4), ylim2 = c(0, 0.5))
  expect_false(is.null(RoBMA:::.active_base_state()))
  # Draw an unrelated plot with different x-range and identical y-range
  graphics::plot(c(20, 30), c(0, 4), type = "n")
  expect_null(RoBMA:::.active_base_state())
})

test_that("PET-PEESE auto-encloses large SE studies and prior bands, and fixed weights > 1 are not clipped", {
  # Relative selection weight > 1 is preserved
  wf <- prior_weightfunction(steps = 0.05, weights = wf_fixed(c(1, 1.5)))
  pw <- prepare_plot(wf, "prior")
  expect_equal(max(pw$payload$line$y), 1.5)
  gw <- draw_plot(pw, "ggplot")
  expect_gte(max(gw$coordinates$limits$y), 1.5)
  expect_silent(ggplot2::ggplot_build(gw))

  # PET-PEESE with SE = 1.4 encloses large SE studies without squashing posterior to Cauchy prior tails
  d <- data.frame(y = c(0.1, 0.2, -0.12, 0.15, 0.4, 0.1), se = c(0.12, 0.2, 0.4, 0.15, 0.25, 1.4))
  checks <- set_convergence_checks(min_ESS = 10, max_Rhat = 10)
  pet <- bPET(y, sei = se, data = d, measure = "OR",
              sample = 200, burnin = 100, adapt = 100, chains = 2, seed = 19,
              silent = TRUE, convergence_checks = checks)
  sp <- prepare_plot(pet, "pet_peese", prior = TRUE)
  gp <- draw_plot(sp, "ggplot")
  expect_gte(max(gp$coordinates$limits$x), 1.4)
  expect_lte(min(gp$coordinates$limits$y), min(sp$payload$line$low, sp$payload$studies$yi) + 1e-9)
  expect_gte(max(gp$coordinates$limits$y), max(sp$payload$line$high, sp$payload$studies$yi) - 1e-9)
  expect_silent(ggplot2::ggplot_build(gp))
})

test_that("scalar bt_law dispatch works directly in BayesTools and multi-panel returns bt_plot_collection", {
  law <- prior("beta", list(0.5, 1))
  s <- BayesTools::bt_prepare_plot(law, "prior")
  expect_s3_class(s, "bt_plot_spec")
  expect_true(s$clipping$y_capped)
  g <- plot_prior(law, plot_type = "ggplot")
  expect_true(inherits(g, "ggplot"))
  expect_silent(ggplot2::ggplot_build(g))

  d <- data.frame(y = c(0.1, 0.2, -0.12, 0.15, 0.4, 0.1), se = rep(0.2, 6), x = 1:6)
  checks <- set_convergence_checks(min_ESS = 10, max_Rhat = 10)
  f <- BMA(y, sei = se, data = d, mods = ~x, measure = "OR",
           sample = 200, burnin = 100, adapt = 100, chains = 2, seed = 19,
           silent = TRUE, convergence_checks = checks)
  col <- plot_prior(f, parameter = c("mu", "tau"), plot_type = "ggplot")
  expect_s3_class(col, "bt_plot_collection")
  expect_identical(names(col), c("mu", "tau"))
  expect_true(inherits(col[["mu"]], "ggplot"))
  expect_s3_class(col[1L], "bt_plot_collection")
})

test_that("Phase 2 cross-review plotting regressions in RoBMA", {
  d <- data.frame(y = c(0.1, 0.2, -0.12, 0.15, 0.4, 0.1), se = c(0.1, 0.2, 0.15, 0.3, 0.5, 0.25),
                  x = 1:6, g = factor(rep(c("a", "b"), 3)))
  checks <- set_convergence_checks(min_ESS = 10, max_Rhat = 10)

  # 1. Structural atom outside continuous support remains visible
  f_u <- BMA(y, sei = se, data = d, measure = "SMD",
             prior_effect = prior("uniform", list(1, 2)),
             prior_effect_null = prior("point", list(0)),
             sample = 120, burnin = 60, adapt = 200, chains = 1, seed = 51,
             silent = TRUE, convergence_checks = NULL)
  g_u <- plot(f_u, "mu", prior = TRUE, plot_type = "ggplot")
  expect_lte(attr(g_u, "bt_plot_spec")$axes$x$limits[1L], 0)

  # 2. plot_pet_peese(xlim = ...) pins the displayed x-axis, and bt_plot_spec anchors y to posterior+studies
  f_pet <- bPET(y, sei = se, data = d, measure = "SMD",
                prior_bias = prior_PET("cauchy", list(0, 1)),
                sample = 120, burnin = 60, adapt = 200, chains = 1, seed = 52,
                silent = TRUE, convergence_checks = NULL)
  g_pet_lim <- plot_pet_peese(f_pet, xlim = c(0.1, 0.3), plot_type = "ggplot")
  expect_equal(g_pet_lim$coordinates$limits$x, c(0.1, 0.3))
  sp_pet <- BayesTools::as_bt_plot_spec(prepare_plot(f_pet, "pet_peese", prior = TRUE))
  expect_lt(diff(sp_pet$axes$y$limits), 15)

  # 3. Weightfunction specs serialize to JSON cleanly and combine_plots guards cutoff mismatch
  f_w1 <- bselmodel(y, sei = se, data = d, measure = "SMD",
                    prior_bias = prior_weightfunction("one-sided", 0.05),
                    sample = 100, burnin = 50, adapt = 200, chains = 1, seed = 53,
                    silent = TRUE, convergence_checks = NULL)
  f_w2 <- bselmodel(y, sei = se, data = d, measure = "SMD",
                    prior_bias = prior_weightfunction("one-sided", 0.10),
                    sample = 100, burnin = 50, adapt = 200, chains = 1, seed = 54,
                    silent = TRUE, convergence_checks = NULL)
  sp_w1 <- BayesTools::as_bt_plot_spec(prepare_plot(f_w1, "weightfunction"))
  sp_w1b <- BayesTools::as_bt_plot_spec(prepare_plot(f_w1, "weightfunction"))
  sp_w2 <- BayesTools::as_bt_plot_spec(prepare_plot(f_w2, "weightfunction"))
  sp_pr <- BayesTools::as_bt_plot_spec(prepare_plot(f_w1, "prior", "mu"))
  if (nzchar(system.file(package = "jsonlite"))) {
    to_json <- getExportedValue(asNamespace("jsonlite"), "toJSON")
    expect_no_error(to_json(unclass(sp_w1), auto_unbox = TRUE))
    expect_no_error(to_json(unclass(sp_pr), auto_unbox = TRUE))
  }
  c_same <- combine_plots(sp_w1, sp_w1b)
  expect_identical(c_same$axes$x$labels, sp_w1$axes$x$labels)
  expect_error(combine_plots(sp_w1, sp_w2), class = "BayesTools_plot_input")
  # Zooming weightfunctions preserves underlying cutoff identity
  z_w1 <- BayesTools::bt_resolve_layout(sp_w1, xlim = c(0, 0.35))
  z_w2 <- BayesTools::bt_resolve_layout(sp_w2, xlim = c(0, 0.35))
  expect_error(combine_plots(z_w1, z_w2, xlim = c(0, 1)), class = "BayesTools_plot_input")
  # Detached PET-PEESE retains explicit xlim
  p_pet_x <- prepare_plot(f_pet, "pet_peese", xlim = c(0.2, 0.8))
  expect_equal(BayesTools::as_bt_plot_spec(p_pet_x)$axes$x$limits, c(0.2, 0.8))

  # 4. Study-level funnel & regplot honor explicit xlim/ylim and reversed axes
  f_reg <- brma(y, sei = se, data = d, mods = ~ x, measure = "SMD",
                sample = 100, burnin = 50, adapt = 200, chains = 1, seed = 55,
                silent = TRUE, convergence_checks = NULL)
  f_reg_loo <- suppressWarnings(add_loo(f_reg))
  g_fun <- funnel(f_reg_loo, xlim = c(-0.7, 1.3), plot_type = "ggplot")
  expect_equal(g_fun$coordinates$limits$x, c(-0.7, 1.3))
  grDevices::pdf(NULL)
  funnel(f_reg_loo, ylim = c(0, 0.7), plot_type = "base")
  expect_gt(graphics::par("usr")[3L], graphics::par("usr")[4L])
  grDevices::dev.off()
  g_rp <- regplot(f_reg, mod = "x", xlim = c(6, 1), plot_type = "ggplot")
  expect_equal(g_rp$coordinates$limits$x, c(1, 6))
  expect_identical(g_rp$scales$get_scales("x")$trans$name %||% g_rp$scales$get_scales("x")$transform$name, "reverse")

  # 5. Forest plot accepts ggplot theme override
  g_for <- draw_plot(prepare_plot(f_reg, "forest"), plot_type = "ggplot", theme = ggplot2::theme_bw())
  expect_true(inherits(g_for, "ggplot"))
  expect_silent(ggplot2::ggplot_build(g_for))

  # 6. Correlation aliases map infinite endpoints consistently to [-1, 1]
  p_cor <- prepare_plot(f_reg, "posterior", "mu", output_measure = "cor")
  p_R <- prepare_plot(f_reg, "posterior", "mu", output_measure = "R")
  p_COR <- prepare_plot(f_reg, "posterior", "mu", output_measure = "COR")
  expect_equal(c(p_cor$payload$bounds$lower[1L], p_cor$payload$bounds$upper[1L]), c(-1, 1))
  expect_equal(c(p_R$payload$bounds$lower[1L], p_R$payload$bounds$upper[1L]), c(-1, 1))
  expect_equal(c(p_COR$payload$bounds$lower[1L], p_COR$payload$bounds$upper[1L]), c(-1, 1))

  # 7. Narrow base device plot_models() does not throw figure margins too large
  f_mod <- BMA(y, sei = se, data = d, mods = ~ x + g, measure = "SMD",
               sample = 100, burnin = 50, adapt = 200, chains = 1, seed = 56,
               silent = TRUE, convergence_checks = NULL)
  grDevices::pdf(NULL, width = 3, height = 3)
  on.exit(grDevices::dev.off(), add = TRUE)
  expect_no_error(plot_models(f_mod))
})
