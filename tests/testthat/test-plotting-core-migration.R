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

  # 8. Round 2 visual review fixes: union x_range default, prior curve spans full axis,
  # explicit non-pretty xlim gets nice interior ticks, funnel reaches full ylim & clips edges
  d_shift <- data.frame(y = c(2.1, 2.3, 1.9, 2.2, 2.0, 2.4), se = rep(0.15, 6L))
  f_shift <- brma(y, sei = se, data = d_shift, measure = "SMD",
                  prior_effect = prior("normal", list(0, 0.3)),
                  prior_heterogeneity = prior("point", list(0)),
                  sample = 150, burnin = 80, adapt = 200, chains = 1, seed = 57,
                  silent = TRUE, convergence_checks = NULL)
  g_union <- plot(f_shift, "mu", prior = TRUE, plot_type = "ggplot")
  sp_union <- attr(g_union, "bt_plot_spec")
  expect_lte(sp_union$axes$x$limits[1L], -0.5)
  expect_gte(sp_union$axes$x$limits[2L], 2.0)
  pr_layer <- sp_union$layers[[1L]]$draw_data
  expect_lte(min(pr_layer$x), sp_union$axes$x$limits[1L] + 1e-6)
  expect_gte(max(pr_layer$x), sp_union$axes$x$limits[2L] - 1e-6)

  # Explicit non-pretty xlim keeps exact limits, gets 5 interior ticks, and prior spans full xlim
  g_xlim <- plot(f_shift, "mu", prior = TRUE, xlim = c(-1.8, 0.6), plot_type = "ggplot")
  sp_xlim <- attr(g_xlim, "bt_plot_spec")
  expect_equal(sp_xlim$axes$x$limits, c(-1.8, 0.6))
  expect_equal(sp_xlim$axes$x$ticks, c(-1.5, -1, -0.5, 0, 0.5))
  expect_lte(min(sp_xlim$layers[[1L]]$draw_data$x), -1.8 + 1e-6)
  expect_gte(max(sp_xlim$layers[[1L]]$draw_data$x), 0.6 - 1e-6)

  # Funnel fills full pretty ylim (no bottom cutoff) and clips funnel geometry inside explicit xlim
  p_fun <- prepare_plot(f_reg_loo, "funnel")
  y_pretty_fun <- BayesTools::bt_pretty_axes(range(p_fun$payload$ylim), support = c(0, Inf), include_zero = TRUE)$limits
  expect_equal(max(p_fun$payload$funnel_edge1$y), max(y_pretty_fun), tolerance = 1e-12)
  g_fun_clip <- draw_plot(p_fun, "ggplot", xlim = c(-0.3, 0.3))
  built_fun <- ggplot2::ggplot_build(g_fun_clip)$data
  # Background polygon + white funnel polygon + 2 dotted edges + refline stay strictly inside [-0.3, 0.3]
  for (idx_l in 1:5) {
    xs_l <- built_fun[[idx_l]]$x
    xs_l <- xs_l[is.finite(xs_l)]
    if (length(xs_l)) {
      expect_gte(min(xs_l), -0.3 - 1e-9)
      expect_lte(max(xs_l), 0.3 + 1e-9)
    }
  }

  # Base par(cex.axis, cex.lab, cex.main) inherited cleanly without error
  op <- graphics::par(cex.axis = 0.8, cex.lab = 0.8, cex.main = 0.75)
  on.exit(graphics::par(op), add = TRUE)
  expect_no_error(funnel(f_reg_loo))
  expect_no_error(stats::qqnorm(f_reg_loo))
  expect_no_error(regplot(f_reg, mod = "x"))
  expect_no_error(plot(f_shift, "mu", prior = TRUE))

  # 9. Round 4 regressions: transformed marginal prior xlim, tau2 moderator selector,
  # overlay x-clipping + palette + single-level factor solid prior, funnel point clipping,
  # model matrix deduplicated legend, and Base/ggplot styling dots
  d_fac <- data.frame(
    y = c(-0.2, 0.1, 0.3, 0.5, 0.2, 0.6),
    se = rep(0.15, 6L),
    grp = factor(c("a", "a", "a", "b", "b", "b")),
    tau2 = c(-1, -0.5, 0, 0.2, 0.6, 1.1)
  )
  f_fac <- brma(y, sei = se, mods = ~ grp + tau2, data = d_fac, measure = "SMD",
                prior_heterogeneity = prior("point", list(0.1)),
                sample = 150L, burnin = 80L, adapt = 200L, chains = 1L, seed = 58L,
                silent = TRUE, convergence_checks = NULL)
  mm_cor <- marginal_means(f_fac, parameter = "grp", output_measure = "COR", bf = FALSE)
  p_mm_cor <- plot(mm_cor, "grp", prior = TRUE, xlim = c(-1, 1), as_data = TRUE)
  expect_true(all(p_mm_cor$prior$curves$x >= -1 & p_mm_cor$prior$curves$x <= 1))
  expect_equal(c(p_mm_cor$prior$bounds$lower[1L], p_mm_cor$prior$bounds$upper[1L]), c(-1, 1))
  expect_gt(max(p_mm_cor$prior$curves$y), 0.9)

  mm_or <- marginal_means(f_fac, parameter = "grp", output_measure = "OR", transform = "EXP", bf = FALSE)
  p_mm_or <- plot(mm_or, "grp", prior = TRUE, xlim = c(0, 20), as_data = TRUE)
  expect_true(all(p_mm_or$prior$curves$x > 0))
  expect_gte(max(p_mm_or$prior$curves$x), 19.5)

  # Moderator literally named "tau2" keeps real-line moderator prior under explicit xlim
  p_tau2_mod <- plot(f_fac, parameter_mods = "tau2", prior = TRUE, xlim = c(-2, 2), as_data = TRUE)
  expect_true(is.infinite(p_tau2_mod$prior$bounds$lower[1L]) && p_tau2_mod$prior$bounds$lower[1L] < 0)
  expect_lte(min(p_tau2_mod$prior$curves$x), -1.9)

  # Single-level factor selection gets solid grey prior (lty = 1); multi-level gets dashed
  d_fac3 <- data.frame(
    y = c(-0.2, 0.1, 0.3, 0.5, 0.2, 0.6),
    se = rep(0.15, 6L),
    grp = factor(c("a", "a", "b", "b", "c", "c"))
  )
  f_fac3 <- brma(y, sei = se, mods = ~ grp, data = d_fac3, measure = "SMD",
                 prior_heterogeneity = prior("point", list(0.1)),
                 sample = 150L, burnin = 80L, adapt = 200L, chains = 1L, seed = 59L,
                 silent = TRUE, convergence_checks = NULL)
  g_1lvl <- plot(f_fac3, "grp", level = "b", prior = TRUE, plot_type = "ggplot")
  sp_1lvl <- attr(g_1lvl, "bt_plot_spec")
  expect_identical(sp_1lvl$layers[[1L]]$style$lty, 1L)

  # Continuous ggplot overlay clips horizontally to host xlim and defaults to categorical palette
  g_ov <- plot(f_fac3, "grp", xlim = c(-0.2, 0.5), plot_type = "ggplot") +
    lines(f_fac3, "grp", lty = 2, plot_type = "ggplot")
  b_ov <- ggplot2::ggplot_build(g_ov)$data
  for (layer_df in b_ov) {
    if ("x" %in% names(layer_df) && nrow(layer_df)) {
      xs_v <- layer_df$x[is.finite(layer_df$x)]
      if (length(xs_v)) {
        expect_gte(min(xs_v), -0.2 - 1e-6)
        expect_lte(max(xs_v),  0.5 + 1e-6)
      }
    }
  }
  expect_equal(length(unique(vapply(b_ov[c(length(b_ov) - 1L, length(b_ov))], function(d) d$colour[1L], ""))), 2L)

  # Funnel points outside explicit xlim are clipped too
  g_fun_pts <- draw_plot(p_fun, "ggplot", xlim = c(-0.1, 0.1))
  b_fun_pts <- ggplot2::ggplot_build(g_fun_pts)$data
  pts_df <- b_fun_pts[[length(b_fun_pts)]]
  if (nrow(pts_df)) {
    expect_true(all(pts_df$x >= -0.1 - 1e-9 & pts_df$x <= 0.1 + 1e-9))
  }

  # Styling dots: ggplot aliases on funnel & Base par args on plot
  g_fun_st <- funnel(f_reg_loo, plot_type = "ggplot", colour = "steelblue", linewidth = 0.8, shape = 19, fill = "red", alpha = 0.7)
  expect_silent(ggplot2::ggplot_build(g_fun_st))
  expect_no_error(plot(f_shift, "mu", col = "navy", lwd = 2, col.main = "darkred", xlim = c(-1.5, 2.5)))
  expect_no_error(plot_models(f_mod, legend = TRUE, legend_position = "bottom"))
})

test_that("Round 5 RoBMA plotting fixes: transformed priors, overlays, axes, models, and styles", {
  trapz <- function(x, y) sum(0.5 * (y[-1L] + y[-length(y)]) * diff(x))

  d_sm <- data.frame(y = c(0.01, -0.02, 0.03, 0.00, 0.02), se = rep(0.08, 5L))

  # 1. Narrow prior under COR xlim = c(-1, 1) has unit area and accurate tail density (no shoulder)
  f_nar <- brma(y, sei = se, data = d_sm, measure = "SMD",
                prior_effect = prior("normal", list(0, 0.05)),
                prior_heterogeneity = prior("point", list(0.05)),
                sample = 120L, burnin = 60L, adapt = 200L, chains = 1L, seed = 91L,
                silent = TRUE, convergence_checks = NULL)
  g_cor <- plot(f_nar, "mu", prior = TRUE, output_measure = "COR", xlim = c(-1, 1), plot_type = "ggplot")
  b_cor <- ggplot2::ggplot_build(g_cor)$data[[1L]]
  expect_equal(trapz(b_cor$x, b_cor$y), 1, tolerance = 0.01)
  y_at_015 <- stats::approx(b_cor$x, b_cor$y, xout = 0.15)$y
  exact_015 <- stats::dnorm(2 * 0.15 / sqrt(1 - 0.15^2), sd = 0.05) * 2 / (1 - 0.15^2)^1.5
  expect_lt(abs(y_at_015 - exact_015), 1e-4)

  # 2. Near-boundary interior COR xlim = c(0.9991, 0.9998) retains prior curve knots
  f_cau <- brma(y, sei = se, data = d_sm, measure = "SMD",
                prior_effect = prior("cauchy", list(0, 1)),
                prior_heterogeneity = prior("point", list(0.1)),
                sample = 120L, burnin = 60L, adapt = 200L, chains = 1L, seed = 92L,
                silent = TRUE, convergence_checks = NULL)
  g_cor_hi <- plot(f_cau, "mu", prior = TRUE, output_measure = "COR", xlim = c(0.9991, 0.9998), plot_type = "ggplot")
  b_cor_hi <- ggplot2::ggplot_build(g_cor_hi)$data[[1L]]
  expect_gt(sum(b_cor_hi$x >= 0.9991 & b_cor_hi$x <= 0.9998), 10L)

  # 3. Gamma(2, 1) and Exponential(0.5) tau under transform = "LOG" (automatic & zoomed [-8, -5])
  f_gam <- brma(y, sei = se, data = d_sm, measure = "SMD",
                prior_heterogeneity = prior("gamma", list(2, 1)),
                sample = 120L, burnin = 60L, adapt = 200L, chains = 1L, seed = 93L,
                silent = TRUE, convergence_checks = NULL)
  expect_s3_class(plot(f_gam, "tau", prior = TRUE, transform = "LOG", plot_type = "ggplot"), "ggplot")
  f_exp <- brma(y, sei = se, data = d_sm, measure = "SMD",
                prior_heterogeneity = prior("exponential", list(0.5)),
                sample = 120L, burnin = 60L, adapt = 200L, chains = 1L, seed = 94L,
                silent = TRUE, convergence_checks = NULL)
  g_log_zoom <- plot(f_exp, "tau", prior = TRUE, transform = "LOG", xlim = c(-8, -5), plot_type = "ggplot")
  b_log_zoom <- ggplot2::ggplot_build(g_log_zoom)$data[[1L]]
  expect_gt(sum(b_log_zoom$x >= -8 & b_log_zoom$x <= -5), 20L)

  # 4. ZCOR -> OR with transform = "EXP" and Cauchy(0, 1.3) does not overflow
  f_zcor <- brma(y, sei = se, data = d_sm, measure = "ZCOR",
                 prior_effect = prior("cauchy", list(0, 1.3)),
                 prior_heterogeneity = prior("point", list(0.1)),
                 sample = 120L, burnin = 60L, adapt = 200L, chains = 1L, seed = 95L,
                 silent = TRUE, convergence_checks = NULL)
  g_zcor <- plot(f_zcor, "mu", prior = TRUE, output_measure = "OR", transform = "EXP",
                 xlim = c(0.01, 20), plot_type = "ggplot")
  expect_silent(ggplot2::ggplot_build(g_zcor))

  # 5. Overlays: excluded spikes in Base, continuous ggplot with ylim, alpha, and host ratio authority
  f_bma <- BMA(y, sei = se, data = d_sm, measure = "SMD",
               sample = 150L, burnin = 80L, adapt = 250L, chains = 1L, seed = 96L,
               silent = TRUE, convergence_checks = NULL)
  g_cont_ylim <- plot(f_nar, "mu", plot_type = "ggplot") +
    lines(f_nar, "mu", plot_type = "ggplot", ylim = c(0, 4), alpha = 0.4)
  b_cont <- ggplot2::ggplot_build(g_cont_ylim)$data
  expect_equal(unique(b_cont[[length(b_cont)]]$alpha), 0.4)

  g_dual <- plot(f_bma, "mu", prior = TRUE, plot_type = "ggplot", ylim = c(0, 12), ylim2 = c(0, 1))
  expect_error(g_dual + lines(f_bma, "mu", prior = TRUE, plot_type = "ggplot", ylim = c(0, 12), ylim2 = c(0, 0.2)),
               class = "RoBMA_plot_data_error")

  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off(), add = TRUE)
  # Base overlay when host xlim excludes spike must not error
  plot(f_bma, "mu", xlim = c(0.05, 0.5))
  expect_no_error(lines(f_bma, "mu", col = "blue", alpha = 0.5))
  # Detached add = TRUE on continuous host still requires explicit ylim/ylim2;
  # live Base lines() maps [0, 1] probability onto [0, host_ylim[2]] cleanly (nielweise2008 workflow)
  plot(f_nar, "mu")
  expect_error(draw_plot(prepare_plot(f_bma, "lines", "mu"), add = TRUE), class = "RoBMA_plot_data_error")
  expect_no_error(lines(f_bma, "mu"))
  # Repeating host ylim on live Base mixed overlay preserves authoritative host ratio
  plot(f_bma, "mu", prior = TRUE, ylim = c(0, 12))
  st_host <- BayesTools::bt_device_state()
  seen_y1 <- numeric(0)
  testthat::local_mocked_bindings(
    arrows = function(x0, y0, x1, y1, ...) { seen_y1 <<- c(seen_y1, y1); invisible(NULL) },
    .package = "graphics"
  )
  lines(f_bma, "mu", prior = TRUE, ylim = c(0, 12))
  p_pr <- prepare_plot(f_bma, "lines", "mu", prior = TRUE)$payload
  expect_equal(seen_y1, p_pr$spikes$mass * st_host$ratio, tolerance = 1e-8)
  # Conflicting explicit ratio on Base mixed overlay rejected
  expect_error(lines(f_bma, "mu", prior = TRUE, ylim = c(0, 12), ylim2 = c(0, 0.2)),
               class = "RoBMA_plot_data_error")

  # 6. Model display: plotmath main with top legend, Base par forwarding, single-colour col_bias dedup
  f_rob <- RoBMA(y, sei = se, data = d_sm, measure = "SMD", model_type = "PP",
                 sample = 120L, burnin = 60L, adapt = 200L, chains = 1L, seed = 97L,
                 silent = TRUE, convergence_checks = NULL)
  expect_no_error(plot_models(f_rob, legend = TRUE, legend_position = "top", main = quote(beta[0])))
  expect_no_error(plot_models(f_rob, legend = TRUE, col.main = "blue", sub = "models"))
  g_cb1 <- plot_models(f_rob, legend = TRUE, col_bias = c(bias = "red"), plot_type = "ggplot")
  sc_cb1 <- g_cb1$scales$get_scales("fill")
  expect_false("No bias" %in% sc_cb1$breaks)
  expect_true("Bias" %in% sc_cb1$breaks)
  g_cb2 <- plot_models(f_rob, legend = TRUE, col_bias = c(no_bias = "white"), plot_type = "ggplot")
  sc_cb2 <- g_cb2$scales$get_scales("fill")
  expect_false("Bias" %in% sc_cb2$breaks)
  expect_true("No bias" %in% sc_cb2$breaks)

  # 7. Funnel vector alpha filtering, lwd.ticks, Base-only rejection in ggplot, and alias conflicts
  d_fun <- data.frame(y = c(-0.8, -0.3, -0.1, 0.0, 0.1, 0.2, 0.5, 0.9), se = rep(0.15, 8L),
                      g = factor(rep(c("a", "b"), 4L)))
  f_fun <- brma(y, sei = se, mods = ~ g, data = d_fun, measure = "SMD",
                prior_heterogeneity = prior("point", list(0.1)),
                sample = 120L, burnin = 60L, adapt = 200L, chains = 1L, seed = 98L,
                silent = TRUE, convergence_checks = NULL)
  f_fun0 <- brma(y, sei = se, data = d_fun, measure = "SMD",
                 prior_heterogeneity = prior("point", list(0.1)),
                 sample = 120L, burnin = 60L, adapt = 200L, chains = 1L, seed = 98L,
                 silent = TRUE, convergence_checks = NULL)
  al_vec <- seq(0.1, 0.8, length.out = 8L)
  g_fa <- funnel(f_fun0, xlim = c(-0.35, 0.25), alpha = al_vec, plot_type = "ggplot")
  expect_silent(ggplot2::ggplot_build(g_fa))
  expect_no_error(funnel(f_fun0, xlim = c(-0.35, 0.25), alpha = al_vec, lwd.ticks = 2))
  expect_error(funnel(f_fun0, plot_type = "ggplot", sub = "x"), class = "RoBMA_plot_data_error")
  expect_error(funnel(f_fun0, col = "red", color = "blue"), class = "RoBMA_plot_data_error")
  expect_error(plot(f_nar, "mu", col = "red", color = "blue"), class = "RoBMA_plot_data_error")
  expect_error(plot(f_nar, "mu", color = "red", colour = "blue", plot_type = "ggplot"), class = "RoBMA_plot_data_error")

  # Categorical regplot honors axes = FALSE and xaxt = "n"
  seen_reg_sides <- integer(0)
  testthat::local_mocked_bindings(
    axis = function(side, ...) {
      args <- list(...)
      if ((as.integer(side) == 1L && identical(args$xaxt, "n")) ||
          (as.integer(side) == 2L && identical(args$yaxt, "n"))) {
        return(invisible(NULL))
      }
      seen_reg_sides <<- c(seen_reg_sides, as.integer(side))
      invisible(NULL)
    },
    .package = "graphics"
  )
  regplot(f_fun, mod = "g", axes = FALSE)
  expect_length(seen_reg_sides, 0L)
  regplot(f_fun, mod = "g", xaxt = "n")
  expect_false(1L %in% seen_reg_sides)
  expect_true(2L %in% seen_reg_sides)

  # Ribbon transparency with explicit fill + alpha in PET & zplot
  g_pet_rib <- plot(prior_PET("normal", list(0, 1)), fill = "red", alpha = 0.2, plot_type = "ggplot")
  b_pet_rib <- ggplot2::ggplot_build(g_pet_rib)$data[[1L]]
  expect_identical(toupper(unique(b_pet_rib$fill)), "#FF000033")
  g_zp_rib <- zplot(f_nar, plot_type = "ggplot", dots_fit = list(fill = "red", alpha = 0.2, by = 0.5))
  b_zp_rib <- ggplot2::ggplot_build(g_zp_rib)$data[[2L]]
  expect_identical(toupper(unique(b_zp_rib$fill)), "#FF000033")
})

test_that("Round 6 RoBMA fixes: automatic LOG/EXP/COR windows, transform poles, lines() parity, and styling", {
  trapz <- function(x, y) sum(0.5 * (y[-1L] + y[-length(y)]) * diff(x))
  d_sm <- data.frame(y = c(0.15, -0.05, 0.22, 0.08, 0.18), se = rep(0.12, 5L))

  # 1. Automatic LOG heterogeneity plots stay readable and match analytic Gamma probabilities
  for (sh in c(0.5, 1, 2)) {
    f_g <- brma(y, sei = se, data = d_sm, measure = "SMD",
                prior_heterogeneity = prior("gamma", list(sh, 1)),
                sample = 120L, burnin = 60L, adapt = 200L, chains = 1L, seed = 101L,
                silent = TRUE, convergence_checks = NULL)
    g_log <- plot(f_g, "tau", prior = TRUE, transform = "LOG", plot_type = "ggplot")
    sp_log <- attr(g_log, "bt_plot_spec")
    expect_gt(sp_log$axes$x$limits[1L], -20)
    expect_lt(sp_log$axes$x$limits[2L], 10)
    b_log <- ggplot2::ggplot_build(g_log)$data[[1L]]
    obs_area <- trapz(b_log$x, b_log$y)
    exact_area <- diff(stats::pgamma(exp(range(b_log$x)), shape = sh, rate = 1))
    expect_equal(obs_area, exact_area, tolerance = 0.02)
  }

  # 2. RoBMA transform-induced poles cap COR and EXP(OR) plots instead of flattening the posterior
  f_c7 <- brma(y, sei = se, data = d_sm, measure = "SMD",
               prior_effect = prior("cauchy", list(0, 0.707)),
               prior_heterogeneity = prior("point", list(0.1)),
               sample = 120L, burnin = 60L, adapt = 200L, chains = 1L, seed = 102L,
               silent = TRUE, convergence_checks = NULL)
  g_c_nop <- plot(f_c7, "mu", output_measure = "COR", xlim = c(-1, 1), plot_type = "ggplot")
  g_c_pri <- plot(f_c7, "mu", prior = TRUE, output_measure = "COR", xlim = c(-1, 1), plot_type = "ggplot")
  expect_lte(attr(g_c_pri, "bt_plot_spec")$axes$y$limits[2L],
             attr(g_c_nop, "bt_plot_spec")$axes$y$limits[2L] * 1.5)

  g_e_nop <- plot(f_c7, "mu", output_measure = "OR", transform = "EXP", xlim = c(0, 5), plot_type = "ggplot")
  g_e_pri <- plot(f_c7, "mu", prior = TRUE, output_measure = "OR", transform = "EXP", xlim = c(0, 5), plot_type = "ggplot")
  expect_lte(attr(g_e_pri, "bt_plot_spec")$axes$y$limits[2L],
             attr(g_e_nop, "bt_plot_spec")$axes$y$limits[2L] * 1.5)

  # 3. Normal(0, 1) SMD -> EXP(OR) automatic window is IQR-capped (not 156)
  f_n1 <- brma(y, sei = se, data = d_sm, measure = "SMD",
               prior_effect = prior("normal", list(0, 1)),
               prior_heterogeneity = prior("point", list(0.1)),
               sample = 120L, burnin = 60L, adapt = 200L, chains = 1L, seed = 103L,
               silent = TRUE, convergence_checks = NULL)
  g_n1_or <- plot(f_n1, "mu", prior = TRUE, output_measure = "OR", transform = "EXP", plot_type = "ggplot")
  expect_lt(attr(g_n1_or, "bt_plot_spec")$axes$x$limits[2L], 25)

  # 4. ZCOR -> EXP(OR) Cauchy(0, 1.3): automatic, xlim = c(0, 20), and lines(..., prior = TRUE) all work cleanly
  f_z <- brma(y, sei = se, data = d_sm, measure = "ZCOR",
              prior_effect = prior("cauchy", list(0, 1.3)),
              prior_heterogeneity = prior("point", list(0.1)),
              sample = 120L, burnin = 60L, adapt = 200L, chains = 1L, seed = 104L,
              silent = TRUE, convergence_checks = NULL)
  g_z_auto <- plot(f_z, "mu", prior = TRUE, output_measure = "OR", transform = "EXP", plot_type = "ggplot")
  expect_lt(attr(g_z_auto, "bt_plot_spec")$axes$x$limits[2L], 5000)
  expect_lte(attr(g_z_auto, "bt_plot_spec")$axes$y$limits[2L], 25)
  g_z_020 <- plot(f_z, "mu", prior = TRUE, output_measure = "OR", transform = "EXP",
                  xlim = c(0, 20), plot_type = "ggplot")
  expect_lte(attr(g_z_020, "bt_plot_spec")$axes$y$limits[2L], 25)
  expect_silent(ggplot2::ggplot_build(
    plot(f_z, "mu", output_measure = "OR", transform = "EXP", xlim = c(0.01, 20), plot_type = "ggplot") +
      lines(f_z, "mu", prior = TRUE, output_measure = "OR", transform = "EXP", plot_type = "ggplot")
  ))

  # 5. Equivalent lines(..., prior = TRUE) works on zoomed COR and LOG windows
  g_cor_ln <- plot(f_c7, "mu", output_measure = "COR", xlim = c(0.9991, 0.9998), plot_type = "ggplot") +
    lines(f_c7, "mu", prior = TRUE, output_measure = "COR", plot_type = "ggplot")
  b_cor_ln <- ggplot2::ggplot_build(g_cor_ln)$data
  expect_gt(nrow(b_cor_ln[[length(b_cor_ln)]]), 5L)

  f_ex <- brma(y, sei = se, data = d_sm, measure = "SMD",
               prior_heterogeneity = prior("exponential", list(0.5)),
               sample = 120L, burnin = 60L, adapt = 200L, chains = 1L, seed = 105L,
               silent = TRUE, convergence_checks = NULL)
  g_log_ln <- plot(f_ex, "tau", transform = "LOG", xlim = c(-8, -5), plot_type = "ggplot") +
    lines(f_ex, "tau", prior = TRUE, transform = "LOG", plot_type = "ggplot")
  b_log_ln <- ggplot2::ggplot_build(g_log_ln)$data
  expect_gt(nrow(b_log_ln[[length(b_log_ln)]]), 5L)

  # 6. Repeated host ylim in ggplot mixed overlay & inline dots_prior alpha & plot_models las/bty & PET overlay extent
  f_bma <- BMA(y, sei = se, data = d_sm, measure = "SMD",
               sample = 150L, burnin = 80L, adapt = 250L, chains = 1L, seed = 106L,
               silent = TRUE, convergence_checks = NULL)
  g_rep_ylim <- plot(f_bma, "mu", ylim = c(0, 12), plot_type = "ggplot") +
    lines(f_bma, "mu", ylim = c(0, 12), plot_type = "ggplot")
  expect_silent(ggplot2::ggplot_build(g_rep_ylim))

  g_dp_al <- plot(f_n1, "mu", prior = TRUE, dots_prior = list(alpha = 0.3), plot_type = "ggplot")
  b_dp_al <- ggplot2::ggplot_build(g_dp_al)$data[[1L]]
  expect_equal(unique(b_dp_al$alpha), 0.3)

  pet <- prior_PET("normal", list(1, 1))
  g_pet_ext <- plot(pet, xlim = c(0, 2), plot_type = "ggplot") + lines(pet, plot_type = "ggplot")
  b_pet_ext <- ggplot2::ggplot_build(g_pet_ext)$data
  expect_equal(max(b_pet_ext[[length(b_pet_ext)]]$x), 2, tolerance = 1e-6)

  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off(), add = TRUE)
  expect_no_error(plot_models(f_bma, las = 2, bty = "l"))
})

test_that("Snapshot review feedback fixes: left group_labels, 1..K trace iterations, individual diagnostics, coefficient titles, radial geometry, tau2_common pole, derived prior labels, concise hypothesis notes", {
  d <- data.frame(
    y = c(0.15, -0.10, 0.28, 0.42, -0.05, 0.22, 0.14, 0.35, 0.08, -0.12, 0.31, 0.19),
    se = rep(c(0.14, 0.18, 0.16), 4L),
    grp = factor(rep(c("a", "b", "c"), 4L)),
    study = rep(1:4, each = 3L)
  )
  fit_mod <- BMA(
    yi = y, sei = se, mods = ~ grp, data = d, measure = "SMD",
    sample = 120L, burnin = 80L, adapt = 200L, chains = 2L, seed = 201L,
    silent = TRUE, convergence_checks = NULL
  )

  # 1. plot_models(group_labels = TRUE) places hierarchical group labels on the left (facet_grid switch = "y", no sec_axis)
  g_mod <- plot_models(fit_mod, group_labels = TRUE, legend = TRUE, plot_type = "ggplot")
  expect_identical(attr(g_mod, "sec_axis"), FALSE)
  expect_s3_class(g_mod$facet, "FacetGrid")
  expect_identical(g_mod$facet$params$switch, "y")
  expect_silent(ggplot2::ggplot_build(g_mod))

  # 2, 3, 4. Diagnostic traces: iterations start at 1..K (xlim starts at 0), multi-coeff defaults to individual = TRUE, titles use coefficient/term names
  tr_grp <- prepare_plot(fit_mod, "diagnostic", parameter_mods = "grp")
  expect_true(isTRUE(tr_grp$payload$individual))
  expect_equal(min(tr_grp$payload$values$x), 1)
  expect_equal(max(tr_grp$payload$values$x), 120)
  g_grp <- plot_diagnostic_trace(fit_mod, parameter_mods = "grp", plot_type = "ggplot")
  expect_s3_class(g_grp, "bt_plot_collection")
  expect_equal(attr(g_grp[[1L]], "bt_plot_spec")$axes$x$limits[1L], 0)
  g_grp_merged <- plot_diagnostic_trace(fit_mod, parameter_mods = "grp", individual = FALSE, plot_type = "ggplot")
  expect_s3_class(g_grp_merged, "ggplot")

  tr_inc <- prepare_plot(fit_mod, "diagnostic", parameter_mods = "grp", statistic = "inclusion")
  expect_identical(tr_inc$payload$main_default, "inclusion(grp)")
  expect_true(all(tr_inc$payload$values$x >= 1 & tr_inc$payload$values$x <= 120))
  g_inc <- plot_diagnostic_trace(fit_mod, parameter_mods = "grp", statistic = "inclusion", plot_type = "ggplot")
  sp_inc <- attr(g_inc, "bt_plot_spec")
  expect_equal(sp_inc$axes$x$limits[1L], 0)
  expect_false(isTRUE(sp_inc$axes$y$explicit))
  expect_equal(sp_inc$axes$y$limits, c(0, 1))
  expect_equal(sp_inc$axes$y$ticks, seq(0, 1, by = 0.25))
  expect_identical(g_inc$labels$title, "inclusion(grp)")

  tr_mu <- prepare_plot(fit_mod, "diagnostic", parameter_mods = "intercept")
  expect_identical(tr_mu$payload$main_default, "intercept")
  expect_identical(prepare_plot(fit_mod, "diagnostic", "mu")$payload$main_default, "mu")

  # 6. Radial plot matches metafor aspect-ratio arc geometry and formula axis labels
  fit_rad <- brma(yi = y, sei = se, data = d, measure = "SMD",
                  sample = 120L, burnin = 60L, adapt = 200L, chains = 1L, seed = 202L,
                  silent = TRUE, convergence_checks = NULL)
  rd <- radial(fit_rad, as_data = TRUE)
  expect_true(isTRUE(rd$xlab_auto) && grepl("sqrt\\(v\\[i\\]", rd$xlab))
  expect_true(isTRUE(rd$zlab_auto) && grepl("frac\\(y\\[i\\]", rd$zlab))
  expect_lte(rd$zlim[1L], -5)
  expect_gte(rd$zlim[2L], 5)
  expect_true(all(rd$arc$x > rd$xlim[2L] * 0.5))
  g_rad <- radial(fit_rad, plot_type = "ggplot")
  expect_s3_class(g_rad, "ggplot")
  expect_true(is.expression(g_rad$labels$x))
  expect_true(is.expression(g_rad$labels$y))
  expect_silent(ggplot2::ggplot_build(g_rad))

  # 7 & 8. tau2_common declares 0+ pole; derived random-effect priors keep concise parameter labels
  fit_mv <- brma.mv(
    yi = y, V = diag(d$se^2), data = d, measure = "SMD",
    random = ~ us(1 + grp | study), only_priors = TRUE
  )
  p_t2 <- prepare_plot(fit_mv, "prior", "tau2_common")
  expect_true(is.data.frame(p_t2$payload$poles) && any(abs(p_t2$payload$poles$x) < 1e-12))
  sp_t2 <- BayesTools::bt_resolve_layout(BayesTools::as_bt_plot_spec(p_t2), xlim = c(0, 2))
  expect_true(isTRUE(sp_t2$clipping$y_capped))
  expect_identical(sp_t2$clipping$reason, "declared_pole")
  expect_lt(sp_t2$axes$y$limits[2L], sp_t2$clipping$raw_ymax * 0.25)
  sp_t2_ylim <- BayesTools::bt_resolve_layout(BayesTools::as_bt_plot_spec(p_t2), xlim = c(0, 1.5), ylim = c(0, 5))
  expect_true(isTRUE(sp_t2_ylim$clipping$pole_only))
  expect_identical(sp_t2_ylim$clipping$reason, "pole_ylim")
  expect_true("dotted" %in% sp_t2_ylim$layers[[1L]]$clipped_data$cue)
  sp_t2_off <- BayesTools::bt_resolve_layout(BayesTools::as_bt_plot_spec(p_t2), xlim = c(0, 1.5), ylim = c(0, 5), y_cap = FALSE)
  expect_true(all(sp_t2_off$layers[[1L]]$clipped_data$cue == "solid"))

  p_alloc <- prepare_plot(fit_mv, "prior", "tau(intercept)")
  expect_identical(p_alloc$payload$display$text, "tau(intercept)")
  expect_false(grepl("allocated standard deviation", p_alloc$payload$display$text, fixed = TRUE))

  # 9. Concise hypothesis precision note (no 'relative MCSE target not reached' jargon)
  h_low <- suppressWarnings(hypothesis(fit_rad, "mu = 0 vs mu != 0",
                                       density_method = "qCMDE",
                                       density_control = list(samples = 40L)))
  h_txt <- paste(capture.output(print(h_low)), collapse = "\n")
  expect_false(grepl("target not reached", h_txt, fixed = TRUE))
  expect_false(grepl("Posterior ordinate:", h_txt, fixed = TRUE))
  expect_true(grepl("mu = 0 vs mu != 0", h_txt, fixed = TRUE))
  expect_true(grepl("density_control", h_txt, fixed = TRUE))

  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off(), add = TRUE)
  expect_no_error(plot_models(fit_mod, group_labels = TRUE, legend = TRUE))
  expect_no_error(radial(fit_rad))
  # Live base lines() of a model-averaged fit onto a continuous-only brma host succeeds cleanly
  expect_no_error(plot(fit_rad, "tau", ylim = c(0, 3), prior = TRUE))
  expect_no_error(graphics::lines(fit_mod, "tau", col = "blue"))
})
