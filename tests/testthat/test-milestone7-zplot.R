test_that("default zplot displays fitted selected density and conditional selected summaries omit Missing N", {
  y <- c(.32, .12, -.08, .41, .19, .05)
  se <- c(.20, .18, .22, .19, .21, .17)
  fit <- bselmodel(
    yi = y, sei = se, measure = "SMD", effect_direction = "positive",
    prior_effect = prior("point", list(.1)),
    prior_heterogeneity = prior("point", list(.25)),
    prior_bias = prior_weightfunction("one-sided", .025, wf_fixed(c(1, .3))),
    chains = 1L, sample = 10L, adapt = 0L, burnin = 0L, seed = 71L,
    silent = TRUE, convergence_checks = NULL
  )
  z <- as_zplot(fit, conditioning_depth = "estimate")
  expect_null(z$zplot$estimates$weights)
  expect_identical(z$zplot$target$missing_count, "unavailable")
  expect_identical(z$zplot$target$reference, "conditional_pre_selection_gaussian")
  expect_identical(z$zplot$target$conditioning_depth, "estimate")
  expect_true(all(is.finite(z$zplot$estimates$EDR) & z$zplot$estimates$EDR > 0 & z$zplot$estimates$EDR < 1))
  s <- summary(z)
  expect_false("Missing N" %in% rownames(s$estimates))
  expect_true(all(c("EDR", "Soric FDR") %in% rownames(s$estimates)))
  expect_error(as_zplot(fit, conditioning_depth = "cluster"), class = "RoBMA_input_error")

  # Default prepared zplot renders fitted selected curve only (not bias-adjusted extrapolation).
  panel <- prepare_plot(fit, "zplot", conditioning_depth = "estimate", from = -5, to = 5, by.lines = .25)
  expect_false(is.null(panel$payload$fitted))
  expect_null(panel$payload$extrapolated)
  expect_identical(panel$payload$target$fitted$reference, "fitted")

  both <- prepare_plot(z, "zplot", plot_extrapolation = TRUE, from = -5, to = 5, by.lines = .25)
  expect_false(is.null(both$payload$fitted))
  expect_false(is.null(both$payload$extrapolated))
  expect_identical(both$payload$target$extrapolated$reference, "conditional_pre_selection_gaussian")
  expect_gt(max(abs(both$payload$fitted$y[match(both$payload$extrapolated$x, both$payload$fitted$x)] -
                    both$payload$extrapolated$y)), 1e-2)
})

test_that("univariate selected estimate-depth zplot matches direct integral oracle, neutral weights, and tau=0 boundary", {
  y <- c(.35, -.05, .22, .48)
  se <- c(.20, .18, .22, .16)
  cut <- stats::qnorm(.975)

  # 1. Exact oracle check with tau > 0 (integrates posterior uncertainty of u_i, not plug-in mean)
  fit <- bselmodel(
    yi = y, sei = se, measure = "SMD", effect_direction = "positive",
    prior_effect = prior("point", list(.1)),
    prior_heterogeneity = prior("point", list(.25)),
    prior_bias = prior_weightfunction("one-sided", .025, wf_fixed(c(1, .25))),
    chains = 1L, sample = 6L, adapt = 0L, burnin = 0L, seed = 72L,
    silent = TRUE, convergence_checks = NULL
  )
  control <- set_selection_likelihood_control(relative_tolerance = 1e-6)
  z <- as_zplot(fit, conditioning_depth = "estimate", integration_control = control)
  line <- prepare_plot(z, "zplot_lines", from = -6, to = 6, by = .1)$payload$curve

  # Unit integral over [-6, 6]
  dx <- diff(line$x)
  integral <- sum(dx * (line$y[-1L] + line$y[-length(line$y)]) / 2)
  expect_equal(integral, 1, tolerance = 1e-3)

  # Independent direct numerical integration oracle at selected grid points
  grid_pts <- c(-1, 0, 1, 2.5)
  oracle <- vapply(grid_pts, function(zg) {
    w <- if (zg >= cut) 1 else .25
    mean(vapply(seq_along(y), function(j) {
      gain <- .25^2 / (.25^2 + se[j]^2)
      mu_post <- (.1 + gain * (y[j] - .1)) / se[j]
      sd_u <- sqrt(gain) # sqrt(gain * se^2) / se
      stats::integrate(function(t) {
        loc <- mu_post + sd_u * t
        norm <- .25 + .75 * stats::pnorm(cut, loc, 1, lower.tail = FALSE)
        stats::dnorm(t) * stats::dnorm(zg, loc, 1) * w / norm
      }, -Inf, Inf, rel.tol = 1e-9)$value
    }, 0))
  }, 0)
  actual <- prepare_plot(z, "zplot_lines", from = -1, to = 2.5, by = .5)$payload$curve
  expect_equal(actual$y[match(grid_pts, actual$x)], oracle, tolerance = 1e-5)

  # Confirm it is distinct from a naive plug-in-mean approximation
  plugin <- vapply(grid_pts, function(zg) {
    w <- if (zg >= cut) 1 else .25
    mean(vapply(seq_along(y), function(j) {
      gain <- .25^2 / (.25^2 + se[j]^2)
      mu_post <- (.1 + gain * (y[j] - .1)) / se[j]
      norm <- .25 + .75 * stats::pnorm(cut, mu_post, 1, lower.tail = FALSE)
      stats::dnorm(zg, mu_post, 1) * w / norm
    }, 0))
  }, 0)
  expect_gt(max(abs(oracle - plugin)), 1e-3)

  # 2. Neutral weights (omega == 1) match non-selected estimate-depth zplot and extrapolated reference
  fit_neutral <- bselmodel(
    yi = y, sei = se, measure = "SMD", effect_direction = "positive",
    prior_effect = prior("point", list(.1)),
    prior_heterogeneity = prior("point", list(.25)),
    prior_bias = prior_weightfunction("one-sided", .025, wf_fixed(c(1, 1))),
    chains = 1L, sample = 6L, adapt = 0L, burnin = 0L, seed = 72L,
    silent = TRUE, convergence_checks = NULL
  )
  fit_plain <- brma(
    yi = y, sei = se, measure = "SMD",
    prior_effect = prior("point", list(.1)),
    prior_heterogeneity = prior("point", list(.25)),
    chains = 1L, sample = 6L, adapt = 0L, burnin = 0L, seed = 72L,
    silent = TRUE, convergence_checks = NULL
  )
  c_neutral <- prepare_plot(fit_neutral, "zplot_lines", conditioning_depth = "estimate", from = -2, to = 3, by = .5)$payload$curve
  c_extrap <- prepare_plot(fit_neutral, "zplot_lines", conditioning_depth = "estimate", extrapolate = TRUE, from = -2, to = 3, by = .5)$payload$curve
  c_plain <- prepare_plot(fit_plain, "zplot_lines", conditioning_depth = "estimate", from = -2, to = 3, by = .5)$payload$curve
  # Match on the common grid (c_neutral duplicates the cut threshold)
  idx <- match(c_plain$x, c_neutral$x)
  expect_equal(c_neutral$y[idx], c_plain$y, tolerance = 1e-6)
  expect_equal(c_extrap$y, c_plain$y, tolerance = 1e-6)

  # 3. Zero-heterogeneity boundary (tau = 0): estimate depth == marginal depth identically
  fit_zero <- bselmodel(
    yi = y, sei = se, measure = "SMD", effect_direction = "positive",
    prior_effect = prior("point", list(.1)),
    prior_heterogeneity = prior("point", list(0)),
    prior_bias = prior_weightfunction("one-sided", .025, wf_fixed(c(1, .25))),
    chains = 1L, sample = 6L, adapt = 0L, burnin = 0L, seed = 72L,
    silent = TRUE, convergence_checks = NULL
  )
  c_est <- prepare_plot(fit_zero, "zplot_lines", conditioning_depth = "estimate", from = -2, to = 3, by = .5)$payload$curve
  c_mar <- prepare_plot(fit_zero, "zplot_lines", conditioning_depth = "marginal", from = -2, to = 3, by = .5)$payload$curve
  expect_equal(c_est$y, c_mar$y, tolerance = 1e-6)
})

test_that("specialized multilevel selected zplot handles cluster and estimate depth without double 1/A weighting", {
  d <- data.frame(y = c(.25, -.10, .42, .15, -.05, .38), se = rep(.2, 6), study = rep(1:3, each = 2))
  cut <- stats::qnorm(.95)
  fit <- bselmodel(
    yi = y, sei = se, cluster = study, data = d, measure = "SMD", effect_direction = "positive",
    prior_effect = prior("point", list(.1)),
    prior_heterogeneity = prior("point", list(.25)),
    prior_heterogeneity_allocation = prior("point", list(.5)),
    prior_bias = prior_weightfunction("one-sided", .05, wf_fixed(c(1, .3))),
    chains = 1L, sample = 8L, burnin = 50L, adapt = 300L, seed = 73L,
    silent = TRUE, convergence_checks = NULL
  )
  a <- .analysis(fit)
  control <- set_selection_likelihood_control(relative_tolerance = 1e-6)
  gamma_cols <- .auxiliary_names(a, "gamma")
  tau_b <- .25 * sqrt(.5)
  tau_w <- .25 * sqrt(.5)
  grid_pts <- c(-1, 0, 1, 2.5)

  # Cluster depth: condition directly on MCMC gamma draws (NO extra 1/A weight!)
  z_cl <- as_zplot(fit, conditioning_depth = "cluster", integration_control = control)
  expect_null(z_cl$zplot$estimates$weights)
  expect_identical(z_cl$zplot$target$missing_count, "unavailable")
  c_cl_full <- prepare_plot(z_cl, "zplot_lines", from = -6, to = 6, by = .1)$payload$curve
  expect_equal(sum(diff(c_cl_full$x) * (c_cl_full$y[-1L] + c_cl_full$y[-nrow(c_cl_full)]) / 2), 1, tolerance = 1e-3)

  c_cl <- prepare_plot(z_cl, "zplot_lines", from = -1, to = 2.5, by = .5)$payload$curve
  oracle_cl <- vapply(grid_pts, function(zg) {
    w <- if (zg >= cut) 1 else .3
    mean(vapply(seq_len(nrow(a$draws)), function(s) {
      gam <- a$draws[s, gamma_cols[d$study]]
      mu_z <- (.1 + tau_b * gam) / d$se
      sd_z <- sqrt(1 + (tau_w / d$se)^2)
      norm <- .3 + .7 * stats::pnorm(cut, mu_z, sd_z, lower.tail = FALSE)
      mean(stats::dnorm(zg, mu_z, sd_z) * w / norm)
    }, 0))
  }, 0)
  expect_equal(c_cl$y[match(grid_pts, c_cl$x)], oracle_cl, tolerance = 1e-6)

  # Estimate depth: condition on MCMC gamma + integrate conditional Gaussian posterior of within-cluster u_i
  z_est <- as_zplot(fit, conditioning_depth = "estimate", integration_control = control)
  c_est_full <- prepare_plot(z_est, "zplot_lines", from = -6, to = 6, by = .1)$payload$curve
  expect_equal(sum(diff(c_est_full$x) * (c_est_full$y[-1L] + c_est_full$y[-nrow(c_est_full)]) / 2), 1, tolerance = 1e-3)

  c_est <- prepare_plot(z_est, "zplot_lines", from = -1, to = 2.5, by = .5)$payload$curve
  oracle_est <- vapply(grid_pts, function(zg) {
    w <- if (zg >= cut) 1 else .3
    mean(vapply(seq_len(nrow(a$draws)), function(s) {
      gam <- a$draws[s, gamma_cols[d$study]]
      mean(vapply(seq_along(d$y), function(j) {
        mu_cl <- .1 + tau_b * gam[j]
        gain <- tau_w^2 / (tau_w^2 + d$se[j]^2)
        mu_post <- (mu_cl + gain * (d$y[j] - mu_cl)) / d$se[j]
        sd_u <- sqrt(gain)
        stats::integrate(function(t) {
          loc <- mu_post + sd_u * t
          norm <- .3 + .7 * stats::pnorm(cut, loc, 1, lower.tail = FALSE)
          stats::dnorm(t) * stats::dnorm(zg, loc, 1) * w / norm
        }, -Inf, Inf, rel.tol = 1e-8)$value
      }, 0))
    }, 0))
  }, 0)
  expect_equal(c_est$y[match(grid_pts, c_est$x)], oracle_est, tolerance = 1e-5)

  # Zero heterogeneity boundary for cluster fit: marginal == cluster == estimate
  fit_zero <- bselmodel(
    yi = y, sei = se, cluster = study, data = d, measure = "SMD", effect_direction = "positive",
    prior_effect = prior("point", list(.1)),
    prior_heterogeneity = prior("point", list(0)),
    prior_heterogeneity_allocation = prior("point", list(.5)),
    prior_bias = prior_weightfunction("one-sided", .05, wf_fixed(c(1, .3))),
    chains = 1L, sample = 4L, burnin = 0L, adapt = 0L, seed = 73L,
    silent = TRUE, convergence_checks = NULL
  )
  m0 <- prepare_plot(fit_zero, "zplot_lines", conditioning_depth = "marginal", from = -1, to = 2.5, by = .5)$payload$curve$y
  c0 <- prepare_plot(fit_zero, "zplot_lines", conditioning_depth = "cluster", from = -1, to = 2.5, by = .5)$payload$curve$y
  e0 <- prepare_plot(fit_zero, "zplot_lines", conditioning_depth = "estimate", from = -1, to = 2.5, by = .5)$payload$curve$y
  expect_equal(c0, m0, tolerance = 1e-6)
  expect_equal(e0, m0, tolerance = 1e-6)
})

test_that("joint selection estimate-depth zplot matches 2D oracles for best groups, singleton equivalence, and correlated exempt rows", {
  cut <- stats::qnorm(.95)

  # 1. Singleton best-rule equivalence with product rule at estimate depth
  d_sing <- data.frame(y = c(.40, -.08, .25), se = c(.2, .2, .2), id = factor(1:3), paper = 1:3)
  V_sing <- diag(.04, 3L)
  fit_prod <- bselmodel.mv(
    yi = y, V = V_sing, random = ~1 | id, data = d_sing, measure = "SMD",
    effect_direction = "positive",
    prior_effect = prior("point", list(.1)), prior_heterogeneity = prior("point", list(.2)),
    prior_bias = prior_weightfunction("one-sided", .05, wf_fixed(c(1, .25)),
      model = selection_model(weight_rule = "product")),
    chains = 1L, sample = 4L, burnin = 0L, adapt = 0L, seed = 74L,
    silent = TRUE, convergence_checks = NULL
  )
  fit_best_sing <- bselmodel.mv(
    yi = y, V = V_sing, random = ~1 | id, data = d_sing, measure = "SMD",
    effect_direction = "positive",
    prior_effect = prior("point", list(.1)), prior_heterogeneity = prior("point", list(.2)),
    prior_bias = prior_weightfunction("one-sided", .05, wf_fixed(c(1, .25)),
      model = selection_model(weight_rule = "best", group = "paper")),
    chains = 1L, sample = 4L, burnin = 0L, adapt = 0L, seed = 74L,
    silent = TRUE, convergence_checks = NULL
  )
  c_prod <- prepare_plot(fit_prod, "zplot_lines", conditioning_depth = "estimate", from = -2, to = 3, by = .5)$payload$curve
  c_bsing <- prepare_plot(fit_best_sing, "zplot_lines", conditioning_depth = "estimate", from = -2, to = 3, by = .5)$payload$curve
  expect_equal(c_bsing$y, c_prod$y, tolerance = 1e-5)

  # 2. Two-outcome best group with integrated study random effects and correlated V vs 2D oracle
  d2 <- data.frame(y = c(.50, .10), id = factor(1:2), paper = c(1L, 1L))
  V2 <- matrix(c(.04, .01, .01, .04), 2L)
  G2 <- diag(.04, 2L)
  fit_best2 <- bselmodel.mv(
    yi = y, V = V2, random = ~1 | id, data = d2, measure = "SMD",
    effect_direction = "positive",
    prior_effect = prior("point", list(.1)), prior_heterogeneity = prior("point", list(.2)),
    prior_bias = prior_weightfunction("one-sided", .05, wf_fixed(c(1, .2)),
      model = selection_model(weight_rule = "best", group = "paper")),
    chains = 1L, sample = 2L, burnin = 0L, adapt = 0L, seed = 75L,
    silent = TRUE, convergence_checks = NULL
  )
  ctrl <- set_selection_likelihood_control(relative_tolerance = 1e-4)
  z2 <- as_zplot(fit_best2, conditioning_depth = "estimate", integration_control = ctrl)
  expect_null(z2$zplot$estimates$weights)
  expect_identical(z2$zplot$target$fitted, "best")
  line2_full <- prepare_plot(z2, "zplot_lines", from = -6, to = 6, by = .15)$payload$curve
  expect_equal(sum(diff(line2_full$x) * (line2_full$y[-1L] + line2_full$y[-nrow(line2_full)]) / 2), 1, tolerance = 2e-3)

  # Independent 2D numerical integration oracle for 2-outcome best group at estimate depth:
  # theta ~ N(mu_post, H_post), y_new | theta ~ SelBest(theta, V2)
  K_gain <- G2 %*% solve(G2 + V2)
  mu_post <- as.numeric(c(.1, .1) + K_gain %*% (d2$y - c(.1, .1)))
  H_post <- G2 - K_gain %*% G2
  L_H <- t(chol(H_post))
  # Correlated V2: se = 0.2, rho_V = 0.25 -> y_new = theta + sqrt(0.01) * f + sqrt(0.03) * eps
  load_v <- sqrt(.01)
  res_v <- sqrt(.03)
  nodes <- seq(-6.5, 6.5, by = .25)
  mass <- stats::dnorm(nodes) * .25
  fnodes <- seq(-6.5, 6.5, by = .2)
  fmass <- stats::dnorm(fnodes) * .2
  grid_check <- c(-1, 0, 1, 2.5)
  oracle2 <- numeric(length(grid_check))
  for (i1 in seq_along(nodes)) {
    for (i2 in seq_along(nodes)) {
      w_h <- mass[i1] * mass[i2]
      if (w_h < 1e-12) next
      th <- mu_post + as.numeric(L_H %*% c(nodes[i1], nodes[i2]))
      m1 <- th[1L] + load_v * fnodes
      m2 <- th[2L] + load_v * fnodes
      p1_lo <- stats::pnorm(cut * .2, m1, res_v)
      p2_lo <- stats::pnorm(cut * .2, m2, res_v)
      # Best rule: weight is 1 if either >= cut, else 0.2
      norm_best <- sum(fmass * (1 - .8 * p1_lo * p2_lo))
      for (g in seq_along(grid_check)) {
        zg <- grid_check[g]
        yg <- zg * .2
        hi <- zg >= cut
        # Row 1 displayed: if hi weight=1 else sibling p2_hi*1 + p2_lo*0.2 = 1 - 0.8*p2_lo
        d1 <- sum(fmass * stats::dnorm(yg, m1, res_v) * .2 * (if (hi) 1 else (1 - .8 * p2_lo)))
        d2_val <- sum(fmass * stats::dnorm(yg, m2, res_v) * .2 * (if (hi) 1 else (1 - .8 * p1_lo)))
        oracle2[g] <- oracle2[g] + w_h * (d1 + d2_val) / (2 * norm_best)
      }
    }
  }
  c2 <- prepare_plot(z2, "zplot_lines", from = -1, to = 2.5, by = .5)$payload$curve
  expect_equal(c2$y[match(grid_check, c2$x)], oracle2, tolerance = 5e-4)

  # 3. Correlated exempt row in a 2-outcome product block at estimate depth vs exact oracle
  fit_ex <- bselmodel.mv(
    yi = y, V = V2, random = ~1 | id, data = d2, measure = "SMD",
    effect_direction = "positive", bias_exempt = c(TRUE, FALSE),
    prior_effect = prior("point", list(.1)), prior_heterogeneity = prior("point", list(.2)),
    prior_bias = prior_weightfunction("one-sided", .05, wf_fixed(c(1, .2)),
      model = selection_model(weight_rule = "product")),
    chains = 1L, sample = 2L, burnin = 0L, adapt = 0L, seed = 76L,
    silent = TRUE, convergence_checks = NULL
  )
  c_ex <- prepare_plot(fit_ex, "zplot_lines", conditioning_depth = "estimate",
                       integration_control = ctrl, from = -1, to = 2.5, by = .5)$payload$curve
  oracle_ex <- numeric(length(grid_check))
  for (i1 in seq_along(nodes)) {
    for (i2 in seq_along(nodes)) {
      w_h <- mass[i1] * mass[i2]
      if (w_h < 1e-12) next
      th <- mu_post + as.numeric(L_H %*% c(nodes[i1], nodes[i2]))
      m1 <- th[1L] + load_v * fnodes
      m2 <- th[2L] + load_v * fnodes
      p2_lo <- stats::pnorm(cut * .2, m2, res_v)
      # Row 1 exempt, Row 2 selected: normalizer depends only on row 2,
      # but row 1 correlates with row 2 through V2 factor f!
      norm_p <- sum(fmass * (1 - .8 * p2_lo))
      for (g in seq_along(grid_check)) {
        zg <- grid_check[g]
        yg <- zg * .2
        w2 <- if (zg >= cut) 1 else .2
        d1 <- sum(fmass * stats::dnorm(yg, m1, res_v) * .2 * (1 - .8 * p2_lo))
        d2_val <- sum(fmass * stats::dnorm(yg, m2, res_v) * .2 * w2)
        oracle_ex[g] <- oracle_ex[g] + w_h * (d1 + d2_val) / (2 * norm_p)
      }
    }
  }
  expect_equal(c_ex$y[match(grid_check, c_ex$x)], oracle_ex, tolerance = 5e-4)

  # 4. Neutral weights on correlated MV model match non-selected brma.mv at estimate depth
  fit_mv_neutral <- bselmodel.mv(
    yi = y, V = V2, random = ~1 | id, data = d2, measure = "SMD",
    effect_direction = "positive",
    prior_effect = prior("point", list(.1)), prior_heterogeneity = prior("point", list(.2)),
    prior_bias = prior_weightfunction("one-sided", .05, wf_fixed(c(1, 1)),
      model = selection_model(weight_rule = "best", group = "paper")),
    chains = 1L, sample = 2L, burnin = 0L, adapt = 0L, seed = 75L,
    silent = TRUE, convergence_checks = NULL
  )
  fit_mv_plain <- brma.mv(
    yi = y, V = V2, random = ~1 | id, data = d2, measure = "SMD",
    prior_effect = prior("point", list(.1)), prior_heterogeneity = prior("point", list(.2)),
    chains = 1L, sample = 2L, burnin = 0L, adapt = 0L, seed = 75L,
    silent = TRUE, convergence_checks = NULL
  )
  cn <- prepare_plot(fit_mv_neutral, "zplot_lines", conditioning_depth = "estimate", from = -1, to = 2.5, by = .5)$payload$curve
  cp <- prepare_plot(fit_mv_plain, "zplot_lines", conditioning_depth = "estimate", from = -1, to = 2.5, by = .5)$payload$curve
  expect_equal(cn$y[match(cp$x, cn$x)], cp$y, tolerance = 1e-6)
})

test_that("joint cluster selection and sampling-conditioned models support cluster and estimate depth zplots", {
  d <- data.frame(y = c(.35, .05, .42, -.10), se = rep(.2, 4), study = c(1L, 1L, 2L, 2L))

  # Specialized cluster model with integrated cluster effect (forces a$selection != NULL)
  fit_int_cl <- bselmodel(
    yi = y, sei = se, cluster = study, data = d, measure = "SMD", effect_direction = "positive",
    prior_effect = prior("point", list(.1)),
    prior_heterogeneity = prior("point", list(.25)),
    prior_heterogeneity_allocation = prior("point", list(.5)),
    prior_bias = prior_weightfunction("one-sided", .05, wf_fixed(c(1, .3)),
      model = selection_model(other_random_effects = "integrate")),
    chains = 1L, sample = 4L, burnin = 0L, adapt = 0L, seed = 77L,
    silent = TRUE, convergence_checks = NULL
  )
  ctrl <- set_selection_likelihood_control(relative_tolerance = 1e-4)
  for (depth in c("cluster", "estimate")) {
    z <- as_zplot(fit_int_cl, conditioning_depth = depth, integration_control = ctrl)
    expect_null(z$zplot$estimates$weights)
    curve <- prepare_plot(z, "zplot_lines", from = -6, to = 6, by = .15)$payload$curve
    expect_equal(sum(diff(curve$x) * (curve$y[-1L] + curve$y[-nrow(curve)]) / 2), 1, tolerance = 2e-3)
  }

  # Sampling-conditioned model at estimate depth reduces to exact Gaussian centered at y - e
  V <- diag(.04, 4L)
  fit_sc <- bselmodel.mv(
    yi = y, V = V, random = ~1 | study, data = d, measure = "SMD", effect_direction = "positive",
    prior_effect = prior("point", list(.1)), prior_heterogeneity = prior("point", list(.2)),
    prior_bias = prior_weightfunction("one-sided", .05, wf_fixed(c(1, .3)),
      model = selection_model(known_sampling_variance = "condition")),
    chains = 1L, sample = 6L, burnin = 20L, adapt = 200L, seed = 78L,
    silent = TRUE, convergence_checks = NULL
  )
  a_sc <- .analysis(fit_sc)
  z_sc <- as_zplot(fit_sc, conditioning_depth = "estimate")
  expect_null(z_sc$zplot$estimates$weights)
  c_sc <- prepare_plot(z_sc, "zplot_lines", from = -2, to = 3, by = .5)$payload$curve
  c_sc_ex <- prepare_plot(z_sc, "zplot_lines", extrapolate = TRUE, from = -2, to = 3, by = .5)$payload$curve
  expect_equal(c_sc$y[match(c_sc_ex$x, c_sc$x)], c_sc_ex$y, tolerance = 1e-6)
  c_sc_full <- prepare_plot(z_sc, "zplot_lines", from = -6, to = 6, by = .1)$payload$curve
  expect_equal(sum(diff(c_sc_full$x) * (c_sc_full$y[-1L] + c_sc_full$y[-nrow(c_sc_full)]) / 2), 1, tolerance = 1e-3)
})

test_that("exact reflected and negative-direction boundary endpoints match one-sided limits on univariate and conditional zplots", {
  y <- c(.2, -.3, .4, -.1)
  se <- rep(.2, 4)
  z_cut <- stats::qnorm(.975)

  # Two-sided selection on univariate model: exact negative cut -z_cut is reflected (belongs to significant bin)
  fit_2s <- bselmodel(
    yi = y, sei = se, measure = "SMD", effect_direction = "positive",
    prior_effect = prior("point", list(0)),
    prior_heterogeneity = prior("point", list(.15)),
    prior_bias = prior_weightfunction("two-sided", .05, wf_fixed(c(1, .2))),
    chains = 1L, sample = 4L, adapt = 0L, burnin = 0L, seed = 79L,
    silent = TRUE, convergence_checks = NULL
  )
  for (depth in c("marginal", "estimate")) {
    p_exact <- prepare_plot(fit_2s, "zplot_lines", conditioning_depth = depth,
                            from = -z_cut, to = 3, length.out = 20L)$payload$curve
    p_wide <- prepare_plot(fit_2s, "zplot_lines", conditioning_depth = depth,
                           from = -3, to = 3, by = .5)$payload$curve
    at <- which(abs(p_wide$x - (-z_cut)) < 1e-12)
    expect_length(at, 2L)
    expect_equal(p_exact$y[1L], p_wide$y[at[1L]], tolerance = 1e-6)
    expect_gt(p_exact$y[1L], p_wide$y[at[2L]] * 2)
  }

  # Reversed direction (negative) one-sided selection: exact cut at -z_cut belongs to significant (left) bin
  fit_neg <- bselmodel(
    yi = y, sei = se, measure = "SMD", effect_direction = "negative",
    prior_effect = prior("point", list(0)),
    prior_heterogeneity = prior("point", list(.15)),
    prior_bias = prior_weightfunction("one-sided", .025, wf_fixed(c(1, .2))),
    chains = 1L, sample = 4L, adapt = 0L, burnin = 0L, seed = 80L,
    silent = TRUE, convergence_checks = NULL
  )
  for (depth in c("marginal", "estimate")) {
    p_exact <- prepare_plot(fit_neg, "zplot_lines", conditioning_depth = depth,
                            from = -z_cut, to = 3, length.out = 20L)$payload$curve
    p_wide <- prepare_plot(fit_neg, "zplot_lines", conditioning_depth = depth,
                           from = -3, to = 3, by = .5)$payload$curve
    at <- which(abs(p_wide$x - (-z_cut)) < 1e-12)
    expect_length(at, 2L)
    expect_equal(p_exact$y[1L], p_wide$y[at[1L]], tolerance = 1e-6)
    expect_gt(p_exact$y[1L], p_wide$y[at[2L]] * 2)
  }
})
