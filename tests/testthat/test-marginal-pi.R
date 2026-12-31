test_that("marginal_means prediction intervals match pooled_effect and exact mixture CDFs", {
  check_mix_cdf <- function(mu, tau, q, p, tol = 1e-6) {
    cdf <- mean(ifelse(tau > 0, stats::pnorm(q, mu, tau), as.numeric(mu <= q)))
    if (all(tau > 0)) {
      expect_equal(cdf, p, tolerance = tol)
    } else {
      # Right-continuous infimum at possible point-mass jumps.
      expect_true(cdf >= p - tol)
      cdf_left <- mean(ifelse(tau > 0, stats::pnorm(q, mu, tau), as.numeric(mu < q)))
      expect_true(cdf_left <= p + tol)
    }
  }

  # 1. Intercept-only random-effects model matches pooled_effect() identically.
  d0 <- data.frame(y = c(0.15, -0.10, 0.35, 0.20, 0.05, 0.40), se = 0.2)
  fit0 <- brma(yi = y, sei = se, data = d0, measure = "SMD",
               chains = 2L, sample = 300L, burnin = 150L, adapt = 500L,
               seed = 101L, silent = TRUE, convergence_checks = NULL)
  mm0 <- summary(marginal_means(fit0, bf = FALSE), probs = c(0.025, 0.975))
  pe0 <- summary(pooled_effect(fit0, probs = c(0.025, 0.975)))
  expect_equal(mm0$PI_0.025, pe0$PI_0.025, tolerance = 1e-6)
  expect_equal(mm0$PI_0.975, pe0$PI_0.975, tolerance = 1e-6)
  expect_true(mm0$PI_0.025 < mm0$CI_0.025 && mm0$PI_0.975 > mm0$CI_0.975)
  expect_identical(
    names(as.data.frame(mm0)),
    c("component", "parameter", "Mean", "SD", "CI_0.025", "CI_0.975", "PI_0.025", "PI_0.975")
  )
  expect_equal(as.data.frame(mm0), data.frame(mm0, check.names = FALSE))

  # 2. Balanced meta-regression with scale regression:
  #    adjusted effect ("intercept") matches pooled_effect(); level rows match predict(type = "scale").
  d_bal <- data.frame(
    y = c(0.10, 0.35, -0.05, 0.25, 0.45, 0.00, 0.20, 0.50),
    se = 0.18,
    f = factor(rep(c("a", "b"), each = 4L))
  )
  fit_sc <- brma(yi = y, sei = se, data = d_bal, mods = ~f, scale = ~f,
                 set_contrast_factor_predictors = "meandif",
                 measure = "SMD", chains = 2L, sample = 300L, burnin = 150L,
                 adapt = 500L, seed = 102L, silent = TRUE, convergence_checks = NULL)
  mm_sc <- summary(marginal_means(fit_sc, bf = FALSE), probs = c(0.05, 0.5, 0.95))
  pe_sc <- summary(pooled_effect(fit_sc, probs = c(0.05, 0.5, 0.95)))
  row_int <- mm_sc[mm_sc$parameter == "intercept", ]
  expect_equal(row_int$PI_0.05, pe_sc$PI_0.05, tolerance = 1e-6)
  expect_equal(row_int$PI_0.5, pe_sc$PI_0.5, tolerance = 1e-6)
  expect_equal(row_int$PI_0.95, pe_sc$PI_0.95, tolerance = 1e-6)
  # Check that adjusted effect equals summary(fit, standardized_coefficients = TRUE) intercept.
  std_int <- summary(fit_sc, standardized_coefficients = TRUE)$estimates_mods["intercept", "Mean"]
  expect_equal(row_int$Mean, std_int, tolerance = 1e-6)
  # Check each factor level row matches exact mixture with row-specific scale from predict().
  mu_f <- marginal_grid(fit_sc, "f")$draws
  sd_f <- as.matrix(predict(fit_sc, newdata = data.frame(f = factor(c("a", "b"))), type = "scale", quiet = TRUE))
  for (idx in 1:2) {
    lbl <- paste0("f[", c("a", "b")[idx], "]")
    r <- mm_sc[mm_sc$parameter == lbl, ]
    check_mix_cdf(mu_f[, idx], sd_f[, idx], r$PI_0.05, 0.05)
    check_mix_cdf(mu_f[, idx], sd_f[, idx], r$PI_0.5, 0.5)
    check_mix_cdf(mu_f[, idx], sd_f[, idx], r$PI_0.95, 0.95)
  }

  # 3. Unbalanced two-factor meta-regression + scale regression:
  #    adjusted effect weights factor levels equally (distinct from pooled_effect's sample weights).
  d_unbal <- data.frame(
    y = c(0.05, 0.10, 0.12, 0.08, 0.15, 0.60, 0.70, 0.65),
    se = 0.15,
    f = factor(c("a", "a", "a", "a", "a", "b", "b", "b")),
    g = factor(c("x", "x", "x", "x", "y", "x", "y", "y"))
  )
  fit_ub <- brma(yi = y, sei = se, data = d_unbal, mods = ~f + g, scale = ~f + g,
                 measure = "SMD", chains = 2L, sample = 300L, burnin = 150L,
                 adapt = 500L, seed = 103L, silent = TRUE, convergence_checks = NULL)
  mm_ub <- summary(marginal_means(fit_ub, bf = FALSE), probs = c(0.025, 0.975))
  cells <- expand.grid(f = factor(c("a", "b")), g = factor(c("x", "y")))
  cell_sd <- as.matrix(predict(fit_ub, newdata = cells, type = "scale", quiet = TRUE))
  # At f = "a", average SD equally over g = {"x", "y"} (cells 1 and 3).
  a_fit <- fit_ub$analysis
  z_fa <- BayesTools::bt_project(a_fit$fit, .grid(a_fit, "f")$matrix[1L, , drop = FALSE])
  sd_fa <- rowMeans(cell_sd[, cells$f == "a", drop = FALSE])
  r_fa <- mm_ub[mm_ub$parameter == "f[a]", ]
  check_mix_cdf(as.numeric(z_fa$values), sd_fa, r_fa$PI_0.025, 0.025)
  check_mix_cdf(as.numeric(z_fa$values), sd_fa, r_fa$PI_0.975, 0.975)
  # At intercept, average SD equally over all 4 (f, g) cells.
  z_int <- BayesTools::bt_project(a_fit$fit, .grid(a_fit, "intercept")$matrix)
  sd_int <- rowMeans(cell_sd)
  r_int <- mm_ub[mm_ub$parameter == "intercept", ]
  check_mix_cdf(as.numeric(z_int$values), sd_int, r_int$PI_0.025, 0.025)
  check_mix_cdf(as.numeric(z_int$values), sd_int, r_int$PI_0.975, 0.975)

  # 4. Model-averaged RoBMA fit: averaged AND conditional prediction intervals (with tau = 0 atoms).
  fit_bma <- BMA(yi = y, sei = se, data = d_bal, mods = ~f, measure = "SMD",
                 chains = 2L, sample = 300L, burnin = 150L, adapt = 500L,
                 seed = 104L, silent = TRUE, convergence_checks = NULL)
  mm_avg <- summary(marginal_means(fit_bma, type = "averaged", bf = FALSE), probs = c(0.025, 0.975))
  mm_cnd <- summary(marginal_means(fit_bma, type = "conditional", bf = FALSE), probs = c(0.025, 0.975))
  pe_avg <- summary(pooled_effect(fit_bma, probs = c(0.025, 0.975), conditional = FALSE))
  pe_cnd <- summary(pooled_effect(fit_bma, probs = c(0.025, 0.975), conditional = TRUE))
  expect_equal(mm_avg$PI_0.025[mm_avg$parameter == "intercept"], pe_avg$PI_0.025, tolerance = 1e-6)
  expect_equal(mm_avg$PI_0.975[mm_avg$parameter == "intercept"], pe_avg$PI_0.975, tolerance = 1e-6)
  expect_equal(mm_cnd$PI_0.025[mm_cnd$parameter == "intercept"], pe_cnd$PI_0.025, tolerance = 1e-6)
  expect_equal(mm_cnd$PI_0.975[mm_cnd$parameter == "intercept"], pe_cnd$PI_0.975, tolerance = 1e-6)
  # Check conditional f[a] matches draw-paired mixture over its inclusion event.
  ab <- fit_bma$analysis
  z_cnd <- BayesTools::bt_project(ab$fit, .grid(ab, "f")$matrix[1L, , drop = FALSE], conditional = TRUE)
  tau_cnd <- ab$draws[z_cnd$event, "tau"]
  r_cnd <- mm_cnd[mm_cnd$parameter == "f[a]", ]
  check_mix_cdf(as.numeric(z_cnd$values), tau_cnd, r_cnd$PI_0.025, 0.025)
  check_mix_cdf(as.numeric(z_cnd$values), tau_cnd, r_cnd$PI_0.975, 0.975)

  # 5. Output measure and transform conversion preserves monotone quantile mapping.
  raw_mm <- summary(marginal_means(fit_bma, parameter = "f", bf = FALSE), probs = c(0.025, 0.975))
  exp_mm <- summary(marginal_means(fit_bma, parameter = "f", bf = FALSE,
                                   output_measure = "OR", transform = "EXP"),
                    probs = c(0.025, 0.975))
  expect_equal(exp_mm$PI_0.025, exp(raw_mm$PI_0.025 * pi / sqrt(3)), tolerance = 1e-6)
  expect_equal(exp_mm$PI_0.975, exp(raw_mm$PI_0.975 * pi / sqrt(3)), tolerance = 1e-6)
})

test_that("marginal_means prediction intervals handle structured random effects and component scales", {
  # 1. Explicit independent SDs with heterogeneous axes: random = ~ us(1 + x | study).
  d_us <- data.frame(
    y = c(0.10, 0.25, -0.05, 0.30, 0.15, 0.45, -0.10, 0.20, 0.35, 0.50),
    x = c(-2, -1, 0, 1, 2, -2, -1, 0, 1, 2),
    study = factor(rep(1:5, each = 2L))
  )
  fit_us <- brma.mv(
    yi = y, V = diag(0.04, nrow(d_us)), data = d_us, mods = ~x,
    random = ~us(1 + x | study),
    prior_heterogeneity = prior_random(study = random_block(sd = prior("normal", list(0, 0.4), list(0, Inf)))),
    measure = "SMD", chains = 2L, sample = 250L, burnin = 100L, adapt = 500L,
    seed = 201L, silent = TRUE, convergence_checks = NULL
  )
  mm_us <- summary(marginal_means(fit_us, bf = FALSE), probs = c(0.05, 0.95))
  pe_us <- summary(pooled_effect(fit_us, probs = c(0.05, 0.95)))
  # At mean(x) = 0, adjusted effect PI matches pooled_effect PI identically.
  r_int <- mm_us[mm_us$parameter == "intercept", ]
  expect_equal(r_int$PI_0.05, pe_us$PI_0.05, tolerance = 1e-6)
  expect_equal(r_int$PI_0.95, pe_us$PI_0.95, tolerance = 1e-6)
  # At x = mean(x) + sd(x), matches predict(newdata, type = "scale") + location draws.
  grid_x <- .grid(fit_us$analysis, "x")
  mu_x <- BayesTools::bt_project(fit_us$analysis$fit, grid_x$matrix)$values
  sd_x <- as.matrix(predict(fit_us, newdata = grid_x$data, type = "scale", quiet = TRUE))
  for (i in seq_len(nrow(grid_x$data))) {
    r <- mm_us[mm_us$parameter == grid_x$labels[i], ]
    expect_equal(mean(stats::pnorm(r$PI_0.05, mu_x[, i], sd_x[, i])), 0.05, tolerance = 1e-6)
    expect_equal(mean(stats::pnorm(r$PI_0.95, mu_x[, i], sd_x[, i])), 0.95, tolerance = 1e-6)
  }

  # 2. Indexed heterogeneous covariance hcs(arm | study) with balanced arms.
  d_hcs <- expand.grid(arm = factor(c("a", "b")), study = factor(1:5))
  d_hcs$y <- c(0.1, 0.4, -0.1, 0.3, 0.2, 0.5, 0.0, 0.35, 0.15, 0.45)
  fit_hcs <- brma.mv(
    yi = y, V = diag(0.04, nrow(d_hcs)), data = d_hcs, mods = ~arm,
    random = ~hcs(arm | study), measure = "SMD",
    chains = 2L, sample = 250L, burnin = 100L, adapt = 500L,
    seed = 202L, silent = TRUE, convergence_checks = NULL
  )
  mm_hcs <- summary(marginal_means(fit_hcs, bf = FALSE), probs = c(0.05, 0.95))
  pe_hcs <- summary(pooled_effect(fit_hcs, probs = c(0.05, 0.95)))
  expect_equal(mm_hcs$PI_0.05[mm_hcs$parameter == "intercept"], pe_hcs$PI_0.05, tolerance = 1e-6)
  expect_equal(mm_hcs$PI_0.95[mm_hcs$parameter == "intercept"], pe_hcs$PI_0.95, tolerance = 1e-6)
  sd_arm <- as.matrix(predict(fit_hcs, newdata = data.frame(arm = factor(c("a", "b"))), type = "scale", quiet = TRUE))
  mu_arm <- marginal_grid(fit_hcs, "arm")$draws
  for (i in 1:2) {
    lbl <- paste0("arm[", c("a", "b")[i], "]")
    r <- mm_hcs[mm_hcs$parameter == lbl, ]
    expect_equal(mean(stats::pnorm(r$PI_0.05, mu_arm[, i], sd_arm[, i])), 0.05, tolerance = 1e-6)
    expect_equal(mean(stats::pnorm(r$PI_0.95, mu_arm[, i], sd_arm[, i])), 0.95, tolerance = 1e-6)
  }

  # 3. Component-specific scales (list scale formula) with two blocks: no double-counting of shares.
  d_cs <- data.frame(
    y = c(0.1, 0.2, -0.1, 0.3, 0.4, 0.15, -0.05, 0.25),
    f = factor(rep(c("a", "b"), each = 4L)),
    study = factor(rep(1:4, each = 2L)),
    es = factor(1:8)
  )
  fit_cs <- brma.mv(
    yi = y, V = diag(0.04, nrow(d_cs)), data = d_cs, mods = ~f,
    random = list(~1 | study, ~1 | es),
    scale = list(study = ~f, es = ~1),
    measure = "SMD", chains = 2L, sample = 250L, burnin = 100L, adapt = 500L,
    seed = 203L, silent = TRUE, convergence_checks = NULL
  )
  mm_cs <- summary(marginal_means(fit_cs, bf = FALSE), probs = c(0.05, 0.95))
  pe_cs <- summary(pooled_effect(fit_cs, probs = c(0.05, 0.95)))
  expect_equal(mm_cs$PI_0.05[mm_cs$parameter == "intercept"], pe_cs$PI_0.05, tolerance = 1e-6)
  expect_equal(mm_cs$PI_0.95[mm_cs$parameter == "intercept"], pe_cs$PI_0.95, tolerance = 1e-6)
  sd_cs <- as.matrix(predict(fit_cs, newdata = data.frame(f = factor(c("a", "b"))), type = "scale", quiet = TRUE))
  mu_cs <- marginal_grid(fit_cs, "f")$draws
  for (i in 1:2) {
    lbl <- paste0("f[", c("a", "b")[i], "]")
    r <- mm_cs[mm_cs$parameter == lbl, ]
    expect_equal(mean(stats::pnorm(r$PI_0.05, mu_cs[, i], sd_cs[, i])), 0.05, tolerance = 1e-6)
    expect_equal(mean(stats::pnorm(r$PI_0.95, mu_cs[, i], sd_cs[, i])), 0.95, tolerance = 1e-6)
  }

  # 4. Unobserved continuous grid point on har(time | study) returns NA PI instead of failing,
  #    while homogeneous car(time | study) returns finite exact PIs for every grid row.
  d_ar <- expand.grid(time = c(1, 2, 3, 4), study = factor(1:3))
  d_ar$y <- c(0.1, 0.2, 0.3, 0.4, -0.1, 0.0, 0.1, 0.2, 0.2, 0.25, 0.35, 0.45)
  fit_har <- brma.mv(
    yi = y, V = diag(0.04, nrow(d_ar)), data = d_ar, mods = ~time,
    random = ~har(time | study), measure = "SMD",
    chains = 1L, sample = 200L, burnin = 100L, adapt = 400L,
    seed = 204L, silent = TRUE, convergence_checks = NULL
  )
  mm_har <- summary(marginal_means(fit_har, bf = FALSE), probs = c(0.05, 0.95))
  expect_true(is.finite(mm_har$PI_0.05[mm_har$parameter == "intercept"]))
  expect_true(all(is.na(mm_har$PI_0.05[startsWith(mm_har$parameter, "time[")])))

  fit_car <- brma.mv(
    yi = y, V = diag(0.04, nrow(d_ar)), data = d_ar, mods = ~time,
    random = ~car(time | study), measure = "SMD",
    chains = 1L, sample = 200L, burnin = 100L, adapt = 400L,
    seed = 205L, silent = TRUE, convergence_checks = NULL
  )
  mm_car <- summary(marginal_means(fit_car, bf = FALSE), probs = c(0.05, 0.95))
  expect_true(all(is.finite(mm_car$PI_0.05)))
  expect_true(all(is.finite(mm_car$PI_0.95)))

  # 5. Structural zero reference row (mods = ~ 0 + f, treatment contrast) retains heterogeneity PI.
  d_ref <- data.frame(y = c(0.30, -0.25, 0.25, 0.10, 0.40, 0.15, -0.10, -0.15),
                      se = 0.25, group = factor(rep(c("a", "b"), 4L)))
  fit_ref <- brma(yi = y, sei = se, data = d_ref, mods = ~0 + group, measure = "SMD",
                  set_contrast_factor_predictors = "treatment",
                  chains = 2L, sample = 200L, burnin = 100L, adapt = 400L,
                  seed = 206L, silent = TRUE, convergence_checks = NULL)
  mm_ref <- summary(marginal_means(fit_ref, bf = FALSE), probs = c(0.05, 0.95))
  r_ref <- mm_ref[mm_ref$parameter == "group[a]", ]
  expect_equal(r_ref$CI_0.05, 0)
  expect_equal(r_ref$CI_0.95, 0)
  expect_true(r_ref$PI_0.05 < 0 && r_ref$PI_0.95 > 0)
  tau_ref <- fit_ref$analysis$draws[, "tau"]
  expect_equal(mean(stats::pnorm(r_ref$PI_0.05, 0, tau_ref)), 0.05, tolerance = 1e-6)
  expect_equal(mean(stats::pnorm(r_ref$PI_0.95, 0, tau_ref)), 0.95, tolerance = 1e-6)
})

test_that("marginal_means PI handles known R, logical R-parsed slopes, endpoint transforms, large additive scales, and scale predictor named tau", {
  # 1. Known group covariance R diagonal applied on moderator-specific rows while intercept keeps pooled convention.
  d_r <- data.frame(y = c(0.1, -0.1, 0.2, -0.2, 0.3, -0.3), g = factor(rep(c("a", "b", "c"), each = 2L)))
  R_mat <- diag(c(1, 4, 9))
  dimnames(R_mat) <- list(c("a", "b", "c"), c("a", "b", "c"))
  fit_r <- brma.mv(
    yi = y, V = diag(0.04, 6L), data = d_r, mods = ~g, random = ~1 | g,
    R = list(g = R_mat), Rscale = "none", measure = "SMD",
    prior_effect = prior("point", list(0)),
    prior_mods = list(g = prior("point", list(0))),
    prior_heterogeneity = prior("point", list(0.2)),
    chains = 1L, sample = 100L, burnin = 50L, adapt = 200L,
    seed = 301L, silent = TRUE, convergence_checks = NULL
  )
  mm_r <- summary(marginal_means(fit_r, bf = FALSE), probs = c(0.025, 0.975))
  expect_equal(mm_r$PI_0.975[mm_r$parameter == "intercept"], stats::qnorm(0.975) * 0.2, tolerance = 1e-6)
  expect_equal(mm_r$PI_0.975[match(c("g[a]", "g[b]", "g[c]"), mm_r$parameter)],
               stats::qnorm(0.975) * 0.2 * c(1, 2, 3), tolerance = 1e-6)
  # the number 1e5 is the row "1e+05" or "100000"
  spec <- list(R = R_mat, scaling = "none", columns = "g")
  for (names in list(c("1e+05", "2e+05", "3e+05"), c("100000", "200000", "300000"))) {
    dimnames(spec$R) <- list(names, names)
    expect_equal(.marginal_group_scale(spec, data.frame(g = 2e5), "g"), 4)
  }

  # 2. Logical predictor under formula_parsing = "R" carries numeric setting into random slope.
  d_l <- data.frame(
    y = rep(c(0.1, -0.1, 0.2), 3L),
    flag = rep(c(FALSE, FALSE, TRUE), 3L),
    study = factor(rep(1:3, each = 3L))
  )
  fit_l <- brma.mv(
    yi = y, V = diag(0.04, 9L), data = d_l, mods = ~flag,
    random = ~diag(1 + flag | study), formula_parsing = "R", measure = "SMD",
    prior_effect = prior("point", list(0)),
    prior_mods = list(flag = prior("point", list(0))),
    prior_heterogeneity = prior_random(study = random_block(sd = prior("point", list(0.4)))),
    chains = 1L, sample = 100L, burnin = 50L, adapt = 200L,
    seed = 302L, silent = TRUE, convergence_checks = NULL
  )
  mm_l <- summary(marginal_means(fit_l, bf = FALSE), probs = c(0.025, 0.975))
  pe_l <- summary(pooled_effect(fit_l, probs = c(0.025, 0.975)))
  grid_l <- .grid(fit_l$analysis, "flag")
  expect_equal(mm_l$PI_0.975[mm_l$parameter == "intercept"], pe_l$PI_0.975, tolerance = 1e-6)
  expect_equal(mm_l$PI_0.975[match(grid_l$labels, mm_l$parameter)],
               stats::qnorm(0.975) * 0.4 * sqrt(1 + grid_l$data$flag^2), tolerance = 1e-6)

  # 3. Valid endpoint probabilities c(0, 0.5, 1) work with explicit identity and monotone conversions.
  d_e <- data.frame(y = c(0.1, -0.1, 0.3, 0.2, 0.0, 0.4), se = 0.2)
  fit_e <- brma(yi = y, sei = se, data = d_e, measure = "SMD",
                chains = 1L, sample = 100L, burnin = 50L, adapt = 200L,
                seed = 303L, silent = TRUE, convergence_checks = NULL)
  mm_id <- summary(marginal_means(fit_e, bf = FALSE), probs = c(0, 0.5, 1), output_measure = "SMD")
  expect_identical(c(mm_id$PI_0, mm_id$PI_1), c(-Inf, Inf))
  mm_id2 <- summary(marginal_means(fit_e, bf = FALSE), probs = c(0, 0.5, 1), transform = "identity")
  expect_identical(c(mm_id2$PI_0, mm_id2$PI_1), c(-Inf, Inf))
  mm_or <- summary(marginal_means(fit_e, bf = FALSE), probs = c(0, 0.5, 1), output_measure = "OR")
  expect_identical(c(mm_or$PI_0, mm_or$PI_1), c(-Inf, Inf))
  mm_exp <- summary(marginal_means(fit_e, bf = FALSE), probs = c(0, 0.5, 1), output_measure = "OR", transform = "EXP")
  expect_identical(c(mm_exp$PI_0, mm_exp$PI_1), c(0, Inf))
  mm_cor <- summary(marginal_means(fit_e, bf = FALSE), probs = c(0, 0.5, 1), output_measure = "COR")
  expect_identical(c(mm_cor$PI_0, mm_cor$PI_1), c(-1, 1))

  # 4. Large additive scale design (5 x 6-level factors = 7,776 cells) factorizes cleanly without a cell cap.
  set.seed(304L)
  n_big <- 60L
  d_big <- data.frame(
    y = stats::rnorm(n_big, 0.1, 0.3), se = rep(0.2, n_big),
    s1 = factor(rep(letters[1:6], length.out = n_big)),
    s2 = factor(rep(letters[1:6], each = 2L, length.out = n_big)),
    s3 = factor(rep(letters[1:6], each = 3L, length.out = n_big)),
    s4 = factor(rep(letters[1:6], each = 5L, length.out = n_big)),
    s5 = factor(sample(letters[1:6], n_big, replace = TRUE))
  )
  fit_big <- brma(yi = y, sei = se, data = d_big, scale = ~s1 + s2 + s3 + s4 + s5,
                  measure = "SMD", chains = 1L, sample = 100L, burnin = 50L, adapt = 200L,
                  seed = 304L, silent = TRUE, convergence_checks = NULL)
  mm_big <- summary(marginal_means(fit_big, bf = FALSE), probs = c(0.025, 0.975))
  expect_true(is.finite(mm_big$PI_0.025) && is.finite(mm_big$PI_0.975))
  expect_true(mm_big$PI_0.025 < mm_big$CI_0.025 && mm_big$PI_0.975 > mm_big$CI_0.975)
  # Check exact factorization against direct product of per-factor mean exp(eta_k).
  a_big <- fit_big$analysis
  base_sd <- a_big$draws[, "tau"]
  fac_sd <- base_sd
  for (v in paste0("s", 1:5)) {
    v_ids <- a_big$scale$ids[a_big$scale$terms == v]
    nd <- data.frame(s1 = "a", s2 = "a", s3 = "a", s4 = "a", s5 = "a", stringsAsFactors = FALSE)
    nd <- nd[rep(1L, 6L), , drop = FALSE]
    nd[[v]] <- factor(letters[1:6], levels = letters[1:6])
    Xv <- BayesTools::bt_design_at(a_big$scale, nd)
    fac_sd <- fac_sd * rowMeans(exp(a_big$draws[, v_ids, drop = FALSE] %*% t(Xv[, v_ids, drop = FALSE])))
  }
  mu_big <- a_big$draws[, "mu_intercept"]
  expect_equal(mean(stats::pnorm(mm_big$PI_0.975, mu_big, fac_sd)), 0.975, tolerance = 1e-6)

  # 5. Scale predictor named "tau" (numeric and meandif factor) displays cleanly in summary() and coef().
  d_tau <- data.frame(y = c(0.1, -0.1, 0.2, 0.3, -0.2, 0.4), se = 0.2,
                      tau = factor(rep(c("a", "b", "c"), 2L)))
  fit_tau_f <- brma(yi = y, sei = se, data = d_tau, scale = ~tau,
                    set_contrast_factor_predictors = "meandif", measure = "SMD",
                    chains = 1L, sample = 100L, burnin = 50L, adapt = 200L,
                    seed = 305L, silent = TRUE, convergence_checks = NULL)
  s_tau_f <- summary(fit_tau_f)
  expect_identical(rownames(s_tau_f$estimates_scale),
                   c("exp(intercept)", "tau[dif: a]", "tau[dif: b]", "tau[dif: c]"))
  expect_true("(log_tau) tau[dif: a]" %in% names(coef(fit_tau_f)))

  d_tau_n <- data.frame(y = c(0.1, -0.1, 0.2, 0.3, -0.2, 0.4), se = 0.2, tau = 1:6, alt = 1:6)
  fit_tau_n <- brma(yi = y, sei = se, data = d_tau_n, scale = ~tau, measure = "SMD",
                    chains = 1L, sample = 100L, burnin = 50L, adapt = 200L,
                    seed = 306L, silent = TRUE, convergence_checks = NULL)
  fit_alt_n <- brma(yi = y, sei = se, data = d_tau_n, scale = ~alt, measure = "SMD",
                    chains = 1L, sample = 100L, burnin = 50L, adapt = 200L,
                    seed = 306L, silent = TRUE, convergence_checks = NULL)
  s_tau_n <- summary(fit_tau_n)
  expect_identical(rownames(s_tau_n$estimates_scale), c("exp(intercept)", "tau"))
  expect_true("(log_tau) tau" %in% names(coef(fit_tau_n)))

  # Printed scale labels for a predictor named "tau" resolve to the scale slope,
  # while standalone "tau" and "heterogeneity" continue to select scalar heterogeneity.
  for (std in c(FALSE, TRUE)) {
    h_tau_s <- hypothesis(fit_tau_n, "(log_tau) tau > 0.1", standardized_coefficients = std)
    h_alt_s <- hypothesis(fit_alt_n, "(log_tau) alt > 0.1", standardized_coefficients = std)
    expect_identical(h_tau_s$rows$target, "scale")
    expect_equal(h_tau_s$BF, h_alt_s$BF, tolerance = 1e-12)
  }
  h_tau_sd <- hypothesis(fit_tau_n, "tau > 0.1", standardized_coefficients = TRUE)
  h_het_sd <- hypothesis(fit_tau_n, "heterogeneity > 0.1", standardized_coefficients = TRUE)
  expect_identical(names(.operand(fit_tau_n, "(log_tau) tau", TRUE, "auto")$weights), "log_tau_tau")
  expect_identical(names(.operand(fit_tau_n, "tau", TRUE, "auto")$weights), "tau")
  expect_equal(h_tau_sd$BF, h_het_sd$BF, tolerance = 1e-12)

  d_tau_f2 <- data.frame(y = c(0.1, -0.1, 0.2, 0.3, -0.2, 0.4), se = 0.2,
                         tau = factor(rep(c("a", "b", "c"), 2L)),
                         alt = factor(rep(c("a", "b", "c"), 2L)))
  fit_alt_f <- brma(yi = y, sei = se, data = d_tau_f2, scale = ~alt,
                    set_contrast_factor_predictors = "meandif", measure = "SMD",
                    chains = 1L, sample = 100L, burnin = 50L, adapt = 200L,
                    seed = 305L, silent = TRUE, convergence_checks = NULL)
  h_tau_fac <- hypothesis(fit_tau_f, "(log_tau) tau[dif: a] > 0.1")
  h_alt_fac <- hypothesis(fit_alt_f, "(log_tau) alt[dif: a] > 0.1")
  expect_identical(h_tau_fac$rows$target, "scale")
  expect_equal(h_tau_fac$BF, h_alt_fac$BF, tolerance = 1e-12)

  # 6. Integer Rscale aliases (1L, 2L) match string/double correlation scaling on unobserved active groups.
  d_gi <- data.frame(y = c(0.1, 0.2, 0.3, 0.0, 0.25, 0.35), se = 0.2, g = c(1, 2, 3, 1, 2, 3))
  R_gi <- diag(c(1, 4, 9)); rownames(R_gi) <- colnames(R_gi) <- c("1", "2", "3")
  for (rs in list("cor", 1, 1L, "cor0", 2, 2L, TRUE)) {
    fit_rs <- brma.mv(yi = y, sei = se, mods = ~g, random = ~1 | g, R = list(g = R_gi), Rscale = rs,
                      data = d_gi, measure = "SMD",
                      prior_effect = prior("point", list(0)),
                      prior_mods = list(g = prior("point", list(0))),
                      prior_heterogeneity = prior("point", list(0.2)),
                      chains = 1L, sample = 40L, burnin = 20L, adapt = 100L,
                      seed = 307L, silent = TRUE, convergence_checks = NULL)
    mm_rs <- summary(marginal_means(fit_rs, parameter = "g", bf = FALSE), probs = c(0.025, 0.975))
    expect_equal(mm_rs$PI_0.975, rep(stats::qnorm(0.975) * 0.2, 3L), tolerance = 1e-12)
  }
})

test_that("the mean and the heterogeneity of a row use the same predictor values", {
  set.seed(1)
  data <- data.frame(x = exp(rnorm(24, .5, .8)), z = rnorm(24), f = factor(rep(c("a", "b", "c"), 8)), g = rep(1:4, 6), low = rep(c(1, 3), each = 12), se = .2)
  data$y <- rnorm(24, .3 * log(data$x), sqrt(.04 + (.1 * data$x)^2))
  fit <- function(mods, scale) {
    suppressWarnings(brma(yi = data$y, sei = data$se, mods = mods, scale = scale, data = data, measure = "SMD", chains = 1L, sample = 60L,
                          burnin = 50L, adapt = 50L, seed = 1L, silent = TRUE, convergence_checks = NULL))
  }
  rows <- function(object, term) {
    a <- .analysis(object)
    grid <- .grid(a, term)
    list(grid = grid$data, labels = grid$labels, mu = unname(a$draws[, a$design$ids, drop = FALSE] %*% t(grid$matrix[, a$design$ids, drop = FALSE])),
         tau = vapply(seq_len(nrow(grid$data)), function(i) .marginal_scale(a, term, grid$data[i, , drop = FALSE]), numeric(60)))
  }
  cases <- list(list(~ log(x), ~ x, "log(x)"), list(~ x, ~ log(x), "x"), list(~ log(x), ~ log(x), "log(x)"), list(~ log(x) + z, ~ x + z, "z"),
                list(~ x + z, ~ cut(x, c(0, 1, 3, 50)), "x"), list(~ cut(x, c(0, 1, 3, 50)), ~ poly(x, 2), "cut(x, c(0, 1, 3, 50))"),
                list(~ x + cut(x, c(0, 1, 3, 50)), ~ cut(x, c(0, 1, 3, 50)), "x"), list(~ g + z, ~ factor(g), "g"),
                list(~ g + factor(g), ~ g, "g"), list(~ f, ~ factor(f), "f"))
  for (case in cases) {
    object <- fit(case[[1L]], case[[2L]])
    own <- rows(object, case[[3L]])
    at_rows <- function(type) {
      vapply(seq_len(nrow(own$grid)), function(i) as.numeric(as.matrix(predict(object, newdata = own$grid[i, , drop = FALSE], type = type))), numeric(60))
    }
    expect_equal(own$tau, at_rows("scale"), tolerance = 1e-10)
    expect_equal(own$mu, at_rows("location"), tolerance = 1e-10)
    if (identical(case[[2L]], ~ factor(g))) expect_equal(own$grid$g, 1:4)
  }

  # A function of the scale formula that exists only at positive values
  skewed <- transform(data, x = rep(c(.2, .3, .4, .5, .5, .7, 1, 7), 3))
  object <- suppressWarnings(brma(yi = y, sei = se, mods = ~ x, scale = ~ log(x), data = skewed, measure = "SMD", chains = 1L, sample = 60L,
                                  burnin = 50L, adapt = 50L, seed = 1L, silent = TRUE, convergence_checks = NULL))
  own <- rows(object, "x")
  expect_equal(own$grid$x, c(.2, mean(skewed$x), mean(skewed$x) + sd(skewed$x)))
  expect_identical(own$labels, c("x[0.2]", "x[0SD]", "x[1SD]"))
  expect_true(all(is.finite(as.data.frame(summary(marginal_means(object, bf = FALSE)))$PI_0.975)))

  # A function that has no level at the mean of the ages (39.9): one row for each level, in either formula
  aged <- transform(data, age = rep(c(21, 25, 26, 28, 51, 54, 55, 59), 3))
  for (formulas in list(list(~ age, ~ factor(floor(age / 10))), list(~ age + factor(floor(age / 10)), ~ 1))) {
    object <- suppressWarnings(brma(yi = y, sei = se, mods = formulas[[1L]], scale = formulas[[2L]], data = aged, measure = "SMD", chains = 1L,
                                    sample = 60L, burnin = 50L, adapt = 50L, seed = 1L, silent = TRUE, convergence_checks = NULL))
    own <- rows(object, "age")
    expect_identical(own$labels, c("age[21]", "age[51]"))
    expect_equal(own$mu, unname(as.matrix(predict(object, newdata = own$grid, type = "location"))), tolerance = 1e-10, ignore_attr = TRUE)
    expect_equal(own$tau, unname(as.matrix(predict(object, newdata = own$grid, type = "scale"))), tolerance = 1e-10, ignore_attr = TRUE)
  }

  # A logical predictor with a numeric coding has its mean in both formulas, also if a factor is made from it.
  flagged <- transform(data, flag = seq_len(24) %% 4 == 0)
  object <- suppressWarnings(brma(yi = y, sei = se, mods = ~ z + flag + z:factor(flag), scale = ~ flag, data = flagged, measure = "SMD",
                                  formula_parsing = "R", chains = 1L, sample = 60L, burnin = 50L, adapt = 50L, seed = 1L, silent = TRUE, convergence_checks = NULL))
  own <- rows(object, "z")
  expect_equal(own$grid$flag, rep(.25, 3L))
  expect_equal(own$tau[, 2L], .analysis(object)$draws[, "tau"], tolerance = 1e-10, ignore_attr = TRUE)

  # The settings of the other predictors of an interaction stay as they are.
  object <- suppressWarnings(brma(yi = y, sei = se, mods = ~ age * x, scale = ~ factor(floor(age / 10)) + factor(x > z), data = aged, measure = "SMD",
                                  chains = 1L, sample = 60L, burnin = 50L, adapt = 50L, seed = 1L, silent = TRUE, convergence_checks = NULL))
  own <- rows(object, "age:x")
  expect_equal(own$grid$age, rep(c(21, 51), 3L))
  expect_equal(own$grid$x, rep(rows(object, "x")$grid$x, each = 2L))

  # Functions of a logical predictor at its mean: the same rows as for a predictor of 0 and 1
  numbered <- transform(flagged, flag = as.double(flag))
  for (formulas in list(list(~ z + flag + I(z * flag), ~ 1), list(~ z, ~ z + flag + I(z * flag)), list(~ z + factor(flag), ~ flag),
                        list(~ z + flag + I(z * flag), ~ z + I(z * flag)), list(~ z + I(1 - flag), ~ 1))) {
    both <- lapply(list(flagged, numbered), function(d) {
      rows(suppressWarnings(brma(yi = y, sei = se, mods = formulas[[1L]], scale = formulas[[2L]], data = d, measure = "SMD", formula_parsing = "R",
                                 chains = 1L, sample = 60L, burnin = 50L, adapt = 50L, seed = 1L, silent = TRUE, convergence_checks = NULL)), "z")
    })
    expect_equal(both[[1L]]$mu, both[[2L]]$mu, tolerance = 1e-10)
    expect_equal(both[[1L]]$tau, both[[2L]]$tau, tolerance = 1e-10)
  }

  # The rows of the logical predictor itself, with a function of it in the scale formula
  object <- suppressWarnings(brma(yi = y, sei = se, mods = ~ flag, scale = ~ z + flag + I(z * flag), data = flagged, measure = "SMD", formula_parsing = "R",
                                  chains = 1L, sample = 60L, burnin = 50L, adapt = 50L, seed = 1L, silent = TRUE, convergence_checks = NULL))
  a <- .analysis(object)
  for (formulas in list(list(~ flag, ~ I(z * flag), NULL), list(~ factor(flag), ~ factor(flag), NULL), list(~ z * flag, ~ I(z * flag), NULL),
                        list(~ flag, ~ I(1 - flag), NULL), list(~ flag, ~ I(1 - flag), "R"), list(~ z + flag, ~ z + flag + I(z * flag), "R"))) {
    both <- do.call(brma, c(list(yi = quote(y), sei = quote(se), mods = formulas[[1L]], scale = formulas[[2L]], data = flagged, measure = "SMD", chains = 1L,
                                 sample = 60L, burnin = 50L, adapt = 50L, seed = 1L, silent = TRUE, convergence_checks = NULL),
                            if (!is.null(formulas[[3L]])) list(formula_parsing = formulas[[3L]]))) |> suppressWarnings()
    expect_true(all(is.finite(as.data.frame(summary(marginal_means(both, bf = FALSE)))$PI_0.975)))
    term <- if (identical(formulas[[1L]], ~ factor(flag))) "factor(flag)" else "flag"
    own <- rows(both, term)
    expect_type(own$grid$flag, "logical")
    at <- transform(own$grid, z = mean(data$z))
    expect_equal(unname(own$tau), unname(as.matrix(predict(both, newdata = at, type = "scale"))), tolerance = 1e-10, ignore_attr = TRUE)
  }
  for (value in c(FALSE, TRUE)) {
    expect_equal(as.numeric(.marginal_scale(a, "flag", data.frame(flag = as.double(value)))),
                 as.numeric(as.matrix(predict(object, newdata = data.frame(flag = value, z = mean(data$z)), type = "scale"))), tolerance = 1e-10)
  }

  # Interactions with a factor, and a factor made from two predictors that has no level at their means
  for (formulas in list(list(~ age * f, ~ cut(age, c(0, 30, 65)) + f), list(~ age * f + factor(floor(age / 10)), ~ 1))) {
    object <- suppressWarnings(brma(yi = y, sei = se, mods = formulas[[1L]], scale = formulas[[2L]], data = aged, measure = "SMD", chains = 1L,
                                    sample = 60L, burnin = 50L, adapt = 50L, seed = 1L, silent = TRUE, convergence_checks = NULL))
    own <- rows(object, "age:f")
    expect_equal(own$mu, unname(as.matrix(predict(object, newdata = own$grid, type = "location"))), tolerance = 1e-10, ignore_attr = TRUE)
    expect_equal(own$tau, unname(as.matrix(predict(object, newdata = own$grid, type = "scale"))), tolerance = 1e-10, ignore_attr = TRUE)
  }
  object <- suppressWarnings(brma(yi = y, sei = se, mods = ~ u * age, scale = ~ factor(floor((u + age) / 10)), data = transform(aged, u = rep(c(0, 1), 12)),
                                  measure = "SMD", chains = 1L, sample = 60L, burnin = 50L, adapt = 50L, seed = 1L, silent = TRUE, convergence_checks = NULL))
  expect_true(all(is.finite(rows(object, "u:age")$tau)))

  # One label for rows of two terms at different values: the term decides, not the order.
  close <- transform(data, x = rep(c(.001, .015, .0151, .011, .012, .02, .025, .003), 3))
  object <- suppressWarnings(brma(yi = y, sei = se, mods = ~ factor(x > .015) + cut(x, c(0, .01, .03)), data = close, measure = "SMD", chains = 1L,
                                  sample = 60L, burnin = 50L, adapt = 50L, seed = 1L, silent = TRUE, convergence_checks = NULL))
  terms <- c("factor(x > 0.015)", "cut(x, c(0, 0.01, 0.03))")
  expect_true(all(vapply(terms, function(term) "x[0.015]" %in% rows(object, term)$labels, NA)))
  for (order in list(terms, rev(terms))) {
    means <- marginal_means(object, parameter = order, bf = FALSE)
    expect_error(hypothesis(means, "x[0.015] > 0"), "Select a term with 'parameter'", class = "RoBMA_input_error")
    for (term in terms) {
      own <- rows(object, term)
      tested <- hypothesis(means, "x[0.015] > 0", parameter = term, include_probabilities = TRUE)
      expect_equal(as.data.frame(tested)$posterior_prob_alt, mean(own$mu[, own$labels == "x[0.015]"] > 0))
    }
  }

  # The term does not exclude contrasts with rows of the other terms.
  data$h <- factor(rep(c("u", "v"), 12))
  object <- fit(~ f + h, ~ 1)
  tested <- hypothesis(marginal_means(object, bf = FALSE), "f[a] - h[u] > 0", parameter = "f", include_probabilities = TRUE)
  first <- rows(object, "f")
  other <- rows(object, "h")
  expect_equal(as.data.frame(tested)$posterior_prob_alt, mean(first$mu[, first$labels == "f[a]"] > other$mu[, other$labels == "h[u]"]))

  # Very small values have different labels, which select their rows.
  small <- transform(data, x = x / 1000)
  object <- suppressWarnings(brma(yi = y, sei = se, mods = ~ cut(x, c(0, .001, .003, .05)), data = small, measure = "SMD", chains = 1L,
                                  sample = 60L, burnin = 50L, adapt = 50L, seed = 1L, silent = TRUE, convergence_checks = NULL))
  term <- "cut(x, c(0, 0.001, 0.003, 0.05))"
  own <- rows(object, term)
  expect_false(anyDuplicated(own$labels) > 0L)
  for (i in 1:3) {
    one <- marginal_means(object, parameter = term, levels = i, bf = FALSE)
    expect_equal(as.data.frame(summary(one))$Mean, mean(own$mu[, i]), tolerance = 1e-10)
  }

  # A factor of two columns takes them from the same observed row.
  own <- rows(fit(~ cut(x + z, c(-10, 2, 5, 50)), ~ 1), "cut(x + z, c(-10, 2, 5, 50))")
  value <- cut(data$x + data$z, c(-10, 2, 5, 50))
  expect_equal(own$grid[c("x", "z")], data[match(levels(value), value), c("x", "z")], ignore_attr = "row.names")
  expect_true(all(is.finite(own$mu)))
  # So does its interaction with a factor of one of the columns.
  crossed <- rows(fit(~ cut(g + low, c(0, 4, 9)) * factor(low), ~ 1), "cut(g + low, c(0, 4, 9)):factor(low)")
  expect_identical(crossed$grid$low, c(1, 1, 3, 3))
  expect_identical(crossed$grid$g + crossed$grid$low > 4, c(FALSE, TRUE, FALSE, TRUE))
  expect_true(all(is.finite(crossed$mu)))

  # Other factors are averaged, also those made from another column than the term reads, in both formulas.
  object <- fit(~ x + z + cut(x, c(0, 1, 3, 50)), ~ x + cut(x, c(0, 1, 3, 50)))
  own <- rows(object, "z")
  a <- .analysis(object)
  expect_equal(own$grid$x, rep(mean(data$x), 3L))
  sds <- sapply(c(.5, 2, 5), function(x) {
    row <- BayesTools::bt_design_at(a$scale, data.frame(x = x))[1L, ]
    row[a$scale$terms == "x"] <- 0
    a$draws[, "tau"] * exp(a$draws[, a$scale$ids[-1L]] %*% row[a$scale$ids[-1L]])
  })
  expect_equal(own$tau, matrix(rowMeans(sds), 60L, 3L), tolerance = 1e-10)

  object <- fit(~ z, ~ z + cut(x, c(0, 1, 3, 50)) + f)
  own <- rows(object, "z")
  levels <- expand.grid(x = c(.5, 2, 5), f = c("a", "b", "c"))
  expected <- vapply(own$grid$z, function(z) {
    rowMeans(vapply(seq_len(nrow(levels)), function(i) as.numeric(as.matrix(predict(object, newdata = cbind(levels[i, ], z = z), type = "scale"))), numeric(60)))
  }, numeric(60))
  expect_equal(own$tau, expected, tolerance = 1e-10)
})
