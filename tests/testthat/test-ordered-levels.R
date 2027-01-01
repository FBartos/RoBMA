test_that("random-share ordered level hypotheses, marginal means, and prior display work cleanly", {
  set.seed(123)
  df <- data.frame(
    y = c(rnorm(12, 0.0, 0.25), rnorm(12, 0.1, 0.25), rnorm(12, 0.2, 0.25)),
    se = rep(0.2, 36),
    g = ordered(rep(c("lo", "mid", "hi"), each = 12), levels = c("lo", "mid", "hi")),
    x = rnorm(36)
  )
  fit_flat <- brma(yi = y, sei = se, mods = ~ g, data = df, measure = "SMD",
                   set_contrast_factor_predictors = "cumulative",
                   prior_effect = prior("normal", list(0, 1)),
                   prior_heterogeneity = prior("normal", list(0, 0.5), list(0, Inf)),
                   prior_mods = list(g = BayesTools::prior_ordered(prior("normal", list(0, 0.5)))),
                   chains = 2, sample = 1000, burnin = 500, adapt = 500, seed = 1,
                   silent = TRUE, convergence_checks = NULL)

  h_q <- suppressWarnings(hypothesis(fit_flat, "g[mid] = 0.1", density_method = "qCMDE",
                                     density_control = list(samples = Inf)))
  h_i <- suppressWarnings(hypothesis(fit_flat, "g[mid] = 0.1", density_method = "IWMDE",
                                     density_control = list(samples = Inf)))
  expect_true(is.finite(h_q$BF) && h_q$BF > 0)
  expect_equal(log(h_q$BF), log(h_i$BF), tolerance = 0.1)

  expect_error(hypothesis(fit_flat, "g[mid] = 0", density_method = "qCMDE"),
               class = "BayesTools_infinite_ordinate")
  expect_true(is.finite(hypothesis(fit_flat, "g[mid] > 0")$BF))

  mm_g <- marginal_means(fit_flat, parameter = "g", bf = TRUE,
                         hypothesis_control = list(density_method = "qCMDE", density_control = list(samples = Inf)))
  smm <- suppressWarnings(summary(mm_g))
  expect_true(all(is.finite(smm$BF10)))
  mm_int <- marginal_means(fit_flat, parameter = "intercept", bf = TRUE,
                           hypothesis_control = list(density_method = "qCMDE", density_control = list(samples = Inf)))
  expect_true(is.finite(suppressWarnings(summary(mm_int))$BF10))

  pp_mid <- plot_prior(fit_flat, "g[mid]", as_data = TRUE)
  expect_true(is.data.frame(pp_mid$curves) && all(is.finite(pp_mid$curves$y)))
  expect_no_error(print_prior(fit_flat, "g[mid]", silent = TRUE))
  pp_mm <- suppressWarnings(plot(mm_g, prior = TRUE, as_data = TRUE))
  expect_true(is.data.frame(pp_mm$prior$curves) && all(is.finite(pp_mm$prior$curves$y)))

  # Unshared zero identity: A = 2 > 1 gives exact BF(g[mid] = 0) == BF(g[hi] = 0).
  fit_a2 <- brma(yi = y, sei = se, mods = ~ g, data = df, measure = "SMD",
                 set_contrast_factor_predictors = "cumulative",
                 prior_effect = prior("normal", list(0, 1)),
                 prior_heterogeneity = prior("normal", list(0, 0.5), list(0, Inf)),
                 prior_mods = list(g = BayesTools::prior_ordered(prior("normal", list(0, 0.5)),
                                                                 allocation = list(alpha = c(2, 1)))),
                 chains = 2, sample = 1000, burnin = 500, adapt = 500, seed = 2,
                 silent = TRUE, convergence_checks = NULL)
  h_a2_mid <- suppressWarnings(hypothesis(fit_a2, "g[mid] = 0", density_method = "qCMDE",
                                          density_control = list(samples = Inf)))
  h_a2_hi <- suppressWarnings(hypothesis(fit_a2, "g[hi] = 0", density_method = "qCMDE",
                                         density_control = list(samples = Inf)))
  expect_equal(log(h_a2_mid$BF), log(h_a2_hi$BF), tolerance = 0.06)

  # Regime 2: A = 1 < r (Uniform(1, 2) * Beta(1, 1)) at zero has finite prior density log(2).
  fit_u <- suppressWarnings(brma(yi = y, sei = se, mods = ~ g, data = df, measure = "SMD",
                set_contrast_factor_predictors = "cumulative",
                prior_effect = prior("normal", list(0, 1)),
                prior_heterogeneity = prior("normal", list(0, 0.5), list(0, Inf)),
                prior_mods = list(g = BayesTools::prior_ordered(prior("uniform", list(1, 2)))),
                chains = 2, sample = 800, burnin = 400, adapt = 500, seed = 3,
                silent = TRUE, convergence_checks = NULL))
  h_u0 <- suppressWarnings(hypothesis(fit_u, "g[mid] = 0", density_method = "qCMDE", include_densities = TRUE))
  expect_equal(h_u0$prior_density, log(2), tolerance = 1e-10)
  expect_true(is.finite(h_u0$BF) && h_u0$BF > 0)

  # Scale-side ordered factor uses scale design rather than location design.
  fit_sc <- suppressWarnings(brma(yi = y, sei = se, mods = ~ 1, scale = ~ g, data = df, measure = "SMD",
                 set_contrast_factor_predictors = "cumulative",
                 prior_effect = prior("normal", list(0, 1)),
                 prior_heterogeneity = prior("normal", list(0, 0.5), list(0, Inf)),
                 prior_scale = list(g = BayesTools::prior_ordered(prior("normal", list(0, 0.5)))),
                 chains = 2, sample = 800, burnin = 400, adapt = 500, seed = 4,
                 silent = TRUE, convergence_checks = NULL))
  h_sc <- suppressWarnings(hypothesis(fit_sc, "g[mid] = 0.1", component = "scale", density_method = "qCMDE"))
  expect_true(is.finite(h_sc$BF) && h_sc$BF > 0)
})

test_that("printed interaction labels and AsIs numeric columns work in brma and hypothesis", {
  set.seed(21)
  df <- data.frame(
    y = rnorm(24, 0.2, 0.3),
    se = rep(0.2, 24),
    f = factor(rep(c("a", "b"), 12)),
    g = factor(rep(c("u", "v"), each = 12)),
    x = I(rnorm(24))
  )
  fit <- brma(yi = y, sei = se, mods = ~ f * x + f * g, data = df, measure = "SMD",
              chains = 2, sample = 400, burnin = 200, adapt = 200, seed = 1,
              silent = TRUE, convergence_checks = NULL)
  h1 <- suppressWarnings(hypothesis(fit, "f[b]:x = 0", density_method = "KDE"))
  h2 <- suppressWarnings(hypothesis(fit, "`(mu) f[b]:x` = 0", density_method = "KDE"))
  h3 <- suppressWarnings(hypothesis(fit, "f[b]:g[v] = 0", density_method = "KDE"))
  h_all <- suppressWarnings(hypothesis(fit, "`(mu) f:x` = 0", density_method = "KDE"))
  expect_equal(h1$BF, h2$BF, tolerance = 1e-12)
  expect_true(is.finite(h3$BF))
  row_b <- which(is.finite(h_all$BF))
  expect_length(row_b, 1L)
  expect_equal(h_all$BF[row_b], h1$BF, tolerance = 1e-12)
  h_replay <- suppressWarnings(hypothesis(fit, h_all$Null[row_b], density_method = "KDE"))
  expect_equal(h_replay$BF, h1$BF, tolerance = 1e-12)
})

test_that("ordered posterior ordinates handle gated point offsets, two-sided Regime 2 limits, shared zero boundaries, and fixed nonzero totals", {
  d <- data.frame(g = ordered(rep(letters[1:3], 4L)), y = rep(c(0.1, 0.2, 0.3), 4L), se = 0.6)

  # 1. Gated point offset varies by row -> exact match against analytic conditional Gaussian
  fit_gp <- suppressWarnings(BMA(yi = y, sei = se, mods = ~ g, data = d, measure = "SMD",
                set_contrast_factor_predictors = "cumulative",
                prior_mods = list(g = BayesTools::prior_ordered(prior("normal", list(0, 0.5)),
                                                                list(alpha = c(2, 1)))),
                prior_effect = prior("point", list(0.5)),
                seed = 12, chains = 1, sample = 400, adapt = 400, burnin = 100,
                silent = TRUE, convergence_checks = NULL))
  a_gp <- fit_gp$analysis
  Z <- a_gp$draws[a_gp$fit$events[, "g"], , drop = FALSE]
  b <- Z[, "mu_intercept"]; u <- Z[, "ordered_share_1[1]"]; v <- Z[, "tau"]^2 + 0.6^2
  vT <- 1 / (4 + 4 * (1 + u^2) / v)
  muT <- vT * 4 * ((0.3 - b) + u * (0.2 - b)) / v
  ref_gp <- sum(stats::dnorm((0.45 - b) / u, muT, sqrt(vT)) / u) / nrow(a_gp$draws)
  h_gp <- suppressWarnings(hypothesis(fit_gp, "intercept + g[b] = 0.45", include_densities = TRUE,
                                      conditional = FALSE, density_control = list(samples = Inf)))
  expect_equal(h_gp$posterior_density, ref_gp, tolerance = 1e-6)

  # 2. Symmetric Regime 2 moment prior matches analytic zero ordinate; asymmetric data refuses
  d_sym <- data.frame(g = ordered(rep(letters[1:3], 4L)), y = 0, se = 0.5)
  fit_m <- brma(yi = y, sei = se, mods = ~ g, data = d_sym, measure = "SMD",
                set_contrast_factor_predictors = "cumulative",
                prior_mods = list(g = BayesTools::prior_ordered(prior("moment", list(tau = 0.04)))),
                prior_heterogeneity = prior("point", list(0)),
                prior_effect = prior("point", list(0)),
                seed = 124L, chains = 2L, sample = 1500L, adapt = 500L, burnin = 200L,
                silent = TRUE, convergence_checks = NULL)
  truth_prior <- sqrt(25 / (2 * pi))
  truth_post <- sqrt(57 / (2 * pi))
  for (meth in c("qCMDE", "IWMDE")) {
    hm <- suppressWarnings(hypothesis(fit_m, "g[b] = 0", density_method = meth,
                                      include_densities = TRUE, density_control = list(samples = Inf)))
    expect_equal(hm$prior_density, truth_prior, tolerance = 1e-4)
    expect_equal(hm$posterior_density, truth_post, tolerance = 0.25)
  }
  d_asym <- data.frame(g = ordered(rep(letters[1:3], 4L)), y = rep(c(0, 0.5, 1.0), 4L), se = 0.3)
  fit_ma <- suppressWarnings(brma(yi = y, sei = se, mods = ~ g, data = d_asym, measure = "SMD",
                 set_contrast_factor_predictors = "cumulative",
                 prior_mods = list(g = BayesTools::prior_ordered(prior("moment", list(tau = 0.25)))),
                 prior_heterogeneity = prior("point", list(0)),
                 prior_effect = prior("point", list(0)),
                 seed = 124L, chains = 2L, sample = 600L, adapt = 300L, burnin = 150L,
                 silent = TRUE, convergence_checks = NULL))
  expect_error(hypothesis(fit_ma, "g[b] = 0"), "unequal left and right limits")

  # 3. Shared ordered terms with flat allocation refuse infinite zero ordinate
  d_sh <- data.frame(g = ordered(rep(letters[1:3], 8L)), x = rep(c(-1, 1), 12L),
                     y = rep(c(0.1, 0.2, 0.3), 8L), se = 0.2)
  l_sh <- BayesTools::prior_ordered(prior("normal", list(0, 0.25)), list(alpha = c(1, 1)), id = "sh")
  fit_sh <- suppressWarnings(brma(yi = y, sei = se, mods = ~ g * x, data = d_sh, measure = "SMD",
                                  set_contrast_factor_predictors = "cumulative",
                                  standardize_continuous_predictors = FALSE,
                                  prior_mods = list(g = l_sh, "g:x" = l_sh, x = prior("normal", list(0, 0.5))),
                                  prior_heterogeneity = prior("point", list(0)),
                                  seed = 124L, chains = 1L, sample = 300L, adapt = 300L, burnin = 150L,
                                  silent = TRUE, convergence_checks = NULL))
  expect_error(hypothesis(fit_sh, "g[b] + g[b]:x = 0"), class = "BayesTools_infinite_ordinate")

  # 4. Fixed nonzero ordered total supports pure share-chart ordinates and marginal_means(bf = TRUE)
  fit_fix <- suppressWarnings(brma(yi = y, sei = se, mods = ~ g, data = d, measure = "SMD",
                  set_contrast_factor_predictors = "cumulative",
                  prior_mods = list(g = BayesTools::prior_ordered(prior("point", list(0.5)))),
                  prior_effect = prior("normal", list(0, 1)),
                  prior_heterogeneity = prior("point", list(0)),
                  seed = 12, chains = 1, sample = 400, adapt = 400, burnin = 100,
                  silent = TRUE, convergence_checks = NULL))
  for (meth in c("qCMDE", "IWMDE")) {
    hf <- suppressWarnings(hypothesis(fit_fix, "g[b] = 0.25", density_method = meth,
                                      include_densities = TRUE))
    expect_equal(hf$prior_density, 2, tolerance = 1e-10)
    expect_true(is.finite(hf$posterior_density) && hf$posterior_density > 0)
    mm_fix <- suppressWarnings(summary(marginal_means(fit_fix, parameter = "g", bf = TRUE,
                                                      hypothesis_control = list(density_method = meth))))
    expect_true(length(mm_fix$BF10) == 3L && all(is.finite(mm_fix$BF10)))
  }

  # 5. Gated BMA gamma(2, 1) ordered factor at zero handles conditional continuous component cleanly
  fit_g2 <- suppressWarnings(BMA(yi = y, sei = se, mods = ~ g, data = d, measure = "SMD",
                set_contrast_factor_predictors = "cumulative",
                prior_mods = list(g = BayesTools::prior_ordered(prior("gamma", list(2, 1)))),
                prior_heterogeneity = prior("point", list(0)),
                prior_effect = prior("point", list(0)),
                seed = 12, chains = 1, sample = 400, adapt = 400, burnin = 100,
                silent = TRUE, convergence_checks = NULL))
  hg2 <- suppressWarnings(hypothesis(fit_g2, "g[b] = 0", conditional = TRUE, include_densities = TRUE))
  expect_equal(hg2$prior_density, 1, tolerance = 1e-10)
  expect_true(is.finite(hg2$posterior_density) && hg2$posterior_density > 0)

  # 6. Near-singular Gamma(1.01, 1) and shared Beta(1.01, 1) avoid infinite-variance bias
  fit_g101 <- suppressWarnings(brma(yi = y, sei = se, mods = ~ g, data = d_sym, measure = "SMD",
                set_contrast_factor_predictors = "cumulative",
                prior_mods = list(g = BayesTools::prior_ordered(prior("gamma", list(1.01, 1)))),
                prior_heterogeneity = prior("point", list(0)),
                prior_effect = prior("point", list(0)),
                seed = 124L, chains = 1L, sample = 800L, adapt = 400L, burnin = 150L,
                silent = TRUE, convergence_checks = NULL))
  hg101 <- hypothesis(fit_g101, "g[b] = 0", density_method = "qCMDE",
                      include_densities = TRUE, density_control = list(samples = Inf))
  expect_equal(hg101$prior_density, 100, tolerance = 1e-8)
  expect_equal(hg101$posterior_density, 431.5278, tolerance = 20)
  expect_lt(hg101$BF, 0.3)

  l_101 <- BayesTools::prior_ordered(prior("normal", list(0, 0.25)), list(alpha = c(1.01, 1)), id = "sh")
  d_sh0 <- data.frame(g = ordered(rep(letters[1:3], 8L)), x = rep(c(-1, 1), 12L), y = 0, se = 0.2)
  fit_sh101 <- suppressWarnings(brma(yi = y, sei = se, mods = ~ g * x, data = d_sh0, measure = "SMD",
                 set_contrast_factor_predictors = "cumulative", standardize_continuous_predictors = FALSE,
                 prior_mods = list(g = l_101, "g:x" = l_101, x = prior("point", list(0))),
                 prior_effect = prior("point", list(0)), prior_heterogeneity = prior("point", list(0)),
                 seed = 124L, chains = 1L, sample = 600L, adapt = 300L, burnin = 150L,
                 silent = TRUE, convergence_checks = NULL))
  hsh101 <- hypothesis(fit_sh101, "g[b] + g[b]:x = 0", density_method = "qCMDE",
                       include_densities = TRUE, density_control = list(samples = Inf))
  expect_equal(hsh101$prior_density, stats::dnorm(0, 0, sqrt(2) * 0.25) * 1.01 / 0.01, tolerance = 1e-6)
  expect_equal(hsh101$posterior_density, 525.802, tolerance = 25)
  expect_lt(hsh101$BF, 0.3)

  # 7. BMA fixed-total marginal_means under qCMDE/IWMDE and prior overlay plot
  fit_bma_fix <- suppressWarnings(BMA(yi = y, sei = se, mods = ~ g, data = d, measure = "SMD",
                   set_contrast_factor_predictors = "cumulative",
                   prior_mods = list(g = BayesTools::prior_ordered(prior("point", list(0.5)))),
                   prior_effect = prior("normal", list(0, 1)),
                   prior_heterogeneity = prior("point", list(0)),
                   seed = 12, chains = 1, sample = 400, adapt = 400, burnin = 100,
                   silent = TRUE, convergence_checks = NULL))
  mm_bf_q <- suppressWarnings(summary(marginal_means(fit_bma_fix, parameter = "g", levels = "b",
                                                     bf = TRUE,
                                                     hypothesis_control = list(hypothesis = ". = 0.25", density_method = "qCMDE"))))
  mm_bf_i <- suppressWarnings(summary(marginal_means(fit_bma_fix, parameter = "g", levels = "b",
                                                     bf = TRUE,
                                                     hypothesis_control = list(hypothesis = ". = 0.25", density_method = "IWMDE"))))
  expect_true(length(mm_bf_q$BF10) == 1L && is.finite(mm_bf_q$BF10) &&
              length(mm_bf_i$BF10) == 1L && is.finite(mm_bf_i$BF10))
  expect_equal(log(mm_bf_q$BF10), log(mm_bf_i$BF10), tolerance = 0.15)
  pp_bma <- plot(marginal_means(fit_bma_fix, parameter = "g", levels = "b", bf = FALSE),
                 prior = TRUE, as_data = TRUE)
  expect_true(is.data.frame(pp_bma$prior$curves) && nrow(pp_bma$prior$curves) > 0L)

  # 8. Mixed-sign 2*g[b]-g[c]=0, 3-share g[b]+g[c]=0, and fixed-total 3-share g[b]+g[c]=0.5
  fit_ms <- suppressWarnings(brma(yi = y, sei = se, mods = ~ g, data = d, measure = "SMD",
              set_contrast_factor_predictors = "cumulative",
              prior_mods = list(g = BayesTools::prior_ordered(prior("uniform", list(1, 2)))),
              prior_effect = prior("point", list(0)), prior_heterogeneity = prior("point", list(0)),
              seed = 12, chains = 1, sample = 400, adapt = 300, burnin = 100,
              silent = TRUE, convergence_checks = NULL))
  hms <- suppressWarnings(hypothesis(fit_ms, "2*g[b] - g[c] = 0", density_method = "qCMDE",
                                     include_densities = TRUE))
  expect_equal(hms$prior_density, log(2) / 2, tolerance = 1e-10)
  expect_true(is.finite(hms$posterior_density) && hms$posterior_density > 0)

  d4 <- data.frame(g = ordered(rep(letters[1:4], 3L)), y = rep(c(0, 0.1, 0.2, 0.3), 3L), se = 0.3)
  fit_4n <- suppressWarnings(brma(yi = y, sei = se, mods = ~ g, data = d4, measure = "SMD",
              set_contrast_factor_predictors = "cumulative",
              prior_mods = list(g = BayesTools::prior_ordered(prior("normal", list(0, 0.5)))),
              prior_effect = prior("point", list(0)), prior_heterogeneity = prior("point", list(0)),
              seed = 12, chains = 1, sample = 400, adapt = 300, burnin = 100,
              silent = TRUE, convergence_checks = NULL))
  h4n <- suppressWarnings(hypothesis(fit_4n, "g[b] + g[c] = 0", density_method = "qCMDE",
                                     include_densities = TRUE))
  expect_equal(h4n$prior_density, stats::dnorm(0, 0, 0.5) * 2 * log(2), tolerance = 1e-10)
  expect_true(is.finite(h4n$posterior_density) && h4n$posterior_density > 0)

  fit_4p <- suppressWarnings(brma(yi = y, sei = se, mods = ~ g, data = d4, measure = "SMD",
              set_contrast_factor_predictors = "cumulative",
              prior_mods = list(g = BayesTools::prior_ordered(prior("point", list(0.5)))),
              prior_effect = prior("point", list(0)), prior_heterogeneity = prior("point", list(0)),
              seed = 12, chains = 1, sample = 400, adapt = 300, burnin = 100,
              silent = TRUE, convergence_checks = NULL))
  h4p <- suppressWarnings(hypothesis(fit_4p, "g[b] + g[c] = 0.5", density_method = "qCMDE",
                                     include_densities = TRUE))
  expect_equal(h4p$prior_density, 2, tolerance = 1e-10)
  expect_true(is.finite(h4p$posterior_density) && h4p$posterior_density > 0)

  # 9. Informative-data Gamma(1.1, 1) joint (T, U) integration avoids concentrated-share regression (P1.1)
  d_g11 <- data.frame(g = ordered(rep(letters[1:3], each = 4L)),
                      y = rep(c(0, 0, 1), each = 4L), se = 0.1)
  fit_g11 <- suppressWarnings(brma(yi = y, sei = se, mods = ~ g, data = d_g11, measure = "SMD",
               set_contrast_factor_predictors = "cumulative",
               prior_mods = list(g = BayesTools::prior_ordered(prior("gamma", list(1.1, 1)), list(alpha = c(1, 1)))),
               prior_effect = prior("point", list(0)), prior_heterogeneity = prior("point", list(0)),
               seed = 124, chains = 2, sample = 300, adapt = 500, burnin = 100,
               silent = TRUE, convergence_checks = NULL))
  hg11_q <- suppressWarnings(hypothesis(fit_g11, "g[b] = 0", density_method = "qCMDE",
                                        density_control = list(samples = Inf), include_densities = TRUE))
  hg11_i <- suppressWarnings(hypothesis(fit_g11, "g[b] = 0", density_method = "IWMDE",
                                        density_control = list(samples = Inf), include_densities = TRUE))
  expect_equal(hg11_q$posterior_density, 15.9576912, tolerance = 1e-4)
  expect_equal(hg11_i$posterior_density, 15.9576912, tolerance = 1e-4)
  expect_equal(hg11_q$BF, 0.6266571, tolerance = 1e-4)

  # 10. BMA with gated Normal intercept + Beta(1.01, 1) ordered share (P1.2A)
  d_bz <- data.frame(g = ordered(rep(letters[1:3], each = 4L)), y = rep(0, 12L), se = 0.5)
  fit_bz <- suppressWarnings(BMA(yi = y, sei = se, mods = ~ g, data = d_bz, measure = "SMD",
               set_contrast_factor_predictors = "cumulative",
               prior_mods = list(g = BayesTools::prior_ordered(prior("normal", list(0, 0.5)), list(alpha = c(1.01, 1)))),
               prior_effect = prior("normal", list(0, 0.5)), prior_effect_null = prior("point", list(0)),
               prior_heterogeneity = prior("point", list(0)),
               seed = 12, chains = 2, sample = 1000, adapt = 500, burnin = 200,
               silent = TRUE, convergence_checks = NULL))
  hbz <- suppressWarnings(hypothesis(fit_bz, "intercept + g[b] = 0", density_method = "qCMDE",
                                     density_control = list(samples = Inf), include_densities = TRUE))
  expect_equal(hbz$prior_density, 27.36229, tolerance = 1e-3)
  expect_true(hbz$BF < 0.4 && hbz$BF > 0.15)
  expect_equal(density_diagnostics(hbz)$evaluated_rows, density_diagnostics(hbz)$eligible_rows)

  # 11. Nonproportional shared-simplex contrast g[b] + g[c]:x - g[b]:x = 0 (P1.2B)
  d_sz <- data.frame(g = ordered(rep(letters[1:4], 8L)), x = rep(rep(c(-1, 1), each = 4L), 4L),
                     y = rep(0, 32L), se = 0.2)
  p_sz <- BayesTools::prior_ordered(prior("normal", list(0, 0.25)), list(alpha = c(0.5, 0.51, 1)), id = "sh")
  fit_sz <- suppressWarnings(brma(yi = y, sei = se, mods = ~ g * x, data = d_sz, measure = "SMD",
               set_contrast_factor_predictors = "cumulative",
               standardize_continuous_predictors = FALSE,
               prior_mods = list(x = prior("point", list(0)), g = p_sz, "g:x" = p_sz),
               prior_effect = prior("point", list(0)), prior_heterogeneity = prior("point", list(0)),
               seed = 12, chains = 2, sample = 600, adapt = 500, burnin = 200,
               silent = TRUE, convergence_checks = NULL))
  hsz_q <- suppressWarnings(hypothesis(fit_sz, "g[b] + g[c]:x - g[b]:x = 0", density_method = "qCMDE",
                                       density_control = list(samples = Inf), include_densities = TRUE))
  hsz_i <- suppressWarnings(hypothesis(fit_sz, "g[b] + g[c]:x - g[b]:x = 0", density_method = "IWMDE",
                                       density_control = list(samples = Inf), include_densities = TRUE))
  expect_equal(hsz_q$prior_density, 190.38914, tolerance = 1e-3)
  expect_true(hsz_q$BF > 0.12 && hsz_q$BF < 0.35)
  expect_equal(hsz_q$posterior_density, hsz_i$posterior_density, tolerance = 1e-6)

  # 12. Two-sided unequal-limits disagreement uses exact separate batch/between variances (P1.3)
  d_pr <- data.frame(g = ordered(rep(letters[1:3], 4L)),
                     y = rep(c(0, 0, 0.05), 4L), se = 0.5)
  fit_pr <- suppressWarnings(brma(yi = y, sei = se, mods = ~ g, data = d_pr, measure = "SMD",
               set_contrast_factor_predictors = "cumulative",
               prior_mods = list(g = BayesTools::prior_ordered(prior("moment", list(tau = 0.04)), list(alpha = c(1, 1)))),
               prior_effect = prior("point", list(0)), prior_heterogeneity = prior("point", list(0)),
               seed = 21, chains = 2, sample = 500, adapt = 1000, burnin = 250,
               silent = TRUE, convergence_checks = NULL))
  expect_error(suppressWarnings(hypothesis(fit_pr, "g[b] = 0", density_method = "qCMDE",
                                           density_control = list(samples = Inf))),
               class = "RoBMA_density_ordinate_error")

  # 13. Unified single-call mixed BMA diagnostics and budget (P2.1)
  h_fix_all <- suppressWarnings(hypothesis(fit_bma_fix, "intercept + g[b] = 0.25", density_method = "qCMDE",
                                           density_control = list(samples = Inf), include_densities = TRUE))
  h_fix_50 <- suppressWarnings(hypothesis(fit_bma_fix, "intercept + g[b] = 0.25", density_method = "qCMDE",
                                          density_control = list(samples = 50), include_densities = TRUE))
  d_all <- density_diagnostics(h_fix_all)
  d_50 <- density_diagnostics(h_fix_50)
  expect_equal(d_all$evaluated_rows, d_all$eligible_rows)
  expect_true(isTRUE(d_all$all_rows_used))
  expect_equal(d_all$active_mass_relative_mcse, 0)
  # draws with and without the gated offset, 50 of each
  expect_equal(d_50$evaluated_rows, 100L)
  expect_equal(d_50$finite_terms, 100L)
  expect_equal(d_50$sampling_uncertainty_type, "finite_population_stratified")

  # 14. Bounded Beta-product endpoint posterior for qCMDE and IWMDE (P2.4)
  fit_ep <- suppressWarnings(brma(yi = y, sei = se, mods = ~ g, data = d, measure = "SMD",
               set_contrast_factor_predictors = "cumulative",
               prior_mods = list(g = BayesTools::prior_ordered(prior("beta", list(1.5, 0.5)), list(alpha = c(1, 0.5)))),
               prior_effect = prior("point", list(0)), prior_heterogeneity = prior("point", list(0)),
               seed = 12, chains = 1, sample = 300, adapt = 300, burnin = 100,
               silent = TRUE, convergence_checks = NULL))
  hep_q <- suppressWarnings(hypothesis(fit_ep, "g[b] = 1", density_method = "qCMDE",
                                       density_control = list(samples = Inf), include_densities = TRUE))
  hep_i <- suppressWarnings(hypothesis(fit_ep, "g[b] = 1", density_method = "IWMDE",
                                       density_control = list(samples = Inf), include_densities = TRUE))
  expect_equal(hep_q$prior_density, 1, tolerance = 1e-8)
  expect_true(is.finite(hep_q$posterior_density) && hep_q$posterior_density > 0)
  expect_equal(hep_q$posterior_density, hep_i$posterior_density, tolerance = 1e-6)

  # 15. Finite 3-component zero ordinates: mixed-sign and onesign A = 1 (P2.6)
  fit_z3 <- suppressWarnings(brma(yi = y, sei = se, mods = ~ g, data = d4, measure = "SMD",
               set_contrast_factor_predictors = "cumulative",
               prior_mods = list(g = BayesTools::prior_ordered(prior("uniform", list(1, 2)), list(alpha = c(0.55, 1, 0.55)))),
               prior_effect = prior("point", list(0)), prior_heterogeneity = prior("point", list(0)),
               seed = 12, chains = 1, sample = 300, adapt = 300, burnin = 100,
               silent = TRUE, convergence_checks = NULL))
  hz3 <- suppressWarnings(hypothesis(fit_z3, "g[d] - g[c] - g[b] = 0", density_method = "qCMDE",
                                     density_control = list(samples = Inf), include_densities = TRUE))
  expect_true(is.finite(hz3$posterior_density) && hz3$posterior_density > 0)

  fit_z3a1 <- suppressWarnings(brma(yi = y, sei = se, mods = ~ g, data = d4, measure = "SMD",
               set_contrast_factor_predictors = "cumulative",
               prior_mods = list(g = BayesTools::prior_ordered(prior("uniform", list(1, 2)), list(alpha = c(0.5, 0.5, 1)))),
               prior_effect = prior("point", list(0)), prior_heterogeneity = prior("point", list(0)),
               seed = 12, chains = 1, sample = 300, adapt = 300, burnin = 100,
               silent = TRUE, convergence_checks = NULL))
  hz3a1 <- suppressWarnings(hypothesis(fit_z3a1, "g[b] + g[c] = 0", density_method = "qCMDE",
                                       density_control = list(samples = Inf), include_densities = TRUE))
  expect_true(is.finite(hz3a1$posterior_density) && hz3a1$posterior_density > 0)

  # 16. Shared fixed nonzero totals: g[b] + g[b]:x = 0.5 matches 2*g[b] = 0.5 (P2.7)
  d_sf <- data.frame(g = ordered(rep(letters[1:3], 2L)), x = rep(c(-1, 1), each = 3L),
                     y = c(0, 0.1, 0.2, 0, 0.2, 0.4), se = 0.3)
  p_sf <- BayesTools::prior_ordered(prior("point", list(0.5)), list(alpha = c(1, 1)), id = "sh")
  fit_sf <- suppressWarnings(brma(yi = y, sei = se, mods = ~ g * x, data = d_sf, measure = "SMD",
               set_contrast_factor_predictors = "cumulative",
               standardize_continuous_predictors = FALSE,
               prior_mods = list(x = prior("point", list(0)), g = p_sf, "g:x" = p_sf),
               prior_effect = prior("point", list(0)), prior_heterogeneity = prior("point", list(0)),
               seed = 12, chains = 1, sample = 300, adapt = 300, burnin = 100,
               silent = TRUE, convergence_checks = NULL))
  hsf1 <- suppressWarnings(hypothesis(fit_sf, "g[b] + g[b]:x = 0.5", density_method = "qCMDE",
                                      density_control = list(samples = Inf), include_densities = TRUE))
  hsf2 <- suppressWarnings(hypothesis(fit_sf, "2*g[b] = 0.5", density_method = "qCMDE",
                                      density_control = list(samples = Inf), include_densities = TRUE))
  expect_equal(hsf1$posterior_density, hsf2$posterior_density, tolerance = 1e-10)
  expect_equal(hsf1$BF, hsf2$BF, tolerance = 1e-10)
})

test_that("ordered posterior ordinates handle rescaling, near-one inverse share, scalar mixtures, gated offsets, mixed-sign Gamma, and plot endpoints", {
  # P1.1: Contrast rescaling invariance on bounded Uniform(0,1) total at zero (exact independent reference)
  d_u <- data.frame(g = ordered(letters[1:3]), y = c(0, 0.15, 0.27), se = 0.3)
  fit_u <- suppressWarnings(brma(yi = y, sei = se, mods = ~ g, data = d_u, measure = "SMD",
                set_contrast_factor_predictors = "cumulative",
                prior_mods = list(g = BayesTools::prior_ordered(prior("uniform", list(0, 1)), list(alpha = c(2, 1)))),
                prior_effect = prior("point", list(0)), prior_heterogeneity = prior("point", list(0)),
                seed = 124, chains = 1, sample = 300, adapt = 300, burnin = 100,
                silent = TRUE, convergence_checks = NULL))
  L_u <- function(t, u) stats::dnorm(0.15, u * t, 0.3) * stats::dnorm(0.27, t, 0.3)
  den_u <- stats::integrate(function(u) {
    vapply(u, function(v) stats::integrate(function(t) 2 * v * L_u(t, v), 0, 1, rel.tol = 1e-10)$value, numeric(1))
  }, 0, 1, rel.tol = 1e-10)$value
  ref_post_u <- 2 * L_u(0, 0) / den_u
  for (meth in c("qCMDE", "IWMDE")) {
    h1 <- suppressWarnings(hypothesis(fit_u, "g[b] = 0", density_method = meth,
                                      density_control = list(samples = Inf), include_densities = TRUE))
    h5 <- suppressWarnings(hypothesis(fit_u, "5*g[b] = 0", density_method = meth,
                                      density_control = list(samples = Inf), include_densities = TRUE))
    expect_equal(h1$posterior_density, ref_post_u, tolerance = 1e-5)
    expect_equal(h5$posterior_density * 5, h1$posterior_density, tolerance = 1e-10)
    expect_equal(h5$BF, h1$BF, tolerance = 1e-10)
    expect_equal(density_diagnostics(h5)$finite_terms, density_diagnostics(h1)$finite_terms)
  }

  # P1.2: Near-one inverse-share quadrature (A - 1 = 0.001) retains full unit mass and matches exact integral
  bn <- BayesTools::bt_beta_quad_nodes(0.001, 1, n_gl = 16L)
  expect_equal(sum(bn$w), 1, tolerance = 1e-12)
  expect_lt(bn$mass_error, 1e-12)
  d_t <- data.frame(g = ordered(rep(letters[1:3], 8L)), x = rep(c(-1, 1), 12L),
                    y = rep(c(0, 0, 0.18), 8L), se = 0.2)
  p_t <- BayesTools::prior_ordered(prior("normal", list(0, 0.25)), list(alpha = c(1.001, 1)), id = "sh")
  fit_t <- suppressWarnings(brma(yi = y, sei = se, mods = ~ g * x, data = d_t, measure = "SMD",
                set_contrast_factor_predictors = "cumulative", standardize_continuous_predictors = FALSE,
                prior_mods = list(g = p_t, "g:x" = p_t, x = prior("point", list(0))),
                prior_effect = prior("point", list(0)), prior_heterogeneity = prior("point", list(0)),
                seed = 12, chains = 2, sample = 600, adapt = 600, burnin = 200,
                silent = TRUE, convergence_checks = NULL))
  P_t <- function(u) 216 + 200 * u^2
  num_t <- stats::integrate(function(s) {
    u <- s^(1 / 0.001)
    (1.001 / 0.001) * (16 / sqrt(4 * pi * P_t(u))) * exp(36^2 / (4 * P_t(u)))
  }, 0, 1, rel.tol = 1e-9)$value
  den_t <- stats::integrate(function(u) {
    stats::dbeta(u, 1.001, 1) * (16 / P_t(u)) * exp(36^2 / (2 * P_t(u)))
  }, 0, 1, rel.tol = 1e-9)$value
  ref_post_t <- num_t / den_t
  ht_q <- suppressWarnings(hypothesis(fit_t, "g[b] + g[b]:x = 0", density_method = "qCMDE",
                                      density_control = list(samples = Inf), include_densities = TRUE))
  ht_i <- suppressWarnings(hypothesis(fit_t, "g[b] + g[b]:x = 0", density_method = "IWMDE",
                                      density_control = list(samples = Inf), include_densities = TRUE))
  expect_equal(ht_q$posterior_density, ref_post_t, tolerance = 0.03)
  expect_equal(ht_i$posterior_density, ht_q$posterior_density, tolerance = 1e-6)
  expect_lt(ht_q$BF, 0.70)

  # P1.3: Point component inside scalar bt_mixture routes to ordered-only integration
  d_mix <- data.frame(g = ordered(rep(letters[1:3], 4L)), y = 0, se = 0.5)
  fit_mix <- suppressWarnings(brma(yi = y, sei = se, mods = ~ g, data = d_mix, measure = "SMD",
                set_contrast_factor_predictors = "cumulative",
                prior_mods = list(g = BayesTools::prior_ordered(prior("normal", list(0, 0.5)), list(alpha = c(1.01, 1)))),
                prior_effect = BayesTools::bt_mixture(list(prior("point", list(0)), prior("normal", list(0, 0.5)))),
                prior_heterogeneity = prior("point", list(0)), seed = 124,
                chains = 2, sample = 800, adapt = 800, burnin = 200,
                silent = TRUE, convergence_checks = NULL))
  hm_q <- suppressWarnings(hypothesis(fit_mix, "intercept + g[b] = 0", density_method = "qCMDE",
                                      density_control = list(samples = Inf), include_densities = TRUE))
  hm_i <- suppressWarnings(hypothesis(fit_mix, "intercept + g[b] = 0", density_method = "IWMDE",
                                      density_control = list(samples = Inf), include_densities = TRUE))
  # Independent exact posterior density ~ 146.9, BF10 ~ 0.277 (vs broken 12.9 / BF10 3.16)
  expect_true(hm_q$posterior_density > 110 && hm_q$posterior_density < 190)
  expect_equal(hm_i$posterior_density, hm_q$posterior_density, tolerance = 0.02)
  expect_lt(hm_q$BF, 0.40)

  # P1.4: Gated deterministic point offsets partition cleanly into boundary and interior branches
  d_g <- data.frame(g = ordered(rep(letters[1:3], 4L)), y = rep(c(0, 0.7, 0.9), 4L), se = 0.6)
  fit_gg <- suppressWarnings(BMA(yi = y, sei = se, mods = ~ g, data = d_g, measure = "SMD",
                set_contrast_factor_predictors = "cumulative",
                prior_mods = list(g = BayesTools::prior_ordered(prior("gamma", list(2, 1)), list(alpha = c(1, 1)))),
                prior_effect = prior("point", list(0.1)), prior_heterogeneity = prior("point", list(0)),
                seed = 12, chains = 2, sample = 600, adapt = 600, burnin = 200,
                silent = TRUE, convergence_checks = NULL))
  for (meth in c("qCMDE", "IWMDE")) {
    hgg <- suppressWarnings(hypothesis(fit_gg, "intercept + g[b] = 0", density_method = meth,
                                       density_control = list(samples = Inf), include_densities = TRUE))
    expect_equal(hgg$posterior_density, 0.07177, tolerance = 0.15)
    expect_gt(hgg$BF, 3.5)
  }
  fit_gb <- suppressWarnings(BMA(yi = y, sei = se, mods = ~ g, data = d_g, measure = "SMD",
                set_contrast_factor_predictors = "cumulative",
                prior_mods = list(g = BayesTools::prior_ordered(prior("beta", list(1.5, 0.5)), list(alpha = c(1, 0.5)))),
                prior_effect = prior("point", list(0.1)), prior_heterogeneity = prior("point", list(0)),
                seed = 12, chains = 2, sample = 600, adapt = 600, burnin = 200,
                silent = TRUE, convergence_checks = NULL))
  for (meth in c("qCMDE", "IWMDE")) {
    hgb <- suppressWarnings(hypothesis(fit_gb, "intercept + g[b] = 1", density_method = meth,
                                       density_control = list(samples = Inf), include_densities = TRUE))
    expect_true(hgb$posterior_density > 0.85 && hgb$posterior_density < 1.25)
    expect_lt(hgb$BF, 0.85)
  }

  # P2.1: BMA independently gated shared-simplex totals recompute active geometry per branch
  d_sa <- data.frame(g = ordered(rep(letters[1:4], 8L)), x = rep(rep(c(-1, 1), each = 4L), 4L),
                     y = 0, se = 0.2)
  p_sa <- BayesTools::prior_ordered(prior("normal", list(0, 0.25)), list(alpha = c(1.01, 1.01, 1)), id = "sh")
  fit_sa <- suppressWarnings(BMA(yi = y, sei = se, mods = ~ g * x, data = d_sa, measure = "SMD",
                set_contrast_factor_predictors = "cumulative", standardize_continuous_predictors = FALSE,
                prior_mods = list(g = p_sa, "g:x" = p_sa, x = prior("point", list(0))),
                prior_effect = prior("point", list(0)), prior_heterogeneity = prior("point", list(0)),
                seed = 12, chains = 2, sample = 800, adapt = 800, burnin = 200,
                silent = TRUE, convergence_checks = NULL))
  hsa_q <- suppressWarnings(hypothesis(fit_sa, "g[b] + g[c]:x - g[b]:x = 0", density_method = "qCMDE",
                                       density_control = list(samples = Inf), include_densities = TRUE))
  hsa_i <- suppressWarnings(hypothesis(fit_sa, "g[b] + g[c]:x - g[b]:x = 0", density_method = "IWMDE",
                                       density_control = list(samples = Inf), include_densities = TRUE))
  # Exact reference post ~ 1330, BF10 ~ 0.163 (vs broken 297 / 0.727)
  expect_true(hsa_q$posterior_density > 1050 && hsa_q$posterior_density < 1650)
  expect_equal(hsa_i$posterior_density, hsa_q$posterior_density, tolerance = 1e-6)
  expect_gt(density_diagnostics(hsa_q)$ess, 100)

  # P2.2: Mixed direct + moving-scalar IWMDE ignores placeholder Gaussian in normalization check
  d_pl <- data.frame(g = ordered(rep(letters[1:3], 4L)), y = 0, se = 0.3)
  fit_pl <- suppressWarnings(BMA(yi = y, sei = se, mods = ~ g, data = d_pl, measure = "SMD",
                set_contrast_factor_predictors = "cumulative",
                prior_mods = list(g = BayesTools::prior_ordered(prior("gamma", list(2, 1)), list(alpha = c(1, 1)))),
                prior_effect = prior("normal", list(0, 0.5)), prior_heterogeneity = prior("point", list(0)),
                seed = 12, chains = 2, sample = 600, adapt = 600, burnin = 200,
                silent = TRUE, convergence_checks = NULL))
  hpl_q <- suppressWarnings(hypothesis(fit_pl, "intercept + g[b] = 0", density_method = "qCMDE",
                                       density_control = list(samples = Inf), include_densities = TRUE))
  hpl_i <- suppressWarnings(hypothesis(fit_pl, "intercept + g[b] = 0", density_method = "IWMDE",
                                       density_control = list(samples = Inf), include_densities = TRUE))
  expect_equal(density_diagnostics(hpl_i)$status, "ok")
  expect_equal(hpl_i$posterior_density, hpl_q$posterior_density, tolerance = 0.10)

  # P2.3: Mixed-sign 3-share Gamma(2,1) zero ordinate matches exact 3D analytic reference
  d_m3 <- data.frame(g = ordered(letters[1:4]), y = rep(0, 4L), se = 0.3)
  fit_m3 <- suppressWarnings(brma(yi = y, sei = se, mods = ~ g, data = d_m3, measure = "SMD",
                set_contrast_factor_predictors = "cumulative",
                prior_mods = list(g = BayesTools::prior_ordered(prior("gamma", list(2, 1)), list(alpha = c(1, 1, 1)))),
                prior_effect = prior("point", list(0)), prior_heterogeneity = prior("point", list(0)),
                seed = 12, chains = 1, sample = 300, adapt = 300, burnin = 100,
                silent = TRUE, convergence_checks = NULL))
  erfc_loc <- function(x) 2 * stats::pnorm(-sqrt(2) * x)
  F_m3 <- function(a) sqrt(pi) / (2 * sqrt(a)) * exp(1 / (4 * a)) * erfc_loc(1 / (2 * sqrt(a)))
  G_m3 <- function(a) (1 - F_m3(a)) / (2 * a)
  num_m3 <- 2 * stats::integrate(function(b) F_m3((1 + b^2 + (1 - b)^2) / 0.18), 0, 0.5, rel.tol = 1e-10)$value
  den_m3 <- 2 * stats::integrate(function(c) {
    vapply(c, function(cc) stats::integrate(function(b) G_m3((1 + b^2 + cc^2) / 0.18), 0, cc, rel.tol = 1e-10)$value, numeric(1))
  }, 0, 1, rel.tol = 1e-10)$value
  ref_post_m3 <- num_m3 / den_m3
  for (meth in c("qCMDE", "IWMDE")) {
    hm3 <- suppressWarnings(hypothesis(fit_m3, "g[d] - g[c] - g[b] = 0", density_method = meth,
                                       density_control = list(samples = Inf), include_densities = TRUE))
    expect_equal(hm3$prior_density, 1, tolerance = 1e-8)
    expect_equal(hm3$posterior_density, ref_post_m3, tolerance = 1e-4)
    expect_equal(hm3$BF, 1 / ref_post_m3, tolerance = 1e-4)
  }

  # P2.4: Posterior curve plot matches standalone hypothesis() at BOTH zero and upper endpoint
  d_ce <- data.frame(g = ordered(rep(letters[1:3], 4L)), y = rep(c(0.1, 0.2, 0.3), 4L), se = 0.6)
  fit_ce <- suppressWarnings(brma(yi = y, sei = se, mods = ~ g, data = d_ce, measure = "SMD",
                set_contrast_factor_predictors = "cumulative",
                prior_mods = list(g = BayesTools::prior_ordered(prior("beta", list(1.5, 0.5)), list(alpha = c(1, 0.5)))),
                prior_effect = prior("point", list(0)), prior_heterogeneity = prior("point", list(0)),
                seed = 12, chains = 2, sample = 1500, adapt = 1000, burnin = 250,
                silent = TRUE, convergence_checks = NULL))
  for (meth in c("qCMDE", "IWMDE")) {
    h0 <- suppressWarnings(hypothesis(fit_ce, "g[b] = 0", density_method = meth,
                                      density_control = list(samples = Inf), include_densities = TRUE))
    h1 <- suppressWarnings(hypothesis(fit_ce, "g[b] = 1", density_method = meth,
                                      density_control = list(samples = Inf), include_densities = TRUE))
    pd <- suppressWarnings(plot(fit_ce, parameter = "g[b]", density_method = meth,
                                density_control = list(samples = Inf, n_points = 20L, display_grid = "uniform"),
                                as_data = TRUE))
    gb <- pd$curves[pd$curves$group == "g[b]", , drop = FALSE]
    expect_equal(gb$y[which.min(abs(gb$x - 0))], h0$posterior_density, tolerance = 1e-8)
    expect_equal(gb$y[which.min(abs(gb$x - 1))], h1$posterior_density, tolerance = 1e-8)
  }
})

test_that("ordered posterior ordinates satisfy Round 5 sign, offset-scale, affine-endpoint, concentration, inverse-Beta, and large-N checks", {
  # P1.1: Sign reversal on asymmetric mixed-sign 3-share contrast preserves exact prior, posterior, and BF10
  d_sr <- data.frame(g = ordered(rep(letters[1:4], 4L)), y = rep(c(0, 0, 0, 0.85), 4L), se = 0.6)
  fit_sr <- suppressWarnings(brma(yi = y, sei = se, mods = ~ g, data = d_sr, measure = "SMD",
                set_contrast_factor_predictors = "cumulative",
                prior_mods = list(g = BayesTools::prior_ordered(prior("gamma", list(2, 1)), list(alpha = c(1, 0.1, 0.9)))),
                prior_effect = prior("point", list(0)), prior_heterogeneity = prior("point", list(0)),
                seed = 124, chains = 2, sample = 1250, adapt = 1000, burnin = 250,
                silent = TRUE, convergence_checks = NULL))
  ref_prior_sr <- stats::integrate(function(z) 1 / (2 + stats::qbeta(z, 0.9, 0.1)), 0, 1, rel.tol = 1e-12)$value
  for (meth in c("qCMDE", "IWMDE")) {
    h_a <- suppressWarnings(hypothesis(fit_sr, "2*g[d] - g[c] - 2*g[b] = 0", density_method = meth,
                                       density_control = list(samples = Inf), include_densities = TRUE))
    h_b <- suppressWarnings(hypothesis(fit_sr, "2*g[b] + g[c] - 2*g[d] = 0", density_method = meth,
                                       density_control = list(samples = Inf), include_densities = TRUE))
    expect_equal(h_a$prior_density, ref_prior_sr, tolerance = 1e-8)
    expect_equal(h_b$prior_density, h_a$prior_density, tolerance = 1e-12)
    expect_equal(h_b$posterior_density, h_a$posterior_density, tolerance = 1e-10)
    expect_equal(h_b$BF, h_a$BF, tolerance = 1e-10)
    expect_true(h_a$BF > 1.35 && h_a$BF < 1.7)
  }

  # P1.2: Rescaling a deterministic bt_mixture offset keeps prior and posterior on the exact same support branches
  d_os <- data.frame(g = ordered(rep(letters[1:3], 4L)), y = rep(c(0, 0.45, 0.4), 4L), se = 0.6)
  m_mix <- BayesTools::bt_mixture(list(prior("point", list(0)), prior("point", list(0.1)), prior("point", list(0.2))))
  fit_os <- suppressWarnings(brma(yi = y, sei = se, mods = ~ g, data = d_os, measure = "SMD",
                set_contrast_factor_predictors = "cumulative",
                prior_mods = list(g = BayesTools::prior_ordered(prior("uniform", list(0, 1)), list(alpha = c(2, 1)))),
                prior_effect = m_mix, prior_heterogeneity = prior("point", list(0)),
                seed = 12, chains = 2, sample = 2000, adapt = 1000, burnin = 250,
                silent = TRUE, convergence_checks = NULL))
  for (meth in c("qCMDE", "IWMDE")) {
    h1 <- suppressWarnings(hypothesis(fit_os, "intercept + g[b] = 0.1", density_method = meth,
                                      density_control = list(samples = Inf), include_densities = TRUE))
    h2 <- suppressWarnings(hypothesis(fit_os, "2*intercept + 2*g[b] = 0.2", density_method = meth,
                                      density_control = list(samples = Inf), include_densities = TRUE))
    hm2 <- suppressWarnings(hypothesis(fit_os, "-2*intercept - 2*g[b] = -0.2", density_method = meth,
                                       density_control = list(samples = Inf), include_densities = TRUE))
    expect_equal(h1$prior_density, (1.8 + 2) / 3, tolerance = 1e-10)
    expect_equal(2 * h2$prior_density, h1$prior_density, tolerance = 1e-10)
    expect_equal(2 * hm2$prior_density, h1$prior_density, tolerance = 1e-10)
    expect_equal(hm2$posterior_density, h2$posterior_density, tolerance = 1e-8)
    expect_equal(hm2$BF, h2$BF, tolerance = 1e-8)
    expect_true(h1$BF > 1.2 && h1$BF < 1.5)
    expect_error(suppressWarnings(hypothesis(fit_os, "5*intercept + 5*g[b] = 0.5", density_method = meth,
                                             density_control = list(samples = Inf))),
                 class = "BayesTools_linear_target_unavailable")
    expect_error(suppressWarnings(hypothesis(fit_os, "-5*intercept - 5*g[b] = -0.5", density_method = meth,
                                             density_control = list(samples = Inf))),
                 class = "BayesTools_linear_target_unavailable")
  }

  # P2.2: Finite affine and mixed-sign 2-value product posterior endpoints match exact vertex likelihood
  d_ae <- data.frame(g = ordered(rep(letters[1:3], 4L)), y = rep(c(0, 0.3, 0.6), 4L), se = 0.6)
  fit_ae <- suppressWarnings(brma(yi = y, sei = se, mods = ~ g, data = d_ae, measure = "SMD",
                set_contrast_factor_predictors = "cumulative",
                prior_mods = list(g = BayesTools::prior_ordered(prior("beta", list(1.5, 0.5)), list(alpha = c(1, 0.5)))),
                prior_effect = prior("point", list(0)), prior_heterogeneity = prior("point", list(0)),
                seed = 12, chains = 2, sample = 600, adapt = 600, burnin = 200,
                silent = TRUE, convergence_checks = NULL))
  for (meth in c("qCMDE", "IWMDE")) {
    ha1 <- suppressWarnings(hypothesis(fit_ae, "g[b] = 1", density_method = meth,
                                       density_control = list(samples = Inf), include_densities = TRUE))
    ha2 <- suppressWarnings(hypothesis(fit_ae, "g[b] + g[c] = 2", density_method = meth,
                                       density_control = list(samples = Inf), include_densities = TRUE))
    ha3 <- suppressWarnings(hypothesis(fit_ae, "2*g[b] - g[c] = 1", density_method = meth,
                                       density_control = list(samples = Inf), include_densities = TRUE))
    expect_equal(ha2$prior_density, 1 / sqrt(2), tolerance = 1e-10)
    expect_equal(ha3$prior_density, 1 / sqrt(2), tolerance = 1e-10)
    expect_equal(ha2$BF, ha1$BF, tolerance = 1e-8)
    expect_equal(ha3$BF, ha1$BF, tolerance = 1e-8)
    expect_equal(ha2$posterior_density, ha1$posterior_density / sqrt(2), tolerance = 1e-8)
  }

  # P2.3: Concentrated mixed-sign Gamma(2,1) denominator locates sharp likelihood peak
  d_pr <- data.frame(g = ordered(rep(letters[1:4], 4L)), y = rep(c(0, 0.28, 0.72, 1), 4L), se = 0.01)
  fit_pr <- suppressWarnings(brma(yi = y, sei = se, mods = ~ g, data = d_pr, measure = "SMD",
                set_contrast_factor_predictors = "cumulative",
                prior_mods = list(g = BayesTools::prior_ordered(prior("gamma", list(2, 1)), list(alpha = c(1, 1, 1)))),
                prior_effect = prior("point", list(0)), prior_heterogeneity = prior("point", list(0)),
                seed = 12, chains = 2, sample = 600, adapt = 1000, burnin = 200,
                silent = TRUE, convergence_checks = NULL))
  for (meth in c("qCMDE", "IWMDE")) {
    hpr <- suppressWarnings(hypothesis(fit_pr, "g[d] - g[c] - g[b] = 0", density_method = meth,
                                       density_control = list(samples = Inf), include_densities = TRUE))
    expect_equal(hpr$posterior_density, 46.064927, tolerance = 1e-4)
    expect_true(density_diagnostics(hpr)$bf_grade_met)
  }

  # P2.4: Inverse-total quadrature warps singular upper endpoint of Beta(2, 0.5). The
  # sampler can reach the endpoint and stop there if the prior has much more mass next to it.
  # The posterior density is a numerical integral over the total and the shares.
  d_ib <- data.frame(g = ordered(rep(letters[1:4], 4L)), y = rep(c(0, 0.5, 0.5, 1), 4L), se = 0.6)
  fit_ib <- suppressWarnings(brma(yi = y, sei = se, mods = ~ g, data = d_ib, measure = "SMD",
                set_contrast_factor_predictors = "cumulative",
                prior_mods = list(g = BayesTools::prior_ordered(prior("beta", list(2, 0.5)), list(alpha = c(1, 1, 1)))),
                prior_effect = prior("point", list(0)), prior_heterogeneity = prior("point", list(0)),
                seed = 12, chains = 2, sample = 300, adapt = 500, burnin = 200,
                silent = TRUE, convergence_checks = NULL))
  for (meth in c("qCMDE", "IWMDE")) {
    hib <- suppressWarnings(hypothesis(fit_ib, "g[d] - g[c] - g[b] = 0", density_method = meth,
                                       density_control = list(samples = Inf), include_densities = TRUE))
    expect_equal(hib$prior_density, 1.5, tolerance = 1e-10)
    expect_equal(hib$posterior_density, 1.22238154, tolerance = 1e-7)
    expect_true(density_diagnostics(hib)$bf_grade_met)
  }

  # P2.7: Larger dataset (N = 660) succeeds cleanly with fixed-size digest deduplication keys
  d_big <- data.frame(g = ordered(rep(letters[1:3], 220L)), y = 0, se = 1)
  fit_big <- suppressWarnings(brma(yi = y, sei = se, mods = ~ g, data = d_big, measure = "SMD",
                set_contrast_factor_predictors = "cumulative",
                prior_mods = list(g = BayesTools::prior_ordered(prior("normal", list(0, 0.5)), list(alpha = c(2, 1)))),
                prior_effect = prior("point", list(0)), prior_heterogeneity = prior("point", list(0)),
                seed = 124, chains = 1, sample = 150, adapt = 500, burnin = 100,
                silent = TRUE, convergence_checks = NULL))
  den_big <- stats::integrate(function(u) 2 * u * sqrt(4 / (4 + 220 * (1 + u^2))), 0, 1, rel.tol = 1e-12)$value
  ref_prior_big <- 2 * stats::dnorm(0, 0, 0.5)
  for (meth in c("qCMDE", "IWMDE")) {
    hbig <- suppressWarnings(hypothesis(fit_big, "g[b] = 0", density_method = meth,
                                        density_control = list(samples = Inf), include_densities = TRUE))
    expect_equal(hbig$prior_density, ref_prior_big, tolerance = 1e-8)
    expect_equal(hbig$posterior_density, ref_prior_big / den_big, tolerance = 1e-5)
  }
})

test_that("ordered-level posterior ordinates cover Round 6 positive/exterior residuals, narrow random normals, 3-value endpoints, and coincident infinite limits", {
  # P1.1: Positive near-zero decimal-rescaling residual (5*0.3 vs 1.5) preserves prior, posterior, and BF10 across scales +/-5
  d_lf <- data.frame(g = ordered(rep(letters[1:3], 4L)), y = rep(c(-0.1, 0.6, 0.8), 4L), se = 0.6)
  M_lf <- BayesTools::bt_mixture(list(prior("point", list(0)), prior("point", list(0.3))))
  fit_lf <- suppressWarnings(brma(yi = y, sei = se, mods = ~ g, data = d_lf, measure = "SMD",
                set_contrast_factor_predictors = "cumulative",
                prior_mods = list(g = BayesTools::prior_ordered(prior("beta", list(2, 1)), list(alpha = c(1, 1)))),
                prior_effect = M_lf, prior_heterogeneity = prior("point", list(0)),
                seed = 12, chains = 2, sample = 1500, adapt = 800, burnin = 300,
                silent = TRUE, convergence_checks = NULL))
  for (meth in c("qCMDE", "IWMDE")) {
    h1 <- suppressWarnings(hypothesis(fit_lf, "intercept + g[b] = 0.3", density_method = meth,
                                      density_control = list(samples = Inf), include_densities = TRUE))
    h2 <- suppressWarnings(hypothesis(fit_lf, "2*intercept + 2*g[b] = 0.6", density_method = meth,
                                      density_control = list(samples = Inf), include_densities = TRUE))
    hm2 <- suppressWarnings(hypothesis(fit_lf, "-2*intercept - 2*g[b] = -0.6", density_method = meth,
                                       density_control = list(samples = Inf), include_densities = TRUE))
    expect_equal(h1$prior_density, 1.7, tolerance = 1e-10)
    expect_equal(2 * h2$prior_density, 1.7, tolerance = 1e-10)
    expect_equal(2 * hm2$prior_density, 1.7, tolerance = 1e-10)
    expect_equal(2 * h2$posterior_density, h1$posterior_density, tolerance = 1e-8)
    expect_equal(2 * hm2$posterior_density, h1$posterior_density, tolerance = 1e-8)
    expect_equal(h2$BF, h1$BF, tolerance = 1e-8)
    expect_equal(hm2$BF, h1$BF, tolerance = 1e-8)
    expect_true(h1$BF > 1.05 && h1$BF < 1.4)
    expect_error(suppressWarnings(hypothesis(fit_lf, "5*intercept + 5*g[b] = 1.5", density_method = meth,
                                             density_control = list(samples = Inf))),
                 class = "BayesTools_linear_target_unavailable")
    expect_error(suppressWarnings(hypothesis(fit_lf, "-5*intercept - 5*g[b] = -1.5", density_method = meth,
                                             density_control = list(samples = Inf))),
                 class = "BayesTools_linear_target_unavailable")
  }

  # P1.2: Sub-ULP upper-endpoint decimal offsets (1.1, +/-11) fail cleanly; exact binary64 offsets work
  d_mx <- data.frame(g = ordered(rep(letters[1:3], 4L)), y = rep(c(0.35, 0.9, 1.05), 4L), se = 0.8)
  M_mx <- BayesTools::bt_mixture(list(prior("point", list(0.1)), prior("point", list(0.6))))
  fit_mx <- suppressWarnings(brma(yi = y, sei = se, mods = ~ g, data = d_mx, measure = "SMD",
                set_contrast_factor_predictors = "cumulative",
                prior_mods = list(g = BayesTools::prior_ordered(prior("beta", list(1.25, 0.75)), list(alpha = c(1, 0.25)))),
                prior_effect = M_mx, prior_heterogeneity = prior("point", list(0)),
                seed = 12, chains = 2, sample = 1500, adapt = 800, burnin = 300,
                silent = TRUE, convergence_checks = NULL))
  for (meth in c("qCMDE", "IWMDE")) {
    expect_error(suppressWarnings(hypothesis(fit_mx, "intercept + g[b] = 1.1", density_method = meth,
                                             density_control = list(samples = Inf))),
                 class = "BayesTools_linear_target_unavailable")
    expect_error(suppressWarnings(hypothesis(fit_mx, "10*intercept + 10*g[b] = 11", density_method = meth,
                                             density_control = list(samples = Inf))),
                 class = "BayesTools_linear_target_unavailable")
    expect_error(suppressWarnings(hypothesis(fit_mx, "-10*intercept - 10*g[b] = -11", density_method = meth,
                                             density_control = list(samples = Inf))),
                 class = "BayesTools_linear_target_unavailable")
  }

  # P1.3: Narrow Normal intercept + random Normal total matches exact analytic prior & posterior
  sig_rn <- 0.002
  obs_rn <- c(0, 0.1, 0.2)
  d_rn <- data.frame(g = ordered(rep(letters[1:3], 4L)), y = rep(obs_rn, 4L), se = 2)
  fit_rn <- suppressWarnings(brma(yi = y, sei = se, mods = ~ g, data = d_rn, measure = "SMD",
                set_contrast_factor_predictors = "cumulative",
                prior_mods = list(g = BayesTools::prior_ordered(prior("normal", list(0, 1)), list(alpha = c(1, 1)))),
                prior_effect = prior("normal", list(0, sig_rn)), prior_heterogeneity = prior("point", list(0)),
                seed = 124, chains = 2, sample = 2000, adapt = 800, burnin = 300,
                silent = TRUE, convergence_checks = NULL))
  h_rn <- suppressWarnings(hypothesis(fit_rn, "intercept + 2*g[c] - 3*g[b] = 0", density_method = "qCMDE",
                                      density_control = list(samples = Inf), include_densities = TRUE))
  ref_pr_rn <- (asinh(2 / sig_rn) + asinh(1 / sig_rn)) / (3 * sqrt(2 * pi))
  expect_equal(h_rn$prior_density, ref_pr_rn, tolerance = 1e-10)
  expect_true(h_rn$BF < 1)

  # P2.2: Finite 3-value outer product endpoints (+2 and -2) succeed with sign invariance
  d_e3 <- data.frame(g = ordered(rep(letters[1:4], 4L)), y = rep(c(0, 0.6, 0.7, 0.9), 4L), se = 0.6)
  fit_e3 <- suppressWarnings(brma(yi = y, sei = se, mods = ~ g, data = d_e3, measure = "SMD",
                set_contrast_factor_predictors = "cumulative",
                prior_mods = list(g = BayesTools::prior_ordered(prior("beta", list(1.75, 0.25)), list(alpha = c(1, 0.5, 0.25)))),
                prior_effect = prior("point", list(0)), prior_heterogeneity = prior("point", list(0)),
                seed = 124, chains = 1, sample = 200, adapt = 500, burnin = 200,
                silent = TRUE, convergence_checks = NULL))
  for (meth in c("qCMDE", "IWMDE")) {
    hp <- suppressWarnings(hypothesis(fit_e3, "g[b] + g[c] = 2", density_method = meth,
                                      density_control = list(samples = Inf), include_densities = TRUE))
    hn <- suppressWarnings(hypothesis(fit_e3, "-g[b] - g[c] = -2", density_method = meth,
                                      density_control = list(samples = Inf), include_densities = TRUE))
    expect_equal(hp$prior_density, 1 / sqrt(2), tolerance = 1e-10)
    expect_equal(hn$prior_density, 1 / sqrt(2), tolerance = 1e-10)
    expect_equal(hn$posterior_density, hp$posterior_density, tolerance = 1e-5)
    expect_equal(hn$BF, hp$BF, tolerance = 1e-5)
    expect_true(hp$BF > 1.8 && hp$BF < 2.2)
  }

  # P2.3: Coincident infinite inner product boundary refuses cleanly with BayesTools_infinite_ordinate
  d_sad <- data.frame(g = ordered(rep(letters[1:3], 4L)), y = rep(c(0, 0.5, 1), 4L), se = 0.6)
  fit_sad <- suppressWarnings(brma(yi = y, sei = se, mods = ~ g, data = d_sad, measure = "SMD",
                set_contrast_factor_predictors = "cumulative",
                prior_mods = list(g = BayesTools::prior_ordered(prior("beta", list(1.5, 0.5)), list(alpha = c(0.5, 1)))),
                prior_effect = prior("point", list(0)), prior_heterogeneity = prior("point", list(0)),
                seed = 124, chains = 1, sample = 150, adapt = 400, burnin = 150,
                silent = TRUE, convergence_checks = NULL))
  for (meth in c("qCMDE", "IWMDE")) {
    expect_error(
      suppressWarnings(hypothesis(fit_sad, "g[b] + g[c] = 1", density_method = meth,
                                  density_control = list(samples = Inf), include_densities = TRUE)),
      class = "BayesTools_infinite_ordinate"
    )
  }
})

test_that("ordered-level posterior ordinates refuse sub-ULP boundary/knot proximity cleanly and evaluate exact boundaries and interior knots", {
  # Sub-ULP floating-point proximity (5*0.3 != 1.5 by 2^-54, 1.4 - 0.4 != 1 by 2^-53) raises classed error
  d_f3 <- data.frame(g = ordered(rep(letters[1:4], 4L)), y = rep(c(0.3, 0.55, 0.7, 0.95), 4L), se = 0.6)
  fit_f3 <- suppressWarnings(brma(yi = y, sei = se, mods = ~ g, data = d_f3, measure = "SMD",
                set_contrast_factor_predictors = "cumulative",
                prior_mods = list(g = BayesTools::prior_ordered(prior("gamma", list(1.01, 1)), list(alpha = c(0.5, 0.5, 1)))),
                prior_effect = prior("point", list(0.3)), prior_heterogeneity = prior("point", list(0)),
                seed = 124, chains = 1, sample = 200, adapt = 200, burnin = 100,
                silent = TRUE, convergence_checks = NULL))
  expect_error(
    hypothesis(fit_f3, "5*intercept + 5*g[b] + 5*g[c] = 1.5", density_method = "qCMDE",
               density_control = list(samples = Inf), include_densities = TRUE),
    class = "BayesTools_linear_target_unavailable"
  )

  d_up <- data.frame(g = ordered(rep(letters[1:3], 4L)), y = rep(c(0.4, 1.05, 1.2), 4L), se = 0.6)
  fit_up <- suppressWarnings(brma(yi = y, sei = se, mods = ~ g, data = d_up, measure = "SMD",
                set_contrast_factor_predictors = "cumulative",
                prior_mods = list(g = BayesTools::prior_ordered(prior("beta", list(1.5, 0.5)), list(alpha = c(1, 0.5)))),
                prior_effect = prior("point", list(0.4)), prior_heterogeneity = prior("point", list(0)),
                seed = 124, chains = 1, sample = 200, adapt = 400, burnin = 150,
                silent = TRUE, convergence_checks = NULL))
  for (meth in c("qCMDE", "IWMDE")) {
    expect_error(
      hypothesis(fit_up, "intercept + g[b] = 1.4", density_method = meth,
                 density_control = list(samples = Inf), include_densities = TRUE),
      class = "BayesTools_linear_target_unavailable"
    )
    h_up2 <- suppressWarnings(hypothesis(fit_up, "g[b] = 1", density_method = meth,
                                         density_control = list(samples = Inf), include_densities = TRUE))
    expect_equal(h_up2$prior_density, 1, tolerance = 1e-8)
    expect_true(is.finite(h_up2$posterior_density) && h_up2$posterior_density > 0)
  }

  # P1.4: Finite coincident interior posterior boundary preserves full mass even at small combined exponent p = 0.03
  obs_sf <- c(0, 0.25, 0.85)
  L_sf <- function(y, t_v) stats::dnorm(obs_sf[2L], y, 0.3) * stats::dnorm(obs_sf[3L], t_v, 0.3)
  for (a_sf in c(0.55, 0.53)) {
    p_sf <- a_sf + 0.5 - 1
    pr_sf <- a_sf / beta(1 + a_sf, 0.5) * 0.5^p_sf / p_sf
    num_sf <- stats::integrate(function(z) { v <- 0.5 * z^(1 / p_sf); L_sf(v, 1 - v) }, 0, 1, rel.tol = 1e-12)$value
    den_sf <- stats::integrate(function(w) vapply(stats::qbeta(w, 1 + a_sf, 0.5), function(t_v) {
      stats::integrate(function(u) L_sf(t_v * u^(1 / a_sf), t_v), 0, 1, rel.tol = 1e-12)$value
    }, 0), 0, 1, rel.tol = 1e-11)$value
    d_sf <- data.frame(g = ordered(rep(letters[1:3], 4L)), y = rep(obs_sf, 4L), se = 0.6)
    fit_sf <- suppressWarnings(brma(yi = y, sei = se, mods = ~ g, data = d_sf, measure = "SMD",
                  set_contrast_factor_predictors = "cumulative",
                  prior_mods = list(g = BayesTools::prior_ordered(prior("beta", list(1 + a_sf, 0.5)), list(alpha = c(a_sf, 1)))),
                  prior_effect = prior("point", list(0)), prior_heterogeneity = prior("point", list(0)),
                  seed = 124, chains = 1, sample = 200, adapt = 400, burnin = 150,
                  silent = TRUE, convergence_checks = NULL))
    for (meth in c("qCMDE", "IWMDE")) {
      h_sf <- suppressWarnings(hypothesis(fit_sf, "g[b] + g[c] = 1", density_method = meth,
                                          density_control = list(samples = Inf), include_densities = TRUE))
      expect_equal(h_sf$prior_density, pr_sf, tolerance = 1e-5)
      expect_equal(h_sf$posterior_density, pr_sf * num_sf / den_sf, tolerance = 1e-5)
      expect_equal(h_sf$BF, den_sf / num_sf, tolerance = 1e-5)
      expect_true(density_diagnostics(h_sf)$bf_grade_met)
    }
  }

  # P2.1: Finite 3-share interior knot y = 1 evaluates cleanly instead of falsely raising BayesTools_infinite_ordinate
  d_m3 <- data.frame(g = ordered(rep(letters[1:4], 4L)), y = rep(c(0, 0.35, 0.65, 0.85), 4L), se = 0.6)
  fit_m3 <- suppressWarnings(brma(yi = y, sei = se, mods = ~ g, data = d_m3, measure = "SMD",
                set_contrast_factor_predictors = "cumulative",
                prior_mods = list(g = BayesTools::prior_ordered(prior("beta", list(1.5, 0.5)), list(alpha = c(0.5, 0.5, 0.5)))),
                prior_effect = prior("point", list(0)), prior_heterogeneity = prior("point", list(0)),
                seed = 124, chains = 1, sample = 300, adapt = 500, burnin = 200,
                silent = TRUE, convergence_checks = NULL))
  h_m3 <- suppressWarnings(hypothesis(fit_m3, "g[b] + g[c] = 1", density_method = "qCMDE",
                                      density_control = list(samples = Inf), include_densities = TRUE))
  expect_equal(h_m3$prior_density, 1 / sqrt(2), tolerance = 1e-8)
  expect_true(is.finite(h_m3$posterior_density) && h_m3$posterior_density > 0)

  # Automatic prior plots on sharp shifted Beta endpoints avoid guarded ordinates, while
  # direct .ordinate_plan() enforces the same Option A boundary proximity guard as BayesTools.
  d_pl <- data.frame(g = ordered(rep(letters[1:3], 4L)), y = rep(c(0.4, 0.8, 1.1), 4L), se = 0.5)
  fit_pl <- suppressWarnings(brma(
    yi = y, sei = se, mods = ~ g, data = d_pl, measure = "SMD",
    set_contrast_factor_predictors = "cumulative",
    prior_mods = list(g = BayesTools::prior_ordered(prior("beta", list(1.25, 0.25)), list(alpha = c(1, 0.25)))),
    prior_effect = prior("point", list(0.4)), prior_heterogeneity = prior("point", list(0)),
    seed = 31L, chains = 1L, sample = 120L, adapt = 300L, burnin = 100L,
    silent = TRUE, convergence_checks = NULL
  ))
  mm_pl <- marginal_means(fit_pl, parameter = "g", levels = "b", bf = FALSE)
  pd <- plot(mm_pl, prior = TRUE, as_data = TRUE)
  expect_true(is.data.frame(pd$prior$curves) && nrow(pd$prior$curves) > 5L)
  expect_true(all(is.finite(pd$prior$curves$y)))
  a_pl <- fit_pl$analysis
  w_b <- stats::setNames(c(1, 1, 0), a_pl$design$ids)
  for (bad_at in c(0.4 + 1e-13, 1.4 - 1e-13, 1.4)) {
    expect_error(
      .ordinate_plan(a_pl, w_b, seq_len(nrow(a_pl$draws)), "qCMDE", at = bad_at),
      class = "RoBMA_density_ordinate_error"
    )
  }
  fit_pl1 <- suppressWarnings(brma(
    yi = y, sei = se, mods = ~ g, data = d_pl, measure = "SMD",
    set_contrast_factor_predictors = "cumulative",
    prior_mods = list(g = BayesTools::prior_ordered(prior("beta", list(1.25, 0.1)), list(alpha = c(1, 0.25)))),
    prior_effect = prior("point", list(0.4)), prior_heterogeneity = prior("point", list(0)),
    only_priors = TRUE
  ))
  pd1 <- plot(fit_pl1, parameter = "g", prior = TRUE, as_data = TRUE)
  expect_true(is.data.frame(pd1$curves) && nrow(pd1$curves) > 5L)
  expect_true(all(is.finite(pd1$curves$y)))

  # Round 2 regressions: truncated Beta, concentrated Normal, truncated Laplace,
  # and smooth 3-share mixed-sign interior posterior ordinates near zero.
  d_r2 <- data.frame(g = ordered(rep(letters[1:3], 4L)), y = rep(c(0.3, 0.5, 0.7), 4L), se = 0.5)
  fit_tb <- suppressWarnings(brma(
    yi = y, sei = se, mods = ~ g, data = d_r2, measure = "SMD",
    set_contrast_factor_predictors = "cumulative",
    prior_mods = list(g = BayesTools::prior_ordered(prior("beta", list(2, 0.5), list(0.1, 1)), list(alpha = c(1, 1)))),
    prior_effect = prior("point", list(0.3)), prior_heterogeneity = prior("point", list(0)),
    seed = 32L, chains = 1L, sample = 150L, adapt = 300L, burnin = 100L,
    silent = TRUE, convergence_checks = NULL
  ))
  h_tb <- suppressWarnings(hypothesis(fit_tb, "5*intercept + 2*g[b] - g[c] = 1.5",
                                      density_method = "qCMDE", include_densities = TRUE))
  expect_equal(h_tb$prior_density, 5 / 7, tolerance = 1e-10)
  expect_true(is.finite(h_tb$posterior_density) && h_tb$posterior_density > 0)

  fit_lp <- suppressWarnings(brma(
    yi = y, sei = se, mods = ~ g, data = d_r2, measure = "SMD",
    set_contrast_factor_predictors = "cumulative",
    prior_mods = list(g = BayesTools::prior_ordered(prior("laplace", list(0, 1), list(1, 2)), list(alpha = c(1, 1)))),
    prior_effect = prior("point", list(0.3)), prior_heterogeneity = prior("point", list(0)),
    seed = 33L, chains = 1L, sample = 150L, adapt = 300L, burnin = 100L,
    silent = TRUE, convergence_checks = NULL
  ))
  h_lp <- suppressWarnings(hypothesis(fit_lp, "5*intercept + 2*g[b] - g[c] = 1.5",
                                      density_method = "qCMDE", include_densities = TRUE))
  ref_lp <- 0.5 * stats::integrate(function(t) exp(-t) / t, 1, 2, rel.tol = 1e-12)$value / (exp(-1) - exp(-2))
  expect_equal(h_lp$prior_density, ref_lp, tolerance = 1e-10)
  expect_true(is.finite(h_lp$posterior_density) && h_lp$posterior_density > 0)

  d_r3 <- data.frame(g = ordered(rep(letters[1:4], 4L)), y = rep(c(0.3, 0.5, 0.7, 0.9), 4L), se = 0.5)
  fit_s3 <- suppressWarnings(brma(
    yi = y, sei = se, mods = ~ g, data = d_r3, measure = "SMD",
    set_contrast_factor_predictors = "cumulative",
    prior_mods = list(g = BayesTools::prior_ordered(prior("uniform", list(1, 2)), list(alpha = c(1, 1, 1)))),
    prior_effect = prior("point", list(0.3)), prior_heterogeneity = prior("point", list(0)),
    seed = 34L, chains = 1L, sample = 150L, adapt = 300L, burnin = 100L,
    silent = TRUE, convergence_checks = NULL
  ))
  h_s3_a <- suppressWarnings(hypothesis(fit_s3, "5*intercept + 2*g[b] + 2*g[c] - g[d] = 1.5",
                                        density_method = "qCMDE", include_densities = TRUE))
  expect_equal(h_s3_a$prior_density, log(2) / 4, tolerance = 1e-10)
  expect_true(is.finite(h_s3_a$posterior_density) && h_s3_a$posterior_density > 0)
  h_s3_b <- suppressWarnings(hypothesis(fit_s3, "5*intercept + 2*g[b] + 2*g[c] - g[d] = 1.50000001",
                                        density_method = "qCMDE", include_densities = TRUE))
  expect_equal(h_s3_b$prior_density, (log(2) + 1e-8 / 2) / 4, tolerance = 1e-10)
  expect_equal(h_s3_b$posterior_density, h_s3_a$posterior_density, tolerance = 1e-4)
  h_s3_c <- suppressWarnings(hypothesis(fit_s3, "5*intercept - g[b] + 3*g[c] - g[d] = 1.5",
                                        density_method = "qCMDE", include_densities = TRUE))
  expect_equal(h_s3_c$prior_density, log(2) / 3, tolerance = 1e-10)
  expect_true(is.finite(h_s3_c$posterior_density) && h_s3_c$posterior_density > 0)
  # Mixed-sign 3-share with 0 in vals (g[b] - (g[d] - g[c]) -> c_vec = c(1, 0, -1)) near zero:
  h_s3_z <- suppressWarnings(hypothesis(fit_s3, "g[b] + g[c] - g[d] = 1e-6",
                                        density_method = "qCMDE", include_densities = TRUE))
  expect_true(is.finite(h_s3_z$prior_density) && h_s3_z$prior_density > 0)
  expect_true(is.finite(h_s3_z$posterior_density) && h_s3_z$posterior_density > 0)

  # Round 3 regressions: concentrated truncated Normal total across the 0.5*t_near boundary
  # and equivalent directional hypotheses on skewed 3-share Dirichlet contrasts.
  d_c3 <- data.frame(g = ordered(rep(letters[1:4], 4L)), y = rep(seq(0.3, 1.1, length.out = 4L), 4L), se = 0.6)
  fit_c3 <- suppressWarnings(brma(
    yi = y, sei = se, mods = ~ g, data = d_c3, measure = "SMD",
    set_contrast_factor_predictors = "cumulative",
    prior_mods = list(g = BayesTools::prior_ordered(prior("normal", list(2, 0.05), list(0.01, Inf)), list(alpha = c(1, 1, 1)))),
    prior_effect = prior("point", list(0.3)), prior_heterogeneity = prior("point", list(0)),
    seed = 124L, chains = 1L, sample = 600L, adapt = 500L, burnin = 150L,
    silent = TRUE, convergence_checks = NULL
  ))
  h_c3_lo <- suppressWarnings(hypothesis(fit_c3, "2*g[b] + 2*g[c] - g[d] = 0.00499", density_method = "qCMDE", include_densities = TRUE))
  h_c3_at <- suppressWarnings(hypothesis(fit_c3, "2*g[b] + 2*g[c] - g[d] = 0.005", density_method = "qCMDE", include_densities = TRUE))
  h_c3_hi <- suppressWarnings(hypothesis(fit_c3, "2*g[b] + 2*g[c] - g[d] = 0.01", density_method = "qCMDE", include_densities = TRUE))
  expect_equal(h_c3_at$posterior_density, h_c3_lo$posterior_density, tolerance = 1e-2)
  expect_equal(h_c3_hi$posterior_density, h_c3_lo$posterior_density, tolerance = 2e-2)
  expect_true(abs(h_c3_at$BF - h_c3_lo$BF) < 0.01)
  # Smooth continuity below 25% posterior conditional support (y = -2 on Normal(2, 0.05)):
  h_c3_m1 <- suppressWarnings(hypothesis(fit_c3, "2*g[b] + 2*g[c] - g[d] = -1.9994", density_method = "qCMDE", include_densities = TRUE))
  h_c3_m2 <- suppressWarnings(hypothesis(fit_c3, "2*g[b] + 2*g[c] - g[d] = -2", density_method = "qCMDE", include_densities = TRUE))
  h_c3_m3 <- suppressWarnings(hypothesis(fit_c3, "2*g[b] + 2*g[c] - g[d] = -2.01", density_method = "qCMDE", include_densities = TRUE))
  expect_equal(h_c3_m2$BF / h_c3_m1$BF, 1, tolerance = 0.05)
  expect_true(h_c3_m2$BF > 1 && h_c3_m2$BF < 10)
  expect_true(h_c3_m3$BF > 1 && h_c3_m3$BF < 10)

  d_sk3 <- data.frame(g = ordered(rep(letters[1:4], 4L)), y = rep(c(0.3, 1.8, 1.8, 1.8), 4L), se = 0.25)
  fit_sk3 <- suppressWarnings(brma(
    yi = y, sei = se, mods = ~ g, data = d_sk3, measure = "SMD",
    set_contrast_factor_predictors = "cumulative",
    prior_mods = list(g = BayesTools::prior_ordered(prior("uniform", list(1, 2)), list(alpha = c(1, 1.2, 14)))),
    prior_effect = prior("point", list(0.3)), prior_heterogeneity = prior("point", list(0)),
    seed = 125L, chains = 1L, sample = 400L, adapt = 500L, burnin = 150L,
    silent = TRUE, convergence_checks = NULL
  ))
  h_sk_fwd <- hypothesis(fit_sk3, "2*g[b] + 2*g[c] - 3*g[d] > 0")
  h_sk_rev <- hypothesis(fit_sk3, "3*g[d] - 2*g[b] - 2*g[c] < 0")
  expect_equal(h_sk_fwd$BF, h_sk_rev$BF, tolerance = 1e-10)
})
