test_that("exact reflected two-sided selection cutoffs match between R and C++ (P1.1)", {
  se <- c(0.2, 0.2, 0.2, 0.2)
  cut_z <- stats::qnorm(0.975)
  make_fit <- function(first_y) {
    d <- data.frame(
      y = c(first_y, 0.1, -0.05, 0.12),
      se = se,
      x = c(0, 1, 1, 1),
      study = factor(c("s1", "s2", "s3", "s4")),
      pub = factor(c("p1", "p1", "p2", "p2"))
    )
    bselmodel.mv(
      yi = y, sei = se, measure = "GEN",
      random = ~ 0 + x | study,
      data = d,
      prior_effect = prior("point", list(0)),
      prior_heterogeneity = prior("point", list(0.3)),
      prior_bias = prior_weightfunction(
        side = "two-sided",
        steps = 0.05,
        weights = wf_fixed(c(1, 0.1)),
        model = selection_model(
          estimate_random_effects = "integrate",
          known_sampling_variance = "condition",
          weight_rule = "best",
          group = "pub"
        )
      ),
      chains = 1L, adapt = 500L, burnin = 10L, sample = 20L, seed = 1L,
      convergence_checks = set_convergence_checks(max_Rhat = NULL, min_ESS = NULL, max_error = NULL, max_SD_error = NULL),
      silent = TRUE
    )
  }
  fit_pos <- make_fit(cut_z * se[1])
  fit_neg <- make_fit(-cut_z * se[1])

  eval_at_zero <- function(fit) {
    a <- .analysis(fit)
    row <- a$draws[1L, , drop = FALSE]
    ctx_cols <- grep("^samplingContext\\[", colnames(row))
    row[, ctx_cols] <- 0
    .joint_log_lik(a, row)
  }
  ll_pos <- eval_at_zero(fit_pos)
  ll_neg <- eval_at_zero(fit_neg)
  expect_equal(ll_pos, ll_neg, tolerance = 1e-10)
})

test_that("cluster + scale regression prior overlay matches the SD at the scale intercept (P1.6)", {
  set.seed(12)
  d <- data.frame(
    y = rnorm(8, 0, 0.3),
    se = rep(0.2, 8),
    x = rep(c(-1, 1), each = 4),
    cluster = factor(rep(1:4, each = 2))
  )
  no_check <- set_convergence_checks(max_Rhat = NULL, min_ESS = NULL, max_error = NULL, max_SD_error = NULL)
  fit_fixed <- brma(
    yi = y, sei = se, measure = "GEN", scale = ~ x, cluster = cluster, data = d,
    prior_effect = prior("point", list(0)),
    prior_heterogeneity = prior("uniform", list(0.2, 0.4)),
    prior_scale = list(x = prior("point", list(0.7))),
    prior_heterogeneity_allocation = prior("point", list(0.5)),
    chains = 1L, adapt = 100L, burnin = 20L, sample = 40L, seed = 3L,
    convergence_checks = no_check, silent = TRUE
  )
  expected_lo <- 0.2 * sqrt(0.5)
  expected_hi <- 0.4 * sqrt(0.5)
  panel <- prepare_plot(fit_fixed, kind = "posterior", parameter = "tau(between)", prior = TRUE)
  prior_x <- panel$payload$prior$curves$x
  expect_equal(min(prior_x), expected_lo, tolerance = 1e-4)
  expect_equal(max(prior_x), expected_hi, tolerance = 1e-4)

  fit_stoch <- brma(
    yi = y, sei = se, measure = "GEN", scale = ~ x, cluster = cluster, data = transform(d, x = x + 1),
    prior_effect = prior("point", list(0)),
    prior_heterogeneity = prior("uniform", list(0.2, 0.4)),
    prior_scale = list(x = prior("normal", list(0, 0.5))),
    prior_heterogeneity_allocation = prior("point", list(0.5)),
    chains = 1L, adapt = 100L, burnin = 20L, sample = 40L, seed = 3L,
    convergence_checks = no_check, silent = TRUE
  )
  expect_gt(nrow(prepare_plot(fit_stoch, kind = "posterior", parameter = "tau(between)")$payload$curves), 1L)
  expect_error(
    prepare_plot(fit_stoch, kind = "posterior", parameter = "tau(between)", prior = TRUE),
    class = "RoBMA_unsupported_plot"
  )
  standardized <- prepare_plot(fit_stoch, kind = "posterior", parameter = "tau(between)", prior = TRUE, standardized_coefficients = TRUE)
  expect_equal(range(standardized$payload$prior$curves$x), c(expected_lo, expected_hi), tolerance = 1e-4)
})

test_that("allocation prior density at zero is classified accurately on SD and variance scales (P2.5)", {
  d <- data.frame(
    y = c(0.1, 0.2, -0.1, 0.3),
    se = rep(0.2, 4),
    cluster = factor(c("a", "a", "b", "b"))
  )
  no_check <- set_convergence_checks(max_Rhat = NULL, min_ESS = NULL, max_error = NULL, max_SD_error = NULL)
  fit_u <- brma(
    yi = y, sei = se, measure = "GEN", cluster = cluster, data = d,
    prior_effect = prior("point", list(0)),
    prior_heterogeneity = prior("uniform", list(0.2, 0.6)),
    prior_heterogeneity_allocation = prior("beta", list(0.5, 1)),
    chains = 1L, adapt = 100L, burnin = 20L, sample = 40L, seed = 4L,
    convergence_checks = no_check, silent = TRUE
  )
  a_u <- .analysis(fit_u)
  t_u <- .scalar_target(a_u, "tau(between)", standardized = FALSE)
  p_u <- .scalar_prior(t_u, 0, conditional = TRUE)
  expect_equal(p_u$density, log(3) / 0.4, tolerance = 1e-6)

  fit_g <- brma(
    yi = y, sei = se, measure = "GEN", cluster = cluster, data = d,
    prior_effect = prior("point", list(0)),
    prior_heterogeneity = prior("gamma", list(2, 2)),
    prior_heterogeneity_allocation = prior("beta", list(0.5, 1)),
    chains = 1L, adapt = 100L, burnin = 20L, sample = 40L, seed = 4L,
    convergence_checks = no_check, silent = TRUE
  )
  a_g <- .analysis(fit_g)
  t_g <- .scalar_target(a_g, "tau(between)", standardized = FALSE)
  p_g <- .scalar_prior(t_g, 0, conditional = TRUE)
  expect_equal(p_g$density, 2, tolerance = 1e-6)

  fit_v <- brma(
    yi = y, sei = se, measure = "GEN", cluster = cluster, data = d,
    prior_effect = prior("point", list(0)),
    prior_heterogeneity = prior("point", list(0.4)),
    prior_heterogeneity_allocation = prior("beta", list(1, 1)),
    chains = 1L, adapt = 100L, burnin = 20L, sample = 40L, seed = 4L,
    convergence_checks = no_check, silent = TRUE
  )
  a_v <- .analysis(fit_v)
  t_v <- .scalar_target(a_v, "tau2(between)", standardized = FALSE)
  p_v <- .scalar_prior(t_v, 0, conditional = TRUE)
  expect_equal(p_v$density, 6.25, tolerance = 1e-6)
})

test_that("unconverged cached RoBMA bridges remain inspectable but fail logml/bf comparisons (P2.6)", {
  d <- data.frame(y = c(0.1, 0.3, -0.1, 0.2), se = rep(0.2, 4))
  no_check <- set_convergence_checks(max_Rhat = NULL, min_ESS = NULL, max_error = NULL, max_SD_error = NULL)
  fit <- brma(
    yi = y, sei = se, measure = "GEN", data = d,
    prior_effect = prior("normal", list(0, 1)),
    prior_heterogeneity = prior("normal", list(0, 0.5), list(0, Inf)),
    chains = 2L, adapt = 200L, burnin = 50L, sample = 200L, seed = 5L,
    convergence_checks = no_check, silent = TRUE
  )
  fit_bad <- suppressWarnings(add_marglik(fit, maxiter = 1L))
  expect_s3_class(bridge_sampler(fit_bad), "bt_bridge_result")
  expect_error(logml(fit_bad), class = "BayesTools_marglik_unconverged")
  expect_error(bf(fit_bad, fit_bad), class = "BayesTools_marglik_unconverged")
})

test_that("truncated Beta and Gamma allocation zero-endpoint densities are exact (Astra CP1 P1)", {
  d <- data.frame(y = c(0.1, 0.2, -0.1, 0.3), se = rep(0.2, 4), cl = c(1, 1, 2, 2))
  nc <- set_convergence_checks(max_Rhat = NULL, min_ESS = NULL, max_error = NULL, max_SD_error = NULL)

  # Fixed T = 0.4, U ~ Beta(0.5, 1) | (0, 0.25) -> Y ~ Uniform(0, 0.2) -> f_Y(0+) = 5.0
  fit_fixed <- brma(
    yi = y, sei = se, cluster = cl, measure = "GEN", data = d,
    prior_effect = prior("point", list(0)),
    prior_heterogeneity = prior("point", list(0.4)),
    prior_heterogeneity_allocation = prior("beta", list(0.5, 1), list(0, 0.25)),
    chains = 2L, adapt = 200L, burnin = 100L, sample = 300L, seed = 601L,
    convergence_checks = nc, silent = TRUE
  )
  h_fixed <- hypothesis(fit_fixed, "tau(between) = 0", density_method = "KDE", include_densities = TRUE)
  expect_equal(h_fixed$prior_density, 5.0, tolerance = 1e-10)

  # T ~ Uniform(0.2, 0.6), U ~ Beta(0.5, 1) | (0, 0.25) -> f_Y(0+) = 2 * log(3) / 0.4
  fit_unif <- brma(
    yi = y, sei = se, cluster = cl, measure = "GEN", data = d,
    prior_effect = prior("point", list(0)),
    prior_heterogeneity = prior("uniform", list(0.2, 0.6)),
    prior_heterogeneity_allocation = prior("beta", list(0.5, 1), list(0, 0.25)),
    chains = 2L, adapt = 200L, burnin = 100L, sample = 300L, seed = 602L,
    convergence_checks = nc, silent = TRUE
  )
  h_unif <- hypothesis(fit_unif, "tau(between) = 0", density_method = "KDE", include_densities = TRUE)
  expect_equal(h_unif$prior_density, 2 * log(3) / 0.4, tolerance = 1e-6)

  # Gamma(0.5, 1) truncated to (0, 1) with T = 0.4 -> f_Y(0+) = 2 / (0.4 * sqrt(pi) * pgamma(1, 0.5, 1))
  fit_gam <- brma(
    yi = y, sei = se, cluster = cl, measure = "GEN", data = d,
    prior_effect = prior("point", list(0)),
    prior_heterogeneity = prior("point", list(0.4)),
    prior_heterogeneity_allocation = prior("gamma", list(0.5, 1), list(0, 1)),
    chains = 2L, adapt = 200L, burnin = 100L, sample = 300L, seed = 603L,
    convergence_checks = nc, silent = TRUE
  )
  h_gam <- hypothesis(fit_gam, "tau(between) = 0", density_method = "KDE", include_densities = TRUE)
  expected_gam <- 2 / (0.4 * gamma(0.5) * stats::pgamma(1, 0.5, 1))
  expect_equal(h_gam$prior_density, expected_gam, tolerance = 1e-6)
})

test_that("exact reflected endpoint at zplot boundary matches left limit (Astra CP1 P2)", {
  d <- data.frame(y = c(0.1, -0.1, 0.2), se = rep(0.2, 3), pub = 1:3)
  nc <- set_convergence_checks(max_Rhat = NULL, min_ESS = NULL, max_error = NULL, max_SD_error = NULL)
  fit <- bselmodel.mv(
    yi = y, sei = se, random = ~ 1 | pub, measure = "GEN", data = d,
    prior_effect = prior("point", list(0)),
    prior_heterogeneity = prior("point", list(0.2)),
    prior_bias = prior_weightfunction(
      side = "two-sided", steps = 0.05, weights = wf_fixed(c(1, 0.1)),
      model = selection_model(weight_rule = "best", group = "pub")
    ),
    chains = 1L, adapt = 50L, burnin = 10L, sample = 10L, seed = 604L,
    convergence_checks = nc, silent = TRUE
  )
  z_cut <- -stats::qnorm(0.975)
  p_exact <- prepare_plot(fit, "zplot_lines", from = z_cut, to = 3, length.out = 20L)$payload$curve
  p_wide <- prepare_plot(fit, "zplot_lines", from = -3, to = 3, by = 0.5)$payload$curve
  left_idx <- which(abs(p_wide$x - z_cut) < 1e-12)[1L]
  expect_equal(p_exact$y[1L], p_wide$y[left_idx], tolerance = 1e-5)
})

test_that("rho and tau2_prop prior overlays remain available under stochastic scale slopes (Astra CP1 P2)", {
  d <- data.frame(
    y = c(0.1, 0.2, -0.1, 0.3, 0.15, -0.05),
    se = rep(0.2, 6),
    x = c(-1, 1, -1, 1, -1, 1),
    cl = c(1, 1, 2, 2, 3, 3),
    id = 1:6
  )
  nc <- set_convergence_checks(max_Rhat = NULL, min_ESS = NULL, max_error = NULL, max_SD_error = NULL)
  fit_cl <- brma(
    yi = y, sei = se, cluster = cl, scale = ~ x, measure = "GEN", data = d,
    prior_effect = prior("normal", list(0, 1)),
    prior_heterogeneity = prior("normal", list(0, 0.5), list(0, Inf)),
    prior_scale = list(x = prior("normal", list(0, 0.5))),
    prior_heterogeneity_allocation = prior("beta", list(2, 2)),
    chains = 2L, adapt = 200L, burnin = 100L, sample = 200L, seed = 605L,
    convergence_checks = nc, silent = TRUE
  )
  p_rho <- prepare_plot(fit_cl, "posterior", parameter = "rho", prior = TRUE)
  expect_true(is.data.frame(p_rho$payload$prior$curves))

  fit_mv <- brma.mv(
    yi = y, sei = se, random = ~ 1 | cl/id, scale = ~ x,
    measure = "GEN", data = d,
    prior_effect = prior("normal", list(0, 1)),
    prior_heterogeneity = prior("normal", list(0, 0.5), list(0, Inf)),
    prior_scale = list(x = prior("normal", list(0, 0.5))),
    chains = 2L, adapt = 200L, burnin = 100L, sample = 200L, seed = 606L,
    convergence_checks = nc, silent = TRUE
  )
  p_prop <- prepare_plot(fit_mv, "posterior", parameter = "tau2_prop(cl)", prior = TRUE)
  expect_true(is.data.frame(p_prop$payload$prior$curves))
})
