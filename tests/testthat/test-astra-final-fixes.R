test_that("P1.1: hierarchical mean centering matches exact analytic Gaussian posterior across all four scale combinations", {
  d <- data.frame(
    study = factor(rep(1:5, each = 3L)),
    obs = factor(1:15),
    x = rep(c(-1, 0, 1), 5L),
    se = rep(0.15, 15L)
  )
  d$y <- 0.6 + rep(c(-0.1, 0.1, 0.05, -0.05, 0), each = 3L) + rep(c(0.02, -0.05, 0.03), 5L)
  V <- diag(d$se^2)
  pt <- function(v) prior("point", list(v))

  combos <- list(
    list(name = "const_const", scale = list(study = ~1, obs = ~1),
         p_scale = list(study = list(intercept = pt(0.15)), obs = list(intercept = pt(0.10))),
         s_st = rep(0.15, 15L), s_ob = rep(0.10, 15L)),
    list(name = "vary_const", scale = list(study = ~x, obs = ~1),
         p_scale = list(study = list(intercept = pt(0.15), x = pt(0.30)), obs = list(intercept = pt(0.10))),
         s_st = 0.15 * exp(0.30 * d$x), s_ob = rep(0.10, 15L)),
    list(name = "const_vary", scale = list(study = ~1, obs = ~x),
         p_scale = list(study = list(intercept = pt(0.15)), obs = list(intercept = pt(0.10), x = pt(0.25))),
         s_st = rep(0.15, 15L), s_ob = 0.10 * exp(0.25 * d$x)),
    list(name = "vary_vary", scale = list(study = ~x, obs = ~x),
         p_scale = list(study = list(intercept = pt(0.15), x = pt(0.30)), obs = list(intercept = pt(0.10), x = pt(0.25))),
         s_st = 0.15 * exp(0.30 * d$x), s_ob = 0.10 * exp(0.25 * d$x))
  )

  for (cb in combos) {
    # Exact conjugate Normal posterior for mu | y under N(0, 1) prior
    K_st <- outer(d$study, d$study, "==") * 1
    Sigma <- V + (tcrossprod(cb$s_st) * K_st) + diag(cb$s_ob^2)
    P <- solve(Sigma)
    ones <- rep(1, 15L)
    post_var <- 1 / (1 + as.numeric(t(ones) %*% P %*% ones))
    post_mean <- post_var * as.numeric(t(ones) %*% P %*% d$y)
    post_sd <- sqrt(post_var)

    fit <- brma.mv(
      yi = y, sei = se, data = d, measure = "SMD",
      random = list(study = ~1 | study, obs = ~1 | obs),
      scale = cb$scale,
      standardize_continuous_predictors = FALSE,
      prior_effect = prior("normal", list(0, 1)),
      prior_heterogeneity = prior_random(parameterization = "mean_centered"),
      prior_scale = cb$p_scale,
      chains = 2L, adapt = 500L, burnin = 500L, sample = 2000L, seed = 314L,
      silent = TRUE, convergence_checks = NULL
    )
    draws_mu <- RoBMA:::.analysis(fit)$draws[, "mu_intercept"]
    expect_lt(abs(mean(draws_mu) - post_mean), 0.015)
    expect_lt(abs(stats::sd(draws_mu) - post_sd), 0.01)
  }
})

test_that("P1.2: RoBMA product-space bridge flags stuck correlated-moderator gates as unusable", {
  pt <- function(x) prior("point", list(x))
  x <- c(-1, -.8, -.4, -.2, .2, .4, .8, 1)
  z <- x + c(.04, -.03, .02, -.05, .05, -.02, .03, -.04)
  dat <- data.frame(x = x, z = z, y = .2 * (x + z) + c(.05, -.04, .02, -.06, -.06, .02, -.04, .05), se = .08)
  law <- prior("normal", list(.4, .05))
  f <- BMA(
    yi = y, sei = se, data = dat, measure = "SMD", mods = ~ x + z,
    prior_mods = law, prior_mods_null = pt(0),
    prior_effect = pt(0), prior_effect_null = NULL,
    prior_heterogeneity = pt(0), prior_heterogeneity_null = NULL,
    standardize_continuous_predictors = FALSE,
    chains = 3L, sample = 600L, burnin = 200L, adapt = 300L, seed = 2L,
    silent = TRUE, convergence_checks = NULL
  )
  ev <- RoBMA:::.analysis(f)$events
  if (length(unique(ev[, "x"])) == 1L || length(unique(ev[, "z"])) == 1L) {
    br <- NULL
    expect_warning(br <- add_marglik(f), class = "BayesTools_marglik_unexplored_states")
    expect_false(isTRUE(bridge_sampler(br)$usable_evidence))
    expect_error(logml(br), class = "BayesTools_marglik_unusable")
  }
})

test_that("P1.3 and P2.1: concentrated Beta-product overlays and repeated-shape nested allocations stay exact", {
  # P1.3: fixed unit root + two Beta(30, 30) allocations at u = 0.25
  d <- data.frame(y = 1:6 / 20, x = c(-1, 0, 1, -1, 0, 1), study = rep(1:2, each = 3), drug = rep(1:3, 2))
  law30 <- prior_random(
    root = random_variance_allocation("root", terms = c(study = "study", drug = "drug"),
                                      sd = prior("point", list(1)), weights = c(30, 30)),
    split = random_variance_allocation("split", terms = "study", target = "sd_component",
                                       scale = "total_variance", parent = allocation_ref("root", "study"),
                                       weights = c(30, 30))
  )
  fit30 <- brma.mv(yi = y, V = diag(.04, 6), random = list(~diag(1 + x | study), ~1 | drug),
                   measure = "SMD", data = d, prior_heterogeneity = law30, only_priors = TRUE)
  cur30 <- prepare_plot(fit30, "prior", "study: tau2(x)", n_points = 3L, prior_range = c(0.15, 0.35))$payload$curves
  ref25 <- 2 * stats::integrate(function(u) stats::dbeta(u, 30, 30) * stats::dbeta(0.25 / u, 30, 30) / u,
                                sqrt(0.25), 1, rel.tol = 1e-10, abs.tol = 0)$value
  expect_equal(cur30$y[2L], ref25, tolerance = 1e-5)

  # P2.1: three Beta(0.5, 1) shares (repeated min alpha = 0.5) on fixed unit root
  d3s <- data.frame(
    y = c(.18, -.12, .25, .04, -.09, .14, .22, -.05),
    x = rep(c(-1, 1), 4L),
    lab = factor(rep(1:2, each = 4L)),
    study = factor(rep(1:4, each = 2L)),
    drug = factor(rep(1:2, 4L))
  )
  law_3b05 <- prior_random(
    top = random_variance_allocation("top", terms = c(lab = "lab", drug = "drug"), sd = prior("point", list(1)), weights = c(.5, 1)),
    mid = random_variance_allocation("mid", terms = c("study", "lab"), parent = allocation_ref("top", "lab"), weights = c(.5, 1)),
    bot = random_variance_allocation("bot", terms = "study", target = "sd_component", scale = "total_variance",
                                     parent = allocation_ref("mid", "study"), weights = c(1, .5))
  )
  fit_b05 <- brma.mv(
    yi = y, V = diag(.04, 8), data = d3s, measure = "SMD",
    random = list(~1 | lab, ~diag(1 + x | study), ~1 | drug),
    prior_effect = prior("point", list(0)),
    prior_heterogeneity = law_3b05,
    chains = 2L, adapt = 300L, burnin = 100L, sample = 300L, seed = 61L,
    silent = TRUE, convergence_checks = NULL
  )
  h_pt <- hypothesis(fit_b05, "study: tau(x) = 0.3", density_method = "KDE",
                     include_densities = TRUE, standardized_coefficients = TRUE)
  h_dir <- hypothesis(fit_b05, "study: tau(x) < 0.08",
                      include_probabilities = TRUE, standardized_coefficients = TRUE)
  exact_dens <- stats::dgamma(-log(0.3), shape = 3, rate = 1) / 0.3
  exact_below <- stats::pgamma(-log(0.08), shape = 3, rate = 1, lower.tail = FALSE)
  expect_equal(as.data.frame(h_pt)$prior_density, exact_dens, tolerance = 1e-6)
  expect_equal(as.data.frame(h_dir)$prior_prob_alt, exact_below, tolerance = 1e-6)

  # P2.1 + P2.2: three-share terminal Beta(2, 1), Beta(2, 1), Beta(0.5, 1) at SD = 0 (prior = 16/9)
  law_3term <- prior_random(
    top = random_variance_allocation("top", terms = c(lab = "lab", drug = "drug"), sd = prior("point", list(1)), weights = c(2, 1)),
    mid = random_variance_allocation("mid", terms = c("study", "lab"), parent = allocation_ref("top", "lab"), weights = c(2, 1)),
    bot = random_variance_allocation("bot", terms = "study", target = "sd_component", scale = "total_variance",
                                     parent = allocation_ref("mid", "study"), weights = c(1, .5))
  )
  fit_3term <- brma.mv(
    yi = y, V = diag(.04, 8), data = d3s, measure = "SMD",
    random = list(~1 | lab, ~diag(1 + x | study), ~1 | drug),
    prior_effect = prior("point", list(0)),
    prior_heterogeneity = law_3term,
    chains = 2L, adapt = 300L, burnin = 100L, sample = 300L, seed = 67L,
    silent = TRUE, convergence_checks = NULL
  )
  h_3t_kde <- as.data.frame(hypothesis(fit_3term, "study: tau(x) = 0", density_method = "KDE",
                                       include_densities = TRUE, standardized_coefficients = TRUE))
  h_3t_q <- suppressWarnings(as.data.frame(
    hypothesis(fit_3term, "study: tau(x) = 0", density_method = "qCMDE",
               include_densities = TRUE, standardized_coefficients = TRUE)
  ))
  expect_equal(h_3t_kde$prior_density, 16 / 9, tolerance = 1e-6)
  expect_equal(h_3t_q$prior_density, 16 / 9, tolerance = 1e-6)
  expect_true(is.finite(h_3t_q$posterior_density) && h_3t_q$posterior_density > 0)
})

test_that("P3.2: shifted continuous roots in multi-split zero density, uniform product, and deep probability match exact integration", {
  sp <- function(a, b = 1) list(id = "s", law = prior("beta", list(a, b)), reverse = FALSE)
  for (pw in 1:2) {
    s <- list(fixed = FALSE, shift = 1, slope = 2, law = prior("gamma", list(3, 3)),
              split = sp(pw / 2), secondary = sp(2), additional = list(sp(2)))
    ref <- (2 / (2 - pw / 2))^2 * stats::integrate(function(t) stats::dgamma(t, 3, 3) / (1 + 2 * t)^pw,
                                                    0, Inf, rel.tol = 1e-10)$value
    expect_equal(RoBMA:::.multi_split_zero_density(s, pw), ref, tolerance = 1e-7)
  }
  s_unif <- list(fixed = FALSE, shift = 1, slope = 2, law = prior("gamma", list(3, 3)),
                 split = sp(1), secondary = sp(1), additional = list(sp(1)))
  for (at in c(0.2, 1.5)) {
    ref <- stats::integrate(function(t) 2 * stats::dgamma(t, 3, 3) * stats::dgamma(2 * log((1 + 2 * t) / at), 3) / at,
                            max(0, (at - 1) / 2), Inf, rel.tol = 1e-10)$value
    expect_equal(RoBMA:::.scalar_probability(s_unif, at)$density, ref, tolerance = 1e-6)
  }
  s_deep <- list(fixed = FALSE, shift = 1, slope = 2, law = prior("gamma", list(3, 3)),
                 split = sp(0.5, 1.5), secondary = sp(1.3, 0.5), additional = list(sp(0.9, 0.6)))
  ref_deep <- stats::integrate(function(t) {
    u <- (0.4 / (1 + 2 * t))^2
    stats::dgamma(t, 3, 3) * 2 * 0.4 / (1 + 2 * t)^2 *
      exp(BayesTools::bt_beta_product_log_pdf(c(0.5, 1.3, 0.9), c(1.5, 0.5, 0.6), u))
  }, 0, Inf, rel.tol = 1e-9)$value
  expect_equal(RoBMA:::.scalar_probability(s_deep, 0.4)$density, ref_deep, tolerance = 1e-5)
})

test_that("P2.2: finite share-determined zero-endpoint ordinates succeed under qCMDE for continuous, two-share, three-share, and truncated Gamma splits", {
  d <- data.frame(y = c(.1, .2, -.1, .3), se = .2, id = factor(c("a", "a", "b", "b")))
  # 1. Continuous root Gamma(3, 3) + Beta(0.5, 1) at SD = 0, and + Beta(1, 1) at var = 0
  fit_c1 <- brma(
    yi = y, sei = se, measure = "GEN", cluster = id, data = d,
    prior_effect = prior("point", list(0)),
    prior_heterogeneity = prior("gamma", list(3, 3)),
    prior_heterogeneity_allocation = prior("beta", list(.5, 1)),
    chains = 2L, adapt = 300L, burnin = 100L, sample = 600L, seed = 62L,
    silent = TRUE, convergence_checks = NULL
  )
  h_c1 <- suppressWarnings(as.data.frame(
    hypothesis(fit_c1, "tau(between) = 0", density_method = "qCMDE", include_densities = TRUE)
  ))
  expect_equal(h_c1$prior_density, 1.5, tolerance = 1e-5)
  expect_true(is.finite(h_c1$posterior_density) && h_c1$posterior_density > 0)

  fit_c2 <- brma(
    yi = y, sei = se, measure = "GEN", cluster = id, data = d,
    prior_effect = prior("point", list(0)),
    prior_heterogeneity = prior("gamma", list(3, 3)),
    prior_heterogeneity_allocation = prior("beta", list(1, 1)),
    chains = 2L, adapt = 300L, burnin = 100L, sample = 600L, seed = 63L,
    silent = TRUE, convergence_checks = NULL
  )
  h_c2 <- suppressWarnings(as.data.frame(
    hypothesis(fit_c2, "tau2(between) = 0", density_method = "qCMDE", include_densities = TRUE)
  ))
  expect_equal(h_c2$prior_density, 4.5, tolerance = 1e-5)
  expect_true(is.finite(h_c2$posterior_density) && h_c2$posterior_density > 0)

  # 2. Fixed root 0.4 + truncated Gamma(0.5, 1) on [0, 1] under qCMDE
  fit_tg <- brma(
    yi = y, sei = se, measure = "GEN", cluster = id, data = d,
    prior_effect = prior("point", list(0)),
    prior_heterogeneity = prior("point", list(.4)),
    prior_heterogeneity_allocation = prior("gamma", list(.5, 1), list(0, 1)),
    chains = 2L, adapt = 300L, burnin = 100L, sample = 400L, seed = 64L,
    silent = TRUE, convergence_checks = NULL
  )
  h_tg <- suppressWarnings(as.data.frame(
    hypothesis(fit_tg, "tau(between) = 0", density_method = "qCMDE", include_densities = TRUE)
  ))
  exact_tg <- 2 / (0.4 * gamma(0.5) * stats::pgamma(1, 0.5, 1))
  expect_equal(h_tg$prior_density, exact_tg, tolerance = 1e-5)
  expect_true(is.finite(h_tg$posterior_density) && h_tg$posterior_density > 0)

  # 3. Fixed unit root + two shares Beta(2, 1) and Beta(0.5, 1): SD = 0 ordinate is 4/3 under both KDE and qCMDE
  d2s <- data.frame(y = c(.1, .2, -.1, .3, .05, -.15), x = c(-1, 0, 1, -1, 0, 1),
                    study = rep(1:2, each = 3), drug = rep(1:3, 2))
  law_2s <- prior_random(
    root = random_variance_allocation("root", terms = c(study = "study", drug = "drug"),
                                      sd = prior("point", list(1)), weights = c(2, 1)),
    split = random_variance_allocation("split", terms = "study", target = "sd_component",
                                       scale = "total_variance", parent = allocation_ref("root", "study"),
                                       weights = c(1, .5))
  )
  fit_2s <- brma.mv(
    yi = y, V = diag(.04, 6), data = d2s, measure = "SMD",
    random = list(~diag(1 + x | study), ~1 | drug),
    prior_effect = prior("point", list(0)), prior_heterogeneity = law_2s,
    chains = 2L, adapt = 300L, burnin = 100L, sample = 400L, seed = 65L,
    silent = TRUE, convergence_checks = NULL
  )
  h_2s_kde <- as.data.frame(hypothesis(fit_2s, "study: tau(x) = 0", density_method = "KDE",
                                       include_densities = TRUE, standardized_coefficients = TRUE))
  h_2s_q <- suppressWarnings(as.data.frame(hypothesis(fit_2s, "study: tau(x) = 0", density_method = "qCMDE",
                                                      include_densities = TRUE, standardized_coefficients = TRUE)))
  expect_equal(h_2s_kde$prior_density, 4 / 3, tolerance = 1e-6)
  expect_equal(h_2s_q$prior_density, 4 / 3, tolerance = 1e-6)
  expect_true(is.finite(h_2s_q$posterior_density) && h_2s_q$posterior_density > 0)
})

test_that("P2.4 and P2.5: conflicting branch cutoff ownership and documented wf_independent/side aliases work", {
  # P2.5: documented scale = 'log' and side = 'one'/'two' aliases
  w_log <- wf_independent(prior("normal", list(0, 1)), scale = "log")
  expect_identical(w_log$scale, "log_omega")
  p_one <- prior_weightfunction("one", .025, wf_fixed(c(1, .5)))
  p_two <- prior_weightfunction("two", .05, wf_fixed(c(1, .5)))
  expect_identical(p_one$side, "one-sided")
  expect_identical(p_two$side, "two-sided")

  # P2.4: ensemble mixing one-sided c(.025, .975) and two-sided .05 at exact -qnorm(.975)
  z_cut <- -stats::qnorm(.975)
  y <- c(.25, -.1, .35, .05)
  se <- rep(.2, 4)
  b1 <- prior_weightfunction("one-sided", c(.025, .975), wf_fixed(c(1, .8, .1)))
  b2 <- prior_weightfunction("two-sided", .05, wf_fixed(c(1, .2)))
  fit <- RoBMA(
    yi = y, sei = se, measure = "SMD", effect_direction = "positive",
    prior_effect = prior("point", list(0)), prior_effect_null = NULL,
    prior_heterogeneity = prior("point", list(0)), prior_heterogeneity_null = NULL,
    prior_bias = list(b1, b2), prior_bias_null = NULL,
    chains = 2L, adapt = 200L, burnin = 50L, sample = 200L, seed = 66L,
    silent = TRUE, convergence_checks = NULL
  )
  a <- RoBMA:::.analysis(fit)
  ind <- a$draws[, "bias_indicator"]
  # Branch 1 (one-sided): at -qnorm(.975), direct cut owns middle bin (weight 0.8), norm = 0.025*1 + 0.95*0.8 + 0.025*0.1
  n1 <- .025 * 1 + .95 * .8 + .025 * .1
  d1 <- stats::dnorm(z_cut) * .8 / n1
  # Branch 2 (two-sided): at -qnorm(.975), reflected cut owns significant bin (weight 1.0), norm = 0.05*1 + 0.95*0.2
  n2 <- .05 * 1 + .95 * .2
  d2 <- stats::dnorm(z_cut) * 1.0 / n2
  expected <- mean(ifelse(ind == 1, d1, d2))

  for (depth in c("marginal", "estimate")) {
    curve <- prepare_plot(fit, "zplot_lines", conditioning_depth = depth,
                          from = z_cut, to = 3, length.out = 10L)$payload$curve
    expect_equal(curve$y[1L], expected, tolerance = 1e-6)
  }
})

test_that("R2 P2.1: RoBMA exact bridge accepts legitimate zero publication weight branch", {
  y <- c(0.05, -0.04, 0.02)
  se <- rep(0.2, 3L)
  fit <- RoBMA(
    yi = y, sei = se, measure = "SMD",
    prior_effect = prior("point", list(0)), prior_effect_null = NULL,
    prior_heterogeneity = prior("point", list(0)), prior_heterogeneity_null = NULL,
    prior_bias = prior_weightfunction("two-sided", 0.05, wf_fixed(c(1, 0))),
    prior_bias_null = prior_none(),
    chains = 2L, adapt = 200L, burnin = 50L, sample = 200L, seed = 71L,
    silent = TRUE, convergence_checks = NULL
  )
  br <- add_marglik(fit)
  exact_logml <- log(0.5) + sum(stats::dnorm(y, 0, se, log = TRUE))
  expect_equal(logml(br), exact_logml, tolerance = 1e-8)
})

test_that("R2 P2.2: qCMDE zero-endpoint Bayes factors stay unbiased for singular upper share boundaries (b < 1)", {
  d <- data.frame(y = c(.12, -.05, .20, .08, -.10, .15), x = rep(c(-1, 1), 3L),
                  study = 1:6, drug = rep(1:3, each = 2L))
  pt <- function(v) prior("point", list(v))
  ll <- function(u) {
    sd1 <- sqrt(.04 + .16 * (2 - u)); sd2 <- sqrt(.04 + .16 * u)
    ym <- matrix(d$y, 2L)
    Reduce("+", lapply(1:3, function(j) {
      stats::dnorm(sum(ym[, j]) / sqrt(2), 0, sd1, log = TRUE) +
        stats::dnorm(diff(ym[, j]) / sqrt(2), 0, sd2, log = TRUE)
    }))
  }
  z_int <- stats::integrate(function(u) exp(ll(u)) * stats::dbeta(u, 4, 1), 0, 1, rel.tol = 1e-10)$value
  bf_exact <- (4 / 3.5) / (stats::integrate(function(u) exp(ll(u)) * stats::dbeta(u, 4, 1) / sqrt(u),
                                            0, 1, rel.tol = 1e-10)$value / z_int)
  for (b in c(0.25, 0.15)) {
    law <- prior_random(
      root = random_variance_allocation("root", terms = c(study = "study", drug = "drug"), sd = pt(.4), weights = c(4, 1)),
      split = random_variance_allocation("split", terms = "study", target = "sd_component",
                                         weights = c(b, .5), scale = "total_variance",
                                         parent = allocation_ref("root", "study"))
    )
    fit <- brma.mv(
      yi = y, V = diag(.04, 6), random = list(~diag(1 + x | study), ~1 | drug),
      measure = "SMD", data = d, prior_heterogeneity = law, prior_effect = pt(0),
      standardize_continuous_predictors = FALSE,
      chains = 2L, sample = 600L, burnin = 100L, adapt = 300L, seed = 51L,
      silent = TRUE, convergence_checks = NULL
    )
    h <- suppressWarnings(hypothesis(fit, "study: tau(x) = 0", density_method = "qCMDE",
                    include_densities = TRUE, standardized_coefficients = TRUE))
    dg <- attr(h, "density_diagnostics")
    expect_lt(dg$normalization_relative_error, 1e-6)
    expect_lt(abs(as.data.frame(h)$BF10 - bf_exact), 0.025)
  }
})

test_that("R2 P2.4: qCMDE posterior curves evaluate finite share-determined zero endpoint without dropping to zero", {
  d <- data.frame(y = c(.12, -.05, .20, .08, -.10, .15), se = .20, study = rep(1:3, each = 2L))
  fit <- brma(
    yi = y, sei = se, data = d, measure = "SMD", cluster = study,
    prior_effect = prior("point", list(0)),
    prior_heterogeneity = prior("beta", list(2, 2)),
    prior_heterogeneity_allocation = prior("beta", list(.5, 1)),
    chains = 2L, sample = 600L, burnin = 200L, adapt = 300L, seed = 51L,
    silent = TRUE, convergence_checks = NULL
  )
  h0 <- suppressWarnings(as.data.frame(hypothesis(fit, "tau(between) = 0", density_method = "qCMDE",
                                 density_control = list(samples = 1200L), include_densities = TRUE)))
  panel <- prepare_plot(fit, "posterior", "tau(between)", density_method = "qCMDE",
                        density_control = list(n_points = 20L, samples = 1200L))$payload$curves
  expect_equal(panel$x[1L], 0, tolerance = 0)
  expect_equal(panel$y[1L], h0$posterior_density, tolerance = 1e-6)
  expect_gt(panel$y[1L], 5)
})

test_that("R2 P2.5 & P3.1: bounded continuous roots with repeated Beta shares and shifted non-Beta fallback match exact integrals", {
  d <- data.frame(y = 1:6 / 20, x = c(-1, 0, 1, -1, 0, 1), study = rep(1:2, each = 3L), drug = rep(1:3, 2L))
  # R2 P2.5A: prior overlay on bounded Uniform(0.9, 1.1) root + two uniform shares
  law_u <- prior_random(
    root = random_variance_allocation("root", terms = c(study = "study", drug = "drug"),
                                      sd = prior("uniform", list(.9, 1.1)), weights = c(1, 1)),
    split = random_variance_allocation("split", terms = "study", target = "sd_component",
                                       weights = c(1, 1), scale = "total_variance",
                                       parent = allocation_ref("root", "study"))
  )
  fit_u <- brma.mv(yi = y, V = diag(.04, 6), random = list(~diag(1 + x | study), ~1 | drug),
                   measure = "SMD", data = d, prior_heterogeneity = law_u, only_priors = TRUE)
  cur <- prepare_plot(fit_u, "prior", "study: tau(x)", n_points = 25L,
                      prior_range = c(0.01, 1), standardized_coefficients = TRUE)$payload$curves
  ref <- vapply(cur$x, function(yv) {
    stats::integrate(function(t) stats::dgamma(log(t / yv), 2, 2) / yv, max(yv, 0.9), 1.1, rel.tol = 1e-10)$value / 0.2
  }, numeric(1))
  expect_equal(cur$y, ref, tolerance = 1e-5)

  # R2 P2.5B: inference on bounded Uniform(0.9, 1.1) root + two Beta(2, 1) shares
  law_b2 <- prior_random(
    root = random_variance_allocation("root", terms = c(study = "study", drug = "drug"),
                                      sd = prior("uniform", list(.9, 1.1)), weights = c(2, 1)),
    split = random_variance_allocation("split", terms = "study", target = "sd_component",
                                       weights = c(1, 2), scale = "total_variance",
                                       parent = allocation_ref("root", "study"))
  )
  fit_b2 <- brma.mv(
    yi = y, V = diag(.04, 6), random = list(~diag(1 + x | study), ~1 | drug),
    measure = "SMD", data = d, prior_effect = prior("point", list(0)),
    prior_heterogeneity = law_b2, chains = 2L, adapt = 300L, burnin = 100L, sample = 300L,
    seed = 72L, silent = TRUE, convergence_checks = NULL
  )
  h_pt <- as.data.frame(hypothesis(fit_b2, "study: tau(x) = 0.3", density_method = "KDE",
                                   include_densities = TRUE, standardized_coefficients = TRUE))
  h_lt <- as.data.frame(hypothesis(fit_b2, "study: tau(x) < 0.3",
                                   include_probabilities = TRUE, standardized_coefficients = TRUE))
  ref_d <- stats::integrate(function(t) stats::dgamma(log(t / 0.3), 2, 4) / 0.3, 0.9, 1.1, rel.tol = 1e-10)$value / 0.2
  ref_p <- stats::integrate(function(t) stats::pgamma(2 * log(t / 0.3), 2, 2, lower.tail = FALSE),
                            0.9, 1.1, rel.tol = 1e-10)$value / 0.2
  expect_equal(h_pt$prior_density, ref_d, tolerance = 1e-6)
  expect_equal(h_lt$prior_prob_alt, ref_p, tolerance = 1e-6)

  # R2 P3.1: shifted continuous root in non-Beta fallback matches Beta(1, 1) and exact integral
  s_unif <- list(
    fixed = FALSE, shift = 1, slope = 1, law = prior("gamma", list(3, 3)),
    split = list(law = prior("uniform", list(0, 1)), reverse = FALSE),
    secondary = list(law = prior("uniform", list(0, 1)), reverse = FALSE)
  )
  for (at in c(0.2, 0.8)) {
    ref_s <- stats::integrate(function(r) stats::dgamma(r, 3, 3) * stats::dgamma(log((1 + r) / at), 2, 2) / at,
                              0, Inf, rel.tol = 1e-10)$value
    expect_equal(RoBMA:::.scalar_probability(s_unif, at)$density, ref_s, tolerance = 1e-5)
  }
})

test_that("R3 P2.1: qCMDE preserves physical evaluation coordinate in extreme Beta tails", {
  d <- data.frame(y = c(.25, 0, .20, -.05, -.10, .15), study = rep(1:3, each = 2L), obs = 1:6)
  pt <- function(v) prior("point", list(v))
  alloc <- random_variance_allocation("root", terms = c("study", "obs"), sd = pt(0.5), weights = c(study = 1, obs = 24))
  fit <- brma.mv(
    yi = y, V = diag(0.01, 6L), data = d, measure = "SMD",
    random = list(study = ~1 | study, obs = ~1 | obs),
    prior_effect = pt(0), prior_heterogeneity = prior_random(allocation = alloc),
    chains = 2L, sample = 400L, burnin = 100L, adapt = 200L, seed = 81L,
    silent = TRUE, convergence_checks = NULL
  )
  ll <- function(u) {
    sd1 <- sqrt(0.01 + 0.25 * (1 + u)); sd2 <- sqrt(0.01 + 0.25 * (1 - u))
    ym <- matrix(d$y, 2L)
    Reduce("+", lapply(1:3, function(j) {
      stats::dnorm(sum(ym[, j]) / sqrt(2), 0, sd1, log = TRUE) +
        stats::dnorm(diff(ym[, j]) / sqrt(2), 0, sd2, log = TRUE)
    }))
  }
  z_int <- stats::integrate(function(u) exp(ll(u)) * stats::dbeta(u, 1, 24), 0, 1, rel.tol = 1e-10)$value
  bf_exact <- z_int / exp(ll((0.45 / 0.5)^2))

  h_study <- as.data.frame(hypothesis(fit, "tau(study) = 0.45", density_method = "qCMDE",
                                      include_densities = TRUE, standardized_coefficients = TRUE))
  tau_obs <- sqrt(0.5^2 - 0.45^2)
  h_obs <- as.data.frame(hypothesis(fit, sprintf("tau(obs) = %.15f", tau_obs), density_method = "qCMDE",
                                    include_densities = TRUE, standardized_coefficients = TRUE))
  expect_equal(h_study$BF10, bf_exact, tolerance = 1e-3)
  expect_equal(h_obs$BF10, bf_exact, tolerance = 1e-3)
  expect_equal(h_study$BF10, h_obs$BF10, tolerance = 1e-3)
})

test_that("R3 P2.2, P2.3 & P3.2: singular upper-tail allocation CDFs, root-conditioned overlays, singular origin omission, and reversed non-Beta fallback are accurate", {
  # R3 P2.2: reducible Beta(0.5 + b, b) * Beta(0.5, b) and non-reducible Beta(0.7, b) * Beta(0.5, b) at b = 0.025
  b <- 0.025
  s_red <- list(
    fixed = FALSE, shift = 0, slope = 1, law = prior("uniform", list(0.9, 1.1)),
    split = list(law = prior("beta", list(0.5 + b, b)), reverse = FALSE),
    secondary = list(law = prior("beta", list(0.5, b)), reverse = FALSE)
  )
  ref_red <- stats::integrate(function(t) stats::pbeta((0.84 / t)^2, 0.5, 2 * b), 0.9, 1.1, rel.tol = 1e-10)$value / 0.2
  got_red <- RoBMA:::.scalar_probability(s_red, 0.84)
  expect_equal(got_red$below, ref_red, tolerance = 1e-6)

  s_nonred <- list(
    fixed = FALSE, shift = 0, slope = 1, law = prior("uniform", list(0.9, 1.1)),
    split = list(law = prior("beta", list(0.7, b)), reverse = FALSE),
    secondary = list(law = prior("beta", list(0.5, b)), reverse = FALSE)
  )
  got_nr <- RoBMA:::.scalar_probability(s_nonred, 0.84)
  expect_true(is.finite(got_nr$below) && is.finite(got_nr$above) && abs(got_nr$below + got_nr$above - 1) < 1e-10)

  # R3 P2.3A: singular upper boundary Beta(1.5, 0.05) on Uniform(0, 1)
  d <- data.frame(y = c(.1, .2, -.1, .3), se = .2, id = factor(c("a", "a", "b", "b")))
  f_sing <- brma(yi = y, sei = se, data = d, measure = "SMD", cluster = id,
                 prior_heterogeneity = prior("uniform", list(0, 1)),
                 prior_heterogeneity_allocation = prior("beta", list(1.5, 0.05)),
                 only_priors = TRUE)
  cur_s <- prepare_plot(f_sing, "prior", "tau(between)", n_points = 5L, prior_range = c(0.3, 0.9))$payload$curves
  ref_s <- (1 - cur_s$x^2)^0.05 / (0.05 * beta(1.5, 0.05))
  expect_equal(cur_s$y, ref_s, tolerance = 1e-5)

  # R3 P2.3B: automatic near-zero grid point on Beta(1, 4) has no spurious peak
  f_b14 <- brma(yi = y, sei = se, data = d, measure = "SMD", cluster = id,
                prior_heterogeneity = prior("uniform", list(0, 1)),
                prior_heterogeneity_allocation = prior("beta", list(1, 4)),
                only_priors = TRUE)
  cur_b14 <- prepare_plot(f_b14, "prior", "tau(between)", n_points = 50L)$payload$curves
  x0 <- cur_b14$x[1L]
  ref_b14 <- stats::integrate(function(t) 2 * stats::dbeta(t^2, 1, 4), x0, 1, rel.tol = 1e-12)$value
  expect_equal(cur_b14$y[1L], ref_b14, tolerance = 1e-8)

  # R3 P2.3C: singular origin (-log(y)) omits x = 0 instead of returning 0
  f_inf <- brma(yi = y, sei = se, data = d, measure = "SMD", cluster = id,
                prior_heterogeneity = prior("uniform", list(0, 1)),
                prior_heterogeneity_allocation = prior("beta", list(0.5, 1)),
                only_priors = TRUE)
  cur_inf <- prepare_plot(f_inf, "prior", "tau(between)", n_points = 20L, prior_range = c(0, 0.9))$payload$curves
  expect_true(all(cur_inf$x > 0))
  expect_equal(cur_inf$y, -log(cur_inf$x), tolerance = 1e-5)

  # R3 P3.2: reversed non-Beta nested fallback matches exact integral
  s_rev <- list(
    fixed = FALSE, shift = 0.4, slope = 1.3, law = prior("gamma", list(3, 3)),
    split = list(law = prior("uniform", list(0.1, 0.5)), reverse = TRUE),
    secondary = list(law = prior("uniform", list(0.3, 0.9)), reverse = FALSE)
  )
  got_rev <- RoBMA:::.scalar_probability(s_rev, 0.5)
  ref_rev_p <- stats::integrate(Vectorize(function(u1) {
    stats::integrate(function(u2) stats::pgamma((0.5 / sqrt(u1 * u2) - 0.4) / 1.3, 3, 3), 0.3, 0.9, rel.tol = 1e-9)$value / 0.6
  }), 0.5, 0.9, rel.tol = 1e-9)$value / 0.4
  expect_equal(got_rev$below, ref_rev_p, tolerance = 1e-5)
})

test_that("R4 P2.1, P2.2 & P2.3: concentrated roots, extreme reduced-product upper tails, and bounded singular endpoints are exact", {
  pt <- function(v) prior("point", list(v))
  d_small <- data.frame(y = c(.12, -.05, .20, .08, -.10, .15), se = .20, study = rep(1:3, each = 2L))

  # R4 P2.1: concentrated truncated Normal root + singular Beta(1.5, 0.05) share
  root_conc <- prior("normal", list(0.7, 0.01), truncation = list(0, 1))
  fit_conc <- brma(yi = y, sei = se, data = d_small, measure = "SMD", cluster = study,
                   prior_effect = pt(0), prior_heterogeneity = root_conc,
                   prior_heterogeneity_allocation = prior("beta", list(1.5, 0.05)),
                   only_priors = TRUE)
  cur_conc <- prepare_plot(fit_conc, "prior", "tau(between)", n_points = 11L, prior_range = c(0.38, 0.43))$payload$curves
  ref_conc <- vapply(cur_conc$x, function(y0) {
    stats::integrate(function(z) {
      t <- 0.7 + 0.01 * z
      stats::dnorm(z) * 2 * y0 * stats::dbeta((y0 / t)^2, 1.5, 0.05) / t^2
    }, -9, 9, rel.tol = 1e-11)$value / diff(stats::pnorm(c(0, 1), 0.7, 0.01))
  }, numeric(1))
  expect_equal(cur_conc$y, ref_conc, tolerance = 1e-6)

  # Same concentrated root via equivalent reducible 2-split nested hypothesis()
  s_conc <- list(
    fixed = FALSE, shift = 0, slope = 1, law = root_conc,
    split = list(law = prior("beta", list(1.525, 0.025)), reverse = FALSE),
    secondary = list(law = prior("beta", list(1.5, 0.025)), reverse = FALSE)
  )
  got_conc <- RoBMA:::.scalar_probability(s_conc, 0.395)
  ref_395 <- stats::integrate(function(z) {
    t <- 0.7 + 0.01 * z
    stats::dnorm(z) * 2 * 0.395 * stats::dbeta((0.395 / t)^2, 1.5, 0.05) / t^2
  }, -9, 9, rel.tol = 1e-11)$value / diff(stats::pnorm(c(0, 1), 0.7, 0.01))
  expect_equal(got_conc$density, ref_395, tolerance = 1e-7)

  # R4 P2.2: reduced Beta(13, 12) * Beta(1, 12) = Beta(1, 24) preserves tiny upper tails down to 1e-20
  s_tail <- list(
    fixed = FALSE, shift = 0, slope = 1, law = prior("uniform", list(0.9, 1.1)),
    split = list(law = prior("beta", list(13, 12)), reverse = FALSE),
    secondary = list(law = prior("beta", list(1, 12)), reverse = FALSE)
  )
  for (y0 in c(0.94, 0.97, 1.00)) {
    ref_abv <- stats::integrate(function(t) (1 - (y0 / t)^2)^24, max(0.9, y0), 1.1,
                                rel.tol = 1e-12, abs.tol = 0)$value / 0.2
    got_t <- RoBMA:::.scalar_probability(s_tail, y0)
    expect_equal(got_t$above / ref_abv, 1, tolerance = 1e-8)
  }

  # R4 P2.3A: bounded singular root Beta(2, 0.5) + singular share Beta(1, 0.5) has finite upper limit 3*pi/(4*sqrt(2))
  fit_bnd <- brma(yi = y, sei = se, data = d_small, measure = "SMD", cluster = study,
                  prior_effect = pt(0),
                  prior_heterogeneity = prior("beta", list(2, 0.5)),
                  prior_heterogeneity_allocation = prior("beta", list(1, 0.5)),
                  only_priors = TRUE)
  cur_auto <- prepare_plot(fit_bnd, "prior", "tau(between)", n_points = 21L)$payload$curves
  cur_end <- prepare_plot(fit_bnd, "prior", "tau(between)", n_points = 21L, prior_range = c(0, 1))$payload$curves
  ref_bnd <- function(y0) {
    if (y0 == 1) return(3 * pi / (4 * sqrt(2)))
    1.5 * y0 * stats::integrate(function(v) 1 / sqrt(2 * y0 + (1 - y0) * sin(v)^2), 0, pi / 2, rel.tol = 1e-12)$value
  }
  expect_equal(tail(cur_auto$y, 1L), ref_bnd(tail(cur_auto$x, 1L)), tolerance = 1e-6)
  expect_equal(tail(cur_end$y, 1L), 3 * pi / (4 * sqrt(2)), tolerance = 1e-8)

  # R4 P2.3B: divergent upper endpoint Beta(2, 0.3) + Beta(1, 0.5) omits x = 1 cleanly instead of erroring or plotting 0
  fit_div <- brma(yi = y, sei = se, data = d_small, measure = "SMD", cluster = study,
                  prior_effect = pt(0),
                  prior_heterogeneity = prior("beta", list(2, 0.3)),
                  prior_heterogeneity_allocation = prior("beta", list(1, 0.5)),
                  only_priors = TRUE)
  cur_div <- prepare_plot(fit_div, "prior", "tau(between)", n_points = 21L, prior_range = c(0, 1))$payload$curves
  expect_true(all(cur_div$x < 1))
  expect_true(all(is.finite(cur_div$y) & cur_div$y >= 0))
  expect_true(all(cur_div$y[cur_div$x > 0] > 0))
})

test_that("R5 P1.1, P2.1 & P2.2: logical complements, bounded Beta roots across all panels, and ordinary single-split CDFs are exact", {
  pt <- function(v) prior("point", list(v))

  # R5 P1.1A: logical negations, reordered conjunctions/disjunctions, and two-sided intervals
  d_norm <- data.frame(y = c(.45, .50, .40, .55, .44, .54), se = .20)
  fit_norm <- brma(yi = y, sei = se, data = d_norm, measure = "SMD",
                   prior_effect = prior("normal", list(0, 1)),
                   prior_heterogeneity = pt(0),
                   chains = 2L, sample = 600L, burnin = 150L, adapt = 150L,
                   seed = 51L, silent = TRUE, convergence_checks = NULL)
  h_le <- hypothesis(fit_norm, "mu <= 0.5", include_probabilities = TRUE)
  h_not_gt <- hypothesis(fit_norm, "!(mu > 0.5)", include_probabilities = TRUE)
  expect_equal(h_le$prior_prob_alt + h_le$prior_prob_null, 1, tolerance = 1e-12)
  expect_equal(h_not_gt$prior_prob_alt + h_not_gt$prior_prob_null, 1, tolerance = 1e-12)
  expect_equal(h_not_gt$BF10, h_le$BF10, tolerance = 1e-12)

  h_iv <- hypothesis(fit_norm, "0.4 < mu < 0.6", include_probabilities = TRUE)
  h_and1 <- hypothesis(fit_norm, "mu > 0.4 & mu < 0.6", include_probabilities = TRUE)
  h_and2 <- hypothesis(fit_norm, "mu < 0.6 & mu > 0.4", include_probabilities = TRUE)
  expect_equal(h_and1$prior_prob_alt + h_and1$prior_prob_null, 1, tolerance = 1e-12)
  expect_equal(h_and1$BF10, h_iv$BF10, tolerance = 1e-12)
  expect_equal(h_and2$BF10, h_iv$BF10, tolerance = 1e-12)

  h_or1 <- hypothesis(fit_norm, "mu < 0.4 | mu > 0.6", include_probabilities = TRUE)
  h_or2 <- hypothesis(fit_norm, "mu > 0.6 | mu < 0.4", include_probabilities = TRUE)
  expect_equal(h_or1$prior_prob_alt + h_or1$prior_prob_null, 1, tolerance = 1e-12)
  expect_equal(h_or1$BF10, h_or2$BF10, tolerance = 1e-12)
  expect_equal(h_or1$BF10 * h_iv$BF10, 1, tolerance = 1e-10)

  # R5 P1.1B: logical negation and two-sided interval preserve 1e-20 upper-tail probabilities
  n_s <- 60L
  d_tail <- data.frame(x = rep(c(-1, 1), n_s), study = rep(seq_len(n_s), each = 2L), drug = seq_len(2L * n_s))
  set.seed(123)
  d_tail$y <- d_tail$x * rep(stats::rnorm(n_s, sd = 1.4), each = 2L) + stats::rnorm(2L * n_s, sd = .10)
  law_tail <- prior_random(
    root = random_variance_allocation("root", terms = c(study = "study", drug = "drug"),
                                      sd = prior("uniform", list(0.9, 1.1)), weights = c(13, 12)),
    split = random_variance_allocation("split", terms = "study", target = "sd_component",
                                       weights = c(12, 1), scale = "total_variance",
                                       parent = allocation_ref("root", "study"))
  )
  fit_tail <- brma.mv(yi = y, V = diag(.01, 2L * n_s), random = list(~diag(1 + x | study), ~1 | drug),
                      measure = "SMD", data = d_tail, prior_heterogeneity = law_tail, prior_effect = pt(0),
                      standardize_continuous_predictors = FALSE,
                      chains = 2L, sample = 400L, burnin = 150L, adapt = 150L,
                      seed = 51L, silent = TRUE, convergence_checks = NULL)
  h_gt1 <- hypothesis(fit_tail, "study: tau(x) > 1", include_probabilities = TRUE, standardized_coefficients = TRUE)
  h_le1 <- hypothesis(fit_tail, "study: tau(x) <= 1", include_probabilities = TRUE, standardized_coefficients = TRUE)
  h_not_gt1 <- hypothesis(fit_tail, "!(study: tau(x) > 1)", include_probabilities = TRUE, standardized_coefficients = TRUE)
  h_not_le1 <- hypothesis(fit_tail, "!(study: tau(x) <= 1)", include_probabilities = TRUE, standardized_coefficients = TRUE)
  h_iv1 <- hypothesis(fit_tail, "1 < study: tau(x) < 1.1", include_probabilities = TRUE, standardized_coefficients = TRUE)
  expect_equal(h_not_gt1$BF10, h_le1$BF10, tolerance = 1e-10)
  expect_equal(h_not_le1$BF10, h_gt1$BF10, tolerance = 1e-10)
  expect_equal(h_iv1$BF10, h_gt1$BF10, tolerance = 1e-10)

  # R5 P2.1: Beta(2, h) roots (h = 0.05, 0.2, 0.25) preserve endpoint distances on all panels
  d_cl <- data.frame(y = c(.12, -.05, .20, .08, -.10, .15), se = .20, study = rep(1:3, each = 2L))
  fit_b05 <- brma(yi = y, sei = se, data = d_cl, measure = "SMD", cluster = study,
                  prior_effect = pt(0), prior_heterogeneity = prior("beta", list(2, 0.05)),
                  prior_heterogeneity_allocation = prior("beta", list(1.5, 1)), only_priors = TRUE)
  ref_b05 <- (3 * 0.3^2 / beta(2, 0.05)) * sum(vapply(0:80, function(k) (k + 1) * 0.7^(k + 0.05) / (k + 0.05), 0))
  p_sd <- prepare_plot(fit_b05, "prior", "tau(between)", n_points = 3L, prior_range = c(0.3, 0.5))$payload$curves
  p_var <- prepare_plot(fit_b05, "prior", "tau2(between)", n_points = 3L, prior_range = c(0.09, 0.25))$payload$curves
  expect_equal(p_sd$y[1L], ref_b05, tolerance = 1e-7)
  expect_equal(p_var$y[1L], ref_b05 / (2 * 0.3), tolerance = 1e-7)

  for (h_shape in c(0.25, 0.2, 0.1, 0.05)) {
    fit_bh <- brma(yi = y, sei = se, data = d_cl, measure = "SMD", cluster = study,
                   prior_effect = pt(0), prior_heterogeneity = prior("beta", list(2, h_shape)),
                   prior_heterogeneity_allocation = prior("beta", list(1.5, 0.5)), only_priors = TRUE)
    cur_bh <- prepare_plot(fit_bh, "prior", "tau(between)", n_points = 21L)$payload$curves
    expect_true(nrow(cur_bh) >= 19L && all(is.finite(cur_bh$y) & cur_bh$y >= 0))
  }

  # R5 P2.2: ordinary Half-Normal + Beta(1, 5) and Beta(2, 0.5) + Beta(1, 0.5) hypotheses succeed cleanly
  d_hn <- data.frame(
    y = c(0.8, 0.7, -0.6, -0.7, 0.1, 0.0, 0.9, 0.8, -0.8, -0.9, 0.2, 0.1),
    se = rep(0.15, 12L),
    study = rep(1:6, each = 2L)
  )
  fit_hn <- brma(yi = y, sei = se, data = d_hn, measure = "SMD", cluster = study,
                 prior_effect = pt(0),
                 prior_heterogeneity = prior("normal", list(0, 0.2), list(0, Inf)),
                 prior_heterogeneity_allocation = prior("beta", list(1, 5)),
                 chains = 2L, sample = 600L, burnin = 150L, adapt = 150L,
                 seed = 51L, silent = TRUE, convergence_checks = NULL)
  ref_hn_p <- stats::integrate(function(t) 2 * stats::dnorm(t, 0, 0.2) * (1 - (0.3 / t)^2)^5, 0.3, Inf, rel.tol = 1e-11)$value
  h_hn_gt <- hypothesis(fit_hn, "tau(between) > 0.3", include_probabilities = TRUE)
  h_hn_le <- hypothesis(fit_hn, "tau(between) <= 0.3", include_probabilities = TRUE)
  h_hn_eq <- hypothesis(fit_hn, "tau(between) = 0.3", density_method = "KDE", include_densities = TRUE)
  expect_equal(h_hn_gt$prior_prob_alt, ref_hn_p, tolerance = 1e-7)
  expect_equal(h_hn_gt$BF10 * h_hn_le$BF10, 1, tolerance = 1e-8)
  expect_true(is.finite(h_hn_eq$BF10))
})

test_that("R6 P1: lower-tail Beta-product probabilities match exact analytic and independent references", {
  pt <- function(v) prior("point", list(v))

  # 1. Closed-form bounded Beta root: T ~ Beta(8, 1), U ~ Beta(15, 1) at x = 0.05
  x_cut <- 0.05
  exact_beta_p <- (30 * x_cut^8 - 8 * x_cut^30) / 22
  set.seed(61)
  n_b <- 40L
  d_b <- data.frame(
    y = rep(stats::rnorm(n_b, sd = 0.045), each = 2L) + stats::rnorm(2L * n_b, sd = 0.03),
    se = rep(0.03, 2L * n_b),
    study = rep(seq_len(n_b), each = 2L)
  )
  fit_b <- brma(
    yi = y, sei = se, data = d_b, measure = "SMD", cluster = study,
    prior_effect = pt(0),
    prior_heterogeneity = prior("beta", list(8, 1)),
    prior_heterogeneity_allocation = prior("beta", list(15, 1)),
    chains = 2L, sample = 600L, burnin = 150L, adapt = 150L,
    seed = 61L, silent = TRUE, convergence_checks = NULL
  )
  h_le <- hypothesis(fit_b, "tau(between) <= 0.05", include_probabilities = TRUE)
  h_not <- hypothesis(fit_b, "!(tau(between) > 0.05)", include_probabilities = TRUE)
  h_iv <- hypothesis(fit_b, "0 < tau(between) <= 0.05", include_probabilities = TRUE)
  h_and <- hypothesis(fit_b, "tau(between) > 0 & tau(between) <= 0.05", include_probabilities = TRUE)
  h_var <- hypothesis(fit_b, "tau2(between) <= 0.0025", include_probabilities = TRUE)

  expect_equal(h_le$prior_prob_alt, exact_beta_p, tolerance = 1e-9)
  expect_equal(h_not$prior_prob_alt, exact_beta_p, tolerance = 1e-9)
  expect_equal(h_iv$prior_prob_alt, exact_beta_p, tolerance = 1e-9)
  expect_equal(h_and$prior_prob_alt, exact_beta_p, tolerance = 1e-9)
  expect_equal(h_var$prior_prob_alt, exact_beta_p, tolerance = 1e-9)
  ref_bf_b <- (h_le$posterior_prob_alt / (1 - h_le$posterior_prob_alt)) / (exact_beta_p / (1 - exact_beta_p))
  expect_equal(h_le$BF10, ref_bf_b, tolerance = 1e-8)
  expect_equal(h_not$BF10, h_le$BF10, tolerance = 1e-10)
  expect_equal(h_iv$BF10, h_le$BF10, tolerance = 1e-10)
  expect_equal(h_and$BF10, h_le$BF10, tolerance = 1e-10)
  expect_equal(h_var$BF10, h_le$BF10, tolerance = 1e-10)

  # 2. Concentrated Gamma root: T ~ Gamma(25, 50), U ~ Beta(30, 10) adjacent-region contrast
  ref_g <- function(x) {
    stats::integrate(function(u) stats::dbeta(u, 30, 10) * stats::pgamma(x / sqrt(u), 25, 50),
                     0, 1, rel.tol = 1e-12, abs.tol = 0)$value
  }
  p_05 <- ref_g(0.05)
  p_055 <- ref_g(0.055)
  set.seed(62)
  n_g <- 120L
  d_g <- data.frame(
    y = rep(stats::rnorm(n_g, sd = 0.045), each = 2L) + stats::rnorm(2L * n_g, sd = 0.03),
    se = rep(0.03, 2L * n_g),
    study = rep(seq_len(n_g), each = 2L)
  )
  fit_g <- brma(
    yi = y, sei = se, data = d_g, measure = "SMD", cluster = study,
    prior_effect = pt(0),
    prior_heterogeneity = prior("gamma", list(25, 50)),
    prior_heterogeneity_allocation = prior("beta", list(30, 10)),
    chains = 2L, sample = 800L, burnin = 200L, adapt = 200L,
    seed = 62L, silent = TRUE, convergence_checks = NULL
  )
  h_adj <- hypothesis(fit_g, "tau(between) <= 0.05 vs 0.05 < tau(between) <= 0.055",
                      include_probabilities = TRUE)
  expect_equal(h_adj$prior_prob_alt, p_05, tolerance = 1e-8)
  expect_equal(h_adj$prior_prob_null, p_055 - p_05, tolerance = 1e-8)
  ref_bf_adj <- (h_adj$posterior_prob_alt / h_adj$posterior_prob_null) / (p_05 / (p_055 - p_05))
  expect_equal(h_adj$BF10, ref_bf_adj, tolerance = 1e-7)

  # 3. 2-level iid Uniform(0,1) nested allocation with concentrated Gamma(25, 50) root at x = 0.05
  sp1 <- list(id = "s", law = prior("beta", list(1, 1)), reverse = FALSE)
  st_u2 <- list(fixed = FALSE, shift = 0, slope = 1, law = prior("gamma", list(25, 50)),
                split = sp1, secondary = sp1, additional = list())
  ref_u2 <- stats::integrate(function(s) stats::dgamma(s, 2, 1) * stats::pgamma(0.05 * exp(0.5 * s), 25, 50),
                             0, Inf, rel.tol = 1e-12, abs.tol = 0)$value
  res_u2 <- RoBMA:::.scalar_probability(st_u2, 0.05, need = "probability")
  expect_equal(res_u2$below, ref_u2, tolerance = 1e-8)
})

test_that("R6 P2: two-sided and logical regions preserve small continuous probabilities beside a structural atom", {
  set.seed(63)
  n_s <- 60L
  d_sp <- data.frame(
    y = stats::rnorm(n_s, mean = 0, sd = sqrt(0.01^2 + 0.04^2)),
    se = rep(0.01, n_s)
  )
  fit_sp <- BMA(
    yi = y, sei = se, data = d_sp, measure = "SMD",
    prior_effect = prior("point", list(0)), prior_effect_null = NULL,
    prior_heterogeneity = prior("gamma", list(25, 50)),
    prior_heterogeneity_null = prior("point", list(0)),
    chains = 2L, sample = 800L, burnin = 200L, adapt = 200L,
    seed = 63L, silent = TRUE, convergence_checks = NULL
  )
  exact_05 <- 0.5 * stats::pgamma(0.05, 25, 50)
  exact_052 <- 0.5 * stats::pgamma(0.052, 25, 50)

  # SD scale (linear target)
  h_iv <- hypothesis(fit_sp, "0 < tau <= 0.05", conditional = FALSE, include_probabilities = TRUE)
  h_and <- hypothesis(fit_sp, "tau > 0 & tau <= 0.05", conditional = FALSE, include_probabilities = TRUE)
  h_not <- hypothesis(fit_sp, "!(tau <= 0 | tau > 0.05)", conditional = FALSE, include_probabilities = TRUE)
  h_comp <- hypothesis(fit_sp, "tau <= 0 | tau > 0.05", conditional = FALSE, include_probabilities = TRUE)
  h_052 <- hypothesis(fit_sp, "0 < tau <= 0.052", conditional = FALSE, include_probabilities = TRUE)

  expect_equal(h_iv$prior_prob_alt, exact_05, tolerance = 1e-10)
  expect_equal(h_and$prior_prob_alt, exact_05, tolerance = 1e-10)
  expect_equal(h_not$prior_prob_alt, exact_05, tolerance = 1e-10)
  expect_equal(h_comp$prior_prob_null, exact_05, tolerance = 1e-10)
  expect_equal(h_052$prior_prob_alt, exact_052, tolerance = 1e-10)
  expect_equal(h_and$BF10, h_iv$BF10, tolerance = 1e-10)
  expect_equal(h_not$BF10, h_iv$BF10, tolerance = 1e-10)
  expect_equal(h_comp$BF10 * h_iv$BF10, 1, tolerance = 1e-10)
  ref_bf_052 <- (h_052$posterior_prob_alt / (1 - h_052$posterior_prob_alt)) / (exact_052 / (1 - exact_052))
  expect_equal(h_052$BF10, ref_bf_052, tolerance = 1e-10)

  # Variance scale (scalar target)
  hv_iv <- hypothesis(fit_sp, "0 < tau2 <= 0.0025", conditional = FALSE, include_probabilities = TRUE)
  hv_and <- hypothesis(fit_sp, "tau2 > 0 & tau2 <= 0.0025", conditional = FALSE, include_probabilities = TRUE)
  hv_not <- hypothesis(fit_sp, "!(tau2 <= 0 | tau2 > 0.0025)", conditional = FALSE, include_probabilities = TRUE)
  hv_comp <- hypothesis(fit_sp, "tau2 <= 0 | tau2 > 0.0025", conditional = FALSE, include_probabilities = TRUE)
  hv_052 <- hypothesis(fit_sp, "0 < tau2 <= 0.002704", conditional = FALSE, include_probabilities = TRUE)

  expect_equal(hv_iv$prior_prob_alt, exact_05, tolerance = 1e-10)
  expect_equal(hv_and$prior_prob_alt, exact_05, tolerance = 1e-10)
  expect_equal(hv_not$prior_prob_alt, exact_05, tolerance = 1e-10)
  expect_equal(hv_comp$prior_prob_null, exact_05, tolerance = 1e-10)
  expect_equal(hv_052$prior_prob_alt, exact_052, tolerance = 1e-10)
  expect_equal(hv_iv$BF10, h_iv$BF10, tolerance = 1e-10)
  expect_equal(hv_and$BF10, h_iv$BF10, tolerance = 1e-10)
  expect_equal(hv_not$BF10, h_iv$BF10, tolerance = 1e-10)
  expect_equal(hv_comp$BF10 * hv_iv$BF10, 1, tolerance = 1e-10)
  expect_equal(hv_052$BF10, h_052$BF10, tolerance = 1e-10)
})

test_that("R7 P1.1: non-unit positive and negative pivots preserve exact structural atoms", {
  d <- data.frame(
    y = c(0.42, 0.48, 0.35, 0.52, 0.44, 0.47, 0.38, 0.50),
    se = rep(0.15, 8L),
    x = c(-1, 1, -0.5, 0.5, -0.8, 0.8, -0.2, 0.2)
  )
  fit <- BMA(
    yi = y, sei = se, mods = ~ x, data = d, measure = "SMD",
    standardize_continuous_predictors = FALSE,
    prior_effect = prior("point", list(0.45)), prior_effect_null = NULL,
    prior_mods = list(x = prior("normal", list(0, 0.2))),
    prior_mods_null = list(x = prior("point", list(0))),
    prior_heterogeneity = prior("point", list(0)), prior_heterogeneity_null = NULL,
    chains = 2L, sample = 600L, burnin = 150L, adapt = 150L,
    seed = 71L, silent = TRUE, convergence_checks = NULL
  )
  ref_p <- 0.5 + 0.5 * (stats::pnorm(0.45, 0.45, 0.6) - stats::pnorm(-1, 0.45, 0.6))
  stmts <- c(
    "-1 < intercept + 3*x <= 0.45",
    "intercept + 3*x > -1 & intercept + 3*x <= 0.45",
    "!(intercept + 3*x <= -1 | intercept + 3*x > 0.45)",
    "-0.45 <= -intercept - 3*x < 1",
    "-intercept - 3*x >= -0.45 & -intercept - 3*x < 1"
  )
  bfs <- numeric(length(stmts))
  for (i in seq_along(stmts)) {
    h <- hypothesis(fit, stmts[i], conditional = FALSE, include_probabilities = TRUE)
    expect_equal(h$prior_prob_alt, ref_p, tolerance = 1e-12)
    bfs[i] <- h$BF10
  }
  expect_true(max(abs(bfs / bfs[1L] - 1)) < 1e-12)
})

test_that("R7 P1.2 & P2.3: nested root mixtures with point(0) work across partitions, single thresholds, point tests, and prepare_plot", {
  d <- data.frame(
    y = c(0.12, -0.05, 0.20, 0.08, -0.10, 0.15, 0.02, -0.04),
    x = rep(c(-1, 1), 4L),
    study = rep(1:4, each = 2L),
    drug = seq_len(8L)
  )
  root_mix <- BayesTools::bt_mixture(list(prior("point", list(0)), prior("gamma", list(3, 6))))
  law_mix <- prior_random(
    root = random_variance_allocation("root", terms = c(study = "study", drug = "drug"),
                                      sd = root_mix, weights = c(1, 1)),
    split = random_variance_allocation("split", terms = "study", target = "sd_component",
                                       scale = "total_variance", parent = allocation_ref("root", "study"),
                                       weights = c(1, 1))
  )
  fit_m <- brma.mv(
    yi = y, V = diag(0.04, 8L), random = list(~diag(1 + x | study), ~1 | drug),
    measure = "SMD", data = d, prior_effect = prior("point", list(0)),
    prior_heterogeneity = law_mix, standardize_continuous_predictors = FALSE,
    chains = 2L, sample = 600L, burnin = 150L, adapt = 150L,
    seed = 72L, silent = TRUE, convergence_checks = NULL
  )
  ref_cont <- 0.5 * stats::integrate(
    function(s) stats::dgamma(s, 2, 1) * stats::pgamma(0.2 * exp(0.5 * s), 3, 6),
    0, Inf, rel.tol = 1e-11, abs.tol = 0
  )$value
  ref_dens <- 0.5 * stats::integrate(
    function(s) {
      ld <- stats::dgamma(s, 2, 1, log = TRUE) + 0.5 * s + stats::dgamma(0.2 * exp(0.5 * s), 3, 6, log = TRUE)
      ifelse(is.finite(ld), exp(ld), 0)
    },
    0, 40, rel.tol = 1e-11, abs.tol = 0
  )$value

  for (cond in c(TRUE, FALSE)) {
    h_open <- hypothesis(fit_m, "0 < study: tau(x) < 0.2", conditional = cond,
                         standardized_coefficients = TRUE, include_probabilities = TRUE)
    h_closed <- hypothesis(fit_m, "0 <= study: tau(x) < 0.2", conditional = cond,
                           standardized_coefficients = TRUE, include_probabilities = TRUE)
    h_var <- hypothesis(fit_m, "0 <= study: tau2(x) < 0.04", conditional = cond,
                        standardized_coefficients = TRUE, include_probabilities = TRUE)
    h_lt <- hypothesis(fit_m, "study: tau(x) < 0.2", conditional = cond,
                       standardized_coefficients = TRUE, include_probabilities = TRUE)
    h_pt <- hypothesis(fit_m, "study: tau(x) = 0.2", conditional = cond,
                       standardized_coefficients = TRUE, density_method = "KDE", include_densities = TRUE)

    expect_equal(h_open$prior_prob_alt, ref_cont, tolerance = 1e-7)
    expect_equal(h_closed$prior_prob_alt, 0.5 + ref_cont, tolerance = 1e-7)
    expect_equal(h_var$prior_prob_alt, 0.5 + ref_cont, tolerance = 1e-7)
    expect_equal(h_lt$prior_prob_alt, 0.5 + ref_cont, tolerance = 1e-7)
    expect_equal(h_pt$prior_density, ref_dens, tolerance = 1e-7)

    pl <- prepare_plot(fit_m, "prior", "study: tau(x)", conditional = cond,
                       n_points = 5L, prior_range = c(0.1, 0.3))$payload
    expect_equal(pl$curves$y[3L], ref_dens, tolerance = 1e-6)
    pl0 <- prepare_plot(fit_m, "prior", "study: tau(x)", conditional = cond,
                        n_points = 5L, prior_range = c(0, 0.3))$payload
    expect_true(any(abs(pl0$spikes$x - 0) < 1e-12 & abs(pl0$spikes$mass - 0.5) < 1e-12))
  }
})

test_that("R7 P1.3: two-coordinate meta-regression resolves Student-t tails and point densities", {
  set.seed(73)
  n <- 30L
  d <- data.frame(x = rep(c(-1, 1), length.out = n), z = rep(c(-1, 0, 1), length.out = n), se = rep(0.05, n))
  d$y <- 0.2 * d$x + 0.88 * d$z + stats::rnorm(n, sd = 0.05)
  fit_nt <- BMA(
    yi = y, sei = se, mods = ~ x + z, data = d, measure = "SMD",
    standardize_continuous_predictors = FALSE,
    prior_effect = prior("point", list(0)), prior_effect_null = NULL,
    prior_mods = list(x = prior("normal", list(0, 0.1)), z = prior("t", list(0, 0.05, 5))),
    prior_mods_null = list(x = NULL, z = NULL),
    prior_heterogeneity = prior("point", list(0)), prior_heterogeneity_null = NULL,
    chains = 2L, sample = 600L, burnin = 150L, adapt = 150L,
    seed = 73L, silent = TRUE, convergence_checks = NULL
  )
  ref_abv <- function(a) {
    stats::integrate(function(u) stats::dnorm(u, 0, 0.1) * stats::pt((a - u) / 0.05, 5, lower.tail = FALSE),
                     -Inf, Inf, rel.tol = 1e-11, abs.tol = 0)$value
  }
  ref_d1 <- stats::integrate(function(u) stats::dnorm(u, 0, 0.1) * stats::dt((1 - u) / 0.05, 5) / 0.05,
                             -Inf, Inf, rel.tol = 1e-11, abs.tol = 0)$value
  h_c <- hypothesis(fit_nt, "1 < x + z <= 1.1 vs 1.1 < x + z <= 1.2",
                    conditional = FALSE, include_probabilities = TRUE)
  h_p <- hypothesis(fit_nt, "x + z = 1", conditional = FALSE, density_method = "KDE", include_densities = TRUE)
  expect_equal(h_c$prior_prob_alt, ref_abv(1.0) - ref_abv(1.1), tolerance = 1e-7)
  expect_equal(h_c$prior_prob_null, ref_abv(1.1) - ref_abv(1.2), tolerance = 1e-7)
  expect_equal(h_p$prior_density, ref_d1, tolerance = 1e-7)
})

test_that("R7 P1.4: centered scale_shift prior CDF, density, and display agree across lognormal and general laws", {
  set.seed(1011)
  d <- data.frame(x = rep(1:12, 10L), se = 0.025)
  d$y <- stats::rnorm(nrow(d), 0, sqrt(d$se^2 + (0.3 * exp(1.1 * as.numeric(scale(d$x))))^2))
  fit_sc <- BMA(
    yi = y, sei = se, scale = ~ x, data = d, measure = "SMD",
    prior_effect = prior("point", list(0)), prior_effect_null = NULL,
    prior_heterogeneity = prior("lognormal", list(log(0.3), 0.10)),
    prior_heterogeneity_null = NULL,
    prior_scale = list(x = prior("normal", list(0, 0.25))),
    prior_scale_null = list(x = prior("point", list(0))),
    chains = 2L, sample = 800L, burnin = 200L, adapt = 200L,
    seed = 82L, silent = TRUE, convergence_checks = NULL
  )
  sig <- mean(d$x) / stats::sd(d$x) * 0.25
  s_tot <- sqrt(0.10^2 + sig^2)
  f_ref <- function(v) 0.5 * stats::plnorm(v, log(0.3), 0.10) + 0.5 * stats::plnorm(v, log(0.3), s_tot)
  d_ref <- function(v) 0.5 * stats::dlnorm(v, log(0.3), 0.10) + 0.5 * stats::dlnorm(v, log(0.3), s_tot)

  h_sc <- hypothesis(fit_sc, "tau <= 0.03 vs 0.03 < tau <= 0.035",
                     conditional = FALSE, include_probabilities = TRUE)
  h_sc_pt <- hypothesis(fit_sc, "tau = 0.03", conditional = FALSE, density_method = "KDE", include_densities = TRUE)
  cur_sc <- prepare_plot(fit_sc, "prior", "tau", conditional = FALSE,
                         standardized_coefficients = FALSE,
                         n_points = 3L, prior_range = c(0.025, 0.035))$payload$curves
  expect_equal(h_sc$prior_prob_alt, f_ref(0.03), tolerance = 1e-10)
  expect_equal(h_sc$prior_prob_null, f_ref(0.035) - f_ref(0.03), tolerance = 1e-10)
  expect_equal(h_sc_pt$prior_density, d_ref(0.03), tolerance = 1e-10)
  expect_equal(cur_sc$y, d_ref(cur_sc$x), tolerance = 1e-10)

  # General non-lognormal continuous law (Gamma(3, 6)) in scale_shift
  fit_gam <- BMA(
    yi = y, sei = se, scale = ~ x, data = d, measure = "SMD",
    prior_effect = prior("point", list(0)), prior_effect_null = NULL,
    prior_heterogeneity = prior("gamma", list(3, 6)),
    prior_heterogeneity_null = NULL,
    prior_scale = list(x = prior("normal", list(0, 0.25))),
    prior_scale_null = list(x = NULL),
    only_priors = TRUE
  )
  ref_g_d <- stats::integrate(function(s) {
    ld <- stats::dnorm(s, 0, sig, log = TRUE) - s + stats::dgamma(0.03 * exp(-s), 3, 6, log = TRUE)
    ifelse(is.finite(ld), exp(ld), 0)
  }, -20, 20, rel.tol = 1e-11, abs.tol = 0)$value
  ref_g_p <- stats::integrate(function(s) {
    stats::dnorm(s, 0, sig) * stats::pgamma(0.03 * exp(-s), 3, 6)
  }, -20, 20, rel.tol = 1e-11, abs.tol = 0)$value
  got_g <- RoBMA:::.scale_shift_law_prob(prior("gamma", list(3, 6)), 0, sig, 0.03)
  cur_g <- prepare_plot(fit_gam, "prior", "tau", conditional = FALSE,
                        standardized_coefficients = FALSE,
                        n_points = 3L, prior_range = c(0.02, 0.04))$payload$curves
  expect_equal(unname(got_g[["density"]]), ref_g_d, tolerance = 1e-8)
  expect_equal(unname(got_g[["below"]]), ref_g_p, tolerance = 1e-8)
  expect_equal(cur_g$y[2L], ref_g_d, tolerance = 1e-8)
})

test_that("R7 P2.1 & P2.2: adaptive fallbacks preserve unnamed fields and fixed-root singular products resolve small thresholds", {
  # P2.1: Half-Cauchy(0, 0.5) * sqrt(Beta(0.5, 0.5) * Beta(0.5, 0.5)) at 0.2
  d <- data.frame(
    y = c(0.10, -0.08, 0.15, 0.04, -0.06, 0.12, 0.05, -0.03),
    x = rep(c(-1, 1), 4L),
    study = rep(1:4, each = 2L),
    drug = seq_len(8L)
  )
  law_hc <- prior_random(
    root = random_variance_allocation("root", terms = c(study = "study", drug = "drug"),
                                      sd = prior("cauchy", list(0, 0.5), list(0, Inf)), weights = c(0.5, 0.5)),
    split = random_variance_allocation("split", terms = "study", target = "sd_component",
                                       scale = "total_variance", parent = allocation_ref("root", "study"),
                                       weights = c(0.5, 0.5))
  )
  fit_hc <- brma.mv(
    yi = y, V = diag(0.04, 8L), random = list(~diag(1 + x | study), ~1 | drug),
    measure = "SMD", data = d, prior_effect = prior("point", list(0)),
    prior_heterogeneity = law_hc, standardize_continuous_predictors = FALSE,
    chains = 2L, sample = 500L, burnin = 150L, adapt = 150L,
    seed = 75L, silent = TRUE, convergence_checks = NULL
  )
  ref_hc <- stats::integrate(function(th1) {
    vapply(th1, function(a1) {
      stats::integrate(function(th2) (2 / pi)^2 * (2 * stats::pcauchy(0.2 / (sin(a1) * sin(th2)), 0, 0.5) - 1),
                       0, pi / 2, rel.tol = 1e-9, abs.tol = 0)$value
    }, 0)
  }, 0, pi / 2, rel.tol = 1e-9, abs.tol = 0)$value
  h_hc <- hypothesis(fit_hc, "study: tau(x) < 0.2", standardized_coefficients = TRUE, include_probabilities = TRUE)
  expect_equal(h_hc$prior_prob_alt, ref_hc, tolerance = 1e-6)

  # P2.2: fixed unit root + two Beta(0.5, 0.5) shares at small thresholds 0.001, 0.005, 0.01, 0.015
  sp05 <- list(id = "s", law = prior("beta", list(0.5, 0.5)), reverse = FALSE)
  st_fix <- list(fixed = FALSE, shift = 1, slope = 0, law = prior("point", list(1)),
                 split = sp05, secondary = sp05, additional = list())
  for (at in c(0.001, 0.005, 0.01, 0.015)) {
    ref_f <- stats::integrate(function(th1) {
      (2 / pi) * (2 / pi) * asin(pmin(1, at / sin(th1)))
    }, 0, pi / 2, rel.tol = 1e-11, abs.tol = 0)$value
    got_f <- RoBMA:::.scalar_probability(st_fix, at, need = "probability")
    expect_equal(got_f$below, ref_f, tolerance = 1e-7)
    expect_equal(got_f$below + got_f$above, 1, tolerance = 1e-10)
  }
})

test_that("R8 P1.1 & P1.2: unequal-pivot logical regions and transformed scalar targets preserve exact atoms", {
  # P1.1: unequal positive/negative pivots, strict/inclusive bounds, and negations
  set.seed(801)
  n <- 20L
  d_mp <- data.frame(x = rep(c(-1, 1), length.out = n), se = rep(0.2, n))
  d_mp$y <- 0.45 + 0.05 * d_mp$x + stats::rnorm(n, sd = 0.2)
  fit_mp <- BMA(
    yi = y, sei = se, mods = ~ x, data = d_mp, measure = "SMD",
    standardize_continuous_predictors = FALSE,
    prior_effect = prior("point", list(0.45)), prior_effect_null = NULL,
    prior_mods = list(x = prior("normal", list(0, 0.2))),
    prior_mods_null = list(x = prior("point", list(0))),
    prior_heterogeneity = prior("point", list(0)), prior_heterogeneity_null = NULL,
    chains = 2L, sample = 600L, burnin = 150L, adapt = 150L,
    seed = 801L, silent = TRUE, convergence_checks = NULL
  )
  h_53 <- hypothesis(fit_mp, "5*intercept + 5*x > -5 & 3*intercept + 3*x <= 1.35",
                     conditional = FALSE, include_probabilities = TRUE)
  h_65 <- hypothesis(fit_mp, "6*intercept + 6*x > -6 & 5*intercept + 5*x <= 2.25",
                     conditional = FALSE, include_probabilities = TRUE)
  h_strict <- hypothesis(fit_mp, "5*intercept + 5*x > -5 & 3*intercept + 3*x < 1.35",
                         conditional = FALSE, include_probabilities = TRUE)
  h_neg_piv <- hypothesis(fit_mp, "-5*intercept - 5*x < 5 & -3*intercept - 3*x >= -1.35",
                          conditional = FALSE, include_probabilities = TRUE)
  h_not <- hypothesis(fit_mp, "!(6*intercept + 6*x > -6 & 5*intercept + 5*x <= 2.25)",
                      conditional = FALSE, include_probabilities = TRUE)
  p_cont <- 0.5 * (stats::pnorm(0, 0, 0.2) - stats::pnorm(-1.45, 0, 0.2))
  expect_equal(h_53$prior_prob_alt, 0.5 + p_cont, tolerance = 1e-12)
  expect_equal(h_65$prior_prob_alt, 0.5 + p_cont, tolerance = 1e-12)
  expect_equal(h_65$BF10, h_53$BF10, tolerance = 1e-12)
  expect_equal(h_strict$prior_prob_alt, p_cont, tolerance = 1e-12)
  expect_equal(h_neg_piv$prior_prob_alt, 0.5 + p_cont, tolerance = 1e-12)
  expect_equal(h_not$prior_prob_alt, 1 - (0.5 + p_cont), tolerance = 1e-12)

  # P1.2: transformed scalar targets (10*tau and log_tau_intercept) preserve atoms and refuse point tests
  set.seed(802)
  d_sc <- data.frame(x = rep(1:10, 6L), se = 0.05)
  d_sc$y <- stats::rnorm(nrow(d_sc), 0, sqrt(d_sc$se^2 + 0.11^2))
  fit_sc11 <- BMA(
    yi = y, sei = se, scale = ~ x, data = d_sc, measure = "SMD",
    prior_effect = prior("point", list(0)), prior_effect_null = NULL,
    prior_heterogeneity = prior("point", list(0.11)), prior_heterogeneity_null = NULL,
    prior_scale = list(x = prior("normal", list(0, 0.25))),
    prior_scale_null = list(x = prior("point", list(0))),
    chains = 2L, sample = 500L, burnin = 150L, adapt = 150L,
    seed = 802L, silent = TRUE, convergence_checks = NULL
  )
  h_t0 <- hypothesis(fit_sc11, "tau < 0.11", conditional = FALSE, include_probabilities = TRUE)
  h_t10 <- hypothesis(fit_sc11, "10*tau < 1.1", conditional = FALSE, include_probabilities = TRUE)
  h_t10_int <- hypothesis(fit_sc11, "0 < 10*tau < 1.1", conditional = FALSE, include_probabilities = TRUE)
  h_t_logi <- hypothesis(fit_sc11, "10*tau > 0.5 & 3*tau <= 0.33", conditional = FALSE, include_probabilities = TRUE)
  expect_equal(h_t0$prior_prob_alt, 0.25, tolerance = 1e-12)
  expect_equal(h_t10$prior_prob_alt, 0.25, tolerance = 1e-12)
  expect_equal(h_t10_int$prior_prob_alt, 0.25, tolerance = 1e-12)
  expect_equal(h_t10$BF10, h_t0$BF10, tolerance = 1e-12)
  expect_true(h_t_logi$prior_prob_alt > 0.5 && h_t_logi$prior_prob_alt < 0.75)
  expect_error(hypothesis(fit_sc11, "tau = 0.11", conditional = FALSE), class = "BayesTools_point_mass_at_null")
  expect_error(hypothesis(fit_sc11, "10*tau = 1.1", conditional = FALSE), class = "BayesTools_point_mass_at_null")

  fit_sc10 <- BMA(
    yi = y, sei = se, scale = ~ x, data = d_sc, measure = "SMD",
    prior_effect = prior("point", list(0)), prior_effect_null = NULL,
    prior_heterogeneity = prior("point", list(0.1)), prior_heterogeneity_null = NULL,
    prior_scale = list(x = prior("normal", list(0, 0.25))),
    prior_scale_null = list(x = prior("point", list(0))),
    chains = 2L, sample = 500L, burnin = 150L, adapt = 150L,
    seed = 803L, silent = TRUE, convergence_checks = NULL
  )
  l10 <- sprintf("%.17g", log(0.1))
  h_log_lt <- hypothesis(fit_sc10, paste("log_tau_intercept <", l10),
                         conditional = FALSE, include_probabilities = TRUE)
  expect_equal(h_log_lt$prior_prob_alt, 0.25, tolerance = 1e-12)
  expect_error(hypothesis(fit_sc10, paste("log_tau_intercept =", l10), conditional = FALSE),
               class = "BayesTools_point_mass_at_null")
})

test_that("R8 P1.3, P2.1 & P2.2: nearly centered scale_shift, singular upper bounded scale_shift, and singular convolutions resolve", {
  # P1.3: nearly centered predictor with Beta(0.5, 0.5) root on unlogged and logged scales
  set.seed(804)
  x_nc <- rep(c(-0.9996, 1.0004), 30L)
  d_nc <- data.frame(x = x_nc, se = 0.05)
  d_nc$y <- stats::rnorm(nrow(d_nc), 0, sqrt(d_nc$se^2 + 0.5^2))
  fit_nc <- BMA(
    yi = y, sei = se, scale = ~ x, data = d_nc, measure = "SMD",
    prior_effect = prior("point", list(0)), prior_effect_null = NULL,
    prior_heterogeneity = prior("beta", list(0.5, 0.5)), prior_heterogeneity_null = NULL,
    prior_scale = list(x = prior("normal", list(0, 0.25))),
    prior_scale_null = list(x = NULL),
    chains = 2L, sample = 500L, burnin = 150L, adapt = 150L,
    seed = 804L, silent = TRUE, convergence_checks = NULL
  )
  sig_nc <- mean(x_nc) / stats::sd(x_nc) * 0.25
  ref_nc <- stats::integrate(function(z) {
    s <- sig_nc * z
    y <- 0.94 * exp(-s)
    ifelse(y < 1, stats::dnorm(z) * exp(-s) * stats::dbeta(y, 0.5, 0.5), 0)
  }, log(0.94) / sig_nc, 12, rel.tol = 1e-11, abs.tol = 0)$value
  h_nc <- hypothesis(fit_nc, "tau = 0.94", conditional = FALSE, density_method = "KDE", include_densities = TRUE)
  h_nc_log <- hypothesis(fit_nc, sprintf("log_tau_intercept = %.17g", log(0.94)),
                         conditional = FALSE, density_method = "KDE", include_densities = TRUE)
  expect_equal(h_nc$prior_density, ref_nc, tolerance = 1e-7)
  expect_equal(h_nc_log$prior_density, 0.94 * ref_nc, tolerance = 1e-7)

  # P2.2: centered Beta(1, 0.25) root point tests and prepare_plot()
  set.seed(805)
  x_b <- rep(1:10, 6L)
  d_b <- data.frame(x = x_b, se = 0.05)
  d_b$y <- stats::rnorm(nrow(d_b), 0, sqrt(d_b$se^2 + 0.6^2))
  fit_b125 <- BMA(
    yi = y, sei = se, scale = ~ x, data = d_b, measure = "SMD",
    prior_effect = prior("point", list(0)), prior_effect_null = NULL,
    prior_heterogeneity = prior("beta", list(1, 0.25)), prior_heterogeneity_null = NULL,
    prior_scale = list(x = prior("normal", list(0, 0.25))),
    prior_scale_null = list(x = NULL),
    chains = 2L, sample = 500L, burnin = 150L, adapt = 150L,
    seed = 805L, silent = TRUE, convergence_checks = NULL
  )
  sig_b <- mean(x_b) / stats::sd(x_b) * 0.25
  ref_b125 <- function(at) {
    stats::integrate(function(u) {
      t_val <- 1 - u^4
      stats::dlnorm(at, log(t_val), sig_b)
    }, 0, 1, rel.tol = 1e-11, abs.tol = 0)$value
  }
  for (at in c(0.55, 0.60, 1.00)) {
    hb <- hypothesis(fit_b125, sprintf("tau = %.2f", at),
                     conditional = FALSE, density_method = "KDE", include_densities = TRUE)
    expect_equal(hb$prior_density, ref_b125(at), tolerance = 1e-6)
  }
  pl_tau <- prepare_plot(fit_b125, "prior", "tau", standardized_coefficients = FALSE, n_points = 31L)
  pl_log <- prepare_plot(fit_b125, "prior", "log_tau_intercept", standardized_coefficients = FALSE, n_points = 31L)
  expect_true(all(is.finite(pl_tau$payload$curves$y)))
  expect_true(all(is.finite(pl_log$payload$curves$y)))

  # P2.1: singular Beta(0.25, 0.25), Beta(0.6, 0.6) meeting, and Gamma(0.25, 1) convolutions via hypothesis()
  set.seed(806)
  d_c <- data.frame(x = rep(c(-1, 1), 15L), z = rep(c(-1, 0, 1), 10L), se = 0.2)
  d_c$y <- 0.6 * d_c$x + 0.6 * d_c$z + stats::rnorm(nrow(d_c), sd = 0.2)
  fit_b25 <- BMA(
    yi = y, sei = se, mods = ~ x + z, data = d_c, measure = "SMD",
    standardize_continuous_predictors = FALSE,
    prior_effect = prior("point", list(0)), prior_effect_null = NULL,
    prior_mods = list(x = prior("beta", list(0.25, 0.25)), z = prior("beta", list(0.25, 0.25))),
    prior_mods_null = list(x = NULL, z = NULL),
    prior_heterogeneity = prior("point", list(0)), prior_heterogeneity_null = NULL,
    chains = 2L, sample = 500L, burnin = 150L, adapt = 150L,
    seed = 806L, silent = TRUE, convergence_checks = NULL
  )
  ref_b25 <- stats::integrate(function(u) {
    d <- 0.75 * u^4
    exp(-lbeta(0.25, 0.25) - 0.75 * log(d) - 0.75 * log1p(-d)) *
      stats::pbeta(0.25 + d, 0.25, 0.25, lower.tail = FALSE) * 3 * u^3
  }, 0, 1, rel.tol = 1e-11, abs.tol = 0)$value
  h_b25 <- hypothesis(fit_b25, "x + z > 1.25", conditional = FALSE, include_probabilities = TRUE)
  expect_equal(h_b25$prior_prob_alt, ref_b25, tolerance = 1e-7)

  fit_b6 <- BMA(
    yi = y, sei = se, mods = ~ x + z, data = d_c, measure = "SMD",
    standardize_continuous_predictors = FALSE,
    prior_effect = prior("point", list(0)), prior_effect_null = NULL,
    prior_mods = list(x = prior("beta", list(0.6, 0.6)), z = prior("beta", list(0.6, 0.6))),
    prior_mods_null = list(x = NULL, z = NULL),
    prior_heterogeneity = prior("point", list(0)), prior_heterogeneity_null = NULL,
    chains = 2L, sample = 500L, burnin = 150L, adapt = 150L,
    seed = 807L, silent = TRUE, convergence_checks = NULL
  )
  exact_b6 <- exp(lbeta(0.2, 0.2) - 2 * lbeta(0.6, 0.6))
  h_b6 <- hypothesis(fit_b6, "x + z = 1", conditional = FALSE, density_method = "KDE", include_densities = TRUE)
  expect_equal(h_b6$prior_density, exact_b6, tolerance = 1e-6)

  d_g <- data.frame(x = rep(c(-1, 1), 15L), z = rep(c(-1, 0, 1), 10L), se = 0.2)
  d_g$y <- 0.15 * d_g$x + 0.15 * d_g$z + stats::rnorm(nrow(d_g), sd = 0.2)
  fit_g25 <- BMA(
    yi = y, sei = se, mods = ~ x + z, data = d_g, measure = "SMD",
    standardize_continuous_predictors = FALSE,
    prior_effect = prior("point", list(0)), prior_effect_null = NULL,
    prior_mods = list(x = prior("gamma", list(0.25, 1)), z = prior("gamma", list(0.25, 1))),
    prior_mods_null = list(x = NULL, z = NULL),
    prior_heterogeneity = prior("point", list(0)), prior_heterogeneity_null = NULL,
    chains = 2L, sample = 500L, burnin = 150L, adapt = 150L,
    seed = 808L, silent = TRUE, convergence_checks = NULL
  )
  h_g25 <- hypothesis(fit_g25, "x + z = 0.3", conditional = FALSE, density_method = "KDE", include_densities = TRUE)
  expect_equal(h_g25$prior_density, stats::dgamma(0.3, 0.5, 1), tolerance = 1e-6)
})

test_that("R9 P1.1, P2.1, P2.2 & P2.3: multi-coordinate atoms, multiway validation, boundary limits, and weighted decimal singular contrasts", {
  pt <- function(v) prior("point", list(v))

  # P1.1: multi-coordinate fixed atom 0.1 + 0.2 + 0.3 == 0.6 agrees across prior & posterior under unequal pivots
  d_m <- expand.grid(x = c(-1, 1), z = c(-1, 1), u = c(-1, 1), rep = 1:4)
  d_m$se <- 0.35
  d_m$y <- 0.1 + 0.2 * d_m$x + 0.3 * d_m$z - 0.07 * d_m$u + rep(c(-0.1, 0.12, -0.17, 0.15), each = 8L)
  fit_m <- BMA(
    yi = y, sei = se, data = d_m, measure = "SMD", mods = ~ x + z + u,
    prior_effect = pt(0.1), prior_effect_null = NULL,
    prior_mods = list(x = pt(0.2), z = pt(0.3), u = prior("normal", list(0, 0.2))),
    prior_mods_null = list(x = NULL, z = NULL, u = pt(0)),
    prior_heterogeneity = pt(0), prior_heterogeneity_null = NULL,
    standardize_continuous_predictors = FALSE,
    chains = 2L, sample = 600L, adapt = 200L, burnin = 150L,
    seed = 901L, silent = TRUE, convergence_checks = NULL
  )
  h_a <- hypothesis(fit_m, "3*intercept + 3*x + 3*z + 3*u > -3 & intercept + x + z + u <= 0.6",
                    conditional = FALSE, include_probabilities = TRUE)
  h_b <- hypothesis(fit_m, "intercept + x + z + u > -1 & 10*intercept + 10*x + 10*z + 10*u <= 6",
                    conditional = FALSE, include_probabilities = TRUE)
  h_c <- hypothesis(fit_m, "!(intercept + x + z + u > 0.6 | 3*intercept + 3*x + 3*z + 3*u <= -3)",
                    conditional = FALSE, include_probabilities = TRUE)
  expect_equal(h_a$prior_prob_alt, h_b$prior_prob_alt, tolerance = 1e-12)
  expect_equal(h_a$posterior_prob_alt, h_b$posterior_prob_alt, tolerance = 1e-12)
  expect_equal(h_a$BF10, h_b$BF10, tolerance = 1e-12)
  expect_equal(h_c$BF10, h_b$BF10, tolerance = 1e-12)

  # P2.1: multiway validation rejects overlapping scaled atoms and accepts valid mixed-pivot partitions
  set.seed(902)
  d_mw <- data.frame(x = rep(1:10, 6L), se = 0.1)
  d_mw$y <- stats::rnorm(nrow(d_mw), 0, 0.15)
  fit_39 <- BMA(
    yi = y, sei = se, data = d_mw, measure = "SMD", scale = ~ x,
    prior_effect = pt(0), prior_effect_null = NULL,
    prior_scale = list(x = prior("normal", list(0, 0.25))), prior_scale_null = list(x = pt(0)),
    prior_heterogeneity = pt(0.39), prior_heterogeneity_null = NULL,
    chains = 2L, sample = 600L, adapt = 200L, burnin = 150L,
    seed = 902L, silent = TRUE, convergence_checks = NULL
  )
  expect_error(
    hypothesis(fit_39, "3*tau <= 1.17 vs 0.39 <= tau < 0.42 vs tau >= 0.42", conditional = FALSE),
    class = "BayesTools_hypothesis_statement"
  )
  h_valid39 <- hypothesis(fit_39, "3*tau < 1.17 vs 0.39 <= tau < 0.42 vs tau >= 0.42",
                          conditional = FALSE, include_probabilities = TRUE)
  expect_equal(sum(h_valid39$prior_prob_alt), 1, tolerance = 1e-12)
  expect_equal(sum(h_valid39$posterior_prob_alt), 1, tolerance = 1e-12)

  fit_11 <- BMA(
    yi = y, sei = se, data = d_mw, measure = "SMD", scale = ~ x,
    prior_effect = pt(0), prior_effect_null = NULL,
    prior_scale = list(x = prior("normal", list(0, 0.25))), prior_scale_null = list(x = pt(0)),
    prior_heterogeneity = pt(0.11), prior_heterogeneity_null = NULL,
    chains = 2L, sample = 600L, adapt = 200L, burnin = 150L,
    seed = 903L, silent = TRUE, convergence_checks = NULL
  )
  h_valid11 <- hypothesis(fit_11, "10*tau < 1.1 vs 0.11 <= tau < 0.12 vs tau >= 0.12",
                          conditional = FALSE, include_probabilities = TRUE)
  expect_equal(sum(h_valid11$prior_prob_alt), 1, tolerance = 1e-12)
  expect_equal(sum(h_valid11$posterior_prob_alt), 1, tolerance = 1e-12)
  expect_error(
    hypothesis(fit_11, "tau <= 0.11 vs 1.1 <= 10*tau < 1.2 vs tau >= 0.12", conditional = FALSE),
    class = "BayesTools_hypothesis_statement"
  )

  # P2.2: Gamma(0.5, 2) + Gamma(0.5, 2) at exact boundary 0 has prior density 2; Gamma(0.25, 2) raises infinite ordinate
  d_b <- expand.grid(x = c(-1, 1), z = c(-1, 1), rep = 1:6)
  d_b$se <- 0.35
  d_b$y <- 0.05 * d_b$x + 0.03 * d_b$z + rep(c(-0.1, 0.2, -0.18, 0.15, -0.02, -0.05), each = 4L)
  fit_g5 <- brma(
    yi = y, sei = se, data = d_b, measure = "SMD", mods = ~ x + z,
    prior_effect = pt(0), prior_mods = list(x = prior("gamma", list(0.5, 2)), z = prior("gamma", list(0.5, 2))),
    prior_heterogeneity = pt(0), standardize_continuous_predictors = FALSE,
    chains = 2L, sample = 500L, adapt = 200L, burnin = 150L,
    seed = 904L, silent = TRUE, convergence_checks = NULL
  )
  h_g5_0 <- hypothesis(fit_g5, "x + z = 0", conditional = FALSE, density_method = "KDE", include_densities = TRUE)
  expect_equal(h_g5_0$prior_density, 2, tolerance = 1e-12)

  fit_g25b <- brma(
    yi = y, sei = se, data = d_b, measure = "SMD", mods = ~ x + z,
    prior_effect = pt(0), prior_mods = list(x = prior("gamma", list(0.25, 2)), z = prior("gamma", list(0.25, 2))),
    prior_heterogeneity = pt(0), standardize_continuous_predictors = FALSE,
    chains = 2L, sample = 500L, adapt = 200L, burnin = 150L,
    seed = 905L, silent = TRUE, convergence_checks = NULL
  )
  expect_error(
    hypothesis(fit_g25b, "x + z = 0", conditional = FALSE, density_method = "KDE"),
    class = "BayesTools_infinite_ordinate"
  )

  # P2.3: weighted singular Beta(1, 0.25) - 0.3 * Uniform(0, 1) = 0.7 resolves cleanly
  d_bu <- expand.grid(x = c(-1, 1), z = c(-1, 1), rep = 1:6)
  d_bu$se <- 0.35
  d_bu$y <- 0.9 * d_bu$x + 0.62 * d_bu$z + rep(c(-0.1, 0.2, -0.18, 0.15, -0.02, -0.05), each = 4L)
  fit_bu <- brma(
    yi = y, sei = se, data = d_bu, measure = "SMD", mods = ~ x + z,
    prior_effect = pt(0), prior_mods = list(x = prior("beta", list(1, 0.25)), z = prior("uniform", list(0, 1))),
    prior_heterogeneity = pt(0), standardize_continuous_predictors = FALSE,
    chains = 2L, sample = 500L, adapt = 200L, burnin = 150L,
    seed = 906L, silent = TRUE, convergence_checks = NULL
  )
  h_dec <- hypothesis(fit_bu, "x - 0.3*z = 0.7", conditional = FALSE, density_method = "KDE", include_densities = TRUE)
  h_int <- hypothesis(fit_bu, "10*x - 3*z = 7", conditional = FALSE, density_method = "KDE", include_densities = TRUE)
  expect_equal(h_dec$prior_density, ((1 - 0.7)^0.25 - (2^(-54))^0.25) / 0.3, tolerance = 1e-6)
  expect_equal(h_int$prior_density * 10, 0.3^(-0.75), tolerance = 1e-6)
})

test_that("R10 P1.1, P1.2, P2.1, P2.2, P2.4 & P3.1: offset ordinates, posterior-overlap rejection, mixed-pivot partitions, and standardized contrasts", {
  pt <- function(v) prior("point", list(v))

  # P1.1 & P2.1: fitted brma with fixed offset and paired singular Beta priors
  d_b <- expand.grid(x = c(-1, 1), z = c(-1, 1), block = 1:6)
  d_b$se <- 0.4
  d_b$y <- 0.3 + 0.82 * d_b$x + 0.79 * d_b$z + rep(c(-0.1, 0.05, -0.02, 0.08, 0.07, -0.09), each = 4L)
  fit_b5 <- brma(
    yi = y, sei = se, data = d_b, measure = "SMD", mods = ~ x + z,
    prior_effect = pt(0.3), prior_mods = list(x = prior("beta", list(1, 0.5)), z = prior("beta", list(1, 0.5))),
    prior_heterogeneity = pt(0), standardize_continuous_predictors = FALSE,
    chains = 2L, sample = 400L, adapt = 200L, burnin = 150L,
    seed = 910L, silent = TRUE, convergence_checks = NULL
  )
  expect_error(
    hypothesis(fit_b5, "intercept + x - 0.3*z = 1", conditional = FALSE, density_method = "KDE"),
    class = "BayesTools_infinite_ordinate"
  )
  h_pair <- hypothesis(fit_b5, "x - 0.9*z = 0.1", conditional = FALSE, density_method = "KDE", include_densities = TRUE)
  expect_equal(h_pair$prior_density, asinh(sqrt(0.9 / 2^(-55))) / (2 * sqrt(0.9)), tolerance = 1e-10)

  fit_b55 <- brma(
    yi = y, sei = se, data = d_b, measure = "SMD", mods = ~ x + z,
    prior_effect = pt(0.3), prior_mods = list(x = prior("beta", list(1, 0.55)), z = prior("beta", list(1, 0.55))),
    prior_heterogeneity = pt(0), standardize_continuous_predictors = FALSE,
    chains = 2L, sample = 400L, adapt = 200L, burnin = 150L,
    seed = 911L, silent = TRUE, convergence_checks = NULL
  )
  h_off55 <- hypothesis(fit_b55, "intercept + x - 0.3*z = 1", conditional = FALSE, density_method = "KDE", include_densities = TRUE)
  expect_equal(h_off55$prior_density, 0.55 * 0.55 * 0.3^(-0.45) / 0.1, tolerance = 1e-10)

  # P1.2, P2.2 & P3.1: standalone multiway overlap/disjointness including rounded draws and extreme scales
  law_n <- prior("normal", list(0, 0.3))
  set.seed(941)
  x_round <- round(stats::rnorm(2000L, 0.12, 0.1), 2)
  expect_error(
    hypothesis(x_round, "10*x <= 1 vs 0.3 < 3*x < 0.75 vs x >= 0.25", prior = law_n, parameter = "x"),
    class = "BayesTools_hypothesis_statement"
  )
  expect_error(
    hypothesis(x_round, "10*x < 1 vs 0.3 <= 3*x < 0.75 vs x >= 0.25", prior = law_n, parameter = "x"),
    class = "BayesTools_hypothesis_statement"
  )
  expect_error(
    hypothesis(x_round, "1e-200*x < 2e-201 vs 2e-201 < 2e-200*x < 5e-201 vs x >= 0.25", prior = law_n, parameter = "x"),
    class = "BayesTools_hypothesis_statement"
  )
  h_ctrl <- hypothesis(x_round, "x < 0.01 vs 0.01 <= x < 0.25 vs x >= 0.25",
                       prior = law_n, parameter = "x", include_probabilities = TRUE)
  h_scaled <- hypothesis(x_round, "5*x < 0.05 vs 0.03 <= 3*x < 0.75 vs x >= 0.25",
                         prior = law_n, parameter = "x", include_probabilities = TRUE)
  expect_equal(h_scaled$BF10, h_ctrl$BF10, tolerance = 1e-12)
  h_gap <- hypothesis(x_round, "-2*x >= 0.2 vs -0.25 <= 5*x < 1.25 vs -4*x <= -1",
                      prior = law_n, parameter = "x", include_probabilities = TRUE)
  expect_lt(sum(h_gap$prior_prob_alt), 1)
  expect_lte(sum(h_gap$posterior_prob_alt), 1)
  h_ctrl1 <- hypothesis(x_round, "x < 0.1 vs 0.1 <= x < 0.25 vs x >= 0.25",
                        prior = law_n, parameter = "x", include_probabilities = TRUE)
  h_huge <- hypothesis(x_round, "1e200*x < 1e199 vs 2e199 <= 2e200*x < 5e199 vs x >= 0.25",
                       prior = law_n, parameter = "x", include_probabilities = TRUE)
  expect_equal(h_huge$BF10, h_ctrl1$BF10, tolerance = 1e-12)

  # P2.2 on fitted BMA Gamma/point mixture: 3*tau < 0.33 vs 0.99 <= 9*tau < 1.125 vs tau >= 0.125
  d_gm <- data.frame(y = rep(c(0.1, -0.12, 0.18, -0.21, 0.02), 6L), se = 0.12)
  fit_gm <- BMA(
    yi = y, sei = se, data = d_gm, measure = "SMD",
    prior_effect = pt(0), prior_effect_null = NULL,
    prior_heterogeneity = list(pt(0.11), prior("gamma", list(2, 15))),
    prior_heterogeneity_null = pt(0),
    chains = 2L, sample = 500L, adapt = 200L, burnin = 150L,
    seed = 912L, silent = TRUE, convergence_checks = NULL
  )
  for (cond in c(FALSE, TRUE)) {
    h_ref <- hypothesis(fit_gm, "tau < 0.11 vs 0.11 <= tau < 0.125 vs tau >= 0.125",
                        conditional = cond, include_probabilities = TRUE)
    h_pos <- hypothesis(fit_gm, "3*tau < 0.33 vs 0.99 <= 9*tau < 1.125 vs tau >= 0.125",
                        conditional = cond, include_probabilities = TRUE)
    h_neg <- hypothesis(fit_gm, "-3*tau > -0.33 vs -1.125 < -9*tau <= -0.99 vs tau >= 0.125",
                        conditional = cond, include_probabilities = TRUE)
    expect_equal(h_pos$BF10, h_ref$BF10, tolerance = 1e-12)
    expect_equal(h_neg$BF10, h_ref$BF10, tolerance = 1e-12)
    expect_equal(sum(h_pos$posterior_prob_alt), 1, tolerance = 1e-12)
  }

  # P2.4: scaled contrasts on standardized continuous predictors match unscaled controls
  d_std <- expand.grid(x = 1:10, z = c(-1, 1), block = 1:3)
  d_std$se <- 0.35
  d_std$y <- 0.01 * (d_std$x - 5) + 0.03 * d_std$z + rep(c(0.1, -0.12, 0.02), each = 20L)
  n_std <- prior("normal", list(0, 0.35))
  fit_std <- brma(
    yi = y, sei = se, data = d_std, measure = "SMD", mods = ~ x + z,
    prior_effect = n_std, prior_mods = list(x = n_std, z = n_std),
    prior_heterogeneity = pt(0), standardize_continuous_predictors = TRUE,
    chains = 2L, sample = 500L, adapt = 200L, burnin = 150L,
    seed = 913L, silent = TRUE, convergence_checks = NULL
  )
  h_s1 <- hypothesis(fit_std, "x - z < 0 vs 0 <= x - z < 0.05 vs x - z >= 0.05", include_probabilities = TRUE)
  h_s3 <- hypothesis(fit_std, "3*(x - z) < 0 vs 0 <= x - z < 0.05 vs x - z >= 0.05", include_probabilities = TRUE)
  h_s7 <- hypothesis(fit_std, "7*(x - z) < 0 vs 0 <= x - z < 0.05 vs x - z >= 0.05", include_probabilities = TRUE)
  expect_equal(h_s3$BF10, h_s1$BF10, tolerance = 1e-12)
  expect_equal(h_s7$BF10, h_s1$BF10, tolerance = 1e-12)
  h_log1 <- hypothesis(fit_std, "x - z < 0 & x - z > -0.1", include_probabilities = TRUE)
  h_log3 <- hypothesis(fit_std, "3*(x - z) < 0 & x - z > -0.1", include_probabilities = TRUE)
  expect_equal(h_log3$BF10, h_log1$BF10, tolerance = 1e-12)
  expect_error(
    hypothesis(fit_std, "3*(x - 1.001*z) < 0 vs 0 <= x - z < 0.05 vs x - z >= 0.05"),
    class = "BayesTools_hypothesis_statement"
  )
})

test_that("R11 P1.1, P1.2, P2.1, P2.2, P2.3 & P2.4: outer widths, single-law offsets, exact order sums, duplicate scaled points, pairwise and decimal standardized contrasts", {
  pt <- function(v) prior("point", list(v))
  be <- function(s) prior("beta", list(1, s))
  ga <- function(a) prior("gamma", list(a, 2))

  # P1.1 & P1.2 in fitted brma models
  d_b <- expand.grid(x = c(-1, 1), z = c(-1, 1), block = 1:6)
  d_b$se <- 0.4
  d_b$y <- 0.3 + 0.82 * d_b$x + 0.79 * d_b$z + rep(c(-0.1, 0.05, -0.02, 0.08, 0.07, -0.09), each = 4L)
  fit_b25 <- brma(
    yi = y, sei = se, data = d_b, measure = "SMD", mods = ~ x + z,
    prior_effect = pt(0.3), prior_mods = list(x = be(0.25), z = be(0.25)),
    prior_heterogeneity = pt(0), standardize_continuous_predictors = FALSE,
    chains = 2L, sample = 400L, adapt = 200L, burnin = 150L,
    seed = 920L, silent = TRUE, convergence_checks = NULL
  )
  h_82 <- hypothesis(fit_b25, "0.8*x + 0.2*z = 1", conditional = FALSE, density_method = "KDE", include_densities = TRUE)
  expect_equal(h_82$prior_density, 0.25^2 * beta(0.25, 0.25) * (2^(-54))^(-0.5) / (0.8 * 0.2)^0.25, tolerance = 1e-10)
  h_23 <- hypothesis(fit_b25, "intercept + x + z = 2.3", conditional = FALSE, density_method = "KDE", include_densities = TRUE)
  expect_equal(h_23$prior_density, 0.25^2 * beta(0.25, 0.25) * (3 * 2^(-54))^(-0.5), tolerance = 1e-10)

  fit_s1 <- brma(
    yi = y, sei = se, data = d_b, measure = "SMD", mods = ~ x + z,
    prior_effect = pt(0.2), prior_mods = list(x = be(0.1), z = be(0.25)),
    prior_heterogeneity = pt(0), standardize_continuous_predictors = FALSE,
    chains = 2L, sample = 400L, adapt = 200L, burnin = 150L,
    seed = 921L, silent = TRUE, convergence_checks = NULL
  )
  h_s12 <- hypothesis(fit_s1, "intercept + x = 1.2", conditional = FALSE, density_method = "KDE", include_densities = TRUE)
  expect_equal(h_s12$prior_density, 0.1 * (2^(-54))^(-0.9), tolerance = 1e-10)

  fit_su <- brma(
    yi = y, sei = se, data = d_b, measure = "SMD", mods = ~ x,
    prior_effect = pt(0.3), prior_mods = list(x = prior("uniform", list(0, 1))),
    prior_heterogeneity = pt(0), standardize_continuous_predictors = FALSE,
    chains = 2L, sample = 400L, adapt = 200L, burnin = 150L,
    seed = 922L, silent = TRUE, convergence_checks = NULL
  )
  expect_error(
    hypothesis(fit_su, "intercept + x = 1.3", conditional = FALSE, density_method = "KDE"),
    class = "BayesTools_zero_ordinate"
  )

  # P2.1: exact binary64 Gamma shape sums in fitted brma
  d_g <- expand.grid(x = c(-1, 1), z = c(-1, 1), block = 1:6)
  d_g$se <- 0.35
  d_g$y <- 0.05 * d_g$x + 0.03 * d_g$z + rep(c(-0.1, 0.2, -0.18, 0.15, -0.02, -0.05), each = 4L)
  fit_g28 <- brma(
    yi = y, sei = se, data = d_g, measure = "SMD", mods = ~ x + z,
    prior_effect = pt(0), prior_mods = list(x = ga(0.2), z = ga(0.8)),
    prior_heterogeneity = pt(0), standardize_continuous_predictors = FALSE,
    chains = 2L, sample = 300L, adapt = 150L, burnin = 100L,
    seed = 923L, silent = TRUE, convergence_checks = NULL
  )
  expect_error(
    hypothesis(fit_g28, "x + z = 0", conditional = FALSE, density_method = "KDE"),
    class = "BayesTools_zero_ordinate"
  )
  fit_g37 <- brma(
    yi = y, sei = se, data = d_g, measure = "SMD", mods = ~ x + z,
    prior_effect = pt(0), prior_mods = list(x = ga(0.3), z = ga(0.7)),
    prior_heterogeneity = pt(0), standardize_continuous_predictors = FALSE,
    chains = 2L, sample = 300L, adapt = 150L, burnin = 100L,
    seed = 924L, silent = TRUE, convergence_checks = NULL
  )
  expect_error(
    hypothesis(fit_g37, "x + z = 0", conditional = FALSE, density_method = "KDE"),
    class = "BayesTools_infinite_ordinate"
  )
  fit_g46 <- brma(
    yi = y, sei = se, data = d_g, measure = "SMD", mods = ~ x + z,
    prior_effect = pt(0), prior_mods = list(x = ga(0.4), z = ga(0.6)),
    prior_heterogeneity = pt(0), standardize_continuous_predictors = FALSE,
    chains = 2L, sample = 300L, adapt = 150L, burnin = 100L,
    seed = 925L, silent = TRUE, convergence_checks = NULL
  )
  h_g46 <- hypothesis(fit_g46, "x + z = 0", conditional = FALSE, density_method = "KDE", include_densities = TRUE)
  expect_equal(h_g46$prior_density, 2, tolerance = 1e-12)

  # P2.2: duplicate scaled point hypotheses are rejected while distinct points pass
  set.seed(941)
  x_pts <- round(stats::rnorm(2000L, 0.12, 0.1), 2)
  law_n <- prior("normal", list(0, 0.3))
  for (dup_st in c(
    "3*x = 0.21 vs 6*x = 0.42 vs x < 0",
    "5*x = 0.11 vs 10*x = 0.22 vs x < 0",
    "7*x = 0.03 vs 14*x = 0.06 vs x < 0",
    "3*x = 0.21 vs 6*x >= 0.42 vs x < 0"
  )) {
    expect_error(
      hypothesis(x_pts, dup_st, prior = law_n, parameter = "x"),
      class = "BayesTools_hypothesis_statement"
    )
  }
  h_ok_pts <- hypothesis(x_pts, "3*x = 0.21 vs 6*x = 0.44 vs x < 0", prior = law_n, parameter = "x")
  expect_equal(nrow(h_ok_pts), 3L)

  # P2.3 & P2.4: pairwise, two-sided, and scaled decimal-weight contrasts on standardized predictors
  d_std <- expand.grid(x = 1:10, z = c(-1, 1), block = 1:3)
  d_std$se <- 0.35
  d_std$y <- 0.01 * (d_std$x - 5) + 0.03 * d_std$z + rep(c(0.1, -0.12, 0.02), each = 20L)
  n_std <- prior("normal", list(0, 0.35))
  fit_std <- brma(
    yi = y, sei = se, data = d_std, measure = "SMD", mods = ~ x + z,
    prior_effect = n_std, prior_mods = list(x = n_std, z = n_std),
    prior_heterogeneity = pt(0), standardize_continuous_predictors = TRUE,
    chains = 2L, sample = 500L, adapt = 200L, burnin = 150L,
    seed = 926L, silent = TRUE, convergence_checks = NULL
  )
  h_2ref <- hypothesis(fit_std, "x - z < 0 vs x - z >= 0")
  h_2s3 <- hypothesis(fit_std, "3*(x - z) < 0 vs x - z >= 0")
  h_2s7 <- hypothesis(fit_std, "7*(x - z) < 0 vs x - z >= 0")
  expect_equal(h_2s3$BF10, h_2ref$BF10, tolerance = 1e-12)
  expect_equal(h_2s7$BF10, h_2ref$BF10, tolerance = 1e-12)

  h_pw_ref <- hypothesis(fit_std, "x - z < 0 vs 0 <= x - z < 0.05 vs x - z >= 0.05", include_pairwise = TRUE)
  h_pw_3 <- hypothesis(fit_std, "3*(x - z) < 0 vs 0 <= x - z < 0.05 vs x - z >= 0.05", include_pairwise = TRUE)
  expect_equal(h_pw_3$BF10, h_pw_ref$BF10, tolerance = 1e-12)
  expect_equal(attr(h_pw_3, "pairwise")$BF10, attr(h_pw_ref, "pairwise")$BF10, tolerance = 1e-12)

  for (expr in c("x - 0.1*z", "x - 0.2*z", "x - 0.7*z")) {
    st_ref <- sprintf("%s < 0 vs 0 <= %s < 0.05 vs %s >= 0.05", expr, expr, expr)
    st_3 <- sprintf("3*(%s) < 0 vs 0 <= %s < 0.05 vs %s >= 0.05", expr, expr, expr)
    expect_equal(hypothesis(fit_std, st_3)$BF10, hypothesis(fit_std, st_ref)$BF10, tolerance = 1e-12)
    expect_equal(
      hypothesis(fit_std, sprintf("3*(%s) < 0 & %s > -0.1", expr, expr))$BF10,
      hypothesis(fit_std, sprintf("%s < 0 & %s > -0.1", expr, expr))$BF10,
      tolerance = 1e-12
    )
  }
})

test_that("R12 P1.1, P1.2, P1.3 & P2.3: scaled uniform residuals, unrescaled logical boundaries, literal offsets, and distributed decimal contrasts", {
  pt <- function(v) prior("point", list(v))
  be <- function(a, b) prior("beta", list(a, b))
  un <- function(a, b) prior("uniform", list(a, b))

  # P1.2 & P1.3 on fitted brma with point(0.2) intercept and Beta(1, 0.1) moderator
  d_b <- expand.grid(x = c(-1, 1), block = 1:12)
  d_b$se <- 0.45
  d_b$y <- 0.2 + 0.76 * d_b$x + rep(c(0.1, -0.03, 0.05, -0.14), each = 2L)
  fit_b <- brma(
    yi = y, sei = se, data = d_b, measure = "SMD", mods = ~ x,
    prior_effect = pt(0.2), prior_mods = list(x = be(1, 0.1)), prior_heterogeneity = pt(0),
    standardize_continuous_predictors = FALSE,
    chains = 2L, sample = 400L, adapt = 200L, burnin = 150L,
    seed = 930L, silent = TRUE, convergence_checks = NULL
  )
  ref_p <- 0.2^0.1 - (2^(-54))^0.1
  ref_d <- 0.1 * (2^(-54))^(-0.9)
  h_base <- hypothesis(fit_b, "1 < intercept + x < 1.2", conditional = FALSE, include_probabilities = TRUE)
  expect_equal(h_base$prior_prob_alt, ref_p, tolerance = 1e-13)
  for (st in c(
    "intercept + x < 1.2 & intercept + x > 1",
    "intercept + x < 1.2 & 7*(intercept + x) > 7",
    "7*(intercept + x) > 7 & intercept + x < 1.2",
    "intercept + x < 1.2 & -7*(intercept + x) < -7",
    "!(intercept + x >= 1.2 | -7*(intercept + x) >= -7)",
    "1 < 0.2 + x < 1.2",
    "0.2 + x < 1.2 & x > 0.8",
    "0.2 + x < 1.2 & 7*(0.2 + x) > 7",
    "1.2 > 0.2 + x & 0.2 + x > 1"
  )) {
    h_st <- hypothesis(fit_b, st, conditional = FALSE, include_probabilities = TRUE)
    expect_equal(h_st$prior_prob_alt, ref_p, tolerance = 1e-13)
    expect_equal(h_st$BF10, h_base$BF10, tolerance = 1e-12)
  }

  for (st in c("intercept + x = 1.2", "0.2 + x = 1.2", "1.2 = 0.2 + x", "0.2 + 2*x = 1.2 + x")) {
    h_pt <- hypothesis(fit_b, st, conditional = FALSE, density_method = "KDE", include_densities = TRUE)
    expect_equal(h_pt$prior_density, ref_d, tolerance = 1e-12)
  }

  # P1.2 & P1.3 on standalone scalar_posterior
  x_sc <- seq(0.002, 0.998, length.out = 499L)
  for (st in c(
    "1 < x + 0.2 < 1.2",
    "x + 0.2 < 1.2 & 7*(x + 0.2) > 7",
    "x + 0.2 < 1.2 & -7*(x + 0.2) < -7"
  )) {
    h_sc <- hypothesis(x_sc, st, parameter = "x", prior = be(1, 0.1), include_probabilities = TRUE)
    expect_equal(h_sc$prior_prob_alt, ref_p, tolerance = 1e-13)
  }
  h_sc_pt <- hypothesis(x_sc, "x + 0.2 = 1.2", parameter = "x", prior = be(1, 0.1), include_densities = TRUE)
  expect_equal(h_sc_pt$prior_density, ref_d, tolerance = 1e-12)

  # P1.1 propagation in RoBMA: scaled uniform outside exact support fails consistently with or without fixed zero
  d_u <- d_b
  d_u$y <- 0.26 * d_u$x + rep(c(0.1, -0.03, 0.05, -0.14), each = 2L)
  fit_u <- brma(
    yi = y, sei = se, data = d_u, measure = "SMD", mods = ~ x,
    prior_effect = pt(0), prior_mods = list(x = un(0, 0.3)), prior_heterogeneity = pt(0),
    standardize_continuous_predictors = FALSE,
    chains = 2L, sample = 400L, adapt = 200L, burnin = 150L,
    seed = 931L, silent = TRUE, convergence_checks = NULL
  )
  for (md in c("KDE", "qCMDE")) {
    for (st in c("3*x = 0.9", "intercept + 3*x = 0.9", "10*x = 3", "intercept + 10*x = 3")) {
      expect_error(
        hypothesis(fit_u, st, conditional = FALSE, density_method = md),
        class = "BayesTools_zero_ordinate"
      )
    }
  }

  # P2.3: distributed and decimal-equivalent contrasts on standardized predictors
  d_std <- expand.grid(x = 1:10, z = c(-1, 1), block = 1:3)
  d_std$se <- 0.35
  d_std$y <- 0.01 * (d_std$x - 5) + 0.03 * d_std$z + rep(c(0.1, -0.12, 0.02), each = 20L)
  n_std <- prior("normal", list(0, 0.35))
  fit_std <- brma(
    yi = y, sei = se, data = d_std, measure = "SMD", mods = ~ x + z,
    prior_effect = n_std, prior_mods = list(x = n_std, z = n_std),
    prior_heterogeneity = pt(0), standardize_continuous_predictors = TRUE,
    chains = 2L, sample = 500L, adapt = 200L, burnin = 150L,
    seed = 926L, silent = TRUE, convergence_checks = NULL
  )
  for (a in c("0.1", "0.2", "0.7")) {
    base_e <- paste0("x - ", a, "*z")
    dist_e <- paste0("3*x - 3*(", a, "*z)")
    expect_equal(
      hypothesis(fit_std, paste(dist_e, "< 0 vs", base_e, ">= 0"))$BF10,
      hypothesis(fit_std, paste(base_e, "< 0 vs", base_e, ">= 0"))$BF10,
      tolerance = 1e-12
    )
    expect_equal(
      hypothesis(fit_std, paste(dist_e, "< 0 vs 0 <=", base_e, "< 0.05 vs", base_e, ">= 0.05"))$BF10,
      hypothesis(fit_std, paste(base_e, "< 0 vs 0 <=", base_e, "< 0.05 vs", base_e, ">= 0.05"))$BF10,
      tolerance = 1e-12
    )
    expect_equal(
      hypothesis(fit_std, paste(dist_e, "< 0 &", base_e, "> -0.1"))$BF10,
      hypothesis(fit_std, paste(base_e, "< 0 &", base_e, "> -0.1"))$BF10,
      tolerance = 1e-12
    )
  }
  ref_01 <- hypothesis(fit_std, "x - 0.1*z < 0 vs x - 0.1*z >= 0")$BF10
  for (eq_e in c("3*x - 0.3*z", "3*x - 3*0.1*z", "3*x - 3*(0.1*z) + 0*x", "3*(x - 0.1*z) + x - x")) {
    expect_equal(hypothesis(fit_std, paste(eq_e, "< 0 vs x - 0.1*z >= 0"))$BF10, ref_01, tolerance = 1e-12)
  }
  for (bad_st in c(
    "3*(x - 1.001*z) < 0 vs x - z >= 0",
    "x - 0.100000000001*z < 0 vs x - 0.1*z >= 0",
    "3*x - 0.30000000000001*z < 0 vs x - 0.1*z >= 0"
  )) {
    expect_error(hypothesis(fit_std, bad_st), class = "BayesTools_hypothesis_statement")
  }
})

test_that("R13 P1.1-P1.5 & P2.1: structural-atom invariance, compound interval bounds, tau2 offsets, decimal pivots, continuous overlap, and mixed-target logical regions", {
  pt <- function(v) prior("point", list(v))
  be <- function(a, b) prior("beta", list(a, b))
  un <- function(a, b) prior("uniform", list(a, b))

  # R13 P1.1: structural-atom consistency across plain, parenthesized, negated, and conjunction forms
  d_at <- expand.grid(x = c(-1, 1), block = 1:6)
  d_at$se <- 0.35
  d_at$y <- 0.1 + 0.2 * d_at$x + rep(c(0.05, -0.05, 0.02), each = 4L)
  fit_at <- brma(
    yi = y, sei = se, data = d_at, measure = "SMD", mods = ~ x,
    prior_effect = pt(0.1),
    prior_mods = list(x = bt_mixture(list(pt(0.2), prior("normal", list(0.2, 0.2))))),
    prior_heterogeneity = pt(0),
    standardize_continuous_predictors = FALSE,
    chains = 2L, sample = 300L, adapt = 150L, burnin = 150L,
    seed = 1311L, silent = TRUE, convergence_checks = NULL
  )
  h_ref <- hypothesis(fit_at, "intercept + x + 0.3 <= 0.6", conditional = FALSE, include_probabilities = TRUE)
  for (st in c(
    "(intercept + x + 0.3 <= 0.6)",
    "!(intercept + x + 0.3 > 0.6)",
    "intercept + x + 0.3 <= 0.6 & intercept + x + 0.3 <= 0.6"
  )) {
    h_st <- hypothesis(fit_at, st, conditional = FALSE, include_probabilities = TRUE)
    expect_equal(h_st$prior_prob_alt, h_ref$prior_prob_alt, tolerance = 1e-15)
    expect_equal(h_st$posterior_prob_alt, h_ref$posterior_prob_alt, tolerance = 1e-15)
    expect_equal(h_st$BF10, h_ref$BF10, tolerance = 1e-14)
  }
  expect_error(
    hypothesis(fit_at, "intercept + x + 0.3 = 0.6", conditional = FALSE),
    class = "BayesTools_point_mass_at_null"
  )
  h_near <- hypothesis(fit_at, "intercept + x + 0.3 = 0.6000000000000001",
                       conditional = FALSE, density_method = "KDE", include_densities = TRUE)
  expect_true(is.finite(h_near$BF10) && h_near$prior_density > 0)

  # R13 P1.2 & P1.4: chained intervals with compound arithmetic endpoints and decimal pivots
  x_sc <- seq(0.002, 0.998, length.out = 499L)
  ref_p <- 0.2^0.1 - (2^(-54))^0.1
  for (st in c(
    "0.8 < x < 1.2 - 0.2",
    "0.8 < x & x < 1.2 - 0.2",
    "1 < x + 0.2 < 1.2",
    "0.8 < x < (1.2 - 0.2)",
    "0.8 < x < 0.7 + 0.3",
    "0.8 < x & x + 0.2 < 1.2 & 0.3*x < 0.3"
  )) {
    h_b <- hypothesis(x_sc, st, parameter = "x", prior = be(1, 0.1), include_probabilities = TRUE)
    expect_equal(h_b$prior_prob_alt, ref_p, tolerance = 1e-13)
  }
  # Decimal duplicate point tests rejected in multi-hypothesis partitions across decimal multipliers
  x_dec <- seq(-1, 2.1, length.out = 500L)
  nn_dec <- prior("normal", list(0.5, 0.8))
  for (m_dec in c("0.3", "0.7", "0.6", "0.15", "0.2", "3", "0.03")) {
    expect_error(
      hypothesis(x_dec, sprintf("%s*x = %s vs x = 1 vs x < 0", m_dec, m_dec), parameter = "x", prior = nn_dec),
      class = "BayesTools_hypothesis_statement"
    )
  }
  h_dist_pt <- hypothesis(x_dec, "0.3*x = 0.3 vs x = 1.1 vs x < 0", parameter = "x", prior = nn_dec)
  expect_true(all(is.finite(h_dist_pt$BF10)))

  # R13 P1.3: variance targets (tau2) with literal offsets
  d_var <- data.frame(y = c(-0.6, -0.2, 0.1, 0.5, 0.9, 1.3), se = rep(0.25, 6L))
  fit_var <- brma(
    yi = y, sei = se, data = d_var, measure = "SMD",
    prior_effect = pt(0),
    prior_heterogeneity = be(1, 0.1),
    chains = 2L, sample = 400L, adapt = 150L, burnin = 150L,
    seed = 1313L, silent = TRUE, convergence_checks = NULL
  )
  ref_t2_rng <- (1 - 0.1)^0.1 - (2^(-55))^0.1
  ref_t2_lt <- 1 - (2^(-55))^0.1
  h_t2_1 <- hypothesis(fit_var, "0.01 < tau2 < 1.2 - 0.2", include_probabilities = TRUE)
  h_t2_2 <- hypothesis(fit_var, "0.21 < 0.2 + tau2 < 1.2", include_probabilities = TRUE)
  h_t2_3 <- hypothesis(fit_var, "0.2 + tau2 < 1.2 & tau2 > 0.01", include_probabilities = TRUE)
  expect_equal(h_t2_1$prior_prob_alt, ref_t2_rng, tolerance = 1e-12)
  expect_equal(h_t2_2$prior_prob_alt, ref_t2_rng, tolerance = 1e-12)
  expect_equal(h_t2_3$prior_prob_alt, ref_t2_rng, tolerance = 1e-12)
  expect_equal(h_t2_2$BF10, h_t2_1$BF10, tolerance = 1e-12)
  expect_equal(h_t2_3$BF10, h_t2_1$BF10, tolerance = 1e-12)
  h_t2_unc <- hypothesis(fit_var, "tau2 + 0.2 < 1.2 vs unconstrained", include_probabilities = TRUE)
  expect_equal(h_t2_unc$prior_prob_alt, ref_t2_lt, tolerance = 1e-12)

  # R13 P1.5: mixed-pivot continuous prior overlap rejected (positive, negative, gap, strict <), disjoint accepted
  x_ov <- seq(0.001, 1.999, length.out = 1999L)
  law_ov <- bt_mixture(list(be(1, 0.1), un(0, 2)))
  for (st in c(
    "2*x < 2 vs 1.2 <= 0.2 + x < 1.7 vs 0.2 + x >= 1.7",
    "-2*x > -2 vs 1.2 <= 0.2 + x < 1.7 vs 0.2 + x >= 1.7",
    "2*x < 2 vs 1.2 <= 0.2 + x < 1.7 vs 0.2 + x > 1.8",
    "2*x < 2 vs 1.2 < 0.2 + x < 1.7 vs 0.2 + x >= 1.7",
    "x < 1 vs 2.4 <= 0.4 + 2*x < 3.4 vs 0.4 + 2*x >= 3.4"
  )) {
    expect_error(
      hypothesis(x_ov, st, parameter = "x", prior = law_ov),
      class = "BayesTools_hypothesis_statement"
    )
  }
  h_disj <- hypothesis(x_ov, "2*x < 2 vs 1 <= x < 1.5 vs x >= 1.5",
                       parameter = "x", prior = law_ov, include_probabilities = TRUE)
  expect_equal(sum(h_disj$prior_prob_alt), 1, tolerance = 1e-13)

  # R13 P2.1: mixed-target logical regions fail cleanly with BayesTools_hypothesis_statement
  d_mix <- data.frame(y = c(-0.5, 0.6, -0.4, 0.7, -0.5, 0.8), se = rep(0.35, 6L), x = c(-0.7, 0.7, -0.7, 0.7, -0.7, 0.7))
  fit_mix <- brma(
    yi = y, sei = se, data = d_mix, measure = "SMD", mods = ~ x,
    prior_effect = prior("normal", list(0, 1)),
    prior_mods = list(x = prior("normal", list(0, 1))),
    prior_heterogeneity = prior("gamma", list(2, 4)),
    chains = 1L, sample = 200L, adapt = 100L, burnin = 100L,
    seed = 1321L, silent = TRUE, convergence_checks = NULL
  )
  for (bad_mix in c("tau > 0.1 & x > 0", "x > 0 & tau > 0.1", "tau2 < 0.2 & tau > 0.1", "intercept > 0 & tau2 < 0.2")) {
    expect_error(hypothesis(fit_mix, bad_mix), class = "BayesTools_hypothesis_statement")
  }
  # Standardized non-dyadic sd logical region succeeds cleanly
  h_sd <- hypothesis(fit_mix, "0.3*x < 0.3 & x < 0.99999999999999989",
                     standardized_coefficients = TRUE, include_probabilities = TRUE)
  expect_true(is.finite(h_sd$BF10) && h_sd$prior_prob_alt > 0 && h_sd$prior_prob_alt < 1)

  # Lognormal and narrow HalfNormal exact point residual propagation in RoBMA
  set.seed(1322L)
  x_hn <- abs(stats::rnorm(4000L, 0, 1e-15))
  law_hn <- prior("normal", list(0, 1e-15), truncation = list(lower = 0, upper = Inf))
  h_hn_off <- hypothesis(x_hn, "x + 10*0.3 = 3", parameter = "x", prior = law_hn,
                         density_method = "KDE", include_densities = TRUE)
  h_hn_dir <- hypothesis(x_hn, "x = 1.1102230246251565e-16", parameter = "x", prior = law_hn,
                         density_method = "KDE", include_densities = TRUE)
  expect_equal(h_hn_off$prior_density, h_hn_dir$prior_density, tolerance = 1e-12)
  expect_equal(h_hn_off$posterior_density, h_hn_dir$posterior_density, tolerance = 1e-12)
  expect_equal(h_hn_off$BF10, h_hn_dir$BF10, tolerance = 1e-12)

  x_ln <- stats::rlnorm(4000L, 0, 5)
  law_ln <- prior("lognormal", list(0, 5))
  h_ln <- hypothesis(x_ln, "x + 10*0.3 = 3", parameter = "x", prior = law_ln,
                     density_method = "KDE", include_densities = TRUE)
  expect_equal(h_ln$prior_density, stats::dlnorm(2^(-53), 0, 5), tolerance = 1e-12)
})

test_that("R14 BT P1.1 & RoBMA P1.1-P1.3: symmetric compound endpoints, uncollapsed overlap checks, exact continuous draw membership, and deterministic scale_shift", {
  pt <- function(v) prior("point", list(v))
  be <- function(a, b) prior("beta", list(a, b))

  # BT P1.1 in RoBMA: all factor orders and compound endpoints agree across interval, logical, and point tests
  x_sc <- seq(0.001, 0.999, length.out = 999L)
  ref_p <- 0.2^0.1 - (2^(-54))^0.1
  ref_d <- 0.1 * (2^(-54))^(-0.9)
  for (end_expr in c("1.2 - 0.2", "2*(0.6 - 0.1)", "(0.6 - 0.1)*2", "2*0.6 - 2*0.1",
                     "(0.6 - 0.1)/0.5", "2*(0.35 + 0.15)", "(0.35 + 0.15)*2")) {
    h_int <- hypothesis(x_sc, paste("0.8 < x <", end_expr), parameter = "x", prior = be(1, 0.1),
                        include_probabilities = TRUE)
    h_log <- hypothesis(x_sc, paste("x > 0.8 & x <", end_expr), parameter = "x", prior = be(1, 0.1),
                        include_probabilities = TRUE)
    expect_equal(h_int$prior_prob_alt, ref_p, tolerance = 1e-13)
    expect_equal(h_log$prior_prob_alt, ref_p, tolerance = 1e-13)
    expect_equal(h_int$BF10, h_log$BF10, tolerance = 1e-12)
  }
  h_pt1 <- hypothesis(x_sc, "x = 2*(0.6 - 0.1)", parameter = "x", prior = be(1, 0.1),
                      density_method = "KDE", include_densities = TRUE)
  h_pt2 <- hypothesis(x_sc, "x = (0.6 - 0.1)*2", parameter = "x", prior = be(1, 0.1),
                      density_method = "KDE", include_densities = TRUE)
  expect_equal(h_pt1$prior_density, ref_d, tolerance = 1e-12)
  expect_equal(h_pt2$prior_density, ref_d, tolerance = 1e-12)
  expect_equal(h_pt1$BF10, h_pt2$BF10, tolerance = 1e-12)

  # RoBMA P1.1: uncollapsed preliminary numerators catch continuous overlap near zero & duplicate points
  x_oz <- seq(-0.999, 0.999, length.out = 1998L)
  law_oz <- bt_mixture(list(be(0.1, 1), prior("uniform", list(-1, 1))))
  for (st in c(
    "x + 10*0.3 < 3 vs 0.1 <= 2*x + 0.3 - 0.2 < 1.1 vs 2*x + 0.3 - 0.2 >= 1.1",
    "x + 10*0.3 < 3 vs 0.1 <= 2*x + 0.3 - 0.2 < 1.1 vs x > 0.6",
    "x < 3 - 10*0.3 vs 0.1 <= 2*x + 0.3 - 0.2 < 1.1 vs x > 0.6",
    "x + 0.1 + 0.2 = 0.3 vs x = 0.3 - 0.1 - 0.2 vs x > 0.5"
  )) {
    expect_error(
      hypothesis(x_oz, st, parameter = "x", prior = law_oz),
      class = "BayesTools_hypothesis_statement"
    )
  }

  # RoBMA P1.2: continuous posterior region membership matches exact signed residual thresholds
  u_q <- ((1:20000) - 0.5) / 20000
  x_be <- u_q^10
  h_be_ref <- hypothesis(x_be, "x < 1.1102230246251565e-16", parameter = "x", prior = be(0.1, 1),
                         include_probabilities = TRUE)
  expect_equal(h_be_ref$posterior_prob_alt, 508 / 20000, tolerance = 1e-15)
  for (st in c("x + 10*0.3 < 3", "x + 10*0.3 <= 3", "x < 3 - 10*0.3",
               "0 < x <= 3 - 10*0.3", "0 < x & x + 10*0.3 <= 3")) {
    h_st <- hypothesis(x_be, st, parameter = "x", prior = be(0.1, 1), include_probabilities = TRUE)
    expect_equal(h_st$posterior_prob_alt, h_be_ref$posterior_prob_alt, tolerance = 1e-15)
    expect_equal(h_st$BF10, h_be_ref$BF10, tolerance = 1e-13)
  }
  x_n15 <- 1e-15 * stats::qnorm(((1:4000) - 0.5) / 4000)
  law_n15 <- prior("normal", list(0, 1e-15))
  h_n_ref <- hypothesis(x_n15, "x < -2.7755575615628914e-17", parameter = "x", prior = law_n15,
                        include_probabilities = TRUE)
  for (st in c("x + 0.1 + 0.2 < 0.3", "x < 0.3 - 0.1 - 0.2",
               "-1 < x + 0.1 + 0.2 < 0.3", "-1 < x < 0.3 - 0.1 - 0.2")) {
    h_st <- hypothesis(x_n15, st, parameter = "x", prior = law_n15, include_probabilities = TRUE)
    expect_equal(h_st$posterior_prob_alt, h_n_ref$posterior_prob_alt, tolerance = 1e-15)
    expect_equal(h_st$BF10, h_n_ref$BF10, tolerance = 1e-13)
  }
  x_hn15 <- abs(x_n15)
  law_hn15 <- prior("normal", list(0, 1e-15), truncation = list(lower = 0))
  h_hn_ref <- hypothesis(x_hn15, "x <= 1.1102230246251565e-16", parameter = "x", prior = law_hn15,
                         include_probabilities = TRUE)
  expect_equal(
    hypothesis(x_hn15, "x + 10*0.3 <= 3", parameter = "x", prior = law_hn15, include_probabilities = TRUE)$BF10,
    h_hn_ref$BF10, tolerance = 1e-13
  )

  # RoBMA P1.3: deterministic scale_shift branches preserve exact affine residuals in brma and BMA
  d_sc <- data.frame(x = rep(1:10, 3L), se = 0.15, y = rep(c(-0.35, 0.2, 0.4, -0.5, 0.7, -0.65), 5L))
  fit_sc_fix <- brma(
    yi = y, sei = se, scale = ~ x, data = d_sc, measure = "SMD",
    prior_effect = pt(0), prior_heterogeneity = be(1, 0.1), prior_scale = list(x = pt(0)),
    chains = 2L, sample = 300L, burnin = 120L, adapt = 120L,
    seed = 1490L, silent = TRUE, convergence_checks = NULL
  )
  ref_tau_int <- 0.5^0.1 - (2^(-54))^0.1
  ref_log_lt <- 1 - (2^(-55))^0.1
  h_orig <- hypothesis(fit_sc_fix, "0.5 < tau < 1.2 - 0.2", conditional = FALSE,
                       standardized_coefficients = FALSE, include_probabilities = TRUE)
  h_std <- hypothesis(fit_sc_fix, "0.5 < tau < 1.2 - 0.2", conditional = FALSE,
                      standardized_coefficients = TRUE, include_probabilities = TRUE)
  h_conj <- hypothesis(fit_sc_fix, "tau + 0.2 < 1.2 & tau > 0.5", conditional = FALSE,
                       standardized_coefficients = FALSE, include_probabilities = TRUE)
  expect_equal(h_orig$prior_prob_alt, ref_tau_int, tolerance = 1e-12)
  expect_equal(h_orig$BF10, h_std$BF10, tolerance = 1e-12)
  expect_equal(h_conj$BF10, h_orig$BF10, tolerance = 1e-12)
  h_lgt <- hypothesis(fit_sc_fix, "log_tau_intercept + 0.1 + 0.2 < 0.3 vs unconstrained",
                      conditional = FALSE, standardized_coefficients = FALSE, include_probabilities = TRUE)
  expect_equal(h_lgt$prior_prob_alt, ref_log_lt, tolerance = 1e-12)
  h_pt_tau <- hypothesis(fit_sc_fix, "tau + 0.2 = 1.2", conditional = FALSE,
                         density_method = "normal", standardized_coefficients = FALSE, include_densities = TRUE)
  expect_equal(h_pt_tau$prior_density, ref_d, tolerance = 1e-12)

  fit_sc_bma <- BMA(
    yi = y, sei = se, scale = ~ x, data = d_sc, measure = "SMD",
    prior_effect = pt(0), prior_effect_null = NULL,
    prior_heterogeneity = be(1, 0.1), prior_heterogeneity_null = NULL,
    prior_scale = list(x = prior("normal", list(0, 0.25))), prior_scale_null = list(x = pt(0)),
    chains = 2L, sample = 300L, burnin = 120L, adapt = 120L,
    seed = 1491L, silent = TRUE, convergence_checks = NULL
  )
  s_sc <- mean(d_sc$x) / stats::sd(d_sc$x) * 0.25
  F_bma <- function(lx) {
    fixed <- 1 - (-expm1(lx))^0.1
    rnd <- stats::integrate(function(u) stats::pnorm((lx - log1p(-u^10)) / s_sc), 0, 1,
                            rel.tol = 1e-12, abs.tol = 0)$value
    0.5 * (fixed + rnd)
  }
  h_bma_int <- hypothesis(fit_sc_bma, "0.5 < tau < 1.2 - 0.2", conditional = FALSE,
                          standardized_coefficients = FALSE, include_probabilities = TRUE)
  h_bma_lg <- hypothesis(fit_sc_bma, "log_tau_intercept + 0.1 + 0.2 < 0.3 vs unconstrained",
                         conditional = FALSE, standardized_coefficients = FALSE, include_probabilities = TRUE)
  expect_equal(h_bma_int$prior_prob_alt, F_bma(log1p(-2^(-54))) - F_bma(log(0.5)), tolerance = 1e-10)
  expect_equal(h_bma_lg$prior_prob_alt, F_bma(-2^(-55)), tolerance = 1e-10)
})

test_that("R15 BT P1.1-P1.2 & RoBMA P1.1-P1.2: compound factors, atom endpoints, continuous draw refinement, and scale multipliers", {
  pt <- function(v) prior("point", list(v))
  be <- function(a, b) prior("beta", list(a, b))

  # BT P1.1: compound constants multiplying a parameter preserve exact residual across intervals, points, and overlaps
  x_norm <- seq(-1.9, 1.9, length.out = 2001L)
  n01 <- prior("normal", list(0, 1))
  for (fac in c("1.2 - 0.2", "0.1 + 0.9", "3*0.1", "0.7", "2*(0.6 - 0.1)", "1.1 + 0.9", "0.1 + 0.2", "0.3 + 0.2", "1.2 + 0.1")) {
    expect_error(
      hypothesis(x_norm, sprintf("(%s)*x = %s vs x = 1 vs x < 0", fac, fac), parameter = "x", prior = n01),
      class = "BayesTools_hypothesis_statement"
    )
  }
  d_beta <- data.frame(y = c(-0.85, 0.05, 0.85, 1.75), se = 0.25, x = c(-1, 0, 1, 2))
  fit_b <- brma(
    yi = y, sei = se, mods = ~ x, data = d_beta, measure = "SMD",
    prior_effect = pt(0), prior_heterogeneity = pt(0),
    prior_mods = list(x = be(1, 0.1)), standardize_continuous_predictors = FALSE,
    chains = 2L, sample = 250L, burnin = 120L, adapt = 120L,
    seed = 1510L, silent = TRUE, convergence_checks = NULL
  )
  h_ref <- hypothesis(fit_b, "0.8 < x < 1", conditional = FALSE, include_probabilities = TRUE)
  for (st in c(
    "0.8*(1.2 - 0.2) < (1.2 - 0.2)*x < 1.2 - 0.2",
    "0.8*(1.2 - 0.2) < x*(1.2 - 0.2) < 1.2 - 0.2",
    "0.8*(1.2 - 0.2) < (1.2 - 0.2)*x & (1.2 - 0.2)*x < 1.2 - 0.2",
    "0.8*(1.2 - 0.2) < (1.2 - 0.2)*x < 1.2 - 0.2 & x > 0",
    "-(1.2 - 0.2) < -(1.2 - 0.2)*x < -0.8*(1.2 - 0.2)",
    "0.8*((1.2 - 0.2)*(1.2 - 0.2)) < ((1.2 - 0.2)*(1.2 - 0.2))*x < (1.2 - 0.2)*(1.2 - 0.2)"
  )) {
    hi <- hypothesis(fit_b, st, conditional = FALSE, include_probabilities = TRUE)
    expect_equal(hi$prior_prob_alt, h_ref$prior_prob_alt, tolerance = 1e-12)
    expect_equal(hi$BF10, h_ref$BF10, tolerance = 1e-12)
  }
  for (st in c(
    "x = 1",
    "(1.2 - 0.2)*x = 1.2 - 0.2",
    "x*(1.2 - 0.2) = 1.2 - 0.2",
    "-(1.2 - 0.2)*x = -(1.2 - 0.2)",
    "((1.2 - 0.2)*(1.2 - 0.2))*x = (1.2 - 0.2)*(1.2 - 0.2)"
  )) {
    expect_error(
      hypothesis(fit_b, st, conditional = FALSE, density_method = "KDE"),
      class = "BayesTools_infinite_ordinate"
    )
  }
  # Distributed vs factored (x + 1)*(1.2 - 0.2) < 1 on Beta(0.1, 1) quantile draws
  x_bq <- (((1:20000L) - 0.5) / 20000)^10
  ref_p_q <- (2^(-54) / (1 - 2^(-54)))^0.1
  for (st in c("(x + 1)*(1.2 - 0.2) < 1", "(1.2 - 0.2)*(x + 1) < 1",
               "x*(1.2 - 0.2) + 1*(1.2 - 0.2) < 1", "1.2*(x + 1) - 0.2*(x + 1) < 1")) {
    hq <- hypothesis(x_bq, st, parameter = "x", prior = be(0.1, 1), include_probabilities = TRUE)
    expect_equal(hq$prior_prob_alt, ref_p_q, tolerance = 1e-12)
    expect_equal(hq$posterior_prob_alt, 474 / 20000, tolerance = 1e-12)
  }

  # BT P1.2: exact binary64 endpoint spellings preserve structural-atom membership and point-mass refusal
  d_at <- data.frame(y = c(0.1, 0.3, 0.5, 0.7), se = 0.2, x = c(-1, 0, 1, 2))
  fit_at <- BMA(
    yi = y, sei = se, mods = ~ x, data = d_at, measure = "SMD",
    prior_effect = pt(0.1), prior_effect_null = NULL,
    prior_heterogeneity = pt(0), prior_heterogeneity_null = NULL,
    prior_mods = list(x = prior("normal", list(0.2, 0.4))),
    prior_mods_null = list(x = pt(0.2)), standardize_continuous_predictors = FALSE,
    chains = 2L, sample = 250L, burnin = 120L, adapt = 120L,
    seed = 1511L, silent = TRUE, convergence_checks = NULL
  )
  h_at_ref <- hypothesis(fit_at, "intercept + x + 0.3 <= 0.6", conditional = FALSE, include_probabilities = TRUE)
  expect_equal(h_at_ref$prior_prob_alt, 0.75, tolerance = 1e-12)
  for (rhs in c("0.6", "1*0.6", "0.6*1", "0.6/1", "2*0.3", "0.3*2", "0.6 + 0", "0.6 - 0", "0.3*(1 + 1)", "(1 + 1)*0.3", "0.1 + 0.5")) {
    h_le <- hypothesis(fit_at, paste("intercept + x + 0.3 <=", rhs), conditional = FALSE, include_probabilities = TRUE)
    expect_equal(h_le$prior_prob_alt, 0.75, tolerance = 1e-12)
    expect_equal(h_le$posterior_prob_alt, h_at_ref$posterior_prob_alt, tolerance = 1e-12)
    expect_equal(h_le$BF10, h_at_ref$BF10, tolerance = 1e-12)
    expect_error(
      hypothesis(fit_at, paste("intercept + x + 0.3 =", rhs), conditional = FALSE, density_method = "KDE"),
      class = "BayesTools_point_mass_at_null"
    )
  }

  # RoBMA P1.1: continuous posterior refinement uses unmultiplied draws when offset or compound coefficient is present
  set.seed(112L)
  x_rnd <- round(stats::runif(10000L, 0, 0.2), 2)
  u02 <- prior("uniform", list(0, 0.2))
  h_u_ref <- hypothesis(x_rnd, "x <= 0.1", parameter = "x", prior = u02, include_probabilities = TRUE)
  for (st in c("3*x + 0.1 <= 0.4", "3*x <= 0.4 - 0.1", "3*x <= 3*0.1", "-3*x - 0.1 >= -0.4",
               "0 < 3*x + 0.1 <= 0.4", "-0.1 < x & 3*x + 0.1 <= 0.4")) {
    hu <- hypothesis(x_rnd, st, parameter = "x", prior = u02, include_probabilities = TRUE)
    expect_equal(hu$posterior_prob_alt, h_u_ref$posterior_prob_alt, tolerance = 1e-12)
    expect_equal(hu$BF10, h_u_ref$BF10, tolerance = 1e-12)
  }
  hu_pos <- hypothesis(x_rnd, "0 < x & 3*x + 0.1 <= 0.4", parameter = "x", prior = u02, include_probabilities = TRUE)
  expect_equal(hu_pos$posterior_prob_alt, mean(x_rnd > 0 & x_rnd <= 0.1), tolerance = 1e-12)
  for (k in 1:10) {
    hk <- hypothesis(x_rnd, sprintf("%d*x <= %d*0.1", k, k), parameter = "x", prior = u02, include_probabilities = TRUE)
    expect_equal(hk$posterior_prob_alt, h_u_ref$posterior_prob_alt, tolerance = 1e-12)
    expect_equal(hk$BF10, h_u_ref$BF10, tolerance = 1e-12)
  }
  h_mw_ref <- hypothesis(x_rnd, "x <= 0.1 vs 0.1 < x < 0.18 vs x >= 0.18",
                         parameter = "x", prior = u02, include_probabilities = TRUE)
  for (mw_st in c("3*x <= 3*0.1 vs 0.1 < x < 0.18 vs x >= 0.18",
                  "3*x + 0.1 <= 0.4 vs 0.1 < x < 0.18 vs x >= 0.18",
                  "x <= 0.1 vs 3*0.1 < 3*x < 3*0.18 vs x >= 0.18")) {
    hmw <- hypothesis(x_rnd, mw_st, parameter = "x", prior = u02, include_probabilities = TRUE)
    expect_equal(sum(hmw$posterior_prob_alt), 1, tolerance = 1e-12)
    expect_equal(hmw$posterior_prob_alt, h_mw_ref$posterior_prob_alt, tolerance = 1e-12)
    expect_equal(hmw$BF10, h_mw_ref$BF10, tolerance = 1e-12)
  }

  # RoBMA P1.2: nonzero deterministic scale shifts retain exact multiplier product with hypothesis coefficients
  d_sp <- data.frame(x = c(0, 0, 0, 2), se = 0.15, y = c(-0.35, 0.2, 0.4, -0.5))
  s_sp <- -2 * log(0.9)
  fit_sp <- brma(
    yi = y, sei = se, scale = ~ x, data = d_sp, measure = "SMD",
    prior_effect = pt(0), prior_heterogeneity = be(1, 0.1), prior_scale = list(x = pt(s_sp)),
    chains = 2L, sample = 300L, burnin = 120L, adapt = 120L,
    seed = 1512L, silent = TRUE, convergence_checks = NULL
  )
  ref_sp_p <- (1 - 0.5 / 0.9)^0.1
  h_sp_ref <- hypothesis(fit_sp, "0.5 < tau < 0.9", conditional = FALSE, include_probabilities = TRUE)
  expect_equal(h_sp_ref$prior_prob_alt, ref_sp_p, tolerance = 1e-12)
  for (st in c(
    "1.5 < 3*tau < 3*0.9",
    "-3*0.9 < -3*tau < -1.5",
    "2.5 < 5*tau < 5*0.9",
    "0.5*(1.2 - 0.2) < (1.2 - 0.2)*tau < 0.9*(1.2 - 0.2)",
    "0.5 < tau & 3*tau < 3*0.9",
    "0.5 < tau & 3*tau < 2.7"
  )) {
    hsp <- hypothesis(fit_sp, st, conditional = FALSE, include_probabilities = TRUE)
    expect_equal(hsp$prior_prob_alt, ref_sp_p, tolerance = 1e-12)
    expect_equal(hsp$posterior_prob_alt, h_sp_ref$posterior_prob_alt, tolerance = 1e-12)
    expect_equal(hsp$BF10, h_sp_ref$BF10, tolerance = 1e-12)
  }
  for (st in c("tau = 0.9", "3*tau = 3*0.9", "-3*tau = -3*0.9",
               "(1.2 - 0.2)*tau = 0.9*(1.2 - 0.2)")) {
    expect_error(
      hypothesis(fit_sp, st, conditional = FALSE, density_method = "normal"),
      class = "BayesTools_infinite_ordinate"
    )
  }
  h_sp_lt <- hypothesis(fit_sp, "tau < 0.9 vs unconstrained", conditional = FALSE, include_probabilities = TRUE)
  h_sp_lt3 <- hypothesis(fit_sp, "3*tau < 3*0.9 vs unconstrained", conditional = FALSE, include_probabilities = TRUE)
  expect_equal(h_sp_lt3$prior_prob_alt, 1, tolerance = 1e-12)
  expect_equal(h_sp_lt3$posterior_prob_alt, h_sp_lt$posterior_prob_alt, tolerance = 1e-12)
  expect_equal(h_sp_lt3$BF10, h_sp_lt$BF10, tolerance = 1e-12)
})
