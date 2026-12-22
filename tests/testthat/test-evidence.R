# Direct observation-space normal density, independent of the coefficient
# factorization used for evidence. The test matrices are small and well scaled.
.reference_normal <- function(y, mean, covariance) {
  centered <- y - mean
  logdet <- as.numeric(determinant(covariance, logarithm = TRUE)$modulus)
  -.5 * (length(y) * log(2 * pi) + logdet + sum(centered * solve(covariance, centered)))
}

test_that("a normal effect and half-normal heterogeneity integrate on the fitted scale", {
  y <- c(-.22, .08, .11, -.04, .20, .15, -.15, .12)
  se <- c(.21, .22, .18, .24, .20, .19, .23, .16)
  model <- brma(yi = y, sei = se, measure = "GEN",
                prior_effect = BayesTools::prior("normal", list(.1, .6)),
                prior_heterogeneity = BayesTools::prior("normal", list(0, .35), list(0, Inf)),
                seed = 12L, sample = 1000L, burnin = 200L, adapt = 500L, chains = 2L,
                silent = TRUE, convergence_checks = set_convergence_checks(max_Rhat = NULL, min_ESS = NULL))
  reference <- stats::integrate(function(tau) {
    vapply(tau, function(t) {
      cov <- diag(se^2 + t^2) + .6^2
      exp(.reference_normal(y, .1, cov)) * 2 * stats::dnorm(t, 0, .35)
    }, numeric(1))
  }, 0, Inf, rel.tol = 1e-10)
  expect_equal(logml(model), log(reference$value), tolerance = 1e-8)
  scored <- add_loo(model)
  set.seed(220L)
  completed <- add_marglik(scored)
  bridge <- BayesTools::bridge_sampler(completed)
  expect_s3_class(bridge, "bt_bridge_result")
  expect_s3_class(bridge, "bridge")
  expect_identical(bridge_sampler(completed), bridge)
  expect_equal(bridge$repetitions, 1L)
  expect_true(is.finite(BayesTools::bt_bridge_error_measures(bridge)$cv))
  expect_true(all(bridge$diagnostics$success))
  expect_equal(logml(completed), BayesTools::logml(bridge))
  expect_lt(abs(logml(completed) - log(reference$value)), .12)
  exact <- add_marglik(completed, method = "quadrature")
  expect_equal(logml(exact), log(reference$value), tolerance = 1e-8)
  expect_error(bridge_sampler(exact), "No bridge")
  expect_null(.analysis(model)$results$loo)
  expect_null(.analysis(scored)$results$logml)
  expect_identical(logml(completed), .analysis(completed)$results$logml)
  expect_identical(loo(completed), .analysis(completed)$results$loo)
  expect_identical(.analysis(completed)$fit, .analysis(model)$fit)
  ll <- log_lik(model)
  efficiency <- loo::relative_eff(exp(ll), chain_id = .analysis(model)$chain, cores = 1L)
  expect_equal(loo(completed)$estimates,
               loo::loo(ll, r_eff = efficiency, cores = 1L)$estimates, tolerance = 1e-8)
  expect_equal(waic(model)$estimates, loo::waic(ll)$estimates)
  expect_equal(logml(unserialize(serialize(completed, NULL))), logml(completed))
  expect_error(loo(completed, unit = "cluster"), class = "RoBMA_unavailable")
  warped <- add_marglik(scored, method = "warp3", repetitions = 2L)
  expect_s3_class(bridge_sampler(warped), "bridge_list")
  expect_equal(nrow(bridge_sampler(warped)$diagnostics), 2L)
  expect_equal(BayesTools::logml(bridge_sampler(warped)), logml(warped))
  expect_equal(logml(warped), median(bridge_sampler(warped)$logml))
  expect_lt(max(abs(bridge_sampler(warped)$logml - log(reference$value))), .12)
  # Recompute the same evidence settings after extending the chains.
  refitted <- update(warped, sample_extend = 50L, adapt = 100L)
  expect_equal(bridge_sampler(refitted)$method, "warp3")
  expect_equal(bridge_sampler(refitted)$repetitions, 2L)
  comparison <- bf(warped, refitted, log = TRUE)
  expect_equal(comparison$bf, bridge_sampler(warped)$logml - bridge_sampler(refitted)$logml)
  expect_equal(comparison$bf_median_based, logml(warped) - logml(refitted))
  direct <- BayesTools::bf(bridge_sampler(warped), bridge_sampler(refitted), log = TRUE)
  expect_equal(comparison$bf, direct$bf)
  expect_equal(comparison$bf_median_based, direct$bf_median_based)
  expect_equal(nrow(as.data.frame(comparison)), 6L)
  expect_output(print(comparison), "Log Bayes factor for warped over refitted")
  expect_equal(data.frame(comparison)$value[1:2], comparison$bf)
  expect_equal(BayesTools::bayes_factor(warped, refitted, log = TRUE)$bf, comparison$bf)
  weights <- post_prob(warped, refitted)
  expect_equal(as.numeric(weights[, 1L]), plogis(comparison$bf))
  expect_equal(unname(rowSums(weights)), rep(1, 2L))
})

test_that("the marginal density carries the response-unit Jacobian", {
  score <- function(unit) {
    y <- c(.1, -.2, .3) * unit
    se <- rep(.7 * unit, 3L)
    normal <- BayesTools::prior("normal", list(.2 * unit, .6 * unit))
    law <- BayesTools::prior("normal", list(0, .35 * unit), list(0, Inf))
    likelihood <- .gaussian_evidence(y, se, matrix(1, 3L, 1L), list(normal))
    .integrate_heterogeneity(likelihood, law, y, se) + length(y) * log(unit)
  }
  expect_equal(score(1e-6), score(1), tolerance = 1e-8)
  expect_equal(score(1e6), score(1), tolerance = 1e-8)
})

test_that("a shared factor gate contributes its prior probability once", {
  d <- data.frame(y = c(.2, -.4, .1, .3, -.25, -.1), se = c(.2, .3, .15, .2, .22, .2),
                  g = factor(rep(letters[1:3], 2)))
  model <- BMA(yi = y, sei = se, data = d, mods = ~ g, measure = "GEN",
    prior_effect = BayesTools::prior("normal", list(.1, .4)), prior_effect_null = NULL,
    prior_mods = BayesTools::prior_factor("mnormal", list(0, .5), prior_weights = 3),
    prior_mods_null = BayesTools::prior_factor("point", list(0)),
    prior_heterogeneity = BayesTools::prior("point", list(.25)),
    prior_heterogeneity_null = BayesTools::prior("point", list(0), prior_weights = 4),
    chains = 1L, sample = 200L, burnin = 100L, adapt = 100L, seed = 3L,
    silent = TRUE, convergence_checks = set_convergence_checks(max_Rhat = NULL, min_ESS = NULL))
  x <- .analysis(model)$design$matrix[, -1L, drop = FALSE]
  expect_identical(ncol(x), 2L)
  terms <- numeric()
  for (active in c(FALSE, TRUE)) {
    for (heterogeneous in c(FALSE, TRUE)) {
      covariance <- diag(d$se^2 + heterogeneous * .25^2) + .4^2 + active * .5^2 * tcrossprod(x)
      weight <- (if (active) .75 else .25) * (if (heterogeneous) .2 else .8)
      terms <- c(terms, weight * exp(.reference_normal(d$y, .1, covariance)))
    }
  }
  expect_equal(logml(model), log(sum(terms)), tolerance = 1e-10)
})

test_that("fixed models use their exact likelihood and unsupported laws fail closed", {
  y <- c(-.2, .1, .3)
  se <- c(.1, .2, .1)
  fit <- function(effect) {
    brma(yi = y, sei = se, measure = "GEN",
         prior_effect = effect, prior_heterogeneity = BayesTools::prior("point", list(0)),
         chains = 1L, sample = 100L, burnin = 50L, adapt = 100L, seed = 23L,
         silent = TRUE, convergence_checks = set_convergence_checks(max_Rhat = NULL, min_ESS = NULL))
  }
  fixed <- fit(BayesTools::prior("point", list(.15)))
  expect_equal(logml(fixed), sum(stats::dnorm(y, .15, se, log = TRUE)), tolerance = 1e-12)
  truncated <- fit(BayesTools::prior("normal", list(0, .5), list(0, Inf)))
  expect_error(logml(truncated), class = "RoBMA_unavailable")
})

test_that("a one-dimensional bridge ignores fixed coordinates and uses normalized truncated priors", {
  y <- c(.02, .12, -.15, .13)
  scale <- .55
  fit <- brma(yi = y, sei = rep(.3, 4L), measure = "GEN",
              prior_effect = prior("normal", list(0, scale), list(0, Inf)),
              prior_heterogeneity = prior("point", list(0)),
              chains = 2L, sample = 1000L, burnin = 150L, adapt = 500L, seed = 15L,
              silent = TRUE, convergence_checks = set_convergence_checks(max_Rhat = NULL, min_ESS = NULL))
  reference <- integrate(function(x) {
    vapply(x, function(mu) 2 * dnorm(mu, 0, scale) * prod(dnorm(y, mu, .3)), numeric(1))
  }, 0, Inf)$value
  set.seed(32L)
  for (method in c("normal", "warp3")) {
    value <- logml(add_marglik(fit, method = method))
    expect_lt(abs(value - log(reference)), .12)
  }
})

# Evaluate a single bound draw independently of proposal construction.
.single_draw_score <- function(a, plan, extras = NULL) {
  laws <- c(a$fit$model$priors, a$fit$model$auxiliary)
  theta <- c(a$draws[1L, names(laws)], extras)
  laws <- c(laws, plan$laws)
  log_prior <- sum(vapply(names(theta), function(id) {
    BayesTools::bt_log_density(laws[[id]], theta[[id]])
  }, numeric(1)))
  unname(.bridge_likelihood(a, plan)(theta) + log_prior)
}

test_that("cumulative weights have one bridge coordinate per local free ratio", {
  model <- bselmodel(yi = c(-.1, .2, .4, -.05, .6), sei = rep(.2, 5L), measure = "SMD",
    prior_effect = prior("point", list(.05)), prior_heterogeneity = prior("point", list(0)),
    prior_bias = prior_weightfunction("two-sided", c(.05, .2), wf_cumulative(c(2, 3, 1))),
    chains = 2L, sample = 500L, burnin = 200L, adapt = 1000L, seed = 13L,
    silent = TRUE, convergence_checks = set_convergence_checks(max_Rhat = NULL, min_ESS = NULL))
  a <- .analysis(model)
  plan <- .bias_bridge_spec(a)
  block <- .bias_bridge_coordinates(a$draws, plan)
  expect_identical(colnames(block$values), c("weight_ratio2", "weight_ratio3"))
  rows <- c(5L, 3L, 8L)
  coordinates <- cbind(a$draws[rows, names(a$fit$model$priors), drop = FALSE],
                       block$values[rows, , drop = FALSE])
  batch <- attr(.bridge_likelihood(a, plan), "bt_batch")
  expect_equal(as.numeric(batch(coordinates)), as.numeric(rowSums(log_lik(model)[rows, ])), tolerance = 1e-5)
  values <- block$values[1L, ]
  expect_equal(values[[1]], unname(a$draws[1L, "omega[2]"]))
  expect_equal(values[[2]], unname(a$draws[1L, "omega[3]"] / a$draws[1L, "omega[2]"]))
  expected <- sum(log_lik(model)[1L, ]) + dbeta(values[1], 4, 2, log = TRUE) + dbeta(values[2], 1, 3, log = TRUE)
  expect_equal(.single_draw_score(a, plan, values), unname(expected), tolerance = 1e-5)
  set.seed(58L)
  expect_true(is.finite(logml(add_marglik(model))))
})

test_that("a joint bridge uses absolute multivariate and powered likelihoods", {
  y <- c(.1, -.2, .15, .12)
  se <- c(.1, .2, .15, .22)
  V <- diag(se^2) + .003
  fixed <- prior("point", list(.05))
  controls <- list(chains = 2L, sample = 150L, burnin = 100L, adapt = 200L, seed = 12L,
                   measure = "SMD", silent = TRUE, convergence_checks = NULL)
  known <- do.call(brma.mv, c(list(yi = y, V = V, prior_effect = fixed), controls))
  truth <- .reference_normal(y, rep(.05, length(y)), V)
  expect_equal(logml(add_marglik(known)), truth, tolerance = 1e-5)
  expect_gt(abs(sum(log_lik(known)[1L, ]) - truth), 1e-4)
  powers <- c(.5, 1, 2, 1.5)
  powered <- do.call(brma, c(list(yi = y, sei = se, weights = powers,
    prior_effect = fixed, prior_heterogeneity = prior("point", list(.1))), controls))
  expected <- sum(powers * dnorm(y, .05, sqrt(se^2 + .1^2), log = TRUE))
  expect_equal(logml(add_marglik(powered)), expected, tolerance = 1e-5)
})

test_that("count proposals retain all observed-count constants and auxiliary priors", {
  controls <- list(chains = 2L, sample = 300L, burnin = 100L, adapt = 500L,
                   seed = 17L, silent = TRUE, convergence_checks = NULL)
  n1 <- c(11, 14, 16)
  n2 <- c(12, 14, 16)
  y1 <- c(5, 2, 7)
  y2 <- c(1, 2, 5)
  for (bin in c(TRUE, FALSE)) {
    data <- if (bin) list(measure = "OR", ai = y1, ci = y2, n1i = n1, n2i = n2) else
      list(measure = "IRR", x1i = y1, x2i = y2, t1i = n1, t2i = n2)
    object <- do.call(brma.glmm, c(data, controls))
    a <- .analysis(object)
    plan <- .bias_bridge_spec(a)
    laws <- c(a$fit$model$priors, a$fit$model$auxiliary)
    x <- a$draws[1L, names(laws)]
    midpoint <- if (bin) qlogis(x[sprintf("pi[%d]", 1:3)]) else x[sprintf("phi[%d]", 1:3)]
    half <- (x[["mu_intercept"]] + x[["tau"]] * x[sprintf("theta[%d]", 1:3)]) / 2
    ll <- if (bin) {
      dbinom(y1, n1, plogis(midpoint + half), log = TRUE) +
        dbinom(y2, n2, plogis(midpoint - half), log = TRUE)
    } else {
      dpois(y1, n1 * exp(midpoint + half), log = TRUE) +
        dpois(y2, n2 * exp(midpoint - half), log = TRUE)
    }
    lp <- sum(vapply(names(x), function(id) {
      BayesTools::bt_log_density(laws[[id]], x[[id]])
    }, numeric(1)))
    expect_length(x, 8L)
    coordinates <- a$draws[c(1L,7L,2L), rev(names(laws)), drop = FALSE]
    score <- .bridge_likelihood(a, plan)
    batch <- attr(score, "bt_batch")(coordinates)
    expect_equal(batch[1L], sum(ll), tolerance = 1e-5)
    expect_equal(as.numeric(batch), as.numeric(apply(coordinates, 1L, score)))
    expect_equal(.single_draw_score(a, plan), sum(ll) + lp, tolerance = 1e-5)
  }
})

test_that("independent publication weights are integrated on the prior scale", {
  for (scale in c("omega", "log_omega")) {
    law <- if (scale == "omega") prior("beta", list(3, 2)) else prior("normal", list(0, .5))
    selection <- prior_weightfunction("two-sided", c(.05, .2), wf_independent(law, scale))
    f <- bselmodel(yi = c(-.1, .2, .4, -.05, .6), sei = rep(.2, 5L), measure = "SMD",
      prior_effect = prior("point", list(.05)), prior_heterogeneity = prior("point", list(0)),
      prior_bias = selection, chains = 2L, sample = 350L, burnin = 200L, adapt = 1000L,
      seed = 13L, silent = TRUE, convergence_checks = NULL)
    a <- .analysis(f)
    plan <- .bias_bridge_spec(a)
    values <- .bias_bridge_coordinates(a$draws, plan)$values[1L, ]
    raw <- a$draws[1L, c("omega[2]", "omega[3]")]
    expected <- if (scale == "omega") raw else log(raw)
    expect_equal(unname(values), unname(expected))
    score <- sum(log_lik(f)[1L, ]) + sum(BayesTools::bt_log_density(law, expected))
    expect_equal(.single_draw_score(a, plan, values), score, tolerance = 1e-5)
    set.seed(18L)
    expect_true(is.finite(logml(add_marglik(f))))
  }
})

test_that("heterogeneity integration resolves the tails of concentrated priors", {
  y <- c(.05, .047, .054, .05, .049)
  se <- rep(.03, length(y))
  score <- function(effect, center, width, upper) {
    law <- prior("normal", list(center, width), list(0, upper))
    likelihood <- .gaussian_evidence(y, se, matrix(1, length(y), 1),
                                     list(prior("point", list(effect))))
    # Independent reference on the standard normal scale, with the exact
    # truncation event and normalization in those coordinates.
    mass <- pnorm((upper - center) / width) - pnorm(-center / width)
    integrand <- function(z) {
      tau <- center + z * width
      vapply(tau, function(t) {
        if (t < 0 || t > upper) return(0)
        prod(dnorm(y, effect, sqrt(se^2 + t^2)))
      }, 0) * dnorm(z) / mass
    }
    reference <- integrate(integrand, -Inf, Inf, rel.tol = 1e-10, abs.tol = 0)
    actual <- .integrate_heterogeneity(likelihood, law, y, se)
    expect_lt(abs(actual - log(reference$value)), 1e-5)
  }
  # The first posterior peak lies beyond the prior's 99.9th percentile.
  score(-.2, 0, .01, 100)
  score(.1, .3, .0001, 1)
  score(.1, .3, .0001, Inf)
})

test_that("a bridge follows the resolved gates and publication branches", {
  y <- c(.05, -.17, -.23, .21, -.19)
  se <- c(.21, .22, .17, .24, .20)
  controls <- list(yi = y, sei = se, measure = "GEN", prior_effect_null = NULL,
                   prior_heterogeneity_null = NULL, chains = 2L, sample = 1000L,
                   burnin = 150L, adapt = 500L, seed = 41L, silent = TRUE, convergence_checks = NULL)
  priors <- list(prior_effect = prior("normal", list(0, .3)),
                 prior_heterogeneity = prior("normal", list(0, .2), list(0, Inf)))
  continuous <- do.call(BMA, c(controls, priors))
  expect_length(.analysis(continuous)$fit$model$gates, 0)
  set.seed(73)
  expect_lt(abs(logml(add_marglik(continuous)) - logml(continuous)), .12)
  gated <- controls
  gated$prior_effect_null <- prior("point", list(0))
  gated_fit <- do.call(BMA, c(gated, priors))
  expect_lt(abs(logml(add_marglik(gated_fit)) - logml(gated_fit)), .12)

  exempt <- c(TRUE, rep(FALSE, 4L))
  pet <- list(prior_effect = prior("point", list(.1)), prior_heterogeneity = prior("point", list(0)),
              prior_bias = prior_PET("point", list(.4)), prior_bias_null = NULL,
              bias_exempt = exempt, effect_direction = "negative")
  single <- do.call(RoBMA, c(controls, pet))
  expected <- sum(dnorm(y, .1 - .4 * se * !exempt, se, log = TRUE))
  expect_equal(logml(add_marglik(single)), expected, tolerance = 1e-5)
  pet$prior_bias_null <- prior_none()
  multiple <- do.call(RoBMA, c(controls, pet))
  expect_length(.analysis(multiple)$fit$model$gates, 0)
  expected_none <- sum(dnorm(y, .1, se, log = TRUE))
  expected_mix <- max(expected, expected_none) + log(0.5 + 0.5 * exp(-abs(expected - expected_none)))
  expect_equal(logml(add_marglik(multiple)), expected_mix, tolerance = 1e-5)
})

test_that("a weighted cluster bridge integrates shared effects before forming a proposal", {
  d <- data.frame(y = c(.21, -.19, .06, -.1, .12, .02), se = c(.11, .23, .22, .12, .14, .21),
    w = c(.8, 2, 1.3, .5, 1.2, .7), g = c("a", "b", "a", "b", "c", "c"),
    x = c(-.6, .3, .2, -.4, .15, .25))
  fixed <- function(x) prior("point", list(x))
  fit <- function(effect) {
    brma(yi = y, sei = se, weights = w, scale = ~x, cluster = g, data = d, measure = "GEN",
      standardize_continuous_predictors = FALSE, prior_effect = effect, prior_scale = fixed(.4),
      prior_heterogeneity = fixed(.15), prior_heterogeneity_allocation = fixed(.6),
      chains = 2L, sample = 600L, burnin = 150L, adapt = 500L, seed = 12L, silent = TRUE,
      convergence_checks = NULL)
  }
  tau <- .15 * exp(.4 * d$x)
  v <- d$se^2 + .4 * tau^2
  M <- diag(v/d$w) + .6 * tcrossprod(tau) * outer(d$g, d$g, "==")
  offset <- .5 * sum((1 - d$w) * log(2*pi*v) - log(d$w))
  truth <- function(variance) .reference_normal(d$y, rep(.1, 6), M + variance) + offset
  exact <- add_marglik(fit(fixed(.1)))
  expect_equal(logml(exact), truth(0), tolerance = 1e-5)
  expect_null(.analysis(exact)$results[["bridge"]])
  expect_length(.analysis(exact)$results$marglik_diagnostics$integrated_auxiliary, 3L)
  model <- fit(prior("normal", list(.1, .2)))
  a <- .analysis(model)
  block <- a$draws[c(2L, 19L, 1L), rev(names(a$fit$model$priors)), drop = FALSE]
  batch <- attr(.bridge_likelihood(a, NULL), "bt_batch")(block)
  expected <- vapply(block[, "mu_intercept"], function(mu) .reference_normal(d$y, mu, M) + offset, 0)
  expect_equal(as.numeric(batch), as.numeric(expected), tolerance = 1e-5)
  set.seed(54L)
  state <- .Random.seed
  scored <- add_marglik(model)
  expect_identical(.Random.seed, state)
  set.seed(74L)
  expect_identical(logml(add_marglik(model)), logml(scored))
  expect_lt(abs(logml(scored) - truth(.2^2)), .08)
})

test_that("a slope multiplier belongs to the design for evidence calculations", {
  d <- data.frame(y = c(.08, -.12, .16, .04, -.11), x = c(-1, .2, .5, .15, -.4))
  fit <- function(multiplier, heterogeneity) {
    effect <- prior("normal", list(.1, .2))
    attr(effect, "multiply_by") <- multiplier
    brma(yi = y, sei = rep(.25, 5), mods = ~ x, data = d, measure = "GEN",
      prior_effect = prior("point", list(.05)), prior_mods = effect, prior_heterogeneity = heterogeneity,
      standardize_continuous_predictors = FALSE, chains = 2L, sample = 600L, burnin = 150L,
      adapt = 500L, seed = 12L, silent = TRUE, convergence_checks = NULL)
  }
  for (multiplier in list(-2, "tau")) {
    model <- fit(multiplier, prior("point", list(.15)))
    scale <- if (is.character(multiplier)) .15 else multiplier
    M <- diag(.25^2 + .15^2, 5L) + (.2 * scale)^2 * tcrossprod(d$x)
    truth <- .reference_normal(d$y, .05 + .1 * scale * d$x, M)
    expect_equal(logml(model), truth, tolerance = 1e-5)
    expect_lt(abs(logml(add_marglik(model)) - truth), .06)
  }
  stochastic <- fit("tau", prior("normal", list(0, .15), list(0, Inf)))
  expect_error(logml(stochastic), class = "RoBMA_unavailable")
  expect_true(is.finite(logml(add_marglik(stochastic))))
})
