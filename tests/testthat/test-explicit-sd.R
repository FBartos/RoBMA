test_that("a complete declaration repeats its SD law without allocating its variance", {
  d <- data.frame(y = c(.21,-.19,.25,.06,-.12,.15), x = 1:6,
                  study = rep(1:3,each = 2L), site = rep(1:2,3L), obs = 1:6)
  V <- diag(.04,6L)
  point <- function(sd) prior("point", list(sd))
  random <- list(~1|study, ~1|site, ~1|obs)
  run <- function(law) brma.mv(yi = y, V = V, data = d, random = random, measure = "SMD",
    prior_effect = point(.1), prior_heterogeneity = law, chains = 1L, sample = 50L,
    burnin = 30L, adapt = 200L, seed = 35L, silent = TRUE, convergence_checks = NULL)
  K <- list(outer(d$study, d$study, "=="), outer(d$site, d$site, "=="), diag(6))
  check <- function(law, sd) {
    fit <- run(law)
    a <- .analysis(fit)
    expect_false("tau" %in% names(a$priors))
    expect_false(any(grepl("share", names(a$priors))))
    latent <- Reduce("+", Map(function(v, matrix) v^2*matrix, sd, K))
    expect_equal(unname(.latent_cov(a, 1L)), unname(latent), tolerance = 1e-8)
    Q <- solve(V + latent)
    expected <- stats::dnorm(drop(Q %*% (d$y - .1)) / diag(Q), sd = sqrt(1/diag(Q)), log = TRUE)
    expect_equal(as.numeric(log_lik(fit)[1L, ]), expected, tolerance = 1e-5)
  }
  check(prior_random(sd = point(.3)), rep(.3, 3L))
  check(prior_random(covariance = random_covariance(sd = point(.3))), rep(.3, 3L))
  check(prior_random(sd = point(.2), study = random_block(sd = point(.3)),
                     site = random_block(covariance = random_covariance(sd = point(.1)))),
        c(.3, .1, .2))
  check(prior_random(covariance = random_covariance(sd = point(.2)), study = random_block(sd = point(.3))),
        c(.3, .2, .2))
  check(prior_random(study = random_block(sd = point(.1)), site = random_block(sd = point(.2)),
                     obs = random_block(sd = point(.3))), c(.1, .2, .3))
  expect_error(run(prior_random(study = random_block(sd = point(.1)))), "Missing SD")
  expect_error(run(prior_random(sd = prior("normal", list(0, .3)))), class = "RoBMA_input_error")
  expect_error(BMA.mv(yi = y, V = V, data = d, random = random, measure = "SMD",
                      prior_heterogeneity = prior_random(sd = point(.3)), only_priors = TRUE),
               class = "RoBMA_input_error")
})

test_that("complete SD roots have separate stochastic coordinates and preserve rescaling semantics", {
  d <- data.frame(y = c(.2, -.1, .3, -.2, .4, .1), study = rep(1:3, each = 2), obs = 1:6)
  law <- prior("gamma", list(3, 10))
  fit <- brma.mv(yi = y, V = diag(.04,6L), data = d, random = list(~1|study, ~1|obs),
    measure = "SMD", prior_heterogeneity = prior_random(sd = law), rescale_priors = 2,
    chains = 2L, sample = 300L, burnin = 200L, adapt = 1000L, seed = 42L,
    silent = TRUE, convergence_checks = NULL)
  a <- .analysis(fit)
  expect_identical(a$priors$tau_study, law)
  expect_identical(a$priors$tau_obs, law)
  expect_true(any(a$draws[, "tau_study"] != a$draws[, "tau_obs"]))
  expect_equal(diag(.latent_cov(a, 1L)), rep(sum(a$draws[1L, c("tau_study", "tau_obs")]^2),6L))
})

test_that("a homogeneous covariance block and an independent intercept use their own SDs", {
  d <- data.frame(y = c(.25,.05,-.2,.35,.4,-.1),
                  time = factor(rep(1:2,3L)), study = rep(1:3,each = 2L), obs = 1:6)
  V <- diag(.04,6L)
  cs <- random_covariance(sd = prior("point", list(.4)),
                          cor = prior("point", list(.2)), cor_scale = "cor")
  fit <- brma.mv(yi = y, V = V, data = d, measure = "SMD",
    random = list(study = ~cs(time | study), obs = ~1 | obs),
    prior_heterogeneity = prior_random(sd = prior("point", list(.3)),
                                       study = random_block(covariance = cs)),
    prior_effect = prior("point", list(.1)), sample = 50L, chains = 1L,
    burnin = 30L, adapt = 200L, seed = 35L, silent = TRUE, convergence_checks = NULL)
  a <- .analysis(fit)
  R <- .2 * outer(d$study, d$study, "==") + .8 * diag(6L)
  latent <- .4^2 * R + .3^2 * diag(6L)
  expect_equal(unname(.latent_cov(a, 1L)), unname(latent), tolerance = 1e-8)
  Q <- solve(V + latent)
  expected <- stats::dnorm(drop(Q %*% (d$y - .1)) / diag(Q), sd = sqrt(1/diag(Q)), log = TRUE)
  expect_equal(as.numeric(log_lik(fit)[1L, ]), expected, tolerance = 1e-5)
})

test_that("an explicit heterogeneous block exposes the prior of each physical coefficient SD", {
  d <- data.frame(y = 1:9/10, id = rep(1:3,each = 3), visit = factor(rep(1:3,3)), x = 1:9, obs = 1:9)
  law <- prior("normal", list(0, .3), list(0, Inf))
  build <- function(random) brma.mv(yi = y, V = diag(.04,9), data = d, measure = "SMD",
    random = random, only_priors = TRUE, prior_heterogeneity = prior_random(sd = law))
  fit <- build(~hcs(visit | id))
  p <- prepare_plot(fit, "prior", "tau(visit[2])", component = "random")$payload
  expect_lt(max(abs(p$curves$y - 2*stats::dnorm(p$curves$x, sd = .3))), 1e-5)
  variance <- prepare_plot(fit, "prior", "tau2(visit[2])", prior_range = c(.01,.5))$payload$curves
  expect_lt(max(abs(variance$y - stats::dnorm(sqrt(variance$x), sd = .3) / sqrt(variance$x))), 1e-5)
  expect_identical(print_prior(fit, "tau(visit[2])", silent = TRUE), law)
  share <- prepare_plot(fit, "prior", "tau2_prop(visit[2])")$payload$curves
  expect_equal(share$y, stats::dbeta(share$x, .5, 1), tolerance = 1e-5)
  multiplier <- prepare_plot(fit, "prior", "tau_mult(visit[2])")$payload$curves
  expect_true(all(multiplier$x >= 0 & multiplier$x <= sqrt(3)))
  expect_equal(multiplier$y, rep(1 / sqrt(3), nrow(multiplier)), tolerance = 1e-5)
  squared <- prepare_plot(fit, "prior", "tau2_mult(visit[2])")$payload$curves
  expect_equal(squared$y, stats::dbeta(squared$x / 3, .5, 1) / 3, tolerance = 1e-5)
  shared <- prepare_plot(fit, "prior", "tau_common")$payload$curves
  expected <- 2*shared$x * stats::dgamma(shared$x^2, 1.5, 1.5/.3^2)
  expect_lt(max(abs(shared$y - expected)), 1e-5)
  rho <- prepare_plot(fit, "prior", "rho")$payload$curves
  expect_lt(max(abs(rho$y - 2/3)), 1e-5)
  joint <- build(list(study = ~1 + x | id, obs = ~1 | obs))
  expect_identical(print_prior(joint, "(mu) study: tau(intercept)", silent = TRUE), law)
  slope <- prepare_plot(joint, "prior", "study: tau(x)", standardized_coefficients = FALSE)$payload$curves
  expect_lt(max(abs(slope$y - 2*stats::dnorm(slope$x, sd = .3/stats::sd(d$x)))), 1e-5)
  rho <- prepare_plot(joint, "prior", "study: rho(intercept,x)")$payload$curves
  expect_lt(max(abs(rho$y - .5)), 1e-5)
  printed <- print_prior(joint, component = "random", silent = TRUE)
  expect_identical(names(printed), "random")
  expect_s3_class(printed$random, "bt_random_prior_summary")
  out_txt <- utils::capture.output(print_prior(joint, component = "random"))
  expect_true(any(grepl("study", out_txt, fixed = TRUE)))
  expect_true(any(grepl("obs", out_txt, fixed = TRUE)))
})
