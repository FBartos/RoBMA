test_that("marginal means use qCMDE for Bayes factors and KDE for plots by default", {
  d <- data.frame(y = c(.1, .3, -.1, .2, .8, .9, .7, 1), se = rep(c(.1, .15), 4), f = gl(2, 4, labels = c("a", "b")))
  fit <- suppressWarnings(brma(yi = y, sei = se, mods = ~ f, data = d, measure = "GEN", prior_unit_information_sd = 1,
                               sample = 500, burnin = 200, adapt = 200, chains = 2, seed = 1, silent = TRUE))
  table <- function(...) suppressWarnings(as.data.frame(summary(marginal_means(fit, parameter = "f", bf = TRUE, ...))))
  default <- table()
  expect_equal(default, table(density_method = "qCMDE"))
  expect_false(isTRUE(all.equal(default$BF10, table(density_method = "KDE")$BF10)))
  test <- function(...) suppressWarnings(as.data.frame(hypothesis(marginal_means(fit, parameter = "f"), "f[b] = 0", ...)))
  expect_equal(test(), test(density_method = "qCMDE"))

  curve <- function(means, ...) suppressWarnings(prepare_plot(means, "marginal_means", "f", ...))$payload$curves$y
  kde <- curve(marginal_means(fit, density_method = "KDE"))
  qcmde <- curve(marginal_means(fit, density_method = "qCMDE"))
  expect_equal(curve(marginal_means(fit)), kde)
  expect_equal(curve(marginal_means(fit), density_method = "qCMDE"), qcmde)
  expect_false(isTRUE(all.equal(kde, qcmde)))

  expect_no_error(marginal_means(fit, normal_approximation = TRUE))
  for (method in c("KDE", "qCMDE")) {
    expect_error(marginal_means(fit, normal_approximation = TRUE, density_method = method), class = "RoBMA_input_error")
  }
})

test_that("the density of a sum of coefficients is precise if the subgroups differ in precision", {
  se <- rep(c(.01, .2), c(12, 6))
  for (mean in c(.5, .32)) {
    d <- data.frame(y = c(.01 * rep(c(-1, -.5, .5, 1), 3), mean + .2 * rep(-1:1, 2)), se = se, f = gl(2, 12, 18, labels = c("a", "b")))
    fit <- brma(yi = y, sei = se, mods = ~ f, data = d, measure = "GEN", prior_unit_information_sd = 1, prior_heterogeneity = prior("point", list(0)),
                prior_effect = prior("normal", list(0, .5)), prior_mods = prior_factor("normal", list(0, .5), contrast = "treatment"),
                sample = 2000, burnin = 500, adapt = 500, chains = 2, seed = 1, silent = TRUE)
    X <- cbind(1, d$f == "b")
    V <- solve(crossprod(X / se) + diag(4, 2))
    exact <- dnorm(0, 0, sqrt(.5), log = TRUE) - dnorm(0, sum(V %*% crossprod(X, d$y / se^2)), sqrt(sum(V)), log = TRUE)
    expect_lt(abs(log(hypothesis(marginal_means(fit), "f[b] = 0")$BF) - exact), .05)
  }
})

test_that("the density of a sum of coefficients fits the priors of the coefficients", {
  # a mixture of a narrow and a wide normal prior of the slope
  d <- data.frame(x = rep(c(-.02, .02), 8), se = .08)
  d$y <- .065 + .08 * rep(c(-1, -1, .5, .5, 1, 1, -.5, -.5), 2) + 3 * d$x
  fit <- BMA(yi = y, sei = se, mods = ~ x, data = d, measure = "GEN", prior_unit_information_sd = 1, standardize_continuous_predictors = FALSE,
             prior_effect = prior("normal", list(0, .5)), prior_effect_null = NULL, prior_heterogeneity = prior("point", list(0)),
             prior_heterogeneity_null = NULL, prior_mods = list(x = prior("normal", list(0, 1))),
             prior_mods_null = list(x = prior("normal", list(0, .05))), sample = 2500, burnin = 500, adapt = 500, chains = 2, seed = 12, silent = TRUE)
  w <- c(1, sd(d$x))
  X <- cbind(1, d$x)
  parts <- vapply(c(.05, 1), function(slope) {
    P <- diag(c(.5, slope)^2)
    S <- diag(d$se^2) + X %*% P %*% t(X)
    K <- P %*% crossprod(X, solve(S))
    V <- P - K %*% X %*% P
    c(exp(-sum(log(diag(chol(S)))) - sum(d$y * solve(S, d$y)) / 2), dnorm(0, 0, sqrt(sum(P * tcrossprod(w)))),
      dnorm(0, sum(w * K %*% d$y), sqrt(sum(V * tcrossprod(w)))))
  }, numeric(3))
  exact <- mean(parts[2, ]) / weighted.mean(parts[3, ], parts[1, ])
  means <- marginal_means(fit, parameter = "x", levels = "1SD", density_control = list(samples = Inf))
  expect_lt(abs(log(hypothesis(means, "x[1SD] = 0")$BF / exact)), .15)

  # a positive slope with an intercept that is above the null hypothesis
  d <- data.frame(f = gl(2, 12, 18, labels = c("a", "b")), se = .08)
  d$y <- ifelse(d$f == "a", .09, .15) + .08 * rep(c(-1, 1, -.5, .5, 0, 0), 3)
  fit <- brma(yi = y, sei = se, mods = ~ f, data = d, measure = "GEN", prior_unit_information_sd = 1, prior_heterogeneity = prior("point", list(0)),
              prior_effect = prior("normal", list(0, .5)), prior_mods = prior_factor("normal", list(0, .5), list(0, Inf), contrast = "treatment"),
              sample = 2000, burnin = 500, adapt = 500, chains = 2, seed = 1, silent = TRUE)
  joint <- function(intercept, slope) {
    a <- d$f == "a"
    dnorm(intercept, 0, .5) * 2 * dnorm(slope, 0, .5) * dnorm(intercept, mean(d$y[a]), .08 / sqrt(12)) *
      dnorm(intercept + slope, mean(d$y[!a]), .08 / sqrt(6))
  }
  height <- integrate(function(s) joint(-s, s), 0, 1, rel.tol = 1e-10)$value
  total <- integrate(Vectorize(function(s) integrate(function(m) joint(m, s), -.3, .5, rel.tol = 1e-10)$value), 0, .5, rel.tol = 1e-8)$value
  exact <- log(dnorm(0, 0, sqrt(.5)) * total / height)
  expect_lt(abs(log(suppressWarnings(hypothesis(marginal_means(fit), "f[b] = 0"))$BF) - exact), 1)
})

test_that("a component with few draws or a limited prior is not hidden by the precision of the others", {
  data <- function(a, b, se_a = .01, se_b = .2) {
    data.frame(y = c(a + se_a * rep(c(-1, -.5, .5, 1), 3), b + se_b * rep(-1:1, 2)), se = rep(c(se_a, se_b), c(12, 6)), f = gl(2, 12, 18, labels = c("a", "b")))
  }
  check <- function(d, narrow, seed, exact, sample = 1000) {
    fit <- BMA(yi = y, sei = se, mods = ~ f, data = d, measure = "GEN", prior_unit_information_sd = 1, prior_effect = prior("normal", list(0, .5)),
               prior_effect_null = NULL, prior_heterogeneity = prior("point", list(0)), prior_heterogeneity_null = NULL,
               prior_mods = list(f = prior_factor("normal", list(0, .5), contrast = "treatment")), prior_mods_null = list(f = narrow),
               sample = sample, burnin = 500, adapt = 500, chains = 2, seed = seed, silent = TRUE)
    expect_warning(result <- hypothesis(marginal_means(fit, parameter = "f", levels = "b"), "f[b] = 0"), "precision", class = "RoBMA_density_warning")
    expect_lt(abs(log(result$BF / exact)), 1)
  }
  # exact values from the integration over the intercept and the slope
  check(data(.002, .4), prior_factor("normal", list(0, .125), list(0, Inf), contrast = "treatment"), 1, 6919.813)
  check(data(0, .35), prior_factor("normal", list(0, .05), contrast = "treatment"), 3, 96.96194)
  # no draws of the narrow component among the evaluated ones
  check(data(0, .38), prior_factor("normal", list(0, .05), contrast = "treatment"), 10, 477.42, sample = 2500)
  # the limited prior excludes the value for all evaluated draws
  fit <- brma(yi = y, sei = se, mods = ~ f, data = data(.1, .21, .08, .08), measure = "GEN", prior_unit_information_sd = 1, prior_effect = prior("normal", list(0, .5)),
              prior_heterogeneity = prior("point", list(0)), prior_mods = prior_factor("normal", list(0, .03), list(0, Inf), contrast = "treatment"),
              sample = 2500, burnin = 500, adapt = 500, chains = 2, seed = 1, silent = TRUE)
  expect_warning(result <- hypothesis(marginal_means(fit, parameter = "f", levels = "b"), "f[b] = 0"), "precision", class = "RoBMA_density_warning")
  expect_lt(abs(log(result$BF / 4.188e11)), 1)
  # nine draws of a component with 92 % of the density, next to a null hypothesis
  # without a moderator, have the exact direction
  d <- data.frame(f = factor(rep(c("a", "b", "c", "d"), c(12, 6, 6, 6))), se = rep(c(.01, .2, .15, .15), c(12, 6, 6, 6)),
                  y = c(.014 + .01 * rep(c(-1, -.5, .5, 1), 3), .12 + .2 * rep(-1:1, 2), .014 + .15 * rep(-1:1, 2), .014 + .15 * rep(-1:1, 2)))
  fit <- suppressWarnings(BMA(yi = y, sei = se, mods = ~ f, data = d, measure = "GEN", prior_unit_information_sd = 1, prior_effect = prior("normal", list(0, .5)),
                              prior_effect_null = NULL, prior_heterogeneity = prior("point", list(0)), prior_heterogeneity_null = NULL,
                              prior_mods = list(f = prior_factor("normal", list(0, .5), contrast = "treatment")), prior_mods_null = list(f = prior("point", list(0))),
                              sample = 1000, burnin = 500, adapt = 500, chains = 2, seed = 1, silent = TRUE))
  included <- mean(fit$analysis$fit$events[, "f"])
  # the precision of the coefficients with the moderator, and of the intercept without it
  X <- stats::model.matrix(~ f, d)
  density <- function(X, w) {
    V <- solve(crossprod(X, X / d$se^2) + diag(4, ncol(X)))
    dnorm(0, sum(w * V %*% crossprod(X, d$y / d$se^2)), sqrt(sum(w * V %*% w)))
  }
  exact <- mean(dnorm(0, 0, c(.5, sqrt(.5)))) / (included * density(X, c(1, 1, 0, 0)) + (1 - included) * density(X[, 1L, drop = FALSE], 1))
  expect_warning(result <- hypothesis(marginal_means(fit, parameter = "f", levels = "b"), "f[b] = 0"), "precision", class = "RoBMA_density_warning")
  expect_equal(result$BF, exact, tolerance = .02)
})

test_that("contrasts of a scale regression are available", {
  d <- data.frame(f = gl(3, 6, labels = c("a", "b", "c")), se = .1, y = rep(c(-.1, .1, -.05, -.2, .25, .3), 3) * rep(c(1, 1.5, .7), each = 6))
  fit <- brma(yi = y, sei = se, scale = ~ f, data = d, measure = "GEN", prior_unit_information_sd = 1, prior_effect = prior("point", list(0)),
              prior_heterogeneity = prior("point", list(.2)), prior_scale = prior_factor("normal", list(0, .5), contrast = "treatment"),
              sample = 1500, burnin = 500, adapt = 500, chains = 2, seed = 1, silent = TRUE)
  # quadrature
  level <- function(k, slope) vapply(slope, function(s) exp(sum(dnorm(d$y[d$f == k], 0, sqrt(.01 + .04 * exp(2 * s)), log = TRUE)) + 6), 0) * dnorm(slope, 0, .5)
  both <- integrate(function(s) level("b", s) * level("c", s), -4, 4, rel.tol = 1e-10)$value
  each <- vapply(c("b", "c"), function(k) integrate(function(s) level(k, s), -4, 4, rel.tol = 1e-10)$value, 0)
  expect_equal(hypothesis(fit, "log_tau_f[b] = log_tau_f[c]")$BF, dnorm(0, 0, sqrt(.5)) * prod(each) / both, tolerance = .02)
})

test_that("marginal means that move with one coefficient have exact limits", {
  d <- data.frame(x = c(.4, .7, 1.1, 1.3), se = .2)
  d$y <- .05 * d$x
  fit <- brma(yi = y, sei = se, mods = ~ x, data = d, measure = "GEN", prior_unit_information_sd = 1, prior_effect = prior("point", list(0)),
              prior_heterogeneity = prior("point", list(0)), prior_mods = prior("normal", list(0, .3), list(0, Inf)),
              standardize_continuous_predictors = FALSE, sample = 1000, burnin = 200, adapt = 200, chains = 2, seed = 1, silent = TRUE)
  variance <- 1 / (sum(d$x^2 / d$se^2) + 1 / .3^2)
  mean <- variance * sum(d$x * d$y / d$se^2)
  exact <- 2 * dnorm(0, 0, .3) / (dnorm(0, mean, sqrt(variance)) / pnorm(mean / sqrt(variance)))
  expect_equal(as.data.frame(summary(marginal_means(fit, parameter = "x", bf = TRUE)))$BF10, rep(exact, 3), tolerance = 1e-6)
  # a prior that is not normal and a fixed intercept
  d$y <- d$y + .3
  fit <- brma(yi = y, sei = se, mods = ~ x, data = d, measure = "GEN", prior_unit_information_sd = 1, prior_effect = prior("point", list(.3)),
              prior_heterogeneity = prior("point", list(0)), prior_mods = prior("t", list(0, .5, 3), list(0, Inf)),
              standardize_continuous_predictors = FALSE, sample = 1000, burnin = 200, adapt = 200, chains = 2, seed = 1, silent = TRUE)
  ratio <- function(b) 4 * dt(b / .5, 3) * exp(sum(d$x * (d$y - .3) / d$se^2) * b - sum((d$x / d$se)^2) * b^2 / 2)
  exact <- integrate(ratio, 0, Inf, rel.tol = 1e-10)$value
  expect_equal(as.data.frame(summary(marginal_means(fit, parameter = "x", bf = TRUE, null_hypothesis = .3)))$BF10, rep(exact, 3), tolerance = 1e-5)
})

test_that("a Bayes factor that cannot be computed does not remove the estimates", {
  d <- data.frame(y = c(.1, .3, -.1, .2), se = .1)
  fit <- suppressWarnings(brma(yi = y, sei = se, data = d, measure = "GEN", prior_unit_information_sd = 1, sample = 500, burnin = 200, adapt = 200,
                               chains = 2, seed = 1, silent = TRUE))
  table <- suppressWarnings(summary(marginal_means(fit, bf = TRUE, null_hypothesis = 15)))
  expect_true(is.na(as.data.frame(table)$BF10))
  expect_equal(as.data.frame(table)$Mean, mean(.analysis(fit)$draws[, "mu_intercept"]))
  expect_match(table$warnings[[1L]]$text, "Bayes factor is not available")
})
