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
