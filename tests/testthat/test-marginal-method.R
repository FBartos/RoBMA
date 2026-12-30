test_that("marginal means use qCMDE for Bayes factors and KDE for plots by default", {
  d <- data.frame(y = c(.1, .3, -.1, .2, .8, .9, .7, 1), se = rep(c(.1, .15), 4), f = gl(2, 4, labels = c("a", "b")))
  fit <- suppressWarnings(brma(yi = y, sei = se, mods = ~ f, data = d, measure = "GEN", prior_unit_information_sd = 1,
                               sample = 500, burnin = 200, adapt = 200, chains = 2, seed = 1, silent = TRUE))
  table <- function(...) {
    suppressWarnings(as.data.frame(summary(marginal_means(fit, parameter = "f", bf = TRUE, hypothesis_control = list(...)))))
  }
  default <- table()
  expect_equal(default, table(density_method = "qCMDE"))
  expect_false(isTRUE(all.equal(default$BF10, table(density_method = "KDE")$BF10)))
  test <- function(...) suppressWarnings(as.data.frame(hypothesis(marginal_means(fit, parameter = "f"), "f[b] = 0", ...)))
  expect_equal(test(), test(density_method = "qCMDE"))

  curve <- function(means, ...) suppressWarnings(prepare_plot(means, "marginal_means", "f", ...))$payload$curves$y
  kde <- curve(marginal_means(fit), density_method = "KDE")
  qcmde <- curve(marginal_means(fit), density_method = "qCMDE")
  expect_equal(curve(marginal_means(fit)), kde)
  expect_false(isTRUE(all.equal(kde, qcmde)))

  # the options change the defaults, and an argument takes precedence
  old <- RoBMA.options()[c("default_density_method.hypothesis", "default_density_method.plot")]
  on.exit(do.call(RoBMA.options, old))
  RoBMA.options(default_density_method.hypothesis = "KDE", default_density_method.plot = "qCMDE")
  expect_equal(table(), suppressWarnings(table(density_method = "KDE")))
  expect_equal(table(density_method = "qCMDE"), default)
  expect_equal(test(), test(density_method = "KDE"))
  expect_equal(suppressWarnings(as.data.frame(hypothesis(fit, "f[b] = 0"))),
               suppressWarnings(as.data.frame(hypothesis(fit, "f[b] = 0", density_method = "KDE"))))
  expect_equal(curve(marginal_means(fit)), qcmde)
  expect_equal(curve(marginal_means(fit), density_method = "KDE"), kde)
  line <- function(...) lines(fit, parameter = "f", level = "b", as_data = TRUE, ...)
  expect_gt(length(line()$curves), 0)
  expect_equal(line()$curves, line(density_method = "qCMDE")$curves)
  expect_error(marginal_means(fit, hypothesis_control = list(density_method = "KDE", density_control = list(samples = Inf))),
               "require qCMDE", class = "RoBMA_input_error")
  whole <- function(...) suppressWarnings(plot(fit, "f", level = "b", as_data = TRUE, ...))
  expect_equal(whole(), whole(density_method = "qCMDE"))
  for (value in list("normal", "other", NA, c("KDE", "qCMDE"), matrix("KDE"))) {
    expect_error(RoBMA.options(default_density_method.plot = value), "must be one of", class = "RoBMA_input_error")
  }
  do.call(RoBMA.options, old)

  # the former arguments
  removed <- function(message, ...) expect_error(marginal_means(fit, ...), message, fixed = TRUE, class = "RoBMA_input_error")
  removed("hypothesis_control = list(hypothesis = \". = 0\").", null_hypothesis = 0)
  removed("hypothesis_control = list(density_method = \"normal\").", normal_approximation = FALSE)
  removed("Select the density estimator of a plot in plot().", density_method = "KDE")
  removed("the arguments 'null_hypothesis', 'density_control'", null_hypothesis = .1, density_control = list(samples = 50))
  removed("density_method = \"qCMDE\", density_control = list(samples = 1000)).", density_method = "KDE", density_control = NULL)
  removed("hypothesis_control = list(density_method = \"normal\").", normal_approximation = TRUE, density_method = "normal")
  removed("for 'hypothesis_control'", .1)
  removed("Name the arguments of marginal_means().", 2, bf = TRUE, hypothesis_control = list(density_method = "qCMDE"))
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
  means <- marginal_means(fit, parameter = "x", levels = "1SD", hypothesis_control = list(density_control = list(samples = Inf)))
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

test_that("a component without draws at the tested value or with other heterogeneity is not missed", {
  estimates <- function(a, b, se) {
    data.frame(y = c(a + se[1L] * rep(c(-1, -.5, .5, 1), 3), b + se[2L] * rep(-1:1, 2)), se = rep(se, c(12, 6)), f = gl(2, 12, 18, labels = c("a", "b")))
  }
  average <- function(d, ..., seed) {
    suppressWarnings(BMA(yi = y, sei = se, mods = ~ f, data = d, measure = "GEN", prior_unit_information_sd = 1, prior_effect = prior("normal", list(0, .5)),
                         prior_effect_null = NULL, ..., sample = 2500, burnin = 500, adapt = 500, chains = 2, seed = seed, silent = TRUE))
  }
  slope <- function(...) list(f = prior_factor("normal", ..., contrast = "treatment"))
  none <- prior("point", list(0))
  # four draws of a half-normal prior with 81 % of the density, none of which covers zero
  fit <- average(estimates(.025, .4, c(.06, .2)), prior_heterogeneity = none, prior_heterogeneity_null = NULL,
                 prior_mods = slope(list(0, .5)), prior_mods_null = slope(list(0, .015), list(0, Inf)), seed = 2)
  for (samples in c(500, Inf)) {
    expect_warning(result <- hypothesis(marginal_means(fit, parameter = "f"), "f[b] = 0", density_control = list(samples = samples)),
                   "imprecise for a component", class = "RoBMA_density_warning")
    expect_false(density_diagnostics(result)$bf_grade_met)
  }
  # five draws with heterogeneity, which 500 draws miss, have 78 % of the density
  fit <- average(estimates(0, .22, c(.08, .1)), prior_heterogeneity = prior("normal", list(.2, .04), list(0, Inf)), prior_heterogeneity_null = none,
                 prior_mods = slope(list(0, .5)), prior_mods_null = list(f = NULL), seed = 5)
  expect_warning(result <- hypothesis(marginal_means(fit, parameter = "f"), "f[b] = 0"), "precision", class = "RoBMA_density_warning")
  expect_lt(abs(log(result$BF / 19220.96)), 1)
  expect_equal(density_diagnostics(result)$requested_samples, 500)
})

test_that("the limits of a prior do not prevent a density at a value that few draws reach", {
  d <- data.frame(y = c(.01 + .4 * rep(c(-1, 1), 4), .35 + .25 * rep(c(-1, 1), 4)), se = rep(c(.4, .25), each = 8), f = gl(2, 8, labels = c("a", "b")))
  fit <- brma(yi = y, sei = se, mods = ~ f, data = d, measure = "GEN", prior_unit_information_sd = 1, prior_effect = prior("exp", list(80)),
              prior_heterogeneity = prior("point", list(0)), prior_mods = list(f = prior_factor("uniform", list(-.05, .4), contrast = "treatment")),
              sample = 1000, burnin = 500, adapt = 500, chains = 2, seed = 1, silent = TRUE)
  result <- suppressWarnings(hypothesis(marginal_means(fit, parameter = "f"), "f[b] = 0"))
  # the prior and posterior density of the sum by quadrature
  prior_at <- function(m) dexp(m, 80) / .45
  likelihood <- function(m, s) exp(-4 * (m - .01)^2 / .4^2 - 4 * (m + s - .35)^2 / .25^2)
  total <- integrate(Vectorize(function(m) dexp(m, 80) / .45 * integrate(function(s) likelihood(m, s), -.05, .4, rel.tol = 1e-9)$value), 0, .5, rel.tol = 1e-8)$value
  bf <- integrate(prior_at, 0, .05)$value * total / integrate(function(m) prior_at(m) * likelihood(m, -m), 0, .05)$value
  expect_lt(abs(log(result$BF / bf)), .3)
  expect_no_error(prepare_plot(marginal_means(fit, parameter = "f"), "marginal_means", "f", density_method = "qCMDE"))
})

test_that("a narrow prior of a coefficient does not prevent a density in the tail", {
  d <- data.frame(y = c(.175 + .15 * rep(c(-1, -.5, .5, 1), 3), .185 + .2 * rep(-1:1, 2)), se = rep(c(.15, .2), c(12, 6)),
                  f = gl(2, 12, 18, labels = c("a", "b")))
  # quadrature gives the exact Bayes factors
  narrow <- list(list("uniform", list(0, .05), 15889.6), list("gamma", list(2, 100), 12611.9), list("lognormal", list(-4, .5), 16917.4))
  for (case in narrow) {
    fit <- brma(yi = y, sei = se, mods = ~ f, data = d, measure = "GEN", prior_unit_information_sd = 1, prior_effect = prior("normal", list(0, .5)),
                prior_heterogeneity = prior("point", list(0)), prior_mods = list(f = prior_factor(case[[1L]], case[[2L]], contrast = "treatment")),
                sample = 2000, burnin = 500, adapt = 500, chains = 2, seed = 1, silent = TRUE)
    result <- suppressWarnings(hypothesis(marginal_means(fit, parameter = "f"), "f[b] = 0"))
    expect_lt(abs(log(result$BF / case[[3L]])), .3)
    # the draws with the uniform prior have an effective size of 47, below the limit
    if (case[[1L]] != "uniform") expect_no_error(prepare_plot(marginal_means(fit, parameter = "f"), "marginal_means", "f", density_method = "qCMDE"))
  }
})

test_that("the summary of the marginal means describes its test", {
  d <- data.frame(y = c(.1, .2, .4, .5, .3, .2), se = .1, f = gl(2, 3, labels = c("a", "b")))
  fit <- suppressWarnings(BMA(yi = y, sei = se, mods = ~ f, data = d, measure = "OR", prior_unit_information_sd = 2, prior_effect_null = NULL,
                              sample = 500, burnin = 200, adapt = 200, chains = 1, seed = 1, silent = TRUE))
  note <- function(..., hypothesis = ". > 0.1", conditional = NULL) {
    control <- Filter(Negate(is.null), list(hypothesis = hypothesis, conditional = conditional))
    means <- marginal_means(fit, parameter = "f", hypothesis_control = control)
    paste(gsub("\\s+", " ", capture.output(print(suppressWarnings(summary(means, ...))))), collapse = " ")
  }
  expect_match(note(), "compare '. > 0.1' with '. <= 0.1', where '.' is the marginal mean of the row.", fixed = TRUE)
  expect_match(note(BF01 = TRUE), "compare '. <= 0.1' with '. > 0.1'", fixed = TRUE)
  expect_match(note(output_measure = "COR"), "the marginal mean of the row on the log odds ratio scale.", fixed = TRUE)
  expect_match(note(transform = "EXP"), "the marginal mean of the row on the log odds ratio scale.", fixed = TRUE)
  expect_no_match(note(hypothesis = ". = 0"), "compare", fixed = TRUE)
  expect_match(note(hypothesis = ". = 0", transform = "EXP"), "on the log odds ratio scale.", fixed = TRUE)
  expect_match(note(hypothesis = ". = 0", conditional = FALSE), "do not condition on the inclusion of the term", fixed = TRUE)
  expect_error(marginal_means(fit, hypothesis_control = list(density_method = NA_character_)), class = "RoBMA_input_error")
  expect_no_error(marginal_means(fit, parameter = "f", hypothesis_control = list(density_method = "Normal")))
  # few draws of a region also give a warning if a density is precise
  means <- marginal_means(fit, parameter = "f", levels = "b", hypothesis_control = list(hypothesis = ". = 0.35 vs . < 0.1"))
  shown <- suppressWarnings(summary(means))
  expect_gt(shown$BF_error, 5)
  expect_match(paste(capture.output(print(shown)), collapse = " "), "high error")
  # a result of a former version
  old <- as.list.environment(marginal_means(fit), all.names = TRUE)
  old$test <- NULL
  old <- structure(list2env(old, parent = emptyenv()), class = class(marginal_means(fit)))
  lockEnvironment(old, bindings = TRUE)
  expect_error(summary(old), "Compute the marginal means again", class = "RoBMA_refit_required")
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
  expect_equal(as.data.frame(summary(marginal_means(fit, parameter = "x", bf = TRUE, hypothesis_control = list(hypothesis = ". = 0.3"))))$BF10, rep(exact, 3), tolerance = 1e-5)
})

test_that("the summary of marginal means has the test of hypothesis()", {
  d <- data.frame(y = c(.1, .3, -.1, .2, .3, .4, .2, .5), se = rep(c(.2, .25), 4), f = gl(2, 4, labels = c("a", "b c")))
  fit <- suppressWarnings(BMA(yi = y, sei = se, mods = ~ f, data = d, measure = "GEN", prior_unit_information_sd = 1,
                              sample = 1000, burnin = 200, adapt = 200, chains = 2, seed = 1, silent = TRUE))
  means <- function(...) marginal_means(fit, parameter = "f", ...)
  bf <- function(...) suppressWarnings(as.data.frame(summary(means(hypothesis_control = list(...)))))
  expected <- function(statement, ...) suppressWarnings(as.data.frame(hypothesis(means(), statement, ...)))
  same <- function(result, expected) {
    expect_equal(result$BF10, expected$BF10)
    expect_equal(result$BF_error, expected$BF_error)
  }
  same(suppressWarnings(as.data.frame(summary(means()))), expected(c("f[a] = 0", "f[b c] = 0")))
  same(bf(hypothesis = ". > 0.1"), expected(c("f[a] > 0.1", "f[b c] > 0.1")))
  same(bf(hypothesis = "-0.2 < . < 0.2"), expected(c("-0.2 < f[a] < 0.2", "-0.2 < f[b c] < 0.2")))
  same(bf(hypothesis = ". = 0 vs . > 0"), expected(c("f[a] = 0 vs f[a] > 0", "f[b c] = 0 vs f[b c] > 0")))
  same(bf(hypothesis = "2 * . - 0.5 < 0"), expected(c("2 * f[a] - 0.5 < 0", "2 * f[b c] - 0.5 < 0")))
  same(bf(hypothesis = "!(. < 0) & . < 0.5"), expected(c("!(f[a] < 0) & f[a] < 0.5", "!(f[b c] < 0) & f[b c] < 0.5")))
  same(bf(hypothesis = ". > 0", conditional = FALSE), expected(c("f[a] > 0", "f[b c] > 0"), conditional = FALSE))
  same(bf(density_method = "qCMDE", density_control = list(samples = 50)),
       expected(c("f[a] = 0", "f[b c] = 0"), density_control = list(samples = 50)))
  # a mean has no difference from itself
  difference <- suppressWarnings(summary(means(hypothesis_control = list(hypothesis = ". = f[a]"))))
  expect_equal(as.data.frame(difference)$BF10, c(NA, expected("f[b c] = f[a]")$BF10))
  expect_no_match(vapply(difference$warnings, `[[`, "", "text"), "not available")
  expect_match(difference$footnotes[[1L]]$text, "compare '. != f[a]' with '. = f[a]'", fixed = TRUE)

  # the method of the tests does not change the plots
  curve <- function(...) prepare_plot(means(...), "marginal_means", "f")$payload$curves
  expect_equal(curve(hypothesis_control = list(density_method = "qCMDE")), curve())

  invalid <- function(...) expect_error(means(...), class = "RoBMA_input_error")
  invalid(hypothesis_control = list(hypothesis = c(". = 0", ". = 1")))
  invalid(hypothesis_control = list(hypothesis = ". < 0 vs . = 0 vs . > 0"))
  invalid(hypothesis_control = list(hypothesis = "f[a] = 0.1"))
  invalid(hypothesis_control = list(logBF = TRUE))
  invalid(hypothesis_control = list(conditional = NA))
  invalid(hypothesis_control = ". = 0")
})

test_that("a Bayes factor that cannot be computed does not remove the estimates", {
  d <- data.frame(y = c(.1, .3, -.1, .2), se = .1)
  fit <- suppressWarnings(brma(yi = y, sei = se, data = d, measure = "GEN", prior_unit_information_sd = 1, sample = 500, burnin = 200, adapt = 200,
                               chains = 2, seed = 1, silent = TRUE))
  table <- suppressWarnings(summary(marginal_means(fit, bf = TRUE, hypothesis_control = list(hypothesis = ". = 15"))))
  expect_true(is.na(as.data.frame(table)$BF10))
  expect_equal(as.data.frame(table)$Mean, mean(.analysis(fit)$draws[, "mu_intercept"]))
  expect_match(table$warnings[[1L]]$text, "Bayes factor is not available")
})

test_that("one unavailable or infinite Bayes factor does not affect the other marginal means", {
  d <- data.frame(y = c(.5, .6, .55, .7, .65, .8, .75, .7), se = .08, f = gl(2, 4, labels = c("a", "b")), g = factor(rep(1:2, 4)))
  fit <- function(f, ...) {
    suppressWarnings(f(yi = y, sei = se, data = d, measure = "GEN", prior_unit_information_sd = 1, sample = 500, burnin = 200, adapt = 200,
                       chains = 1, seed = 1, convergence_checks = NULL, silent = TRUE, ...))
  }
  directed <- fit(brma, mods = ~ f)
  for (case in list(list(". > 0", Inf), list(". < 0", 0), list(". > 0 vs . < 0", Inf))) {
    means <- summary(marginal_means(directed, list(hypothesis = case[[1L]]), parameter = "f", bf = TRUE))
    expect_equal(as.data.frame(means)$BF10, rep(case[[2L]], 2))
    expect_output(print(means), "beyond what the draws can estimate", fixed = TRUE)
    expect_false(any(grepl("error%", capture.output(print(means)), fixed = TRUE)))
  }
  flat <- prior_jeffreys("location")
  # every mean has a flat prior
  means <- summary(marginal_means(fit(BMA, mods = ~ f, prior_effect = flat, prior_effect_null = NULL)))
  expect_true(all(is.na(as.data.frame(means)$BF10)))
  expect_true(all(is.finite(as.data.frame(means)$Mean)))
  expect_output(print(means), "The Bayes factor is not available.", fixed = TRUE)
  # only the means of one moderator have it
  means <- as.data.frame(suppressWarnings(summary(marginal_means(fit(BMA, mods = ~ f + g, prior_mods = list(g = NULL), prior_mods_null = list(g = flat))))))
  expect_true(all(is.na(means$BF10[startsWith(means$parameter, "g")])))
  expect_true(all(is.finite(means$BF10[startsWith(means$parameter, "f")])))
})
