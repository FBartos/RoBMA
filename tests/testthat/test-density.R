# Independent references for the conditional and importance-weighted ordinates.
.ordinate_fit <- function() {
  brma(yi = c(-.2,.1,.25,.35), sei = rep(.4, 4), measure = "GEN",
       prior_effect = prior("normal", list(0, .8)), prior_heterogeneity = prior("point", list(0)),
       chains = 2L, sample = 1000L, burnin = 200L, adapt = 500L, seed = 6L,
       silent = TRUE, convergence_checks = NULL)
}

test_that("a Gaussian posterior has exact row-normalized ordinates", {
  fit <- .ordinate_fit()
  variance <- 1 / (4 / .4^2 + 1 / .8^2)
  mean <- variance * sum(c(-.2,.1,.25,.35)) / .4^2
  posterior <- stats::dnorm(0, mean, sqrt(variance))
  expected <- stats::dnorm(0, 0, .8) / posterior
  set.seed(87L)
  before <- .Random.seed
  h <- hypothesis(fit, "mu = 0", include_densities = TRUE, include_method = TRUE)
  expect_identical(before, .Random.seed)
  expect_equal(h$BF10, expected, tolerance = 1e-5)
  compact <- hypothesis(fit, "mu > 0")
  expect_equal(compact[["BF"]], compact$BF10)
  expect_identical(names(as.data.frame(compact)),
                   c("component", "parameter", "warning", "Alternative", "Null", "BF10", "BF_error"))
  expect_true("logBF01" %in% names(as.data.frame(hypothesis(fit, "mu > 0", BF01 = TRUE, logBF = TRUE))))
  expect_equal(h$posterior_density, posterior, tolerance = 1e-5)
  expect_equal(bf_hypothesis(fit, "mu != 0 vs mu = 0")$BF10, expected, tolerance = 1e-5)
  expect_equal(BF_hypothesis(fit, "mu = 0", BF01 = TRUE)$BF01, 1 / expected, tolerance = 1e-5)
  d <- density_diagnostics(h)
  expect_s3_class(d, "RoBMA_density_diagnostics")
  expect_equal(d$evaluated_rows, 500L)
  expect_identical(d$density_method, "qCMDE")
  expect_identical(d$normalization_basis, "exact_gaussian")
  expect_true(d$bf_grade_met)
  expect_equal(d$ordinate, posterior, tolerance = 1e-5)
  expect_equal(d$normalization_relative_error, 0)
  expect_lt(h$BF_error, 1e-6)
  curve <- prepare_plot(fit, "posterior", "mu", density_method = "qCMDE")$payload$curves
  expect_lt(max(abs(curve$y - stats::dnorm(curve$x, mean, sqrt(variance)))), 1e-5)
  expect_error(hypothesis(fit, "mu = 0", density_control = list(samples = 10)),
               class = "bt_ordinate_error")
  expect_error(density_diagnostics(hypothesis(fit, "mu = 0", density_method = "KDE")),
               class = "RoBMA_density_diagnostics_unavailable")
  expect_warning(sparse <- hypothesis(fit, "mu = 0", density_control = list(samples = 50L)),
                           class = "RoBMA_density_ordinate_warning")
  expect_true(is.finite(sparse$BF10))
})

test_that("importance weighting evaluates the fitted proposal and preserves its mass diagnostic", {
  fit <- .ordinate_fit()
  variance <- 1 / (4 / .4^2 + 1 / .8^2)
  mu <- variance * sum(c(-.2,.1,.25,.35)) / .4^2
  sd <- sqrt(variance)
  x <- as.numeric(as_draws_matrix(fit)[, "mu"])
  weight <- stats::dnorm(x, mean(x), stats::sd(x))
  ratio <- mean(weight / stats::dnorm(x, mu, sd))
  result <- hypothesis(fit, "mu = 0", density_method = "IWMDE", density_control = list(samples = Inf))
  d <- density_diagnostics(result)
  expect_equal(d$ordinate, stats::dnorm(0, mu, sd) * ratio, tolerance = 1e-5)
  expect_equal(d$normalization_relative_error, abs(ratio - 1), tolerance = 1e-5)
  expect_true(d$all_rows_used)
  expect_true(is.finite(result$BF_error))
})

test_that("half-bounded heterogeneity has the correct one-sided density at zero", {
  y <- c(-.1,.2,.3,.1)
  fit <- brma(yi = y, sei = rep(.3,4), measure = "GEN",
              prior_effect = prior("point", list(0)),
              prior_heterogeneity = prior("normal", list(0, .5), list(0, Inf)),
              chains = 2L, sample = 500L, burnin = 150L, adapt = 500L,
              seed = 49L, silent = TRUE, convergence_checks = NULL)
  density <- function(sd) vapply(sd, function(s) {
    prod(stats::dnorm(y, 0, sqrt(.3^2 + s^2))) * 2 * stats::dnorm(s, 0, .5)
  }, numeric(1L))
  expected <- density(0) / stats::integrate(density, 0, Inf, rel.tol = 1e-10)$value
  h <- hypothesis(fit, "tau = 0", density_control = list(normalization_points = 512))
  expect_equal(density_diagnostics(h)$ordinate, expected, tolerance = 1e-5)
  expect_equal(h$BF10, 2 * stats::dnorm(0, 0, .5) / expected, tolerance = 1e-5)
})

test_that("the method recorded by marginal means and the public contrast agree", {
  data <- data.frame(y = c(.11,.12,-.14,.28,-.04,.23), se = .2,
                     f = factor(rep(c("a","b"), 3)))
  fit <- brma(yi = y, sei = se, data = data, measure = "SMD", mods = ~f,
              set_contrast_factor_predictors = "meandif",
              prior_heterogeneity = prior("point", list(0)), seed = 26L, chains = 2L,
              sample = 500L, adapt = 500L, burnin = 200L, silent = TRUE, convergence_checks = NULL)
  m <- marginal_means(fit, density_method = "qCMDE", bf = FALSE)
  h <- hypothesis(m, "f[a] = f[b]")
  expect_equal(h$BF10, hypothesis(fit, "f[a] = f[b]")$BF10, tolerance = 1e-5)
  expect_equal(h$BF10, hypothesis(fit, "2 * f[a] = 2 * f[b]")$BF10, tolerance = 1e-5)
  expect_identical(density_diagnostics(h)$density_method, "qCMDE")
  expect_true(any(hypothesis_quantities(fit)$bracket))
  expect_error(hypothesis(fit, "system('bogus') = 1"), class = "RoBMA_input_error")
  x <- as.numeric(as_draws_matrix(fit)[, "mu_intercept"])
  actual <- hypothesis(fit, "-.1 <= mu <= .1", include_probabilities = TRUE)
  expect_equal(actual$posterior_prob_alt, mean(abs(x) <= .1))
  expect_equal(actual$prior_prob_alt, diff(stats::pnorm(c(-.1,.1), 0, sqrt(2)/2)))
})


test_that("a non-diagonal known covariance enters the full conditional", {
  y <- c(.17, -.08, .21, .03)
  V <- .05 * diag(4) + .018
  fit <- brma.mv(yi = y, V = V, measure = "SMD", prior_effect = prior("normal", list(0, .6)),
                 seed = 43L, chains = 2L, sample = 300L, burnin = 150L, adapt = 500L,
                 silent = TRUE, convergence_checks = NULL)
  variance <- 1 / (sum(solve(V)) + 1 / .6^2)
  mean <- variance * sum(solve(V, y))
  h <- hypothesis(fit, "mu = 0", include_densities = TRUE)
  expect_equal(h$posterior_density, stats::dnorm(0, mean, sqrt(variance)), tolerance = 1e-5)
  expect_identical(density_diagnostics(h)$normalization_basis, "exact_gaussian")
})

test_that("selection and exempt studies use the appropriate likelihood for every candidate", {
  y <- c(.2, -.15, .12, .32, .03, -.01)
  se <- c(.18, .2, .15, .16, .12, .2)
  exempt <- c(FALSE, TRUE, FALSE, FALSE, TRUE, FALSE)
  fit <- bselmodel(yi = y, sei = se, bias_exempt = exempt, measure = "SMD",
                   prior_effect = prior("normal", list(0, .6)), prior_heterogeneity = prior("point", list(0)),
                   prior_bias = prior_weightfunction("one-sided", .025, wf_fixed(c(1, .4))),
                   effect_direction = "positive", chains = 2L, sample = 500L, seed = 13L,
                   adapt = 1000L, burnin = 200L, silent = TRUE, convergence_checks = NULL)
  kernel <- function(value) vapply(value, function(mu) {
    p <- stats::pnorm(stats::qnorm(.975) * se, mu, se, lower.tail = FALSE)
    prod(stats::dnorm(y, mu, se)) * stats::dnorm(mu, 0, .6) / prod((.4 + .6 * p)[!exempt])
  }, numeric(1L))
  expected <- kernel(0) / stats::integrate(kernel, -Inf, Inf, rel.tol = 1e-10)$value
  h <- hypothesis(fit, "mu = 0", density_control = list(normalization_points = 512))
  expect_equal(density_diagnostics(h)$ordinate, expected, tolerance = 1e-5)
})

test_that("count models integrate the actual retained arm likelihood", {
  x <- c(2, 4, 3, 5)
  y <- c(3, 3, 4, 3)
  for (measure in c("OR", "IRR")) {
    if (measure == "OR") {
      inputs <- list(ai = x, bi = 12 - x, ci = y, di = 12 - y, prior_baserate = prior("point", list(.3)))
      arm <- function(events, shift) prod(stats::dbinom(events, 12, stats::plogis(stats::qlogis(.3) + shift)))
    } else {
      inputs <- list(x1i = x, t1i = rep(12, 4), x2i = y, t2i = rep(12, 4), prior_lograte = prior("point", list(log(.3))))
      arm <- function(events, shift) prod(stats::dpois(events, 12 * .3 * exp(shift)))
    }
    fit <- do.call(brma.glmm, c(inputs, list(measure = measure,
      prior_effect = prior("normal", list(0, .8)), prior_heterogeneity = prior("point", list(0)),
      chains = 2L, sample = 250L, adapt = 1000L, burnin = 250L, seed = 43L,
      silent = TRUE, convergence_checks = NULL)))
    kernel <- function(value) vapply(value, function(mu) {
      arm(x, mu / 2) * arm(y, -mu / 2) * stats::dnorm(mu, 0, .8)
    }, numeric(1L))
    expected <- kernel(0) / stats::integrate(kernel, -Inf, Inf, rel.tol = 1e-9, abs.tol = 1e-15)$value
    h <- hypothesis(fit, "mu = 0", density_control = list(normalization_points = 512))
    expect_equal(density_diagnostics(h)$ordinate, expected, tolerance = 1e-5)
    expect_error(hypothesis(fit, "mu = 0", density_method = "IWMDE"), class = "RoBMA_density_method_glmm")
  }
})


test_that("multiway evidence compares each component to the equally weighted others", {
  fit <- .ordinate_fit()
  parts <- c("mu < 0", "mu = 0", "mu > 0")
  individual <- vapply(parts, function(part) {
    hypothesis(fit, paste(part, "vs unconstrained"))$BF10
  }, numeric(1L), USE.NAMES = FALSE)
  result <- hypothesis(fit, paste(parts, collapse = " vs "), include_pairwise = TRUE)
  reference <- vapply(seq_along(individual), function(i) {
    individual[i] / mean(individual[-i])
  }, numeric(1L))
  expect_equal(result$BF10, reference, tolerance = 1e-5)
  expect_identical(result$Alternative, parts)
  expect_identical(result$Null, rep("others", 3))
  pair <- attr(result, "pairwise")
  frame <- as.data.frame(result)
  expect_equal(frame$component, rep(c("hypothesis", "hypothesis/pairwise"), each = 3))
  expect_equal(frame$BF10, c(result$BF10, pair$BF10))
  expect_equal(pair$BF10, individual[c(1,1,2)] / individual[c(2,3,3)], tolerance = 1e-5)
  expect_equal(hypothesis(fit, "mu > 0 vs mu = 0")$BF10, 1 / pair$BF10[3L])
  expect_error(hypothesis(fit, "mu < 1 vs mu = 0 vs mu > 0"), "overlap",
               class = "BayesTools_hypothesis_statement")
})

test_that("a nonrepresentable posterior ordinate leaves a usable diagnostic", {
  fit <- .ordinate_fit()
  failed <- tryCatch(hypothesis(fit, "mu = 10"), RoBMA_density_ordinate_error = identity)
  expect_s3_class(failed, "RoBMA_density_ordinate_error")
  d <- density_diagnostics(failed)
  expect_identical(d$status, "unavailable")
  expect_identical(d$numerical_status, "underflow")
  expect_true(is.finite(d$log_ordinate))
})

test_that("a no-intercept treatment reference stays a structural zero", {
  d <- data.frame(y = c(.30, -.25, .25, .10, .40, .15, -.10, -.15, .20, .10),
                  se = .3, group = factor(rep(c("a", "b"), 5)))
  fit <- BMA(yi = y, sei = se, data = d, mods = ~0 + group, measure = "SMD",
             set_contrast_factor_predictors = "treatment", chains = 2L,
             sample = 300L, burnin = 200L, adapt = 1000L, seed = 43L,
             silent = TRUE, convergence_checks = NULL)
  marginal <- marginal_means(fit)
  out <- summary(marginal)
  expect_equal(out$Mean[1L], 0)
  expect_equal(out$SD[1L], 0)
  expect_true(is.na(out$BF10[1L]))
  expect_true(is.finite(out$BF10[2L]))
  expect_equal(hypothesis(marginal, "group[a] = group[b]")$BF10, out$BF10[2L], tolerance = 1e-5)
  expect_error(hypothesis(fit, "group[b] = 0", conditional = FALSE),
               class = "BayesTools_point_mass_at_null")
})

test_that("the declared two-axis correlation and its short alias identify the same direction", {
  d <- expand.grid(group = factor(c("a", "b")), study = factor(1:5))
  d$y <- c(.3, -.25, .25, .1, .4, .15, -.1, -.15, .2, .1)
  fit <- brma.mv(yi = y, V = diag(.09, 10), data = d, mods = ~0 + group,
                 random = ~us(1 + group | study), measure = "SMD",
                 prior_heterogeneity = prior_random(study = random_block(contrasts = c(group = "treatment"))),
                 set_contrast_factor_predictors = "independent", chains = 2L,
                 sample = 300L, burnin = 200L, adapt = 1000L, seed = 43L,
                 silent = TRUE, convergence_checks = NULL)
  p <- mean(as_draws_matrix(fit)[, "rho(intercept,group[b])"] > 0)
  actual <- hypothesis(fit, "rho > 0", include_probabilities = TRUE)
  expect_equal(actual$prior_prob_alt, .5)
  expect_equal(actual$BF10, p / (1 - p), tolerance = 1e-5)
  expect_equal(hypothesis(fit, "rho(intercept,group[b]) > 0")$BF10, actual$BF10)
})

test_that("a display conversion transforms each draw and uses the density Jacobian", {
  d <- data.frame(y = c(.11, .12, -.14, .28, -.04, .23), se = .2,
                  f = factor(rep(c("a", "b"), 3)))
  fit <- brma(yi = y, sei = se, data = d, measure = "SMD", mods = ~f,
              set_contrast_factor_predictors = "meandif",
              prior_heterogeneity = prior("point", list(0)), seed = 26L, chains = 2L,
              sample = 500L, adapt = 500L, burnin = 200L, silent = TRUE, convergence_checks = NULL)
  raw <- marginal_means(fit, parameter = "f", bf = TRUE)
  mapped <- marginal_means(fit, parameter = "f", bf = TRUE, output_measure = "OR", transform = "EXP")
  reference <- exp(marginal_grid(fit, "f")$draws * pi / sqrt(3))
  expect_equal(summary(mapped)$Mean, unname(colMeans(reference)), tolerance = 1e-5)
  expect_equal(summary(mapped)$BF10, summary(raw)$BF10)
  expect_equal(hypothesis(mapped, "f[a] = .2")$BF10, hypothesis(raw, "f[a] = .2")$BF10)
  before <- prepare_plot(raw, "marginal_means", "f", prior = TRUE)$payload
  after <- prepare_plot(mapped, "marginal_means", "f", prior = TRUE)$payload
  check <- function(new, old) {
    x <- exp(old$x * pi / sqrt(3))
    expect_equal(new$x, x, tolerance = 1e-5)
    expect_equal(new$y, old$y / (x * pi / sqrt(3)), tolerance = 1e-5)
  }
  check(after$curves, before$curves)
  check(after$prior$curves, before$prior$curves)
})

test_that("a replacement ordered total keeps the shared allocation in each interaction", {
  d <- data.frame(g = ordered(rep(c("low", "mid", "high"), 4L), levels = c("low", "mid", "high")),
                  x = rep(c(-1, 1), 6L), y = rep(c(.1, .2, .3), 4L), se = .2)
  law <- BayesTools::prior_ordered(prior("normal", list(0, .25)),
                                  allocation = list(alpha = c(2, 1)), id = "shared")
  fit <- brma(yi = y, sei = se, mods = ~g * x, data = d, measure = "SMD",
              set_contrast_factor_predictors = "cumulative", standardize_continuous_predictors = FALSE,
              prior_mods = list(g = law, "g:x" = law, x = BayesTools::prior_regularized("ridge", .5)),
              prior_heterogeneity = prior("point", list(0)), seed = 124L, chains = 2L,
              sample = 1000L, adapt = 1500L, burnin = 250L, silent = TRUE, convergence_checks = NULL)
  z <- fit$analysis$draws
  g <- outer(z[, "ordered_share_1[1]"], d$g == "mid") + rep(1, nrow(z)) %o% (d$g == "high")
  x <- rep(1, nrow(z)) %o% d$x
  design <- list(g, x, g * x)
  ids <- c("ordered_total[1]", "mu_x", "ordered_total[3]")
  hypotheses <- c("g[high] = 0", "x = 0", "g:x[high] = 0")
  expected_sd <- c(.25, .5, .25)
  for (j in seq_along(ids)) {
    offset <- z[, "mu_intercept"]
    for (k in setdiff(seq_along(ids), j)) offset <- offset + design[[k]] * z[, ids[k]]
    residual <- -sweep(offset, 2L, d$y, "-")
    variance <- 1 / (1 / expected_sd[j]^2 + rowSums(design[[j]]^2) / .2^2)
    mu <- variance * rowSums(design[[j]] * residual) / .2^2
    reference <- mean(stats::dnorm(0, mu, sqrt(variance)))
    h <- hypothesis(fit, hypotheses[j], density_control = list(samples = Inf), include_densities = TRUE)
    expect_equal(h$prior_density, stats::dnorm(0, sd = expected_sd[j]), tolerance = 1e-5)
    expect_equal(h$posterior_density, reference, tolerance = 1e-5)
  }
  expect_error(hypothesis(fit, "g[mid] = 0"), "random allocation",
               class = "BayesTools_linear_target_unavailable")
})

test_that("a rank-one sampling shock leaves normalized Gaussian conditionals", {
  d <- data.frame(y = c(.13, -.09, .27, .03), analysis = factor(1:4))
  u <- rep(.2, 4L)
  K <- diag(c(.6, 2, 1, .9))
  dimnames(K) <- list(levels(d$analysis), levels(d$analysis))
  fit <- brma.mv(yi = y, V = tcrossprod(u), random = ~1 | analysis, R = list(analysis = K),
                 Rscale = "none", data = d, measure = "SMD", prior_effect = prior("normal", list(0, .8)),
                 seed = 49L, chains = 2L, sample = 500L, burnin = 200L, adapt = 1000L,
                 silent = TRUE, convergence_checks = NULL)
  density <- vapply(fit$analysis$draws[, "tau"], function(tau) {
    precision <- solve(tcrossprod(u) + tau^2 * K)
    variance <- 1 / (sum(precision) + 1 / .8^2)
    stats::dnorm(0, variance * sum(precision %*% d$y), sqrt(variance))
  }, numeric(1L))
  h <- hypothesis(fit, "mu = 0", density_control = list(samples = Inf), include_densities = TRUE)
  expect_equal(h$posterior_density, mean(density), tolerance = 1e-5)
  expect_identical(density_diagnostics(h)$normalization_basis, "exact_gaussian")
})

test_that("the inclusion event follows the simplified expression and excludes fixed offsets", {
  d <- data.frame(y = c(.21, -.19, .25, .06, -.12, .15, .08, -.06, .22),
                  se = .25, g = ordered(rep(letters[1:3], 3)), x = 1:9,
                  z = c(0, 1, 2, 2, 1, 0, 1, 2, 0), id = rep(1:3, each = 3))
  options <- list(yi = d$y, data = d, measure = "SMD", chains = 1L, sample = 300L,
                  burnin = 100L, adapt = 500L, silent = TRUE, seed = 35L, convergence_checks = NULL)
  fit <- do.call(BMA, c(options, list(sei = d$se, mods = ~x * z)))
  h <- hypothesis(fit, c("x > 0", "x + z - z > 0", "z + 2*x > z"),
                  include_probabilities = TRUE)
  z <- fit$analysis$draws
  slope <- z[, "mu_x"] / stats::sd(d$x) -
    mean(d$z) * z[, "mu_x__xXx__z"] / (stats::sd(d$x) * stats::sd(d$z))
  p <- mean(slope[fit$analysis$events[, "x"]] > 0)
  expect_equal(h$posterior_prob_alt, rep(p, 3))
  decimal <- hypothesis(fit, "x + 0.1*z + 0.2*z - 0.3*z > 0", include_probabilities = TRUE)
  expect_equal(decimal$posterior_prob_alt, p)
  expect_equal(.add_coordinates(c(x = 0), c(x = 1e-18)), c(x = 1e-18), tolerance = 0)
  expect_equal(h$BF, rep(p / (1 - p), 3))
  inverse <- hypothesis(fit, "x > 0", BF01 = TRUE, logBF = TRUE)
  expect_equal(inverse$BF, -log(h$BF10[1]))
  expect_equal(attr(inverse, "raw_BF"), h$BF10[1])

  fixed <- do.call(BMA, c(options, list(sei = d$se, mods = ~g,
                         prior_effect = prior("point", list(0)), prior_effect_null = NULL)))
  marginal <- marginal_means(fixed, bf = FALSE)
  result <- summary(marginal, type = "conditional")
  default <- summary(marginal_means(fixed, type = "conditional"))
  expect_true(is.na(default$BF10[default$parameter == "intercept"]))
  on <- fixed$analysis$events[, "g"]
  expect_equal(result$Mean[result$parameter == "g[a]"], mean(as.matrix(predict(fixed))[on, 1]))
  expect_true(is.finite(hypothesis(marginal, "g[a] = 0", density_method = "KDE")$BF10))

  mv <- do.call(BMA.mv, c(options, list(V = diag(d$se^2), random = ~cs(g | id),
                         prior_heterogeneity = prior("point", list(.3)))))
  valid <- mv$analysis$events[, "tau"]
  h <- hypothesis(mv, c("rho > 0", "0 < rho"), include_probabilities = TRUE)
  expect_true(any(valid) && any(!valid))
  expect_equal(h$posterior_prob_alt, rep(mean(mv$analysis$draws[valid, "correlation"] > 0), 2))
  expect_equal(h$BF10[1L], h$BF10[2L])
})

test_that("a centered random slope does not expose a fitted correlation on original units", {
  d <- data.frame(y = c(.21, -.19, .25, .06, -.12, .15, .08, -.06, .22),
                  x = 1:9, id = rep(1:3, each = 3))
  fit <- brma.mv(yi = y, V = diag(.25^2, 9L), data = d, random = ~us(1 + x | id),
                 measure = "SMD", chains = 1L, sample = 300L, burnin = 100L, adapt = 500L,
                 silent = TRUE, seed = 35L, convergence_checks = NULL)
  expect_error(hypothesis(fit, "rho > 0"), "standardized_coefficients",
               class = "RoBMA_density_method_unavailable")
  z <- hypothesis(fit, "rho > 0", standardized_coefficients = TRUE, include_probabilities = TRUE)
  expect_equal(z$posterior_prob_alt, mean(fit$analysis$draws[, "correlation"] > 0))
})

test_that("a transformed correlation retains its prior tails and density Jacobian", {
  d <- data.frame(y = c(.21, -.19, .25, .06, -.12, .15), id = rep(1:2, each = 3),
                  visit = ordered(rep(1:3, 2)))
  lag <- abs(outer(as.numeric(d$visit), as.numeric(d$visit), "-"))
  together <- outer(d$id, d$id, "==")
  V <- diag(.25^2, 6L)
  likelihood <- function(rho) {
    M <- V + .3^2 * together * rho^lag
    exp(-.5 * sum((d$y - .1) * solve(M, d$y - .1))) / sqrt(det(M))
  }
  for (link in c("fisher_z", "logit")) {
    law <- random_covariance(cor = prior("normal", list(0, .5)), cor_scale = link)
    fit <- brma.mv(yi = y, V = V, data = d, random = ~ar1(visit | id), measure = "SMD",
                   prior_effect = prior("point", list(.1)),
                   prior_heterogeneity = prior_random(sd = prior("point", list(.3)), covariance = law),
                   chains = 1L, sample = 300L, burnin = 100L, adapt = 500L,
                   silent = TRUE, seed = 35L, convergence_checks = NULL)
    scale <- if (link == "logit") .5 else 1
    point <- atanh(.2) / scale
    prior_density <- stats::dnorm(point, 0, .5) / (scale * (1 - .2^2))
    kernel <- function(z) stats::dnorm(z, 0, .5) * vapply(tanh(scale * z), likelihood, numeric(1L))
    normalizer <- stats::integrate(kernel, -Inf, Inf, rel.tol = 1e-8)$value
    h <- hypothesis(fit, "rho > .2", include_probabilities = TRUE)
    expect_equal(h$prior_prob_alt, stats::pnorm(point, 0, .5, lower.tail = FALSE), tolerance = 1e-5)
    expect_warning(h <- hypothesis(fit, "rho = .2", include_densities = TRUE,
                                    density_control = list(samples = 20L, normalization_points = 128L)),
                   class = "RoBMA_density_ordinate_warning")
    expect_equal(h$prior_density, prior_density, tolerance = 1e-5)
    expect_equal(h$posterior_density, prior_density * likelihood(.2) / normalizer, tolerance = 1e-5)
  }
})
