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
  expect_equal(h$BF, expected, tolerance = 1e-5)
  compact <- hypothesis(fit, "mu > 0")
  expect_equal(compact[["BF"]], as.data.frame(compact)$BF10)
  expect_identical(names(as.data.frame(compact)),
                   c("component", "parameter", "warning", "Alternative", "Null", "BF10", "BF_error"))
  expect_true("logBF01" %in% names(as.data.frame(hypothesis(fit, "mu > 0", BF01 = TRUE, logBF = TRUE))))
  expect_equal(h$posterior_density, posterior, tolerance = 1e-5)
  expect_equal(bf_hypothesis(fit, "mu != 0 vs mu = 0")$BF, expected, tolerance = 1e-5)
  expect_equal(BF_hypothesis(fit, "mu = 0", BF01 = TRUE)$BF, 1 / expected, tolerance = 1e-5)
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
  expect_true(is.finite(sparse$BF))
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
  expect_equal(h$BF, 2 * stats::dnorm(0, 0, .5) / expected, tolerance = 1e-5)
})

test_that("the method recorded by marginal means and the public contrast agree", {
  data <- data.frame(y = c(.11,.12,-.14,.28,-.04,.23), se = .2,
                     f = factor(rep(c("a","b"), 3)))
  fit <- brma(yi = y, sei = se, data = data, measure = "SMD", mods = ~f,
              set_contrast_factor_predictors = "meandif",
              prior_heterogeneity = prior("point", list(0)), seed = 26L, chains = 2L,
              sample = 500L, adapt = 500L, burnin = 200L, silent = TRUE, convergence_checks = NULL)
  m <- marginal_means(fit, bf = FALSE)
  h <- hypothesis(m, "f[a] = f[b]")
  expect_equal(h$BF, hypothesis(fit, "f[a] = f[b]")$BF, tolerance = 1e-5)
  expect_equal(h$BF, hypothesis(fit, "2 * f[a] = 2 * f[b]")$BF, tolerance = 1e-5)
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
    hypothesis(fit, paste(part, "vs unconstrained"))$BF
  }, numeric(1L), USE.NAMES = FALSE)
  result <- hypothesis(fit, paste(parts, collapse = " vs "), include_pairwise = TRUE)
  reference <- vapply(seq_along(individual), function(i) {
    individual[i] / mean(individual[-i])
  }, numeric(1L))
  expect_equal(result$BF, reference, tolerance = 1e-5)
  expect_identical(result$Alternative, parts)
  expect_identical(result$Null, rep("others", 3))
  pair <- result$pairwise
  frame <- as.data.frame(result)
  expect_equal(frame$component, rep(c("hypothesis", "hypothesis/pairwise"), each = 3))
  expect_equal(frame$BF10, c(result$BF, pair$BF))
  expect_equal(pair$BF, individual[c(1,1,2)] / individual[c(2,3,3)], tolerance = 1e-5)
  expect_equal(hypothesis(fit, "mu > 0 vs mu = 0")$BF, 1 / pair$BF[3L])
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
  expect_equal(hypothesis(marginal, "group[a] = group[b]")$BF, out$BF10[2L], tolerance = 1e-5)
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
  expect_equal(actual$BF, p / (1 - p), tolerance = 1e-5)
  expect_equal(hypothesis(fit, "rho(intercept,group[b]) > 0")$BF, actual$BF)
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
  expect_equal(hypothesis(mapped, "f[a] = .2")$BF, hypothesis(raw, "f[a] = .2")$BF)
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
  hypotheses <- c("g[high] = 0", "x = 0", "g[high]:x = 0")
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
  h_mid <- hypothesis(fit, "g[mid] = 0", density_control = list(samples = Inf), include_densities = TRUE)
  expect_equal(h_mid$prior_density, 2 * stats::dnorm(0, sd = .25), tolerance = 1e-6)
  expect_true(is.finite(h_mid$posterior_density) && h_mid$posterior_density > 0)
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
  expect_equal(inverse$BF, -log(h$BF[1]))
  expect_equal(inverse$metadata$raw_BF, h$BF[1])

  fixed <- do.call(BMA, c(options, list(sei = d$se, mods = ~g,
                         prior_effect = prior("point", list(0)), prior_effect_null = NULL)))
  marginal <- marginal_means(fixed, bf = FALSE)
  result <- summary(marginal, type = "conditional")
  default <- summary(marginal_means(fixed, type = "conditional"))
  expect_true(is.na(default$BF10[default$parameter == "intercept"]))
  on <- fixed$analysis$events[, "g"]
  expect_equal(result$Mean[result$parameter == "g[a]"], mean(as.matrix(predict(fixed))[on, 1]))
  expect_true(is.finite(hypothesis(marginal, "g[a] = 0", density_method = "KDE")$BF))

  mv <- do.call(BMA.mv, c(options, list(V = diag(d$se^2), random = ~cs(g | id),
                         prior_heterogeneity = prior("point", list(.3)))))
  valid <- mv$analysis$events[, "tau"]
  h <- hypothesis(mv, c("rho > 0", "0 < rho"), include_probabilities = TRUE)
  expect_true(any(valid) && any(!valid))
  expect_equal(h$posterior_prob_alt, rep(mean(mv$analysis$draws[valid, "correlation"] > 0), 2))
  expect_equal(h$BF[1L], h$BF[2L])
})

test_that("a centered random slope uses a change of variables for the original correlation", {
  d <- data.frame(y = c(.21, -.19, .25, .06, -.12, .15, .08, -.06, .22),
                  x = 1:9, id = rep(1:3, each = 3))
  fit <- brma.mv(yi = y, V = diag(.25^2, 9L), data = d, random = ~us(1 + x | id),
                 measure = "SMD", chains = 1L, sample = 300L, burnin = 100L, adapt = 500L,
                 silent = TRUE, seed = 35L, convergence_checks = NULL)
  # Independently integrate in the opposite order. For fixed intercept
  # share u, zero occurs at fitted rho k * sqrt((1-u)/u). The inverse
  # derivative there is sqrt(1 - rho^2).
  k <- mean(d$x) / stats::sd(d$x)
  boundary <- function(u) k * sqrt((1 - u) / u)
  lo <- k^2 / (1 + k^2)
  probability <- stats::integrate(function(u) (1 - boundary(u)) / 2, lo, 1, rel.tol = 1e-9)$value
  density <- stats::integrate(function(u) sqrt(1 - boundary(u)^2) / 2, lo, 1, rel.tol = 1e-9)$value
  raw <- hypothesis(fit, "rho > 0", include_probabilities = TRUE)
  expect_equal(raw$prior_prob_alt, probability, tolerance = 1e-5)
  expect_equal(raw$posterior_prob_alt, mean(as_draws_matrix(fit)[, "rho(intercept,x)"] > 0))
  expect_warning(q <- hypothesis(fit, "rho(intercept,x) = 0", include_densities = TRUE,
                                 density_control = list(samples = 20L)),
                 class = "RoBMA_density_ordinate_warning")
  expect_equal(q$prior_density, density, tolerance = 1e-5)
  expect_true(is.finite(q$BF))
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

test_that("a reported allocation follows its block orientation, atoms and the variance Jacobian", {
  d <- data.frame(y = c(.21, -.19, .25, .06, -.12, .15), group = rep(1:2, each = 3), obs = 1:6)
  fit <- BMA.mv(yi = y, V = diag(.25^2, 6L), data = d, random = list(group = ~1 | group, obs = ~1 | obs),
                measure = "SMD", chains = 2L, sample = 500L, burnin = 150L, adapt = 1000L,
                seed = 35L, silent = TRUE, convergence_checks = NULL)
  z <- as_draws_matrix(fit, include_auxiliary = TRUE)
  h <- hypothesis(fit, c("tau2_prop(group) > .3", "tau_total > .1"),
                  conditional = FALSE, include_probabilities = TRUE)
  expect_equal(h$posterior_prob_alt[1], mean(z[, "tau2_prop(group)"] > .3, na.rm = TRUE))
  expect_equal(h$posterior_prob_alt[2], mean(z[, "tau_total"] > .1))
  expect_equal(h$prior_prob_alt[1], (1 + .7) / 3)
  expect_error(hypothesis(fit, "tau2_prop(group) = 0", conditional = FALSE),
               class = "BayesTools_point_mass_at_null")
  h <- hypothesis(fit, c("tau(group) = .1", "tau2(group) = .01"),
                  conditional = FALSE, include_densities = TRUE, density_method = "KDE")
  expect_equal(h$BF[1], h$BF[2], tolerance = 1e-5)
  sd <- fit$analysis$priors$tau$parameters$sd
  exact <- stats::integrate(function(u) stats::dnorm(.1 / sqrt(u), 0, sd) / sqrt(u),
                            0, 1, rel.tol = 1e-9)$value
  expect_equal(h$prior_density, c(exact, exact / .2), tolerance = 1e-5)
  expect_equal(h$posterior_density[2], h$posterior_density[1] / .2, tolerance = 1e-5)
  h <- hypothesis(fit, c("tau2_prop(group) = 0", "tau2_prop(obs) = 1"), density_method = "KDE")
  expect_equal(h$BF[1], h$BF[2], tolerance = 1e-5)
})

test_that("the scalar allocation likelihood includes both variance kernels", {
  d <- data.frame(y = c(.21, -.19, .25, .06), group = rep(1:2, each = 2), obs = 1:4)
  V <- diag(.25^2, 4L)
  fit <- brma.mv(yi = y, V = V, data = d, random = list(group = ~1 | group, obs = ~1 | obs),
                 measure = "SMD", prior_heterogeneity = prior("point", list(.3)),
                 prior_effect = prior("point", list(.1)), chains = 2L, sample = 250L,
                 burnin = 150L, adapt = 1000L, seed = 35L, silent = TRUE, convergence_checks = NULL)
  K <- outer(d$group, d$group, "==")
  kernel <- function(u) vapply(u, function(p) {
    M <- V + .3^2 * (p * K + (1 - p) * diag(4))
    exp(-.5 * sum((d$y - .1) * solve(M, d$y - .1))) / sqrt(det(M))
  }, numeric(1L))
  expected <- kernel(0) / stats::integrate(kernel, 0, 1, rel.tol = 1e-9)$value
  expect_warning(h <- hypothesis(fit, "tau2_prop(group) = 0", include_densities = TRUE,
                                 density_control = list(samples = 20L)),
                 class = "RoBMA_density_ordinate_warning")
  expect_equal(h$posterior_density, expected, tolerance = 1e-5)
  expect_equal(h$BF, 1 / expected, tolerance = 1e-5)
})

test_that("the multivariate t contrast retains the shared scale and multiplier", {
  d <- data.frame(y = 1:12 / 20, se = .25, g = factor(rep(letters[1:3], 4)))
  fit <- brma(yi = y, sei = se, data = d, measure = "SMD", mods = ~g,
              prior_mods = prior_factor("mt", list(0, .3, 4), contrast = "meandif"), rescale_priors = 2,
              chains = 2L, sample = 300L, burnin = 100L, adapt = 1500L, silent = TRUE,
              seed = 12L, convergence_checks = NULL)
  h <- hypothesis(fit, "g[a] = g[c]", include_densities = TRUE)
  prior_sd <- sqrt(3) * .6
  expect_equal(h$prior_density, stats::dt(0, 4) / prior_sd, tolerance = 1e-5)
  expect_identical(density_diagnostics(h)$normalization_basis, "exact_gaussian")
})

test_that("a formula multiplier enters marginal predictions once and stays paired by draw", {
  d <- data.frame(y = 1:12 / 20, se = .25, x = 1:12)
  for (v in list("tau", 3)) {
    slope <- prior("point", list(2))
    attr(slope, "multiply_by") <- v
    fit <- brma(yi = y, sei = se, data = d, measure = "SMD", mods = ~x,
                prior_effect = prior("point", list(5)), prior_mods = list(x = slope),
                chains = 2L, sample = 300L, burnin = 100L, adapt = 1500L,
                silent = TRUE, seed = 12L, convergence_checks = NULL)
    multiplier <- if (is.character(v)) fit$analysis$draws[, "tau"] else v
    grid <- marginal_grid(fit, "x")
    expect_equal(unname(grid$draws[, 1]), rep_len(5 - 2 * multiplier, nrow(grid$draws)))
    expect_equal(unname(grid$draws[, 3]), rep_len(5 + 2 * multiplier, nrow(grid$draws)))
    mean_raw <- 5 - 2 * mean(d$x) / stats::sd(d$x) * mean(multiplier)
    estimates <- summary(fit, include_mcmc_diagnostics = FALSE)$estimates_mods
    expect_equal(unname(estimates["intercept", "Mean"]), mean_raw, tolerance = 1e-5)
  }
})

test_that("a centered scale intercept carries both its shift and log Jacobian", {
  d <- data.frame(y = 1:12 / 20, se = .25, x = 1:12)
  fit <- brma(yi = y, sei = se, data = d, measure = "SMD", scale = ~x,
              prior_heterogeneity = prior("normal", list(0, .35), list(0, Inf)),
              prior_scale = prior("normal", list(0, .5)),
              chains = 2L, sample = 300L, burnin = 100L, adapt = 1500L,
              silent = TRUE, seed = 12L, convergence_checks = NULL)
  natural <- "exp(intercept) = .1"
  logarithm <- "log_tau_intercept = -2.302585092994046"
  h <- hypothesis(fit, c(natural, logarithm), include_densities = TRUE, density_method = "KDE")
  k <- mean(d$x) / stats::sd(d$x)
  expected <- stats::integrate(function(z) {
    u <- exp(k * z)
    stats::dnorm(z, 0, .5) * 2 * stats::dnorm(.1 * u, 0, .35) * u
  }, -6, 6, rel.tol = 1e-10)$value
  expect_equal(h$prior_density, c(expected, expected * .1), tolerance = 1e-5)
  expect_equal(h$BF[1], h$BF[2], tolerance = 1e-5)
  z <- as_draws_matrix(fit, standardized_coefficients = TRUE)
  actual <- hypothesis(fit, c("exp(intercept) > .1", "tau > .1"), include_probabilities = TRUE)
  expect_equal(actual$posterior_prob_alt[1L], mean(z[, "log_tau_intercept"] - k * z[, "log_tau_x"] > log(.1)))
  expect_equal(actual$posterior_prob_alt[2L], mean(z[, "log_tau_intercept"] > log(.1)))
  expect_equal(actual$prior_prob_alt[2L], 2 * stats::pnorm(.1, 0, .35, lower.tail = FALSE))
  expect_warning(q <- hypothesis(fit, natural, include_densities = TRUE, density_control = list(samples = 20L)),
                 class = "RoBMA_density_ordinate_warning")
  expect_equal(q$prior_density, expected, tolerance = 1e-5)
})

test_that("interaction levels and coordinate selectors refer to fitted contrasts", {
  d <- expand.grid(g = factor(letters[1:3]), f = factor(c("u", "v")), repeat_id = 1:4)
  d$y <- seq(-.2, .2, length.out = nrow(d))
  fit <- brma(yi = y, sei = rep(.25, nrow(d)), data = d, measure = "SMD", mods = ~g*f,
              set_contrast_factor_predictors = "meandif",
              chains = 2L, sample = 300L, burnin = 150L, adapt = 1200L,
              silent = TRUE, seed = 12L, convergence_checks = NULL)
  cell <- hypothesis(fit, c("f[v]:g[a] > 0", "g[dif: a]:f[dif: v] > 0"), include_probabilities = TRUE)
  expect_equal(cell$BF[1], cell$BF[2], tolerance = 1e-5)
  direct <- hypothesis(fit, "g{1} > 0", include_probabilities = TRUE)
  expect_equal(direct$posterior_prob_alt, mean(fit$analysis$draws[, "mu_g[1]"] > 0))
  transitive <- hypothesis(fit, "g[a] - g[b] < 0 vs g[a] = g[b]", include_method = TRUE)
  expect_identical(transitive$method, "transitive Savage-Dickey (qCMDE)")
})

test_that("logical regions include exact atoms and retain correlated indicator errors", {
  fit <- BMA(yi = c(-.2,.1,.25,.35), sei = rep(.4, 4), measure = "GEN",
             prior_effect = prior("normal", list(0, .8)), prior_heterogeneity = prior("point", list(0)),
             prior_heterogeneity_null = NULL, chains = 2L, sample = 1000L,
             burnin = 200L, adapt = 500L, seed = 6L, silent = TRUE, convergence_checks = NULL)
  x <- as.numeric(as_draws_matrix(fit)[, "mu"])
  tests <- c("mu < -.1 | mu > .1", "!(-.1 <= mu <= .1)", "(mu < 0 | mu > 0) & mu <= .1")
  h <- hypothesis(fit, tests, conditional = FALSE, include_probabilities = TRUE, include_method = TRUE)
  p <- stats::pnorm(-.1, 0, .8)
  expect_equal(h$prior_prob_alt, c(p, p, .5 * (1 - p)))
  expect_equal(h$posterior_prob_alt, c(rep(mean(abs(x) > .1), 2), mean(x != 0 & x <= .1)))
  expect_true(all(h$method == "prior-posterior odds"))
  h <- hypothesis(fit, "mu > -.1 vs mu > 0", conditional = FALSE)
  score <- (x > -.1) / mean(x > -.1) - (x > 0) / mean(x > 0)
  chain <- rep(1:2, each = 1000)
  expect_equal(h$BF_error, 100 * BayesTools::bt_mean_mcse(score, chain), tolerance = 1e-5)
  both <- hypothesis(fit, "mu = 0 vs mu > 0")
  q <- hypothesis(fit, "mu = 0")
  active <- as_draws_matrix(fit)[, "mu_indicator"] == 2
  r <- x[active] > 0
  contribution <- numeric(length(x))
  contribution[active] <- (r / mean(r) - 1) / mean(active)
  expected <- q$BF_error + 100 * BayesTools::bt_mean_mcse(contribution, chain)
  expect_equal(both$BF_error, expected, tolerance = 1e-5)
})

test_that("a complete factor localizes a non-estimable reference", {
  d <- data.frame(y = 1:12 / 20, se = .25, g = factor(rep(letters[1:3], 4)))
  fit <- brma(yi = y, sei = se, data = d, measure = "SMD", mods = ~g,
              set_contrast_factor_predictors = "treatment", chains = 2L,
              sample = 300L, burnin = 150L, adapt = 1000L, silent = TRUE,
              seed = 12L, convergence_checks = NULL)
  h <- hypothesis(fit, "g = 0", density_method = "KDE", include_method = TRUE)
  expect_identical(h$parameter, c("g[a]", "g[b]", "g[c]"))
  expect_identical(h$method[1L], "unavailable")
  expect_true(is.na(h$BF[1L]) && !is.na(h$warning[1L]))
  expect_equal(h$BF[-1L], hypothesis(fit, c("g[b] = 0", "g[c] = 0"), density_method = "KDE")$BF)
  expect_error(hypothesis(fit, "g[a] = 0"), class = "BayesTools_linear_target_unavailable")
})

test_that("standalone scalar draws use an explicit prior declaration", {
  x <- stats::qnorm((seq_len(400) - .5) / 400, .3, .25)
  law <- prior("normal", list(0, .8))
  h <- .scalar_hypothesis(x, c("b = 0", "b > 0"), prior = law, parameter = "b", density_method = "normal")
  expect_equal(h$BF[1L], stats::dnorm(0, 0, .8) / stats::dnorm(0, mean(x), stats::sd(x)))
  expect_equal(h$BF[2L], mean(x > 0) / mean(x <= 0))
  expect_error(.scalar_hypothesis(x, "b > 0", parameter = "b"), class = "RoBMA_input_error")
})

test_that("a reordered Dirichlet allocation uses the declared child and the renormalized gate population", {
  d <- data.frame(y = c(.21, -.19, .25, .06, -.12, .15), group = rep(1:2, each = 3),
                  visit = rep(1:3, 2), obs = 1:6)
  labels <- c("visit", "obs", "group")
  split <- random_variance_allocation("split", terms = labels, weights = c(1, 2, 3),
                                      inclusion = setNames(rep(list(prior("point", list(.5))), 3L), labels))
  fit <- brma.mv(yi = y, V = diag(.25^2, 6), data = d, measure = "SMD",
                random = list(group = ~1 | group, visit = ~1 | visit, obs = ~1 | obs),
                prior_heterogeneity = prior_random(sd = prior("point", list(.3)), allocation = split),
                prior_effect = prior("point", list(.1)), seed = 35L, chains = 2L,
                sample = 250L, burnin = 100L, adapt = 500L, silent = TRUE, convergence_checks = NULL)
  z <- as_draws_matrix(fit, include_auxiliary = TRUE)
  h <- hypothesis(fit, "tau2_prop(group) > .3", conditional = FALSE, include_probabilities = TRUE)
  expect_equal(h$posterior_prob_alt, mean(z[, "tau2_prop(group)"] > .3, na.rm = TRUE))
  # Of seven nonempty states the group appears alone once and together
  # with other active concentrations 1, 2 or 3 in the remaining cases.
  p <- (1 + sum(stats::pbeta(.3, 3, 1:3, lower.tail = FALSE))) / 7
  expect_equal(h$prior_prob_alt, p)
  h <- hypothesis(fit, "tau(group) > .1", include_probabilities = TRUE)
  expect_equal(h$prior_prob_alt, stats::pbeta(1 / 9, 3, 3, lower.tail = FALSE))
  # Conditional on a non-degenerate split (group active with >= 1 sibling),
  # the three equal-probability active states have Beta(3, 1), Beta(3, 2), and Beta(3, 3) priors.
  h_cond <- hypothesis(fit, "tau2_prop(group) > .3", conditional = TRUE, include_probabilities = TRUE)
  on <- fit$analysis$events[, fit$analysis$mv$switches]
  nondeg <- on[, fit$analysis$mv$switches[["group"]]] & rowSums(on) >= 2L
  expect_equal(h_cond$posterior_prob_alt, mean(z[nondeg, "tau2_prop(group)"] > .3))
  expect_equal(h_cond$prior_prob_alt, mean(stats::pbeta(.3, 3, 1:3, lower.tail = FALSE)))
  expect_warning(q <- hypothesis(fit, "tau2_prop(group) = .2", include_densities = TRUE,
                                 density_control = list(samples = 20L)),
                 class = "RoBMA_density_ordinate_warning")
  expect_equal(q$prior_density, mean(stats::dbeta(.2, 3, 1:3)))
})

test_that("a three-axis correlation conditions on the other partial correlations", {
  d <- data.frame(y = c(.21, -.19, .25, .06, -.12, .15), group = rep(1:2, each = 3),
                  visit = ordered(rep(1:3, 2)))
  fit <- brma.mv(yi = y, V = diag(.25^2, 6), data = d, measure = "SMD",
                 random = ~us(0 + visit | group),
                 prior_heterogeneity = prior_random(sd = prior("point", list(.3)),
                   group = random_block(contrasts = c(visit="independent"))),
                 prior_effect = prior("point", list(.1)), seed = 35L, chains = 2L, sample = 250L,
                 burnin = 100L, adapt = 500L, silent = TRUE, convergence_checks = NULL)
  z <- as_draws_matrix(fit)
  h <- hypothesis(fit, "rho(visit[2],visit[3]) > .1", include_probabilities = TRUE)
  expect_equal(h$posterior_prob_alt, mean(z[, "rho(visit[2],visit[3])"] > .1))
  expect_equal(h$prior_prob_alt, stats::pbeta(.55, 1.5, 1.5, lower.tail = FALSE))
  expect_warning(q <- hypothesis(fit, "rho(visit[2],visit[3]) = .1", include_densities = TRUE,
                                 density_control = list(samples = 20L)),
                 class = "RoBMA_density_ordinate_warning")
  expect_equal(q$prior_density, stats::dbeta(.55, 1.5, 1.5) / 2)
  expect_true(is.finite(q$BF))
})

test_that("a component scale slope and a shifted fixed intercept share one posterior law", {
  d <- data.frame(y = c(.21, -.19, .25, .06, -.12, .15), x = 1:6,
                  study = rep(1:3, each = 2L), obs = 1:6)
  V <- diag(.04, nrow(d))
  fit <- brma.mv(yi = y, V = V, data = d, measure = "SMD",
    random = list(study = ~1 | study, obs = ~1 | obs), scale = list(study = ~x, obs = ~1),
    prior_effect = prior("point", list(0)),
    prior_scale = list(study = list(intercept = prior("point", list(.3)), x = prior("normal", list(0, .1))),
                       obs = list(intercept = prior("point", list(.2)))),
    chains = 2L, sample = 250L, burnin = 100L, adapt = 1000L,
    seed = 81L, silent = TRUE, convergence_checks = NULL)
  density <- function(slope) vapply(slope, function(b) {
    u <- .3 * exp(as.numeric(scale(d$x)) * b)
    M <- V + diag(.2^2, 6L) + tcrossprod(u) * outer(d$study, d$study, "==")
    stats::dnorm(b, 0, .1) * exp(-.5 * sum(d$y * solve(M, d$y))) / sqrt(det(M))
  }, numeric(1L))
  point <- density(0) / stats::integrate(density, -1, 1, rel.tol = 1e-10)$value
  test <- function(label) {
    expect_warning(h <- hypothesis(fit, label, include_densities = TRUE,
                                   density_control = list(samples = 20L)),
                   class = "RoBMA_density_ordinate_warning")
    h
  }
  shift <- test("study: exp(intercept) = .3")
  slope <- test("log_tau_study_x = 0")
  expect_equal(slope$posterior_density, point * stats::sd(d$x), tolerance = 1e-5)
  expect_equal(shift$posterior_density, point * stats::sd(d$x) / (.3 * mean(d$x)), tolerance = 1e-5)
  expect_equal(shift$BF, slope$BF, tolerance = 1e-5)
  labels <- hypothesis_quantities(fit)
  expect_true(labels$point_test[labels$alias == "study: exp(intercept)"])
  expect_false(labels$point_test[labels$alias == "tau_study"])
  expect_false(labels$point_test[labels$alias == "tau_obs"])
})

test_that("a subset preserves the witnesses of each reported hypothesis", {
  fit <- .ordinate_fit()
  h <- hypothesis(fit, c("mu = 0", "mu > 0", "mu = .1"))
  rows <- c(3L, 2L, 3L, 1L)
  selected <- h[rows, c("BF", "BF_error"), drop = FALSE]
  expect_identical(selected$metadata$raw_log_BF, h$metadata$raw_log_BF[rows])
  expect_equal(density_diagnostics(selected)$requested_value, c(.1, .1, 0))
  expect_identical(names(as.data.frame(selected)), c("component", "parameter", "BF10", "BF_error"))
  expect_error(density_diagnostics(h[2, , drop = FALSE]), class = "RoBMA_density_diagnostics_unavailable")
  expect_null(h[, "BF_error", drop = FALSE]$metadata$raw_BF)
  expect_equal(density_diagnostics(h["BF"])$requested_value, c(0, .1))
})

test_that("a nonzero allocation null contributes to component SD laws", {
  d <- data.frame(y = c(.21, -.19, .25, .06, -.12, .15), group = rep(1:2, each = 3))
  fit <- BMA(yi = y, sei = rep(.25, 6), cluster = group, data = d, measure = "SMD",
             prior_effect = prior("point", list(.1)), prior_effect_null = NULL,
             prior_heterogeneity = prior("point", list(.3)), prior_heterogeneity_null = NULL,
             prior_heterogeneity_allocation = prior("beta", list(1, 1)),
             prior_heterogeneity_allocation_null = prior("point", list(.25)),
             seed = 35L, chains = 2L, sample = 350L, burnin = 150L, adapt = 1000L,
             silent = TRUE, convergence_checks = NULL)
  h <- hypothesis(fit, "tau(between) <= .15", include_probabilities = TRUE)
  expect_equal(h$prior_prob_alt, .625)
  expect_equal(h$posterior_prob_alt, mean(fit$analysis$draws[, "rho"] <= .25))
  expect_error(hypothesis(fit, "tau(between) = .15"), class = "BayesTools_point_mass_at_null")
})

test_that("a qualified coefficient includes both variance splits and never aliases its block", {
  d <- data.frame(y = c(.21, -.19, .25, .06, -.12, .15), x = 1:6,
                  study = rep(1:3, each = 2L), obs = 1:6)
  fit <- brma.mv(yi = y, V = diag(.04, 6), data = d, measure = "SMD",
                 random = list(study = ~1 + x | study, obs = ~1 | obs),
                 prior_effect = prior("point", list(.1)), prior_heterogeneity = prior("point", list(.3)),
                 chains = 1L, sample = 50L, burnin = 30L, adapt = 200L, seed = 35L,
                 silent = TRUE, convergence_checks = NULL)
  z <- fit$analysis$draws
  u <- z[, "topshare1"]
  v <- z[, "block1_share1"]
  labels <- c("`(mu) study: tau(intercept)` > .2", "study: tau2(intercept) > .04",
              "study: tau(x) > .2", "tau(study) > .2")
  h <- hypothesis(fit, labels, standardized_coefficients = TRUE, component = "random", include_probabilities = TRUE)
  cut <- (.2 / .3)^2 / 2
  # The product of two independent uniform shares has CDF t - t * log(t).
  expect_equal(h$prior_prob_alt, c(rep(1 - cut + cut * log(cut), 3L), 1 - 2 * cut), tolerance = 1e-5)
  expect_equal(h$posterior_prob_alt,
               c(rep(mean(u * v > cut), 2L), mean(u * (1 - v) > cut), mean(u > 2 * cut)))
  expect_error(hypothesis(fit, "`(mu) other: tau(intercept)` > .2"), class = "RoBMA_input_error")
  expect_error(hypothesis(fit, "`(mu) obs: tau(x)` > .2"), class = "RoBMA_input_error")
  converted <- hypothesis(fit, "`(mu) study: tau(intercept)` > .2", include_probabilities = TRUE)
  expect_equal(converted$posterior_prob_alt, mean(as_draws_matrix(fit)[, "study: tau(intercept)"] > .2))
  evaluate <- function(label) {
    expect_warning(q <- hypothesis(fit, label, standardized_coefficients = TRUE, include_densities = TRUE,
                                   density_control = list(samples = 20L)), class = "RoBMA_density_ordinate_warning")
    q
  }
  sd <- evaluate("study: tau(intercept) = .2")
  variance <- evaluate("study: tau2(intercept) = .04")
  expect_equal(sd$prior_density, -log(cut) * .2 / .3^2, tolerance = 1e-5)
  expect_equal(variance$prior_density, sd$prior_density / .4, tolerance = 1e-5)
  expect_equal(variance$BF, sd$BF, tolerance = 1e-5)
})

test_that("a zero allocation null is part of the unconditioned SD population", {
  d <- data.frame(y = c(.21, -.19, .25, .06, -.12, .15), study = rep(1:3, each = 2L))
  fit <- BMA(yi = y, sei = rep(.2, 6L), data = d, cluster = study, measure = "SMD",
             prior_effect = prior("point", list(.1)), prior_heterogeneity = prior("point", list(.3)),
             prior_heterogeneity_null = NULL, prior_heterogeneity_allocation = prior("beta", list(1, 1)),
             prior_heterogeneity_allocation_null = prior("point", list(0)),
             chains = 1L, sample = 120L, burnin = 50L, adapt = 200L, seed = 35L,
             silent = TRUE, convergence_checks = NULL)
  h <- hypothesis(fit, "tau(between) > .15", conditional = FALSE, include_probabilities = TRUE)
  expect_equal(h$prior_prob_alt, .375)
  expect_equal(h$posterior_prob_alt, mean(.3 * sqrt(fit$analysis$draws[, "rho"]) > .15))
  expect_error(hypothesis(fit, "tau(between) = 0", conditional = FALSE), class = "BayesTools_point_mass_at_null")
})

test_that("independent axis SDs retain their own prior and their derived share law", {
  d <- data.frame(y = c(.21, -.19, .25, .06, -.12, .15), group = rep(1:2, each = 3),
                  visit = ordered(rep(1:3, 2)))
  fit <- brma.mv(yi = y, V = diag(.25^2, 6), data = d, measure = "SMD",
                 random = ~us(0 + visit | group),
                 prior_heterogeneity = prior_random(sd = prior("normal", list(0, .3), list(0, Inf)),
                   group = random_block(contrasts = c(visit="independent"))),
                 prior_effect = prior("point", list(.1)), seed = 35L, chains = 2L, sample = 250L,
                 burnin = 100L, adapt = 500L, silent = TRUE, convergence_checks = NULL)
  z <- as_draws_matrix(fit)
  axes <- as.matrix(z[, paste0("tau(visit[", 1:3, "])")])
  share <- axes[, 2L]^2 / rowSums(axes^2)
  h <- hypothesis(fit, c("tau(visit[2]) > .1", "tau2(visit[2]) > .01", "tau2_prop(visit[2]) > .1"),
                  include_probabilities = TRUE)
  p <- 2 * stats::pnorm(-.1 / .3)
  expect_equal(h$prior_prob_alt, c(p, p, stats::pbeta(.1, .5, 1, lower.tail = FALSE)))
  expect_equal(h$posterior_prob_alt, c(rep(mean(axes[, 2L] > .1), 2), mean(share > .1)))
  expect_warning(q <- hypothesis(fit, "tau(visit[2]) = .1", include_densities = TRUE,
                                 density_control = list(samples = 20L)),
                 class = "RoBMA_density_ordinate_warning")
  expect_equal(q$prior_density, 2 * stats::dnorm(.1, 0, .3))
  expect_true(is.finite(q$BF))
})

test_that("tests need a fitted model", {
  expect_error(hypothesis(c(.1, .2, .3), "x > 0", prior = prior("normal", list(0, 1)), parameter = "x"), "fitted model",
               class = "RoBMA_input_error")
})
