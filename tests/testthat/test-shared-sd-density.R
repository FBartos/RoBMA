test_that("a shared slope and SD move together in every density chart", {
  d <- data.frame(y = c(.11, -.02, .06, .12, .15, -.05), id = rep(1:2, each = 3),
                  lab = rep(1:3, 2), x = seq(-1, 1, length.out = 6))
  allocation <- random_variance_allocation(
    name = "h", terms = c("id", "lab"), sd_source = BayesTools::random_sd_source("mu_x", positive = TRUE),
    weights = prior("dirichlet", list(c(1, 1))))
  fit <- brma.mv(yi = y, V = diag(.04, 6), mods = ~x, random = list(id = ~1 | id, lab = ~1 | lab),
                 data = d, measure = "GEN", prior_mods = list(x = prior("gamma", list(3, 10))),
                 prior_effect = prior("point", list(.05)), prior_heterogeneity = prior_random(allocation = allocation),
                 prior_unit_information_sd = 1, silent = TRUE, seed = 41L, chains = 1L,
                 sample = 20L, burnin = 100L, adapt = 1000L, convergence_checks = NULL)
  a <- fit$analysis
  z <- a$draws
  u <- z[, "allocation1share1"]
  expect_identical(z[, "mu_x"], z[, "tau"])

  # For fixed u vary s in both the mean and covariance. The Gamma
  # primitive appears exactly once in the posterior kernel.
  x <- as.numeric(scale(d$x))
  K <- outer(d$id, d$id, "==")
  L <- outer(d$lab, d$lab, "==")
  kernel <- function(s, share) {
    V <- diag(.04, 6) + s^2 * (share * K + (1 - share) * L)
    r <- d$y - .05 - s * x
    stats::dgamma(s, 3, 10) * exp(-.5 * sum(r * solve(V, r))) / sqrt(det(V))
  }
  norm <- vapply(u, function(p) {
    stats::integrate(function(s) vapply(s, kernel, 0, share = p), 0, Inf, rel.tol = 1e-9)$value
  }, 0)
  point <- .12
  density <- function(multiplier) {
    mean(mapply(kernel, point / multiplier, u) / (multiplier * norm))
  }
  test <- function(label) {
    expect_warning(h <- hypothesis(fit, label, standardized_coefficients = TRUE, include_densities = TRUE,
                                   density_control = list(samples = Inf)),
                   class = "RoBMA_density_ordinate_warning")
    h
  }
  moderator <- test("x = .12")
  total <- test("tau = .12")
  allocation <- test("tau(id) = .12")
  contrast <- test("2*x + intercept = .29")
  expect_equal(moderator$posterior_density, density(1), tolerance = 1e-5)
  expect_equal(total$posterior_density, density(1), tolerance = 1e-5)
  expect_equal(contrast$posterior_density, density(1) / 2, tolerance = 1e-5)
  expect_equal(allocation$posterior_density, density(sqrt(u)), tolerance = 1e-5)
  expect_equal(allocation$prior_density, 100 * point * exp(-10 * point), tolerance = 1e-5)
  expect_equal(contrast$BF10, total$BF10, tolerance = 1e-5)

  # The fitted importance weight must not predict its own target from
  # the duplicate SD column. Compare kernel ratios at every retained row.
  rows <- seq_along(u)
  plans <- list(.ordinate_plan(a, c(mu_x = 1), rows, "IWMDE"),
                .ordinate_plan(a, c(tau = 1), rows, "IWMDE"))
  reference <- log(mapply(kernel, point, u) / mapply(kernel, z[, "tau"], u))
  for (plan in plans) {
    expect_false(any(c("tau", "mu_x") %in% colnames(plan$nuisance)))
    actual <- plan$log_kernel(rows, rep(point, length(rows))) - plan$log_kernel(rows, plan$x)
    expect_equal(unname(actual), unname(reference), tolerance = 1e-5)
  }
})

test_that("a positive Normal shared slope is not a conjugate location update", {
  d <- data.frame(y = c(.11, -.02, .06, .12, .15, -.05), id = rep(1:2, each = 3),
                  lab = rep(1:3, 2), x = seq(-1, 1, length.out = 6))
  allocation <- random_variance_allocation(
    name = "h", terms = c("id", "lab"), sd_source = BayesTools::random_sd_source("mu_x", positive = TRUE))
  fit <- brma.mv(yi = y, V = diag(.04, 6), mods = ~x, random = list(id = ~1 | id, lab = ~1 | lab),
                 data = d, measure = "SMD", prior_mods = list(x = prior("normal", list(0, .35), list(0, Inf))),
                 prior_heterogeneity = prior_random(allocation = allocation),
                 silent = TRUE, seed = 41L, chains = 1L, sample = 20L, burnin = 100L,
                 adapt = 1000L, convergence_checks = NULL)
  slope <- .ordinate_plan(fit$analysis, c(mu_x = 1), 1:20, "qCMDE")
  intercept <- .ordinate_plan(fit$analysis, c(mu_intercept = 1), 1:20, "qCMDE")
  expect_true(all(is.na(slope$gaussian)))
  expect_true(all(is.finite(intercept$gaussian)))
})
