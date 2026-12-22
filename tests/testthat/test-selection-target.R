skip_if_not_installed("rjags")

# With tau fixed at zero there is just one unknown. Integrate the normal
# model directly on the observed effect scale. No fitted grid, bin labels
# or sampled selection probabilities enter this reference.
.fixed_weight_log_lik <- function(mu, yi, sei, exempt, side, direction) {
  two <- side == "two-sided"
  critical <- stats::qnorm(if (two) 1 - .025 / 2 else 1 - .025)
  out <- matrix(0, length(mu), length(yi))
  for (i in seq_along(yi)) {
    base <- stats::dnorm(yi[i], mean = mu, sd = sei[i], log = TRUE)
    if (exempt[i]) {
      out[, i] <- base
      next
    }

    boundary <- critical * sei[i]
    lower <- stats::pnorm(-boundary, mean = mu, sd = sei[i])
    upper <- stats::pnorm(boundary, mean = mu, sd = sei[i], lower.tail = FALSE)
    if (two) {
      favored <- abs(yi[i]) >= boundary
      probability <- lower + upper
    } else if (direction == "negative") {
      favored <- yi[i] <= -boundary
      probability <- lower
    } else {
      favored <- yi[i] >= boundary
      probability <- upper
    }
    # The publication probability averages 1 over the favored tail(s)
    # and .4 over their complement.
    weight <- if (favored) 1 else .4
    normalizer <- .4 + .6 * probability
    out[, i] <- base + log(weight) - log(normalizer)
  }
  out
}

.fixed_weight_reference <- function(pointwise) {
  kernel <- function(mu) {
    exp(stats::dnorm(mu, 0, .35, log = TRUE) + rowSums(pointwise(mu)))
  }
  integral <- function(power, center = 0) {
    stats::integrate(function(mu) (mu - center)^power * kernel(mu),
                     lower = -Inf, upper = Inf, rel.tol = 1e-10, abs.tol = 0)$value
  }
  mass <- integral(0)
  mean <- integral(1) / mass
  variance <- integral(2, mean) / mass
  fourth <- integral(4, mean) / mass
  list(target = c(mean, variance), variance = c(variance, fourth - variance^2))
}

.check_fixed_weight_target <- function(side, direction) {
  # Both tails and the central region are occupied. Exempt observations
  # include a large positive z score and small z scores. The fifth row
  # crosses the one-sided cutoff only.
  yi <- c(.35, .02, .49, -.24, .23, .10, .29, .08, -.07)
  sei <- c(.14, .17, .19, .10, .11, .08, .12, .14, .13)
  exempt <- c(FALSE, TRUE, TRUE, FALSE, FALSE, FALSE, FALSE, FALSE, TRUE)
  if (direction == "negative") yi <- -yi
  pointwise <- function(mu) .fixed_weight_log_lik(mu, yi, sei, exempt, side, direction)
  reference <- .fixed_weight_reference(pointwise)
  expect_true(all(is.finite(reference$variance) & reference$variance > 0))

  fit <- bselmodel(
    yi = yi, sei = sei, measure = "SMD",
    prior_effect = prior("normal", list(0, .35)),
    prior_heterogeneity = prior("point", list(0)),
    prior_bias = prior_weightfunction(side, .025, wf_fixed(c(1, .4))),
    effect_direction = direction, bias_exempt = exempt,
    chains = 3L, sample = 3000L, adapt = 1000L, burnin = 500L,
    seed = 19L, silent = TRUE,
    convergence_checks = set_convergence_checks(max_Rhat = NULL, min_ESS = NULL)
  )

  record <- .analysis(fit)
  mu <- record$draws[, "mu_intercept"]
  expect_true(all(is.finite(mu)))
  by_chain <- split(seq_along(mu), record$chain)
  expect_identical(unname(lengths(by_chain)), rep(3000L, 3L))

  reported <- log_lik(fit)
  expect_identical(dim(reported), c(9000L, length(yi)))
  expected <- pointwise(mu)
  expect_lt(max(abs(reported[, exempt] - expected[, exempt])), 1e-11)
  expect_lt(max(abs(reported[, !exempt] - expected[, !exempt])), 1e-11)

  # Center the second moment at the quadrature mean. Both targets are
  # expectations of per-draw functions with known reference variances.
  observed <- cbind(mu = mu, squared_deviation = (mu - reference$target[1L])^2)
  chains <- lapply(by_chain, function(rows) coda::mcmc(observed[rows, , drop = FALSE]))
  ess <- coda::effectiveSize(coda::mcmc.list(chains))
  expect_identical(names(ess), colnames(observed))
  expect_true(all(is.finite(ess) & ess > 0))
  mcse <- sqrt(reference$variance / pmin(ess, nrow(observed)))
  estimates <- colMeans(observed)
  for (j in seq_along(estimates)) {
    # Five spectral standard errors allow for simultaneous comparisons
    # and uncertainty in the estimated autocorrelation.
    expect_lte(abs(estimates[j] - reference$target[j]), 5 * mcse[j],
               label = sprintf("%s absolute error (estimate %.7g, quadrature %.7g, MCSE %.3g)",
                               names(estimates)[j], estimates[j], reference$target[j], mcse[j]))
  }
}

test_that("positive one-sided selection matches quadrature and the pointwise density", {
  .check_fixed_weight_target("one-sided", "positive")
})

test_that("negative one-sided selection preserves the reported effect scale", {
  .check_fixed_weight_target("one-sided", "negative")
})

test_that("two-sided selection normalizes over both tails with row exemptions", {
  .check_fixed_weight_target("two-sided", "positive")
})
