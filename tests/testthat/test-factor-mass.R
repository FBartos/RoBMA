skip_if_not_installed("rjags")

# Conditional on tau the two Gaussian coefficients integrate out exactly.
# The two-level mean-difference design has deviations -beta and +beta.
.factor_reference <- function(d) {
  models <- expand.grid(intercept = c(FALSE, TRUE), g1 = c(FALSE, TRUE),
                        tau = c(FALSE, TRUE), KEEP.OUT.ATTRS = FALSE)
  y <- d$yi
  z <- ifelse(d$g1 == "a", -1, 1)
  likelihood <- function(i, tau) {
    V <- diag(d$sei^2 + tau^2)
    if (models$intercept[i]) V <- V + .5^2
    if (models$g1[i]) V <- V + .25^2 * tcrossprod(z)
    R <- chol(V)
    residual <- backsolve(R, y, transpose = TRUE)
    exp(-length(y) / 2 * log(2 * pi) - sum(log(diag(R))) - sum(residual^2) / 2)
  }
  evidence <- vapply(seq_len(nrow(models)), function(i) {
    if (!models$tau[i]) return(likelihood(i, 0))
    integrated <- stats::integrate(function(tau) {
      2 * stats::dnorm(tau, sd = .25) * vapply(tau, function(t) likelihood(i, t), numeric(1))
    }, lower = 0, upper = Inf, rel.tol = 1e-10, abs.tol = 0)
    integrated$value
  }, numeric(1))

  # Every independent binary prior gives its two states equal odds.
  list(models = models, evidence = evidence, probability = evidence / sum(evidence))
}

.factor_data <- function() {
  data.frame(yi = c(.21, -.19, .25, .49, -.13, .14, .42, -.01, .26, .4, -.14, .02),
             sei = rep(c(.15, .21, .24), 4), g1 = factor(rep(c("a", "b"), 6)))
}

test_that("the Gaussian evidence reference agrees with scalar likelihoods and rank-one updates", {
  d <- .factor_data()
  reference <- .factor_reference(d)
  null <- prod(stats::dnorm(d$yi, 0, d$sei))
  expect_equal(reference$evidence[1L], null, tolerance = 1e-12)

  # For one active coefficient of scale s, the determinant ratio is
  # 1 + x'W x and the quadratic reduction is (x'W y)^2 / (1 + x'W x).
  w <- 1 / d$sei^2
  rank_one <- function(x) {
    ratio <- 1 + sum(w * x^2)
    null * exp(sum(x * w * d$yi)^2 / (2 * ratio)) / sqrt(ratio)
  }
  expect_equal(reference$evidence[2L], rank_one(rep(.5, nrow(d))), tolerance = 1e-12)
  expect_equal(reference$evidence[3L], rank_one(rep(c(-.25, .25), 6)), tolerance = 1e-12)
  expect_true(all(is.finite(reference$probability) & reference$probability > 0))
  expect_equal(sum(reference$probability), 1, tolerance = 1e-13)
})

test_that("the factor fit samples the eight joint model probabilities", {
  d <- .factor_data()
  reference <- .factor_reference(d)
  fit <- BMA(yi = yi, sei = sei, mods = ~g1, data = d, measure = "GEN",
             prior_unit_information_sd = 1, chains = 3L, sample = 5000L,
             burnin = 1000L, adapt = 500L, thin = 1L, seed = 35L, parallel = FALSE,
             silent = TRUE, convergence_checks = set_convergence_checks(max_Rhat = NULL, min_ESS = NULL))
  record <- .analysis(fit)
  events <- as.matrix(record$events[, names(reference$models), drop = FALSE])
  expect_identical(dim(events), c(15000L, 3L))
  expect_true(all(events %in% 0:1))
  expect_length(record$chain, nrow(events))
  expect_equal(as.integer(table(record$chain)), rep(5000L, 3L))

  # expand.grid() varies intercept first. Count actual co-occurrences, not
  # products of marginal frequencies.
  model <- 1L + as.integer(events %*% c(1L, 2L, 4L))
  occupied <- outer(model, 1:8, "==")
  colnames(occupied) <- paste0("model_", 1:8)
  observations <- cbind(occupied, events) * 1
  inclusion <- as.numeric(crossprod(reference$probability, as.matrix(reference$models)))
  expected <- c(reference$probability, inclusion)
  observed <- colMeans(observations)
  chains <- lapply(split(seq_len(nrow(events)), record$chain), function(rows) {
    coda::mcmc(observations[rows, , drop = FALSE])
  })
  ess <- coda::effectiveSize(coda::mcmc.list(chains))
  expect_identical(names(ess), colnames(observations))
  expect_true(all(is.finite(ess) & ess > 0))

  # Bernoulli variances come from the independent reference. The spectral
  # ESS is estimated within chains. Five standard errors accommodate the
  # eleven simultaneous comparisons and noise in the autocorrelation estimate.
  mcse <- sqrt(expected * (1 - expected) / pmin(ess, nrow(observations)))
  for (j in seq_along(expected)) {
    expect_lte(abs(observed[j] - expected[j]), 5 * mcse[j],
               label = sprintf("%s absolute error (observed %.5f, expected %.5f, ESS %.0f)",
                               names(observed)[j], observed[j], expected[j], ess[j]))
  }
})
