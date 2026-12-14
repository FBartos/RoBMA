test_that("a non-default count midpoint is integrated once for both powered arms", {
  y1 <- c(2, 4)
  y2 <- c(3, 5)
  n1 <- c(10, 12)
  n2 <- c(11, 12)
  powers <- c(.65, 1.4)
  mu <- .2
  tau <- .21
  # The independent reference integrates on the natural midpoint scale.
  reference <- function(i, bin, density, lo, hi) {
    kernel <- function(mid) {
      f <- function(z) {
        half <- (mu + tau * z)/2
        if (bin) {
          pi <- qlogis(mid)
          arm <- dbinom(y1[i], n1[i], plogis(pi + half)) * dbinom(y2[i], n2[i], plogis(pi - half))
        } else {
          arm <- dpois(y1[i], n1[i] * exp(mid + half)) * dpois(y2[i], n2[i] * exp(mid - half))
        }
        dnorm(z) * arm^powers[i]
      }
      integrate(f, -10, 10, rel.tol = 1e-10)$value * density(mid)
    }
    log(integrate(function(m) vapply(m, kernel, 0), lo, hi, rel.tol = 1e-9)$value)
  }
  for (bin in c(TRUE, FALSE)) {
    if (bin) {
      lo <- .08
      hi <- .62
      density <- function(x) dbeta(x, .8, 2.7)/(pbeta(hi, .8, 2.7) - pbeta(lo, .8, 2.7))
      args <- list(measure = "OR", ai = y1, ci = y2, n1i = n1, n2i = n2,
                   prior_baserate = prior("beta", list(.8, 2.7), list(lo, hi)))
    } else {
      lo <- -3
      hi <- -.1
      density <- function(x) dnorm(x, -1, 1)/(pnorm(hi, -1, 1) - pnorm(lo, -1, 1))
      args <- list(measure = "IRR", x1i = y1, x2i = y2, t1i = n1, t2i = n2,
                   prior_lograte = prior("normal", list(-1, 1), list(lo, hi)))
    }
    fit <- do.call(brma.glmm, c(args, list(weights = powers,
      prior_effect = prior("point", list(mu)), prior_heterogeneity = prior("point", list(tau)),
      chains = 1L, sample = 50L, burnin = 100L, adapt = 200L, seed = 43L,
      convergence_checks = NULL, silent = TRUE)))
    expected <- vapply(1:2, reference, 0, bin, density, lo, hi)
    expect_lt(max(abs(sweep(log_lik(fit), 2L, expected, "-"))), 1e-5)
    expect_equal(loo(fit)$estimates["elpd_loo", "Estimate"], sum(expected), tolerance = 1e-5)
  }
})

test_that("the midpoint grid supports asymmetric laws and reports unresolved rows", {
  counts <- data.frame(x1 = c(1, 3), x2 = c(1, 6), n1 = c(8, 17), n2 = c(7, 16))
  template <- list(family = "binomial", y = c(.01, .1), counts = counts, weights = NULL)
  location <- matrix(c(-.1, 0, .4, .25, -.45, .05), 3L)
  within <- matrix(0, 3L, 2L)
  template$midpoint <- prior("gamma", list(3, 8), list(0, 1))
  result <- .pair_marginal(template, location, within)
  for (i in 1:3) for (j in 1:2) {
    v <- location[i, j]/2
    exact <- integrate(function(x) {
      p <- qlogis(x)
      dbinom(counts$x1[j], counts$n1[j], plogis(p+v)) *
        dbinom(counts$x2[j], counts$n2[j], plogis(p-v)) * dgamma(x, 3, 8) / pgamma(1, 3, 8)
    }, 0, 1, rel.tol = 1e-9)
    expect_lt(abs(result[i, j] - log(exact$value)), 1e-5)
  }
  failure <- tryCatch(.midpoint_grid(template$midpoint, TRUE, location, within,
    cbind(as.matrix(counts), weight = 1), rules = .midpoint_rules[1:2]), error = identity)
  expect_s3_class(failure, "RoBMA_glmm_grid_nonconvergence")
  expect_s3_class(failure, "RoBMA_glmm_numerical_error")
  expect_equal(failure$observation, 1L)
  expect_equal(failure$draw, 1L)
})
