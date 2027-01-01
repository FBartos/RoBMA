test_that("a mixed weight prior retains its atom and its log-scale component", {
  # The one-sided cut divides the middle bin of the two-sided branch.
  branches <- list(prior_none(), prior_weightfunction("two-sided", .1, wf_fixed(c(1, .2))),
    prior_weightfunction("one-sided", .2, wf_independent(prior("normal", list(0, .4)), "log"),
                         prior_weights = 2))
  plan <- .bias_plan(branches, c(-.3, .1), c(.1, .2), "detect", c(FALSE, TRUE),
                     c(FALSE, TRUE, TRUE))
  expect_equal(plan$sign, -1)
  expect_equal(plan$region, c(1, 3))
  band <- .prior_weights(plan, FALSE)
  expect_equal(band$cuts, c(0, .05, .2, .95, 1))
  # On (.2, .95) the law is a quarter at each of .2 and 1, plus half lognormal.
  mean_log <- integrate(function(x) exp(x) * dnorm(x, 0, .4), -8, 8)$value
  expect_equal(unname(band$bins[3, ]), c(.2, .3 + .5 * mean_log, qlnorm(.95, 0, .4)),
               tolerance = 1e-8)
  selected <- .prior_weights(plan, FALSE, conditional = TRUE)
  expect_equal(selected$bins[3, "y"] |> unname(), (.2 + 2 * mean_log) / 3, tolerance = 1e-8)
})

test_that("a correlated pair uses the winning rank even for nonmonotone weights", {
  # Near-perfect correlation forces narrow transitions in the factor integral.
  mu <- c(.12, -.08)
  se <- c(.2, .3)
  rho <- .97
  V <- outer(se, se) * matrix(c(1, rho, rho, 1), 2)
  y <- c(.1, -.2)
  cut <- c(Inf, 1, 0, -Inf)
  w <- c(1, .2, .6)
  # Integrate the bivariate Gaussian in outcome coordinates, one rectangle at a time.
  rectangle <- function(i, j) {
    integrand <- function(x) {
      m <- mu[2] + rho * se[2] / se[1] * (x - mu[1])
      sd <- se[2] * sqrt(1 - rho^2)
      dnorm(x, mu[1], se[1]) * (pnorm(cut[j] * se[2], m, sd) - pnorm(cut[j+1] * se[2], m, sd))
    }
    integrate(integrand, cut[i+1] * se[1], cut[i] * se[1], rel.tol = 1e-10)$value
  }
  prob <- outer(1:3, 1:3, Vectorize(rectangle))
  base <- -log(2*pi) - .5 * (log(det(V)) + sum((y - mu) * solve(V, y - mu)))
  for (best in c(FALSE, TRUE)) {
    h <- if (best) outer(1:3, 1:3, function(i, j) w[pmin(i, j)]) else outer(w, w)
    args <- list(mu, as.numeric(V), se, c(1, 0), w, c(1, 2, 3), c(2, 3),
                 c(1, best, 512, 8192, 8, .005, 1), c(0, 0))
    log_z <- log(sum(prob * h))
    expect_equal(.selection_native(y, args), log_z, tolerance = 1e-7)
    expect_equal(.selection_native(y, args, FALSE), base + log(h[2, 3]) - log_z, tolerance = 1e-7)
  }
})

test_that("retaining sampling error normalizes over the random source alone", {
  V <- matrix(c(.04, .02, .02, .09), 2)
  K <- diag(c(.03, .06))
  S <- V + K
  mu <- c(.1, -.1)
  y <- c(-.08, .3)
  # At zero auxiliary normals the sampling error equals its conditional mean.
  # Obtain E[u | y] from the Gaussian posterior in precision form.
  u <- solve(solve(K) + solve(V), solve(V, y - mu))
  m <- y - u
  args <- list(mu, as.numeric(S), sqrt(diag(V)), 0, c(1, .3), c(1, 2), c(1, 2),
               c(-1, 0, 512, 8192, 8, .005, 1), 0, as.numeric(V), as.numeric(K), rep(0, 4))
  base <- -log(2*pi) - .5 * (log(det(S)) + sum((y - mu) * solve(S, y - mu)))
  norm <- prod(.3 + .7 * pnorm(0, m, sqrt(diag(K))))
  expect_equal(.selection_native(y, args, FALSE), base + log(.3 / norm), tolerance = 1e-10)
})

test_that("a dense product normalizer matches direct sign probabilities", {
  # Negative product of the three correlations rules out a single factor.
  V <- matrix(c(1, .4, -.2, .4, 1, .25, -.2, .25, 1), 3)
  # Expand the product in indicators of positive outcomes. The centered
  # trivariate normal has zero odd sign moments by reflection symmetry.
  pair <- function(r) integrate(function(x) dnorm(x) * pnorm(r*x/sqrt(1-r^2)), 0, Inf)$value
  pairs <- sum(vapply(V[lower.tri(V)], pair, 0))
  triple <- (pairs - .5) / 2
  q <- .35
  truth <- q^3 + 1.5*q^2*(1-q) + q*(1-q)^2*pairs + (1-q)^3*triple
  args <- list(rep(0, 3), as.numeric(V), rep(1, 3), 0, c(1, q), c(1, 2), rep(1, 3),
               c(1, 0, 1024, 16384, 8, .001, 7), 0)
  expect_lt(abs(exp(.selection_native(rep(0, 3), args)) / truth - 1), .001)
})

test_that("negative PET and PEESE shift eligible locations in outcome units", {
  y <- c(-.18, -.07, .09)
  se <- c(.12, .24, .16)
  exempt <- c(FALSE, TRUE, FALSE)
  pet <- prior_PET("point", list(.5))
  peese <- prior_PEESE("point", list(.5))
  for (term in c("PET", "PEESE")) {
    fit <- if (term == "PET") bPET else bPEESE
    model <- fit(yi = y, sei = se, bias_exempt = exempt, measure = "SMD",
      prior_effect = prior("point", list(.1)), prior_heterogeneity = prior("point", list(.15)),
      prior_bias = if (term == "PET") pet else peese, effect_direction = "negative",
      sample = 4L, chains = 1L, adapt = 0L, burnin = 0L, seed = 12L, silent = TRUE,
      convergence_checks = NULL)
    offset <- if (term == "PET") .5 * se else .5 * se^2
    expected <- dnorm(y, .1 - ifelse(exempt, 0, offset), sqrt(se^2 + .15^2), log = TRUE)
    expect_equal(as.numeric(log_lik(model)[1, ]), expected, tolerance = 1e-10)
  }
})
