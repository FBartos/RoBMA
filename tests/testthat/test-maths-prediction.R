test_that("a shared sampling error gives the dense conditional mean and variance", {
  plan <- list(diagonal = c(.03, .07, .05), loading = c(.1, -.2, .15), kernel = c(1, .7, 2))
  tau <- rbind(c(.3, .1, .25), c(.2, 0, .35))
  residual <- rbind(c(-.1, .2, .3), c(.5, -.2, .1))
  base <- matrix(.15, 2, 3)
  result <- .rank_one_conditional(plan, tau, base, residual, FALSE)
  V <- diag(plan$diagonal) + tcrossprod(plan$loading)
  for (i in 1:2) {
    G <- diag(plan$kernel * tau[i, ]^2)
    A <- G %*% solve(G + V)
    target <- drop(A %*% residual[i, ])
    variance <- diag(G - A %*% G)
    update <- .gaussian_update(G, V, residual[i, ], i, FALSE)
    expect_equal(result$mean[i, ], base[i, ] + target)
    expect_equal(result$variance[i, ], variance)
    expect_equal(update$shift, target)
    expect_equal(update$variance, variance)
  }
})

test_that("the typical variance uses the member's weighted residual projection", {
  se <- c(.12, .15, .22, .1, .28)
  X <- cbind(1, c(0, 0, 1, 1, 2))
  a <- list(se = se, design = list(matrix = X, terms = c("intercept", "x")),
            bias = list(kind = c("none", "PEESE"), sign = -1, exempt = 1:5 == 2),
            draws = cbind(bias_indicator = c(2, 1)), weights = 1:5)
  W <- diag(1 / se^2)
  typical <- function(Z) {
    P <- W - W %*% Z %*% solve(t(Z) %*% W %*% Z) %*% t(Z) %*% W
    (5 - ncol(Z)) / sum(diag(P))
  }
  expect_equal(.reference_variance(a, 1:2), c(typical(cbind(X, c(se[1]^2, 0, se[3:5]^2))), typical(X)))
})

test_that("pooled predictive quantiles keep atoms and transform after inversion", {
  mu <- matrix(c(-.4, .2, .9))
  sd <- matrix(c(.3, 0, .5))
  probs <- c(.1, .5, .92)
  q <- .mixture_intervals(mu, sd, probs, list(measure = "OR", transform = "EXP"))
  cdf <- function(x) (pnorm(x, -.4, .3) + (x >= .2) + pnorm(x, .9, .5)) / 3
  root <- function(p) uniroot(function(x) cdf(x) - p, c(-5, 5), tol = 1e-11)$root
  expect_equal(as.numeric(q), exp(c(root(.1), .2, root(.92))), tolerance = 1e-7)
})

test_that("selected bands normalize before averaging a retained source", {
  selection <- list(weights = matrix(c(.25, 1), 1), cuts = 1.5)
  p <- c(.2, .5, .8)
  q <- .chart_conditioned(p, .1, .3, .2, NULL, selection, context = .12)
  conditional <- function(x, z) {
    m <- .1 + .12 * z
    below <- pnorm(.3, m, sqrt(.13))
    ordinary <- pnorm(x, m, sqrt(.13))
    (ordinary - .75 * pmin(ordinary, below)) / (1 - .75 * below)
  }
  mass <- vapply(q, function(x) {
    integrate(function(z) dnorm(z) * conditional(x, z), -Inf, Inf, rel.tol = 1e-10)$value
  }, numeric(1))
  expect_equal(unname(mass), p, tolerance = 2e-5)
})
