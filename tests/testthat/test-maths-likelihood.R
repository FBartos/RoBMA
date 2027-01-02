test_that("a signed sampling factor gives dense joint and deletion laws", {
  b <- c(.31, -.21, .08)
  d <- c(.04, .09, .12)
  k <- c(1, .6, 1.4)
  tau <- c(.22, .37, .16)
  y <- c(.23, -.41, .15)
  mu <- c(.16, .08, -.12)
  a <- list(y = y, mv = list(rank_one = list(loading = b, diagonal = d, kernel = k)))
  V <- diag(d + k * tau^2) + tcrossprod(b)
  r <- y - mu
  joint <- -.5 * (3 * log(2*pi) + log(det(V)) + sum(r * solve(V, r)))
  expect_equal(.rank_one_terms(a, t(mu), t(tau), "joint"), joint, tolerance = 1e-12)
  deletion <- .rank_one_terms(a, t(mu), t(tau), "conditional")
  for (i in seq_along(y)) {
    reg <- solve(V[-i, -i], V[-i, i])
    expect_equal(deletion$mean[1, i], mu[i] + sum(reg * r[-i]), tolerance = 1e-12)
    expect_equal(deletion$variance[1, i], V[i, i] - sum(reg * V[-i, i]), tolerance = 1e-12)
  }
})

test_that("adaptive pair scores integrate the original binomial masses of a weighted pair", {
  a <- list(family = "binomial", midpoint = prior("beta", list(2, 3)),
            counts = data.frame(x1 = 3, x2 = 2, n1 = 7, n2 = 9), weights = .7)
  integrand <- function(p) {
    conditional <- function(z) {
      half <- (.34 + .29 * z) / 2
      p1 <- plogis(qlogis(p) + half)
      p2 <- plogis(qlogis(p) - half)
      dnorm(z) * dbinom(3, 7, p1) * dbinom(2, 9, p2)
    }
    dbeta(p, 2, 3) * integrate(conditional, -10, 10, abs.tol = 1e-12)$value
  }
  exact <- integrate(function(x) vapply(x, integrand, 0), 0, 1, abs.tol = 1e-11)$value
  score <- .pair_marginal(a, matrix(.34), matrix(.29))
  expect_lt(abs(score[1, 1] - .7 * log(exact)), 3e-6)
  rule <- .hermite_rule(9L)
  expect_equal(sum(exp(rule[, 2]) * dnorm(rule[, 1]) * rule[, 1]^6), 15, tolerance = 1e-12)
})

test_that("a two-axis projection has the radial law of a uniform disk", {
  # Three axes, LKJ shape one, and the leading two axes uncorrelated.
  fit <- brma.mv(yi = 1:12 / 10, V = diag(.04, 12), random = ~ 1 + f | study, mods = ~ f, measure = "SMD", only_priors = TRUE,
                 data = data.frame(f = factor(rep(letters[1:3], 4)), study = rep(1:4, each = 3)),
                 set_contrast_factor_predictors = "orthonormal", silent = TRUE)
  prior <- .projected_prior(.analysis(fit, allow_prior = TRUE)$mv$structure, "rho_total(intercept,f)", TRUE)
  expect_length(prior, 1L)
  at <- .4
  # the disk of radius .4 in the unit disk, and its boundary
  p <- .projected_probability(prior[[1L]]$closed, at)
  expect_equal(p$below, at^2, tolerance = 1e-12)
  expect_equal(p$density, 2 * at, tolerance = 1e-12)
})

test_that("deletion diagnostics match direct posterior enumeration", {
  X <- cbind(c(1, 3, 2, 4, 1), c(5, 6, 7, 7, 9))
  w <- cbind(c(1, 3, 1, 2, 3), c(2, 2, 1, 4, 1)) / 10
  labels <- c("a", "b")
  m <- .deletion_moments(X, w)
  full <- cov(X)
  cooks <- .cook_value(m, labels)
  ratios <- .covratio_values(X, w, labels)
  for (i in 1:2) {
    # Replicating draws according to their integer mass gives an unweighted reference.
    Y <- X[rep(1:5, round(10 * w[, i])), ]
    delta <- colMeans(X) - colMeans(Y)
    deleted <- cov(Y) * 9 / 10
    expect_equal(cooks[[i]], sum(delta * solve(full, delta)), tolerance = 1e-12)
    expect_equal(ratios[[i]], det(deleted) / det(full * 4 / 5), tolerance = 1e-12)
    expect_equal(m$delta[i, ] / m$sd[i, ], delta / sqrt(diag(deleted)), tolerance = 1e-12)
  }
})

test_that("context distances agree with the discrete tilted distribution", {
  mass <- c(.12, .21, .42, .65)
  P <- rep(1/4, 4)
  Q <- mass * P / sum(mass * P)
  result <- .context_distances(log(mass))
  expect_equal(result[["total_variation"]], sum(abs(Q - P)) / 2)
  expect_equal(result[["ess_fraction"]], 1 / sum(Q^2 / P))
})
