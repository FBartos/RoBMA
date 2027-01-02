# Selection is assessed on two standard normal outcomes at the median.
# The shared p-value bins have weights one and 0.1.
.publication_example <- function(n, best = FALSE, exempt = c(FALSE, FALSE), weight = .1,
                                 covariance = diag(2), location = c(0, 0), budget = 8192L) {
  bias <- list(kind = "selection", cuts = c(0, .5, 1), z = c(Inf, 0, -Inf), sign = 1,
               direct = .5, reflected = numeric(), exempt = exempt)
  selection <- list(partition = list(1:2), publication_groups = c(1L, 1L), ranks = matrix(1:2, 1),
                    best = best, control = list(max_points_per_scramble = budget, scrambles = 1L))
  object <- list(se = c(1, 1), bias = bias, selection = selection)
  draws <- matrix(rep(c(1, 1, weight), each = n), n, 3,
                  dimnames = list(NULL, c("bias_indicator", "omega[1]", "omega[2]")))
  .selected_joint_rng(object, matrix(location, n, 2, byrow = TRUE), rep(list(covariance), n), draws)
}

test_that("a best publication tilts one outcome while a product tilts both", {
  set.seed(351L)
  n <- 1800L
  for (best in c(FALSE, TRUE)) {
    y <- .publication_example(n, best)
    p <- if (best) 1 / 3.1 else 1 / 1.1^2
    error <- sqrt(p * (1 - p) / n)
    expect_lt(abs(mean(y[, 1] > 0 & y[, 2] > 0) - p), 5 * error)
  }
  # A hard one-sided condition beyond ordinary CDF precision should still
  # yield a sample when its minimum p-value is attained in either margin.
  tail <- .publication_example(30L, best = TRUE, weight = 0, location = c(-12, -12))
  expect_true(all(apply(tail, 1L, max) > 0))
})

test_that("a correlated exempt outcome retains its Gaussian conditioning", {
  set.seed(352L)
  M <- matrix(c(1, .7, .7, 1), 2)
  n <- 1800L
  y <- .publication_example(n, exempt = c(FALSE, TRUE), covariance = M, weight = 0)
  expect_true(all(y[, 1] > 0))
  expected <- .7 * sqrt(2 / pi)
  expect_lt(abs(mean(y[, 2]) - expected), 5 / sqrt(n))
  singular <- .publication_example(80L, best = TRUE, covariance = matrix(1, 2, 2))
  expect_equal(singular[, 1], singular[, 2], tolerance = 1e-5)
})

test_that("an impossible publication event has a classed sampling failure", {
  fixed <- .publication_example(5L, best = TRUE, covariance = matrix(0, 2, 2),
                                location = c(0, -1), weight = 0)
  expect_equal(unname(fixed), matrix(c(0, -1), 5, 2, byrow = TRUE))
  expect_error(.publication_example(1L, covariance = matrix(0, 2, 2),
                                    location = c(0, -1), weight = 0),
               class = "RoBMA_publication_rng_error")
  expect_error(.publication_example(1L, covariance = matrix(c(1, -1, -1, 1), 2),
                                    location = c(-1, -1), weight = 0, budget = 5L),
               "exhausted", class = "RoBMA_publication_rng_error")
})

test_that("a tilted common factor reproduces the selected rare-event moments", {
  n <- 10L
  r <- .05
  se <- .2
  cutoff <- stats::qnorm(.975)
  weight <- .2
  M <- se^2 * ((1 - r) * diag(n) + r)
  conditional <- function(z) stats::pnorm((sqrt(r) * z - cutoff) / sqrt(1 - r))
  total <- function(z) weight + (1 - weight) * conditional(z)
  moment <- function(j) stats::integrate(function(z) {
    stats::dnorm(z) * conditional(z)^j * total(z)^(n - j)
  }, -Inf, Inf, rel.tol = 1e-10, abs.tol = 1e-18)$value
  p <- moment(1) / moment(0)
  pair <- moment(2) / moment(0)
  variance <- (p * (1 - p) + (n - 1) * (pair - p^2)) / n
  bias <- list(kind = "selection", cuts = c(0, .025, 1), z = c(Inf, cutoff, -Inf), sign = 1,
               direct = .025, reflected = numeric(), exempt = rep(FALSE, n))
  plan <- list(partition = list(seq_len(n)), best = FALSE,
               control = list(max_points_per_scramble = 8192L, scrambles = 8L))
  S <- 1200L
  draws <- matrix(rep(c(1, 1, weight), each = S), S, 3,
                  dimnames = list(NULL, c("bias_indicator", "omega[1]", "omega[2]")))
  set.seed(100)
  y <- .selected_joint_rng(list(se = rep(se, n), bias = bias, selection = plan),
                           matrix(0, S, n), rep(list(M), S), draws)
  rate <- rowMeans(y > cutoff * se)
  expect_lt(abs(mean(rate) - p), 5 * sqrt(variance / S))
  expect_lt(abs(stats::var(rate) - variance), 5 * stats::sd((rate - p)^2) / sqrt(S))
})

test_that("signed heterogeneous factor envelopes bound every weighted interval", {
  u <- c(.18, -.07, .13, 0)
  noise <- c(.08, .27, .16, .21)
  M <- tcrossprod(u) + diag(noise^2)
  plan <- .publication_factor(M)
  expect_equal(tcrossprod(plan$loading) + diag(plan$residual^2), M, tolerance = 1e-10)
  dense <- M
  dense[4, 3] <- dense[3, 4] <- .001
  expect_null(.publication_factor(dense))
  rows <- 1:3
  cuts <- c(Inf, 1.96, .7, -1.96, -Inf)
  weight <- c(.8, 0, .1, 1)
  se <- c(.2, .15, .12)
  m <- c(.13, .2, -.4)
  ends <- c(-Inf, -2, 0, .8, 3, Inf)
  upper <- .factor_envelope(ends[-length(ends)], ends[-1], m, u[rows], noise[rows], se, cuts, weight)
  exact <- function(z) {
    p <- vapply(rows, function(i) {
      tail <- stats::pnorm(cuts * se[i], m[i] + u[i] * z, noise[i])
      sum(-diff(tail) * weight)
    }, 0)
    sum(log(p))
  }
  grid <- seq(-10, 10, by = .1)
  expect_true(all(vapply(grid, exact, 0) <= upper[findInterval(grid, ends)] + 1e-12))
})
