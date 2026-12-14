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
