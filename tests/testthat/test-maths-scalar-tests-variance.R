test_that("a reversed share gives the variance density in squared units", {
  split <- list(id = "rho", reverse = TRUE, law = prior("beta", list(2, 3), list(.1, .9)))
  # V = .8^2 (1 - rho). At V = .16 the inverse SD derivative is 1.25.
  cdf <- function(v) {
    upper <- stats::pbeta(.9, 2, 3)
    (upper - stats::pbeta(1 - v / .8^2, 2, 3)) / (upper - stats::pbeta(.1, 2, 3))
  }
  h <- 1e-5
  reference <- (cdf(.16 + h) - cdf(.16 - h)) / (2 * h)
  log_density <- .split_log_density_combined(split, .16, .8^2, variance_scale = TRUE)
  expect_equal(exp(log_density), reference, tolerance = 1e-8)
})
