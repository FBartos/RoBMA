test_that("a variance ordinate uses the SD at the null", {
  x <- c(.2, .4, .7, 1.1, 1.3)
  branch <- .scalar_case("x", prior("uniform", list(0, 2)), rep(TRUE, length(x)), 1)
  target <- list(weights = c(x = -3), cases = list(branch), power = 2L, gate = "x")
  a <- list(draws = cbind(x = x))

  # At T = -3 X^2 = -.75, X = .5 and the absolute slope is 3.
  # The prior CDF 1 - sqrt(-t/3)/2 has derivative 1/6 here.
  point <- .point_evidence(a, target, -.75, FALSE, "normal", NULL, "x")
  posterior <- stats::dnorm(.5, mean(x), stats::sd(x)) / 3
  expect_equal(point$prior_density, 1 / 6)
  expect_equal(point$posterior_density, posterior)
  expect_equal(point$log_bf, log((1 / 6) / posterior))
})
