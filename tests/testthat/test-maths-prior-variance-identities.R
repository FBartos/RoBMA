test_that("a positive correlation reduces variance for opposite signs", {
  law <- list(a = 1 / sqrt(2), b = -1 / sqrt(2),
              share = prior("uniform", list(0, 1)),
              correlation = prior("point", list(.5)))
  # Q = (1 - sqrt(U (1-U))) / 2. At .3 both roots (.2, .8)
  # have absolute derivative 3/8. No share gives Q above .5.
  expect_equal(.direction_density(law, c(.3, .7)), c(16 / 3, 0))
})

test_that("a negative display multiplier reverses a noncentral normal", {
  # Both source components become N(-2, 4) before exponentiation.
  parts <- list(.prior_component(prior("normal", list(1, 1)), .3, -2),
                .prior_component(prior("normal", list(-2, 2)), .4))
  out <- .prior_density_parts(parts, "x", 9L, "exp", c(-4, 0))
  expect_equal(out$curves$y, .7 * stats::dlnorm(out$curves$x, -2, 2))
  q <- .prior_quantiles_of(parts, "x", seq(-12, 8, by = .001))
  expect_equal(q$q75, stats::qnorm(.75, -2, 2), tolerance = 1e-6)
})

test_that("a fixed root and two fractions give the closed form tails and density", {
  # For X = 2 sqrt(U V), condition on uniform U and use F_V(v) = v^3.
  # F_X(x) = l + integral from l to 1 of (l/u)^3 du = (3l-l^3)/2,
  # l = x^2/4. At x = 1 this gives 47/128 and derivative 45/64.
  state <- list(shift = 2, slope = 0,
                split = list(law = prior("uniform", list(0, 1)), reverse = FALSE),
                secondary = list(law = prior("beta", list(3, 1)), reverse = FALSE))
  p <- .secondary_probability(state, 1)
  expect_equal(c(p$below, p$above, p$density), c(47 / 128, 81 / 128, 45 / 64),
               tolerance = 1e-7)
})
