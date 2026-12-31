test_that("both correlation roots and the inverse share recover the dense covariance", {
  original <- function(u, r, shift) {
    D <- diag(sqrt(c(u, 1 - u)))
    R <- matrix(c(1, r, r, 1), 2)
    B <- rbind(c(1, shift), c(0, 1))
    stats::cov2cor(B %*% D %*% R %*% D %*% t(B))[1, 2]
  }
  derivative <- function(f, x) (f(x + 1e-6) - f(x - 1e-6)) / 2e-6
  u <- .2
  for (shift in c(-.8, .8)) {
    y <- sign(shift) * .9
    f <- function(r) original(u, r, shift)
    t <- shift * sqrt((1 - u) / u)
    for (up in c(FALSE, TRUE)) {
      interval <- if (up) c(-1/t, sign(shift)) else c(-sign(shift), -1/t)
      r <- stats::uniroot(function(x) f(x) - y, sort(interval), tol = 1e-12)$root
      root <- .correlation_root(y, t, up)
      expect_equal(root$value, r, tolerance = 1e-9)
      expect_equal(exp(root$log_jacobian), 1 / abs(derivative(f, r)), tolerance = 1e-6)
      inv <- .rotation_inverse(y, r, shift)
      expect_equal(inv$value, u, tolerance = 1e-9)
      g <- function(v) original(v, r, shift)
      expect_equal(exp(inv$log_jacobian), 1 / abs(derivative(g, u)), tolerance = 1e-6)
    }
  }
})

test_that("projected variance has the second moment of the dense quadratic form", {
  w <- c(.6, -.8)
  # Independent uniform share and correlation. A two-point Gauss rule
  # integrates the squared quadratic form in r exactly.
  second <- function(u) {
    D <- diag(sqrt(c(u, 1 - u)))
    mean(vapply(c(-1, 1) / sqrt(3), function(r) {
      R <- matrix(c(1, r, r, 1), 2)
      drop(w %*% D %*% R %*% D %*% w)^2
    }, 0))
  }
  ref <- stats::integrate(Vectorize(second), 0, 1, rel.tol = 1e-10)$value
  law <- list(a = w[1], b = w[2], share = prior("beta", list(1, 1)),
              correlation = prior("uniform", list(-1, 1)))
  got <- stats::integrate(function(q) q^2 * .direction_density(law, q),
                          0, 1, rel.tol = 1e-8)$value
  expect_equal(got, ref, tolerance = 1e-7)
})

test_that("nested SD probabilities agree with integrating independent fractions", {
  # Y = 2 sqrt(U V), U uniform, V beta(3, 1). Integrate U first.
  x <- .8
  low <- (x / 2)^2
  cdf <- low^3 + stats::integrate(function(v) 3*v^2 * low/v, low, 1)$value
  pdf <- stats::integrate(function(v) 3*v^2 * x/(2*v), low, 1)$value
  s <- list(shift = 2, slope = 0, split = list(law = prior("uniform", list(0, 1)), reverse = FALSE),
            secondary = list(law = prior("beta", list(3, 1)), reverse = FALSE))
  shapes <- list(alpha = c(1, 3), beta = c(1, 1))
  got <- .beta_product_probability(s, shapes, x)
  fallback <- .secondary_probability(s, x)
  for (p in list(got, fallback)) {
    expect_equal(p$below, cdf, tolerance = 1e-6)
    expect_equal(p$above, 1 - cdf, tolerance = 1e-6)
    expect_equal(p$density, pdf, tolerance = 1e-6)
  }
  # Now let T be uniform on [1,2]. Integrate over T using the CDF
  # of the product of two uniforms, z (1 - log z).
  s$law <- prior("uniform", list(1, 2))
  s$shift <- 0
  s$slope <- 1
  s$secondary <- s$split
  shapes$alpha <- c(1, 1)
  ref <- function(y) stats::integrate(function(t) {
    z <- (y/t)^2
    z * (1 - log(z))
  }, 1, 2)$value
  p <- .beta_product_probability(s, shapes, x)
  expect_equal(p$below, ref(x), tolerance = 1e-6)
  expect_equal(p$density, (ref(x + 1e-5) - ref(x - 1e-5))/2e-5, tolerance = 1e-6)
  expect_equal(.beta_product_scale_upper_density(prior("beta", list(.5, 1)), -1, 2, 1, .5),
               pi/4, tolerance = 1e-10)
})

test_that("a replaced share preserves outside and within-group variance", {
  ids <- c("a", "b", "c")
  sticks <- matrix(c(.2, .5, .25), 1, dimnames = list(NULL, ids))
  split <- .allocation_share(list(ids = ids, alpha = 1:4, order = 1:4), c(2, 4), 2:4)
  changed <- .replace_share(sticks, 1, split, .35)
  # Original components .2, .4, .1, .3. Only .8 is reallocated.
  a <- changed[1, 1]
  b <- (1-a) * changed[1, 2]
  c3 <- (1-a-b) * changed[1, 3]
  expect_equal(unname(c(a, b, c3, 1-a-b-c3)), c(.2, .16, .52, .12))
  expect_equal(split$law$parameters$alpha, 6)
  expect_equal(split$law$parameters$beta, 3)
})

test_that("log slope and random coefficient projections integrate their defining laws", {
  # Condition on the uniform root, leaving a lognormal distribution.
  x <- .7
  p <- .scale_shift_law_prob(prior("uniform", list(.3, 1.3)), -.2, .4, x)
  ref <- function(fun) stats::integrate(function(t) fun(x, log(t) - .2, .4), .3, 1.3)$value
  expect_equal(p[["below"]], ref(stats::plnorm), tolerance = 1e-7)
  expect_equal(p[["density"]], ref(stats::dlnorm), tolerance = 1e-7)
  a <- list(priors = list(a = prior("normal", list(.2, .4)), b = prior("normal", list(.1, .7)),
                          s = prior("uniform", list(1, 2))))
  law <- .dynamic_prior(a, c(a = 2, b = -1), c(b = "s"))
  # At fixed B the product S B is uniform between B and 2 B.
  at_b <- function(b) {
    y <- stats::pnorm(x + 2*b, .4, .8) - stats::pnorm(x + b, .4, .8)
    ifelse(b == 0, stats::dnorm(x, .4, .8), y/b) * stats::dnorm(b, .1, .7)
  }
  expected <- stats::integrate(at_b, -Inf, Inf, rel.tol = 1e-9)$value
  expect_equal(.prior_pdf(law, x), expected, tolerance = 1e-7)
})

test_that("the displayed curve retains its continuous mass under exponentiation", {
  smooth <- list(.prior_component(prior("normal", list(0, 1)), .3, -2),
                 .prior_component(prior("normal", list(0, 2)), .4))
  parts <- c(smooth, list(.prior_component(prior("point", list(0)), .3)))
  out <- .prior_density_parts(parts, "x", 51L, "exp", c(-2, 2))
  expect_equal(out$curves$y, .7 * stats::dlnorm(out$curves$x, 0, 2))
  expect_equal(out$spikes$mass, .3)
  expect_equal(out$spikes$x, 1)
  q <- .prior_quantiles_of(smooth, "x", seq(-9, 9, by = .001))
  expect_equal(q$q75, stats::qnorm(.75, 0, 2), tolerance = 1e-6)
})

test_that("restricted shares and correlations keep the density of a projected variance", {
  for (w in list(c(.6, .8), c(.6, -.8), c(1, 1) / sqrt(2))) for (correlation in list(c(-.3, .4), c(.2, 1), c(-1, 0))) for (share in list(c(0, 1), c(.1, .7))) {
    law <- list(a = w[1], b = w[2], share = prior("beta", list(2, 3), as.list(share)),
                correlation = prior("uniform", as.list(correlation)))
    # Given the share, the variance is linear in the correlation.
    below <- function(q) stats::integrate(function(u) {
      slope <- 2 * w[1] * w[2] * sqrt(u * (1 - u))
      r <- (q - w[1]^2 * u - w[2]^2 * (1 - u)) / slope
      p <- stats::punif(r, correlation[1], correlation[2])
      ifelse(slope > 0, p, 1 - p) * exp(BayesTools::bt_log_density(law$share, u))
    }, share[1], share[2], rel.tol = 1e-10, subdivisions = 2000L)$value
    q <- c(.2, .37, .55, .8)
    exact <- vapply(q, function(x) (below(x + 1e-4) - below(x - 1e-4)) / 2e-4, 0)
    expect_lt(max(abs(.direction_density(law, q) - exact)), .003)
  }
})

test_that("a projected variance has a density where the bounds of the correlation give one position", {
  # Direction and value at which both bounds are reached at a share of zero or one
  law <- list(a = -.5 / sqrt(1.25), b = 1 / sqrt(1.25), share = prior("beta", list(1, 1)), correlation = prior("uniform", list(-.3, .4)))
  q <- c(law$a^2, law$b^2)
  near <- (.direction_density(law, q - 1e-7) + .direction_density(law, q + 1e-7)) / 2
  expect_equal(expect_no_warning(.direction_density(law, q)), near, tolerance = 1e-3)
  # One bound of the share
  law <- list(a = .6, b = .8, share = prior("beta", list(2, 3), list(0, .7)), correlation = prior("uniform", list(-1, 1)))
  q <- c(.21, .42, .76)
  expect_equal(.direction_density(law, q), vapply(q, function(q) .direction_density(law, q), 0))
})

test_that("an allocated SD keeps its density near zero for other laws of the share", {
  shares <- list(prior("betaprime", list(1/2, 1, 1), list(0, 1)), prior("gamma", list(2, 3), list(0, 1)), prior("beta", list(2, 3), list(.1, .7)),
                 prior("normal", list(.5, .2), list(0, 1)))
  totals <- list(prior("uniform", list(.2, .6)), prior("gamma", list(2, 2)), prior("normal", list(0, .5), list(0, Inf)), prior("lognormal", list(-1, .5)))
  pdf <- function(law, x) exp(BayesTools::bt_log_density(law, x))
  for (share in shares) for (total in totals) {
    law <- .allocated_sd(list(.prior_component(total, 1)), share)[[1L]]$law
    y <- c(.001, .02, .3, .55)
    # Over the square root of the share
    range <- sqrt(c(share$lower, share$upper))
    exact <- vapply(y, function(y) {
      breaks <- sort(unique(c(range, pmin(range[2L], pmax(range[1L], c(y / c(.6, .2), y * 4^(-3:6)))))))
      sum(vapply(seq_along(breaks)[-1L], function(i) stats::integrate(function(s) pdf(total, y / s) * 2 * pdf(share, s^2), breaks[i - 1L], breaks[i],
                                                                        rel.tol = 1e-9, subdivisions = 1000L)$value, 0))
    }, 0)
    expect_lt(max(abs(.prior_pdf(law, y) - exact) / pmax(1, exact)), 1e-4)
  }
  law <- .allocated_sd(list(.prior_component(totals[[1L]], 1)), shares[[1L]])[[1L]]$law
  expect_equal(.prior_pdf(law, 0), sqrt(2) * log(3) / .4, tolerance = 1e-6)
  # A narrow share, and one with a pole at one: (1 - U)^b is uniform for U ~ beta(1, b)
  law <- .allocated_sd(list(.prior_component(totals[[1L]], 1)), prior("normal", list(.5, .01), list(0, 1)))[[1L]]$law
  exact <- stats::integrate(function(z) stats::dnorm(z) / sqrt(.5 + .01 * z), -10, 10, rel.tol = 1e-10)$value / .4
  expect_equal(.prior_pdf(law, c(.208, .3, .4)), rep(exact, 3L), tolerance = 1e-5)
  law <- .allocated_sd(list(.prior_component(totals[[1L]], 1)), prior("beta", list(1, .1), list(.1, 1)))[[1L]]$law
  exact <- stats::integrate(function(v) 1 / sqrt(1 - v^10), 0, .75^.1, rel.tol = 1e-10)$value / (.4 * .9^.1)
  expect_equal(.prior_pdf(law, .3), exact, tolerance = 1e-5)
  # The upper bound with poles of both laws: a finite limit (3 pi / (4 sqrt(2)) without the truncation) or none
  for (b in c(.5, .3)) {
    part <- .allocated_sd(list(.prior_component(prior("beta", list(2, b)), 1)), prior("beta", list(1, .5), list(.1, 1)))[[1L]]
    expect_equal(part$law$upper, 1)
    expect_equal(.prior_pdf(part$law, 1), if (b == .5) 3 * pi / (4 * sqrt(1.8)) else Inf)
    expect_equal(.prior_pdf(part$law, 1 - 1e-6), if (b == .5) 3 * pi / (4 * sqrt(1.8)) else .prior_pdf(part$law, 1 - 1e-7) * 10^-.2, tolerance = 1e-3)
    expect_identical(part$law$singular_upper, b == .3)
  }
  # A bound of the share below one
  part <- .allocated_sd(list(.prior_component(prior("beta", list(2, .4), list(0, 1)), 1)), prior("beta", list(2, 3), list(.1, .7)))[[1L]]
  expect_equal(part$law$upper, sqrt(.7))
  expect_equal(.prior_pdf(part$law, sqrt(.7)), 0)
  # A pole of the share at zero with an unbounded total
  law <- .allocated_sd(list(.prior_component(prior("cauchy", list(0, .5), list(0, Inf)), 1)), prior("beta", list(.1, .1), list(0, .95)))[[1L]]$law
  expect_true(all(is.finite(.prior_pdf(law, c(1e-5, .01, 1, 100)))))
})
