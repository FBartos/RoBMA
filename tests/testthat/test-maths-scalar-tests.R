test_that("a contrast conditional agrees with the full Gaussian posterior", {
  X <- cbind(b = 1, d = c(-1, .2, .7))
  y <- c(-.25, .5, .15)
  se <- c(.3, .4, .2)
  h <- c(1, .7, 2)
  w <- c(b = -.8, d = 1.3)
  design <- list(ids = colnames(X), matrix = X)
  priors <- list(b = prior("normal", list(.2, .7)), d = prior("normal", list(-.1, .45)))
  model <- structure(list(design = design, priors = priors, groups = c(b = "b", d = "d")),
                     class = "bt_model")
  draws <- cbind(b = c(.1, -.4, .6), d = c(.2, .8, -.3), tau = .25)
  a <- list(family = "normal", y = y, se = se, weights = h, multilevel = FALSE,
            design = design, model = model, draws = draws,
            fit = list(model = model, events = cbind(b = rep(TRUE, 3), d = TRUE)))

  # Condition a joint Normal by its observation covariance. With the
  # optimal direction the contrast is independent of the retained residual.
  V <- diag(c(.7, .45)^2)
  m <- c(.2, -.1)
  S <- X %*% V %*% t(X) + diag((se^2 + .25^2) / h)
  gain <- V %*% t(X) %*% solve(S)
  mu <- sum(w * (m + gain %*% (y - X %*% m)))
  sd <- sqrt(sum(w * ((V - gain %*% X %*% V) %*% w)))
  plan <- .ordinate_plan(a, w, 1:3, "qCMDE", at = .15)
  expect_equal(unname(plan$gaussian), cbind(rep(mu, 3), rep(sd, 3)), tolerance = 1e-10)
})

test_that("both estimators retain the active mass and original row denominator", {
  design <- list(ids = "b", matrix = matrix(1, 1, 1, dimnames = list(NULL, "b")))
  model <- structure(list(design = design, priors = list(b = prior("normal", list(0, 1))),
                          groups = c(b = "b")), class = "bt_model")
  rows <- seq_len(200L)
  keep <- rows %% 5L != 0L
  active <- rows %% 4L != 0L
  n <- sum(keep & active)
  # Likelihood N(.4 | b, 1) and prior N(0, 1) give N(.2, 1/2).
  b <- numeric(length(rows))
  b[keep & active] <- stats::qnorm((seq_len(n) - .5) / n, .2, sqrt(.5))
  a <- list(family = "normal", y = .4, se = 1, multilevel = FALSE, source = "example",
            design = design, model = model, draws = cbind(b = b, tau = 0), chain = rep(1L, 200),
            fit = list(model = model, events = cbind(b = active)))
  projection <- list(event = keep, atom = matrix(!active[keep]))
  target <- list(weights = c(b = -2))
  at <- .3
  x <- -2 * b[keep & active]
  post <- function(t) stats::dnorm(t, -.4, sqrt(2))
  ratio <- stats::dnorm(x, mean(x), stats::sd(x)) / post(x)
  for (method in c("qCMDE", "IWMDE")) {
    control <- .density_controls(method, list(samples = Inf))
    out <- .ordinate_result(a, target, projection, at, method, control, "contrast")
    terms <- if (method == "IWMDE") ratio else rep(1, n)
    expect_equal(out$density, sum(post(at) * terms) / sum(keep), tolerance = 1e-9)
    expect_equal(out$diagnostics$active_mass, n / sum(keep))
    expect_equal(out$diagnostics$max_weight_share, max(terms) / sum(terms))
    expect_equal(out$diagnostics$sampling_relative_mcse, 0)
  }
})

test_that("the share chart agrees with integration in the original fraction", {
  split <- list(id = "rho", reverse = TRUE, law = prior("beta", list(2, 3), list(.1, .9)))
  root <- prior("point", list(.8))
  rho <- seq(.12, .88, length.out = 24)
  design <- list(ids = "b", matrix = matrix(1, 2, 1))
  a <- list(family = "normal", y = c(.1, -.2), se = c(.3, .2), multilevel = TRUE,
            design = design, model = structure(list(design = design), class = "bt_model"),
            draws = cbind(b = 0, tau = .8, rho = rho, g = .6), cluster = c(1L, 1L),
            latent = list(laws = list(g = NULL), indices = list(gamma = 1L)))
  state <- .scalar_case("tau", root, rep(TRUE, length(rho)), 1, split = split)
  target <- list(cases = list(state), weights = c(within = 1), power = 1L)
  projected <- .scalar_projection(a, target, TRUE)
  expect_equal(projected$raw, .8 * sqrt(1 - rho))
  # Integrate over between-cluster rho with one retained cluster effect.
  joint <- function(r) {
    mu <- .8 * sqrt(r) * .6
    v <- .8^2 * (1 - r)
    stats::dbeta(r, 2, 3) * stats::dnorm(.1, mu, sqrt(.3^2 + v)) *
      stats::dnorm(-.2, mu, sqrt(.2^2 + v))
  }
  z <- stats::integrate(joint, .1, .9, rel.tol = 1e-11)$value
  for (variance in c(FALSE, TRUE)) {
    plan <- .scalar_plan(a, projected, seq_along(rho), "qCMDE", variance_scale = variance)
    at <- if (variance) .25 else .5
    # Differentiate the conditional CDF, avoiding the inverse Jacobian in the code.
    cdf <- function(x) {
      lower <- 1 - (if (variance) x else x^2) / .8^2
      stats::integrate(joint, lower, .9, rel.tol = 1e-11)$value / z
    }
    ref <- (cdf(at + 1e-5) - cdf(at - 1e-5)) / 2e-5
    out <- BayesTools::bt_ordinate(plan, at, control = list(samples = Inf))
    expect_equal(out$values, ref, tolerance = 2e-6)
  }
})

test_that("a finite zero limit comes from the unique order-one factor", {
  # T ~ Gamma(3, 2), U ~ Uniform, V ~ Beta(2, 1). The CDF of U V is
  # 2x - x^2 on [0,1]. Integrate over T for the variance T^2 U V.
  state <- .scalar_case("tau", prior("gamma", list(3, 2)), TRUE, 1,
                        split = list(law = prior("beta", list(1, 1)), reverse = FALSE))
  state$secondary <- list(law = prior("beta", list(2, 1)), reverse = FALSE)
  slope <- function(x) {
    f <- function(t) (2 - x / t^2) * stats::dgamma(t, 3, 2) / t^2
    stats::pgamma(sqrt(x), 3, 2) / x +
      stats::integrate(f, sqrt(x), Inf, rel.tol = 1e-10)$value
  }
  # Cancel the leading square-root error in F(x)/x.
  limit <- 2 * slope(1e-7) - slope(4e-7)
  expect_equal(.multi_split_zero_density(state, 2L), limit, tolerance = 1e-5)
  expect_identical(.select_varying_split(state, 0, TRUE), 1L)
  expect_identical(.select_varying_split(state, .1, TRUE), 0L)

  # A second branch contributes an atom, whose mass survives sign reversal.
  spike <- .scalar_case("tau", prior("point", list(0)), FALSE, .5, include = FALSE)
  target <- list(cases = list(state, spike), weights = c(tau = -2), power = 2L)
  p <- .scalar_prior(target, 0, conditional = FALSE)
  expect_equal(p$atom, 1 / 3)
  expect_equal(p$below, 2 / 3)
  expect_equal(p$density, limit / 3, tolerance = 1e-5)
  expect_equal(.law_variance_zero_density(prior("gamma", list(2, 3)), 2),
               9 / 8, tolerance = 1e-6)
})

test_that("a random log shift keeps the finite variance density at zero", {
  # V = T^2 exp(2 S) with T ~ Gamma(2, 6), S = 0 or S ~ N(.1, .4^2), equally likely.
  law <- prior("gamma", list(2, 6))
  state <- list(law = law, slope = 1, shift = 0, rows = TRUE, probability = 1, include = TRUE,
                scale_shift = list(prior = data.frame(mean = c(0, .1), sd = c(0, .4), probability = c(.5, .5))))
  target <- list(weights = c(tau2 = 1), cases = list(state), power = 2L)
  slope <- function(v) {
    f <- function(s) stats::pgamma(sqrt(v) * exp(-s), 2, 6) * stats::dnorm(s, .1, .4)
    (stats::pgamma(sqrt(v), 2, 6) + stats::integrate(f, -4, 4, rel.tol = 1e-11)$value) / (2 * v)
  }
  # Cancel the leading square-root error in F(v)/v.
  limit <- 2 * slope(1e-9) - slope(4e-9)
  p <- .scalar_prior(target, 0, FALSE)
  expect_equal(p$density, limit, tolerance = 1e-5)
  expect_equal(p$atom, 0)
  # An SD density that is positive at zero gives an unbounded variance density.
  target$cases[[1L]]$law <- prior("normal", list(0, 1), list(0, Inf))
  expect_identical(.scalar_prior(target, 0, FALSE)$density, Inf)
  target$cases[[1L]]$law <- prior("gamma", list(3, 6))
  expect_equal(.scalar_prior(target, 0, FALSE)$density, 0)
})

test_that("beta-prime shares and shifted inverse-moment SDs keep their density at zero", {
  # tau * sqrt(U) with U beta-prime(1/2, 1) up to one has the CDF sqrt(2) y / sqrt(tau^2 + y^2).
  share <- prior("betaprime", list(1/2, 1, 1), list(0, 1))
  y <- c(0, .001, .1)
  exact <- sqrt(2) * .4^2 / (.4^2 + y^2)^1.5
  expect_equal(exp(.split_log_density_combined(list(law = share, reverse = FALSE), y, rep(.4, 3))), exact, tolerance = 1e-6)
  zero <- .split_zero_asymptotic(list(law = share, reverse = FALSE))
  expect_equal(zero, list(order = 1/2, coeff = exact[1] * .4 / 2), tolerance = 1e-6)
  other <- prior("betaprime", list(1.5, 2, .3), list(0, 1))
  expect_equal(.split_log_density_combined(list(law = other, reverse = FALSE), .2, .5, TRUE), BayesTools::bt_log_density(other, .4) - log(.5))

  # The density of T sqrt(U) at zero is twice the one of T for a uniform U.
  shifted <- prior("invmoment", list(location = .5, mode = .25, df = 3), list(0, Inf))
  expect_identical(BayesTools::bt_zero_order(shifted), 1)
  expect_identical(BayesTools::bt_zero_order(prior("invmoment", list(location = 0, mode = .25, df = 3), list(0, Inf))), Inf)
  expect_identical(.law_variance_zero_density(shifted), Inf)

  # The variance T^2 (1 - U) of a prior of U that vanishes at one
  one <- prior("invmoment", list(location = 1, mode = .25, df = 3), list(0, 1))
  state <- list(fixed = FALSE, law = prior("gamma", list(2, 2)), slope = 1, shift = 0, split = list(law = one, reverse = TRUE))
  inverse <- stats::integrate(function(u) exp(BayesTools::bt_log_density(one, u)) / (1 - u), 0, 1, rel.tol = 1e-9)$value
  expect_equal(.split_zero_density(state, 2L), 2 * inverse, tolerance = 1e-5)
})

test_that("refusals name the operation and its remedy", {
  refusal <- function(expr) tryCatch(expr, error = function(e) list(conditionMessage(e), class(e)[1:2]))
  classes <- c("RoBMA_unavailable", "RoBMA_error")
  expect_identical(refusal(.no_dots(one = 1, two = 2)), list("Additional arguments one, two is not supported.", classes))
  expect_identical(refusal(.unsupported("A funnel", "Use sampling_bias = FALSE.")), list("A funnel is not supported. Use sampling_bias = FALSE.", classes))
})
