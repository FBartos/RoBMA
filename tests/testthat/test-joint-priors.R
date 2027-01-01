test_that("a centered Student factor and its continuous fallback use matching marginal scales", {
  d <- data.frame(y = 1:9/10, se = .25, g = factor(rep(letters[1:3], 3)), x = 1:9)
  law <- prior_factor("mt", list(0, .35, 4), contrast = "orthonormal")
  h <- brma(yi = y, sei = se, data = d, mods = ~g+x, measure = "SMD",
            prior_mods = law, rescale_priors = 2, only_priors = TRUE)
  a <- .analysis(h, allow_prior = TRUE)
  expect_equal(a$priors$mu_x$parameters, list(location = 0, scale = .7, df = 4))
  expect_length(a$model$structured$globals, 1)
  curve <- prepare_plot(h, "prior", "g")$payload$curves
  scale <- .7 * sqrt(2/3)
  expect_lt(max(abs(curve$y - stats::dt(curve$x / scale, 4) / scale)), 1e-5)
  result <- prepare_plot(h, "prior", "mu", output_measure = "OR", transform = "EXP")$payload$curves
  z <- log(result$x) * sqrt(3) / pi
  expect_lt(max(abs(result$y - stats::dnorm(z, sd = sqrt(2)) * sqrt(3) / pi / result$x)), 1e-5)
})

test_that("structured scale and location declarations bind distinct owners", {
  d <- data.frame(y = 1:12/20, se = .2, x = 1:12, g = factor(rep(letters[1:3], 4)))
  group <- prior_regularized("ridge", .2)
  f <- brma(yi = y, sei = se, data = d, mods = ~x + g, scale = ~x + g,
            prior_mods = group, prior_scale = list(shrink = group), rescale_priors = 2, measure = "SMD",
            chains = 2L, sample = 250L, burnin = 100L, adapt = 1500L, seed = 98L,
            silent = TRUE, convergence_checks = NULL)
  a <- .analysis(f)
  expect_length(a$model$structured$globals, 2L)
  curve <- prepare_plot(f, "prior", "x", component = "scale")$payload$curves
  expect_lt(max(abs(curve$y - stats::dnorm(curve$x, sd = .4))), 1e-5)
  z <- as.matrix(as_draws_matrix(f, standardized_coefficients = TRUE))
  prediction <- as.matrix(predict(f, type = "terms.scale"))
  X <- stats::model.matrix(~x+g, transform(d, x = as.numeric(scale(x))))
  eta <- z[, c("log_tau_intercept", "log_tau_x", "log_tau_g[b]", "log_tau_g[c]")] %*% t(X)
  expect_lt(max(abs(prediction - exp(eta))), 1e-5)
  expect_warning(repaired <- brma(yi = y, sei = se, data = d, scale = ~0 + x,
                                  measure = "SMD", only_priors = TRUE), "Intercept cannot be omitted")
  expect_equal(.analysis(repaired, allow_prior = TRUE)$scale$terms, c("intercept", "x"))
})

test_that("the prior law uses both independent regularization pools in a mixture", {
  d <- data.frame(y = 1:9/10, se = .2, x = 1:9, z = rep(1:3, 3))
  h <- BMA(yi = y, sei = se, data = d, measure = "SMD", mods = ~x + z,
           prior_mods = list(pool = prior_regularized("ridge", .5)),
           prior_mods_null = list(pool = prior_regularized("ridge", .1)), only_priors = TRUE)
  p <- prepare_plot(h, "prior", "x")$payload
  expected <- (stats::dnorm(p$curves$x, sd = .5) + stats::dnorm(p$curves$x, sd = .1)) / 2
  expect_lt(max(abs(p$curves$y - expected)), 1e-5)
  expect_null(p$spikes)
})

test_that("formula products use fitted multipliers on prediction and centering", {
  d <- data.frame(y = c(5, 5, 5), x = c(10,20,30), se = 1)
  slope <- prior("point", list(2))
  attr(slope, "multiply_by") <- "tau"
  fit <- brma(yi = y, sei = se, data = d, mods = ~x, prior_effect = prior("point", list(5)),
              prior_mods = list(x = slope), prior_heterogeneity = prior("normal", list(0,1), list(0, Inf)),
              measure = "GEN", sample = 600L, chains = 2L, adapt = 1000L, burnin = 200L, seed = 281L,
              silent = TRUE, convergence_checks = NULL)
  tau <- as.numeric(as_draws_matrix(fit)[, "tau"])
  values <- 5 + outer(2*tau, c(-1,0,1))
  expect_lt(max(abs(as.matrix(predict(fit, type = "terms")) - values)), 1e-5)
  expect_lt(max(abs(log_lik(fit) - stats::dnorm(5, values, sqrt(1 + tau^2), log = TRUE))), 1e-5)
  estimates <- summary(fit, include_mcmc_diagnostics = FALSE)$estimates_mods
  expect_equal(estimates["x","Mean"], .2)
  expect_equal(estimates["intercept","Mean"], mean(5 - 4*tau), tolerance = 1e-5)
  curve <- prepare_plot(fit, "prior", "mu", standardized_coefficients = FALSE)$payload$curves
  expect_lt(max(abs(curve$y - .5 * stats::dnorm((curve$x-5) / 4))), 1e-5)
})

test_that("ordered intermediate priors integrate over the declared simplex law", {
  d <- data.frame(g = ordered(rep(letters[1:3], 3)), y = 1:9/10, se = .25)
  h <- brma(yi = y, sei = se, data = d, mods = ~g, measure = "SMD", only_priors = TRUE,
            prior_mods = prior_ordered(prior("normal", list(0,1))))
  p <- prepare_plot(h, "prior", "g", n_points = 9L, prior_range = c(.1,.9))$payload
  curve <- subset(p$curves, group == "g[b]")
  expected <- vapply(curve$x, function(x) {
    stats::integrate(function(s) stats::dnorm(x / s) / s, 0, 1, rel.tol = 1e-10)$value
  }, 0)
  expect_true(nrow(curve) > 0L)
  expect_lt(max(abs(curve$y - expected)), 1e-5)
})

test_that("variance shares and independent weights have direct prior measures", {
  d <- data.frame(y = 1:9/10, x = 1:9, id = rep(1:3, each = 3))
  h <- brma.mv(yi = y, V = diag(.04, 9L), data = d, measure = "SMD",
               random = ~1 + x | id, prior_heterogeneity = prior("point", list(.3)),
               only_priors = TRUE)
  p <- prepare_plot(h, "prior", "tau(x)", component = "random")$payload
  expect_lt(max(abs(p$curves$y - p$curves$x / .3^2)), 1e-5)
  expect_equal(prepare_plot(h, "prior", "rho")$payload$curves$y, rep(.5,1000L))
  law <- prior_weightfunction("one-sided", .025, wf_independent(prior("normal", list(0, .4)), "log_omega"))
  plot <- prepare_plot(law, "prior")$payload
  expect_equal(plot$line$y, rep(c(1, exp(.4^2/2)), each = 2L))
  expect_equal(c(plot$line$low[3L], plot$line$high[3L]), stats::qlnorm(c(.025,.975), 0,.4))
})

test_that("a gate tree normalizes variance fractions on the defined population", {
  d <- data.frame(y = 1:12/20, se = .25, g = factor(rep(letters[1:3], 4L)), id = rep(1:4, each = 3),
                  observation = 1:12)
  h <- BMA.mv(yi = y, V = diag(.25^2, 12L), data = d, measure = "SMD",
              random = list(~1|id, ~1|observation, ~1|g), only_priors = TRUE)
  total <- prepare_plot(h, "prior", "tau_total", n_points = 50L)$payload
  block <- prepare_plot(h, "prior", "id: tau", n_points = 50L)$payload
  share <- prepare_plot(h, "prior", "tau2_prop(id)", n_points = 50L)$payload
  expect_equal(total$spikes$mass, 1/8)
  expect_equal(block$spikes$mass, .5)
  # Excluding the all-off state leaves seven equiprobable events.
  # Three exclude id, one includes only id, and three split with others.
  expect_equal(share$spikes$mass[match(c(0,1),share$spikes$x)], c(3,1) / 7)
  expect_lt(max(abs(share$curves$y - (2 + 2*(1-share$curves$x)) / 7)), 1e-5)
  given <- prepare_plot(h, "prior", "tau2_prop(id)", conditional = TRUE)$payload
  expect_null(given$spikes)
  # Conditioning on the three equiprobable non-degenerate split states
  # (id with observation, id with g, or all three) averages Beta(1, 1), Beta(1, 1), and Beta(1, 2).
  expect_lt(max(abs(given$curves$y - (2 + 2 * (1 - given$curves$x)) / 3)), 1e-5)
})

test_that("original log-SD shifts use the correct distribution on both scales", {
  d <- data.frame(y = 1:9/10, se = .2, x = 1:9)
  h <- brma(yi = y, sei = se, data = d, scale = ~x, measure = "SMD", only_priors = TRUE,
            prior_heterogeneity = prior("point", list(.25)), prior_scale = prior("normal", list(0, .3)))
  shift <- mean(d$x) / stats::sd(d$x) * .3
  logged <- prepare_plot(h, "prior", "log_tau_intercept", standardized_coefficients = FALSE)$payload
  natural <- prepare_plot(h, "prior", "exp(intercept)", standardized_coefficients = FALSE)$payload
  expect_lt(max(abs(logged$curves$y - stats::dnorm(logged$curves$x, log(.25), shift))), 1e-5)
  expect_lt(max(abs(natural$curves$y - stats::dlnorm(natural$curves$x, log(.25), shift))), 1e-5)
  expect_equal(prepare_plot(h,"prior","log_tau_intercept")$payload$spikes$x, log(.25))
})

test_that("a mixed interaction preserves each declared axis", {
  d <- expand.grid(f = factor(LETTERS[1:3]), h = factor(letters[1:3]))
  d$y <- 1:9/10
  d$se <- .2
  laws <- list(f = prior_factor("mnormal", list(0, 1), contrast = "orthonormal"),
               h = prior_factor("normal", list(0, 1), contrast = "treatment"),
               pool = prior_regularized("lasso", .4, terms = "f:h"))
  h <- BMA(yi = y, sei = se, data = d, measure = "SMD", mods = ~f*h, prior_mods = laws,
           only_priors = TRUE)
  a <- .analysis(h, allow_prior = TRUE)
  expect_equal(a$design$contrast, c(f = "orthonormal", h = "treatment"))
  expect_equal(vapply(a$model$structured$units, function(u) length(u$ids), 1L), c(2L, 2L))
  laws$pool <- prior_regularized("lasso", .4, terms = "f:h", contrast = "treatment")
  expect_error(BMA(yi = y, sei = se, data = d, measure = "SMD", mods = ~f*h, prior_mods = laws,
                   only_priors = TRUE), class = "BayesTools_formula_transform_unavailable")
})

test_that("a random variance uses the SD Jacobian and a rotated correlation has the correct density", {
  d <- data.frame(y = 1:9/10, x = 1:9, id = rep(1:3, each = 3))
  h <- brma.mv(yi = y, V = diag(.04, 9L), data = d, measure = "SMD",
               random = ~1 + x | id, only_priors = TRUE)
  p <- prepare_plot(h, "prior", "tau2_common", prior_range = c(.02, .5), n_points = 10L)$payload
  expected <- stats::dnorm(sqrt(p$curves$x), sd = sqrt(2)/4) / sqrt(p$curves$x)
  expect_lt(max(abs(p$curves$y - expected)), 1e-5)
  rotated <- prepare_plot(h, "prior", "rho(intercept,x)", standardized_coefficients = FALSE,
                          n_points = 5L, prior_range = c(-.7,.7))$payload$curves
  # The fitted correlation and first variance share are uniform. At a fixed
  # original-unit threshold, integrate the eligible interval of shares first.
  cdf <- function(x) {
    b <- -mean(d$x) / stats::sd(d$x)
    integrand <- function(r) {
      u <- (x * sqrt((1-r^2) / (1-x^2)) - r) / b
      1 / (1 + u^2)
    }
    (1+x + stats::integrate(integrand, x, 1, rel.tol = 1e-9)$value) / 2
  }
  difference <- vapply(rotated$x, function(x) (cdf(x+1e-5) - cdf(x-1e-5)) / 2e-5, 0)
  expect_lt(max(abs(rotated$y - difference)), 1e-5)
})

test_that("a null allocation law survives conditioning on the block SD", {
  d <- data.frame(y = 1:6/10, id = rep(1:3,each = 2L), obs = 1:6)
  h <- BMA(yi = y, sei = rep(.2, 6), data = d, measure = "SMD",
              cluster = id, only_priors = TRUE, prior_heterogeneity_null = NULL,
              prior_heterogeneity = prior("point", list(.3)),
              prior_heterogeneity_allocation = prior("beta", list(1,1)),
              prior_heterogeneity_allocation_null = prior("point", list(0)))
  p <- prepare_plot(h, "prior", "tau(between)", conditional = TRUE)$payload
  expect_equal(p$spikes$x, 0)
  expect_equal(p$spikes$mass, .5)
  expect_lt(max(abs(p$curves$y - p$curves$x / .3^2)), 1e-5)
  independent <- BMA.mv(yi = y, V = diag(.04, 6), data = d, measure = "SMD",
                        random = list(~1|id, ~1|obs), only_priors = TRUE)
  q <- prepare_plot(independent, "prior", "tau2_prop(obs)", conditional = TRUE)$payload
  expect_null(q$spikes)
  expect_lt(max(abs(q$curves$y - 1)), 1e-5)
})
