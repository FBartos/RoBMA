.average_data <- function() {
  data.frame(y = c(.18, .34, -.22, -.08, .27, .11, -.05, .16),
             se = c(.13, .2, .15, .17, .14, .21, .19, .12),
             arm = factor(rep(letters[1:2], 4)), study = rep(1:4, each = 2L),
             site = rep(1:2, each = 4L), row = 1:8)
}

.average_fit <- function(..., sample = 35L, chains = 1L, seed = 62041L) {
  RoBMA(yi = y, sei = se, cluster = study, data = .average_data(), measure = "SMD",
        sample = sample, chains = chains, adapt = 100L, burnin = 150L, seed = seed,
        effect_direction = "negative", parallel = FALSE, silent = TRUE, convergence_checks = NULL, ...)
}

test_that("a Gaussian average requires independent gates and the declared scale and slopes", {
  plan <- function(...) .average_fit(...)$analysis$model$sampler_plan_spec$average
  expect_identical(plan()$type, "cluster")
  expect_null(plan(model_type = "PP"))
  expect_null(plan(prior_effect = prior("normal", list(.05, .3))))
  expect_null(plan(prior_effect = prior("normal", list(0, .3), prior_weights = 2)))
  expect_null(plan(prior_heterogeneity = prior("cauchy", list(0, .3), list(0, Inf))))
  expect_null(plan(prior_heterogeneity_allocation = prior("beta", list(1, 2))))
  bias <- .psma(1, "PSMA")
  bias[[7L]] <- prior_PET("normal", list(0, 1))
  expect_null(plan(prior_bias = bias))
  previous <- RoBMA.options()[c("sampler.joint", "sampler.blocks", "sampler.probabilities")]
  on.exit(do.call(RoBMA.options, previous), add = TRUE)
  RoBMA.options(sampler.joint = "off")
  expect_null(plan())
  RoBMA.options(sampler.joint = "auto", sampler.blocks = FALSE)
  expect_null(plan())
  RoBMA.options(sampler.blocks = TRUE, sampler.probabilities = "mu_indicator")
  expect_null(plan())
})

test_that("the Gaussian update checks the grouping and covariance structure", {
  d <- .average_data()
  run <- function(random, ..., data = d, V = diag(data$se^2)) {
    fit <- RoBMA.mv(yi = y, V = V, random = random, data = data, measure = "SMD",
                    chains = 1L, sample = 30L, adapt = 100L, burnin = 40L,
                    seed = 18361L, silent = TRUE, convergence_checks = NULL, ...)
    fit$analysis$model$sampler_plan_spec$average
  }
  fixed <- function(r) prior_random(covariance = random_covariance(cor = prior("point", list(r)), cor_scale = "cor"))
  cs <- ~ cs(arm | study)
  expect_identical(run(cs, prior_heterogeneity = fixed(.5))$type, "fixed")
  expect_null(run(cs, prior_heterogeneity = fixed(.4)))
  expect_identical(run(~ us(arm | study))$type, "correlation")
  pair <- list(cs, ~ cs(arm | site))
  expect_identical(run(pair, prior_heterogeneity = fixed(.5))$type, "nested")
  crossed <- d
  crossed$site <- rep(c(1L, 2L, 2L, 1L), 2L)
  expect_null(run(pair, prior_heterogeneity = fixed(.5), data = crossed))
  expect_identical(run(list(~ 1 | study, ~ 1 | row))$type, "split")
  expect_identical(run(list(~ 1 | study, ~ diag(arm | row)))$type, "diagonal")
  known <- diag(d$se^2)
  known[1, 2] <- known[2, 1] <- .006
  expect_identical(run(~ 1 | study / row, V = known)$type, "cluster")

  # Both the intercept and an uncentered moderator can be precise even
  # when the response is near zero. Check the actual fitted columns and
  # slab widths, including a non-diagonal known sampling block.
  shifted <- d
  shifted$se <- rep(1.5e-4, nrow(d))
  shifted$y <- d$y * shifted$se
  shifted$x <- 92 + rep(c(-1, 1), 4L)
  shifted_plan <- function(width, r = 0) {
    V <- kronecker(diag(4L), matrix(c(1, r, r, 1), 2L)) * shifted$se[1L]^2
    run(~ 1 | study / row, mods = ~ x, data = shifted, V = V,
        standardize_continuous_predictors = FALSE, prior_effect = prior("normal", list(0, 5)),
        prior_mods = prior("normal", list(0, width)))
  }
  expect_identical(shifted_plan(.02)$type, "cluster")
  expect_null(shifted_plan(.065))
  expect_null(shifted_plan(.02, .9))

  # One nearly singular but positive-definite block is enough to keep
  # both whitening and rotation on the original sampler.
  known[1, 2] <- known[2, 1] <- prod(d$se[1:2]) * (1 - 1e-10)
  expect_true(all(diag(chol(known)) > 0))
  expect_null(run(cs, prior_heterogeneity = fixed(.5), V = known))
  expect_null(run(~ 1 | study / row, V = known))
  known[1, 2] <- known[2, 1] <- prod(d$se[1:2]) * (1 - 1e-6)
  expect_identical(run(cs, prior_heterogeneity = fixed(.5), V = known)$type, "fixed")
  expect_identical(run(~ 1 | study / row, V = known)$type, "cluster")

  # With precise estimates near a large common mean the integrated gate
  # odds can lose accuracy even when the point likelihood check passes.
  precise <- d
  precise$se <- 1.05e-6
  precise$y <- 20.25 + 1e-6 * d$y
  expect_null(run(~ 1 | study / row, data = precise,
                  prior_heterogeneity = prior("normal", list(0, 2e-6), list(0, Inf))))
  expect_null(run(cs, prior_heterogeneity = fixed(.5), data = precise))
  expect_null(run(~ us(arm | study), data = precise))
  expect_null(run(pair, prior_heterogeneity = fixed(.5), data = precise))
  expect_null(run(list(~ 1 | study, ~ 1 | row), data = precise))
  expect_null(run(list(~ 1 | study, ~ diag(arm | row)), data = precise))
})

test_that("the Gaussian update checks sampling accuracy in the original response units", {
  W <- matrix(c(1, .1, .1, .04), 2L)
  e <- eigen(W, symmetric = TRUE)
  expect_true(.average_rotation(W, e))
  # Simulate loss in the smallest eigenvalue independently of the LAPACK build.
  e$values[2L] <- e$values[2L] * (1 + 1e-8)
  expect_false(.average_rotation(W, e))
  expect_equal(.average_blocks(W, c(1L, 1L))$low, rep(min(eigen(W)$values), 2L))
  expect_equal(.average_blocks(diag(diag(W)), c(1L, 1L), rotate = TRUE)$low, diag(W))
  y <- sqrt(1e-5 / .Machine$double.eps) / 2
  X <- matrix(1, 2L, 1L)
  expect_true(.average_resolved(rep(.99 * y, 2L), X, c(1, 1)))
  expect_false(.average_resolved(rep(1.01 * y, 2L), X, c(1, 1)))
  expect_true(.average_resolved(rep(.99 * y * .01, 2L), .01 * X, c(1e-4, 1e-4)))
})

test_that("a large predictor cannot mask another poorly resolved column", {
  limit <- sqrt(1e-5 / .Machine$double.eps) / 2
  resolved <- function(X) .average_resolved(c(0, 0), X, c(1, 1))
  year <- cbind(1, c(1999, 2001)) / .02
  expect_true(resolved(year))
  # Forming sum(sizes) - max(sizes) would give zero in both cases.
  X <- cbind(c(1e20, 1e20), c(1, 1) * limit)
  expect_true(resolved(.999 * X))
  expect_false(resolved(1.001 * X))
  expect_false(resolved(cbind(.8 * X, .8 * X[, 2L])))
  expect_false(resolved(cbind(c(1e200, 1e200), 1)))
  expect_false(resolved(matrix(Inf, 2L, 1L)))
})

# Integrate the Gaussian branches in observation space. After integrating
# the intercept and study effects the covariance is known at each (tau,
# rho). The half-Cauchy slopes use the tangent of a uniform angle.
.average_reference <- function(a, order = 32L) {
  rule <- function(n) {
    i <- seq_len(n - 1L)
    J <- matrix(0, n, n)
    J[cbind(i, i + 1L)] <- i / sqrt(4 * i^2 - 1)
    e <- eigen(J + t(J), symmetric = TRUE)
    list(x = (e$values + 1)/2, w = e$vectors[1L, ]^2)
  }
  u <- rule(order)
  v <- rule(2L * order)
  tau <- c(0, 8 * .25 * u$x)
  mass <- c(1, 16 * stats::dnorm(8 * u$x) * u$w)
  group <- outer(a$cluster, a$cluster, "==")
  slopes <- lapply(8:9, function(j) a$bias$branches[[j]]$law$parameters$scale * tan(pi/2 * v$x))
  pet <- c(0, slopes[[1L]], rep(0, length(v$x)))
  peese <- c(0, rep(0, length(v$x)), slopes[[2L]])
  weights <- rep(a$bias$prior[c(1, 8, 9)], c(1L, length(v$x), length(v$x))) * c(1, v$w, v$w)
  # Negative direction, so the slopes enter the residual with positive sign.
  residuals <- a$y + outer(a$se, pet) + outer(a$se^2, peese)
  ans <- numeric(9L)
  for (m in 0:1) for (j in seq_along(tau)) for (i in seq_along(u$x)) {
    V <- diag(a$se^2 + tau[j]^2 * (1 - u$x[i])) + tau[j]^2 * u$x[i] * group + m * .35^2
    R <- chol(V)
    z <- forwardsolve(t(R), residuals)
    w <- mass[j] * u$w[i] * weights * exp(-.5 * colSums(z^2)) / prod(diag(R))
    mean <- m * .35^2 * colSums(backsolve(R, z))
    ans <- ans + c(sum(w) * c(1, m, tau[j] > 0, tau[j], u$x[i]),
                   sum(w * mean), sum(w[pet > 0]), sum(w * pet), sum(w * peese))
  }
  ans[-1L] / ans[1L]
}

test_that("the conditional Gaussian mixture agrees with independent observation-space integration", {
  a <- .average_fit(prior_effect = prior("normal", list(0, .35)),
                    prior_heterogeneity = prior("normal", list(0, .25), list(0, Inf)),
                    sample = 2500L, chains = 2L)$analysis
  expect_identical(a$model$sampler_plan_spec$average$type, "cluster")
  target <- .average_reference(a)
  expect_equal(target, .average_reference(a, 48L), tolerance = 5e-5)
  draws <- a$draws
  label <- draws[, "bias_indicator"]
  keep <- label %in% c(1L, 8L, 9L)
  x <- cbind(a$events[, "intercept"], a$events[, "tau"], draws[, c("tau", "rho", "mu_intercept")],
             label == 8L, draws[, c("PET", "PEESE")])
  # Ratio of posterior moments. Batch the centered numerator to retain
  # both autocorrelation and uncertainty in the conditioning probability.
  residual <- sweep(x, 2L, target) * keep
  batch <- rowsum(residual, (seq_len(nrow(x)) - 1L) %/% 50L) / 50
  se <- apply(batch, 2L, stats::sd) / sqrt(nrow(batch))
  expect_true(mean(keep) > .1)
  expect_true(all(abs(colMeans(residual)) <= 6 * se + 1/nrow(x)))
})

test_that("a compiler without the average argument keeps its existing sampler plan", {
  original <- BayesTools::bt_sampler_program
  testthat::local_mocked_bindings(
    bt_sampler_program = function(...) {
      if ("average" %in% names(list(...))) stop("Unexpected average argument.")
      original(...)
    },
    .package = "BayesTools"
  )
  a <- .average_fit()$analysis
  expect_null(a$model$sampler_plan_spec$average)
  expect_true(length(a$model$sampler_plan_spec$groups) > 0L)
})
