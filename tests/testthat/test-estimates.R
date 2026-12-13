test_that("pooled intervals invert a predictive mixture with possible point masses", {
  loc <- cbind(foo = rep(0, 4), bar = c(-1, 0, 0, 1))
  sigma <- cbind(foo = rep(.5, 4), bar = rep(0, 4))
  probs <- c(.025, .25, .6, .975)
  q <- .mixture_intervals(loc, sigma, probs)
  expect_equal(unname(q[1L, ]), stats::qnorm(probs, sd = .5), tolerance = 1e-5)
  expect_equal(unname(q[2L, ]), c(-1, -1, 0, 1))
  z <- .mixture_intervals(matrix(c(0, 1), 2), matrix(c(0, .3), 2), c(.25, .75))
  expect_equal(as.numeric(z), c(0, 1), tolerance = 1e-5)
})

test_that("Gaussian BLUP, fitted and pooled views use the same draws", {
  d <- data.frame(y = c(.12, -.07, .3, .11, -.03, .15), se = c(.18, .2, .21, .22, .17, .15),
                  w = c(.7, 1, 2, .5, 1, 1), x = 1:6, study = letters[1:6])
  fit <- brma(yi = y, sei = se, weights = w, mods = ~ x, slab = study, data = d, measure = "SMD",
              prior_heterogeneity = prior("point", list(.2)), sample = 200L, chains = 2L,
              adapt = 500L, burnin = 150L, seed = 41L, convergence_checks = NULL, silent = TRUE)
  mu <- as.matrix(predict(fit, quiet = TRUE))
  gain <- .2^2 / (.2^2 + d$se^2 / d$w)
  deviation <- sweep(sweep(-mu, 2L, d$y, "+"), 2L, gain, "*")
  expect_equal(names(stats::fitted(fit)), d$study)
  expect_lt(max(abs(stats::fitted(fit) - colMeans(mu))), 1e-5)
  expect_lt(max(abs(stats::fitted(fit, component = "scale") - .2)), 1e-5)
  expect_lt(max(abs(as.matrix(blup(fit)) - (mu + deviation))), 1e-5)
  expect_equal(as.matrix(blup(fit)), as.matrix(true_effects(fit)))
  expect_lt(max(abs(as.matrix(ranef(fit)) - deviation)), 1e-5)
  expect_lt(max(abs(stats::fitted(fit, conditioning_depth = "estimate") - colMeans(mu + deviation))), 1e-5)
  pooled <- pooled_effect(fit)
  expect_lt(max(abs(as.numeric(pooled) - rowMeans(mu))), 1e-5)
  expect_lt(max(abs(as.numeric(pooled_heterogeneity(fit)) - .2)), 1e-5)
  probs <- c(.1,.9)
  frame <- as.data.frame(summary(pooled, probs = probs))
  interval <- as.numeric(frame[1L, paste0("PI_", probs)])
  mass <- vapply(interval, function(q) mean(stats::pnorm(q, rowMeans(mu), .2)), numeric(1L))
  expect_equal(mass, probs, tolerance = 1e-5)
  expect_false(any(startsWith(names(as.data.frame(summary(predict(fit, newdata = TRUE)))), "PI_")))
})

test_that("heterogeneity distinguishes the arithmetic SD from its RMS and uses unweighted sampling error", {
  d <- data.frame(y = c(.1, -.4, .2, .45, -.2, .13), se = c(.1, .2, .3, .1, .2, .3), x = 1:6)
  f <- brma(yi = y, sei = se, data = d, measure = "SMD", scale = ~x, sample = 300L, chains = 2L,
            burnin = 150L, adapt = 1000L, seed = 419L, convergence_checks = NULL, silent = TRUE)
  tau <- .tau_draws(.analysis(f))
  expect_lt(max(abs(as.numeric(pooled_heterogeneity(f)) - rowMeans(tau))), 1e-5)
  table <- summary_heterogeneity(f)
  expect_equal(table$estimates["tau", "Mean"], mean(sqrt(rowMeans(tau^2))), tolerance = 1e-5)
  w <- 1 / d$se^2
  typical <- (length(w) - 1) / (sum(w) - sum(w^2) / sum(w))
  expect_equal(table$estimates["I2", "Mean"], mean(100 * tau^2 / (tau^2 + typical)), tolerance = 1e-5)
  expect_equal(table$estimates["H2", "Mean"], mean(1 + tau^2 / typical), tolerance = 1e-5)
  expect_equal(as.data.frame(table)$parameter, c("tau", "tau2", "I2", "H2"))
})

test_that("a known covariance random intercept is projected jointly", {
  d <- data.frame(y = c(.1, .2, .35, -.14, .06, -.15), g = rep(1:3, each = 2))
  V <- diag(.04, nrow(d)) + .005
  G <- outer(d$g, d$g, "==") * .09
  fit <- brma.mv(yi = y, V = V, random = ~1 | g, data = d, measure = "SMD",
                 prior_heterogeneity = prior("point", list(.3)), sample = 200L, chains = 2L, adapt = 500L,
                 burnin = 100L, seed = 15L, convergence_checks = NULL, silent = TRUE)
  fixed <- as.matrix(predict(fit))
  deviation <- t(G %*% solve(G + V, t(sweep(-fixed, 2L, d$y, "+"))))
  expect_lt(max(abs(as.matrix(ranef(fit)) - deviation)), 1e-5)
  expect_lt(max(abs(as.matrix(blup(fit)) - (fixed + deviation))), 1e-5)
  expect_equal(ncol(ranef(fit, expand = FALSE)), 3L)
  expect_equal(summary_heterogeneity(fit)$component, "g")
})

test_that("a cluster uses its conditional mean before within-cluster shrinkage", {
  d <- data.frame(y = c(.11,.33,.2,-.12,-.2,.15), se = c(.1,.2,.3,.1,.2,.3), g = rep(1:3,each=2))
  f <- brma(yi = y, sei = se, data = d, cluster = g, measure = "SMD",
            prior_heterogeneity = prior("point", list(.3)),
            prior_heterogeneity_allocation = prior("point", list(.4)),
            sample = 150L, burnin = 150L, chains = 2L, adapt = 500L,
            seed = 41L, silent = TRUE, convergence_checks = NULL)
  fixed <- as.matrix(predict(f, quiet = TRUE))
  residual <- t(sweep(-fixed, 2L, d$y, "+"))
  B <- .3^2 * .4 * outer(d$g, d$g, "==")
  V <- B + diag(.3^2 * .6 + d$se^2)
  expected <- t(B %*% solve(V, residual))
  deviations <- ranef(f)
  expect_s3_class(deviations, "brma_samples_list")
  expect_lt(max(abs(as.matrix(deviations$cluster) - expected)), 1e-5)
  gain <- .3^2 * .6 / (.3^2 * .6 + d$se^2)
  within <- t(gain * (residual - t(expected)))
  expect_lt(max(abs(as.matrix(deviations$estimate) - within)), 1e-5)
  expect_lt(max(abs(as.matrix(blup(f)) - (fixed + expected + within))), 1e-5)
  expect_lt(max(abs(stats::fitted(f, conditioning_depth = "cluster") - colMeans(fixed + expected))), 1e-5)
})
