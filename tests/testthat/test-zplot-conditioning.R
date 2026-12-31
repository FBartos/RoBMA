test_that("a selection zplot names the supported marginal target", {
  d <- data.frame(y = c(.12, -.3, .04, .28, -.1, .4), g = rep(1:3, each = 2L))
  fit <- bselmodel(yi = y, sei = rep(.2, 6), cluster = g, data = d, measure = "SMD",
    prior_bias = prior_weightfunction("one-sided", .05, wf_fixed(c(1, .6))),
    effect_direction = "positive", prior_effect = prior("point", list(.1)),
    prior_heterogeneity = prior("point", list(.15)),
    prior_heterogeneity_allocation = prior("point", list(.4)),
    chains = 1L, sample = 25L, adapt = 500L, burnin = 100L,
    seed = 41L, silent = TRUE, convergence_checks = NULL)
  for (depth in c("cluster", "estimate")) {
    cond <- as_zplot(fit, conditioning_depth = depth)
    expect_true(all(is.finite(cond$zplot$estimates$EDR)))
    expect_null(cond$zplot$estimates$weights)
    expect_identical(cond$zplot$target$missing_count, "unavailable")
    expect_identical(cond$zplot$target$conditioning_depth, depth)
  }
  marginal <- as_zplot(fit, conditioning_depth = "marginal")
  expect_true(all(is.finite(marginal$zplot$estimates$EDR)))
})

test_that("conditional z curves integrate the full fitted cluster covariance", {
  d <- data.frame(y = c(.31,-.27,.1,.22,-.3,.04), se = c(.17,.18,.21,.25,.19,.15),
                  x = 1:6, weight = c(1.7,.3,2,1.1,.5,.75), g = rep(1:3, each = 2L))
  fit <- brma(yi = y, sei = se, weights = weight, scale = ~x, cluster = g, data = d, measure = "SMD",
    prior_effect = prior("point", list(.2)), prior_scale = prior("point", list(.4)),
    prior_heterogeneity = prior("point", list(.3)),
    prior_heterogeneity_allocation = prior("point", list(.6)),
    chains = 1L, sample = 50L, burnin = 100L, adapt = 500L, silent = TRUE,
    seed = 1L, convergence_checks = NULL)
  tau <- .3 * exp(.4 * as.numeric(scale(d$x)))
  B <- .6 * tcrossprod(tau) * outer(d$g, d$g, "==")
  within <- .4 * tau^2
  # Each repetition has its own estimate-level effect and shares the cluster effect.
  P <- solve(B + diag((within + d$se^2) / d$weight))
  cluster <- drop(B %*% P %*% (d$y - .2))
  gain <- within / (within + d$se^2)
  expect_lt(max(abs(as.matrix(ranef(fit, expand = TRUE)$cluster)[1L, ] - cluster)), 1e-5)
  for (depth in c("cluster", "estimate")) {
    center <- .2 + cluster + if (depth == "cluster") 0 else gain * (d$y - .2 - cluster)
    latent <- if (depth == "cluster") within else gain * d$se^2 + (1 - gain)^2 * diag(B - B %*% P %*% B)
    sd <- sqrt(latent + d$se^2)
    p <- mean(stats::pnorm(-1.96 * d$se, center, sd) +
              stats::pnorm(1.96 * d$se, center, sd, lower.tail = FALSE))
    z <- as_zplot(fit, significance_level = 1.96, conditioning_depth = depth)
    expect_lt(max(abs(z$zplot$estimates$EDR - p)), 1e-5)
    line <- .chart_zlines(z, from = -1, to = 1, by = 1)$curve
    expected <- vapply(line$x, function(x) mean(d$se * stats::dnorm(x*d$se, center, sd)), 0)
    expect_lt(max(abs(line$y - expected)), 1e-5)
    expect_lt(max(abs(line$y_lCI - expected)), 1e-5)
    expect_lt(max(abs(line$y_uCI - expected)), 1e-5)
  }
})