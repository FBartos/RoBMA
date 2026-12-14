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
  G <- B + diag(.4 * tau^2)
  P <- solve(G + diag(d$se^2 / d$weight))
  for (depth in c("cluster", "estimate")) {
    target <- if (depth == "cluster") B else G
    center <- .2 + drop(target %*% P %*% (d$y - .2))
    latent <- if (depth == "cluster") .4 * tau^2 else diag(G - G %*% P %*% G)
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