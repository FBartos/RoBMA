test_that("weighted GLS residuals use the observation law for variance", {
  d <- data.frame(y = c(-.2,.3,.04,.18,-.15,.22), se = c(.1,.2,.3,.1,.2,.3),
                  x = 1:6, w = c(.5,1.2,1.5,2,.75,1.75))
  fit <- brma(yi = y, sei = se, data = d, weights = w, mods = ~x, measure = "SMD",
              prior_heterogeneity = prior("point", list(.15)), sample = 100L, chains = 2L,
              burnin = 100L, adapt = 500L, seed = 17L, convergence_checks = NULL, silent = TRUE)
  M <- diag(d$se^2 + .15^2)
  W <- diag(d$w / diag(M))
  X <- cbind(1, d$x)
  H <- X %*% solve(t(X) %*% W %*% X, t(X) %*% W)
  A <- diag(nrow(d)) - H
  expected <- drop(A %*% d$y)
  se <- sqrt(diag(A %*% M %*% t(A)))
  expect_equal(unname(stats::hatvalues(fit)), diag(H), tolerance = 1e-5)
  z <- stats::rstandard(fit)
  expect_equal(z$resid, expected, tolerance = 1e-5)
  expect_equal(z$se, se, tolerance = 1e-5)
  expect_equal(z$z, expected / se, tolerance = 1e-5)
  expect_equal(stats::residuals(fit, type = "rstandard"), z$z)
  expect_equal(stats::residuals(fit, type = "pearson"),
               (d$y - unname(stats::fitted(fit))) / sqrt(diag(M)), tolerance = 1e-5)
})

test_that("diagnostics of PET and PEESE models include the standard errors in the design", {
  d <- data.frame(y = c(.3, -.4, .15, .25, -.3, .25, .3, .2), se = c(.1, .25, .4, .15, .3, .2, .35, .12), x = c(1, 4, 2, 6, 3, 8, 5, 7),
                  exempt = rep(c(FALSE, TRUE), c(6L, 2L)))
  for (power in 1:2) for (partly in c(FALSE, TRUE)) {
    args <- list(yi = d$y, sei = d$se, mods = ~ x, data = d, measure = "SMD", prior_heterogeneity = prior("point", list(.2)),
                 sample = 60L, chains = 1L, burnin = 100L, adapt = 500L, seed = 3L, convergence_checks = NULL, silent = TRUE)
    if (partly) args$bias_exempt <- d$exempt
    fit <- do.call(if (power == 1L) bPET else bPEESE, args)
    covariate <- d$se^power * (!partly | !d$exempt)
    X <- cbind(1, d$x, covariate)
    W <- diag(1 / (d$se^2 + .04))
    H <- X %*% solve(t(X) %*% W %*% X, t(X) %*% W)
    expect_equal(unname(stats::hatvalues(fit)), diag(H), tolerance = 1e-6)
    r <- stats::cov.wt(cbind(d$x, covariate), wt = diag(W) / sum(diag(W)), cor = TRUE)$cor[1L, 2L]
    expect_equal(vif(fit)$vif$GVIF, rep(1 / (1 - r^2), 2L), tolerance = 1e-6, ignore_attr = TRUE)
  }
})

test_that("predictive PIT and deletion diagnostics have distinct estimands", {
  y <- c(.1,.04,.2,-.12,.28,-.16,.22,.05,.35,-.01,-.05,.14)
  se <- rep(c(.1,.2,.3), 4)
  fit <- brma(yi = y, sei = se, measure = "SMD", prior_heterogeneity = prior("point", list(.2)),
              sample = 400L, chains = 2L, adapt = 500L, burnin = 200L, seed = 11L,
              convergence_checks = NULL, silent = TRUE)
  expect_error(stats::rstudent(fit), "add_loo")
  fit <- add_loo(fit)
  location <- as.numeric(pooled_effect(fit))
  w <- loo_weights(fit)
  m <- as.numeric(crossprod(w, location))
  variance <- unname(colSums(w * outer(location, m, "-")^2))
  contrast <- mean(location) - m
  expect_identical(names(dffits(fit)), paste("Study", seq_along(y)))
  expect_equal(unname(dffits(fit)), contrast / sqrt(variance), tolerance = 1e-5)
  expect_equal(unname(stats::cooks.distance(fit)), contrast^2 / stats::var(location),
               tolerance = 1e-5)
  expect_equal(as.numeric(covratio(fit)), variance / mean((location - mean(location))^2),
               tolerance = 1e-5)
  shifts <- stats::dfbetas(fit)
  expect_equal(shifts[[1L]], contrast / sqrt(variance), tolerance = 1e-5)
  expect_equal(stats::dfbetas(fit, return_loo_estimates = TRUE)[[1L]], m, tolerance = 1e-5)
  pit <- vapply(seq_along(y), function(i) {
    sum(w[, i] * stats::pnorm(y[i], location, sqrt(.2^2 + se[i]^2)))
  }, numeric(1))
  deleted <- stats::rstudent(fit)
  expect_equal(deleted$z, stats::qnorm(pit), tolerance = 1e-5)
  expect_equal(deleted$resid, y - m, tolerance = 1e-5)
  expect_equal(deleted$se, sqrt(variance + .2^2 + se^2), tolerance = 1e-5)
  diagnostics <- stats::influence(fit)
  expect_equal(diagnostics$inf$rstudent, deleted$z)
  expect_equal(diagnostics$inf$tau.del, rep(.2, length(y)))
  expect_equal(unique(as.data.frame(diagnostics)$component), c("influence", "dfbetas"))
  expect_equal(as.data.frame(covratio(fit))$parameter, paste("Study", seq_along(y)))
})

test_that("selected Gaussian PIT integrates both tails and reports the selected mean", {
  y <- c(.12, -.1, .2, .37, .1, .5)
  se <- rep(.2, 6)
  f <- bselmodel(yi = y, sei = se, measure = "SMD", prior_effect = prior("point", list(.1)),
                 prior_heterogeneity = prior("point", list(.2)),
                 prior_bias = prior_weightfunction("one-sided", .025, wf_fixed(c(1, .3))),
                 effect_direction = "negative", bias_exempt = c(TRUE, rep(FALSE,5)),
                 sample = 100L, chains = 2L, adapt = 100L, burnin = 50L, seed = 13L,
                 convergence_checks = NULL, silent = TRUE)
  f <- add_loo(f)
  z <- stats::rstudent(f)
  cut <- -stats::qnorm(.975) * .2
  pdf <- function(x) stats::dnorm(x, .1, sqrt(.08))
  mass <- function(a,b) stats::integrate(pdf, a,b)$value
  normalizer <- mass(-Inf,cut) + .3 * mass(cut, Inf)
  mean_integral <- function(a,b) stats::integrate(function(x) x * pdf(x), a,b)$value
  mean <- (mean_integral(-Inf, cut) + .3 * mean_integral(cut, Inf)) / normalizer
  expected <- (mass(-Inf, cut) + .3 * mass(cut, y[2L])) / normalizer
  expect_equal(z$resid[2L], y[2L] - mean, tolerance = 1e-5)
  expect_equal(z$z[2L], stats::qnorm(expected), tolerance = 1e-5)
  expect_equal(z$z[1L], (y[1L] - .1) / sqrt(.08), tolerance = 1e-5)
  expect_error(stats::hatvalues(f), class = "RoBMA_unavailable")
})

test_that("generalized VIF averages draw-specific values and roots independently", {
  d <- data.frame(y = c(.3,-.4,.15,.25,-.3,.25,.3,.2,-.4,.1,.2,-.2),
                  se = rep(c(.1,.25,.4),4), x = 1:12, z = c(1:6, 12:7))
  fit <- brma(yi = y, sei = se, mods = ~ x + z, data = d, measure = "SMD",
              chains = 2L, sample = 300L, adapt = 500L, burnin = 200L,
              seed = 31L, convergence_checks = NULL, silent = TRUE)
  tau <- .analysis(fit)$draws[, "tau"]
  expected <- vapply(tau, function(t) {
    R <- stats::cov.wt(d[c("x","z")], wt = 1 / (t^2 + d$se^2), cor = TRUE)$cor
    1 / (1 - R[1L, 2L]^2)
  }, numeric(1))
  out <- vif(fit, probs = c(.025,.975), include_samples = TRUE)
  expect_equal(out$vif$GVIF, rep(mean(expected), 2L), tolerance = 1e-5)
  expect_equal(out$vif[["GVIF^(1/(2*df))"]], rep(mean(sqrt(expected)), 2L), tolerance = 1e-5)
  expect_equal(out$samples$GVIF, rep(expected, 2L), tolerance = 1e-5)
  expect_equal(unique(as.data.frame(out)$component), c("vif", "posterior correlation"))
})


test_that("known correlated sampling errors retain cross-row GLS uncertainty", {
  d <- data.frame(y = c(.3, -.12, .15, -.07, .1, .41), x = c(1, 3, 5, 6, 8, 11),
                  g = c(2L, 1L, 3L, 1L, 3L, 2L))
  pairs <- outer(d$g, d$g, "==")
  V <- .009 * pairs + diag(seq(.01, .06, length.out = 6L))
  f <- brma.mv(yi = y, V = V, mods = ~ x, random = ~1 | g, data = d, measure = "SMD",
               prior_heterogeneity = prior("point", list(.2)), sample = 150L, chains = 2L,
               burnin = 100L, adapt = 500L, seed = 41L, convergence_checks = NULL, silent = TRUE)
  M <- V + .2^2 * pairs
  X <- cbind(1, d$x)
  P <- solve(M)
  H <- X %*% solve(t(X) %*% P %*% X, t(X) %*% P)
  expect_lt(max(abs(stats::hatvalues(f) - diag(H))), 1e-5)
  for (depth in c("marginal", "estimate")) {
    A <- diag(6L) - H
    if (depth == "estimate") A <- V %*% P %*% A
    expected <- drop(A %*% d$y)
    sd <- sqrt(diag(A %*% M %*% t(A)))
    out <- stats::rstandard(f, conditioning_depth = depth)
    expect_lt(max(abs(out$resid - expected)), 1e-5)
    expect_lt(max(abs(out$se - sd)), 1e-5)
    expect_lt(max(abs(out$z - expected / sd)), 1e-5)
  }
})

test_that("scale deletion estimates retain the positive SD intercept in both bases", {
  d <- data.frame(y = c(.1,.04,.2,-.12,.28,-.16,.22,.05,.35,-.01,-.05,.14),
                  se = rep(c(.1,.2,.3), 4L), x = rep(1:4, 3L))
  fit <- brma(yi = y, sei = se, data = d, scale = ~x, measure = "SMD", sample = 400L, chains = 2L,
              adapt = 500L, burnin = 200L, seed = 19L, convergence_checks = NULL, silent = TRUE)
  fit <- add_loo(fit)
  w <- loo_weights(fit)
  a <- .analysis(fit)
  intercept <- a$draws[, "tau"]
  slope <- a$draws[, a$scale$ids[2L]]
  expected <- cbind(intercept * exp(-slope * mean(d$x) / stats::sd(d$x)), slope / stats::sd(d$x))
  raw <- stats::dfbetas(fit, type = "scale", return_loo_estimates = TRUE)
  standardized <- stats::dfbetas(fit, type = "scale", return_loo_estimates = TRUE,
                                 standardized_coefficients = TRUE)
  expect_lt(max(abs(as.matrix(raw) - crossprod(w, expected))), 1e-5)
  expect_lt(max(abs(as.matrix(standardized) - crossprod(w, cbind(intercept, slope)))), 1e-5)
})
