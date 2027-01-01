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

test_that("clustered diagnostics agree with the dense marginal covariance", {
  d <- data.frame(y = c(-.2, .3, .04, .18, -.15, .22, .4, .1), se = c(.1, .2, .3, .1, .2, .3, .15, .25),
                  x = c(1, 3, 2, 5, 4, 7, 6, 8), f = factor(c("a", "b", "c", "a", "b", "c", "b", "a")),
                  g = c(1, 2, 1, 3, 2, 3, 3, 1), w = c(.5, 1.2, 1.5, 2, .75, 1.75, 1, .8))
  for (weighted in c(FALSE, TRUE)) {
    w <- if (weighted) d$w else rep(1, 8L)
    args <- list(yi = d$y, sei = d$se, mods = ~ x + f, cluster = d$g, data = d, measure = "SMD",
                 sample = 60L, chains = 1L, burnin = 100L, adapt = 500L, seed = 5L,
                 convergence_checks = NULL, silent = TRUE)
    if (weighted) args$weights <- w
    fit <- do.call(brma, args)
    draws <- .analysis(fit)$draws
    X <- stats::model.matrix(~ x + f, d)
    expected <- lapply(seq_len(nrow(draws)), function(i) {
      tau2 <- draws[i, "tau"]^2
      rho <- draws[i, "rho"]
      M <- tau2 * rho * outer(d$g, d$g, "==") + diag((d$se^2 + tau2 * (1 - rho)) / w)
      P <- solve(M)
      C <- solve(t(X) %*% P %*% X)
      H <- X %*% C %*% t(X) %*% P
      R <- stats::cov2cor(C[-1L, -1L])
      A <- diag(8) - H
      list(hat = diag(H), resid = drop(A %*% d$y), se = sqrt(diag(A %*% M %*% t(A))),
           vif = det(R[2:3, 2:3]) / det(R))
    })
    average <- function(name) Reduce("+", lapply(expected, `[[`, name)) / length(expected)
    expect_equal(unname(stats::hatvalues(fit)), average("hat"), tolerance = 1e-8, ignore_attr = TRUE)
    expect_equal(vif(fit)$vif$GVIF, rep(average("vif"), 2L), tolerance = 1e-8)
    if (!weighted) {
      z <- stats::rstandard(fit)
      expect_equal(z$resid, average("resid"), tolerance = 1e-8, ignore_attr = TRUE)
      expect_equal(z$se, average("se"), tolerance = 1e-8, ignore_attr = TRUE)
    }
  }
})

test_that("residuals and leverages remain available for sparse designs", {
  d <- data.frame(y = c(-.2, .3, .04, .18, -.15, .22, .4, .1), se = c(.1, .2, .3, .1, .2, .3, .15, .25),
                  g = rep(1:4, 2), trt = c(0, 0, 0, 0, 0, 0, 1, 1), f = factor(c("a", "b", "b", "c", "b", "c", "c", "c")))
  fit <- function(data, ...) {
    do.call(brma, list(yi = data$y, sei = data$se, data = data, measure = "SMD", chains = 1L, sample = 60L,
                       burnin = 100L, adapt = 500L, convergence_checks = NULL, silent = TRUE, ...))
  }
  # The first estimate is the only one of its level and shares a cluster with the fifth
  clustered <- fit(d, mods = ~ f, cluster = d$g, seed = 48L)
  z <- stats::rstandard(clustered)$z
  expect_equal(z[1L], z[5L], tolerance = 1e-6)
  estimate <- stats::rstandard(clustered, conditioning_depth = "estimate")
  expect_identical(unlist(estimate[1L, ], use.names = FALSE), c(0, 0, NA))
  expect_true(all(is.finite(estimate$z[-1L])))
  # The same holds for a covariate of one cluster that nearly cancels the variance
  near <- data.frame(y = d$y, se = sqrt(c(.02, .04, .09, .01, .04, .09, .0225, .0625)), g = d$g,
                     x = c(1, 0, 0, 0, .3333333, 0, 0, 0))
  z <- stats::rstandard(fit(near, mods = ~ x, cluster = near$g, seed = 5L, prior_heterogeneity = prior("point", list(.2)),
                            prior_heterogeneity_allocation = prior("point", list(.5))))$z
  expect_equal(z[1L], z[5L], tolerance = 1e-6)
  # Both estimates of a cluster have their own column
  own <- data.frame(y = d$y, se = d$se, g = rep(1:4, each = 2L), a = c(1, rep(0, 7L)), b = c(0, 1, rep(0, 6L)))
  own <- fit(own, mods = ~ 0 + a + b, cluster = own$g, seed = 48L, standardize_continuous_predictors = FALSE)
  for (depth in c("marginal", "estimate", "cluster")) {
    z <- stats::rstandard(own, conditioning_depth = depth)
    expect_identical(unlist(z[1:2, ], use.names = FALSE), c(0, 0, 0, 0, NA, NA))
    expect_true(all(is.finite(z$z[-(1:2)])))
  }
  # No column of the design is left
  empty <- fit(d[d$trt == 0, ], mods = ~ 0 + trt, standardize_continuous_predictors = FALSE, seed = 5L)
  expect_equal(unname(stats::hatvalues(empty)), numeric(6L))
  expect_equal(stats::rstandard(empty)$resid, d$y[1:6])
})

test_that("step-weighted normal rows match numerical integration", {
  edges <- c(Inf, .4, .1, -.2, -Inf)
  mu <- c(-.3, .05, .6)
  sd <- c(.2, .5, .1)
  w <- rbind(c(1, .6, .3, .1), c(1, 1, .5, 0), c(.2, .2, .2, .2))
  for (limit in c(-.5, .1, .25)) {
    step <- .selection_step(mu, sd, edges, w, limit)
    for (i in 1:3) {
      # Split at every edge and at the limit
      moment <- function(power, keep) {
        knots <- sort(unique(c(edges, limit)))
        sum(vapply(seq_len(length(knots) - 1L), function(j) {
          middle <- mean(pmin(pmax(knots[j + 0:1], -10), 10))
          if (!keep(middle)) return(0)
          weight <- w[i, sum(middle < edges)]
          weight * stats::integrate(function(x) x^power * stats::dnorm(x, mu[i], sd[i]),
                                    max(knots[j], mu[i] - 10 * sd[i]), max(min(knots[j + 1L], mu[i] + 10 * sd[i]), mu[i] - 10 * sd[i]),
                                    rel.tol = 1e-10)$value
        }, numeric(1L)))
      }
      all <- function(x) TRUE
      mass <- moment(0, all)
      center <- moment(1, all) / mass
      expect_equal(exp(step$log_mass[i]), mass, tolerance = 1e-7)
      expect_equal(step$mean[i], center, tolerance = 1e-7)
      expect_equal(step$variance[i], moment(2, all) / mass - center^2, tolerance = 1e-6)
      expect_equal(exp(step$lower[i]), moment(0, function(x) x <= limit), tolerance = 1e-7)
      expect_equal(exp(step$upper[i]), moment(0, function(x) x > limit), tolerance = 1e-7)
    }
  }
  expect_identical(.selection_step(mu, sd, edges, w, mass_only = TRUE), step$log_mass)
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

test_that("PET and PEESE diagnostics include the exact bias offset column with direction and exemption", {
  d <- data.frame(
    y = c(0.32, -0.08, 0.45, 0.12, 0.55, -0.02, 0.28, 0.61),
    se = c(0.10, 0.15, 0.20, 0.12, 0.25, 0.18, 0.14, 0.30),
    x = c(-1.5, -0.8, -0.3, 0.0, 0.4, 0.7, 1.1, 1.4),
    ex = c(FALSE, FALSE, TRUE, FALSE, FALSE, TRUE, FALSE, FALSE)
  )
  check_bias_gls <- function(fit, kind, dir_sign, exempt) {
    a <- .analysis(fit)
    offset <- if (kind == "PET") d$se else d$se^2
    X <- cbind(a$design$matrix, dir_sign * (!exempt) * offset)
    M <- diag(d$se^2 + 0.15^2)
    P <- solve(M)
    H <- X %*% solve(t(X) %*% P %*% X, t(X) %*% P)
    hv <- stats::hatvalues(fit)
    expect_equal(sum(hv), ncol(X), tolerance = 1e-6)
    expect_lt(max(abs(hv - diag(H))), 1e-5)
    rs <- stats::rstandard(fit, conditioning_depth = "marginal")
    A <- diag(nrow(d)) - H
    exp_resid <- drop(A %*% d$y)
    exp_sd <- sqrt(diag(A %*% M %*% t(A)))
    expect_lt(max(abs(rs$resid - exp_resid)), 1e-5)
    expect_lt(max(abs(rs$z - exp_resid / exp_sd)), 1e-5)
    vf <- vif(fit)
    expect_identical(vf$vif$term, c("x", kind))
    w_diag <- diag(P)
    xw <- a$design$matrix[, 2L]
    bw <- X[, 3L]
    mx <- sum(w_diag * xw) / sum(w_diag)
    mb <- sum(w_diag * bw) / sum(w_diag)
    r_wb <- sum(w_diag * (xw - mx) * (bw - mb)) /
      sqrt(sum(w_diag * (xw - mx)^2) * sum(w_diag * (bw - mb)^2))
    exp_gvif <- 1 / (1 - r_wb^2)
    expect_equal(vf$vif$GVIF, c(exp_gvif, exp_gvif), tolerance = 1e-6)
    cov_full <- solve(t(X) %*% P %*% X)
    cov_sub_x <- solve(t(X[, -3L, drop = FALSE]) %*% P %*% X[, -3L, drop = FALSE])
    expect_equal(cov_full[2L, 2L] / cov_sub_x[2L, 2L], exp_gvif, tolerance = 1e-6)
  }
  f_pet <- bPET(yi = y, sei = se, mods = ~ x, data = d, measure = "SMD",
                bias_exempt = ex, effect_direction = "negative",
                prior_heterogeneity = prior("point", list(0.15)),
                sample = 150L, burnin = 80L, adapt = 300L, chains = 1L,
                seed = 71L, silent = TRUE, convergence_checks = NULL)
  check_bias_gls(f_pet, "PET", -1, d$ex)

  f_peese <- bPEESE(yi = y, sei = se, mods = ~ x, data = d, measure = "SMD",
                    prior_heterogeneity = prior("point", list(0.15)),
                    sample = 150L, burnin = 80L, adapt = 300L, chains = 1L,
                    seed = 72L, silent = TRUE, convergence_checks = NULL)
  check_bias_gls(f_peese, "PEESE", 1, rep(FALSE, nrow(d)))
})

test_that("scale deletion diagnostics use every SD with its own prior", {
  d <- data.frame(y = c(.21, -.19, .25, .06, -.12, .15), x = 1:6, study = rep(1:3, each = 2L))
  # The chain is too short to adapt, which does not matter for weights of its draws
  f <- suppressWarnings(brma.mv(yi = y, V = diag(.04, 6), data = d, measure = "SMD", random = ~ diag(1 + x | study),
                                prior_heterogeneity = prior_random(sd = prior("gamma", list(2, 4))), sample = 100L, burnin = 20L,
                                adapt = 100L, chains = 1L, seed = 3L, convergence_checks = NULL, silent = TRUE))
  f <- suppressWarnings(add_loo(f, r_eff = 1))
  w <- loo_weights(f)
  # Two SDs, the sampled parameters of the model
  sds <- .analysis(f)$draws[, .analysis(f)$component_scale$roots[[1L]]$axis_ids]
  volume <- function(p) det(stats::cov.wt(sds, p, method = "ML")$cov)
  expect_equal(as.numeric(covratio(f, type = "scale")), unname(apply(w, 2L, volume)) / volume(rep(.01, 100)), tolerance = 1e-8)
  expect_identical(colnames(dfbetas(f, type = "scale")), c("tau(intercept)", "tau(x)"))
  expect_identical(dim(dfbetas(f, type = "scale", coefficient_coding = "raw")), c(6L, 2L))

  # Nested effects, and an SD fixed by its prior
  law <- prior("gamma", list(2, 4))
  fit <- function(random, law) suppressWarnings(add_loo(brma.mv(
    yi = y, V = diag(.04, 6), data = cbind(d, obs = 1:6), measure = "SMD", random = random, prior_heterogeneity = law, sample = 100L,
    burnin = 20L, adapt = 100L, chains = 1L, seed = 3L, convergence_checks = NULL, silent = TRUE), r_eff = 1))
  f <- fit(~ diag(1 + x | study/obs), prior_random(sd = law))
  w <- loo_weights(f)
  sds <- .analysis(f)$draws[, unlist(lapply(.analysis(f)$component_scale$roots, `[[`, "axis_ids"))]
  expect_equal(as.numeric(covratio(f, type = "scale")), unname(apply(w, 2L, volume)) / volume(rep(.01, 100)), tolerance = 1e-8)
  expect_identical(colnames(dfbetas(f, type = "scale")),
                   c("study:obs: tau(intercept)", "study:obs: tau(x)", "study: tau(intercept)", "study: tau(x)"))
  f <- fit(~ diag(1 + x | study), prior_random(study = random_block(terms = list(intercept = law, x = prior("spike", list(.1))))))
  expect_true(all(is.nan(dfbetas(f, type = "scale")[, 2L])))
  expect_match(attr(covratio(f, type = "scale"), "note"), "constant", ignore.case = TRUE, all = FALSE)
})
