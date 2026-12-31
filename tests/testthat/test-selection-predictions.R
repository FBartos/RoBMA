test_that("a best-result event is replicated jointly and caps the deleted row's weight", {
  d <- data.frame(y = c(.48, -.07, .35, .02), sei = .2, paper = rep(1:2, each = 2L))
  plan <- selection_model(weight_rule = "best", group = "paper")
  m <- bselmodel(yi = y, sei = sei, data = d, measure = "SMD", effect_direction = "positive",
                 prior_bias = prior_weightfunction("one-sided", .05, wf_fixed(c(1,.2)), model = plan),
                 prior_effect = prior("point", list(0)), prior_heterogeneity = prior("point", list(.2)),
                 chains = 1L, sample = 2000L, adapt = 100L, burnin = 0L, seed = 41L,
                 convergence_checks = NULL, silent = TRUE)
  rows <- data.frame(sei = c(.2,.2), paper = c("new", "new"))
  set.seed(362)
  y <- predict(m, newdata = rows, type = "response", bias_adjusted = FALSE)
  cut <- stats::qnorm(.95) * .2
  sd <- sqrt(.08)
  any_hit <- 1 - stats::pnorm(cut, sd = sd)^2
  published <- any_hit / (any_hit + .2 * (1 - any_hit))
  expect_lt(abs(mean(rowSums(y > cut) > 0) - published), .05)
  expect_error(predict(m, newdata = rows["sei"], type = "response", bias_adjusted = FALSE),
               "publication grouping variable")
  a <- .analysis(m)
  weights <- matrix(1 / nrow(a$draws), nrow(a$draws), nrow(d))
  table <- .studentized(a, weights)
  # Row 1 is significant, so the second row has a flat selection function.
  expect_equal(table$z[2L], d$y[2L] / sd, tolerance = 1e-5)
  expect_equal(table$se[2L], sd, tolerance = 1e-5)
  # For row 1 the remaining result is insignificant. Its upper tail
  # must therefore be divided by the one-row publication normalizer.
  p <- stats::pnorm(cut, sd = sd, lower.tail = FALSE)
  tail <- stats::pnorm(d$y[1L], sd = sd, lower.tail = FALSE) / (p + .2 * (1 - p))
  expect_equal(table$z[1L], stats::qnorm(tail, lower.tail = FALSE), tolerance = 1e-5)
})

test_that("conditional selection separates retained errors and integrated covariance", {
  d <- data.frame(y = c(.31,-.15,.22,.07), sei = c(.15,.16,.12,.19), obs = 1:4,
                  paper = c("a","a","b","b"))
  V <- diag(d$sei^2)
  V[1,2] <- V[2,1] <- .01
  V[3,4] <- V[4,3] <- -.004
  for (sampling in c("integrate","condition")) {
    law <- selection_model(other_random_effects = "integrate", known_sampling_variance = sampling,
                           weight_rule = "best", group = "paper")
    fit <- bselmodel.mv(yi = y, V = V, random = list(paper = ~1 | paper, obs = ~1 | obs), data = d, measure = "SMD",
      prior_bias = prior_weightfunction("one-sided", .05, wf_fixed(c(1,.4)), model = law),
      prior_effect = prior("point", list(.1)), prior_heterogeneity = prior("point", list(.2)),
      effect_direction = "positive", chains = 1L, sample = 75L, adapt = 500L, burnin = 100L,
      seed = 1L, silent = TRUE, convergence_checks = NULL)
    a <- .analysis(fit)
    b <- as.matrix(blup(fit))
    deviations <- ranef(fit, expand = TRUE)
    expect_lt(max(abs(as.matrix(deviations$obs) + as.matrix(deviations$paper) + .1 - b)), 1e-5)
    if (sampling == "condition") {
      frame <- .selection_frame(a, a$draws, .location(a), .tau_draws(a))
      target <- sweep(-frame$sampled_error, 2L, d$y, "+")
      expect_lt(max(abs(b - target)), 1e-5)
      truth <- predict(fit, type = "true")
      expect_lt(max(abs(as.matrix(truth) - target)), 1e-5)
    } else {
      for (i in c(1L, 15L, 75L)) {
        rho <- a$draws[i, "rho"]
        G <- .04 * ((1 - rho)*outer(d$paper, d$paper, "==") + rho*diag(4L))
        expected <- .1 + drop(G %*% solve(G + V, d$y - .1))
        expect_lt(max(abs(b[i, ] - expected)), 1e-5)
      }
    }
    for (type in c("estimate", "response")) {
      fresh <- predict(fit, type = type, newdata = d[1:3, ], bias_adjusted = FALSE, V_new = V[1:3,1:3])
      expect_equal(dim(fresh), c(75L, 3L))
      expect_true(all(is.finite(fresh)))
    }
  }
})

test_that("a shared sampling error preserves conditional uncertainty in every row", {
  d <- data.frame(y = c(.11,.23,-.16,.27), obs = 1:4)
  V <- matrix(.03, 4L, 4L)
  fit <- brma.mv(yi = y, V = V, random = ~1 | obs, data = d, measure = "SMD",
                 prior_effect = prior("point", list(.05)), prior_heterogeneity = prior("point", list(.2)),
                 chains = 1L, sample = 2000L, adapt = 100L, burnin = 0L,
                 seed = 41L, silent = TRUE, convergence_checks = NULL)
  a <- .analysis(fit)
  G <- diag(.04,4L)
  gain <- G %*% solve(G + V)
  center <- .05 + drop(gain %*% (d$y - .05))
  variance <- G - gain %*% G
  moments <- .conditional_effect_moments(a)
  expect_lt(max(abs(moments$mean[1L, ] - center)), 1e-5)
  expect_lt(max(abs(moments$variance[1L, ] - diag(variance))), 1e-5)
  set.seed(119)
  truth <- as.matrix(predict(fit, type = "true"))
  expect_lt(max(abs(stats::cov(truth) - variance)), .0015)
  expect_lt(max(abs((truth[, 1L] - truth[, 2L]) - (d$y[1L] - d$y[2L]))), 1e-5)
})

test_that("a formerly diagonal selected fit supports correlated V_new and repeated levels", {
  d <- data.frame(y = c(.1,.2,-.25,.04), id = 1:4)
  fit <- bselmodel.mv(yi = y, vi = rep(.04,4L), random = ~1 | id, data = d, measure = "SMD",
    prior_bias = prior_weightfunction("one-sided", .05, wf_fixed(c(1,.4))),
    prior_effect = prior("point", list(.1)), prior_heterogeneity = prior("point", list(.2)),
    effect_direction = "positive", chains = 1L, sample = 150L, adapt = 100L, burnin = 0L,
    seed = 41L, silent = TRUE, convergence_checks = NULL)
  sampling <- matrix(c(.04,.01,.01,.04),2L)
  rows <- data.frame(id = c("new", "new"))
  set.seed(944)
  latent <- predict(fit, newdata = rows, V_new = sampling, type = "estimate", bias_adjusted = FALSE, new_groups = "new")
  expect_lt(max(abs(latent[, 1L] - latent[, 2L])), 1e-5)
  observed <- predict(fit, newdata = rows, V_new = sampling, type = "response", bias_adjusted = FALSE, new_groups = "new")
  expect_true(all(is.finite(observed)))
  expect_gt(stats::sd(observed[, 1L] - observed[, 2L]), .1)
})

test_that("a correlated best event uses the other result and the Schur variance", {
  d <- data.frame(y = c(.48, -.07, .35, .02), paper = rep(1:2, each = 2L))
  V <- kronecker(diag(2L), matrix(c(.04,.012,.012,.04),2L))
  plan <- selection_model(weight_rule = "best", group = "paper")
  fit <- bselmodel.mv(yi = y, V = V, data = d, measure = "SMD", effect_direction = "positive",
                      prior_bias = prior_weightfunction("one-sided", .05, wf_fixed(c(1,.2)), model = plan),
                      prior_effect = prior("point", list(.05)), chains = 1L, sample = 25L,
                      adapt = 100L, burnin = 0L, seed = 41L, convergence_checks = NULL, silent = TRUE)
  a <- .analysis(fit)
  cap <- c(.2, 1, .2, 1)
  sd <- sqrt(.04 * (1 - .3^2))
  center <- .05 + .3 * (d$y[c(2L,1L,4L,3L)] - .05)
  threshold <- stats::qnorm(.95) * .2
  density <- function(x, j) {
    stats::dnorm(x, center[j], sd) * ifelse(x > threshold, 1, cap[j])
  }
  reference <- t(vapply(1:4, function(j) {
    area <- function(limit, power) {
      f <- function(x) x^power * density(x, j)
      below <- stats::integrate(f, -Inf, min(threshold, limit), rel.tol = 1e-8)$value
      if (limit <= threshold) return(below)
      below + stats::integrate(f, threshold, limit, rel.tol = 1e-8)$value
    }
    norm <- area(Inf, 0)
    mean <- area(Inf, 1)/norm
    c(mean = mean, variance = area(Inf, 2)/norm - mean^2, cdf = area(d$y[j], 0)/norm,
      density = density(d$y[j], j)/norm)
  }, numeric(4L)))
  moments <- .selected_moments(a, .loo_predictive_normal(a))
  expect_lt(max(abs(reference[, "mean"] - moments$mean[1L, ])), 1e-5)
  expect_lt(max(abs(reference[, "variance"] - moments$variance[1L, ])), 1e-5)
  expect_lt(max(abs(reference[, "cdf"] - .gaussian_cdf(a, a$y)[1L, ])), 1e-5)
  expect_lt(max(abs(reference[, "density"] - .gaussian_density(a, a$y)[1L, ])), 1e-5)
  student <- .studentized(a, matrix(1/25,25L,4L))
  expect_lt(max(abs(student$z - stats::qnorm(reference[, "cdf"]))), 1e-5)
  expect_lt(max(abs(student$se^2 - reference[, "variance"])), 1e-5)
})

test_that("sampling-conditioned selection integrates the retained error in deletion diagnostics", {
  for (sign in c(1, -1)) {
    y <- sign * c(.29,-.13)
    se <- .15
    tau <- .2
    effect <- sign * .1
    w <- .4
    plan <- selection_model(known_sampling_variance = "condition")
    fit <- bselmodel(yi = y, sei = rep(se, 2L), measure = "SMD",
      prior_bias = prior_weightfunction("one-sided", .05, wf_fixed(c(1,w)), model = plan),
      effect_direction = if (sign > 0) "positive" else "negative",
      prior_effect = prior("point", list(effect)), prior_heterogeneity = prior("point", list(tau)),
      chains = 1L, sample = 8L, adapt = 500L, burnin = 100L, seed = 41L,
      convergence_checks = NULL, silent = TRUE)
    a <- .analysis(fit)
    threshold <- stats::qnorm(.95)*se
    # Integrate the conditional selected Normal over the original
    # sampling-error law. Results are transformed back to fitted units.
    reference <- t(vapply(y, function(value) {
      point <- sign * value
      integrand <- function(e) {
        mu <- sign * effect + e
        cut <- (threshold - mu) / tau
        F0 <- stats::pnorm(cut)
        normalizer <- 1 - (1 - w) * F0
        delta <- tau * (1 - w) * stats::dnorm(cut) / normalizer
        F <- stats::pnorm(point, mu, tau)
        prob <- (w * F + (1 - w) * pmax(0, F - F0)) / normalizer
        density <- stats::dnorm(point, mu, tau) * if (point > threshold) 1 else w
        cbind(sign * (mu + delta), mu^2 + tau^2 + (mu + threshold)*delta,
              if (sign > 0) prob else 1 - prob, density / normalizer)
      }
      out <- vapply(1:4, function(i) stats::integrate(function(z) {
        stats::dnorm(z) * integrand(se*z)[,i]
      }, -Inf, Inf, rel.tol = 1e-8)$value, numeric(1L))
      c(out[1L], out[2L] - out[1L]^2, out[3:4])
    }, numeric(4L)))
    frame <- .loo_predictive_normal(a)
    moments <- .selected_moments(a, frame)
    expect_lt(max(abs(reference[,1L] - moments$mean[1L, ])), 1e-5)
    expect_lt(max(abs(reference[,2L] - moments$variance[1L, ])), 1e-5)
    expect_lt(max(abs(reference[,3L] - .gaussian_cdf(a, a$y)[1L, ])), 1e-5)
    expect_lt(max(abs(reference[,4L] - .gaussian_density(a, a$y)[1L, ])), 1e-5)
    result <- .studentized(a, matrix(1/8,8L,2L))
    expect_lt(max(abs(result$z - stats::qnorm(reference[,3L]))), 1e-5)
    expect_lt(max(abs(result$se^2 - reference[,2L])), 1e-5)
  }
})

test_that("a likelihood weight leaves the effects of one repetition unchanged", {
  # Point priors leave only the cluster effects to sample. Given these, one
  # repetition is regressed on its estimate with the original sampling variance.
  d <- data.frame(y = c(.31,-.27,.10,.42), se = c(.17,.18,.21,.15), g = c(1,1,2,2), w = c(3,.5,1,2))
  point <- function(x) prior("point", list(x))
  fit <- function(cluster, plan = selection_model(), labels = d$g) do.call(bselmodel, c(list(yi = d$y, sei = d$se, weights = d$w, measure = "SMD",
    prior_effect = point(.2), prior_heterogeneity = point(.3), effect_direction = "positive",
    prior_bias = prior_weightfunction("one-sided", .05, wf_fixed(c(1,.6)), model = plan),
    chains = 1L, sample = 10L, adapt = 500L, burnin = 50L, seed = 1L, silent = TRUE, convergence_checks = NULL),
    if (cluster) list(cluster = labels, prior_heterogeneity_allocation = point(.6))))
  joint <- selection_model(other_random_effects = "integrate")
  fits <- list(simple = fit(FALSE), cluster = fit(TRUE), joint = fit(FALSE, joint))
  expect_null(.analysis(fits$cluster)$selection)
  expect_false(is.null(.analysis(fits$joint)$selection))
  for (name in names(fits)) {
    a <- .analysis(fits[[name]])
    within <- if (name == "cluster") .4 * .3^2 else .3^2
    center <- matrix(.2, 10L, 4L)
    if (name == "cluster") center <- center + .3 * sqrt(.6) * a$draws[, .auxiliary_names(a, "gamma")[a$cluster], drop = FALSE]
    gain <- within / (within + d$se^2)
    mean <- center + sweep(sweep(-center, 2L, d$y, "+"), 2L, gain, "*")
    moments <- .conditional_effect_moments(a)
    expect_lt(max(abs(as.matrix(blup(fits[[name]])) - mean)), 1e-10)
    expect_lt(max(abs(moments$mean - mean)), 1e-10)
    expect_lt(max(abs(sweep(as.matrix(moments$variance), 2L, gain * d$se^2, "-"))), 1e-10)
    for (type in c("true", "response")) {
      target <- attr(predict(fits[[name]], type = type, conditioning_depth = "estimate"), "RoBMA_target")
      expect_null(target$latent_augmentation)
    }
    # The fitted z density averages the selected density of a new report
    # over the conditional law of each effect.
    z <- c(-1, 0, 2)
    curve <- .z_slices(1:2, a, z, rep(0L, 3L), set_selection_likelihood_control(), "estimate", FALSE, !is.null(a$selection))
    density <- function(z, m, s, se) stats::integrate(function(t) {
      phi <- (m + s * t) / se
      stats::dnorm(t) * stats::dnorm(z, phi) * (if (z > stats::qnorm(.95)) 1 else .6) / (.6 + .4 * stats::pnorm(phi - stats::qnorm(.95)))
    }, -12, 12, rel.tol = 1e-10)$value
    expected <- vapply(z, function(z) vapply(1:2, function(i) {
      mean(mapply(density, z, mean[i, ], sqrt(gain) * d$se, d$se))
    }, 0), numeric(2L))
    expect_lt(max(abs(as.matrix(curve) - expected)), 1e-6)
  }
  # Repetitions share a cluster effect even if the cluster has one estimate.
  expect_error(fit(TRUE, joint, 1:4), "Repetitions of a weighted estimate share", class = "error")
})
