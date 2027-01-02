# Scores of deleted estimates and clusters average over the effect of the
# cluster. Independent integrals at fixed parameters give the references.
.point <- function(x) prior("point", list(x))

.loo_effect_case <- function(sign = 1, groups = c("b", "b", "a", "b"), weights = NULL, exempt = NULL, se = c(.1, .23, .25, .02)) {
  out <- list(y = sign * c(.25, -.07, .19, .06), se = se, sign = sign, groups = groups, mu = sign * .1, tau = .25, rho = .4,
              omega = .3, weights = if (is.null(weights)) rep(1, 4) else weights, exempt = if (is.null(exempt)) rep(FALSE, 4) else exempt)
  out$fit <- bselmodel(yi = out$y, sei = out$se, cluster = groups, weights = weights, measure = "SMD", bias_exempt = out$exempt,
    prior_effect = .point(out$mu), prior_heterogeneity = .point(out$tau), prior_heterogeneity_allocation = .point(out$rho),
    effect_direction = if (sign == 1) "positive" else "negative",
    prior_bias = prior_weightfunction(steps = .05, weights = wf_fixed(c(1, out$omega))),
    chains = 1L, sample = 6L, burnin = 0L, adapt = 0L, seed = 1L, silent = TRUE, convergence_checks = NULL)
  out
}

# Selected density of row j at y for the cluster effect z.
.loo_effect_density <- function(case, j, z, y = case$y[j]) {
  location <- case$mu + case$tau * sqrt(case$rho) * z
  sd <- sqrt(case$se[j]^2 + case$tau^2 * (1 - case$rho))
  if (case$exempt[j]) return(dnorm(y, location, sd))
  limit <- case$se[j] * qnorm(.95)
  weight <- ifelse(case$sign * y > limit, 1, case$omega)
  dnorm(y, location, sd) * weight / (case$omega + (1 - case$omega) * pnorm((case$sign * location - limit) / sd))
}

.loo_effect_integral <- function(case, rows, extra = function(z) 1) {
  z <- seq(-9, 9, length.out = 1001L)
  sum(dnorm(z) * Reduce(`*`, lapply(rows, function(j) .loo_effect_density(case, j, z)^case$weights[j]), rep(1, length(z))) * extra(z)) * (z[2L] - z[1L])
}

test_that("scores of selection models average over the effect of the cluster", {
  cases <- list(.loo_effect_case(), .loo_effect_case(sign = -1), .loo_effect_case(weights = c(2, .5, 1.5, 1), exempt = c(FALSE, TRUE, FALSE, FALSE)))
  for (case in cases) {
    estimate <- log_lik(case$fit)
    cluster <- log_lik(case$fit, unit = "cluster")
    expect_identical(attr(estimate, "retained_context"), "other_estimates")
    expect_identical(attr(cluster, "retained_context"), "new_cluster")
    expect_identical(colnames(cluster), c("log_lik_cluster[b]", "log_lik_cluster[a]"))
    others <- function(i) setdiff(which(case$groups == case$groups[i]), i)
    expected <- vapply(1:4, function(i) log(.loo_effect_integral(case, c(i, others(i))) / .loo_effect_integral(case, others(i))), 0)
    expect_lt(max(abs(sweep(estimate, 2L, expected))), 2e-5)
    expected <- c(log(.loo_effect_integral(case, c(1, 2, 4))), log(.loo_effect_integral(case, 3)))
    expect_lt(max(abs(sweep(cluster, 2L, expected))), 1e-5)
    # The sampled effects of the clusters do not enter.
    a <- .analysis(case$fit)
    moved <- as.list.environment(a)
    moved$draws[, .auxiliary_names(a, "gamma")] <- 2
    for (sets in list(NULL, a$cluster)) expect_identical(.effect_scores(moved, sets), .effect_scores(a, sets))
  }
})

test_that("LOO-PIT averages the selected law over the effect given the other estimates", {
  for (case in list(.loo_effect_case(), .loo_effect_case(sign = -1, weights = c(2, .5, 1.5, 1)))) {
    a <- .analysis(case$fit)
    student <- .studentized(a, matrix(1/6, 6L, 4L))
    for (i in 1:4) {
      others <- setdiff(which(case$groups == case$groups[i]), i)
      # The weights of the other estimates are powers, the new estimate has none.
      average <- function(y) .loo_effect_integral(case, others, function(z) .loo_effect_density(case, i, z, y)) / .loo_effect_integral(case, others)
      step <- .004
      limit <- case$sign * case$se[i] * qnorm(.95)
      y <- limit + step * (seq(-750, 749) + .5)
      density <- vapply(y, average, 0)
      mean <- sum(y * density) * step
      expect_lt(abs(sum(density) * step - 1), 1e-3)
      expect_lt(abs(case$y[i] - mean - student$resid[i]), 1e-3)
      expect_lt(abs(sqrt(sum((y - mean)^2 * density) * step) - student$se[i]), 1e-3)
      below <- limit + step * (seq(-750, 749) + 1) <= case$y[i]
      part <- sum(density[below]) * step
      last <- max(limit - 750 * step, (limit + step * (seq(-750, 749) + 1))[below])
      part <- part + average((last + case$y[i]) / 2) * (case$y[i] - last)
      expect_lt(abs(part - pnorm(student$z[i])), 1e-3)
    }
  }
})

test_that("scores of count models average over the effect of the cluster", {
  d <- data.frame(a = c(2, 3, 5, 4), b = c(3, 2, 4, 1), w = c(.6, 2, 1, 1), g = c("b", "b", "a", "b"))
  fit <- brma.glmm(ai = a, ci = b, n1i = rep(6, 4), n2i = rep(8, 4), prior_baserate = .point(.3), measure = "OR", cluster = g, weights = w, data = d,
    prior_effect = .point(.2), prior_heterogeneity = .point(.45), prior_heterogeneity_allocation = .point(.6),
    chains = 1L, sample = 6L, burnin = 5L, adapt = 0L, seed = 41L, convergence_checks = NULL, silent = TRUE)
  z <- seq(-9, 9, length.out = 801L)
  step <- z[2L] - z[1L]
  pair <- function(j) vapply(z, function(common) {
    half <- (.2 + .45 * (sqrt(.6) * common + sqrt(.4) * z)) / 2
    sum(dnorm(z) * dbinom(d$a[j], 6, plogis(qlogis(.3) + half)) * dbinom(d$b[j], 8, plogis(qlogis(.3) - half))) * step
  }, 0)^d$w[j]
  pairs <- lapply(1:4, pair)
  integral <- function(rows) sum(dnorm(z) * Reduce(`*`, pairs[rows], rep(1, length(z)))) * step
  expected <- log(c(integral(c(1, 2, 4)) / c(integral(c(2, 4)), integral(c(1, 4))), integral(3), integral(c(1, 2, 4)) / integral(1:2)))
  expect_lt(max(abs(sweep(log_lik(fit), 2L, expected))), 5e-5)
  expect_lt(max(abs(sweep(log_lik(fit, unit = "cluster"), 2L, log(c(integral(c(1, 2, 4)), integral(3)))))), 5e-5)
})

test_that("a multivariate model with effects of studies and estimates has the scores of the clustered model", {
  case <- .loo_effect_case()
  fit <- bselmodel.mv(yi = case$y, V = diag(case$se^2), random = list(~ 1 | g, ~ 1 | id), data = data.frame(g = case$groups, id = 1:4), measure = "SMD",
    prior_effect = .point(case$mu), effect_direction = "positive",
    prior_heterogeneity = prior_random(g = random_block(sd = .point(case$tau * sqrt(case$rho))), id = random_block(sd = .point(case$tau * sqrt(1 - case$rho)))),
    prior_bias = prior_weightfunction(steps = .05, weights = wf_fixed(c(1, case$omega))),
    chains = 1L, sample = 6L, burnin = 0L, adapt = 0L, seed = 1L, silent = TRUE, convergence_checks = NULL)
  expect_lt(max(abs(unclass(log_lik(fit))[1L, ] - unclass(log_lik(case$fit))[1L, ])), 1e-6)
  student <- lapply(list(fit, case$fit), function(f) .studentized(.analysis(f), matrix(1/6, 6L, 4L)))
  expect_lt(max(abs(student[[1L]]$z - student[[2L]]$z)), 1e-5)
})

test_that("default selection models can be compared with models that integrate the effects", {
  d <- data.frame(y = c(.3, .1, .4, .2, .5, .25), s = c(.1, .12, .15, .1, .2, .11), g = rep(1:3, each = 2))
  common <- list(yi = quote(y), sei = quote(s), cluster = quote(g), data = d, measure = "SMD", chains = 1L, sample = 200L, burnin = 100L, adapt = 100L,
                 seed = 1L, silent = TRUE, convergence_checks = NULL)
  weights <- function(...) prior_weightfunction("one-sided", .025, wf_fixed(c(1, .5)), model = selection_model(...))
  fits <- list(do.call(bselmodel, c(common, list(effect_direction = "positive", prior_bias = weights()))),
               do.call(bselmodel, c(common, list(effect_direction = "positive", prior_bias = weights(other_random_effects = "integrate")))), do.call(brma, common))
  for (unit in c("estimate", "cluster")) {
    scored <- lapply(fits, function(f) suppressWarnings(add_loo(f, unit = unit)))
    for (j in 2:3) expect_equal(nrow(suppressWarnings(loo_compare(scored[[1L]], scored[[j]], unit = unit))), 2L)
  }
})

test_that("a retained effect of every estimate is averaged in models without clusters", {
  se <- c(.1, .2, .15)
  y <- c(.3, .1, .25)
  fit <- bselmodel(yi = y, sei = se, measure = "SMD", prior_effect = .point(.1), prior_heterogeneity = .point(.2), effect_direction = "positive",
    prior_bias = prior_weightfunction("one-sided", .025, wf_fixed(c(1, .3)), model = selection_model(estimate_random_effects = "condition")),
    chains = 1L, sample = 6L, burnin = 0L, adapt = 0L, seed = 1L, silent = TRUE, convergence_checks = NULL)
  z <- seq(-9, 9, by = .01)
  cut <- qnorm(.975) * se
  expected <- vapply(1:3, function(i) {
    at <- .1 + .2 * z
    log(sum(dnorm(z) * dnorm(y[i], at, se[i]) * (if (y[i] > cut[i]) 1 else .3) / (.3 + .7 * pnorm(cut[i], at, se[i], lower.tail = FALSE))) * .01)
  }, 0)
  expect_lt(max(abs(sweep(log_lik(fit), 2L, expected))), 2e-5)
})

test_that("draws with equal publication weights have the scores and residuals of the integrals", {
  case <- function(...) .analysis(.loo_effect_case(...)$fit)
  pair <- data.frame(y = c(.32, -.07, .23, .48), se = c(.10, .20, .15, .13), study = c("a", "a", "b", "b"), drug = c("x", "z", "x", "z"), id = 1:4)
  V <- diag(pair$se^2)
  V[1, 2] <- V[2, 1] <- .4 * .1 * .2
  several <- function(random, sd, ...) .analysis(bselmodel.mv(yi = y, V = V, random = random, data = pair, measure = "SMD", effect_direction = "positive",
    prior_effect = .point(.1), prior_heterogeneity = do.call(prior_random, lapply(sd, function(x) random_block(sd = .point(x)))),
    prior_bias = prior_weightfunction("one-sided", .05, wf_fixed(c(1, .3)), model = selection_model(...)),
    chains = 1L, sample = 6L, burnin = 0L, adapt = 0L, seed = 1L, silent = TRUE, convergence_checks = NULL))
  cases <- list(case(), case(sign = -1, weights = c(2, .5, 1.5, 1), exempt = c(FALSE, TRUE, FALSE, FALSE)),
    several(list(~ 1 | study, ~ 1 | id), list(study = .2, id = .1)),
    several(list(~ 1 | study, ~ 1 | drug, ~ 1 | id), list(study = .2, drug = .15, id = .1), estimate_random_effects = "condition"),
    several(list(~ 1 | study, ~ 1 | drug), list(study = .2, drug = .15), weight_rule = "best", group = "study"))
  for (a in cases) {
    a <- as.list.environment(a, all.names = TRUE)
    omega <- grep("^omega\\[", colnames(a$draws))
    # All weights of some draws are .6, and those of the others keep their values.
    a$draws[c(2, 5), omega] <- .6
    law <- .effect_law(a)
    expect_identical(which(.normal_draws(law)), c(2L, 5L))
    exact <- .estimate_scores(law, a$y)
    with_mocked_bindings(numeric <- .estimate_scores(.effect_law(a), a$y), .normal_draws = function(law) logical(law$n))
    expect_lt(max(abs(exact$score - numeric$score)), 1e-6)
    for (part in c("mean", "variance", "cdf", "log_lower", "log_upper")) expect_lt(max(abs(exact$moments[[part]] - numeric$moments[[part]])), 1e-6)
    expect_equal(exact$score, .estimate_scores(law)$score)
  }
})

test_that("residuals after leave-one-out cross-validation are computed once", {
  fit <- suppressWarnings(add_loo(.loo_effect_case()$fit))
  calls <- 0
  original <- .studentized
  count <- function(...) {
    calls <<- calls + 1
    original(...)
  }
  local_mocked_bindings(.studentized = count)
  residuals <- rstudent(fit)
  expect_identical(rstudent(fit), residuals)
  expect_identical(influence(fit)$inf$rstudent, residuals$z)
  renamed <- rstudent(update(fit, slab = paste("study", 1:4)))
  expect_identical(rownames(renamed), paste("study", 1:4))
  expect_identical(unname(as.matrix(renamed)), unname(as.matrix(residuals)))
  expect_equal(calls, 1)
  # new weights need new residuals
  again <- suppressWarnings(add_loo(fit, r_eff = .5))
  expect_equal(dim(rstudent(again)), c(4L, 3L))
  expect_equal(calls, 2)
})
