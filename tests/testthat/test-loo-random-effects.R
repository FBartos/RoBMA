# Scores of selection models with several random effects against integrals over the effects at fixed parameters
.effects_data <- data.frame(y = c(.32, -.07, .23, .48), se = c(.10, .20, .15, .13), study = c("a", "a", "b", "b"),
                            drug = c("x", "z", "x", "z"), id = 1:4, dose = c(0, 1, 1, 0))

.effects_fit <- function(random, sd, V = diag(.effects_data$se^2), sample = 5L, ...) {
  point <- function(x) prior("point", list(x))
  bselmodel.mv(yi = y, V = V, random = random, data = .effects_data, measure = "SMD", effect_direction = "positive", prior_effect = point(.1),
    prior_heterogeneity = do.call(prior_random, lapply(sd, function(x) random_block(sd = point(x)))),
    prior_bias = prior_weightfunction("one-sided", .05, wf_fixed(c(1, .3)), model = selection_model(...)),
    chains = 1L, sample = sample, burnin = 100L, adapt = 100L, seed = 10L, silent = TRUE, convergence_checks = NULL)
}

# Likelihood of estimate i given its effect, with SD `h` of the integrated effect
.effects_density <- function(i, effect, h) {
  d <- .effects_data[i, ]
  limit <- d$se * qnorm(.95)
  s <- sqrt(d$se^2 + h^2)
  dnorm(d$y, .1 + effect, s) * (if (d$y > limit) 1 else .3) / (.3 + .7 * pnorm(.1 + effect - limit, sd = s))
}

test_that("nested effects are averaged for deleted studies", {
  z <- seq(-6, 6, by = .1)
  weight <- dnorm(z) * .1
  for (condition in c(FALSE, TRUE)) {
    fit <- .effects_fit(list(~ 1 | study, ~ 1 | id), list(study = .2, id = .1), estimate_random_effects = if (condition) "condition" else "integrate")
    row <- function(i, effect) if (!condition) .effects_density(i, effect, .1) else
      vapply(effect, function(x) sum(weight * .effects_density(i, x + .1 * z, 0)), 0)
    rows <- vapply(1:4, row, z, effect = .2 * z)
    integral <- function(i) log(sum(weight * apply(rows[, i, drop = FALSE], 1L, prod)))
    expect_lt(max(abs(sweep(log_lik(fit, unit = "study"), 2L, c(integral(1:2), integral(3:4))))), 1e-4)
    expect_lt(max(abs(sweep(log_lik(fit), 2L, c(integral(1:2) - c(integral(2), integral(1)), integral(3:4) - c(integral(4), integral(3)))))), 1e-4)
  }
})

test_that("intercepts and slopes of a deleted study are averaged jointly", {
  fit <- .effects_fit(list(intercept = ~ 1 | study, slope = ~ 0 + dose | study, ~ 1 | id), list(intercept = .2, slope = .15, id = .1))
  # The predictor is scaled.
  K <- .analysis(fit)$mv$kernel[[2L]]
  dose <- sqrt(diag(K)) * ifelse(.effects_data$dose == 1, 1, if (K[1L, 2L] < 0) -1 else 1)
  grid <- expand.grid(a = seq(-6, 6, by = .1), b = seq(-6, 6, by = .1))
  weight <- dnorm(grid$a) * dnorm(grid$b) * .01
  expected <- vapply(list(1:2, 3:4), function(rows) {
    log(sum(weight * Reduce(`*`, lapply(rows, function(i) .effects_density(i, .2 * grid$a + .15 * dose[i] * grid$b, .1)))))
  }, 0)
  expect_lt(max(abs(sweep(log_lik(fit, unit = "study"), 2L, expected))), 1e-4)
})

test_that("correlated sampling errors enter the publication event of a pair", {
  V <- diag(.effects_data$se^2)
  V[1, 2] <- V[2, 1] <- .4 * .1 * .2
  fit <- .effects_fit(list(~ 1 | study, ~ 1 | id), list(study = .2, id = .1), V = V)
  z <- seq(-6, 6, by = .1)
  limit <- .effects_data$se * qnorm(.95)
  # The common part of both errors and the residual SDs
  common <- sqrt(.4) * .effects_data$se[1:2]
  rest <- sqrt(.6 * .effects_data$se[1:2]^2 + .01)
  C <- matrix(c(common[1]^2 + rest[1]^2, prod(common), prod(common), common[2]^2 + rest[2]^2), 2L)
  prob <- function(mean, rows) vapply(mean, function(m) sum(dnorm(z) * .1 * Reduce(`*`, lapply(rows, function(j) {
    .3 + .7 * pnorm(m + common[j] * z - limit[j], sd = rest[j])
  }))), 0)
  joint <- vapply(.1 + .2 * z, function(m) {
    r <- .effects_data$y[1:2] - m
    exp(-.5 * sum(r * solve(C, r))) / (2 * pi * sqrt(det(C))) * .3
  }, 0) / prob(.1 + .2 * z, 1:2)
  # Estimate 1 or 2 alone with the publication of its neighbour averaged out
  alone <- vapply(1:2, function(i) vapply(seq_along(z), function(k) {
    m <- .1 + .2 * z[k]
    j <- 3L - i
    mean <- m + C[1, 2] / C[i, i] * (.effects_data$y[i] - m)
    sd <- sqrt(C[j, j] - C[1, 2]^2 / C[i, i])
    dnorm(.effects_data$y[i], m, sqrt(C[i, i])) * c(1, .3)[i] * (.3 + .7 * pnorm(mean - limit[j], sd = sd))
  }, 0) / prob(.1 + .2 * z, 1:2), z)
  integral <- function(x) log(sum(dnorm(z) * .1 * x))
  expect_lt(max(abs(sweep(log_lik(fit, unit = "study")[, 1L, drop = FALSE], 2L, integral(joint)))), 1e-4)
  expect_lt(max(abs(sweep(log_lik(fit)[, 1:2], 2L, integral(joint) - c(integral(alone[, 2L]), integral(alone[, 1L]))))), 1e-4)
})

test_that("LOO of crossed effects agrees with the densities without the deleted estimates", {
  fit <- .effects_fit(list(~ 1 | study, ~ 1 | drug, ~ 1 | id), list(study = .2, drug = .15, id = .1), sample = 4000L)
  grid <- as.matrix(expand.grid(rep(list(seq(-4.5, 4.5, by = .375)), 4L)))
  weight <- exp(rowSums(dnorm(grid, log = TRUE)))
  rows <- vapply(1:4, function(i) .effects_density(i, .2 * grid[, match(.effects_data$study[i], c("a", "b"))] +
                                                      .15 * grid[, 2L + match(.effects_data$drug[i], c("x", "z"))], .1), weight)
  integral <- function(i) log(sum(weight * apply(rows[, i, drop = FALSE], 1L, prod)))
  sets <- list(estimate = 1:4, study = .effects_data$study, drug = .effects_data$drug)
  for (unit in names(sets)) {
    score <- log_lik(fit, unit = unit)
    for (g in seq_len(ncol(score))) {
      ratio <- exp(-unclass(score)[, g])
      exact <- exp(integral(which(sets[[unit]] != unique(sets[[unit]])[g])) - integral(1:4))
      expect_lt(abs(mean(ratio) / exact - 1), 6 * sd(ratio) / exact / sqrt(length(ratio)))
    }
  }
  # These scores depend on sampled effects. WAIC is then not comparable with other models.
  expect_false(attr(log_lik(fit), "RoBMA_target")$retained_random_context == "none")
  nested <- .effects_fit(list(~ 1 | study, ~ 1 | id), list(study = .2, id = .1))
  expect_identical(attr(log_lik(nested), "RoBMA_target")$retained_random_context, "none")
})

test_that("LOO-PIT resolves estimates that are much more precise than the random effects", {
  point <- function(x) prior("point", list(x))
  fit <- function(y, se, ...) suppressWarnings(add_loo(bselmodel(yi = y, sei = se, measure = "SMD", effect_direction = "positive", prior_effect = point(.1),
    prior_heterogeneity = point(.25), chains = 1L, sample = 10L, burnin = 0L, adapt = 0L, seed = 1L, silent = TRUE, convergence_checks = NULL, ...)))
  bias <- function(...) prior_weightfunction("one-sided", .05, wf_fixed(c(1, .3)), model = selection_model(...))
  y <- c(.58, .1, .25, -.1, .15, .12)
  for (se in c(.3, .12)) {
    exempt <- fit(y, c(.01, rep(se, 5L)), bias_exempt = c(TRUE, rep(FALSE, 5L)), prior_bias = bias(estimate_random_effects = "condition"))
    expect_equal(rstudent(exempt)$z[1L], .48 / sqrt(.25^2 + .01^2), tolerance = 1e-5)
  }
  # Selected, in a cluster of its own with all heterogeneity between clusters
  selected <- fit(y, c(.01, rep(.12, 5L)), cluster = c(1, 2, 2, 3, 3, 4), prior_heterogeneity_allocation = point(1), prior_bias = bias())
  z <- seq(-8, 8, by = .001)
  limit <- .01 * qnorm(.95)
  at <- .1 + .25 * z
  below <- pnorm((limit - at) / .01)
  cdf <- sum(dnorm(z) * (.3 * below + pnorm((.58 - at) / .01) - below) / (.3 + .7 * (1 - below))) * .001
  expect_equal(rstudent(selected)$z[1L], qnorm(cdf), tolerance = 1e-4)
})

test_that("WAIC records whether scores with conditioned sampling errors average over the clusters", {
  point <- function(x) prior("point", list(x))
  fit <- function(rho, bias = prior_weightfunction("one-sided", .05, wf_fixed(c(1, .3)), model = selection_model(known_sampling_variance = "condition"))) {
    args <- list(yi = c(.3, .1, .4, .2), sei = rep(.2, 4L), cluster = c(1, 1, 2, 2), measure = "SMD", effect_direction = "positive", prior_effect = point(.1),
                 prior_heterogeneity = point(.18), prior_heterogeneity_allocation = point(rho), chains = 1L, sample = 20L, burnin = 20L, adapt = 20L, seed = 1L,
                 silent = TRUE, convergence_checks = NULL)
    if (is.null(bias)) do.call(brma, args[names(args) != "effect_direction"]) else do.call(bselmodel, c(args, list(prior_bias = bias)))
  }
  score <- function(x) suppressWarnings(waic(x, unit = "cluster"))
  averaged <- score(fit(1))
  sampled <- score(fit(.5))
  # Without heterogeneity within clusters selection does not change the density of the estimates.
  ordinary <- score(fit(1, bias = NULL))
  expect_equal(averaged$pointwise, ordinary$pointwise, tolerance = 1e-10)
  expect_equal(nrow(suppressWarnings(loo_compare(averaged, ordinary, unit = "cluster"))), 2L)
  expect_error(loo_compare(averaged, sampled, unit = "cluster"), "retained context")
})
