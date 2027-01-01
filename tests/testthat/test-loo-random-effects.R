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

# Log score of the rows D of normal outcomes y given the other rows and the part of the effects `x` that is independent of x_D.
# `R` is the covariance of the effects and `G` that of the residuals.
.normal_deletion <- function(y, R, G, x, D) {
  value <- svd(R[D, D, drop = FALSE])
  use <- value$d > 1e-9 * value$d[1L]
  A <- R[, D, drop = FALSE] %*% value$v[, use, drop = FALSE] %*% (t(value$u[, use, drop = FALSE]) / value$d[use])
  S <- G + A %*% R[D, , drop = FALSE]
  density <- function(r, use) {
    if (!any(use)) return(0)
    L <- chol(S[use, use, drop = FALSE])
    -sum(log(diag(L))) - .5 * sum(backsolve(L, r[use], transpose = TRUE)^2) - .5 * sum(use) * log(2 * pi)
  }
  apply(x, 1L, function(row) {
    r <- y - row + drop(A %*% row[D])
    density(r, rep(TRUE, length(y))) - density(r, !seq_along(y) %in% D)
  })
}

test_that("effects of other studies, slopes and labs are averaged together with those of the deleted study", {
  # With weights of almost one the scores have a closed form.
  set.seed(2)
  d <- data.frame(region = rep(1:2, each = 8), study = rep(1:4, each = 4), lab = rep(1:8, each = 2), id = 1:16, dose = rep(c(-1, 0, 1, 2), 4), se = runif(16, .08, .15))
  d$y <- .1 + rnorm(4, 0, .25)[d$study] + rnorm(4, 0, .15)[d$study] * d$dose + rnorm(16, 0, .1) + rnorm(16, 0, d$se)
  V <- .6 * outer(d$se, d$se) * outer(d$study, d$study, "==")
  diag(V) <- d$se^2
  point <- function(x) prior("point", list(x))
  deviation <- function(random, sd, V, unit, ...) {
    fit <- bselmodel.mv(yi = y, V = V, random = random, data = d, measure = "SMD", effect_direction = "positive", prior_effect = point(.1),
      prior_heterogeneity = do.call(prior_random, lapply(sd, function(x) random_block(sd = point(x)))),
      prior_bias = prior_weightfunction("one-sided", .05, wf_fixed(c(1, 1 - 1e-7)), model = selection_model(...)),
      chains = 1L, sample = 10L, burnin = 100L, adapt = 100L, seed = 10L, silent = TRUE, convergence_checks = NULL)
    a <- .analysis(fit)
    conditioned <- names(a$mv$terms) %in% a$selection$keys[a$selection$retained]
    parts <- Map(function(K, s) s^2 * K, a$mv$kernel, unlist(sd))
    R <- Reduce(`+`, parts[conditioned])
    G <- Reduce(`+`, parts[!conditioned], V)
    x <- Reduce(`+`, .selection_frame(a, a$draws, .location(a), .tau_draws(a))$retained_blocks[a$selection$retained])
    sets <- if (unit == "estimate") as.list(1:16) else split(1:16, d[[unit]])
    max(abs(log_lik(fit, unit = unit) - vapply(sets, function(D) .normal_deletion(d$y - .1, R, G, x, D), numeric(10L))))
  }
  diagonal <- diag(d$se^2)
  slopes <- list(~ 1 | region, ~ 1 | study, slope = ~ 0 + dose | study, ~ 1 | id)
  expect_lt(deviation(slopes, list(region = .15, study = .2, slope = .15, id = .1), diagonal, "study"), 1e-5)
  nested <- list(~ 1 | study, ~ 1 | lab, ~ 1 | id)
  expect_lt(deviation(nested, list(study = .2, lab = .15, id = .1), V, "study"), 1e-5)
  for (unit in c("estimate", "lab")) {
    expect_lt(deviation(nested, list(study = .2, lab = .1, id = .15), V, unit, estimate_random_effects = "condition"), 1e-5)
  }
})

test_that("an event that crosses the deleted study leaves a wide likelihood of the other estimates", {
  d <- data.frame(y = c(.25, .05, .22, -.04), se = .08, study = c(1, 1, 2, 2), pub = c(1, 2, 1, 2))
  point <- function(x) prior("point", list(x))
  fit <- bselmodel(yi = y, sei = se, cluster = study, data = d, measure = "SMD", effect_direction = "positive", prior_effect = point(.1),
    prior_heterogeneity = point(.25), prior_heterogeneity_allocation = point(0),
    prior_bias = prior_weightfunction("one-sided", .05, wf_fixed(c(1, .3)), model = selection_model(estimate_random_effects = "condition", weight_rule = "best", group = "pub")),
    chains = 1L, sample = 40L, burnin = 100L, adapt = 100L, seed = 10L, silent = TRUE, convergence_checks = NULL)
  a <- .analysis(fit)
  x <- .1 + Reduce(`+`, Filter(length, .selection_frame(a, a$draws, .location(a), .tau_draws(a))$retained_blocks))
  z <- seq(-8, 8, by = .01)
  effect <- .1 + .25 * z
  limit <- .08 * qnorm(.95)
  # Without variation between the clusters the two deleted estimates are independent.
  part <- function(i) {
    other <- c(3, 4, 1, 2)[i]
    below <- pnorm(limit, effect, .08)
    best <- 1 - .7 * outer(below, pnorm(limit, x[, other], .08))
    selected <- if (max(d$y[c(i, other)]) > limit) 1 else .3
    log(colSums(dnorm(z) * dnorm(d$y[i], effect, .08) * selected / best) / colSums(dnorm(z) * (if (d$y[other] > limit) 1 else 1 - .7 * below) / best))
  }
  expected <- cbind(part(1) + part(2), part(3) + part(4))
  error <- log_lik(fit, unit = "cluster") - expected
  expect_lt(max(abs(error)), .05)
  expect_lt(abs(mean(error)), .005)
})

test_that("estimates of a correlated pair and of an integrated study resolve their contrast", {
  point <- function(x) prior("point", list(x))
  z <- seq(-8, 8, by = .002)
  limit <- function(se) se * qnorm(.95)
  # Two estimates with a common part of their errors, and effects with opposite signs
  se <- .1
  r <- .88
  fit <- suppressWarnings(bselmodel.mv(yi = c(-.06, .26, .05, .22), V = {V <- diag(se^2, 4); V[1, 2] <- V[2, 1] <- r * se^2; V}, random = ~ 0 + dose | study,
    data = data.frame(dose = rep(c(-1, 1), 2), study = c(1, 1, 2, 2)), measure = "SMD", effect_direction = "positive", standardize_continuous_predictors = FALSE,
    prior_effect = point(.1), prior_heterogeneity = point(.25), prior_bias = prior_weightfunction("one-sided", .05, wf_fixed(c(1, .3)), model = selection_model()),
    chains = 1L, sample = 5L, burnin = 100L, adapt = 100L, seed = 1L, silent = TRUE, convergence_checks = NULL))
  common <- seq(-8, 8, by = .05)
  value <- vapply(seq(-8, 8, by = .01), function(b) {
    mean <- .1 + .25 * b * c(-1, 1)
    residual <- c(-.06, .26) - mean
    density <- exp(-sum(residual * solve(matrix(c(1, r, r, 1), 2) * se^2, residual)) / 2) / (2 * pi * se^2 * sqrt(1 - r^2)) * .3
    publish <- lapply(mean, function(m) .3 + .7 * pnorm(m + sqrt(r) * se * common - limit(se), sd = sqrt(1 - r) * se))
    c(density / sum(dnorm(common) * .05 * publish[[1]] * publish[[2]]), dnorm(b) * .01)
  }, numeric(2L))
  expect_lt(max(abs(log_lik(fit, unit = "study")[, 1L] - log(sum(value[1L, ] * value[2L, ])))), 1e-3)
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
  # Each draw averages both effects of the deleted estimates, and the rest keeps its value.
  covariance <- .04 * outer(.effects_data$study, .effects_data$study, "==") + .0225 * outer(.effects_data$drug, .effects_data$drug, "==")
  a <- .analysis(fit)
  x <- Reduce(`+`, Filter(length, .selection_frame(a, a$draws[1:3, ], .location(a)[1:3, ], .tau_draws(a)[1:3, ])$retained_blocks))
  z <- as.matrix(expand.grid(rep(list(seq(-6, 6, by = .1)), 2L)))
  score <- unclass(log_lik(fit, unit = "study"))
  for (g in 1:2) {
    D <- which(.effects_data$study == c("a", "b")[g])
    L <- t(chol(covariance[D, D]))
    M <- covariance[, D] %*% t(solve(L))
    for (i in 1:3) {
      rest <- x[i, ] - drop(M %*% solve(L, x[i, D]))
      density <- vapply(1:4, function(j) .effects_density(j, rest[j] + drop(z %*% M[j, ]), .1), numeric(nrow(z)))
      others <- exp(-.5 * rowSums(z^2)) * apply(density[, -D], 1L, prod)
      expect_lt(abs(score[i, g] - log(sum(others * apply(density[, D], 1L, prod)) / sum(others))), .03)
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

test_that("WAIC distinguishes fitted effects of the deleted estimates from those of the others", {
  point <- function(x) prior("point", list(x))
  d <- data.frame(y = c(.25, -.11, .22, .11), se = c(.11, .12, .18, .11), cluster = c(1, 1, 2, 2), pub = c(1, 2, 1, 2))
  fit <- function(...) bselmodel(yi = y, sei = se, cluster = cluster, data = d, measure = "SMD", effect_direction = "positive",
    prior_effect = point(.1), prior_heterogeneity = point(.24), prior_heterogeneity_allocation = point(.65),
    prior_bias = prior_weightfunction("one-sided", .05, wf_fixed(c(1, .25)), model = selection_model(...)),
    chains = 1L, sample = 10L, burnin = 20L, adapt = 20L, seed = 1L, silent = TRUE, convergence_checks = NULL)
  score <- function(x) suppressWarnings(waic(x, unit = "cluster"))
  # The first model averages the effect of the deleted cluster given the other. The second keeps its fitted value.
  others <- score(fit(weight_rule = "best", group = "pub"))
  own <- score(fit(known_sampling_variance = "condition"))
  expect_error(loo_compare(others, own), "retained context")
})
