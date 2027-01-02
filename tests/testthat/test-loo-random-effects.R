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
  # Two effects for each of eight estimates of a region
  expect_lt(deviation(list(~ 1 | region, ~ 1 | study, slope = ~ 0 + dose | study, ~ 1 | id), list(region = .15, study = .2, slope = .15, id = .1), V, "region",
                      estimate_random_effects = "condition"), 1e-5)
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
  # The effects of the deleted estimates are all averaged.
  expect_identical(attr(log_lik(fit), "RoBMA_target")$sampled_effects, character())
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

# Five estimates in two clusters with fixed parameters and publication conditioned on the cluster effects and the sampling errors
.conditioned_data <- data.frame(y = c(.38, .05, .31, .12, .29), se = c(.15, .18, .16, .2, .17), g = c(1, 1, 1, 2, 2))

.conditioned_fit <- function(...) {
  point <- function(x) prior("point", list(x))
  bselmodel(yi = y, sei = se, data = .conditioned_data, cluster = g, measure = "SMD", effect_direction = "positive", prior_effect = point(.1),
    prior_heterogeneity = point(.25), prior_heterogeneity_allocation = point(.5),
    prior_bias = prior_weightfunction("one-sided", .025, wf_fixed(c(1, .2)), model = selection_model(known_sampling_variance = "condition", ...)),
    chains = 1L, sample = 6L, burnin = 50L, adapt = 100L, seed = 3L, silent = TRUE, convergence_checks = NULL)
}

test_that("scores with conditioned sampling errors average over the cluster effects", {
  d <- .conditioned_data
  a <- .analysis(fit <- .conditioned_fit())
  within <- .25 / sqrt(2)
  cut <- d$se * qnorm(.975)
  grid <- seq(-7, 7, length.out = 701)
  x <- within * seq(-6, 6, length.out = 121)
  prior <- dnorm(x, 0, within) * diff(x)[1L]
  # The likelihood of an estimate given the cluster effect, averaged over its error
  likelihood <- function(i, y) vapply(x, function(x) {
    v <- 1 / (1 / d$se[i]^2 + 1 / within^2)
    e <- v * (y - .1 - x) / within^2 + sqrt(v) * grid
    published <- .2 + .8 * pnorm(cut[i], .1 + x + e, within, lower.tail = FALSE)
    dnorm(y, .1 + x, sqrt(d$se[i]^2 + within^2)) * (if (y >= cut[i]) 1 else .2) * sum(dnorm(grid) / published) * diff(grid)[1L]
  }, 0)
  given <- sapply(1:5, function(i) likelihood(i, d$y[i]))
  score <- log_lik(fit)
  cluster <- log_lik(fit, unit = "cluster")
  moments <- .loo_predictive_normal(a)
  expect_lt(diff(range(score[, 1L])), 1e-10)
  for (g in 1:2) expect_lt(max(abs(cluster[, g] - log(sum(prior * apply(given[, d$g == g], 1L, prod))))), 1e-4)
  outcome <- seq(-1.5, 2, length.out = 701)
  for (i in 1:5) {
    rest <- prior * apply(given[, d$g == d$g[i] & 1:5 != i, drop = FALSE], 1L, prod)
    rest <- rest / sum(rest)
    expect_lt(max(abs(score[, i] - log(sum(rest * given[, i])))), 1e-4)
    if (i != 4L) next
    density <- vapply(outcome, function(y) sum(rest * likelihood(i, y)), 0)
    density <- density / sum(density)
    mean <- sum(density * outcome)
    expect_lt(max(abs(moments$mean[, i] - mean)), .002)
    expect_lt(max(abs(moments$variance[, i] - sum(density * (outcome - mean)^2))), .001)
  }
})

test_that("scores of a best-result study with conditioned sampling errors keep the errors of the other estimates only", {
  d <- .conditioned_data
  a <- .analysis(fit <- .conditioned_fit(weight_rule = "best", group = "g"))
  error <- .selection_frame(a, a$draws, .location(a), .tau_draws(a))$sampled_error
  score <- log_lik(fit)
  cluster <- log_lik(fit, unit = "cluster")
  within <- .25 / sqrt(2)
  cut <- d$se * qnorm(.975)
  z <- seq(-6, 6, length.out = 121)
  p <- dnorm(z) * .1
  outcome <- seq(-1.5, 2, length.out = 351)
  for (s in 1:2) for (i in 4:5) {
    o <- 9L - i
    location <- .1 + outer(within * z, d$se[i] * z, "+")
    other <- .1 + within * z + error[s, o]
    base <- outer(p, p) * dnorm(d$y[o], other, within) / (1 - .8 * pnorm(cut[i], location, within) * pnorm(cut[o], other, within))
    density <- function(y) sum(base * dnorm(y, location, within)) * if (y >= cut[i] || d$y[o] >= cut[o]) 1 else .2
    truth <- log(density(d$y[i]) / sum(vapply(outcome, density, 0)) / diff(outcome)[1L])
    expect_lt(abs(score[s, i] - truth), .03)
  }
  # Both errors of a deleted cluster are averaged.
  joint <- vapply(within * z, function(x) {
    part <- lapply(4:5, function(i) list(density = p * dnorm(d$y[i], .1 + x + d$se[i] * z, within), below = pnorm(cut[i], .1 + x + d$se[i] * z, within)))
    sum(outer(part[[1L]]$density, part[[2L]]$density) / (1 - .8 * outer(part[[1L]]$below, part[[2L]]$below)))
  }, 0)
  expect_lt(max(abs(cluster[, 2L] - log(sum(p * joint) * if (any((d$y >= cut)[4:5])) 1 else .2))), .03)
})

test_that("correlated sampling errors of a deleted estimate have their law given the others", {
  point <- function(x) prior("point", list(x))
  d <- data.frame(y = c(.38, .05, .22), study = c(1, 1, 2), id = 1:3)
  V <- diag(c(.03, .04, .05))
  V[1, 2] <- V[2, 1] <- .02
  fit <- bselmodel.mv(y, V, data = d, random = list(~ 1 | study, ~ 1 | id), measure = "SMD", effect_direction = "positive", prior_effect = point(.1),
    prior_heterogeneity = prior_random(study = random_block(sd = point(.2)), id = random_block(sd = point(.15))),
    prior_bias = prior_weightfunction("one-sided", .025, wf_fixed(c(1, .2)), model = selection_model(known_sampling_variance = "condition")),
    chains = 1L, sample = 4L, burnin = 50L, adapt = 100L, seed = 3L, silent = TRUE, convergence_checks = NULL)
  a <- .analysis(fit)
  error <- .selection_frame(a, a$draws, .location(a), .tau_draws(a))$sampled_error
  score <- log_lik(fit)
  cut <- sqrt(diag(V)) * qnorm(.975)
  z <- seq(-6, 6, length.out = 121)
  p <- dnorm(z) * .1
  factor <- function(i, y, location) dnorm(y, location, .15) * (if (y >= cut[i]) 1 else .2) / (1 - .8 * pnorm(cut[i], location, .15))
  for (s in 1:2) for (i in 1:2) {
    o <- 3L - i
    location <- .1 + outer(.2 * z, V[1, 2] / V[o, o] * error[s, o] + sqrt(V[i, i] - V[1, 2]^2 / V[o, o]) * z, "+")
    rest <- p * factor(o, d$y[o], .1 + .2 * z + error[s, o])
    expect_lt(abs(score[s, i] - log(sum(outer(rest, p) * factor(i, d$y[i], location)) / sum(rest))), .03)
  }
})

# Eight estimates in four clusters for models with fixed parameters
.cluster_data <- data.frame(y = c(.25, -.11, .22, .11, .06, .12, .25, -.06), se = c(.11, .12, .18, .11, .10, .14, .12, .15), cluster = rep(1:4, each = 2))

.cluster_bias <- function(...) prior_weightfunction("one-sided", .05, wf_fixed(c(1, .25)), model = selection_model(...))

.cluster_fit <- function(rho = NULL, pub = 1:8, sample = 10L, ...) {
  point <- function(x) prior("point", list(x))
  data <- cbind(.cluster_data, pub = pub)
  args <- list(yi = data$y, sei = data$se, data = data, measure = "SMD", effect_direction = "positive", prior_effect = point(.1),
               prior_heterogeneity = point(.24), chains = 1L, sample = sample, burnin = 20L, adapt = 100L, seed = 1L, silent = TRUE, convergence_checks = NULL)
  bias <- list(...)
  if (!missing(pub)) bias <- c(bias, list(weight_rule = "best", group = "pub"))
  if (!is.null(rho)) args <- c(args, list(cluster = .cluster_data$cluster, prior_heterogeneity_allocation = point(rho)))
  do.call(bselmodel, c(args, list(prior_bias = do.call(.cluster_bias, bias))))
}

test_that("WAIC does not condition on effects without variance", {
  quiet <- function(...) suppressWarnings(waic(...))
  for (sampling in c(FALSE, TRUE)) {
    fit <- function(rho) if (sampling) .cluster_fit(rho, known_sampling_variance = "condition") else .cluster_fit(rho, pub = rep(1:2, 4))
    none <- quiet(fit(NULL))
    zero <- quiet(fit(0))
    expect_equal(zero$pointwise, none$pointwise, tolerance = 1e-10)
    expect_no_warning(loo_compare(zero, none))
    # Models with other random effects can be compared, because the effects of a deleted estimate are averaged.
    expect_no_warning(loo_compare(zero, quiet(fit(.65))))
  }
})

test_that("the score of a draw does not depend on effects of other draws", {
  # Studies of six estimates with a best-result rule: six effects if the estimates have their own, and two otherwise
  point <- function(x) prior("point", list(x))
  d <- data.frame(study = rep(1:2, each = 6), lab = rep(1:4, each = 3), id = 1:12, y = c(.24, .19, .27, -.11, -.04, .02, .08, .23, .09, .16, .03, .24))
  fit <- RoBMA.mv(yi = y, V = diag(.14^2, 12), data = d, random = list(~ 1 | study, ~ 1 | lab, ~ 1 | id), measure = "SMD", effect_direction = "positive",
    prior_effect = point(.1), prior_effect_null = NULL, prior_heterogeneity = point(.22), prior_heterogeneity_null = point(0), prior_bias_null = NULL,
    prior_bias = .cluster_bias(weight_rule = "best", group = "study", estimate_random_effects = "condition"),
    chains = 1L, sample = 60L, burnin = 100L, adapt = 100L, seed = 10L, silent = TRUE, convergence_checks = NULL)
  a <- as.list.environment(.analysis(fit), all.names = TRUE)
  variance <- .mv_weights(a, a$draws) * .tau_draws(a)[, 1L]^2
  labs <- variance[, 3L] == 0 & variance[, 2L] > 0
  expect_true(any(labs) && any(variance[, 3L] > 0))
  score <- log_lik(fit, unit = "study")[labs, , drop = FALSE]
  alone <- a
  alone$draws <- a$draws[labs, , drop = FALSE]
  alone$chain <- a$chain[labs]
  expect_equal(unname(score), .effect_scores(alone, d$study), ignore_attr = TRUE, tolerance = 1e-3)
  # The two effects of a study integrated on a grid
  z <- as.matrix(expand.grid(seq(-6, 6, by = .1), seq(-6, 6, by = .1)))
  weight <- stats::dnorm(z[, 1L]) * stats::dnorm(z[, 2L]) * .01
  for (i in head(which(labs), 3L)) for (s in 1:2) {
    at <- which(d$study == s)
    root <- chol(variance[i, 1L] + diag(variance[i, 2L], 2L))
    effect <- (z %*% root)[, d$lab[at] - 2 * (s - 1)]
    density <- rowSums(matrix(stats::dnorm(rep(d$y[at], each = nrow(z)), .1 + effect, .14, log = TRUE), nrow(z)))
    none <- rowSums(matrix(stats::pnorm(stats::qnorm(.95) * .14, .1 + effect, .14, log.p = TRUE), nrow(z)))
    observed <- if (any(d$y[at] > stats::qnorm(.95) * .14)) 1 else .25
    expect_lt(abs(score[match(i, which(labs)), s] - log(sum(weight * exp(density) * observed / (1 - .75 * exp(none))))), .03)
  }
})

test_that("residuals and influence accept predictive means on one side of an estimate and draws without heterogeneity", {
  point <- function(x) prior("point", list(x))
  for (condition in c("integrate", "condition")) {
    fit <- RoBMA(yi = .cluster_data$y, sei = .cluster_data$se, cluster = .cluster_data$cluster, measure = "SMD", effect_direction = "positive",
      prior_effect = point(.1), prior_effect_null = NULL, prior_heterogeneity = point(.2), prior_heterogeneity_null = point(0),
      prior_heterogeneity_allocation = point(.5), prior_bias_null = prior_none(), prior_bias = .cluster_bias(estimate_random_effects = condition),
      chains = 1L, sample = 100L, burnin = 100L, adapt = 100L, seed = 11L, silent = TRUE, convergence_checks = NULL)
    fit <- suppressWarnings(add_loo(fit))
    draws <- .analysis(fit)$draws
    # The distribution of the first estimate given the second of its cluster, at the parameters of each draw
    cdf <- function(tau, omega) {
      z <- seq(-8, 8, by = .04)
      weight <- stats::dnorm(z) * .04
      own <- tau * sqrt(.5) * (condition == "condition") * z
      sd <- sqrt(.cluster_data$se^2 + (condition == "integrate") * tau^2 / 2)
      cut <- stats::qnorm(.95) * .cluster_data$se
      y <- .cluster_data$y
      mean <- outer(.1 + tau * sqrt(.5) * z, own, `+`)
      average <- function(x) drop(x %*% weight)
      mass <- function(i) omega + (1 - omega) * stats::pnorm(mean - cut[i], sd = sd[i])
      other <- average(stats::dnorm(y[2L], mean, sd[2L]) * (if (y[2L] > cut[2L]) 1 else omega) / mass(2L))
      below <- average((stats::pnorm(y[1L], mean, sd[1L]) - (1 - omega) * stats::pnorm(min(cut[1L], y[1L]), mean, sd[1L])) / mass(1L))
      sum(weight * other * below) / sum(weight * other)
    }
    expected <- sum(loo_weights(fit)[, 1L] * mapply(cdf, draws[, "tau"], draws[, "omega[2]"]))
    expect_equal(suppressWarnings(rstudent(fit))$z[1L], stats::qnorm(expected), tolerance = 1e-5)
    expect_true(all(is.finite(suppressWarnings(influence(fit))$inf$z)))
  }
  # All sampled heterogeneity is positive, and the mean of estimate 20 is always below its center.
  d <- metadat::dat.konstantopoulos2011
  fit <- bselmodel(yi = yi, vi = vi, cluster = district, data = d, measure = "SMD", prior_effect = point(.1), prior_heterogeneity = point(.3),
    prior_heterogeneity_allocation = point(.8), prior_bias = .cluster_bias(), effect_direction = "positive",
    chains = 1L, sample = 20L, burnin = 20L, adapt = 100L, seed = 1L, silent = TRUE, convergence_checks = NULL)
  expect_true(all(is.finite(suppressWarnings(rstudent(add_loo(fit)))$z)))
})

test_that("separate intercepts and slopes of a study are averaged at precise estimates", {
  # The slope has opposite signs within each study, so that the estimates determine the intercept well.
  point <- function(x) prior("point", list(x))
  d <- data.frame(study = rep(1:2, each = 4), dose = rep(c(-1, -1/3, 1/3, 1), 2), id = 1:8, y = c(-.32, .05, .31, .72, .55, .41, .18, .09),
                  se = c(.05, .045, .06, .05, .055, .05, .045, .06))
  fit <- bselmodel.mv(yi = y, V = diag(d$se^2), random = list(~ 1 | study, slope = ~ 0 + dose | study, ~ 1 | id), data = d, measure = "SMD",
    effect_direction = "positive", prior_effect = point(.1), standardize_continuous_predictors = FALSE,
    prior_heterogeneity = prior_random(study = random_block(sd = point(.4)), slope = random_block(sd = point(.4)), id = random_block(sd = point(.03))),
    prior_bias = prior_weightfunction("one-sided", .05, wf_fixed(c(1, .3))), chains = 1L, sample = 20L, burnin = 50L, adapt = 100L, seed = 1L,
    silent = TRUE, convergence_checks = NULL)
  z <- as.matrix(expand.grid(seq(-5, 5, by = .02), seq(-5, 5, by = .02)))
  sd <- sqrt(d$se^2 + .03^2)
  limit <- stats::qnorm(.95) * d$se
  exact <- vapply(1:2, function(s) {
    value <- -.5 * rowSums(z^2) + log(.02^2 / (2 * pi))
    for (i in which(d$study == s)) {
      mean <- .1 + .4 * z[, 1L] + .4 * d$dose[i] * z[, 2L]
      value <- value + stats::dnorm(d$y[i], mean, sd[i], log = TRUE) + (if (d$y[i] > limit[i]) 0 else log(.3)) -
        log(.3 + .7 * stats::pnorm(mean - limit[i], sd = sd[i]))
    }
    max(value) + log(sum(exp(value - max(value))))
  }, 0)
  expect_lt(max(abs(sweep(log_lik(fit, unit = "study"), 2L, exact))), 1e-3)
})

test_that("scores of averaged models with random slopes are available and do not depend on the order of the draws", {
  data <- data.frame(study = rep(1:6, each = 3), dose = rep(0:2, 6),
                     y = c(.22, .09, .13, .18, .15, -.01, .22, .11, .06, .12, .25, -.06, .02, .31, .14, .12, -.15, -.09))
  fit <- RoBMA.mv(yi = y, V = diag(.15^2, 18), random = ~ dose | study, data = data, measure = "SMD", effect_direction = "positive",
                  chains = 1L, sample = 200L, burnin = 200L, adapt = 200L, seed = 10L, silent = TRUE, convergence_checks = NULL)
  scores <- log_lik(fit)
  expect_true(all(is.finite(scores)))
  expect_true(all(is.finite(suppressWarnings(rstudent(add_loo(fit)))$z)))
  a <- as.list.environment(.analysis(fit), all.names = TRUE)
  order <- rev(seq_len(200L))
  a$draws <- a$draws[order, , drop = FALSE]
  expect_equal(.effect_scores(a), unname(scores)[order, ], ignore_attr = TRUE)
})

test_that("the effects of a study with many estimates that is published by its best result are all averaged", {
  point <- function(x) prior("point", list(x))
  d <- data.frame(study = rep(1:2, each = 8), id = 1:16, y = c(.24, .19, .27, -.11, -.04, .02, .31, .15, .08, .12, .09, .16, .03, .14, -.02, .01))
  fit <- function(...) bselmodel.mv(yi = y, V = diag(.14^2, 16), data = d, random = list(~ 1 | study, ~ 1 | id), measure = "SMD", effect_direction = "positive",
    prior_effect = point(.1), prior_heterogeneity = prior_random(study = random_block(sd = point(.2)), id = random_block(sd = point(.1))),
    prior_bias = .cluster_bias(weight_rule = "best", group = "study", ...), chains = 1L, sample = 40L, burnin = 20L, adapt = 100L, seed = 1L,
    silent = TRUE, convergence_checks = NULL)
  conditioned <- fit(estimate_random_effects = "condition")
  score <- log_lik(conditioned, unit = "study")
  expect_identical(attr(score, "RoBMA_target")$sampled_effects, character())
  # 1 / (1 - .75 prod_i below_i) is a geometric series, whose terms are products over the estimates.
  z <- seq(-7, 7, by = .1)
  limit <- stats::qnorm(.95) * .14
  exact <- vapply(1:2, function(s) {
    y <- d$y[d$study == s]
    value <- vapply(z, function(a) {
      mean <- .1 + .2 * a + .1 * z
      below <- stats::pnorm(limit, mean, .14)
      power <- outer(below, 0:150, `^`)
      parts <- vapply(y, function(v) colSums(stats::dnorm(z) * .1 * stats::dnorm(v, mean, .14) * power), numeric(151L))
      sum(.75^(0:150) * apply(parts, 1L, prod))
    }, 0)
    log(sum(stats::dnorm(z) * .1 * value) * if (any(y > limit)) 1 else .25)
  }, 0)
  expect_lt(max(abs(sweep(unclass(score), 2L, exact))), .03)
  expect_lt(max(abs(colMeans(score) - exact)), .005)
  waic <- lapply(list(conditioned, fit()), function(x) suppressWarnings(waic(x, unit = "study")))
  expect_no_warning(loo_compare(waic[[1L]], waic[[2L]]))
})

test_that("a deleted study averages over the effects of many other factors", {
  # With almost no variation between the studies the effects of the drugs are independent, which gives products of integrals over one effect.
  point <- function(x) prior("point", list(x))
  set.seed(4)
  d <- expand.grid(drug = 1:20, study = 1:3)
  d$se <- stats::runif(60, .08, .2)
  d$y <- .1 + stats::rnorm(20, 0, .25)[d$drug] + stats::rnorm(60, 0, d$se)
  limit <- stats::qnorm(.95) * d$se
  hidden <- which(d$y < limit & stats::runif(60) > .05)
  d$y[hidden] <- limit[hidden] + stats::rexp(length(hidden), 15)
  fit <- bselmodel.mv(yi = y, V = diag(d$se^2), random = list(~ 1 | study, ~ 1 | drug), data = d, measure = "SMD", effect_direction = "positive",
    prior_effect = point(.1), prior_heterogeneity = prior_random(study = random_block(sd = point(1e-4)), drug = random_block(sd = point(.25))),
    prior_bias = prior_weightfunction("one-sided", .05, wf_fixed(c(1, .05))), chains = 1L, sample = 60L, burnin = 50L, adapt = 100L, seed = 1L,
    silent = TRUE, convergence_checks = NULL)
  score <- unclass(log_lik(fit, unit = "study"))
  z <- seq(-8, 8, by = .01)
  row <- function(i) {
    mean <- .1 + .25 * z
    stats::dnorm(d$y[i], mean, d$se[i], log = TRUE) + (if (d$y[i] > limit[i]) 0 else log(.05)) - log(.05 + .95 * stats::pnorm((mean - limit[i]) / d$se[i]))
  }
  rows <- vapply(1:60, row, z)
  integral <- function(i) {
    l <- rowSums(rows[, i, drop = FALSE]) + stats::dnorm(z, log = TRUE)
    max(l) + log(sum(exp(l - max(l))) * .01)
  }
  exact <- vapply(1:3, function(s) sum(vapply(1:20, function(j) integral(which(d$drug == j)) - integral(which(d$drug == j & d$study != s)), 0)), 0)
  expect_lt(max(abs(colMeans(score) - exact)), .015)
  expect_lt(max(abs(sweep(score, 2L, exact))), .15)
})

test_that("effects that change the publication of a result only together are averaged", {
  point <- function(x) prior("point", list(x))
  best <- prior_weightfunction("one-sided", .05, wf_fixed(c(1, .05)),
    model = selection_model(estimate_random_effects = "condition", weight_rule = "best", group = "pub"))
  mcmc <- list(chains = 1L, sample = 100L, burnin = 100L, adapt = 100L, seed = 10L, silent = TRUE, convergence_checks = NULL)
  # Both precise estimates of the deleted cluster have to fall below the threshold, which neither does at the mean.
  d <- data.frame(y = c(.19, .28, .27, .12), se = c(.02, .02, .15, .1), study = c(1, 1, 2, 2), pub = c(1, 1, 1, 2))
  fit <- do.call(bselmodel, c(list(yi = quote(y), sei = quote(se), cluster = quote(study), data = d, measure = "SMD", effect_direction = "positive",
    prior_effect = point(.2), prior_heterogeneity = point(.4), prior_heterogeneity_allocation = point(0), prior_bias = best), mcmc))
  a <- .analysis(fit)
  x <- .2 + .4 * a$draws[, .auxiliary_names(a, "context1")[3]]
  limit <- stats::qnorm(.95) * d$se
  z <- seq(-9, 9, by = .02)
  mean <- .2 + .4 * z
  below <- stats::pnorm(limit[1], mean, .02)
  density <- lapply(1:2, function(i) stats::dnorm(z) * .02 * stats::dnorm(d$y[i], mean, .02))
  prior <- stats::dnorm(z) * .02
  exact <- vapply(.95 * stats::pnorm(limit[3], x, .15), function(b) {
    selected <- 1 - b * outer(below, below)
    log(sum(outer(density[[1]], density[[2]]) / selected) / sum(outer(prior, prior) / selected))
  }, 0)
  error <- log_lik(fit, unit = "cluster")[, 1] - exact
  expect_lt(abs(mean(error)), .005)
  expect_lt(max(abs(error)), .1)

  # The other estimates depend on a single effect, whose publication probability changes within a twentieth of its SD.
  d <- data.frame(y = c(.06, .42, .12, .27, .39, .2), se = c(.02, .07, .07, .15, .07, .07), study = rep(1:2, each = 3), pub = c(1, 2, 2, 1, 3, 3),
                  id = as.character(1:6), dose = c(1, 1, 1, 0, 1, 1))
  fit <- do.call(bselmodel.mv, c(list(yi = quote(y), V = diag(d$se^2), random = list(~ 1 | study, ~ 0 + dose | id), standardize_continuous_predictors = FALSE, data = d,
    measure = "SMD", effect_direction = "positive", prior_effect = point(.025),
    prior_heterogeneity = prior_random(study = random_block(sd = point(0)), id = random_block(sd = point(.4))), prior_bias = best), mcmc))
  limit <- stats::qnorm(.95) * d$se
  z <- seq(-9, 9, by = .01)
  mean <- .025 + .4 * z
  crossing <- stats::dnorm(z) / (1 - .95 * stats::pnorm(limit[4], .025, .15) * stats::pnorm(limit[1], mean, .02))
  density <- lapply(2:3, function(i) stats::dnorm(z) * .01 * stats::dnorm(d$y[i], mean, .07))
  below <- stats::pnorm(limit[2], mean, .07)
  exact <- log(sum(crossing * stats::dnorm(d$y[1], mean, .02)) / sum(crossing)) + log(sum(outer(density[[1]], density[[2]]) / (1 - .95 * outer(below, below))))
  error <- log_lik(fit, unit = "study")[, 1] - exact
  expect_lt(abs(mean(error)), .005)
  expect_lt(max(abs(error)), .05)
})

test_that("a small contrast between deleted estimates keeps no sampled slope", {
  # Two estimates of a study are a second apart. Their slope changes them little, and the other estimates of the lab much.
  point <- function(x) prior("point", list(x))
  d <- data.frame(study = rep(1:4, each = 2), lab = rep(1:2, each = 4), days = c(0, 1 / 86400, 80, 90, 0, 1, 60, 90), y = c(.12, .2, .39, .45, .11, .14, -.04, .2))
  fit <- bselmodel.mv(yi = y, V = diag(.08^2, 8), random = list(~ 1 | study, ~ 1 | lab, slope = ~ 0 + days | lab), standardize_continuous_predictors = FALSE, data = d,
    measure = "SMD", effect_direction = "positive", prior_effect = point(.1),
    prior_heterogeneity = prior_random(study = random_block(sd = point(.15)), lab = random_block(sd = point(.2)), slope = random_block(sd = point(.003))),
    prior_bias = prior_weightfunction("one-sided", .05, wf_fixed(c(1, .05))), chains = 1L, sample = 60L, burnin = 100L, adapt = 100L, seed = 10L, silent = TRUE,
    convergence_checks = NULL)
  sources <- .effect_law(.analysis(fit))$sources
  # The rest of the intercept of the other study given the deleted one
  rest <- sources$study$effect[, 3] + sources$lab$effect[, 1] - .64 * (sources$study$effect[, 1] + sources$lab$effect[, 1])
  z <- expand.grid(seq(-8, 8, by = .1), seq(-8, 8, by = .1))
  density <- function(i, x) stats::dnorm(d$y[i], .1 + x, .08) * (if (d$y[i] > stats::qnorm(.95) * .08) 1 else .05) / (.05 + .95 * stats::pnorm((.1 + x) / .08 - stats::qnorm(.95)))
  common <- .25 * z[[1]]
  slope <- .003 * z[[2]]
  deleted <- density(1, common) * density(2, common + slope / 86400)
  exact <- vapply(rest, function(x) {
    weight <- stats::dnorm(z[[1]]) * stats::dnorm(z[[2]]) * density(3, x + .64 * common + 80 * slope) * density(4, x + .64 * common + 90 * slope)
    log(sum(weight * deleted) / sum(weight))
  }, 0)
  error <- log_lik(fit, unit = "study")[, 1] - exact
  expect_lt(abs(mean(error)), .005)
  expect_lt(max(abs(error)), .06)
})

test_that("rounding decides neither which slopes are averaged nor their sampled rest", {
  # Without selection the score of a study is a normal regression on the rest of its lab.
  point <- function(x) prior("point", list(x))
  check <- function(time, power, standardize) {
    time <- c(time, .9, 1) / max(time, 1)
    m <- length(time)
    d <- data.frame(study = rep(1:4, rep(c(m - 2, 2), 2)), lab = rep(1:2, each = m), time = time, y = .1 + .2 * sin(seq_len(2 * m)))
    for (k in 2:3) d[[paste0("time", k)]] <- d$time^k
    terms <- c("time", "time2", "time3")[seq_len(power)]
    random <- c(list(~ 1 | study, ~ 1 | lab), stats::setNames(lapply(terms, function(x) stats::as.formula(paste("~ 0 +", x, "| lab"))), paste0("slope", seq_len(power))))
    sds <- c(list(study = random_block(sd = point(.15)), lab = random_block(sd = point(.2))),
             stats::setNames(rep(list(random_block(sd = point(.2))), power), paste0("slope", seq_len(power))))
    fit <- bselmodel.mv(yi = y, V = diag(.08^2, nrow(d)), random = random, standardize_continuous_predictors = standardize, data = d, measure = "SMD", effect_direction = "positive",
      prior_effect = point(.1), prior_heterogeneity = do.call(prior_random, sds), prior_bias = prior_weightfunction("one-sided", .05, wf_fixed(c(1, 1 - 1e-8))),
      chains = 1L, sample = 20L, burnin = 100L, adapt = 100L, seed = 10L, silent = TRUE, convergence_checks = NULL)
    sources <- .effect_law(.analysis(fit))$sources
    # The estimates of the first study determine the slopes and the sum of both intercepts. The rest of the other intercept sum is independent.
    rest <- sources$study$effect[, m] + sources$lab$effect[, 1] - .64 * (sources$study$effect[, 1] + sources$lab$effect[, 1])
    own <- seq_len(m - 2)
    W <- cbind(.25 * replace(rep(1, m), m - 1:0, .64), .2 * vapply(sources[-(1:2)], function(x) x$coefficients$Z[seq_len(m), 1], numeric(m)))
    normal <- function(use) {
      factor <- chol((tcrossprod(W) + diag(.08^2, m))[use, use])
      left <- d$y[use] - .1 - outer(as.numeric(use > m - 2), rest)
      -.5 * length(use) * log(2 * pi) - sum(log(diag(factor))) - .5 * colSums(backsolve(factor, left, transpose = TRUE)^2)
    }
    score <- log_lik(fit, unit = "study")[, 1]
    expect_lt(max(abs(score - normal(seq_len(m)) + normal(m - 1:0))), 1e-3)
    # the directions reproduce the sampled effects and their covariance
    law <- .effect_law(.analysis(fit))
    directions <- .effect_directions(law, law$sources, own, seq_len(m))
    expect_identical(dim(directions$loadings)[3L], as.integer(power + 1))
    expect_lt(max(abs(directions$base[, own] - .1)), 1e-12)
    expect_lt(max(abs(tcrossprod(directions$loadings[1, , ]) - tcrossprod(W))), 1e-12)
  }
  for (standardize in c(TRUE, FALSE)) {
    check(1:10, 1, standardize)
    check(c(0, 1, 365), 1, standardize)
    check(c(0, 10 / 1440, 365), 1, standardize)
  }
  # minutes and seconds in ten years
  minute <- 1 / (1440 * 365 * 10)
  check(c(0, 1, 2) * minute, 2, FALSE)
  check(c(0, 1, 2) * minute / 60, 2, FALSE)
  check(0:3 * 30 * minute, 3, FALSE)
  check(c(0, 2e-15), 1, FALSE)
})

test_that("the region in which no result of a study is significant is not missed", {
  # Four precise results of one study share their drug effects with unselected estimates. Its publication depends on the best result.
  point <- function(x) prior("point", list(x))
  y <- c(.19, .28, .15, .33)
  sd <- .3
  other <- sd / 1.35
  d <- data.frame(y = c(y, 3.2, .12, rep(.19, 4)), se = c(rep(.02, 4), 1, .1, rep(other, 4)), study = rep(1:3, c(4, 2, 4)), drug = c(1:6, 1:4), pub = c(rep(1, 5), 2:6))
  fit <- bselmodel.mv(yi = y, V = diag(d$se^2), random = list(~ 1 | study, ~ 1 | drug), data = d, bias_exempt = d$study == 3, measure = "SMD", effect_direction = "positive",
    prior_effect = point(.19), prior_heterogeneity = prior_random(study = random_block(sd = point(0)), drug = random_block(sd = point(sd))),
    prior_bias = prior_weightfunction("one-sided", .001, wf_fixed(c(1, .001)), model = selection_model(weight_rule = "best", group = "pub")),
    chains = 1L, sample = 100L, burnin = 100L, adapt = 100L, seed = 1L, silent = TRUE, convergence_checks = NULL)
  # The integrand is 1 / (1 - b prod(p)), a geometric series of products of one-dimensional integrals.
  cut <- stats::qnorm(.999)
  b <- .999 * stats::pnorm(cut - .effect_law(.analysis(fit))$location[, 5])
  z <- seq(-8, 8, by = .01)
  location <- .19 + sd * z / sqrt(1 + (sd / other)^2)
  below <- stats::pnorm(cut - location / .02)
  all <- stats::dnorm(z) * .01 * cbind(vapply(y, function(x) stats::dnorm(x, location, .02), numeric(length(z))), 1)
  full <- rest <- 0
  for (j in 0:ceiling(log(1e-9) / log(max(b)))) {
    sums <- colSums(all)
    full <- full + b^j * prod(sums[1:4])
    rest <- rest + b^j * sums[5]^4
    all  <- all * below
  }
  score <- log_lik(fit, unit = "study")[, 1]
  expect_lt(max(abs(score - log(full / rest))), .05)
  expect_lt(abs(mean(score - log(full / rest))), .003)
})

test_that("predictors that agree within a deleted study add no direction by rounding", {
  # The second predictor is a linear function of the first one in the deleted study, and not in the other study of the lab.
  point <- function(x) prior("point", list(x))
  check <- function(first, second, standardize) {
    m <- length(first)
    d <- data.frame(study = rep(1:4, rep(c(m, 4), 2)), lab = rep(1:2, each = m + 4), x = c(first, 0, 1, 2, 0), v = c(second, 0, 0, 1, 2),
                    y = rep_len(c(.12, .2, .17, .25, .39, .45, .11, .14, -.04, .22), 2 * m + 8))
    fit <- bselmodel.mv(yi = y, V = diag(.08^2, nrow(d)), random = list(~ 1 | study, ~ 1 | lab, first = ~ 0 + x | lab, second = ~ 0 + v | lab),
      standardize_continuous_predictors = standardize, data = d, measure = "SMD", effect_direction = "positive", prior_effect = point(.1),
      prior_heterogeneity = prior_random(study = random_block(sd = point(.15)), lab = random_block(sd = point(.2)), first = random_block(sd = point(.2)), second = random_block(sd = point(.2))),
      prior_bias = prior_weightfunction("one-sided", .05, wf_fixed(c(1, 1 - 1e-8))), chains = 1L, sample = 20L, burnin = 100L, adapt = 100L, seed = 10L, silent = TRUE,
      convergence_checks = NULL)
    law  <- .effect_law(.analysis(fit))
    rows <- seq_len(m + 4)
    own  <- seq_len(m)
    expect_identical(dim(.effect_directions(law, law$sources, own, rows)$loadings)[3L], 2L)
    A <- cbind(.15 * outer(d$study[rows], 1:2, `==`), .2, .2 * law$sources$first$coefficients$Z[rows, 1], .2 * law$sources$second$coefficients$Z[rows, 1])
    u <- cbind(law$sources$study$innovation[, 1:2], law$sources$lab$innovation[, 1], law$sources$first$innovation[, 1], law$sources$second$innovation[, 1])
    Q <- svd(A[own, ])$v[, 1:2]
    W <- A %*% Q
    rest <- u %*% t(A) - u %*% Q %*% t(W)
    normal <- function(use) {
      factor <- chol(tcrossprod(W[use, ]) + diag(.08^2, length(use)))
      -.5 * length(use) * log(2 * pi) - sum(log(diag(factor))) - .5 * colSums(backsolve(factor, d$y[use] - .1 - t(rest[, use]), transpose = TRUE)^2)
    }
    expect_lt(max(abs(log_lik(fit, unit = "study")[, 1] - normal(rows) + normal(rows[-own]))), 1e-3)
  }
  for (standardize in c(TRUE, FALSE)) {
    check(c(.1, .3, .6, .8), 1 - c(.1, .3, .6, .8), standardize)
    check(1:3, .1 * 1:3, standardize)
    check(1:4, .3 * 1:4 + .7, standardize)
  }
})

test_that("several publications of a deleted study have the regions in which none or some of them are significant", {
  # Each publication reports its best result. The publications are independent given the effects, so the score is a sum.
  point <- function(x) prior("point", list(x))
  y <- c(.19, .28, .15, .33)
  sd <- .3
  other <- sd / 1.35
  d <- data.frame(y = c(y, 3.2, 3.2, rep(.19, 4)), se = c(rep(.02, 4), 1, 1, rep(other, 4)), study = rep(1:3, c(4, 2, 4)), drug = c(1:6, 1:4), pub = c(1, 1, 2, 2, 1, 2, 3:6))
  fit <- bselmodel.mv(yi = y, V = diag(d$se^2), random = list(~ 1 | study, ~ 1 | drug), data = d, bias_exempt = d$study == 3, measure = "SMD", effect_direction = "positive",
    prior_effect = point(.19), prior_heterogeneity = prior_random(study = random_block(sd = point(0)), drug = random_block(sd = point(sd))),
    prior_bias = prior_weightfunction("one-sided", .001, wf_fixed(c(1, .001)), model = selection_model(weight_rule = "best", group = "pub")),
    chains = 1L, sample = 100L, burnin = 100L, adapt = 100L, seed = 1L, silent = TRUE, convergence_checks = NULL)
  cut <- stats::qnorm(.999)
  z <- seq(-8, 8, by = .005)
  location <- .19 + sd * z / sqrt(1 + (sd / other)^2)
  below <- stats::pnorm(cut - location / .02)
  exact <- 0
  for (event in 1:2) {
    b <- .999 * stats::pnorm(cut - .effect_law(.analysis(fit))$location[, 4 + event])
    all <- stats::dnorm(z) * .005 * cbind(vapply(y[2 * event - 1:0], function(x) stats::dnorm(x, location, .02), numeric(length(z))), 1)
    full <- rest <- 0
    for (j in 0:ceiling(log(1e-9) / log(max(b)))) {
      sums <- colSums(all)
      full <- full + b^j * prod(sums[1:2])
      rest <- rest + b^j * sums[3]^2
      all  <- all * below
    }
    exact <- exact + log(full / rest)
  }
  score <- log_lik(fit, unit = "study")[, 1]
  expect_lt(max(abs(score - exact)), .1)
  expect_lt(abs(mean(score - exact)), .01)
})

test_that("the remaining results of several publications can have a second peak far from the effect of the deleted study", {
  m <- 8
  q <- qnorm(.999)
  d <- data.frame(y = c(.2 + .005 * seq(-1, 1, length.out = m), (q + seq(.1, .5, length.out = m)) * .4), se = rep(c(.005, .4), each = m),
                  study = c(rep(1, m), 1 + seq_len(m)), paper = rep(seq_len(m), 2))
  point <- function(x) prior("point", list(x))
  fit <- bselmodel.mv(yi = y, V = diag(d$se^2), random = list(~ 1 | study), data = d, measure = "SMD", effect_direction = "positive", prior_effect = point(.2),
    prior_heterogeneity = prior_random(study = random_block(sd = point(.025))),
    prior_bias = prior_weightfunction("one-sided", .001, wf_fixed(c(1, .001)), model = selection_model(weight_rule = "best", group = "paper")),
    chains = 1L, sample = 20L, burnin = 100L, adapt = 100L, seed = 10L, silent = TRUE, convergence_checks = NULL)
  law <- .effect_law(.analysis(fit))
  score <- log_lik(fit, unit = "study")[, 1L]
  z <- seq(-13, 13, by = .002)
  missed <- pnorm(q - (.2 + .025 * z) / .005)
  truth <- vapply(1:20, function(s) {
    rest <- dnorm(z, log = TRUE) - rowSums(log1p(-outer(missed, .999 * pnorm(q - law$location[s, m + 1:m] / .4))))
    all  <- rest + rowSums(dnorm(outer(-.2 - .025 * z, d$y[1:m], "+"), 0, .005, log = TRUE))
    log(sum(exp(all)) / sum(exp(rest)))
  }, 0)
  expect_lt(max(abs(score - truth)), 1e-3)
})

test_that("a predictor that is zero apart from rounding adds no direction of the effects", {
  basis <- function(x, error) {
    n <- 2L
    .Call(C_rm_effect_basis, list(x), list(matrix(1, n, nrow(x))), list(array(rep(diag(ncol(x)), each = n), c(n, ncol(x), ncol(x)))), list(error))
  }
  rank <- function(x, error) sum(colSums(basis(x, error)[1L, , , drop = TRUE]^2) > 0)
  rest <- .3 - .1 - .2
  expect_true(rest != 0)
  x <- cbind(c(0, 1, 2), rest)
  error <- cbind(c(0, 0, 0), rep(1e-15, 3))
  expect_identical(rank(x, error), 1L)
  expect_identical(rank(x, 0 * error), 2L)
  expect_identical(rank(matrix(c(2, 2, 1, -1) * 1e-16, 2), matrix(5e-16, 2, 2)), 0L)
})

test_that("equivalent formulas of a predictor give the same scores", {
  # The fraction of a year since the last anniversary, and a predictor with a branch that does not exist in some rows
  point <- function(x) prior("point", list(x))
  d <- data.frame(y = c(.08, .27, .13, .15, -.10, .04, .20, .33), se = .1, study = rep(1:4, each = 2), paper = c(1, 2, 1, 2, 3, 4, 3, 4), month = c(12, 18), x = c(-1, 4))
  score <- function(slope) {
    fit <- bselmodel.mv(yi = y, V = diag(d$se^2), random = list(~ 1 | study, slope = slope), data = d, measure = "SMD", effect_direction = "positive", prior_effect = point(.1),
      prior_heterogeneity = prior_random(study = random_block(sd = point(.2)), slope = random_block(sd = point(.15))),
      prior_bias = prior_weightfunction("one-sided", .05, wf_fixed(c(1, .2)), model = selection_model(weight_rule = "best", group = "paper")),
      chains = 1L, sample = 10L, burnin = 100L, adapt = 100L, seed = 2L, silent = TRUE, convergence_checks = NULL)
    law <- .effect_law(.analysis(fit))
    expect_identical(dim(.effect_directions(law, law$sources, 1:2, 1:2)$loadings)[3L], 2L)
    log_lik(fit, unit = "study")
  }
  expect_equal(score(~ 0 + I((month / 12) %% 1) | study), score(~ 0 + I((month %% 12) / 12) | study), tolerance = 1e-10)
  expect_equal(score(~ 0 + ifelse(x > 0, sqrt(x), 0) | study), score(~ 0 + I(2 * (x > 0)) | study), tolerance = 1e-10)
})

test_that("equivalent formulas of a predictor with SDs of each coefficient give the same scores", {
  d <- data.frame(y = c(.08, .27, .13, .15, -.10, .04, .20, .33), se = .1, study = rep(1:4, each = 2), lab = rep(1:2, each = 4),
                  before = c(1, 2, 1, 1), after = c(3, 4, 11, 11), month = c(18, 12, 18, 30, 18, 6, 18, 18), weekly = c(1, 0, 1, 1), periods = c(52, 26, 0, 0))
  d$year <- d$month / 12
  half  <- function() prior("normal", list(0, .2), truncation = list(0, Inf))
  point <- function(x) prior("point", list(x))
  score <- function(slope, unit, ranks) {
    fit <- bselmodel.mv(yi = y, V = diag(d$se^2), random = list(~ 1 | study, slope = slope), data = d, measure = "SMD", effect_direction = "positive",
      standardize_continuous_predictors = FALSE, prior_effect = point(.1), prior_heterogeneity = prior_random(study = random_block(sd = half()), slope = random_block(sd = half())),
      prior_bias = prior_weightfunction("one-sided", .05, wf_fixed(c(1, .2))),
      chains = 1L, sample = 20L, burnin = 100L, adapt = 100L, seed = 2L, silent = TRUE, convergence_checks = NULL)
    law <- .effect_law(.analysis(fit))
    for (i in 1:4) {
      own <- 2L * i - 1:0
      loadings <- .effect_directions(law, law$sources, own, which(d[[unit]] == d[[unit]][own[1L]]))$loadings
      expect_identical(sum(colSums(abs(matrix(loadings[1L, , ], dim(loadings)[2L]))) > 0), ranks[i])
    }
    log_lik(fit, unit = "study")
  }
  # equal predictors within a study, apart from rounding
  expect_equal(score(~ 1 + I(after / 10 - before / 10) | lab, "lab", rep(1L, 4L)), score(~ 1 + I((after - before) / 10) | lab, "lab", rep(1L, 4L)), tolerance = 1e-8)
  expect_equal(score(~ 0 + ifelse(weekly == 1, .98^periods, .9604^periods) | lab, "lab", rep(1L, 4L)),
               score(~ 0 + I(.98^ifelse(weekly == 1, periods, 2 * periods)) | lab, "lab", rep(1L, 4L)), tolerance = 1e-8)
  # two equal knots
  ranks <- c(2L, 2L, 2L, 1L)
  expect_equal(score(~ 1 + bs(year, knots = c(1.5, 1.5), degree = 1) | study, "study", ranks), score(~ 1 + bs(month, knots = c(18, 18), degree = 1) | study, "study", ranks), tolerance = 1e-8)
})
