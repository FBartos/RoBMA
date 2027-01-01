effect_data <- function() {
  data.frame(y = c(.31, -.27, .12, .45, -.05, .22, .38), se = c(.17, .18, .21, .25, .15, .2, .19), id = 1:7,
             study = c(1, 1, 1, 2, 2, 3, 3), x = c(-1, .5, 1, -.5, 1, 0, 1.2))
}

effect_settings <- list(measure = "SMD", prior_effect = prior("point", list(.1)), sample = 4000L, burnin = 200L, adapt = 500L,
                        chains = 2L, seed = 1L, silent = TRUE, convergence_checks = NULL)

nested_heterogeneity <- function(study = 6e6, id = 4e6) {
  prior_random(allocation = random_variance_allocation("total", terms = c("study", "id"), weights = c(study, id),
                                                       sd = prior("point", list(.3))))
}

shared_errors <- function(d) {
  V <- outer(d$se, d$se) * outer(d$study, d$study, "==") * .5
  diag(V) <- d$se^2
  V
}

# The moments of the effects of all blocks, given the estimates and fixed parameters
expect_effect_moments <- function(fit, blocks, V, location = .1, tolerance = .012) {
  y <- .analysis(fit)$y
  parts <- ranef(fit, expand = TRUE, simplify = FALSE)
  if (!is.null(names(blocks))) parts <- parts[names(blocks)]
  draws <- do.call(cbind, lapply(parts, function(x) unname(as.matrix(x))))
  precision <- solve(V + Reduce("+", blocks))
  joint <- do.call(rbind, blocks)
  prior <- matrix(0, nrow(joint), nrow(joint))
  size <- length(y)
  for (j in seq_along(blocks)) prior[(j - 1) * size + seq_len(size), (j - 1) * size + seq_len(size)] <- blocks[[j]]
  expect_lt(max(abs(colMeans(draws) - drop(joint %*% precision %*% (y - location)))), tolerance)
  expect_lt(max(abs(stats::cov(draws) - (prior - joint %*% precision %*% t(joint)))), tolerance / 2)
  expect_equal(unname(as.matrix(blup(fit))), unname(location + Reduce("+", lapply(parts, as.matrix))), tolerance = 1e-8,
               ignore_attr = TRUE)
  expect_identical(ranef(fit), ranef(fit))
}

test_that("random effects of normal models have the uncertainty of their conditional law", {
  d <- effect_data()
  same <- outer(d$study, d$study, "==") * 1
  single <- do.call(brma, c(list(yi = d$y, sei = d$se, prior_heterogeneity = prior("point", list(.3))), effect_settings))
  expect_effect_moments(single, list(diag(.09, 7)), diag(d$se^2))
  # Weights repeat the estimates, and all repetitions share the cluster effect.
  w <- c(3, 1, 1, 2, 1, 1, 1)
  weighted <- do.call(brma, c(list(yi = d$y, sei = d$se, cluster = d$study, weights = w,
                                   prior_heterogeneity = prior("point", list(.3)),
                                   prior_heterogeneity_allocation = prior("point", list(.6))), effect_settings))
  repeated <- d[rep(1:7, w), ]
  copies <- !duplicated(repeated$id)
  G <- list(.054 * outer(repeated$study, repeated$study, "=="), diag(.036, nrow(repeated)))
  precision <- solve(Reduce("+", G) + diag(repeated$se^2))
  effects <- ranef(weighted, expand = TRUE)
  cross <- stats::cov(as.matrix(effects[[1L]]), as.matrix(effects[[2L]]))
  expect_lt(max(abs(cross + (G[[1L]] %*% precision %*% G[[2L]])[copies, copies])), .006)
  for (j in 1:2) {
    expect_lt(max(abs(colMeans(as.matrix(effects[[j]])) - drop(G[[j]] %*% precision %*% (repeated$y - .1))[copies])), .012)
    expect_lt(max(abs(stats::var(as.matrix(effects[[j]])) - (G[[j]] - G[[j]] %*% precision %*% G[[j]])[copies, copies])), .006)
  }
  V <- shared_errors(d)
  nested <- do.call(brma.mv, c(list(yi = d$y, V = V, random = list(~ 1 | study, ~ 1 | id), data = d,
                                    prior_heterogeneity = nested_heterogeneity()), effect_settings))
  expect_effect_moments(nested, list(study = .054 * same, id = diag(.036, 7)), V)
  # One effect per estimate with a common sampling error
  common <- diag(d$se^2 / 2) + tcrossprod(d$se) / 2
  shared <- do.call(brma.mv, c(list(yi = d$y, V = known_v_factor(d$se^2 / 2, matrix(d$se / sqrt(2))), random = ~ 1 | id, data = d,
                                    prior_heterogeneity = prior("point", list(.3))), effect_settings))
  expect_false(is.null(.analysis(shared)$mv$rank_one))
  expect_effect_moments(shared, list(diag(.09, 7)), common)
  # Correlated intercepts and slopes
  slopes <- do.call(brma.mv, c(list(yi = d$y, V = V, random = ~ us(1 + x | study), data = d,
                                    prior_heterogeneity = prior("point", list(.3))), effect_settings))
  a <- .analysis(slopes)
  weights <- .mv_weights(a, a$draws)
  covariance <- function(i) .3^2 * Reduce("+", Map("*", a$mv$kernel, weights[i, ]))
  each <- vapply(round(seq(1, nrow(a$draws), length.out = 400)), function(i) {
    G <- covariance(i)
    c(G %*% solve(G + V, d$y - .1), diag(G - G %*% solve(G + V, G)))
  }, numeric(14L))
  draws <- as.matrix(ranef(slopes, expand = TRUE))
  means <- .blup_draws(a) - .1
  expect_lt(max(abs(colMeans(draws) - colMeans(means))), .015)
  expect_lt(max(abs(apply(draws, 2L, stats::var) - apply(means, 2L, stats::var) - rowMeans(each[8:14, ]))), .008)
})

test_that("random effects of selection models have the uncertainty of their conditional law", {
  d <- effect_data()
  same <- outer(d$study, d$study, "==") * 1
  bias <- function(...) prior_weightfunction("one-sided", .025, wf_fixed(c(1, .2)), model = selection_model(...))
  cluster <- function(...) {
    do.call(bselmodel, c(list(yi = d$y, sei = d$se, cluster = d$study, prior_heterogeneity = prior("point", list(.3)),
                              prior_heterogeneity_allocation = prior("point", list(.6)), prior_bias = bias(...),
                              effect_direction = "positive"), effect_settings))
  }
  # Published together: the selection probabilities cancel given the estimates.
  expect_effect_moments(cluster(other_random_effects = "integrate"), list(.054 * same, diag(.036, 7)), diag(d$se^2))
  V <- shared_errors(d)
  joint <- do.call(bselmodel.mv, c(list(yi = d$y, V = V, random = list(~ 1 | study, ~ 1 | id), data = d, effect_direction = "positive",
                                        prior_heterogeneity = nested_heterogeneity(),
                                        prior_bias = bias(other_random_effects = "integrate")), effect_settings))
  expect_effect_moments(joint, list(study = .054 * same, id = diag(.036, 7)), V)
  # Selected one by one: integrate numerically over the cluster effect.
  default <- cluster()
  grid <- seq(-6, 6, length.out = 2001) * sqrt(.054)
  spread <- sqrt(.036 + d$se^2)
  effects <- lapply(ranef(default, expand = TRUE), as.matrix)
  for (rows in split(1:7, d$study)) {
    log_density <- stats::dnorm(grid, 0, sqrt(.054), log = TRUE)
    for (i in rows) {
      below <- stats::pnorm(stats::qnorm(.975) * d$se[i], .1 + grid, spread[i])
      log_density <- log_density + stats::dnorm(d$y[i], .1 + grid, spread[i], log = TRUE) - log(1 - .8 * below)
    }
    p <- exp(log_density - max(log_density))
    p <- p / sum(p)
    center <- sum(p * grid)
    variance <- sum(p * (grid - center)^2)
    for (i in rows) {
      gain <- .036 / spread[i]^2
      expect_lt(abs(mean(effects$cluster[, i]) - center), .015)
      expect_lt(abs(stats::var(effects$cluster[, i]) - variance), .004)
      expect_lt(abs(mean(effects$estimate[, i]) - gain * (d$y[i] - .1 - center)), .01)
      expect_lt(abs(stats::var(effects$estimate[, i]) - gain * d$se[i]^2 - gain^2 * variance), .003)
    }
  }
  # Given the sampling errors the true effects are known, but not their parts.
  errors <- do.call(bselmodel.mv, c(list(yi = d$y, V = V, random = list(~ 1 | study, ~ 1 | id), data = d, effect_direction = "positive",
                                         prior_heterogeneity = nested_heterogeneity(),
                                         prior_bias = bias(other_random_effects = "integrate", known_sampling_variance = "condition")),
                                    effect_settings))
  a <- .analysis(errors)
  total <- .effect_draws(a)$total
  expect_equal(total, .blup_draws(a), tolerance = 1e-8, ignore_attr = TRUE)
  parts <- lapply(ranef(errors, expand = TRUE), as.matrix)
  G <- .054 * same
  expected <- (total - .1) %*% solve(G + diag(.036, 7), G)
  expect_lt(max(abs(colMeans(parts$study) - colMeans(expected))), .012)
  expect_lt(max(abs(stats::var(parts$study - expected) - (G - G %*% solve(G + diag(.036, 7), G)))), .006)
})

test_that("unevenly spaced random slopes keep their singular covariance", {
  z <- cbind(1, c(1, 2, 7, 30))
  product <- function(a, b) (tcrossprod(z[, a], z[, b]) + tcrossprod(z[, b], z[, a])) / 2
  kernels <- list(product(1, 1), product(1, 2), product(2, 2))
  # An ordinary covariance, perfect correlation and an absent slope
  for (w in list(c(1.4, .05, .01), c(1, -.2, .01), c(1, 0, 0))) {
    covariance <- Reduce("+", Map("*", kernels, w))
    set.seed(1)
    x <- .block_innovation(kernels, matrix(w, 20000L, 3L, byrow = TRUE), matrix(.5, 20000L, 4L))
    expect_lt(max(abs(stats::cov(x) / .25 - covariance)), .04 * max(covariance))
    expect_lt(max(abs(x - x[, c(1, 4)] %*% solve(t(z[c(1, 4), ]), t(z)))), 1e-6)
  }
  d <- data.frame(y = c(.2, .1, .3, .6, -.1, 0, .1, -.3, .1, .2, .1, .4), day = rep(c(1, 2, 7, 30), 3), study = rep(1:3, each = 4))
  fit <- brma.mv(yi = y, V = diag(.04, 12L), random = ~ us(1 + day | study), data = d, measure = "SMD", sample = 500L, burnin = 200L,
                 adapt = 500L, chains = 1L, seed = 1L, silent = TRUE, convergence_checks = NULL)
  expect_lt(max(abs(as.matrix(blup(fit)) - as.matrix(predict(fit)) - as.matrix(ranef(fit, expand = TRUE)))), 1e-8)
  expect_true(all(is.finite(predict(fit, type = "estimate"))))
})

test_that("random slopes do not depend on the units of the predictor", {
  # The Cholesky factor of the draws, from unit vectors in place of the noise
  factor_of <- function(kernels, w) {
    size <- ncol(kernels[[1L]])
    noise <- 0
    local_mocked_bindings(rnorm = function(n, ...) {
      noise <<- noise + 1
      as.numeric(seq_len(n) == noise)
    }, .package = "stats")
    crossprod(.block_innovation(kernels, matrix(w, size, length(w), byrow = TRUE), matrix(1, size, size)))
  }
  kernels <- function(Z) {
    pairs <- which(upper.tri(diag(ncol(Z)), diag = TRUE), arr.ind = TRUE)
    lapply(seq_len(nrow(pairs)), function(l) {
      K <- tcrossprod(Z[, pairs[l, 1L]], Z[, pairs[l, 2L]])
      if (pairs[l, 1L] == pairs[l, 2L]) K else K + t(K)
    })
  }
  days <- c(0, 30, 180, 365, 730)
  designs <- list(centred = cbind(1, -2:2), two = cbind(1, c(-1, 1)), arm = cbind(1, c(0, 0, 1, 1)), years = cbind(1, 2001:2006),
                  days = cbind(1, days, days^2), interval = cbind(1, c(1, 2, 7, 30)), hours = cbind(1, 24 * days, (24 * days)^2))
  for (Z in designs) {
    size <- ncol(Z)
    unit <- .2 / apply(abs(Z), 2L, max)
    pairs <- which(upper.tri(diag(size), diag = TRUE), arr.ind = TRUE)
    perfect <- tcrossprod(rep(c(1, -1), length.out = size))
    for (C in list(diag(size), diag(c(1, rep(0, size - 1))), diag(c(0, rep(1, size - 1))), .5 + diag(.5, size), perfect)) {
      C <- C * tcrossprod(unit)
      covariance <- Z %*% C %*% t(Z)
      expect_lt(max(abs(factor_of(kernels(Z), C[pairs]) - covariance)), 1e-9)
    }
    # Independent coefficients have no kernels of cross products.
    for (sd in list(unit, replace(unit, 1L, 0))) {
      kernel <- lapply(seq_len(size), function(j) tcrossprod(Z[, j]))
      expect_lt(max(abs(factor_of(kernel, sd^2) - Z %*% diag(sd^2) %*% t(Z))), 1e-9)
    }
  }
  # Rounding decides which nearly centred predictors need pivoting.
  day <- replace(rep(c(0, 365, 730), 6L), 18L, 731)
  offsets <- lapply(10^seq(-6, -1, length.out = 60L), function(offset) c(-1, 0, 1) - offset)
  for (x in c(list(as.numeric(scale(day))[1:3]), offsets)) {
    slope <- .0225 * tcrossprod(x)
    expect_lt(max(abs(factor_of(list(matrix(1, 3L, 3L), tcrossprod(x)), c(0, .0225)) - slope)), 1e-9)
  }
})

test_that("the draws of a batch keep their weights", {
  weights <- cbind(rep(1:0, each = 3000L), rep(0:1, each = 3000L))
  set.seed(1)
  x <- .weighted_rows(list(diag(60), 4 * diag(60)), weights)
  expect_lt(abs(mean(x[weights[, 1L] == 1, ]^2) - 1), .02)
  expect_lt(abs(mean(x[weights[, 2L] == 1, ]^2) - 4), .08)
})

test_that("the parts of nearly dependent effects do not depend on other studies", {
  size <- c(1, .9999, 1.4, 100)
  study <- c(1, 1, 2, 2)
  same <- .0225 * outer(study, study, "==")
  level <- c(.1, .3)[study]
  slope <- c(-.2, .05)[study] * size
  solution <- .support_solve(same * (1 + tcrossprod(size)), level + slope, list(1:2, 3:4))
  expect_lt(max(abs(same %*% solution - level)), 1e-6)
})

test_that("random effects without estimate-level variance are drawn given the sampling errors", {
  d <- effect_data()
  settings <- utils::modifyList(effect_settings, list(sample = 300L, chains = 1L))
  bias <- prior_weightfunction("one-sided", .025, wf_fixed(c(1, .7)),
                               model = selection_model(other_random_effects = "integrate", known_sampling_variance = "condition"))
  cluster <- do.call(bselmodel, c(list(yi = d$y, sei = d$se, cluster = d$study, prior_heterogeneity = prior("point", list(.3)),
                                       prior_heterogeneity_allocation = prior("point", list(1)), prior_bias = bias,
                                       effect_direction = "positive"), settings))
  average <- do.call(RoBMA.mv, c(list(yi = d$y, V = d$se^2, random = list(~ 1 | study, ~ 1 | id), data = d, prior_bias = bias,
                                      effect_direction = "positive"), settings[names(settings) != "prior_effect"]))
  a <- .analysis(average)
  expect_true(any(.block_active(a, "study") & !.block_active(a, "id")))
  for (fit in list(cluster, average)) {
    effects <- .effect_draws(.analysis(fit))
    expect_lt(max(abs(effects$total - .blup_draws(.analysis(fit)))), 1e-6)
    expect_equal(unname(as.matrix(blup(fit))), unname(effects$total), tolerance = 1e-12)
  }
  expect_lt(max(abs(.effect_draws(.analysis(cluster))$parts$estimate)), 1e-6)
  parts <- lapply(ranef(average, expand = TRUE), as.matrix)
  for (key in c("study", "id")) expect_true(all(parts[[key]][!.block_active(a, key), ] == 0))
})

test_that("selection models without random effects return zero deviations", {
  d <- effect_data()
  fit <- do.call(bselmodel.mv, c(list(yi = d$y, V = shared_errors(d), effect_direction = "positive",
                                      prior_bias = prior_weightfunction("one-sided", .025, wf_fixed(c(1, .7)))),
                                 utils::modifyList(effect_settings, list(sample = 50L, chains = 1L))))
  expect_true(all(as.matrix(ranef(fit)) == 0))
  expect_true(all(as.matrix(ranef(fit, component = "total")) == 0))
  expect_true(all(as.matrix(blup(fit)) == .1))
})

test_that("random effects leave the random number stream of the user unchanged", {
  d <- effect_data()
  fit <- do.call(brma, c(list(yi = d$y, sei = d$se), utils::modifyList(effect_settings, list(sample = 100L, chains = 1L))))
  set.seed(2)
  before <- .Random.seed
  first <- blup(fit)
  expect_identical(.Random.seed, before)
  set.seed(1)
  expect_identical(blup(fit), first)
  # The draws are independent of those of a user who sets a common seed.
  fresh <- predict(fit, type = "estimate")
  effect <- as.matrix(ranef(fit))
  expect_lt(max(abs(diag(stats::cor(as.matrix(fresh) - .1, effect)))), .5)
  target <- attr(predict(fit, type = "blup"), "RoBMA_target")
  expect_identical(target$covariance_target, "latent")
})
