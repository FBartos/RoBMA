.joint_fixture <- function() {
  data.frame(y = c(.20, -.11, .26, .40, .14, .31, .11, .08, .23),
             se = rep(c(.12, .20, .30), 3L), x = rep(-1:1, 3L),
             g = factor(rep(letters[1:3], each = 3L)))
}

.joint_example <- function(only = FALSE) {
  BMA(yi = y, sei = se, mods = ~ x + g, data = .joint_fixture(), measure = "SMD",
      standardize_continuous_predictors = FALSE, set_contrast_factor_predictors = "treatment",
      prior_effect = prior("normal", list(.12, .35), prior_weights = 3),
      prior_effect_null = prior("point", list(0), prior_weights = 2),
      prior_mods = list(x = prior("normal", list(-.06,.22), prior_weights = 2),
                        g = prior_factor("normal", list(.08,.27), contrast = "treatment")),
      prior_mods_null = list(x = prior("point", list(0)),
                             g = prior("point", list(0), prior_weights = 2)),
      prior_heterogeneity = prior("point", list(.17)), prior_heterogeneity_null = NULL,
      only_priors = only, sample = 2500L, burnin = 250L, adapt = 500L, chains = 2L,
      parallel = FALSE, seed = 193L, convergence_checks = NULL, silent = TRUE)
}

# Independent oracle in observation space. Conditional on each gate state,
# the outcome covariance is V + X_on D X_on'. Gaussian conditioning gives
# the first two moments of every physical coefficient in that state.
.joint_reference <- function(X, y, V, mean, sd, group, inclusion) {
  D <- diag(sd^2, nrow = length(sd))
  states <- if (length(inclusion)) {
    as.matrix(expand.grid(rep(list(0:1), length(inclusion))))
  } else matrix(integer(), 1L, 0L)
  masses <- numeric(nrow(states))
  moments <- vector("list", nrow(states))
  for (i in seq_len(nrow(states))) {
    on <- c(1L, states[i, ])[group + 1L]
    model <- sweep(X, 2L, on, "*")
    covariance <- V + model %*% D %*% t(model)
    residual <- y - model %*% mean
    inverse <- solve(covariance)
    prior <- sum(stats::dbinom(states[i, ], 1L, inclusion, log = TRUE))
    masses[i] <- prior - sum(log(diag(chol(covariance)))) -
      .5 * drop(crossprod(residual, inverse %*% residual))
    gain <- D %*% t(model) %*% inverse
    center <- on * drop(mean + gain %*% residual)
    variance <- tcrossprod(on) * (D - gain %*% model %*% D)
    second <- variance + tcrossprod(center)
    moments[[i]] <- c(center, second[lower.tri(second, diag = TRUE)])
  }
  weights <- exp(masses - max(masses))
  weights <- weights / sum(weights)
  list(states = states, weights = weights, moments = drop(do.call(cbind, moments) %*% weights))
}

.joint_check <- function(fit, expected, groups) {
  a <- .analysis(fit)
  expect_true("RoBMA::GaussianJoint" %in% names(a$fit$execution$samplers))
  beta <- a$draws[, a$design$ids, drop = FALSE]
  points <- which(lower.tri(diag(ncol(beta)), diag = TRUE), arr.ind = TRUE)
  products <- beta[, points[, 1L], drop = FALSE] * beta[, points[, 2L], drop = FALSE]
  observed <- cbind(beta, products)
  truth <- expected$moments
  if (length(groups)) {
    active <- a$events[, groups, drop = FALSE]
    member <- vapply(seq_len(nrow(expected$states)), function(i) {
      rowSums(sweep(active, 2L, expected$states[i, ], "!=")) == 0L
    }, logical(nrow(beta)))
    expect_true(all(rowSums(member) == 1L))
    observed <- cbind(observed, member)
    truth <- c(truth, expected$weights)
  }
  .joint_mcse(observed, truth)
}

.joint_mcse <- function(observed, truth) {
  # Contiguous blocks of 50 draws stay within each of the two chains.
  # Six batch standard errors account for autocorrelation and testing
  # several joint probabilities and cross moments together.
  block <- (seq_len(nrow(observed)) - 1L) %/% 50L
  batches <- rowsum(observed, block, reorder = FALSE) / 50
  error <- apply(batches, 2L, stats::sd) / sqrt(nrow(batches))
  difference <- abs(colMeans(observed) - truth)
  expect_true(all(difference <= 6 * error + 1/nrow(observed)),
              info = paste("Observed minus reference:", paste(signif(difference, 4), collapse = ", ")))
}

test_that("a joint declaration follows compiled slab sites and whole-factor indicators", {
  previous <- RoBMA.options()[c("sampler.joint","sampler.gates","sampler.blocks")]
  on.exit(do.call(RoBMA.options, previous), add = TRUE)
  RoBMA.options(sampler.joint = "gaussian", sampler.gates = TRUE, sampler.blocks = TRUE)
  a <- .joint_example(TRUE)$analysis
  plan <- .gaussian_joint_plan(a)
  expect_identical(plan$ids, a$design$ids)
  expect_identical(plan$groups, c("intercept", "x", "g"))
  expect_identical(plan$group, c(1L, 2L, 3L, 3L))
  expect_identical(names(a$model$gates)[plan$gate_index], plan$groups)
  expect_identical(names(a$model$priors)[plan$index], plan$ids)
  expect_equal(plan$inclusion, c(.6, 2/3, 1/3))
  expect_equal(plan$mean, c(.12, -.06, .08, .08))
  expect_equal(plan$sd, c(.35, .22, .27, .27))
  expect_identical(plan$X, unname(a$design$matrix))
  for (j in seq_along(plan$nodes)) {
    site <- a$model$sites[[plan$nodes[j]]]
    expect_identical(site$id, plan$ids[j])
    expect_identical(site$active, 1L)
    expect_identical(site$gate, a$model$gates[[plan$groups[plan$group[j]]]])
  }
  RoBMA.options(sampler.gates = FALSE)
  expect_null(.gaussian_joint_plan(.joint_example(TRUE)$analysis))
  RoBMA.options(sampler.gates = TRUE, sampler.blocks = FALSE)
  expect_null(.gaussian_joint_plan(.joint_example(TRUE)$analysis))
  RoBMA.options(sampler.blocks = TRUE, sampler.joint = "off")
  expect_null(.gaussian_joint_plan(.joint_example(TRUE)$analysis))
})

test_that("changed conditional laws remain outside the Gaussian block", {
  data <- .joint_fixture()
  normal <- function(...) brma(yi = y, sei = se, data = data, measure = "SMD", only_priors = TRUE, ...)
  expect_null(.gaussian_joint_plan(normal(prior_effect = prior("normal", list(0, .4), list(0, Inf)))$analysis))
  expect_null(.gaussian_joint_plan(normal(prior_effect = prior("t", list(0, .4, 5)))$analysis))
  expect_null(.gaussian_joint_plan(normal(weights = rep(.8, nrow(data)))$analysis))
  expect_null(.gaussian_joint_plan(normal(mods = ~x, prior_mods = prior_regularized("ridge", .3))$analysis))
  other <- BMA(yi = y, sei = se, data = data, measure = "SMD",
               prior_effect_null = prior("point", list(.05)), only_priors = TRUE)
  expect_null(.gaussian_joint_plan(other$analysis))
  selected <- bselmodel(yi = y, sei = se, data = data, measure = "SMD", only_priors = TRUE)
  expect_null(.gaussian_joint_plan(selected$analysis))
  V <- diag(data$se^2) + .002
  joint <- brma.mv(yi = y, V = V, random = ~1 | g, data = data, measure = "SMD", only_priors = TRUE)
  expect_null(.gaussian_joint_plan(joint$analysis))
})

test_that("collapsed location gates match all eight dense Gaussian model probabilities", {
  previous <- RoBMA.options()[c("sampler.joint","sampler.gates","sampler.blocks","selection.sampler")]
  on.exit(do.call(RoBMA.options, previous), add = TRUE)
  RoBMA.options(sampler.joint = "gaussian", sampler.gates = TRUE, sampler.blocks = TRUE,
                selection.sampler = "slice.coarse")
  fit <- .joint_example()
  d <- .joint_fixture()
  X <- cbind(1, d$x, d$g == "b", d$g == "c")
  expected <- .joint_reference(X, d$y, diag(d$se^2 + .17^2),
    c(.12,-.06,.08,.08), c(.35,.22,.27,.27), c(1L,2L,3L,3L), c(.6,2/3,1/3))
  .joint_check(fit, expected, c("intercept", "x", "g"))
  a <- .analysis(fit)
  expect_true(all(a$draws[!a$events[, "g"], a$design$ids[3:4]] == 0))
})

test_that("a clustered Gaussian update retains the sampled cluster offset", {
  previous <- RoBMA.options()[c("sampler.joint","sampler.blocks","selection.sampler")]
  on.exit(do.call(RoBMA.options, previous), add = TRUE)
  RoBMA.options(sampler.joint = "clustered", sampler.blocks = TRUE, selection.sampler = "slice.coarse")
  d <- .joint_fixture()
  fit <- brma(yi = y, sei = se, data = d, measure = "SMD", cluster = g, mods = ~ x,
              standardize_continuous_predictors = FALSE,
              prior_effect = prior("normal", list(.1, .32)), prior_mods = prior("normal", list(-.07, .24)),
              prior_heterogeneity = prior("point", list(.24)),
              prior_heterogeneity_allocation = prior("point", list(.65)),
              sample = 2500L, burnin = 250L, adapt = 500L, chains = 2L, parallel = FALSE,
              seed = 134L, convergence_checks = NULL, silent = TRUE)
  V <- diag(d$se^2 + .24^2 * .35) + .24^2 * .65 * outer(d$g, d$g, "==")
  expected <- .joint_reference(cbind(1, d$x), d$y, V, c(.1, -.07), c(.32,.24), c(0L,0L), numeric())
  .joint_check(fit, expected, character())
})

test_that("a varying scale preserves the normalized likelihood and joint gate masses", {
  previous <- RoBMA.options()[c("sampler.joint","sampler.gates","sampler.blocks","selection.sampler")]
  on.exit(do.call(RoBMA.options, previous), add = TRUE)
  RoBMA.options(sampler.joint = "gaussian", sampler.gates = TRUE, sampler.blocks = TRUE,
                selection.sampler = "slice.coarse")
  d <- .joint_fixture()
  fit <- BMA(yi = y, sei = se, data = d, mods = ~ x, measure = "SMD",
             standardize_continuous_predictors = FALSE, prior_effect_null = NULL,
             prior_effect = prior("normal", list(.12, .35)),
             prior_mods = prior("normal", list(-.06,.22), prior_weights = 2),
             prior_mods_null = prior("point", list(0)),
             prior_heterogeneity = prior("normal", list(0,.35), list(0,Inf)),
             prior_heterogeneity_null = prior("point", list(0)),
             sample = 3000L, burnin = 500L, adapt = 500L, chains = 2L,
             parallel = FALSE, seed = 524L, convergence_checks = NULL, silent = TRUE)
  a <- .analysis(fit)
  expect_true("RoBMA::GaussianJoint" %in% names(a$fit$execution$samplers))
  tau <- Filter(function(s) identical(s$id, "tau"), a$model$sites)
  expect_length(tau, 2L)
  expect_true(all(names(tau) %in% a$fit$execution$samplers[["RoBMA::GaussianJoint"]]))
  # Integrate the coefficients analytically on the study scale, then the
  # nonzero heterogeneity slab by scalar quadrature. Diagonalizing the
  # covariance here is independent of the sampler's coefficient system.
  reference <- function(slope) {
    V <- diag(d$se^2) + .35^2 + slope * .22^2 * tcrossprod(d$x)
    basis <- eigen(V, symmetric = TRUE)
    z <- drop(crossprod(basis$vectors, d$y - .12 + slope * .06 * d$x))
    density <- function(tau) {
      diagonal <- outer(basis$values, tau^2, "+")
      exp(-.5 * colSums(log(diagonal) + z^2 / diagonal))
    }
    slab <- function(power) stats::integrate(function(tau) {
      2 * stats::dnorm(tau, sd = .35) * density(tau) * tau^power
    }, 0, Inf, rel.tol = 1e-9)$value
    # Tau prior odds are one, while the slope prior odds are two.
    (if (slope) 2 else 1) * c(density(0), slab(0), slab(1), slab(2))
  }
  off <- reference(FALSE)
  on <- reference(TRUE)
  truth <- c(off[1:2], on[1:2], off[3:4] + on[3:4]) / sum(off[1:2], on[1:2])
  x <- a$events[, "x"]
  h <- a$events[, "tau"]
  tau <- a$draws[, "tau"]
  expect_true(all(tau[!h] == 0))
  .joint_mcse(cbind(!x & !h, !x & h, x & !h, x & h, tau, tau^2), truth)
})

test_that("a cluster SD gate updates the offset and variance together", {
  previous <- RoBMA.options()[c("sampler.joint","sampler.gates","sampler.blocks","selection.sampler")]
  on.exit(do.call(RoBMA.options, previous), add = TRUE)
  RoBMA.options(sampler.joint = "clustered", sampler.gates = TRUE, sampler.blocks = TRUE,
                selection.sampler = "slice.coarse")
  d <- .joint_fixture()
  fit <- BMA(yi = y, sei = se, data = d, measure = "SMD", cluster = g, mods = ~ x,
             standardize_continuous_predictors = FALSE, prior_effect_null = NULL, prior_mods_null = list(x = NULL),
             prior_effect = prior("normal", list(.1, .32)), prior_mods = prior("normal", list(-.07, .24)),
             prior_heterogeneity = prior("point", list(.24)), prior_heterogeneity_null = prior("point", list(0)),
             prior_heterogeneity_allocation = prior("point", list(.65)),
             prior_heterogeneity_allocation_null = NULL,
             sample = 3000L, burnin = 500L, adapt = 500L, chains = 2L, parallel = FALSE,
             seed = 28L, convergence_checks = NULL, silent = TRUE)
  a <- .analysis(fit)
  expect_identical(names(a$model$gates), "tau")
  expect_true(a$model$gates[["tau"]] %in% a$fit$execution$samplers[["RoBMA::GaussianJoint"]])
  X <- cbind(1, d$x)
  V <- diag(d$se^2)
  kernel <- .35 * diag(nrow(d)) + .65 * outer(d$g, d$g, "==")
  total <- V + .32^2 + .24^2 * tcrossprod(d$x)
  residual <- d$y - .1 + .07 * d$x
  mass <- function(tau) {
    U <- chol(total + tau^2 * kernel)
    exp(-.5 * sum(forwardsolve(t(U), residual)^2)) / prod(diag(U))
  }
  p <- mass(.24) / (mass(0) + mass(.24))
  .joint_mcse(matrix(as.numeric(a$events[, "tau"])), p)
  expected <- function(tau) {
    .joint_reference(X, d$y, V + tau^2 * kernel, c(.1, -.07), c(.32,.24), c(0L,0L), numeric())$moments
  }
  .joint_check(fit, list(moments = (1-p)*expected(0) + p*expected(.24)), character())
})
