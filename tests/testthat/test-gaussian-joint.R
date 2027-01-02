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
  expect_identical(plan$fixed_offset, numeric(nrow(plan$X)))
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
  expect_null(.gaussian_joint_plan(normal(prior_effect = prior("point", list(.2)))$analysis))
  gated_point <- BMA(yi = y, sei = se, data = data, measure = "SMD", mods = ~ x,
                     prior_effect = prior("point", list(.2)), prior_effect_null = prior("point", list(0)),
                     prior_mods = prior("normal", list(0, .35)), only_priors = TRUE)
  expect_null(.gaussian_joint_plan(gated_point$analysis))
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

test_that("a fixed intercept allows exact switching of a six-slope indicator", {
  previous <- RoBMA.options()[c("sampler.joint","sampler.gates","sampler.blocks","selection.sampler")]
  on.exit(do.call(RoBMA.options, previous), add = TRUE)
  RoBMA.options(sampler.gates = TRUE, sampler.blocks = TRUE, selection.sampler = "slice.coarse")
  d <- data.frame(g = factor(rep(letters[1:7], each = 5L)), se = .05)
  # With known variance v, choose each non-reference group mean so that
  # its evidence ratio for N(0, s^2) against zero is exactly one.
  s <- .25
  v <- .05^2 / .9
  lambda <- 5 * s^2 / v
  avg <- sqrt(v / 5 * (1 + lambda) / lambda * log1p(lambda))
  d$y <- rep(c(0, rep(c(avg, -avg), 3L)), each = 5L) + rep(c(-.06,.04,0,-.02,.04), 7L)
  means <- tapply(d$y, d$g, mean)[-1L]
  log_bf <- sum(stats::dnorm(means, 0, sqrt(s^2 + v/5), log = TRUE) -
                stats::dnorm(means, 0, sqrt(v/5), log = TRUE))
  expect_equal(stats::plogis(log_bf), .5, tolerance = 1e-12)

  for (policy in c("auto", "clustered")) {
    RoBMA.options(sampler.joint = policy)
    fit <- BMA(yi = y, sei = se / sqrt(.9), mods = ~g, data = d, measure = "SMD",
               set_contrast_factor_predictors = "treatment",
               prior_effect = prior("point", list(0)), prior_effect_null = NULL,
               prior_mods = prior_factor("normal", list(0, s), contrast = "treatment"),
               prior_mods_null = prior("point", list(0)),
               prior_heterogeneity = prior("point", list(0)), prior_heterogeneity_null = NULL,
               chains = 2L, sample = 1000L, adapt = 200L, burnin = 100L, seed = 421L,
               silent = TRUE, parallel = FALSE)
    a <- .analysis(fit)
    plan <- .gaussian_joint_plan(a)
    expect_identical(plan$index, 2:7)
    expect_identical(plan$group, rep(1L, 6L))
    expect_identical(plan$X, a$model$data$X[, 2:7, drop = FALSE])
    expect_identical(plan$fixed_offset, numeric(nrow(d)))
    expect_identical(a$fit$execution$samplers[["RoBMA::GaussianJoint"]],
                     c(plan$nodes, unname(a$model$gates["g"])))
    # With this single gate and no other random sources the collapsed
    # updates are independent fair coins. Both inclusion counts and change
    # counts have binomial margins. Check each chain within six SDs.
    chains <- split(a$events[, "g"], a$chain)
    expect_length(chains, 2L)
    for (events in chains) {
      n <- length(events)
      expect_equal(n, 1000L)
      expect_lte(abs(sum(events) - n/2), 3 * sqrt(n))
      expect_lte(abs(sum(diff(events) != 0) - (n-1)/2), 3 * sqrt(n-1))
    }
  }
})

.joint_fixed_cluster <- function(only = FALSE) {
  d <- .joint_fixture()
  d$z <- rep(c(0, 1, 2), each = 3L)
  brma(yi = y, sei = se, data = d, measure = "SMD", cluster = g, mods = ~ x + z,
       standardize_continuous_predictors = FALSE, prior_effect = prior("point", list(.16)),
       prior_mods = list(x = prior("normal", list(-.07, .24)), z = prior("point", list(.12))),
       prior_heterogeneity = prior("point", list(.24)),
       prior_heterogeneity_allocation = prior("point", list(.65)),
       only_priors = only, sample = 2500L, burnin = 250L, adapt = 500L, chains = 2L,
       parallel = FALSE, seed = 134L, convergence_checks = NULL, silent = TRUE)
}

test_that("fixed intercept and slope add to the sampled cluster offset", {
  previous <- RoBMA.options()[c("sampler.joint","sampler.blocks","selection.sampler")]
  on.exit(do.call(RoBMA.options, previous), add = TRUE)
  RoBMA.options(sampler.joint = "clustered", sampler.blocks = TRUE, selection.sampler = "slice.coarse")
  fit <- .joint_fixed_cluster()
  a <- .analysis(fit)
  d <- .joint_fixture()
  offset <- .16 + .12 * rep(0:2, each = 3L)
  plan <- .gaussian_joint_plan(a)
  expect_identical(plan$index, 2L)
  expect_identical(plan$ids, a$design$ids[2L])
  expect_identical(plan$fixed_offset, offset)
  expect_identical(plan$X, a$model$data$X[, 2L, drop = FALSE])
  expect_identical(a$fit$execution$samplers[["RoBMA::GaussianJoint"]],
                   c(plan$nodes, paste0("auxiliary", a$latent$indices$gamma)))
  # Integrate random cluster effects by a dense covariance and subtract
  # the fixed predictor from y before conditioning on the free coefficient.
  V <- diag(d$se^2 + .24^2 * .35) + .24^2 * .65 * outer(d$g, d$g, "==")
  expected <- .joint_reference(cbind(d$x), d$y - offset, V, -.07, .24, 0L, numeric())
  x <- a$draws[, plan$ids]
  .joint_mcse(cbind(x, x^2), expected$moments)
})

test_that("a cluster-level factor can switch under equivalent Gaussian representations", {
  old <- RoBMA.options()
  on.exit(do.call(RoBMA.options, old), add = TRUE)
  RoBMA.options(selection.sampler = "slice.coarse", sampler.joint = "auto")
  n <- 10L
  k <- 9L
  d <- data.frame(g = factor(rep(seq_len(k), n)), id = seq_len(k*n))
  se <- .05
  tau <- .25
  rho <- .85
  shared <- tau^2 * rho
  within <- se^2 + tau^2 * (1-rho)
  # The eight non-reference group means each give unit marginal odds.
  v <- shared + within/n
  lambda <- .5^2/v
  center <- sqrt(v * (1+lambda)/lambda * log1p(lambda))
  d$y <- rep(c(0, rep(c(center,-center), 4)), n) +
    rep(as.numeric(scale(qnorm((seq_len(n)-.5)/n))) * sqrt(within), each = k)
  V <- diag(within,nrow(d)) + shared * outer(d$g, d$g, "==")
  X <- model.matrix(~g, d)[,-1,drop=FALSE]
  logp <- function(M) {
    -.5 * (as.numeric(determinant(M, logarithm = TRUE)$modulus) + sum(d$y * solve(M, d$y)))
  }
  exact <- plogis(logp(V + .25 * tcrossprod(X)) - logp(V))
  expect_equal(exact, .5, tolerance = 1e-8)
  point <- function(x) prior("point", list(x))
  check <- function(fun, ...) {
    f <- fun(yi = d$y, data = d, mods = ~g, measure = "SMD", ...,
      set_contrast_factor_predictors = "treatment",
      prior_effect = point(0), prior_effect_null = NULL,
      prior_mods = prior_factor("normal", list(0, .5), contrast = "treatment"),
      prior_mods_null = point(0),
      chains = 2L, sample = 500L, adapt = 250L, burnin = 100L, seed = 17L,
      parallel = FALSE, silent = TRUE, convergence_checks = NULL)
    a <- f$analysis
    for (gate in split(a$events[, "g"], a$chain)) {
      expect_gt(sum(diff(gate) != 0), 90L)
      expect_lt(abs(mean(gate) - exact), .13)
    }
    invisible(a)
  }
  check(BMA.mv, V = V, random = NULL)
  check(BMA.mv, V = diag(within,nrow(d)), random = ~1|g, prior_heterogeneity_null = NULL,
        prior_heterogeneity = point(sqrt(shared)))
  check(BMA.mv, V = diag(se^2,nrow(d)), random = list(group = ~1|g, row = ~1|id),
        prior_heterogeneity_null = NULL, scale = list(group = ~1, row = ~1),
        prior_scale = list(group = list(intercept = point(sqrt(shared))),
                           row = list(intercept = point(sqrt(within - se^2)))))
  a <- check(BMA, sei = rep(se,nrow(d)), cluster = d$g, prior_heterogeneity_null = NULL,
             prior_heterogeneity = point(tau), prior_heterogeneity_allocation = point(rho))
  b <- check(RoBMA, sei = rep(se,nrow(d)), cluster = d$g, prior_heterogeneity_null = NULL, prior_heterogeneity = point(tau),
        prior_heterogeneity_allocation = point(rho), prior_bias_null = NULL,
        prior_bias = prior_weightfunction("one-sided", .025, wf_fixed(c(1,1))))
  neutral <- prior_weightfunction("one-sided", .025, wf_fixed(c(1,1)))
  check(RoBMA.mv, V=diag(within,nrow(d)), random=~1|g,
        prior_heterogeneity=point(sqrt(shared)), prior_heterogeneity_null=NULL,
        prior_bias=neutral, prior_bias_null=NULL)
  check(RoBMA.mv, V=diag(se^2,nrow(d)), random=list(group=~1|g,row=~1|id),
        prior_heterogeneity_null=NULL, scale=list(group=~1,row=~1),
        prior_scale=list(group=list(intercept=point(sqrt(shared))),
                         row=list(intercept=point(sqrt(within - se^2)))),
        prior_bias=neutral, prior_bias_null=NULL)
  # The restored innovations have a known conditional Normal law, given
  # the selected coefficient and observed group mean.
  for (fit in list(a,b)) {
    beta <- fit$draws[, "mu_g[1]"]
    variance <- within / (within + n*shared)
    conditional <- (center-beta) * sqrt(shared) / v
    noise <- (fit$draws[, "gamma[2]"] - conditional) / sqrt(variance)
    expect_lt(abs(mean(noise)), .15)
    expect_lt(abs(mean(noise^2)-1), .25)
  }
})

test_that("whitened gate proposals use the observation basis for every column", {
  previous <- RoBMA.options()
  on.exit(do.call(RoBMA.options, previous), add = TRUE)
  RoBMA.options(selection.sampler="slice.coarse", sampler.joint="auto")
  d <- data.frame(id = seq_len(12), cl = rep(1:4, each=3),
                  y = c(.45,.30,.50,-.10,.05,0,.35,.25,.40,.60,.55,.45))
  V <- diag(.04,12) + .03 * outer(d$cl,d$cl,"==")
  logp <- function(M) {
    -.5 * (as.numeric(determinant(M, logarithm = TRUE)$modulus) + sum(d$y * solve(M, d$y)))
  }
  for (tau in c(0,.2)) {
    S <- V + diag(tau^2, 12)
    inclusion <- plogis(logp(S + .5^2) - logp(S))
    center <- sum(solve(S, d$y)) / (1/.5^2 + sum(solve(S)))
    fit <- function(...) BMA.mv(yi=y, V=V, data=d, measure="SMD", ...,
      prior_effect=prior("normal",list(0,.5)), prior_effect_null=prior("point",list(0)),
      known_v_parameterization="whitened", chains=2L, sample=1800L, adapt=400L, burnin=150L,
      parallel=FALSE, seed=42L, silent=TRUE, convergence_checks=NULL)
    f <- if (tau==0) fit(random=NULL) else fit(random=~1|id,
      prior_heterogeneity=prior("point",list(tau)), prior_heterogeneity_null=NULL)
    expect_lt(abs(mean(f$analysis$events[, "intercept"]) - inclusion), .05)
    expect_lt(abs(mean(f$analysis$draws[, "mu_intercept"]) - inclusion * center), .025)
  }
})

test_that("a mean-centered random effect keeps a reversible gate proposal", {
  previous <- RoBMA.options()
  on.exit(do.call(RoBMA.options, previous), add = TRUE)
  RoBMA.options(selection.sampler="slice.coarse", sampler.joint="auto")
  d <- data.frame(cl=rep(1:4, each=3),
                  y=c(.45,.30,.50,-.10,.05,0,.35,.25,.40,.60,.55,.45))
  K <- outer(d$cl,d$cl,"==")
  V <- diag(.04,12) + .03*K
  # The latent intercept prior is centered on mu. Its observation
  # contribution subtracts mu, so the complete predictor is unsuitable
  # for constructing a reversible shift of that same mu.
  fit <- function(fun, ...) fun(yi=y, V=V, random=~1|cl, data=d, measure="SMD", ...,
    prior_effect=prior("normal",list(0,.5)), prior_effect_null=prior("point",list(0)),
    prior_heterogeneity=prior_random(cl=random_block(parameterization="mean_centered")),
    prior_heterogeneity_null=NULL, chains=2L, sample=4000L, adapt=500L, burnin=500L,
    parallel=FALSE, seed=42L, silent=TRUE, convergence_checks=NULL)
  neutral <- prior_weightfunction("one-sided", .025, wf_fixed(c(1,1)))
  for (f in list(fit(BMA.mv), fit(RoBMA.mv, prior_bias=neutral, prior_bias_null=NULL))) {
    a <- f$analysis
    gate <- a$model$gates[["intercept"]]
    sites <- a$model$sampler_sites
    index <- match(gate, vapply(sites, function(s) s$node, ""))
    expect_identical(sites[[index]]$working$predictor, "eta")
    evidence <- function(on) {
      density <- function(tau) {
        S <- V + tau^2*K + on*.5^2
        logp <- -.5 * (as.numeric(determinant(S, logarithm=TRUE)$modulus) + sum(d$y * solve(S,d$y)))
        exp(logp + BayesTools::bt_log_density(a$priors$tau,tau))
      }
      integrate(Vectorize(density), 0, Inf, rel.tol=1e-8)$value
    }
    odds <- evidence(1) / evidence(0)
    expect_lt(abs(mean(a$events[,"intercept"]) - odds/(1+odds)), .085)
  }
})

test_that("centered random effects start with positive prior scales", {
  previous <- RoBMA.options()
  on.exit(do.call(RoBMA.options, previous), add = TRUE)
  RoBMA.options(selection.sampler="slice.coarse", sampler.joint="auto")
  centers <- seq(-.55,.55,length.out=15) + .14
  d <- data.frame(cl=factor(rep(seq_along(centers),each=4)),
                  y=rep(centers,each=4) + rep(c(-.12,-.04,.04,.12),15))
  fit <- function(fun, ...) fun(yi=y, V=diag(.02,nrow(d)), data=d, random=~1|cl,
    measure="SMD", prior_effect=prior("normal",list(0,.5)), prior_effect_null=prior("point",list(0)),
    prior_heterogeneity=prior_random(cl=random_block(parameterization="mean_centered")),
    prior_heterogeneity_null=NULL, ..., chains=2L, sample=1200L, adapt=500L, burnin=500L,
    seed=101L, silent=TRUE, parallel=FALSE, convergence_checks=NULL)
  neutral <- prior_weightfunction("one-sided", .025, wf_fixed(c(1,1)))
  for (model in list(fit(BMA.mv),fit(RoBMA.mv, prior_bias=neutral, prior_bias_null=NULL))) {
    a <- model$analysis
    expect_equal(.centered_starts(a)$tau, BayesTools::bt_quantile(a$priors$tau,.5))
    # Integrate the common location analytically using the covariance
    # of the 15 group means. Their within-group contrasts cancel.
    mass <- function(tau) {
      v <- tau^2 + .02/4
      lp <- -.5 * (length(centers)*log(v) + sum(centers^2)/v)
      ratio <- .25 * length(centers)/v
      log_bf <- -.5*log1p(ratio) + .5*.25*sum(centers)^2 / (v^2*(1+ratio))
      exp(lp + log1p(exp(log_bf)) + BayesTools::bt_log_density(a$priors$tau,tau))
    }
    reference <- integrate(function(x) x*mass(x),0,Inf)$value / integrate(mass,0,Inf)$value
    for (x in split(a$draws[,"tau"],a$chain)) expect_lt(abs(mean(x)-reference), .05)
  }
})

# Moments of the intercept, the slope b of the column z and tau. The intercept
# N(m, s^2) is integrated exactly, the slope with a half-Cauchy(0, 1) prior and
# the declared values of tau, or rows of several parameters, by quadrature.
.slope_reference <- function(y, z, covariance, tau, mass, m, s) {
  tau <- as.matrix(tau)
  u <- (seq_len(1000L) - .5) / 1000
  b <- u / (1 - u)
  one <- rep(1, length(y))
  cells <- do.call(rbind, lapply(seq_len(nrow(tau)), function(j) {
    C <- covariance(tau[j, ]) + s^2
    S <- solve(C, cbind(y - m, z, one))
    quadratic <- sum((y - m) * S[, 1L]) - 2 * b * sum(z * S[, 1L]) + b^2 * sum(z * S[, 2L])
    center <- m + s^2 * (sum(S[, 1L]) - b * sum(S[, 2L]))
    cbind(mass[j] - .5 * c(determinant(C)$modulus) - .5 * quadratic + stats::dcauchy(b, log = TRUE) - 2 * log1p(-u),
          center, center^2 + s^2 - s^4 * sum(S[, 3L]), b < .3, b < 1, matrix(tau[j, ], length(b), ncol(tau), byrow = TRUE))
  }))
  weight <- exp(cells[, 1L] - max(cells[, 1L]))
  drop(crossprod(cells[, -1L], weight / sum(weight)))
}

test_that("PET and PEESE slopes are sampled with the coefficients integrated", {
  d <- .joint_fixture()
  d$y <- d$y + 1.2 * d$se
  tau <- 1.6 * (seq_len(200L) - .5) / 200
  for (case in list(list(bPET, 1, 1), list(bPET, 1, -1), list(bPEESE, 2, 1))) {
    z <- d$se^case[[2L]]
    sign <- case[[3L]]
    fit <- case[[1L]](yi = sign * d$y, sei = d$se, measure = "SMD", effect_direction = if (sign == 1) "positive" else "negative",
                      prior_effect = prior("normal", list(.1 * sign, .32)),
                      prior_heterogeneity = prior("normal", list(0, .35), list(0, Inf)),
                      prior_bias = (if (case[[2L]] == 1) prior_PET else prior_PEESE)("cauchy", list(0, 1), list(0, Inf)),
                      sample = 4000L, burnin = 250L, adapt = 250L, chains = 2L, parallel = FALSE, seed = 77L,
                      convergence_checks = NULL, silent = TRUE)
    a <- .analysis(fit)
    expect_identical(names(a$fit$execution$samplers), "RoBMA::GaussianJoint")
    expect_length(a$fit$execution$samplers[[1L]], 3L)
    truth <- .slope_reference(d$y, z, function(t) diag(d$se^2 + t^2), tau, stats::dnorm(tau, 0, .35, log = TRUE), .1, .32)
    mu <- sign * a$draws[, "mu_intercept"]
    b <- a$draws[, if (case[[2L]] == 1) "PET" else "PEESE"]
    .joint_mcse(cbind(mu, mu^2, b < .3, b < 1, a$draws[, "tau"]), truth)
  }
})

test_that("a clustered PET slope is sampled with coefficients and cluster effects integrated", {
  d <- .joint_fixture()
  fit <- bPET(yi = y, sei = se, data = d, measure = "SMD", cluster = g, effect_direction = "positive",
              prior_effect = prior("normal", list(.1, .32)), prior_heterogeneity = prior("normal", list(0, .35), list(0, Inf)),
              prior_heterogeneity_allocation = prior("beta", list(2, 1)), prior_bias = prior_PET("cauchy", list(0, 1), list(0, Inf)),
              sample = 4000L, burnin = 250L, adapt = 250L, chains = 2L, parallel = FALSE, seed = 78L,
              convergence_checks = NULL, silent = TRUE)
  a <- .analysis(fit)
  expect_identical(names(a$fit$execution$samplers), "RoBMA::GaussianJoint")
  same <- outer(d$g, d$g, "==")
  grid <- expand.grid(tau = 1.6 * (seq_len(40L) - .5) / 40, rho = (seq_len(20L) - .5) / 20)
  truth <- .slope_reference(d$y, d$se, function(x) diag(d$se^2 + x[1L]^2 * (1 - x[2L])) + x[1L]^2 * x[2L] * same,
                            cbind(grid$tau, grid$rho, grid$tau * grid$rho),
                            stats::dnorm(grid$tau, 0, .35, log = TRUE) + stats::dbeta(grid$rho, 2, 1, log = TRUE), .1, .32)
  mu <- a$draws[, "mu_intercept"]
  b <- a$draws[, "PET"]
  tau <- a$draws[, "tau"]
  rho <- a$draws[, "rho"]
  .joint_mcse(cbind(mu, mu^2, b < .3, b < 1, tau, rho, tau * rho), truth)
})

test_that("the joint sampler finds the width of the heterogeneity under a diffuse prior", {
  y <- rep(c(-.35, .35, -.30, .30), 5)
  fit <- brma(yi = y, sei = rep(.1, 20), measure = "SMD", prior_effect = prior("normal", list(0, .35)),
              prior_heterogeneity = prior("gamma", list(.02, .02)), sample = 2000L, burnin = 300L, adapt = 300L, chains = 2L,
              parallel = FALSE, seed = 113L, convergence_checks = NULL, silent = TRUE)
  a <- .analysis(fit)
  tau <- (seq_len(2000L) - .5) / 1000
  mass <- vapply(tau, function(t) {
    C <- diag(.01 + t^2, 20) + .35^2
    -.5 * (c(determinant(C)$modulus) + sum(y * solve(C, y)))
  }, 0) + stats::dgamma(tau, .02, .02, log = TRUE)
  weight <- exp(mass - max(mass))
  .joint_mcse(cbind(a$draws[, "tau"]), sum(weight * tau) / sum(weight))
})

test_that("a single intercept with a scale regression keeps its own update", {
  d <- .joint_fixture()
  joint <- function(model, ...) {
    fit <- do.call(model, list(yi = quote(y), sei = quote(se), data = d, measure = "SMD", scale = ~ x, ...,
                 sample = 100L, burnin = 50L, adapt = 250L,
                 chains = 1L, parallel = FALSE, seed = 5L, convergence_checks = NULL, silent = TRUE))
    "RoBMA::GaussianJoint" %in% names(.analysis(fit)$fit$execution$samplers)
  }
  expect_false(joint(brma))
  expect_true(joint(brma, mods = ~ x))
  expect_true(joint(brma, cluster = quote(g)))
  expect_true(joint(bPET, effect_direction = "positive"))
  expect_true(joint(BMA, prior_heterogeneity_null = NULL))
})

test_that("the variance share of clusters is sampled apart in averaged regressions", {
  previous <- RoBMA.options()["sampler.joint"]
  on.exit(do.call(RoBMA.options, previous), add = TRUE)
  size <- function(policy, ...) {
    RoBMA.options(sampler.joint = policy)
    fit <- do.call(BMA, list(yi = quote(y), sei = quote(se), data = .joint_fixture(), measure = "SMD", cluster = quote(g), ...,
                             sample = 100L, burnin = 50L, adapt = 250L, chains = 1L, parallel = FALSE, seed = 5L,
                             convergence_checks = NULL, silent = TRUE))
    plan <- .analysis(fit)$sampler_plan
    lengths(lapply(plan, `[[`, "nodes"))[vapply(plan, `[[`, "", "method") == "GaussianJoint"]
  }
  # The intercept, the SD, their indicators, the share and three clusters
  expect_identical(size("auto"), 8L)
  expect_identical(size("clustered"), 8L)
  # One slope and its indicator more
  expect_identical(size("auto", mods = ~ x), 9L)
  expect_identical(size("clustered", mods = ~ x), 10L)
})
