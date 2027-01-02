test_that("only dense product-selection blocks request an exchange correction", {
  eligible <- function(V, sampling = FALSE, best = FALSE, K = diag(nrow(V)),
                       partition = list(seq_len(nrow(V)))) {
    .dense_selection_exchange(list(
      selection = list(known = V, partition = partition, sampling = sampling,
                       integrated = 1L, kernels = list(K), best = best),
      bias = list(kind = "selection"), se = sqrt(diag(V))))
  }
  V <- .04 * .6^abs(outer(1:6, 1:6, "-"))
  expect_true(eligible(V))
  # A dependent block with nonunit case powers fails before sampler assignment.
  se <- sqrt(diag(V))
  bias <- .bias_plan(list(prior_weightfunction()), rep(.2, 6), se, "positive", rep(FALSE, 6), TRUE)
  expect_error(.selection_plan(bias, data.frame(), V, se, NULL, NULL,
    set_selection_likelihood_control(), weights = c(2, rep(1, 5))),
    "selected independently", class = "RoBMA_input_error")
  blocks <- function(sizes, shared = NULL) {
    id <- rep(seq_along(sizes), sizes)
    rows <- seq_along(id)
    sampling <- .04 * .6^abs(outer(rows, rows, "-")) * outer(id, id, "==")
    kernel <- diag(length(id))
    if (!is.null(shared)) kernel[id == shared, id == shared] <- 1
    eligible(sampling, K = kernel, partition = split(rows, id))
  }
  expect_true(blocks(8L))
  expect_true(blocks(c(5L, 8L)))
  expect_false(blocks(9L))
  expect_false(blocks(c(8L, 9L)))
  expect_false(blocks(c(9L, 8L)))
  expect_false(blocks(c(6L, 9L), shared = 2L))
  for (n in 2:4) expect_false(eligible(V[seq_len(n), seq_len(n)]))
  expect_false(eligible(.04 * diag(6) + .01))
  group <- rep(1:3, each = 2L)
  expect_false(eligible(.04 * diag(6) + .01 + .01 * outer(group, group, "==")))
  expect_false(eligible(V, best = TRUE))
  expect_false(eligible(V, sampling = TRUE))
  expect_false(eligible(V, K = outer(group, group, "==")))
})

test_that("rare publication preserves the first two moments of the selected mean", {
  previous <- RoBMA.options()
  on.exit(do.call(RoBMA.options, previous), add = TRUE)
  RoBMA.options(selection.coarse_grid = c(mean = 0, variance = 0, log_weight = 0))
  A <- .55 * cbind(c(.09, .075, .05, .12, .08), c(.03, -.04, .10, -.01, -.08))
  V <- tcrossprod(A) + diag(c(.16, .18, .15, .145, .16)^2)
  y <- c(.17, .27, .15, -.06, .08)
  expect_no_warning(fit <- bselmodel.mv(y, V, measure = "SMD", effect_direction = "positive",
    prior_effect = prior("uniform", list(-.18, -.04)),
    prior_bias = prior_weightfunction("one-sided", .1, wf_fixed(c(1, .032))),
    chains = 2L, seed = 753003L, adapt = 250L, burnin = 100L, sample = 3500L,
    parallel = FALSE, silent = TRUE, convergence_checks = NULL))
  info <- selection_sampler_info(fit = fit)
  expect_equal(info$sampling_simulated, 7200)
  expect_lt(info$acceptance_rate, info$min_acceptance)

  # Conditional on the two Gaussian factors in A, multiply the five
  # probabilities .032 + .968 P(Y_i > cut_i). Integrate the factors by
  # Gauss-Hermite and the Gaussian likelihood divided by this probability
  # over the uniform prior by Gauss-Legendre (28 nodes per dimension).
  # The block probability stays below 0.0001 throughout the prior.
  mu <- matrix(.analysis(fit)$draws[, "mu_intercept"], ncol = 2L)
  expect_lt(abs(mean(mu) + .1142746111), 5 * posterior::mcse_mean(mu))
  expect_lt(abs(mean(mu^2) - .01443783322), 5 * posterior::mcse_mean(mu^2))
})

test_that("extra shift and scale moves preserve the selected likelihood", {
  # Two independent blocks, one for each move. Only the first outcome
  # is selected. Each move preserves the auxiliary Gaussian observations
  # but changes that first mean. A wide grid makes the correction matter.
  observed <- c(.34, 0, 0, 0, 0)
  data <- list(y = rbind(observed, observed), V = .01 * .3^abs(outer(1:5, 1:5, "-")),
    se = rep(.1, 5), cut = 2, omega = c(1, .03), ranks = 1:2, bin = c(1, 0, 0, 0, 0),
    control = c(1, 0, 512, 8192, 8, .005, 1), x = c(.18, -.21, .2, -.18),
    lam = .3, prec = c(1250, 1250), obs = c(.3, .3))
  z <- paste0("z", 1:4)
  normal <- prior("normal", list(0, 1))
  model <- bt_model("model {
    m[1,1] <- tau
    m[2,1] <- mu
    for (i in 1:2) {
      for (j in 2:5) { m[i,j] <- 0 }
      y[i,1:5] ~ drmselected(m[i,], V[,], se[], cut, omega[], ranks[], bin[], control[], 0)
      eta[i] <- mu + lam * u
      obs[i] ~ dnorm(eta[i], prec[i])
    }
    z[1] <- z1
    z[2] <- z2
    z[3] <- z3
    z[4] <- z4
    for (j in 1:4) { x[j] ~ dnorm(tau * z[j], 10000) }
  }", data, c(list(mu = prior("normal", list(0, .35)), tau = prior("uniform", list(.06, .4)),
                   u = normal), stats::setNames(rep(list(normal), 4), z)),
    nulls = list(mu = prior("point", list(0))))
  sites <- lapply(model$sites, function(site) {
    site$scale <- .2
    site$role <- if (is.null(site$law)) "indicator" else
      switch(site$id, mu = "intercept", tau = "scale", "innovation")
    site
  })
  gate <- model$gates[["mu"]]
  slab <- names(sites)[vapply(sites, function(s) s$role == "intercept", TRUE)]
  sites[[slab]]$transport <- c(0, .35, 1)
  sites[[gate]]$working <- list(y = data$obs, X = matrix(1, 2, 1), weight = c(1, 1),
                                predictor = "eta", loading = "lam", membership = c(1, 1))
  groups <- list(
    list(method = "LocationScale", nodes = c("tau", z), scale_share_mode = -1L, coarse = TRUE, exchange = TRUE),
    list(method = "LocationBlock", nodes = c(slab, gate, "u"), coarse = TRUE, exchange = TRUE))
  model <- BayesTools::bt_sampler_program(model, groups, sites, modules = "RoBMA", grid = c(12, 0, 0))
  fit <- bt_fit(model, chains = 1L, sample = 3500L, adapt = 250L, burnin = 200L, seed = 762461L, silent = TRUE)
  draws <- as.matrix(fit$population)

  # For either first mean b the selected likelihood is proportional to
  # dnorm(.34, b, sqrt(.0091)) / (.03 + .97 * pnorm((b - .2) / .1)).
  # Integrating out z gives independent x with variance tau^2 + .0001.
  # Integrating out u gives mean(obs) variance .0904 about mu. Integrate
  # each scalar posterior by quadrature, including the point mass at zero.
  tau <- draws[, "tau"]
  mu <- draws[, "mu"]
  expect_lt(abs(mean(tau) - .2570641406), 5 * posterior::mcse_mean(tau))
  expect_lt(abs(mean(tau^2) - .07062224293), 5 * posterior::mcse_mean(tau^2))
  expect_lt(abs(mean(mu) - .2571983444), 5 * posterior::mcse_mean(mu))
  expect_lt(abs(mean(mu^2) - .08186240965), 5 * posterior::mcse_mean(mu^2))
})

test_that("a dense proposal is reproducible with or without the normalizer cache", {
  previous <- RoBMA.options()[c("selection.cache_max_bytes", "selection.cache_retain")]
  on.exit(do.call(RoBMA.options, previous), add = TRUE)
  RoBMA.options(selection.cache_retain = TRUE)
  # The dense block uses exchange. The two-row block populates the cache.
  group <- c(rep(1L, 5L), 2L, 2L)
  V <- .04 * .6^abs(outer(1:7, 1:7, "-")) * outer(group, group, "==")
  y <- c(.25, .48, .46, .06, -.15, .12, .17)
  fit <- function(bytes, points = 512L) {
    RoBMA.options(selection.cache_max_bytes = bytes)
    bselmodel.mv(y, V, selection_control = set_selection_likelihood_control(points_per_scramble = points),
      measure = "SMD", effect_direction = "positive",
      prior_effect = prior("normal", list(0, .35)),
      prior_bias = prior_weightfunction(steps = .025, weights = wf_fixed(c(1, .5))),
      chains = 1L, sample = 80L, adapt = 20L, burnin = 20L, seed = 155L,
      parallel = FALSE, silent = TRUE, convergence_checks = NULL)
  }
  uncached <- fit(0)
  cached <- fit(65536)
  groups <- .analysis(cached)$model$sampler_plan_spec$groups
  expect_true(any(vapply(groups, function(g) isTRUE(g$exchange), TRUE)))
  expect_identical(as_draws_matrix(cached), as_draws_matrix(uncached))
  expect_gt(length(.analysis(cached)$fit$execution$module_state[[1L]]$entries), 0L)
  # A larger integration budget admits a tensor rule for five rows.
  # The exchange proposal still uses the same moment approximation.
  expect_identical(as_draws_matrix(fit(0, 1024L)), as_draws_matrix(uncached))
  stripped <- remove_selection_cache(cached)
  expect_null(.analysis(stripped)$fit$execution$module_state)
  extended <- update(cached, sample_extend = 20L)
  expect_identical(as_draws_matrix(extended),
                   as_draws_matrix(update(stripped, sample_extend = 20L)))

  expected <- attr(selection_sampler_info(fit = extended), "details")
  expect_equal(expected$run, 1:2)
  expect_equal(expected$simulated, expected$proposed)
  expect_equal(expected$simulated_accepted, expected$accepted)
})

# Condition on the middle two rows. For the four-row AR(1) covariance
# the outer rows are then independent. For three rows only one remains.
# Split the two quadratures at the publication cut before applying the
# Gaussian density, so the integrands on each rectangle are smooth.
.sibling_moments <- function(y, V, weight) {
  grid <- seq(-1.2, 1.5, by = .02)
  middle <- 2:3
  S <- V[middle, middle]
  P <- solve(S)
  B <- V[-middle, middle, drop = FALSE] %*% P
  residual <- V[-middle, -middle, drop = FALSE] - B %*% t(V[-middle, middle, drop = FALSE])
  stopifnot(all(abs(residual[row(residual) != col(residual)]) < 1e-12))
  sd <- sqrt(diag(residual))
  cut <- stats::qnorm(.975) * .2
  # Gauss-Legendre nodes and weights on [-1, 1].
  i <- 1:23
  J <- matrix(0, 24, 24)
  J[cbind(i, i + 1L)] <- i / sqrt(4 * i^2 - 1)
  rule <- eigen(J + t(J), symmetric = TRUE)
  log_mass <- vapply(grid, function(mu) {
    bounds <- c(-1.8, cut - mu, 1.8)
    half <- diff(bounds) / 2
    z <- as.vector(outer(rule$values + 1, half) + rep(bounds[1:2], each = 24))
    w <- as.vector(outer(rule$vectors[1, ]^2 * 2, half * c(weight, 1)))
    x <- rbind(rep(z, times = length(z)), rep(z, each = length(z)))
    density <- exp(-.5 * colSums(x * (P %*% x)))
    prob <- weight + (1 - weight) * stats::pnorm((B %*% x + mu - cut) / sd)
    remaining <- if (nrow(prob) == 1L) prob[1, ] else prob[1, ] * prob[2, ]
    # The bivariate Gaussian normalizing constant cancels across mu.
    log(sum(outer(w, w) * density * remaining))
  }, 0)
  log_target <- stats::dnorm(grid, 0, .35, log = TRUE) - log_mass -
    .5 * vapply(grid, function(mu) sum((y - mu) * solve(V, y - mu)), 0)
  w <- exp(log_target - max(log_target))
  c(sum(grid * w), sum(grid^2 * w)) / sum(w)
}

test_that("a mixed dense fit uses the correction for the block that changes", {
  previous <- RoBMA.options()
  on.exit(do.call(RoBMA.options, previous), add = TRUE)
  RoBMA.options(selection.coarse_grid = c(mean = 4, variance = .3, log_weight = .15),
                selection.coarse_min_acceptance = 0)
  # A stronger selection effect separates the normalized and uncorrected
  # posterior means even with this short run.
  weight <- .35
  for (size in 2:4) {
    # The seven-row block enables exchange, but its mean is fixed. The
    # only estimated coefficient changes the smaller block.
    x <- rep(0:1, c(7L, size))
    d <- data.frame(y = .2 + .12 * sin(seq_along(x)), x = x)
    at <- sequence(c(7L, size))
    V <- .04 * .2^abs(outer(at, at, "-")) * outer(x, x, "==")
    if (size == 3L) {
      # A negative product of correlations precludes a single factor.
      V[x == 1, x == 1] <- .04 * matrix(c(1, .325, .13, .325, 1, -.12, .13, -.12, 1), 3L)
    }
    fit <- bselmodel.mv(y, V, mods = ~ 0 + x, data = d, measure = "SMD",
      standardize_continuous_predictors = FALSE, effect_direction = "positive",
      prior_mods = prior("normal", list(0, .35)),
      prior_bias = prior_weightfunction(steps = .025, weights = wf_fixed(c(1, weight))),
      chains = 2L, sample = 500L, adapt = 100L, burnin = 0L, seed = 155L,
      parallel = FALSE, silent = TRUE, convergence_checks = NULL)
    info <- selection_sampler_info(fit = fit)
    expect_equal(info$sampling_proposed, 1000L)
    expect_equal(info$sampling_simulated, if (size == 2L) 0L else 1000L)
    expect_equal(info$sampling_ordinary + info$sampling_simulated, info$sampling_proposed)
    expect_equal(info$sampling_ordinary_accepted + info$sampling_simulated_accepted, info$sampling_accepted)
    expect_equal(info$fallback_samplers, 0L)
    if (size > 2L) {
      expect_lt(info$sampling_simulated_accepted, info$sampling_simulated)
      target <- .sibling_moments(d$y[x == 1], V[x == 1, x == 1], weight)
      draws <- as.numeric(as_draws_matrix(fit)[, "mu_x"])
      moments <- cbind(draws, draws^2)
      batches <- rowsum(moments, rep(1:20, each = 50)) / 50
      mcse <- apply(batches, 2, stats::sd) / sqrt(20)
      expect_true(all(abs(colMeans(moments) - target) < 5 * mcse + .0005))
    }
  }
})
