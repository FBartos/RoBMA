test_that("only dense product-selection blocks request an exchange correction", {
  eligible <- function(V, weights = rep(1, nrow(V)), sampling = FALSE, best = FALSE, K = diag(nrow(V)),
                       partition = list(seq_len(nrow(V)))) {
    .dense_selection_exchange(list(
      selection = list(known = V, partition = partition, sampling = sampling,
                       integrated = 1L, kernels = list(K), best = best),
      bias = list(kind = "selection"), weights = weights, se = sqrt(diag(V))))
  }
  V <- .04 * .6^abs(outer(1:6, 1:6, "-"))
  expect_true(eligible(V))
  expect_false(eligible(V, weights = c(2, rep(1, 5))))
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
