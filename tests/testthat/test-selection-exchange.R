test_that("only dense product-selection blocks request an exchange correction", {
  eligible <- function(V, sampling = FALSE, best = FALSE, K = diag(nrow(V)),
                       partition = list(seq_len(nrow(V)))) {
    n <- nrow(V)
    .dense_selection_exchange(list(
      selection = list(known = V, partition = partition, sampling = sampling,
                       integrated = 1L, kernels = list(K), best = best),
      bias = list(kind = "selection"), weights = rep(1, n), se = sqrt(diag(V))))
  }
  V <- .04 * .6^abs(outer(1:6, 1:6, "-"))
  expect_true(eligible(V))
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
  fit <- function(bytes) {
    RoBMA.options(selection.cache_max_bytes = bytes)
    bselmodel.mv(y, V, measure = "SMD", effect_direction = "positive",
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
  stripped <- remove_selection_cache(cached)
  expect_null(.analysis(stripped)$fit$execution$module_state)
  extended <- update(cached, sample_extend = 20L)
  expect_identical(as_draws_matrix(extended),
                   as_draws_matrix(update(stripped, sample_extend = 20L)))

  # Earlier exchange runs saved the totals only. Preserve them without
  # assigning them to either correction, even after a newer extension.
  analysis <- .analysis(extended)
  expected <- .sampler_details(analysis)$details
  expect_equal(expected$run, 1:2)
  expect_equal(expected$simulated, expected$proposed)
  runs <- analysis$fit$execution$reports
  worker <- runs[[1L]]$workers[[1L]]
  worker[[1L]][[1L]] <- worker[[1L]][[1L]][1:11]
  runs[[1L]]$workers[[1L]] <- worker
  legacy <- list(sampler_plan = analysis$sampler_plan, fit = list(execution = list(reports = runs)))
  actual <- .sampler_details(legacy)$details
  expect_identical(actual$proposed, expected$proposed)
  expect_identical(actual$accepted, expected$accepted)
  for (field in c("ordinary", "ordinary_accepted", "simulated", "simulated_accepted")) {
    expect_true(is.na(actual[[field]][1L]))
    expect_equal(actual[[field]][2L], expected[[field]][2L])
  }
})

test_that("a mixed dense fit uses the correction for the block that changes", {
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
      prior_bias = prior_weightfunction(steps = .025, weights = wf_fixed(c(1, .65))),
      chains = 1L, sample = 40L, adapt = 20L, burnin = 0L, seed = 155L,
      parallel = FALSE, silent = TRUE, convergence_checks = NULL)
    info <- selection_sampler_info(fit = fit)
    expect_equal(info$sampling_proposed, 40L)
    expect_equal(info$sampling_simulated, if (size == 2L) 0L else 40L)
    expect_equal(info$sampling_ordinary + info$sampling_simulated, info$sampling_proposed)
    expect_equal(info$sampling_ordinary_accepted + info$sampling_simulated_accepted, info$sampling_accepted)
    expect_equal(info$fallback_samplers, 0L)
  }
})
