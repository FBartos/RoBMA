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
  previous <- RoBMA.get_option("selection.cache_max_bytes")
  on.exit(RoBMA.options(selection.cache_max_bytes = previous), add = TRUE)
  V <- .04 * .6^abs(outer(1:5, 1:5, "-"))
  y <- c(.25, .48, .46, .06, -.15)
  fit <- function(bytes) {
    RoBMA.options(selection.cache_max_bytes = bytes)
    bselmodel.mv(y, V, measure = "SMD", effect_direction = "positive",
      prior_effect = prior("normal", list(0, .35)),
      prior_bias = prior_weightfunction(steps = .025, weights = wf_fixed(c(1, .5))),
      chains = 1L, sample = 80L, adapt = 20L, burnin = 20L, seed = 155L,
      parallel = FALSE, silent = TRUE, convergence_checks = NULL)
  }
  cached <- fit(65536)
  groups <- .analysis(cached)$model$sampler_plan_spec$groups
  expect_true(any(vapply(groups, function(g) isTRUE(g$exchange), TRUE)))
  expect_identical(as_draws_matrix(cached), as_draws_matrix(fit(0)))
  expect_identical(as_draws_matrix(update(cached, sample_extend = 20L)),
                   as_draws_matrix(update(remove_selection_cache(cached), sample_extend = 20L)))
})
