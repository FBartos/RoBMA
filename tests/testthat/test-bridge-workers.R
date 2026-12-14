# This function travels to a fresh R process. Resolve the budget on the
# worker and score a real batch without changing any RoBMA setting there.
.worker_replay <- function(batch, draws) {
  env <- environment(batch)
  threads <- get(".selection_threads", envir = env)
  options <- getExportedValue("RoBMA", "RoBMA.options")
  settings <- options()[c("native_threads", "max_cores")]
  value <- batch(draws)
  list(pid = Sys.getpid(), threads = threads(env$a), scores = value,
       unchanged = identical(settings, options()[names(settings)]))
}
environment(.worker_replay) <- baseenv()

test_that("a socket replay never multiplies a fitted selection thread budget", {
  previous <- RoBMA.options()[c("native_threads", "max_cores")]
  on.exit(do.call(RoBMA.options, previous), add = TRUE)
  RoBMA.options(native_threads = 1L, max_cores = 1L)
  d <- data.frame(y = c(.52, -.04), id = 1:2)
  f <- bselmodel.mv(yi = y, V = matrix(c(.04, .01, .01, .04), 2L), random = ~1 | id,
    data = d, measure = "SMD", effect_direction = "positive",
    prior_effect = prior("normal", list(0, .35)), prior_heterogeneity = prior("point", list(.12)),
    prior_bias = prior_weightfunction("one-sided", .025, wf_fixed(c(1, .15))),
    parallel = TRUE, cores = 1L, chains = 1L, sample = 100L, adapt = 500L,
    burnin = 100L, seed = 421L, silent = TRUE, convergence_checks = NULL)
  a <- .analysis(f)
  plan <- .bias_bridge_spec(a)
  callback <- function(workers = 1L) attr(.bridge_likelihood(a, plan, workers), "bt_batch")
  draws <- a$draws[1:48, c("mu_intercept", "tau"), drop = FALSE]
  single <- callback()
  expected <- single(draws)
  expect_length(expected, nrow(draws))

  # Capture both explicit and inherited limits without executing a parallel
  # batch in the controller. A plain post-fit evaluation remains dynamic.
  RoBMA.options(native_threads = NA_integer_, max_cores = 3L)
  inherited <- callback()
  RoBMA.options(native_threads = 2L)
  explicit <- callback()
  pool <- callback(2L)
  RoBMA.options(native_threads = 1L, max_cores = 1L)
  expect_identical(.selection_threads(a), 1L)
  expect_identical(.selection_threads(environment(inherited)$a), 3L)
  expect_identical(.selection_threads(environment(explicit)$a), 2L)
  expect_identical(.selection_threads(environment(pool)$a), 1L)
  expect_false(any(c("fit", "draws", "events", "results") %in% names(environment(pool)$a)))

  worker <- parallel::makePSOCKcluster(1L)
  on.exit(parallel::stopCluster(worker), add = TRUE)
  invisible(parallel::clusterCall(worker, .libPaths, .libPaths()))
  for (batch in list(single, inherited, explicit, pool)) {
    replay <- parallel::clusterCall(worker, .worker_replay, batch, draws)[[1L]]
    expect_false(identical(replay$pid, Sys.getpid()))
    expect_identical(replay$threads, 1L)
    expect_true(replay$unchanged)
    expect_equal(replay$scores, expected, tolerance = 1e-10)
  }
})
