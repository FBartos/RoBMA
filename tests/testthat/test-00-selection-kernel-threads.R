# ============================================================================ #
# test-00-selection-kernel-threads.R
# ============================================================================ #

context("Selection kernel threading")
skip_on_cran()

source(testthat::test_path("helper-selection-kernel.R"))


test_that("threaded selection kernels return identical values at any thread count", {

  .with_kernel_thread_worker({

    expect_true(.has_native_selnorm_kernel())
    expect_true(.has_native_selnorm_loglik_row_sum())
    expect_true(.has_native_selnorm_log_norm_delta())

    inputs <- .kernel_thread_inputs(S = 6000L)
    expect_identical(inputs[["spec"]][["n_bins"]], 4L)
    spec   <- inputs[["spec"]]
    mean   <- inputs[["mean"]]
    sd     <- inputs[["sd"]]
    values <- seq(-.20, .40, length.out = 7L)
    basis  <- matrix(
      seq(.5, 1.5, length.out = inputs[["S"]] * inputs[["K"]]),
      nrow = inputs[["S"]]
    )
    current <- seq(-.05, .25, length.out = inputs[["S"]])

    current_log_norm <- .selnorm_kernel_log_norm_matrix(
      mean           = mean,
      sd             = sd,
      sei            = inputs[["sei"]],
      omega          = inputs[["omega"]],
      selection_spec = spec,
      kernel_mode    = inputs[["kernel_mode"]]
    )

    loglik_matrix <- function() {
      .selnorm_kernel_loglik_matrix(
        yi             = inputs[["yi"]],
        mu_num         = mean,
        sigma_num      = sd,
        sei            = inputs[["sei"]],
        omega          = inputs[["omega"]],
        selection_spec = spec,
        kernel_mode    = inputs[["kernel_mode"]]
      )
    }
    loglik <- .expect_thread_invariant("loglik_matrix", loglik_matrix,
      rows = inputs[["S"]], work_per_row = inputs[["K"]] * inputs[["spec"]][["n_bins"]])
    # The rows ran through for_rows() on a launcher, a worker besides the
    # caller did some, and the values are the serial ones: on the build's
    # launcher and on standard threads.
    RoBMA.options(native_threads = 4L)
    for (standard in c(FALSE, TRUE)) {
      label <- paste("loglik_matrix", if (standard) "on standard threads" else "on the build's launcher")
      run   <- .region_participation(loglik_matrix(), standard = standard)
      .expect_participation(run[["regions"]], "for_rows", rows = inputs[["S"]], label = label)
      expect_true(.identical_bits(run[["value"]], loglik), info = label)
    }
    RoBMA.options(native_threads = 1L)
    .expect_thread_invariant("loglik_row_sum", function() {
      .selnorm_kernel_loglik_row_sum(
        yi             = inputs[["yi"]],
        mu_num         = mean,
        sigma_num      = sd,
        sei            = inputs[["sei"]],
        omega          = inputs[["omega"]],
        selection_spec = spec,
        kernel_mode    = inputs[["kernel_mode"]]
      )
    }, rows = inputs[["S"]], work_per_row = inputs[["K"]] * inputs[["spec"]][["n_bins"]])
    .expect_thread_invariant("log_norm_matrix", function() {
      .selnorm_kernel_log_norm_matrix(
        mean           = mean,
        sd             = sd,
        sei            = inputs[["sei"]],
        omega          = inputs[["omega"]],
        selection_spec = spec,
        kernel_mode    = inputs[["kernel_mode"]]
      )
    }, rows = inputs[["S"]], work_per_row = inputs[["K"]] * inputs[["spec"]][["n_bins"]])
    .expect_thread_invariant("log_norm_delta_grid", function() {
      .selnorm_kernel_log_norm_delta_grid(
        mean             = mean,
        sd               = sd,
        basis            = basis,
        current_log_norm = current_log_norm,
        current          = current,
        values           = values,
        sei              = inputs[["sei"]],
        omega            = inputs[["omega"]],
        selection_spec   = spec,
        kernel_mode      = inputs[["kernel_mode"]]
      )
    }, rows = inputs[["S"]], work_per_row = length(values) * inputs[["K"]] * inputs[["spec"]][["n_bins"]])
    .expect_thread_invariant("cdf_matrix", function() {
      .selnorm_kernel_cdf_matrix(
        q              = inputs[["yi"]],
        mean           = mean,
        sd             = sd,
        sei            = inputs[["sei"]],
        omega          = inputs[["omega"]],
        selection_spec = spec,
        kernel_mode    = inputs[["kernel_mode"]]
      )
    }, rows = inputs[["S"]], work_per_row = inputs[["K"]] * inputs[["spec"]][["n_bins"]])
    .expect_thread_invariant("predictive_summary_matrix", function() {
      .selnorm_kernel_predictive_summary_matrix(
        q              = inputs[["yi"]],
        mean           = mean,
        sd             = sd,
        sei            = inputs[["sei"]],
        omega          = inputs[["omega"]],
        selection_spec = spec,
        kernel_mode    = inputs[["kernel_mode"]]
      )
    }, rows = inputs[["S"]], work_per_row = inputs[["K"]] * inputs[["spec"]][["n_bins"]])
    .expect_thread_invariant("moments_matrix", function() {
      .selnorm_kernel_moments_matrix(
        mean           = mean,
        sd             = sd,
        sei            = inputs[["sei"]],
        omega          = inputs[["omega"]],
        selection_spec = spec,
        kernel_mode    = inputs[["kernel_mode"]]
      )
    }, rows = inputs[["S"]], work_per_row = inputs[["K"]] * inputs[["spec"]][["n_bins"]])
    # The PSIS-weighted summary threads over observations, each reducing its
    # posterior rows in order.
    .expect_thread_invariant("weighted_summary", function() {
      .selnorm_kernel_weighted_summary(
        yi             = inputs[["yi"]],
        mean           = mean,
        sd             = sd,
        sei            = inputs[["sei"]],
        psis_weights   = basis,
        omega          = inputs[["omega"]],
        selection_spec = spec,
        kernel_mode    = inputs[["kernel_mode"]]
      )
    }, rows = inputs[["K"]], work_per_row = inputs[["S"]] * inputs[["spec"]][["n_bins"]])
  })
})


test_that("the weighted summary raises its first failure in observation order", {

  .with_kernel_thread_worker({

    inputs <- .kernel_thread_inputs(S = 6000L)
    reduce <- function(weights, sd = inputs[["sd"]]) {
      .selnorm_kernel_weighted_summary(
        yi             = inputs[["yi"]],
        mean           = inputs[["mean"]],
        sd             = sd,
        sei            = inputs[["sei"]],
        psis_weights   = weights,
        omega          = inputs[["omega"]],
        selection_spec = inputs[["spec"]],
        kernel_mode    = inputs[["kernel_mode"]]
      )
    }
    weights <- matrix(1, inputs[["S"]], inputs[["K"]])
    previous <- RoBMA.get_option("native_threads")
    for (threads in c(1L, 2L)) {
      RoBMA.options(native_threads = threads)
      # The lower observation's failure wins over a later one.
      zero_column <- weights
      zero_column[, 2L] <- 0
      zero_column[3000L, 4L] <- NaN
      expect_error(reduce(zero_column), "positive finite column sums")
      # Within an observation, the first failing row decides.
      first_row <- weights
      first_row[20L, 3L] <- -1
      sd <- inputs[["sd"]]
      sd[3000L, 3L] <- NaN
      expect_error(reduce(first_row, sd), "must be finite and non-negative")
      first_row[20L, 3L] <- 1
      first_row[4000L, 3L] <- -1
      expect_error(reduce(first_row, sd), "predictive moments are not finite")
    }
    RoBMA.options(native_threads = previous)
  })
})


test_that("plot mixture quantiles are identical at any thread count", {

  .with_kernel_thread_worker({

    # More rows than one summation block, so the blocked CDF sum is threaded.
    S        <- 3L * 4096L + 100L
    inputs   <- .kernel_thread_inputs(S = S, K = 3L)
    context  <- .kernel_thread_selection_context(inputs)
    selected <- inputs[["kernel_mode"]] == SELKERNEL_STEP

    .expect_thread_invariant("plot_mixture_quantiles", function() {
      .plot_mixture_quantiles_native(
        mean_samples      = inputs[["mean"]],
        sd_samples        = inputs[["sd"]],
        se                = inputs[["sei"]],
        probs             = c(.025, .5, .975),
        weights           = seq(.5, 1.5, length.out = S),
        selected_rows     = selected,
        selection_context = context,
        caller            = "test"
      )
    }, rows = ceiling(S / 4096), work_per_row = 4096 * inputs[["spec"]][["n_bins"]])
  })
})


test_that("scalar Gaussian event masses are identical at any thread count", {

  .with_kernel_thread_worker({

    # One coordinate per row is the estimate-deletion shape; its work per row
    # is the number of bins, so the gate threads it only for long batches.
    S      <- 20000L
    z_cuts <- stats::qnorm(c(.025, .05), lower.tail = FALSE)
    omega  <- cbind(1, seq(.4, .95, length.out = S), seq(.1, .6, length.out = S))
    mean   <- matrix(seq(-.5, .8, length.out = S), S, 1L)
    var    <- matrix(seq(.02, .3, length.out = S), S, 1L)
    upper  <- matrix(.25, S, 1L)

    .expect_thread_invariant("gaussian_event_mass", function() {
      .Call(
        "RoBMA_selnorm_gaussian_event_mass_batch",
        mean, var, .2, omega, c(z_cuts, -Inf), c(Inf, z_cuts),
        1L, SELKERNEL_STEP, 0L, matrix(-Inf, S, 1L), upper,
        numeric(), 512L, 8L, NULL, NULL, .005, NULL, PACKAGE = "RoBMA"
      )
    }, rows = S, work_per_row = ncol(omega))
  })
})


test_that("threaded zcurve kernels return identical values at any thread count", {

  .with_kernel_thread_worker({

    expect_true(.has_native_zplot_density(selection = TRUE))
    expect_true(.has_native_zplot_threshold())

    inputs     <- .kernel_thread_inputs(S = 6000L)
    expect_identical(inputs[["spec"]][["n_bins"]], 4L)
    selection  <- .kernel_thread_selection_context(inputs)
    z_sequence <- seq(-4, 4, length.out = 41L)

    .expect_thread_invariant("zcurve_normal_density_matrix", function() {
      .zplot_normal_density_matrix(
        z_sequence = z_sequence,
        mean       = inputs[["mean"]],
        sd         = inputs[["sd"]],
        sei        = inputs[["sei"]]
      )
    }, rows = inputs[["S"]], work_per_row = length(z_sequence) * inputs[["K"]])
    .expect_thread_invariant("zcurve_density_matrix (fitted)", function() {
      .zplot_selnorm_density_matrix(
        z_sequence        = z_sequence,
        mean              = inputs[["mean"]],
        sd                = inputs[["sd"]],
        sei               = inputs[["sei"]],
        selection_context = selection,
        extrapolate       = FALSE
      )
    }, rows = inputs[["S"]], work_per_row = length(z_sequence) * inputs[["K"]])
    .expect_thread_invariant("zcurve_density_matrix (extrapolated)", function() {
      .zplot_selnorm_density_matrix(
        z_sequence        = z_sequence,
        mean              = inputs[["mean"]],
        sd                = inputs[["sd"]],
        sei               = inputs[["sei"]],
        selection_context = selection,
        extrapolate       = TRUE
      )
    }, rows = inputs[["S"]], work_per_row = length(z_sequence) * inputs[["K"]])
    .expect_thread_invariant("zcurve_density_matrix (pair)", function() {
      .zplot_selnorm_density_pair(
        z_sequence        = z_sequence,
        mean              = inputs[["mean"]],
        sd                = inputs[["sd"]],
        sei               = inputs[["sei"]],
        selection_context = selection
      )
    }, rows = inputs[["S"]], work_per_row = length(z_sequence) * inputs[["K"]])
    .expect_thread_invariant("zcurve_threshold_summary", function() {
      .zplot_selnorm_threshold_summary(
        z_threshold       = 1.96,
        mean              = inputs[["mean"]],
        sd                = inputs[["sd"]],
        sei               = inputs[["sei"]],
        selection_context = selection,
        extrapolate       = FALSE
      )
    }, rows = inputs[["S"]], work_per_row = inputs[["K"]] * inputs[["spec"]][["n_bins"]])
  })
})


# ---------------------------------------------------------------------------- #
# Work-based row schedule
# ---------------------------------------------------------------------------- #

.row_schedule <- function(rows, work_per_row) {

  return(.Call("RoBMA_selnorm_row_schedule", as.numeric(rows),
               as.numeric(work_per_row), PACKAGE = "RoBMA"))
}


.current_native_thread_budget <- function() {

  current <- .native_threads_configure(1L)
  if (!is.null(current)) {
    .native_threads_configure(current)
  }
  current
}


test_that("native thread scopes restore their process budget", {

  skip_if_not(is.loaded("RoBMA_selnorm_set_native_threads", PACKAGE = "RoBMA"))

  previous_options <- RoBMA.options()
  on.exit(do.call(RoBMA.options, previous_options), add = TRUE)
  RoBMA.options(native_threads = NA_integer_, max_cores = 3L)
  .native_threads_configure(5L)

  serial_object   <- list(fit_control = list(parallel = FALSE))
  parallel_object <- list(fit_control = list(parallel = TRUE))

  expect_identical(
    .with_native_threads(serial_object, .current_native_thread_budget()),
    1L
  )
  expect_identical(.current_native_thread_budget(), 5L)

  expect_error(
    .with_native_threads(serial_object, stop("scope failure", call. = FALSE)),
    "scope failure",
    fixed = TRUE
  )
  expect_identical(.current_native_thread_budget(), 5L)

  expect_identical(
    .with_native_threads(parallel_object, .current_native_thread_budget()),
    3L
  )
  expect_identical(.current_native_thread_budget(), 5L)
})


test_that("object-facing post-fit entry points inherit a parallel fit budget", {

  skip_if_not(is.loaded("RoBMA_selnorm_set_native_threads", PACKAGE = "RoBMA"))

  previous_options <- RoBMA.options()
  on.exit(do.call(RoBMA.options, previous_options), add = TRUE)
  RoBMA.options(native_threads = NA_integer_, max_cores = 3L)
  .native_threads_configure(5L)
  object <- .test_bind_synthetic_fit(
    structure(list(fit_control = list(parallel = TRUE), priors = list()), class = "brma"),
    .synthetic_constant_fit()
  )

  testthat::local_mocked_bindings(
    .check_log_lik_target_available = function(...) invisible(TRUE),
    .log_lik_estimate.brma = function(...) .current_native_thread_budget(),
    .predict_brma_context = function(...) list(),
    .predict_brma_from_context = function(...) .current_native_thread_budget(),
    .check_legacy_level_arg = function(...) invisible(TRUE),
    .normalize_funnel_max_samples = function(x) x,
    .set_dots_funnel = function(dots) list(as_data = TRUE),
    .is_mods = function(...) FALSE,
    .is_scale = function(...) FALSE,
    .funnel_common_heterogeneity = function(...) list(common = TRUE),
    .funnel_data_outcome = function(...) .current_native_thread_budget(),
    .get_posterior_samples = function(...) matrix(1, nrow = 2L, ncol = 1L),
    .thin_sample_rows = function(...) NULL,
    .zplot_requires_selection_marginal = function(...) TRUE,
    .zplot_selection_marginal = function(...) .current_native_thread_budget(),
    .package = "RoBMA"
  )

  expect_identical(.log_lik.brma(object), 3L)
  expect_identical(predict.brma(object), 3L)
  expect_identical(funnel.brma(object, as_data = TRUE), 3L)
  expect_identical(
    .zplot_density_pair(object, 0, max_samples = Inf),
    3L
  )
  expect_identical(.current_native_thread_budget(), 5L)
})


test_that("a fresh RoBMA worker starts with one native thread", {

  skip_on_cran()
  cluster   <- .test_cluster(timeout = 120)
  completed <- FALSE
  on.exit(.stop_test_cluster(cluster, completed), add = TRUE)
  .load_robma_in_worker(cluster)

  initial <- parallel::clusterEvalQ(cluster, {
    configure <- getFromNamespace(".native_threads_configure", "RoBMA")
    previous  <- configure(1L)
    configure(previous)
    previous
  })
  completed <- TRUE
  expect_identical(initial, list(1L))
})


test_that("the row schedule keeps small batches serial and sizes large regions", {

  skip_if_not(is.loaded("RoBMA_selnorm_row_schedule", PACKAGE = "RoBMA"))

  # Every shape below the threshold runs the entry point's own serial loop, so
  # no thread budget can make it slower than one thread.
  small <- list(
    c(rows = 16L, work = 5 * 4),        # 16 rows, 5 observations, 4 bins
    c(rows = 64L, work = 5 * 4),
    c(rows = 16L, work = 200 * 4),
    c(rows = 500L, work = 12 * 4),
    c(rows = 64L, work = 20 * 5 * 4),   # 20 grid points
    c(rows = 16L, work = 20 * 12)       # zcurve grid, no bins
  )
  # The shapes the post-fit batches spend their time in do thread, and one
  # parallel region covers enough rows that the region overhead is amortized.
  large <- list(
    c(rows = 20000L, work = 12 * 4),
    c(rows = 60000L, work = 48 * 4),
    c(rows = 4000L, work = 20 * 48 * 4),
    c(rows = 20000L, work = 350 * 5)
  )

  # OpenMP reads its available thread cap during DLL initialization. Query
  # schedules in a fresh two-thread worker even when this test process is
  # serial; builds without OpenMP schedule the same rows on standard threads.
  schedules <- (function() {
    withr::local_envvar(c(OMP_NUM_THREADS = "2", OMP_THREAD_LIMIT = "2",
      OMP_DYNAMIC = "FALSE", "_R_CHECK_LIMIT_CORES_" = NA))
    cluster   <- .test_cluster(timeout = 120)
    completed <- FALSE
    on.exit(.stop_test_cluster(cluster, completed), add = TRUE)
    .load_robma_in_worker(cluster)
    result <- parallel::clusterCall(cluster, function(small, large) {
      row_schedule <- function(rows, work_per_row) {
        .Call("RoBMA_selnorm_row_schedule", as.numeric(rows),
              as.numeric(work_per_row), PACKAGE = "RoBMA")
      }
      query_shapes <- function(shapes) {
        lapply(shapes, function(shape) row_schedule(shape[["rows"]], shape[["work"]]))
      }
      RoBMA::RoBMA.options(native_threads = 31L)
      small_schedules <- query_shapes(small)
      large_schedules <- query_shapes(large)
      RoBMA::RoBMA.options(native_threads = 8L)
      eight_schedule <- row_schedule(60000L, 48 * 4)
      RoBMA::RoBMA.options(native_threads = 1L)
      one_schedule <- row_schedule(60000L, 48 * 4)
      list(backend = .Call("RoBMA_native_thread_probe", "backend", 0L, 1L,
                           PACKAGE = "RoBMA"),
           small = small_schedules, large = large_schedules,
           eight = eight_schedule, one = one_schedule)
    }, small, large)[[1L]]
    completed <- TRUE
    result
  })()

  expect_true(schedules[["backend"]] %in% c("openmp", "standard"))
  for (i in seq_along(small)) {
    shape <- small[[i]]
    schedule <- schedules[["small"]][[i]]
    expect_identical(schedule[["threads"]], 1L,
      info = paste("rows", shape[["rows"]], "work", shape[["work"]]))
  }
  for (i in seq_along(large)) {
    shape <- large[[i]]
    schedule <- schedules[["large"]][[i]]
    expect_gt(schedule[["threads"]], 1L)
    expect_gte(schedule[["chunk_rows"]], schedule[["threads"]])
    # Either the region carries its full share of work or it covers the batch.
    expect_true(
      schedule[["chunk_rows"]] == shape[["rows"]] ||
        as.numeric(schedule[["chunk_rows"]]) * shape[["work"]] >=
          schedule[["threads"]] * 1e6,
      info = paste("rows", shape[["rows"]], "work", shape[["work"]])
    )
  }

  # A smaller budget is never exceeded, and one thread stays one thread.
  expect_lte(schedules[["eight"]][["threads"]], 8L)
  expect_identical(schedules[["one"]][["threads"]], 1L)
})


test_that("a batch below the work gate is identical at every thread budget", {

  skip_if_not(.has_native_selnorm_kernel())

  # 20 rows and 5 observations are below the work gate, so this batch keeps the
  # serial loop; the values must still be identical at every budget.
  inputs    <- .kernel_thread_inputs(S = 20L, K = 5L)
  selection <- .kernel_thread_selection_context(inputs)

  .expect_thread_invariant("small loglik_row_sum", function() {
    .selnorm_kernel_loglik_row_sum(
      yi             = inputs[["yi"]],
      mu_num         = inputs[["mean"]],
      sigma_num      = inputs[["sd"]],
      sei            = inputs[["sei"]],
      omega          = inputs[["omega"]],
      selection_spec = inputs[["spec"]],
      kernel_mode    = inputs[["kernel_mode"]]
    )
  }, threads = c(1L, 2L, 8L, 31L))

  expect_identical(
    .row_schedule(20L, length(inputs[["sei"]]) * inputs[["spec"]][["n_bins"]])[["threads"]],
    1L
  )
})


test_that("signed zeros, subnormals and missing values are identical at any thread count", {

  .with_kernel_thread_worker({

    inputs <- .kernel_thread_inputs(S = 6000L)
    mean   <- inputs[["mean"]]
    mean[1L, 1L]    <- -0
    mean[3L, 2L]    <- 2^-1070
    # Far above every cutoff: a log upper probability of negative zero.
    mean[5L, 3L]    <- 30
    mean[4000L, 2L] <- NA_real_
    mean[4100L, 1L] <- NaN
    # Grid points far in the tail give subnormal and zero densities.
    z_sequence <- c(seq(-4, 4, length.out = 41L), 37, 38, 38.5, 40)
    density <- .expect_thread_invariant("zcurve_normal_density_matrix (special values)", function() {
      .zplot_normal_density_matrix(
        z_sequence = z_sequence,
        mean       = mean,
        sd         = inputs[["sd"]],
        sei        = inputs[["sei"]]
      )
    }, rows = inputs[["S"]], work_per_row = length(z_sequence) * inputs[["K"]])
    values <- as.double(unlist(density, use.names = FALSE))
    expect_true(anyNA(values))
    expect_true(any(!is.na(values) & values != 0 & abs(values) < .Machine$double.xmin))
    loglik <- .expect_thread_invariant("loglik_matrix (special values)", function() {
      .selnorm_kernel_loglik_matrix(
        yi             = inputs[["yi"]],
        mu_num         = mean,
        sigma_num      = inputs[["sd"]],
        sei            = inputs[["sei"]],
        omega          = inputs[["omega"]],
        selection_spec = inputs[["spec"]],
        kernel_mode    = inputs[["kernel_mode"]]
      )
    }, rows = inputs[["S"]], work_per_row = inputs[["K"]] * inputs[["spec"]][["n_bins"]])
    expect_true(anyNA(loglik))
    # A negative zero among the predictive summaries.
    summary <- .expect_thread_invariant("predictive_summary_matrix (signed zero)", function() {
      .selnorm_kernel_predictive_summary_matrix(
        q              = inputs[["yi"]],
        mean           = mean,
        sd             = inputs[["sd"]],
        sei            = inputs[["sei"]],
        omega          = inputs[["omega"]],
        selection_spec = inputs[["spec"]],
        kernel_mode    = inputs[["kernel_mode"]]
      )
    }, rows = inputs[["S"]], work_per_row = inputs[["K"]] * inputs[["spec"]][["n_bins"]])
    values <- as.double(unlist(summary, use.names = FALSE))
    expect_true(any(!is.na(values) & values == 0 & 1 / values < 0))
  })
})


# ---------------------------------------------------------------------------- #
# Thread regions: backends, floating-point controls and failure paths
# ---------------------------------------------------------------------------- #

# Evaluates 'code' in a fresh worker that loads the RoBMA under test with up to
# four native threads on either backend, so a crash in a failure path takes
# down the worker instead of the test session, and a hang fails the test after
# 'timeout' seconds and kills the worker. 'code' sees the namespace and a
# 'probe()' of the development thread probe. 'envvars' replaces or adds
# variables of the worker's start-up environment.
.with_thread_probe_worker <- function(code, envvars = character(), timeout = 120) {

  settings <- c(OMP_NUM_THREADS = "4", OMP_THREAD_LIMIT = "4", OMP_DYNAMIC = "FALSE",
    "_R_CHECK_LIMIT_CORES_" = NA, R_LIBS = paste(.libPaths(), collapse = .Platform$path.sep))
  settings[names(envvars)] <- envvars
  withr::local_envvar(settings)
  cluster   <- .test_cluster(timeout)
  completed <- FALSE
  on.exit(.stop_test_cluster(cluster, completed), add = TRUE)
  .load_robma_in_worker(cluster)
  result <- parallel::clusterCall(cluster, function(code) {
    env <- new.env(parent = asNamespace("RoBMA"))
    env$probe <- function(action, rows = 0L, threads = 0L) {
      .Call("RoBMA_native_thread_probe", action, as.integer(rows), as.integer(threads),
            PACKAGE = "RoBMA")
    }
    eval(code, envir = env)
  }, substitute(code))[[1L]]
  completed <- TRUE
  result
}


test_that("a native region runs its requested team with a worker other than the caller", {

  skip_on_cran()
  runs <- .with_thread_probe_worker(list(
    backend  = probe("backend", 0L, 1L),
    region   = lapply(2:4, function(threads) probe("region", 64L, threads)),
    standard = lapply(2:4, function(threads) probe("region_standard", 64L, threads)),
    one      = probe("region", 64L, 1L),
    row      = probe("region", 1L, 4L)
  ))

  expect_true(runs$backend %in% c("openmp", "standard"))
  for (i in 1:3) {
    threads <- i + 1L
    for (run in list(runs$region[[i]], runs$standard[[i]])) {
      label <- paste(run$backend, threads, "threads")
      expect_identical(run$team, threads, info = label)
      expect_identical(run$completed, 64L, info = label)
      expect_false(run$timed_out, info = label)
      expect_true(all(run$worker %in% (seq_len(threads) - 1L)), info = label)
      expect_true(any(run$worker > 0L), info = label)
    }
    expect_identical(runs$region[[i]]$backend, runs$backend)
  }
  # One thread or one row: the caller alone.
  expect_identical(runs$one$team, 1L)
  expect_true(all(runs$one$worker == 0L))
  expect_identical(runs$row$team, 1L)
})


test_that("region workers evaluate under the caller's floating-point controls", {

  skip_on_cran()
  state <- .with_thread_probe_worker(list(
    plain   = probe("float_controls", 0L, 2L),
    changed = probe("float_controls_perturbed", 0L, 2L),
    after   = probe("float_controls", 0L, 2L)$main
  ))

  for (name in c("plain", "changed")) {
    run    <- state[[name]]
    caller <- c(run$main, run$main_effects)
    for (region in list(run$region, run$region_standard)) {
      expect_identical(region$team, 2L)
      expect_true(any(region$worker > 0L))
      for (row in seq_len(nrow(region$controls))) {
        expect_identical(region$controls[row, ], caller,
          info = paste(name, region$backend, "row", row, "worker", region$worker[[row]]))
      }
    }
  }
  # The changed controls reached the caller, and the probe restored them.
  expect_false(identical(state$changed$main, state$plain$main))
  expect_identical(state$after, state$plain$main)
})


test_that("region workers enter the caller's x87 controls clean and leave with their own", {

  skip_on_cran()
  # Entry: each worker joins with a masked invalid-operation flag while the
  # caller unmasks that exception. Restore: each worker's own control word
  # unmasks it while its rows raise the flag under the caller's masks. A
  # worker that carried the flag over a control word unmasking it would crash
  # the probe's process at its next x87 instruction.
  runs <- .with_thread_probe_worker(list(
    entry            = probe("x87_entry", 16L, 4L),
    restore          = probe("x87_restore", 16L, 4L),
    entry_standard   = probe("x87_entry_standard", 16L, 4L),
    restore_standard = probe("x87_restore_standard", 16L, 4L)
  ))
  skip_if(is.null(runs$entry), "no x87 unit on this architecture")

  for (name in names(runs)) {
    run    <- runs[[name]]
    entry  <- startsWith(name, "entry")
    # Rows: before and after the region; columns: x87 control and status
    # words, MXCSR. The caller's thread is left exactly as it was.
    caller <- run$caller
    expect_identical(caller[2L, ], caller[1L, ], info = name)
    control <- as.integer(caller[1L, 1L])
    expect_identical(bitwAnd(control, 1L) == 0L, entry, info = name)
    expect_identical(run$team, 4L, info = name)
    # Columns: worker; control and status in its scratch; its own control and
    # status as it joined; and as it left.
    workers <- run$workers[-1L, , drop = FALSE]
    expect_identical(bitwAnd(workers[, 5L], 1L) == 1L, rep(entry, 3L), info = name)
    expect_identical(bitwAnd(workers[, 4L], 1L) == 0L, rep(!entry, 3L), info = name)
    # Workers run under the caller's control word, entered with no flag set.
    expect_true(all(workers[, 2L] == control), info = name)
    expect_true(all(bitwAnd(workers[, 3L], 0x3f) == 0L), info = name)
    expect_true(all(run$rows[, 2L] == control), info = name)
    # Each left with its own control word and flags back as a unit.
    expect_identical(workers[, 6L], workers[, 4L], info = name)
    expect_identical(bitwAnd(workers[, 7L], 0x3f), bitwAnd(workers[, 5L], 0x3f), info = name)
  }
})


test_that("a worker leaving an unmasked x87 exception pending gets its own environment back", {

  skip_on_cran()
  # The caller unmasks invalid operations, and each worker besides it raises
  # one in its first row and leaves it pending (nothing waits on it), then
  # returns or throws. Loading the worker's own environment as it leaves must
  # not deliver the exception: that would crash the process, so each case
  # runs in a process of its own.
  actions <- c("x87_pending", "x87_pending_throw", "x87_pending_standard",
    "x87_pending_throw_standard")
  for (action in actions) {
    run <- eval(bquote(.with_thread_probe_worker(probe(.(action), 16L, 4L))))
    skip_if(is.null(run), "no x87 unit on this architecture")

    throws <- grepl("throw", action, fixed = TRUE)
    expect_identical(run$error, if (throws) "native probe x87 pending row failure" else NA_character_,
      info = action)
    expect_identical(run$team, 4L, info = action)
    # Rows: before and after the region; columns: x87 control and status
    # words, MXCSR. The caller's thread is left exactly as it was.
    caller  <- run$caller
    expect_identical(caller[2L, ], caller[1L, ], info = action)
    control <- as.integer(caller[1L, 1L])
    expect_identical(bitwAnd(control, 1L), 0L, info = action)
    # Rows that ran (worker, control, status), all under the caller's control
    # word: the caller's with no exception, the other workers' with the
    # invalid operation pending (flag and error summary set).
    rows  <- run$rows[run$rows[, 1L] >= 0L, , drop = FALSE]
    other <- rows[, 1L] > 0L
    expect_true(all(rows[, 2L] == control), info = action)
    expect_true(any(other), info = action)
    expect_true(all(bitwAnd(rows[other, 3L], 0x81L) == 0x81L), info = action)
    expect_true(all(bitwAnd(rows[!other, 3L], 0xffL) == 0L), info = action)
    # Each worker besides the caller left with its own control word and its
    # whole status word back: no flag, nothing pending, an empty stack.
    workers <- run$workers[-1L, , drop = FALSE]
    expect_identical(workers[, 6L], workers[, 4L], info = action)
    expect_identical(workers[, 7L], workers[, 5L], info = action)
    expect_true(all(bitwAnd(workers[, 5L], 0xffL) == 0L), info = action)
  }
})


test_that("failed regions raise on the caller, clean up and keep the thread budget", {

  skip_on_cran()
  outcome <- .with_thread_probe_worker({
    RoBMA.options(max_cores = 4L, native_threads = NA_integer_)
    parallel_fit <- list(fit_control = list(parallel = TRUE))
    alive <- function() .Call("RoBMA_native_unwind_probe", "counts", NULL, 1L, PACKAGE = "RoBMA")[[1L]]
    run <- function(action) {
      error <- tryCatch({
        .with_native_threads(parallel_fit, probe(action, 64L, 0L))
        "no error"
      }, error = conditionMessage)
      list(error = error, trace = probe("failure_trace", 0L, 1L), alive = alive(),
           budget = probe("budget", 0L, 1L),
           next_team = .with_native_threads(parallel_fit, probe("region", 64L, 0L))$team)
    }
    list(
      scratch = run("scratch_failure"),
      row     = run("row_failure"),
      launch  = run("launch_failure"),
      nested  = .with_native_threads(parallel_fit, probe("nested", 16L, 0L)),
      budget  = probe("budget", 0L, 1L)
    )
  })

  expect_identical(outcome$scratch$error, "native probe scratch failure")
  expect_identical(outcome$row$error, "native probe row failure")
  expect_match(outcome$launch$error, paste0("A native worker thread could not be started ",
    "(injected launch failure"), fixed = TRUE)
  expect_match(outcome$launch$error, "Reduce 'native_threads' in RoBMA.options().", fixed = TRUE)
  for (name in c("scratch", "row", "launch")) {
    expect_identical(outcome[[name]]$alive, 0L, info = name)
    expect_identical(outcome[[name]]$budget, 1L, info = name)
    expect_identical(outcome[[name]]$next_team, 4L, info = name)
    # Every worker besides the caller that started had joined before the
    # failure was raised and left (each leaves 200 ms late) before the caller
    # reported it: no thread of the region was still running. The launch
    # failure's last worker (id 3) never started.
    trace   <- outcome[[name]]$trace
    started <- if (name == "launch") 1:2 else 1:3
    joined  <- trace$joined[started + 1L]
    left    <- trace$left[started + 1L]
    expect_true(all(joined > 0L), info = name)
    expect_true(all(left > joined), info = name)
    expect_true(all(left < trace$reported), info = name)
    expect_identical(trace$joined[-(c(0L, started) + 1L)], integer(64L - length(started) - 1L),
      info = name)
  }
  # A member's own request runs inline: one thread, no foreign worker, the
  # R boundary sees a worker.
  nested <- outcome$nested
  expect_identical(nested$team, 4L)
  expect_true(any(nested$worker > 0L))
  expect_true(all(nested$nested[, 1L] == 1L))
  expect_true(all(nested$nested[, 2L] == 1L))
  expect_true(all(nested$nested[, 3L] == 1L))
  expect_true(all(nested$nested[, 4L] == 0L))
  expect_identical(outcome$budget, 1L)
})


test_that("a forked child runs its regions serially", {

  skip_on_cran()
  skip_on_os("windows")
  outcome <- .with_thread_probe_worker({
    RoBMA.options(native_threads = 4L)
    parent <- probe("region", 64L, 0L)$team
    job <- parallel::mcparallel(list(
      budget   = probe("budget", 0L, 1L),
      team     = probe("region", 64L, 4L)$team,
      standard = probe("region_standard", 64L, 4L)$team
    ))
    # At most a minute for the child; one that has not answered by then is
    # killed and reported instead of blocking the test.
    child <- parallel::mccollect(job, wait = FALSE, timeout = 60)
    if (is.null(child)) {
      tools::pskill(job$pid, tools::SIGKILL)
      parallel::mccollect(job, wait = FALSE, timeout = 5)
      child <- list("the forked child did not answer within 60 seconds")
    }
    list(parent = parent, child = child[[1L]], after = probe("region", 64L, 0L)$team)
  })

  expect_identical(outcome$parent, 4L)
  expect_identical(outcome$child, list(budget = 1L, team = 1L, standard = 1L))
  expect_identical(outcome$after, 4L)
})


test_that("administrator limits cap standard threads and OpenMP keeps its runtime limit", {

  skip_on_cran()
  caps <- .with_thread_probe_worker({
    RoBMA.options(native_threads = 4L)
    cap <- function(check = NA, limit = "4") {
      if (is.na(check)) Sys.unsetenv("_R_CHECK_LIMIT_CORES_") else Sys.setenv("_R_CHECK_LIMIT_CORES_" = check)
      Sys.setenv(OMP_THREAD_LIMIT = limit)
      c(budget   = probe("budget", 0L, 1L),
        team     = probe("region", 64L, 0L)$team,
        schedule = .Call("RoBMA_selnorm_row_schedule", 60000, 48 * 4, PACKAGE = "RoBMA")[["threads"]])
    }
    list(backend = probe("backend", 0L, 1L), unset = cap(), true = cap("TRUE"),
      warn = cap("warn"), false = cap("false"), upper_false = cap("FALSE"), empty = cap(""),
      limit = cap(NA, "3"), both = cap("TRUE", "1"), invalid = cap(NA, "three"),
      zero = cap(NA, "0"))
  })

  # Standard threads read both ceilings when a call resolves its budget.
  expected <- c(unset = 4L, true = 2L, warn = 2L, false = 4L, upper_false = 4L, empty = 4L,
    limit = 3L, both = 1L, invalid = 4L, zero = 4L)
  # With OpenMP the runtime's own limits, read when it started (four here), are
  # the only clamps: the environment changed afterwards changes nothing.
  if (identical(caps$backend, "openmp")) expected[] <- 4L
  for (name in names(expected)) {
    expect_identical(unname(caps[[name]]), rep(expected[[name]], 3L), info = name)
  }
})


test_that("a thread limit below the default team caps the budget on both backends", {

  skip_on_cran()
  # libgomp's omp_get_max_threads() (two here) ignores OMP_THREAD_LIMIT, while
  # the runtime supplies teams of at most the limit (one): the budget takes the
  # smaller of the two. Standard threads read the limit as a ceiling. An
  # explicit budget and a stored zero (the OpenMP default) alike.
  limited <- .with_thread_probe_worker(envvars = c(OMP_NUM_THREADS = "2", OMP_THREAD_LIMIT = "1"), {
    resolve <- function() {
      c(budget   = probe("budget", 0L, 1L),
        team     = probe("region", 64L, 0L)$team,
        schedule = .Call("RoBMA_selnorm_row_schedule", 60000, 48 * 4, PACKAGE = "RoBMA")[["threads"]])
    }
    RoBMA.options(native_threads = 4L)
    explicit <- resolve()
    .native_threads_configure(0)
    list(backend = probe("backend", 0L, 1L), explicit = explicit, zero = resolve())
  })

  for (name in c("explicit", "zero")) {
    expect_identical(unname(limited[[name]]), rep(1L, 3L), info = paste(limited$backend, name))
  }
})
