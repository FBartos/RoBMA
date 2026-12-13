context("Maintainer scenario helpers")

source(testthat::test_path("..", "scenarios", "helper-scenarios.R"))

.scenario_test_environment_names <- c(
  "ROBMA_SCENARIO_REGENERATE",
  "ROBMA_SCENARIO_REFIT",
  "ROBMA_SCENARIO_UPDATE",
  "ROBMA_SCENARIO_UPDATE_TIMINGS",
  "ROBMA_SCENARIO_RUNNER"
)
.scenario_test_old_environment <- Sys.getenv(
  .scenario_test_environment_names,
  unset = NA_character_
)
teardown({
  for (i in seq_along(.scenario_test_environment_names)) {
    name  <- .scenario_test_environment_names[[i]]
    value <- .scenario_test_old_environment[[i]]
    if (is.na(value)) {
      Sys.unsetenv(name)
    } else {
      do.call(Sys.setenv, stats::setNames(list(value), name))
    }
  }
})
Sys.setenv(
  ROBMA_SCENARIO_REGENERATE     = "FALSE",
  ROBMA_SCENARIO_REFIT          = "FALSE",
  ROBMA_SCENARIO_UPDATE         = "FALSE",
  ROBMA_SCENARIO_UPDATE_TIMINGS = "FALSE",
  ROBMA_SCENARIO_RUNNER         = "TRUE"
)


.scenario_test_root <- function() {

  root <- tempfile("robma-scenario-test-")
  dir.create(root, recursive = TRUE)
  return(root)
}


test_that("plural scenario runner retains the established interface", {

  expect_identical(test_scenarios, test_scenario)
  expect_identical(formals(test_scenarios), formals(test_scenario))
})


test_that("scenario timing plots retain individually named function calls", {

  timings <- data.frame(
    type = c(
      "fit", "fit_model", "fit_model", "fit_model", "fit_model",
      "fit_loo", "fit_marglik", "time", "time", "text", "plot"
    ),
    name = c(
      "fit_brma", "fit_brma", "fit_brma.mv_reg",
      "fit_bselmodel.mv_marg", "fit_bselmodel_cond", "fit_simple",
      "fit_simple", "residuals", "fit_reg3_diagnostics_robma", "summary-fit_brma",
      "marginal_diagnostics"
    )
  )
  expect_identical(
    .scenario_timing_functions(timings),
    c(
      NA_character_, "brma", "brma.mv", "bselmodel.mv", "bselmodel",
      "add_loo", "add_marglik", "residuals", NA_character_,
      "summary", "plot_marginal_diagnostics"
    )
  )
  timings[["function"]] <- .scenario_timing_functions(timings)
  expect_identical(
    .scenario_timing_likelihoods(timings),
    c(
      NA_character_, NA_character_, NA_character_, "marg", "cond",
      NA_character_, NA_character_, NA_character_, NA_character_,
      NA_character_, NA_character_
    )
  )
  expect_identical(
    .scenario_timing_likelihoods(data.frame(
      name = c("fit_RoBMA_cond", "fit_RoBMA_mv_marg", "fit_bselmodel_marg_cond"),
      `function` = c("RoBMA", "RoBMA.mv", "bselmodel"),
      check.names = FALSE
    )),
    c("cond", "marg", NA_character_)
  )
  expect_identical(
    .scenario_timing_unit("s"),
    list(divisor = 1, label = "seconds")
  )
  expect_identical(
    .scenario_timing_unit("m"),
    list(divisor = 60, label = "minutes")
  )
  expect_identical(
    .scenario_timing_unit("h"),
    list(divisor = 3600, label = "hours")
  )
  expect_error(.scenario_timing_unit("minutes"), "must be 's', 'm', or 'h'")
  expect_identical(
    .scenario_timing_groups(data.frame(
      `function` = c("bselmodel", "bselmodel.mv", "brma"),
      likelihood = c("cond", "marg", NA_character_),
      check.names = FALSE
    )),
    c("bselmodel (cond)", "bselmodel.mv (marg)", "brma")
  )
})


test_that("plot_scenario_times filters committed baselines", {

  root <- .scenario_test_root()
  on.exit(unlink(root, recursive = TRUE), add = TRUE)
  dir.create(file.path(root, "timings"))
  provenance <- .scenario_timing_provenance()
  timing_rows <- function(type, name, elapsed) {

    data.frame(
      type      = type,
      name      = name,
      elapsed   = elapsed,
      memory_gb = 1,
      r_version = provenance[["r_version"]],
      platform  = provenance[["platform"]],
      stringsAsFactors = FALSE
    )
  }
  alpha <- timing_rows(
    c(
      "fit", "fit_model", "fit_model", "fit_model", "fit_model", "time",
      "time"
    ),
    c(
      "fit_brma", "fit_brma", "fit_brma.mv_reg",
      "fit_bselmodel_cond", "fit_bselmodel_marg", "residuals",
      "fit_reg3_diagnostics_robma"
    ),
    c(5, 2, 4, 8, 10, 1, 3)
  )
  beta <- timing_rows(
    c("fit_model", "time"),
    c("fit_brma", "residual"),
    c(6, 2)
  )
  candidate <- timing_rows("fit_model", "fit_brma", 100)
  .scenario_write_timings(alpha, file.path(root, "timings", "alpha.tsv"))
  .scenario_write_timings(beta, file.path(root, "timings", "beta.tsv"))
  .scenario_write_timings(
    candidate,
    file.path(root, "timings", "beta.new.tsv")
  )

  plot_path <- tempfile(fileext = ".pdf")
  on.exit(unlink(plot_path), add = TRUE)
  grDevices::pdf(plot_path)
  on.exit(grDevices::dev.off(), add = TRUE)

  alpha_plot <- plot_scenario_times(
    scenario  = "alpha",
    functions = c("brma", "residual"),
    root      = root
  )
  expect_equal(
    alpha_plot[c("scenario", "type", "name", "function", "elapsed")],
    data.frame(
      scenario = c("alpha", "alpha"),
      type      = c("fit_model", "time"),
      name      = c("fit_brma", "residuals"),
      `function` = c("brma", "residuals"),
      elapsed   = c(2, 1),
      check.names = FALSE,
      stringsAsFactors = FALSE
    )
  )

  all_plot <- plot_scenario_times(functions = "brma", unit = "m", root = root)
  expect_equal(all_plot[["elapsed"]], c(2, 6))
  expect_setequal(all_plot[["scenario"]], c("alpha", "beta"))

  original_mar <- graphics::par("mar")
  selection_plot <- plot_scenario_times(
    functions = "bselmodel",
    root      = root
  )
  expect_equal(graphics::par("mar"), original_mar)
  expect_identical(
    selection_plot[["likelihood"]],
    c("cond", "marg")
  )
  expect_equal(selection_plot[["elapsed"]], c(8, 10))

  marginal_plot <- plot_scenario_times(
    functions  = "bselmodel",
    likelihood = "marg",
    root       = root
  )
  expect_identical(marginal_plot[["likelihood"]], "marg")
  expect_equal(marginal_plot[["elapsed"]], 10)
  expect_error(
    plot_scenario_times(scenario = "missing", root = root),
    "baseline is unavailable"
  )
})


test_that("nested helper sourcing reuses the runner state", {

  helper_env <- environment(scenario_start)
  nested_env <- new.env(parent = helper_env)
  source(
    normalizePath(
      testthat::test_path("..", "scenarios", "helper-scenarios.R"),
      winslash = "/",
      mustWork = TRUE
    ),
    local = nested_env
  )

  expect_false(exists(
    ".scenario_state", envir = nested_env, inherits = FALSE
  ))
  expect_identical(
    get(".scenario_state", envir = nested_env, inherits = TRUE),
    .scenario_state
  )
})


test_that("scenario_fit invalidates changed calls and supports regeneration", {

  skip_if_not_certification("These maintainer scenario-tooling checks belong to the tooling case.")
  root <- .scenario_test_root()
  on.exit(unlink(root, recursive = TRUE), add = TRUE)
  counter <- 0L

  scenario_start("unit", root = root, create_missing = TRUE)
  first <- scenario_fit("model.one", {
    counter <- counter + 1L
    list(value = counter)
  })
  second <- scenario_fit("model.one", {
    counter <- counter + 1L
    list(value = counter)
  })

  expect_identical(counter, 1L)
  expect_identical(first, second)
  expect_true(file.exists(file.path(root, "cache", "unit", "model.one.rds")))
  expect_true(file.exists(file.path(
    root, "cache", "unit", "model.one.call.txt"
  )))

  third <- expect_message(
    scenario_fit("model.one", {
      counter <- counter + 1L
      list(value = counter, changed = TRUE)
    }),
    "Fit call changed.*refitting"
  )
  fourth <- scenario_fit("model.one", {
    counter <- counter + 1L
    list(value = counter, changed = TRUE)
  })

  expect_identical(counter, 2L)
  expect_true(third[["changed"]])
  expect_identical(third, fourth)

  scenario_start(
    "unit",
    root           = root,
    regenerate     = TRUE,
    create_missing = TRUE
  )
  fifth <- scenario_fit("model.one", {
    counter <- counter + 1L
    list(value = counter, changed = TRUE)
  })

  expect_identical(counter, 3L)
  expect_identical(fifth[["value"]], 3L)
  expect_identical(readRDS(file.path(
    root, "cache", "unit", "model.one.rds"
  )), fifth)
})


test_that("scenario defaults distinguish direct and managed interactive runs", {

  skip_if_not_certification("These maintainer scenario-tooling checks belong to the tooling case.")
  root <- .scenario_test_root()
  on.exit(unlink(root, recursive = TRUE), add = TRUE)
  helper_env      <- environment(scenario_start)
  old_interactive <- get(
    ".scenario_is_interactive",
    envir    = helper_env,
    inherits = FALSE
  )
  old_snapshot_context <- get(
    ".scenario_snapshot_context",
    envir    = helper_env,
    inherits = FALSE
  )
  on.exit(assign(
    ".scenario_is_interactive",
    old_interactive,
    envir = helper_env
  ), add = TRUE)
  on.exit(assign(
    ".scenario_snapshot_context",
    old_snapshot_context,
    envir = helper_env
  ), add = TRUE)
  assign(".scenario_is_interactive", function() TRUE, envir = helper_env)
  assign(".scenario_snapshot_context", function() NULL, envir = helper_env)

  environment_names <- c(
    "ROBMA_SCENARIO_REGENERATE",
    "ROBMA_SCENARIO_REFIT",
    "ROBMA_SCENARIO_UPDATE",
    "ROBMA_SCENARIO_UPDATE_TIMINGS",
    "ROBMA_SCENARIO_RUNNER"
  )
  old_environment <- Sys.getenv(environment_names, unset = NA_character_)
  on.exit({
    for (i in seq_along(environment_names)) {
      name <- environment_names[[i]]
      if (is.na(old_environment[[i]])) {
        Sys.unsetenv(name)
      } else {
        do.call(Sys.setenv, stats::setNames(list(old_environment[[i]]), name))
      }
    }
  }, add = TRUE)
  Sys.unsetenv(environment_names)

  scenario_start(
    "unit",
    root        = root,
    update      = TRUE,
    show_output = FALSE
  )
  scenario_text("result", "old")
  .with_temp_plot_device({
    scenario_plot("direct-plot", graphics::plot(1:3, 1:3))
  })
  direct_timings <- .scenario_current_timings()
  expect_setequal(direct_timings[["type"]], c("text", "plot"))
  expect_true(all(is.finite(direct_timings[["memory_gb"]])))

  direct <- scenario_start("unit", root = root)
  expect_false(direct[["refit"]])
  expect_true(direct[["show_output"]])
  expect_false(direct[["update"]])
  expect_false(direct[["update_timings"]])
  expect_true(direct[["create_missing"]])
  expect_output(
    scenario_text("new-result", "new baseline"),
    '[1] "new baseline"',
    fixed = TRUE
  )
  expect_true(file.exists(file.path(
    root, "results", "unit", "new-result.txt"
  )))
  direct_output <- capture.output({
    expect_failure(scenario_text("result", "new"), "candidate is cached")
  })
  expect_match(paste(direct_output, collapse = "\n"), '[1] "new"',
               fixed = TRUE)
  path <- file.path(root, "results", "unit", "result.txt")
  expect_equal(readLines(path, warn = FALSE), '[1] "old"')
  expect_true(file.exists(.scenario_candidate_path(path)))
  .with_temp_plot_device({
    expect_failure(
      scenario_plot("direct-plot", graphics::plot(1:4, 1:4)),
      "Scenario plot.*changed"
    )
  })
  plot_path <- file.path(root, "_snaps", "unit", "direct-plot.svg")
  expect_true(file.exists(plot_path))
  expect_true(file.exists(.scenario_candidate_path(plot_path)))

  Sys.setenv(ROBMA_SCENARIO_RUNNER = "TRUE")
  managed <- scenario_start("unit", root = root)
  expect_false(managed[["refit"]])
  expect_false(managed[["show_output"]])
  expect_false(managed[["update"]])
  expect_false(managed[["update_timings"]])
  expect_false(managed[["create_missing"]])
  expect_failure(scenario_text("result", "managed"), "candidate is cached")
  expect_equal(readLines(path, warn = FALSE), '[1] "old"')
})


test_that("interactive timing backfills but requires consent for slowdowns", {

  root <- .scenario_test_root()
  on.exit(unlink(root, recursive = TRUE), add = TRUE)
  helper_env      <- environment(scenario_start)
  old_interactive <- get(
    ".scenario_is_interactive", envir = helper_env, inherits = FALSE
  )
  on.exit(assign(
    ".scenario_is_interactive",
    old_interactive,
    envir = helper_env
  ), add = TRUE)
  old_runner <- Sys.getenv("ROBMA_SCENARIO_RUNNER", unset = NA_character_)
  on.exit({
    if (is.na(old_runner)) {
      Sys.unsetenv("ROBMA_SCENARIO_RUNNER")
    } else {
      Sys.setenv(ROBMA_SCENARIO_RUNNER = old_runner)
    }
  }, add = TRUE)
  Sys.unsetenv("ROBMA_SCENARIO_RUNNER")
  assign(".scenario_is_interactive", function() TRUE, envir = helper_env)

  scenario_start("unit", root = root)
  .scenario_register_timing("text", "summary", 10)
  timing_path   <- file.path(root, "timings", "unit.tsv")
  last_run_path <- file.path(root, "timings", "unit.new.tsv")
  expect_equal(.scenario_read_timings(timing_path)[["elapsed"]], 10)

  scenario_start("unit", root = root)
  expect_warning(
    .scenario_register_timing("text", "summary", 12),
    "average timing regression: 20%"
  )
  expect_equal(.scenario_read_timings(timing_path)[["elapsed"]], 10)
  expect_equal(.scenario_read_timings(last_run_path)[["elapsed"]], 12)

  scenario_start("unit", root = root, update_timings = TRUE)
  expect_warning(
    .scenario_register_timing("text", "summary", 12),
    "average timing regression: 20%"
  )
  expect_equal(.scenario_read_timings(timing_path)[["elapsed"]], 12)
  expect_equal(.scenario_read_timings(last_run_path)[["elapsed"]], 12)
})


test_that("scenario_time returns values and records successful computations", {

  skip_if_not_certification("These maintainer scenario-tooling checks belong to the tooling case.")
  root <- .scenario_test_root()
  on.exit(unlink(root, recursive = TRUE), add = TRUE)
  helper_env <- environment(scenario_time)
  old_clock  <- get(".scenario_clock", envir = helper_env, inherits = FALSE)
  on.exit(assign(".scenario_clock", old_clock, envir = helper_env), add = TRUE)
  ticks <- c(10, 13, 20, 24, 30)
  assign(
    ".scenario_clock",
    function() {

      value <- ticks[[1L]]
      ticks <<- ticks[-1L]
      value
    },
    envir = helper_env
  )
  counter <- 0L

  scenario_start("unit", root = root, update_timings = TRUE)
  visible <- withVisible(scenario_time("visible", {
    counter <- counter + 1L
    42L
  }))
  hidden <- withVisible(scenario_time("hidden", invisible("value")))
  expect_error(scenario_time("failed", stop("calculation failed")), "calculation failed")

  expect_identical(counter, 1L)
  expect_identical(visible, list(value = 42L, visible = TRUE))
  expect_identical(hidden, list(value = "value", visible = FALSE))
  current <- .scenario_current_timings()
  expect_equal(current[c("type", "name", "elapsed")], data.frame(
    type    = c("time", "time"),
    name    = c("hidden", "visible"),
    elapsed = c(4, 3)
  ))
  expect_true(all(is.finite(current[["memory_gb"]])))
  expect_true(all(current[["memory_gb"]] > 0))
  expect_false("failed" %in% current[["name"]])
  expect_length(list.files(file.path(root, "results", "unit")), 0L)
  expect_length(list.files(file.path(root, "_snaps", "unit")), 0L)
  expect_no_warning(.scenario_finalize_timing())
  expect_equal(
    .scenario_read_timings(file.path(root, "timings", "unit.tsv"))[
      c("type", "name", "elapsed")
    ],
    current[c("type", "name", "elapsed")]
  )
})


test_that("scenario_fit supports optional targeted cache versions", {

  skip_if_not_certification("These maintainer scenario-tooling checks belong to the tooling case.")
  root <- .scenario_test_root()
  on.exit(unlink(root, recursive = TRUE), add = TRUE)
  counter <- 0L

  scenario_start("unit", root = root, create_missing = TRUE)
  first <- scenario_fit("versioned", {
    counter <- counter + 1L
    counter
  })
  second <- scenario_fit("versioned", {
    counter <- counter + 1L
    counter
  })
  third <- expect_message(
    scenario_fit("versioned", {
      counter <- counter + 1L
      counter
    }, cache_version = 1L),
    "Fit call changed.*refitting"
  )
  fourth <- scenario_fit("versioned", {
    counter <- counter + 1L
    counter
  }, cache_version = 1L)

  expect_identical(first, 1L)
  expect_identical(second, 1L)
  expect_identical(third, 2L)
  expect_identical(fourth, 2L)
  expect_error(
    scenario_fit("invalid-version", 1L, cache_version = 0L),
    "positive integer"
  )
})


test_that("scenario refitting and output updates are independent", {

  skip_if_not_certification("These maintainer scenario-tooling checks belong to the tooling case.")
  root <- .scenario_test_root()
  on.exit(unlink(root, recursive = TRUE), add = TRUE)
  counter <- 0L

  scenario_start("unit", root = root, create_missing = TRUE)
  first <- scenario_fit("model", {
    counter <- counter + 1L
    counter
  })
  scenario_text("result", "old")
  path <- file.path(root, "results", "unit", "result.txt")

  scenario_start(
    "unit",
    root           = root,
    refit          = TRUE,
    update         = FALSE,
    create_missing = TRUE
  )
  second <- scenario_fit("model", {
    counter <- counter + 1L
    counter
  })
  expect_failure(scenario_text("result", "new"), "candidate is cached")
  expect_equal(readLines(path, warn = FALSE), '[1] "old"')

  scenario_start(
    "unit",
    root           = root,
    refit          = FALSE,
    update         = TRUE,
    create_missing = TRUE
  )
  third <- scenario_fit("model", {
    counter <- counter + 1L
    counter
  })
  scenario_text("result", "new")

  expect_identical(first, 1L)
  expect_identical(second, 2L)
  expect_identical(third, 2L)
  expect_equal(readLines(path, warn = FALSE), '[1] "new"')
})


test_that("scenario_fit does not test cached production timing", {

  root <- .scenario_test_root()
  on.exit(unlink(root, recursive = TRUE), add = TRUE)
  helper_env <- environment(scenario_fit)
  old_clock  <- get(".scenario_clock", envir = helper_env, inherits = FALSE)
  on.exit(assign(".scenario_clock", old_clock, envir = helper_env), add = TRUE)
  ticks <- c(10, 13)
  assign(
    ".scenario_clock",
    function() {

      value <- ticks[[1L]]
      ticks <<- ticks[-1L]
      value
    },
    envir = helper_env
  )
  counter <- 0L

  scenario_start(
    "unit",
    root           = root,
    update_timings = TRUE,
    create_missing = TRUE
  )
  first <- scenario_fit("timed", {
    counter <- counter + 1L
    counter
  })
  expect_no_warning(.scenario_finalize_timing())
  timing_path <- file.path(root, "timings", "unit.tsv")
  fit_metadata <- readRDS(file.path(
    root, "cache", "unit", "timed.timing.rds"
  ))
  fit_metadata[["elapsed"]] <- 30
  saveRDS(fit_metadata, file.path(
    root, "cache", "unit", "timed.timing.rds"
  ))

  scenario_start("unit", root = root, create_missing = TRUE)
  second <- scenario_fit("timed", {
    counter <- counter + 1L
    counter
  })
  .scenario_register_timing("text", "summary", 2)
  cached_timing <- .scenario_current_timings()
  expect_no_warning(.scenario_finalize_timing())

  expect_identical(first, 1L)
  expect_identical(second, 1L)
  expect_identical(counter, 1L)
  expect_equal(fit_metadata[["elapsed"]], 30)
  expect_equal(cached_timing[c("type", "name", "elapsed")], data.frame(
    type = "text", name = "summary", elapsed = 2
  ))
  expect_equal(
    .scenario_read_timings(timing_path)[c("type", "name", "elapsed")],
    data.frame(
      type    = c("fit", "text"),
      name    = c("timed", "summary"),
      elapsed = c(3, 2)
    )
  )
})


test_that("scenario_fit automatically stores post-fit phase timings", {

  root <- .scenario_test_root()
  on.exit(unlink(root, recursive = TRUE), add = TRUE)
  helper_env <- environment(scenario_fit)
  old_clock  <- get(".scenario_clock", envir = helper_env, inherits = FALSE)
  on.exit(assign(".scenario_clock", old_clock, envir = helper_env), add = TRUE)
  ticks <- c(0, 2, 5, 6, 10, 12)
  assign(
    ".scenario_clock",
    function() {

      value <- ticks[[1L]]
      ticks <<- ticks[-1L]
      value
    },
    envir = helper_env
  )
  counter <- 0L
  original_add_loo <- function(object) {

    object[["loo"]] <- TRUE
    object
  }
  original_add_marglik <- function(object) {

    object[["marglik"]] <- TRUE
    object
  }
  add_loo     <- original_add_loo
  add_marglik <- original_add_marglik

  scenario_start(
    "unit",
    root           = root,
    update_timings = TRUE,
    create_missing = TRUE
  )
  first <- scenario_fit("phased", {
    counter <- counter + 1L
    fit <- list(value = counter)
    fit <- add_loo(fit)
    fit <- add_marglik(fit)
    return(fit)
  })
  current <- .scenario_current_timings()
  expect_no_warning(.scenario_finalize_timing())
  metadata <- readRDS(file.path(
    root, "cache", "unit", "phased.timing.rds"
  ))

  expect_identical(add_loo, original_add_loo)
  expect_identical(add_marglik, original_add_marglik)
  expect_identical(metadata[["version"]], 3L)
  expect_equal(metadata[["elapsed"]], 12)
  expect_true(is.finite(metadata[["memory_gb"]]))
  expect_gt(metadata[["memory_gb"]], 0)
  expect_equal(metadata[["phases"]], c(model = 5, loo = 3, marglik = 4))
  expect_equal(current[c("type", "name", "elapsed")], data.frame(
    type = c("fit", "fit_model", "fit_loo", "fit_marglik"),
    name = rep("phased", 4L),
    elapsed = c(12, 5, 3, 4)
  ))
  expect_true(is.finite(current[["memory_gb"]][current[["type"]] == "fit"]))
  expect_true(all(is.na(
    current[["memory_gb"]][current[["type"]] != "fit"]
  )))

  scenario_start("unit", root = root, create_missing = TRUE)
  second <- scenario_fit("phased", {
    counter <- counter + 1L
    fit <- list(value = counter)
    fit <- add_loo(fit)
    fit <- add_marglik(fit)
    return(fit)
  })
  cached <- .scenario_current_timings()
  expect_no_warning(.scenario_finalize_timing())

  expect_identical(counter, 1L)
  expect_identical(second, first)
  expect_equal(cached, .scenario_empty_timings())
})


test_that("cached fits do not require timing metadata", {

  root <- .scenario_test_root()
  on.exit(unlink(root, recursive = TRUE), add = TRUE)
  counter <- 0L

  scenario_start("unit", root = root, create_missing = TRUE)
  scenario_fit("old-cache", {
    counter <- counter + 1L
    counter
  })
  unlink(file.path(root, "cache", "unit", "old-cache.timing.rds"))

  scenario_start("unit", root = root, update_timings = TRUE)
  scenario_fit("old-cache", {
    counter <- counter + 1L
    counter
  })
  .scenario_register_timing("text", "summary", 2)
  expect_no_warning(.scenario_finalize_timing())

  expect_identical(counter, 1L)
  available <- .scenario_read_timings(file.path(root, "timings", "unit.tsv"))
  expect_equal(available[c("type", "name", "elapsed")], data.frame(
    type = "text", name = "summary", elapsed = 2
  ))
})


test_that("scenario_fit stops at a cached RoBMA fit the current build refuses", {

  skip_if_not_certification("These maintainer scenario-tooling checks belong to the tooling case.")
  root <- .scenario_test_root()
  on.exit(unlink(root, recursive = TRUE), add = TRUE)
  counter <- 0L
  # Fits of earlier builds: an outdated parameter-map schema version, no fit
  # contract at all, and a RoBMA object without its BayesTools fit.
  outdated_map <- function() {

    counter <<- counter + 1L
    object   <- shared_gate_random_object()
    contract <- attr(object[["fit"]], "fit_contract")
    contract[["parameter_map_version"]] <- 0L
    attr(object[["fit"]], "fit_contract") <- contract
    object
  }
  no_contract <- function() {

    counter <<- counter + 1L
    object  <- shared_gate_random_object()
    attr(object[["fit"]], "fit_contract") <- NULL
    object
  }
  no_fit <- function() {

    counter <<- counter + 1L
    structure(list(), class = c("BMA.norm", "RoBMA", "brma"))
  }

  # Fitting stores the object without the check; only a later load checks it.
  scenario_start("unit", root = root, create_missing = TRUE)
  scenario_fit("outdated-map", outdated_map())
  scenario_fit("no-contract", no_contract())
  scenario_fit("no-fit", no_fit())
  expect_identical(counter, 3L)

  scenario_start("unit", root = root)
  reached <- FALSE
  error <- tryCatch(
    {
      scenario_fit("outdated-map", outdated_map())
      reached <- TRUE
    },
    error = identity
  )
  expect_false(reached)
  expect_s3_class(error, "RoBMA_scenario_stale_cache")
  expect_s3_class(error, "BayesTools_refit_required")
  expect_s3_class(error, "error")
  expect_identical(error[["scenario"]], "unit")
  expect_identical(error[["fit"]], "outdated-map")
  expect_match(
    conditionMessage(error),
    "Cached scenario fit 'outdated-map' of scenario 'unit' is stale.",
    fixed = TRUE
  )
  expect_match(conditionMessage(error), "'parameter_map' metadata", fixed = TRUE)
  expect_match(
    conditionMessage(error),
    "test_scenarios(filter = \"unit\", refit = TRUE)",
    fixed = TRUE
  )
  expect_match(
    conditionMessage(error),
    "tools/test-scenario.R unit --refit",
    fixed = TRUE
  )
  expect_identical(counter, 3L)
  expect_identical(.scenario_cached_fit_names(), character())

  error <- tryCatch(
    scenario_fit("no-contract", no_contract()),
    error = identity
  )
  expect_s3_class(error, "RoBMA_scenario_stale_cache")
  expect_s3_class(error, "BayesTools_refit_required")
  expect_match(conditionMessage(error), "schema contract", fixed = TRUE)

  # The parent condition of every RoBMA refit request is kept.
  error <- tryCatch(scenario_fit("no-fit", no_fit()), error = identity)
  expect_s3_class(error, "RoBMA_scenario_stale_cache")
  expect_s3_class(error, "RoBMA_refit_required")
  expect_s3_class(error, "BayesTools_refit_required")
  expect_identical(counter, 3L)

  # Refitting skips the check and replaces the cached fit.
  scenario_start("unit", root = root, refit = TRUE)
  scenario_fit("outdated-map", outdated_map())
  expect_identical(counter, 4L)
})


test_that("scenario_fit loads current RoBMA fits and other cached objects", {

  skip_if_not_certification("These maintainer scenario-tooling checks belong to the tooling case.")
  root <- .scenario_test_root()
  on.exit(unlink(root, recursive = TRUE), add = TRUE)
  counter <- 0L
  current_fit <- function() {

    counter <<- counter + 1L
    BMA(yi = c(.1, .2, -.1), sei = rep(.2, 3L), measure = "GEN",
        prior_unit_information_sd = 1, chains = 1L, sample = 100L,
        adapt = 250L, burnin = 100L, seed = 49L, silent = TRUE,
        convergence_checks = set_convergence_checks(max_Rhat = NULL, min_ESS = NULL))
  }
  # A metafor reference fit has no BayesTools metadata and is not checked.
  reference_fit <- function() {

    counter <<- counter + 1L
    structure(list(value = 1), class = c("rma.uni", "rma"))
  }

  scenario_start("unit", root = root, create_missing = TRUE)
  first_current   <- scenario_fit("current", current_fit())
  first_reference <- scenario_fit("reference", reference_fit())
  expect_identical(counter, 2L)

  scenario_start("unit", root = root)
  second_current   <- scenario_fit("current", current_fit())
  second_reference <- scenario_fit("reference", reference_fit())

  expect_identical(counter, 2L)
  expect_s3_class(second_current, "RoBMA")
  expect_null(second_current[["print_summary"]])
  first_current[["print_summary"]] <- NULL
  expect_equal(second_current, first_current)
  expect_identical(second_reference, first_reference)
  expect_identical(.scenario_cached_fit_names(), c("current", "reference"))

  # Nested fits must pass the same checks before marking a cache hit.
  object <- first_current
  object[["print_summary"]] <- list(earlier = TRUE)
  bundle <- list(reference = first_reference, empty = NULL, fits = list(object, list(fit = object)))
  scenario_start("unit", root = root, create_missing = TRUE)
  scenario_fit("bundle", bundle)
  scenario_start("unit", root = root)
  loaded <- scenario_fit("bundle", bundle)
  expect_identical(names(loaded), names(bundle))
  expect_identical(loaded$reference, first_reference)
  expect_null(loaded$fits[[1L]]$print_summary)
  expect_null(loaded$fits[[2L]]$fit$print_summary)

  path <- .scenario_fit_paths("bundle")[["fit"]]
  stale <- bundle
  attr(stale$fits[[2L]]$fit, "analysis") <- NULL
  saveRDS(stale, path)
  scenario_start("unit", root = root)
  error <- tryCatch(scenario_fit("bundle", bundle), error = identity)
  expect_s3_class(error, "RoBMA_scenario_stale_cache")
  expect_s3_class(error, "RoBMA_refit_required")
  expect_identical(error$fit, "bundle")
  expect_identical(error$scenario, "unit")
  expect_identical(.scenario_cached_fit_names(), character())
  expect_null(attr(readRDS(path)$fits[[2L]]$fit, "analysis"))

  stale <- bundle
  stale$fits[[2L]]$fit$fit[["source"]] <- NULL
  expect_error(.scenario_check_cached_fit("bundle", stale), class = "RoBMA_scenario_stale_cache")
  expect_error(.scenario_check_cached_fit("bundle", list(fit = stale$fits[[2L]]$fit$fit)),
               class = "RoBMA_scenario_stale_cache")
})


test_that("scenario timings backfill and retain the fastest baseline", {

  root <- .scenario_test_root()
  on.exit(unlink(root, recursive = TRUE), add = TRUE)

  scenario_start("unit", root = root)
  .scenario_register_timing("fit", "model", 10)
  expect_no_warning(.scenario_finalize_timing())
  timing_path   <- file.path(root, "timings", "unit.tsv")
  last_run_path <- file.path(root, "timings", "unit.new.tsv")
  expect_equal(.scenario_read_timings(timing_path)[["elapsed"]], 10)
  expect_equal(.scenario_read_timings(last_run_path)[["elapsed"]], 10)

  scenario_start("unit", root = root)
  .scenario_register_timing("fit", "model", 12.6)
  .scenario_register_timing("text", "summary", 10)
  expect_warning(
    .scenario_finalize_timing(),
    "+2.6 s (+26%; 10.0 s -> 12.6 s) fit/model",
    fixed = TRUE
  )
  backfilled <- .scenario_read_timings(timing_path)
  expect_equal(backfilled[["elapsed"]], c(10, 10))
  expect_equal(
    .scenario_read_timings(last_run_path)[["elapsed"]], c(12.6, 10)
  )

  scenario_start("unit", root = root)
  .scenario_register_timing("fit", "model", 8)
  .scenario_register_timing("text", "summary", 8)
  expect_no_warning(.scenario_finalize_timing())
  improved <- .scenario_read_timings(timing_path)
  expect_equal(improved[["elapsed"]], c(8, 8))
  expect_equal(.scenario_read_timings(last_run_path)[["elapsed"]], c(8, 8))

  scenario_start("unit", root = root)
  .scenario_register_timing("fit", "model", 11.2)
  .scenario_register_timing("text", "summary", 8)
  warning_message <- character()
  withCallingHandlers(
    .scenario_finalize_timing(),
    warning = function(warning) {

      warning_message <<- conditionMessage(warning)
      invokeRestart("muffleWarning")
    }
  )
  expect_match(
    warning_message,
    "+3.2 s (+40%; 8.0 s -> 11.2 s) fit/model",
    fixed = TRUE
  )
  expect_match(warning_message, "average timing regression: 20%", fixed = TRUE)
  retained <- .scenario_read_timings(timing_path)
  expect_equal(retained[["elapsed"]], c(8, 8))
  expect_equal(.scenario_read_timings(last_run_path)[["elapsed"]], c(11.2, 8))

  scenario_start("unit", root = root, update_timings = TRUE)
  .scenario_register_timing("fit", "model", 11.2)
  .scenario_register_timing("text", "summary", 8)
  expect_warning(
    .scenario_finalize_timing(),
    "average timing regression: 20%"
  )
  accepted <- .scenario_read_timings(timing_path)
  expect_equal(accepted[["elapsed"]], c(11.2, 8))
  expect_equal(.scenario_read_timings(last_run_path)[["elapsed"]], c(11.2, 8))

  # No single call exceeds 25%, but the unweighted mean exceeds 15%.
  scenario_start("unit", root = root)
  .scenario_register_timing("fit", "model", 13.8)
  .scenario_register_timing("text", "summary", 9.8)
  warning_message <- character()
  withCallingHandlers(
    .scenario_finalize_timing(),
    warning = function(warning) {

      warning_message <<- conditionMessage(warning)
      invokeRestart("muffleWarning")
    }
  )
  expect_match(warning_message, "average timing regression: 23%", fixed = TRUE)
  expect_false(grepl("fit/model", warning_message, fixed = TRUE))
  expect_false(grepl("text/summary", warning_message, fixed = TRUE))

  # Slower calls whose mean stays within the 15% load noise do not warn.
  scenario_start("unit", root = root)
  .scenario_register_timing("fit", "model", 12.8)
  .scenario_register_timing("text", "summary", 9)
  expect_no_warning(.scenario_finalize_timing())
  expect_equal(.scenario_read_timings(timing_path)[["elapsed"]], c(11.2, 8))
  expect_equal(
    .scenario_read_timings(last_run_path)[["elapsed"]], c(12.8, 9)
  )
})


test_that("scenario timings below three quarters of a second are not assessed", {

  root <- .scenario_test_root()
  on.exit(unlink(root, recursive = TRUE), add = TRUE)

  scenario_start("unit", root = root)
  .scenario_register_timing("text", "quick", 0.06)
  expect_no_warning(.scenario_finalize_timing())

  scenario_start("unit", root = root)
  .scenario_register_timing("text", "quick", 0.74)
  expect_no_warning(.scenario_finalize_timing())
  expect_equal(
    .scenario_read_timings(file.path(root, "timings", "unit.tsv"))[["elapsed"]],
    0.06
  )
  expect_equal(
    .scenario_read_timings(file.path(root, "timings", "unit.new.tsv"))[["elapsed"]],
    0.74
  )

  scenario_start("unit", root = root)
  .scenario_register_timing("text", "quick", 0.75)
  expect_warning(
    .scenario_finalize_timing(),
    "+0.7 s (+1150%; 0.1 s -> 0.8 s) text/quick",
    fixed = TRUE
  )
})


test_that("scenario timing warnings tolerate 25% and 0.5 s per call and 15% on average", {

  root <- .scenario_test_root()
  on.exit(unlink(root, recursive = TRUE), add = TRUE)
  # Run 'scenario' with the named timings 'current' after the per-call
  # 'baseline' (recycled), and return the warning text ("" without one).
  run_timings <- function(scenario, current, baseline = 10) {

    baseline <- rep_len(baseline, length(current))
    scenario_start(scenario, root = root)
    for (i in seq_along(current)) {
      .scenario_register_timing("text", names(current)[[i]], baseline[[i]])
    }
    expect_no_warning(.scenario_finalize_timing())

    scenario_start(scenario, root = root)
    for (i in seq_along(current)) {
      .scenario_register_timing("text", names(current)[[i]], current[[i]])
    }
    text <- ""
    withCallingHandlers(
      .scenario_finalize_timing(),
      warning = function(warning) {

        text <<- conditionMessage(warning)
        invokeRestart("muffleWarning")
      }
    )
    return(text)
  }

  # Per call: exactly 1.25 times the baseline is tolerated, more is reported.
  # The mean of 25% and 0% is 12.5%, within the average tolerance.
  expect_identical(run_timings("call-at", c(a = 12.5, b = 10)), "")
  above <- run_timings("call-above", c(a = 12.6, b = 10))
  expect_match(above, "+2.6 s (+26%; 10.0 s -> 12.6 s) text/a", fixed = TRUE)
  expect_false(grepl("average timing regression", above, fixed = TRUE))

  # Per call, the increase must also reach half a second: 0.8 s -> 1.05 s is
  # 31% but only 0.25 s slower and is tolerated; 1.5 s -> 2.0 s (exactly
  # 0.5 s) and 2.0 s -> 2.6 s are reported. Two unchanged calls keep the mean
  # change within the average tolerance.
  expect_identical(
    run_timings(
      "absolute-below", c(a = 1.05, b = 10, c = 10), baseline = c(0.8, 10, 10)
    ),
    ""
  )
  absolute_at <- run_timings(
    "absolute-at", c(a = 2, b = 10, c = 10), baseline = c(1.5, 10, 10)
  )
  expect_match(
    absolute_at, "+0.5 s (+33%; 1.5 s -> 2.0 s) text/a", fixed = TRUE
  )
  expect_false(grepl("average timing regression", absolute_at, fixed = TRUE))
  absolute_above <- run_timings(
    "absolute-above", c(a = 2.6, b = 10, c = 10), baseline = c(2, 10, 10)
  )
  expect_match(
    absolute_above, "+0.6 s (+30%; 2.0 s -> 2.6 s) text/a", fixed = TRUE
  )
  expect_false(grepl("average timing regression", absolute_above, fixed = TRUE))

  # Average: a mean change up to 15% is tolerated, more is reported. No single
  # call exceeds 25%.
  expect_identical(run_timings("average-below", c(a = 11.4)), "")
  over <- run_timings("average-above", c(a = 11.6))
  expect_match(over, "average timing regression: 16%", fixed = TRUE)
  expect_match(over, "threshold 15%", fixed = TRUE)
  expect_false(grepl("text/a", over, fixed = TRUE))
})


test_that("split fit timing averages exclude the redundant total", {

  root <- .scenario_test_root()
  on.exit(unlink(root, recursive = TRUE), add = TRUE)

  scenario_start("unit", root = root)
  .scenario_register_timing("fit", "model", 12)
  .scenario_register_timing("fit_model", "model", 5)
  .scenario_register_timing("fit_loo", "model", 3)
  .scenario_register_timing("fit_marglik", "model", 4)
  expect_no_warning(.scenario_finalize_timing())

  scenario_start("unit", root = root)
  .scenario_register_timing("fit", "model", 18)
  .scenario_register_timing("fit_model", "model", 6)
  .scenario_register_timing("fit_loo", "model", 3.6)
  .scenario_register_timing("fit_marglik", "model", 4.8)
  warning_message <- character()
  withCallingHandlers(
    .scenario_finalize_timing(),
    warning = function(warning) {

      warning_message <<- conditionMessage(warning)
      invokeRestart("muffleWarning")
    }
  )

  expect_match(
    warning_message,
    "+6.0 s (+50%; 12.0 s -> 18.0 s) fit/model",
    fixed = TRUE
  )
  expect_match(warning_message, "average timing regression: 20%", fixed = TRUE)
  expect_match(warning_message, "unweighted mean across 3 calls", fixed = TRUE)
  expect_match(warning_message, "threshold 15%", fixed = TRUE)
})


test_that("scenario performance baselines retain time and memory independently", {

  root <- .scenario_test_root()
  on.exit(unlink(root, recursive = TRUE), add = TRUE)
  path <- file.path(root, "timings.tsv")
  .scenario_write_lines(c(
    "type\tname\telapsed\tr_version\tplatform",
    "text\tsummary\t10.000000000\t4.6.0\ttest/platform"
  ), path)
  baseline <- .scenario_read_timings(path)
  expect_true(is.na(baseline[["memory_gb"]]))

  current <- baseline
  current[["elapsed"]]   <- 12
  current[["memory_gb"]] <- 3
  merged <- .scenario_merge_timings(baseline, current)
  expect_equal(merged[["elapsed"]], 10)
  expect_equal(merged[["memory_gb"]], 3)

  current[["elapsed"]]   <- 8
  current[["memory_gb"]] <- 4
  merged <- .scenario_merge_timings(merged, current)
  expect_equal(merged[["elapsed"]], 8)
  expect_equal(merged[["memory_gb"]], 3)

  accepted <- .scenario_merge_timings(
    merged, current, accept_slower = TRUE
  )
  expect_equal(accepted[["elapsed"]], 8)
  expect_equal(accepted[["memory_gb"]], 4)
})


test_that("scenario memory warnings use relative and absolute limits", {

  root <- .scenario_test_root()
  on.exit(unlink(root, recursive = TRUE), add = TRUE)

  scenario_start("relative", root = root)
  .scenario_register_timing("text", "summary", 10, memory_gb = 1.5)
  expect_no_warning(.scenario_finalize_timing())

  scenario_start("relative", root = root)
  .scenario_register_timing("text", "summary", 10, memory_gb = 1.9)
  expect_no_warning(.scenario_finalize_timing())

  scenario_start("relative", root = root)
  .scenario_register_timing("text", "summary", 10, memory_gb = 2.1)
  expect_warning(
    .scenario_finalize_timing(),
    "+0.6 GB (+40%; 1.5 GB -> 2.1 GB) peak R memory text/summary",
    fixed = TRUE
  )

  scenario_start("absolute", root = root)
  .scenario_register_timing("plot", "large", 10, memory_gb = 8.5)
  expect_warning(
    .scenario_finalize_timing(),
    "8.5 GB peak R memory (>8.0 GB) plot/large",
    fixed = TRUE
  )
})


test_that("large absolute scenario timing regressions are highlighted in red", {

  root <- .scenario_test_root()
  on.exit(unlink(root, recursive = TRUE), add = TRUE)
  old_colors <- getOption("cli.num_colors")
  on.exit(options(cli.num_colors = old_colors), add = TRUE)
  options(cli.num_colors = 8L)

  scenario_start("unit", root = root)
  .scenario_register_timing("fit", "large", 10)
  .scenario_register_timing("fit", "boundary", 7)
  expect_no_warning(.scenario_finalize_timing())

  scenario_start("unit", root = root)
  .scenario_register_timing("fit", "large", 12.6)
  .scenario_register_timing("fit", "boundary", 9)
  warning_message <- character()
  withCallingHandlers(
    .scenario_finalize_timing(),
    warning = function(warning) {

      warning_message <<- conditionMessage(warning)
      invokeRestart("muffleWarning")
    }
  )

  expect_match(
    warning_message,
    cli::col_red("+2.6 s (+26%; 10.0 s -> 12.6 s) fit/large"),
    fixed = TRUE
  )
  expect_false(grepl(
    cli::col_red("+2.0 s (+29%; 7.0 s -> 9.0 s) fit/boundary"),
    warning_message,
    fixed = TRUE
  ))
  expect_match(
    warning_message,
    "+2.0 s (+29%; 7.0 s -> 9.0 s) fit/boundary",
    fixed = TRUE
  )
})


test_that("scenario_text adds, compares, and regenerates tracked output", {

  skip_if_not_certification("These maintainer scenario-tooling checks belong to the tooling case.")
  root <- .scenario_test_root()
  on.exit(unlink(root, recursive = TRUE), add = TRUE)

  scenario_start("unit", root = root, create_missing = TRUE, width = 80L)
  expected_value <- data.frame(value = 1:2)
  value <- scenario_text("summary", expected_value)
  path <- file.path(root, "results", "unit", "summary.txt")

  expect_identical(value, expected_value)
  expect_true(file.exists(path))
  expect_equal(readLines(path, warn = FALSE), c("  value", "1     1", "2     2"))
  expect_equal(.scenario_current_timings()[c("type", "name")], data.frame(
    type = "text", name = "summary"
  ))
  expect_true(is.finite(.scenario_current_timings()[["memory_gb"]]))

  explicit_value <- scenario_text("summary", print(expected_value))
  expect_identical(explicit_value, expected_value)
  expect_failure(
    scenario_text("summary", "changed"),
    "candidate is cached"
  )
  expect_true(file.exists(file.path(
    root, "results", "unit", "summary.new.txt"
  )))

  scenario_start(
    "unit",
    root           = root,
    regenerate     = TRUE,
    create_missing = TRUE
  )
  scenario_text("summary", "changed")
  expect_equal(readLines(path, warn = FALSE), "[1] \"changed\"")
  expect_false(file.exists(file.path(
    root, "results", "unit", "summary.new.txt"
  )))
})


test_that("scenario_text uses portable quotes and restores printing options", {

  skip_if_not_certification("These maintainer scenario-tooling checks belong to the tooling case.")
  root <- .scenario_test_root()
  on.exit(unlink(root, recursive = TRUE), add = TRUE)
  custom_quotes <- c("<single>", "</single>", "<double>", "</double>")
  old_options <- options(width = 97L, useFancyQuotes = custom_quotes)
  on.exit(options(old_options), add = TRUE)

  scenario_start("unit", root = root, create_missing = TRUE, width = 80L)
  scenario_text("quotes", {
    cat(sQuote("single"), dQuote("double"), getOption("width"), sep = "\n")
    invisible(NULL)
  })
  path <- file.path(root, "results", "unit", "quotes.txt")
  expect_identical(readLines(path, warn = FALSE), c("'single'", '"double"', "80"))
  expect_identical(getOption("useFancyQuotes"), custom_quotes)
  expect_identical(getOption("width"), 97L)

  expect_error(scenario_text("failed", stop("capturing failed")), "capturing failed")
  expect_identical(getOption("useFancyQuotes"), custom_quotes)
  expect_identical(getOption("width"), 97L)
})


test_that("scenario_text seeds stochastic snapshots independently", {

  skip_if_not_certification("These maintainer scenario-tooling checks belong to the tooling case.")
  root <- .scenario_test_root()
  on.exit(unlink(root, recursive = TRUE), add = TRUE)

  scenario_start("unit", root = root, create_missing = TRUE)
  first <- scenario_text("random", stats::runif(3L))
  stats::runif(20L)
  second <- scenario_text("random", stats::runif(3L))

  expect_identical(first, second)
})


test_that("scenario review combines table and figure decisions", {

  skip_if_not_certification("These maintainer scenario-tooling checks belong to the tooling case.")
  root <- .scenario_test_root()
  on.exit(unlink(root, recursive = TRUE), add = TRUE)
  helper_env   <- environment(scenario_text)
  helper_names <- c(".scenario_is_interactive", ".scenario_snapshot_review")
  old_helpers  <- mget(helper_names, envir = helper_env, inherits = FALSE)
  on.exit(list2env(old_helpers, envir = helper_env), add = TRUE)
  assign(".scenario_is_interactive", function() TRUE, envir = helper_env)
  state <- new.env(parent = emptyenv())
  state[["reviews"]] <- 0L
  assign(
    ".scenario_snapshot_review",
    function(path, files = NULL) {

      state[["reviews"]] <- state[["reviews"]] + 1L
      candidates <- list.files(
        file.path(path, "_snaps"),
        pattern    = "[.]new[.](txt|svg)$",
        recursive  = TRUE,
        full.names = TRUE
      )
      accept <- candidates[grepl("accept.*[.]new[.](txt|svg)$", candidates)]
      reject <- candidates[grepl("reject.*[.]new[.](txt|svg)$", candidates)]
      file.copy(
        accept,
        sub("[.]new[.]", ".", accept),
        overwrite = TRUE
      )
      unlink(accept)
      unlink(reject)
      return(TRUE)
    },
    envir = helper_env
  )

  scenario_start(
    "00-scenario-helpers",
    root           = root,
    update         = FALSE,
    show_output    = FALSE,
    create_missing = TRUE
  )
  scenario_text("accept", "old accept")
  scenario_text("reject", "old reject")
  plot_path <- file.path(
    root, "_snaps", "00-scenario-helpers", "accept-plot.svg"
  )
  .scenario_write_lines("old plot", plot_path)
  .scenario_write_lines(
    "new plot",
    .scenario_candidate_path(plot_path)
  )
  accept_path <- file.path(
    root, "results", "00-scenario-helpers", "accept.txt"
  )
  reject_path <- file.path(
    root, "results", "00-scenario-helpers", "reject.txt"
  )

  expect_failure(
    scenario_text("accept", "new accept"),
    "candidate is cached"
  )
  expect_failure(
    scenario_text("reject", "new reject"),
    "candidate is cached"
  )
  expect_identical(state[["reviews"]], 0L)
  expect_equal(readLines(accept_path, warn = FALSE), '[1] "old accept"')
  expect_equal(readLines(reject_path, warn = FALSE), '[1] "old reject"')

  changes <- expect_message(
    .scenario_review_snapshots(root, "00-scenario-helpers"),
    "Scenario snapshot mismatches"
  )
  expect_identical(state[["reviews"]], 1L)
  expect_equal(
    changes[c("type", "status")],
    data.frame(
      type   = c("table", "table", "figure"),
      status = c("accepted", "rejected", "accepted")
    )
  )
  expect_equal(readLines(accept_path, warn = FALSE), '[1] "new accept"')
  expect_equal(readLines(reject_path, warn = FALSE), '[1] "old reject"')
  expect_equal(readLines(plot_path, warn = FALSE), "new plot")
  expect_false(file.exists(.scenario_candidate_path(accept_path)))
  expect_false(file.exists(.scenario_candidate_path(reject_path)))
  expect_false(file.exists(.scenario_candidate_path(plot_path)))
})


test_that("scenario review offers a candidate without a baseline", {

  root <- .scenario_test_root()
  on.exit(unlink(root, recursive = TRUE), add = TRUE)
  helper_env   <- environment(scenario_text)
  helper_names <- c(".scenario_is_interactive", ".scenario_snapshot_review")
  old_helpers  <- mget(helper_names, envir = helper_env, inherits = FALSE)
  on.exit(list2env(old_helpers, envir = helper_env), add = TRUE)
  assign(".scenario_is_interactive", function() TRUE, envir = helper_env)
  assign(
    ".scenario_snapshot_review",
    function(path, files = NULL) {

      candidates <- list.files(
        file.path(path, "_snaps"),
        pattern    = "[.]new[.]txt$",
        recursive  = TRUE,
        full.names = TRUE
      )
      accept <- candidates[grepl("accept.*[.]new[.]txt$", candidates)]
      file.copy(accept, sub("[.]new[.]", ".", accept), overwrite = TRUE)
      unlink(candidates)
      return(TRUE)
    },
    envir = helper_env
  )
  results <- file.path(root, "results", "unit")
  .scenario_write_lines("old", file.path(results, "kept.txt"))
  .scenario_write_lines("new", file.path(results, "kept.new.txt"))
  .scenario_write_lines("fresh", file.path(results, "accept.new.txt"))
  .scenario_write_lines("rejected", file.path(results, "reject.new.txt"))

  candidates <- .scenario_text_candidates(root, "unit")
  expect_identical(candidates[["name"]], c("unit/accept", "unit/kept", "unit/reject"))
  expect_identical(file.exists(candidates[["expected"]]), c(FALSE, TRUE, FALSE))

  changes <- expect_message(
    .scenario_review_snapshots(root, "unit", types = "table"),
    "[table] unit/accept (no baseline yet)", fixed = TRUE
  )
  expect_identical(changes[["name"]], c("unit/accept", "unit/kept", "unit/reject"))
  expect_identical(changes[["status"]], c("accepted", "rejected", "rejected"))
  expect_identical(readLines(file.path(results, "accept.txt"), warn = FALSE), "fresh")
  expect_false(file.exists(file.path(results, "reject.txt")))
  expect_identical(readLines(file.path(results, "kept.txt"), warn = FALSE), "old")
  expect_length(list.files(results, pattern = "[.]new[.]txt$"), 0L)
})


test_that("scenario review offers a figure candidate without a baseline", {

  root <- .scenario_test_root()
  on.exit(unlink(root, recursive = TRUE), add = TRUE)
  helper_env   <- environment(scenario_text)
  helper_names <- c(".scenario_is_interactive", ".scenario_snapshot_review")
  old_helpers  <- mget(helper_names, envir = helper_env, inherits = FALSE)
  on.exit(list2env(old_helpers, envir = helper_env), add = TRUE)
  assign(".scenario_is_interactive", function() TRUE, envir = helper_env)
  assign(
    ".scenario_snapshot_review",
    function(path, files = NULL) {

      candidates <- list.files(
        file.path(path, "_snaps"),
        pattern    = "[.]new[.]svg$",
        recursive  = TRUE,
        full.names = TRUE
      )
      accept <- candidates[grepl("accept.*[.]new[.]svg$", candidates)]
      # what the reviewer is shown as the expected figure of a candidate
      for (candidate in candidates) {
        staged[[basename(candidate)]] <- readLines(
          sub("[.]new[.]svg$", ".svg", candidate), warn = FALSE
        )
      }
      file.copy(accept, sub("[.]new[.]", ".", accept), overwrite = TRUE)
      unlink(candidates)
      return(TRUE)
    },
    envir = helper_env
  )
  staged  <- new.env(parent = emptyenv())
  figures <- file.path(root, "_snaps", "unit")
  .scenario_write_lines("old", file.path(figures, "kept.svg"))
  .scenario_write_lines("new", file.path(figures, "kept.new.svg"))
  .scenario_write_lines("fresh", file.path(figures, "accept.new.svg"))
  .scenario_write_lines("rejected", file.path(figures, "reject.new.svg"))

  candidates <- .scenario_plot_candidates(root, "unit")
  expect_identical(candidates[["name"]], c("unit/accept", "unit/kept", "unit/reject"))
  expect_identical(file.exists(candidates[["expected"]]), c(FALSE, TRUE, FALSE))

  changes <- expect_message(
    .scenario_review_snapshots(root, "unit", types = "figure"),
    "[figure] unit/accept (no baseline yet)", fixed = TRUE
  )
  expect_identical(changes[["name"]], c("unit/accept", "unit/kept", "unit/reject"))
  expect_identical(changes[["status"]], c("accepted", "rejected", "rejected"))
  expect_identical(readLines(file.path(figures, "accept.svg"), warn = FALSE), "fresh")
  expect_false(file.exists(file.path(figures, "reject.svg")))
  expect_identical(readLines(file.path(figures, "kept.svg"), warn = FALSE), "old")
  expect_length(list.files(figures, pattern = "[.]new[.]svg$"), 0L)

  # The reviewer is shown an empty but valid SVG, not an empty file, as the
  # expected figure of a candidate without a baseline; a figure with a baseline
  # is shown as it is.
  stand_in <- '<svg xmlns="http://www.w3.org/2000/svg" width="1" height="1"/>'
  expect_identical(staged[["accept.new.svg"]], stand_in)
  expect_identical(staged[["reject.new.svg"]], stand_in)
  expect_identical(staged[["kept.new.svg"]], "old")
})


test_that("scenario review tells rejection from acceptance of an empty candidate without a baseline", {

  root <- .scenario_test_root()
  on.exit(unlink(root, recursive = TRUE), add = TRUE)
  helper_env   <- environment(scenario_text)
  helper_names <- c(".scenario_is_interactive", ".scenario_snapshot_review")
  old_helpers  <- mget(helper_names, envir = helper_env, inherits = FALSE)
  on.exit(list2env(old_helpers, envir = helper_env), add = TRUE)
  assign(".scenario_is_interactive", function() TRUE, envir = helper_env)
  assign(
    ".scenario_snapshot_review",
    function(path, files = NULL) {

      # the protocol of testthat::snapshot_review(): accepting copies the
      # candidate over the snapshot, accepting and rejecting remove the candidate
      candidates <- list.files(
        file.path(path, "_snaps"),
        pattern    = "[.]new[.]txt$",
        recursive  = TRUE,
        full.names = TRUE
      )
      accept <- candidates[grepl("accept.*[.]new[.]txt$", basename(candidates))]
      file.copy(accept, sub("[.]new[.]", ".", accept), overwrite = TRUE)
      unlink(candidates)
      return(TRUE)
    },
    envir = helper_env
  )
  results <- file.path(root, "results", "unit")
  .scenario_write_lines(character(), file.path(results, "accept-empty.new.txt"))
  .scenario_write_lines(character(), file.path(results, "reject-empty.new.txt"))
  .scenario_write_lines("fresh", file.path(results, "reject-text.new.txt"))

  changes <- suppressMessages(.scenario_review_snapshots(root, "unit", types = "table"))
  expect_identical(changes[["name"]], c("unit/accept-empty", "unit/reject-empty", "unit/reject-text"))
  expect_identical(changes[["status"]], c("accepted", "rejected", "rejected"))
  expect_true(file.exists(file.path(results, "accept-empty.txt")))
  expect_identical(file.size(file.path(results, "accept-empty.txt")), 0)
  expect_false(file.exists(file.path(results, "reject-empty.txt")))
  expect_false(file.exists(file.path(results, "reject-text.txt")))
  expect_length(list.files(results, pattern = "[.]new[.]txt$"), 0L)
})


test_that("scenario review tolerates selected scenarios without candidates", {

  root <- .scenario_test_root()
  on.exit(unlink(root, recursive = TRUE), add = TRUE)

  changes <- expect_message(
    .scenario_review_snapshots(root, c("empty-one", "empty-two")),
    "No cached scenario snapshots"
  )
  expect_equal(nrow(changes), 0L)
})


test_that("review_scenario_snapshots uses and filters the latest run", {

  root <- .scenario_test_root()
  on.exit(unlink(root, recursive = TRUE), add = TRUE)
  helper_env <- environment(review_scenario_snapshots)
  old_review <- get(
    ".scenario_review_snapshots",
    envir    = helper_env,
    inherits = FALSE
  )
  on.exit(assign(
    ".scenario_review_snapshots",
    old_review,
    envir = helper_env
  ), add = TRUE)
  had_last_run <- exists(
    "last_scenario_run", envir = .scenario_state, inherits = FALSE
  )
  if (had_last_run) {
    old_last_run <- get(
      "last_scenario_run", envir = .scenario_state, inherits = FALSE
    )
    on.exit(assign(
      "last_scenario_run",
      old_last_run,
      envir = .scenario_state
    ), add = TRUE)
  } else {
    on.exit(rm("last_scenario_run", envir = .scenario_state), add = TRUE)
  }

  state <- new.env(parent = emptyenv())
  assign(
    "last_scenario_run",
    list(root = root, scenarios = c("alpha", "beta")),
    envir = .scenario_state
  )
  assign(
    ".scenario_review_snapshots",
    function(root, scenarios, types = c("table", "figure")) {

      state[["root"]]      <- root
      state[["scenarios"]] <- scenarios
      state[["types"]]     <- types
      return(invisible(data.frame()))
    },
    envir = helper_env
  )

  review_scenario_snapshots(filter = "beta")
  expect_identical(state[["root"]], root)
  expect_identical(state[["scenarios"]], "beta")
  expect_identical(state[["types"]], c("table", "figure"))
})


test_that("review_test_snapshots forwards testthat snapshot selection", {

  root <- .scenario_test_root()
  on.exit(unlink(root, recursive = TRUE), add = TRUE)
  helper_env   <- environment(review_test_snapshots)
  helper_names <- c(".scenario_is_interactive", ".scenario_snapshot_review")
  old_helpers  <- mget(helper_names, envir = helper_env, inherits = FALSE)
  on.exit(list2env(old_helpers, envir = helper_env), add = TRUE)
  state <- new.env(parent = emptyenv())
  assign(".scenario_is_interactive", function() TRUE, envir = helper_env)
  assign(
    ".scenario_snapshot_review",
    function(path, files = NULL) {

      state[["path"]]  <- path
      state[["files"]] <- files
      return(TRUE)
    },
    envir = helper_env
  )

  reviewed <- review_test_snapshots(files = "test-plot/", root = root)
  expect_true(reviewed)
  expect_identical(
    state[["path"]],
    normalizePath(root, winslash = "/", mustWork = TRUE)
  )
  expect_identical(state[["files"]], "test-plot/")
})


test_that("review_test_references discovers and filters text candidates", {

  root <- .scenario_test_root()
  on.exit(unlink(root, recursive = TRUE), add = TRUE)
  helper_env <- environment(review_test_references)
  old_review <- get(
    ".scenario_review_snapshots",
    envir    = helper_env,
    inherits = FALSE
  )
  on.exit(assign(
    ".scenario_review_snapshots",
    old_review,
    envir = helper_env
  ), add = TRUE)
  .scenario_write_lines(
    "old",
    file.path(root, "results", "interpret", "output.txt")
  )
  .scenario_write_lines(
    "new",
    file.path(root, "results", "interpret", "output.new.txt")
  )
  .scenario_write_lines(
    "new",
    file.path(root, "results", "marginal_means", "table.new.txt")
  )

  state <- new.env(parent = emptyenv())
  assign(
    ".scenario_review_snapshots",
    function(root, scenarios, types = c("table", "figure"),
             subject = "Scenario") {

      state[["root"]]      <- root
      state[["scenarios"]] <- scenarios
      state[["types"]]     <- types
      state[["subject"]]   <- subject
      return(invisible(data.frame()))
    },
    envir = helper_env
  )

  review_test_references(filter = "interpret", root = root)
  expect_identical(
    state[["root"]],
    normalizePath(root, winslash = "/", mustWork = TRUE)
  )
  expect_identical(state[["scenarios"]], "interpret")
  expect_identical(state[["types"]], "table")
  expect_identical(state[["subject"]], "Test reference")
})


test_that("scenario_text rejects missing baselines when creation is disabled", {

  root <- .scenario_test_root()
  on.exit(unlink(root, recursive = TRUE), add = TRUE)

  scenario_start("unit", root = root, create_missing = FALSE)
  expect_failure(
    scenario_text("missing", "output"),
    "Missing locked scenario text"
  )
  expect_false(file.exists(file.path(
    root, "results", "unit", "missing.txt"
  )))
})


test_that("scenario_text replays captured output when requested", {

  root <- .scenario_test_root()
  on.exit(unlink(root, recursive = TRUE), add = TRUE)

  scenario_start(
    "unit",
    root           = root,
    show_output    = TRUE,
    create_missing = TRUE
  )
  expect_output(
    scenario_text("visible", "interactive output"),
    '[1] "interactive output"',
    fixed = TRUE
  )
})


test_that("scenario_text suppresses evaluation messages", {

  skip_if_not_certification("These maintainer scenario-tooling checks belong to the tooling case.")
  root <- .scenario_test_root()
  on.exit(unlink(root, recursive = TRUE), add = TRUE)
  scenario_start("unit", root = root, create_missing = FALSE)
  .scenario_write_lines(
    '[1] "result"',
    file.path(root, "results", "unit", "quiet.txt")
  )

  expect_no_message(scenario_text("quiet", {
    message("JAGS fitting progress")
    "result"
  }))
  expect_warning(
    scenario_text("quiet", {
      warning("important warning")
      "result"
    }),
    "important warning"
  )
})


test_that("scenario plot evaluation restores base graphics parameters", {

  state <- new.env(parent = emptyenv())
  .with_temp_plot_device({
    state[["before"]] <- graphics::par("mar")
    .scenario_evaluate_plot(quote({
      graphics::par(mar = c(2, 1, 2, 1))
    }), environment())
    state[["after_success"]] <- graphics::par("mar")

    expect_error(
      .scenario_evaluate_plot(quote({
        graphics::par(mar = c(1, 1, 1, 1))
        stop("plot failed")
      }), environment()),
      "plot failed"
    )
    state[["after_error"]] <- graphics::par("mar")
  })

  expect_equal(state[["after_success"]], state[["before"]])
  expect_equal(state[["after_error"]], state[["before"]])
})


test_that("scenario_plot locks interactive plots and seeds each rendering", {

  skip_if_not_certification("These maintainer scenario-tooling checks belong to the tooling case.")
  root <- .scenario_test_root()
  on.exit(unlink(root, recursive = TRUE), add = TRUE)
  helper_env   <- environment(scenario_plot)
  helper_names <- ".scenario_snapshot_context"
  old_helpers <- mget(helper_names, envir = helper_env, inherits = FALSE)
  on.exit(list2env(old_helpers, envir = helper_env), add = TRUE)
  assign(".scenario_snapshot_context", function() NULL, envir = helper_env)
  state <- new.env(parent = emptyenv())
  state[["draws"]] <- 0L
  state[["random"]] <- numeric()
  state[["preview_device"]] <- logical()

  scenario_start(
    "unit",
    root           = root,
    show_output    = TRUE,
    create_missing = TRUE
  )
  .with_temp_plot_device({
    preview_device <- grDevices::dev.cur()
    graphics::plot(1:3, 1:3)
    graphics::par(new = TRUE)
    scenario_plot("mu_BF_comparison", {
      state[["entry_new"]] <- graphics::par("new")
      state[["draws"]] <- state[["draws"]] + 1L
      state[["random"]] <- c(state[["random"]], stats::runif(1L))
      state[["preview_device"]] <- c(
        state[["preview_device"]],
        identical(grDevices::dev.cur(), preview_device)
      )
      graphics::plot(1:3, 1:3)
      graphics::par(new = TRUE)
    })
    state[["exit_new"]] <- graphics::par("new")
  })

  withr::local_seed(1)
  expected_random <- stats::runif(1L)
  expect_identical(state[["draws"]], 2L)
  expect_equal(state[["random"]], rep(expected_random, 2L))
  expect_identical(state[["preview_device"]], c(FALSE, TRUE))
  expect_false(state[["entry_new"]])
  expect_false(state[["exit_new"]])
  expect_true(file.exists(file.path(
    root, "_snaps", "unit", "mu-bf-comparison.svg"
  )))

  .with_temp_plot_device({
    expect_failure(
      scenario_plot("mu_BF_comparison", {
        graphics::plot(1:4, 1:4)
      }),
      "Scenario plot.*changed"
    )
  })
  expect_true(file.exists(file.path(
    root, "_snaps", "unit", "mu-bf-comparison.new.svg"
  )))
  expect_equal(.scenario_current_timings()[c("type", "name")], data.frame(
    type = "plot", name = "mu_BF_comparison"
  ))
})


test_that("scenario_plot delegates plot comparison to vdiffr", {

  skip_if_not_installed("vdiffr")
  skip_if_no_vdiffr_snapshots()
  scenario_start(
    "00-scenario-helpers",
    root           = testthat::test_path(),
    create_missing = TRUE
  )
  .with_temp_plot_device({
    scenario_plot("simple-base-plot", {
      graphics::plot(1:3, 1:3, xlab = "x", ylab = "y")
    })
  })
})


test_that("scenario_agreement_plot validates and supports boundary cases", {

  expect_error(
    scenario_agreement_plot(1:2, 1),
    "same length"
  )
  expect_error(
    scenario_agreement_plot(c(NA_real_, Inf), c(1, 2)),
    "unavailable: no finite"
  )
  expect_warning(
    .with_temp_plot_device({
      scenario_agreement_plot(
        c(1, NA_real_), c(1, 2),
        reference_label = "baseline",
        estimate_label  = "candidate"
      )
    }),
    "1 non-finite reference-estimate pair"
  )
  expect_no_error(
    .with_temp_plot_device({
      scenario_agreement_plot(1, 1)
    })
  )
})


test_that("scenario estimate extractors select named metafor and RoBMA values", {

  local_mocked_s3_method(
    "summary", "scenario_metafor_fit",
    function(object, ...) structure(object, class = "scenario_metafor_summary")
  )
  local_mocked_s3_method(
    "coef", "scenario_metafor_summary",
    function(object, ...) {
      matrix(
        c(0.25, 0.10, 0.05, 0.45,
          0.40, 0.15, 0.10, 0.70),
        nrow = 2L, byrow = TRUE,
        dimnames = list(
          c("intrcpt", "groupB"),
          c("estimate", "se", "ci.lb", "ci.ub")
        )
      )
    }
  )
  metafor_fit <- structure(
    list(
      sigma2   = c(1, 4),
      s.names  = c("study", "study/esid"),
      tau2     = c(9, 16),
      g.levels.f = list(c("a", "b"), as.character(1:3)),
      rho      = c(0.3, 0.4)
    ),
    class = c("scenario_metafor_fit", "rma")
  )

  expect_equal(ex_m(metafor_fit, "mu"), 0.25)
  expect_equal(ex_m(metafor_fit, "intercept", "SE"), 0.10)
  expect_equal(ex_m(metafor_fit, "group[B]", "CI_0.975"), 0.70)
  expect_equal(ex_m(metafor_fit, "sigma[study]"), 1)
  expect_equal(ex_m(metafor_fit, "sigma[total]^2"), 5)
  expect_equal(ex_m(metafor_fit, "tau[b]^2"), 16)
  expect_equal(ex_m(metafor_fit, "rho[2]"), 0.4)
  expect_error(ex_m(metafor_fit, "sigma"), "ambiguous")
  expect_error(ex_m(metafor_fit, "rho"), "ambiguous")
  expect_true(is.na(ex_m(metafor_fit, "sigma[missing]")))
  expect_equal(
    ex_m(metafor_fit, c("mu", study_sd = "sigma[study]", absent = "gamma")),
    c(mu = 0.25, study_sd = 1, absent = NA_real_)
  )

  local_mocked_s3_method(
    "summary", "scenario_robma_fit",
    function(object, ...) data.frame(
      component = c("location", "random"),
      parameter = c("intercept", "tau_total"),
      Mean       = c(0.30, 0.50),
      SD         = c(0.08, 0.12),
      CI_0.025   = c(0.14, 0.28),
      CI_0.975   = c(0.46, 0.75)
    )
  )
  helper_env <- environment(ex_r)
  had_local_summary_heterogeneity <- exists(
    "summary_heterogeneity",
    envir    = helper_env,
    inherits = FALSE
  )
  if (had_local_summary_heterogeneity) {
    old_summary_heterogeneity <- get(
      "summary_heterogeneity",
      envir    = helper_env,
      inherits = FALSE
    )
  }
  on.exit({
    if (had_local_summary_heterogeneity) {
      assign(
        "summary_heterogeneity",
        old_summary_heterogeneity,
        envir = helper_env
      )
    } else {
      rm("summary_heterogeneity", envir = helper_env)
    }
  }, add = TRUE)
  assign(
    "summary_heterogeneity",
    function(fit, ...) {

      if (inherits(fit, "scenario_robma_single_fit")) {
        return(data.frame(
          component = c("study", "study"),
          parameter = c("tau", "tau2"),
          Mean       = c(0.25, 0.0625),
          Median     = c(0.24, 0.0576)
        ))
      }
      data.frame(
        component = c("study", "observation", "total"),
        parameter = c("tau", "tau", "tau2_total"),
        Mean       = c(0.20, 0.40, 0.20),
        Median     = c(0.18, 0.38, 0.19)
      )
    },
    envir = helper_env
  )
  robma_fit <- structure(list(), class = c("scenario_robma_fit", "brma"))

  expect_equal(ex_r(robma_fit, "mu"), 0.30)
  expect_equal(ex_r(robma_fit, "intercept", statistic = "SD"), 0.08)
  expect_equal(ex_r(robma_fit, "tau", "study"), 0.20)
  expect_equal(ex_r(robma_fit, "tau", "study", "Median"), 0.18)
  expect_equal(ex_r(robma_fit, "tau2_total"), 0.20)
  expect_error(ex_r(robma_fit, "tau"), "ambiguous")
  expect_true(is.na(ex_r(robma_fit, "missing")))
  expect_equal(
    ex_r(
      robma_fit,
      c(mu = "mu", study = "tau", observation = "tau", absent = "missing"),
      component = c(NA, "study", "observation", NA)
    ),
    c(mu = 0.30, study = 0.20, observation = 0.40, absent = NA_real_)
  )

  local_mocked_s3_method(
    "summary", "scenario_robma_single_fit",
    function(object, ...) data.frame(
      component = "location",
      parameter = "intercept",
      Mean       = 0.35
    )
  )
  robma_single_fit <- structure(list(), class = c("scenario_robma_single_fit", "brma"))
  expect_equal(
    ex_r(
      robma_single_fit,
      c(total = "tau", study = "tau", observation = "tau"),
      component = c(NA, "study", "observation")
    ),
    c(total = 0.25, study = 0.25, observation = NA_real_)
  )
  expect_equal(
    ex_r(
      robma_single_fit,
      c(study = "tau", observation = "tau", total = "tau"),
      component = c("study", "observation", "study")
    ),
    c(study = 0.25, observation = NA_real_, total = 0.25)
  )
  expect_error(ex_r(robma_single_fit, "tau", statistic = "SD"), "Statistic")

  local_mocked_s3_method(
    "summary", "scenario_robma_mu_fit",
    function(object, ...) data.frame(
      component = "common",
      parameter = "mu",
      Mean       = 0.35
    )
  )
  robma_mu_fit <- structure(list(), class = c("scenario_robma_mu_fit", "brma"))
  expect_equal(ex_r(robma_mu_fit, "intercept"), 0.35)

  expect_equal(
    ex(
      robma_fit,
      c(mu = "mu", study = "tau", observation = "tau", absent = "missing"),
      component = c(NA, "study", "observation", NA)
    ),
    c(mu = 0.30, study = 0.20, observation = 0.40, absent = NA_real_)
  )
  expect_equal(
    ex(list(metafor = metafor_fit, RoBMA = robma_fit), "mu"),
    c(metafor = 0.25, RoBMA = 0.30)
  )
  expect_equal(
    ex(
      list(metafor = metafor_fit, RoBMA = robma_fit),
      c(mu = "mu", absent = "missing")
    ),
    data.frame(
      mu = c(0.25, 0.30), absent = c(NA_real_, NA_real_),
      row.names = c("metafor", "RoBMA")
    )
  )
  expect_error(ex(robma_fit, "tau"), "ambiguous")
  expect_error(ex(robma_fit, "intercept", statistic = "missing"), "Statistic")
  expect_error(ex(1, "mu"), "metafor model")
})


test_that("scenario RoBMA selectors use the tau I/O vocabulary", {

  scenario_dir <- testthat::test_path("..", "scenarios")
  paths <- list.files(
    scenario_dir,
    pattern    = "^test-.*\\.R$",
    full.names = TRUE
  )
  skip_if(length(paths) == 0L, "Maintainer scenario sources are not installed.")
  lines <- unlist(lapply(paths, readLines, warn = FALSE), use.names = FALSE)
  lines <- sub(
    'scenario_plot\\("(?:sd_common|cor)"',
    'scenario_plot("<stable-artifact>"',
    lines
  )
  deprecated <- grepl(
    '"(?:sd|var|cor)"|"[^"\\r\\n]*(?:sd_total|var_total|sd_common|var_common|var_prop|sd_mult|var_mult|: sd|cor\\(|cor =)[^"\\r\\n]*"',
    lines,
    perl = TRUE
  )

  expect_false(
    any(deprecated),
    info = paste(lines[deprecated], collapse = "\n")
  )
})


test_that("ex_p selects stable pooled-effect comparison statistics", {

  # the helper reads the summary table of the pooled result (as.data.frame() of
  # a brma_samples object returns its draws)
  local_mocked_s3_method(
    "pooled_effect", "scenario_pooled_fit",
    function(object, ...) structure(list(), class = "scenario_pooled_result")
  )
  local_mocked_s3_method(
    "summary", "scenario_pooled_result",
    function(object, ...) data.frame(
      component = "location",
      parameter = "mu",
      Mean      = 0.30,
      Median    = 0.29,
      CI_0.025  = 0.14,
      CI_0.975  = 0.46,
      PI_0.025  = -0.20,
      PI_0.975  = 0.80
    )
  )
  fit <- structure(list(), class = "scenario_pooled_fit")

  expect_equal(
    ex_p(fit),
    data.frame(
      mu        = c(0.30, 0.14, 0.46, -0.20, 0.80),
      row.names = c("pred", "ci.lb", "ci.ub", "pi.lb", "pi.ub")
    )
  )
})


test_that("plot_marginal_diagnostics compares the shared marginal targets", {

  state <- new.env(parent = emptyenv())
  state[["plots"]] <- list()

  local_mocked_s3_method(
    "residuals", "scenario_diagnostic_fit",
    function(object, ...) {

      state[[paste0("residual_args_", object[["role"]])]] <- list(...)
      return(object[["offset"]] + c(1, 2))
    }
  )
  local_mocked_s3_method(
    "rstandard", "scenario_diagnostic_fit",
    function(model, ...) {

      state[[paste0("rstandard_args_", model[["role"]])]] <- list(...)
      if (inherits(model, "brma")) {
        warning("expected diagnostic warning")
      }
      return(list(z = model[["offset"]] + c(3, 4)))
    }
  )
  local_mocked_s3_method(
    "hatvalues", "scenario_diagnostic_fit",
    function(model, ...) {

      state[[paste0("hatvalues_called_", model[["role"]])]] <- TRUE
      if (inherits(model, "brma")) {
        warning("expected diagnostic warning")
      }
      return(model[["offset"]] + c(5, 6))
    }
  )
  local_mocked_s3_method(
    "cooks.distance", "scenario_diagnostic_fit",
    function(model, ...) {

      state[[paste0("cooks_called_", model[["role"]])]] <- TRUE
      return(model[["offset"]] + c(7, 8))
    }
  )
  local_mocked_s3_method(
    "dfbetas", "scenario_diagnostic_fit",
    function(model, ...) {

      state[[paste0("dfbetas_called_", model[["role"]])]] <- TRUE
      return(matrix(model[["offset"]] + c(9, 10), ncol = 1L))
    }
  )

  helper_env <- environment(plot_marginal_diagnostics)
  old_agreement_plot <- get(
    "scenario_agreement_plot",
    envir    = helper_env,
    inherits = FALSE
  )
  on.exit(assign(
    "scenario_agreement_plot",
    old_agreement_plot,
    envir = helper_env
  ), add = TRUE)
  assign(
    "scenario_agreement_plot",
    function(reference, estimate, main = "", reference_label = "metafor",
             estimate_label = "RoBMA", ...) {

      state[["plots"]][[main]] <- list(
        reference       = reference,
        estimate        = estimate,
        reference_label = reference_label,
        estimate_label  = estimate_label
      )
      return(invisible(NULL))
    },
    envir = helper_env
  )

  # Keep raw Cook's distances even when the reference has more than one coefficient.
  reference <- structure(
    list(role = "reference", offset = 0, p = 2),
    class = "scenario_diagnostic_fit"
  )
  estimate <- structure(
    list(role = "estimate", offset = 10),
    class = c("scenario_diagnostic_fit", "brma")
  )
  expect_no_warning(.with_temp_plot_device({
    value <- plot_marginal_diagnostics(reference, estimate)
    state[["mfrow"]] <- graphics::par("mfrow")
  }))

  expect_null(value)
  expect_identical(
    names(state[["plots"]]),
    c("Residuals", "Rstandard", "Hat values", "Cooks distance", "DFBETAS")
  )
  expected_estimate <- list(
    Residuals        = c(1, 2),
    Rstandard        = c(3, 4),
    `Hat values`     = c(5, 6),
    `Cooks distance` = c(7, 8),
    DFBETAS          = matrix(c(9, 10), ncol = 1L)
  )
  expected_reference <- expected_estimate
  expect_equal(
    lapply(state[["plots"]], `[[`, "reference"),
    expected_reference
  )
  expect_equal(
    lapply(state[["plots"]], `[[`, "estimate"),
    lapply(expected_estimate, function(x) x + 10)
  )
  expect_identical(
    state[["residual_args_estimate"]],
    list(type = "outcome", conditioning_depth = "marginal")
  )
  expect_identical(
    state[["rstandard_args_estimate"]],
    list(conditioning_depth = "marginal")
  )
  expect_identical(state[["mfrow"]], c(3L, 2L))

  state[["plots"]] <- list()
  reference_brma <- structure(
    list(role = "reference_brma", offset = 20),
    class = c("scenario_diagnostic_fit", "brma")
  )
  expect_no_warning(.with_temp_plot_device(
    plot_marginal_diagnostics(
      reference_brma,
      estimate,
      reference_label = "marg",
      estimate_label  = "cond"
    )
  ))
  expect_identical(
    state[["residual_args_reference_brma"]],
    list(type = "outcome", conditioning_depth = "marginal")
  )
  expect_identical(
    state[["rstandard_args_reference_brma"]],
    list(conditioning_depth = "marginal")
  )
  expect_equal(
    lapply(state[["plots"]], `[[`, "reference"),
    lapply(expected_estimate, function(x) x + 20)
  )
  expect_identical(
    unique(vapply(state[["plots"]], `[[`, character(1), "reference_label")),
    "marg"
  )
  expect_identical(
    unique(vapply(state[["plots"]], `[[`, character(1), "estimate_label")),
    "cond"
  )

  state[["plots"]] <- list()
  selection_reference <- structure(
    list(role = "selection_reference", offset = 30),
    class = c("scenario_diagnostic_fit", "bselmodel", "brma")
  )
  selection_estimate <- structure(
    list(role = "selection_estimate", offset = 40),
    class = c("scenario_diagnostic_fit", "bselmodel", "brma")
  )
  expect_no_warning(.with_temp_plot_device({
    plot_marginal_diagnostics(selection_reference, selection_estimate)
    state[["selection_mfrow"]] <- graphics::par("mfrow")
  }))
  expect_identical(names(state[["plots"]]), c("Residuals", "DFBETAS"))
  expect_null(state[["rstandard_args_selection_reference"]])
  expect_null(state[["rstandard_args_selection_estimate"]])
  expect_null(state[["hatvalues_called_selection_reference"]])
  expect_null(state[["hatvalues_called_selection_estimate"]])
  expect_null(state[["cooks_called_selection_reference"]])
  expect_null(state[["cooks_called_selection_estimate"]])
  expect_true(state[["dfbetas_called_selection_reference"]])
  expect_true(state[["dfbetas_called_selection_estimate"]])
  expect_identical(state[["selection_mfrow"]], c(1L, 2L))
})


test_that("scenario orphan audit reports only unreferenced locked output", {

  root <- .scenario_test_root()
  on.exit(unlink(root, recursive = TRUE), add = TRUE)
  scenario_file <- file.path(root, "test-example.R")
  .scenario_write_lines(c(
    "values <- matrix(1)",
    "values[, 1]",
    'scenario_text("kept-text", 1)',
    'scenario_plot("kept-plot", plot(1))'
  ), scenario_file)

  .scenario_write_lines(
    "kept",
    file.path(root, "results", "example", "kept-text.txt")
  )
  .scenario_write_lines(
    "candidate",
    file.path(root, "results", "example", "kept-text.new.txt")
  )
  .scenario_write_lines(
    "orphan",
    file.path(root, "results", "example", "orphan-text.txt")
  )
  .scenario_write_lines(
    "kept",
    file.path(root, "_snaps", "example", "kept-plot.svg")
  )
  .scenario_write_lines(
    "orphan",
    file.path(root, "_snaps", "example", "orphan-plot.svg")
  )

  orphans <- expect_message(
    .scenario_report_orphans(scenario_file),
    "orphan-plot[.]svg"
  )
  expect_equal(
    orphans,
    c(
      "_snaps/example/orphan-plot.svg",
      "results/example/orphan-text.txt"
    )
  )
})


test_that("test_scenario filters scenario names and forwards run controls", {

  root <- .scenario_test_root()
  on.exit(unlink(root, recursive = TRUE), add = TRUE)
  scenario_root <- file.path(root, "tests", "scenarios")
  dir.create(scenario_root, recursive = TRUE)
  .scenario_write_lines("", file.path(scenario_root, "test-alpha.R"))
  .scenario_write_lines("", file.path(scenario_root, "test-beta.R"))

  helper_env <- environment(test_scenario)
  old_test_files <- get(
    ".scenario_test_files",
    envir    = helper_env,
    inherits = FALSE
  )
  old_review <- get(
    "review_scenario_snapshots",
    envir    = helper_env,
    inherits = FALSE
  )
  on.exit(assign(".scenario_test_files", old_test_files, envir = helper_env),
          add = TRUE)
  on.exit(assign(
    "review_scenario_snapshots",
    old_review,
    envir = helper_env
  ), add = TRUE)
  state <- new.env(parent = emptyenv())
  state[["paths"]]  <- list()
  state[["refit"]]  <- character()
  state[["update"]] <- character()
  state[["update_timings"]] <- character()
  state[["runner"]] <- character()
  state[["reporter"]] <- character()
  state[["stop_on_failure"]] <- logical()
  state[["review"]] <- character()
  assign(
    ".scenario_test_files",
    function(paths, reporter, stop_on_failure) {

      state[["paths"]][[length(state[["paths"]]) + 1L]] <- basename(paths)
      state[["refit"]] <- c(
        state[["refit"]],
        Sys.getenv("ROBMA_SCENARIO_REFIT")
      )
      state[["update"]] <- c(
        state[["update"]],
        Sys.getenv("ROBMA_SCENARIO_UPDATE")
      )
      state[["update_timings"]] <- c(
        state[["update_timings"]],
        Sys.getenv("ROBMA_SCENARIO_UPDATE_TIMINGS")
      )
      state[["runner"]] <- c(
        state[["runner"]],
        Sys.getenv("ROBMA_SCENARIO_RUNNER")
      )
      state[["reporter"]] <- c(state[["reporter"]], reporter)
      state[["stop_on_failure"]] <- c(
        state[["stop_on_failure"]],
        stop_on_failure
      )
      return(invisible(list()))
    },
    envir = helper_env
  )
  assign(
    "review_scenario_snapshots",
    function(filter = NULL, root = NULL) {

      last_run <- get(
        "last_scenario_run", envir = .scenario_state, inherits = FALSE
      )
      state[["review"]] <- c(
        state[["review"]],
        paste(
          basename(last_run[["root"]]),
          paste(last_run[["scenarios"]], collapse = ","),
          sep = ":"
        )
      )
      return(invisible(data.frame()))
    },
    envir = helper_env
  )

  expect_message(
    test_scenario(
      filter         = "alpha|beta",
      refit          = TRUE,
      update         = FALSE,
      update_timings = TRUE,
      load_package   = FALSE,
      root           = scenario_root
    ),
    "Running 2 scenarios"
  )
  expect_identical(
    state[["paths"]],
    list(c("test-alpha.R", "test-beta.R"))
  )
  expect_identical(state[["refit"]], "TRUE")
  expect_identical(state[["update"]], "FALSE")
  expect_identical(state[["update_timings"]], "TRUE")
  expect_identical(state[["runner"]], "TRUE")
  expect_identical(state[["reporter"]], "progress")
  expect_identical(state[["stop_on_failure"]], FALSE)
  expect_identical(state[["review"]], "scenarios:alpha,beta")

  assign(
    ".scenario_test_files",
    function(paths, reporter, stop_on_failure) {

      stop("scenario stopped", call. = FALSE)
    },
    envir = helper_env
  )
  expect_error(
    test_scenario(
      filter       = "beta",
      load_package = FALSE,
      root         = scenario_root
    ),
    "scenario stopped"
  )
  expect_identical(
    state[["review"]],
    c("scenarios:alpha,beta", "scenarios:beta")
  )

  expect_error(
    test_scenario(
      filter       = "missing",
      load_package = FALSE,
      root         = scenario_root
    ),
    "No scenarios matched"
  )
})


test_that("selected scenario files share one reporter lifecycle", {

  root <- .scenario_test_root()
  on.exit(unlink(root, recursive = TRUE), add = TRUE)
  .scenario_write_lines(
    "testthat::test_that(\"alpha\", testthat::succeed())",
    file.path(root, "test-alpha.R")
  )
  .scenario_write_lines(
    "testthat::test_that(\"beta\", testthat::succeed())",
    file.path(root, "test-beta.R")
  )
  paths <- stats::setNames(
    file.path(root, c("test-alpha.R", "test-beta.R")),
    c("alpha", "beta")
  )
  helper_env   <- environment(.scenario_test_files)
  old_finalize <- get(
    ".scenario_finalize_timing", envir = helper_env, inherits = FALSE
  )
  old_orphans  <- get(
    ".scenario_report_orphans", envir = helper_env, inherits = FALSE
  )
  on.exit(assign(
    ".scenario_finalize_timing", old_finalize, envir = helper_env
  ), add = TRUE)
  on.exit(assign(
    ".scenario_report_orphans", old_orphans, envir = helper_env
  ), add = TRUE)
  finalized <- character()
  orphans   <- character()
  assign(
    ".scenario_finalize_timing",
    function(scenario, allow_update, completed = TRUE) {

      finalized <<- c(finalized, paste(scenario, allow_update, sep = ":"))
      return(invisible(NULL))
    },
    envir = helper_env
  )
  assign(
    ".scenario_report_orphans",
    function(path) {

      orphans <<- c(orphans, basename(path))
      return(invisible(character()))
    },
    envir = helper_env
  )

  output <- capture.output(.scenario_test_files(
    paths,
    reporter        = "progress",
    stop_on_failure = FALSE
  ))

  expect_equal(sum(grepl("Results", output, fixed = TRUE)), 1L)
  expect_true(any(grepl("alpha", output, fixed = TRUE)))
  expect_true(any(grepl("beta", output, fixed = TRUE)))
  expect_identical(finalized, c("alpha:TRUE", "beta:TRUE"))
  expect_identical(orphans, c("test-alpha.R", "test-beta.R"))
})


.scenario_test_bytes <- function(path) {

  return(readBin(path, what = "raw", n = file.size(path)))
}


# Run the scenario files as the plural runner does, with testthat's cleanup of
# unannounced snapshots enabled (it is skipped on CI) and without the timing
# and orphan bookkeeping, which needs real scenarios.
.scenario_test_run_files <- function(paths) {

  helper_env   <- environment(.scenario_test_files)
  old_finalize <- get(
    ".scenario_finalize_timing", envir = helper_env, inherits = FALSE
  )
  old_orphans  <- get(
    ".scenario_report_orphans", envir = helper_env, inherits = FALSE
  )
  old_ci       <- Sys.getenv("CI", unset = NA_character_)
  on.exit({
    assign(".scenario_finalize_timing", old_finalize, envir = helper_env)
    assign(".scenario_report_orphans", old_orphans, envir = helper_env)
    if (is.na(old_ci)) {
      Sys.unsetenv("CI")
    } else {
      Sys.setenv(CI = old_ci)
    }
  }, add = TRUE)
  assign(
    ".scenario_finalize_timing",
    function(scenario, allow_update, completed = TRUE) invisible(NULL),
    envir = helper_env
  )
  assign(
    ".scenario_report_orphans",
    function(path) invisible(character()),
    envir = helper_env
  )
  Sys.setenv(CI = "false")

  result   <- NULL
  messages <- testthat::capture_messages(capture.output(
    result <- .scenario_test_files(
      paths,
      reporter        = "progress",
      stop_on_failure = FALSE
    )
  ))
  kept <- grep(
    "^Locked scenario snapshots not reached in this run were kept:",
    messages,
    value = TRUE
  )

  return(list(
    results = as.data.frame(result),
    kept    = if (length(kept) == 0L) {
      character()
    } else {
      sub("^- ", "", strsplit(sub("\n$", "", kept), "\n")[[1L]][-1L])
    }
  ))
}


test_that("locked snapshot guard restores only the files a run removed", {

  root <- .scenario_test_root()
  on.exit(unlink(root, recursive = TRUE), add = TRUE)
  snapshots <- file.path(root, "_snaps")
  write_snapshot <- function(file, text) {

    .scenario_write_lines(text, file.path(snapshots, file))
  }
  write_snapshot("alpha/kept.svg", "kept")
  write_snapshot("alpha/rewritten.svg", "old")
  write_snapshot("alpha/removed.svg", "removed")
  write_snapshot("alpha/stale.new.svg", "candidate")
  write_snapshot("beta/removed.svg", "removed too")
  removed_bytes <- list(
    alpha = .scenario_test_bytes(file.path(snapshots, "alpha", "removed.svg")),
    beta  = .scenario_test_bytes(file.path(snapshots, "beta", "removed.svg"))
  )

  restore <- .scenario_keep_locked_snapshots(root)
  # What testthat's cleanup does to files nothing announced, plus an accepted
  # update of a reached figure.
  unlink(file.path(snapshots, "alpha", "removed.svg"))
  unlink(file.path(snapshots, "alpha", "stale.new.svg"))
  unlink(file.path(snapshots, "beta"), recursive = TRUE)
  write_snapshot("alpha/rewritten.svg", "new")

  messages <- testthat::capture_messages(restored <- restore())

  expect_identical(restored, c("alpha/removed.svg", "beta/removed.svg"))
  expect_length(messages, 1L)
  expect_identical(
    strsplit(sub("\n$", "", messages), "\n")[[1L]],
    c(
      "Locked scenario snapshots not reached in this run were kept:",
      "- alpha/removed.svg",
      "- beta/removed.svg"
    )
  )
  expect_identical(
    .scenario_test_bytes(file.path(snapshots, "alpha", "removed.svg")),
    removed_bytes[["alpha"]]
  )
  expect_identical(
    .scenario_test_bytes(file.path(snapshots, "beta", "removed.svg")),
    removed_bytes[["beta"]]
  )
  expect_false(file.exists(file.path(snapshots, "alpha", "stale.new.svg")))
  expect_identical(
    readLines(file.path(snapshots, "alpha", "rewritten.svg"), warn = FALSE),
    "new"
  )
  expect_identical(
    readLines(file.path(snapshots, "alpha", "kept.svg"), warn = FALSE),
    "kept"
  )

  # The guard acts once, and a root without snapshots needs no restoring.
  unlink(file.path(snapshots, "alpha", "kept.svg"))
  expect_no_message(expect_identical(restore(), character()))
  expect_false(file.exists(file.path(snapshots, "alpha", "kept.svg")))
  expect_no_message(expect_identical(
    .scenario_keep_locked_snapshots(file.path(root, "empty"))(),
    character()
  ))
})


test_that("scenario runs keep locked snapshots after a block stops early", {

  root <- .scenario_test_root()
  on.exit(unlink(root, recursive = TRUE), add = TRUE)
  .scenario_write_lines(
    c(
      "testthat::test_that(\"alpha\", {",
      "  stop(\"stops before its figure\")",
      "})"
    ),
    file.path(root, "test-alpha.R")
  )
  .scenario_write_lines(
    "testthat::test_that(\"beta\", testthat::succeed())",
    file.path(root, "test-beta.R")
  )
  paths <- stats::setNames(
    file.path(root, c("test-alpha.R", "test-beta.R")),
    c("alpha", "beta")
  )
  # The orphan is no longer referenced by its scenario; "retired" has no
  # scenario file left. Neither is deleted by a run.
  locked <- c(
    "alpha/figure.svg", "alpha/orphan.svg", "beta/figure.svg",
    "retired/figure.svg"
  )
  for (file in locked) {
    .scenario_write_lines(
      c("<svg>", file, as.character(runif(3))),
      file.path(root, "_snaps", file)
    )
  }
  expected <- lapply(
    file.path(root, "_snaps", locked), .scenario_test_bytes
  )

  run <- .scenario_test_run_files(paths)

  expect_true(any(run[["results"]][["error"]]))
  expect_setequal(run[["kept"]], locked)
  for (i in seq_along(locked)) {
    path <- file.path(root, "_snaps", locked[[i]])
    expect_true(file.exists(path), info = locked[[i]])
    expect_identical(.scenario_test_bytes(path), expected[[i]])
  }
})


test_that("scenario runs keep locked figures and still write candidates", {

  skip_if_not_certification("These maintainer scenario-tooling checks belong to the tooling case.")
  skip_if_not_installed("vdiffr")
  root <- .scenario_test_root()
  on.exit(unlink(root, recursive = TRUE), add = TRUE)
  scenario_line <- function(name) {

    paste0("scenario_start(\"", name, "\", root = ", deparse(root), ")")
  }
  .scenario_write_lines(
    c(
      scenario_line("alpha"),
      "testthat::test_that(\"alpha\", {",
      "  stop(\"stops before its figure\")",
      "  scenario_plot(\"figure\", graphics::plot(1:3, 1:3))",
      "})"
    ),
    file.path(root, "test-alpha.R")
  )
  .scenario_write_lines(
    c(
      scenario_line("beta"),
      "testthat::test_that(\"beta\", {",
      "  scenario_plot(\"figure\", graphics::plot(1:4, 1:4))",
      "})"
    ),
    file.path(root, "test-beta.R")
  )
  paths <- stats::setNames(
    file.path(root, c("test-alpha.R", "test-beta.R")),
    c("alpha", "beta")
  )
  locked <- c("alpha/figure.svg", "alpha/orphan.svg", "beta/figure.svg")
  for (file in locked) {
    dir.create(
      dirname(file.path(root, "_snaps", file)),
      recursive = TRUE, showWarnings = FALSE
    )
    .write_canonical_svg(
      function() graphics::plot(1:3, 1:3),
      file.path(root, "_snaps", file),
      "figure"
    )
  }
  expected <- lapply(
    file.path(root, "_snaps", locked), .scenario_test_bytes
  )

  run <- .scenario_test_run_files(paths)

  # alpha stopped before its figure; beta reached a changed one.
  expect_identical(
    sort(unique(run[["results"]][["file"]][run[["results"]][["error"]]])),
    "test-alpha.R"
  )
  expect_true(any(run[["results"]][["failed"]] > 0L))
  expect_setequal(run[["kept"]], c("alpha/figure.svg", "alpha/orphan.svg"))
  for (i in seq_along(locked)) {
    path <- file.path(root, "_snaps", locked[[i]])
    expect_true(file.exists(path), info = locked[[i]])
    expect_identical(.scenario_test_bytes(path), expected[[i]])
  }
  candidate <- file.path(root, "_snaps", "beta", "figure.new.svg")
  expect_true(file.exists(candidate))
  expect_false(identical(.scenario_test_bytes(candidate), expected[[3L]]))
})
