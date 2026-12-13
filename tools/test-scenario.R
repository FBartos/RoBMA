#!/usr/bin/env Rscript

args       <- commandArgs(trailingOnly = TRUE)
regenerate <- "--regenerate" %in% args
refit      <- regenerate || "--refit" %in% args
update     <- regenerate || "--update" %in% args
update_timings <- "--update-timings" %in% args
list_only  <- "--list" %in% args
installed  <- "--installed" %in% args
requested  <- setdiff(
  args,
  c("--regenerate", "--refit", "--update", "--update-timings", "--list", "--installed")
)

cmd      <- commandArgs(trailingOnly = FALSE)
file_arg <- grep("^--file=", cmd, value = TRUE)
script_path <- if (length(file_arg) > 0L) {
  sub("^--file=", "", file_arg[[length(file_arg)]])
} else {
  file.path("tools", "test-scenario.R")
}
project_root <- normalizePath(file.path(dirname(script_path), ".."), mustWork = TRUE)
scenario_dir <- file.path(project_root, "tests", "scenarios")
source(file.path(scenario_dir, "helper-scenarios.R"))

scenario_files <- .scenario_list_files(scenario_dir)
scenario_names <- names(scenario_files)

if (list_only) {
  if (length(scenario_names) == 0L) {
    message("No scenarios are defined.")
  } else {
    writeLines(scenario_names)
  }
  quit(save = "no", status = 0L)
}

if (length(requested) == 0L) {
  stop(
    "Specify a scenario name or 'all'. Use --list to list available scenarios.",
    call. = FALSE
  )
}
if (identical(requested, "all")) {
  requested <- scenario_names
}
if (length(requested) == 0L) {
  stop("No scenarios are defined.", call. = FALSE)
}

missing <- setdiff(requested, scenario_names)
if (length(missing) > 0L) {
  stop(
    "Unknown scenario: ", paste(missing, collapse = ", "),
    ". Available scenarios: ", paste(scenario_names, collapse = ", "),
    call. = FALSE
  )
}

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
Sys.setenv(
  AGENT                             = "1",
  NOT_CRAN                          = "true",
  ROBMA_SCENARIO_REGENERATE         = if (regenerate) "TRUE" else "FALSE",
  ROBMA_SCENARIO_REFIT              = if (refit) "TRUE" else "FALSE",
  ROBMA_SCENARIO_UPDATE             = if (update) "TRUE" else "FALSE",
  ROBMA_SCENARIO_UPDATE_TIMINGS     = if (update_timings) "TRUE" else "FALSE",
  ROBMA_SCENARIO_RUNNER             = "TRUE"
)

setwd(project_root)
if (installed) {
  # Exercise the exact same installed implementation in the main session
  # and PSOCK workers, including the native modules.
  for (pkg in c("BayesTools", "RoBMA")) {
    path <- find.package(pkg)
    message("Using installed ", pkg, " ", utils::packageVersion(pkg), " in ", path)
  }
  expected <- read.dcf(file.path(project_root, "DESCRIPTION"))[1L, "Version"]
  if (utils::packageVersion("RoBMA") != expected) {
    stop("Install this RoBMA revision before running its scenarios.", call. = FALSE)
  }
  library(RoBMA)
} else {
  # Load the release-flag DLL, not pkgbuild's default -O0 debug build: the
  # timings this runner records are meant to describe the package users install.
  source(file.path(project_root, "tools", "optimized-dll.R"))
  preparation <- ensure_optimized_dll(project_root, quiet = TRUE)
  pkgload::load_all(project_root, quiet = TRUE, compile = FALSE,
                   helpers = FALSE, debug = FALSE)
  message("Scenario package build: ",
          if (identical(preparation, "debug")) "debug opt-out" else "release",
          " (", preparation, ").")
}

restore_snapshots <- .scenario_keep_locked_snapshots(scenario_dir)
tryCatch(
  for (name in requested) {
    path      <- scenario_files[match(name, scenario_names)]
    completed <- FALSE
    allow_update <- FALSE
    message("Running scenario '", name, "'.")
    tryCatch(
      {
        result <- testthat::test_file(
          path,
          reporter        = "llm",
          package         = "RoBMA",
          load_package    = "none",
          stop_on_failure = TRUE
        )
        completed <- .scenario_results_complete(result)
        results <- as.data.frame(result)
        allow_update <- !any(results[["failed"]] > 0L | results[["error"]])
        result
      },
      finally = {
        .scenario_finalize_timing(name, allow_update = allow_update,
                                  completed = completed)
        .scenario_report_orphans(path)
      }
    )
  },
  finally = restore_snapshots()
)
