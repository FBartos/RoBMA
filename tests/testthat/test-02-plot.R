context("Prior and posterior plots")

# Load common test helpers
source(testthat::test_path("common-functions.R"))
source(testthat::test_path("helper-test-matrix.R"))
source(testthat::test_path("helper-visuals.R"))
source(testthat::test_path("helper-iwmde.R"))

test_that("plot.brma clears stale posterior density before qCMDE attach", {

  samples <- list(mu = stats::rnorm(20))
  density <- BayesTools::posterior_density_attribute(
    x              = seq(-1, 1, length.out = 5),
    y              = rep(.5, 5),
    method         = "q_grid_cmde",
    density_method = "qCMDE"
  )
  BayesTools::posterior_metadata(samples[["mu"]], "posterior_density") <- density
  BayesTools::posterior_metadata(
    samples[["mu"]],
    "posterior_densities"
  ) <- list(mu = density)

  samples <- .plot_brma_clear_posterior_density(
    samples          = samples,
    sample_parameter = "mu"
  )

  expect_null(BayesTools::posterior_metadata(samples[["mu"]], "posterior_density"))
  expect_null(BayesTools::posterior_metadata(samples[["mu"]], "posterior_densities"))
})


# Record the estimator and renderer inputs without replacing the public
# plot with a mock result. The detached payload must carry the actual grid.
.capture_density_plot <- function(fit, ..., estimator = NULL) {

  renderer <- .draw_plot_posterior
  if (is.null(estimator)) estimator <- .iwmde_estimate
  estimates <- list()
  data <- dots <- NULL
  plot <- testthat::with_mocked_bindings(
    plot(fit, ..., plot_type = "ggplot"),
    .iwmde_estimate = function(..., parameter_spec = NULL, metadata = NULL) {
      result <- estimator(..., parameter_spec = parameter_spec, metadata = metadata)
      estimates[[length(estimates) + 1L]] <<- list(
        target = parameter_spec, metadata = metadata, density = result$posterior_density
      )
      result
    },
    .draw_plot_posterior = function(payload, plot_type, ...) {
      data <<- payload
      dots <<- list(...)
      renderer(payload, plot_type, ...)
    },
    .package = "RoBMA"
  )
  expect_s3_class(plot, "ggplot")
  expect_false(is.null(data))
  list(plot = plot, data = data, dots = dots, estimates = estimates)
}

.expect_estimated_layers <- function(captured, method) {

  expected <- if (method == "qCMDE") "q_grid_cmde" else "iwmde"
  expect_identical(captured$data$method, method)
  expect_gt(length(captured$estimates), 0L)
  expect_length(captured$estimates, length(captured$data$layers))
  for (i in seq_along(captured$estimates)) {
    record <- captured$estimates[[i]]
    layer <- captured$data$layers[[i]]
    density <- record$density
    expect_identical(density$status, "ok")
    expect_identical(density$density_method, method)
    expect_identical(density$method, expected)
    expect_true(all(is.finite(density$x)))
    expect_true(all(is.finite(density$y)))
    expect_equal(layer$posterior$curve$x, as.numeric(density$x))
    expect_equal(layer$posterior$curve$y, as.numeric(density$y))
  }
}

test_that("plot.brma qCMDE supports marginalized random SDs", {

  fit_name <- "brma.mv_block_mvn_random"
  if (!fit_name %in% list_fits(validate = FALSE, active_only = TRUE)) {
    skip(paste0("Raw cached fit unavailable for the active profile: ", fit_name))
  }
  fit <- try(load_fit(fit_name, validate = FALSE), silent = TRUE)
  if (inherits(fit, "try-error")) {
    skip(paste0("Raw cached fit unavailable: ", fit_name))
  }

  warnings <- list()
  captured <- withCallingHandlers(
    .capture_density_plot(fit, parameter = "mu", density_method = "qCMDE",
                          density_control = list(n_points = 20, samples = 20)),
    RoBMA_density_plot_warning = function(w) {
      warnings[[length(warnings) + 1L]] <<- w
      invokeRestart("muffleWarning")
    }
  )
  .expect_estimated_layers(captured, "qCMDE")
  messages <- vapply(warnings, conditionMessage, character(1))
  expect_true(any(grepl("20 estimator rows", messages, fixed = TRUE)))
  expect_identical(messages, captured$data$layers[[1L]]$posterior$warnings)
})

# list cached fits lazily
skip_if_no_fits()
fit_names <- list_fits()
fits      <- lazy_fits(fit_names, validate = FALSE)


test_that("plot.brma uses parameter x-axis labels by default", {

  temp_fit <- fits[["bcg_meta-analysis"]]

  x_label <- function(plot) {

    return(plot$scales$get_scales("x")$name)
  }

  expect_identical(
    x_label(plot(temp_fit, "mu", plot_type = "ggplot")),
    "Effect Size"
  )
  expect_identical(
    x_label(plot(temp_fit, "tau", plot_type = "ggplot")),
    "Heterogeneity"
  )
  expect_identical(
    x_label(plot(temp_fit, "mu", plot_type = "ggplot", xlab = "Custom Label")),
    "Custom Label"
  )
})


test_that("plot.brma transforms coefficients and heterogeneity intercepts", {

  skip_if_missing_fits(c("bcg_meta-regression", "bangertdrowns2004_location-scale"))
  curve <- BayesTools::posterior_curve
  observed <- NULL
  testthat::local_mocked_bindings(
    posterior_curve = function(..., transformation = NULL) {
      observed <<- transformation
      curve(..., transformation = transformation)
    },
    .package = "BayesTools"
  )
  for (case in list(
    list("bcg_meta-regression", "ablat", "mods", "EXP", "mu_ablat", "Effect Size: ablat (risk ratio)"),
    list("bangertdrowns2004_location-scale", "ni100", "scale", "EXP", "log_tau_ni100",
         "Heterogeneity: ni100 (multiplicative scale)"),
    list("bangertdrowns2004_location-scale", "intercept", "scale", "LOG", "log_tau_intercept",
         "Heterogeneity (log scale)")
  )) {
    observed <- NULL
    captured <- .capture_density_plot(fits[[case[[1]]]], parameter = case[[2]], component = case[[3]],
      transform = case[[4]], standardized_coefficients = case[[4]] == "LOG")
    expect_identical(captured$data$parameter, case[[5]])
    expect_identical(captured$data$transform, case[[4]])
    expect_identical(captured$data$label, case[[6]])
    expect_identical(ggplot2::get_labs(captured$plot)$x, case[[6]])
    if (case[[4]] == "EXP") {
      expect_equal(observed$fun(c(0, log(2))), c(1, 2))
      expect_equal(observed$jac(c(0, log(2))), c(1, 2))
      expect_true(all(captured$data$layers[[1]]$posterior$curve$x > 0))
    } else {
      expect_equal(observed$fun(c(.5, 1, 2)), log(c(.5, 1, 2)))
      expect_equal(observed$jac(c(.5, 1, 2)), c(2, 1, .5))
    }
  }
})

test_that("plot.brma limits parameter-specific transformations", {

  skip_if_missing_fits(c("bcg_meta-analysis", "bcg_meta-regression"))

  expect_error(
    plot(
      fits[["bcg_meta-regression"]],
      parameter      = "ablat",
      component      = "mods",
      output_measure = "OR"
    ),
    "output_measure"
  )
  expect_error(
    plot(
      fits[["bcg_meta-regression"]],
      parameter = "ablat",
      component = "mods",
      transform = "LOG"
    ),
    "positive heterogeneity intercepts"
  )
  expect_error(
    plot(fits[["bcg_meta-analysis"]], parameter = "tau", transform = "EXP"),
    "meta-regression coefficients"
  )
  expect_error(
    plot(fits[["bcg_meta-analysis"]], parameter = "mu", transform = "LOG"),
    "positive heterogeneity intercepts"
  )
  expect_error(
    plot(fits[["bcg_meta-analysis"]], parameter = "tau", transform = "LOG"),
    "positive heterogeneity intercepts"
  )
})


test_that("plot.brma component disambiguates shared location-scale terms", {

  skip_if_missing_fits("dat.lehmann2018_RoBMA_3lvl_mods_scale")
  fit <- fits[["dat.lehmann2018_RoBMA_3lvl_mods_scale"]]
  expect_error(plot(fit, parameter = "Preregistered", plot_type = "ggplot"), "ambiguous")
  for (component in c("scale", "mods", "location")) {
    captured <- .capture_density_plot(fit, parameter = "Preregistered", component = component)
    expected <- if (component == "scale") "log_tau_Preregistered" else "mu_Preregistered"
    expect_identical(captured$data$parameter, expected)
    expect_true(all(vapply(captured$data$layers, function(layer) startsWith(layer$name, expected), logical(1))))
  }
})

test_that("default location-scale plots and diagnostics retain the selected quantity", {

  skip_if_missing_fits("bangertdrowns2004_location-scale")
  fit <- fits[["bangertdrowns2004_location-scale"]]
  default <- plot(fit, plot_type = "ggplot")
  explicit <- plot(fit, component = "mods", plot_type = "ggplot")
  expect_equal(ggplot2::ggplot_build(default)$data,
    ggplot2::ggplot_build(explicit)$data)
  trace <- plot_diagnostic(fit, type = "trace", plot_type = "ggplot")
  explicit_trace <- plot_diagnostic(fit, component = "mods",
    type = "trace", plot_type = "ggplot")
  expect_equal(ggplot2::ggplot_build(trace)$data,
    ggplot2::ggplot_build(explicit_trace)$data)
  expect_error(lines(fit, parameter = "intercept", plot_type = "ggplot"),
    class = "BayesTools_parameter_ambiguous")
})


test_that("lines.brma forwards posterior overlays", {

  captured <- NULL
  testthat::local_mocked_bindings(
    plot_posterior = function(samples, parameter, ...) {
      captured <<- list(samples = samples, parameter = parameter, dots = list(...))
      return(structure(list(), class = "mock_plot"))
    },
    .package = "BayesTools"
  )

  out <- lines(
    fits[["bcg_meta-analysis"]],
    parameter = "mu",
    plot_type = "ggplot",
    col = "green"
  )

  expect_s3_class(out, "mock_plot")
  expect_equal(captured[["parameter"]], "mu")
  expect_true(captured[["dots"]][["add"]])
  expect_false(captured[["dots"]][["prior"]])
  expect_equal(captured[["dots"]][["plot_type"]], "ggplot")
  expect_equal(captured[["dots"]][["col"]], "green")

  expect_error(
    lines(fits[["bcg_meta-analysis"]], parameter = "mu", prior = TRUE),
    "posterior densities only"
  )
})

test_that("plot.brma forwards secondary probability-axis controls", {

  captured <- .capture_density_plot(fits[["bcg_meta-analysis"]], parameter = "mu",
    ylim = c(0, 12.5), ylim2 = c(0, 1), ylab2 = "Probability mass")
  expect_equal(captured$dots$ylim, c(0, 12.5))
  expect_equal(captured$dots$ylim2, c(0, 1))
  expect_identical(captured$dots$ylab2, "Probability mass")
})

test_that("plot.brma uses KDE by default", {

  fit <- fits[["bcg_meta-analysis"]]
  captured <- .capture_density_plot(fit, parameter = "mu")
  expect_identical(captured$data$method, "KDE")
  expect_length(captured$estimates, 0L)
  reference <- stats::density(as.numeric(coda::as.mcmc(fit$fit)[, "mu"]), n = 1000L)
  expect_equal(captured$data$layers[[1L]]$posterior$curve$x, reference$x)
  expect_equal(captured$data$layers[[1L]]$posterior$curve$y, reference$y)
})

test_that("plot.brma retains the requested qCMDE and IWMDE grids", {

  for (method in c("qCMDE", "IWMDE")) {
    captured <- .capture_density_plot(
      fits[["bcg_meta-analysis"]], parameter = "mu", density_method = method,
      density_control = list(n_points = 20, samples = if (method == "qCMDE") 20 else 50),
      estimator = .mock_iwmde_estimate_success()
    )
    .expect_estimated_layers(captured, method)
    expect_identical(captured$data$parameter, "mu")
    expect_identical(captured$estimates[[1L]]$density$diagnostics$estimator,
                     if (method == "qCMDE") "q_grid_cmde" else "iwmde")
  }
})

test_that("plot.brma fails closed when an explicit estimator is rejected", {

  testthat::local_mocked_bindings(
    .iwmde_estimate = function(...) {

      return(list(
        diagnostics = list(density = list(
          status = "unsupported",
          reason = "sentinel diagnostic rejection"
        )),
        posterior_density = NULL
      ))
    },
    .package = "RoBMA"
  )

  expect_error(
    plot(
      fits[["bcg_meta-analysis"]],
      parameter       = "mu",
      plot_type       = "ggplot",
      density_method  = "qCMDE",
      density_control = list(n_points = 20, samples = 20)
    ),
    "^qCMDE density for 'mu' was unavailable: sentinel diagnostic rejection\\.$"
  )
})


test_that("plot.brma uses exact fitted and original-scale coefficient targets", {

  fit <- fits[["bcg_meta-regression"]]
  draws <- as.numeric(coda::as.mcmc(fit$fit)[, "mu_year"])
  scale <- BayesTools::JAGS_formula_design(fit$fit, "mu")$formula_scale$mu_year$sd
  for (standardized in c(TRUE, FALSE)) {
    captured <- .capture_density_plot(
      fit, parameter_mods = "year", standardized_coefficients = standardized,
      density_method = "qCMDE", density_control = list(n_points = 20, samples = 20),
      estimator = .mock_iwmde_estimate_success()
    )
    .expect_estimated_layers(captured, "qCMDE")
    estimate <- captured$estimates[[1L]]
    if (standardized) {
      expect_null(estimate$density$diagnostics$plot_scale_transform)
      expect_lte(max(abs(estimate$density$x)), max(abs(draws)) + .05)
      expect_equal(range(estimate$density$x), range(draws), tolerance = 1e-12)
    } else {
      expect_identical(estimate$target$type, "linear")
      expect_equal(range(estimate$density$x), range(draws / scale), tolerance = 1e-12)
    }
  }
})

.expect_factor_grids <- function(captured, method) {
  .expect_estimated_layers(captured, method)
  expect_length(captured$data$levels, length(captured$estimates))
  for (i in seq_along(captured$estimates)) {
    record <- captured$estimates[[i]]
    layer <- captured$data$layers[[i]]
    expect_identical(record$metadata$level, captured$data$levels[[i]])
    expect_identical(record$metadata$parameter, layer$name)
    expect_identical(record$target[["conditional"]], layer$posterior$event)
  }
}

test_that("plot.brma uses precomputed qCMDE/IWMDE densities for factor terms", {

  skip_if_missing_fits("bcg_meta-regression2")
  for (method in c("qCMDE", "IWMDE")) {
    for (standardized in c(FALSE, TRUE)) {
      expect_no_warning(captured <- .capture_density_plot(
        fits[["bcg_meta-regression2"]], parameter_mods = "alloc",
        density_method = method, standardized_coefficients = standardized,
        density_control = list(n_points = 20, samples = if (method == "qCMDE") 20L else 50L),
        estimator = .mock_iwmde_estimate_success()
      ))
      expect_identical(captured$data$levels, c("random", "systematic"))
      expect_false("alternate" %in% captured$data$levels)
      .expect_factor_grids(captured, method)
    }
  }
})

test_that("single-column factor density estimates and plotted draws share the same event", {

  skip_if_missing_fits("dat.lehmann2018_RoBMA_mods")
  fit <- fits[["dat.lehmann2018_RoBMA_mods"]]
  catalog <- BayesTools::parameter_catalog(fit$fit, apply_modifiers = FALSE)
  for (method in c("qCMDE", "IWMDE")) {
    for (conditional in c(FALSE, TRUE)) {
      expect_no_warning(captured <- .capture_density_plot(
        fit, parameter_mods = "Preregistered", conditional = conditional, density_method = method,
        density_control = list(n_points = 20, samples = if (method == "qCMDE") 20L else 50L),
        estimator = .mock_iwmde_estimate_success()
      ))
      .expect_factor_grids(captured, method)
      for (layer in captured$data$layers) {
        selection <- BayesTools::parameter_catalog_resolve(catalog, layer$name, namespace = "mu")
        event <- BayesTools::parameter_gate_states(fit$fit, selection)$event
        expect_identical(layer$posterior$event, if (conditional) "mu_Preregistered" else NULL)
        expect_equal(layer$posterior$retained_rows, if (conditional) sum(event) else length(event))
      }
    }
  }
})

test_that("plot.brma forwards fitted-scale densities under BayesTools aliases", {

  terms <- c(
    "bcg_meta-regression3b" = "alloc:year",
    "bcg_meta-regression4" = "alloc:year_before1969",
    "dat.lehmann2018_RoBMA_mods2" = "Preregistered:Gender"
  )
  skip_if_missing_fits(names(terms))
  for (name in names(terms)) {
    expect_no_warning(captured <- .capture_density_plot(
      fits[[name]], parameter_mods = terms[[name]], standardized_coefficients = TRUE,
      density_method = "qCMDE", density_control = list(n_points = 20, samples = 20),
      estimator = .mock_iwmde_estimate_success()
    ))
    .expect_factor_grids(captured, "qCMDE")
  }
})

test_that("plot.brma drops qCMDE density when sample scales differ", {

  posterior_density <- list(
    x           = seq(-1, 1, length.out = 20),
    y           = stats::dnorm(seq(-1, 1, length.out = 20)),
    diagnostics = list()
  )

  out <- .plot_brma_align_iwmde_density(
    posterior_density = posterior_density,
    raw_samples       = seq(-1, 1, length.out = 20),
    plotted_samples   = seq(-1, 1, length.out = 20)^2
  )

  expect_null(out)
})


test_that("plot.brma forwards attached qCMDE density for PET and PEESE parameters", {

  skip_if_missing_fits(c("dat.lehmann2018-PET", "dat.lehmann2018-PEESE"))

  for (case in list(
    list(fit = "dat.lehmann2018-PET", parameter = "PET"),
    list(fit = "dat.lehmann2018-PEESE", parameter = "PEESE")
  )) {
    captured <- NULL
    .local_mock_iwmde_estimate_success()
    testthat::local_mocked_bindings(
      plot_posterior = function(samples, parameter, ...) {
        captured <<- list(samples = samples, parameter = parameter, dots = list(...))
        return(structure(list(), class = "mock_plot"))
      },
      .package = "BayesTools"
    )

    out <- plot(
      load_fit(case[["fit"]], validate = FALSE),
      parameter         = case[["parameter"]],
      plot_type         = "ggplot",
      density_method    = "qCMDE",
      density_control   = list(n_points = 20, samples = 20)
    )

    expect_identical(captured[["parameter"]], case[["parameter"]])
    expect_true(case[["parameter"]] %in% names(captured[["samples"]]))
    posterior_density <- BayesTools::posterior_metadata(
      captured[["samples"]][[case[["parameter"]]]],
      "posterior_density"
    )

    expect_s3_class(out, "mock_plot")
    expect_equal(captured[["dots"]][["density_method"]], "precomputed")
    expect_equal(posterior_density[["status"]], "ok")
    expect_equal(posterior_density[["density_method"]], "qCMDE")
  }
})


test_that("Prior and posterior distributions for brma.norm models", {

  ### simple meta-analysis ----
  name <- "bcg_meta-analysis"
  temp_fit <- fits[[name]]

  ### effect size
  expect_vdiffr_snapshot(paste0(name, "-mu_baseplot_pp_no_prior"), function() plot(temp_fit, "mu", prior = FALSE))
  expect_vdiffr_snapshot(paste0(name, "-mu_ggplot_pp_no_prior"), plot(temp_fit, "mu", prior = FALSE, plot_type = "ggplot"))
  expect_vdiffr_snapshot(paste0(name, "-mu_baseplot_pp_prior"), function() plot(temp_fit, "mu", prior = TRUE))
  expect_vdiffr_snapshot(paste0(name, "-mu_ggplot_pp_prior"), plot(temp_fit, "mu", prior = TRUE, plot_type = "ggplot"))

  # change range
  expect_vdiffr_snapshot(paste0(name, "-mu_baseplot_pp_range"), function() plot(temp_fit, "mu", prior = TRUE, xlim = c(-1, 1), ylim = c(0, 5)))
  expect_vdiffr_snapshot(paste0(name, "-mu_ggplot_pp_range"), plot(temp_fit, "mu", prior = TRUE, plot_type = "ggplot", xlim = c(-1, 1), ylim = c(0, 5)))

  # change aesthetics
  expect_vdiffr_snapshot(paste0(name, "-mu_baseplot_pp_aesthetics"), function() plot(temp_fit, "mu", prior = TRUE, lwd = 3, lty = 3, col = "blue", dots_prior = list(lwd = 3, lty = 1, col = "red")))
  expect_vdiffr_snapshot(paste0(name, "-mu_ggplot_pp_aesthetics"), plot(temp_fit, "mu", prior = TRUE, plot_type = "ggplot", lwd = 2, lty = 3, col = "blue", dots_prior = list(lwd = 3, lty = 1, col = "red")))

  ### heterogeneity
  expect_vdiffr_snapshot(paste0(name, "-tau_baseplot_tau_pp_prior"), function() plot(temp_fit, "tau", prior = TRUE))
  expect_vdiffr_snapshot(paste0(name, "-tau_ggplot_pp_prior"), plot(temp_fit, "tau", prior = TRUE, plot_type = "ggplot"))

  ### meta-regression (continuous)
  name <- "bcg_meta-regression"
  temp_fit <- fits[[name]]

  expect_vdiffr_snapshot(paste0(name, "-mu_baseplot_orig"), function() plot(temp_fit, "mu", prior = TRUE))
  expect_vdiffr_snapshot(paste0(name, "-mu_baseplot_std"), function() plot(temp_fit, "mu", prior = TRUE, standardized_coefficients = TRUE))

  expect_vdiffr_snapshot(paste0(name, "-reg_baseplot_orig"), function() plot(temp_fit, parameter_mods = "year", prior = TRUE))
  expect_vdiffr_snapshot(paste0(name, "-reg_baseplot_std"), function() plot(temp_fit, parameter_mods = "year", prior = TRUE, standardized_coefficients = TRUE))

  ### meta-regression (categorical: dummy)
  name <- "bcg_meta-regression2"
  temp_fit <- fits[[name]]

  expect_vdiffr_snapshot(paste0(name, "-reg_baseplot_orig"), function() plot(temp_fit, parameter_mods = "alloc", prior = TRUE))
  expect_vdiffr_snapshot(paste0(name, "-reg_baseplot_std"), function() plot(temp_fit, parameter_mods = "alloc", prior = TRUE, standardized_coefficients = TRUE))

  ### meta-regression (categorical: meandif)
  name <- "bcg_meta-regression2b"
  temp_fit <- fits[[name]]

  expect_vdiffr_snapshot(paste0(name, "-reg_baseplot_orig"), function() plot(temp_fit, parameter_mods = "alloc", prior = TRUE))
  expect_vdiffr_snapshot(paste0(name, "-reg_baseplot_std"), function() plot(temp_fit, parameter_mods = "alloc", prior = TRUE, standardized_coefficients = TRUE))

  ### meta-regression with interactions (categorical: dummy)
  name <- "bcg_meta-regression3"
  temp_fit <- fits[[name]]

  expect_vdiffr_snapshot(paste0(name, "-reg0_baseplot_orig"), function() plot(temp_fit, parameter_mods = "intercept", prior = TRUE))
  expect_vdiffr_snapshot(paste0(name, "-reg0_baseplot_std"), function() plot(temp_fit, parameter_mods = "intercept", prior = TRUE, standardized_coefficients = TRUE))
  expect_vdiffr_snapshot(paste0(name, "-reg1_baseplot_orig"), function() plot(temp_fit, parameter_mods = "alloc", prior = TRUE))
  expect_vdiffr_snapshot(paste0(name, "-reg1_baseplot_std"), function() plot(temp_fit, parameter_mods = "alloc", prior = TRUE, standardized_coefficients = TRUE))
  expect_vdiffr_snapshot(paste0(name, "-reg2_baseplot_orig"), function() plot(temp_fit, parameter_mods = "year", prior = TRUE))
  expect_vdiffr_snapshot(paste0(name, "-reg2_baseplot_std"), function() plot(temp_fit, parameter_mods = "year", prior = TRUE, standardized_coefficients = TRUE))
  expect_vdiffr_snapshot(paste0(name, "-reg3_baseplot_orig"), function() plot(temp_fit, parameter_mods = "alloc:year", prior = TRUE))
  expect_vdiffr_snapshot(paste0(name, "-reg3_baseplot_std"), function() plot(temp_fit, parameter_mods = "alloc:year", prior = TRUE, standardized_coefficients = TRUE))

  ### meta-regression with interactions (categorical: meandif)
  name <- "bcg_meta-regression3b"
  temp_fit <- fits[[name]]

  expect_vdiffr_snapshot(paste0(name, "-reg0_baseplot_orig"), function() plot(temp_fit, parameter_mods = "intercept", prior = TRUE))
  expect_vdiffr_snapshot(paste0(name, "-reg0_baseplot_std"), function() plot(temp_fit, parameter_mods = "intercept", prior = TRUE, standardized_coefficients = TRUE))
  expect_vdiffr_snapshot(paste0(name, "-reg1_baseplot_orig"), function() plot(temp_fit, parameter_mods = "alloc", prior = TRUE))
  expect_vdiffr_snapshot(paste0(name, "-reg1_baseplot_std"), function() plot(temp_fit, parameter_mods = "alloc", prior = TRUE, standardized_coefficients = TRUE))
  expect_vdiffr_snapshot(paste0(name, "-reg2_baseplot_orig"), function() plot(temp_fit, parameter_mods = "year", prior = TRUE))
  expect_vdiffr_snapshot(paste0(name, "-reg2_baseplot_std"), function() plot(temp_fit, parameter_mods = "year", prior = TRUE, standardized_coefficients = TRUE))
  expect_vdiffr_snapshot(paste0(name, "-reg3_baseplot_orig"), function() plot(temp_fit, parameter_mods = "alloc:year", prior = TRUE))
  expect_vdiffr_snapshot(paste0(name, "-reg3_baseplot_std"), function() plot(temp_fit, parameter_mods = "alloc:year", prior = TRUE, standardized_coefficients = TRUE))

  ### location-scale model
  name <- "bangertdrowns2004_location-scale"
  temp_fit <- fits[[name]]

  expect_vdiffr_snapshot(paste0(name, "-scale0_baseplot_orig"), function() plot(temp_fit, parameter_scale = "intercept", prior = TRUE))
  expect_vdiffr_snapshot(paste0(name, "-scale0_baseplot_std"), function() plot(temp_fit, parameter_scale = "intercept", prior = TRUE, standardized_coefficients = TRUE))
  expect_vdiffr_snapshot(paste0(name, "-scale1_baseplot_orig"), function() plot(temp_fit, parameter_scale = "ni100", prior = TRUE))
  expect_vdiffr_snapshot(paste0(name, "-scale1_baseplot_std"), function() plot(temp_fit, parameter_scale = "ni100", prior = TRUE, standardized_coefficients = TRUE))

  ### between-study heterogeneity and multilevel models
  name <- "konstantopoulos2011_3lvl"
  temp_fit <- fits[[name]]

  expect_vdiffr_snapshot(paste0(name, "-rho_baseplot"), function() plot(temp_fit, parameter = "rho", prior = TRUE))
  expect_vdiffr_snapshot(paste0(name, "-tau_baseplot"), function() plot(temp_fit, parameter = "tau", prior = TRUE))
})

test_that("Transformed effect-size plots render", {

  name     <- "bcg_meta-analysis"
  temp_fit <- fits[[name]]

  .with_temp_plot_device(
    expect_silent(plot(temp_fit, "mu", transform = "EXP", plot_type = "base"))
  )
  expect_true(.is_ggplot(
    plot(temp_fit, "mu", transform = "EXP", plot_type = "ggplot")
  ))
})

test_that("Prior and posterior plots transform effect-size axis", {

  skip_if_not_full_visuals("Effect-size transform snapshots are visual-gallery coverage.")

  name     <- "bcg_meta-analysis"
  temp_fit <- fits[[name]]

  expect_vdiffr_snapshot(paste0(name, "-mu_transform_exp_comparison"), function() {
    oldpar <- graphics::par(no.readonly = TRUE)
    on.exit(graphics::par(mfrow = oldpar[["mfrow"]], mar = oldpar[["mar"]]))
    par(mfrow = c(1, 2), mar = c(4, 4, 2, 1))
    plot(temp_fit, "mu", plot_type = "base", main = "log RR")
    plot(temp_fit, "mu", transform = "EXP", plot_type = "base", main = "RR")
  })
})

test_that("Prior and posterior distributions for bPET / bPEESE objects", {

  skip_if_not_full_visuals("PET/PEESE prior-posterior snapshots are visual-gallery coverage.")

  ### PET model
  name <- "dat.lehmann2018-PET"
  temp_fit <- fits[[name]]
  set.seed(1)

  # no prior
  expect_vdiffr_snapshot("baseplot_pp_PETPEESE_no_prior", function() plot_pet_peese(temp_fit, prior = FALSE))
  expect_vdiffr_snapshot("ggplot_pp_PETPEESE_no_prior", plot_pet_peese(temp_fit, prior = FALSE, plot_type = "ggplot"))

  # change range
  expect_vdiffr_snapshot("baseplot_pp_PETPEESE_range", function() plot_pet_peese(temp_fit, prior = TRUE, xlim = c(0, 0.5), ylim = c(-3, 3)))
  expect_vdiffr_snapshot("ggplot_pp_PETPEESE_range", plot_pet_peese(temp_fit, prior = TRUE, plot_type = "ggplot", xlim = c(0, 0.5), ylim = c(-3, 3)))

  # change aesthetics
  expect_vdiffr_snapshot("baseplot_pp_PETPEESE_aesthetics", function() plot_pet_peese(temp_fit, prior = TRUE, lwd = 3, lty = 3, col = "blue", col.fill = scales::alpha("blue", 0.20),
                                                                                          dots_prior = list(lwd = 3, lty = 1, col = "red", col.fill = scales::alpha("red", 0.20))))
  expect_vdiffr_snapshot("ggplot_pp_PETPEESE_aesthetics", plot_pet_peese(temp_fit, prior = TRUE, plot_type = "ggplot", lwd = 2, lty = 3, col = "blue", col.fill = scales::alpha("blue", 0.20),
                                                                             dots_prior = list(lwd = 3, lty = 1, col = "red", col.fill = scales::alpha("red", 0.20))))

})

test_that("Prior and posterior distributions for bselmodel objects", {

  skip_if_not_full_visuals("Selection prior-posterior snapshots are visual-gallery coverage.")


  ### weight function
  name <- "dat.lehmann2018-3PSM"
  temp_fit <- fits[[name]]
  set.seed(1)

  # no prior
  expect_vdiffr_snapshot("baseplot_pp_weightfunction_no_prior", function() plot_weightfunction(temp_fit, prior = FALSE))
  expect_vdiffr_snapshot("ggplot_pp_weightfunction_no_prior", plot_weightfunction(temp_fit, prior = FALSE, plot_type = "ggplot"))

  # change range
  expect_vdiffr_snapshot("baseplot_pp_weightfunction_range", function() plot_weightfunction(temp_fit, prior = TRUE, rescale_p_values = FALSE))
  expect_vdiffr_snapshot("ggplot_pp_weightfunction_range", plot_weightfunction(temp_fit, prior = TRUE, plot_type = "ggplot", rescale_p_values = FALSE))

  # change aesthetics
  expect_vdiffr_snapshot("baseplot_pp_weightfunction_aesthetics", function() plot_weightfunction(temp_fit, prior = TRUE, lwd = 3, lty = 3, col = "blue", col.fill = scales::alpha("blue", 0.20),
                                                                                                      dots_prior = list(lwd = 3, lty = 1, col = "red", col.fill = scales::alpha("red", 0.20))))
  expect_vdiffr_snapshot("ggplot_pp_weightfunction_aesthetics", plot_weightfunction(temp_fit, prior = TRUE, plot_type = "ggplot", lwd = 2, lty = 3, col = "blue", col.fill = scales::alpha("blue", 0.20),
                                                                                         dots_prior = list(lwd = 3, lty = 1, col = "red", col.fill = scales::alpha("red", 0.20))))

})

test_that("Weightfunction plot supports observed p-value rug", {

  name <- "dat.lehmann2018-3PSM"
  skip_if_missing_fits(name)

  .with_temp_plot_device(
    expect_silent(plot_weightfunction(fits[[name]], show_data = TRUE))
  )
  expect_true(.is_ggplot(
    plot_weightfunction(
      fits[[name]],
      show_data = TRUE,
      plot_type = "ggplot",
      dots_data = list(color = "red", alpha = .5, linewidth = .4, rug_side = "top")
    )
  ))
  expect_silent(
    plot_weightfunction(
      fits[[name]],
      show_data        = TRUE,
      rescale_p_values = FALSE,
      dots_data        = list(col = "blue", lwd = 1, side = "bottom")
    )
  )

  rug_plot <- plot_weightfunction(
    fits[[name]],
    show_data        = TRUE,
    plot_type        = "ggplot",
    rescale_p_values = FALSE
  )
  rug_data <- ggplot_geom_layer_data(rug_plot, "GeomRug")

  expect_equal(
    rug_data[["p"]],
    .weightfunction_observed_p_values(fits[[name]]),
    tolerance = sqrt(.Machine$double.eps)
  )
})

test_that("Prior and posterior distributions for BMA.norm objects", {

  skip_if_not_full_visuals("BMA prior-posterior snapshots are visual-gallery coverage.")

  name <- "dat.lehmann2018_BMA.norm_mods"
  temp_fit <- fits[[name]]
  set.seed(1)

  # effect
  expect_vdiffr_snapshot(paste0(name, "-mu_baseplot_pp_no_prior"), function() plot(temp_fit, "mu", prior = FALSE))
  expect_vdiffr_snapshot(paste0(name, "-mu_ggplot_pp_no_prior"), plot(temp_fit, "mu", prior = FALSE, plot_type = "ggplot"))
  expect_vdiffr_snapshot(paste0(name, "-mu_baseplot_pp_prior"), function() plot(temp_fit, "mu", prior = TRUE))
  expect_vdiffr_snapshot(paste0(name, "-mu_ggplot_pp_prior"), plot(temp_fit, "mu", prior = TRUE, plot_type = "ggplot"))

  # moderation
  expect_vdiffr_snapshot(paste0(name, "-mods_ggplot_pp_no_prior"), plot(temp_fit, parameter_mods = "Preregistered", prior = FALSE, plot_type = "ggplot"))
  expect_vdiffr_snapshot(paste0(name, "-mods_ggplot_pp_prior"), plot(temp_fit, parameter_mods = "Preregistered", prior = TRUE, plot_type = "ggplot"))

  # heterogeneity
  expect_vdiffr_snapshot(paste0(name, "-tau_baseplot_pp_no_prior"), function() plot(temp_fit, "tau", prior = FALSE))
  expect_vdiffr_snapshot(paste0(name, "-tau_baseplot_pp_prior"), function() plot(temp_fit, "tau", prior = TRUE))

})

test_that("Prior and posterior distributions for RoBMA objects", {

  skip_if_not_full_visuals("RoBMA prior-posterior snapshots are visual-gallery coverage.")

  name <- "dat.lehmann2018_RoBMA_3lvl_mods_scale"
  temp_fit <- fits[[name]]
  set.seed(1)

  # effect
  expect_vdiffr_snapshot(paste0(name, "-mu_baseplot_pp_no_prior"), function() plot(temp_fit, "mu", prior = FALSE))
  expect_vdiffr_snapshot(paste0(name, "-mu_baseplot_pp_prior"), function() plot(temp_fit, "mu", prior = TRUE))

  # moderation
  expect_vdiffr_snapshot(paste0(name, "-mu_ggplot_pp_no_prior"), plot(temp_fit, parameter_mods = "Preregistered", prior = FALSE, plot_type = "ggplot"))
  expect_vdiffr_snapshot(paste0(name, "-mu_ggplot_pp_prior"), plot(temp_fit, parameter_mods = "Preregistered", prior = TRUE, plot_type = "ggplot"))

  # heterogeneity
  expect_vdiffr_snapshot(paste0(name, "-tau_baseplot_pp_no_prior"), function() plot(temp_fit, "tau", prior = TRUE))
  expect_vdiffr_snapshot(paste0(name, "-rho_baseplot_pp_no_prior"), function() plot(temp_fit, "rho", prior = TRUE))

})
