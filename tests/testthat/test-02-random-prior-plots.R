source(testthat::test_path("common-functions.R"))

# plot_prior() and print_prior() of the random-effect selectors of two fitted
# brma.mv models prepared by test-01-plot-prior-random.R: a total SD split by a
# Dirichlet(2, 3) allocation between two named blocks (the declared priors the
# expectations use), and a block whose SD is modelled on the scale. See
# test-00-plot-prior-random.R for the selectors of the other fits.

test_that("random SD, total and share selectors of an allocation show their priors", {

  skip_on_cran()
  fit <- load_fit("plot_prior_random_allocated")
  prior_list <- attr(fit[["fit"]], "prior_list")
  total   <- prior_list[["mu__xRE_ALLOCx_heterogeneity__allocation_sd"]]
  weights <- prior_list[["mu__xRE_ALLOCx_heterogeneity__weight"]]
  alpha   <- weights[["parameters"]][["alpha"]]
  expect_equal(alpha, c(2, 3))

  # a block-less SD is ambiguous between the blocks
  expect_error(plot_prior(fit, "tau"), class = "BayesTools_parameter_ambiguous")
  expect_error(print_prior(fit, "tau"), class = "BayesTools_parameter_ambiguous")

  # the total SD is the declared SD prior
  curve <- .random_prior_curve(plot_prior(fit, "tau_total", plot_type = "ggplot"))
  .expect_random_prior_curve(
    curve, exp(BayesTools::lpdf(total, curve[["x"]])), 1e-8,
    support = unlist(total[["truncation"]])
  )
  printed <- capture.output(returned <- print_prior(fit, "tau_total"))
  expect_identical(returned, total)
  expect_true(all(paste0("  ", print(total, silent = TRUE)) %in% printed))

  # the variance of the total is the square of the declared total SD
  curve <- .random_prior_curve(plot_prior(fit, "tau2_total", plot_type = "ggplot"))
  .expect_random_prior_curve(
    curve,
    exp(BayesTools::lpdf(total, sqrt(curve[["x"]]))) / (2 * sqrt(curve[["x"]])),
    1e-6
  )
  printed <- capture.output(print_prior(fit, "tau2_total"))
  expect_identical(printed[[1L]], "heterogeneity: tau2_total = (heterogeneity: tau_total)^2")
  expect_identical(printed[[2L]], "  heterogeneity: tau_total:")
  expect_true(all(paste0("    ", print(total, silent = TRUE)) %in% printed))

  # the share of the total variance is the Beta marginal of the Dirichlet
  # weights, whose derivation names the declared weights prior
  for (component in 1:2) {
    selector <- c("tau2_prop(Study)", "tau2_prop(Crit)")[[component]]
    curve <- .random_prior_curve(plot_prior(fit, selector, plot_type = "ggplot"))
    expect_gt(nrow(curve), 500L)
    .expect_random_prior_curve(
      curve,
      stats::dbeta(curve[["x"]], alpha[[component]], sum(alpha) - alpha[[component]]),
      1e-6, info = selector
    )
    printed <- capture.output(print_prior(fit, selector))
    expect_match(
      printed[[1L]],
      paste0("w[", component, "], the share of the total variance of allocation 'heterogeneity'"),
      fixed = TRUE
    )
    expect_true(all(paste0("    ", print(weights, silent = TRUE)) %in% printed))
  }

  # the SD of a component is the total SD times sqrt(w[k]): the plotted law
  # reproduces the distribution function of draws simulated from the declared
  # priors, within their Monte Carlo error
  set.seed(1)
  n_draws <- 2e5
  draws   <- abs(stats::rnorm(n_draws, 0, 0.4)) *
    sqrt(stats::rbeta(n_draws, alpha[[1L]], alpha[[2L]]))
  curve   <- ggplot2::ggplot_build(
    plot_prior(fit, "Study: tau", plot_type = "ggplot")
  )[["data"]][[1L]]
  curve   <- curve[is.finite(curve[["y"]]), c("x", "y")]
  curve   <- curve[order(curve[["x"]]), ]
  expect_gt(nrow(curve), 100L)
  cumulative <- c(0, cumsum(
    diff(curve[["x"]]) * (utils::head(curve[["y"]], -1L) + utils::tail(curve[["y"]], -1L)) / 2
  ))
  expect_equal(max(cumulative), 1, tolerance = 5e-3)
  points <- unname(stats::quantile(draws, seq(0.1, 0.9, by = 0.2)))
  from_curve <- stats::approx(curve[["x"]], cumulative, xout = points, ties = "ordered")[["y"]]
  from_draws <- vapply(points, function(point) mean(draws <= point), numeric(1))
  expect_lt(
    max(abs(from_curve - from_draws) / sqrt(from_draws * (1 - from_draws) / n_draws)), 4
  )

  printed <- capture.output(returned <- print_prior(fit, "Study: tau"))
  expect_match(printed[[1L]], "Study: tau = sigma_total * sqrt(w[1])", fixed = TRUE)
  expect_true(all(paste0("    ", print(total, silent = TRUE)) %in% printed))
  expect_true(all(paste0("    ", print(weights, silent = TRUE)) %in% printed))
  printed <- capture.output(print_prior(fit, "Crit: tau2"))
  expect_match(printed[[1L]], "Crit: tau2 = (sigma_total * sqrt(w[2]))^2", fixed = TRUE)
  .with_temp_plot_device(expect_null(plot_prior(fit, "Study: tau")))
})

test_that("the SD of a scale-modelled block keeps resolving to the scale intercept", {

  skip_on_cran()
  fit <- load_fit("plot_prior_random_scale")

  selected <- .select_plot_prior_parameter(
    fit, "tau", NULL, NULL, component = "auto"
  )
  expect_identical(selected[["source"]], "scale")
  expect_identical(selected[["label"]], "log_tau_intercept")
  expect_true(BayesTools::is.prior(selected[["prior"]]))
  printed <- capture.output(print_prior(fit, "tau"))
  expect_identical(printed[[1L]], "log_tau_intercept:")
  .with_temp_plot_device(expect_null(plot_prior(fit, "tau")))
})


test_that("prior plots of random-effect selectors match their reviewed snapshots", {

  skip_on_cran()
  # a declared SD, its variance, and a share of a gated allocation (the prior
  # law with its point masses at 0 and 1 on a second probability axis)
  declared <- load_fit("brma.mv_block_mvn_random")
  gated    <- load_fit("BMA.mv_random_components")

  expect_vdiffr_snapshot("plot_prior_random_sd_base", function() {
    plot_prior(declared, "tau")
  })
  expect_vdiffr_snapshot(
    "plot_prior_random_sd_ggplot",
    plot_prior(declared, "tau", plot_type = "ggplot")
  )
  expect_vdiffr_snapshot("plot_prior_random_tau2_base", function() {
    plot_prior(declared, "tau2")
  })
  expect_vdiffr_snapshot(
    "plot_prior_random_tau2_ggplot",
    plot_prior(declared, "tau2", plot_type = "ggplot")
  )
  expect_vdiffr_snapshot("plot_prior_random_share_base", function() {
    plot_prior(gated, "tau2_prop(study)")
  })
  expect_vdiffr_snapshot(
    "plot_prior_random_share_ggplot",
    plot_prior(gated, "tau2_prop(study)", plot_type = "ggplot")
  )
})


# The original-scale SD of the random slope of a standardized predictor x in
# a default mean-variance allocation is c = 1 / sd(x) times its fitted SD
# (test-01-plot-prior-random.R): its prior law, qCMDE density and point
# hypotheses are those of the fitted SD in units of x. The intercept SD with a
# nonzero predictor mean combines both fitted SDs and keeps its refusals.
.random_slope_ordinates <- function(law, x) {

  vapply(x, function(value) {
    BayesTools::prior_density_ordinate(law, value)[["log_density"]]
  }, numeric(1))
}

.random_slope_selection <- function(fit, parameter, standardized) {

  .brma_random_parameter_select(
    fit, parameter, standardized_coefficients = standardized
  )[["entry"]][["selection"]]
}

test_that("the original-scale prior of an allocated random-slope SD is its fitted law rescaled", {

  skip_on_cran()
  fit   <- load_fit("plot_prior_random_slope")
  scale <- .brma_random_parameter_select(fit, "tau(x)")[["spec"]][["source_scale"]]
  predictor_sd <- attr(fit[["fit"]], "formula_scale", exact = TRUE)[["mu"]][["mu_x"]][["sd"]]
  expect_lt(abs(scale - 1 / predictor_sd), 1e-15)
  expect_gt(abs(scale - 1), .1)

  # the derivation is c times the fitted derivation, with the same sources
  fitted_line <- "sigma_common * sqrt(2 * w[2])"
  rescaled    <- paste(format(scale, digits = 8L), "*", fitted_line, "[fitted]")
  printed <- capture.output(laws <- print_prior(fit, c("tau(x)", "tau2(x)"),
    standardized_coefficients = FALSE))
  expect_identical(printed[[1L]], paste("tau(x) =", rescaled))
  expect_true(paste0("tau2(x) = (", rescaled, ")^2") %in% printed)
  expect_identical(grep(":$", printed, value = TRUE), rep(c("  sigma_common:", "  w:"), 2L))
  printed <- capture.output(print_prior(fit, c("tau(x)", "tau2(x)")))
  expect_identical(printed[[1L]], paste("tau(x) =", fitted_line))
  expect_true(paste0("tau2(x) = (", fitted_line, ")^2") %in% printed)

  for (parameter in c("tau(x)", "tau2(x)")) {
    k <- scale^if (parameter == "tau(x)") 1 else 2
    fitted <- BayesTools::parameter_prior_density(
      fit[["fit"]], .random_slope_selection(fit, parameter, TRUE)
    )
    original <- BayesTools::parameter_prior_density(
      fit[["fit"]], .random_slope_selection(fit, parameter, FALSE)
    )
    # plot_prior() and print_prior() return the same law, and plot(prior =
    # TRUE) overlays it
    expect_identical(laws[[parameter]], original)
    mixed <- .brma_random_parameter_mixed_posterior(fit, parameter)[[1L]]
    expect_identical(BayesTools::posterior_metadata(mixed, "prior_density"), original)

    # ordinates at mapped points: f_original(k y) = f_fitted(y) / k
    y <- seq(.02, 1.5, length.out = 25L)
    expect_lt(max(abs(.random_slope_ordinates(original, k * y) -
      (.random_slope_ordinates(fitted, y) - log(k)))), 1e-10)
    expect_identical(NROW(original[["points"]]), 0L)
    expect_identical(NROW(fitted[["points"]]), 0L)
    # the plotted range follows the rescaled support of the law
    expect_lt(max(abs(range(original[["density"]][["x"]]) -
      k * range(fitted[["density"]][["x"]]))), 1e-12)

    # the drawn curves on mapped ranges
    upper <- max(fitted[["density"]][["x"]])
    curve_fitted <- .random_prior_curve(plot_prior(fit, parameter, plot_type = "ggplot",
      xlim = c(0, upper)))
    curve_original <- .random_prior_curve(plot_prior(fit, parameter, plot_type = "ggplot",
      xlim = k * c(0, upper), standardized_coefficients = FALSE))
    expect_identical(nrow(curve_original), nrow(curve_fitted))
    regular <- curve_fitted[["x"]] > .01 * upper
    expect_lt(max(abs(curve_original[["x"]] - k * curve_fitted[["x"]])), 1e-12)
    expect_lt(max(abs(curve_original[["y"]][regular] - curve_fitted[["y"]][regular] / k)),
      1e-8 * max(curve_fitted[["y"]][regular] / k))
  }

  # plot(prior = TRUE) draws the prior curve on the original scale
  plot <- expect_no_warning(plot(fit, "tau(x)", prior = TRUE, plot_type = "ggplot"))
  layers <- vapply(plot[["layers"]], function(layer) class(layer[["geom"]])[[1L]], character(1))
  expect_identical(unname(layers), c("GeomLine", "GeomLine"))
  .with_temp_plot_device(expect_null(plot_prior(fit, "tau(x)", standardized_coefficients = FALSE)))

  # its ordinates are those of the original-scale law, and the fitted
  # overlay's in other units at matched coordinates
  overlay <- function(standardized, xlim) {
    plot  <- plot(fit, "tau(x)", prior = TRUE, plot_type = "ggplot", xlim = xlim,
      dots_prior = list(col = "red"), standardized_coefficients = standardized)
    built <- ggplot2::ggplot_build(plot)[["data"]]
    prior <- vapply(built, function(layer) all(layer[["colour"]] == "red"), logical(1))
    expect_identical(sum(prior), 1L)
    built[[which(prior)]][, c("x", "y")]
  }
  fitted   <- overlay(TRUE, c(0, 1.5))
  original <- overlay(FALSE, scale * c(0, 1.5))
  expect_gt(nrow(fitted), 100L)
  expect_identical(nrow(original), nrow(fitted))
  expect_lt(max(abs(original[["x"]] - scale * fitted[["x"]])), 1e-12)
  regular <- fitted[["x"]] > .01
  expect_lt(max(abs(original[["y"]][regular] - fitted[["y"]][regular] / scale)),
    1e-8 * max(original[["y"]][regular]))
  expected <- exp(.random_slope_ordinates(laws[["tau(x)"]], original[["x"]][regular]))
  expect_lt(max(abs(original[["y"]][regular] - expected)), 1e-8 * max(expected))
})

# Point hypotheses on the original scale of the allocated slope SD equal the
# fitted ones at v / c, for the SD and its variance.
.expect_random_slope_bf_units <- function(fit, scale, method) {

  log_BF <- function(hypothesis, standardized) {
    attr(hypothesis(fit, hypothesis, density_method = method, seed = 1,
      density_control = if (method == "qCMDE") list(samples = 5000L),
      standardized_coefficients = standardized), "raw_log_BF")
  }
  for (value in c(.1, .3)) {
    fitted_value <- format(value / scale, digits = 17L)
    info <- paste(method, value)
    sd_original <- log_BF(paste0("tau(x) = ", value), FALSE)
    expect_true(is.finite(sd_original), info = info)
    expect_lt(abs(sd_original - log_BF(paste0("tau(x) = ", fitted_value), TRUE)),
      1e-10, label = info)
    var_original <- log_BF(paste0("tau2(x) = ", value^2), FALSE)
    var_fitted   <- log_BF(paste0("tau2(x) = ", format((value / scale)^2, digits = 17L)), TRUE)
    expect_lt(abs(var_original - var_fitted), 1e-10, label = info)
    expect_lt(abs(var_original - sd_original), 1e-10, label = info)
  }
}

test_that("an allocated random-slope SD on the original scale is the fitted target in other units", {

  skip_on_cran()
  fit   <- load_fit("plot_prior_random_slope")
  scale <- .brma_random_parameter_select(fit, "tau(x)")[["spec"]][["source_scale"]]
  BayesTools::hypothesis_cache_clear()
  withr::defer(BayesTools::hypothesis_cache_clear())

  # the target is the fitted SD with the change of units as its display transform
  original <- .brma_random_parameter_density_target(fit, "tau(x)")
  fitted   <- .brma_random_parameter_density_target(fit, "tau(x)", standardized_coefficients = TRUE)
  expect_identical(original[["parameter"]], fitted[["parameter"]])
  expect_identical(original[["parameter_spec"]][names(fitted[["parameter_spec"]])],
    fitted[["parameter_spec"]])
  expect_identical(original[["display_transform"]], list(type = "affine", offset = 0, scale = scale))
  .expect_random_slope_bf_units(fit, scale, "KDE")
})

test_that("qCMDE and IWMDE of an allocated random-slope SD on the original scale are the fitted estimates in other units", {

  skip_if_not_certification("Full-budget qCMDE/IWMDE scale parity belongs to the iwmde-qcmde case.")
  skip_on_cran()
  fit   <- load_fit("plot_prior_random_slope")
  scale <- .brma_random_parameter_select(fit, "tau(x)")[["spec"]][["source_scale"]]
  BayesTools::hypothesis_cache_clear()
  withr::defer(BayesTools::hypothesis_cache_clear())

  # the plotted densities: x_original = c x_fitted, y_original = y_fitted / c
  control <- list(samples = 1000L)
  curve <- function(method, standardized) {
    set.seed(1)
    plot <- plot(fit, "tau(x)", plot_type = "ggplot", density_method = method,
      density_control = control, standardized_coefficients = standardized)
    ggplot2::ggplot_build(plot)[["data"]][[1L]][, c("x", "y")]
  }
  for (method in c("qCMDE", "IWMDE")) {
    curve_original <- curve(method, FALSE)
    curve_fitted   <- curve(method, TRUE)
    expect_gt(nrow(curve_fitted), 50L)
    expect_identical(nrow(curve_original), nrow(curve_fitted))
    expect_lt(max(abs(curve_original[["x"]] - scale * curve_fitted[["x"]])), 1e-12, label = method)
    expect_lt(max(abs(curve_original[["y"]] - curve_fitted[["y"]] / scale)),
      1e-10 * max(curve_fitted[["y"]]), label = method)
  }
  .expect_random_slope_bf_units(fit, scale, "qCMDE")
})

test_that("a rejected original-scale density reports its diagnostics in display units", {

  skip_on_cran()
  BayesTools::hypothesis_cache_clear()
  withr::defer(BayesTools::hypothesis_cache_clear())
  # an allocated slope SD with too few posterior rows, and a declared slope SD
  # with a truncated normalization: rejected the same way on both scales
  cases <- list(
    allocated = list(fit = load_fit("plot_prior_random_slope"),
      control = list(samples = 20L)),
    direct    = list(fit = load_fit("lane_random_correlation_direct"),
      control = list(samples = 20L, normalization_prob = .5))
  )
  for (case in names(cases)) {
    fit       <- cases[[case]][["fit"]]
    transform <- .brma_random_parameter_density_target(fit, "tau(x)")[["display_transform"]]
    scale     <- transform[["scale"]]
    expect_identical(transform[["type"]], "affine", info = case)
    expect_gt(abs(scale - 1), .1)
    errors <- lapply(c(original = FALSE, fitted = TRUE), function(standardized) {
      set.seed(1)
      tryCatch(plot(fit, "tau(x)", plot_type = "ggplot", density_method = "IWMDE",
        density_control = cases[[case]][["control"]], standardized_coefficients = standardized),
        RoBMA_density_plot_error = identity)
    })
    expect_s3_class(errors[["original"]], "RoBMA_density_plot_error")
    expect_s3_class(errors[["fitted"]], "RoBMA_density_plot_error")
    expect_identical(conditionMessage(errors[["original"]]), conditionMessage(errors[["fitted"]]))
    original <- errors[["original"]][["density_diagnostics"]][["parameter"]]
    fitted   <- errors[["fitted"]][["density_diagnostics"]][["parameter"]]

    # the draws, plotting range, support and computed density in display
    # units: the plotted original-scale draws, c times the fitted ones
    expect_identical(original[["display_transform"]], transform)
    draws <- as.numeric(.brma_random_parameter_mixed_posterior(fit, "tau(x)")[[1L]])
    expect_lt(max(abs(range(original[["samples"]]) - range(draws))), 1e-12 * max(draws), label = case)
    expect_lt(max(abs(original[["samples"]] - scale * fitted[["samples"]])),
      1e-12 * max(original[["samples"]]), label = case)
    expect_lt(max(abs(original[["xlim"]] - scale * fitted[["xlim"]])), 1e-12, label = case)
    expect_identical(original[["support"]], scale * fitted[["support"]])
    expect_gt(length(original[["density"]][["x"]]), 0L)
    expect_identical(lengths(original[["density"]][c("x", "y")]),
      lengths(fitted[["iwmde"]][c("x", "y")]))
    expect_lt(max(abs(original[["density"]][["x"]] - scale * fitted[["iwmde"]][["x"]])), 1e-12,
      label = case)
    expect_lt(max(abs(original[["density"]][["y"]] - fitted[["iwmde"]][["y"]] / scale)),
      1e-12 * max(original[["density"]][["y"]]), label = case)
    # the estimator's record on the fitted coordinate, without its plan (its
    # provenance records the request it served)
    expect_null(original[["iwmde"]])
    expect_null(original[["estimator_scale"]][["plan"]])
    estimator <- setdiff(names(fitted), "iwmde_provenance")
    expect_identical(names(original[["estimator_scale"]]), names(fitted))
    expect_identical(original[["estimator_scale"]][estimator], fitted[estimator])
  }
})

test_that("an original-scale intercept SD that combines fitted SDs keeps its refusals", {

  skip_on_cran()
  fit <- load_fit("plot_prior_random_slope")
  expect_true(is.na(.brma_random_parameter_select(fit, "tau(intercept)")[["spec"]][["source_scale"]]))

  target <- .brma_random_parameter_density_target(fit, "tau(intercept)")
  expect_identical(target[["class"]],
    c("RoBMA_density_method_original_scale", "RoBMA_density_method_unavailable"))
  expect_error(plot(fit, "tau(intercept)", density_method = "qCMDE"),
    class = "RoBMA_density_method_original_scale")
  for (call in list(
    quote(plot_prior(fit, "tau(intercept)", standardized_coefficients = FALSE)),
    quote(print_prior(fit, "tau(intercept)", standardized_coefficients = FALSE, silent = TRUE))
  )) {
    error <- tryCatch(eval(call), error = identity)
    expect_s3_class(error, "BayesTools_hypothesis_unavailable")
    expect_match(conditionMessage(error), "declares no prior density", fixed = TRUE)
  }
  for (method in c("KDE", "qCMDE")) {
    error <- tryCatch(hypothesis(fit, "tau(intercept) = 0.1", density_method = method, seed = 1),
      error = identity)
    expect_s3_class(error, "BayesTools_hypothesis_unavailable")
    expect_match(conditionMessage(error), "its prior density is unavailable", fixed = TRUE)
  }
})

test_that("a fit stored without the rescaling declaration keeps the original-scale refusals", {

  skip_on_cran()
  fit <- load_fit("plot_prior_random_slope")
  # The original-scale keys of the slope SD and variance as a parameter map
  # stored by BayesTools 0.5.0 holds them: no scale and a covariance dependency.
  map  <- attr(fit[["fit"]], "parameter_map")
  rows <- map[["quantities"]]
  correlation <- attr(fit[["fit"]], "formula_design")[["mu"]][["random_effects"]][[1L]][["correlation"]][["primitive_names"]]
  for (name in c("(mu) sd(x)", "(mu) var(x)")) {
    row <- match(name, rows[["canonical_name"]])
    key <- rows[["extraction_key"]][[row]]
    key[["source_scale"]] <- NA_real_
    if (identical(key[["evaluator"]], "sd_variance")) key[["source_transform"]] <- "square"
    key[["dependencies"]] <- c(key[["dependencies"]], correlation)
    rows[["extraction_key"]][[row]] <- key
  }
  relationships <- BayesTools:::.bt_build_parameter_relationships(rows,
    attr(fit[["fit"]], "formula_design"), attr(fit[["fit"]], "prior_list"),
    attr(fit[["fit"]], "formula_scale"))
  attr(fit[["fit"]], "parameter_map") <- BayesTools:::.bt_parameter_map_new(
    map[["coordinates"]], rows, map[["aliases"]], relationships)
  expect_true(is.na(.brma_random_parameter_select(fit, "tau(x)")[["spec"]][["source_scale"]]))

  expect_error(print_prior(fit, "tau(x)", standardized_coefficients = FALSE, silent = TRUE),
    class = "BayesTools_hypothesis_unavailable")
  expect_identical(.brma_random_parameter_density_target(fit, "tau(x)")[["class"]],
    c("RoBMA_density_method_original_scale", "RoBMA_density_method_unavailable"))
  error <- tryCatch(hypothesis(fit, "tau(x) = 0.1", density_method = "KDE", seed = 1),
    error = identity)
  expect_match(conditionMessage(error), "its prior density is unavailable", fixed = TRUE)
  # the fitted scale is unchanged
  expect_identical(capture.output(print_prior(fit, "tau(x)"))[[1L]],
    "tau(x) = sigma_common * sqrt(2 * w[2])")
})
