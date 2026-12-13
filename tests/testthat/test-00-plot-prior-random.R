source(testthat::test_path("common-functions.R"))

test_that("spike-and-slab plotting preserves the parent probability measure", {

  object <- brma(yi = c(.1, .2, .3), sei = rep(.2, 3), measure = "GEN",
    prior_unit_information_sd = 1, only_priors = TRUE, silent = TRUE)
  # Isolate frontend dispatch here; compiler-backed random selectors have
  # their own fitted checks below and in the plotting verification gallery.
  for (probability in c(0, .1, 1)) {
    parent <- BayesTools::prior_spike_and_slab(
      prior("normal", list(mean = 0, sd = 1), list(lower = 0, upper = Inf)),
      prior("point", list(location = probability)))
    testthat::local_mocked_bindings(
      .select_plot_prior_parameter = function(...) list(
        prior = parent, label = "tau", source = "random"),
      .package = "RoBMA")
    plot <- plot_prior(object, "tau", plot_type = "ggplot")
    lines <- Filter(function(x) inherits(x$geom, "GeomLine"), plot$layers)
    atoms <- Filter(function(x) inherits(x$geom, "GeomSegment"), plot$layers)
    if (probability > 0) {
      expect_length(lines, 1L)
      curve <- lines[[1L]]$data
      keep <- curve$x > 0
      expect_true(any(keep))
      expect_true(all(is.finite(curve$y[keep])))
      expect_equal(curve$y[keep] / (2 * stats::dnorm(curve$x[keep])),
        rep(probability, sum(keep)), tolerance = 1e-12)
    }
    if (probability < 1) {
      expect_length(atoms, 1L)
      if (probability == 0) {
        # A pure point uses the primary probability axis. Read the producer's
        # probability data, rather than treating an arrow height as mass.
        producer <- get(".plot_data_prior_list.simple", asNamespace("BayesTools"))
        data <- producer(list(parent), x_seq = c(.1, .5, 1), x_range = NULL,
          x_range_quant = NULL, n_points = 500, n_samples = 10000,
          force_samples = FALSE, individual = FALSE, transformation = NULL,
          transformation_arguments = NULL, transformation_settings = FALSE)
        points <- Filter(function(x) inherits(x, "density.prior.point"), data)
        expect_length(points, 1L)
        expect_identical(points[[1L]]$y, 1)
        expect_identical(plot$scales$get_scales("y")$name, "Probability")
      } else {
        expect_true(is.finite(plot$bt_scale_y2_state$scale_y2))
        expect_equal(atoms[[1L]]$data$yend / plot$bt_scale_y2_state$scale_y2,
          1 - probability, tolerance = 1e-12)
      }
    }
    if (probability == 0) expect_length(lines, 0L)
    if (probability == 1) expect_length(atoms, 0L)
    .with_temp_plot_device(expect_silent(plot_prior(object, "tau")))
  }
})

# plot_prior() and print_prior() of the random-effect selectors of fitted
# objects. A quantity that is exactly one declared prior under the identity
# transform shows that prior; any other quantity shows the prior law
# BayesTools derives from the declared priors (parameter_prior_density(), the
# law plot(prior = TRUE) overlays) without a posterior. The expectations are
# analytic identities of the fits' own declared priors.

test_that("plot_prior and print_prior show the declared prior of a random SD", {

  skip_on_cran()
  fit   <- load_fit("brma.mv_block_mvn_random")
  prior <- attr(fit[["fit"]], "prior_list")[["mu__xREx__estimate_intercept"]]
  expect_true(BayesTools::is.prior(prior))

  plot  <- plot_prior(fit, "tau", plot_type = "ggplot")
  curve <- .random_prior_curve(plot)
  expect_gt(nrow(curve), 500L)
  .expect_random_prior_curve(
    curve, exp(BayesTools::lpdf(prior, curve[["x"]])), 1e-8,
    support = unlist(prior[["truncation"]])
  )
  expect_equal(
    .random_prior_curve(plot_prior(
      fit, "tau", plot_type = "ggplot", standardized_coefficients = FALSE
    )),
    curve
  )
  expect_equal(
    .random_prior_curve(plot_prior(
      fit, "tau", plot_type = "ggplot", component = "random"
    )),
    curve
  )

  # base plots run and return nothing
  .with_temp_plot_device(expect_null(plot_prior(fit, "tau")))

  printed <- capture.output(returned <- print_prior(fit, "tau"))
  expect_identical(returned, prior)
  expect_identical(printed[[1L]], "tau:")
  expect_true(all(
    paste0("  ", print(prior, silent = TRUE)) %in% printed
  ))
  expect_silent(print_prior(fit, "tau", silent = TRUE))

  # several selectors, and the whole specification of print_prior(fit, "random")
  plots <- plot_prior(fit, c("tau", "tau2"), plot_type = "ggplot")
  expect_named(plots, c("tau", "tau2"))
  expect_s3_class(
    print_prior(fit, "random", silent = TRUE), "prior_random"
  )
})

test_that("plot_prior draws the prior of a variance as the square of the SD prior", {

  skip_on_cran()
  fit   <- load_fit("brma.mv_block_mvn_random")
  prior <- attr(fit[["fit"]], "prior_list")[["mu__xREx__estimate_intercept"]]

  # the density of v = sigma^2 is f(sqrt(v)) / (2 sqrt(v))
  plot  <- plot_prior(fit, "tau2", plot_type = "ggplot")
  curve <- .random_prior_curve(plot)
  expect_gt(nrow(curve), 500L)
  .expect_random_prior_curve(
    curve,
    exp(BayesTools::lpdf(prior, sqrt(curve[["x"]]))) / (2 * sqrt(curve[["x"]])),
    1e-6
  )
  .with_temp_plot_device(expect_null(plot_prior(fit, "tau2")))

  # the derivation line and the declared source prior
  printed <- capture.output(returned <- print_prior(fit, "tau2"))
  expect_identical(printed[[1L]], "tau2 = tau^2")
  expect_identical(printed[[2L]], "  tau:")
  expect_true(all(
    paste0("    ", print(prior, silent = TRUE)) %in% printed
  ))
  expect_s3_class(returned, "prior_linear_density")
  expect_silent(print_prior(fit, "tau2", silent = TRUE))

  # xlim, n_points and par_name select the plotted range, grid and label
  limited <- plot_prior(
    fit, "tau2", plot_type = "ggplot", xlim = c(0.05, 0.4), n_points = 40,
    par_name = "variance"
  )
  curve <- .random_prior_curve(limited)
  expect_gte(min(curve[["x"]]), 0.05)
  expect_lte(max(curve[["x"]]), 0.4)
  expect_lte(nrow(curve), 45L)
  .expect_random_prior_curve(
    curve,
    exp(BayesTools::lpdf(prior, sqrt(curve[["x"]]))) / (2 * sqrt(curve[["x"]])),
    1e-6, minimum = 30L
  )
  expect_match(
    paste(format(ggplot2::get_labs(limited)[["x"]]), collapse = ""),
    "variance", fixed = TRUE
  )
  .with_temp_plot_device(expect_null(
    plot_prior(fit, "tau2", xlim = c(0.05, 0.4), n_points = 40, col = "red")
  ))

  # the evaluation grid of a prior law is not selected by x_seq
  expect_error(plot_prior(fit, "tau2", x_seq = c(0.1, 0.2)), "x_seq")
})

test_that("random selectors of gated allocations show prior laws with their point masses", {

  skip_on_cran()
  fit <- load_fit("BMA.mv_random_components")
  prior_list <- attr(fit[["fit"]], "prior_list")
  total   <- prior_list[["mu__xRE_ALLOCx_heterogeneity__allocation_sd"]]
  weights <- prior_list[["mu__xRE_ALLOCx_heterogeneity__weight"]]
  selection <- function(selector) {
    .brma_parameter_select_entry(fit, selector)[["selection"]]
  }
  # two components with independent inclusion gates of probability 0.5

  # the total SD is 0 when no component is included (probability 0.25) and
  # the scale prior otherwise: the mixed law has the atom and is drawn with
  # an arrow at 0
  law <- BayesTools::parameter_prior_density(fit[["fit"]], selection("tau_total"))
  expect_equal(law[["points"]][["x"]], 0)
  expect_equal(law[["points"]][["p"]], 0.25, tolerance = 1e-12)
  layers <- .random_prior_layers(plot_prior(fit, "tau_total", plot_type = "ggplot"))
  expect_length(layers[["arrows"]], 1L)
  expect_equal(layers[["arrows"]][[1L]][["x"]], 0)
  expect_gt(layers[["arrows"]][[1L]][["yend"]], 0)
  printed <- capture.output(print_prior(fit, "tau_total"))
  expect_match(
    printed[[1L]], "tau_total = sigma_total * sqrt(sum of I_c * w[c] over the components c)",
    fixed = TRUE
  )
  expect_true(any(grepl("^  w:$", printed)))
  expect_true(any(grepl("^  p_study:$", printed)))
  expect_true(any(grepl("^  p_observation:$", printed)))
  expect_true(any(grepl("Spike(0.5)", printed, fixed = TRUE)))
  expect_true(all(paste0("    ", print(weights, silent = TRUE)) %in% printed))

  # the share of a component is a mixture of the atoms at 0 and 1 and the
  # Beta(1, 1) marginal, given an active component: each of the three
  # configurations (only this component, only the other one, both) has
  # probability 1/3
  law <- BayesTools::parameter_prior_density(fit[["fit"]], selection("tau2_prop(study)"))
  expect_equal(law[["points"]][["x"]], c(0, 1))
  expect_equal(law[["points"]][["p"]], rep(1 / 3, 2), tolerance = 1e-12)
  expect_equal(law[["density"]][["mass"]], 1 / 3, tolerance = 1e-12)
  printed <- capture.output(print_prior(fit, "tau2_prop(study)"))
  expect_identical(
    printed[[1L]],
    paste0(
      "tau2_prop(study) = I_study * w[1] / sum of I_c * w[c] over the ",
      "components c, the share of the total variance of allocation ",
      "'heterogeneity' of the active components"
    )
  )
  expect_identical(
    grep(":$", printed, value = TRUE), c("  w:", "  p_study:", "  p_observation:")
  )
  layers <- .random_prior_layers(plot_prior(fit, "tau2_prop(study)", plot_type = "ggplot"))
  expect_length(layers[["arrows"]], 2L)
  expect_equal(
    sort(vapply(layers[["arrows"]], function(arrow) arrow[["x"]], numeric(1))),
    c(0, 1)
  )
  curve <- .random_prior_curve(plot_prior(fit, "tau2_prop(study)", plot_type = "ggplot"))
  .expect_random_prior_curve(
    curve, rep(1 / 3, nrow(curve)), 1e-6, support = c(0, 1)
  )

  # a component SD is drawn the same way, with the gate priors in its derivation
  layers <- .random_prior_layers(plot_prior(fit, "study: tau", plot_type = "ggplot"))
  expect_length(layers[["arrows"]], 1L)
  expect_equal(layers[["arrows"]][[1L]][["x"]], 0)
  printed <- capture.output(print_prior(fit, "study: tau"))
  expect_match(
    printed[[1L]], "study: tau = sigma_total * I_study * sqrt(w[1])", fixed = TRUE
  )
  expect_true(any(grepl("^  p_study:$", printed)))
  .with_temp_plot_device(expect_null(plot_prior(fit, "tau2_prop(study)")))
  .with_temp_plot_device(expect_null(plot_prior(fit, "tau_total", xlim = c(0, 2))))
})

test_that("random selectors of a nested gated allocation derive from its allocation chain", {

  skip_on_cran()
  fit <- load_fit("lane_nested_total")
  prior_list <- attr(fit[["fit"]], "prior_list")
  total <- prior_list[["mu__xRE_ALLOCx_heterogeneity__allocation_sd"]]
  included <- 0.5

  # the total is the scale prior times the gate: the atom at 0 and the scaled
  # scale prior, whose derivation does not involve the split weights
  law <- BayesTools::parameter_prior_density(
    fit[["fit"]], .brma_parameter_select_entry(fit, "tau_total")[["selection"]]
  )
  expect_equal(law[["points"]][["x"]], 0)
  expect_equal(law[["points"]][["p"]], 1 - included, tolerance = 1e-12)
  plot <- plot_prior(fit, "tau_total", plot_type = "ggplot")
  curve <- .random_prior_curve(plot)
  .expect_random_prior_curve(
    curve, included * exp(BayesTools::lpdf(total, curve[["x"]])),
    1e-6, support = unlist(total[["truncation"]])
  )
  expect_length(.random_prior_layers(plot)[["arrows"]], 1L)
  printed <- capture.output(print_prior(fit, "tau_total"))
  expect_identical(printed[[1L]], "tau_total = sigma_total * I_component_1")
  expect_identical(grep(":$", printed, value = TRUE), c("  sigma_total:", "  p_component_1:"))

  # a component SD follows the gate of the root and the split weights
  printed <- capture.output(print_prior(fit, "esid_study: tau"))
  expect_identical(
    printed[[1L]], "esid_study: tau = sigma_total * I_component_1 * sqrt(w[1])"
  )
  expect_identical(
    grep(":$", printed, value = TRUE), c("  sigma_total:", "  p_component_1:", "  w:")
  )
  .with_temp_plot_device(expect_null(plot_prior(fit, "esid_study: tau")))

  # a share of the split depends on the split weights alone
  printed <- capture.output(print_prior(fit, "tau2_prop(study)"))
  expect_identical(
    printed[[1L]],
    "tau2_prop(study) = w[2], the share of the total variance of allocation 'component_1_split'"
  )
  expect_identical(grep(":$", printed, value = TRUE), "  w:")
})

test_that("allocation derivations name the root SD source as the random specification does", {

  dat <- data.frame(yi = rep(0, 12), study = rep(1:4, each = 3), other = rep(1:3, 4),
    x = rep(c(2, 4, 6), 4))
  replay <- function(random) review_prior_replay(brma.mv(
    yi = yi, V = diag(.04, 12), mods = ~ x, random = random, data = dat,
    measure = "GEN", prior_unit_information_sd = 1, only_priors = TRUE, silent = TRUE
  ))
  root_line <- function(object, symbol) {
    any(startsWith(capture.output(print_prior(object, "random")), paste0("    ", symbol, " ~ ")))
  }

  # the mean-variance allocation of one intercept-slope block: sigma_common
  object <- replay(~ diag(1 + x | study))
  expect_true(root_line(object, "sigma_common"))
  printed <- capture.output(print_prior(object, "tau(x)"))
  expect_identical(printed[[1L]], "tau(x) = sigma_common * sqrt(2 * w[2])")
  expect_identical(grep(":$", printed, value = TRUE), c("  sigma_common:", "  w:"))
  printed <- capture.output(print_prior(object, "tau2(intercept)"))
  expect_identical(printed[[1L]], "tau2(intercept) = (sigma_common * sqrt(2 * w[1]))^2")
  expect_identical(grep(":$", printed, value = TRUE), c("  sigma_common:", "  w:"))

  # the total-variance allocation between two blocks: sigma_total
  object <- replay(list(study = ~ 1 | study, other = ~ 1 | other))
  expect_true(root_line(object, "sigma_total"))
  printed <- capture.output(print_prior(object, "study: tau"))
  expect_identical(printed[[1L]], "study: tau = sigma_total * sqrt(w[1])")
  expect_identical(grep(":$", printed, value = TRUE), c("  sigma_total:", "  w:"))

  # a nested chain follows its total-variance root
  object <- replay(list(study = ~ diag(1 + x | study), other = ~ id(1 | other)))
  expect_true(root_line(object, "sigma_total"))
  printed <- capture.output(print_prior(object, "study: tau(x)"))
  expect_identical(printed[[1L]], paste0("study: tau(x) = sigma_total * ",
    "sqrt(w_heterogeneity[1]) * sqrt(2 * w_study_components[2])"))
  expect_identical(grep(":$", printed, value = TRUE),
    c("  sigma_total:", "  w_heterogeneity:", "  w_study_components:"))
})

test_that("an allocation scaled by an external scalar SD source prints and plots its component law", {

  # The total SD of the allocation is the slope of 'x', a fixed-effect
  # coefficient with a Gamma(3, 10) prior, so a component SD is
  # sigma_total * sqrt(w[1]) with w[1] ~ Beta(1, 1): its density at t > 0 is
  # 2 t int_t^Inf f(s) / s^2 ds for the Gamma density f.
  dat <- data.frame(yi = rep(0, 12), id = rep(1:4, each = 3), lab = rep(1:3, 4),
    x = seq(-1, 1, length.out = 12))
  total <- prior("gamma", list(3, 10))
  allocation <- random_variance_allocation(
    name = "h", terms = c("id", "lab"),
    sd_source = BayesTools::random_sd_source("mu_x", positive = TRUE),
    weights = prior("dirichlet", list(c(1, 1)))
  )
  object <- review_prior_replay(brma.mv(
    yi = yi, V = diag(.04, 12), mods = ~ x, random = list(id = ~ 1 | id, lab = ~ 1 | lab),
    data = dat, measure = "GEN", prior_mods = list(x = total),
    prior_heterogeneity = prior_random(allocation = allocation),
    prior_unit_information_sd = 1, only_priors = TRUE, silent = TRUE
  ))

  printed <- capture.output(print_prior(object, "id: tau"))
  expect_identical(printed[[1L]], "id: tau = sigma_total * sqrt(w[1])")
  expect_identical(grep(":$", printed, value = TRUE), c("  sigma_total:", "  w:"))
  expect_true(paste0("    ", print(total, silent = TRUE)) %in% printed)

  curve <- .random_prior_curve(plot_prior(object, "id: tau", plot_type = "ggplot"))
  expected <- vapply(curve[["x"]], function(t) {
    if (t <= 0) return(0)
    2 * t * stats::integrate(function(s) stats::dgamma(s, 3, 10) / s^2, t, Inf,
      rel.tol = 1e-12)[["value"]]
  }, numeric(1))
  .expect_random_prior_curve(curve, expected, 1e-8)
})

test_that("nested common SDs and gate-only SDs print their derivation on both predictor scales", {

  dat <- data.frame(yi = rep(0, 12), study = rep(1:4, each = 3), other = rep(1:3, 4),
    x = rep(c(2, 4, 6), 4))
  replay <- function(constructor, random) review_prior_replay(constructor(
    yi = yi, V = diag(.04, 12), mods = ~ x, random = random, data = dat,
    measure = "GEN", prior_unit_information_sd = 1, only_priors = TRUE, silent = TRUE
  ))
  derivation <- function(object, parameters, standardized) {
    capture.output(print_prior(object, parameters, standardized_coefficients = standardized))
  }

  # the common SD of a mean-variance allocation nested in a total-variance
  # split: the root SD source times the factors of its parent
  object <- replay(brma.mv, list(study = ~ diag(1 + x | study), other = ~ id(1 | other)))
  for (standardized in c(TRUE, FALSE)) {
    printed <- derivation(object, c("study: tau_common", "study: tau2_common"), standardized)
    expect_identical(printed[[1L]], "study: tau_common = sigma_total * sqrt(w_heterogeneity[1])")
    expect_true("study: tau2_common = (sigma_total * sqrt(w_heterogeneity[1]))^2" %in% printed)
    expect_identical(grep(":$", printed, value = TRUE),
      rep(c("  sigma_total:", "  w_heterogeneity:"), 2L))
  }

  # under a gated root: the root SD source times the gate
  object <- replay(BMA.mv, ~ diag(1 + x | study))
  for (standardized in c(TRUE, FALSE)) {
    printed <- derivation(object, c("tau_common", "tau2_common"), standardized)
    expect_identical(printed[[1L]], "tau_common = sigma_total * I_component_1")
    expect_true("tau2_common = (sigma_total * I_component_1)^2" %in% printed)
    expect_identical(grep(":$", printed, value = TRUE),
      rep(c("  sigma_total:", "  p_component_1:"), 2L))
  }

  # a gate-only SD: the scale prior times its gate, the same derivation as
  # the original scale prints times c
  object <- replay(BMA.mv, ~ id(0 + x | study))
  printed <- derivation(object, c("tau", "tau2"), TRUE)
  expect_identical(printed[[1L]], "tau = sigma_total * I_component_1")
  expect_true("tau2 = (sigma_total * I_component_1)^2" %in% printed)
  expect_identical(grep(":$", printed, value = TRUE),
    rep(c("  sigma_total:", "  p_component_1:"), 2L))
})

# Replayed allocations of a slope over 'x' and the plot checks of their
# original-scale laws, shared by the standard test below and its qCMDE
# certification.
.slope_allocation_data <- data.frame(yi = rep(0, 12), study = rep(1:4, each = 3),
  other = rep(1:3, 4), x = rep(c(2, 4, 6), 4))

.slope_allocation_replay <- function(constructor, random, n = 200L, vi = .04, ...) {

  review_prior_replay(constructor(
    yi = yi, V = diag(vi, 12), mods = ~ x, random = random, data = .slope_allocation_data,
    measure = "GEN", prior_unit_information_sd = 1, only_priors = TRUE, silent = TRUE, ...
  ), n = n)
}

.slope_allocation_scale <- function(object, parameter) {

  .brma_random_parameter_select(object, parameter)[["spec"]][["source_scale"]]
}

# The curve and point masses of a plot on both scales, the original one on
# the fitted range times 'scale'. 'prior' selects the layers drawn in red,
# the prior overlay, instead of the posterior.
.slope_allocation_plots <- function(object, parameter, scale, upper, prior = FALSE, ...) {

  lapply(c(fitted = TRUE, original = FALSE), function(standardized) {
    set.seed(1)
    plot <- plot(object, parameter, plot_type = "ggplot", prior = prior,
      dots_prior = list(col = "red"), standardized_coefficients = standardized,
      xlim = (if (standardized) 1 else scale) * c(0, upper), ...)
    built  <- ggplot2::ggplot_build(plot)[["data"]]
    geoms  <- vapply(plot[["layers"]], function(layer) class(layer[["geom"]])[[1L]], character(1))
    red    <- vapply(built, function(layer) all(layer[["colour"]] == "red"), logical(1))
    layers <- if (prior) red else !red
    arrows <- built[layers & geoms == "GeomSegment"]
    list(
      curve = built[[which(layers & geoms == "GeomLine")]][, c("x", "y")],
      atoms = data.frame(
        x    = vapply(arrows, function(arrow) arrow[["x"]], numeric(1)),
        mass = vapply(arrows, function(arrow) arrow[["yend"]], numeric(1)) /
          attr(plot, "scale_y2")
      )
    )
  })
}

# the original-scale curve is the fitted curve mapped by 'scale', with the
# point masses at 'scale' times their fitted locations
.expect_slope_allocation_plots <- function(plots, scale, label) {

  fitted   <- plots[["fitted"]][["curve"]]
  original <- plots[["original"]][["curve"]]
  expect_gt(nrow(fitted), 50L)
  expect_identical(nrow(original), nrow(fitted))
  expect_lt(max(abs(original[["x"]] - scale * fitted[["x"]])), 1e-12, label = label)
  expect_lt(max(abs(original[["y"]] - fitted[["y"]] / scale)), 1e-10 * max(fitted[["y"]]),
    label = label)
  atoms <- lapply(plots, `[[`, "atoms")
  expect_identical(nrow(atoms[["original"]]), nrow(atoms[["fitted"]]))
  expect_lt(max(abs(c(0, atoms[["original"]][["x"]] - scale * atoms[["fitted"]][["x"]]))), 1e-12,
    label = label)
  expect_lt(max(abs(c(0, atoms[["original"]][["mass"]] - atoms[["fitted"]][["mass"]]))), 1e-12,
    label = label)
}

test_that("original-scale SDs of gated, gate-only and nested allocations of a slope are rescaled", {

  dat <- .slope_allocation_data
  replay <- .slope_allocation_replay
  law <- function(object, parameter, standardized) {
    BayesTools::parameter_prior_density(object[["fit"]], .brma_random_parameter_select(
      object, parameter, standardized_coefficients = standardized)[["entry"]][["selection"]])
  }
  ordinates <- function(law, x) {
    vapply(x, function(value) BayesTools::prior_density_ordinate(law, value)[["log_density"]],
      numeric(1))
  }
  # the law of the original-scale SD (variance) is the fitted law in units
  # scale (scale^2) times smaller, with the same atoms at zero
  expect_rescaled_law <- function(object, parameter, scale, n_atoms) {
    k <- scale^if (grepl("tau2", parameter, fixed = TRUE)) 2 else 1
    original <- law(object, parameter, FALSE)
    fitted   <- law(object, parameter, TRUE)
    y <- seq(.02, 1, length.out = 20L)
    expect_lt(max(abs(ordinates(original, k * y) - (ordinates(fitted, y) - log(k)))), 1e-10,
      label = parameter)
    expect_identical(NROW(original[["points"]]), n_atoms)
    expect_identical(original[["points"]][["x"]], fitted[["points"]][["x"]])
    expect_lt(max(abs(c(original[["points"]][["p"]] - fitted[["points"]][["p"]],
      original[["density"]][["mass"]] - fitted[["density"]][["mass"]]))), 1e-14, label = parameter)
    layers <- .random_prior_layers(plot_prior(object, parameter, plot_type = "ggplot",
      standardized_coefficients = FALSE))
    expect_length(layers[["arrows"]], n_atoms)
  }
  key_scale          <- .slope_allocation_scale
  plotted            <- .slope_allocation_plots
  expect_mapped_plot <- .expect_slope_allocation_plots

  # a gated chain: the inclusion gate of the root times the mean-variance
  # share, on the replay whose qCMDE plot the certification test below checks
  object <- replay(BMA.mv, ~ diag(1 + x | study), n = 2000L, vi = 100)
  scale  <- key_scale(object, "tau(x)")
  expect_lt(abs(scale - 1 / stats::sd(dat[["x"]])), 1e-14)
  printed <- capture.output(print_prior(object, "tau(x)", standardized_coefficients = FALSE))
  expect_identical(printed[[1L]], paste("tau(x) =", format(scale, digits = 8L),
    "* sigma_total * I_component_1 * sqrt(2 * w[2]) [fitted]"))
  expect_identical(grep(":$", printed, value = TRUE), c("  sigma_total:", "  p_component_1:", "  w:"))
  expect_identical(capture.output(print_prior(object, "tau(x)"))[[1L]],
    "tau(x) = sigma_total * I_component_1 * sqrt(2 * w[2])")
  for (parameter in c("tau(x)", "tau2(x)")) expect_rescaled_law(object, parameter, scale, 1L)
  # plot(prior = TRUE) overlays that law; the posterior keeps the gate atom at 0
  mixed <- lapply(c(original = FALSE, fitted = TRUE), function(standardized) {
    .brma_random_parameter_mixed_posterior(object, "tau(x)",
      standardized_coefficients = standardized)[[1L]]
  })
  expect_identical(BayesTools::posterior_metadata(mixed[["original"]], "prior_density"),
    law(object, "tau(x)", FALSE))
  atoms <- lapply(mixed, function(values) BayesTools::posterior_metadata(values, "atoms"))
  expect_identical(atoms[["original"]][["locations"]], atoms[["fitted"]][["locations"]])
  expect_identical(atoms[["original"]][["mass"]], atoms[["fitted"]][["mass"]])
  expect_identical(as.numeric(atoms[["original"]][["locations"]]), 0)
  target <- .brma_random_parameter_density_target(object, "tau(x)")
  fitted <- .brma_random_parameter_density_target(object, "tau(x)", standardized_coefficients = TRUE)
  expect_false(is.null(fitted[["parameter_spec"]][["gate_selection"]]))
  expect_identical(target[["parameter_spec"]][names(fitted[["parameter_spec"]])],
    fitted[["parameter_spec"]])
  expect_identical(target[["display_transform"]], list(type = "affine", offset = 0, scale = scale))

  # a gate-only allocation of a slope block: the scale prior times its gate,
  # which the key does not declare allocation-derived
  object <- replay(BMA.mv, ~ id(0 + x | study))
  expect_false(.brma_random_parameter_select(object, "tau")[["spec"]][["allocation_derived"]])
  scale <- key_scale(object, "tau")
  printed <- capture.output(print_prior(object, c("tau", "tau2"), standardized_coefficients = FALSE))
  rescaled <- paste(format(scale, digits = 8L), "* sigma_total * I_component_1 [fitted]")
  expect_identical(printed[[1L]], paste("tau =", rescaled))
  expect_true(paste0("tau2 = (", rescaled, ")^2") %in% printed)
  expect_identical(grep(":$", printed, value = TRUE)[1:2], c("  sigma_total:", "  p_component_1:"))
  for (parameter in c("tau", "tau2")) expect_rescaled_law(object, parameter, scale, 1L)
  # neither scale has a scalar qCMDE/IWMDE coordinate for it
  target <- .brma_random_parameter_density_target(object, "tau")
  fitted <- .brma_random_parameter_density_target(object, "tau", standardized_coefficients = TRUE)
  expect_identical(target[["class"]],
    c("RoBMA_density_method_random_target", "RoBMA_density_method_unavailable"))
  expect_identical(target[c("reason", "class")], fitted[c("reason", "class")])

  # a gate-only scale prior with a positive point component: the overlaid
  # prior has the fitted ordinates in other units, the atom at zero and the
  # positive atom at scale * point
  point  <- .8
  source <- BayesTools::prior_mixture(list(BayesTools::prior("point", list(location = point)),
    BayesTools::prior("uniform", list(a = .2, b = 1.4))), is_null = c(FALSE, FALSE))
  object <- replay(brma.mv, list(study = ~ id(0 + x | study)),
    prior_heterogeneity = BayesTools::prior_random(allocation = list(
      BayesTools::random_variance_allocation(name = "root", terms = c(change = "study"),
        target = "block", sd = source,
        inclusion = list(change = BayesTools::prior("point", list(location = .4)))))))
  class(object) <- setdiff(class(object), "only_priors.brma")
  scale <- key_scale(object, "study: tau")
  plots <- plotted(object, "study: tau", scale, 1.5, prior = TRUE)
  expect_mapped_plot(plots, scale, "gate-only overlay")
  curve    <- plots[["original"]][["curve"]]
  interior <- curve[["x"]] > .21 * scale & curve[["x"]] < 1.39 * scale
  expected <- exp(ordinates(law(object, "study: tau", FALSE), curve[["x"]][interior]))
  expect_gt(sum(interior), 50L)
  expect_lt(max(abs(curve[["y"]][interior] - expected)), 1e-8 * max(expected))
  atoms <- plots[["original"]][["atoms"]]
  atoms <- atoms[order(atoms[["x"]]), , drop = FALSE]
  expect_identical(nrow(atoms), 2L)
  expect_lt(max(abs(atoms[["x"]] - c(0, scale * point))), 1e-12)
  expect_lt(max(abs(atoms[["mass"]] - c(.6, .2))), 1e-12)

  # a nested chain (two Dirichlet shares): the same rescaled law, on the
  # replay whose qCMDE plot the certification test below checks
  object <- replay(brma.mv, list(study = ~ diag(1 + x | study), other = ~ id(1 | other)),
    n = 2000L, vi = 100)
  scale  <- key_scale(object, "study: tau(x)")
  printed <- capture.output(print_prior(object, "study: tau(x)", standardized_coefficients = FALSE))
  expect_identical(printed[[1L]], paste("study: tau(x) =", format(scale, digits = 8L),
    "* sigma_total * sqrt(w_heterogeneity[1]) * sqrt(2 * w_study_components[2]) [fitted]"))
  for (parameter in c("study: tau(x)", "study: tau2(x)")) expect_rescaled_law(object, parameter, scale, 0L)
  expect_identical(.brma_random_parameter_density_target(object, "study: tau(x)")[["display_transform"]],
    list(type = "affine", offset = 0, scale = scale))
  # the intercept SD with a nonzero predictor mean has no original-scale law
  expect_true(is.na(key_scale(object, "study: tau(intercept)")))
  expect_error(print_prior(object, "study: tau(intercept)", standardized_coefficients = FALSE,
    silent = TRUE), class = "BayesTools_hypothesis_unavailable")
})

test_that("qCMDE plots of gated and nested allocations of a slope are the fitted estimates in other units", {

  skip_if_not_certification("Calibrated qCMDE plots of slope allocations belong to the iwmde-qcmde case.")
  # the status of every qCMDE/IWMDE density estimate run since the last reset
  estimates <- character()
  estimate  <- .iwmde_estimate_density
  testthat::local_mocked_bindings(.iwmde_estimate_density = function(...) {
    out <- estimate(...)
    estimates <<- c(estimates, out[["diagnostics"]][["density"]][["status"]])
    out
  }, .package = "RoBMA")
  # the mass of a plotted curve between 'lower' and 'upper' (trapezoid rule)
  curve_mass <- function(curve, lower, upper) {
    x <- c(lower, curve[["x"]][curve[["x"]] > lower & curve[["x"]] < upper], upper)
    y <- stats::approx(curve[["x"]], curve[["y"]], xout = x, rule = 2L)[["y"]]
    sum(diff(x) * (utils::head(y, -1L) + utils::tail(y, -1L)) / 2)
  }

  # a gated chain: the inclusion gate of the root times the mean-variance
  # share. The qCMDE plot needs 2000 draws; V = 100 I makes the likelihood
  # nearly flat, so the replayed prior draws are close to posterior draws and
  # the estimate passes its diagnostics with a wide margin.
  object <- .slope_allocation_replay(BMA.mv, ~ diag(1 + x | study), n = 2000L, vi = 100)
  scale  <- .slope_allocation_scale(object, "tau(x)")
  # the qCMDE plot of the replay as a fitted object (an 'only_priors' object
  # plots its prior): the estimator runs on both scales, the curve is the
  # fitted one in other units, and the one point mass, at zero, is the share
  # of draws with the gate off
  class(object) <- setdiff(class(object), "only_priors.brma")
  estimates <- character()
  plots <- .slope_allocation_plots(object, "tau(x)", scale, 1.5, density_method = "qCMDE",
    density_control = list(samples = 600L))
  expect_identical(estimates, c("ok", "ok"))
  .expect_slope_allocation_plots(plots, scale, "gated qCMDE")
  gates <- unlist(lapply(object[["formula_design"]][["mu"]][["random_allocations"]],
    function(allocation) vapply(allocation[["inclusion"]], `[[`, character(1), "indicator_name")))
  expect_length(gates, 1L)
  gate_off <- mean(as.matrix(BayesTools::bt_execution(object[["fit"]])[["mcmc"]])[, gates] == 0)
  expect_identical(nrow(plots[["original"]][["atoms"]]), 1L)
  expect_identical(plots[["original"]][["atoms"]][["x"]], 0)
  expect_lt(abs(plots[["original"]][["atoms"]][["mass"]] - gate_off), 1e-12)

  # a nested chain (two Dirichlet shares), 2000 draws and V = 100 I as above:
  # its qCMDE plot on both scales, as a fitted object. The two-block
  # covariance shortcut leaves this block to the generic evaluator. Under the
  # nearly flat likelihood the posterior is close to the replayed draws, so
  # the estimated mass between consecutive deciles of the draws is their
  # share, 0.1, within .02 (three binomial standard errors at 2000 draws).
  object <- .slope_allocation_replay(brma.mv,
    list(study = ~ diag(1 + x | study), other = ~ id(1 | other)), n = 2000L, vi = 100)
  scale  <- .slope_allocation_scale(object, "study: tau(x)")
  class(object) <- setdiff(class(object), "only_priors.brma")
  estimates <- character()
  plots <- .slope_allocation_plots(object, "study: tau(x)", scale, 1.2, density_method = "qCMDE",
    density_control = list(samples = 2000L))
  expect_identical(estimates, c("ok", "ok"))
  .expect_slope_allocation_plots(plots, scale, "nested qCMDE")
  expect_identical(nrow(plots[["original"]][["atoms"]]), 0L)
  draws <- as.numeric(.brma_random_parameter_select(object, "study: tau(x)",
    standardized_coefficients = TRUE)[["samples"]])
  expect_length(draws, 2000L)
  edges <- c(0, stats::quantile(draws, (1:9) / 10, names = FALSE), max(draws))
  for (k in 1:10) {
    share <- mean(draws > edges[[k]] & draws <= edges[[k + 1L]])
    expect_lt(abs(curve_mass(plots[["fitted"]][["curve"]], edges[[k]], edges[[k + 1L]]) - share),
      .02, label = paste("nested qCMDE mass between deciles", k - 1L, "and", k))
  }
})

test_that("the prior replay draws the gamma total of Dirichlet weights from its own stream", {

  # a Gamma(2, 1) intercept and Dirichlet(1, 1) weights, whose auxiliary
  # gamma total has the same law: a restarted random stream made them equal
  dat <- data.frame(yi = rep(0, 12), study = rep(1:4, each = 3), x = rep(c(2, 4, 6), 4))
  object <- review_prior_replay(brma.mv(
    yi = yi, V = diag(.04, 12), mods = ~ x, random = ~ diag(1 + x | study), data = dat,
    measure = "GEN", prior_unit_information_sd = 1,
    prior_effect = BayesTools::prior("gamma", list(shape = 2, rate = 1)),
    only_priors = TRUE, silent = TRUE
  ), n = 400L)
  draws       <- as.matrix(BayesTools::bt_execution(object[["fit"]])[["mcmc"]])
  allocations <- Filter(function(allocation) !is.null(allocation[["weight_name"]]),
    object[["formula_design"]][["mu"]][["random_allocations"]])
  expect_length(allocations, 1L)
  name      <- allocations[[1L]][["weight_name"]]
  weights   <- paste0(name, "[", 1:2, "]")
  auxiliary <- .iwmde_simplex_auxiliary_columns(name, 2L)
  total     <- rowSums(draws[, auxiliary])
  expect_lt(max(abs(draws[, auxiliary] / total - draws[, weights])), 1e-14)
  others <- setdiff(colnames(draws), auxiliary)
  others <- others[apply(draws[, others, drop = FALSE], 2L, stats::sd) > 0]
  expect_true("mu_intercept" %in% others)
  expect_lt(max(abs(stats::cor(total, draws[, others]))), .2)
})

test_that("random slopes show their declared scalar prior on both predictor scales", {

  skip_on_cran()
  fit <- load_fit("lane_random_correlation_direct")
  prior <- attr(fit[["fit"]], "prior_list", exact = TRUE)[["mu__xREx__study_x"]]
  expect_true(BayesTools::is.prior(prior))
  expect_identical(prior[["distribution"]], "normal")
  expect_equal(prior[["parameters"]], list(mean = 0, sd = .5))
  support <- unname(unlist(prior[["truncation"]]))
  expect_identical(support, c(0, Inf))

  # The fitted block uses (x - mean(x)) / sd(x): its original-scale slope
  # SD is the declared fitted SD divided by that persisted predictor SD.
  predictor_sd <- attr(fit[["fit"]], "formula_scale", exact = TRUE)[["mu"]][["mu_x"]][["sd"]]
  expect_length(predictor_sd, 1L)
  expect_true(is.finite(predictor_sd) && predictor_sd > 0)
  expected_density <- function(x, scale) {
    source_x <- x / scale
    parameters <- prior[["parameters"]]
    mass <- diff(stats::pnorm(support, parameters[["mean"]], parameters[["sd"]]))
    stats::dnorm(source_x, parameters[["mean"]], parameters[["sd"]]) / (mass * scale)
  }
  for (standardized in c(TRUE, FALSE)) {
    scale <- if (standardized) 1 else 1 / predictor_sd
    plot <- plot_prior(fit, "tau(x)", plot_type = "ggplot",
      standardized_coefficients = standardized)
    expect_s3_class(plot, "ggplot")
    curve <- .random_prior_curve(plot)
    expect_true(all(curve[["x"]] >= support[[1L]] * scale))
    .expect_random_prior_curve(curve, expected_density(curve[["x"]], scale),
      1e-6, support = support * scale)
    expect_length(.random_prior_layers(plot)[["arrows"]], 0L)
  }

  .with_temp_plot_device(expect_null(plot_prior(fit, "tau(x)")))
  printed <- capture.output(returned <- print_prior(fit, "tau(x)"))
  expect_identical(returned, prior)
  expect_identical(printed[[1L]], "tau(x):")
  expect_true(any(grepl("Normal(0, 0.5)[0, Inf]", printed, fixed = TRUE)))
  printed <- capture.output(laws <- print_prior(fit, c("tau(x)", "tau2(x)"),
    standardized_coefficients = FALSE))
  expect_named(laws, c("tau(x)", "tau2(x)"))
  expect_s3_class(laws[[1L]], "prior_linear_density")
  expect_s3_class(laws[[2L]], "prior_linear_density")
  multiplier <- format(1 / predictor_sd, digits = 8L)
  expect_identical(printed[[1L]], paste("tau(x) =", multiplier, "* tau(x) [fitted]"))
  expect_true(paste0("tau2(x) = (", multiplier, " * tau(x) [fitted])^2") %in% printed)
  expect_equal(BayesTools::prior_density_ordinate(laws[[1L]], .3)$log_density,
    log(expected_density(.3, 1 / predictor_sd)), tolerance = 1e-10)
})


test_that("random correlations without an original-scale prior retain target refusals", {

  skip_on_cran()
  fit <- load_fit("lane_random_correlation_direct")

  error <- tryCatch(
    plot_prior(fit, "rho(intercept,x)", standardized_coefficients = FALSE),
    error = identity
  )
  expect_s3_class(error, "BayesTools_hypothesis_target")
  expect_s3_class(error, "BayesTools_hypothesis_unavailable")

  # the correlation has its exact prior on the fitted scale
  expect_error(
    plot_prior(fit, "rho(intercept,x)", standardized_coefficients = FALSE),
    "standardized_coefficients = TRUE", fixed = TRUE
  )
  .with_temp_plot_device(expect_null(plot_prior(fit, "rho(intercept,x)")))
  text <- capture.output(print_prior(fit, "rho(intercept,x)"))
  expect_match(text[1L], "LKJ shape 1, dimension 2", fixed = TRUE)
  expect_gt(
    nrow(.random_prior_curve(plot_prior(fit, "rho(intercept,x)", plot_type = "ggplot"))),
    100L
  )
})

test_that("random intercept SD and variance show their fitted-scale prior with scaled predictors", {

  skip_on_cran()
  fit   <- load_fit("lane_random_correlation_direct")
  prior <- attr(fit[["fit"]], "prior_list", exact = TRUE)[["mu__xREx__study_intercept"]]
  expect_true(BayesTools::is.prior(prior))

  # On the fitted scale (the default), tau(intercept) has its declared SD prior
  # and tau2(intercept) has the squared SD density.
  curve <- .random_prior_curve(plot_prior(fit, "tau(intercept)", plot_type = "ggplot"))
  .expect_random_prior_curve(
    curve, exp(BayesTools::lpdf(prior, curve[["x"]])), 1e-6,
    support = unlist(prior[["truncation"]])
  )
  .with_temp_plot_device(expect_null(plot_prior(fit, "tau(intercept)")))
  printed <- capture.output(returned <- print_prior(fit, "tau(intercept)"))
  expect_identical(returned, prior)
  expect_identical(printed[[1L]], "tau(intercept):")
  expect_s3_class(plot_prior(fit, "tau(intercept)", plot_type = "ggplot",
    x_seq = c(.1, .2, .3)), "ggplot")
  expect_true(any(grepl("Normal(0, 0.5)[0, Inf]", printed, fixed = TRUE)))

  curve_var <- .random_prior_curve(plot_prior(fit, "tau2(intercept)", plot_type = "ggplot"))
  .expect_random_prior_curve(
    curve_var,
    exp(BayesTools::lpdf(prior, sqrt(curve_var[["x"]]))) / (2 * sqrt(curve_var[["x"]])),
    1e-6
  )
  .with_temp_plot_device(expect_null(plot_prior(fit, "tau2(intercept)")))
  printed <- capture.output(variance <- print_prior(fit, "tau2(intercept)"))
  expect_s3_class(variance, "prior_linear_density")
  expect_identical(printed[1:2], c("tau2(intercept) = (tau(intercept))^2", "  tau(intercept):"))

  # On the original predictor scale, neither quantity has a closed-form prior
  # density and both retain the fitted-scale refusal hint.
  for (selector in c("tau(intercept)", "tau2(intercept)")) {
    error <- tryCatch(
      plot_prior(fit, selector, standardized_coefficients = FALSE),
      error = identity
    )
    expect_s3_class(error, "BayesTools_hypothesis_target")
    expect_s3_class(error, "BayesTools_hypothesis_unavailable")
    expect_match(conditionMessage(error), "standardized_coefficients = TRUE", fixed = TRUE)
    expect_error(print_prior(fit, selector, standardized_coefficients = FALSE, silent = TRUE),
      class = "BayesTools_hypothesis_target")
  }
})

test_that("each random-effect level prints its scalar SD prior", {

  fit <- review_heterogeneity_har_replay(direct = TRUE)$object
  sd <- print_prior(fit, "tau(time[1])", silent = TRUE)
  expect_true(BayesTools::is.prior.simple(sd))
  expect_false(BayesTools::is.prior.factor(sd))
  expect_equal(sd[["parameters"]], list(mean = 0, sd = 1))
  text <- capture.output(variance <- print_prior(fit, "tau2(time[1])"))
  expect_s3_class(variance, "prior_linear_density")
  expect_false(any(grepl("contrast", text, fixed = TRUE)))
  expect_identical(text[2L], "  tau(time[1]):")
})

test_that("original-scale print requests distinguish fitted laws and declarations", {

  replay <- review_scaled_allocation_replay(1)
  object <- replay$object
  expect_error(print_prior(object, "tau(x)", standardized = FALSE),
    "Use the full argument name 'standardized_coefficients'", fixed = TRUE)
  prior <- print_prior(object, parameter_mods = "x", standardized_coefficients = FALSE, silent = TRUE)
  expect_s3_class(prior, "prior_linear_density")
  fitted <- print_prior(object, parameter_mods = "x", silent = TRUE)
  expect_equal(BayesTools::prior_density_ordinate(prior, .5)$log_density,
    BayesTools::lpdf(fitted, 1) + log(2), tolerance = 1e-10)
  for (expression in list(quote(print_prior(object, "random", standardized_coefficients = FALSE)),
                          quote(print_prior(object, standardized_coefficients = FALSE)))) {
    expect_error(eval(expression), "Select an individual random-effect quantity", fixed = TRUE)
  }
  unfitted <- print_prior(replay$prior_object, parameter_mods = "x", standardized_coefficients = FALSE, silent = TRUE)
  expect_equal(BayesTools::prior_density_ordinate(unfitted, .5)$log_density,
    BayesTools::prior_density_ordinate(prior, .5)$log_density)
})

test_that("scaling fixed predictors preserves the declared prior of unchanged random blocks", {

  fit <- review_bma_gate_replay(moderator = TRUE)$object
  all_priors <- print_prior(fit, standardized_coefficients = FALSE, silent = TRUE)
  expect_identical(all_priors$random, fit$priors$random)
  expect_identical(print_prior(fit, "random", standardized_coefficients = FALSE, silent = TRUE),
    fit$priors$random)

  # A HAR block uses time as an index even when the fixed time trend is standardized.
  dat <- data.frame(yi = c(.1, .2, .1, .3), study = rep(1:2, each = 2), time = rep(1:2, 2))
  har <- brma.mv(yi = yi, V = diag(.04, 4), mods = ~ time, random = ~ har(time | study),
    data = dat, measure = "GEN", prior_unit_information_sd = 1, only_priors = TRUE, silent = TRUE)
  expect_identical(print_prior(har, "random", standardized_coefficients = FALSE, silent = TRUE),
    har$priors$random)
  # The treatment factor is unchanged in both predictor scales.
  dat$f <- factor(c("a", "b", "c", "a"))
  plain <- brma(yi = yi, sei = rep(.2, 4), mods = ~ time + f, data = dat,
    measure = "GEN", prior_unit_information_sd = 1, only_priors = TRUE, silent = TRUE)
  expect_identical(print_prior(plain, "f", standardized_coefficients = FALSE, silent = TRUE),
    print_prior(plain, "f", silent = TRUE))
})

test_that("printed and plotted original-scale coefficient priors retain their ordinates and atoms", {

  dat <- data.frame(yi = c(.1, .3, .2, .4), x = c(1, 2, 3, 4))
  obj <- BMA.norm(yi = yi, sei = rep(.2, 4), mods = ~ x, data = dat, measure = "GEN",
    prior_effect = prior("point", list(.3)), prior_effect_null = NULL,
    prior_mods = list(x = prior("normal", list(1, .4), prior_weights = 3)),
    prior_mods_null = list(x = prior("point", list(0), prior_weights = 1)),
    prior_unit_information_sd = 1, only_priors = TRUE, silent = TRUE)
  setup <- review_compile_object(obj)
  priors <- c(setup$compiled$mu$prior_list, .create_fit_priors(obj$data, obj$priors))
  monitors <- BayesTools::JAGS_to_monitor(priors)
  # Every prior here is scalar. Keep the component indicators and their
  # coordinates in the fitted map used by the public print/plot selectors.
  samples <- matrix(1, 8, length(monitors), dimnames = list(NULL, monitors))
  samples[, "mu_intercept"] <- .3
  fit <- review_attach_replay(setup, samples)
  s <- stats::sd(dat$x)
  ratio <- mean(dat$x) / s
  for (model in list(obj, fit)) {
    for (target in c("x", "intercept")) {
      slope <- target == "x"
      slab_mean <- if (slope) 1 / s else .3 - ratio
      slab_sd   <- if (slope) .4 / s else ratio * .4
      spike     <- if (slope) 0 else .3
      printed <- capture.output(law <- print_prior(model, parameter_mods = target, standardized_coefficients = FALSE))
      expected_header <- if (slope) {
        paste0("mu_x [original] = ", format(1 / s, digits = 8), " * mu_x [fitted]")
      } else {
        paste0("mu_intercept [original] = mu_intercept [fitted] - ",
          format(ratio, digits = 8), " * mu_x [fitted]")
      }
      expect_identical(printed[[1L]], expected_header)
      expect_identical(grep("^  [^ ].*:$", printed, value = TRUE),
        if (slope) "  mu_x [fitted]:" else c("  mu_intercept [fitted]:", "  mu_x [fitted]:"))
      expect_true(all(c("(3/4) * Normal(1, 0.4)", "(1/4) * Spike(0)") %in% trimws(printed)))
      expect_equal(BayesTools::prior_density_ordinate(law, spike)$point_mass, .25)
      expect_equal(exp(BayesTools::prior_density_ordinate(law, slab_mean)$log_density),
        .75 * stats::dnorm(slab_mean, slab_mean, slab_sd), tolerance = 1e-10)
      plot <- plot_prior(model, parameter_mods = target, standardized_coefficients = FALSE,
        plot_type = "ggplot")
      layers <- .random_prior_layers(plot)
      expect_equal(layers$curve$y, .75 * stats::dnorm(layers$curve$x, slab_mean, slab_sd),
        tolerance = 1e-6)
      expect_length(layers$arrows, 1L)
      expect_equal(layers$arrows[[1L]]$x, spike)
      expect_equal(layers$arrows[[1L]]$yend / plot$bt_scale_y2_state$scale_y2, .25)
    }
  }
  changed <- BMA.norm(yi = yi, sei = rep(.2, 4), mods = ~ x, data = dat, measure = "GEN",
    prior_effect = prior("point", list(.3)), prior_effect_null = NULL,
    prior_mods = list(x = prior("normal", list(2, .7), prior_weights = 3)),
    prior_mods_null = list(x = prior("point", list(0), prior_weights = 1)),
    prior_unit_information_sd = 1, only_priors = TRUE, silent = TRUE)
  text <- capture.output(print_prior(changed, "x", standardized_coefficients = FALSE))
  expect_true("(3/4) * Normal(2, 0.7)" %in% trimws(text))
  expect_false(identical(text, capture.output(print_prior(obj, "x", standardized_coefficients = FALSE))))
})

test_that("state-dependent original-scale coefficient priors print the resulting measure", {

  dat <- data.frame(x = c(10, 20, 30), yi = c(5, 5, 5))
  slope <- prior("point", list(2))
  attr(slope, "multiply_by") <- "tau"
  obj <- brma(yi = yi, sei = rep(1, 3), mods = ~ x, data = dat, measure = "GEN",
    prior_effect = prior("point", list(5)), prior_mods = list(x = slope),
    prior_heterogeneity = prior("normal", list(0, 1), list(0, Inf)),
    prior_unit_information_sd = 1, only_priors = TRUE, silent = TRUE)
  text <- capture.output(law <- print_prior(obj, parameter_mods = "intercept", standardized_coefficients = FALSE))
  expect_identical(text[1L], "mu_intercept [original]")
  expect_match(text[2L], "Prior density on the plotting grid: f(", fixed = TRUE)
  expect_silent(print_prior(obj, parameter_mods = "intercept", standardized_coefficients = FALSE, silent = TRUE))
  expect_equal(BayesTools::prior_density_ordinate(law, 1)$log_density,
    stats::dnorm(1, log = TRUE) + log(2) - log(4), tolerance = 1e-12)
})

test_that("original-scale interaction priors name the same coefficient on both scales", {

  dat <- data.frame(yi = seq(.1, .6, .1), x = 1:6, f = factor(rep(c("a", "b"), 3L)))
  model <- brma(yi = yi, sei = rep(.2, 6L), mods = ~ x * f, data = dat, measure = "GEN",
    prior_unit_information_sd = 1, only_priors = TRUE, silent = TRUE)
  text <- capture.output(print_prior(model, "x:f", standardized_coefficients = FALSE))
  expect_match(text[1L], "mu_x:f [original] =", fixed = TRUE)
  expect_match(text[1L], "mu_x:f [fitted]", fixed = TRUE)
})

test_that("only_priors objects point to the random-effect specification", {

  skip_on_cran()
  data <- data.frame(
    yi    = c(0.10, 0.25, 0.15, 0.30, 0.05),
    sei   = c(0.2, 0.25, 0.22, 0.28, 0.17),
    study = c("s1", "s1", "s2", "s2", "s3")
  )
  random <- brma.mv(
    yi = yi, V = diag(data[["sei"]]^2), random = ~ 1 | study, data = data,
    measure = "GEN", prior_unit_information_sd = 1, only_priors = TRUE
  )

  for (call in list(
    quote(plot_prior(random, "tau")),
    quote(print_prior(random, "tau", silent = TRUE))
  )) {
    error <- tryCatch(eval(call), error = identity)
    expect_identical(class(error), c("simpleError", "error", "condition"))
    expect_match(
      conditionMessage(error), "The specified parameter 'tau' is not available."
    )
    expect_match(
      conditionMessage(error),
      "print_prior(object, parameter = \"random\")", fixed = TRUE
    )
  }
  expect_s3_class(
    print_prior(random, parameter = "random", silent = TRUE), "prior_random"
  )

  # objects without random-effect priors give the released message only
  plain <- BMA(
    yi = yi, sei = sei, data = data, measure = "SMD", only_priors = TRUE
  )
  error <- tryCatch(print_prior(plain, "tau2", silent = TRUE), error = identity)
  expect_identical(conditionMessage(error),
    "Unknown prior parameter 'tau2'. Available parameters are: 'mu', 'tau'.")
  expect_false(grepl("random", conditionMessage(error), fixed = TRUE))
})

test_that("allocation derivations retain cycle, unknown-parent, and supported-depth causes", {

  allocation <- function(name, parent = NULL) list(label = name,
    parent = if (is.null(parent)) NULL else list(allocation = parent))
  spec <- list(formula_parameter = "mu")
  definitions <- lapply(seq_len(17L), function(i) allocation(as.character(i),
    if (i == 1L) NULL else as.character(i - 1L)))
  design <- list(mu = list(parameter = "mu", random_allocations = definitions))
  # Resolving the root on the last supported iteration is valid.
  expect_length(.brma_random_allocation_chain(design, spec, definitions[[16L]]), 16L)
  error <- tryCatch(.brma_random_allocation_chain(design, spec, definitions[[17L]]), error = identity)
  expect_s3_class(error, "RoBMA_random_allocation_depth_unavailable")
  expect_s3_class(error, "RoBMA_random_prior_derivation_error")
  expect_identical(error$reason, "unsupported_depth")
  expect_identical(error$supported_depth, 16L)
  expect_identical(conditionMessage(error), paste0(
    "Random-effect allocation prior derivation is unavailable: ",
    "the parent chain exceeds the supported depth of 16 allocations."))
  cyclical <- allocation("cycle", "cycle")
  design$mu$random_allocations <- list(cyclical)
  error <- tryCatch(.brma_random_allocation_chain(design, spec, cyclical), error = identity)
  expect_s3_class(error, "RoBMA_random_allocation_cycle")
  expect_s3_class(error, "RoBMA_random_prior_derivation_error")
  expect_identical(error$reason, "parent_cycle")
  expect_identical(conditionMessage(error), "Random-effect allocation metadata contain a parent cycle.")
  error <- tryCatch(.brma_random_allocation_chain(design, spec,
    allocation("leaf", "absent")), error = identity)
  expect_s3_class(error, "RoBMA_random_allocation_parent_unavailable")
  expect_identical(error$reason, "unknown_parent")
  expect_identical(conditionMessage(error), "Random-effect allocation metadata reference unknown parent 'absent'.")
})

test_that("random variance derivations preserve tau2 inside grouping names", {

  dat <- data.frame(yi = c(.1, .2, .3, .4), study = c("a", "a", "b", "b"), esid = 1:4)
  setup <- review_compile_object(brma.mv(yi = yi, V = diag(.04, 4L),
    random = list(tau2_study = ~ id(1 | study), other = ~ id(1 | esid)),
    data = dat, measure = "GEN", prior_unit_information_sd = 1,
    prior_heterogeneity = BayesTools::prior_random(sd = BayesTools::prior("normal",
      list(mean = 0, sd = 1), list(lower = 0, upper = Inf))),
    only_priors = TRUE, silent = TRUE))
  priors <- c(setup$compiled$mu$prior_list,
    .create_fit_priors(setup$object$data, setup$object$priors))
  # Include the compiler-declared random monitors, rather than attaching
  # prior columns alone to a random-effect model.
  terms <- setup$compiled$mu$formula_design$random_effects
  latent_bases <- vapply(terms, function(term) paste0(term$parameter_stem, "_xRE_Zx"), character(1L))
  latent <- unlist(lapply(terms, function(term) {
    index <- expand.grid(group = seq_len(term$n_groups), column = seq_len(term$n_columns))
    paste0(term$parameter_stem, "_xRE_Zx[", index$group, ",", index$column, "]")
  }), use.names = FALSE)
  additional <- unique(unlist(lapply(setup$compiled, `[[`, "add_parameters")))
  columns <- unique(c(review_prior_columns(priors), setdiff(additional, latent_bases), latent))
  samples <- matrix(.5, 24L, length(columns), dimnames = list(NULL, columns))
  object <- review_attach_replay(setup, samples)
  BayesTools::JAGS_validate_fit_contract(object$fit, requires = c(
    "name_encoding", "formula_name_map", "formula_design", "parameter_map", "draw_geometry"))
  quantities <- BayesTools::parameter_catalog(object$fit)$quantities
  quantities <- quantities[quantities$quantity == "var", , drop = FALSE]
  available <- .brma_random_parameter_specs(quantities)
  selected <- available$parameter[available$quantity == "var" &
    grepl("tau2_study", available$label, fixed = TRUE)]
  expect_length(selected, 1L)
  label <- available$label[match(selected, available$parameter)]
  text <- capture.output(print_prior(object, parameter = selected))
  expect_identical(text[1L], paste0(label, " = (tau2_study: tau)^2"))
  expect_identical(text[2L], "  tau2_study: tau:")
})

test_that("allocation derivation preserves unexpected source errors", {

  error <- structure(list(message = "Synthetic source programming failure.", call = NULL),
    class = c("review_source_programming_error", "error", "condition"))
  testthat::local_mocked_bindings(
    .marginalized_random_effect_allocation_factors = function(...) stop(error),
    .marginalized_random_effect_has_allocation = function(...) TRUE,
    .brma_random_parameter_component_column = function(...) 1L,
    .package = "RoBMA")
  actual <- tryCatch(.brma_random_prior_derivation(
    object = list(fit = list()), spec = list(quantity = "sd", allocation_derived = TRUE),
    provenance = list(term = list(sd_binding = list(allocations = list(list()))))),
    error = identity)
  expect_identical(actual, error)
})
