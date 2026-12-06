context("Prior plotting")

source(testthat::test_path("helper-visuals.R"))

test_that("stored GLMM outcome priors retain prior-facing ownership", {

  objects <- list(
    brma.glmm(ai = 1:3, ci = 2:4, n1i = rep(10, 3), n2i = rep(12, 3),
      measure = "OR", prior_unit_information_sd = 1,
      only_priors = TRUE, silent = TRUE),
    brma.glmm(x1i = 1:3, x2i = 2:4, t1i = rep(10, 3), t2i = rep(12, 3),
      measure = "IRR", prior_unit_information_sd = 1,
      only_priors = TRUE, silent = TRUE)
  )
  for (object in objects) {
    # the non-centred estimate-level effect `theta` is an internal auxiliary
    # prior, not a declared one
    expect_true("theta" %in% names(object$priors$outcome))
    declared <- setdiff(names(object$priors$outcome), "theta")
    selected <- withVisible(print_prior(object, silent = TRUE))
    expect_false(selected$visible)
    expect_identical(selected$value, object$priors$outcome[declared])
    expect_error(print_prior(object, parameter = "theta", silent = TRUE),
      "The specified parameter 'theta' is not available.", fixed = TRUE)
    expect_error(plot_prior(object, parameter = "theta", plot_type = "ggplot"),
      "The specified parameter 'theta' is not available.", fixed = TRUE)
    for (parameter in setdiff(declared, c("mu", "tau"))) {
      expect_output(result <- withVisible(print_prior(
        object, parameter = parameter, silent = TRUE
      )), NA)
      expect_false(result$visible)
      expect_identical(result$value, object$priors$outcome[[parameter]])
      expect_s3_class(plot_prior(object, parameter = parameter,
        plot_type = "ggplot"), "ggplot")
    }
  }

  object <- brma.glmm(ai = ai, ci = ci, n1i = n1i, n2i = n2i, mods = ~ pi,
    data = data.frame(ai = 1:3, ci = 2:4, n1i = 10, n2i = 12, pi = 1:3),
    measure = "OR", prior_unit_information_sd = 1,
    prior_mods = list(pi = prior("normal", list(mean = 2, sd = 1))),
    only_priors = TRUE, silent = TRUE)
  expect_identical(print_prior(object, parameter = "pi", silent = TRUE),
    object$priors$outcome$pi)
  expect_identical(print_prior(object, parameter_mods = "pi", silent = TRUE),
    object$priors$mods$pi)
  expect_identical(print_prior(object, parameter = "pi", component = "mods",
    silent = TRUE), object$priors$mods$pi)
  selected <- print_prior(object, silent = TRUE)
  expect_identical(selected$mu_pi, object$priors$mods$pi)
  expect_identical(selected$pi, object$priors$outcome$pi)
})

test_that("multilevel prior listings leave out the auxiliary cluster-effect prior", {

  object <- brma(yi = c(.1, .3, -.2, .4, .2, 0), sei = rep(.2, 6L),
    cluster = c(1, 1, 2, 2, 3, 3), measure = "GEN",
    prior_unit_information_sd = 1, only_priors = TRUE, silent = TRUE)
  outcome <- object$priors$outcome
  # `gamma` is the fixed N(0, 1) prior of the non-centred cluster effects
  expect_true("gamma" %in% names(outcome))
  expect_true("rho" %in% names(outcome))

  selected <- print_prior(object, silent = TRUE)
  expect_identical(names(selected), setdiff(names(outcome), "gamma"))
  expect_identical(selected, outcome[names(selected)])
  expect_identical(print_prior(object, parameter = "rho", silent = TRUE), outcome$rho)
  expect_s3_class(plot_prior(object, parameter = "rho", plot_type = "ggplot"), "ggplot")

  message <- "The specified parameter 'gamma' is not available."
  expect_error(print_prior(object, parameter = "gamma", silent = TRUE), message,
    fixed = TRUE)
  expect_error(plot_prior(object, parameter = "gamma", plot_type = "ggplot"), message,
    fixed = TRUE)
})

test_data <- data.frame(
  effect     = c(0.10, 0.25, 0.15, 0.30, 0.05),
  std_err    = sqrt(c(0.04, 0.06, 0.05, 0.08, 0.03)),
  mod_cont   = c(1.5, 2.3, 1.8, 3.1, 0.9),
  mod_factor = factor(c("A", "B", "A", "B", "A")),
  scale_var  = c(0.5, 1.0, 0.8, 1.2, 0.6),
  stringsAsFactors = FALSE
)

test_that("unfitted formula prior aliases retain their declared owners", {

  object <- brma(yi = effect, sei = std_err, mods = ~ scale_var,
    scale = ~ scale_var, data = test_data, measure = "GEN",
    prior_unit_information_sd = 1, only_priors = TRUE, silent = TRUE)
  expect_identical(print_prior(object, "effect", silent = TRUE),
    print_prior(object, "mu_intercept", silent = TRUE))
  expect_identical(print_prior(object, "heterogeneity", silent = TRUE),
    print_prior(object, "log_tau_intercept", silent = TRUE))
  both <- "is available in both moderator and scale priors. Use 'parameter_mods' or 'parameter_scale'."
  expect_error(print_prior(object, "intercept", silent = TRUE), both, fixed = TRUE)
  expect_error(print_prior(object, "scale_var", silent = TRUE), both, fixed = TRUE)
  no_intercept <- brma(yi = effect, sei = std_err, mods = ~ 0 + mod_cont,
    data = test_data, measure = "GEN", prior_unit_information_sd = 1,
    only_priors = TRUE, silent = TRUE)
  expect_identical(print_prior(no_intercept, "effect", silent = TRUE),
    print_prior(no_intercept, "mu_intercept", silent = TRUE))
  random <- brma.mv(yi = effect, V = diag(test_data$std_err^2),
    random = ~ 1 | mod_factor, data = test_data, measure = "GEN",
    prior_unit_information_sd = 1, only_priors = TRUE, silent = TRUE)
  expect_identical(print_prior(random, "effect", silent = TRUE),
    print_prior(random, "mu_intercept", silent = TRUE))
})

.is_ggplot <- function(x) {

  inherits(x, "ggplot")
}

.ggplot_x_range <- function(x) {

  build_data <- ggplot2::ggplot_build(x)[["data"]]
  x_values   <- unlist(lapply(build_data, function(layer) layer[["x"]]))

  range(x_values, finite = TRUE)
}

test_that("posterior plots accept secondary probability-axis controls", {

  expect_true(all(c("ylim2", "ylab2") %in% .plot_dots_allowed()))
})

test_that("plot_prior plots outcome priors from only_priors objects", {

  skip_on_cran()

  priors <- BMA(
    yi = effect, sei = std_err, data = test_data,
    measure = "SMD", only_priors = TRUE
  )

  expect_true(.is_ggplot(plot_prior(priors, parameter = "mu",  plot_type = "ggplot")))
  expect_true(.is_ggplot(plot_prior(priors, parameter = "tau", plot_type = "ggplot")))

  probability_plot <- plot_prior(
    priors,
    parameter = "mu",
    plot_type = "ggplot",
    ylim      = c(0, 12.5),
    ylim2     = c(0, 1)
  )
  expect_equal(attr(probability_plot, "scale_y2"), 15.4)

  plots <- plot_prior(priors, parameter = c("mu", "tau"), plot_type = "ggplot")
  expect_named(plots, c("mu", "tau"))
  expect_true(all(vapply(plots, .is_ggplot, logical(1))))

  .with_temp_plot_device(
    expect_silent(plot_prior(priors, parameter = "mu"))
  )

  expect_vdiffr_snapshot("plot_prior_outcome_base", function() {
    plot_prior(priors, parameter = "mu")
  })
  expect_vdiffr_snapshot(
    "plot_prior_outcome_ggplot",
    plot_prior(priors, parameter = "mu", plot_type = "ggplot")
  )
})

test_that("plot_prior selects moderator and scale priors", {

  skip_on_cran()

  reg_priors <- BMA(
    yi = effect, sei = std_err,
    mods = ~ mod_cont + mod_factor,
    data = test_data, measure = "SMD", only_priors = TRUE
  )

  expect_true(.is_ggplot(plot_prior(reg_priors, parameter = "mu", plot_type = "ggplot")))
  expect_true(.is_ggplot(plot_prior(reg_priors, parameter_mods = "mod_cont", plot_type = "ggplot")))
  expect_true(.is_ggplot(plot_prior(reg_priors, parameter = "mod_factor", plot_type = "ggplot")))
  expect_true(.is_ggplot(plot_prior(reg_priors, parameter = "mod_factor", standardized_coefficients = FALSE, plot_type = "ggplot")))

  brma_factor_priors <- brma(
    yi = effect, sei = std_err,
    mods = ~ mod_factor,
    data = test_data, measure = "SMD",
    set_contrast_factor_predictors = "meandif",
    only_priors = TRUE
  )

  .with_temp_plot_device(
    expect_silent(plot_prior(brma_factor_priors, parameter_mods = "mod_factor"))
  )

  expect_error(
    plot_prior(reg_priors, parameter_mods = "missing", plot_type = "ggplot"),
    regexp = "not available"
  )
  expect_error(
    plot_prior(reg_priors, parameter_mods = "mod_cont", standardized_coefficients = "no", plot_type = "ggplot"),
    regexp = "standardized_coefficients"
  )

  default_plot      <- plot_prior(reg_priors, parameter_mods = "mod_cont", plot_type = "ggplot")
  standardized_plot <- plot_prior(reg_priors, parameter_mods = "mod_cont", standardized_coefficients = TRUE,  plot_type = "ggplot")
  raw_plot          <- plot_prior(reg_priors, parameter_mods = "mod_cont", standardized_coefficients = FALSE, plot_type = "ggplot")

  expect_equal(.ggplot_x_range(default_plot), .ggplot_x_range(standardized_plot))
  expect_gt(diff(.ggplot_x_range(raw_plot)), diff(.ggplot_x_range(standardized_plot)))

  expect_vdiffr_snapshot(
    "plot_prior_moderator_standardized",
    standardized_plot
  )

  scale_priors <- suppressWarnings(BMA(
    yi = effect, sei = std_err,
    scale = ~ scale_var,
    data = test_data, measure = "SMD", only_priors = TRUE
  ))

  expect_true(.is_ggplot(plot_prior(scale_priors, parameter = "tau", plot_type = "ggplot")))
  expect_true(.is_ggplot(plot_prior(scale_priors, component = "scale", plot_type = "ggplot")))
  expect_true(.is_ggplot(plot_prior(scale_priors, parameter_scale = "scale_var", plot_type = "ggplot")))
  expect_true(.is_ggplot(plot_prior(scale_priors, parameter_scale = "scale_var", standardized_coefficients = FALSE, plot_type = "ggplot")))

  both_priors <- suppressWarnings(BMA(
    yi = effect, sei = std_err,
    mods = ~ scale_var, scale = ~ scale_var,
    data = test_data, measure = "SMD", only_priors = TRUE
  ))

  expect_error(
    plot_prior(both_priors, parameter = "scale_var", plot_type = "ggplot"),
    "The term 'scale_var' is available in both moderator and scale priors. Use 'parameter_mods' or 'parameter_scale'.",
    fixed = TRUE
  )
  expect_true(.is_ggplot(plot_prior(
    both_priors, parameter = "scale_var", component = "mods",
    plot_type = "ggplot"
  )))
  expect_true(.is_ggplot(plot_prior(
    both_priors, parameter = "scale_var", component = "location",
    plot_type = "ggplot"
  )))
  expect_true(.is_ggplot(plot_prior(
    both_priors, parameter = "scale_var", component = "scale",
    plot_type = "ggplot"
  )))
})

test_that("plot_prior shows original-scale coefficients next to multi-level factors", {

  skip_on_cran()

  # A factor with three levels has two fitted coefficient coordinates
  # ('mu_mod_factor3[1]', 'mu_mod_factor3[2]'). The original-scale prior of
  # the other coefficients goes through the fitted design: with the
  # standardized predictor (x - m) / s, b_x = b_x_std / s and
  # b_intercept = b_intercept_std - m / s * b_x_std.
  factor_data <- data.frame(
    effect      = c(0.10, 0.25, 0.15, 0.30, 0.05, 0.20),
    std_err     = sqrt(c(0.04, 0.06, 0.05, 0.08, 0.03, 0.05)),
    mod_cont    = c(1.5, 2.3, 1.8, 3.1, 0.9, 2.0),
    mod_factor3 = factor(c("A", "B", "C", "A", "B", "C")),
    stringsAsFactors = FALSE
  )
  m <- mean(factor_data[["mod_cont"]])
  s <- stats::sd(factor_data[["mod_cont"]])

  for (contrast in c("meandif", "treatment")) {
    priors <- brma(
      yi = effect, sei = std_err,
      mods = ~ mod_factor3 + mod_cont,
      data = factor_data, measure = "SMD",
      set_contrast_factor_predictors = contrast,
      only_priors = TRUE
    )
    prior_list <- .fitted_formula_design(priors, "mu")[["prior_list"]]
    slope      <- prior_list[["mu_mod_cont"]]
    intercept  <- prior_list[["mu_intercept"]]
    expect_identical(slope[["distribution"]], "normal")
    expect_identical(intercept[["distribution"]], "normal")

    slope_plot <- plot_prior(
      priors, parameter_mods = "mod_cont",
      standardized_coefficients = FALSE, plot_type = "ggplot"
    )
    slope_data <- ggplot2::layer_data(slope_plot, 1)
    expect_equal(
      slope_data[["y"]],
      stats::dnorm(
        slope_data[["x"]],
        mean = slope[["parameters"]][["mean"]] / s,
        sd   = slope[["parameters"]][["sd"]] / s
      ),
      tolerance = 1e-10,
      info      = contrast
    )

    intercept_plot <- plot_prior(
      priors, parameter = "mu",
      standardized_coefficients = FALSE, plot_type = "ggplot"
    )
    intercept_data <- ggplot2::layer_data(intercept_plot, 1)
    expect_equal(
      intercept_data[["y"]],
      stats::dnorm(
        intercept_data[["x"]],
        mean = intercept[["parameters"]][["mean"]] -
          m / s * slope[["parameters"]][["mean"]],
        sd   = sqrt(intercept[["parameters"]][["sd"]]^2 +
                      (m / s * slope[["parameters"]][["sd"]])^2)
      ),
      tolerance = 1e-10,
      info      = contrast
    )
  }
})

test_that("plot_prior refuses original-scale plots that would show the standardized prior", {

  skip_on_cran()

  # A factor with three or more levels has the fitted coordinates
  # '<term>[k]'. Next to its interaction with a standardized predictor 'x', the
  # original-scale factor coordinates are the fitted ones minus m / s times the
  # interaction coordinates (m and s are the mean and sd of 'x'), and the
  # interaction coordinates are rescaled by 1 / s; the prior of the term alone
  # is then not its original-scale prior. It stops with the original-scale
  # refusal instead of plotting the standardized prior. Terms whose coordinates
  # the standardization leaves unchanged keep their plot.
  interaction_data <- data.frame(
    effect  = c(0.10, 0.25, 0.15, 0.30, 0.05, 0.20, 0.12, 0.40, 0.22, 0.18, 0.09, 0.31),
    std_err = sqrt(c(0.04, 0.06, 0.05, 0.08, 0.03, 0.05, 0.04, 0.07, 0.05, 0.06, 0.04, 0.05)),
    x       = c(1.5, 2.3, 1.8, 3.1, 0.9, 2.0, 4.2, 2.7, 3.3, 1.1, 2.9, 0.4),
    z       = c(0.3, -0.2, 0.8, 0.1, -0.5, 0.4, 0.9, -0.1, 0.2, 0.6, -0.3, 0.7),
    f2      = factor(rep(c("x", "y"), 6)),
    f3      = factor(rep(c("A", "B", "C"), 4)),
    g3      = factor(rep(c("u", "v", "w"), each = 4)),
    stringsAsFactors = FALSE
  )
  fit_priors <- function(fun, ...) {
    suppressWarnings(fun(
      yi = effect, sei = std_err, data = interaction_data, measure = "SMD",
      only_priors = TRUE, ...
    ))
  }
  unavailable_classes <- c(
    "RoBMA_density_method_original_scale",
    "RoBMA_density_method_unavailable",
    "error", "condition"
  )
  unavailable_message <- function(term) {
    paste0(
      "The original-scale prior of '", term, "' is unavailable: the ",
      "standardization of continuous predictors changes its fitted ",
      "coordinates (for a factor, through its interaction with a ",
      "standardized predictor). Use 'standardized_coefficients = TRUE' to ",
      "plot the prior on the standardized scale."
    )
  }
  expect_refused <- function(expr, term, info) {
    error <- tryCatch(expr, error = identity)
    expect_identical(class(error), unavailable_classes, info = info)
    expect_identical(conditionMessage(error), unavailable_message(term), info = info)
    expect_null(conditionCall(error), info = info)
  }
  original_plot <- function(priors, ...) {
    plot_prior(priors, ..., standardized_coefficients = FALSE, plot_type = "ggplot")
  }
  standardized_plot <- function(priors, ...) {
    plot_prior(priors, ..., standardized_coefficients = TRUE, plot_type = "ggplot")
  }
  layer_xy <- function(plot) {
    ggplot2::layer_data(plot, 1)[c("x", "y")]
  }

  # The rule is decided per fitted coordinate of the design, which the contrast
  # sets, before the plot type matters: the selection through `parameter` rather
  # than `parameter_mods` and the base-graphics plot reach the check that the
  # ggplot route reaches, and print_prior() calls it from its own call site.
  # Treatment contrasts run every route and formula below. Each other contrast
  # runs the refusals of the factor and of its interaction through the ggplot
  # route, the plots that remain available, and the unchanged design
  # `f3 * g3 + x` (a factor-by-factor interaction next to a standardized
  # predictor), so that every coding of the factor keeps both outcomes. The
  # refusals are the cost of this test (about 0.4 s each).
  unchanged <- list(
    list(formula = ~ f3 + x,      terms = "f3"),
    list(formula = ~ f3 * g3,     terms = c("f3", "f3:g3")),
    list(formula = ~ f3 * g3 + x, terms = c("f3", "f3:g3"))
  )
  for (contrast in c("treatment", "meandif", "orthonormal")) {
    all_routes <- contrast == "treatment"
    # a factor interacted with a standardized predictor: the factor and the
    # interaction term are refused on the original scale, the other terms are
    # transformed as before
    priors <- fit_priors(
      brma, mods = ~ f3 * x, set_contrast_factor_predictors = contrast
    )
    expect_refused(original_plot(priors, parameter_mods = "f3"), "f3", contrast)
    if (all_routes) {
      expect_error(print_prior(priors, parameter_mods = "f3", standardized_coefficients = FALSE),
        "to print the prior on the standardized scale", fixed = TRUE)
      expect_refused(original_plot(priors, parameter = "f3"), "f3", contrast)
    }
    expect_refused(original_plot(priors, parameter_mods = "f3:x"), "f3:x", contrast)
    if (all_routes) {
      .with_temp_plot_device(expect_refused(
        plot_prior(priors, parameter_mods = "f3", standardized_coefficients = FALSE),
        "f3", contrast
      ))
    }
    expect_true(.is_ggplot(standardized_plot(priors, parameter_mods = "f3")), info = contrast)
    expect_true(.is_ggplot(plot_prior(priors, parameter_mods = "f3", plot_type = "ggplot")), info = contrast)
    expect_true(.is_ggplot(standardized_plot(priors, parameter_mods = "f3:x")), info = contrast)
    expect_true(.is_ggplot(original_plot(priors, parameter_mods = "x")), info = contrast)
    expect_true(.is_ggplot(original_plot(priors, parameter = "mu")), info = contrast)

    # coordinates that the standardization leaves unchanged: the fitted prior
    # is the original-scale prior and is plotted as before
    for (case in if (all_routes) unchanged else unchanged[3L]) {
      priors <- fit_priors(
        brma, mods = case[["formula"]], set_contrast_factor_predictors = contrast
      )
      for (term in case[["terms"]]) {
        info     <- paste(contrast, deparse(case[["formula"]]), term)
        original <- original_plot(priors, parameter_mods = term)
        expect_true(.is_ggplot(original), info = info)
        expect_equal(
          layer_xy(original),
          layer_xy(standardized_plot(priors, parameter_mods = term)),
          info = info
        )
      }
    }
  }

  # a factor with two levels is one coordinate and is transformed as before
  priors <- fit_priors(brma, mods = ~ f2 * x)
  two_level <- original_plot(priors, parameter_mods = "f2")
  expect_true(.is_ggplot(two_level))
  expect_false(isTRUE(all.equal(
    layer_xy(two_level), layer_xy(standardized_plot(priors, parameter_mods = "f2"))
  )))

  # a scale formula and a model-averaged (mixture) prior follow the same rule
  priors <- fit_priors(brma, scale = ~ f3 * x)
  expect_refused(original_plot(priors, parameter_scale = "f3"), "f3", "scale")
  expect_refused(original_plot(priors, parameter = "f3", component = "scale"), "f3", "scale")
  priors <- fit_priors(brma, scale = ~ f3 + x)
  expect_true(.is_ggplot(original_plot(priors, parameter_scale = "f3")))
  priors <- fit_priors(BMA, mods = ~ f3 * x)
  expect_refused(original_plot(priors, parameter = "f3"), "f3", "BMA")
  priors <- fit_priors(BMA, mods = ~ f3 + x)
  expect_true(.is_ggplot(original_plot(priors, parameter = "f3")))

  # further dependencies on standardized predictors (treatment contrasts):
  # several standardized predictors in one interaction, and a factor-by-factor
  # interaction inside a three-way term with a standardized predictor; the
  # terms outside such interactions keep the fitted prior
  further <- list(
    list(formula = ~ f3 * x * z,       refused = c("f3", "f3:x", "f3:z", "f3:x:z"), unchanged = character()),
    list(formula = ~ f3 + x * z,       refused = character(),                        unchanged = "f3"),
    list(formula = ~ f3 * g3 * x,      refused = c("f3", "g3", "f3:g3", "f3:g3:x"),  unchanged = character()),
    list(formula = ~ f3 * g3 + g3 * x, refused = c("g3", "g3:x"),                    unchanged = c("f3", "f3:g3"))
  )
  for (case in further) {
    priors <- fit_priors(brma, mods = case[["formula"]])
    for (term in case[["refused"]]) {
      expect_refused(
        original_plot(priors, parameter_mods = term), term,
        paste(deparse(case[["formula"]]), term)
      )
    }
    for (term in case[["unchanged"]]) {
      info <- paste(deparse(case[["formula"]]), term)
      expect_equal(
        layer_xy(original_plot(priors, parameter_mods = term)),
        layer_xy(standardized_plot(priors, parameter_mods = term)),
        info = info
      )
    }
  }

  # a two-level factor with independent contrasts has two fitted coordinates
  priors <- fit_priors(brma, mods = ~ f2 * x, set_contrast_factor_predictors = "independent")
  expect_refused(original_plot(priors, parameter_mods = "f2"), "f2", "independent")
  priors <- fit_priors(brma, mods = ~ f2 + x, set_contrast_factor_predictors = "independent")
  expect_equal(
    layer_xy(original_plot(priors, parameter_mods = "f2")),
    layer_xy(standardized_plot(priors, parameter_mods = "f2"))
  )
})

test_that("plot_prior selects brma.mv location and component-scale priors", {

  skip_on_cran()

  mv_data <- data.frame(
    effect    = test_data[["effect"]],
    std_err   = test_data[["std_err"]],
    mod_cont  = test_data[["mod_cont"]],
    scale_var = test_data[["scale_var"]],
    study     = c("s1", "s1", "s2", "s2", "s3"),
    site      = c("a", "b", "a", "b", "a"),
    stringsAsFactors = FALSE
  )

  mv_priors <- brma.mv(
    yi                        = effect,
    V                         = diag(std_err^2),
    mods                      = ~ mod_cont,
    random                    = list(study = ~ 1 | study, site = ~ 1 | site),
    scale                     = list(study = ~ scale_var, site = ~ scale_var),
    data                      = mv_data,
    measure                   = "GEN",
    prior_unit_information_sd = 1,
    only_priors               = TRUE
  )

  catalog <- .brma_parameter_catalog(mv_priors)
  expect_equal(
    nrow(.brma_random_parameter_bundle(mv_priors)[["specs"]]),
    0L
  )
  expect_true(any(
    catalog[["parameter"]] == "mu_mod_cont" &
      catalog[["source"]] == "location"
  ))
  expect_true(any(
    catalog[["parameter"]] == "log_tau_study_scale_var" &
      catalog[["formula_parameter"]] == "log_tau_study"
  ))

  expect_true(BayesTools::is.prior(print_prior(
    mv_priors, parameter = "mod_cont", component = "location", silent = TRUE
  )))
  expect_true(BayesTools::is.prior(print_prior(
    mv_priors,
    parameter = "log_tau_study_scale_var",
    component = "scale",
    silent    = TRUE
  )))
  expect_error(
    print_prior(mv_priors, parameter = "scale_var", component = "scale", silent = TRUE),
    "ambiguous"
  )
  expect_error(
    print_prior(mv_priors, component = "scale", silent = TRUE),
    "component-specific scale"
  )

  selected <- print_prior(mv_priors, silent = TRUE)
  expect_true("mu_mod_cont" %in% names(selected))
  expect_true("log_tau_study_scale_var" %in% names(selected))
  expect_true("log_tau_site_scale_var" %in% names(selected))
  expect_s3_class(selected[["random"]], "prior_random")
  expect_s3_class(
    print_prior(mv_priors, parameter = "random", silent = TRUE),
    "prior_random"
  )
  selected_random <- print_prior(
    mv_priors,
    parameter = c("mod_cont", "random"),
    silent    = TRUE
  )
  expect_true(BayesTools::is.prior(selected_random[["mod_cont"]]))
  expect_s3_class(selected_random[["random"]], "prior_random")
  expect_error(
    print_prior(mv_priors, parameter = "random", component = "scale", silent = TRUE),
    "not available"
  )
  expect_error(
    print_prior(mv_priors, parameter = "random", component = "nope", silent = TRUE),
    "should be one of"
  )

  expect_true(.is_ggplot(plot_prior(
    mv_priors,
    parameter                 = "mod_cont",
    component                 = "location",
    standardized_coefficients = FALSE,
    plot_type                 = "ggplot"
  )))
  expect_true(.is_ggplot(plot_prior(
    mv_priors,
    parameter                 = "log_tau_study_scale_var",
    component                 = "scale",
    standardized_coefficients = FALSE,
    plot_type                 = "ggplot"
  )))
})

test_that("print_prior respects regular terms named random", {

  skip_on_cran()

  mv_data <- data.frame(
    effect  = test_data[["effect"]],
    std_err = test_data[["std_err"]],
    random  = test_data[["mod_cont"]],
    study   = c("s1", "s1", "s2", "s2", "s3"),
    stringsAsFactors = FALSE
  )

  mv_priors <- brma.mv(
    yi                        = effect,
    V                         = diag(std_err^2),
    mods                      = ~ random,
    random                    = ~ 1 | study,
    data                      = mv_data,
    measure                   = "GEN",
    prior_unit_information_sd = 1,
    only_priors               = TRUE
  )

  auto_selected <- print_prior(mv_priors, parameter = "random", silent = TRUE)
  mods_selected <- print_prior(
    mv_priors,
    parameter = "random", component = "mods",
    silent    = TRUE
  )

  expect_true(BayesTools::is.prior(auto_selected))
  expect_true(BayesTools::is.prior(mods_selected))
  expect_false(inherits(auto_selected, "prior_random"))
  expect_false(inherits(mods_selected, "prior_random"))
  expect_s3_class(
    print_prior(mv_priors, parameter = "mu_random", silent = TRUE),
    "prior"
  )
  expect_error(
    print_prior(mv_priors, parameter = "random", component = "scale", silent = TRUE),
    "not available"
  )
  expect_true(.is_ggplot(plot_prior(
    mv_priors,
    parameter = "random", component = "mods",
    plot_type = "ggplot"
  )))
})

test_that("plot_prior omits absent scalar scale priors for random brma.mv", {

  skip_on_cran()

  mv_data <- data.frame(
    effect  = test_data[["effect"]],
    std_err = test_data[["std_err"]],
    study   = c("s1", "s1", "s2", "s2", "s3"),
    site    = c("a", "b", "a", "b", "a"),
    stringsAsFactors = FALSE
  )

  mv_priors <- brma.mv(
    yi                        = effect,
    V                         = diag(std_err^2),
    random                    = list(study = ~ 1 | study, site = ~ 1 | site),
    data                      = mv_data,
    measure                   = "GEN",
    prior_unit_information_sd = 1,
    only_priors               = TRUE
  )

  catalog <- .brma_parameter_catalog(mv_priors)
  expect_false("tau" %in% catalog[["parameter"]])

  selected <- print_prior(mv_priors, silent = TRUE)
  expect_true("mu_intercept" %in% names(selected))
  expect_false("tau" %in% names(selected))
  expect_s3_class(selected[["random"]], "prior_random")
  full_printed <- capture.output(print_prior(mv_priors))
  expect_true("random:" %in% full_printed)
  expect_error(
    print_prior(mv_priors, component = "scale", silent = TRUE),
    "does not contain scale priors"
  )
})

test_that("print_prior prints a fitted random specification only once", {

  skip_on_cran()

  mv_data <- data.frame(
    effect  = test_data[["effect"]],
    std_err = test_data[["std_err"]],
    study   = c("s1", "s1", "s2", "s2", "s3"),
    stringsAsFactors = FALSE
  )

  mv_priors <- brma.mv(
    yi                        = effect,
    V                         = diag(std_err^2),
    random                    = ~ 1 | study,
    data                      = mv_data,
    measure                   = "GEN",
    prior_unit_information_sd = 1,
    only_priors               = TRUE
  )
  catalog <- .brma_parameter_catalog(mv_priors)
  random_entries <- catalog[rep(1L, 2L), , drop = FALSE]
  random_entries[["alias"]] <-
    c("(mu) tau(intercept)", "tau(intercept)")
  random_entries[["parameter"]]         <- "(mu) tau(intercept)"
  random_entries[["component"]]         <- "random"
  random_entries[["term"]]              <- "(mu) tau(intercept)"
  random_entries[["source"]]            <- "random"
  random_entries[["formula_parameter"]] <- "mu"
  catalog <- rbind(catalog, random_entries)
  testthat::local_mocked_bindings(
    .brma_parameter_catalog = function(object) catalog,
    .package                = "RoBMA"
  )

  selected <- print_prior(mv_priors, silent = TRUE)
  expect_s3_class(selected[["random"]], "prior_random")
  expect_false("(mu) tau(intercept)" %in% names(selected))
})

test_that("plot_prior supports direct prior objects", {

  skip_on_cran()

  prior_object <- prior("normal", parameters = list(mean = 0, sd = 1))

  expect_true(.is_ggplot(plot_prior(prior_object, plot_type = "ggplot")))
})

test_that("print_prior prints selected priors", {

  skip_on_cran()

  priors <- BMA(
    yi = effect, sei = std_err,
    mods = ~ mod_cont + mod_factor,
    data = test_data, measure = "SMD", only_priors = TRUE
  )

  expect_true(BayesTools::is.prior(print_prior(priors, parameter = "mu", silent = TRUE)))
  expect_true(BayesTools::is.prior(print_prior(priors, parameter_mods = "mod_cont", silent = TRUE)))
  expect_true(BayesTools::is.prior(print_prior(priors, parameter = "mod_factor", silent = TRUE)))

  both_priors <- suppressWarnings(BMA(
    yi = effect, sei = std_err,
    mods = ~ scale_var, scale = ~ scale_var,
    data = test_data, measure = "SMD", only_priors = TRUE
  ))
  expect_true(BayesTools::is.prior(print_prior(
    both_priors, parameter = "scale_var", component = "scale",
    silent = TRUE
  )))
  expect_true(BayesTools::is.prior(print_prior(
    both_priors, component = "scale", silent = TRUE
  )))

  full_output <- capture.output(full_selected <- print_prior(priors, silent = TRUE))
  expect_identical(full_output, character(0))
  expect_named(full_selected, c("mu_intercept", "mu_mod_cont", "mu_mod_factor", "tau"))
  expect_true(all(vapply(full_selected, BayesTools::is.prior, logical(1))))

  full_printed   <- capture.output(print_prior(priors))
  parameter_rows <- grep("^(mu_|tau:)", full_printed, value = TRUE)
  expect_equal(sub(":.*$", "", parameter_rows), names(full_selected))

  printed <- capture.output(print_prior(priors, parameter = "tau"))
  expect_equal(printed[1:3], c(
    "tau:",
    "  alternative:",
    "    (1/2) * Normal(0, 0.35)[0, Inf]"
  ))
  expect_true("  null:" %in% printed)

  selected <- print_prior(priors, parameter = c("mu", "tau"), silent = TRUE)
  expect_named(selected, c("mu", "tau"))
  expect_true(all(vapply(selected, BayesTools::is.prior, logical(1))))

  prior_object <- prior("normal", parameters = list(mean = 0, sd = 1))
  expect_true(BayesTools::is.prior(print_prior(prior_object, silent = TRUE)))
})

test_that("plot_prior handles publication-bias prior components", {

  skip_on_cran()

  priors <- RoBMA(
    yi = effect, sei = std_err, data = test_data,
    measure = "SMD", only_priors = TRUE
  )

  expect_error(
    plot_prior(priors, parameter = "bias", plot_type = "ggplot"),
    regexp = "mixes weight-function and PET-PEESE"
  )
  omega_output <- capture.output(
    omega_plot <- plot_prior(priors, parameter = "omega", plot_type = "ggplot")
  )
  expect_identical(omega_output, character(0))
  expect_true(.is_ggplot(omega_plot))
  expect_true(.is_ggplot(plot_prior(priors, parameter = "PET",   plot_type = "ggplot")))
  expect_true(.is_ggplot(plot_prior(priors, parameter = "PEESE", plot_type = "ggplot")))

  expect_true(BayesTools::is.prior(print_prior(priors, parameter = "bias",  silent = TRUE)))
  expect_true(BayesTools::is.prior(print_prior(priors, parameter = "omega", silent = TRUE)))
  expect_true(BayesTools::is.prior(print_prior(priors, parameter = "PET",   silent = TRUE)))

  expect_vdiffr_snapshot("plot_prior_selection_omega", omega_plot)
})

test_that("PET and PEESE mixtures plot their declared bias-only law", {

  make_object <- function(priors) RoBMA(yi = c(.1, .2, .3),
    sei = c(.1, .15, .2), measure = "GEN", prior_unit_information_sd = 1,
    prior_bias = priors, only_priors = TRUE, silent = TRUE)
  for (kind in c("PET", "PEESE")) for (weight in c(1, 3)) {
    constructor <- if (kind == "PET") prior_PET else prior_PEESE
    object <- make_object(list(
      constructor("normal", list(mean = 0, sd = 1)),
      constructor("normal", list(mean = 0, sd = 2), prior_weights = weight)))
    grid <- c(0, .1, .5, 1)
    plot <- plot_prior(object, kind, plot_type = "ggplot", x_seq = grid)
    line <- ggplot_geom_layer_data(plot, "GeomLine")
    polygon <- ggplot_geom_layer_data(plot, "GeomPolygon")
    probabilities <- c(.5, .025, .975)
    quantiles <- vapply(probabilities, function(p) stats::uniroot(function(q) {
      sum(c(1, weight) / (1 + weight) *
        (2 * stats::pnorm(q / c(1, 2)) - 1)) - p
    }, c(0, 32), tol = 1e-12)$root, numeric(1))
    reference <- outer(grid^(if (kind == "PET") 1 else 2), quantiles)
    actual <- cbind(line$y, polygon$y[1:4], rev(polygon$y[5:8]))
    # Existing backend bisection stops at a 1e-8 scaled bracket width;
    # this is a conservative allowance against the tighter independent root.
    expect_true(all(abs(actual - reference) <= 2e-7 * pmax(1, abs(reference))))
    expect_identical(unname(actual[1, ]), rep(0, 3))
    expect_s3_class(plot_prior(object, kind, individual = TRUE,
      plot_type = "ggplot"), "ggplot")
    shifted <- plot_prior(object, kind, plot_type = "ggplot", x_seq = grid,
      prior_list_mu = replicate(2, prior("point", list(location = .3)),
        simplify = FALSE))
    shifted_line <- ggplot_geom_layer_data(shifted, "GeomLine")
    expect_true(all(abs(shifted_line$y - line$y - .3) < 2e-7))
  }
  object <- RoBMA(yi = c(.1, .2, .3), sei = c(.1, .15, .2),
    measure = "GEN", model_type = "PP", prior_unit_information_sd = 1,
    only_priors = TRUE, silent = TRUE)
  plot <- plot_prior(object, "bias", plot_type = "ggplot", x_seq = c(0, .1, .5, 1))
  expect_true(all(ggplot_geom_layer_data(plot, "GeomLine")$y == 0))
  expect_true(all(ggplot_geom_layer_data(plot, "GeomPolygon")$y[1:4] == 0))
})

test_that("PET and PEESE mixtures follow the effect direction of the object", {

  make_object <- function(kind, direction) {
    constructor <- if (kind == "PET") prior_PET else prior_PEESE
    RoBMA(yi = c(.1, .2, .3) * if (direction == "negative") -1 else 1,
      sei = c(.1, .15, .2), measure = "GEN", effect_direction = direction,
      prior_unit_information_sd = 1, only_priors = TRUE, silent = TRUE,
      prior_bias = list(
        constructor("normal", list(mean = 0, sd = 1)),
        constructor("normal", list(mean = 0, sd = 2), prior_weights = 3)))
  }
  grid <- c(0, .1, .5, 1)
  for (kind in c("PET", "PEESE")) {
    # one object per direction; the plots below only read it
    positive_object <- make_object(kind, "positive")
    negative_object <- make_object(kind, "negative")
    positive <- plot_prior(positive_object, kind, plot_type = "ggplot", x_seq = grid)
    negative <- plot_prior(negative_object, kind, plot_type = "ggplot", x_seq = grid)
    explicit <- plot_prior(negative_object, kind,
      plot_type = "ggplot", x_seq = grid, effect_direction = "negative")
    mirrored <- plot_prior(positive_object, kind,
      plot_type = "ggplot", x_seq = grid, effect_direction = "negative")
    line <- function(plot) ggplot_geom_layer_data(plot, "GeomLine")$y
    band <- function(plot) sort(ggplot_geom_layer_data(plot, "GeomPolygon")$y)
    expect_true(all(line(positive) >= 0), info = kind)
    expect_equal(line(negative), -line(positive), tolerance = 1e-6, info = kind)
    expect_equal(line(negative), line(explicit), info = kind)
    expect_equal(line(negative), line(mirrored), info = kind)
    expect_equal(band(negative), sort(-band(positive)), tolerance = 1e-6, info = kind)
    expect_equal(band(negative), band(explicit), info = kind)
  }
})

test_that("a single PET or PEESE prior follows the effect direction of the object", {

  make_object <- function(kind, direction) {
    constructor <- if (kind == "PET") prior_PET else prior_PEESE
    model <- if (kind == "PET") bPET else bPEESE
    model(yi = c(.1, .2, .3) * if (direction == "negative") -1 else 1,
      sei = c(.1, .15, .2), measure = "GEN", effect_direction = direction,
      prior_unit_information_sd = 1, only_priors = TRUE, silent = TRUE,
      prior_bias = constructor("normal", list(mean = 0, sd = 1)))
  }
  # the prior overlay of plot_pet_peese() on draws replayed around the prior
  overlay <- function(object) {
    setup <- review_compile_object(object)
    priors <- list()
    for (compiled in setup$compiled) priors <- c(priors, compiled$prior_list)
    priors <- c(priors, .create_fit_priors(setup$object$data, setup$object$priors))
    columns <- review_prior_columns(priors)
    samples <- matrix(.1, 30, length(columns), dimnames = list(NULL, columns))
    plot <- plot_pet_peese(review_attach_replay(setup, samples), prior = TRUE,
      plot_type = "ggplot", show_data = FALSE)
    ggplot_geom_layer_data(plot, "GeomLine")
  }
  grid <- c(0, .1, .5, 1)
  line <- function(plot) ggplot_geom_layer_data(plot, "GeomLine")$y
  band <- function(plot) sort(ggplot_geom_layer_data(plot, "GeomPolygon")$y)
  # the curve is linear (PET) or quadratic (PEESE) in the standard error
  slope <- function(data, kind) {
    positive <- data$x > 0
    unname(data$y[positive] / data$x[positive]^(if (kind == "PET") 1 else 2))
  }
  for (kind in c("PET", "PEESE")) {
    constructor <- if (kind == "PET") prior_PET else prior_PEESE
    # one object per direction; the plots below only read it
    positive_object <- make_object(kind, "positive")
    negative_object <- make_object(kind, "negative")
    # the unchanged curve of the prior alone, which has no effect direction
    bare <- plot_prior(constructor("normal", list(mean = 0, sd = 1)),
      plot_type = "ggplot", x_seq = grid)
    positive <- plot_prior(positive_object, kind, plot_type = "ggplot", x_seq = grid)
    negative <- plot_prior(negative_object, kind, plot_type = "ggplot", x_seq = grid)
    explicit <- plot_prior(negative_object, kind,
      plot_type = "ggplot", x_seq = grid, effect_direction = "negative")
    mirrored <- plot_prior(positive_object, kind,
      plot_type = "ggplot", x_seq = grid, effect_direction = "negative")
    expect_equal(line(positive), line(bare), info = kind)
    expect_equal(band(positive), band(bare), info = kind)
    expect_true(all(line(positive) >= 0), info = kind)
    expect_equal(line(negative), -line(positive), tolerance = 1e-6, info = kind)
    expect_equal(line(negative), line(explicit), info = kind)
    expect_equal(line(negative), line(mirrored), info = kind)
    expect_equal(band(negative), sort(-band(positive)), tolerance = 1e-6, info = kind)
    expect_equal(band(negative), band(explicit), info = kind)
    # the prior overlay of plot_pet_peese() (which draws the mean, where
    # plot_prior() draws the median) has the same sign in each direction. Each
    # overlay is a plot with 1000 points on 10000 prior draws, the cost of this
    # test, and BayesTools applies the effect direction as one sign on the PET
    # and the PEESE term alike: PET runs both directions, PEESE the flipped one.
    negative_overlay <- overlay(negative_object)
    expect_true(all(negative_overlay$y <= 0), info = kind)
    if (kind == "PET") {
      positive_overlay <- overlay(positive_object)
      expect_true(all(positive_overlay$y >= 0), info = kind)
      expect_equal(slope(negative_overlay, kind), -slope(positive_overlay, kind),
        tolerance = 1e-6, info = kind)
    }
    expect_identical(sign(slope(negative_overlay, kind)[[1L]]), sign(line(negative)[[4L]]),
      info = kind)
    # coefficient densities do not depend on the direction
    expect_s3_class(plot_prior(negative_object, kind,
      individual = TRUE, plot_type = "ggplot"), "ggplot")
  }
})

test_that("only_priors objects print and plot via prior methods", {

  skip_on_cran()

  priors <- RoBMA(
    yi = effect, sei = std_err, data = test_data,
    measure = "SMD", model_type = "PP", only_priors = TRUE
  )

  expect_s3_class(priors, "only_priors.brma")

  printed <- capture.output(print(priors))
  expect_true(any(grepl("^mu:", printed)))
  expect_true(any(grepl("^bias:", printed)))

  .with_temp_plot_device(
    expect_silent(plot(priors))
  )
  expect_true(.is_ggplot(plot(priors, plot_type = "ggplot")))
})


test_that("summary of an only_priors object prints its title and keeps its priors", {

  skip_on_cran()

  priors <- BMA(
    yi = effect, sei = std_err, data = test_data,
    measure = "SMD", only_priors = TRUE
  )

  # No posterior exists, so summary() shows the model title, as at 4.0.0,
  # instead of failing inside the BayesTools fit accessors, and holds the
  # resolved priors.
  summarized <- summary(priors)

  expect_s3_class(summarized, "summary.brma")
  expect_match(summarized[["name"]], "^Bayesian Model-Averaged Random-Effects Model [(]k = [0-9]+[)]$")
  expect_identical(summarized[["priors"]], priors[["priors"]])
  expect_true(length(summarized[["priors"]]) > 0L)
})

test_that("print_prior of a prior object prints the text of the prior and one line break", {

  mixture <- BayesTools::prior_mixture(
    list(prior("normal", list(0, 1)), prior("spike", list(0))),
    is_null = c(FALSE, TRUE)
  )
  text <- print(mixture, silent = TRUE)

  # the printed text of a mixture ends with a line break of its own, so that
  # a blank line follows it
  lines <- capture.output(returned <- print_prior(mixture))
  expect_identical(returned, mixture)
  expect_identical(lines, capture.output(cat(text, "\n", sep = "")))
  expect_identical(utils::tail(lines, 1L), "")
  expect_identical(
    lines[-length(lines)], unlist(strsplit(text, "\n", fixed = TRUE))
  )

  simple <- prior("normal", list(0, 1))
  expect_identical(
    capture.output(print_prior(simple)),
    capture.output(cat(print(simple, silent = TRUE), "\n", sep = ""))
  )
  expect_identical(capture.output(print_prior(mixture, silent = TRUE)), character())

  # under a label the prior is indented below it, and without a trailing
  # blank line
  labelled <- capture.output(.print_prior_object(mixture, label = "bias"))
  expect_identical(
    labelled,
    c("bias:", paste0("  ", unlist(strsplit(text, "\n", fixed = TRUE))))
  )
  indented <- capture.output(.print_prior_object(simple, label = "tau", indent = "  "))
  expect_identical(indented, c("  tau:", "    Normal(0, 1)"))
})


test_that("transformed prior plots retain explicit parameter labels", {

  skip_if_not_installed("ggplot2")
  object <- brma(yi = c(-.2, .1, .4), sei = rep(.2, 3L), measure = "OR",
    prior_effect = prior("normal", list(mean = 0, sd = 1)),
    prior_unit_information_sd = 1, only_priors = TRUE, silent = TRUE)
  args <- list(x = object, parameter = "mu", transform = "EXP",
    plot_type = "ggplot", x_seq = seq(-2, 2, length.out = 41L))
  explicit <- do.call(plot_prior, c(args, list(par_name = "Reported odds ratio")))
  default <- do.call(plot_prior, args)
  null <- do.call(plot_prior, c(args, list(par_name = NULL)))
  label <- function(plot) plot[["scales"]]$get_scales("x")$name
  expect_identical(label(explicit),
    quote("Reported odds ratio" ~ "~" ~ "transformed(Normal(0, 1))"))
  expect_identical(label(default),
    quote("odds ratio" ~ "~" ~ "transformed(Normal(0, 1))"))
  expect_identical(label(null), label(default))
  layer <- function(plot) {
    index <- which(vapply(plot[["layers"]], function(layer) {
      inherits(layer[["geom"]], "GeomLine")
    }, logical(1L)))[[1L]]
    ggplot2::layer_data(plot, index)[c("x", "y")]
  }
  data <- layer(explicit)
  expect_true(all(data[["x"]] > 0))
  expect_equal(data[["y"]], stats::dlnorm(data[["x"]]), tolerance = 1e-12)
  expect_identical(layer(default), data)
  expect_identical(layer(null), data)
  expect_error(plot_prior(object, parameter = "tau", transform = "EXP",
    plot_type = "ggplot"),
    "'output_measure' and 'transform' are only available for effect-size location priors ('mu' or the meta-regression intercept).",
    fixed = TRUE)
})
