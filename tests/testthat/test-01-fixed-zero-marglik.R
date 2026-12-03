context("Exact marginal likelihood for fixed-zero random effects")

skip_on_cran()
skip_if_not_installed("bridgesampling")

.fixed_zero_marglik_settings <- function() {

  list(
    chains             = 2,
    sample             = 100,
    burnin             = 50,
    adapt              = 100,
    seed               = 1,
    silent             = TRUE,
    convergence_checks = set_convergence_checks(
      max_Rhat = NULL,
      min_ESS  = NULL
    )
  )
}

.expect_exact_fixed_zero_marglik <- function(fit, expected) {

  fit     <- add_marglik(fit)
  marglik <- fit[["marglik"]]
  error   <- tryCatch(bridge_sampler(fit), error = identity)

  expect_identical(marglik[["aggregation"]][["rule"]], "exact_zero_dimensional")
  expect_identical(marglik[["aggregation"]][["n_repetitions"]], 0L)
  expect_s3_class(error, "RoBMA_exact_marglik_no_bridge")
  expect_match(conditionMessage(error), "evaluated exactly")
  expect_equal(logml(fit), expected, tolerance = 1e-12)
}

test_that("fixed-zero cluster and random formulas have exact marginal likelihoods", {

  settings <- .fixed_zero_marglik_settings()
  point_zero <- BayesTools::prior(
    "spike",
    parameters = list(location = 0)
  )
  dat <- data.frame(
    yi        = c(0.10, 0.20, 0.30, 0.40),
    study     = c("s1", "s1", "s2", "s2"),
    criterion = c("c1", "c2", "c1", "c2"),
    estimate  = paste0("e", 1:4)
  )
  sei      <- rep(0.20, nrow(dat))
  expected <- sum(stats::dnorm(dat[["yi"]], mean = 0, sd = sei, log = TRUE))

  cluster_fit <- brma(
    yi                        = dat[["yi"]],
    sei                       = sei,
    cluster                   = dat[["study"]],
    measure                   = "GEN",
    prior_effect              = point_zero,
    prior_heterogeneity       = point_zero,
    prior_unit_information_sd = 1,
    chains                    = settings[["chains"]],
    sample                    = settings[["sample"]],
    burnin                    = settings[["burnin"]],
    adapt                     = settings[["adapt"]],
    seed                      = settings[["seed"]],
    silent                    = settings[["silent"]],
    convergence_checks        = settings[["convergence_checks"]]
  )
  .expect_exact_fixed_zero_marglik(cluster_fit, expected)

  for (random in list(
    ~ 1 | study,
    list(~ 1 | study, ~ 1 | criterion)
  )) {
    random_fit <- brma.mv(
      yi                        = yi,
      V                         = diag(sei^2),
      random                    = random,
      data                      = dat,
      known_v_parameterization  = "latent",
      measure                   = "GEN",
      prior_effect              = point_zero,
      prior_heterogeneity       = point_zero,
      prior_unit_information_sd = 1,
      chains                    = settings[["chains"]],
      sample                    = settings[["sample"]],
      burnin                    = settings[["burnin"]],
      adapt                     = settings[["adapt"]],
      seed                      = settings[["seed"]],
      silent                    = settings[["silent"]],
      convergence_checks        = settings[["convergence_checks"]]
    )
    .expect_exact_fixed_zero_marglik(random_fit, expected)
  }

  for (random in list(
    ~ 1 | estimate,
    ~ 1 | study / estimate
  )) {
    marginalized_fit <- brma.mv(
      yi                        = yi,
      V                         = diag(sei^2),
      random                    = random,
      data                      = dat,
      known_v_parameterization  = "block_mvn",
      measure                   = "GEN",
      prior_effect              = point_zero,
      prior_heterogeneity       = point_zero,
      prior_unit_information_sd = 1,
      chains                    = settings[["chains"]],
      sample                    = settings[["sample"]],
      burnin                    = settings[["burnin"]],
      adapt                     = settings[["adapt"]],
      seed                      = settings[["seed"]],
      silent                    = settings[["silent"]],
      convergence_checks        = settings[["convergence_checks"]]
    )
    .expect_exact_fixed_zero_marglik(marginalized_fit, expected)
  }
})


test_that("fixed-zero marginalized random effects preserve sampled fixed effects", {

  settings <- .fixed_zero_marglik_settings()
  point_zero <- BayesTools::prior(
    "spike",
    parameters = list(location = 0)
  )
  normal_effect <- BayesTools::prior(
    "normal",
    parameters = list(mean = 0, sd = 1)
  )
  dat <- data.frame(
    yi       = c(0.10, 0.20, 0.30, 0.40),
    estimate = paste0("e", 1:4)
  )

  fit <- brma.mv(
    yi                        = yi,
    V                         = diag(rep(0.20^2, nrow(dat))),
    random                    = ~ 1 | estimate,
    data                      = dat,
    known_v_parameterization  = "block_mvn",
    measure                   = "GEN",
    prior_effect              = normal_effect,
    prior_heterogeneity       = point_zero,
    prior_unit_information_sd = 1,
    chains                    = settings[["chains"]],
    sample                    = settings[["sample"]],
    burnin                    = settings[["burnin"]],
    adapt                     = settings[["adapt"]],
    seed                      = settings[["seed"]],
    silent                    = settings[["silent"]],
    convergence_checks        = settings[["convergence_checks"]]
  )

  expect_silent(fit <- add_marglik(fit))
  expect_true(is.finite(logml(fit)))
  expect_identical(
    fit[["marglik"]][["aggregation"]][["rule"]],
    "median_finite_logml"
  )
  expect_s3_class(bridge_sampler(fit), "bridge")
})


test_that("the fixed-zero rebuild keeps the written fixed formula and its fitted columns", {

  # R's coding of '~ 0 + g + g:x' gives a coefficient and a slope per level of
  # 'g'; the stored formula of the fitted design has the intercept that
  # BayesTools adds, under which R would code 'g' by its contrast ('~ 0 + g + x'
  # with the standardized 'x' is refused, RoBMA_formula_parsing_scale)
  settings   <- .fixed_zero_marglik_settings()
  point_zero <- BayesTools::prior("spike", parameters = list(location = 0))
  ridge      <- prior_regularized("ridge", scale = prior("normal", list(0, 1), truncation = list(0, Inf)))
  dat <- data.frame(
    yi  = c(0.10, 0.25, -0.05, 0.30, 0.15, 0.00, 0.35, 0.20, -0.10, 0.40, 0.05, 0.25),
    sei = rep(c(0.20, 0.25), 6),
    g   = factor(rep(c("a", "b", "c"), 4)),
    x   = c(0.1, 0.5, -0.3, 1.2, 0.4, -0.8, 0.9, 0.0, -0.5, 0.3, -1.1, 0.7),
    id  = factor(rep(c("s1", "s2", "s3", "s4"), each = 3))
  )
  columns <- list(R = c("(Intercept)", "ga", "gb", "gc", "ga:x", "gb:x", "gc:x"),
                  declared = c("(Intercept)", "gb", "gc", "gb:x", "gc:x"))

  for (parsing in names(columns)) {
    # the declared coding of this formula signals the reference-zero note
    fit <- suppressMessages(classes = "RoBMA_formula_reference_zero", brma.mv(
      yi                        = yi,
      V                         = diag(dat[["sei"]]^2),
      mods                      = ~ 0 + g + g:x,
      random                    = ~ diag(0 + g | id),
      data                      = dat,
      measure                   = "GEN",
      prior_heterogeneity       = point_zero,
      prior_mods                = ridge,
      formula_parsing           = parsing,
      prior_unit_information_sd = 1,
      chains                    = settings[["chains"]],
      sample                    = settings[["sample"]],
      burnin                    = settings[["burnin"]],
      adapt                     = settings[["adapt"]],
      seed                      = settings[["seed"]],
      silent                    = settings[["silent"]],
      convergence_checks        = settings[["convergence_checks"]]
    ))
    fitted <- .fitted_formula_design(fit, "mu")
    expect_identical(fitted[["raw_column_names"]], columns[[parsing]], info = parsing)

    setup <- .marglik_fixed_zero_random_setup(
      fit, fit[["fit"]], .create_fit_priors(fit[["data"]], fit[["priors"]])
    )
    rebuilt <- attr(setup[["fit"]], "formula_design")[["mu"]]
    expect_true(setup[["fixed_zero_random"]], info = parsing)
    expect_identical(rebuilt[["raw_column_names"]], columns[[parsing]], info = parsing)
    expect_identical(rebuilt[["coding"]], fitted[["coding"]], info = parsing)

    fit <- add_marglik(fit)
    expect_true(is.finite(logml(fit)), info = parsing)
  }

  # a rebuilt design with other coordinates than the fitted one stops
  fitted <- .fitted_formula_design(fit, "mu")
  other  <- fitted
  other[["raw_column_names"]] <- rev(other[["raw_column_names"]])
  expect_error(.marglik_check_fixed_design(rebuilt = other, fitted = fitted),
               "the fixed-effect design rebuilt for the marginal likelihood", fixed = TRUE)
})


test_that("only exact structural zero bypasses marginalized random variance", {

  near_zero <- 1e-8
  point_near_zero <- BayesTools::prior(
    "spike",
    parameters = list(location = near_zero)
  )
  dat <- data.frame(
    yi       = c(0.10, 0.20),
    estimate = c("e1", "e2")
  )
  object <- brma.mv(
    yi                        = yi,
    V                         = diag(rep(0.20^2, nrow(dat))),
    random                    = ~ 1 | estimate,
    data                      = dat,
    known_v_parameterization  = "block_mvn",
    measure                   = "GEN",
    prior_heterogeneity       = point_near_zero,
    prior_unit_information_sd = 1,
    only_priors               = TRUE
  )
  design <- .fitted_formula_design(object, "mu", required = TRUE)
  parameter <- design[["random_effects"]][[1L]][["sd_parameter_names"]][[1L]]
  parameters <- stats::setNames(list(near_zero), parameter)

  expect_false(.marglik_formula_random_effects_fixed_zero(
    design = design,
    data   = object[["data"]]
  ))
  expect_equal(
    .marglik_known_v_extra_variance(
      parameters         = parameters,
      model_data         = object[["data"]],
      bridge_context     = NULL,
      tau_within_samples = matrix(0, nrow = 1L, ncol = nrow(dat)),
      is_random          = TRUE,
      K                  = nrow(dat),
      fixed_zero_random  = FALSE
    ),
    matrix(near_zero^2, nrow = 1L, ncol = nrow(dat))
  )
})
