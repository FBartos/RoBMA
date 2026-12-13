context("Hypothesis Bayes factors")

source(testthat::test_path("common-functions.R"))


.mock_random_non_known_v_brma_mv <- function() {

  data <- structure(list(), random = TRUE)
  structure(
    list(
      fit    = list(dummy = TRUE),
      data   = data,
      priors = list()
    ),
    class = c("brma.mv", "brma")
  )
}


.mock_hypothesis_mu_catalog_metadata <- function(...) {

  coordinates <- BayesTools:::.bt_build_parameter_coordinates(columns = "mu")
  list(catalog = BayesTools:::.bt_build_parameter_catalog(coordinates))
}


.hypothesis_expect_bridge_ready <- function(object) {

  mcse <- .hypothesis_bridge_mcse(object)
  expect_true(is.finite(logml(object)))
  expect_true(is.finite(mcse))
  expect_lt(mcse, 0.05)
}


.hypothesis_bridge_mcse <- function(object) {

  repetitions <- object[["marglik"]][["repetitions"]]
  included    <- repetitions[["success"]] & repetitions[["finite"]]
  if (!any(included)) {
    return(NA_real_)
  }

  return(max(repetitions[["mcse"]][included]))
}


.hypothesis_bridge_bf01 <- function(null, full) {

  exp(logml(null) - logml(full))
}


test_that("hypothesis does not warn about the conditioning it uses", {

  null_prior <- BayesTools::prior(
    "spike",
    parameters = list(location = 0)
  )
  alternative_prior <- BayesTools::prior(
    "normal",
    parameters = list(mean = 0, sd = 1)
  )
  mixture_prior <- BayesTools::prior_mixture(
    prior_list = list(null_prior, alternative_prior),
    is_null    = c(TRUE, FALSE)
  )
  alternative_only_prior <- BayesTools::prior_mixture(
    prior_list = list(alternative_prior),
    is_null    = FALSE
  )
  make_object <- function(prior, classes) {

    fit <- list(dummy = TRUE)
    attr(fit, "prior_list") <- list(mu = prior)
    structure(list(fit = fit), class = classes)
  }
  product_space_object <- make_object(
    mixture_prior,
    c("BMA.norm", "RoBMA", "brma")
  )
  alternative_only_object <- make_object(
    alternative_only_prior,
    c("BMA.norm", "RoBMA", "brma")
  )
  single_model_object <- make_object(mixture_prior, "brma")

  statement <- BayesTools::hypothesis_parse("mu > 0")
  # The provider of a stand-in object: the default provider of a small
  # BayesTools fit with the object, the catalog, and the full-ensemble
  # predicate of hypothesis_provider.brma().
  base_provider <- BayesTools::hypothesis_provider(gated_random_object()[["fit"]])
  testthat::local_mocked_bindings(
    hypothesis_provider = function(object, ...) {
      utils::modifyList(base_provider, list(
        object        = object,
        metadata      = .mock_hypothesis_mu_catalog_metadata,
        full_ensemble = function(parameter) {
          .hypothesis_brma_full_ensemble(object, parameter)
        }
      ))
    },
    .hypothesis_model_plans = function(...) {
      list(list(
        parameter = "mu", label = "mu", route = "scalar",
        group = "scalar\rmu", point = FALSE, refusal = NULL,
        statement = statement, hypothesis = statement
      ))
    },
    .hypothesis_model_plan_execute_scalar = function(...) {
      stop("downstream sentinel", call. = FALSE)
    },
    .package = "BayesTools"
  )

  capture_warnings <- function(object, ...) {

    observed <- character()
    expect_error(
      withCallingHandlers(
        hypothesis.brma(object, "mu > 0", ...),
        warning = function(condition) {
          observed <<- c(observed, conditionMessage(condition))
          invokeRestart("muffleWarning")
        }
      ),
      "downstream sentinel",
      fixed = TRUE
    )
    observed
  }

  # The inclusion event is the default; the model-averaged statement is an
  # explicit request. Neither warns, and conditioning is accepted for a
  # single model, where it changes nothing.
  expect_length(capture_warnings(product_space_object), 0L)
  expect_length(
    capture_warnings(product_space_object, conditional = FALSE),
    0L
  )
  expect_length(
    capture_warnings(product_space_object, conditional = TRUE),
    0L
  )
  expect_length(capture_warnings(alternative_only_object), 0L)
  expect_length(capture_warnings(single_model_object), 0L)
  expect_length(capture_warnings(single_model_object, conditional = TRUE), 0L)
})


.hypothesis_expect_bridge_agreement <- function(result, null, full,
                                                hard_tolerance          = 0.05,
                                                uncertainty_multiplier = 3,
                                                index                   = 1L) {

  raw_bf           <- as.numeric(attr(result, "raw_BF", exact = TRUE))[index]
  bf_error_percent <- as.numeric(result[["BF_error"]])[index]
  expect_length(raw_bf, 1L)
  expect_length(bf_error_percent, 1L)

  log_difference     <- abs(
    log(raw_bf) -
      (logml(full) - logml(null))
  )
  estimator_log_mcse <- sqrt(log1p((bf_error_percent / 100)^2))
  bridge_log_mcse    <- sqrt(
    .hypothesis_bridge_mcse(null)^2 +
      .hypothesis_bridge_mcse(full)^2
  )
  combined_log_mcse  <- sqrt(estimator_log_mcse^2 + bridge_log_mcse^2)

  expect_true(
    log_difference <= hard_tolerance,
    info = "estimator and bridge log Bayes factors must meet the hard tolerance"
  )
  expect_true(
    log_difference <= uncertainty_multiplier * combined_log_mcse,
    info = "estimator and bridge log Bayes factors must agree within uncertainty"
  )
}


test_that("qCMDE factor point guards use display aliases", {

  expect_equal(
    BayesTools::hypothesis_alias_label(
      aliases   = list(mu_alloc = "mu_alloc", alloc = "mu_alloc"),
      parameter = "mu_alloc"
    ),
    "alloc"
  )
  expect_error(
    engine_attach_scalar(
      posterior                = list(random = 0),
      raw_posterior            = list(random = 0),
      context                  = NULL,
      estimate_cache           = .iwmde_estimate_cache(),
      parameter                = "mu_alloc",
      parameter_label          = "alloc",
      value                    = 0,
      conditional              = NULL,
      n_points                 = 20,
      samples                  = 20,
      target_relative_mcse     = .05,
      normalization_points     = 10,
      normalization_prob       = .99,
      density_method           = "qCMDE"
    ),
    "alloc\\[level\\] = 0"
  )
  level <- function(value) with_draw_metadata(
    value,
    class         = c("marginal_posterior.simple", "marginal_posterior"),
    prior_density = BayesTools::prior("normal", list(0, 1)),
    atoms         = BayesTools::posterior_atom_attribute()
  )
  means  <- list(mu_alloc = list(random = level(0), systematic = level(1)))
  object <- structure(list(
    density_method = "qCMDE",
    term_map  = data.frame(term = "alloc", parameter = "mu_alloc"),
    inference = list(averaged = means, conditional = means)
  ), class = "marginal_means.brma")
  object <- .test_marginal_analysis(object, c("RoBMA", "brma"))
  plan <- engine_plan_marginal_means(object, "alloc = 0")
  expect_null(engine_plan_status(plan, object, "KDE"))
  for (method in c("qCMDE", "IWMDE")) {
    expect_match(
      engine_plan_status(plan, object, method)[["reason"]],
      "alloc\\[level\\] = 0",
      info = method
    )
    # The same method refusal as for the factor terms of fitted objects.
    expect_identical(
      engine_plan_status(plan, object, method)[["class"]][[1L]],
      "BayesTools_hypothesis_method",
      info = method
    )
  }
})


test_that("qCMDE scalar rejection uses the public parameter label", {

  testthat::local_mocked_bindings(
    .iwmde_estimate = function(...) {
      list(
        diagnostics = list(ordinate = list(
          status = "ok",
          reason = "failed qCMDE/IWMDE numerical diagnostics"
        )),
        posterior_ordinate          = NULL,
        rejected_posterior_ordinate = NULL
      )
    },
    .package = "RoBMA"
  )

  error <- expect_error(
    engine_attach_scalar(
      posterior            = stats::rnorm(20),
      raw_posterior        = stats::rnorm(20),
      context              = list(),
      estimate_cache       = .iwmde_estimate_cache(),
      parameter            = "mu__xRE_ALLOCx_heterogeneity__weight[2]",
      parameter_label      = "tau2_prop(study)",
      value                = 1,
      conditional          = NULL,
      n_points             = 20,
      samples              = 20,
      target_relative_mcse = .05,
      normalization_points = 20,
      normalization_prob   = .99,
      density_method       = "qCMDE",
      parameter_spec       = list(type = "random_allocation_weight")
    ),
    paste0(
      "qCMDE posterior ordinate for 'tau2_prop\\(study\\) = 1' was ",
      "rejected by diagnostics: failed qCMDE/IWMDE numerical diagnostics"
    )
  )
  expect_false(grepl("mu__xRE_ALLOCx", conditionMessage(error), fixed = TRUE))
})


test_that("hypothesis defaults to qCMDE and guards unsupported random formulas", {

  object <- single_sd_random_object(BayesTools::prior("gamma", list(2, 2)))

  expect_error(
    hypothesis.brma(
      object,
      "mu_intercept = 0",
      density_control = list(n_points = 20, samples = 20)
    ),
    "random-formula",
    class = "BayesTools_hypothesis_method"
  )
  for (class in c("RoBMA_density_method_random_unknown_v",
                  "RoBMA_density_method_unavailable")) {
    expect_error(
      hypothesis.brma(
        object,
        "mu_intercept = 0",
        density_control = list(n_points = 20, samples = 20)
      ),
      class = class
    )
  }
})


test_that("GLMM IWMDE point Bayes factors fail certification upfront", {

  object <- structure(list(), class = c("brma.glmm", "brma"))

  expect_error(
    .iwmde_check_point_ordinate_supported(object, "IWMDE"),
    "^IWMDE density estimation is unavailable for binomial and Poisson GLMMs\\. Use density_method = 'qCMDE'\\.$",
    class = "RoBMA_density_method_glmm"
  )
  expect_error(
    .iwmde_check_point_ordinate_supported(object, "IWMDE"),
    class = "RoBMA_density_method_unavailable"
  )
  expect_invisible(
    .iwmde_check_point_ordinate_supported(object, "qCMDE")
  )
})


test_that("qCMDE point attachment drops stale same-value ordinates", {

  diagnostics <- list(
    estimator                 = "q_grid_cmde",
    relative_mcse             = .01,
    finite_terms              = 100,
    ess                       = 100,
    max_weight_share          = .10,
    active_mass               = 1,
    final_normalization_integral = 1,
    support_grid_normalization_integral = 1,
    ordinate_relative_change  = 0
  )
  stale <- BayesTools::posterior_ordinate_attribute(
    value            = 0,
    ordinate         = 1,
    method           = "q_grid_cmde",
    density_method   = "qCMDE",
    diagnostics      = diagnostics,
    iwmde_provenance = list(request_key = "stale")
  )
  fresh <- BayesTools::posterior_ordinate_attribute(
    value            = 0,
    ordinate         = 1,
    method           = "q_grid_cmde",
    density_method   = "qCMDE",
    diagnostics      = diagnostics,
    parameter        = "mu_source",
    iwmde_provenance = list(
      request_key = "fresh",
      target      = list(parameter = "mu_source")
    )
  )
  posterior <- stats::rnorm(50)
  attr(posterior, "parameter") <- "mu"
  BayesTools::posterior_metadata(posterior, "posterior_ordinate") <- stale
  raw_posterior <- as.numeric(posterior)
  prior_density <- BayesTools:::.prior_linear_density_point(0)
  BayesTools::posterior_metadata(raw_posterior, "prior_density") <- prior_density
  captured_parameter_spec <- NULL

  testthat::local_mocked_bindings(
    .iwmde_estimate = function(..., parameter_spec) {
      captured_parameter_spec <<- parameter_spec
      list(
        diagnostics        = list(ordinate = list(status = "ok")),
        posterior_ordinate = fresh
      )
    },
    .package = "RoBMA"
  )

  out <- engine_attach_scalar(
    posterior            = posterior,
    raw_posterior        = raw_posterior,
    context              = list(),
    estimate_cache       = .iwmde_estimate_cache(),
    parameter            = "mu",
    parameter_label      = "mu",
    value                = 0,
    conditional          = NULL,
    n_points             = 20,
    samples              = 20,
    target_relative_mcse = .05,
    normalization_points = 20,
    normalization_prob   = .99,
    density_method       = "qCMDE",
    parameter_spec       = list(type = "random_component_sd")
  )

  entries <- .iwmde_posterior_ordinate_entries(
    BayesTools::posterior_metadata(out, "posterior_ordinate")
  )
  expect_length(entries, 1L)
  expect_equal(entries[[1L]][["iwmde_provenance"]][["request_key"]], "fresh")
  expect_identical(entries[[1L]][["parameter"]], "mu")
  expect_identical(
    entries[[1L]][["iwmde_provenance"]][["target"]][["parameter"]],
    "mu_source"
  )
  expect_identical(captured_parameter_spec[["prior_density"]], prior_density)
  expect_identical(
    captured_parameter_spec[["type"]],
    "random_component_sd"
  )
})


test_that("transformed point attachment retains the exact requested value", {

  requested <- 0.701406683025
  source    <- sqrt(requested)
  ordinate <- list(
    status           = "ok",
    value            = source,
    evaluation_value = source,
    ordinate         = 0.5,
    method           = "q_grid_cmde",
    density_method   = "qCMDE",
    diagnostics      = list(evaluation_value = source)
  )
  class(ordinate) <- c("BayesTools_posterior_ordinate", "list")
  posterior     <- stats::rnorm(50)
  raw_posterior <- as.numeric(posterior)
  BayesTools::posterior_metadata(raw_posterior, "prior_density") <-
    BayesTools:::.prior_linear_density_point(0)

  testthat::local_mocked_bindings(
    .iwmde_estimate = function(..., values) {
      expect_identical(values, source)
      list(
        diagnostics        = list(ordinate = list(status = "ok")),
        posterior_ordinate = ordinate
      )
    },
    .package = "RoBMA"
  )

  out <- engine_attach_scalar(
    posterior            = posterior,
    raw_posterior        = raw_posterior,
    context              = list(),
    estimate_cache       = .iwmde_estimate_cache(),
    parameter            = "tau",
    parameter_label      = "tau2_common",
    value                = requested,
    conditional          = NULL,
    n_points             = 20,
    samples              = 20,
    target_relative_mcse = .05,
    normalization_points = 20,
    normalization_prob   = .99,
    density_method       = "qCMDE",
    display_transform    = list(type = "square")
  )
  attached <- BayesTools::posterior_metadata(out, "posterior_ordinate")

  expect_identical(attached[["value"]], requested)
  expect_equal(attached[["evaluation_value"]], requested)
  expect_equal(attached[["ordinate"]], 0.5 / (2 * source))
})


test_that("factor-level ordinates use exact displayed-scale specifications", {

  diagnostics <- list(
    estimator                 = "q_grid_cmde",
    relative_mcse             = .01,
    finite_terms              = 100,
    ess                       = 100,
    max_weight_share          = .10,
    active_mass               = 1,
    final_normalization_integral = 1,
    support_grid_normalization_integral = 1,
    ordinate_relative_change  = 0
  )
  ordinate <- BayesTools::posterior_ordinate_attribute(
    value            = 0,
    ordinate         = 1,
    method           = "q_grid_cmde",
    density_method   = "qCMDE",
    diagnostics      = diagnostics,
    iwmde_provenance = list(request_key = "display-scale")
  )
  posterior     <- list(random = c(2, 4, 6))
  raw_posterior <- list(random = c(1, 2, 3))
  BayesTools::posterior_metadata(raw_posterior[["random"]], "linear_weights") <-
    c(mu_interaction = 1)
  raw_prior     <- BayesTools:::.prior_linear_density_point(0)
  display_prior <- BayesTools:::.prior_linear_density_point(0)
  BayesTools::posterior_metadata(raw_posterior[["random"]], "prior_density") <- raw_prior
  captured_parameter_spec <- NULL
  testthat::local_mocked_bindings(
    .iwmde_estimate = function(..., parameter_spec) {
      captured_parameter_spec <<- parameter_spec
      list(
        diagnostics        = list(ordinate = list(status = "ok")),
        posterior_ordinate = ordinate
      )
    },
    .package = "RoBMA"
  )

  # The engine attaches the ordinates to the draws it evaluates (the displayed
  # scale), with the target the provider declares.
  out <- .hypothesis_density_attach_level(
    posterior      = posterior,
    request        = list(
      parameter      = "mu_interaction",
      level          = "random",
      values         = 0,
      conditional    = NULL,
      density_method = "qCMDE",
      spec           = list(
        type          = "linear",
        weights       = c(mu_interaction = 2),
        prior_density = display_prior
      )
    ),
    control        = list(
      n_points             = 20,
      samples              = 20,
      target_relative_mcse = .05,
      normalization_points = 20,
      normalization_prob   = .99
    ),
    context        = list(),
    estimate_cache = .iwmde_estimate_cache()
  )

  expect_identical(
    captured_parameter_spec[["weights"]],
    c(mu_interaction = 2)
  )
  expect_identical(
    captured_parameter_spec[["prior_density"]],
    display_prior
  )
  expect_identical(
    BayesTools::posterior_metadata(
      out[["random"]],
      "posterior_ordinate"
    )[["iwmde_provenance"]][["request_key"]],
    "display-scale"
  )
})


test_that("hypothesis quantities do not advertise normal point tests", {

  skip_on_cran()
  skip_if_missing_fits("dat.lehmann2018-3PSM")
  fit <- load_fit("dat.lehmann2018-3PSM")

  quantities <- hypothesis_quantities(fit)

  expect_false(any(quantities[["component"]] == "bias"))
  expect_equal(unique(quantities[["point_test_methods"]]), "KDE, qCMDE, IWMDE")
  expect_false(any(grepl("\\bnormal\\b", quantities[["point_test_methods"]])))
  # The normal approximation is available but not listed.
  expect_s3_class(
    suppressWarnings(hypothesis(fit, "mu = 0.1", density_method = "normal")),
    "BayesTools_hypothesis_BF"
  )
})


test_that("hypothesis resolves coefficient aliases on both coefficient scales", {

  skip_on_cran()
  skip_if_missing_fits(c(
    "konstantopoulos2011_3lvl",
    "konstantopoulos2011_3lvl2"
  ))

  fit_full <- load_fit("konstantopoulos2011_3lvl2")
  fit_null <- load_fit("konstantopoulos2011_3lvl")

  .hypothesis_expect_bridge_ready(fit_full)
  .hypothesis_expect_bridge_ready(fit_null)
  .expect_bridge_nesting(fit_null, fit_full, "vi")

  bf_bridge <- .hypothesis_bridge_bf01(fit_null, fit_full)
  bf_alias <- hypothesis(
    fit_full,
    "vi = 0",
    standardized_coefficients = FALSE,
    density_method            = "KDE"
  )
  bf_internal <- hypothesis(
    fit_full,
    "mu_vi = 0",
    standardized_coefficients = FALSE,
    density_method            = "KDE"
  )
  bf_standardized <- hypothesis(
    fit_full,
    "vi = 0",
    standardized_coefficients = TRUE,
    density_method            = "KDE"
  )

  expect_s3_class(bf_alias, "BayesTools_table")
  expect_s3_class(bf_alias, "BayesTools_hypothesis_BF")
  expect_equal(colnames(bf_alias), c("Alternative", "Null", "BF", "BF_error"))
  expect_equal(attr(bf_alias[["BF_error"]], "name"), "error%(BF)")
  expect_equal(attr(bf_alias, "raw_BF"), attr(bf_internal, "raw_BF"),
               tolerance = 1e-12)
  expect_equal(attr(bf_alias, "raw_BF"), attr(bf_standardized, "raw_BF"),
               tolerance = 1e-12)
  expect_equal(log(attr(bf_alias, "raw_BF")), log(1 / bf_bridge),
               tolerance = 0.25)
})


test_that("hypothesis component disambiguates shared location-scale terms", {

  skip_on_cran()
  skip_if_missing_fits("dat.lehmann2018_RoBMA_3lvl_mods_scale")

  fit <- load_fit("dat.lehmann2018_RoBMA_3lvl_mods_scale")
  quantities <- hypothesis_quantities(fit)

  expect_true(all(c("point_test", "direction_test", "contrast_test", "reason") %in%
                    names(quantities)))
  # The levels of the model-averaged mean-difference factor have a point
  # mass at 0 (the null component) and, away from 0, the exact ordinate of
  # the mixture of their factor priors, so they have point tests with every
  # method; their contrasts are tested within the models that include the
  # term (the default), where they have no atom at 0.
  factor_rows <- quantities[["term"]] == "Preregistered"
  expect_equal(
    unique(quantities[["point_test_methods"]]),
    "KDE, qCMDE, IWMDE"
  )
  expect_true(all(quantities[["point_test"]][factor_rows]))
  expect_true(all(quantities[["contrast_test"]][factor_rows]))
  expect_true(all(quantities[["direction_test"]][factor_rows]))
  expect_false(any(nzchar(quantities[["reason"]][factor_rows])))
  # The model-averaged contrast is refused with its remedy.
  expect_error(
    suppressWarnings(hypothesis(
      fit,
      "mu_Preregistered[Pre-Registered] = mu_Preregistered[Not Pre-Registered]",
      density_method = "KDE",
      n_samples      = 1000,
      conditional    = FALSE
    )),
    "test the combination within the models that include the term with conditional = TRUE",
    fixed = TRUE
  )
  expect_false(any(grepl("\\bnormal\\b", quantities[["point_test_methods"]])))
  expect_true(any(
    quantities[["alias"]] == "Preregistered" &
      quantities[["parameter"]] == "mu_Preregistered" &
      quantities[["component"]] == "mods"
  ))
  expect_true(any(
    quantities[["alias"]] == "Preregistered" &
      quantities[["parameter"]] == "log_tau_Preregistered" &
      quantities[["component"]] == "scale"
  ))
  scale_rows <- quantities[["component"]] == "scale" & !factor_rows
  expect_true(all(quantities[["point_test"]][scale_rows]))
  expect_false(any(nzchar(quantities[["reason"]][scale_rows])))
  for (parameter in c("mu_Preregistered", "log_tau_Preregistered")) {
    expect_error(
      suppressWarnings(hypothesis(
        fit,
        paste0(parameter, "[Pre-Registered] = 0"),
        density_method = "KDE",
        n_samples      = 1000,
        conditional    = FALSE
      )),
      "inclusion Bayes factor",
      fixed = TRUE,
      class = "BayesTools_point_mass_at_null",
      info  = parameter
    )
    # Within the models that include the term, the point is tested.
    included <- suppressWarnings(hypothesis(
      fit,
      paste0(parameter, "[Pre-Registered] = 0"),
      density_method = "KDE",
      n_samples      = 1000
    ))
    expect_true(is.finite(attr(included, "raw_BF")), info = parameter)
  }
  # Away from 0, the level's prior ordinate is that of the mixture of its
  # factor priors: the level [Pre-Registered] is the mean-difference
  # coordinate itself (its contrast row is 1), so its ordinate is
  # (1/2) * dnorm(x, 0, sd) with the alternative's sd. The KDE posterior
  # ordinate is the continuous mass (the nonzero draws of the models with the
  # term) times the Gaussian kernel sum of those draws. The qCMDE ordinates of
  # a location level of a model-averaged mean-difference factor are checked
  # on the fits of test-00-hypothesis-plan.R ('levels of model-averaged
  # mean-difference factors have exact point tests'), so qCMDE runs here for
  # the scale level, which only this fit has; the KDE checks and the alias
  # run for both.
  mcmc <- as.matrix(BayesTools::bt_execution(fit[["fit"]])[["mcmc"]])
  for (case in list(
    list(parameter = "mu_Preregistered", component = "mods", value = -0.1, qcmde = FALSE),
    list(parameter = "log_tau_Preregistered", component = "scale", value = -0.5, qcmde = TRUE)
  )) {
    prior <- fit[["priors"]][[case[["component"]]]][["Preregistered"]]
    expect_identical(attr(prior, "components"), c("null", "alternative"))
    expect_identical(prior[[2L]][["distribution"]], "mnormal")
    expect_equal(attr(prior, "prior_weights"), c(1, 1))
    expect_equal(BayesTools::contr.meandif(2)[2L, 1L], 1)
    draws     <- unname(mcmc[, case[["parameter"]]])
    included  <- draws[draws != 0]
    reference <- list(
      prior     = 0.5 * stats::dnorm(case[["value"]], 0, prior[[2L]][["parameters"]][["sd"]]),
      posterior = length(included) / length(draws) * mean(stats::dnorm(
        case[["value"]], included, stats::bw.nrd0(included)
      ))
    )
    statement <- paste0(case[["parameter"]], "[Pre-Registered] = ", case[["value"]])
    kde <- suppressWarnings(hypothesis(
      fit,
      statement,
      density_method = "KDE",
      n_samples      = 1000,
      include_densities = TRUE,
      conditional    = FALSE
    ))
    expect_equal(as.numeric(kde[["prior_density"]]), reference[["prior"]], tolerance = 1e-10,
                 info = statement)
    expect_equal(as.numeric(kde[["posterior_density"]]), reference[["posterior"]], tolerance = 1e-12,
                 info = statement)
    expect_equal(attr(kde, "raw_BF"), reference[["prior"]] / reference[["posterior"]],
                 tolerance = 1e-10, info = statement)
    # The factor alias shared by both formulas names the same level when the
    # component is set.
    aliased <- suppressWarnings(hypothesis(
      fit,
      paste0("Preregistered[Pre-Registered] = ", case[["value"]]),
      component      = case[["component"]],
      density_method = "KDE",
      n_samples      = 1000,
      include_densities = TRUE,
      conditional    = FALSE
    ))
    expect_identical(attr(aliased, "raw_BF"), attr(kde, "raw_BF"), info = statement)
    expect_identical(aliased[["prior_density"]], kde[["prior_density"]], info = statement)
    expect_identical(aliased[["posterior_density"]], kde[["posterior_density"]], info = statement)
    if (case[["qcmde"]]) {
      qcmde <- suppressWarnings(hypothesis(
        fit,
        statement,
        density_method  = "qCMDE",
        density_control = list(n_points = 20, samples = 50),
        include_densities = TRUE,
        conditional     = FALSE
      ))
      expect_equal(as.numeric(qcmde[["prior_density"]]), reference[["prior"]], tolerance = 1e-10,
                   info = statement)
      expect_true(is.finite(attr(qcmde, "raw_BF")), info = statement)
    }
    # Within the models that include the term (the default), the prior
    # ordinate is the alternative component's own and the KDE posterior
    # ordinate the kernel sum of the included draws.
    included_kde <- suppressWarnings(hypothesis(
      fit,
      statement,
      density_method = "KDE",
      n_samples      = 1000,
      include_densities = TRUE
    ))
    expect_equal(as.numeric(included_kde[["prior_density"]]), 2 * reference[["prior"]],
                 tolerance = 1e-10, info = statement)
    if (case[["qcmde"]]) {
      included_qcmde <- suppressWarnings(hypothesis(
        fit,
        statement,
        density_method  = "qCMDE",
        density_control = list(n_points = 20, samples = 50),
        include_densities = TRUE
      ))
      expect_equal(as.numeric(included_qcmde[["prior_density"]]), 2 * reference[["prior"]],
                   tolerance = 1e-10, info = statement)
      expect_true(is.finite(attr(included_qcmde, "raw_BF")), info = statement)
    }
  }
  # Within the models that include the term, the level contrast is defined.
  contrast <- suppressWarnings(hypothesis(
    fit,
    "mu_Preregistered[Pre-Registered] = mu_Preregistered[Not Pre-Registered]",
    density_method = "KDE",
    n_samples      = 1000,
    conditional    = TRUE
  ))
  expect_true(is.finite(attr(contrast, "raw_BF")))
  # A KDE result carries no qCMDE/IWMDE density diagnostics.
  expect_error(
    density_diagnostics(contrast),
    class = "RoBMA_density_diagnostics_unavailable"
  )
  aliased_contrast <- suppressWarnings(hypothesis(
    fit,
    "Preregistered[Pre-Registered] = Preregistered[Not Pre-Registered]",
    component      = "mods",
    density_method = "KDE",
    n_samples      = 1000,
    conditional    = TRUE
  ))
  expect_identical(attr(aliased_contrast, "raw_BF"), attr(contrast, "raw_BF"))
  # Every listed alias, and every level of the factor alias, names its row's
  # quantity with the row's component.
  .expect_aliases_resolve(fit, quantities, info = "lehmann location-scale")

  expect_error(
    hypothesis(
      fit,
      "Preregistered = 0",
      density_method = "KDE",
      n_samples      = 1000
    ),
    "multiple model parameters",
    class = "BayesTools_hypothesis_ambiguous"
  )
  # Without 'component', a level of the shared factor alias stays ambiguous
  # (the same statement resolves with 'component' above).
  expect_error(
    suppressWarnings(hypothesis(
      fit,
      "Preregistered[Pre-Registered] = -0.1",
      density_method = "KDE",
      n_samples      = 1000
    )),
    class = "BayesTools_hypothesis_ambiguous"
  )

  bf_mods <- expect_no_warning(hypothesis(
    fit,
    "Preregistered > 0",
    component      = "mods",
    density_method = "KDE",
    n_samples      = 1000
  ))
  bf_location <- expect_no_warning(hypothesis(
    fit,
    "Preregistered > 0",
    component      = "location",
    density_method = "KDE",
    n_samples      = 1000
  ))
  bf_scale <- expect_no_warning(hypothesis(
    fit,
    "Preregistered > 0",
    component      = "scale",
    density_method = "KDE",
    n_samples      = 1000
  ))

  expect_s3_class(bf_mods, "BayesTools_hypothesis_BF")
  expect_s3_class(bf_location, "BayesTools_hypothesis_BF")
  expect_s3_class(bf_scale, "BayesTools_hypothesis_BF")
})


test_that("hypothesis_quantities() renders the plans of fits with two scale formulas", {

  skip_on_cran()
  fit_names <- c(
    top    = "brma.mv_block_mvn_3lvl_scale_top",
    bottom = "brma.mv_block_mvn_3lvl_scale_bottom"
  )
  skip_if_missing_fits(fit_names)

  # The scale formulas of both random levels have an intercept: the alias
  # 'intercept' names two scale parameters, so their statements name each
  # intercept by its selector. The slope 'x' of the one formula with a
  # predictor keeps its alias.
  slopes <- c(top = "log_tau_study_x", bottom = "log_tau_effect_x")
  for (name in names(fit_names)) {
    fit <- load_fit(fit_names[[name]])
    # qCMDE/IWMDE are refused for every quantity (several scale formulas),
    # and every refused statement stops with its plan's refusal.
    quantities <- .expect_plans_consistent(
      fit, info = name, run_precomputed = TRUE
    )
    expect_false(any(grepl("qCMDE|IWMDE", quantities[["point_test_methods"]])),
                 info = name)
    # The alias 'intercept' of both scale intercepts is not listed; the slope
    # keeps its alias 'x'.
    scale_aliases <- quantities[["alias"]][quantities[["component"]] == "scale"]
    expect_false("intercept" %in% scale_aliases, info = name)
    expect_true("x" %in% scale_aliases, info = name)
    scale_rows <- quantities[["component"]] == "scale"
    expect_true(all(quantities[["point_test"]][scale_rows]), info = name)
    expect_true(all(quantities[["direction_test"]][scale_rows]), info = name)

    metadata <- .brma_parameter_catalog_metadata(fit)
    entries  <- metadata[["entries"]]
    scale    <- entries[entries[["component"]] == "scale", , drop = FALSE]
    roots    <- vapply(seq_len(nrow(scale)), function(i) {
      BayesTools:::.hypothesis_model_quantities_reference_root(
        metadata,
        as.list(scale[i, setdiff(names(scale), "aliases"), drop = FALSE])
      )
    }, character(1))
    expected <- c(
      log_tau_study_intercept  = "log_tau_study_intercept",
      log_tau_effect_intercept = "log_tau_effect_intercept",
      stats::setNames("x", slopes[[name]])
    )
    expect_setequal(scale[["parameter"]], names(expected))
    expect_identical(
      roots[match(names(expected), scale[["parameter"]])],
      unname(expected),
      info = name
    )
  }
})


test_that("hypothesis does not advertise or test publication-bias parameters", {

  skip_on_cran()
  skip_if_missing_fits("dat.lehmann2018-3PSM")

  fit <- load_fit("dat.lehmann2018-3PSM")
  quantities <- hypothesis_quantities(fit)

  expect_false(any(quantities[["component"]] == "bias"))
  expect_error(
    hypothesis(
      fit,
      "omega = 1",
      component      = "bias",
      density_method = "KDE",
      n_samples      = 1000
    ),
    "publication-bias parameters are not supported",
    class = "BayesTools_hypothesis_target"
  )
})


test_that("catalog quantities without a RoBMA parameter are target refusals on cached fits", {

  skip_on_cran()
  skip_if_missing_fits(c("RoBMA.mv_marg_product_space", "konstantopoulos2011_3lvl"))

  target <- c("BayesTools_hypothesis_target", "BayesTools_hypothesis_unavailable",
              "error", "condition")
  unavailable <- function(name) {
    paste0(
      "Hypothesis tests are unavailable for '", name, "'. Use ",
      "hypothesis_quantities() to list the quantities that hypothesis() tests."
    )
  }
  bias <- "Hypothesis tests for publication-bias parameters are not supported."
  # Refitting cannot help: these quantities of current fits have no RoBMA
  # parameter. Publication-bias quantities have the publication-bias refusal.
  cases <- list(
    list(fit = "RoBMA.mv_marg_product_space", statement = "`omega[0,0.025]` = 0.5",
         message = bias),
    list(fit = "RoBMA.mv_marg_product_space", statement = "bias_indicator > 0.5",
         message = bias),
    list(fit = "RoBMA.mv_marg_product_space", statement = "mu_x_indicator > 0.5",
         message = unavailable("mu_x_indicator")),
    list(fit = "RoBMA.mv_marg_product_space", statement = "`inclusion(study)` > 0.5",
         message = unavailable("inclusion(study)")),
    list(fit = "konstantopoulos2011_3lvl", statement = "gamma[1] > 0",
         message = unavailable("gamma[1]"))
  )
  for (case in cases) {
    fit   <- load_fit(case[["fit"]])
    error <- tryCatch(
      hypothesis(fit, case[["statement"]], density_method = "KDE",
                 n_samples = 1000),
      error = identity
    )
    info <- paste(case[["fit"]], case[["statement"]])
    expect_identical(class(error), target, info = info)
    expect_identical(conditionMessage(error), case[["message"]], info = info)
  }
})


test_that("display labels of the summary tables are evaluable on cached fits", {

  skip_on_cran()
  skip_if_missing_fits("bangertdrowns2004_location-scale")

  fit      <- load_fit("bangertdrowns2004_location-scale")
  draws    <- do.call(rbind, lapply(BayesTools::bt_execution(fit[["fit"]])[["mcmc"]], as.matrix))
  metadata <- .brma_parameter_catalog_metadata(fit)
  quantity_draws <- function(name) {
    quantities <- metadata[["catalog"]][["quantities"]]
    key <- quantities[["extraction_key"]][[match(name, quantities[["canonical_name"]])]]
    weights <- if (is.null(key[["weights"]])) 1 else key[["weights"]]
    drop(draws[, key[["dependencies"]], drop = FALSE] %*% weights)
  }
  # The scale intercept samples the baseline heterogeneity SD, which the
  # summary labels 'exp(intercept)'; the location rows are labelled
  # '(mu) intercept' and '(mu) meta[1]'.
  cases <- list(
    list(label = "exp(intercept)",           parameter = "log_tau_intercept", component = "scale"),
    list(label = "(log_tau) exp(intercept)", parameter = "log_tau_intercept", component = "scale"),
    list(label = "(mu) intercept",           parameter = "mu_intercept",      component = "mods"),
    list(label = "(mu) meta[1]",             parameter = "mu_meta[1]",        component = "mods")
  )
  test <- function(statement, component = "auto", standardized) {
    hypothesis(fit, statement, component = component, density_method = "KDE",
               standardized_coefficients = standardized, include_probabilities = TRUE,
               seed = 1)
  }
  for (case in cases) {
    values <- quantity_draws(case[["parameter"]])
    value  <- signif(unname(stats::quantile(values, 0.4)), 6L)
    inside <- mean(values > value)
    for (standardized in c(TRUE, FALSE)) {
      reference <- test(paste0(case[["parameter"]], " > ", value),
                        standardized = standardized)
      for (component in c("auto", case[["component"]])) {
        info <- paste(case[["label"]], component, standardized)
        out  <- test(paste0("`", case[["label"]], "` > ", value), component,
                     standardized)
        # On the fitted scale, the posterior masses match the shares of
        # the labelled coordinate's draws; on both scales the label tests its
        # parameter.
        if (standardized) {
          expect_equal(out[["posterior_prob_alt"]], inside, tolerance = 1e-12, info = info)
          expect_equal(out[["posterior_prob_null"]], 1 - inside,
                       tolerance = 1e-12, info = info)
        }
        for (column in c("BF", "prior_prob_alt", "posterior_prob_alt", "prior_prob_null", "posterior_prob_null")) {
          expect_identical(unclass(out[[column]]), unclass(reference[[column]]),
                           info = paste(info, column))
        }
      }
    }
  }
})


test_that("plot() refuses catalog quantities without a RoBMA parameter with the classes of hypothesis()", {

  skip_on_cran()
  skip_if_missing_fits(c("RoBMA.mv_marg_product_space", "konstantopoulos2011_3lvl"))

  target <- c("BayesTools_hypothesis_target", "BayesTools_hypothesis_unavailable",
              "error", "condition")
  # One cause, the same classes at every entry point: a quantity of the
  # current fit without a RoBMA parameter, named in the message.
  cases <- list(
    list(fit = "RoBMA.mv_marg_product_space", quantity = "omega[1]"),
    list(fit = "RoBMA.mv_marg_product_space", quantity = "bias_indicator"),
    list(fit = "RoBMA.mv_marg_product_space", quantity = "mu_x_indicator"),
    list(fit = "RoBMA.mv_marg_product_space", quantity = "(mu) inclusion(study)"),
    list(fit = "konstantopoulos2011_3lvl",    quantity = "gamma[1]")
  )
  for (case in cases) {
    fit    <- load_fit(case[["fit"]])
    info   <- paste(case[["fit"]], case[["quantity"]])
    tested <- tryCatch(
      hypothesis(fit, paste0("`", case[["quantity"]], "` > 0.5"),
                 density_method = "KDE", n_samples = 1000),
      error = identity
    )
    expect_identical(class(tested), target, info = info)
    errors <- list(
      plot        = tryCatch(plot(fit, case[["quantity"]]), error = identity),
      plot_prior  = tryCatch(plot_prior(fit, parameter = case[["quantity"]]),
                             error = identity),
      print_prior = tryCatch(print_prior(fit, parameter = case[["quantity"]]),
                             error = identity)
    )
    for (entry_point in names(errors)) {
      error <- errors[[entry_point]]
      expect_identical(class(error), class(tested),
                       info = paste(info, entry_point))
      expect_identical(
        conditionMessage(error),
        paste0(
          "The specified parameter '", case[["quantity"]], "' is ",
          "unavailable: it is a quantity of the fitted model, not a model ",
          "parameter."
        ),
        info = paste(info, entry_point)
      )
    }
  }
})


test_that("hypothesis default output is compact and attaches table warnings", {

  prior     <- data.frame(theta = c(-2, -1, 0, 1))
  posterior <- data.frame(theta = c(-3, -2, -1, 0))

  out <- hypothesis(
    posterior,
    prior      = prior,
    hypothesis = "theta > 0 vs theta <= 0"
  )

  expect_s3_class(out, "BayesTools_table")
  expect_equal(colnames(out), c("Alternative", "Null", "BF", "BF_error"))
  expect_false("warning" %in% colnames(out))
  expect_match(attr(out, "warnings"), "Posterior region mass is zero")
})


test_that("qCMDE point-null ordinates agree with bridge oracle and report error", {

  skip_if_not_certification("This bridge comparison uses a 5,000-row density budget.")
  skip_on_cran()
  skip_if_missing_fits(c(
    "konstantopoulos2011_3lvl",
    "konstantopoulos2011_3lvl2"
  ))

  fit_full <- load_fit("konstantopoulos2011_3lvl2")
  fit_null <- load_fit("konstantopoulos2011_3lvl")

  .hypothesis_expect_bridge_ready(fit_full)
  .hypothesis_expect_bridge_ready(fit_null)
  .expect_bridge_nesting(
    fit_null,
    fit_full,
    "vi"
  )

  bf_qcmde <- hypothesis(
    fit_full,
    c("vi = 0", "vi = 0.01"),
    standardized_coefficients = FALSE,
    include_method = TRUE,
    density_method            = "qCMDE",
    density_control           = list(
      n_points             = 60,
      samples              = 5000,
      normalization_points = 100
    ),
    n_samples                 = 1000
  )
  bf_iwmde <- hypothesis(
    fit_full,
    "vi = 0",
    standardized_coefficients = FALSE,
    include_method = TRUE,
    density_method            = "IWMDE",
    density_control           = list(
      n_points = 60,
      samples  = 5000
    ),
    n_samples                 = 1000
  )
  bf_point_region <- hypothesis(
    fit_full,
    "vi = 0 vs vi > 0",
    standardized_coefficients = FALSE,
    include_method = TRUE,
    density_method            = "qCMDE",
    density_control           = list(
      n_points             = 40,
      samples              = 120,
      normalization_points = 50
    ),
    n_samples                 = 1000,
    seed                      = 1
  )

  expect_true(all(bf_qcmde[["method"]] == "Savage-Dickey (qCMDE)"))
  expect_true(all(is.finite(bf_qcmde[["BF_error"]])))
  diagnostics <- density_diagnostics(bf_qcmde)
  expect_s3_class(diagnostics, "RoBMA_density_diagnostics")
  expect_equal(nrow(diagnostics), 2L)
  expect_true(all(diagnostics[["achieved_row_budget"]] == 5000L))
  expect_true(all(diagnostics[["relative_mcse"]] < .25))
  .hypothesis_expect_bridge_agreement(
    bf_qcmde,
    fit_null,
    fit_full,
    index = 1L
  )
  expect_equal(bf_iwmde[["method"]], "Savage-Dickey (IWMDE)")
  expect_true(is.finite(bf_iwmde[["BF_error"]]))
  .hypothesis_expect_bridge_agreement(bf_iwmde, fit_null, fit_full)
  expect_equal(bf_point_region[["method"]], "transitive Savage-Dickey (qCMDE)")
  expect_true(is.finite(bf_point_region[["BF_error"]]))
})


test_that("factor level hypotheses use joint priors and child ordinates", {

  skip_if_not_certification("This case validates fitted qCMDE ordinates.")
  skip_on_cran()
  skip_if_missing_fits("bcg_meta-regression2")

  fit <- load_fit("bcg_meta-regression2")

  level_bf <- hypothesis(
    fit,
    "mu_alloc[alternate] > mu_alloc[random]",
    include_method = TRUE,
    seed      = 11,
    n_samples = 1000
  )
  point_bf <- hypothesis(
    fit,
    c(
      "alloc[random] = 0",
      "alloc[random] = 0.01",
      "0 > alloc[random] vs 0 = alloc[random]",
      "alloc[random] < 0 vs alloc[random] = 0"
    ),
    include_method = TRUE,
    density_method  = "qCMDE",
    density_control = list(
      n_points             = 40,
      samples              = 120,
      normalization_points = 50
    ),
    n_samples       = 1000
  )
  contrast <- paste(
    "alloc[random] < alloc[systematic] vs",
    "alloc[random] = alloc[systematic]"
  )
  contrast_explicit <- paste(
    "alloc[random] - alloc[systematic] < 0 vs",
    "alloc[random] - alloc[systematic] = 0"
  )
  contrast_kde <- hypothesis(
    fit,
    contrast,
    density_method = "KDE",
    seed           = 11,
    n_samples      = 1000
  )
  contrast_explicit_kde <- hypothesis(
    fit,
    contrast_explicit,
    density_method = "KDE",
    seed           = 11,
    n_samples      = 1000
  )
  contrast_qcmde <- hypothesis(
    fit,
    contrast,
    density_method  = "qCMDE",
    density_control = list(
      n_points             = 40,
      samples              = 120,
      normalization_points = 50
    ),
    include_method = TRUE,
    seed      = 11,
    n_samples = 1000
  )
  contrast_iwmde <- hypothesis(
    fit,
    contrast,
    density_method  = "IWMDE",
    density_control = list(
      n_points             = 40,
      samples              = 120,
      normalization_points = 50
    ),
    include_method = TRUE,
    seed      = 11,
    n_samples = 1000
  )
  baseline_contrast_qcmde <- hypothesis(
    fit,
    paste(
      "alloc[random] < alloc[alternate] vs",
      "alloc[random] = alloc[alternate]"
    ),
    density_method  = "qCMDE",
    density_control = list(
      n_points             = 40,
      samples              = 120,
      normalization_points = 50
    ),
    seed      = 11,
    n_samples = 1000
  )

  expect_equal(level_bf[["method"]], "prior-posterior odds")
  expect_true(is.finite(attr(level_bf, "raw_BF")))
  expect_true(is.finite(level_bf[["BF_error"]]))
  expect_true(all(
    point_bf[["method"]][1:2] == "Savage-Dickey (qCMDE)"
  ))
  expect_true(all(
    point_bf[["method"]][3:4] == "transitive Savage-Dickey (qCMDE)"
  ))
  expect_true(all(is.finite(point_bf[["BF_error"]])))
  expect_equal(
    attr(point_bf, "raw_BF")[3L],
    attr(point_bf, "raw_BF")[4L]
  )
  expect_equal(
    attr(contrast_kde, "raw_BF"),
    attr(contrast_explicit_kde, "raw_BF"),
    tolerance = 1e-12
  )
  expect_identical(contrast_qcmde[["method"]], "transitive Savage-Dickey (qCMDE)")
  expect_identical(contrast_iwmde[["method"]], "transitive Savage-Dickey (IWMDE)")
  expect_true(is.finite(attr(contrast_qcmde, "raw_BF")))
  expect_true(is.finite(attr(contrast_iwmde, "raw_BF")))
  expect_true(is.finite(attr(baseline_contrast_qcmde, "raw_BF")))
  expect_true(is.finite(contrast_qcmde[["BF_error"]]))
  expect_true(is.finite(contrast_iwmde[["BF_error"]]))
  expect_true(is.finite(baseline_contrast_qcmde[["BF_error"]]))
  expect_error(
    hypothesis(
      fit,
      "alloc = 0",
      density_method  = "qCMDE",
      density_control = list(
        n_points             = 40,
        samples              = 120,
        normalization_points = 50
      ),
      n_samples       = 1000
    ),
    "alloc\\[level\\] = 0"
  )
  expect_error(
    hypothesis(
      fit,
      "alloc[alternate] = 0",
      density_method  = "qCMDE",
      density_control = list(
        n_points             = 40,
        samples              = 120,
        normalization_points = 50
      ),
      n_samples       = 1000
    ),
    "linear weights are all zero"
  )
})


test_that("qCMDE point-null ordinates support boundary nulls", {

  skip_if_not_certification("This case certifies boundary density ordinates.")
  skip_on_cran()
  skip_if_missing_fits("bcg_meta-analysis")

  fit <- load_fit("bcg_meta-analysis")
  bf_tau_zero <- hypothesis(
    fit,
    "tau = 0",
    include_method = TRUE,
    density_method  = "qCMDE",
    density_control = list(
      n_points             = 30,
      samples              = 240,
      normalization_points = 60
    ),
    n_samples       = 10000
  )
  bf_tau_zero_iwmde <- hypothesis(
    fit,
    "tau = 0",
    include_method = TRUE,
    density_method  = "IWMDE",
    density_control = list(
      n_points             = 30,
      samples              = 240,
      normalization_points = 80
    ),
    n_samples       = 10000
  )

  expect_equal(bf_tau_zero[["method"]], "Savage-Dickey (qCMDE)")
  expect_true(is.finite(attr(bf_tau_zero, "raw_BF")))
  expect_equal(bf_tau_zero_iwmde[["method"]], "Savage-Dickey (IWMDE)")
  expect_true(is.finite(attr(bf_tau_zero_iwmde, "raw_BF")))

  context <- .iwmde_context(fit)
  tau_prior_sd <- fit[["priors"]][["outcome"]][["tau"]][["parameters"]][["sd"]]
  oracle_cases <- list(
    qCMDE = list(
      bf      = bf_tau_zero,
      control = list(
        n_points             = 30,
        samples              = 240,
        normalization_points = 60
      )
    ),
    IWMDE = list(
      bf      = bf_tau_zero_iwmde,
      control = list(
        n_points             = 30,
        samples              = 240,
        normalization_points = 80
      )
    )
  )

  for (method in names(oracle_cases)) {
    case <- oracle_cases[[method]]
    estimate <- .iwmde_estimate(
      context         = context,
      parameter       = "tau",
      density_method  = method,
      density_control = c(
        case[["control"]],
        list(display_grid = "ordinate")
      ),
      outputs         = "ordinate",
      values          = 0,
      parameter_spec  = list(
        type             = "primitive",
        conditional      = NULL,
        conditional_rule = "AND"
      ),
      metadata        = list(parameter = "tau"),
      cache           = .iwmde_estimate_cache()
    )
    ordinate <- estimate[["posterior_ordinate"]]

    expect_equal(ordinate[["value"]], 0)
    expect_equal(ordinate[["evaluation_value"]], 0)
    expect_true(.iwmde_posterior_ordinate_supports_bf(ordinate))

    prior_ordinate <- 2 * stats::dnorm(
      ordinate[["evaluation_value"]],
      mean = 0,
      sd   = tau_prior_sd
    )
    expected_bf <- prior_ordinate / ordinate[["ordinate"]]
    expect_equal(
      log(as.numeric(attr(case[["bf"]], "raw_BF"))),
      log(expected_bf),
      tolerance = 1e-4
    )
  }
})


test_that("marginal means hypothesis wrapper resolves aliases and guards qCMDE", {

  skip_if_not_certification("This case computes fitted marginal qCMDE ordinates.")
  skip_on_cran()
  skip_if_missing_fits("bcg_meta-regression2")

  fit <- load_fit("bcg_meta-regression2")
  mm_qcmde <- marginal_means(
    fit,
    density_method  = "qCMDE",
    density_control = list(
      n_points             = 40,
      samples              = 240,
      normalization_points = 50
    ),
    n_samples       = 1000
  )

  level_bf <- hypothesis(
    mm_qcmde,
    "alloc[alternate] > alloc[random]",
    include_method = TRUE,
    seed    = 11
  )
  expect_equal(level_bf[["method"]], "prior-posterior odds")
  point_bf <- hypothesis(
    mm_qcmde,
    "alloc[random] = 0",
    include_method = TRUE,
    density_method = "qCMDE"
  )

  expect_equal(point_bf[["method"]], "Savage-Dickey (qCMDE)")
  expect_true(is.finite(point_bf[["BF_error"]]))
  expect_error(
    hypothesis(
      mm_qcmde,
      "alloc = 0",
      density_method = "qCMDE"
    ),
    "alloc\\[level\\] = 0"
  )
  point_bf_default <- hypothesis(
    mm_qcmde,
    "alloc[random] = 0",
    density_method = "qCMDE",
    include_method = TRUE
  )
  expect_equal(point_bf_default[["method"]], "Savage-Dickey (qCMDE)")

  mm_kde <- marginal_means(fit, n_samples = 1000)
  contrast_kde <- hypothesis(
    mm_kde,
    paste(
      "alloc[random] < alloc[alternate] vs",
      "alloc[random] = alloc[alternate]"
    ),
    density_method = "KDE",
    seed           = 11
  )
  contrast_explicit_kde <- hypothesis(
    mm_kde,
    paste(
      "alloc[random] - alloc[alternate] < 0 vs",
      "alloc[random] - alloc[alternate] = 0"
    ),
    density_method = "KDE",
    seed           = 11
  )
  expect_equal(
    attr(contrast_kde, "raw_BF"),
    attr(contrast_explicit_kde, "raw_BF"),
    tolerance = 1e-12
  )

  point_bf_kde <- hypothesis(
    mm_kde,
    "alloc[alternate] = 0",
    include_method = TRUE,
    density_method = "qCMDE",
    density_control = list(
      n_points             = 40,
      samples              = 240,
      normalization_points = 50
    )
  )
  expect_equal(point_bf_kde[["method"]], "Savage-Dickey (qCMDE)")
})


test_that("marginal means qCMDE hypotheses compute missing ordinates on demand", {

  condition_key <- "OR\r2\rmu_alloc\rmu_intercept"
  sample <- with_draw_metadata(
    stats::rnorm(40),
    linear_weights = c(mu_intercept = 1, mu_alloc = 1),
    prior_density  = BayesTools::prior(
      "normal",
      parameters = list(mean = 0, sd = 1)
    ),
    condition      = list(
      effective_conditional      = c("mu_intercept", "mu_alloc"),
      effective_conditional_rule = "OR",
      condition_key              = condition_key
    )
  )
  inference <- structure(
    list(
      averaged    = list(mu_alloc = list(alternate = sample)),
      conditional = list(mu_alloc = list(alternate = sample)),
      inference   = list()
    ),
    class = c("marginal_inference", "list")
  )
  object <- list(
    inference        = inference,
    parameters       = "mu_alloc",
    term_map         = data.frame(
      term             = "alloc",
      parameter        = "mu_alloc",
      label            = "alloc",
      stringsAsFactors = FALSE
    ),
    conditional_rule = "OR",
    density_method   = "KDE"
  )
  class(object) <- "marginal_means.brma"
  object <- .test_marginal_analysis(object, c("RoBMA", "brma"))

  captured <- NULL
  minimal_context <- function(object, integration_control = NULL) {

    list(
      source            = object,
      posterior_samples = cbind(
        mu_intercept = seq(-1, 1, length.out = 40),
        mu_alloc     = seq(.5, -.5, length.out = 40)
      ),
      object = list(
        fit        = list(),
        likelihood = list(family = "normal"),
        data       = list(measure = "yi")
      )
    )
  }
  testthat::local_mocked_bindings(
    .iwmde_context = minimal_context,
    .iwmde_row_states = function(context, rows, parameter = NULL,
                                 parameter_spec = NULL, estimator = NULL) {

      lapply(rows, function(row) {
        .iwmde_new_row_state(list(baseline_log_q = 0))
      })
    },
    .iwmde_execute_plan_diagnostic = function(
        context, plan, output, execution_cache = NULL,
        diagnostic_cache = NULL) {

      values <- plan[["grids"]][["requested_values"]]
      list(
        status      = "ok",
        target_key  = plan[["target"]][["target_key"]],
        iwmde = list(x = values[[1L]], y = 2, log_y = log(2),
          mcse = .01, relative_mcse = .01, finite_terms = 60L, ess = 30,
          max_weight_share = .2, max_log_ratio = 0,
          ordinate_relative_change = 0, lattice_resolution_relative_error = 0),
        diagnostics = list(
          bf_included         = TRUE,
          bf_value            = values[[1L]],
          bf_evaluation_value = values[[1L]],
          bf_ordinate         = 2,
          bf_mcse             = .01,
          bf_relative_mcse    = .01,
          bf_error_percent    = 1,
          bf_finite_terms     = 60,
          bf_ess              = 30,
          bf_max_weight_share = .2,
          bf_max_log_ratio    = 0,
          active_mass         = 1,
          final_normalization_integral = 1,
          support_grid_normalization_integral = 1,
          bf_ordinate_relative_change = 0,
          bf_lattice_resolution_relative_error = 0,
          max_ordinate_relative_change = 0,
          max_normalizer_relative_change = 0,
          normalization_range    = c(-1, 1),
          estimator              = plan[["method"]],
          weight_method          = "mock"
        )
      )
    },
    .package = "RoBMA"
  )
  # The engine evaluates a group through its draw evaluator.
  testthat::local_mocked_bindings(
    .hypothesis_BF_draws = function(posterior, hypothesis, parameter,
                                     density_method, ...) {

      captured <<- list(
        posterior      = posterior,
        hypothesis     = hypothesis,
        parameter      = parameter,
        density_method = density_method
      )
      return("ok")
    },
    .package = "BayesTools"
  )

  out <- hypothesis(
    object,
    "alloc[alternate] = 0",
    density_method  = "qCMDE",
    density_control = list(
      n_points             = 20,
      samples              = 20,
      normalization_points = 20
    )
  )

  ordinate <- BayesTools::posterior_metadata(
    captured[["posterior"]][["conditional"]][["mu_alloc"]][["alternate"]],
    "posterior_ordinate"
  )

  expect_equal(as.character(out), "ok")
  expect_equal(captured[["density_method"]], "precomputed")
  expect_true(BayesTools::posterior_ordinate_has_value(ordinate, 0))
  expect_equal(ordinate[["condition_key"]], condition_key)
})


test_that("marginal means qCMDE hypotheses reuse only compatible ordinates", {

  condition_key <- "OR\r2\rmu_alloc\rmu_intercept"
  density_control <- .density_control_normalize(
    density_method  = "qCMDE",
    density_control = list(
      n_points             = 20,
      samples              = 20,
      normalization_points = 20
    )
  )
  sample <- with_draw_metadata(
    stats::rnorm(40),
    linear_weights = c(mu_intercept = 1, mu_alloc = 1),
    prior_density  = BayesTools::prior(
      "normal",
      parameters = list(mean = 0, sd = 1)
    ),
    condition      = list(
      effective_conditional      = c("mu_intercept", "mu_alloc"),
      effective_conditional_rule = "OR",
      condition_key              = condition_key
    )
  )
  make_object <- function(sample) {

    inference <- structure(
      list(
        averaged    = list(mu_alloc = list(alternate = sample)),
        conditional = list(mu_alloc = list(alternate = sample)),
        inference   = list()
      ),
      class = c("marginal_inference", "list")
    )
    object <- list(
      inference        = inference,
      parameters       = "mu_alloc",
      term_map         = data.frame(
        term             = "alloc",
        parameter        = "mu_alloc",
        label            = "alloc",
        stringsAsFactors = FALSE
      ),
      conditional_rule = "OR",
      density_method   = "KDE"
    )
    class(object) <- "marginal_means.brma"
    object <- .test_marginal_analysis(object, c("RoBMA", "brma"))

    return(object)
  }
  make_diagnostic <- function(method, ordinate) {

    list(
      status      = "ok",
      iwmde = list(x = 0, y = ordinate, log_y = log(ordinate),
        mcse = .01, relative_mcse = .01, finite_terms = 60L, ess = 30,
        max_weight_share = .2, max_log_ratio = 0,
        ordinate_relative_change = 0, lattice_resolution_relative_error = 0),
      diagnostics = list(
        bf_included         = TRUE,
        bf_value            = 0,
        bf_evaluation_value = 0,
        bf_ordinate         = ordinate,
        bf_mcse             = .01,
        bf_relative_mcse    = .01,
        bf_error_percent    = 1,
        bf_finite_terms     = 60,
        bf_ess              = 30,
        bf_max_weight_share = .2,
        bf_max_log_ratio    = 0,
        active_mass         = 1,
        final_normalization_integral = 1,
        support_grid_normalization_integral = 1,
        bf_ordinate_relative_change = 0,
        bf_lattice_resolution_relative_error = 0,
        max_ordinate_relative_change = 0,
        max_normalizer_relative_change = 0,
        normalization_range = c(-1, 1),
        estimator           = method,
        weight_method       = "mock"
      )
    )
  }
  # Factor-level producers declare the exact parent[level] child identity in
  # the posterior metadata (model-interface.md); a stored ordinate that names
  # the parent alone is not the requested child's.
  metadata <- .iwmde_posterior_metadata(
    samples   = sample,
    parameter = "mu_alloc[alternate]",
    level     = "alternate"
  )
  compatible_object <- make_object(sample)
  minimal_context <- function(object, integration_control = NULL) {

    list(
      source            = object,
      posterior_samples = cbind(
        mu_intercept = seq(-1, 1, length.out = 40),
        mu_alloc     = seq(.5, -.5, length.out = 40)
      ),
      object = list(
        fit        = list(),
        likelihood = list(family = "normal"),
        data       = list(measure = "yi")
      )
    )
  }
  row_states_mock <- function(context, rows, parameter = NULL,
                              parameter_spec = NULL, estimator = NULL) {

    lapply(rows, function(row) {
      .iwmde_new_row_state(list(baseline_log_q = 0))
    })
  }
  testthat::local_mocked_bindings(
    .iwmde_row_states = row_states_mock,
    .package = "RoBMA"
  )
  compatible_spec <- .iwmde_marginal_means_specs(
    marginal_means_object = compatible_object,
    parameter             = "mu_alloc",
    type                  = "conditional",
    levels                = "alternate"
  )[[1L]]
  compatible_plan <- .iwmde_plan(
    context         = minimal_context(compatible_object),
    parameter       = compatible_spec[["label"]],
    density_method  = "qCMDE",
    density_control = density_control,
    outputs         = "ordinate",
    values          = 0,
    parameter_spec  = compatible_spec,
    metadata        = metadata
  )
  compatible_diagnostic <- make_diagnostic("q_grid_cmde", 2)
  compatible_diagnostic[["target_key"]] <- compatible_plan[["target"]][["target_key"]]
  compatible_diagnostic[["plan"]]       <- compatible_plan
  compatible <- .iwmde_posterior_ordinate_attribute(
    diagnostic      = compatible_diagnostic,
    density_method  = "qCMDE",
    metadata        = metadata,
    density_control = density_control
  )
  incompatible <- .iwmde_posterior_ordinate_attribute(
    diagnostic      = make_diagnostic("iwmde", 3),
    density_method  = "IWMDE",
    metadata        = metadata,
    density_control = density_control
  )

  calls <- 0L
  testthat::local_mocked_bindings(
    .iwmde_context = minimal_context,
    .iwmde_execute_plan_diagnostic = function(
        context, plan, output, execution_cache = NULL,
        diagnostic_cache = NULL) {

      calls <<- calls + 1L
      diagnostic <- make_diagnostic(plan[["method"]], 4)
      diagnostic[["target_key"]] <- plan[["target"]][["target_key"]]
      diagnostic
    },
    .package = "RoBMA"
  )

  compatible_sample <- sample
  BayesTools::posterior_metadata(compatible_sample, "posterior_ordinate") <- compatible
  reused <- engine_marginal_attach(
    object          = make_object(compatible_sample),
    parameter       = "mu_alloc",
    hypothesis      = "mu_alloc[alternate] = 0",
    density_method  = "qCMDE",
    density_control = density_control
  )
  reused_ordinate <- BayesTools::posterior_metadata(
    reused[["inference"]][["conditional"]][["mu_alloc"]][["alternate"]],
    "posterior_ordinate"
  )

  expect_equal(calls, 0L)
  expect_equal(reused_ordinate[["ordinate"]], 2)

  incompatible_sample <- sample
  BayesTools::posterior_metadata(
    incompatible_sample,
    "posterior_ordinate"
  ) <- incompatible
  recomputed <- engine_marginal_attach(
    object          = make_object(incompatible_sample),
    parameter       = "mu_alloc",
    hypothesis      = "mu_alloc[alternate] = 0",
    density_method  = "qCMDE",
    density_control = density_control
  )
  recomputed_ordinate <- BayesTools::posterior_metadata(
    recomputed[["inference"]][["conditional"]][["mu_alloc"]][["alternate"]],
    "posterior_ordinate"
  )

  expect_equal(calls, 1L)
  expect_equal(recomputed_ordinate[["ordinate"]], 4)
  expect_equal(recomputed_ordinate[["density_method"]], "qCMDE")

  # The legacy identity (the parent name without the level) is recomputed even
  # though its method, value and controls match the request.
  legacy_sample <- sample
  BayesTools::posterior_metadata(legacy_sample, "posterior_ordinate") <-
    .iwmde_posterior_ordinate_attribute(
      diagnostic      = compatible_diagnostic,
      density_method  = "qCMDE",
      metadata        = .iwmde_posterior_metadata(
        samples   = sample,
        parameter = "mu_alloc",
        level     = "alternate"
      ),
      density_control = density_control
    )
  legacy <- engine_marginal_attach(
    object          = make_object(legacy_sample),
    parameter       = "mu_alloc",
    hypothesis      = "mu_alloc[alternate] = 0",
    density_method  = "qCMDE",
    density_control = density_control
  )
  legacy_ordinate <- BayesTools::posterior_metadata(
    legacy[["inference"]][["conditional"]][["mu_alloc"]][["alternate"]],
    "posterior_ordinate"
  )

  expect_equal(calls, 2L)
  expect_equal(legacy_ordinate[["ordinate"]], 4)
})


test_that("marginal means hypotheses select averaged or conditioned marginals", {

  make_parameter <- function(label) {

    level <- structure(
      stats::rnorm(20),
      class = c("marginal_posterior.simple", "numeric"),
      marker = label
    )
    BayesTools::posterior_metadata(level, "prior_density") <-
      BayesTools::prior("normal", list(0, 1))
    out <- structure(
      list(alternate = level),
      class     = c("marginal_posterior.factor", "list"),
      parameter = "mu_alloc"
    )

    return(out)
  }

  object <- list(
    inference = structure(
      list(
        averaged    = list(mu_alloc = make_parameter("averaged")),
        conditional = list(mu_alloc = make_parameter("conditional")),
        inference   = list()
      ),
      class = c("marginal_inference", "list")
    ),
    term_map = data.frame(
      term             = "alloc",
      parameter        = "mu_alloc",
      label            = "alloc",
      check.names      = FALSE,
      stringsAsFactors = FALSE
    ),
    density_method = "KDE",
    model_averaged = TRUE
  )
  class(object) <- "marginal_means.brma"
  object <- .test_marginal_analysis(object, c("RoBMA", "brma"), fitted = FALSE)

  captured <- list()
  testthat::local_mocked_bindings(
    .hypothesis_BF_draws = function(posterior, hypothesis, parameter,
                                     density_method, ...) {

      captured[[length(captured) + 1L]] <<- list(
        posterior      = posterior,
        hypothesis     = hypothesis,
        parameter      = parameter,
        density_method = density_method
      )

      return("ok")
    },
    .package = "BayesTools"
  )

  expect_equal(
    hypothesis(object, "alloc[alternate] > 0", conditional = FALSE),
    "ok"
  )
  expect_equal(
    hypothesis(object, "alloc[alternate] = 0"),
    "ok"
  )
  expect_warning(
    expect_equal(
      hypothesis(object, "alloc[alternate] > 0", type = "conditional"),
      "ok"
    ),
    "Unused argument.*'type'"
  )

  # The model-averaged statement reads the averaged marginal means; the
  # default reads the conditional ones for regions and points alike.
  expected_types <- c("averaged", "conditional", "conditional")
  for (i in seq_along(captured)) {
    call <- captured[[i]]
    expect_identical(
      call[["posterior"]][["conditional"]],
      object[["inference"]][[expected_types[[i]]]]
    )
    expect_equal(call[["parameter"]], "mu_alloc")
    expect_equal(call[["density_method"]], "KDE")
  }
  expect_equal(
    vapply(captured, function(call) {
      expect_s3_class(call[["hypothesis"]], "BayesTools_hypothesis_ast")
      BayesTools::hypothesis_render(call[["hypothesis"]])
    }, character(1)),
    c(
      "`mu_alloc[alternate]` > 0",
      "`mu_alloc[alternate]` = 0",
      "`mu_alloc[alternate]` > 0"
    )
  )
})


test_that("marginal means hypothesis density methods use public names", {

  expect_false("type" %in% names(formals(hypothesis.marginal_means.brma)))
  expect_true("density_method" %in% names(formals(hypothesis.marginal_means.brma)))
  expect_null(formals(hypothesis.marginal_means.brma)[["density_method"]])
})


test_that("marginal means routes level-contrast KDE through the certified target", {

  level_posterior <- structure(
    list(
      random    = seq(-1, 1, length.out = 20),
      alternate = seq(-0.5, 1.5, length.out = 20)
    ),
    class     = c("marginal_posterior.factor", "list"),
    parameter = "mu_alloc"
  )
  posterior <- list(mu_alloc = level_posterior)
  object <- list(
    inference = structure(
      list(
        averaged    = posterior,
        conditional = posterior,
        inference   = list()
      ),
      class = c("marginal_inference", "list")
    ),
    term_map = data.frame(
      term             = "alloc",
      parameter        = "mu_alloc",
      label            = "alloc",
      stringsAsFactors = FALSE
    ),
    density_method = "KDE"
  )
  class(object) <- "marginal_means.brma"
  object <- .test_marginal_analysis(object)

  captured <- NULL
  target_posterior <- with_draw_metadata(
    seq(-1.5, 0.5, length.out = 20),
    class         = c("marginal_posterior.simple", "marginal_posterior"),
    prior_density = BayesTools:::.prior_linear_combination_density(
      prior_list = list(contrast = BayesTools::prior("normal", list(0, sqrt(2)))),
      weights = c(contrast = 1), n_grid = 1024L
    ),
    atoms         = BayesTools::posterior_atom_attribute()
  )
  testthat::local_mocked_bindings(
    hypothesis_linear_target = function(posterior, hypothesis, parameter) {
      captured <<- list(posterior = posterior, hypothesis = hypothesis,
                        parameter = parameter)
      list(
        posterior  = target_posterior,
        hypothesis = BayesTools::hypothesis_rewrite(
          BayesTools::hypothesis_parse("theta < 0 vs theta = 0"),
          c(theta = "contrast")
        ),
        parameter  = "contrast",
        weights    = c(random = 1, alternate = -1)
      )
    },
    .package = "BayesTools"
  )

  out <- hypothesis(
    object,
    paste(
      "alloc[random] < alloc[alternate] vs",
      "alloc[random] = alloc[alternate]"
    ),
    density_method = "KDE",
    include_method = TRUE
  )

  reference <- BayesTools::hypothesis_BF(
    target_posterior, hypothesis = "contrast < 0 vs contrast = 0",
    parameter = "contrast", density_method = "KDE"
  )
  expect_equal(attr(out, "raw_BF"), attr(reference, "raw_BF"))
  expect_identical(out[["method"]], "transitive Savage-Dickey (KDE)")
  expect_identical(captured[["posterior"]], object$inference$averaged$mu_alloc)
  expect_identical(lapply(captured[["posterior"]], as.numeric), lapply(level_posterior, as.numeric))
  expect_identical(captured[["parameter"]], "mu_alloc")
  expect_s3_class(captured[["hypothesis"]], "BayesTools_hypothesis_ast")
})


test_that("marginal means region hypotheses use KDE with stored density methods", {

  posterior <- list(
    mu_alloc = structure(
      list(alternate = stats::rnorm(20)),
      class = c("marginal_posterior.factor", "list")
    )
  )
  object <- list(
    inference = structure(
      list(
        averaged    = posterior,
        conditional = posterior,
        inference   = list()
      ),
      class = c("marginal_inference", "list")
    ),
    term_map = data.frame(
      term             = "alloc",
      parameter        = "mu_alloc",
      label            = "alloc",
      stringsAsFactors = FALSE
    ),
    density_method = "qCMDE"
  )
  class(object) <- "marginal_means.brma"
  object <- .test_marginal_analysis(object, fitted = FALSE)

  captured <- character()
  testthat::local_mocked_bindings(
    .hypothesis_BF_draws = function(..., density_method) {
      captured <<- c(captured, density_method)
      return("ok")
    },
    .package = "BayesTools"
  )

  expect_equal(hypothesis(object, "alloc[alternate] > 0"), "ok")
  expect_equal(
    hypothesis(
      object,
      "alloc[alternate] > 0",
      density_method = "KDE"
    ),
    "ok"
  )
  expect_equal(captured, c("KDE", "KDE"))
})


test_that("marginal means hypothesis rejects normal density method", {

  skip_on_cran()
  skip_if_missing_fits("bcg_meta-regression2")

  fit <- load_fit("bcg_meta-regression2")
  mm  <- marginal_means(fit, n_samples = 1000)

  expect_error(
    hypothesis(
      mm,
      "alloc[random] = 0",
      density_method = "normal"
    ),
    "density_method.*must be one of"
  )
})


test_that("factor-level PET moderator point null agrees with bridge oracle", {

  skip_if_not_certification("This bridge comparison uses 2,000-row density budgets.")
  skip_on_cran()
  skip_if_missing_fits(c(
    "dat.lehmann2018-PET",
    "dat.lehmann2018-PETreg"
  ))

  fit_full <- load_fit("dat.lehmann2018-PETreg")
  fit_null <- load_fit("dat.lehmann2018-PET")

  .hypothesis_expect_bridge_ready(fit_full)
  .hypothesis_expect_bridge_ready(fit_null)
  .expect_bridge_nesting(
    fit_null,
    fit_full,
    "Preregistered"
  )

  bf_bridge <- .hypothesis_bridge_bf01(fit_null, fit_full)
  bf_kde <- hypothesis(
    fit_full,
    "Preregistered[Pre-Registered] = 0",
    density_method = "KDE",
    n_samples      = 2000
  )
  bf_qcmde <- hypothesis(
    fit_full,
    "Preregistered[Pre-Registered] = 0",
    include_method = TRUE,
    density_method  = "qCMDE",
    density_control = list(
      n_points             = 60,
      samples              = 2000,
      normalization_points = 100
    ),
    n_samples       = 1000
  )
  bf_iwmde <- hypothesis(
    fit_full,
    "Preregistered[Pre-Registered] = 0",
    include_method = TRUE,
    density_method  = "IWMDE",
    density_control = list(
      n_points = 60,
      samples  = 2000
    ),
    n_samples       = 1000
  )

  expect_equal(log(attr(bf_kde, "raw_BF")), log(1 / bf_bridge),
               tolerance = 0.35)
  .hypothesis_expect_bridge_agreement(bf_qcmde, fit_null, fit_full)
  .hypothesis_expect_bridge_agreement(bf_iwmde, fit_null, fit_full)
  expect_equal(bf_qcmde[["method"]], "Savage-Dickey (qCMDE)")
  expect_true(is.finite(bf_qcmde[["BF_error"]]))
  expect_equal(bf_iwmde[["method"]], "Savage-Dickey (IWMDE)")
  expect_true(is.finite(bf_iwmde[["BF_error"]]))
})


test_that("qCMDE requires direct point-null expressions", {

  skip_on_cran()
  skip_if_missing_fits("konstantopoulos2011_3lvl2")

  fit <- load_fit("konstantopoulos2011_3lvl2")

  expect_error(
    hypothesis(
      fit,
      "vi + 0 = 0",
      density_method  = "qCMDE",
      density_control = list(
        n_points             = 40,
        samples              = 120,
        normalization_points = 50
      ),
      n_samples       = 1000
    ),
    "direct parameter or level reference"
  )
})


test_that("qCMDE/IWMDE infer the sole marginal-means factor level", {

  captured_level <- NULL
  object <- list(
    inference = list(
      conditional = list(mu_alloc = list(random = stats::rnorm(20)))
    )
  )
  class(object) <- "marginal_means.brma"
  object <- .test_marginal_analysis(object)
  testthat::local_mocked_bindings(
    .check_iwmde_available = function(...) invisible(TRUE),
    .iwmde_check_point_ordinate_supported = function(...) invisible(TRUE),
    .iwmde_context = function(...) list(),
    .hypothesis_density_attach_marginal_level = function(
        posterior, request, ...) {

      captured_level <<- request[["level"]]
      # The engine requires a valid ordinate at every requested value.
      BayesTools::posterior_metadata(
        posterior[[request[["level"]]]], "posterior_ordinate"
      ) <- BayesTools::posterior_ordinate_attribute(
        value          = request[["values"]],
        ordinate       = rep(1, length(request[["values"]])),
        method         = "qCMDE",
        density_method = "qCMDE"
      )
      posterior
    },
    .package = "RoBMA"
  )

  out <- engine_marginal_attach(
    object          = object,
    parameter       = "mu_alloc",
    hypothesis      = "mu_alloc = 0",
    density_method  = "qCMDE",
    density_control = list()
  )

  expect_identical(captured_level, "random")
  expect_named(
    out[["inference"]][["conditional"]][["mu_alloc"]],
    "random"
  )
})


test_that("compound point nulls cannot bypass declared atoms", {

  fit_name <- "dat.lehmann2018_RoBMA"
  if (!fit_name %in% list_fits(validate = FALSE, active_only = TRUE)) {
    skip("Raw product-space fit is unavailable.")
  }
  fit <- load_fit(fit_name, validate = FALSE)

  expect_error(
    hypothesis(
      fit,
      "mu = 0",
      density_method = "KDE",
      n_samples      = 200,
      conditional    = FALSE
    ),
    "This parameter has a null component, so its evidence against the null is the inclusion Bayes factor",
    fixed = TRUE
  )
  expect_error(
    hypothesis(
      fit,
      "2 * mu = 0",
      density_method = "KDE",
      n_samples      = 200,
      conditional    = FALSE
    ),
    "direct parameter or level reference"
  )
})


test_that("certified exp-affine KDE respects its open support", {

  fit_name <- "bangertdrowns2004_location-scale"
  if (!fit_name %in% list_fits(validate = FALSE, active_only = TRUE)) {
    skip("Raw location-scale fit is unavailable.")
  }
  fit <- load_fit(fit_name, validate = FALSE)

  # The original-scale heterogeneity intercept is the truncated-normal fitted
  # intercept (a log source) times the exp of the scaled slope's Gaussian
  # part: its certified prior density is the exact scale product, so point
  # tests run with KDE and equal the independent Savage-Dickey computation
  # (prior ordinate by numerical integration over the slope prior, posterior
  # ordinate the kernel sum of the fitted draws reflected at 0;
  # helper-contracts.R). Region tests use the density.
  point <- expect_silent(hypothesis(
    fit,
    "log_tau_intercept = 0.2",
    component      = "scale",
    density_method = "KDE",
    n_samples      = 500,
    seed           = 1,
    include_densities = TRUE
  ))
  reference <- exp_affine_scale_intercept_reference(fit, slope = "ni100", value = 0.2)
  expect_equal(as.numeric(point[["prior_density"]]), reference[["prior"]], tolerance = 1e-10)
  expect_equal(as.numeric(point[["posterior_density"]]), reference[["posterior"]], tolerance = 1e-12)
  expect_equal(attr(point, "raw_BF"), reference[["prior"]] / reference[["posterior"]],
               tolerance = 1e-10)
  # The plan tests the BayesTools marginal posterior of the target: the
  # fitted draws of the intercept with the exact support of the map, atom-free
  # and unconditional, and the prior density of the fitted coefficient
  # transform (JAGS_formula_prior_density() in the same prior context).
  plan <- engine_plans(
    fit, "log_tau_intercept = 0.2", component = "scale", n_samples = 500
  )[[1L]]
  posterior <- plan[["draws"]][["posterior"]]
  expect_identical(plan[["kind"]], "exp_affine")
  expect_s3_class(posterior, "marginal_posterior.simple")
  expect_equal(as.numeric(posterior), reference[["draws"]], tolerance = 1e-12)
  expect_identical(
    BayesTools::posterior_metadata(posterior, "support")[["bounds"]],
    c(0, Inf)
  )
  expect_true(BayesTools::posterior_metadata(posterior, "support")[["exact"]])
  expect_true(BayesTools::posterior_atoms_free(posterior))
  expect_true(BayesTools::posterior_metadata(posterior, "condition")[["averaged"]])
  transform_density <- BayesTools::JAGS_formula_prior_density(
    fit          = fit[["fit"]],
    parameter    = "log_tau",
    target       = "log_tau_intercept",
    target_scale = "original",
    context      = BayesTools::posterior_metadata(plan[["draws"]][["samples"]], "prior_context")
  )
  for (value in c(0.05, 0.2, 1, 3)) {
    expect_equal(
      BayesTools::prior_density_ordinate(plan[["prior_density"]], value)[["log_density"]],
      BayesTools::prior_density_ordinate(transform_density, value)[["log_density"]],
      tolerance = 1e-12,
      info      = value
    )
  }
  # hypothesis_quantities() renders the same plan: a KDE-only point test.
  quantities <- hypothesis_quantities(fit)
  intercept  <- quantities[quantities[["parameter"]] == "log_tau_intercept" &
                             quantities[["component"]] == "scale", , drop = FALSE]
  expect_true(unique(intercept[["point_test"]]))
  expect_identical(unique(intercept[["point_test_methods"]]), "KDE")
  direction <- expect_silent(hypothesis(
    fit,
    "log_tau_intercept > 0.2",
    component      = "scale",
    density_method = "KDE",
    n_samples      = 500,
    seed           = 1
  ))

  expect_s3_class(direction, "BayesTools_hypothesis_BF")
  expect_true(is.finite(attr(direction, "raw_BF")))
  expect_error(
    hypothesis(
      fit,
      "log_tau_intercept = 0",
      component      = "scale",
      density_method = "KDE",
      n_samples      = 500
    ),
    "outside or on the boundary"
  )
  expect_error(
    hypothesis(
      fit,
      "log_tau_intercept = -1",
      component      = "scale",
      density_method = "KDE",
      n_samples      = 500
    ),
    "outside or on the boundary"
  )
})


test_that("model-averaged hypotheses are conditional by default on coefficients and marginal means", {

  skip_if_missing_fits("hypothesis_plan_model_averaged")
  fit <- load_fit("hypothesis_plan_model_averaged")
  emm <- marginal_means(fit, bf = FALSE, density_method = "KDE")
  levels <- names(emm[["inference"]][["averaged"]][["mu_g1"]])
  a <- paste0("g1[", levels[[1L]], "]")
  b <- paste0("g1[", levels[[2L]], "]")
  equal <- paste(a, "=", b)
  run   <- function(object, statement, ...) {
    hypothesis(object, statement, density_method = "KDE", seed = 1, ...)
  }
  log_BF <- function(result) attr(result, "raw_log_BF")

  # Coefficients: the inclusion event is the default and is named under the
  # table; the model-averaged difference has a point mass at zero.
  default <- expect_no_warning(run(fit, equal))
  expect_identical(log_BF(default), log_BF(run(fit, equal, conditional = TRUE)))
  expect_match(attr(default, "footnotes"), "g1: conditional on its inclusion (posterior probability",
               fixed = TRUE)
  expect_error(run(fit, equal, conditional = FALSE))

  # Marginal means: a difference of two levels is conditioned on the factor
  # (the intercept cancels) and is the test of the fitted coefficients.
  marginal <- expect_no_warning(run(emm, equal))
  expect_equal(log_BF(marginal), log_BF(default), tolerance = 1e-8)
  expect_identical(attr(marginal, "footnotes"), attr(default, "footnotes"))

  # A level is conditioned on the inclusion of the intercept or the factor. A
  # point against a region is the point against the unconstrained posterior
  # times the unconstrained posterior against the region.
  mixed  <- run(emm, sprintf("%1$s > 0 vs %1$s = 0", a))
  point  <- run(emm, sprintf("%1$s != 0 vs %1$s = 0", a))
  region <- run(emm, sprintf("%1$s > 0 vs unconstrained", a))
  expect_equal(log_BF(mixed), log_BF(point) + log_BF(region), tolerance = 1e-10)
  expect_match(attr(mixed, "footnotes"), "conditional on the inclusion of at least one of",
               fixed = TRUE)
  # the model-averaged marginal mean has a point mass where both are excluded
  expect_error(run(emm, sprintf("%1$s != 0 vs %1$s = 0", a), conditional = FALSE),
               class = "BayesTools_point_mass_at_null")
  averaged <- run(emm, sprintf("%s > 0", a), conditional = FALSE)
  expect_null(attr(averaged, "footnotes"))

  # Point and region statements, and points on several levels, share a call.
  statements <- c(sprintf("%s = 0", a), sprintf("%s > 0", b), sprintf("%s = 0", b))
  together   <- run(emm, statements)
  expect_equal(
    log_BF(together),
    vapply(statements, function(statement) log_BF(run(emm, statement)), numeric(1), USE.NAMES = FALSE),
    tolerance = 1e-10
  )

  # More than two hypotheses: each against the others, and every pair.
  parts <- sprintf(c("%s < 0", "%s = 0", "%s > 0"), a)
  three <- run(emm, paste(parts, collapse = " vs "), include_pairwise = TRUE)
  expect_identical(three[["Alternative"]], parts)
  expect_identical(three[["Null"]], rep("others", 3L))
  values <- exp(vapply(parts, function(part) {
    log_BF(run(emm, paste(part, "vs unconstrained")))
  }, numeric(1)))
  expect_equal(
    log_BF(three),
    log(vapply(seq_along(values), function(k) values[[k]] / mean(values[-k]), numeric(1))),
    tolerance = 1e-10
  )
  pairwise <- attr(three, "pairwise")
  expect_identical(pairwise[["Alternative"]], parts[c(1L, 1L, 2L)])
  expect_identical(pairwise[["Null"]], parts[c(2L, 3L, 3L)])
  expect_equal(log_BF(pairwise)[[3L]], -log_BF(mixed), tolerance = 1e-10)
  expect_error(run(emm, sprintf("%1$s < 1 vs %1$s = 0 vs %1$s > 0", a)), "overlap",
               class = "BayesTools_hypothesis_statement")
})


test_that("conditioning does not change the hypotheses of a single model", {

  skip_if_missing_fits("hypothesis_plan_meandif")
  fit <- load_fit("hypothesis_plan_meandif")
  emm <- marginal_means(fit, bf = FALSE, density_method = "KDE")
  levels <- names(emm[["inference"]][["averaged"]][["mu_g1"]])
  statements <- c(
    sprintf("g1[%s] = 0", levels[[1L]]),
    sprintf("g1[%1$s] > g1[%2$s]", levels[[1L]], levels[[2L]]),
    sprintf("g1[%1$s] > 0 vs g1[%1$s] = 0", levels[[2L]])
  )
  for (object in list(fit, emm)) {
    conditional <- expect_no_warning(
      hypothesis(object, statements, density_method = "KDE", seed = 1)
    )
    averaged <- hypothesis(object, statements, conditional = FALSE, density_method = "KDE", seed = 1)
    expect_identical(attr(conditional, "raw_log_BF"), attr(averaged, "raw_log_BF"))
    expect_null(attr(conditional, "footnotes"))
  }
})
