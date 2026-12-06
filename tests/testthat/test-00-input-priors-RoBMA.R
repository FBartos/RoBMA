context("Prior input handling for RoBMA (mixture priors)")

test_that("complete scale intercepts preserve support and reject unconsumed globals", {

  dat <- data.frame(yi = c(0.1, 0.2, 0.3, 0.4), sei = rep(0.2, 4), x = c(-1, 0, 1, 2))
  normal <- BayesTools::prior("normal", list(0, 1))
  positive <- BayesTools::prior("point", list(0.3))
  base <- list(yi = quote(yi), sei = quote(sei), scale = ~ x, data = dat, measure = "GEN",
    prior_effect = normal, prior_scale = list(intercept = positive, x = normal), only_priors = TRUE, silent = TRUE)
  for (constructor in list(brma, BMA)) {
    expect_silent(object <- do.call(constructor, base))
    expect_identical(object$priors$scale$intercept$parameters$location, 0.3)
    for (value in list(NULL, FALSE, BayesTools::prior("gamma", list(2, 2)))) {
      args <- base
      args["prior_heterogeneity"] <- list(value)
      expect_error(do.call(constructor, args), "prior_heterogeneity", class = "RoBMA_prior_intercept_conflict", fixed = TRUE)
    }
    for (value in list(NULL, FALSE, BayesTools::prior("point", list(-0.2)), BayesTools::prior("point", list(0)))) {
      args <- base
      args$prior_scale <- list(intercept = value, x = normal)
      condition <- tryCatch(do.call(constructor, args), error = identity)
      expect_s3_class(condition, "RoBMA_prior_error")
      expect_match(conditionMessage(condition), "prior_scale", fixed = TRUE)
      expect_null(conditionCall(condition))
    }
  }
  for (name in c("prior_scale_null", "prior_heterogeneity_null")) {
    args <- base
    args[name] <- if (name == "prior_scale_null") list(list(intercept = NULL)) else list(NULL)
    expect_error(do.call(BMA, args), name, class = "RoBMA_prior_intercept_conflict", fixed = TRUE)
  }
})


test_that("complete formula intercept overrides reject every lost declaration", {

  dat <- data.frame(yi = c(0.1, 0.2, 0.3, 0.4), sei = rep(0.2, 4), x = c(-1, 0, 1, 2))
  normal <- BayesTools::prior("normal", list(0, 1))
  zero <- BayesTools::prior("point", list(0))
  base <- list(yi = quote(yi), sei = quote(sei), mods = ~ x, data = dat, measure = "SMD",
    prior_mods = list(intercept = normal, x = normal), prior_heterogeneity = zero,
    prior_heterogeneity_null = NULL, only_priors = TRUE, silent = TRUE)
  expect_silent(object <- do.call(BMA, base))
  expect_identical(object$priors$mods$intercept$parameters, normal$parameters)
  expect_identical(object$priors$mods$intercept$distribution, "normal")
  for (name in c("prior_effect", "prior_effect_null")) for (value in list(normal, NULL, FALSE)) {
    args <- base
    args[name] <- list(value)
    condition <- tryCatch(do.call(BMA, args), error = identity)
    expect_s3_class(condition, "RoBMA_prior_intercept_conflict")
    expect_s3_class(condition, "RoBMA_prior_error")
    expect_match(conditionMessage(condition), name, fixed = TRUE)
    expect_null(conditionCall(condition))
  }
  for (name in c("prior_mods", "prior_mods_null")) for (value in list(NULL, FALSE, normal)) {
    if (name == "prior_mods" && BayesTools::is.prior(value)) next
    args <- base
    args[[name]] <- if (name == "prior_mods") list(intercept = value, x = normal) else list(intercept = value)
    expect_error(do.call(BMA, args), "'intercept' entry", class = "RoBMA_prior_intercept_conflict", fixed = TRUE)
  }
  args <- base
  args$prior_mods_null <- list(intercept = BayesTools::prior("normal", list(1, 1)))
  condition <- tryCatch(do.call(BMA, args), error = identity)
  expect_identical(conditionMessage(condition), paste0(
    "The 'intercept' entry in 'prior_mods_null' is unavailable. Supply the complete intercept prior ",
    "in 'prior_mods', or use the global prior arguments without a formula-list intercept."
  ))
  expect_silent(brma(yi = yi, sei = sei, mods = ~ 0 + x, data = dat, measure = "GEN",
    prior_effect = normal, prior_mods = list(x = normal), prior_heterogeneity = zero, only_priors = TRUE, silent = TRUE))
})

skip_on_cran()
source(testthat::test_path("helper-contracts.R"))

# Helper function to get is_null logical vector from mixture prior
# BayesTools stores this as "components" attribute with values "null" and "alternative"
.get_is_null <- function(prior) {
  components <- attr(prior, "components")
  if (is.null(components)) return(NULL)
  return(components == "null")
}

expect_mixture_component_counts <- function(prior, n_null, n_alt) {

  expect_true(BayesTools::is.prior.mixture(prior))

  is_null <- .get_is_null(prior)
  expect_equal(sum(is_null), n_null)
  expect_equal(sum(!is_null), n_alt)
}

expect_bias_mixture_shape <- function(prior, n_null, n_wf, n_pet, n_peese) {

  expect_mixture_component_counts(prior, n_null = n_null, n_alt = n_wf + n_pet + n_peese)

  has_wf    <- sapply(prior, BayesTools::is.prior.weightfunction)
  has_pet   <- sapply(prior, BayesTools::is.prior.PET)
  has_peese <- sapply(prior, BayesTools::is.prior.PEESE)

  expect_equal(sum(has_wf), n_wf)
  expect_equal(sum(has_pet), n_pet)
  expect_equal(sum(has_peese), n_peese)
}

# Test data for prior specification tests
test_data <- data.frame(
  effect     = c(0.10, 0.25, 0.15, 0.30, 0.05),
  std_err    = sqrt(c(0.04, 0.06, 0.05, 0.08, 0.03)),
  n          = c(50L, 75L, 60L, 40L, 90L),
  mod_cont   = c(1.5, 2.3, 1.8, 3.1, 0.9),
  mod_factor = factor(c("A", "B", "A", "B", "A")),
  scale_var  = c(0.5, 1.0, 0.8, 1.2, 0.6),
  cluster    = c("g1", "g1", "g2", "g2", "g3"),
  stringsAsFactors = FALSE
)


# ============================================================================
# Tests for mixture prior creation for effect and heterogeneity
# ============================================================================

test_that("Default priors create effect and heterogeneity mixtures", {

  result <- RoBMA(
    yi = effect, sei = std_err, data = test_data,
    measure = "SMD", only_priors = TRUE
  )[["priors"]]

  expect_mixture_component_counts(result$outcome$mu, n_null = 1, n_alt = 1)
  expect_true(.get_is_null(result$outcome$mu)[1])
  expect_false(.get_is_null(result$outcome$mu)[2])
  expect_true(BayesTools::is.prior.point(result$outcome$mu[[1]]))
  expect_equal(mean(result$outcome$mu[[1]]), 0)

  expected_effect_sd <- sqrt(2) * RoBMA.get_option("default_UISD.effect")
  expect_equal(result$outcome$mu[[2]]$parameters$sd, expected_effect_sd)

  expect_mixture_component_counts(result$outcome$tau, n_null = 1, n_alt = 1)
  expect_true(.get_is_null(result$outcome$tau)[1])
  expect_false(.get_is_null(result$outcome$tau)[2])
  expect_true(BayesTools::is.prior.point(result$outcome$tau[[1]]))
  expect_equal(mean(result$outcome$tau[[1]]), 0)
  expect_equal(result$outcome$tau[[2]]$truncation$lower, 0)

  expected_het_sd <- sqrt(2) * RoBMA.get_option("default_UISD.heterogeneity")
  expect_equal(result$outcome$tau[[2]]$parameters$sd, expected_het_sd)
})


test_that("Mixture priors scale with different measures", {

  measures_uisd <- list(SMD = sqrt(2), ZCOR = 1, OR = 2, RR = 2, HR = 2)

  for (measure in names(measures_uisd)) {
    result <- RoBMA(
      yi = effect, sei = std_err, data = test_data,
      measure = measure, only_priors = TRUE
    )[["priors"]]

    expected_effect_sd <- measures_uisd[[measure]] * RoBMA.get_option("default_UISD.effect")
    expected_het_sd    <- measures_uisd[[measure]] * RoBMA.get_option("default_UISD.heterogeneity")

    # Check alternative component (second in mixture)
    expect_equal(result$outcome$mu[[2]]$parameters$sd, expected_effect_sd)
    expect_equal(result$outcome$tau[[2]]$parameters$sd, expected_het_sd)
  }
})


test_that("rescale_priors applies to alternative components in mixture", {

  result_base <- RoBMA(
    yi = effect, sei = std_err, data = test_data,
    measure = "SMD", only_priors = TRUE
  )[["priors"]]

  for (scale_factor in c(0.5, 2)) {
    result_rescaled <- RoBMA(
      yi = effect, sei = std_err, data = test_data,
      measure = "SMD", rescale_priors = scale_factor, only_priors = TRUE
    )[["priors"]]

    # Alternative component (index 2) should be rescaled
    expect_equal(
      result_rescaled$outcome$mu[[2]]$parameters$sd,
      result_base$outcome$mu[[2]]$parameters$sd * scale_factor
    )
    expect_equal(
      result_rescaled$outcome$tau[[2]]$parameters$sd,
      result_base$outcome$tau[[2]]$parameters$sd * scale_factor
    )
  }
})


# ============================================================================
# Tests for custom null/alternative prior lists
# ============================================================================

test_that("Custom prior_effect replaces alternative component", {

  custom_effect <- BayesTools::prior("normal", parameters = list(mean = 0, sd = 0.5))

  result <- RoBMA(
    yi = effect, sei = std_err, data = test_data,
    prior_effect = custom_effect, measure = "SMD", only_priors = TRUE
  )[["priors"]]

  expect_true(BayesTools::is.prior.mixture(result$outcome$mu))
  expect_equal(result$outcome$mu[[2]]$parameters$sd, 0.5)
})


test_that("Custom prior_effect_null replaces null component", {

  custom_null <- BayesTools::prior("spike", parameters = list(location = 0.1))

  result <- RoBMA(
    yi = effect, sei = std_err, data = test_data,
    prior_effect_null = custom_null, measure = "SMD", only_priors = TRUE
  )[["priors"]]

  expect_true(BayesTools::is.prior.mixture(result$outcome$mu))
  expect_true(BayesTools::is.prior.point(result$outcome$mu[[1]]))
  expect_equal(mean(result$outcome$mu[[1]]), 0.1)
})


test_that("List of priors creates mixture with multiple components", {

  alt_priors <- list(
    BayesTools::prior("normal", parameters = list(mean = 0, sd = 0.5)),
    BayesTools::prior("normal", parameters = list(mean = 0, sd = 1.0))
  )

  result <- RoBMA(
    yi = effect, sei = std_err, data = test_data,
    prior_effect = alt_priors, measure = "SMD", only_priors = TRUE
  )[["priors"]]

  expect_true(BayesTools::is.prior.mixture(result$outcome$mu))
  expect_equal(length(result$outcome$mu), 3)  # 1 null + 2 alternatives

  # Check is_null attribute
  is_null <- .get_is_null(result$outcome$mu)
  expect_equal(sum(is_null), 1)   # 1 null
  expect_equal(sum(!is_null), 2)  # 2 alternatives
})


test_that("NULL/FALSE omit effect mixture components", {

  result_null <- RoBMA(
    yi = effect, sei = std_err, data = test_data,
    prior_effect_null = NULL, measure = "SMD", only_priors = TRUE
  )[["priors"]]

  result_alt <- RoBMA(
    yi = effect, sei = std_err, data = test_data,
    prior_effect = NULL, measure = "SMD", only_priors = TRUE
  )[["priors"]]

  result_false <- RoBMA(
    yi = effect, sei = std_err, data = test_data,
    prior_effect_null = FALSE, measure = "SMD", only_priors = TRUE
  )[["priors"]]

  expect_mixture_component_counts(result_null$outcome$mu, n_null = 0, n_alt = 1)
  expect_mixture_component_counts(result_alt$outcome$mu, n_null = 1, n_alt = 0)
  expect_equal(length(result_null$outcome$mu), length(result_false$outcome$mu))
  expect_equal(.get_is_null(result_null$outcome$mu), .get_is_null(result_false$outcome$mu))
})


# ============================================================================
# Tests for publication bias model types
# ============================================================================

test_that("model_type presets create expected bias mixtures", {

  preset_cases <- list(
    list(model_type = "2w",   n_null = 1, n_wf = 2, n_pet = 0, n_peese = 0),
    list(model_type = "6w",   n_null = 1, n_wf = 6, n_pet = 0, n_peese = 0),
    list(model_type = "PP",   n_null = 1, n_wf = 0, n_pet = 1, n_peese = 1),
    list(model_type = "PSMA", n_null = 1, n_wf = 6, n_pet = 1, n_peese = 1)
  )

  for (case in preset_cases) {
    result <- RoBMA(
      yi          = effect,
      sei         = std_err,
      data        = test_data,
      measure     = "SMD",
      model_type  = case$model_type,
      only_priors = TRUE
    )[["priors"]]

    expect_bias_mixture_shape(
      result$outcome$bias,
      n_null  = case$n_null,
      n_wf    = case$n_wf,
      n_pet   = case$n_pet,
      n_peese = case$n_peese
    )
  }
})


test_that("Custom prior_bias and prior_bias_null override model_type", {

  custom_bias <- BayesTools::prior_weightfunction(
    side    = "two-sided",
    steps   = c(0.05),
    weights = BayesTools::wf_cumulative(c(1, 1))
  )

  result <- RoBMA(
    yi = effect, sei = std_err, data = test_data,
    prior_bias = custom_bias, measure = "SMD", only_priors = TRUE
  )[["priors"]]

  expect_true(BayesTools::is.prior.mixture(result$outcome$bias))

  # Should have the custom weight function as alternative
  has_wf <- sapply(result$outcome$bias, function(p) BayesTools::is.prior.weightfunction(p))
  expect_equal(sum(has_wf), 1)
})


test_that("prior_bias_null = NULL omits null bias hypothesis", {

  custom_bias <- BayesTools::prior_weightfunction(
    side    = "two-sided",
    steps   = c(0.05),
    weights = BayesTools::wf_cumulative(c(1, 1))
  )

  result <- RoBMA(
    yi = effect, sei = std_err, data = test_data,
    prior_bias = custom_bias, prior_bias_null = NULL,
    measure = "SMD", only_priors = TRUE
  )[["priors"]]

  is_null <- .get_is_null(result$outcome$bias)
  expect_equal(sum(is_null), 0)  # no null component
})


test_that("NULL/FALSE omit bias mixture components", {

  result_alt_null <- RoBMA(
    yi          = effect,
    sei         = std_err,
    data        = test_data,
    prior_bias  = NULL,
    measure     = "SMD",
    only_priors = TRUE
  )[["priors"]]

  result_alt_false <- RoBMA(
    yi          = effect,
    sei         = std_err,
    data        = test_data,
    prior_bias  = FALSE,
    measure     = "SMD",
    only_priors = TRUE
  )[["priors"]]

  result_null_null <- RoBMA(
    yi              = effect,
    sei             = std_err,
    data            = test_data,
    measure         = "SMD",
    model_type      = "PP",
    prior_bias_null = NULL,
    only_priors     = TRUE
  )[["priors"]]

  result_null_false <- RoBMA(
    yi              = effect,
    sei             = std_err,
    data            = test_data,
    measure         = "SMD",
    model_type      = "PP",
    prior_bias_null = FALSE,
    only_priors     = TRUE
  )[["priors"]]

  expect_true(BayesTools::is.prior.none(result_alt_null$outcome$bias))
  expect_true(BayesTools::is.prior.none(result_alt_false$outcome$bias))

  expect_bias_mixture_shape(result_null_null$outcome$bias, n_null = 0, n_wf = 0, n_pet = 1, n_peese = 1)
  expect_equal(length(result_null_null$outcome$bias), length(result_null_false$outcome$bias))
  expect_equal(.get_is_null(result_null_null$outcome$bias), .get_is_null(result_null_false$outcome$bias))
})


test_that("Bias presets only require UISD when PEESE is present", {

  custom_effect <- BayesTools::prior("normal", parameters = list(mean = 0, sd = 0.5))
  custom_het    <- BayesTools::prior("normal", parameters = list(mean = 0, sd = 0.3), truncation = list(0, Inf))

  expect_no_error(
    RoBMA(
      yi = effect, sei = std_err, data = test_data,
      measure = "GEN", model_type = "6w",
      prior_effect = custom_effect, prior_heterogeneity = custom_het,
      only_priors = TRUE
    )
  )
})


test_that("Partial bias customization respects model_type alternatives", {

  result <- RoBMA(
    yi = effect, sei = std_err, data = test_data,
    measure = "SMD", model_type = "PP",
    prior_bias_null = NULL, only_priors = TRUE
  )[["priors"]]

  has_wf    <- sapply(result$outcome$bias, BayesTools::is.prior.weightfunction)
  has_pet   <- sapply(result$outcome$bias, BayesTools::is.prior.PET)
  has_peese <- sapply(result$outcome$bias, BayesTools::is.prior.PEESE)

  expect_equal(sum(has_wf), 0)
  expect_equal(sum(has_pet), 1)
  expect_equal(sum(has_peese), 1)
})


test_that("Empty top-level mixtures are rejected", {

  expect_error_cases(list(
    list(
      label  = "empty effect mixture",
      expr   = quote(RoBMA(
        yi = effect, sei = std_err, data = test_data,
        measure = "SMD",
        prior_effect = NULL, prior_effect_null = NULL,
        only_priors = TRUE
      )),
      regexp = "effect"
    ),
    list(
      label  = "empty bias mixture",
      expr   = quote(RoBMA(
        yi = effect, sei = std_err, data = test_data,
        measure = "SMD",
        prior_bias = NULL, prior_bias_null = NULL,
        only_priors = TRUE
      )),
      regexp = "bias"
    )
  ))
})


# ============================================================================
# Tests for heterogeneity allocation mixture (multilevel models)
# ============================================================================

test_that("Heterogeneity allocation creates mixture with cluster", {

  result <- RoBMA(
    yi = effect, sei = std_err, cluster = cluster, data = test_data,
    measure = "SMD", only_priors = TRUE
  )[["priors"]]

  expect_true("rho" %in% names(result$outcome))
  expect_true(BayesTools::is.prior.mixture(result$outcome$rho))

  # Default: no null hypothesis for rho (only alternative Beta(1,1))
  is_null <- .get_is_null(result$outcome$rho)
  expect_equal(sum(is_null), 0)

  # Check alternative is Beta(1,1)
  expect_equal(result$outcome$rho[[1]]$distribution, "beta")
  expect_equal(result$outcome$rho[[1]]$parameters$alpha, 1)
  expect_equal(result$outcome$rho[[1]]$parameters$beta, 1)
})


test_that("Custom prior_heterogeneity_allocation is accepted", {

  custom_prior <- BayesTools::prior("beta", parameters = list(alpha = 2, beta = 2))

  result <- RoBMA(
    yi = effect, sei = std_err, cluster = cluster, data = test_data,
    prior_heterogeneity_allocation = custom_prior,
    measure = "SMD", only_priors = TRUE
  )[["priors"]]

  expect_equal(result$outcome$rho[[1]]$parameters$alpha, 2)
  expect_equal(result$outcome$rho[[1]]$parameters$beta, 2)
})


test_that("prior_heterogeneity_allocation_null adds null hypothesis", {

  null_prior <- BayesTools::prior("spike", parameters = list(location = 0.5))

  result <- RoBMA(
    yi = effect, sei = std_err, cluster = cluster, data = test_data,
    prior_heterogeneity_allocation_null = null_prior,
    measure = "SMD", only_priors = TRUE
  )[["priors"]]

  is_null <- .get_is_null(result$outcome$rho)
  expect_equal(sum(is_null), 1)  # now has null component
  expect_true(BayesTools::is.prior.point(result$outcome$rho[[1]]))
})


# ============================================================================
# Tests for moderator and scale priors with mixtures
# ============================================================================

test_that("Moderator priors create mixture with intercept from effect prior", {

  result <- RoBMA(
    yi = effect, sei = std_err, mods = ~ mod_cont,
    data = test_data, measure = "SMD", only_priors = TRUE
  )[["priors"]]

  expect_true(!is.null(result$mods))
  expect_true("intercept" %in% names(result$mods))
  expect_null(result$outcome$mu)  # mu forwarded to intercept

  # Intercept should be a mixture prior
  expect_true(BayesTools::is.prior.mixture(result$mods$intercept))
})


test_that("No-intercept RoBMA moderator formulas use fixed-zero intercept", {

  result <- RoBMA(
    yi = effect, sei = std_err, mods = ~ 0 + mod_cont,
    data = test_data, measure = "SMD", only_priors = TRUE
  )[["priors"]]

  expect_null(result$outcome$mu)
  expect_true(BayesTools::is.prior.point(result$mods$intercept))
  expect_equal(mean(result$mods$intercept), 0)
  expect_true(BayesTools::is.prior.mixture(result$mods$mod_cont))
})


test_that("Moderator term priors include null and alternative", {

  result <- RoBMA(
    yi = effect, sei = std_err, mods = ~ mod_cont,
    data = test_data, measure = "SMD", only_priors = TRUE
  )[["priors"]]

  # mod_cont should have a mixture prior
  expect_true(BayesTools::is.prior.mixture(result$mods$mod_cont))

  is_null <- .get_is_null(result$mods$mod_cont)
  expect_true(any(is_null))   # has null component
  expect_true(any(!is_null))  # has alternative component
})


test_that("Custom prior_mods replaces alternative for terms", {

  custom_mod <- list(mod_cont = BayesTools::prior("normal", parameters = list(mean = 0, sd = 0.3)))

  result <- RoBMA(
    yi = effect, sei = std_err, mods = ~ mod_cont,
    prior_mods = custom_mod, data = test_data, measure = "SMD", only_priors = TRUE
  )[["priors"]]

  # Alternative component should have custom prior
  is_null <- .get_is_null(result$mods$mod_cont)
  alt_idx <- which(!is_null)[1]
  expect_equal(result$mods$mod_cont[[alt_idx]]$parameters$sd, 0.3)
})


test_that("Custom prior_mods_null replaces null for terms", {

  custom_null <- list(mod_cont = BayesTools::prior("spike", parameters = list(location = 0.1)))

  result <- RoBMA(
    yi = effect, sei = std_err, mods = ~ mod_cont,
    prior_mods_null = custom_null, data = test_data, measure = "SMD", only_priors = TRUE
  )[["priors"]]

  # Null component should have custom prior
  is_null <- .get_is_null(result$mods$mod_cont)
  null_idx <- which(is_null)[1]
  expect_true(BayesTools::is.prior.point(result$mods$mod_cont[[null_idx]]))
  expect_equal(mean(result$mods$mod_cont[[null_idx]]), 0.1)
})

test_that("User intercept entries in moderator prior lists are honored", {

  custom_intercept <- BayesTools::prior("normal", parameters = list(mean = 0.4, sd = 0.2))

  result <- RoBMA(
    yi = effect, sei = std_err, mods = ~ mod_cont,
    prior_mods = list(intercept = custom_intercept),
    data = test_data, measure = "SMD", only_priors = TRUE,
    silent = TRUE
  )[["priors"]]

  expect_equal(result$mods$intercept$parameters$mean, 0.4)
  expect_equal(result$mods$intercept$parameters$sd, 0.2)
})


# ============================================================================
# Tests for informed priors with mixtures
# ============================================================================

test_that("Informed priors are accepted with mixture structure", {

  result <- RoBMA(
    yi = effect, sei = std_err, data = test_data,
    measure = "OR", prior_informed_field = "medicine", only_priors = TRUE
  )[["priors"]]

  # Check mixture structure preserved
  expect_true(BayesTools::is.prior.mixture(result$outcome$mu))
  expect_true(BayesTools::is.prior.mixture(result$outcome$tau))

  # Alternative component should be informed prior - compare key properties
  expected_mu  <- BayesTools::prior_informed(name = "cochrane", parameter = "effect", type = "logOR")
  expected_tau <- BayesTools::prior_informed(name = "cochrane", parameter = "heterogeneity", type = "logOR")

  expect_equal(result$outcome$mu[[2]]$distribution, expected_mu$distribution)
  expect_equal(result$outcome$mu[[2]]$parameters, expected_mu$parameters)
  expect_equal(result$outcome$tau[[2]]$distribution, expected_tau$distribution)
  expect_equal(result$outcome$tau[[2]]$parameters, expected_tau$parameters)
})


test_that("Informed priors with rescaling apply to alternative", {

  result_base <- RoBMA(
    yi = effect, sei = std_err, data = test_data,
    measure = "SMD", prior_informed_field = "medicine", only_priors = TRUE
  )[["priors"]]

  result_rescaled <- RoBMA(
    yi = effect, sei = std_err, data = test_data,
    measure = "SMD", prior_informed_field = "medicine",
    rescale_priors = 2, only_priors = TRUE
  )[["priors"]]

  scale_param <- if ("sd" %in% names(result_base$outcome$mu[[2]]$parameters)) "sd" else "scale"
  expect_equal(
    result_rescaled$outcome$mu[[2]]$parameters[[scale_param]],
    result_base$outcome$mu[[2]]$parameters[[scale_param]] * 2
  )
})


test_that("Informed alternative of an interaction of a mean-difference factor is the multivariate t", {

  # a three-level mean-difference g crossed with a two-level treatment f, as in
  # brma: the univariate informed t on 'f:g' is refused by BayesTools, so the
  # alternative is the mt analog and the null the spike of the same contrast
  dat <- expand.grid(f = c("a", "b"), g = c("x", "y", "z"), rep = 1:2)
  dat[["yi"]]  <- seq(0.05, 0.4, length.out = nrow(dat))
  dat[["sei"]] <- rep(c(0.12, 0.2, 0.15), length.out = nrow(dat))

  priors <- RoBMA(
    yi = yi, sei = sei, mods = ~ f * g, data = dat, measure = "SMD",
    prior_informed_field = "medicine",
    prior_mods = list(g = BayesTools::prior_factor("mnormal", list(0, 1), contrast = "meandif")),
    set_contrast_factor_predictors = "treatment", only_priors = TRUE, silent = TRUE
  )[["priors"]][["mods"]]

  interaction <- priors[["f:g"]]
  expect_true(BayesTools::is.prior.mixture(interaction))
  expect_identical(attr(interaction, "components"), c("null", "alternative"))
  expect_true(BayesTools::is.prior.meandif(interaction[[1]]))
  expect_true(BayesTools::is.prior.point(interaction[[1]]))
  expect_identical(interaction[[2]][["distribution"]], "mt")
  expect_true(BayesTools::is.prior.meandif(interaction[[2]]))
  informed_parameters <- c("location", "scale", "df")
  expect_equal(
    interaction[[2]][["parameters"]][informed_parameters],
    priors[["f"]][[2]][["parameters"]][informed_parameters]
  )
  expect_identical(priors[["f"]][[2]][["distribution"]], "t")
  expect_true(BayesTools::is.prior.treatment(priors[["f"]][[2]]))
})


# ============================================================================
# Tests for error conditions
# ============================================================================

test_that("Invalid model_type is rejected", {

  expect_error(
    RoBMA(
      yi = effect, sei = std_err, data = test_data, measure = "SMD",
      model_type = "invalid", only_priors = TRUE
    ),
    regexp = "model_type"
  )
})


test_that("Conflicting prior specifications are rejected", {

  expect_error(
    RoBMA(
      yi = effect, sei = std_err, data = test_data, measure = "SMD",
      prior_informed_subfield = "neonatal", only_priors = TRUE
    ),
    regexp = "prior_informed_subfield.*prior_informed_field"
  )

  # Both UISD and informed priors
  expect_error(
    RoBMA(
      yi = effect, sei = std_err, data = test_data, measure = "SMD",
      prior_unit_information_sd = 1.5, prior_informed_field = "medicine", only_priors = TRUE
    ),
    regexp = "prior_unit_information_sd|prior_informed_field|mutually exclusive"
  )
})


test_that("Invalid prior types are rejected", {

  # Non-prior object
  expect_error(
    RoBMA(
      yi = effect, sei = std_err, data = test_data, measure = "SMD",
      prior_effect = "not a prior", only_priors = TRUE
    ),
    regexp = "prior_effect"
  )
})


test_that("Missing measure is rejected before GEN UISD setup", {

  expect_error(
    RoBMA(yi = effect, sei = std_err, data = test_data, only_priors = TRUE),
    regexp = "requires explicit 'measure'"
  )
})


test_that("GEN measure requires ni or prior_unit_information_sd for RoBMA", {

  expect_error(
    RoBMA(yi = effect, sei = std_err, data = test_data, measure = "GEN", only_priors = TRUE),
    regexp = "Sample size 'ni' or unit information sd 'prior_unit_information_sd' must be specified to set-up prior distributions without known UISD.",
    fixed = TRUE
  )

  # Should work with ni
  expect_no_error(
    RoBMA(yi = effect, sei = std_err, ni = n, data = test_data, measure = "GEN", only_priors = TRUE)
  )

  # Should work with prior_unit_information_sd
  expect_no_error(
    RoBMA(yi = effect, sei = std_err, data = test_data, measure = "GEN", prior_unit_information_sd = 1.5, only_priors = TRUE)
  )
})

test_that("GEN RoBMA accepts fully specified named formula priors without UISD", {

  explicit_effect <- BayesTools::prior(
    distribution = "normal",
    parameters   = list(mean = 0, sd = 10)
  )
  explicit_heterogeneity <- BayesTools::prior(
    distribution = "normal",
    parameters   = list(mean = 0, sd = 1),
    truncation   = list(0, Inf)
  )
  explicit_mods <- list(
    mod_cont   = BayesTools::prior("normal", parameters = list(mean = 0, sd = 2)),
    mod_factor = BayesTools::prior_factor(
      distribution = "normal",
      parameters   = list(mean = 0, sd = 3),
      contrast     = "treatment"
    )
  )
  explicit_scale <- list(
    scale_var = BayesTools::prior("normal", parameters = list(mean = 0, sd = 4))
  )

  result <- suppressWarnings(RoBMA(
    yi = effect, sei = std_err,
    mods = ~ mod_cont + mod_factor, scale = ~ scale_var,
    data = test_data, measure = "GEN", model_type = "6w",
    prior_effect        = explicit_effect,
    prior_heterogeneity = explicit_heterogeneity,
    prior_mods          = explicit_mods,
    prior_scale         = explicit_scale,
    only_priors         = TRUE,
    silent              = TRUE
  )[["priors"]])

  is_null_cont <- .get_is_null(result[["mods"]][["mod_cont"]])
  alt_cont     <- which(!is_null_cont)[1]
  is_null_fact <- .get_is_null(result[["mods"]][["mod_factor"]])
  alt_fact     <- which(!is_null_fact)[1]
  is_null_scale <- .get_is_null(result[["scale"]][["scale_var"]])
  alt_scale     <- which(!is_null_scale)[1]

  expect_equal(result[["mods"]][["mod_cont"]][[alt_cont]][["parameters"]][["sd"]], 2)
  expect_equal(result[["mods"]][["mod_factor"]][[alt_fact]][["parameters"]][["sd"]], 3)
  expect_equal(result[["scale"]][["scale_var"]][[alt_scale]][["parameters"]][["sd"]], 4)

  matching <- suppressWarnings(RoBMA(
    yi = effect, sei = std_err,
    mods = ~ mod_cont + mod_factor, scale = ~ scale_var,
    data = test_data, measure = "GEN", model_type = "6w",
    prior_effect        = explicit_effect,
    prior_heterogeneity = explicit_heterogeneity,
    prior_mods          = explicit_mods,
    prior_mods_null     = list(mod_factor = BayesTools::prior_factor(
      "point", list(0), contrast = "treatment"
    )),
    prior_scale         = explicit_scale,
    only_priors         = TRUE,
    silent              = TRUE
  )[["priors"]])
  expect_identical(result, matching)
  factor_prior <- result[["mods"]][["mod_factor"]]
  expect_identical(.get_is_null(factor_prior), c(TRUE, FALSE))
  expect_identical(attr(factor_prior, "prior_weights"), c(1, 1))
  expect_identical(attr(factor_prior, "K"), 1L)
  expect_identical(attr(factor_prior, "factor_design"), matrix(c(0, 1), 2L))
  for (component in factor_prior) {
    expect_true(BayesTools::is.prior.treatment(component))
    expect_identical(attr(component, "factor_design"), matrix(c(0, 1), 2L))
    expect_identical(component[["prior_weights"]], 1)
  }
  expect_true(BayesTools::is.prior.point(factor_prior[[1L]]))
  expect_equal(factor_prior[[1L]][["parameters"]][["location"]], 0)
})


# ============================================================================
# Tests for scale priors (simple priors, not mixtures for terms)
# ============================================================================

test_that("Scale priors create mixture with intercept from heterogeneity prior", {

  result <- suppressWarnings(RoBMA(
    yi = effect, sei = std_err, scale = ~ scale_var,
    data = test_data, measure = "SMD", only_priors = TRUE
  )[["priors"]])

  expect_true(!is.null(result$scale))
  expect_true("intercept" %in% names(result$scale))
  expect_null(result$outcome$tau)  # tau forwarded to intercept

  # Intercept should be a mixture prior
  expect_true(BayesTools::is.prior.mixture(result$scale$intercept))

  # Note: spike(0) null is removed for scale since log(0) is undefined
  # Check that remaining components are truncated (positive heterogeneity)
  for (i in seq_along(result$scale$intercept)) {
    if (!BayesTools::is.prior.point(result$scale$intercept[[i]])) {
      expect_equal(result$scale$intercept[[i]]$truncation$lower, 0)
    }
  }
})


test_that("Scale term priors are mixture priors (same as mods)", {

  # Scale terms use .assign_prior_list.terms_mixture() like mods
  # returning mixture priors for model-averaging

  result <- suppressWarnings(RoBMA(
    yi = effect, sei = std_err, scale = ~ scale_var,
    data = test_data, measure = "SMD", only_priors = TRUE
  )[["priors"]])

  # scale_var should be a mixture prior (like mods terms)
  expect_true(BayesTools::is.prior.mixture(result$scale$scale_var))
  # Check it has both null and alternative components
  is_null <- .get_is_null(result$scale$scale_var)
  expect_true(any(is_null))   # has null component(s)
  expect_true(any(!is_null))  # has alternative component(s)
})


test_that("Custom prior_scale replaces alternative for scale terms", {

  custom_scale <- list(scale_var = BayesTools::prior("normal", parameters = list(mean = 0, sd = 0.4)))

  result <- suppressWarnings( RoBMA(
    yi = effect, sei = std_err, scale = ~ scale_var,
    prior_scale = custom_scale, data = test_data, measure = "SMD", only_priors = TRUE
  )[["priors"]])

  # Result should be a mixture
  expect_true(BayesTools::is.prior.mixture(result$scale$scale_var))
  # Custom prior should be in the alternative component
  is_null <- .get_is_null(result$scale$scale_var)
  alt_indices <- which(!is_null)
  expect_equal(result$scale$scale_var[[alt_indices[1]]]$parameters$sd, 0.4)
})

test_that("User intercept entries in scale prior lists are honored", {

  custom_intercept <- BayesTools::prior("normal", parameters = list(mean = 0.4, sd = 0.2))

  result <- suppressWarnings(RoBMA(
    yi = effect, sei = std_err, scale = ~ scale_var,
    prior_scale = list(intercept = custom_intercept),
    data = test_data, measure = "SMD", only_priors = TRUE,
    silent = TRUE
  )[["priors"]])

  expect_equal(result$scale$intercept$parameters$mean, 0.4)
  expect_equal(result$scale$intercept$parameters$sd, 0.2)
})


# ============================================================================
# Tests for custom heterogeneity prior lists
# ============================================================================

test_that("Custom prior_heterogeneity replaces alternative component", {

  custom_het <- BayesTools::prior("normal", parameters = list(mean = 0, sd = 0.3), truncation = list(0, Inf))

  result <- RoBMA(
    yi = effect, sei = std_err, data = test_data,
    prior_heterogeneity = custom_het, measure = "SMD", only_priors = TRUE
  )[["priors"]]

  expect_true(BayesTools::is.prior.mixture(result$outcome$tau))
  expect_equal(result$outcome$tau[[2]]$parameters$sd, 0.3)
})


test_that("Custom prior_heterogeneity_null replaces null component", {

  custom_null <- BayesTools::prior("spike", parameters = list(location = 0.1))

  result <- RoBMA(
    yi = effect, sei = std_err, data = test_data,
    prior_heterogeneity_null = custom_null, measure = "SMD", only_priors = TRUE
  )[["priors"]]

  expect_true(BayesTools::is.prior.mixture(result$outcome$tau))
  expect_true(BayesTools::is.prior.point(result$outcome$tau[[1]]))
  expect_equal(mean(result$outcome$tau[[1]]), 0.1)
})


test_that("List of heterogeneity priors creates mixture with multiple alternatives", {

  alt_priors <- list(
    BayesTools::prior("normal", parameters = list(mean = 0, sd = 0.2), truncation = list(0, Inf)),
    BayesTools::prior("normal", parameters = list(mean = 0, sd = 0.5), truncation = list(0, Inf))
  )

  result <- RoBMA(
    yi = effect, sei = std_err, data = test_data,
    prior_heterogeneity = alt_priors, measure = "SMD", only_priors = TRUE
  )[["priors"]]

  expect_true(BayesTools::is.prior.mixture(result$outcome$tau))
  expect_equal(length(result$outcome$tau), 3)  # 1 null + 2 alternatives

  is_null <- .get_is_null(result$outcome$tau)
  expect_equal(sum(is_null), 1)
  expect_equal(sum(!is_null), 2)
})


test_that("prior_heterogeneity = NULL creates null-only mixture", {

  result <- RoBMA(
    yi = effect, sei = std_err, data = test_data,
    prior_heterogeneity = NULL, measure = "SMD", only_priors = TRUE
  )[["priors"]]

  expect_true(BayesTools::is.prior.mixture(result$outcome$tau))
  expect_equal(length(result$outcome$tau), 1)

  is_null <- .get_is_null(result$outcome$tau)
  expect_equal(sum(is_null), 1)
})


# ============================================================================
# Tests for factor moderator priors
# ============================================================================

test_that("Factor moderator creates mixture prior", {

  result <- RoBMA(
    yi = effect, sei = std_err, mods = ~ mod_factor,
    data = test_data, measure = "SMD", only_priors = TRUE
  )[["priors"]]

  # Factor moderator is stored as mod_factor (not individual levels)
  expect_true("mod_factor" %in% names(result$mods))
  expect_true(BayesTools::is.prior.mixture(result$mods$mod_factor))

  is_null <- .get_is_null(result$mods$mod_factor)
  expect_true(any(is_null))
  expect_true(any(!is_null))
})


test_that("Multiple moderators each get mixture priors", {

  result <- RoBMA(
    yi = effect, sei = std_err, mods = ~ mod_cont + mod_factor,
    data = test_data, measure = "SMD", only_priors = TRUE
  )[["priors"]]

  # Both moderators should have mixture priors
  expect_true(BayesTools::is.prior.mixture(result$mods$mod_cont))
  expect_true(BayesTools::is.prior.mixture(result$mods$mod_factor))
})


# ============================================================================
# Tests for mixed moderator specifications (some with null, some without)
# ============================================================================

test_that("Different moderators can have different null specifications", {

  # mod_cont: omit null (alternative only)
  # mod_factor: keep default (null + alternative)
  result <- RoBMA(
    yi = effect, sei = std_err, mods = ~ mod_cont + mod_factor,
    prior_mods_null = list(mod_cont = NULL),  # omit null for mod_cont only
    data = test_data, measure = "SMD", only_priors = TRUE
  )[["priors"]]

  # mod_cont should have no null component
  is_null_cont <- .get_is_null(result$mods$mod_cont)
  expect_equal(sum(is_null_cont), 0)

  # mod_factor should still have null component
  is_null_factor <- .get_is_null(result$mods$mod_factor)
  expect_equal(sum(is_null_factor), 1)
})

test_that("Unknown NULL/FALSE moderator omission names warn", {

  expect_warning(
    RoBMA(
      yi = effect, sei = std_err,
      mods = ~ mod_cont + mod_factor,
      prior_mods_null = list(mod_typo = NULL),
      data = test_data, measure = "SMD", only_priors = TRUE,
      silent = TRUE
    ),
    "Unknown term\\(s\\) in 'prior_mods_null'.*'mod_typo'"
  )

  expect_warning(
    RoBMA(
      yi = effect, sei = std_err,
      mods = ~ mod_cont * scale_var,
      prior_mods_null = list("scale_var:mod_cont" = NULL),
      data = test_data, measure = "SMD", only_priors = TRUE,
      silent = TRUE
    ),
    "Unknown term\\(s\\) in 'prior_mods_null'.*'scale_var:mod_cont'"
  )

  expect_warning(
    RoBMA(
      yi = effect, sei = std_err,
      mods = ~ mod_cont + mod_factor,
      prior_mods = list(mod_typo = FALSE),
      data = test_data, measure = "SMD", only_priors = TRUE,
      silent = TRUE
    ),
    "Unknown term\\(s\\) in 'prior_mods'.*'mod_typo'"
  )
})


test_that("Different moderators can have different alternative specifications", {

  # Custom alternative for mod_cont, default for mod_factor
  custom_mod <- list(mod_cont = BayesTools::prior("normal", parameters = list(mean = 0, sd = 0.2)))

  result <- RoBMA(
    yi = effect, sei = std_err, mods = ~ mod_cont + mod_factor,
    prior_mods = custom_mod, data = test_data, measure = "SMD", only_priors = TRUE
  )[["priors"]]

  # mod_cont should have custom alternative
  is_null_cont <- .get_is_null(result$mods$mod_cont)
  alt_idx <- which(!is_null_cont)[1]
  expect_equal(result$mods$mod_cont[[alt_idx]]$parameters$sd, 0.2)

  # mod_factor should have default alternative
  is_null_factor <- .get_is_null(result$mods$mod_factor)
  expect_true(any(!is_null_factor))  # has alternative component
})


# ============================================================================
# Tests for list of bias priors
# ============================================================================

test_that("List of bias priors creates mixture with multiple alternatives", {

  bias_priors <- list(
    BayesTools::prior_weightfunction("two-sided", c(0.05), BayesTools::wf_cumulative(c(1, 1))),
    BayesTools::prior_PET("normal", parameters = list(mean = 0, sd = 1))
  )

  result <- RoBMA(
    yi = effect, sei = std_err, data = test_data,
    prior_bias = bias_priors, measure = "SMD", only_priors = TRUE
  )[["priors"]]

  expect_true(BayesTools::is.prior.mixture(result$outcome$bias))

  # Should have 1 null (prior_none) + 2 custom alternatives
  expect_equal(length(result$outcome$bias), 3)

  has_wf  <- sapply(result$outcome$bias, BayesTools::is.prior.weightfunction)
  has_pet <- sapply(result$outcome$bias, BayesTools::is.prior.PET)
  expect_equal(sum(has_wf), 1)
  expect_equal(sum(has_pet), 1)
})


# ============================================================================
# Tests for heterogeneity allocation list priors
# ============================================================================

test_that("List of heterogeneity allocation priors creates mixture", {

  rho_priors <- list(
    BayesTools::prior("beta", parameters = list(alpha = 1, beta = 1)),
    BayesTools::prior("beta", parameters = list(alpha = 2, beta = 2))
  )

  result <- RoBMA(
    yi = effect, sei = std_err, cluster = cluster, data = test_data,
    prior_heterogeneity_allocation = rho_priors,
    measure = "SMD", only_priors = TRUE
  )[["priors"]]

  expect_true(BayesTools::is.prior.mixture(result$outcome$rho))
  expect_equal(length(result$outcome$rho), 2)  # 2 alternatives (no null by default)

  # Both should be beta distributions with different parameters
  expect_equal(result$outcome$rho[[1]]$parameters$alpha, 1)
  expect_equal(result$outcome$rho[[2]]$parameters$alpha, 2)
})


test_that("Heterogeneity allocation with both null and alternative lists", {

  alt_priors  <- list(BayesTools::prior("beta", parameters = list(alpha = 2, beta = 2)))
  null_priors <- list(BayesTools::prior("spike", parameters = list(location = 0.5)))

  result <- RoBMA(
    yi = effect, sei = std_err, cluster = cluster, data = test_data,
    prior_heterogeneity_allocation = alt_priors,
    prior_heterogeneity_allocation_null = null_priors,
    measure = "SMD", only_priors = TRUE
  )[["priors"]]

  expect_true(BayesTools::is.prior.mixture(result$outcome$rho))
  expect_equal(length(result$outcome$rho), 2)  # 1 null + 1 alternative

  is_null <- .get_is_null(result$outcome$rho)
  expect_equal(sum(is_null), 1)
  expect_equal(sum(!is_null), 1)
})


# ============================================================================
# Tests for multiple null priors (list of nulls)
# ============================================================================

test_that("List of null priors creates mixture with multiple null components", {

  null_priors <- list(
    BayesTools::prior("spike", parameters = list(location = 0)),
    BayesTools::prior("spike", parameters = list(location = 0.1))
  )

  result <- RoBMA(
    yi = effect, sei = std_err, data = test_data,
    prior_effect_null = null_priors, measure = "SMD", only_priors = TRUE
  )[["priors"]]

  expect_true(BayesTools::is.prior.mixture(result$outcome$mu))
  expect_equal(length(result$outcome$mu), 3)  # 2 nulls + 1 default alternative

  is_null <- .get_is_null(result$outcome$mu)
  expect_equal(sum(is_null), 2)
  expect_equal(sum(!is_null), 1)
})


# ============================================================================
# Tests for interaction between effect/heterogeneity and mods/scale
# ============================================================================

test_that("Effect prior mixture is forwarded to mods intercept", {

  custom_effect <- BayesTools::prior("normal", parameters = list(mean = 0, sd = 0.8))
  custom_null   <- BayesTools::prior("spike", parameters = list(location = 0.1))

  result <- suppressWarnings(RoBMA(
    yi = effect, sei = std_err, mods = ~ mod_cont,
    prior_effect = custom_effect, prior_effect_null = custom_null,
    data = test_data, measure = "SMD", only_priors = TRUE
  )[["priors"]])

  # Intercept should have the custom priors
  expect_true(BayesTools::is.prior.mixture(result$mods$intercept))

  is_null  <- .get_is_null(result$mods$intercept)
  null_idx <- which(is_null)[1]
  alt_idx  <- which(!is_null)[1]

  expect_equal(mean(result$mods$intercept[[null_idx]]), 0.1)
  expect_equal(result$mods$intercept[[alt_idx]]$parameters$sd, 0.8)
})


test_that("Both mods and scale use mixture priors together", {

  result <- suppressWarnings(RoBMA(
    yi = effect, sei = std_err, mods = ~ mod_cont, scale = ~ scale_var,
    data = test_data, measure = "SMD", only_priors = TRUE
  )[["priors"]])

  expect_true(!is.null(result$mods))
  expect_true(!is.null(result$scale))
  expect_true("intercept" %in% names(result$mods))
  expect_true("intercept" %in% names(result$scale))
  expect_null(result$outcome$mu)
  expect_null(result$outcome$tau)

  # mods intercept should be mixture
  expect_true(BayesTools::is.prior.mixture(result$mods$intercept))
})


test_that("unspecified factor nulls follow ordinary alternative contrasts", {

  # Cells run: every contrast runs the default input ("missing") and the global
  # alternative; the treatment contrast also runs the other three null inputs.
  # The four inputs differ only in how the null list reaches the completion of
  # unspecified nulls in .assign_prior_list.terms_mixture(), which then reads
  # the contrast of the retained alternative whatever the input. Treatment is
  # the representative because its alternative differs from the default
  # contrast of 'set_contrast_factor_predictors' (meandif), so it shows that
  # the null follows the alternative; the other contrasts differ in the
  # alternative's distribution (normal or mnormal), which the default and global
  # cells of each contrast build and rescale.
  for (contrast in c("treatment", "independent", "meandif", "orthonormal")) {
    inputs <- if (contrast == "treatment") c("missing", "NULL", "empty", "partial") else "missing"
    distribution <- if (contrast %in% c("meandif", "orthonormal")) "mnormal" else "normal"
    alternative <- BayesTools::prior_factor(
      distribution, list(0, 3), contrast = contrast, prior_weights = 3
    )
    zero <- BayesTools::prior_factor("point", list(0), contrast = contrast)
    base <- list(yi = quote(effect), sei = quote(std_err), data = test_data,
      mods = ~ mod_cont + mod_factor, measure = "SMD", only_priors = TRUE, silent = TRUE,
      prior_mods = list(mod_factor = alternative),
      set_contrast_factor_predictors = if (contrast == "treatment") "meandif" else "treatment")
    for (input in inputs) {
      args <- base
      named_null <- list()
      if (input == "NULL") args["prior_mods_null"] <- list(NULL)
      if (input == "empty") args$prior_mods_null <- list()
      if (input == "partial") {
        named_null <- list(mod_cont = BayesTools::prior("point", list(0.125), prior_weights = 2))
        args$prior_mods_null <- named_null
      }
      object <- do.call(RoBMA, args)
      control <- args
      control$prior_mods_null <- c(named_null, list(mod_factor = zero))
      matching <- do.call(RoBMA, control)
      expect_identical(object[["priors"]], matching[["priors"]])
      expect_identical(object[["data"]], matching[["data"]])
      prior <- object[["priors"]][["mods"]][["mod_factor"]]
      K <- if (contrast == "independent") 2L else 1L
      expect_identical(attr(prior, "K"), K)
      expect_identical(dim(attr(prior, "factor_design")), c(2L, K))
      expect_identical(.get_is_null(prior), c(TRUE, FALSE))
      expect_identical(attr(prior, "prior_weights"), c(1, 3))
      expect_true(BayesTools::is.prior.point(prior[[1L]]))
      expect_equal(prior[[1L]][["parameters"]][["location"]], 0)
      expect_identical(prior[[1L]][["prior_weights"]], 1)
      expect_identical(prior[[2L]][["prior_weights"]], 3)
      expect_identical(prior[[2L]][["distribution"]], distribution)
      expect_equal(prior[[2L]][["parameters"]][["sd"]], 3)
      predicate <- switch(contrast,
        treatment = BayesTools::is.prior.treatment,
        independent = BayesTools::is.prior.independent,
        meandif = BayesTools::is.prior.meandif,
        orthonormal = BayesTools::is.prior.orthonormal)
      expect_true(all(vapply(prior, predicate, logical(1))))
      for (component in prior) {
        expect_identical(attr(component, "factor_design"), attr(prior, "factor_design"))
        expect_identical(attr(component, "factor_contrasts"), c(mod_factor = paste0("contr.", contrast)))
        expect_equal(attr(component, "levels"), 2)
      }
    }
    global <- base
    global$prior_mods <- alternative
    global$rescale_priors <- 2
    object <- do.call(RoBMA, global)
    global$prior_mods_null <- list(mod_factor = zero)
    matching <- do.call(RoBMA, global)
    expect_identical(object[["priors"]], matching[["priors"]])
    prior <- object[["priors"]][["mods"]][["mod_factor"]]
    expect_identical(attr(prior, "prior_weights"), c(1, 3))
    expect_equal(prior[[2L]][["parameters"]][["sd"]], 6)
    expect_equal(prior[[1L]][["parameters"]][["location"]], 0)
  }
})


test_that("explicit factor null declarations and omissions retain their semantics", {

  alternative <- BayesTools::prior_factor("normal", list(0, 3), contrast = "treatment", prior_weights = 3)
  base <- list(yi = quote(effect), sei = quote(std_err), data = test_data,
    mods = ~ mod_factor, measure = "SMD", only_priors = TRUE, silent = TRUE,
    prior_mods = list(mod_factor = alternative))
  matching <- BayesTools::prior_factor("point", list(0), contrast = "treatment", prior_weights = 4)
  for (global in c(TRUE, FALSE)) {
    args <- base
    args$prior_mods_null <- if (global) matching else list(mod_factor = matching)
    prior <- do.call(RoBMA, args)[["priors"]][["mods"]][["mod_factor"]]
    expect_identical(attr(prior, "prior_weights"), c(4, 3))
    expect_true(all(vapply(prior, BayesTools::is.prior.treatment, logical(1))))
    expect_equal(prior[[1L]][["parameters"]][["location"]], 0)
    for (null in list(
      BayesTools::prior_factor("point", list(0), contrast = "meandif"),
      BayesTools::prior("point", list(0))
    )) {
      args$prior_mods_null <- if (global) null else list(mod_factor = null)
      if (BayesTools::is.prior.factor(null)) {
        expect_error(do.call(RoBMA, args), paste0("The factor term 'mod_factor' uses the ",
          "'treatment' contrast in 'prior_mods' but the 'meandif' contrast in 'prior_mods_null'"),
          class = "RoBMA_prior_contrast_conflict", fixed = TRUE)
      } else {
        # A plain point prior at zero, for the term or for all terms, declares
        # no contrast: the null is the zero spike in the contrast of the
        # alternative (treatment), not of 'set_contrast_factor_predictors'.
        explicit <- args
        explicit$prior_mods_null <- list(mod_factor = BayesTools::prior_factor(
          "point", list(0), contrast = "treatment"
        ))
        prior <- do.call(RoBMA, args)[["priors"]][["mods"]][["mod_factor"]]
        expect_identical(prior, do.call(RoBMA, explicit)[["priors"]][["mods"]][["mod_factor"]])
        expect_identical(attr(prior, "prior_weights"), c(1, 3))
        expect_true(all(vapply(prior, BayesTools::is.prior.treatment, logical(1))))
        expect_true(BayesTools::is.prior.point(prior[[1L]]))
        expect_equal(prior[[1L]][["parameters"]][["location"]], 0)
      }
    }
  }
  args <- base
  args$prior_mods_null <- list(mod_factor = BayesTools::prior_factor(
    "point", list(0.2), contrast = "treatment", prior_weights = 5
  ))
  prior <- do.call(RoBMA, args)[["priors"]][["mods"]][["mod_factor"]]
  expect_equal(prior[[1L]][["parameters"]][["location"]], 0.2)
  expect_identical(attr(prior, "prior_weights"), c(5, 3))
  for (omit in list(NULL, FALSE)) {
    args <- base
    args$prior_mods_null <- list(mod_factor = omit)
    prior <- do.call(RoBMA, args)[["priors"]][["mods"]][["mod_factor"]]
    expect_identical(.get_is_null(prior), FALSE)
    expect_identical(attr(prior, "prior_weights"), 3)
    expect_true(BayesTools::is.prior.treatment(prior[[1L]]))

    # The discarded alternative is default meandif; the retained explicit null
    # is independent and must not be rewritten from that discarded prior.
    args$prior_mods <- list(mod_factor = omit)
    args$prior_mods_null <- list(mod_factor = BayesTools::prior_factor(
      "point", list(0), contrast = "independent", prior_weights = 4
    ))
    prior <- do.call(RoBMA, args)[["priors"]][["mods"]][["mod_factor"]]
    expect_identical(.get_is_null(prior), TRUE)
    expect_identical(attr(prior, "prior_weights"), 4)
    expect_true(BayesTools::is.prior.independent(prior[[1L]]))
    expect_identical(attr(prior, "K"), 2L)
    expect_identical(attr(prior, "factor_design"), diag(2))

    # With the alternative omitted, a plain zero has no contrast to follow;
    # given for all terms it equals the plain zero named for the term: the
    # term's only component, a point at zero with its weight, which BayesTools
    # records with treatment contrasts.
    zero <- BayesTools::prior("point", list(0), prior_weights = 2)
    args$prior_mods_null <- list(mod_factor = zero)
    named  <- do.call(RoBMA, args)[["priors"]][["mods"]][["mod_factor"]]
    args$prior_mods_null <- zero
    global <- do.call(RoBMA, args)[["priors"]][["mods"]][["mod_factor"]]
    expect_identical(global, named)
    expect_identical(.get_is_null(global), TRUE)
    expect_identical(attr(global, "prior_weights"), 2)
    expect_true(BayesTools::is.prior.point(global[[1L]]))
    expect_equal(global[[1L]][["parameters"]][["location"]], 0)
    expect_true(BayesTools::is.prior.treatment(global[[1L]]))
  }
  for (malformed in list(list(mod_factor = 3), list(mod_factor = list()))) {
    args <- base
    args$prior_mods_null <- malformed
    expect_error(do.call(RoBMA, args))
  }
})


test_that("a plain zero null of a factor term follows the contrast of its alternative", {

  # A plain point prior at zero declares no contrast. As the null of a factor
  # term, for the term or for all terms, it is the zero spike in the contrast
  # of the term's alternative, whatever that contrast, with its own weight.
  dat <- data.frame(
    yi  = c(-0.2, 0.1, 0.4, 0.5, 0.3, 0.0, 0.2, 0.6, -0.1),
    sei = rep(0.2, 9),
    g   = factor(rep(c("a", "b", "c"), 3)),
    x   = c(0.1, 0.5, -0.3, 1.2, 0.4, -0.8, 0.9, 0.0, -0.5),
    id  = factor(rep(c("s1", "s2", "s3"), each = 3))
  )
  zero  <- BayesTools::prior("point", list(0), prior_weights = 2)
  spike <- function(contrast) {
    BayesTools::prior_factor("spike", list(0), contrast = contrast, prior_weights = 2)
  }
  alternative <- function(contrast) {
    if (contrast %in% c("treatment", "independent")) {
      BayesTools::prior_factor("normal", list(0, 1), contrast = contrast)
    } else {
      BayesTools::prior_factor("mnormal", list(0, 1), contrast = contrast)
    }
  }
  has_contrast <- list(
    treatment   = BayesTools::is.prior.treatment,
    independent = BayesTools::is.prior.independent,
    meandif     = BayesTools::is.prior.meandif,
    orthonormal = BayesTools::is.prior.orthonormal
  )
  # term: the term whose null is the plain zero; contrast: of its alternative
  # (no 'alternative' entry: the default, mean-difference)
  rows <- list(
    list(formula = ~ g, term = "g", contrast = "treatment",
         alternative = list(g = alternative("treatment"))),
    list(formula = ~ g, term = "g", contrast = "independent",
         alternative = list(g = alternative("independent"))),
    list(formula = ~ g, term = "g", contrast = "meandif"),
    list(formula = ~ g, term = "g", contrast = "orthonormal",
         alternative = list(g = alternative("orthonormal"))),
    list(formula = ~ g + g:x, term = "g:x", contrast = "independent",
         alternative = list("g:x" = alternative("independent"))),
    list(formula = ~ g + g:x, term = "g:x", contrast = "treatment",
         alternative = list(g = alternative("treatment"), "g:x" = alternative("treatment"))),
    list(formula = ~ g + g:x, term = "g:x", contrast = "meandif"),
    list(formula = ~ g + g:x, term = "g", contrast = "meandif"),
    list(formula = ~ g, term = "g", contrast = "treatment", global = TRUE,
         alternative = list(g = alternative("treatment"))),
    list(formula = ~ g * x, term = "g:x", contrast = "independent", global = TRUE,
         alternative = list("g:x" = alternative("independent")))
  )
  settings <- list(
    BMA.norm = list(sei = dat[["sei"]], slot = "mods"),
    RoBMA    = list(sei = dat[["sei"]], slot = "mods"),
    BMA.mv   = list(V = diag(dat[["sei"]]^2), random = ~ 1 | id, slot = "mods"),
    BMA.norm = list(sei = dat[["sei"]], mods = ~ x, prior_heterogeneity_null = NULL, slot = "scale")
  )
  # Cells run: the first setting (BMA.norm, moderators) runs all ten rows. Every
  # row completes its null in .assign_prior_list.terms_mixture(), shared by all
  # settings; the settings differ in how a null reaches it, which depends on
  # whether the null is named for a term or given for all terms. The other
  # settings (RoBMA, BMA.mv, BMA.norm scale) therefore run one named-term row
  # and one global row each, taking different contrasts and formulas: rows 4
  # (orthonormal) and 9 (global, treatment), 6 (g:x, treatment) and 10 (global,
  # g:x, independent), 5 (g:x, independent) and 9.
  setting_rows <- list(seq_along(rows), c(4L, 9L), c(6L, 10L), c(5L, 9L))
  for (i in seq_along(settings)) {
    constructor <- names(settings)[[i]]
    setting     <- settings[[i]]
    slot        <- setting[["slot"]]
    setting[["slot"]] <- NULL
    common <- c(list(yi = dat[["yi"]], data = dat, measure = "GEN",
                     prior_unit_information_sd = 1, only_priors = TRUE, silent = TRUE), setting)
    for (row in rows[setting_rows[[i]]]) {
      info <- paste(constructor, slot, deparse(row[["formula"]]), row[["term"]],
                    row[["contrast"]], if (isTRUE(row[["global"]])) "global")
      args <- common
      args[[slot]] <- row[["formula"]]
      if (!is.null(row[["alternative"]])) {
        args[[paste0("prior_", slot)]] <- row[["alternative"]]
      }
      plain    <- args
      explicit <- args
      if (isTRUE(row[["global"]])) {
        terms <- attr(stats::terms(row[["formula"]]), "term.labels")
        plain[[paste0("prior_", slot, "_null")]] <- zero
        explicit[[paste0("prior_", slot, "_null")]] <- stats::setNames(lapply(terms, function(term) {
          if (term == "x") zero else spike(if (term == row[["term"]]) row[["contrast"]] else "meandif")
        }), terms)
      } else {
        plain[[paste0("prior_", slot, "_null")]] <- stats::setNames(list(zero), row[["term"]])
        explicit[[paste0("prior_", slot, "_null")]] <- stats::setNames(
          list(spike(row[["contrast"]])), row[["term"]])
      }
      plain    <- suppressMessages(do.call(constructor, plain))
      explicit <- suppressMessages(do.call(constructor, explicit))
      expect_identical(plain[["priors"]], explicit[["priors"]], info = info)
      prior <- plain[["priors"]][[slot]][[row[["term"]]]]
      expect_identical(.get_is_null(prior), c(TRUE, FALSE), info = info)
      expect_identical(attr(prior, "prior_weights"), c(2, 1), info = info)
      expect_true(BayesTools::is.prior.point(prior[[1L]]), info = info)
      expect_equal(prior[[1L]][["parameters"]][["location"]], 0, info = info)
      expect_true(all(vapply(prior, has_contrast[[row[["contrast"]]]], logical(1))), info = info)
    }
  }

  # A non-zero plain point prior on a factor term stays refused, by RoBMA with
  # the argument and the point forms it accepts, before BayesTools refuses it
  # with a remedy (prior_none()) that RoBMA does not accept on terms.
  point <- list(g = BayesTools::prior("point", list(0.2)))
  refusal <- function(argument) {
    paste0(
      "The factor term 'g' has a point prior at 0.2 in '", argument, "'. A point ",
      "prior on a factor term must be a point prior at zero, prior(\"point\", list(0)), ",
      "which fixes the term at zero in any contrast, or a prior_factor() point prior, ",
      "whose value is defined in its contrast: give 'g' in '", argument, "' the prior ",
      "prior_factor(\"point\", list(0.2), contrast = \"treatment\") when the other priors ",
      "of its factors use the treatment contrast, and otherwise prior_factor(\"point\", ",
      "list(0.2), contrast = \"independent\"). The null and alternative priors of a term ",
      "need the same contrast, and mean-difference and orthonormal priors are centered at zero."
    )
  }
  common <- list(yi = dat[["yi"]], sei = dat[["sei"]], data = dat, measure = "GEN",
                 prior_unit_information_sd = 1, only_priors = TRUE, silent = TRUE)
  calls <- list(
    prior_mods       = list("brma", list(mods = ~ g + x, prior_mods = point)),
    prior_mods       = list("BMA.norm", list(mods = ~ g + x, prior_mods = point)),
    prior_mods_null  = list("BMA.norm", list(mods = ~ g + x, prior_mods_null = point)),
    prior_mods_null  = list("RoBMA", list(mods = ~ g, prior_mods_null = point)),
    prior_scale      = list("brma", list(mods = ~ x, scale = ~ g, prior_scale = point)),
    prior_scale_null = list("BMA.norm", list(mods = ~ x, scale = ~ g, prior_scale_null = point,
                                             prior_heterogeneity_null = NULL))
  )
  for (i in seq_along(calls)) {
    argument <- names(calls)[[i]]
    expect_error(
      do.call(calls[[i]][[1L]], c(common, calls[[i]][[2L]])),
      refusal(argument), fixed = TRUE, class = "RoBMA_prior_error"
    )
  }
  # a prior_factor() point at the same value is accepted
  accepted <- BMA.norm(yi = dat[["yi"]], sei = dat[["sei"]], data = dat, measure = "GEN",
    mods = ~ g, prior_unit_information_sd = 1, only_priors = TRUE, silent = TRUE,
    prior_mods = list(g = BayesTools::prior_factor("normal", list(0, 1), contrast = "treatment")),
    prior_mods_null = list(g = BayesTools::prior_factor("point", list(0.2), contrast = "treatment")))
  expect_equal(accepted[["priors"]][["mods"]][["g"]][[1L]][["parameters"]][["location"]], 0.2)
})


test_that("factor null completion stays within its component scale formula", {

  dat <- data.frame(yi = c(0.1, 0.2, 0.3, 0.4), x = c(-1, 0, 1, 2),
    g = factor(c("a", "b", "a", "b")),
    study = factor(c("a", "a", "b", "b")), obs = factor(seq_len(4)))
  args <- list(yi = quote(yi), V = diag(0.04, 4),
    random = list(study_effect = ~ 1 | study, observation_effect = ~ 1 | obs),
    scale = list(study = ~ x + g, obs = ~ x),
    prior_scale = list(study = list(intercept = BayesTools::prior("point", list(0.3)),
      g = BayesTools::prior_factor("normal", list(0, 2), contrast = "treatment", prior_weights = 3)),
      obs = list(intercept = BayesTools::prior("point", list(0.4)))),
    data = dat, measure = "GEN", prior_effect = BayesTools::prior("normal", list(0, 1)),
    only_priors = TRUE, silent = TRUE)
  object <- do.call(BMA.mv, args)
  args$prior_scale_null <- list(study = list(g = BayesTools::prior_factor(
    "point", list(0), contrast = "treatment"
  )), obs = list())
  matching <- do.call(BMA.mv, args)
  expect_identical(object[["priors"]], matching[["priors"]])
  scale <- object[["priors"]][["scale"]]
  expect_named(scale, c("log_tau_study_effect", "log_tau_observation_effect"))
  prior <- scale[["log_tau_study_effect"]][["g"]]
  expect_identical(attr(prior, "K"), 1L)
  expect_identical(attr(prior, "factor_design"), matrix(c(0, 1), 2L))
  expect_identical(.get_is_null(prior), c(TRUE, FALSE))
  expect_identical(attr(prior, "prior_weights"), c(1, 3))
  expect_equal(prior[[1L]][["parameters"]][["location"]], 0)
  expect_true(all(vapply(prior, BayesTools::is.prior.treatment, logical(1))))
  expect_identical(scale[["log_tau_study_effect"]][["intercept"]][["parameters"]][["location"]], 0.3)
  expect_identical(scale[["log_tau_observation_effect"]][["intercept"]][["parameters"]][["location"]], 0.4)

  # A weighted plain zero named within a component is the zero spike in the
  # contrast of the term's alternative there (independent, which a plain zero
  # bound in the null formula would contradict), with its weight. A single
  # prior is not accepted with named scale formulas, for all components or
  # within one.
  zero <- BayesTools::prior("point", list(0), prior_weights = 2)
  args$prior_scale$study$g <- BayesTools::prior_factor(
    "normal", list(0, 2), contrast = "independent", prior_weights = 3
  )
  args$prior_unit_information_sd <- 1
  for (constructor in c("BMA.mv", "RoBMA.mv")) {
    plain    <- args
    explicit <- args
    plain$prior_scale_null    <- list(study = list(g = zero), obs = list())
    explicit$prior_scale_null <- list(study = list(g = BayesTools::prior_factor(
      "spike", list(0), contrast = "independent", prior_weights = 2
    )), obs = list())
    plain    <- do.call(constructor, plain)
    explicit <- do.call(constructor, explicit)
    expect_identical(plain[["priors"]], explicit[["priors"]], info = constructor)
    prior <- plain[["priors"]][["scale"]][["log_tau_study_effect"]][["g"]]
    expect_identical(.get_is_null(prior), c(TRUE, FALSE), info = constructor)
    expect_identical(attr(prior, "prior_weights"), c(2, 3), info = constructor)
    expect_identical(attr(prior, "K"), 2L, info = constructor)
    expect_true(BayesTools::is.prior.point(prior[[1L]]), info = constructor)
    expect_equal(prior[[1L]][["parameters"]][["location"]], 0, info = constructor)
    expect_true(all(vapply(prior, BayesTools::is.prior.independent, logical(1))), info = constructor)

    single <- args
    single$prior_scale_null <- zero
    expect_error(do.call(constructor, single), paste0(
      "When 'scale' is a named list of formulas, 'prior_scale_null' must either ",
      "be omitted or be a named list with one prior list per scale component."
    ), fixed = TRUE)
    single$prior_scale_null <- list(study = zero, obs = list())
    expect_error(do.call(constructor, single), paste0(
      "Each 'prior_scale_null' component must be a list of priors for that ",
      "component's scale formula."
    ), fixed = TRUE)
  }
})

test_that("refused factor point priors and null contrasts accept the remedies their messages give", {

  # Each refusal names the term, the argument and, for a named list of scale
  # formulas, the component, and gives the prior object for the term with the
  # contrast rules. The remedies are applied to the refused calls: for flat
  # moderator and scale formulas, a component of named scale formulas (whose
  # priors nest under the component's name), and an interaction whose
  # lower-order term is present.
  dat <- data.frame(
    yi  = c(-0.2, 0.1, 0.4, 0.5, 0.3, 0.0, 0.2, 0.6, -0.1),
    sei = rep(0.2, 9),
    g   = factor(rep(c("a", "b", "c"), 3)),
    x   = c(0.1, 0.5, -0.3, 1.2, 0.4, -0.8, 0.9, 0.0, -0.5)
  )
  component_dat <- data.frame(yi = c(0.1, 0.2, 0.3, 0.4), x = c(-1, 0, 1, 2),
    g = factor(c("a", "b", "a", "b")),
    study = factor(c("a", "a", "b", "b")), obs = factor(seq_len(4)))
  treatment <- BayesTools::prior_factor("normal", list(0, 1), contrast = "treatment")
  flat <- list(yi = dat[["yi"]], sei = dat[["sei"]], data = dat, measure = "GEN",
               prior_unit_information_sd = 1, only_priors = TRUE, silent = TRUE)
  component <- list(yi = quote(yi), V = diag(0.04, 4), data = component_dat, measure = "GEN",
    random = list(study_effect = ~ 1 | study, observation_effect = ~ 1 | obs),
    scale = list(study = ~ x + g, obs = ~ x),
    prior_scale = list(study = list(intercept = BayesTools::prior("point", list(0.3)), g = treatment),
                       obs = list(intercept = BayesTools::prior("point", list(0.4)))),
    prior_unit_information_sd = 1, only_priors = TRUE, silent = TRUE)
  # call(constructor, null) gives the null of the term in the form its argument
  # takes (NULL leaves the term out); null(object) is the null prior of the term
  term_list <- function(term, null) if (is.null(null)) list() else stats::setNames(list(null), term)
  cases <- list(
    mods = list(
      constructors = "BMA.norm", term = "g", where = "'prior_mods_null'",
      where_alt = "'prior_mods'",
      call = function(constructor, null) do.call(constructor, c(flat, list(
        mods = ~ g, prior_mods = list(g = treatment), prior_mods_null = term_list("g", null)))),
      null = function(object) object[["priors"]][["mods"]][["g"]][[1L]]
    ),
    scale = list(
      constructors = "BMA.norm", term = "g", where = "'prior_scale_null'",
      where_alt = "'prior_scale'",
      call = function(constructor, null) do.call(constructor, c(flat, list(
        mods = ~ x, scale = ~ g, prior_heterogeneity_null = NULL,
        prior_scale = list(g = treatment), prior_scale_null = term_list("g", null)))),
      null = function(object) object[["priors"]][["scale"]][["g"]][[1L]]
    ),
    component = list(
      constructors = c("BMA.mv", "RoBMA.mv"), term = "g",
      where = "the 'study' component of 'prior_scale_null'",
      where_alt = "the 'study' component of 'prior_scale'",
      call = function(constructor, null) do.call(constructor, c(component, list(
        prior_scale_null = list(study = term_list("g", null), obs = list())))),
      null = function(object) {
        object[["priors"]][["scale"]][["log_tau_study_effect"]][["g"]][[1L]]
      }
    ),
    # BMA.norm completes the moderator nulls of the mods case above through the
    # same function as RoBMA, so the interaction runs on RoBMA, which has no other cell
    interaction = list(
      constructors = "RoBMA", term = "g:x", where = "'prior_mods_null'",
      where_alt = "'prior_mods'",
      call = function(constructor, null) suppressMessages(do.call(constructor, c(flat, list(
        mods = ~ g + g:x, prior_mods = list(g = treatment, "g:x" = treatment),
        prior_mods_null = term_list("g:x", null))))),
      null = function(object) object[["priors"]][["mods"]][["g:x"]][[1L]]
    )
  )

  for (case in names(cases)) {
    setting <- cases[[case]]
    term    <- setting[["term"]]
    for (constructor in setting[["constructors"]]) {
      info <- paste(case, constructor)

      # a non-zero plain point null: the treatment point that the message gives
      # for factors whose other priors use the treatment contrast is the null
      expect_error(
        setting[["call"]](constructor, BayesTools::prior("point", list(0.2))),
        paste0(
          "The factor term '", term, "' has a point prior at 0.2 in ", setting[["where"]],
          ". A point prior on a factor term must be a point prior at zero, ",
          "prior(\"point\", list(0)), which fixes the term at zero in any contrast, or a ",
          "prior_factor() point prior, whose value is defined in its contrast: give '",
          term, "' in ", setting[["where"]], " the prior prior_factor(\"point\", list(0.2), ",
          "contrast = \"treatment\") when the other priors of its factors use the treatment ",
          "contrast, and otherwise prior_factor(\"point\", list(0.2), contrast = ",
          "\"independent\"). The null and alternative priors of a term need the same ",
          "contrast, and mean-difference and orthonormal priors are centered at zero."
        ),
        fixed = TRUE, class = "RoBMA_prior_error", info = info
      )
      object <- setting[["call"]](constructor,
        BayesTools::prior_factor("point", list(0.2), contrast = "treatment"))
      null <- setting[["null"]](object)
      expect_true(BayesTools::is.prior.point(null), info = info)
      expect_true(BayesTools::is.prior.treatment(null), info = info)
      expect_equal(null[["parameters"]][["location"]], 0.2, info = info)

      # a mean-difference null of a treatment alternative: each remedy the
      # message gives is the zero spike in the treatment contrast
      expect_error(
        setting[["call"]](constructor,
          BayesTools::prior_factor("spike", list(0), contrast = "meandif")),
        paste0(
          "The factor term '", term, "' uses the 'treatment' contrast in ",
          setting[["where_alt"]], " but the 'meandif' contrast in ", setting[["where"]],
          ", and its null and alternative priors need the same contrast. Give '", term,
          "' in ", setting[["where"]], " a null with the 'treatment' contrast of the ",
          "alternative, such as prior_factor(\"spike\", list(0), contrast = \"treatment\"), ",
          "or the point prior at zero prior(\"point\", list(0)), which follows the contrast ",
          "of the alternative; or leave '", term, "' out of ", setting[["where"]],
          " so that its null follows the alternative."
        ),
        fixed = TRUE, class = "RoBMA_prior_contrast_conflict", info = info
      )
      remedied <- list(
        setting[["call"]](constructor,
          BayesTools::prior_factor("spike", list(0), contrast = "treatment")),
        setting[["call"]](constructor, BayesTools::prior("point", list(0))),
        # leaving the term out of the null list
        setting[["call"]](constructor, NULL)
      )
      for (object in remedied[-1L]) {
        expect_identical(object[["priors"]], remedied[[1L]][["priors"]], info = info)
      }
      null <- setting[["null"]](remedied[[1L]])
      expect_true(BayesTools::is.prior.point(null), info = info)
      expect_true(BayesTools::is.prior.treatment(null), info = info)
      expect_equal(null[["parameters"]][["location"]], 0, info = info)
    }
  }

  # A non-zero point alternative of 'g:x' next to a mean-difference 'g': the
  # factor's other prior is not a treatment one, so the independent point is
  # the remedy (a treatment point stops BayesTools' one-contrast rule).
  center <- BayesTools::prior_factor("mnormal", list(0, 1), contrast = "meandif")
  interaction <- function(point) do.call(brma, c(flat, list(
    mods = ~ g + g:x, prior_mods = list(g = center, "g:x" = point))))
  expect_error(interaction(BayesTools::prior("point", list(0.2))), paste0(
    "The factor term 'g:x' has a point prior at 0.2 in 'prior_mods'. A point prior on a ",
    "factor term must be a point prior at zero, prior(\"point\", list(0)), which fixes the ",
    "term at zero in any contrast, or a prior_factor() point prior, whose value is defined ",
    "in its contrast: give 'g:x' in 'prior_mods' the prior prior_factor(\"point\", ",
    "list(0.2), contrast = \"treatment\") when the other priors of its factors use the ",
    "treatment contrast, and otherwise prior_factor(\"point\", list(0.2), contrast = ",
    "\"independent\")."
  ), fixed = TRUE, class = "RoBMA_prior_error")
  object <- interaction(BayesTools::prior_factor("point", list(0.2), contrast = "independent"))
  prior  <- object[["priors"]][["mods"]][["g:x"]]
  expect_true(BayesTools::is.prior.point(prior))
  expect_true(BayesTools::is.prior.independent(prior))
  expect_equal(prior[["parameters"]][["location"]], 0.2)
  expect_error(
    interaction(BayesTools::prior_factor("point", list(0.2), contrast = "treatment")),
    "conflicting contrast priors across formula terms", fixed = TRUE
  )
})

test_that("scalar priors reject PET, PEESE, and non-point discrete distributions", {

  pet   <- BayesTools::prior_PET("cauchy", list(0, 1))
  peese <- BayesTools::prior_PEESE("cauchy", list(0, 5))
  expect_error(RoBMA:::.check_prior.effect(pet),
               "'prior_effect' argument must not be a PET or PEESE prior")
  expect_error(RoBMA:::.check_prior.heterogeneity(peese),
               "'prior_heterogeneity' argument must not be a PET or PEESE prior")
  expect_error(RoBMA:::.check_prior.term(pet),
               "'prior_mods' / 'prior_scale' argument must not be a PET or PEESE prior")
  # non-point discrete scalar priors are rejected
  bernoulli <- BayesTools::prior("bernoulli", list(.5))
  discrete_message <- "Non-point discrete priors are not supported for '%s'; use a point or continuous prior"
  expect_error(RoBMA:::.check_prior.effect(bernoulli),
               sprintf(discrete_message, "prior_effect"), fixed = TRUE)
  expect_error(RoBMA:::.check_prior.heterogeneity(bernoulli),
               sprintf(discrete_message, "prior_heterogeneity"), fixed = TRUE)
  expect_error(RoBMA:::.check_prior.term(bernoulli),
               sprintf(discrete_message, "prior_mods' / 'prior_scale"), fixed = TRUE)
  expect_error(brma(yi = effect, sei = std_err, data = test_data, measure = "SMD",
                    prior_effect = bernoulli, only_priors = TRUE),
               sprintf(discrete_message, "prior_effect"), fixed = TRUE)
  # including discrete PET and PEESE bias priors, alone or as RoBMA components
  discrete_pet   <- BayesTools::prior_PET("bernoulli", list(.5))
  discrete_peese <- BayesTools::prior_PEESE("bernoulli", list(.5))
  expect_error(bPET(yi = effect, sei = std_err, data = test_data, measure = "SMD",
                    prior_bias = discrete_pet, only_priors = TRUE),
               sprintf(discrete_message, "prior_bias"), fixed = TRUE)
  expect_error(bPEESE(yi = effect, sei = std_err, data = test_data, measure = "SMD",
                      prior_bias = discrete_peese, only_priors = TRUE),
               sprintf(discrete_message, "prior_bias"), fixed = TRUE)
  expect_error(RoBMA(yi = effect, sei = std_err, data = test_data, measure = "SMD",
                     prior_bias = list(discrete_pet), only_priors = TRUE),
               sprintf(discrete_message, "prior_bias"), fixed = TRUE)
  # an ordered-factor prior with a discrete total is not a scalar prior
  expect_null(RoBMA:::.check_prior.term(
    BayesTools::prior_ordered(bernoulli, allocation = c(.25, .75))))
  expect_s3_class(RoBMA:::.check_prior.effect(BayesTools::prior("point", list(0))), "prior")
  expect_s3_class(RoBMA:::.check_prior.effect(BayesTools::prior("normal", list(0, 1))), "prior")
  expect_null(RoBMA:::.check_prior.term(BayesTools::prior("normal", list(0, 1))))
})

test_that("user priors are validated before rescaling", {

  expect_error(
    brma(yi = effect, sei = std_err, data = test_data, measure = "SMD",
         prior_effect = "not a prior", rescale_priors = 2, only_priors = TRUE),
    "The 'prior_effect' argument must be a prior distribution"
  )
  expect_error(
    brma(yi = effect, sei = std_err, data = test_data, measure = "SMD",
         prior_heterogeneity = list(1), rescale_priors = 2, only_priors = TRUE),
    "'prior_heterogeneity' argument must be a prior distribution"
  )
  rescaled <- brma(
    yi = effect, sei = std_err, data = test_data, measure = "SMD",
    prior_effect = BayesTools::prior("normal", list(0, 1)), rescale_priors = 2,
    only_priors = TRUE
  )[["priors"]]
  expect_equal(rescaled$outcome$mu$parameters$sd, 2)
})

test_that("finite truncation points outside the parameter support are refused", {

  expect_warning(
    prior <- RoBMA:::.check_prior.heterogeneity(BayesTools::prior("normal", list(0, 1))),
    "The prior distribution was modified"
  )
  expect_identical(prior$truncation$lower, 0)
  expect_error(
    RoBMA:::.check_prior.heterogeneity(
      BayesTools::prior("normal", list(0, 1), truncation = list(-1, Inf))),
    "lower truncation point of the 'prior_heterogeneity' prior distribution (-1) is below 0",
    fixed = TRUE
  )
  expect_error(
    RoBMA:::.check_prior.restricted_01(
      BayesTools::prior("normal", list(.5, 1), truncation = list(0, 2)), "rho"),
    "upper truncation point of the 'rho' prior distribution (2) is above 1", fixed = TRUE
  )
  expect_error(
    RoBMA:::.check_prior.restricted_01(
      BayesTools::prior("normal", list(.5, 1), truncation = list(-.5, 1)), "rho"),
    "lower truncation point of the 'rho' prior distribution (-0.5) is below 0", fixed = TRUE
  )
  warnings <- testthat::capture_warnings(
    prior <- RoBMA:::.check_prior.restricted_01(BayesTools::prior("normal", list(.5, 1)), "rho")
  )
  expect_true(any(grepl("at least 0", warnings)) && any(grepl("at most 1", warnings)))
  expect_identical(unlist(prior$truncation, use.names = FALSE), c(0, 1))
  expect_error(
    brma(yi = effect, sei = std_err, data = test_data, measure = "SMD",
         prior_heterogeneity = BayesTools::prior("normal", list(0, 1), truncation = list(-1, 2)),
         only_priors = TRUE),
    "outside the parameter support"
  )
})
