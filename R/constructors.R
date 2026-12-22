BMA <- function(
    yi, vi, sei, weights, ni, mods, scale, cluster, data, slab, subset, measure,
    prior_effect, prior_heterogeneity, prior_mods, prior_scale,
    prior_heterogeneity_allocation, prior_effect_null, prior_heterogeneity_null,
    prior_mods_null, prior_scale_null, prior_heterogeneity_allocation_null,
    standardize_continuous_predictors = TRUE, set_contrast_factor_predictors = "meandif",
    formula_parsing = "declared", prior_unit_information_sd, rescale_priors = 1,
    prior_informed_field, prior_informed_subfield, sample = 5000, burnin = 2000, adapt = 500,
    chains = 3, thin = 1, parallel = FALSE, autofit = FALSE,
    autofit_control = set_autofit_control(), convergence_checks = set_convergence_checks(),
    seed = NULL, silent, ...) {
  .fit_request("BMA", match.call(), parent.frame())
}

BMA.glmm <- function(
    ai, bi, ci, di, n1i, n2i, x1i, x2i, t1i, t2i, weights, mods, scale, cluster, data, slab,
    subset, measure = "OR", prior_effect, prior_heterogeneity, prior_mods, prior_scale,
    prior_heterogeneity_allocation, prior_baserate, prior_lograte, prior_effect_null,
    prior_heterogeneity_null, prior_mods_null, prior_scale_null,
    prior_heterogeneity_allocation_null, standardize_continuous_predictors = TRUE,
    set_contrast_factor_predictors = "meandif", formula_parsing = "declared",
    prior_unit_information_sd, rescale_priors = 1, prior_informed_field,
    prior_informed_subfield, sample = 5000, burnin = 2000, adapt = 500, chains = 3, thin = 1,
    parallel = FALSE, autofit = FALSE, autofit_control = set_autofit_control(),
    convergence_checks = set_convergence_checks(), seed = NULL, silent, ...) {
  .fit_request("BMA.glmm", match.call(), parent.frame())
}

BMA.mv <- function(
    yi, V, ni, mods, scale, random, R = NULL, Rscale = "cor", data, slab, subset, measure,
    prior_effect, prior_heterogeneity, prior_mods, prior_scale, prior_effect_null,
    prior_heterogeneity_null, prior_mods_null, prior_scale_null,
    standardize_continuous_predictors = TRUE, set_contrast_factor_predictors = "meandif",
    formula_parsing = "declared", prior_unit_information_sd, rescale_priors = 1,
    prior_informed_field, prior_informed_subfield, known_v_parameterization = "auto",
    sample = 5000, burnin = 2000, adapt = 500, chains = 3, thin = 1, parallel = FALSE,
    autofit = FALSE, autofit_control = set_autofit_control(),
    convergence_checks = set_convergence_checks(), seed = NULL, silent, ..., vi = NULL,
    sei = NULL) {
  .fit_request("BMA.mv", match.call(), parent.frame())
}

BMA.norm <- function(
    yi, vi, sei, weights, ni, mods, scale, cluster, data, slab, subset, measure,
    prior_effect, prior_heterogeneity, prior_mods, prior_scale,
    prior_heterogeneity_allocation, prior_effect_null, prior_heterogeneity_null,
    prior_mods_null, prior_scale_null, prior_heterogeneity_allocation_null,
    standardize_continuous_predictors = TRUE, set_contrast_factor_predictors = "meandif",
    formula_parsing = "declared", prior_unit_information_sd, rescale_priors = 1,
    prior_informed_field, prior_informed_subfield, sample = 5000, burnin = 2000, adapt = 500,
    chains = 3, thin = 1, parallel = FALSE, autofit = FALSE,
    autofit_control = set_autofit_control(), convergence_checks = set_convergence_checks(),
    seed = NULL, silent, ...) {
  .fit_request("BMA.norm", match.call(), parent.frame())
}

RoBMA <- function(
    yi, vi, sei, weights, ni, mods, scale, cluster, bias_exempt, data, slab, subset, measure,
    effect_direction = "detect", prior_effect, prior_heterogeneity, prior_mods, prior_scale,
    prior_heterogeneity_allocation, prior_bias, prior_effect_null, prior_heterogeneity_null,
    prior_mods_null, prior_scale_null, prior_heterogeneity_allocation_null, prior_bias_null,
    standardize_continuous_predictors = TRUE, set_contrast_factor_predictors = "meandif",
    formula_parsing = "declared", prior_unit_information_sd, rescale_priors = 1,
    prior_informed_field, prior_informed_subfield, model_type = "PSMA", sample = 5000,
    burnin = 2000, adapt = 500, chains = 3, thin = 1, parallel = FALSE, autofit = FALSE,
    autofit_control = set_autofit_control(), convergence_checks = set_convergence_checks(),
    seed = NULL, silent, selection = BayesTools::selection_model(),
    selection_control = set_selection_likelihood_control(), ...) {
  .fit_request("RoBMA", match.call(), parent.frame())
}

RoBMA.mv <- function(
    yi, V, ni, mods, scale, random, bias_exempt, R = NULL, Rscale = "cor", data, slab,
    subset, measure, effect_direction = "detect", prior_effect, prior_heterogeneity,
    prior_mods, prior_scale, prior_bias, prior_effect_null, prior_heterogeneity_null,
    prior_mods_null, prior_scale_null, prior_bias_null,
    standardize_continuous_predictors = TRUE, set_contrast_factor_predictors = "meandif",
    formula_parsing = "declared", prior_unit_information_sd, rescale_priors = 1,
    prior_informed_field, prior_informed_subfield, model_type = "PSMA",
    selection = BayesTools::selection_model(),
    selection_control = set_selection_likelihood_control(),
    known_v_parameterization = "auto", sample = 5000, burnin = 2000, adapt = 500, chains = 3,
    thin = 1, parallel = FALSE, autofit = FALSE, autofit_control = set_autofit_control(),
    convergence_checks = set_convergence_checks(), seed = NULL, silent, ..., vi = NULL,
    sei = NULL) {
  .fit_request("RoBMA.mv", match.call(), parent.frame())
}

bPEESE <- function(
    yi, vi, sei, weights, ni, mods, scale, cluster, bias_exempt, data, slab, subset, measure,
    prior_effect, prior_heterogeneity, prior_mods, prior_scale,
    prior_heterogeneity_allocation, prior_bias, standardize_continuous_predictors = TRUE,
    set_contrast_factor_predictors = "treatment", formula_parsing = "declared",
    prior_unit_information_sd, rescale_priors = 1, prior_informed_field,
    prior_informed_subfield, effect_direction = "detect", sample = 5000, burnin = 2000,
    adapt = 500, chains = 3, thin = 1, parallel = FALSE, autofit = FALSE,
    autofit_control = set_autofit_control(), convergence_checks = set_convergence_checks(),
    seed = NULL, silent, ...) {
  .fit_request("bPEESE", match.call(), parent.frame())
}

bPEESE.mv <- function(
    yi, V, ni, mods, scale, random, bias_exempt, R = NULL, Rscale = "cor", data, slab,
    subset, measure, prior_effect, prior_heterogeneity, prior_mods, prior_scale, prior_bias,
    standardize_continuous_predictors = TRUE, set_contrast_factor_predictors = "treatment",
    formula_parsing = "declared", prior_unit_information_sd, rescale_priors = 1,
    prior_informed_field, prior_informed_subfield, effect_direction = "detect",
    known_v_parameterization = "auto", sample = 5000, burnin = 2000, adapt = 500, chains = 3,
    thin = 1, parallel = FALSE, autofit = FALSE, autofit_control = set_autofit_control(),
    convergence_checks = set_convergence_checks(), seed = NULL, silent, ..., vi = NULL,
    sei = NULL) {
  .fit_request("bPEESE.mv", match.call(), parent.frame())
}

bPET <- function(
    yi, vi, sei, weights, ni, mods, scale, cluster, bias_exempt, data, slab, subset, measure,
    prior_effect, prior_heterogeneity, prior_mods, prior_scale,
    prior_heterogeneity_allocation, prior_bias, standardize_continuous_predictors = TRUE,
    set_contrast_factor_predictors = "treatment", formula_parsing = "declared",
    prior_unit_information_sd, rescale_priors = 1, prior_informed_field,
    prior_informed_subfield, effect_direction = "detect", sample = 5000, burnin = 2000,
    adapt = 500, chains = 3, thin = 1, parallel = FALSE, autofit = FALSE,
    autofit_control = set_autofit_control(), convergence_checks = set_convergence_checks(),
    seed = NULL, silent, ...) {
  .fit_request("bPET", match.call(), parent.frame())
}

bPET.mv <- function(
    yi, V, ni, mods, scale, random, bias_exempt, R = NULL, Rscale = "cor", data, slab,
    subset, measure, prior_effect, prior_heterogeneity, prior_mods, prior_scale, prior_bias,
    standardize_continuous_predictors = TRUE, set_contrast_factor_predictors = "treatment",
    formula_parsing = "declared", prior_unit_information_sd, rescale_priors = 1,
    prior_informed_field, prior_informed_subfield, effect_direction = "detect",
    known_v_parameterization = "auto", sample = 5000, burnin = 2000, adapt = 500, chains = 3,
    thin = 1, parallel = FALSE, autofit = FALSE, autofit_control = set_autofit_control(),
    convergence_checks = set_convergence_checks(), seed = NULL, silent, ..., vi = NULL,
    sei = NULL) {
  .fit_request("bPET.mv", match.call(), parent.frame())
}

brma <- function(
    yi, vi, sei, weights, ni, mods, scale, cluster, data, slab, subset, measure,
    prior_effect, prior_heterogeneity, prior_mods, prior_scale,
    prior_heterogeneity_allocation, standardize_continuous_predictors = TRUE,
    set_contrast_factor_predictors = "treatment", formula_parsing = "declared",
    prior_unit_information_sd, rescale_priors = 1, prior_informed_field,
    prior_informed_subfield, sample = 5000, burnin = 2000, adapt = 500, chains = 3, thin = 1,
    parallel = FALSE, autofit = FALSE, autofit_control = set_autofit_control(),
    convergence_checks = set_convergence_checks(), seed = NULL, silent, ...) {
  .fit_request("brma", match.call(), parent.frame())
}

brma.glmm <- function(
    ai, bi, ci, di, n1i, n2i, x1i, x2i, t1i, t2i, weights, mods, scale, cluster, data, slab,
    subset, measure = "OR", prior_effect, prior_heterogeneity, prior_mods, prior_scale,
    prior_heterogeneity_allocation, prior_baserate, prior_lograte,
    standardize_continuous_predictors = TRUE, set_contrast_factor_predictors = "treatment",
    formula_parsing = "declared", prior_unit_information_sd, rescale_priors = 1,
    prior_informed_field, prior_informed_subfield, sample = 5000, burnin = 2000, adapt = 500,
    chains = 3, thin = 1, parallel = FALSE, autofit = FALSE,
    autofit_control = set_autofit_control(), convergence_checks = set_convergence_checks(),
    seed = NULL, silent, ...) {
  .fit_request("brma.glmm", match.call(), parent.frame())
}

brma.mv <- function(
    yi, V, ni, mods, scale, random, R = NULL, Rscale = "cor", data, slab, subset, measure,
    prior_effect, prior_heterogeneity, prior_mods, prior_scale,
    standardize_continuous_predictors = TRUE, set_contrast_factor_predictors = "treatment",
    formula_parsing = "declared", prior_unit_information_sd, rescale_priors = 1,
    prior_informed_field, prior_informed_subfield, known_v_parameterization = "auto",
    sample = 5000, burnin = 2000, adapt = 500, chains = 3, thin = 1, parallel = FALSE,
    autofit = FALSE, autofit_control = set_autofit_control(),
    convergence_checks = set_convergence_checks(), seed = NULL, silent, ..., vi = NULL,
    sei = NULL) {
  .fit_request("brma.mv", match.call(), parent.frame())
}

brma.norm <- function(
    yi, vi, sei, weights, ni, mods, scale, cluster, data, slab, subset, measure,
    prior_effect, prior_heterogeneity, prior_mods, prior_scale,
    prior_heterogeneity_allocation, standardize_continuous_predictors = TRUE,
    set_contrast_factor_predictors = "treatment", formula_parsing = "declared",
    prior_unit_information_sd, rescale_priors = 1, prior_informed_field,
    prior_informed_subfield, sample = 5000, burnin = 2000, adapt = 500, chains = 3, thin = 1,
    parallel = FALSE, autofit = FALSE, autofit_control = set_autofit_control(),
    convergence_checks = set_convergence_checks(), seed = NULL, silent, ...) {
  .fit_request("brma.norm", match.call(), parent.frame())
}

bselmodel <- function(
    yi, vi, sei, weights, ni, mods, scale, cluster, bias_exempt, data, slab, subset, measure,
    prior_effect, prior_heterogeneity, prior_mods, prior_scale,
    prior_heterogeneity_allocation, prior_bias, standardize_continuous_predictors = TRUE,
    set_contrast_factor_predictors = "treatment", formula_parsing = "declared",
    prior_unit_information_sd, rescale_priors = 1, prior_informed_field,
    prior_informed_subfield, effect_direction = "detect", steps, sample = 5000,
    burnin = 2000, adapt = 500, chains = 3, thin = 1, parallel = FALSE, autofit = FALSE,
    autofit_control = set_autofit_control(), convergence_checks = set_convergence_checks(),
    seed = NULL, silent, selection = BayesTools::selection_model(),
    selection_control = set_selection_likelihood_control(), ...) {
  .fit_request("bselmodel", match.call(), parent.frame())
}

bselmodel.mv <- function(
    yi, V, ni, mods, scale, random, bias_exempt, R = NULL, Rscale = "cor", data, slab,
    subset, measure, prior_effect, prior_heterogeneity, prior_mods, prior_scale, prior_bias,
    standardize_continuous_predictors = TRUE, set_contrast_factor_predictors = "treatment",
    formula_parsing = "declared", prior_unit_information_sd, rescale_priors = 1,
    prior_informed_field, prior_informed_subfield, effect_direction = "detect", steps,
    selection = BayesTools::selection_model(),
    selection_control = set_selection_likelihood_control(),
    known_v_parameterization = "auto", sample = 5000, burnin = 2000, adapt = 500, chains = 3,
    thin = 1, parallel = FALSE, autofit = FALSE, autofit_control = set_autofit_control(),
    convergence_checks = set_convergence_checks(), seed = NULL, silent, ..., vi = NULL,
    sei = NULL) {
  .fit_request("bselmodel.mv", match.call(), parent.frame())
}
