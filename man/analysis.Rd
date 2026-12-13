\name{analysis}
\alias{brma}
\alias{BMA}
\alias{bPET}
\alias{bPEESE}
\alias{bselmodel}
\alias{RoBMA}
\alias{set_convergence_checks}
\title{Fit Gaussian meta-analyses and publication bias models}
\description{These constructors share a fitted design, grouped coefficient priors and a JAGS sampler. BMA averages effect, heterogeneity and moderator terms. RoBMA also averages publication bias mechanisms. The rewrite currently handles independent normal outcomes and fixed-effect moderators. Unported specifications raise an error.}
\usage{
brma(yi, vi, sei, weights, ni, mods, scale, cluster, data, slab, subset, measure,
    prior_effect, prior_heterogeneity, prior_mods, prior_scale, prior_heterogeneity_allocation,
    standardize_continuous_predictors = TRUE, set_contrast_factor_predictors = "treatment",
    formula_parsing = "declared", prior_unit_information_sd, rescale_priors = 1,
    prior_informed_field, prior_informed_subfield, sample = 5000, burnin = 2000,
    adapt = 500, chains = 3, thin = 1, parallel = FALSE, autofit = FALSE, autofit_control = set_autofit_control(),
    convergence_checks = set_convergence_checks(), seed = NULL, silent, ...)

BMA(yi, vi, sei, weights, ni, mods, scale, cluster, data, slab, subset, measure,
    prior_effect, prior_heterogeneity, prior_mods, prior_scale, prior_heterogeneity_allocation,
    prior_effect_null, prior_heterogeneity_null, prior_mods_null, prior_scale_null,
    prior_heterogeneity_allocation_null, standardize_continuous_predictors = TRUE,
    set_contrast_factor_predictors = "meandif", formula_parsing = "declared", prior_unit_information_sd,
    rescale_priors = 1, prior_informed_field, prior_informed_subfield, sample = 5000,
    burnin = 2000, adapt = 500, chains = 3, thin = 1, parallel = FALSE, autofit = FALSE,
    autofit_control = set_autofit_control(), convergence_checks = set_convergence_checks(),
    seed = NULL, silent, ...)

bPET(yi, vi, sei, weights, ni, mods, scale, cluster, bias_exempt, data, slab,
    subset, measure, prior_effect, prior_heterogeneity, prior_mods, prior_scale,
    prior_heterogeneity_allocation, prior_bias, standardize_continuous_predictors = TRUE,
    set_contrast_factor_predictors = "treatment", formula_parsing = "declared", prior_unit_information_sd,
    rescale_priors = 1, prior_informed_field, prior_informed_subfield, effect_direction = "detect",
    sample = 5000, burnin = 2000, adapt = 500, chains = 3, thin = 1, parallel = FALSE,
    autofit = FALSE, autofit_control = set_autofit_control(), convergence_checks = set_convergence_checks(),
    seed = NULL, silent, ...)

bPEESE(yi, vi, sei, weights, ni, mods, scale, cluster, bias_exempt, data, slab,
    subset, measure, prior_effect, prior_heterogeneity, prior_mods, prior_scale,
    prior_heterogeneity_allocation, prior_bias, standardize_continuous_predictors = TRUE,
    set_contrast_factor_predictors = "treatment", formula_parsing = "declared", prior_unit_information_sd,
    rescale_priors = 1, prior_informed_field, prior_informed_subfield, effect_direction = "detect",
    sample = 5000, burnin = 2000, adapt = 500, chains = 3, thin = 1, parallel = FALSE,
    autofit = FALSE, autofit_control = set_autofit_control(), convergence_checks = set_convergence_checks(),
    seed = NULL, silent, ...)

bselmodel(yi, vi, sei, weights, ni, mods, scale, cluster, bias_exempt, data, slab,
    subset, measure, prior_effect, prior_heterogeneity, prior_mods, prior_scale,
    prior_heterogeneity_allocation, prior_bias, standardize_continuous_predictors = TRUE,
    set_contrast_factor_predictors = "treatment", formula_parsing = "declared", prior_unit_information_sd,
    rescale_priors = 1, prior_informed_field, prior_informed_subfield, effect_direction = "detect",
    steps, sample = 5000, burnin = 2000, adapt = 500, chains = 3, thin = 1, parallel = FALSE,
    autofit = FALSE, autofit_control = set_autofit_control(), convergence_checks = set_convergence_checks(),
    seed = NULL, silent, selection = BayesTools::selection_model(), selection_control = set_selection_likelihood_control(),
    ...)

RoBMA(yi, vi, sei, weights, ni, mods, scale, cluster, bias_exempt, data, slab,
    subset, measure, effect_direction = "detect", prior_effect, prior_heterogeneity,
    prior_mods, prior_scale, prior_heterogeneity_allocation, prior_bias, prior_effect_null,
    prior_heterogeneity_null, prior_mods_null, prior_scale_null, prior_heterogeneity_allocation_null,
    prior_bias_null, standardize_continuous_predictors = TRUE, set_contrast_factor_predictors = "meandif",
    formula_parsing = "declared", prior_unit_information_sd, rescale_priors = 1,
    prior_informed_field, prior_informed_subfield, model_type = "PSMA", sample = 5000,
    burnin = 2000, adapt = 500, chains = 3, thin = 1, parallel = FALSE, autofit = FALSE,
    autofit_control = set_autofit_control(), convergence_checks = set_convergence_checks(),
    seed = NULL, silent, selection = BayesTools::selection_model(), selection_control = set_selection_likelihood_control(),
    ...)

set_convergence_checks(max_Rhat = 1.05, min_ESS = 500, max_error = NULL, max_SD_error = NULL,
    check_indicators = FALSE, monitor = NULL, allow_not_assessable = FALSE)
}
\arguments{
\item{yi}{Effect sizes.}
\item{vi}{Sampling variances. Specify either vi or sei.}
\item{sei}{Positive sampling standard errors.}
\item{ni}{Sample sizes for unit-information scaling.}
\item{mods}{One-sided moderator formula.}
\item{data}{Study data frame.}
\item{slab}{Study labels.}
\item{subset}{Logical mask of retained rows.}
\item{measure}{Effect measure, for example SMD, OR, RR, HR, IRR, ZCOR, RD or GEN.}
\item{weights, scale, cluster, prior_scale, prior_scale_null, prior_heterogeneity_allocation, prior_heterogeneity_allocation_null}{Reserved for additional model families. Not implemented in this development version.}
\item{prior_effect, prior_heterogeneity, prior_mods}{Effect, heterogeneity and moderator priors. For moderators a named list can specify laws by term.}
\item{prior_effect_null, prior_heterogeneity_null, prior_mods_null}{Corresponding null laws for averaging. Defaults to a point at zero.}
\item{prior_bias}{One or more bias mechanisms appropriate to the model.}
\item{prior_bias_null}{Null bias mechanism, by default no adjustment.}
\item{standardize_continuous_predictors}{Center and scale numeric moderators in the fitted design.}
\item{set_contrast_factor_predictors}{Coding for categorical moderators.}
\item{formula_parsing}{Currently declared terms only.}
\item{prior_unit_information_sd}{Scale of a single observation for the prior defaults.}
\item{rescale_priors}{Multiplier for the scale of supported default and explicit effect, moderator and heterogeneity priors. Point values and bias mechanisms retain their declared units.}
\item{prior_informed_field, prior_informed_subfield}{Reserved for informed priors, currently unavailable.}
\item{effect_direction}{Positive, negative or detect from the sign of the median effect.}
\item{bias_exempt}{Logical vector of rows whose reporting did not depend on significance.}
\item{steps}{One-sided p-value cuts for a selection model.}
\item{model_type}{PSMA for the default ensemble or PP for regression adjustments.}
\item{selection, selection_control}{Reserved for additional selection specifications. The independent step likelihood is built in.}
\item{sample, burnin, adapt, chains, thin}{Retained draws, burn-in draws, adaptation draws, number of chains and thinning.}
\item{parallel, autofit, autofit_control}{This build runs sequential chains with fixed sampling controls.}
\item{convergence_checks}{Thresholds supplied by \code{set_convergence_checks()}.}
\item{max_Rhat, min_ESS, max_error, max_SD_error}{Maximum scale reduction statistic, minimum effective sample size, maximum absolute and relative Monte Carlo error. NULL disables the corresponding check.}
\item{check_indicators, monitor, allow_not_assessable}{Check gates, select coordinates or tolerate unavailable diagnostics.}
\item{seed}{Optional integer seed.}
\item{silent}{Suppress sampler progress.}
\item{...}{Additional model arguments are currently unavailable.}
}
\value{A fitted analysis or a list of convergence checks.}
\examples{
fit <- brma(yi = c(.1,.2,-.1,.4), sei = rep(.2,4), measure = "SMD", seed = 41)
coef(fit)
}
