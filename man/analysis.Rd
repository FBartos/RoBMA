\name{analysis}
\alias{BMA}
\alias{BMA.glmm}
\alias{BMA.mv}
\alias{BMA.norm}
\alias{RoBMA}
\alias{RoBMA.mv}
\alias{bPEESE}
\alias{bPEESE.mv}
\alias{bPET}
\alias{bPET.mv}
\alias{brma}
\alias{brma.glmm}
\alias{brma.mv}
\alias{brma.norm}
\alias{bselmodel}
\alias{bselmodel.mv}
\alias{set_convergence_checks}
\title{Fit meta-analyses and publication bias models}
\description{Gaussian, paired-arm and multivariate models share one fitted design. BMA averages effect, heterogeneity and moderator terms. RoBMA also averages publication bias mechanisms. The paired models use one underlying midpoint per pair with opposite half-effect offsets. Multivariate Gaussian models integrate the random effects jointly.}
\usage{
BMA(
    yi, vi, sei, weights, ni, mods, scale, cluster, data, slab, subset, measure,
    prior_effect, prior_heterogeneity, prior_mods, prior_scale,
    prior_heterogeneity_allocation, prior_effect_null, prior_heterogeneity_null,
    prior_mods_null, prior_scale_null, prior_heterogeneity_allocation_null,
    standardize_continuous_predictors = TRUE, set_contrast_factor_predictors = "meandif",
    formula_parsing = "declared", prior_unit_information_sd, rescale_priors = 1,
    prior_informed_field, prior_informed_subfield, sample = 5000, burnin = 2000, adapt = 500,
    chains = 3, thin = 1, parallel = FALSE, autofit = FALSE,
    autofit_control = set_autofit_control(), convergence_checks = set_convergence_checks(),
    seed = NULL, silent, ...)

BMA.glmm(
    ai, bi, ci, di, n1i, n2i, x1i, x2i, t1i, t2i, weights, mods, scale, cluster, data, slab,
    subset, measure = "OR", prior_effect, prior_heterogeneity, prior_mods, prior_scale,
    prior_heterogeneity_allocation, prior_baserate, prior_lograte, prior_effect_null,
    prior_heterogeneity_null, prior_mods_null, prior_scale_null,
    prior_heterogeneity_allocation_null, standardize_continuous_predictors = TRUE,
    set_contrast_factor_predictors = "meandif", formula_parsing = "declared",
    prior_unit_information_sd, rescale_priors = 1, prior_informed_field,
    prior_informed_subfield, sample = 5000, burnin = 2000, adapt = 500, chains = 3, thin = 1,
    parallel = FALSE, autofit = FALSE, autofit_control = set_autofit_control(),
    convergence_checks = set_convergence_checks(), seed = NULL, silent, ...)

BMA.mv(
    yi, V, ni, mods, scale, random, R = NULL, Rscale = "cor", data, slab, subset, measure,
    prior_effect, prior_heterogeneity, prior_mods, prior_scale, prior_effect_null,
    prior_heterogeneity_null, prior_mods_null, prior_scale_null,
    standardize_continuous_predictors = TRUE, set_contrast_factor_predictors = "meandif",
    formula_parsing = "declared", prior_unit_information_sd, rescale_priors = 1,
    prior_informed_field, prior_informed_subfield, known_v_parameterization = "auto",
    sample = 5000, burnin = 2000, adapt = 500, chains = 3, thin = 1, parallel = FALSE,
    autofit = FALSE, autofit_control = set_autofit_control(),
    convergence_checks = set_convergence_checks(), seed = NULL, silent, ..., vi = NULL,
    sei = NULL)

BMA.norm(
    yi, vi, sei, weights, ni, mods, scale, cluster, data, slab, subset, measure,
    prior_effect, prior_heterogeneity, prior_mods, prior_scale,
    prior_heterogeneity_allocation, prior_effect_null, prior_heterogeneity_null,
    prior_mods_null, prior_scale_null, prior_heterogeneity_allocation_null,
    standardize_continuous_predictors = TRUE, set_contrast_factor_predictors = "meandif",
    formula_parsing = "declared", prior_unit_information_sd, rescale_priors = 1,
    prior_informed_field, prior_informed_subfield, sample = 5000, burnin = 2000, adapt = 500,
    chains = 3, thin = 1, parallel = FALSE, autofit = FALSE,
    autofit_control = set_autofit_control(), convergence_checks = set_convergence_checks(),
    seed = NULL, silent, ...)

RoBMA(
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
    selection_control = set_selection_likelihood_control(), ...)

RoBMA.mv(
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
    sei = NULL)

bPEESE(
    yi, vi, sei, weights, ni, mods, scale, cluster, bias_exempt, data, slab, subset, measure,
    prior_effect, prior_heterogeneity, prior_mods, prior_scale,
    prior_heterogeneity_allocation, prior_bias, standardize_continuous_predictors = TRUE,
    set_contrast_factor_predictors = "treatment", formula_parsing = "declared",
    prior_unit_information_sd, rescale_priors = 1, prior_informed_field,
    prior_informed_subfield, effect_direction = "detect", sample = 5000, burnin = 2000,
    adapt = 500, chains = 3, thin = 1, parallel = FALSE, autofit = FALSE,
    autofit_control = set_autofit_control(), convergence_checks = set_convergence_checks(),
    seed = NULL, silent, ...)

bPEESE.mv(
    yi, V, ni, mods, scale, random, bias_exempt, R = NULL, Rscale = "cor", data, slab,
    subset, measure, prior_effect, prior_heterogeneity, prior_mods, prior_scale, prior_bias,
    standardize_continuous_predictors = TRUE, set_contrast_factor_predictors = "treatment",
    formula_parsing = "declared", prior_unit_information_sd, rescale_priors = 1,
    prior_informed_field, prior_informed_subfield, effect_direction = "detect",
    known_v_parameterization = "auto", sample = 5000, burnin = 2000, adapt = 500, chains = 3,
    thin = 1, parallel = FALSE, autofit = FALSE, autofit_control = set_autofit_control(),
    convergence_checks = set_convergence_checks(), seed = NULL, silent, ..., vi = NULL,
    sei = NULL)

bPET(
    yi, vi, sei, weights, ni, mods, scale, cluster, bias_exempt, data, slab, subset, measure,
    prior_effect, prior_heterogeneity, prior_mods, prior_scale,
    prior_heterogeneity_allocation, prior_bias, standardize_continuous_predictors = TRUE,
    set_contrast_factor_predictors = "treatment", formula_parsing = "declared",
    prior_unit_information_sd, rescale_priors = 1, prior_informed_field,
    prior_informed_subfield, effect_direction = "detect", sample = 5000, burnin = 2000,
    adapt = 500, chains = 3, thin = 1, parallel = FALSE, autofit = FALSE,
    autofit_control = set_autofit_control(), convergence_checks = set_convergence_checks(),
    seed = NULL, silent, ...)

bPET.mv(
    yi, V, ni, mods, scale, random, bias_exempt, R = NULL, Rscale = "cor", data, slab,
    subset, measure, prior_effect, prior_heterogeneity, prior_mods, prior_scale, prior_bias,
    standardize_continuous_predictors = TRUE, set_contrast_factor_predictors = "treatment",
    formula_parsing = "declared", prior_unit_information_sd, rescale_priors = 1,
    prior_informed_field, prior_informed_subfield, effect_direction = "detect",
    known_v_parameterization = "auto", sample = 5000, burnin = 2000, adapt = 500, chains = 3,
    thin = 1, parallel = FALSE, autofit = FALSE, autofit_control = set_autofit_control(),
    convergence_checks = set_convergence_checks(), seed = NULL, silent, ..., vi = NULL,
    sei = NULL)

brma(
    yi, vi, sei, weights, ni, mods, scale, cluster, data, slab, subset, measure,
    prior_effect, prior_heterogeneity, prior_mods, prior_scale,
    prior_heterogeneity_allocation, standardize_continuous_predictors = TRUE,
    set_contrast_factor_predictors = "treatment", formula_parsing = "declared",
    prior_unit_information_sd, rescale_priors = 1, prior_informed_field,
    prior_informed_subfield, sample = 5000, burnin = 2000, adapt = 500, chains = 3, thin = 1,
    parallel = FALSE, autofit = FALSE, autofit_control = set_autofit_control(),
    convergence_checks = set_convergence_checks(), seed = NULL, silent, ...)

brma.glmm(
    ai, bi, ci, di, n1i, n2i, x1i, x2i, t1i, t2i, weights, mods, scale, cluster, data, slab,
    subset, measure = "OR", prior_effect, prior_heterogeneity, prior_mods, prior_scale,
    prior_heterogeneity_allocation, prior_baserate, prior_lograte,
    standardize_continuous_predictors = TRUE, set_contrast_factor_predictors = "treatment",
    formula_parsing = "declared", prior_unit_information_sd, rescale_priors = 1,
    prior_informed_field, prior_informed_subfield, sample = 5000, burnin = 2000, adapt = 500,
    chains = 3, thin = 1, parallel = FALSE, autofit = FALSE,
    autofit_control = set_autofit_control(), convergence_checks = set_convergence_checks(),
    seed = NULL, silent, ...)

brma.mv(
    yi, V, ni, mods, scale, random, R = NULL, Rscale = "cor", data, slab, subset, measure,
    prior_effect, prior_heterogeneity, prior_mods, prior_scale,
    standardize_continuous_predictors = TRUE, set_contrast_factor_predictors = "treatment",
    formula_parsing = "declared", prior_unit_information_sd, rescale_priors = 1,
    prior_informed_field, prior_informed_subfield, known_v_parameterization = "auto",
    sample = 5000, burnin = 2000, adapt = 500, chains = 3, thin = 1, parallel = FALSE,
    autofit = FALSE, autofit_control = set_autofit_control(),
    convergence_checks = set_convergence_checks(), seed = NULL, silent, ..., vi = NULL,
    sei = NULL)

brma.norm(
    yi, vi, sei, weights, ni, mods, scale, cluster, data, slab, subset, measure,
    prior_effect, prior_heterogeneity, prior_mods, prior_scale,
    prior_heterogeneity_allocation, standardize_continuous_predictors = TRUE,
    set_contrast_factor_predictors = "treatment", formula_parsing = "declared",
    prior_unit_information_sd, rescale_priors = 1, prior_informed_field,
    prior_informed_subfield, sample = 5000, burnin = 2000, adapt = 500, chains = 3, thin = 1,
    parallel = FALSE, autofit = FALSE, autofit_control = set_autofit_control(),
    convergence_checks = set_convergence_checks(), seed = NULL, silent, ...)

bselmodel(
    yi, vi, sei, weights, ni, mods, scale, cluster, bias_exempt, data, slab, subset, measure,
    prior_effect, prior_heterogeneity, prior_mods, prior_scale,
    prior_heterogeneity_allocation, prior_bias, standardize_continuous_predictors = TRUE,
    set_contrast_factor_predictors = "treatment", formula_parsing = "declared",
    prior_unit_information_sd, rescale_priors = 1, prior_informed_field,
    prior_informed_subfield, effect_direction = "detect", steps, sample = 5000,
    burnin = 2000, adapt = 500, chains = 3, thin = 1, parallel = FALSE, autofit = FALSE,
    autofit_control = set_autofit_control(), convergence_checks = set_convergence_checks(),
    seed = NULL, silent, selection = BayesTools::selection_model(),
    selection_control = set_selection_likelihood_control(), ...)

bselmodel.mv(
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
    sei = NULL)

set_convergence_checks(max_Rhat = 1.05, min_ESS = 500, max_error = NULL, max_SD_error = NULL,
    check_indicators = FALSE, monitor = NULL, allow_not_assessable = FALSE)
}
\arguments{
\item{yi}{Effect sizes, or a formula such as \code{yi ~ group + group:x}
with a named response. Omit \code{mods} when using the formula.}
\item{vi}{Sampling variances. When both vi and sei are supplied, observed pairs must agree.}
\item{sei}{Positive sampling standard errors.}
\item{ni}{Sample sizes for unit-information scaling.}
\item{mods}{One-sided moderator formula, matrix or data frame. Each table
column is a raw additive predictor. Retain one row per observation before
subsetting. Unnamed matrix columns are called \code{V1}, \code{V2}, and so
on. Use these names in a data frame or named list for prediction. A table
can be supplied outside \code{data} or constructed from its columns.
Use distinct names for distinct predictors across tables. Regression
plots use one grid for location and scale and reserve \code{sei} and
\code{vi} for the observed sampling errors and variances. Predictors here and
in \code{scale} cannot have the name of an estimate of the model, such as
\code{mu}, \code{effect}, \code{tau}, \code{tau2}, \code{heterogeneity},
or \code{rho} with a correlation or a variance allocation of random effects.}
\item{data}{Study data frame.}
\item{slab}{Study labels. The default numbers retained rows in their original order.}
\item{subset}{Logical mask or positive row indices. Repeated indices retain
a row once, in its original order. After subsetting, missing outcomes,
sampling uncertainties and required predictors remove the entire row,
including both axes of a supplied covariance matrix. An unused column
with missing values does not remove a row. Structured factor indices
retain their original levels. A shared moderator or scale term cannot
lose a level of such an index.}
\item{measure}{Effect measure, for example SMD, OR, RR, HR, IRR, ZCOR, RD or GEN.}
\item{ai, bi, ci, di}{Treated events, treated non-events, control events and control non-events.}
\item{n1i, n2i}{Treated and control sample sizes when using totals instead of non-events.}
\item{x1i, x2i, t1i, t2i}{Treated and control events and corresponding exposures for incidence rates.}
\item{prior_baserate, prior_lograte}{Probability or log-rate prior for the common arm midpoint.}
\item{V}{Known sampling covariance matrix, a list of the square matrices on its diagonal in the order of the estimates, a variance vector or a \code{known_v_factor()} declaration. With a singular covariance, redundant estimates such as all pairwise contrasts of a study with several arms are refused if they make the posterior improper and give a warning otherwise.}
\item{random}{A random formula such as \code{~1 | study} or \code{~us(1 + x | study)} or a list of intercept formulas.
A plain bar or \code{us()} holds coefficients: \code{~ us(1 + f | study)} has an intercept and the coefficients of the contrasts
of \code{f}. Random effects use the contrasts of the moderators, which \code{set_contrast_factor_predictors} sets also for a factor
that is only here. \code{random_block(contrasts = ...)} states others for one block.
\code{un(f | study)}, \code{id(f | study)} and \code{diag(f | study)} have one effect for each level of \code{f} under every contrast, like
\code{"UN"}, \code{"ID"} and \code{"DIAG"} of \code{metafor::rma.mv()}: with free correlations, or uncorrelated with one SD or with one SD
for each level. With a written \code{1 +} or \code{0 +}, such as \code{diag(0 + f | study)}, they hold coefficients, too.
\code{cs()}, \code{hcs()}, \code{ar1()}, \code{har()} and \code{car()} always describe levels.
The wrappers \code{random()} and \code{re()} accept a block name.
A random effect cannot have the name \code{total}, or \code{common} with its
own scale formula or a single SD of its own, because \code{tau_total} and \code{tau_common} are
SDs of the whole model.
Compound symmetry can index observed cells of multiple columns with
\code{cs(outcome + arm | study)} or \code{hcs(outcome + arm | study)}. In averaging, two separate intercept formulas are switched independently after allocation. Nested terms share one switch. In a model with two separate switches, tau_slab denotes the common SD before switching and tau_total the realized SD. Hypotheses, plots and displays of priors of tau and tau2 use the realized SD. With a scale regression, tau and tau2 are the heterogeneity at the scale intercept before switching. A requested point comparison on the gated total requires an explicit alternative model.}
\item{R, Rscale}{Known group covariances by block and whether to standardize them to correlations.}
\item{known_v_parameterization}{Sampling representation. For centered and mean-centered random effects, directly sampled SDs without an inclusion gate start at their prior median. Use auto for a marginal Gaussian calculation, block_mvn for independent covariance blocks, or latent for an explicit sampling factor.
For correlated sampling errors without scale regression, whitened applies an orthogonal rotation or, for an eligible single kernel, Cholesky whitening followed by rotation. Densities on the original scale account for the change of variables.}
\item{weights}{Positive likelihood weights per estimate. A weight of 3 counts an estimate as three estimates
with the same value and standard error in the same cluster. Each repetition has its own
estimate-level random effect and its own sampling error, and all repetitions share the cluster effect. In binomial
and Poisson models, each repetition also has its own arm midpoint. The weight
therefore multiplies the log-likelihood of the estimate with these effects integrated out, and does not
need to be an integer. Repeating the rows of the data gives the same result only with the same priors: the default
\code{prior_lograte} depends on all rows. Random effects, residuals, predictions and plots show the estimate once, with its original
standard error, and the weight enters them through the fitted parameters and the cluster effects. Internally
standardized residuals also use the weights in the projection on the fitted model. With a weight function, weights other than one need estimates
that are selected independently given the random effects conditioned on, so they are unavailable with
\code{known_sampling_variance = "condition"}, \code{weight_rule = "best"}, integrated random effects
other than the estimate-level effects, and sampling covariances shared by several estimates. They are also
unavailable with a Jeffreys prior for the heterogeneity.}
\item{scale, prior_scale, prior_scale_null}{One-sided log-SD formula or
additive predictor table as for \code{mods},
slope laws and optional null laws, by term as for \code{prior_mods}. The intercept uses the heterogeneity
SD prior. A named \code{intercept} in \code{prior_scale} supplies that
positive SD law directly. For a common scale, omit the global
heterogeneity declarations when supplying the intercept this way. With
\code{prior_mods = prior_R2()} both are the prior of the total heterogeneity.

For multivariate models, a named list of formulas or tables assigns separate SDs
to random components, for example
\code{scale = list(study = ~ year, observation = ~ 1)}. Use a declared
block label or an unambiguous grouping name. If supplied, the scale
prior lists use the same names, with one list per component, for example
\code{list(study = list(year = prior("normal", list(0, .2))),
observation = list())}. A component can supply its own positive
\code{intercept}. Untargeted blocks retain their ordinary SD priors.
The same distinction applies to explicit random-effect priors. Without
an allocation, \code{prior_random(sd = ...)} supplies a default SD law
to each block. Those SDs are independent draws, including when blocks
inherit their law from \code{random_covariance(sd = ...)}. A local
\code{random_block()} SD or covariance SD overrides an inherited one.
\code{random_block(terms = ...)} sets the SD prior of single coefficients
of a block, for example \code{list(intercept = ..., x = ...)}; the others keep the SD prior of the block.
Once specified, this scale architecture must cover every random block.
RoBMA does not add variance shares or model-averaging gates to it.

Use \code{brma.mv()} to specify a complete allocation with named
\code{random_variance_allocation()} splits. Several allocations, each with
its own total SD and the blocks in its \code{terms}, and blocks with an SD
prior of their own can be combined. An allocation of the coefficients of
one block can also supply the SD of that block. A closed gate removes that
component's variance. Conditional summaries, hypotheses and plots for a
component SD require all gates along the path to that component. For a
variance proportion, they require the component and at least one
competing component in the same split to be active, so the proportion is
non-degenerate in (0, 1) without conditioning on unrelated outside
splits. A coefficient split can distribute total variance or apply
multipliers of mean square one. The sampling and reporting scales follow
the declared convention.

With \code{sd_source = random_sd_source("mu_x", positive = TRUE)}
an allocation can reuse a nonnegative location slope on the fitted
scale. The slope contributes one prior density to the evidence integral.
A row source \code{random_sd_source("tau", shape = "row")} binds the
predictor supplied in \code{scale}. Named component predictors require
a matching row source for each explicit binding.

In model averaging, a grouped component needs a single shared
inclusion decision. Supply separate random formulas for independently
gated blocks.}
\item{cluster}{Group identifier shared by related estimates.}
\item{prior_heterogeneity_allocation, prior_heterogeneity_allocation_null}{Prior and optional null law for the between-cluster variance proportion. The default is a uniform alternative without a null. Set the alternative to \code{NULL} or \code{FALSE} to use only the null. Model averaging also accepts lists of laws with relative prior weights.}
\item{prior_effect, prior_heterogeneity, prior_mods}{Effect, heterogeneity and moderator priors. For moderators a named list can specify laws by term, such as \code{list(f = prior_factor("mnormal", list(0, 0.5)))}, not by coefficient. Interactions have the names of \code{terms()}, in which \code{f:x} can be \code{x:f}.
The contrasts of a factor decide which priors its terms accept. Mean-difference and orthonormal contrasts need \code{prior_factor()} with an \code{"mnormal"}, \code{"mt"} or \code{"mcauchy"} distribution, treatment and independent contrasts a univariate prior. A point at zero, a flat prior and \code{prior_regularized()} are available for all contrasts. \code{prior_R2()} is as well, except for terms whose columns add up to a constant, such as the main effect of a factor with independent contrasts. \code{prior_ordered()} sets cumulative contrasts. Other priors are refused. One prior for all moderators follows the same rule. If it is a \code{prior_factor()}, the coefficient of a numeric moderator has its univariate form, and a moderator with several numeric columns such as \code{poly(x, 2)} needs a prior of its own for \code{"mt"} and \code{"mcauchy"}. An interaction with a factor that has mean-difference or orthonormal contrasts needs a multivariate prior as well. The prior of an interaction does not change a contrast.
Model-averaged scalar effects and heterogeneity accept lists of alternative
laws with relative prior weights. The indicator records the selected law,
while the inclusion probability sums the mass over all alternatives.
In model averaging, \code{NULL} or \code{FALSE} as the prior of a moderator leaves only its null law.

With \code{prior_mods = prior_R2()}, \code{prior_heterogeneity} is the prior of the total heterogeneity, and the moderators and the random effects divide its variance. By default the share of the moderators has a uniform prior, and so does its division between them. \code{tau} is the remaining heterogeneity, and \code{\link{summary_R2}()} shows the division. In model averaging every moderator is included with probability one half given heterogeneity, or as stated by \code{prior_R2(inclusion = list(x = 0.3))}. A single prior such as \code{prior_R2(inclusion = prior("beta", list(1, 1)))} is the inclusion rate of all moderators. Zero total heterogeneity leaves no effects of moderators. The random effects absorb the share of an excluded moderator, so that the total keeps its prior. With \code{gate_action = "redistribute"} the other moderators divide it. With \code{gate_action = "remove"} it leaves the model, and \code{prior_heterogeneity} is the prior of the total with all moderators. The variance of the random effects is their marginal variance, averaged over the estimates. It is \eqn{\tau^2}{tau^2} unless it differs between the estimates, as with a scale regression, random slopes or separate SDs of levels. Then \code{tau} keeps its meaning, and its prior follows from those of the total and of the other parameters. Random effects with inclusion probabilities count as included. Separate priors of random-effect SDs do not support this division. With a scale regression, \code{prior_scale = list(intercept = )} is the prior of the total as well. The total needs a continuous prior or a mixture of them, and the share a single continuous prior. A value of zero of a coefficient or of \code{tau} has no point test, because a zero can come from the total, from the share of this part or from the direction of several coefficients. Use the inclusion Bayes factors of the model-averaged functions. The total and the share have tests at zero if their prior density there is finite and positive and zero is not a point mass of the tested prior. The prior density of the share can be infinite at zero if moderators can be excluded. \code{\link{hypothesis}()} and the plots know them as \code{total_heterogeneity} and \code{R2}.

Model-averaged functions refuse mixture and spike-and-slab priors, because their inclusion Bayes factors
and conditional estimates need separate alternative and null priors.
The remaining functions accept \code{\link[BayesTools]{prior_mixture}} and
\code{\link[BayesTools]{prior_spike_and_slab}} as a single prior. If it has a point at zero,
\code{summary()} shows the inclusion of the parameter next to its estimate, which
averages over the point, as all other results do. A moderator term has one inclusion for all its coefficients.
With a scale regression, a point at zero in the heterogeneity prior stands for no heterogeneity at any value of the scale predictors.
The model-averaged functions include this point by default, also with \code{scale}. A prior of the intercept stated in \code{prior_scale} is
used as it is, without an added point, and cannot be combined with \code{prior_heterogeneity_null}. With a list of scale formulas
this holds for each stated intercept, but a stated \code{prior_heterogeneity_null} adds its point to the heterogeneity of every random effect, also next to a stated intercept.
A point at zero cannot be combined with inclusion probabilities in \code{random_variance_allocation()},
nor used for a moderator that supplies the SD of the random effects.}
\item{prior_effect_null, prior_heterogeneity_null, prior_mods_null}{Corresponding null laws for averaging. Defaults to a point at zero.}
\item{prior_bias}{One or more bias mechanisms appropriate to the model.}
\item{prior_bias_null}{Null bias mechanism, by default no adjustment.}
\item{standardize_continuous_predictors}{Center and scale numeric moderators in the fitted design.}
\item{set_contrast_factor_predictors}{Contrast of factor predictors in \code{mods}, \code{scale} and \code{random}:
\code{"treatment"} for differences from the reference level, \code{"meandif"} or \code{"orthonormal"} for deviations from the average of the
levels, or \code{"independent"} for a coefficient of every level. Use one value for all factors or a vector with one for each,
such as \code{c(f = "meandif", h = "treatment")}. A factor has one contrast in all terms of a formula. A prior of its main effect
that has a contrast, such as \code{prior_factor(contrast = "independent")} or \code{prior_ordered()}, sets it.}
\item{formula_parsing}{Columns of factors with treatment contrasts in \code{mods}, \code{scale} and \code{random}. With
\code{"declared"} (the default) a term has the same columns whichever other terms the formula has, and a term that the formula
leaves out is zero. In \code{~ f:x}, the slope of \code{x} is then zero in the reference level of \code{f}. With \code{"R"} the columns are those of
\code{\link[stats]{model.matrix}}: a term whose lower-order term is left out has one coefficient for every level, as with
independent contrasts, so that \code{~ 0 + f} has a mean and \code{~ f:x} a slope for every level. The other contrasts have the same columns
with both settings. With mean-difference contrasts, \code{~ 0 + f} fixes the average of the levels at zero. Use independent contrasts for
separate means of the levels. Logical predictors are factors with the levels \code{FALSE} and \code{TRUE}.

A message of class \code{RoBMA_formula_restriction} names the coefficients and correlations that a formula fixes at zero, and the
value of the predictors at which they are zero. Continuous predictors are centered by default, so \code{~ x:z} without \code{x} and \code{z}
fixes their effects at zero at the means of the predictors. The estimates in original units have rows for these terms. Use
\code{standardize_continuous_predictors = FALSE} to fix them at zero of the predictors, as \code{lm()} does.

Scale formulas always have an intercept. For a separate SD of every level use \code{random = ~ diag(f | study)}.}
\item{prior_unit_information_sd}{Scale of a single observation for the prior defaults.}
\item{rescale_priors}{Multiplier for the scale of default and explicit effect, moderator and heterogeneity priors, including null priors. Point values, bias mechanisms and the SD priors stated in \code{prior_random()} retain their declared units.}
\item{prior_informed_field, prior_informed_subfield}{Medical prior field and calibration subgroup.}
\item{effect_direction}{Positive, negative or detect from the sign of the median effect.}
\item{bias_exempt}{Logical vector of rows whose reporting did not depend on significance.}
\item{steps}{One-sided p-value cuts for a selection model.}
\item{model_type}{PSMA for the combined ensemble, PP for regression adjustments, 2w for the two two-sided selection mechanisms or 6w for all six selection mechanisms.}
\item{selection, selection_control}{Selection source roles, publication rule and numerical controls. Explicit weight-function priors carry their own declaration in the \code{model} argument of \code{\link{prior_weightfunction}}, and a \code{selection} other than the default must agree with it. Best selection uses the smallest eligible p-value within a publication.
A retained membership intercept can use \code{parameterization = "mean_centered"}
in \code{random_block()} when it has a matching location intercept and a
strictly positive SD in every model. Its standardized innovation remains
available to likelihood and evidence calculations. Integrated random
effects have no sampled group means. For those sources omit the override
or use \code{"centered"} or \code{"noncentered"}.}
\item{sample, burnin, adapt, chains, thin}{Retained draws, burn-in draws, adaptation draws, number of chains and thinning.}
\item{parallel, autofit, autofit_control}{Run chains in parallel threads, extend sampling on failed convergence checks and specify the extension limits.}
\item{convergence_checks}{Thresholds supplied by \code{set_convergence_checks()}.}
\item{max_Rhat, min_ESS, max_error, max_SD_error}{Maximum scale reduction statistic, minimum effective sample size, maximum absolute and relative Monte Carlo error. NULL disables the corresponding check.}
\item{check_indicators, monitor, allow_not_assessable}{Check gates, select coordinates or tolerate unavailable diagnostics.}
\item{seed}{Optional integer seed.}
\item{silent}{Suppress sampler progress.}
\item{...}{Use only_data or only_priors to inspect the request, or cores to limit the number of threads.
When predictor tables share a name with different values, the flat
\code{only_data} result gives precedence to outcome fields, then moderators.
A warning identifies conflicts. Inspect the \code{predictor_inputs} attribute
for the retained columns by role, including each scale component.}
}
\value{A fitted analysis, prepared data, prior-only record or a list of convergence checks.}
\examples{
fit <- brma(yi = c(.1,.2,-.1,.4), sei = rep(.2,4), measure = "SMD", seed = 41)
coef(fit)
}
