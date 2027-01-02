\name{RoBMA.options}
\alias{RoBMA.options}
\alias{RoBMA.get_option}
\alias{estimate_unit_information_sd}
\alias{contr.meandif}
\alias{contr.orthonormal}
\alias{contr.independent}
\title{Session defaults, prior scaling and contrast matrices}
\description{
Get or change defaults used by new analyses. Estimate the scale for generic
effect sizes or recover the factor coding used for a fitted design.
}
\usage{
RoBMA.options(...)
RoBMA.get_option(name)
estimate_unit_information_sd(sei, ni)
contr.meandif(n, contrasts = TRUE)
contr.orthonormal(n, contrasts = TRUE)
contr.independent(n, contrasts = TRUE)
}
\arguments{
\item{...}{Named option values. Use unique, exact names from \code{RoBMA.options()}.}
\item{name}{A public option name.}
\item{sei, ni}{Equally long vectors of positive finite standard errors and sample sizes.}
\item{n}{An integer level count or a vector of levels.}
\item{contrasts}{Whether to use the requested contrast. False gives an identity matrix.}
}
\details{
A call validates all supplied options before changing session defaults.
\code{silent} controls fitting progress. Parallel
chains run in threads, so \code{jags.worker_output} has no effect anymore.
\code{selection.cache_retain} stores compatible exact normalizers with
the fit for subsequent extension. See \code{\link{selection_cache_info}}. \code{max_cores} limits parallel
analysis. \code{native_threads} limits simultaneous posterior rows in
compiled dependent selection batches. The default \code{NA} uses one
thread unless fitting was parallel, in which case it follows \code{max_cores}.
The historical \code{cluster_likelihood.n_gamma} accepts integers from three
upward. Gaussian cluster densities use the closed form.
Automatic LOO, WAIC and marginal likelihood evaluation is requested through
\code{autocompute.loo}, \code{autocompute.waic} and \code{autocompute.marglik}.
Default prior scales and concentrations can be modified through the
\code{default_UISD}, \code{default_lograte} and \code{default_bias} settings.
\code{default_density_method.hypothesis} is the density estimator of
\code{\link{hypothesis}()} and of the Bayes factors of
\code{\link{marginal_means}()}, \code{"qCMDE"} (default), \code{"KDE"},
\code{"IWMDE"} or \code{"normal"}. \code{default_density_method.plot} is the
estimator of posterior densities in plots, \code{"KDE"} (default),
\code{"qCMDE"} or \code{"IWMDE"}. The argument \code{density_method} of a
function, or in \code{hypothesis_control} of \code{marginal_means()}, takes precedence.
The \code{default_informed_priors.mods} and \code{default_informed_priors.scale}
settings control the moderator multiplier and scale slope SD with informed priors.
The options below are captured in the compiled model and persist on
extension. Inspect actual assignments via \code{\link{selection_sampler_info}}.

\code{selection.sampler = "jags.default"} uses stock JAGS without
specialized declarations. The \code{"slice"} policy enables prior refreshes
for dormant coordinates (\code{sampler.gates}) and directional slice
updates for groups (\code{sampler.blocks}). The default \code{"slice.coarse"}
also allows joint updates and Metropolis-corrected proposals for dependent
selection likelihoods. Independent selection rows use exact updates.
The values \code{"default"} and \code{"coarse_corrected"} are deprecated
aliases for \code{"jags.default"} and \code{"slice.coarse"}.

For a proposal only, \code{selection.coarse_grid} controls the mean,
variance and log weight spacings, in units of the largest sampling SE,
its square and natural log units. Zero retains the original coordinate.
\code{selection.coarse_max_rules} limits the candidate quadrature rules.
An unresolved proposal can use a unit normalizer. Each proposal is corrected
against the declared full target.

With product selection, a block of five to eight estimates with dense
sampling covariance and at most diagonal integrated heterogeneity can
enable auxiliary draws for corrections. In such fits, dense blocks of
three to eight estimates can use a Gaussian moment approximation for the
proposal and auxiliary draws from the original selection model. Rank-one
and nested covariances retain their ordinary integration rules. If every
block has fewer than five estimates or any block has more than eight,
the entire fit uses ordinary integration for the correction.
Increasing the integration budget does not replace the Gaussian proposal.

A sampler with per-direction acceptance
below \code{selection.coarse_min_acceptance} after 50 corrections by integration
during adaptation uses exact updates thereafter. A proposal that attempts
auxiliary draws for any block is excluded from that count, even if a limit
on attempts leads to integration. Width and fallback adaptation stop
before burn-in. Auxiliary draws add variation to the acceptance ratio.
The low acceptance warning uses only corrections by integration, with at
least 1,000 such proposals overall or per sampler after adaptation.
Rare publication events can take longer to simulate than to integrate.
Switches between no selection and very small selection weights can be
infrequent. Inspect effective sample sizes and indicator movement with
the correction counts in \code{\link{selection_sampler_info}}.

\code{sampler.joint} accepts \code{"off"}, \code{"auto"}, \code{"bias"},
\code{"gaussian"}, \code{"location"}, \code{"clustered"} and
\code{"clustered.scale"}. Automatic assignment considers a collapsed
Gaussian block in normal models up to 800 observations, including a single
PET or PEESE model, a bias and location block for other independent
unmoderated mixtures and a location block for other grouped or moderated
analyses. In a scale regression without clusters or a bias slope, a single
location coefficient that is always included keeps its own update.
Explicit requests still require compatible sources. The Gaussian update
integrates the active slabs when drawing indicators, the bias slope, the
common SD and the variance share of clusters, the last except in averaged
regressions. A location and bias update can translate the intercept on a
branch switch. A joint scale move can rescale the standardized group
innovations inversely with the SD.
Under \code{"auto"}, some clustered and multivariate normal averages
over publication bias also update the unadjusted, PET and PEESE branches
together. The update integrates the sampled group effects before drawing
the branch, indicators, coefficients and heterogeneity. It requires the
nine-branch mixture, independent equally likely indicators, zero-centred
normal coefficient priors, a half-normal heterogeneity prior and compatible
group and variance structures. The model keeps its ordinary updates if
the sampling covariance cannot be transformed accurately, or if the
observed effects or the fitted predictors at their prior scales are too
large relative to sampling uncertainty. Sampling may take longer.
Separate variance components can also
exchange inclusion while fitting a selection model. The regular updates
remain in use across all branches.
In unweighted paired binomial and Poisson models without clusters and with
a common heterogeneity SD,
\code{"auto"} can move the study effects jointly with the SD and coefficients
that have untruncated normal priors and, if tested, a point null at zero.
In a single unweighted selection model with a scalar cluster effect and no scale
regression, joint moves can also transfer variance between the within-study
and between-study components. These moves require at least one sampler
group. Turning off \code{sampler.blocks} or \code{sampler.gates} can disable
them if no group remains.
In selection models with several sampled random effects per study, or with
crossed or correlated groups, fixed effects, their inclusion, SDs, variance
shares and correlations also move jointly with these effects, along
directions that leave the likelihood unchanged. With \code{prior_R2()} and
constant unit variance, an eligible intercept can still move against retained
effects, and a correlation that leaves the unit variance unchanged with them,
while the divided total and its shares stay fixed. A joint inclusion
prior precludes these extra moves. \code{"off"} disables them.
For moderated \code{RoBMA.mv} fits outside the simple cluster model, with
the default average over publication bias models, \code{"auto"} can
also update the intercept, moderators and their inclusion indicators
together with sampled random intercepts. This requires independent
selection rows conditional on the random effects, at most five location
coefficients with centred normal priors and independent indicators with
inclusion probability one half. The proposal keeps the selection model
fixed and uses its likelihood for the Metropolis correction.
The ordinary updates remain in use when the observed effects or combinations
of predictors at their prior scales are large relative to sampling uncertainty.
When the model allows it, the sampler also proposes a joint update of the
publication bias model, the included effects and their parameters using
normal approximations for each model. This applies to averages over bias
models for independent estimates, including \code{RoBMA.mv()} when sampling
errors, integrated random effects and publication groups leave estimates
independent. With \code{"auto"} the sampler can also propose study
effects conditionally on the new parameters for a shared random intercept
and independent sampling errors. This requires a common SD, the usual nine
bias models with five cutoffs, unweighted estimates all subject to selection
and at most 100 combinations of the bias model and inclusion indicators.
Each combination gets its own approximation. The sampler uses the full
likelihood for acceptance. Correlated sampling errors, a divided total,
priors that JAGS samples through another parameter such as the inverse gamma,
and \code{"off"} disable these jumps.
A gate move can transport its whole slab between the prior and working
conditional coordinates. The map uses the current precision, likelihood
powers and other fitted coefficients. Its determinant enters the
indicator probabilities. The full graph evaluates the target on each
side, including any selection factors. For a block with simplex weights,
a state-independent mixture of joint directions and separate updates
protects the other coordinates from short steps near the boundary.

\code{sampler.nested.weights} permits a shared mass and two independent
fractions for a compatible pair of cumulative Dirichlet weight functions.
The mass has a branch-dependent beta distribution. Its density is part of
the branch update. \code{sampler.probabilities} requests individual
indicator names, such as \code{"bias_indicator"}. These use exact finite
enumeration and are kept out of joint updates. Incompatible indicator
requests give an error.

The unit information standard deviation is
\eqn{\sqrt{\sum_i n_i / \sum_i se_i^{-2}}}.
Orthonormal contrasts use the centered Helmert basis, mean difference
contrasts give every row unit length, and independent coding uses the
identity matrix.
}
\value{
\code{RoBMA.options()} returns the updated named list invisibly.
\code{RoBMA.get_option()} returns a single option.
The scale estimate is a number. The contrast functions return numeric matrices.
}
\examples{
estimate_unit_information_sd(c(.1, .2), c(10, 25))
contr.meandif(c("A", "B", "C"))
RoBMA.get_option("silent")
RoBMA.get_option("default_density_method.hypothesis")
}
