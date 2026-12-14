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
\code{silent} controls fitting progress. Set \code{jags.worker_output}
to an existing directory's log file path to append parallel worker output.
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
The \code{default_informed_priors.mods} and \code{default_informed_priors.scale}
settings control the moderator multiplier and scale slope SD with informed priors.
The factory options in \code{RoBMA.options()} describe requested policies.
This build uses the samplers assigned by JAGS. To request those explicitly
set \code{selection.sampler = "jags.default"}, \code{sampler.joint = "off"}
and \code{sampler.gates}, \code{sampler.blocks} and \code{sampler.nested.weights}
to false. Restoring the historical policy values does not install a custom
factory. Inspect the actual assignments with \code{\link{selection_sampler_info}}.
A request for an unavailable specialized sampler setting raises a typed error.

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
}
