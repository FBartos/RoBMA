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
\code{silent} controls fitting progress. \code{max_cores} limits parallel
analysis. \code{native_threads} accepts one or the default \code{NA}.
Automatic LOO, WAIC and marginal likelihood evaluation is requested through
\code{autocompute.loo}, \code{autocompute.waic} and \code{autocompute.marglik}.
Default prior scales and concentrations can be modified through the
\code{default_UISD}, \code{default_lograte} and \code{default_bias} settings.
Changing unavailable backend or informed-prior settings raises a typed error.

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
