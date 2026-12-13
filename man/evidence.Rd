\name{add_marglik}
\alias{add_marglik}
\alias{add_marglik.brma}
\alias{logml}
\alias{logml.brma}
\alias{add_loo}
\alias{add_loo.brma}
\alias{loo}
\alias{loo.brma}
\alias{waic}
\alias{waic.brma}
\title{Marginal likelihood and predictive comparison}
\usage{
add_marglik(object, ...)

\method{add_marglik}{brma}(object, parallel = NULL, cores = NULL,
  repetitions = 1L, method = "quadrature", maxiter = NULL,
  silent = TRUE, ...)

logml(x, ...)

\method{logml}{brma}(x, ...)

add_loo(object, ...)

\method{add_loo}{brma}(object, unit = "estimate", r_eff = NULL,
  parallel = FALSE, ...)

\method{loo}{brma}(x, unit = "estimate", ...)

\method{waic}{brma}(x, unit = "estimate", ...)
}
\arguments{
  \item{object, x}{A fitted meta-analysis.}
  \item{unit}{The predictive unit. Only \code{"estimate"} is available.}
  \item{r_eff}{Optional positive relative efficiency, either one number or
    one per estimate. By default this is estimated from the likelihood draws
    within the fitted chains. Constant likelihood columns use one.}
  \item{parallel}{Only serial evaluation is available.}
  \item{cores, repetitions, maxiter}{Bridge-sampling controls. Only the
    indicated defaults are supported by deterministic integration.}
  \item{method}{Use \code{"quadrature"} for deterministic integration.}
  \item{silent}{Logical. The calculation produces no progress messages.}
  \item{...}{Arguments passed to methods. For \code{loo()}, supplying
    \code{r_eff} or \code{parallel} requests a fresh computation.}
}
\description{
Evaluate a model's log marginal likelihood, Pareto-smoothed leave-one-out
cross-validation or widely applicable information criterion (WAIC).
}
\details{
For normal outcomes without publication bias, each location coefficient
must have an independent untruncated normal or point prior conditional on
the model. The coefficient integral is Gaussian. The remaining integral
over heterogeneity uses the normalized prior on its full nonnegative
support. A point prior fixes heterogeneity exactly, including at zero.
Numerical quadrature splits at prior and observation scales, requests a
relative tolerance of \eqn{10^{-8}} on each interval and rejects a total
estimated relative integration error above \eqn{10^{-6}}.

In a model average, all combinations of up to eight inclusion gates
contribute according to their prior probabilities. A gate shared by several
factor coefficients contributes one inclusion probability. Joint densities
for each model use the fitted design and sampling variances.

Predictive comparison uses the per-estimate marginal log likelihood returned
by \code{log_lik()}. The \pkg{loo} package computes the scores and their
diagnostics. The methods preserve its warnings.
}
\value{
\code{add_marglik()} and \code{add_loo()} return a new analysis with the
computed result stored. \code{logml()} returns one natural log marginal
likelihood. \code{loo()} and \code{waic()} return the corresponding
\pkg{loo} result objects. A stored result is reused when available and
no new controls are supplied.
}
\examples{
\dontrun{
fit <- brma(yi = c(.1, -.2, .3), sei = rep(.2, 3),
            measure = "SMD", seed = 12L)
scored <- add_marglik(add_loo(fit))
logml(scored)
loo(scored)
waic(scored)
}
}
