\name{add_marglik}
\alias{add_marglik}
\alias{add_marglik.brma}
\alias{logml}
\alias{logml.brma}
\alias{bridge_sampler}
\alias{bridge_sampler.brma}
\alias{add_loo}
\alias{add_loo.brma}
\alias{add_waic}
\alias{add_waic.brma}
\alias{loo}
\alias{loo.brma}
\alias{waic}
\alias{waic.brma}
\alias{loo_weights}
\alias{loo_weights.brma}
\alias{check_loo}
\alias{check_loo.brma}
\title{Joint marginal likelihood and predictive scores}
\description{
Evaluate marginal evidence for a fitted model or compute leave-one-out
cross-validation and the widely applicable information criterion (WAIC).
The joint evidence integrates the fitted density against its priors.
The predictive criteria use the deletion targets of \code{\link{log_lik}()}.
}
\usage{
add_marglik(object, ...)

\method{add_marglik}{brma}(object, parallel = NULL, cores = NULL,
  repetitions = 1L, method = c("normal", "warp3"), maxiter = 10000L,
  silent = TRUE, ...)

logml(x, ...)

\method{logml}{brma}(x, ...)

bridge_sampler(samples, ...)

\method{bridge_sampler}{brma}(samples, ...)

add_loo(object, ...)

\method{add_loo}{brma}(object, unit = "estimate", r_eff = NULL,
  parallel = FALSE, ...)

add_waic(object, ...)

\method{add_waic}{brma}(object, unit = "estimate", ...)

\method{loo}{brma}(x, unit = "estimate", ...)

\method{waic}{brma}(x, unit = "estimate", ...)

loo_weights(object, ...)

\method{loo_weights}{brma}(object, unit = "estimate", ...)

check_loo(object, ...)

\method{check_loo}{brma}(object, unit = "estimate", ...)
}
\arguments{
  \item{object, x, samples}{A current fitted analysis.}
  \item{unit}{Use \code{"estimate"} for one effect or pair of counts at
    a time, or \code{"cluster"} to delete a declared cluster.}
  \item{r_eff}{One positive relative efficiency or one value per deletion
    unit. The default uses the likelihood draws within the fitted chains.
    A constant likelihood has exact uniform importance weights.}
  \item{parallel}{Logical. Enable parallel evaluation.}
  \item{cores}{Positive number of workers to request for bridge sampling
    when parallel evaluation is enabled.}
  \item{repetitions}{Number of independent sets of bridge proposals.}
  \item{method}{Use \code{"normal"} for a Gaussian bridge proposal or
    \code{"warp3"} for the warp transformation. Explicit
    \code{"quadrature"} selects deterministic Gaussian integration.}
  \item{maxiter}{Maximum iterations per bridge.}
  \item{silent}{Suppress bridge progress output.}
  \item{...}{Arguments passed to methods. For \code{loo()}, supplying
    \code{r_eff} or \code{parallel} requests a fresh computation.}
}
\details{
Bridge sampling uses continuous coordinates from a single fitted model.
Posterior draws are split within chains. Point priors remain at their
declared values and deterministic reported coordinates are reconstructed.
Cumulative selection weights use independent ratios of successive
Dirichlet tail sums. Independent weights use the prior's declared scale,
including log weights when specified. For count and cluster models the
bridge includes all declared auxiliary effects and their densities.
Correlated Gaussian observations contribute their full joint likelihood.
Fully fixed models have an exact likelihood and no bridge object. The
resolved model must have no inclusion gates and at most one publication
mechanism. This also permits \code{BMA()} and \code{RoBMA()} fits where
the null components have been explicitly removed.
Set a random seed before calling \code{add_marglik()} for reproducible
proposal simulation.

For independent normal observations, deterministic quadrature supports
independent untruncated Gaussian or constant location coefficients and a
single heterogeneity scale. The coefficient integral is Gaussian. The
scale integral uses the normalized prior over its entire nonnegative
support, including exact zero under a point prior. The integration mesh
spans the prior quantiles and data scales, with additional intervals
around concentrated priors and across wide ranges. Each interval uses
relative tolerance \eqn{10^{-8}}. An aggregate estimated relative error
above \eqn{10^{-6}} causes a refusal. In eligible model averages, all
combinations of up to eight gates contribute according to their prior
probabilities. Each gate contributes once for its entire coefficient group.

When no evidence is stored, \code{logml()} attempts this deterministic
calculation. Use \code{add_marglik()} before evidence comparisons.
LOO and WAIC are computed on demand unless the requested unit has
already been stored. Updating an analysis recomputes stored results
under their recorded settings or drops them, according to \code{recompute}.
}
\value{
Each \code{add_*} function returns an analysis with the new result attached.
\code{logml()} returns a natural log marginal likelihood, using the median
of repeated log estimates. \code{bridge_sampler()} extracts the stored
\pkg{bridgesampling} bridge or bridge list. \code{loo()} and
\code{waic()} return \pkg{loo} results with target metadata.
\code{loo_weights()} returns a draw-by-unit matrix of normalized PSIS weights.
\code{check_loo()} returns invisible \code{NULL} and warns for problematic
Pareto diagnostics.
}
\examples{
\dontrun{
fit <- brma(yi = c(.1, -.2, .3), sei = rep(.2, 3),
            measure = "SMD", seed = 12L)
set.seed(12L)
scored <- add_marglik(add_waic(add_loo(fit)))
logml(scored)
loo(scored)
waic(scored)
}
}
