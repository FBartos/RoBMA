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
Bridge sampling uses \code{BayesTools::bt_bridge()} on the continuous
coordinates of a single fitted model.
Posterior draws are split within chains. Point priors remain at their
declared values and deterministic reported coordinates are reconstructed.
Cumulative selection weights use independent ratios of successive
Dirichlet tail sums. Independent weights use the prior's declared scale,
including log weights when specified. For count models the bridge includes all
declared auxiliary effects and their densities. Gaussian cluster effects
are integrated analytically, including differing study scales and
likelihood powers. Selection models retain their conditioning effects.
Correlated Gaussian observations contribute their full joint likelihood.
Fully fixed models have an exact likelihood and no bridge object. The
resolved model must have no inclusion gates and at most one publication
mechanism. This also permits \code{BMA()} and \code{RoBMA()} fits where
the null components have been explicitly removed.
Proposal simulation uses the seed recorded at fitting, restoring the
caller's random-number state after a seeded call. With a null fit seed it
uses the current random stream. A finite estimate at the iteration
limit can remain available with a \code{BayesTools_marglik_iteration_limit}
warning. A non-finite result raises \code{RoBMA_marglik_repetition_failure}
and a rank-deficient proposal raises \code{RoBMA_marglik_rank_deficiency}.

For independent normal observations, deterministic quadrature supports
independent untruncated Gaussian or constant location coefficients and a
single heterogeneity scale. Numeric prior multipliers rescale the design
columns. Use a bridge for stochastic multipliers. The coefficient integral is Gaussian. The
scale integral uses the normalized prior over its entire nonnegative
support, including exact zero under a point prior. The integration mesh
spans the prior quantiles and data scales, with additional intervals
around concentrated priors and across wide ranges. Each interval uses
relative tolerance \eqn{10^{-8}}. An aggregate estimated relative error
above \eqn{10^{-6}} causes a refusal. In eligible model averages, all
combinations of up to eight gates contribute according to their prior
probabilities. Each gate contributes once for its entire coefficient group.

For cluster deletion in a selection model, random effects declared as
conditions remain fixed at each draw. In particular, the default product
rule retains the shared cluster effect and sums normalized row scores
with their observation powers. Random effects declared for integration
enter the joint covariance before publication. A best-rule event crossing
the deletion boundary retains the observed ranks outside the cluster.
For conditioned sampling errors, deletion removes those belonging to the
deleted cluster. The calculation averages reciprocal normalizers under
the Gaussian error law given the outcomes. For partial events it also
integrates the retained event probability over fresh deleted errors.
For partial best-rule events, the integration intervals split around each
publication threshold. Scalar and bivariate integrals use adaptive and
product quadrature, respectively. Higher-dimensional or unresolved
integrals use shifted Halton points under the fitted selection budget,
with exact probability corrections for extra sampling near transitions.
The score checks relative error across shifts and successive estimates
against \code{relative_tolerance}. This diagnostic estimates numerical
uncertainty. Unresolved scores raise a
\code{RoBMA_cluster_integration_error} or
\code{RoBMA_selection_integration_error}.

For count-model deletion scores, both arms share one midpoint. Point
midpoints, untruncated binomial beta laws and untruncated Poisson normal
log-rate laws use adaptive quadrature. Other midpoint laws use
Gauss-Legendre integration on their normalized prior-CDF scale, with a
second endpoint-focused rule for gamma, lognormal and inverse-gamma
priors if needed. The last two refinements must each change the log
score by at most \code{1e-6}. An unresolved grid raises
\code{RoBMA_glmm_grid_nonconvergence}, also a
\code{RoBMA_glmm_numerical_error}. Automatic predictive checks can
leave these results unavailable while retaining the fitted model.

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
\pkg{BayesTools} bridge record. Its \code{logml} and \code{niter}
fields give one log estimate and iteration count per repetition. The
\code{diagnostics} data frame contains the corresponding convergence
and Monte Carlo summaries. Use
\code{BayesTools::bt_bridge_error_measures(bridge_sampler(object))}
to inspect estimated uncertainty. The normal method reports a coefficient
of variation. The warp3 method reports a Monte Carlo standard error on
the log scale and leaves the coefficient of variation missing. For a fixed or deterministically
integrated fit, use \code{logml()} directly. \code{loo()} and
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
BayesTools::bt_bridge_error_measures(bridge_sampler(scored))
loo(scored)
waic(scored)
}
}
