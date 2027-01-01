\name{priors}
\alias{prior}
\alias{prior_factor}
\alias{prior_none}
\alias{prior_jeffreys}
\alias{prior_PET}
\alias{prior_PEESE}
\alias{prior_weightfunction}
\alias{wf_fixed}
\alias{wf_cumulative}
\title{Declare prior laws and selection mechanisms}
\description{Use the same law constructors as BayesTools. Cumulative weights are successive tail sums of Dirichlet probabilities. A standalone two-sided model reports its local bins.}
\usage{
prior(distribution, parameters, truncation = list(lower = -Inf, upper = Inf),
    prior_weights = 1)

prior_factor(distribution, parameters, truncation = list(lower = -Inf, upper = Inf),
    prior_weights = 1, contrast = "meandif")

prior_none(prior_weights = 1)

prior_jeffreys(type = c("location", "scale", "gamma_shape"))

prior_PET(distribution, parameters, truncation = list(lower = 0, upper = Inf), prior_weights = 1)

prior_PEESE(distribution, parameters, truncation = list(lower = 0, upper = Inf), prior_weights = 1)

prior_weightfunction(side = "one-sided", steps = c(0.025, 0.05), weights = wf_cumulative(),
    reference = "most_significant", prior_weights = 1, model = selection_model())

wf_fixed(omega)

wf_cumulative(alpha = NULL)
}
\arguments{
\item{distribution}{Name of the distribution. In \code{prior_factor()}, mean-difference and orthonormal contrasts need \code{"mnormal"}, \code{"mt"}, \code{"mcauchy"}, \code{"point"} or \code{"flat"}, and treatment and independent contrasts a univariate distribution. See \code{\link[BayesTools:prior_factor]{BayesTools::prior_factor()}}.}
\item{parameters}{Law parameters in the order used by BayesTools.}
\item{truncation}{Named or positional lower and upper support limits.}
\item{prior_weights}{Positive relative prior model mass.}
\item{contrast}{Coding for a factor term.}
\item{side}{One-sided or two-sided selection.}
\item{steps}{Increasing p-value cuts inside (0, 1).}
\item{weights}{A fixed, cumulative or independent specification of relative
publication weights. Use \code{\link{wf_independent}()} for independent
priors on the weight or log-weight scale.}
\item{reference}{The most significant interval has weight one.}
\item{type}{\code{"location"} for the effect and the moderators and \code{"scale"} for the heterogeneity.}
\item{omega}{Nonnegative publication weights.}
\item{alpha}{Positive Dirichlet concentrations.}
\item{model}{Selection assumptions from selection_model().}
}
\value{A prior law, a bias mechanism or a weight specification.}
\section{Jeffreys priors}{
\code{prior_jeffreys()} declares the Jeffreys prior of one parameter given the others, which is
improper. It is available in models of normal estimates for parameters that are always in the model.
\code{prior_effect = prior_jeffreys("location")} and \code{prior_mods = prior_jeffreys("location")} are
flat. \code{prior_heterogeneity = prior_jeffreys("scale")} is the Jeffreys prior of the
heterogeneity \eqn{\tau} with the known sampling variances \eqn{v_i},
\deqn{p(\tau) \propto \sqrt{\sum_i \left(\frac{\tau}{v_i + \tau^2}\right)^2}.}{p(tau) = sqrt(sum((tau / (v_i + tau^2))^2)).}
It goes to zero at \eqn{\tau = 0} and approaches \eqn{1 / \tau} for a large \eqn{\tau}. The prior
\eqn{1 / \tau} itself would give an improper posterior. With clusters, a model of the scale or
correlated estimates, the prior is
\eqn{\sqrt{\mathrm{tr}[(M^{-1} T)^2] / r} / \tau}{sqrt(tr((M^-1 T)^2) / r) / tau}, where \eqn{T} is the covariance of
the random effects with the rank \eqn{r} and \eqn{M} adds the sampling covariance. It is conditional on the allocation of
the heterogeneity, the correlations and the coefficients of the scale, whose priors must be proper.
In a scale model, it is the prior of the heterogeneity at the intercept.

Models of publication bias use the same priors, which are the Jeffreys priors of the
model before the selection of the estimates. They are not the exact Jeffreys priors of the
selection model itself, which depend on the effect and on the publication weights.

Binomial and Poisson models, separate SDs of random effects, a heterogeneity with likelihood weights
and models with an improper posterior are refused with an error of class
\code{RoBMA_improper_prior}. \code{\link{prior_random}()} does not accept a Jeffreys prior of its SD.
Set it with \code{prior_heterogeneity} and use the default priors of the correlations and shares.
With the default \code{selection_model()} and a Jeffreys prior of the heterogeneity, the posterior is improper if
\itemize{
  \item flat effects fit all estimates for any heterogeneity, such as flat moderators that fit the mean of every cluster
    if all of the heterogeneity is between clusters,
  \item the effect is flat, all estimates are significant, each has its own random effect and one-sided selection with \code{wf_fixed()} gives the least significant
    interval a weight of zero,
  \item the effect is flat, each estimate has its own random effect, all estimates are in an interval of p-values between two values of the estimate, such as the nonsignificant
    interval of two-sided selection, and \code{wf_independent()} has a half-Cauchy prior, or
  \item flat moderators fit the estimates with the largest heterogeneity and a slope of the scale has a Cauchy prior.
}
With flat effects, likelihood weights need a sum above the number of flat effects minus the tail index of the prior of the
heterogeneity, which is one for a half-Cauchy prior and infinite for a half-normal prior. Selection models that condition on all
random effects do not need this sum.
Other models with such priors give a warning of class \code{RoBMA_improper_warning} if the posterior is not known to be proper.
Normal, bounded and beta priors of the publication weights and normal priors of the slopes do not need this check.

The constant of an improper prior is arbitrary, which has two consequences. A parameter with a
Jeffreys prior cannot be tested: \code{\link{hypothesis}()} refuses it, and it cannot have a null prior
in a model-averaged analysis, so that it has no inclusion Bayes factor. \code{\link{bf}()} and
\code{\link{post_prob}()} refuse models that do not have the same improper priors of the same parameters,
with flat moderators in the same units and coding. Models that share these priors can be compared, and
parameters with proper priors can be tested. The exception are point hypotheses with a Jeffreys prior of
the heterogeneity at a limit of an allocation, a multiplier or a correlation of the random effects or of its prior, such as an
allocation of one: fit the model without this part instead. A zero correlation can be tested, and so can a share of zero or one
of two random intercepts, as in \code{~ 1 | study/es}, if the covariance of the other one has the same rank as the one of both. This is the case
if it is independent and differs between all estimates. A point hypothesis on the slopes of the
scale is refused if the estimates do not inform the heterogeneity under it.
The value of \code{\link{logml}()}
includes the arbitrary constant. Compare the fitted models, not these values.
}
