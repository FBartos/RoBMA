\name{as_draws_matrix}
\alias{as_draws}
\alias{as_draws.brma}
\alias{as_draws.brma_samples}
\alias{as_draws_array}
\alias{as_draws_array.brma}
\alias{as_draws_array.brma_samples}
\alias{as_draws_matrix}
\alias{as_draws_matrix.brma}
\alias{as_draws_matrix.brma_samples}
\alias{as_draws_list}
\alias{as_draws_list.brma}
\alias{as_draws_list.brma_samples}
\alias{as_draws_df}
\alias{as_draws_df.brma}
\alias{as_draws_df.brma_samples}
\alias{as_draws_rvars}
\alias{as_draws_rvars.brma}
\alias{as_draws_rvars.brma_samples}
\title{Access posterior draws}
\description{Random component switches are Bernoulli indicators (zero or one).
Internal allocation sticks and partial correlations require include_auxiliary.
For an independent Gaussian intercept block with diagonal sampling covariance,
the standardized group effects are actual conditional Normal draws retained
with the same posterior row. Their conditional law includes all observed rows
of that group. They are integrated out in the marginal likelihood.
For two multivariate variance components the latent allocation rho is missing
where its parent variance is absent or a switch disables a component. Use the
component variance proportions for the allocation after switching. Scalar prior mixtures use branch indices starting at one. The
coefficients of a factor have separate branches, and the indicator of the factor records its inclusion. When a scale-regression intercept is excluded its logarithm is missing.
The posterior generics operate on analyses and predictions. They preserve
the declared parameter order, observed model indicators and chain order.
}
\usage{
as_draws(x, ...)
as_draws_array(x, ...)
as_draws_matrix(x, ...)
as_draws_list(x, ...)
as_draws_df(x, ...)
as_draws_rvars(x, ...)
\method{as_draws}{brma}(x, include_auxiliary = FALSE,
  standardized_coefficients = FALSE, conditional = FALSE, ...)
\method{as_draws_array}{brma}(x, include_auxiliary = FALSE,
  standardized_coefficients = FALSE, conditional = FALSE, ...)
\method{as_draws_matrix}{brma}(x, include_auxiliary = FALSE,
  standardized_coefficients = FALSE, conditional = FALSE, ...)
\method{as_draws_list}{brma}(x, include_auxiliary = FALSE,
  standardized_coefficients = FALSE, conditional = FALSE, ...)
\method{as_draws_df}{brma}(x, include_auxiliary = FALSE,
  standardized_coefficients = FALSE, conditional = FALSE, ...)
\method{as_draws_rvars}{brma}(x, include_auxiliary = FALSE,
  standardized_coefficients = FALSE, conditional = FALSE, ...)
\method{as_draws}{brma_samples}(x, ...)
\method{as_draws_array}{brma_samples}(x, ...)
\method{as_draws_matrix}{brma_samples}(x, ...)
\method{as_draws_list}{brma_samples}(x, ...)
\method{as_draws_df}{brma_samples}(x, ...)
\method{as_draws_rvars}{brma_samples}(x, ...)
}
\arguments{
\item{x}{A fitted analysis or posterior prediction. Other objects dispatch
to their registered \pkg{posterior} methods.}
\item{include_auxiliary}{Include available auxiliary coordinates from the
fitted layout. Model inclusion indicators are retained in both modes.}
\item{standardized_coefficients}{Return the coefficients of the fitted,
standardized predictors. The default, \code{FALSE}, returns coefficients in
the original units of the predictors, as \code{summary()} does. Standard
deviations with a scale formula are those at the intercept of the same
scale.}
\item{conditional}{Set the draws of each coefficient, standard deviation,
correlation, variance share and bias parameter to \code{NA} where its term is
not included, as summarized by \code{summary(x, conditional = TRUE)}. The
chains keep their length. Model inclusion indicators and the sampled
coordinates that \code{include_auxiliary = TRUE} adds stay complete.
Available for model-averaged analyses.}
\item{...}{Additional arguments passed to the corresponding
\pkg{posterior} conversion.}
}
\details{
Chain-major storage places all iterations of one chain before those of
the next. The array axes are iteration, chain and variable.
Conditioning on a subset of iterations produces a single pooled chain for
prediction draws. A pooled chain does not provide between-chain diagnostics.
When centered predictors imply an intercept that the formula omits, the draws
in original units include it as \code{mu_intercept}. When a
model has no coefficients in original units, the fitted ones are returned with
a warning.
Ordered predictors expose signed totals on the requested scale and the sampled
simplex shares of the fitted scale. In an interaction with a centered predictor,
the shares do not divide the total in original units. Shares remain defined when
the total is zero. Fixed allocations
do not create sampled shares. Use \code{include_auxiliary = TRUE} to retain
the underlying increments and monitored coordinates.
With a scale formula, the standard deviations, variances and variance shares
of formula random effects are those at the scale intercept, as in
\code{\link{summary_heterogeneity}}. Use \code{\link{pooled_heterogeneity}}
for the average over the sample.
Correlation and variance-share columns for formula random effects can
contain \code{NA} when the relevant variance is zero. Summarize them on
defined rows. A continuous random slope exposes its variance share by
default. Indexed levels expose variance multipliers. Auxiliary exports
add the remaining shares, multipliers, absolute variances, and sampled
latent coordinates when present. Integrating out a latent effect does
not create a posterior monitor for it. To obtain fitted conditional draws
use \code{predict(type = "estimate", conditioning_depth = "estimate")}.
Use \code{as_draws_rvars()} to group indexed variables into
random vectors. Named level allocations remain separate scalar variables.
}
\value{
A \pkg{posterior} draws object in the requested format.
\code{as_draws()} returns a \code{draws_array} for an analysis and a
\code{draws_matrix} for a prediction.
}
\seealso{\code{\link[posterior]{draws}}, \code{\link{brma_samples}}}
