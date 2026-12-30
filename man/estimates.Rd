\name{pooled_effect}
\alias{pooled_effect}
\alias{pooled_effect.brma}
\alias{pooled_heterogeneity}
\alias{pooled_heterogeneity.brma}
\alias{summary_heterogeneity}
\alias{summary_heterogeneity.brma}
\alias{print.summary_heterogeneity.brma}
\alias{print.summary_heterogeneity.brma_list}
\alias{as.data.frame.summary_heterogeneity.brma}
\alias{as.data.frame.summary_heterogeneity.brma_list}
\alias{blup}
\alias{blup.brma}
\alias{ranef}
\alias{ranef.brma}
\alias{true_effects}
\alias{true_effects.brma}
\alias{fitted.brma}
\title{Fitted effects, pooled effects and heterogeneity}
\description{
Evaluate location, heterogeneity and conditional effects from a fitted
analysis. Preserve the correspondence between posterior rows and
coefficient inclusion events.
}
\usage{
\method{fitted}{brma}(object, unit = "estimate", conditioning_depth = "marginal",
  component = "location", bias_adjusted = FALSE, output_measure = NULL,
  transform = NULL, conditional = FALSE, ...)

pooled_effect(object, ...)
\method{pooled_effect}{brma}(object, bias_adjusted = TRUE, output_measure = NULL,
  transform = NULL, probs = c(.025, .5, .975), conditional = FALSE, ...)

pooled_heterogeneity(object, ...)
\method{pooled_heterogeneity}{brma}(object, probs = c(.025, .5, .975), conditional = FALSE,
  component = "all", ...)

summary_heterogeneity(object, ...)
\method{summary_heterogeneity}{brma}(object, probs = c(.025, .5, .975),
  component = "all", ...)

blup(object, ...)
\method{blup}{brma}(object, bias_adjusted = FALSE, output_measure = NULL,
  transform = NULL, probs = c(.025, .5, .975), ...)

true_effects(object, ...)
\method{true_effects}{brma}(object, bias_adjusted = FALSE, output_measure = NULL,
  transform = NULL, probs = c(.025, .5, .975), ...)

ranef(object, ...)
\method{ranef}{brma}(object, bias_adjusted = FALSE, probs = c(.025, .5, .975),
  component = "all", simplify = TRUE, expand = TRUE, ...)

\method{print}{summary_heterogeneity.brma}(x, digits = NULL, ...)
\method{print}{summary_heterogeneity.brma_list}(x, digits = NULL, ...)
\method{as.data.frame}{summary_heterogeneity.brma}(x, row.names = NULL,
  optional = FALSE, stringsAsFactors = FALSE, ...)
\method{as.data.frame}{summary_heterogeneity.brma_list}(x, row.names = NULL,
  optional = FALSE, format = c("long", "list"), stringsAsFactors = FALSE, ...)
}
\arguments{
\item{object}{A fitted meta-analysis.}
\item{unit}{Use \code{"estimate"} for one result per observed row.}
\item{conditioning_depth}{Use \code{"marginal"} for the fixed part,
\code{"cluster"} to include the cluster contribution, or
\code{"estimate"} for a conditional mean for the observed estimate.}
\item{component}{For fitted values use \code{"location"}, \code{"scale"}
or \code{"all"}. For heterogeneity select \code{"all"}, \code{"total"} or
a fitted block. For random effects request all components, their sum
(\code{"total"}), or a specific component.}
\item{bias_adjusted}{Remove the PET or PEESE contribution on the effect scale.}
\item{output_measure, transform}{Output measure and transformation for location estimates.
Transform each effect and its predictive quantiles, leaving the heterogeneity scale unchanged.}
\item{conditional}{Condition on inclusion of the location or heterogeneity
component of a model-averaged fit.}
\item{probs}{Probabilities for posterior quantiles.}
\item{simplify}{Return the sole random component directly.}
\item{expand}{Return group contributions in observation order. The default
for a fitted random formula is one contribution per observed group and
indicator combination. Use \code{TRUE} for varying slopes or scales.}
\item{x}{A heterogeneity summary.}
\item{digits}{Number of decimal places for printed values. By default, three, and Bayes factors have digits that suit their size.}
\item{row.names, optional, stringsAsFactors}{Data-frame conversion settings.}
\item{format}{One combined long data frame or a named list of tables.}
\item{...}{Method arguments. Conditional BLUP and random-effect summaries accept
\code{conditional} here.}
}
\details{
The pooled effect averages the fitted locations within a posterior draw.
Its predictive interval inverts the mixture of Normal distributions with
these locations and the corresponding arithmetic means of the study SDs.
Zero SDs contribute point masses. Under location-scale models,
\code{summary_heterogeneity()} reports the model-specification-based baseline
heterogeneity matching \code{exp(intercept)} in \code{Scale} (while
\code{pooled_heterogeneity()} reports the observed-sample average). For models
without scale predictors, \code{summary_heterogeneity()} reports the root mean
square SD and mean variance across rows.

For a random formula with heterogeneous coefficients, the default pooled
SD is the common scale anchor. To obtain the SD at the average coefficient
design, including all covariance cross terms, request
\code{component = "total"}. Pooled predictive intervals use this latter
scale. Fitted scales include row-specific loadings and the diagonal of
any given group covariance. A heterogeneity summary reports fitted
variance shares or level-specific SDs and the correlations of the fitted
structure. Shares or correlations undefined at zero variance are omitted
from the corresponding summaries and noted.

The relative heterogeneity measures use the typical sampling variance of
the fitted location design. They are omitted for a saturated design or a
general sampling covariance. The selected PET or PEESE branch determines
the regression column of a model-averaged draw.

For Gaussian data, \code{true_effects()} and \code{blup()} return the same
conditional means. The independent estimate-level shrinkage factor is
\eqn{\tau^2/(\tau^2+s^2/w)}, with sampling SE \eqn{s} and likelihood weight
\eqn{w}. A known sampling covariance requires joint conditioning. For count
models, fitted latent effects are available in the chains.
}
\value{
\code{fitted()} returns named posterior means, or a list of both components.
For multivariate random formulas its scale result is a named list of
posterior means by component. To predict total marginal SDs per row use
\code{predict(object, type = "scale")}.
\code{summary_heterogeneity()} returns a summary with an estimates table
or component summaries. Other estimators return \code{brma_samples} matrices
or a named list of them. Print methods return their argument invisibly.
}
\examples{
fit <- brma(yi = c(.1, -.1, .2, .15), sei = rep(.2, 4), measure = "SMD",
            chains = 2L, sample = 500L, burnin = 150L, adapt = 500L,
            seed = 41L, silent = TRUE, convergence_checks = NULL)
fitted(fit)
summary(pooled_effect(fit))
summary_heterogeneity(fit)
}