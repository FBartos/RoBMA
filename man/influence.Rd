\name{influence.brma}
\alias{influence.brma}
\alias{residuals.brma}
\alias{rstandard.brma}
\alias{rstudent.brma}
\alias{hatvalues.brma}
\alias{cooks.distance.brma}
\alias{dfbetas.brma}
\alias{covratio}
\alias{covratio.brma}
\alias{dffits}
\alias{dffits.brma}
\alias{vif}
\alias{vif.brma}
\alias{print.dfbetas.brma}
\alias{print.covratio.brma}
\alias{print.infl.brma}
\alias{print.vif.brma}
\alias{as.data.frame.dfbetas.brma}
\alias{as.data.frame.covratio.brma}
\alias{as.data.frame.infl.brma}
\alias{as.data.frame.vif.brma}
\title{Residuals, leverage, influence and variance inflation}
\description{
Compute posterior summaries of generalized least squares diagnostics and
leave-one-out predictive or deletion diagnostics.
}
\usage{
\method{residuals}{brma}(object, type = "outcome", unit = "estimate",
  conditioning_depth = "marginal", bias_adjusted = FALSE,
  max_samples = Inf, ...)
\method{rstandard}{brma}(model, unit = "estimate", conditioning_depth = "marginal",
  max_samples = Inf, ...)
\method{rstudent}{brma}(model, unit = "estimate", conditioning_depth = "marginal", ...)
\method{hatvalues}{brma}(model, max_samples = Inf, ...)
\method{cooks.distance}{brma}(model, ...)
\method{influence}{brma}(model, ...)
\method{dfbetas}{brma}(model, type = "mods", standardized_coefficients = FALSE,
  transform_factors = TRUE, return_loo_estimates = FALSE,
  component = NULL, parameter = NULL, ...)
covratio(model, ...)
\method{covratio}{brma}(model, type = "mods", component = NULL,
  parameter = NULL, ...)
dffits(model, ...)
\method{dffits}{brma}(model, ...)
vif(object, ...)
\method{vif}{brma}(object, posterior_correlation = TRUE, max_samples = Inf, ...,
  probs = NULL, include_samples = FALSE)

\method{print}{dfbetas.brma}(x, digits = 3L, ...)
\method{print}{covratio.brma}(x, digits = 3L, ...)
\method{print}{infl.brma}(x, digits = 3, ...)
\method{print}{vif.brma}(x, digits = 3, ...)
\method{as.data.frame}{dfbetas.brma}(x, row.names = NULL, optional = FALSE,
  stringsAsFactors = FALSE, ...)
\method{as.data.frame}{covratio.brma}(x, row.names = NULL, optional = FALSE,
  stringsAsFactors = FALSE, ...)
\method{as.data.frame}{infl.brma}(x, row.names = NULL, optional = FALSE,
  stringsAsFactors = FALSE, ...)
\method{as.data.frame}{vif.brma}(x, row.names = NULL, optional = FALSE,
  stringsAsFactors = FALSE, ...)
}
\arguments{
\item{object, model}{A fitted analysis. For deletion diagnostics, first
store the estimate-level result of \code{add_loo()}.}
\item{type}{For residuals choose \code{"outcome"}, \code{"pearson"},
\code{"rstandard"}, or \code{"LOO-PIT"} (alias \code{"rstudent"}).
For influence on coefficients use \code{"mods"} or \code{"scale"}.
DFBETAS also accepts \code{"bias"}.}
\item{unit}{Use \code{"estimate"} for estimate-level diagnostics.}
\item{conditioning_depth}{Marginal, cluster or estimate depth for ordinary
residuals. Omit for LOO-PIT, which has its own deletion target.}
\item{bias_adjusted}{Remove the regression bias adjustment in outcome and
Pearson residuals.}
\item{max_samples}{Maximum posterior draws for VIF and known covariance
diagnostics. Finite budgets below the draw count select evenly spaced rows.}
\item{standardized_coefficients}{Report coefficients on the standardized predictor basis.}
\item{transform_factors}{Report location factors as displayed level effects.}
\item{return_loo_estimates}{Return the deleted estimates instead of their standardized change.}
\item{component, parameter}{Alternative parameter block and optional name
for a specific random coordinate. Use \code{component = "random"}
with a named SD, variance, share or correlation. COVRATIO requires one
coordinate. Bulk DFBETAS omits undefined allocation shares with a note.
A correlation or explicitly selected share must be defined in every draw.}
\item{posterior_correlation}{Include empirical correlations of fitted coefficients.}
\item{probs}{Optional posterior quantile probabilities for GVIF.}
\item{include_samples}{Keep each diagnostic value by draw and term.}
\item{x}{A diagnostic result.}
\item{digits}{Number of digits for display.}
\item{row.names, optional, stringsAsFactors}{Data-frame conversion settings.}
\item{...}{Method arguments.}
}
\details{
For each posterior draw, the fitted covariance determines a generalized
least squares projection. The residual transform uses the observation
covariance to calculate its variance even when the fitted likelihood
uses study weights. Internally standardized residuals average the
draw-specific ratios. Hat values are posterior mean leverages. GVIF and
its adjusted root are each averaged over draws. PET and PEESE columns
appear only in draws from the corresponding branch. Deletion estimates
of the scale intercept are expressed as SDs after translating the predictors
to the requested scale.

Studentized diagnostics transform the leave-one-out predictive probability
through the standard Normal quantile function. For count data this is a
descriptive Gaussian approximation on the effect scale. In a clustered
count model the approximation retains each fitted cluster contribution
and combines its within-cluster heterogeneity with the approximate sampling
variance. Selection diagnostics condition on the original publication
event. When sampling errors are retained, estimate deletion integrates
over the deleted error conditional on the other errors. The two predictive
tails are accumulated separately on a log scale. The predictive variance
is calculated around the conditional location.

Cook's distance uses the unscaled quadratic form for changes in fitted values under
deletion. DFFITS standardizes the matching change by the deleted posterior
SD. These two diagnostics, leverage and internally standardized residuals
require Gaussian outcomes without selection weights.
}
\value{
Residuals, leverage, Cook's distance, DFFITS and COVRATIO return numeric
vectors. Standardized and studentized diagnostics return a data frame of
residuals, SEs and scores. DFBETAS returns a table of coefficient changes.
The influence result contains the diagnostic and DFBETAS tables.
The VIF result contains a summary and optional posterior correlation
and draw tables. Print methods return their argument invisibly.
}
\examples{
d <- data.frame(y = c(.1,-.2,.2,.4,.15,.25), se = .2, x = 1:6)
m <- brma(yi = y, sei = se, data = d, mods = ~ x, measure = "SMD",
          chains = 2L, sample = 300L, burnin = 100L, adapt = 500L,
          silent = TRUE, convergence_checks = NULL, seed = 71L)
hatvalues(m)
rstandard(m)
}