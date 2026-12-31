\name{summary.brma}
\alias{summary.brma}
\alias{coef.brma}
\alias{print.brma}
\alias{print.summary.brma}
\alias{as.data.frame.brma}
\alias{as.data.frame.summary.brma}
\alias{summary_models}
\alias{summary_models.RoBMA}
\alias{summary_models.default}
\alias{print.summary_models.RoBMA}
\alias{as.data.frame.summary_models.RoBMA}
\title{Summaries of posterior estimates and model probabilities}
\description{
Summarize estimates and their uncertainty for a Gaussian meta-analysis.
For a model-averaged analysis, inspect component inclusion, conditional
estimates and the probabilities of individual models.
}
\usage{
\method{summary}{brma}(object, probs = c(0.025, 0.5, 0.975),
  include_mcmc_diagnostics = TRUE, standardized_coefficients = FALSE,
  conditional = FALSE, logBF = FALSE, BF01 = FALSE, ...)

\method{coef}{brma}(object, ...)

summary_models(object, ...)

\method{summary_models}{RoBMA}(object, type = "marginal",
  include_mcmc_diagnostics = TRUE, ...)

\method{summary_models}{default}(object, ...)

\method{print}{brma}(x, digits = NULL, scientific = TRUE, ...)

\method{print}{summary.brma}(x, digits = NULL, scientific = TRUE, ...)

\method{print}{summary_models.RoBMA}(x, digits = NULL, scientific = TRUE, ...)

\method{as.data.frame}{brma}(x, row.names = NULL, optional = FALSE,
  stringsAsFactors = FALSE, ...)

\method{as.data.frame}{summary.brma}(x, row.names = NULL, optional = FALSE,
  stringsAsFactors = FALSE, ...)

\method{as.data.frame}{summary_models.RoBMA}(x, row.names = NULL, optional = FALSE,
  stringsAsFactors = FALSE, ...)
}
\arguments{
  \item{object}{A fitted analysis. Model probabilities require a
  model-averaged analysis.}
  \item{x}{A fitted analysis or one of its summaries.}
  \item{probs}{Distinct posterior quantile probabilities in the interval
  from zero to one. Quantiles use the default type 7 interpolation of
  \code{stats::quantile()}.}
  \item{include_mcmc_diagnostics}{Include chain diagnostics for estimates
  and approximate Monte Carlo errors for inclusion Bayes factors.}
  \item{standardized_coefficients}{Report the fitted predictor scale.
  The default returns coefficients on the original predictor scale.}
  \item{conditional}{Include additional estimates given each term's
  inclusion. Available for model-averaged analyses.}
  \item{logBF}{Display and export Bayes factors on the natural log scale.}
  \item{BF01}{Report the reciprocal of each inclusion Bayes factor.}
  \item{type}{Use \code{"marginal"} for probabilities within each
  component or \code{"individual"} for all possible combinations of the
  declared component states.}
  \item{digits}{Number of decimal places for printed values. By default, three, and Bayes factors have digits that suit their size.}
  \item{scientific}{Use \code{1.234 x 10^6} notation for Bayes factors with
  magnitude at least \code{1e5}. Bayes factors below one print as \code{1/x}.}
  \item{row.names}{Optional row names for the exported data frame.}
  \item{optional}{Logical argument for compatibility with the generic.
  Reported column names are preserved.}
  \item{stringsAsFactors}{Convert character columns to factors.}
  \item{...}{Additional arguments passed to table printing methods, or unused
  on summary and coercion methods.}
}
\details{
Each inclusion probability is the fraction of retained draws in the
corresponding state. A factor's level coefficients share one term event.
Conditional regression estimates use just that event. Conditional PET,
PEESE and selection-weight estimates use their respective mechanisms.
A single two-sided weight function reports its two-sided p-value intervals
once each. Model-averaged weights use the common one-sided p-value grid.
Empty events give missing estimates. The default summaries always
include all retained draws. The model probabilities use the declared
gates and the mutually exclusive publication bias branches. Gates are
independent unless a prior on the inclusion probability or a dilution joins them. If
\code{\link[=brma]{prior_mods = prior_R2()}} divides the total heterogeneity, models
without heterogeneity have no moderators. The tables then compare moderators among the models
with heterogeneity, while \code{coef()} gives their inclusion probability among all models.

The inclusion Bayes factor divides posterior odds by prior odds. When a
component has no observed transitions to the opposite state, the
component summary reports a bound using one draw in that opposite state.
Bounds and exact rational provenance are stored in sparse \code{cells}
metadata on the returned \code{bt_table} (accessible via
\code{\link[BayesTools]{bt_table_cells}} and exported as companion
\code{*_bound_operator} columns by \code{as.data.frame()}). Reported posterior
probabilities remain the actual frequencies. The model tables of
\code{summary_models()} use the same bounds. Odds comparisons are undefined
for components fixed a priori.

Monte Carlo standard errors and effective sample sizes use the retained
chains and the time-series estimates of \pkg{coda}. The Gelman--Rubin
diagnostic uses all retained draws without a second burn-in. The relative
Monte Carlo error of a Bayes factor is approximated by dividing the
standard error of its posterior inclusion probability by the product of
the inclusion and exclusion probabilities, expressed as a percentage.
The error is unavailable at the boundaries. Conditional subsets are
not treated as MCMC chains. Diagnostics that cannot be assessed are
reported as \code{NA}. Convergence warnings follow the checks supplied
when fitting or updating the analysis.
}
\value{
\code{summary()} returns a \code{summary.brma} list with inclusion and
estimate tables, including the applicable moderator, publication-bias and
conditional sections. \code{coef()} returns named posterior means and
the inclusion probabilities of model-averaged terms.
\code{summary_models()} returns a \code{summary_models.RoBMA} list of
marginal tables or one individual-model table. All declared combinations
are retained in the latter, including those without posterior draws.

The print methods return their input invisibly. \code{as.data.frame()}
returns an unrounded table with component and parameter columns. Estimate
interval columns are prefixed with \code{CI_}. Converting a fit gives
the data frame of its default summary.
}
