\name{as_zplot}
\alias{as_zplot}
\alias{as_zplot.brma}
\alias{zplot}
\alias{zplot.brma}
\alias{zplot.zplot_brma}
\alias{summary.zplot_brma}
\alias{print.zplot_brma}
\alias{print.summary.zplot_brma}
\alias{as.data.frame.zplot_brma}
\alias{as.data.frame.summary.zplot_brma}
\alias{plot.zplot_brma}
\alias{hist.zplot_brma}
\alias{lines.zplot_brma}
\title{Replicability summaries and z-density displays}
\description{Average design-specific predictive distributions on the z scale. Summarize the expected discovery rate, Soric false discovery rate and the missing count convention where applicable.}
\usage{
as_zplot(object, ...)

\method{as_zplot}{brma}(object, significance_level = stats::qnorm(0.975), max_samples = 10000,
    conditioning_depth = "marginal", integration_control = set_selection_likelihood_control(),
    ...)

zplot(object, ...)

\method{zplot}{brma}(object, significance_level = stats::qnorm(0.975), summary_max_samples = 10000,
    conditioning_depth = "marginal", integration_control = set_selection_likelihood_control(),
    ...)

\method{zplot}{zplot_brma}(object, ...)

\method{summary}{zplot_brma}(object, probs = c(0.025, 0.5, 0.975), ...)

\method{print}{zplot_brma}(x, probs = NULL, digits = 3L, ...)

\method{print}{summary.zplot_brma}(x, digits = 3L, ...)

\method{as.data.frame}{zplot_brma}(x, row.names = NULL, optional = FALSE, stringsAsFactors = FALSE, ...)

\method{as.data.frame}{summary.zplot_brma}(x, row.names = NULL, optional = FALSE, stringsAsFactors = FALSE, ...)

\method{plot}{zplot_brma}(x, plot_type = "base", probs = c(0.025, 0.975), max_samples = if (inherits(x,
    "brma.mv")) 1000 else 10000, plot_fit = TRUE, plot_extrapolation = FALSE,
    plot_ci = TRUE, plot_thresholds = TRUE, from = -6, to = 6, by.hist = 0.5,
    length.out.hist = NULL, by.lines = 0.05, length.out.lines = NULL, dots_hist = NULL,
    dots_fit = NULL, dots_extrapolation = NULL, dots_thresholds = NULL, integration_control = x[["zplot"]][["data"]][["integration_control"]],
    parallel = FALSE, cores = min(4, RoBMA.get_option("max_cores")), ...)

\method{hist}{zplot_brma}(x, plot_type = "base", from = -6, to = 6, by = 0.5, length.out = NULL,
    add = FALSE, plot_thresholds = TRUE, dots_thresholds = NULL, dots_hist = NULL,
    dots_all = NULL, ...)

\method{lines}{zplot_brma}(x, plot_type = "base", probs = c(0.025, 0.975), max_samples = if (inherits(x,
    "brma.mv")) 1000 else 10000, plot_ci = TRUE, extrapolate = FALSE, from = -6,
    to = 6, by = 0.05, length.out = NULL, col = "black", as_data = FALSE, integration_control = x[["zplot"]][["data"]][["integration_control"]],
    parallel = FALSE, cores = min(4, RoBMA.get_option("max_cores")), ...)
}
\arguments{
\item{object, x}{A fitted normal model or a zplot result.}
\item{digits}{Number of decimal places for printed values.}
\item{significance_level}{Positive two-sided threshold in standard-normal units.}
\item{max_samples, summary_max_samples}{Draw budgets for densities or summaries.}
\item{conditioning_depth}{Use \code{"marginal"} for a new literature, \code{"cluster"} to retain fitted clusters (models fitted with \code{cluster}), or \code{"estimate"} to replicate the fitted latent effects with their conditional uncertainty and new sampling error. For weight-function selection models, the default displayed curve is the fitted selected predictive density at the requested depth.}
\item{integration_control}{Numerical projection settings from \code{set_selection_likelihood_control()}. The stored controls apply to curves unless overridden.}
\item{probs}{Probabilities for intervals.}
\item{plot_fit, plot_extrapolation, plot_ci, plot_thresholds}{Show the fitted or extrapolated distribution, credible bands or selection thresholds.}
\item{from, to, by, by.hist, by.lines}{Grid limits and histogram or density spacing.}
\item{length.out, length.out.hist, length.out.lines}{Alternative grid lengths.}
\item{dots_hist, dots_fit, dots_extrapolation, dots_thresholds, dots_all}{Additional layer settings. Local colour, line type and line width override global aliases. The fitted and extrapolated curves can specify their own integration
controls, \code{probs}, \code{plot_ci}, \code{max_samples}, parallel settings
and grid arguments \code{from}, \code{to}, \code{by} and \code{length.out}.
The prepared panel records the number of draws, predictive reference and
interval probabilities separately for each layer. Histogram counts include
only the displayed range, with a separate count of omitted observations.}
\item{col, add}{Line colour and overlay flag.}
\item{extrapolate}{Display the reference density with publication bias removed.}
\item{parallel, cores}{By default the density is evaluated serially. With parallel execution, a socket cluster evaluates disjoint ranges of posterior draws in the original order, up to the requested worker count.}
\item{row.names, optional, stringsAsFactors}{Data frame arguments.}
\item{plot_type}{Either base or ggplot.}
\item{as_data}{Return the numerical curve.}
\item{...}{Named drawing or summary options. The histogram also accepts as_data = TRUE.}
}
\value{A zplot_brma result, summary or data frame. Plot calls return invisible base results or ggplot objects. The line method can provide ggplot layers.}
\details{Each observed effect contributes the same weight. On the z scale the standard error is absorbed into the normal mean and standard deviation. For random coefficients each observation uses its marginal variance at the fitted design row.
A Gaussian cluster model uses the fitted cluster mean and a new within-cluster
deviation at cluster depth. At estimate depth it uses the conditional
mean of each fitted latent effect and integrates uncertainty from both
its cluster and estimate deviations. Likelihood weights enter these
conditional updates. Replication adds the original sampling variance. Selection-adjusted predictions retain the reporting event.
For product weights, only outcomes connected by integrated covariance
enter a given marginal normalizer. For best-result selection, all
eligible siblings in the same publication compete to determine the weight.
An outcome in a zero-weight interval therefore has zero fitted density
under product selection, but a sibling may still win under the best rule.
Where the Gaussian event has one integrated factor and up to two retained
Gaussian coordinates, the projection reuses its normalizer across displayed
outcomes and grid points during Gauss-Hermite refinement. Remaining cases
use direct Gaussian conditioning and numerical integration. For ordinary marginal product selection, including the specialized cluster model, the extrapolated density omits the numerator weight and need not integrate to one. Conditional cluster selection at marginal depth averages the normalized law over a fresh Gaussian context. For multivariate selection, grouped best-result selection, other vector events, and conditional (\code{"cluster"} or \code{"estimate"}) selection targets, the reference is the normalized pre-selection Gaussian predictive law at the requested depth, and no missing count is reported. The expected discovery rate normalizes this reference. The missing-count statistic depends on an assumed reference-bin reporting probability and does not identify a literal number of missing studies. Plot limits do not truncate these summary integrals.}
