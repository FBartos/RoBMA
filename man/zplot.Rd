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

\method{summary}{zplot_brma}(object, probs = c(0.025, 0.975), ...)

\method{print}{zplot_brma}(x, ...)

\method{print}{summary.zplot_brma}(x, ...)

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
\item{significance_level}{Positive two-sided threshold in standard-normal units.}
\item{max_samples, summary_max_samples}{Draw budgets for densities or summaries.}
\item{conditioning_depth}{The predictive target. This version supports marginal replication.}
\item{integration_control}{Use the default controls for independent studies.}
\item{probs}{Probabilities for intervals.}
\item{plot_fit, plot_extrapolation, plot_ci, plot_thresholds}{Show the fitted or extrapolated distribution, credible bands or selection thresholds.}
\item{from, to, by, by.hist, by.lines}{Grid limits and histogram or density spacing.}
\item{length.out, length.out.hist, length.out.lines}{Alternative grid lengths.}
\item{dots_hist, dots_fit, dots_extrapolation, dots_thresholds, dots_all}{Additional layer settings.}
\item{col, add}{Line colour and overlay flag.}
\item{extrapolate}{Display the inverse-reporting-weight reference density.}
\item{parallel, cores}{The current implementation evaluates serially.}
\item{row.names, optional, stringsAsFactors}{Data frame arguments.}
\item{plot_type}{Either base or ggplot.}
\item{as_data}{Return the numerical curve.}
\item{...}{Named drawing or summary options. The histogram also accepts as_data = TRUE.}
}
\value{A zplot_brma result, summary or data frame. Plot calls return invisible base results or ggplot objects. The line method can provide ggplot layers.}
\details{Each observed effect contributes the same weight. On the z scale the standard error is absorbed into the normal mean and standard deviation. For random coefficients each observation uses its marginal variance at the fitted design row. Selection-adjusted predictions retain the reporting event. An extrapolated density under independent publication selection omits the numerator weight and need not integrate to one. The expected discovery rate normalizes this reference. The missing-count statistic depends on an assumed reference-bin reporting probability and does not identify a literal number of missing studies. Plot limits do not truncate these summary integrals.}
