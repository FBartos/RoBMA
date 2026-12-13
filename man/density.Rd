\name{density_diagnostics}
\alias{density_diagnostics}
\alias{density_diagnostics.default}
\alias{density_diagnostics.BayesTools_hypothesis_BF}
\alias{density_diagnostics.RoBMA_density_ordinate_error}
\alias{hypothesis_quantities}
\alias{hypothesis_quantities.brma}
\alias{bf_hypothesis}
\alias{BF_hypothesis}
\alias{hypothesis.default}
\alias{summary.marginal_means.brma}
\alias{print.summary.marginal_means.brma}
\alias{as.data.frame.summary.marginal_means.brma}
\title{Inspect tested quantities and the reliability of density estimates}
\description{
List candidate quantities of a model or inspect the numerical evidence for
one or more likelihood-aware point tests. The two hypothesis aliases call
\code{hypothesis()}.
}
\usage{
density_diagnostics(object, ...)

hypothesis_quantities(object, ...)

\method{hypothesis_quantities}{brma}(object, transform_scaled = NULL, ...)

bf_hypothesis(object, ...)

BF_hypothesis(object, ...)

\method{summary}{marginal_means.brma}(object, type = NULL, probs = c(0.025, 0.5, 0.975),
  logBF = FALSE, BF01 = FALSE, bf = NULL, output_measure = NULL,
  transform = NULL, ...)
}
\arguments{
\item{object}{An analysis, a marginal result, a hypothesis table or a caught
\code{RoBMA_density_ordinate_error}, as appropriate.}
\item{...}{Hypothesis arguments for aliases. Otherwise unused.}
\item{transform_scaled}{Evaluate original predictor units. The default is true.}
\item{type}{Averaged or conditional marginal summaries.}
\item{probs}{Quantile probabilities for the marginal draws.}
\item{logBF, BF01}{Use logarithms or reverse the Bayes factor.}
\item{bf}{Show Bayes factors computed on the conditional target.}
\item{output_measure, transform}{Reserved for output transformations.}
}
\details{
The estimator qCMDE averages separately normalized row conditionals.
For an untruncated Gaussian likelihood with Normal coefficient priors,
conditional Normal probabilities supply exact normalizers, including
the effect of finite prior support. Other rows evaluate the fitted
likelihood with fixed nuisance draws. IWMDE uses a normalized proposal
times the ratio of the candidate and sampled conditional kernels.
GLMMs require qCMDE rather than IWMDE.

The row budget is chosen before evaluating the estimator. Reliability
warnings report small effective sample size, concentrated contributions,
or poor Monte Carlo precision. Increasing the budget or using all rows can
reduce the subsampling component of this uncertainty. A failed numerical
stability check yields a typed error with a diagnostic record.
The reported error excludes prior uncertainty and uncertainty from fitting
the IWMDE proposal. The continuous density excludes structural point masses.
A prior atom at the tested point precludes a Savage-Dickey comparison.

\code{density_control} accepts \code{samples} (an integer at least 20 or
\code{Inf}), \code{n_points}, \code{normalization_points},
\code{normalization_prob}, \code{target_relative_mcse} and
\code{display_grid} (adaptive or uniform). Numerical rows integrate over
the full declared support. \code{normalization_prob} raises the minimum
resolution as it approaches one.
}
\value{
A data frame of diagnostics or quantity availability, a hypothesis result
or a table of estimates and optional Bayes factors. KDE and pure directional
comparisons have no likelihood-aware diagnostics.
}
\seealso{\code{\link{hypothesis}}, \code{\link[BayesTools]{bt_ordinate}}}
