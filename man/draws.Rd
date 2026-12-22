\name{brma_samples}
\alias{brma_samples}
\alias{as.matrix.brma_samples}
\alias{as.data.frame.brma_samples}
\alias{as.data.frame.brma_samples_list}
\alias{as.data.frame.summary.brma_samples}
\alias{summary.brma_samples}
\alias{print.brma_samples}
\alias{print.brma_samples_list}
\alias{print.summary.brma_samples}
\title{Posterior prediction matrices and their summaries}
\description{
Inspect prediction draws or summarize each output separately. A list of
components can hold predictions on distinct subsets of the posterior.
}
\usage{
\method{as.matrix}{brma_samples}(x, ...)
\method{as.data.frame}{brma_samples}(x, row.names = NULL, optional = FALSE, ...)
\method{summary}{brma_samples}(object, probs = NULL, ...)
\method{as.data.frame}{summary.brma_samples}(x, row.names = NULL, optional = FALSE,
  stringsAsFactors = FALSE, ...)
\method{as.data.frame}{brma_samples_list}(x, row.names = NULL, optional = FALSE,
  format = c("long", "list"), stringsAsFactors = FALSE, ...)
\method{print}{brma_samples}(x, probs = NULL, digits = 3L, ...)
\method{print}{summary.brma_samples}(x, probs = NULL, digits = 3L, ...)
\method{print}{brma_samples_list}(x, digits = 3L, ...)
}
\arguments{
\item{object, x}{A prediction, its summary or a named component list.}
\item{probs}{Distinct probabilities in the unit interval. The default uses
the probabilities stored with the prediction. For a computed summary,
select from the interval columns already present.}
\item{digits}{Number of decimal places for printed values.}
\item{row.names}{Optional row names for one output data frame.}
\item{optional, stringsAsFactors}{Standard data frame coercion options.}
\item{format}{One long table or a named list mirroring the component hierarchy.}
\item{...}{Arguments passed to the matrix coercion or printing methods, or
summary settings for a list of predictions.}
}
\details{
The prefix \code{CI_} identifies a quantile of the posterior draws.
\code{PI_} identifies an interval of the corresponding predictive law when
available. Missing interval columns at a leaf are returned as numeric
\code{NA} in a combined table. Nested component names use a slash separator.
}
\value{
Matrix and data frame coercions of a prediction return the draws.
A summary contains component, parameter, mean, standard deviation and interval columns.
The summary data frame and component-list tables contain these numeric
statistics. Printing returns its input invisibly.
}
\seealso{\code{\link{as_draws_matrix}}}
