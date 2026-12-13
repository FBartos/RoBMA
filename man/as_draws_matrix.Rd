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
\description{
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
\method{as_draws}{brma}(x, include_auxiliary = FALSE, ...)
\method{as_draws_array}{brma}(x, include_auxiliary = FALSE, ...)
\method{as_draws_matrix}{brma}(x, include_auxiliary = FALSE, ...)
\method{as_draws_list}{brma}(x, include_auxiliary = FALSE, ...)
\method{as_draws_df}{brma}(x, include_auxiliary = FALSE, ...)
\method{as_draws_rvars}{brma}(x, include_auxiliary = FALSE, ...)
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
\item{...}{Additional arguments passed to the corresponding
\pkg{posterior} conversion.}
}
\details{
Chain-major storage places all iterations of one chain before those of
the next. The array axes are iteration, chain and variable.
Conditioning on a subset of iterations produces a single pooled chain for
prediction draws. A pooled chain does not provide between-chain diagnostics.
Use \code{as_draws_rvars()} to group indexed variables into random vectors.
}
\value{
A \pkg{posterior} draws object in the requested format.
\code{as_draws()} returns a \code{draws_array} for an analysis and a
\code{draws_matrix} for a prediction.
}
\seealso{\code{\link[posterior]{draws}}, \code{\link{brma_samples}}}
