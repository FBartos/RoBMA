\name{as_draws_matrix}
\alias{as_draws_array}
\alias{as_draws_matrix}
\alias{as_draws_array.brma}
\alias{as_draws_matrix.brma}
\alias{as_draws_array.brma_samples}
\alias{as_draws_matrix.brma_samples}
\title{Access posterior draws}
\description{The posterior package generics convert a current analysis or prediction to a draws array or matrix.}
\usage{
as_draws_array(x, ...)

as_draws_matrix(x, ...)

\method{as_draws_array}{brma}(x, include_auxiliary = FALSE, ...)

\method{as_draws_matrix}{brma}(x, include_auxiliary = FALSE, ...)

\method{as_draws_array}{brma_samples}(x, ...)

\method{as_draws_matrix}{brma_samples}(x, ...)
}
\arguments{
\item{x}{A fitted model or prediction.}
\item{include_auxiliary}{Include the monitored indicator coordinates. These are currently always available.}
\item{...}{Additional arguments are unavailable.}
}
\value{A posterior draws array or matrix.}
