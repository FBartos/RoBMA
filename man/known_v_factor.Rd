\name{known_v_factor}
\alias{known_v_factor}
\title{Declare sampling covariance by a factor}
\description{Sampling covariance equals diag(diagonal) plus the cross-product of loading and its transpose.}
\usage{
known_v_factor(diagonal, loading)
}
\arguments{
\item{diagonal}{Nonnegative sampling variances.}
\item{loading}{Finite matrix of row-aligned loadings.}
}
\value{A covariance declaration accepted as V.}
