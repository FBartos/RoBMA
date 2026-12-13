\name{wf_independent}
\alias{wf_independent}
\title{Independent selection weights}
\description{Draw each non-reference weight independently on its declared scale.}
\usage{
wf_independent(prior, scale = "omega")
}
\arguments{
\item{prior}{A scalar prior.}
\item{scale}{Use omega for nonnegative weights or log_omega for log weights.}
}
\value{A weight declaration for prior_weightfunction.}
