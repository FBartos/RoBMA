\name{priors}
\alias{prior}
\alias{prior_factor}
\alias{prior_none}
\alias{prior_PET}
\alias{prior_PEESE}
\alias{prior_weightfunction}
\alias{wf_fixed}
\alias{wf_cumulative}
\title{Declare prior laws and selection mechanisms}
\description{Use the same law constructors as BayesTools. Cumulative weights are successive tail sums of Dirichlet probabilities. A standalone two-sided model reports its local bins.}
\usage{
prior(distribution, parameters, truncation = list(lower = -Inf, upper = Inf),
    prior_weights = 1)

prior_factor(distribution, parameters, truncation = list(lower = -Inf, upper = Inf),
    prior_weights = 1, contrast = "meandif")

prior_none(prior_weights = 1)

prior_PET(distribution, parameters, truncation = list(lower = 0, upper = Inf), prior_weights = 1)

prior_PEESE(distribution, parameters, truncation = list(lower = 0, upper = Inf), prior_weights = 1)

prior_weightfunction(side = "one-sided", steps = c(0.025, 0.05), weights = wf_cumulative(),
    reference = "most_significant", prior_weights = 1, model = selection_model())

wf_fixed(omega)

wf_cumulative(alpha = NULL)
}
\arguments{
\item{distribution}{Scalar law name.}
\item{parameters}{Law parameters in the order used by BayesTools.}
\item{truncation}{Named or positional lower and upper support limits.}
\item{prior_weights}{Positive relative prior model mass.}
\item{contrast}{Coding for a factor term.}
\item{side}{One-sided or two-sided selection.}
\item{steps}{Increasing p-value cuts inside (0, 1).}
\item{weights}{A fixed, cumulative or independent specification of relative
publication weights. Use \code{\link{wf_independent}()} for independent
priors on the weight or log-weight scale.}
\item{reference}{The most significant interval has weight one.}
\item{omega}{Nonnegative publication weights.}
\item{alpha}{Positive Dirichlet concentrations.}
\item{model}{Selection assumptions from selection_model().}
}
\value{A prior law, a bias mechanism or a weight specification.}
