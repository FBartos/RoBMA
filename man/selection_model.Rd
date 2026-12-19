\name{selection_model}
\alias{selection_model}
\title{Declare the publication event and its population}
\description{Resolve the source of each random deviation separately from the rule for combining publication weights. Integrated sources contribute covariance to the selection normalizer. Conditioned sources contribute a realized shift.}
\usage{
selection_model(estimate_random_effects = "integrate", other_random_effects = "condition",
    known_sampling_variance = "integrate", weight_rule = "product", group = NULL)
}
\arguments{
\item{estimate_random_effects}{Condition or integrate the random term with one distinct group per estimate.}
\item{other_random_effects}{Condition or integrate the remaining random effects.}
\item{known_sampling_variance}{Integrate the full known sampling covariance or condition on the complete sampling error.}
\item{weight_rule}{Use product to multiply eligible weights or best to select the weight at the smallest eligible p-value.}
\item{group}{Column name for best selection, as a bare name or one string. A product rule ignores the column.}
}
\value{A declaration resolved when fitting the model.}
\examples{
selection_model(weight_rule = "best", group = publication)
}
