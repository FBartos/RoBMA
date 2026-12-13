\name{selection_model}
\alias{selection_model}
\title{Declare independent selection assumptions}
\description{This version integrates study-level errors independently. Grouped selection is unavailable.}
\usage{
selection_model(estimate_random_effects = "integrate", other_random_effects = "condition",
    known_sampling_variance = "integrate", weight_rule = "product", group = NULL)
}
\arguments{
\item{estimate_random_effects}{Integrate the study-specific effect.}
\item{other_random_effects}{Condition on other effects.}
\item{known_sampling_variance}{Integrate known sampling uncertainty.}
\item{weight_rule}{Use the product rule for independent weights.}
\item{group}{Use NULL for independent observations.}
}
\value{A validated declaration of selection assumptions.}
