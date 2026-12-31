\name{summary_R2}
\alias{summary_R2}
\alias{summary_R2.brma}
\title{Division of the heterogeneity between moderators and random effects}
\description{Shows how much of the heterogeneity of the true effects the
moderators explain and how much is left for the random effects. It is computed
from the posterior draws of any meta-regression, with any priors.}
\usage{
\method{summary_R2}{brma}(object, probs = c(.025, .5, .975), conditional = FALSE, ...)
}
\arguments{
\item{object}{A fitted meta-regression.}
\item{probs}{Quantiles of the posterior distributions to report.}
\item{conditional}{Whether a model-averaged fit summarizes the share of each
moderator over the draws that include it, instead of over all draws with a moderator.}
\item{...}{Not used.}
}
\details{
In every posterior draw the variance of the moderators is the variance of the
fitted true effects over the estimates. The variance of the random effects is their
marginal variance, averaged over the estimates. Every estimate has the same
weight, and likelihood \code{weights} do not change this. The two variances add
up to the variance of the \code{total} heterogeneity, and \code{R2} is the
share of the moderators. The table reports standard deviations, which do not
add up. Publication bias, including the PET and PEESE regressions, and the
sampling error are not part of the heterogeneity. Models of counts are
described on the scale of the log odds ratio or the log incidence rate ratio.

Draws without any heterogeneity have no \code{R2}. The table states how
many it omits.

The frequentist \eqn{R^2}{R2} of a meta-regression compares \eqn{\tau^2}{tau^2} of two
fits, with and without the moderators. \code{R2} divides the heterogeneity of
one fit instead, and has a posterior distribution.

With several moderators, a second table shows the share of each of them. A moderator is
measured on its own, so the shares do not describe the correlations between
moderators. With several random effects, a third table divides the variance of the
random effects between their formulas. The variance of a formula with slopes includes the
correlations of its intercept and slopes, so that these shares add up to one.

\code{\link[=brma]{prior_mods = prior_R2()}} adds the variances of the moderators in
this way, and all random effects of the model, included or not. It counts the levels of factors
with \code{"meandif"} or \code{"orthonormal"} contrasts equally, whatever their numbers of estimates. With correlated
moderators, unequal numbers of estimates or inclusion probabilities of random effects, the quantities of its prior therefore
differ from \code{total} and \code{R2} and have the rows \code{total (prior)} and
\code{R2 (prior)}. These are the \code{total_heterogeneity} and \code{R2} of
\code{\link{hypothesis}()}.
}
\value{A set of tables with an \code{as.data.frame()} method, as
\code{\link{summary_heterogeneity}()}.}
\seealso{\code{\link{summary_heterogeneity}()}, \code{\link{prior_R2}()}}
\examples{
fit <- brma(yi = c(.1, -.1, .2, .35, .3), sei = rep(.1, 5), mods = ~ x,
            data = data.frame(x = 1:5), measure = "SMD",
            chains = 2L, sample = 500L, burnin = 150L, adapt = 500L,
            seed = 41L, silent = TRUE, convergence_checks = NULL)
summary_R2(fit)
}
