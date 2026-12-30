\name{model_comparison}
\alias{loo_compare}
\alias{loo_compare.brma}
\alias{loo_compare.RoBMA_loo}
\alias{loo_model_weights}
\alias{loo_model_weights.brma}
\alias{nobs.brma}
\alias{AIC.brma}
\alias{BIC.brma}
\alias{logLik.brma}
\alias{print.logLik.brma}
\alias{post_prob}
\alias{post_prob.brma}
\alias{bf}
\alias{bf.brma}
\alias{bayes_factor}
\alias{bayes_factor.brma}
\alias{as.data.frame.bf.brma}
\alias{print.bf.brma}
\title{Compare fitted models by predictive performance or marginal evidence}
\description{
Compare compatible analyses using predictive log scores or stored
marginal likelihoods. Compare observed responses in the same order, with
identical observation powers and sampling covariance.
}
\usage{
loo_compare(x, ...)

\method{loo_compare}{brma}(x, ..., unit = "estimate")

\method{loo_compare}{RoBMA_loo}(x, ..., unit = "estimate")

\method{loo_model_weights}{brma}(x, ..., unit = "estimate",
  method = c("stacking", "pseudobma"), optim_method = "BFGS",
  optim_control = list(), BB = TRUE, BB_n = 1000, alpha = 1,
  r_eff_list = NULL, cores = getOption("mc.cores", 1))

\method{nobs}{brma}(object, ...)

\method{logLik}{brma}(object, unit = "estimate", ...)

\method{print}{logLik.brma}(x, ...)

\method{AIC}{brma}(object, ..., k = 2)

\method{BIC}{brma}(object, ...)

\method{bf}{brma}(x1, x2, log = FALSE, ...)

\method{bayes_factor}{brma}(x1, x2, log = FALSE, ...)

\method{print}{bf.brma}(x, digits = NULL, scientific = TRUE, ...)

\method{as.data.frame}{bf.brma}(x, row.names = NULL, optional = FALSE, ...)

\method{post_prob}{brma}(x, ..., prior_prob = NULL, model_names = NULL)
}
\arguments{
\item{x, x1, x2, object}{A fitted analysis or, where appropriate, a stored
predictive comparison result, log-likelihood matrix or repeated Bayes factor.}
\item{...}{Other analyses for comparison. Evidence comparisons require
\code{\link{add_marglik}()} on each analysis.}
\item{unit}{The predictive deletion unit, \code{"estimate"} or \code{"cluster"}.}
\item{method}{Predictive stacking or pseudo-Bayesian model averaging.}
\item{optim_method, optim_control}{Stacking optimization settings.}
\item{BB, BB_n, alpha}{Bayesian bootstrap settings for pseudo-BMA.}
\item{r_eff_list, cores}{Retained for compatibility with \pkg{loo}.
The optimizer ignores these when using stored scores.\cr
Set relative efficiencies and parallel execution in \code{\link{add_loo}()}.}
\item{k}{Penalty parameter of the AIC generic. AIC is unavailable.}
\item{log}{Whether to express the Bayes factor in natural logarithms.}
\item{digits}{Number of decimal places for the printed Bayes factor summary. By default, three, and Bayes factors have digits that suit their size.}
\item{scientific}{Use \code{1.234 x 10^6} notation for large or very small Bayes factors.}
\item{row.names, optional}{Data-frame coercion settings. The \code{stringsAsFactors} option can be supplied through \code{...}.}
\item{prior_prob}{Nonnegative prior model weights in model order.
Omitting them assigns equal prior mass to each model.}
\item{model_names}{Optional names in model order.}
}
\details{
\code{logLik()} provides posterior pointwise log likelihoods. Neither
AIC nor BIC is defined because there is no maximized scalar likelihood.
For predictive comparisons all models must share the same deletion unit,
retained conditioning context and cluster partition. Estimate-level
scores that integrate Gaussian effects analytically and those of
independent Gaussian fits both condition on the remaining data.
Scores retaining latent effects additionally require the same declared
conditioning context. Do not mix LOO
and WAIC scores. Pass fitted analyses or \code{RoBMA_loo} objects directly to
\code{loo_compare()} to enforce strict RoBMA target-compatibility validation;
passing a plain \code{list} dispatches to \pkg{loo}'s default method, which
checks observation counts and RoBMA's \code{yhash} attribute. The weight
optimizer uses the aligned pointwise scores
even when sample counts differ.

The evidence generics are shared with \pkg{BayesTools}. For Bayes
factors the first model is in the numerator. Repeated bridge
estimates produce paired log differences as well as a difference between
the two medians. Shorter sets of repetitions are recycled with a warning.
Posterior model probabilities use the declared model weights and compare
log marginal likelihoods within each repetition. Additional objects of
other classes are ignored by \code{post_prob()} with a warning.
}
\value{
\code{nobs()} returns the observation count. \code{logLik()} returns
a matrix and its print method returns the matrix invisibly.
\code{loo_compare()} returns the comparison from \pkg{loo}.
\code{loo_model_weights()} returns named predictive model weights.
\code{bf()} and \code{bayes_factor()} return a Bayes factor object.
For repeated estimates the print method reports the median-based
comparison and dispersion and returns its input invisibly. The
\code{as.data.frame()} method also includes individual repetitions. \code{post_prob()} returns a vector of posterior model
probabilities or a matrix with one row per repetition.
}
