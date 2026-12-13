\name{effects}
\alias{log_lik}
\alias{log_lik.brma}
\alias{predict.brma}
\alias{marginal_grid}
\alias{marginal_means}
\alias{marginal_means.brma}
\alias{hypothesis}
\alias{hypothesis.brma}
\alias{hypothesis.marginal_means.brma}
\alias{update.brma}
\title{Evaluate an analysis and construct marginal contrasts}
\description{Prediction evaluates the fitted linear predictor. Marginal means use a common grid. Hypotheses compare one named coefficient or level against a number or another level. Explicitly select KDE for a fitted model. The default qCMDE target is unavailable in this build.}
\usage{
log_lik(object, ...)

\method{log_lik}{brma}(object, unit = "estimate", ...)

\method{predict}{brma}(object, newdata = NULL, type = "terms", as_measure = TRUE, output_measure = NULL,
    transform = NULL, probs = c(0.025, 0.975), bias_adjusted = TRUE, quiet = FALSE,
    conditional = FALSE, V_new = NULL, conditioning_depth = "marginal", ...)

marginal_grid(object, parameter)

marginal_means(object, ...)

\method{marginal_means}{brma}(object, null_hypothesis = 0, normal_approximation = FALSE, n_samples = 10000,
    output_measure = NULL, transform = NULL, bf = NULL, parameter = NULL, type = NULL,
    levels = NULL, density_method = c("KDE", "qCMDE", "IWMDE"), density_control = NULL,
    ...)

hypothesis(object, hypothesis, ...)

\method{hypothesis}{brma}(object, hypothesis, component = "auto", standardized_coefficients = FALSE,
    conditional = TRUE, logBF = FALSE, BF01 = FALSE, seed = NULL, density_method = "qCMDE",
    density_control = NULL, n_samples = 10000, include_densities = FALSE, include_probabilities = FALSE,
    include_method = FALSE, include_pairwise = FALSE, ...)

\method{hypothesis}{marginal_means.brma}(object, hypothesis, parameter = NULL, conditional = TRUE, logBF = FALSE,
    BF01 = FALSE, seed = NULL, density_method = NULL, density_control = NULL, include_densities = FALSE,
    include_probabilities = FALSE, include_method = FALSE, include_pairwise = FALSE,
    ...)

\method{update}{brma}(object, formula. = NULL, ..., sample_extend = NULL, adapt = NULL, slab = NULL,
    autofit_control = NULL, convergence_checks = NULL, recompute = c("all", "drop"),
    parallel = NULL, cores = NULL, silent = NULL, evaluate = TRUE)
}
\arguments{
\item{object}{Current fitted analysis or marginal result, as applicable.}
\item{unit}{Estimate-level likelihood.}
\item{newdata}{A new data frame or TRUE to average the design rows.}
\item{type}{Use terms for prediction. For marginal results select averaged or conditional.}
\item{as_measure, output_measure, transform}{This version reports the original model scale.}
\item{probs}{Requested quantile probabilities.}
\item{bias_adjusted}{Remove the regression bias adjustment from the predictor.}
\item{quiet}{Suppress optional messages.}
\item{conditional}{Condition on the effect for prediction or on the final contrast event for inference.}
\item{V_new, conditioning_depth}{Only the marginal target for independent studies is currently available.}
\item{parameter}{Term to evaluate.}
\item{null_hypothesis}{Point-null value for marginal means.}
\item{bf}{Include marginal Bayes factors.}
\item{normal_approximation, levels}{Reserved for additional approximation and grid settings.}
\item{density_method, density_control}{KDE uses Gaussian kernel ordinates. Other estimators and custom controls are unavailable.}
\item{hypothesis}{A comparison such as g[a] = g[b].}
\item{component}{Parameter component.}
\item{standardized_coefficients}{Use fitted standardized coordinates.}
\item{logBF}{Report logarithmic Bayes factors.}
\item{BF01}{Reverse the Bayes factor.}
\item{seed}{Reserved for stochastic methods.}
\item{n_samples}{Reserved for simulation-based prior estimation.}
\item{include_densities, include_probabilities, include_method, include_pairwise}{Optional detail fields are not yet available.}
\item{sample_extend}{Additional draws per chain.}
\item{adapt}{Adaptation when rebuilding chains.}
\item{recompute}{Recompute stored results or drop them.}
\item{convergence_checks}{Optional new convergence thresholds.}
\item{formula., slab, autofit_control, parallel, cores, silent, evaluate}{Update supports extension of the existing model in a single process.}
\item{...}{Arguments passed to the specific method.}
}
\value{A matrix of log scores or predictions, a marginal analysis, a grid with its joint draws, a hypothesis table or an extended fit.}
