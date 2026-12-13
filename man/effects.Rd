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
\description{Prediction evaluates the fitted linear predictor. Marginal means use a common grid. Hypotheses compare one named coefficient or level against a number or another level. Point-null tests on fitted models use qCMDE by default. Marginal means use the method selected when preparing them.}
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

hypothesis(object, ...)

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
\item{unit}{Estimate-level scores or, with the cluster argument, joint scores for deleting a whole cluster. Gaussian cluster scores use analytic integration. For count and selection models the cluster score integrates a fresh common deviation over the product of conditional likelihoods. Refined quadrature must agree within 1e-5 log units. An unresolved score raises an integration error.}
\item{newdata}{A new data frame or TRUE to average the design rows.}
\item{type}{Choose terms, scale, location, estimate or response for prediction. For marginal results select averaged or conditional.}
\item{as_measure, output_measure, transform}{For count responses, use as_measure = FALSE for raw counts. Where applicable change between SMD, OR (log odds), COR and ZCOR, and use EXP for log-ratio measures. Marginal summaries convert each draw and plot densities include the Jacobian. Marginal hypotheses and null values use fitted units.}
\item{probs}{Requested quantile probabilities.}
\item{bias_adjusted}{Remove the regression bias adjustment from the predictor.}
\item{quiet}{Suppress optional messages.}
\item{conditional}{Condition on the effect for prediction or on the final contrast event for inference.}
\item{V_new, conditioning_depth}{Sampling covariance for new Gaussian responses and conditioning at marginal, cluster or estimate depth for fitted observations.}
\item{parameter}{Term to evaluate.}
\item{null_hypothesis}{Point-null value for marginal means.}
\item{bf}{Include marginal Bayes factors.}
\item{normal_approximation, levels}{Use a Normal approximation to a continuous marginal, or select a subset of named levels.}
\item{density_method, density_control}{Select KDE, normal approximation, qCMDE or IWMDE. See \code{\link{density_diagnostics}} for supported controls and limitations.}
\item{hypothesis}{One or more affine comparisons such as g[a] = g[b], mu = 0 or -0.1 <= mu <= 0.1.}
\item{component}{Use auto, mods (or location), scale or random. Specify a component or prefix when names overlap.}
\item{standardized_coefficients}{Use fitted standardized coordinates. Required for a direct test of the fitted SD intercept if the original intercept also depends on log-scale slopes.}
\item{logBF}{Report logarithmic Bayes factors.}
\item{BF01}{Reverse the Bayes factor.}
\item{seed}{Reserved for stochastic methods.}
\item{n_samples}{Reserved for simulation-based prior estimation.}
\item{include_densities, include_probabilities, include_method, include_pairwise}{Show the densities, region probabilities or selected method. For three or more disjoint hypotheses separated by vs, compare each with an equally weighted mixture of the others. The pairwise option adds all pairwise comparisons as an attribute named pairwise.}
\item{sample_extend}{Additional draws per chain.}
\item{adapt}{Adaptation when rebuilding chains.}
\item{recompute}{Recompute stored results or drop them.}
\item{convergence_checks}{Optional new convergence thresholds.}
\item{formula., slab, autofit_control, parallel, cores, silent, evaluate}{Update supports extension of the existing model in a single process.}
\item{...}{Arguments passed to the specific method.}
}
\value{A matrix of log scores or predictions, a marginal analysis, a grid with its joint draws, a hypothesis table or an extended fit. A hypothesis table reports the requested orientation and logarithmic scale in BF and an explicitly labelled column. Its raw_BF and raw_log_BF attributes retain the evidence in favor of the alternative before reorientation. Conversion with as.data.frame retains one oriented column (BF10, BF01, logBF10 or logBF01) and appends any pairwise comparisons.}
