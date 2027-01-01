\name{effects}
\alias{log_lik}
\alias{log_lik.brma}
\alias{predict.brma}
\alias{marginal_grid}
\alias{marginal_means}
\alias{marginal_means.brma}
\alias{hypothesis}
\alias{hypothesis.default}
\alias{hypothesis.brma}
\alias{hypothesis.marginal_means.brma}
\alias{update.brma}
\title{Evaluate an analysis and construct marginal contrasts}
\description{Prediction evaluates the fitted linear predictor. Marginal means use a common grid. Hypotheses compare one named coefficient or level against a number or another level. Point-null tests on fitted models use qCMDE by default. Tests of marginal means use the method selected when preparing them, which is also qCMDE by default. Change the default with \code{\link{RoBMA.options}(default_density_method.hypothesis = )}.}
\usage{
log_lik(object, ...)

\method{log_lik}{brma}(object, unit = "estimate", ...)

\method{predict}{brma}(object, newdata = NULL, type = "terms", as_measure = TRUE, output_measure = NULL,
    transform = NULL, probs = c(0.025, 0.5, 0.975), bias_adjusted = TRUE, quiet = FALSE,
    conditional = FALSE, V_new = NULL, conditioning_depth = "marginal", new_groups = NULL,
    R, ...)

marginal_grid(object, parameter)

marginal_means(object, ...)

\method{marginal_means}{brma}(object, hypothesis_control = list(), ..., n_samples = 10000,
    output_measure = NULL, transform = NULL, bf = NULL, parameter = NULL, type = NULL,
    levels = NULL)

hypothesis(object, ...)

\method{hypothesis}{default}(object, hypothesis, ...)

\method{hypothesis}{brma}(object, hypothesis, component = "auto", standardized_coefficients = FALSE,
    conditional = TRUE, logBF = FALSE, BF01 = FALSE, seed = NULL,
    density_method = RoBMA.get_option("default_density_method.hypothesis"),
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
\item{object}{Current fitted analysis or marginal result.}
\item{unit}{Estimate-level scores or, with the cluster argument, joint scores for deleting a whole cluster. Gaussian cluster scores use analytic integration. For counts the cluster score integrates a fresh common deviation over the product of conditional likelihoods. Selection scores retain sources declared conditional and integrate the declared population sources. Deleting a sampling-conditioned observation also removes its realized error. Refined count quadrature must agree within 1e-5 log units. An unresolved score raises an integration error.}
\item{newdata}{A new data frame or TRUE to average the design rows.}
\item{type}{Choose terms, terms.scale, scale, location, blup, cluster, estimate or response for prediction. For marginal results select averaged or conditional. For a single model with a spike-and-slab prior both average over the spike.}
\item{as_measure, output_measure, transform}{For count responses, use as_measure = FALSE for raw counts. Where applicable change between SMD, OR (log odds), COR and ZCOR, and use EXP for log-ratio measures. Marginal summaries convert each draw and plot densities include the Jacobian. Marginal hypotheses and null values use fitted units.}
\item{probs}{Requested quantile probabilities.}
\item{bias_adjusted}{Remove the regression bias adjustment from the predictor.}
\item{quiet}{Suppress optional messages and the warnings about groups in \code{newdata}.}
\item{conditional}{Condition on the effect for prediction or on the final contrast event for inference. For a single model with a spike-and-slab prior, inference averages over the spike with either setting, and conditional prediction is not available.}
\item{V_new}{Sampling covariance for new Gaussian responses and unadjusted selection predictions.}
\item{new_groups}{Labels of new groups or clusters in \code{newdata} that several rows share, if \code{conditioning_depth} keeps fitted effects.}
\item{R}{Known covariance of the groups in \code{newdata} for a model fitted with \code{R}, a matrix or a list with the
names of \code{R}. It has the rows and columns of the fitted groups, with the covariances of the fit, and of new ones.
\code{Rscale} applies to it as in the fit, where \code{"cor0"} and \code{"cov0"} subtract the minimum of the fitted matrix.
If omitted, the matrix of the fit is used. With \code{conditioning_depth = "declared"}, new groups are predicted from the
fitted effects of their relatives. By default they have the covariances of \code{R} only between each other.}
\item{conditioning_depth}{Fitted effects to keep: \code{"marginal"} for none, \code{"cluster"} for the effects of \code{cluster}, \code{"estimate"} for all effects or \code{"declared"} for those of all labelled groups. See Details for its use with \code{newdata}.}
\item{parameter}{Term to evaluate or name of a standalone sample.}
\item{hypothesis_control}{Options of the test in the summary of the marginal means, a list of any of
\code{hypothesis}, a single hypothesis in which \code{.} is the marginal mean of the row (\code{". = 0"} by default),
\code{conditional}, and \code{density_method} and \code{density_control}, which do not affect plots. Each has the meaning of the argument of \code{hypothesis()}. For example,
\code{". > 0"} tests a direction, \code{"-0.1 < . < 0.1"} an interval, and \code{". = f[a]"} the difference from the level
\code{a} of \code{f}. The values are on the fitted scale, also if the summary is transformed. Use \code{hypothesis()} on the marginal means for several hypotheses.}
\item{bf}{Include marginal Bayes factors.}
\item{levels}{Select a subset of named levels.}
\item{density_method, density_control}{Select KDE, normal approximation, qCMDE or IWMDE. All of them compare the posterior with the exact prior density, for a divided total heterogeneity (\code{prior_R2()}) with a precise numerical one. KDE smooths a peak of the posterior, so prefer qCMDE wherever it is available. The normal approximation can be inaccurate at a limit of the parameter, such as an allocation of zero. The option \code{default_density_method.hypothesis} sets the default, which is qCMDE. If \code{NULL}, tests of marginal means use the estimator of their summary. See \code{\link{RoBMA.options}}. If the posterior density at the null hypothesis cannot be estimated, the Bayes factor is missing and has a note. See \code{\link{density_diagnostics}} for supported controls and limitations.}
\item{hypothesis}{One or more affine comparisons such as \code{g[a] = g[b]},
\code{mu = 0} or \code{-0.1 <= mu <= 0.1}. A whole factor expands to
its constituent levels. A structural reference without a testable density
produces an unavailable row. Explicit indices such as \code{g\{1\}}
refer to contrast coordinates. Named cells such as \code{g:f[g=a,f=v]}
select interaction levels. Use \code{!}, \code{&} or \code{|} to combine
inequalities on the same scalar quantity.}
\item{component}{Use auto, mods (or location), scale, random or bias. Specify a component or prefix when names overlap.}
\item{standardized_coefficients}{Use fitted standardized coordinates, including the fitted origin of a scale regression. On the original basis, log-SD intercept tests integrate Normal slope shifts. Multipliers enter marginal predictions once per draw. Products with stochastic modifiers require a joint prior for inference.}
\item{logBF}{Report logarithmic Bayes factors.}
\item{BF01}{Reverse the Bayes factor.}
\item{seed}{Reserved for stochastic methods.}
\item{n_samples}{Reserved for simulation-based prior estimation.}
\item{include_densities, include_probabilities, include_method, include_pairwise}{Show the densities, region probabilities or selected method. For three or more disjoint hypotheses separated by vs, compare each with an equally weighted mixture of the others. When \code{include_pairwise = TRUE}, the result is a \code{bt_table_set} containing the main \code{hypothesis} table and a \code{hypothesis/pairwise} table (also accessible via \code{$pairwise}).}
\item{sample_extend}{Additional draws per chain or \code{"auto"} for one extension sized from current convergence diagnostics.}
\item{adapt}{Adaptation when rebuilding chains.}
\item{recompute}{Recompute stored results or drop them.}
\item{convergence_checks}{Optional new convergence thresholds.}
\item{formula., slab, autofit_control, parallel, cores, silent, evaluate}{Update study labels and execution settings or extend the existing
fit in turn or in parallel threads. Without \code{sample_extend},
settings changes leave the draws and existing results intact. Partial
control lists override only the named settings. Keep \code{formula.}
null and \code{evaluate} true.}
\item{...}{Arguments passed to the specific method.}
}
\details{
For predictions, \code{type = "terms"} evaluates fixed location effects.
For random formulas, \code{terms.scale} and
\code{fitted(component = "scale")} return named components. The
\code{scale} shortcut returns their variance-additive total at each row.
Use \code{"terms.scale"} for row-specific heterogeneity, \code{"estimate"}
for a true effect including latent uncertainty and \code{"response"} to
simulate observations. \code{newdata = TRUE} evaluates a pooled target
and excludes responses. A pooled random-effect scale can contain several
components. Explicit prediction data can be a data frame or a named list.

With \code{type = "estimate"} and \code{type = "response"},
\code{conditioning_depth} decides which fitted effects a prediction can keep:
\itemize{
\item \code{"marginal"}, the default, predicts new studies. All effects are drawn
anew, also if a label in \code{newdata} matches a fitted group. Rows with the
same label share an effect. A warning says so if \code{newdata} names fitted groups or
\code{new_groups} is given, unless \code{quiet = TRUE}. The prediction interval of
\code{metafor::predict.rma()} is for a new study too.
\item \code{"cluster"} keeps the effects of \code{cluster} and draws new estimates
within the clusters.
\item \code{"estimate"} keeps all fitted effects. With \code{newdata} it needs a
model with a random formula, whose groups have labels.
\item \code{"declared"} lets the labels alone decide in every model. It equals
\code{"estimate"} with a random formula, \code{"cluster"} with \code{cluster} and
\code{"marginal"} in a model without group labels.
}
At every depth that accepts \code{newdata}, the original data give predictions from the
same distribution as no \code{newdata}. For known sampling covariance, responses also need \code{V_new}.
Two defaults of glmmBMA differ. Its predictions keep the effects of all fitted groups, and its
\code{type = "response"} is the expected response, not a new observation.

At declared, cluster and estimate depth, the labels in \code{newdata} decide which rows
have a fitted effect:
\itemize{
\item A group in the fitted data keeps its fitted effect.
In nested groups, such as \code{~ 1 | study/estimate}, a fitted study with
\code{NA} as the estimate is a new estimate of that study.
\item With \code{NA}, or without the grouping column, each row has a new
group, whose effect is drawn from its fitted distribution.
\item Rows with the same label from \code{new_groups} share one new group.
\item Any other label is an error.
}
A model without a grouping column, such as \code{brma(yi, sei)}, has no labels
of its estimates, so \code{newdata} cannot name them. If the
value of \code{cluster} was not a column of the data, supply the labels as the
column \code{cluster}. Supply all group
labels for known \code{R}. A group of \code{R}, in the fit or in \code{predict()}, without estimates is
predicted from its relatives and need not be in \code{new_groups}. A column named \code{cluster} is used only if the
fitted grouping column is missing. Use fitted levels of an indexed covariance.

\code{type = "cluster"} returns posterior draws of the location of each fitted
cluster and, like \code{type = "blup"}, requires fitted rows. With \code{newdata = TRUE}
it is the location of a new cluster.
\code{type = "blup"} returns
the draws of the true effects from \code{blup()} with the same
\code{bias_adjusted}. Without a transformation, \code{fitted()} with
\code{conditioning_depth = "estimate"} and the same \code{bias_adjusted}
returns their posterior means. Conditional inclusion filters posterior draws and
flattens the retained draws to one chain.

For explicit Gaussian response rows supply \code{sei} or \code{vi}.
For known sampling covariance supply \code{V_new} as a variance vector,
a covariance matrix, a list of square covariance blocks or a
\code{known_v_factor} object. The sampling errors must agree with the
diagonal of that covariance. This sampling error remains on the original
observation scale even for a weighted fit.

For binomial responses supply \code{n1i} and \code{n2i}, or the four
cells \code{ai}, \code{bi}, \code{ci} and \code{di}. For Poisson responses
supply \code{t1i} and \code{t2i}. New rows, marginal and cluster predictions draw
baseline rates from the prior. Estimate depth uses their fitted posterior
draws. Set \code{as_measure = FALSE} to return both arm counts per row.

With \code{bias_adjusted = FALSE}, regression offsets depend on the
target sampling errors. A fit with exempt rows requires logical
\code{bias_exempt} flags in new data when applying the bias mechanism.
At cluster and estimate depth, unadjusted selection predictions keep the effects of fitted groups. They sample
a fresh publication event and then reconstruct its latent effects conditional on the selected response.
Grouped best-result selection uses the declared publication identifier.
For a product event with a common Gaussian factor and independent residuals,
the sampler tilts the common factor by all eligible interval normalizers
before drawing conditionally independent outcomes. Exempt outcomes retain
the same factor without contributing a weight. The joint sampler corrects
weighted Gaussian proposals by rejection,
with a per-block budget equal to \code{max_points_per_scramble} times
\code{scrambles} from the selection controls.
}
\value{A matrix of log scores or predictions, a marginal analysis, a grid with its joint draws, a hypothesis \code{bt_table} (or \code{bt_table_set} when \code{include_pairwise = TRUE}), or an extended fit. A hypothesis table stores the requested orientation and logarithmic scale in a single numeric \code{BF} column, while \code{metadata$raw_BF}, \code{metadata$raw_log_BF}, and sparse \code{cells} records retain the canonical \code{log_bf10} evidence and any bound operators. Conversion with \code{as.data.frame()} exports one oriented column (\code{BF10}, \code{BF01}, \code{logBF10}, or \code{logBF01}) and appends pairwise rows when present.}
