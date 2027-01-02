\name{density_diagnostics}
\alias{density_diagnostics}
\alias{density_diagnostics.default}
\alias{density_diagnostics.BayesTools_hypothesis_BF}
\alias{density_diagnostics.RoBMA_density_ordinate_error}
\alias{hypothesis_quantities}
\alias{hypothesis_quantities.brma}
\alias{bf_hypothesis}
\alias{BF_hypothesis}
\alias{summary.marginal_means.brma}
\alias{print.summary.marginal_means.brma}
\alias{print.marginal_means.brma}
\alias{as.data.frame.summary.marginal_means.brma}
\title{Inspect tested quantities and the reliability of density estimates}
\description{
List candidate quantities of a model or inspect the numerical evidence for
one or more likelihood-aware point tests. The two hypothesis aliases call
\code{hypothesis()}.
}
\usage{
density_diagnostics(object, ...)

hypothesis_quantities(object, ...)

\method{hypothesis_quantities}{brma}(object, transform_scaled = NULL, ...)

bf_hypothesis(object, ...)

BF_hypothesis(object, ...)

\method{summary}{marginal_means.brma}(object, type = NULL, probs = c(0.025, 0.5, 0.975),
  logBF = FALSE, BF01 = FALSE, bf = NULL, output_measure = NULL,
  transform = NULL, ...)

\method{print}{summary.marginal_means.brma}(x, digits = NULL, scientific = TRUE, ...)

\method{print}{marginal_means.brma}(x, ..., digits = NULL, scientific = TRUE)
}
\arguments{
\item{object, x}{An analysis, a marginal result, a hypothesis table or a caught
\code{RoBMA_density_ordinate_error}, as appropriate.}
\item{digits}{Number of decimal places for printed values. By default, three, and Bayes factors have digits that suit their size.}
\item{scientific}{Use \code{1.234 x 10^6} notation for large or very small Bayes factors.}
\item{...}{Hypothesis arguments for aliases, summary/print options, or unused.}
\item{transform_scaled}{Evaluate original predictor units. The default is true.}
\item{type}{Averaged or conditional marginal summaries.}
\item{probs}{Quantile probabilities for the marginal draws.}
\item{logBF, BF01}{Use logarithms or reverse the Bayes factor.}
\item{bf}{Show Bayes factors. In model-averaged analyses they condition on the inclusion of a contributing term,
unless \code{hypothesis_control} of \code{\link{marginal_means}} has \code{conditional = FALSE}. For a single
model with a spike-and-slab prior they average over the spike.}
\item{output_measure, transform}{Override the display conversion stored with the result. The hypothesis and marginal null values remain on the fitted scale.}
}
\details{
The estimator qCMDE averages separately normalized row conditionals.
For an untruncated Gaussian likelihood with Normal coefficient priors,
conditional Normal probabilities supply exact normalizers, including
the effect of finite prior support. Other rows evaluate the fitted
likelihood with fixed nuisance draws. IWMDE uses a normalized proposal
times the ratio of the candidate and sampled conditional kernels.
If \code{prior_R2()} divides the total heterogeneity between the moderators and the random effects,
IWMDE averages the normalized conditionals of these parts, as qCMDE does.
It also does so for an SD in original units if the models differ in scale moderators that move its value.
Then both methods use draws of every such model, which can be more than the row budget.
IWMDE is unavailable for GLMMs. Use qCMDE for their likelihood-aware ordinates.

The row budget is chosen before evaluating the estimator. Reliability
warnings report small effective sample size, concentrated contributions,
or poor Monte Carlo precision. Increasing the budget or using all rows can
reduce the subsampling component of this uncertainty. A failed numerical
stability check yields a typed error with a diagnostic record.
The hypothesis table retains precision warnings for the point ordinates on
both sides of each comparison. In \code{density_diagnostics()},
\code{bf_grade_met} requires both precision targets, an available estimate,
no reliability warnings and a directly assessed uncertainty rather than
a bound for a subset of active mixture rows.
For a region, \code{BF_error} is a percentage obtained from the joint
delta-method scores on the original chains. Rows outside the conditioning
event have zero influence. \code{\link[BayesTools]{bt_mean_mcse}} accounts
for serial correlation and disagreement among chain means. A bare vector
is treated as one ordered chain. For comparisons involving points, the
weighted standard errors of point estimates are added to the region
error as a conservative bound when covariance is unknown. The reported error excludes prior uncertainty and uncertainty from fitting
the IWMDE proposal. The continuous density excludes structural point masses.
A prior atom at the tested point precludes a Savage-Dickey comparison.

Fixed-scale ridge coefficients use a Normal law. A ridge group with an
inverse-chi scale has a shared Student distribution and conditional Normal
coefficients. The posterior ordinate conditions on the scale sampled for
that group. Changing an ordered factor's total moves its increments
together. For supported contrasts involving random intermediate shares,
the calculation conditions on the shares, varies them given the total,
or integrates both jointly. If the contrast depends on the shares of an
interaction of ordered factors, use KDE or test the total. Tests involving
other learned shrinkage scales require a joint prior and are unavailable.
Direct scalar correlations use the correlation scale even if a prior is
declared on Fisher z or logit units. Rows with structurally zero random
variation do not define a correlation. For a two-axis unrestricted covariance,
a centered intercept and slope induce a nonlinear original correlation.
The calculation conditions on one fitted coordinate and applies
the corresponding density Jacobian. For weak centering shifts it
conditions on the intercept variance share and accounts for both
monotone branches of the correlation map. For larger shifts it
conditions on the fitted correlation.
Use \code{standardized_coefficients = TRUE} to test the fitted correlation.
Other SDs and correlations that depend on the origin of the predictors, such as those next to
several random slopes, have a prior that is computed numerically from the priors of the fitted
parameters. Test a point with \code{density_method = "KDE"}. An SD that is a sum of several fitted ones
has no test at zero. Test its terms with \code{standardized_coefficients = TRUE} or, if they
divide one total, compare the models with and without the random effect instead.

Explicit independent SD declarations retain the separate SD law on
every coefficient axis. For independent half-Normal SDs with a common
scale, the squared proportions have a Dirichlet law with concentration
one half per axis. Tests of such a proportion preserve the sampled sum
of squares and the relative proportions among the other coordinates.

For a variance split, use \code{tau2_prop(study)} for the realized
proportion of variation and \code{tau_total} for the overall SD.
A flat Dirichlet allocation induces beta marginals. Changing a share
keeps the relative weights of its siblings fixed. Independently excluded
components can create exact atoms at zero and one. Their masses remain
part of an unconditional test. Proportions are undefined if all components
are absent. Positive variance tests use the SD and transform the reported
densities by the Jacobian. Pairwise correlations in an unrestricted
matrix use the fitted partial correlations and the marginal correlation
law. With a random intercept and slope in one of several independent
blocks, \code{study: tau(intercept)} uses both the study's allocation and
the intercept's share within the study. The label \code{tau(study)}
measures the SD of the entire block. For example, \code{lab: rho(intercept,x)} selects the
correlation within a named block even if other blocks have correlations.
A coefficient multiplier is defined without its block. Conditional
results use the draws that include the block. Its proportion of the block
variance requires a positive block SD.

For nested allocations, \code{split: tau_total} denotes the SD at the
named split. \code{split: tau2_prop(study)} denotes the fraction local
to that split. With several separate allocations, the names of an
allocation refer to the realized variance of all its blocks instead. The unqualified \code{tau2_prop(study)} reports a share
of the full retained variance. Conditional proportions require positive
root variance, the target component, and at least one competing
component in the same split to be active, without conditioning on
unrelated outside splits; in a split with three or more gated siblings,
conditional sibling proportions can therefore average over different
active sub-splits and need not sum to one. Block SDs depend only on
gates along their own paths. An ungated
sibling remains active when its neighbour closes. The prior integrates
each independent fraction once, using the Gamma law of the negative log
product for uniform fractions. Beyond two independent fractions, point
tests remain available for products of full beta laws, including uniforms
on the unit interval. The general fallback for other or truncated
fractions supports only region tests at this depth.
A global share that mixes distinct scale paths or lower-level exclusions
requires a different calculation. Use a block SD or a local share.

In models with predictors, \code{mu} and \code{tau} are the adjusted effect and
heterogeneity, as in \code{\link{summary_heterogeneity}}. Continuous predictors are at
their mean if the fitting call scaled them, which is the default. With
\code{standardize_continuous_predictors = FALSE} they are at zero, as fitted. This holds
for both values of \code{standardized_coefficients} and for the other names of an
SD, such as \code{tau2}, \code{tau(study)} and \code{tau_study}. The names
\code{intercept} and \code{exp(intercept)} are the rows of \code{\link{summary.brma}}.
They are at zero of the predictors in original units, and at the mean with
\code{standardized_coefficients = TRUE}. In original units, the effect at a predictor
value of three is \code{intercept + 3 * x}, and the prior ordinate of \code{exp(intercept)} integrates
over the declared Normal mixture of slope shifts, so that a fixed SD at the mean can
have a continuous prior at zero. The reported log-scale
intercept omits states where the SD is zero.
For component-specific
scale models, names such as \code{study: exp(intercept)}, \code{log_tau_study_intercept}
and \code{log_tau_study_x} identify the SD intercept, its logarithm and the
slope of the named predictor. Use \code{PET} and \code{PEESE} for bias slopes. Unconditional tests
include the structural zero mass of branches lacking the requested slope.

For a continuous point-null hypothesis the null nuisance prior must be
the conditional prior induced by the unrestricted model at that point.
The density ratio is not valid for an independently chosen nuisance prior.

\code{density_control} accepts \code{samples} (an integer at least 20 or
\code{Inf}), \code{n_points}, \code{normalization_points},
\code{normalization_prob}, \code{target_relative_mcse} and
\code{display_grid} (adaptive or uniform). A Bayes factor of a model with
normal conditional densities uses all draws if \code{samples} draws include
too few of a component of the priors. Numerical rows integrate over
the full declared support. \code{normalization_prob} raises the minimum
resolution as it approaches one.
}
\value{
A data frame of diagnostics or quantity availability, a hypothesis result
or a table of marginal mean estimates, credible intervals (\code{CI_*}),
prediction intervals (\code{PI_*}), and optional Bayes factors. For each row of
\code{summary.marginal_means.brma()}, prediction intervals invert the equally
weighted posterior predictive Normal mixture formed from that row's location
draws (holding non-active continuous predictors at their training means and
averaging equally over non-active factor levels) and one new true effect at the
matching heterogeneity SD (including scale regressions, known group covariance
diagonals when the grouping level is active, and structured random-effect
designs; conditional summaries pair each retained location draw with its
corresponding heterogeneity draw). When a heterogeneous indexed covariance
(\code{hcs}, \code{har}) or unscaled known group covariance has no fitted SD at
an unobserved grid setting, the corresponding \code{PI_*} entries are \code{NA}.
KDE and pure directional
comparisons have no likelihood-aware diagnostics. Row subsetting preserves the
order and multiplicity of the corresponding ordinate records.
}
\seealso{\code{\link{hypothesis}}, \code{\link[BayesTools]{bt_ordinate}}}
