\name{interpret}
\alias{interpret}
\alias{interpret.brma}
\alias{interpret.default}
\alias{print.interpret.brma}
\alias{selection_cache_info}
\alias{remove_selection_cache}
\alias{selection_sampler_info}
\alias{selection_sensitivity_diagnostics}
\alias{add_selection_sensitivity_diagnostics}
\title{Report estimates, inspect selection facilities and evaluate context sensitivity}
\description{
Interpret the estimates and model comparisons of a fitted analysis. For a fitted
Gaussian selection model, quantify how the reporting mechanism would reweight
a retained random effect if that effect were integrated before normalization.
}
\usage{
interpret(object, ...)

\method{interpret}{brma}(object, output_measure = NULL, transform = NULL,
  conditional = FALSE, scope = "core", probs = c(0.025, 0.975),
  central = NULL, priors = FALSE, digits = NULL, scientific = TRUE, ...)

\method{interpret}{default}(object, ...)

\method{print}{interpret.brma}(x, digits = NULL, scientific = NULL, ...)

selection_cache_info(clear = FALSE, component = c("all", "exact", "coarse"))

remove_selection_cache(object)

selection_sampler_info(clear = FALSE, fit = NULL)

selection_sensitivity_diagnostics(object, max_posterior_samples = 256L,
  latent_samples = 512L, seed = 1L, integration_control = NULL)

add_selection_sensitivity_diagnostics(object, ...)
}
\arguments{
\item{object, fit}{A current fitted analysis. Omit \code{fit} for process information.}
\item{x}{An interpretation result.}
\item{output_measure, transform}{Display settings for the pooled effect,
as in \code{\link{pooled_effect}()}.}
\item{conditional}{Summarize estimates conditional on inclusion.}
\item{scope}{Use \code{"core"} for component evidence and pooled estimates,
\code{"all"} for all sections, or a vector of \code{"components"},
\code{"estimates"}, \code{"moderators"}, \code{"scale"} and \code{"bias"}.}
\item{probs}{Two probabilities defining the credible interval.}
\item{central}{Choose \code{"mean"} or \code{"median"}. The default reports
the posterior mean, or the kernel mode for an exponentiated pooled effect.}
\item{priors}{Include the fitted prior declarations after the interpretation.}
\item{digits}{Number of decimal places to print. By default, three, and Bayes factors have digits that suit their size. The records retain unrounded values.}
\item{scientific}{Use \code{1.234 x 10^6} notation for large or very small Bayes factors.}
\item{clear}{Request a process-level reset. This direct JAGS runtime does
not maintain native RoBMA counters. Use \code{FALSE} with a fit.}
\item{component}{Choose all cache components or one named component.}
\item{max_posterior_samples}{Maximum number of evenly spaced posterior rows.
Use an integer of at least ten, or \code{Inf} to use every row.}
\item{latent_samples}{Number of fresh pre-selection contexts per evaluated
posterior row. Supply an integer of at least two.}
\item{seed}{Nonnegative integer simulation seed. The caller's RNG state is restored.}
\item{integration_control}{Optional selection integration controls. The current
independent Gaussian event probabilities use analytic Normal CDFs.}
\item{...}{Interpretation method arguments or sensitivity simulation settings.}
}
\details{
With a fitted object the sampler report includes a \code{movement}
attribute for discrete model choices. It gives the number of draws
in each declared state and total switch count per component and chain,
including unvisited states. A constant chain can reflect overwhelming
evidence or poor mixing. Inspect the other chains and try alternative
parameterizations before interpreting a boundary estimate.

Exact likelihoods and coarse proposals use distinct keys in one bounded
process-local cache. Each component may use the available budget. The
automatic limit is the smaller of one quarter of available memory and
4 GiB. Set \code{selection.cache_max_bytes} to zero to disable caching.
With \code{selection.cache_retain = TRUE}, the fitted object stores the
cache. Saved entries increase memory use and file size.
Compatible entries are restored when extending a fit, within the current
byte limit. Removing the saved cache preserves the posterior and sampler
reports.

Without a fit, the sampler report counts process-local corrections since
the last reset. With a fit it aggregates corrected samplers over chains
and extensions. Counts for sampling exclude adaptation and include burn-in
and iterations between thinned draws. The judged rate is the acceptance
fraction to the power 1/d, where d is the number of directions capped
at four, or one for elliptical slice sampling. The minimum
covers samplers with at least 1,000 proposals. Undefined rates are missing.
The \code{requested}, \code{effective} and \code{assignments} attributes
separate settings from actual sampler ownership. \code{details} records
the individual samplers, adaptation outcomes, exact updates and prior
refreshes. The fitted report separates \code{sampling_ordinary} from
\code{sampling_simulated} corrections, with accepted counts in
\code{sampling_ordinary_accepted} and \code{sampling_simulated_accepted}.
The corresponding columns of \code{details} omit the \code{sampling_}
prefix. Each reported sweep correction counts once. Additional shift
and scale moves do not enter these counts. A simulated correction attempts
auxiliary draws for at least one block, even if other blocks use integration
or an attempt limit leads back to integration. Older exchange reports
without these counts retain their original totals. The split is missing
for those runs and for any aggregate including them.
\code{probabilities} contains the requested transition-time
probabilities aligned with the retained draws. The \code{nested_weights}
attribute describes any shared weight coordinates.

The sensitivity calculation draws fresh values from the pre-selection
distribution of each retained Gaussian source. Connected groups share the
same source draws. Each normalization event contributes once to its
connected block, preserving its fitted publication rule. The resulting
weights \eqn{W} give the ratio of reporting laws up to normalization.
The reported effective sample fraction is \eqn{E(W)^2/E(W^2)}. Total variation
is half the mean absolute deviation of the normalized weights from one.
The diagnostic also reports the interquartile range of log weights and
conditional Monte Carlo uncertainty. With no retained context, reweighting is
constant and the comparison is marked inapplicable. Unreported numerical
integration diagnostics are marked missing.

A maximum posterior-median total variation above 0.05 produces a message,
and a value of at least 0.10 produces a warning. A stored comparison is
reused on request and recalculated after extension with its saved settings.
}
\value{
\code{interpret()} returns a printable character vector carrying a
\code{records} data frame of estimates, intervals and evidence.
The print method returns it invisibly. Process and sampler information
are data frames. The sensitivity result has one row per connected set of
observations with summary quantiles and simulation budgets. Its
\code{target} and \code{settings} attributes describe the comparison.
The add and remove functions return a fitted analysis.
}
