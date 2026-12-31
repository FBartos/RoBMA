\name{plot_prior}
\alias{plot_prior}
\alias{plot_prior.brma}
\alias{plot_prior.bt_law}
\alias{plot_prior.bias_mechanism}
\alias{print_prior}
\alias{print_prior.brma}
\alias{print_prior.bt_law}
\alias{print_prior.bias_mechanism}
\alias{plot.only_priors.brma}
\alias{print.only_priors.brma}
\alias{lines.bias_mechanism}
\alias{plot.bias_mechanism}
\alias{print.bias_mechanism}
\title{Inspect declared and projected prior laws}
\description{
Plot a standalone law or a model term. An analysis created with
\code{only_priors = TRUE} supports the same prior queries without any
posterior draws.
}
\usage{
plot_prior(x, ...)
\method{plot_prior}{brma}(x, parameter = "mu", parameter_mods, parameter_scale,
  standardized_coefficients = TRUE, output_measure = NULL, transform = NULL,
  plot_type = "base", component = "auto", ...)
\method{plot_prior}{bt_law}(x, plot_type = "base", ...)
\method{plot_prior}{bias_mechanism}(x, plot_type = "base", ...)
print_prior(x, ...)
\method{print_prior}{brma}(x, parameter, parameter_mods, parameter_scale,
  component = "auto", ..., standardized_coefficients = TRUE)
\method{print_prior}{bt_law}(x, ...)
\method{print_prior}{bias_mechanism}(x, ...)
\method{lines}{bias_mechanism}(x, ...)
\method{plot}{bias_mechanism}(x, ...)
\method{print}{bias_mechanism}(x, ...)
\method{plot}{only_priors.brma}(x, ...)
\method{print}{only_priors.brma}(x, ...)
}
\arguments{
\item{x}{Fitted analysis, prior-only analysis or declared prior.}
\item{parameter}{One or more terms. Printing with no selection shows
the available priors.}
\item{parameter_mods, parameter_scale}{A term in the location or scale
predictor, respectively.}
\item{component}{Choose \code{"auto"}, \code{"mods"}, \code{"location"},
\code{"scale"}, \code{"bias"} or \code{"random"} to resolve names.}
\item{standardized_coefficients}{Use the fitted design coordinates. False
projects supported terms to the original predictor basis.}
\item{output_measure}{Optional output units for a fitted location
intercept. Conversion includes the density Jacobian.}
\item{transform}{Use \code{"exp"} or \code{"tanh"} to change the display
scale. The density includes the change of variables.}
\item{plot_type}{Either \code{"base"} or \code{"ggplot"}.}
\item{...}{For printing, \code{silent = TRUE} retrieves the selected law
without writing to the console. Set \code{digits} to an integer from
1 through 22 for the number of significant digits in printed scalar laws. Both plots and overlays accept
\code{as_data = TRUE} to prepare the numerical payload only. For plotting, supply \code{n_points},
\code{prior_range} in source units, or display arguments to
\code{\link{draw_plot}}.}
}
\details{
For \code{parameter = "bias"}, selection branches give the weight band and
PET or PEESE branches give the effect-size shift as a function of the standard
error, measured from zero. When both mechanisms are present they use separate
panels. Select PET or PEESE directly for the scalar coefficient distribution.
Standalone \code{prior_PET()} and \code{prior_PEESE()} objects default to the
implied effect-size band over standard error (\code{type = "mechanism"}); pass
\code{type = "density"} to plot the scalar slope density instead.
\code{prepare_plot(x, "prior", c("mu", "tau"))} stores both prior panels
in the same detached record.

Student factor contrasts use the joint radial scale, including its
degrees of freedom. The displayed prior of a partial ordered level
integrates over the corresponding beta sum of Dirichlet increments.
The smooth portions of hierarchical shrinkage and allocated SD priors
are computed by deterministic quadrature over their declared scale laws.
This display approximation does not enter posterior inference. The
plot omits flagged singularities at zero and represents atoms separately.

For a scale regression, \code{"log_tau_intercept"} returns the log-SD
intercept. \code{"exp(intercept)"} and \code{"tau"} display its natural
scale. With \code{standardized_coefficients = FALSE} the distribution
includes the shift from centering of Gaussian slopes.
For random effects, select the quantity by name, e.g.
\code{"tau(x)"}, \code{"tau2_prop(x)"} or \code{"rho(intercept,x)"}.
Use \code{component = "random"} to disambiguate a selection.
Explicit independent SD priors apply to each coefficient axis. With
several random blocks, qualify the selector, for example
\code{"study: tau(intercept)"}. For identical independent half-normal
SD laws, the squared root-mean-square SD has a gamma law. Variance shares
and multipliers are also available without a declared allocation for
these axes and for fixed SDs with a positive sum of squares.
For independently switched random intercepts use \code{tau_total} and
\code{tau2_total} for the retained SD and variance. Standalone prior
plots and printing currently show the pre-switch laws for \code{tau}
and \code{tau2}.
Prepare an independent plot record with
\code{prepare_plot(x, "prior", parameter)}. The continuous curve includes its
probability weight, while point masses appear separately. The location prior
of a factor uses its fitted contrasts. Linear combinations of untruncated
Normal and point laws use their exact mixture distribution. A cumulative
weight prior uses the marginal beta law of a Dirichlet tail sum.
}
\value{
Printing returns the selected law or projected components invisibly. A
weightfunction projection gives the cuts and marginal summaries. Plotting
returns an invisible base result or a ggplot object. A multiple-term request
returns a named list.
}
\examples{
law <- prior("normal", list(0, 1))
print_prior(law)
panel <- prepare_plot(law, "prior")
draw_plot(panel)
}
