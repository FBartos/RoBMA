\name{prepare_plot}
\alias{prepare_plot}
\alias{draw_plot}
\alias{plot.brma}
\alias{plot.marginal_means.brma}
\alias{plot_models}
\alias{plot_models.brma}
\alias{plot_diagnostic}
\alias{plot_diagnostic.brma}
\alias{plot_weightfunction}
\alias{plot_weightfunction.brma}
\alias{plot_pet_peese.brma}
\alias{plot_pet_peese}
\title{Prepare and display posterior plots}
\description{
Compute the coordinates of a model matrix, density plot, bias curve or chain trace.
A saved plot record can be drawn in another R session without the original fit.
}
\usage{
prepare_plot(object, kind, parameter = NULL, ...)

draw_plot(data, plot_type = "base", ..., main = NULL, xlab = NULL, ylab = NULL, col = NULL,
    legend = NULL, xlim = NULL, ylim = NULL)

\method{plot}{brma}(x, parameter, parameter_mods, parameter_scale, prior = FALSE, standardized_coefficients = FALSE,
    conditional = FALSE, output_measure = NULL, transform = NULL, plot_type = "base",
    dots_prior = NULL, density_method = c("KDE", "qCMDE", "IWMDE"), density_control = NULL,
    component = "auto", ..., level = NULL, individual = FALSE)

\method{plot}{marginal_means.brma}(x, parameter, type = NULL, prior = FALSE, plot_type = "base", dots_prior = NULL,
    output_measure = NULL, transform = NULL, density_method = NULL, density_control = NULL,
    add = FALSE, ...)

plot_models(x, ...)

\method{plot_models}{brma}(x, parameter = NULL, ..., predictor_view = "levels", decreasing = TRUE,
    plot_type = "base")

plot_diagnostic(x, ...)

\method{plot_diagnostic}{brma}(x, parameter = NULL, parameter_mods = NULL, parameter_scale = NULL, type,
    plot_type = "base", lags = 30, component = "auto", ..., statistic = "value",
    batch_size = NULL)

plot_weightfunction(x, ...)

\method{plot_weightfunction}{brma}(x, rescale_p_values = TRUE, prior = FALSE, plot_type = "base", show_data = TRUE,
    dots_data = NULL, dots_prior = NULL, ...)

plot_pet_peese(x, ...)

\method{plot_pet_peese}{brma}(x, show_data = TRUE, prior = FALSE, plot_type = "base", dots_prior = NULL,
    ...)
}
\arguments{
\item{parameter_mods}{A moderator name in place of parameter.}
\item{parameter_scale, component, level, individual, standardized_coefficients}{The current density display supports model-scale estimates of whole terms on the original predictor basis.}
\item{transform, output_measure, density_control, dots_prior, dots_data, add, lags}{Reserved for additional plot modes. Currently unavailable.}
\item{object, x}{A fitted model or, for marginal means, a result of
\code{marginal_means()}.}
\item{kind}{One of \code{"models"}, \code{"posterior"}, \code{"diagnostic"}
\code{"marginal_means"}, \code{"weightfunction"} or \code{"pet_peese"}.}
\item{parameter}{The effect \code{"mu"}, heterogeneity \code{"tau"} or a
moderator name. For marginal means use a term in the result. For model plots
select one or more fitted terms. The default shows all inclusion indicators
for models and uses \code{"mu"} for densities and traces. Omit this argument for bias plots.}
\item{...}{Named statistical options of the corresponding method when
preparing data. Named drawing options of \code{draw_plot()} when using a
plot method. The generics pass their arguments on to the methods.}
\item{data}{The result of \code{prepare_plot()}, optionally saved and
reloaded using \code{saveRDS()} and \code{readRDS()}.}
\item{plot_type}{Use \code{"base"} or \code{"ggplot"}.}
\item{main, xlab, ylab}{Optional title and axis labels.}
\item{col}{One colour or a colour per series. Model colours are named by
state using \code{positive}, \code{negative}, \code{included} and \code{excluded}.}
\item{legend}{Show a legend. The default shows one for multiple series
and hides it in the model matrix.}
\item{xlim, ylim}{Display limits for density plots and traces. Model plots
use fixed limits.}
\item{conditional}{Condition a posterior density on inclusion.}
\item{rescale_p_values}{Give the intervals of the weight function equal display widths.}
\item{show_data}{Include observed p-values or effect sizes.}
\item{prior}{Only \code{FALSE} is supported.}
\item{density_method}{Only kernel density estimation (\code{"KDE"}) is supported.}
\item{type}{For marginal means choose \code{"averaged"} (the default) or
\code{"conditional"}. For diagnostics only \code{"trace"} is supported.}
\item{predictor_view}{Display factor \code{"levels"} separately or show
\code{"terms"} with one inclusion row per predictor.}
\item{decreasing}{Order occupied models by decreasing probability.}
\item{statistic}{Show parameter \code{"value"} draws or batch
\code{"inclusion"} probabilities.}
\item{batch_size}{A positive integer giving the number of retained draws
per batch of an inclusion trace. The default uses approximately the square
root of the shortest chain length. Batches do not cross chains.}
}
\details{
Model plots require a model-averaged analysis. Each column spans the
posterior probability of an occupied joint model. Selecting rows keeps
the full model probabilities. Directional colours show the signs of
within-model coefficient medians. Factor levels share a term indicator.

Densities show declared point masses separately. The continuous curve
is weighted by its posterior mass. A continuous component needs at least
two distinct draws. The heterogeneity density reflects at zero.

Weight plots show bin means and type 7 central 95 percent intervals across
posterior draws. A single two-sided selection model uses its own two-sided
p-values. Ensembles use the common one-sided grid.
The PET-PEESE plot requires a fit without moderators. It shows pointwise
Harrell-Davis medians and central 95 percent intervals for the effect
at each standard error on the requested \code{xlim} grid. All branches
contribute to both displays.
}
\value{
\code{prepare_plot()} returns a versioned \code{RoBMA_plot_data} list
with the fitted source ID, plot kind, parameter selection and numeric
display data. Plot methods and \code{draw_plot()} return invisible
\code{NULL} for base graphics and a ggplot object otherwise. The ggplot
model matrix includes an integer \code{n_rows} attribute.
}
\examples{
\dontrun{
panel <- prepare_plot(fit, "models", parameter = "g1")
draw_plot(panel, plot_type = "ggplot")
}
}
