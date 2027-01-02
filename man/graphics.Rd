\name{prepare_plot}
\alias{prepare_plot}
\alias{draw_plot}
\alias{plot.brma}
\alias{plot.marginal_means.brma}
\alias{lines.brma}
\alias{lines.marginal_means.brma}
\alias{plot_models}
\alias{plot_models.brma}
\alias{plot_models.RoBMA}
\alias{plot_models.default}
\alias{plot_diagnostic}
\alias{plot_diagnostic.brma}
\alias{plot_diagnostic_trace}
\alias{plot_diagnostic_trace.brma}
\alias{plot_diagnostic_density}
\alias{plot_diagnostic_density.brma}
\alias{plot_diagnostic_autocorrelation}
\alias{plot_diagnostic_autocorrelation.brma}
\alias{plot_weightfunction}
\alias{plot_weightfunction.brma}
\alias{plot_pet_peese}
\alias{plot_pet_peese.brma}
\title{Prepare, save and redraw posterior displays}
\description{Resolve a display against a fitted model once, then render the resulting tables without the analysis in memory.}
\usage{
prepare_plot(object, kind, parameter = NULL, ...)

draw_plot(data, plot_type = "base", ..., main = NULL, xlab = NULL, ylab = NULL,
    col = NULL, legend = NULL, xlim = NULL, ylim = NULL, add = FALSE)

\method{plot}{brma}(x, parameter, parameter_mods, parameter_scale, prior = FALSE, standardized_coefficients = FALSE,
    conditional = FALSE, output_measure = NULL, transform = NULL, plot_type = "base",
    dots_prior = NULL, density_method = c("KDE", "qCMDE", "IWMDE"), density_control = NULL,
    component = "auto", ..., level = NULL, individual = FALSE)

\method{plot}{marginal_means.brma}(x, parameter, type = NULL, prior = FALSE, plot_type = "base", dots_prior = NULL,
    output_measure = NULL, transform = NULL, density_method = NULL, density_control = NULL,
    add = FALSE, ...)

\method{lines}{brma}(x, parameter = NULL, parameter_mods = NULL, parameter_scale = NULL,
    prior = FALSE, standardized_coefficients = FALSE, conditional = FALSE, output_measure = NULL,
    transform = NULL, plot_type = "base", dots_prior = NULL, density_method = c("KDE",
        "qCMDE", "IWMDE"), density_control = NULL, component = "auto", ..., level = NULL)

\method{lines}{marginal_means.brma}(x, parameter, prior = FALSE, ...)

plot_models(x, ...)

\method{plot_models}{brma}(x, parameter = NULL, ..., predictor_view = "levels", decreasing = TRUE,
    plot_type = "base")

\method{plot_models}{RoBMA}(x, parameter = NULL, component = "auto", predictor_view = "levels",
    component_view = "inclusion", group_labels = FALSE, labels = NULL, decreasing = TRUE,
    separator_probability, model_ticks = TRUE, col = NULL, col_bias = NULL, legend = FALSE,
    legend_position = "bottom", plot_type = "base", ...)

\method{plot_models}{default}(x, ...)

plot_diagnostic(x, ...)

\method{plot_diagnostic}{brma}(x, parameter = NULL, parameter_mods = NULL, parameter_scale = NULL,
    type, plot_type = "base", lags = 30, component = "auto", ..., statistic = "value",
    batch_size = NULL, standardized_coefficients = FALSE)

plot_diagnostic_trace(x, ...)

\method{plot_diagnostic_trace}{brma}(x, parameter = NULL, parameter_mods = NULL, parameter_scale = NULL,
    type = "trace", plot_type = "base", lags = 30, component = "auto", ..., statistic = "value",
    batch_size = NULL)

plot_diagnostic_density(x, ...)

\method{plot_diagnostic_density}{brma}(x, parameter = NULL, parameter_mods = NULL, parameter_scale = NULL,
    type = "density", plot_type = "base", lags = 30, component = "auto", ...)

plot_diagnostic_autocorrelation(x, ...)

\method{plot_diagnostic_autocorrelation}{brma}(x, parameter = NULL, parameter_mods = NULL, parameter_scale = NULL,
    type = "autocorrelation", plot_type = "base", lags = 30, component = "auto",
    ...)

plot_weightfunction(x, ...)

\method{plot_weightfunction}{brma}(x, rescale_p_values = TRUE, prior = FALSE, plot_type = "base", show_data = TRUE,
    dots_data = NULL, dots_prior = NULL, ...)

plot_pet_peese(x, ...)

\method{plot_pet_peese}{brma}(x, show_data = TRUE, prior = FALSE, plot_type = "base", dots_prior = NULL,
    ...)
}
\arguments{
\item{object, x}{A fitted model or marginal result. The prior route also accepts a prior law.}
\item{kind}{One of models, prior, posterior, marginal_means, diagnostic, weightfunction, pet_peese, qqnorm, radial, funnel, bfunnel, regplot, forest, zplot, zplot_hist or zplot_lines.
The aliases galbraith and hist prepare radial and zplot_hist panels.
Use lines to prepare an overlay for the supplied analysis, marginal means,
prior law or zplot object. Render the overlay with \code{add = TRUE}.}
\item{parameter}{The requested parameter. Model panels can select several terms. Omit for bias curves and study-level plots. PET, PEESE and omega select coefficient distributions or chain diagnostics. Fixed selection weights remain in traces and posterior plots. Chain densities and autocorrelations omit structurally fixed weights. For random coefficients use summary labels such as tau(x) in a diagnostic trace. Use a printed label such as \code{"lab: tau(x)"} to select one block's random slope when multiple blocks contain it. Correlation and variance-share densities condition on defined rows. A conditional allocation share requires positive root variance, an active target path and at least one active competitor in the relevant split. A local share excludes siblings outside that split from its denominator. Component SDs condition on the gates for that component. A coefficient multiplier is defined without its block, and its conditional posterior includes the draws with the block. A trace requires the coordinate to be defined throughout. Use \code{tau_total} for a total SD, \code{tau(study)} or \code{study: tau} for the study component, and \code{tau2_prop(study)} for its variance share.}
\item{parameter_mods}{An alternative moderator selector.}
\item{parameter_scale, component, level, individual, standardized_coefficients}{Use parameter_scale to select a scale slope. Alternatively use the prefix scale: or log_tau_. The location prefix is mu_. In models with separate scale regressions, use the displayed block and term, such as \code{"study: x"}, or a qualified key such as \code{"scale:study:x"}. Use \code{tau_study} for the adjusted SD, \code{study: exp(intercept)} for the SD at the intercept and \code{log_tau_study_intercept} for its logarithm. Parameter names present in both designs require a selector. Densities and diagnostic plots can display fitted standardized coordinates or the original predictor basis. The names \code{intercept}, \code{exp(intercept)} and \code{log_tau_intercept} display the intercepts on that basis. The names \code{mu} and \code{tau} display the adjusted effect and heterogeneity of \code{\link{summary_heterogeneity}} on either basis, with continuous predictors at their mean if the fitting call scaled them. For a single factor term, \code{level} selects fitted levels and \code{individual} draws a separate figure for each one. A selector such as \code{"mu_group[b]"} selects the same level directly.}
\item{transform, output_measure}{Change the displayed effect units for a location intercept or a marginal effect, or exponentiate a log-SD slope with transform = 'EXP'. Density heights use the Jacobian. Point masses retain their probabilities. A marginal display inherits its stored transformation by default. \code{EXP} also converts coefficients on a log-ratio scale. \code{LOG} displays positive SD and variance parameters on the log scale.}
\item{dots_prior, dots_data}{Named settings for the prior curve or observed weight-function rug. Curve styles include \code{col}, \code{lty}, \code{lwd} and the bias-band colour \code{col.fill}. For a rug choose \code{side = "top"} or \code{"bottom"} and optional colour, transparency and line width.}
\item{add}{For a single prior, posterior or marginal density, add lines and spikes to the current base plot or return a list of ggplot layers.}
\item{prior}{Show a prior overlay where the prior for this target is available. For lines, draw the prior alone.}
\item{density_method, density_control}{Kernel density estimation (KDE) or a supported qCMDE or IWMDE estimator and its controls. The option \code{default_density_method.plot} of \code{\link{RoBMA.options}} sets the default, which is KDE.}
\item{data}{A versioned display returned by \code{prepare_plot()}.}
\item{main, xlab, ylab, xlim, ylim}{Optional title, labels and display limits.}
\item{col, legend}{Series colours and legend visibility.}
\item{plot_type}{Either base or ggplot. Base forest plots use metafor.}
\item{type}{For diagnostics choose trace, density or autocorrelation. Each value carries
its chain and coordinate separately. Component and weight diagnostics with several
coordinates return separate figures by default. Use \code{individual = FALSE} to
combine them or \code{individual = TRUE} to split another multi-coordinate diagnostic. Draws in which the parameter has no value
are left out, such as those of a scale predictor in models without heterogeneity. For marginal results use averaged or conditional.}
\item{statistic}{Use value for the coefficient. Indicator traces report inclusion or component proportions, or switching between component IDs in consecutive draws of each batch.}
\item{batch_size}{Positive number of rows per batch within each chain. Switching needs at least two rows per batch. A final singleton has no switching rate and is omitted.}
\item{lags}{Maximum autocorrelation lag. Use a nonnegative integer shorter than the retained chain.}
\item{conditional}{Retain the inclusion event defined by the reported target. A single model has no conditional posterior plot, and its prior plot averages over a spike.}
\item{predictor_view}{Show separate factor levels or a single row per term.}
\item{decreasing}{Order occupied models by decreasing probability.}
\item{component_view, group_labels, labels, separator_probability, model_ticks, col_bias, legend_position}{Use component_view = 'individual' for one row per declared branch, 'type' for mechanism categories or 'inclusion' for the declared hypothesis. Named overrides select individual components. Directional colours summarize posterior medians on the fitted predictor basis. Supply named \code{labels} for selected rows. Set \code{group_labels} for group headings, \code{separator_probability} for dotted model boundaries at the stated minimum posterior probability, and \code{model_ticks} for ticks at each model boundary. Named \code{col_bias} colours refer to \code{bias}, \code{no_bias}, a mechanism category in the type view, or a displayed branch in the individual view. Position the legend at the top, bottom, left or right.}
\item{show_data, rescale_p_values}{Add observations, or give each weight interval equal horizontal width.}
\item{...}{Named options of the corresponding statistical method during preparation or graphical overrides during drawing. Coefficient, model, diagnostic and bias methods accept \code{as_data = TRUE} to return the payload without drawing. For subsequent rendering, \code{prepare_plot()} includes its version and type as well. For mixed-density overlays, give both the first plot and the added lines identical ylim and ylim2 limits starting at zero. The second range sets the probability axis. Base \code{lines()} can infer the primary range from a mixed plot that starts at zero and uses the default zero-to-one probability scale. For a custom secondary scale, supply both limits again. Use \code{ylab2} for its label and \code{legend_title} for the legend title.}
}
\value{A plain RoBMA_plot_data record for preparation. The renderer returns a ggplot object, a named list for multiple figures, a list of overlay layers, or an invisible base result. The model chart retains the number of rows in its n_rows attribute.}
\details{Posterior masses remain separate from continuous density. In a random-intercept and slope block, the prior on an original-scale intercept includes the covariance induced by centering. The two-axis projection integrates the variance split and correlation. For equal-scale, independent half-normal SDs the implied fractions have beta marginals. The fitted variance convention determines the multiplier on each fraction. The model panel indexes all sampled indicators before restricting the displayed terms. Inclusion batches never cross chains. PET and PEESE posterior lines use pointwise Harrell-Davis bands, and weight steps retain empirical intervals. The PET-PEESE prior curve uses the median and central 95\% interval on a deterministic lattice of 10,000 pairs of prior probabilities. Each pair selects the intercept and a bias branch with its declared slope law. The PET-PEESE display accepts transformation = 'exp' for both effects and the observed points. Use saveRDS and readRDS to transfer a prepared plot.}

\examples{
law <- prior("normal", list(0, 1))
panel <- prepare_plot(law, "prior")
layer <- prepare_plot(prior("normal", list(1, .6)), "lines")
saved <- unserialize(serialize(list(panel, layer), NULL))
draw_plot(saved[[1]], xlim = c(-4, 4), ylim = c(0, 1))
draw_plot(saved[[2]], add = TRUE, col = "blue")
}
