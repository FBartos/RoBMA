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
    col = NULL, legend = NULL, xlim = NULL, ylim = NULL)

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
    batch_size = NULL)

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
\item{kind}{One of models, prior, posterior, marginal_means, diagnostic, weightfunction, pet_peese, qqnorm, radial, funnel, bfunnel, regplot, forest, zplot, zplot_hist or zplot_lines.}
\item{parameter}{The requested parameter. Model panels can select several terms. Omit for bias curves and study-level plots.}
\item{parameter_mods}{An alternative moderator selector.}
\item{parameter_scale, component, level, individual, standardized_coefficients}{Use parameter_scale to select a scale slope. Alternatively use the prefix scale: or log_tau_. The location prefix is mu_. Parameter names present in both designs require a selector. A density can display fitted standardized coordinates or the original predictor basis.}
\item{transform, output_measure, dots_prior, dots_data, add}{Reserved for additional layer and display settings.}
\item{prior}{Show a prior overlay where the prior for this target is available. For lines, draw the prior alone.}
\item{density_method, density_control}{Kernel density estimation (KDE) or a supported qCMDE or IWMDE estimator and its controls.}
\item{data}{A versioned display returned by \code{prepare_plot()}.}
\item{main, xlab, ylab, xlim, ylim}{Optional title, labels and display limits.}
\item{col, legend}{Series colours and legend visibility.}
\item{plot_type}{Either base or ggplot. Forest plots use metafor on a base device.}
\item{type}{For diagnostics choose trace, density or autocorrelation. For marginal results use averaged or conditional.}
\item{statistic}{Value or batch inclusion proportion on a trace.}
\item{batch_size}{Positive number of rows per batch within each chain.}
\item{lags}{Maximum autocorrelation lag.}
\item{conditional}{Retain the inclusion event defined by the reported target.}
\item{predictor_view}{Show separate factor levels or a single row per term.}
\item{decreasing}{Order occupied models by decreasing probability.}
\item{component_view, group_labels, labels, separator_probability, model_ticks, col_bias, legend_position}{Use component_view = 'individual' for one row per bias branch, 'type' for mechanism categories or 'inclusion' for the declared hypothesis. Other layout settings use defaults.}
\item{show_data, rescale_p_values}{Add observations, or give each weight interval equal horizontal width.}
\item{...}{Named options of the corresponding statistical method during preparation or graphical overrides during drawing.}
}
\value{A plain RoBMA_plot_data record for preparation. The renderer returns a ggplot object or an invisible base result. The model chart retains the number of rows in its n_rows attribute.}
\details{Posterior masses remain separate from continuous density. The model panel indexes all sampled indicators before restricting the displayed terms. Inclusion batches never cross chains. PET and PEESE lines retain pointwise Harrell-Davis bands, and weight steps retain empirical intervals. The PET-PEESE display accepts transformation = 'exp' for both effects and the observed points. Use saveRDS and readRDS to transfer a prepared plot.}
