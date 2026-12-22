\name{radial}
\alias{radial}
\alias{radial.brma}
\alias{galbraith}
\alias{galbraith.brma}
\alias{qqnorm.brma}
\alias{funnel}
\alias{funnel.brma}
\alias{bfunnel}
\alias{bfunnel.brma}
\alias{bfunnel.default}
\alias{regplot}
\alias{regplot.brma}
\alias{as_metafor_forest}
\alias{as_metafor_forest.brma}
\alias{forest.brma}
\alias{forest.metafor_forest.brma}
\title{Study-level plots and predictive contours}
\description{View residual quantiles, radial coordinates, outcome or residual funnels, regression predictions or forest summaries.}
\usage{
radial(x, ...)

\method{radial}{brma}(x, center = FALSE, xlim, zlim, xlab, zlab, atz, aty, steps = 7, level = 95,
    digits = 2, transf, targs, plot_type = "base", ...)

galbraith(x, ...)

\method{galbraith}{brma}(x, ...)

\method{qqnorm}{brma}(y, type = "rstudent", unit = "estimate", conditioning_depth = "marginal",
    envelope = TRUE, conf_level = 95, bonferroni = FALSE, reps = 1000, smooth = TRUE,
    xlim, ylim, xlab, ylab, plot_type = "base", max_samples = Inf, ...)

funnel(x, ...)

\method{funnel}{brma}(x, residual, type = "LOO-PIT", unit = "estimate", conditioning_depth = "marginal",
    sampling_heterogeneity = TRUE, sampling_bias = TRUE, max_samples = 10000,
    plot_type = "base", ...)

bfunnel(x, ...)

\method{bfunnel}{brma}(x, sampling_heterogeneity = TRUE, sampling_bias = TRUE, max_samples = 10000,
    plot_type = "base", ...)

\method{bfunnel}{default}(x, ...)

regplot(x, ...)

\method{regplot}{brma}(x, mod = NULL, pred = TRUE, ci = TRUE, pi = FALSE, si = FALSE, level = 95,
    at = NULL, digits = 2, transf = NULL, atransf = NULL, targs = NULL, refline = NULL,
    psize = NULL, plim = c(0.5, 3), by = NULL, legend = TRUE, xlab = NULL, ylab = NULL,
    xlim = NULL, ylim = NULL, sampling_bias = TRUE, sei = NULL, max_samples = 10000,
    plot_type = "base", as_data = FALSE, ...)

as_metafor_forest(x, ...)

\method{as_metafor_forest}{brma}(x, level = 95, addpred = FALSE, newdata = NULL, bias_adjusted = TRUE,
    conditional = FALSE, ...)

\method{forest}{brma}(x, addfit = TRUE, addpred = FALSE, newdata = NULL, predstyle = "line",
    mlab = NULL, row = -1, level = 95, bias_adjusted = TRUE, conditional = FALSE,
    as_data = FALSE, predlim, border, constarea, ...)

\method{forest}{metafor_forest.brma}(x, addfit = TRUE, predstyle = "line", mlab = NULL, row = -1, predlim,
    border, constarea, ...)
}
\arguments{
\item{x, y}{A fitted brma object, or a prepared forest result for the metafor forest method.}
\item{center, atz, aty, steps}{Center the radial slopes at the pooled mean. Supply standardized or effect-size ticks, or a target tick count.}
\item{level, conf_level}{Interval level as a percentage.}
\item{xlim, ylim, zlim, xlab, ylab, zlab}{Plot limits and labels.}
\item{transf, atransf, targs, digits}{Transform the values or axis labels, with optional arguments and rounding.}
\item{residual, type, unit, conditioning_depth}{Choose residual mode and the residual target. LOO-PIT uses deletion conditioning and requires a fitted LOO result.}
\item{envelope, bonferroni, smooth, reps}{Draw an analytic normal order-statistic envelope. Optionally adjust simultaneous coverage or smooth the bounds. Reps is accepted for compatibility.}
\item{sampling_heterogeneity, sampling_bias}{Include heterogeneity or the fitted publication-bias mechanisms in the sampling law.}
\item{max_samples}{Maximum number of posterior draws for predictive summaries.}
\item{mod, at, by}{The moderator, prediction grid and optional grouping moderator. Specify
\code{mod} if the model has several moderators. A unique two-way interaction
partner supplies the default grouping variable. Specify \code{by} to choose
among several partners. Continuous grid values are sorted with duplicates retained.}
\item{pred, ci, pi, si}{Display the mean, credible interval, new true-effect interval or sampling interval.}
\item{sei}{Reference standard error. When \code{sei} or \code{vi} is plotted or used for grouping, the grid sets the pointwise precision. Supply no override in this case. When the model includes a precision predictor, its representative value supplies the precision. Otherwise the median observed standard error is used.}
\item{refline, psize, plim, legend}{Reference line, point sizes, point-size range and group legend.}
\item{newdata, addfit, addpred}{Optional single prediction row and forest overlay controls.}
\item{bias_adjusted, conditional}{Remove bias adjustments or condition the forest summary on effect inclusion.}
\item{predstyle, mlab, row, predlim, border, constarea}{Forest summary settings. Both backends support \code{"line"}, \code{"bar"}, \code{"polygon"}, \code{"shade"} and \code{"dist"}. Shading and density styles require a nondegenerate predictive distribution. The predlim, border and constarea controls use the metafor backend.}
\item{as_data}{Return the computed data without drawing.
For a forest plot this applies numeric transformations to the panel
and stores the axis transformation by name or as values on supplied
ticks. To obtain the R callback arguments explicitly use
\code{as_metafor_forest()}.}
\item{plot_type}{Either base or ggplot.}
\item{...}{Extra graphical arguments. The QQ, radial and funnel routes accept \code{as_data = TRUE} here. Choose \code{arc.res} for the number of radial arc segments and \code{back} for the band or funnel background. Regression plots accept \code{lcol}, \code{lwd}, \code{shade}, \code{col.ci}, \code{col.pi}, \code{col.si} and the corresponding \code{alpha.*} settings. Categorical bands use \code{box.width}. The point spread set by \code{jitter} is deterministic. The forest adapter accepts \code{rows}, \code{top}, \code{ilab}, \code{ilab.lab}, \code{ilab.xpos}, \code{ilab.pos}, \code{header}, \code{at}, \code{alim} and \code{cex}.}
}
\value{With as_data, the plot tables. Otherwise a ggplot object or an invisible base result. Base QQ returns the x and y quantiles. The forest converter returns a metafor_forest.brma object. Draw a saved forest record with draw_plot on either backend, or use plot_type = 'ggplot' in the forest method.}
\details{The plug-in funnel first estimates location and root mean square heterogeneity within each occupied joint model. Posterior predictive funnels use individual rows. Both invert the mixture of sampling distributions. In conditional product selection, Gaussian quadrature averages the normalized reporting law over newly drawn cluster effects. A product-rule contour describes one new independent observation,
even if the fitted sampling errors are correlated. Conditioned sampling error
changes the distribution of candidate locations. The selection cutoff always
uses the reported standard error. Each integrated and conditioned variance
must be common across the design. Joint publication events without a scalar design require \code{sampling_bias = FALSE}. Radial and residual displays use observation-specific variances for random slopes. An outcome funnel requires a common location and heterogeneity distribution. New prediction intervals require a supported random-effect design. Continuous regression credible limits use Harrell-Davis quantiles. Prediction intervals integrate newly realized effects. A forest prediction density smooths the mixture of Gaussian components with a common normal kernel, including point components. The numerical interval endpoints come from the unsmoothed mixture. Both pooled and one-row predictions use this deterministic display procedure. GLMM sampling intervals are a descriptive approximation on the effect-size scale. Study-level plots also support \code{prepare_plot()} and \code{draw_plot()}.}

\section{Transferring a forest plot}{
Use \code{prepare_plot(fit, "forest", addpred = TRUE)} for a portable record.
The study table retains the original SEs and any likelihood weights.
\code{transf} projects estimates and interval endpoints during preparation.
For \code{exp}, \code{tanh}, \code{plogis} and \code{pnorm} the predictive
density also includes the change of variables. For other coordinate transforms
use an interval style without a density. \code{atransf} changes labels only.
Provide explicit ticks in \code{at} for custom label callbacks. The record
retains a lookup table so the callback can be discarded. The R adapter from
\code{as_metafor_forest()} or \code{metafor::forest(..., as_data = TRUE)}
instead retains the original R arguments for later use with metafor.
}
