\name{theme_robma}
\alias{theme_robma}
\alias{combine_plots}
\alias{bt_pretty_axes}
\alias{bt_plot_collection}
\alias{autoplot.brma}
\alias{autoplot.marginal_means.brma}
\alias{autoplot.RoBMA_plot_data}
\title{RoBMA plotting theme, multi-trace composition, and autoplot methods}
\description{
Publication-ready \pkg{ggplot2} theme (\code{theme_robma()}), multi-trace
range composition (\code{combine_plots()}), range-enclosing tick calculation
(\code{bt_pretty_axes()}), multi-panel collections (\code{bt_plot_collection()}),
and \code{ggplot2::autoplot()} methods for \code{brma},
\code{marginal_means.brma}, and \code{RoBMA_plot_data} objects.
}
\usage{
theme_robma(base_size = 11, base_family = "", legend_position = "bottom", ...)

\method{autoplot}{brma}(object, parameter = NULL, ...)

\method{autoplot}{marginal_means.brma}(object, parameter, ...)

\method{autoplot}{RoBMA_plot_data}(object, ...)
}
\arguments{
\item{base_size}{Base font size in points.}
\item{base_family}{Base font family.}
\item{legend_position}{Legend placement (\code{"bottom"}, \code{"right"}, \code{"top"}, \code{"left"}, or \code{"none"}).}
\item{object}{A fitted \code{brma}, \code{marginal_means.brma}, or \code{RoBMA_plot_data} object.}
\item{parameter}{Optional parameter selector forwarded to \code{plot()}.}
\item{...}{Additional theme elements or graphical arguments forwarded to \code{plot()} or \code{draw_plot()}.}
}
\value{
A \pkg{ggplot2} theme object, a \code{ggplot} object, or a \code{bt_plot_collection}
for multi-panel targets.
}
