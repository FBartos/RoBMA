#' @rdname theme_robma
#' @method bt_prepare_plot brma
#' @order 2
bt_prepare_plot.brma <- function(object, ...) prepare_plot(object, ...)

#' @rdname theme_robma
#' @method bt_prepare_plot marginal_means.brma
#' @order 2
bt_prepare_plot.marginal_means.brma <- function(object, ...) prepare_plot(object, ...)

#' @rdname theme_robma
#' @method bt_draw_plot RoBMA_plot_data
#' @order 2
bt_draw_plot.RoBMA_plot_data <- function(data, plot_type = "base", ...) {
  draw_plot(data, plot_type = plot_type, ...)
}
