# Shared theme, BayesTools plot-spec adapter (enabling combine_plots()),
# and ggplot2::autoplot() methods for RoBMA objects.

#' @title RoBMA themes, plot composition and automatic plotting
#'
#' @description Use `theme_robma()` for a ggplot2 theme and `ggplot2::autoplot()`
#' to draw an analysis, marginal means or a prepared plot. BayesTools provides
#' [BayesTools::combine_plots()] to combine traces,
#' [BayesTools::bt_pretty_axes()] for ticks enclosing a range and
#' [BayesTools::bt_plot_collection()] for multiple panels.
#'
#' @details The BayesTools preparation and drawing methods delegate to
#' [prepare_plot()] and [draw_plot()]. Coercion to a plot specification supports
#' posterior, marginal, single prior, diagnostic and bias panels. Use the ggplot2
#' addition operator for spike and bias overlays.
#'
#' @param base_size Base font size in points.
#'
#' @param base_family Base font family.
#'
#' @param legend_position Legend placement (\code{"bottom"}, \code{"right"},
#' \code{"top"}, \code{"left"}, or \code{"none"}).
#'
#' @param ... Theme options or arguments to the corresponding plot, preparation
#' or drawing function. Extra arguments are unused for coercion and overlay
#' dispatch.
#'
#' @param object A fitted analysis or marginal means. Automatic plotting also
#' accepts prepared data. Addition methods take an overlay.
#'
#' @param parameter Parameter to plot. Marginal means default to the first term.
#'
#' @param data A prepared `RoBMA_plot_data` record.
#'
#' @param plot_type Graphics backend, `"base"` or `"ggplot"`.
#'
#' @param x Prepared plot data.
#'
#' @param plot The ggplot receiving the overlay.
#'
#' @return A theme, a prepared `RoBMA_plot_data` record, a BayesTools plot
#' specification, or a rendered plot or collection. Overlay methods return the
#' updated ggplot.
#'
#' @aliases combine_plots bt_pretty_axes bt_plot_collection
#' @order 1
#' @rdname theme_robma
theme_robma <- function(base_size = 11, base_family = "",
                        legend_position = "bottom", ...) {
  BayesTools::theme_bayestools(
    base_size = base_size,
    base_family = base_family,
    legend_position = legend_position,
    ...
  )
}

.as_spec_title <- function(x) {
  if (is.null(x)) return(NULL)
  if (is.list(x) && identical(x$format, "plotmath")) return(x)
  if (is.expression(x) && length(x) == 1L) {
    return(list(text = paste(deparse(x[[1L]]), collapse = " "), format = "plotmath"))
  }
  if (is.call(x) || is.symbol(x)) {
    return(list(text = paste(deparse(x), collapse = " "), format = "plotmath"))
  }
  x
}

.series_to_bt_spec <- function(p, trace = FALSE, col = NULL, lty = 1, lwd = NULL,
                               main = NULL, xlab = NULL, ylab = NULL, ylab2 = "Probability",
                               dots_prior = NULL, legend = NULL, legend_position = "bottom",
                               legend_title = NULL, legend_labels = NULL,
                               par_name = NULL, id = NULL, x_range = NULL) {
  if (!is.null(par_name)) xlab <- par_name
  main <- .as_spec_title(main)
  xlab <- .as_spec_title(xlab)
  ylab <- .as_spec_title(ylab)
  ylab2 <- .as_spec_title(ylab2)
  legend_title <- .as_spec_title(legend_title)
  xy <- if (trace) p$values else p$curves
  points <- p$spikes
  pure_spike <- .is_pure_spike(p, trace = trace)
  dual <- !trace && (!is.null(points) || !is.null(p$prior$spikes)) &&
    (!is.null(xy) || !is.null(p$prior$curves))

  n_lbl <- length(p$labels)
  if (is.null(col)) {
    col <- if (n_lbl == 1L) {
      "black"
    } else if (trace) {
      BayesTools::bt_palette(n_lbl, "continuous")
    } else {
      BayesTools::bt_palette(n_lbl, "categorical")
    }
  }
  .plot_require(length(col) %in% c(1L, n_lbl), "Supply one colour or one per series.")
  colours <- stats::setNames(rep_len(col, n_lbl), p$labels)
  ltys <- stats::setNames(rep_len(if (is.null(lty)) 1L else lty, n_lbl), p$labels)
  lwds <- if (is.null(lwd)) NULL else stats::setNames(rep_len(lwd, n_lbl), p$labels)

  # Simple JASP prior styling: solid grey55 for single series, dashed matching colour for multi-level factors
  is_factor <- n_lbl > 1L
  prior_col_def <- if (!is_factor) "grey55" else colours
  prior_lty_def <- if (!is_factor) 1L else 2L
  prior_st <- .layer_style(dots_prior, list(col = prior_col_def, lty = prior_lty_def, lwd = lwd, alpha = NULL),
                           c("col", "lty", "lwd", "alpha"))
  if (length(prior_st$col) == 1L && n_lbl > 1L) {
    prior_cols <- stats::setNames(rep_len(prior_st$col, n_lbl), p$labels)
  } else if (length(prior_st$col) == n_lbl && is.null(names(prior_st$col))) {
    prior_cols <- stats::setNames(prior_st$col, p$labels)
  } else {
    prior_cols <- prior_st$col
  }
  prior_ltys <- stats::setNames(rep_len(if (is.null(prior_st$lty)) prior_lty_def else prior_st$lty, n_lbl), p$labels)
  prior_lwds <- if (is.null(prior_st$lwd)) NULL else stats::setNames(rep_len(prior_st$lwd, n_lbl), p$labels)

  # Derive overall mathematical x-support from continuous bounds AND structural atoms
  all_bounds <- rbind(p$bounds, p$prior$bounds)
  cont_sup <- if (!is.null(all_bounds) && nrow(all_bounds)) {
    c(min(all_bounds$lower), max(all_bounds$upper))
  } else {
    c(-Inf, Inf)
  }
  if (!is.numeric(cont_sup) || length(cont_sup) != 2L || anyNA(cont_sup) || cont_sup[1L] >= cont_sup[2L]) {
    cont_sup <- c(-Inf, Inf)
  }
  all_spike_x <- c(if (!is.null(points)) points$x, if (!is.null(p$prior$spikes)) p$prior$spikes$x)
  all_spike_x <- as.numeric(all_spike_x[is.finite(all_spike_x)])
  x_sup <- if (length(all_spike_x)) {
    c(min(cont_sup[1L], min(all_spike_x)), max(cont_sup[2L], max(all_spike_x)))
  } else {
    cont_sup
  }
  if (!is.numeric(x_sup) || length(x_sup) != 2L || anyNA(x_sup) || x_sup[1L] >= x_sup[2L]) {
    x_sup <- c(-Inf, Inf)
  }

  layers <- list()

  # Prior layers first (rendered behind posterior)
  if (!is.null(p$prior)) {
    pr <- p$prior
    if (!is.null(pr$curves) && nrow(pr$curves)) {
      for (g in unique(pr$curves$group)) {
        sub_c <- pr$curves[pr$curves$group == g, , drop = FALSE]
        b_row <- if (!is.null(pr$bounds)) pr$bounds[pr$bounds$group == g, , drop = FALSE] else NULL
        sup_g <- if (!is.null(b_row) && nrow(b_row)) c(b_row$lower[1L], b_row$upper[1L]) else cont_sup
        poles_g <- if (!is.null(pr$poles)) pr$poles[pr$poles$group == g, , drop = FALSE] else NULL
        q_row <- if (!is.null(pr$quantiles)) pr$quantiles[pr$quantiles$group == g, , drop = FALSE] else NULL
        q_vec <- if (!is.null(q_row) && nrow(q_row)) {
          as.numeric(q_row[1L, c("q_lo", "q25", "q50", "q75", "q_hi")])
        } else NULL
        rw_row <- if (!is.null(pr$range_window)) pr$range_window[pr$range_window$group == g, , drop = FALSE] else NULL
        rw_vec <- if (!is.null(rw_row) && nrow(rw_row)) {
          as.numeric(rw_row[1L, c("lower", "upper")])
        } else NULL
        g_col <- if (!is.null(names(prior_cols)) && g %in% names(prior_cols)) unname(prior_cols[g]) else prior_cols[1L]
        g_lty <- if (g %in% names(prior_ltys)) unname(prior_ltys[g]) else prior_ltys[1L]
        g_lwd <- if (is.null(prior_lwds)) NULL else if (g %in% names(prior_lwds)) unname(prior_lwds[g]) else prior_lwds[1L]
        layers[[length(layers) + 1L]] <- list(
          type = "line",
          role = "prior",
          group = g,
          data = sub_c,
          support = sup_g,
          poles = poles_g,
          quantiles = q_vec,
          quantiles_coverage = if (!is.null(q_vec)) 0.999 else NULL,
          range_window = rw_vec,
          style = Filter(Negate(is.null), list(col = g_col, lty = g_lty, lwd = g_lwd, alpha = prior_st$alpha))
        )
      }
    }
    if (!is.null(pr$spikes) && nrow(pr$spikes)) {
      layers[[length(layers) + 1L]] <- list(
        type = "spike",
        role = "prior",
        group = if (length(unique(pr$spikes$group)) == 1L) unique(pr$spikes$group)[1L] else NULL,
        data = pr$spikes,
        support = x_sup,
        style = Filter(Negate(is.null), list(col = prior_cols, lty = prior_ltys, lwd = prior_lwds, alpha = prior_st$alpha))
      )
    }
  }

  # Primary (posterior / prior standalone / trace) layers
  if (!is.null(xy) && nrow(xy)) {
    for (g in unique(xy$group)) {
      sub_c <- xy[xy$group == g, , drop = FALSE]
      b_row <- if (!is.null(p$bounds)) p$bounds[p$bounds$group == g, , drop = FALSE] else NULL
      sup_g <- if (!is.null(b_row) && nrow(b_row)) c(b_row$lower[1L], b_row$upper[1L]) else x_sup
      poles_g <- if (!is.null(p$poles)) p$poles[p$poles$group == g, , drop = FALSE] else NULL
      q_row <- if (!is.null(p$quantiles)) p$quantiles[p$quantiles$group == g, , drop = FALSE] else NULL
      q_vec <- if (!is.null(q_row) && nrow(q_row)) {
        as.numeric(q_row[1L, c("q_lo", "q25", "q50", "q75", "q_hi")])
      } else NULL
      rw_row <- if (!is.null(p$range_window)) p$range_window[p$range_window$group == g, , drop = FALSE] else NULL
      rw_vec <- if (!is.null(rw_row) && nrow(rw_row)) {
        as.numeric(rw_row[1L, c("lower", "upper")])
      } else NULL
      g_col <- if (g %in% names(colours)) unname(colours[g]) else colours[1L]
      g_lty <- if (g %in% names(ltys)) unname(ltys[g]) else ltys[1L]
      g_lwd <- if (is.null(lwds)) NULL else if (g %in% names(lwds)) unname(lwds[g]) else lwds[1L]
      is_single_pt <- trace && nrow(sub_c) == 1L
      layers[[length(layers) + 1L]] <- list(
        type = if (is_single_pt) "point" else "line",
        role = if (trace) "series" else "posterior",
        group = g,
        data = sub_c,
        support = sup_g,
        poles = poles_g,
        quantiles = q_vec,
        quantiles_coverage = if (!is.null(q_vec)) 0.999 else NULL,
        range_window = rw_vec,
        skip_drops = trace,
        style = list(col = g_col, lty = g_lty, lwd = g_lwd)
      )
    }
  }
  if (!is.null(points) && nrow(points)) {
    layers[[length(layers) + 1L]] <- list(
      type = "spike",
      role = "posterior",
      group = if (length(unique(points$group)) == 1L) unique(points$group)[1L] else NULL,
      data = points,
      support = x_sup,
      style = list(col = colours, lty = ltys, lwd = lwds)
    )
  }

  # Build legend entries honoring custom character or expression legend_labels
  raw_shown <- .chart_or(legend_labels, p$labels)
  shown_list <- if (is.expression(raw_shown)) {
    lapply(seq_along(raw_shown), function(i) .as_spec_title(raw_shown[[i]]))
  } else if (is.list(raw_shown)) {
    lapply(raw_shown, .as_spec_title)
  } else {
    lapply(as.character(raw_shown), .as_spec_title)
  }
  leg_entries <- list()
  if (n_lbl > 1L) {
    leg_entries <- lapply(seq_len(n_lbl), function(i) {
      lbl_key <- p$labels[i]
      list(label = shown_list[[i]], col = unname(colours[lbl_key]), lty = unname(ltys[lbl_key]), role = "posterior")
    })
  } else if (isTRUE(legend) && !is.null(p$prior)) {
    leg_entries <- list(
      list(label = "Posterior", col = unname(colours[1L]), lty = unname(ltys[1L]), role = "posterior"),
      list(label = "Prior", col = unname(prior_cols[1L]), lty = unname(prior_ltys[1L]), role = "prior")
    )
  } else if (isTRUE(legend)) {
    leg_entries <- list(
      list(label = shown_list[[1L]], col = unname(colours[1L]), lty = unname(ltys[1L]), role = "posterior")
    )
  }

  # Default legend: OFF for single parameter (even with prior), ON for multi-level factors
  leg_show <- if (!is.null(legend)) isTRUE(legend) else (n_lbl > 1L)

  y_sup <- if (trace) {
    if (!identical(p$statistic, "value")) c(0, 1) else c(-Inf, Inf)
  } else if (pure_spike) {
    c(0, 1)
  } else {
    c(0, Inf)
  }
  y_bounds_init <- if (trace && !identical(p$statistic, "value")) c(0, 1) else NULL

  x_trace_zero <- isTRUE(trace) && p$type %in% c("trace", "autocorrelation")
  x_axis_sup <- if (x_trace_zero) c(0, Inf) else if (trace) c(-Inf, Inf) else x_sup

  BayesTools::bt_plot_spec(
    kind = if (trace) "series" else "distribution",
    id = .chart_or(id, if (trace) "robma:diagnostic" else "robma:distribution"),
    title = main,
    layers = layers,
    axes = list(
      x  = list(title = xlab, support = x_axis_sup, include_zero = x_trace_zero),
      y  = list(title = ylab, support = y_sup, include_bounds = y_bounds_init),
      y2 = if (dual) list(title = ylab2, support = c(0, 1)) else NULL
    ),
    legend = list(show = leg_show, position = legend_position, title = legend_title, entries = leg_entries),
    metadata = list(
      source = "RoBMA",
      pure_spike = pure_spike,
      dual_axis = dual,
      trace = trace,
      x_range = .chart_or(x_range, "union")
    )
  )
}

#' @rdname theme_robma
#' @method as_bt_plot_spec RoBMA_plot_data
#' @order 2
as_bt_plot_spec.RoBMA_plot_data <- function(x, ...) {
  .validate_panel(x)
  p <- x$payload
  if (x$kind %in% c("posterior", "marginal_means", "prior")) {
    if (x$kind == "prior" && !is.null(p$panels)) {
      .plot_error("Coerce individual prior panels or use bt_plot_collection() for multi-panel priors.")
    }
    if (x$kind == "prior" && !is.null(p$line)) {
      weights <- !identical(p$curve_type, "pet_peese")
      main_spec <- if (!is.null(p$display)) .prior_xlab_spec(p$display, NULL) else NULL
      ylab_spec <- if (!weights) {
        base_ylab <- if (isTRUE(p$standalone_bias)) "Effect size" else "Effect-size shift"
        if (is.null(p$transformation)) {
          base_ylab
        } else if (identical(p$transformation, "exp")) {
          paste0("Exponentiated ", tolower(base_ylab))
        } else {
          paste0(base_ylab, " (", p$transformation, ")")
        }
      } else NULL
      return(.bias_to_bt_spec(p, weights = weights, main = main_spec, ylab = ylab_spec,
                              id = paste0("robma:prior:", .chart_or(x$parameter, "bias"))))
    }
    xlab <- if (x$kind == "prior") {
      .prior_xlab_spec(p$display, if (length(p$labels) == 1L) p$labels else "Value")
    } else {
      .chart_or(p$xlab_default, x$parameter)
    }
    ylab <- if (is.null(p$curves) && is.null(p$prior$curves)) "Probability" else "Density"
    spec <- .series_to_bt_spec(
      p, trace = FALSE, xlab = xlab, ylab = ylab,
      id = paste0("robma:", x$kind, ":", .chart_or(x$parameter, "value"))
    )
    return(BayesTools::bt_resolve_layout(spec, x_range = spec$metadata$x_range))
  }
  if (x$kind == "diagnostic") {
    xlab <- switch(p$type, density = .chart_or(p$ylab_default, x$parameter),
                   autocorrelation = "Lag", "Iteration")
    ylab <- switch(p$type, density = "Density", autocorrelation = "Autocorrelation",
                   switch(p$statistic, inclusion = "Inclusion probability",
                          component = "Component probability",
                          switching = "Fraction switching", .chart_or(p$ylab_default, x$parameter)))
    spec <- .series_to_bt_spec(
      p, trace = TRUE, main = p$main_default, xlab = xlab, ylab = ylab,
      id = paste0("robma:diagnostic:", x$parameter)
    )
    return(BayesTools::bt_resolve_layout(spec, x_range = "union"))
  }
  if (x$kind %in% c("weightfunction", "pet_peese")) {
    return(.bias_to_bt_spec(p, weights = identical(x$kind, "weightfunction"),
                            id = paste0("robma:", x$kind)))
  }
  .plot_error(paste0("as_bt_plot_spec() does not yet coerce RoBMA plot kind '", x$kind, "'."),
              "RoBMA_unsupported_plot")
}

.bias_to_bt_spec <- function(p, weights = TRUE, col = "black", main = NULL, xlab = NULL,
                             ylab = NULL, dots_prior = NULL, dots_data = NULL, id = NULL) {
  line <- p$line
  studies <- p$studies
  if (is.null(xlab)) {
    xlab <- if (weights) list(text = 'italic(p)*"-value"', format = "plotmath") else "Standard error"
  } else {
    xlab <- .as_spec_title(xlab)
  }
  main <- .as_spec_title(main)
  if (!is.null(ylab)) ylab <- .as_spec_title(ylab)
  if (is.null(ylab)) {
    ylab <- if (weights) {
      w_vals <- c(line$low, line$high, line$y, p$prior$line$low, p$prior$line$high, p$prior$line$y)
      w_vals <- w_vals[is.finite(w_vals)]
      if (length(w_vals) && max(w_vals) > 1 + 1e-12) "Weight" else "Probability"
    } else if (is.null(p$transformation)) {
      "Effect size"
    } else if (identical(p$transformation, "exp")) {
      "Exponentiated effect size"
    } else {
      paste0("Effect size (", p$transformation, ")")
    }
  }
  layers <- list()
  if (!is.null(p$prior) && !is.null(p$prior$line)) {
    pr <- p$prior$line
    p_st <- .layer_style(dots_prior, list(col = "grey50", lty = 1L, lwd = 1, alpha = 0.15))
    layers[[length(layers) + 1L]] <- list(
      type = "ribbon", role = "prior", group = "prior", data = pr,
      style = list(col = p_st$col, fill = p_st$col.fill, alpha = p_st$alpha)
    )
    layers[[length(layers) + 1L]] <- list(
      type = "line", role = "prior", group = "prior",
      data = data.frame(x = pr$x, y = pr$y, group = "prior", stringsAsFactors = FALSE),
      style = list(col = p_st$col, lty = p_st$lty, lwd = p_st$lwd)
    )
  }
  layers[[length(layers) + 1L]] <- list(
    type = "ribbon", role = "posterior", group = "posterior", data = line,
    style = list(col = col, alpha = 0.25)
  )
  layers[[length(layers) + 1L]] <- list(
    type = "line", role = "posterior", group = "posterior",
    data = data.frame(x = line$x, y = line$y, group = "posterior", stringsAsFactors = FALSE),
    style = list(col = col, lty = 1L, lwd = 1.5)
  )
  if (!is.null(studies)) {
    if (weights) {
      layers[[length(layers) + 1L]] <- list(
        type = "rug", role = "data", group = "studies",
        data = data.frame(x = studies$x),
        style = list(col = "black", side = "bottom", alpha = 1, lty = 1L, lwd = 1)
      )
    } else {
      layers[[length(layers) + 1L]] <- list(
        type = "point", role = "data", group = "studies",
        data = data.frame(x = studies$sei, y = studies$yi),
        style = list(col = "black", bg = "grey70", pch = 21, cex = 1)
      )
    }
  }
  w_vals <- c(line$low, line$high, line$y, p$prior$line$low, p$prior$line$high, p$prior$line$y)
  w_vals <- w_vals[is.finite(w_vals)]
  y_sup <- if (weights) {
    if (length(w_vals) && max(w_vals) > 1 + 1e-12) c(0, Inf) else c(0, 1)
  } else {
    c(-Inf, Inf)
  }
  pet_xlim <- if (!weights && isTRUE(p$xlim_explicit) && !is.null(p$xlim)) p$xlim else NULL
  spec <- BayesTools::bt_plot_spec(
    kind = "band",
    id = .chart_or(id, if (weights) "robma:weightfunction" else "robma:pet_peese"),
    title = main,
    layers = layers,
    axes = list(
      x = list(title = xlab, support = if (weights) range(p$ticks) else c(0, Inf),
               ticks = if (weights) p$ticks else NULL,
               labels = if (weights) as.character(p$cuts) else NULL,
               fixed_ticks = if (weights) p$ticks else NULL,
               fixed_labels = if (weights) as.character(p$cuts) else NULL,
               limits = if (weights) range(p$ticks) else pet_xlim,
               explicit = weights || !is.null(pet_xlim)),
      y = list(title = ylab, support = y_sup)
    ),
    metadata = list(source = "RoBMA", fixed_x_ticks = weights,
                    y_anchor = if (!weights) "primary" else NULL)
  )
  BayesTools::bt_resolve_layout(spec, xlim = pet_xlim, x_range = "union")
}

# Thin ggplot2::autoplot S3 methods (registered on ggplot2::autoplot, never RoBMA-owned)
#' @rdname theme_robma
#' @method autoplot brma
#' @order 2
autoplot.brma <- function(object, parameter = NULL, ...) {
  plot(object, parameter = parameter, plot_type = "ggplot", ...)
}

#' @rdname theme_robma
#' @method autoplot marginal_means.brma
#' @order 2
autoplot.marginal_means.brma <- function(object, parameter, ...) {
  if (missing(parameter)) parameter <- object$terms[1L]
  plot(object, parameter = parameter, plot_type = "ggplot", ...)
}

#' @rdname theme_robma
#' @method autoplot RoBMA_plot_data
#' @order 2
autoplot.RoBMA_plot_data <- function(object, ...) {
  draw_plot(object, plot_type = "ggplot", ...)
}
