.model_colours <- c(positive = "#3173A2", negative = "#C44932",
                    included = "#303D49", excluded = "#F2F4F6")

.okabe_ito <- c("#E69F00", "#56B4E9", "#009E73", "#F0E442",
                "#0072B2", "#D55E00", "#CC79A7", "#999999")

.plot_state <- new.env(parent = emptyenv())

.curve_with_drops <- function(xy, bounds) {
  if (is.null(xy) || !nrow(xy) || is.null(bounds) || !nrow(bounds)) return(xy)
  groups <- unique(xy$group)
  parts <- lapply(groups, function(g) {
    sub <- xy[xy$group == g, , drop = FALSE]
    if (!nrow(sub)) return(sub)
    b <- bounds[bounds$group == g, , drop = FALSE]
    if (!nrow(b)) return(sub)
    lo <- b$lower[1L]
    hi <- b$upper[1L]
    span <- diff(range(sub$x))
    tol <- max(1e-6, 1e-4 * span)
    y_max <- max(sub$y)
    y_tol <- if (is.finite(y_max) && y_max > 0) 1e-6 * y_max else 0
    if (is.finite(lo) && abs(sub$x[1L] - lo) <= tol && sub$y[1L] > y_tol) {
      sub <- rbind(data.frame(x = sub$x[1L], y = 0, group = g, stringsAsFactors = FALSE), sub)
    }
    n <- nrow(sub)
    if (is.finite(hi) && abs(sub$x[n] - hi) <= tol && sub$y[n] > y_tol) {
      sub <- rbind(sub, data.frame(x = sub$x[n], y = 0, group = g, stringsAsFactors = FALSE))
    }
    sub
  })
  out <- do.call(rbind, parts)
  rownames(out) <- NULL
  out
}

.model_palette <- function(p, col, col_bias) {
  palette <- .model_colours
  checked <- function(x, allowed, name) {
    if (is.null(x)) return(NULL)
    .plot_require(is.character(x) && !is.null(names(x)) && !anyDuplicated(names(x)) &&
                  !anyNA(x) && all(names(x) %in% allowed), paste("Unknown or duplicated", name, "key."))
    x
  }
  if (!is.null(col)) palette[names(col)] <- checked(col, names(palette), "col")
  keys <- p$cells$state
  if (is.null(p$bias)) {
    .plot_require(is.null(col_bias), "'col_bias' requires a displayed publication-bias row.")
    return(list(colours = palette, keys = keys))
  }
  view <- p$bias$view
  labels <- p$bias$members
  allowed <- c("bias", "no_bias", if (view == "type") c("selection","pet_peese"),
               if (view == "individual") c(labels, paste0("bias[", labels, "]")))
  checked(col_bias, allowed, "col_bias")
  col_bias <- as.list(col_bias)
  ink <- .chart_or(col_bias[["bias"]], unname(palette["included"]))
  empty <- .chart_or(col_bias[["no_bias"]], unname(palette["excluded"]))
  palette <- c(palette, Bias = ink, "No bias" = empty)
  if (view == "individual") {
    members <- paste0("bias:", seq_along(labels))
    for (i in seq_along(members)) {
      key <- members[i]
      colour <- col_bias[[paste0("bias[", labels[i], "]")]]
      if (!labels[i] %in% c("bias","no_bias")) colour <- .chart_or(colour, col_bias[[labels[i]]])
      # A selected no-bias branch needs a visible mark in its own row,
      # even when the ordinary exclusion colour is the background.
      selected <- if (p$bias$kind[i] == "none") .chart_or(col_bias[["no_bias"]], "#798792") else ink
      palette[key] <- .chart_or(colour, selected)
      keys[p$cells$term == key & p$cells$state == "included"] <- key
    }
  } else {
    rows <- p$cells$term == "bias"
    if (view == "type") {
      palette["Selection"] <- .chart_or(col_bias[["selection"]], .chart_or(col_bias[["bias"]], "#36769D"))
      palette["PET/PEESE"] <- .chart_or(col_bias[["pet_peese"]], .chart_or(col_bias[["bias"]], "#BD6C33"))
      classes <- c(no_bias = "No bias", selection = "Selection", pet_peese = "PET/PEESE")
      keys[rows] <- unname(classes[p$bias$category])
    } else keys[rows] <- ifelse(p$cells$state[rows] == "included", "Bias", "No bias")
  }
  list(colours = palette, keys = keys)
}

.draw_models <- function(p, gg, legend, col, main, xlab, ylab, group_labels = FALSE,
                         separator_probability = NULL, model_ticks = TRUE, col_bias = NULL,
                         legend_position = "bottom", ...) {
  if (...length()) .plot_error("Unsupported model display option.", "RoBMA_unsupported_plot")
  .plot_flag(group_labels, "group_labels")
  .plot_flag(model_ticks, "model_ticks")
  .plot_choice(legend_position, c("top","bottom","left","right"), "legend_position")
  style <- .model_palette(p, col, col_bias)
  palette <- style$colours
  z <- p$cells
  z$colour <- style$keys
  n <- length(p$labels)
  ticks <- if (model_ticks) unique(p$models$right[-nrow(p$models)]) else numeric()
  splits <- numeric()
  if (!is.null(separator_probability)) {
    .chart_number(separator_probability, "separator_probability", 0, 1)
    large <- p$models$probability >= separator_probability
    splits <- unique(c(p$models$left[large], p$models$right[large]))
    splits <- splits[splits > 0 & splits < 1]
  }
  breaks <- intersect(names(palette), unique(z$colour))
  breaks <- breaks[!startsWith(breaks, "bias:")]
  headings <- rle(p$rows$group)
  centers <- cumsum(headings$lengths) - (headings$lengths - 1) / 2
  if (gg) {
    .data <- NULL
    axis <- if (group_labels) ggplot2::dup_axis(name = NULL, breaks = centers, labels = headings$values) else
      ggplot2::waiver()
    chart <- ggplot2::ggplot(z) +
      ggplot2::geom_rect(ggplot2::aes(xmin = .data$left, xmax = .data$right,
        ymin = .data$row - .47, ymax = .data$row + .47, fill = .data$colour)) +
      ggplot2::scale_fill_manual(values = palette, breaks = breaks, name = NULL) +
      ggplot2::scale_y_continuous(breaks = seq_len(n), labels = p$labels, sec.axis = axis) +
      ggplot2::labs(title = main, x = xlab, y = ylab) +
      ggplot2::theme_minimal() +
      ggplot2::theme(legend.position = if (legend) legend_position else "none")
    if (length(splits)) chart <- chart + ggplot2::annotate("segment", x = splits, xend = splits,
        y = .53, yend = n + .47, linetype = 3, colour = "grey65", linewidth = .35)
    if (length(ticks)) chart <- chart + ggplot2::annotate("segment", x = ticks, xend = ticks,
        y = .5, yend = .35, linewidth = .25)
    attr(chart, "n_rows") <- n
    return(chart)
  }
  legend <- legend && length(breaks) > 0L
  side <- legend_position %in% c("left","right")
  limits <- c(0, 1)
  height <- c(.5, n + .5)
  if (legend && side) limits <- limits + if (legend_position == "left") c(-.35, 0) else c(0, .35)
  if (legend && !side) height <- height + if (legend_position == "top") c(0,.65) else c(-.65,0)
  graphics::plot(limits, height, type = "n", yaxt = "n", xaxt = "n", xaxs = "i", bty = "n", las = 1,
                 main = main, xlab = xlab, ylab = .chart_or(ylab, ""))
  graphics::axis(1, at = seq(0, 1, .2))
  if (length(ticks)) graphics::axis(1, at = ticks, labels = FALSE, tcl = -.2)
  graphics::rect(z$left, z$row - .47, z$right, z$row + .47, col = palette[z$colour], border = NA)
  if (length(splits)) graphics::segments(splits, .53, splits, n + .47, col = "grey65", lty = 3)
  available <- graphics::par("mai")[2L] - if (is.null(ylab)) .12 else .32
  width <- max(graphics::strwidth(p$labels, units = "inches"))
  size <- min(.8, max(.35, available / width))
  graphics::axis(2, at = seq_len(n), labels = p$labels, las = 1, tick = FALSE,
                 mgp = c(2, .4, 0), cex.axis = size)
  if (group_labels) graphics::axis(4, at = centers, labels = headings$values, tick = FALSE, cex.axis = .7)
  if (legend) graphics::legend(legend_position, legend = breaks, fill = palette[breaks], cex = .75,
                               horiz = !side, bty = "n")
  invisible(NULL)
}

.is_pure_spike <- function(p, trace = FALSE) {
  !trace && is.null(p$curves) && is.null(p$prior$curves) &&
    (!is.null(p$spikes) || !is.null(p$prior$spikes))
}

.normalize_pure_spike <- function(p) {
  p$ratio <- 1
  if (!is.null(p$spikes)) p$spikes$y <- p$spikes$mass
  if (!is.null(p$prior$spikes)) {
    p$prior$ratio <- 1
    p$prior$spikes$y <- p$prior$spikes$mass
  }
  p
}

.draw_series <- function(p, trace, gg, legend, col, main, xlab, ylab, xlim, ylim, ...,
                         dots_prior = NULL, legend_title = NULL, legend_labels = NULL,
                         ylab2 = "Probability", par_name = NULL, ylim2 = NULL,
                         las = 1, bty = "n") {
  o <- .layer_style(list(...), list(col = col, lty = 1, lwd = if (gg) .55 else 1),
                    c("col", "lty", "lwd"))
  col <- o$col
  if (!is.null(par_name)) xlab <- par_name
  ylim_in <- ylim
  ylim2_use <- ylim2
  xy <- if (trace) p$values else p$curves
  points <- p$spikes
  dual <- !trace && (!is.null(points) || !is.null(p$prior$spikes)) && (!is.null(xy) || !is.null(p$prior$curves))
  pure_spike <- .is_pure_spike(p, trace = trace)
  if (pure_spike) {
    p <- .normalize_pure_spike(p)
    points <- p$spikes
    if (!is.null(ylim2)) {
      .plot_require(is.numeric(ylim2) && length(ylim2) == 2L && all(is.finite(ylim2)) && ylim2[1L] < ylim2[2L],
                    "Supply finite increasing probability limits for 'ylim2'.")
      ylim <- ylim2
    }
    ylim2_use <- NULL
  } else if (dual && !is.null(ylim2)) {
    p <- .shared_scale(p, ylim, ylim2)
    points <- p$spikes
  }
  xy_plot <- if (trace) xy else .curve_with_drops(xy, p$bounds)
  if (is.null(col)) {
    n_lbl <- length(p$labels)
    col <- if (n_lbl == 1L) {
      "black"
    } else if (trace) {
      grDevices::hcl.colors(n_lbl, "Viridis", rev = TRUE)
    } else if (n_lbl <= length(.okabe_ito)) {
      .okabe_ito[seq_len(n_lbl)]
    } else {
      grDevices::hcl.colors(n_lbl, "Dark 3")
    }
  }
  .plot_require(length(col) %in% c(1L, length(p$labels)), "Supply one colour or one per series.")
  colours <- stats::setNames(rep_len(col, length(p$labels)), p$labels)
  prior_colour <- if (is.null(p$levels)) "grey55" else col
  prior_lty <- if (is.null(p$levels)) 1 else 2
  prior <- .layer_style(dots_prior, list(col = prior_colour, lty = prior_lty, lwd = o$lwd),
                        c("col", "lty", "lwd"))
  if (is.null(xlim)) xlim <- range(xy$x, points$x, p$prior$curves$x, p$prior$spikes$x)
  if (is.null(ylim)) {
    ylim <- if (trace) {
      if (p$statistic != "value") c(0, 1) else range(xy$y)
    } else if (pure_spike) {
      c(0, 1)
    } else {
      c(0, max(1.05 * c(xy$y, points$y, p$prior$curves$y, p$prior$spikes$y)))
    }
  }
  if (dual && is.null(ylim2) && ylim[1L] == 0) {
    if (is.null(ylim_in)) {
      masses <- c(points$mass, p$prior$spikes$mass)
      max_mass <- max(masses[is.finite(masses)])
      top_mass <- if (is.finite(max_mass) && max_mass > 0) min(1, max(pretty(c(0, max_mass)))) else 1
      ylim2_use <- c(0, top_mass)
    } else {
      ylim2_use <- c(0, 1)
    }
    p <- .shared_scale(p, ylim, ylim2_use)
    points <- p$spikes
  }
  shown_labels <- .chart_or(legend_labels, p$labels)
  if (gg) {
    .data <- NULL
    chart <- ggplot2::ggplot() +
      ggplot2::scale_colour_manual(values = colours, breaks = p$labels, labels = shown_labels,
                                   name = legend_title) +
      ggplot2::labs(title = main, x = xlab, y = ylab) +
      ggplot2::coord_cartesian(xlim = xlim, ylim = ylim) +
      ggplot2::theme_minimal() +
      ggplot2::theme(legend.position = if (legend) "bottom" else "none")
    if (!is.null(p$prior)) chart <- chart + .series_layers(p$prior, TRUE, prior$col, prior$lty, prior$lwd)
    if (!is.null(xy_plot)) {
      map <- ggplot2::aes(x = .data$x, y = .data$y, group = .data$group, colour = .data$group)
      chart <- chart + if (trace && !anyDuplicated(xy_plot$group)) {
        ggplot2::geom_point(data = xy_plot, mapping = map)
      } else ggplot2::geom_path(data = xy_plot, mapping = map, linewidth = o$lwd, linetype = o$lty)
    }
    if (!is.null(points)) {
      chart <- chart + ggplot2::geom_segment(data = points,
        mapping = ggplot2::aes(x = .data$x, xend = .data$x, y = 0, yend = .data$y, colour = .data$group),
        arrow = grid::arrow(length = grid::unit(2, "mm")), linewidth = o$lwd, linetype = o$lty)
    }
    if (dual) chart <- chart + ggplot2::scale_y_continuous(
      sec.axis = ggplot2::sec_axis(~ . / p$ratio, name = ylab2))
    attr(chart, "robma_probability_only") <- pure_spike
    if (dual) attr(chart, "robma_spike_ratio") <- p$ratio
    return(chart)
  }
  if (dual) {
    old_mar <- graphics::par("mar")
    if (old_mar[4L] < 4.1) {
      graphics::par(mar = c(old_mar[1L], old_mar[2L], old_mar[3L], 4.1))
      on.exit(graphics::par(mar = old_mar), add = TRUE)
    }
  }
  spike_ticks <- pure_spike && is.null(ylim_in) && is.null(ylim2)
  graphics::plot(xlim, ylim, type = "n", main = main, xlab = xlab, ylab = ylab,
                 yaxs = "r", bty = bty, las = las,
                 yaxt = if (spike_ticks) "n" else "s")
  .plot_state[[as.character(grDevices::dev.cur())]] <- list(
    ylim = ylim,
    ylim2 = if (dual) .chart_or(ylim2_use, c(0, 1)) else NULL,
    pure_spike = pure_spike,
    usr = graphics::par("usr")[3:4]
  )
  if (spike_ticks) graphics::axis(2, at = c(0, 1), labels = c(0, 1), las = las)
  if (!is.null(p$prior)) .series_layers(p$prior, FALSE, prior$col, prior$lty, prior$lwd)
  if (!is.null(xy_plot)) {
    for (group in unique(xy_plot$group)) {
      i <- which(xy_plot$group == group)
      graphics::lines(xy_plot$x[i], xy_plot$y[i], col = colours[group], lwd = o$lwd, lty = o$lty,
                      type = if (length(i) == 1L) "p" else "l")
    }
  }
  if (!is.null(points)) {
    graphics::arrows(points$x, 0, points$x, points$y, col = colours[points$group], length = .08,
                     lty = o$lty, lwd = max(o$lwd, 1.5))
  }
  if (dual) {
    ticks <- pretty(ylim / p$ratio)
    ticks <- ticks[ticks >= -1e-12 & ticks <= ylim[2L] / p$ratio + 1e-12]
    graphics::axis(4, at = ticks * p$ratio, labels = ticks, las = las)
    graphics::mtext(ylab2, side = 4, line = 3)
  }
  if (legend) graphics::legend("topright", legend = shown_labels, col = colours, lty = o$lty,
                               lwd = o$lwd, title = legend_title, bty = "n")
  invisible(NULL)
}

# Explicit axis limits let independently prepared overlays use the same
# probability scale without reading or mutating the active graphics device.
.shared_scale <- function(panel, ylim, ylim2) {
  valid <- function(x) is.numeric(x) && length(x) == 2L && all(is.finite(x)) && x[1L] == 0 && x[2L] > 0
  .plot_require(valid(ylim) && valid(ylim2),
                "Supply matching ylim and ylim2 starting at zero for mixed-density overlays.")
  panel$ratio <- ylim[2L] / ylim2[2L]
  .plot_require(is.finite(panel$ratio) && panel$ratio > 0, "Invalid secondary probability scale.")
  if (!is.null(panel$spikes)) panel$spikes$y <- panel$spikes$mass * panel$ratio
  if (!is.null(panel$prior)) panel$prior <- .shared_scale(panel$prior, ylim, ylim2)
  panel
}

draw_plot <- function(data, plot_type = "base", ..., main = NULL, xlab = NULL, ylab = NULL,
                      col = NULL, legend = NULL, xlim = NULL, ylim = NULL, add = FALSE) {
  .validate_panel(data)
  .plot_choice(plot_type, c("base", "ggplot"), "plot_type")
  .plot_flag(add, "add")
  if (data$kind == "prior" && !is.null(data$payload$panels)) {
    .plot_require(!add, "Choose one prior to overlay.")
    panels <- lapply(data$payload$panels, draw_plot, plot_type = plot_type, ..., main = main,
                     xlab = xlab, ylab = ylab, col = col, legend = legend, xlim = xlim, ylim = ylim)
    if (plot_type == "ggplot") return(panels)
    return(invisible(panels))
  }
  if (data$kind %in% c("zplot", "zplot_hist", "zplot_lines")) {
    return(.chart_draw(data$kind, data$payload, plot_type, main, xlab, ylab, col, legend,
                       xlim, ylim, list(add = add, ...)))
  }
  if (add) {
    multi_omega <- identical(data$parameter, "omega") && length(data$payload$labels) > 1L
    .plot_require(data$kind %in% c("posterior", "prior", "marginal_means") &&
                  !isTRUE(data$payload$individual) && !multi_omega,
                  if (multi_omega) {
                    "Select one omega bin with 'level' or 'omega[...]' to overlay."
                  } else {
                    "Only a single coefficient display can be overlaid."
                  })
    .plot_require(is.null(main) && is.null(xlab) && is.null(ylab) && is.null(xlim) &&
                  (is.null(legend) || identical(legend, FALSE)),
                  "Apply titles, labels, horizontal limits and legends to the main plot.")
    if (data$kind == "prior" && !is.null(data$payload$line)) {
      return(.draw_bias_panel(data$payload, !identical(data$payload$curve_type,"pet_peese"),
                              plot_type=="ggplot", col, NULL, NULL, NULL, NULL, ylim, ..., overlay=TRUE))
    }
    return(.overlay_series(data, plot_type, col = .chart_or(col, "black"), ylim = ylim, ...))
  }
  if (data$kind %in% .chart_kinds) {
    return(.chart_draw(data$kind, data$payload, plot_type, main, xlab, ylab, col, legend, xlim, ylim, list(...)))
  }
  if (data$kind == "prior") {
    return(.draw_prior_panel(data$payload, plot_type, main = main, xlab = xlab, ylab = ylab,
      col = col, legend = legend, xlim = xlim, ylim = ylim, ...))
  }
  p <- data$payload
  gg <- plot_type == "ggplot"
  if (data$kind == "diagnostic" && p$individual) {
    charts <- setNames(lapply(p$panels, function(id) {
      record <- data
      record$parameter <- id
      values <- p$values[p$values$coordinate == id, , drop = FALSE]
      record$payload$values <- values
      record$payload$labels <- unique(values$group)
      record$payload$panels <- id
      record$payload$individual <- FALSE
      draw_plot(record, plot_type, ..., main = .chart_or(main, id), xlab = xlab, ylab = ylab,
                col = col, legend = legend, xlim = xlim, ylim = ylim)
    }), p$panels)
    if (gg) return(charts)
    return(invisible(NULL))
  }
  if (data$kind == "posterior" && identical(data$parameter, "omega") && length(p$labels) > 1L) {
    .plot_require(is.null(col) || length(col) %in% c(1L, length(p$labels)),
                  "Supply one colour or one per omega bin.")
    charts <- lapply(seq_along(p$labels), function(i) {
      selected <- data
      selected$payload <- .density_subset(p, i, normalize = TRUE)
      selected$payload$individual <- FALSE
      selected$payload$xlab_default <- p$labels[i]
      draw_plot(selected, plot_type, ..., main = main, xlab = .chart_or(xlab, p$labels[i]),
                ylab = ylab, col = if (length(col) > 1L) col[i] else col,
                legend = .chart_or(legend, FALSE), xlim = xlim, ylim = ylim)
    })
    if (gg) return(setNames(charts, p$labels))
    return(invisible(NULL))
  }
  if (isTRUE(p$individual)) {
    .plot_require(is.null(col) || length(col) %in% c(1L, length(p$levels)), "Supply one colour or one per level.")
    charts <- lapply(seq_along(p$levels), function(i) {
      selected <- data
      selected$payload <- .density_subset(p, i, normalize = TRUE)
      selected$payload$individual <- FALSE
      draw_plot(selected, plot_type, ..., main = .chart_or(main, p$levels[i]), xlab = xlab, ylab = ylab,
                col = if (length(col) > 1L) col[i] else col, legend = legend, xlim = xlim, ylim = ylim)
    })
    if (gg) return(setNames(charts, p$levels))
    return(invisible(NULL))
  }
  if (data$kind %in% c("weightfunction", "pet_peese")) {
    .plot_require(is.null(legend), "Bias plots have no legend option.")
    return(.draw_bias_panel(p, data$kind == "weightfunction", gg, col, main, xlab, ylab, xlim, ylim, ...))
  }
  models <- data$kind == "models"
  trace <- data$kind == "diagnostic"
  if (is.null(legend)) {
    legend <- if (models) FALSE else if (trace) length(p$panels) > 1L else length(p$labels) > 1L
  }
  .plot_flag(legend, "legend")
  if (models) {
    .plot_require(is.null(xlim) && is.null(ylim), "The model panel has fixed limits.")
    if (is.null(xlab)) xlab <- "Posterior probability"
    return(.draw_models(p, gg, legend, col, main, xlab, ylab, ...))
  }
  if (is.null(main) && trace && !is.null(p$main_default)) main <- p$main_default
  if (is.null(xlab)) xlab <- if (trace) {
    switch(p$type, density = .chart_or(p$ylab_default, data$parameter),
           autocorrelation = "Lag", "Iteration")
  } else .chart_or(p$xlab_default, data$parameter)
  if (is.null(ylab)) ylab <- if (trace) {
    switch(p$type, density = "Density", autocorrelation = "Autocorrelation",
           switch(p$statistic, inclusion = "Inclusion probability", component = "Component probability",
                  switching = "Fraction switching", .chart_or(p$ylab_default, data$parameter)))
  } else if (is.null(p$curves) && is.null(p$prior$curves)) "Probability" else "Density"
  extra_args <- list(...)
  if (!trace && length(p$labels) > 1L && is.character(data$parameter) && length(data$parameter) == 1L) {
    prefix <- paste0(data$parameter, "[")
    if (all(startsWith(p$labels, prefix) & endsWith(p$labels, "]"))) {
      if (!"legend_title" %in% names(extra_args)) extra_args$legend_title <- data$parameter
      if (!"legend_labels" %in% names(extra_args)) {
        extra_args$legend_labels <- substring(p$labels, nchar(prefix) + 1L, nchar(p$labels) - 1L)
      }
    }
  }
  do.call(.draw_series, c(list(p, trace, gg, legend, col, main, xlab, ylab, xlim, ylim), extra_args),
          quote = TRUE)
}

.plot_output <- function(data, plot_type = "base", ..., as_data = FALSE) {
  .plot_flag(as_data, "as_data")
  if (as_data) return(data$payload)
  draw_plot(data, plot_type, ...)
}

plot.brma <- function(x, parameter, parameter_mods, parameter_scale, prior = FALSE,
                      standardized_coefficients = FALSE, conditional = FALSE, output_measure = NULL,
                      transform = NULL, plot_type = "base", dots_prior = NULL,
                      density_method = c("KDE", "qCMDE", "IWMDE"), density_control = NULL,
                      component = "auto", ..., level = NULL, individual = FALSE) {
  .analysis(x)
  if (missing(parameter)) parameter <- NULL
  if (missing(parameter_mods)) parameter_mods <- NULL
  if (missing(parameter_scale)) parameter_scale <- NULL
  data <- prepare_plot(x, "posterior", parameter, conditional = conditional, component = component,
                       output_measure = output_measure, transform = transform,
                       level = level, individual = individual, parameter_mods = parameter_mods, parameter_scale = parameter_scale,
                       standardized_coefficients = standardized_coefficients,
                       prior = prior, density_method = match.arg(density_method), density_control = density_control)
  .plot_output(data, plot_type, ..., dots_prior = dots_prior)
}

plot.marginal_means.brma <- function(x, parameter, type = NULL, prior = FALSE, plot_type = "base",
                                     dots_prior = NULL, output_measure = NULL, transform = NULL,
                                     density_method = NULL, density_control = NULL, add = FALSE, ...) {
  .analysis(x)
  if (missing(parameter)) parameter <- x$terms[1L]
  .plot_flag(add, "add")
  data <- prepare_plot(x, "marginal_means", parameter, type = type,
                       output_measure = output_measure, transform = transform,
                       prior = prior, density_method = density_method, density_control = density_control)
  .plot_output(data, plot_type, ..., add = add, dots_prior = dots_prior)
}

plot_models.brma <- function(x, parameter = NULL, ..., predictor_view = "levels",
                             decreasing = TRUE, plot_type = "base") {
  data <- prepare_plot(x, "models", parameter, predictor_view = predictor_view, decreasing = decreasing)
  .plot_output(data, plot_type, ...)
}

plot_diagnostic.brma <- function(x, parameter = NULL, parameter_mods = NULL, parameter_scale = NULL,
                                 type, plot_type = "base", lags = 30, component = "auto", ...,
                                 statistic = "value", batch_size = NULL) {
  .analysis(x)
  if (missing(type)) .invalid("Supply a diagnostic type.")
  render <- function(..., individual = NULL) {
    data <- prepare_plot(x, "diagnostic", parameter, type = type, statistic = statistic,
                         component = component, parameter_mods = parameter_mods, parameter_scale = parameter_scale,
                         batch_size = batch_size, lags = lags, individual = individual)
    .plot_output(data, plot_type, ...)
  }
  render(...)
}

