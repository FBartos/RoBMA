# Two independent prior coordinates sampled on a deterministic rank-one
# lattice. Each marginal uses all 10,000 midpoint probabilities. Inactive
# PET and PEESE branches share the intercept and have zero slope.
.bias_prior_curve <- function(fit, x, transform, shift_only = FALSE, conditional = FALSE) {
  n <- 10000L
  index <- seq_len(n) - 1L
  u <- (index + .5) / n
  v <- ((6181L * index) %% n + .5) / n
  if (!shift_only) components <- .coordinate_prior(fit, "mu_intercept")
  prior_sample <- function(p, mass, laws) {
    edges <- c(0, cumsum(mass / sum(mass)))
    branch <- findInterval(p, edges)
    values <- numeric(n)
    for (j in seq_along(laws)) {
      rows <- which(branch == j)
      if (!length(rows) || is.null(laws[[j]])) next
      q <- (p[rows] - edges[j]) / (edges[j + 1L] - edges[j])
      values[rows] <- BayesTools::bt_quantile(laws[[j]], q)
    }
    list(value = values, branch = branch)
  }
  location <- if (shift_only) list(value = 0) else
    prior_sample(u, vapply(components, function(x) x$mass, 0), lapply(components, "[[", "law"))
  keep <- if (conditional) which(fit$bias$kind %in% c("PET","PEESE")) else seq_along(fit$bias$kind)
  slope <- prior_sample(v, fit$bias$prior[keep], lapply(fit$bias$branches[keep], function(b) {
    if (b$kind %in% c("PET","PEESE")) b$law
  }))
  mechanism <- fit$bias$kind[keep[slope$branch]]
  pet <- fit$bias$sign * slope$value * (mechanism == "PET")
  peese <- fit$bias$sign * slope$value * (mechanism == "PEESE")
  band <- vapply(x, function(se) {
    z <- location$value + se * pet + se^2 * peese
    stats::quantile(z, c(.025, .5, .975), type = 1L, names = FALSE)
  }, numeric(3L))
  if (!is.null(transform)) band <- exp(band)
  .plot_require(all(is.finite(band)), "Prior intervals exceed the displayed range.")
  out <- list(line = data.frame(x = x, low = band[1L, ], y = band[2L, ], high = band[3L, ]))
  if (shift_only) out$curve_type <- "pet_peese"
  out
}

.bias_panel <- function(fit, weights, options) {
  .plot_flag(options$prior, "prior")
  .plot_flag(options$show_data, "show_data")
  bias <- fit$bias
  accepted <- if (weights) "selection" else c("PET", "PEESE")
  if (!any(bias$kind %in% accepted)) {
    .plot_error("The requested bias component is absent from the model.", "RoBMA_unsupported_plot")
  }
  draws <- fit$draws
  observed <- NULL
  if (weights) {
    .plot_flag(options$rescale_p_values, "rescale_p_values")
    local <- !fit$averaged && length(bias$branches) == 1L
    two <- local && identical(bias$branches[[1L]]$side, "two-sided")
    cuts <- if (two) c(0, bias$branches[[1L]]$steps, 1) else bias$cuts
    ticks <- if (options$rescale_p_values) seq(0, 1, length.out = length(cuts)) else cuts
    columns <- paste0("omega[", seq_len(length(cuts) - 1L), "]")
    .plot_require(all(columns %in% colnames(draws)) && all(diff(cuts) > 0),
                  "The fitted weights do not match the declared bins.")
    omega <- draws[, columns, drop = FALSE]
    limits <- apply(omega, 2L, stats::quantile, probs = c(.025, .975), type = 7L)
    bins <- cbind(low = limits[1L, ], y = colMeans(omega), high = limits[2L, ])
    # The repeated boundaries give a vertical jump at every cut.
    line <- data.frame(x = as.vector(rbind(ticks[-length(ticks)], ticks[-1L])),
                       bins[rep(seq_len(nrow(bins)), each = 2L), , drop = FALSE], row.names = NULL)
    if (options$show_data) {
      z <- fit$y / fit$se
      p <- if (two) 2 * stats::pnorm(-abs(z)) else stats::pnorm(-bias$sign * z)
      observed <- data.frame(p = p, x = stats::approx(cuts, ticks, xout = p)$y)
    }
    return(list(line = line, studies = observed, cuts = cuts, ticks = ticks,
                side = if (two) "two-sided" else "one-sided"))
  }

  .plot_require(!fit$has_mods, "A PET-PEESE plot requires a model without moderators.")
  xlim_explicit <- !is.null(options$xlim)
  if (is.null(options$xlim)) {
    max_se <- max(c(1, fit$se[is.finite(fit$se)]))
    options$xlim <- BayesTools::bt_pretty_axes(c(0, max_se), support = c(0, Inf), include_zero = TRUE)$limits
  }
  .plot_require(is.numeric(options$xlim) && length(options$xlim) == 2L &&
                all(is.finite(options$xlim)) && options$xlim[1L] >= 0 && diff(options$xlim) > 0,
                "Use two increasing nonnegative standard errors for xlim.")
  transform <- options$transformation
  if (!is.null(transform)) .plot_choice(transform, "exp", "transformation")
  scale <- if (is.null(transform)) identity else exp
  # Each draw contributes its own line. Reuse shared Harrell-Davis order-statistic
  # weights column-by-column without allocating a full draws-by-grid matrix.
  n <- nrow(draws)
  hd <- .chart_hd_weights(n, c(.025, .5, .975))
  coefficient <- function(name) {
    if (name %in% bias$kind) bias$sign * draws[, name] else 0
  }
  intercept <- draws[, "mu_intercept"]
  pet <- coefficient("PET")
  peese <- coefficient("PEESE")
  x <- seq(options$xlim[1L], options$xlim[2L], length.out = 1000L)
  bands <- vapply(x, function(se) {
    y <- scale(intercept + se * pet + se^2 * peese)
    .plot_require(all(is.finite(y)), "The requested PET-PEESE scale is not finite.")
    .chart_hd_vector(y, hd)
  }, numeric(3L))
  if (options$show_data) observed <- data.frame(yi = scale(fit$y), sei = fit$se)
  list(line = data.frame(x = x, low = bands[1L, ], y = bands[2L, ], high = bands[3L, ]),
       studies = observed, transformation = transform,
       xlim = options$xlim, xlim_explicit = xlim_explicit,
       prior = if (options$prior) .bias_prior_curve(fit, x, transform))
}

.draw_bias_panel <- function(p, weights, gg, col, main, xlab, ylab, xlim, ylim, ...,
                             dots_data = NULL, dots_prior = NULL, pch = 21, bg = "grey70",
                             cex = 1, size = 1.8, overlay = FALSE, las = 1, bty = "n",
                             cex.axis = 1, cex.lab = 1, cex.main = 1.1, theme = NULL) {
  .data <- NULL
  line <- p$line
  studies <- p$studies
  base <- list(col = .chart_or(col, "black"), lty = 1, lwd = if (gg) .7 else 1.5, alpha = .25)
  style <- .layer_style(list(...), base)
  prior <- .layer_style(dots_prior, list(col = "grey50", lty = 1, lwd = if (gg) .6 else 1, alpha = .15))
  rug <- .layer_style(dots_data, list(col = "black", lty = 1, lwd = if (gg) .45 else 1, alpha = 1),
                      c("col", "lwd", "lty", "alpha", "side", "rug_side"))
  .plot_require(length(style$col) == 1L && length(prior$col) == 1L, "Choose one line colour per layer.")
  side <- .chart_or(rug$rug_side, .chart_or(rug$side, "bottom"))
  .plot_choice(side, c("bottom", "top"), "rug side")
  if (is.null(xlab)) xlab <- if (weights) expression(italic(p)*"-value") else "Standard error"
  w_vals <- c(line$low, line$high, line$y, p$prior$line$low, p$prior$line$high, p$prior$line$y)
  w_vals <- w_vals[is.finite(w_vals)]
  is_rel_weight <- weights && length(w_vals) && max(w_vals) > 1 + 1e-12
  if (is.null(ylab)) ylab <- if (weights) {
    if (is_rel_weight) "Weight" else "Probability"
  } else if (is.null(p$transformation)) {
    "Effect size"
  } else "Exponentiated effect size"

  user_xlim <- !is.null(xlim) || (!weights && isTRUE(p$xlim_explicit))
  if (is.null(xlim) && !weights && isTRUE(p$xlim_explicit) && !is.null(p$xlim)) xlim <- p$xlim
  user_ylim <- !is.null(ylim)
  if (!user_xlim) {
    x_raw <- if (weights) range(line$x) else range(c(line$x, studies$sei[is.finite(studies$sei)], 0))
    if (weights) {
      xlim <- x_raw
      x_ticks <- p$ticks
      x_labels <- as.character(p$cuts)
    } else {
      x_ax <- BayesTools::bt_pretty_axes(x_raw, support = c(0, Inf), include_zero = TRUE)
      xlim <- x_ax$limits
      x_ticks <- x_ax$ticks
      x_labels <- x_ax$labels
    }
  } else if (weights) {
    x_ticks <- p$ticks
    x_labels <- as.character(p$cuts)
  } else {
    x_ax <- BayesTools::bt_pretty_axes(xlim, support = c(-Inf, Inf))
    x_ticks <- x_ax$ticks[x_ax$ticks >= xlim[1L] - 1e-9 & x_ax$ticks <= xlim[2L] + 1e-9]
    if (length(x_ticks) < 2L) x_ticks <- xlim
    x_labels <- as.character(x_ticks)
  }

  y_sup <- if (weights) {
    if (is_rel_weight) c(0, Inf) else c(0, 1)
  } else c(-Inf, Inf)
  if (!user_ylim) {
    values <- if (weights) {
      c(w_vals, 0)
    } else {
      # Anchor PET-PEESE y-limits to the posterior band and observed studies so a
      # heavy-tailed Cauchy prior band does not squash the fitted curve and data.
      c(line$low, line$high, line$y, studies$yi)
    }
    values <- values[is.finite(values)]
    y_ax <- BayesTools::bt_pretty_axes(range(values), support = y_sup, include_zero = weights)
    ylim <- y_ax$limits
    y_ticks <- y_ax$ticks
    y_labels <- y_ax$labels
  } else {
    y_ax <- BayesTools::bt_pretty_axes(ylim, support = c(-Inf, Inf))
    y_ticks <- y_ax$ticks[y_ax$ticks >= ylim[1L] - 1e-9 & y_ax$ticks <= ylim[2L] + 1e-9]
    if (length(y_ticks) < 2L) y_ticks <- ylim
    y_labels <- as.character(y_ticks)
  }

  layer <- function(tab, style) {
    fill <- .chart_or(style$col.fill, grDevices::adjustcolor(style$col, alpha.f = style$alpha))
    if (gg) return(list(
      ggplot2::geom_ribbon(data = tab, ggplot2::aes(x = .data$x, ymin = .data$low, ymax = .data$high),
                           fill = fill),
      ggplot2::geom_path(data = tab, ggplot2::aes(x = .data$x, y = .data$y), colour = style$col,
                         linetype = style$lty, linewidth = style$lwd)))
    graphics::polygon(c(tab$x, rev(tab$x)), c(tab$low, rev(tab$high)), col = fill, border = NA)
    graphics::lines(tab$x, tab$y, col = style$col, lwd = style$lwd, lty = style$lty)
  }
  if (overlay) {
    rendered <- layer(line, style)
    if (gg) return(rendered)
    return(invisible(NULL))
  }
  if (gg) {
    use_theme <- if (!is.null(theme)) theme else theme_robma(legend_position = "none")
    chart <- ggplot2::ggplot(line)
    if (!is.null(p$prior)) chart <- chart + layer(p$prior$line, prior)
    chart <- chart + layer(line, style) +
      ggplot2::scale_x_continuous(breaks = x_ticks, labels = x_labels,
                                  expand = ggplot2::expansion(mult = 0.04)) +
      ggplot2::scale_y_continuous(breaks = y_ticks, labels = y_labels,
                                  expand = ggplot2::expansion(mult = 0.04)) +
      ggplot2::coord_cartesian(xlim = xlim, ylim = ylim, expand = TRUE) +
      ggplot2::guides(x = ggplot2::guide_axis(cap = "both"),
                      y = ggplot2::guide_axis(cap = "both")) +
      ggplot2::labs(x = xlab, y = ylab, title = main) +
      use_theme
    if (!is.null(studies)) chart <- chart + if (weights) {
      ggplot2::geom_rug(data = studies, mapping = ggplot2::aes(x = .data$x),
                        sides = if (side == "top") "t" else "b", colour = rug$col,
                        linewidth = rug$lwd, alpha = rug$alpha, linetype = rug$lty)
    } else ggplot2::geom_point(data = studies, mapping = ggplot2::aes(x = .data$sei, y = .data$yi),
                               shape = pch, colour = rug$col, fill = .chart_or(bg, NA), size = size)
    attr(chart, "sec_axis") <- FALSE
    return(chart)
  }
  graphics::plot(NA_real_, NA_real_, xlim = xlim, ylim = ylim, type = "n",
                 main = .chart_or(main, ""), xlab = xlab, ylab = ylab,
                 xaxt = "n", yaxt = "n", bty = "n", las = las, xaxs = "r", yaxs = "r",
                 cex.lab = cex.lab, cex.main = cex.main)
  graphics::axis(1, at = x_ticks, labels = x_labels, las = if (las %in% c(0, 1)) 1 else las, cex.axis = cex.axis)
  graphics::axis(2, at = y_ticks, labels = y_labels, las = las, cex.axis = cex.axis)
  if (!identical(bty, "n")) graphics::box(bty = bty)
  if (!is.null(p$prior)) layer(p$prior$line, prior)
  layer(line, style)
  if (!is.null(studies)) {
    if (weights) {
      graphics::rug(studies$x, side = if (side == "top") 3 else 1,
                    col = grDevices::adjustcolor(rug$col, alpha.f = rug$alpha), lty = rug$lty, lwd = rug$lwd)
    } else graphics::points(studies$sei, studies$yi, pch = pch, col = rug$col, bg = bg, cex = cex)
  }
  invisible(NULL)
}

plot_weightfunction <- function(x, ...) UseMethod("plot_weightfunction")
plot_pet_peese <- function(x, ...) UseMethod("plot_pet_peese")

plot_weightfunction.brma <- function(x, rescale_p_values = TRUE, prior = FALSE, plot_type = "base",
                                    show_data = TRUE, dots_data = NULL, dots_prior = NULL, ...) {
  .analysis(x)
  data <- prepare_plot(x, "weightfunction", rescale_p_values = rescale_p_values,
                       prior = prior, show_data = show_data)
  .plot_output(data, plot_type, ..., dots_data = dots_data, dots_prior = dots_prior)
}

plot_pet_peese.brma <- function(x, show_data = TRUE, prior = FALSE, plot_type = "base",
                                dots_prior = NULL, ...) {
  .analysis(x)
  .regression_plot(x, show_data, prior, plot_type, ..., dots_prior = dots_prior)
}

.regression_plot <- function(x, show_data, prior, plot_type, ..., transformation = NULL, xlim = NULL) {
  data <- prepare_plot(x, "pet_peese", show_data = show_data, prior = prior,
                       transformation = transformation, xlim = xlim)
  .plot_output(data, plot_type, ..., xlim = xlim)
}

.overlay_prior <- function(p, prior) {
  .validate_prior_panel(prior)
  .plot_require(!is.null(prior$curves) || !is.null(prior$spikes),
                "A prior overlay requires a coefficient distribution.")
  peaks <- c(p$curves$y, prior$curves$y)
  atoms <- c(p$spikes$mass, prior$spikes$mass)
  ratio <- if (length(peaks) && length(atoms)) max(peaks) / max(atoms) else 1
  p$ratio <- prior$ratio <- ratio
  if (!is.null(p$spikes)) p$spikes$y <- p$spikes$mass * ratio
  if (!is.null(prior$spikes)) prior$spikes$y <- prior$spikes$mass * ratio
  p$prior <- prior
  p
}

.series_layers <- function(p, gg, col, lty = 1, lwd = 1) {
  n_series <- length(p$labels)
  if (n_series > 1L && (length(col) > 1L || length(lty) > 1L || length(lwd) > 1L)) {
    .plot_require(length(col) >= 1L && length(lty) >= 1L && length(lwd) >= 1L,
                  "Supply at least one style value per layer.")
    col <- rep_len(col, n_series)
    lty <- rep_len(lty, n_series)
    lwd <- rep_len(lwd, n_series)
    layers <- lapply(seq_len(n_series), function(i) {
      .series_layers(.density_subset(p, i), gg, col[i], lty[i], lwd[i])
    })
    if (gg) return(do.call(c, layers))
    return(invisible(NULL))
  }
  if (length(col) > 1L) col <- col[1L]
  if (length(lty) > 1L) lty <- lty[1L]
  if (length(lwd) > 1L) lwd <- lwd[1L]
  xy <- if (!is.null(p$curves) && "segment_id" %in% names(p$curves)) {
    p$curves
  } else {
    .curve_with_drops(p$curves, p$bounds)
  }
  pt <- p$spikes
  if (gg) {
    .data <- NULL
    lines_gg <- list()
    if (!is.null(xy) && nrow(xy)) {
      if ("segment_id" %in% names(xy) && "cue" %in% names(xy)) {
        for (cue_val in c("solid", "dotted")) {
          sub_c <- xy[xy$cue == cue_val, , drop = FALSE]
          if (!nrow(sub_c)) next
          use_lty <- if (identical(cue_val, "dotted")) "dotted" else lty
          lines_gg[[length(lines_gg) + 1L]] <- ggplot2::geom_path(
            data = sub_c, mapping = ggplot2::aes(x = .data$x, y = .data$y, group = .data$segment_id),
            colour = col, linetype = use_lty, linewidth = lwd, inherit.aes = FALSE
          )
        }
      } else {
        lines_gg[[1L]] <- ggplot2::geom_path(
          data = xy, mapping = ggplot2::aes(x = .data$x, y = .data$y, group = .data$group),
          colour = col, linetype = lty, linewidth = lwd, inherit.aes = FALSE
        )
      }
    }
    dots <- if (!is.null(pt)) ggplot2::geom_segment(data = pt, mapping = ggplot2::aes(
      x = .data$x, xend = .data$x, yend = .data$y), y = 0, colour = col, linetype = lty,
      linewidth = lwd, inherit.aes = FALSE, arrow = grid::arrow(length = grid::unit(2, "mm")))
    return(c(lines_gg, if (!is.null(dots)) list(dots)))
  }
  if (!is.null(xy) && nrow(xy)) {
    if ("segment_id" %in% names(xy) && "cue" %in% names(xy)) {
      for (sid in unique(xy$segment_id)) {
        seg <- xy[xy$segment_id == sid, , drop = FALSE]
        use_lty <- if (identical(seg$cue[1L], "dotted")) 3L else lty
        graphics::lines(seg$x, seg$y, col = col, lty = use_lty, lwd = lwd)
      }
    } else {
      for (label in unique(xy$group)) {
        i <- xy$group == label
        graphics::lines(xy$x[i], xy$y[i], col = col, lty = lty, lwd = lwd)
      }
    }
  }
  if (!is.null(pt)) graphics::arrows(pt$x, 0, pt$x, pt$y, col = col, lty = lty, lwd = max(lwd, 1.5), length = .08)
  invisible(NULL)
}

.active_base_state <- function() {
  if (grDevices::dev.cur() <= 1L) return(NULL)
  usr_now <- graphics::par("usr")
  state <- .plot_state[[as.character(grDevices::dev.cur())]]
  same_plot <- !is.null(state) && is.numeric(state$usr) && length(state$usr) == 4L &&
    all(is.finite(state$usr)) && all(is.finite(usr_now)) &&
    isTRUE(all.equal(state$usr, usr_now, tolerance = 1e-6))
  if (same_plot) return(state)
  BayesTools::bt_device_state()
}

ggplot_add.RoBMA_spike_overlay <- function(object, plot, ...) {
  attr_prob <- attr(plot, "robma_probability_only", exact = TRUE)
  if (is.null(attr_prob)) attr_prob <- attr(plot, "bt_pure_spike", exact = TRUE)
  attr_ratio <- attr(plot, "robma_spike_ratio", exact = TRUE)
  if (is.null(attr_ratio)) attr_ratio <- attr(plot, "bt_spike_ratio", exact = TRUE)
  attr_spec <- attr(plot, "bt_plot_spec", exact = TRUE)
  cap_h <- if (!is.null(attr_spec) && isTRUE(attr_spec$clipping$y_capped)) {
    attr_spec$clipping$cap_height
  } else {
    attr(plot, "bt_cap_height", exact = TRUE)
  }
  explicit_ratio <- attr(object, "robma_explicit_ratio", exact = TRUE)
  meta <- attr(object, "robma_overlay_meta", exact = TRUE)
  has_spikes <- !is.null(meta$panel$spikes) || !is.null(meta$panel$prior$spikes)
  has_curves <- !is.null(meta$panel$curves) || !is.null(meta$panel$prior$curves)
  host_dual <- isTRUE(attr(plot, "sec_axis", exact = TRUE)) || isTRUE(attr(plot, "bt_dual_axis", exact = TRUE))
  if (has_curves && isTRUE(attr_prob) && !host_dual && is.null(explicit_ratio)) {
    .plot_error("Cannot overlay a continuous density onto a probability-only plot.")
  }
  if (has_spikes && !isTRUE(attr_prob) && is.null(attr_ratio) && is.null(explicit_ratio)) {
    .plot_error("Overlaying point masses requires a host plot with a probability axis or matching explicit ylim and ylim2.")
  }
  target_ratio <- if (isTRUE(attr_prob)) {
    1
  } else if (!is.null(explicit_ratio)) {
    explicit_ratio
  } else if (!is.null(attr_ratio)) {
    attr_ratio
  } else {
    1
  }
  built_ratio <- attr(object, "robma_built_ratio", exact = TRUE)
  needs_rebuild <- !isTRUE(all.equal(target_ratio, built_ratio, tolerance = 1e-12)) || !is.null(cap_h)
  chosen <- if (!needs_rebuild) {
    unclass(object)
  } else {
    p <- meta$panel
    p$ratio <- target_ratio
    if (!is.null(p$spikes)) p$spikes$y <- p$spikes$mass * target_ratio
    if (!is.null(p$prior$spikes)) {
      p$prior$ratio <- target_ratio
      p$prior$spikes$y <- p$prior$spikes$mass * target_ratio
    }
    if (!is.null(cap_h)) {
      if (!is.null(p$curves)) p$curves <- BayesTools::bt_clip_cue4(p$curves, cap_h)
      if (!is.null(p$prior$curves)) p$prior$curves <- BayesTools::bt_clip_cue4(p$prior$curves, cap_h)
    }
    before <- if (!is.null(p$prior)) .series_layers(p$prior, TRUE, meta$prior$col, meta$prior$lty, meta$prior$lwd)
    after <- .series_layers(p, TRUE, meta$style$col, meta$style$lty, meta$style$lwd)
    c(before, after)
  }
  for (item in chosen) plot <- ggplot2::ggplot_add(item, plot, ...)
  if (!is.null(attr_prob)) attr(plot, "robma_probability_only") <- attr_prob
  if (!is.null(attr_ratio)) attr(plot, "robma_spike_ratio") <- attr_ratio
  if (!is.null(attr_spec)) attr(plot, "bt_plot_spec") <- attr_spec
  plot
}

.overlay_series <- function(record, plot_type = "base", col = "black", lty = 1, lwd = 1, ...,
                            ylim = NULL, ylim2 = NULL, dots_prior = NULL) {
  style <- .layer_style(list(...), list(col = col, lty = lty, lwd = lwd), c("col", "lty", "lwd"))
  default <- if (record$kind == "prior") style else list(col = "grey55", lty = 1, lwd = 1)
  prior <- .layer_style(dots_prior, default, c("col","lty","lwd"))
  if (record$kind == "prior") style <- prior
  .plot_choice(plot_type, c("base","ggplot"), "plot_type")
  p <- record$payload
  .plot_require(!is.null(p$spikes) || !is.null(p$curves), "Select a coefficient distribution to overlay.")
  mixed <- (!is.null(p$spikes) || !is.null(p$prior$spikes)) &&
    (!is.null(p$curves) || !is.null(p$prior$curves))
  pure_spike <- .is_pure_spike(p, trace = FALSE)
  has_spikes <- !is.null(p$spikes) || !is.null(p$prior$spikes)
  gg <- plot_type == "ggplot"
  explicit_ratio <- NULL
  if (mixed) {
    if (!gg || (!is.null(ylim) && !is.null(ylim2))) {
      p <- .shared_scale(p, ylim, ylim2)
      if (gg) explicit_ratio <- p$ratio
    } else if (!is.null(ylim) || !is.null(ylim2)) {
      p <- .shared_scale(p, ylim, ylim2)
    } else {
      # Defer probability-axis matching to ggplot_add.RoBMA_spike_overlay() on the host ggplot
      p <- .normalize_pure_spike(p)
    }
  } else if (pure_spike) {
    if (!gg) {
      state <- .active_base_state()
      if (!is.null(state) && isTRUE(state$pure_spike)) {
        p <- .normalize_pure_spike(p)
      } else if (!is.null(state) && !is.null(state$ylim2)) {
        p <- .shared_scale(p, .chart_or(ylim, state$ylim), .chart_or(ylim2, state$ylim2))
      } else if (!is.null(ylim) && !is.null(ylim2)) {
        p <- .shared_scale(p, ylim, ylim2)
      } else {
        p <- .normalize_pure_spike(p)
      }
    } else if (!is.null(ylim) && !is.null(ylim2)) {
      p <- .shared_scale(p, ylim, ylim2)
      explicit_ratio <- p$ratio
    } else {
      p <- .normalize_pure_spike(p)
    }
  } else if (!is.null(ylim2)) {
    p <- .shared_scale(p, ylim, ylim2)
  }
  if (!gg) {
    state <- .active_base_state()
    if (!is.null(state) && !is.null(state$cap_height)) {
      if (!is.null(p$curves)) p$curves <- BayesTools::bt_clip_cue4(p$curves, state$cap_height)
      if (!is.null(p$prior$curves)) p$prior$curves <- BayesTools::bt_clip_cue4(p$prior$curves, state$cap_height)
    }
  }
  before <- if (!is.null(p$prior)) .series_layers(p$prior, gg, prior$col, prior$lty, prior$lwd)
  after <- .series_layers(p, gg, style$col, style$lty, style$lwd)
  if (gg) {
    out <- c(before, after)
    if (has_spikes || mixed) {
      p_unit <- .normalize_pure_spike(p)
      attr(out, "robma_explicit_ratio") <- explicit_ratio
      attr(out, "robma_built_ratio") <- p$ratio
      attr(out, "robma_overlay_meta") <- list(panel = p_unit, style = style, prior = prior)
      class(out) <- c("RoBMA_spike_overlay", "list")
    }
    return(out)
  }
  invisible(NULL)
}

.live_overlay <- function(record, plot_type = "base", ..., ylim = NULL, ylim2 = NULL, as_data = FALSE) {
  .plot_flag(as_data, "as_data")
  if (as_data) return(record$payload)
  p <- record$payload
  if (identical(record$parameter, "omega") && length(p$labels) > 1L) {
    .plot_error("Select one omega bin with 'level' or 'omega[...]' to overlay.")
  }
  # For base graphics the current coordinate system identifies the visible
  # density limits. A custom secondary axis must be supplied explicitly.
  mixed <- (!is.null(p$spikes) || !is.null(p$prior$spikes)) &&
    (!is.null(p$curves) || !is.null(p$prior$curves))
  has_spikes <- !is.null(p$spikes) || !is.null(p$prior$spikes)
  if (plot_type == "base" && has_spikes && is.null(ylim2)) {
    if (mixed) .plot_require(grDevices::dev.cur() > 1L, "Draw a distribution before overlaying a density.")
    if (grDevices::dev.cur() > 1L) {
      state <- .active_base_state()
      if (!is.null(state)) {
        if (!is.null(state$ylim2)) {
          if (is.null(ylim)) ylim <- state$ylim
          ylim2 <- state$ylim2
        } else if (mixed) {
          if (is.null(ylim)) ylim <- state$ylim
          ylim2 <- c(0, 1)
        }
      } else if (mixed) {
        if (is.null(ylim)) {
          usr <- graphics::par("usr")[3:4]
          if (identical(graphics::par("yaxs"), "r") && all(is.finite(usr))) {
            span <- (usr[2L] - usr[1L]) / 1.08
            lo <- usr[1L] + 0.04 * span
            hi <- usr[2L] - 0.04 * span
            if (abs(lo) <= 1e-6 * max(1, abs(hi)) && hi > 0) usr <- c(0, hi)
          }
          ylim <- usr
        }
        ylim2 <- c(0, 1)
      }
    }
  }
  draw_plot(record, plot_type, ..., ylim = ylim, ylim2 = ylim2, add = TRUE)
}

.line_record <- function(object, parameter = NULL, prior = FALSE, type = NULL,
                         conditional = FALSE, standardized_coefficients = FALSE,
                         parameter_mods = NULL, parameter_scale = NULL, component = "auto",
                         output_measure = NULL, transform = NULL, level = NULL,
                         density_method = NULL, density_control = NULL) {
  fit <- .analysis(object)
  .plot_flag(prior, "prior")
  .plot_flag(standardized_coefficients, "standardized_coefficients")
  .plot_flag(conditional, "conditional")
  marginal <- inherits(object, "marginal_means.brma")
  if (marginal) {
    .plot_require(!conditional && !standardized_coefficients && is.null(parameter_mods) &&
                  is.null(parameter_scale) && component == "auto" && is.null(level),
                  "For marginal lines select the term and type.")
    parameter <- .chart_or(parameter, object$terms[1L])
    if (!prior) {
      return(prepare_plot(object, "marginal_means", parameter, type = type,
        output_measure = output_measure, transform = transform, density_method = density_method,
        density_control = density_control))
    }
    selected <- .chart_or(type, object$type)
    .plot_choice(selected, c("averaged","conditional"), "type")
    conditional <- selected == "conditional"
  } else {
    .plot_require(is.null(type), "Use conditional for fitted-model lines.")
    if (!prior) {
      return(prepare_plot(object, "posterior", parameter, conditional = conditional, level = level,
        output_measure = output_measure, transform = transform, component = component,
        parameter_mods = parameter_mods, parameter_scale = parameter_scale,
        standardized_coefficients = standardized_coefficients,
        density_method = .chart_or(density_method, "KDE"), density_control = density_control))
    }
    if (!is.null(parameter) && is.null(parameter_mods) && is.null(parameter_scale)) {
      selected <- .plot_cell(fit, parameter, component)
      .plot_require(is.null(level) || is.null(selected$level), "Specify a factor level only once.")
      level <- .chart_or(level, selected$level)
      parameter <- selected$term
    } else parameter <- .plot_selector(fit, parameter, parameter_mods, parameter_scale, component)
  }
  resolved_comp <- attr(parameter, "component", exact = TRUE)
  parameter <- as.character(parameter)
  .plot_require(is.null(density_method) && is.null(density_control),
                "Choose a posterior density estimator only for posterior overlays.")
  panel <- .plot_prior_overlay(object, parameter, conditional, standardized_coefficients, component = resolved_comp)
  if (!marginal) panel <- .factor_series(panel, fit, parameter, level, FALSE)
  panel <- .transform_posterior(panel, object, parameter, output_measure, transform)
  .plot_record(fit$source, "prior", parameter, panel)
}

lines.brma <- function(x, parameter = NULL, parameter_mods = NULL, parameter_scale = NULL, prior = FALSE,
                       standardized_coefficients = FALSE, conditional = FALSE, output_measure = NULL,
                       transform = NULL, plot_type = "base", dots_prior = NULL,
                       density_method = c("KDE","qCMDE","IWMDE"), density_control = NULL,
                       component = "auto", ..., level = NULL) {
  record <- .line_record(x, parameter, prior, conditional = conditional,
    parameter_mods = parameter_mods, parameter_scale = parameter_scale, component = component,
    standardized_coefficients = standardized_coefficients, output_measure = output_measure,
    transform = transform, level = level,
    density_method = if (!missing(density_method)) match.arg(density_method), density_control = density_control)
  .live_overlay(record, plot_type, ..., dots_prior = dots_prior)
}

lines.marginal_means.brma <- function(x, parameter, prior = FALSE, ...) {
  .marginal_overlay(x, if (!missing(parameter)) parameter, prior, ...)
}

.marginal_overlay <- function(x, parameter, prior, ..., type = NULL, output_measure = NULL,
                              transform = NULL, density_method = NULL, density_control = NULL) {
  record <- .line_record(x, parameter, prior, type = type, output_measure = output_measure,
                         transform = transform, density_method = density_method, density_control = density_control)
  .live_overlay(record, ...)
}


plot_diagnostic_trace.brma <- function(x, parameter = NULL, parameter_mods = NULL, parameter_scale = NULL,
                                       type = "trace", plot_type = "base", lags = 30, component = "auto", ...,
                                       statistic = "value", batch_size = NULL) {
  plot_diagnostic(x, parameter, parameter_mods, parameter_scale, type, plot_type, lags, component, ...,
                  statistic = statistic, batch_size = batch_size)
}

plot_diagnostic_density.brma <- function(x, parameter = NULL, parameter_mods = NULL, parameter_scale = NULL,
                                         type = "density", plot_type = "base", lags = 30, component = "auto", ...) {
  plot_diagnostic(x, parameter, parameter_mods, parameter_scale, type, plot_type, lags, component, ...)
}

plot_diagnostic_autocorrelation.brma <- function(x, parameter = NULL, parameter_mods = NULL,
                                                 parameter_scale = NULL, type = "autocorrelation",
                                                 plot_type = "base", lags = 30, component = "auto", ...) {
  plot_diagnostic(x, parameter, parameter_mods, parameter_scale, type, plot_type, lags, component, ...)
}

plot_models.default <- function(x, ...) .unsupported("Model probabilities for this object")
plot_models.RoBMA <- function(x, parameter = NULL, component = "auto", predictor_view = "levels",
                              component_view = "inclusion", group_labels = FALSE, labels = NULL,
                              decreasing = TRUE, separator_probability, model_ticks = TRUE,
                              col = NULL, col_bias = NULL, legend = FALSE, legend_position = "bottom",
                              plot_type = "base", ...) {
  .analysis(x)
  if (missing(separator_probability)) separator_probability <- NULL
  panel <- prepare_plot(x, "models", parameter, component = component, component_view = component_view,
                        predictor_view = predictor_view, decreasing = decreasing, labels = labels)
  .plot_output(panel, plot_type, ..., legend = legend, col = col, group_labels = group_labels,
            separator_probability = separator_probability, model_ticks = model_ticks,
            col_bias = col_bias, legend_position = legend_position)
}
