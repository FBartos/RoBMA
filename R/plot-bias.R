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
                             cex.axis = NULL, cex.lab = NULL, cex.main = NULL, theme = NULL) {
  .data <- NULL
  line <- p$line
  studies <- p$studies
  dots <- list(...)
  base_extra <- list()
  if (!gg && length(dots)) {
    base_keys <- intersect(names(dots), .robma_base_plot_params)
    if (length(base_keys)) {
      base_extra <- dots[base_keys]
      dots[base_keys] <- NULL
    }
  }
  if ("shape" %in% names(dots)) {
    if (!missing(pch)) .plot_error("Conflicting graphical options supplied: pch, shape.")
    pch <- dots[["shape"]]
    dots[["shape"]] <- NULL
  }
  if (!is.null(col) && any(c("col", "color", "colour") %in% names(dots))) {
    .plot_error("Conflicting graphical options supplied: col and color/colour.")
  }
  alpha_explicit <- "alpha" %in% names(dots)
  prior_alpha_explicit <- is.list(dots_prior) && "alpha" %in% names(dots_prior)
  base <- list(col = .chart_or(col, "black"), lty = 1, lwd = if (gg) .7 else 1.5, alpha = .25)
  style <- .layer_style(dots, base)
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
    x_ax <- BayesTools::bt_pretty_axes(xlim, support = c(-Inf, Inf), enclose = FALSE)
    x_ticks <- x_ax$ticks
    x_labels <- x_ax$labels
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
    y_ax <- BayesTools::bt_pretty_axes(ylim, support = c(-Inf, Inf), enclose = FALSE)
    y_ticks <- y_ax$ticks
    y_labels <- y_ax$labels
  }

  layer <- function(tab, style, apply_alpha = FALSE) {
    fill <- if (is.null(style$col.fill)) {
      grDevices::adjustcolor(style$col, alpha.f = style$alpha)
    } else if (isTRUE(apply_alpha)) {
      grDevices::adjustcolor(style$col.fill, alpha.f = style$alpha)
    } else {
      style$col.fill
    }
    if (gg) return(list(
      ggplot2::geom_ribbon(data = tab, ggplot2::aes(x = .data$x, ymin = .data$low, ymax = .data$high),
                           fill = fill),
      ggplot2::geom_path(data = tab, ggplot2::aes(x = .data$x, y = .data$y), colour = style$col,
                         linetype = style$lty, linewidth = style$lwd)))
    graphics::polygon(c(tab$x, rev(tab$x)), c(tab$low, rev(tab$high)), col = fill, border = NA)
    graphics::lines(tab$x, tab$y, col = style$col, lwd = style$lwd, lty = style$lty)
  }
  if (overlay) {
    rendered <- layer(line, style, alpha_explicit)
    if (gg) return(rendered)
    return(invisible(NULL))
  }
  if (gg) {
    use_theme <- if (!is.null(theme)) theme else theme_robma(legend_position = "none")
    chart <- ggplot2::ggplot(line)
    if (!is.null(p$prior)) chart <- chart + layer(p$prior$line, prior, prior_alpha_explicit)
    x_std <- user_xlim && !weights
    y_std <- user_ylim
    chart <- chart + layer(line, style, alpha_explicit) +
      ggplot2::scale_x_continuous(
        breaks = if (x_std) ggplot2::waiver() else x_ticks,
        labels = if (x_std) ggplot2::waiver() else x_labels,
        expand = ggplot2::expansion(mult = 0.04)
      ) +
      ggplot2::scale_y_continuous(
        breaks = if (y_std) ggplot2::waiver() else y_ticks,
        labels = if (y_std) ggplot2::waiver() else y_labels,
        expand = ggplot2::expansion(mult = 0.04)
      ) +
      ggplot2::coord_cartesian(xlim = xlim, ylim = ylim, expand = TRUE) +
      ggplot2::guides(
        x = ggplot2::guide_axis(cap = if (x_std) "none" else "both"),
        y = ggplot2::guide_axis(cap = if (y_std) "none" else "both")
      ) +
      ggplot2::labs(x = xlab, y = ylab, title = main) +
      use_theme
    extra_th <- list()
    if (!is.null(cex.axis)) extra_th$axis.text <- ggplot2::element_text(size = ggplot2::rel(0.9 * cex.axis))
    if (!is.null(cex.lab)) extra_th$axis.title <- ggplot2::element_text(size = ggplot2::rel(cex.lab))
    if (!is.null(cex.main)) extra_th$plot.title <- ggplot2::element_text(size = ggplot2::rel(cex.main))
    if (length(extra_th)) chart <- chart + do.call(ggplot2::theme, extra_th)
    if (!is.null(studies)) chart <- chart + if (weights) {
      ggplot2::geom_rug(data = studies, mapping = ggplot2::aes(x = .data$x),
                        sides = if (side == "top") "t" else "b", colour = rug$col,
                        linewidth = rug$lwd, alpha = rug$alpha, linetype = rug$lty)
    } else ggplot2::geom_point(data = studies, mapping = ggplot2::aes(x = .data$sei, y = .data$yi),
                               shape = pch, colour = rug$col, fill = .chart_or(bg, NA), size = size)
    attr(chart, "sec_axis") <- FALSE
    return(chart)
  }
  use_cex_axis <- .chart_or(cex.axis, graphics::par("cex.axis"))
  use_cex_lab  <- .chart_or(cex.lab,  graphics::par("cex.lab"))
  use_cex_main <- .chart_or(cex.main, graphics::par("cex.main"))
  axis_extra <- base_extra[intersect(names(base_extra), c("col.axis", "font.axis", "family", "mgp", "tcl", "tck", "fg", "lwd.ticks"))]
  plot_args <- list(
    x = NA_real_, y = NA_real_, xlim = xlim, ylim = ylim, type = "n",
    main = .chart_or(main, ""), xlab = xlab, ylab = ylab,
    xaxt = .chart_or(base_extra$xaxt, "n"), yaxt = .chart_or(base_extra$yaxt, "n"),
    bty = "n", las = las,
    xaxs = .chart_or(base_extra$xaxs, "r"), yaxs = .chart_or(base_extra$yaxs, "r"),
    cex.lab = use_cex_lab, cex.main = use_cex_main
  )
  extra_plot_keys <- setdiff(names(base_extra), c("xaxt", "yaxt", "xaxs", "yaxs", "lwd.ticks"))
  if (length(extra_plot_keys)) plot_args[extra_plot_keys] <- base_extra[extra_plot_keys]
  do.call(graphics::plot, plot_args, quote = TRUE)
  if (!isFALSE(base_extra[["axes"]])) {
    if (is.null(base_extra[["xaxt"]])) {
      .draw_robma_base_axis(1L, x_ticks, x_labels, xlim, user_xlim && !weights, las, use_cex_axis, axis_extra)
    }
    if (is.null(base_extra[["yaxt"]])) {
      .draw_robma_base_axis(2L, y_ticks, y_labels, ylim, user_ylim, las, use_cex_axis, axis_extra)
    }
    if (!identical(bty, "n")) graphics::box(bty = bty)
  }
  if (!is.null(p$prior)) layer(p$prior$line, prior, prior_alpha_explicit)
  layer(line, style, alpha_explicit)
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

.series_layers <- function(p, gg, col, lty = 1, lwd = 1, alpha = 1) {
  n_series <- length(p$labels)
  if (n_series > 1L && (length(col) > 1L || length(lty) > 1L || length(lwd) > 1L)) {
    .plot_require(length(col) >= 1L && length(lty) >= 1L && length(lwd) >= 1L,
                  "Supply at least one style value per layer.")
    col <- rep_len(col, n_series)
    lty <- rep_len(lty, n_series)
    lwd <- rep_len(lwd, n_series)
    if (gg) {
      .data <- NULL
      out <- list()
      for (i in seq_len(n_series)) {
        sub_p <- .density_subset(p, i)
        sub_p$spikes <- NULL
        out <- c(out, .series_layers(sub_p, TRUE, col[i], lty[i], lwd[i], alpha = alpha))
      }
      if (!is.null(p$spikes) && nrow(p$spikes)) {
        pt <- p$spikes
        idx <- match(as.character(pt$group), p$labels)
        idx[is.na(idx)] <- 1L
        col_a <- col[idx]
        lty_a <- lty[idx]
        lwd_a <- lwd[idx]
        if (length(unique(col_a)) == 1L) col_a <- col_a[1L]
        if (length(unique(lty_a)) == 1L) lty_a <- lty_a[1L]
        if (length(unique(lwd_a)) == 1L) lwd_a <- lwd_a[1L]
        out[[length(out) + 1L]] <- ggplot2::geom_segment(
          data = pt, mapping = ggplot2::aes(x = .data$x, xend = .data$x, yend = .data$y),
          y = 0, colour = col_a, linetype = lty_a, linewidth = lwd_a, alpha = alpha,
          inherit.aes = FALSE, arrow = grid::arrow(length = grid::unit(2, "mm"))
        )
      }
      return(out)
    }
    for (i in seq_len(n_series)) {
      .series_layers(.density_subset(p, i), FALSE, col[i], lty[i], lwd[i], alpha = alpha)
    }
    return(invisible(NULL))
  }
  if (length(col) > 1L) col <- col[1L]
  if (length(lty) > 1L) lty <- lty[1L]
  if (length(lwd) > 1L) lwd <- lwd[1L]
  xy <- if (!is.null(p$curves) && "segment_id" %in% names(p$curves)) {
    p$curves
  } else {
    .curve_with_drops(p$curves, p$bounds, p$poles)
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
            colour = col, linetype = use_lty, linewidth = lwd, alpha = alpha, inherit.aes = FALSE
          )
        }
      } else {
        lines_gg[[1L]] <- ggplot2::geom_path(
          data = xy, mapping = ggplot2::aes(x = .data$x, y = .data$y, group = .data$group),
          colour = col, linetype = lty, linewidth = lwd, alpha = alpha, inherit.aes = FALSE
        )
      }
    }
    dots <- if (!is.null(pt) && nrow(pt)) ggplot2::geom_segment(data = pt, mapping = ggplot2::aes(
      x = .data$x, xend = .data$x, yend = .data$y), y = 0, colour = col, linetype = lty,
      linewidth = lwd, alpha = alpha, inherit.aes = FALSE, arrow = grid::arrow(length = grid::unit(2, "mm")))
    return(c(lines_gg, if (!is.null(dots)) list(dots)))
  }
  use_col <- if (!is.null(alpha) && is.numeric(alpha) && length(alpha) == 1L && is.finite(alpha) && alpha < 1) {
    grDevices::adjustcolor(col, alpha.f = alpha)
  } else col
  if (!is.null(xy) && nrow(xy)) {
    if ("segment_id" %in% names(xy) && "cue" %in% names(xy)) {
      for (sid in unique(xy$segment_id)) {
        seg <- xy[xy$segment_id == sid, , drop = FALSE]
        use_lty <- if (identical(seg$cue[1L], "dotted")) 3L else lty
        graphics::lines(seg$x, seg$y, col = use_col, lty = use_lty, lwd = lwd)
      }
    } else {
      for (label in unique(xy$group)) {
        i <- xy$group == label
        graphics::lines(xy$x[i], xy$y[i], col = use_col, lty = lty, lwd = lwd)
      }
    }
  }
  if (!is.null(pt) && nrow(pt)) {
    graphics::arrows(pt$x, 0, pt$x, pt$y, col = use_col, lty = lty, lwd = max(lwd, 1.5), length = .08)
  }
  invisible(NULL)
}

.active_base_state <- function() {
  BayesTools::bt_device_state()
}

.overlay_boundary_guides <- function(p, host_xlim = NULL, host_ylim = NULL,
                                     cap_h = NULL, host_y_cap_disabled = FALSE) {
  empty <- data.frame(x = numeric(0), ymin = numeric(0), ymax = numeric(0),
                      side = character(0), stringsAsFactors = FALSE)
  if (isTRUE(host_y_cap_disabled) || is.null(host_xlim) || length(host_xlim) != 2L || any(!is.finite(host_xlim)) ||
      is.null(host_ylim) || length(host_ylim) != 2L || any(!is.finite(host_ylim))) {
    return(empty)
  }
  x_vis <- sort(as.numeric(host_xlim))
  y_lim <- sort(as.numeric(host_ylim))
  y_lo <- max(0, y_lim[1L])
  y_hi <- if (!is.null(cap_h) && is.finite(cap_h) && cap_h > y_lo) min(y_lim[2L], cap_h) else y_lim[2L]
  if (!is.finite(y_hi) || y_hi <= y_lo) return(empty)

  collect <- function(panel) {
    if (is.null(panel)) return(list())
    xy <- panel$curves
    poles <- panel$poles
    bnds <- panel$bounds
    if (is.null(xy) || !is.data.frame(xy) || !nrow(xy) ||
        is.null(poles) || !is.data.frame(poles) || !nrow(poles) ||
        is.null(bnds) || !is.data.frame(bnds) || !nrow(bnds)) return(list())
    has_p_grp <- "group" %in% names(poles)
    has_b_grp <- "group" %in% names(bnds)
    out <- list()
    for (g in unique(xy$group)) {
      sub_xy <- xy[xy$group == g, , drop = FALSE]
      if (!"cue" %in% names(sub_xy) || !any(sub_xy$cue == "dotted")) next
      g_poles <- if (has_p_grp) poles[is.na(poles$group) | poles$group == g, , drop = FALSE] else poles
      if (!nrow(g_poles)) next
      g_bnds <- if (has_b_grp) bnds[bnds$group == g, , drop = FALSE] else bnds[1L, , drop = FALSE]
      if (!nrow(g_bnds)) next
      sup_lo <- as.numeric(g_bnds$lower[1L])
      sup_hi <- as.numeric(g_bnds$upper[1L])
      for (k in seq_len(nrow(g_poles))) {
        px <- as.numeric(g_poles$x[k])
        ps <- if ("side" %in% names(g_poles)) as.character(g_poles$side[k]) else "both"
        if (!is.finite(px)) next
        tol_lo <- 1e-9 * max(1, abs(sup_lo))
        tol_hi <- 1e-9 * max(1, abs(sup_hi))
        lower_pole <- identical(ps, "right") && is.finite(sup_lo) && abs(px - sup_lo) <= tol_lo
        upper_pole <- identical(ps, "left")  && is.finite(sup_hi) && abs(px - sup_hi) <= tol_hi
        if (!lower_pole && !upper_pole) next
        visible <- if (lower_pole) (x_vis[1L] <= px && px < x_vis[2L]) else (x_vis[1L] < px && px <= x_vis[2L])
        if (!visible) next
        out[[length(out) + 1L]] <- data.frame(x = px, ymin = y_lo, ymax = y_hi, side = ps, stringsAsFactors = FALSE)
      }
    }
    out
  }
  rows <- c(collect(p$prior), collect(p))
  if (!length(rows)) return(empty)
  out <- do.call(rbind, rows)
  x_tol <- 1e-9 * max(1, diff(x_vis))
  keep <- rep(TRUE, nrow(out))
  if (nrow(out) > 1L) {
    for (i in 2:nrow(out)) {
      dup <- which(keep[seq_len(i - 1L)] & abs(out$x[seq_len(i - 1L)] - out$x[i]) <= x_tol)
      if (length(dup)) {
        d0 <- dup[1L]
        out$ymin[d0] <- min(out$ymin[d0], out$ymin[i])
        out$ymax[d0] <- max(out$ymax[d0], out$ymax[i])
        keep[i] <- FALSE
      }
    }
  }
  out[keep, , drop = FALSE]
}

.clip_overlay_panel <- function(p, host_xlim = NULL, cap_h = NULL, ratio = NULL,
                                host_ylim = NULL, host_ylim2 = NULL,
                                host_pure_spike = FALSE, warn_spikes = TRUE,
                                host_y_cap_disabled = FALSE) {
  clip_curves <- function(xy, bounds, poles = NULL) {
    if (is.null(xy) || !nrow(xy)) return(xy)
    if (!"segment_id" %in% names(xy)) {
      xy <- .curve_with_drops(xy, bounds, poles)
    }
    if (!is.null(host_xlim) && length(host_xlim) == 2L && all(is.finite(host_xlim))) {
      xy <- BayesTools::bt_clip_curve_x(xy, range(host_xlim))
    }
    eff_cap <- cap_h
    if (is.null(eff_cap) && !isTRUE(host_y_cap_disabled) &&
        !is.null(poles) && is.data.frame(poles) && nrow(poles) &&
        !is.null(host_ylim) && length(host_ylim) == 2L && is.finite(host_ylim[2L]) && host_ylim[2L] > 0) {
      # When host is uncapped, still fade genuine visible poles on the overlay at host_ylim[2]
      xr <- if (!is.null(host_xlim) && length(host_xlim) == 2L && all(is.finite(host_xlim))) range(host_xlim) else c(-Inf, Inf)
      px <- as.numeric(poles$x)
      if (any(is.finite(px) & px >= xr[1L] & px <= xr[2L])) eff_cap <- host_ylim[2L]
    }
    if (!is.null(eff_cap) && is.finite(eff_cap)) {
      xy <- BayesTools::bt_clip_cue4(xy, eff_cap)
    }
    xy
  }
  p_limit <- if (!is.null(host_ylim2) && length(host_ylim2) == 2L && all(is.finite(host_ylim2))) {
    max(host_ylim2)
  } else if (isTRUE(host_pure_spike) && !is.null(host_ylim) && length(host_ylim) == 2L && all(is.finite(host_ylim))) {
    max(host_ylim)
  } else if (!is.null(host_ylim) && length(host_ylim) == 2L && all(is.finite(host_ylim)) &&
             !is.null(ratio) && is.finite(ratio) && ratio > 0) {
    max(host_ylim) / ratio
  } else NULL
  warned <- FALSE
  clip_spikes <- function(sp) {
    if (is.null(sp) || !nrow(sp)) return(sp)
    if (!is.null(host_xlim) && length(host_xlim) == 2L && all(is.finite(host_xlim)) && "x" %in% names(sp)) {
      xr <- range(host_xlim)
      x_tol <- 1e-9 * max(1, diff(xr))
      sp <- sp[is.finite(sp$x) & sp$x >= xr[1L] - x_tol & sp$x <= xr[2L] + x_tol, , drop = FALSE]
    }
    if (nrow(sp) && "mass" %in% names(sp)) {
      if (isTRUE(warn_spikes) && !warned && !is.null(p_limit) && is.finite(p_limit) &&
          any(is.finite(sp$mass) & sp$mass > p_limit * (1 + 1e-9))) {
        warning(
          sprintf(
            "Overlaid point-mass probability (%.4g) exceeds the host probability axis maximum (%.4g); supply matching ylim and ylim2 or combine plots before drawing.",
            max(sp$mass[is.finite(sp$mass)]), p_limit
          ),
          call. = FALSE
        )
        warned <<- TRUE
      }
      if (!is.null(ratio) && is.finite(ratio) && ratio > 0) sp$y <- sp$mass * ratio
    }
    sp
  }
  if (!is.null(p$curves)) p$curves <- clip_curves(p$curves, p$bounds, p$poles)
  if (!is.null(p$spikes)) p$spikes <- clip_spikes(p$spikes)
  if (!is.null(p$prior)) {
    if (!is.null(p$prior$curves)) p$prior$curves <- clip_curves(p$prior$curves, p$prior$bounds, p$prior$poles)
    if (!is.null(p$prior$spikes)) p$prior$spikes <- clip_spikes(p$prior$spikes)
  }
  p$guides <- .overlay_boundary_guides(
    p, host_xlim = host_xlim, host_ylim = host_ylim,
    cap_h = cap_h, host_y_cap_disabled = host_y_cap_disabled
  )
  p
}

#' @rdname theme_robma
#' @method ggplot_add RoBMA_spike_overlay
#' @order 2
ggplot_add.RoBMA_spike_overlay <- function(object, plot, ...) {
  attr_prob <- attr(plot, "robma_probability_only", exact = TRUE)
  if (is.null(attr_prob)) attr_prob <- attr(plot, "bt_pure_spike", exact = TRUE)
  attr_ratio <- attr(plot, "robma_spike_ratio", exact = TRUE)
  if (is.null(attr_ratio)) attr_ratio <- attr(plot, "bt_spike_ratio", exact = TRUE)
  attr_spec <- attr(plot, "bt_plot_spec", exact = TRUE)
  cap_h <- if (!is.null(attr_spec) && isTRUE(attr_spec$clipping$y_capped) && !isTRUE(attr_spec$clipping$pole_only)) {
    attr_spec$clipping$cap_height
  } else {
    attr(plot, "bt_cap_height", exact = TRUE)
  }
  host_y_cap_disabled <- isTRUE(attr(plot, "bt_y_cap_disabled", exact = TRUE)) ||
    (!is.null(attr_spec) && isTRUE(attr_spec$clipping$y_cap_disabled))
  host_xlim <- attr(plot, "bt_xlim", exact = TRUE)
  if (is.null(host_xlim) && !is.null(attr_spec)) host_xlim <- attr_spec$axes$x$limits
  host_ylim <- attr(plot, "bt_ylim", exact = TRUE)
  if (is.null(host_ylim) && !is.null(attr_spec)) host_ylim <- attr_spec$axes$y$limits
  host_ylim2 <- attr(plot, "bt_ylim2", exact = TRUE)
  if (is.null(host_ylim2) && !is.null(attr_spec) && !is.null(attr_spec$axes$y2)) host_ylim2 <- attr_spec$axes$y2$limits

  explicit_ratio <- attr(object, "robma_explicit_ratio", exact = TRUE)
  overlay_ylim <- attr(object, "robma_overlay_ylim", exact = TRUE)
  meta <- attr(object, "robma_overlay_meta", exact = TRUE)
  has_spikes <- !is.null(meta$panel$spikes) || !is.null(meta$panel$prior$spikes)
  has_curves <- !is.null(meta$panel$curves) || !is.null(meta$panel$prior$curves)
  host_dual <- isTRUE(attr(plot, "sec_axis", exact = TRUE)) || isTRUE(attr(plot, "bt_dual_axis", exact = TRUE))
  if (has_curves && isTRUE(attr_prob) && !host_dual) {
    .plot_error("Cannot overlay a continuous density onto a probability-only plot.")
  }
  if (!is.null(overlay_ylim) && is.null(explicit_ratio) && has_spikes) {
    if (host_dual && !is.null(host_ylim) && length(host_ylim) == 2L &&
        all(abs(overlay_ylim - host_ylim) <= 1e-6 * max(1, diff(host_ylim)))) {
      # Repeated host primary y-limits preserve the authoritative host ratio.
    } else {
      .plot_error("Supply matching ylim and ylim2 starting at zero for mixed-density overlays.")
    }
  }
  if (has_spikes && !isTRUE(attr_prob) && is.null(attr_ratio) && is.null(explicit_ratio)) {
    .plot_error("Overlaying point masses requires a host plot with a probability axis or matching explicit ylim and ylim2.")
  }
  if (has_spikes && !is.null(explicit_ratio) && !isTRUE(attr_prob) &&
      !is.null(attr_ratio) && is.finite(attr_ratio) && attr_ratio > 0 &&
      abs(explicit_ratio - attr_ratio) > 1e-6 * max(1, attr_ratio)) {
    .plot_error("Explicit ylim/ylim2 ratio disagrees with the host plot's probability scale.")
  }
  target_ratio <- if (isTRUE(attr_prob)) {
    1
  } else if (!is.null(attr_ratio) && is.finite(attr_ratio) && attr_ratio > 0) {
    attr_ratio
  } else if (!is.null(explicit_ratio)) {
    explicit_ratio
  } else {
    1
  }
  p <- meta$panel
  p$ratio <- target_ratio
  p <- .clip_overlay_panel(
    p, host_xlim = host_xlim, cap_h = cap_h, ratio = target_ratio,
    host_ylim = host_ylim, host_ylim2 = if (host_dual) host_ylim2 else NULL,
    host_pure_spike = isTRUE(attr_prob), warn_spikes = has_spikes,
    host_y_cap_disabled = host_y_cap_disabled
  )
  guide_layer <- if (!is.null(p$guides) && nrow(p$guides)) {
    .data <- NULL
    list(ggplot2::geom_segment(
      data = p$guides,
      mapping = ggplot2::aes(x = .data$x, xend = .data$x, y = .data$ymin, yend = .data$ymax),
      colour = "grey75", linetype = "dotted", linewidth = 0.4, inherit.aes = FALSE
    ))
  }
  before <- if (!is.null(p$prior)) {
    .series_layers(p$prior, TRUE, meta$prior$col, meta$prior$lty, meta$prior$lwd, alpha = .chart_or(meta$prior$alpha, 1))
  }
  after <- .series_layers(p, TRUE, meta$style$col, meta$style$lty, meta$style$lwd, alpha = .chart_or(meta$style$alpha, 1))
  chosen <- c(guide_layer, before, after)
  for (item in chosen) plot <- ggplot2::ggplot_add(item, plot, ...)
  if (!is.null(attr_prob)) attr(plot, "robma_probability_only") <- attr_prob
  if (!is.null(attr_ratio)) attr(plot, "robma_spike_ratio") <- attr_ratio
  if (!is.null(attr_spec)) attr(plot, "bt_plot_spec") <- attr_spec
  if (!is.null(host_xlim)) attr(plot, "bt_xlim") <- host_xlim
  if (!is.null(host_ylim)) attr(plot, "bt_ylim") <- host_ylim
  if (!is.null(host_ylim2)) attr(plot, "bt_ylim2") <- host_ylim2
  plot
}

.overlay_series <- function(record, plot_type = "base", col = NULL, lty = 1, lwd = NULL, ...,
                            ylim = NULL, ylim2 = NULL, dots_prior = NULL) {
  .plot_choice(plot_type, c("base","ggplot"), "plot_type")
  gg <- plot_type == "ggplot"
  p <- record$payload
  .plot_require(!is.null(p$spikes) || !is.null(p$curves), "Select a coefficient distribution to overlay.")
  dots <- list(...)
  if (!is.null(col) && any(c("col", "color", "colour") %in% names(dots))) {
    .plot_error("Conflicting graphical options supplied: col and color/colour.")
  }
  if (!missing(lty) && "linetype" %in% names(dots)) {
    .plot_error("Conflicting graphical options supplied: lty and linetype.")
  }
  if (!is.null(lwd) && "linewidth" %in% names(dots)) {
    .plot_error("Conflicting graphical options supplied: lwd and linewidth.")
  }
  n_lbl <- length(p$labels)
  def_col <- if (n_lbl > 1L) BayesTools::bt_palette(n_lbl, "categorical") else "black"
  def_lwd <- if (gg) 0.7 else 1.5
  style <- .layer_style(dots, list(col = .chart_or(col, def_col), lty = lty, lwd = .chart_or(lwd, def_lwd), alpha = 1),
                        c("col", "lty", "lwd", "alpha"))
  default_prior <- if (record$kind == "prior") style else list(col = if (n_lbl > 1L) style$col else "grey55",
                                                               lty = if (n_lbl > 1L) 2L else 1L,
                                                               lwd = if (gg) 0.6 else 1,
                                                               alpha = 1)
  prior <- .layer_style(dots_prior, default_prior, c("col", "lty", "lwd", "alpha"))
  if (record$kind == "prior") style <- prior
  has_curves <- !is.null(p$curves) || !is.null(p$prior$curves)
  has_spikes <- !is.null(p$spikes) || !is.null(p$prior$spikes)
  mixed <- has_curves && has_spikes
  pure_spike <- .is_pure_spike(p, trace = FALSE)
  explicit_ratio <- NULL
  state <- if (!gg) .active_base_state() else NULL
  host_ratio <- NULL
  if (!gg) {
    if (!is.null(state) && has_curves && isTRUE(state$pure_spike) && !isTRUE(state$dual)) {
      .plot_error("Cannot overlay a continuous density onto a probability-only plot.")
    }
    if (!is.null(state) && has_spikes && !isTRUE(state$dual) && !isTRUE(state$pure_spike) &&
        (is.null(ylim) || is.null(ylim2))) {
      .plot_error("Overlaying point masses requires a host plot with a probability axis or matching explicit ylim and ylim2.")
    }
    if (mixed || (!is.null(ylim) && !is.null(ylim2)) || !is.null(ylim2)) {
      p <- .shared_scale(p, ylim, ylim2)
      explicit_ratio <- p$ratio
    } else if (pure_spike) {
      if (!is.null(state) && isTRUE(state$pure_spike)) {
        host_ratio <- 1
        p <- .normalize_pure_spike(p)
      } else if (!is.null(state) && isTRUE(state$dual) && !is.null(state$ratio) &&
                 is.finite(state$ratio) && state$ratio > 0) {
        host_ratio <- state$ratio
        p$ratio <- host_ratio
      } else {
        host_ratio <- 1
        p <- .normalize_pure_spike(p)
      }
    }
    if (!is.null(explicit_ratio)) {
      if (!is.null(state) && has_spikes) {
        if (isTRUE(state$pure_spike)) {
          host_ratio <- 1
        } else if (isTRUE(state$dual) && !is.null(state$ratio) && is.finite(state$ratio) && state$ratio > 0) {
          if (abs(explicit_ratio - state$ratio) > 1e-6 * max(1, state$ratio)) {
            .plot_error("Explicit ylim/ylim2 ratio disagrees with the host plot's probability scale.")
          }
          host_ratio <- state$ratio
        } else {
          host_ratio <- explicit_ratio
        }
      } else {
        host_ratio <- explicit_ratio
      }
    }
    p <- .clip_overlay_panel(
      p,
      host_xlim = if (!is.null(state)) state$xlim else NULL,
      cap_h = if (!is.null(state)) state$cap_height else NULL,
      ratio = host_ratio,
      host_ylim = if (!is.null(state)) state$ylim else ylim,
      host_ylim2 = if (!is.null(state)) state$ylim2 else ylim2,
      host_pure_spike = !is.null(state) && isTRUE(state$pure_spike),
      warn_spikes = has_spikes,
      host_y_cap_disabled = !is.null(state) && isTRUE(state$y_cap_disabled)
    )
    if (!is.null(p$guides) && nrow(p$guides)) {
      graphics::segments(p$guides$x, p$guides$ymin, p$guides$x, p$guides$ymax,
                         col = "grey75", lty = 3L, lwd = 0.8)
    }
    if (!is.null(p$prior)) .series_layers(p$prior, FALSE, prior$col, prior$lty, prior$lwd, alpha = prior$alpha)
    .series_layers(p, FALSE, style$col, style$lty, style$lwd, alpha = style$alpha)
    return(invisible(NULL))
  }
  overlay_ylim <- NULL
  if (!is.null(ylim) && !is.null(ylim2)) {
    p <- .shared_scale(p, ylim, ylim2)
    explicit_ratio <- p$ratio
  } else if (!is.null(ylim2)) {
    p <- .shared_scale(p, ylim, ylim2)
  } else if (!is.null(ylim)) {
    if (!is.numeric(ylim) || length(ylim) != 2L || any(!is.finite(ylim)) || ylim[1L] >= ylim[2L]) {
      .plot_error("Supply two increasing finite limits for 'ylim'.")
    }
    overlay_ylim <- ylim
    p <- .normalize_pure_spike(p)
  } else {
    p <- .normalize_pure_spike(p)
  }
  before <- if (!is.null(p$prior)) .series_layers(p$prior, TRUE, prior$col, prior$lty, prior$lwd, alpha = prior$alpha)
  after <- .series_layers(p, TRUE, style$col, style$lty, style$lwd, alpha = style$alpha)
  out <- c(before, after)
  p_unit <- .normalize_pure_spike(p)
  attr(out, "robma_explicit_ratio") <- explicit_ratio
  attr(out, "robma_overlay_ylim") <- overlay_ylim
  attr(out, "robma_built_ratio") <- p$ratio
  attr(out, "robma_overlay_meta") <- list(panel = p_unit, style = style, prior = prior)
  class(out) <- c("RoBMA_spike_overlay", "list")
  out
}

.live_overlay <- function(record, plot_type = "base", ..., ylim = NULL, ylim2 = NULL, as_data = FALSE) {
  .plot_flag(as_data, "as_data")
  if (as_data) return(record$payload)
  p <- record$payload
  if (identical(record$parameter, "omega") && length(p$labels) > 1L) {
    .plot_error("Select one omega bin with 'level' or 'omega[...]' to overlay.")
  }
  # For base graphics, prefer the resolved BayesTools host state (exact ratio + xlim).
  # Only fall back to graphics::par("usr") when overlaying onto a foreign base plot.
  has_curves <- !is.null(p$curves) || !is.null(p$prior$curves)
  has_spikes <- !is.null(p$spikes) || !is.null(p$prior$spikes)
  mixed <- has_curves && has_spikes
  if (plot_type == "base" && has_spikes && is.null(ylim2)) {
    if (mixed) .plot_require(grDevices::dev.cur() > 1L, "Draw a distribution before overlaying a density.")
    if (grDevices::dev.cur() > 1L) {
      state <- .active_base_state()
      if (!is.null(state)) {
        if (isTRUE(state$dual) && !is.null(state$ratio) && is.finite(state$ratio) && state$ratio > 0) {
          if (!is.null(ylim)) {
            if (!is.numeric(ylim) || length(ylim) != 2L || any(!is.finite(ylim)) ||
                any(abs(ylim - state$ylim) > 1e-6 * max(1, diff(state$ylim)))) {
              .plot_error("Supplied ylim disagrees with the host plot's primary y-axis; omit ylim or supply matching ylim and ylim2.")
            }
          }
          p_top <- if (!is.null(state$ylim2) && length(state$ylim2) == 2L && state$ylim2[2L] > 0) state$ylim2[2L] else 1
          ylim <- c(0, state$ratio * p_top)
          ylim2 <- c(0, p_top)
        } else if (mixed && !isTRUE(state$pure_spike) &&
                   !is.null(state$ylim) && length(state$ylim) == 2L &&
                   all(is.finite(state$ylim)) && state$ylim[1L] == 0 && state$ylim[2L] > 0) {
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
        density_method = .chart_or(density_method, RoBMA.get_option("default_density_method.plot")), density_control = density_control))
    }
    if (!is.null(parameter) && is.null(parameter_mods) && is.null(parameter_scale)) {
      selected <- .plot_cell(fit, parameter, component, isTRUE(standardized_coefficients))
      .plot_require(is.null(level) || is.null(selected$level), "Specify a factor level only once.")
      level <- .chart_or(level, selected$level)
      parameter <- selected$term
    } else parameter <- .plot_selector(fit, parameter, parameter_mods, parameter_scale, component)
  }
  resolved_comp <- attr(parameter, "component", exact = TRUE)
  standardized <- standardized_coefficients || isTRUE(attr(parameter, "at_mean", exact = TRUE))
  parameter <- as.character(parameter)
  .plot_require(is.null(density_method) && is.null(density_control),
                "Choose a posterior density estimator only for posterior overlays.")
  eff_measure <- if (marginal && is.null(output_measure) && is.null(transform)) object$output_measure else output_measure
  eff_transform <- if (marginal && is.null(output_measure) && is.null(transform)) object$transform else transform
  log_sd <- !marginal && (grepl("^tau2?($|_|[(])", parameter) || endsWith(parameter, "exp(intercept)")) && identical(toupper(eff_transform), "LOG")
  src_measure <- if (log_sd) {
    "sd"
  } else if (!marginal && grepl("^(scale:|log_tau[._])", parameter)) {
    "log_sd_ratio"
  } else {
    fit$measure
  }
  line_cov <- .prior_cover_range(
    src_measure, eff_measure, eff_transform,
    log_sd = log_sd, standalone_overlay = TRUE
  )
  panel <- .plot_prior_overlay(object, parameter, conditional, standardized,
                               component = resolved_comp, cover_range = line_cov, level = if (!marginal) level)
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
