.model_colours <- c(positive = "#3173A2", negative = "#C44932",
                    included = "#303D49", excluded = "#F2F4F6")

.okabe_ito <- c("#E69F00", "#56B4E9", "#009E73", "#F0E442",
                "#0072B2", "#D55E00", "#CC79A7", "#999999")

.plot_state <- new.env(parent = emptyenv())

.curve_with_drops <- function(xy, bounds, poles = NULL) {
  if (is.null(xy) || !nrow(xy) || is.null(bounds) || !nrow(bounds)) return(xy)
  groups <- unique(xy$group)
  parts <- lapply(groups, function(g) {
    sub <- xy[xy$group == g, , drop = FALSE]
    if (!nrow(sub)) return(sub)
    b <- bounds[bounds$group == g, , drop = FALSE]
    if (!nrow(b)) return(sub)
    lo <- b$lower[1L]
    hi <- b$upper[1L]
    if (!is.null(poles) && is.data.frame(poles) && nrow(poles)) {
      gp <- if ("group" %in% names(poles)) poles[is.na(poles$group) | poles$group == g, , drop = FALSE] else poles
      if (nrow(gp)) {
        if (is.finite(lo) && any(abs(gp$x - lo) <= 1e-9 * max(1, abs(lo)))) lo <- -Inf
        if (is.finite(hi) && any(abs(gp$x - hi) <= 1e-9 * max(1, abs(hi)))) hi <- Inf
      }
    }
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
  has_custom_bias <- !is.null(col_bias[["bias"]]) && !identical(ink, unname(palette["included"]))
  has_custom_nobias <- !is.null(col_bias[["no_bias"]]) && !identical(empty, unname(palette["excluded"]))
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
    } else {
      # Consolidate each bias state independently when it shares the ordinary
      # inclusion/exclusion colour so the legend has no duplicate swatches.
      keys[rows] <- ifelse(
        p$cells$state[rows] == "included",
        if (has_custom_bias) "Bias" else "included",
        if (has_custom_nobias) "No bias" else "excluded"
      )
    }
  }
  list(colours = palette, keys = keys)
}

.model_legend_label <- function(keys) {
  map <- c(positive = "Positive", negative = "Negative",
           included = "Included", excluded = "Excluded")
  ifelse(keys %in% names(map), unname(map[keys]), keys)
}

.draw_models <- function(p, gg, legend, col, main, xlab, ylab, group_labels = FALSE,
                         separator_probability = NULL, model_ticks = TRUE, col_bias = NULL,
                         legend_position = "bottom", theme = NULL, cex.axis = NULL, cex.lab = NULL,
                         cex.main = NULL, las = 1, bty = "n", ...) {
  dots <- list(...)
  base_extra <- list()
  if (length(dots)) {
    .plot_require(!is.null(names(dots)) && all(nzchar(names(dots))) && !anyDuplicated(names(dots)),
                  "Specify each graphical option once by name.")
    if (!gg) {
      base_keys <- intersect(names(dots), .robma_base_plot_params)
      if (length(base_keys)) {
        base_extra <- dots[base_keys]
        dots[base_keys] <- NULL
      }
    }
    if (length(dots)) .plot_error("Unsupported model display option.", "RoBMA_unsupported_plot")
  }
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
  break_labels <- .model_legend_label(breaks)
  headings <- rle(p$rows$group)
  centers <- cumsum(headings$lengths) - (headings$lengths - 1) / 2
  has_groups <- isTRUE(group_labels) && any(nzchar(headings$values))
  if (gg) {
    .data <- NULL
    use_theme <- if (!is.null(theme)) theme else theme_robma(legend_position = if (legend) legend_position else "none")
    if (has_groups) {
      top_headings <- rle(rev(p$rows$group))
      n_runs <- length(top_headings$lengths)
      run_levels <- as.character(seq_len(n_runs))
      run_by_row <- factor(rev(rep(run_levels, top_headings$lengths)), levels = run_levels)
      z$run <- run_by_row[z$row]
      group_names <- stats::setNames(top_headings$values, run_levels)
    }
    chart <- ggplot2::ggplot(z) +
      ggplot2::geom_rect(ggplot2::aes(xmin = .data$left, xmax = .data$right,
        ymin = .data$row - .47, ymax = .data$row + .47, fill = .data$colour)) +
      ggplot2::scale_fill_manual(values = palette, breaks = breaks, labels = break_labels, name = NULL) +
      ggplot2::scale_x_continuous(breaks = seq(0, 1, 0.2), expand = ggplot2::expansion(mult = 0.02)) +
      ggplot2::scale_y_continuous(breaks = seq_len(n), labels = p$labels,
                                  expand = ggplot2::expansion(mult = 0.02)) +
      ggplot2::guides(x = ggplot2::guide_axis(cap = "both")) +
      ggplot2::labs(title = main, x = xlab, y = ylab) +
      use_theme +
      ggplot2::theme(
        legend.position = if (legend) legend_position else "none",
        axis.line.y = ggplot2::element_blank(),
        axis.ticks.y = ggplot2::element_blank()
      )
    if (has_groups) {
      chart <- chart +
        ggplot2::facet_grid(
          rows = ggplot2::vars(run = .data$run), scales = "free_y", space = "free_y", switch = "y",
          labeller = ggplot2::labeller(run = ggplot2::as_labeller(group_names))
        ) +
        ggplot2::theme(
          panel.spacing.y = grid::unit(4, "pt"),
          strip.background = ggplot2::element_blank(),
          strip.placement = "outside",
          strip.text.y.left = ggplot2::element_text(angle = 0, face = "bold", hjust = 0)
        )
    }
    extra_th <- list()
    if (!is.null(cex.axis)) extra_th$axis.text <- ggplot2::element_text(size = ggplot2::rel(0.9 * cex.axis))
    if (!is.null(cex.lab)) extra_th$axis.title <- ggplot2::element_text(size = ggplot2::rel(cex.lab))
    if (!is.null(cex.main)) extra_th$plot.title <- ggplot2::element_text(size = ggplot2::rel(cex.main))
    if (length(extra_th)) chart <- chart + do.call(ggplot2::theme, extra_th)
    if (length(splits)) {
      if (has_groups) {
        split_df <- do.call(rbind, lapply(run_levels, function(rk) {
          rs <- which(run_by_row == rk)
          data.frame(x = splits, ymin = min(rs) - .47, ymax = max(rs) + .47,
                     run = factor(rk, levels = run_levels))
        }))
        chart <- chart + ggplot2::geom_segment(
          data = split_df,
          ggplot2::aes(x = .data$x, xend = .data$x, y = .data$ymin, yend = .data$ymax),
          linetype = 3, colour = "grey65", linewidth = .35
        )
      } else {
        chart <- chart + ggplot2::annotate("segment", x = splits, xend = splits,
            y = .53, yend = n + .47, linetype = 3, colour = "grey65", linewidth = .35)
      }
    }
    if (length(ticks)) {
      if (has_groups) {
        tick_df <- data.frame(x = ticks, y = .5, yend = .35,
                              run = factor(run_levels[length(run_levels)], levels = run_levels))
        chart <- chart + ggplot2::geom_segment(
          data = tick_df,
          ggplot2::aes(x = .data$x, xend = .data$x, y = .data$y, yend = .data$yend),
          linewidth = .25
        )
      } else {
        chart <- chart + ggplot2::annotate("segment", x = ticks, xend = ticks,
            y = .5, yend = .35, linewidth = .25)
      }
    }
    attr(chart, "n_rows") <- n
    attr(chart, "sec_axis") <- FALSE
    return(chart)
  }
  legend <- legend && length(breaks) > 0L
  side <- legend_position %in% c("left","right")
  limits <- c(0, 1)
  height <- c(.5, n + .5)
  use_cex_axis <- .chart_or(cex.axis, graphics::par("cex.axis"))
  use_cex_lab  <- .chart_or(cex.lab,  graphics::par("cex.lab"))
  use_cex_main <- .chart_or(cex.main, graphics::par("cex.main"))
  # Reserve outer margins cleanly for row labels, left group headings, and legend
  # without shrinking the plotting box; restore margins on exit.
  old_mai <- graphics::par("mai")
  new_mai <- old_mai
  fig_fin <- graphics::par("fin")
  fig_w <- fig_fin[1L]
  fig_h <- fig_fin[2L]
  csi <- graphics::par("csi")
  leg_cex <- 0.8 * use_cex_axis
  max_left <- max(old_mai[2L], min(3.4, 0.55 * fig_w, fig_w - old_mai[4L] - 0.8))
  label_w <- max(graphics::strwidth(p$labels, units = "inches", cex = 0.85 * use_cex_axis))
  group_w <- if (has_groups) {
    max(graphics::strwidth(headings$values, units = "inches", cex = 0.85 * use_cex_axis, font = 2L)) + 0.22
  } else 0
  needed_left <- label_w + group_w + if (is.null(ylab)) 0.35 else 0.65
  new_mai[2L] <- min(max_left, max(old_mai[2L], needed_left))
  if (legend) {
    if (legend_position == "bottom") {
      needed_bot <- (graphics::par("mgp")[1L] + 2.2) * csi + 0.25
      new_mai[1L] <- min(max(old_mai[1L], needed_bot), max(old_mai[1L], 0.42 * fig_h))
    } else if (legend_position == "top") {
      has_main <- !is.null(main) && (!is.character(main) || (length(main) == 1L && !is.na(main) && nzchar(main)))
      needed_top <- (if (has_main) 2.4 else 1.0) * csi + 0.30
      new_mai[3L] <- min(max(old_mai[3L], needed_top), max(old_mai[3L], 0.35 * fig_h))
    } else if (legend_position == "right") {
      leg_w <- max(graphics::strwidth(break_labels, units = "inches", cex = leg_cex)) + 0.55
      new_mai[4L] <- min(max(old_mai[4L], leg_w), max(old_mai[4L], 0.35 * fig_w))
    } else if (legend_position == "left") {
      leg_w <- max(graphics::strwidth(break_labels, units = "inches", cex = leg_cex)) + 0.55
      new_mai[2L] <- min(max(new_mai[2L], new_mai[2L] + leg_w), max(new_mai[2L], 0.55 * fig_w))
    }
  }
  if (any(abs(new_mai - old_mai) > 0.02)) {
    graphics::par(mai = new_mai)
    on.exit(graphics::par(mai = old_mai), add = TRUE)
  }
  axis_extra <- base_extra[intersect(names(base_extra), c("col.axis", "font.axis", "family", "mgp", "tcl", "tck", "fg", "lwd.ticks"))]
  plot_args <- list(
    x = limits, y = height, type = "n",
    yaxt = .chart_or(base_extra[["yaxt"]], "n"), xaxt = .chart_or(base_extra[["xaxt"]], "n"),
    xaxs = .chart_or(base_extra[["xaxs"]], "i"), yaxs = .chart_or(base_extra[["yaxs"]], "r"),
    bty = "n", las = las, main = main, xlab = xlab, ylab = .chart_or(ylab, ""),
    cex.lab = use_cex_lab, cex.main = use_cex_main
  )
  extra_plot_keys <- setdiff(names(base_extra), c("xaxt", "yaxt", "xaxs", "yaxs", "lwd.ticks"))
  if (length(extra_plot_keys)) plot_args[extra_plot_keys] <- base_extra[extra_plot_keys]
  do.call(graphics::plot, plot_args, quote = TRUE)
  if (!isFALSE(base_extra[["axes"]]) && is.null(base_extra[["xaxt"]])) {
    do.call(graphics::axis, c(list(side = 1L, at = seq(0, 1, .2),
                                   las = if (las %in% c(0, 1)) 1 else las, cex.axis = use_cex_axis), axis_extra), quote = TRUE)
    if (length(ticks)) {
      tick_extra <- axis_extra[setdiff(names(axis_extra), "tcl")]
      do.call(graphics::axis, c(list(side = 1L, at = ticks, labels = FALSE, tcl = -.2), tick_extra), quote = TRUE)
    }
  }
  graphics::rect(z$left, z$row - .47, z$right, z$row + .47, col = palette[z$colour], border = NA)
  if (length(splits)) graphics::segments(splits, .53, splits, n + .47, col = "grey65", lty = 3)
  available <- graphics::par("mai")[2L] - if (is.null(ylab)) .15 else .40
  width <- max(graphics::strwidth(p$labels, units = "inches"))
  g_raw_w <- if (has_groups) max(graphics::strwidth(headings$values, units = "inches", font = 2L)) else 0
  total_raw_w <- width + if (has_groups) g_raw_w + 0.18 else 0
  size <- min(0.85 * use_cex_axis, max(0.45, available / max(total_raw_w, 1e-6)))
  if (!isFALSE(base_extra[["axes"]]) && is.null(base_extra[["yaxt"]])) {
    y_extra <- axis_extra[setdiff(names(axis_extra), c("mgp", "lwd.ticks"))]
    do.call(graphics::axis, c(list(side = 2L, at = seq_len(n), labels = p$labels, las = las, tick = FALSE,
                                   mgp = c(2, .4, 0), cex.axis = size), y_extra), quote = TRUE)
    if (has_groups) {
      usr <- graphics::par("usr")
      pin <- graphics::par("pin")
      x_per_in <- diff(usr[1:2]) / max(pin[1L], 0.1)
      label_in <- max(graphics::strwidth(p$labels, units = "inches", cex = size)) + 0.4 * csi
      group_x <- usr[1L] - (label_in + 0.16) * x_per_in
      graphics::text(group_x, centers, labels = headings$values, adj = c(1, 0.5),
                     cex = size, font = 2L, xpd = NA)
    }
  }
  if (!isFALSE(base_extra[["axes"]]) && !identical(bty, "n")) graphics::box(bty = bty)
  if (legend) {
    old_xpd <- graphics::par(xpd = NA)
    on.exit(graphics::par(xpd = old_xpd), add = TRUE)
    usr <- graphics::par("usr")
    pin <- graphics::par("pin")
    y_per_in <- diff(usr[3:4]) / max(pin[2L], 0.1)
    x_per_in <- diff(usr[1:2]) / max(pin[1L], 0.1)
    if (legend_position == "bottom") {
      y_pos <- usr[3L] - (graphics::par("mgp")[1L] + 1.15) * csi * y_per_in
      graphics::legend(x = 0.5, y = y_pos, legend = break_labels, fill = palette[breaks],
                       border = "grey45", cex = leg_cex, horiz = TRUE, bty = "n",
                       xjust = 0.5, yjust = 1)
    } else if (legend_position == "top") {
      y_pos <- usr[4L] + 0.35 * csi * y_per_in
      graphics::legend(x = 0.5, y = y_pos, legend = break_labels, fill = palette[breaks],
                       border = "grey45", cex = leg_cex, horiz = TRUE, bty = "n",
                       xjust = 0.5, yjust = 0)
    } else if (legend_position == "right") {
      x_pos <- usr[2L] + 0.12 * x_per_in
      graphics::legend(x = x_pos, y = mean(usr[3:4]), legend = break_labels, fill = palette[breaks],
                       border = "grey45", cex = leg_cex, horiz = FALSE, bty = "n",
                       xjust = 0, yjust = 0.5)
    } else {
      x_pos <- usr[1L] - (label_w + 0.35) * x_per_in
      graphics::legend(x = x_pos, y = mean(usr[3:4]), legend = break_labels, fill = palette[breaks],
                       border = "grey45", cex = leg_cex, horiz = FALSE, bty = "n",
                       xjust = 1, yjust = 0.5)
    }
  }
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
                         legend_position = "bottom", ylab2 = "Probability", par_name = NULL,
                         ylim2 = NULL, las = 1, bty = "n", cex.axis = NULL, cex.lab = NULL,
                         cex.main = NULL, y_cap = "auto", coverage = NULL, tail_iqr = NULL,
                         x_range = NULL, theme = NULL, frame = "floating") {
  dots <- list(...)
  if (length(dots)) {
    .plot_require(!is.null(names(dots)) && all(nzchar(names(dots))) && !anyDuplicated(names(dots)),
                  "Specify each graphical option once by name.")
  }
  layer_keys <- intersect(names(dots), c("col", "color", "colour", "lty", "linetype", "lwd", "linewidth"))
  layer_opts <- dots[layer_keys]
  if (!is.null(col)) {
    if (any(c("col", "color", "colour") %in% names(layer_opts))) {
      .plot_error("Conflicting graphical options supplied: col and color/colour.")
    }
    layer_opts$col <- col
  }
  o <- .layer_style(layer_opts, list(col = NULL, lty = 1, lwd = if (gg) 0.7 else 1.5),
                    c("col", "lty", "lwd"))
  pass_dots <- dots[setdiff(names(dots), layer_keys)]
  spec <- .series_to_bt_spec(
    p, trace = trace, col = o$col, lty = o$lty, lwd = o$lwd,
    main = main, xlab = xlab, ylab = ylab, ylab2 = ylab2,
    dots_prior = dots_prior, legend = legend, legend_position = legend_position,
    legend_title = legend_title, legend_labels = legend_labels,
    par_name = par_name, x_range = x_range
  )
  resolved <- BayesTools::bt_resolve_layout(
    spec,
    xlim = xlim, ylim = ylim, ylim2 = ylim2,
    y_cap = y_cap,
    coverage = coverage,
    tail_iqr = if (is.null(tail_iqr)) 4 else tail_iqr,
    x_range = if (is.null(x_range)) spec$metadata$x_range else x_range,
    legend = legend
  )
  if (gg) {
    return(do.call(BayesTools::bt_draw_plot, c(list(
      resolved, plot_type = "ggplot",
      cex.axis = cex.axis, cex.lab = cex.lab, cex.main = cex.main,
      las = las, bty = bty, theme = theme, frame = frame
    ), pass_dots), quote = TRUE))
  }
  do.call(BayesTools::bt_draw_plot, c(list(
    resolved, plot_type = "base",
    cex.axis = cex.axis, cex.lab = cex.lab, cex.main = cex.main,
    las = las, bty = bty, frame = frame
  ), pass_dots), quote = TRUE)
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
    if (plot_type == "ggplot") return(BayesTools::bt_plot_collection(panels, ids = names(panels)))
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
    return(.overlay_series(data, plot_type, col = col, ylim = ylim, ...))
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
    if (gg) return(BayesTools::bt_plot_collection(charts, ids = p$panels))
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
    if (gg) return(BayesTools::bt_plot_collection(setNames(charts, p$labels), ids = p$labels))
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
    if (gg) return(BayesTools::bt_plot_collection(setNames(charts, p$levels), ids = p$levels))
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
  if (missing(density_method)) density_method <- RoBMA.get_option("default_density_method.plot")
  .plot_choice(density_method, c("KDE", "qCMDE", "IWMDE"), "density_method")
  dots <- list(...)
  supplied <- list(
    conditional = conditional, component = component,
    output_measure = output_measure, transform = transform,
    level = level, individual = individual,
    parameter_mods = parameter_mods, parameter_scale = parameter_scale,
    standardized_coefficients = standardized_coefficients,
    prior = prior, density_method = density_method, density_control = density_control
  )
  data <- .prepare_plot_impl(x, "posterior", parameter = parameter, supplied = supplied,
                             prior_xlim = if (isTRUE(prior)) dots$xlim else NULL)
  .plot_output(data, plot_type, ..., dots_prior = dots_prior)
}

plot.marginal_means.brma <- function(x, parameter, type = NULL, prior = FALSE, plot_type = "base",
                                     dots_prior = NULL, output_measure = NULL, transform = NULL,
                                     density_method = NULL, density_control = NULL, add = FALSE, ...) {
  .analysis(x)
  if (missing(parameter)) parameter <- x$terms[1L]
  .plot_flag(add, "add")
  dots <- list(...)
  supplied <- list(
    type = type, output_measure = output_measure, transform = transform,
    prior = prior, density_method = density_method, density_control = density_control
  )
  data <- .prepare_plot_impl(x, "marginal_means", parameter = parameter, supplied = supplied,
                             prior_xlim = if (isTRUE(prior)) dots$xlim else NULL)
  .plot_output(data, plot_type, ..., add = add, dots_prior = dots_prior)
}

plot_models.brma <- function(x, parameter = NULL, ..., predictor_view = "levels",
                             decreasing = TRUE, plot_type = "base") {
  data <- prepare_plot(x, "models", parameter, predictor_view = predictor_view, decreasing = decreasing)
  .plot_output(data, plot_type, ...)
}

plot_diagnostic.brma <- function(x, parameter = NULL, parameter_mods = NULL, parameter_scale = NULL,
                                 type, plot_type = "base", lags = 30, component = "auto", ...,
                                 statistic = "value", batch_size = NULL, standardized_coefficients = FALSE) {
  .analysis(x)
  if (missing(type)) .invalid("Supply a diagnostic type.")
  render <- function(..., individual = NULL) {
    data <- prepare_plot(x, "diagnostic", parameter, type = type, statistic = statistic,
                         component = component, parameter_mods = parameter_mods, parameter_scale = parameter_scale,
                         batch_size = batch_size, lags = lags, individual = individual,
                         standardized_coefficients = standardized_coefficients)
    .plot_output(data, plot_type, ...)
  }
  render(...)
}

