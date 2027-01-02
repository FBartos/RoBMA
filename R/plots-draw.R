.clip_poly_box <- function(df, xlim, ylim) {
  if (is.null(df) || nrow(df) < 3L) return(df)
  xr <- range(xlim)
  yr <- range(ylim)
  clip_edge <- function(xs, ys, inside_fn, intersect_fn) {
    n <- length(xs)
    if (n == 0L) return(list(x = numeric(0), y = numeric(0)))
    ox <- numeric(0)
    oy <- numeric(0)
    x1 <- xs[n]; y1 <- ys[n]
    in1 <- inside_fn(x1, y1)
    for (i in seq_len(n)) {
      x2 <- xs[i]; y2 <- ys[i]
      in2 <- inside_fn(x2, y2)
      if (in2) {
        if (!in1) {
          pt <- intersect_fn(x1, y1, x2, y2)
          ox <- c(ox, pt[1L]); oy <- c(oy, pt[2L])
        }
        ox <- c(ox, x2); oy <- c(oy, y2)
      } else if (in1) {
        pt <- intersect_fn(x1, y1, x2, y2)
        ox <- c(ox, pt[1L]); oy <- c(oy, pt[2L])
      }
      x1 <- x2; y1 <- y2; in1 <- in2
    }
    list(x = ox, y = oy)
  }
  p <- list(x = as.numeric(df$x), y = as.numeric(df$y))
  p <- clip_edge(p$x, p$y, function(x, y) x >= xr[1L],
                 function(x1, y1, x2, y2) c(xr[1L], y1 + (xr[1L] - x1) * (y2 - y1) / (x2 - x1)))
  p <- clip_edge(p$x, p$y, function(x, y) x <= xr[2L],
                 function(x1, y1, x2, y2) c(xr[2L], y1 + (xr[2L] - x1) * (y2 - y1) / (x2 - x1)))
  p <- clip_edge(p$x, p$y, function(x, y) y >= yr[1L],
                 function(x1, y1, x2, y2) c(x1 + (yr[1L] - y1) * (x2 - x1) / (y2 - y1), yr[1L]))
  p <- clip_edge(p$x, p$y, function(x, y) y <= yr[2L],
                 function(x1, y1, x2, y2) c(x1 + (yr[2L] - y1) * (x2 - x1) / (y2 - y1), yr[2L]))
  if (length(p$x) < 3L) return(df[0L, , drop = FALSE])
  data.frame(x = p$x, y = p$y)
}

.clip_path_box <- function(df, xlim, ylim) {
  if (is.null(df) || nrow(df) < 2L) return(df)
  xr <- range(xlim)
  yr <- range(ylim)
  xs <- as.numeric(df$x)
  ys <- as.numeric(df$y)
  ox <- numeric(0)
  oy <- numeric(0)
  tol <- 1e-12 * max(1, diff(xr), diff(yr))
  need_sep <- FALSE
  append_pt <- function(px, py) {
    m <- length(ox)
    if (m > 0L && !is.na(ox[m]) && abs(ox[m] - px) <= tol && abs(oy[m] - py) <= tol) return()
    ox <<- c(ox, px); oy <<- c(oy, py)
  }
  for (i in seq_len(length(xs) - 1L)) {
    x0 <- xs[i]; y0 <- ys[i]
    x1 <- xs[i + 1L]; y1 <- ys[i + 1L]
    if (!is.finite(x0) || !is.finite(y0) || !is.finite(x1) || !is.finite(y1)) {
      if (length(ox) && !is.na(ox[length(ox)])) need_sep <- TRUE
      next
    }
    dx <- x1 - x0; dy <- y1 - y0
    p_v <- c(-dx, dx, -dy, dy)
    q_v <- c(x0 - xr[1L], xr[2L] - x0, y0 - yr[1L], yr[2L] - y0)
    t0 <- 0; t1 <- 1; ok <- TRUE
    for (k in 1:4) {
      if (abs(p_v[k]) <= 1e-15) {
        if (q_v[k] < -tol) { ok <- FALSE; break }
      } else {
        t_k <- q_v[k] / p_v[k]
        if (p_v[k] < 0) {
          if (t_k > t1) { ok <- FALSE; break }
          if (t_k > t0) t0 <- t_k
        } else {
          if (t_k < t0) { ok <- FALSE; break }
          if (t_k < t1) t1 <- t_k
        }
      }
    }
    if (!ok || t0 > t1 + 1e-12) {
      if (length(ox) && !is.na(ox[length(ox)])) need_sep <- TRUE
      next
    }
    t0 <- min(max(t0, 0), 1); t1 <- min(max(t1, 0), 1)
    if (need_sep) { ox <- c(ox, NA_real_); oy <- c(oy, NA_real_); need_sep <- FALSE }
    append_pt(x0 + t0 * dx, y0 + t0 * dy)
    append_pt(x0 + t1 * dx, y0 + t1 * dy)
    if (t1 < 1 - 1e-12) need_sep <- TRUE
  }
  if (!length(ox)) return(df[0L, , drop = FALSE])
  data.frame(x = ox, y = oy)
}

.draw_radial <- function(p, gg, main, xlab, ylab, col, xlim, ylim, dots, base_extra) {
  user_xlim <- !is.null(xlim) || isTRUE(p$xlim_explicit)
  user_ylim <- !is.null(ylim) || isTRUE(p$zlim_explicit)
  xlim_use <- .chart_or(xlim, p$xlim)
  zlim_use <- .chart_or(ylim, p$zlim)
  if (!is.numeric(xlim_use) || length(xlim_use) != 2L || any(!is.finite(xlim_use)) || diff(range(xlim_use)) <= 0) {
    .plot_error("Invalid horizontal limits for radial plot.")
  }
  if (!is.numeric(zlim_use) || length(zlim_use) != 2L || any(!is.finite(zlim_use)) || diff(range(zlim_use)) <= 0) {
    .plot_error("Invalid vertical limits for radial plot.")
  }
  xlab_auto <- is.null(xlab) && isTRUE(p$xlab_auto)
  xlab_use <- if (xlab_auto && is.character(p$xlab)) parse(text = p$xlab) else .chart_or(xlab, p$xlab)
  zlab_auto <- is.null(ylab) && isTRUE(p$zlab_auto)
  zlab_use <- if (zlab_auto && is.character(p$zlab)) parse(text = p$zlab) else .chart_or(ylab, p$zlab)
  col_pt <- .chart_or(col, "black")
  shade <- .chart_or(dots[["back"]], "grey90")
  ink <- .chart_or(dots[["col.refline"]], .chart_or(dots[["colref"]], "black"))
  line_width <- .chart_or(dots[["lwd"]], 1)
  gg_line_width <- if (!is.null(dots[["linewidth"]])) dots[["linewidth"]] else 0.5 * line_width
  line_type <- .chart_or(dots[["lty"]], 1)
  pt_alpha <- .chart_or(dots[["alpha"]], 1)
  .plot_require(is.numeric(pt_alpha) && length(pt_alpha) >= 1L &&
                all(is.finite(pt_alpha) & pt_alpha >= 0 & pt_alpha <= 1),
                "Invalid alpha transparency.")
  pch <- .chart_or(dots[["pch"]], 21)
  bg <- .chart_or(dots[["bg"]], "#A6A6A6")
  size <- if (gg) .chart_or(dots[["size"]], 2) else .chart_or(dots[["cex"]], 1)
  las <- .chart_or(dots[["las"]], 1)
  bty <- .chart_or(dots[["bty"]], "n")
  cex_axis <- dots[["cex.axis"]]
  cex_lab <- dots[["cex.lab"]]
  cex_main <- dots[["cex.main"]]
  user_theme <- dots[["theme"]]
  end <- max(xlim_use)
  span <- diff(range(xlim_use))
  ci_xpos <- end + 0.12 * span
  ya_xpos <- end + 0.14 * span
  refline <- data.frame(x = c(0, end), z = c(0, p$beta_plot * end))
  band_up <- transform(refline, z = refline$z + p$z_crit)
  band_lo <- transform(refline, z = refline$z - p$z_crit)
  band <- rbind(band_up, band_lo[2:1, ])
  atz_use <- if (!is.null(ylim) && !isTRUE(p$atz_explicit)) {
    BayesTools::bt_pretty_axes(range(zlim_use), enclose = FALSE)$ticks
  } else {
    p$atz
  }
  x_ax <- BayesTools::bt_pretty_axes(range(xlim_use), support = c(0, Inf), enclose = FALSE)
  build_arcs <- function(asp_rat) {
    arc_slopes <- seq(min(p$aty), max(p$aty), length.out = p$arc_res + 1L)
    arc_c <- .radial_arc_coords(ya_xpos, arc_slopes, asp_rat)
    df_arc <- data.frame(x = arc_c$x, z = arc_c$z)
    df_arc <- df_arc[df_arc$z > min(zlim_use) & df_arc$z < max(zlim_use), , drop = FALSE]
    tick_len <- 0.015 * span
    tl <- .radial_arc_coords(ya_xpos, p$aty, asp_rat)
    tu <- .radial_arc_coords(ya_xpos + tick_len, p$aty, asp_rat)
    df_ticks <- data.frame(x = tl$x, z = tl$z, x_end = tu$x, z_end = tu$z,
                           label = p$aty_labels, stringsAsFactors = FALSE)
    ok_t <- df_ticks$z > min(zlim_use) & df_ticks$z_end > min(zlim_use) &
      df_ticks$z < max(zlim_use) & df_ticks$z_end < max(zlim_use)
    df_ticks <- df_ticks[ok_t, , drop = FALSE]
    lb <- .radial_arc_coords(ya_xpos + 0.02 * span, p$aty, asp_rat)
    df_labels <- data.frame(x = lb$x, z = lb$z, label = p$aty_labels, stringsAsFactors = FALSE)
    df_labels <- df_labels[df_labels$z > min(zlim_use) & df_labels$z < max(zlim_use), , drop = FALSE]
    ci_slopes <- seq(p$ci_values[1L], p$ci_values[3L], length.out = max(2L, ceiling(p$arc_res / 4L)))
    ci_c <- .radial_arc_coords(ci_xpos, ci_slopes, asp_rat)
    df_ci_arc <- data.frame(x = ci_c$x, z = ci_c$z)
    df_ci_arc <- df_ci_arc[df_ci_arc$z > min(zlim_use) & df_ci_arc$z < max(zlim_use), , drop = FALSE]
    ci_tick_len <- 0.007 * span
    ctl <- .radial_arc_coords(ci_xpos - ci_tick_len, p$ci_values, asp_rat)
    ctu <- .radial_arc_coords(ci_xpos + ci_tick_len, p$ci_values, asp_rat)
    df_ci_ticks <- data.frame(x = ctl$x, z = ctl$z, x_end = ctu$x, z_end = ctu$z)
    ok_ct <- df_ci_ticks$z > min(zlim_use) & df_ci_ticks$z_end > min(zlim_use) &
      df_ci_ticks$z < max(zlim_use) & df_ci_ticks$z_end < max(zlim_use)
    df_ci_ticks <- df_ci_ticks[ok_ct, , drop = FALSE]
    list(arc = df_arc, ticks = df_ticks, labels = df_labels,
         ci_arc = df_ci_arc, ci_ticks = df_ci_ticks)
  }
  if (gg) {
    .data <- NULL
    asp_rat <- diff(range(zlim_use)) / max(span, 1e-12)
    arcs <- build_arcs(asp_rat)
    use_theme <- if (!is.null(user_theme)) user_theme else theme_robma(legend_position = "none")
    chart <- ggplot2::ggplot() + use_theme +
      ggplot2::labs(x = xlab_use, y = zlab_use, title = main) +
      ggplot2::scale_x_continuous(breaks = x_ax$ticks, labels = x_ax$labels) +
      ggplot2::scale_y_continuous(breaks = atz_use) +
      ggplot2::coord_cartesian(xlim = range(xlim_use), ylim = range(zlim_use), expand = FALSE, clip = "off") +
      ggplot2::theme(aspect.ratio = 1, plot.margin = ggplot2::margin(5.5, 58, 5.5, 5.5, "pt"))
    extra_th <- list()
    if (!is.null(cex_axis)) extra_th$axis.text <- ggplot2::element_text(size = ggplot2::rel(0.9 * cex_axis))
    if (!is.null(cex_lab)) extra_th$axis.title <- ggplot2::element_text(size = ggplot2::rel(cex_lab))
    if (!is.null(cex_main)) extra_th$plot.title <- ggplot2::element_text(size = ggplot2::rel(cex_main))
    if (length(extra_th)) chart <- chart + do.call(ggplot2::theme, extra_th)
    if (!is.na(shade)) {
      chart <- chart + ggplot2::geom_polygon(data = band, ggplot2::aes(x = .data$x, y = .data$z), fill = shade)
    }
    chart <- chart +
      ggplot2::geom_path(data = band_up, ggplot2::aes(x = .data$x, y = .data$z),
                         colour = ink, linetype = "dotted", linewidth = gg_line_width) +
      ggplot2::geom_path(data = band_lo, ggplot2::aes(x = .data$x, y = .data$z),
                         colour = ink, linetype = "dotted", linewidth = gg_line_width) +
      ggplot2::geom_path(data = refline, ggplot2::aes(x = .data$x, y = .data$z),
                         colour = ink, linetype = line_type, linewidth = gg_line_width)
    if (nrow(arcs$arc)) {
      chart <- chart + ggplot2::geom_path(data = arcs$arc, ggplot2::aes(x = .data$x, y = .data$z),
                                          colour = ink, linewidth = gg_line_width)
    }
    if (nrow(arcs$ticks)) {
      chart <- chart + ggplot2::geom_segment(
        data = arcs$ticks,
        ggplot2::aes(x = .data$x, y = .data$z, xend = .data$x_end, yend = .data$z_end),
        colour = ink, linewidth = gg_line_width
      )
    }
    if (nrow(arcs$labels)) {
      chart <- chart + ggplot2::geom_text(
        data = arcs$labels,
        ggplot2::aes(x = .data$x, y = .data$z, label = .data$label),
        hjust = 0, size = 3
      )
    }
    if (nrow(arcs$ci_arc)) {
      chart <- chart + ggplot2::geom_path(data = arcs$ci_arc, ggplot2::aes(x = .data$x, y = .data$z),
                                          colour = ink, linewidth = gg_line_width)
    }
    if (nrow(arcs$ci_ticks)) {
      chart <- chart + ggplot2::geom_segment(
        data = arcs$ci_ticks,
        ggplot2::aes(x = .data$x, y = .data$z, xend = .data$x_end, yend = .data$z_end),
        colour = ink, linewidth = gg_line_width
      )
    }
    pts <- p$points
    if (nrow(pts)) {
      chart <- chart + ggplot2::geom_point(
        data = pts, ggplot2::aes(x = .data$x, y = .data$z),
        shape = pch, colour = col_pt, fill = bg, size = size, alpha = pt_alpha
      )
    }
    attr(chart, "sec_axis") <- FALSE
    return(chart)
  }
  par_mar <- graphics::par("mar")
  par_pty <- graphics::par("pty")
  par_xpd <- graphics::par("xpd")
  csi <- graphics::par("csi")
  fig_w <- graphics::par("fin")[1L]
  par_mar_adj <- par_mar + c(0, 4, 0, 6)
  par_mar_adj[par_mar_adj < 1] <- 1
  max_lr <- max(2, (fig_w / max(csi, 0.05)) - 3)
  if (par_mar_adj[2L] + par_mar_adj[4L] > max_lr) {
    sc_lr <- max_lr / (par_mar_adj[2L] + par_mar_adj[4L])
    par_mar_adj[c(2L, 4L)] <- pmax(1, par_mar_adj[c(2L, 4L)] * sc_lr)
  }
  graphics::par(mar = par_mar_adj, pty = "s")
  on.exit(graphics::par(mar = par_mar, pty = par_pty, xpd = par_xpd), add = TRUE)
  use_cex_axis <- .chart_or(cex_axis, graphics::par("cex.axis"))
  use_cex_lab  <- .chart_or(cex_lab,  graphics::par("cex.lab"))
  use_cex_main <- .chart_or(cex_main, graphics::par("cex.main"))
  axis_extra <- base_extra[intersect(names(base_extra), c("col.axis", "font.axis", "family", "mgp", "tcl", "tck", "fg", "lwd.ticks"))]
  plot_args <- list(
    x = NA_real_, y = NA_real_, xlim = xlim_use, ylim = zlim_use, type = "n",
    xlab = xlab_use, ylab = "", main = main, las = las, bty = "n",
    xaxt = .chart_or(base_extra[["xaxt"]], "n"), yaxt = .chart_or(base_extra[["yaxt"]], "n"),
    xaxs = .chart_or(base_extra[["xaxs"]], "i"), yaxs = .chart_or(base_extra[["yaxs"]], "i"),
    cex.lab = use_cex_lab, cex.main = use_cex_main
  )
  extra_plot_keys <- setdiff(names(base_extra), c("xaxt", "yaxt", "xaxs", "yaxs", "lwd.ticks"))
  if (length(extra_plot_keys)) plot_args[extra_plot_keys] <- base_extra[extra_plot_keys]
  do.call(graphics::plot, plot_args, quote = TRUE)
  if (!is.na(shade)) {
    graphics::polygon(band$x, band$z, col = shade, border = NA)
  }
  graphics::segments(refline$x[1L], refline$z[1L], refline$x[2L], refline$z[2L],
                     lty = line_type, col = ink, lwd = line_width)
  graphics::segments(band_up$x[1L], band_up$z[1L], band_up$x[2L], band_up$z[2L],
                     lty = "dotted", col = ink, lwd = line_width)
  graphics::segments(band_lo$x[1L], band_lo$z[1L], band_lo$x[2L], band_lo$z[2L],
                     lty = "dotted", col = ink, lwd = line_width)
  if (!isFALSE(base_extra[["axes"]])) {
    if (is.null(base_extra[["xaxt"]])) {
      do.call(graphics::axis, c(list(side = 1L, at = x_ax$ticks, labels = x_ax$labels,
                                     las = las, cex.axis = use_cex_axis), axis_extra), quote = TRUE)
    }
    if (is.null(base_extra[["yaxt"]])) {
      do.call(graphics::axis, c(list(side = 2L, at = atz_use, labels = atz_use,
                                     las = las, cex.axis = use_cex_axis), axis_extra), quote = TRUE)
    }
    if (!identical(bty, "n")) graphics::box(bty = bty)
  }
  if (zlab_auto) {
    z_at <- if (0 >= min(zlim_use) && 0 <= max(zlim_use)) 0 else mean(range(zlim_use))
    graphics::mtext(zlab_use, side = 2L, line = max(1, par_mar_adj[2L] - 1),
                    at = z_at, adj = 0, las = 1, cex = use_cex_lab)
  } else if (!is.null(zlab_use) && (!is.character(zlab_use) || nzchar(zlab_use))) {
    graphics::mtext(zlab_use, side = 2L, line = max(2, par_mar_adj[2L] - 4),
                    at = mean(range(zlim_use)), cex = use_cex_lab)
  }
  pts <- p$points
  if (nrow(pts)) {
    col_draw <- if (any(pt_alpha < 1)) mapply(grDevices::adjustcolor, col_pt, alpha.f = pt_alpha, USE.NAMES = FALSE) else col_pt
    bg_draw <- if (any(pt_alpha < 1)) mapply(grDevices::adjustcolor, bg, alpha.f = pt_alpha, USE.NAMES = FALSE) else bg
    graphics::points(pts$x, pts$z, pch = pch, col = col_draw, bg = bg_draw, cex = size)
  }
  graphics::par(xpd = TRUE)
  usr <- graphics::par("usr")
  asp_rat <- diff(usr[3:4]) / max(diff(usr[1:2]), 1e-12)
  arcs <- build_arcs(asp_rat)
  if (nrow(arcs$arc)) graphics::lines(arcs$arc$x, arcs$arc$z, col = ink, lwd = line_width)
  if (nrow(arcs$ticks)) {
    graphics::segments(arcs$ticks$x, arcs$ticks$z, arcs$ticks$x_end, arcs$ticks$z_end,
                       col = ink, lwd = line_width)
  }
  if (nrow(arcs$labels)) {
    graphics::text(arcs$labels$x, arcs$labels$z, labels = arcs$labels$label,
                   pos = 4, cex = 0.85 * use_cex_axis, offset = 0.25)
  }
  if (nrow(arcs$ci_arc)) graphics::lines(arcs$ci_arc$x, arcs$ci_arc$z, col = ink, lwd = line_width)
  if (nrow(arcs$ci_ticks)) {
    graphics::segments(arcs$ci_ticks$x, arcs$ci_ticks$z, arcs$ci_ticks$x_end, arcs$ci_ticks$z_end,
                       col = ink, lwd = line_width)
  }
  invisible(NULL)
}

.chart_draw <- function(kind, p, plot_type, main, xlab, ylab, col, legend, xlim, ylim, dots) {
  gg <- plot_type == "ggplot"
  if (kind %in% c("zplot","zplot_hist","zplot_lines")) {
    return(.draw_zchart(kind, p, gg, main, xlab, ylab, col, xlim, ylim, dots))
  }
  if (kind == "forest") {
    .plot_require(!any(names(dots) %in% c("transf","atransf","targs")),
                  "Apply forest transformations during preparation.")
    .plot_require(is.null(legend), "A forest display has no legend.")
    fields <- Filter(Negate(is.null), list(plot_type = plot_type, main = main, xlab = xlab, ylab = ylab, col = col, xlim = xlim, ylim = ylim))
    return(.draw_forest(p, c(fields, dots)))
  }
  allowed_styles <- if (gg) setdiff(.chart_styles, .robma_base_plot_params) else .chart_styles
  .plot_require(!length(dots) || (!is.null(names(dots)) && !anyDuplicated(names(dots)) &&
    all(names(dots) %in% allowed_styles)), "Unknown graphical option.")
  check_alias <- function(keys, formal_present = FALSE) {
    present <- intersect(keys, names(dots))
    if (formal_present) present <- c(keys[1L], present)
    if (length(present) > 1L) {
      .plot_error(paste0("Conflicting graphical options supplied: ", paste(present, collapse = ", "), "."))
    }
  }
  check_alias(c("col", "color", "colour"), !is.null(col))
  check_alias(c("lwd", "linewidth"))
  check_alias(c("lty", "linetype"))
  check_alias(c("pch", "shape"))
  check_alias(c("bg", "fill"))
  check_alias(c("cex", "size"))
  if (is.null(col)) col <- .chart_or(dots[["colour"]], dots[["color"]])
  if (is.null(dots[["lwd"]]) && !is.null(dots[["linewidth"]])) dots[["lwd"]] <- dots[["linewidth"]]
  if (is.null(dots[["lty"]]) && !is.null(dots[["linetype"]])) dots[["lty"]] <- dots[["linetype"]]
  if (is.null(dots[["pch"]]) && !is.null(dots[["shape"]])) dots[["pch"]] <- dots[["shape"]]
  if (is.null(dots[["bg"]]) && !is.null(dots[["fill"]])) dots[["bg"]] <- dots[["fill"]]
  base_extra <- if (!gg && length(dots)) dots[intersect(names(dots), .robma_base_plot_params)] else list()
  radial <- kind == "radial"
  if (radial) {
    return(.draw_radial(p, gg, main, xlab, ylab, col, xlim, ylim, dots, base_extra))
  }
  funnel <- kind %in% c("funnel", "bfunnel")
  regression <- kind == "regplot"
  user_xlim <- !is.null(xlim) || isTRUE(p$xlim_explicit)
  user_ylim <- !is.null(ylim) || isTRUE(if (radial) p$zlim_explicit else p$ylim_explicit)
  xlim <- .chart_or(xlim, p$xlim)
  ylim <- .chart_or(ylim, if (radial) p$zlim else p$ylim)
  if (funnel) ylim <- rev(range(ylim))
  xlab <- .chart_or(xlab, p$xlab)
  ylab <- .chart_or(ylab, if (radial) p$zlab else p$ylab)
  group_colour <- is.null(col)
  group_fill <- is.null(dots[["bg"]])
  col <- .chart_or(col, "black")
  back <- if (funnel) .chart_or(dots[["back"]], "grey80") else dots[["back"]]
  shade <- if (radial) {
    .chart_or(dots[["back"]], "grey90")
  } else if (funnel) {
    .chart_or(dots[["shade"]], "white")
  } else {
    .chart_or(dots[["shade"]], "grey90")
  }
  ink <- .chart_or(dots[["col.refline"]], .chart_or(dots[["colref"]], "black"))
  line_width <- .chart_or(dots[["lwd"]], if (regression) 2 else 1)
  gg_line_width <- if (!is.null(dots[["linewidth"]])) dots[["linewidth"]] else 0.5 * line_width
  line_type <- .chart_or(dots[["lty"]], if (funnel) 3 else 2)
  pt_alpha <- .chart_or(dots[["alpha"]], 1)
  .plot_require(is.numeric(pt_alpha) && length(pt_alpha) >= 1L &&
                all(is.finite(pt_alpha) & pt_alpha >= 0 & pt_alpha <= 1),
                "Invalid alpha transparency.")
  pch <- .chart_or(dots[["pch"]], 21)
  bg <- .chart_or(dots[["bg"]], "grey70")
  size <- if (gg) .chart_or(dots[["size"]], 2) else .chart_or(dots[["cex"]], 1)
  las <- .chart_or(dots[["las"]], 1)
  bty <- .chart_or(dots[["bty"]], "n")
  cex_axis <- dots[["cex.axis"]]
  cex_lab <- dots[["cex.lab"]]
  cex_main <- dots[["cex.main"]]
  user_theme <- dots[["theme"]]
  if (kind == "qqnorm") {
    order_style <- function(x) {
      .plot_require(length(x) %in% c(1L, p$n_rows), "Use one style or one per original observation.")
      if (length(x) > 1L) x[p$rows] else x
    }
    col <- order_style(col)
    pch <- order_style(pch)
    bg <- order_style(bg)
    size <- order_style(size)
    pt_alpha <- order_style(pt_alpha)
  }
  points <- p$points
  ref <- p$refline
  polygon <- if (funnel) p$funnel
  if (kind == "qqnorm" && !is.null(p$envelope)) {
    e <- p$envelope
    polygon <- data.frame(x = c(e$x, rev(e$x)), y = c(e$lower, rev(e$upper)))
  }
  if (regression) {
    legend <- .chart_or(legend, p$legend)
    size <- points$size * size
    palette <- .chart_or(dots[["lcol"]], if (length(p$groups) == 1L) "black" else if (length(p$groups) <= length(.okabe_ito)) {
      .okabe_ito[seq_along(p$groups)]
    } else grDevices::hcl.colors(length(p$groups), "Dark 3"))
    .plot_require(length(palette) %in% c(1L, length(p$groups)), "Use one line colour or one per group.")
    palette <- rep_len(palette, length(p$groups))
    if (group_colour) col <- if (length(p$groups) == 1L) "black" else palette[points$group_id]
    if (group_fill) bg <- if (length(p$groups) == 1L) "grey70" else grDevices::adjustcolor(col, alpha.f = .4)
    if (!is.null(p$levels)) {
      jitter <- .chart_or(dots[["jitter"]], .2)
      width <- .chart_or(dots[["box.width"]], .5)
      .chart_number(jitter, "jitter", 0, .5)
      .chart_number(width, "box.width", 0, 1)
      groups <- length(p$groups)
      dodge <- function(id) (id - (groups + 1) / 2) * .8 / groups
      # Keep every draw replay deterministic. Equal-level points are
      # spread symmetrically in retained study order within each group.
      offset <- stats::ave(seq_len(nrow(points)), points$x, points$group_id, FUN = function(rows) {
        if (length(rows) > 1L) seq(-jitter, jitter, length.out = length(rows)) else 0
      })
      points$x <- points$x + dodge(points$group_id) + offset / groups
      for (part in c("pred","ci","pi","si")) {
        if (!is.null(p[[part]])) p[[part]]$x <- p[[part]]$x + dodge(p[[part]]$group_id)
      }
    }
  }
  x_custom <- regression && !is.null(p$levels)
  y_custom <- regression && !is.null(p$axis)
  x_rev <- is.numeric(xlim) && length(xlim) == 2L && xlim[1L] > xlim[2L]
  y_rev <- funnel || (is.numeric(ylim) && length(ylim) == 2L && ylim[1L] > ylim[2L])
  x_rng <- range(xlim)
  y_rng <- range(ylim)
  if (!x_custom) {
    x_ax <- BayesTools::bt_pretty_axes(x_rng, support = c(-Inf, Inf), enclose = !user_xlim)
    if (!user_xlim) {
      xlim <- if (x_rev) rev(x_ax$limits) else x_ax$limits
    }
  } else {
    x_ax <- NULL
  }
  if (!y_custom) {
    y_ax <- BayesTools::bt_pretty_axes(y_rng, support = if (funnel) c(0, Inf) else c(-Inf, Inf),
                                       include_zero = funnel && !user_ylim, enclose = !user_ylim)
    if (!user_ylim) {
      ylim <- if (y_rev) rev(y_ax$limits) else y_ax$limits
    }
  } else {
    y_ax <- NULL
  }
  bg_poly <- p$background
  edge1 <- p$funnel_edge1
  edge2 <- p$funnel_edge2
  if (funnel) {
    x_fin <- range(xlim)
    y_fin <- range(ylim)
    bg_poly <- data.frame(x = x_fin[c(1L, 2L, 2L, 1L)], y = y_fin[c(1L, 1L, 2L, 2L)])
    polygon <- .clip_poly_box(polygon, x_fin, y_fin)
    edge1 <- .clip_path_box(edge1, x_fin, y_fin)
    edge2 <- .clip_path_box(edge2, x_fin, y_fin)
    ref <- .clip_path_box(ref, x_fin, y_fin)
    if (!is.null(points) && nrow(points)) {
      x_tol <- 1e-9 * max(1, diff(x_fin))
      y_tol <- 1e-9 * max(1, diff(y_fin))
      keep_pt <- is.finite(points$x) & is.finite(points$y) &
        points$x >= x_fin[1L] - x_tol & points$x <= x_fin[2L] + x_tol &
        points$y >= y_fin[1L] - y_tol & points$y <= y_fin[2L] + y_tol
      n_pts <- nrow(points)
      .plot_require(length(pt_alpha) %in% c(1L, n_pts), "Use one alpha value or one per observation.")
      points <- points[keep_pt, , drop = FALSE]
      if (length(col) == n_pts) col <- col[keep_pt]
      if (length(pch) == n_pts) pch <- pch[keep_pt]
      if (length(bg) == n_pts) bg <- bg[keep_pt]
      if (length(size) == n_pts) size <- size[keep_pt]
      if (length(pt_alpha) == n_pts) pt_alpha <- pt_alpha[keep_pt]
    }
  } else if (!is.null(points) && nrow(points)) {
    .plot_require(length(pt_alpha) %in% c(1L, nrow(points)), "Use one alpha value or one per observation.")
  }
  if (gg) {
    .data <- NULL
    use_theme <- if (!is.null(user_theme)) user_theme else theme_robma(legend_position = "none")
    x_std <- user_xlim && !x_custom
    y_std <- user_ylim && !y_custom
    chart <- ggplot2::ggplot() + use_theme +
      ggplot2::labs(x = xlab, y = ylab, title = main) +
      ggplot2::coord_cartesian(xlim = range(xlim), ylim = range(ylim), expand = TRUE) +
      ggplot2::guides(
        x = ggplot2::guide_axis(cap = if (x_std) "none" else "both"),
        y = ggplot2::guide_axis(cap = if (y_std) "none" else "both")
      )
    extra_th <- list()
    if (!is.null(cex_axis)) extra_th$axis.text <- ggplot2::element_text(size = ggplot2::rel(0.9 * cex_axis))
    if (!is.null(cex_lab)) extra_th$axis.title <- ggplot2::element_text(size = ggplot2::rel(cex_lab))
    if (!is.null(cex_main)) extra_th$plot.title <- ggplot2::element_text(size = ggplot2::rel(cex_main))
    if (length(extra_th)) chart <- chart + do.call(ggplot2::theme, extra_th)
    if (!is.null(x_ax)) {
      xb <- if (x_std) ggplot2::waiver() else x_ax$ticks
      xl <- if (x_std) ggplot2::waiver() else x_ax$labels
      chart <- chart + if (x_rev) {
        ggplot2::scale_x_reverse(breaks = xb, labels = xl,
                                 expand = ggplot2::expansion(mult = 0.04))
      } else {
        ggplot2::scale_x_continuous(breaks = xb, labels = xl,
                                    expand = ggplot2::expansion(mult = 0.04))
      }
    }
    if (y_rev && !is.null(y_ax)) {
      yb <- if (y_std) ggplot2::waiver() else y_ax$ticks
      yl <- if (y_std) ggplot2::waiver() else y_ax$labels
      chart <- chart + ggplot2::scale_y_reverse(breaks = yb, labels = yl,
                                                expand = ggplot2::expansion(mult = 0.04))
    } else if (!is.null(y_ax)) {
      yb <- if (y_std) ggplot2::waiver() else y_ax$ticks
      yl <- if (y_std) ggplot2::waiver() else y_ax$labels
      chart <- chart + ggplot2::scale_y_continuous(breaks = yb, labels = yl,
                                                   expand = ggplot2::expansion(mult = 0.04))
    }
    attr(chart, "sec_axis") <- FALSE
  } else {
    use_cex_axis <- .chart_or(cex_axis, graphics::par("cex.axis"))
    use_cex_lab  <- .chart_or(cex_lab,  graphics::par("cex.lab"))
    use_cex_main <- .chart_or(cex_main, graphics::par("cex.main"))
    axis_extra <- base_extra[intersect(names(base_extra), c("col.axis", "font.axis", "family", "mgp", "tcl", "tck", "fg", "lwd.ticks"))]
    # Explicit limits preserve reversed axes. Supplying only the two end
    # points as data makes plot.default sort them back into increasing order.
    plot_args <- list(
      x = NA_real_, y = NA_real_, xlim = xlim, ylim = ylim, type = "n",
      xlab = xlab, ylab = ylab, main = main, las = las, bty = "n",
      xaxt = .chart_or(base_extra[["xaxt"]], "n"), yaxt = .chart_or(base_extra[["yaxt"]], "n"),
      xaxs = .chart_or(base_extra[["xaxs"]], "r"), yaxs = .chart_or(base_extra[["yaxs"]], "r"),
      cex.lab = use_cex_lab, cex.main = use_cex_main
    )
    extra_plot_keys <- setdiff(names(base_extra), c("xaxt", "yaxt", "xaxs", "yaxs", "lwd.ticks"))
    if (length(extra_plot_keys)) plot_args[extra_plot_keys] <- base_extra[extra_plot_keys]
    do.call(graphics::plot, plot_args, quote = TRUE)
    if (!isFALSE(base_extra[["axes"]])) {
      if (!x_custom && !is.null(x_ax) && is.null(base_extra[["xaxt"]])) {
        .draw_robma_base_axis(1L, x_ax$ticks, x_ax$labels, xlim, user_xlim, las, use_cex_axis, axis_extra)
      }
      if (!y_custom && !is.null(y_ax) && is.null(base_extra[["yaxt"]])) {
        .draw_robma_base_axis(2L, y_ax$ticks, y_ax$labels, ylim, user_ylim, las, use_cex_axis, axis_extra)
      }
      if (!identical(bty, "n")) graphics::box(bty = bty)
    }
  }
  if (funnel && !is.null(back) && !is.na(back)) {
    if (gg) {
      chart <- chart + ggplot2::geom_polygon(data = bg_poly, ggplot2::aes(x = .data$x, y = .data$y),
                                              fill = back)
    } else graphics::polygon(bg_poly$x, bg_poly$y, col = back, border = NA)
  }
  if (!is.null(polygon) && nrow(polygon) >= 3L) {
    if (gg) {
      chart <- chart + ggplot2::geom_polygon(data = polygon, ggplot2::aes(x = .data$x, y = .data$y), fill = shade)
    } else graphics::polygon(polygon$x, polygon$y, col = shade, border = NA)
  }
  paths <- function(data, colour, type, width) {
    if (is.null(data) || !nrow(data)) return(invisible(NULL))
    if (gg) {
      chart <<- chart + ggplot2::geom_path(data = data, ggplot2::aes(x = .data$x, y = .data$y),
                                          colour = colour, linetype = type, linewidth = width)
    } else graphics::lines(data$x, data$y, lty = type, col = colour, lwd = width)
  }
  draw_width <- if (gg) gg_line_width else line_width
  if (funnel) {
    paths(edge1, .chart_or(dots[["col.line"]], ink), line_type, draw_width)
    paths(edge2, .chart_or(dots[["col.line"]], ink), line_type, draw_width)
  }
  if (kind == "qqnorm" && !is.null(p$envelope)) {
    edge <- .chart_or(dots[["col.envelope"]], "grey50")
    paths(data.frame(x = e$x, y = e$lower), edge, 3, draw_width)
    paths(data.frame(x = e$x, y = e$upper), edge, 3, draw_width)
  }
  if (!is.null(ref)) paths(ref, ink, line_type, draw_width)
  if (regression) {
    if (!is.null(p$levels)) {
      if (gg) {
        chart <- chart + if (x_rev) {
          ggplot2::scale_x_reverse(breaks = seq_along(p$levels), labels = p$levels)
        } else {
          ggplot2::scale_x_continuous(breaks = seq_along(p$levels), labels = p$levels)
        }
      } else if (!isFALSE(base_extra[["axes"]]) && is.null(base_extra[["xaxt"]])) {
        do.call(graphics::axis, c(list(side = 1L, at = seq_along(p$levels), labels = p$levels,
                                       cex.axis = use_cex_axis), axis_extra), quote = TRUE)
      }
    }
    if (!is.null(p$axis)) {
      if (gg) {
        chart <- chart + if (y_rev) {
          ggplot2::scale_y_reverse(breaks = p$axis$y, labels = p$axis$label)
        } else {
          ggplot2::scale_y_continuous(breaks = p$axis$y, labels = p$axis$label)
        }
      } else if (!isFALSE(base_extra[["axes"]]) && is.null(base_extra[["yaxt"]])) {
        do.call(graphics::axis, c(list(side = 2L, at = p$axis$y, labels = p$axis$label,
                                       las = las, cex.axis = use_cex_axis), axis_extra), quote = TRUE)
      }
    }
    for (j in seq_along(p$groups)) {
      for (band in c("si", "pi", "ci")) {
        b <- p[[band]]
        if (is.null(b)) next
        z <- b[b$group_id == j, ]
        alpha <- .chart_or(dots[[paste0("alpha.", band)]], switch(band, si = .12, pi = .16, ci = .20))
        .chart_number(alpha, "interval transparency", 0, 1)
        colour <- .chart_or(dots[[paste0("col.", band)]], if (length(p$groups) == 1L) "grey50" else palette[j])
        fill <- .chart_or(dots[["shade"]], TRUE)
        .plot_flag(fill, "shade")
        if (!is.null(p$levels)) {
          half <- width / (2 * groups)
          if (gg) {
            chart <- chart + ggplot2::geom_rect(data = z, ggplot2::aes(
              xmin = .data$x - half, xmax = .data$x + half, ymin = .data$lower, ymax = .data$upper),
              fill = if (fill) colour else NA, colour = colour, alpha = alpha)
          } else graphics::rect(z$x - half, z$lower, z$x + half, z$upper,
            col = if (fill) grDevices::adjustcolor(colour, alpha.f = alpha) else NA, border = colour)
        } else if (!fill) {
          paths(z, colour, 2, draw_width)
        } else if (gg) {
          chart <- chart + ggplot2::geom_polygon(data = z, ggplot2::aes(x = .data$x, y = .data$y),
                                               fill = colour, alpha = alpha)
        } else graphics::polygon(z$x, z$y, col = grDevices::adjustcolor(colour, alpha.f = alpha), border = NA)
      }
    }
    if (!is.null(p$pred)) {
      if (gg) {
        map <- ggplot2::aes(x = .data$x, y = .data$y, colour = .data$group)
        geom <- if (is.null(p$levels)) ggplot2::geom_line(data = p$pred, map, linewidth = gg_line_width) else
          ggplot2::geom_point(data = p$pred, map, shape = 18, size = 2.5)
        chart <- chart + geom +
          ggplot2::scale_colour_manual(values = stats::setNames(palette, p$groups), name = p$by_name) +
          ggplot2::theme(legend.position = if (legend && length(p$groups) > 1L) "bottom" else "none")
      } else {
        for (j in seq_along(p$groups)) {
          z <- p$pred[p$pred$group_id == j, ]
          graphics::lines(z$x, z$y, type = if (is.null(p$levels)) "l" else "p", col = palette[j],
                          lwd = line_width, pch = 18)
        }
        if (legend && length(p$groups) > 1L) {
          graphics::legend("topright", legend = p$groups, col = palette, lty = 1, bty = "n",
                           cex = 0.85 * use_cex_axis)
        }
      }
    }
  }
  if (gg) {
    return(chart + ggplot2::geom_point(data = points, ggplot2::aes(x = .data$x, y = .data$y),
      size = size, shape = pch, colour = col, fill = bg, alpha = pt_alpha))
  }
  apply_alpha <- function(cols, a) {
    if (all(a >= 1)) return(cols)
    if (length(a) == 1L) return(grDevices::adjustcolor(cols, alpha.f = a))
    n_out <- max(length(cols), length(a))
    cols_v <- rep_len(cols, n_out)
    a_v <- rep_len(a, n_out)
    out <- cols_v
    ok <- !is.na(cols_v)
    if (any(ok)) {
      out[ok] <- mapply(function(c1, a1) grDevices::adjustcolor(c1, alpha.f = a1),
                        cols_v[ok], a_v[ok], USE.NAMES = FALSE)
    }
    out
  }
  pt_col <- apply_alpha(col, pt_alpha)
  pt_bg  <- if (!all(is.na(bg))) apply_alpha(bg, pt_alpha) else bg
  graphics::points(points$x, points$y, pch = pch, cex = size, col = pt_col, bg = pt_bg)
  if (kind == "qqnorm") return(invisible(p[c("x","y")]))
  invisible(NULL)
}
