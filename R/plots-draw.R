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
  .plot_require(!length(dots) || (!is.null(names(dots)) && !anyDuplicated(names(dots)) &&
    all(names(dots) %in% .chart_styles)), "Unknown graphical option.")
  radial <- kind == "radial"
  funnel <- kind %in% c("funnel", "bfunnel")
  regression <- kind == "regplot"
  xlim <- .chart_or(xlim, p$xlim)
  ylim <- .chart_or(ylim, if (radial) p$zlim else p$ylim)
  if (funnel) ylim <- rev(range(ylim))
  xlab <- .chart_or(xlab, p$xlab)
  ylab <- .chart_or(ylab, if (radial) p$zlab else p$ylab)
  group_colour <- is.null(col)
  group_fill <- is.null(dots$bg)
  col <- .chart_or(col, "black")
  back <- if (funnel) .chart_or(dots$back, "grey80") else dots$back
  shade <- if (radial) {
    .chart_or(dots$back, "grey90")
  } else if (funnel) {
    .chart_or(dots$shade, "white")
  } else {
    .chart_or(dots$shade, "grey90")
  }
  ink <- .chart_or(dots$col.refline, .chart_or(dots$colref, "black"))
  line_width <- .chart_or(dots$lwd, if (regression) 2 else 1)
  line_type <- .chart_or(dots$lty, if (funnel) 3 else 2)
  pch <- .chart_or(dots$pch, 21)
  bg <- .chart_or(dots$bg, "grey70")
  size <- if (gg) .chart_or(dots$size, 2) else .chart_or(dots$cex, 1)
  las <- .chart_or(dots$las, 1)
  bty <- .chart_or(dots$bty, if (kind == "qqnorm") "l" else if (regression) "o" else "n")
  if (kind == "qqnorm") {
    order_style <- function(x) {
      .plot_require(length(x) %in% c(1L, p$n_rows), "Use one style or one per original observation.")
      if (length(x) > 1L) x[p$rows] else x
    }
    col <- order_style(col)
    pch <- order_style(pch)
    bg <- order_style(bg)
    size <- order_style(size)
  }
  points <- p$points
  ref <- p$refline
  polygon <- if (funnel) p$funnel
  if (kind == "qqnorm" && !is.null(p$envelope)) {
    e <- p$envelope
    polygon <- data.frame(x = c(e$x, rev(e$x)), y = c(e$lower, rev(e$upper)))
  }
  if (radial) {
    points$y <- points$z
    ref$y <- ref$z
    polygon <- data.frame(x = p$band$x, y = p$band$z)
    xlim <- range(xlim, max(p$arc_ticks$x_end) + .1 * diff(range(xlim)))
  }
  if (regression) {
    legend <- .chart_or(legend, p$legend)
    size <- points$size * size
    palette <- .chart_or(dots$lcol, if (length(p$groups) == 1L) "black" else if (length(p$groups) <= length(.okabe_ito)) {
      .okabe_ito[seq_along(p$groups)]
    } else grDevices::hcl.colors(length(p$groups), "Dark 3"))
    .plot_require(length(palette) %in% c(1L, length(p$groups)), "Use one line colour or one per group.")
    palette <- rep_len(palette, length(p$groups))
    if (group_colour) col <- if (length(p$groups) == 1L) "black" else palette[points$group_id]
    if (group_fill) bg <- if (length(p$groups) == 1L) "grey70" else grDevices::adjustcolor(col, alpha.f = .4)
    if (!is.null(p$levels)) {
      jitter <- .chart_or(dots$jitter, .2)
      width <- .chart_or(dots$box.width, .5)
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
  if (gg) {
    .data <- NULL
    chart <- ggplot2::ggplot() + ggplot2::theme_minimal() +
      ggplot2::labs(x = xlab, y = ylab, title = main) +
      ggplot2::coord_cartesian(xlim = xlim, ylim = if (funnel) range(ylim) else ylim)
    if (funnel) chart <- chart + ggplot2::scale_y_reverse()
  } else {
    # Explicit limits preserve reversed axes. Supplying only the two end
    # points as data makes plot.default sort them back into increasing order.
    graphics::plot(NA_real_, NA_real_, xlim = xlim, ylim = ylim, type = "n",
                   xlab = xlab, ylab = ylab, main = main, las = las, bty = bty,
                   xaxt = if (regression && !is.null(p$levels)) "n" else "s",
                   yaxt = if (radial || (regression && !is.null(p$axis))) "n" else "s")
    if (radial) graphics::axis(2, at = p$atz, las = las)
  }
  if (funnel && !is.null(back) && !is.na(back)) {
    if (gg) {
      chart <- chart + ggplot2::geom_polygon(data = p$background, ggplot2::aes(x = .data$x, y = .data$y),
                                              fill = back)
    } else graphics::polygon(p$background$x, p$background$y, col = back, border = NA)
  }
  if (!is.null(polygon)) {
    if (gg) {
      chart <- chart + ggplot2::geom_polygon(data = polygon, ggplot2::aes(x = .data$x, y = .data$y), fill = shade)
    } else graphics::polygon(polygon$x, polygon$y, col = shade, border = NA)
  }
  paths <- function(data, colour, type, width) {
    if (gg) {
      chart <<- chart + ggplot2::geom_path(data = data, ggplot2::aes(x = .data$x, y = .data$y),
                                          colour = colour, linetype = type, linewidth = .5 * width)
    } else graphics::lines(data$x, data$y, lty = type, col = colour, lwd = width)
  }
  if (funnel) {
    paths(p$funnel_edge1, .chart_or(dots$col.line, ink), line_type, line_width)
    paths(p$funnel_edge2, .chart_or(dots$col.line, ink), line_type, line_width)
  }
  if (kind == "qqnorm" && !is.null(p$envelope)) {
    edge <- .chart_or(dots$col.envelope, "grey50")
    paths(data.frame(x = e$x, y = e$lower), edge, 3, line_width)
    paths(data.frame(x = e$x, y = e$upper), edge, 3, line_width)
  }
  if (radial) {
    for (arc in list(p$arc, p$ci_arc)) paths(data.frame(x = arc$x, y = arc$z), ink, 1, line_width)
    for (ticks in list(p$arc_ticks, p$ci_ticks)) {
      if (gg) {
        chart <- chart + ggplot2::geom_segment(data = ticks, ggplot2::aes(
          x = .data$x, y = .data$z, xend = .data$x_end, yend = .data$z_end), colour = ink)
      } else graphics::segments(ticks$x, ticks$z, ticks$x_end, ticks$z_end, col = ink)
    }
    if (gg) {
      chart <- chart + ggplot2::geom_text(data = p$arc_ticks, ggplot2::aes(
        x = .data$x_end, y = .data$z_end, label = .data$label), hjust = -.1, size = 3)
    } else graphics::text(p$arc_ticks$x_end, p$arc_ticks$z_end, labels = p$aty_labels, pos = 4, cex = .7)
  }
  if (!is.null(ref)) paths(ref, ink, line_type, line_width)
  if (regression) {
    if (!is.null(p$levels)) {
      if (gg) {
        chart <- chart + ggplot2::scale_x_continuous(breaks = seq_along(p$levels), labels = p$levels)
      } else graphics::axis(1, at = seq_along(p$levels), labels = p$levels)
    }
    if (!is.null(p$axis)) {
      if (gg) {
        chart <- chart + ggplot2::scale_y_continuous(breaks = p$axis$y, labels = p$axis$label)
      } else graphics::axis(2, at = p$axis$y, labels = p$axis$label, las = las)
    }
    for (j in seq_along(p$groups)) {
      for (band in c("si", "pi", "ci")) {
        b <- p[[band]]
        if (is.null(b)) next
        z <- b[b$group_id == j, ]
        alpha <- .chart_or(dots[[paste0("alpha.", band)]], switch(band, si = .12, pi = .16, ci = .20))
        .chart_number(alpha, "interval transparency", 0, 1)
        colour <- .chart_or(dots[[paste0("col.", band)]], if (length(p$groups) == 1L) "grey50" else palette[j])
        fill <- .chart_or(dots$shade, TRUE)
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
          paths(z, colour, 2, line_width)
        } else if (gg) {
          chart <- chart + ggplot2::geom_polygon(data = z, ggplot2::aes(x = .data$x, y = .data$y),
                                               fill = colour, alpha = alpha)
        } else graphics::polygon(z$x, z$y, col = grDevices::adjustcolor(colour, alpha.f = alpha), border = NA)
      }
    }
    if (!is.null(p$pred)) {
      if (gg) {
        map <- ggplot2::aes(x = .data$x, y = .data$y, colour = .data$group)
        geom <- if (is.null(p$levels)) ggplot2::geom_line(data = p$pred, map, linewidth = line_width / 2) else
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
          graphics::legend("topright", legend = p$groups, col = palette, lty = 1, bty = "n")
        }
      }
    }
  }
  if (gg) {
    return(chart + ggplot2::geom_point(data = points, ggplot2::aes(x = .data$x, y = .data$y),
      size = size, shape = pch, colour = col, fill = bg))
  }
  graphics::points(points$x, points$y, pch = pch, cex = size, col = col, bg = bg)
  if (kind == "qqnorm") return(invisible(p[c("x","y")]))
  invisible(NULL)
}
