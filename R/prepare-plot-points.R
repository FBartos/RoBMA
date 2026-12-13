# Legacy as_data methods own their statistical options and validation.
# Only presentation arguments travel alongside their resolved data.
.prepared_point_styles <- function(kind) {
  c("pch", "col", "bg", "cex", "size", "main", "las",
    switch(kind,
      qqnorm = c("shade", "col.envelope", "col.refline"),
      radial = "back",
      regplot = c("lcol", "lwd", "shade", "col.ci", "col.pi", "col.si",
                  "alpha.ci", "alpha.pi", "alpha.si", "box.width", "dodge.width", "legend"),
      c("back", "shade", "lty", "col.line", "col.refline")
    ))
}

# Only known labels use plotmath. Never evaluate text supplied in a payload.
.radial_axis_labels <- function() {
  list(
    precision = expression(x[i] == 1 / sqrt(v[i] + tau^2)),
    precision_i = expression(x[i] == 1 / sqrt(v[i] + tau[i]^2)),
    centered = expression(z[i] == frac(y[i] - hat(mu), sqrt(v[i] + tau^2))),
    centered_i = expression(z[i] == frac(y[i] - hat(mu), sqrt(v[i] + tau[i]^2))),
    standard = expression(z[i] == frac(y[i], sqrt(v[i] + tau^2))),
    standard_i = expression(z[i] == frac(y[i], sqrt(v[i] + tau[i]^2)))
  )
}

.prepare_plot_points <- function(object, kind, args) {
  if (length(args) && (is.null(names(args)) || any(!nzchar(names(args))) || anyDuplicated(names(args)))) {
    .prepared_plot_error("Supply each plot option once by name.")
  }
  method <- switch(kind, qqnorm = qqnorm.brma, radial = radial.brma,
                   regplot = regplot.brma, funnel = funnel.brma, bfunnel = bfunnel.brma)
  values <- do.call(method, c(list(object), args, list(as_data = TRUE)))
  style <- args[intersect(names(args), .prepared_point_styles(kind))]
  axes <- character()
  if (kind == "radial") {
    labels <- .radial_axis_labels()
    for (field in c("xlab", "zlab")) {
      if (!is.expression(values[[field]])) next
      key <- names(labels)[vapply(labels, identical, logical(1), values[[field]])]
      if (length(key) != 1L) .prepared_plot_error("Use plain text for custom radial labels.")
      axes[field] <- key
      values[[field]] <- key
    }
  }
  if (kind == "regplot" && identical(values[["mod_type"]], "categorical")) {
    # Evaluate the deterministic jitter once. The existing renderers add
    # their own group offsets and receive zero jitter at replay.
    amount <- if (is.null(args[["jitter"]])) 0.2 else args[["jitter"]]
    values[["points"]][["x"]] <- values[["points"]][["x"]] + .regplot_jitter_values(
      nrow(values[["points"]]), amount / max(1, length(values[["groups"]])))
  }
  list(target = kind, values = values, style = style, axes = axes)
}

.validate_plot_points <- function(payload, kind) {
  x <- payload[["values"]]
  if (!identical(payload[["target"]], kind) || !is.list(x) || !is.list(payload[["style"]]) ||
      !is.data.frame(x[["points"]]) || !nrow(x[["points"]]) ||
      !all(c("x", if (kind == "radial") "z" else "y") %in% names(x[["points"]])) ||
      !is.numeric(x[["xlim"]]) || length(x[["xlim"]]) != 2L ||
      any(!names(payload[["style"]]) %in% .prepared_point_styles(kind))) {
    .prepared_plot_error("Invalid prepared plot points, axes or style.")
  }
  if (kind == "qqnorm") {
    rows <- x[["rows"]]
    env <- x[["envelope"]]
    if (!is.numeric(rows) || any(!is.finite(rows)) || any(rows != trunc(rows)) ||
        anyDuplicated(rows) || length(rows) != nrow(x$points) ||
        length(x$n_rows) != 1L || any(rows < 1 | rows > x$n_rows) ||
        !identical(unname(x$x), unname(x$points$x)) || !identical(unname(x$y), unname(x$points$y)) ||
        any(!is.finite(x$x)) || any(!is.finite(x$y)) || is.unsorted(x$x) || is.unsorted(x$y) ||
        (!is.null(env) && (!is.data.frame(env) || !all(c("x", "lower", "upper") %in% names(env)) ||
          !identical(unname(env$x), unname(x$x)) || any(!is.finite(env$lower)) ||
          any(!is.finite(env$upper)) || any(env$lower > env$upper)))) {
      .prepared_plot_error("Invalid Q-Q ordering, observation IDs or envelope.")
    }
  }
  if (kind == "radial") {
    axes <- payload[["axes"]]
    if (!is.character(axes) || any(!names(axes) %in% c("xlab", "zlab")) ||
        any(!axes %in% names(.radial_axis_labels())) || !is.data.frame(x[["arc"]])) {
      .prepared_plot_error("Invalid radial axis information.")
    }
  }
  if (kind %in% c("funnel", "bfunnel") &&
      (!is.data.frame(x[["funnel"]]) || !is.data.frame(x[["background"]]) ||
       (kind == "bfunnel" && !identical(x[["estimand"]], "posterior_predictive")))) {
    .prepared_plot_error("Invalid funnel plot information.")
  }
  if (kind == "regplot" && !x[["mod_type"]] %in% c("categorical", "continuous")) {
    .prepared_plot_error("Invalid regression plot moderator.")
  }
}

.draw_plot_points <- function(payload, kind, plot_type, overrides) {
  style <- .prepared_styles(payload[["style"]], overrides, .prepared_point_styles(kind))
  x <- payload[["values"]]
  gg <- identical(plot_type, "ggplot")
  if (kind == "qqnorm") {
    dots <- .set_dots_qqnorm(style)
    for (name in c("pch", "col", "bg", "cex", "size")) {
      if (length(dots[[name]]) > 1L && length(dots[[name]]) == x[["n_rows"]]) {
        dots[[name]] <- dots[[name]][x[["rows"]]]
      }
    }
    if (gg) return(.qqnorm_plot_ggplot(x, dots))
    .qqnorm_plot_base(x, dots)
    return(invisible(x[c("x", "y")]))
  }
  if (kind == "radial") {
    labels <- .radial_axis_labels()
    for (field in names(payload[["axes"]])) x[[field]] <- labels[[payload[["axes"]][[field]]]]
    dots <- do.call(.set_dots_radial, style)
    if (gg) return(.radial_plot_ggplot(x, dots))
    .radial_plot_base(x, dots)
  } else if (kind == "regplot") {
    legend <- if (is.null(style[["legend"]])) TRUE else style[["legend"]]
    BayesTools::check_bool(legend, "legend", allow_NA = FALSE)
    style[["legend"]] <- NULL
    style[["jitter"]] <- 0
    dots <- do.call(.set_dots_regplot, style)
    if (gg) return(.regplot_plot_ggplot(x, dots, legend = legend))
    .regplot_plot_base(x, dots, legend = legend)
  } else {
    dots <- .set_dots_funnel(style)
    if (gg) return(.funnel_plot_ggplot(x, dots))
    .funnel_plot_base(x, dots)
  }
  invisible(NULL)
}
