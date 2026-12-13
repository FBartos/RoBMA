# Numerical preparation. Public methods translate to the same requests used by
# prepare_plot(). The only work left for the renderers is layout and styling.
radial <- function(x, ...) UseMethod("radial")
galbraith <- function(x, ...) UseMethod("galbraith")
regplot <- function(x, ...) UseMethod("regplot")
funnel <- function(x, ...) UseMethod("funnel")
bfunnel <- function(x, ...) UseMethod("bfunnel")
as_metafor_forest <- function(x, ...) UseMethod("as_metafor_forest")
bfunnel.default <- function(x, ...) .unsupported("A Bayesian funnel for this object")
galbraith.brma <- function(x, ...) radial(x, ...)

.chart_kinds <- c("qqnorm", "radial", "funnel", "bfunnel", "regplot", "forest",
                  "zplot", "zplot_hist", "zplot_lines")

.chart_or <- function(x, default) if (is.null(x)) default else x

.chart_number <- function(value, name, min = -Inf, max = Inf) {
  .plot_require(is.numeric(value) && length(value) == 1L && is.finite(value) &&
                  value >= min && value <= max, paste("Invalid", name))
  value
}

.chart_probs <- function(level) {
  .chart_number(level, "confidence level")
  .plot_require(level > 0 && level < 100, "Use a confidence level between 0 and 100.")
  .5 + c(-1, 1) * (level / 200)
}

.chart_range <- function(x, limits = NULL) {
  if (!is.null(limits)) {
    .plot_require(is.numeric(limits) && length(limits) == 2L && all(is.finite(limits)) &&
                    limits[1] != limits[2], "Supply two distinct finite axis limits.")
    return(limits)
  }
  .plot_require(is.numeric(x) && length(x) && all(is.finite(x)), "The displayed values must be finite.")
  range(pretty(range(x)))
}

.chart_rows <- function(n, max_samples) {
  .plot_require(is.numeric(max_samples) && length(max_samples) == 1L &&
                  !is.na(max_samples) && max_samples >= 1 && max_samples == floor(max_samples),
                "Use a positive integer or Inf for max_samples.")
  if (max_samples >= n) return(seq_len(n))
  if (max_samples == 1L) return(ceiling(n / 2))
  round(seq(1, n, length.out = max_samples))
}

.chart_hd <- function(x, probs) {
  n <- nrow(x)
  .plot_require(n > 0 && ncol(x) > 0 && all(is.finite(x)), "Nonfinite or missing posterior band.")
  w <- matrix(vapply(probs, function(p) {
    diff(stats::pbeta((0:n) / n, (n + 1) * p, (n + 1) * (1 - p)))
  }, numeric(n)), nrow = n)
  matrix(vapply(seq_len(ncol(x)), function(j) {
    sorted <- sort(x[, j])
    anchor <- sorted[ceiling(n / 2)]
    as.numeric(anchor + crossprod(sorted - anchor, w))
  }, numeric(length(probs))), nrow = length(probs))
}

.chart_styles <- c("col", "pch", "bg", "cex", "main", "lwd", "lty", "shade", "colref")

.chart_live <- function(object, kind, matched, frame, dots) {
  names <- setdiff(names(as.list(matched)[-1L]), c("x", "y", "plot_type", "...", "as_data"))
  supplied <- mget(names, envir = frame, inherits = FALSE)
  data_only <- if ("as_data" %in% names(as.list(matched))) frame$as_data else dots$as_data
  if (is.null(data_only)) data_only <- FALSE
  .plot_flag(data_only, "as_data")
  dots$as_data <- NULL
  plot_type <- frame$plot_type
  .plot_choice(plot_type, c("base","ggplot"), "plot_type")
  style <- dots[intersect(names(dots), .chart_styles)]
  other <- dots[setdiff(names(dots), .chart_styles)]
  if (length(dots) && (is.null(names(dots)) || any(!nzchar(names(dots))) || anyDuplicated(names(dots)))) {
    .plot_error("Supply each plotting argument once by name.")
  }
  panel <- do.call(prepare_plot, c(list(object, kind), supplied, other), quote = TRUE)
  if (data_only) return(panel$payload)
  do.call(draw_plot, c(list(panel, plot_type), style), quote = TRUE)
}

.chart_prepare <- function(object, kind, parameter, dots) {
  .plot_require(is.null(parameter), "Use the plot family's own selector instead of parameter.")
  compute <- switch(kind,
    qqnorm = .chart_qq, radial = .chart_radial,
    funnel = , bfunnel = .chart_funnel, regplot = .chart_regplot,
    forest = .chart_forest, zplot = .chart_zplot, zplot_hist = .chart_hist,
    zplot_lines = .chart_zlines)
  if (length(dots) && (is.null(names(dots)) || anyDuplicated(names(dots)) ||
      !all(names(dots) %in% setdiff(names(formals(compute)), c("object", "predictive"))))) {
    .plot_error(paste("Unsupported or duplicate option for", kind), "RoBMA_unsupported_plot")
  }
  if (kind %in% c("funnel", "bfunnel")) dots$predictive <- kind == "bfunnel"
  do.call(compute, c(list(object), dots), quote = TRUE)
}

.chart_valid <- function(kind, p) {
  .plot_require(!anyDuplicated(names(p)), "Duplicated data fields.")
  if (kind %in% c("zplot", "zplot_hist", "zplot_lines")) return(.validate_zchart(kind, p))
  if (kind == "forest") return(.validate_forest(p))
  tab <- function(x, cols = c("x", "y")) {
    is.data.frame(x) && nrow(x) > 0L && all(cols %in% names(x)) &&
      all(vapply(x[cols], function(z) is.numeric(z) && all(is.finite(z)), logical(1)))
  }
  .plot_require(!is.null(p$xlim), "Missing horizontal limits.")
  .chart_range(NULL, p$xlim)
  if (kind == "radial") {
    .chart_range(NULL, p$zlim)
    .plot_require(all(vapply(p[c("points","band","refline","arc","ci_arc","arc_ticks","ci_ticks")],
                             tab, logical(1), cols = c("x", "z"))) &&
                    tab(p$arc_ticks, c("x_end","z_end")) && tab(p$ci_ticks, c("x_end","z_end")) &&
                    is.character(p$arc_ticks$label) && length(p$aty_labels) == nrow(p$arc_ticks) &&
                    all(p$points$x > 0), "Invalid radial coordinates.")
  } else {
    .chart_range(NULL, p$ylim)
    .plot_require(tab(p$points), "Invalid observed points.")
    if (kind == "qqnorm") {
      .plot_require(identical(p$x, p$points$x) && identical(p$y, p$points$y) &&
                      tab(p$refline) && !anyDuplicated(p$rows) && length(p$rows) == p$K &&
                      all(p$rows %in% seq_len(p$n_rows)), "Invalid ordered quantiles.")
      if (!is.null(p$envelope)) {
        .plot_require(tab(p$envelope, c("x","lower","upper")) && identical(p$envelope$x, p$x) &&
                        all(p$envelope$lower <= p$envelope$upper), "Invalid QQ envelope.")
      }
    } else if (kind == "regplot") {
      .plot_require(tab(p$points, c("x", "y", "size")) && all(p$points$size > 0) &&
                      "group_id" %in% names(p$points) && all(p$points$group_id %in% seq_along(p$groups)),
                    "Invalid regression point sizes.")
      for (band in c("ci", "pi", "si")) {
        b <- p[[band]]
        if (!is.null(b)) .plot_require(tab(b, c("x","y","lower","upper")) &&
          all(b$lower <= b$upper), "Invalid regression interval.")
      }
      if (!is.null(p$pred)) .plot_require(tab(p$pred), "Invalid regression predictions.")
    } else {
      .plot_require(tab(p$funnel) && tab(p$funnel_edge1) && tab(p$funnel_edge2) &&
                      tab(p$refline) && identical(p$funnel_edge1$y, p$funnel_edge2$y) &&
                      all(p$funnel_edge1$x <= p$funnel_edge2$x) &&
                      identical(p$funnel$x, c(rev(p$funnel_edge1$x), p$funnel_edge2$x)) &&
                      identical(p$funnel$y, c(rev(p$funnel_edge1$y), p$funnel_edge2$y)) &&
                      !is.unsorted(p$funnel_edge1$y) && all(p$points$y >= 0),
                    "Invalid funnel contours.")
    }
  }
  invisible(NULL)
}

# Quantile diagnostics retain the identity of the source study through sorting.
qqnorm.brma <- function(y, type = "rstudent", unit = "estimate", conditioning_depth = "marginal",
                        envelope = TRUE, conf_level = 95, bonferroni = FALSE, reps = 1000,
                        smooth = TRUE, xlim, ylim, xlab, ylab, plot_type = "base",
                        max_samples = Inf, ...) {
  .chart_live(y, "qqnorm", match.call(expand.dots = FALSE), environment(), list(...))
}

.chart_qq <- function(object, type = "rstudent", unit = "estimate", conditioning_depth = "marginal",
                      envelope = TRUE, conf_level = 95, bonferroni = FALSE, reps = 1000,
                      smooth = TRUE, xlim = NULL, ylim = NULL, xlab = "Theoretical Quantiles",
                      ylab = NULL, max_samples = Inf, level = NULL) {
  a <- .analysis(object)
  .plot_choice(type, c("rstandard", "rstudent", "LOO-PIT"), "type")
  .plot_flag(envelope, "envelope")
  .plot_flag(smooth, "smooth")
  .plot_flag(bonferroni, "bonferroni")
  .chart_number(reps, "reps", 1)
  if (!is.null(level)) conf_level <- level
  tail <- .chart_probs(conf_level)[1L]
  deletion <- type != "rstandard"
  if (deletion && !missing(conditioning_depth)) .unsupported("LOO-PIT with an explicit conditioning depth")
  values <- if (deletion) {
    stats::rstudent(object, unit = unit)
  } else {
    stats::rstandard(object, unit = unit, conditioning_depth = conditioning_depth, max_samples = max_samples)
  }
  k0 <- nrow(values)
  rows <- seq_len(k0)
  if (!deletion && anyNA(values$z)) {
    remove <- is.na(values$z) & !is.nan(values$z)
    if (any(remove)) message("Omitting exactly fitted observations with undefined standardized residuals.")
    rows <- rows[!remove]
  }
  k <- length(rows)
  .plot_require(k > 0L && all(is.finite(values$z[rows])), "QQ residuals must be finite.")
  rows <- rows[order(values$z[rows])]
  x <- stats::qnorm(stats::ppoints(k))
  y <- unname(values$z[rows])
  if (bonferroni) tail <- tail / k
  bounds <- if (envelope) {
    i <- seq_len(k)
    lower <- stats::qnorm(stats::qbeta(tail, i, k + 1L - i))
    if (smooth && k >= 4L) lower <- stats::supsmu(x, lower)$y
    data.frame(x = x, lower = lower, upper = -rev(lower))
  }
  if (is.null(ylab)) ylab <- if (deletion && !identical(a$family, "normal")) {
    "Sample Quantiles (Descriptive Normal Approximation)"
  } else "Sample Quantiles"
  points <- data.frame(x = x, y = y, unit = unit)
  if (!deletion) points$conditioning_depth <- conditioning_depth
  for (field in intersect(c("cluster", "n_estimates"), names(values))) {
    points[[field]] <- as.vector(values[[field]][rows])
  }
  list(x = x, y = y, points = points, refline = data.frame(x = range(x), y = range(x)),
       envelope = bounds, xlim = .chart_range(x, xlim),
       ylim = .chart_range(c(y, bounds$lower, bounds$upper), ylim), xlab = xlab, ylab = ylab,
       type = type, level = conf_level, unit = unit, conditioning_depth = conditioning_depth,
       K = k, rows = rows, n_rows = k0)
}

radial.brma <- function(x, center = FALSE, xlim, zlim, xlab, zlab, atz, aty, steps = 7,
                        level = 95, digits = 2, transf, targs, plot_type = "base", ...) {
  .chart_live(x, "radial", match.call(expand.dots = FALSE), environment(), list(...))
}

.chart_radial <- function(object, center = FALSE, xlim = NULL, zlim = NULL, xlab = "Precision",
                          zlab = NULL, atz = NULL, aty = NULL, steps = 7, level = 95,
                          digits = 2, transf = NULL, targs = NULL) {
  a <- .analysis(object)
  if (a$has_mods || !is.null(a$scale) || !is.null(a$weights)) .unsupported("A radial plot for this design")
  .plot_flag(center, "center")
  .chart_number(steps, "steps", 2)
  .chart_number(digits, "digits", 0, 15)
  probs <- .chart_probs(level)
  tau <- colMeans(.row_scale(a))
  x <- 1 / sqrt(a$se^2 + tau^2)
  pooled <- .location(a)[, 1L]
  mu <- mean(pooled)
  shift <- if (center) mu else 0
  z <- x * (a$y - shift)
  xlim <- .chart_range(x, .chart_or(xlim, c(0, 1.3 * max(x))))
  end <- max(xlim)
  beta <- mu - shift
  crit <- -stats::qnorm(probs[1L])
  line <- data.frame(x = c(0, end), z = c(0, beta * end))
  top <- transform(line, z = line$z + crit)
  bottom <- transform(line, z = line$z - crit)
  original <- .chart_or(aty, pretty(a$y, n = steps))
  aty <- original - shift
  ci <- unname(c(stats::quantile(pooled, probs[1L]), mu, stats::quantile(pooled, probs[2L]))) - shift
  lab <- if (is.null(transf)) original else do.call(transf, c(list(original), targs))
  .plot_require(length(lab) == length(aty) && all(is.finite(lab)), "Invalid radial label transform.")
  span <- diff(range(xlim))
  tick <- function(value, radius) {
    x <- radius / sqrt(1 + value^2)
    data.frame(x = x, z = x * value, x_end = x * 1.012, z_end = x * value * 1.012, value = value)
  }
  arc <- function(values, radius) tick(seq(min(values), max(values), length.out = 121L), radius)[c("x","z")]
  outer <- end + .14 * span
  inner <- end + .12 * span
  tick_text <- formatC(lab, digits = digits, format = "f")
  ticks <- tick(aty, outer)
  ticks$label <- tick_text
  ci_ticks <- tick(ci, inner)
  ci_ticks$type <- c("ci.lb","beta","ci.ub")
  zlim <- .chart_range(c(z, top$z, bottom$z, aty * outer, ci * inner), zlim)
  list(points = data.frame(x = x, z = z), refline = line,
       band = rbind(top, bottom[2:1, ]), band_upper = top, band_lower = bottom,
       arc = arc(aty, outer), arc_ticks = ticks, ci_arc = arc(ci, inner), ci_ticks = ci_ticks,
       xlim = xlim, zlim = zlim, xlab = xlab, zlab = .chart_or(zlab, "Standardized effect"),
       zlab_auto = is.null(zlab), atz = .chart_or(atz, pretty(zlim)), aty = aty, aty_labels = tick_text,
       ci_values = ci, beta_plot = beta, z_crit = crit, xaxismax = end,
       ci.xpos = inner, ya.xpos = outer, arc_res = 121L, level = level, center = center)
}

# Invert the posterior mixture, retaining deterministic outcomes as atoms.
# For selection models normalize each conditional law before averaging.
.chart_normal_mass <- function(lower, upper, mean, sd) {
  l <- (lower - mean) / sd
  h <- (upper - mean) / sd
  right <- l > 0
  l[right] <- -l[right]
  h[right] <- -h[right]
  abs(stats::pnorm(h) - stats::pnorm(l))
}

.chart_selection <- function(location, sigma, se, cuts, omega) {
  k <- ncol(omega)
  limit <- c(-Inf, cuts * se, Inf)
  mass <- vapply(seq_len(k), function(j) {
    .chart_normal_mass(limit[j], limit[j + 1L], location, sigma)
  }, numeric(length(location)))
  dim(mass) <- c(length(location), k)
  norm <- rowSums(omega * mass)
  .plot_require(all(is.finite(norm) & norm > 0), "Cannot normalize a selected prediction.")
  list(mass = mass, limit = limit, norm = norm)
}

.chart_quantile <- function(probs, mu, tau, se = 0, mass = NULL, omega = NULL, cuts = NULL) {
  n <- length(mu)
  equal <- is.null(mass)
  if (equal) mass <- rep(1 / n, n)
  .plot_require(length(tau) == n && length(mass) == n && n > 0 && all(is.finite(mu)) &&
                  all(is.finite(tau) & tau >= 0) && all(is.finite(mass) & mass >= 0) &&
                  abs(sum(mass) - 1) < 1e-8, "Invalid predictive mixture.")
  sd <- sqrt(tau^2 + se^2)
  selected <- !is.null(omega) && any(omega != 1)
  if (n == 1L && !selected) return(stats::qnorm(probs, mu, sd))
  if (equal && !selected) {
    return(as.numeric(.mixture_intervals(matrix(mu), matrix(sd), probs)))
  }
  continuous <- sd > 0
  atom_x <- mu[!continuous]
  atom_w <- mass[!continuous]
  if (!any(continuous)) {
    idx <- order(atom_x)
    prob <- cumsum(atom_w[idx])
    return(vapply(probs, function(q) atom_x[idx[which(prob >= q)[1L]]], numeric(1)))
  }
  mu <- mu[continuous]
  sd <- sd[continuous]
  mass <- mass[continuous]
  if (selected) {
    omega <- omega[continuous, , drop = FALSE]
    mix <- .chart_selection(mu, sd, se, cuts, omega)
    adjusted <- omega * (mass / mix$norm)
    prefix <- c(0, cumsum(colSums(adjusted * mix$mass)))
  }
  cdf <- function(x) {
    points <- sum(atom_w[atom_x <= x])
    if (!selected) return(points + sum(mass * stats::pnorm(x, mu, sd)))
    bin <- findInterval(x, mix$limit, all.inside = TRUE)
    points + prefix[bin] + sum(adjusted[, bin] * .chart_normal_mass(mix$limit[bin], x, mu, sd))
  }
  lo <- min(mu - 12 * sd, atom_x)
  hi <- max(mu + 12 * sd, atom_x)
  .plot_require(is.finite(lo) && is.finite(hi) && cdf(hi) >= max(probs),
                "Predictive quantiles lie outside the available bracket.")
  minimum <- cdf(lo)
  vapply(probs, function(q) {
    if (minimum >= q) {
      .plot_require(any(atom_x == lo), "Cannot bracket a predictive quantile.")
      return(lo)
    }
    lower <- lo
    upper <- hi
    for (iter in seq_len(80L)) {
      mid <- lower / 2 + upper / 2
      if (cdf(mid) < q) lower <- mid else upper <- mid
      if (upper - lower <= 1e-9 * max(1, abs(mid))) break
    }
    # Keep exact jumps in the generalized inverse.
    ties <- atom_x[atom_x >= lower & atom_x <= upper]
    if (length(ties)) return(min(ties))
    upper
  }, numeric(1))
}

.chart_weights <- function(a, rows, sampling_bias) {
  plan <- a$bias
  if (!sampling_bias || is.null(plan) || !"selection" %in% plan$kind) return(NULL)
  cuts <- plan$z[is.finite(plan$z)]
  ids <- sprintf("omega[%d]", seq_len(length(cuts) + 1L))
  if (plan$sign > 0) ids <- rev(ids)
  list(cuts = sort(plan$sign * cuts), weights = a$draws[rows, ids, drop = FALSE])
}

.chart_slope <- function(a, rows, name, sampling_bias) {
  if (sampling_bias && name %in% a$bias$kind) return(a$bias$sign * a$draws[rows, name])
  numeric(length(rows))
}

.chart_new_scale <- function(a, newdata) {
  .new_random_scale(a, newdata, .tau_draws(a, newdata = newdata))
}

.chart_funnel_bands <- function(a, grid, predictive, heterogeneity, sampling_bias, max_samples) {
  tau <- .row_scale(a)
  if (a$has_mods || !is.null(a$scale) || any(tau != tau[, 1L])) {
    .unsupported("An outcome funnel with study-specific location or heterogeneity")
  }
  n <- nrow(a$draws)
  rows <- if (predictive) .chart_rows(n, max_samples) else seq_len(n)
  mu <- .location(a)[rows, 1L]
  sd <- if (heterogeneity) tau[rows, 1L] else numeric(length(rows))
  pet <- .chart_slope(a, rows, "PET", sampling_bias)
  peese <- .chart_slope(a, rows, "PEESE", sampling_bias)
  selection <- .chart_weights(a, rows, sampling_bias)
  omega <- selection$weights
  mass <- NULL
  if (!predictive) {
    groups <- .model_groups(a)
    combine <- function(x) unname(vapply(groups, function(i) mean(x[i]), numeric(1)))
    mu <- combine(mu)
    sd <- sqrt(combine(sd^2))
    pet <- combine(pet)
    peese <- combine(peese)
    mass <- unname(lengths(groups)) / n
    if (!is.null(omega)) {
      omega <- matrix(vapply(seq_len(ncol(omega)), function(j) combine(omega[, j]),
                             numeric(length(groups))), nrow = length(groups))
    }
  }
  vapply(grid, function(se) {
    .chart_quantile(c(.025,.5,.975), mu + se * pet + se^2 * peese, sd, se, mass,
                    omega, selection$cuts)
  }, numeric(3L))
}

funnel.brma <- function(x, residual, type = "LOO-PIT", unit = "estimate", conditioning_depth = "marginal",
                        sampling_heterogeneity = TRUE, sampling_bias = TRUE, max_samples = 10000,
                        plot_type = "base", ...) {
  .chart_live(x, "funnel", match.call(expand.dots = FALSE), environment(), list(...))
}

bfunnel.brma <- function(x, sampling_heterogeneity = TRUE, sampling_bias = TRUE,
                         max_samples = 10000, plot_type = "base", ...) {
  .chart_live(x, "bfunnel", match.call(expand.dots = FALSE), environment(), list(...))
}

.chart_funnel <- function(object, predictive, residual = NULL, type = "LOO-PIT", unit = "estimate",
                          conditioning_depth = "marginal", sampling_heterogeneity = TRUE,
                          sampling_bias = TRUE, max_samples = 10000, xlim = NULL, ylim = NULL,
                          xlab = NULL, ylab = "Standard Error", refline = NULL) {
  a <- .analysis(object)
  .plot_flag(sampling_heterogeneity, "sampling_heterogeneity")
  .plot_flag(sampling_bias, "sampling_bias")
  if (predictive && (!missing(residual) || !missing(type) || !missing(unit) || !missing(conditioning_depth))) {
    .unsupported("Residual adjustments in bfunnel")
  }
  normal <- identical(a$family, "normal")
  if (predictive && !normal) .unsupported("Posterior predictive funnels for discrete outcomes")
  if (is.null(residual)) {
    tau <- .row_scale(a)
    residual <- !predictive && (a$has_mods || !is.null(a$scale) || any(tau != tau[, 1L]))
  }
  .plot_flag(residual, "residual")
  if (residual) {
    .plot_choice(type, c("LOO-PIT", "rstudent", "rstandard", "outcome"), "type")
    if (type %in% c("rstudent", "LOO-PIT")) {
      if (!missing(conditioning_depth)) .unsupported("A conditioning depth for LOO-PIT")
      res <- stats::rstudent(object, unit = unit)
      se <- res$se
      value <- res$z * se
    } else if (type == "rstandard") {
      res <- stats::rstandard(object, unit = unit, conditioning_depth = conditioning_depth)
      se <- res$se
      value <- res$resid
    } else {
      res <- stats::residuals(object, type = type, unit = unit, conditioning_depth = conditioning_depth)
      se <- if (is.data.frame(res)) res$se else a$se
      value <- if (is.data.frame(res)) res$resid else res
    }
    label <- "Residual"
  } else {
    if (unit != "estimate" || conditioning_depth != "marginal") .unsupported("Non-marginal outcome funnel")
    value <- a$y
    se <- a$se
    label <- if (normal) "Observed Effect Size" else "Observed Effect Size (Descriptive Normal Approximation)"
  }
  .plot_require(length(se) > 0L && length(value) == length(se) && all(is.finite(value)) &&
                  all(is.finite(se) & se >= 0), "Invalid funnel observations.")
  ylim <- .chart_range(c(0, se), ylim)
  .plot_require(min(ylim) >= 0, "Funnel limits must represent nonnegative standard errors.")
  grid <- seq(min(ylim), max(ylim), length.out = 100L)
  band <- if (residual) outer(stats::qnorm(c(.025,.5,.975)), grid) else {
    .chart_funnel_bands(a, grid, predictive, sampling_heterogeneity, sampling_bias, max_samples)
  }
  if (!is.null(refline)) .chart_number(refline, "refline")
  xlim <- .chart_range(c(value, band), xlim)
  xy <- function(x, y = grid) data.frame(x = unname(x), y = y)
  out <- list(points = xy(value, se), funnel = xy(c(rev(band[1, ]), band[3, ]), c(rev(grid), grid)),
              funnel_edge1 = xy(band[1, ]), funnel_edge2 = xy(band[3, ]),
              background = xy(xlim[c(1,2,2,1)], ylim[c(1,1,2,2)]),
              x_range = pretty(xlim), y_range = pretty(ylim), xlim = xlim, ylim = ylim,
              xlab = .chart_or(xlab, label), ylab = ylab, refline = if (is.null(refline)) xy(band[2, ]) else xy(rep(refline, 2L), ylim))
  if (!residual) {
    out$estimand <- if (predictive) "posterior_predictive" else "plugin"
    attr(out, "RoBMA_target") <- list(method = if (predictive) "bfunnel()" else "funnel()",
      reported_target = "marginal new-estimate outcome distribution",
      reference_law = "independently_published_new_estimate_product_rule",
      bias_adjusted = !sampling_bias, sampling_heterogeneity = sampling_heterogeneity)
    if (!normal) {
      warning("The GLMM funnel shows a descriptive Normal approximation on the effect-size scale.", call. = FALSE)
      out$approximation <- list(method = "normal_effect_size_approximation",
        descriptive = TRUE, fitted_discrete_likelihood_coverage = FALSE)
    }
  }
  out
}

regplot.brma <- function(x, mod = NULL, pred = TRUE, ci = TRUE, pi = FALSE, si = FALSE,
                         level = 95, at = NULL, digits = 2,
                         transf = NULL, atransf = NULL, targs = NULL,
                         refline = NULL, psize = NULL, plim = c(.5, 3), by = NULL, legend = TRUE,
                         xlab = NULL, ylab = NULL, xlim = NULL, ylim = NULL, sampling_bias = TRUE,
                         sei = NULL, max_samples = 10000, plot_type = "base", as_data = FALSE, ...) {
  .chart_live(x, "regplot", match.call(expand.dots = FALSE), environment(), list(...))
}

# A prediction grid is a reference design. Fix nuisance moderators at their
# training means or reference levels and vary only the displayed predictors.
.chart_regplot <- function(object, mod = NULL, pred = TRUE, ci = TRUE, pi = FALSE, si = FALSE,
                           level = 95, at = NULL, digits = 2,
                           transf = NULL, atransf = NULL, targs = NULL,
                           refline = NULL, psize = NULL, plim = c(.5, 3), by = NULL, legend = TRUE,
                           xlab = NULL, ylab = NULL, xlim = NULL, ylim = NULL, sampling_bias = TRUE,
                           sei = NULL, max_samples = 10000) {
  a <- .analysis(object)
  for (key in c("pred","ci","pi","si","legend","sampling_bias")) .plot_flag(get(key), key)
  .chart_number(digits, "digits", 0, 15)
  probs <- .chart_probs(level)
  variables <- unique(c(a$design$variables, a$scale$variables))
  .plot_require(length(variables) > 0L, "A regression plot requires a moderator.")
  if (is.null(mod)) mod <- variables[1L]
  if (is.numeric(mod) && length(mod) == 1L && mod %in% seq_along(variables)) mod <- variables[mod]
  .plot_choice(mod, variables, "mod")
  if (!is.null(by)) .plot_choice(by, setdiff(variables, mod), "by")
  d <- a$raw_data
  levels_of <- function(key) .chart_or(a$design$levels[[key]], a$scale$levels[[key]])
  groups <- "All"
  observed <- rep(1L, nrow(d))
  if (!is.null(by)) {
    settings <- levels_of(by)
    if (is.null(settings)) {
      v <- d[[by]]
      center <- mean(v)
      width <- stats::sd(v)
      .plot_require(is.finite(width) && width > 0, "A continuous grouping moderator needs positive spread.")
      settings <- center + c(-1,0,1) * width
      groups <- paste0(by, ": ", c("Mean - 1 SD","Mean","Mean + 1 SD"))
      observed <- findInterval(v, center + c(-.5,.5) * width) + 1L
    } else {
      groups <- settings
      observed <- match(d[[by]], settings)
    }
  }
  labels <- levels_of(mod)
  categorical <- !is.null(labels)
  if (categorical) {
    requested <- if (is.null(at)) labels else as.character(at)
    .plot_require(all(requested %in% labels), "Unknown factor level in the prediction grid.")
    x <- match(requested, labels)
    observed_x <- match(as.character(d[[mod]]), labels)
  } else {
    observed_x <- d[[mod]]
    x <- if (is.null(at)) seq(min(observed_x), max(observed_x), length.out = 101L) else at
    .plot_require(is.numeric(x) && all(is.finite(x)), "Use finite moderator values for at.")
  }
  .plot_require(length(x) > 0L && !anyDuplicated(x) && all(is.finite(observed_x)), "Invalid moderator grid.")
  x <- sort(x)
  id <- rep(seq_along(groups), each = length(x))
  position <- rep(x, length(groups))
  at_data <- lapply(variables, function(key) {
    lev <- levels_of(key)
    value <- if (key == mod) {
      if (categorical) labels[position] else position
    } else if (identical(key, by)) {
      settings[id]
    } else if (is.null(lev)) {
      rep(mean(d[[key]]), length(id))
    } else rep(lev[1L], length(id))
    if (is.null(lev)) value else factor(value, levels = lev)
  })
  names(at_data) <- variables
  newdata <- as.data.frame(at_data, check.names = FALSE)
  reference <- .chart_or(sei, stats::median(a$se))
  .chart_number(reference, "sei", 0)
  draw <- .chart_rows(nrow(a$draws), max_samples)
  mu <- BayesTools::bt_formula_at(a$fit, newdata)[draw, , drop = FALSE]
  mu <- mu + reference * .chart_slope(a, draw, "PET", sampling_bias) +
    reference^2 * .chart_slope(a, draw, "PEESE", sampling_bias)
  if (pi || si) {
    tau <- .chart_new_scale(a, newdata)[draw, , drop = FALSE]
    .plot_require(identical(dim(mu), dim(tau)), "Prediction and heterogeneity grids do not align.")
    if (!identical(a$family, "normal")) {
      warning("The GLMM intervals are descriptive normal approximations on the effect-size scale.", call. = FALSE)
    }
  }
  if (!is.null(transf) && !is.null(atransf)) .invalid("Choose either transf or atransf.")
  apply_fun <- function(f, x) {
    out <- if (is.null(f)) x else do.call(f, c(list(x), targs))
    .plot_require(is.numeric(out) && length(out) == length(x) && all(is.finite(out)), "Invalid display transform.")
    as.numeric(out)
  }
  shift <- function(x) apply_fun(transf, x)
  mid <- shift(colMeans(mu))
  if (is.null(psize)) {
    .plot_require(is.numeric(plim) && length(plim) == 2L && all(is.finite(plim)) &&
                  min(plim) > 0 && diff(plim) >= 0, "Supply two positive point-size limits.")
    precision <- if (any(a$se == 0)) as.numeric(a$se == 0) else (min(a$se) / a$se)^2
    delta <- diff(range(precision))
    psize <- if (delta == 0) rep(plim[1L], nrow(d)) else plim[1L] + diff(plim) * (precision - min(precision)) / delta
  }
  .plot_require(is.numeric(psize) && length(psize) %in% c(1L, nrow(d)) &&
                  all(is.finite(psize) & psize > 0), "Supply a positive point size per estimate.")
  points <- data.frame(x = observed_x, y = shift(a$y), size = psize,
                       group = groups[observed], group_id = observed)
  predictions <- data.frame(x = position, y = mid, group = groups[id], group_id = id)
  if (categorical) {
    points$level <- labels[points$x]
    predictions$level <- labels[position]
  }
  interval <- function(bounds) {
    a <- shift(bounds[1L, ])
    b <- shift(bounds[2L, ])
    low <- pmin(a,b)
    high <- pmax(a,b)
    if (categorical) {
      return(data.frame(predictions, middle = mid, lower = low, upper = high))
    }
    do.call(rbind, lapply(seq_along(groups), function(j) {
      i <- which(id == j)
      order <- c(i, rev(i))
      data.frame(x = position[order], y = c(low[i], rev(high[i])),
                 lower = low[order], upper = high[order], xpred = position[order],
                 group = groups[j], group_id = j)
    }))
  }
  credible <- if (ci) {
    bounds <- if (categorical) {
      vapply(seq_len(ncol(mu)), function(j) stats::quantile(mu[, j], probs, names = FALSE), numeric(2L))
    } else .chart_hd(mu, probs)
    interval(bounds)
  }
  predict_band <- function(error) {
    selected <- .chart_weights(a, draw, sampling_bias && error > 0)
    bounds <- vapply(seq_len(ncol(mu)), function(j) {
      .chart_quantile(probs, mu[,j], tau[,j], error, omega = selected$weights, cuts = selected$cuts)
    }, numeric(2L))
    interval(bounds)
  }
  predictive <- if (pi) predict_band(0)
  sampling <- if (si) predict_band(reference)
  xlim <- .chart_range(c(position, observed_x), xlim)
  ylim <- .chart_range(c(points$y, mid, credible$lower, credible$upper, predictive$lower, predictive$upper,
                         sampling$lower, sampling$upper), ylim)
  ref <- if (!is.null(refline)) data.frame(x = xlim, y = .chart_number(refline, "refline"))
  out <- list(points = points, pred = if (pred) predictions, ci = credible, pi = predictive, si = sampling,
              refline = ref, xlim = xlim, ylim = ylim, xlab = .chart_or(xlab, mod),
              ylab = .chart_or(ylab, "Effect Size"), mod_type = if (categorical) "categorical" else "continuous",
              mod_name = mod, by_name = by, by_type = if (!is.null(by)) {
                if (is.null(levels_of(by))) "continuous" else "categorical"
              }, groups = groups, levels = labels, sei = reference, legend = legend)
  if (!is.null(atransf)) {
    ticks <- pretty(ylim)
    out$axis <- data.frame(y = ticks, label = format(round(apply_fun(atransf, ticks), digits), trim = TRUE))
  }
  if (!identical(a$family, "normal") && (pi || si)) {
    out$approximation <- list(method = "normal_effect_size_approximation",
                              descriptive = TRUE, fitted_discrete_likelihood_coverage = FALSE)
  }
  out
}

# Detach both the study intervals and the pooled overlay. The optional
# metafor renderer receives explicit limits so it does not refit the model.
.chart_forest <- function(object, level = 95, addpred = FALSE, newdata = NULL, bias_adjusted = TRUE,
                          conditional = FALSE, addfit = TRUE, predstyle = "line", mlab = NULL,
                          row = -1, atransf = NULL, slab = NULL, ylim = NULL, xlim = NULL) {
  a <- .analysis(object)
  .plot_flag(addpred, "addpred")
  .plot_flag(addfit, "addfit")
  if (!is.null(atransf) && !identical(atransf, exp)) .unsupported("A forest tick transform other than exp")
  if (!is.null(newdata) && !addpred) .invalid("Specify addpred = TRUE when using newdata.")
  if (addpred && !addfit) .invalid("A prediction interval requires a summary row.")
  .plot_choice(predstyle, c("line", "bar", "polygon"), "predstyle")
  if (level > 0 && level < 1) level <- level * 100
  probs <- .chart_probs(level)
  k <- length(a$y)
  z <- -stats::qnorm(probs[1L])
  labels <- .chart_or(slab, a$slab)
  if (is.null(labels)) labels <- seq_len(k)
  .plot_require(length(labels) == k, "Use one label per estimate.")
  studies <- data.frame(yi = a$y, sei = a$se, vi = a$se^2,
                        ci.lb = a$y - z * a$se, ci.ub = a$y + z * a$se, slab = as.character(labels))
  effects <- pooled_effect(object, probs = probs, bias_adjusted = bias_adjusted, conditional = conditional)
  stats <- function(x) {
    ci <- stats::quantile(x, probs, names = FALSE)
    data.frame(estimate = mean(x), ci.lb = ci[1L], ci.ub = ci[2L], pi.lb = NA_real_, pi.ub = NA_real_)
  }
  pooled <- stats(as.numeric(effects))
  prediction <- NULL
  if (addpred) {
    if (is.null(newdata)) {
      mix <- attr(effects, "prediction_mixture")
      .plot_require(!is.null(mix), "The pooled predictive mixture is unavailable.")
      mu <- as.numeric(mix$location)
      tau <- as.numeric(mix$scale)
    } else {
      .plot_require(is.data.frame(newdata) && nrow(newdata) == 1L, "Supply exactly one new prediction row.")
      mu <- as.numeric(stats::predict(object, newdata = newdata, type = "terms", conditional = conditional,
                                      bias_adjusted = bias_adjusted, quiet = TRUE))
      tau <- as.numeric(.chart_new_scale(a, newdata))
      if (conditional) tau <- tau[.estimate_rows(a, TRUE)]
    }
    prediction <- stats(mu)
    interval <- .chart_quantile(probs, mu, tau)
    prediction$pi.lb <- interval[1L]
    prediction$pi.ub <- interval[2L]
    if (is.null(newdata)) pooled <- prediction
  }
  summary <- .chart_or(prediction, pooled)
  label <- .chart_or(mlab, if (is.null(newdata)) "Pooled Effect" else "Predicted Effect")
  limits <- if (is.null(ylim)) c(min(row - 2, -1), k + 3) else ylim
  forest_args <- list(x = a$y, ci.lb = studies$ci.lb, ci.ub = studies$ci.ub, slab = studies$slab,
                      level = level, ylim = limits)
  if (!is.null(xlim)) forest_args$xlim <- xlim
  overlay <- list(x = summary$estimate, ci.lb = summary$ci.lb, ci.ub = summary$ci.ub,
                  rows = row, level = level, mlab = label)
  if (addpred) {
    overlay$pi.lb <- summary$pi.lb
    overlay$pi.ub <- summary$pi.ub
    overlay$predstyle <- predstyle
  }
  list(studies = studies, pooled = pooled, prediction = prediction, forest_args = forest_args,
       addpoly_args = overlay, measure = a$measure, level = level, addpred = addpred,
       bias_adjusted = bias_adjusted, conditional = conditional, default_ylim = is.null(ylim),
       plot_defaults = list(addfit = addfit), axis = if (!is.null(atransf)) "exp" else "identity")
}

.validate_forest <- function(p) {
  .plot_require(is.data.frame(p$studies) && nrow(p$studies) > 0L &&
                  all(c("yi","sei","vi","ci.lb","ci.ub","slab") %in% names(p$studies)) &&
                  is.list(p$forest_args) && is.list(p$addpoly_args) &&
                  identical(p$studies$yi, p$forest_args$x) &&
                  identical(p$studies$ci.lb, p$forest_args$ci.lb) &&
                  identical(p$studies$ci.ub, p$forest_args$ci.ub) &&
                  all(is.finite(p$studies$yi) & is.finite(p$studies$sei) & p$studies$sei >= 0) &&
                  all(p$studies$ci.lb <= p$studies$yi & p$studies$yi <= p$studies$ci.ub),
                "Invalid forest plot data.")
  .plot_choice(p$axis, c("exp","identity"), "axis")
  .plot_flag(p$addpred, "addpred")
  .plot_flag(p$plot_defaults$addfit, "addfit")
  .plot_require(identical(p$forest_args$slab, p$studies$slab) && !anyNA(p$studies$slab) &&
                is.character(p$studies$slab) && is.character(p$addpoly_args$mlab) &&
                length(p$addpoly_args$mlab) == 1L && !is.na(p$addpoly_args$mlab),
                "Invalid forest labels.")
  .chart_number(p$addpoly_args$rows, "row")
  if (p$addpred) .plot_choice(p$addpoly_args$predstyle, c("line", "bar", "polygon"), "predstyle")
  row <- .chart_or(p$prediction, p$pooled)
  .plot_require(is.data.frame(row) && nrow(row) == 1L && identical(p$addpoly_args$x, row$estimate) &&
                  identical(p$addpoly_args$ci.lb, row$ci.lb) && identical(p$addpoly_args$ci.ub, row$ci.ub) &&
                  is.finite(row$estimate) && is.finite(row$ci.lb) && is.finite(row$ci.ub) &&
                  row$ci.lb <= row$ci.ub, "Invalid forest summary.")
  if (p$addpred) .plot_require(identical(p$addpoly_args$pi.lb, row$pi.lb) &&
    identical(p$addpoly_args$pi.ub, row$pi.ub) && is.finite(row$pi.lb) && is.finite(row$pi.ub) &&
    row$pi.lb <= row$pi.ub, "Invalid forest prediction interval.")
  invisible(NULL)
}

as_metafor_forest.brma <- function(x, level = 95, addpred = FALSE, newdata = NULL,
                                   bias_adjusted = TRUE, conditional = FALSE, ...) {
  panel <- prepare_plot(x, "forest", level = level, addpred = addpred, newdata = newdata,
                        bias_adjusted = bias_adjusted, conditional = conditional, ...)
  structure(panel$payload, class = c("metafor_forest.brma","list"))
}

forest.brma <- function(x, addfit = TRUE, addpred = FALSE, newdata = NULL, predstyle = "line",
                        mlab = NULL, row = -1, level = 95, bias_adjusted = TRUE, conditional = FALSE,
                        as_data = FALSE, predlim, border, constarea, ...) {
  opts <- list(...)
  arguments <- names(formals(.chart_forest))
  compute <- opts[intersect(names(opts), arguments)]
  data <- do.call(as_metafor_forest.brma, c(list(x, level, addpred, newdata, bias_adjusted, conditional,
    addfit = addfit, predstyle = predstyle, mlab = mlab, row = row), compute), quote = TRUE)
  keep <- setdiff(names(opts), arguments)
  if (length(keep)) data$forest_args[keep] <- opts[keep]
  if (!missing(predlim)) data$addpoly_args$predlim <- predlim
  if (!missing(border)) data$addpoly_args$border <- border
  if (!missing(constarea)) data$addpoly_args$constarea <- constarea
  if (as_data) return(data)
  forest.metafor_forest.brma(data)
}

forest.metafor_forest.brma <- function(x, addfit = TRUE, predstyle = "line", mlab = NULL, row = -1,
                                       predlim, border, constarea, ...) {
  if (missing(addfit)) addfit <- x$plot_defaults$addfit
  args <- x$addpoly_args
  if (!missing(row)) args$rows <- row
  if (!is.null(mlab)) args$mlab <- mlab
  if (!missing(predstyle)) args$predstyle <- predstyle
  if (!missing(predlim)) args$predlim <- predlim
  if (!missing(border)) args$border <- border
  if (!missing(constarea)) args$constarea <- constarea
  x$addpoly_args <- args
  x$plot_defaults$addfit <- addfit
  .draw_forest(x, list(...))
}

# Layout only. The study intervals and posterior interval endpoints belong
# to the detached record, including the result for a new prediction row.
.forest_gg <- function(p, args, overlay) {
  .data <- NULL
  allowed <- c("x", "ci.lb", "ci.ub", "slab", "level", "ylim", "xlim", "xlab", "ylab",
               "main", "col", "refline")
  .plot_require(all(names(args) %in% allowed) &&
                !any(c("border", "constarea", "predlim") %in% names(overlay)),
                "Use the base renderer for additional metafor layout controls.")
  ink <- .chart_or(args$col, "#225879")
  .plot_require(length(ink) == 1L, "Specify one forest colour.")
  fitted <- p$plot_defaults$addfit
  studies <- p$studies
  studies$position <- rev(seq_len(nrow(studies)))
  positions <- studies$position
  labels <- studies$slab
  at <- overlay$rows
  value <- if (p$axis == "exp") exp else identity
  number <- function(x) formatC(value(x), digits = 3L, format = "fg", flag = "#")
  interval <- function(center, lower, upper) {
    paste0(number(center), "  [", number(lower), ", ", number(upper), "]")
  }
  estimates <- interval(studies$yi, studies$ci.lb, studies$ci.ub)
  chart <- ggplot2::ggplot() +
    ggplot2::geom_vline(xintercept = .chart_or(args$refline, 0), linetype = 2,
                        colour = "#81919C", linewidth = .4) +
    ggplot2::geom_segment(data = studies, ggplot2::aes(x = .data$ci.lb, xend = .data$ci.ub,
                           y = .data$position, yend = .data$position), colour = ink) +
    ggplot2::geom_point(data = studies, ggplot2::aes(x = .data$yi, y = .data$position),
                        colour = ink, shape = 15, size = 2.7)
  if (fitted) {
    positions <- c(positions, at)
    labels <- c(labels, overlay$mlab)
    estimates <- c(estimates, interval(overlay$x, overlay$ci.lb, overlay$ci.ub))
    diamond <- function(lower, upper, y, alpha) {
      shape <- data.frame(x = c(lower, overlay$x, upper, overlay$x), y = y + c(0, .28, 0, -.28))
      ggplot2::geom_polygon(data = shape, ggplot2::aes(x = .data$x, y = .data$y),
                            fill = ink, colour = ink, alpha = alpha, linewidth = .5)
    }
    if (p$addpred) {
      style <- overlay$predstyle
      lo <- overlay$pi.lb
      hi <- overlay$pi.ub
      y <- if (style == "line") at else at - 1
      if (style != "line") {
        positions <- c(positions, y)
        labels <- c(labels, "Prediction interval")
        estimates <- c(estimates, paste0("[", number(lo), ", ", number(hi), "]"))
      }
      if (style == "polygon") {
        chart <- chart + diamond(lo, hi, y, .2)
      } else {
        chart <- chart + ggplot2::annotate("segment", x = lo, xend = hi, y = y, yend = y,
                        linewidth = if (style == "bar") 2.4 else .6, colour = ink,
                        linetype = if (style == "line") 2 else 1)
        if (style == "line") chart <- chart + ggplot2::annotate("segment", x = c(lo, hi),
          xend = c(lo, hi), y = y - .12, yend = y + .12, colour = ink)
      }
    }
    chart <- chart + diamond(overlay$ci.lb, overlay$ci.ub, at, .95)
    if (overlay$ci.lb == overlay$ci.ub) {
      chart <- chart + ggplot2::annotate("point", x = overlay$x, y = at, shape = 18, size = 3, colour = ink)
    }
  }
  .plot_require(!anyDuplicated(positions), "Place the forest summary outside the study rows.")
  if (p$axis == "exp") chart <- chart + ggplot2::scale_x_continuous(labels = number)
  label <- if (p$axis == "exp") paste0("exp(", p$measure, ")") else p$measure
  chart + ggplot2::scale_y_continuous(breaks = positions, labels = labels,
    sec.axis = ggplot2::dup_axis(name = NULL, breaks = positions, labels = estimates)) +
    ggplot2::coord_cartesian(xlim = args$xlim, ylim = args$ylim) +
    ggplot2::labs(x = .chart_or(args$xlab, label), y = args$ylab, title = args$main) +
    ggplot2::theme_minimal() + ggplot2::theme(panel.grid.minor = ggplot2::element_blank(),
      panel.grid.major.y = ggplot2::element_blank(), axis.text.y.right = ggplot2::element_text(hjust = 0))
}

.draw_forest <- function(p, overrides) {
  .validate_forest(p)
  studies <- p$forest_args
  studies[names(overrides)] <- overrides
  overlay <- p$addpoly_args
  plot_type <- .chart_or(studies[["plot_type"]], "base")
  studies$plot_type <- NULL
  .plot_choice(plot_type, c("base","ggplot"), "plot_type")
  if (plot_type == "ggplot") return(.forest_gg(p, studies, overlay))
  if (!requireNamespace("metafor", quietly = TRUE)) .unsupported("A forest plot without metafor")
  if (p$axis == "exp") studies$atransf <- overlay$atransf <- exp
  do.call(metafor::forest, studies, quote = TRUE)
  if (p$plot_defaults$addfit) do.call(metafor::addpoly, overlay, quote = TRUE)
  invisible(NULL)
}

.chart_draw <- function(kind, p, plot_type, main, xlab, ylab, col, legend, xlim, ylim, dots) {
  gg <- plot_type == "ggplot"
  if (kind %in% c("zplot","zplot_hist","zplot_lines")) {
    return(.draw_zchart(kind, p, gg, main, xlab, ylab, col, xlim, ylim, dots))
  }
  if (kind == "forest") {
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
  col <- .chart_or(col, "#225879")
  shade <- .chart_or(dots$shade, "#E4EDF2")
  ink <- .chart_or(dots$colref, "#1B3344")
  line_width <- .chart_or(dots$lwd, 1)
  line_type <- .chart_or(dots$lty, 2)
  pch <- .chart_or(dots$pch, 21)
  bg <- .chart_or(dots$bg, "#A8CFE2")
  size <- .chart_or(dots$cex, 1)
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
    palette <- if (length(p$groups) == 1L) col else grDevices::hcl.colors(length(p$groups), "Dark 3")
    col <- palette[points$group_id]
    bg <- grDevices::adjustcolor(col, alpha.f = .4)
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
                   xlab = xlab, ylab = ylab, main = main,
                   xaxt = if (regression && !is.null(p$levels)) "n" else "s",
                   yaxt = if (radial || (regression && !is.null(p$axis))) "n" else "s")
    if (radial) graphics::axis(2, at = p$atz)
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
    paths(p$funnel_edge1, ink, 1, line_width)
    paths(p$funnel_edge2, ink, 1, line_width)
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
      } else graphics::axis(2, at = p$axis$y, labels = p$axis$label)
    }
    for (j in seq_along(p$groups)) {
      for (band in c("si", "pi", "ci")) {
        b <- p[[band]]
        if (is.null(b)) next
        z <- b[b$group_id == j, ]
        alpha <- switch(band, si = .08, pi = .13, ci = .22)
        if (!is.null(p$levels)) {
          if (gg) {
            chart <- chart + ggplot2::geom_errorbar(data = z, ggplot2::aes(
              x = .data$x, ymin = .data$lower, ymax = .data$upper),
              width = alpha, colour = palette[j])
          } else graphics::segments(z$x, z$lower, z$x, z$upper, col = palette[j])
        } else if (gg) {
          chart <- chart + ggplot2::geom_polygon(data = z, ggplot2::aes(x = .data$x, y = .data$y),
                                               fill = palette[j], alpha = alpha)
        } else graphics::polygon(z$x, z$y, col = grDevices::adjustcolor(palette[j], alpha.f = alpha), border = NA)
      }
    }
    if (!is.null(p$pred)) {
      if (gg) {
        geom <- if (is.null(p$levels)) ggplot2::geom_line else ggplot2::geom_point
        chart <- chart + geom(data = p$pred, ggplot2::aes(x = .data$x, y = .data$y, colour = .data$group)) +
          ggplot2::scale_colour_manual(values = stats::setNames(palette, p$groups), name = p$by_name) +
          ggplot2::theme(legend.position = if (legend && length(p$groups) > 1L) "bottom" else "none")
      } else {
        for (j in seq_along(p$groups)) {
          z <- p$pred[p$pred$group_id == j, ]
          graphics::lines(z$x, z$y, type = if (is.null(p$levels)) "l" else "p", col = palette[j],
                          lwd = 2, pch = 18)
        }
        if (legend && length(p$groups) > 1L) {
          graphics::legend("topright", legend = p$groups, col = palette, lty = 1, bty = "n")
        }
      }
    }
  }
  if (gg) {
    return(chart + ggplot2::geom_point(data = points, ggplot2::aes(x = .data$x, y = .data$y),
      size = size * 2, shape = pch, colour = col, fill = bg))
  }
  graphics::points(points$x, points$y, pch = pch, cex = size, col = col, bg = bg)
  if (kind == "qqnorm") return(invisible(p[c("x","y")]))
  invisible(NULL)
}
