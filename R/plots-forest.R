.forest_limits <- function(k, row, rows, style, top) {
  .chart_number(row, "summary row")
  .chart_number(top, "top", 0)
  if (is.null(rows)) rows <- rev(seq_len(k))
  if (length(rows) == 1L) rows <- rows - seq_len(k) + 1L
  .plot_require(is.numeric(rows) && length(rows) == k && !anyDuplicated(rows) && all(is.finite(rows)),
                "Specify one initial row or distinct row positions for every study.")
  lower <- row - switch(style, line = 1, dist = 3, 2)
  c(min(lower, rows - 1), max(row + 1, rows + top))
}

# The display convolution leaves reported quantiles untouched. Its exact CDF
# gives the mass in every plotting interval, including narrow components
# and point masses blurred by the plotting bandwidth.
# MODEL AND ESTIMAND: ask the maintainer before changing them, and record the decision in
# BayesToolsVerse (.agents/decisions/). The computation may change if it still returns the
# same quantities.
#' Forest predictive density and output scale
#'
#' Prepares a smoothed density for `.chart_forest()` and maps it to display units.
#'
#' @section Model and estimand of the forest density:
#' Draw \eqn{d} predicts \eqn{Y\sim N(\mu_d,\tau_d^2)} including point laws.
#' The display is the density of \eqn{Y+hZ}, with independent \eqn{Z\sim N(0,1)}.
#' Numerical interval limits belong to \eqn{Y}.
#'
#' @section Derivation:
#' 1. Total variance gives `sd` squared as
#'    \eqn{\overline{\tau^2}+\overline{(\mu-\bar\mu)^2}}. For positive
#'    interquartile range use \eqn{h=0.9\min(\mathrm{sd},\mathrm{IQR}/1.34)n^{-1/5}}.
#'    Otherwise use `sd` alone in place of the minimum. Zero total spread
#'    gives no density.
#' 2. Convolution adds \eqn{h^2} to each variance. For `spread` \eqn{s_d} this gives
#'    \deqn{f(x)=n^{-1}\sum_d\phi((x-\mu_d)/s_d)/s_d,\qquad F(x)=n^{-1}\sum_d\Phi((x-\mu_d)/s_d).}
#'    Refine intervals where trapezoid area differs from the CDF increment.
#' 3. For \eqn{u=g(x)} preserve \eqn{f_U(u)\,du=f(x)\,dx}. Divide by `jac`,
#'    respectively \eqn{1,u,1-u^2,u(1-u),\phi(x)} for identity,
#'    exponential, hyperbolic tangent, logistic and normal CDF.
#'
#' @section What must not change:
#' Keep both the unsmoothed endpoints and the density Jacobian. A label
#' map changes neither. An arbitrary callback has no supplied Jacobian.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' * `tests/testthat/test-plots.R`
#' * `tests/testthat/test-plotting-core-migration.R`
#'
#' @param mu,tau Predictive means and SDs.
#' @param interval Unsmoothed endpoints.
#' @param level Interval coverage in percent.
#' @return Density grid and interval metadata or NULL.
#' @noRd
.forest_mixture <- function(mu, tau, interval, level) {
  n <- length(mu)
  sd <- sqrt(mean(tau^2 + (mu - mean(mu))^2))
  if (sd == 0) return(NULL)
  iqr <- diff(.chart_quantile(c(.25,.75), mu, tau))
  width <- .9 * (if (iqr > 0) min(sd, iqr / 1.34) else sd) * n^(-.2)
  spread <- sqrt(tau^2 + width^2)
  limits <- .chart_quantile(c(.0005, .9995), mu, spread)
  at <- function(x) {
    y <- vapply(x, function(t) mean(stats::dnorm(t, mu, spread)), 0)
    p <- vapply(x, function(t) mean(stats::pnorm(t, mu, spread)), 0)
    data.frame(x = x, y = y, p = p)
  }
  grid <- at(seq(limits[1L], limits[2L], length.out = 512L))
  repeat {
    m <- nrow(grid)
    area <- diff(grid$x) * (grid$y[-1L] + grid$y[-m]) / 2
    error <- abs(area - diff(grid$p))
    if (sum(error) < .00075) break
    if (m >= 2049L) .plot_error("The predictive density needs a finer grid to preserve its probability mass.")
    refine <- order(error, decreasing = TRUE)
    count <- which(cumsum(error[refine]) >= .9 * sum(error))[1L]
    i <- refine[seq_len(min(count, 2049L - m))]
    grid <- rbind(grid, at((grid$x[i] + grid$x[i + 1L]) / 2))
    grid <- grid[order(grid$x), ]
  }
  list(x = grid$x, density = grid$y, pi.lb = interval[1L], pi.ub = interval[2L], level = level)
}

.forest_styles <- c("line", "bar", "polygon", "shade", "dist")

# Label transforms in a portable record are either named operations or
# a table evaluated at the actual ticks and annotation coordinates. Arbitrary
# R callbacks are accepted by the metafor adapter but never serialized here.
.forest_axes <- list(identity = identity, exp = exp, tanh = tanh, plogis = stats::plogis,
                     pnorm = stats::pnorm)

.forest_axis <- function(fun, targs = NULL) {
  if (is.null(fun)) return("identity")
  .plot_require(is.function(fun), "Use a function for the forest axis transformation.")
  if (is.null(targs)) {
    for (name in names(.forest_axes)) if (identical(fun, .forest_axes[[name]])) return(name)
  }
  "lookup"
}

.forest_labels <- function(p, fun, targs) {
  ticks <- p$forest_args$at
  .plot_require(is.numeric(ticks) && length(ticks) > 0L && all(is.finite(ticks)),
                "Supply explicit ticks with 'at' to detach a custom forest axis transformation.")
  a <- p$addpoly_args
  x <- unique(c(ticks, p$forest_args$alim, p$studies$yi, p$studies$ci.lb, p$studies$ci.ub,
                a$x, a$ci.lb, a$ci.ub, a$pi.lb, a$pi.ub))
  value <- vapply(x, function(y) {
    estimate <- if (is.null(targs)) fun(y) else fun(y, targs)
    .chart_number(estimate, "forest label")
  }, 0)
  data.frame(x = unname(x), value = unname(value))
}

.forest_formatter <- function(p) {
  if (p$axis != "lookup") return(.forest_axes[[p$axis]])
  labels <- p$axis_labels
  function(x) {
    i <- match(x, labels$x)
    .plot_require(all(is.na(x) | !is.na(i)), "Reprepare the custom forest labels for these ticks.")
    labels$value[i]
  }
}

.forest_shared <- function(overlay, args) {
  keys <- intersect(names(args), c("annotate", "digits", "width", "transf", "atransf", "targs",
                                   "efac", "col", "lty", "fonts", "cex", "lwd"))
  overlay[keys] <- args[keys]
  overlay
}

.forest_options <- function(dots) {
  if (!length(dots)) return(invisible(NULL))
  .plot_require(!is.null(names(dots)) && !anyDuplicated(names(dots)) &&
                all(nzchar(names(dots))), "Supply each forest option once by name.")
  locked <- c("x", "vi", "sei", "ci.lb", "ci.ub", "pi.lb", "pi.ub", "level", "preddist",
              "bias_adjusted", "conditional", "newdata", "as_data")
  .plot_require(!any(names(dots) %in% locked), "The fitted analysis supplies the forest values and intervals.")
}

# Forest coordinate transformations change the actual horizontal units.
# Keep the study SEs on their fitted scale for weighting, and explicitly
# project the estimated effects and the already computed interval endpoints.
# Model and estimand in `.forest_mixture()`.
.forest_transform <- function(p, fun, targs) {
  key <- .forest_axis(fun, targs)
  convert <- function(x) {
    vapply(unname(x), function(value) {
      y <- if (is.null(targs)) fun(value) else fun(value, targs)
      .chart_number(y, "transformed forest value")
    }, 0)
  }
  interval <- function(d, prefix) {
    lower <- paste0(prefix, ".lb")
    upper <- paste0(prefix, ".ub")
    if (all(is.na(d[[lower]]))) return(d)
    lo <- convert(d[[lower]])
    hi <- convert(d[[upper]])
    d[[lower]] <- pmin(lo, hi)
    d[[upper]] <- pmax(lo, hi)
    d
  }
  studies <- interval(p$studies,"ci")
  studies$yi <- convert(studies$yi)
  p$studies <- studies
  p$forest_args$x <- studies$yi
  p$forest_args$ci.lb <- studies$ci.lb
  p$forest_args$ci.ub <- studies$ci.ub
  for (field in c("pooled", "prediction")) {
    row <- p[[field]]
    if (is.null(row)) next
    row$estimate <- convert(row$estimate)
    p[[field]] <- interval(interval(row,"ci"),"pi")
  }
  summary <- .chart_or(p$prediction, p$pooled)
  overlay <- p$addpoly_args
  overlay$x <- summary$estimate
  overlay$ci.lb <- summary$ci.lb
  overlay$ci.ub <- summary$ci.ub
  if (p$addpred) {
    overlay$pi.lb <- summary$pi.lb
    overlay$pi.ub <- summary$pi.ub
    d <- overlay$preddist
    if (!is.null(d)) {
      # A distribution on the new scale requires its density Jacobian.
      # For user callbacks only the interval styles have a defined map.
      if (key == "lookup") {
        .plot_require(!overlay$predstyle %in% c("dist", "shade"),
                      "Use a named transformation or choose a prediction interval without a density.")
        d <- NULL
      } else {
        x <- convert(d$x)
        jac <- switch(key, identity = rep(1,length(x)), exp = x, tanh = 1 - x^2,
                      plogis = x * (1-x), pnorm = stats::dnorm(d$x))
        .plot_require(all(is.finite(jac) & jac > 0) && all(diff(x) > 0),
                      "The prediction density cannot be resolved on this scale. Use atransf instead.")
        d$x <- x
        d$density <- d$density / jac
        d$pi.lb <- summary$pi.lb
        d$pi.ub <- summary$pi.ub
      }
      overlay$preddist <- d
    }
  }
  p$addpoly_args <- overlay
  p$transformation <- if (key == "lookup") "custom" else key
  p
}

# Detach both the study intervals and the pooled overlay. The optional
# metafor renderer receives explicit limits so it does not refit the model.
# MODEL AND ESTIMAND: ask the maintainer before changing them, and record the decision in
# BayesToolsVerse (.agents/decisions/). The computation may change if it still returns the
# same quantities.
#' Observed intervals and forest overlays
#'
#' Supplies the study and summary rows for both forest backends.
#'
#' @section Model and estimand of forest intervals:
#' Use \eqn{Y_i\sim N(\theta_i,s_i^2)} as the study reference, descriptive
#' for count estimates. For posterior draw \eqn{d} let \eqn{m_d} be the pooled
#' or single-design location. Summarize \eqn{m_d} and optionally a new
#' true effect \eqn{T_d\sim N(m_d,t_d^2)}.
#'
#' @section Derivation:
#' 1. With tail probability \eqn{p=(1-\mathrm{level}/100)/2} the pivot
#'    \eqn{(Y_i-\theta_i)/s_i} gives `studies` limits \eqn{y_i\pm\Phi^{-1}(1-p)s_i}.
#' 2. Use `pooled_effect.brma()` or terms at `newdata`. Compute the mean
#'    and empirical quantiles of `mu`. Pair it with `tau` from the pooled
#'    mixture or the new design SD, applying the same inclusion mask.
#' 3. `.chart_quantile()` inverts the mixture at \eqn{p,1-p} without sampling
#'    error. `.forest_mixture()` supplies the optional density. Transform
#'    estimates and endpoints after summarizing and reorder the endpoint pair.
#'
#' @section What must not change:
#' Study SEs retain their original units and case powers do not rescale them.
#' Keep the single-row prediction distinct from the pooled summary.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' * `tests/testthat/test-plots.R`
#' * `tests/testthat/test-plotting-core-migration.R`
#' * `tests/testthat/test-estimates.R`
#'
#' @param object Fitted analysis.
#' @param level Coverage.
#' @param addpred,newdata Prediction request and row.
#' @param bias_adjusted,conditional Bias and inclusion choices.
#' @param addfit,predstyle,mlab,row Overlay controls.
#' @param transf,atransf,targs Coordinate or label map and arguments.
#' @param slab,ylim,xlim,ilab,ilab.lab,ilab.xpos,ilab.pos,header,alim,at,top,rows,cex Study layout.
#' @param predlim,border,constarea Density display controls.
#' @return Study table and summary overlays.
#' @noRd
.chart_forest <- function(object, level = 95, addpred = FALSE, newdata = NULL, bias_adjusted = TRUE,
                          conditional = FALSE, addfit = TRUE, predstyle = "line", mlab = NULL,
                          row = -1, transf = NULL, atransf = NULL, targs = NULL, slab = NULL, ylim = NULL, xlim = NULL,
                          ilab = NULL, ilab.lab = NULL, ilab.xpos = NULL, ilab.pos = NULL,
                          header = NULL, alim = NULL, at = NULL, top = 3, rows = NULL, cex = NULL,
                          predlim = NULL, border = NULL, constarea = NULL) {
  a <- .analysis(object)
  .plot_flag(addpred, "addpred")
  .plot_flag(addfit, "addfit")
  if (!is.null(transf) && !is.null(atransf)) .invalid("Choose either transf or atransf.")
  if (is.null(transf) && is.null(atransf) && !is.null(targs)) .invalid("Supply a forest transformation with targs.")
  axis <- .forest_axis(atransf, targs)
  if (!is.null(newdata) && !addpred) .invalid("Specify addpred = TRUE when using newdata.")
  if (addpred && !addfit) .invalid("A prediction interval requires a summary row.")
  .plot_choice(predstyle, .forest_styles, "predstyle")
  if (!addpred && predstyle != "line") .invalid("Prediction styles require 'addpred = TRUE'.")
  .chart_number(level, "level")
  if (level > 0 && level < 1) level <- level * 100
  probs <- .chart_probs(level)
  k <- length(a$y)
  z <- -stats::qnorm(probs[1L])
  labels <- .chart_or(slab, a$slab)
  if (is.null(labels)) labels <- seq_len(k)
  .plot_require(length(labels) == k, "Use one label per estimate.")
  studies <- data.frame(yi = a$y, sei = a$se, vi = a$se^2,
                        ci.lb = a$y - z * a$se, ci.ub = a$y + z * a$se, slab = as.character(labels))
  if (!is.null(a$weights)) studies$likelihood_weight <- a$weights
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
      newdata <- .prediction_data(newdata)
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
  limits <- .forest_limits(k, row, rows, predstyle, top)
  if (!is.null(ylim)) limits <- .chart_range(NULL, ylim)
  if (!is.null(xlim)) .chart_range(NULL, xlim)
  if (is.data.frame(ilab)) ilab <- as.matrix(ilab)
  if (!is.null(ilab)) {
    if (is.atomic(ilab) && is.null(dim(ilab))) ilab <- matrix(ilab, ncol = 1L)
    .plot_require(is.matrix(ilab) && nrow(ilab) == k && ncol(ilab) > 0 &&
                  (is.null(ilab.lab) || length(ilab.lab) == ncol(ilab)) &&
                  (is.null(ilab.xpos) || (is.numeric(ilab.xpos) && length(ilab.xpos) == ncol(ilab) &&
                    all(is.finite(ilab.xpos)))) && (is.null(ilab.pos) ||
                    (length(ilab.pos) %in% c(1L,ncol(ilab)) && all(ilab.pos %in% 1:4))),
                  "Match study annotations to the rows and columns of ilab.")
  } else if (!is.null(ilab.lab) || !is.null(ilab.xpos) || !is.null(ilab.pos)) {
    .invalid("Supply ilab for study annotations.")
  }
  extras <- list(ilab = ilab, ilab.lab = ilab.lab, ilab.xpos = ilab.xpos, ilab.pos = ilab.pos,
                 header = header, alim = alim, at = at, top = top, rows = rows, cex = cex, xlim = xlim)
  forest_args <- c(list(x = a$y, sei = a$se, ci.lb = studies$ci.lb, ci.ub = studies$ci.ub,
                        slab = studies$slab, level = level, ylim = limits), Filter(Negate(is.null), extras))
  overlay <- list(x = summary$estimate, ci.lb = summary$ci.lb, ci.ub = summary$ci.ub,
                  rows = row, level = level, mlab = label)
  if (addpred) {
    overlay$pi.lb <- summary$pi.lb
    overlay$pi.ub <- summary$pi.ub
    overlay$predstyle <- predstyle
    overlay$preddist <- .forest_mixture(mu, tau, interval, level)
  }
  overlay$predlim <- predlim
  overlay$border <- border
  overlay$constarea <- constarea
  out <- list(studies = studies, pooled = pooled, prediction = prediction, forest_args = forest_args,
              addpoly_args = .forest_shared(overlay, forest_args), measure = a$measure, level = level,
              addpred = addpred, bias_adjusted = bias_adjusted, conditional = conditional,
              default_ylim = is.null(ylim), plot_defaults = list(addfit = addfit), axis = axis)
  if (axis == "lookup") out$axis_labels <- .forest_labels(out, atransf, targs)
  if (!is.null(transf)) out <- .forest_transform(out, transf, targs)
  out
}

.validate_forest <- function(p) {
  .plot_require(is.data.frame(p$studies) && nrow(p$studies) > 0L &&
                  all(c("yi","sei","vi","ci.lb","ci.ub","slab") %in% names(p$studies)) &&
                  is.list(p$forest_args) && is.list(p$addpoly_args) &&
                  identical(as.numeric(p$studies$yi), as.numeric(p$forest_args$x)) &&
                  identical(p$studies$sei, p$forest_args$sei) &&
                  identical(p$studies$ci.lb, p$forest_args$ci.lb) &&
                  identical(p$studies$ci.ub, p$forest_args$ci.ub) &&
                  all(is.finite(p$studies$yi) & is.finite(p$studies$sei) & p$studies$sei >= 0) &&
                  all(p$studies$ci.lb <= p$studies$yi & p$studies$yi <= p$studies$ci.ub),
                "Invalid forest plot data.")
  .plot_choice(p$axis, c(names(.forest_axes), "lookup"), "axis")
  if (p$axis == "lookup") {
    tab <- p$axis_labels
    .plot_require(is.data.frame(tab) && is.numeric(tab$x) && !anyDuplicated(tab$x) &&
                  is.numeric(tab$value) && all(is.finite(tab$x)) && all(is.finite(tab$value)) &&
                  all(p$forest_args$at %in% tab$x), "Invalid custom forest label table.")
  }
  if (!is.null(p$studies$likelihood_weight)) {
    weight <- p$studies$likelihood_weight
    .plot_require(is.numeric(weight) && all(is.finite(weight) & weight > 0),
                  "Invalid forest likelihood weights.")
  }
  .plot_flag(p$addpred, "addpred")
  .plot_flag(p$plot_defaults$addfit, "addfit")
  .plot_require(identical(p$forest_args$slab, p$studies$slab) && !anyNA(p$studies$slab) &&
                is.character(p$studies$slab) && is.character(p$addpoly_args$mlab) &&
                length(p$addpoly_args$mlab) == 1L && !is.na(p$addpoly_args$mlab),
                "Invalid forest labels.")
  .chart_number(p$addpoly_args$rows, "row")
  if (p$addpred) {
    .plot_choice(p$addpoly_args$predstyle, .forest_styles, "predstyle")
    d <- p$addpoly_args$preddist
    if (!is.null(d)) {
      .plot_require(is.numeric(d$x) && length(d$x) > 1L && all(is.finite(d$x)) &&
                    all(diff(d$x) > 0) && is.numeric(d$density) && length(d$density) == length(d$x) &&
                    all(is.finite(d$density) & d$density >= 0) &&
                    identical(d$pi.lb, p$prediction$pi.lb) && identical(d$pi.ub, p$prediction$pi.ub),
                    "Invalid forest prediction density.")
    } else if (p$addpoly_args$predstyle %in% c("shade","dist")) {
      .plot_error("A point prediction has no continuous density. Choose a line or bar.")
    }
  }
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

#' @rdname as_metafor_forest
#' @method as_metafor_forest brma
#' @order 2
as_metafor_forest.brma <- function(x, level = 95, addpred = FALSE, newdata = NULL,
                                   bias_adjusted = TRUE, conditional = FALSE, ...) {
  opts <- list(...)
  .forest_options(opts)
  # This is the R adapter. Retain the caller's arbitrary metafor callbacks
  # here, separately from the numerical record produced by prepare_plot().
  take <- intersect(names(opts), setdiff(names(formals(.chart_forest)), c("object","transf","atransf","targs")))
  if (addpred && !"predstyle" %in% take) opts$predstyle <- "bar"
  if (addpred) take <- union(take, "predstyle")
  panel <- do.call(prepare_plot, c(list(x, "forest", level = level, addpred = addpred, newdata = newdata,
    bias_adjusted = bias_adjusted, conditional = conditional), opts[take]), quote = TRUE)
  out <- panel$payload
  attr(out$forest_args$x, "measure") <- out$measure
  attr(out$forest_args$x, "slab") <- out$studies$slab
  extras <- setdiff(names(opts), take)
  out$forest_args[extras] <- opts[extras]
  out$addpoly_args <- .forest_shared(out$addpoly_args, out$forest_args)
  if (!panel$payload$plot_defaults$addfit && out$default_ylim) out$forest_args$ylim <- NULL
  structure(out, class = c("metafor_forest.brma","list"))
}

#' @name forest
#' @title Forest plots for fitted meta-analyses
#'
#' @description Draw observed estimates and intervals with a pooled or
#' row-specific posterior summary. Call `metafor::forest()` on the fit or on a
#' result of [as_metafor_forest()].
#'
#' @details A forest prediction density smooths the mixture of Gaussian
#' components with a common normal kernel, including point components. The
#' numerical interval endpoints come from the unsmoothed mixture. Both pooled and
#' one-row predictions use this deterministic display procedure.
#'
#' Use \code{prepare_plot(fit, "forest", addpred = TRUE)} for a portable record.
#' The study table retains the original SEs and any likelihood weights.
#' \code{transf} projects estimates and interval endpoints during preparation.
#' For \code{exp}, \code{tanh}, \code{plogis} and \code{pnorm} the predictive
#' density also includes the change of variables. For other coordinate transforms
#' use an interval style without a density. \code{atransf} changes labels only.
#' Provide explicit ticks in \code{at} for custom label callbacks. The record
#' retains a lookup table so the callback can be discarded. Use [draw_plot()] on
#' the portable record for either backend. [as_metafor_forest()] keeps R
#' callbacks.
#'
#' A prediction interval requires a summary row. Supply `addpred = TRUE` when
#' using `newdata`. The center, credible limits and predictive limits then use
#' the same single prediction row. Without that row the summary uses
#' [pooled_effect()]. The center is the posterior mean location. The credible
#' interval uses equal-tailed quantiles of that location. The predictive
#' interval uses the distribution of a new true effect. When conditioning on
#' inclusion, the location and heterogeneity draws are both selected by the
#' location event. Study intervals use normal quantiles and the reported
#' sampling SEs, regardless of case weights.
#'
#' @param x A fitted model or a `metafor_forest.brma` object.
#'
#' @param addfit Show the summary overlay.
#'
#' @param addpred Include a prediction interval for a new true effect.
#'
#' @param newdata Optional single prediction row. The default uses the pooled
#' effect.
#'
#' @param predstyle Choose `"line"`, `"bar"`, `"polygon"`, `"shade"` or `"dist"`.
#' Non-line styles require `addpred = TRUE`. Shading and density require a
#' nondegenerate predictive distribution.
#'
#' @param mlab Label for the summary row.
#'
#' @param row Vertical position of the summary.
#'
#' @param level Interval level as a percentage strictly between zero and 100.
#'
#' @param bias_adjusted Remove PET or PEESE shifts from the summary.
#'
#' @param conditional Condition the summary on effect inclusion in a model
#' average.
#'
#' @param as_data Return the computed data without drawing. For a forest plot
#' this applies numeric transformations to the panel and stores the axis
#' transformation by name or as values on supplied ticks. To obtain the R
#' callback arguments explicitly use \code{as_metafor_forest()}.
#'
#' @param predlim Prediction limits for the base metafor renderer.
#'
#' @param border Border settings for the base metafor renderer.
#'
#' @param constarea Constant-area setting for base metafor polygons.
#'
#' @param ... Named forest arguments include `rows`, `top`, `ilab`, `ilab.lab`,
#' `ilab.xpos`, `ilab.pos`, `header`, `at`, `alim` and `cex`. Use `plot_type =
#' "ggplot"` for the ggplot backend.
#'
#' @return The metafor result invisibly for base graphics, a ggplot, or a
#' `metafor_forest.brma` data record with `as_data = TRUE`.
#'
#' @seealso [as_metafor_forest()], [pooled_effect()]
#'
#' @examples
#' \dontrun{
#' if (requireNamespace("metadat", quietly = TRUE) &&
#'     requireNamespace("metafor", quietly = TRUE)) {
#'   data(dat.bcg, package = "metadat")
#'   dat <- metafor::escalc(
#'     measure = "RR",
#'     ai      = tpos,
#'     bi      = tneg,
#'     ci      = cpos,
#'     di      = cneg,
#'     data    = dat.bcg
#'   )
#'
#'   fit <- brma(yi = yi, vi = vi, data = dat, measure = "RR")
#'   metafor::forest(fit)
#'   metafor::forest(fit, addpred = TRUE, atransf = exp)
#'
#'   count_columns <- as.matrix(dat[, c("tpos", "tneg", "cpos", "cneg")])
#'   metafor::forest(
#'     fit,
#'     addpred   = TRUE,
#'     slab      = paste(dat$author, dat$year),
#'     ilab      = count_columns,
#'     ilab.lab  = c("T+", "T-", "C+", "C-"),
#'     ilab.xpos = c(-8.5, -7.5, -6.5, -5.5),
#'     xlim      = c(-10, 4),
#'     atransf   = exp
#'   )
#' }
#' }
#' @order 1
#' @rdname forest
#' @method forest brma
forest.brma <- function(x, addfit = TRUE, addpred = FALSE, newdata = NULL, predstyle = "line",
                        mlab = NULL, row = -1, level = 95, bias_adjusted = TRUE, conditional = FALSE,
                        as_data = FALSE, predlim, border, constarea, ...) {
  .plot_flag(as_data, "as_data")
  data <- as_metafor_forest.brma(x, level, addpred, newdata, bias_adjusted, conditional,
    addfit = addfit, predstyle = predstyle, mlab = mlab, row = row, ...)
  if (!missing(predlim)) data$addpoly_args$predlim <- predlim
  if (!missing(border)) data$addpoly_args$border <- border
  if (!missing(constarea)) data$addpoly_args$constarea <- constarea
  if (as_data) {
    # Preserve the metafor argument layout without retaining callbacks.
    # as_metafor_forest() remains the explicit R callback adapter.
    args <- data$forest_args
    if (!is.null(args$atransf) && !is.null(args$transf)) .invalid("Choose either transf or atransf.")
    if (!is.null(args$atransf)) {
      data$axis <- .forest_axis(args$atransf,args$targs)
      if (data$axis=="lookup") data$axis_labels <- .forest_labels(data,args$atransf,args$targs)
    }
    if (!is.null(args$transf)) data <- .forest_transform(data,args$transf,args$targs)
    for (field in c("forest_args","addpoly_args")) {
      data[[field]][c("transf","atransf","targs")] <- NULL
    }
    .plot_require(.plot_plain(unclass(data)), "The forest result contains unsupported non-data fields.")
    return(data)
  }
  forest.metafor_forest.brma(data)
}


#' @rdname forest
#' @method forest metafor_forest.brma
#' @order 2
forest.metafor_forest.brma <- function(x, addfit = TRUE, predstyle = "line", mlab = NULL, row = -1,
                                       predlim, border, constarea, ...) {
  if (missing(addfit)) addfit <- x$plot_defaults$addfit
  .plot_flag(addfit, "addfit")
  args <- x$addpoly_args
  if (!missing(row)) args$rows <- row
  if (!is.null(mlab)) args$mlab <- mlab
  if (!missing(predstyle)) {
    if (!x$addpred && predstyle != "line") .invalid("Use a forest created with 'addpred = TRUE'.")
    args$predstyle <- predstyle
  }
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
  allowed <- c("x", "sei", "ci.lb", "ci.ub", "slab", "level", "ylim", "xlim", "xlab", "ylab",
               "main", "col", "refline", "top", "rows", "cex", "digits", "ilab", "ilab.xpos", "ilab.pos",
               "ilab.lab", "header", "alim", "at", "theme")
  .plot_require(all(names(args) %in% allowed) &&
                !any(c("border", "constarea", "predlim") %in% names(overlay)),
                "Use the base renderer for additional metafor layout controls.")
  ink <- .chart_or(args$col, "#225879")
  .plot_require(length(ink) == 1L, "Specify one forest colour.")
  fitted <- p$plot_defaults$addfit
  studies <- p$studies
  studies$position <- if (length(args$rows) == 1L) args$rows - seq_len(nrow(studies)) + 1 else
    .chart_or(args$rows, rev(seq_len(nrow(studies))))
  positions <- studies$position
  labels <- args$slab
  size <- .chart_or(args$cex, 1)
  .chart_number(size, "cex", 0)
  at <- overlay$rows
  value <- .forest_formatter(p)
  digits <- .chart_or(args$digits, 3L)
  .plot_require(is.numeric(digits) && length(digits) %in% 1:3 &&
                all(is.finite(digits) & digits >= 0 & digits <= 22 & digits == floor(digits)),
                "Use one to three nonnegative integer values for digits.")
  number <- function(x) formatC(value(x), digits = digits[1L], format = "fg", flag = "#")
  tick <- function(x) formatC(value(x), digits = rep_len(digits,2L)[2L], format = "fg", flag = "#")
  interval <- function(center, lower, upper) {
    paste0(number(center), "  [", number(lower), ", ", number(upper), "]")
  }
  estimates <- interval(studies$yi, studies$ci.lb, studies$ci.ub)
  if (!is.null(args$alim)) {
    domain <- .chart_range(NULL, args$alim)
    studies$ci.lb <- pmax(studies$ci.lb, min(domain))
    studies$ci.ub <- pmin(studies$ci.ub, max(domain))
    studies <- studies[studies$ci.lb <= studies$ci.ub, , drop = FALSE]
  }
  chart <- ggplot2::ggplot() +
    ggplot2::geom_vline(xintercept = .chart_or(args$refline, 0), linetype = 2,
                        colour = "#81919C", linewidth = .4) +
    ggplot2::geom_segment(data = studies, ggplot2::aes(x = .data$ci.lb, xend = .data$ci.ub,
                           y = .data$position, yend = .data$position), colour = ink) +
    ggplot2::geom_point(data = studies, ggplot2::aes(x = .data$yi, y = .data$position),
                        colour = ink, shape = 15, size = 2.7 * size)
  heading <- max(positions) + 1
  if (!is.null(args$ilab)) {
    cols <- ncol(args$ilab)
    xpos <- args$ilab.xpos
    if (is.null(xpos)) {
      span <- range(args$ci.lb, args$ci.ub)
      xpos <- span[1L] - rev(seq_len(cols)) * max(diff(span), .1) / 5
    }
    align <- rep_len(.chart_or(args$ilab.pos, 2), cols)
    for (j in seq_len(cols)) {
      cells <- data.frame(x = xpos[j], y = positions, label = as.character(args$ilab[, j]))
      cells$label[is.na(cells$label)] <- ""
      align_j <- c(.5, 1, .5, 0)[align[j]]
      chart <- chart + ggplot2::geom_text(data = cells, mapping = ggplot2::aes(
        x = .data$x, y = .data$y, label = .data$label), hjust = align_j, size = 3 * size)
      if (!is.null(args$ilab.lab)) chart <- chart + ggplot2::annotate(
        "text", x = xpos[j], y = heading, label = args$ilab.lab[j], hjust = align_j,
        size = 3 * size, fontface = "bold")
    }
  }
  if (!is.null(args$header) && !identical(args$header, FALSE)) {
    header <- if (isTRUE(args$header)) "Study" else args$header
    .plot_require(is.character(header) && length(header) %in% 1:2, "Supply one or two headers.")
    positions <- c(positions, heading)
    labels <- c(labels, header[1L])
    estimates <- c(estimates, if (length(header) == 2L) header[2L] else paste0(p$level, "% interval"))
  }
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
      } else if (style %in% c("shade", "dist")) {
        dist <- overlay$preddist
        shape <- data.frame(x = dist$x, height = dist$density / max(dist$density))
        if (style == "shade") {
          shape$to <- c(shape$x[-1L], max(shape$x))
          chart <- chart + ggplot2::geom_rect(data = shape, mapping = ggplot2::aes(
            xmin = .data$x, xmax = .data$to, alpha = .data$height),
            ymin = y - .23, ymax = y + .23, fill = ink, colour = NA) +
            ggplot2::scale_alpha_identity()
        } else {
          shape$upper <- y + .8 * shape$height
          chart <- chart + ggplot2::geom_ribbon(data = shape, mapping = ggplot2::aes(
            x = .data$x, ymax = .data$upper), ymin = y, fill = ink, alpha = .35)
        }
        chart <- chart + ggplot2::annotate("segment", x = c(lo, hi), xend = c(lo, hi),
          y = y - .25, yend = y + .25, colour = ink, linewidth = .5)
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
  if (p$axis != "identity" || !is.null(args$at)) chart <- chart + ggplot2::scale_x_continuous(
    breaks = .chart_or(args$at, ggplot2::waiver()), labels = tick)
  axis <- .chart_or(p$transformation, p$axis)
  label <- if (axis %in% c("identity","lookup")) p$measure else paste0(axis, "(", p$measure, ")")
  use_theme <- if (!is.null(args$theme)) args$theme else theme_robma(legend_position = "none")
  out <- chart + ggplot2::scale_y_continuous(breaks = positions, labels = labels,
    sec.axis = ggplot2::dup_axis(name = NULL, breaks = positions, labels = estimates)) +
    ggplot2::coord_cartesian(xlim = args$xlim, ylim = args$ylim) +
    ggplot2::guides(x = ggplot2::guide_axis(cap = "both")) +
    ggplot2::labs(x = .chart_or(args$xlab, label), y = args$ylab, title = args$main) +
    use_theme + ggplot2::theme(
      axis.line.y = ggplot2::element_blank(),
      axis.ticks.y = ggplot2::element_blank(),
      axis.text.y.right = ggplot2::element_text(hjust = 0)
    )
  attr(out, "sec_axis") <- TRUE
  out
}

.draw_forest <- function(p, overrides) {
  .validate_forest(p)
  .forest_options(overrides)
  studies <- p$forest_args
  studies[names(overrides)] <- overrides
  overlay <- .forest_shared(p$addpoly_args, studies)
  if (isTRUE(p$default_ylim) && is.null(overrides$ylim)) {
    studies$ylim <- if (p$plot_defaults$addfit) .forest_limits(nrow(p$studies), overlay$rows,
      studies$rows, .chart_or(overlay$predstyle, "line"), .chart_or(studies$top, 3))
  }
  plot_type <- .chart_or(studies[["plot_type"]], "base")
  studies$plot_type <- NULL
  .plot_choice(plot_type, c("base","ggplot"), "plot_type")
  if (plot_type == "ggplot") {
    if (!is.null(studies$transf)) {
      .plot_require(is.null(studies$atransf), "Choose either transf or atransf.")
      p$forest_args <- studies
      p$addpoly_args <- overlay
      p <- .forest_transform(p, studies$transf, studies$targs)
      studies <- p$forest_args
      overlay <- p$addpoly_args
      studies$transf <- studies$targs <- NULL
    }
    if (!is.null(studies$atransf)) {
      p$axis <- .forest_axis(studies$atransf, studies$targs)
      if (p$axis == "lookup") {
        p$forest_args <- studies
        p$axis_labels <- .forest_labels(p, studies$atransf, studies$targs)
      }
      studies$atransf <- studies$targs <- NULL
    }
    return(.forest_gg(p, studies, overlay))
  }
  if (!requireNamespace("metafor", quietly = TRUE)) .unsupported("A forest plot without metafor")
  if (p$axis != "identity" && is.null(studies$atransf)) {
    studies$atransf <- overlay$atransf <- .forest_formatter(p)
  }
  if (!is.null(p$transformation) && is.null(studies$xlab)) {
    studies$xlab <- paste0(p$transformation, "(", p$measure, ")")
  }
  attr(studies$x, "measure") <- p$measure
  result <- do.call(metafor::forest, studies, quote = TRUE)
  if (p$plot_defaults$addfit) do.call(metafor::addpoly, overlay, quote = TRUE)
  invisible(result)
}


