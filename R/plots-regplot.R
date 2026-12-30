#' @rdname regplot
#' @method regplot brma
#' @order 2
regplot.brma <- function(x, mod = NULL, pred = TRUE, ci = TRUE, pi = FALSE, si = FALSE,
                         level = 95, at = NULL, digits = 2,
                         transf = NULL, atransf = NULL, targs = NULL,
                         refline = NULL, psize = NULL, plim = c(.5, 3), by = NULL, legend = TRUE,
                         xlab = NULL, ylab = NULL, xlim = NULL, ylim = NULL, sampling_bias = TRUE,
                         sei = NULL, max_samples = 10000, plot_type = "base", as_data = FALSE, ...) {
  .chart_live(x, "regplot", match.call(expand.dots = FALSE), environment(), list(...))
}

# Resolve the grouping variable from the model terms, never from a
# coefficient label. A moderator repeated in both predictors counts once.
# Model and estimand in `.chart_regplot()`.
.regplot_partner <- function(a, mod) {
  designs <- c(list(a$design, a$scale), lapply(a$component_scale$roots, "[[", "design"))
  candidates <- unlist(lapply(designs, function(d) {
    if (is.null(d$formula)) return(NULL)
    terms <- stats::terms(d$formula)
    factors <- attr(terms, "factors")
    if (!length(factors)) return(NULL)
    variables <- as.list(attr(terms, "variables"))[-1L]
    unlist(lapply(which(attr(terms, "order") == 2L), function(j) {
      pair <- unlist(lapply(variables[factors[,j] > 0], all.vars), use.names = FALSE)
      if (length(pair)==2L && mod %in% pair) setdiff(pair, mod)
    }), use.names = FALSE)
  }), use.names = FALSE)
  if (mod %in% c("sei","vi")) candidates <- setdiff(candidates, c("sei","vi"))
  candidates <- unique(candidates)
  if (length(candidates) > 1L) .invalid("Specify by for a moderator with several interaction partners.")
  if (length(candidates)) candidates[1L]
}

# A prediction grid is a reference design. Fix nuisance moderators at their
# training means or reference levels and vary only the displayed predictors.
# MODEL AND ESTIMAND: ask the maintainer before changing them, and record the decision in
# BayesToolsVerse (.agents/decisions/). The computation may change if it still returns the
# same quantities.
#' Regression predictions at moderator settings
#'
#' Computes the line, credible limits and predictive bands for `regplot.brma()`.
#'
#' @section Model and estimand of regression bands:
#' For design point \eqn{x} and reference SE \eqn{s} let \eqn{m_d=x^T\beta_d}
#' plus any requested signed PET or PEESE offset at posterior draw \eqn{d}.
#' The line summarizes \eqn{m_d}. A new true effect has law \eqn{N(m_d,t_d^2)}.
#' A sampling band adds variance \eqn{s^2} and optional reporting selection.
#' For counts this sampling band is a descriptive normal approximation.
#'
#' @section Derivation:
#' 1. Vary `mod` and optionally `by`. Numeric groups use the mean and
#'    one SD on either side when variable. Hold other numeric variables
#'    at their means and factors at their first levels. Use the SE or
#'    square root of the variance on a precision axis, otherwise the
#'    override, design precision or median observed SE, in that order.
#' 2. Pass the fit and `newdata` to `BayesTools::bt_formula_at()`.
#'    Add the signed slopes times `reference` or its square. Average
#'    `mu` across draws. Use empirical quantiles for categorical settings
#'    and `.chart_hd()` for continuous credible bands.
#' 3. Evaluate marginal SDs at those same rows. Pass `mu` and `tau` to
#'    `.chart_conditioned()` with zero SE for true effects. Only sampling
#'    bands add `reference` and reporting weights. A retained cluster
#'    puts its SD outside the reporting normalizer.
#' 4. Transform the mean and endpoints separately. Order each pair.
#'    Default point sizes linearly map inverse sampling variances into
#'    `plim`, giving zero-SE observations priority if present.
#'
#' @section What must not change:
#' Keep precision predictors synchronized. A credible band summarizes
#' location uncertainty alone. Predictive bands average CDFs before inversion.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' * `tests/testthat/test-plots.R`
#' * `tests/testthat/test-plotting-core-migration.R`
#'
#' @param object Fitted analysis.
#' @param mod,at,by Grid definition.
#' @param pred,ci,pi,si,level Requested bands and coverage.
#' @param digits,transf,atransf,targs Output controls.
#' @param refline,psize,plim,legend,xlab,ylab,xlim,ylim Display settings.
#' @param sampling_bias,sei Bias and reference error.
#' @param max_samples Draw limit.
#' @return Study points, fitted line and interval coordinates.
#' @noRd
.chart_regplot <- function(object, mod = NULL, pred = TRUE, ci = TRUE, pi = FALSE, si = FALSE,
                           level = 95, at = NULL, digits = 2,
                           transf = NULL, atransf = NULL, targs = NULL,
                           refline = NULL, psize = NULL, plim = c(.5, 3), by = NULL, legend = TRUE,
                           xlab = NULL, ylab = NULL, xlim = NULL, ylim = NULL, sampling_bias = TRUE,
                           sei = NULL, max_samples = 10000) {
  a <- .analysis(object)
  for (key in c("pred","ci","pi","si","legend","sampling_bias")) .plot_flag(get(key), key)
  .chart_number(digits, "digits", 0, 15)
  .plot_require(digits == floor(digits), "Supply a whole number for digits.")
  probs <- .chart_probs(level)
  variables <- unique(c(a$design$variables, .chart_scale_variables(a)))
  .plot_require(length(variables) > 0L, "A regression plot requires a moderator.")
  if (is.null(mod)) {
    if (length(variables) != 1L) .invalid("Specify mod when several moderators are present.")
    mod <- variables[1L]
  }
  if (is.numeric(mod) && length(mod) == 1L && mod %in% seq_along(variables)) mod <- variables[mod]
  .plot_choice(mod, variables, "mod")
  if (is.null(by)) by <- .regplot_partner(a, mod)
  if (!is.null(by)) .plot_choice(by, setdiff(variables, mod), "by")
  d <- a$raw_data
  if (length(a$plot_data$conflicts)) {
    .invalid(sprintf("The regression grid needs one value per predictor. Rename distinct columns sharing the name %s.",
                     paste(a$plot_data$conflicts, collapse = ", ")))
  }
  for (id in names(a$plot_data$values)) d[[id]] <- a$plot_data$values[[id]]
  for (id in intersect(c("sei", "vi"), variables)) {
    expected <- if (id == "sei") a$se else a$se^2
    if (!is.numeric(d[[id]]) || !isTRUE(all.equal(as.numeric(d[[id]]), expected, tolerance = 1e-12))) {
      .invalid(sprintf("Regression plots use '%s' for sampling precision. Rename the unrelated predictor.", id))
    }
  }
  levels_of <- function(key) {
    for (design in c(list(a$design, a$scale), lapply(a$component_scale$roots, "[[", "design"))) {
      if (!is.null(design$levels[[key]])) return(design$levels[[key]])
    }
    NULL
  }
  groups <- "All"
  observed <- rep(1L, nrow(d))
  if (!is.null(by)) {
    settings <- levels_of(by)
    if (is.null(settings)) {
      v <- d[[by]]
      center <- mean(v)
      width <- stats::sd(v)
      if (!is.finite(width) || width == 0) {
        settings <- center
        groups <- paste0(by, ": ", format(round(center, digits), trim = TRUE))
      } else {
        settings <- center + c(-1,0,1) * width
        groups <- paste0(by, ": ", c("Mean - 1 SD","Mean","Mean + 1 SD"))
        observed <- findInterval(v, center + c(-.5,.5) * width, left.open = TRUE) + 1L
      }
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
  .plot_require(length(x) > 0L && (!categorical || !anyDuplicated(x)) && all(is.finite(observed_x)),
                "Invalid moderator grid.")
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
  precision_axes <- intersect(c(mod, by), c("sei", "vi"))
  if (length(precision_axes) > 1L || (length(precision_axes) && !is.null(sei))) {
    .invalid("A plotted standard error or variance determines precision. Supply only one source.")
  }
  if (!is.null(sei)) .chart_number(sei, "sei", 0)
  reference <- if (length(precision_axes)) {
    if (precision_axes == "vi") {
      .plot_require(all(newdata$vi >= 0), "Variance grid values must be nonnegative.")
      sqrt(newdata$vi)
    } else newdata$sei
  } else if (!is.null(sei)) rep(sei, nrow(newdata)) else if ("sei" %in% variables) {
    newdata$sei
  } else if ("vi" %in% variables) sqrt(newdata$vi) else rep(stats::median(a$se), nrow(newdata))
  .plot_require(is.numeric(reference) && all(is.finite(reference) & reference >= 0),
                "The moderator grid needs finite nonnegative standard errors.")
  if ("sei" %in% variables) newdata$sei <- reference
  if ("vi" %in% variables) newdata$vi <- reference^2
  draw <- .chart_rows(nrow(a$draws), max_samples)
  mu <- BayesTools::bt_formula_at(a$fit, newdata)[draw, , drop = FALSE]
  mu <- mu + outer(.chart_slope(a, draw, "PET", sampling_bias), reference) +
    outer(.chart_slope(a, draw, "PEESE", sampling_bias), reference^2)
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
                  min(plim) >= 0 && diff(plim) > 0, "Supply two increasing nonnegative point-size limits.")
    precision <- if (any(a$se == 0)) as.numeric(a$se == 0) else (min(a$se) / a$se)^2
    delta <- diff(range(precision))
    psize <- if (delta == 0) rep(plim[1L], nrow(d)) else plim[1L] + diff(plim) * (precision - min(precision)) / delta
  }
  .plot_require(is.numeric(psize) && length(psize) %in% c(1L, nrow(d)) &&
                  all(is.finite(psize) & psize >= 0), "Supply a nonnegative point size per estimate.")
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
  predict_band <- function(sampling) {
    selected <- .chart_event(a, draw, sampling_bias && sampling)
    if (!is.null(selected) && any(reference == 0)) {
      .invalid("Selected sampling intervals require positive standard errors.")
    }
    context <- NULL
    inside <- tau
    if (!is.null(selected) && .z_retained(a)) {
      raw <- .tau_draws(a, newdata)[draw, , drop = FALSE]
      context <- raw * sqrt(.between_share(a, a$draws)[draw])
      inside <- raw * sqrt(.within_share(a, a$draws)[draw])
    }
    bounds <- vapply(seq_len(ncol(mu)), function(j) {
      .chart_conditioned(probs, mu[,j], inside[,j], if (sampling) reference[j] else 0,
                         NULL, selected, if (!is.null(context)) context[,j])
    }, numeric(2L))
    interval(bounds)
  }
  predictive <- if (pi) predict_band(FALSE)
  sampling <- if (si) predict_band(TRUE)
  xlim_explicit <- !is.null(xlim)
  ylim_explicit <- !is.null(ylim)
  if (categorical && is.null(xlim)) xlim <- range(position, observed_x) + c(-.5, .5)
  xlim <- .chart_range(c(position, observed_x), xlim)
  ylim <- .chart_range(c(points$y, mid, credible$lower, credible$upper, predictive$lower, predictive$upper,
                         sampling$lower, sampling$upper), ylim)
  ref <- if (!is.null(refline)) data.frame(x = xlim, y = .chart_number(refline, "refline"))
  out <- list(points = points, pred = if (pred) predictions, ci = credible, pi = predictive, si = sampling,
              refline = ref, xlim = xlim, ylim = ylim,
              xlim_explicit = xlim_explicit, ylim_explicit = ylim_explicit, xlab = .chart_or(xlab, mod),
              ylab = .chart_or(ylab, "Observed Effect Size"), mod_type = if (categorical) "categorical" else "continuous",
              mod_name = mod, by_name = by, by_type = if (!is.null(by)) {
                if (is.null(levels_of(by))) "continuous" else "categorical"
              }, groups = groups, levels = labels, sei = if (length(unique(reference)) == 1L) reference[1L] else reference,
              legend = legend)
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

