# Quantity views and study labels are resolved before any summaries.
#' @title Best Linear Unbiased Predictions (BLUPs)
#'
#' @description Estimate true effects for the observed studies. The default
#' method forwards to metafor.
#'
#' @param object A fitted model.
#'
#' @param ... Arguments to the selected method.
#'
#' @return For a fitted analysis see [blup.brma()]. Other classes use the
#' result of their method.
#' @order 1
#' @rdname blup
blup <- function(object, ...) UseMethod("blup")

#' @title Random Effects
#'
#' @description Extract random-effect contributions as deviations from the fixed
#' location. The default method delegates to metafor for `rma` objects or to an
#' applicable loaded mixed-model package.
#'
#' @param object A fitted model.
#'
#' @param ... Arguments to the selected method.
#'
#' @return For a fitted analysis see [ranef.brma()]. Other classes use the
#' result of their method.
#' @order 1
#' @rdname ranef
ranef <- function(object, ...) UseMethod("ranef")

#' @rdname blup
#' @method blup default
#' @order 2
blup.default <- function(object, ...) .forward_metafor("blup", object, ...)

#' @rdname ranef
#' @method ranef default
#' @order 2
ranef.default <- function(object, ...) {
  if (inherits(object, "rma") && requireNamespace("metafor", quietly = TRUE)) {
    return(do.call(getExportedValue(asNamespace("metafor"), "ranef"),
                   c(list(object), list(...)), envir = asNamespace("metafor")))
  }
  if (inherits(object, c("merMod", "glmerMod", "lmerMod")) && isNamespaceLoaded("lme4")) {
    return(do.call(getExportedValue(asNamespace("lme4"), "ranef"),
                   c(list(object), list(...)), envir = asNamespace("lme4")))
  }
  if (isNamespaceLoaded("nlme")) {
    return(do.call(getExportedValue(asNamespace("nlme"), "ranef"),
                   c(list(object), list(...)), envir = asNamespace("nlme")))
  }
  if (isNamespaceLoaded("lme4")) {
    return(do.call(getExportedValue(asNamespace("lme4"), "ranef"),
                   c(list(object), list(...)), envir = asNamespace("lme4")))
  }
  .unsupported(paste0("ranef() for objects of class '", paste(class(object), collapse = "', '"), "'"))
}

#' @title True Effects
#'
#' @description Estimate the true effect for each observed row using [blup()].
#'
#' @param object A fitted model.
#'
#' @param ... Arguments to the selected method.
#'
#' @return For a fitted analysis see [true_effects.brma()]. Other classes
#' use the result of their method.
true_effects <- function(object, ...) UseMethod("true_effects")

#' @title Pooled Effect Size
#'
#' @description Average the fitted locations within each posterior draw.
#'
#' @param object A fitted model.
#'
#' @param ... Arguments to the selected method.
#'
#' @return For a fitted analysis see [pooled_effect.brma()]. Other classes
#' use the result of their method.
pooled_effect <- function(object, ...) UseMethod("pooled_effect")

#' @title Pooled Heterogeneity
#'
#' @description Average heterogeneity across the observed sample.
#'
#' @param object A fitted model.
#'
#' @param ... Arguments to the selected method.
#'
#' @return For a fitted analysis see [pooled_heterogeneity.brma()]. Other
#' classes use the result of their method.
pooled_heterogeneity <- function(object, ...) UseMethod("pooled_heterogeneity")

#' @title Summary of Heterogeneity
#'
#' @description Summarize absolute and relative heterogeneity.
#'
#' @param object A fitted model.
#'
#' @param ... Arguments to the selected method.
#'
#' @return For a fitted analysis see [summary_heterogeneity.brma()]. Other
#' classes use the result of their method.
summary_heterogeneity <- function(object, ...) UseMethod("summary_heterogeneity")

# Accept the same unique abbreviations as the public match.arg selectors
# and keep failures in the package condition hierarchy.
.postfit_choice <- function(value, allowed, argument) {
  if (is.character(value) && length(value) == 1L && !is.na(value)) {
    i <- pmatch(value, allowed)
    if (!is.na(i)) return(allowed[i])
  }
  .invalid(paste("Select a unique", argument, "from", paste(allowed, collapse = ", ")))
}

# Fitted values, random effects and pooled effects specialize predict().
# Accept their forwarded settings once and warn about unused public dots.
.postfit_dots <- function(dots, caller, allowed, depth = NULL, fixed = FALSE) {
  if (!length(dots)) return(list())
  keys <- names(dots)
  if (is.null(keys)) keys <- rep("", length(dots))
  if (anyDuplicated(keys[nzchar(keys)])) .invalid("Specify each argument once.")
  if (fixed && any(keys %in% c("newdata", "type", "quiet"))) {
    .invalid(paste(caller, "sets its own prediction rows, type and verbosity."))
  }
  if (!is.null(depth)) allowed <- c(allowed, "as_measure", "V_new", "conditioning_depth")
  unused <- !keys %in% allowed
  if (any(unused)) {
    labels <- ifelse(nzchar(keys), keys, "<unnamed>")
    warning(warningCondition(
      paste(caller, "ignored unused arguments", paste(sQuote(labels[unused]), collapse = ", ")),
      class = "RoBMA_unused_argument", call = NULL))
  }
  dots <- dots[!unused]
  if ("as_measure" %in% names(dots)) .flag(dots$as_measure, "as_measure")
  if (!is.null(dots$V_new)) .invalid("V_new requires explicit, sampling-dependent predictions.")
  if ("conditioning_depth" %in% names(dots)) {
    requested <- .postfit_choice(dots$conditioning_depth, c("marginal", "cluster", "estimate"), "conditioning_depth")
    if (requested != depth) .invalid(paste(caller, "requires conditioning_depth =", depth))
  }
  dots
}

.study_names <- function(a) {
  ids <- as.character(a$slab)
  if (!length(ids)) ids <- paste("Study", seq_along(a$y))
  blank <- is.na(ids) | !nzchar(ids)
  ids[blank] <- as.character(which(blank))
  make.unique(ids)
}

.estimate_family <- function(a) identical(a$family, "normal")
# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Posterior rows for effect estimates
#'
#' Selects the posterior population for fitted, pooled and random effects.
#'
#' @section Model and estimand of conditional estimates:
#' Let \eqn{(M,\theta)} have the model-averaged posterior given the fitted data.
#' For an event \eqn{A} the target law of a reported draw \eqn{h} has CDF
#' \deqn{F_A(x)=\frac{\Pr(h(M,\theta)\le x,A\mid y)}{\Pr(A\mid y)}.}
#' Unconditional estimates use the whole posterior. Location uses intercept
#' inclusion, or any location term when there is no intercept event. Heterogeneity
#' uses the common inclusion event or the union over eligible sources.
#'
#' @section Derivation:
#' 1. Read the supplied mask or the requested columns of `events`. For a union
#'    use `rowSums` greater than zero. Exclude structurally absent roots.
#' 2. The empirical numerator and denominator have the same draw count divisor.
#'    Keep the selected rows of `values` and of both mixture matrices in order.
#'
#' @section What must not change:
#' Keep joint rows intact. A sampled zero does not establish exclusion.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' * `tests/testthat/test-prediction-parity.R`
#' * `tests/testthat/test-draws.R`
#'
#' @param a Prepared analysis.
#' @param conditional Restrict to inclusion.
#' @param term Event names or a joint mask.
#' @return One logical value per posterior row.
#' @noRd
.estimate_rows <- function(a, conditional, term = "intercept") {
  if (!.flag(conditional, "conditional")) return(rep(TRUE, nrow(a$draws)))
  if (!a$averaged) .invalid("Conditional estimates require a model-averaged analysis.")
  if (is.logical(term)) {
    if (length(term) != nrow(a$draws) || anyNA(term) || !any(term)) .invalid("No sampled model satisfies this condition.")
    return(term)
  }
  if (identical(term, "intercept") && !term %in% colnames(a$events)) term <- unique(a$design$terms)
  if (identical(term, "tau")) {
    keep <- .heterogeneity_event(a)
    if (!any(keep)) .invalid("No sampled model includes heterogeneity.")
    return(keep)
  }
  if (!all(term %in% colnames(a$events))) .unsupported(paste("Conditional estimates for", term))
  events <- a$events[, term, drop = FALSE]
  if (!is.null(a$component_scale)) {
    ids <- vapply(a$component_scale$roots, function(root) root$id, "")
    for (id in intersect(ids, term)) {
      if (a$priors[[id]]$upper == 0) events[, id] <- FALSE
    }
  }
  keep <- rowSums(events) > 0L
  if (!any(keep)) .invalid("No sampled model satisfies this condition.")
  keep
}

.estimate_probs <- function(probs, allow_repeated = FALSE) {
  if (is.null(probs)) return(numeric())
  if (!is.numeric(probs) || !is.null(dim(probs)) || any(!is.finite(probs) | probs < 0 | probs > 1) ||
      (!allow_repeated && anyDuplicated(probs))) .invalid("Supply distinct, finite probabilities between zero and one.")
  probs
}

# The draws of `ranef(conditional = list(effect = , heterogeneity = ))`, or NULL
# for all of them. Other values, such as TRUE and FALSE, are errors.
# Heterogeneity is the inclusion of the reported random effect, as in
# `pooled_heterogeneity()`. 'key' is the internal name of its block.
# Model and estimand in `.estimate_rows()`.
.random_condition <- function(a, conditional, key = NULL) {
  if (!is.list(conditional) || !length(conditional) || is.null(names(conditional)) || anyDuplicated(names(conditional)) ||
      !all(names(conditional) %in% c("effect", "heterogeneity"))) {
    .invalid("State what 'ranef()' conditions on as a list, such as conditional = list(effect = TRUE, heterogeneity = TRUE).")
  }
  on <- vapply(names(conditional), function(name) .flag(conditional[[name]], name), logical(1L))
  if (!any(on)) return(NULL)
  keep <- rep(TRUE, nrow(a$draws))
  if (isTRUE(on["effect"])) keep <- keep & .estimate_rows(a, TRUE)
  if (isTRUE(on["heterogeneity"])) {
    keep <- keep & .estimate_rows(a, TRUE, if (isTRUE(key %in% names(a$mv$blocks))) .block_active(a, key) else "tau")
  }
  keep
}

# Model and estimand in `.estimate_rows()`.
.estimate_result <- function(a, values, names, component, title, probs, conditional,
                             term = "intercept", mixture = NULL) {
  keep <- .estimate_rows(a, conditional, term)
  probs <- .estimate_probs(probs)
  values <- values[keep, , drop = FALSE]
  colnames(values) <- names
  if (!is.null(mixture)) {
    mixture[c("location", "scale")] <- lapply(mixture[c("location", "scale")], function(x) {
      selected <- x[keep, , drop = FALSE]
      colnames(selected) <- names
      selected
    })
  }
  if (conditional) title <- paste("Conditional", title)
  .new_brma_samples(samples = values, chains = if (conditional) rep(1L, sum(keep)) else a$chain,
                    probs = probs, component = component, title = title, prediction_mixture = mixture)
}

# Invert the equally weighted mixture CDF, including draws with tau = 0.
# Each component quantile brackets its mixture quantile. The infimum is
# taken on the right-continuous CDF, including jumps at structural atoms.
# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Quantiles of a predictive mixture
#'
#' Inverts each predictive column for pooled summaries and interval displays.
#'
#' @section Model and estimand of predictive quantiles:
#' Draw \eqn{d} has probability \eqn{1/D} and predicts \eqn{Y=m_d+t_d Z},
#' \eqn{Z\sim N(0,1)}, with \eqn{t_d\ge0}. For \eqn{0<p<1} return
#' \eqn{Q(p)=\inf\{x:\Pr(Y\le x)\ge p\}}. Endpoints are support limits.
#'
#' @section Derivation:
#' 1. Standardize each positive-scale component. A zero scale gives one jump.
#'    \deqn{F(x)=D^{-1}\left[\sum_{t_d>0}\Phi((x-m_d)/t_d)+\sum_{t_d=0}1\{m_d\le x\}\right].}
#' 2. Below the smallest component quantile every CDF is below \eqn{p}. At the
#'    largest all reach \eqn{p}. `C_rm_mixture_intervals` brackets the inverse
#'    with these extremes of `location` plus `scale` times \eqn{\Phi^{-1}(p)}.
#'    Between jumps its derivative is \eqn{D^{-1}\sum_{t_d>0}\phi((x-m_d)/t_d)/t_d}.
#'    With atoms only, take sorted position \eqn{\lceil Dp\rceil}.
#' 3. Transform quantiles without a Jacobian or truncation. Conversion
#'    from `COR` requires each quantile in \eqn{(-1,1)}, excluding infinite
#'    limits. Otherwise `EXP` maps those limits to zero and infinity,
#'    and conversion to `COR` maps them to \eqn{-1} and \eqn{1}.
#'
#' @section What must not change:
#' Keep ties and jumps. The average of component quantiles need not invert the CDF.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' * `tests/testthat/test-maths-prediction.R`
#' * `tests/testthat/test-estimates.R`
#'
#' @param location,scale Draw by target matrices of means and SDs.
#' @param probs Tail probabilities on the CDF scale.
#' @param transform Optional effect conversion.
#' @return A target by probability matrix.
#' @noRd
.mixture_intervals <- function(location, scale, probs, transform = NULL) {
  .estimate_probs(probs)
  if (!is.matrix(location) || !is.matrix(scale) || !identical(dim(location), dim(scale)) ||
      !nrow(location) || any(!is.finite(location)) || any(!is.finite(scale) | scale < 0)) {
    .invalid("A predictive mixture requires aligned finite locations and nonnegative scales.")
  }
  storage.mode(location) <- "double"
  storage.mode(scale) <- "double"
  out <- .Call(C_rm_mixture_intervals, location, scale, as.double(probs))
  dimnames(out) <- list(colnames(location), if (length(probs)) paste0("PI_", probs))
  if (!is.null(transform)) {
    to <- if (is.null(transform$output_measure)) transform$measure else .normalize_effect_measure(transform$output_measure)
    link <- .normalize_effect_transform(transform$transform)
    if (!identical(transform$measure, to) || link != "IDENTITY") {
      fin <- is.finite(out)
      if (any(fin)) {
        out[fin] <- .effect_transform(out[fin], transform$measure, transform$output_measure, transform$transform)
      }
      if (any(!fin)) {
        if (transform$measure == "COR" && !identical(transform$measure, to)) {
          .invalid("A converted correlation must lie strictly inside (-1, 1).")
        }
        .effect_transform(0, transform$measure, transform$output_measure, transform$transform)
        neg <- out == -Inf
        pos <- out == Inf
        if (link == "EXP") {
          out[neg] <- 0
          out[pos] <- Inf
        } else if (to == "COR") {
          out[neg] <- -1
          out[pos] <- 1
        } else {
          out[neg] <- -Inf
          out[pos] <- Inf
        }
      }
    }
  }
  out
}

# Model and estimand in `pooled_effect.brma()`.
.est_effect <- function(x, a, output_measure = NULL, transform = NULL) {
  if (is.null(output_measure) && is.null(transform)) return(x)
  .effect_transform(x, a$measure, output_measure, transform)
}

.resolve_het_group <- function(a, component, grp) {
  if (is.null(component)) component <- "all"
  if (!is.character(component) || length(component) != 1L || is.na(component)) {
    .invalid("Select a single heterogeneity component.")
  }
  if (component == "all") return(names(grp))
  if (component == "tau" && length(grp) == 1L) return(names(grp))
  if (component %in% names(grp)) return(component)
  k_sel <- .component_key(a$mv, component)
  if (k_sel %in% names(grp)) return(k_sel)
  p_sel <- .parent_component_name(a$mv, component)
  if (!is.null(p_sel) && p_sel %in% names(grp)) return(p_sel)
  .invalid("Unknown heterogeneity component.")
}

# Model and estimand in `.pooled_scale()`.
.sd_components <- function(a, component) {
  if (is.null(component)) component <- "all"
  if (!is.character(component) || length(component) != 1L || is.na(component)) {
    .invalid("Select a single heterogeneity component.")
  }
  blocks <- a$mv$blocks
  if (!length(blocks)) {
    if (!is.null(a$V) && component %in% c("all", "estimate", "tau", "total")) {
      key <- if (component == "total") "total" else "estimate"
      return(setNames(list(.tau_draws(a)), key))
    }
    if (!component %in% c("tau", "total", "all")) .invalid("Unknown heterogeneity component.")
    return(list(heterogeneity = .tau_draws(a)))
  }
  sd <- .prediction_scales(a)
  if (is.list(sd)) {
    if (component == "total") return(list(total = sqrt(Reduce("+", lapply(sd, function(x) x^2)))))
    grp <- .scale_groups(a)
    parts <- lapply(grp, function(keys) {
      sqrt(Reduce("+", lapply(sd[keys], function(x) x^2)))
    })
  } else {
    if (component == "total") return(list(total = .total_sd(a, sd)))
    shares <- .mv_shares(a, a$draws)
    grp <- .scale_groups(a)
    parts <- lapply(grp, function(keys) {
      sd * sqrt(rowSums(shares[, match(keys, names(blocks)), drop = FALSE]))
    })
  }
  sel <- .resolve_het_group(a, component, parts)
  parts[sel]
}

# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Total SD at the pooled random design
#'
#' Supplies the predictive SD for `pooled_effect.brma()` and total pooled heterogeneity.
#'
#' @section Model and estimand of the pooled random design:
#' At a posterior draw write the independent random blocks as
#' \eqn{u_{ij}=t_{ij}z_{ij}^{T}b_j}, \eqn{b_j\sim N(0,G_j)} for a unit group.
#' The pooled target is the SD of \eqn{\sum_j\bar t_j\bar z_j^Tb_j},
#' using separate arithmetic averages over the retained rows. For an
#' ordinary random intercept it is the mean of the row SDs.
#'
#' @section Derivation:
#' 1. For component reports `.sd_components()` combines the block variances
#'    within each requested group before taking its square root. A shared
#'    scale contributes its square times the group's summed variance share.
#' 2. For the total, `scale` averages each block's SD source and `q` averages
#'    the columns of `plan`'s design. Independence adds the variances.
#'    \deqn{t_*^2=\sum_j\bar t_j^2\sum_{i\le k}(1+1\{i\ne k\})q_{ji}q_{jk}G_{j,ik}.}
#' 3. `shape` holds the unique covariance weights including any allocation.
#'    Multiply each once by the scale squared and the indicated design product,
#'    then take the square root of the row sum. An intercept has \eqn{q=1}.
#'
#' @section What must not change:
#' Include both cross terms. Observed group covariance diagonals apply to
#' row predictions only. A centered slope can have zero pooled variance.
#'
#' @section Decisions:
#' `2026-10-25-pooled-heterogeneity-is-the-mean-sd`
#'
#' @section Checks:
#' * `tests/testthat/test-estimates.R`
#'
#' @param a Prepared analysis.
#' @return One pooled SD per draw as a column matrix.
#' @noRd
.pooled_scale <- function(a) {
  sd <- .prediction_scales(a)
  if (length(a$mv$blocks)) {
    # Average each coefficient design before taking the quadratic form.
    # Known group covariance multiplies observed rows only.
    shape <- .mv_weights(a, a$draws)
    owner <- .block_owner(a)
    for (j in seq_along(a$mv$blocks)) {
      scale <- rowMeans(.block_sd(sd, j))
      shape[, owner == j] <- shape[, owner == j, drop = FALSE] * scale^2
      plan <- .effect_plan(a, j)
      if (is.null(plan)) next
      q <- colMeans(plan$Z)
      i <- plan$pairs[, 1L]
      k <- plan$pairs[, 2L]
      shape[, owner == j] <- sweep(shape[, owner == j, drop = FALSE], 2L,
                                   q[i] * q[k] * (1 + (i != k)), "*")
    }
    variance <- rowSums(shape)
    if (any(variance < 0)) .numeric_error("Negative variance at the pooled random design.")
    scale <- sqrt(variance)
  } else scale <- rowMeans(sd)
  matrix(scale, ncol = 1L, dimnames = list(NULL, "tau"))
}

# Model and estimand in `.prediction_geometry()`.
.row_scale <- function(a) .new_random_scale(a, NULL, .tau_draws(a))

.mean_variance_anchor <- function(a, j = 1L) {
  if (is.na(j)) return(FALSE)
  plan <- .effect_plan(a, j)
  !is.null(plan) && length(.sd_labels(plan)) > 1L && plan$type %in% c("us", "diag", "hcs", "har")
}

# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Pooled effect and new true effect
#'
#' Prepares posterior and predictive distributions for `pooled_effect()`.
#'
#' @section Model and estimand of the pooled location:
#' For design row \eqn{x_i}, write \eqn{m_i=x_i^T\beta+b_i} where \eqn{b_i} is zero
#' for adjusted or exempt rows and otherwise the signed PET or PEESE
#' shift. The target is \eqn{g(K^{-1}\sum_i m_i)} for output map \eqn{g}.
#' A new true effect has law \eqn{N(\bar m,t_*^2)} before conversion.
#'
#' @section Derivation:
#' 1. Linearity gives \eqn{\bar m=\bar x^T\beta+\bar b}. Compute `rowMeans(mu)`
#'    within each draw and transform `pooled`.
#' 2. Pair the original mean with `.pooled_scale()` before `.estimate_rows()`
#'    restricts both to the same location event. `.mixture_intervals()`
#'    inverts the resulting predictive law.
#'
#' @section What must not change:
#' Average rows equally. Mix over posterior draws. Exclude sampling error.
#'
#' @section Decisions:
#' `2026-10-25-pooled-heterogeneity-is-the-mean-sd`
#'
#' @section Checks:
#' * `tests/testthat/test-estimates.R`
#'
#' @param object Fitted analysis.
#' @param bias_adjusted Remove regression bias.
#' @param output_measure,transform Output map.
#' @param probs Summary probabilities.
#' @param conditional Restrict to location inclusion.
#' @param ... Method options.
#' @return Posterior draws with a predictive mixture.
#' @name pooled_effect.brma
#' @noRd
NULL

#' @title Pooled effect and prediction interval
#'
#' @description Computes the pooled effect and prediction interval at the average
#' expanded moderator design of a fitted brma object.
#'
#' @details The fitted locations are averaged on the analysis scale before
#' conversion. Each retained estimate has equal weight, even in a weighted
#' analysis or when several estimates come from the same study. Factor levels
#' therefore enter in their observed proportions. The average includes the
#' expanded interaction columns. Without moderators the bias-adjusted result is
#' the intercept. An average design can combine levels that never occur
#' together. For a particular covariate profile use [predict.brma()].
#'
#' The predictive interval for one new true effect inverts the normal mixture
#' over posterior draws. Each draw uses its average location and mean study SD.
#' With a random formula it uses the total SD at the average coefficient
#' design, including covariance cross terms. Zero SDs contribute point masses.
#' The conversion also applies to the predictive quantiles. The `PI_` columns
#' in the summary use equal weight per retained draw and require no simulation.
#' They describe a new true effect at that same design, without sampling error.
#' They do not describe the distribution obtained by picking a study design at
#' random. Use this composite only if it has a meaningful interpretation. For a
#' known between-group covariance, the pooled prediction uses a unit
#' multiplier. The SD is the one requested by `pooled_heterogeneity(object,
#' component = "total")`.
#'
#' @param object A fitted meta-analysis.
#'
#' @param bias_adjusted Remove the PET or PEESE contribution on the effect scale.
#'
#' @param output_measure Effect measure for the returned locations. The default
#' retains the fitted measure. See [predict.brma()] for conversions.
#'
#' @param transform Transformation after conversion, such as `"EXP"` for ratios
#' from log measures.
#'
#' @param probs Distinct posterior quantile probabilities from zero to one.
#'
#' @param conditional For model averaging, use `conditional = TRUE` to retain
#' draws with the location intercept included, or any location term when there is
#' no intercept event.
#'
#' @param ... The rows and marginal depth are fixed. Omit `newdata`, `type`,
#' `quiet` and `V_new`. A logical `as_measure` is checked but does not change
#' the result. Other unused arguments give a `RoBMA_unused_argument` warning.
#'
#' @return A [brma_samples] matrix. Use `as.data.frame(x)` for draws and
#' `as.data.frame(summary(x))` for the displayed table.
#'
#' @seealso [pooled_heterogeneity()], [blup()]
#'
#' @examples
#' \dontrun{
#' if (requireNamespace("metadat", quietly = TRUE)) {
#'   data(dat.lehmann2018, package = "metadat")
#'   fit <- brma(
#'     yi      = yi,
#'     vi      = vi,
#'     data    = dat.lehmann2018,
#'     measure = "SMD",
#'     seed    = 1,
#'     silent  = TRUE
#'   )
#'
#'   pooled_effect(fit)
#' }
#' }
#' @method pooled_effect brma
pooled_effect.brma <- function(object, bias_adjusted = TRUE, output_measure = NULL,
                               transform = NULL, probs = c(.025, .5, .975), conditional = FALSE, ...) {
  a <- .analysis(object)
  .postfit_dots(list(...), "pooled_effect.brma()", character(), depth = "marginal", fixed = TRUE)
  mu <- .location(a)
  if (!.flag(bias_adjusted, "bias_adjusted")) mu <- .observed_location(a, mu)
  pooled <- matrix(rowMeans(mu), ncol = 1L, dimnames = list(NULL, "mu"))
  conversion <- if (!is.null(output_measure) || !is.null(transform)) {
    list(measure = a$measure, output_measure = output_measure, transform = transform)
  }
  .estimate_result(a, .est_effect(pooled, a, output_measure, transform),
                   "mu", "location", .effect_title("Pooled Effect Size", a$measure, output_measure, transform),
                   probs, conditional,
                   mixture = list(location = pooled, scale = .pooled_scale(a), transform = conversion))
}

# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Arithmetic pooled heterogeneity
#'
#' Reports SDs for `pooled_heterogeneity()`.
#'
#' @section Model and estimand of component pooling:
#' For independent Gaussian blocks with component SDs \eqn{t_{ij}} at row \eqn{i},
#' the pooled SD of a reported group \eqn{B} is
#' \deqn{K^{-1}\sum_i\sqrt{\sum_{j\in B}t_{ij}^2}.}
#' Heterogeneous coefficient models use their common scale anchor here.
#' The explicit total uses the average random design of `.pooled_scale()`.
#'
#' @section Derivation:
#' 1. Obtain the component SD matrices from `.sd_components()`. Apply
#'    `rowMeans` to each, or request the projected total.
#' 2. For conditional summaries use `.block_active()` on the group's keys
#'    or heterogeneity inclusion for the total.
#'
#' @section What must not change:
#' Do not average log scales or squared SDs in place of SDs.
#'
#' @section Decisions:
#' `2026-10-25-pooled-heterogeneity-is-the-mean-sd`
#'
#' @section Checks:
#' * `tests/testthat/test-estimates.R`
#'
#' @param object Fitted analysis.
#' @param probs Summary probabilities.
#' @param conditional Restrict to inclusion.
#' @param component Group, all groups or total.
#' @param ... Method options.
#' @return A posterior sample matrix or a list of matrices.
#' @name pooled_heterogeneity.brma
#' @noRd
NULL

#' @title Pooled heterogeneity
#'
#' @description Compute the arithmetic mean of the fitted study SDs within each
#' draw.
#'
#' @details For a random formula with heterogeneous coefficients, the default
#' pooled SD is the common scale anchor. To obtain the SD at the average
#' coefficient design, including all covariance cross terms, request
#' \code{component = "total"}. Pooled predictive intervals use this latter
#' scale. Each retained row counts once, regardless of study membership, case
#' weight or precision. For the total, average each block's SD and each column
#' of its coefficient design separately before computing the variance. Sum the
#' resulting block variances and take the square root. This can differ from
#' averaging the row-specific marginal SDs. Known between-group covariance
#' scales the observed rows only. For the scale intercept or the root mean
#' square SD, see [summary_heterogeneity()].
#'
#' @param object A fitted meta-analysis.
#'
#' @param probs Distinct posterior quantile probabilities from zero to one.
#'
#' @param conditional Retain draws with the selected component active, or with
#' heterogeneity present for the total. Requires a model-averaged analysis.
#'
#' @param component Use `"all"` for component scales, a fitted component name, or
#' `"total"` for the SD used in pooled prediction.
#'
#' @param ... The rows and marginal depth are fixed. Omit `newdata`, `type`,
#' `quiet` and `V_new`. A logical `as_measure` is checked but does not change
#' the result. Other unused arguments give a `RoBMA_unused_argument` warning.
#'
#' @return A [brma_samples] matrix or a named list of matrices. Convert the list
#' to a data frame for a long summary or specify `format = "list"` for separate
#' tables.
#'
#' @seealso [pooled_effect()]
#'
#' @examples
#' \dontrun{
#' if (requireNamespace("metadat", quietly = TRUE)) {
#'   data(dat.lehmann2018, package = "metadat")
#'   fit <- brma(
#'     yi      = yi,
#'     vi      = vi,
#'     data    = dat.lehmann2018,
#'     measure = "SMD",
#'     seed    = 1,
#'     silent  = TRUE
#'   )
#'
#'   pooled_heterogeneity(fit)
#' }
#' }
#' @method pooled_heterogeneity brma
pooled_heterogeneity.brma <- function(object, probs = c(.025, .5, .975), conditional = FALSE,
                                      component = "all", ...) {
  a <- .analysis(object)
  .postfit_dots(list(...), "pooled_heterogeneity.brma()", character(), depth = "marginal", fixed = TRUE)
  scales <- .sd_components(a, component)
  result <- lapply(names(scales), function(id) {
    explicit <- id == "total"
    label <- if (explicit && length(a$mv$blocks) > 1L) "tau_total" else if (!explicit &&
      .mean_variance_anchor(a, match(id, names(a$mv$blocks)))) "tau_common" else "tau"
    values <- if (explicit) .pooled_scale(a) else matrix(rowMeans(scales[[id]]), ncol = 1L)
    event <- if (explicit) "tau" else .block_active(a, .scale_groups(a)[[id]])
    public <- .component_labels(a$mv, id, "id")
    title <- switch(public, heterogeneity = "Pooled Heterogeneity", total = "Total Pooled Heterogeneity",
                    paste0("Pooled Heterogeneity (", public, ")"))
    .estimate_result(a, values, label, public, title, probs, conditional, event)
  })
  names(result) <- .component_labels(a$mv, names(scales), "id")
  if (length(result) == 1L) result[[1L]] else .new_brma_samples_list(result)
}

.precision_unavailable <- function(i, value) {
  stop(errorCondition("A draw has insufficient precision to solve its marginal covariance.",
                      class = c("RoBMA_known_v_precision_unavailable", "RoBMA_numerical_unavailable"),
                      rows = i, reciprocal_condition = value, call = NULL))
}

# Model and estimand in `.covariance_frame()`.
.precision <- function(M, i) {
  rc <- rcond(M)
  if (!is.finite(rc) || rc <= 2e-10) .precision_unavailable(i, rc)
  tryCatch(chol2inv(chol(M)), error = function(e) .precision_unavailable(i, rc))
}

# Solve M x = r for r in the column space of a covariance matrix with the
# independent blocks of rows `sets`.
# Model and estimand in `.reconstruct_selection()`.
.support_solve <- function(M, r, sets) {
  x <- 0 * r
  for (rows in sets) {
    spectrum <- eigen(M[rows, rows, drop = FALSE], symmetric = TRUE)
    keep <- spectrum$values > 1e-12 * spectrum$values[1L]
    axes <- spectrum$vectors[, keep, drop = FALSE]
    x[rows] <- axes %*% (crossprod(axes, r[rows]) / spectrum$values[keep])
  }
  x
}

# Model and estimand in `.covariance_frame()`.
.case_power <- function(a) {
  if (is.null(a$weights)) rep(1, length(a$se)) else a$weights
}

# One conditional normal system serves BLUPs and GLS diagnostics. The
# observation law remains unpowered even when the precision is weighted.
# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Weighted Gaussian system for diagnostics
#'
#' Constructs the covariance and working precision for influence calculations.
#'
#' @section Model and estimand of cluster precision:
#' Within each group \eqn{y_i=m_i+b_i\gamma+e_i}, with \eqn{\gamma\sim N(0,1)},
#' \eqn{b_i=\sqrt{\rho}\tau_i}, and independent \eqn{e_i\sim N(0,v_i)},
#' \eqn{v_i=s_i^2+(1-\rho)\tau_i^2}. The observation covariance is \eqn{M}.
#' The working precision uses case powers \eqn{w_i} on the conditional row densities.
#'
#' @section Derivation:
#' 1. The shared intercept contributes `between`, \eqn{B_{ij}=b_i b_j}
#'    for matching groups and zero otherwise. Thus \eqn{M=B+\mathrm{diag}(v)}.
#' 2. The powered kernel has exponent \eqn{-w_i(y_i-m_i-b_i\gamma)^2/(2v_i)}.
#'    Its normalizing multiplier relative to a normalized normal density is
#'    \eqn{(2\pi v_i)^{(1-w_i)/2}/\sqrt{w_i}}. It cancels in conditioning.
#'    Integrating the shared effect in this working system gives
#'    \eqn{P=[B+\mathrm{diag}(v_i/w_i)]^{-1}=R^TR} by Cholesky.
#'
#' @section What must not change:
#' Keep `M` unpowered. The returned `V` contains only \eqn{s_i^2/w_i}.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' * `tests/testthat/test-influence.R`
#' * `tests/testthat/test-target-kernels.R`
#' * `maths/checks/prediction.wl`
#'
#' @param a Prepared analysis.
#' @param i Posterior row.
#' @param tau Draw by estimate SDs.
#' @return Covariance, precision, its upper factor and variance components.
#' @noRd
.covariance_frame <- function(a, i, tau) {
  k <- length(a$se)
  w <- .case_power(a)
  within <- tau[i, ]^2
  between <- matrix(0, k, k)
  if (!is.null(a$cluster)) {
    rho <- a$draws[i, "rho"]
    between <- tcrossprod(tau[i, ]) * rho * outer(a$cluster, a$cluster, "==")
    within <- within * (1 - rho)
  }
  variance <- a$se^2 + within
  M <- between + diag(variance, k)
  precision <- .precision(between + diag(variance / w, k), i)
  list(M = M, P = precision, R = chol(precision), V = diag(a$se^2 / w, k), between = between)
}

# D + l l' is the marginal covariance, with D including the diagonal
# random-effect kernel. A matrix tau provides one SD vector per RHS.
# Model and estimand in `.mv_random_shifts()`.
.rank_one_solve <- function(plan, tau, rhs) {
  loading <- plan$loading
  if (!is.matrix(rhs) || nrow(rhs) != length(loading) ||
      (is.matrix(tau) && !identical(dim(tau), dim(rhs))) ||
      (!is.matrix(tau) && length(tau) != length(loading))) .invalid("Incompatible shared-error solve.")
  noise <- plan$diagonal + plan$kernel * tau^2
  if (any(!is.finite(noise) | noise <= 0)) .precision_unavailable(seq_len(ncol(rhs)), 0)
  bound <- max(noise) + sum(loading^2)
  if (min(noise) <= 2e-10 * bound) {
    # The simple eigenvalue bound can be conservative. Check the actual
    # condition of those columns, retaining the identical covariance.
    check <- if (is.matrix(noise)) which(colSums(noise <= 2e-10 * bound) > 0) else 1L
    for (j in check) {
      d <- if (is.matrix(noise)) noise[, j] else noise
      .precision(diag(d, length(d)) + tcrossprod(loading), j)
    }
  }
  scaled <- loading / noise
  denominator <- if (is.matrix(noise)) 1 + colSums(loading * scaled) else 1 + sum(loading * scaled)
  center <- colSums(scaled * rhs) / denominator
  (rhs - tcrossprod(loading, center)) / noise
}

# Condition on each connected covariance block. For a paired design, solve
# all posterior systems together and guard their reciprocal condition numbers.
# Model and estimand in `.mv_random_shifts()`.
.mv_block_score <- function(a, delta, tau, weights, rows) {
  k <- length(rows)
  n <- nrow(delta)
  residual <- delta[, rows, drop = FALSE]
  if (k <= 2L) {
    entry <- function(i, j) {
      x <- rows[i]
      y <- rows[j]
      g <- vapply(a$mv$kernel, function(kernel) kernel[x, y], numeric(1L))
      if (!is.list(tau)) return(a$V[x, y] + tau[, x] * tau[, y] * drop(weights %*% g))
      value <- a$V[x, y]
      owner <- .block_owner(a)
      for (m in seq_along(g)) {
        sd <- tau[[owner[m]]]
        value <- value + weights[, m] * g[m] * sd[, x] * sd[, y]
      }
      value
    }
    v <- entry(1L, 1L)
    if (k == 1L) {
      if (any(v <= 0)) .precision_unavailable(which(v <= 0), 0)
      return(residual / v)
    }
    u <- entry(2L, 2L)
    b <- entry(2L, 1L)
    det <- u * v - b^2
    rc <- det / (pmax(u, v) + abs(b))^2
    bad <- which(!is.finite(rc) | rc <= 2e-10)
    if (length(bad)) .precision_unavailable(bad, rc[bad])
    return(cbind((u * residual[, 1L] - b * residual[, 2L]) / det,
                 (v * residual[, 2L] - b * residual[, 1L]) / det))
  }
  storage.mode(residual) <- "double"
  storage.mode(weights) <- "double"
  owner <- if (is.list(tau)) as.integer(.block_owner(a)) else NULL
  res_cpp <- .Call(
    C_rm_mv_block_score,
    residual, a$V, a$mv$kernel, weights, tau, owner, as.integer(rows)
  )
  if (is.list(res_cpp) && identical(res_cpp$error, "precision")) {
    .precision_unavailable(res_cpp$draw, res_cpp$value)
  }
  res_cpp
}

# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Joint Gaussian projection of random blocks
#'
#' Supplies block contributions for `.blup_draws()` and `.effect_draws()`.
#'
#' @section Model and estimand of multivariate conditional means:
#' At one draw \eqn{y=m+\sum_j u_j+e} with independent centered Gaussian
#' vectors of covariances \eqn{C_j} and \eqn{V}. The target is \eqn{E(u_j\mid y)}.
#'
#' @section Derivation:
#' 1. Write \eqn{M=V+\sum C_j} and \eqn{r=y-m} (`delta`). The residual
#'    \eqn{u_j-C_jM^{-1}r} has covariance \eqn{C_j-C_jM^{-1}M=0} with \eqn{r}.
#'    Joint normality gives the shift \eqn{C_jM^{-1}r}.
#' 2. Solve \eqn{Mx=r} on each connected set. For one row divide by its
#'    variance. For two, with diagonals \eqn{v,u} and covariance \eqn{b}, use
#'    \deqn{x=(u v-b^2)^{-1}(u r_1-b r_2,\ v r_2-b r_1)^T.}
#'    Larger blocks pass the same system to `C_rm_mv_block_score`.
#' 3. For \eqn{M=D+ll^T} with diagonal `noise`, substitute
#'    \eqn{x=D^{-1}(r-lc)} into \eqn{c=l^Tx} to obtain `center`
#'    \eqn{c=l^TD^{-1}r/(1+l^TD^{-1}l)}. Here only the diagonal random
#'    kernel times `tau` squared belongs to the shift.
#' 4. Otherwise for each kernel `shape` with weight \eqn{h} add
#'    \eqn{h\,\mathrm{diag}(t)\,\mathrm{shape}\,\mathrm{diag}(t)x}
#'    to its owner's result, using that owner's `sd` on both sides.
#'
#' 5. With `simulate`, draw \eqn{u'_j\sim N(0,C_j)} and \eqn{e'\sim N(0,V)} and return
#'    \eqn{u'_j+C_jM^{-1}(r-\sum_k u'_k-e')}. The error \eqn{u'_j-C_jM^{-1}(\sum_k u'_k+e')}
#'    is independent of \eqn{r} and has the joint conditional covariance
#'    \eqn{1(j=k)C_j-C_jM^{-1}C_k} of the blocks.
#'
#' @section What must not change:
#' Use the full sampling covariance in every solve. Only random covariance
#' enters the numerator.
#'
#' @section Decisions:
#' 2026-12-31-full-uncertainty-of-random-effects
#'
#' @section Checks:
#' * `tests/testthat/test-maths-prediction.R`
#' * `maths/checks/prediction.wl`
#' * `tests/testthat/test-estimates.R`
#'
#' @param a Prepared analysis.
#' @param delta Draw by estimate residuals.
#' @param tau Shared or block SD matrices.
#' @param simulate Draw from the conditional law instead of its mean.
#' @return Conditional shifts by random block.
#' @noRd
.mv_random_shifts <- function(a, delta, tau, simulate = FALSE) {
  blocks <- a$mv$blocks
  if (simulate) {
    weights <- .mv_weights(a, a$draws)
    owner <- .block_owner(a)
    effects <- lapply(stats::setNames(seq_along(blocks), names(blocks)), function(j) {
      columns <- owner == j
      .block_innovation(a$mv$kernel[columns], weights[, columns, drop = FALSE], .block_sd(tau, j))
    })
    residual <- delta - Reduce("+", effects) - .gaussian_rows(nrow(delta), .sampling_cov(a))
    return(Map("+", effects, .mv_random_shifts(a, residual, tau)))
  }
  plan <- a$mv$rank_one
  if (!is.null(plan)) {
    tau <- .block_sd(tau, 1L)
    score <- .rank_one_solve(plan, t(tau), t(delta))
    shift <- t((plan$kernel * t(tau)^2) * score)
    return(stats::setNames(list(shift), names(blocks)))
  }
  out <- lapply(blocks, function(block) matrix(0, nrow(delta), ncol(delta)))
  weights <- .mv_weights(a, a$draws)
  owner <- .block_owner(a)
  for (rows in a$mv$partition) {
    score <- .mv_block_score(a, delta, tau, weights, rows)
    for (j in seq_along(a$mv$kernel)) {
      index <- owner[j]
      shape <- a$mv$kernel[[j]][rows, rows, drop = FALSE]
      sd <- .block_sd(tau, index)[, rows, drop = FALSE]
      shift <- sd * weights[, j] * ((sd * score) %*% shape)
      out[[index]][, rows] <- out[[index]][, rows, drop = FALSE] + shift
    }
  }
  out
}

# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Fitted conditional means
#'
#' Computes fixed, cluster or estimate means for fitted values, residuals and z-plots.
#'
#' @section Model and estimand of Gaussian shrinkage:
#' For each posterior row, let \eqn{y_i=m_i+b_i\gamma_g+u_i+e_i},
#' with independent \eqn{\gamma_g\sim N(0,1)}, \eqn{u_i\sim N(0,h_i)},
#' \eqn{h_i=(1-\rho)\tau_i^2}, \eqn{b_i=\sqrt{\rho}\tau_i} and sampling variance
#' \eqn{s_i^2}. The target adds the conditional mean of the requested random
#' terms to `base`, the fixed location with or without the bias shift.
#' A weight \eqn{w_i} counts repetitions of the estimate. Each has its own
#' \eqn{u_i} and sampling error, and all share \eqn{\gamma_g}. Without selection
#' the fitted posterior precision of \eqn{\gamma_g} is therefore
#' \eqn{1+\sum_{i\in g}w_i b_i^2/(h_i+s_i^2)}. With selection the sampled
#' \eqn{\gamma_g} is used instead. \eqn{u_i} belongs to one
#' repetition with sampling variance \eqn{s_i^2}.
#'
#' @section Derivation:
#' 1. Always form `delta` as \eqn{r_i=y_i-m_i} using `observed`.
#'    Integrating \eqn{u_i} gives `variance` \eqn{v_i=h_i+s_i^2}.
#' 2. Expand \eqn{\gamma^2+\sum_{i\in g}w_i(r_i-b_i\gamma)^2/v_i}.
#'    Its quadratic coefficient is \eqn{1+\sum w_i b_i^2/v_i} and its linear
#'    coefficient is \eqn{-2\sum w_i b_i r_i/v_i}. Hence `between` is
#'    \deqn{B_i=b_i\frac{\sum_{j\in g} w_j b_j r_j/v_j}{1+\sum_{j\in g} w_j b_j^2/v_j}.}
#' 3. Regress \eqn{u_i} on \eqn{r_i-b_i\gamma_g} at fixed \eqn{\gamma_g}, then average
#'    over that effect. Add \eqn{h_i(r_i-B_i)/v_i} at estimate depth.
#'    Without clustering take \eqn{b_i=0}. Known covariance uses
#'    `.mv_random_shifts()`. Selection uses the retained sources and
#'    `.reconstruct_selection()` where applicable. Count models use
#'    their sampled latent effects.
#'
#' @section What must not change:
#' Keep residuals on the observed scale even when removing bias from the
#' output. These means omit the conditional variance, which `.effect_draws()` adds. The weights enter
#' the cluster effect only, after adding the within-cluster variance.
#'
#' @section Decisions:
#' 2026-12-31-weights-repeat-estimate-effects
#'
#' @section Checks:
#' * `tests/testthat/test-estimates.R`
#' * `tests/testthat/test-zplot-conditioning.R`
#' * `tests/testthat/test-selection-predictions.R`
#'
#' @param a Prepared analysis.
#' @param bias_adjusted Remove regression bias from output.
#' @param component Fixed, cluster or all terms.
#' @return A draw by estimate matrix.
#' @noRd
.blup_draws <- function(a, bias_adjusted = FALSE, component = "all") {
  mu <- .location(a)
  observed <- .observed_location(a, mu)
  base <- if (.flag(bias_adjusted, "bias_adjusted")) mu else observed
  if (component == "fixed") return(base)
  if (!is.null(a$selection)) {
    if (component == "all") return(.fitted_selection(a, bias_adjusted)$mean)
    if (component == "cluster") return(.selection_cluster(a, bias_adjusted)$mean)
  }
  if (component == "cluster" && is.null(a$cluster)) .unsupported("Cluster BLUPs without a cluster")
  if (!.estimate_family(a)) {
    if (component == "cluster") return(.cluster_location(a, a$draws, base, .tau_draws(a)))
    return(.true_draws(a, bias_adjusted = bias_adjusted))
  }
  delta <- sweep(-observed, 2L, a$y, "+")
  tau <- .prediction_scales(a)
  if (is.null(a$V) || .selected(a)) {
    within <- .within(a, a$draws, tau)^2
    variance <- sweep(within, 2L, a$se^2, "+")
    between <- matrix(0, nrow(delta), ncol(delta))
    if (a$multilevel && .selected(a)) {
      between <- .cluster_location(a, a$draws, between, tau)
    } else if (a$multilevel) {
      loading <- sqrt(a$draws[, "rho"]) * tau
      for (j in split(seq_along(a$y), a$cluster)) {
        load <- loading[, j, drop = FALSE]
        cross <- sweep(load / variance[, j, drop = FALSE], 2L, .case_power(a)[j], "*")
        score <- rowSums(cross * delta[, j, drop = FALSE])
        between[, j] <- load * (score / (1 + rowSums(cross * load)))
      }
    }
    if (component == "cluster") return(base + between)
    return(base + between + (within / variance) * (delta - between))
  }
  if (!length(a$mv$blocks)) return(base)
  base + Reduce("+", .mv_random_shifts(a, delta, tau))
}

# Evaluate `code` with a fixed random number stream and leave the user's stream as it was.
# Model and estimand in `.effect_draws()`.
.fixed_stream <- function(code) {
  # The state records the kinds of the generators too.
  if (!exists(".Random.seed", .GlobalEnv, inherits = FALSE)) stats::runif(1L)
  before <- get(".Random.seed", .GlobalEnv, inherits = FALSE)
  on.exit(assign(".Random.seed", before, .GlobalEnv))
  # A seed that users are unlikely to set, so that their draws stay independent.
  set.seed(1828459045L, kind = "Mersenne-Twister", normal.kind = "Inversion", sample.kind = "Rejection")
  code
}

# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Posterior draws of the fitted random effects
#'
#' Supplies the effects of the fitted rows for `blup()`, `true_effects()` and `ranef()`.
#'
#' @section Model and estimand of fitted effects:
#' In \eqn{y=m+\sum_j u_j+e} the target is the joint posterior of the
#' contributions \eqn{u_j} at the fitted rows and of the true effects
#' \eqn{m+\sum_j u_j}. It mixes the conditional law of \eqn{u} given \eqn{y}
#' and the parameters over the posterior draws of the parameters. The
#' conditional means of `.blup_draws()` have the same expectation, but omit
#' the conditional variance.
#'
#' @section Derivation:
#' 1. Effects that the model samples enter as sampled. Models with `cluster` or
#'    without random formulas take the sampled cluster part from
#'    `.cluster_location()` and draw the rest by `.true_draws()`.
#' 2. Random formulas draw all blocks jointly by `.mv_random_shifts()`, and models
#'    with other selection settings by `.reconstruct_selection()`. There the
#'    selection probabilities cancel given \eqn{y}.
#' 3. A fixed random number stream gives the same draws in every call, so that
#'    `blup()` is the fixed location plus the sum of `ranef()` in each draw.
#'
#' @section What must not change:
#' Draw the blocks jointly. Their errors are correlated given the estimates, so
#' the sum of separate draws would have the wrong variance.
#'
#' @section Decisions:
#' 2026-12-31-full-uncertainty-of-random-effects
#'
#' @section Checks:
#' * `tests/testthat/test-effect-draws.R`
#'
#' @param a Prepared analysis.
#' @param bias_adjusted Remove regression bias from the location.
#' @return A list with the draws of the fixed location `fixed`, the contributions
#' `parts` by block and the true effects `total`.
#' @noRd
.effect_draws <- function(a, bias_adjusted = FALSE) {
  fixed <- .blup_draws(a, bias_adjusted, "fixed")
  blocks <- names(a$mv$blocks)
  parts <- .fixed_stream(if (!is.null(a$selection) && !length(a$selection$keys)) {
    list(estimate = 0 * fixed)
  } else if (!is.null(a$selection)) {
    .fitted_selection(a, bias_adjusted, simulate = TRUE, decompose = TRUE)
  } else if (length(blocks) && !.selected(a)) {
    delta <- sweep(-.observed_location(a, .location(a)), 2L, a$y, "+")
    .mv_random_shifts(a, delta, .prediction_scales(a), simulate = TRUE)
  } else {
    total <- .true_draws(a, bias_adjusted) - fixed
    between <- if (!is.null(a$mv$between)) blocks[a$mv$between] else if (!is.null(a$cluster)) "cluster"
    within <- if (length(blocks)) setdiff(blocks, between) else "estimate"
    if (is.null(between)) stats::setNames(list(total), within) else {
      effect <- .cluster_location(a, a$draws, 0 * fixed, .tau_draws(a))
      if (!length(within)) stats::setNames(list(effect), between) else
        stats::setNames(list(effect, total - effect), c(between, within))
    }
  })
  list(fixed = fixed, parts = parts, total = Reduce("+", parts, fixed))
}

# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Posterior means for the fitted rows
#'
#' Reduces conditional means and scale draws for `fitted()`.
#'
#' @section Model and estimand of fitted values:
#' Given posterior rows in event \eqn{A}, let \eqn{m_{di}} be the fixed location
#' plus the conditional shifts at the requested depth. The location target
#' is \eqn{E[g(m_{di})\mid y,A]}. Scale targets are means of the row SDs.
#'
#' @section Derivation:
#' 1. Map depth to `.blup_draws()` and apply `.est_effect()` to every row.
#' 2. `average` divides the column sums by the count retained by
#'    `.estimate_rows()`. Random formulas use the separately filtered
#'    component matrices of `.scale_predictions()`.
#'
#' @section What must not change:
#' Transform before averaging. Each component keeps its own inclusion event.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' * `tests/testthat/test-estimates.R`
#'
#' @param object Fitted analysis.
#' @param unit Estimate unit.
#' @param conditioning_depth Retained effects.
#' @param component Requested output.
#' @param bias_adjusted Remove regression bias.
#' @param output_measure,transform Location map.
#' @param conditional Condition on inclusion.
#' @param ... Method options.
#' @return Named means by row or component.
#' @name fitted.brma
#' @noRd
NULL

#' @title Fitted values for the observed estimates
#'
#' @description Extract in-sample fitted values from a fitted \code{brma} object.
#'
#' @details Cluster depth requires the dedicated `cluster` interface. Use
#' marginal depth for a scale-only request. Scales include the row-specific
#' loadings and the diagonal of any supplied group covariance. Transformations
#' apply to location draws before averaging. At estimate depth the location is
#' the posterior mean of the conditional means of the true effects. Without a
#' transformation the columns of [blup.brma()] have the same means up to Monte
#' Carlo error. Scale results are
#' posterior means of marginal SDs on the analysis scale at every depth. With
#' `component = "all"`, depth and effect transformations apply only to
#' location.
#'
#' @param object A fitted meta-analysis.
#'
#' @param unit Use \code{"estimate"} for one result per observed row.
#'
#' @param conditioning_depth Use \code{"marginal"} for the fixed part,
#' \code{"cluster"} to include the cluster contribution, or \code{"estimate"} for
#' a conditional mean for the observed estimate.
#'
#' @param component Use `"location"` (also `"mods"`), `"scale"` or `"all"`.
#'
#' @param bias_adjusted Remove the PET or PEESE contribution on the effect scale.
#'
#' @param output_measure Effect measure for the returned locations. The default
#' retains the fitted measure. See [predict.brma()] for conversions.
#'
#' @param transform Transformation after conversion, such as `"EXP"` for ratios
#' from log measures.
#'
#' @param conditional Condition on inclusion of the location or heterogeneity
#' component of a model-averaged fit. Location uses intercept inclusion (or any
#' location term without an intercept event). Scale uses heterogeneity
#' inclusion or activation of the corresponding block group. The two averages
#' can thus use different draws.
#'
#' @param ... An optional logical `quiet` flag. Other arguments produce a
#' warning.
#'
#' @return \code{fitted()} returns named posterior means, or a list of both
#' components. For multivariate random formulas its scale result is a named list
#' of posterior means by component. To predict total marginal SDs per row use
#' \code{predict(object, type = "scale")}.
#'
#' @seealso [blup()], [ranef()], [pooled_effect()]
#'
#' @examples
#' \dontrun{
#' fit <- brma(yi = c(.1, -.1, .2, .15), sei = rep(.2, 4), measure = "SMD",
#'             chains = 2L, sample = 500L, burnin = 150L, adapt = 500L,
#'             seed = 41L, silent = TRUE, convergence_checks = NULL)
#' fitted(fit)
#' summary(pooled_effect(fit))
#' summary_heterogeneity(fit)
#' }
#' @method fitted brma
fitted.brma <- function(object, unit = "estimate", conditioning_depth = "marginal",
                        component = "location", bias_adjusted = FALSE, output_measure = NULL,
                        transform = NULL, conditional = FALSE, ...) {
  a <- .analysis(object)
  dots <- .postfit_dots(list(...), "fitted()", "quiet")
  if (.postfit_choice(unit, c("estimate", "cluster"), "unit") != "estimate") .unsupported("Cluster-level fitted summaries")
  if (!is.null(dots$quiet)) .flag(dots$quiet, "quiet")
  .flag(bias_adjusted, "bias_adjusted")
  conditioning_depth <- .postfit_choice(conditioning_depth, c("marginal", "cluster", "estimate"), "conditioning_depth")
  if (conditioning_depth == "cluster" && (!a$multilevel || !is.null(a$mv))) {
    .invalid("Cluster depth requires a model fitted with cluster.")
  }
  component <- if (is.null(component)) "location" else
    .postfit_choice(component, c("location", "mods", "scale", "all"), "component")
  if (identical(component, "scale") && (!is.null(output_measure) || !is.null(transform))) {
    .invalid("Effect transformations are not available for a heterogeneity scale.")
  }
  if (component == "mods") component <- "location"
  depth <- switch(conditioning_depth, marginal = "fixed", cluster = "cluster", estimate = "all",
                  .invalid("Unknown conditioning depth."))
  average <- function(x, term) {
    keep <- .estimate_rows(a, conditional, term)
    stats::setNames(colMeans(x[keep, , drop = FALSE]), .study_names(a))
  }
  if (component == "scale" && depth != "fixed") .invalid("Use marginal depth for heterogeneity.")
  out <- list()
  if (component != "scale") {
    transformed <- .est_effect(.blup_draws(a, bias_adjusted, depth), a, output_measure, transform)
    out$location <- average(transformed, "intercept")
  }
  if (component != "location") {
    if (length(a$mv$blocks)) {
      components <- .scale_predictions(a, NULL, c(.025, .975), conditional)
      out$scale <- lapply(components, function(x) stats::setNames(colMeans(x), .study_names(a)))
    } else out$scale <- average(.row_scale(a), "tau")
  }
  if (component == "all") out else out[[1L]]
}

# Model and estimand in `.blup_draws()`.
#' @title Best Linear Unbiased Predictions for brma Objects
#'
#' @description Estimate the true effects for the fitted rows, with one column
#' per estimate.
#'
#' @details \code{true_effects()} delegates to \code{blup()}. Both keep the
#' retained row order. For independent Gaussian estimates without a selection
#' model, the shrinkage factor is \eqn{\tau^2/(\tau^2+s^2)}, with sampling SE
#' \eqn{s}. Likelihood weights do not change it, since each repetition of a
#' weighted estimate has its own effect. They do change the cluster effects.
#' A known sampling covariance requires
#' joint conditioning. For count models the results use the sampled latent
#' effects. For Gaussian fits each posterior draw of the parameters gives one
#' draw of the effects from their conditional law, so the intervals include the
#' full uncertainty about the effects, as in \code{metafor::blup()}. Repeated
#' calls return the same draws. Bias
#' adjustment removes the PET or PEESE shift from the reported location. The
#' residual used for Gaussian shrinkage still refers to the observed-data
#' location. Conversion and transformation apply to the draws.
#'
#' For an independent Gaussian estimate, multiply the observed minus fitted
#' location by the shrinkage factor and add the fitted location. In a clustered
#' Gaussian model the cluster contribution uses the observations in that cluster
#' before the estimate-level adjustment. Known sampling covariance couples the
#' estimates in the same dependency block. If the required inverse is numerically
#' unresolved, the calculation raises `RoBMA_known_v_precision_unavailable`.
#'
#' @param object A fitted meta-analysis.
#'
#' @param bias_adjusted Remove the PET or PEESE contribution on the effect scale.
#'
#' @param output_measure Effect measure for the returned locations. The default
#' retains the fitted measure. See [predict.brma()] for conversions.
#'
#' @param transform Transformation after conversion, such as `"EXP"` for ratios
#' from log measures.
#'
#' @param probs Distinct posterior quantile probabilities from zero to one.
#'
#' @param ... For model averaging, use `conditional = TRUE` to retain draws
#' with the location intercept included, or any location term when there is no
#' intercept event. The rows and estimate depth are fixed. Omit `newdata`,
#' `type`, `quiet` and `V_new`. A logical `as_measure` is checked but does not
#' change the result. Unused arguments give a `RoBMA_unused_argument` warning.
#'
#' @return A [brma_samples] matrix. Use `as.data.frame(x)` for draws and
#' `as.data.frame(summary(x))` for the displayed table.
#'
#' @seealso [ranef()], [fitted.brma()]
#'
#' @examples
#' \dontrun{
#' if (requireNamespace("metadat", quietly = TRUE)) {
#'   data(dat.lehmann2018, package = "metadat")
#'   fit <- brma(
#'     yi      = yi,
#'     vi      = vi,
#'     data    = dat.lehmann2018,
#'     measure = "SMD",
#'     seed    = 1,
#'     silent  = TRUE
#'   )
#'
#'   blup(fit)
#' }
#' }
#' @method blup brma
blup.brma <- function(object, bias_adjusted = FALSE, output_measure = NULL, transform = NULL,
                      probs = c(.025, .5, .975), ...) {
  a <- .analysis(object)
  dots <- .postfit_dots(list(...), "blup()", "conditional", depth = "estimate", fixed = TRUE)
  values <- .est_effect(.effect_draws(a, bias_adjusted)$total, a, output_measure, transform)
  .estimate_result(a, values, paste0("theta[", seq_along(a$se), "]"), "location",
                   .effect_title("True Effects (BLUPs)", a$measure, output_measure, transform),
                   probs, if ("conditional" %in% names(dots)) dots$conditional else FALSE)
}

# Model and estimand in `.blup_draws()`.
#' @title True Effects for brma Objects
#'
#' @description Estimate the true effects for the fitted rows, with one column
#' per estimate.
#'
#' @details \code{true_effects()} delegates to \code{blup()}. Both keep the
#' retained row order. For independent Gaussian estimates without a selection
#' model, the shrinkage factor is \eqn{\tau^2/(\tau^2+s^2)}, with sampling SE
#' \eqn{s}. Likelihood weights do not change it, since each repetition of a
#' weighted estimate has its own effect. They do change the cluster effects.
#' A known sampling covariance requires
#' joint conditioning. For count models the results use the sampled latent
#' effects. For Gaussian fits each posterior draw of the parameters gives one
#' draw of the effects from their conditional law, so the intervals include the
#' full uncertainty about the effects, as in \code{metafor::blup()}. Repeated
#' calls return the same draws. Bias
#' adjustment removes the PET or PEESE shift from the reported location. The
#' residual used for Gaussian shrinkage still refers to the observed-data
#' location. Conversion and transformation apply to the draws.
#'
#' @param object A fitted meta-analysis.
#'
#' @param bias_adjusted Remove the PET or PEESE contribution on the effect scale.
#'
#' @param output_measure Effect measure for the returned locations. The default
#' retains the fitted measure. See [predict.brma()] for conversions.
#'
#' @param transform Transformation after conversion, such as `"EXP"` for ratios
#' from log measures.
#'
#' @param probs Distinct posterior quantile probabilities from zero to one.
#'
#' @param ... For model averaging, use `conditional = TRUE` to retain draws
#' with the location intercept included, or any location term when there is no
#' intercept event. The rows and estimate depth are fixed. Omit `newdata`,
#' `type`, `quiet` and `V_new`. A logical `as_measure` is checked but does not
#' change the result. Unused arguments give a `RoBMA_unused_argument` warning.
#'
#' @return A [brma_samples] matrix. Use `as.data.frame(x)` for draws and
#' `as.data.frame(summary(x))` for the displayed table.
#'
#' @seealso [ranef()], [fitted.brma()]
#'
#' @examples
#' \dontrun{
#' if (requireNamespace("metadat", quietly = TRUE)) {
#'   data(dat.lehmann2018, package = "metadat")
#'   fit <- brma(
#'     yi      = yi,
#'     vi      = vi,
#'     data    = dat.lehmann2018,
#'     measure = "SMD",
#'     seed    = 1,
#'     silent  = TRUE
#'   )
#'
#'   true_effects(fit)
#' }
#' }
#' @method true_effects brma
true_effects.brma <- function(object, bias_adjusted = FALSE, output_measure = NULL, transform = NULL,
                              probs = c(.025, .5, .975), ...) {
  blup(object, bias_adjusted = bias_adjusted, output_measure = output_measure,
       transform = transform, probs = probs, ...)
}

.require_expansion <- function() {
  stop(errorCondition("A grouping level has several contributions. Use expand = TRUE.",
                      class = c("RoBMA_ranef_expand_required", "RoBMA_unsupported_request"), call = NULL))
}

# Model and estimand in `ranef.brma()`.
.group_output <- function(a, group, expand, block = NULL) {
  plan <- if (!is.null(block)) .effect_plan(a, block)
  scale <- if (is.null(a$component_scale)) a$scale else {
    a$component_scale$roots[[a$component_scale$block_root[block]]]$design
  }
  columns <- if (!is.null(block)) a$mv$prediction_groups[[block]]$columns else NULL
  has_nested_cols <- !is.null(columns) && length(columns) > 1L && all(columns %in% names(a$raw_data))
  labels <- as.character(group)
  if (has_nested_cols) {
    col_vals <- lapply(a$raw_data[columns], as.character)
    labels <- do.call(paste, c(unname(col_vals), list(sep = ":")))
  }
  if (expand) {
    labels <- if (is.null(a$cluster)) .study_names(a) else paste(labels, .study_names(a), sep = "|")
    return(list(rows = seq_along(group), labels = labels))
  }
  group_id <- as.integer(group)
  is_indicator_cell <- FALSE
  if (!is.null(plan)) {
    Z <- plan$Z
    if (ncol(Z) > 1L && all(Z %in% c(0, 1)) && all(rowSums(Z) == 1)) {
      is_indicator_cell <- TRUE
      id <- max.col(Z, ties.method = "first")
      cells <- (group_id - 1L) * ncol(Z) + id
      group_id <- match(cells, unique(cells))
      descriptor <- a$mv$prediction_groups[[block]]
      coefficient <- if (length(descriptor$axis)) {
        variable <- paste(descriptor$axis, collapse = "_")
        paste0(variable, if (plan$type == "car") "_" else "", descriptor$levels[id])
      } else plan$labels[id]
      labels <- paste(coefficient, labels, sep = " | ")
    }
  }
  rows <- match(sort(unique(group_id)), group_id)
  if (has_nested_cols && !is_indicator_cell && length(rows) > 1L) {
    ord_cols <- lapply(columns, function(nm) {
      v <- a$raw_data[[nm]]
      as.integer(if (is.factor(v)) v else factor(v))[rows]
    })
    rows <- rows[do.call(order, ord_cols)]
  }
  reference <- rows[match(group_id, group_id[rows])]
  for (X in list(plan$Z, scale$matrix)) {
    if (!is.null(X) && any(X != X[reference, , drop = FALSE])) .require_expansion()
  }
  out_labels <- labels[rows]
  if (anyDuplicated(out_labels)) {
    if (has_nested_cols && !is_indicator_cell) {
      quoted <- lapply(a$raw_data[columns], function(v) {
        ch <- as.character(v)[rows]
        ifelse(grepl("[:|\"]", ch), paste0("\"", gsub("\"", "\\\"", ch, fixed = TRUE), "\""), ch)
      })
      out_labels <- do.call(paste, c(unname(quoted), list(sep = ":")))
    }
    if (anyDuplicated(out_labels)) out_labels <- make.unique(out_labels, sep = "#")
  }
  list(rows = rows, labels = out_labels)
}

# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Fitted contributions by random source
#'
#' Decomposes fitted shifts for `ranef()`.
#'
#' @section Model and estimand of random contributions:
#' In \eqn{y=m+\sum_j u_j+e} the target for block \eqn{j} is its contribution
#' on the observation scale, drawn from its posterior by `.effect_draws()`.
#' The total is their sum.
#' By default keep all draws. The list `conditional` conditions on `effect`,
#' the intercept inclusion or the union of location terms if there is no
#' intercept event, on `heterogeneity`, the inclusion of the reported random
#' effect (any for the total), or on both.
#'
#' @section Derivation:
#' 1. Take the joint draws of all blocks from `.effect_draws()`.
#' 2. With `expand` omitted, random formulas give one representative per
#'    group and indicator cell. Other fits give observation-level values.
#'    Varying loadings or scales within a cell and totals across blocks
#'    require expansion. Sum aligned contributions before `.estimate_result()`.
#'
#' @section What must not change:
#' Sum aligned rows. The fixed bias adjustment cancels from the difference.
#'
#' @section Decisions:
#' 2026-12-31-full-uncertainty-of-random-effects
#'
#' @section Checks:
#' * `tests/testthat/test-estimates.R`
#'
#' @param object Fitted analysis.
#' @param bias_adjusted Bias convention.
#' @param probs Summary probabilities.
#' @param component Requested contribution.
#' @param simplify Unwrap one component.
#' @param expand Return every observation.
#' @param ... Conditional options.
#' @return One sample matrix or a list of matrices.
#' @name ranef.brma
#' @noRd
NULL

#' @title Random effects for fitted observations
#'
#' @description Extracts random effect deviations from a fitted brma object.
#' These are posterior-sample offsets from the fixed-effect predictions,
#' analogous to random-effect deviations returned by \code{metafor::ranef()}.
#'
#' @details For a fitted random formula, omitting `expand` selects grouped
#' output. Use `expand = TRUE` when contributions vary within a group or to sum
#' multiple blocks. Without a random formula, the default is observation order.
#' Contributions are on the fitted analysis scale. The total is the
#' true effect of [blup()] less the fixed location, evaluated draw by draw,
#' \eqn{u_i = \theta_i - \mu_i}. The draws come from the posterior of the
#' effects, so the intervals include the full uncertainty about them. Repeated
#' calls return the same draws. Removing the same PET or PEESE
#' shift from both leaves the deviation unchanged.
#'
#' For a dedicated cluster fit, `"cluster"` selects the common contribution and
#' `"estimate"` the remaining deviation. For formula blocks, grouped output can
#' separate observed indicator combinations. When the contribution varies within
#' a requested cell, the method raises `RoBMA_ranef_expand_required`. Use `expand
#' = TRUE` for the individual rows.
#'
#' @param object A fitted meta-analysis.
#'
#' @param bias_adjusted Remove the PET or PEESE contribution on the effect scale.
#'
#' @param probs Distinct posterior quantile probabilities from zero to one.
#'
#' @param component Use `"all"`, `"total"` for the sum, or one component name
#' such as `"cluster"` or `"estimate"` in a clustered model.
#'
#' @param simplify Return the sole random component directly.
#'
#' @param expand Return group contributions in observation order. The default for
#' a fitted random formula is one contribution per observed group and indicator
#' combination. Use \code{TRUE} for varying slopes or scales.
#'
#' @param conditional A list that states for model averaging which draws to
#' retain: those that include the `effect`, the `heterogeneity`, or both. An
#' entry that is left out is `FALSE`, and `TRUE` or `FALSE` instead of the list is
#' an error. `effect` is the location intercept, or any location term when there
#' is no intercept event. `heterogeneity` is the reported random effect, or any
#' random effect for the total.
#'
#' @param ... Not used.
#'
#' @return A \code{brma_samples} object for a single selected/simplified
#' component, or a named list of \code{brma_samples} objects for decomposed
#' \code{component = "all"} output. Use \code{summary()} on a single component
#' (\code{as.data.frame()} of it returns its draws), or \code{as.data.frame()} on
#' the list, to obtain the displayed summary table in long form, or
#' \code{as.data.frame(format = "list")} to retain separate component tables.
#'
#' @seealso [blup()], [fitted.brma()]
#'
#' @examples
#' \dontrun{
#' if (requireNamespace("metadat", quietly = TRUE)) {
#'   data(dat.lehmann2018, package = "metadat")
#'   fit <- brma(
#'     yi      = yi,
#'     vi      = vi,
#'     data    = dat.lehmann2018,
#'     measure = "SMD",
#'     seed    = 1,
#'     silent  = TRUE
#'   )
#'
#'   ranef(fit)
#' }
#' }
#' @method ranef brma
ranef.brma <- function(object, bias_adjusted = FALSE, probs = c(.025, .5, .975),
                       component = "all", simplify = TRUE, expand = TRUE,
                       conditional = list(effect = FALSE, heterogeneity = FALSE), ...) {
  a <- .analysis(object)
  .postfit_dots(list(...), "ranef()", character())
  if (missing(expand)) expand <- !length(a$mv$blocks)
  .flag(expand, "expand")
  .flag(simplify, "simplify")
  .flag(bias_adjusted, "bias_adjusted")
  if (!is.character(component) || length(component) != 1L || is.na(component)) {
    .invalid("Select a single random-effect component.")
  }
  component_draws <- function(x, prefix, labels = .study_names(a), key = NULL, block = key) {
    component <- if (is.null(key)) "random" else paste0("random/", key)
    title <- if (is.null(key)) "Random Effects" else if (is.null(a$mv)) {
      if (key == "cluster") "Cluster-Level Random Effects" else "Estimate-Level Random Effects"
    } else paste0("Random Effects (", key, ")")
    event <- .random_condition(a, conditional, block)
    .estimate_result(a, x, paste0(prefix, "[", labels, "]"), component, title, probs, !is.null(event), event)
  }
  if (length(a$mv$blocks)) {
    keys <- names(a$mv$blocks)
    component <- .component_key(a$mv, component)
    if (!component %in% c("all", "total", keys)) .invalid("Unknown random-effect component.")
    if (!expand && component == "total" && length(keys) > 1L) .require_expansion()
    shifts <- .effect_draws(a, bias_adjusted)$parts
    if (component == "total") {
      if (expand) return(component_draws(Reduce("+", shifts), "u"))
      index <- .group_output(a, a$mv$terms[[1L]], FALSE, 1L)
      return(component_draws(shifts[[1L]][, index$rows, drop = FALSE], "u", index$labels))
    }
    if (component != "all") keys <- component
    parts <- lapply(keys, function(key) {
      index <- .group_output(a, a$mv$terms[[key]], expand, match(key, names(a$mv$terms)))
      id <- .component_labels(a$mv, key, "id")
      component_draws(shifts[[key]][, index$rows, drop = FALSE], paste0("u_", id), index$labels, id, key)
    })
    names(parts) <- .component_labels(a$mv, keys, "id")
    if (component != "all") return(parts[[1L]])
  } else {
    shifts <- .effect_draws(a, bias_adjusted)$parts
    total <- Reduce("+", shifts)
    if (component == "total") {
      if (!expand && !is.null(a$cluster)) .require_expansion()
      return(component_draws(total, "u"))
    }
    if (is.null(a$cluster)) {
      parts <- list(estimate = component_draws(total, "u"))
    } else {
      between <- shifts$cluster
      if (component == "estimate") return(component_draws(shifts$estimate, "u_estimate", key = "estimate"))
      labels <- if (is.null(a$cluster_label)) a$cluster else a$cluster_label
      index <- .group_output(a, factor(labels, levels = unique(labels)), expand)
      parts <- list(cluster = component_draws(between[, index$rows, drop = FALSE], "u_cluster", index$labels, "cluster"),
                    estimate = component_draws(shifts$estimate, "u_estimate", key = "estimate"))
    }
  }
  if (component != "all") {
    if (!component %in% names(parts)) .invalid("Unknown random-effect component.")
    return(parts[[component]])
  }
  if (simplify && length(parts) == 1L) parts[[1L]] else .new_brma_samples_list(parts)
}

# Members retain all fitted location terms and only their own bias column.
# Model and estimand in `.reference_variance()`.
.design_classes <- function(a, rows, omit_fixed_intercept = FALSE) {
  key <- rep("location", length(rows))
  if (!is.null(a$bias)) {
    mechanism <- a$bias$kind[a$draws[rows, "bias_indicator"]]
    regression <- mechanism %in% c("PET", "PEESE")
    key[regression] <- mechanism[regression]
  }
  design <- a$design$matrix
  terms <- a$design$terms
  intercept <- a$priors[["mu_intercept"]]
  if (omit_fixed_intercept && !is.null(intercept) && intercept$distribution == "point" &&
      intercept$parameters$location == 0 && is.null(a$nulls[["mu_intercept"]])) {
    design <- design[, terms != "intercept", drop = FALSE]
    terms <- terms[terms != "intercept"]
  }
  lapply(split(seq_along(rows), key), function(positions) {
    id <- key[positions[1L]]
    if (id != "location") {
      column <- a$bias$sign * (!a$bias$exempt) * (if (id == "PET") a$se else a$se^2)
      design <- cbind(design, column)
      terms <- c(terms, id)
      colnames(design)[ncol(design)] <- id
    }
    list(index = positions, X = design, terms = terms)
  })
}

# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Typical sampling variance
#'
#' Provides the regression reference for relative heterogeneity.
#'
#' @section Model and estimand of typical variance:
#' For independent sampling errors with \eqn{S=\mathrm{diag}(s_i^2)}
#' and fitted design \eqn{X}, put \eqn{W=S^{-1}} and let \eqn{P} denote the
#' residual precision of weighted least squares. The typical variance
#' is \eqn{(K-\mathrm{rank}(X))/\mathrm{tr}(P)}.
#'
#' @section Derivation:
#' 1. Keep the fitted location columns and append only the member's
#'    signed PET or PEESE column with exempt entries zero.
#' 2. QR of \eqn{W^{1/2}X} gives an orthonormal residual basis \eqn{Q} with
#'    `df` columns. Whitening, projecting and mapping back gives
#'    \eqn{P=W^{1/2}QQ^TW^{1/2}}. Its trace is the sum of squares of
#'    `residual_space` divided rowwise by `a`'s SEs.
#'
#' @section What must not change:
#' Use sampling SEs without case powers. A supplied sampling covariance or
#' invalid SEs make every reference missing. A represented design with zero
#' residual degrees of freedom makes only its own references missing. `I2`
#' and `H2` then average over the other models, and are omitted without any.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' * `tests/testthat/test-maths-prediction.R`
#' * `tests/testthat/test-estimates.R`
#'
#' @param a Prepared analysis.
#' @param rows Posterior indices.
#' @return Typical variance per draw or missing values.
#' @noRd
.reference_variance <- function(a, rows) {
  reference <- rep(NA_real_, length(rows))
  if (!is.null(a$V) || any(!is.finite(a$se) | a$se <= 0)) return(reference)
  for (group in .design_classes(a, rows)) {
    basis <- qr(group$X / a$se)
    df <- length(a$se) - basis$rank
    if (!df) next
    residual_space <- qr.Q(basis, complete = TRUE)[, basis$rank + seq_len(df), drop = FALSE]
    reference[group$index] <- df / sum((residual_space / a$se)^2)
  }
  reference
}

# Covariance entries are indexed by (i,j), including diagonal entries
# exactly once. Bilinear forms recover the original basis after centering.
# Model and estimand in `.random_measures()`.
.covariance_product <- function(weights, pairs, left, right = left) {
  i <- pairs[, 1L]
  j <- pairs[, 2L]
  coefficient <- left[i] * right[j] + (i != j) * left[j] * right[i]
  drop(weights %*% coefficient)
}

# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Coefficient SDs, correlations and variance shares
#'
#' Supplies random formula coordinates for summaries, plot selectors and draws.
#'
#' @section Model and estimand of random coefficient summaries:
#' At one posterior row let the fitted random coefficient vector be
#' \eqn{N(0,t_i^2G)} at row scale \eqn{t_i}. For reported basis \eqn{B}, the
#' coefficient covariance is \eqn{t_i^2 BGB^T}. Report the SDs and correlations
#' of the contrasts that `BayesTools::bt_random_coefficients()` lists and the
#' fraction of parent variance assigned to each child.
#' The common anchor is \eqn{\sqrt{\overline{t_i^2}}}.
#'
#' @section Derivation:
#' 1. Pass `plan` and block `draws` to `BayesTools::bt_covariance_at()`
#'    for the unique entries of \eqn{G} and relative SDs. Use identity for
#'    standardized coefficients or `BayesTools::bt_basis()` for raw units.
#'    With `at_mean`, keep the diagonal of this basis, which is the basis with the centers
#'    \eqn{c} set to zero. The coefficients are then those of \eqn{x-c}, so that the
#'    intercept is at the mean of centered predictors.
#'    For an incomplete hierarchy expand each \eqn{(x-c)/s=x/s-c/s}
#'    in each product and retain the coefficients of declared monomials.
#' 2. For rows \eqn{l,r} of `basis` use symmetry in `.covariance_product()`.
#'    \deqn{l^T G r=\sum_{i\le j}G_{ij}(l_i r_j+1\{i\ne j\}l_j r_i).}
#'    `BayesTools::bt_random_values()` uses it for the weights `left` and
#'    `right` of each quantity. Multiply a squared SD by the mean squared
#'    scale over the applicable rows (indicator cell if populated, all
#'    rows otherwise). The SD of a centered factor is missing if its levels
#'    have different SDs in original units.
#'    For a structured block with one correlation parameter, report
#'    that parameter on its defined rows. For example, an AR(1) block
#'    reports the lag-one parameter, even for designs with longer lags.
#' 3. For block variance \eqn{v_j} use its own mean squared scale or the
#'    common mean square times its share. For each parent recompute
#'    \eqn{v_+=\sum v_j} and \eqn{v_j/v_+}. Within a coefficient allocation
#'    divide squared relative SDs by `variance_multiplier`.
#'
#' @section What must not change:
#' Keep missing correlations and shares at undefined denominators.
#' Preserve the distinction between coefficient SDs and row projections.
#'
#' @section Decisions:
#' * `2026-10-26-one-predictor-scale-per-summary`
#' * `2026-10-26-unavailable-original-units-are-missing`
#' * `2027-01-01-two-modes-of-factor-summaries`
#' * `2027-01-01-adjusted-heterogeneity-at-the-mean`
#'
#' @section Checks:
#' * `tests/testthat/test-estimates.R`
#' * `tests/testthat/test-coefficient-coding.R`
#' * `tests/testthat/test-round2-architecture.R`
#'
#' @param a Prepared analysis.
#' @param tau Block scale matrix.
#' @param standardized Use the fitted basis.
#' @param all_coordinates Include derived coordinates.
#' @param block Random block index.
#' @param at_mean Use the units of the predictors but the origin of the fitted model.
#' @return Named vectors of posterior quantities.
#' @noRd
.random_measures <- function(a, tau, standardized = FALSE, all_coordinates = FALSE, block = 1L, coding = "effects", at_mean = FALSE) {
  plan <- .effect_plan(a, block)
  draws <- if (is.null(a$mv$components)) a$draws else .mv_block_draws(a, a$draws, block)
  law <- BayesTools::bt_covariance_at(plan, draws)
  heterogeneous <- .mean_variance_anchor(a, block)
  common <- rowMeans(tau^2)
  result <- if (heterogeneous) {
    list(tau_common = sqrt(common), tau2_common = common)
  } else list(tau = sqrt(common), tau2 = common)
  p <- length(plan$labels)
  basis <- if (!standardized && !is.null(plan$design)) .random_basis(plan$design)
  # The centers enter only off the diagonal
  if (at_mean && !is.null(basis)) basis <- diag(diag(basis), p)
  quantities <- .plan_quantities(plan, standardized, coding, if (at_mean) basis)
  covariance <- function(x, y) .covariance_product(law$weights, plan$pairs, x, y)
  missing <- rep(NA_real_, nrow(tau))
  if (NROW(basis) > p && all_coordinates) {
    derived <- covariance(basis[p + 1L, ], basis[p + 1L, ])
    if (any(derived < 0)) .numeric_error("Negative variance of a derived random intercept.")
    result[["tau(intercept)"]] <- sqrt(common * derived)
    result[["tau2(intercept)"]] <- common * derived
  }
  indicator <- .is_independent_cell_plan(plan)
  label <- function(name, j) paste0(name, "(", .sd_labels(plan)[j], ")")
  columns <- .sd_columns(plan)
  sds <- Filter(function(quantity) quantity$type == "sd", quantities)
  # a factor has one SD for its levels, which the SDs of its contrasts scale
  factors <- length(plan$units) || plan$type == "id" && any(vapply(sds, function(quantity) length(quantity$own[[1L]]) > 1L, NA))
  if (heterogeneous || all_coordinates || factors) {
    variances <- lapply(sds, function(quantity) {
      relative <- BayesTools::bt_random_values(quantity, covariance)^2
      if (ncol(tau) == 1L) return(as.numeric(tau[, 1L])^2 * relative)
      rows <- if (indicator) which(plan$Z[, quantity$own[[1L]][1L]] == 1) else seq_len(ncol(tau))
      # A level without rows keeps its SD, averaged over the scales of all rows.
      if (!length(rows)) rows <- seq_len(ncol(tau))
      rowMeans(tau[, rows, drop = FALSE]^2) * relative
    })
    # The levels of a factor can have different SDs in original units.
    omitted <- grep("^tau", attr(quantities, "omitted"), value = TRUE)
    if (length(omitted)) {
      variances[omitted] <- list(missing)
      variances <- variances[paste0("tau(", .sd_labels(plan), ")")]
    }
    if (all_coordinates || heterogeneous || length(.sd_labels(plan)) < 2L) {
      result[names(variances)] <- lapply(variances, sqrt)
      result[sub("^tau", "tau2", names(variances))] <- variances
    }
  }
  defined <- if (is.null(plan$cor_id) || !is.null(a$mv$components) || !is.null(a$component_scale)) {
    common > 0
  } else .correlation_defined(a, plan$cor_id)
  if (!is.null(plan$cor_id) && plan$type != "us") {
    rho <- draws[, plan$cor_id]
    rho[!defined] <- NA_real_
    result[[plan$cor_label]] <- rho
  } else {
    for (quantity in names(quantities)[vapply(quantities, function(quantity) quantity$type != "sd", NA)]) {
      rho <- BayesTools::bt_random_values(quantities[[quantity]], covariance)
      rho[!defined] <- NA_real_
      result[[quantity]] <- rho
    }
    for (quantity in grep("^rho", attr(quantities, "omitted"), value = TRUE)) result[[quantity]] <- missing
  }
  if (heterogeneous && (indicator || all_coordinates)) {
    for (j in seq_along(columns)) result[[label("tau_mult", j)]] <- law$sd[,columns[j]]
    for (j in seq_along(columns)) result[[label("tau2_mult", j)]] <- law$sd[,columns[j]]^2
  }
  if (heterogeneous && (!indicator || all_coordinates)) {
    for (j in seq_along(columns)) {
      share <- law$sd[,columns[j]]^2 / plan$variance_multiplier
      share[common == 0] <- NA_real_
      result[[label("tau2_prop", j)]] <- share
    }
  }
  attr(result, "omitted") <- attr(quantities, "omitted")
  result
}

# Model and estimand in `.random_measures()`.
.block_variances <- function(a, tau) {
  if (is.list(tau)) return(do.call(cbind, lapply(tau, function(x) rowMeans(x^2))))
  .mv_shares(a, a$draws) * rowMeans(tau^2)
}

# Model and estimand in `.random_measures()`.
.allocation_measures <- function(a, variances, keys = names(a$mv$blocks)) {
  tau2 <- rowSums(variances)
  result <- list(tau_total = sqrt(tau2), tau2_total = tau2)
  shares <- variances / tau2
  for (j in seq_along(keys)) {
    share <- shares[, j]
    share[tau2 == 0] <- NA_real_
    result[[paste0("tau2_prop(", keys[j], ")")]] <- share
  }
  result
}

.nested_leaf_labels <- function(mv, sub_idx, owner_label, public = TRUE) {
  keys <- names(mv$blocks)[sub_idx]
  if (!public) return(keys)
  pub <- .component_labels(mv, keys)
  pref <- paste0(owner_label, ": ")
  vapply(pub, function(lbl) {
    if (startsWith(lbl, pref)) substring(lbl, nchar(pref) + 1L) else lbl
  }, character(1L), USE.NAMES = FALSE)
}

# One sample matrix exposes the coordinate names used by influence,
# plotting and posterior views. Undefined shares and correlations remain
# missing in the original rows. The caller chooses its conditioning event.
# Model and estimand in `.random_measures()`.
.random_quantities <- function(a, standardized = FALSE, public = FALSE, coding = "effects") {
  tau <- .intercept_scales(a)
  keys <- names(a$mv$blocks)
  if (public) keys <- .component_labels(a$mv, keys)
  if (!is.null(a$mv$structure)) {
    result <- .random_measures(a, .block_sd(tau, 1L), standardized, all_coordinates = TRUE, coding = coding)
  } else if (length(keys) > 1L) {
    variances <- .block_variances(a, tau)
    result <- .allocation_measures(a, variances, keys)
    shares <- if (!is.list(tau)) .mv_shares(a, a$draws)
    for (j in seq_along(keys)) {
      variance <- variances[, j]
      result[[paste0("tau(", keys[j], ")")]] <- sqrt(variance)
      result[[paste0("tau2(", keys[j], ")")]] <- variance
      if (!is.null(.effect_plan(a, j))) {
        sd <- if (is.list(tau)) tau[[j]] else tau * sqrt(shares[, j])
        block <- .random_measures(a, sd, standardized, all_coordinates = TRUE, block = j, coding = coding)
        names(block) <- paste0(keys[j], ": ", names(block))
        result <- c(result, block)
      }
    }
    if (.is_auto_nested_multiform(a)) {
      owners <- a$mv$component_plan$owners
      top_labels <- if (public) .canonical_parent_names(a$mv) else a$mv$component_names
      if (length(top_labels) == max(owners)) {
        form_var <- do.call(cbind, lapply(seq_along(top_labels), function(f) {
          rowSums(variances[, owners == f, drop = FALSE])
        }))
        alloc_top <- .allocation_measures(a, form_var, top_labels)
        for (f in seq_along(top_labels)) {
          sub_idx <- which(owners == f)
          if (length(sub_idx) <= 1L) next
          lbl <- top_labels[f]
          if (!lbl %in% keys) {
            result[[paste0("tau2_prop(", lbl, ")")]] <- alloc_top[[paste0("tau2_prop(", lbl, ")")]]
            result[[paste0("tau(", lbl, ")")]] <- sqrt(form_var[, f])
            result[[paste0("tau2(", lbl, ")")]] <- form_var[, f]
          }
          sub_keys <- .nested_leaf_labels(a$mv, sub_idx, lbl, public = public)
          sub_alloc <- .allocation_measures(a, variances[, sub_idx, drop = FALSE], sub_keys)
          names(sub_alloc) <- paste0(lbl, ": ", names(sub_alloc))
          result <- c(result, sub_alloc)
        }
      }
    } else if (!is.null(a$component_scale) && length(a$component_scale$roots) > 1L) {
      raw_keys <- names(a$mv$blocks)
      for (root in a$component_scale$roots) {
        if (length(root$blocks) <= 1L) next
        sub_idx <- match(root$blocks, raw_keys)
        lbl <- .scale_root_label(a, root)
        sub_keys <- .nested_leaf_labels(a$mv, sub_idx, lbl, public = public)
        sub_alloc <- .allocation_measures(a, variances[, sub_idx, drop = FALSE], sub_keys)
        names(sub_alloc) <- paste0(lbl, ": ", names(sub_alloc))
        if (length(root$ids) > 0L) {
          sub_alloc <- sub_alloc[grepl(": tau2_prop\\(", names(sub_alloc))]
        }
        result <- c(result, sub_alloc)
      }
    }
  } else {
    common <- rowMeans(.block_sd(tau, 1L)^2)
    result <- list(tau = sqrt(common), tau2 = common)
    if (!is.null(a$cluster) && is.null(a$mv)) {
      rho <- a$draws[, "rho"]
      result[["tau(within)"]] <- sqrt(common * (1 - rho))
      result[["tau(between)"]] <- sqrt(common * rho)
      result$rho <- rho
    }
  }
  do.call(cbind, result)
}

# Whether the fitting call scaled the predictors of the design, so that its
# intercept is at their mean
.at_predictor_mean <- function(design) {
  any(design$center != 0) || any(design$scale != 1) || !is.null(design$shift) ||
    any(vapply(design$parts, .at_predictor_mean, logical(1L)))
}

# The value of the continuous predictors at the intercept. A term such as
# log(x) or poly(x, 2) is at its own mean or zero, and not x.
.fitted_origin <- function(design, at_mean = .at_predictor_mean(design), owner = "") {
  terms <- grep("(", names(design$numeric), fixed = TRUE, value = TRUE)
  paste(if (length(terms)) paste0("continuous terms", owner, ", such as ", terms[1L], ",") else paste0("continuous predictors", owner),
        if (at_mean) "at their mean" else "at zero")
}

.scale_baseline_footnote <- function(design, target_label = "Heterogeneity") {
  if (is.null(design) || !length(setdiff(design$terms, "intercept"))) return(character(0))
  paste0(target_label, " corresponds to the scale formula intercept",
         if (length(design$numeric)) paste0(" with ", .fitted_origin(design)),
         ". Use pooled_heterogeneity() for the sample average.")
}

.nested_chain_label <- function(labels) {
  if (length(labels) < 2L) return(NULL)
  parts <- strsplit(labels, ":", fixed = TRUE)
  lens <- lengths(parts)
  if (!identical(sort(lens), seq_len(length(labels)))) return(NULL)
  longest <- parts[[which.max(lens)]]
  for (p in parts) {
    if (!identical(p, longest[seq_len(length(p))])) return(NULL)
  }
  paste(longest, collapse = "/")
}

# The SDs of the random effects, those with predictors at the origin of the
# fitted design, as in summary_heterogeneity(). It is the mean of a predictor
# that the fitting call scaled, and zero otherwise.
.intercept_scales <- function(a) {
  if (is.null(a$component_scale)) {
    if (!length(setdiff(a$scale$terms, "intercept"))) return(.prediction_scales(a))
    return(matrix(a$draws[, "tau"], ncol = 1L))
  }
  tau <- .prediction_scales(a)
  shares <- .mv_shares(a, a$draws)
  for (j in seq_along(tau)) {
    root <- a$component_scale$roots[[a$component_scale$block_root[j]]]
    if (!length(root$ids) || length(root$axis_ids)) next
    tau[[j]] <- matrix(a$draws[, root$id] * sqrt(shares[, j]), ncol = 1L)
  }
  tau
}

# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Absolute and relative heterogeneity
#'
#' Produces the posterior tables of `summary_heterogeneity()`.
#'
#' @section Model and estimand of heterogeneity summaries:
#' For independent sampling with variance \eqn{s_i^2} and Gaussian latent
#' variation \eqn{v_i}, relative heterogeneity uses the typical sampling
#' variance \eqn{v_0} of `.reference_variance()`. Under scale regression use the
#' squared SD at the intercept of the fitted design, which is at the mean of centered
#' predictors. Otherwise use the relevant fitted variances.
#' At each posterior draw report
#' \deqn{\tau^2=\bar v,\quad \tau=\sqrt{\bar v},\quad I^2=\frac{100}{K}\sum_i\frac{v_i}{v_i+v_0},\quad H^2=1+\bar v/v_0.}
#'
#' @section Derivation:
#' 1. Add independent variances for a total. The first of several tables adds
#'    the mean squared block scales, before the random designs apply. If the predictors
#'    or the known covariance matrices of the random effects give them another average
#'    variance over the estimates (`.design_changes_total()`), `component = "total"` of a model
#'    without scale predictors is this average, `tau_average`, from the row projections of `.row_scale()`.
#'    `.random_measures()` supplies coefficient summaries.
#' 2. Divide each heterogeneity variance by its total with sampling
#'    variance for `I2`. Averaging total divided by sampling variance gives
#'    `H2`. A cluster share \eqn{\rho} partitions variance and `I2` in
#'    proportions \eqn{1-\rho} and \eqn{\rho}. Take square roots after splitting.
#' 3. `.heterogeneity_table()` passes the columns and distinct `probs` to
#'    `BayesTools::bt_summary()` for means, SDs and quantiles, excluding
#'    undefined entries columnwise and restoring probability order.
#'
#' @section What must not change:
#' Relative measures require a defined reference. A zero variance is
#' a real observation for SD summaries even if a share is undefined.
#'
#' @section Decisions:
#' * `2026-12-29-heterogeneity-at-the-scale-intercept`
#' * `2026-10-25-pooled-heterogeneity-is-the-mean-sd`
#' * `2026-12-31-two-totals-of-heterogeneity`
#' * `2027-01-01-adjusted-heterogeneity-at-the-mean`
#'
#' @section Checks:
#' * `tests/testthat/test-estimates.R`
#' * `tests/testthat/test-maths-prediction.R`
#'
#' @param object Fitted analysis.
#' @param probs Summary probabilities.
#' @param component Requested block or total.
#' @param ... Method options.
#' @return One summary table or a set of tables.
#' @name summary_heterogeneity.brma
#' @noRd
NULL

#' @title Absolute and relative heterogeneity
#'
#' @description Computes the absolute heterogeneity (tau, tau^2) and relative
#' measures of heterogeneity (I^2, H^2) for a fitted brma object.
#'
#' @details Under location-scale models, \code{summary_heterogeneity()} reports
#' the adjusted heterogeneity, which is the SD at the intercept of the fitted scale
#' formula (while \code{pooled_heterogeneity()} reports the observed-sample average).
#' Continuous predictors are at their mean, and the contrasts decide how factors enter
#' the intercept. This is \code{exp(intercept)} of
#' \code{summary(object, standardized_coefficients = TRUE)}. With
#' \code{standardize_continuous_predictors = FALSE} the model is fitted to the
#' original values of the predictors, so that continuous predictors are at zero. A term such as
#' \code{log(x)} or \code{poly(x, 2)} is at its own mean or at zero, and not \code{x}. SDs and
#' correlations of random intercepts next to random slopes follow the same rule, and the
#' SDs of the slopes are in the original units. With an interaction of the random slopes, the
#' rule also applies to the SDs and correlations of the lower-order slopes. \code{summary()},
#' \code{hypothesis()} and plots show these random-effect quantities with the predictors at
#' zero, or at their mean with \code{standardized_coefficients = TRUE}. For models without scale predictors,
#' \code{summary_heterogeneity()} reports the root mean square SD and mean
#' variance across rows.
#'
#' A heterogeneity summary reports fitted variance shares or level-specific SDs
#' and the correlations of the fitted structure. For indicator levels with no
#' observed rows, the SD calculation uses the mean squared scale over all
#' retained rows. A factor with mean-difference or orthonormal contrasts has one
#' SD `tau(f)` of the deviation of a level from the average, its correlation with
#' the other coefficients for every level, such as `rho(intercept,f[dif: a])`, and
#' the multiple correlation `rho_total(intercept,f)`. The variance shares
#' `tau2_prop(f)` are those of the contrast columns, `tau(f{1})` of
#' `summary(coefficient_coding = "raw")`. With orthonormal contrasts of
#' \eqn{K} levels `tau(f)` is \eqn{\sqrt{(K-1)/K}} times this SD. If the
#' levels have different SDs in the original units of a predictor, as for
#' `diag(1 + f + f:x | study)` with `formula_parsing = "R"`, `tau(f)` is missing and a
#' note names it. For the SDs of the levels themselves and the correlations
#' between them fit `(0 + f | study)` with `formula_parsing = "R"`.
#' With several components, the first table summarizes total
#' variance and its allocation. `tau2_total` adds the mean squared SD of each random effect,
#' without the values of random slope predictors, and `tau_total` is its square root, as in
#' [summary.brma()] and [hypothesis()]. With \code{component =
#' "total"}, a model without scale predictors gives the
#' variance of the random effects averaged over the estimates. With random slopes, with levels that have
#' different SDs and with known covariance matrices in `R` that have unequal or non-unit variances, this average
#' depends on the data. If it differs from the sum, its rows are `tau2_average` and its square root
#' `tau_average`, which [summary_R2()] reports as `random` in models with moderators. Neither total includes
#' the variance that moderators explain. [pooled_heterogeneity()]
#' uses the average design. The summaries include all
#' sampled models. Where a measure is undefined at zero variance, the table
#' notes how many draws were omitted for that measure.
#'
#' I-squared is reported as a percentage. Dedicated cluster fits split
#' heterogeneity into within- and between-cluster contributions. The relative
#' heterogeneity measures use the typical sampling variance of the fitted
#' location design. This variance is the residual degrees of freedom divided by
#' the trace of the residual precision matrix computed with inverse sampling
#' variances, without case weights. The relative measures are omitted for a
#' saturated design, invalid sampling SEs or any fit with a sampling covariance
#' matrix, including diagonal `V`. The selected PET or PEESE branch determines
#' the regression column of a model-averaged draw.
#'
#' The `tau` and `tau2` rows are standard deviation and variance. In a dedicated
#' cluster fit, `rho` is the between-cluster fraction of heterogeneity variance.
#' The within and between variance rows split `tau2` using this fraction. When
#' available, `I2` gives the percentage of total variance due to heterogeneity
#' and `H2` the ratio of total to typical sampling variance. See
#' \insertCite{higgins2002quantifying;textual}{RoBMA}.
#'
#' @param object A fitted meta-analysis.
#'
#' @param probs Finite probabilities from zero to one for posterior quantiles.
#' Repeated probabilities are allowed. Use `NULL` to omit quantiles.
#'
#' @param component Use `"all"`, `"total"` or a fitted component name.
#'
#' @param ... Table display options for printing. Leave empty when computing the
#' summary.
#'
#' @param x A heterogeneity summary.
#'
#' @param digits Number of decimal places for printed values. The default is three.
#'
#' @param name Name of a summary field.
#'
#' @param i Field name or list index.
#'
#' @references \insertAllCited{}
#'
#' @return A `summary_heterogeneity.brma` table or a table set for multiple
#' components. The `estimates` field of a single summary returns that table.
#' Printing returns its input invisibly.
#'
#' @seealso [pooled_heterogeneity()], [as.data.frame.summary_heterogeneity.brma()]
#'
#' @examples
#' \dontrun{
#' if (requireNamespace("metadat", quietly = TRUE)) {
#'   data(dat.lehmann2018, package = "metadat")
#'   fit <- brma(
#'     yi      = yi,
#'     vi      = vi,
#'     data    = dat.lehmann2018,
#'     measure = "SMD",
#'     seed    = 1,
#'     silent  = TRUE
#'   )
#'
#'   summary_heterogeneity(fit)
#' }
#' }
#' @order 1
#' @rdname summary_heterogeneity.brma
#' @method summary_heterogeneity brma
summary_heterogeneity.brma <- function(object, probs = c(.025, .5, .975), component = "all", ...) {
  a <- .analysis(object)
  .no_dots(...)
  probs <- .estimate_probs(probs, allow_repeated = TRUE)

  # The adjusted estimates are at the intercept of the fitted scale formula,
  # and pooled_heterogeneity() averages over the estimates.
  has_global_scale <- !is.null(a$scale) && length(setdiff(a$scale$terms, "intercept")) > 0L
  has_comp_scale <- !is.null(a$component_scale) && !isTRUE(a$component_scale$explicit) &&
    any(vapply(a$component_scale$roots, function(r) isTRUE(r$targeted) && length(r$ids) > 0L, logical(1L)))

  if (!is.null(a$V)) {
    # Determine baseline per-block scales when location-scale is active
    block_keys <- names(a$mv$blocks)
    if (has_global_scale && length(block_keys) > 0L) {
      base_sd <- matrix(as.numeric(a$draws[, "tau"]), ncol = 1L)
      base_tgt <- if (length(block_keys) > 1L) "tau_total" else "tau"
      base_fn <- .scale_baseline_footnote(a$scale, target_label = base_tgt)
      shares <- if (length(block_keys) > 1L) .mv_shares(a, a$draws) else matrix(1, nrow(a$draws), 1L)
      base_blocks <- setNames(lapply(seq_along(block_keys), function(j) {
        base_sd * sqrt(shares[, j])
      }), block_keys)
      scales <- if (identical(component, "total")) {
        list(total = sqrt(Reduce("+", lapply(base_blocks, function(x) x^2))))
      } else {
        grp <- .scale_groups(a)
        sel_names <- .resolve_het_group(a, component, grp)
        setNames(lapply(sel_names, function(nm) {
          sqrt(Reduce("+", lapply(base_blocks[grp[[nm]]], function(x) x^2)))
        }), sel_names)
      }
      # The tables of single random effects have no total
      block_notes <- setNames(rep(list(if (base_tgt == "tau" || identical(component, "total")) base_fn else .scale_baseline_footnote(a$scale)),
                                  length(scales)), names(scales))
      total_note <- base_fn
      total_vars <- do.call(cbind, lapply(base_blocks, function(x) as.numeric(x)^2))
    } else if (has_comp_scale && length(block_keys) > 0L) {
      shares <- .mv_shares(a, a$draws)
      root_bases <- lapply(a$component_scale$roots, function(root) {
        list(values = matrix(as.numeric(a$draws[, root$id]), ncol = 1L),
             note = if (isTRUE(root$targeted) && length(root$ids) > 0L) {
               .scale_baseline_footnote(root$design, target_label = .scale_sd_label(a, root$id))
             } else character(0))
      })
      base_blocks <- setNames(lapply(seq_along(block_keys), function(j) {
        rb <- root_bases[[a$component_scale$block_root[j]]]
        rb$values * sqrt(shares[, j])
      }), block_keys)
      base_notes_by_blk <- setNames(lapply(seq_along(block_keys), function(j) {
        root_bases[[a$component_scale$block_root[j]]]$note
      }), block_keys)
      all_root_notes <- unique(unlist(lapply(root_bases, `[[`, "note"), use.names = FALSE))
      if (identical(component, "total")) {
        scales <- list(total = sqrt(Reduce("+", lapply(base_blocks, function(x) x^2))))
        block_notes <- list(total = all_root_notes)
      } else {
        grp <- .scale_groups(a)
        sel_names <- .resolve_het_group(a, component, grp)
        scales <- setNames(lapply(sel_names, function(nm) {
          sqrt(Reduce("+", lapply(base_blocks[grp[[nm]]], function(x) x^2)))
        }), sel_names)
        block_notes <- setNames(lapply(sel_names, function(nm) {
          unique(unlist(base_notes_by_blk[grp[[nm]]], use.names = FALSE))
        }), sel_names)
      }
      total_note <- all_root_notes
      total_vars <- do.call(cbind, lapply(base_blocks, function(x) as.numeric(x)^2))
    } else {
      scales <- .sd_components(a, component)
      block_notes <- setNames(rep(list(character(0)), length(scales)), names(scales))
      total_note <- character(0)
      total_vars <- if (length(block_keys) > 1L) .block_variances(a, .prediction_scales(a)) else NULL
    }

    result <- lapply(names(scales), function(id) {
      j <- match(id, block_keys)
      public <- .component_labels(a$mv, id, "id")
      extra_fn <- block_notes[[id]]
      if (id != "total" && !is.na(j) && !is.null(.effect_plan(a, j))) {
        measures <- .random_measures(a, scales[[id]], block = j, at_mean = TRUE)
        if ("tau_common" %in% names(measures)) extra_fn <- sub("^tau([(].*[)])? corresponds", "tau_common corresponds", extra_fn)
        extra_fn <- c(extra_fn, .random_mean_footnote(measures, .random_measures(a, scales[[id]], block = j), .effect_plan(a, j)$design))
        return(.heterogeneity_table(measures, probs, public, extra_footnotes = extra_fn))
      }
      average <- id == "total" && !has_global_scale && !has_comp_scale && .design_changes_total(a)
      tau2 <- rowMeans(if (average) .row_scale(a)^2 else scales[[id]]^2)
      measures <- if (average) {
        extra_fn <- c(extra_fn, paste0("'tau2_average' is the average variance of the random effects over the estimates, which depends on their predictors and known covariance matrices.",
                                       if (length(block_keys) > 1L) " 'tau2_total' adds the mean squared SD of each random effect instead."))
        list(tau_average = sqrt(tau2), tau2_average = tau2)
      } else if (id == "total" && length(block_keys) > 1L) {
        list(tau_total = sqrt(tau2), tau2_total = tau2)
      } else list(tau = sqrt(tau2), tau2 = tau2)
      # A total for one structured block retains its identifiable
      # correlations. A sum of independent components has no single rho.
      if (id == "total" && length(block_keys) == 1L && !is.null(a$mv$structure)) {
        block <- .random_measures(a, scales[[id]], at_mean = TRUE)
        measures <- c(measures, block[startsWith(names(block), "rho")])
        extra_fn <- c(extra_fn, .random_mean_footnote(measures, .random_measures(a, scales[[id]]), .effect_plan(a, 1L)$design))
      }
      .heterogeneity_table(measures, probs, public, extra_footnotes = extra_fn)
    })
    names(result) <- .component_labels(a$mv, names(scales), "id")
    if (length(result) == 1L) return(result[[1L]])
    labels <- .component_labels(a$mv, block_keys)
    allocation <- .allocation_measures(a, total_vars, labels)
    name <- if (!a$mv$independent && length(a$mv$prediction_groups[[1L]]$columns) > 1L) {
      paste(a$mv$prediction_groups[[1L]]$columns, collapse = "/")
    } else {
      chain_lbl <- .nested_chain_label(names(result))
      if (!is.null(chain_lbl)) chain_lbl else paste(names(result), collapse = "+")
    }
    if (.design_changes_total(a)) {
      total_note <- c(total_note, paste0("'tau2_total' adds the mean squared SD of each random effect. Their average variance over the estimates also depends on the predictors and known covariance matrices of the random effects",
                                         if (!has_global_scale && !has_comp_scale) ", see component = \"total\"", "."))
    }
    top_tbl <- .heterogeneity_table(allocation, probs, name, extra_footnotes = total_note)
    all_tables <- c(setNames(list(top_tbl), name), result)
    out_set <- BayesTools::bt_table_set(tables = all_tables, id = "summary_heterogeneity.brma_list", title = NULL)
    class(out_set) <- c("summary_heterogeneity.brma_list", class(out_set))
    return(out_set)
  }

  # Univariate / cluster (non-mv) models
  if (is.null(component)) component <- "all"
  if (!is.character(component) || length(component) != 1L || is.na(component)) {
    .invalid("Select a single heterogeneity component.")
  }
  if (!component %in% c("tau", "total", "all")) .invalid("Unknown heterogeneity component.")
  if (has_global_scale) {
    variance <- matrix(as.numeric(a$draws[, "tau"])^2, ncol = 1L)
    extra_fn <- .scale_baseline_footnote(a$scale, target_label = "tau")
  } else {
    scales <- .sd_components(a, component)
    variance <- scales[[1L]]^2
    extra_fn <- character(0)
  }
  total <- rowMeans(variance)
  measures <- list(tau = sqrt(total), tau2 = total)
  if (!is.null(a$cluster)) {
    rho <- a$draws[, "rho"]
    measures <- list(tau = sqrt(total), rho = rho,
                     "tau [within]" = sqrt(total * (1 - rho)), "tau [between]" = sqrt(total * rho),
                     tau2 = total, "tau2 [within]" = total * (1 - rho), "tau2 [between]" = total * rho)
  }
  reference <- .reference_variance(a, seq_len(nrow(variance)))
  if (!all(is.na(reference))) {
    measures$I2 <- 100 * rowMeans(variance / (variance + reference))
    if (!is.null(a$cluster)) {
      measures[["I2 [within]"]] <- measures$I2 * (1 - rho)
      measures[["I2 [between]"]] <- measures$I2 * rho
    }
    measures$H2 <- 1 + total / reference
  }
  .heterogeneity_table(measures, probs, "heterogeneity", extra_footnotes = extra_fn)
}

# Names the SDs and correlations that differ from those with the predictors at
# zero, which summary() shows. With an interaction these are also the lower-order slopes.
# A variance follows its SD.
.random_mean_footnote <- function(measures, at_zero, design) {
  shown <- grep("^(tau|rho)[(]", names(measures), value = TRUE)
  shown <- shown[!vapply(shown, function(name) name %in% names(at_zero) && isTRUE(all.equal(measures[[name]], at_zero[[name]])), NA)]
  if (!length(shown)) return(character(0))
  paste0(paste(shown, collapse = ", "), if (length(shown) > 1L) " correspond" else " corresponds",
         " to ", .fitted_origin(design, TRUE, " of the random effects"), ".")
}

# Whether the predictors or known covariance matrices of the random effects give them
# another average variance over the estimates than the sum of their mean squared SDs.
# Model and estimand in `summary_heterogeneity.brma()`.
.design_changes_total <- function(a) {
  if (!length(a$mv$blocks)) return(FALSE)
  tau <- .prediction_scales(a)
  parameter <- rowSums(.block_variances(a, tau))
  average <- rowMeans(Reduce("+", .prediction_variances(a, NULL, tau)))
  any(abs(average - parameter) > 1e-8 * parameter)
}

# Model and estimand in `summary_heterogeneity.brma()`.
.heterogeneity_table <- function(measures, probs, component, extra_footnotes = character(0), title = NULL,
                                 role = "sd", omitted = "with zero variance") {
  prob_chr <- as.character(probs)
  prob_cols <- make.unique(prob_chr)
  distinct <- unique(probs)
  df <- BayesTools::bt_summary(do.call(cbind, measures), distinct, na.rm = TRUE)[c(2:3, 3L + match(probs, distinct))]
  names(df) <- c("Mean", "SD", prob_cols)
  param_names <- names(measures)

  col_specs <- list(
    BayesTools::bt_column_spec("Mean", "Mean", type = "number"),
    BayesTools::bt_column_spec("SD", "SD", type = "number")
  )
  for (k in seq_along(probs)) {
    p_nm <- prob_chr[k]
    col_specs[[length(col_specs) + 1L]] <- BayesTools::bt_column_spec(
      name = prob_cols[k], title = p_nm, type = "number",
      overtitle = if (length(probs) >= 2L) paste0(round(100 * (max(probs) - min(probs))), "% CI") else NULL,
      interval = list(kind = "CI", probability = probs[k]),
      export_name = paste0("CI_", p_nm)
    )
  }

  roles <- vapply(param_names, .infer_param_role, character(1L), fallback = role)
  roles[param_names %in% c("R2", "R2 (prior)")] <- "share"
  rows_df <- data.frame(
    id = paste0(component, ":", seq_along(param_names)),
    component = rep(component, length(param_names)),
    parameter = param_names,
    label = param_names,
    role = roles,
    stringsAsFactors = FALSE
  )

  fn <- character(0)
  undefined <- vapply(measures, function(x) sum(is.na(x)), integer(1L))
  different <- intersect(param_names, attr(measures, "omitted"))
  undefined[different] <- 0L
  if (length(different)) fn <- .omitted_note(different)
  if (any(undefined > 0L)) {
    ids <- names(undefined)[undefined > 0L]
    reason <- ifelse(grepl("^[IH]2", ids), "of models with as many coefficients as estimates.", paste0(omitted, "."))
    fn <- c(fn, paste(ids, "omits", undefined[ids], "draws", reason))
  }
  fn <- unique(c(fn, extra_footnotes[nzchar(extra_footnotes)]))

  hdr <- if (!is.null(title)) title else if (!is.null(component) && !identical(component, "heterogeneity")) {
    paste0("Heterogeneity Estimates (", component, ")")
  } else {
    "Heterogeneity Estimates"
  }
  tbl <- BayesTools::bt_table(
    id = component,
    data = df,
    columns = col_specs,
    rows = rows_df,
    title = hdr,
    component = component,
    footnotes = fn,
    metadata = list(intervals = prob_chr)
  )
  class(tbl) <- c("summary_heterogeneity.brma", class(tbl))
  tbl
}

#' @rdname summary_heterogeneity.brma
#' @method $ summary_heterogeneity.brma
#' @order 2
`$.summary_heterogeneity.brma` <- function(x, name) {
  if (identical(name, "estimates")) return(x)
  NextMethod("$")
}

#' @rdname summary_heterogeneity.brma
#' @method [[ summary_heterogeneity.brma
#' @order 2
`[[.summary_heterogeneity.brma` <- function(x, i, ...) {
  if (...length() == 0L && identical(i, "estimates")) return(x)
  NextMethod("[[")
}

#' @title Print a heterogeneity summary
#'
#' @description Prints the heterogeneity summary table.
#'
#' @param x A heterogeneity summary.
#'
#' @param digits Number of decimal places for printed values. The default is three.
#'
#' @param ... Table display options such as `scientific` and `na.print`.
#'
#' @return The print method returns its input invisibly.
#' @method print summary_heterogeneity.brma
print.summary_heterogeneity.brma <- function(x, digits = NULL, ...) {
  digits <- .validate_digits(digits, allow_null = TRUE)
  dots <- .check_print_dots(list(...), summary_args = c("probs", "component"), extra_display = "scientific")
  na_str <- if (is.null(dots$na.print)) "-" else dots$na.print
  sci <- if (is.null(dots$scientific)) TRUE else .flag(dots$scientific, "scientific")
  dots$na.print <- NULL
  dots$scientific <- NULL
  cat("\n")
  printer <- utils::getS3method("print", "bt_table")
  do.call(printer, c(list(x, digits = digits, scientific = sci, na.print = na_str), dots))
  invisible(x)
}

#' @rdname summary_heterogeneity.brma
#' @method print summary_heterogeneity.brma_list
#' @order 2
print.summary_heterogeneity.brma_list <- function(x, digits = NULL, ...) {
  digits <- .validate_digits(digits, allow_null = TRUE)
  dots <- .check_print_dots(list(...), summary_args = c("probs", "component"), extra_display = "scientific")
  na_str <- if (is.null(dots$na.print)) "-" else dots$na.print
  sci <- if (is.null(dots$scientific)) TRUE else .flag(dots$scientific, "scientific")
  dots$na.print <- NULL
  dots$scientific <- NULL
  cat("\n")
  printer <- utils::getS3method("print", "bt_table_set")
  do.call(printer, c(list(x, digits = digits, scientific = sci, na.print = na_str), dots))
  invisible(x)
}

#' @title Convert Heterogeneity Summaries to Data Frames
#'
#' @description Converts heterogeneity summaries to plain long data frames with
#' leading \code{component} and \code{parameter} columns. A multi-component
#' result can instead be returned as a named list with \code{format = "list"}.
#'
#' @param x A heterogeneity summary.
#'
#' @param row.names Optional row names for one output table.
#'
#' @param optional Keep original column names for a single table.
#'
#' @param stringsAsFactors Convert character columns to factors.
#'
#' @param ... Unused.
#'
#' @param format One combined long data frame or a named list of tables.
#'
#' @return A data frame or a named list of data frames. The estimate columns
#' give `Mean`, `SD` and one `CI_` column per requested probability. Consult
#' the printed summary for baseline and omitted-draw notes.
#'
#' @seealso [summary_heterogeneity()]
#' @order 1
#' @rdname as.data.frame.summary_heterogeneity.brma
#' @method as.data.frame summary_heterogeneity.brma
as.data.frame.summary_heterogeneity.brma <- function(x, row.names = NULL, optional = FALSE,
                                                      stringsAsFactors = FALSE, ...) {
  .postfit_dots(list(...), "as.data.frame.summary_heterogeneity.brma()", character())
  .flag(stringsAsFactors, "stringsAsFactors")
  df <- utils::getS3method("as.data.frame", "bt_table")(x, row.names = row.names, optional = optional,
                                                        stringsAsFactors = FALSE)
  if (!optional) names(df) <- make.names(names(df), unique = TRUE)
  if (stringsAsFactors) {
    for (id in names(df)) if (is.character(df[[id]])) df[[id]] <- factor(df[[id]])
  }
  df
}

#' @rdname as.data.frame.summary_heterogeneity.brma
#' @method as.data.frame summary_heterogeneity.brma_list
#' @order 2
as.data.frame.summary_heterogeneity.brma_list <- function(x, row.names = NULL, optional = FALSE,
                                                           format = c("long", "list"),
                                                           stringsAsFactors = FALSE, ...) {
  .no_dots(...)
  format <- match.arg(format)
  .flag(stringsAsFactors, "stringsAsFactors")
  if (format == "list" && !is.null(row.names)) .invalid("Row names require a single data frame.")
  tbls <- .subset2(x, "tables")
  if (format == "list") {
    return(lapply(tbls, function(tb) as.data.frame(tb, optional = optional, stringsAsFactors = stringsAsFactors)))
  }
  df <- NextMethod("as.data.frame")
  if (!optional) names(df) <- make.names(names(df), unique = TRUE)
  if (stringsAsFactors) {
    for (id in names(df)) if (is.character(df[[id]])) df[[id]] <- factor(df[[id]])
  }
  df
}

# The total heterogeneity and the share of its variance that prior_R2() describes
# Model and estimand in .division_target().
.total_draws <- function(a) {
  parts <- BayesTools::bt_total_budget_draws(a$budget, a$draws)
  cbind(total_heterogeneity = parts$total, R2 = parts$R2)
}

# The draws of models that define them. A share is conditional on a moderator.
# Model and estimand in .division_target().
.conditional_total_draws <- function(a) {
  states <- .division_states(a)
  draws <- .total_draws(a)
  draws[!states[, a$budget$id], ] <- NA_real_
  draws[rowSums(states) < 2, "R2"] <- NA_real_
  draws
}

# Model and estimand in `.estimate_rows()`.
.heterogeneity_event <- function(a) {
  if (!is.null(a$component_scale)) {
    ids <- vapply(a$component_scale$roots, function(root) root$id, "")
    active <- ids[vapply(ids, function(id) .law_positive_prob(a$priors[[id]]) > 0, logical(1L))]
    return(rowSums(a$events[, active, drop = FALSE]) > 0L)
  }
  if (length(a$mv$switches) || length(a$mv$gate_paths)) return(.block_active(a, names(a$mv$blocks)))
  if (.heterogeneity_absent(a)) return(rep(FALSE, nrow(a$draws)))
  a$events[, "tau"]
}

# Every model fixes the common SD at zero
# Model and estimand in `.estimate_rows()`.
.heterogeneity_absent <- function(a) {
  law <- a$priors[["tau"]]
  !is.null(law) && !inherits(law, "bt_mixture") && law$distribution == "point" && law$lower == 0 && is.null(a$nulls[["tau"]])
}

# For an incomplete interaction hierarchy the full original-scale model
# requires extra lower-order terms. Retain the coefficients of the declared
# monomials by expanding each product directly. No missing row is treated as
# an intercept, and fitted predictions always use the full training design.
# Model and estimand in `.random_measures()`.
.random_basis <- function(design) {
  tryCatch(bt_basis(design), BayesTools_design_basis_unavailable = function(e) {
    columns <- design$columns
    n <- nrow(columns)
    result <- matrix(1, n, n)
    for (v in design$variables) {
      ranks <- columns[, v]
      # one column, or several of a transformation such as poly()
      own <- design$numeric[[v]]
      if (!length(own) || !all(own %in% names(design$center))) {
        result <- result * outer(ranks, ranks, "==")
      } else {
        H <- rbind(c(1, -design$center[own] / design$scale[own]), cbind(0, diag(1 / design$scale[own], length(own))))
        result <- result * H[ranks + 1L, ranks + 1L, drop = FALSE]
      }
    }
    result
  })
}
