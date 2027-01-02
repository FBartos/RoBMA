# Resolve public selectors before preparing plot data or printed laws.
.prior_selector <- function(parameter, parameter_mods, parameter_scale, component) {
  if (!is.character(component) || length(component) != 1L ||
      !component %in% c("auto", "mods", "location", "scale", "bias", "random")) {
    .invalid("Choose a prior component.")
  }
  if (component == "location") component <- "mods"
  if (!is.null(parameter_mods) || !is.null(parameter_scale)) {
    if (!is.null(parameter) || (!is.null(parameter_mods) && !is.null(parameter_scale))) {
      .invalid("Select a prior only once.")
    }
    target <- if (!is.null(parameter_mods)) "mods" else "scale"
    if (!component %in% c("auto", target)) {
      stop(errorCondition("The selected parameter and component do not agree.",
                          class = c("RoBMA_component_mismatch", "RoBMA_error"), call = NULL))
    }
    component <- target
    parameter <- if (target == "mods") parameter_mods else parameter_scale
  }
  if (!is.null(parameter) && (!is.character(parameter) || !length(parameter) ||
                             anyNA(parameter) || any(!nzchar(parameter)) || anyDuplicated(parameter))) {
    .invalid("Supply distinct nonempty parameter names.")
  }
  list(parameter = parameter, component = component)
}

# 'rows' selects some of the levels of a term.
# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Prior measure requested by a parameter label
#'
#' Selects the law for prior printing, plots and posterior overlays.
#'
#' @section Model and estimand of the prior of a reported parameter:
#' Let \eqn{M} denote a model or mixture branch with prior mass \eqn{\pi_m}
#' and declared parameter law \eqn{P_m}. For a reported quantity \eqn{g_m}
#' and the selected event \eqn{E}, the target prior is
#' \deqn{P(g\in A\mid E)=\frac{\sum_m\pi_m P_m(g_m\in A,E)}{\sum_m\pi_m P_m(E)}.}
#' Use prior weights also when the object has posterior draws.
#'
#' @section Derivation:
#' 1. For a standalone mixture `BayesTools::bt_components()` takes the law
#'    and supplies component laws and weights. For a model use the requested
#'    inclusion event. A single model averaging its own spikes keeps both states.
#' 2. With gated random totals, `tau_slab` precedes switching and `tau_total`
#'    and `tau2_total` report retained SD and variance. `tau` and `tau2`
#'    are the retained totals, as in tests and summaries. With a scale
#'    regression they are the SD and variance at the fitted origin, before switching,
#'    for both values of `standardized`. `exp(intercept)` and its logarithm move.
#'    A realized total or share uses `.allocation_prior_cases()`
#'    or `.random_prior()`. Explicit axes use `.axis_prior()` and a scale
#'    intercept uses `.scale_prior()`. A paired midpoint takes its declared law.
#' 3. For a level or coefficient form its fitted contrast row `W` on the
#'    requested basis. Restrict levels by `rows` where supplied. Pass the
#'    contribution weights and any dynamic source to `.linear_prior()`.
#' 4. For PET or PEESE set the selected slope to zero in other branches.
#'    Conditional selection keeps only matching mechanisms. Renormalize
#'    `masses` over `keep`. For selection weights `.prior_weights()` projects
#'    the branch laws onto the requested bins.
#'
#' @section What must not change:
#' Keep the same design, event and SD owner as the corresponding reported quantity.
#' Separate a structural point from a continuous ordinate at the same value.
#'
#' @section Decisions:
#' * `2027-01-01-adjusted-heterogeneity-at-the-mean`
#'
#' @section Checks:
#' * `tests/testthat/test-prior-display.R`
#' * `tests/testthat/test-hypothesis-allocations.R`
#' * `tests/testthat/test-explicit-sd.R`
#'
#' @param object Model, marginal result, prior law or bias declaration.
#' @param parameter,component Requested coordinate and model component.
#' @param standardized Whether to retain fitted units.
#' @param conditional Whether to condition on inclusion.
#' @param rows Optional subset of contrast rows.
#' @return Named prior components, bias branches or a weight band.
#' @noRd
.prior_request <- function(object, parameter, component, standardized, conditional, rows = NULL) {
  levels_of <- function(W) if (is.null(rows)) W else W[rows, , drop = FALSE]
  if (inherits(object, "bt_law")) {
    if (inherits(object, "bt_mixture")) {
      components <- BayesTools::bt_components(list(object))
      return(list(prior = lapply(components, function(part) {
        .prior_component(part$laws[[1L]], part$probability)
      })))
    }
    if (!is.null(object$factor_law)) return(list(prior = list(.prior_component(object$factor_law))))
    if (inherits(object, "structured_law") || inherits(object, "bt_dirichlet")) {
      .unsupported("An unbound structured prior display")
    }
    return(list(prior = list(.prior_component(object))))
  }
  if (inherits(object, "bias_mechanism")) {
    if (object$kind == "selection") {
      return(.prior_weights(list(branches = list(object), kind = "selection",
                                 prior = 1, map = list(seq_len(length(object$steps) + 1L))),
                            local = TRUE))
    }
    if (object$kind == "none") .unsupported("A standalone null mechanism density")
    return(setNames(list(list(.prior_component(object$law))), object$kind))
  }
  a <- .analysis(object, allow_prior = TRUE)
  if (inherits(object, "marginal_means.brma") && component == "auto") component <- "mods"
  if (.averages_spikes(a)) conditional <- FALSE
  if (is.null(parameter)) parameter <- if (component == "scale") "tau" else "mu"
  if (length(parameter) != 1L) .invalid("Select one prior for a single panel.")
  if (component %in% c("auto", "random") && !parameter %in% c(.term_names(a), .term_names(a, a$scale))) parameter <- .random_name(a, parameter)
  # mu is the intercept at the fitted origin
  at_mean <- .is_mean_effect(parameter)
  if (at_mean) standardized <- TRUE
  parameter <- .scale_name(a, parameter, component)
  if (startsWith(parameter, "omega[")) .invalid("Use parameter = 'omega' for the prior of the selection weights.")
  if (identical(parameter, "random") &&
      (component == "random" || (component == "auto" && !"random" %in% c(.term_names(a), .term_names(a, a$scale))))) {
    .invalid("Cannot plot the full random-effect specification; select an individual random-effect quantity or use print_prior(x, parameter = 'random').")
  }
  reference <- .scale_reference(a, parameter)
  if (component %in% c("random", "auto") && is.null(reference)) parameter <- .component_coordinate(a$mv, parameter)

  # Intercepts on the scale predictor have a positive SD law. They are
  # distinct from the Normal laws on its log-scale slopes.
  if (component %in% c("random", "auto")) {
    field <- sub("^\\(mu\\) ", "", parameter)
    loc <- .component_scale_local_map(a)
    if (field %in% names(loc)) {
      parts <- .allocation_prior_cases(a, field, conditional, standardized)
      return(setNames(list(parts), loc[[field]]$public_label))
    }
    if ((field %in% names(.allocation_axis(a)$selectors) || field %in% names(.component_fields(a))) &&
        (grepl(": ", field, fixed = TRUE) || !is.null(a$mv$roots))) {
      parts <- .allocation_prior_cases(a, field, conditional, standardized)
      return(setNames(list(parts), field))
    }
    block <- if (is.null(reference)) .block_label(a, parameter)
    if (!is.null(block) && !block$field %in% c("tau","tau2","tau_common","tau2_common")) {
      parts <- .block_prior(a, block, standardized, conditional)
      if (!is.null(parts)) return(setNames(list(parts), paste0(block$key, ": ", block$field)))
    }
  }
  if (isTRUE(a$component_scale$explicit) && component %in% c("scale", "random", "auto")) {
    parts <- .axis_prior(a, parameter, standardized)
    if (!is.null(parts)) return(parts)
  }
  own <- if (is.null(a$component_scale) && component %in% c("scale", "random", "auto")) .intercept_sd(a, parameter)
  if (!is.null(own)) {
    parts <- .prior_request(object, own$id, "auto", standardized, conditional)
    return(setNames(if (own$variance) lapply(parts, .square_sd) else parts, parameter))
  }
  if (!is.null(a$component_scale) && component %in% c("scale", "random", "auto")) {
    if (parameter %in% c("tau", "heterogeneity", "exp(intercept)", "log_tau_intercept") ||
        parameter == "tau2" && !(component == "auto" && parameter %in% .term_names(a))) {
      .invalid("Select a component scale by its fitted name.")
    }
    keys <- names(a$mv$blocks)
    coordinate <- .component_coordinate(a$mv, parameter)
    root <- if (!coordinate %in% .scalar_catalog(a)) .component_total(a, coordinate)
    if (!is.null(root)) {
      parts <- .scale_prior(a, "tau", TRUE, conditional, root)
      return(setNames(list(if (startsWith(coordinate, "tau2")) .square_sd(parts) else parts), parameter))
    }
    if (length(keys) == 1L && coordinate %in% c("tau_common", "tau2_common")) coordinate <- paste0(keys, ": ", coordinate)
    block <- .block_label(a, coordinate)
    if (coordinate %in% paste0("tau2(", keys, ")") || !is.null(block) && block$field %in% c("tau2", "tau2_common")) {
      sd <- if (is.null(block)) sub("^tau2", "tau", coordinate) else paste0(block$key, ": tau")
      return(setNames(lapply(.prior_request(object, sd, component, standardized, conditional), .square_sd), parameter))
    }
    label <- if (!is.null(block) && block$field %in% c("tau", "tau_common")) paste0("tau(", block$key, ")") else parameter
    target <- .scale_reference(a, label)
    row <- if (is.null(target)) .printed_coefficients(a)[[label]]
    if (!is.null(row)) target <- .scale_reference(a, row$term)
    if (!is.null(target)) {
      d <- target$root$design
      if (target$term == "intercept") {
        id <- if (target$logged) "log_tau_intercept" else if (target$intercept) "exp(intercept)" else "tau"
        return(setNames(list(.scale_prior(a, id, standardized, conditional, target$root)),
                        if (id == "exp(intercept)") paste0(target$root$label, ": ", id) else target$key))
      }
      W <- .term_matrix(a, target$term, standardized, d = d, keep_reference = !is.null(row))[, -1L, drop = FALSE]
      if (!is.null(row)) W <- W[rownames(W) == row$label, , drop = FALSE]
      rownames(W) <- paste0(target$root$label, ": ", rownames(W))
      return(.linear_prior(a, levels_of(W), if (target$term %in% d$terms) paste0(target$root$prefix, target$term), conditional))
    }
    if (startsWith(label, "tau(")) {
      block <- match(label, paste0("tau(", names(a$mv$blocks), ")"))
      if (!is.na(block)) {
        root <- a$component_scale$roots[[a$component_scale$block_root[block]]]
        if (isTRUE(root$allocated)) return(setNames(list(.allocation_prior_cases(a, label, conditional, standardized)), label))
        total <- .scale_prior(a, "tau", TRUE, conditional, root)
        if (length(root$blocks) == 1L) return(setNames(list(total), if (.names_coefficient(a, label)) .common_sd(a) else label))
        fraction <- .path_fraction(a$mv$component_plan$paths[[block]])
        return(setNames(list(.allocated_sd(total, fraction)), label))
      }
    }
  }
  if (parameter == "weightfunction") parameter <- "omega"
  if (parameter == "tau_slab" && length(a$mv$switches) > 0L) {
    if (!component %in% c("auto", "scale", "random")) .invalid("Heterogeneity is not a location term.")
    return(setNames(list(.coordinate_prior(a, "tau", conditional)), "tau_slab"))
  }
  # The SD of random effects with separate gates is their total, as in summary() and hypothesis().
  if (parameter %in% c("tau", "tau2", "heterogeneity") && .tau_is_realized(a) &&
      component %in% c("auto", "random", "scale") && !(component == "auto" && parameter %in% .term_names(a))) {
    label <- if (parameter == "heterogeneity") "tau" else parameter
    return(setNames(list(.random_prior(a, paste0(label, "_total"), standardized, conditional)), label))
  }
  if (parameter %in% c("tau", "heterogeneity", "log_tau_intercept", "exp(intercept)")) {
    if (!component %in% c("auto", "scale", "random")) .invalid("Heterogeneity is not a location term.")
    label <- if (parameter == "heterogeneity") "tau" else parameter
    return(setNames(list(.scale_prior(a, label, standardized, conditional)), label))
  }
  if (parameter == "tau2" && component == "scale" && !parameter %in% .term_names(a, a$scale)) {
    return(setNames(list(.square_sd(.scale_prior(a, "tau", TRUE, conditional))), parameter))
  }
  if (component %in% c("random", "auto") &&
      (component == "random" || !parameter %in% c(.term_names(a), .term_names(a, a$scale))) &&
      (startsWith(parameter, "tau") || startsWith(parameter, "rho") || parameter == "correlation" ||
       !is.null(a$budget) && parameter %in% c("total_heterogeneity", "R2") || grepl(": tau2?(_common)?$", parameter))) {
    label <- sub("^(.*): (tau2?)(_common)?$", "\\2(\\1)", parameter)
    if (label != parameter && .names_coefficient(a, label)) label <- .common_sd(a, sub("\\(.*", "", label))
    parts <- if (label == "tau") .scale_prior(a, "tau", TRUE, conditional) else .random_prior(a, label, standardized, conditional)
    if (!is.null(parts)) return(setNames(list(parts), label))
  }
  if (!inherits(object, "marginal_means.brma")) {
    column <- .find_column(a, parameter, standardized, component)
    if (!is.null(column$share)) {
      return(setNames(list(.allocation_prior_cases(a, parameter, conditional, standardized, component)), .share_target(a, parameter, standardized, component)$term))
    }
    if (!is.null(column)) {
      target <- .target(object, parameter, standardized, component = component, allow_prior = TRUE)
      W <- target$weights
      return(.linear_prior(a, W[, colnames(W) != "log_tau_intercept", drop = FALSE], target$gate, conditional, target$dynamic))
    }
    own <- .prefixed_coefficient(a, parameter)
    if (!is.null(own)) {
      if (!component %in% c("auto", own$component, if (own$component == "mods") "location")) {
        .invalid(paste("The requested term belongs to the", if (own$component == "mods") "location" else "scale", "model."))
      }
      component <- own$component
      parameter <- own$label
    }
  }
  row <- .printed_coefficients(a, object)[[parameter]]
  parsed_sel <- if (is.null(row) || !grepl("(", parameter, fixed = TRUE) && !inherits(object, "marginal_means.brma") || parameter %in% c(.term_names(a), .term_names(a, a$scale))) {
    cell <- .parse_cell(parameter, c(.term_names(a), .term_names(a, a$scale)))
    if (is.null(cell)) list(name = parameter) else list(name = cell$term, level = cell$cell)
  } else list(name = row$term, level = row$label)
  if (component == "auto") {
    in_scale <- parsed_sel$name %in% setdiff(.term_names(a, a$scale), "intercept")
    in_location <- parsed_sel$name %in% .term_names(a)
    if (in_scale && in_location) .invalid("The prior belongs to both location and scale. Set component explicitly.")
    component <- if (in_location) "mods" else
      if (in_scale || parsed_sel$name %in% a$scale$ids) "scale" else
      if (parameter %in% c("PET","PEESE","omega","bias")) "bias" else "auto"
  }
  if (component == "bias") {
    b <- a$bias
    if (is.null(b)) .invalid("The model has no publication bias component.")
    if (parameter == "omega") return(.prior_weights(b, !a$averaged, conditional))
    if (parameter == "bias") return(b$branches)
    if (!parameter %in% c("PET","PEESE") || !parameter %in% b$kind) {
      .invalid("The requested publication bias mechanism is absent.")
    }
    keep <- if (conditional) which(b$kind == parameter) else seq_along(b$kind)
    masses <- b$prior[keep] / sum(b$prior[keep])
    laws <- lapply(seq_along(keep), function(i) {
      j <- keep[i]
      law <- if (b$kind[j] == parameter) b$branches[[j]]$law else prior("point", list(0))
      .prior_component(law, masses[i])
    })
    return(setNames(list(laws), parameter))
  }
  if (component == "scale") {
    if (is.null(a$scale)) .invalid("This model has no scale regression.")
    term <- if (parsed_sel$name %in% .term_names(a, a$scale)) parsed_sel$name else
      if (parsed_sel$name %in% a$scale$ids) a$scale$terms[match(parsed_sel$name, a$scale$ids)] else parsed_sel$name
    if (!term %in% .term_names(a, a$scale)) .invalid("Unknown scale prior term.")
    if (term == "intercept") return(.prior_request(object, "exp(intercept)", component, standardized, conditional))
    W <- .term_matrix(a, term, standardized, a$scale, keep_reference = !is.null(parsed_sel$level))
    if (!is.null(parsed_sel$level)) {
      tc_s <- .term_cells(.full_design(a, a$scale), term, keep_reference = TRUE)
      matcher <- .level_selector(parsed_sel$level, rownames(W), tc_s$cells)
      W <- W[matcher, , drop = FALSE]
    }
    W <- W[, colnames(W) != "log_tau_intercept", drop = FALSE]
    return(.linear_prior(a, levels_of(W), if (term %in% a$scale$terms) paste0("scale:", term), conditional))
  }
  if (parameter %in% c("pi", "phi") && !is.null(a$midpoint) && component == "auto" &&
      identical(parameter, if (a$family == "binomial") "pi" else "phi")) {
    return(setNames(list(list(.prior_component(a$midpoint))), parameter))
  }
  if (component != "mods" && parameter %in% names(a$priors) && !parameter %in% a$design$ids) {
    return(setNames(list(.coordinate_prior(a, parameter, conditional)), parameter))
  }
  if (component == "random") .invalid("Unknown random-effect prior.")
  if (!parsed_sel$name %in% .term_names(a) && parsed_sel$name %in% a$design$ids) {
    parsed_sel$name <- a$design$terms[match(parsed_sel$name, a$design$ids)]
  }
  if (inherits(object, "marginal_means.brma")) {
    target <- .target(object, parsed_sel$name, standardized)
    W <- target$weights
    if (!is.null(row)) W <- W[row$label, , drop = FALSE] else if (!is.null(parsed_sel$level)) {
      matcher <- .level_selector(parsed_sel$level, rownames(W), target$cells)
      W <- W[matcher, , drop = FALSE]
    }
    return(.linear_prior(a, W, target$gate, conditional, target$dynamic))
  }
  term <- .term(a, parsed_sel$name)
  W <- .term_matrix(a, term, standardized, keep_reference = !is.null(parsed_sel$level))
  if (!is.null(parsed_sel$level)) {
    tc_l <- .term_cells(.full_design(a), term, keep_reference = TRUE)
    matcher <- .level_selector(parsed_sel$level, rownames(W), tc_l$cells)
    W <- W[matcher, , drop = FALSE]
  }
  if (at_mean) rownames(W) <- "mu"
  # the intercept of a formula without one has no inclusion of its own
  own <- if (term %in% a$design$terms) term
  mapped <- if (is.null(own)) .map_contributions(a, W) else .map_contributions(a, levels_of(W), term)
  .linear_prior(a, mapped$weights, own, conditional, mapped$dynamic)
}

# Model and estimand in .prior_poles_of().
.prior_bounds_of <- function(parts, convert, transform = "identity") {
  lows <- highs <- numeric(length(parts))
  for (i in seq_along(parts)) {
    p <- parts[[i]]
    lo <- p$law$lower
    hi <- p$law$upper
    if (is.null(lo)) lo <- -Inf
    if (is.null(hi)) hi <- Inf
    ends <- p$multiplier * c(lo, hi)
    lo_m <- min(ends)
    hi_m <- max(ends)
    if (is.list(transform)) {
      mapped <- .transform_bounds_pair(lo_m, hi_m, transform$source, transform$to, transform$link)
    } else {
      mapped <- .transform_bounds_pair(lo_m, hi_m, NULL, NULL, transform)
    }
    lows[i] <- if (is.na(mapped[1L])) -Inf else mapped[1L]
    highs[i] <- if (is.na(mapped[2L])) Inf else mapped[2L]
  }
  c(min(lows), max(highs))
}

# Model and estimand in .prior_poles_of().
.scale_bt_law_for_poles <- function(law, mult) {
  if (!inherits(law, "bt_law") || mult == 1) return(law)
  am <- abs(mult)
  lo <- law$lower; hi <- law$upper
  ends <- sort(mult * c(lo, hi))
  p <- law$parameters
  dist <- law$distribution
  if (dist %in% c("normal", "t", "cauchy", "laplace")) {
    if (!is.null(p$mean)) p$mean <- mult * p$mean
    if (!is.null(p$location)) p$location <- mult * p$location
    if (!is.null(p$sd)) p$sd <- am * p$sd
    if (!is.null(p$scale)) p$scale <- am * p$scale
  } else if (dist %in% c("exponential", "gamma")) {
    if (!is.null(p$rate)) p$rate <- p$rate / am
    if (!is.null(p$scale)) p$scale <- p$scale * am
  } else if (dist %in% c("invgamma", "invchi")) {
    if (!is.null(p$scale)) p$scale <- p$scale * am
  }
  law$parameters <- p
  law$lower <- ends[1L]
  law$upper <- ends[2L]
  law
}

# Model and estimand in .prior_poles_of().
.prior_transform_poles <- function(parts, label, source = NULL, to = NULL, link = "IDENTITY", log_sd = FALSE) {
  link <- toupper(as.character(link)[1L])
  bt_tr <- NULL
  if (isTRUE(log_sd) && identical(link, "LOG")) {
    bt_tr <- "log"
  } else if (identical(link, "TANH")) {
    bt_tr <- "tanh"
  } else if (identical(link, "IDENTITY") && identical(to, "COR") && !identical(source, "COR")) {
    bt_tr <- if (identical(source, "ZCOR")) "tanh" else "d_to_r"
  } else if (identical(link, "EXP")) {
    if (is.null(source) || is.null(to) || identical(source, to)) {
      bt_tr <- "exp"
    } else if (identical(source, "SMD") && identical(to, "OR")) {
      bt_tr <- "d_to_or"
    } else if (identical(source, "ZCOR") && identical(to, "OR")) {
      bt_tr <- "zcor_exp_or"
    } else if (identical(source, "COR") && identical(to, "OR")) {
      bt_tr <- "cor_exp_or"
    }
  }
  if (is.null(bt_tr) || identical(bt_tr, "log")) return(NULL)
  rows <- list()
  for (p in parts) {
    if (!inherits(p$law, "bt_law")) next
    law_s <- .scale_bt_law_for_poles(p$law, p$multiplier)
    if (identical(bt_tr, "zcor_exp_or")) {
      if (is.infinite(law_s$lower) && law_s$lower < 0) {
        rows[[length(rows) + 1L]] <- data.frame(
          group = label, x = 0, side = "right", kind = "transform_pole", stringsAsFactors = FALSE
        )
      }
      next
    }
    if (identical(bt_tr, "cor_exp_or")) {
      if (is.finite(law_s$lower) && law_s$lower <= -1 + 1e-12) {
        rows[[length(rows) + 1L]] <- data.frame(
          group = label, x = 0, side = "right", kind = "transform_pole", stringsAsFactors = FALSE
        )
      }
      next
    }
    tp <- tryCatch(BayesTools::bt_transform_poles(law_s, bt_tr), error = function(e) NULL)
    if (is.data.frame(tp) && nrow(tp)) {
      tp$group <- label
      rows[[length(rows) + 1L]] <- tp[, c("group", "x", "side", "kind"), drop = FALSE]
    }
  }
  if (!length(rows)) return(NULL)
  out <- do.call(rbind, rows)
  out <- out[!duplicated(paste(out$group, out$x, out$side, sep = "|")), , drop = FALSE]
  rownames(out) <- NULL
  out
}

# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Source quantiles for a continuous prior curve
#'
#' Prepares automatic display limits for `.prior_density_parts()`.
#'
#' @section Model and estimand of the grid quantiles:
#' Not stated for the precise tail levels and treatment of atoms in these
#' grid guides. The implementation uses the continuous components alone.
#' For their normalized CDF \eqn{F_c}, it seeks
#' \eqn{Q_c(p)=\inf\{x:F_c(x)\ge p\}} at
#' \eqn{p=0.0005,0.25,0.5,0.75,0.9995}.
#'
#' @section Derivation:
#' 1. For one law scale `BayesTools::bt_quantile()` at `probs` and sort.
#'    The probabilities are symmetric, so reversing order handles a
#'    negative multiplier.
#' 2. For a mixture evaluate `BayesTools::bt_cdf()` for component \eqn{i}
#'    at \eqn{x/a_i} on `x_grid`. Complement for negative \eqn{a_i}.
#'    Average with weights \eqn{m_i/\sum_j m_j} over the smooth components.
#' 3. Between successive CDF values \eqn{c_0,c_1} interpolate by
#'    \eqn{x_0+(p-c_0)(x_1-x_0)/(c_1-c_0)}. Mark uncovered tails infinite
#'    and omit the guides if the quartiles cannot be resolved.
#'
#' @section What must not change:
#' The rescaling here is for locating the grid. The plotted curve keeps its mass.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' * `tests/testthat/test-prior-display.R`
#' * `tests/testthat/test-maths-prior-variance.R`
#'
#' @param parts Smooth components only.
#' @param label Curve identifier.
#' @param x_grid Ordered grid in source units.
#' @return Five quantile guides by group or NULL.
#' @noRd
.prior_quantiles_of <- function(parts, label, x_grid = NULL) {
  probs <- c(0.0005, 0.25, 0.5, 0.75, 0.9995)
  q_src <- NULL
  if (length(parts) == 1L && inherits(parts[[1L]]$law, "bt_law")) {
    q_raw <- tryCatch(BayesTools::bt_quantile(parts[[1L]]$law, probs), error = function(e) numeric(0))
    if (length(q_raw) == 5L && all(is.finite(q_raw[2:4]))) {
      q_src <- sort(parts[[1L]]$multiplier * q_raw)
    }
  } else if (length(parts) > 1L && !is.null(x_grid) && length(x_grid) >= 2L &&
             all(vapply(parts, function(p) inherits(p$law, "bt_law"), logical(1)))) {
    tot_mass <- sum(vapply(parts, `[[`, numeric(1), "mass"))
    if (is.finite(tot_mass) && tot_mass > 0) {
      cdf <- numeric(length(x_grid))
      ok_cdf <- TRUE
      for (p in parts) {
        c_p <- tryCatch(BayesTools::bt_cdf(p$law, x_grid / p$multiplier), error = function(e) NULL)
        if (is.null(c_p) || length(c_p) != length(x_grid) || anyNA(c_p)) { ok_cdf <- FALSE; break }
        if (p$multiplier < 0) c_p <- 1 - c_p
        cdf <- cdf + (p$mass / tot_mass) * c_p
      }
      if (ok_cdf && max(cdf) > 0.75 && min(cdf) < 0.25) {
        q_est <- vapply(probs, function(pr) {
          if (pr < cdf[1L]) return(-Inf)
          if (pr > cdf[length(cdf)]) return(Inf)
          idx <- which(cdf >= pr)[1L]
          if (is.na(idx)) return(Inf)
          if (idx <= 1L) return(x_grid[1L])
          c0 <- cdf[idx - 1L]; c1 <- cdf[idx]
          if (c1 <= c0) return(x_grid[idx])
          x_grid[idx - 1L] + (pr - c0) / (c1 - c0) * (x_grid[idx] - x_grid[idx - 1L])
        }, numeric(1))
        if (all(is.finite(q_est[2:4]))) q_src <- q_est
      }
    }
  }
  if (is.null(q_src) || length(q_src) != 5L || any(!is.finite(q_src[2:4]))) return(NULL)
  data.frame(group = label, q_lo = q_src[1L], q25 = q_src[2L], q50 = q_src[3L],
             q75 = q_src[4L], q_hi = q_src[5L], stringsAsFactors = FALSE)
}

# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Support and singularities on the displayed scale
#'
#' Supplies endpoint and pole metadata for `.prior_density_parts()`.
#'
#' @section Model and estimand of a transformed prior boundary:
#' For continuous components \eqn{X_i} with supports \eqn{[L_i,H_i]},
#' multipliers \eqn{a_i} and increasing display transformation \eqn{g},
#' the displayed support is the union of \eqn{g(a_i[L_i,H_i])}.
#' The outer bounds enclose this union. A pole is a one-sided divergence
#' of the continuous density.
#'
#' @section Derivation:
#' 1. Sort the two scaled ends per component, map by `.transform_bounds_pair()`
#'    and take the minimum and maximum. Missing mapped bounds remain open.
#' 2. For a source pole \eqn{x} from `BayesTools::bt_law_info()`, map to
#'    \eqn{g(a_i x)} and reverse the approach side for negative `mult`.
#'    Include declared singularities at the projected offset or upper bound.
#' 3. The displayed ordinate at a regular point is
#'    \eqn{f_i(x)/(|a_i|g'(a_i x))}. A vanishing derivative can introduce
#'    a pole. For the supported families scale locations by `mult`, widths
#'    by its absolute value and rates by its reciprocal magnitude. Pass
#'    the scaled law and transformation to `BayesTools::bt_transform_poles()`.
#' 4. For exponentiated odds ratios from Fisher or raw correlations,
#'    the lower limit is zero when support reaches minus infinity or
#'    minus one respectively. The helper flags that endpoint from the
#'    support. Deduplicate by group, location and side.
#'
#' @section What must not change:
#' Bounds do not fill gaps in a mixture. Pole flags guide the grid and carry no mass.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' * `tests/testthat/test-prior-display.R`
#' * `tests/testthat/test-graphics.R`
#'
#' @param parts Continuous prior components.
#' @param label Curve identifier.
#' @param convert Function returning displayed coordinates and derivatives.
#' @param transform Display link or measure conversion.
#' @return Distinct pole locations and sides, or NULL.
#' @noRd
.prior_poles_of <- function(parts, label, convert, transform = "identity") {
  rows <- list()
  for (p in parts) {
    mult <- p$multiplier
    if (inherits(p$law, "bt_law")) {
      lp <- BayesTools::bt_law_info(p$law)$poles
      if (is.data.frame(lp) && nrow(lp)) {
        for (k in seq_len(nrow(lp))) {
          px <- mult * lp$x[k]
          side <- lp$side[k]
          if (mult < 0 && side != "both") side <- if (side == "right") "left" else "right"
          tx <- tryCatch(convert(px)$value, error = function(e) NA_real_)
          if (length(tx) == 1L && is.finite(tx)) {
            rows[[length(rows) + 1L]] <- data.frame(
              group = label, x = tx, side = side, kind = lp$kind[k], stringsAsFactors = FALSE
            )
          }
        }
      }
    }
    if (isTRUE(p$law$singular)) {
      px <- mult * if (!is.null(p$law$offset) && is.finite(p$law$offset)) p$law$offset else 0
      tx <- tryCatch(convert(px)$value, error = function(e) NA_real_)
      if (length(tx) == 1L && is.finite(tx)) {
        lo_raw <- if (!is.null(p$law$lower)) p$law$lower else -Inf
        off_raw <- if (!is.null(p$law$offset) && is.finite(p$law$offset)) p$law$offset else 0
        side <- if (is.finite(lo_raw) && abs(lo_raw - off_raw) < 1e-12) {
          if (mult < 0) "left" else "right"
        } else {
          "both"
        }
        rows[[length(rows) + 1L]] <- data.frame(
          group = label, x = tx, side = side, kind = "declared_pole", stringsAsFactors = FALSE
        )
      }
    }
    if (isTRUE(p$law$singular_upper) && is.finite(p$law$upper)) {
      px <- mult * p$law$upper
      tx <- tryCatch(convert(px)$value, error = function(e) NA_real_)
      if (length(tx) == 1L && is.finite(tx)) {
        side <- if (mult < 0) "right" else "left"
        rows[[length(rows) + 1L]] <- data.frame(
          group = label, x = tx, side = side, kind = "declared_pole", stringsAsFactors = FALSE
        )
      }
    }
  }
  tr_poles <- if (is.list(transform)) {
    .prior_transform_poles(parts, label, transform$source, transform$to, transform$link)
  } else if (!identical(transform, "identity")) {
    .prior_transform_poles(parts, label, NULL, NULL, transform)
  } else NULL
  if (!is.null(tr_poles) && nrow(tr_poles)) rows[[length(rows) + 1L]] <- tr_poles
  if (!length(rows)) return(NULL)
  out <- do.call(rbind, rows)
  out <- out[!duplicated(paste(out$group, out$x, out$side, sep = "|")), , drop = FALSE]
  rownames(out) <- NULL
  out
}

# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Prior curve and point probabilities
#'
#' Prepares the numerical layers of a scalar prior panel or overlay.
#'
#' @section Model and estimand of a displayed prior density:
#' Let \eqn{X_i} have component probability \eqn{m_i} and multiplier
#' \eqn{a_i}. The source variable is \eqn{a_i X_i} in branch \eqn{i}.
#' For an increasing reporting map \eqn{g}, display the continuous density
#' of \eqn{Y=g(a_i X_i)} and each atom's probability separately.
#'
#' @section Derivation:
#' 1. For a point at \eqn{x_i} move its mass to \eqn{g(a_i x_i)}.
#'    `.point_masses()` combines equal locations before transformation.
#' 2. On the source grid `x`, component \eqn{i} has inverse \eqn{x/a_i}.
#'    For the continuous set \eqn{C}, interval probabilities give
#'    \deqn{f_Y(g(x))=\frac{1}{g'(x)}\sum_{i\in C}\frac{m_i}{|a_i|}f_i(x/a_i).}
#'    Accumulate `y` with `.prior_pdf()`. Divide by `jacobian` using
#'    \eqn{1,e^x,1-\tanh^2 x} for identity, exponential or hyperbolic
#'    tangent, or the derivative from `.effect_transform()`.
#' 3. A supplied `window` starts with equally spaced source points and can
#'    miss gaps. Automatic grids use `.curve_range()` and add support and
#'    gap points as space permits. Both omit flagged singular endpoints
#'    and missing densities. Only automatic grids retry unavailable linear
#'    evaluations pointwise and drop infinite densities when at least two
#'    finite points remain. Map bounds, poles and available quantile guides
#'    to display units.
#'
#' @section What must not change:
#' The continuous integral is \eqn{\sum_{i\in C}m_i} over full support.
#' Neither a display window nor a coordinate change renormalizes it.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' * `tests/testthat/test-maths-prior-variance.R`
#' * `tests/testthat/test-maths-prior-variance-identities.R`
#' * `tests/testthat/test-prior-display.R`
#'
#' @param components Weighted scalar laws.
#' @param label Curve identifier.
#' @param n Requested grid size.
#' @param transform Display map.
#' @param window Optional source limits.
#' @param cover_range Optional overlay coverage.
#' @return Curves, atom masses and display metadata.
#' @noRd
.prior_density_parts <- function(components, label, n, transform, window, cover_range = NULL) {
  point <- vapply(components, function(part) part$law$distribution == "point", logical(1))
  spikes <- curves <- bounds <- range_window <- quantiles <- target_poles <- NULL
  convert <- function(x) {
    if (is.list(transform)) {
      return(.effect_transform(x, transform$source, transform$to, transform$link, derivative = TRUE))
    }
    value <- switch(transform, identity = x, exp = exp(x), tanh = tanh(x))
    list(value = value, derivative = switch(transform, identity = 1, exp = value, tanh = 1 - value^2))
  }
  if (any(point)) {
    x <- vapply(components[point], function(p) p$multiplier * p$law$lower, 0)
    mass <- vapply(components[point], function(p) p$mass, 0)
    spikes <- .point_masses(x, mass)
    spikes$x <- convert(spikes$x)$value
    spikes$group <- label
  }
  if (any(!point)) {
    smooth <- components[!point]
    singular <- any(vapply(smooth, function(p) isTRUE(p$law$singular), logical(1)))
    n_req <- n
    if (singular && n %% 2L && (is.null(window) || (window[1L] <= 0 && window[2L] >= 0))) n <- n + 1L
    medians <- numeric()
    gap_pts <- numeric()
    own_lo <- own_hi <- NA_real_
    if (!is.null(window)) {
      x <- seq(window[1L], window[2L], length.out = n)
    } else {
      safe_bounds <- attr(cover_range, "safe_bounds", exact = TRUE)
      focus_xlim <- attr(cover_range, "focus_xlim", exact = TRUE)
      focus_log <- isTRUE(attr(cover_range, "focus_log", exact = TRUE))
      target_tr <- attr(cover_range, "target_transform", exact = TRUE)
      ranges <- lapply(smooth, function(p) sort(p$multiplier * .curve_range(p$law)))
      # Extend evaluation tails smoothly to cover enclosing pretty ticks and any
      # posterior overlay window while staying strictly inside mathematical support.
      sup_ends <- lapply(smooth, function(p) {
        dist <- p$law$distribution
        lo_p <- if (!is.null(p$law$lower)) p$law$lower else if (dist %in% c("product", "beta_product_scale", "scale_shift")) 0 else if (identical(dist, "rotation")) -1 else -Inf
        hi_p <- if (!is.null(p$law$upper)) p$law$upper else if (dist %in% c("product", "rotation")) 1 else Inf
        sort(p$multiplier * c(lo_p, hi_p))
      })
      sup_all <- c(min(vapply(sup_ends, `[`, 0, 1L)), max(vapply(sup_ends, `[`, 0, 2L)))
      if (is.numeric(safe_bounds) && length(safe_bounds) == 2L && !anyNA(safe_bounds)) {
        sb_lo <- max(sup_all[1L], safe_bounds[1L])
        sb_hi <- min(sup_all[2L], safe_bounds[2L])
        if (sb_lo < sb_hi) {
          sup_all <- c(sb_lo, sb_hi)
          ranges <- lapply(ranges, function(r) {
            r_lo <- max(sb_lo, min(sb_hi, r[1L]))
            r_hi <- max(sb_lo, min(sb_hi, r[2L]))
            if (r_lo < r_hi) c(r_lo, r_hi) else c(sb_lo, sb_hi)
          })
        }
      }
      lo <- own_lo <- min(vapply(ranges, `[`, 0, 1L))
      hi <- own_hi <- max(vapply(ranges, `[`, 0, 2L))
      target_rng <- c(own_lo, own_hi)
      if (!is.null(cover_range) && is.numeric(cover_range) && length(cover_range) >= 2L) {
        fin_cov <- cover_range[is.finite(cover_range)]
        if (length(fin_cov) >= 2L) target_rng <- range(c(target_rng, fin_cov))
      }
      eval_rng <- if (identical(transform, "identity")) {
        r1 <- BayesTools::bt_pretty_axes(target_rng, support = sup_all)$limits
        if (!is.null(cover_range) && is.numeric(cover_range) && length(cover_range) >= 4L) {
          r2 <- BayesTools::bt_pretty_axes(range(c(own_lo, own_hi, cover_range[3:4])), support = sup_all)$limits
          range(c(r1, r2))
        } else r1
      } else {
        target_rng
      }
      eval_lo <- max(sup_all[1L], min(eval_rng[1L], target_rng[1L]))
      eval_hi <- min(sup_all[2L], max(eval_rng[2L], target_rng[2L]))
      tol_ext <- 1e-12 * max(1, own_hi - own_lo)
      n_left <- if (is.finite(eval_lo) && eval_lo < own_lo - tol_ext && n >= 20L) min(80L, max(6L, n %/% 12L)) else 0L
      n_right <- if (is.finite(eval_hi) && eval_hi > own_hi + tol_ext && n >= 20L) min(80L, max(6L, n %/% 12L)) else 0L
      f_lo <- f_hi <- NA_real_
      n_focus <- 0L
      if (is.numeric(focus_xlim) && length(focus_xlim) == 2L && all(is.finite(focus_xlim))) {
        f_lo <- max(sup_all[1L], min(focus_xlim))
        f_hi <- min(sup_all[2L], max(focus_xlim))
        need_focus <- is.finite(f_lo) && is.finite(f_hi) && f_lo < f_hi &&
          (focus_log || f_lo >= own_hi || f_hi <= own_lo || (f_hi - f_lo) < 0.5 * (own_hi - own_lo))
        if (need_focus && n >= 40L) n_focus <- min(200L, max(20L, n %/% 5L))
      } else if (is.list(target_tr) && isTRUE(target_tr$log_sd) && identical(target_tr$link, "LOG") &&
                 own_lo <= 0 && own_hi > 0 && n >= 40L) {
        # For automatic LOG heterogeneity plots whose support reaches 0, refine the
        # positive left tail on the log scale down to the prior's IQR-capped log window
        # (never down to double.xmin).
        q_auto <- .prior_quantiles_of(smooth, label, NULL)
        log_lo_target <- -6
        if (!is.null(q_auto) && all(is.finite(c(q_auto$q25, q_auto$q50, q_auto$q75))) && q_auto$q25 > 0) {
          lq <- log(c(max(1e-12, q_auto$q_lo), q_auto$q25, q_auto$q50, q_auto$q75, q_auto$q_hi))
          lw_lo <- max(lq[1L], lq[3L] - 4 * (lq[3L] - lq[2L]))
          if (is.finite(lw_lo)) log_lo_target <- max(-12, lw_lo - 1)
        }
        if (!is.null(cover_range) && is.numeric(cover_range)) {
          pos_cov <- cover_range[is.finite(cover_range) & cover_range > 0]
          if (length(pos_cov)) log_lo_target <- min(log_lo_target, max(-12, log(min(pos_cov)) - 0.5))
        }
        f_lo <- max(sup_all[1L], exp(log_lo_target))
        f_hi <- own_hi
        if (is.finite(f_lo) && is.finite(f_hi) && f_lo > 0 && f_lo < f_hi) {
          focus_log <- TRUE
          n_focus <- min(200L, max(20L, n %/% 5L))
        }
      }
      n_core <- max(2L, n - n_left - n_right - n_focus)
      k <- length(smooth)
      # Identify disjoint support gaps AND internal finite component boundaries
      # so bounded mixture components (e.g. Uniform(-0.001, 0.001) + Normal(0, 1))
      # render crisp steps without false trapezoidal mass.
      ord <- order(vapply(ranges, `[`, 0, 1L))
      cur_hi <- ranges[[ord[1L]]][2L]
      for (idx in ord[-1L]) {
        r <- ranges[[idx]]
        if (r[1L] > cur_hi) {
          g_lo <- cur_hi
          g_hi <- r[1L]
          delta <- min(1e-6 * (g_hi - g_lo), 1e-6 * max(1, abs(g_lo), abs(g_hi)))
          if (g_lo + delta < g_hi - delta) {
            gap_pts <- c(gap_pts, g_lo + delta, g_hi - delta)
          } else {
            gap_pts <- c(gap_pts, 0.5 * (g_lo + g_hi))
          }
        }
        if (r[2L] > cur_hi) cur_hi <- r[2L]
      }
      if (k > 1L) {
        for (j in seq_len(k)) {
          p_j <- smooth[[j]]
          if (!inherits(p_j$law, "bt_law")) next
          sup_j <- sort(p_j$multiplier * BayesTools::bt_law_info(p_j$law)$support)
          w_j <- diff(ranges[[j]])
          eps_b <- max(1e-9, 1e-6 * max(1e-6, w_j))
          if (is.finite(sup_j[1L]) && sup_j[1L] > lo && sup_j[1L] < hi) {
            gap_pts <- c(gap_pts, max(lo, sup_j[1L] - eps_b), min(hi, sup_j[1L] + eps_b))
          }
          if (is.finite(sup_j[2L]) && sup_j[2L] > lo && sup_j[2L] < hi) {
            gap_pts <- c(gap_pts, max(lo, sup_j[2L] - eps_b), min(hi, sup_j[2L] + eps_b))
          }
        }
      }
      heavy_or_concentrated <- vapply(seq_len(k), function(j) {
        p <- smooth[[j]]
        if (!inherits(p$law, "bt_law")) return(FALSE)
        if (p$law$distribution %in% c("cauchy", "t", "gamma", "invgamma", "lognormal", "moment", "invmoment")) {
          return(TRUE)
        }
        r <- ranges[[j]]
        w <- r[2L] - r[1L]
        if (!is.finite(w) || w <= 0) return(FALSE)
        qs <- tryCatch(sort(p$multiplier * BayesTools::bt_quantile(p$law, c(0.01, 0.99))),
                       error = function(e) numeric())
        length(qs) == 2L && all(is.finite(qs)) && (qs[2L] - qs[1L]) < 0.25 * w
      }, logical(1))
      medians <- unlist(lapply(smooth, function(p) {
        if (!inherits(p$law, "bt_law")) return(numeric())
        m <- tryCatch(BayesTools::bt_quantile(p$law, 0.5), error = function(e) NA_real_)
        m <- p$multiplier * m
        m[is.finite(m) & m >= lo & m <= hi]
      }), use.names = FALSE)
      if (k == 1L && !heavy_or_concentrated[1L]) {
        x <- seq(lo, hi, length.out = n_core)
      } else if (n_core < 3L * k) {
        anchors <- sort(unique(c(lo, hi, medians, gap_pts)))
        if (length(anchors) > n_core) {
          must_med <- sort(unique(medians))
          interior <- setdiff(must_med, c(lo, hi))
          keep_int <- if (n_core > 2L && length(interior)) {
            interior[unique(round(seq(1, length(interior), length.out = min(length(interior), n_core - 2L))))]
          } else numeric()
          anchors <- sort(unique(c(lo, hi, keep_int)))
        }
        n_lin <- max(0L, n_core - length(anchors))
        x <- if (n_lin > 0L) {
          sort(unique(c(anchors, seq(lo, hi, length.out = n_lin + 2L)[-c(1L, n_lin + 2L)])))
        } else anchors
      } else {
        n_grid <- max(2L * k, n_core - length(gap_pts))
        base_m <- n_grid %/% k
        extra_m <- n_grid %% k
        grid <- lapply(seq_len(k), function(j) {
          m_j <- base_m + if (j <= extra_m) 1L else 0L
          p <- smooth[[j]]
          r <- ranges[[j]]
          if (inherits(p$law, "bt_law") && m_j >= 3L) {
            med <- tryCatch(BayesTools::bt_quantile(p$law, 0.5), error = function(e) NA_real_)
            med <- p$multiplier * med
            med <- med[is.finite(med) & med >= r[1L] & med <= r[2L]]
            use_q <- heavy_or_concentrated[j] || k > 1L
            n_q <- if (use_q && m_j >= 4L) {
              q_frac <- if (heavy_or_concentrated[j]) 0.5 else 0.35
              min(max(1L, as.integer(floor(q_frac * (m_j - length(med))))), 250L)
            } else 0L
            n_lin <- max(2L, m_j - n_q - length(med))
            lin_pts <- seq(r[1L], r[2L], length.out = n_lin)
            q_pts <- if (n_q > 0L) {
              probs <- if (n_q == 1L) 0.5 else seq(0.01, 0.99, length.out = n_q)
              pts <- tryCatch(BayesTools::bt_quantile(p$law, probs), error = function(e) numeric())
              pts <- p$multiplier * pts
              pts[is.finite(pts) & pts >= r[1L] & pts <= r[2L]]
            } else numeric()
            sort(unique(c(lin_pts, med, q_pts)))
          } else {
            seq(r[1L], r[2L], length.out = m_j)
          }
        })
        x <- sort(unique(c(unlist(grid, use.names = FALSE), gap_pts)))
        # Reallocate budget freed by deduplication (e.g., identical component bounds).
        spare <- n_core - length(x)
        if (spare >= 2L) {
          fill <- seq(lo, hi, length.out = spare + 2L)[-c(1L, spare + 2L)]
          x <- sort(unique(c(x, fill)))
        }
      }
      geom_tail <- function(anchor, target, n_pts, h_core) {
        if (n_pts <= 0L) return(numeric(0))
        span <- abs(target - anchor)
        if (!is.finite(span) || span <= 0) return(numeric(0))
        dir <- if (target > anchor) 1 else -1
        if (!is.finite(h_core) || h_core <= 0 || span <= n_pts * h_core) {
          pts <- seq(anchor, target, length.out = n_pts + 1L)[-1L]
        } else {
          d0 <- min(h_core, span / n_pts)
          t_seq <- seq(0, 1, length.out = n_pts + 1L)[-1L]
          pts <- anchor + dir * d0 * expm1(log1p(span / d0) * t_seq)
          pts[n_pts] <- target
        }
        pts
      }
      h_core <- (own_hi - own_lo) / max(n_core - 1L, 1L)
      x_left <- rev(geom_tail(own_lo, eval_lo, n_left, h_core))
      x_right <- geom_tail(own_hi, eval_hi, n_right, h_core)
      x_focus <- if (n_focus > 0L) {
        if (focus_log && f_lo > 0 && f_hi > 0) {
          exp(seq(log(f_lo), log(f_hi), length.out = n_focus))
        } else {
          seq(f_lo, f_hi, length.out = n_focus)
        }
      } else numeric(0)
      if (length(x_left) || length(x_right) || length(x_focus)) {
        x <- sort(unique(c(x_left, x, x_right, x_focus)))
      }
    }
    if (singular) x <- x[x != 0]
    omit_upper <- unlist(lapply(smooth, function(p) {
      if (isTRUE(p$law$singular_upper) && is.finite(p$law$upper)) p$multiplier * p$law$upper
    }), use.names = FALSE)
    if (length(omit_upper)) {
      keep_x <- vapply(x, function(v) all(abs(v - omit_upper) > 1e-15 * pmax(1, abs(omit_upper))), logical(1))
      x <- x[keep_x]
    }
    if (length(x) > n_req) {
      must <- if (is.null(window)) {
        unique(c(x[1L], x[length(x)], medians[medians %in% x], gap_pts[gap_pts %in% x]))
      } else {
        c(x[1L], x[length(x)])
      }
      if (length(must) > n_req) {
        must <- unique(c(x[1L], x[length(x)], medians[medians %in% x]))
      }
      if (length(must) > n_req) must <- c(x[1L], x[length(x)])
      other <- setdiff(x, must)
      take <- n_req - length(must)
      keep_other <- if (take > 0L && length(other)) {
        other[unique(round(seq(1, length(other), length.out = min(length(other), take))))]
      } else numeric()
      x <- sort(unique(c(must, keep_other)))
    }
    y <- numeric(length(x))
    keep_pt <- rep(TRUE, length(x))
    for (p in smooth) {
      at <- x / p$multiplier
      density <- tryCatch(.prior_pdf(p$law, at), BayesTools_linear_target_unavailable = function(e) {
        if (!is.null(window)) stop(e)
        vapply(at, function(v) {
          tryCatch(.prior_pdf(p$law, v), BayesTools_linear_target_unavailable = function(e2) NA_real_)
        }, numeric(1L))
      })
      if (anyNA(density)) {
        keep_pt <- keep_pt & !is.na(density)
        density[is.na(density)] <- 0
      }
      y <- y + p$mass * density / abs(p$multiplier)
    }
    if (!all(keep_pt)) {
      x <- x[keep_pt]
      y <- y[keep_pt]
    }
    if (is.null(window) && any(!is.finite(y)) && sum(is.finite(y)) >= 2L) {
      fin_y <- is.finite(y)
      x <- x[fin_y]
      y <- y[fin_y]
    }
    result <- convert(x)
    image <- result$value
    jacobian <- result$derivative
    if (any(!is.finite(image)) || any(!is.finite(y)) || any(jacobian <= 0)) {
      .plot_error("The requested prior grid is not finite. Supply a narrower prior_range.")
    }
    curves <- data.frame(x = image, y = y / jacobian, group = label)
    b <- .prior_bounds_of(smooth, convert, transform)
    bounds <- data.frame(group = label, lower = b[1L], upper = b[2L], stringsAsFactors = FALSE)
    if (is.null(window) && is.finite(own_lo) && is.finite(own_hi)) {
      rw_vals <- tryCatch(convert(c(own_lo, own_hi))$value, error = function(e) NULL)
      if (!is.null(rw_vals) && length(rw_vals) == 2L && all(is.finite(rw_vals))) {
        rw <- sort(rw_vals)
        range_window <- data.frame(group = label, lower = rw[1L], upper = rw[2L], stringsAsFactors = FALSE)
      }
    }
    if (is.null(window)) {
      q_df <- .prior_quantiles_of(smooth, label, x)
      if (!is.null(q_df)) {
        if (!identical(transform, "identity")) {
          qv <- as.numeric(q_df[1L, c("q_lo", "q25", "q50", "q75", "q_hi")])
          qt <- vapply(seq_along(qv), function(ii) {
            if (!is.finite(qv[ii])) return(qv[ii])
            res_q <- tryCatch(convert(qv[ii])$value, error = function(e) NA_real_)
            if (length(res_q) == 1L && is.finite(res_q)) res_q else if (ii == 1L) -Inf else if (ii == 5L) Inf else NA_real_
          }, numeric(1))
          if (all(is.finite(qt[2:4]))) {
            q_df[1L, c("q_lo", "q25", "q50", "q75", "q_hi")] <- as.list(qt)
            quantiles <- q_df
          }
        } else {
          quantiles <- q_df
        }
      }
    }
    poles <- .prior_poles_of(smooth, label, convert, transform)
    if (is.null(window) && identical(transform, "identity")) {
      target_tr <- attr(cover_range, "target_transform", exact = TRUE)
      if (is.list(target_tr)) {
        target_poles <- .prior_transform_poles(smooth, label, target_tr$source, target_tr$to,
                                               target_tr$link, isTRUE(target_tr$log_sd))
      }
    }
  } else {
    poles <- NULL
  }
  list(curves = curves, spikes = spikes, bounds = bounds, poles = poles,
       range_window = range_window, quantiles = quantiles, target_poles = target_poles)
}

.prior_record <- function(object, parameter, options) {
  analysis <- inherits(object, "brma")
  source <- if (analysis) .analysis(object, allow_prior = TRUE)$source
  if (analysis) {
    .plot_require(!anyDuplicated(names(options)), "Specify prior options only once.")
    select <- .prior_selector(parameter, options$parameter_mods, options$parameter_scale,
                              .chart_or(options$component, "auto"))
    parameter <- .chart_or(select$parameter, switch(select$component, scale = "tau", bias = "bias", "mu"))
    options$parameter_mods <- options$parameter_scale <- NULL
    options$component <- select$component
  }
  one <- function(id) {
    if (analysis && identical(id, "bias") && options$component %in% c("bias", "auto")) {
      a <- .analysis(object, allow_prior = TRUE)
      if (is.null(a$bias)) .invalid("The model has no publication bias component.")
      families <- c(if ("selection" %in% a$bias$kind) "omega",
                    if (any(a$bias$kind %in% c("PET","PEESE"))) "pet_peese")
      .plot_require(length(families) > 0L, "This model has no publication bias parameters.")
      # An averaged bias model can contain both a probability step function
      # and an effect-size shift. The two axes must never be merged.
      if (length(families) > 1L) {
        panels <- setNames(lapply(families, one), families)
        return(.plot_record(.chart_or(source, "prior"), "prior", families, list(panels = panels)))
      }
      id <- families[1L]
    }
    id_pub <- if (analysis && !is.null(id)) {
      a_mv <- .analysis(object, allow_prior = TRUE)$mv
      if (!is.null(a_mv)) .component_coordinate(a_mv, id, public = TRUE) else id
    } else id
    .plot_record(.chart_or(source, "prior"), "prior", id_pub, .prior_panel(object, id, options))
  }
  if (length(parameter) <= 1L) return(one(parameter))
  .plot_require(analysis, "Select a single prior law.")
  panels <- setNames(lapply(parameter, one), parameter)
  .plot_record(.chart_or(source, "prior"), "prior", parameter, list(panels = panels))
}

# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Prior band for a publication bias mechanism
#'
#' Prepares standalone PET and PEESE bands or assembles prior layers for `.prior_record()`.
#'
#' @section Model and estimand of the shift at a given standard error:
#' For a slope \eqn{B} with the declared prior and standard error \eqn{s\ge0},
#' the standalone shift from zero is \eqn{D(s)=B s^k} with \eqn{k=1}
#' for PET and \eqn{k=2} for PEESE. The combined model band uses fitted
#' effect units and zero intercept. Each mechanism contributes its prior
#' weight, with shift `fit$bias$sign` times \eqn{D(s)} for PET or PEESE
#' and zero otherwise. Conditional bands renormalize over PET and PEESE.
#' Display the median and central 95 percent prior interval at each standard error.
#'
#' @section Derivation:
#' 1. `BayesTools::bt_quantile()` returns `qs` for the slope at probabilities
#'    0.025, 0.5 and 0.975. As `scale_x` is nonnegative, the displayed
#'    quantiles are \eqn{g(s^k Q_B(p))} for an increasing link \eqn{g}.
#' 2. For the combined band `.bias_prior_curve()` partitions 10,000 midpoint
#'    probabilities by mechanism weight, rescales within each branch for
#'    the slope quantile and takes type-1 quantiles of the resulting shifts.
#'    Selection bins repeat their summaries at both ends.
#' 3. For scalar panels use `.prior_density_parts()`. To draw spikes on a
#'    common axis, scale their heights by `ratio`, the largest curve height
#'    divided by the largest mass when both are available, otherwise one.
#'
#' @section What must not change:
#' Keep the shift separate from the intercept and selection probabilities.
#' Only `mass` represents spike probability.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' * `tests/testthat/test-prior-display.R`
#'
#' @param object Analysis or standalone law.
#' @param parameter Requested quantity.
#' @param options Plot settings.
#' @param cover_range Optional overlay range.
#' @return Prepared band or scalar prior layers.
#' @noRd
.prior_panel <- function(object, parameter, options, cover_range = NULL) {
  defaults <- list(conditional = FALSE, standardized_coefficients = TRUE, component = "auto",
                   n_points = 1000L, prior_range = NULL, transform = NULL, output_measure = NULL,
                   transformation = NULL, rescale_p_values = TRUE, par_name = NULL, type = NULL, rows = NULL)
  if (length(options)) {
    if (is.null(names(options)) || anyDuplicated(names(options)) ||
        !all(names(options) %in% names(defaults))) .plot_error("Unknown or duplicate prior option.")
    defaults[names(options)] <- options
  }
  opts <- defaults
  if (!is.null(opts$type)) .plot_choice(opts$type, c("mechanism", "density"), "type")
  .plot_flag(opts$conditional, "conditional")
  .plot_flag(opts$standardized_coefficients, "standardized_coefficients")
  .plot_flag(opts$rescale_p_values, "rescale_p_values")
  if (!is.null(opts$output_measure) && (!inherits(object, "brma") ||
      (!is.null(parameter) && !parameter %in% c("mu", "effect", "intercept", "mu_intercept")))) {
    .invalid("A measurement conversion requires the location intercept of an analysis.")
  }
  if (!is.null(opts$transform) && !is.null(opts$transformation)) .invalid("Select a single transformation.")
  transform <- if (is.null(opts$transform)) opts$transformation else opts$transform
  if (is.null(transform)) transform <- "identity"
  if (is.character(transform)) transform <- tolower(transform)
  .plot_choice(transform, c("identity", "exp", "tanh"), "transform")
  if (!is.null(opts$output_measure)) {
    if (transform == "tanh") .invalid("Specify either output_measure or a tanh transformation.")
    measure <- .analysis(object, allow_prior = TRUE)$measure
    transform <- list(source = measure, to = opts$output_measure, link = transform)
  }
  n <- opts$n_points
  .plot_require(.positive(n) && n == floor(n) && n >= 2L, "Supply at least two prior grid points.")
  limits <- opts$prior_range
  if (!is.null(limits)) {
    .plot_require(is.numeric(limits) && length(limits) == 2L && all(is.finite(limits)) &&
                  diff(limits) > 0, "Use an increasing, finite prior display range.")
  }
  if (inherits(object, "bias_mechanism") && object$kind %in% c("PET", "PEESE") &&
      (is.null(opts$type) || identical(opts$type, "mechanism"))) {
    if (is.list(transform)) .unsupported("Measurement conversion on a standalone PET/PEESE prior")
    lim_use <- if (is.null(limits)) c(0, 1) else limits
    .plot_require(lim_use[1L] >= 0, "Standard errors must be nonnegative.")
    x_se <- seq(lim_use[1L], lim_use[2L], length.out = n)
    qs <- BayesTools::bt_quantile(object$law, c(0.025, 0.5, 0.975))
    .plot_require(length(qs) == 3L && all(is.finite(qs)), "Prior intervals exceed the displayed range.")
    scale_x <- if (identical(object$kind, "PEESE")) x_se^2 else x_se
    band <- rbind(qs[1L] * scale_x, qs[2L] * scale_x, qs[3L] * scale_x)
    if (identical(transform, "exp")) {
      band <- exp(band)
    } else if (identical(transform, "tanh")) {
      band <- tanh(band)
    }
    .plot_require(all(is.finite(band)), "Prior intervals exceed the displayed range.")
    disp_name <- object$kind
    if (!is.null(opts$par_name)) {
      .plot_require(is.character(opts$par_name) && length(opts$par_name) == 1L &&
                    !is.na(opts$par_name) && nzchar(opts$par_name),
                    "Supply a single nonempty prior label.")
      disp_name <- opts$par_name
    }
    info <- BayesTools::bt_law_info(object$law, digits = 2L, show_contrast = FALSE)
    trunc <- isTRUE(info$truncated)
    display <- list(
      name = disp_name,
      family = info$family_label,
      params = info$params_text,
      truncated = trunc,
      lower = if (trunc) info$lower_text else "",
      upper = if (trunc) info$upper_text else "",
      lower_inf = trunc && is.infinite(info$support[1L]),
      upper_inf = trunc && is.infinite(info$support[2L]),
      lower_neg = trunc && is.infinite(info$support[1L]) && info$support[1L] < 0
    )
    return(list(
      line = data.frame(x = x_se, low = band[1L, ], y = band[2L, ], high = band[3L, ]),
      studies = NULL,
      curve_type = "pet_peese",
      display = display,
      standalone_bias = TRUE,
      transformation = if (!identical(transform, "identity")) transform else NULL,
      xlim = lim_use,
      xlim_explicit = !is.null(limits)
    ))
  }
  if (identical(parameter, "pet_peese") && opts$component %in% c("bias", "auto")) {
    a <- .analysis(object, allow_prior = TRUE)
    .plot_require(any(a$bias$kind %in% c("PET","PEESE")), "The model has no PET or PEESE terms.")
    .plot_require(identical(transform, "identity"), "Plot the PET-PEESE shift in the fitted effect units.")
    if (is.null(limits)) limits <- c(0,1)
    .plot_require(limits[1L] >= 0, "Standard errors must be nonnegative.")
    return(.bias_prior_curve(a, seq(limits[1L], limits[2L], length.out = n), NULL,
                             shift_only = TRUE, conditional = opts$conditional))
  }
  selected <- .prior_selector(parameter, NULL, NULL, opts$component)
  if (length(selected$parameter) == 1L && !inherits(object, c("bt_law", "bias_mechanism", "marginal_means.brma"))) {
    named <- .plot_name(.analysis(object, allow_prior = TRUE), selected$parameter, selected$component, isTRUE(opts$standardized_coefficients))
    selected <- list(parameter = named$label, component = named$component)
  }
  parts <- .prior_request(object, selected$parameter, selected$component,
                          opts$standardized_coefficients, opts$conditional, opts$rows)
  if (inherits(parts, "bias_prior_band")) {
    if (!identical(transform, "identity") || !is.null(limits)) .unsupported("Transforming a weightfunction")
    cuts <- parts$cuts
    ticks <- if (opts$rescale_p_values) seq(0, 1, length.out = length(cuts)) else cuts
    line <- data.frame(x = as.vector(rbind(ticks[-length(ticks)], ticks[-1L])),
                       parts$bins[rep(seq_len(nrow(parts$bins)), each = 2L), , drop = FALSE])
    return(list(cuts = cuts, ticks = ticks, line = line, studies = NULL))
  }
  if (is.null(names(parts))) .unsupported("An aggregate bias prior density. Select omega, PET or PEESE")
  labels <- names(parts)
  if (is.null(opts$par_name) && !inherits(object, c("bt_law", "bias_mechanism"))) {
    a <- tryCatch(.analysis(object, allow_prior = TRUE), error = function(e) NULL)
    if (!is.null(a$mv)) {
      labels <- vapply(labels, function(s) .scale_sd_label(a, .component_coordinate(a$mv, s, public = TRUE)),
                       character(1L), USE.NAMES = FALSE)
    }
  }
  if (!is.null(opts$par_name)) {
    .plot_require(is.character(opts$par_name) && length(opts$par_name) == length(parts) &&
                  !anyNA(opts$par_name) && all(nzchar(opts$par_name)) && !anyDuplicated(opts$par_name),
                  "Supply one unique label per prior curve.")
    labels <- opts$par_name
  }
  if (is.null(cover_range) && is.null(limits) && is.list(transform)) {
    cover_range <- .prior_cover_range(
      transform$source, transform$to, transform$link,
      log_sd = FALSE, standalone_overlay = TRUE
    )
  }
  layers <- lapply(seq_along(parts), function(i) {
    .prior_density_parts(parts[[i]], labels[i], n, transform, limits, cover_range = cover_range)
  })
  curves <- do.call(rbind, lapply(layers, "[[", "curves"))
  spikes <- do.call(rbind, lapply(layers, "[[", "spikes"))
  bounds <- do.call(rbind, Filter(Negate(is.null), lapply(layers, "[[", "bounds")))
  poles <- do.call(rbind, Filter(Negate(is.null), lapply(layers, "[[", "poles")))
  target_poles <- do.call(rbind, Filter(Negate(is.null), lapply(layers, "[[", "target_poles")))
  range_window <- do.call(rbind, Filter(Negate(is.null), lapply(layers, "[[", "range_window")))
  quantiles <- do.call(rbind, Filter(Negate(is.null), lapply(layers, "[[", "quantiles")))
  ratio <- if (!is.null(curves) && !is.null(spikes) && any(curves$y > 0)) {
    max(curves$y) / max(spikes$mass)
  } else 1
  if (!is.null(spikes)) spikes$y <- ratio * spikes$mass
  display <- NULL
  if (length(parts) == 1L) {
    if (!identical(transform, "identity")) {
      nm <- if (identical(labels[1L], "prior") && inherits(object, "bt_law")) "Value" else labels[1L]
      tag <- if (is.list(transform)) {
        if (!is.null(transform$link) && !identical(transform$link, "identity")) {
          paste0(transform$to, ", ", transform$link)
        } else transform$to
      } else transform
      display <- list(text = paste0(nm, " (", tag, ")"))
    } else {
      comps <- parts[[1L]]
      if (length(comps) == 1L && comps[[1L]]$multiplier == 1 && inherits(comps[[1L]]$law, "bt_law") &&
          !inherits(comps[[1L]]$law, c("bt_mixture", "bt_correlation", "structured_law", "bt_dirichlet"))) {
        law <- comps[[1L]]$law
        info <- BayesTools::bt_law_info(law, digits = 2L, show_contrast = FALSE)
        trunc <- isTRUE(info$truncated)
        display <- list(
          name = if (identical(labels[1L], "prior") && inherits(object, "bt_law")) "" else labels[1L],
          family = info$family_label,
          params = info$params_text,
          truncated = trunc,
          lower = if (trunc) info$lower_text else "",
          upper = if (trunc) info$upper_text else "",
          lower_inf = trunc && is.infinite(info$support[1L]),
          upper_inf = trunc && is.infinite(info$support[2L]),
          lower_neg = trunc && is.infinite(info$support[1L]) && info$support[1L] < 0
        )
      } else {
        all_bt <- all(vapply(comps, function(p) inherits(p$law, "bt_law"), logical(1)))
        nm <- if (identical(labels[1L], "prior") && inherits(object, "bt_law")) "" else labels[1L]
        if (!all_bt && nzchar(nm)) {
          display <- list(text = nm)
        } else {
          text <- vapply(comps, function(p) {
            factor <- if (p$multiplier != 1) paste0(.fmt_prior_num(p$multiplier, 2L), " * ") else ""
            mass <- if (p$mass != 1) paste0("(", .fmt_prior_num(p$mass, 2L), ") ") else ""
            paste0(mass, factor, .prior_label(p$law, 2L))
          }, "")
          display <- list(text = if (nzchar(nm)) paste0(nm, " ~ ", paste(text, collapse = " + ")) else paste(text, collapse = " + "))
        }
      }
    }
  }
  out <- list(labels = labels, curves = curves, spikes = spikes, ratio = ratio,
              conditional = opts$conditional && !(inherits(object, "brma") && .averages_spikes(.analysis(object, allow_prior = TRUE))))
  if (!is.null(bounds)) out$bounds <- bounds
  if (!is.null(poles) && nrow(poles)) out$poles <- poles
  if (!is.null(target_poles) && nrow(target_poles)) out$target_poles <- target_poles
  if (!is.null(range_window) && nrow(range_window)) out$range_window <- range_window
  if (!is.null(quantiles) && nrow(quantiles)) out$quantiles <- quantiles
  if (!is.null(display)) out$display <- display
  out
}

.validate_prior_panel <- function(payload) {
  finite <- function(x) is.numeric(x) && !is.object(x) && is.null(dim(x)) && all(is.finite(x))
  if (!is.null(payload$line)) {
    line <- payload$line
    if (identical(payload$curve_type, "pet_peese")) {
      .plot_require(is.data.frame(line) && identical(names(line), c("x", "low", "y", "high")) &&
                    nrow(line) >= 2L && all(vapply(line, finite, logical(1))) &&
                    line$x[1L] >= 0 && all(diff(line$x) > 0) &&
                    all(line$low <= line$y & line$y <= line$high), "Invalid PET-PEESE prior curve.")
      return(invisible(NULL))
    }
    .plot_require(is.data.frame(line) && identical(names(line), c("x", "low", "y", "high")) &&
                  all(vapply(line, finite, logical(1))) && all(line$low >= 0 & line$high >= line$low) &&
                  all(line$y >= 0) && finite(payload$cuts) && finite(payload$ticks) &&
                  length(payload$cuts) == length(payload$ticks) && length(payload$cuts) > 1L &&
                  all(diff(payload$cuts) > 0) && all(diff(payload$ticks) > 0) &&
                  identical(line$x, as.vector(rbind(payload$ticks[-length(payload$ticks)], payload$ticks[-1L]))),
                  "Invalid prior weightfunction band.")
    return(invisible(NULL))
  }
  .plot_require(is.character(payload$labels) && length(payload$labels) > 0L &&
                !anyNA(payload$labels) && !anyDuplicated(payload$labels) &&
                .positive(payload$ratio) && (!is.null(payload$curves) || !is.null(payload$spikes)),
                "Invalid prior groups or mass scale.")
  for (field in c("curves", "spikes")) {
    block <- payload[[field]]
    if (is.null(block)) next
    .plot_require(is.data.frame(block) && nrow(block) > 0L && finite(block$x) &&
                  finite(block$y) && all(block$y >= 0) && is.character(block$group) &&
                  all(block$group %in% payload$labels), "Invalid prior display coordinates.")
    if (field == "spikes") {
      .plot_require(finite(block$mass) && all(block$mass > 0) &&
                    all(tapply(block$mass, block$group, sum) <= 1 + 1e-12) &&
                    all(block$y == payload$ratio * block$mass), "Invalid prior point masses.")
    }
  }
  if (!is.null(payload$bounds)) {
    b <- payload$bounds
    .plot_require(is.data.frame(b) && identical(names(b), c("group", "lower", "upper")) &&
                  is.character(b$group) && is.numeric(b$lower) && is.numeric(b$upper) &&
                  !anyNA(b$group) && !anyNA(b$lower) && !anyNA(b$upper) &&
                  all(b$group %in% payload$labels) && all(b$lower <= b$upper),
                  "Invalid prior support bounds.")
  }
  invisible(NULL)
}

.prior_xlab_spec <- function(display, fallback) {
  if (is.null(display)) return(fallback)
  if (!is.null(display$text)) return(as.character(display$text)[1L])
  if (is.null(display$family)) return(fallback)
  qstr <- function(s) paste0('"', gsub('(["\\\\])', '\\\\\\1', s), '"')
  fam <- qstr(display$family)
  prm <- qstr(paste0("(", display$params, ")"))
  nm <- if (nzchar(display$name)) paste0(qstr(paste0(display$name, " ~ ")), " * ") else ""
  if (isTRUE(display$truncated)) {
    lo_expr <- if (isTRUE(display$lower_inf)) {
      if (isTRUE(display$lower_neg)) "-infinity" else "infinity"
    } else qstr(as.character(display$lower))
    hi_expr <- if (isTRUE(display$upper_inf)) "infinity" else qstr(as.character(display$upper))
    sub_expr <- paste0('"[" * ', lo_expr, ' * ", " * ', hi_expr, ' * "]"')
    txt <- paste0(nm, "italic(", fam, ") * ", prm, "[", sub_expr, "]")
  } else {
    txt <- paste0(nm, "italic(", fam, ") * ", prm)
  }
  list(text = txt, format = "plotmath")
}

.prior_xlab_expr <- function(display, fallback) {
  if (is.null(display)) return(fallback)
  if (!is.null(display$text)) return(display$text)
  if (is.null(display$family)) return(fallback)
  fam <- display$family
  prm <- paste0("(", display$params, ")")
  nm <- if (nzchar(display$name)) paste0(display$name, " ~ ") else ""
  if (isTRUE(display$truncated)) {
    lo_expr <- if (isTRUE(display$lower_inf)) {
      if (isTRUE(display$lower_neg)) quote(-infinity) else quote(infinity)
    } else display$lower
    hi_expr <- if (isTRUE(display$upper_inf)) quote(infinity) else display$upper
    sub_expr <- bquote("[" * .(lo_expr) * ", " * .(hi_expr) * "]")
    if (nzchar(nm)) {
      bquote(.(nm) * italic(.(fam)) * .(prm)[.(sub_expr)])
    } else {
      bquote(italic(.(fam)) * .(prm)[.(sub_expr)])
    }
  } else {
    if (nzchar(nm)) {
      bquote(.(nm) * italic(.(fam)) * .(prm))
    } else {
      bquote(italic(.(fam)) * .(prm))
    }
  }
}

.draw_prior_panel <- function(payload, plot_type, ..., main = NULL, xlab = NULL, ylab = NULL,
                              col = NULL, legend = NULL, xlim = NULL, ylim = NULL) {
  gg <- identical(plot_type, "ggplot")
  if (!is.null(payload$line)) {
    weights <- !identical(payload$curve_type, "pet_peese")
    if (!weights && is.null(ylab)) {
      base_ylab <- if (isTRUE(payload$standalone_bias)) "Effect size" else "Effect-size shift"
      ylab <- if (is.null(payload$transformation)) {
        base_ylab
      } else if (identical(payload$transformation, "exp")) {
        paste0("Exponentiated ", tolower(base_ylab))
      } else {
        paste0(base_ylab, " (", payload$transformation, ")")
      }
    }
    if (is.null(main) && !is.null(payload$display)) {
      main <- .prior_xlab_expr(payload$display, NULL)
    }
    return(.draw_bias_panel(payload, weights, gg, col, main, xlab, ylab, xlim, ylim, ...))
  }
  if (is.null(xlab)) {
    fallback <- if (length(payload$labels) == 1L) payload$labels else "Value"
    xlab <- .prior_xlab_spec(payload$display, fallback)
  }
  if (is.null(ylab)) ylab <- if (is.null(payload$curves)) "Probability" else "Density"
  if (is.null(legend)) legend <- length(payload$labels) > 1L
  .plot_flag(legend, "legend")
  .draw_series(payload, FALSE, gg, legend, col, main, xlab, ylab, xlim, ylim, ...)
}

#' @title Print Prior Distributions
#'
#' @description Inspect a declared prior or a model term. An analysis created
#' with `only_priors = TRUE` supports these queries before sampling.
#'
#' @details For a single global scale regression, \code{"log_tau_intercept"}
#' returns the log-SD intercept. \code{"exp(intercept)"}
#' selects its natural scale. With \code{standardized_coefficients = FALSE} their
#' distribution includes the shift from centering of Gaussian slopes. `tau`, `tau2` and the
#' total standard deviation of each random effect are the adjusted ones of [summary_heterogeneity()],
#' with continuous predictors at their mean if the fitting call scaled them, for both values of
#' `standardized_coefficients`. The standard deviations and correlations of the coefficients of random
#' slopes, as `tau(intercept)` and `tau(x)`, follow `standardized_coefficients`.
#' Likewise, `mu` is the adjusted effect, and `intercept` follows
#' `standardized_coefficients`. For
#' random effects, select the quantity by name, e.g. \code{"tau(x)"},
#' \code{"tau2_prop(x)"} or \code{"rho(intercept,x)"}. Use \code{component =
#' "random"} to disambiguate a selection. Explicit independent SD priors apply
#' to each coefficient axis. With several random blocks, qualify the selector,
#' for example \code{"study: tau(intercept)"}. For identical independent
#' half-normal SD laws, the squared root-mean-square SD has a gamma law.
#' Variance shares and multipliers are also available without a declared
#' allocation for these axes and for fixed SDs with a positive sum of squares.
#' For independently switched random intercepts, `tau` and `tau2` are the SD and
#' variance of the total over the included components, as are `tau_total` and
#' `tau2_total`. With a scale regression
#' `tau` and `tau2` are instead the adjusted SD and variance before
#' switching. Use `tau_slab` for the SD before switching. For
#' component-specific scale models of several random effects, select the scale by
#' its fitted name. An unqualified `tau` does not identify a component.
#'
#' To inspect the random structure as a whole, request `parameter = "random"`.
#' Choose a component when a term appears in both location and scale. The
#' arguments `parameter_mods` and `parameter_scale` are alternatives to
#' `parameter`. Supply distinct, nonempty names through only one of these
#' arguments. A conflicting component raises `RoBMA_component_mismatch`. The
#' default prints coefficients on the fitted predictor scale. Use
#' `standardized_coefficients = FALSE` to match the default scale of
#' [summary.brma()]. When the original predictor basis is unavailable, the
#' printed label identifies the fitted scale.
#'
#' @param x Fitted analysis, prior-only analysis or declared prior.
#'
#' @param ... Use `silent = TRUE` to retrieve the result without printing. Set
#' `digits` to an integer from 1 through 22 for significant digits in printed
#' scalar laws.
#'
#' @param parameter One or more terms. Printing with no selection shows the
#' available priors.
#'
#' @param parameter_mods,parameter_scale A term in the location or scale
#' predictor, respectively.
#'
#' @param component Choose \code{"auto"}, \code{"mods"}, \code{"location"},
#' \code{"scale"}, \code{"bias"} or \code{"random"} to resolve names.
#'
#' @param standardized_coefficients Use the fitted design coordinates. \code{FALSE}
#' projects supported terms to the original predictor basis.
#'
#' @return The selected law or projected components, invisibly. A weight
#' function projection gives cuts and marginal summaries. For an analysis,
#' multiple terms or a request without a term give a named list.
#'
#' @seealso [plot_prior()], [prior_random()]
#'
#' @examples
#' \dontrun{
#' if (requireNamespace("metadat", quietly = TRUE)) {
#'   data(dat.lehmann2018, package = "metadat")
#'   priors <- BMA(
#'     yi          = yi,
#'     vi          = vi,
#'     mods        = ~ Preregistered,
#'     data        = dat.lehmann2018,
#'     measure     = "SMD",
#'     only_priors = TRUE
#'   )
#'
#'   print_prior(priors)
#'   print_prior(priors, parameter = "mu")
#'   print_prior(priors, parameter = "tau")
#'   print_prior(priors, parameter = "Preregistered", component = "mods")
#' }
#' }
#' @order 1
#' @rdname print_prior
print_prior <- function(x, ...) UseMethod("print_prior")

#' @title Plot Prior Distributions
#'
#' @description Plot a standalone scalar prior, a publication bias mechanism with
#' parameters or a model term. Regularized, ordered and Dirichlet priors need the
#' design of an analysis: use them in a model and select the term. An analysis created with
#' \code{only_priors = TRUE} supports the same prior queries without any
#' posterior draws.
#'
#' @details For \code{parameter = "bias"}, selection branches give the weight
#' band and PET or PEESE branches give the effect-size shift as a function of the
#' standard error, measured from zero. When both mechanisms are present they use
#' separate panels. Select PET or PEESE directly for the scalar coefficient
#' distribution. Standalone \code{prior_PET()} and \code{prior_PEESE()} objects
#' default to the implied effect-size band over standard error (\code{type =
#' "mechanism"}). Pass \code{type = "density"} to plot the scalar slope density
#' instead. \code{prepare_plot(x, "prior", c("mu", "tau"))} stores both prior
#' panels in the same detached record.
#'
#' Student factor contrasts use the joint radial scale, including its degrees of
#' freedom. The displayed prior of a partial ordered level integrates over the
#' corresponding beta sum of Dirichlet increments. The smooth portions of
#' hierarchical shrinkage and allocated SD priors are computed by deterministic
#' quadrature over their declared scale laws. This display approximation does not
#' enter posterior inference. The plot omits flagged singularities at zero and
#' represents atoms separately.
#'
#' For a single global scale regression, \code{"log_tau_intercept"} returns the
#' log-SD intercept. \code{"exp(intercept)"}
#' displays its natural scale. With \code{standardized_coefficients = FALSE} their
#' distribution includes the shift from centering of Gaussian slopes. `tau`, `tau2` and the
#' total standard deviation of each random effect are the adjusted ones of [summary_heterogeneity()],
#' with continuous predictors at their mean if the fitting call scaled them, for both values of
#' `standardized_coefficients`. The standard deviations and correlations of the coefficients of random
#' slopes, as `tau(intercept)` and `tau(x)`, follow `standardized_coefficients`.
#' Likewise, `mu` is the adjusted effect, and `intercept` follows
#' `standardized_coefficients`. For
#' random effects, select the quantity by name, e.g. \code{"tau(x)"},
#' \code{"tau2_prop(x)"} or \code{"rho(intercept,x)"}. Use \code{component =
#' "random"} to disambiguate a selection. Explicit independent SD priors apply
#' to each coefficient axis. With several random blocks, qualify the selector,
#' for example \code{"study: tau(intercept)"}. For identical independent
#' half-normal SD laws, the squared root-mean-square SD has a gamma law.
#' Variance shares and multipliers are also available without a declared
#' allocation for these axes and for fixed SDs with a positive sum of squares.
#' For independently switched random intercepts, `tau` and `tau2` are the SD and
#' variance of the total over the included components, as are `tau_total` and
#' `tau2_total`. With a scale regression
#' `tau` and `tau2` are instead the adjusted SD and variance before
#' switching. Use `tau_slab` for the SD before switching. For
#' component-specific scale models of several random effects, select the scale by
#' its fitted name. An unqualified `tau` does not identify a component. Prepare an independent plot
#' record with \code{prepare_plot(x, "prior", parameter)}. The continuous curve
#' includes its probability weight, while point masses appear separately. The
#' location prior of a factor uses its fitted contrasts. Linear combinations of
#' untruncated Normal and point laws use their exact mixture distribution. A
#' cumulative weight prior uses the marginal beta law of a Dirichlet tail sum.
#' For an ordered interaction, select a specific level combination when only
#' its projection is needed. A partial sum along one ordered factor can have a
#' prior even if a combination requiring partial sums along several factors is
#' unavailable.
#'
#' @param x Fitted analysis, prior-only analysis or declared prior.
#'
#' @param ... Use `as_data = TRUE` for the numerical payload. Supply `n_points`
#' (an integer of at least two, default 1000), `prior_range` (two increasing
#' finite limits in source units), or display arguments to [draw_plot()]. For a
#' standalone PET or PEESE mechanism the range is in standard errors, starting
#' at zero or above. Use `type = "density"` for its slope instead. For
#' selection weights use `parameter = "omega"` and omit transformations and
#' ranges. By default p-value bins have equal width on the plot. Set
#' `rescale_p_values = FALSE` to preserve the cutoff spacing. For model
#' averages, `conditional = TRUE` requests the prior given inclusion of the
#' selected component.
#'
#' @param plot_type Either \code{"base"} or \code{"ggplot"}.
#'
#' @param parameter One or more terms. The default selects the location
#' intercept for the automatic component. With no term, the scale component
#' selects `tau` and the bias component selects `bias`. For random effects
#' choose one or more individual quantities. To see the full structure use
#' `print_prior(x, parameter = "random")`.
#'
#' @param parameter_mods,parameter_scale A term in the location or scale
#' predictor, respectively.
#'
#' @param standardized_coefficients Use the fitted design coordinates. \code{FALSE}
#' projects supported terms to the original predictor basis.
#'
#' @param output_measure Optional output units for a fitted location intercept.
#' Conversion includes the density Jacobian.
#'
#' @param transform Use `"identity"`, `"exp"` or `"tanh"`. The density includes
#' the change of variables. Use `"tanh"` without `output_measure`.
#'
#' @param component Choose \code{"auto"}, \code{"mods"}, \code{"location"},
#' \code{"scale"}, \code{"bias"} or \code{"random"} to resolve names.
#'
#' @return An invisible base result, a ggplot object, or the numerical payload
#' with `as_data = TRUE`. A multiple-term request returns a named list for base
#' graphics or a BayesTools plot collection for ggplot.
#'
#' @seealso [print_prior()], [prepare_plot()], [draw_plot()]
#'
#' @examples
#' \dontrun{
#' if (requireNamespace("metadat", quietly = TRUE)) {
#'   data(dat.lehmann2018, package = "metadat")
#'
#'   priors <- BMA(
#'     yi           = yi,
#'     vi           = vi,
#'     mods         = ~ Preregistered,
#'     data         = dat.lehmann2018,
#'     measure      = "SMD",
#'     only_priors  = TRUE
#'   )
#'
#'   plot_prior(priors, parameter = "mu")
#'   plot_prior(priors, parameter = "tau")
#'   plot_prior(priors, parameter = "Preregistered", component = "mods")
#' }
#' }
#' law <- prior("normal", list(0, 1))
#' print_prior(law)
#' panel <- prepare_plot(law, "prior")
#' draw_plot(panel)
#' @order 1
#' @rdname plot_prior
plot_prior <- function(x, ...) UseMethod("plot_prior")

.prior_print_options <- function(options) {
  if (length(options) && (is.null(names(options)) || anyDuplicated(names(options)) ||
      !all(names(options) %in% c("silent", "digits")))) .unsupported("This prior display setting")
  silent <- .chart_or(options$silent, FALSE)
  .plot_flag(silent, "silent")
  digits <- .chart_or(options$digits, 2L)
  .chart_number(digits, "digits", 1, 22)
  .plot_require(digits == floor(digits), "Use a whole number of significant digits.")
  list(silent = silent, digits = digits)
}

.fmt_prior_mass <- function(w, digits = 2L) {
  if (!is.finite(w) || w <= 0 || w >= 1) return(.fmt_prior_num(w, digits))
  for (q in 2:100) {
    p <- round(w * q)
    if (p >= 1L && p < q && abs(w - p / q) <= 1e-12) {
      return(paste0(p, "/", q))
    }
  }
  .fmt_prior_num(w, digits)
}

.prior_label <- function(x, digits = 2L, show_contrast = TRUE) {
  if (inherits(x, "bias_mechanism")) {
    if (x$kind == "selection") {
      steps_str <- paste(.fmt_prior_num(x$steps, digits), collapse = ", ")
      w <- x$weights
      w_str <- if (is.list(w) && identical(w$type, "cumulative")) {
        paste0("omega ~ CumDirichlet(", paste(.fmt_prior_num(w$alpha, digits), collapse = ", "), ")")
      } else if (is.list(w) && identical(w$type, "fixed")) {
        paste0("omega = (", paste(.fmt_prior_num(w$omega, digits), collapse = ", "), ")")
      } else if (is.list(w) && identical(w$type, "independent")) {
        paste0(w$scale, " ~ ", .law_label(w$prior, digits = digits))
      } else {
        NULL
      }
      if (!is.null(w_str)) {
        return(paste0(x$side, " weights (", steps_str, "): ", w_str))
      }
      return(paste0(x$side, " weights: ", steps_str))
    }
    return(if (x$kind == "none") "None" else paste0(x$kind, ": ", .law_label(x$law, digits = digits)))
  }
  if (!inherits(x, "bt_law") &&
      x$distribution %in% c("bt_linear", "integrated", "beta_product_scale", "scale_shift", "mapped", "product", "rotation", "derived")) {
    if (!identical(x$distribution, "mapped")) return(x$label)
    offset <- if (x$offset != 0) paste0(.fmt_prior_num(x$offset, digits), if (x$multiplier < 0) " - " else " + ")
    size <- if (is.null(offset)) x$multiplier else abs(x$multiplier)
    factor <- if (size != 1) paste0(.fmt_prior_num(size, digits), " * ")
    return(paste0(offset, factor, x$label))
  }
  if (inherits(x, "bt_law")) {
    return(BayesTools::bt_law_info(x, digits = as.integer(digits), show_contrast = show_contrast)$label)
  }
  .law_label(x, if (show_contrast) x$contrast else NULL, digits)
}

.print_prior_bias <- function(b, silent = FALSE, digits = 2L) {
  if (is.null(b) || !length(b$branches)) return(list())
  branches <- b$branches
  priors <- b$prior
  alt <- b$alternative
  null_idx <- which(!alt)
  alt_idx <- which(alt)
  both_groups <- length(null_idx) > 0L && length(alt_idx) > 0L
  show_mass <- length(branches) > 1L || abs(priors[1L] - 1) > 1e-12
  fmt_branch <- function(idx, indent) {
    vapply(idx, function(k) {
      lbl <- .prior_label(branches[[k]], digits = digits)
      if (show_mass) {
        paste0(indent, "(", .fmt_prior_mass(priors[k], digits), ") ", lbl)
      } else {
        paste0(indent, lbl)
      }
    }, character(1L))
  }
  lines <- "bias:"
  if (both_groups) {
    lines <- c(lines, "  null:", fmt_branch(null_idx, "    "),
               "  alternative:", fmt_branch(alt_idx, "    "))
  } else {
    lines <- c(lines, fmt_branch(seq_along(branches), "  "))
  }
  if (!silent) cat(paste(lines, collapse = "\n"), "\n", sep = "")
  branches
}

#' @rdname print_prior
#' @method print_prior bt_law
#' @order 2
print_prior.bt_law <- function(x, ...) {
  settings <- .prior_print_options(list(...))
  if (!settings$silent) cat(.prior_label(x, settings$digits), "\n")
  invisible(x)
}

#' @rdname prior-display
#' @method print_prior bias_mechanism
#' @order 2
print_prior.bias_mechanism <- print_prior.bt_law

.print_measure <- function(parts, silent, digits = 2L) {
  if (inherits(parts, "bias_prior_band")) {
    if (!silent) print(data.frame(from = parts$cuts[-length(parts$cuts)],
                                  to = parts$cuts[-1L], parts$bins), row.names = FALSE, digits = digits)
    return(parts)
  }
  if (is.null(names(parts))) {
    if (!silent) for (x in parts) cat(.prior_label(x, digits), "\n")
    return(parts)
  }
  out <- lapply(names(parts), function(label) {
    terms <- parts[[label]]
    if (!silent) {
      show_contrast <- length(parts) == 1L && !grepl("[", label, fixed = TRUE)
      text <- vapply(terms, function(p) {
        factor <- if (p$multiplier != 1) paste0(.fmt_prior_num(p$multiplier, digits), " * ") else ""
        mass <- if (p$mass != 1) paste0("(", .fmt_prior_mass(p$mass, digits), ") ") else ""
        paste0(mass, factor, .prior_label(p$law, digits, show_contrast = show_contrast))
      }, "")
      cat(label, ": ", paste(text, collapse = " + "), "\n", sep = "")
    }
    if (length(terms) == 1L && terms[[1L]]$multiplier == 1) return(terms[[1L]]$law)
    terms
  })
  if (length(out) == 1L) out[[1L]] else setNames(out, names(parts))
}

.is_random_spec_request <- function(a, term, owner) {
  identical(term, "random") &&
    (owner == "random" || (owner == "auto" && !"random" %in% c(.term_names(a), .term_names(a, a$scale))))
}

.has_structured_random_prior <- function(a) {
  if (is.null(a$mv) || !length(a$mv$blocks)) return(FALSE)
  length(a$mv$blocks) > 1L || !is.null(a$mv$structure) ||
    !is.null(a$component_scale) || length(a$mv$switches) > 0L ||
    !is.null(a$scale)
}

# Model and estimand in .scale_prior() and .linear_prior().
.fmt_scale_prior_lines <- function(a, design, root_id, root_ids, indent,
                                   standardized_coefficients, digits, root = NULL) {
  fmt_parts <- function(parts) {
    text <- vapply(parts, function(p) {
      factor <- if (p$multiplier != 1) paste0(.fmt_prior_num(p$multiplier, digits), " * ") else ""
      mass <- if (p$mass != 1) paste0("(", .fmt_prior_mass(p$mass, digits), ") ") else ""
      paste0(mass, factor, .prior_label(p$law, digits))
    }, "")
    paste(text, collapse = " + ")
  }
  fmt_id <- function(id) fmt_parts(.coordinate_prior(a, id))
  out <- character(0)
  sp <- if (!standardized_coefficients) tryCatch(.scale_prior(a, "exp(intercept)", standardized = FALSE, conditional = FALSE, root = root),
                                                 error = function(e) NULL)
  out <- c(out, paste0(indent, "exp(intercept) ~ ", if (!is.null(sp)) fmt_parts(sp) else fmt_id(root_id),
                       if (is.null(sp) && !standardized_coefficients) " [fitted scale]"))
  if (length(root_ids)) {
    for (tm in setdiff(if (standardized_coefficients) unique(design$terms) else .term_names(a, design), "intercept")) {
      W <- .term_matrix(a, tm, standardized = standardized_coefficients, d = design)
      W <- W[, colnames(W) != design$ids[1L], drop = FALSE]
      tm_id <- design$ids[match(tm, design$terms)]
      if (standardized_coefficients && inherits(a$priors[[tm_id]], "structured_law")) {
        out <- c(out, paste0(indent, tm, " ~ ", fmt_id(tm_id)))
      } else {
        gate_key <- if (!is.na(tm_id)) a$model$groups[[tm_id]]
        lp <- tryCatch(.linear_prior(a, W, gate_key, FALSE), error = function(e) NULL)
        if (!is.null(lp)) {
          for (nm in names(lp)) {
            out <- c(out, paste0(indent, nm, " ~ ", fmt_parts(lp[[nm]])))
          }
        } else {
          idx_tm <- which(design$terms == tm)
          for (sid in design$ids[idx_tm]) {
            out <- c(out, paste0(indent, sid, " ~ ", fmt_id(sid), " [fitted scale]"))
          }
        }
      }
    }
  }
  out
}

.print_prior_scale_block <- function(a, standardized_coefficients, settings) {
  lines <- c(
    "scale: tau",
    .fmt_scale_prior_lines(a, a$scale, "tau", a$scale$ids[-1L], "  ",
                           standardized_coefficients, settings$digits, root = NULL)
  )
  if (!settings$silent) cat(paste(lines, collapse = "\n"), "\n", sep = "")
  structure(list(lines = lines), class = "bt_scale_prior_summary")
}

# Model and estimand in .random_prior() and .allocation_cases().
.print_prior_random <- function(a, standardized_coefficients, settings) {
  if (is.null(a$mv) || !length(a$mv$blocks)) {
    .invalid("The specified parameter 'random' is not available. The object does not contain random-effect priors.")
  }
  digits <- settings$digits
  fmt_parts <- function(parts) {
    text <- vapply(parts, function(p) {
      factor <- if (p$multiplier != 1) paste0(.fmt_prior_num(p$multiplier, digits), " * ") else ""
      mass <- if (p$mass != 1) paste0("(", .fmt_prior_mass(p$mass, digits), ") ") else ""
      paste0(mass, factor, .prior_label(p$law, digits))
    }, "")
    paste(text, collapse = " + ")
  }
  fmt_id <- function(id) fmt_parts(.coordinate_prior(a, id))
  fmt_num <- function(v) paste(.fmt_prior_num(v, digits), collapse = ", ")
  tau_name <- function(lbl) paste0("tau(", lbl, ")")
  # The SD of a level's deviation is a multiple of the SD of orthonormal columns.
  sd_factors <- function(plan) {
    if (is.null(plan$design)) return(rep("", length(.sd_labels(plan))))
    size <- vapply(paste0("tau(", .sd_labels(plan), ")"), function(label) .sd_source(plan, label, TRUE)$multiplier, 0, USE.NAMES = FALSE)
    ifelse(abs(size - 1) < 1e-8, "", paste0(vapply(size, .fmt_prior_num, "", digits), " * "))
  }

  fmt_scale_lines <- function(design, root_id, root_ids, indent, target_lbl, root = NULL) {
    .fmt_scale_prior_lines(a, design, root_id, root_ids, indent,
                           standardized_coefficients, digits, root = root)
  }

  fmt_cov_lines <- function(plan, indent, anchor = "tau_common", include_alloc = TRUE) {
    out <- character()
    if (is.null(plan)) return(out)
    fitted_note <- if (!standardized_coefficients && !is.null(plan$design) && length(plan$design$center) > 0L) {
      " [fitted scale]"
    } else ""
    q <- length(.sd_labels(plan))
    if (include_alloc && is.null(plan$axis_ids) && q > 1L && plan$type %in% c("us", "diag", "hcs", "har")) {
      alpha <- c(
        vapply(seq_len(q - 1L), function(k) plan$laws[[paste0("share", k)]]$parameters$alpha, 0),
        plan$laws[[paste0("share", q - 1L)]]$parameters$beta
      )
      mult <- plan$variance_multiplier
      mult_str <- if (!is.null(mult) && mult != 1) paste0(.fmt_prior_num(mult, digits), " * ") else ""
      out <- c(out, paste0(indent, "w ~ Dirichlet(", fmt_num(alpha), ")", fitted_note))
      lbls <- .sd_labels(plan)
      for (k in seq_len(q)) {
        out <- c(out, paste0(indent, tau_name(lbls[k]), " = ", sd_factors(plan)[k], anchor, " * sqrt(", mult_str, "w[", k, "])", fitted_note))
      }
    } else if (include_alloc && is.null(plan$axis_ids)) {
      factors <- sd_factors(plan)
      used <- nzchar(factors)
      if (any(used)) out <- c(out, paste0(indent, tau_name(.sd_labels(plan)[used]), " = ", factors[used], anchor, fitted_note))
    }
    if (!is.null(plan$cor_id)) {
      out <- c(out, paste0(indent, "rho ~ ", .prior_label(plan$laws[[plan$cor_id]], digits), fitted_note))
    } else if (!is.null(plan$lkj_eta)) {
      blocks <- Filter(function(unit) length(unit$columns) > 1L, plan$units)
      if (length(blocks)) {
        sizes <- paste0(vapply(blocks, `[[`, "", "label"), " [dim ", vapply(blocks, function(unit) length(unit$columns), 0L), "]")
        out <- c(out, paste0(
          indent, "R ~ LKJ-vine(eta = ", .fmt_prior_num(plan$lkj_eta, digits), ", fixed identity block on ",
          paste(sizes, collapse = ", "), ")", fitted_note
        ))
      } else {
        out <- c(out, paste0(indent, "R ~ LKJ(eta = ", .fmt_prior_num(plan$lkj_eta, digits), ")", fitted_note))
      }
    }
    out
  }

  keys <- names(a$mv$blocks)
  pub_keys <- .component_labels(a$mv, keys)
  has_gates <- length(a$mv$switches) > 0L || length(a$mv$component_plan$gates) > 0L
  # The splits of one allocation tree, whose first axis divides the SD 'sd'.
  tree_lines <- function(axes, sd = "tau") {
    lines <- character()
    skip_top <- length(axes) > 1L && length(axes[[1L]]$alpha) == 1L && !nzchar(axes[[1L]]$gates[1L])
    start_idx <- if (skip_top) 2L else 1L
    parent_ids <- unique(unlist(lapply(axes, function(ax) {
      if (length(ax$prefix)) ax$prefix[[length(ax$prefix)]]$id else integer()
    }), use.names = FALSE))
    skip_child <- rep(FALSE, length(axes))
    if (length(axes) > start_idx) {
      for (idx in seq.int(start_idx + 1L, length(axes))) {
        entry <- axes[[idx]]
        if (length(entry$alpha) == 1L && entry$multiplier == 1 && !nzchar(entry$gates[1L]) &&
            !idx %in% parent_ids && length(entry$prefix)) {
          parent_step <- entry$prefix[[length(entry$prefix)]]
          axes[[parent_step$id]]$labels[parent_step$index] <- entry$labels[1L]
          skip_child[idx] <- TRUE
        }
      }
    }
    for (idx in seq.int(start_idx, length(axes))) {
      if (skip_child[idx]) next
      entry <- axes[[idx]]
      is_root <- (idx == start_idx)
      aname <- if (is_root && skip_top) "heterogeneity" else
        if (!is.null(entry$name)) .component_labels(a$mv, entry$name) else if (is_root) "heterogeneity" else entry$id
      anchor <- if (is_root && has_gates) "tau_slab" else if (entry$multiplier == 1) "tau_total" else "tau_common"
      lines <- c(lines, paste0("  allocation: ", aname))
      if (is_root) {
        if (!is.null(a$scale)) {
          lines <- c(lines, paste0("    scale: ", anchor))
          lines <- c(lines, fmt_scale_lines(a$scale, "tau", a$scale$ids[-1L], "      ", anchor, root = NULL))
        } else {
          lines <- c(lines, paste0("    ", anchor, " ~ ", fmt_id(sd)))
        }
      } else {
        parent_step <- entry$prefix[[length(entry$prefix)]]
        parent_lbl <- .component_labels(a$mv, axes[[parent_step$id]]$labels[parent_step$index])
        lines <- c(lines, paste0("    ", anchor, " = ", tau_name(parent_lbl)))
      }
      lines <- c(lines, paste0("    w ~ Dirichlet(", fmt_num(entry$alpha), ")"))
      mult_str <- if (entry$multiplier != 1) paste0(.fmt_prior_num(entry$multiplier, digits), " * ") else ""
      block_has_gate <- FALSE
      for (k in seq_along(entry$labels)) {
        lbl_k <- .component_labels(a$mv, entry$labels[k])
        gate_note <- if (nzchar(entry$gates[k])) {
          block_has_gate <- TRUE
          paste0(" [inclusion: ", .fmt_prior_num(a$model$inclusion[[entry$gates[k]]], digits), "]")
        } else ""
        lines <- c(lines, paste0("    ", tau_name(lbl_k), " = ", anchor,
                                 " * sqrt(", mult_str, "w[", k, "])", gate_note))
      }
      if (block_has_gate) {
        lines <- c(lines, "    # excluded components drop to 0 without redistributing w")
      }
    }
    lines
  }

  lines <- "random:"
  if (!is.null(a$component_scale)) {
    for (j in seq_along(a$component_scale$roots)) {
      root <- a$component_scale$roots[[j]]
      pub_root <- .scale_root_label(a, root)
      if (isTRUE(root$allocated)) {
        axes <- .allocation_axis(a)$axes
        top <- a$mv$component_plan$paths[[root$blocks[1L]]][[1L]]$id
        own <- vapply(axes, function(axis) identical(axis$id, top) || length(axis$prefix) && identical(axis$prefix[[1L]]$id, top), NA)
        lines <- c(lines, tree_lines(axes[own], root$id))
        for (key in root$blocks) {
          plan <- .effect_plan(a, match(key, keys))
          if (is.null(plan)) next
          key <- .component_labels(a$mv, key)
          lines <- c(lines, paste0("  block: ", key, " (", plan$type, ")"), fmt_cov_lines(plan, "    ", anchor = tau_name(key)))
        }
      } else if (isTRUE(a$component_scale$explicit)) {
        plan <- .effect_plan(a, match(root$blocks, keys))
        hdr <- if (!is.null(plan)) paste0("  block: ", pub_root, " (", plan$type, ")") else paste0("  block: ", pub_root)
        lines <- c(lines, hdr)
        if (length(root$axis_ids)) {
          lbls <- .sd_labels(plan)
          for (k in seq_along(root$axis_ids)) {
            lines <- c(lines, paste0("    ", tau_name(lbls[k]), " ~ ", sd_factors(plan)[k], fmt_id(root$axis_ids[k]),
                                     if (!standardized_coefficients && !is.null(plan$design) && length(plan$design$center)) " [fitted scale]"))
          }
          lines <- c(lines, fmt_cov_lines(plan, "    ", include_alloc = FALSE))
        } else {
          anchor <- if (isTRUE(plan$variance_multiplier != 1)) "tau_common" else tau_name(pub_root)
          lines <- c(lines, paste0("    ", anchor, " ~ ", fmt_id(root$id)))
          lines <- c(lines, fmt_cov_lines(plan, "    ", anchor = anchor))
        }
      } else if (isTRUE(root$targeted) && length(root$ids) > 0L) {
        lines <- c(lines, paste0("  scale: ", tau_name(pub_root)))
        lines <- c(lines, fmt_scale_lines(root$design, root$id, root$ids, "    ", pub_root, root = root))
        if (length(root$blocks) > 1L) {
          sub_pub <- .component_labels(a$mv, root$blocks)
          lines <- c(lines, paste0("    w ~ Dirichlet(", fmt_num(rep(1, length(root$blocks))), ")"))
          for (k in seq_along(root$blocks)) {
            lines <- c(lines, paste0("    ", tau_name(sub_pub[k]), " = ", tau_name(pub_root), " * sqrt(w[", k, "])"))
          }
        }
        for (bk in root$blocks) {
          plan <- .effect_plan(a, match(bk, keys))
          if (!is.null(plan)) {
            bk_pub <- .component_labels(a$mv, bk)
            lines <- c(lines, paste0("    block: ", bk_pub, " (", plan$type, ")"))
            lines <- c(lines, fmt_cov_lines(plan, "      ", anchor = tau_name(bk_pub)))
          }
        }
      } else {
        # Unscaled component root alongside another scaled component
        if (length(root$blocks) == 1L) {
          bk <- root$blocks[1L]
          bk_pub <- .component_labels(a$mv, bk)
          plan <- .effect_plan(a, match(bk, keys))
          hdr <- if (!is.null(plan)) paste0("  block: ", bk_pub, " (", plan$type, ")") else paste0("  block: ", bk_pub)
          lines <- c(lines, hdr)
          lines <- c(lines, paste0("    ", tau_name(bk_pub), " ~ ", fmt_id(root$id)))
          lines <- c(lines, fmt_cov_lines(plan, "    ", anchor = tau_name(bk_pub)))
        } else {
          sub_pub <- .component_labels(a$mv, root$blocks)
          lines <- c(lines, paste0("  allocation: ", pub_root))
          lines <- c(lines, paste0("    tau_total ~ ", fmt_id(root$id)))
          lines <- c(lines, paste0("    w ~ Dirichlet(", fmt_num(rep(1, length(root$blocks))), ")"))
          for (k in seq_along(root$blocks)) {
            lines <- c(lines, paste0("    ", tau_name(sub_pub[k]), " = tau_total * sqrt(w[", k, "])"))
          }
        }
      }
    }
  } else if (length(keys) == 1L) {
    plan <- .effect_plan(a, 1L)
    hdr <- if (!is.null(plan)) paste0("  block: ", pub_keys[1L], " (", plan$type, ")") else paste0("  block: ", pub_keys[1L])
    lines <- c(lines, hdr)
    if (!is.null(a$scale)) {
      lines <- c(lines, paste0("    scale: ", tau_name(pub_keys[1L])))
      lines <- c(lines, fmt_scale_lines(a$scale, "tau", a$scale$ids[-1L], "      ", pub_keys[1L], root = NULL))
      lines <- c(lines, fmt_cov_lines(plan, "    ", anchor = tau_name(pub_keys[1L])))
    } else if (is.null(plan)) {
      lines <- c(lines, paste0("    ", tau_name(pub_keys[1L]), " ~ ", fmt_id("tau")))
    } else if (.mean_variance_anchor(a, 1L)) {
      aname <- if (!is.null(plan$allocation_name)) plan$allocation_name else pub_keys[1L]
      anchor <- if (!is.null(plan$variance_multiplier) && plan$variance_multiplier == 1L) "tau_total" else "tau_common"
      lines <- c(lines, paste0("    allocation: ", aname))
      lines <- c(lines, paste0("      ", anchor, " ~ ", fmt_id("tau")))
      lines <- c(lines, fmt_cov_lines(plan, "      ", anchor = anchor))
    } else {
      lines <- c(lines, paste0("    tau ~ ", fmt_id("tau")))
      lines <- c(lines, fmt_cov_lines(plan, "    ", anchor = "tau"))
    }
  } else if (length(keys) == 2L && is.null(a$mv$component_plan)) {
    root_anchor <- if (length(a$mv$switches) > 0L) "tau_slab" else "tau_total"
    lines <- c(lines, "  allocation: heterogeneity")
    if (!is.null(a$scale)) {
      lines <- c(lines, paste0("    scale: ", root_anchor))
      lines <- c(lines, fmt_scale_lines(a$scale, "tau", a$scale$ids[-1L], "      ", root_anchor))
    } else {
      lines <- c(lines, paste0("    ", root_anchor, " ~ ", fmt_id("tau")))
    }
    rho_parts <- .coordinate_prior(a, "rho")
    if (length(rho_parts) == 1L && rho_parts[[1L]]$mass == 1 && rho_parts[[1L]]$multiplier == 1 &&
        identical(rho_parts[[1L]]$law$distribution, "beta") &&
        rho_parts[[1L]]$law$lower == 0 && rho_parts[[1L]]$law$upper == 1) {
      # rho is block 2's share, so w = (1 - rho, rho) ~ Dirichlet(beta, alpha)
      alpha_vec <- c(rho_parts[[1L]]$law$parameters$beta, rho_parts[[1L]]$law$parameters$alpha)
      lines <- c(lines, paste0("    w ~ Dirichlet(", fmt_num(alpha_vec), ")"))
    } else {
      lines <- c(lines, paste0("    w[2] ~ ", fmt_parts(rho_parts)))
      lines <- c(lines, "    w[1] = 1 - w[2]")
    }
    for (k in seq_len(2L)) {
      gate_note <- if (length(a$mv$switches) && keys[k] %in% names(a$mv$switches)) {
        paste0(" [inclusion: ", .fmt_prior_num(a$model$inclusion[[a$mv$switches[[keys[k]]]]], digits), "]")
      } else ""
      lines <- c(lines, paste0("    ", tau_name(pub_keys[k]), " = ", root_anchor, " * sqrt(w[", k, "])", gate_note))
    }
    if (length(a$mv$switches) > 0L) {
      lines <- c(lines, "    # excluded components drop to 0 without redistributing w")
    }
  } else {
    lines <- c(lines, tree_lines(.allocation_axis(a)$axes))
    for (j in seq_along(keys)) {
      plan <- .effect_plan(a, j)
      if (!is.null(plan)) {
        lines <- c(lines, paste0("  block: ", pub_keys[j], " (", plan$type, ")"))
        lines <- c(lines, fmt_cov_lines(plan, "    ", anchor = tau_name(pub_keys[j])))
      }
    }
  }
  if (!settings$silent) cat(paste(lines, collapse = "\n"), "\n", sep = "")
  structure(list(lines = lines, blocks = pub_keys), class = "bt_random_prior_summary")
}

#' @rdname print_prior
#' @method print_prior brma
#' @order 2
print_prior.brma <- function(x, parameter, parameter_mods, parameter_scale, component = "auto",
                             ..., standardized_coefficients = TRUE) {
  a <- .analysis(x, allow_prior = TRUE)
  settings <- .prior_print_options(list(...))
  .flag(standardized_coefficients, "standardized_coefficients")
  select <- .prior_selector(if (!missing(parameter)) parameter, if (!missing(parameter_mods)) parameter_mods,
                            if (!missing(parameter_scale)) parameter_scale, component)
  if (is.null(select$parameter)) {
    names_of <- function(d) if (standardized_coefficients) unique(d$terms) else .term_names(a, d)
    location <- names_of(a$design)
    if (!a$has_mods) location[location == "intercept"] <- "mu"
    scales <- setdiff(names_of(a$scale), "intercept")
    requests <- setNames(as.list(location), location)
    owner <- setNames(rep("mods", length(location)), location)
    structured_mv <- .has_structured_random_prior(a)
    uni_scale <- !structured_mv && !is.null(a$scale) && length(scales) > 0L
    if (structured_mv) {
      rk <- if ("random" %in% names(requests)) "__random_block__" else "random"
      requests[[rk]] <- "random"
      owner[rk] <- "random"
    } else if (uni_scale) {
      requests[["__scale_block__"]] <- "__scale_block__"
      owner["__scale_block__"] <- "scale"
      if ("rho" %in% names(a$priors) && !"rho" %in% names(requests)) {
        requests$rho <- "rho"
        owner["rho"] <- "random"
      }
    } else {
      if (is.null(a$component_scale)) {
        tk <- if ("tau" %in% names(requests)) "__tau_block__" else "tau"
        requests[[tk]] <- "tau"
        owner[tk] <- "scale"
      }
      if ("rho" %in% names(a$priors) && !"rho" %in% names(requests)) {
        requests$rho <- "rho"
        owner["rho"] <- "random"
      }
    }
    if (!is.null(a$budget)) {
      requests[c("total_heterogeneity", "R2")] <- c("total_heterogeneity", "R2")
      owner[c("total_heterogeneity", "R2")] <- "scale"
    }
    if (!is.null(a$midpoint)) {
      id <- if (a$family == "binomial") "pi" else "phi"
      requests[[id]] <- id
      owner[id] <- "auto"
    }
    if (!is.null(a$bias)) {
      requests$bias <- "bias"
      owner["bias"] <- "bias"
    }
    if (select$component != "auto") {
      use <- owner == select$component
      if (select$component == "scale" && !any(use) && structured_mv &&
          (!is.null(a$scale) || !is.null(a$component_scale))) {
        use <- owner == "random"
      }
      requests <- requests[use]
      owner <- owner[use]
      if (!length(requests)) .invalid("No priors in this component.")
    }
  } else {
    requests <- setNames(as.list(select$parameter), select$parameter)
    owner <- rep(select$component, length(requests))
  }
  out <- lapply(seq_along(requests), function(i) {
    term <- requests[[i]]
    if (identical(term, "__scale_block__")) {
      return(.print_prior_scale_block(a, standardized_coefficients, settings))
    }
    if (.is_random_spec_request(a, term, owner[i])) {
      return(.print_prior_random(a, standardized_coefficients, settings))
    }
    if (!is.null(a$budget) && term %in% c("tau", "total_heterogeneity", "R2") && owner[i] != "mods") {
      parts <- switch(term, tau = .prior_request(x, term, "auto", standardized_coefficients, FALSE)[[1L]], total_heterogeneity = .declared_total(a), list(.prior_component(a$budget$share)))
      # The declared share is that of all moderators. The declared total is not the one of the
      # model if excluded moderators leave it.
      if (term == "R2" && (any(a$budget$terms < 1) || a$budget$total_inclusion < 1)) term <- "R2 (all moderators included)"
      if (term == "total_heterogeneity" && a$budget$remove) term <- "total_heterogeneity (before the exclusion of moderators)"
      return(.print_measure(setNames(list(parts), term), settings$silent, settings$digits))
    }
    if (identical(term, "bias") && owner[i] %in% c("auto", "bias") && !is.null(a$bias)) {
      return(.print_prior_bias(a$bias, settings$silent, settings$digits))
    }
    # a prior of several coefficients is printed as it is stated
    reference <- if (!is.null(a$component_scale) && owner[i] %in% c("auto", "scale", "random")) .scale_reference(a, term)
    design <- if (!is.null(reference)) reference$root$design else if (owner[i] == "scale" || owner[i] == "auto" && !term %in% a$design$terms) a$scale else
      if (owner[i] %in% c("auto", "mods", "location")) a$design
    id <- if (standardized_coefficients && term %in% design$terms) design$ids[match(term, design$terms)]
    if (!is.null(id) && inherits(a$priors[[id]], "structured_law")) {
      return(.print_measure(setNames(list(.coordinate_prior(a, id)), term), settings$silent, settings$digits))
    }
    parts <- .prior_request(x, term, owner[i], standardized_coefficients, FALSE)
    .print_measure(parts, settings$silent, settings$digits)
  })
  if (length(out) == 1L && !is.null(select$parameter)) return(invisible(out[[1L]]))
  invisible(setNames(out, names(requests)))
}

#' @name prior_display
#' @title Display prior-only analyses and publication mechanisms
#'
#' @description Print or plot the priors from an analysis created with
#' `only_priors = TRUE`. Plot a standalone selection, PET or PEESE mechanism
#' or add it as an overlay. `prior_none()` has no plot of its own.
#'
#' @details For \code{parameter = "bias"}, selection branches give the weight
#' band and PET or PEESE branches give the effect-size shift as a function of the
#' standard error, measured from zero. When both mechanisms are present they use
#' separate panels. Select PET or PEESE directly for the scalar coefficient
#' distribution. Standalone \code{prior_PET()} and \code{prior_PEESE()} objects
#' default to the implied effect-size band over standard error (\code{type =
#' "mechanism"}). Pass \code{type = "density"} to plot the scalar slope density
#' instead. \code{prepare_plot(x, "prior", c("mu", "tau"))} stores both prior
#' panels in the same detached record.
#'
#' @param x A prior-only analysis or a publication mechanism.
#'
#' @param plot_type Graphics backend, either \code{"base"} or \code{"ggplot"}.
#'
#' @param ... For printing, \code{silent = TRUE} suppresses console output.
#' Call [print_prior()] directly to retrieve the selected law. Set
#' \code{digits} to an integer from 1 through 22 for the number of significant
#' digits in printed scalar laws. Both plots and overlays accept \code{as_data
#' = TRUE} to prepare the numerical payload only. For plotting, supply
#' \code{n_points}, \code{prior_range} in source units, or display arguments to
#' \code{\link{draw_plot}}.
#'
#' @return Printing returns the input invisibly. Drawing returns a base result
#' invisibly, a ggplot or overlay, or prepared values when requested.
#'
#' @seealso [plot_prior()], [print_prior()]
#' @order 1
#' @rdname prior-display
#' @method print only_priors.brma
print.only_priors.brma <- function(x, ...) {
  print_prior(x, ...)
  invisible(x)
}

#' @rdname prior-display
#' @method plot only_priors.brma
#' @order 2
plot.only_priors.brma <- function(x, ...) plot_prior(x, ...)

#' @rdname theme_robma
#' @method ggplot_add RoBMA_bias_mechanism_overlay
#' @order 2
ggplot_add.RoBMA_bias_mechanism_overlay <- function(object, plot, ...) {
  meta <- attr(object, "robma_bias_mech_meta", exact = TRUE)
  layers <- unclass(object)
  if (!is.null(meta)) {
    host_x <- plot$coordinates$limits$x
    if (is.null(host_x) || length(host_x) != 2L || any(!is.finite(host_x))) {
      xs <- unlist(lapply(plot$layers, function(l) if (is.data.frame(l$data) && "x" %in% names(l$data)) l$data$x), use.names = FALSE)
      xs <- xs[is.finite(xs)]
      if (length(xs) >= 2L) host_x <- range(xs)
    }
    if (!is.null(host_x) && length(host_x) == 2L && all(is.finite(host_x)) && host_x[2L] > 1) {
      lim_new <- c(max(0, host_x[1L]), host_x[2L])
      if (diff(lim_new) > 0) {
        rec <- prepare_plot(meta$x, "prior", parameter = NULL, component = meta$component,
                            conditional = meta$conditional, standardized_coefficients = meta$standardized_coefficients,
                            output_measure = meta$output_measure, transform = meta$transform,
                            transformation = meta$transformation, n_points = meta$n_points,
                            prior_range = lim_new, par_name = meta$par_name,
                            rescale_p_values = meta$rescale_p_values, type = meta$type)
        layers <- do.call(draw_plot, c(list(rec, "ggplot"), meta$draw_dots), quote = TRUE)
      }
    }
  }
  for (item in layers) plot <- ggplot2::ggplot_add(item, plot, ...)
  plot
}

.plot_prior_request <- function(x, parameter, plot_type, ..., component = "auto",
                                standardized_coefficients = TRUE, output_measure = NULL, transform = NULL,
                                transformation = NULL, n_points = 1000L, prior_range = NULL, par_name = NULL,
                                rescale_p_values = TRUE, conditional = FALSE, type = NULL, as_data = FALSE) {
  dots <- list(...)
  use_prior_range <- prior_range
  is_mech <- inherits(x, "bias_mechanism") && x$kind %in% c("PET", "PEESE") &&
    (is.null(type) || identical(type, "mechanism"))
  if (is_mech && !is.null(dots[["xlim"]])) {
    xl <- dots[["xlim"]]
    .plot_require(is.numeric(xl) && length(xl) == 2L && all(is.finite(xl)) &&
                  diff(range(xl)) > 0, "Supply two distinct finite limits for 'xlim'.")
    xr <- range(xl)
    .plot_require(xr[2L] > 0, "PET/PEESE mechanism plots require a positive upper standard-error limit.")
    if (is.null(use_prior_range)) use_prior_range <- c(max(0, xr[1L]), xr[2L])
  }
  if (is_mech && isTRUE(dots[["add"]]) && is.null(use_prior_range) && !isTRUE(as_data) &&
      identical(plot_type, "base") && grDevices::dev.cur() > 1L) {
    usr_x <- graphics::par("usr")[1:2]
    if (length(usr_x) == 2L && all(is.finite(usr_x))) {
      if (identical(graphics::par("xaxs"), "r")) {
        span <- diff(usr_x) / 1.08
        usr_x <- c(usr_x[1L] + 0.04 * span, usr_x[2L] - 0.04 * span)
      }
      if (usr_x[2L] > 1) use_prior_range <- c(max(0, usr_x[1L]), usr_x[2L])
    }
  }
  data <- prepare_plot(x, "prior", parameter = parameter, component = component, conditional = conditional,
                       standardized_coefficients = standardized_coefficients, output_measure = output_measure,
                       transform = transform, transformation = transformation,
                       n_points = n_points, prior_range = use_prior_range, par_name = par_name,
                       rescale_p_values = rescale_p_values, type = type)
  if (.flag(as_data,"as_data")) {
    if (!is.null(data$payload$panels)) return(lapply(data$payload$panels, "[[", "payload"))
    return(data$payload)
  }
  if (is_mech && isTRUE(dots[["add"]]) && is.null(prior_range) && identical(plot_type, "ggplot")) {
    out <- draw_plot(data, plot_type, ...)
    attr(out, "robma_bias_mech_meta") <- list(
      x = x, component = component, conditional = conditional,
      standardized_coefficients = standardized_coefficients,
      output_measure = output_measure, transform = transform,
      transformation = transformation, n_points = n_points,
      par_name = par_name, rescale_p_values = rescale_p_values,
      type = type, draw_dots = dots
    )
    class(out) <- c("RoBMA_bias_mechanism_overlay", "list")
    return(out)
  }
  draw_plot(data, plot_type, ...)
}

#' @rdname plot_prior
#' @method plot_prior bt_law
#' @order 2
plot_prior.bt_law <- function(x, plot_type = "base", ...) .plot_prior_request(x, NULL, plot_type, ...)

#' @rdname prior-display
#' @method plot_prior bias_mechanism
#' @order 2
plot_prior.bias_mechanism <- plot_prior.bt_law

#' @rdname plot_prior
#' @method plot_prior brma
#' @order 2
plot_prior.brma <- function(x, parameter = "mu", parameter_mods, parameter_scale,
                            standardized_coefficients = TRUE, output_measure = NULL, transform = NULL,
                            plot_type = "base", component = "auto", ...) {
  .analysis(x, allow_prior = TRUE)
  select <- .prior_selector(if (!missing(parameter)) parameter, if (!missing(parameter_mods)) parameter_mods,
                            if (!missing(parameter_scale)) parameter_scale, component)
  ids <- select$parameter
  if (is.null(ids)) ids <- switch(select$component, scale = "tau", bias = "bias", "mu")
  render <- function(id) .plot_prior_request(x, id, plot_type, ..., component = select$component,
    standardized_coefficients = standardized_coefficients, output_measure = output_measure, transform = transform)
  if (length(ids) == 1L) return(render(ids))
  result <- setNames(lapply(ids, render), ids)
  if (plot_type == "base") return(invisible(result))
  BayesTools::bt_plot_collection(result, ids = ids)
}

#' @rdname prior-display
#' @method plot bias_mechanism
#' @order 2
plot.bias_mechanism <- function(x, ...) plot_prior(x, ...)

#' @rdname prior-display
#' @method lines bias_mechanism
#' @order 2
lines.bias_mechanism <- function(x, ...) plot_prior(x, ..., add = TRUE)

#' @rdname prior-display
#' @method print bias_mechanism
#' @order 2
print.bias_mechanism <- function(x, ...) {
  print_prior(x, ...)
  invisible(x)
}

# The formula and the own name of a coefficient with a prefix, as in log_tau_f[b] or mu_x:z.
# NULL without a prefix, or if the prefix is a part of the name of a term.
# Model and estimand in `.prior_request()`.
.prefixed_coefficient <- function(a, parameter) {
  has <- function(design, name) {
    terms <- setdiff(.term_names(a, design), "intercept")
    cell <- .parse_cell(name, terms)
    name %in% terms || !is.null(.printed_terms(a, design)[[name]]) || !is.null(cell) && cell$term %in% terms && cell$name == cell$term
  }
  sides <- .coefficient_sides(a)
  if (any(vapply(sides, function(side) has(side$design, parameter), NA))) return(NULL)
  for (side in sides) for (lead in side$leads) {
    label <- substring(parameter, nchar(lead) + 1L)
    if (startsWith(parameter, lead) && nzchar(label) && has(side$design, label)) return(list(component = side$component, label = label))
  }
}
