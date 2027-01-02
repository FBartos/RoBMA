# A plot record is a numerical result. Only the preparation functions may
# inspect an analysis. Both graphics backends consume the same coordinates.
.plot_error <- function(message, class = "RoBMA_plot_data_error") {
  stop(errorCondition(message, class = unique(c(class, "RoBMA_plot_error", "RoBMA_error")), call = NULL))
}

# 'at_mean' marks the adjusted effect mu, whose key is that of the intercept
.resolved_selector <- function(key, component, at_mean = FALSE) {
  structure(as.character(key), component = component, at_mean = at_mean)
}

.plot_require <- function(ok, message) {
  if (!isTRUE(ok)) .plot_error(message)
}

.plot_choice <- function(x, choices, name) {
  if (!is.character(x) || length(x) != 1L || !x %in% choices) {
    .plot_error(paste0("Supported ", name, " values are ", paste(choices, collapse = ", "), "."),
                "RoBMA_unsupported_plot")
  }
}

.plot_flag <- function(x, name) {
  .plot_require(is.logical(x) && length(x) == 1L && !is.na(x),
                paste0("Supply TRUE or FALSE for '", name, "'."))
}

.robma_base_plot_params <- c(
  "sub", "cex.sub", "col.axis", "col.lab", "col.main", "col.sub",
  "font", "font.axis", "font.lab", "font.main", "font.sub", "family",
  "mgp", "tcl", "tck", "xaxs", "yaxs", "xaxt", "yaxt", "axes", "asp",
  "ann", "fg", "xpd", "lend", "ljoin", "lmitre", "lwd.ticks"
)

# Normalize aliases within each layer before inheriting the global options.
# The same override therefore reaches both graphics backends.
.layer_style <- function(options, defaults = list(), allowed = c("col", "lty", "lwd", "col.fill", "alpha")) {
  if (is.null(options) || !length(options)) return(defaults)
  .plot_require(is.list(options) && !is.null(names(options)) && !anyDuplicated(names(options)) &&
                all(nzchar(names(options))), "Specify each graphical option once by name.")
  aliases <- list(col = c("color", "colour", "col"), lty = c("linetype", "lty"),
                  lwd = c("linewidth", "lwd"), col.fill = c("fill", "col.fill"),
                  pch = c("shape", "pch"), cex = c("size", "cex"))
  for (key in names(aliases)) {
    if (!key %in% allowed) next
    matches <- intersect(aliases[[key]], names(options))
    if (length(matches) > 1L) {
      .plot_error(paste0("Conflicting graphical options supplied: ", paste(matches, collapse = ", "), "."))
    }
    if (length(matches)) {
      value <- options[[matches[1L]]]
      options[matches] <- NULL
      options[[key]] <- value
    }
  }
  .plot_require(all(names(options) %in% allowed), paste("Unknown graphical options:",
                paste(setdiff(names(options), allowed), collapse = ", ")))
  if (!is.null(options$alpha)) .chart_number(options$alpha, "alpha", 0, 1)
  defaults[names(options)] <- options
  defaults
}

.draw_robma_base_axis <- function(side, ticks, labels = TRUE, limits, user_explicit = FALSE,
                                  las = 1, cex.axis = graphics::par("cex.axis"),
                                  axis_extra = list()) {
  use_las <- if (side %in% c(1L, 3L) && las %in% c(0, 1)) 1 else las
  axis_no_lwd_ticks <- axis_extra[setdiff(names(axis_extra), "lwd.ticks")]
  tick_lwd <- if ("lwd.ticks" %in% names(axis_extra)) axis_extra[["lwd.ticks"]] else 1
  if (isTRUE(user_explicit)) {
    lim_rng <- range(limits)
    tol <- 1e-9 * max(1, diff(lim_rng))
    std_ticks <- graphics::axTicks(side)
    std_ticks <- std_ticks[is.finite(std_ticks) & std_ticks >= lim_rng[1L] - tol & std_ticks <= lim_rng[2L] + tol]
    if (length(std_ticks) < 2L && !is.null(ticks)) {
      std_ticks <- ticks[is.finite(ticks) & ticks >= lim_rng[1L] - tol & ticks <= lim_rng[2L] + tol]
    }
    do.call(graphics::axis, c(list(side = side, at = lim_rng, labels = FALSE, lwd.ticks = 0),
                              axis_no_lwd_ticks), quote = TRUE)
    if (length(std_ticks)) {
      do.call(graphics::axis, c(list(side = side, at = std_ticks, lwd = 0, lwd.ticks = tick_lwd,
                                     las = use_las, cex.axis = cex.axis),
                                axis_no_lwd_ticks), quote = TRUE)
    }
  } else {
    args <- list(side = side, at = ticks, las = use_las, cex.axis = cex.axis)
    if (!is.null(labels)) args$labels <- labels
    do.call(graphics::axis, c(args, axis_extra), quote = TRUE)
  }
  invisible(NULL)
}

.plot_term <- function(parameter) {
  switch(parameter, mu = "intercept", effect = "intercept", heterogeneity = "tau", parameter)
}

# Model and estimand in `.plot_values()`.
.plot_root_values <- function(a, target, standardized) {
  d <- target$root$design
  key <- if (target$logged) target$root$id else target$key
  root <- target$term == "intercept"
  if (root && !target$intercept) standardized <- TRUE
  map <- .term_matrix(a, target$term, standardized = standardized, d = d)
  # a predictor centered up to rounding does not move the intercept
  if (root) map[abs(map) < 1e-10] <- 0
  if (root) colnames(map)[1L] <- key else map <- map[, -1L, drop = FALSE]
  projection <- bt_project(a$fit, map, event = key)
  block <- .component_scale_display(a, standardized)[[key]]
  projection$values <- if (is.null(block)) a$draws[, key, drop = FALSE] else block$values
  # the SD is no coefficient of its formula
  projection$labels <- if (root && !target$intercept) .scale_sd_label(a, key) else block$labels
  projection$gate <- key
  projection$weights <- map
  if (root) {
    fixed <- .point_state(a, key)
    projection$atom[, 1L] <- projection$atom[, 1L] | (!is.na(fixed) & fixed == 0)
    if (any(map[, -1L] != 0)) projection$bounds <- list(c(0, Inf))
    if (target$logged) {
      projection$defined <- !(fixed == 0 & !is.na(fixed))
      projection$values[!projection$defined, ] <- NA_real_
      projection$values <- log(projection$values)
      projection$labels <- paste0(target$root$label, ": log(intercept)")
      projection$bounds <- list(c(-Inf, Inf))
    }
  }
  projection
}

# Resolve the location and scale namespaces before selecting a gate. The
# component prefix is meaningful even when both designs contain the term.
.plot_selector <- function(a, parameter, mods = NULL, scale = NULL, component = "auto") {
  .plot_choice(component, c("auto", "location", "mods", "scale", "random", "bias"), "component")
  .plot_require(sum(c(!is.null(parameter), !is.null(mods), !is.null(scale))) <= 1L,
                "Select a parameter only once.")
  if (!is.null(scale)) {
    .plot_require(component %in% c("auto","scale"), "Inconsistent scale selection.")
    parameter <- scale
    component <- "scale"
  }
  if (!is.null(mods)) {
    .plot_require(component %in% c("auto","location","mods"), "Inconsistent moderator selection.")
    parameter <- mods
    component <- "mods"
  }
  if (is.null(parameter)) {
    parameter <- switch(component, scale = , random = "tau", bias = "bias",
                        if (a$design$terms[1L] == "intercept") "mu" else a$design$terms[1L])
    if (component == "auto") component <- "mods"
  }
  .plot_require(is.character(parameter) && length(parameter) == 1L && !is.na(parameter),
                "Specify one named plot parameter.")
  at_mean <- .is_mean_effect(parameter)
  if (component %in% c("auto", "scale", "random")) {
    if (parameter == "heterogeneity") parameter <- "tau"
    parameter <- .sole_common(a, parameter)
    own <- .intercept_sd(a, parameter, component)
    if (!is.null(own)) {
      return(if (own$variance) .resolved_selector(.plot_random_name(a, parameter), "random") else .resolved_selector(own$id, "scale"))
    }
    scale_root <- .scale_reference(a, parameter)
    if (!is.null(scale_root)) {
      key <- if (scale_root$intercept && !scale_root$logged) paste0(scale_root$root$label, ": exp(intercept)") else scale_root$key
      return(.resolved_selector(key, "scale"))
    }
  }
  if (parameter %in% c("log_tau_intercept","(log_tau) intercept","exp(intercept)")) {
    .plot_require(!is.null(a$scale) && component %in% c("auto","scale"), "Select a fitted scale intercept.")
    return(.resolved_selector(if (parameter == "exp(intercept)") parameter else "log_tau_intercept", "scale"))
  }
  exact_loc <- parameter %in% a$design$terms
  exact_scale <- !is.null(a$scale) && parameter %in% setdiff(a$scale$terms, "intercept")
  if (startsWith(parameter, "scale:")) {
    .plot_require(component %in% c("auto","scale"), "Inconsistent scale selection.")
    parameter <- substring(parameter, 7L)
    component <- "scale"
  } else if (startsWith(parameter, "log_tau_") &&
             !(component == "scale" && exact_scale) &&
             !(component %in% c("mods", "location") && exact_loc) &&
             !(component == "auto" && (exact_loc || exact_scale))) {
    .plot_require(component %in% c("auto","scale"), "Inconsistent scale selection.")
    parameter <- substring(parameter, 9L)
    component <- "scale"
  } else if (startsWith(parameter, "mu_") &&
             !(component == "scale" && exact_scale) &&
             !(component %in% c("mods", "location") && exact_loc) &&
             !(component == "auto" && (exact_loc || exact_scale))) {
    .plot_require(component %in% c("auto","location","mods"), "Inconsistent location selection.")
    parameter <- substring(parameter, 4L)
    component <- "mods"
  }
  parameter <- BayesTools::bt_term_label(parameter)
  if (component %in% c("mods", "location")) {
    term <- .plot_term(parameter)
    .plot_require(term %in% a$design$terms || term == "intercept" && !is.null(.induced_intercept(a)), "Unknown moderator term.")
    return(.resolved_selector(term, "mods", at_mean))
  }
  if (component == "scale") {
    if (!is.null(a$scale) && parameter %in% setdiff(a$scale$terms, "intercept")) {
      return(.resolved_selector(paste0("scale:", parameter), "scale"))
    }
    if (parameter == "intercept" && !is.null(a$scale)) return(.resolved_selector("exp(intercept)", "scale"))
    if (parameter %in% c("intercept","tau","heterogeneity")) return(.resolved_selector("tau", "scale"))
    if (parameter == "tau2" && !is.null(a$scale)) return(.resolved_selector("tau2", "random"))
    .plot_require(!is.null(a$scale) && parameter %in% a$scale$terms, "Unknown scale term.")
    return(.resolved_selector(paste0("scale:", parameter), "scale"))
  }
  if (parameter == "weightfunction") parameter <- "omega"
  if (parameter == "heterogeneity_allocation" && component == "auto") parameter <- "rho"
  if (component == "auto" && parameter == "rho") {
    has_rnd <- .has_random_rho(a)
    in_loc <- "rho" %in% a$design$terms
    if (has_rnd && in_loc) {
      .plot_error("Ambiguous term 'rho'. Select parameter_mods or component = 'random'.")
    }
    if (in_loc && !has_rnd && !"rho" %in% a$scale$terms) return(.resolved_selector("rho", "mods"))
  }
  if (component %in% c("auto","random")) parameter <- .plot_random_name(a, parameter)
  if (component == "bias" || parameter %in% c("PET","PEESE","omega","bias")) {
    .plot_require(component %in% c("auto", "bias") && !is.null(a$bias) &&
                  (parameter == "bias" || parameter %in% a$bias$kind ||
                   (parameter == "omega" && "selection" %in% a$bias$kind)),
                  "Choose a declared bias coefficient or the bias indicator.")
    return(.resolved_selector(parameter, "bias"))
  }
  if (component == "random") {
    .plot_require(.random_coordinate(parameter, a) || !is.null(.random_id(a, parameter)) ||
                  parameter %in% c("tau", "heterogeneity"),
                  "Unknown random-effect target.")
    if (parameter == "tau2" && (.tau_is_realized(a) || !is.null(a$component_scale))) parameter <- "tau2_total"
    return(.resolved_selector(if (parameter %in% c("tau", "heterogeneity") &&
                                  (.tau_is_realized(a) || !is.null(a$component_scale))) "tau_total" else .plot_term(parameter),
                              "random"))
  }
  if (component == "auto" && parameter %in% setdiff(a$scale$terms, "intercept")) {
    .plot_require(!parameter %in% a$design$terms,
                  "Ambiguous term. Select parameter_mods or parameter_scale.")
    return(.resolved_selector(paste0("scale:", parameter), "scale"))
  }
  parameter <- .plot_term(parameter)
  if (component == "auto" && parameter %in% a$design$terms &&
      (.random_coordinate(parameter, a) || !is.null(.random_id(a, parameter)) || parameter %in% c("tau", "tau2"))) {
    .plot_error(paste0("Ambiguous term '", parameter, "'. Select parameter_mods or component = 'random'."))
  }
  if (parameter == "tau" && (.tau_is_realized(a) || !is.null(a$component_scale))) {
    return(.resolved_selector("tau_total", "random"))
  }
  if (parameter == "tau2" && (.tau_is_realized(a) || !is.null(a$component_scale))) return(.resolved_selector("tau2_total", "random"))
  if (.random_coordinate(parameter, a) || !is.null(.random_id(a, parameter))) {
    return(.resolved_selector(parameter, "random"))
  }
  if (parameter %in% a$design$terms) return(.resolved_selector(parameter, "mods", at_mean))
  .resolved_selector(parameter, if (parameter == "tau") "scale" else "auto", at_mean)
}

# Model and estimand in `.plot_values()`.
.bias_values <- function(fit, parameter) {
  block <- .bias_blocks(fit)[[parameter]]
  .plot_require(!is.null(block), "This bias parameter is not present.")
  branch <- fit$draws[, "bias_indicator"]
  support <- lapply(colnames(block$values), function(key) .bias_support(fit$bias, key))
  atom <- vapply(support, function(s) !is.na(s[branch, "point"]), logical(length(branch)))
  bounds <- lapply(support, function(s) {
    intervals <- s[is.na(s[, "point"]), c("lower", "upper"), drop = FALSE]
    if (!nrow(intervals)) return(NULL)
    ordered <- intervals[order(intervals[, 1L]), , drop = FALSE]
    .plot_require(all(ordered[-1L, 1L] <= cummax(ordered[, 2L])[-nrow(ordered)]),
                  "A kernel cannot span gaps in a bias coefficient's continuous support.")
    range(ordered)
  })
  list(labels = block$labels, values = block$values, atom = matrix(atom, nrow(block$values)),
       bounds = bounds, included = matrix(block$event, nrow(block$values), ncol(block$values)))
}

# Names on the printed random-effect tables and formula-style aliases share
# one resolver. Publication gates, variance gates and derived coefficients
# remain separate coordinates even if their realized paths agree.
.plot_random_name <- function(a, label) {
  # 'study: rho[b]' is a level of a scale predictor
  cell <- .split_component_scale_prefix(a, label)
  if (!is.null(cell) && gsub("\\[[^]]*\\]", "", cell$rest) %in% setdiff(cell$root$design$terms, "intercept")) return(label)
  label <- .component_coordinate(a$mv, label)
  key <- .label_strip_mu(label)
  loc <- .component_scale_local_map(a)
  if (key %in% names(loc)) return(loc[[key]]$public_label)
  if (key %in% names(.allocation_axis(a)$selectors) || key %in% names(.component_fields(a))) return(key)
  block <- .block_label(a, key)
  if (!is.null(block)) {
    if (block$field %in% c("tau","tau2","tau_common","tau2_common")) {
      field <- if (startsWith(block$field, "tau2")) "tau2" else "tau"
      label <- paste0(field, "(", block$key, ")")
      return(if (.names_coefficient(a, label)) .common_sd(a, field) else label)
    }
    if (!is.null(a$mv$components[[block$index]])) return(paste0(block$key, ": ", block$field))
    if (!is.null(a$mv$structure)) return(block$field)
    if (block$field %in% c("tau(intercept)", "tau2(intercept)")) {
      return(sub("intercept", block$key, block$field, fixed = TRUE))
    }
    .plot_error("The named random block has no such coefficient.")
  }
  ref <- .parse_parameter_ref(key, blocks = names(a$mv$blocks))
  if (!is.null(ref$owner) && is.null(ref$arg) && ref$key %in% c("tau", "tau2") &&
      ref$owner %in% names(a$mv$blocks)) {
    return(paste0(ref$key, "(", ref$owner, ")"))
  }
  if (!is.null(ref$owner) && (startsWith(ref$field, "tau") || startsWith(ref$field, "rho"))) {
    if (ref$owner %in% names(a$mv$blocks) && endsWith(ref$key, "_common")) {
      return(paste0(if (ref$key == "tau2_common") "tau2(" else "tau(", ref$owner, ")"))
    }
    .plot_require(ref$owner %in% c("split","allocation",a$mv$component_plan$labels),
                  "Unknown random-effect owner.")
    return(ref$field)
  }
  key
}

# Model and estimand in `.plot_values()`.
.random_gate <- function(a, quantity) {
  loc <- .component_scale_local_map(a)
  if (quantity %in% names(loc)) return(loc[[quantity]]$root$id)
  if (!is.null(a$component_scale) && quantity %in% names(.allocation_axis(a)$selectors)) {
    return(.allocation_axis(a)$selectors[[quantity]]$sd)
  }
  block <- .block_label(a, quantity)
  if (!is.null(block)) return(.scale_event(a, block$key))
  ref <- .parse_parameter_ref(quantity)
  key <- if (ref$key %in% c("tau", "tau2") && !is.null(ref$arg)) ref$arg else quantity
  target <- .scale_reference(a, quantity)
  if (!is.null(target)) return(if (target$logged) target$root$id else target$key)
  if (!identical(key, quantity) && !is.null(a$component_scale) && key %in% names(a$mv$blocks)) {
    return(.scale_event(a, key))
  }
  if (!identical(key, quantity) && key %in% names(a$mv$switches)) return(unname(a$mv$switches[[key]]))
  if (!identical(key, quantity) && identical(key, names(a$mv$blocks)) && !.names_coefficient(a, quantity)) return("tau")
  if (quantity %in% c("tau_total","tau2_total","tau_common","tau2_common","tau2","log_tau_intercept","exp(intercept)")) {
    # One scale formula for a random effect, also a nested one, has the indicator of its SD
    return(if (length(a$component_scale$roots) == 1L) a$component_scale$roots[[1L]]$id else "tau")
  }
  quantity
}

# These indicators are derived from the declared branches. In particular,
# a zero-valued continuous draw is not an atom of a transformed SD.
# Model and estimand in `.random_display()`.
.point_state <- function(a, id) {
  active <- a$fit$events[, a$fit$model$groups[[id]]]
  fixed <- function(law, branch) {
    location <- function(z) if (identical(z$distribution, "point")) z$parameters$location else NA_real_
    if (!inherits(law, "bt_mixture")) return(location(law))
    choices <- .mixture_choice(a, id, branch == "on")
    .plot_require(length(choices) == length(active) && all(choices %in% seq_along(law$laws)),
                  "The sampled mixture choices are unavailable for this quantity.")
    vapply(law$laws, location, 0)[choices]
  }
  ifelse(active, fixed(a$fit$model$priors[[id]], "on"), fixed(a$fit$model$nulls[[id]], "off"))
}

# The SD of a block with separate SDs is their root mean square, a point only
# if each of them is one.
# Model and estimand in `.random_display()`.
.root_point <- function(a, root) {
  ids <- if (length(root$axis_ids)) root$axis_ids else root$id
  points <- matrix(unlist(lapply(ids, .point_state, a = a)), ncol = length(ids))
  sqrt(rowMeans(points^2))
}

# Shares of separate SDs are points where every SD is one.
# Model and estimand in `.random_display()`.
.fixed_shares <- function(a, plan) {
  if (length(plan$axis_ids)) !is.na(.root_point(a, plan)) else rep(FALSE, nrow(a$draws))
}

# The variances of a clustered model, which the draws leave out.
# Model and estimand in `.random_display()`.
.cluster_variances <- function(a, values) {
  sds <- intersect(c("tau(within)", "tau(between)"), if (is.null(a$mv)) colnames(values))
  if (!length(sds)) return(values)
  variances <- values[, sds, drop = FALSE]^2
  colnames(variances) <- sub("^tau", "tau2", sds)
  cbind(values, variances)
}

# The summary names the SD of an only block without the block.
.random_column <- function(a, parameter, columns) {
  if (parameter %in% columns || length(a$mv$blocks) != 1L) return(parameter)
  own <- match(parameter, paste0(c("tau(", "tau2("), names(a$mv$blocks), ")"))
  if (is.na(own)) parameter else .common_sd(a, c("tau", "tau2")[own])
}

# The blocks of a quantity of an allocation tree, and those that its share divides by.
# Model and estimand in `.selector_display()`.
.selector_blocks <- function(tree, definition) {
  paths <- tree$path[definition$keys]
  below <- function(prefix) {
    names(paths)[vapply(paths, function(path) {
      length(path) >= length(prefix) && all(vapply(seq_along(prefix), function(i) {
        identical(path[[i]]$id, prefix[[i]]$id) && identical(path[[i]]$index, prefix[[i]]$index)
      }, NA))
    }, NA)]
  }
  list(own = below(definition$path), all = if (definition$proportion && definition$local) below(definition$path[-length(definition$path)]) else names(paths))
}

# The draws of a quantity of an allocation tree that are included, fixed and defined.
# Model and estimand in `.selector_display()`.
.allocation_state <- function(a, parameter) {
  defined <- rep(TRUE, nrow(a$draws))
  tree <- .allocation_axis(a)
  definition <- tree$selectors[[parameter]]
  blocks <- .selector_blocks(tree, definition)
  target <- tryCatch(.allocation_cases(a, tree, parameter),
                     RoBMA_density_method_unavailable = function(e) NULL)
  if (!is.null(target)) {
    proj_all <- tryCatch(.scalar_projection(a, target, conditional = FALSE),
                         RoBMA_density_method_unavailable = function(e) NULL)
    proj_inc <- tryCatch(.scalar_projection(a, target, conditional = TRUE),
                         RoBMA_density_method_unavailable = function(e) NULL)
    include <- if (is.null(proj_inc)) rep(FALSE, nrow(a$draws)) else proj_inc$event
    atom <- rep(TRUE, nrow(a$draws))
    if (!is.null(proj_all)) {
      atom[proj_all$event] <- as.logical(proj_all$atom)
      defined <- proj_all$event
    } else {
      defined[] <- FALSE
    }
  } else {
    if (definition$proportion) {
      include <- .share_active(a, blocks$own, blocks$all)
      atom <- !include
    } else {
      include <- .block_active(a, blocks$own)
      sd <- .point_state(a, definition$sd)
      # A complete split has the fixed variance of its root if all paths have the same multiplier.
      complete <- rep(setequal(blocks$own, blocks$all) && length(unique(.path_multipliers(tree, blocks$all))) == 1L, nrow(a$draws))
      for (key in blocks$all) complete <- complete & .block_active(a, key)
      atom <- !include | !is.na(sd) & (sd == 0 | complete)
    }
  }
  list(included = include, atom = atom, defined = defined)
}

# The range of the continuous part of a quantity of an allocation tree.
# Model and estimand in `.selector_display()`.
.selector_bounds <- function(a, parameter, definition) {
  if (definition$proportion) return(c(0, 1))
  tree <- .allocation_axis(a)
  blocks <- .selector_blocks(tree, definition)
  multipliers <- .path_multipliers(tree, blocks$own)
  laws <- unlist(lapply(Filter(Negate(is.null), list(a$priors[[definition$sd]], a$nulls[[definition$sd]])), function(law) {
    if (inherits(law, "bt_mixture")) law$laws else list(law)
  }), recursive = FALSE)
  # An SD of zero is a spike.
  laws <- Filter(function(law) law$upper > 0, laws)
  if (!length(laws)) return(c(0, Inf))
  own <- Filter(function(axis) definition$root %in% c(axis$id, vapply(axis$prefix, `[[`, "", "id")), tree$axes)
  whole <- setequal(blocks$own, blocks$all) && !any(nzchar(unlist(lapply(own, `[[`, "gates"))))
  bounds <- c(if (whole) min(vapply(laws, `[[`, 0, "lower")) * sqrt(min(multipliers)) else 0,
              max(vapply(laws, `[[`, 0, "upper")) * sqrt(max(multipliers)))
  if (grepl("(^|: )tau2", parameter)) bounds^2 else bounds
}

# The draws of a quantity of an allocation tree.
# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Variance allocation in a plot
#'
#' Projects a named allocation onto posterior values, events and support.
#'
#' @section Model and estimand of a plotted allocation:
#' For independent Gaussian blocks with reported variances \eqn{v_j},
#' target set \eqn{B} and enclosing split \eqn{S}, the variance is
#' \eqn{V_B=\sum_{j\in B}v_j}, the SD \eqn{\sqrt{V_B}} and the share
#' \eqn{V_B/V_S} on \eqn{V_S>0}. Inclusion and definition are separate.
#'
#' @section Derivation:
#' 1. Resolve the owning and denominator blocks. Use `.random_quantities()`
#'    or sum `.block_variances()` on the intercept scales. Mark a share
#'    missing when `total` is zero.
#' 2. Use the unconditional and conditional scalar projections for
#'    definition, atoms and inclusion. The fallback uses `.block_active()`
#'    for SDs and `.share_active()` for splits. A gated share requires
#'    an active target and at least one active competitor in its split.
#'    A closed path contributes zero. A complete split with equal path
#'    multipliers \eqn{m} has fixed variance \eqn{mt^2} at fixed root
#'    \eqn{t} since all fractions sum to one.
#' 3. Fractions lie in \eqn{[0,1]}. Bound a whole SD using the lower and upper
#'    root limits times the corresponding extremes of \eqn{\sqrt m}.
#'    Partial sums may approach zero. Square the limits for variances.
#'    The roots are at the fitted origin, without a shift from the scale slopes.
#'
#' @section What must not change:
#' Keep global and nested splits distinct. A zero denominator must not
#' produce a zero-valued atom.
#'
#' @section Decisions:
#' * `2027-01-01-adjusted-heterogeneity-at-the-mean`
#'
#' @section Checks:
#' * `tests/testthat/test-round2-architecture.R`
#' * `tests/testthat/test-graphics.R`
#'
#' @param a Prepared analysis.
#' @param parameter Requested coordinate.
#' @param definition Allocation selector.
#' @param standardized Use fitted basis.
#' @return Draws with definition, inclusion, atom and support information.
#' @noRd
.selector_display <- function(a, parameter, definition, standardized) {
  value <- .random_quantities(a, standardized)
  value <- if (parameter %in% colnames(value)) value[, parameter] else {
    blocks <- .selector_blocks(.allocation_axis(a), definition)
    variances <- .block_variances(a, .intercept_scales(a))
    colnames(variances) <- names(a$mv$blocks)
    own <- rowSums(variances[, blocks$own, drop = FALSE])
    total <- rowSums(variances[, blocks$all, drop = FALSE])
    if (definition$proportion) ifelse(total == 0, NA_real_, own / total) else if (grepl("(^|: )tau2", parameter)) own else sqrt(own)
  }
  state <- .allocation_state(a, parameter)
  list(values = matrix(value, ncol = 1L, dimnames = list(NULL, parameter)), labels = parameter,
       atom = matrix(state$atom, ncol = 1L), included = matrix(state$included, ncol = 1L),
       defined = state$defined & !is.na(value), bounds = list(.selector_bounds(a, parameter, definition)))
}

# Model and estimand in `.random_display()`.
.component_display <- function(a, parameter, standardized) {
  roots <- a$component_scale$roots
  keys <- names(a$mv$blocks)
  n <- nrow(a$draws)
  loc <- .component_scale_local_map(a)
  if (parameter %in% names(loc)) {
    entry <- loc[[parameter]]
    root <- entry$root
    sub_idx <- match(root$blocks, keys)
    sub_var <- .block_variances(a, .prediction_scales(a))[, sub_idx, drop = FALSE]
    if (identical(entry$kind, "share")) {
      tot_v <- rowSums(sub_var)
      val <- sub_var[, entry$index] / tot_v
      val[tot_v == 0] <- NA_real_
      inc <- .root_positive_event(a, root$id)
      return(list(values = matrix(val, ncol = 1L, dimnames = list(NULL, entry$public_label)),
                  labels = entry$public_label, atom = matrix(!inc, ncol = 1L),
                  included = matrix(inc, ncol = 1L), defined = !is.na(val), bounds = list(c(0, 1))))
    }
    tot_v <- rowSums(sub_var)
    val <- if (identical(entry$kind, "tau2_total")) tot_v else sqrt(tot_v)
    inc <- a$events[, root$id]
    pt <- .point_state(a, root$id)
    at <- !inc | !is.na(pt)
    return(list(values = matrix(val, ncol = 1L, dimnames = list(NULL, entry$public_label)),
                labels = entry$public_label, atom = matrix(at, ncol = 1L),
                included = matrix(inc, ncol = 1L), defined = !is.na(val), bounds = list(c(0, Inf))))
  }
  selector <- .allocation_axis(a)$selectors[[parameter]]
  if (!is.null(selector)) {
    return(.selector_display(a, parameter, selector, standardized))
  }
  zero <- fixed <- active <- matrix(FALSE, n, length(roots))
  for (j in seq_along(roots)) {
    root <- roots[[j]]
    atom <- .root_point(a, root)
    zero[, j] <- !is.na(atom) & atom == 0
    fixed[, j] <- !is.na(atom)
    active[, j] <- a$events[, root$id]
  }
  values <- .random_quantities(a, standardized)
  column <- .random_column(a, parameter, colnames(values))
  .plot_require(column %in% colnames(values), "This scale component is not in the fitted model.")
  value <- values[, column, drop = FALSE]
  defined <- !is.na(value[, 1L])
  bounds <- c(0, Inf)
  if (parameter %in% c("tau_total", "tau2_total")) {
    included <- rowSums(active) > 0L
    atom <- rowSums(!fixed) == 0L
  } else {
    ref <- .parse_parameter_ref(parameter)
    i <- match(if (is.null(ref$arg)) parameter else ref$arg, keys)
    .plot_require(!is.na(i), "Use a scale component or its named variance share.")
    owner <- a$component_scale$block_root[i]
    split <- length(roots[[owner]]$blocks) > 1L
    included <- active[, owner]
    if (ref$family == "proportion") {
      bounds <- c(0, 1)
      pos <- !zero
      atom <- zero[, owner] | (!split & (rowSums(pos) <= 1L | rowSums(!fixed) == 0L))
      included <- active[, owner] & pos[, owner] & (split | rowSums(pos[, -owner, drop = FALSE]) > 0L)
    } else atom <- zero[, owner] | (!split & fixed[, owner])
  }
  list(values = value, labels = parameter, atom = matrix(atom, ncol = 1L),
       included = matrix(included, ncol = 1L), defined = defined, bounds = list(bounds))
}

# A qualified SD and its variance are gated by the enclosing block.
# Shares and correlations require a positive block scale. A multiplier is
# defined on every row and has the event of its block. The displayed
# coordinates are the same ones used in the random-effects tables, including
# the predictor-basis change.
# Model and estimand in `.random_display()`.
.block_display <- function(a, block, standardized) {
  label <- paste0(block$key, ": ", block$field)
  coordinates <- .random_quantities(a, standardized)
  .plot_require(label %in% colnames(coordinates), "The requested random coefficient is absent.")
  value <- coordinates[, label, drop = FALSE]
  plan <- a$mv$components[[block$index]]
  gate <- .scale_event(a, block$key)
  active <- if (is.null(a$component_scale)) .block_active(a, block$key) else a$events[, gate]
  defined <- !is.na(value[, 1L])
  root <- if (is.null(a$component_scale)) "tau" else gate
  is_cor <- identical(block$field, "rho") || startsWith(block$field, "rho(") || startsWith(block$field, "rho_total(")
  root_pos <- if (length(plan$axis_ids)) {
    if (is_cor) .axis_correlation_event(a, plan, block$field) else active
  } else if (is.null(a$component_scale) && (length(a$mv$gate_paths) || length(a$mv$switches))) {
    .root_positive_event(a, root) & active
  } else {
    .root_positive_event(a, root)
  }
  fixed <- .point_state(a, root)
  positive <- is.na(fixed) | fixed > 0
  if (length(a$mv$switches)) positive <- positive & active
  bounds <- c(0, Inf)
  if (is_cor) {
    active <- root_pos
    defined <- defined & root_pos
    bounds <- if (startsWith(block$field, "rho_total(")) c(0, 1) else c(-1, 1)
    atom <- rep(FALSE, nrow(value))
    if (!is.null(plan$cor_id)) {
      law <- plan$laws[[plan$cor_id]]
      mixed <- !standardized && plan$type == "us" && !is.null(plan$design) &&
        any(rowSums(.random_basis(plan$design) != 0) > 1L)
      if (!mixed) {
        if (!startsWith(block$field, "rho_total(")) bounds <- c(law$lower, law$upper)
        atom[] <- law$distribution == "point"
      }
    }
  } else if (startsWith(block$field, "tau2_prop(") || grepl("_mult", block$field, fixed = TRUE)) {
    if (startsWith(block$field, "tau2_prop(")) {
      active <- root_pos
      defined <- defined & root_pos
    }
    upper <- if (startsWith(block$field, "tau2_prop(")) 1 else if (startsWith(block$field, "tau2_mult(")) {
      .allocation_multiplier(plan)
    } else sqrt(.allocation_multiplier(plan))
    bounds <- c(0, upper)
    atom <- .fixed_shares(a, plan)
  } else {
    # With a local Dirichlet split the SD varies within every positive
    # state, even for a deterministic overall heterogeneity parameter.
    atom <- !positive
    if (!.mean_variance_anchor(a, block$index)) {
      parent <- .random_display(a, paste0("tau(", block$key, ")"), standardized)
      atom <- as.logical(parent$atom)
    }
  }
  list(values = value, labels = label, atom = matrix(atom, ncol = 1L),
       included = matrix(active, ncol = 1L), defined = defined, bounds = list(bounds))
}

# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Posterior masses for random coordinates
#'
#' Identifies discrete and continuous parts of random-effect plots.
#'
#' @section Model and estimand of random coordinate distributions:
#' For posterior coordinate \eqn{X} on defined rows \eqn{D} and requested
#' event \eqn{A}, the plotted law is \eqn{\Pr(X\in\cdot\mid D,A,y)}.
#' A branch fixing \eqn{X=x} contributes point mass equal to its conditional
#' frequency. A continuous branch can yield the same numerical value.
#'
#' @section Derivation:
#' 1. Use `.random_quantities()` on the requested basis. Add cluster
#'    variances by squaring SDs. Match each block to its own root and
#'    the branch selected in each posterior row, including mixture choices.
#' 2. A root built from separate SDs has point value
#'    \eqn{\sqrt{\sum_j t_j^2/J}} if all are fixed. The scale slopes do not enter,
#'    because the SDs are at the fitted origin.
#'    A structural zero survives multiplication by any finite scale.
#' 3. A sum of independent components adds variances. Fixed shares can
#'    preserve an atom, while a varying split can move a fixed root's
#'    contribution. Use `.selector_display()` for allocation targets.
#'    Require positive variance for ratios and correlations where needed.
#'    A coefficient multiplier remains defined when its block is off,
#'    but conditional plotting uses block inclusion.
#' 4. Use \eqn{[0,1]} for shares and \eqn{[-1,1]} or the declared support for
#'    correlations. A variance multiplier bounded by \eqn{m} gives an SD
#'    multiplier bounded by \eqn{\sqrt m}.
#'
#' @section What must not change:
#' Determine `atom` from laws and selected paths. Keep `included`
#' and `defined` separate, even at a point null.
#'
#' @section Decisions:
#' * `2027-01-01-adjusted-heterogeneity-at-the-mean`
#'
#' @section Checks:
#' * `tests/testthat/test-round2-architecture.R`
#' * `tests/testthat/test-draws.R`
#' * `tests/testthat/test-component-scale.R`
#'
#' @param a Prepared analysis.
#' @param parameter Random coordinate.
#' @param standardized Use fitted basis.
#' @return Coordinate values and masks with continuous bounds.
#' @noRd
.random_display <- function(a, parameter, standardized) {
  if (!is.null(a$budget) && parameter %in% c("total_heterogeneity", "R2")) {
    cases <- .division_target(a, parameter)$cases
    open <- cases[[1L]]$rows
    defined <- Reduce(`|`, lapply(cases, `[[`, "rows"))
    law <- cases[[1L]]$law
    return(list(values = matrix(ifelse(defined, cases[[1L]]$values, NA_real_), dimnames = list(NULL, parameter)), labels = parameter, atom = matrix(!open),
                included = matrix(open), defined = defined, bounds = list(c(law$lower, law$upper))))
  }
  block <- .block_label(a, parameter)
  if (!is.null(block)) return(.block_display(a, block, standardized))
  if (!is.null(a$component_scale) && !is.null(a$mv$structure)) {
    plan <- a$mv$structure
    coordinates <- .random_quantities(a, standardized)
    parameter <- .random_column(a, parameter, colnames(coordinates))
    .plot_require(parameter %in% colnames(coordinates), "Select a fitted random coordinate by its summary label.")
    values <- coordinates[, parameter, drop = FALSE]
    root <- a$component_scale$roots[[1L]]
    fixed <- .root_point(a, root)
    positive <- is.na(fixed) | fixed > 0
    active <- a$events[, root$id]
    is_cor <- identical(parameter, "rho") || startsWith(parameter, "rho(") || startsWith(parameter, "rho_total(")
    root_pos <- if (length(plan$axis_ids)) {
      if (is_cor) .axis_correlation_event(a, plan, parameter) else active
    } else .root_positive_event(a, root$id)
    atom <- !positive
    bounds <- c(0, Inf)
    if (startsWith(parameter,"tau2_prop(")) {
      active <- root_pos
      atom <- .fixed_shares(a, plan)
      bounds <- c(0, 1)
    } else if (grepl("_mult", parameter, fixed = TRUE)) {
      atom <- .fixed_shares(a, plan)
      limit <- .allocation_multiplier(plan)
      bounds <- c(0, if (startsWith(parameter,"tau2")) limit else sqrt(limit))
    } else if (is_cor) {
      active <- root_pos
      atom <- rep(FALSE, length(active))
      bounds <- if (startsWith(parameter,"rho_total(")) c(0,1) else c(-1,1)
      if (!is.null(plan$cor_id)) {
        law <- plan$laws[[plan$cor_id]]
        mixed <- !standardized && plan$type == "us" && !is.null(plan$design) &&
          any(rowSums(.random_basis(plan$design) != 0) > 1L)
        if (!mixed) {
          if (!startsWith(parameter, "rho_total(")) bounds <- c(law$lower, law$upper)
          atom[] <- law$distribution == "point"
        }
      }
    } else if (!.mean_variance_anchor(a) || endsWith(parameter, "_common")) {
      atom <- !is.na(fixed)
    }
    return(list(values = values, labels = parameter, defined = !is.na(values[,1L]),
                included = matrix(active), atom = matrix(atom), bounds = list(bounds)))
  }
  if (!is.null(a$component_scale)) return(.component_display(a, parameter, standardized))
  coordinates <- .cluster_variances(a, .random_quantities(a, standardized))
  if (parameter == "tau2" && !parameter %in% colnames(coordinates)) parameter <- "tau2_total"
  parameter <- .random_column(a, parameter, colnames(coordinates))
  selector <- .allocation_axis(a)$selectors[[parameter]]
  if (!is.null(selector) && !parameter %in% colnames(coordinates)) return(.selector_display(a, parameter, selector, standardized))
  .plot_require(parameter %in% colnames(coordinates), "Select a fitted random coordinate by its summary label.")
  value <- coordinates[, parameter, drop = FALSE]
  defined <- !is.na(value[, 1L])
  root <- .point_state(a, "tau")
  fixed <- !is.na(root)
  zero <- fixed & root == 0
  atom <- fixed
  include <- .heterogeneity_event(a)
  ref <- .parse_parameter_ref(parameter, blocks = .random_owners(a))
  key <- if (is.null(ref$arg)) parameter else ref$arg
  proportion <- ref$family == "proportion"
  multiplier <- ref$family == "multiplier"
  total_correlation <- ref$family == "correlation_total"
  correlation <- total_correlation || ref$family == "correlation"
  limit <- if (proportion || total_correlation) c(0, 1) else if (correlation) c(-1, 1) else
    if (is.null(selector)) c(0, Inf) else .selector_bounds(a, parameter, selector)
  plan <- a$mv$structure
  if (!is.null(a$mv$component_plan) && !is.null(a$mv$component_plan$paths)) {
    paths <- a$mv$component_plan$paths
    active <- vapply(names(paths), function(key) .block_active(a, key), logical(nrow(a$draws)))
    dim(active) <- c(nrow(a$draws), length(paths))
    counts <- rowSums(active)
    if (is.null(ref$owner) && key %in% names(paths)) {
      if (proportion) {
        include <- .share_active(a, key, names(paths))
        atom <- !include
      } else {
        include <- active[, match(key, names(paths))]
        atom <- !include | zero
      }
    } else if (parameter %in% c("tau_total","tau2_total")) {
      # A complete split preserves its root variance only when each
      # root-to-leaf path has the same deterministic multiplier.
      multipliers <- vapply(paths, function(path) prod(vapply(path, function(step) step$multiplier, 0)), 0)
      atom <- counts == 0L | zero | (fixed & counts == ncol(active) & length(unique(multipliers)) == 1L)
    } else if (!is.null(.allocation_axis(a)$selectors[[parameter]])) {
      state <- .allocation_state(a, parameter)
      include <- state$included
      atom <- state$atom
      defined <- defined & state$defined
    } else .unsupported("A derived covariance coefficient on this allocation tree")
  } else if (is.null(plan) && (key %in% names(a$mv$blocks) || key %in% c("within", "between"))) {
    ids <- if (!is.null(a$cluster) && is.null(a$mv)) c("within", "between") else names(a$mv$blocks)
    if (length(ids) == 2L) {
      allocation <- .point_state(a, "rho")
      if (key == ids[1L]) allocation <- 1 - allocation
      fixed_share <- !is.na(allocation)
      if (length(a$mv$switches)) {
        on <- a$events[, a$mv$switches, drop = FALSE]
        include <- on[, match(key, ids)]
        atom <- !include | zero | (fixed_share & (fixed | allocation == 0))
        if (proportion) {
          atom <- rowSums(on) == 1L | zero | fixed_share
          include <- .share_active(a, key, ids)
        }
      } else {
        if (proportion && !is.null(a$mv)) include <- .share_active(a, key, ids)
        atom <- if (proportion) (zero | fixed_share) else (zero | (fixed_share & (fixed | allocation == 0)))
      }
    }
  } else if (parameter %in% c("tau_total", "tau2_total") && length(a$mv$switches)) {
    on <- rowSums(a$events[, a$mv$switches, drop = FALSE])
    share <- .point_state(a, "rho")
    atom <- on == 0L | zero | (fixed & (on == 2L | !is.na(share)))
  } else if (!is.null(plan) && (grepl("\\(", parameter) || correlation)) {
    varying_share <- .mean_variance_anchor(a)
    if (proportion || multiplier) {
      if (proportion && !length(plan$axis_ids)) include <- .tau_positive_event(a)
      atom <- if (proportion) (rep(!varying_share, nrow(value)) | zero) else rep(!varying_share, nrow(value))
      if (multiplier) limit[2L] <- if (startsWith(parameter,"tau2")) .allocation_multiplier(plan) else
        sqrt(.allocation_multiplier(plan))
    } else if (correlation) {
      if (!length(plan$axis_ids)) include <- .tau_positive_event(a)
      atom <- zero
    } else if (varying_share) {
      atom <- zero
      if (!standardized && !is.null(plan$design)) {
        j <- .sd_column(plan, match(key, .sd_labels(plan)))
        if (!is.na(j) && .constant_rotation(plan, .random_basis(plan$design)[j, ])) {
          atom <- fixed
        }
      }
    } else if (!standardized && !is.null(plan$design) && !is.null(plan$cor_id)) {
      basis <- .random_basis(plan$design)
      j <- .sd_column(plan, match(key, .sd_labels(plan)))
      if (is.na(j) && key == "intercept" && nrow(basis) > length(plan$labels)) j <- nrow(basis)
      if (!is.na(j) && sum(basis[j, ] != 0) > 1L) atom <- zero | (fixed & !is.na(.point_state(a, plan$cor_id)))
    }
  }
  list(values = value, labels = parameter, atom = matrix(atom, ncol = 1L),
       included = matrix(include, ncol = 1L), defined = defined, bounds = list(limit))
}

# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Posterior projections for parameter plots
#'
#' Prepares distributions for posterior plots and diagnostic traces.
#'
#' @section Model and estimand of displayed coefficients:
#' Given aligned draws \eqn{(M_d,\theta_d)}, the target is the posterior
#' of a reported coefficient, scale, random quantity or bias parameter.
#' A linear contrast is \eqn{L\theta_d}. The names of an SD are \eqn{t_d} at the
#' fitted origin. On an original scale regression
#' basis `exp(intercept)` is \eqn{t_d\exp(c_d)} for induced shift \eqn{c_d}.
#'
#' @section Derivation:
#' 1. Use the location display or pass the fitted model result, coefficient
#'    map and gate to `BayesTools::bt_project()`. Intersect the returned
#'    inclusion event with additional target restrictions.
#' 2. For scale intercepts replace linear values by the reported SD from
#'    `.scale_display()` or the component display. Square it for variance.
#'    For a log intercept use \eqn{\log t_d+c_d} only on positive rows.
#'    A continuous shift spreads a positive fixed root over a continuum.
#'    A fixed zero stays zero, but the shared-root linear projection can
#'    lose its atom flag when the shift is continuous.
#' 3. For bias coordinates take `.bias_blocks()` and the branch support
#'    from `.bias_support()`. Point branches contribute atoms. The bounds
#'    of the continuous part span its connected intervals. Conditional
#'    inclusion selects the corresponding mechanism.
#' 4. Derived random coordinates use `.random_display()`. Return the
#'    masks with the samples for later density or trace preparation.
#'
#' @section What must not change:
#' A bias mechanism event differs from a nonzero coefficient. Preserve
#' joint posterior order and avoid smoothing point masses.
#'
#' @section Decisions:
#' * `2027-01-01-adjusted-heterogeneity-at-the-mean`
#'
#' @section Checks:
#' * `tests/testthat/test-plots.R`
#' * `tests/testthat/test-draws.R`
#' * `tests/testthat/test-plotting-core-migration.R`
#'
#' @param object Fitted analysis.
#' @param fit Prepared analysis.
#' @param parameter Coordinate.
#' @param standardized Use fitted basis.
#' @param component Parameter family.
#' @return Draws and projection metadata.
#' @noRd
.plot_values <- function(object, fit, parameter, standardized = FALSE, component = NULL) {
  comp <- if (is.null(component)) attr(parameter, "component", exact = TRUE) else component
  parameter <- as.character(parameter)
  if (identical(comp, "mods")) {
    return(.display(object, parameter, standardized = standardized))
  }
  own <- .intercept_sd(fit, parameter)
  if (!is.null(own)) {
    result <- .plot_values(object, fit, own$id, standardized)
    if (own$variance) {
      result$values <- result$values^2
      result$bounds <- list(c(0, Inf))
      result$labels <- parameter
      result$weights <- NULL
    }
    return(result)
  }
  target <- .scale_reference(fit, parameter)
  if (!is.null(target)) return(.plot_root_values(fit, target, standardized))
  if (parameter == "tau" && .tau_is_realized(fit)) parameter <- "tau_total"
  if ((!is.null(.block_label(fit, parameter)) || .random_coordinate(parameter, fit)) && is.null(.random_id(fit, parameter))) {
    return(.random_display(fit, parameter, standardized))
  }
  if (!is.null(.random_id(fit, parameter))) {
    target <- .target(object, parameter, standardized, component = "random")
    result <- bt_project(fit$fit, target$weights, event = target$gate)
    result$labels <- rownames(target$weights)
    result$weights <- target$weights
    result$gate <- target$gate
    result$defined <- target$defined
    if (!is.null(target$given)) result$included <- result$included & target$given
    return(result)
  }
  if (parameter %in% c("PET","PEESE","omega")) return(.bias_values(fit, parameter))
  if (parameter == "bias") .plot_error("Select a bias coefficient or use a bias indicator trace.")
  intercept <- parameter == "exp(intercept)"
  result <- .display(object, if (intercept) "tau" else parameter, standardized = standardized)
  if (intercept) result$labels <- parameter
  if (intercept && .scale_shifted(fit, standardized)) {
    # On the original basis the SD is exp(log(tau) + a weighted slope
    # shift). A continuous active shift can turn a point intercept into a
    # continuous quantity, even when its realized value equals the atom.
    result$values <- .scale_display(fit, FALSE)$tau$values
    coefficients <- .original_basis(fit$scale)[1L, , drop = FALSE]
    colnames(coefficients)[1L] <- "tau"
    result$atom <- bt_project(fit$fit, coefficients)$atom
    result$bounds <- list(c(0, Inf))
  }
  result
}

# Model and estimand in `.plot_prior_overlay()`.
.omega_prior <- function(a, conditional) {
  parts <- .prior_weight_components(a$bias, !a$averaged, conditional)
  labels <- .bias_blocks(a)$omega$labels
  .plot_require(length(parts) == length(labels), "Prior and posterior weight intervals differ.")
  layers <- lapply(seq_along(parts), function(j) {
    .prior_density_parts(parts[[j]], labels[j], 1000L, "identity", NULL)
  })
  curves <- do.call(rbind, lapply(layers, "[[", "curves"))
  spikes <- do.call(rbind, lapply(layers, "[[", "spikes"))
  bounds <- do.call(rbind, Filter(Negate(is.null), lapply(layers, "[[", "bounds")))
  ratio <- if (is.null(curves)) 1 else max(curves$y) / max(spikes$mass)
  spikes$y <- spikes$mass * ratio
  out <- list(labels = labels, curves = curves, spikes = spikes, ratio = ratio, conditional = conditional)
  if (!is.null(bounds)) out$bounds <- bounds
  out
}

# 'level' selects levels of a factor. Only their priors are projected.
# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Matching prior overlays
#'
#' Obtains prior series on the same coordinates as the posterior plots.
#'
#' @section Model and estimand of prior plot distributions:
#' For the prior on model and parameter \eqn{(M,\theta)}, plot the law
#' of \eqn{h(M,\theta)} on the requested event \eqn{A}. For a reporting bin
#' this is a mixture over mutually exclusive bias branches.
#'
#' @section Derivation:
#' 1. With prior branch masses \eqn{p_b}, the bin law has CDF
#'    \eqn{\sum_{b\in A}p_b F_b(x)/\sum_{b\in A}p_b} where \eqn{F_b} is
#'    its branch CDF, including unit weights on inactive branches.
#'    `.prior_weight_components()` supplies the pieces and
#'    `.prior_density_parts()` evaluates each bin on the identity scale.
#' 2. For other coordinates pass the conditional event choice, reporting
#'    basis, component and requested level indices to `.prior_panel()`.
#'
#' @section What must not change:
#' Match p-value bins and factor levels exactly. Use prior branch
#' probabilities even when posterior occupancy differs.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' * `tests/testthat/test-plots.R`
#' * `tests/testthat/test-plotting-core-migration.R`
#'
#' @param object Fitted analysis.
#' @param parameter Target.
#' @param conditional Restrict to inclusion.
#' @param standardized Use fitted basis.
#' @param component Parameter family.
#' @param cover_range Plot range.
#' @param level Requested levels.
#' @return Prior layers for the selected coordinate.
#' @noRd
.plot_prior_overlay <- function(object, parameter, conditional, standardized, component = NULL,
                                cover_range = NULL, level = NULL) {
  a <- .analysis(object)
  comp <- if (is.null(component)) attr(parameter, "component", exact = TRUE) else component
  parameter <- as.character(parameter)
  if (parameter == "omega" && !identical(comp, "mods")) return(.factor_series(.omega_prior(a, conditional), a, parameter, level, FALSE))
  own <- if (!is.null(level)) .factor_levels(a, parameter, level)
  overlay <- function(parameter, component) {
    panel <- .prior_panel(object, parameter, list(conditional = conditional, standardized_coefficients = standardized,
                                                  component = component, rows = own$index),
                          cover_range = cover_range)
    if (is.null(level)) return(panel)
    panel$levels <- own$levels[own$index]
    panel$individual <- FALSE
    panel
  }
  if (identical(comp, "mods")) return(overlay(parameter, "mods"))
  if (!is.null(.scale_reference(a, parameter)) || parameter %in% c("log_tau_intercept", "exp(intercept)")) return(overlay(parameter, "scale"))
  if (parameter == "tau" && .tau_is_realized(.analysis(object, allow_prior = TRUE))) parameter <- "tau_total"
  scale <- startsWith(parameter, "scale:")
  if (scale) parameter <- substring(parameter, 7L)
  resolved_comp <- if (scale) "scale" else if (identical(comp, "bias") || parameter %in% c("PET","PEESE","omega")) "bias" else
    if (identical(comp, "random") || (parameter == "rho" && .has_random_rho(a)) || .random_coordinate(parameter, a)) "random" else
      if (parameter == "tau") "auto" else "mods"
  overlay(parameter, resolved_comp)
}

