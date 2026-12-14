# A plot record is a numerical result. Only the preparation functions may
# inspect an analysis. Both graphics backends consume the same coordinates.
.plot_error <- function(message, class = "RoBMA_plot_data_error") {
  stop(errorCondition(message, class = unique(c(class, "RoBMA_plot_error")), call = NULL))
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

# Normalize aliases within each layer before inheriting the global options.
# The same override therefore reaches both graphics backends.
.layer_style <- function(options, defaults = list(), allowed = c("col", "lty", "lwd", "col.fill", "alpha")) {
  if (is.null(options) || !length(options)) return(defaults)
  .plot_require(is.list(options) && !is.null(names(options)) && !anyDuplicated(names(options)) &&
                all(nzchar(names(options))), "Specify each graphical option once by name.")
  aliases <- list(col = c("color", "colour", "col"), lty = c("linetype", "lty"),
                  lwd = c("linewidth", "lwd"), col.fill = c("fill", "col.fill"))
  for (key in names(aliases)) {
    matches <- intersect(aliases[[key]], names(options))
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

.plot_term <- function(parameter) {
  switch(parameter, mu = "intercept", effect = "intercept", heterogeneity = "tau", parameter)
}

.plot_root_values <- function(a, target, standardized) {
  d <- target$root$design
  key <- if (target$logged) target$root$id else target$key
  root <- target$term == "intercept"
  map <- .term_matrix(a, target$term, standardized = standardized, d = d)
  if (root) colnames(map)[1L] <- key else map <- map[, -1L, drop = FALSE]
  projection <- bt_project(a$fit, map, event = key)
  block <- .component_scale_display(a, standardized)[[key]]
  projection$values <- block$values
  projection$labels <- block$labels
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
    parameter <- switch(component, scale = , random = "tau", bias = "bias", a$design$terms[1L])
    if (component == "auto") component <- "mods"
  }
  .plot_require(is.character(parameter) && length(parameter) == 1L && !is.na(parameter),
                "Specify one named plot parameter.")
  scale_root <- .scale_reference(a, parameter)
  if (!is.null(scale_root)) {
    .plot_require(component %in% c("auto", "scale", "random"), "Inconsistent component scale selection.")
    return(scale_root$key)
  }
  if (parameter %in% c("log_tau_intercept","(log_tau) intercept","exp(intercept)")) {
    .plot_require(!is.null(a$scale) && component %in% c("auto","scale"), "Select a fitted scale intercept.")
    return(if (parameter == "exp(intercept)") "tau" else "log_tau_intercept")
  }
  if (startsWith(parameter, "log_tau_") || startsWith(parameter, "scale:")) {
    .plot_require(component %in% c("auto","scale"), "Inconsistent scale selection.")
    parameter <- sub("^(log_tau_|scale:)", "", parameter)
    component <- "scale"
  } else if (startsWith(parameter, "mu_")) {
    .plot_require(component %in% c("auto","location","mods"), "Inconsistent location selection.")
    parameter <- substring(parameter, 4L)
    component <- "mods"
  }
  parameter <- gsub("__xXx__", ":", parameter, fixed = TRUE)
  if (parameter == "weightfunction") parameter <- "omega"
  if (parameter == "heterogeneity_allocation" && component == "auto") parameter <- "rho"
  if (component %in% c("auto","random")) parameter <- .plot_random_name(a, parameter)
  if (component == "bias" || parameter %in% c("PET","PEESE","omega","bias")) {
    .plot_require(component %in% c("auto", "bias") && !is.null(a$bias) &&
                  (parameter == "bias" || parameter %in% a$bias$kind ||
                   (parameter == "omega" && "selection" %in% a$bias$kind)),
                  "Choose a declared bias coefficient or the bias indicator.")
    return(parameter)
  }
  if (component == "random") {
    .plot_require(.random_coordinate(parameter) || !is.null(.random_id(a, parameter)) ||
                  parameter %in% c("tau", "heterogeneity"),
                  "Unknown random-effect target.")
  }
  if (component %in% c("mods", "location")) {
    .plot_require(.plot_term(parameter) %in% a$design$terms, "Unknown moderator term.")
  }
  if (component == "scale") {
    if (parameter %in% c("intercept","tau","heterogeneity")) return("tau")
    .plot_require(parameter %in% a$scale$terms, "Unknown scale term.")
    return(paste0("scale:", parameter))
  }
  if (component == "auto" && parameter %in% setdiff(a$scale$terms, "intercept")) {
    .plot_require(!parameter %in% a$design$terms,
                  "Ambiguous term. Select parameter_mods or parameter_scale.")
    return(paste0("scale:", parameter))
  }
  parameter <- .plot_term(parameter)
  if (parameter == "tau" && (length(a$mv$switches) || !is.null(a$component_scale))) "tau_total" else parameter
}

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
  key <- sub("^\\(mu\\) ", "", label)
  if (key %in% names(.allocation_axis(a)$selectors) || key %in% names(.component_fields(a))) return(key)
  block <- .block_label(a, key)
  if (!is.null(block)) {
    if (block$field %in% c("tau","tau2","tau_common","tau2_common") && is.null(a$mv$structure)) {
      return(paste0(if (startsWith(block$field, "tau2")) "tau2(" else "tau(", block$key, ")"))
    }
    if (!is.null(a$mv$components[[block$index]])) return(paste0(block$key, ": ", block$field))
    if (!is.null(a$mv$structure)) return(block$field)
    if (block$field %in% c("tau(intercept)", "tau2(intercept)")) {
      return(sub("intercept", block$key, block$field, fixed = TRUE))
    }
    .plot_error("The named random block has no such coefficient.")
  }
  if (grepl(": (tau|tau2)$", key)) {
    owner <- sub(": (tau|tau2)$", "", key)
    if (owner %in% names(a$mv$blocks)) return(paste0(sub("^.*: ", "", key), "(", owner, ")"))
  }
  if (grepl("^.+: (tau|rho)", key)) {
    owner <- sub(": .*", "", key)
    if (owner %in% names(a$mv$blocks) && endsWith(key, "_common")) {
      return(paste0(if (endsWith(key, "tau2_common")) "tau2(" else "tau(", owner, ")"))
    }
    .plot_require(owner %in% c("split","allocation",a$mv$component_plan$labels),
                  "Unknown random-effect owner.")
    key <- sub("^[^:]+: ", "", key)
  }
  key
}

.random_coordinate <- function(parameter) {
  grepl("^(.*: )?(tau2?(_prop|_mult)?|rho(_total)?)\\(", parameter) ||
    grepl(": (tau2?_(total|common)|rho)$", parameter) ||
    parameter %in% c("tau_total", "tau_common", "tau2_total", "tau2_common", "tau2")
}

.random_gate <- function(a, quantity) {
  block <- .block_label(a, quantity)
  if (!is.null(block)) return(.scale_event(a, block$key))
  key <- sub("^tau2?\\((.*)\\)$", "\\1", quantity)
  target <- .scale_reference(a, quantity)
  if (!is.null(target)) return(if (target$logged) target$root$id else target$key)
  if (!identical(key, quantity) && !is.null(a$component_scale) && key %in% names(a$mv$blocks)) {
    return(.scale_event(a, key))
  }
  if (!identical(key, quantity) && key %in% names(a$mv$switches)) return(unname(a$mv$switches[[key]]))
  if (quantity %in% c("tau_total","tau2_total","tau_common","tau2_common","tau2","log_tau_intercept")) return("tau")
  quantity
}

# These indicators are derived from the declared branches. In particular,
# a zero-valued continuous draw is not an atom of a transformed SD.
.point_state <- function(a, id) {
  active <- a$fit$events[, a$fit$model$groups[[id]]]
  fixed <- function(law, branch) {
    location <- function(z) if (identical(z$distribution, "point")) z$parameters$location else NA_real_
    if (!inherits(law, "bt_mixture")) return(location(law))
    choices <- a$fit$choices[[id]][[branch]]
    .plot_require(length(choices) == length(active) && all(choices %in% seq_along(law$laws)),
                  "The sampled mixture choices are unavailable for this quantity.")
    vapply(law$laws, location, 0)[choices]
  }
  ifelse(active, fixed(a$fit$model$priors[[id]], "on"), fixed(a$fit$model$nulls[[id]], "off"))
}

# When different scale formulas govern different blocks, a structural
# zero intercept annuls every slope in that formula. Nonzero fixed roots
# still vary when any contributing slope has a continuous law.
.component_display_mask <- function(a, root, fixed) {
  point <- !is.na(fixed)
  if (!length(root$ids)) return(point)
  design <- root$design$matrix[, root$ids, drop = FALSE]
  mask <- bt_project(a$fit, design)$atom
  point & (fixed == 0 | rowSums(!mask) == 0L)
}

.component_display <- function(a, parameter, standardized) {
  roots <- a$component_scale$roots
  keys <- names(a$mv$blocks)
  n <- nrow(a$draws)
  zero <- fixed <- active <- matrix(FALSE, n, length(roots))
  for (j in seq_along(roots)) {
    root <- roots[[j]]
    atom <- .point_state(a, root$id)
    zero[, j] <- !is.na(atom) & atom == 0
    fixed[, j] <- .component_display_mask(a, root, atom)
    active[, j] <- a$events[, root$id]
  }
  values <- .random_quantities(a, standardized)
  .plot_require(parameter %in% colnames(values), "This scale component is not in the fitted model.")
  value <- values[, parameter, drop = FALSE]
  defined <- !is.na(value[, 1L])
  bounds <- c(0, Inf)
  if (parameter %in% c("tau_total", "tau2_total")) {
    included <- rowSums(active) > 0L
    atom <- rowSums(!fixed) == 0L
  } else {
    i <- match(sub("^[^(]+\\((.*)\\)$", "\\1", parameter), keys)
    .plot_require(!is.na(i), "Use a scale component or its named variance share.")
    owner <- a$component_scale$block_root[i]
    split <- length(roots[[owner]]$blocks) > 1L
    included <- active[, owner]
    if (startsWith(parameter, "tau2_prop(")) {
      bounds <- c(0, 1)
      atom <- zero[, owner] | (!split & (rowSums(!zero) == 1L | rowSums(!fixed) == 0L))
      included <- rowSums(active) == ncol(active)
    } else atom <- zero[, owner] | (!split & fixed[, owner])
  }
  list(values = value, labels = parameter, atom = matrix(atom, ncol = 1L),
       included = matrix(included, ncol = 1L), defined = defined, bounds = list(bounds))
}

# A qualified SD and its variance are gated by the enclosing block.
# Shares and correlations require a positive block scale. A multiplier
# remains defined on every row. The displayed coordinates are the same ones
# used in the random-effects tables, including the predictor-basis change.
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
  fixed <- .point_state(a, root)
  positive <- is.na(fixed) | fixed > 0
  if (length(a$mv$switches)) positive <- positive & active
  bounds <- c(0, Inf)
  if (startsWith(block$field, "rho(") || startsWith(block$field, "rho_total(")) {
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
    if (startsWith(block$field, "tau2_prop(")) defined <- defined & positive
    else active <- rep(TRUE, nrow(value))
    upper <- if (startsWith(block$field, "tau2_prop(")) 1 else if (startsWith(block$field, "tau2_mult(")) {
      .allocation_multiplier(plan)
    } else sqrt(.allocation_multiplier(plan))
    bounds <- c(0, upper)
    atom <- rep(FALSE, nrow(value))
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

.random_display <- function(a, parameter, standardized) {
  block <- .block_label(a, parameter)
  if (!is.null(block)) return(.block_display(a, block, standardized))
  if (!is.null(a$component_scale) && !is.null(a$mv$structure)) {
    plan <- a$mv$structure
    coordinates <- .random_quantities(a, standardized)
    .plot_require(parameter %in% colnames(coordinates), "Select a fitted random coordinate by its summary label.")
    values <- coordinates[, parameter, drop = FALSE]
    root <- a$component_scale$roots[[1L]]
    fixed <- .point_state(a, root$id)
    positive <- is.na(fixed) | fixed > 0
    active <- a$events[, root$id]
    atom <- !positive
    bounds <- c(0, Inf)
    if (startsWith(parameter,"tau2_prop(")) {
      atom <- rep(FALSE, length(active))
      bounds <- c(0, 1)
    } else if (grepl("_mult", parameter, fixed = TRUE)) {
      atom <- rep(FALSE, length(active))
      active[] <- TRUE
      limit <- .allocation_multiplier(plan)
      bounds <- c(0, if (startsWith(parameter,"tau2")) limit else sqrt(limit))
    } else if (startsWith(parameter,"rho(") || startsWith(parameter,"rho_total(")) {
      atom <- rep(FALSE, length(active))
      bounds <- if (startsWith(parameter,"rho_total(")) c(0,1) else c(-1,1)
    } else if (!.mean_variance_anchor(a) || endsWith(parameter, "_common")) {
      atom <- .component_display_mask(a, root, fixed)
    }
    return(list(values = values, labels = parameter, defined = !is.na(values[,1L]),
                included = matrix(active), atom = matrix(atom), bounds = list(bounds)))
  }
  if (!is.null(a$component_scale)) return(.component_display(a, parameter, standardized))
  coordinates <- .random_quantities(a, standardized)
  .plot_require(parameter %in% colnames(coordinates), "Select a fitted random coordinate by its summary label.")
  value <- coordinates[, parameter, drop = FALSE]
  defined <- !is.na(value[, 1L])
  root <- .point_state(a, "tau")
  fixed <- !is.na(root)
  zero <- fixed & root == 0
  atom <- fixed
  include <- .heterogeneity_event(a)
  key <- sub("^[^(]+\\((.*)\\)$", "\\1", parameter)
  proportion <- startsWith(parameter, "tau2_prop(")
  multiplier <- grepl("^tau2?_mult\\(", parameter)
  total_correlation <- startsWith(parameter, "rho_total(")
  correlation <- total_correlation || startsWith(parameter, "rho(")
  limit <- if (proportion || total_correlation) c(0, 1) else if (correlation) c(-1, 1) else c(0, Inf)
  if (!is.null(a$scale) && any(fixed & !zero) && !proportion && !correlation && !multiplier) {
    .unsupported("A fixed scale intercept mixed with observation-specific SDs")
  }
  plan <- a$mv$structure
  if (!is.null(a$mv$component_plan) && !is.null(a$mv$component_plan$paths)) {
    paths <- a$mv$component_plan$paths
    active <- vapply(names(paths), function(key) .block_active(a, key), logical(nrow(a$draws)))
    dim(active) <- c(nrow(a$draws), length(paths))
    counts <- rowSums(active)
    if (key %in% names(paths)) {
      include <- active[, match(key, names(paths))]
      atom <- !include | zero
      if (proportion) {
        atom <- !include | counts == 1L
        include <- counts == ncol(active)
      }
    } else if (parameter %in% c("tau_total","tau2_total")) {
      # A complete split preserves its root variance only when each
      # root-to-leaf path has the same deterministic multiplier.
      multipliers <- vapply(paths, function(path) prod(vapply(path, function(step) step$multiplier, 0)), 0)
      atom <- counts == 0L | zero | (fixed & counts == ncol(active) & length(unique(multipliers)) == 1L)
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
          atom <- rowSums(on) == 1L | fixed_share
          include <- rowSums(on) == ncol(on)
        }
      } else {
        atom <- if (proportion) fixed_share else zero | (fixed_share & (fixed | allocation == 0))
      }
    }
  } else if (parameter %in% c("tau_total", "tau2_total") && length(a$mv$switches)) {
    on <- rowSums(a$events[, a$mv$switches, drop = FALSE])
    share <- .point_state(a, "rho")
    atom <- on == 0L | zero | (fixed & (on == 2L | !is.na(share)))
  } else if (!is.null(plan) && grepl("\\(", parameter)) {
    varying_share <- .mean_variance_anchor(a)
    if (proportion || multiplier) {
      atom <- rep(!varying_share, nrow(value))
      if (multiplier) limit[2L] <- if (startsWith(parameter,"tau2")) .allocation_multiplier(plan) else
        sqrt(.allocation_multiplier(plan))
    } else if (correlation) {
      atom <- rep(FALSE, nrow(value))
    } else if (varying_share) {
      atom <- zero
      if (!standardized && !is.null(plan$design)) {
        j <- .sd_columns(plan)[match(key, .sd_labels(plan))]
        if (!is.na(j) && .constant_rotation(plan, .random_basis(plan$design)[j, ])) {
          atom <- fixed
        }
      }
    } else if (!standardized && !is.null(plan$design) && !is.null(plan$cor_id)) {
      basis <- .random_basis(plan$design)
      j <- .sd_columns(plan)[match(key, .sd_labels(plan))]
      if (is.na(j) && key == "intercept" && nrow(basis) > length(plan$labels)) j <- nrow(basis)
      if (!is.na(j) && sum(basis[j, ] != 0) > 1L) atom <- zero | (fixed & !is.na(.point_state(a, plan$cor_id)))
    }
  }
  list(values = value, labels = parameter, atom = matrix(atom, ncol = 1L),
       included = matrix(include, ncol = 1L), defined = defined, bounds = list(limit))
}

.plot_values <- function(object, fit, parameter, standardized = FALSE) {
  target <- .scale_reference(fit, parameter)
  if (!is.null(target)) return(.plot_root_values(fit, target, standardized))
  if (parameter == "tau" && length(fit$mv$switches)) parameter <- "tau_total"
  if (.random_coordinate(parameter) && is.null(.random_id(fit, parameter))) {
    return(.random_display(fit, parameter, standardized))
  }
  if (!is.null(.random_id(fit, parameter))) {
    target <- .target(object, parameter, standardized)
    result <- bt_project(fit$fit, target$weights, event = target$gate)
    result$labels <- rownames(target$weights)
    result$weights <- target$weights
    result$gate <- target$gate
    result$defined <- target$defined
    return(result)
  }
  if (parameter %in% c("PET","PEESE","omega")) return(.bias_values(fit, parameter))
  if (parameter == "bias") .plot_error("Select a bias coefficient or use a bias indicator trace.")
  shifted <- parameter == "tau" && !is.null(fit$scale) && !standardized &&
    any(bt_basis(fit$scale)[1L, -1L] != 0)
  result <- .display(object, parameter, standardized = standardized || shifted)
  if (shifted) {
    # On the original basis the SD is exp(log(tau) + a weighted slope
    # shift). A continuous active shift can turn a point intercept into a
    # continuous quantity, even when its realized value equals the atom.
    result$values <- .scale_display(fit, FALSE)$tau$values
    coefficients <- bt_basis(fit$scale)[1L, , drop = FALSE]
    colnames(coefficients)[1L] <- "tau"
    result$atom <- bt_project(fit$fit, coefficients)$atom
    result$bounds <- list(c(0, Inf))
  }
  result
}

.omega_prior <- function(a, conditional) {
  parts <- .prior_weight_components(a$bias, !a$averaged, conditional)
  labels <- .bias_blocks(a)$omega$labels
  .plot_require(length(parts) == length(labels), "Prior and posterior weight intervals differ.")
  layers <- lapply(seq_along(parts), function(j) {
    .prior_density_parts(parts[[j]], labels[j], 1000L, "identity", NULL)
  })
  curves <- do.call(rbind, lapply(layers, "[[", "curves"))
  spikes <- do.call(rbind, lapply(layers, "[[", "spikes"))
  ratio <- if (is.null(curves)) 1 else max(curves$y) / max(spikes$mass)
  spikes$y <- spikes$mass * ratio
  list(labels = labels, curves = curves, spikes = spikes, ratio = ratio, conditional = conditional)
}

.plot_prior_overlay <- function(object, parameter, conditional, standardized) {
  a <- .analysis(object)
  if (parameter == "omega") return(.omega_prior(a, conditional))
  if (!is.null(.scale_reference(a, parameter))) {
    return(.prior_panel(object, parameter, list(component = "scale", conditional = conditional,
                                               standardized_coefficients = standardized)))
  }
  if (parameter == "log_tau_intercept") {
    return(.prior_panel(object, parameter, list(component = "scale", conditional = conditional,
                                               standardized_coefficients = standardized)))
  }
  if (parameter == "tau" && length(.analysis(object, allow_prior = TRUE)$mv$switches)) parameter <- "tau_total"
  scale <- startsWith(parameter, "scale:")
  if (scale) parameter <- substring(parameter, 7L)
  .prior_panel(object, parameter, list(conditional = conditional, standardized_coefficients = standardized,
                                      component = if (scale) "scale" else if (parameter %in% c("PET","PEESE","omega")) "bias" else
                                        if (parameter == "rho" || .random_coordinate(parameter)) "random" else if (parameter == "tau") "auto" else "mods"))
}

# Group before choosing any display rows. Even visually identical columns
# can represent different joint models through a hidden indicator.
.model_views <- function(fit, selected, choice, allowed, name) {
  .plot_require(is.character(choice) && length(choice) > 0L && all(choice %in% allowed),
                paste("Invalid", name))
  if (is.null(names(choice))) {
    .plot_require(length(choice) == 1L, paste("Name each", name, "override."))
    return(setNames(rep(choice, length(selected)), selected))
  }
  keys <- vapply(names(choice), function(key) .random_gate(fit, .plot_selector(fit, key)), "", USE.NAMES = FALSE)
  .plot_require(all(keys %in% selected) && !anyDuplicated(keys),
                paste("Specify", name, "once per selected component."))
  result <- setNames(rep(allowed[1L], length(selected)), selected)
  result[keys] <- choice
  result
}

.plot_cell <- function(a, label, component = "auto") {
  # Only an outer level suffix belongs to the selector. Brackets inside
  # random-coefficient names identify the coefficient itself.
  if (!is.null(.scale_reference(a, label))) {
    return(list(term = .plot_selector(a, label, component = component), level = NULL))
  }
  label <- .plot_random_name(a, label)
  if (grepl("^[^][]+\\[.+\\]$", label) && !startsWith(label, "omega[")) {
    term <- sub("\\[.*$", "", label)
    level <- substring(label, nchar(term) + 2L, nchar(label) - 1L)
    return(list(term = .plot_selector(a, term, component = component), level = level))
  }
  list(term = .plot_selector(a, label, component = component), level = NULL)
}

.model_key <- function(a, label, component = "auto") {
  cell <- .plot_cell(a, label, component)
  term <- .random_gate(a, cell$term)
  if (is.null(cell$level)) term else paste0(term, "[", cell$level, "]")
}

.model_labels <- function(fit, rows, info, labels) {
  if (is.null(labels)) return(rows)
  .plot_require(is.character(labels) && !anyNA(labels) && all(nzchar(labels)) &&
                !is.null(names(labels)) && !anyDuplicated(names(labels)), "Supply unique named row labels.")
  ids <- vapply(names(labels), function(x) .model_key(fit, x), "")
  at <- match(ids, info$key)
  .plot_require(!anyNA(at) && !anyDuplicated(at), "Rename only the rows shown in the model display.")
  for (j in seq_along(at)) rows[[at[j]]]$label <- unname(labels[j])
  rows
}

.model_panel <- function(object, fit, parameter, options) {
  .plot_require(fit$averaged, "Model probabilities require a model-averaged fit.")
  .plot_flag(options$decreasing, "decreasing")
  .plot_choice(options$component, c("auto","mods","location","scale","random","bias"), "component")
  events <- fit$events
  terms <- colnames(events)
  switches <- fit$mv$switches
  if (length(fit$mv$gate_labels)) {
    switches <- setNames(names(fit$mv$gate_labels), unname(fit$mv$gate_labels))
  }
  # Allocation sticks and covariance primitives are continuous nuisance
  # coordinates. Their names are never selectable model indicators.
  terms <- setdiff(terms, c(names(fit$mv$structure$laws), names(fit$mv$component_plan$laws)))
  roots <- vapply(fit$component_scale$roots, function(root) root$id, "")
  if (length(switches)) events[, "tau"] <- .heterogeneity_event(fit)
  primary <- intersect(c("intercept", "tau", roots, "rho", switches, "bias"), terms)
  requested <- if (is.null(parameter)) {
    switch(options$component,
      auto = c(primary, setdiff(terms, primary)), scale = intersect(terms, c("tau", roots, terms[startsWith(terms, "scale:")])),
      mods = , location = intersect(terms, fit$design$terms),
      random = intersect(terms, c("rho", switches)), bias = intersect(terms, "bias"))
  } else vapply(parameter, function(key) {
    .model_key(fit, key, options$component)
  }, "", USE.NAMES = FALSE)
  selected <- unique(sub("\\[.*$", "", requested))
  .plot_require(length(selected) > 0L && !anyDuplicated(requested) && all(selected %in% terms),
                "Select distinct fitted model terms.")
  components <- intersect(selected, primary)
  component_view <- .model_views(fit, components, options$component_view,
                                 c("inclusion","individual","type"), "component_view")
  predictor_view <- .model_views(fit, setdiff(selected, components), options$predictor_view,
                                 c("levels", "terms"), "predictor_view")
  # An explicit cell selector takes precedence over a whole-term view.
  for (term in names(predictor_view)) {
    if (any(startsWith(requested, paste0(term,"[")))) predictor_view[[term]] <- "levels"
  }
  groups <- .model_groups(fit)
  if (!options$decreasing) groups <- groups[order(lengths(groups), method = "radix")]
  first <- vapply(groups, function(i) i[1L], integer(1))
  occupied <- events[first, , drop = FALSE]
  rownames(occupied) <- names(groups)
  probability <- unname(lengths(groups)) / nrow(events)
  right <- cumsum(probability)
  left <- c(0, right[-length(right)])
  models <- data.frame(id = names(groups), count = unname(lengths(groups)),
                       probability = probability, left = left, right = right)

  member_labels <- member_owner <- character()
  axes <- .model_axes(fit)
  states <- .model_states(fit)[first, , drop = FALSE]
  ordered <- character()
  for (term in selected) {
    individual <- term %in% components && component_view[[term]] == "individual" && !(term == "tau" && length(switches))
    grouped <- term == "bias" && component_view[[term]] == "type"
    if (!individual && !grouped) {
      ordered <- c(ordered, term)
      next
    }
    categories <- if (grouped) {
      ifelse(fit$bias$kind %in% c("PET","PEESE"), "PET/PEESE", fit$bias$kind)
    } else axes[[term]]$labels
    targets <- unique(categories)
    ids <- paste0(term, ":", seq_along(targets))
    current <- match(states[, term], axes[[term]]$states)
    active <- outer(categories[current], targets, "==")
    colnames(active) <- ids
    occupied <- cbind(occupied, active)
    member_labels <- c(member_labels, setNames(targets, ids))
    member_owner <- c(member_owner, setNames(rep(term, length(ids)), ids))
    ordered <- c(ordered, if (grouped) term else ids)
  }
  rows <- info <- list()
  for (term in ordered) {
    branch <- term == "bias" || term %in% c(names(member_labels), switches) || (term == "tau" && length(switches) > 0)
    display <- if (!branch) .plot_values(object, fit, term, standardized = TRUE)
    whole <- branch || (term %in% names(predictor_view) && predictor_view[[term]] == "terms" &&
                        any(grepl("[", display$labels, fixed = TRUE)))
    labels <- if (whole) term else display$labels
    cells <- if (!whole && term %in% fit$design$terms) {
      .term_cells(fit$design, term)
    } else if (!whole && startsWith(term, "scale:") && substring(term, 7L) %in% fit$scale$terms) {
      .term_cells(fit$scale, substring(term, 7L))
    }
    for (j in seq_along(labels)) {
      state <- ifelse(occupied[, term], "included", "excluded")
      if (!whole && !term %in% c("tau", "rho", roots) && !(term %in% components && component_view[[term]] == "type")) {
        med <- vapply(groups, function(i) stats::median(display$values[i, j]), numeric(1))
        state[occupied[, term] & med > 0] <- "positive"
        state[occupied[, term] & med < 0] <- "negative"
      }
      label <- if (term %in% names(member_labels)) member_labels[[term]] else switch(term,
        intercept = "Effect", tau = "Heterogeneity", bias = "Publication bias",
        if (startsWith(term, "scale:")) paste0("Scale: ", labels[j]) else labels[j])
      if (term %in% roots) label <- display$labels[j]
      if (term %in% switches) label <- paste0("tau(", .gate_label(fit$mv, term), ")")
      owner <- if (term %in% names(member_owner)) member_owner[[term]] else term
      group <- if (owner %in% components) "Components" else if (startsWith(owner, "scale:")) "Scale" else "Location"
      key <- owner
      if (term %in% names(member_labels)) {
        key <- paste0(owner, "[", member_labels[[term]], "]")
      } else if (!is.null(cells)) {
        key <- paste0(owner, "[", cells$level[j], "]")
      } else if (!whole && grepl("[", labels[j], fixed = TRUE)) {
        raw_label <- sub("[dif: ", "[", labels[j], fixed = TRUE)
        key <- if (group == "Scale") paste0("scale:", raw_label) else raw_label
      }
      info[[length(info) + 1L]] <- data.frame(key = key, owner = owner, group = group)
      rows[[length(rows) + 1L]] <- data.frame(term = term, label = label,
                                             model = names(groups), state = unname(state))
    }
  }
  info <- do.call(rbind, info)
  keep <- unlist(lapply(requested, function(key) {
    selected <- which(info$key == key | info$owner == key)
    .plot_require(length(selected) > 0L, paste("Unknown model row", key))
    selected
  }), use.names = FALSE)
  .plot_require(!anyDuplicated(keep), "Select each row only once.")
  info <- info[keep, , drop = FALSE]
  rows <- .model_labels(fit, rows[keep], info, options$labels)
  cells <- do.call(rbind, rows)
  cells$row <- rep(rev(seq_along(rows)), each = nrow(models))
  cells$left <- rep(left, length(rows))
  cells$right <- rep(right, length(rows))
  bias <- if ("bias" %in% selected) {
    branch <- states[, "bias"]
    type <- fit$bias$kind[branch]
    list(view = component_view[["bias"]], members = axes$bias$labels, kind = fit$bias$kind,
         category = ifelse(type %in% c("PET","PEESE"), "pet_peese", ifelse(type == "none", "no_bias", "selection")))
  }
  list(models = models, events = occupied, cells = cells, bias = bias,
       rows = info[rev(seq_len(nrow(info))), , drop = FALSE],
       labels = rev(vapply(rows, function(row) row$label[1L], "")))
}

# Reflect at the support of the requested continuous law. Discrete mass
# has its own layer. A constant null branch must not expand the slab range.
.kernel_grid <- function(x, bounds) {
  lo <- bounds[1L]
  hi <- bounds[2L]
  .plot_require(all(is.finite(x) & x >= lo & x <= hi), "Draws outside declared support.")
  bw <- stats::bw.nrd0(x)
  from <- max(lo, min(x) - 4 * bw)
  to <- min(hi, max(x) + 4 * bw)
  left <- is.finite(lo) && min(x) - lo <= 8 * bw
  right <- is.finite(hi) && hi - max(x) <= 8 * bw
  images <- x
  if (left) images <- c(images, 2 * lo - x)
  if (right) images <- c(images, 2 * hi - x)
  grid <- stats::density(images, bw = bw, n = 1000L, from = from, to = to)
  grid$y <- grid$y * (length(images) / length(x))
  grid
}

.axis_display <- function(a, label, plan, index) {
  # Only needed for a basis mixing several independent coefficient SDs.
  # A nonzero random cross term can remain continuous when both SDs are fixed.
  row <- .random_basis(plan$design)[index, ]
  # Columns spanning an exchangeable unit share one stochastic SD.
  units <- if (is.null(plan$sd_index)) which(row != 0) else unique(plan$sd_index[row != 0])
  laws <- plan$laws[plan$axis_ids[units]]
  fixed <- all(vapply(laws, function(law) law$distribution == "point", logical(1)))
  if (fixed && plan$type == "us" && sum(vapply(laws, function(law) law$lower > 0, logical(1))) > 1L) {
    fixed <- !is.null(plan$cor_id) && plan$laws[[plan$cor_id]]$distribution == "point"
  }
  values <- .random_quantities(a)[, label, drop = FALSE]
  list(values = values, labels = label, atom = matrix(fixed, nrow(values), 1L),
       included = matrix(TRUE, nrow(values), 1L), bounds = list(c(0, Inf)))
}

.density_values <- function(object, fit, parameter, conditional, standardized) {
  # Use exactly the projected source population used by point tests. Do not
  # estimate structural spike membership from a histogram or equality test.
  use <- !inherits(object, "marginal_means.brma") &&
    (is.null(fit$component_scale) || isTRUE(fit$component_scale$explicit)) &&
    parameter %in% .scalar_catalog(fit)
  block <- .block_label(fit, parameter)
  plan <- if (is.null(block)) fit$mv$structure else fit$mv$components[[block$index]]
  if (!is.null(block) && length(plan$axis_ids)) use <- TRUE
  if (use && !standardized && !is.null(plan$design)) {
    field <- if (is.null(block)) parameter else block$field
    position <- match(sub("^tau2", "tau", field), paste0("tau(", .sd_labels(plan), ")"))
    j <- .sd_columns(plan)[position]
    if (!is.na(j) && any(.random_basis(plan$design)[j, -j] != 0)) {
      if (length(plan$axis_ids)) return(.axis_display(fit, parameter, plan, j))
      use <- FALSE
    }
  }
  if (!is.null(block) && !length(plan$axis_ids) && !is.null(fit$scale)) use <- FALSE
  target <- if (use) .scalar_target(fit, parameter, standardized)
  if (is.null(target)) return(.plot_values(object, fit, parameter, standardized))
  projection <- .scalar_projection(fit, target, conditional)
  bounds <- if (!all(projection$atom)) .scalar_bounds(projection)^target$power
  if (isTRUE(target$logged) && !is.null(bounds)) bounds <- log(bounds)
  field <- if (is.null(block)) parameter else block$field
  if (startsWith(field, "rho_total(") && !is.null(bounds)) bounds <- c(0,1)
  list(labels = target$term, values = projection$values, atom = projection$atom,
       bounds = list(bounds), included = matrix(TRUE, nrow(projection$values), 1L))
}

# Mix a conditional density with the declared atomic probabilities. A
# continuous observation tied with a spike stays in the KDE.
.density_panel <- function(object, fit, parameter, conditional, standardized = FALSE) {
  # These layers are summaries of separate populations. Never force
  # heterogeneous conditional rows into the same rectangular projection.
  display <- .density_values(object, fit, parameter, conditional, standardized)
  retained <- integer(length(display$labels))
  lines <- spikes <- list()
  for (j in seq_along(display$labels)) {
    keep <- if (conditional) display$included[, j] else rep(TRUE, nrow(display$values))
    if (!is.null(display$defined)) keep <- keep & display$defined
    n <- retained[j] <- sum(keep)
    .plot_require(n > 0, "No valid posterior rows for this condition.")
    values <- display$values[keep, j]
    is_point <- display$atom[keep, j]
    .plot_require(is.logical(is_point) && !anyNA(is_point) && all(is.finite(values)),
                  "A density needs finite values and declared atom membership.")
    label <- display$labels[j]
    if (any(is_point)) {
      x <- unique(values[is_point])
      mass <- tabulate(match(values[is_point], x), length(x)) / n
      spikes[[length(spikes) + 1L]] <- data.frame(x = x, mass = mass, group = label)
    }
    continuous <- values[!is_point]
    if (!length(continuous)) next
    .plot_require(length(unique(continuous)) > 1L,
                  "A continuous density requires at least two distinct continuous draws.")
    bounds <- if (!is.null(display$bounds)) display$bounds[[j]] else BayesTools::bt_continuous_support(
      fit$fit$model, .contrast_row(display$weights, j), conditional, display$gate)
    grid <- .kernel_grid(continuous, bounds)
    lines[[length(lines) + 1L]] <- data.frame(x = grid$x, y = grid$y * (length(continuous) / n),
                                             group = label)
  }
  curves <- do.call(rbind, lines)
  points <- do.call(rbind, spikes)
  ratio <- if (length(lines) && length(spikes)) max(curves$y) / max(points$mass) else 1
  if (length(spikes)) points$y <- ratio * points$mass
  list(labels = display$labels, curves = curves, spikes = points, ratio = ratio,
       conditional = conditional || any(retained < nrow(fit$draws)),
       retained = if (length(unique(retained)) == 1L) retained[1L] else retained,
       total = nrow(fit$draws))
}

# Indicators describe joint model states. A switch is a change between
# consecutive rows of the same chain and batch, including switches between
# two mechanisms in the same inclusion class.
.indicator_traces <- function(fit, term, statistic, width) {
  .plot_require(fit$averaged && term %in% colnames(fit$events),
                "Indicator traces require a model-averaged term.")
  axis <- .model_axes(fit)[[term]]
  .plot_require(length(axis$states) > 1L, "This term has no sampled indicator.")
  state <- .model_states(fit)[, term]
  switching <- statistic == "switching"
  minimum <- if (switching) 2L else 1L
  if (!is.null(width)) {
    .plot_require(is.numeric(width) && length(width) == 1L && is.finite(width) &&
                  width >= minimum && width == floor(width),
                  paste("Supply an integer batch_size of at least", minimum))
  }
  chains <- split(seq_along(fit$chain), fit$chain)
  shortest <- min(lengths(chains))
  .plot_require(shortest >= minimum, "At least two draws per chain are needed to measure switches.")
  target <- shortest / min(shortest %/% minimum, max(2, round(sqrt(shortest))))
  binary <- length(axis$states) == 2L && (term != "bias" || sum(fit$bias$alternative) == 1L) &&
    (is.null(axis$null) || sum(axis$null) == 1L)
  individual <- statistic == "component" && !binary
  traces <- lapply(chains, function(rows) {
    n <- length(rows)
    index <- seq_len(n) - 1L
    count <- max(1L, min(n %/% minimum, round(n / target)))
    batch <- if (is.null(width)) floor(index * count / n) else index %/% width
    sets <- split(rows, batch)
    sets <- sets[lengths(sets) >= minimum]
    x <- vapply(sets, function(i) mean(fit$iteration[i]), 0)
    chain <- fit$chain[rows[1L]]
    label <- paste("Chain", chain)
    series <- function(event, group, coordinate) {
      y <- vapply(sets, function(i) {
        if (switching) mean(diff(state[i]) != 0L) else mean(event[i])
      }, 0)
      data.frame(x = unname(x), y = unname(y), group = group, chain = chain, coordinate = coordinate)
    }
    if (!individual) return(series(fit$events[, term], label, term))
    do.call(rbind, lapply(seq_along(axis$states), function(j) {
      series(state == axis$states[j], paste(axis$labels[j], label), axis$labels[j])
    }))
  })
  do.call(rbind, traces)
}

.diagnostic_values <- function(object, fit, parameter) {
  if (parameter == "log_tau_intercept") {
    value <- .scale_display(fit, FALSE)$tau$values
    if (any(value <= 0)) .unsupported("A log-SD trace with zero-SD states")
    return(list(labels = parameter, values = log(value)))
  }
  id <- .random_id(fit, parameter)
  if (!.random_coordinate(parameter) && is.null(id)) return(.plot_values(object, fit, parameter))
  coordinates <- .random_quantities(fit)
  label <- if (is.null(id) || is.null(fit$mv$structure$cor_label)) parameter else fit$mv$structure$cor_label
  .plot_require(label %in% colnames(coordinates), "Select a fitted random coordinate by its summary label.")
  value <- coordinates[, label, drop = FALSE]
  if (anyNA(value)) .unsupported("A trace with undefined correlations outside the positive-SD branches")
  list(labels = label, values = value)
}

.trace_panel <- function(object, fit, parameter, options) {
  .plot_choice(options$type, c("trace","density","autocorrelation"), "type")
  .plot_choice(options$statistic, c("inclusion", "component", "switching", "value"), "statistic")
  if (options$statistic != "value") {
    .plot_require(options$type == "trace", "Only traces support indicator statistics.")
    gate <- .random_gate(fit, .plot_term(parameter))
    values <- .indicator_traces(fit, gate, options$statistic, options$batch_size)
  } else {
    .plot_require(is.null(options$batch_size), "batch_size applies only to indicator traces.")
    display <- .diagnostic_values(object, fit, parameter)
    if (anyNA(display$values)) .unsupported("A trace with undefined coordinates in the retained chain")
    coordinates <- seq_along(display$labels)
    if (!is.null(options$level)) {
      selected <- .factor_series(list(labels = display$labels), fit, parameter, options$level, FALSE)
      coordinates <- match(selected$labels, display$labels)
    }
    if (parameter == "omega" && options$type != "trace") {
      fixed <- vapply(colnames(display$values), function(id) .fixed_coordinate(fit, id), logical(1))
      coordinates <- coordinates[!fixed]
      .plot_require(length(coordinates) > 0L, "All selection weights are fixed.")
    }
    values <- do.call(rbind, lapply(coordinates, function(j) {
      data.frame(x = fit$iteration, y = display$values[, j],
                 group = paste(display$labels[j], "chain", fit$chain),
                 chain = fit$chain, coordinate = display$labels[j])
    }))
  }
  if (options$type != "trace") {
    groups <- factor(values$group, levels = unique(values$group))
    values <- do.call(rbind, lapply(split(values, groups), function(series) {
      y <- series$y
      points <- function(x, y) data.frame(x = x, y = y, group = series$group[1L],
                                          chain = series$chain[1L], coordinate = series$coordinate[1L])
      .plot_require(length(y) >= 2L && length(unique(y)) > 1L,
                    "Chain densities and autocorrelations require nonconstant draws.")
      if (options$type == "density") {
        curve <- stats::density(y)
        return(points(curve$x, curve$y))
      }
      .chart_number(options$lags, "lags", 0)
      .plot_require(options$lags == floor(options$lags) && options$lags < length(y),
                    "Use a nonnegative integer lag count shorter than each retained chain.")
      ac <- stats::acf(y, lag.max = options$lags, plot = FALSE)
      points(as.numeric(ac$lag), as.numeric(ac$acf))
    }))
  }
  rownames(values) <- NULL
  # Panel and chain identity are independent of the displayed legend.
  separate <- .chart_or(options$individual, parameter == "omega" || options$statistic == "component")
  .plot_flag(separate, "individual")
  list(labels = unique(values$group), values = values, statistic = options$statistic, type = options$type,
       panels = unique(values$coordinate), individual = separate && length(unique(values$coordinate)) > 1L)
}

# Only named preparation options are accepted. Graphical options are supplied
# at draw time and never become part of a saved result.
prepare_plot <- function(object, kind, parameter = NULL, ...) {
  .plot_choice(kind, c("models", "posterior", "diagnostic", "marginal_means", "weightfunction",
                       "pet_peese", "prior", "lines", "galbraith", "hist", .chart_kinds), "kind")
  if (kind == "galbraith") kind <- "radial"
  if (kind == "hist") kind <- "zplot_hist"
  if (kind == "lines") {
    if (inherits(object, "zplot_brma")) {
      kind <- "zplot_lines"
    } else if (inherits(object, c("bt_law", "bias_mechanism", "only_priors.brma"))) {
      kind <- "prior"
    } else {
      return(.line_record(object, parameter, ...))
    }
  }
  if (kind == "prior") return(.prior_record(object, parameter, list(...)))
  fit <- .analysis(object)
  if (kind %in% .chart_kinds) {
    return(.plot_record(fit$source, kind, parameter, .chart_prepare(object, kind, parameter, list(...))))
  }
  marginal <- kind == "marginal_means"
  .plot_require(identical(marginal, inherits(object, "marginal_means.brma")),
                "Use a marginal_means result for marginal plots and a fitted analysis otherwise.")
  if (kind %in% c("weightfunction", "pet_peese")) {
    .plot_require(is.null(parameter), "The bias panel displays all branches. Omit parameter.")
  } else if (is.null(parameter) && marginal) parameter <- object$terms[1L]
  if (!is.null(parameter)) {
    .plot_require(is.character(parameter) && length(parameter) > 0L && !anyNA(parameter) &&
                  all(nzchar(parameter)) && (kind == "models" || length(parameter) == 1L),
                  "Select one named parameter or a set of model terms.")
  }
  inherited_method <- if (marginal && object$density_method %in% c("qCMDE","IWMDE")) object$density_method else "KDE"
  options <- switch(kind,
    weightfunction = list(prior = FALSE, show_data = TRUE, rescale_p_values = TRUE),
    pet_peese = list(prior = FALSE, show_data = TRUE, transformation = NULL, xlim = c(0, 1)),
    models = list(predictor_view = "levels", decreasing = TRUE, component_view = "inclusion", component = "auto",
                  labels = NULL),
    diagnostic = list(type = "trace", statistic = "value", batch_size = NULL, lags = 30, component = "auto",
                      parameter_mods = NULL, parameter_scale = NULL, individual = NULL),
    posterior = list(conditional = FALSE, density_method = "KDE", prior = FALSE, density_control = NULL,
                     output_measure = NULL, transform = NULL, level = NULL, individual = FALSE,
                     component = "auto", parameter_mods = NULL, parameter_scale = NULL, standardized_coefficients = FALSE),
    marginal_means = list(type = NULL, density_method = NULL, prior = FALSE, density_control = NULL,
                          output_measure = NULL, transform = NULL)
  )
  supplied <- list(...)
  if (length(supplied)) {
    if (is.null(names(supplied)) || anyDuplicated(names(supplied)) ||
        any(!names(supplied) %in% names(options))) {
      .plot_error(paste("Unsupported or duplicate preparation option for", kind), "RoBMA_unsupported_plot")
    }
    options[names(supplied)] <- supplied
  }
  if (marginal && is.null(options$density_method)) {
    options$density_method <- inherited_method
    if (is.null(options$density_control) && inherited_method != "KDE") options$density_control <- object$density_control
  }
  if (kind %in% c("diagnostic", "posterior")) {
    if (!is.null(parameter) && is.null(options$parameter_mods) && is.null(options$parameter_scale)) {
      selected <- .plot_cell(fit, parameter, options$component)
      if (!is.null(selected$level)) {
        .plot_require(is.null(options$level), "Specify a factor level only once.")
        options$level <- selected$level
      }
      parameter <- selected$term
    } else {
      parameter <- .plot_selector(fit, parameter, options$parameter_mods, options$parameter_scale, options$component)
    }
  }
  payload <- switch(kind,
    weightfunction = {
      display <- .bias_panel(fit, TRUE, options)
      if (options$prior) {
        display$prior <- .prior_panel(object, "omega",
                                      list(component = "bias", rescale_p_values = options$rescale_p_values))
      }
      display
    },
    pet_peese = .bias_panel(fit, FALSE, options),
    models = .model_panel(object, fit, parameter, options),
    diagnostic = .trace_panel(object, fit, parameter, options),
    {
      .plot_choice(options$density_method, c("KDE", "qCMDE", "IWMDE"), "density_method")
      .plot_flag(options$prior, "prior")

      if (marginal) {
        if (!is.null(options$type)) .plot_choice(options$type, c("averaged", "conditional"), "type")
        conditional <- identical(if (is.null(options$type)) object$type else options$type, "conditional")
      } else {
        conditional <- options$conditional
        .plot_flag(conditional, "conditional")
      }
      .plot_require(!conditional || fit$averaged, "Conditional densities require a model-averaged fit.")
      standardized <- isTRUE(options$standardized_coefficients)
      if (!marginal) .plot_flag(options$standardized_coefficients, "standardized_coefficients")
      result <- if (options$density_method == "KDE") {
        if (!is.null(options$density_control)) .unsupported("Controls for kernel density estimation")
        .density_panel(object, fit, parameter, conditional, standardized)
      } else {
        if (parameter %in% c("omega","bias")) .unsupported("A likelihood ordinate for this bias quantity")
        id <- if (!marginal && parameter %in% fit$design$terms &&
                  parameter %in% fit$scale$terms && parameter != "intercept") paste0("mu_", parameter) else parameter
        .posterior_density(object, id, conditional, options$density_method, options$density_control,
                           standardized, options$level)
      }
      if (options$prior) {
        prior <- .plot_prior_overlay(object, parameter, conditional, standardized)
        if (!is.null(result$levels)) prior <- .factor_series(prior, fit, parameter, result$levels, FALSE)
        result <- .overlay_prior(result, prior)
      }
      if (!marginal) {
        if (is.null(result$levels)) result <- .factor_series(result, fit, parameter, options$level, options$individual)
        else result$individual <- options$individual
      }
      .transform_posterior(result, object, parameter, options$output_measure, options$transform)
    }
  )
  .plot_record(fit$source, kind, parameter, payload)
}

.density_subset <- function(panel, index) {
  if (length(panel$retained) > 1L) panel$retained <- panel$retained[index]
  panel$labels <- panel$labels[index]
  if (!is.null(panel$levels)) panel$levels <- panel$levels[index]
  for (field in c("curves", "spikes")) {
    block <- panel[[field]]
    if (is.null(block)) next
    block <- block[block$group %in% panel$labels, , drop = FALSE]
    panel[[field]] <- if (nrow(block)) block
  }
  if (!is.null(panel$prior)) panel$prior <- .density_subset(panel$prior, index)
  panel
}

.factor_series <- function(panel, fit, parameter, level, individual) {
  .plot_flag(individual, "individual")
  if (is.null(level) && !individual) return(panel)
  scale <- startsWith(parameter, "scale:")
  design <- if (scale) fit$scale else fit$design
  term <- if (scale) substring(parameter, 7L) else parameter
  cells <- .term_cells(design, term)
  .plot_require(length(cells$level) > 0L, "Use a factor term to select levels or separate figures.")
  panel$levels <- cells$level
  .plot_require(length(panel$levels) == length(panel$labels), "Factor levels and display labels do not align.")
  panel$individual <- individual
  if (is.null(level)) return(panel)
  .plot_require(is.character(level) && length(level) > 0L && !anyDuplicated(level) &&
                all(level %in% panel$levels), "Select distinct, estimable factor levels.")
  .density_subset(panel, match(level, panel$levels))
}

.plot_record <- function(source, kind, parameter, payload) {
  data <- structure(list(version = 1L, source = source, kind = kind,
                         parameter = parameter, payload = payload), class = "RoBMA_plot_data")
  .validate_panel(data)
  data
}

.plot_plain <- function(x) {
  if (is.null(x)) return(TRUE)
  if (!typeof(x) %in% c("list", "character", "integer", "double", "logical") ||
      (is.object(x) && !identical(attr(x, "class"), "data.frame") &&
       !identical(attr(x, "class"), "RoBMA_plot_data"))) return(FALSE)
  (!is.list(x) || all(vapply(x, .plot_plain, logical(1)))) &&
    all(vapply(attributes(x), .plot_plain, logical(1)))
}

.validate_panel <- function(data) {
  .plot_require(identical(class(data), "RoBMA_plot_data") && is.list(data) &&
                identical(names(data), c("version", "source", "kind", "parameter", "payload")) &&
                identical(data$version, 1L) && .plot_plain(unclass(data)) &&
                is.character(data$source) && length(data$source) == 1L &&
                !is.na(data$source) && nzchar(data$source) && is.list(data$payload),
                "Expected a supported plain RoBMA plot record.")
  .plot_choice(data$kind, c("models", "posterior", "diagnostic", "marginal_means", "weightfunction", "pet_peese", "prior", .chart_kinds), "kind")
  p <- data$payload
  if (data$kind %in% .chart_kinds) return(.chart_valid(data$kind, p))
  if (data$kind == "prior") {
    if (is.null(p$panels)) return(.validate_prior_panel(p))
    .plot_require(is.list(p$panels) && length(p$panels) > 1L &&
                  identical(names(p$panels), data$parameter) && !anyDuplicated(data$parameter),
                  "Invalid prior panel labels.")
    for (id in data$parameter) {
      entry <- p$panels[[id]]
      .plot_require(is.list(entry) && identical(entry$kind, "prior") &&
                    (identical(entry$parameter, id) || (id == "bias" &&
                      all(entry$parameter %in% c("omega","pet_peese")))) &&
                    identical(entry$source, data$source),
                    "Invalid prior panel selection.")
      .validate_panel(entry)
    }
    return(invisible(NULL))
  }
  finite <- function(x) is.numeric(x) && length(x) > 0L && all(is.finite(x))
  valid_xy <- function(x) is.data.frame(x) && finite(x$x) && finite(x$y) &&
    is.character(x$group) && all(x$group %in% p$labels)
  if (data$kind %in% c("weightfunction", "pet_peese")) {
    line <- p$line
    .plot_require(is.data.frame(line) && identical(names(line), c("x", "low", "y", "high")) &&
                  all(vapply(line, finite, logical(1))) && !is.unsorted(line$x) &&
                  all(line$low <= line$high), "Invalid bias curve.")
    if (data$kind == "weightfunction") {
      if (!is.null(p$prior)) {
        .validate_prior_panel(p$prior)
        .plot_require(identical(p$prior$cuts, p$cuts) && identical(p$prior$ticks, p$ticks),
                      "Prior and posterior must use the same weight intervals.")
      }
      .plot_require(finite(p$cuts) && finite(p$ticks) && length(p$cuts) == length(p$ticks) &&
                    all(diff(p$cuts) > 0) && all(diff(p$ticks) > 0) &&
                    nrow(line) == 2L * (length(p$cuts) - 1L), "Invalid weight intervals.")
    }
    if (data$kind == "pet_peese" && !is.null(p$prior)) {
      layer <- p$prior$line
      .plot_require(is.data.frame(layer) && identical(names(layer), names(line)) &&
                    all(vapply(layer, finite, logical(1))) && identical(layer$x, line$x) &&
                    all(layer$low <= layer$y & layer$y <= layer$high), "Invalid PET-PEESE prior intervals.")
    }
    if (!is.null(p$studies)) {
      fields <- if (data$kind == "weightfunction") c("p", "x") else c("yi", "sei")
      .plot_require(is.data.frame(p$studies) && identical(names(p$studies), fields) &&
                    all(vapply(p$studies, finite, logical(1))), "Invalid bias study coordinates.")
    }
    return(invisible(NULL))
  }
  .plot_require(is.character(p$labels) && length(p$labels) && !anyNA(p$labels) && all(nzchar(p$labels)) &&
                !anyDuplicated(names(p)), "Invalid plot labels or fields.")
  if (data$kind == "models") {
    m <- p$models
    z <- p$cells
    if (!is.null(p$bias)) {
      .plot_require(is.character(p$bias$members) && is.character(p$bias$kind) &&
                    length(p$bias$members) == length(p$bias$kind) &&
                    all(p$bias$kind %in% c("none","PET","PEESE","selection")) &&
                    length(p$bias$category) == nrow(m) &&
                    all(p$bias$category %in% c("no_bias","pet_peese","selection")),
                    "Invalid bias mechanism labels.")
    }
    .plot_require(is.data.frame(p$rows) && nrow(p$rows) == length(p$labels) &&
                  is.character(p$rows$key) && !anyNA(p$rows) && !anyDuplicated(p$rows$key) &&
                  all(p$rows$group %in% c("Components","Location","Scale")), "Invalid model row keys.")
    .plot_require(is.data.frame(m) && identical(names(m), c("id", "count", "probability", "left", "right")) &&
                  finite(m$count) && all(m$count > 0) && all(m$count == floor(m$count)) &&
                  finite(m$probability) && all(m$probability > 0) &&
                  all(m$probability == m$count / sum(m$count)) &&
                  finite(m$left) && finite(m$right) && m$left[1L] == 0 &&
                  abs(m$right[nrow(m)] - 1) < 1e-12 &&
                  all(abs(m$right - m$left - m$probability) < 1e-12) &&
                  identical(m$right[-nrow(m)], m$left[-1L]) &&
                  is.matrix(p$events) && is.logical(p$events) && !anyNA(p$events) &&
                  identical(rownames(p$events), m$id) && !anyDuplicated(m$id) &&
                  is.data.frame(z) && !anyNA(z) &&
                  identical(names(z), c("term", "label", "model", "state", "row", "left", "right")) &&
                  nrow(z) == nrow(m) * length(p$labels) &&
                  identical(z$model, rep(m$id, length(p$labels))) &&
                  identical(z$left, rep(m$left, length(p$labels))) &&
                  identical(z$right, rep(m$right, length(p$labels))) &&
                  identical(z$row, rep(rev(seq_along(p$labels)), each = nrow(m))) &&
                  all(z$label == p$labels[z$row]) && all(z$term %in% colnames(p$events)) &&
                  all((z$state != "excluded") == p$events[cbind(z$model, z$term)]) &&
                  all(z$state %in% names(.model_colours)), "Invalid model cells or probabilities.")
    return(invisible(NULL))
  }
  .plot_require(is.character(data$parameter) && length(data$parameter) == 1L &&
                !is.na(data$parameter), "Missing plot parameter.")
  if (data$kind == "diagnostic") {
    .plot_choice(p$statistic, c("value", "inclusion", "component", "switching"), "statistic")
    .plot_choice(p$type, c("trace", "density", "autocorrelation"), "type")
    .plot_flag(p$individual, "individual")
    v <- p$values
    .plot_require(valid_xy(v) && identical(unique(v$group), p$labels) &&
                  is.character(v$coordinate) && !anyNA(v$coordinate) &&
                  identical(unique(v$coordinate), p$panels) && (!p$individual || length(p$panels) > 1L) &&
                  finite(v$chain) && all(v$chain > 0 & v$chain == floor(v$chain)) &&
                  nrow(unique(v[c("group","coordinate","chain")])) == length(p$labels) &&
                  nrow(unique(v[c("coordinate","chain")])) == length(p$labels) &&
                  (p$type == "trace" || p$statistic == "value") &&
                  (p$type != "density" || all(p$values$y >= 0)) &&
                  (p$statistic == "value" || all(p$values$y >= 0 & p$values$y <= 1)),
                  "Invalid diagnostic trace.")
  } else {
    .plot_flag(p$conditional, "conditional")
    if (!is.null(p$prior)) {
      .validate_prior_panel(p$prior)
      .plot_require(identical(p$ratio, p$prior$ratio), "The prior and posterior must share an atom scale.")
    }
    if (!is.null(p$levels)) {
      .plot_flag(p$individual, "individual")
      .plot_require(is.character(p$levels) && !anyNA(p$levels) && !anyDuplicated(p$levels) &&
                    length(p$levels) == length(p$labels), "Invalid factor levels.")
    }
    .plot_require(!anyDuplicated(p$labels) && finite(p$total) && length(p$total) == 1L &&
                  p$total == floor(p$total) && finite(p$retained) && all(p$retained == floor(p$retained)) &&
                  length(p$retained) %in% c(1L, length(p$labels)) &&
                  all(p$retained > 0 & p$retained <= p$total) && (p$conditional || all(p$retained == p$total)) &&
                  finite(p$ratio) && length(p$ratio) == 1L && p$ratio > 0 &&
                  (!is.null(p$curves) || !is.null(p$spikes)) &&
                  (is.null(p$curves) || (valid_xy(p$curves) && all(p$curves$y >= 0))) &&
                  (is.null(p$spikes) || (valid_xy(p$spikes) && finite(p$spikes$mass) &&
                    all(p$spikes$mass > 0 & p$spikes$mass <= 1) &&
                    all(tapply(p$spikes$mass, p$spikes$group, sum) <= 1 + 1e-12) &&
                    all(p$spikes$y == p$ratio * p$spikes$mass))), "Invalid density or atom data.")
  }
  invisible(NULL)
}

.model_colours <- c(positive = "#3173A2", negative = "#C44932",
                    included = "#303D49", excluded = "#F2F4F6")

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
    } else keys[rows] <- ifelse(p$cells$state[rows] == "included", "Bias", "No bias")
  }
  list(colours = palette, keys = keys)
}

.draw_models <- function(p, gg, legend, col, main, xlab, ylab, group_labels = FALSE,
                         separator_probability = NULL, model_ticks = TRUE, col_bias = NULL,
                         legend_position = "bottom", ...) {
  if (...length()) .plot_error("Unsupported model display option.", "RoBMA_unsupported_plot")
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
  headings <- rle(p$rows$group)
  centers <- cumsum(headings$lengths) - (headings$lengths - 1) / 2
  if (gg) {
    .data <- NULL
    axis <- if (group_labels) ggplot2::dup_axis(name = NULL, breaks = centers, labels = headings$values) else
      ggplot2::waiver()
    chart <- ggplot2::ggplot(z) +
      ggplot2::geom_rect(ggplot2::aes(xmin = .data$left, xmax = .data$right,
        ymin = .data$row - .47, ymax = .data$row + .47, fill = .data$colour)) +
      ggplot2::scale_fill_manual(values = palette, breaks = breaks, name = NULL) +
      ggplot2::scale_y_continuous(breaks = seq_len(n), labels = p$labels, sec.axis = axis) +
      ggplot2::labs(title = main, x = xlab, y = ylab) +
      ggplot2::theme_minimal() +
      ggplot2::theme(legend.position = if (legend) legend_position else "none")
    if (length(splits)) chart <- chart + ggplot2::annotate("segment", x = splits, xend = splits,
        y = .53, yend = n + .47, linetype = 3, colour = "grey65", linewidth = .35)
    if (length(ticks)) chart <- chart + ggplot2::annotate("segment", x = ticks, xend = ticks,
        y = .5, yend = .35, linewidth = .25)
    attr(chart, "n_rows") <- n
    return(chart)
  }
  legend <- legend && length(breaks) > 0L
  side <- legend_position %in% c("left","right")
  limits <- c(0, 1)
  height <- c(.5, n + .5)
  if (legend && side) limits <- limits + if (legend_position == "left") c(-.35, 0) else c(0, .35)
  if (legend && !side) height <- height + if (legend_position == "top") c(0,.65) else c(-.65,0)
  graphics::plot(limits, height, type = "n", yaxt = "n", xaxt = "n", xaxs = "i",
                 main = main, xlab = xlab, ylab = .chart_or(ylab, ""))
  graphics::axis(1, at = seq(0, 1, .2))
  if (length(ticks)) graphics::axis(1, at = ticks, labels = FALSE, tcl = -.2)
  graphics::rect(z$left, z$row - .47, z$right, z$row + .47, col = palette[z$colour], border = NA)
  if (length(splits)) graphics::segments(splits, .53, splits, n + .47, col = "grey65", lty = 3)
  available <- graphics::par("mai")[2L] - if (is.null(ylab)) .12 else .32
  width <- max(graphics::strwidth(p$labels, units = "inches"))
  size <- min(.8, max(.35, available / width))
  graphics::axis(2, at = seq_len(n), labels = p$labels, las = 1, tick = FALSE,
                 mgp = c(2, .4, 0), cex.axis = size)
  if (group_labels) graphics::axis(4, at = centers, labels = headings$values, tick = FALSE, cex.axis = .7)
  if (legend) graphics::legend(legend_position, legend = breaks, fill = palette[breaks], cex = .75,
                               horiz = !side, bty = "n")
  invisible(NULL)
}

.draw_series <- function(p, trace, gg, legend, col, main, xlab, ylab, xlim, ylim, ...,
                         dots_prior = NULL, legend_title = NULL, ylab2 = "Probability",
                         par_name = NULL, ylim2 = NULL) {
  o <- .layer_style(list(...), list(col = col, lty = 1, lwd = if (gg) .55 else 1),
                    c("col", "lty", "lwd"))
  col <- o$col
  if (!is.null(par_name)) xlab <- par_name
  if (!is.null(ylim2)) p <- .shared_scale(p, ylim, ylim2)
  xy <- if (trace) p$values else p$curves
  points <- p$spikes
  dual <- (!is.null(points) || !is.null(p$prior$spikes)) && (!is.null(xy) || !is.null(p$prior$curves))
  if (is.null(col)) col <- if (length(p$labels) == 1L) "#3173A2" else
    grDevices::hcl.colors(length(p$labels), "Dark 3")
  .plot_require(length(col) %in% c(1L, length(p$labels)), "Supply one colour or one per series.")
  colours <- stats::setNames(rep_len(col, length(p$labels)), p$labels)
  prior_colour <- if (is.null(p$levels)) "grey55" else col
  prior <- .layer_style(dots_prior, list(col = prior_colour, lty = 2, lwd = o$lwd),
                        c("col", "lty", "lwd"))
  if (is.null(xlim)) xlim <- range(xy$x, points$x, p$prior$curves$x, p$prior$spikes$x)
  if (is.null(ylim)) ylim <- if (trace) {
    if (p$statistic != "value") c(0, 1) else range(xy$y)
  } else c(0, max(1.05 * c(xy$y, points$y, p$prior$curves$y, p$prior$spikes$y)))
  if (dual && is.null(ylim2) && ylim[1L] == 0) {
    p <- .shared_scale(p, ylim, c(0, 1))
    points <- p$spikes
  }
  if (gg) {
    .data <- NULL
    chart <- ggplot2::ggplot() +
      ggplot2::scale_colour_manual(values = colours, breaks = p$labels, name = legend_title) +
      ggplot2::labs(title = main, x = xlab, y = ylab) +
      ggplot2::coord_cartesian(xlim = xlim, ylim = ylim) +
      ggplot2::theme_minimal() +
      ggplot2::theme(legend.position = if (legend) "bottom" else "none")
    if (!is.null(p$prior)) chart <- chart + .series_layers(p$prior, TRUE, prior$col, prior$lty, prior$lwd)
    if (!is.null(xy)) {
      map <- ggplot2::aes(x = .data$x, y = .data$y, group = .data$group, colour = .data$group)
      chart <- chart + if (trace && !anyDuplicated(xy$group)) {
        ggplot2::geom_point(data = xy, mapping = map)
      } else ggplot2::geom_line(data = xy, mapping = map, linewidth = o$lwd, linetype = o$lty)
    }
    if (!is.null(points)) {
      chart <- chart + ggplot2::geom_segment(data = points,
        mapping = ggplot2::aes(x = .data$x, xend = .data$x, y = 0, yend = .data$y, colour = .data$group),
        arrow = grid::arrow(length = grid::unit(2, "mm")), linewidth = o$lwd, linetype = o$lty)
    }
    if (dual) chart <- chart + ggplot2::scale_y_continuous(
      sec.axis = ggplot2::sec_axis(~ . / p$ratio, name = ylab2))
    return(chart)
  }
  graphics::plot(xlim, ylim, type = "n", main = main, xlab = xlab, ylab = ylab,
                 yaxs = if (dual) "i" else "r")
  if (!is.null(p$prior)) .series_layers(p$prior, FALSE, prior$col, prior$lty, prior$lwd)
  if (!is.null(xy)) {
    for (group in unique(xy$group)) {
      i <- which(xy$group == group)
      graphics::lines(xy$x[i], xy$y[i], col = colours[group], lwd = o$lwd, lty = o$lty, type = if (length(i) == 1L) "p" else "l")
    }
  }
  if (!is.null(points)) {
    graphics::arrows(points$x, 0, points$x, points$y, col = colours[points$group], length = .08, lty = o$lty, lwd = o$lwd)
  }
  if (dual) {
    ticks <- pretty(ylim / p$ratio)
    graphics::axis(4, at = ticks * p$ratio, labels = ticks, mgp = c(2, .5, 0), cex.axis = .85)
    graphics::mtext(ylab2, side = 4, line = 1.25, cex = .85)
  }
  if (legend) graphics::legend("topright", legend = p$labels, col = colours, lty = o$lty,
                               lwd = o$lwd, title = legend_title, bty = "n")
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
    if (plot_type == "ggplot") return(panels)
    return(invisible(panels))
  }
  if (data$kind %in% c("zplot", "zplot_hist", "zplot_lines")) {
    return(.chart_draw(data$kind, data$payload, plot_type, main, xlab, ylab, col, legend,
                       xlim, ylim, list(add = add, ...)))
  }
  if (add) {
    .plot_require(data$kind %in% c("posterior", "prior", "marginal_means") &&
                  !isTRUE(data$payload$individual), "Only a single coefficient display can be overlaid.")
    .plot_require(is.null(main) && is.null(xlab) && is.null(ylab) && is.null(xlim) &&
                  (is.null(legend) || identical(legend, FALSE)),
                  "Apply titles, labels, horizontal limits and legends to the main plot.")
    if (data$kind == "prior" && !is.null(data$payload$line)) {
      return(.draw_bias_panel(data$payload, !identical(data$payload$curve_type,"pet_peese"),
                              plot_type=="ggplot", col, NULL, NULL, NULL, NULL, ylim, ..., overlay=TRUE))
    }
    return(.overlay_series(data, plot_type, col = .chart_or(col, "black"), ylim = ylim, ...))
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
    if (gg) return(charts)
    return(invisible(NULL))
  }
  if (isTRUE(p$individual)) {
    .plot_require(is.null(col) || length(col) %in% c(1L, length(p$levels)), "Supply one colour or one per level.")
    charts <- lapply(seq_along(p$levels), function(i) {
      selected <- data
      selected$payload <- .density_subset(p, i)
      selected$payload$individual <- FALSE
      draw_plot(selected, plot_type, ..., main = .chart_or(main, p$levels[i]), xlab = xlab, ylab = ylab,
                col = if (length(col) > 1L) col[i] else col, legend = legend, xlim = xlim, ylim = ylim)
    })
    if (gg) return(setNames(charts, p$levels))
    return(invisible(NULL))
  }
  if (data$kind %in% c("weightfunction", "pet_peese")) {
    .plot_require(is.null(legend), "Bias plots have no legend option.")
    return(.draw_bias_panel(p, data$kind == "weightfunction", gg, col, main, xlab, ylab, xlim, ylim, ...))
  }
  models <- data$kind == "models"
  trace <- data$kind == "diagnostic"
  if (is.null(legend)) legend <- !models && length(p$labels) > 1L
  .plot_flag(legend, "legend")
  if (models) {
    .plot_require(is.null(xlim) && is.null(ylim), "The model panel has fixed limits.")
    if (is.null(xlab)) xlab <- "Posterior probability"
    return(.draw_models(p, gg, legend, col, main, xlab, ylab, ...))
  }
  if (is.null(xlab)) xlab <- if (trace) {
    switch(p$type, density = data$parameter, autocorrelation = "Lag", "Iteration")
  } else data$parameter
  if (is.null(ylab)) ylab <- if (trace) {
    switch(p$type, density = "Density", autocorrelation = "Autocorrelation",
           switch(p$statistic, inclusion = "Inclusion probability", component = "Component probability",
                  switching = "Fraction switching", data$parameter))
  } else if (is.null(p$curves) && is.null(p$prior$curves)) "Probability" else "Density"
  .draw_series(p, trace, gg, legend, col, main, xlab, ylab, xlim, ylim, ...)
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
  data <- prepare_plot(x, "posterior", parameter, conditional = conditional, component = component,
                       output_measure = output_measure, transform = transform,
                       level = level, individual = individual, parameter_mods = parameter_mods, parameter_scale = parameter_scale,
                       standardized_coefficients = standardized_coefficients,
                       prior = prior, density_method = match.arg(density_method), density_control = density_control)
  .plot_output(data, plot_type, ..., dots_prior = dots_prior)
}

plot.marginal_means.brma <- function(x, parameter, type = NULL, prior = FALSE, plot_type = "base",
                                     dots_prior = NULL, output_measure = NULL, transform = NULL,
                                     density_method = NULL, density_control = NULL, add = FALSE, ...) {
  .analysis(x)
  if (missing(parameter)) parameter <- x$terms[1L]
  .plot_flag(add, "add")
  data <- prepare_plot(x, "marginal_means", parameter, type = type,
                       output_measure = output_measure, transform = transform,
                       prior = prior, density_method = density_method, density_control = density_control)
  .plot_output(data, plot_type, ..., add = add, dots_prior = dots_prior)
}

plot_models.brma <- function(x, parameter = NULL, ..., predictor_view = "levels",
                             decreasing = TRUE, plot_type = "base") {
  data <- prepare_plot(x, "models", parameter, predictor_view = predictor_view, decreasing = decreasing)
  .plot_output(data, plot_type, ...)
}

plot_diagnostic.brma <- function(x, parameter = NULL, parameter_mods = NULL, parameter_scale = NULL,
                                 type, plot_type = "base", lags = 30, component = "auto", ...,
                                 statistic = "value", batch_size = NULL) {
  .analysis(x)
  if (missing(type)) .invalid("Supply a diagnostic type.")
  render <- function(..., individual = NULL) {
    data <- prepare_plot(x, "diagnostic", parameter, type = type, statistic = statistic,
                         component = component, parameter_mods = parameter_mods, parameter_scale = parameter_scale,
                         batch_size = batch_size, lags = lags, individual = individual)
    .plot_output(data, plot_type, ...)
  }
  render(...)
}

# Two independent prior coordinates sampled on a deterministic rank-one
# lattice. Each marginal uses all 10,000 midpoint probabilities. Inactive
# PET and PEESE branches share the intercept and have zero slope.
.bias_prior_curve <- function(fit, x, transform, shift_only = FALSE, conditional = FALSE) {
  n <- 10000L
  index <- seq_len(n) - 1L
  u <- (index + .5) / n
  v <- ((6181L * index) %% n + .5) / n
  if (!shift_only) components <- .coordinate_prior(fit, "mu_intercept")
  prior_sample <- function(p, mass, laws) {
    edges <- c(0, cumsum(mass / sum(mass)))
    branch <- findInterval(p, edges)
    values <- numeric(n)
    for (j in seq_along(laws)) {
      rows <- which(branch == j)
      if (!length(rows) || is.null(laws[[j]])) next
      q <- (p[rows] - edges[j]) / (edges[j + 1L] - edges[j])
      values[rows] <- BayesTools::bt_quantile(laws[[j]], q)
    }
    list(value = values, branch = branch)
  }
  location <- if (shift_only) list(value = 0) else
    prior_sample(u, vapply(components, function(x) x$mass, 0), lapply(components, "[[", "law"))
  keep <- if (conditional) which(fit$bias$kind %in% c("PET","PEESE")) else seq_along(fit$bias$kind)
  slope <- prior_sample(v, fit$bias$prior[keep], lapply(fit$bias$branches[keep], function(b) {
    if (b$kind %in% c("PET","PEESE")) b$law
  }))
  mechanism <- fit$bias$kind[keep[slope$branch]]
  pet <- fit$bias$sign * slope$value * (mechanism == "PET")
  peese <- fit$bias$sign * slope$value * (mechanism == "PEESE")
  band <- vapply(x, function(se) {
    z <- location$value + se * pet + se^2 * peese
    stats::quantile(z, c(.025, .5, .975), type = 1L, names = FALSE)
  }, numeric(3L))
  if (!is.null(transform)) band <- exp(band)
  .plot_require(all(is.finite(band)), "Prior intervals exceed the displayed range.")
  out <- list(line = data.frame(x = x, low = band[1L, ], y = band[2L, ], high = band[3L, ]))
  if (shift_only) out$curve_type <- "pet_peese"
  out
}

.bias_panel <- function(fit, weights, options) {
  .plot_flag(options$prior, "prior")
  .plot_flag(options$show_data, "show_data")
  bias <- fit$bias
  accepted <- if (weights) "selection" else c("PET", "PEESE")
  if (!any(bias$kind %in% accepted)) {
    .plot_error("The requested bias component is absent from the model.", "RoBMA_unsupported_plot")
  }
  draws <- fit$draws
  observed <- NULL
  if (weights) {
    .plot_flag(options$rescale_p_values, "rescale_p_values")
    local <- !fit$averaged && length(bias$branches) == 1L
    two <- local && identical(bias$branches[[1L]]$side, "two-sided")
    cuts <- if (two) c(0, bias$branches[[1L]]$steps, 1) else bias$cuts
    ticks <- if (options$rescale_p_values) seq(0, 1, length.out = length(cuts)) else cuts
    columns <- paste0("omega[", seq_len(length(cuts) - 1L), "]")
    .plot_require(all(columns %in% colnames(draws)) && all(diff(cuts) > 0),
                  "The fitted weights do not match the declared bins.")
    omega <- draws[, columns, drop = FALSE]
    limits <- apply(omega, 2L, stats::quantile, probs = c(.025, .975), type = 7L)
    bins <- cbind(low = limits[1L, ], y = colMeans(omega), high = limits[2L, ])
    # The repeated boundaries give a vertical jump at every cut.
    line <- data.frame(x = as.vector(rbind(ticks[-length(ticks)], ticks[-1L])),
                       bins[rep(seq_len(nrow(bins)), each = 2L), , drop = FALSE], row.names = NULL)
    if (options$show_data) {
      z <- fit$y / fit$se
      p <- if (two) 2 * stats::pnorm(-abs(z)) else stats::pnorm(-bias$sign * z)
      observed <- data.frame(p = p, x = stats::approx(cuts, ticks, xout = p)$y)
    }
    return(list(line = line, studies = observed, cuts = cuts, ticks = ticks,
                side = if (two) "two-sided" else "one-sided"))
  }

  .plot_require(!fit$has_mods, "A PET-PEESE plot requires a model without moderators.")
  .plot_require(is.numeric(options$xlim) && length(options$xlim) == 2L &&
                all(is.finite(options$xlim)) && options$xlim[1L] >= 0 && diff(options$xlim) > 0,
                "Use two increasing nonnegative standard errors for xlim.")
  transform <- options$transformation
  if (!is.null(transform)) .plot_choice(transform, "exp", "transformation")
  scale <- if (is.null(transform)) identity else exp
  # Each draw contributes its own line. The inactive bias coefficients are
  # already zero in the fitted coordinates. Compute the order-statistic
  # weights once for all grid points.
  n <- nrow(draws)
  fractions <- seq.int(0L, n) / n
  hd <- vapply(c(.025, .5, .975), function(q) {
    diff(stats::pbeta(fractions, (n + 1) * q, (n + 1) * (1 - q)))
  }, numeric(n))
  hd <- matrix(hd, nrow = n)
  coefficient <- function(name) {
    if (name %in% bias$kind) bias$sign * draws[, name] else 0
  }
  intercept <- draws[, "mu_intercept"]
  pet <- coefficient("PET")
  peese <- coefficient("PEESE")
  x <- seq(options$xlim[1L], options$xlim[2L], length.out = 1000L)
  bands <- vapply(x, function(se) {
    y <- scale(intercept + se * pet + se^2 * peese)
    .plot_require(all(is.finite(y)), "The requested PET-PEESE scale is not finite.")
    ordered <- sort(y)
    center <- ordered[ceiling(n / 2)]
    as.numeric(center + crossprod(ordered - center, hd))
  }, numeric(3L))
  if (options$show_data) observed <- data.frame(yi = scale(fit$y), sei = fit$se)
  list(line = data.frame(x = x, low = bands[1L, ], y = bands[2L, ], high = bands[3L, ]),
       studies = observed, transformation = transform,
       prior = if (options$prior) .bias_prior_curve(fit, x, transform))
}

.draw_bias_panel <- function(p, weights, gg, col, main, xlab, ylab, xlim, ylim, ...,
                             dots_data = NULL, dots_prior = NULL, pch = 16, bg = NULL, cex = 1, size = 1.8, overlay = FALSE) {
  .data <- NULL
  line <- p$line
  studies <- p$studies
  base <- list(col = .chart_or(col, "#245A87"), lty = 1, lwd = if (gg) .7 else 2, alpha = .18)
  style <- .layer_style(list(...), base)
  prior <- .layer_style(dots_prior, list(col = "grey50", lty = 2, lwd = if (gg) .6 else 1, alpha = .18))
  rug <- .layer_style(dots_data, list(col = "grey25", lty = 1, lwd = if (gg) .45 else 1, alpha = 1),
                      c("col", "lwd", "lty", "alpha", "side", "rug_side"))
  .plot_require(length(style$col) == 1L && length(prior$col) == 1L, "Choose one line colour per layer.")
  side <- .chart_or(rug$rug_side, .chart_or(rug$side, "bottom"))
  .plot_choice(side, c("bottom", "top"), "rug side")
  if (is.null(xlab)) xlab <- if (weights) "p-value" else "Standard error"
  if (is.null(ylab)) ylab <- if (weights) "Weight" else if (is.null(p$transformation)) {
    "Effect size"
  } else "Exponentiated effect size"
  if (is.null(xlim)) xlim <- range(line$x)
  if (is.null(ylim)) {
    values <- c(line$low, line$high, line$y, p$prior$line$low, p$prior$line$high, p$prior$line$y,
                studies$yi, if (weights) 0)
    ylim <- range(values[is.finite(values)])
  }
  layer <- function(tab, style) {
    fill <- .chart_or(style$col.fill, grDevices::adjustcolor(style$col, alpha.f = style$alpha))
    if (gg) return(list(
      ggplot2::geom_ribbon(data = tab, ggplot2::aes(x = .data$x, ymin = .data$low, ymax = .data$high),
                           fill = fill),
      ggplot2::geom_path(data = tab, ggplot2::aes(x = .data$x, y = .data$y), colour = style$col,
                         linetype = style$lty, linewidth = style$lwd)))
    graphics::polygon(c(tab$x, rev(tab$x)), c(tab$low, rev(tab$high)), col = fill, border = NA)
    graphics::lines(tab$x, tab$y, col = style$col, lwd = style$lwd, lty = style$lty)
  }
  if (overlay) {
    rendered <- layer(line, style)
    if (gg) return(rendered)
    return(invisible(NULL))
  }
  if (gg) {
    chart <- ggplot2::ggplot(line)
    if (!is.null(p$prior)) chart <- chart + layer(p$prior$line, prior)
    chart <- chart + layer(line, style) +
      ggplot2::coord_cartesian(xlim = xlim, ylim = ylim) +
      ggplot2::labs(x = xlab, y = ylab, title = main) + ggplot2::theme_minimal()
    if (weights) chart <- chart + ggplot2::scale_x_continuous(breaks = p$ticks, labels = p$cuts)
    if (!is.null(studies)) chart <- chart + if (weights) {
      ggplot2::geom_rug(data = studies, mapping = ggplot2::aes(x = .data$x),
                        sides = if (side == "top") "t" else "b", colour = rug$col,
                        linewidth = rug$lwd, alpha = rug$alpha, linetype = rug$lty)
    } else ggplot2::geom_point(data = studies, mapping = ggplot2::aes(x = .data$sei, y = .data$yi),
                               shape = pch, colour = rug$col, fill = .chart_or(bg, NA), size = size)
    return(chart)
  }
  graphics::plot(xlim, ylim, type = "n", main = main, xlab = xlab, ylab = ylab,
                 xaxt = if (weights) "n" else "s")
  if (!is.null(p$prior)) layer(p$prior$line, prior)
  layer(line, style)
  if (weights) graphics::axis(1, at = p$ticks, labels = p$cuts)
  if (!is.null(studies)) {
    if (weights) {
      graphics::rug(studies$x, side = if (side == "top") 3 else 1,
                    col = grDevices::adjustcolor(rug$col, alpha.f = rug$alpha), lty = rug$lty, lwd = rug$lwd)
    } else graphics::points(studies$sei, studies$yi, pch = pch, col = rug$col, bg = bg, cex = cex)
  }
  invisible(NULL)
}

plot_weightfunction <- function(x, ...) UseMethod("plot_weightfunction")
plot_pet_peese <- function(x, ...) UseMethod("plot_pet_peese")

plot_weightfunction.brma <- function(x, rescale_p_values = TRUE, prior = FALSE, plot_type = "base",
                                    show_data = TRUE, dots_data = NULL, dots_prior = NULL, ...) {
  .analysis(x)
  data <- prepare_plot(x, "weightfunction", rescale_p_values = rescale_p_values,
                       prior = prior, show_data = show_data)
  .plot_output(data, plot_type, ..., dots_data = dots_data, dots_prior = dots_prior)
}

plot_pet_peese.brma <- function(x, show_data = TRUE, prior = FALSE, plot_type = "base",
                                dots_prior = NULL, ...) {
  .analysis(x)
  .regression_plot(x, show_data, prior, plot_type, ..., dots_prior = dots_prior)
}

.regression_plot <- function(x, show_data, prior, plot_type, ..., transformation = NULL, xlim = c(0, 1)) {
  data <- prepare_plot(x, "pet_peese", show_data = show_data, prior = prior,
                       transformation = transformation, xlim = xlim)
  .plot_output(data, plot_type, ...)
}

.overlay_prior <- function(p, prior) {
  .validate_prior_panel(prior)
  .plot_require(!is.null(prior$curves) || !is.null(prior$spikes),
                "A prior overlay requires a coefficient distribution.")
  peaks <- c(p$curves$y, prior$curves$y)
  atoms <- c(p$spikes$mass, prior$spikes$mass)
  ratio <- if (length(peaks) && length(atoms)) max(peaks) / max(atoms) else 1
  p$ratio <- prior$ratio <- ratio
  if (!is.null(p$spikes)) p$spikes$y <- p$spikes$mass * ratio
  if (!is.null(prior$spikes)) prior$spikes$y <- prior$spikes$mass * ratio
  p$prior <- prior
  p
}

.series_layers <- function(p, gg, col, lty = 1, lwd = 1) {
  if (length(col) > 1L) {
    .plot_require(length(col) == length(p$labels), "Supply one prior colour or one per series.")
    layers <- lapply(seq_along(col), function(i) .series_layers(.density_subset(p, i), gg, col[i], lty, lwd))
    if (gg) return(do.call(c, layers))
    return(invisible(NULL))
  }
  xy <- p$curves
  pt <- p$spikes
  if (gg) {
    .data <- NULL
    line <- if (!is.null(xy)) ggplot2::geom_line(data = xy, mapping = ggplot2::aes(
      x = .data$x, y = .data$y, group = .data$group), colour = col, linetype = lty,
      linewidth = lwd, inherit.aes = FALSE)
    dots <- if (!is.null(pt)) ggplot2::geom_segment(data = pt, mapping = ggplot2::aes(
      x = .data$x, xend = .data$x, yend = .data$y), y = 0, colour = col, linetype = lty,
      linewidth = lwd, inherit.aes = FALSE, arrow = grid::arrow(length = grid::unit(2, "mm")))
    return(Filter(Negate(is.null), list(line, dots)))
  }
  for (label in unique(xy$group)) {
    i <- xy$group == label
    graphics::lines(xy$x[i], xy$y[i], col = col, lty = lty, lwd = lwd)
  }
  if (!is.null(pt)) graphics::arrows(pt$x, 0, pt$x, pt$y, col = col, lty = lty, lwd = lwd, length = .08)
  invisible(NULL)
}

.overlay_series <- function(record, plot_type = "base", col = "black", lty = 1, lwd = 1, ...,
                            ylim = NULL, ylim2 = NULL, dots_prior = NULL) {
  style <- .layer_style(list(...), list(col = col, lty = lty, lwd = lwd), c("col", "lty", "lwd"))
  default <- if (record$kind == "prior") style else list(col = "grey55", lty = 2, lwd = 1)
  prior <- .layer_style(dots_prior, default, c("col","lty","lwd"))
  if (record$kind == "prior") style <- prior
  .plot_choice(plot_type, c("base","ggplot"), "plot_type")
  p <- record$payload
  .plot_require(!is.null(p$spikes) || !is.null(p$curves), "Select a coefficient distribution to overlay.")
  mixed <- (!is.null(p$spikes) || !is.null(p$prior$spikes)) &&
    (!is.null(p$curves) || !is.null(p$prior$curves))
  if (mixed || !is.null(ylim2)) p <- .shared_scale(p, ylim, ylim2)
  gg <- plot_type == "ggplot"
  before <- if (!is.null(p$prior)) .series_layers(p$prior, gg, prior$col, prior$lty, prior$lwd)
  after <- .series_layers(p, gg, style$col, style$lty, style$lwd)
  if (gg) return(c(before, after))
  invisible(NULL)
}

.live_overlay <- function(record, plot_type = "base", ..., ylim = NULL, ylim2 = NULL, as_data = FALSE) {
  .plot_flag(as_data, "as_data")
  if (as_data) return(record$payload)
  # For base graphics the current coordinate system identifies the visible
  # density limits. A custom secondary axis must be supplied explicitly.
  p <- record$payload
  mixed <- (!is.null(p$spikes) || !is.null(p$prior$spikes)) &&
    (!is.null(p$curves) || !is.null(p$prior$curves))
  if (plot_type == "base" && mixed && is.null(ylim2)) {
    .plot_require(grDevices::dev.cur() > 1L, "Draw a distribution before overlaying a density.")
    if (is.null(ylim)) ylim <- graphics::par("usr")[3:4]
    ylim2 <- c(0, 1)
  }
  draw_plot(record, plot_type, ..., ylim = ylim, ylim2 = ylim2, add = TRUE)
}

.line_record <- function(object, parameter = NULL, prior = FALSE, type = NULL,
                         conditional = FALSE, standardized_coefficients = FALSE,
                         parameter_mods = NULL, parameter_scale = NULL, component = "auto",
                         output_measure = NULL, transform = NULL, level = NULL,
                         density_method = NULL, density_control = NULL) {
  fit <- .analysis(object)
  .plot_flag(prior, "prior")
  .plot_flag(standardized_coefficients, "standardized_coefficients")
  .plot_flag(conditional, "conditional")
  marginal <- inherits(object, "marginal_means.brma")
  if (marginal) {
    .plot_require(!conditional && !standardized_coefficients && is.null(parameter_mods) &&
                  is.null(parameter_scale) && component == "auto" && is.null(level),
                  "For marginal lines select the term and type.")
    parameter <- .chart_or(parameter, object$terms[1L])
    if (!prior) {
      return(prepare_plot(object, "marginal_means", parameter, type = type,
        output_measure = output_measure, transform = transform, density_method = density_method,
        density_control = density_control))
    }
    selected <- .chart_or(type, object$type)
    .plot_choice(selected, c("averaged","conditional"), "type")
    conditional <- selected == "conditional"
  } else {
    .plot_require(is.null(type), "Use conditional for fitted-model lines.")
    if (!prior) {
      return(prepare_plot(object, "posterior", parameter, conditional = conditional, level = level,
        output_measure = output_measure, transform = transform, component = component,
        parameter_mods = parameter_mods, parameter_scale = parameter_scale,
        standardized_coefficients = standardized_coefficients,
        density_method = .chart_or(density_method, "KDE"), density_control = density_control))
    }
    if (!is.null(parameter) && is.null(parameter_mods) && is.null(parameter_scale)) {
      selected <- .plot_cell(fit, parameter, component)
      .plot_require(is.null(level) || is.null(selected$level), "Specify a factor level only once.")
      level <- .chart_or(level, selected$level)
      parameter <- selected$term
    } else parameter <- .plot_selector(fit, parameter, parameter_mods, parameter_scale, component)
  }
  .plot_require(is.null(density_method) && is.null(density_control),
                "Choose a posterior density estimator only for posterior overlays.")
  panel <- .plot_prior_overlay(object, parameter, conditional, standardized_coefficients)
  if (!marginal) panel <- .factor_series(panel, fit, parameter, level, FALSE)
  panel <- .transform_posterior(panel, object, parameter, output_measure, transform)
  .plot_record(fit$source, "prior", parameter, panel)
}

lines.brma <- function(x, parameter = NULL, parameter_mods = NULL, parameter_scale = NULL, prior = FALSE,
                       standardized_coefficients = FALSE, conditional = FALSE, output_measure = NULL,
                       transform = NULL, plot_type = "base", dots_prior = NULL,
                       density_method = c("KDE","qCMDE","IWMDE"), density_control = NULL,
                       component = "auto", ..., level = NULL) {
  record <- .line_record(x, parameter, prior, conditional = conditional,
    parameter_mods = parameter_mods, parameter_scale = parameter_scale, component = component,
    standardized_coefficients = standardized_coefficients, output_measure = output_measure,
    transform = transform, level = level,
    density_method = if (!missing(density_method)) match.arg(density_method), density_control = density_control)
  .live_overlay(record, plot_type, ..., dots_prior = dots_prior)
}

lines.marginal_means.brma <- function(x, parameter, prior = FALSE, ...) {
  .marginal_overlay(x, if (!missing(parameter)) parameter, prior, ...)
}

.marginal_overlay <- function(x, parameter, prior, ..., type = NULL, output_measure = NULL,
                              transform = NULL, density_method = NULL, density_control = NULL) {
  record <- .line_record(x, parameter, prior, type = type, output_measure = output_measure,
                         transform = transform, density_method = density_method, density_control = density_control)
  .live_overlay(record, ...)
}

plot_diagnostic_trace <- function(x, ...) UseMethod("plot_diagnostic_trace")
plot_diagnostic_density <- function(x, ...) UseMethod("plot_diagnostic_density")
plot_diagnostic_autocorrelation <- function(x, ...) UseMethod("plot_diagnostic_autocorrelation")

plot_diagnostic_trace.brma <- function(x, parameter = NULL, parameter_mods = NULL, parameter_scale = NULL,
                                       type = "trace", plot_type = "base", lags = 30, component = "auto", ...,
                                       statistic = "value", batch_size = NULL) {
  plot_diagnostic(x, parameter, parameter_mods, parameter_scale, type, plot_type, lags, component, ...,
                  statistic = statistic, batch_size = batch_size)
}

plot_diagnostic_density.brma <- function(x, parameter = NULL, parameter_mods = NULL, parameter_scale = NULL,
                                         type = "density", plot_type = "base", lags = 30, component = "auto", ...) {
  plot_diagnostic(x, parameter, parameter_mods, parameter_scale, type, plot_type, lags, component, ...)
}

plot_diagnostic_autocorrelation.brma <- function(x, parameter = NULL, parameter_mods = NULL,
                                                 parameter_scale = NULL, type = "autocorrelation",
                                                 plot_type = "base", lags = 30, component = "auto", ...) {
  plot_diagnostic(x, parameter, parameter_mods, parameter_scale, type, plot_type, lags, component, ...)
}

plot_models.default <- function(x, ...) .unsupported("Model probabilities for this object")
plot_models.RoBMA <- function(x, parameter = NULL, component = "auto", predictor_view = "levels",
                              component_view = "inclusion", group_labels = FALSE, labels = NULL,
                              decreasing = TRUE, separator_probability, model_ticks = TRUE,
                              col = NULL, col_bias = NULL, legend = FALSE, legend_position = "bottom",
                              plot_type = "base", ...) {
  .analysis(x)
  if (missing(separator_probability)) separator_probability <- NULL
  panel <- prepare_plot(x, "models", parameter, component = component, component_view = component_view,
                        predictor_view = predictor_view, decreasing = decreasing, labels = labels)
  .plot_output(panel, plot_type, ..., legend = legend, col = col, group_labels = group_labels,
            separator_probability = separator_probability, model_ticks = model_ticks,
            col_bias = col_bias, legend_position = legend_position)
}
