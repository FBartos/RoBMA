# Prior plots and prints of the random-effect quantities of fitted objects:
# plot_prior() and print_prior() of selectors such as 'tau', 'tau_total',
# 'tau2' or 'tau2_prop(study)'.

# The selected prior of a random-effect catalog entry of a fitted object, from
# the persisted provenance of the quantity (never from posterior draws). A
# quantity that is exactly one declared prior under the identity transform
# selects that prior. Any other quantity selects the prior law BayesTools
# derives from the declared priors, parameter_prior_density(), which
# plot(prior = TRUE) overlays too, with the derivation of the quantity from
# its declared source priors. 'standardized_coefficients' selects the fitted
# (TRUE) or the original predictor scale of that law.
.select_plot_prior_random <- function(object, entry,
                                      standardized_coefficients = TRUE) {

  fit <- object[["fit"]]
  selection <- .brma_random_parameter_scale_selection(
    object, entry[["selection"]], standardized_coefficients
  )
  quantities <- selection[["quantities"]]
  provenance <- .brma_random_parameter_design_spec(
    object,
    as.list(.brma_random_parameter_specs(quantities)[1L, , drop = FALSE])
  )
  spec <- provenance[["spec"]]

  selected <- list(
    prior             = BayesTools::parameter_declared_prior(fit, selection),
    label             = spec[["label"]],
    source            = entry[["source"]],
    term              = entry[["term"]],
    formula_parameter = entry[["formula_parameter"]]
  )
  if (!is.null(selected[["prior"]])) {
    return(selected)
  }

  law <- BayesTools::parameter_prior_density(fit, selection)
  if (is.null(law)) {
    reason <- paste0(
      "The prior of the random-effect quantity '", spec[["label"]],
      "' is unavailable: the fitted model declares no prior density for it."
    )
    if (!standardized_coefficients && length(attr(fit, "formula_scale", exact = TRUE)) > 0L) {
      reason <- paste0(
        reason, " Its prior on the fitted scale may be available with ",
        "'standardized_coefficients = TRUE'."
      )
    }
    BayesTools::hypothesis_stop(reason, "target")
  }

  selected[["prior"]]      <- law
  selected[["derivation"]] <- .brma_random_prior_derivation(
    object, spec, provenance, selection
  )

  return(selected)
}


# The derivation of a random-effect quantity from its declared source priors:
# the header line (the quantity as a function of the declared priors, in the
# notation of print_prior(object, "random")) and the named source priors it
# refers to. A quantity whose derivation is not described here is derived from
# the random-effect specification as a whole.
.brma_random_prior_derivation <- function(object, spec, provenance, selection) {

  fit        <- object[["fit"]]
  prior_list <- attr(fit, "prior_list", exact = TRUE)
  label      <- spec[["label"]]
  quantity   <- spec[["quantity"]]

  # An original-scale SD (variance) that is c times the fitted SD (c^2 times
  # the fitted variance), as its catalog key declares it, is written as c
  # times the fitted derivation; scale 1 changes nothing.
  rescale  <- .brma_random_parameter_rescaled_scale(spec)
  rescaled <- isTRUE(rescale != 1)

  allocation <- provenance[["allocation_definition"]]
  factors    <- NULL
  # The allocation factors of an allocation-derived SD, and of an SD of a
  # gate-only allocation (the scale prior times its gates), which the key
  # does not declare allocation-derived, on either predictor scale.
  term <- provenance[["term"]]
  if (is.null(allocation) && quantity %in% c("sd", "var") && !is.null(term) &&
      .marginalized_random_effect_has_allocation(term)) {
    allocations <- term[["sd_binding"]][["allocations"]]
    gate_only   <- all(vapply(allocations, function(allocation) {
      isTRUE(allocation[["gate_only"]])
    }, logical(1)))
    if (isTRUE(spec[["allocation_derived"]]) || gate_only) {
      allocation <- allocations[[1L]]
      column     <- .brma_random_parameter_component_column(term, spec)
      factors <- .marginalized_random_effect_allocation_factors(term, column = column)
    }
  }
  chain    <- .brma_random_allocation_chain(
    attr(fit, "formula_design", exact = TRUE), spec, allocation
  )
  symbols  <- .brma_random_allocation_symbols(chain)
  root     <- .brma_random_allocation_root_symbol(chain)
  product  <- function(factors) .brma_random_allocation_terms(factors, symbols)
  square   <- function(expression) paste0("(", expression, ")^2")

  # the declared priors that the expression refers to
  sd_source  <- FALSE
  weights    <- character()
  indicators <- character()
  sources    <- list()
  refer_factors <- function(factors) {
    weights    <<- c(weights, unlist(lapply(factors, `[[`, "weight_name")))
    indicators <<- c(indicators, unlist(lapply(factors, `[[`, "inclusion_name")))
  }
  refer_allocation <- function(allocation, gates = TRUE) {
    weights <<- c(weights, allocation[["weight_name"]])
    if (gates) {
      indicators <<- c(indicators, unlist(lapply(
        allocation[["inclusion"]], `[[`, "indicator_name"
      )))
    }
  }

  expression <- NULL
  transform <- spec[["source_transform"]]
  if (!isTRUE(spec[["allocation_derived"]]) &&
      identical(spec[["source_type"]], "one_to_one_transform") &&
      transform %in% c("square", "random_sd", "random_var")) {
    # A declared fitted SD, possibly rescaled to original predictor units.
    sd_parts <- selection[["quantities"]][["label_parts"]][[1L]]
    sd_quantity <- sd_parts[["random"]][["quantity"]]
    mapped <- c(var = "sd", var_total = "sd_total", var_common = "sd_common")
    if (sd_quantity %in% names(mapped)) {
      sd_parts[["random"]][["quantity"]] <- unname(mapped[[sd_quantity]])
    }
    sd_label <- BayesTools::parameter_labels(
      .brma_random_parameter_io_parts(list(sd_parts)), style = "table",
      formula_prefix = FALSE, simplify = TRUE)
    expression <- sd_label
    if (transform %in% c("random_sd", "random_var") && !isTRUE(spec[["source_scale"]] == 1)) {
      sd_label <- paste0(sd_label, " [fitted]")
      expression <- paste(format(spec[["source_scale"]], digits = 8L), "*", sd_label)
    }
    if (transform %in% c("square", "random_var")) {
      expression <- if (grepl("[^A-Za-z0-9_.]", expression)) {
        square(expression)
      } else {
        paste0(expression, "^2")
      }
    }
    sources[[sd_label]] <- BayesTools::parameter_declared_prior(fit, selection, source = TRUE)
  } else if (quantity %in% c("sd", "var") && !is.null(allocation) &&
             !is.null(factors)) {
    # the SD (variance) of a component of a variance allocation
    expression <- paste(c(root, product(factors)), collapse = " * ")
    if (rescaled) {
      expression <- paste(
        format(rescale, digits = 8L), "*", expression, "[fitted]"
      )
    }
    if (identical(quantity, "var")) {
      expression <- square(expression)
    }
    sd_source <- TRUE
    refer_factors(factors)
  } else if (quantity %in% c("sd_total", "var_total", "sd_common", "var_common") &&
             !is.null(allocation)) {
    # the total of an allocation: the SD source times the factors of its
    # parents and the share of its active components; the common SD of a
    # mean-variance allocation: the SD source times the factors of its parents
    gated <- quantity %in% c("sd_total", "var_total") &&
      length(allocation[["inclusion"]]) > 0L
    expression <- paste(c(
      root,
      product(allocation[["parent_factors"]]),
      if (gated) {
        paste0(
          "sqrt(sum of I_c * ", symbols[["weight"]](allocation[["weight_name"]]),
          "[c] over the components c)"
        )
      }
    ), collapse = " * ")
    if (quantity %in% c("var_total", "var_common")) {
      expression <- square(expression)
    }
    sd_source <- TRUE
    refer_factors(allocation[["parent_factors"]])
    if (gated) {
      refer_allocation(allocation)
    }
  } else if (identical(quantity, "var_prop") && !is.null(allocation) &&
             is.character(allocation[["weight_name"]])) {
    # the share of a component of the variance of its allocation
    index  <- spec[["allocation_index"]]
    weight <- symbols[["weight"]](allocation[["weight_name"]])
    gates  <- allocation[["inclusion"]]
    gate   <- Filter(function(gate) {
      identical(as.integer(gate[["index"]]), index)
    }, gates)
    of <- paste0(" of allocation '", allocation[["label"]], "'")
    expression <- if (identical(selection[["quantities"]][["definedness"]], "positive_block_variance")) {
      paste0(weight, "[", index, "], the coefficient variance share", of,
             " given positive block variance")
    } else if (length(gates) == 0L) {
      paste0(weight, "[", index, "], the share of the total variance", of)
    } else {
      paste0(
        if (length(gate) == 1L) paste0("I_", gate[[1L]][["component"]], " * "),
        weight, "[", index, "] / sum of I_c * ", weight,
        "[c] over the components c, the share of the total variance",
        of, " of the active components"
      )
    }
    refer_allocation(allocation)
  } else if (quantity %in% c("sd_mult", "var_mult") && !is.null(allocation) &&
             is.character(allocation[["weight_name"]])) {
    # the multiplier of the SD (variance) of a component of an allocation
    weight <- paste0(
      symbols[["weight"]](allocation[["weight_name"]]), "[",
      spec[["allocation_index"]], "]"
    )
    if (identical(allocation[["scale"]], "mean_variance")) {
      weight <- paste0(as.integer(allocation[["n_targets"]]), " * ", weight)
    }
    expression <- if (identical(quantity, "sd_mult")) {
      paste0("sqrt(", weight, ")")
    } else {
      weight
    }
    refer_allocation(allocation, gates = FALSE)
  }

  add_source <- function(name, prior_name) {
    if (is.character(prior_name) && length(prior_name) == 1L &&
        !is.na(prior_name) && prior_name %in% names(prior_list) &&
        BayesTools::is.prior(prior_list[[prior_name]])) {
      sources[[name]] <<- prior_list[[prior_name]]
    }
  }
  if (sd_source && length(chain) > 0L) {
    add_source(root, chain[[1L]][["source"]][["name"]])
  }
  for (allocation_i in chain) {
    weight_name <- allocation_i[["weight_name"]]
    if (is.character(weight_name) && weight_name %in% weights) {
      add_source(symbols[["weight"]](weight_name), weight_name)
    }
    for (gate in allocation_i[["inclusion"]]) {
      if (gate[["indicator_name"]] %in% indicators) {
        add_source(paste0("p_", gate[["component"]]), gate[["prob_name"]])
      }
    }
  }

  lkj <- quantity %in% c("cor", "cor_total") &&
    identical(provenance[["term"]][["correlation"]][["type"]], "lkj")
  header <- if (lkj) {
    paste0(label, ": prior law derived from the block correlation matrix ",
      "(LKJ shape ", provenance[["term"]][["correlation"]][["eta"]],
      ", dimension ", provenance[["term"]][["n_columns"]], ")")
  } else if (is.null(expression)) {
    paste0(label, ": prior law derived from the declared random-effect priors")
  } else {
    paste0(label, " = ", expression)
  }
  if (!lkj && length(sources) == 0L &&
      inherits(object[["priors"]][["random"]], "prior_random")) {
    sources[["random"]] <- object[["priors"]][["random"]]
  }

  return(list(header = header, sources = sources))
}


# The variance allocation of a random-effect quantity and its ancestors, root
# first (an empty list without an allocation).
.brma_random_allocation_chain <- function(formula_design, spec, allocation) {

  chain <- list()
  visited <- character()
  visit_key <- function(allocation) {
    paste(spec[["formula_parameter"]], allocation[["label"]], sep = "::")
  }
  stop_cycle <- function() {
    stop(structure(list(message = "Random-effect allocation metadata contain a parent cycle.",
      call = NULL, reason = "parent_cycle", allocation_chain = visited),
      class = c("RoBMA_random_allocation_cycle", "RoBMA_random_prior_derivation_error", "error", "condition")))
  }
  while (!is.null(allocation) && length(chain) < 16L) {
    if (visit_key(allocation) %in% visited) {
      stop_cycle()
    }
    visited <- c(visited, visit_key(allocation))
    chain  <- c(list(allocation), chain)
    parent <- allocation[["parent"]][["allocation"]]
    allocation <- if (is.character(parent) && length(parent) == 1L &&
                      !is.na(parent) && nzchar(parent)) {
      resolved <- .brma_random_parameter_design_allocation(
        formula_design,
        list(allocation = parent, formula_parameter = spec[["formula_parameter"]])
      )
      if (is.null(resolved)) {
        stop(structure(list(message = paste0("Random-effect allocation metadata reference unknown parent '",
          parent, "'."), call = NULL, reason = "unknown_parent", allocation_chain = visited),
          class = c("RoBMA_random_allocation_parent_unavailable", "RoBMA_random_prior_derivation_error", "error", "condition")))
      }
      resolved
    }
  }

  if (!is.null(allocation)) {
    if (visit_key(allocation) %in% visited) {
      stop_cycle()
    }
    stop(structure(list(message = paste0("Random-effect allocation prior derivation is unavailable: ",
      "the parent chain exceeds the supported depth of 16 allocations."),
      call = NULL, reason = "unsupported_depth", allocation_chain = visited, supported_depth = 16L),
      class = c("RoBMA_random_allocation_depth_unavailable", "RoBMA_random_prior_derivation_error", "error", "condition")))
  }

  return(chain)
}


# The symbol of the SD source of the root allocation of a chain, as
# print_prior(object, "random") names it: 'sigma_common' for a mean-variance
# root and 'sigma_total' otherwise.
.brma_random_allocation_root_symbol <- function(chain) {

  mean_variance <- length(chain) > 0L &&
    identical(chain[[1L]][["scale"]], "mean_variance")

  if (mean_variance) "sigma_common" else "sigma_total"
}


# The symbols of the weights ('w', or 'w_<allocation>' when several
# allocations have weights) and of the inclusion indicators ('I_<component>')
# of an allocation chain, as print_prior(object, "random") names them.
.brma_random_allocation_symbols <- function(chain) {

  weights <- unique(unlist(lapply(chain, `[[`, "weight_name"), use.names = FALSE))

  list(
    weight    = function(name) {
      if (length(weights) <= 1L) {
        return("w")
      }
      owner <- Filter(function(allocation) {
        identical(allocation[["weight_name"]], name)
      }, chain)
      paste0("w_", owner[[1L]][["label"]])
    },
    indicator = function(name) {
      for (allocation in chain) {
        for (gate in allocation[["inclusion"]]) {
          if (identical(gate[["indicator_name"]], name)) {
            return(paste0("I_", gate[["component"]]))
          }
        }
      }
      "I"
    }
  )
}


# The factors of an allocated SD as the terms of its product: the inclusion
# indicators and the square roots of the (scaled) Dirichlet weights.
.brma_random_allocation_terms <- function(factors, symbols) {

  unlist(lapply(factors, function(factor) {
    gate   <- factor[["inclusion_name"]]
    weight <- factor[["weight_name"]]
    c(
      if (is.character(gate)) symbols[["indicator"]](gate),
      if (is.character(weight)) {
        term <- paste0(
          symbols[["weight"]](weight), "[", as.integer(factor[["index"]]), "]"
        )
        if (identical(factor[["scale"]], "mean_variance")) {
          term <- paste0(as.integer(factor[["n_targets"]]), " * ", term)
        }
        paste0("sqrt(", term, ")")
      }
    )
  }), use.names = FALSE)
}


# Plot the prior law of a random-effect quantity (a prior_linear_density of
# BayesTools::parameter_prior_density()) without a posterior, as the
# declared-prior path does: 'xlim' and 'n_points' select the plotted range and
# grid, 'par_name' the axis label, and the other arguments are graphical
# arguments. Continuous parts are drawn as curves and point masses as arrows
# on the probability axis. The sampling controls of plot() of a prior are
# no-ops for a law and dropped; 'x_seq' and 'x_range_quant' cannot be honored
# and stop.
.plot_prior_density_law <- function(law, plot_type, dots) {

  for (argument in c("x_seq", "x_range_quant")) {
    if (!is.null(dots[[argument]])) {
      stop(
        "The '", argument, "' argument is not available for the prior of a ",
        "derived random-effect quantity; use 'xlim' and 'n_points'.",
        call. = FALSE
      )
    }
  }
  n_points <- if (!is.null(dots[["n_points"]])) dots[["n_points"]] else 1000
  BayesTools::check_int(n_points, "n_points", lower = 2)
  BayesTools::check_real(dots[["xlim"]], "xlim", check_length = 2, allow_NULL = TRUE)

  # as for declared priors, the default range is the pretty range of the
  # support the law is built on
  xlim <- dots[["xlim"]]
  if (is.null(xlim) && is.null(dots[["transformation"]])) {
    support <- range(c(law[["density"]][["x"]], law[["points"]][["x"]]))
    if (all(is.finite(support)) && support[[2L]] > support[[1L]]) {
      xlim <- range(pretty(support))
    }
  }

  graphical <- dots
  graphical[c(
    "xlim", "n_points", "n_samples", "force_samples", "individual",
    "show_figures", "rescale_x", "transformation", "transformation_arguments",
    "transformation_settings"
  )] <- NULL

  plot <- do.call(
    graphics::plot,
    c(list(
      x                        = law,
      plot_type                = plot_type,
      n_points                 = n_points,
      xlim                     = xlim,
      transformation           = dots[["transformation"]],
      transformation_arguments = dots[["transformation_arguments"]],
      transformation_settings  = isTRUE(dots[["transformation_settings"]])
    ), graphical)
  )

  if (plot_type == "ggplot") {
    return(plot)
  }

  return(invisible())
}


# Print a selected prior: a prior object under its label, and a derived
# random-effect prior as its derivation line followed by the declared source
# priors under their symbols.
.print_prior_selected <- function(selected, ...) {

  derivation <- selected[["derivation"]]
  if (is.null(derivation)) {
    return(.print_prior_object(
      selected[["prior"]], label = selected[["label"]], ...
    ))
  }

  if (!isTRUE(list(...)[["silent"]])) {
    cat(derivation[["header"]], "\n", sep = "")
    if (isTRUE(derivation[["show_measure"]])) {
      .print_prior_measure(selected[["prior"]])
    }
    for (name in names(derivation[["sources"]])) {
      .print_prior_object(
        derivation[["sources"]][[name]], label = name, indent = "  ", ...
      )
    }
  }

  return(invisible(selected[["prior"]]))
}

.print_prior_measure <- function(law) {

  points <- law[["points"]]
  if (NROW(points)) {
    rows <- seq_len(min(3L, nrow(points)))
    entries <- paste0("P(X = ", format(points$x[rows], digits = 6, trim = TRUE),
                      ") = ", format(points$p[rows], digits = 6, trim = TRUE))
    cat("  ", paste(entries, collapse = ", "),
        if (nrow(points) > 3L) paste0(" (first 3 of ", nrow(points), " atoms)"), "\n", sep = "")
  }
  density <- law[["density"]]
  if (!is.null(density) && density[["mass"]] > 0) {
    x <- density[["x"]]
    rows <- unique(round(1 + c(.25, .5, .75) * (length(x) - 1)))
    entries <- paste0("f(", format(x[rows], digits = 6, trim = TRUE), ") = ",
                      format(density[["mass"]] * density[["y"]][rows], digits = 6, trim = TRUE))
    cat("  Prior density on the plotting grid: ", paste(entries, collapse = ", "), "\n", sep = "")
  }
}
