# Group before choosing any display rows. Even visually identical columns
# can represent different joint models through a hidden indicator.
.model_views <- function(fit, selected, choice, allowed, name) {
  .plot_require(is.character(choice) && length(choice) > 0L && all(choice %in% allowed),
                paste("Invalid", name))
  if (is.null(names(choice))) {
    .plot_require(length(choice) == 1L, paste("Name each", name, "override."))
    return(setNames(rep(choice, length(selected)), selected))
  }
  keys <- vapply(names(choice), function(key) .random_gate(fit, as.character(.plot_selector(fit, key))), "", USE.NAMES = FALSE)
  .plot_require(all(keys %in% selected) && !anyDuplicated(keys),
                paste("Specify", name, "once per selected component."))
  result <- setNames(rep(allowed[1L], length(selected)), selected)
  result[keys] <- choice
  result
}

.plot_cell <- function(a, label, component = "auto") {
  label <- .scale_name(a, label, component)
  # Only an outer or predictor-attached cell selector belongs here. Brackets inside
  # random-coefficient names identify the coefficient itself.
  if (component %in% c("auto", "scale", "random") && !is.null(.scale_reference(a, label))) {
    return(list(term = .plot_selector(a, label, component = component), level = NULL))
  }
  if (component %in% c("auto", "random")) {
    label <- .plot_random_name(a, label)
    # brackets can be a part of the name of a random effect
    owners <- .random_owners(a)
    if (length(owners) && any(startsWith(label, paste0(owners, ": "))) && .random_coordinate(label, a)) {
      return(list(term = .plot_selector(a, label, component = component), level = NULL))
    }
  }
  # poly(x, 2)1 and poly(x, 2)1:f[b] are not cells of a factor
  row <- .printed_coefficients(a)[[label]]
  if (!is.null(row) && !label %in% c(a$design$terms, a$scale$terms) && grepl("(", label, fixed = TRUE)) {
    term <- .plot_selector(a, row$term, component = component)
    scaled <- .scale_reference(a, as.character(term))
    design <- if (!is.null(scaled)) scaled$root$design else if (startsWith(as.character(term), "scale:")) a$scale else a$design
    key <- .cell_key(design, if (!is.null(scaled)) scaled$term else sub("^scale:", "", term), row$label)
    return(list(term = term, level = row$label, raw_level = key))
  }
  if (grepl("[", label, fixed = TRUE)) {
    # Leave omega[...] handled as single trailing bracket
    if (grepl("^omega\\[.+\\]$", label)) {
      return(list(term = .plot_selector(a, "omega", component = component),
                  level = substring(label, 7L, nchar(label) - 1L)))
    }
    cs_split <- if (component %in% c("auto", "scale", "random")) .split_component_scale_prefix(a, label) else NULL
    if (!is.null(cs_split)) {
      root <- cs_split$root
      body_lbl <- cs_split$rest
      parsed <- tryCatch(BayesTools::bt_parse_cell(body_lbl), BayesTools_cell_error = function(e) NULL)
      if (!is.null(parsed) && any(vapply(parsed$axes, `[[`, logical(1L), "has_value"))) {
        clean_axes <- vapply(parsed$axes, `[[`, character(1L), "predictor")
        all_terms <- unique(root$design$terms)
        term_cand <- paste(clean_axes, collapse = ":")
        if (!term_cand %in% all_terms && length(clean_axes) > 1L) {
          hits_t <- all_terms[vapply(strsplit(all_terms, ":", fixed = TRUE),
                                     function(ax) length(ax) == length(clean_axes) && setequal(ax, clean_axes),
                                     logical(1L))]
          if (length(hits_t) == 1L) term_cand <- hits_t
        }
        if (term_cand %in% all_terms) {
          tc <- .term_cells(root$design, term_cand)
          idx <- tryCatch(BayesTools::bt_resolve_cell(body_lbl, tc$cells, aliases = TRUE),
                          BayesTools_cell_error = function(e) .plot_error(conditionMessage(e)))
          resolved <- structure(paste0(root$prefix, term_cand), component = "scale")
          return(list(term = resolved, level = tc$labels[idx], raw_level = tc$level[idx]))
        }
      }
    }
    has_sc_pref <- startsWith(label, "scale:")
    body_lbl <- if (has_sc_pref) substring(label, 7L) else label
    parsed <- tryCatch(BayesTools::bt_parse_cell(body_lbl), BayesTools_cell_error = function(e) NULL)
    if (!is.null(parsed) && any(vapply(parsed$axes, `[[`, logical(1L), "has_value"))) {
      axes <- vapply(parsed$axes, `[[`, character(1L), "predictor")
      clean_axes <- axes
      pref_mod <- ""
      all_terms <- unique(c(a$design$terms, if (!is.null(a$scale)) a$scale$terms))
      if (!has_sc_pref && !paste(axes, collapse = ":") %in% all_terms) {
        if (startsWith(axes[1L], "log_tau_")) {
          cand1 <- c(substring(axes[1L], 9L), axes[-1L])
          if (paste(cand1, collapse = ":") %in% all_terms) {
            pref_mod <- "log_tau_"
            clean_axes <- cand1
          }
        } else if (startsWith(axes[1L], "mu_")) {
          cand1 <- c(substring(axes[1L], 4L), axes[-1L])
          if (paste(cand1, collapse = ":") %in% all_terms) {
            pref_mod <- "mu_"
            clean_axes <- cand1
          }
        }
      }
      term_cand <- paste(clean_axes, collapse = ":")
      if (!term_cand %in% all_terms && length(clean_axes) > 1L) {
        hits_t <- all_terms[vapply(strsplit(all_terms, ":", fixed = TRUE),
                                   function(ax) length(ax) == length(clean_axes) && setequal(ax, clean_axes),
                                   logical(1L))]
        if (length(hits_t) == 1L) term_cand <- hits_t
      }
      sel_term <- paste0(if (has_sc_pref) "scale:" else pref_mod, term_cand)
      resolved <- .plot_selector(a, sel_term, component = component)
      raw_sel <- if (nzchar(pref_mod)) substring(body_lbl, nchar(pref_mod) + 1L) else body_lbl
      is_sc <- startsWith(as.character(resolved), "scale:")
      base_term <- if (is_sc) substring(as.character(resolved), 7L) else as.character(resolved)
      des <- if (is_sc) a$scale else a$design
      tc <- if (!is.null(des) && base_term %in% des$terms) .term_cells(des, base_term) else NULL
      if (!is.null(tc)) {
        idx <- tryCatch(BayesTools::bt_resolve_cell(raw_sel, tc$cells, aliases = TRUE),
                        BayesTools_cell_error = function(e) .plot_error(conditionMessage(e)))
        return(list(term = resolved, level = tc$labels[idx], raw_level = tc$level[idx]))
      }
      if (grepl("^[^][]+\\[.+\\]$", label)) {
        term <- sub("\\[.*$", "", label)
        level <- substring(label, nchar(term) + 2L, nchar(label) - 1L)
        return(list(term = .plot_selector(a, term, component = component), level = level, raw_level = level))
      }
    }
  }
  list(term = .plot_selector(a, label, component = component), level = NULL, raw_level = NULL)
}

# The level of a printed coefficient, b for f[dif: b], or its name without one
.cell_key <- function(design, term, label) {
  cells <- .term_cells(design, term)
  if (is.null(cells) || !label %in% cells$labels) label else cells$level[match(label, cells$labels)]
}

.model_key <- function(a, label, component = "auto") {
  cell <- .plot_cell(a, label, component)
  term <- .random_gate(a, as.character(cell$term))
  if (is.null(cell$raw_level)) term else paste0(term, "[", cell$raw_level, "]")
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
  has_alloc_rho <- .has_allocation_rho(fit)
  primary <- intersect(c("intercept", "tau", roots, if (has_alloc_rho) "rho", switches, "bias"), terms)
  requested <- if (is.null(parameter)) {
    switch(options$component,
      auto = c(primary, setdiff(terms, primary)), scale = intersect(terms, c("tau", roots, terms[startsWith(terms, "scale:")])),
      mods = , location = intersect(terms, fit$design$terms),
      random = intersect(terms, c(if (has_alloc_rho) "rho", switches)), bias = intersect(terms, "bias"))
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
    scaled <- .scale_reference(fit, term)
    cells <- if (whole) NULL else if (!is.null(scaled) && scaled$term != "intercept") {
      .term_cells(scaled$root$design, scaled$term)
    } else if (term %in% fit$design$terms) {
      .term_cells(fit$design, term)
    } else if (startsWith(term, "scale:") && substring(term, 7L) %in% fit$scale$terms) {
      .term_cells(fit$scale, substring(term, 7L))
    }
    for (j in seq_along(labels)) {
      state <- ifelse(occupied[, term], "included", "excluded")
      if (!whole && !term %in% c("tau", if (has_alloc_rho) "rho", roots) && !(term %in% components && component_view[[term]] == "type")) {
        med <- vapply(groups, function(i) stats::median(display$values[i, j]), numeric(1))
        state[occupied[, term] & med > 0] <- "positive"
        state[occupied[, term] & med < 0] <- "negative"
      }
      label <- if (term %in% names(member_labels)) member_labels[[term]] else switch(term,
        intercept = "Effect", tau = "Heterogeneity", bias = "Publication bias",
        if (startsWith(term, "scale:")) paste0("Scale: ", if (whole) .scale_key_label(fit, term) else labels[j]) else labels[j])
      if (term %in% roots) label <- .scale_sd_label(fit, term)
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
      } else if (!whole && length(labels) > 1L) {
        key <- paste0(owner, "[", labels[j], "]")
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
  values <- .random_quantities(a)[, label, drop = FALSE]
  points <- matrix(unlist(lapply(plan$axis_ids[units], .point_state, a = a)), nrow(values))
  fixed <- rowSums(is.na(points)) == 0L
  if (plan$type == "us" && (is.null(plan$cor_id) || plan$laws[[plan$cor_id]]$distribution != "point")) {
    fixed <- fixed & rowSums(points > 0) <= 1L
  }
  list(values = values, labels = label, atom = matrix(fixed, ncol = 1L),
       included = matrix(TRUE, nrow(values), 1L), bounds = list(c(0, Inf)))
}

.density_values <- function(object, fit, parameter, conditional, standardized, component = NULL) {
  # Use exactly the projected source population used by point tests. Do not
  # estimate structural spike membership from a histogram or equality test.
  comp <- if (is.null(component)) attr(parameter, "component", exact = TRUE) else component
  parameter <- as.character(parameter)
  use <- !inherits(object, "marginal_means.brma") &&
    !identical(comp, "mods") &&
    (is.null(fit$component_scale) || isTRUE(fit$component_scale$explicit) ||
     parameter %in% names(.component_scale_local_map(fit)) ||
     (!standardized && parameter %in% .rotation_labels(fit))) &&
    parameter %in% .scalar_catalog(fit)
  block <- .block_label(fit, parameter)
  plan <- if (is.null(block)) fit$mv$structure else fit$mv$components[[block$index]]
  if (!is.null(block) && length(plan$axis_ids)) {
    # Shares without a prior of closed form are displayed from their draws.
    share <- .parse_parameter_ref(block$field)$key %in% c("tau2_prop", "tau_mult", "tau2_mult")
    if (share && !block$field %in% .axis_fields(fit, plan)) return(.block_display(fit, block, standardized))
    use <- TRUE
  }
  if (use && !standardized && !is.null(plan$design)) {
    field <- if (is.null(block)) parameter else block$field
    position <- match(sub("^tau2", "tau", field), paste0("tau(", .sd_labels(plan), ")"))
    j <- .sd_column(plan, position)
    if (!is.na(j) && any(.random_basis(plan$design)[j, -j] != 0)) {
      if (length(plan$axis_ids)) return(.axis_display(fit, parameter, plan, j))
      use <- FALSE
    }
  }
  if (!is.null(block) && !length(plan$axis_ids) && !is.null(fit$scale)) use <- FALSE
  # Without a prior of closed form, the quantity is displayed from its draws.
  target <- if (use) tryCatch(.scalar_target(fit, parameter, standardized),
                              RoBMA_density_method_unavailable = function(e) {
                                if (!parameter %in% names(.allocation_axis(fit)$selectors)) stop(e)
                              },
                              RoBMA_unavailable = function(e) if (is.null(fit$budget)) stop(e))
  if (is.null(target)) return(.plot_values(object, fit, parameter, standardized, component = comp))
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
.density_panel <- function(object, fit, parameter, conditional, standardized = FALSE, component = NULL) {
  # These layers are summaries of separate populations. Never force
  # heterogeneous conditional rows into the same rectangular projection.
  display <- .density_values(object, fit, parameter, conditional, standardized, component = component)
  retained <- integer(length(display$labels))
  lines <- spikes <- bounds_list <- quant_list <- list()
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
      points <- .point_masses(values[is_point], rep(1, sum(is_point)))
      spikes[[length(spikes) + 1L]] <- data.frame(x = points$x, mass = points$mass / n, group = label)
    }
    continuous <- values[!is_point]
    if (!length(continuous)) next
    .plot_require(length(unique(continuous)) > 1L,
                  "A continuous density requires at least two distinct continuous draws.")
    bounds <- if (!is.null(display$bounds)) display$bounds[[j]] else BayesTools::bt_continuous_support(
      fit$fit$model, .contrast_row(display$weights, j), conditional, display$gate)
    rng <- BayesTools::bt_distribution_range(draws = values, atom_mask = is_point,
                                             support = bounds, coverage = 0.999, tail_iqr = 4)
    if (!is.null(rng$quantiles) && length(rng$quantiles) == 5L && all(is.finite(rng$quantiles))) {
      quant_list[[length(quant_list) + 1L]] <- data.frame(
        group = label,
        q_lo = rng$quantiles[["q_lo"]], q25 = rng$quantiles[["q25"]],
        q50 = rng$quantiles[["q50"]], q75 = rng$quantiles[["q75"]],
        q_hi = rng$quantiles[["q_hi"]],
        stringsAsFactors = FALSE
      )
    }
    grid <- .kernel_grid(continuous, bounds)
    lines[[length(lines) + 1L]] <- data.frame(x = grid$x, y = grid$y * (length(continuous) / n),
                                             group = label)
    bounds_list[[length(bounds_list) + 1L]] <- data.frame(
      group = label, lower = bounds[1L], upper = bounds[2L], stringsAsFactors = FALSE
    )
  }
  curves <- do.call(rbind, lines)
  points <- do.call(rbind, spikes)
  bounds_df <- if (length(bounds_list)) do.call(rbind, bounds_list)
  quant_df <- if (length(quant_list)) do.call(rbind, quant_list)
  ratio <- if (length(lines) && length(spikes)) max(curves$y) / max(points$mass) else 1
  if (length(spikes)) points$y <- ratio * points$mass
  out <- list(labels = display$labels, curves = curves, spikes = points, ratio = ratio,
              conditional = conditional || any(retained < nrow(fit$draws)),
              retained = if (length(unique(retained)) == 1L) retained[1L] else retained,
              total = nrow(fit$draws))
  if (!is.null(bounds_df)) out$bounds <- bounds_df
  if (!is.null(quant_df)) out$quantiles <- quant_df
  out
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
    iter_sets <- split(seq_len(n), batch)
    keep_sets <- lengths(sets) >= minimum
    sets <- sets[keep_sets]
    iter_sets <- iter_sets[keep_sets]
    x <- vapply(iter_sets, mean, 0)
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

.diagnostic_values <- function(object, fit, parameter, component = NULL, standardized = FALSE) {
  if (parameter == "log_tau_intercept") {
    value <- .scale_display(fit, standardized)$tau$values
    if (any(value <= 0)) .unsupported("A log-SD trace with zero-SD states")
    return(list(labels = parameter, values = log(value)))
  }
  if (identical(component, "mods") || identical(component, "location")) {
    return(.plot_values(object, fit, parameter, standardized, component = "mods"))
  }
  id <- .random_id(fit, parameter)
  if (!.random_coordinate(parameter, fit) && is.null(id)) {
    return(.plot_values(object, fit, parameter, standardized, component = component))
  }
  square <- function() list(labels = parameter, values = .diagnostic_values(object, fit, "tau", component)$values^2)
  # The square of the SD at the scale intercept
  if (parameter == "tau2" && !is.null(fit$scale)) return(square())
  coordinates <- .cluster_variances(fit, .random_quantities(fit, standardized))
  label <- if (is.null(id) || is.null(fit$mv$structure$cor_label)) parameter else fit$mv$structure$cor_label
  column <- .random_column(fit, label, colnames(coordinates))
  # The shares of nested random effects have the names of the tables
  if (!column %in% colnames(coordinates)) coordinates <- .random_quantities(fit, standardized, public = TRUE)
  if (parameter == "tau2" && !column %in% colnames(coordinates)) return(square())
  .plot_require(column %in% colnames(coordinates), "Select a fitted random coordinate by its summary label.")
  value <- coordinates[, column, drop = FALSE]
  if (anyNA(value)) .unsupported("A trace with undefined correlations outside the positive-SD branches")
  list(labels = label, values = value)
}

.diagnostic_prior_title <- function(object, parameter) {
  if (!inherits(object, "brma")) return(NULL)
  fit <- .analysis(object)
  resolved_comp <- attr(parameter, "component", exact = TRUE)
  param_str <- as.character(parameter)
  param <- if (param_str == "intercept") "mu" else if (startsWith(param_str, "scale:")) substring(param_str, 7L) else param_str
  comp <- if (!is.null(resolved_comp) && resolved_comp != "auto") resolved_comp else
    if (startsWith(param_str, "scale:")) "scale" else if (param_str %in% c("PET", "PEESE")) "bias" else
      if (param_str == "rho" && .has_random_rho(fit)) "random" else if (param_str == "intercept") "mods" else "auto"
  parts <- tryCatch(.prior_request(object, param, comp, FALSE, FALSE), error = function(e) NULL)
  if (is.null(parts) || inherits(parts, "bias_prior_band") || is.null(names(parts)) || length(parts) != 1L) {
    return(NULL)
  }
  comps <- parts[[1L]]
  if (!is.list(comps) || !length(comps)) return(NULL)
  text <- vapply(comps, function(p) {
    factor <- if (p$multiplier != 1) paste0(.fmt_prior_num(p$multiplier, 2L), " * ") else ""
    mass <- if (length(comps) > 1L && p$mass != 1) paste0("(", .fmt_prior_num(p$mass, 2L), ") ") else ""
    paste0(mass, factor, .prior_label(p$law, 2L))
  }, "")
  paste(text, collapse = " + ")
}

.default_posterior_xlab <- function(fit, parameter, result, marginal = FALSE,
                                    output_measure = NULL, transform = NULL, component = NULL, at_mean = FALSE) {
  comp <- if (is.null(component)) attr(parameter, "component", exact = TRUE) else component
  param <- as.character(parameter)
  # the row of summary() next to the adjusted effect mu
  base <- if (param == "intercept" && fit$has_mods && !marginal && !at_mean) {
    "Effect Size: intercept"
  } else if (marginal || param %in% c("intercept", "mu", "effect", "mu_intercept")) {
    "Effect Size"
  } else if (param %in% c("tau", "heterogeneity", "tau_total")) {
    "Heterogeneity"
  } else if (param == "rho" && !identical(comp, "mods") && .has_random_rho(fit)) {
    if (is.null(fit$mv$structure$cor_id) && identical(.random_id(fit, param), "rho")) {
      "Heterogeneity Allocation"
    } else {
      .chart_or(fit$mv$structure$cor_label,
                if (length(result$labels) == 1L) result$labels else param)
    }
  } else if (param == "omega" && length(result$labels) == 1L) {
    result$labels
  } else if (startsWith(param, "scale:")) {
    paste0("Heterogeneity: ", .scale_key_label(fit, param))
  } else {
    .scale_sd_label(fit, param)
  }
  if (!is.null(output_measure)) {
    paste0(base, " (", output_measure, ")")
  } else if (!is.null(transform) && !identical(tolower(transform), "identity")) {
    paste0(base, " (", tolower(transform), ")")
  } else {
    base
  }
}

.trace_panel <- function(object, fit, parameter, options, component = NULL, at_mean = FALSE) {
  .plot_flag(options$standardized_coefficients, "standardized_coefficients")
  .plot_choice(options$type, c("trace","density","autocorrelation"), "type")
  .plot_choice(options$statistic, c("inclusion", "component", "switching", "value"), "statistic")
  if (options$statistic != "value") {
    .plot_require(options$type == "trace", "Only traces support indicator statistics.")
    gate <- if (identical(component, "mods") && parameter %in% colnames(fit$events)) {
      parameter
    } else {
      .random_gate(fit, .plot_term(parameter))
    }
    values <- .indicator_traces(fit, gate, options$statistic, options$batch_size)
  } else {
    .plot_require(is.null(options$batch_size), "batch_size applies only to indicator traces.")
    display <- .diagnostic_values(object, fit, parameter, component = component,
                                  standardized = options$standardized_coefficients || at_mean)
    if (anyNA(display$values)) .unsupported("A trace with undefined coordinates in the retained chain")
    if (!is.null(fit$mv)) {
      display$labels <- vapply(as.character(display$labels),
                               function(s) .component_coordinate(fit$mv, s, public = TRUE),
                               character(1L), USE.NAMES = FALSE)
    }
    coordinates <- seq_along(display$labels)
    if (!is.null(options$level)) {
      selected <- .factor_series(list(labels = display$labels), fit, parameter, options$level, FALSE)
      coordinates <- match(selected$labels, display$labels)
    }
    if (parameter == "omega" && options$type != "trace") {
      fixed <- vapply(colnames(display$values), function(id) .fixed_coordinate(fit, id), logical(1))
      coordinates <- coordinates[!fixed[coordinates]]
      .plot_require(length(coordinates) > 0L, "All selection weights are fixed.")
    }
    iter <- as.numeric(stats::ave(seq_along(fit$chain), fit$chain, FUN = seq_along))
    values <- do.call(rbind, lapply(coordinates, function(j) {
      data.frame(x = iter, y = display$values[, j],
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
  separate <- .chart_or(options$individual, TRUE)
  .plot_flag(separate, "individual")
  out <- list(labels = unique(values$group), values = values, statistic = options$statistic, type = options$type,
              panels = unique(values$coordinate), individual = separate && length(unique(values$coordinate)) > 1L)
  if (options$statistic == "value") {
    if (parameter == "intercept" && (at_mean || !fit$has_mods)) out$ylab_default <- "mu"
    if (length(out$panels) == 1L) {
      out$main_default <- .chart_or(out$ylab_default, out$panels[1L])
    }
  } else if (options$statistic %in% c("inclusion", "switching")) {
    gate_lbl <- if (!is.null(fit$mv)) .gate_label(fit$mv, gate) else NA_character_
    if (is.null(gate_lbl) || length(gate_lbl) != 1L || is.na(gate_lbl) || !nzchar(gate_lbl)) {
      gate_lbl <- if (identical(gate, "intercept")) "mu" else gate
    }
    out$main_default <- paste0(options$statistic, "(", gate_lbl, ")")
  } else if (length(out$panels) == 1L) {
    out$main_default <- out$panels[1L]
  }
  out
}

# Only named preparation options are accepted. Graphical options are supplied
# at draw time and never become part of a saved result.
prepare_plot <- function(object, kind, parameter = NULL, ...) {
  .prepare_plot_impl(object, kind, parameter = parameter, supplied = list(...), prior_xlim = NULL)
}

.prepare_plot_impl <- function(object, kind, parameter = NULL, supplied = list(), prior_xlim = NULL) {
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
      return(do.call(.line_record, c(list(object, parameter), supplied), quote = TRUE))
    }
  }
  if (kind == "prior") return(.prior_record(object, parameter, supplied))
  fit <- .analysis(object)
  if (kind %in% .chart_kinds) {
    return(.plot_record(fit$source, kind, parameter, .chart_prepare(object, kind, parameter, supplied)))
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
  default_method <- RoBMA.get_option("default_density_method.plot")
  options <- switch(kind,
    weightfunction = list(prior = FALSE, show_data = TRUE, rescale_p_values = TRUE),
    pet_peese = list(prior = FALSE, show_data = TRUE, transformation = NULL, xlim = NULL),
    models = list(predictor_view = "levels", decreasing = TRUE, component_view = "inclusion", component = "auto",
                  labels = NULL),
    diagnostic = list(type = "trace", statistic = "value", batch_size = NULL, lags = 30, component = "auto",
                      parameter_mods = NULL, parameter_scale = NULL, individual = NULL, standardized_coefficients = FALSE),
    posterior = list(conditional = FALSE, density_method = default_method, prior = FALSE, density_control = NULL,
                     output_measure = NULL, transform = NULL, level = NULL, individual = FALSE,
                     component = "auto", parameter_mods = NULL, parameter_scale = NULL, standardized_coefficients = FALSE),
    marginal_means = list(type = NULL, density_method = NULL, prior = FALSE, density_control = NULL,
                          output_measure = NULL, transform = NULL)
  )
  if (length(supplied)) {
    if (is.null(names(supplied)) || anyDuplicated(names(supplied)) ||
        any(!names(supplied) %in% names(options))) {
      .plot_error(paste("Unsupported or duplicate preparation option for", kind), "RoBMA_unsupported_plot")
    }
    options[names(supplied)] <- supplied
  }
  if (marginal && is.null(options$density_method)) options$density_method <- default_method
  resolved_comp <- NULL
  at_mean <- FALSE
  if (marginal && is.character(parameter) && length(parameter) == 1L && !parameter %in% object$terms) {
    row <- .printed_coefficients(fit, object)[[parameter]]
    if (!is.null(row)) .plot_error(paste0("A plot shows the marginal means of all values of a term. Use '", row$term, "'."))
  }
  if (kind %in% c("diagnostic", "posterior")) {
    # one of parameter_mods and parameter_scale is 'parameter' with a component
    own <- c("parameter_mods", "parameter_scale")[c(!is.null(options$parameter_mods), !is.null(options$parameter_scale))]
    component <- options$component
    if (length(own) == 1L && is.null(parameter) && component %in% c("auto", if (own == "parameter_mods") c("mods", "location") else "scale") &&
        is.character(options[[own]]) && length(options[[own]]) == 1L && !is.na(options[[own]])) {
      parameter <- options[[own]]
      component <- if (own == "parameter_mods") "mods" else "scale"
      options[own] <- list(NULL)
    }
    if (!is.null(parameter) && is.null(options$parameter_mods) && is.null(options$parameter_scale)) {
      selected <- .plot_cell(fit, parameter, component)
      if (!is.null(selected$level)) {
        .plot_require(is.null(options$level), "Specify a factor level only once.")
        options$level <- selected$level
      }
      parameter <- selected$term
    } else {
      parameter <- .plot_selector(fit, parameter, options$parameter_mods, options$parameter_scale, options$component)
    }
    resolved_comp <- attr(parameter, "component", exact = TRUE)
    at_mean <- isTRUE(attr(parameter, "at_mean", exact = TRUE))
    parameter <- as.character(parameter)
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
    diagnostic = .trace_panel(object, fit, parameter, options, component = resolved_comp, at_mean = at_mean),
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
      if (!marginal) {
        .plot_flag(options$standardized_coefficients, "standardized_coefficients")
        standardized <- standardized || at_mean
      }
      result <- if (options$density_method == "KDE") {
        if (!is.null(options$density_control)) .unsupported("Controls for kernel density estimation")
        .density_panel(object, fit, parameter, conditional, standardized, component = resolved_comp)
      } else {
        if (parameter %in% c("omega","bias")) .unsupported("A likelihood ordinate for this bias quantity")
        use_comp <- if (!is.null(resolved_comp) && resolved_comp != "auto") resolved_comp else "auto"
        .posterior_density(object, parameter, conditional, options$density_method, options$density_control,
                           standardized, options$level, component = use_comp)
      }
      if (!marginal) {
        if (is.null(result$levels)) result <- .factor_series(result, fit, parameter, options$level, options$individual)
        else result$individual <- options$individual
      }
      if (options$prior) {
        post_xs <- c(if (!is.null(result$curves)) result$curves$x, if (!is.null(result$spikes)) result$spikes$x)
        post_xs <- post_xs[is.finite(post_xs)]
        post_qs <- if (!is.null(result$quantiles) && nrow(result$quantiles)) {
          c(result$quantiles$q_lo, result$quantiles$q_hi)
        } else numeric(0)
        post_qs <- post_qs[is.finite(post_qs)]
        eff_measure <- if (marginal && is.null(options$output_measure) && is.null(options$transform)) {
          object$output_measure
        } else options$output_measure
        eff_transform <- if (marginal && is.null(options$output_measure) && is.null(options$transform)) {
          object$transform
        } else options$transform
        log_sd <- !marginal && (grepl("^tau2?($|_|[(])", parameter) || endsWith(parameter, "exp(intercept)")) && identical(toupper(eff_transform), "LOG")
        src_measure <- if (log_sd) {
          "sd"
        } else if (!marginal && grepl("^(scale:|log_tau[._])", parameter)) {
          "log_sd_ratio"
        } else {
          fit$measure
        }
        post_cov <- .prior_cover_range(
          src_measure, eff_measure, eff_transform,
          log_sd = log_sd, post_xs = post_xs, post_qs = post_qs,
          prior_xlim = prior_xlim, standalone_overlay = FALSE
        )
        prior <- .plot_prior_overlay(object, parameter, conditional, standardized,
                                     component = resolved_comp, cover_range = post_cov, level = result$levels)
        result <- .overlay_prior(result, prior)
      }
      result <- .transform_posterior(result, object, parameter, options$output_measure, options$transform)
      out_measure <- if (marginal && is.null(options$output_measure) && is.null(options$transform)) object$output_measure else options$output_measure
      out_transform <- if (marginal && is.null(options$output_measure) && is.null(options$transform)) object$transform else options$transform
      if (!is.null(fit$mv)) {
        result <- .publicize_plot_panel(result, fit$mv)
      }
      param_pub <- if (!is.null(fit$mv)) .component_coordinate(fit$mv, parameter, public = TRUE) else parameter
      result$xlab_default <- .default_posterior_xlab(fit, param_pub, result, marginal, out_measure, out_transform, component = resolved_comp, at_mean = at_mean)
      result
    }
  )
  param_out <- if (is.null(parameter)) {
    NULL
  } else if (!is.null(fit$mv) && kind %in% c("posterior", "diagnostic")) {
    if (kind == "diagnostic") payload <- .publicize_plot_panel(payload, fit$mv)
    .component_coordinate(fit$mv, as.character(parameter), public = TRUE)
  } else {
    as.character(parameter)
  }
  .plot_record(fit$source, kind, param_out, payload)
}

.publicize_plot_panel <- function(panel, mv) {
  if (is.null(panel) || is.null(mv)) return(panel)
  map_chr <- function(v) {
    if (is.null(v) || !length(v)) return(v)
    vapply(as.character(v), function(s) .component_coordinate(mv, s, public = TRUE), character(1L), USE.NAMES = FALSE)
  }
  if (!is.null(panel$labels)) panel$labels <- map_chr(panel$labels)
  if (!is.null(panel$panels)) panel$panels <- map_chr(panel$panels)
  if (!is.null(panel$main_default)) panel$main_default <- map_chr(panel$main_default)
  if (!is.null(panel$values) && is.data.frame(panel$values)) {
    if ("coordinate" %in% names(panel$values)) panel$values$coordinate <- map_chr(panel$values$coordinate)
    if ("group" %in% names(panel$values)) {
      panel$values$group <- vapply(as.character(panel$values$group), function(g) {
        if (grepl(" chain [0-9]+$", g)) {
          coord <- sub(" chain [0-9]+$", "", g)
          suf <- sub("^.*( chain [0-9]+)$", "\\1", g)
          paste0(.component_coordinate(mv, coord, public = TRUE), suf)
        } else {
          .component_coordinate(mv, g, public = TRUE)
        }
      }, character(1L), USE.NAMES = FALSE)
    }
  }
  for (field in c("curves", "spikes", "bounds", "quantiles", "poles", "range_window")) {
    block <- panel[[field]]
    if (!is.null(block) && is.data.frame(block) && "group" %in% names(block)) {
      block$group <- map_chr(block$group)
      panel[[field]] <- block
    }
  }
  if (!is.null(panel$prior)) panel$prior <- .publicize_plot_panel(panel$prior, mv)
  panel
}

.density_subset <- function(panel, index, normalize = FALSE) {
  if (length(panel$retained) > 1L) panel$retained <- panel$retained[index]
  panel$labels <- panel$labels[index]
  if (!is.null(panel$levels)) panel$levels <- panel$levels[index]
  for (field in c("curves", "spikes", "bounds", "quantiles", "poles", "range_window")) {
    block <- panel[[field]]
    if (is.null(block)) next
    block <- block[block$group %in% panel$labels, , drop = FALSE]
    panel[[field]] <- if (nrow(block)) block
  }
  if (!is.null(panel$prior)) panel$prior <- .density_subset(panel$prior, index, normalize = normalize)
  if (isTRUE(normalize) && .is_pure_spike(panel, trace = FALSE)) panel <- .normalize_pure_spike(panel)
  panel
}

.factor_series <- function(panel, fit, parameter, level, individual) {
  .plot_flag(individual, "individual")
  if (is.null(level) && !individual) return(panel)
  if (identical(parameter, "omega")) {
    short_levels <- sub("^omega\\[(.+)\\]$", "\\1", panel$labels)
    if (!is.null(level)) {
      .plot_require(is.character(level) && length(level) > 0L && !anyNA(level) && !anyDuplicated(level),
                    "Select distinct omega bins.")
      idx <- ifelse(level %in% panel$labels, match(level, panel$labels), match(level, short_levels))
      .plot_require(!anyNA(idx) && !anyDuplicated(idx), "Select distinct, declared omega bins.")
      panel <- .density_subset(panel, idx, normalize = TRUE)
      panel$levels <- panel$labels
      panel$individual <- individual
    } else if (individual) {
      panel$levels <- panel$labels
      panel$individual <- TRUE
    }
    return(panel)
  }
  own <- .factor_levels(fit, parameter, level, panel$labels)
  panel$levels <- own$levels
  panel$individual <- individual
  if (is.null(level)) panel else .density_subset(panel, own$index, normalize = TRUE)
}

# The levels of a term, and the rows of the selected ones
.factor_levels <- function(fit, parameter, level, labels = NULL) {
  cs_ref <- .scale_reference(fit, parameter)
  if (!is.null(cs_ref)) {
    design <- cs_ref$root$design
    term <- cs_ref$term
    cs_pref <- paste0(.scale_root_label(fit, cs_ref$root), ": ")
    cs_pref_raw <- paste0(cs_ref$root$label, ": ")
  } else {
    scale <- startsWith(parameter, "scale:")
    design <- if (scale) fit$scale else fit$design
    term <- if (scale) substring(parameter, 7L) else parameter
    cs_pref <- ""
    cs_pref_raw <- ""
  }
  cells <- .term_cells(design, term)
  if (is.null(labels)) labels <- cells$labels
  .plot_require(length(cells$level) > 0L, "Use a factor term to select levels or separate figures.")
  raw_levels <- cells$level
  canon_labels <- cells$labels
  levels <- if (anyDuplicated(raw_levels)) labels else raw_levels
  .plot_require(length(levels) == length(labels), "Factor levels and display labels do not align.")
  if (is.null(level)) return(list(levels = levels))
  .plot_require(is.character(level) && length(level) > 0L && !anyNA(level) && !anyDuplicated(level),
                "Select distinct, estimable factor levels.")
  idx <- vapply(level, function(lv) {
    hit <- match(lv, labels)
    if (!is.na(hit)) return(hit)
    hit <- match(lv, canon_labels)
    if (!is.na(hit)) return(hit)
    lv_local <- lv
    if (nzchar(cs_pref) && startsWith(lv_local, cs_pref)) lv_local <- substring(lv_local, nchar(cs_pref) + 1L)
    else if (nzchar(cs_pref_raw) && startsWith(lv_local, cs_pref_raw)) lv_local <- substring(lv_local, nchar(cs_pref_raw) + 1L)
    if (!identical(lv_local, lv)) {
      hit <- match(lv_local, canon_labels)
      if (!is.na(hit)) return(hit)
    }
    if (grepl("[", lv_local, fixed = TRUE)) {
      res <- tryCatch(BayesTools::bt_resolve_cell(lv_local, cells$cells, aliases = TRUE),
                      BayesTools_cell_error = function(e) .plot_error(conditionMessage(e)))
      return(as.integer(res))
    }
    hits <- which(raw_levels == lv_local)
    if (length(hits) == 1L) return(hits)
    if (length(hits) > 1L) {
      .plot_error(paste0("Ambiguous factor level selector '", lv,
                         "'. Use a canonical label such as: ",
                         paste(labels[hits], collapse = ", "), "."))
    }
    res <- tryCatch(BayesTools::bt_resolve_cell(paste0(term, "[", lv_local, "]"), cells$cells, aliases = TRUE),
                    BayesTools_cell_error = function(e) NA_integer_)
    as.integer(res)
  }, integer(1L))
  .plot_require(!anyNA(idx) && !anyDuplicated(idx), "Select distinct, estimable factor levels.")
  list(levels = levels, index = unname(idx))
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
    for (fld in c("xlab_default", "ylab_default", "main_default")) {
      if (!is.null(p[[fld]])) {
        .plot_require(is.character(p[[fld]]) && length(p[[fld]]) == 1L && !is.na(p[[fld]]),
                      "Invalid default diagnostic plot label.")
      }
    }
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
    if (!is.null(p$bounds)) {
      b <- p$bounds
      .plot_require(is.data.frame(b) && identical(names(b), c("group", "lower", "upper")) &&
                    is.character(b$group) && is.numeric(b$lower) && is.numeric(b$upper) &&
                    !anyNA(b$group) && !anyNA(b$lower) && !anyNA(b$upper) &&
                    all(b$group %in% p$labels) && all(b$lower <= b$upper),
                    "Invalid density support bounds.")
    }
    for (fld in c("xlab_default", "ylab_default", "main_default")) {
      if (!is.null(p[[fld]])) {
        .plot_require(is.character(p[[fld]]) && length(p[[fld]]) == 1L && !is.na(p[[fld]]),
                      "Invalid default plot label.")
      }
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

