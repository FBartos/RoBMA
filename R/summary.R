# Model identity uses sampled states, including the particular bias branch.
# A model may have no draws, or share an inclusion pattern with another one.
.model_states <- function(record) {
  states <- 1L + record$events
  for (id in names(record$fit$choices)) {
    term <- record$model$groups[[id]]
    active <- record$events[,term]
    choices <- record$fit$choices[[id]]
    if (length(choices$off)) states[!active,term] <- choices$off[!active]
    n_null <- if (is.null(record$nulls[[id]])) 0L else max(1L,length(record$nulls[[id]]$laws))
    states[active,term] <- n_null + if (length(choices$on)) choices$on[active] else 1L
  }
  if (!is.null(record$bias)) states[, "bias"] <- record$draws[, "bias_indicator"]
  states
}

.model_keys <- function(states) {
  columns <- lapply(seq_len(ncol(states)), function(j) states[, j])
  do.call(paste, c(columns, list(sep = ":")))
}

.model_groups <- function(record, axes = colnames(record$events)) {
  key <- .model_keys(.model_states(record)[, axes, drop = FALSE])
  groups <- split(seq_along(key), factor(key, levels = unique(key)))
  groups[order(lengths(groups), decreasing = TRUE, method = "radix")]
}

# Use every retained iteration. A collapsed or too-short trajectory cannot
# give a finite diagnostic just because an estimate can still be printed.
.chain_stats <- function(x, chain) {
  out <- c(MCMC_error = NA_real_, MCMC_SD_error = NA_real_, ESS = NA_real_, R_hat = NA_real_)
  if (length(chain) != length(x)) .invalid("Chain indices must follow the retained draws.")
  if (length(x) < 4L || all(x == x[1L])) return(out)
  traces <- split(as.numeric(x), chain)
  if (length(unique(lengths(traces))) != 1L || length(traces[[1L]]) < 4L) return(out)
  series <- coda::mcmc.list(lapply(traces, coda::mcmc))
  diagnostic <- function(value) {
    number <- tryCatch(as.numeric(value), error = function(e) NA_real_)
    if (length(number) == 1L && is.finite(number)) number else NA_real_
  }
  out["MCMC_error"] <- diagnostic(summary(series)$statistics[4L])
  out["MCMC_SD_error"] <- out["MCMC_error"] / stats::sd(x)
  out["ESS"] <- diagnostic(coda::effectiveSize(series))
  if (length(traces) > 1L) {
    out["R_hat"] <- diagnostic(coda::gelman.diag(series, autoburnin = FALSE,
                                                 multivariate = FALSE)$psrf[1L, 1L])
  }
  out
}

# Determine eligibility from the declared branches. A sampled variable
# that happened to stay constant is still eligible for convergence checks.
.fixed_coordinate <- function(a, id) {
  fixed <- function(law) if (identical(law$distribution, "point")) law$parameters$location else NA_real_
  if (id %in% names(a$priors)) {
    values <- fixed(a$priors[[id]])
    if (id %in% names(a$nulls)) values <- c(values, fixed(a$nulls[[id]]))
  } else {
    support <- .bias_support(a$bias, id)
    if (is.null(support)) return(FALSE)
    values <- support[, "point"]
  }
  !anyNA(values) && length(unique(values)) == 1L
}

# One row per branch, on the coefficient scale retained by JAGS. A missing
# point value denotes a continuous law, including a draw tied with an atom.
.bias_support <- function(bias, id) {
  if (is.null(bias)) return(NULL)
  slope <- id %in% c("PET", "PEESE")
  if (!slope) {
    bin <- match(id, sprintf("omega[%d]", seq_len(length(bias$cuts) - 1L)))
    if (is.na(bin)) return(NULL)
  }
  point <- function(x) c(point = x, lower = x, upper = x)
  law <- function(x) {
    if (x$distribution == "point") point(x$parameters$location)
    else c(point = NA_real_, lower = x$lower, upper = x$upper)
  }
  support <- vapply(seq_along(bias$branches), function(i) {
    b <- bias$branches[[i]]
    if (slope) return(if (b$kind == id) law(b$law) else point(0))
    if (b$kind != "selection") return(point(1))
    k <- bias$map[[i]][bin]
    if (k == 1L) return(point(1))
    if (b$weights$type == "fixed") return(point(b$weights$omega[k]))
    if (b$weights$type == "independent") {
      limits <- law(b$weights$prior)
      return(if (b$weights$scale == "log_omega") exp(limits) else limits)
    }
    c(point = NA_real_, lower = 0, upper = 1)
  }, c(point = 0, lower = 0, upper = 0))
  t(support)
}

.check_chains <- function(record, checks, report = TRUE) {
  if (is.null(checks)) return(invisible(NULL))
  if (!is.list(checks) || anyDuplicated(names(checks)) || length(names(checks)) != length(checks) ||
      !all(names(checks) %in% names(formals(set_convergence_checks)))) {
    .invalid("Supply convergence checks from set_convergence_checks().")
  }
  checks <- do.call(set_convergence_checks, checks)
  ids <- setdiff(colnames(record$draws), c("bias_indicator", names(record$latent$laws), names(record$random_monitors)))
  requested <- checks$monitor
  if (!is.null(requested)) {
    if (!is.character(requested) || !length(requested) || anyNA(requested) || any(!nzchar(requested))) {
      .invalid("Specify one or more monitored parameter names.")
    }
    groups <- record$fit$model$groups[ids]
    select <- lapply(requested, function(name) {
      match <- ids == name | sub("\\[[0-9]+\\]$", "", ids) == name |
        (!is.na(groups) & groups == name)
      if (name == "mu") match <- match | ids == "mu_intercept"
      if (!any(match)) .invalid(paste("Unknown convergence monitor", name))
      ids[match]
    })
    ids <- unique(unlist(select, use.names = FALSE))
  }
  limits <- c(MCMC_error = checks$max_error, MCMC_SD_error = checks$max_SD_error,
              ESS = checks$min_ESS, R_hat = checks$max_Rhat)
  if (!length(limits)) return(if (!report) list(failed=character(), growth=1) else invisible(NULL))
  ids <- ids[!vapply(ids, function(id) .fixed_coordinate(record, id), logical(1))]
  traces <- stats::setNames(lapply(ids, function(id) record$draws[, id]), ids)
  if (checks$check_indicators) {
    for (term in names(record$fit$model$gates)) {
      traces[[paste0(term, "_indicator")]] <- record$events[, term]
    }
    components <- c(unname(record$model$groups[names(record$model$mixtures)]),
                    if (length(record$bias$kind)>1L) "bias")
    if (length(components)) {
      states <- .model_states(record)
      for (key in components) for (i in .component_states(record,key)) {
        traces[[paste0(key,"_indicator[",i,"]")]] <- states[,key]==i
      }
    }
  }
  growth <- 1
  failed <- character()
  for (id in names(traces)) {
    values <- .chain_stats(traces[[id]], record$chain)[names(limits)]
    wrong <- ifelse(names(limits) == "ESS", values < limits, values > limits)
    if (!report) {
      # ESS scales with sample size, while both MC errors scale with
      # the reciprocal square root. A high R-hat calls for doubling.
      required <- ifelse(names(limits) == "ESS", limits / values,
                         ifelse(names(limits) == "R_hat", 1 + wrong, (values / limits)^2))
      growth <- max(growth, required, na.rm = TRUE)
    }
    wrong[is.na(wrong)] <- !checks$allow_not_assessable
    if (any(wrong)) {
      labels <- paste0(names(limits)[wrong], ifelse(is.na(values[wrong]), " unavailable", ""))
      failed[id] <- paste(labels, collapse = ", ")
    }
  }
  if (!report) return(list(failed=failed, growth=growth))
  if (length(failed)) {
    detail <- paste0(names(failed), " (", failed, ")", collapse = ", ")
    warning(warningCondition(paste0("Convergence checks failed for ", detail,
      ". Inspect the chains before interpreting estimates."), class = "RoBMA_convergence_warning",
      failures = failed, call = NULL))
  }
  invisible(failed)
}

.analysis_title <- function(a) {
  prefix <- if (a$kind == "RoBMA") "Robust Bayesian Model-Averaged" else if (a$averaged) {
    "Bayesian Model-Averaged"
  } else "Bayesian"
  scope <- if (!is.null(a$mv)) "Multivariate" else if (isTRUE(a$multilevel)) "Multilevel" else ""
  fixed_tau <- !a$averaged && is.null(a$scale) && is.null(a$component_scale) && is.null(a$mv) &&
    !is.null(a$priors$tau) && identical(a$priors$tau$distribution, "point") &&
    isTRUE(a$priors$tau$parameters$location == 0)
  model <- if (!is.null(a$scale) && !a$averaged) {
    "Location-Scale"
  } else if (a$has_mods) {
    "Mixed-Effect"
  } else if (fixed_tau) {
    "Fixed-Effect"
  } else {
    "Random-Effects"
  }
  bias_tag <- ""
  if (!a$averaged && !is.null(a$bias) && length(a$bias$branches) == 1L) {
    bias_tag <- switch(a$bias$kind[1L], PET = "PET", PEESE = "PEESE", selection = "Selection", "")
  }
  parts <- c(prefix, scope, model, bias_tag, "Model")
  parts <- parts[nzchar(parts)]
  size <- if (isTRUE(a$multilevel) && is.null(a$mv) && !is.null(a$cluster)) {
    paste0("(k = ", length(a$y), ", clusters = ", length(unique(a$cluster)), ")")
  } else {
    paste0("(k = ", length(a$y), ")")
  }
  paste(c(parts, size), collapse = " ")
}

# Display every term through the same map used by marginal inference. Bias
# slopes and weights use their own branch-specific conditioning events.
.summary_blocks <- function(object, a, standardized) {
  blocks <- list()
  location_basis <- .report_standardized(a$design, standardized)
  scale_basis <- .report_standardized(a$scale, standardized)
  if (!location_basis && !"intercept" %in% a$design$terms) {
    basis <- bt_basis(a$design)
    if (nrow(basis) > ncol(basis)) {
      shift <- BayesTools::bt_project(a$fit, basis[nrow(basis), , drop = FALSE])
      original <- BayesTools::bt_basis_inputs(a$model, a$draws)
      blocks$intercept <- list(values = original[, nrow(basis), drop = FALSE], labels = "intercept",
                               event = shift$included[, 1L], section = "location")
    }
  }
  for (term in c(unique(a$design$terms), if (is.null(a$scale) && is.null(a$component_scale)) "tau")) {
    display <- .display(object, term, standardized = location_basis)
    if (term == "tau" && length(a$mv$switches)) display$labels <- "tau_slab"
    section <- if (a$has_mods && term != "tau") "location" else "common"
    blocks[[term]] <- list(values = display$values, labels = display$labels,
                           event = a$events[, term], section = section)
  }
  if ("rho" %in% names(a$priors)) {
    values <- a$draws[, "rho", drop = FALSE]
    defined <- .correlation_defined(a, "rho")
    if (!is.null(defined)) values[!defined, ] <- NA_real_
    blocks$rho <- list(values = values, labels = "rho",
                       event = if (is.null(defined)) a$events[, "rho"] else defined,
                       section = if (is.null(defined)) "common" else "random")
  }
  fallback <- c(if (location_basis) "mods", if (scale_basis) "scale")
  if (!is.null(a$scale)) blocks <- c(blocks, .scale_display(a, scale_basis))
  if (!is.null(a$component_scale)) {
    components <- .component_scale_display(a, standardized)
    fallback <- c(fallback, attr(components, "standardized", exact = TRUE))
    blocks <- c(blocks, components)
  }
  shared_alloc <- length(a$mv$blocks) > 1L && is.null(a$mv$structure) &&
    is.null(a$scale) && is.null(a$component_scale) && !length(a$mv$switches) &&
    !length(a$mv$component_plan$gates)
  if ((length(a$mv$switches) || !is.null(a$mv$component_plan)) && length(a$mv$blocks) > 1L) {
    coordinates <- .random_quantities(a, standardized)
    for (key in names(a$mv$blocks)) {
      if (shared_alloc && is.null(.effect_plan(a, match(key, names(a$mv$blocks))))) next
      label <- paste0("tau(", key, ")")
      id <- if (!is.null(a$component_scale)) {
        j <- match(key, names(a$mv$blocks))
        a$component_scale$roots[[a$component_scale$block_root[j]]]$id
      } else if (key %in% names(a$mv$switches)) a$mv$switches[[key]] else "tau"
      selected <- if (shared_alloc) {
        startsWith(colnames(coordinates), paste0(key, ": tau(")) |
          startsWith(colnames(coordinates), paste0(key, ": rho"))
      } else {
        colnames(coordinates) == label | startsWith(colnames(coordinates), paste0(key, ": tau(")) |
          startsWith(colnames(coordinates), paste0(key, ": rho"))
      }
      if (!any(selected)) next
      tag <- if (id %in% names(blocks)) paste0("block:",key) else id
      blocks[[tag]] <- list(values = coordinates[, selected, drop = FALSE], labels = colnames(coordinates)[selected],
                            event = .block_active(a,key), section = "random")
    }
    if (!shared_alloc) {
      blocks$total <- list(values = coordinates[, "tau_total", drop = FALSE], labels = "tau_total",
                           event = if (is.null(a$component_scale)) .heterogeneity_event(a) else
                             rowSums(a$events[, vapply(a$component_scale$roots, function(x) x$id, ""), drop = FALSE]) > 0,
                           section = "random")
    }
  }
  if (!is.null(a$mv$structure)) {
    coordinates <- .random_quantities(a, standardized)
    labels <- colnames(coordinates)
    selected <- startsWith(labels, "tau(") | startsWith(labels, "rho(") |
      startsWith(labels,"rho_total(") | labels == "rho"
    id <- if (is.null(a$component_scale)) "tau" else a$component_scale$roots[[1L]]$id
    blocks$random <- list(values = coordinates[, selected, drop = FALSE], labels = labels[selected],
                          event = a$events[, id], section = "random")
  }
  blocks <- .variance_summary_blocks(blocks, a, standardized)
  result <- c(blocks, .bias_blocks(a))
  if (!standardized && length(fallback)) attr(result, "standardized") <- fallback
  result
}

# Fitted variance shares and indexed multipliers are native model
# quantities. Absolute SDs on a transformed predictor basis are additional
# derived estimates, conditional on their own component event.
.variance_summary_blocks <- function(blocks, a, standardized) {
  if (isTRUE(a$mv$independent)) {
    for (id in names(blocks)) {
      if (blocks[[id]]$section != "random") next
      blocks[[id]]$labels <- vapply(blocks[[id]]$labels, function(label) {
        .component_coordinate(a$mv, label, public = TRUE)
      }, "", USE.NAMES = FALSE)
    }
  }
  if (!length(a$mv$blocks) || !is.null(a$scale) || !is.null(a$component_scale) ||
      length(a$mv$switches) || length(a$mv$component_plan$gates)) return(blocks)
  plan <- a$mv$structure
  if (is.null(plan) && length(a$mv$blocks) == 1L) return(blocks)
  if (.is_auto_nested_multiform(a)) {
    owners <- a$mv$component_plan$owners
    top_labels <- a$mv$component_names
    if (length(top_labels) != max(owners)) top_labels <- paste("component", seq_len(max(owners)))
    variances <- .block_variances(a, .prediction_scales(a))
    form_var <- do.call(cbind, lapply(seq_along(top_labels), function(f) {
      rowSums(variances[, owners == f, drop = FALSE])
    }))
    alloc_top <- .allocation_measures(a, form_var, top_labels)
    top_cols <- c("tau_total", paste0("tau2_prop(", top_labels, ")"))
    blocks$rho <- NULL
    blocks$tau <- list(values = do.call(cbind, alloc_top[top_cols]), labels = top_cols,
                       event = a$events[, "tau"], section = "common", variance = TRUE)
    for (f in seq_along(top_labels)) {
      sub_idx <- which(owners == f)
      if (length(sub_idx) <= 1L) next
      sub_keys <- names(a$mv$blocks)[sub_idx]
      sub_alloc <- .allocation_measures(a, variances[, sub_idx, drop = FALSE], sub_keys)
      sub_cols <- c("tau_total", paste0("tau2_prop(", sub_keys, ")"))
      sub_labels <- paste0(top_labels[f], ": ", sub_cols)
      blocks[[paste0("alloc:", top_labels[f])]] <- list(
        values = do.call(cbind, sub_alloc[sub_cols]), labels = sub_labels,
        event = a$events[, "tau"], section = "random", variance = TRUE
      )
    }
    return(blocks)
  }
  coordinates <- .random_quantities(a, standardized, public = TRUE)
  labels <- colnames(coordinates)
  if (is.null(plan)) {
    display <- c("tau_total", grep("^tau2_prop[(]", labels, value = TRUE))
    blocks$rho <- NULL
  } else {
    indexed <- plan$type %in% c("cs","hcs","ar","har","car")
    indicator_basis <- all(plan$Z %in% c(0, 1)) && all(rowSums(plan$Z) == 1)
    root <- if ("tau_common" %in% labels) "tau_common" else "tau"
    split <- if (indexed || indicator_basis) "^tau2_mult[(]" else "^tau2_prop[(]"
    display <- c(root, grep(split, labels, value = TRUE))
    if (length(plan$units)) {
      if (length(.sd_labels(plan))==1L) display <- paste0("tau(",.sd_labels(plan),")")
      display <- c(display, intersect(.exchangeable_labels(plan), labels))
      blocks$random <- NULL
    } else if ((indexed || indicator_basis) && !"tau" %in% names(a$model$gates)) {
      cor_labels <- grep("^rho($|[(])", labels, value = TRUE)
      display <- c(display, cor_labels)
      blocks$random <- NULL
    } else if (indexed || indicator_basis) {
      selected <- grep("^rho($|[(])", labels, value = TRUE)
      if (length(selected)) blocks$random <- list(values=coordinates[,selected,drop=FALSE],
        labels=selected,event=a$events[,"tau"],section="random")
      else blocks$random <- NULL
    }
  }
  blocks$tau <- list(values=coordinates[,display,drop=FALSE],labels=display,
                     event=a$events[,"tau"],section="common",variance=TRUE)
  blocks
}

.bias_blocks <- function(a) {
  blocks <- list()
  if (!is.null(a$bias)) {
    branch <- a$bias$kind[a$draws[, "bias_indicator"]]
    if ("selection" %in% a$bias$kind) {
      # A single two-sided mechanism uses the first half of the symmetric
      # one-sided grid, including its central bin. Mixtures use the full grid.
      mechanism <- a$bias$branches[[1L]]
      two <- !a$averaged && length(a$bias$branches) == 1L && identical(mechanism$side, "two-sided")
      cuts <- sprintf("%.12g", if (two) c(0, mechanism$steps, 1) else a$bias$cuts)
      bins <- seq_len(length(cuts) - 1L)
      labels <- paste0("omega[", cuts[bins], ",", cuts[bins + 1L], "]")
      values <- a$draws[, sprintf("omega[%d]", bins), drop = FALSE]
      blocks$omega <- list(values = values, labels = labels, event = branch == "selection", section = "bias",
                           side = if (two) "two-sided" else "one-sided")
    }
    for (term in intersect(c("PET", "PEESE"), a$bias$kind)) {
      blocks[[term]] <- list(values = a$draws[, term, drop = FALSE], labels = term,
                             event = branch == term, section = "bias")
    }
  }
  blocks
}

coef.brma <- function(object, ...) {
  .no_dots(...)
  a <- .analysis(object)
  blocks <- .summary_blocks(object, a, FALSE)
  result <- numeric()
  bias_added <- FALSE
  for (key in names(a$mv$gate_labels)) {
    result[paste0("tau(",.gate_label(a$mv,key),") (inclusion)")] <- mean(a$events[,key])
  }
  for (term in names(blocks)) {
    block <- blocks[[term]]
    prefix <- switch(block$section, location = "(mu) ", scale = "(log_tau) ", "")
    if (term %in% names(a$fit$model$gates) && !term %in% names(a$mv$gate_labels)) {
      name <- if (block$section == "scale") sub("^scale:", "", term) else
        if (!a$has_mods && term == "intercept") "mu" else term
      result[paste0(prefix, name, " (inclusion)")] <- mean(block$event)
    }
    if (block$section == "bias" && a$averaged && !bias_added &&
        any(a$bias$alternative) && any(!a$bias$alternative)) {
      result["bias (inclusion)"] <- mean(a$events[, "bias"])
      bias_added <- TRUE
    }
    means <- colMeans(block$values, na.rm = block$section == "random" || isTRUE(block$variance))
    means[is.nan(means)] <- NA_real_
    result <- c(result, stats::setNames(means, paste0(prefix, block$labels)))
  }
  attr(result, "warnings") <- .report_note(blocks)
  result
}

.estimate_table <- function(blocks, probs, chain, condition, diagnostics, title) {
  if (!length(blocks)) return(list())
  labels <- unlist(lapply(blocks, function(b) b$labels), use.names = FALSE)
  if (anyDuplicated(labels)) .invalid("Several reported coefficients have the same display label.")
  rows <- lapply(blocks, function(block) {
    values <- block$values
    if (condition) values <- values[block$event, , drop = FALSE]
    do.call(rbind, lapply(seq_len(ncol(values)), function(i) {
      x <- values[, i]
      defined <- if (block$section == "random" || isTRUE(block$variance)) !is.na(x) else rep(TRUE, length(x))
      if (!all(defined)) x <- x[defined]
      row <- if (length(x)) {
        c(Mean = mean(x), SD = stats::sd(x), stats::setNames(
          stats::quantile(x, probs, names = FALSE, type = 7), as.character(probs)))
      } else {
        stats::setNames(rep(NA_real_, 2L + length(probs)), c("Mean", "SD", as.character(probs)))
      }
      if (!condition && diagnostics) {
        # The retained subsequence is not a trace on the original MCMC time grid.
        stats <- if (all(defined)) .chain_stats(x, chain) else .chain_stats(numeric(), integer())
        row <- c(row, stats)
      }
      row
    }))
  })
  table <- as.data.frame(do.call(rbind, unname(rows)), optional = TRUE)
  rownames(table) <- labels
  attr(table, "title") <- if (condition) paste("Conditional", title) else title
  attr(table, "parameters") <- labels
  attr(table, "intervals") <- as.character(probs)
  if (anyNA(table$Mean)) {
    attr(table, "warnings") <- paste("No draws satisfy the inclusion event for",
                                      paste(labels[is.na(table$Mean)], collapse = ", "))
  }
  for (block in blocks) {
    if (!is.null(block$side)) {
      attr(table, "footnotes") <- c(
        attr(table, "footnotes"),
        paste0("P-value intervals for publication bias weights omega correspond to ", block$side, " p-values.")
      )
    }
    if (block$section != "random" && !isTRUE(block$variance)) next
    values <- if (condition) block$values[block$event, , drop = FALSE] else block$values
    counts <- colSums(!is.na(values))
    partial <- counts < nrow(values)
    if (any(partial)) {
      notes <- paste(block$labels[partial], "defined for", counts[partial], "of", nrow(values),
                     "draws with both random-effect SDs positive.")
      attr(table, "warnings") <- c(attr(table, "warnings"), notes)
    }
  }
  table
}

# One observed state against all the others. Only the component summary
# reports a one-opposite-draw bound when a chain visits just one side.
.inclusion_row <- function(event, prior, chain, diagnostics, bounded = FALSE) {
  p <- mean(event)
  q <- p
  op <- NA_character_
  error <- NA_real_
  if (bounded && (p == 0 || p == 1)) {
    if (length(event) < 2L) {
      q <- NA_real_
    } else {
      op <- if (p == 0) "<" else ">"
      q <- if (p == 0) 1 / length(event) else 1 - 1 / length(event)
    }
  }
  log_bf <- if (prior > 0 && prior < 1) stats::qlogis(q) - stats::qlogis(prior) else NA_real_
  if (diagnostics && p > 0 && p < 1) {
    error <- 100 * unname(.chain_stats(event, chain)["MCMC_error"]) / (p * (1 - p))
  }
  list(prior = prior, posterior = p, log_bf = log_bf, error = error, bound = op)
}

.inclusion_table <- function(rows, title, diagnostics, logBF = FALSE, BF01 = FALSE) {
  if (!length(rows)) return(list())
  column <- function(id) vapply(rows, `[[`, numeric(1L), id, USE.NAMES = FALSE)
  odds <- column("log_bf")
  signs <- vapply(rows, `[[`, "", "bound", USE.NAMES = FALSE)
  if (BF01) {
    odds <- -odds
    signs <- as.character(ifelse(signs == ">", "<", ">"))
  }
  value <- if (logBF) odds else exp(odds)
  table <- data.frame(prior_prob = column("prior"), post_prob = column("posterior"),
                      inclusion_BF = value, row.names = names(rows))
  if (diagnostics) table$BF_error_percent <- column("error")
  attr(table$inclusion_BF, "bound_operator") <- signs
  attr(table$inclusion_BF, "logBF") <- logBF
  attr(table$inclusion_BF, "BF01") <- BF01
  attr(table, "title") <- title
  attr(table, "parameters") <- rownames(table)
  table
}

.component_name <- function(key) {
  switch(key, intercept = "Effect", tau = "Heterogeneity", bias = "Publication Bias",
         paste0("Location: ", key))
}

summary.brma <- function(object, probs = c(0.025, 0.5, 0.975), include_mcmc_diagnostics = TRUE,
                         standardized_coefficients = FALSE, conditional = FALSE,
                         logBF = FALSE, BF01 = FALSE, ...) {
  .no_dots(...)
  a <- .analysis(object)
  diagnostics <- .flag(include_mcmc_diagnostics, "include_mcmc_diagnostics")
  .flag(standardized_coefficients, "standardized_coefficients")
  .flag(logBF, "logBF")
  .flag(BF01, "BF01")
  if (.flag(conditional, "conditional") && !a$averaged) {
    .invalid("'conditional' summaries are available only for RoBMA objects.")
  }
  if (!is.numeric(probs) || !is.null(dim(probs)) || !length(probs) ||
      any(!is.finite(probs) | probs < 0 | probs > 1) || anyDuplicated(as.character(probs))) {
    .invalid("Supply distinct, finite interval probabilities between zero and one.")
  }

  component <- moderator <- scale_terms <- random_terms <- list()
  if (a$averaged) {
    mass <- a$fit$model$inclusion
    if (!is.null(a$bias)) mass["bias"] <- sum(a$bias$prior[a$bias$alternative])
    for (key in intersect(c("intercept", "tau", "bias", names(mass)), names(mass))) {
      if (mass[[key]] == 0 || mass[[key]] == 1) next
      row <- .inclusion_row(a$events[, key], mass[[key]], a$chain, diagnostics, bounded = TRUE)
      if (key %in% c("intercept", "tau", "bias")) {
        component[[.component_name(key)]] <- row
      } else if (key %in% vapply(a$component_scale$roots, function(x) x$id, "")) {
        random_terms[[substring(key,5L)]] <- row
      } else if (key %in% names(a$mv$gate_labels)) {
        random_terms[[.gate_label(a$mv,key)]] <- row
      } else if (startsWith(key, "scale:")) scale_terms[[substring(key,7L)]] <- row else moderator[[key]] <- row
    }
  }
  blocks <- .summary_blocks(object, a, standardized_coefficients)
  estimates <- function(section, title, given = FALSE) {
    if (given && !conditional) return(list())
    keep <- vapply(blocks, function(b) b$section == section, logical(1))
    .estimate_table(blocks[keep], probs, a$chain, given, diagnostics, title)
  }
  common <- if (a$has_mods) "Common Estimates" else "Estimates"
  result <- structure(list(
    name = .analysis_title(a),
    measure = a$measure,
    known_v_backend = list(known_v = !is.null(a$V), known_v_parameterization = a$mv$mode,
                           known_v_effective_backend = a$mv$backend, known_v_parameterization_requested = a$mv$mode),
    inclusion_components = .inclusion_table(component, "Component Inclusion", diagnostics, logBF, BF01),
    inclusion_mods = .inclusion_table(moderator, "Meta-Regression Inclusion", diagnostics, logBF, BF01),
    inclusion_scale = .inclusion_table(scale_terms, "Scale Inclusion", diagnostics, logBF, BF01), inclusion_random = .inclusion_table(random_terms, "Random Effects Inclusion", diagnostics, logBF, BF01),
    estimates = estimates("common", common),
    estimates_conditional = estimates("common", common, TRUE),
    estimates_mods = estimates("location", "Meta-Regression"),
    estimates_mods_conditional = estimates("location", "Meta-Regression", TRUE),
    estimates_scale = estimates("scale", "Scale Regression"), estimates_scale_conditional = estimates("scale", "Scale Regression", TRUE),
    estimates_random = estimates("random", "Random Effects"), estimates_random_conditional = estimates("random", "Random Effects", TRUE),
    estimates_bias = estimates("bias", "Publication Bias"),
    estimates_bias_conditional = estimates("bias", "Publication Bias", TRUE)
  ), class = "summary.brma")
  attr(result, "original_scale_unavailable") <- .report_note(blocks)
  if (.selected(a)) {
    declarations <- lapply(Filter(function(b) b$kind == "selection", a$bias$branches), function(b) b$model)
    result$selection_model <- if (length(unique(declarations)) == 1L) declarations[[1L]] else declarations
    result$selection_sampling <- selection_sampler_info(fit = object)
  }
  result
}

# Model summaries are over the declared model space. In particular a
# component has a probability even if the sampler never visited it.
.fmt_prior_num <- function(x, digits = 2L) {
  vapply(x, function(v) {
    if (!is.finite(v) || v == 0) return(format(v, trim = TRUE))
    threshold <- 10^(-(digits - 1L))
    val <- if (abs(v) >= threshold) round(v, digits) else signif(v, digits)
    format(val, trim = TRUE)
  }, "")
}

.law_default_bounds <- function(law) {
  switch(law$distribution,
    gamma = , invgamma = , exponential = , exp = , lognormal = , weibull = , invchi = , f = c(0, Inf),
    beta = c(0, 1),
    uniform = {
      lo <- if (!is.null(law$parameters$lower)) law$parameters$lower else law$parameters$a
      hi <- if (!is.null(law$parameters$upper)) law$parameters$upper else law$parameters$b
      c(lo, hi)
    },
    c(-Inf, Inf)
  )
}

.law_is_truncated <- function(law) {
  if (identical(law$distribution, "point")) return(FALSE)
  if (is.null(law$lower) || is.null(law$upper) || length(law$lower) != 1L || length(law$upper) != 1L) {
    return(FALSE)
  }
  if (is.na(law$lower) || is.na(law$upper)) return(FALSE)
  def <- .law_default_bounds(law)
  if (length(def) != 2L || anyNA(def)) return(FALSE)
  lo_diff <- !identical(law$lower, def[1L]) &&
    !(is.finite(law$lower) && is.finite(def[1L]) && abs(law$lower - def[1L]) <= 1e-12)
  hi_diff <- !identical(law$upper, def[2L]) &&
    !(is.finite(law$upper) && is.finite(def[2L]) && abs(law$upper - def[2L]) <= 1e-12)
  lo_diff || hi_diff
}

.law_label <- function(law, contrast = NULL, digits = 2) {
  if (inherits(law,"bt_mixture")) {
    return(paste(vapply(law$laws,.law_label,"",contrast=contrast,digits=digits), collapse=" / "))
  }
  if (inherits(law, "bt_correlation")) return(paste(law$parameters$link, .law_label(law$parameters$base, digits = digits)))
  if (inherits(law,"structured_law")) return(if (law$distribution=="ordered") "Ordered" else law$family)
  number <- function(x) .fmt_prior_num(x, digits)
  dist <- law$distribution
  params <- law$parameters
  if (identical(dist, "t") && isTRUE(all.equal(params$df, 1))) {
    dist <- "cauchy"
    params <- params[setdiff(names(params), "df")]
  }
  family <- switch(dist, point = "Spike", normal = "Normal", t = "Student-t",
                   cauchy = "Cauchy", laplace = "Laplace", lognormal = "Lognormal",
                   gamma = "Gamma", invgamma = "InvGamma", exponential = , exp = "Exp",
                   beta = "Beta", uniform = "Uniform", moment = "MOM",
                   invmoment = "iMOM", dist)
  prefix <- if (is.null(contrast)) "" else switch(contrast,
    meandif = "mean difference contrast: m", orthonormal = "orthonormal contrast: m",
    paste0(contrast, " contrast: "))
  bounds <- if (.law_is_truncated(law)) {
    paste0("[", number(law$lower), ", ", number(law$upper), "]")
  } else ""
  paste0(prefix, family, "(", paste(vapply(params, number, ""), collapse = ", "), ")", bounds)
}

.model_axes <- function(a) {
  axes <- list()
  for (term in names(a$fit$model$inclusion)) {
    id <- names(a$priors)[match(term, a$group)]
    contrast <- if (term %in% names(a$design$contrast)) a$design$contrast[[term]]
    p <- a$fit$model$inclusion[[term]]
    if (id %in% names(a$model$mixtures)) {
      components <- .coordinate_prior(a,id)
      labels <- vapply(components,function(z) .law_label(z$law,contrast),"")
      mass <- vapply(components,function(z) z$mass,0)
      n_null <- if (is.null(a$nulls[[id]])) 0L else max(1L,length(a$nulls[[id]]$laws))
      axes[[term]] <- list(states=seq_along(labels), prior=mass, labels=make.unique(labels),
                           null=seq_along(labels)<=n_null)
      next
    }
    labels <- .law_label(a$priors[[id]], contrast)
    if (p < 1) labels <- c(.law_label(a$nulls[[id]], contrast), labels)
    axes[[term]] <- list(states = if (p < 1) 1:2 else 2L,
                         prior = if (p < 1) c(1 - p, p) else 1, labels = labels)
  }
  if (!is.null(a$bias)) {
    labels <- vapply(a$bias$branches, function(b) {
      if (b$kind == "none") return("None")
      if (b$kind != "selection") return(b$kind)
      steps <- sub("^0", "", sprintf("%.12g", b$steps))
      paste0("omega[", b$side, ": ", paste(steps, collapse = ", "), "]")
    }, "")
    axes$bias <- list(states = seq_along(labels), prior = a$bias$prior, labels = make.unique(labels))
  }
  axes[colnames(a$events)]
}


summary_models.default <- function(object, ...) {
  .invalid("Model probabilities require a model-averaged analysis.")
}

summary_models.RoBMA <- function(object, type = "marginal", include_mcmc_diagnostics = TRUE, ...) {
  .no_dots(...)
  a <- .analysis(object)
  diagnostics <- .flag(include_mcmc_diagnostics, "include_mcmc_diagnostics")
  if (!is.character(type) || length(type) != 1L || !type %in% c("marginal", "individual")) {
    .invalid("Choose either 'marginal' or 'individual' model probabilities.")
  }
  axes <- .model_axes(a)
  hidden <- unique(c(names(a$mv$component_plan$laws), names(a$mv$structure$laws)))
  axes <- axes[!names(axes) %in% hidden]
  title <- function(key) {
    if (key %in% names(a$mv$gate_labels)) return(paste0("Random: ", .gate_label(a$mv, key)))
    if (key == "rho") return("Heterogeneity allocation")
    if (startsWith(key, "scale:")) return(paste0("Scale: ", substring(key,7L)))
    if (key %in% vapply(a$component_scale$roots, function(root) root$id, "")) {
      return(paste0("Random: ", substring(key, 5L)))
    }
    if (key == "tau" && length(a$mv$switches)) return("Heterogeneity slab")
    .component_name(key)
  }
  titles <- vapply(names(axes), title, "", USE.NAMES = FALSE)
  result <- list(name = .analysis_title(a), type = type)
  if (type == "marginal") {
    states <- .model_states(a)
    tables <- lapply(names(axes), function(key) {
      axis <- axes[[key]]
      rows <- lapply(seq_along(axis$states), function(i) {
        .inclusion_row(states[, key] == axis$states[i], axis$prior[i], a$chain, diagnostics)
      })
      names(rows) <- make.unique(axis$labels)
      null <- if (key == "bias") !a$bias$alternative else if (!is.null(axis$null)) axis$null else axis$states == 1L
      table <- .inclusion_table(rows, title(key), diagnostics)
      table$Hypothesis <- ifelse(null, "Null", "Alternative")
      table <- table[c("Hypothesis", setdiff(names(table), "Hypothesis"))]
      attr(table, "title") <- title(key)
      table
    })
    result$marginal <- stats::setNames(tables, titles)
  } else {
    dimensions <- vapply(axes, function(x) length(x$states), integer(1))
    if (prod(dimensions) * length(axes) > .Machine$integer.max) {
      .unsupported("An individual model table of this size")
    }
    grid <- expand.grid(unname(lapply(axes, `[[`, "states")), KEEP.OUT.ATTRS = FALSE)
    labels <- list()
    mass <- rep(1, nrow(grid))
    for (j in seq_along(axes)) {
      axis <- axes[[j]]
      index <- match(grid[[j]], axis$states)
      mass <- mass * axis$prior[index]
      labels[[titles[j]]] <- axis$labels[index]
    }
    if (any(mass == 0)) .unsupported("Individual model probabilities below numerical range")
    groups <- .model_groups(a, names(axes))
    keys <- .model_keys(as.matrix(grid))
    occupied <- match(names(groups), keys)
    if (anyNA(occupied)) .invalid("A sampled state was not declared in the fitted model.")
    membership <- integer(nrow(a$events))
    for (j in seq_along(groups)) membership[groups[[j]]] <- occupied[j]
    rows <- lapply(seq_along(keys), function(i) {
      .inclusion_row(membership == i, mass[i], a$chain, diagnostics)
    })
    names(rows) <- paste("model", seq_along(keys))
    table <- .inclusion_table(rows, "Individual Models", diagnostics)
    table <- data.frame(labels, table, check.names = FALSE, row.names = names(rows))
    attr(table, "title") <- "Individual Models"
    result$individual <- table
  }
  structure(result, class = "summary_models.RoBMA")
}

# Numeric export keeps the unrounded estimates, orientation and bound signs.
.summary_frame <- function(tables, row.names, stringsAsFactors) {
  .flag(stringsAsFactors, "stringsAsFactors")
  tables <- Filter(is.data.frame, tables)
  if (!length(tables)) return(data.frame())
  frames <- lapply(names(tables), function(name) {
    table <- tables[[name]]
    prob <- match(attr(table, "intervals"), names(table))
    if (length(prob)) names(table)[prob] <- paste0("CI_", names(table)[prob])
    data.frame(component = name, parameter = rownames(table), table,
               stringsAsFactors = FALSE, check.names = FALSE, row.names = NULL)
  })
  fields <- unique(unlist(lapply(frames, names), use.names = FALSE))
  result <- do.call(rbind, lapply(frames, function(frame) {
    for (missing in setdiff(fields, names(frame))) frame[[missing]] <- NA_real_
    frame[fields]
  }))
  if ("inclusion_BF" %in% names(result)) {
    signs <- unlist(lapply(tables, function(tb) {
      bound <- attr(tb$inclusion_BF, "bound_operator")
      if (is.null(bound)) rep(NA_character_, nrow(tb)) else bound
    }), use.names = FALSE)
    attr(result$inclusion_BF, "bound_operator") <- signs
  }
  rownames(result) <- row.names
  if (stringsAsFactors) {
    for (id in names(result)) if (is.character(result[[id]])) result[[id]] <- factor(result[[id]])
  }
  result
}

as.data.frame.summary.brma <- function(x, row.names = NULL, optional = FALSE,
                                       stringsAsFactors = FALSE, ...) {
  .no_dots(...)
  .flag(optional, "optional")
  tables <- list(inclusion = x$inclusion_components, "inclusion location" = x$inclusion_mods,
                 "inclusion scale" = x$inclusion_scale, "inclusion random" = x$inclusion_random,
                 common = x$estimates, "conditional common" = x$estimates_conditional,
                 scale = x$estimates_scale, "conditional scale" = x$estimates_scale_conditional,
                 random = x$estimates_random, "conditional random" = x$estimates_random_conditional,
                 location = x$estimates_mods, "conditional location" = x$estimates_mods_conditional,
                 bias = x$estimates_bias, "conditional bias" = x$estimates_bias_conditional)
  result <- .summary_frame(tables, row.names, stringsAsFactors)
  note <- attr(x, "original_scale_unavailable", exact = TRUE)
  if (!is.null(note)) {
    attr(result, "original_scale_unavailable") <- note
    warning(warningCondition(note, class = "RoBMA_original_scale_unavailable", call = NULL))
  }
  result
}

as.data.frame.brma <- function(x, row.names = NULL, optional = FALSE, stringsAsFactors = FALSE, ...) {
  .no_dots(...)
  as.data.frame(summary(x), row.names = row.names, optional = optional, stringsAsFactors = stringsAsFactors)
}

as.data.frame.summary_models.RoBMA <- function(x, row.names = NULL, optional = FALSE,
                                               stringsAsFactors = FALSE, ...) {
  .no_dots(...)
  .flag(optional, "optional")
  tables <- if (x$type == "individual") list("individual models" = x$individual) else x$marginal
  .summary_frame(tables, row.names, stringsAsFactors)
}

.validate_digits <- function(digits) {
  if (!is.numeric(digits) || length(digits) != 1L || !is.finite(digits) ||
      digits != floor(digits) || digits < 0 || digits > 50) {
    .invalid("Supply an integer digits count between 0 and 50.")
  }
  as.integer(digits)
}

.fmt_bf_values <- function(values, bound = NULL, digits = 3L, scientific = TRUE, log = FALSE, na = "-") {
  BayesTools::bt_format_bf(values, digits = digits, scientific = scientific, log = log,
                           bound = bound, na = na)
}

.print_display_args <- c("quote", "right", "row.names", "max", "na.print",
                         "width", "print.gap", "zero.print")

.check_print_dots <- function(dots, summary_args = character(), extra_display = character()) {
  if (!length(dots)) return(list())
  keys <- names(dots)
  if (is.null(keys) || any(!nzchar(keys))) .invalid("Supply print options by name.")
  if (anyDuplicated(keys)) .invalid("Specify each print option once.")
  allowed_display <- unique(c(.print_display_args, extra_display))
  out <- list()
  for (i in seq_along(keys)) {
    k <- keys[i]
    dm <- pmatch(k, allowed_display)
    sm <- if (length(summary_args)) pmatch(k, summary_args) else NA_integer_
    if (!is.na(sm) && !is.na(dm)) {
      .invalid(paste0("Ambiguous print argument '", k, "'."))
    }
    if (!is.na(sm)) {
      .invalid(paste0("Unsupported print argument '", k, "'. Pass '", summary_args[sm], "' to summary() instead."))
    }
    if (is.na(dm)) .invalid(paste0("Unsupported print argument '", k, "'."))
    canon <- allowed_display[dm]
    if (canon %in% names(out)) .invalid(paste0("Specify '", canon, "' once."))
    out[[canon]] <- dots[[i]]
  }
  out
}

.format_numeric_vec <- function(val, digits = 3L, na = "-") {
  digits <- .validate_digits(digits)
  vr <- ifelse(is.na(val) | !is.finite(val) | abs(val) >= 1e15, val, round(val, digits))
  vr[!is.na(vr) & vr == 0] <- 0
  ifelse(is.na(val), na, formatC(vr, format = "f", digits = digits))
}

.format_robma_table <- function(table, digits = 3L, rename = TRUE, bf_inclusion = TRUE,
                                scientific = TRUE, na = "-") {
  digits <- .validate_digits(digits)
  .flag(scientific, "scientific")
  if (!is.character(na) || length(na) != 1L || is.na(na)) {
    .invalid("Supply one character string for na.print.")
  }
  out <- table
  cols <- names(out)
  new_names <- cols
  bf_excl <- ("inclusion_BF" %in% cols && isTRUE(attr(out[["inclusion_BF"]], "BF01", exact = TRUE))) ||
    any(c("BF01", "log_BF01") %in% cols)
  for (i in seq_along(cols)) {
    nm <- cols[i]
    val <- out[[i]]
    if (nm %in% c("inclusion_BF", "BF", "BF10", "BF01", "log_BF10", "log_BF01")) {
      bound <- attr(val, "bound_operator", exact = TRUE)
      is_log <- nm %in% c("log_BF10", "log_BF01") ||
        (nm == "inclusion_BF" && isTRUE(attr(val, "logBF", exact = TRUE)))
      if (is.numeric(val)) {
        out[[i]] <- .fmt_bf_values(val, bound, digits = digits, scientific = scientific,
                                   log = is_log, na = na)
      }
      if (rename && nm == "inclusion_BF") {
        new_names[i] <- paste0(if (isTRUE(attr(val, "logBF", exact = TRUE))) "Log ",
                               if (isTRUE(attr(val, "BF01", exact = TRUE))) "Exclusion BF" else "Inclusion BF")
      } else if (rename && bf_inclusion && nm == "BF10") {
        new_names[i] <- "Inclusion BF"
      } else if (rename && bf_inclusion && nm == "BF01") {
        new_names[i] <- "Exclusion BF"
      } else if (rename && bf_inclusion && nm == "log_BF10") {
        new_names[i] <- "Log Inclusion BF"
      } else if (rename && bf_inclusion && nm == "log_BF01") {
        new_names[i] <- "Log Exclusion BF"
      } else if (rename && !bf_inclusion && nm == "log_BF10") {
        new_names[i] <- "log(BF10)"
      } else if (rename && !bf_inclusion && nm == "log_BF01") {
        new_names[i] <- "log(BF01)"
      }
      next
    }
    if (!is.numeric(val)) {
      if (is.character(val) || is.factor(val)) {
        ch <- as.character(val)
        ch[is.na(ch)] <- na
        out[[i]] <- ch
      }
      next
    }
    if (nm == "ESS" || is.integer(val)) {
      out[[i]] <- ifelse(is.na(val), na, format(round(val), trim = TRUE, scientific = FALSE))
    } else if (nm == "MCMC_error") {
      mc_digits <- min(50L, digits + 2L)
      out[[i]] <- .format_numeric_vec(val, digits = mc_digits, na = na)
    } else {
      out[[i]] <- .format_numeric_vec(val, digits = digits, na = na)
    }
    if (rename) {
      new_names[i] <- switch(nm,
        prior_prob = "Prior prob.",
        post_prob = "Post. prob.",
        BF_error_percent = if (bf_excl) "error%(Exclusion BF)" else "error%(Inclusion BF)",
        BF_error = "error%(BF)",
        MCMC_error = "error(MCMC)",
        MCMC_SD_error = "error(MCMC)/SD",
        R_hat = "R-hat",
        nm
      )
    }
  }
  names(out) <- new_names
  out
}

.print_formatted_table <- function(display, default_row_names = TRUE, dots = list()) {
  dots$digits <- NULL
  dots$scientific <- NULL
  if (is.null(dots$quote)) dots$quote <- FALSE
  if (is.null(dots$right)) dots$right <- TRUE
  if (is.null(dots$row.names)) dots$row.names <- default_row_names
  do.call(print, c(list(display), dots))
}

.print_estimates <- function(table, digits = 3L, scientific = TRUE, dots = list()) {
  na_str <- if (is.null(dots$na.print)) "-" else dots$na.print
  cat("\n", attr(table, "title"), "\n", sep = "")
  display <- .format_robma_table(table, digits = digits, rename = TRUE,
                                 scientific = scientific, na = na_str)
  .print_formatted_table(display, default_row_names = TRUE, dots = dots)
  footnotes <- attr(table, "footnotes", exact = TRUE)
  if (length(footnotes)) cat(footnotes, sep = "\n")
  notes <- attr(table, "warnings")
  if (length(notes)) cat(notes, sep = "\n")
}

.summary_brma_args <- c("probs", "include_mcmc_diagnostics", "standardized_coefficients",
                        "conditional", "logBF", "BF01")
.summary_models_args <- c("type", "include_mcmc_diagnostics")

print.summary.brma <- function(x, digits = 3L, scientific = TRUE, ...) {
  digits <- .validate_digits(digits)
  .flag(scientific, "scientific")
  dots <- .check_print_dots(list(...), summary_args = .summary_brma_args)
  cat(x$name, "\n", sep = "")
  measure_label <- .measure_display_name(x$measure)
  if (!is.null(measure_label)) cat("Effect-size measure: ", measure_label, "\n", sep = "")
  note <- attr(x, "original_scale_unavailable", exact = TRUE)
  if (!is.null(note)) cat(note, "\n", sep = "")
  for (table in Filter(function(el) is.data.frame(el) && !is.null(attr(el, "title", exact = TRUE)), x)) {
    .print_estimates(table, digits = digits, scientific = scientific, dots = dots)
  }
  invisible(x)
}

print.summary_models.RoBMA <- function(x, digits = 3L, scientific = TRUE, ...) {
  digits <- .validate_digits(digits)
  .flag(scientific, "scientific")
  dots <- .check_print_dots(list(...), summary_args = .summary_models_args)
  tables <- if (x$type == "individual") list(x$individual) else x$marginal
  for (table in tables) .print_estimates(table, digits = digits, scientific = scientific, dots = dots)
  invisible(x)
}

print.brma <- function(x, digits = 3L, scientific = TRUE, ...) {
  digits <- .validate_digits(digits)
  .flag(scientific, "scientific")
  dots <- .check_print_dots(list(...), summary_args = .summary_brma_args)
  do.call(print, c(list(summary(x), digits = digits, scientific = scientific), dots))
  invisible(x)
}


.scale_coordinates <- function(a, standardized) {
  design <- a$scale
  ids <- design$ids
  Z <- a$draws[, c("tau", ids[-1L]), drop = FALSE]
  # Transform the positive slab and relative slopes separately. A
  # switched-off intercept contributes exact zero even after recentering.
  sd <- Z[, 1L]
  Z[,1L] <- 0
  if (!standardized) Z <- Z %*% t(bt_basis(design))
  Z[,1L] <- sd * exp(Z[,1L])
  colnames(Z) <- ids
  Z
}

.scale_display <- function(a, standardized) {
  design <- a$scale
  Z <- .scale_coordinates(a, standardized)
  blocks <- list()
  for (term in unique(design$terms)) {
    idx <- which(design$terms == term)
    key <- if (term == "intercept") "tau" else paste0("scale:",term)
    if (term == "intercept") {
      vals <- Z[, idx, drop = FALSE]
      labels <- "exp(intercept)"
    } else {
      map <- .term_matrix(a, term, standardized = TRUE, d = design)
      vals <- Z %*% t(map)
      labels <- rownames(map)
    }
    blocks[[key]] <- list(values=vals, labels=labels, event=a$events[,key], section="scale")
  }
  blocks
}
