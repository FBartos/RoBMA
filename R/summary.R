# The terms whose indicator records the component of a mixture prior. Each
# coefficient of a factor has its own component, so that the indicator of a
# factor is its inclusion, also with two levels.
# Model and estimand in `.model_states()`.
.mixture_terms <- function(a) {
  designs <- c(list(a$model$design, a$model$scale), lapply(a$model$component_scales, `[[`, "design"))
  scalar <- function(id) {
    if (sum(a$model$groups == a$model$groups[[id]]) != 1L) return(FALSE)
    !any(vapply(designs, function(d) {
      id %in% d$ids && any(d$columns[id, colnames(d$columns) %in% names(d$levels)] > 0)
    }, NA))
  }
  ids <- names(a$model$mixtures)
  budget <- a$model$structured$budget
  c(unname(a$model$groups[ids[vapply(ids, scalar, NA)]]),
    if (inherits(budget, "bt_total_budget") && inherits(budget$total, "bt_mixture")) budget$id)
}

# Model identity uses sampled states, including the particular bias branch.
# A model may have no draws, or share an inclusion pattern with another one.
# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Joint posterior model membership
#'
#' Identifies models for probability tables, model plots and plug-in funnels.
#'
#' @section Model and estimand of model states:
#' For each posterior row the state is a tuple of gate outcomes,
#' eligible scalar mixture components and the single sampled bias branch.
#' A marginal model event fixes one entry. A joint event fixes the tuple
#' on the requested axes.
#'
#' @section Derivation:
#' 1. Encode ordinary term states as one plus the inclusion indicator.
#'    Factor coordinates share their term's event. For a scalar mixture
#'    with \eqn{k_0} null components encode off choice \eqn{l} by \eqn{l} and
#'    on choice \eqn{j} by \eqn{k_0+j}. Use `bias_indicator` directly.
#' 2. `.model_axes()` assigns the declared masses, including mixture
#'    probabilities times their branch masses. `.model_groups()`
#'    partitions the rows with equal state tuples. A group's empirical
#'    probability is its count divided by the total draw count.
#'
#' @section What must not change:
#' Distinct bias branches can share a hypothesis. Never infer branch
#' identity from numerical equality of sampled parameters.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' * `tests/testthat/test-summary.R`
#' * `tests/testthat/test-draws.R`
#'
#' @param record Prepared analysis.
#' @return A draw by term state matrix.
#' @noRd
.model_states <- function(record) {
  states <- 1L + record$events
  component <- record$fit$total_component
  all_choices <- c(record$fit$choices, if (!is.null(component)) setNames(list(list(on = component)), record$budget$id))
  for (id in names(all_choices)) {
    term <- record$model$groups[[id]]
    if (!term %in% .mixture_terms(record)) next
    active <- record$events[,term]
    choices <- all_choices[[id]]
    if (length(choices$off)) states[!active,term] <- choices$off[!active]
    n_null <- if (is.null(record$nulls[[id]])) 0L else max(1L,length(record$nulls[[id]]$laws))
    states[active,term] <- n_null + if (length(choices$on)) choices$on[active] else 1L
  }
  if (!is.null(record$bias)) states[, "bias"] <- record$draws[, "bias_indicator"]
  states
}

# Model and estimand in `.model_states()`.
.model_keys <- function(states) {
  columns <- lapply(seq_len(ncol(states)), function(j) states[, j])
  do.call(paste, c(columns, list(sep = ":")))
}

# Model and estimand in `.model_states()`.
.model_groups <- function(record, axes = colnames(record$events)) {
  key <- .model_keys(.model_states(record)[, axes, drop = FALSE])
  groups <- split(seq_along(key), factor(key, levels = unique(key)))
  groups[order(lengths(groups), decreasing = TRUE, method = "radix")]
}

# Determine eligibility from the declared branches. A sampled variable
# that happened to stay constant is still eligible for convergence checks.
# Model and estimand in `.assess_chains()`.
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
# Model and estimand in `.assess_chains()`.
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

# Model and estimand in `.assess_chains()`.
.check_chains <- function(record, checks) {
  if (is.null(checks)) return(invisible(NULL))
  if (!is.list(checks) || anyDuplicated(names(checks)) || length(names(checks)) != length(checks) ||
      !all(names(checks) %in% names(formals(set_convergence_checks)))) {
    .invalid("Supply convergence checks from set_convergence_checks().")
  }
  checks <- do.call(set_convergence_checks, checks)
  failed <- .assess_chains(record, checks, !checks$allow_not_assessable)$failed
  if (length(failed)) {
    detail <- paste0(names(failed), " (", failed, ")", collapse = ", ")
    warning(warningCondition(paste0("Convergence checks failed for ", detail,
      ". Inspect the chains before interpreting estimates."), class = "RoBMA_convergence_warning",
      failures = failed, call = NULL))
  }
  invisible(failed)
}

# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Convergence of sampled coordinates and indicators
#'
#' Builds the traces checked when a fit is assessed or updated.
#'
#' @section Model and estimand of posterior chain diagnostics:
#' For posterior chain values \eqn{x_{cj}} assess Monte Carlo error of the
#' mean, error relative to posterior SD, effective sample size and
#' between-chain agreement. A model event uses \eqn{x_{cj}=1\{M_{cj}\in A\}}.
#'
#' @section Derivation:
#' 1. Select the requested monitored coordinates excluding latent and
#'    random monitors. Drop a coordinate fixed to one common point in
#'    every declared branch. Inactive slopes are zero and unselected
#'    reporting weights are one. Map log-weight support by exponentiation.
#' 2. Optionally append gate indicators and one indicator per component
#'    state. Pass `traces` and the retained chain labels to
#'    `BayesTools::bt_chain_stats()`. Pass the results, thresholds and
#'    `required` flag to `BayesTools::bt_check_convergence()`.
#'
#' @section What must not change:
#' A constant sampled trace may still represent an uncertain parameter.
#' Keep the original chain boundaries and unassessable diagnostics.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' * `tests/testthat/test-summary.R`
#'
#' @param record Prepared analysis.
#' @param checks Diagnostic thresholds and monitor choices.
#' @param required Require assessable statistics.
#' @return Convergence assessment with failed checks.
#' @noRd
.assess_chains <- function(record, checks, required = TRUE) {
  traces <- .checked_traces(record, checks$monitor, isTRUE(checks$check_indicators))
  if (!length(unlist(checks[c("max_error", "max_SD_error", "min_ESS", "max_Rhat")]))) traces <- traces[, 0L, drop = FALSE]
  BayesTools::bt_check_convergence(BayesTools::bt_chain_stats(traces, record$chain), checks, required)
}

# The sampled parameters, without those fixed in every branch.
# Model and estimand in `.assess_chains()`.
.checked_traces <- function(record, requested, check_indicators) {
  ids <- setdiff(colnames(record$draws), c("bias_indicator", names(record$latent$laws), names(record$random_monitors)))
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
  ids <- ids[!vapply(ids, function(id) .fixed_coordinate(record, id), logical(1))]
  traces <- record$draws[, ids, drop = FALSE]
  if (!check_indicators) return(traces)
  gates <- names(record$fit$model$gates)
  indicators <- record$events[, gates, drop = FALSE] + 0
  colnames(indicators) <- sprintf("%s_indicator", gates)
  components <- c(.mixture_terms(record), if (length(record$bias$kind) > 1L) "bias")
  states <- if (length(components)) .model_states(record)
  components <- lapply(components, function(key) {
    k <- .component_states(record, key)
    x <- outer(states[, key], k, "==") + 0
    colnames(x) <- sprintf("%s_indicator[%s]", key, k)
    x
  })
  do.call(cbind, c(list(traces, indicators), components))
}

.analysis_title <- function(a) {
  prefix <- if (a$kind == "RoBMA") "Robust Bayesian Model-Averaged" else if (a$averaged) {
    "Bayesian Model-Averaged"
  } else "Bayesian"
  scope <- if (!is.null(a$mv)) "Multivariate" else if (isTRUE(a$multilevel)) "Multilevel" else ""
  fixed_tau <- !a$averaged && is.null(a$scale) && is.null(a$component_scale) && is.null(a$mv) &&
    !is.null(a$priors$tau) && identical(a$priors$tau$distribution, "point") &&
    isTRUE(a$priors$tau$parameters$location == 0)
  has_scale <- !is.null(a$scale) ||
    (!is.null(a$component_scale) && !isTRUE(a$component_scale$explicit) &&
       any(vapply(a$component_scale$roots, function(r) isTRUE(r$targeted) && length(r$ids) > 0L, logical(1L))))
  model <- if (has_scale) {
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

# Declared coding check replacing brittle 0/1 Z heuristics: only indexed
# covariance structures and intercept-free independent categorical designs
# report variance multipliers; all others report variance proportions.
# Model and estimand in `.random_measures()`.
.is_independent_cell_plan <- function(plan) {
  if (is.null(plan)) return(FALSE)
  if (plan$type %in% c("cs", "hcs", "ar", "har", "car")) return(TRUE)
  d <- plan$design
  if (is.null(d) || "intercept" %in% d$terms || !length(d$levels)) return(FALSE)
  all(vapply(unique(d$terms), function(tm) {
    axes <- strsplit(tm, ":", fixed = TRUE)[[1L]]
    all(axes %in% names(d$levels)) &&
      all(unlist(d$term_contrast[[tm]]) == "independent")
  }, logical(1L)))
}

# The labels with the given prefix whose remaining part matches a pattern.
# A longer name in `owners` that starts in the same way has its own labels.
.owned_labels <- function(labels, prefix, pattern, owners) {
  longer <- paste0(owners, ": ")
  longer <- longer[startsWith(longer, prefix) & nchar(longer) > nchar(prefix)]
  other <- vapply(labels, function(label) any(startsWith(label, longer)), NA)
  labels[startsWith(labels, prefix) & !other & grepl(pattern, substring(labels, nchar(prefix) + 1L))]
}

# Select compact D2a summary quantities for one structured random-effect block.
# Model and estimand in `.summary_blocks()`.
# `omitted` are the quantities without one value in original units.
.compact_plan_columns <- function(a, plan, labels, prefix = "", include_anchor = TRUE, coding = "effects", omitted = character()) {
  pref <- function(x) if (nzchar(prefix)) paste0(prefix, x) else x
  owners <- .random_owners(a)
  sd_lbls <- .sd_labels(plan)
  # Single non-intercept coefficient (e.g. us(0 + g | study) with 2-level treatment):
  # report tau(c) only, without duplicating tau. The overall SD accompanies an SD
  # that differs between the levels.
  if (length(sd_lbls) == 1L && !identical(sd_lbls[1L], "intercept")) {
    if (!include_anchor) return(character(0))
    sds <- pref(.sd_names(plan, coding))
    total <- if (!all(sds %in% setdiff(labels, omitted))) utils::head(intersect(pref(c("tau", "tau_common")), labels), 1L)
    return(c(total, intersect(sds, labels)))
  }
  heterogeneous <- length(sd_lbls) > 1L && plan$type %in% c("us", "diag", "hcs", "har")
  # Homogeneous structures (cs, ar, car, id)
  if (!heterogeneous) {
    out <- character(0)
    if (include_anchor) {
      if (pref("tau") %in% labels) out <- c(out, pref("tau"))
    }
    return(unique(c(out, .owned_labels(labels, prefix, "^rho($|_total[(]|[(])", owners))))
  }
  # Heterogeneous structures (us, diag, hcs, har)
  out <- character(0)
  if (include_anchor) {
    root_lbl <- if (pref("tau_common") %in% labels) pref("tau_common") else pref("tau")
    if (root_lbl %in% labels) out <- c(out, root_lbl)
  }
  is_cells <- .is_independent_cell_plan(plan)
  out <- c(out, .owned_labels(labels, prefix, if (is_cells) "^tau2_mult[(]" else "^tau2_prop[(]", owners))
  unique(c(out, .owned_labels(labels, prefix, "^rho($|_total[(]|[(])", owners)))
}

# The draws that include the intercept that centered predictors define in a
# formula without one. NULL if there is none.
# Model and estimand in `.summary_blocks()`.
.induced_intercept_event <- function(a) {
  row <- .induced_intercept(a)
  if (!is.null(row)) BayesTools::bt_project(a$fit, row)$included[, 1L]
}

# Display every term through the same map used by marginal inference. Bias
# slopes and weights use their own branch-specific conditioning events.
# compact = TRUE applies D1A/D2a/D3a summary conventions; compact = FALSE
# retains derived random SDs/allocations for coef.brma(). They have no event.
# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Posterior values and conditioning events
#'
#' Builds the coordinates used by `summary.brma()`, `coef.brma()` and draw exports.
#'
#' @section Model and estimand of reported parameters:
#' A reported coordinate \eqn{h(\theta,M)} has the posterior law over
#' all defined rows, or the law conditional on its inclusion event \eqn{A}.
#' Location coefficients are contrasts in the requested design basis,
#' scale terms are SD intercepts or log-SD contrasts, and random terms
#' are the coordinates of `.random_measures()`.
#'
#' @section Derivation:
#' 1. Resolve location contrasts in the reporting basis with `.reported_terms()`,
#'    as effects of levels or design columns. All levels of
#'    a factor use its term gate. If recentering induces an intercept,
#'    pass its basis row and fit to `BayesTools::bt_project()` for the
#'    event, and the model and draws to `BayesTools::bt_basis_inputs()`
#'    for the transformed coefficient.
#' 2. Use `.scale_coordinates()` for the scale regression. For a cluster
#'    split use inclusion of the allocation and positive total SD. Pair
#'    block SDs and multipliers with block inclusion. For shares use the
#'    relevant split and `.share_active()` or the positive root where
#'    appropriate. Correlations require defined variances. Keep local
#'    and global denominators separate.
#' 3. For PET, PEESE or selection weights use the event that the sampled
#'    branch has that mechanism. A single two-sided law of a fit without
#'    model averaging reports each symmetric interval once. Model-averaged
#'    fits use the common one-sided grid, even with one weight function.
#'
#' @section What must not change:
#' Evaluate transformations before subsetting. Keep an undefined ratio
#' distinct from a defined point mass. Compact tables retain the same events.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' * `tests/testthat/test-summary.R`
#' * `tests/testthat/test-draws.R`
#' * `tests/testthat/test-round2-architecture.R`
#'
#' @param object Fit.
#' @param a Prepared analysis.
#' @param standardized Use fitted basis.
#' @param compact Collapse repeated coordinates.
#' @param coding Report the effects of levels or the design columns.
#' @return Named value matrices with events and reporting metadata.
#' @noRd
.summary_blocks <- function(object, a, standardized, compact = TRUE, coding = "effects") {
  blocks <- list()
  owners <- .random_owners(a)
  omitted <- if (!standardized && length(a$mv$blocks)) .omitted_quantities(a, coding)
  location_basis <- .report_standardized(a$design, standardized)
  scale_basis <- .report_standardized(a$scale, standardized)
  if (!location_basis && !"intercept" %in% a$design$terms) {
    event <- .induced_intercept_event(a)
    if (!is.null(event)) {
      original <- BayesTools::bt_basis_inputs(a$model, a$draws)
      blocks$intercept <- list(values = original[, ncol(original), drop = FALSE], labels = "intercept",
                               event = event, section = "location", role = "coefficient")
    }
  }
  terms <- .reported_terms(a, a$design, location_basis, coding)
  for (term in names(terms)) {
    blocks[[term]] <- c(terms[[term]], list(event = a$events[, term], term = term,
                                            section = if (a$has_mods) "location" else "common"))
  }

  fallback <- c(if (location_basis) "mods", if (scale_basis) "scale")
  has_mv <- length(a$mv$blocks) > 0L

  # Scale regression blocks (univariate or total-scale .mv)
  if (!is.null(a$scale)) {
    sc_blocks <- .scale_display(a, scale_basis, coding)
    sc_target <- if (length(a$mv$blocks) > 1L) "tau_total" else NULL
    for (nm in names(sc_blocks)) {
      sc_blocks[[nm]]$scale_target <- sc_target
      sc_blocks[[nm]]$scale_id <- "scale"
    }
    blocks <- c(blocks, sc_blocks)
  }

  # Heterogeneity / random-effects blocks
  if (!has_mv) {
    if (is.null(a$scale) && is.null(a$component_scale)) {
      display <- .display(object, "tau", standardized = location_basis)
      blocks$tau <- list(values = display$values, labels = display$labels,
                         event = a$events[, "tau"], section = "common", role = "sd")
    }
    if ("rho" %in% names(a$priors)) {
      values <- a$draws[, "rho", drop = FALSE]
      blocks$rho <- list(values = values, labels = "rho",
                         event = .cluster_allocation_event(a), section = "common", role = "correlation")
    }
  } else if (!is.null(a$component_scale)) {
    if (isTRUE(a$component_scale$explicit)) {
      # Independent explicit SD priors: tau(block)... + correlations, no fabricated total
      coordinates <- .random_quantities(a, standardized, public = TRUE, coding = coding)
      all_lbls <- colnames(coordinates)
      keys <- names(a$mv$blocks)
      divided <- function(root) isTRUE(root$allocated) && length(root$blocks) > 1L
      for (root in Filter(divided, a$component_scale$roots)) {
        owner <- paste0(.scale_root_label(a, root), ": ")
        total <- paste0(owner, "tau_total")
        blocks[[root$id]] <- list(values = coordinates[, total, drop = FALSE], labels = total,
                                  event = .block_active(a, root$blocks), section = "common", variance = TRUE, role = "sd")
        leaves <- .nested_leaf_labels(a$mv, match(root$blocks, keys), .scale_root_label(a, root))
        for (k in seq_along(root$blocks)) {
          share <- paste0(owner, "tau2_prop(", leaves[k], ")")
          blocks[[paste0("share:", root$blocks[k])]] <- list(
            values = coordinates[, share, drop = FALSE], labels = share,
            event = .share_active(a, root$blocks[k], root$blocks) & .root_positive_event(a, root$id),
            section = "common", variance = TRUE, role = "share",
            gated_split = .share_has_competing_gate(a, root$blocks[k], root$blocks))
        }
      }
      for (j in seq_along(keys)) {
        key <- keys[j]
        pub <- .component_labels(a$mv, key)
        plan <- .effect_plan(a, j)
        part <- divided(a$component_scale$roots[[a$component_scale$block_root[j]]])
        if (is.null(plan) && part) next
        pref <- if (length(keys) > 1L) paste0(pub, ": ") else ""
        if (is.null(plan)) {
          sel <- paste0("tau(", pub, ")")
          if (!sel %in% all_lbls && length(keys) == 1L && "tau" %in% all_lbls) sel <- "tau"
          sel <- intersect(sel, all_lbls)
        } else if (length(plan$axis_ids)) {
          # Independent axis SDs: show each axis tau(c) + correlations
          sd_lbls <- paste0(pref, .sd_names(plan, coding))
          cor_lbls <- .owned_labels(all_lbls, pref, "^rho($|_total[(]|[(])", owners)
          # The overall SD accompanies an SD that differs between the levels.
          total <- if (any(sd_lbls %in% omitted)) utils::head(intersect(paste0(pref, c("tau", "tau_common")), all_lbls), 1L)
          sel <- intersect(c(total, sd_lbls, cor_lbls), all_lbls)
        } else {
          anchor <- !part || length(.sd_labels(plan)) > 1L && plan$type %in% c("us", "diag", "hcs", "har")
          sel <- .compact_plan_columns(a, plan, all_lbls, prefix = pref, include_anchor = anchor, coding = coding, omitted = omitted)
          if (!length(sel) && anchor) sel <- intersect(paste0("tau(", pub, ")"), all_lbls)
        }
        if (length(sel)) {
          blocks[[paste0("explicit:", key)]] <- list(
            values = coordinates[, sel, drop = FALSE], labels = sel,
            event = .block_active(a, key), section = "common", variance = TRUE, role = "sd"
          )
        }
      }
    } else {
      # Component-scale regression: unscaled components go ONCE into Common Estimates;
      # scaled components go into their own Scale (tau(<target>)) table with clean rows.
      comp_disp <- .component_scale_display(a, standardized, coding)
      fallback <- c(fallback, attr(comp_disp, "standardized", exact = TRUE))
      coordinates <- .random_quantities(a, standardized, public = TRUE, coding = coding)
      all_lbls <- colnames(coordinates)
      for (root in a$component_scale$roots) {
        pub_lbl <- .scale_root_label(a, root)
        targeted <- isTRUE(root$targeted) && length(root$ids) > 0L
        if (!targeted) {
          # Unscaled component root: show once in Common Estimates, never duplicated in Scale
          if (length(root$blocks) == 1L) {
            bk <- root$blocks[1L]
            pub_bk <- .component_labels(a$mv, bk)
            plan <- .effect_plan(a, match(bk, names(a$mv$blocks)))
            if (is.null(plan)) {
              lbl_sd <- paste0("tau(", pub_bk, ")")
              vals <- if (lbl_sd %in% all_lbls) coordinates[, lbl_sd, drop = FALSE] else comp_disp[[root$id]]$values
              blocks[[root$id]] <- list(values = vals, labels = lbl_sd,
                                        event = a$events[, root$id],
                                        section = "common", variance = TRUE, role = "sd")
            } else {
              pref <- if (length(a$mv$blocks) > 1L) paste0(pub_bk, ": ") else ""
              sel <- .compact_plan_columns(a, plan, all_lbls, prefix = pref, include_anchor = TRUE, coding = coding, omitted = omitted)
              if (length(sel)) {
                is_ratio <- vapply(sel, function(lbl) .infer_param_role(lbl, "sd", owners) %in% c("share", "correlation"), logical(1L))
                if (any(!is_ratio)) {
                  blocks[[root$id]] <- list(values = coordinates[, sel[!is_ratio], drop = FALSE], labels = sel[!is_ratio],
                                            event = a$events[, root$id],
                                            section = "common", variance = TRUE, role = "sd")
                }
                if (any(is_ratio)) {
                  blocks[[paste0("ratio:", root$id)]] <- list(values = coordinates[, sel[is_ratio], drop = FALSE], labels = sel[is_ratio],
                                                              event = .root_positive_event(a, root$id),
                                                              section = "common", variance = TRUE, role = "share")
                }
              }
            }
          } else {
            # Unscaled nested multi-block root: qualify locally when other roots exist
            sub_keys <- root$blocks
            sub_idx <- match(sub_keys, names(a$mv$blocks))
            sub_var <- .block_variances(a, .prediction_scales(a))[, sub_idx, drop = FALSE]
            if (length(a$component_scale$roots) > 1L) {
              sub_short <- .nested_leaf_labels(a$mv, sub_idx, pub_lbl, public = TRUE)
              sub_alloc <- .allocation_measures(a, sub_var, sub_short)
              tot_lbl <- paste0(pub_lbl, ": tau_total")
              share_cols <- paste0("tau2_prop(", sub_short, ")")
              share_labels <- paste0(pub_lbl, ": ", share_cols)
            } else {
              sub_pub <- .component_labels(a$mv, sub_keys)
              sub_alloc <- .allocation_measures(a, sub_var, sub_pub)
              tot_lbl <- "tau_total"
              share_cols <- paste0("tau2_prop(", sub_pub, ")")
              share_labels <- share_cols
            }
            blocks[[root$id]] <- list(
              values = matrix(sub_alloc[["tau_total"]], ncol = 1L, dimnames = list(NULL, tot_lbl)),
              labels = tot_lbl,
              event = a$events[, root$id],
              section = "common", variance = TRUE, role = "sd"
            )
            blocks[[paste0("shares:", root$id)]] <- list(
              values = do.call(cbind, sub_alloc[share_cols]), labels = share_labels,
              event = .root_positive_event(a, root$id), section = "common",
              variance = TRUE, role = "share"
            )
          }
        } else {
          # Scaled component root: dedicated Scale (tau(<target>)) table with clean rows
          root_keys <- c(root$id, unique(root$groups))
          for (rk in root_keys) {
            blk <- comp_disp[[rk]]
            if (is.null(blk)) next
            blk$labels <- if (compact) blk$clean_labels else blk$labels
            blk$scale_target <- paste0("tau(", pub_lbl, ")")
            blk$scale_id <- paste0("scale/", pub_lbl)
            blocks[[rk]] <- blk
          }
          if (length(root$blocks) > 1L) {
            sub_keys <- root$blocks
            sub_idx <- match(sub_keys, names(a$mv$blocks))
            sub_var <- .block_variances(a, .prediction_scales(a))[, sub_idx, drop = FALSE]
            if (length(a$component_scale$roots) > 1L) {
              sub_short <- .nested_leaf_labels(a$mv, sub_idx, pub_lbl, public = TRUE)
              sub_alloc <- .allocation_measures(a, sub_var, sub_short)
              share_cols <- paste0("tau2_prop(", sub_short, ")")
              share_labels <- paste0(pub_lbl, ": ", share_cols)
            } else {
              sub_pub <- .component_labels(a$mv, sub_keys)
              sub_alloc <- .allocation_measures(a, sub_var, sub_pub)
              share_cols <- paste0("tau2_prop(", sub_pub, ")")
              share_labels <- share_cols
            }
            blocks[[paste0("shares:", root$id)]] <- list(
              values = do.call(cbind, sub_alloc[share_cols]), labels = share_labels,
              event = .root_positive_event(a, root$id), section = "common", variance = TRUE, role = "share"
            )
          }
          for (bk in root$blocks) {
            plan <- .effect_plan(a, match(bk, names(a$mv$blocks)))
            if (is.null(plan)) next
            pub_bk <- .component_labels(a$mv, bk)
            pref <- if (length(a$mv$blocks) > 1L) paste0(pub_bk, ": ") else ""
            sel <- .compact_plan_columns(a, plan, all_lbls, prefix = pref, include_anchor = FALSE, coding = coding, omitted = omitted)
            if (length(sel)) {
              is_ratio <- vapply(sel, function(lbl) .infer_param_role(lbl, "sd", owners) %in% c("share", "correlation"), logical(1L))
              if (any(!is_ratio)) {
                blocks[[paste0("block:", bk)]] <- list(
                  values = coordinates[, sel[!is_ratio], drop = FALSE], labels = sel[!is_ratio],
                  event = a$events[, root$id], section = "common", variance = TRUE, role = "sd"
                )
              }
              if (any(is_ratio)) {
                blocks[[paste0("block_ratio:", bk)]] <- list(
                  values = coordinates[, sel[is_ratio], drop = FALSE], labels = sel[is_ratio],
                  event = .root_positive_event(a, root$id), section = "common", variance = TRUE, role = "share"
                )
              }
            }
          }
        }
      }
      if (!compact) {
        # For coef.brma(): also expose derived tau_total / block SDs / covariance coordinates not already included
        existing_lbls <- unlist(lapply(blocks, `[[`, "labels"), use.names = FALSE)
        cand_extra <- c("tau_total",
                        paste0("tau(", .component_labels(a$mv, names(a$mv$blocks)), ")"),
                        grep("(^|: )(tau|rho|rho_total)($|[(])", all_lbls, value = TRUE))
        extra <- setdiff(intersect(unique(cand_extra), all_lbls), existing_lbls)
        if (length(extra)) {
          blocks$derived_random <- list(
            values = coordinates[, extra, drop = FALSE], labels = extra,
            section = "common", variance = TRUE, role = "sd"
          )
        }
      }
    }
  } else {
    # Shared root SD (single-block .mv, multi-block nested/separate/gated/mixed, total-scale .mv)
    coordinates <- .random_quantities(a, standardized, public = TRUE, coding = coding)
    all_lbls <- colnames(coordinates)
    keys <- names(a$mv$blocks)
    pub_keys <- .component_labels(a$mv, keys)
    het_ev <- .heterogeneity_event(a)

    if (length(keys) == 1L) {
      plan <- a$mv$structure
      if (is.null(plan)) {
        if (is.null(a$scale)) {
          display <- .display(object, "tau", standardized = location_basis)
          blocks$tau <- list(values = display$values, labels = "tau",
                             event = a$events[, "tau"], section = "common", role = "sd")
        }
      } else {
        sel <- .compact_plan_columns(a, plan, all_lbls, prefix = "", include_anchor = is.null(a$scale), coding = coding, omitted = omitted)
        if (length(sel)) {
          blk_key <- if (is.null(a$scale)) "tau" else "random_structure"
          is_ratio <- vapply(sel, function(lbl) .infer_param_role(lbl, "sd", owners) %in% c("share", "correlation"), logical(1L))
          ratio_ev <- if (length(plan$axis_ids)) het_ev else .tau_positive_event(a)
          if (any(!is_ratio)) {
            blocks[[blk_key]] <- list(values = coordinates[, sel[!is_ratio], drop = FALSE], labels = sel[!is_ratio],
                                      event = het_ev, section = "common", variance = TRUE, role = "sd")
          }
          if (any(is_ratio)) {
            blocks[[paste0(blk_key, "_ratio")]] <- list(values = coordinates[, sel[is_ratio], drop = FALSE], labels = sel[is_ratio],
                                                        event = ratio_ev, section = "common", variance = TRUE, role = "share")
          }
        }
        if (!compact) {
          extra <- setdiff(grep("^(tau|rho|rho_total)($|[(])", all_lbls, value = TRUE), sel)
          if (length(extra)) {
            blocks$derived_random <- list(values = coordinates[, extra, drop = FALSE], labels = extra,
                                          section = "common", variance = TRUE, role = "sd")
          }
        }
      }
    } else if (.is_auto_nested_multiform(a)) {
      formulas <- a$mv$component_plan$owners
      top_labels <- .canonical_parent_names(a$mv)
      variances <- .block_variances(a, .prediction_scales(a))
      form_var <- do.call(cbind, lapply(seq_along(top_labels), function(f) {
        rowSums(variances[, formulas == f, drop = FALSE])
      }))
      alloc_top <- .allocation_measures(a, form_var, top_labels)
      if (is.null(a$scale)) {
        blocks$tau <- list(values = cbind(tau_total = alloc_top[["tau_total"]]), labels = "tau_total",
                           event = het_ev, section = "common", variance = TRUE, role = "sd")
      }
      for (f in seq_along(top_labels)) {
        col_f <- paste0("tau2_prop(", top_labels[f], ")")
        blocks[[paste0("share:", top_labels[f])]] <- list(
          values = matrix(alloc_top[[col_f]], ncol = 1L, dimnames = list(NULL, col_f)),
          labels = col_f, event = .share_active(a, keys[formulas == f], keys),
          section = "common", variance = TRUE, role = "share",
          gated_split = .share_has_competing_gate(a, keys[formulas == f], keys)
        )
      }
      for (f in seq_along(top_labels)) {
        sub_idx <- which(formulas == f)
        if (length(sub_idx) <= 1L) next
        sub_pub <- .nested_leaf_labels(a$mv, sub_idx, top_labels[f], public = TRUE)
        sub_alloc <- .allocation_measures(a, variances[, sub_idx, drop = FALSE], sub_pub)
        tot_lbl <- paste0(top_labels[f], ": tau_total")
        blocks[[paste0("alloc_total:", top_labels[f])]] <- list(
          values = matrix(sub_alloc[["tau_total"]], ncol = 1L, dimnames = list(NULL, tot_lbl)),
          labels = tot_lbl,
          event = .block_active(a, keys[sub_idx]),
          section = "common", variance = TRUE, role = "sd"
        )
        for (k in seq_along(sub_idx)) {
          scol <- paste0("tau2_prop(", sub_pub[k], ")")
          slbl <- paste0(top_labels[f], ": ", scol)
          blocks[[paste0("alloc_share:", top_labels[f], ":", keys[sub_idx[k]])]] <- list(
            values = matrix(sub_alloc[[scol]], ncol = 1L, dimnames = list(NULL, slbl)),
            labels = slbl,
            event = .share_active(a, keys[sub_idx[k]], keys[sub_idx]),
            section = "common", variance = TRUE, role = "share",
            gated_split = .share_has_competing_gate(a, keys[sub_idx[k]], keys[sub_idx])
          )
        }
      }
      for (j in seq_along(keys)) {
        plan <- .effect_plan(a, j)
        if (is.null(plan)) next
        pub <- pub_keys[j]
        pref <- paste0(pub, ": ")
        heterogeneous <- length(.sd_labels(plan)) > 1L && plan$type %in% c("us", "diag", "hcs", "har")
        sel <- .compact_plan_columns(a, plan, all_lbls, prefix = pref, include_anchor = heterogeneous, coding = coding, omitted = omitted)
        if (length(sel)) {
          is_ratio <- vapply(sel, function(lbl) .infer_param_role(lbl, "sd", owners) %in% c("share", "correlation"), logical(1L))
          blk_ev <- .block_active(a, keys[j])
          if (any(!is_ratio)) {
            blocks[[paste0("block:", keys[j])]] <- list(
              values = coordinates[, sel[!is_ratio], drop = FALSE], labels = sel[!is_ratio],
              event = blk_ev, section = "common", variance = TRUE, role = "sd"
            )
          }
          if (any(is_ratio)) {
            ratio_ev <- if (length(plan$axis_ids)) {
              blk_ev
            } else if (length(a$mv$gate_paths) || length(a$mv$switches)) {
              .tau_positive_event(a) & blk_ev
            } else {
              .tau_positive_event(a)
            }
            blocks[[paste0("block_ratio:", keys[j])]] <- list(
              values = coordinates[, sel[is_ratio], drop = FALSE], labels = sel[is_ratio],
              event = ratio_ev,
              section = "common", variance = TRUE, role = "share"
            )
          }
        }
      }
      if (!compact) {
        existing_lbls <- unlist(lapply(blocks, `[[`, "labels"), use.names = FALSE)
        cand_extra <- c(paste0("tau(", pub_keys, ")"),
                        grep(": (tau|rho|rho_total)($|[(])", all_lbls, value = TRUE))
        extra <- setdiff(intersect(cand_extra, all_lbls), existing_lbls)
        if (length(extra)) {
          blocks$derived_random <- list(values = coordinates[, extra, drop = FALSE], labels = extra,
                                        section = "common", variance = TRUE, role = "sd")
        }
      }
    } else {
      # Multi-block nested / separate / gated / mixed / total-scale .mv
      if (is.null(a$scale) && "tau_total" %in% all_lbls) {
        blocks$tau <- list(values = coordinates[, "tau_total", drop = FALSE], labels = "tau_total",
                           event = het_ev, section = "common", variance = TRUE, role = "sd")
      }
      for (j in seq_along(keys)) {
        col_j <- paste0("tau2_prop(", pub_keys[j], ")")
        if (col_j %in% all_lbls) {
          blocks[[paste0("share:", keys[j])]] <- list(
            values = coordinates[, col_j, drop = FALSE], labels = col_j,
            event = .share_active(a, keys[j], keys), section = "common", variance = TRUE, role = "share",
            gated_split = .share_has_competing_gate(a, keys[j], keys)
          )
        }
      }
      # Append owner-qualified compact rows for any structured child block
      for (j in seq_along(keys)) {
        plan <- .effect_plan(a, j)
        if (is.null(plan)) next
        pub <- pub_keys[j]
        pref <- paste0(pub, ": ")
        heterogeneous <- length(.sd_labels(plan)) > 1L && plan$type %in% c("us", "diag", "hcs", "har")
        # For mixed cs/ar/car + intercept, tau(block) is already summarized by tau_total + tau2_prop(block);
        # report only study: rho. For mixed us/diag/hcs/har + intercept, report study: tau_common + split + rho.
        sel <- .compact_plan_columns(a, plan, all_lbls, prefix = pref, include_anchor = heterogeneous, coding = coding, omitted = omitted)
        if (length(sel)) {
          is_ratio <- vapply(sel, function(lbl) .infer_param_role(lbl, "sd", owners) %in% c("share", "correlation"), logical(1L))
          blk_ev <- .block_active(a, keys[j])
          if (any(!is_ratio)) {
            blocks[[paste0("block:", keys[j])]] <- list(
              values = coordinates[, sel[!is_ratio], drop = FALSE], labels = sel[!is_ratio],
              event = blk_ev, section = "common", variance = TRUE, role = "sd"
            )
          }
          if (any(is_ratio)) {
            ratio_ev <- if (length(plan$axis_ids)) {
              blk_ev
            } else if (length(a$mv$gate_paths) || length(a$mv$switches)) {
              .tau_positive_event(a) & blk_ev
            } else {
              .tau_positive_event(a)
            }
            blocks[[paste0("block_ratio:", keys[j])]] <- list(
              values = coordinates[, sel[is_ratio], drop = FALSE], labels = sel[is_ratio],
              event = ratio_ev,
              section = "common", variance = TRUE, role = "share"
            )
          }
        }
      }
      if (!compact) {
        existing_lbls <- unlist(lapply(blocks, `[[`, "labels"), use.names = FALSE)
        cand_extra <- c(paste0("tau(", pub_keys, ")"),
                        grep(": (tau|rho|rho_total)($|[(])", all_lbls, value = TRUE))
        extra <- setdiff(intersect(cand_extra, all_lbls), existing_lbls)
        if (length(extra)) {
          blocks$derived_random <- list(values = coordinates[, extra, drop = FALSE], labels = extra,
                                        section = "common", variance = TRUE, role = "sd")
        }
      }
    }
  }

  result <- c(blocks, .bias_blocks(a))
  if (!standardized && length(fallback)) attr(result, "standardized") <- fallback
  attr(result, "omitted") <- omitted
  result
}

# Model and estimand in `.summary_blocks()`.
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

# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Posterior means and gate frequencies
#'
#' Extracts named coefficients and inclusion probabilities.
#'
#' @section Model and estimand of coefficient means:
#' For each reported coordinate \eqn{h} return \eqn{E[h\mid y]} on its
#' defined population. For a model event \eqn{A} return \eqn{\Pr(A\mid y)}.
#'
#' @section Derivation:
#' 1. Obtain uncompressed original-basis columns from `.summary_blocks()`.
#'    `coefficient_coding` selects effects of levels or design columns.
#'    Use `colMeans`, omitting undefined variance coordinates. Empty
#'    defined populations give missing means.
#' 2. Average each requested indicator over all draws. Count alternative
#'    bias mechanisms together for the overall bias frequency.
#'
#' @section What must not change:
#' Keep excluded draws in unconditional means when their value is defined.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' * `tests/testthat/test-summary.R`
#'
#' @param object Fitted analysis.
#' @param ... Method options.
#' @return Named numeric vector.
#' @name coef.brma
#' @noRd
NULL

#' @title Extract posterior means
#'
#' @description Extract the posterior mean coefficients of a fitted analysis.
#'
#' @details Names distinguish location, scale and inclusion results. For variance
#' quantities with undefined draws, the mean uses defined draws. The coefficients are
#' in the original units of the predictors, as in `summary()`. In models with several
#' random effects, the standard deviations such as `tau(study)` are those of
#' [summary_heterogeneity()], with continuous predictors of the scale formula at their
#' mean if the fitting call scaled them. Names such as `tau(intercept)`, next to
#' random slopes, are in the original units. Check the
#' `warnings` attribute for information on predictor scales.
#'
#' @param object A fitted analysis.
#'
#' @param coefficient_coding Report the effects of factor levels (`"effects"`) or
#' the coefficients of the design columns (`"raw"`). See [summary.brma()].
#'
#' @param ... Unused.
#'
#' @return A named numeric vector including inclusion probabilities for
#' model-averaged terms.
#'
#' @seealso [summary.brma()]
#' @method coef brma
coef.brma <- function(object, coefficient_coding = "effects", ...) {
  .no_dots(...)
  .check_coding(coefficient_coding)
  a <- .analysis(object)
  blocks <- .summary_blocks(object, a, FALSE, compact = FALSE, coding = coefficient_coding)
  result <- numeric()
  bias_added <- FALSE
  for (key in names(a$mv$gate_labels)) {
    result[paste0("tau(", .gate_label(a$mv, key), ") (inclusion)")] <- mean(a$events[, key])
  }
  comp_root_ids <- if (!is.null(a$component_scale)) {
    vapply(a$component_scale$roots, function(r) r$id, character(1L))
  } else character(0)
  for (term in names(blocks)) {
    block <- blocks[[term]]
    prefix <- switch(block$section, location = "(mu) ", scale = "(log_tau) ", "")
    if (term %in% names(a$fit$model$gates) && !term %in% names(a$mv$gate_labels)) {
      if (term %in% comp_root_ids) {
        r_idx <- match(term, comp_root_ids)
        result[paste0("tau(", .scale_root_label(a, a$component_scale$roots[[r_idx]]), ") (inclusion)")] <- mean(a$events[, term])
      } else {
        name <- if (block$section == "scale") .scale_key_label(a, term) else
          if (!a$has_mods && term == "intercept") "mu" else term
        result[paste0(prefix, name, " (inclusion)")] <- mean(a$events[, term])
      }
    }
    if (block$section == "bias" && a$averaged && !bias_added &&
        any(a$bias$alternative) && any(!a$bias$alternative)) {
      result["bias (inclusion)"] <- mean(a$events[, "bias"])
      bias_added <- TRUE
    }
    means <- colMeans(block$values, na.rm = isTRUE(block$variance))
    means[is.nan(means)] <- NA_real_
    result <- c(result, stats::setNames(means, paste0(prefix, block$labels)))
  }
  attr(result, "warnings") <- .report_note(blocks)
  result
}

# `owners` are the names of random effects, which can look like a quantity
.infer_param_role <- function(label, fallback = "estimate", owners = character()) {
  base <- .format_parameter_ref(.parse_parameter_ref(as.character(label), blocks = owners), include_owner = FALSE)
  if (startsWith(base, "tau2_prop(")) return("share")
  if (startsWith(base, "tau2_mult(") || startsWith(base, "tau_mult(")) return("multiplier")
  if (startsWith(base, "rho") || identical(base, "rho")) return("correlation")
  if (startsWith(base, "tau2")) return("variance")
  if (startsWith(base, "tau") || identical(base, "exp(intercept)")) return("sd")
  if (startsWith(base, "omega[")) return("weight")
  fallback
}

# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Posterior summaries of a reported block
#'
#' Reduces each block of `.summary_blocks()` for `summary.brma()`.
#'
#' @section Model and estimand of posterior table entries:
#' For the empirical posterior on retained indices \eqn{I}, report mean,
#' sample SD and quantiles of each column \eqn{x} on the requested population.
#'
#' @section Derivation:
#' 1. For a conditional table intersect with `block`'s event. Omit
#'    undefined variance entries columnwise. The mean is
#'    \eqn{|I|^{-1}\sum_{d\in I}x_d} and sample variance divides the
#'    centered sum of squares by \eqn{|I|-1} where defined.
#' 2. Pass `values` and `probs` to `BayesTools::bt_summary()` with
#'    `na.rm` for variance blocks and chain IDs only for requested
#'    unconditional diagnostics. Empty subsets yield missing estimates.
#'
#' @section What must not change:
#' Conditional subsets are not chains. Show partial definitions rather
#' than replacing missing correlations with zero.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' * `tests/testthat/test-summary.R`
#'
#' @param blocks Value and event records.
#' @param probs Summary probabilities.
#' @param chain Chain indices.
#' @param condition Restrict to each event.
#' @param diagnostics Include chain diagnostics.
#' @param title,id,component,footnotes,owners Table metadata.
#' @return A posterior table or NULL.
#' @noRd
.estimate_bt_table <- function(blocks, probs, chain, condition, diagnostics, title,
                               id, component, footnotes = character(0), owners = character(), omitted = character()) {
  if (!length(blocks)) return(NULL)
  labels <- unlist(lapply(blocks, function(b) b$labels), use.names = FALSE)
  if (anyDuplicated(labels)) .invalid("Several reported coefficients have the same display label.")

  prob_chr <- as.character(probs)
  row_list <- list()
  axes_list <- list()
  roles <- character(0)
  terms_v <- character(0)
  row_offset <- 0L
  fn_list <- as.list(footnotes)
  warn_list <- list()

  for (block in blocks) {
    values <- block$values
    if (condition) values <- values[block$event, , drop = FALSE]
    n_col <- ncol(values)
    colnames(values) <- seq_len(n_col)
    row_list[[length(row_list) + 1L]] <- if (nrow(values)) {
      BayesTools::bt_summary(values, probs, chain = if (!condition && diagnostics) chain,
                             na.rm = isTRUE(block$variance))[-1L]
    } else as.data.frame(matrix(NA_real_, n_col, 2L + length(probs)))
    for (i in seq_len(n_col)) {
      decl_role <- if (is.null(block$role)) "estimate" else block$role
      use_infer <- identical(block$section, "common") || identical(block$section, "bias") ||
        isTRUE(block$variance) || (identical(block$section, "scale") && identical(block$term, "intercept"))
      decl_role <- decl_role[if (length(decl_role) > 1L) i else 1L]
      roles <- c(roles, if (use_infer) .infer_param_role(block$labels[i], decl_role, owners) else decl_role)
      terms_v <- c(terms_v, if (is.null(block$term)) NA_character_ else as.character(block$term))
    }
    if (!is.null(block$axes) && nrow(block$axes)) {
      ax <- block$axes
      ax$row <- ax$row + row_offset
      axes_list[[length(axes_list) + 1L]] <- ax
    }
    row_offset <- row_offset + n_col

    if (!is.null(block$side)) {
      fn_list[[length(fn_list) + 1L]] <- paste0(
        "P-value intervals for publication bias weights omega correspond to ",
        block$side, " p-values."
      )
    }
    if (condition && isTRUE(block$gated_split)) {
      fn_list[[length(fn_list) + 1L]] <- paste0(
        "Conditional variance proportions require the component and at least one competing component in the same split to be included."
      )
    }
    if (isTRUE(block$variance)) {
      counts <- colSums(!is.na(values))
      partial <- counts < nrow(values) & !block$labels %in% omitted
      if (any(partial)) {
        for (k in which(partial)) {
          lbl_k <- block$labels[k]
          r_k <- .infer_param_role(lbl_k, if (is.null(block$role)) "estimate" else block$role, owners)
          pop_desc <- if (identical(r_k, "share")) {
            "draws with positive total heterogeneity."
          } else if (identical(r_k, "correlation")) {
            "draws with both random-effect SDs positive."
          } else {
            "draws with positive variance."
          }
          warn_list[[length(warn_list) + 1L]] <- paste(
            lbl_k, "defined for", counts[k], "of", nrow(values), pop_desc
          )
        }
      }
    }
  }

  columns <- c("Mean", "SD", prob_chr, if (!condition && diagnostics) c("MCMC_error", "MCMC_SD_error", "ESS", "R_hat"))
  df <- do.call(rbind, lapply(row_list, stats::setNames, columns))
  if (any(labels %in% omitted)) warn_list[[length(warn_list) + 1L]] <- .omitted_note(intersect(labels, omitted))
  empty <- is.na(df$Mean) & !labels %in% omitted
  if (any(empty)) {
    warn_list[[length(warn_list) + 1L]] <- paste(
      "No draws satisfy the inclusion event for", paste(labels[empty], collapse = ", ")
    )
  }

  col_specs <- list(
    BayesTools::bt_column_spec("Mean", "Mean", type = "number"),
    BayesTools::bt_column_spec("SD", "SD", type = "number")
  )
  for (k in seq_along(probs)) {
    p_nm <- prob_chr[k]
    col_specs[[length(col_specs) + 1L]] <- BayesTools::bt_column_spec(
      name = p_nm, title = p_nm, type = "number",
      overtitle = if (length(probs) >= 2L) paste0(round(100 * (max(probs) - min(probs))), "% CI") else NULL,
      interval = list(kind = "CI", probability = probs[k]),
      export_name = paste0("CI_", p_nm)
    )
  }
  if (!condition && diagnostics) {
    col_specs <- c(col_specs, list(
      BayesTools::bt_column_spec("MCMC_error", "error(MCMC)", type = "mcse"),
      BayesTools::bt_column_spec("MCMC_SD_error", "error(MCMC)/SD", type = "number"),
      BayesTools::bt_column_spec("ESS", "ESS", type = "ess"),
      BayesTools::bt_column_spec("R_hat", "R-hat", type = "rhat")
    ))
  }

  rows_df <- data.frame(
    id = paste0(id, ":", seq_along(labels)),
    component = rep(component, length(labels)),
    parameter = labels,
    label = labels,
    role = roles,
    term = terms_v,
    stringsAsFactors = FALSE
  )
  axes_df <- if (length(axes_list)) do.call(rbind, axes_list) else NULL
  tbl_title <- if (condition) paste("Conditional", title) else title

  BayesTools::bt_table(
    id = id,
    data = df,
    columns = col_specs,
    rows = rows_df,
    title = tbl_title,
    component = component,
    axes = axes_df,
    footnotes = unique(unlist(fn_list, use.names = FALSE)),
    warnings = unique(unlist(warn_list, use.names = FALSE)),
    metadata = list(intervals = prob_chr, conditional = isTRUE(condition))
  )
}

# One observed state against all the others. Inclusion tables in summary()
# and summary_models() report a one-opposite-draw bound when a chain visits
# just one side. Computes upper log-odds via -qlogis(1 / n) and retains
# exact count provenance (prov_num, prov_den) for outward bound rounding.
# The draws in which a term can be included. Moderators that divide the total
# heterogeneity are compared among the models with heterogeneity.
# Model and estimand in .inclusion_row().
.inclusion_scope <- function(a, term) {
  joint <- a$budget$gate_prior
  if (!is.null(joint$total) && term %in% joint$terms) a$events[, joint$total] else rep(TRUE, nrow(a$events))
}

.scope_note <- function(a) {
  if (!is.null(a$budget$gate_prior$total)) "Moderators are compared among the models with heterogeneity, which they divide with the random effects."
}

# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Evidence for a model event
#'
#' Supplies inclusion and model probabilities, Bayes factors and their relative simulation error.
#'
#' @section Model and estimand of inclusion odds:
#' For the same event \eqn{A} let \eqn{\pi=\Pr(A)} and \eqn{p=\Pr(A\mid y)}.
#' Bayes' rule gives the evidence ratio of \eqn{A} to its complement
#' \deqn{B_{10}=\frac{p/(1-p)}{\pi/(1-\pi)}.}
#'
#' @section Derivation:
#' 1. Estimate \eqn{p} by the fraction of `event` among the draws in `scope`, which are all
#'    draws by default. With `.total_division()` both \eqn{p} and \eqn{\pi} of a moderator
#'    are given a positive total (`.inclusion_scope()`), because models without
#'    heterogeneity have no moderators. Subtract prior log odds from
#'    posterior log odds. Fixed prior states have no odds comparison.
#' 2. For bounded output with \eqn{n\ge2} draws all on one side,
#'    use one opposite draw for the reporting threshold. At zero this
#'    gives \eqn{(1-\pi)/[(n-1)\pi]} with a less-than sign. At one use
#'    \eqn{(n-1)(1-\pi)/\pi} with a greater-than sign. Keep `p` unchanged.
#' 3. Since \eqn{d\log B_{10}/dp=1/[p(1-p)]}, the first-order relative
#'    error in percent is \eqn{100\,\mathrm{MCSE}(p)/[p(1-p)]}.
#'    `BayesTools::bt_chain_stats()` receives the chain labels and the influence
#'    \eqn{1_S[1_A/p-(1-1_A)/(1-p)]} of the log odds, whose error is divided by \eqn{P(S)}
#'    for scope \eqn{S}. It is proportional to the indicator if \eqn{S} has all draws.
#' 4. For exclusion negate the log ratio, reverse the bound and exchange
#'    numerator and denominator. Exponentiate only for linear output.
#'
#' @section What must not change:
#' A one-draw reporting bound is a convention, not a confidence limit.
#' The relative error is undefined at either posterior boundary.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' * `tests/testthat/test-summary.R`
#'
#' @param event Logical membership by draw.
#' @param prior Prior probability.
#' @param chain Chain indices.
#' @param diagnostics Estimate Monte Carlo error.
#' @param bounded Use one-opposite-draw thresholds.
#' @param scope Draws in which the event is possible.
#' @return Probabilities, log evidence, error and bound metadata.
#' @noRd
.inclusion_row <- function(event, prior, chain, diagnostics, bounded = FALSE, scope = rep(TRUE, length(event))) {
  n_ev <- sum(scope)
  p <- if (n_ev) sum(event & scope) / n_ev else NA_real_
  op <- NA_character_
  error <- NA_real_
  prov_num <- NA_real_
  prov_den <- NA_real_
  if (is.na(p) || prior <= 0 || prior >= 1) {
    log_bf <- NA_real_
  } else if (bounded && (p == 0 || p == 1)) {
    if (n_ev < 2L) {
      log_bf <- NA_real_
    } else if (p == 0) {
      op <- "<"
      log_bf <- stats::qlogis(1 / n_ev) - stats::qlogis(prior)
      prov_num <- 1 - prior
      prov_den <- (n_ev - 1) * prior
    } else {
      op <- ">"
      log_bf <- -stats::qlogis(1 / n_ev) - stats::qlogis(prior)
      prov_num <- (n_ev - 1) * (1 - prior)
      prov_den <- prior
    }
  } else {
    log_bf <- stats::qlogis(p) - stats::qlogis(prior)
  }
  if (diagnostics && !is.na(p) && prior > 0 && prior < 1 && p > 0 && p < 1) {
    odds <- (event & scope) / p - (!event & scope) / (1 - p)
    error <- 100 * BayesTools::bt_chain_stats(cbind(odds), chain)$MCMC_error / mean(scope)
  }
  list(prior = prior, posterior = p, log_bf = log_bf, error = error, bound = op,
       prov_num = prov_num, prov_den = prov_den)
}

# Model and estimand in `.inclusion_row()`.
.inclusion_bt_table <- function(rows, title, diagnostics, id, component,
                                logBF = FALSE, BF01 = FALSE,
                                extra_cols = NULL, extra_specs = NULL,
                                role = "inclusion", footnotes = list()) {
  if (!length(rows)) return(NULL)
  column <- function(fld) vapply(rows, `[[`, numeric(1L), fld, USE.NAMES = FALSE)
  raw_log_bf10 <- column("log_bf")
  odds <- if (BF01) -raw_log_bf10 else raw_log_bf10
  signs <- vapply(rows, `[[`, character(1L), "bound", USE.NAMES = FALSE)
  p_num <- column("prov_num")
  p_den <- column("prov_den")
  if (BF01) {
    signs <- ifelse(is.na(signs), NA_character_, ifelse(signs == ">", "<", ">"))
    tmp <- p_num; p_num <- p_den; p_den <- tmp
  }
  bf_val <- if (logBF) odds else exp(odds)
  df <- data.frame(
    prior_prob = column("prior"),
    post_prob = column("posterior"),
    inclusion_BF = bf_val,
    stringsAsFactors = FALSE, check.names = FALSE
  )
  if (diagnostics) df$BF_error_percent <- column("error")

  bf_base <- if (BF01) "Exclusion BF" else "Inclusion BF"
  bf_title <- if (logBF) paste0("log(", bf_base, ")") else bf_base
  bf_export <- paste0(if (logBF) "log_" else "", if (BF01) "exclusion_BF" else "inclusion_BF")
  col_specs <- list(
    BayesTools::bt_column_spec("prior_prob", "Prior prob.", type = "prob"),
    BayesTools::bt_column_spec("post_prob", "Post. prob.", type = "prob"),
    BayesTools::bt_column_spec(
      "inclusion_BF", bf_title, type = "bf",
      bf = list(kind = "inclusion", direction = if (BF01) "01" else "10",
                scale = if (logBF) "log" else "linear"),
      export_name = bf_export
    )
  )
  if (diagnostics) {
    col_specs[[length(col_specs) + 1L]] <- BayesTools::bt_column_spec(
      "BF_error_percent",
      if (BF01) "error%(Exclusion BF)" else "error%(Inclusion BF)",
      type = "percent"
    )
  }
  if (!is.null(extra_cols) && length(extra_cols)) {
    df <- cbind(as.data.frame(extra_cols, stringsAsFactors = FALSE, check.names = FALSE), df)
    col_specs <- c(extra_specs, col_specs)
  }

  row_names <- names(rows)
  row_ids <- paste0(id, ":", seq_along(row_names))
  rows_df <- data.frame(
    id = row_ids,
    component = rep(component, length(row_names)),
    parameter = row_names,
    label = row_names,
    role = rep(role, length(row_names)),
    stringsAsFactors = FALSE
  )

  # Store canonical log_bf10, bound operators, and exact count provenance in cells
  has_meta <- !is.na(signs) | is.finite(raw_log_bf10) | is.na(bf_val)
  cells_df <- if (any(has_meta)) {
    idx <- which(has_meta)
    st <- ifelse(!is.na(signs[idx]), "bounded",
                 ifelse(is.na(bf_val[idx]), "not_applicable", "ok"))
    data.frame(
      row_id = row_ids[idx],
      column = rep("inclusion_BF", length(idx)),
      bound_operator = signs[idx],
      status = st,
      reason = ifelse(st == "not_applicable", "fixed_component", NA_character_),
      log_bf10 = raw_log_bf10[idx],
      prov_num = p_num[idx],
      prov_den = p_den[idx],
      stringsAsFactors = FALSE
    )
  } else NULL

  BayesTools::bt_table(
    id = id,
    data = df,
    columns = col_specs,
    rows = rows_df,
    title = title,
    component = component,
    cells = cells_df,
    footnotes = if (is.null(footnotes)) list() else footnotes,
    metadata = list(logBF = isTRUE(logBF), BF01 = isTRUE(BF01))
  )
}

# Model and estimand in `summary.brma()`.
.is_fixed_zero_core <- function(a, key) {
  id <- if (identical(key, "intercept")) {
    idx <- match("intercept", a$design$terms)
    if (!is.na(idx)) a$design$ids[idx] else "mu"
  } else {
    "tau"
  }
  law <- a$priors[[id]]
  null_law <- a$nulls[[id]]
  is_pt0 <- function(x) {
    inherits(x, "bt_law") && identical(x$distribution, "point") &&
      is.finite(x$lower) && is.finite(x$upper) && x$lower == 0 && x$upper == 0
  }
  !is.null(law) && is_pt0(law) && (is.null(null_law) || is_pt0(null_law))
}

.component_name <- function(key) {
  switch(key, intercept = "Effect", tau = "Heterogeneity", bias = "Publication Bias",
         paste0("Location: ", key))
}

# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Component and parameter summaries
#'
#' Assembles evidence and parameter tables for a fitted analysis.
#'
#' @section Model and estimand of component inference:
#' Each model component has prior mass \eqn{\pi_A} and posterior mass
#' \eqn{\Pr(A\mid y)}. A bias alternative is the union of the branches
#' declared alternative. Parameter summaries use their own inclusion events.
#'
#' @section Derivation:
#' 1. Take gate masses from the fitted model and sum `prior` over
#'    mutually exclusive alternative bias branches. Pair each mass with
#'    the corresponding `events` column for `.inclusion_row()`. Omit
#'    model-averaged intercept or heterogeneity rows fixed at zero
#'    across their declared branches.
#' 2. Pass `.summary_blocks()` to `.estimate_bt_table()` for unconditional
#'    and requested conditional summaries. Use `.inclusion_bt_table()`
#'    to display evidence in the requested direction and units.
#'
#' @section What must not change:
#' Keep evidence for the overall bias event separate from the posterior
#' of a slope given its mechanism.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' * `tests/testthat/test-summary.R`
#'
#' @param object Fit.
#' @param probs Quantiles.
#' @param include_mcmc_diagnostics Include chain statistics.
#' @param standardized_coefficients Use fitted units.
#' @param conditional Add inclusion summaries.
#' @param logBF,BF01 Evidence units and direction.
#' @param ... Method options.
#' @return A set of posterior and inclusion tables.
#' @name summary.brma
#' @noRd
NULL

#' @title Summarize posterior estimates and inclusion probabilities
#'
#' @description Summarize a fitted meta-analysis. For model averaging, inspect
#' component inclusion and optionally summarize parameters conditional on
#' inclusion.
#'
#' @details Each inclusion probability is the fraction of retained draws in the
#' corresponding state. A factor's level coefficients share one term event.
#' Conditional regression estimates use just that event. Conditional PET, PEESE
#' and selection-weight estimates use their respective mechanisms. In a
#' fit without model averaging, a single two-sided weight function reports its
#' two-sided p-value intervals once each. Model-averaged fits use the common
#' one-sided p-value grid, even with one weight function. Empty events
#' give missing estimates. The default estimates average over sampled models,
#' including any point mass under exclusion. Undefined variance quantities use
#' only draws where they are defined. A conditional table can therefore use a
#' different set of draws for each term. The model probabilities use the
#' declared gates and the mutually exclusive publication bias
#' branches. Gates are independent unless a prior on the inclusion probability or
#' a dilution joins them, or `prior_mods = prior_R2()` divides the total heterogeneity.
#' With such a division models without heterogeneity have no moderators, and the tables
#' compare moderators among the models with heterogeneity, while [coef()] gives their
#' inclusion probability among all models.
#'
#' The inclusion Bayes factor divides posterior odds by prior odds. When all
#' draws agree on the state and at least two draws are available, the table
#' reports a bound using one draw in the opposite state. For example, with
#' equal prior odds and all N draws in favor, the displayed inclusion Bayes
#' factor exceeds N - 1. For a bound,
#' \code{\link[BayesTools]{bt_table_cells}} gives its operator, numerator and
#' denominator, and \code{as.data.frame()} exports the operator in a companion
#' \code{*_bound_operator} column. Reported posterior probabilities remain the
#' actual frequencies. The tables of \code{summary()} and
#' \code{summary_models()} use the same bounds. Odds comparisons are undefined
#' for components fixed a priori.
#'
#' Monte Carlo standard errors and effective sample sizes use the retained chains
#' and the time-series estimates of \pkg{coda}. The Gelman--Rubin diagnostic uses
#' all retained draws without a second burn-in. The relative Monte Carlo error of
#' a Bayes factor is approximated by dividing the standard error of its posterior
#' inclusion probability by the product of the inclusion and exclusion
#' probabilities, expressed as a percentage. The error is unavailable at the
#' boundaries. Conditional subsets are not treated as MCMC chains. Diagnostics
#' that cannot be assessed are reported as \code{NA}. Convergence warnings follow
#' the checks supplied when fitting or updating the analysis.
#'
#' `coefficient_coding` selects how factors are reported. It changes the output only.
#' The contrasts, the priors and the fitted model stay the same.
#'
#' * `"effects"` (the default) reports the effects of the levels. With
#'   mean-difference or orthonormal contrasts these are the deviations of all
#'   levels from their mean, `f[dif: a]`. With treatment contrasts they are the
#'   differences of the levels from the reference level, `f[b]`, and with
#'   independent contrasts the effects of all levels, `f[a]`. An ordered factor
#'   has the differences from its first level, `o[b]`.
#' * `"raw"` reports the coefficients of the design columns. Those of
#'   mean-difference and orthonormal contrasts are numbered, as `f{1}`, and have
#'   no interpretation of their own. An ordered factor has the difference between
#'   its last and its first level, `o{total}`, and the shares of the steps,
#'   `o[share: b]`.
#'
#' Interactions join these names, as in `f[dif: a]:x`.
#'
#' Random effects have the same names. With mean-difference or orthonormal
#' contrasts, `tau(f)` is the SD between the groups of the deviation of a level
#' from the mean of the levels, which is the same for every level,
#' `rho(intercept,f[dif: a])` its correlation with the intercept, and
#' `rho_total(intercept,f)` the multiple correlation of the intercept with all
#' deviations, between zero and one. The correlation between the deviations of two
#' of \eqn{K} levels is \eqn{-1/(K-1)} by the contrast and is not listed.
#' Priors, the common SD `tau_common` and the variance shares `tau2_prop(f)` describe the contrast
#' columns, `tau(f{1})` of the raw coding. For mean-difference contrasts this is the same
#' SD, for orthonormal ones the SD of a level is \eqn{\sqrt{(K-1)/K}} times as
#' large. For the SDs of the levels themselves and the correlations between
#' them fit `random = ~ 0 + f | study` with `formula_parsing = "R"`.
#'
#' When a formula cannot be represented in the original predictor units, inspect
#' the warnings and the `original_scale_unavailable` entry in the metadata. Use
#' `standardized_coefficients = TRUE` to request the fitted scale. Use
#' [summary_heterogeneity()] for detailed variances and allocations.
#'
#' Scale tables report the baseline SD as `exp(intercept)`. The other
#' coefficients are changes in log SD. Exponentiate them to obtain SD
#' multipliers. With several scale formulas, each table names its target. The
#' common table can include random-effect correlations, variance shares for
#' slopes and variance multipliers for indexed levels. Separate allocations
#' spanning several random blocks report the realized total SD (`tau_total`)
#' and each block's variance proportion (`tau2_prop`) under the allocation
#' name. Conditional proportions for a gated split require inclusion of the
#' component and a competitor in the split, with a positive parent scale.
#'
#' For a selection fit, [selection_sensitivity_diagnostics()] retrieves any
#' stored comparison separately.
#'
#' @param object A fitted analysis. Conditional estimates require a
#' model-averaged analysis.
#'
#' @param probs Distinct posterior quantile probabilities in the interval from
#' zero to one. Quantiles use the default type 7 interpolation of
#' \code{stats::quantile()}.
#'
#' @param include_mcmc_diagnostics Include chain diagnostics for estimates and
#' approximate Monte Carlo errors for inclusion Bayes factors.
#'
#' @param standardized_coefficients Report the fitted predictor scale. The
#' default returns coefficients on the original predictor scale.
#'
#' @param coefficient_coding Report the effects of factor levels (`"effects"`) or
#' the coefficients of the design columns (`"raw"`). See Details.
#'
#' @param conditional Include additional estimates given each term's inclusion.
#' Available for model-averaged analyses.
#'
#' @param logBF Display and export Bayes factors on the natural log scale.
#'
#' @param BF01 Report the reciprocal of each inclusion Bayes factor.
#'
#' @param ... Table display arguments for printing, such as `na.print`. Pass
#' summary options to `summary()` before printing. Leave empty when computing the
#' summary.
#'
#' @param x A fitted analysis or one of its summaries.
#'
#' @param digits Number of decimal places for printed values.
#' The default uses three places and adapts Bayes factor precision to magnitude.
#'
#' @param scientific Use \code{1.234 x 10^6} notation for Bayes factors with
#' magnitude at least \code{1e5}. Bayes factors below one print as \code{1/x}.
#'
#' @param name Name of a summary field.
#'
#' @param i Field name or list index.
#'
#' @return A `summary.brma` table set with inclusion, common, location, scale,
#' bias and conditional tables as applicable. Access individual fields by name,
#' for example `estimates`, `inclusion_components` and `known_v_backend`. The
#' latter records whether sampling covariance was supplied, the requested
#' parameterization and the effective backend. Use `inclusion_mods` and
#' `inclusion_scale` for regression tests and `estimates_mods`,
#' `estimates_scale` and `estimates_bias` for the corresponding estimates.
#' Append `_conditional` to an estimates field for its conditional table.
#' Multiple scale targets give a list of tables. For a selection fit,
#' `selection_model` gives the common reporting declaration or a list of
#' branch declarations if they differ. Inspect `known_sampling_variance`
#' in the declaration for the treatment of sampling error.
#' `selection_sampling` is the sampler activity data frame returned by
#' `selection_sampler_info(fit = object)`. Printing returns its input
#' invisibly.
#'
#' A prior-only object has no posterior summary. Inspect it with [print_prior()].
#'
#' @seealso [coef.brma()], [as.data.frame.brma()], [summary_models()]
#'
#' @examples
#' \dontrun{
#' if (requireNamespace("metadat", quietly = TRUE)) {
#'   data(dat.lehmann2018, package = "metadat")
#'
#'   fit <- bPET(
#'     yi      = yi,
#'     vi      = vi,
#'     data    = dat.lehmann2018,
#'     measure = "SMD",
#'     seed    = 1,
#'     silent  = TRUE
#'   )
#'
#'   summary(fit)
#' }
#' }
#' @order 1
#' @rdname summary.brma
#' @method summary brma
summary.brma <- function(object, probs = c(0.025, 0.5, 0.975), include_mcmc_diagnostics = TRUE,
                         standardized_coefficients = FALSE, coefficient_coding = "effects", conditional = FALSE,
                         logBF = FALSE, BF01 = FALSE, ...) {
  .no_dots(...)
  a <- .analysis(object)
  diagnostics <- .flag(include_mcmc_diagnostics, "include_mcmc_diagnostics")
  .flag(standardized_coefficients, "standardized_coefficients")
  .check_coding(coefficient_coding)
  .flag(logBF, "logBF")
  .flag(BF01, "BF01")
  if (.flag(conditional, "conditional") && !a$averaged) {
    .invalid("'conditional' summaries are available only for RoBMA objects.")
  }
  if (!is.numeric(probs) || !is.null(dim(probs)) || !length(probs) ||
      any(!is.finite(probs) | probs < 0 | probs > 1) || anyDuplicated(as.character(probs))) {
    .invalid("Supply distinct, finite interval probabilities between zero and one.")
  }

  has_scale <- !is.null(a$scale) ||
    (!is.null(a$component_scale) && !isTRUE(a$component_scale$explicit) &&
       any(vapply(a$component_scale$roots, function(r) isTRUE(r$targeted) && length(r$ids) > 0L, logical(1L))))

  component_rows <- moderator_rows <- scale_rows <- list()
  mass <- BayesTools::bt_model_inclusion(a$fit$model, given = TRUE)
  if (length(mass)) {
    if (!is.null(a$bias)) mass["bias"] <- sum(a$bias$prior[a$bias$alternative])
    has_random_gates <- length(a$mv$switches) > 0L || length(a$mv$gate_labels) > 0L
    comp_root_ids <- if (!is.null(a$component_scale)) {
      vapply(a$component_scale$roots, function(x) x$id, character(1L))
    } else character(0)
    # Build ordered keys: core intercept -> tau/random gates -> bias -> predictors
    ordered_keys <- unique(c(
      intersect("intercept", names(mass)),
      intersect("tau", names(mass)),
      intersect(names(a$mv$gate_labels), names(mass)),
      intersect(comp_root_ids, names(mass)),
      intersect("bias", names(mass)),
      names(mass)
    ))
    for (key in ordered_keys) {
      pr <- mass[[key]]
      is_core <- a$averaged && key %in% c("intercept", "tau")
      if (key == "tau" && has_random_gates && (pr == 0 || pr == 1)) next
      if (is_core) {
        # Retain fixed active nonzero core components (1.000/1.000/-/-), omit structurally zero Spike(0)
        if (pr == 0 || .is_fixed_zero_core(a, key)) next
      } else {
        if (pr == 0 || pr == 1) next
      }
      row <- .inclusion_row(a$events[, key], pr, a$chain, diagnostics, bounded = TRUE, scope = .inclusion_scope(a, key))
      if (key %in% c("intercept", "tau", "bias")) {
        component_rows[[.component_name(key)]] <- row
      } else if (identical(key, "rho") && .has_random_rho(a)) {
        component_rows[["Heterogeneity Allocation"]] <- row
      } else if (key %in% names(a$mv$gate_labels)) {
        component_rows[[paste0("Heterogeneity: ", .gate_label(a$mv, key))]] <- row
      } else if (key %in% comp_root_ids) {
        r_idx <- match(key, comp_root_ids)
        component_rows[[paste0("Heterogeneity: ", .scale_root_label(a, a$component_scale$roots[[r_idx]]))]] <- row
      } else if (length(a$component_scale$roots) &&
                 any(vapply(a$component_scale$roots, function(r) startsWith(key, r$prefix), logical(1L)))) {
        r_hit <- which(vapply(a$component_scale$roots, function(r) startsWith(key, r$prefix), logical(1L)))[1L]
        root <- a$component_scale$roots[[r_hit]]
        lbl <- paste0(.scale_root_label(a, root), ": ", substring(key, nchar(root$prefix) + 1L))
        scale_rows[[lbl]] <- row
      } else if (startsWith(key, "scale:")) {
        scale_rows[[substring(key, 7L)]] <- row
      } else if (key %in% c(names(a$mv$component_plan$laws), names(a$mv$structure$laws))) {
        next
      } else {
        moderator_rows[[key]] <- row
      }
    }
  }

  blocks <- .summary_blocks(object, a, standardized_coefficients, coding = coefficient_coding)
  common_title <- if (a$has_mods || has_scale) "Common Estimates" else "Estimates"
  loc_title <- if (has_scale) "Location" else "Meta-Regression"
  loc_inc_title <- if (has_scale) "Location Inclusion" else "Meta-Regression Inclusion"

  # tau is at the origin of the fitted design
  scale_note <- function(id, target) {
    design <- a$scale
    for (root in a$component_scale$roots) if (id == paste0("scale/", .scale_root_label(a, root))) design <- root$design
    moved <- .at_predictor_mean(design) && !.report_standardized(design, standardized_coefficients)
    paste0("exp(intercept) is the baseline heterogeneity SD", if (!moved) " (tau)", if (target) " of the indicated target",
           if (moved) paste0(", with ", .fitted_origin(design, FALSE)), ", already exponentiated. Other coefficients are changes in log(SD); exp(coefficient) is an SD multiplier.")
  }

  build_section <- function(section, title, id, comp, given = FALSE, footnotes = character(0)) {
    if (given && !conditional) return(NULL)
    keep <- vapply(blocks, function(b) identical(b$section, section), logical(1L))
    .estimate_bt_table(blocks[keep], probs, a$chain, given, diagnostics, title, id, comp, footnotes = footnotes, owners = .random_owners(a),
                       omitted = attr(blocks, "omitted"))
  }

  build_scale_tables <- function(given = FALSE) {
    if (given && !conditional) return(list())
    sc_blocks <- Filter(function(b) identical(b$section, "scale"), blocks)
    if (!length(sc_blocks)) return(list())
    sc_ids <- unique(vapply(sc_blocks, function(b) {
      if (is.null(b$scale_id)) "scale" else b$scale_id
    }, character(1L)))
    out <- list()
    for (sid in sc_ids) {
      sub <- Filter(function(b) identical(if (is.null(b$scale_id)) "scale" else b$scale_id, sid), sc_blocks)
      tgt <- sub[[1L]]$scale_target
      ttl <- if (is.null(tgt) || !nzchar(tgt)) "Scale" else paste0("Scale ", tgt)
      fn <- scale_note(sid, !is.null(tgt) && nzchar(tgt))
      tbl_id <- if (given) paste0("conditional ", sid) else sid
      out[[tbl_id]] <- .estimate_bt_table(sub, probs, a$chain, given, diagnostics, ttl, tbl_id, tbl_id, footnotes = fn, owners = .random_owners(a))
    }
    out
  }

  tables <- list(
    "inclusion"          = .inclusion_bt_table(component_rows, "Component Inclusion", diagnostics,
                                               "inclusion", "inclusion", logBF, BF01),
    "inclusion location" = .inclusion_bt_table(moderator_rows, loc_inc_title, diagnostics,
                                               "inclusion location", "inclusion location", logBF, BF01, footnotes = .scope_note(a)),
    "inclusion scale"    = .inclusion_bt_table(scale_rows, "Scale Inclusion", diagnostics,
                                               "inclusion scale", "inclusion scale", logBF, BF01),
    "common"             = build_section("common", common_title, "common", "common", FALSE),
    "conditional common" = build_section("common", common_title, "conditional common", "conditional common", TRUE),
    "location"           = build_section("location", loc_title, "location", "location", FALSE),
    "conditional location" = build_section("location", loc_title, "conditional location", "conditional location", TRUE)
  )
  tables <- c(tables, build_scale_tables(FALSE), build_scale_tables(TRUE), list(
    "bias"             = build_section("bias", "Publication Bias", "bias", "bias", FALSE),
    "conditional bias" = build_section("bias", "Publication Bias", "conditional bias", "conditional bias", TRUE)
  ))

  note <- .report_note(blocks)
  meta <- list(
    measure = a$measure,
    known_v_backend = list(
      known_v = !is.null(a$V),
      known_v_parameterization = a$mv$mode,
      known_v_effective_backend = a$mv$backend,
      known_v_parameterization_requested = a$mv$mode
    ),
    original_scale_unavailable = note
  )
  if (.selected(a)) {
    declarations <- lapply(Filter(function(b) b$kind == "selection", a$bias$branches), function(b) b$model)
    meta$selection_model <- if (length(unique(declarations)) == 1L) declarations[[1L]] else declarations
    meta$selection_sampling <- selection_sampler_info(fit = object)
  }

  result <- BayesTools::bt_table_set(
    tables = tables,
    id = "summary.brma",
    title = .analysis_title(a),
    warnings = if (!is.null(note)) list(note) else list(),
    metadata = meta
  )
  class(result) <- c("summary.brma", class(result))
  result
}

.summary_brma_slot <- function(x, name) {
  tbls <- .subset2(x, "tables")
  meta <- .subset2(x, "metadata")
  if (name == "name") return(.subset2(x, "title"))
  if (name %in% c("measure", "known_v_backend", "selection_model", "selection_sampling")) {
    return(meta[[name]])
  }
  get_tbl <- function(id) if (id %in% names(tbls)) tbls[[id]] else list()
  get_scale <- function(cond) {
    pref <- if (cond) "conditional scale" else "scale"
    hits <- names(tbls)[names(tbls) == pref | startsWith(names(tbls), paste0(pref, "/"))]
    if (!length(hits)) return(list())
    if (length(hits) == 1L) return(tbls[[hits[1L]]])
    tbls[hits]
  }
  switch(name,
    inclusion_components = get_tbl("inclusion"),
    inclusion_mods = get_tbl("inclusion location"),
    inclusion_scale = get_tbl("inclusion scale"),
    estimates = get_tbl("common"),
    estimates_conditional = get_tbl("conditional common"),
    estimates_mods = get_tbl("location"),
    estimates_mods_conditional = get_tbl("conditional location"),
    estimates_scale = get_scale(FALSE),
    estimates_scale_conditional = get_scale(TRUE),
    estimates_bias = get_tbl("bias"),
    estimates_bias_conditional = get_tbl("conditional bias"),
    NULL
  )
}

#' @rdname summary.brma
#' @method $ summary.brma
#' @order 2
`$.summary.brma` <- function(x, name) {
  if (name %in% c("schema", "version", "id", "title", "subtitle", "tables", "footnotes", "warnings", "metadata")) {
    return(.subset2(x, name))
  }
  val <- .summary_brma_slot(x, name)
  if (!is.null(val)) return(val)
  NextMethod("$")
}

#' @rdname summary.brma
#' @method [[ summary.brma
#' @order 2
`[[.summary.brma` <- function(x, i, ...) {
  if (...length() == 0L && is.character(i) && length(i) == 1L) {
    if (i %in% c("schema", "version", "id", "title", "subtitle", "tables", "footnotes", "warnings", "metadata")) {
      return(.subset2(x, i))
    }
    val <- .summary_brma_slot(x, i)
    if (!is.null(val)) return(val)
  }
  NextMethod("[[")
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
  if (inherits(law, "bt_law")) return(BayesTools::bt_law_info(law)$natural_support)
  c(-Inf, Inf)
}

.law_is_truncated <- function(law) {
  if (inherits(law, "bt_law")) return(isTRUE(BayesTools::bt_law_info(law)$truncated))
  FALSE
}

.law_label <- function(law, contrast = NULL, digits = 2) {
  if (inherits(law, "bt_law")) {
    info <- BayesTools::bt_law_info(law, digits = as.integer(digits), show_contrast = FALSE)
    lbl <- if (inherits(law, "structured_law")) info$short_label else info$label
    if (is.null(contrast)) return(lbl)
    prefix <- switch(contrast,
      meandif = "mean difference contrast: m",
      orthonormal = "orthonormal contrast: m",
      paste0(contrast, " contrast: "))
    return(paste0(prefix, lbl))
  }
  as.character(law$distribution)[1L]
}

# Model and estimand in `.model_states()`.
.model_axes <- function(a) {
  axes <- list()
  inclusion <- BayesTools::bt_model_inclusion(a$fit$model, given = TRUE)
  for (term in names(inclusion)) {
    id <- names(a$priors)[match(term, a$group)]
    contrast <- if (term %in% names(a$design$contrast)) a$design$contrast[[term]]
    p <- inclusion[[term]]
    if (term %in% .mixture_terms(a)) {
      components <- if (identical(id, a$budget$id)) {
        c(if (p < 1) list(.prior_component(a$nulls[[id]], 1 - p)),
          Map(.prior_component, a$budget$total$laws, a$budget$total$probability * p))
      } else .coordinate_prior(a,id)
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


#' @rdname summary_models
#' @method summary_models default
#' @order 2
summary_models.default <- function(object, ...) {
  .invalid("Model probabilities require a model-averaged analysis.")
}

# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Declared marginal and individual models
#'
#' Tabulates marginal or joint model probabilities and evidence.
#'
#' @section Model and estimand of model probabilities:
#' For independent declared axes with masses \eqn{\pi_{jk}} the individual
#' model \eqn{m} has prior probability \eqn{\prod_j\pi_{j,m_j}}. A joint prior of gates
#' gives the probability of their configuration in place of the product.
#' Its posterior mass is the joint probability of the same state tuple.
#'
#' @section Derivation:
#' 1. Keep varying visible axes from `.model_axes()`. For marginal tables
#'    use one indicator \eqn{1\{M_j=k\}} per state.
#' 2. For individual models form the Cartesian `grid` and multiply
#'    declared prior masses. Match occupied tuples from `.model_groups()`.
#'    Pass `membership` equality and each prior mass to `.inclusion_row()`.
#'    With no varying axes the only joint model has mass one.
#'    `BayesTools::bt_gate_mass()` gives the mass of the gates of a joint prior. Omit
#'    impossible configurations, and split an open axis by the masses of its components.
#'
#' @section What must not change:
#' Include unvisited declared models. Posterior axes can be dependent.
#' Compare each model with its entire complement.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' * `tests/testthat/test-summary.R`
#'
#' @param object Model-averaged fit.
#' @param type Marginal or individual.
#' @param include_mcmc_diagnostics Include diagnostic error.
#' @param ... Method options.
#' @return Model tables.
#' @name summary_models.RoBMA
#' @noRd
NULL

#' @name summary_models
#' @title Summarize model probabilities
#'
#' @description Creates marginal or individual model-weight summaries for
#' RoBMA-class product-space objects.
#'
#' @details Marginal tables show prior and posterior probabilities and
#' inclusion Bayes factors for the states of each varying component. Individual
#' tables use the product of the component prior masses and retain combinations
#' without posterior draws. A joint prior of the components replaces the product, as with
#' `prior_mods = prior_R2()`, whose moderators need heterogeneity. Impossible
#' combinations are left out. With all components fixed, the marginal set is
#' empty and the individual table shows a single model. A marginal row compares
#' one state to the union of the other states of that component. An individual
#' row compares one model to all other models. The `Hypothesis` column in a
#' marginal table labels null and alternative states. Several states can belong
#' to the same hypothesis. See [summary.brma()] for a test combining all
#' alternative states.
#'
#' The inclusion Bayes factor divides posterior odds by prior odds. When all
#' draws agree on the state and at least two draws are available, the table
#' reports a bound using one draw in the opposite state. For example, with
#' equal prior odds and all N draws in favor, the displayed inclusion Bayes
#' factor exceeds N - 1. For a bound,
#' \code{\link[BayesTools]{bt_table_cells}} gives its operator, numerator and
#' denominator, and \code{as.data.frame()} exports the operator in a companion
#' \code{*_bound_operator} column. Reported posterior probabilities remain the
#' actual frequencies. The tables of \code{summary()} and
#' \code{summary_models()} use the same bounds. Odds comparisons are undefined
#' for components fixed a priori.
#'
#' @param object A fitted model-averaged analysis.
#'
#' @param type Use \code{"marginal"} for probabilities within each component or
#' \code{"individual"} for all possible combinations of the declared component
#' states.
#'
#' @param include_mcmc_diagnostics Include Monte Carlo errors for inclusion
#' Bayes factors where available.
#'
#' @param ... Table options for printing. Leave empty for the summary.
#'
#' @param x A model probability summary.
#'
#' @param digits Number of decimal places for printed values.
#' The default uses three places and adapts Bayes factor precision to magnitude.
#'
#' @param scientific Use \code{1.234 x 10^6} notation for Bayes factors with
#' magnitude at least \code{1e5}. Bayes factors below one print as \code{1/x}.
#'
#' @param name Name of a summary field.
#'
#' @param i Field name or list index.
#'
#' @return A `summary_models.RoBMA` table set. The `type` field identifies which
#' of `marginal` and `individual` holds the results. Printing returns the input
#' invisibly.
#'
#' @seealso [summary.brma()], [as.data.frame.summary_models.RoBMA()]
#'
#' @examples
#' \dontrun{
#' if (requireNamespace("metadat", quietly = TRUE)) {
#'   data(dat.lehmann2018, package = "metadat")
#'   fit <- RoBMA(yi = yi, vi = vi, data = dat.lehmann2018, measure = "SMD")
#'
#'   summary_models(fit)
#'   summary_models(fit, type = "individual")
#' }
#' }
#' @order 1
#' @rdname summary_models
#' @method summary_models RoBMA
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
  # D4 (M1): filter to varying axes (> 1 declared state) inside summary_models.RoBMA()
  # only (never inside .model_axes(), which plot_models() relies on).
  varying <- vapply(axes, function(ax) length(ax$states) > 1L, logical(1L))
  axes <- axes[varying]

  comp_root_ids <- if (!is.null(a$component_scale)) {
    vapply(a$component_scale$roots, function(root) root$id, character(1L))
  } else character(0)

  # Relabel declared random gates as Excluded / Included for display
  for (key in intersect(names(axes), names(a$mv$gate_labels))) {
    if (length(axes[[key]]$states) == 2L) {
      axes[[key]]$labels <- c("Excluded", "Included")
    }
  }

  title <- function(key) {
    if (key %in% names(a$mv$gate_labels)) return(paste0("Random: ", .gate_label(a$mv, key)))
    if (key == "rho" && .has_allocation_rho(a)) return("Heterogeneity allocation")
    if (startsWith(key, "scale:")) return(paste0("Scale: ", .scale_key_label(a, key)))
    if (key %in% comp_root_ids) {
      r_idx <- match(key, comp_root_ids)
      return(paste0("Random: ", .scale_root_label(a, a$component_scale$roots[[r_idx]])))
    }
    if (key == "tau" && length(a$mv$switches)) return("Heterogeneity before exclusion")
    .component_name(key)
  }
  titles <- vapply(names(axes), title, "", USE.NAMES = FALSE)

  if (!length(axes)) {
    if (type == "marginal") {
      tables <- list()
      fn_set <- list("All model components are fixed (no varying model axes).")
    } else {
      rows <- list("model 1" = .inclusion_row(rep(TRUE, nrow(a$events)), 1, a$chain, diagnostics))
      tbl <- .inclusion_bt_table(
        rows = rows, title = "Individual Models", diagnostics = diagnostics,
        id = "individual models", component = "individual models", role = "model"
      )
      tables <- list("individual models" = tbl)
      fn_set <- list()
    }
    result <- BayesTools::bt_table_set(
      tables = tables,
      id = "summary_models.RoBMA",
      title = NULL,
      footnotes = fn_set,
      metadata = list(name = .analysis_title(a), type = type)
    )
    class(result) <- c("summary_models.RoBMA", class(result))
    return(result)
  }

  if (type == "marginal") {
    states <- .model_states(a)
    tables <- lapply(seq_along(axes), function(j) {
      key <- names(axes)[j]
      ttl <- titles[j]
      axis <- axes[[key]]
      rows <- lapply(seq_along(axis$states), function(i) {
        .inclusion_row(states[, key] == axis$states[i], axis$prior[i], a$chain, diagnostics, bounded = TRUE,
                       scope = .inclusion_scope(a, key))
      })
      names(rows) <- make.unique(axis$labels)
      null <- if (key == "bias") !a$bias$alternative else if (!is.null(axis$null)) axis$null else axis$states == 1L
      .inclusion_bt_table(
        rows = rows, title = ttl, diagnostics = diagnostics,
        id = ttl, component = ttl,
        extra_cols = list(Hypothesis = ifelse(null, "Null", "Alternative")),
        extra_specs = list(BayesTools::bt_column_spec("Hypothesis", "Hypothesis", type = "string")),
        role = "model", footnotes = if (key %in% a$budget$gate_prior$terms) .scope_note(a)
      )
    })
    names(tables) <- titles
  } else {
    dimensions <- vapply(axes, function(x) length(x$states), integer(1))
    if (prod(dimensions) * length(axes) > .Machine$integer.max) {
      .unsupported("An individual model table of this size")
    }
    grid <- expand.grid(unname(lapply(axes, `[[`, "states")), KEEP.OUT.ATTRS = FALSE)
    labels <- list()
    label_specs <- list()
    export_names <- make.unique(make.names(titles), sep = "_")
    joint <- a$budget$gate_prior
    mass <- rep(1, nrow(grid))
    if (!is.null(joint)) {
      open <- vapply(joint$gates, function(gate) !(if (is.null(axes[[gate]]$null)) axes[[gate]]$states == 1 else axes[[gate]]$null)[match(grid[[match(gate, names(axes))]], axes[[gate]]$states)], logical(nrow(grid)))
      mass <- BayesTools::bt_gate_mass(a$model, open)
      grid <- grid[mass > 0, , drop = FALSE]
      mass <- mass[mass > 0]
    }
    for (j in seq_along(axes)) {
      axis <- axes[[j]]
      index <- match(grid[[j]], axis$states)
      if (!names(axes)[j] %in% joint$gates) mass <- mass * axis$prior[index] else if (!is.null(axis$null)) {
        # The joint prior has the inclusion, and the axis the components given it.
        on <- !axis$null[index]
        mass[on] <- mass[on] * axis$prior[index][on] / sum(axis$prior[!axis$null])
      }
      labels[[titles[j]]] <- as.character(axis$labels[index])
      label_specs[[j]] <- BayesTools::bt_column_spec(titles[j], titles[j], type = "string",
                                                     export_name = export_names[j])
    }
    if (any(mass == 0)) .unsupported("Individual model probabilities below numerical range")
    groups <- .model_groups(a, names(axes))
    keys <- .model_keys(as.matrix(grid))
    occupied <- match(names(groups), keys)
    if (anyNA(occupied)) .invalid("A sampled state was not declared in the fitted model.")
    membership <- integer(nrow(a$events))
    for (j in seq_along(groups)) membership[groups[[j]]] <- occupied[j]
    rows <- lapply(seq_along(keys), function(i) {
      .inclusion_row(membership == i, mass[i], a$chain, diagnostics, bounded = TRUE)
    })
    names(rows) <- paste("model", seq_along(keys))
    tbl <- .inclusion_bt_table(
      rows = rows, title = "Individual Models", diagnostics = diagnostics,
      id = "individual models", component = "individual models",
      extra_cols = labels, extra_specs = label_specs, role = "model"
    )
    tables <- list("individual models" = tbl)
  }

  result <- BayesTools::bt_table_set(
    tables = tables,
    id = "summary_models.RoBMA",
    title = NULL,
    metadata = list(name = .analysis_title(a), type = type)
  )
  class(result) <- c("summary_models.RoBMA", class(result))
  result
}

#' @rdname summary_models
#' @method $ summary_models.RoBMA
#' @order 2
`$.summary_models.RoBMA` <- function(x, name) {
  if (name %in% c("schema", "version", "id", "title", "subtitle", "tables", "footnotes", "warnings", "metadata")) {
    return(.subset2(x, name))
  }
  meta <- .subset2(x, "metadata")
  tbls <- .subset2(x, "tables")
  if (name == "name") return(meta$name)
  if (name == "type") return(meta$type)
  if (name == "individual") return(if (identical(meta$type, "individual")) tbls[["individual models"]] else NULL)
  if (name == "marginal") return(if (identical(meta$type, "marginal")) tbls else NULL)
  NextMethod("$")
}

#' @rdname summary_models
#' @method [[ summary_models.RoBMA
#' @order 2
`[[.summary_models.RoBMA` <- function(x, i, ...) {
  if (...length() == 0L && is.character(i) && length(i) == 1L) {
    if (i %in% c("name", "type", "individual", "marginal")) return(`$.summary_models.RoBMA`(x, i))
  }
  NextMethod("[[")
}

#' @rdname as.data.frame.brma
#' @method as.data.frame summary.brma
#' @order 2
as.data.frame.summary.brma <- function(x, row.names = NULL, optional = FALSE,
                                       stringsAsFactors = FALSE, ...) {
  .no_dots(...)
  .flag(optional, "optional")
  .flag(stringsAsFactors, "stringsAsFactors")
  result <- NextMethod("as.data.frame")
  if (stringsAsFactors) {
    for (id in names(result)) if (is.character(result[[id]])) result[[id]] <- factor(result[[id]])
  }
  note <- x$metadata$original_scale_unavailable
  if (!is.null(note)) {
    attr(result, "original_scale_unavailable") <- note
    warning(warningCondition(note, class = "RoBMA_original_scale_unavailable", call = NULL))
  }
  result
}

#' @title Convert brma Summaries to a Data Frame
#'
#' @description Converts the non-empty tables displayed by a fitted \code{brma}
#' object or its \code{summary.brma} result to one plain, long-form data frame.
#' The leading \code{component} column identifies the summary section and
#' \code{parameter} retains the displayed row label. Printed quantile labels are
#' returned as syntactic \code{CI_} column names.
#'
#' @details When the original predictor scale is unavailable, the data frame
#' carries an `original_scale_unavailable` attribute and signals a
#' `RoBMA_original_scale_unavailable` warning. Bounds on Bayes factors have
#' companion `*_bound_operator` columns.
#'
#' @param x A fitted analysis or one of its summaries.
#'
#' @param row.names Optional row names for the exported data frame.
#'
#' @param optional Logical flag for compatibility with the generic.
#'
#' @param stringsAsFactors Convert character columns to factors.
#'
#' @param ... Unused.
#'
#' @return An unrounded data frame of estimates and inclusion results. Converting
#' a fit gives its default summary.
#'
#' @seealso [summary.brma()]
#' @order 1
#' @rdname as.data.frame.brma
#' @method as.data.frame brma
as.data.frame.brma <- function(x, row.names = NULL, optional = FALSE, stringsAsFactors = FALSE, ...) {
  .no_dots(...)
  as.data.frame(summary(x), row.names = row.names, optional = optional, stringsAsFactors = stringsAsFactors)
}

#' @title Convert Model-Weight Summaries to a Data Frame
#'
#' @description Converts every table displayed by a \code{summary_models.RoBMA}
#' object to one component-aware long data frame.
#'
#' @param x A model probability summary.
#'
#' @param row.names Optional row names for the exported data frame.
#'
#' @param optional Logical flag for compatibility with the generic.
#'
#' @param stringsAsFactors Convert character columns to factors.
#'
#' @param ... Unused.
#'
#' @return A plain \code{data.frame} with leading \code{component} and
#' \code{parameter} columns.
#'
#' @seealso [summary_models()]
#' @method as.data.frame summary_models.RoBMA
as.data.frame.summary_models.RoBMA <- function(x, row.names = NULL, optional = FALSE,
                                               stringsAsFactors = FALSE, ...) {
  .no_dots(...)
  .flag(optional, "optional")
  .flag(stringsAsFactors, "stringsAsFactors")
  result <- NextMethod("as.data.frame")
  if (stringsAsFactors) {
    for (id in names(result)) if (is.character(result[[id]])) result[[id]] <- factor(result[[id]])
  }
  result
}

.validate_digits <- function(digits, allow_null = FALSE) {
  if (is.null(digits) && isTRUE(allow_null)) return(NULL)
  if (!is.numeric(digits) || length(digits) != 1L || !is.finite(digits) ||
      digits != floor(digits) || digits < 0 || digits > 50) {
    .invalid("Supply an integer digits count between 0 and 50.")
  }
  as.integer(digits)
}

.fmt_bf_values <- function(values, bound = NULL, digits = NULL, scientific = TRUE, log = FALSE, na = "-") {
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

.format_plain_df <- function(df, digits = 3L, na = "-") {
  digits <- .validate_digits(digits)
  n <- nrow(df)
  clean <- as.data.frame(lapply(df, function(v) {
    if (is.integer(v)) { attributes(v) <- NULL; v }
    else if (is.numeric(v)) { attributes(v) <- NULL; v }
    else as.character(v)
  }), stringsAsFactors = FALSE, check.names = FALSE, optional = TRUE)
  cols <- lapply(names(clean), function(nm) {
    v <- clean[[nm]]
    tp <- if (is.integer(v)) "integer" else if (is.numeric(v)) "number" else "string"
    BayesTools::bt_column_spec(nm, nm, type = tp)
  })
  rn <- rownames(df)
  if (is.null(rn) || length(rn) != n) rn <- as.character(seq_len(n))
  rows_df <- data.frame(id = paste0("r", seq_len(n)), parameter = rn, label = rn, stringsAsFactors = FALSE)
  tbl <- BayesTools::bt_table("plain", clean, cols, rows_df)
  BayesTools::bt_format_table(tbl, digits = digits, na = na)
}

.print_formatted_table <- function(display, default_row_names = TRUE, dots = list()) {
  dots$digits <- NULL
  dots$scientific <- NULL
  if (is.null(dots$quote)) dots$quote <- FALSE
  if (is.null(dots$right)) dots$right <- TRUE
  if (is.null(dots$row.names)) dots$row.names <- default_row_names
  do.call(print, c(list(display), dots))
}

.summary_brma_args <- c("probs", "include_mcmc_diagnostics", "standardized_coefficients",
                        "conditional", "logBF", "BF01")
.summary_models_args <- c("type", "include_mcmc_diagnostics")

#' @rdname summary.brma
#' @method print summary.brma
#' @order 2
print.summary.brma <- function(x, digits = NULL, scientific = TRUE, ...) {
  digits <- .validate_digits(digits, allow_null = TRUE)
  .flag(scientific, "scientific")
  dots <- .check_print_dots(list(...), summary_args = .summary_brma_args)
  na_str <- if (is.null(dots$na.print)) "-" else dots$na.print
  dots$na.print <- NULL
  cat("\n")
  printer <- utils::getS3method("print", "bt_table_set")
  do.call(printer, c(list(x, digits = digits, scientific = scientific, na.print = na_str), dots))
  cat("\n")
  invisible(x)
}

#' @rdname summary_models
#' @method print summary_models.RoBMA
#' @order 2
print.summary_models.RoBMA <- function(x, digits = NULL, scientific = TRUE, ...) {
  digits <- .validate_digits(digits, allow_null = TRUE)
  .flag(scientific, "scientific")
  dots <- .check_print_dots(list(...), summary_args = .summary_models_args)
  na_str <- if (is.null(dots$na.print)) "-" else dots$na.print
  dots$na.print <- NULL
  cat("\n")
  printer <- utils::getS3method("print", "bt_table_set")
  do.call(printer, c(list(x, digits = digits, scientific = scientific, na.print = na_str), dots))
  invisible(x)
}

#' @rdname summary.brma
#' @method print brma
#' @order 2
print.brma <- function(x, digits = NULL, scientific = TRUE, ...) {
  digits <- .validate_digits(digits, allow_null = TRUE)
  .flag(scientific, "scientific")
  dots <- .check_print_dots(list(...), summary_args = .summary_brma_args)
  do.call(print, c(list(summary(x), digits = digits, scientific = scientific), dots))
  invisible(x)
}


.intercept_sd_range <- function() {
  .invalid("The SD at the scale intercept is beyond the representable range. Center the predictors of 'scale' or use standardized_coefficients = TRUE.")
}

# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Scale regression coefficients
#'
#' Supplies the scale table and plot values.
#'
#' @section Model and estimand of scale coordinates:
#' For SD \eqn{t\exp(z^T\alpha)} report the baseline SD and the changes
#' in log SD per unit contrast in the requested basis.
#'
#' @section Derivation:
#' 1. Put \eqn{(0,\alpha)} in `Z`. In raw units apply the coefficient map
#'    `BayesTools::bt_basis()` for `design`. Its first coordinate \eqn{c}
#'    gives baseline \eqn{\exp(\log t+c)} for \eqn{t>0}. Preserve zero otherwise.
#' 2. For slopes multiply the transformed coefficients by each term's
#'    contrast map. A change \eqn{b} multiplies the SD by \eqn{\exp(b)}.
#'
#' @section What must not change:
#' Only the intercept is exponentiated. A switched-off SD stays zero.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' * `tests/testthat/test-summary.R`
#' * `tests/testthat/test-estimates.R`
#'
#' @param a Prepared analysis.
#' @param standardized Keep fitted units.
#' @return A draw by coefficient matrix.
#' @noRd
.scale_coordinates <- function(a, standardized) {
  design <- a$scale
  ids <- design$ids
  Z <- a$draws[, c("tau", ids[-1L]), drop = FALSE]
  # Transform the positive slab and relative slopes separately. A
  # switched-off intercept contributes exact zero even after recentering.
  sd <- Z[, 1L]
  Z[,1L] <- 0
  if (!standardized) Z <- Z %*% t(bt_basis(design))
  Z[,1L] <- ifelse(sd == 0, 0, exp(log(sd) + Z[,1L]))
  if (any(!is.finite(Z))) .intercept_sd_range()
  colnames(Z) <- ids
  Z
}

# Model and estimand in `.scale_coordinates()` and `.reported_terms()`.
.scale_display <- function(a, standardized, coding = "effects") {
  Z <- .scale_coordinates(a, standardized)
  blocks <- list(tau = list(values = Z[, 1L, drop = FALSE], labels = "exp(intercept)", role = "sd",
                            event = a$events[, "tau"], section = "scale", term = "intercept"))
  terms <- .reported_terms(a, a$scale, standardized, coding)
  for (term in names(terms)) {
    key <- paste0("scale:", term)
    blocks[[key]] <- c(terms[[term]], list(event = a$events[, key], section = "scale", term = term))
  }
  blocks
}
