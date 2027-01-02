# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Marginal posterior density for a point test or a curve
#'
#' Combines normalized conditional densities across draws and models.
#'
#' @section Model and estimand of the continuous posterior ordinate:
#' Let \eqn{E} be the requested event, \eqn{C} the continuous branch,
#' \eqn{M} the model and \eqn{H} its retained nuisance coordinates.
#' For posterior draws given the data, the continuous part of the law
#' of \eqn{Y} given \eqn{E} has density almost everywhere
#' \deqn{d(t)=\sum_m \Pr(M=m,C\mid E)\,\mathrm E[f_Y(t\mid H,m,C,E)\mid m,C,E].}
#' Its integral is \eqn{\Pr(C\mid E)}. Structural atoms contribute only
#' to the discrete part of the law.
#'
#' @section Derivation:
#' 1. `keep` selects \eqn{E}. `active` removes atoms within it, giving
#'    `rows` in original order. `.scalar_plan()` or `.ordinate_plan()`
#'    supplies the conditional kernel \eqn{K_i} on \eqn{[L_i,U_i]},
#'    the sampled coordinate \eqn{X_i} and, when needed, the inverse
#'    \eqn{x=g_i(t)} from the target to that coordinate.
#' 2. Write \eqn{Z_i=\int_{L_i}^{U_i} K_i(x)\,dx}. Changing variables
#'    in the normalized conditional gives the qCMDE contribution.
#'    IWMDE uses a normalized proposal \eqn{q_i} on the original support:
#'    \deqn{D_{Qi}(t)=\frac{K_i(g_i(t))|g_i'(t)|}{Z_i},\qquad D_{Ii}(t)=q_i(X_i)\frac{K_i(g_i(t))|g_i'(t)|}{K_i(X_i)}.}
#'    For fixed proposal, averaging the latter over \eqn{X_i} with law
#'    \eqn{K_i/Z_i} cancels the denominator and integrates \eqn{q_i}
#'    to one. With \eqn{q_i=K_i/Z_i}, as for parts of a divided total and for small
#'    strata, both methods are equal. Direct rows supply the normalized contribution for either
#'    method. Outside conditional support the contribution is zero.
#'    At a product endpoint the one-sided limit belongs to the marginal
#'    density. Averaging at the endpoint with `.scalar_plan()` can miss a
#'    finite contribution from two factors approaching their limits together.
#' 3. `BayesTools::bt_ordinate()` receives the plan, `at`, source IDs,
#'    chain labels, method, controls and full selected population with
#'    its activity mask. Selection integration controls go to the
#'    likelihood. With \eqn{N} selected rows, \eqn{N_C} active rows and
#'    evaluated active subset \eqn{I}, its estimate is
#'    \deqn{\widehat d(t)=\frac{N_C}{N}\frac{1}{|I|}\sum_{i\in I}D_i(t).}
#'    With strata \eqn{g} of \eqn{N_g} active and \eqn{I_g} evaluated rows the average is
#'    \eqn{\sum_g(N_g/N_C)|I_g|^{-1}\sum_{i\in I_g}D_i(t)}.
#'    The sampled model frequencies already carry posterior model weights.
#'    IWMDE normalization mass is a diagnostic only.
#' 4. `.ordered_special_point_groups()` and `.select_varying_split()`
#'    separate points needing different coordinates. Restore grid order
#'    after evaluating each group. For two-sided ordered zero limits the
#'    codes \eqn{1,-1,0} request paired estimates \eqn{D_+,D_-} and
#'    \eqn{P=(D_++D_-)/2}. For each batch or between-chain variance form,
#'    expanding the two squares gives
#'    \deqn{V(D_+-D_-)=2V(D_+)+2V(D_-)-4V(P).}
#'    `se_diff` uses the square root of the larger nonnegative estimate.
#'    Refuse a missing side opposite a positive side, or a gap exceeding
#'    both \eqn{3.5} such errors and \eqn{0.02\max(D_+,D_-)}. Otherwise
#'    report the pooled ordinate and its own precision.
#' 5. For a single ungrouped test `.misses_component()` counts evaluated
#'    lines covering `at` in each component against the available count
#'    capped at ten for all-Gaussian plans and one otherwise. A shortfall
#'    triggers all rows for Gaussian plans or no finite terms. Otherwise
#'    flag the estimate. `.density_diagnostics_row()` records the result.
#'
#' @section What must not change:
#' Keep the full event denominator, chain membership and zero
#' contributions. Compare paired limits before pooling. A failed
#' normalization must remain visible.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' `maths/checks/density-scalar-tests.wl`, `tests/testthat/test-maths-scalar-tests.R`,
#' `tests/testthat/test-density.R` and `tests/testthat/test-ordered-levels.R`.
#' @noRd
.ordinate_result <- function(a, target, projected, at, method, control, label, plot = FALSE,
                             variance_scale = FALSE) {
  .density_check_family(a, method)
  bt_control <- control
  if (is.list(bt_control) && "integration_control" %in% names(bt_control)) {
    ic <- bt_control$integration_control
    bt_control$integration_control <- NULL
    if (!is.null(ic) && !is.null(a$selection)) {
      a <- as.list.environment(a, all.names = TRUE)
      a$selection$control <- ic
    }
  }
  keep <- projected$event
  active <- !as.numeric(projected$atom)
  rows <- which(keep)[active]
  tag <- if (plot) "plot" else "ordinate"

  eval_plan <- function(plan_use, at_use, rows_use = rows, active_use = active) {
    if (isTRUE(plan_use$two_sided_zero)) {
      # Evaluate right-hand (0+), left-hand (0-), and paired pooled 0.5*(D+ + D-)
      # on one normalized chart and apply the parallelogram identity separately
      # to the batch and between-chain variance quadratic forms before taking max.
      raw <- BayesTools::bt_ordinate(
        plan_use, at = c(1, -1, 0), ids = rows_use, chain = a$chain[rows_use], method = method,
        control = bt_control, population = list(chain = a$chain[keep], active = active_use)
      )
      d_pos <- raw$values[1L]; d_neg <- raw$values[2L]; d_pool <- raw$values[3L]
      f_pos <- raw$finite_terms[1L]; f_neg <- raw$finite_terms[2L]
      vb <- ifelse(is.finite(raw$batch_variance), raw$batch_variance, 0)
      vc <- ifelse(is.finite(raw$between_variance), raw$between_variance, 0)
      v_b_diff <- max(0, 2 * vb[1L] + 2 * vb[2L] - 4 * vb[3L])
      v_c_diff <- max(0, 2 * vc[1L] + 2 * vc[2L] - 4 * vc[3L])
      se_diff <- sqrt(max(v_b_diff, v_c_diff))
      if ((f_pos == 0 && d_neg > 0) || (f_neg == 0 && d_pos > 0) ||
          (max(d_pos, d_neg) > 0 && abs(d_pos - d_neg) > max(3.5 * se_diff, 0.02 * max(d_pos, d_neg)))) {
        .density_stop(
          "The posterior density has unequal left and right limits at zero for this two-sided ordered total.",
          kind = "method"
        )
      }
      k_at <- length(at_use)
      raw$values <- rep(d_pool, k_at)
      raw$log_values <- rep(raw$log_values[3L], k_at)
      raw$relative_mcse <- rep(raw$relative_mcse[3L], k_at)
      raw$active_branch_relative_mcse <- rep(raw$active_branch_relative_mcse[3L], k_at)
      raw$sampling_relative_mcse <- rep(raw$sampling_relative_mcse[3L], k_at)
      raw$ess <- rep(raw$ess[3L], k_at)
      raw$max_weight_share <- rep(raw$max_weight_share[3L], k_at)
      raw$finite_terms <- rep(raw$finite_terms[3L], k_at)
      return(raw)
    }
    BayesTools::bt_ordinate(
      plan_use, at = at_use, ids = rows_use, chain = a$chain[rows_use], method = method,
      control = bt_control, population = list(chain = a$chain[keep], active = active_use)
    )
  }

  # When evaluating a grid that includes distinct special points (zero boundary,
  # lower/upper endpoints, or varying scalar split at zero), evaluate each chart group
  # separately and merge densities and diagnostics in the original grid order.
  ord_groups <- if (is.null(target$cases)) .ordered_special_point_groups(a, target$weights, rows, at) else NULL
  scalar_split <- is.null(ord_groups) && length(at) > 1L && any(at == 0) && !is.null(target$cases) && any(vapply(
    projected$branches[unique(projected$index[rows])],
    function(s) .select_varying_split(s, 0, variance_scale) != .select_varying_split(s, 1, variance_scale),
    logical(1)
  ))
  if (!is.null(ord_groups) || scalar_split) {
    if (!is.null(ord_groups)) {
      groups <- ord_groups$groups
      bulk_grp <- ord_groups$bulk_group
    } else {
      z_ix <- which(at == 0)
      p_ix <- setdiff(seq_along(at), z_ix)
      groups <- list(z_ix, p_ix)
      bulk_grp <- 2L
    }
    run_part <- function(at_sub) {
      plan_sub <- if (!is.null(target$cases)) {
        .scalar_plan(a, projected, rows, method, variance_scale = variance_scale, at = at_sub)
      } else {
        .ordinate_plan(a, target$weights, rows, method, at = at_sub)
      }
      out_sub <- eval_plan(plan_sub, at_sub)
      list(plan = plan_sub, result = out_sub,
           diagnostic = .density_diagnostics_row(a, method, label, at_sub, bt_control, length(rows), out_sub))
    }
    parts <- tryCatch(lapply(groups, function(g_idx) run_part(at[g_idx])), error = function(e) {
      reason <- conditionMessage(e)
      failure <- .density_diagnostics_row(a, method, label, at[1L], bt_control, length(rows), reason = reason)
      .density_stop(reason, failure, tag)
    })
    values <- numeric(length(at))
    for (gi in seq_along(groups)) values[groups[[gi]]] <- parts[[gi]]$result$values
    diagnostic <- do.call(rbind, lapply(parts, `[[`, "diagnostic"))
    ord <- order(unlist(groups, use.names = FALSE))
    diagnostic <- diagnostic[ord, , drop = FALSE]
    rownames(diagnostic) <- NULL
    if (plot) {
      bulk_plan <- parts[[bulk_grp]]$plan
      display <- if (is.null(bulk_plan$display)) bulk_plan$x else bulk_plan$display
      .density_check_curve(diagnostic, display, a$events[rows, , drop = FALSE])
    } else {
      bad <- diagnostic$status != "ok"
      if (any(bad)) .density_stop(diagnostic$failure_reason[which(bad)[1L]], diagnostic, tag)
      warns <- unique(diagnostic$warnings[nzchar(diagnostic$warnings)])
      if (length(warns)) {
        warning(warningCondition(paste(warns, collapse = " / "), class = c("RoBMA_density_ordinate_warning",
          "RoBMA_density_warning"), call = NULL, diagnostics = diagnostic))
      }
    }
    return(list(density = values, diagnostics = diagnostic))
  }

  requested <- bt_control
  result <- tryCatch({
    plan <- if (!is.null(target$cases)) .scalar_plan(a, projected, rows, method, variance_scale = variance_scale, at = at) else {
      .ordinate_plan(a, target$weights, rows, method, at = at)
    }
    value <- eval_plan(plan, at)
    if (length(at) == 1L && !plot && .misses_component(plan, value, rows, at)) {
      # normal densities need little computation, so that all draws are used
      if (!anyNA(plan$gaussian[, 1L]) || !value$finite_terms) {
        bt_control$samples <- Inf
        value <- eval_plan(plan, at)
      } else value$missed <- TRUE
    }
    value$missed <- isTRUE(value$missed) || isTRUE(plan$unverified)
    value
  }, error = function(e) {
    reason <- conditionMessage(e)
    failure <- .density_diagnostics_row(a, method, label, at[1L], requested, length(rows), reason = reason)
    .density_stop(reason, failure, tag)
  })
  diagnostic <- .density_diagnostics_row(a, method, label, at, requested, length(rows), result)
  if (plot) {
    .density_check_curve(diagnostic, if (is.null(plan$display)) plan$x else plan$display,
                         a$events[rows, , drop = FALSE])
  } else {
    if (diagnostic$status != "ok") .density_stop(diagnostic$failure_reason, diagnostic, tag)
    if (nzchar(diagnostic$warnings)) {
      warning(warningCondition(diagnostic$warnings, class = c("RoBMA_density_ordinate_warning",
        "RoBMA_density_warning"), call = NULL, diagnostics = diagnostic))
    }
  }
  list(density = result$values, diagnostics = diagnostic)
}

# Do the evaluated draws miss a component of the priors? A component with few
# draws can have most of the posterior density at the tested value, and the
# precision of the other components does not show that it is missing. Draws
# contribute if the limits of the priors include the value.
# Model and estimand in .ordinate_result().
.misses_component <- function(plan, value, rows, at) {
  if (is.null(plan$component) || length(value$ids) == length(rows)) return(FALSE)
  limits <- if (is.null(plan$limits)) plan[c("lower", "upper")] else plan$limits
  use <- limits$lower <= at & limits$upper >= at
  needed <- if (anyNA(plan$gaussian[, 1L])) 1L else 10L
  component <- factor(plan$component)
  any(table(component[use & rows %in% value$ids]) < pmin(needed, table(component[use])))
}

# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Precision of a posterior density curve
#'
#' Checks the ordinate estimates over the displayed grid.
#'
#' @section Model and estimand of curve precision:
#' For estimated continuous posterior heights \eqn{d_j} and relative
#' errors \eqn{r_j}, measure absolute Monte Carlo error relative to
#' the peak. The bulk covers the empirical fifth through 95th percentiles
#' of the continuous draws `x` on the displayed coordinate.
#'
#' @section Derivation:
#' 1. Multiply relative error by height to recover absolute error.
#'    Divide by \eqn{\max_j d_j}, giving `errors` and, separately,
#'    `sample_errors` for row subsampling. Reject either at or above
#'    \eqn{0.25} anywhere. Require finite heights, nonempty bulk, valid
#'    bulk status and stability and quadrature checks across the grid.
#' 2. For `n` evaluated rows require bulk relative error below \eqn{0.25},
#'    effective count at least \eqn{\min(50,\max(4,n/4))} and largest
#'    contribution share below \eqn{0.25}. Multiple observed event
#'    patterns require at least 300 rows.
#' 3. Warn below 500 rows, at bulk error or largest share of at least
#'    \eqn{0.10}, or below effective count \eqn{\min(100,\max(20,n/2))}.
#'
#' @section What must not change:
#' The peak rescales errors only. A tail point with tiny density can
#' have large relative error and small absolute error.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' `tests/testthat/test-density.R` and `tests/testthat/test-marginal-method.R`.
#' @noRd
.density_check_curve <- function(d, x, events) {
  quantiles <- stats::quantile(x, c(.05, .95))
  bulk <- d$evaluation_value >= quantiles[1L] & d$evaluation_value <= quantiles[2L]
  n <- d$evaluated_rows[1L]
  ess_min <- min(50, max(4, .25 * n))
  errors <- d$relative_mcse * d$ordinate / max(d$ordinate)
  sample_errors <- d$sampling_relative_mcse * d$ordinate / max(d$ordinate)
  if (!any(bulk) || any(!is.finite(d$ordinate)) || any(d$status[bulk] != "ok") ||
      any(d$stability_relative_error >= d$stability_rejection_threshold) ||
      any(d$quadrature_relative_change >= .05) ||
      (n < 300L && nrow(unique(events)) > 1L) ||
      any(!is.finite(d$relative_mcse[bulk]) | d$relative_mcse[bulk] >= .25 |
          !is.finite(d$ess[bulk]) | d$ess[bulk] < ess_min | d$max_weight_share[bulk] >= .25) ||
      any(errors >= .25 | sample_errors >= .25, na.rm = TRUE)) {
    .density_stop("The posterior density failed its numerical or precision checks.",
                  d, "plot")
  }
  if (n < 500L || any(d$relative_mcse[bulk] >= .1 | d$ess[bulk] < min(100, max(20, .5 * n)) |
                      d$max_weight_share[bulk] >= .10)) {
    warning(warningCondition(paste0("Check posterior curve precision (", n, " estimator rows)."),
      class = c("RoBMA_density_plot_warning","RoBMA_density_warning"), call = NULL))
  }
  invisible(NULL)
}

# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Reliability of a likelihood-aware point ordinate
#'
#' Translates the evidence from `BayesTools::bt_ordinate()` into a status,
#' warnings and a precision grade for each requested point.
#'
#' @section Model and estimand of ordinate precision:
#' For posterior density estimate \eqn{\widehat d>0} under the selected
#' event, the relative Monte Carlo error is
#' \eqn{\mathrm{SE}(\widehat d)/\widehat d}. The row selection error
#' measures subsampling of the available continuous draws. Both are
#' conditional on the fitted proposal and omit prior uncertainty.
#'
#' @section Derivation:
#' 1. Read `relative_mcse`, `sampling_relative_mcse`, effective count,
#'    active mass, log ordinate and normalization diagnostics from
#'    `result`. The sampling fraction is \eqn{|I|/N_C} for evaluated IDs
#'    \eqn{I} and `eligible` count \eqn{N_C}. With nonnegative contributions
#'    \eqn{D_i}, the largest share is \eqn{\max_i D_i/\sum_i D_i}.
#'    A subset of active mixture rows uses a bound adding relative
#'    mass and active-branch errors. The sampling error is assessed separately.
#' 2. A missing computation or nonpositive or nonfinite height is
#'    unavailable. Distinguish underflow by a finite log height.
#'    For qCMDE warn at normalization error \eqn{0.025} and reject at
#'    \eqn{0.05}. For IWMDE use \eqn{0.05} and \eqn{0.10}. Quadrature
#'    change uses \eqn{0.025} and \eqn{0.05} for both methods.
#' 3. Both errors must be finite and at most `target_relative_mcse`.
#'    Warn also for relative error at least \eqn{0.05} or nonfinite,
#'    effective count or finite term count below 100, a largest share
#'    at least \eqn{0.20}, a missed component or a proposal fallback.
#'    `bf_grade_met` requires both targets, status `ok`, no warning
#'    and uncertainty assessed without the subset mass bound.
#'
#' @section What must not change:
#' Retain precision warnings even for available ordinates. Rejection
#' and a missed precision target have different consequences.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' `tests/testthat/test-density.R` and `tests/testthat/test-maths-scalar-tests.R`.
#' @noRd
.density_diagnostics_row <- function(a, method, label, at, control, eligible, result = NULL,
                                     reason = NA_character_) {
  q <- method == "qCMDE"
  warning_limit <- if (q) .025 else .05
  reject <- if (q) .05 else .10
  success <- !is.null(result)
  value <- function(name, default = NA_real_) if (success) result[[name]] else default
  ordinate <- value("values")
  log_ordinate <- value("log_values")
  error <- value("relative_mcse")
  sampling <- value("sampling_relative_mcse")
  stable <- value("normalization_relative_error")
  quadrature <- value("quadrature_relative_change")
  evaluated <- length(result$ids)
  closed <- isTRUE(result$exact)
  if (success) {
    status <- rep("ok", length(at))
    numerical <- ifelse(!is.finite(ordinate), "overflow", ifelse(ordinate > 0, "finite",
      ifelse(is.finite(log_ordinate), "underflow", "zero_without_log_evidence")))
    reason <- rep(NA_character_, length(status))
    if (stable >= reject || quadrature >= .05) {
      status[] <- "rejected"
      reason[] <- "Posterior normalization did not pass its stability check."
    }
    bad <- numerical != "finite"
    reason[bad] <- "The requested ordinate is not finite and positive."
    status[bad] <- "unavailable"
  } else {
    status <- "unavailable"
    numerical <- "not_computed"
  }
  target <- is.finite(error) & error <= control$target_relative_mcse
  sample_target <- is.finite(sampling) & sampling <= control$target_relative_mcse
  all_used <- success && eligible == evaluated
  warnings <- if (!success) "" else vapply(seq_along(at), function(i) {
    notes <- character()
    if (isTRUE(error[i] >= .05) || !is.finite(error[i])) {
      notes <- c(notes, "high error%(BF)")
    }
    if (!isTRUE(target[i]) || !isTRUE(sample_target[i])) {
      remedy <- if (all_used) "extend MCMC sampling" else "increase density_control$samples"
      notes <- c(notes, paste0("precision target missed (", remedy, ")"))
    }
    if (isTRUE(result$ess[i] < 100)) notes <- c(notes, "low ESS")
    if (isTRUE(result$max_weight_share[i] >= .2)) notes <- c(notes, "largest contribution at least 20%")
    if (isTRUE(result$missed)) notes <- c(notes, "imprecise for a component of the priors")
    if (result$finite_terms[i] < 100) notes <- c(notes, "fewer than 100 finite contributions")
    if (stable >= warning_limit || quadrature >= .025) notes <- c(notes, "check normalization stability")
    if (result$n_weight_fallbacks) notes <- c(notes, "marginal proposal used for an unidentified conditional fit")
    if (length(notes)) paste(notes, collapse = ", ") else ""
  }, "")
  # Without a fitted proposal IWMDE is the average of normalized densities.
  own <- !identical(result$n_proposals, 0L)
  grade <- status == "ok" & target & sample_target & !nzchar(warnings) &
    value("uncertainty_scope", "") != "selected_active_rows_with_mass_bound"
  data.frame(
    schema_version = 1L, algorithm_version = "rewrite-2", source_fingerprint = a$source,
    estimator = if (q) "q_grid_cmde" else "iwmde",
    internal_method = if (q) "conditional_density" else "chen_ratio",
    working_distribution = if (q) NA_character_ else if (own) "conditional_normal" else "normalized_conditional",
    normalization_basis = if (closed) "exact_gaussian" else if (identical(result$normalization_chart, "logistic")) {
      "logistic_quadrature"
    } else "transformed_quadrature",
    ordered_error_status = NA_character_, block_numerator_relative_error = NA_real_,
    block_denominator_relative_error = NA_real_, block_max_order = NA_integer_,
    block_max_panels = NA_integer_, block_native_nodes = NA_integer_,
    density_method = method, parameter = label, level = NA_character_, requested_value = at,
    evaluation_value = at, requested_samples = control$samples, achieved_row_budget = evaluated,
    eligible_rows = eligible, evaluated_rows = evaluated, finite_terms = value("finite_terms"),
    active_mass = value("active_mass"), relative_mcse = error,
    active_branch_relative_mcse = value("active_branch_relative_mcse"),
    active_mass_relative_mcse = value("active_mass_relative_mcse"),
    mixture_mcse_type = value("uncertainty_scope", NA_character_),
    sampling_relative_mcse = sampling, sampling_fraction = if (eligible) evaluated / eligible else NA_real_,
    mcmc_uncertainty_scope = value("uncertainty_scope", NA_character_),
    sampling_uncertainty_type = paste0("finite_population_", value("sampling_design", "srswor")),
    ess = value("ess"), max_weight_share = value("max_weight_share"),
    normalization_relative_error = stable,
    stability_metric = if (q || !own) "ordinate_error_estimate" else "normalization_mass",
    stability_relative_error = stable, ordinate_relative_change = if (q) quadrature else NA_real_,
    lattice_resolution_relative_error = if (closed) 0 else NA_real_,
    normalization_truncation = if (q && success) 0 else NA_real_,
    normalization_truncation_status = if (closed) "exact" else "full_support",
    truncation_ordinate_bound = if (q && success) 0 else NA_real_,
    quadrature_relative_change = quadrature, pilot_gate_stopped = FALSE,
    pilot_bulk_ess = NA_real_, target_relative_mcse = control$target_relative_mcse,
    stability_warning_threshold = warning_limit, stability_rejection_threshold = reject,
    quadrature_warning_threshold = .025, quadrature_rejection_threshold = .05,
    warning_relative_mcse = .05, warning_min_finite_terms = 100L, warning_min_ess = 100L,
    warning_max_weight_share = .20, all_rows_used = success && eligible == evaluated,
    target_met = target, precision_target_met = target, sampling_target_met = sample_target,
    bf_grade_met = grade, n_weight_fallbacks = value("n_weight_fallbacks", NA_integer_),
    weight_fallback_reasons = if (isTRUE(result$n_weight_fallbacks > 0)) "conditional fit unavailable" else "",
    status = status, ordinate = ordinate, log_ordinate = log_ordinate, numerical_status = numerical,
    failure_reason = reason, warnings = warnings, row.names = NULL
  )
}

density_diagnostics <- function(object, ...) UseMethod("density_diagnostics")
density_diagnostics.default <- function(object, ...) {
  .no_dots(...)
  .density_stop("No stored likelihood-aware density diagnostics.", kind = "diagnostics")
}
density_diagnostics.BayesTools_hypothesis_BF <- function(object, ...) {
  .no_dots(...)
  diag <- if (inherits(object, "bt_table") || inherits(object, "bt_table_set")) {
    .subset2(object, "metadata")$density_diagnostics
  } else {
    attr(object, "density_diagnostics", exact = TRUE)
  }
  .density_table(diag)
}
density_diagnostics.RoBMA_density_ordinate_error <- function(object, ...) {
  .no_dots(...)
  .density_table(object$diagnostics)
}
.density_table <- function(x) {
  if (!is.data.frame(x) || !nrow(x)) .density_stop("No likelihood-aware point ordinate was computed.", kind = "diagnostics")
  class(x) <- c("RoBMA_density_diagnostics", "data.frame")
  x
}

# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Posterior curves and structural spikes
#'
#' Prepares the posterior law separately for each requested level.
#'
#' @section Model and estimand of the plotted posterior law:
#' Within the event returned by `.project_target()`, the law of the
#' reported quantity is \eqn{d(t)\,dt+\sum_j p_j\delta_{a_j}(dt)}.
#' Here \eqn{d} integrates to the continuous probability, and \eqn{p_j}
#' is the probability of structural value \eqn{a_j}.
#'
#' @section Derivation:
#' 1. Keep rows where the quantity is defined. Apply requested inclusion
#'    to the final nonzero contrast unless `.averages_spikes()` applies.
#'    A single model with spike-and-slab priors averages over the spike
#'    under either setting. Any reduction in retained rows also sets the
#'    curve's `conditional` flag. `.point_masses()` counts atoms
#'    at each distinct value. Divide by the total retained count,
#'    including continuous rows. A purely atomic law has no curve.
#' 2. For continuous draws with median \eqn{m} and SD \eqn{s}, extend
#'    their range by \eqn{s} on both sides and intersect with the bounds
#'    from `.scalar_bounds()` or `BayesTools::bt_continuous_support()`
#'    for the model, weights and event. Sample uniformly in the resulting
#'    interval or uniformly in \eqn{u=\operatorname{asinh}((x-m)/s)}
#'    and invert by \eqn{x=m+s\sinh u}. This selects evaluation sites.
#' 3. `.ordinate_result()` evaluates the continuous density there.
#'    Omit nonpositive SD sites before log or square transforms, and
#'    omit zero for a linear prior pole identified by
#'    `BayesTools::bt_linear_probability()`. With a divided total heterogeneity also omit
#'    zero and one if the prior density there is infinite or unknown. For \eqn{x>0},
#'    \deqn{d_{\log X}(\log x)=x d_X(x),\qquad d_{X^2}(x^2)=d_X(x)/(2x).}
#'    These follow by dividing by the forward derivative. Map bounds
#'    and spike locations by the same function.
#' 4. For a mixed display, `ratio` equals the largest curve height
#'    divided by the largest mass. Each spike height is `ratio` times
#'    its probability. With only one kind of measure the ratio is one.
#'
#' @section What must not change:
#' The grid window does not truncate or renormalize the law. Keep
#' structural probability separate from the height used for drawing.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' `tests/testthat/test-density.R` and `tests/testthat/test-marginal-method.R`.
#' @noRd
.posterior_density <- function(object, parameter, conditional, method, control = NULL,
                               standardized = FALSE, level = NULL, component = "auto") {
  a <- .analysis(object)
  if (.averages_spikes(a)) conditional <- FALSE
  method <- .density_method(method)
  control <- .density_controls(method, control)
  .density_check_family(a, method)
  scalar <- if (!inherits(object, "marginal_means.brma") && !identical(component, "mods")) {
    .scalar_target(a, parameter, standardized, component = component)
  }
  if (is.null(scalar)) {
    target <- .target(object, parameter, standardized, component = component)
    .require_affine(target)
    labels <- rownames(target$weights)
  } else {
    target <- scalar
    labels <- target$term
  }
  if (!is.null(level)) {
    design <- if (!is.null(target$design)) target$design else if (identical(target$component, "scale")) a$scale else a$design
    tc <- .term_cells(.full_design(a, design), target$term)
    key <- tc$level
    if (length(key) != length(labels)) .invalid("Select a level of a fitted factor.")
    use <- vapply(level, function(lv) {
      hit <- match(lv, labels)
      if (!is.na(hit)) return(hit)
      if (grepl("[", lv, fixed = TRUE)) {
        res <- tryCatch(BayesTools::bt_resolve_cell(lv, tc$cells),
                        BayesTools_cell_error = function(e) .invalid(conditionMessage(e)))
        return(as.integer(res))
      }
      hits <- which(key == lv)
      if (length(hits) == 1L) return(hits)
      if (length(hits) > 1L) {
        .invalid(paste0("Ambiguous factor level selector '", lv,
                        "'. Use a canonical label such as: ",
                        paste(labels[hits], collapse = ", "), "."))
      }
      res <- tryCatch(BayesTools::bt_resolve_cell(paste0(target$term, "[", lv, "]"), tc$cells),
                      BayesTools_cell_error = function(e) NA_integer_)
      as.integer(res)
    }, integer(1L))
    if (anyNA(use) || anyDuplicated(use) || is.null(dim(target$weights))) .invalid("Unknown or repeated density level.")
    target$weights <- target$weights[use, , drop = FALSE]
    labels <- labels[use]
  }
  curves <- spikes <- bounds_list <- list()
  retained <- integer(length(labels))
  for (j in seq_along(labels)) {
    t <- target
    if (is.null(scalar)) t$weights <- .contrast_row(target$weights, j)
    z <- .project_target(a, t, conditional && any(t$weights != 0))
    retained[j] <- nrow(z$values)
    x <- if (is.null(scalar)) as.numeric(z$values) else z$raw
    atoms <- as.logical(z$atom)
    if (any(atoms)) {
      points <- .point_masses(x[atoms], rep(1, sum(atoms)))
      spikes[[length(spikes) + 1L]] <- data.frame(x = points$x, mass = points$mass / length(x), group = labels[j])
    }
    if (all(atoms)) next
    active <- x[!atoms]
    bounds <- if (!is.null(scalar)) .scalar_bounds(z) else {
      BayesTools::bt_continuous_support(a$fit$model, t$weights, conditional, t$gate)
    }
    spread <- stats::sd(active)
    if (!is.finite(spread) || spread <= 0) .density_stop("Insufficient variation for a curve.", kind = "plot")
    lo <- max(bounds[1L], min(active) - spread)
    hi <- min(bounds[2L], max(active) + spread)
    if (control$display_grid == "uniform") {
      at <- seq(lo, hi, length.out = control$n_points)
    } else {
      center <- stats::median(active)
      outer <- asinh((c(lo, hi) - center) / spread)
      at <- center + spread * sinh(seq(outer[1L], outer[2L], length.out = control$n_points))
      at[c(1L, length(at))] <- c(lo, hi)
    }
    if (identical(target$power, 2L) || isTRUE(target$logged)) at <- at[at > 0]
    if (is.null(scalar) && any(at == 0)) {
      p0 <- tryCatch(BayesTools::bt_linear_probability(a$fit$model, t$weights, 0,
                                                       conditional = conditional, event = t$gate),
                     error = function(e) NULL)
      if (!is.null(p0) && is.infinite(p0$density)) at <- at[at != 0]
    }
    # The density of a part of a divided total can be infinite at its ends.
    if (!is.null(a$budget) && any(at %in% 0:1)) {
      finite <- function(x) is.finite(tryCatch(.prior_at(a, t, x, conditional, need = "density")$density, error = function(e) NA_real_))
      at <- at[!at %in% 0:1 | vapply(at, function(x) x %in% 0:1 && finite(x), NA)]
    }
    estimate <- .ordinate_result(a, t, z, at, method, control, labels[j], plot = TRUE)
    curves[[length(curves) + 1L]] <- data.frame(x = at, y = estimate$density, group = labels[j])
    bounds_list[[length(bounds_list) + 1L]] <- data.frame(
      group = labels[j], lower = bounds[1L], upper = bounds[2L], stringsAsFactors = FALSE
    )
  }
  lines <- do.call(rbind, curves)
  points <- do.call(rbind, spikes)
  bounds_df <- if (length(bounds_list)) do.call(rbind, bounds_list)
  if (isTRUE(target$logged)) {
    if (!is.null(lines)) {
      lines$y <- lines$y * lines$x
      lines$x <- log(lines$x)
    }
    if (!is.null(points)) points$x <- log(points$x)
    if (!is.null(bounds_df)) {
      bounds_df$lower <- ifelse(bounds_df$lower > 0, log(bounds_df$lower), -Inf)
      bounds_df$upper <- ifelse(bounds_df$upper > 0, log(bounds_df$upper), -Inf)
    }
  }
  if (identical(target$power, 2L)) {
    if (!is.null(lines)) {
      lines$y <- lines$y / (2 * lines$x)
      lines$x <- lines$x^2
    }
    if (!is.null(points)) points$x <- points$x^2
    if (!is.null(bounds_df)) {
      bounds_df$lower <- ifelse(bounds_df$lower >= 0, bounds_df$lower^2, 0)
      bounds_df$upper <- ifelse(bounds_df$upper >= 0, bounds_df$upper^2, 0)
    }
  }
  if (any(retained < nrow(a$draws))) conditional <- TRUE
  ratio <- if (length(curves) && length(spikes)) max(lines$y) / max(points$mass) else 1
  if (length(spikes)) points$y <- ratio * points$mass
  out <- list(labels = labels, levels = level, curves = lines, spikes = points, ratio = ratio, conditional = conditional,
              retained = if (length(unique(retained)) == 1L) retained[1L] else retained,
              total = nrow(a$draws))
  if (!is.null(bounds_df)) out$bounds <- bounds_df
  out
}

# Model and estimand in .transform_posterior().
.transform_bounds_pair <- function(lo, hi, measure = NULL, output_measure = NULL,
                                   transform = NULL, log_sd = FALSE) {
  # Analytic infinite endpoint resolution for standard monotone transforms
  if (isTRUE(log_sd)) {
    return(BayesTools::bt_transform_support(c(lo, hi), "log")$support)
  }
  # Check measure conversion first, then link transform
  cur <- c(lo, hi)
  if (!is.null(output_measure) && !is.null(measure)) {
    norm_out <- tryCatch(.normalize_effect_measure(output_measure, "output_measure"), error = function(e) output_measure)
    norm_src <- tryCatch(.normalize_effect_measure(measure, "measure"), error = function(e) measure)
    if (!identical(norm_out, norm_src)) {
      map_m <- function(v) {
        if (is.infinite(v)) {
          if (identical(norm_out, "COR")) return(if (v < 0) -1 else 1)
          return(v)
        }
        res <- tryCatch(.effect_transform(v, norm_src, norm_out, NULL), error = function(e) v)
        if (length(res) == 1L && !is.na(res)) res else v
      }
      cur <- sort(c(map_m(cur[1L]), map_m(cur[2L])))
    }
  }
  if (!is.null(transform) && !identical(tolower(transform), "identity")) {
    t_key <- tolower(as.character(transform)[1L])
    if (t_key %in% c("exp", "log", "tanh", "atanh", "inv_logit", "plogis", "logit", "qlogis", "sqrt")) {
      cur <- BayesTools::bt_transform_support(cur, t_key)$support
    } else {
      map_t <- function(v, fb) {
        if (!is.finite(v)) return(fb)
        res <- tryCatch(.effect_transform(v, if (!is.null(output_measure)) output_measure else measure, NULL, transform),
                        error = function(e) fb)
        if (length(res) == 1L && !is.na(res)) res else fb
      }
      cur <- sort(c(map_t(cur[1L], -Inf), map_t(cur[2L], Inf)))
    }
  }
  cur
}

# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Density in displayed units
#'
#' Converts a prepared posterior and any prior overlay to the same units.
#'
#' @section Model and estimand of a transformed density:
#' For an increasing differentiable measure conversion followed by a
#' link, write \eqn{Y=g(X)} for their composition. The displayed law
#' assigns each interval the original probability of its inverse image.
#'
#' @section Derivation:
#' 1. Differentiate \eqn{F_Y(g(x))=F_X(x)} on continuous pieces to get
#'    \eqn{d_Y(g(x))=d_X(x)/g'(x)}. `.effect_transform()` supplies
#'    `value` and `derivative`. Map spikes without changing their masses,
#'    then recompute the spike height ratio as in `.posterior_density()`.
#' 2. For bounds \eqn{[l,u]}, `.transform_bounds_pair()` maps endpoints
#'    by measure then link, taking limits at infinity. Correlation limits
#'    are \eqn{-1,1}. `BayesTools::bt_transform_support()` receives
#'    the endpoint pair and standard link name. Interior quantiles
#'    transform by \eqn{Q_Y(p)=g(Q_X(p))}. Map available windows and
#'    poles, then add poles already given in the target units.
#'
#' @section What must not change:
#' A structural zero has no finite logarithm. Refuse colliding spikes
#' or unresolved transformed heights. Preserve the fitted test scale.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' `tests/testthat/test-density.R`.
#' @noRd
.transform_posterior <- function(result, object, parameter, output_measure = NULL, transform = NULL) {
  marginal <- inherits(object, "marginal_means.brma")
  if (marginal && is.null(output_measure) && is.null(transform)) {
    output_measure <- object$output_measure
    transform <- object$transform
  }
  if (is.null(output_measure) && is.null(transform)) return(result)
  analysis <- .analysis(object)
  measure <- analysis$measure
  log_sd <- !marginal && (grepl("^tau2?($|_|[(])", parameter) || endsWith(parameter, "exp(intercept)")) && identical(toupper(transform), "LOG")
  if (log_sd) {
    if (!is.null(output_measure)) .invalid("A heterogeneity quantity has no change of outcome measure.")
    measure <- "sd"
  } else if (!marginal && grepl("^(scale:|log_tau[._])", parameter)) {
    if (!is.null(output_measure) || length(transform) != 1L || !identical(toupper(transform), "EXP")) {
      .invalid("A log-scale slope can only be exponentiated.")
    }
    measure <- "log_sd_ratio"
  } else if (!marginal && !parameter %in% c("mu", "effect", "intercept", "mu_intercept")) {
    if (!parameter %in% .term_names(analysis) && is.null(.find_column(analysis, parameter, TRUE, "mods")) && is.null(.find_column(analysis, parameter, FALSE, "mods")) || !is.null(output_measure) ||
        !identical(toupper(transform), "EXP")) .invalid("Only log-ratio location coefficients can be exponentiated.")
  }
  convert <- function(panel) {
    curves <- panel$curves
    spikes <- panel$spikes
    if (!is.null(curves)) {
      if (log_sd) {
        curves <- curves[curves$x != 0, , drop = FALSE]
        if (!nrow(curves)) .density_stop("The SD grid contains no positive coordinates.", kind = "plot")
      }
      map <- .effect_transform(curves$x, measure, output_measure, transform, derivative = TRUE)
      curves$x <- map$value
      curves$y <- curves$y / map$derivative
      if (any(!is.finite(curves$y))) {
        .density_stop("The transformed grid is numerically unresolved.", kind = "plot")
      }
      if (anyDuplicated(curves[c("group", "x")])) {
        dup <- duplicated(curves[c("group", "x")])
        y_scale <- max(1, max(abs(curves$y)))
        for (idx in which(dup)) {
          prev <- which(curves$group[seq_len(idx - 1L)] == curves$group[idx] &
                        curves$x[seq_len(idx - 1L)] == curves$x[idx])[1L]
          if (abs(curves$y[idx] - curves$y[prev]) > 1e-4 * y_scale) {
            .density_stop("The transformed grid is numerically unresolved.", kind = "plot")
          }
        }
        curves <- curves[!dup, , drop = FALSE]
        rownames(curves) <- NULL
      }
    }
    if (!is.null(spikes)) {
      if (log_sd && any(spikes$x <= 0)) {
        .density_stop("A structural zero has no finite logarithm. Request the positive conditional component.", kind = "plot")
      }
      spikes$x <- .effect_transform(spikes$x, measure, output_measure, transform)
      if (anyDuplicated(spikes[c("group", "x")])) {
        .density_stop("The transformed point masses are numerically unresolved.", kind = "plot")
      }
    }
    ratio <- if (!is.null(curves) && !is.null(spikes) && any(curves$y > 0)) {
      max(curves$y) / max(spikes$mass)
    } else 1
    if (!is.null(spikes)) spikes$y <- ratio * spikes$mass
    if (!is.null(panel$bounds)) {
      b <- panel$bounds
      for (i in seq_len(nrow(b))) {
        mapped <- .transform_bounds_pair(b$lower[i], b$upper[i], measure, output_measure, transform, log_sd)
        b$lower[i] <- mapped[1L]
        b$upper[i] <- mapped[2L]
      }
      panel$bounds <- b
    }
    if (!is.null(panel$range_window) && is.data.frame(panel$range_window) && nrow(panel$range_window)) {
      rw <- panel$range_window
      keep_rw <- rep(TRUE, nrow(rw))
      for (i in seq_len(nrow(rw))) {
        vals <- c(rw$lower[i], rw$upper[i])
        if (all(is.finite(vals)) && (!log_sd || all(vals > 0))) {
          tv <- tryCatch(.effect_transform(vals, measure, output_measure, transform), error = function(e) NULL)
          if (!is.null(tv) && length(tv) == 2L && all(is.finite(tv))) {
            tv <- sort(tv)
            rw$lower[i] <- tv[1L]
            rw$upper[i] <- tv[2L]
          } else {
            keep_rw[i] <- FALSE
          }
        } else {
          keep_rw[i] <- FALSE
        }
      }
      panel$range_window <- if (any(keep_rw)) rw[keep_rw, , drop = FALSE] else NULL
    }
    if (!is.null(panel$quantiles) && is.data.frame(panel$quantiles) && nrow(panel$quantiles)) {
      qdf <- panel$quantiles
      qcols <- intersect(c("q_lo", "q25", "q50", "q75", "q_hi"), names(qdf))
      if (length(qcols) == 5L) {
        keep_q <- rep(TRUE, nrow(qdf))
        for (i in seq_len(nrow(qdf))) {
          qv <- as.numeric(qdf[i, qcols])
          tv <- vapply(seq_along(qv), function(ii) {
            v <- qv[ii]
            if (!is.finite(v)) return(if (v < 0 && !log_sd && identical(toupper(transform), "EXP")) 0 else v)
            if (log_sd && v <= 0) return(if (ii == 1L) -Inf else NA_real_)
            res_q <- tryCatch(.effect_transform(v, measure, output_measure, transform), error = function(e) NA_real_)
            if (length(res_q) == 1L && is.finite(res_q)) {
              res_q
            } else if (ii == 1L) {
              if (!log_sd && identical(toupper(transform), "EXP")) 0 else -Inf
            } else if (ii == 5L) {
              Inf
            } else {
              NA_real_
            }
          }, numeric(1))
          if (all(is.finite(tv[2:4]))) {
            qdf[i, qcols] <- as.list(tv)
          } else {
            keep_q[i] <- FALSE
          }
        }
        panel$quantiles <- if (any(keep_q)) qdf[keep_q, , drop = FALSE] else NULL
      }
    }
    if (!is.null(panel$poles) && is.data.frame(panel$poles) && nrow(panel$poles)) {
      pdf <- panel$poles
      keep_p <- rep(TRUE, nrow(pdf))
      for (i in seq_len(nrow(pdf))) {
        px <- pdf$x[i]
        if (log_sd && px <= 0) {
          keep_p[i] <- FALSE
        } else {
          tx <- tryCatch(.effect_transform(px, measure, output_measure, transform), error = function(e) NA_real_)
          if (length(tx) == 1L && is.finite(tx)) pdf$x[i] <- tx else keep_p[i] <- FALSE
        }
      }
      panel$poles <- if (any(keep_p)) pdf[keep_p, , drop = FALSE] else NULL
    }
    if (!is.null(panel$target_poles) && is.data.frame(panel$target_poles) && nrow(panel$target_poles)) {
      tp <- panel$target_poles
      panel$poles <- if (is.null(panel$poles)) tp else {
        m_p <- rbind(panel$poles, tp)
        m_p <- m_p[!duplicated(paste(m_p$group, m_p$x, m_p$side, sep = "|")), , drop = FALSE]
        rownames(m_p) <- NULL
        m_p
      }
      panel$target_poles <- NULL
    }
    panel[c("curves", "spikes", "ratio")] <- list(curves, spikes, ratio)
    panel
  }
  result <- convert(result)
  if (!is.null(result$prior)) result <- .overlay_prior(result, convert(result$prior))
  result
}
