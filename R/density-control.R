# Density requests use one scalar chart per active row. The line direction
# satisfies t(v) = 1 for the requested linear functional t. Conditional draws
# hold the complementary coordinate beta - v * t(beta) fixed.
.robma_ordinate_plan <- function(x, log_kernel = NULL, gaussian = NULL, nuisance = NULL,
                                 lower = -Inf, upper = Inf, inverse = NULL,
                                 direct = FALSE, stratum = NULL, log_link = FALSE,
                                 display = NULL, two_sided_zero = FALSE) {
  plan <- BayesTools::bt_ordinate_plan(
    x = x, log_kernel = log_kernel, gaussian = gaussian, nuisance = nuisance,
    lower = lower, upper = upper, inverse = inverse,
    direct = direct, stratum = stratum,
    normalization_chart = if (isTRUE(log_link)) "logistic" else "tangent"
  )
  plan$display <- display
  plan$two_sided_zero <- isTRUE(two_sided_zero)
  plan
}

.density_method <- function(method) {
  choices <- c("KDE", "normal", "qCMDE", "IWMDE")
  if (!is.character(method) || length(method) != 1L || is.na(method) ||
      !tolower(method) %in% tolower(choices)) .invalid("Unknown density method.")
  choices[match(tolower(method), tolower(choices))]
}

.density_controls <- function(method, control) {
  if (method %in% c("KDE", "normal")) {
    if (length(control)) .invalid("Density controls require qCMDE or IWMDE.")
    return(NULL)
  }
  integration_control <- NULL
  if (is.list(control) && "integration_control" %in% names(control)) {
    ic <- control$integration_control
    control$integration_control <- NULL
    if (!is.null(ic)) {
      if (!is.list(ic) || !length(ic) || is.null(names(ic)) || anyDuplicated(names(ic)) ||
          !all(names(ic) %in% names(formals(set_selection_likelihood_control)))) {
        .invalid("Use integration_control from set_selection_likelihood_control().")
      }
      integration_control <- do.call(set_selection_likelihood_control, ic)
    }
  }
  out <- BayesTools::bt_density_control(method, control)
  out$integration_control <- integration_control
  out
}

.density_stop <- function(message, diagnostic = NULL, kind = "ordinate") {
  classes <- switch(kind,
    ordinate = c("RoBMA_density_ordinate_error", "BayesTools_hypothesis_unavailable"),
    plot = "RoBMA_density_plot_error",
    method = c("RoBMA_density_method_unavailable", "BayesTools_hypothesis_method",
               "BayesTools_hypothesis_unavailable"),
    shifted = c("RoBMA_shifted_sd", "RoBMA_density_method_unavailable", "BayesTools_hypothesis_method",
                "BayesTools_hypothesis_unavailable"),
    diagnostics = "RoBMA_density_diagnostics_unavailable")
  stop(errorCondition(message, class = c(classes, "RoBMA_density_error", "RoBMA_error"),
                      diagnostics = diagnostic, call = NULL))
}

.density_check_family <- function(a, method) {
  if (method == "IWMDE" && !identical(a$family, "normal")) {
    stop(errorCondition("IWMDE is unavailable for GLMMs. Use qCMDE.",
      class = c("RoBMA_density_method_glmm", "RoBMA_density_method_unavailable",
                "BayesTools_hypothesis_method", "RoBMA_density_error", "RoBMA_error"), call = NULL))
  }
}

# A moderator may supply the common random-effect SD. The graph samples
# its primitive once. A replacement must update both views of the same
# coordinate before evaluating the joint likelihood, and neither view
# may be used as an importance-weight nuisance predictor.
.shared_sd_axes <- function(a, ids) {
  source <- a$mv$shared_sd
  if (is.null(source)) return(NULL)
  aliases <- c(source, "tau")
  changed <- intersect(aliases, ids)
  if (!length(changed)) return(NULL)
  if (length(changed) != 1L) {
    .density_stop("The SD and its source refer to the same coefficient. Combine their weights first.", kind = "method")
  }
  c(changed, setdiff(aliases, changed))
}

.shared_sd_likelihood <- function(a, draws, axes, ordered = NULL) {
  draws[, axes[2L]] <- draws[, axes[1L]]
  for (unit in ordered) {
    shares <- if (is.null(unit$fixed)) draws[, unit$shares, drop = FALSE] else {
      matrix(unit$fixed, nrow(draws), length(unit$ids), byrow = TRUE)
    }
    draws[, unit$ids] <- draws[, unit$total] * shares
  }
  .joint_log_lik(a, draws)
}

