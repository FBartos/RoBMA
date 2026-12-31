# Density requests use one scalar chart per active row. The line direction
# satisfies t(v) = 1 for the requested linear functional t. Conditional draws
# hold the complementary coordinate beta - v * t(beta) fixed.
# MODEL AND ESTIMAND: ask the maintainer before changing them, and record the decision in
# BayesToolsVerse (.agents/decisions/). The computation may change if it still returns the
# same quantities.
#' Conditional coordinates for a posterior density
#'
#' `.ordinate_plan()` and the scalar and ordered plans pass one record per
#' active draw to `.ordinate_result()` for hypotheses and plots.
#'
#' @section Model and estimand of a posterior ordinate:
#' For posterior law proportional to the fitted data likelihood times the
#' declared prior, condition on the requested event \eqn{E}. Let \eqn{C}
#' select its continuous rows. The reported density of a scalar \eqn{Y} is
#' \deqn{f(y\mid E)=\Pr(C\mid E)\,\mathrm{E}[f(y\mid H,C,E)\mid C,E],}
#' where \eqn{H} denotes the fixed nuisance coordinates. Atoms retain their
#' own probability mass outside this density.
#'
#' @section Derivation:
#' 1. For a linear coordinate \eqn{X=l^\top\beta} choose \eqn{l^\top v=1}.
#'    Moving to \eqn{\beta+v(x-X)} preserves \eqn{H=\beta-vX}.
#'    Let \eqn{K(x)} be the conditional likelihood times prior on the row
#'    support. For inverse \eqn{x=g(y)} the conditional density is
#'    \deqn{\frac{K(g(y))|g'(y)|}{\int_{\rm lower}^{\rm upper} K(z)\,dz}.}
#' 2. `BayesTools::bt_ordinate_plan()` receives `x`, bounds, `log_kernel`
#'    or Normal parameters, invariant `nuisance`, `stratum` and `inverse`.
#'    `BayesTools::bt_ordinate()` uses normalized rows for qCMDE. An IWMDE
#'    contribution uses \eqn{q(X)K(g(y))|g'(y)|/K(X)} for normalized proposal
#'    \eqn{q}. Direct rows supply the final conditional log density for either
#'    method. Log links request logistic integration, others tangent.
#' 3. For `two_sided_zero`, evaluate both limits and their mean on the same
#'    rows. For each of the batch and between-chain variances compute
#'    \deqn{V(D_+-D_-)=2V(D_+)+2V(D_-)-4V((D_++D_-)/2).}
#'    Use the larger variance for the paired standard error. `.ordinate_result()`
#'    refuses a side with no finite terms opposite a positive limit, or a gap
#'    exceeding both 3.5 paired standard errors and 2% of the larger limit.
#'    Otherwise it reports the paired mean.
#'
#' @section What must not change:
#' Normalize in the sampled coordinate. Curve checks use `display` before
#' outer transformations. For scalar tests `.point_evidence()` can still
#' apply a multiplier, log or square Jacobian.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' `tests/testthat/test-density.R` and `tests/testthat/test-ordered-levels.R`.
#'
#' @param x Sampled row coordinates.
#' @param log_kernel Conditional log kernel for row and candidate pairs.
#' @param gaussian Matrix of exact untruncated means and SDs.
#' @param nuisance Invariant proposal predictors.
#' @param lower,upper Row support bounds.
#' @param inverse Map to the original coordinate with log absolute derivative.
#' @param direct Mask for already normalized contributions.
#' @param stratum Labels for distinct proposal and normalization groups.
#' @param log_link Use logistic integration for log-link rows.
#' @param display Target draws for curve checks before outer transformations.
#' @param two_sided_zero Request separate limits and their paired average.
#' @return A validated ordinate plan with display and boundary information.
#' @noRd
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
# See .shared_sd_likelihood() for the model and derivation.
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

# MODEL AND ESTIMAND: ask the maintainer before changing them, and record the decision in
# BayesToolsVerse (.agents/decisions/). The computation may change if it still returns the
# same quantities.
#' Joint likelihood with a shared moderator and SD
#'
#' `.ordinate_plan()` uses this score when a moderator supplies the common SD.
#'
#' @section Model and estimand of the shared coefficient likelihood:
#' For a Gaussian random-effects model let \eqn{s} denote both the moderator
#' coefficient and the SD. With other contributions \eqn{m}, moderator column
#' \eqn{x}, sampling covariance \eqn{V} and unit-scale random covariance
#' \eqn{K}, the joint data law is \eqn{N(m+xs,V+s^2K)}. The target is its
#' log likelihood at each proposed draw.
#'
#' @section Derivation:
#' 1. `.shared_sd_axes()` orders the changed coordinate before its alias.
#'    Copying `axes[1]` to `axes[2]` updates both occurrences of \eqn{s}.
#'    Rebuild every proposed ordered increment as total times share.
#' 2. With \eqn{r=y-m-xs} and \eqn{C=V+s^2K}, `.joint_log_lik()` scores
#'    the complete proposal. For the unweighted Gaussian law this gives
#'    \deqn{-\tfrac12[n\log(2\pi)+\log|C|+r^\top C^{-1}r].}
#'
#' @section What must not change:
#' The prior on the shared primitive enters the outer kernel once.
#' Neither alias is invariant under replacement.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' `tests/testthat/test-shared-sd-density.R`.
#'
#' @param a Prepared analysis.
#' @param draws Proposed parameter rows.
#' @param axes Changed coordinate and alias.
#' @param ordered Ordered units to update.
#' @return One joint log likelihood per proposal.
#' @noRd
.shared_sd_likelihood <- function(a, draws, axes, ordered = NULL) {
  draws[, axes[2L]] <- draws[, axes[1L]]
  for (unit in ordered) {
    draws[, unit$ids] <- draws[, unit$total] * .ordered_unit_shares(draws, unit)
  }
  .joint_log_lik(a, draws)
}

