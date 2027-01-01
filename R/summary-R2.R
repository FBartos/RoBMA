# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Variance of the true effects explained by moderators and random effects
#'
#' Supplies `summary_R2()` for any prior.
#'
#' @section Model and estimand of the realized division of the heterogeneity:
#' For a draw of the parameters let \eqn{m_i=x_i^\top\beta} be the fitted location of
#' estimate \eqn{i} and \eqn{\sigma_i^2=z_i^\top\Sigma z_i} the marginal variance of its random
#' effects, with their full covariance matrix. Return
#' \deqn{M=\frac1n\sum_i(m_i-\bar m)^2,\qquad W=\frac1n\sum_i\sigma_i^2,\qquad T=\sqrt{M+W},\qquad R^2=\frac{M}{M+W}.}
#'
#' @section Derivation:
#' 1. For an estimate drawn at random, the law of total variance gives
#'    \eqn{\mathrm{Var}(\theta)=\mathrm{Var}_i(m_i)+E_i(\sigma_i^2)}, where the random
#'    effects have mean zero.
#' 2. `BayesTools::bt_explained_variance()` gives \eqn{M} with the covariances between the
#'    moderators, and the variance of every moderator on its own.
#' 3. `.prediction_variances()` gives \eqn{\sigma_i^2} of each block of random effects. Blocks
#'    are independent, so that they add up to \eqn{W}. Slopes of one block are correlated and
#'    have one row. For clusters split \eqn{\tau_i^2} by `rho`.
#' 4. The prior total of `.total_division()` differs in three ways. It adds the variances of
#'    the moderators without their covariances, counts the levels of factors with meandif or
#'    orthonormal contrasts equally, and counts excluded random effects as included.
#'    Report both if they differ.
#'
#' @section What must not change:
#' Every estimate has the same weight. A likelihood weight applies to the observed estimate,
#' not to its true effect. Variances of single moderators do not add up to \eqn{M}.
#'
#' @section Decisions:
#' * `2026-12-31-heterogeneity-prior-is-the-total`
#' * `2026-12-31-factor-share-of-r2-priors`
#'
#' @section Checks:
#' `tests/testthat/test-total-heterogeneity.R`
#'
#' @param a Analysis.
#' @return Draws of \eqn{M}, of the variance of each moderator and of each block.
#' @noRd
.heterogeneity_split <- function(a) {
  coefficients <- BayesTools::bt_contributions(a$model, a$draws)
  explained <- BayesTools::bt_explained_variance(a$design, coefficients)
  random <- if (length(a$mv$blocks)) {
    parts <- lapply(.prediction_variances(a, NULL, .prediction_scales(a)), rowMeans)
    matrix(unlist(parts), nrow(a$draws), dimnames = list(NULL, .component_labels(a$mv, names(parts))))
  } else {
    variance <- rowMeans(.tau_draws(a)^2)
    if (is.null(a$cluster)) cbind(random = variance) else {
      rho <- a$draws[, "rho"]
      cbind(between = variance * rho, within = variance * (1 - rho))
    }
  }
  list(moderators = explained$total, terms = explained$terms, random = random)
}

.column_list <- function(x) lapply(setNames(nm = colnames(x)), function(id) x[, id])

# Model and estimand in .heterogeneity_split().
summary_R2.brma <- function(object, probs = c(.025, .5, .975), conditional = FALSE, ...) {
  a <- .analysis(object)
  .no_dots(...)
  probs <- .estimate_probs(probs, allow_repeated = TRUE)
  .flag(conditional, "conditional")
  if (conditional && !a$averaged) .invalid("Conditional summaries require a model-averaged fit.")
  if (all(a$design$terms == "intercept")) .unsupported("'summary_R2()' of a model without moderators")
  parts <- .heterogeneity_split(a)
  random <- rowSums(parts$random)
  total <- parts$moderators + random
  share <- function(x, whole) x / ifelse(whole > 0, whole, NA_real_)
  measures <- list(total = sqrt(total), moderators = sqrt(parts$moderators), random = sqrt(random), R2 = share(parts$moderators, total))
  notes <- "The variances of 'moderators' and 'random' add up to that of 'total'. 'R2' is the share of the moderators."
  if (!is.null(a$budget)) {
    prior <- BayesTools::bt_total_budget_draws(a$budget, a$draws)
    if (any(abs(prior$total - measures$total) > 1e-8 * prior$total)) {
      measures[["total (prior)"]] <- prior$total
      measures[["R2 (prior)"]] <- prior$R2
      differences <- c("add the variances of the moderators without their correlations",
                       if (any(unlist(a$design$term_contrast) %in% c("meandif", "orthonormal"))) "count the levels of factors equally",
                       if (length(a$mv$switches)) "include the random effects that the model excludes")
      last <- length(differences)
      notes <- c(notes, paste0("'total (prior)' and 'R2 (prior)' are the quantities of the prior. They ",
                               paste(c(if (last > 1L) paste(differences[-last], collapse = ", "), differences[last]), collapse = " and "), "."))
    }
  }
  if (isTRUE(a$budget$remove)) {
    notes <- c(notes, "The share of an excluded moderator leaves the model, so that 'prior_heterogeneity' is the prior of the total with all moderators.")
  }
  tables <- list(total = .heterogeneity_table(measures, probs, "total", notes, "Division of the Heterogeneity"))
  if (ncol(parts$terms) > 1L) {
    shares <- share(parts$terms, rowSums(parts$terms))
    note <- "Each moderator is measured on its own, without its correlations with the others."
    omitted <- "with zero variance"
    if (conditional) {
      for (term in colnames(shares)) if (term %in% colnames(a$events)) shares[!a$events[, term], term] <- NA_real_
      note <- c(note, "Conditional on the inclusion of each moderator.")
      omitted <- "without the moderator or with zero variance"
    }
    tables$moderators <- .heterogeneity_table(.column_list(shares), probs, "moderators", note, "Moderators (Share of Their Variance)",
                                              role = "share", omitted = omitted)
  }
  if (ncol(parts$random) > 1L) {
    tables$random <- .heterogeneity_table(.column_list(share(parts$random, random)), probs, "random", title = "Random Effects (Share of Their Variance)",
                                           role = "share")
  }
  out <- BayesTools::bt_table_set(tables = tables, id = "summary_R2.brma", title = NULL)
  class(out) <- c("summary_R2.brma", "summary_heterogeneity.brma_list", class(out))
  out
}
