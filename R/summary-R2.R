# The total heterogeneity of the estimates divides into the variance of the
# fitted moderator part over the estimates and the mean marginal variance of the
# random effects. Every estimate has the same weight. A likelihood weight applies
# to the observed estimate, not to its true effect.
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

summary_R2.default <- function(object, ...) .invalid("Supply a fitted brma analysis.")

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
      notes <- c(notes, paste0("'total (prior)' and 'R2 (prior)' are the quantities of the prior. They add the variances of the moderators without their correlations",
                               if (length(a$mv$switches)) " and include the random effects that the model excludes", "."))
    }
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
