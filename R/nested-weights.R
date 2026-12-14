# Freeze one pair in branch order, without changing its prior masses or
# global p-value partition. Other mechanisms retain their own coordinates.
.nested_weights <- function(plan, policy) {
  decline <- function(reason) list(realized = FALSE, branches = integer(), reason = reason)
  if (!isTRUE(policy[["sampler.nested.weights"]])) return(decline("Nested weights were not requested."))
  if (identical(policy[["selection.sampler"]], "jags.default")) {
    return(decline("The default JAGS sampler uses independent branch representations."))
  }
  if (isTRUE(policy[["all_sources_conditioned"]])) {
    return(decline("All selection sources are conditioned."))
  }
  if (length(plan$branches) < 2L) return(decline("There is no selection-weight mixture."))
  eligible <- vapply(plan$branches, function(branch) {
    branch$kind == "selection" && branch$side == "one-sided" &&
      branch$weights$type == "cumulative" &&
      length(branch$weights$alpha) == length(branch$steps) + 1L &&
      all(branch$weights$alpha == 1)
  }, logical(1))
  count <- vapply(plan$branches, function(branch) length(branch$steps), integer(1))
  pair <- integer()
  for (coarse in which(eligible & count == 2L)) {
    for (fine in which(eligible & count == 3L)) {
      if (!all(plan$branches[[coarse]]$steps == plan$branches[[fine]]$steps[-1L])) next
      if (length(pair)) return(decline("The mixture has multiple eligible nested pairs."))
      pair <- c(coarse = coarse, fine = fine)
    }
  }
  if (!length(pair)) return(decline("The mixture has no eligible nested one-sided cumulative pair."))
  list(realized = TRUE, branches = pair, reason = NULL)
}

# In the coarse branch the shared tail mass A has law Beta(2,1).
# In the fine branch the leading spacing splits in two, so A is Beta(2,2).
# The independent uniform fractions V and U split the tail and leading
# masses. The Jacobians for the free simplex spacings are A and A(1-A),
# respectively. Dividing by them gives the constant densities 2 and 6.
# All three coordinates integrate to one even outside this pair.
.nested_graph <- function(pair) {
  coarse <- pair[["coarse"]]
  fine <- pair[["fine"]]
  code <- c(sprintf("nestedA ~ dbeta(1 + equals(branch,%d) + equals(branch,%d), 1 + equals(branch,%d))",
                    coarse, fine, fine),
            "nestedV ~ dbeta(1,1)", "nestedU ~ dbeta(1,1)")
  shared <- c("nestedA", "nestedA * nestedV")
  weights <- list(c("1", shared), c("1", "nestedA + (1 - nestedA) * nestedU", shared))
  list(code = code, weights = weights)
}

# A proposal scale is advisory. Compound priors with private auxiliary
# nodes are left to their ordinary samplers.
.bias_proposal_scale <- function(law) {
  direct <- c("normal", "t", "cauchy", "laplace", "gamma", "beta", "uniform", "exponential", "lognormal")
  if (!law$distribution %in% direct) return(NULL)
  width <- diff(BayesTools::bt_quantile(law, c(.25, .75))) / (2 * stats::qnorm(.75))
  if (!is.finite(width) || width <= 0) return(NULL)
  unname(width)
}
