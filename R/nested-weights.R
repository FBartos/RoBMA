# Freeze one pair in branch order, without changing its prior masses or
# global p-value partition. Other mechanisms retain their own coordinates.
# See `.nested_graph()` for the model and derivation.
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
# MODEL AND ESTIMAND: ask the maintainer before changing them, and record the decision in
# BayesToolsVerse (.agents/decisions/). The computation may change if it still returns the
# same quantities.
#' Shared coordinates for two cumulative weight priors
#'
#' Used by `.bias_code()` when `.nested_weights()` finds a unique eligible pair.
#'
#' @section Model and estimand of nested weight spacings:
#' The coarse branch has three spacings with a uniform Dirichlet law.
#' The fine branch splits the first interval and has its own uniform
#' four-spacing Dirichlet law. Preserve both laws of `wf_cumulative()`
#' and the categorical branch probabilities.
#'
#' @section Derivation:
#' 1. Let `nestedA` \eqn{=A} be the sum of the last two spacings.
#'    Dirichlet aggregation gives \eqn{A\sim\operatorname{Beta}(2,1)} for
#'    coarse and \eqn{\operatorname{Beta}(2,2)} for fine. Conditional on
#'    the sum, each two-cell split is uniform. Use independent uniforms
#'    `nestedV` \eqn{=V} and `nestedU` \eqn{=U}.
#' 2. The two tails are \eqn{A,AV}. The extra fine tail is
#'    \eqn{A+(1-A)U}. Differencing yields the free spacings
#'    \deqn{D_{\rm coarse}=(A(1-V),AV),\qquad D_{\rm fine}=((1-A)U,A(1-V),AV).}
#' 3. The last two coordinates have absolute Jacobian \eqn{A} in
#'    \eqn{(A,V)}. The extra derivative in \eqn{U} multiplies this by
#'    \eqn{1-A}. Dividing the beta densities by these determinants gives
#'    \deqn{\frac{2A}{A}=2!,\qquad\frac{6A(1-A)}{A(1-A)}=3!.}
#'    These are the normalized uniform simplex densities. Unused uniforms
#'    integrate to one, including `nestedA` outside the pair.
#'
#' @section What must not change:
#' Sharing coordinates requires the branch-dependent law of the tail sum. Only the leading split of unit-concentration one-sided priors uses it.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' * `maths/checks/selection-identities.wl`
#' * `tests/testthat/test-nested-weights.R`
#'
#' @param pair Coarse and fine branch indices.
#' @return JAGS declarations and local weight expressions in pair order.
#' @noRd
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
