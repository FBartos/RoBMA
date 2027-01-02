# A scalar branch has one replaceable primitive. Gate probabilities are
# derived from the declarations and row membership from the fitted events.
# A variance share can be reversed if the requested block comes first.
# Model and estimand in .scalar_prior_cases().
.scalar_case <- function(id, law, rows, probability, include = TRUE, slope = 1, shift = 0,
                         split = NULL) {
  if (identical(law$distribution, "point")) {
    shift <- shift + slope * law$lower
    slope <- 0
  }
  if (!is.null(split) && identical(split$law$distribution, "point")) {
    u <- if (split$reverse) 1 - split$law$lower else split$law$lower
    slope <- slope * sqrt(u)
    shift <- shift * sqrt(u)
    split <- NULL
  }
  if (slope == 0 && shift == 0) split <- NULL
  list(id = id, law = law, rows = rows, probability = probability, include = include,
       slope = slope, shift = shift, split = split, fixed = slope == 0 && is.null(split))
}

# Model and estimand in .scalar_prior_cases().
.scalar_branch_kind <- function(s) {
  special <- c(
    projected = !is.null(s$projected),
    rotation = !is.null(s$rotation),
    correlation = !is.null(s$correlation),
    scale_shift = !is.null(s$scale_shift)
  )
  if (sum(special) > 1L) {
    .invalid(paste0(
      "Conflicting scalar branch modifiers: ",
      paste(names(special)[special], collapse = ", "), "."
    ))
  }
  if (any(special)) return(names(special)[special])
  if (!is.null(s$secondary) && is.null(s$split)) {
    .invalid("Scalar branch has a secondary split without a primary split.")
  }
  if (length(s$additional) && is.null(s$secondary)) {
    .invalid("Scalar branch has additional splits without a secondary split.")
  }
  if (isTRUE(s$fixed)) return("fixed")
  if (!is.null(s$secondary)) return("multi_split")
  if (!is.null(s$split)) return("single_split")
  "direct"
}

# Model and estimand in .scalar_prior_cases().
.normalize_scalar_branch <- function(s) {
  if (!is.null(s$projected) || is.null(s$slope) || is.null(s$shift)) {
    s$kind <- .scalar_branch_kind(s)
    return(s)
  }
  if (identical(s$law$distribution, "point") && s$slope != 0) {
    s$shift <- s$shift + s$slope * s$law$lower
    s$slope <- 0
  }
  if (s$slope == 0 && s$shift == 0) {
    s$split <- NULL
    s$secondary <- NULL
    s$additional <- list()
  }
  s$fixed <- s$slope == 0 && is.null(s$split) && is.null(s$secondary) && !length(s$additional)
  s$kind <- .scalar_branch_kind(s)
  s
}

# Model and estimand in .scalar_prior_cases().
.scalar_case_set <- function(target, conditional) {
  branches <- Filter(function(s) s$probability > 0 && (!conditional || s$include), target$cases)
  if (!length(branches)) .density_stop("The requested scalar has no eligible prior state.", kind = "method")
  lapply(branches, .normalize_scalar_branch)
}

# Model and estimand in .scalar_prior_cases().
.scalar_raw_point_value <- function(s) {
  s <- .normalize_scalar_branch(s)
  switch(s$kind,
    fixed = s$shift,
    scale_shift = {
      if (!isTRUE(s$fixed)) return(NULL)
      if (s$shift == 0) return(0)
      mix <- s$scale_shift$prior
      if (nrow(mix) == 1L && mix$sd[1L] == 0) s$shift * exp(mix$mean[1L]) else NULL
    },
    NULL
  )
}

# Model and estimand in .scalar_prior_cases().
.scalar_forward_value <- function(raw_val, target) {
  report <- if (isTRUE(target$logged)) log(raw_val) else raw_val^target$power
  unname(target$weights[1L]) * report
}

# The prior of a share of tau if the moderators divide the total with tau
# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Prior of an allocated part of a divided total
#'
#' @section Model and estimand of a part of the remaining heterogeneity:
#' If `.total_division()` divides the total heterogeneity \eqn{T}, the SD of a random effect with
#' shares \eqn{U_k} of \eqn{\tau^2} is
#' \deqn{S=h(\gamma)\,T\sqrt{\frac{(1-R^2)\prod_kU_k}{c(\psi)}},}
#' where \eqn{h} moves the scale intercept to the original units (one in fitted units
#' and for the names of an SD).
#'
#' @section Derivation:
#' 1. For a constant \eqn{c} the shares are independent of \eqn{(T,R^2)}.
#'    `BayesTools::bt_total_budget_fraction()` multiplies the law of \eqn{\tau} by
#'    their square roots. Take the complement of a reversed share.
#' 2. Otherwise \eqn{c} depends on the same shares and slopes. Draw them from their
#'    priors, set them in the draw, and pass \eqn{\log(h\sqrt{\prod_kU_k})}
#'    to `BayesTools::bt_total_budget_part()`, which divides by \eqn{\sqrt c}.
#'
#' @section What must not change:
#' Use the same draws of the shares and slopes in \eqn{h}, \eqn{U_k} and \eqn{c}.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' `tests/testthat/test-total-heterogeneity.R`
#'
#' @param s Scalar case with a law and splits.
#' @param a Analysis if the unit variance depends on parameters.
#' @return The case with the law of the part and without splits.
#' @noRd
.divided_part <- function(s, a = NULL) {
  if (!is.null(a) && inherits(s$law, "budget_law") && identical(s$law$id, a$budget$id)) return(.divided_unit_part(s, a))
  if (!inherits(s$law, "budget_law") || is.null(s$split)) return(s)
  splits <- Filter(Negate(is.null), c(list(s$split, s$secondary), s$additional))
  s$law <- BayesTools::bt_total_budget_fraction(s$law, lapply(splits, function(part) if (isTRUE(part$reverse)) .complement_fraction(part$law) else part$law))
  s$split <- s$secondary <- s$additional <- NULL
  s
}

# The same if the unit variance depends on other parameters, by their prior draws. `log_relative` is the
# logarithm of a further factor, which depends on the parameters `relative_ids`.
# Model and estimand in .divided_part().
.divided_unit_part <- function(s, a, relative_ids = character(), log_relative = NULL) {
  ids <- a$budget$unit_variance$ids
  splits <- Filter(Negate(is.null), c(list(s$split, s$secondary), s$additional))
  if (any(setdiff(ids, names(s$scale_shift$weights)) %in% intersect(names(a$nulls), "rho"))) {
    .density_stop("The prior of a part of the total has no closed form if the allocation has a null.", kind = "method")
  }
  weights <- s$scale_shift$weights
  part <- function(draws) {
    n <- nrow(draws)
    log_share <- numeric(n)
    for (split in splits) {
      value <- BayesTools::bt_quantile(if (isTRUE(split$reverse)) .complement_fraction(split$law) else split$law, stats::runif(n))
      draws <- .replace_share(draws, seq_len(n), split, value)
      log_share <- log_share + log(value)
    }
    if (length(weights)) log_share <- log_share + 2 * drop(draws[, names(weights), drop = FALSE] %*% weights)
    list(draws = draws, log_factor = log_share / 2 + if (is.null(log_relative)) 0 else log_relative(draws))
  }
  parameters <- unique(c(unlist(lapply(splits, function(split) split$id)), names(weights), relative_ids))
  s$law <- BayesTools::bt_total_budget_part(a$model, part, parameters)
  s$split <- s$secondary <- s$additional <- s$scale_shift <- NULL
  s
}

# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Prior mixture for a scalar hypothesis
#'
#' Expands the branches used by `.scalar_prior()`, `.allocation_prior_cases()`
#' and point-mass comparisons. Posterior projection uses the same case selection.
#'
#' @section Model and estimand of a scalar under the selected event:
#' Let state \eqn{j} have prior probability \eqn{p_j} and parameter law
#' \eqn{P_j}. For a reported scalar \eqn{g_j} and eligible states \eqn{E},
#' the prior for testing any set \eqn{A} is
#' \deqn{P(g\in A\mid E)=\frac{\sum_{j\in E}p_j P_j(g_j\in A)}{\sum_{j\in E}p_j}.}
#' The posterior uses the corresponding sampled rows. Undefined rows do not
#' supply zeros. A genuine spike contributes its full mass.
#'
#' @section Derivation:
#' 1. Retain positive `probability` and require `include` for conditional results.
#'    For an ordinary branch the raw coordinate is
#'    \deqn{X=(aZ+b)\sqrt{\prod_k U_k},}
#'    where `slope` and `shift` are \eqn{a,b}, `law` describes \eqn{Z}, and
#'    the splits use their stated fractions or complements. Fold a point
#'    \eqn{Z=z} into \eqn{b+az} and a fixed fraction into both coefficients.
#'    A zero root stays zero under every split.
#' 2. Expand independent law mixtures by multiplying the state probability by
#'    each component weight. When requested, expand the log-scale shift mixture
#'    the same way. A constant shift \eqn{m} multiplies both coefficients by
#'    \eqn{e^m}. A random shift needs `.scale_probability()`. Correlations
#'    and exchangeable units retain their own joint maps.
#' 3. For an atom map its location directly to \eqn{wX^p} or \eqn{w\log X}
#'    using `weights`, `power` and `logged`. Continuous densities require the
#'    inverse Jacobian in `.scalar_prior()`. Leave normalization to the caller.
#'    `.divided_part()` first replaces the splits of a divided total by one law.
#' 4. For a region and its complement let \eqn{p} and \eqn{q} be its prior
#'    and posterior probabilities under the same event. The Bayes factor
#'    for the region is \eqn{[q/(1-q)]/[p/(1-p)]}. `.hypothesis_source()`
#'    supplies `BayesTools::bt_hypothesis_source()` with the contrast, prior
#'    partition, projected draws, point evaluation, chains and labels.
#'    `BayesTools::bt_hypothesis()` compares the requested regions.
#' 5. For a continuous point null with the induced conditional nuisance
#'    prior, `.point_evidence()` returns the log evidence against the point,
#'    \deqn{\log BF_{10}=\log f_{\rm prior}(x\mid E)-\log f_{\rm post}(x\mid E).}
#'    A common nonsingular Jacobian cancels. In particular at positive
#'    variance \eqn{v}, both SD densities take the factor \eqn{1/(2\sqrt v)}.
#'    At zero, for independent \eqn{S\sim N(\mu,\sigma^2)} and SD \eqn{T},
#'    conditioning on \eqn{S} gives
#'    \deqn{f_{T^2 e^{2S}}(0+)=f_{T^2}(0+) E[e^{-2S}]=f_{T^2}(0+) e^{-2\mu+2\sigma^2}.}
#'    An atom at the null precludes this density comparison.
#'
#' @section What must not change:
#' Preserve the distinction between branch membership (`rows`), eligibility
#' (`include`) and prior mass. A fixed positive root times a random share is random.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' * `tests/testthat/test-hypothesis-allocations.R`
#' * `tests/testthat/test-milestone6-allocations.R`
#'
#' @param target Scalar definition with cases and reporting map.
#' @param conditional Whether to require the inclusion event.
#' @param expand_scale_shift Whether to split the log-shift mixture into its components.
#' @return Eligible branches with unnormalized prior weights.
#' @noRd
.scalar_prior_cases <- function(target, conditional, expand_scale_shift = FALSE) {
  branches <- lapply(.scalar_case_set(target, conditional), .divided_part, target$divided)
  expand_one <- function(s) {
    if (expand_scale_shift && !is.null(s$scale_shift)) {
      mix <- s$scale_shift$prior
      parts <- lapply(seq_len(nrow(mix)), function(k) {
        sub <- s
        sub$probability <- s$probability * mix$probability[k]
        if (mix$sd[k] == 0) {
          mult <- exp(mix$mean[k])
          sub$slope <- sub$slope * mult
          sub$shift <- sub$shift * mult
          sub$scale_shift <- NULL
          return(expand_one(.normalize_scalar_branch(sub)))
        }
        sub$scale_shift$prior <- mix[k, , drop = FALSE]
        sub$scale_shift$prior$probability <- 1
        if (inherits(sub$law, "bt_mixture") && is.null(sub$projected) && is.null(sub$rotation) &&
            is.null(sub$correlation)) {
          return(unlist(lapply(seq_along(sub$law$laws), function(m_i) {
            sub2 <- sub
            sub2$law <- sub$law$laws[[m_i]]
            sub2$probability <- sub$probability * sub$law$probability[m_i]
            list(.normalize_scalar_branch(sub2))
          }), recursive = FALSE))
        }
        list(.normalize_scalar_branch(sub))
      })
      return(unlist(parts, recursive = FALSE))
    }
    if (inherits(s$law, "bt_mixture") && is.null(s$projected) && is.null(s$rotation) &&
        is.null(s$correlation) && is.null(s$scale_shift)) {
      parts <- lapply(seq_along(s$law$laws), function(k) {
        sub <- s
        sub$law <- s$law$laws[[k]]
        sub$probability <- s$probability * s$law$probability[k]
        expand_one(.normalize_scalar_branch(sub))
      })
      return(unlist(parts, recursive = FALSE))
    }
    list(.normalize_scalar_branch(s))
  }
  unlist(lapply(branches, expand_one), recursive = FALSE)
}

# A flat Dirichlet split has a beta coordinate for the share of any
# subset within any enclosing subset. The remaining proportions are
# independent of that coordinate and must be retained on replacement.
# Model and estimand in .block_target().
.allocation_multiplier <- function(plan) {
  if (!is.null(plan$variance_multiplier)) return(plan$variance_multiplier)
  if (length(plan$labels) > 1L && plan$type %in% c("us", "diag", "hcs", "har")) length(plan$labels) else 1
}

# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' A share within a retained set of components
#'
#' Provides the beta prior and the replacement map for allocation tests and density calculations.
#'
#' @section Model and estimand of a grouped variance share:
#' At one split let \eqn{W\sim\operatorname{Dirichlet}(\alpha)} be the
#' fitted variance proportions. For selected indices \eqn{S} within eligible
#' indices \eqn{E}, set \eqn{O=E\setminus S} and \eqn{W_A=\sum_{i\in A}W_i}.
#' The target is \eqn{U=W_S/W_E} on positive retained variance.
#'
#' @section Derivation:
#' 1. Write \eqn{W_i=G_i/\sum_jG_j} with independent unit-rate gamma
#'    variables of shapes \eqn{\alpha_i}. The sums over `selected` and `other`
#'    are independent gammas of shapes \eqn{a,b} given by the respective sums.
#'    Substituting \eqn{G_S=ut,G_O=(1-u)t} gives Jacobian \eqn{t} and density
#'    \deqn{\frac{u^{a-1}(1-u)^{b-1}}{B(a,b)}\frac{t^{a+b-1}e^{-t}}{\Gamma(a+b)}.}
#'    Thus the beta coordinate is independent of the total and the relative
#'    weights within either group.
#' 2. Decode sticks \eqn{v_i} by \eqn{W_i=v_i\prod_{k<i}(1-v_k)} with
#'    the last weight equal to the remainder. For independent half-normal
#'    axes use squared SDs directly by `.independent_share()`.
#' 3. To impose `share` \eqn{u}, multiply the selected weights by
#'    \eqn{W_Eu/W_S} and the others in \eqn{E} by \eqn{W_E(1-u)/W_O}.
#'    Recover SDs by square roots or sticks by
#'    \eqn{v_i=W_i/\sum_{k\ge i}W_k}. A single reversed stick takes \eqn{1-u}.
#'
#' @section What must not change:
#' Preserve outside weights, group ratios and total variance. Keep unused
#' sticks when the remaining mass vanishes.
#'
#' @section Decisions:
#' None recorded
#'
#' @section Checks:
#' * `tests/testthat/test-maths-prior-variance.R`
#' * `tests/testthat/test-explicit-sd.R`
#'
#' @param axis Shapes, fitted order and stick identifiers.
#' @param selected Indices of the numerator.
#' @param eligible Indices of the denominator.
#' @return The beta law and the two groups for replacement.
#' @noRd
.allocation_share <- function(axis, selected, eligible = seq_along(axis$alpha)) {
  selected <- axis$order[selected]
  eligible <- axis$order[eligible]
  other <- setdiff(eligible, selected)
  if (!length(selected) || !length(other)) .invalid("A variable share needs two nonempty groups.")
  list(id = axis$ids, reverse = FALSE, selected = selected, other = other,
       law = prior("beta", list(sum(axis$alpha[selected]), sum(axis$alpha[other]))))
}

# Model and estimand in .allocation_share().
.stick_weights <- function(draws, id) {
  out <- matrix(0, nrow(draws), length(id) + 1L)
  remaining <- 1
  for (j in seq_along(id)) {
    fraction <- draws[, id[j]]
    out[, j] <- remaining * fraction
    remaining <- remaining * (1 - fraction)
  }
  out[, ncol(out)] <- remaining
  out
}

# Model and estimand in .allocation_share().
.replace_share <- function(draws, rows, split, share) {
  if (is.null(split$selected)) {
    draws[rows, split$id] <- if (split$reverse) 1 - share else share
    return(draws)
  }
  weights <- if (isTRUE(split$independent)) draws[rows, split$id, drop = FALSE]^2 else {
    .stick_weights(draws[rows, , drop = FALSE], split$id)
  }
  sums <- function(subset) rowSums(weights[, subset, drop = FALSE])
  left <- sums(split$selected)
  right <- sums(split$other)
  if (any(left <= 0 | right <= 0)) .density_stop("A retained Dirichlet group has no representable mass.")
  total <- left + right
  weights[, split$selected] <- weights[, split$selected, drop = FALSE] * (total * share / left)
  weights[, split$other] <- weights[, split$other, drop = FALSE] * (total * (1 - share) / right)
  if (isTRUE(split$independent)) {
    draws[rows, split$id] <- sqrt(weights)
    return(draws)
  }
  remaining <- weights[, ncol(weights)]
  for (j in rev(seq_along(split$id))) {
    remaining <- remaining + weights[, j]
    use <- remaining > 0
    # When all remaining mass vanishes, subsequent sticks no longer
    # affect the physical covariance and keep their original values.
    draws[rows[use], split$id[j]] <- weights[use, j] / remaining[use]
  }
  draws
}

