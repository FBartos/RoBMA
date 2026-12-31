# A scalar branch has one replaceable primitive. Gate probabilities are
# derived from the declarations and row membership from the fitted events.
# A variance share can be reversed if the requested block comes first.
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

.scalar_branch_kind <- function(s) {
  special <- c(
    exchange = !is.null(s$exchange),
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

.normalize_scalar_branch <- function(s) {
  if (!is.null(s$exchange) || is.null(s$slope) || is.null(s$shift)) {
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

.scalar_case_set <- function(target, conditional) {
  branches <- Filter(function(s) s$probability > 0 && (!conditional || s$include), target$cases)
  if (!length(branches)) .density_stop("The requested scalar has no eligible prior state.", kind = "method")
  lapply(branches, .normalize_scalar_branch)
}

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

.scalar_forward_value <- function(raw_val, target) {
  report <- if (isTRUE(target$logged)) log(raw_val) else raw_val^target$power
  unname(target$weights[1L]) * report
}

# The prior of a share of tau if the moderators divide the total with tau
.divided_part <- function(s, a = NULL) {
  if (!is.null(a) && inherits(s$law, "budget_law") && identical(s$law$id, a$budget$id)) return(.divided_unit_part(s, a))
  if (!inherits(s$law, "budget_law") || is.null(s$split)) return(s)
  splits <- Filter(Negate(is.null), c(list(s$split, s$secondary), s$additional))
  s$law <- BayesTools::bt_total_budget_fraction(s$law, lapply(splits, function(part) if (isTRUE(part$reverse)) .complement_fraction(part$law) else part$law))
  s$split <- s$secondary <- s$additional <- NULL
  s
}

# The same if the unit variance depends on other parameters, by their prior draws
.divided_unit_part <- function(s, a, n = 40000L) {
  ids <- a$budget$unit_variance$ids
  splits <- Filter(Negate(is.null), c(list(s$split, s$secondary), s$additional))
  if (any(setdiff(ids, names(s$scale_shift$weights)) %in% intersect(names(a$nulls), "rho"))) {
    .density_stop("The prior of a part of the total has no closed form if the allocation has a null.", kind = "method")
  }
  parameters <- unique(c(ids, unlist(lapply(splits, function(split) split$id)), names(s$scale_shift$weights)))
  factor <- BayesTools::bt_with_seed(1L, {
    draws <- BayesTools::bt_prior_draws(a$model, n, parameters)$values
    share <- rep(1, n)
    for (split in splits) {
      value <- BayesTools::bt_quantile(if (isTRUE(split$reverse)) .complement_fraction(split$law) else split$law, stats::runif(n))
      draws <- .replace_share(draws, seq_len(n), split, value)
      share <- share * value
    }
    weights <- s$scale_shift$weights
    if (length(weights)) share <- share * exp(2 * drop(draws[, names(weights), drop = FALSE] %*% weights))
    share / a$budget$unit_variance$value(draws)
  })
  s$law <- BayesTools::bt_total_budget_fraction(a$budget$priors[[a$budget$id]], list(factor))
  s$split <- s$secondary <- s$additional <- s$scale_shift <- NULL
  s
}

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
        if (inherits(sub$law, "bt_mixture") && is.null(sub$exchange) && is.null(sub$rotation) &&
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
    if (inherits(s$law, "bt_mixture") && is.null(s$exchange) && is.null(s$rotation) &&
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
.allocation_multiplier <- function(plan) {
  if (!is.null(plan$variance_multiplier)) return(plan$variance_multiplier)
  if (length(plan$labels) > 1L && plan$type %in% c("us", "diag", "hcs", "har")) length(plan$labels) else 1
}

.allocation_share <- function(axis, selected, eligible = seq_along(axis$alpha)) {
  selected <- axis$order[selected]
  eligible <- axis$order[eligible]
  other <- setdiff(eligible, selected)
  if (!length(selected) || !length(other)) .invalid("A variable share needs two nonempty groups.")
  list(id = axis$ids, reverse = FALSE, selected = selected, other = other,
       law = prior("beta", list(sum(axis$alpha[selected]), sum(axis$alpha[other]))))
}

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

