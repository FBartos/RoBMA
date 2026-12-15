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

.normalize_scalar_branch <- function(s) {
  if (!is.null(s$exchange) || is.null(s$slope) || is.null(s$shift)) return(s)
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
  s
}

.scalar_case_set <- function(target, conditional) {
  branches <- Filter(function(s) s$probability > 0 && (!conditional || s$include), target$cases)
  if (!length(branches)) .density_stop("The requested scalar has no eligible prior state.", kind = "method")
  lapply(branches, .normalize_scalar_branch)
}

.scalar_raw_point_value <- function(s) {
  if (!is.null(s$exchange) || !is.null(s$rotation) || !is.null(s$correlation)) return(NULL)
  if (!isTRUE(s$fixed)) return(NULL)
  if (is.null(s$scale_shift)) return(s$shift)
  if (s$shift == 0) return(0)
  mix <- s$scale_shift$prior
  if (nrow(mix) == 1L && mix$sd[1L] == 0) return(s$shift * exp(mix$mean[1L]))
  NULL
}

.scalar_forward_value <- function(raw_val, target) {
  report <- if (isTRUE(target$logged)) log(raw_val) else raw_val^target$power
  unname(target$weights[1L]) * report
}

.scalar_prior_cases <- function(target, conditional, expand_scale_shift = FALSE) {
  branches <- .scalar_case_set(target, conditional)
  expand_one <- function(s) {
    if (expand_scale_shift && !is.null(s$scale_shift)) {
      mix <- s$scale_shift$prior
      parts <- lapply(seq_len(nrow(mix)), function(k) {
        sub <- s
        sub$probability <- s$probability * mix$probability[k]
        if (mix$sd[k] == 0) {
          mu_k <- mix$mean[k]
          mult <- exp(mu_k)
          base_slope <- if (is.null(sub$log_slope)) sub$slope else sub$log_slope
          sub$log_slope <- base_slope
          sub$log_shift <- (if (is.null(sub$log_shift)) 0 else sub$log_shift) + mu_k
          sub$slope_exp <- .exp_scale(if (is.null(sub$slope_exp)) sub$slope else sub$slope_exp, mult)
          sub$slope <- sub$slope_exp[length(sub$slope_exp)]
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

# In a Cholesky representation the correlation of axes i and j, i > j,
# is affine in the final partial correlation cpc(i,j) when earlier
# partial correlations are held fixed. The same coefficient expression
# used in the fitted covariance supplies its two conditional endpoints.
.cpc_labels <- function(plan) {
  if (length(plan$units)) return(character())
  if (!identical(plan$type, "us") || !is.null(plan$cor_id) || nrow(plan$pairs) < 2L) return(character())
  labels <- plan$labels
  cells <- plan$pairs
  off <- cells[, 1L] != cells[, 2L]
  setNames(which(off), paste0("rho(", labels[cells[off, 2L]], ",", labels[cells[off, 1L]], ")"))
}

.cpc_target <- function(a, label, standardized, rows = .heterogeneity_event(a)) {
  plan <- a$mv$structure
  index <- .cpc_labels(plan)[[label]]
  pair <- plan$pairs[index, ]
  if (!standardized && !is.null(plan$design)) {
    basis <- .random_basis(plan$design)
    for (j in pair) if (any(basis[j, -j] != 0)) {
      .density_stop("The requested correlation mixes random axes. Use standardized_coefficients = TRUE.", kind = "method")
    }
  }
  id <- paste0("cpc", pair[1L], "x", pair[2L])
  endpoint <- function(value) {
    draws <- a$draws
    draws[, id] <- value
    BayesTools::bt_covariance_at(plan, draws)$cor[, index]
  }
  lower <- endpoint(0)
  upper <- endpoint(1)
  if (any(lower >= upper)) .density_stop("A conditional correlation interval cannot be resolved.")
  s <- .scalar_case(id, a$priors[[id]], rows, 1)
  # Exchangeability gives every pair the same marginal as the first pair.
  s$correlation <- list(lower = lower, upper = upper, marginal = a$priors$cpc2x1)
  list(weights = setNames(1, label), gate = label, term = label, component = "random",
       cases = list(s), power = 1L, offset = 0)
}

# Let u be the variance share of the fitted intercept, r its correlation
# with the fitted slope, and c the centering coefficient. In original
# units the intercept is proportional to b0 + c*b1, so that
# rho = (r + c*sqrt((1-u)/u)) / sqrt(1-r^2 + (r+c*sqrt((1-u)/u))^2).
# At fixed r this is monotone in u. Working on u keeps the normalization
# regular even when the transformed conditional support is very narrow.
.rotation_labels <- function(a) {
  plan <- a$mv$structure
  if (length(plan$units) || !identical(plan$type, "us") || length(plan$labels) != 2L || is.null(plan$design)) return(character())
  basis <- .random_basis(plan$design)
  if (basis[1L, 2L] == 0 || basis[2L, 1L] != 0 || any(diag(basis) <= 0)) return(character())
  unique(c("rho", "correlation", plan$cor_label, names(.cpc_labels(plan))))
}

.rotated_correlation <- function(a, label, standardized) {
  if (standardized || !label %in% .rotation_labels(a)) return(NULL)
  plan <- a$mv$structure
  basis <- .random_basis(plan$design)
  partial <- is.null(plan$cor_id)
  id <- if (partial) "cpc2x1" else plan$cor_id
  source <- list(id = id, law = a$priors[[id]], slope = if (partial) 2 else 1,
                 shift = if (partial) -1 else 0, c = basis[1L, 2L] / basis[1L, 1L])
  eligible <- if (!is.null(a$draws)) .heterogeneity_event(a)
  if (length(plan$axis_ids)) {
    split <- .independent_share(a, plan, 1L)
    if (is.null(split) || !isTRUE(split$independent)) {
      .density_stop("A rotated correlation with these SD priors needs the fitted basis. Use standardized_coefficients = TRUE.", kind = "method")
    }
    state <- .scalar_case(split$id, split$law, eligible, 1)
    state$allocation <- split
  } else state <- .scalar_case("share1", a$priors$share1, eligible, 1)
  state$rotation <- source
  list(weights = setNames(1, label), gate = label, term = label, component = "random",
       cases = list(state), power = 1L, offset = 0)
}

.rotation_inverse <- function(z, r, c) {
  ok <- abs(z) < 1 & if (c > 0) z > r else z < r
  u <- rep(1, length(ok))
  jac <- rep(-Inf, length(ok))
  if (any(ok)) {
    y <- rep_len(z, length(ok))[ok]
    rho <- rep_len(r, length(ok))[ok]
    ratio <- (y * sqrt((1 - rho^2) / (1 - y^2)) - rho) / c
    if (any(!is.finite(ratio) | ratio <= 0)) .density_stop("The correlation inverse is numerically unresolved.")
    u[ok] <- 1 / (1 + ratio^2)
    jac[ok] <- log(2 * ratio / abs(c)) + 2 * log(u[ok]) +
      .5 * log1p(-rho^2) - 1.5 * log1p(-y^2)
  }
  list(value = u, log_jacobian = jac)
}

.condition_on_share <- function(source) abs(source$c) < .05 && source$law$distribution != "point"

# With very weak centering a share-based quadrature has a narrow peak in
# the correlation integral. Condition on the share instead. For fixed
# t = c * sqrt((1-u)/u), the equation for r has one increasing branch
# and a second, decreasing branch only when abs(t) > 1.
.correlation_root <- function(y, t, positive = TRUE) {
  y <- rep_len(y, length(t))
  increasing <- rep_len(positive, length(t))
  gap <- 1 - y^2
  discriminant <- 1 - t^2 * gap
  support <- gap > 0 & discriminant > 0 & (abs(t) < 1 | sign(y) == sign(t))
  available <- support & (increasing | abs(t) > 1)
  r <- rep(0, length(t))
  jac <- rep(-Inf, length(t))
  if (any(available)) {
    j <- which(available)
    sign_root <- ifelse(increasing[j], 1, -1)
    root <- sqrt(discriminant[j])
    r[j] <- y[j] * sign_root * root - t[j] * gap[j]
    jac[j] <- 2 * log(abs(sign_root * root + t[j] * y[j])) - log(root)
  }
  list(value = r, log_jacobian = jac)
}

.rotation_over_shares <- function(state, at) {
  source <- state$rotation
  v <- source$c^2
  # The first threshold marks the double root. Above the second only
  # the increasing branch remains. Split the integral at both.
  cuts <- v * c(1 - at^2, 1)
  limits <- BayesTools::bt_cdf(state$law, cuts / (1 + cuts))
  same <- sign(source$c) == sign(at)
  density <- 0
  below <- if (source$c > 0) 0 else limits[2L]
  segment <- function(low, high, increasing, statistic) {
    if (high == low) return(0)
    width <- high - low
    f <- function(x) {
      p <- low + width * x^2
      u <- BayesTools::bt_quantile(state$law, p)
      t <- source$c * sqrt((1 - u) / u)
      root <- .correlation_root(at, t, increasing)
      law <- BayesTools::bt_law_probability(source$law, root$value, source$slope, source$shift)
      value <- if (statistic == "density") law$density * exp(root$log_jacobian) else law$below
      value * 2 * x * width
    }
    tryCatch(stats::integrate(f, 0, 1, rel.tol = 1e-7, abs.tol = 1e-11)$value,
             error = function(e) .density_stop("The conditional correlation integral is unresolved.", kind = "method"))
  }
  density <- segment(limits[2L], 1, TRUE, "density")
  below <- below + segment(limits[2L], 1, TRUE, "below")
  if (same) {
    for (up in c(TRUE, FALSE)) {
      density <- density + segment(limits[1L], limits[2L], up, "density")
      delta <- segment(limits[1L], limits[2L], up, "below")
      below <- below + if (up) delta else -delta
    }
  }
  list(density = density, below = below, above = 1 - below, atom = 0)
}

.rotation_probability <- function(state, at) {
  rot <- state$rotation
  if (at <= -1 || at >= 1) {
    return(list(density = 0, below = as.numeric(at >= 1), above = as.numeric(at <= -1), atom = 0))
  }
  if (.condition_on_share(rot)) return(.rotation_over_shares(state, at))
  law <- rot$law
  threshold <- (at - rot$shift) / rot$slope
  fraction <- BayesTools::bt_cdf(law, threshold)
  lo <- if (rot$c < 0) fraction else 0
  hi <- if (rot$c < 0) 1 else fraction
  integrate <- function(key) {
    if (lo == hi) return(0)
    f <- function(p) {
      r <- rot$shift + rot$slope * BayesTools::bt_quantile(law, p)
      inv <- .rotation_inverse(at, r, rot$c)
      if (key == "density") {
        return(exp(BayesTools::bt_log_density(state$law, inv$value) + inv$log_jacobian))
      }
      probability <- BayesTools::bt_law_probability(state$law, inv$value)
      if (rot$c < 0) probability$below else probability$above
    }
    tryCatch(stats::integrate(f, lo, hi, rel.tol = 1e-7, abs.tol = 1e-10)$value,
             error = function(e) .density_stop("The correlation prior integral is unresolved.", kind = "method"))
  }
  below <- lo + integrate("below")
  list(density = integrate("density"), below = below, above = 1 - below, atom = 0)
}

# A qualified random term has two owners: the block's variance split
# and the coefficient split inside that block. Resolve both from the
# bound model. Unrecognized coordinates must not fall through to a root.
.block_label <- function(a, label) {
  plain <- sub("^\\(mu\\) ", "", label)
  blocks <- names(a$mv$blocks)
  if (!length(blocks)) return(NULL)
  for (j in order(nchar(blocks), decreasing = TRUE)) {
    prefix <- paste0(blocks[j], ":")
    if (!startsWith(plain, prefix)) next
    field <- trimws(substring(plain, nchar(prefix) + 1L))
    if (field %in% c("tau", "tau2", "tau_common", "tau2_common", "rho") ||
        grepl("^(tau2?|tau2?_mult|tau2_prop|rho)\\(", field)) {
      return(list(key = blocks[j], index = j, field = field))
    }
  }
  NULL
}

# Explicit coefficient SDs are primitives. In particular a declaration on
# all axes does not introduce latent Dirichlet proportions. For independent
# equal-scale half-Normal SDs only, squared proportions and the total are
# independent, so that a derived share has an exact beta chart.
.independent_share <- function(a, plan, index) {
  ids <- plan$axis_ids
  laws <- a$priors[ids]
  n <- length(ids)
  if (all(vapply(laws, function(law) law$distribution == "point", logical(1)))) {
    square <- vapply(laws, function(law) law$lower^2, 0)
    if (!sum(square)) return(NULL)
    return(list(id = ids[index], law = prior("point", list(unname(square[index] / sum(square)))), reverse = FALSE))
  }
  half <- vapply(laws, function(law) {
    law$distribution == "normal" && law$parameters$mean == 0 && law$lower == 0 && law$upper == Inf
  }, logical(1))
  if (!all(half) || length(unique(vapply(laws, function(law) law$parameters$sd, 0))) != 1L) return(NULL)
  list(id = ids, law = prior("beta", list(.5, (n - 1) / 2)), reverse = FALSE,
       selected = index, other = setdiff(seq_len(n), index), independent = TRUE)
}

.axis_fields <- function(a, plan) {
  if (!length(plan$axis_ids)) return(character())
  fields <- c("tau", "tau2")
  if (!is.null(.independent_share(a, plan, 1L))) fields <- c(fields, "tau2_prop", "tau_mult", "tau2_mult")
  unlist(lapply(fields, function(key) paste0(key, "(", .sd_labels(plan), ")")), use.names = FALSE)
}

.axis_target <- function(a, plan, field, name, standardized) {
  if (!field %in% .axis_fields(a, plan)) {
    .density_stop("Select an independent axis SD or a supported derived share.", kind = "method")
  }
  key <- sub("\\(.*$", "", field)
  index <- match(sub("^[^(]+\\((.*)\\)$", "\\1", field), .sd_labels(plan))
  id <- plan$axis_ids[index]
  rows <- rep(TRUE, nrow(a$draws))
  if (key %in% c("tau", "tau2")) {
    scale <- 1
    if (!standardized && !is.null(plan$design)) {
      basis <- .random_basis(plan$design)
      axis <- .sd_columns(plan)[index]
      if (any(basis[axis, -axis] != 0)) {
        .density_stop("The coefficient SD mixes random axes. Use standardized_coefficients = TRUE.", kind = "method")
      }
      scale <- abs(basis[axis, axis])
    }
    branch <- .scalar_case(id, a$priors[[id]], rows, 1, slope = scale)
  } else {
    split <- .independent_share(a, plan, index)
    if (key == "tau2_prop") {
      branch <- .scalar_case(split$id, split$law, rows, 1)
      if (!branch$fixed) branch$allocation <- split
    } else {
      branch <- .scalar_case(id, prior("point", list(sqrt(length(plan$axis_ids)))), rows, 1, split = split)
    }
  }
  list(weights = setNames(1, name), gate = name, term = name, component = "random",
       cases = list(branch), power = if (key %in% c("tau2", "tau2_mult")) 2L else 1L, offset = 0)
}

.block_catalog <- function(a) {
  if (!length(a$mv$components)) return(character())
  fields <- lapply(seq_along(a$mv$components), function(j) {
    plan <- a$mv$components[[j]]
    if (is.null(plan)) return(character())
    prefix <- paste0(names(a$mv$blocks)[j], ": ")
    if (length(plan$axis_ids)) return(paste0(prefix, c(.axis_fields(a, plan), .correlation_aliases(plan))))
    labels <- c(paste0("tau(", .sd_labels(plan), ")"), paste0("tau2(", .sd_labels(plan), ")"))
    if (.mean_variance_anchor(a, j)) {
      labels <- c(labels, paste0("tau2_prop(", .sd_labels(plan), ")"),
                  paste0("tau_mult(", .sd_labels(plan), ")"), paste0("tau2_mult(", .sd_labels(plan), ")"))
    }
    aggregate <- if (.mean_variance_anchor(a, j)) c("tau_common", "tau2_common") else c("tau", "tau2")
    paste0(prefix, c(labels, aggregate, .correlation_aliases(plan)))
  })
  unlist(fields, use.names = FALSE)
}

.block_target <- function(a, block, standardized, component) {
  if (!component %in% c("auto", "random")) .invalid("Use the random component for a block coefficient.")
  plan <- a$mv$components[[block$index]]
  if (is.null(plan)) {
    if (!is.null(a$mv$structure)) {
      return(.scalar_target(a, block$field, standardized, component))
    }
    if (!block$field %in% c("tau", "tau2", "tau(intercept)", "tau2(intercept)")) {
      .invalid("The named random intercept block has no such coefficient.")
    }
    variance <- startsWith(block$field, "tau2")
    if (!is.null(a$component_scale)) {
      root <- a$component_scale$roots[[a$component_scale$block_root[block$index]]]
      if (length(root$ids) || length(root$blocks) != 1L) {
        .unsupported("A varying or shared block SD")
      }
      target <- .scale_target(a, root$id, standardized, list(logged = FALSE, root = root))
      target$term <- paste0(block$key, ": ", block$field)
      target$weights <- setNames(1, target$term)
      target$power <- if (variance) 2L else 1L
      target$component <- "random"
      return(target)
    }
    name <- paste0(if (variance) "tau2(" else "tau(", block$key, ")")
    return(.scalar_target(a, name, standardized, component))
  }
  name <- paste0(block$key, ": ", block$field)
  if (startsWith(block$field, "rho")) return(.block_correlation(a, block, standardized))
  if (length(plan$axis_ids)) return(.axis_target(a, plan, block$field, name, standardized))
  aggregate <- block$field %in% c("tau", "tau2", "tau_common", "tau2_common")
  key <- sub("\\(.*$", "", block$field)
  coefficient <- sub("^[^(]+\\((.*)\\)$", "\\1", block$field)
  pos <- match(coefficient, .sd_labels(plan))
  if ((!aggregate && is.na(pos)) || !name %in% .block_catalog(a)) {
    .invalid("The requested coefficient is absent from the named random block.")
  }
  axis <- .allocation_axis(a)
  if (!is.null(a$component_scale)) {
    root <- a$component_scale$roots[[a$component_scale$block_root[block$index]]]
    if (length(root$ids) || length(root$blocks) != 1L) {
      .unsupported("A coefficient SD with a varying or shared component scale")
    }
    source <- .scale_target(a, root$id, standardized, list(logged = FALSE, root = root))
    cases <- source$cases
  } else {
    if (is.null(axis) || !is.null(a$scale)) .unsupported("A nested or varying block scale")
    cases <- .allocation_cases(a, axis, paste0("tau(", block$key, ")"))$cases
  }
  if (aggregate) {
    return(list(weights = setNames(1, name), gate = name, term = name, component = "random",
                cases = cases, power = if (startsWith(block$field, "tau2")) 2L else 1L, offset = 0))
  }
  sd <- key %in% c("tau", "tau2")
  multiplier <- 1
  if (sd && !standardized && !is.null(plan$design)) {
    basis <- .random_basis(plan$design)
    column <- .sd_columns(plan)[pos]
    if (any(basis[column, -column] != 0)) {
      .density_stop("The coefficient SD mixes random axes. Use standardized_coefficients = TRUE.", kind = "method")
    }
    multiplier <- abs(basis[column, column])
  }
  local <- NULL
  if (.mean_variance_anchor(a, block$index)) {
    p <- length(.sd_labels(plan))
    slots <- paste0("share", seq_len(p - 1L))
    ids <- unname(a$mv$component_plan$ids[[block$index]][slots])
    if (anyNA(ids) || !all(ids %in% names(a$priors))) .invalid("Missing block allocation coordinates.")
    alpha <- vapply(a$priors[ids], function(law) law$parameters$alpha, 0)
    alpha <- c(alpha, a$priors[[ids[length(ids)]]]$parameters$beta)
    local <- .allocation_share(list(ids = ids, alpha = alpha, order = seq_along(alpha)), pos)
    multiplier <- multiplier * sqrt(.allocation_multiplier(plan))
  }
  if (sd) {
    cases <- lapply(cases, function(s) {
      if (s$fixed && s$shift == 0) return(s)
      s$shift <- s$shift * multiplier
      s$slope <- s$slope * multiplier
      .append_share(s, local)
    })
  } else {
    rows <- Reduce("|", lapply(cases, function(s) s$rows & !(s$fixed && s$shift == 0)))
    if (key == "tau2_prop") {
      branch <- .scalar_case(local$id, local$law, rows, 1)
      branch$allocation <- local
    } else {
      # The local multiplier remains a defined primitive when its block
      # closes. Only the variance proportion above needs a positive SD.
      all_rows <- if (is.null(a$draws)) logical() else rep(TRUE, nrow(a$draws))
      branch <- .scalar_case("tau", prior("point", list(multiplier)), all_rows, 1, split = local)
    }
    cases <- list(branch)
  }
  list(weights = setNames(1, name), gate = name, term = name, component = "random",
       cases = cases, power = if (key %in% c("tau2", "tau2_mult")) 2L else 1L, offset = 0)
}

# Conditional on the within-block fraction v, the coefficient SD is
# sqrt(v) times the allocated block SD. Integrate the prior exactly in
# that chart and retain the sampled fraction on the posterior side.
.secondary_probability <- function(state, at) {
  sec <- state$secondary
  law <- sec$law
  state$secondary <- NULL
  if (at < 0) return(list(density = 0, below = 0, above = 1, atom = 0))
  maximum <- state$shift
  if (at >= maximum) return(list(density = 0, below = 1, above = 0, atom = 0))
  low <- (at / maximum)^2
  if (at == 0) {
    state$secondary <- sec
    return(list(density = .multi_split_zero_density(state, 1L), below = 0, above = 1, atom = 0))
  }
  moment <- function(field) {
    integrand <- function(v) {
      z <- .split_law(state$split, low / v)
      value <- if (field == "density") z$density * (2 * at / maximum^2) / v else z[[field]]
      value * exp(BayesTools::bt_log_density(law, v))
    }
    tryCatch(stats::integrate(integrand, low, 1, rel.tol = 1e-6, abs.tol = 1e-10)$value,
             error = function(e) .density_stop("The nested coefficient prior integral did not converge.", kind = "method"))
  }
  list(density = moment("density"), below = BayesTools::bt_cdf(law, low) + moment("below"),
       above = moment("above"), atom = 0)
}

.scalar_catalog <- function(a) {
  plan <- a$mv$structure
  p <- length(.sd_labels(plan))
  blocks <- names(a$mv$blocks)
  tree <- .allocation_axis(a)
  allocated <- is.null(a$mv$component_plan) || !is.null(tree)
  labels <- character()
  if (!is.null(a$component_scale)) {
    for (root in a$component_scale$roots) {
      if (length(root$axis_ids)) next
      labels <- c(labels, root$id, paste0("log_", root$id, "_intercept"))
    }
    return(unique(c(labels, .axis_fields(a, plan), c(names(.cpc_labels(plan)), .exchangeable_labels(plan)), .rotation_labels(a),
                    .block_catalog(a), intersect(c("PET","PEESE"), a$bias$kind))))
  }
  if (is.null(a$scale)) {
    labels <- "tau2"
    if (length(blocks) == 1L && is.null(plan) && is.null(a$mv$component_plan)) {
      labels <- c(labels, paste0(c("tau(", "tau2("), blocks, ")"))
    }
    if (length(blocks) > 1L && allocated) {
      labels <- c(labels, "tau_total", "tau2_total")
    }
    if (!is.null(plan) && .mean_variance_anchor(a)) labels <- c(labels, "tau_common", "tau2_common")
    if (p > 0L) {
      labels <- c(labels, paste0("tau(", .sd_labels(plan), ")"), paste0("tau2(", .sd_labels(plan), ")"))
    }
  }
  if (length(blocks) > 1L && allocated) {
    labels <- c(labels, paste0("tau2_prop(", blocks, ")"))
    if (is.null(a$scale)) labels <- c(labels, paste0("tau(", blocks, ")"), paste0("tau2(", blocks, ")"))
  }
  if (!is.null(a$cluster) && is.null(a$mv) && is.null(a$scale)) {
    labels <- c(labels, "tau(within)", "tau(between)", "tau2(within)", "tau2(between)")
  }
  if (p >= 2L && .mean_variance_anchor(a)) {
    labels <- c(labels, paste0("tau2_prop(", .sd_labels(plan), ")"),
                paste0("tau_mult(", .sd_labels(plan), ")"), paste0("tau2_mult(", .sd_labels(plan), ")"))
  }
  if (!is.null(a$scale)) labels <- c(labels, "log_tau_intercept", "exp(intercept)", "tau")
  if (length(a$mv$switches) && allocated) labels <- c(labels, "tau")
  tree_labels <- if (is.null(tree)) character() else names(tree$selectors)
  if (!is.null(a$scale)) tree_labels <- tree_labels[startsWith(tree_labels, "tau2_prop(")]
  unique(c(labels, tree_labels, names(.component_fields(a)), .block_catalog(a), .rotation_labels(a), .correlation_aliases(plan),
           intersect(c("PET", "PEESE"), a$bias$kind)))
}

# At the original origin, SD = tau * exp(w' b). Preserve the observed
# slope vector for the posterior chart, and integrate its declared
# Normal mixture independently for the prior. The log version excludes
# structural zero-SD states, where it is undefined.
.scale_target <- function(a, label, standardized, reference = NULL) {
  logged <- if (is.null(reference)) label == "log_tau_intercept" else reference$logged
  id <- if (is.null(reference)) "tau" else reference$root$id
  d <- if (is.null(reference)) a$scale else reference$root$design
  map <- if (standardized) matrix(numeric(), 1L, 0L) else bt_basis(d)[1L, -1L, drop = FALSE]
  map <- map[, colSums(abs(map)) > 0, drop = FALSE]
  shift <- NULL
  if (!standardized && ncol(map)) {
    law <- BayesTools::bt_linear_law(a$model, .contrast_row(map, 1L), conditional = FALSE)
    z <- bt_project(a$fit, map)
    shift <- list(prior = law, multiplier = exp(as.numeric(z$values)), fixed = as.logical(z$atom),
                  weights = .contrast_row(map, 1L))
    if (any(!is.finite(shift$multiplier) | shift$multiplier <= 0)) {
      .density_stop("The slope shift at the original origin cannot be represented.", kind = "method")
    }
  }
  branches <- list()
  for (on in c(TRUE, FALSE)) {
    law <- if (on) a$priors[[id]] else a$nulls[[id]]
    if (is.null(law)) next
    mass <- a$fit$model$inclusion[[id]]
    cases <- BayesTools::bt_components(list(law))
    choice <- a$fit$choices[[id]][[if (on) "on" else "off"]]
    for (j in seq_along(cases)) {
      selected <- a$events[, id] == on
      if (length(choice)) selected <- selected & choice==j
      prob <- cases[[j]]$probability * if (on) mass else 1 - mass
      state <- .scalar_case(id, cases[[j]]$laws[[1L]], selected, prob, on)
      if (state$fixed && state$shift == 0) {
        if (logged) next
      } else state$scale_shift <- shift
      branches[[length(branches) + 1L]] <- state
    }
  }
  list(weights = setNames(1, label), gate = id, term = label, component = "scale",
       cases = branches, power = 1L, logged = logged, offset = 0)
}

# Exact / s-coordinate quantile-anchored integration for Y = T * exp(S),
# where T ~ law (supported on [t_lo, t_hi] subseteq [0, Inf]) and S ~ Normal(mu, sd).
.scale_shift_law_prob <- function(law, mu, sd, at, fixed = FALSE, shift = 0, need = "all") {
  if (sd == 0) return(unlist(BayesTools::bt_law_probability(law, at, exp(mu)), use.names = TRUE))
  if (at < 0) return(c(density = 0, below = 0, above = 1, atom = 0))
  if (fixed) {
    if (shift <= 0) {
      return(c(density = 0, below = as.numeric(shift < at), above = as.numeric(shift > at),
               atom = as.numeric(shift == at)))
    }
    center <- mu + log(shift)
    return(c(density = stats::dlnorm(at, center, sd),
             below = stats::plnorm(at, center, sd, lower.tail = TRUE),
             above = stats::plnorm(at, center, sd, lower.tail = FALSE), atom = 0))
  }
  if (at == 0) {
    d0 <- if (identical(need, "probability")) 0 else if (law$lower > 0) 0 else {
      ld0 <- BayesTools::bt_log_density(law, 0)
      if (is.infinite(ld0) && ld0 > 0) Inf else if (is.finite(ld0)) exp(ld0 - mu + sd^2 / 2) else 0
    }
    return(c(density = d0, below = 0, above = 1, atom = 0))
  }
  if (identical(law$distribution, "lognormal") && law$lower == 0 && law$upper == Inf) {
    m_tot <- law$parameters$meanlog + mu
    s_tot <- sqrt(law$parameters$sdlog^2 + sd^2)
    return(c(density = stats::dlnorm(at, m_tot, s_tot),
             below = stats::plnorm(at, m_tot, s_tot, lower.tail = TRUE),
             above = stats::plnorm(at, m_tot, s_tot, lower.tail = FALSE), atom = 0))
  }

  t_lo <- max(0, law$lower)
  t_hi <- law$upper
  s_lo <- if (is.finite(t_hi)) log(at) - log(t_hi) else -Inf
  s_hi <- if (t_lo > 0) log(at) - log(t_lo) else Inf
  base_bel <- if (is.finite(s_lo)) stats::pnorm(s_lo, mu, sd, lower.tail = TRUE) else 0
  base_abv <- if (is.finite(s_hi)) stats::pnorm(s_hi, mu, sd, lower.tail = FALSE) else 0
  active_mass <- if (!is.finite(s_lo) && !is.finite(s_hi)) {
    1
  } else if (!is.finite(s_lo)) {
    stats::pnorm(s_hi, mu, sd, lower.tail = TRUE)
  } else if (!is.finite(s_hi)) {
    stats::pnorm(s_lo, mu, sd, lower.tail = FALSE)
  } else {
    pl_abv <- stats::pnorm(s_lo, mu, sd, lower.tail = FALSE)
    ph_bel <- stats::pnorm(s_hi, mu, sd, lower.tail = TRUE)
    if (pl_abv < ph_bel) max(0, pl_abv - base_abv) else max(0, ph_bel - base_bel)
  }

  q_grid <- c(1e-12, 1e-9, 1e-6, 1e-4, 1e-2, 0.05, 0.25, 0.5, 0.75, 0.95, 0.99,
              1 - 1e-4, 1 - 1e-6, 1 - 1e-9, 1 - 1e-12)
  t_q <- BayesTools::bt_quantile(law, q_grid)
  t_q <- t_q[is.finite(t_q) & t_q > 0]
  s_t <- log(at) - log(t_q)
  s_n <- mu + sd * c(-10, -8, -6, -4, -2.5, -1, 0, 1, 2.5, 4, 6, 8, 10)
  s_tail <- numeric(0)
  h_lo <- Inf
  h_hi <- Inf
  if (is.finite(s_lo) && mu < s_lo) {
    h_lo <- min(sd, sd^2 / (s_lo - mu))
    s_tail <- c(s_tail, s_lo + h_lo * c(0.25, 1, 2.5, 6, 15, 35))
  }
  if (is.finite(s_hi) && mu > s_hi) {
    h_hi <- min(sd, sd^2 / (mu - s_hi))
    s_tail <- c(s_tail, s_hi - h_hi * c(0.25, 1, 2.5, 6, 15, 35))
  }
  t_med <- BayesTools::bt_quantile(law, 0.5)
  s_mid <- if (is.finite(t_med) && t_med > 0) 0.5 * (mu + log(at) - log(t_med)) else mu
  s_raw <- c(s_t, s_n, s_tail, s_mid)
  s_in <- s_raw[is.finite(s_raw) & s_raw > s_lo & s_raw < s_hi]

  tail_sc <- max(sd, 1)
  cap_lo <- if (is.finite(s_lo)) s_lo else if (length(s_in)) min(s_in) else min(mu - 4 * sd, if (is.finite(s_hi)) s_hi - tail_sc else mu - 4 * sd)
  cap_hi <- if (is.finite(s_hi)) s_hi else if (length(s_in)) max(s_in) else max(mu + 4 * sd, if (is.finite(s_lo)) s_lo + tail_sc else mu + 4 * sd)
  if (cap_hi <= cap_lo) {
    if (!is.finite(s_lo)) cap_lo <- cap_hi - tail_sc
    if (!is.finite(s_hi)) cap_hi <- cap_lo + tail_sc
  }

  asymp_lo <- .root_endpoint_asymptotic(law, 1, 0, "lower")
  asymp_hi <- .root_endpoint_asymptotic(law, 1, 0, "upper")
  # s = s_lo corresponds to y = t_hi; s = s_hi corresponds to y = t_lo.
  q_l <- if (is.finite(s_lo) && is.finite(asymp_hi$order) && asymp_hi$order < 1) {
    min(64, max(2, ceiling(2 / asymp_hi$order)))
  } else 1
  q_r <- if (is.finite(s_hi) && is.finite(asymp_lo$order) && asymp_lo$order < 1) {
    min(64, max(2, ceiling(2 / asymp_lo$order)))
  } else 1

  span_fin <- cap_hi - cap_lo
  tol_b <- 1e-12 * max(1, span_fin)
  guard_l <- min(0.15 * min(1, span_fin), 0.1 * sd, 0.1 * h_lo)
  guard_r <- min(0.15 * min(1, span_fin), 0.1 * sd, 0.1 * h_hi)
  lo_g <- if (q_l > 1) cap_lo + guard_l else cap_lo + tol_b
  hi_g <- if (q_r > 1) cap_hi - guard_r else cap_hi - tol_b
  s_mid_br <- sort(unique(s_in[s_in > lo_g & s_in < hi_g]))
  raw_br <- c(cap_lo, s_mid_br, cap_hi)
  if (length(raw_br) > 2L) {
    keep_br <- rep(TRUE, length(raw_br))
    last_k <- raw_br[1L]
    min_sd <- min(sd, h_lo, h_hi)
    for (idx in 2L:(length(raw_br) - 1L)) {
      step_tol <- max(1e-14 * max(1, abs(raw_br[idx])),
                      min(1e-12 * max(1, abs(raw_br[idx])), 0.05 * min_sd))
      if (raw_br[idx] - last_k <= step_tol) {
        keep_br[idx] <- FALSE
      } else {
        last_k <- raw_br[idx]
      }
    }
    raw_br <- raw_br[keep_br]
  }
  if (length(raw_br) == 2L && is.finite(s_lo) && is.finite(s_hi)) {
    raw_br <- c(cap_lo, 0.5 * (cap_lo + cap_hi), cap_hi)
  }

  neg_log_mass_lo <- NA_real_
  neg_log_mass_hi <- NA_real_
  if (identical(law$distribution, "beta")) {
    lb_ab <- lbeta(law$parameters$alpha, law$parameters$beta)
    if (t_lo == 0 && is.finite(asymp_lo$log_c)) neg_log_mass_lo <- asymp_lo$log_c + lb_ab
    if (t_hi == 1 && is.finite(asymp_hi$log_c)) neg_log_mass_hi <- asymp_hi$log_c + lb_ab
  } else if (identical(law$distribution, "gamma") && t_lo == 0 && is.finite(asymp_lo$log_c)) {
    neg_log_mass_lo <- asymp_lo$log_c - law$parameters$shape * log(law$parameters$rate) +
      lgamma(law$parameters$shape)
  }
  span_t <- t_hi - t_lo

  eval_pts <- function(s_pts, d_s_lo, d_s_hi) {
    n_s <- length(s_pts)
    dens <- bel <- abv <- norm_d <- numeric(n_s)
    ok <- is.finite(s_pts) & d_s_lo > 0 & d_s_hi > 0
    if (!any(ok)) return(list(density = dens, below = bel, above = abv, norm = norm_d))
    idx <- which(ok)
    sv <- s_pts[idx]
    dlo_s <- d_s_lo[idx]
    dhi_s <- d_s_hi[idx]
    ln <- stats::dnorm(sv, mu, sd, log = TRUE)
    norm_d[idx] <- exp(ln)
    y_val <- at * exp(-sv)
    delta_hi <- if (is.finite(t_hi)) t_hi * (-expm1(-dlo_s)) else rep(Inf, length(sv))
    delta_lo <- if (t_lo > 0) t_lo * expm1(dhi_s) else y_val
    in_y <- is.finite(y_val) &
      (if (t_lo > 0) is.finite(delta_lo) & delta_lo > 0 else y_val > 0) &
      (!is.finite(t_hi) | (is.finite(delta_hi) & delta_hi > 0))
    if (!any(in_y)) return(list(density = dens, below = bel, above = abv, norm = norm_d))
    idx <- idx[in_y]; sv <- sv[in_y]; ln <- ln[in_y]
    y_val <- y_val[in_y]; delta_hi <- delta_hi[in_y]; delta_lo <- delta_lo[in_y]
    y_c <- pmin(t_hi, pmax(t_lo, y_val))
    if (!identical(need, "probability")) {
      lt <- .eval_root_log_density_t(
        law, 1, 0, y_c,
        asymp_hi = asymp_hi, delta_hi = delta_hi,
        asymp_lo = asymp_lo, delta_lo = delta_lo
      )
      ld <- ln - sv + lt
      ok_d <- is.finite(ld)
      if (any(ok_d)) dens[idx[ok_d]] <- exp(ld[ok_d])
    }
    if (!identical(need, "density")) {
      pt <- BayesTools::bt_law_probability(law, y_c)
      pt_b <- pt$below
      pt_a <- pt$above
      if (identical(law$distribution, "beta")) {
        a_b <- law$parameters$alpha; b_b <- law$parameters$beta
        if (is.finite(neg_log_mass_lo)) {
          use <- is.finite(delta_lo) & delta_lo > 0 & (delta_lo < 1e-6 * span_t | y_val <= 0)
          if (any(use)) {
            lp <- stats::pbeta(delta_lo[use], a_b, b_b, lower.tail = TRUE, log.p = TRUE) + neg_log_mass_lo
            pt_b[use] <- pmin(1, exp(lp))
            pt_a[use] <- pmax(0, -expm1(pmin(0, lp)))
          }
        }
        if (is.finite(neg_log_mass_hi)) {
          use <- is.finite(delta_hi) & delta_hi > 0 & (delta_hi < 1e-6 * span_t | y_val >= 1)
          if (any(use)) {
            lp <- stats::pbeta(delta_hi[use], b_b, a_b, lower.tail = TRUE, log.p = TRUE) + neg_log_mass_hi
            pt_a[use] <- pmin(1, exp(lp))
            pt_b[use] <- pmax(0, -expm1(pmin(0, lp)))
          }
        }
      } else if (identical(law$distribution, "gamma") && is.finite(neg_log_mass_lo)) {
        use <- is.finite(delta_lo) & delta_lo > 0 & (delta_lo < 1e-6 * min(1, t_hi) | y_val <= 0)
        if (any(use)) {
          lp <- stats::pgamma(delta_lo[use], law$parameters$shape, rate = law$parameters$rate,
                              lower.tail = TRUE, log.p = TRUE) + neg_log_mass_lo
          pt_b[use] <- pmin(1, exp(lp))
          pt_a[use] <- pmax(0, -expm1(pmin(0, lp)))
        }
      }
      lb <- ln + ifelse(pt_b > 0, log(pt_b), -Inf)
      la <- ln + ifelse(pt_a > 0, log(pt_a), -Inf)
      ok_b <- is.finite(lb); ok_a <- is.finite(la)
      if (any(ok_b)) bel[idx[ok_b]] <- exp(lb[ok_b])
      if (any(ok_a)) abv[idx[ok_a]] <- exp(la[ok_a])
    }
    list(density = dens, below = bel, above = abv, norm = norm_d)
  }

  nb <- length(raw_br) - 1L
  has_l <- !is.finite(s_lo)
  has_r <- !is.finite(s_hi)

  eval_gl <- function(n_half) {
    gl <- .gl_unit_rule(n_half)
    n_tot <- nb + as.integer(has_l) + as.integer(has_r)
    s_list <- dlo_list <- dhi_list <- w_list <- vector("list", n_tot)
    pos <- 0L
    if (has_l) {
      pos <- pos + 1L
      u <- gl$x
      sh <- tail_sc * u / (1 - u)
      s_list[[pos]] <- cap_lo - sh
      dlo_list[[pos]] <- rep(Inf, length(u))
      dhi_list[[pos]] <- if (is.finite(s_hi)) (s_hi - cap_lo) + sh else rep(Inf, length(u))
      w_list[[pos]] <- (tail_sc / (1 - u)^2) * gl$w
    }
    for (k in seq_len(nb)) {
      a_p <- raw_br[k]; b_p <- raw_br[k + 1L]; sp_k <- b_p - a_p
      if (sp_k <= 0) next
      pos <- pos + 1L
      if (k == 1L && is.finite(s_lo) && q_l > 1) {
        dlo_k <- sp_k * gl$x^q_l
        s_list[[pos]] <- a_p + dlo_k
        dlo_list[[pos]] <- dlo_k
        dhi_list[[pos]] <- if (is.finite(s_hi)) (s_hi - a_p) - dlo_k else rep(Inf, length(dlo_k))
        w_list[[pos]] <- sp_k * q_l * gl$x^(q_l - 1) * gl$w
      } else if (k == nb && is.finite(s_hi) && q_r > 1) {
        dhi_k <- sp_k * gl$x^q_r
        s_list[[pos]] <- b_p - dhi_k
        dlo_list[[pos]] <- if (is.finite(s_lo)) (b_p - s_lo) - dhi_k else rep(Inf, length(dhi_k))
        dhi_list[[pos]] <- dhi_k
        w_list[[pos]] <- sp_k * q_r * gl$x^(q_r - 1) * gl$w
      } else {
        u <- gl$x
        s_list[[pos]] <- a_p + sp_k * u
        dlo_list[[pos]] <- if (is.finite(s_lo)) (a_p - s_lo) + sp_k * u else rep(Inf, length(u))
        dhi_list[[pos]] <- if (is.finite(s_hi)) (s_hi - b_p) + sp_k * (1 - u) else rep(Inf, length(u))
        w_list[[pos]] <- sp_k * gl$w
      }
    }
    if (has_r) {
      pos <- pos + 1L
      u <- gl$x
      sh <- tail_sc * u / (1 - u)
      s_list[[pos]] <- cap_hi + sh
      dlo_list[[pos]] <- if (is.finite(s_lo)) (cap_hi - s_lo) + sh else rep(Inf, length(u))
      dhi_list[[pos]] <- rep(Inf, length(u))
      w_list[[pos]] <- (tail_sc / (1 - u)^2) * gl$w
    }
    s_all <- unlist(s_list[seq_len(pos)], use.names = FALSE)
    dlo_all <- unlist(dlo_list[seq_len(pos)], use.names = FALSE)
    dhi_all <- unlist(dhi_list[seq_len(pos)], use.names = FALSE)
    w_all <- unlist(w_list[seq_len(pos)], use.names = FALSE)
    vals <- eval_pts(s_all, dlo_all, dhi_all)
    add_d <- sum(vals$density * w_all)
    add_bel <- sum(vals$below * w_all)
    add_abv <- sum(vals$above * w_all)
    norm_mass <- sum(vals$norm * w_all)
    c(density = add_d, below = base_bel + add_bel, above = base_abv + add_abv,
      add_sum = add_bel + add_abv, norm_mass = norm_mass)
  }

  eval_ad <- function() {
    eval_panel <- function(fn, lo, hi) {
      mid <- 0.5 * (lo + hi)
      v_whole <- stats::integrate(fn, lo, hi, rel.tol = 1e-8, abs.tol = 0, subdivisions = 200L)$value
      v_split <- stats::integrate(fn, lo, mid, rel.tol = 1e-8, abs.tol = 0, subdivisions = 200L)$value +
        stats::integrate(fn, mid, hi, rel.tol = 1e-8, abs.tol = 0, subdivisions = 200L)$value
      if (!is.finite(v_whole) || !is.finite(v_split) || v_whole < 0 || v_split < 0) stop("panel_invalid")
      c(whole = unname(v_whole), split = unname(v_split))
    }
    integrate_field <- function(field) {
      tot_split <- 0
      tot_err <- 0
      add_p <- function(res) {
        tot_split <<- tot_split + res[["split"]]
        tot_err <<- tot_err + abs(res[["whole"]] - res[["split"]])
      }
      if (has_l) {
        add_p(eval_panel(function(u) {
          sh <- tail_sc * u / (1 - u)
          dlo_u <- rep(Inf, length(u))
          dhi_u <- if (is.finite(s_hi)) (s_hi - cap_lo) + sh else rep(Inf, length(u))
          eval_pts(cap_lo - sh, dlo_u, dhi_u)[[field]] * tail_sc / (1 - u)^2
        }, 0, 1))
      }
      for (k in seq_len(nb)) {
        a_p <- raw_br[k]; b_p <- raw_br[k + 1L]; sp_k <- b_p - a_p
        if (sp_k <= 0) next
        if (k == 1L && is.finite(s_lo) && q_l > 1) {
          add_p(eval_panel(function(u) {
            dlo_u <- sp_k * u^q_l
            dhi_u <- if (is.finite(s_hi)) (s_hi - a_p) - dlo_u else rep(Inf, length(u))
            eval_pts(a_p + dlo_u, dlo_u, dhi_u)[[field]] * sp_k * q_l * u^(q_l - 1)
          }, 0, 1))
        } else if (k == nb && is.finite(s_hi) && q_r > 1) {
          add_p(eval_panel(function(u) {
            dhi_u <- sp_k * u^q_r
            dlo_u <- if (is.finite(s_lo)) (b_p - s_lo) - dhi_u else rep(Inf, length(u))
            eval_pts(b_p - dhi_u, dlo_u, dhi_u)[[field]] * sp_k * q_r * u^(q_r - 1)
          }, 0, 1))
        } else {
          add_p(eval_panel(function(u) {
            dlo_u <- if (is.finite(s_lo)) (a_p - s_lo) + sp_k * u else rep(Inf, length(u))
            dhi_u <- if (is.finite(s_hi)) (s_hi - b_p) + sp_k * (1 - u) else rep(Inf, length(u))
            eval_pts(a_p + sp_k * u, dlo_u, dhi_u)[[field]] * sp_k
          }, 0, 1))
        }
      }
      if (has_r) {
        add_p(eval_panel(function(u) {
          sh <- tail_sc * u / (1 - u)
          dlo_u <- if (is.finite(s_lo)) (cap_hi - s_lo) + sh else rep(Inf, length(u))
          dhi_u <- rep(Inf, length(u))
          eval_pts(cap_hi + sh, dlo_u, dhi_u)[[field]] * tail_sc / (1 - u)^2
        }, 0, 1))
      }
      if (!is.finite(tot_split) || tot_err > 1e-5 * max(1e-290, abs(tot_split))) stop("panel_mismatch")
      unname(tot_split)
    }
    tryCatch({
      d_val <- if (identical(need, "probability")) 0 else integrate_field("density")
      bel_add <- if (identical(need, "density")) 0 else integrate_field("below")
      abv_add <- if (identical(need, "density")) 0 else integrate_field("above")
      norm_m <- if (identical(need, "density") && active_mass > 1e-280) integrate_field("norm") else bel_add + abv_add
      c(density = d_val, below = base_bel + bel_add, above = base_abv + abv_add,
        add_sum = bel_add + abv_add, norm_mass = norm_m)
    }, error = function(e) c(density = NA_real_, below = NA_real_, above = NA_real_,
                             add_sum = NA_real_, norm_mass = NA_real_))
  }

  ok_check <- function(old, new, tol) {
    if (active_mass > 1e-280 &&
        (!is.finite(new[["norm_mass"]]) || abs(new[["norm_mass"]] - active_mass) > max(10 * tol, 1e-4) * active_mass)) {
      return(FALSE)
    }
    if (!identical(need, "probability")) {
      d_new <- new[["density"]]; d_old <- old[["density"]]
      if (!is.finite(d_new) || abs(d_new - d_old) > tol * max(1e-290, abs(d_new))) return(FALSE)
    }
    if (!identical(need, "density")) {
      p_new <- c(new[["below"]], new[["above"]])
      p_old <- c(old[["below"]], old[["above"]])
      if (any(!is.finite(p_new))) return(FALSE)
      tot <- sum(p_new)
      if (!is.finite(tot) || abs(tot - 1) > max(10 * tol, 1e-5)) return(FALSE)
      if (active_mass > 1e-280 &&
          (!is.finite(new[["add_sum"]]) || abs(new[["add_sum"]] - active_mass) > max(10 * tol, 1e-4) * active_mass)) {
        return(FALSE)
      }
      if (any(abs(p_new - p_old) > tol * pmax(1e-290, abs(p_new)))) return(FALSE)
    }
    TRUE
  }

  c_c <- eval_gl(48L); c_f <- eval_gl(96L)
  settled <- ok_check(c_c, c_f, 1e-6)
  if (!settled) {
    c_c <- c_f; c_f <- eval_gl(192L)
    settled <- ok_check(c_c, c_f, 1e-5)
  }
  if (!settled) {
    c_ad <- eval_ad()
    mass_ok <- active_mass <= 1e-280 || (is.finite(c_ad[["norm_mass"]]) &&
      abs(c_ad[["norm_mass"]] - active_mass) <= 1e-4 * active_mass)
    dens_ok <- identical(need, "probability") || (is.finite(c_ad[["density"]]) && mass_ok)
    prob_ok <- identical(need, "density") ||
      (is.finite(c_ad[["below"]]) && is.finite(c_ad[["above"]]) &&
       abs(c_ad[["below"]] + c_ad[["above"]] - 1) <= 1e-4 &&
       (active_mass <= 1e-280 || (is.finite(c_ad[["add_sum"]]) &&
         abs(c_ad[["add_sum"]] - active_mass) <= 1e-4 * active_mass)))
    if (dens_ok && prob_ok) {
      c_f <- c_ad
      settled <- TRUE
    }
  }
  if (!settled) .density_stop("The prior integral over the centered scale is unresolved.", kind = "method")
  if (identical(need, "density")) {
    return(c(density = unname(c_f[["density"]]), below = 0, above = 0, atom = 0))
  }
  tot_f <- unname(c_f[["below"]] + c_f[["above"]])
  c(density = unname(c_f[["density"]]), below = unname(c_f[["below"]]) / tot_f,
    above = unname(c_f[["above"]]) / tot_f, atom = 0)
}

.scale_probability <- function(state, at, need = "all") {
  mixture <- state$scale_shift$prior
  parts <- vapply(seq_len(nrow(mixture)), function(i) {
    .scale_shift_law_prob(state$law, mixture$mean[i], mixture$sd[i], at,
                          fixed = isTRUE(state$fixed), shift = state$shift, need = need)
  }, numeric(4))
  as.list(drop(parts %*% mixture$probability))
}

# Resolve the whole owner or the whole scalar name. Substituting
# fragments would also rename predictors or levels containing that text.
.component_coordinate <- function(mv, label, public = FALSE) {
  map <- mv$component_map
  if (is.null(map) || !length(label)) return(label)
  plain <- sub("^\\(mu\\) ", "", label)
  prefix <- if (identical(label, plain)) "" else "(mu) "
  for (j in which(map$label != map$key)) {
    source <- if (public) map$key[j] else c(map$id[j], map$label[j])
    target <- if (public) map$label[j] else map$key[j]
    for (alias in source) {
      owner <- paste0(alias, ": ")
      if (startsWith(plain, owner)) {
        return(paste0(prefix, target, ": ", substring(plain, nchar(owner) + 1L)))
      }
      fields <- c("tau", "tau2", "tau2_prop")
      field <- match(plain, paste0(fields, "(", alias, ")"))
      if (!is.na(field)) return(paste0(prefix, fields[field], "(", target, ")"))
    }
  }
  label
}

.scalar_target <- function(a, label, standardized, component = "auto") {
  if (is.null(.scale_reference(a, label))) label <- .component_coordinate(a$mv, label)
  plain <- sub("^\\(mu\\) ", "", label)
  tree <- .allocation_axis(a)
  if (!is.null(tree)) {
    key <- if (plain %in% c("tau", "tau2")) paste0(plain, "_total") else plain
    if (key %in% names(tree$selectors) && (is.null(a$scale) || tree$selectors[[key]]$proportion)) {
      if (!component %in% c("auto", "random", if (plain %in% c("tau", "tau2")) "scale")) {
        .invalid("Use the random component for a variance allocation.")
      }
      return(.allocation_cases(a, tree, key))
    }
  }
  local <- .component_fields(a)[[plain]]
  if (!is.null(local)) return(.block_target(a, local, standardized, component))
  block <- .block_label(a, label)
  if (!is.null(block)) return(.block_target(a, block, standardized, component))
  if (startsWith(label, "(mu) ")) {
    plain <- substring(label, 6L)
    if (grepl(": (tau|rho)", plain)) {
      owner <- sub(": .*", "", plain)
      if (!owner %in% c("split", "allocation", a$mv$component_plan$labels)) {
        .invalid("Unknown random-effect owner.")
      }
      plain <- sub("^[^:]+: ", "", plain)
      if (!grepl("^tau2?(_total|_prop\\()", plain)) .invalid("Name a block for this coefficient.")
    }
    label <- plain
  }
  if (label == "(log_tau) intercept") label <- "log_tau_intercept"
  if (!is.null(a$component_scale)) {
    root <- .scale_reference(a, label)
    if (!is.null(root) && !length(root$root$axis_ids) && root$term == "intercept") {
      if (!component %in% c("scale", "auto")) .invalid("Use the scale component for an SD intercept.")
      return(.scale_target(a, root$key, standardized, root))
    }
  }
  if (label %in% c("tau", "tau_total", "tau2", "tau2_total") && length(a$mv$switches) &&
      !is.null(a$mv$component_plan) && is.null(.allocation_axis(a))) {
    .unsupported("The total across gated nested variance splits")
  }
  if (!label %in% .scalar_catalog(a)) return(NULL)
  if (label %in% .exchangeable_labels(a$mv$structure)) {
    if (!component %in% c("auto", "random")) .invalid("Use the random component for a correlation.")
    return(.unit_target(a,a$mv$structure,label,label,standardized))
  }
  if (label %in% .rotation_labels(a)) {
    if (!component %in% c("auto", "random")) .invalid("Use the random component for a correlation.")
    if (!standardized) return(.rotated_correlation(a, label, FALSE))
    if (!is.null(a$mv$structure$cor_id)) return(NULL)
    label <- names(.cpc_labels(a$mv$structure))[1L]
  }
  if (!is.null(a$scale) && label %in% c("tau", "log_tau_intercept", "exp(intercept)")) {
    if (!component %in% c("auto", "scale")) .invalid("The named quantity belongs to the scale model.")
    return(.scale_target(a, label, standardized))
  }
  key <- sub("\\(.*$", "", label)
  argument <- sub("^[^(]+\\((.*)\\)$", "\\1", label)
  component_type <- if (key %in% c("PET","PEESE")) "bias" else "random"
  if (!component %in% c("auto", component_type, if (key %in% c("tau","tau2")) "scale")) {
    .invalid("The named quantity belongs to another component.")
  }
  if (key == "rho") {
    plan <- a$mv$structure
    if (!is.null(plan$cor_id)) {
      id <- plan$cor_id
      rows <- .correlation_defined(a, id)
      if (is.null(rows)) rows <- rep(TRUE, nrow(a$draws))
      return(list(weights = setNames(1, label), gate = id, term = label, component = "random",
                  cases = list(.scalar_case(id, a$priors[[id]], rows, 1)), power = 1L, offset = 0))
    }
    return(.cpc_target(a, label, standardized))
  }
  if (length(a$mv$structure$axis_ids) && component_type == "random") {
    return(.axis_target(a, a$mv$structure, label, label, standardized))
  }
  power <- if (key %in% c("tau2", "tau2_total", "tau2_common", "tau2_mult")) 2L else 1L
  branches <- list()
  add <- function(id, law, rows, probability, include = TRUE, slope = 1, shift = 0, split = NULL) {
    if (inherits(law,"bt_mixture")) {
      choice <- a$fit$choices[[id]][[if (include) "on" else "off"]]
      if (!length(choice)) .invalid("Missing component membership.")
      for (k in seq_along(law$laws)) {
        add(id,law$laws[[k]],rows & choice==k,probability*law$probability[k],include,slope,shift,split)
      }
      return(invisible(NULL))
    }
    # A separately gated allocation can have a nonzero null. It remains
    # a nuisance law for a component SD even when that SD is conditioned.
    direct <- identical(id, "rho") && identical(law, a$priors$rho)
    allocation <- identical(split$id, "rho")
    if (!is.null(a$nulls$rho) && (direct || allocation)) {
      gate <- a$events[, "rho"]
      mass <- a$model$inclusion[["rho"]]
      for (on in c(TRUE, FALSE)) {
        selected <- if (on) a$priors$rho else a$nulls$rho
        if (allocation) split$law <- selected else law <- selected
        branches[[length(branches) + 1L]] <<- .scalar_case(id, law, rows & (gate == on),
          probability * if (on) mass else (1 - mass), include && (!direct || on), slope, shift, split)
      }
    } else {
      branches[[length(branches) + 1L]] <<- .scalar_case(id, law, rows, probability, include, slope, shift, split)
    }
  }
  all_rows <- rep(TRUE, nrow(a$draws))
  zero <- prior("point", list(0))
  gates <- a$mv$switches
  plan <- a$mv$structure
  blocks <- names(a$mv$blocks)
  share <- key == "tau2_prop"
  total <- key %in% c("tau_total", "tau2_total") || label %in% c("tau", "tau2")
  labels <- if (!is.null(plan)) .sd_labels(plan) else if (length(blocks)) blocks else c("within", "between")
  j <- if (identical(label, key)) NA_integer_ else match(argument, labels)
  root <- a$priors$tau
  proportion <- NULL
  multiplier <- 1
  if (component_type == "bias") {
    for (i in seq_along(a$bias$kind)) {
      selected <- a$bias$kind[i] == key
      add(key, if (selected) a$bias$branches[[i]]$law else zero,
          a$draws[, "bias_indicator"] == i, a$bias$prior[i], selected)
    }
  } else {
    if (!is.na(j) && !is.null(plan)) {
      if (!standardized && !is.null(plan$design) && !share && !endsWith(key, "_mult")) {
        basis <- .random_basis(plan$design)
        column <- .sd_columns(plan)[j]
        if (any(basis[column, -column] != 0)) {
          .density_stop("This random SD mixes coefficient axes. Use standardized_coefficients = TRUE.", kind = "method")
        }
        multiplier <- abs(basis[column, column])
      }
      if (.mean_variance_anchor(a)) {
        ids <- paste0("share", seq_len(length(labels) - 1L))
        alpha <- vapply(a$priors[ids], function(law) law$parameters$alpha, 0)
        alpha <- c(alpha, a$priors[[ids[length(ids)]]]$parameters$beta)
        proportion <- .allocation_share(list(ids = ids, alpha = alpha, order = seq_along(labels)), j)
        multiplier <- multiplier * sqrt(.allocation_multiplier(plan))
      }
    } else if (!is.na(j) && length(labels) == 2L && !is.null(a$priors$rho)) {
      proportion <- list(id = "rho", law = a$priors$rho, reverse = j == 1L)
    }
    if (length(gates) && !is.null(a$mv$component_plan)) .unsupported("A scalar projection of this allocation tree")
    if (length(gates)) {
      mass <- a$fit$model$inclusion[gates]
      for (state in list(c(TRUE, TRUE), c(TRUE, FALSE), c(FALSE, TRUE), c(FALSE, FALSE))) {
        probability <- prod(ifelse(state, mass, 1 - mass))
        rows <- a$events[, gates[1L]] == state[1L] & a$events[, gates[2L]] == state[2L]
        if (share) {
          if (!any(state)) next
          if (all(state)) {
            add("rho", a$priors$rho, rows, probability, TRUE, if (j == 1L) -1 else 1, as.numeric(j == 1L))
          } else add("rho", prior("point", list(as.numeric(state[j]))), rows, probability, FALSE)
        } else if (total) {
          split <- if (sum(state) == 1L) list(id = "rho", law = a$priors$rho, reverse = state[1L])
          add("tau", if (any(state)) root else zero, rows, probability, any(state), split = split)
        } else {
          add("tau", if (state[j]) root else zero, rows, probability, state[j], split = proportion)
        }
      }
    } else if (share || endsWith(key, "_mult")) {
      rows <- .heterogeneity_event(a)
      if (share) {
        flip <- proportion$reverse
        add(proportion$id, proportion$law, rows, 1, TRUE, if (flip) -1 else 1, as.numeric(flip))
        if (!is.null(proportion$selected)) branches[[1L]]$allocation <- proportion
      } else {
        add("tau", prior("point", list(multiplier)), all_rows, 1, split = proportion)
      }
    } else {
      m <- a$fit$model$inclusion[["tau"]]
      add("tau", root, a$events[, "tau"], m, slope = multiplier, split = proportion)
      if (m < 1) add("tau", a$nulls$tau, !a$events[, "tau"], 1 - m, FALSE,
                     slope = multiplier, split = proportion)
    }
  }
  list(weights = setNames(1, label), gate = label, term = label, component = component_type,
       cases = branches, power = power, offset = 0)
}

.split_law <- function(split, at) {
  BayesTools::bt_law_probability(split$law, at, if (split$reverse) -1 else 1, as.numeric(split$reverse))
}

.split_values <- function(split, draws) {
  if (!is.null(split$selected)) {
    weights <- if (isTRUE(split$independent)) draws[, split$id, drop = FALSE]^2 else .stick_weights(draws, split$id)
    left <- rowSums(weights[, split$selected, drop = FALSE])
    right <- rowSums(weights[, split$other, drop = FALSE])
    return(left / (left + right))
  }
  u <- draws[, split$id]
  if (split$reverse) 1 - u else u
}

.law_zero_order <- function(law) {
  if (law$lower > 0) return(Inf)
  if (law$lower < 0) return(1)
  switch(law$distribution,
    gamma = law$parameters$shape,
    beta = law$parameters$alpha,
    exponential = , uniform = , normal = , t = , cauchy = 1,
    lognormal = , invgamma = , invchi = , invmoment = Inf,
    moment = if (law$parameters$location == 0) 2 * law$parameters$order + 1 else 1,
    if (is.finite(BayesTools::bt_log_density(law, 0))) 1 else Inf
  )
}

.law_inv_moment <- function(law, power, slope = 1, shift = 0) {
  # Evaluate E[(shift + slope * R)^(-power)] for a positive affine root.
  lo <- law$lower
  hi <- law$upper
  if (is.finite(hi)) {
    f <- function(r) {
      t_val <- shift + slope * r
      ifelse(t_val > 0, exp(BayesTools::bt_log_density(law, r) - power * log(t_val)), 0)
    }
    return(stats::integrate(f, lo, hi, rel.tol = 1e-8, abs.tol = 1e-12, subdivisions = 500L)$value)
  }
  unit <- BayesTools::bt_quantile(law, 0.5)
  if (!is.finite(unit) || unit <= 0) unit <- 1
  g <- function(u) {
    r <- lo + unit * u / (1 - u)
    jac <- unit / (1 - u)^2
    t_val <- shift + slope * r
    ifelse(t_val > 0, exp(BayesTools::bt_log_density(law, r) - power * log(t_val)) * jac, 0)
  }
  stats::integrate(g, 0, 1, rel.tol = 1e-8, abs.tol = 1e-12, subdivisions = 500L)$value
}

.law_variance_zero_density <- function(law, scale = 1) {
  # Density of V = (scale * T)^2 at v = 0+, i.e. lim_{x -> 0+} f_T(x / scale) / (2 * scale * x).
  order <- .law_zero_order(law)
  if (order < 2) return(Inf)
  if (order > 2) return(0)
  eps <- 1e-8
  if (is.finite(law$upper)) eps <- min(eps, 1e-4 * law$upper)
  slope <- exp(BayesTools::bt_log_density(law, eps) - log(eps))
  slope / (2 * scale^2)
}

.split_zero_asymptotic <- function(split) {
  law <- split$law
  rev_flag <- isTRUE(split$reverse)
  if (!rev_flag) {
    if (law$lower > 0) return(list(order = Inf, coeff = 0))
    if (law$distribution == "beta") {
      a <- law$parameters$alpha
      b <- law$parameters$beta
      x0 <- min(0.5, 0.5 * law$upper)
      log_c <- BayesTools::bt_log_density(law, x0) - (a - 1) * log(x0) - (b - 1) * log1p(-x0)
      return(list(order = a, coeff = exp(log_c)))
    }
    if (law$distribution == "gamma") {
      a <- law$parameters$shape
      r <- law$parameters$rate
      x0 <- min(0.5, 0.5 * law$upper)
      log_c <- BayesTools::bt_log_density(law, x0) - (a - 1) * log(x0) + r * x0
      return(list(order = a, coeff = exp(log_c)))
    }
    ord <- .law_zero_order(law)
    if (ord == 1) return(list(order = 1, coeff = exp(BayesTools::bt_log_density(law, 0))))
    return(list(order = ord, coeff = 0))
  }
  if (law$upper < 1) return(list(order = Inf, coeff = 0))
  if (law$distribution == "beta") {
    a <- law$parameters$alpha
    b <- law$parameters$beta
    x0 <- max(0.5, 0.5 * (law$lower + 1))
    log_c <- BayesTools::bt_log_density(law, x0) - (a - 1) * log(x0) - (b - 1) * log1p(-x0)
    return(list(order = b, coeff = exp(log_c)))
  }
  if (law$distribution == "moment" && law$parameters$location == 1) {
    return(list(order = 2 * law$parameters$order + 1, coeff = 0))
  }
  list(order = 1, coeff = exp(BayesTools::bt_log_density(law, 1)))
}

.split_zero_density <- function(state, power = 1L) {
  split <- state$split
  law <- state$law
  k <- if (state$slope == 0) state$shift else state$slope
  limits <- if (split$reverse) 1 - c(split$law$upper, split$law$lower) else c(split$law$lower, split$law$upper)
  if (limits[1L] > 0) {
    if (state$slope == 0) return(0)
    if (power == 1L) {
      f0 <- exp(BayesTools::bt_log_density(law, 0))
      if (f0 == 0) return(0)
      eu <- stats::integrate(function(u) .split_law(split, u)$density / sqrt(u),
                             limits[1L], limits[2L], rel.tol = 1e-8, abs.tol = 1e-12)$value
      return(f0 * eu / k)
    }
    fv0 <- .law_variance_zero_density(law, k)
    if (fv0 == 0 || is.infinite(fv0)) return(fv0)
    eu <- stats::integrate(function(u) .split_law(split, u)$density / u,
                           limits[1L], limits[2L], rel.tol = 1e-8, abs.tol = 1e-12)$value
    return(fv0 * eu)
  }
  asymp <- .split_zero_asymptotic(split)
  alpha <- asymp$order
  coeff <- asymp$coeff
  if (state$slope == 0) {
    # Fixed positive root T = k: Y = k * sqrt(U), V = Y^2 = k^2 * U.
    if (power == 2L) {
      if (alpha < 1) return(Inf)
      if (alpha > 1) return(0)
      return(coeff / k^2)
    }
    if (alpha < 0.5) return(Inf)
    if (alpha > 0.5) return(0)
    return(2 * coeff / k)
  }
  a_T <- .law_zero_order(law)
  if (power == 1L) {
    lead <- min(a_T, 2 * alpha)
    if (lead < 1) return(Inf)
    if (lead > 1) return(0)
    if (a_T == 1 && 2 * alpha == 1) return(Inf)
    if (2 * alpha == 1) {
      return(2 * coeff * .law_inv_moment(law, 1) / k)
    }
    f0 <- exp(BayesTools::bt_log_density(law, 0))
    eu <- if (split$law$distribution == "beta" && limits[2L] == 1) {
      shape <- split$law$parameters
      if (split$reverse) shape <- rev(shape)
      exp(lbeta(shape[[1L]] - 0.5, shape[[2L]]) - lbeta(shape[[1L]], shape[[2L]]))
    } else {
      stats::integrate(function(t) {
        u <- limits[2L] * t^2
        2 * sqrt(limits[2L]) * .split_law(split, u)$density
      }, 0, 1, rel.tol = 1e-8, abs.tol = 1e-12)$value
    }
    return(f0 * eu / k)
  }
  lead <- min(a_T / 2, alpha)
  if (lead < 1) return(Inf)
  if (lead > 1) return(0)
  if (a_T == 2 && alpha == 1) return(Inf)
  if (alpha == 1) {
    return(coeff * .law_inv_moment(law, 2) / k^2)
  }
  fv0 <- .law_variance_zero_density(law, k)
  eu <- if (split$law$distribution == "beta" && limits[2L] == 1) {
    shape <- split$law$parameters
    if (split$reverse) shape <- rev(shape)
    exp(lbeta(shape[[1L]] - 1, shape[[2L]]) - lbeta(shape[[1L]], shape[[2L]]))
  } else {
    stats::integrate(function(u) .split_law(split, u)$density / u,
                     0, limits[2L], rel.tol = 1e-8, abs.tol = 1e-12)$value
  }
  fv0 * eu
}

.multi_split_zero_density <- function(state, power = 1L) {
  splits <- c(list(state$split, state$secondary), state$additional)
  asymps <- lapply(splits, .split_zero_asymptotic)
  alphas <- vapply(asymps, function(x) x$order, 0)
  coeffs <- vapply(asymps, function(x) x$coeff, 0)
  k <- if (state$slope == 0) state$shift else abs(state$slope)
  a_T <- if (state$slope == 0) {
    Inf
  } else if (state$shift == 0) {
    .law_zero_order(state$law)
  } else {
    r0 <- -state$shift / state$slope
    if (r0 < state$law$lower || r0 > state$law$upper) Inf
    else if (is.finite(BayesTools::bt_log_density(state$law, r0))) 1 else Inf
  }
  inv_moment_split <- function(sp, p) {
    limits <- if (isTRUE(sp$reverse)) 1 - c(sp$law$upper, sp$law$lower) else c(sp$law$lower, sp$law$upper)
    if (sp$law$distribution == "beta" && limits[1L] == 0 && limits[2L] == 1) {
      sh <- sp$law$parameters
      if (isTRUE(sp$reverse)) sh <- rev(sh)
      return(exp(lbeta(sh[[1L]] - p, sh[[2L]]) - lbeta(sh[[1L]], sh[[2L]])))
    }
    stats::integrate(function(u) .split_law(sp, u)$density * u^(-p),
                     limits[1L], limits[2L], rel.tol = 1e-8, abs.tol = 1e-12)$value
  }
  if (power == 2L) {
    exps <- c(a_T / 2, alphas)
    lead <- min(exps)
    mult <- sum(abs(exps - lead) <= 1e-12)
    if (lead < 1 || (lead == 1 && mult > 1L)) return(Inf)
    if (lead > 1) return(0)
    if (abs(a_T / 2 - 1) <= 1e-12) {
      fv0 <- .law_variance_zero_density(state$law, k)
      return(fv0 * prod(vapply(splits, inv_moment_split, 0, p = 1)))
    }
    m <- which.min(alphas)
    t_inv2 <- if (state$slope == 0) 1 / k^2 else .law_inv_moment(state$law, 2, state$slope, state$shift)
    others <- if (length(splits) > 1L) prod(vapply(splits[-m], inv_moment_split, 0, p = 1)) else 1
    return(coeffs[m] * t_inv2 * others)
  }
  exps <- c(a_T, 2 * alphas)
  lead <- min(exps)
  mult <- sum(abs(exps - lead) <= 1e-12)
  if (lead < 1 || (lead == 1 && mult > 1L)) return(Inf)
  if (lead > 1) return(0)
  if (abs(a_T - 1) <= 1e-12) {
    f0 <- if (state$shift == 0) exp(BayesTools::bt_log_density(state$law, 0)) else {
      exp(BayesTools::bt_log_density(state$law, -state$shift / state$slope))
    }
    return((f0 / k) * prod(vapply(splits, inv_moment_split, 0, p = 0.5)))
  }
  m <- which.min(alphas)
  t_inv1 <- if (state$slope == 0) 1 / k else .law_inv_moment(state$law, 1, state$slope, state$shift)
  others <- if (length(splits) > 1L) prod(vapply(splits[-m], inv_moment_split, 0, p = 0.5)) else 1
  2 * coeffs[m] * t_inv1 * others
}

# Work on the SD scale even when reporting a variance. A positive point
# has the same BF on either scale, with a Jacobian on both densities.
.scalar_probability <- function(state, at, need = "all") {
  state <- .normalize_scalar_branch(state)
  if (!is.null(state$exchange)) return(.unit_probability(state$exchange$info,at))
  if (!is.null(state$rotation)) return(.rotation_probability(state, at))
  if (!is.null(state$correlation)) return(BayesTools::bt_law_probability(state$correlation$marginal, at, 2, -1))
  if (!is.null(state$scale_shift)) return(.scale_probability(state, at, need = need))
  if (isTRUE(state$fixed)) {
    return(list(density = 0, below = as.numeric(state$shift < at),
                above = as.numeric(state$shift > at), atom = as.numeric(state$shift == at)))
  }
  if (!is.null(state$secondary)) {
    parts <- c(list(state$split, state$secondary), state$additional)
    shapes <- .extract_beta_shapes(parts)
    if (!is.null(shapes)) return(.beta_product_probability(state, shapes, at, need = need))
    if (length(state$additional) || state$slope != 0) {
      return(.deep_probability(state, at, need = need))
    }
    return(.secondary_probability(state, at))
  }
  if (is.null(state$split)) {
    return(BayesTools::bt_law_probability(state$law, at, state$slope, state$shift))
  }
  split <- state$split
  if (at < 0) return(list(density = 0, below = 0, above = 1, atom = 0))
  if (state$slope == 0) {
    if (at == 0) {
      return(list(density = .split_zero_density(state, 1L), below = 0, above = 1, atom = 0))
    }
    value <- (at / state$shift)^2
    p <- .split_law(split, value)
    p$density <- p$density * 2 * at / state$shift^2
    return(p)
  }
  shapes <- .extract_beta_shapes(list(split))
  if (!is.null(shapes)) return(.beta_product_probability(state, shapes, at, need = need))
  # Conditional on U, Y = k * T * sqrt(U). Split at the points where
  # support changes so a truncated SD has exact zero tail contributions.
  law <- state$law
  k <- state$slope
  limits <- if (split$reverse) 1 - c(split$law$upper, split$law$lower) else c(split$law$lower, split$law$upper)
  if (at >= k * law$upper * sqrt(limits[2L]) && is.finite(law$upper)) {
    return(list(density = 0, below = 1, above = 0, atom = 0))
  }
  if (at == 0) {
    return(list(density = .split_zero_density(state, 1L), below = 0, above = 1, atom = 0))
  }
  edges <- (at / (k * c(law$upper, law$lower)))^2
  if (law$lower == 0) edges[2L] <- Inf
  cuts <- sort(unique(c(limits, edges[edges > limits[1L] & edges < limits[2L]])))
  moment <- function(what) {
    f <- function(u) {
      weight <- .split_law(split, u)$density
      sd <- k * sqrt(u)
      p <- BayesTools::bt_law_probability(law, at / sd)
      if (what == "density") weight * p$density / sd else weight * p[[what]]
    }
    sum(vapply(seq_len(length(cuts) - 1L), function(i) {
      tryCatch(stats::integrate(f, cuts[i], cuts[i + 1L], rel.tol = 1e-7, abs.tol = 1e-11)$value,
               error = function(e) .density_stop("The allocated prior integral could not be resolved.", kind = "method"))
    }, 0))
  }
  list(density = moment("density"), below = moment("below"), above = moment("above"), atom = 0)
}

# Exact affine-residual evaluation for plain continuous scalar branches
# across power = 1, power = 2 (variance targets), and log-transformed scales.
.scalar_plain_branch_prob <- function(s, target, at, off, need = "all") {
  if (isTRUE(s$fixed) || !is.null(s$split) || !is.null(s$secondary) ||
      !is.null(s$exchange) || !is.null(s$rotation) || !is.null(s$scale_shift) ||
      !is.null(s$correlation)) {
    return(NULL)
  }
  w_exp <- .target_weight_exp(target, 1L)
  w <- w_exp[length(w_exp)]
  sl_exp <- if (is.null(s$slope_exp)) s$slope else s$slope_exp
  if (!isTRUE(target$logged) && target$power == 1L) {
    off_s <- if (s$shift == 0) off else list(w = c(off$w, w_exp), x = c(off$x, rep(s$shift, length(w_exp))))
    scale_arg <- list(w = rep(w_exp, each = length(sl_exp)), x = rep(sl_exp, times = length(w_exp)))
    p <- BayesTools::bt_law_probability(s$law, at, scale = scale_arg, offset = off_s)
    return(c(density = unname(p$density[1L]), below = unname(p$below[1L]),
             above = unname(p$above[1L]), atom = unname(p$atom[1L])))
  }
  if (s$shift != 0 || s$slope <= 0 || !is.finite(s$law$lower) || s$law$lower < 0) return(NULL)
  L <- s$law$lower
  U <- s$law$upper
  y_ex <- -.exact_sum_prods(c(off$w, -1), c(off$x, at)) / w
  if (length(w_exp) > 1L && is.finite(y_ex) && y_ex != 0) {
    y_ex <- y_ex - .exact_sum_prods(c(w_exp, off$w, -1), c(rep(y_ex, length(w_exp)), off$x, at)) / w
  }
  if (!isTRUE(target$logged) && target$power == 2L) {
    if (y_ex < 0) {
      return(c(density = 0, below = if (w > 0) 0 else 1, above = if (w > 0) 1 else 0, atom = 0))
    }
    if (y_ex == 0) {
      d0 <- if (identical(need, "probability")) 0 else .law_variance_zero_density(s$law, s$slope) / abs(w)
      return(c(density = d0, below = if (w > 0) 0 else 1, above = if (w > 0) 1 else 0, atom = 0))
    }
    two_prod <- function(a, b) {
      split_c <- 134217729
      p_ab <- a * b
      ca <- split_c * a; ah <- ca - (ca - a); al <- a - ah
      cb <- split_c * b; bh <- cb - (cb - b); bl <- b - bh
      ep <- ((ah * bh - p_ab) + ah * bl + al * bh) + al * bl
      if (!is.finite(ep)) ep <- 0
      c(p_ab, ep)
    }
    L_s <- s$slope * L
    U_s <- s$slope * U
    w4 <- rep(w_exp, each = 4L)
    dy_lo <- if (L > 0) {
      ls <- if (length(sl_exp) > 1L) .exact_sum_prods_dd(sl_exp, rep(L, length(sl_exp))) else two_prod(s$slope, L)
      l2 <- two_prod(ls[1L], ls[1L])
      l_cross <- 2 * ls[1L] * ls[2L]
      l_tail <- ls[2L] * ls[2L]
      -.exact_sum_prods(c(w4, off$w, -1), c(rep(c(l2[1L], l2[2L], l_cross, l_tail), times = length(w_exp)), off$x, at)) / w
    } else y_ex
    dy_hi <- if (is.finite(U)) {
      us <- if (length(sl_exp) > 1L) .exact_sum_prods_dd(sl_exp, rep(U, length(sl_exp))) else two_prod(s$slope, U)
      u2 <- two_prod(us[1L], us[1L])
      u_cross <- 2 * us[1L] * us[2L]
      u_tail <- us[2L] * us[2L]
      .exact_sum_prods(c(w4, off$w, -1), c(rep(c(u2[1L], u2[2L], u_cross, u_tail), times = length(w_exp)), off$x, at)) / w
    } else Inf
    if (L > 0 && dy_lo <= 0) {
      d_end <- if (dy_lo == 0 && !identical(need, "probability")) {
        exp(BayesTools::bt_log_density(s$law, L)) / (abs(w) * 2 * s$slope^2 * L)
      } else 0
      return(c(density = d_end, below = if (w > 0) 0 else 1, above = if (w > 0) 1 else 0, atom = 0))
    }
    if (is.finite(U) && dy_hi <= 0) {
      d_end <- if (dy_hi == 0 && !identical(need, "probability")) {
        exp(BayesTools::bt_log_density(s$law, U)) / (abs(w) * 2 * s$slope^2 * U)
      } else 0
      return(c(density = d_end, below = if (w > 0) 1 else 0, above = if (w > 0) 0 else 1, atom = 0))
    }
    sy <- sqrt(y_ex)
    t_val <- sy / s$slope
    d_hi <- if (is.finite(U)) dy_hi / (s$slope * (U_s + sy)) else Inf
    d_lo <- if (L > 0) dy_lo / (s$slope * (sy + L_s)) else t_val
    span_t <- U - L
    if (is.finite(U) && d_hi < 0.25 * span_t) {
      p <- BayesTools::bt_law_probability(s$law, 0, scale = 1, offset = list(w = c(-1, 1), x = c(U, d_hi)))
    } else if (L > 0 && d_lo < 0.25 * span_t) {
      p <- BayesTools::bt_law_probability(s$law, 0, scale = 1, offset = list(w = c(-1, -1), x = c(L, d_lo)))
    } else {
      p <- BayesTools::bt_law_probability(s$law, t_val)
    }
    return(c(density = unname(p$density[1L]) / (abs(w) * 2 * s$slope^2 * t_val),
             below = if (w > 0) p$below[1L] else p$above[1L],
             above = if (w > 0) p$above[1L] else p$below[1L],
             atom = unname(p$atom[1L])))
  }
  if (isTRUE(target$logged)) {
    sl <- if (is.null(s$log_slope)) s$slope else s$log_slope
    lshift <- if (is.null(s$log_shift)) 0 else s$log_shift
    y_lg <- if (lshift != 0) {
      y0 <- -.exact_sum_prods(c(off$w, w_exp, -1), c(off$x, rep(lshift, length(w_exp)), at)) / w
      if (length(w_exp) > 1L && is.finite(y0) && y0 != 0) {
        y0 <- y0 - .exact_sum_prods(c(w_exp, off$w, w_exp, -1),
                                    c(rep(y0, length(w_exp)), off$x, rep(lshift, length(w_exp)), at)) / w
      }
      y0
    } else y_ex
    U_s <- sl * U
    L_s <- sl * L
    dy_hi <- if (is.finite(U)) {
      if (U_s == 1) -y_lg else log(U_s) - y_lg
    } else Inf
    dy_lo <- if (L > 0) {
      if (L_s == 1) y_lg else y_lg - log(L_s)
    } else Inf
    if (is.finite(U) && dy_hi <= 0) {
      d_end <- if (dy_hi == 0 && !identical(need, "probability")) {
        exp(BayesTools::bt_log_density(s$law, U)) * U / abs(w)
      } else 0
      return(c(density = d_end, below = if (w > 0) 1 else 0, above = if (w > 0) 0 else 1, atom = 0))
    }
    if (L > 0 && dy_lo <= 0) {
      d_end <- if (dy_lo == 0 && !identical(need, "probability")) {
        exp(BayesTools::bt_log_density(s$law, L)) * L / abs(w)
      } else 0
      return(c(density = d_end, below = if (w > 0) 0 else 1, above = if (w > 0) 1 else 0, atom = 0))
    }
    if (is.finite(U) && dy_hi < 1e-4) {
      d_hi <- U * (-expm1(-dy_hi))
      p <- BayesTools::bt_law_probability(s$law, 0, scale = 1, offset = list(w = c(-1, 1), x = c(U, d_hi)))
    } else if (L > 0 && dy_lo < 1e-4) {
      d_lo <- L * expm1(dy_lo)
      p <- BayesTools::bt_law_probability(s$law, 0, scale = 1, offset = list(w = c(-1, -1), x = c(L, d_lo)))
    } else {
      p <- BayesTools::bt_law_probability(s$law, exp(y_lg) / sl)
    }
    return(c(density = unname(p$density[1L]) * exp(y_lg) / (abs(w) * sl),
             below = if (w > 0) p$below[1L] else p$above[1L],
             above = if (w > 0) p$above[1L] else p$below[1L],
             atom = unname(p$atom[1L])))
  }
  NULL
}

.scalar_prior <- function(target, threshold, conditional, need = "all", offset = 0) {
  w_exp <- .target_weight_exp(target, 1L)
  w <- w_exp[length(w_exp)]
  off <- .offset_parts_norm(offset)
  y <- -.exact_sum_prods(c(off$w, -1), c(off$x, threshold)) / w
  if (length(w_exp) > 1L && is.finite(y) && y != 0) {
    y <- y - .exact_sum_prods(c(w_exp, off$w, -1), c(rep(y, length(w_exp)), off$x, threshold)) / w
  }
  if (isTRUE(target$logged)) y <- exp(y)
  branches <- .scalar_prior_cases(target, conditional, expand_scale_shift = TRUE)
  probability <- vapply(branches, function(x) x$probability, 0)
  values <- vapply(branches, function(s) {
    raw_val <- .scalar_raw_point_value(s)
    if (!is.null(raw_val)) {
      out_val <- .add_const_offset(.scalar_forward_value(raw_val, target), off)
      return(c(density = 0, below = as.numeric(out_val < threshold),
               above = as.numeric(out_val > threshold), atom = as.numeric(out_val == threshold)))
    }
    p_exact <- .scalar_plain_branch_prob(s, target, threshold, off, need = need)
    if (!is.null(p_exact)) return(p_exact)
    x <- if (target$power == 2L && y >= 0) sqrt(y) else y
    p <- .scalar_probability(s, x, need = need)
    if (isTRUE(target$logged)) p$density <- p$density * y
    if (target$power == 2L && y >= 0) {
      if (y == 0 && !s$fixed) {
        if (!is.null(s$split) && is.null(s$secondary) && is.null(s$exchange) &&
            is.null(s$rotation) && is.null(s$scale_shift)) {
          p$density <- .split_zero_density(s, 2L)
        } else if (!is.null(s$split) && !is.null(s$secondary) && is.null(s$exchange) &&
                   is.null(s$rotation) && is.null(s$scale_shift)) {
          p$density <- .multi_split_zero_density(s, 2L)
        } else if (is.null(s$split) && is.null(s$secondary) && is.null(s$exchange) &&
                   is.null(s$rotation) && is.null(s$scale_shift) && s$shift == 0 && s$slope > 0) {
          p$density <- .law_variance_zero_density(s$law, s$slope)
        } else if (p$density > 0) {
          p$density <- Inf
        }
      }
      if (y > 0) p$density <- p$density / (2 * x)
    }
    c(density = unname(p$density) / abs(w), below = if (w > 0) p$below else p$above,
      above = if (w > 0) p$above else p$below, atom = p$atom)
  }, c(density = 0, below = 0, above = 0, atom = 0))
  as.list(drop(values %*% (probability / sum(probability))))
}

.scalar_projection <- function(a, target, conditional) {
  branches <- .scalar_case_set(target, conditional)
  n <- nrow(a$draws)
  y <- numeric(n)
  keep <- atom <- logical(n)
  index <- integer(n)
  for (j in seq_along(branches)) {
    s <- branches[[j]]
    rows <- which(s$rows)
    if (!length(rows)) next
    if (any(keep[rows])) .invalid("Overlapping scalar branch declarations.")
    keep[rows] <- TRUE
    index[rows] <- j
    atom[rows] <- s$fixed
    if (!is.null(s$exchange)) {
      y[rows] <- s$exchange$values[rows]
      next
    }
    value <- if (s$slope == 0) s$shift else if (!is.null(s$allocation)) {
      .split_values(s$allocation, a$draws[rows, , drop = FALSE])
    } else s$shift + s$slope * a$draws[rows, s$id]
    if (!is.null(s$split)) value <- value * sqrt(.split_values(s$split, a$draws[rows, , drop = FALSE]))
    if (!is.null(s$secondary)) value <- value * sqrt(.split_values(s$secondary, a$draws[rows, , drop = FALSE]))
    for (extra in s$additional) value <- value * sqrt(.split_values(extra, a$draws[rows, , drop = FALSE]))
    if (!is.null(s$rotation)) {
      rot <- s$rotation
      r <- rot$shift + rot$slope * a$draws[rows, rot$id]
      numerator <- r + rot$c * sqrt((1 - value) / value)
      value <- numerator / sqrt(1 - r^2 + numerator^2)
    }
    if (!is.null(s$correlation)) {
      lo <- s$correlation$lower[rows]
      value <- lo + value * (s$correlation$upper[rows] - lo)
    }
    if (!is.null(s$scale_shift)) {
      value <- value * s$scale_shift$multiplier[rows]
      atom[rows] <- atom[rows] & s$scale_shift$fixed[rows]
    }
    y[rows] <- value
  }
  if (!any(keep)) .density_stop("No retained draws define the requested scalar.", kind = "method")
  report <- if (isTRUE(target$logged)) log(y[keep]) else y[keep]^target$power
  values <- unname(target$weights[1L]) * report
  list(event = keep, atom = matrix(atom[keep]), values = matrix(values), raw = y[keep],
       index = index, branches = branches, contributors = list(target$gate))
}

.scalar_bounds <- function(projected) {
  bounds <- lapply(projected$branches, function(s) {
    if (!is.null(s$exchange)) return(if (s$exchange$info$total) c(0,1) else c(-1,1))
    if (!is.null(s$correlation) || !is.null(s$rotation)) return(c(-1, 1))
    if (!is.null(s$scale_shift)) return(c(0, Inf))
    if (s$fixed) return(NULL)
    if (!is.null(s$split)) {
      limits <- c(s$split$law$lower, s$split$law$upper)
      if (s$split$reverse) limits <- 1 - rev(limits)
      if (s$slope == 0) return(s$shift * sqrt(limits))
      return(s$slope * c(s$law$lower, s$law$upper) * sqrt(limits))
    }
    sort(s$shift + s$slope * c(s$law$lower, s$law$upper))
  })
  range(unlist(bounds))
}
