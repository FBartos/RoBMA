# A scalar branch has one replaceable primitive. Gate probabilities are
# derived from the declarations and row membership from the fitted events.
# A variance share can be reversed if the requested block comes first.
.scalar_case <- function(id, law, rows, probability, include = TRUE, slope = 1, shift = 0,
                         split = NULL) {
  if (law$distribution == "point") {
    shift <- shift + slope * law$lower
    slope <- 0
  }
  if (!is.null(split) && split$law$distribution == "point") {
    u <- if (split$reverse) 1 - split$law$lower else split$law$lower
    slope <- slope * sqrt(u)
    shift <- shift * sqrt(u)
    split <- NULL
  }
  if (slope == 0 && shift == 0) split <- NULL
  list(id = id, law = law, rows = rows, probability = probability, include = include,
       slope = slope, shift = shift, split = split, fixed = slope == 0 && is.null(split))
}

.scalar_case_set <- function(target, conditional) {
  branches <- Filter(function(s) s$probability > 0 && (!conditional || s$include), target$cases)
  if (!length(branches)) .density_stop("The requested scalar has no eligible prior state.", kind = "method")
  branches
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

.scale_probability <- function(state, at) {
  mixture <- state$scale_shift$prior
  value <- function(i) {
    mu <- mixture$mean[i]
    sd <- mixture$sd[i]
    if (sd == 0) return(unlist(BayesTools::bt_law_probability(state$law, at, exp(mu))))
    if (at < 0) return(c(density = 0, below = 0, above = 1, atom = 0))
    if (state$fixed) {
      center <- mu + log(state$shift)
      return(c(density = stats::dlnorm(at, center, sd), below = stats::plnorm(at, center, sd),
               above = stats::plnorm(at, center, sd, lower.tail = FALSE), atom = 0))
    }
    if (at == 0) {
      density <- exp(BayesTools::bt_log_density(state$law, 0) - mu + sd^2 / 2)
      return(c(density = density, below = 0, above = 1, atom = 0))
    }
    # Integrate in standard-Normal quantiles, splitting at the support
    # limits of the scale prior. No implicit tail cut is applied.
    cuts <- stats::pnorm(log(at / c(state$law$upper, state$law$lower)), mu, sd)
    moment <- function(key) {
      f <- function(u) {
        log_shift <- stats::qnorm(u, mu, sd)
        y <- at * exp(-log_shift)
        if (key == "density") return(exp(BayesTools::bt_log_density(state$law, y) - log_shift))
        BayesTools::bt_law_probability(state$law, y)[[key]]
      }
      if (cuts[1L] == cuts[2L]) return(0)
      tryCatch(stats::integrate(f, cuts[1L], cuts[2L], rel.tol = 1e-7, abs.tol = 1e-11)$value,
               error = function(e) .density_stop("The prior integral over the centered scale is unresolved.", kind = "method"))
    }
    c(density = moment("density"), below = cuts[1L] + moment("below"),
      above = 1 - cuts[2L] + moment("above"), atom = 0)
  }
  parts <- vapply(seq_len(nrow(mixture)), value, numeric(4))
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
  if (!is.null(state$exchange)) return(.unit_probability(state$exchange$info,at))
  if (!is.null(state$secondary)) {
    splits <- c(list(state$split, state$secondary), state$additional)
    uniform <- vapply(splits, function(part) {
      law <- part$law
      law$distribution == "beta" && law$parameters$alpha == 1 && law$parameters$beta == 1 &&
        law$lower == 0 && law$upper == 1
    }, logical(1))
    if (all(uniform)) return(.uniform_product(state, at, length(splits)))
  }
  if (length(state$additional) || (!is.null(state$secondary) && state$slope != 0)) {
    return(.deep_probability(state, at, need = need))
  }
  if (!is.null(state$secondary)) return(.secondary_probability(state, at))
  if (!is.null(state$rotation)) return(.rotation_probability(state, at))
  if (!is.null(state$correlation)) return(BayesTools::bt_law_probability(state$correlation$marginal, at, 2, -1))
  if (!is.null(state$scale_shift)) return(.scale_probability(state, at))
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

.scalar_prior <- function(target, threshold, conditional, need = "all") {
  w <- unname(target$weights[1L])
  y <- threshold / w
  if (isTRUE(target$logged)) y <- exp(y)
  branches <- .scalar_case_set(target, conditional)
  probability <- vapply(branches, function(x) x$probability, 0)
  values <- vapply(branches, function(s) {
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
