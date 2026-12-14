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
.allocation_axis <- function(a) {
  paths <- a$mv$component_plan$paths
  if (!length(paths)) return(NULL)
  steps <- lapply(paths, function(path) Filter(function(x) x$beta > 0, path))
  if (any(lengths(steps) != 1L)) return(NULL)
  steps <- lapply(steps, "[[", 1L)
  roots <- unique(vapply(steps, function(s) s$id, ""))
  positions <- vapply(steps, function(s) s$index, 0)
  scale <- unique(vapply(steps, function(s) s$multiplier, 0))
  if (length(roots) != 1L || length(scale) != 1L || !setequal(positions, seq_along(steps))) return(NULL)
  list(ids = paste0(roots, "share", seq_len(length(steps) - 1L)),
       alpha = vapply(steps, function(s) s$alpha, 0)[order(positions)], order = positions,
       multiplier = sqrt(scale))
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
  weights <- .stick_weights(draws[rows, , drop = FALSE], split$id)
  sums <- function(subset) rowSums(weights[, subset, drop = FALSE])
  left <- sums(split$selected)
  right <- sums(split$other)
  if (any(left <= 0 | right <= 0)) .density_stop("A retained Dirichlet group has no representable mass.")
  total <- left + right
  weights[, split$selected] <- weights[, split$selected, drop = FALSE] * (total * share / left)
  weights[, split$other] <- weights[, split$other, drop = FALSE] * (total * (1 - share) / right)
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

.allocation_cases <- function(a, axis, key, j, total) {
  gates <- a$mv$switches
  root <- a$priors$tau
  share <- key == "tau2_prop"
  split <- if (!total) .allocation_share(axis, j)
  component <- function(rows, mass, active) {
    if (share) {
      if (!any(active)) return(NULL)
      if (!active[j] || sum(active) == 1L) {
        return(.scalar_case(axis$ids, prior("point", list(as.numeric(active[j]))), rows, mass, FALSE))
      }
      subject <- .allocation_share(axis, j, which(active))
      branch <- .scalar_case(subject$id, subject$law, rows, mass, all(active))
      branch$allocation <- subject
      return(branch)
    }
    on <- if (total) any(active) else active[j]
    part <- if (total && on && !all(active)) .allocation_share(axis, which(active)) else split
    .scalar_case("tau", if (on) root else prior("point", list(0)), rows, mass, on,
                 slope = axis$multiplier, split = part)
  }
  m <- length(axis$alpha)
  if (!length(gates)) {
    if (share) return(list(component(.heterogeneity_event(a), 1, rep(TRUE, m))))
    p <- a$fit$model$inclusion[["tau"]]
    result <- list(component(a$events[, "tau"], p, rep(TRUE, m)))
    if (p < 1) result[[2L]] <- .scalar_case("tau", a$nulls$tau, !a$events[, "tau"], 1 - p,
                                           FALSE, slope = axis$multiplier, split = split)
    return(result)
  }
  groups <- if (share || total) unique(gates) else unname(gates[j])
  if (length(groups) > 12L) .unsupported("A mixture over more than 4096 allocation states")
  probability <- a$fit$model$inclusion[groups]
  cases <- lapply(seq_len(2^length(groups)), function(state) {
    on <- bitwAnd(state - 1L, bitwShiftL(1L, seq_along(groups) - 1L)) != 0L
    rows <- rowSums(sweep(a$events[, groups, drop = FALSE], 2L, on, "!=")) == 0L
    mass <- prod(ifelse(on, probability, 1 - probability))
    component(rows, mass, gates %in% groups[on])
  })
  Filter(Negate(is.null), cases)
}

# In a Cholesky representation the correlation of axes i and j, i > j,
# is affine in the final partial correlation cpc(i,j) when earlier
# partial correlations are held fixed. The same coefficient expression
# used in the fitted covariance supplies its two conditional endpoints.
.cpc_labels <- function(plan) {
  if (!identical(plan$type, "us") || !is.null(plan$cor_id) || nrow(plan$pairs) < 2L) return(character())
  labels <- plan$labels
  cells <- plan$pairs
  off <- cells[, 1L] != cells[, 2L]
  setNames(which(off), paste0("rho(", labels[cells[off, 2L]], ",", labels[cells[off, 1L]], ")"))
}

.cpc_target <- function(a, label, standardized) {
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
  s <- .scalar_case(id, a$priors[[id]], .heterogeneity_event(a), 1)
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
  if (!identical(plan$type, "us") || length(plan$labels) != 2L || is.null(plan$design)) return(character())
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
  state <- .scalar_case("share1", a$priors$share1, eligible, 1)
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

.rotation_probability <- function(state, at) {
  rot <- state$rotation
  if (at <= -1 || at >= 1) {
    return(list(density = 0, below = as.numeric(at >= 1), above = as.numeric(at <= -1), atom = 0))
  }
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

.scalar_catalog <- function(a) {
  plan <- a$mv$structure
  p <- length(plan$labels)
  blocks <- names(a$mv$blocks)
  allocated <- is.null(a$mv$component_plan) || !is.null(.allocation_axis(a))
  labels <- character()
  if (!is.null(a$component_scale)) {
    for (root in a$component_scale$roots) {
      labels <- c(labels, root$id, paste0("log_", root$id, "_intercept"))
    }
    return(c(labels, intersect(c("PET","PEESE"), a$bias$kind)))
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
      labels <- c(labels, paste0("tau(", plan$labels, ")"), paste0("tau2(", plan$labels, ")"))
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
    labels <- c(labels, paste0("tau2_prop(", plan$labels, ")"),
                paste0("tau_mult(", plan$labels, ")"), paste0("tau2_mult(", plan$labels, ")"))
  }
  if (!is.null(a$scale)) labels <- c(labels, "log_tau_intercept", "exp(intercept)", "tau")
  if (length(a$mv$switches) && allocated) labels <- c(labels, "tau")
  unique(c(labels, .rotation_labels(a), names(.cpc_labels(plan)), intersect(c("PET", "PEESE"), a$bias$kind)))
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
    state <- .scalar_case(id, law, a$events[, id] == on, if (on) mass else 1 - mass, on)
    if (state$fixed && state$shift == 0) {
      if (logged) next
    } else state$scale_shift <- shift
    branches[[length(branches) + 1L]] <- state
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

.scalar_target <- function(a, label, standardized, component = "auto") {
  # Qualified labels from summaries identify their owning random block.
  if (startsWith(label, "(mu) ")) {
    id <- sub("^\\(mu\\) ([^:]+): .*", "\\1", label)
    label <- sub("^\\(mu\\) [^:]+: ", "", label)
    if (id %in% names(a$mv$blocks) && is.null(a$mv$structure)) {
      label <- sub("\\(intercept\\)$", paste0("(", id, ")"), label)
    }
  }
  if (label == "(log_tau) intercept") label <- "log_tau_intercept"
  if (!is.null(a$component_scale)) {
    root <- .scale_reference(a, label)
    if (!is.null(root) && root$term == "intercept") {
      if (!component %in% c("scale", "auto")) .invalid("Use the scale component for an SD intercept.")
      return(.scale_target(a, root$key, standardized, root))
    }
  }
  if (label %in% c("tau", "tau_total", "tau2", "tau2_total") && length(a$mv$switches) &&
      !is.null(a$mv$component_plan) && is.null(.allocation_axis(a))) {
    .unsupported("The total across gated nested variance splits")
  }
  if (!label %in% .scalar_catalog(a)) return(NULL)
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
  if (key == "rho") return(.cpc_target(a, label, standardized))
  power <- if (key %in% c("tau2", "tau2_total", "tau2_common", "tau2_mult")) 2L else 1L
  branches <- list()
  add <- function(id, law, rows, probability, include = TRUE, slope = 1, shift = 0, split = NULL) {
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
  labels <- if (!is.null(plan)) plan$labels else if (length(blocks)) blocks else c("within", "between")
  j <- if (identical(label, key)) NA_integer_ else match(argument, labels)
  root <- a$priors$tau
  proportion <- NULL
  multiplier <- 1
  axis <- .allocation_axis(a)
  if (component_type == "bias") {
    for (i in seq_along(a$bias$kind)) {
      selected <- a$bias$kind[i] == key
      add(key, if (selected) a$bias$branches[[i]]$law else zero,
          a$draws[, "bias_indicator"] == i, a$bias$prior[i], selected)
    }
  } else if (!is.null(axis)) {
    branches <- .allocation_cases(a, axis, key, j, total)
  } else {
    if (!is.na(j) && !is.null(plan)) {
      if (!standardized && !is.null(plan$design) && !share && !endsWith(key, "_mult")) {
        basis <- .random_basis(plan$design)
        if (any(basis[j, -j] != 0)) {
          .density_stop("This random SD mixes coefficient axes. Use standardized_coefficients = TRUE.", kind = "method")
        }
        multiplier <- abs(basis[j, j])
      }
      if (.mean_variance_anchor(a)) {
        ids <- paste0("share", seq_len(length(labels) - 1L))
        alpha <- vapply(a$priors[ids], function(law) law$parameters$alpha, 0)
        alpha <- c(alpha, a$priors[[ids[length(ids)]]]$parameters$beta)
        proportion <- .allocation_share(list(ids = ids, alpha = alpha, order = seq_along(labels)), j)
        multiplier <- multiplier * sqrt(length(labels))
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
    weights <- .stick_weights(draws, split$id)
    left <- rowSums(weights[, split$selected, drop = FALSE])
    right <- rowSums(weights[, split$other, drop = FALSE])
    return(left / (left + right))
  }
  u <- draws[, split$id]
  if (split$reverse) 1 - u else u
}

# Work on the SD scale even when reporting a variance. A positive point
# has the same BF on either scale, with a Jacobian on both densities.
.scalar_probability <- function(state, at) {
  if (!is.null(state$rotation)) return(.rotation_probability(state, at))
  if (!is.null(state$correlation)) return(BayesTools::bt_law_probability(state$correlation$marginal, at, 2, -1))
  if (!is.null(state$scale_shift)) return(.scale_probability(state, at))
  if (is.null(state$split)) {
    return(BayesTools::bt_law_probability(state$law, at, state$slope, state$shift))
  }
  split <- state$split
  if (at < 0) return(list(density = 0, below = 0, above = 1, atom = 0))
  if (state$slope == 0) {
    value <- (at / state$shift)^2
    p <- .split_law(split, value)
    p$density <- p$density * 2 * at / state$shift^2
    if (at == 0 && !is.finite(p$density)) {
      shape <- split$law$parameters
      if (split$reverse) shape <- rev(shape)
      p$density <- if (split$law$distribution != "beta" || shape[[1]] < .5) Inf else {
        if (shape[[1]] == .5) 2 / (state$shift * beta(shape[[1]], shape[[2]])) else 0
      }
    }
    return(p)
  }
  # Conditional on U, Y = k * T * sqrt(U). Split at the points where
  # support changes so a truncated SD has exact zero tail contributions.
  law <- state$law
  k <- state$slope
  limits <- if (split$reverse) 1 - c(split$law$upper, split$law$lower) else c(split$law$lower, split$law$upper)
  if (at >= k * law$upper * sqrt(limits[2L]) && is.finite(law$upper)) {
    return(list(density = 0, below = 1, above = 0, atom = 0))
  }
  if (at == 0 && limits[1L] == 0 && split$law$distribution == "beta") {
    shape <- split$law$parameters
    if (split$reverse) shape <- rev(shape)
    if (shape[[1L]] <= .5) return(list(density = Inf, below = 0, above = 1, atom = 0))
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

.scalar_prior <- function(target, threshold, conditional) {
  w <- unname(target$weights[1L])
  y <- threshold / w
  if (isTRUE(target$logged)) y <- exp(y)
  branches <- .scalar_case_set(target, conditional)
  probability <- vapply(branches, function(x) x$probability, 0)
  values <- vapply(branches, function(s) {
    x <- if (target$power == 2L && y >= 0) sqrt(y) else y
    p <- .scalar_probability(s, x)
    if (isTRUE(target$logged)) p$density <- p$density * y
    if (target$power == 2L && y >= 0) {
      if (y == 0 && !s$fixed && p$density > 0) p$density <- Inf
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
    value <- if (s$slope == 0) s$shift else if (!is.null(s$allocation)) {
      .split_values(s$allocation, a$draws[rows, , drop = FALSE])
    } else s$shift + s$slope * a$draws[rows, s$id]
    if (!is.null(s$split)) value <- value * sqrt(.split_values(s$split, a$draws[rows, , drop = FALSE]))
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
