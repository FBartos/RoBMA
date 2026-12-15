.level_selector <- function(name, level, labels) {
  parts <- trimws(strsplit(level, ",", fixed = TRUE)[[1L]])
  if (length(parts) > 1L && all(grepl("=", parts, fixed = TRUE))) {
    keys <- trimws(sub("=.*$", "", parts))
    axes <- strsplit(name, ":", fixed = TRUE)[[1L]]
    if (anyDuplicated(keys) || !all(keys %in% axes)) .invalid("Use one selector for each requested factor.")
    values <- trimws(sub("^[^=]*=", "", parts))
    level <- paste(values[match(intersect(axes, keys), keys)], collapse = ",")
  }
  selected <- paste0(name, "[", level, "]")
  if (sum(labels == selected) != 1L) .invalid(paste("Unknown or ambiguous level", selected))
  selected
}

.operand <- function(object, label, standardized, component) {
  a <- .inference_context(object)
  if (inherits(object, "scalar_posterior")) {
    if (!identical(label, a$parameter)) .invalid("The named parameter does not match the scalar posterior.")
    branch <- .scalar_case(label, a$law, rep(TRUE, nrow(a$draws)), 1)
    return(list(weights = setNames(1, label), gate = label, term = label, component = "draws",
                cases = list(branch), power = 1L, offset = 0))
  }
  if (startsWith(label, "(mu) ") && !grepl(": (tau|rho)", label)) {
    if (!component %in% c("auto", "location", "mods")) .invalid("A location label needs the location component.")
    label <- sub("^\\(mu\\) ", "", label)
    component <- "mods"
  } else if (startsWith(label, "(log_tau) ")) {
    if (!component %in% c("auto", "scale")) .invalid("A scale label needs the scale component.")
    label <- paste0("log_tau_", sub("^\\(log_tau\\) ", "", label))
    component <- "scale"
  }
  if (!inherits(object, "marginal_means.brma")) {
    scalar <- .scalar_target(a, label, standardized, component)
    if (!is.null(scalar)) return(scalar)
  }
  id <- .random_id(a, label)
  if (!is.null(id)) {
    target <- .target(object, label, standardized, component = component)
    target$weights <- .contrast_row(target$weights, 1L)
    target$offset <- 0
    return(target)
  }
  if (grepl("\\{[1-9][0-9]*\\}$", label) && !inherits(object, "marginal_means.brma")) {
    name <- sub("\\{.*$", "", label)
    target <- .target(object, name, standardized, component = component)
    design <- if (!is.null(target$design)) target$design else if (target$component == "scale") a$scale else a$design
    rows <- which(design$terms == target$term)
    position <- as.numeric(sub("^.*\\{([0-9]+)\\}$", "\\1", label))
    if (position > length(rows)) .invalid("Contrast coordinate is outside the declared term.")
    index <- rows[position]
    basis <- if (standardized) {
      m <- diag(length(design$ids))
      dimnames(m) <- list(design$ids, design$ids)
      m
    } else bt_basis(design)
    target$weights <- .contrast_row(basis, index)[colnames(target$weights)]
    target$offset <- 0
    return(target)
  }
  level <- grepl("^[^][]+\\[[^][]+\\]$", label)
  name <- if (level) sub("\\[.*$", "", label) else label
  target <- .target(object, name, standardized, component = component, keep_reference = level)
  map <- target$weights
  if (level) {
    level_name <- sub("^[^[]+\\[([^]]+)\\]$", "\\1", label)
    matcher <- .level_selector(target$term, sub("^dif: ", "", level_name), rownames(map))
    target$weights <- .contrast_row(map, matcher)
  } else {
    if (nrow(map) != 1L) .invalid("Use a named factor level.")
    target$weights <- .contrast_row(map, 1L)
  }
  target$dynamic <- target$dynamic[names(target$dynamic) %in% names(target$weights)[target$weights != 0]]
  target$offset <- 0
  target
}

# Accumulate the coefficient vector separately for each reported term.
# Centering can make an interaction contribute to a slope without making
# the interaction's gate part of the hypothesis on that slope.
.affine_scale <- function(x, multiple) {
  x$weights <- x$weights * multiple
  x$parts <- lapply(x$parts, function(w) w * multiple)
  x$offset <- x$offset * multiple
  x
}

# Drop only arithmetic cancellation at the precision of the operands.
# An isolated small coefficient remains a contributor on its own scale.
.add_coordinates <- function(x, y) {
  z <- x + y
  cancel <- sign(x) != sign(y) & abs(z) <= 4 * .Machine$double.eps * pmax(abs(x), abs(y))
  z[cancel] <- 0
  z
}

.affine_sum <- function(a, b) {
  if (!length(a$weights)) {
    b$offset <- b$offset + a$offset
    return(b)
  }
  if (!length(b$weights)) {
    a$offset <- a$offset + b$offset
    return(a)
  }
  if (!identical(names(a$weights), names(b$weights))) .invalid("These targets use different coordinate systems.")
  a$offset <- a$offset + b$offset
  if (!length(a$parts) || !length(b$parts)) {
    # Marginal levels use inclusion of the final projected coefficients.
    a$dynamic <- c(a$dynamic, b$dynamic)
    a$weights <- .add_coordinates(a$weights, b$weights)
    return(a)
  }
  for (key in names(b$parts)) {
    old <- a$parts[[key]]
    a$parts[[key]] <- if (is.null(old)) b$parts[[key]] else .add_coordinates(old, b$parts[[key]])
  }
  a$weights <- Reduce(.add_coordinates, a$parts)
  used <- names(a$parts)[vapply(a$parts, function(w) any(w != 0), logical(1))]
  a$gate <- if (length(used) == 1L) used else NULL
  a
}

# Parse the expression but never evaluate it in R. Only affine arithmetic
# and literal scalar references can become target coordinates.
.affine <- function(text, object, standardized, component) {
  label <- function(name) {
    item <- .operand(object, name, standardized, component)
    if (!is.null(item$gate)) item$parts <- setNames(list(item$weights), item$gate)
    item
  }
  text <- trimws(text)
  context <- .inference_context(object)
  if (!is.null(context$component_scale) && !is.null(.scale_reference(context, text))) return(label(text))
  if (grepl("^\\((mu|log_tau)\\) ", text)) return(label(text))
  if (.component_coordinate(context$mv, text) %in% .scalar_catalog(context) || !is.null(.random_id(context, text))) return(label(text))
  tryCatch(BayesTools::bt_affine(text, label, .affine_scale, .affine_sum,
    calls=c("tau","tau2","tau2_prop","tau_mult","tau2_mult","rho","rho_total")),
    BayesTools_hypothesis_statement = function(e) {
      # Only convert syntax failures from the shared parser. A condition
      # raised by the domain resolver already identifies the target error.
      if (inherits(e, "bt_error")) .invalid(conditionMessage(e))
      stop(e)
    })
}

.project_target <- function(a, target, conditional) {
  if (!is.null(target$cases)) return(.scalar_projection(a, target, conditional))
  w <- target$weights
  result <- bt_project(a$fit, matrix(w, nrow = 1L, dimnames = list(NULL, names(w))),
                       conditional = conditional, event = target$gate)
  if (!is.null(target$defined) && !all(target$defined)) {
    keep <- target$defined[result$event]
    if (!any(keep)) .density_stop("No defined conditional correlation rows.", kind = "method")
    result$event <- result$event & target$defined
    result$atom <- result$atom[keep, , drop = FALSE]
    result$values <- result$values[keep, , drop = FALSE]
  }
  result
}

.prior_at <- function(a, target, threshold, conditional, need = "all") {
  if (!is.null(target$cases)) return(.scalar_prior(target, threshold, conditional, need = need))
  BayesTools::bt_linear_probability(a$fit$model, target$weights, threshold, conditional, target$gate)
}

# Partition probabilities for a single atomic prior component (point mass or
# pure continuous law) at sorted canonical boundaries b_1 < ... < b_m.
# Computing cell differences inside each component before applying mixture
# weights prevents an unrelated structural atom from wiping out small adjacent
# continuous probabilities in IEEE-754 arithmetic.
.cells_from_component <- function(bel_v, abv_v, atm_v) {
  m_b <- length(bel_v)
  mass <- numeric(2L * m_b + 1L)
  mass[1L] <- bel_v[1L]
  for (i in seq_len(m_b)) {
    mass[2L * i] <- atm_v[i]
    if (i < m_b) {
      left_diff <- bel_v[i + 1L] - (bel_v[i] + atm_v[i])
      right_diff <- abv_v[i] - (abv_v[i + 1L] + atm_v[i + 1L])
      cell <- if (abv_v[i] < bel_v[i + 1L]) right_diff else left_diff
      mass[2L * i + 1L] <- max(0, cell)
    }
  }
  mass[2L * m_b + 1L] <- abv_v[m_b]
  mass
}

.linear_fold_aliases <- function(model, weights) {
  if (!length(model$aliases)) return(weights)
  for (key in intersect(names(weights), names(model$aliases))) {
    owner <- model$aliases[[key]]
    if (owner %in% names(weights)) {
      weights[[owner]] <- weights[[owner]] + weights[[key]]
      weights[[key]] <- 0
    } else {
      names(weights)[match(key, names(weights))] <- owner
    }
  }
  weights
}

.linear_convolve_pair_prob <- function(laws, w, at) {
  span <- vapply(laws, function(law) diff(BayesTools::bt_quantile(law, c(0.1, 0.9))), 0)
  large <- which.max(abs(w) * span)
  small <- 3L - large
  selected <- laws[[large]]
  mixture <- laws[[small]]
  breaks <- (at - w[large] * c(selected$lower, selected$upper)) / w[small]
  if (any(is.nan(breaks))) return(NULL)
  cuts <- sort(unique(c(0, 1, BayesTools::bt_cdf(mixture, breaks))))
  moment <- function(key) {
    f <- function(u) {
      y <- at - w[small] * BayesTools::bt_quantile(mixture, u)
      BayesTools::bt_law_probability(selected, y, w[large])[[key]]
    }
    sum(vapply(seq_len(length(cuts) - 1L), function(i) {
      tryCatch(
        stats::integrate(f, cuts[i], cuts[i + 1L], rel.tol = 1e-7, abs.tol = 0)$value,
        error = function(e) stats::integrate(f, cuts[i], cuts[i + 1L], rel.tol = 1e-7, abs.tol = 1e-12)$value
      )
    }, 0))
  }
  tryCatch(list(below = moment("below"), above = moment("above"), atom = 0), error = function(e) NULL)
}

.prior_partition_masses <- function(a, target, boundaries, pivot, conditional) {
  m_b <- length(boundaries)
  if (m_b == 0L) return(1)
  thr <- boundaries * pivot
  mass <- numeric(2L * m_b + 1L)

  if (!is.null(target$cases)) {
    branches <- .scalar_case_set(target, conditional)
    expand_scalar <- function(s) {
      if (inherits(s$law, "bt_mixture") && is.null(s$exchange) && is.null(s$rotation) &&
          is.null(s$correlation) && is.null(s$scale_shift)) {
        parts <- lapply(seq_along(s$law$laws), function(k) {
          sub <- s
          sub$law <- s$law$laws[[k]]
          sub$probability <- s$probability * s$law$probability[k]
          if (sub$law$distribution == "point") {
            sub$shift <- sub$shift + sub$slope * sub$law$lower
            sub$slope <- 0
            if (sub$slope == 0 && sub$shift == 0) sub$split <- NULL
            sub$fixed <- sub$slope == 0 && is.null(sub$split)
          }
          expand_scalar(sub)
        })
        return(unlist(parts, recursive = FALSE))
      }
      if (!is.null(s$scale_shift) && nrow(s$scale_shift$prior) > 1L) {
        mix <- s$scale_shift$prior
        return(lapply(seq_len(nrow(mix)), function(k) {
          sub <- s
          sub$scale_shift$prior <- mix[k, , drop = FALSE]
          sub$scale_shift$prior$probability <- 1
          sub$probability <- s$probability * mix$probability[k]
          sub
        }))
      }
      list(s)
    }
    branches <- unlist(lapply(branches, expand_scalar), recursive = FALSE)
    probs <- vapply(branches, function(x) x$probability, 0)
    wt_vec <- probs / sum(probs)
    w <- unname(target$weights[1L])
    same_sign <- (pivot * w) > 0
    y_vec <- thr / w
    if (isTRUE(target$logged)) y_vec <- exp(y_vec)
    x_vec <- if (target$power == 2L) ifelse(y_vec >= 0, sqrt(pmax(0, y_vec)), y_vec) else y_vec
    for (k in seq_along(branches)) {
      s <- branches[[k]]
      bel_v <- abv_v <- atm_v <- numeric(m_b)
      for (i in seq_len(m_b)) {
        p <- .scalar_probability(s, x_vec[i], need = "probability")
        bel_v[i] <- if (same_sign) p$below else p$above
        abv_v[i] <- if (same_sign) p$above else p$below
        atm_v[i] <- p$atom
      }
      mass <- mass + wt_vec[k] * .cells_from_component(bel_v, abv_v, atm_v)
    }
    return(mass)
  }

  model <- a$fit$model
  event <- target$gate
  if (length(event) == 1L && event %in% names(model$aliases)) {
    event <- unname(model$groups[[model$aliases[[event]]]])
  }
  weights <- .linear_fold_aliases(model, target$weights)
  if (any(!is.finite(weights))) {
    BayesTools::bt_linear_probability(model, target$weights, thr[1L], conditional, target$gate)
  }
  weights <- weights[weights != 0]
  if (!length(weights)) {
    BayesTools::bt_linear_probability(model, target$weights, thr[1L], conditional, target$gate)
  }
  groups <- model$groups[names(weights)]
  active <- unique(unname(groups))
  gated <- intersect(active, names(model$gates))
  if (length(gated) > 14L || (!is.null(event) && (length(event) != 1L || !event %in% active))) {
    BayesTools::bt_linear_probability(model, target$weights, thr[1L], conditional, target$gate)
  }
  components <- seq_len(2^length(gated))
  open <- matrix(TRUE, length(components), length(active), dimnames = list(NULL, active))
  state_prob <- rep(1, nrow(open))
  for (i in seq_along(gated)) {
    key <- gated[i]
    open[, key] <- bitwAnd(components - 1L, bitwShiftL(1L, i - 1L)) != 0L
    p_inc <- model$inclusion[[key]]
    state_prob <- state_prob * ifelse(open[, key], p_inc, 1 - p_inc)
  }
  ids_w <- names(weights)
  keys_w <- unname(model$groups[ids_w])
  variable <- vapply(ids_w, function(id) {
    if (id %in% model$structured$ids) return(!model$structured$atom[[id]])
    !identical(model$priors[[id]]$distribution, "point")
  }, logical(1))
  contributors <- unique(keys_w[variable | keys_w %in% names(model$gates)])
  keep <- if (!conditional || (is.null(event) && !length(contributors))) {
    rep(TRUE, nrow(open))
  } else if (is.null(event)) {
    rowSums(open[, contributors, drop = FALSE]) > 0
  } else open[, event]
  if (!any(keep)) {
    BayesTools::bt_linear_probability(model, target$weights, thr[1L], conditional, target$gate)
  }
  open <- open[keep, , drop = FALSE]
  state_prob <- state_prob[keep] / sum(state_prob[keep])
  chart <- BayesTools::bt_linear_coordinates(model, weights)
  w <- chart$weights
  ids <- names(w)
  pos_pivot <- pivot > 0

  for (j in seq_len(nrow(open))) {
    on <- open[j, chart$groups[ids]]
    laws <- lapply(seq_along(w), function(k) {
      if (on[k]) chart$priors[[ids[k]]] else chart$nulls[[ids[k]]]
    })
    cases <- BayesTools::bt_components(laws)
    for (case in cases) {
      wt <- state_prob[j] * case$probability
      if (wt <= 0) next
      c_laws <- case$laws
      if (any(vapply(c_laws, inherits, logical(1), "structured_law"))) {
        BayesTools::bt_linear_probability(model, target$weights, thr[1L], conditional, target$gate)
      }
      fixed <- vapply(c_laws, function(law) identical(law$distribution, "point"), logical(1))
      offset <- sum(w[fixed] * vapply(c_laws[fixed], function(law) law$parameters$location, numeric(1)))
      if (all(fixed)) {
        bel_x <- as.numeric(offset < thr)
        abv_x <- as.numeric(offset > thr)
        atm_x <- as.numeric(offset == thr)
        bel_v <- if (pos_pivot) bel_x else abv_x
        abv_v <- if (pos_pivot) abv_x else bel_x
        mass <- mass + wt * .cells_from_component(bel_v, abv_v, atm_x)
        next
      }
      rem_laws <- c_laws[!fixed]
      rem_active <- w[!fixed]
      keys <- names(rem_active)
      owners <- chart$scale_ids[keys]
      is_null <- !on[!fixed]
      owners[is_null] <- chart$null_scale_ids[keys[is_null]]
      gaussian <- vapply(rem_laws, function(law) identical(law$distribution, "normal") &&
        law$lower == -Inf && law$upper == Inf, logical(1))
      owners[gaussian] <- "gaussian"
      for (owner in unique(owners[!is.na(owners)])) {
        group <- which(owners == owner)
        if (length(group) == 1L) next
        index <- group[1L]
        if (owner == "gaussian") {
          mu <- vapply(rem_laws[group], function(law) law$parameters$mean, 0)
          sd <- vapply(rem_laws[group], function(law) law$parameters$sd, 0)
          reduced <- BayesTools::prior("normal", list(sum(rem_active[group] * mu),
                                                      sqrt(sum((rem_active[group] * sd)^2))))
        } else {
          sd <- vapply(rem_laws[group], function(law) law$parameters$scale, 0)
          reduced <- BayesTools::prior("t", list(0, sqrt(sum((rem_active[group] * sd)^2)),
                                                 rem_laws[[index]]$parameters$df))
        }
        rem_laws[[index]] <- reduced
        rem_active[index] <- 1
        rem_active[group[-1L]] <- 0
      }
      rem_laws <- rem_laws[rem_active != 0]
      rem_active <- rem_active[rem_active != 0]
      if (length(rem_laws) == 1L) {
        p <- BayesTools::bt_law_probability(rem_laws[[1L]], thr, unname(rem_active), offset)
        bel_v <- if (pos_pivot) p$below else p$above
        abv_v <- if (pos_pivot) p$above else p$below
        mass <- mass + wt * .cells_from_component(bel_v, abv_v, p$atom)
      } else if (length(rem_laws) == 2L) {
        bel_v <- abv_v <- atm_v <- numeric(m_b)
        for (i in seq_len(m_b)) {
          p <- .linear_convolve_pair_prob(rem_laws, rem_active, thr[i] - offset)
          if (is.null(p)) {
            BayesTools::bt_linear_probability(model, target$weights, thr[i], conditional, target$gate)
          }
          bel_v[i] <- if (pos_pivot) p$below else p$above
          abv_v[i] <- if (pos_pivot) p$above else p$below
          atm_v[i] <- p$atom
        }
        mass <- mass + wt * .cells_from_component(bel_v, abv_v, atm_v)
      } else {
        BayesTools::bt_linear_probability(model, target$weights, thr[1L], conditional, target$gate)
      }
    }
  }
  mass
}

.point_evidence <- function(a, target, threshold, conditional, method, control, label) {
  prior <- .prior_at(a, target, threshold, conditional, need = "density")
  if (prior$atom > 0) {
    stop(errorCondition("A point mass at this null precludes a Savage-Dickey comparison. Resolve inclusion first.",
      class = c("BayesTools_point_mass_at_null", "BayesTools_linear_target_unavailable", "BayesTools_hypothesis_ordinate",
                "BayesTools_hypothesis_unavailable"), call = NULL))
  }
  if (is.infinite(prior$density)) {
    stop(errorCondition("A point test needs a finite prior ordinate. Test a positive SD or an interval.",
      class = c("BayesTools_infinite_ordinate", "BayesTools_hypothesis_ordinate", "BayesTools_hypothesis_unavailable"), call = NULL))
  }
  if (!is.finite(prior$density) || prior$density <= 0) {
    stop(errorCondition("The prior density must be finite and positive at this point.",
      class = c("BayesTools_zero_ordinate", "BayesTools_hypothesis_ordinate", "BayesTools_hypothesis_unavailable"),
      call = NULL))
  }
  z <- .project_target(a, target, conditional)
  active <- !as.logical(z$atom)
  requested <- threshold
  jacobian <- 1
  variance_zero <- FALSE
  if (is.null(target$cases)) {
    x <- as.numeric(z$values)[active]
  } else {
    x <- z$raw[active]
    multiplier <- unname(target$weights[1L])
    threshold <- threshold / multiplier
    jacobian <- abs(multiplier)
    if (isTRUE(target$logged)) {
      threshold <- exp(threshold)
      jacobian <- jacobian / threshold
    }
    if (target$power == 2L) {
      if (threshold == 0) {
        variance_zero <- TRUE
        x <- x^2
      } else {
        threshold <- sqrt(threshold)
        jacobian <- jacobian * 2 * threshold
      }
    }
  }
  if (!length(x)) .density_stop("No continuous draws under the requested event.")
  diagnostics <- NULL
  if (method %in% c("qCMDE", "IWMDE")) {
    estimate <- .ordinate_result(a, target, z, threshold, method, control, label,
                                 variance_scale = variance_zero)
    density <- estimate$density
    diagnostics <- estimate$diagnostics
  } else {
    if (length(x) < 2L || !is.finite(stats::sd(x)) || stats::sd(x) == 0) {
      .density_stop("Continuous density estimation requires varying draws.")
    }
    if (method == "normal") {
      density <- mean(active) * stats::dnorm(threshold, mean(x), stats::sd(x))
    } else {
      bounds <- if (!is.null(target$cases)) .scalar_bounds(z) else {
        BayesTools::bt_continuous_support(a$fit$model, target$weights, conditional, target$gate)
      }
      if (variance_zero) bounds <- pmax(0, bounds)^2
      bw <- stats::bw.nrd0(x)
      density <- BayesTools::bt_reflect_kde(x, threshold, bounds = bounds, bw = bw) *
        (length(x) / length(z$values))
    }
    if (!is.finite(density) || density <= 0) .density_stop("The posterior density is unavailable at the point.")
  }
  if (jacobian <= 0) .density_stop("The point transformation is singular.", kind = "method")
  density <- density / jacobian
  if (!is.null(diagnostics)) {
    diagnostics$requested_value <- requested
    diagnostics$ordinate <- density
    diagnostics$log_ordinate <- log(density)
  }
  list(log_bf = log(prior$density) - log(density), prior_density = prior$density,
       posterior_density = density, diagnostics = diagnostics, event = z$event,
       contributors = z$contributors[[1L]])
}

# Partition a scalar axis at the distinct thresholds. The open intervals
# and individual endpoints are separate cells, so complements and unions
# preserve spikes instead of assigning all boundary mass to one side.
.region_expression <- function(object, lhs, standardized, conditional, method, control, component, parameter) {
  parts <- list()
  visit <- function(text) {
    text <- trimws(text)
    for (symbol in c("\\|", "&")) {
      pieces <- BayesTools::bt_tokens(text, symbol, outside = TRUE)
      if (length(pieces$op)) {
        if (any(!nzchar(pieces$terms))) .hypothesis_invalid("Use one & or | between two regions.")
        return(list(op = pieces$op[1L], children = lapply(pieces$terms, visit)))
      }
    }
    if (startsWith(text, "!")) return(list(op = "!", children = list(visit(substring(text, 2L)))))
    if (startsWith(text, "(") && endsWith(text, ")") &&
        !length(BayesTools::bt_tokens(text, "[<>=]", outside = TRUE)$op)) {
      return(visit(substr(text, 2L, nchar(text) - 1L)))
    }
    if (grepl("[&|]", text)) .hypothesis_invalid("Use parentheses around complete region expressions.")
    leaf <- .test_piece(object, text, standardized, conditional, method, control, component, parameter, leaf = TRUE)
    if (leaf$kind != "region") .hypothesis_invalid("Combine inequalities and intervals in logical regions.")
    parts[[length(parts) + 1L]] <<- leaf
    list(index = length(parts))
  }
  tree <- visit(lhs)
  ref <- parts[[1L]]
  for (part in parts) {
    if (!identical(part$direction, ref$direction) || !setequal(part$groups, ref$groups) ||
        !identical(part$event, ref$event)) .hypothesis_invalid("Logical regions need one scalar target and inclusion event.")
  }
  boundaries <- sort(unique(unlist(lapply(parts, function(p) p$range[is.finite(p$range)]))))
  a <- .inference_context(object)
  mass <- .prior_partition_masses(a, ref$target, boundaries, ref$pivot, conditional)
  cells <- seq_along(mass)
  evaluate <- function(node, sample) {
    if (!is.null(node$index)) {
      part <- parts[[node$index]]
      if (sample) return(part$indicator)
      lower <- 2L * match(part$range[1L], boundaries, nomatch = 0L)
      upper <- 2L * match(part$range[2L], boundaries, nomatch = length(boundaries) + 1L)
      return((cells > lower | (part$inclusive[1L] & cells == lower)) &
             (cells < upper | (part$inclusive[2L] & cells == upper)))
    }
    children <- lapply(node$children, evaluate, sample = sample)
    switch(node$op, "!" = !children[[1L]], "&" = Reduce("&", children), "|" = Reduce("|", children))
  }
  selected <- evaluate(tree, FALSE)
  ref$label <- lhs
  ref$complement <- paste0("!(", lhs, ")")
  ref$indicator <- evaluate(tree, TRUE)
  ref$p <- sum(mass[selected])
  ref$p_comp <- sum(mass[!selected])
  ref$q <- mean(ref$indicator)
  if (!is.finite(ref$p) || ref$p <= 0 || ref$p > 1 || ref$q <= 0) {
    .invalid("The region needs positive prior and sampled posterior support.")
  }
  ref$score <- log(ref$q) - log(ref$p)
  ref$logical <- TRUE
  ref
}

.test_piece <- function(object, lhs, standardized, conditional, method, control, component, parameter,
                        leaf = FALSE) {
  if (!leaf && (length(BayesTools::bt_tokens(lhs, "[&|]")$op) || startsWith(lhs, "!") ||
      (startsWith(lhs, "(") && endsWith(lhs, ")") && !length(BayesTools::bt_tokens(lhs, "[<>=]", TRUE)$op)))) {
    return(.region_expression(object, lhs, standardized, conditional, method, control, component, parameter))
  }
  a <- .inference_context(object)
  if (identical(lhs, "unconstrained")) return(list(label = lhs, score = 0, kind = "full", p = 1, q = 1))
  inequality <- "(<=|>=|==|!=|=|<|>)"
  parsed <- BayesTools::bt_tokens(lhs, inequality)
  op <- parsed$op
  terms <- parsed$terms
  if (!length(op) || length(op) > 2L || length(terms) != length(op) + 1L || any(!nzchar(terms))) {
    .invalid("Use a point, direction or interval comparison.")
  }
  parse_side <- function(x) {
    .affine(x, object, standardized, component)
  }
  if (length(op) == 2L) {
    target <- parse_side(terms[2L])
    lower <- parse_side(terms[1L])
    upper <- parse_side(terms[3L])
    if (length(lower$weights) || length(upper$weights) || !all(op %in% c("<", "<=")) ||
        lower$offset >= upper$offset) .invalid("Specify an increasing interval with numeric endpoints.")
    label <- terms[2L]
    bounds <- c(lower$offset, upper$offset) - target$offset
  } else {
    target <- parse_side(terms[1L])
    right <- parse_side(terms[2L])
    label <- terms[1L]
    if (!length(target$weights) && length(right$weights)) label <- terms[2L]
    target <- .affine_sum(target, .affine_scale(right, -1))
    bounds <- -target$offset
  }
  if (length(target$dynamic)) {
    target$dynamic <- target$dynamic[names(target$dynamic) %in% names(target$weights)[target$weights != 0]]
    .require_affine(target)
  }
  if (!length(target$weights) || !any(target$weights != 0)) {
    stop(errorCondition("The statement must test a nonconstant target.",
                        class = c("BayesTools_linear_target_unavailable", "BayesTools_hypothesis_unavailable"), call = NULL))
  }
  if (!is.null(parameter) && !identical(parameter, target$term)) .invalid("The hypothesis does not refer to the selected parameter.")
  point <- op[1L] %in% c("=", "==", "!=")
  if (leaf && point) .hypothesis_invalid("Use inequalities or intervals in a logical region.")
  kind <- if (point) "point" else "region"
  if (point) {
    range <- rep(bounds, 2L)
    inclusive <- c(TRUE, TRUE)
  } else if (length(op) == 2L) {
    range <- bounds
    inclusive <- op == "<="
  } else {
    lower <- startsWith(op, ">")
    range <- if (lower) c(bounds, Inf) else c(-Inf, bounds)
    inclusive <- rep(endsWith(op, "="), 2L)
  }
  # Express the set on a canonical axis before comparing several statements.
  pivot <- unname(target$weights[which.max(abs(target$weights))])
  range <- range / pivot
  if (pivot < 0) {
    range <- rev(range)
    inclusive <- rev(inclusive)
  }
  groups <- if (!is.null(target$gate)) target$gate else {
    unique(unname(a$fit$model$groups[names(target$weights)[target$weights != 0]]))
  }
  piece <- list(label = lhs, kind = kind, parameter = label, component = target$component,
                direction = target$weights / pivot, groups = groups,
                range = range, inclusive = inclusive)
  if (leaf) {
    piece$pivot <- pivot
    piece$target <- target
  }
  if (point) {
    result <- .point_evidence(a, target, bounds, conditional, method, control, label)
    if (is.null(target$gate)) piece$groups <- result$contributors
    piece$event <- result$event
    piece$score <- -result$log_bf
    piece$diagnostics <- result$diagnostics
    piece$prior_density <- result$prior_density
    piece$posterior_density <- result$posterior_density
    piece$method <- method
    piece$label <- paste(terms[1L], "=", terms[2L])
    piece$complement <- paste(terms[1L], "!=", terms[2L])
    piece$negated <- op[1L] == "!="
  } else {
    z <- .project_target(a, target, conditional)
    x <- as.numeric(z$values)
    if (length(op) == 2L) {
      if (!leaf) {
        mass <- .prior_partition_masses(a, target, range, pivot, conditional)
        sel <- c(FALSE, inclusive[1L], TRUE, inclusive[2L], FALSE)
        p <- sum(mass[sel])
        p_comp <- sum(mass[!sel])
      } else {
        p <- NA_real_
        p_comp <- NA_real_
      }
      inside <- (x > bounds[1L] | op[1L] == "<=" & x == bounds[1L]) &
                (x < bounds[2L] | op[2L] == "<=" & x == bounds[2L])
      other <- paste0("not (", lhs, ")")
    } else {
      if (!leaf) {
        prior <- .prior_at(a, target, bounds, conditional, need = "probability")
        p <- if (startsWith(op, ">")) prior$above else prior$below
        p_comp <- if (startsWith(op, ">")) prior$below else prior$above
        if (endsWith(op, "=")) p <- p + prior$atom else p_comp <- p_comp + prior$atom
      } else {
        p <- NA_real_
        p_comp <- NA_real_
      }
      inside <- switch(op, ">" = x > bounds, ">=" = x >= bounds,
                           "<" = x < bounds, "<=" = x <= bounds)
      inverse <- switch(op, ">" = "<=", ">=" = "<", "<" = ">=", "<=" = ">")
      other <- paste(terms[1L], inverse, terms[2L])
    }
    q <- mean(inside)
    piece$indicator <- inside
    piece$chain <- a$chain
    if (!leaf && (!is.finite(p) || p <= 0 || p > 1 || q <= 0)) {
      .invalid("The region needs positive prior and sampled posterior support.")
    }
    if (is.null(target$gate)) piece$groups <- z$contributors[[1L]]
    piece$event <- z$event
    if (!leaf) piece$score <- log(q) - log(p)
    piece$method <- "region"
    piece$p <- p
    piece$p_comp <- p_comp
    piece$q <- q
    piece$complement <- other
  }
  piece
}

.hypothesis_invalid <- function(message) {
  stop(errorCondition(message, class = "BayesTools_hypothesis_statement", call = NULL))
}

.test_partition <- function(pieces, pairwise) {
  ref <- pieces[[1L]]
  for (i in seq_along(pieces)) {
    a <- pieces[[i]]
    if (a$kind == "full" || isTRUE(a$negated) || isTRUE(a$logical)) .hypothesis_invalid("Use disjoint points and regions.")
    if (!identical(a$direction, ref$direction) || !setequal(a$groups, ref$groups)) {
      .hypothesis_invalid("Compare hypotheses on the same target and inclusion event.")
    }
    for (j in seq_len(i - 1L)) {
      b <- pieces[[j]]
      separated <- function(left, right) {
        left$range[2L] < right$range[1L] ||
          (left$range[2L] == right$range[1L] && !(left$inclusive[2L] && right$inclusive[1L]))
      }
      if (!separated(a,b) && !separated(b,a)) .hypothesis_invalid("The specified hypotheses overlap.")
    }
  }
  score <- vapply(pieces, function(x) x$score, numeric(1L))
  contrasts <- lapply(seq_along(pieces), function(i) {
    others <- score[-i]
    peak <- max(others)
    mass <- exp(others - peak)
    .test_ratio(pieces[[i]], list(kind = "others", label = "others", members = pieces[-i],
                                 weights = mass / sum(mass), score = peak + log(mean(mass))))
  })
  pairs <- list()
  if (pairwise) {
    for (i in seq_along(pieces)) {
      for (j in which(seq_along(pieces) > i)) {
        pairs[[length(pairs) + 1L]] <- .test_ratio(pieces[[i]], pieces[[j]])
      }
    }
  }
  list(tests = contrasts, pairs = pairs)
}

# Influence values for region probabilities use each posterior indicator
# on the common retained population. Combining them before computing the
# variance retains their covariance, including overlapping regions.
.evidence_error_pct <- function(left, right) {
  parts <- list(left, right)
  weights <- c(1, -1)
  if (right$kind == "others") {
    parts <- c(list(left), right$members)
    weights <- c(1, -right$weights)
  }
  score <- NULL
  chain <- NULL
  error <- 0
  for (j in seq_along(parts)) {
    part <- parts[[j]]
    if (part$kind == "point") {
      if (is.null(part$diagnostics)) return(NA_real_)
      # Point estimates lack paired influence scores. Add their weighted
      # standard errors as a bound without assuming independence.
      error <- error + abs(weights[j]) * part$diagnostics$relative_mcse
    } else if (!is.null(part$indicator)) {
      if (is.null(score)) {
        score <- numeric(length(part$event))
        chain <- part$chain
      }
      keep <- part$event
      if (length(keep) != length(score) || !identical(chain, part$chain) ||
          sum(keep) != length(part$indicator)) {
        .hypothesis_invalid("The region scores need aligned posterior draws.")
      }
      # Linearize log P(region | event) on the original timeline. Rows
      # outside the event have zero influence, preserving distances and lags.
      score[keep] <- score[keep] + weights[j] * (part$indicator / part$q - 1) / mean(keep)
    }
  }
  if (!is.null(score)) error <- error + BayesTools::bt_mean_mcse(score, chain)
  100 * error
}

.test_ratio <- function(left, right) {
  if (left$kind == "full" && right$kind == "full") .hypothesis_invalid("Both sides are unconstrained.")
  if (left$kind != "full" && !right$kind %in% c("full", "others") &&
      (!identical(left$direction, right$direction) || !setequal(left$groups, right$groups))) {
    .hypothesis_invalid("Compare the same target and inclusion event.")
  }
  target <- if (left$kind == "full") right else left
  members <- if (right$kind == "others") right$members else list(right)
  parts <- c(list(left), members)
  points <- Filter(function(part) part$kind == "point", parts)
  point <- if (length(points)) points[[1L]] else right
  diagnostics <- do.call(rbind, unname(lapply(points, function(part) part$diagnostics)))
  notes <- unique(diagnostics$warnings[nzchar(diagnostics$warnings)])
  list(log_bf = left$score - right$score, parameter = target$parameter, component = target$component,
       method = if (point$kind == "point") {
         indirect <- !left$kind %in% c("full", "others") && !right$kind %in% c("full", "others")
         paste0(if (indirect) "transitive ", "Savage-Dickey (", point$method, ")")
       } else if ("unconstrained" %in% c(left$label, right$label)) "encompassing prior" else "prior-posterior odds",
       error = .evidence_error_pct(left, right),
       groups = target$groups, event = target$event, alternative = left$label, null = right$label,
       prior_prob_alt = left[["p"]], posterior_prob_alt = left[["q"]],
       prior_prob_null = right[["p"]], posterior_prob_null = right[["q"]],
       prior_density = point$prior_density, posterior_density = point$posterior_density,
       warning = if (length(notes)) paste(notes, collapse = " / ") else NA_character_,
       diagnostics = diagnostics)
}

# Expand a whole factor through the same level selectors as an explicit
# comparison. A structural reference row cannot support a point density,
# but that does not remove any estimable sibling from the output.
.factor_hypotheses <- function(object, statement, standardized, component) {
  if (inherits(object, "scalar_posterior")) return(NULL)
  a <- .analysis(object)
  terms <- unique(c(a$design$terms, a$scale$terms))
  factors <- union(names(a$design$levels), names(a$scale$levels))
  if (!length(factors)) return(NULL)
  terms <- terms[vapply(strsplit(terms, ":", fixed = TRUE), function(x) any(x %in% factors), logical(1))]
  sides <- BayesTools::bt_tokens(statement, "\\s+vs\\s+")$terms
  operands <- lapply(sides, function(x) BayesTools::bt_tokens(x, "(<=|>=|==|!=|=|<|>)"))
  bare <- unique(unlist(lapply(operands, function(x) x$terms), use.names = FALSE))
  clean <- gsub("__xXx__", ":", sub("^(mu_|scale:|log_tau_)", "", bare), fixed = TRUE)
  which_term <- which(clean %in% terms)
  if (length(which_term) != 1L) return(NULL)
  name <- bare[which_term]
  requested <- .target(object, name, standardized, component = component, keep_reference = TRUE)
  labels <- rownames(requested$weights)
  if (!length(labels)) return(NULL)
  replacement <- sub("^[^[]+", name, labels)
  values <- vapply(replacement, function(label) {
    comparisons <- vapply(operands, function(part) {
      tokens <- part$terms
      tokens[tokens == name] <- label
      left <- paste(c(rbind(tokens[-length(tokens)], part$op)), collapse = " ")
      trimws(paste(left, tokens[length(tokens)]))
    }, "")
    paste(comparisons, collapse = " vs ")
  }, "", USE.NAMES = FALSE)
  setNames(values, replacement)
}

.inference_context <- function(object) {
  if (inherits(object, "scalar_posterior")) return(object)
  .analysis(object)
}

.test_statement <- function(object, statement, standardized, conditional, method, control,
                            component, parameter, pairwise) {
  parts <- BayesTools::bt_tokens(statement, "\\s+vs\\s+")$terms
  if (length(parts) == 2L && grepl("!=", parts[1L], fixed = TRUE) &&
      identical(gsub("\\s", "", sub("!=", "=", parts[1L], fixed = TRUE)), gsub("\\s", "", parts[2L]))) {
    parts <- parts[2L]
  }
  pieces <- lapply(parts, function(x) {
    .test_piece(object, x, standardized, conditional, method, control, component, parameter)
  })
  if (length(pieces) > 2L) return(.test_partition(pieces, pairwise))
  first <- pieces[[1L]]
  if (length(pieces) == 1L) {
    if (first$kind == "full") .hypothesis_invalid("Supply a point or region.")
    if (first$kind == "point") {
      test <- .test_ratio(list(kind = "full", score = 0, label = first$complement), first)
    } else {
      p_comp <- if (!is.null(first$p_comp)) first$p_comp else 1 - first$p
      if (!is.finite(p_comp) || p_comp <= 0 || first$q >= 1) {
        .invalid("The complement needs positive prior and posterior support.")
      }
      other <- list(kind = "full", label = first$complement, score = log1p(-first$q) - log(p_comp),
                    p = p_comp, q = 1 - first$q, indicator = !first$indicator,
                    event = first$event, chain = first$chain)
      test <- .test_ratio(first, other)
    }
  } else {
    for (i in seq_along(pieces)) {
      if (isTRUE(pieces[[i]]$negated)) pieces[[i]] <- list(kind = "full", score = 0, label = parts[i])
    }
    test <- .test_ratio(pieces[[1L]], pieces[[2L]])
  }
  list(tests = list(test), pairs = list())
}

.hypothesis_table <- function(object, statements, standardized, conditional, logBF, BF01, method,
                              control, component, parameter, densities, probabilities, methods, pairwise) {
  .inference_context(object)
  .flag(standardized, "standardized_coefficients")
  .flag(conditional, "conditional")
  .flag(logBF, "logBF")
  .flag(BF01, "BF01")
  .flag(densities, "include_densities")
  .flag(probabilities, "include_probabilities")
  .flag(methods, "include_method")
  .flag(pairwise, "include_pairwise")
  if (!is.character(statements) || !length(statements) || anyNA(statements) || any(!nzchar(statements))) {
    .invalid("Use one or more hypothesis strings.")
  }
  if (!is.character(component) || length(component) != 1L || !component %in% c("auto", "mods", "location", "scale", "random", "bias")) {
    .unsupported("This hypothesis component")
  }
  method <- .density_method(method)
  control <- .density_controls(method, control)
  run <- function(statement) {
    .test_statement(object, statement, standardized, conditional, method, control, component, parameter, pairwise)
  }
  batches <- list()
  for (statement in statements) {
    levels <- .factor_hypotheses(object, statement, standardized, component)
    if (is.null(levels)) {
      batches[[length(batches) + 1L]] <- run(statement)
    } else for (j in seq_along(levels)) {
      missing <- function(e) {
        row <- list(parameter = names(levels)[j], component = component, warning = conditionMessage(e),
                    alternative = levels[[j]], null = NA_character_, log_bf = NA_real_, method = "unavailable")
        list(tests = list(row), pairs = list())
      }
      batches[[length(batches) + 1L]] <- tryCatch(run(levels[[j]]),
        BayesTools_linear_target_unavailable = missing, BayesTools_hypothesis_ordinate = missing)
    }
  }
  format_rows <- function(tests) {
    .format_tests(tests, conditional, logBF, BF01, densities, probabilities, methods)
  }
  main <- format_rows(do.call(c, unname(lapply(batches, "[[", "tests"))))
  pairs <- do.call(c, unname(lapply(batches, "[[", "pairs")))
  if (length(pairs)) attr(main, "pairwise") <- format_rows(pairs)
  main
}

.format_tests <- function(tests, conditional, logBF, BF01, densities, probabilities, methods) {
  column <- function(id, fallback = NA_real_) {
    vapply(tests, function(result) if (is.null(result[[id]])) fallback else result[[id]],
           fallback, USE.NAMES = FALSE)
  }
  table <- data.frame(component = column("component", ""), parameter = column("parameter", ""),
                      warning = column("warning", NA_character_), Alternative = column("alternative", ""), Null = column("null", ""))
  log_values <- column("log_bf") * if (BF01) -1 else 1
  label <- paste0(if (logBF) "log_", if (BF01) "BF01" else "BF10")
  table[[label]] <- if (logBF) log_values else exp(log_values)
  table$BF <- table[[label]]
  table$BF_error <- column("error")
  if (densities) {
    table$prior_density <- column("prior_density")
    table$posterior_density <- column("posterior_density")
  }
  if (probabilities) {
    for (field in c("prior_prob_alt", "posterior_prob_alt", "prior_prob_null", "posterior_prob_null")) {
      table[[field]] <- column(field)
    }
  }
  if (methods) table$method <- column("method", "")
  attr(table, "bf_label") <- label
  attr(table, "raw_log_BF") <- column("log_bf")
  attr(table, "raw_BF") <- exp(column("log_bf"))
  attr(table, "density_rows") <- unname(lapply(tests, function(x) x$diagnostics))
  attr(table, "density_diagnostics") <- do.call(rbind, attr(table, "density_rows"))
  if (conditional) {
    attr(table, "footnotes") <- vapply(tests, function(test) {
      if (is.null(test$event)) return("")
      text <- if (length(test$groups) == 1L) "its inclusion" else "inclusion of at least one of the contributing terms"
      sprintf("%s: conditional on %s (posterior probability %.3f).",
              paste(test$groups, collapse = ", "), text, mean(test$event))
    }, "", USE.NAMES = FALSE)
  }
  class(table) <- c("BayesTools_hypothesis_BF","data.frame")
  table
}

# A row may contribute no likelihood-aware ordinate, one point, or both
# sides of a comparison. Preserve that grouping on repeated row indices.
`[.BayesTools_hypothesis_BF` <- function(x, i, j, ..., drop) {
  count <- nargs() - !missing(drop)
  result <- NextMethod("[")
  if (!is.data.frame(result)) return(result)
  rows <- seq_len(nrow(x))
  if (count > 2L && !missing(i)) {
    if (is.character(i)) names(rows) <- rownames(x)
    rows <- unname(rows[i])
  }
  label <- attr(x, "bf_label", exact = TRUE)
  has_bf <- any(c("BF", label) %in% names(result))
  attr(result, "bf_label") <- if (has_bf) label
  for (field in c("raw_BF", "raw_log_BF")) {
    attr(result, field) <- if (has_bf) attr(x, field, exact = TRUE)[rows]
  }
  records <- attr(x, "density_rows", exact = TRUE)[rows]
  attr(result, "density_rows") <- records
  attr(result, "density_diagnostics") <- do.call(rbind, records)
  attr(result, "footnotes") <- attr(x, "footnotes", exact = TRUE)[rows]
  if (!identical(rows, seq_len(nrow(x)))) attr(result, "pairwise") <- NULL
  result
}

as.data.frame.BayesTools_hypothesis_BF <- function(x, row.names = NULL, optional = FALSE, ...) {
  .no_dots(...)
  # Preserve the short BF selector on the hypothesis object. A plain frame
  # exports only the oriented column and includes requested pairwise rows.
  frame <- function(table, component) {
    n <- nrow(table)
    columns <- unclass(table)
    attributes(columns) <- list(names = names(columns))
    label <- attr(table, "bf_label", exact = TRUE)
    if ("BF" %in% names(columns) && length(label) && !label %in% names(columns)) {
      names(columns)[names(columns) == "BF"] <- label
    } else columns[["BF"]] <- NULL
    names(columns) <- sub("^log_BF", "logBF", names(columns))
    if ("component" %in% names(columns)) columns$component <- rep(component, n)
    as.data.frame(columns, optional = optional, stringsAsFactors = FALSE)
  }
  out <- frame(x, "hypothesis")
  pairwise <- attr(x, "pairwise", exact = TRUE)
  if (!is.null(pairwise)) out <- rbind(out, frame(pairwise, "hypothesis/pairwise"))
  rownames(out) <- row.names
  out
}

hypothesis <- function(object, ...) UseMethod("hypothesis")
hypothesis.default <- function(object, hypothesis, ...) {
  .scalar_hypothesis(object, hypothesis, ...)
}

.scalar_hypothesis <- function(object, hypothesis, prior = NULL, parameter = NULL,
                               logBF = FALSE, BF01 = FALSE, seed = NULL, density_method = "KDE",
                               include_densities = FALSE, include_probabilities = FALSE,
                               include_method = FALSE, include_pairwise = FALSE, ...) {
  .no_dots(...)
  if (is.matrix(object) && ncol(object) == 1L) {
    if (is.null(parameter)) parameter <- colnames(object)
    object <- as.numeric(object)
  }
  if (!is.numeric(object) || !is.null(dim(object)) || length(object) < 2L || any(!is.finite(object)) ||
      !inherits(prior, "bt_law") || inherits(prior, "structured_law")) {
    .invalid("Supply numeric scalar posterior draws and a declared scalar prior.")
  }
  if (!is.character(parameter) || length(parameter) != 1L || is.na(parameter) || !nzchar(parameter)) {
    .invalid("Name the scalar posterior using parameter.")
  }
  if (any(object < prior$lower | object > prior$upper)) .invalid("Posterior draws are outside the declared prior support.")
  method <- .density_method(density_method)
  if (!method %in% c("KDE", "normal")) .density_stop("Likelihood-aware density estimation needs a fitted model.", kind = "method")
  target <- structure(list(draws = matrix(object, ncol = 1L, dimnames = list(NULL, parameter)),
                           parameter = parameter, law = prior), class = "scalar_posterior")
  .hypothesis_table(target, hypothesis, FALSE, FALSE, logBF, BF01, method, NULL, "auto", parameter,
                    include_densities, include_probabilities, include_method, include_pairwise)
}
bf_hypothesis <- function(object, ...) hypothesis(object, ...)
BF_hypothesis <- function(object, ...) hypothesis(object, ...)

hypothesis.brma <- function(object, hypothesis, component = "auto", standardized_coefficients = FALSE,
                            conditional = TRUE, logBF = FALSE, BF01 = FALSE, seed = NULL,
                            density_method = "qCMDE", density_control = NULL, n_samples = 10000,
                            include_densities = FALSE, include_probabilities = FALSE, include_method = FALSE,
                            include_pairwise = FALSE, ...) {
  .no_dots(...)
  if (!.positive(n_samples) || n_samples < 2 || n_samples != floor(n_samples) || n_samples > .Machine$integer.max) {
    .invalid("Use a whole number of at least two for 'n_samples'.")
  }
  if (!is.null(seed) && (!is.numeric(seed) || length(seed)!=1L || !is.finite(seed) ||
                        seed<0 || seed!=floor(seed) || seed>.Machine$integer.max)) {
    .invalid("Supply a nonnegative integer for 'seed'.")
  }
  .hypothesis_table(object, hypothesis, standardized_coefficients, conditional, logBF, BF01,
                    density_method, density_control, component, NULL, include_densities,
                    include_probabilities, include_method, include_pairwise)
}

hypothesis.marginal_means.brma <- function(object, hypothesis, parameter = NULL, conditional = TRUE,
                                             logBF = FALSE, BF01 = FALSE, seed = NULL, density_method = NULL,
                                             density_control = NULL, include_densities = FALSE,
                                             include_probabilities = FALSE, include_method = FALSE,
                                             include_pairwise = FALSE, ...) {
  .inference_context(object)
  .no_dots(...)
  if (is.null(density_method)) {
    density_method <- object$density_method
    if (is.null(density_control)) density_control <- object$density_control
  }
  .hypothesis_table(object, hypothesis, FALSE, conditional, logBF, BF01, density_method,
                    density_control, "mods", parameter, include_densities, include_probabilities,
                    include_method, include_pairwise)
}

hypothesis_quantities <- function(object, ...) UseMethod("hypothesis_quantities")
hypothesis_quantities.brma <- function(object, transform_scaled = NULL, ...) {
  a <- .inference_context(object)
  .no_dots(...)
  if (is.null(transform_scaled)) transform_scaled <- TRUE
  standardized <- !.flag(transform_scaled, "transform_scaled")
  nonlinear <- !standardized && !is.null(a$scale) && any(bt_basis(a$scale)[1L, -1L] != 0)
  random <- intersect(c("rho", a$mv$structure$cor_id), names(a$fit$model$priors))
  if (!standardized) random <- random[!vapply(random, function(id) .transformed_correlation(a, id), logical(1))]
  component_ids <- unlist(lapply(a$component_scale$roots, function(root) {
    unique(sub("\\[[0-9]+\\]$", "", root$ids))
  }), use.names = FALSE)
  terms <- unique(c(a$design$terms, if (!nonlinear && is.null(a$component_scale)) "tau", random, component_ids,
                    if (length(setdiff(a$scale$terms, "intercept"))) {
    paste0("log_tau_", setdiff(unique(a$scale$terms), "intercept"))
  }))
  result <- lapply(terms, function(term) {
    alias <- if (term == "intercept") {
      if (a$has_mods) "intercept" else "mu"
    } else term
    scale <- startsWith(term, "log_tau_")
    target <- .target(object, term, standardized, component = if (scale) "scale" else if (term %in% random) "random" else "mods")
    design <- if (!is.null(target$design)) target$design else if (scale) a$scale else a$design
    factors <- intersect(strsplit(target$term, ":", fixed = TRUE)[[1L]], names(design$levels))
    bracket <- length(factors) > 0L
    methods <- c("KDE", "normal", "qCMDE", if (identical(a$family, "normal")) "IWMDE")
    map <- target$weights
    available <- vapply(seq_len(nrow(map)), function(i) {
      w <- .contrast_row(map, i)
      if (any(names(w)[w != 0] %in% names(target$dynamic))) return(FALSE)
      tryCatch({
        law <- BayesTools::bt_linear_probability(a$fit$model, w, 0, TRUE, target$gate)
        bounds <- BayesTools::bt_continuous_support(a$fit$model, w, TRUE, target$gate)
        all(!is.na(bounds)) && law$atom == 0
      }, error = function(e) FALSE)
    }, logical(1))
    point <- any(available) && (is.null(target$defined) || any(target$defined))
    names <- paste(methods, collapse = ", ")
    data.frame(alias = alias, parameter = if (term %in% c("tau", random)) term else {
      if (term == "intercept" && !a$has_mods) "mu" else paste0(design$prefix, "_", gsub(":", "__xXx__", target$term))
    }, component = target$component, term = target$term, bracket = bracket, point_test = point,
    direction_test = point, contrast_test = if (bracket) point else NA,
    point_test_methods = if (point) names else "",
    contrast_test_methods = if (!bracket) NA_character_ else if (point) names else "",
    reason = if (point && !all(available)) {
      paste("Only available levels:", paste(rownames(map)[available], collapse = ", "))
    } else if (point) "" else if (!is.null(target$defined) && !any(target$defined)) {
      "The correlation is undefined in every retained state."
    } else "No supported atom-free conditional law.")
  })
  extra <- setdiff(.scalar_catalog(a), terms)
  for (name in extra) {
    t <- tryCatch(.scalar_target(a, name, standardized), RoBMA_density_method_unavailable = function(e) NULL,
                  BayesTools_linear_target_unavailable = function(e) NULL)
    if (is.null(t)) next
    cont <- any(vapply(t$cases, function(s) {
      s$include && (!s$fixed || any(s$scale_shift$prior$sd > 0))
    }, logical(1)))
    methods <- c("KDE", "normal", "qCMDE", if (identical(a$family, "normal")) "IWMDE")
    nested_nonbeta <- any(vapply(t$cases, function(s) {
      length(s$additional) > 0L && is.null(.extract_beta_shapes(c(list(s$split, s$secondary), s$additional)))
    }, logical(1)))
    if (any(vapply(t$cases, function(s) !is.null(s$exchange), logical(1)))) {
      methods <- c("KDE","normal")
    }
    point <- cont && !nested_nonbeta
    selector <- if (t$component == "random" && grepl(": ", name, fixed = TRUE)) paste0("(mu) ", name) else name
    result[[length(result) + 1L]] <- data.frame(alias = name, parameter = selector, component = t$component,
      term = name, bracket = FALSE, point_test = point, direction_test = cont, contrast_test = NA,
      point_test_methods = if (point) paste(methods, collapse = ", ") else "",
      contrast_test_methods = NA_character_, reason = if (nested_nonbeta) "Only regions are available for this nested variance allocation." else if (cont) "" else "The quantity is fixed.")
  }
  do.call(rbind, result)
}
