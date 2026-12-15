# Density requests use one scalar chart per active row. The line direction
# satisfies t(v) = 1 for the requested linear functional t. Conditional draws
# hold the complementary coordinate beta - v * t(beta) fixed.
.density_method <- function(method) {
  choices <- c("KDE", "normal", "qCMDE", "IWMDE")
  if (!is.character(method) || length(method) != 1L || is.na(method) ||
      !tolower(method) %in% tolower(choices)) .invalid("Unknown density method.")
  choices[match(tolower(method), tolower(choices))]
}

.density_controls <- function(method, control) {
  if (method %in% c("KDE", "normal")) {
    if (length(control)) .invalid("Density controls require qCMDE or IWMDE.")
    return(NULL)
  }
  integration_control <- NULL
  if (is.list(control) && "integration_control" %in% names(control)) {
    ic <- control$integration_control
    control$integration_control <- NULL
    if (!is.null(ic)) {
      if (!is.list(ic) || !length(ic) || is.null(names(ic)) || anyDuplicated(names(ic)) ||
          !all(names(ic) %in% names(formals(set_selection_likelihood_control)))) {
        .invalid("Use integration_control from set_selection_likelihood_control().")
      }
      integration_control <- do.call(set_selection_likelihood_control, ic)
    }
  }
  out <- BayesTools::bt_density_control(method, control)
  out$integration_control <- integration_control
  out
}

.density_stop <- function(message, diagnostic = NULL, kind = "ordinate") {
  classes <- switch(kind,
    ordinate = c("RoBMA_density_ordinate_error", "BayesTools_hypothesis_unavailable"),
    plot = "RoBMA_density_plot_error",
    method = c("RoBMA_density_method_unavailable", "BayesTools_hypothesis_method",
               "BayesTools_hypothesis_unavailable"),
    diagnostics = "RoBMA_density_diagnostics_unavailable")
  stop(errorCondition(message, class = c(classes, "RoBMA_density_error"),
                      diagnostics = diagnostic, call = NULL))
}

.density_check_family <- function(a, method) {
  if (method == "IWMDE" && !identical(a$family, "normal")) {
    stop(errorCondition("IWMDE is unavailable for GLMMs. Use qCMDE.",
      class = c("RoBMA_density_method_glmm", "RoBMA_density_method_unavailable",
                "BayesTools_hypothesis_method", "RoBMA_density_error"), call = NULL))
  }
}

# A moderator may supply the common random-effect SD. The graph samples
# its primitive once. A replacement must update both views of the same
# coordinate before evaluating the joint likelihood, and neither view
# may be used as an importance-weight nuisance predictor.
.shared_sd_axes <- function(a, ids) {
  source <- a$mv$shared_sd
  if (is.null(source)) return(NULL)
  aliases <- c(source, "tau")
  changed <- intersect(aliases, ids)
  if (!length(changed)) return(NULL)
  if (length(changed) != 1L) {
    .density_stop("The SD and its source refer to the same coefficient. Combine their weights first.", kind = "method")
  }
  c(changed, setdiff(aliases, changed))
}

.shared_sd_likelihood <- function(a, draws, axes, ordered = NULL) {
  draws[, axes[2L]] <- draws[, axes[1L]]
  for (unit in ordered) {
    shares <- if (is.null(unit$fixed)) draws[, unit$shares, drop = FALSE] else {
      matrix(unit$fixed, nrow(draws), length(unit$ids), byrow = TRUE)
    }
    draws[, unit$ids] <- draws[, unit$total] * shares
  }
  .joint_log_lik(a, draws)
}

.split_oriented_law <- function(split) {
  law <- split$law
  if (!isTRUE(split$reverse)) return(list(law = law, flip = FALSE))
  if (identical(law$distribution, "beta")) {
    return(list(
      law = prior("beta", list(law$parameters$beta, law$parameters$alpha),
                  list(1 - law$upper, 1 - law$lower)),
      flip = FALSE
    ))
  }
  list(law = law, flip = TRUE)
}

.split_cdf <- function(split, u) {
  spec <- .split_oriented_law(split)
  if (!spec$flip) {
    val <- BayesTools::bt_cdf(spec$law, pmin(spec$law$upper, pmax(spec$law$lower, u)))
  } else {
    u_raw <- pmin(spec$law$upper, pmax(spec$law$lower, 1 - u))
    val <- 1 - BayesTools::bt_cdf(spec$law, u_raw)
  }
  pmin(1, pmax(0, val))
}

.split_quantile <- function(split, q) {
  q <- pmin(1, pmax(0, q))
  spec <- .split_oriented_law(split)
  if (!spec$flip) {
    u <- BayesTools::bt_quantile(spec$law, q)
  } else {
    u <- 1 - BayesTools::bt_quantile(spec$law, 1 - q)
  }
  limits <- if (isTRUE(split$reverse)) 1 - c(split$law$upper, split$law$lower) else c(split$law$lower, split$law$upper)
  pmin(limits[2L], pmax(limits[1L], u))
}

.split_log_density_combined <- function(split, value, total, variance_scale = FALSE) {
  law <- split$law
  rev_flag <- isTRUE(split$reverse)
  limits <- if (rev_flag) 1 - c(law$upper, law$lower) else c(law$lower, law$upper)
  p <- if (variance_scale) value / total else (value / total)^2
  out <- rep(-Inf, length(value))
  in_dom <- is.finite(p) & p >= limits[1L] & p <= limits[2L] & value >= 0
  if (!any(in_dom)) return(out)
  if (identical(law$distribution, "beta")) {
    a <- if (rev_flag) law$parameters$beta else law$parameters$alpha
    b <- if (rev_flag) law$parameters$alpha else law$parameters$beta
    x0 <- 0.5 * (law$lower + law$upper)
    log_c <- BayesTools::bt_log_density(law, x0) -
      (law$parameters$alpha - 1) * log(x0) - (law$parameters$beta - 1) * log1p(-x0)
    if (variance_scale) {
      u <- p[in_dom]
      t1 <- if (abs(a - 1) <= 1e-12) rep(0, length(u)) else ifelse(u == 0, if (a > 1) -Inf else Inf, (a - 1) * log(u))
      t2 <- if (abs(b - 1) <= 1e-12) rep(0, length(u)) else ifelse(u == 1, if (b > 1) -Inf else Inf, (b - 1) * log1p(-u))
      out[in_dom] <- log_c + t1 + t2 - log(total[in_dom])
    } else {
      r <- value[in_dom] / total[in_dom]
      t1 <- if (abs(2 * a - 1) <= 1e-12) rep(0, length(r)) else ifelse(r == 0, if (2 * a > 1) -Inf else Inf, (2 * a - 1) * log(r))
      t2 <- if (abs(b - 1) <= 1e-12) rep(0, length(r)) else ifelse(r == 1, if (b > 1) -Inf else Inf, (b - 1) * log1p(-r^2))
      out[in_dom] <- log_c + log(2 / total[in_dom]) + t1 + t2
    }
    return(out)
  }
  if (identical(law$distribution, "gamma") && !rev_flag) {
    a <- law$parameters$shape
    rate <- law$parameters$rate
    x0 <- 0.5 * (law$lower + law$upper)
    log_c <- BayesTools::bt_log_density(law, x0) - (a - 1) * log(x0) + rate * x0
    if (variance_scale) {
      u <- p[in_dom]
      t1 <- if (abs(a - 1) <= 1e-12) rep(0, length(u)) else ifelse(u == 0, if (a > 1) -Inf else Inf, (a - 1) * log(u))
      out[in_dom] <- log_c + t1 - rate * u - log(total[in_dom])
    } else {
      r <- value[in_dom] / total[in_dom]
      t1 <- if (abs(2 * a - 1) <= 1e-12) rep(0, length(r)) else ifelse(r == 0, if (2 * a > 1) -Inf else Inf, (2 * a - 1) * log(r))
      out[in_dom] <- log_c + log(2 / total[in_dom]) + t1 - rate * (r^2)
    }
    return(out)
  }
  if (variance_scale) {
    out[in_dom] <- log(.split_law(split, p[in_dom])$density) - log(total[in_dom])
  } else {
    out[in_dom] <- log(.split_law(split, p[in_dom])$density) + log(2 * value[in_dom] / total[in_dom]^2)
  }
  out
}

# Choose which split coordinate (1..length(splits), or 0 for the root) should
# serve as the conditional replacement coordinate for qCMDE/IWMDE. When testing
# at zero, pick the factor that supplies the unique leading exponent = 1 so the
# conditional ordinate captures the exact marginal limit.
.select_varying_split <- function(s, at, variance_scale) {
  splits <- Filter(Negate(is.null), c(list(s$split, s$secondary), s$additional))
  if (!length(splits)) return(0L)
  at_zero <- !is.null(at) && length(at) == 1L && isTRUE(at == 0)
  if (s$slope == 0) {
    if (at_zero && length(splits) > 1L) {
      exps <- vapply(splits, function(sp) {
        ord <- .split_zero_asymptotic(sp)$order
        if (variance_scale) ord else 2 * ord
      }, 0)
      hit <- which(abs(exps - 1) <= 1e-12)
      if (length(hit) == 1L && all(exps[-hit] > 1)) return(hit)
    }
    return(1L)
  }
  if (at_zero && is.null(s$correlation) && is.null(s$scale_shift) && is.null(s$rotation)) {
    a_T <- if (s$shift == 0) .law_zero_order(s$law) else {
      r0 <- -s$shift / s$slope
      if (r0 < s$law$lower || r0 > s$law$upper) Inf
      else if (is.finite(BayesTools::bt_log_density(s$law, r0))) 1 else Inf
    }
    root_exp <- if (variance_scale) a_T / 2 else a_T
    sp_exps <- vapply(splits, function(sp) {
      ord <- .split_zero_asymptotic(sp)$order
      if (variance_scale) ord else 2 * ord
    }, 0)
    hit <- which(abs(sp_exps - 1) <= 1e-12)
    if (length(hit) == 1L && root_exp > 1 && all(sp_exps[-hit] > 1)) return(hit)
  }
  0L
}

# Condition on all nuisance draws, including allocations shared across
# coefficients. A fixed SD with a random share is sampled through the
# allocation. When evaluating a finite zero-endpoint ordinate driven by a share,
# vary that share while retaining the root and other shares. Otherwise vary the
# SD, retaining the realized shares.
.scalar_plan <- function(a, projection, rows, method, variance_scale = FALSE, at = NULL) {
  if (any(vapply(projection$branches, function(s) !is.null(s$exchange), logical(1)))) {
    .density_stop("A projected correlation has no single conditional coordinate. Use 'density_method = \"KDE\"'.",
                  kind = "method")
  }
  draws <- a$draws[rows, , drop = FALSE]
  n <- length(rows)
  index <- projection$index[rows]
  x <- projection$raw[!as.logical(projection$atom)]
  branches <- projection$branches
  active <- branches[unique(index)]
  if (all(vapply(active, function(s) s$fixed && !is.null(s$scale_shift), logical(1)))) {
    # With a positive fixed intercept the entire moving coordinate is
    # the affine log-SD shift. Normalize it directly on the log scale.
    plan <- .ordinate_plan(a, active[[1L]]$scale_shift$weights, rows, method)
    intercept <- log(vapply(branches, function(s) s$shift, 0)[index])
    plan$inverse <- function(i, at) {
      use <- at > 0
      jac <- rep(-Inf, length(at))
      jac[use] <- -log(at[use])
      list(value = -jac - intercept[i], log_jacobian = jac)
    }
    plan$display <- x
    return(plan)
  }
  inverse <- NULL
  if (length(branches) == 1L && !is.null(branches[[1L]]$rotation)) {
    rot <- branches[[1L]]$rotation
    r <- rot$shift + rot$slope * draws[, rot$id]
    x <- if (is.null(branches[[1L]]$allocation)) draws[, branches[[1L]]$id] else {
      .split_values(branches[[1L]]$allocation, draws)
    }
    if (.condition_on_share(rot)) {
      # Condition on the monotone branch in addition to the retained
      # variance share. Each restricted kernel is normalized separately.
      t <- rot$c * sqrt((1 - x) / x)
      increasing <- 1 + t * r >= 0
      alternative <- projection
      alternative$branches <- list(.scalar_case(rot$id, rot$law, rep(TRUE, n), 1,
                                               slope = rot$slope, shift = rot$shift))
      alternative$raw <- r
      alternative$atom <- matrix(FALSE, n, 1L)
      plan <- .scalar_plan(a, alternative, rows, method)
      lower <- abs(t) > 1 & (increasing == (t > 0))
      upper <- abs(t) > 1 & !lower
      plan$lower[lower] <- pmax(plan$lower[lower], -1 / t[lower])
      plan$upper[upper] <- pmin(plan$upper[upper], -1 / t[upper])
      plan$inverse <- function(i, at) .correlation_root(at, t[i], increasing[i])
      plan$display <- projection$raw[!as.logical(projection$atom)]
      return(plan)
    }
    inverse <- function(i, at) .rotation_inverse(at, r[i], rot$c)
  }
  lower <- upper <- numeric(n)
  moving <- character()
  shift <- scale <- numeric(n)
  vary_splits <- vector("list", length(branches))
  for (j in unique(index)) {
    s <- branches[[j]]
    use <- index == j
    splits <- Filter(Negate(is.null), c(list(s$split, s$secondary), s$additional))
    v_idx <- .select_varying_split(s, at, variance_scale)
    if (v_idx > 0L) {
      if (!is.null(s$scale_shift)) .density_stop("A fixed scale with stochastic slopes needs a slope-coordinate density. Use KDE.", kind = "method")
      sp <- splits[[v_idx]]
      vary_splits[[j]] <- sp
      id <- sp$id
      other <- if (s$slope == 0) rep(s$shift, sum(use)) else (s$shift + s$slope * draws[use, s$id])
      for (k in seq_along(splits)) {
        if (k != v_idx) other <- other * sqrt(.split_values(splits[[k]], draws[use, , drop = FALSE]))
      }
      # Normalize in the exact prior-CDF chart q = F_U(U) in [0, 1], where the
      # share prior density is identically 1. This eliminates both lower (a < 1)
      # and upper (b < 1) boundary singularities as well as per-row total scaling.
      shift[use] <- if (variance_scale) other^2 else abs(other)
      lower[use] <- 0
      upper[use] <- 1
      x[use] <- .split_cdf(sp, .split_values(sp, draws[use, , drop = FALSE]))
    } else {
      secondary <- if (is.null(s$secondary)) 1 else {
        sqrt(.split_values(s$secondary, draws[use, , drop = FALSE]))
      }
      for (extra in s$additional) secondary <- secondary * sqrt(.split_values(extra, draws[use, , drop = FALSE]))
      id <- s$id
      shift[use] <- s$shift
      scale[use] <- s$slope
      if (!is.null(s$correlation)) {
        shift[use] <- s$correlation$lower[rows[use]]
        scale[use] <- s$correlation$upper[rows[use]] - shift[use]
      }
      if (!is.null(s$scale_shift)) scale[use] <- scale[use] * s$scale_shift$multiplier[rows[use]]
      if (!is.null(s$split)) {
        scale[use] <- s$slope * sqrt(.split_values(s$split, draws[use, , drop = FALSE]))
      }
      scale[use] <- scale[use] * secondary
      bounds <- sort(s$slope * c(s$law$lower, s$law$upper))
      lo_sd <- shift[use] + bounds[1L] * (scale[use] / s$slope)
      hi_sd <- shift[use] + bounds[2L] * (scale[use] / s$slope)
      if (variance_scale) {
        if (any(lo_sd < 0)) .density_stop("Variance-coordinate evaluation requires nonnegative SD support.", kind = "method")
        lower[use] <- lo_sd^2
        upper[use] <- hi_sd^2
      } else {
        lower[use] <- lo_sd
        upper[use] <- hi_sd
      }
    }
    moving <- c(moving, id)
  }
  if (variance_scale) {
    non_vary <- vapply(index, function(j) is.null(vary_splits[[j]]), logical(1))
    if (any(non_vary)) x[non_vary] <- x[non_vary]^2
  }
  shared <- .shared_sd_axes(a, moving)
  location <- if (is.null(shared)) .location(a)[rows, , drop = FALSE]
  eval_loglik <- function(sel, row_idx) {
    if (!is.null(shared)) return(.shared_sd_likelihood(a, sel, shared))
    eta <- location[row_idx, , drop = FALSE]
    if (any(moving %in% unlist(Filter(is.character, a$model$modifiers), use.names = FALSE))) {
      eta <- BayesTools::bt_contributions(a$model, sel) %*% t(a$design$matrix)
    }
    .conditional_loglik(a, rows[row_idx], eta, .study_scales(a, sel), draws = sel)
  }
  kernel <- function(i, candidate) {
    selected <- draws[i, , drop = FALSE]
    log_density <- numeric(length(i))
    for (j in unique(index[i])) {
      s <- branches[[j]]
      use <- which(index[i] == j)
      value <- candidate[use]
      sp <- vary_splits[[j]]
      if (!is.null(sp)) {
        p <- .split_quantile(sp, value)
        selected <- .replace_share(selected, use, sp, p)
        log_density[use] <- 0
      } else if (variance_scale) {
        multiplier <- scale[i[use]]
        sd_val <- sqrt(pmax(0, value))
        raw <- (sd_val - shift[i[use]]) / multiplier
        if (!is.null(s$allocation)) {
          selected <- .replace_share(selected, use, s$allocation, raw)
        } else selected[use, s$id] <- raw
        ld <- rep(-Inf, length(value))
        pos <- value > 0
        if (any(pos)) {
          ld[pos] <- BayesTools::bt_log_density(s$law, raw[pos]) - log(2 * abs(multiplier[pos]) * sd_val[pos])
        }
        zero_pt <- value == 0
        if (any(zero_pt)) {
          if (all(shift[i[use]][zero_pt] == 0)) {
            fv0 <- vapply(abs(multiplier[zero_pt]), function(m) .law_variance_zero_density(s$law, m), 0)
            ld[zero_pt] <- log(fv0)
          }
        }
        log_density[use] <- ld
      } else {
        multiplier <- scale[i[use]]
        raw <- (value - shift[i[use]]) / multiplier
        if (!is.null(s$allocation)) {
          selected <- .replace_share(selected, use, s$allocation, raw)
        } else selected[use, s$id] <- raw
        log_density[use] <- BayesTools::bt_log_density(s$law, raw) - log(abs(multiplier))
      }
    }
    log_density + eval_loglik(selected, i)
  }
  if (any(vapply(vary_splits, Negate(is.null), logical(1)))) {
    # Evaluate the likelihood directly at the exact requested physical share p_at
    # without round-tripping through q = F_U(p_at) -> F_U^{-1}(q), preventing
    # tail probabilities that round to 1 from snapping interior shares to 1.
    inverse <- function(i, at) {
      val <- at
      ljac <- numeric(length(i))
      lk <- rep(-Inf, length(i))
      for (j in unique(index[i])) {
        use <- which(index[i] == j)
        sp <- vary_splits[[j]]
        if (is.null(sp)) {
          lk[use] <- kernel(i[use], at[use])
          next
        }
        total <- shift[i[use]]
        t_u <- at[use]
        lj <- .split_log_density_combined(sp, t_u, total, variance_scale)
        p_at <- if (variance_scale) t_u / total else (t_u / total)^2
        q_at <- rep(0.5, length(use))
        ok <- is.finite(lj)
        if (any(ok)) {
          q_at[ok] <- .split_cdf(sp, p_at[ok])
          sel <- draws[i[use[ok]], , drop = FALSE]
          sel <- .replace_share(sel, seq_len(sum(ok)), sp, p_at[ok])
          lk[use[ok]] <- eval_loglik(sel, i[use[ok]])
        }
        val[use] <- q_at
        ljac[use] <- lj
      }
      list(value = val, log_jacobian = ljac, log_kernel = lk)
    }
  }
  nuisance <- if (method == "IWMDE") {
    stable <- setdiff(names(a$priors), c(moving, shared))
    draws[, stable, drop = FALSE]
  }
  list(x = x, log_kernel = kernel, gaussian = NULL, lower = lower, upper = upper, nuisance = nuisance,
       inverse = inverse, display = projection$raw[!as.logical(projection$atom)])
}

.ordinate_plan <- function(a, weights, rows, method) {
  .density_check_family(a, method)
  model <- a$fit$model
  chart <- BayesTools::bt_linear_coordinates(model, weights)
  weights <- chart$weights
  ids <- names(weights)
  shared <- .shared_sd_axes(a, ids)
  z <- a$draws[rows, ids, drop = FALSE]
  n <- length(rows)
  x <- drop(z %*% weights)
  active <- a$fit$events[rows, chart$groups[ids], drop = FALSE]
  moving <- matrix(FALSE, n, length(ids))
  laws <- list()
  for (j in seq_along(ids)) {
    for (state in c(TRUE, FALSE)) {
      use <- active[, j] == state
      if (!any(use)) next
      law <- if (state) chart$priors[[ids[j]]] else chart$nulls[[ids[j]]]
      indicator <- a$fit$choices[[ids[j]]][[if (state) "on" else "off"]]
      components <- if (inherits(law,"bt_mixture")) law$laws else list(law)
      selected <- use
      for (k in seq_along(components)) {
        law <- components[[k]]
        if (length(indicator)) use <- selected & indicator[rows]==k
        if (!any(use)) next
        if (inherits(law, "structured_law")) {
          .density_stop("The active shrinkage law requires joint prior integration.", kind = "method")
        }
        if (law$distribution != "point") {
          moving[use, j] <- TRUE
          monitors <- if (state) chart$scale_ids else chart$null_scale_ids
          multiplier <- if (state) chart$multipliers else chart$null_multipliers
          conditional_sd <- if (ids[j] %in% names(monitors)) {
            a$draws[rows, monitors[[ids[j]]]] * multiplier[[ids[j]]]
          }
          laws[[length(laws) + 1L]] <- list(column = j, use = use, law = law, sd = conditional_sd)
        }
      }
    }
  }
  coefficients <- sweep(moving, 2L, weights, "*")
  divisor <- rowSums(coefficients^2)
  if (any(divisor <= 0 | !is.finite(divisor))) .density_stop("Invalid continuous projection.")
  direction <- coefficients / divisor
  left <- rep(-Inf, n)
  right <- rep(Inf, n)
  gradient <- precision <- numeric(n)
  normal <- rep(TRUE, n)
  for (component in laws) {
    use <- component$use
    law <- component$law
    j <- component$column
    v <- direction[use, j]
    from <- z[use, j]
    low <- x[use] + (law$lower - from) / v
    high <- x[use] + (law$upper - from) / v
    left[use] <- pmax(left[use], pmin(low, high))
    right[use] <- pmin(right[use], pmax(low, high))
    if (!is.null(component$sd)) {
      var <- component$sd[use]^2
      gradient[use] <- gradient[use] - from * v / var
      precision[use] <- precision[use] + v^2 / var
    } else if (law$distribution == "normal") {
      p <- law$parameters
      gradient[use] <- gradient[use] + (p$mean - from) * v / p$sd^2
      precision[use] <- precision[use] + (v / p$sd)^2
    } else normal[use] <- FALSE
  }
  # For one moving coordinate the endpoints are fixed exactly, avoiding a
  # tiny numerical displacement of a tested boundary such as tau = 0.
  if (length(ids) == 1L) {
    for (component in laws) {
      bounds <- sort(c(component$law$lower, component$law$upper) * weights[1L])
      left[component$use] <- bounds[1L]
      right[component$use] <- bounds[2L]
    }
  }
  theta <- time <- NULL
  change_tau <- identical(ids, "tau")
  component_slope <- all(ids %in% unlist(lapply(a$component_scale$roots, "[[", "ids"), use.names = FALSE))
  random <- length(ids) == 1L && ids %in% c("rho", a$mv$structure$cor_id)
  ordinary <- setdiff(ids, names(chart$ordered))
  if (!is.null(shared)) {
    # The covariance varies along this chart. The fixed-variance Gaussian
    # shortcut does not apply, even if every moving prior is Normal.
    normal[] <- FALSE
  } else if (all(ordinary %in% a$design$ids)) {
    X <- a$design$matrix
    rate <- direction[, match(ordinary, ids), drop = FALSE]
    for (id in intersect(ordinary, names(model$modifiers))) {
      multiplier <- model$modifiers[[id]]
      if (is.character(multiplier)) multiplier <- a$draws[rows, multiplier]
      k <- match(id, ordinary)
      rate[, k] <- rate[, k] * multiplier
    }
    theta <- rate %*% t(X[, ordinary, drop = FALSE])
    # A total changes every increment in its slice in the retained share
    # proportions. Shared allocation coordinates are never re-sampled.
    for (unit in chart$ordered) {
      shares <- if (is.null(unit$fixed)) a$draws[rows, unit$shares, drop = FALSE] else {
        matrix(unit$fixed, n, length(unit$ids), byrow = TRUE)
      }
      effect <- shares %*% t(X[, unit$ids, drop = FALSE])
      theta <- theta + direction[, match(unit$total, ids)] * effect
    }
  } else if (!change_tau && !is.null(a$scale) && all(ids %in% a$scale$ids)) {
    time <- direction %*% t(a$scale$matrix[, ids, drop = FALSE])
  } else if (!change_tau && !random && !component_slope) {
    .density_stop("Unsupported replacement coordinate.", kind = "method")
  }

  if (is.null(shared)) {
    location <- .location(a)[rows, , drop = FALSE]
    tau <- .tau_draws(a)[rows, , drop = FALSE]
  }
  gaussian <- matrix(NA_real_, n, 2L)
  if (identical(a$family, "normal") && !is.null(theta) && is.null(a$selection)) {
    if (!is.null(a$bias)) {
      mechanism <- a$bias$kind[a$draws[rows, "bias_indicator"]]
      normal <- normal & mechanism != "selection"
    }
    # Complete the square in the focal coordinate using the realized
    # regression slope, response variance and declared prior precision.
    draws <- a$draws[rows, , drop = FALSE]
    mean_y <- .bias_shift(a, draws, .cluster_location(a, draws, location, tau))
    residual <- -sweep(mean_y, 2L, a$y, "-")
    if (is.null(a$V) || .selected(a)) {
      inv <- 1 / sweep(.within(a, draws, tau)^2, 2L, a$se^2, "+")
      if (!is.null(a$weights)) inv <- sweep(inv, 2L, a$weights, "*")
      precision <- precision + rowSums(theta^2 * inv)
      gradient <- gradient + rowSums(residual * theta * inv)
    } else if (!is.null(a$mv$rank_one)) {
      # Solve against the same one-factor covariance as the joint likelihood.
      slope <- t(.rank_one_solve(a$mv$rank_one, t(tau), t(theta)))
      precision <- precision + rowSums(theta * slope)
      gradient <- gradient + rowSums(residual * slope)
    } else {
      # The full response covariance changes by draw. Keep the cross terms
      # by whitening the residual and the replacement slope together.
      for (i in which(normal)) {
        covariance <- a$V + .latent_cov(a, rows[i])
        whitened <- forwardsolve(t(chol(covariance)), cbind(theta[i, ], residual[i, ]))
        precision[i] <- precision[i] + sum(whitened[, 1L]^2)
        gradient[i] <- gradient[i] + sum(whitened[, 1L] * whitened[, 2L])
      }
    }
    gaussian[normal, 1L] <- x[normal] + gradient[normal] / precision[normal]
    gaussian[normal, 2L] <- 1 / sqrt(precision[normal])
  }

  ordinary_likelihood <- function(i, candidate, delta) {
    eta <- location[i, , drop = FALSE]
    scale <- tau[i, , drop = FALSE]
    if (change_tau) {
      if (is.null(a$scale)) {
        scale[] <- candidate / weights[1L]
      } else {
        scale <- scale * (candidate / (weights[1L] * z[i, 1L]))
      }
    } else if (!is.null(time)) {
      scale <- scale * exp(delta * time[i, , drop = FALSE])
    } else if (!random && !component_slope) {
      eta <- eta + delta * theta[i, , drop = FALSE]
    }
    if (any(ids %in% unlist(Filter(is.character, model$modifiers), use.names = FALSE))) {
      changed <- a$draws[rows[i], , drop = FALSE]
      changed[, ids] <- candidate / weights[1L]
      eta <- BayesTools::bt_contributions(model, changed) %*% t(a$design$matrix)
    }
    if (component_slope || random) {
      changed <- a$draws[rows[i], , drop = FALSE]
      changed[, ids] <- z[i, , drop = FALSE] + delta * direction[i, , drop = FALSE]
      if (component_slope) scale <- .study_scales(a, changed)
      .conditional_loglik(a, rows[i], eta, scale, draws = changed)
    } else {
      .conditional_loglik(a, rows[i], eta, scale)
    }
  }

  log_kernel <- function(i, candidate) {
    delta <- candidate - x[i]
    value <- if (is.null(shared)) ordinary_likelihood(i, candidate, delta) else {
      proposed <- a$draws[rows[i], , drop = FALSE]
      proposed[, ids] <- if (length(ids) == 1L) candidate / weights[1L] else {
        z[i, , drop = FALSE] + delta * direction[i, , drop = FALSE]
      }
      .shared_sd_likelihood(a, proposed, shared, chart$ordered)
    }
    for (component in laws) {
      use <- component$use[i]
      if (!any(use)) next
      j <- component$column
      changed <- if (length(ids) == 1L) candidate[use] / weights[1L] else {
        z[i[use], j] + delta[use] * direction[i[use], j]
      }
      increment <- if (is.null(component$sd)) BayesTools::bt_log_density(component$law, changed) else {
        stats::dnorm(changed, 0, component$sd[i[use]], log = TRUE)
      }
      value[use] <- value[use] + increment
    }
    value
  }

  nuisance <- NULL
  if (method == "IWMDE") {
    # Never fit a weight against any column that contains the focal draw.
    # Multi-term residuals may have deficient rank, handled by QR.
    moving_ids <- unlist(lapply(chart$ordered, function(u) u$ids), use.names = FALSE)
    stable <- setdiff(c(names(model$priors), unique(unname(c(chart$scale_ids, chart$null_scale_ids)))), c(ids, moving_ids, shared))
    stable <- intersect(stable, colnames(a$draws))
    nuisance <- a$draws[rows, stable, drop = FALSE]
    if (length(ids) > 1L) nuisance <- cbind(nuisance, (z - x * direction)[, -1L, drop = FALSE])
    if (!is.null(a$bias)) {
      bias <- intersect(c("PET", "PEESE", "bias_indicator"), colnames(a$draws))
      nuisance <- cbind(nuisance, a$draws[rows, bias, drop = FALSE])
    }
  }
  list(x = x, log_kernel = log_kernel, gaussian = gaussian,
       lower = left, upper = right, nuisance = nuisance,
       log_link = !is.null(time) || component_slope)
}

.ordinate_result <- function(a, target, projected, at, method, control, label, plot = FALSE,
                             variance_scale = FALSE) {
  .density_check_family(a, method)
  bt_control <- control
  if (is.list(bt_control) && "integration_control" %in% names(bt_control)) {
    ic <- bt_control$integration_control
    bt_control$integration_control <- NULL
    if (!is.null(ic) && !is.null(a$selection)) {
      a <- as.list.environment(a, all.names = TRUE)
      a$selection$control <- ic
    }
  }
  keep <- projected$event
  active <- !as.numeric(projected$atom)
  rows <- which(keep)[active]
  tag <- if (plot) "plot" else "ordinate"

  # When evaluating a grid that includes a finite share-determined zero endpoint
  # (e.g., qCMDE posterior curves), evaluate zero on its share-quantile chart and
  # interior points on the standard chart, then merge densities and diagnostics.
  split_zero <- length(at) > 1L && any(at == 0) && !is.null(target$cases) && any(vapply(
    projected$branches[unique(projected$index[rows])],
    function(s) .select_varying_split(s, 0, variance_scale) != .select_varying_split(s, 1, variance_scale),
    logical(1)
  ))
  if (split_zero) {
    zero_idx <- which(at == 0)
    pos_idx <- which(at != 0)
    run_part <- function(at_sub) {
      plan_sub <- .scalar_plan(a, projected, rows, method, variance_scale = variance_scale, at = at_sub)
      out_sub <- BayesTools::bt_ordinate(
        x = plan_sub$x, at = at_sub, log_kernel = plan_sub$log_kernel,
        lower = plan_sub$lower, upper = plan_sub$upper, gaussian = plan_sub$gaussian, nuisance = plan_sub$nuisance,
        ids = rows, chain = a$chain[rows], method = method, control = bt_control,
        population = list(chain = a$chain[keep], active = active), inverse = plan_sub$inverse,
        normalization_chart = if (isTRUE(plan_sub$log_link)) "logistic" else "tangent"
      )
      list(plan = plan_sub, result = out_sub,
           diagnostic = .density_diagnostics_row(a, method, label, at_sub, bt_control, length(rows), out_sub))
    }
    parts <- tryCatch(list(z = run_part(at[zero_idx]), p = run_part(at[pos_idx])), error = function(e) {
      reason <- conditionMessage(e)
      failure <- .density_diagnostics_row(a, method, label, at[1L], bt_control, length(rows), reason = reason)
      .density_stop(reason, failure, tag)
    })
    values <- numeric(length(at))
    values[zero_idx] <- parts$z$result$values
    values[pos_idx] <- parts$p$result$values
    diagnostic <- rbind(parts$z$diagnostic, parts$p$diagnostic)
    ord <- order(c(zero_idx, pos_idx))
    diagnostic <- diagnostic[ord, , drop = FALSE]
    rownames(diagnostic) <- NULL
    if (plot) {
      display <- if (is.null(parts$p$plan$display)) parts$p$plan$x else parts$p$plan$display
      .density_check_curve(diagnostic, display, a$events[rows, , drop = FALSE])
    } else {
      bad <- diagnostic$status != "ok"
      if (any(bad)) .density_stop(diagnostic$failure_reason[which(bad)[1L]], diagnostic, tag)
      warns <- unique(diagnostic$warnings[nzchar(diagnostic$warnings)])
      if (length(warns)) {
        warning(warningCondition(paste(warns, collapse = " / "), class = c("RoBMA_density_ordinate_warning",
          "RoBMA_density_warning"), call = NULL, diagnostics = diagnostic))
      }
    }
    return(list(density = values, diagnostics = diagnostic))
  }

  result <- tryCatch({
    plan <- if (!is.null(target$cases)) .scalar_plan(a, projected, rows, method, variance_scale = variance_scale, at = at) else {
      .ordinate_plan(a, target$weights, rows, method)
    }
    out <- BayesTools::bt_ordinate(
      x = plan$x, at = at, log_kernel = plan$log_kernel,
      lower = plan$lower, upper = plan$upper, gaussian = plan$gaussian, nuisance = plan$nuisance,
      ids = rows, chain = a$chain[rows], method = method, control = bt_control,
      population = list(chain = a$chain[keep], active = active), inverse = plan$inverse,
      normalization_chart = if (isTRUE(plan$log_link)) "logistic" else "tangent"
    )
    out
  }, error = function(e) {
    reason <- conditionMessage(e)
    failure <- .density_diagnostics_row(a, method, label, at[1L], bt_control, length(rows), reason = reason)
    .density_stop(reason, failure, tag)
  })
  diagnostic <- .density_diagnostics_row(a, method, label, at, bt_control, length(rows), result)
  if (plot) {
    .density_check_curve(diagnostic, if (is.null(plan$display)) plan$x else plan$display,
                         a$events[rows, , drop = FALSE])
  } else {
    if (diagnostic$status != "ok") .density_stop(diagnostic$failure_reason, diagnostic, tag)
    if (nzchar(diagnostic$warnings)) {
      warning(warningCondition(diagnostic$warnings, class = c("RoBMA_density_ordinate_warning",
        "RoBMA_density_warning"), call = NULL, diagnostics = diagnostic))
    }
  }
  list(density = result$values, diagnostics = diagnostic)
}

.density_check_curve <- function(d, x, events) {
  quantiles <- stats::quantile(x, c(.05, .95))
  bulk <- d$evaluation_value >= quantiles[1L] & d$evaluation_value <= quantiles[2L]
  n <- d$evaluated_rows[1L]
  ess_min <- min(50, max(4, .25 * n))
  errors <- d$relative_mcse * d$ordinate / max(d$ordinate)
  sample_errors <- d$sampling_relative_mcse * d$ordinate / max(d$ordinate)
  if (!any(bulk) || any(!is.finite(d$ordinate)) || any(d$status[bulk] != "ok") ||
      any(d$stability_relative_error >= d$stability_rejection_threshold) ||
      any(d$quadrature_relative_change >= .05) ||
      (n < 300L && nrow(unique(events)) > 1L) ||
      any(!is.finite(d$relative_mcse[bulk]) | d$relative_mcse[bulk] >= .25 |
          !is.finite(d$ess[bulk]) | d$ess[bulk] < ess_min | d$max_weight_share[bulk] >= .25) ||
      any(errors >= .25 | sample_errors >= .25, na.rm = TRUE)) {
    .density_stop("The posterior density failed its numerical or precision checks.",
                  d, "plot")
  }
  if (n < 500L || any(d$relative_mcse[bulk] >= .1 | d$ess[bulk] < min(100, max(20, .5 * n)) |
                      d$max_weight_share[bulk] >= .10)) {
    warning(warningCondition(paste0("Check posterior curve precision (", n, " estimator rows)."),
      class = c("RoBMA_density_plot_warning","RoBMA_density_warning"), call = NULL))
  }
  invisible(NULL)
}

.density_diagnostics_row <- function(a, method, label, at, control, eligible, result = NULL,
                                     reason = NA_character_) {
  q <- method == "qCMDE"
  warning_limit <- if (q) .025 else .05
  reject <- if (q) .05 else .10
  success <- !is.null(result)
  value <- function(name, default = NA_real_) if (success) result[[name]] else default
  ordinate <- value("values")
  log_ordinate <- value("log_values")
  error <- value("relative_mcse")
  sampling <- value("sampling_relative_mcse")
  stable <- value("normalization_relative_error")
  quadrature <- value("quadrature_relative_change")
  evaluated <- length(result$ids)
  closed <- isTRUE(result$exact)
  if (success) {
    status <- rep("ok", length(at))
    numerical <- ifelse(!is.finite(ordinate), "overflow", ifelse(ordinate > 0, "finite",
      ifelse(is.finite(log_ordinate), "underflow", "zero_without_log_evidence")))
    reason <- rep(NA_character_, length(status))
    if (stable >= reject || quadrature >= .05) {
      status[] <- "rejected"
      reason[] <- "Posterior normalization did not pass its stability check."
    }
    bad <- numerical != "finite"
    reason[bad] <- "The requested ordinate is not finite and positive."
    status[bad] <- "unavailable"
  } else {
    status <- "unavailable"
    numerical <- "not_computed"
  }
  target <- is.finite(error) & error <= control$target_relative_mcse
  sample_target <- is.finite(sampling) & sampling <= control$target_relative_mcse
  warnings <- if (!success) "" else vapply(seq_along(at), function(i) {
    notes <- character()
    if (!target[i]) notes <- c(notes, "relative MCSE target not reached")
    if (!sample_target[i]) notes <- c(notes, "finite-sampling precision target not reached")
    if (isTRUE(error[i] >= .05)) notes <- c(notes, "relative MCSE at least 5%")
    if (isTRUE(result$ess[i] < 100)) notes <- c(notes, "ESS below 100")
    if (isTRUE(result$max_weight_share[i] >= .2)) notes <- c(notes, "largest contribution at least 20%")
    if (result$finite_terms[i] < 100) notes <- c(notes, "fewer than 100 finite contributions")
    if (stable >= warning_limit || quadrature >= .025) notes <- c(notes, "check normalization stability")
    if (result$n_weight_fallbacks) notes <- c(notes, "marginal proposal used for an unidentified conditional fit")
    if (length(notes)) paste("Posterior ordinate:", paste(notes, collapse = ", ")) else ""
  }, "")
  grade <- status == "ok" & target & sample_target & !nzchar(warnings) &
    value("uncertainty_scope", "") != "selected_active_rows_with_mass_bound"
  data.frame(
    schema_version = 1L, algorithm_version = "rewrite-2", source_fingerprint = a$source,
    estimator = if (q) "q_grid_cmde" else "iwmde",
    internal_method = if (q) "conditional_density" else "chen_ratio",
    working_distribution = if (q) NA_character_ else "conditional_normal",
    normalization_basis = if (closed) "exact_gaussian" else if (identical(result$normalization_chart, "logistic")) {
      "logistic_quadrature"
    } else "transformed_quadrature",
    ordered_error_status = NA_character_, block_numerator_relative_error = NA_real_,
    block_denominator_relative_error = NA_real_, block_max_order = NA_integer_,
    block_max_panels = NA_integer_, block_native_nodes = NA_integer_,
    density_method = method, parameter = label, level = NA_character_, requested_value = at,
    evaluation_value = at, requested_samples = control$samples, achieved_row_budget = evaluated,
    eligible_rows = eligible, evaluated_rows = evaluated, finite_terms = value("finite_terms"),
    active_mass = value("active_mass"), relative_mcse = error,
    active_branch_relative_mcse = value("active_branch_relative_mcse"),
    active_mass_relative_mcse = value("active_mass_relative_mcse"),
    mixture_mcse_type = value("uncertainty_scope", NA_character_),
    sampling_relative_mcse = sampling, sampling_fraction = if (eligible) evaluated / eligible else NA_real_,
    mcmc_uncertainty_scope = value("uncertainty_scope", NA_character_),
    sampling_uncertainty_type = "finite_population_srswor",
    ess = value("ess"), max_weight_share = value("max_weight_share"),
    normalization_relative_error = stable,
    stability_metric = if (q) "ordinate_error_estimate" else "normalization_mass",
    stability_relative_error = stable, ordinate_relative_change = if (q) quadrature else NA_real_,
    lattice_resolution_relative_error = if (closed) 0 else NA_real_,
    normalization_truncation = if (q && success) 0 else NA_real_,
    normalization_truncation_status = if (closed) "exact" else "full_support",
    truncation_ordinate_bound = if (q && success) 0 else NA_real_,
    quadrature_relative_change = quadrature, pilot_gate_stopped = FALSE,
    pilot_bulk_ess = NA_real_, target_relative_mcse = control$target_relative_mcse,
    stability_warning_threshold = warning_limit, stability_rejection_threshold = reject,
    quadrature_warning_threshold = .025, quadrature_rejection_threshold = .05,
    warning_relative_mcse = .05, warning_min_finite_terms = 100L, warning_min_ess = 100L,
    warning_max_weight_share = .20, all_rows_used = success && eligible == evaluated,
    target_met = target, precision_target_met = target, sampling_target_met = sample_target,
    bf_grade_met = grade, n_weight_fallbacks = value("n_weight_fallbacks", NA_integer_),
    weight_fallback_reasons = if (isTRUE(result$n_weight_fallbacks > 0)) "conditional fit unavailable" else "",
    status = status, ordinate = ordinate, log_ordinate = log_ordinate, numerical_status = numerical,
    failure_reason = reason, warnings = warnings, row.names = NULL
  )
}

density_diagnostics <- function(object, ...) UseMethod("density_diagnostics")
density_diagnostics.default <- function(object, ...) {
  .no_dots(...)
  .density_stop("No stored likelihood-aware density diagnostics.", kind = "diagnostics")
}
density_diagnostics.BayesTools_hypothesis_BF <- function(object, ...) {
  .no_dots(...)
  .density_table(attr(object, "density_diagnostics", exact = TRUE))
}
density_diagnostics.RoBMA_density_ordinate_error <- function(object, ...) {
  .no_dots(...)
  .density_table(object$diagnostics)
}
.density_table <- function(x) {
  if (!is.data.frame(x) || !nrow(x)) .density_stop("No likelihood-aware point ordinate was computed.", kind = "diagnostics")
  class(x) <- c("RoBMA_density_diagnostics", "data.frame")
  x
}

.posterior_density <- function(object, parameter, conditional, method, control = NULL,
                               standardized = FALSE, level = NULL) {
  a <- .analysis(object)
  method <- .density_method(method)
  control <- .density_controls(method, control)
  .density_check_family(a, method)
  scalar <- if (!inherits(object, "marginal_means.brma")) .scalar_target(a, parameter, standardized)
  if (is.null(scalar)) {
    target <- .target(object, parameter, standardized)
    .require_affine(target)
    labels <- rownames(target$weights)
  } else {
    target <- scalar
    labels <- target$term
  }
  if (!is.null(level)) {
    design <- if (!is.null(target$design)) target$design else if (identical(target$component, "scale")) a$scale else a$design
    key <- .term_cells(design, target$term)$level
    if (length(key) != length(labels)) .invalid("Select a level of a fitted factor.")
    use <- match(level, key)
    if (anyNA(use) || anyDuplicated(use) || is.null(dim(target$weights))) .invalid("Unknown or repeated density level.")
    target$weights <- target$weights[use, , drop = FALSE]
    labels <- labels[use]
  }
  curves <- spikes <- list()
  retained <- integer(length(labels))
  for (j in seq_along(labels)) {
    t <- target
    if (is.null(scalar)) t$weights <- .contrast_row(target$weights, j)
    z <- .project_target(a, t, conditional && any(t$weights != 0))
    retained[j] <- nrow(z$values)
    x <- if (is.null(scalar)) as.numeric(z$values) else z$raw
    atoms <- as.logical(z$atom)
    if (any(atoms)) {
      points <- unique(x[atoms])
      mass <- tabulate(match(x[atoms], points), nbins = length(points)) / length(x)
      spikes[[length(spikes) + 1L]] <- data.frame(x = points, mass = mass, group = labels[j])
    }
    if (all(atoms)) next
    active <- x[!atoms]
    bounds <- if (!is.null(scalar)) .scalar_bounds(z) else {
      BayesTools::bt_continuous_support(a$fit$model, t$weights, conditional, t$gate)
    }
    spread <- stats::sd(active)
    if (!is.finite(spread) || spread <= 0) .density_stop("Insufficient variation for a curve.", kind = "plot")
    lo <- max(bounds[1L], min(active) - spread)
    hi <- min(bounds[2L], max(active) + spread)
    if (control$display_grid == "uniform") {
      at <- seq(lo, hi, length.out = control$n_points)
    } else {
      center <- stats::median(active)
      outer <- asinh((c(lo, hi) - center) / spread)
      at <- center + spread * sinh(seq(outer[1L], outer[2L], length.out = control$n_points))
      at[c(1L, length(at))] <- c(lo, hi)
    }
    if (identical(target$power, 2L) || isTRUE(target$logged)) at <- at[at > 0]
    estimate <- .ordinate_result(a, t, z, at, method, control, labels[j], plot = TRUE)
    curves[[length(curves) + 1L]] <- data.frame(x = at, y = estimate$density, group = labels[j])
  }
  lines <- do.call(rbind, curves)
  points <- do.call(rbind, spikes)
  if (isTRUE(target$logged)) {
    if (!is.null(lines)) {
      lines$y <- lines$y * lines$x
      lines$x <- log(lines$x)
    }
    if (!is.null(points)) points$x <- log(points$x)
  }
  if (identical(target$power, 2L)) {
    if (!is.null(lines)) {
      lines$y <- lines$y / (2 * lines$x)
      lines$x <- lines$x^2
    }
    if (!is.null(points)) points$x <- points$x^2
  }
  if (any(retained < nrow(a$draws))) conditional <- TRUE
  ratio <- if (length(curves) && length(spikes)) max(lines$y) / max(points$mass) else 1
  if (length(spikes)) points$y <- ratio * points$mass
  list(labels = labels, levels = level, curves = lines, spikes = points, ratio = ratio, conditional = conditional,
       retained = if (length(unique(retained)) == 1L) retained[1L] else retained,
       total = nrow(a$draws))
}

.transform_posterior <- function(result, object, parameter, output_measure = NULL, transform = NULL) {
  marginal <- inherits(object, "marginal_means.brma")
  if (marginal && is.null(output_measure) && is.null(transform)) {
    output_measure <- object$output_measure
    transform <- object$transform
  }
  if (is.null(output_measure) && is.null(transform)) return(result)
  analysis <- .analysis(object)
  measure <- analysis$measure
  log_sd <- !marginal && grepl("^tau2?($|_|[(])", parameter) && identical(toupper(transform), "LOG")
  if (log_sd) {
    if (!is.null(output_measure)) .invalid("A heterogeneity quantity has no change of outcome measure.")
    measure <- "sd"
  } else if (!marginal && grepl("^(scale:|log_tau[._])", parameter)) {
    if (!is.null(output_measure) || length(transform) != 1L || !identical(toupper(transform), "EXP")) {
      .invalid("A log-scale slope can only be exponentiated.")
    }
    measure <- "log_sd_ratio"
  } else if (!marginal && !parameter %in% c("mu", "effect", "intercept", "mu_intercept")) {
    if (!parameter %in% analysis$design$terms || !is.null(output_measure) ||
        !identical(toupper(transform), "EXP")) .invalid("Only log-ratio location coefficients can be exponentiated.")
  }
  convert <- function(panel) {
    curves <- panel$curves
    spikes <- panel$spikes
    if (!is.null(curves)) {
      if (log_sd) {
        curves <- curves[curves$x != 0, , drop = FALSE]
        if (!nrow(curves)) .density_stop("The SD grid contains no positive coordinates.", kind = "plot")
      }
      map <- .effect_transform(curves$x, measure, output_measure, transform, derivative = TRUE)
      curves$x <- map$value
      curves$y <- curves$y / map$derivative
      if (any(!is.finite(curves$y)) || anyDuplicated(curves[c("group", "x")])) {
        .density_stop("The transformed grid is numerically unresolved.", kind = "plot")
      }
    }
    if (!is.null(spikes)) {
      if (log_sd && any(spikes$x <= 0)) {
        .density_stop("A structural zero has no finite logarithm. Request the positive conditional component.", kind = "plot")
      }
      spikes$x <- .effect_transform(spikes$x, measure, output_measure, transform)
      if (anyDuplicated(spikes[c("group", "x")])) {
        .density_stop("The transformed point masses are numerically unresolved.", kind = "plot")
      }
    }
    ratio <- if (!is.null(curves) && !is.null(spikes) && any(curves$y > 0)) {
      max(curves$y) / max(spikes$mass)
    } else 1
    if (!is.null(spikes)) spikes$y <- ratio * spikes$mass
    panel[c("curves", "spikes", "ratio")] <- list(curves, spikes, ratio)
    panel
  }
  result <- convert(result)
  if (!is.null(result$prior)) result <- .overlay_prior(result, convert(result$prior))
  result
}
