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
    a_T <- if (s$shift == 0) BayesTools::bt_zero_order(s$law) else {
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
  division <- projection$branches[[index[1L]]]$division
  if (!is.null(division)) return(.division_plan(a, division, rows, method))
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
      if (!is.null(s$split)) {
        scale[use] <- s$slope * sqrt(.split_values(s$split, draws[use, , drop = FALSE]))
      }
      if (!is.null(s$scale_shift)) scale[use] <- scale[use] * s$scale_shift$multiplier[rows[use]]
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
    value <- .conditional_loglik(a, rows[row_idx], eta, .study_scales(a, sel), draws = sel)
    use <- is.finite(value)
    if (!"tau" %in% moving && .moves_unit(a, moving) && any(use)) {
      value[use] <- value[use] + .division_density(a, rows[row_idx[use]], sel[use, , drop = FALSE])
    }
    value
  }
  kernel <- function(i, candidate) {
    selected <- draws[i, , drop = FALSE]
    log_density <- numeric(length(i))
    for (j in unique(index[i])) {
      s <- branches[[j]]
      use <- which(index[i] == j)
      value <- candidate[use]
      sp <- vary_splits[[j]]
      if (is.null(sp) && .improper_law(s$law)) value <- .positive_scale(a, value, if (variance_scale) 2 else 1)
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
    out_n <- draws[, stable, drop = FALSE]
    bias_cols <- .iwmde_bias_nuisance(a, rows, c(moving, shared))
    if (ncol(bias_cols)) out_n <- cbind(out_n, bias_cols)
    out_n
  }
  if (!is.null(a$budget) && a$budget$id %in% moving) {
    # The prior of the residual depends on the coefficients of the moderators.
    along <- matrix(0, n, length(a$budget$ids), dimnames = list(NULL, a$budget$ids))
    along[, a$budget$id] <- 1 / scale
    return(BayesTools::bt_total_budget_plan(
      a$budget, x, draws, along, .division_states(a, rows), nuisance = nuisance, lower = lower, upper = upper,
      log_kernel = function(i, value) {
        moved <- draws[i, , drop = FALSE]
        moved[, a$budget$id] <- value / scale[i]
        eval_loglik(moved, i)
      }
    ))
  }
  .robma_ordinate_plan(x = x, log_kernel = kernel, gaussian = NULL, lower = lower, upper = upper,
                       nuisance = nuisance, inverse = inverse,
                       display = projection$raw[!as.logical(projection$atom)])
}

# The conditional density of the total heterogeneity or of the share of the
# moderators, which move the coefficients of the moderators and tau together
.division_plan <- function(a, part, rows, method) {
  draws <- a$draws[rows, , drop = FALSE]
  ids <- a$budget$ids
  nuisance <- if (method == "IWMDE") {
    parts <- BayesTools::bt_total_budget_draws(a$budget, draws)
    out <- draws[, setdiff(intersect(names(a$priors), colnames(draws)), ids), drop = FALSE]
    bias <- .iwmde_bias_nuisance(a, rows, ids)
    cbind(out, other = if (part == "total") parts$R2 else parts$total, if (ncol(bias)) bias)
  }
  BayesTools::bt_total_budget_polar(a$budget, part, draws, .division_states(a, rows), nuisance = nuisance, log_likelihood = function(i, moved) {
    selected <- draws[i, , drop = FALSE]
    selected[, ids] <- moved[, ids]
    location <- BayesTools::bt_contributions(a$model, selected) %*% t(a$design$matrix)
    .conditional_loglik(a, rows[i], location, .study_scales(a, selected), draws = selected)
  })
}

